"""D1 (DECISIONS D-047): deterministic replay of the frozen E1 run plus a Bayes-optimal cell-MAP decoder. EXPLORATORY.

Every E1 trajectory is regenerated with the frozen code, using the frozen config dictionary stored in the E1 manifest.
Code identity is checked against the manifest's file sha256 prefixes. Every column of the frozen shard is recomputed and
must equal the stored value exactly; otherwise the shard fails and nothing is derived from it.

The added quantities never feed a decision. Decisions in the frozen arms and in the shots-only path depend only on the
grid log-likelihood and the frozen random streams, never on decoder outputs, so adding a decoder cannot change a
trajectory. The true phase is used only for scoring.

    python -m research.analysis.scripts.d1_replay --pilot w4-4-4_c0428 w4-4-4-4_c0124
    python -m research.analysis.scripts.d1_replay --full --max-workers 4
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe import run_blao_dev as D
from research.awqpe import run_blao_e1 as E
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.run_adaptive_overlap import baseline_path, match_to_target
from research.awqpe.run_blao_pilot import blao_arm, d2_numerator, phi_to_numerator
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import safe_epsilon

FROZEN_RUN = REPO_ROOT / "research" / "results" / "blao_e1" / "20261006T193601Z"
OUT_ROOT = REPO_ROOT / "research" / "results" / "d1_replay_e1"


def cell_mass(loglik: np.ndarray, n: int, refine: int) -> np.ndarray:
    """Posterior mass of every n-bit numerator cell (uniform prior); cell map identical to d2_numerator."""
    T, G = loglik.shape
    cell = ((np.arange(G, dtype=np.int64) + (1 << (refine - 1))) >> refine) % (1 << n)
    w = np.exp(loglik - loglik.max(axis=1, keepdims=True))
    mass = np.stack([np.bincount(cell, weights=w[t], minlength=1 << n) for t in range(T)])
    return mass / mass.sum(axis=1, keepdims=True)


def frozen_config() -> tuple[dict, dict]:
    man = json.loads((FROZEN_RUN / "manifest.json").read_text(encoding="utf-8"))
    for f, h in man["file_sha256_16"].items():
        got = hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16]
        if got != h:
            raise SystemExit(f"ABORT: {f} sha256 {got} differs from the E1 manifest {h}; replay would not be of the frozen code")
    return man["config"], man


def replay_shard(cfg: dict, spec: dict) -> pd.DataFrame:
    """Copy of the frozen e1_shard body (run_blao_e1.py) with cell-MAP columns added; stored columns are recomputed verbatim."""
    widths = spec["widths"]
    B, n = len(widths), int(sum(widths))
    meta = D.shard_trials(cfg, spec)
    phis = meta["phi"].to_numpy()
    T = len(phis)
    ctx, seed, steps, A = E.build_contexts(cfg, widths, phis, spec["chunk_index"])
    if not E.crn_check(ctx):
        raise AssertionError("CRN violated")
    cx, cg = ctx["ext"], ctx["gated"]
    orig_decode = cx.decode

    def decode_with_cellmap(counts, shots, loglik):  # adds outputs only; the path's decisions never read them
        out = orig_decode(counts, shots, loglik)
        m = cell_mass(loglik, n, cx.refine)
        out["cellmap"] = np.argmax(m, axis=1) / 2.0**n
        out["cellmax"] = m.max(axis=1)
        return out

    cx.decode = decode_with_cellmap
    F, _ = blao_arm(cx, "F", steps, A, seed, "F-ext")
    G, _ = blao_arm(cg, "G", steps, A, seed, "G-ext")
    U, S, P = baseline_path(cx, "eig", np.maximum(F.u, G.u).astype(float), seed, "B2")
    _, hiF = match_to_target(U, F.u.astype(float))
    _, hiG = match_to_target(U, G.u.astype(float))
    vF, vG = hiF >= 0, hiG >= 0
    kF, kG = np.maximum(hiF, 0), np.maximum(hiG, 0)
    cols = np.arange(T)
    best = best_nbit_integer(phis, n)
    mF, mG = cell_mass(F.gp.loglik, n, cx.refine), cell_mass(G.gp.loglik, n, cg.refine)
    rows = []
    for eps_name in ("0.9", "eps_safe"):
        eps = 0.9 if eps_name == "0.9" else safe_epsilon(widths)
        e_ext = awqpe_ext_decode(F.counts[:B], widths, eps, cx.jit[:B], E.ext_inputs(cx, F))
        d_bl = awqpe_bl_decode(F.counts[:B], widths, eps, cx.jit[:B], E.ext_inputs(cx, F), return_details=True)
        g_ext = awqpe_ext_decode(G.counts[:B], widths, eps, cg.jit[:B], E.ext_inputs(cg, G))
        fa = P[E.FAITHFUL[eps_name]]
        rows.append(pd.DataFrame({
            "trial": cols, "eps": eps_name, "eps_value": eps,
            "bl_exact_F": d_bl["estimate"] == best, "ext_exact_F": e_ext == best,
            "shots_exact_F": vF & (phi_to_numerator(fa[kF, cols], n) == best), "match_valid_F": vF,
            "u_F": F.u, "u_shots_F": U[kF, cols], "k_F": hiF, "n_overlap_F": F.n_ovl, "shots_total_F": F.shots.sum(axis=1),
            "gext_exact_G": g_ext == best, "shots_exact_G": vG & (phi_to_numerator(fa[kG, cols], n) == best), "match_valid_G": vG,
            "u_G": G.u, "u_shots_G": U[kG, cols], "k_G": hiG, "n_overlap_G": G.n_ovl,
            "d2_exact_F": d2_numerator(F.gp.loglik, n, cx.refine) == best, "d2_exact_G": d2_numerator(G.gp.loglik, n, cg.refine) == best,
            "d2_shots_exact_F": vF & (phi_to_numerator(P["likelihood"][kF, cols], n) == best),
            "d2_shots_exact_G": vG & (phi_to_numerator(P["likelihood"][kG, cols], n) == best),
            "crn_ok": True,
            # ---- D1 additions (exploratory) ----
            "cellmap_exact_F": np.argmax(mF, axis=1) == best, "cellmax_F": mF.max(axis=1),
            "cellmap_exact_G": np.argmax(mG, axis=1) == best, "cellmax_G": mG.max(axis=1),
            "cellmap_shots_exact_F": vF & (phi_to_numerator(P["cellmap"][kF, cols], n) == best),
            "cellmax_shots_F": P["cellmax"][kF, cols],
            "cellmap_shots_exact_G": vG & (phi_to_numerator(P["cellmap"][kG, cols], n) == best),
            "cellmax_shots_G": P["cellmax"][kG, cols]}))
    out = pd.concat(rows, ignore_index=True)
    out["row_type"] = "e1"
    m = meta.reset_index().rename(columns={"index": "trial"})[["trial", "phase_id", "stratum", "phi", "replicate_id"]]
    out = out.merge(m, on="trial", how="left")
    out["widths"], out["n"], out["S0"], out["r"], out["A"], out["split"] = "-".join(map(str, widths)), n, int(cfg["S0"]), int(cfg["r"]), A, cfg["split"]
    out["shard_id"], out["shard_seed"], out["path_len"] = spec["shard_id"], str(seed), int(U.shape[0])
    return out


def check_against_frozen(rep: pd.DataFrame, shard_id: str) -> dict:
    frozen = pd.read_parquet(FROZEN_RUN / "shards" / f"{shard_id}.parquet")
    cols = list(frozen.columns)
    bad = []
    if len(frozen) != len(rep):
        return {"shard_id": shard_id, "status": "FAIL", "reason": f"rows {len(rep)} vs frozen {len(frozen)}"}
    a, b = rep[cols].reset_index(drop=True), frozen.reset_index(drop=True)
    for c in cols:
        x, y = a[c].to_numpy(), b[c].to_numpy()
        same = np.array_equal(x.astype(str), y.astype(str)) if x.dtype == object or y.dtype == object else np.array_equal(x, y)
        if not same:
            bad.append(c)
    return {"shard_id": shard_id, "status": "PASS" if not bad else "FAIL", "columns_checked": len(cols), "mismatched_columns": bad,
            "rows": int(len(frozen))}


def _work(cfg, spec, out_dir):
    t0 = time.time()
    rep = replay_shard(cfg, spec)
    chk = check_against_frozen(rep, spec["shard_id"])
    if chk["status"] == "PASS":
        rep.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    chk["seconds"] = round(time.time() - t0, 1)
    return chk


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pilot", nargs="*", default=None, help="shard ids to replay and check (pilot)")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--max-workers", type=int, default=4)
    args = ap.parse_args()
    cfg, man = frozen_config()
    specs = {s["shard_id"]: s for s in D.shards(cfg)}
    todo = args.pilot if args.pilot else (list(specs) if args.full else [])
    if not todo:
        raise SystemExit("nothing to do: pass --pilot <shard ids> or --full")
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.pilot else "")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    results = []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, cfg, specs[s], str(out_dir)) for s in todo]
        for f in as_completed(futs):
            results.append(f.result())
            if len(results) % 50 == 0:
                print(f"{len(results)}/{len(todo)} done", flush=True)
    passed = sum(r["status"] == "PASS" for r in results)
    manifest = {"design": "docs/DECISIONS.md D-047", "label": "EXPLORATORY analysis-only replay of frozen E1 (D-044 run)",
                "frozen_run": FROZEN_RUN.relative_to(REPO_ROOT).as_posix(), "frozen_config_hash": man["config_hash"],
                "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16]
                                   for f in list(man["file_sha256_16"]) + ["research/analysis/scripts/d1_replay.py"]},
                "shards_requested": len(todo), "shards_passed": passed, "checks": sorted(results, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"run": out_dir.relative_to(REPO_ROOT).as_posix(), "passed": passed, "requested": len(todo),
                      "failed": [r for r in results if r["status"] != "PASS"][:10]}, indent=1))


if __name__ == "__main__":
    main()
