"""D1-R (DECISIONS D-052): cell-MAP with cell masses converged in quadrature resolution, on the replayed frozen E1 run.

EXPLORATORY, analysis-only. The validated D1 replay (d1_replay.replay_shard, unchanged) regenerates every E1 trajectory
and checks all stored columns against the frozen shard. Two read-only hooks capture the F-ext arm state and a snapshot
of the per-block counts at every step of the shots-only path. No captured value feeds back into any decision.

From the captured counts the ideal likelihood of each trial is re-evaluated independently, through the same
block_probabilities path and LOG_FLOOR as the frozen GridPosterior, at dyadic phases with exact integer phase reduction.
For each candidate cell and level R, the log cell mass is the logsumexp over 2^R points per cell:
  grid rule  points g / 2^(n+R), cell ((g + 2^(R-1)) >> R) mod 2^n   (the frozen rule when R = refine)
  mid rule   midpoints (2(cP + j - P/2) + 1) / 2^(n+R+1)
Candidates are the cells with frozen-resolution mass >= 1e-6 x max (2..64 cells).

    python -m research.analysis.scripts.d1r_refine --pilot w4-4-4_c0428 w4-4-4-4_c0124
    python -m research.analysis.scripts.d1r_refine --full --max-workers 10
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

from research.analysis.scripts import d1_replay as R1
from research.awqpe.decode.likelihood import LOG_FLOOR, GridPosterior
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.runner.core import REPO_ROOT

OUT_ROOT = REPO_ROOT / "research" / "results" / "d1r_refine_e1"
LEVELS = {12: (3, 4, 5, 6, 8, 10), 16: (2, 3, 4, 5, 6, 8, 10)}
REL_CUT, KMIN, KMAX = 1e-6, 2, 64


def cell_points(cands: np.ndarray, n: int, R: int, rule: str) -> tuple[np.ndarray, int]:
    """Integer numerators (over 2^D) of the 2^R quadrature points of each candidate cell, shape (K, 2^R), and D."""
    P = 1 << R
    g = cands[:, None].astype(np.int64) * P + np.arange(P, dtype=np.int64)[None, :] - P // 2
    if rule == "grid":
        return g % (1 << (n + R)), n + R
    return (2 * g + 1) % (1 << (n + R + 1)), n + R + 1


def log_lik_points(blocks, num: np.ndarray, D: int) -> np.ndarray:
    """Ideal log-likelihood at phases num / 2^D, via the frozen table's evaluation path (exact phase reduction)."""
    out = np.zeros(num.shape)
    flat = num.ravel()
    for spec, c in blocks:
        delta = ((flat << spec.offset) % (1 << D)) / float(1 << D)
        p = block_probabilities(np.ldexp(delta, -spec.offset), spec.offset, spec.width)
        out += (np.log(np.maximum(p, LOG_FLOOR)) @ c.astype(float)).reshape(num.shape)
    return out


def refined_winner(blocks, cands: np.ndarray, n: int, R: int, rule: str) -> int:
    num, D = cell_points(cands, n, R, rule)
    ll = log_lik_points(blocks, num, D)
    m = ll.max(axis=1)
    lm = m + np.log(np.exp(ll - m[:, None]).sum(axis=1))
    return int(cands[int(np.argmax(lm))])


def candidates(mass_row: np.ndarray) -> np.ndarray:
    order = np.argsort(-mass_row, kind="stable")
    keep = order[mass_row[order] >= REL_CUT * mass_row[order[0]]][:KMAX]
    return order[:KMIN] if len(keep) < KMIN else keep


def _hooked_replay(cfg, spec):
    """Run the unchanged D1 replay with read-only captures of the F-ext arm and the shots-path count snapshots."""
    cap = {}
    orig_arm, orig_bp = R1.blao_arm, R1.baseline_path

    def arm(ctx, mode, steps, A, seed, label):
        res = orig_arm(ctx, mode, steps, A, seed, label)
        if label == "F-ext":
            cap["F"], cap["ctx"] = res[0], ctx
        return res

    def bp(ctx, *a, **k):
        snaps, dec = [], ctx.decode

        def rec(counts, shots, loglik):
            snaps.append([c.copy() for c in counts])
            return dec(counts, shots, loglik)

        ctx.decode = rec
        try:
            return orig_bp(ctx, *a, **k)
        finally:
            ctx.decode = dec
            cap["snaps"] = snaps

    R1.blao_arm, R1.baseline_path = arm, bp
    try:
        rows = R1.replay_shard(cfg, spec)
    finally:
        R1.blao_arm, R1.baseline_path = orig_arm, orig_bp
    return rows, cap


def refine_shard(cfg: dict, spec: dict) -> tuple[pd.DataFrame, dict]:
    rows, cap = _hooked_replay(cfg, spec)
    chk = R1.check_against_frozen(rows, spec["shard_id"])
    if chk["status"] != "PASS":
        return pd.DataFrame(), chk
    ctx, F, snaps = cap["ctx"], cap["F"], cap["snaps"]
    widths = spec["widths"]
    n, T, Btot = int(sum(widths)), ctx.T, ctx.Btot
    e = rows[rows.eps == "0.9"].sort_values("trial")
    kF = np.maximum(e.k_F.to_numpy(), 0)
    phis = e.phi.to_numpy()
    best = best_nbit_integer(phis, n)
    # frozen-resolution masses: F from the arm's own grid; shots path rebuilt from the snapshot at the matched step
    gpS = GridPosterior(n, T, ctx.refine)
    for b in range(Btot):
        gpS.add_counts(ctx.specs[b], np.stack([snaps[kF[t]][b][t] for t in range(T)]))
    massF, massS = R1.cell_mass(F.gp.loglik, n, ctx.refine), R1.cell_mass(gpS.loglik, n, ctx.refine)
    out = {"trial": np.arange(T), "phase_id": e.phase_id.to_numpy(), "stratum": e.stratum.to_numpy(),
           "match_valid_F": e.match_valid_F.to_numpy(), "widths": "-".join(map(str, widths)), "n": n,
           "refine_frozen": ctx.refine, "shard_id": spec["shard_id"]}
    for path, mass, counts_of in (("F", massF, lambda t: [F.counts[b][t] for b in range(Btot)]),
                                  ("S", massS, lambda t: [snaps[kF[t]][b][t] for b in range(Btot)])):
        full = np.argmax(mass, axis=1)
        out[f"{path}_frozen_cell_ok"] = full == best
        out[f"{path}_ncand"] = np.zeros(T, dtype=np.int64)
        res = {(Rv, r): np.zeros(T, dtype=np.int64) for Rv in LEVELS[n] for r in ("grid", "mid")}
        for t in range(T):
            cands = candidates(mass[t])
            out[f"{path}_ncand"][t] = len(cands)
            blocks = [(ctx.specs[b], c) for b, c in enumerate(counts_of(t)) if c.sum() > 0]
            for Rv in LEVELS[n]:
                for r in ("grid", "mid"):
                    res[(Rv, r)][t] = refined_winner(blocks, cands, n, Rv, r)
        rank = {}
        for (Rv, r), w in res.items():
            out[f"{path}_ok_R{Rv}_{r}"] = w == best
            out[f"{path}_win_R{Rv}_{r}"] = w  # winning cell, for the rule-agreement convergence criterion (D-052 a)
            rank[(Rv, r)] = np.array([int(np.sum(mass[t] > mass[t][w[t]])) for t in range(T)])
        top = max(LEVELS[n])
        out[f"{path}_rank_frozen_of_R{top}_grid"] = rank[(top, "grid")]
        out[f"{path}_frozen_vs_cand_same"] = res[(ctx.refine, "grid")] == full
    df = pd.DataFrame(out)
    # validation against the stored D1 columns (cellmap_exact_F / cellmap_shots_exact_F are eps-independent)
    chk["d1_cellmapF_reproduced"] = bool(np.array_equal(df.F_frozen_cell_ok.to_numpy(), e.cellmap_exact_F.to_numpy()))
    chk["d1_cellmapS_reproduced"] = bool(np.array_equal(df.S_frozen_cell_ok.to_numpy() & df.match_valid_F.to_numpy(),
                                                        e.cellmap_shots_exact_F.to_numpy()))
    chk["frozen_level_candidate_agreement_F"] = float(df.F_frozen_vs_cand_same.mean())
    chk["frozen_level_candidate_agreement_S"] = float(df.S_frozen_vs_cand_same.mean())
    bl = rows.pivot(index="trial", columns="eps", values="bl_exact_F")
    df["bl_exact_F_0.9"], df["bl_exact_F_eps_safe"] = bl["0.9"].to_numpy(), bl["eps_safe"].to_numpy()
    df["shots_exact_F_0.9"] = rows[rows.eps == "0.9"].sort_values("trial").shots_exact_F.to_numpy()
    return df, chk


def _work(cfg, spec, out_dir):
    import psutil
    t0 = time.time()
    df, chk = refine_shard(cfg, spec)
    if chk["status"] == "PASS":
        df.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    chk["seconds"] = round(time.time() - t0, 1)
    mi = psutil.Process().memory_info()
    chk["peak_mem_mb"] = round(getattr(mi, "peak_wset", mi.rss) / 2**20)
    return chk


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pilot", nargs="*", default=None)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--max-workers", type=int, default=4)
    args = ap.parse_args()
    cfg, man = R1.frozen_config()
    specs = {s["shard_id"]: s for s in R1.D.shards(cfg)}
    todo = args.pilot if args.pilot else (list(specs) if args.full else [])
    if not todo:
        raise SystemExit("nothing to do: pass --pilot <shard ids> or --full")
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.pilot else "")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    t0, results = time.time(), []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, cfg, specs[s], str(out_dir)) for s in todo]
        for f in as_completed(futs):
            results.append(f.result())
            if len(results) % 50 == 0:
                print(f"{len(results)}/{len(todo)} done ({time.time() - t0:.0f}s)", flush=True)
    ok = [r for r in results if r["status"] == "PASS" and r["d1_cellmapF_reproduced"] and r["d1_cellmapS_reproduced"]]
    manifest = {"design": "docs/DECISIONS.md D-052", "label": "EXPLORATORY analysis-only quadrature refinement of cell-MAP on replayed frozen E1",
                "frozen_run": R1.FROZEN_RUN.relative_to(REPO_ROOT).as_posix(), "frozen_config_hash": man["config_hash"],
                "levels": {str(k): list(v) for k, v in LEVELS.items()}, "candidate_rule": {"rel_cut": REL_CUT, "kmin": KMIN, "kmax": KMAX},
                "precision": "float64; exact integer phase reduction; LOG_FLOOR as frozen",
                "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16]
                                   for f in list(man["file_sha256_16"]) + ["research/analysis/scripts/d1_replay.py",
                                                                           "research/analysis/scripts/d1r_refine.py"]},
                "workers": args.max_workers, "wall_seconds": round(time.time() - t0, 1),
                "cpu_seconds_sum_of_shards": round(sum(r.get("seconds", 0) for r in results), 1),
                "peak_mem_mb_max": max(r.get("peak_mem_mb", 0) for r in results),
                "shards_requested": len(todo), "shards_passed": len(ok), "checks": sorted(results, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"run": out_dir.relative_to(REPO_ROOT).as_posix(), "passed": len(ok), "requested": len(todo),
                      "wall_s": manifest["wall_seconds"], "peak_mb": manifest["peak_mem_mb_max"],
                      "not_ok": [r for r in results if r not in ok][:10]}, indent=1))


if __name__ == "__main__":
    main()
