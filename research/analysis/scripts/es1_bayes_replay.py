"""A1 (DECISIONS D-055): approximate-Bayes replay of the frozen ES1 n=12 trajectories. EXPLORATORY, analysis-only.

Per shard: re-run the committed es_shard and require every stored non-timing column to equal the frozen shard; rebuild
the per-block outcome streams exactly as es_shard does; validate the rebuilt counts by re-decoding (awqpe_bl on STATIC,
faithful AWQPE on SHOTS at the upper match) against the stored outcomes; then decode both arms with the approximate Bayes
cell-MAP decoder of D-052 (midpoint rule, R = 6 and 8; grid rule R = 3 for reference; 128-node Gauss-Legendre on a fixed
sample). Writes per-trial shards, a manifest and research/analysis/tables/es1_bayes_n12_EXPLORATORY.json.

    python -m research.analysis.scripts.es1_bayes_replay --max-workers 10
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

from research.analysis.scripts import d1r_refine as RR
from research.analysis.scripts.d1_replay import cell_mass
from research.analysis.scripts.d1r_gl_check import gl_winner
from research.analysis.scripts.es1_audit import FROZEN_FILES, TIMING, part_a
from research.awqpe import run_es_pilot as ES
from research.awqpe.baseline.awqpe import awqpe_vectorised
from research.awqpe.blocks.geometry import partition_blocks
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.likelihood import GridPosterior
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.overlap.candidates import overlap_candidates
from research.awqpe.run_adaptive_shots import make_streams
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.sim.seeds import generator, stable_int
from research.awqpe.verification.theory import safe_epsilon

FROZEN_RUN = REPO_ROOT / "research" / "results" / "es_confirm" / "20261009T194024Z"
OUT_ROOT = REPO_ROOT / "research" / "results" / "es1_bayes_replay"
OUT_JSON = REPO_ROOT / "research" / "analysis" / "tables" / "es1_bayes_n12_EXPLORATORY.json"
REFINE, MID_LEVELS, GRID_LEVEL, GL_EVERY = 3, (6, 8), 3, 25


def rebuild(cfg: dict, spec: dict):
    """Streams, jitter, specs and trial metadata exactly as es_shard constructs them."""
    widths = [int(m) for m in spec["widths"]]
    R = int(cfg["replicates"])
    phases = pd.DataFrame(spec["phases"])
    meta = phases.loc[phases.index.repeat(R)].reset_index(drop=True)
    phis = meta["phi"].to_numpy()
    T = len(phis)
    seed = int(generator(cfg["master_seed"], stable_int(cfg["experiment_id"]), stable_int("-".join(map(str, widths))),
                         spec["chunk_index"]).integers(0, 2**62))
    chunks = partition_blocks(widths)
    specs = chunks + [c[1] for c in overlap_candidates(widths, "ext", v=1)]
    Sc, dS = int(cfg["chunk_shots"]), int(cfg["batch"])
    L = Sc + dS * int(cfg["max_extra_batches_per_chunk"])
    streams = make_streams(phis, specs, L, generator(seed, 1))
    jrng = generator(seed, 2)
    jit = [jrng.random((T, s.M)) * 0.5 for s in specs]
    return widths, phis, specs, streams, jit, Sc, dS


def prefix_counts(stream: np.ndarray, lengths: np.ndarray, M: int) -> np.ndarray:
    out = np.zeros((stream.shape[0], M), dtype=np.int64)
    for t, ln in enumerate(lengths):
        out[t] = np.bincount(stream[t, :ln], minlength=M)
    return out


def bayes_cells(counts_by_block, specs, n, T, gl: bool):
    gp = GridPosterior(n, T, REFINE)
    for spec, c in zip(specs, counts_by_block):
        gp.add_counts(spec, c)
    mass = cell_mass(gp.loglik, n, REFINE)
    res = {f"mid{R}": np.zeros(T, np.int64) for R in MID_LEVELS} | {f"grid{GRID_LEVEL}": np.zeros(T, np.int64),
                                                                    "gl128": np.full(T, -1, np.int64), "ncand": np.zeros(T, np.int64)}
    for t in range(T):
        cands = RR.candidates(mass[t])
        res["ncand"][t] = len(cands)
        blocks = [(s, c[t]) for s, c in zip(specs, counts_by_block) if c[t].sum() > 0]
        for R in MID_LEVELS:
            res[f"mid{R}"][t] = RR.refined_winner(blocks, cands, n, R, "mid")
        res[f"grid{GRID_LEVEL}"][t] = RR.refined_winner(blocks, cands, n, GRID_LEVEL, "grid")
        if gl:
            res["gl128"][t] = gl_winner(blocks, cands, n, 128)
    return res


def replay_shard(cfg: dict, spec: dict):
    t0 = time.time()
    rows = ES.es_shard(cfg, spec)
    fro = pd.read_parquet(FROZEN_RUN / "shards" / f"{spec['shard_id']}.parquet")
    cols = [c for c in fro.columns if c not in TIMING]
    bad = [c for c in cols if not np.array_equal(rows[c].astype(str).to_numpy(), fro[c].astype(str).to_numpy())]
    chk = {"shard_id": spec["shard_id"], "columns_checked": len(cols), "mismatched": bad}
    if bad:
        return None, chk | {"status": "FAIL"}
    widths, phis, specs, streams, jit, Sc, dS = rebuild(cfg, spec)
    n, B, T = sum(widths), len(widths), len(phis)
    best = best_nbit_integer(phis, n)
    st = fro[(fro.arm == "STATIC")].sort_values(["eps", "trial"])
    k_up = st[st.eps == "0.9"].k_up.to_numpy()
    # STATIC arm: 8 shots per chunk, one 4-shot O-ext batch per boundary
    chunk = [prefix_counts(streams[b], np.full(T, Sc), specs[b].M) for b in range(B)]
    ovl = [prefix_counts(streams[B + i], np.full(T, dS), specs[B + i].M) for i in range(B - 1)]
    # SHOTS at the upper match: k_up round-robin batches over chunks 0..B-1
    shots = [prefix_counts(streams[b], Sc + dS * (k_up // B + (b < k_up % B)), specs[b].M) for b in range(B)]
    valid = {}
    for e, v in (("0.9", 0.9), ("eps_safe", safe_epsilon(widths))):
        ext = {j: (ovl[j], 1, np.ones(T, dtype=bool), jit[B + j]) for j in range(B - 1)}
        bl = awqpe_bl_decode(chunk, widths, v, jit[:B], ext) == best
        fa = awqpe_vectorised(shots, widths, v, jitter=jit[:B])["estimate"] == best
        se = st[st.eps == e]
        valid[e] = bool(np.array_equal(bl, se.bl_exact.to_numpy()) and np.array_equal(fa, se.shots_exact_up.to_numpy()))
        valid[f"bl_{e}"], valid[f"fa_{e}"] = bl, fa
    chk["rebuild_matches_stored"] = valid["0.9"] and valid["eps_safe"]
    if not chk["rebuild_matches_stored"]:
        return None, chk | {"status": "FAIL"}
    gl = spec["chunk_index"] % GL_EVERY == 0
    bS = bayes_cells(chunk + ovl, specs[:B] + specs[B:], n, T, gl)
    bH = bayes_cells(shots, specs[:B], n, T, gl)
    meta = st[st.eps == "0.9"]
    out = pd.DataFrame({"shard_id": spec["shard_id"], "trial": np.arange(T), "phase_id": meta.phase_id.to_numpy(),
                        "stratum": meta.stratum.to_numpy(), "best": best, "k_up": k_up,
                        "bl_ok_0.9": valid["bl_0.9"], "bl_ok_eps_safe": valid["bl_eps_safe"],
                        "faith_shots_ok_0.9": valid["fa_0.9"], "faith_shots_ok_eps_safe": valid["fa_eps_safe"]})
    for tag, r in (("static", bS), ("shots", bH)):
        for k, w in r.items():
            out[f"{tag}_{k}"] = w
    return out, chk | {"status": "PASS", "gl_sample": gl, "seconds": round(time.time() - t0, 1)}


def _work(cfg, spec, out_dir):
    df, chk = replay_shard(cfg, spec)
    if df is not None:
        df.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    return chk


def boot(x: pd.Series, cl: pd.Series) -> dict:
    cm = x.astype(float).groupby(cl).mean().to_numpy()
    rng = np.random.default_rng(0)
    lo, hi = np.quantile(cm[rng.integers(0, len(cm), (5000, len(cm)))].mean(axis=1), [0.025, 0.975])
    return {"est_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)], "clusters": int(len(cm))}


def summarize(run: Path, man: dict) -> dict:
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    ok = lambda tag, k: d[f"{tag}_{k}"] == d.best  # noqa: E731
    g = d[d.static_gl128 >= 0]
    out = {"design": "docs/DECISIONS.md D-055", "label": "EXPLORATORY (analysis-only replay of frozen ES1, n=12)",
           "run": run.relative_to(REPO_ROOT).as_posix(), "shards": man["shards_passed"], "trials": int(len(d)),
           "agreement": {"mid6_vs_mid8_static": float((d.static_mid6 == d.static_mid8).mean()),
                         "mid6_vs_mid8_shots": float((d.shots_mid6 == d.shots_mid8).mean()),
                         "gl128_vs_mid8_static": float((g.static_gl128 == g.static_mid8).mean()),
                         "gl128_vs_mid8_shots": float((g.shots_gl128 == g.shots_mid8).mean()), "gl_trials": int(len(g)),
                         "grid3_vs_mid8_static": float((d.static_grid3 == d.static_mid8).mean())},
           "rates": {"bayes_static_mid8": float(ok("static", "mid8").mean()), "bayes_shots_mid8": float(ok("shots", "mid8").mean()),
                     "bl_0.9": float(d["bl_ok_0.9"].mean()), "bl_eps_safe": float(d["bl_ok_eps_safe"].mean()),
                     "faith_shots_0.9": float(d["faith_shots_ok_0.9"].mean()), "faith_shots_eps_safe": float(d["faith_shots_ok_eps_safe"].mean())},
           "Q": {}, "S4": {}}
    bS, bH = ok("static", "mid8").astype(float), ok("shots", "mid8").astype(float)
    out["Q"]["bayesStatic_minus_bayesShots"] = boot(bS - bH, d.phase_id)
    s4 = d.stratum == "S4_uniform"
    out["S4"]["bayesStatic_minus_bayesShots_pts"] = 100 * float((bS - bH)[s4].mean())
    for e in ("0.9", "eps_safe"):
        bl, fa = d[f"bl_ok_{e}"].astype(float), d[f"faith_shots_ok_{e}"].astype(float)
        out["Q"][f"bl_minus_bayesStatic_{e}"] = boot(bl - bS, d.phase_id)
        out["Q"][f"bl_minus_bayesShots_{e}"] = boot(bl - bH, d.phase_id)
        out["Q"][f"bayesShots_minus_faithShots_{e}"] = boot(bH - fa, d.phase_id)
        out["Q"][f"ES1_delta_reproduced_{e}"] = boot(bl - fa, d.phase_id)
        out["S4"][f"bl_minus_bayesShots_{e}_pts"] = 100 * float((bl - bH)[s4].mean())
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-workers", type=int, default=10)
    ap.add_argument("--limit", type=int, default=0, help="first N n=12 shards only (pilot)")
    args = ap.parse_args()
    idn = part_a()
    if not idn["match_D049"] or idn["git_changed_since_freeze"]:
        raise SystemExit("ABORT: frozen ES1 code differs from D-049")
    man0 = json.loads((FROZEN_RUN / "manifest.json").read_text(encoding="utf-8"))
    cfg = man0["config"]
    specs = [s for s in ES.shard_specs(cfg) if sum(s["widths"]) == 12]
    if args.limit:
        specs = specs[:args.limit]
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.limit else "")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    t0, res = time.time(), []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, cfg, s, str(out_dir)) for s in specs]
        for f in as_completed(futs):
            res.append(f.result())
            if len(res) % 50 == 0:
                print(f"{len(res)}/{len(specs)} ({time.time() - t0:.0f}s)", flush=True)
    passed = sum(r["status"] == "PASS" for r in res)
    man = {"design": "docs/DECISIONS.md D-055", "label": "EXPLORATORY analysis-only replay of frozen ES1 (n=12)",
           "frozen_run": FROZEN_RUN.relative_to(REPO_ROOT).as_posix(), "frozen_config_hash": man0["config_hash"],
           "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16]
                              for f in list(FROZEN_FILES) + ["research/analysis/scripts/es1_bayes_replay.py",
                                                             "research/analysis/scripts/d1r_refine.py"]},
           "levels": {"mid": list(MID_LEVELS), "grid": GRID_LEVEL, "gl_nodes": 128, "gl_every_chunk_index": GL_EVERY},
           "workers": args.max_workers, "wall_seconds": round(time.time() - t0, 1),
           "shards_requested": len(specs), "shards_passed": passed, "checks": sorted(res, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"run": out_dir.relative_to(REPO_ROOT).as_posix(), "passed": passed, "requested": len(specs),
                      "failed": [r for r in res if r["status"] != "PASS"][:5]}, indent=1))
    if passed == len(specs) and not args.limit:
        summ = summarize(out_dir, man)
        OUT_JSON.write_text(json.dumps(summ, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
