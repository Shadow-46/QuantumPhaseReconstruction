"""ES classical-cost profile (DECISIONS D-053). Timing only: synthetic uniform phases from a fresh seed, never the ES1
test pool; no success rate from this script is reported or used.

Runs the frozen es_shard (run_es_pilot.py, unchanged) on [4]*B partitions and records, per trial:
  sec_bl_decode_per_trial   awqpe_bl decode of the STATIC arm (the method's whole classical work besides sampling);
  sec_shots_path_per_trial  the round-robin comparator path, decoded by faithful AWQPE after every batch (evaluation
                            scaffolding of the comparison, not part of the method);
  peak_mb                   tracemalloc peak of the whole shard (sampling, both arms, comparator, scoring).
Above n of about 40 the float64 phase limits the simulator's outcome fidelity (frac(2^k phi) loses bits); timings are
unaffected, but no outcome from those registers is meaningful.

    python -m research.analysis.scripts.es_profile --n 12 16 24 32 40 48 --phases 1000 --repeats 3
"""

from __future__ import annotations

import argparse
import json
import time
import tracemalloc

import numpy as np

from research.awqpe import run_es_pilot as ES
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "es_profile_D053.json"
CFG = {"experiment_id": "es_profile", "master_seed": 20261099, "replicates": 1, "chunk_shots": 8, "batch": 4,
       "local_tau": 0.5, "max_extra_batches_per_chunk": 8}


def microbench(ns, T: int = 2000, repeats: int = 15) -> dict:
    """Minimum over interleaved repeats of the per-trial time of awqpe_bl (STATIC: an O-ext batch at every boundary) and
    faithful AWQPE, on random counts for [4]*B partitions. Contention-robust scaling measurement."""
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    rng = np.random.default_rng(0)
    setups, times = {}, {}
    for n in ns:
        B = n // 4
        ch = [rng.multinomial(8, np.ones(16) / 16, size=T) for _ in range(B)]
        jit = [rng.random((T, 16)) * 0.5 for _ in range(B)]
        ext = {j: (rng.multinomial(4, np.ones(32) / 32, size=T), 1, np.ones(T, bool), rng.random((T, 32)) * 0.5) for j in range(B - 1)}
        setups[n], times[n] = ([4] * B, ch, jit, ext), ([], [])
    for _ in range(repeats):
        for n, (w, ch, jit, ext) in setups.items():
            t = time.perf_counter()
            awqpe_bl_decode(ch, w, 0.9, jit, ext)
            times[n][0].append(time.perf_counter() - t)
            t = time.perf_counter()
            awqpe_vectorised(ch, w, 0.9, jitter=jit)
            times[n][1].append(time.perf_counter() - t)
    x = np.array(list(times), dtype=float)
    bl = np.array([min(v[0]) for v in times.values()]) / T * 1e6
    fa = np.array([min(v[1]) for v in times.values()]) / T * 1e6
    return {"n": x.astype(int).tolist(), "awqpe_bl_us_per_trial": bl.round(4).tolist(), "faithful_us_per_trial": fa.round(4).tolist(),
            "loglog_slope": {"awqpe_bl": float(np.polyfit(np.log(x), np.log(bl), 1)[0]),
                             "faithful": float(np.polyfit(np.log(x), np.log(fa), 1)[0])}}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, nargs="+", default=[12, 16, 24, 32, 40, 48])
    ap.add_argument("--phases", type=int, default=1000)
    ap.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args()
    rng = np.random.default_rng(20261099)
    rows = []
    for n in args.n:
        widths = [4] * (n // 4)
        phis = rng.random(args.phases)
        spec = {"shard_id": f"profile_n{n}", "widths": widths, "chunk_index": 1,  # chunk 1: skips the n=12 P6 check
                "phases": [{"phase_id": i, "stratum": "uniform", "phi": float(p)} for i, p in enumerate(phis)]}
        reps = []
        for _ in range(args.repeats):
            tracemalloc.start()
            t0 = time.perf_counter()
            out = ES.es_shard(CFG, spec)
            wall = time.perf_counter() - t0
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            s = out[(out.arm == "STATIC") & (out.eps == "0.9")]
            reps.append({"bl_us": 1e6 * float(s.sec_bl_decode_per_trial.iloc[0]),
                         "shots_path_us": 1e6 * float(out.sec_shots_path_per_trial.iloc[0]),
                         "comparator_batches": int(s.k_up.iloc[0]), "shard_wall_s": wall, "peak_mb": peak / 2**20})
        med = {k: float(np.median([r[k] for r in reps])) for k in reps[0]}
        rows.append({"n": n, "B": len(widths), "trials": args.phases, **med})
        print(rows[-1], flush=True)
    ns = np.array([r["n"] for r in rows], dtype=float)
    fit = {k: float(np.polyfit(np.log(ns), np.log([r[k] for r in rows]), 1)[0]) for k in ("bl_us", "shots_path_us", "shard_wall_s")}
    micro = microbench(range(12, 53, 4))
    out = {"label": "ES classical-cost profile (D-053), timing only; synthetic phases, not the test pool",
           "note": "numpy vectorised over trials; per-trial = total / trials. The shard rows are medians of repeats on a machine "
                   "shared with a concurrent 10-worker job and are noisy; the decoder micro-benchmark (minimum of 15 interleaved "
                   "repeats on random counts) is the scaling measurement",
           "rows": rows, "loglog_slope_vs_n": fit, "decoder_microbench": micro}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(fit))


if __name__ == "__main__":
    main()
