"""D-064 runtime benchmark (descriptive; DECISIONS D-064). Median wall-clock decode time per trial on this machine for
the trellis (D = 12, 16), carry-aware stitching, faithful AWQPE, awqpe_bl, our reimplementation of the arXiv:2509.05010
stitching (on its shifted tiling) and the SMC decoder, for n = 8..40 ([4]^B, 8 shots per window, one 4-shot O-ext
batch per boundary). Trellis table construction is timed separately. Run on an otherwise idle machine.

    python -m research.analysis.scripts.d064_runtime [--smc N]
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from datetime import date
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO / "research" / "overlap" / "configs" / "d064_test.yaml"
OUT = REPO / "research" / "analysis" / "tables" / "d064_runtime_DESCR.json"
NS = (8, 12, 16, 20, 24, 28, 32, 36, 40)  # the simulator caps n at 40 (geometry.MAX_N)
TRIALS = 200
REPS = 5  # each timing is the median of REPS repeated batch decodes


def _time(f, reps=REPS):
    """Median wall-clock time of `reps` repeated calls (robust to background load), and the last result."""
    ts = []
    for _ in range(reps):
        t = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t)
    return float(np.median(ts)), r


def main(argv=None):
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    from research.awqpe.sim.seeds import stable_int
    from research.awqpe.verification.theory import safe_epsilon
    from research.overlap import geometry as G
    from research.overlap import shukla_vedula as SVD
    from research.overlap import smc
    from research.overlap.arms import _stitch_used, cell_windows
    from research.overlap.d064 import d064_phase_pool
    from research.overlap.likelihood import _table
    from research.overlap.sim import Simulator
    from research.overlap.trellis import Trellis

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--smc", type=int, default=10000)
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    seed = int(cfg["runtime_master_seed"])
    rows = []
    for n in NS:
        cw = cell_windows(n, 4)
        chunks, ext = cw["chunks"], cw["ext"]
        B = len(chunks)
        tab = d064_phase_pool([4] * B, TRIALS // 3 + 1, seed, cfg["strata"], split="dev", own_config=CONFIG).iloc[:TRIALS]
        sim = Simulator(n, seed, [stable_int(f"4x{B}:{p}") for p in tab.phase_id], phases=tab.phi.to_numpy())
        T = sim.T
        full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
        base = [sim.prefix_counts(c, full(8)) for c in chunks]
        ecnt = [sim.prefix_counts(w, full(4)) for w in ext]
        wins, cnt = chunks + ext, base + ecnt
        r = {"n": n, "trials": T}
        for D in (12, 16):
            _table.cache_clear()
            t0 = time.perf_counter()
            tr = Trellis(wins, D, None, n=n)
            tr.cell_map([c[:1] for c in cnt])
            r[f"trellis_D{D}_tables_s"] = time.perf_counter() - t0
            dt, _ = _time(lambda: tr.cell_map(cnt))
            r[f"trellis_D{D}_ms_per_trial"] = 1e3 * dt / T
        dt, _ = _time(lambda: _stitch_used(wins, cnt, n, None))
        r["stitch_top2_ms_per_trial"] = 1e3 * dt / T
        jit = [np.zeros((T, c.M)) for c in chunks]
        dt, _ = _time(lambda: awqpe_vectorised(base, [4] * B, safe_epsilon([4] * B), jitter=jit))
        r["faithful_ms_per_trial"] = 1e3 * dt / T
        ex = {j: (ecnt[j], 1, np.ones(T, dtype=bool), np.zeros((T, ext[j].M))) for j in range(B - 1)}
        dt, _ = _time(lambda: awqpe_bl_decode(base, [4] * B, 0.9, jit, ex))
        r["awqpe_bl_ms_per_trial"] = 1e3 * dt / T
        d_sv = G.shifted(n, 4, 2)
        sv_cnt = [sim.prefix_counts(w, full(8)) for w in d_sv.windows]
        dt, _ = _time(lambda: SVD.decode(d_sv, sv_cnt))
        r["sv_decoder_ms_per_trial"] = 1e3 * dt / T
        k = min(T, 40)
        dt, _ = _time(lambda: smc.decode(wins, [c[:k] for c in cnt], n, args.smc, [seed, 1]))
        r[f"smc_{args.smc}_ms_per_trial"] = 1e3 * dt / k
        rows.append(r)
        print(json.dumps({kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in r.items()}), flush=True)
    out = {"label": "DESCRIPTIVE (D-064 runtime benchmark; this machine)", "design": "docs/DECISIONS.md D-064",
           "date": date.today().isoformat(), "machine": {"platform": platform.platform(), "processor": platform.processor(),
                                                        "python": platform.python_version()},
           "smc_particles": args.smc, "timing": f"median of {REPS} repeated batch decodes per entry", "rows": rows}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
