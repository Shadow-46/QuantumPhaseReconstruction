"""Runtime/memory scaling of the trellis prototype (D-056). Timing only: synthetic counts, no success rates reported.

ES1-like design per register: 8 shots per 4-bit chunk, one 4-shot O-ext (width 5) per boundary. n in {12..60}
(int64 cells limit n <= 62), D in {8, 12, 16}. Reports ms per trial (batched over trials), the size of the cached
log-probability tables, and the tracemalloc peak of a decode.

    python -m research.analysis.prototypes.trellis_profile
"""

from __future__ import annotations

import json
import time
import tracemalloc

import numpy as np

from research.analysis.prototypes import trellis_decoder as TD
from research.awqpe.blocks.geometry import extension_block, partition_blocks
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "trellis_profile_EXPLORATORY.json"
NS, DS, T, REPEATS = (12, 16, 24, 32, 48, 60), (8, 12, 16), 50, 3


def main() -> None:
    rng = np.random.default_rng(20261013)
    rows = []
    for D in DS:
        for n in NS:
            ch = partition_blocks([4] * (n // 4))
            specs = ch + [extension_block(c, 1) for c in ch[:-1]]
            blocks = [(s, rng.multinomial(8 if s.width == 4 else 4, np.ones(s.M) / s.M, size=T)) for s in specs]
            dec = TD.ChainDecoder(n, D)
            dec.cell_map(dec.emissions(blocks))  # warm the table cache (tables are trial-independent)
            times = []
            for _ in range(REPEATS):
                t0 = time.perf_counter()
                dec.cell_map(dec.emissions(blocks))
                times.append(time.perf_counter() - t0)
            tracemalloc.start()
            dec.cell_map(dec.emissions(blocks))
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            table_mb = sum(TD._log_table(n, D, dec.level_of(s.offset), s.width).nbytes for s in specs) / 2**20
            rows.append({"n": n, "D": D, "ms_per_trial": 1e3 * min(times) / T, "decode_peak_mb_T50": peak / 2**20,
                         "tables_mb": table_mb})
            print(rows[-1], flush=True)
            TD._log_table.cache_clear()
    fits = {}
    for D in DS:
        r = [x for x in rows if x["D"] == D]
        fits[f"D{D}"] = float(np.polyfit(np.log([x["n"] for x in r]), np.log([x["ms_per_trial"] for x in r]), 1)[0])
    out = {"label": "trellis prototype scaling (D-056), timing only; synthetic counts", "T_batch": T, "repeats": REPEATS,
           "note": "machine may be shared with other jobs; minimum of repeats; tables cached and trial-independent",
           "rows": rows, "loglog_slope_ms_vs_n": fits}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(fits))


if __name__ == "__main__":
    main()
