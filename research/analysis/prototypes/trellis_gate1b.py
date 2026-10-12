"""Gate 1(b) of D-056: convergence of the trellis cell-MAP (D = 8, 12, 16) to exhaustive exact-model cell-MAP.

Synthetic ES1-like data (chunk and O-ext shots as below) with edge phases. Reference: 128-node Gauss-Legendre cell masses
over ALL 2^n cells (no candidate truncation); GL64 agreement reported as a check on the reference.

    python -m research.analysis.prototypes.trellis_gate1b
"""

from __future__ import annotations

import json

import numpy as np

from research.analysis.prototypes.trellis_decoder import ChainDecoder
from research.analysis.scripts.d1r_gl_check import gl_winner
from research.awqpe.blocks.geometry import extension_block, partition_blocks
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "trellis_gate1b_EXPLORATORY.json"
CASES = ((8, 300, 6, 3), (12, 60, 8, 4))  # n, trials, chunk shots, O-ext shots


def main() -> None:
    rng = np.random.default_rng(20261013)
    out = {"design": "docs/DECISIONS.md D-056 Gate 1(b)", "label": "EXPLORATORY synthetic convergence check", "cases": {}}
    for n, T, sc, se in CASES:
        ch = partition_blocks([4] * (n // 4))
        specs = ch + [extension_block(c, 1) for c in ch[:-1]]
        phi = rng.random(T)
        edges = [0.0, 1 - 2.0 ** -(n + 1) + 1e-13, 2.0 ** -(n + 1) - 1e-13, 2.0 ** -(n + 1) + 1e-13, 0.5, 1 - 1e-15]
        phi[: len(edges)] = edges
        blocks = [(s, np.stack([rng.multinomial(sc if s.width == 4 else se, p / p.sum())
                                for p in block_probabilities(phi, s.offset, s.width)])) for s in specs]
        best = best_nbit_integer(phi, n)
        cells = np.arange(1 << n)
        per = lambda t: [(s, c[t]) for s, c in blocks if c[t].sum() > 0]  # noqa: E731
        gl128 = np.array([gl_winner(per(t), cells, n, 128) for t in range(T)])
        gl64 = np.array([gl_winner(per(t), cells, n, 64) for t in range(T)])
        rec = {"trials": T, "gl64_vs_gl128": float(np.mean(gl64 == gl128)), "gl128_success": float(np.mean(gl128 == best))}
        for D in (8, 12, 16):
            dec = ChainDecoder(n, D)
            E = dec.emissions(blocks)
            c, _ = dec.cell_map(E)
            j, _ = dec.joint_map(E)
            rec[f"D{D}"] = {"cell_map_agree_gl128": float(np.mean(c == gl128)), "cell_map_success": float(np.mean(c == best)),
                            "joint_map_agree_gl128": float(np.mean(j == gl128)), "joint_map_success": float(np.mean(j == best))}
        out["cases"][f"n{n}"] = rec
        print(f"n{n}", json.dumps(rec), flush=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
