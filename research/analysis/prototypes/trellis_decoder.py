"""Finite-precision chain ("trellis") cell-MAP decoder for windowed QPE. EXPLORATORY PROTOTYPE (DECISIONS D-056).

Not a production decoder. Derivation: docs/TRELLIS_FEASIBILITY_REPORT.md, section 2. Summary:
  psi = phi + 2^-(n+1) (mod 1); c = floor(2^n psi) = round(2^n phi) mod 2^n; v = frac(2^n psi).
  Partial phases r_l = ((c mod 2^(4l)) + v) / 2^(4l), l = 1..B (B = n/4), with r_(l+1) = (d_l + r_l)/16 exactly.
  A block at offset k = n - 4l observes frac(2^k phi) = r_l - 2^-(4l+1) (mod 1).
  State s_l = floor(2^D r_l); exact transition s_(l+1) = d_l * 2^(D-4) + floor(s_l / 16).
  Truncated model T_D: emissions evaluated at r_hat = (s + 1/2) / 2^D; residual v summed over 2^(D-4) bins.
  cell_map() returns argmax_c L_D(c) exactly (residual groups summed before digits are maximised).

Only partitions of 4-bit chunks are supported (every block offset a multiple of 4); D must be a multiple of 4, >= 8.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from research.awqpe.decode.likelihood import LOG_FLOOR
from research.awqpe.model.kernel import block_probabilities

CHUNK = 4


def _lse(a: np.ndarray, axis: int) -> np.ndarray:
    m = a.max(axis=axis, keepdims=True)
    m = np.where(np.isfinite(m), m, 0.0)
    return np.squeeze(m, axis) + np.log(np.exp(a - m).sum(axis=axis))


@lru_cache(maxsize=256)
def _log_table(n: int, D: int, level: int, width: int) -> np.ndarray:
    """log max(p(y | r_hat), LOG_FLOOR) for every state midpoint at `level`; shape (2^D, 2^width). Trial-independent."""
    k = n - CHUNK * level
    r_hat = (np.arange(1 << D, dtype=np.float64) + 0.5) / float(1 << D)
    theta = np.mod(r_hat - 2.0 ** -(CHUNK * level + 1), 1.0)  # frac(2^k phi)
    p = block_probabilities(np.ldexp(theta, -k), k, width)    # same evaluation path as the frozen grid table
    return np.ascontiguousarray(np.log(np.maximum(p, LOG_FLOOR)))


class ChainDecoder:
    def __init__(self, n: int, D: int):
        if n % CHUNK or n < CHUNK:
            raise ValueError("n must be a positive multiple of 4")
        if D % CHUNK or D < 8:
            raise ValueError("D must be a multiple of 4 and at least 8")
        self.n, self.D, self.B = int(n), int(D), int(n) // CHUNK
        self.S = 1 << self.D

    def level_of(self, offset: int) -> int:
        if (self.n - offset) % CHUNK or not 0 <= offset <= self.n - CHUNK:
            raise ValueError(f"block offset {offset} is not a chunk offset of n={self.n}")
        return (self.n - offset) // CHUNK

    def emissions(self, blocks) -> np.ndarray:
        """blocks: iterable of (BlockSpec-like with .offset/.width, counts (T, 2^width)). Returns E (B+1, T, 2^D); E[0] unused."""
        blocks = list(blocks)
        T = np.atleast_2d(blocks[0][1]).shape[0]
        E = np.zeros((self.B + 1, T, self.S))
        for spec, counts in blocks:
            c = np.atleast_2d(np.asarray(counts, dtype=np.float64))
            if c.shape != (T, 1 << spec.width):
                raise ValueError(f"counts shape {c.shape} does not match T={T}, width={spec.width}")
            if not c.any():
                continue
            lvl = self.level_of(spec.offset)
            E[lvl] += c @ _log_table(self.n, self.D, lvl, spec.width).T
        return E

    def _run(self, E: np.ndarray, sum_residual: bool):
        T, D, B = E.shape[1], self.D, self.B
        lo = 1 << (D - CHUNK)
        alpha = E[1].copy()
        bps = []
        for l in range(1, B):
            a3 = alpha.reshape(T, lo, 16)
            if l <= D // CHUNK - 1:  # dropping a residual (v) group
                red = _lse(a3, 2) if sum_residual else a3.max(axis=2)
                bps.append(None)
            else:  # dropping digit d_(l - D/4)
                red = a3.max(axis=2)
                bps.append(a3.argmax(axis=2).astype(np.uint8))
            alpha = np.tile(red, (1, 16)) + E[l + 1]
        vb = max(0, D - CHUNK * B)  # residual bits still in the final state
        a = alpha.reshape(T, 1 << (D - vb), 1 << vb)
        fin = _lse(a, 2) if sum_residual else a.max(axis=2)
        g = fin.argmax(axis=1)
        value = fin[np.arange(T), g] - (D - CHUNK) * np.log(2.0)  # include the residual-bin weight 2^-(D-4)
        return g, value, bps, vb

    def _cell(self, g, bps, vb) -> np.ndarray:
        D, B = self.D, self.B
        T = len(g)
        if vb > 0:
            return g.astype(np.int64)  # final digit part holds all B digits
        mask = (1 << (D - CHUNK)) - 1
        s = g.astype(np.int64).copy()
        c = s << (CHUNK * (B - D // CHUNK))  # digits d_(B-1) .. d_(B-D/4)
        rows = np.arange(T)
        for l in range(B - 1, D // CHUNK - 1, -1):  # transitions l -> l+1 that dropped digit d_(l - D/4)
            s_hi = s & mask
            low = bps[l - 1][rows, s_hi].astype(np.int64)
            c |= low << (CHUNK * (l - D // CHUNK))
            s = (s_hi << CHUNK) | low
        return c

    def cell_map(self, E: np.ndarray):
        """Exact argmax_c L_D(c) (marginal MAP: residual summed, digits maximised). Returns (cells, log L_D at the cell)."""
        g, value, bps, vb = self._run(E, sum_residual=True)
        return self._cell(g, bps, vb), value

    def joint_map(self, E: np.ndarray):
        """Viterbi contrast: argmax over (c, residual bin) jointly; returns the cell of the best path."""
        g, value, bps, vb = self._run(E, sum_residual=False)
        return self._cell(g, bps, vb), value

    def log_mass_bruteforce(self, E: np.ndarray, cells: np.ndarray | None = None) -> np.ndarray:
        """log L_D(c) by direct enumeration of (c, residual bin) on the same truncated model. Shape (T, n_cells). Tests only."""
        D, B, T = self.D, self.B, E.shape[1]
        cells = np.arange(1 << self.n, dtype=np.int64) if cells is None else np.asarray(cells, dtype=np.int64)
        w = np.arange(1 << (D - CHUNK), dtype=np.int64)
        out = np.empty((T, len(cells)))
        for i, c in enumerate(cells):
            s = ((c & 15) << (D - CHUNK)) + w
            tot = E[1][:, s]
            for l in range(1, B):
                s = (((c >> (CHUNK * l)) & 15) << (D - CHUNK)) + (s >> CHUNK)
                tot = tot + E[l + 1][:, s]
            out[:, i] = _lse(tot, 1) - (D - CHUNK) * np.log(2.0)
        return out
