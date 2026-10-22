"""Generalised chain ("trellis") decoder for any set of windows (docs/OVERLAP_THEORY.md section 5).

Derivation (generalises docs/TRELLIS_FEASIBILITY_REPORT.md section 2 from 4-bit chunks to arbitrary offsets):
  psi = phi + 2^-(n+1) (mod 1), c = floor(2^n psi) = round(2^n phi) mod 2^n, v = frac(2^n psi).
  Levels are the distinct window offsets sorted descending, k^(1) > k^(2) > ... > k^(L) = 0, with a_j = n - k^(j).
  The partial phase at level j is r_j = frac(2^(k^(j)) psi) = ((c mod 2^(a_j)) + v) / 2^(a_j); every window at offset
  k^(j) emits on r_j - 2^(k^(j) - n - 1).
  State s_j = floor(2^D r_j) (the top D bits of r_j). Between levels j and j+1 the chain prepends the b_j = a_(j+1) - a_j
  new digit bits of c and drops the low b_j bits: s' = d * 2^(D - b) + floor(s / 2^b), exactly.
  Truncated model T_D: emissions at the bin midpoints r_hat = (s + 1/2) / 2^D; the residual v is represented by the
  R = D - a_1 low bits of s_1 and summed with weight 2^-R.

Group rule (documented choice). Residual bits sit below every digit bit in the state, so they always leave first. A
step of b bits is split into at most two emission-free sub-steps so that every dropped group is pure: first the
min(b, residual bits left) residual bits (summed), then the remaining digit bits (maximised with a b-bit backpointer).
The transition composes exactly (prepending d_low then d_high equals prepending d_high * 2^r + d_low). Every
summation is therefore inside every maximisation, which is the valid elimination order for max_c sum_v, and cell_map
returns exactly argmax_c L_D(c). For the [4]^B partitions of the prototype with D a multiple of 4 the schedule is the
prototype's and the float operations are identical.

Memory: emissions are formed one level at a time (O(T 2^D) floats live), plus uint8 backpointers of
sum over digit sub-steps of 2^(D-b) bytes per trial and the cached tables. marginals() keeps one forward vector per level
(O(L T 2^D)), which it needs for the backward pass.

Requirements: D >= a_1 = n - (largest offset) (the least significant level must fit in the state) and every step
b_j <= D. Ties in a maximisation take the lowest index (numpy argmax).
"""

from __future__ import annotations

import numpy as np

from research.awqpe.model.noise import NoiseSpec
from research.overlap.geometry import Design
from research.overlap.likelihood import log_table

LOG2 = np.log(2.0)


def _lse(a: np.ndarray, axis: int) -> np.ndarray:
    m = a.max(axis=axis, keepdims=True)
    m = np.where(np.isfinite(m), m, 0.0)
    return np.squeeze(m, axis) + np.log(np.exp(a - m).sum(axis=axis))


class Trellis:
    """Chain decoder for one window list. counts are given in the order of `windows` (Design order for a Design)."""

    def __init__(self, design, D: int = 16, noise: NoiseSpec | None = None, n: int | None = None):
        if isinstance(design, Design):
            self.windows, self.n = list(design.windows), int(design.n)
        else:
            if n is None:
                raise ValueError("n is required when a window list is given")
            self.windows, self.n = list(design), int(n)
        self.D, self.noise, self.S = int(D), noise, 1 << int(D)
        n, D = self.n, self.D
        self.offsets = sorted({w.offset for w in self.windows}, reverse=True)
        if self.offsets[-1] != 0:
            raise ValueError("the most significant window must have offset 0")
        self.a = [n - k for k in self.offsets]
        if any(a < 1 for a in self.a):
            raise ValueError("window offsets must be below n")
        self.L = len(self.offsets)
        self.level_windows = [[i for i, w in enumerate(self.windows) if w.offset == k] for k in self.offsets]
        if self.a[0] > D:
            raise ValueError(f"D = {D} is smaller than the least significant level's {self.a[0]} bits")
        self.R = D - self.a[0]  # residual bits (v) in the initial state
        res = self.R
        self.schedule = []  # per step j -> j+1: list of (bits, "res" | "dig")
        for j in range(self.L - 1):
            b = self.a[j + 1] - self.a[j]
            if b > D:
                raise ValueError(f"step of {b} bits exceeds D = {D}")
            r = min(b, res)
            subs = ([(r, "res")] if r else []) + ([(b - r, "dig")] if b - r else [])
            res -= r
            self.schedule.append(subs)
        self.vb = res  # residual bits still in the final state (= max(0, D - n))

    # ------------------------------------------------------------------ emissions
    def _counts(self, counts):
        counts = [np.atleast_2d(np.asarray(c, dtype=np.float64)) for c in counts]
        if len(counts) != len(self.windows):
            raise ValueError("one counts array per window is required")
        T = counts[0].shape[0]
        for w, c in zip(self.windows, counts):
            if c.shape != (T, w.M):
                raise ValueError(f"counts shape {c.shape} does not match T={T}, width={w.width}")
        return counts, T

    def emission(self, j: int, counts, T: int) -> np.ndarray:
        """Sum over the windows at level j (input order) of counts @ log_table.T; shape (T, 2^D)."""
        E = np.zeros((T, self.S))
        for i in self.level_windows[j]:
            c = counts[i]
            if not c.any():
                continue
            E += c @ log_table(self.windows[i], self.D, self.n, self.noise).T
        return E

    # ------------------------------------------------------------------ max-sum / sum-max recursion
    def _run(self, counts, sum_residual: bool):
        counts, T = self._counts(counts)
        D = self.D
        alpha = self.emission(0, counts, T)
        bps = []  # (bits, backpointer (T, 2^(D-b)) uint8, c-bit position of the dropped group)
        pos = self.a[0] - D  # c-bit index of the lowest state bit (negative: residual)
        for j, subs in enumerate(self.schedule):
            for b, kind in subs:
                a3 = alpha.reshape(T, 1 << (D - b), 1 << b)
                if kind == "res":
                    red = _lse(a3, 2) if sum_residual else a3.max(axis=2)
                else:
                    red = a3.max(axis=2)
                    bps.append((b, a3.argmax(axis=2).astype(np.uint8), pos))
                alpha = np.tile(red, (1, 1 << b))
                pos += b
            alpha = alpha + self.emission(j + 1, counts, T)
        vb = self.vb
        a = alpha.reshape(T, 1 << (D - vb), 1 << vb)
        fin = _lse(a, 2) if sum_residual else a.max(axis=2)
        g = fin.argmax(axis=1)
        value = fin[np.arange(T), g] - self.R * LOG2  # include the residual-bin weight 2^-R
        return g, value, bps, pos + vb

    def _cell(self, g, bps, pos_digits) -> np.ndarray:
        rows = np.arange(len(g))
        s = g.astype(np.int64)
        c = s << pos_digits
        if self.vb > 0:
            return c  # every dropped group was residual; the final digit part is the whole cell
        for b, bp, p in reversed(bps):
            hi = s & ((1 << (self.D - b)) - 1)
            low = bp[rows, hi].astype(np.int64)
            c |= low << p
            s = (hi << b) | low
        return c

    def cell_map(self, counts):
        """Exact argmax_c L_D(c) (residual summed, digits maximised). Returns (cells, log L_D at the cell)."""
        g, value, bps, p = self._run(counts, sum_residual=True)
        return self._cell(g, bps, p), value

    def joint_map(self, counts):
        """Viterbi contrast: argmax over (cell, residual bin) jointly; returns the cell of the best path."""
        g, value, bps, p = self._run(counts, sum_residual=False)
        return self._cell(g, bps, p), value

    # ------------------------------------------------------------------ forward-backward
    def marginals(self, counts, states: bool = False) -> dict:
        """Sum-product posterior (uniform prior) of every digit group: group 0 is c bits [0, a_1), group j is
        c bits [a_j, a_(j+1)). Returns {"groups": [(lo, bits, P (T, 2^bits))], "log_evidence": log sum_c L_D(c)} and,
        with states=True, "states": posterior over the state at every level (T, 2^D)."""
        counts, T = self._counts(counts)
        D = self.D
        E = [self.emission(j, counts, T) for j in range(self.L)]
        alphas = [E[0]]
        for j in range(self.L - 1):
            b = self.a[j + 1] - self.a[j]
            red = _lse(alphas[-1].reshape(T, 1 << (D - b), 1 << b), 2)
            alphas.append(np.tile(red, (1, 1 << b)) + E[j + 1])
        Z = _lse(alphas[-1], 1)
        beta = np.zeros((T, self.S))
        posts = [None] * self.L
        posts[-1] = np.exp(alphas[-1] - Z[:, None])
        for j in range(self.L - 2, -1, -1):
            b = self.a[j + 1] - self.a[j]
            x = _lse((E[j + 1] + beta).reshape(T, 1 << b, 1 << (D - b)), 1)  # sum over the prepended digit
            beta = np.repeat(x, 1 << b, axis=1)  # beta_j(s) = x[s >> b]
            posts[j] = np.exp(alphas[j] + beta - Z[:, None])
        groups = [(0, self.a[0], posts[0].reshape(T, 1 << self.a[0], 1 << self.R).sum(axis=2))]
        for j in range(self.L - 1):
            b = self.a[j + 1] - self.a[j]
            groups.append((self.a[j], b, posts[j + 1].reshape(T, 1 << b, 1 << (D - b)).sum(axis=2)))
        out = {"groups": groups, "log_evidence": Z - self.R * LOG2}
        if states:
            out["states"] = posts
        return out

    def r_midpoints(self, j: int) -> np.ndarray:
        """frac(2^k phi) at the state midpoints of level j (what windows at offset k^(j) see), shape (2^D,)."""
        r_hat = (np.arange(self.S, dtype=np.float64) + 0.5) / self.S
        return np.mod(r_hat - 2.0 ** (self.offsets[j] - self.n - 1), 1.0)

    # ------------------------------------------------------------------ test reference
    def log_mass_bruteforce(self, counts, cells=None, chunk: int = 64) -> np.ndarray:
        """log L_D(c) by direct enumeration of (cell, residual bin) on the same truncated model; (T, n_cells). Tests only.

        With X = c * 2^R + w, the level-j state is (X mod 2^(a_j + R)) >> (a_j - a_1), independent of the recursion."""
        counts, T = self._counts(counts)
        E = [self.emission(j, counts, T) for j in range(self.L)]
        cells = np.arange(1 << self.n, dtype=np.int64) if cells is None else np.asarray(cells, dtype=np.int64)
        w = np.arange(1 << self.R, dtype=np.int64)
        out = np.empty((T, len(cells)))
        for a0 in range(0, len(cells), chunk):
            cc = cells[a0:a0 + chunk]
            X = (cc[:, None] << self.R) + w[None, :]
            tot = np.zeros((T,) + X.shape)
            for j in range(self.L):
                s = (X & ((1 << (self.a[j] + self.R)) - 1)) >> (self.a[j] - self.a[0])
                tot += E[j][:, s]
            out[:, a0:a0 + chunk] = _lse(tot, 2) - self.R * LOG2
        return out

    def joint_log_weights_bruteforce(self, counts) -> np.ndarray:
        """log weight of every (cell, residual bin), shape (T, 2^n, 2^R). Tests only (tiny n)."""
        counts, T = self._counts(counts)
        E = [self.emission(j, counts, T) for j in range(self.L)]
        X = (np.arange(1 << self.n, dtype=np.int64)[:, None] << self.R) + np.arange(1 << self.R, dtype=np.int64)[None, :]
        tot = np.zeros((T,) + X.shape)
        for j in range(self.L):
            tot += E[j][:, (X & ((1 << (self.a[j] + self.R)) - 1)) >> (self.a[j] - self.a[0])]
        return tot


# ---------------------------------------------------------------------- functional API
def cell_map(design, counts, D: int = 16, noise: NoiseSpec | None = None):
    return Trellis(design, D, noise).cell_map(counts)


def joint_map(design, counts, D: int = 16, noise: NoiseSpec | None = None):
    return Trellis(design, D, noise).joint_map(counts)


def marginals(design, counts, D: int = 16, noise: NoiseSpec | None = None, states: bool = False):
    return Trellis(design, D, noise).marginals(counts, states)


def log_mass_bruteforce(design, counts, D: int = 16, noise: NoiseSpec | None = None, cells=None):
    return Trellis(design, D, noise).log_mass_bruteforce(counts, cells)
