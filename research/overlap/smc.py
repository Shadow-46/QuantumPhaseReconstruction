"""Sequential Monte Carlo (particle-filter) Bayesian decoder for windowed phase estimation (DECISIONS D-064). Counts
only: it never sees the phase. A standard Bayesian baseline that, like the trellis, avoids a 2^n grid.

N particles start uniform on [0, 1). Windows are processed in increasing offset (coarse powers first); each window's
counts enter as one likelihood factor with the exact kernel K_M(frac(2^k phi) - y/M). After each window, if the
effective sample size falls below N/2, the particles are resampled (systematic) and moved by a Liu-West kernel on the
circle: d' = a d + h sigma eps, with d the wrapped offset from the weighted circular mean, sigma^2 the weighted
variance of d, h^2 = 1 - a^2 and a = 0.98. The estimate is the n-bit cell floor(2^n phi + 1/2) mod 2^n with the largest
particle weight.
"""

from __future__ import annotations

import numpy as np

LW_A = 0.98
LOG_FLOOR = 1e-300


def _kernel(M: int, theta: np.ndarray) -> np.ndarray:
    num = np.sin(M * np.pi * theta) ** 2
    den = (M * np.sin(np.pi * theta)) ** 2
    small = den < 1e-24
    return np.where(small, 1.0, num / np.where(small, 1.0, den))


def _systematic(w: np.ndarray, rng) -> np.ndarray:
    N = len(w)
    u = (rng.random() + np.arange(N)) / N
    c = np.cumsum(w)
    c[-1] = 1.0
    return np.searchsorted(c, u)


def decode_trial(windows, counts_rows, n: int, N: int, rng, a: float = LW_A) -> int:
    """One trial: windows (offset, width) and their count rows (length 2^m). Returns the chosen n-bit cell."""
    x = rng.random(N)
    logw = np.zeros(N)
    order = sorted(range(len(windows)), key=lambda i: (windows[i][0], windows[i][1]))
    h = np.sqrt(1.0 - a * a)
    for i in order:
        k, m = windows[i]
        c = np.asarray(counts_rows[i])
        ys = np.flatnonzero(c > 0)
        if ys.size == 0:
            continue
        M = 1 << m
        theta = np.mod(np.ldexp(x, k), 1.0)
        L = _kernel(M, theta[:, None] - ys[None, :] / M)
        logw += (c[ys][None, :] * np.log(np.maximum(L, LOG_FLOOR))).sum(axis=1)
        logw -= logw.max()
        w = np.exp(logw)
        w /= w.sum()
        if 1.0 / np.sum(w * w) < N / 2:
            idx = _systematic(w, rng)
            x = x[idx]
            mu = np.mod(np.angle(np.mean(np.exp(2j * np.pi * x))) / (2 * np.pi), 1.0)
            d = np.mod(x - mu + 0.5, 1.0) - 0.5
            sig = np.sqrt(np.mean(d * d))
            x = np.mod(mu + a * d + h * sig * rng.standard_normal(N), 1.0)
            logw = np.zeros(N)
    w = np.exp(logw - logw.max())
    cells = np.mod(np.floor(np.ldexp(x, n) + 0.5), float(1 << n)).astype(np.int64)
    uniq, inv = np.unique(cells, return_inverse=True)
    mass = np.bincount(inv, weights=w)
    return int(uniq[int(np.argmax(mass))])


def decode(windows, counts, n: int, N: int, seed_parts) -> np.ndarray:
    """Decode every trial. windows: objects with .offset and .width (or (k, m) tuples); counts: list over windows of
    (T, 2^m) arrays; seed_parts: integers keying the per-trial random streams."""
    wins = [(w.offset, w.width) if hasattr(w, "offset") else (int(w[0]), int(w[1])) for w in windows]
    T = counts[0].shape[0]
    out = np.empty(T, dtype=np.int64)
    for t in range(T):
        rng = np.random.default_rng([int(s) for s in seed_parts] + [t])
        out[t] = decode_trial(wins, [c[t] for c in counts], n, N, rng)
    return out
