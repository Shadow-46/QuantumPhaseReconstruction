"""Per-window outcome distributions and trial-independent log-probability tables.

p_W(y | phi) = K_M(frac(2^k phi) - y/M), evaluated through the frozen kernel and analytic noise channels
(research/awqpe/model/kernel.py, research/awqpe/model/noise.py). log_table generalises _log_table of the D-056 prototype
(research/analysis/prototypes/trellis_decoder.py) to any window (k, m) and to noise, using the identical float path so
that the 4-bit [4]^B case reproduces the prototype bit for bit.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from research.awqpe.decode.likelihood import LOG_FLOOR
from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities

__all__ = ["LOG_FLOOR", "window_probs", "probs_from_delta", "log_table", "level_shift"]


def _noise(noise: NoiseSpec | None) -> NoiseSpec | None:
    return None if noise is None or noise.is_ideal else noise


def window_probs(phi, w, noise: NoiseSpec | None = None) -> np.ndarray:
    """Outcome distribution of window w at phase(s) phi; last axis is y (Qiskit counts-key convention)."""
    return noisy_block_probabilities(phi, w.offset, w.width, _noise(noise))


def probs_from_delta(delta, w, noise: NoiseSpec | None = None) -> np.ndarray:
    """Same distribution from delta = frac(2^k phi) directly (exact: frac(2^k * (delta / 2^k)) = delta in float64).

    Used with exact integer phase reduction (research/overlap/sim.py), where delta is computed without forming phi."""
    return noisy_block_probabilities(np.ldexp(np.asarray(delta, dtype=np.float64), -w.offset), w.offset, w.width, _noise(noise))


def level_shift(k: int, n: int) -> float:
    """A window at offset k sees frac(2^k phi) = r - 2^(k-n-1), with r = frac(2^k psi), psi = phi + 2^-(n+1)."""
    return 2.0 ** (k - n - 1)


@lru_cache(maxsize=512)
def _table(k: int, m: int, n: int, D: int, noise: NoiseSpec | None) -> np.ndarray:
    r_hat = (np.arange(1 << D, dtype=np.float64) + 0.5) / float(1 << D)
    theta = np.mod(r_hat - level_shift(k, n), 1.0)  # frac(2^k phi) at the state midpoint
    p = noisy_block_probabilities(np.ldexp(theta, -k), k, m, noise)
    t = np.ascontiguousarray(np.log(np.maximum(p, LOG_FLOOR)))
    t.setflags(write=False)
    return t


def log_table(w, D: int, n: int, noise: NoiseSpec | None = None) -> np.ndarray:
    """log max(p_w(y | r_hat), LOG_FLOOR) at every state midpoint r_hat = (s + 1/2) / 2^D of the window's level.

    Shape (2^D, 2^m); trial-independent and cached (read-only). n fixes the half-cell shift 2^(k-n-1)."""
    return _table(int(w.offset), int(w.width), int(n), int(D), _noise(noise))
