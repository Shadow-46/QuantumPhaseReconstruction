"""Per-U-query Chernoff exponents and the overlap-versus-shots decision rule (docs/OVERLAP_THEORY.md section 4).

At a chunk boundary with K bits above it and lower fraction r = frac(2^K phi), the error overlap targets is a wrong
digit just above the boundary: phi versus phi' = phi + 2^-K. Windows at offset >= K alias the two hypotheses. For a
window W the per-shot Chernoff information is C_W(r) = -min_s log sum_y p_W(y|phi)^s p_W(y|phi')^(1-s), and Theorem 2
puts extra budget on the window with the largest exponent per U-query rho_W(r) = C_W(r) / q(W). The digit above the
boundary does not matter (a unit change in it shifts every k < K window's grid by a whole number of bins).

chernoff, boundary_windows, q_cost and boundary_table are moved unchanged from the Stage 0 script
research/analysis/scripts/overlap_theory_check.py (which now imports them), so its committed output is reproducible.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from research.awqpe.model.kernel import block_probabilities
from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities


# ---------------------------------------------------------------- moved from the Stage 0 script (unchanged)
def chernoff(p, q):
    """C(P, Q) = -min_{s in [0,1]} log sum p^s q^(1-s); returns (C, s*, Bhattacharyya at s = 1/2)."""
    mask = (p > 0) & (q > 0)
    if not np.any(mask):
        return float("inf"), 0.5, float("inf")

    def f(s):
        return float(np.log(np.sum(p[mask] ** s * q[mask] ** (1 - s))))

    res = minimize_scalar(f, bounds=(0.0, 1.0), method="bounded", options={"xatol": 1e-10})
    return -res.fun, float(res.x), -f(0.5)


def boundary_windows(m, K):
    """Windows that can separate phi from phi + 2^-K at a boundary with K bits above it (window offset k < K).
    Windows at offset >= K alias the two hypotheses and carry zero information about this decision."""
    win = [("chunk", K - m, m), ("O-ext (+1 qubit)", K - m, m + 1)]
    for t in range(1, m):
        win.append((f"shifted, t={t}", K - m + t, m))
    return win


def q_cost(k, w):
    return (1 << k) * ((1 << w) - 1)


def boundary_table(m, K, e_values, noise=None):
    rows = []
    for e in e_values:
        # lower fraction r = frac(2^K phi) = 1/2 + e, upper digit 5 (any digit is equivalent by periodicity)
        phi = (5 + 0.5 + e) / (1 << K)
        phi2 = phi + 1.0 / (1 << K)
        base = None
        for name, k, w in boundary_windows(m, K):
            if noise is None:
                p, q = block_probabilities(phi, k, w), block_probabilities(phi2, k, w)
            else:
                p, q = noisy_block_probabilities(phi, k, w, noise), noisy_block_probabilities(phi2, k, w, noise)
            C, s_opt, Bh = chernoff(np.asarray(p, float), np.asarray(q, float))
            cost = q_cost(k, w)
            rho = C / cost
            if name == "chunk":
                base = rho
            rows.append({"m": m, "K": K, "e": e, "window": name, "offset": k, "width": w, "U_per_shot": cost,
                         "chernoff": C, "s_opt": s_opt, "bhattacharyya": Bh, "rho": rho,
                         "rho_vs_chunk": (rho / base) if base and np.isfinite(base) and base > 0 else None})
    return rows


# ---------------------------------------------------------------- generalised to any window and noise
def _noise(noise):
    return None if noise is None or noise.is_ideal else noise


def chernoff_at(w, K: int, r: float, noise: NoiseSpec | None = None) -> float:
    """Per-shot Chernoff information of window w for phi = (5 + r)/2^K versus phi + 2^-K (0 if w aliases them)."""
    if w.offset >= K:
        return 0.0
    phi = (5 + float(r)) / (1 << K)
    p = noisy_block_probabilities(phi, w.offset, w.width, _noise(noise))
    q = noisy_block_probabilities(phi + 1.0 / (1 << K), w.offset, w.width, _noise(noise))
    return chernoff(np.asarray(p, float), np.asarray(q, float))[0]


def rho(w, K: int, r: float, noise: NoiseSpec | None = None) -> float:
    """Exponent per U-query rho_W(r) = C_W(r) / q(W) at the boundary K with lower fraction r."""
    return chernoff_at(w, K, r, noise) / w.u_queries_per_shot


def boundary_candidates(design, K: int):
    """(chunk window above the boundary, overlap windows straddling or extending across it) in a design."""
    chunk = [w for w in design.windows if w.role == "chunk" and w.offset + w.width == K]
    ovl = [w for w in design.windows if w.offset < K < w.offset + w.width]
    if len(chunk) != 1:
        raise ValueError(f"no unique chunk ends at boundary {K}")
    return chunk[0], ovl


@lru_cache(maxsize=256)
def e_star(m: int, kind: str = "ext", noise: NoiseSpec | None = None, K: int = 12) -> float:
    """Crossover |r - 1/2| below which the overlap window ("ext" = (K-m, m+1); "shifted1" = (K-m+1, m)) has the
    larger exponent per U-query than the chunk (K-m, m). Root of log(rho_ovl / rho_chunk) on e in [0.02, 0.45]."""
    from research.overlap.geometry import window
    ch = window(K - m, m)
    ov = window(K - m, m + 1, "ext") if kind == "ext" else window(K - m + 1, m, "bridge")

    def f(e):
        return np.log(rho(ov, K, 0.5 + e, noise)) - np.log(rho(ch, K, 0.5 + e, noise))

    lo, hi = 0.02, 0.45
    if f(lo) <= 0:
        return 0.0  # overlap never preferred (e.g. under strong jitter)
    if f(hi) > 0:
        return 0.5
    return float(brentq(f, lo, hi, xtol=1e-6))


def predicted_preference(design, posterior_r: dict, noise: NoiseSpec | None = None) -> list[dict]:
    """Section 4 decision rule per boundary. posterior_r maps K -> (r_grid, weights) (weights summing to 1).

    For the boundary's chunk and each overlap window in the design, the posterior-expected exponent per U-query
    E[rho_W(r)] is computed; "overlap" is preferred when the best overlap window's value exceeds the chunk's."""
    out = []
    for K, (grid, wts) in posterior_r.items():
        chunk, ovl = boundary_candidates(design, int(K))
        wts = np.asarray(wts, float)
        exp = {chunk: float(sum(wt * rho(chunk, K, r, noise) for r, wt in zip(grid, wts) if wt > 0))}
        for w in ovl:
            exp[w] = float(sum(wt * min(rho(w, K, r, noise), 1e300) for r, wt in zip(grid, wts) if wt > 0))
        best = max(ovl, key=lambda w: exp[w]) if ovl else None
        pref = "overlap" if best is not None and exp[best] > exp[chunk] else "shots"
        out.append({"K": int(K), "preference": pref, "rho_chunk": exp[chunk],
                    "rho_best_overlap": exp[best] if best is not None else None,
                    "best_overlap": None if best is None else (best.offset, best.width)})
    return out
