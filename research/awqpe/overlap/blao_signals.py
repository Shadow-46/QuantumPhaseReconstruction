"""BLAO Track-A overlap signals (docs/BLAO_DESIGN.md r3.1 §3). Decision side: counts, the known kernel and the
running D2 grid log-likelihood only -- never the true phase (enforced by research/tests/test_leakage.py).

  BL-1 (exploratory)  s_j = max(U_j, L_j), split statistics of chunks j and j+1            (§3.3)
  BL-2 (exploratory)  s_j = P_up (1 - P_low) + (1 - P_up) P_low, full-circle local posteriors (§3.2)
  BL-3 (primary)      I_j = I(C_j ; Y_{O_j}), C_j = best (K_j + 1)-bit numerator           (§3.1)

Boundary j (0-based) separates chunk j and chunk j+1; overlap candidate i of a mechanism sits at boundary
cands[i][0] (overlap/candidates.py: one candidate per internal boundary, in boundary order).
"""

from __future__ import annotations

import numpy as np

from research.awqpe.allocation.eig_cached import eig_cell_support
from research.awqpe.allocation.policies import AllocationState
from research.awqpe.model.kernel import kernel_closed_form

GRID_PER_BIN = 64  # BL-2 local posterior grid: 64 * M points on [0, 1)


def _top_two(counts, jit):
    """Top two outcomes and their counts, ties broken by the decoder's seeded jitter (as Algorithm 1)."""
    c = np.asarray(counts, dtype=float)
    order = np.argsort(-(c + jit), axis=1, kind="stable")
    rows = np.arange(c.shape[0])
    t1, t2 = order[:, 0], order[:, 1]
    return t1, t2, c[rows, t1], c[rows, t2]


def bl1_scores(chunk_counts, chunk_jit, widths) -> np.ndarray:
    """(T, B-1) s_j = max(U_j, L_j)."""
    B = len(widths)
    T = np.asarray(chunk_counts[0]).shape[0]
    tops = [_top_two(chunk_counts[i], chunk_jit[i]) for i in range(B)]
    out = np.zeros((T, B - 1))
    for j in range(B - 1):
        Mj, Ml = 1 << widths[j], 1 << widths[j + 1]
        t1, t2, c1, c2 = tops[j]
        rho_j = np.divide(c2, c1, out=np.zeros(T), where=c1 > 0)
        adj = ((t2 - t1) % Mj == 1) | ((t1 - t2) % Mj == 1)
        U = rho_j * adj
        l1, l2, d1, d2 = tops[j + 1]
        rho_l = np.divide(d2, d1, out=np.zeros(T), where=d1 > 0)
        flip = ((l1 == Ml // 2 - 1) & (l2 == Ml // 2)) | ((l1 == Ml // 2) & (l2 == Ml // 2 - 1))
        out[:, j] = np.maximum(U, rho_l * flip)
    return out


def _local_posterior(counts, M):
    """Flat-prior posterior over delta in [0,1) on a 64*M grid (no argmax anchoring)."""
    G = GRID_PER_BIN * M
    grid = np.arange(G) / G
    y = np.arange(M) / M
    logk = np.log(np.maximum(kernel_closed_form(grid[:, None] - y[None, :], M), 1e-300))  # (G, M)
    ll = np.asarray(counts, dtype=float) @ logk.T  # (T, G)
    post = np.exp(ll - ll.max(axis=1, keepdims=True))
    post /= post.sum(axis=1, keepdims=True)
    return post, grid


def bl2_scores(chunk_counts, widths, return_parts: bool = False):
    """(T, B-1) s_j = P_up(1 - P_low) + (1 - P_up) P_low (heuristic; two marginal posteriors, separate priors)."""
    B = len(widths)
    T = np.asarray(chunk_counts[0]).shape[0]
    p_up = np.zeros((T, B - 1))
    p_low = np.zeros((T, B - 1))
    for j in range(B - 1):
        Mj, Ml = 1 << widths[j], 1 << widths[j + 1]
        post_u, gu = _local_posterior(chunk_counts[j], Mj)
        p_up[:, j] = post_u @ (np.mod(Mj * gu, 1.0) >= 0.5)
        post_l, gl = _local_posterior(chunk_counts[j + 1], Ml)
        p_low[:, j] = post_l @ (gl >= 0.5)
    s = p_up * (1 - p_low) + (1 - p_up) * p_low
    return (s, p_up, p_low) if return_parts else s


def bl3_scores(loglik, G, chunks, cands, rng) -> np.ndarray:
    """(T, n_cands) I(C_j ; Y_{O_j}) for every overlap candidate, C_j at resolution K_j + 1 bits (eig_cell_support)."""
    T = loglik.shape[0]
    out = np.zeros((T, len(cands)))
    for i, (j, spec, _) in enumerate(cands):
        Kj = chunks[j + 1].offset
        st = AllocationState([spec], Kj + 1, [np.zeros((T, spec.M))], np.zeros((T, 1), dtype=np.int64), loglik, G, 0, rng, 0)
        sig, _ = eig_cell_support(st)
        out[:, i] = sig[:, 0]
    return out
