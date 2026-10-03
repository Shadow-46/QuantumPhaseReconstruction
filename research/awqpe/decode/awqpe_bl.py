"""Boundary-local extended decoder `awqpe_bl`: a LABELLED NON-PAPER variant (docs/BLAO_DESIGN.md r3.1, §5).

Never "AWQPE". Implements exactly design §5.3:

  Algorithm 2 runs LSB -> MSB unchanged, except at an ELIGIBLE boundary j (upper chunk j,
  lower adjacent chunk j+1 of width 4): if the O-ext_j block has >= 1 shot AND the RAW reading
  of the chunk-(j+1) block lies in Y_safe = {M/4, ..., 3M/4 - 2} (M = 16: {4..10}), set
  chunk j := floor(t1(O-ext_j) / 2) mod M_j with no borrow; otherwise apply Algorithm 2's rule.
  At a boundary whose lower chunk is not width 4 (design §5.2), awqpe_ext's rule is applied
  unchanged.

RAW reading = argmax of counts + the decoder's seeded tie jitter, before Algorithm 1's
min(t1, t2) rule and before any Algorithm 2 correction (awqpe_vectorised()["top1"]).
Special-chunk handling (Algorithm 2 step 1) and every non-substituted step are unchanged.
`mode="ext"` reproduces awqpe_ext_decode exactly (used only by validation V2).
"""

from __future__ import annotations

import numpy as np

from research.awqpe.baseline.awqpe import awqpe_vectorised

ELIGIBLE_WIDTH = 4


def y_safe_bounds(M: int) -> tuple[int, int]:
    """Inclusive bounds of Y_safe = {M/4, ..., 3M/4 - 2} (design §5.1, margin 2 bins)."""
    return M // 4, 3 * M // 4 - 2


def awqpe_bl_decode(chunk_counts, widths, epsilon, jitter, ext: dict, mode: str = "bl", return_details: bool = False):
    """ext maps boundary index j (0-based upper chunk) -> (ext_counts (T, 2^(m_j+1)), v, has (T,) bool, ext_jitter)."""
    if mode not in ("bl", "ext"):
        raise ValueError("mode must be 'bl' or 'ext'")
    widths = [int(m) for m in widths]
    r = awqpe_vectorised(chunk_counts, widths, epsilon, jitter=jitter)
    raw, flags, top1, special = r["raw"], r["flags"], r["top1"], r["special_index"]
    T, B = raw.shape
    ext_sub = {}
    for j0, (counts, v, has, jit) in ext.items():
        if int(v) != 1:
            raise ValueError("awqpe_bl is defined for v = 1 only (design §5)")
        t1 = np.argmax(np.asarray(counts, dtype=float) + jit, axis=1)
        ext_sub[j0] = ((t1 >> v) % (1 << widths[j0]), np.asarray(has, dtype=bool))
    corr = raw.copy()
    subst = np.zeros((T, max(B - 1, 0)), dtype=bool)
    for j in range(B - 1, 0, -1):  # 1-indexed upper chunk j; 0-indexed: upper j-1, lower adjacent j
        b_corr = (corr[:, j] >> (widths[j] - 1)) & 1
        b_corr = np.where(flags[:, j - 1] | (special == j + 1), 0, b_corr)
        new = (corr[:, j - 1] - b_corr) % (1 << widths[j - 1])
        if (j - 1) in ext_sub:
            sub, has = ext_sub[j - 1]
            if mode == "bl" and widths[j] == ELIGIBLE_WIDTH:
                lo, hi = y_safe_bounds(1 << widths[j])
                use = has & (top1[:, j] >= lo) & (top1[:, j] <= hi)
            else:  # awqpe_ext rule, unchanged
                use = corr[:, j] == (1 << (widths[j] - 1))
                for i in range(j + 1, B):
                    use &= corr[:, i] == 0
                use &= has
            new = np.where(use, sub, new)
            subst[:, j - 1] = use
        corr[:, j - 1] = new
    est = np.zeros(T, dtype=np.int64)
    for i, m in enumerate(widths):
        est = (est << m) | corr[:, i]
    if return_details:
        return {"estimate": est, "corrected": corr, "substituted": subst, "top1": top1, "special_index": special, "raw": raw, "flags": flags}
    return est
