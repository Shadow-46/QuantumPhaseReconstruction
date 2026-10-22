"""Carry-aware hard stitching (docs/OVERLAP_THEORY.md section 3).

Two decoders:
  stitch(readings, offsets, m, n)  The Stage 0 infinite-shot rule (moved unchanged from
                                   research/analysis/scripts/overlap_theory_check.py, which now imports it).
  stitch_top2(design, counts, ...) The finite-shot generalisation for any design: top-2 readings per window,
                                   carry-consistency against shared bits, likelihood tie-break.

Finite-shot rule (stitch_top2). N* = round(2^n phi) mod 2^n is built from the least significant bits upward. Windows are
grouped by offset (all windows in a group end at the same bit n - k) and groups are processed in descending offset.
For a window W in the group with s = n - k - m bits of N* below it and t = known - s >= 0 bits shared with the bits
already fixed:
  * hypotheses are (y, c) for y in W's top two outcomes and carry c in {0, 1} allowed by the carry identity
    u = floor(N*/2^s) + c (mod 2^m): c = 1 if the known lower part exceeds 2^(s-1), c = 0 if it is below, both on a tie
    (lower part exactly 10...0), c = 0 if s = 0;
  * a hypothesis proposes bits [s, s+m) = (y - c) mod 2^m; it is consistent if its low t bits equal the known bits
    (vacuous when t = 0);
  * the group likelihood of a hypothesis is the count-weighted kernel score sum_W sum_y n_W(y) log p_W(y | delta_hat)
    at the stitched value, delta_hat = (N mod 2^(n-k)) / 2^(n-k) (the cell centre; noise channels if given).
Selection: among the consistent hypotheses, the highest group likelihood (if they all propose the same bits this is
simply that value); if none is consistent, the highest likelihood among all allowed hypotheses. Groups whose windows
all have t = 0 use the labelled t0_rule:
  "likelihood"  the same likelihood choice (default);
  "half_up"     the top outcome with the carry identity, ties resolved as c = 1 (round half up);
  "ratio"       AWQPE-style: "likelihood" when count(top2)/count(top1) >= eps, otherwise "half_up".
Ties in counts or scores go to the lowest index. Decisions use counts and the design only (never phi).

Infinite-shot mode: pass the exact outcome probabilities as counts. With t0_rule="half_up" the decoder then reproduces
Stage 0 Theorem 1: no failures when every t >= 1, failure on half of the tie set when t = 0.
"""

from __future__ import annotations

import numpy as np

from research.awqpe.decode.likelihood import LOG_FLOOR
from research.awqpe.model.kernel import kernel_closed_form
from research.awqpe.model.noise import NoiseSpec
from research.overlap.likelihood import probs_from_delta


# ---------------------------------------------------------------- Stage 0 infinite-shot rule (moved unchanged)
def round_half_up(x):
    return np.floor(np.asarray(x) + 0.5).astype(np.int64)


def window_readings(phi, offsets, m):
    """Infinite-shot reading of each window: the exact rounding round(2^(k+m) phi) mod 2^m."""
    return [round_half_up(np.ldexp(phi, k + m)) % (1 << m) for k in offsets]


def stitch(readings, offsets, m, n):
    """Carry-aware stitching from the least significant window upward.

    Window i reads u_i ~ floor(N / 2^s_i) + c_i (mod 2^m), with s_i = n - k_i - m bits of N below it and
    carry c_i = [N mod 2^s_i >= 2^(s_i - 1)] from rounding. When the known lower part is exactly 10...0 the
    carry is ambiguous (a rounding tie): with t >= 1 shared bits the window's own low t bits select the
    consistent carry; with t = 0 there is nothing to check and round-half-up (c = 1) is assumed.
    Returns (N_hat, n_inconsistent) where n_inconsistent counts windows whose shared bits matched no carry.
    """
    T = readings[0].shape[0]
    N = readings[-1].astype(np.int64)          # lowest window gives N mod 2^m directly (s = 0)
    known = m                                   # number of low bits of N fixed so far
    bad = np.zeros(T, dtype=np.int64)
    for i in range(len(offsets) - 2, -1, -1):
        s = n - offsets[i] - m
        t = known - s                           # bits shared with what is already known
        low = N & ((1 << s) - 1) if s > 0 else np.zeros(T, dtype=np.int64)
        half = (1 << (s - 1)) if s > 0 else 0
        c_det = (low > half).astype(np.int64) if s > 0 else np.zeros(T, dtype=np.int64)
        tie = (low == half) if s > 0 else np.zeros(T, dtype=bool)
        u = readings[i].astype(np.int64)
        shared_known = (N >> s) & ((1 << t) - 1) if t > 0 else np.zeros(T, dtype=np.int64)
        if t > 0:
            ok0 = ((u - 0) & ((1 << t) - 1)) == shared_known
            ok1 = ((u - 1) & ((1 << t) - 1)) == shared_known
            c = np.where(tie, np.where(ok1 & ~ok0, 1, np.where(ok0 & ~ok1, 0, 1)), c_det)
            consistent = np.where(c == 1, ok1, ok0)
            bad += (~consistent).astype(np.int64)
        else:
            c = np.where(tie, 1, c_det)
        upper = (u - c) & ((1 << m) - 1)        # floor(N / 2^s) mod 2^m
        N = (N & ((1 << (s + t)) - 1)) | ((upper >> t) << (s + t))
        known = s + m
    return N & ((1 << n) - 1), bad


# ---------------------------------------------------------------- finite-shot top-2 stitching
def _top2(c: np.ndarray):
    order = np.argsort(-c, axis=1, kind="stable")  # ties -> lowest outcome index
    rows = np.arange(c.shape[0])
    return order[:, 0], order[:, 1], c[rows, order[:, 0]], c[rows, order[:, 1]]


def _score(windows, counts, N, top, noise):
    """Group likelihood at the stitched value: windows all end at bit `top` = n - k, so delta_hat = (N mod 2^top)/2^top."""
    delta = (N & ((1 << top) - 1)).astype(np.float64) / float(1 << top)
    out = np.zeros(N.shape[0])
    for w, c in zip(windows, counts):
        if not c.any():
            continue
        if noise is None or noise.is_ideal:  # closed-form kernel: O(M) per outcome instead of the O(M^2) Fejer sum
            p = kernel_closed_form(delta[:, None] - np.arange(w.M) / w.M, w.M)
        else:
            p = probs_from_delta(delta, w, noise)
        out += (np.log(np.maximum(p, LOG_FLOOR)) * c).sum(axis=1)
    return out


def stitch_top2(design, counts, t0_rule: str = "likelihood", eps: float = 0.9, noise: NoiseSpec | None = None,
                return_details: bool = False):
    """Finite-shot carry-aware top-2 stitching of any design. counts: one (T, 2^m) array per design window."""
    if t0_rule not in {"likelihood", "half_up", "ratio"}:
        raise ValueError("t0_rule must be 'likelihood', 'half_up' or 'ratio'")
    n = design.n
    wins = list(design.windows)
    counts = [np.atleast_2d(np.asarray(c, dtype=np.float64)) for c in counts]
    if len(counts) != len(wins):
        raise ValueError("one counts array per window is required")
    if any(w.offset + w.width > n for w in wins):
        raise ValueError("stitching needs every window inside the n-bit target (k + m <= n)")
    T = counts[0].shape[0]
    rows = np.arange(T)
    N = np.zeros(T, dtype=np.int64)
    known = 0
    details = {"n_consistent": [], "fallback": [], "groups": []}
    for k in sorted({w.offset for w in wins}, reverse=True):
        idx = [i for i, w in enumerate(wins) if w.offset == k]
        top = n - k
        part = [i for i in idx if top - wins[i].width <= known < top]
        if not part:
            continue  # no new bits or a gap below every window of this group; group skipped
        g_w, g_c = [wins[i] for i in idx], [counts[i] for i in idx]
        vals, ok, allowed = [], [], []
        any_overlap = False
        for i in part:
            w, c = wins[i], counts[i]
            m, s = w.width, top - w.width
            t = known - s
            any_overlap |= t >= 1
            y1, y2, n1, n2 = _top2(c)
            if s > 0:
                low = N & ((1 << s) - 1)
                half = 1 << (s - 1)
                c_det, tie = (low > half).astype(np.int64), low == half
            else:
                c_det, tie = np.zeros(T, dtype=np.int64), np.zeros(T, dtype=bool)
            shared = (N >> s) & ((1 << t) - 1) if t > 0 else None
            for y, present in ((y1, np.ones(T, dtype=bool)), (y2, n2 > 0)):
                for cv in (0, 1):
                    allow = present & ((c_det == cv) | tie)
                    v = (y.astype(np.int64) - cv) & ((1 << m) - 1)
                    cons = allow if t == 0 else allow & ((v & ((1 << t) - 1)) == shared)
                    vals.append(N | ((v >> t) << known))
                    allowed.append(allow)
                    ok.append(cons)
        vals, ok, allowed = np.stack(vals, 1), np.stack(ok, 1), np.stack(allowed, 1)
        score = np.stack([_score(g_w, g_c, vals[:, h], top, noise) for h in range(vals.shape[1])], 1)
        cand = np.where(ok.any(axis=1, keepdims=True), ok, allowed)
        pick = np.argmax(np.where(cand, score, -np.inf), axis=1)
        newN = vals[rows, pick]
        if not any_overlap and t0_rule != "likelihood":
            # labelled t = 0 option: the first participating window's top outcome with c from the carry identity,
            # ties resolved as c = 1 (hypothesis 1 is (top1, c=1) and hypothesis 0 is (top1, c=0))
            hu = np.where(allowed[:, 1], vals[:, 1], vals[:, 0])
            if t0_rule == "half_up":
                newN = hu
            else:
                y1, y2, n1, n2 = _top2(counts[part[0]])
                newN = np.where(n2 / np.maximum(n1, 1e-300) >= eps, newN, hu)
        details["n_consistent"].append(ok.sum(axis=1))
        details["fallback"].append(~ok.any(axis=1))
        details["groups"].append(k)
        N = newN
        known = top
    N &= (1 << n) - 1
    return (N, details) if return_details else N
