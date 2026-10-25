"""Our reimplementation of the overlapping-block stitching of Shukla and Vedula, arXiv:2509.05010 v5, Algorithm 3
(DECISIONS D-063 and amendment 1). It is not their code and not AWQPE. Counts only: it never sees the phase.

Readings fixed before any D-063 data:
  * candidates per window: outcomes with nonzero count, top k by count (ties by outcome value), as m-bit strings MSB
    first; the window at offset 0 is the most significant (it applies U, U^2, ...);
  * right-to-left combination as Algorithm 3: sequences are extended in order and candidates tried in order;
    enumeration stops at `cap` combinations; an empty set is a failure;
  * consistency check (line 7): with t shared bits and r the right neighbour, accept s_left iff
    (tail(s_left, t) - c) mod 2^t == head(r, t), where c is the bit of r at 0-indexed position t from the left;
  * stitched value: the last window's full reading, then for each window to the left the top m - t bits of
    v = (s_left - c) mod 2^m prepended.
Two variants, both reproducing the paper's worked examples (Secs. 3.1, 3.2):
  "carry"   (primary): r is the right neighbour's carry-corrected value v_right (the last window is its own value), so
            the carry propagates through every window. It is exact in the infinite-shot limit up to the candidate cap;
            this is the most favourable reading of the paper's carry-aware stitching.
  "literal" (descriptive): r is the right neighbour's raw reading s_right in the check, as line 7 is written; the
            value still subtracts the propagated carry. A rounding carry in the raw reading can reject the true
            combination even with infinitely many shots.
The literal head/tail concatenations in the paper's pseudocode and text double-count the carry and are not used.
"""

from __future__ import annotations

import numpy as np

K_CANDIDATES = 8
CAP = 64
VARIANTS = ("carry", "literal")


def top_candidates(counts_row: np.ndarray, k: int = K_CANDIDATES) -> list[int]:
    """Outcomes with nonzero count, by descending count then ascending outcome value; at most k."""
    nz = np.flatnonzero(counts_row > 0)
    order = sorted(nz.tolist(), key=lambda y: (-int(counts_row[y]), y))
    return order[:k]


def _bit_from_left(value: int, width: int, pos: int) -> int:
    return (value >> (width - 1 - pos)) & 1


def stitch_candidates(cands: list[list[int]], widths: list[int], overlaps: list[int], cap: int = CAP,
                      variant: str = "carry") -> list[int]:
    """Algorithm 3 on candidate lists (most significant window first). overlaps[i] is the number of bits window i
    shares with window i-1 (overlaps[0] = 0). Returns the stitched values of the surviving sequences, in order,
    without duplicates; [] if none survives."""
    if variant not in VARIANTS:
        raise ValueError(variant)
    B = len(cands)
    # each entry: (sequence of raw readings, corrected value of its first (leftmost) window, stitched value, length)
    R = [([s], s, s, widths[-1]) for s in cands[-1]][:cap]
    for l in range(B - 2, -1, -1):
        t, mr, ml = overlaps[l + 1], widths[l + 1], widths[l]
        new = []
        for seq, corr, y, L in R:
            ref = corr if variant == "carry" else seq[0]
            head = ref >> (mr - t)
            c_chk = _bit_from_left(ref, mr, t) if t < mr else 0
            c_val = _bit_from_left(corr, mr, t) if t < mr else 0
            for left in cands[l]:
                if t == 0 or ((left & ((1 << t) - 1)) - c_chk) % (1 << t) == head:
                    v = (left - c_val) % (1 << ml)
                    new.append(([left] + seq, v, y | ((v >> t) << L), L + ml - t))
                    if len(new) >= cap:
                        break
            if len(new) >= cap:
                break
        R = new
        if not R:
            return []
    out: list[int] = []
    for _, _, y, _ in R:
        if y not in out:
            out.append(y)
    return out


def decode(design, counts, k: int = K_CANDIDATES, cap: int = CAP, variant: str = "carry"):
    """Decode every trial of a design whose windows are ordered by offset (most significant first).
    counts: list over windows of (T, 2^m) arrays. Returns (first candidate per trial, -1 on failure; candidate lists)."""
    wins = list(design.windows)
    offs = [w.offset for w in wins]
    if offs != sorted(offs):
        raise ValueError("windows must be ordered by offset")
    widths = [w.width for w in wins]
    overlaps = [0] + [wins[i - 1].offset + wins[i - 1].width - wins[i].offset for i in range(1, len(wins))]
    if any(t < 0 for t in overlaps):
        raise ValueError("the design leaves a gap between windows")
    T = counts[0].shape[0]
    first = np.full(T, -1, dtype=np.int64)
    lists: list[list[int]] = []
    for r in range(T):
        cands = [top_candidates(c[r], k) for c in counts]
        vals = stitch_candidates(cands, widths, overlaps, cap, variant) if all(cands) else []
        lists.append(vals)
        if vals:
            first[r] = vals[0]
    return first, lists
