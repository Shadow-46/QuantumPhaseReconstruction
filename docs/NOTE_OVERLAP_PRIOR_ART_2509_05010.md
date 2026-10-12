# Note for the 17 Oct meeting: ES1 overlap versus the overlapping-block design of arXiv:2509.05010

Purpose: decide with Alok how Paper C should treat his group's overlapping-block design. This is a planning note: nothing here is a result claim and the manuscript is unchanged.

## What arXiv:2509.05010 does (Shukla & Vedula, "A Modular, Adaptive, and Scalable Quantum Factoring Algorithm", v5, Dec 2025)
- **Geometry.**
  - Consecutive QPE blocks overlap by a user-chosen number of bits t_i <= min(m_(i-1), m_i); the worked examples use 2-bit overlaps.
  - Each block's exponent offset advances by m_i - t_(i+1), so the overlapping bits are measured twice: as the tail of one block and the head of the next.
- **Decoding.**
  - Each block keeps its top-k outcomes by frequency (num_selected_candidates).
  - Candidates are stitched right to left. A pair is joined only if a pass/fail consistency check (with carry) holds on the overlapping bits.
  - Enumeration is capped by max_limit_combos.
  - No likelihood weighting is used.
- **Evidence.** Robustness is argued qualitatively and shown on small factoring examples (N = 15, 21, 221). There is no systematic study of success versus overlap, shots or quantum cost.

## How ES1 differs
- **Geometry.** ES1 keeps the AWQPE chunks and adds a separate straddling window O-ext_j, one extra control qubit (offset 4j, width 5), at each boundary. It does not shift the blocks.
- **Decoding.** awqpe_bl substitutes the overlap reading only when a count-based local certificate holds (Y_safe). That certificate is exact in the infinite-shot limit and fallible at finite shots.
- **Evidence.**
  - A frozen, held-out, CRN-paired test at equal or greater quantum cost, at n = 12 and 32 (D-049/D-050, confirmatory).
  - Exploratory follow-ups: D1-R, D-055 and the trellis analysis (D-056).

## What the exploratory decoder analyses imply for both designs
- With an approximate Bayes decoder, extra shots and fixed overlap give similar exact success at n = 12. At n = 32, fixed overlap is ahead by about 1.7 pp, with 41% less quantum cost (trellis analysis, D-056; exploratory).
- Both stitching rules, the hard consistency check of 2509.05010 and awqpe_bl's certificate, discard likelihood information. Their accuracy relative to a near-Bayes decoder is the open question.

## Options for Alok
1. **Positioning text only.** Describe 2509.05010's overlap precisely and state the three differences above. Cheapest.
2. **Head-to-head on frozen data (feasible after exams).** Implement 2509.05010's consistency stitching for a matched overlapping-block geometry at equal U, and decode both designs with the trellis decoder (it handles any block offsets that are multiples of the chunk width; other offsets need emissions on transitions).
3. **Co-authored framing.** Present overlap generically: windowed QPE with redundant boundary information, with 2509.05010 and ES1 as two geometries. Put the decoder (stitching versus near-Bayes) at the centre.
