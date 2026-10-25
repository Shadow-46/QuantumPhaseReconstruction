# D-063 report: noise, window widths and the arXiv:2509.05010 head-to-head

**CONFIRMATORY (D-063 and amendment 1).**
- **Run.** Single look on the held-out pool (seed 20261027), `research/results/d063/20261025T065202Z`.
  - 600/600 shards; 8,607 CPU-s; 30 min wall on 5 workers.
  - Clean tree at 751173f; config hash e1cefdae025b7acf; code hashes as frozen.
  - Fingerprint 9faba89b…7bc361c (manifest convention).
- **Pilot.** Dev seed 20261026, `…/20261025T063708Z_pilot`. Used only for timing; no parameter changed.
- **Summaries.** `research/analysis/tables/d063_{N,W,H}_CONFIRMATORY.json`.
- **Aer validation.** `d063_aer_VALID.json`.

## Why
Dr Shukla's 19 Oct requests 5 (window sizes) and 6 (analytic and simulated noise) were met only partly by D-061, which was ideal-model and 4-bit only. His own overlapping-block design had never been compared with ours.

## Families and results
All families use 3,000 phase clusters per cell, a one-sided sign-flip test (p = (b+1)/(N+1)) and Holm correction within the family. PASS requires adjusted p < 0.05 and an estimate of at least 1 point.

**N, analytic noise: 18 of 18 PASS.**
- Cells: [4]^B at n = 12 and 24, under readout 3%, jitter 0.02 and combined noise (readout 2% plus jitter 0.02).
- The trellis is noise-aware; `awqpe_bl` and faithful AWQPE decode as published.

| Comparison | Range |
|---|---|
| Trellis − `awqpe_bl` | +5.77 to +36.70 pts |
| Trellis − faithful AWQPE | +13.20 to +35.17 pts |

- Gains are largest under jitter and combined noise at n = 24.
- Descriptive: giving the trellis the noise model adds +0.33 to +11.90 pts on the overlap data.

**W, window widths: 5 of 6 PASS.**
- Cells: [2]^20 (n = 40) and [6]^6 (n = 36).
- Trellis − faithful AWQPE: +24.33 to +52.90 pts (4 PASS).
- Trellis − carry-aware `stitch_top2` on identical overlap data:
  - m = 2: +1.47 [0.43, 2.43], PASS;
  - m = 6: +0.17 [−0.57, 0.93], FAIL.
- With 6-bit windows and one overlap batch per boundary, stitching the top two readings comes close to the near-Bayes decision.

**H, head-to-head with arXiv:2509.05010: 8 of 8 PASS.**
- **Design.** SV is a shifted tiling with t = 2 and 8 shots per window, decoded by our reimplementation of his stitching. We used the carry-correct reading, which is exact in the infinite-shot limit and reproduces both worked examples (amendment 1).

| Test | n = 12 | n = 24 |
|---|---|---|
| (a) Trellis − his decoder, on his data | +1.37 [0.40, 2.30] | +2.53 [1.60, 3.50] |
| (b) Ours (chunks + O-ext + trellis, lower U) − his full design | +1.63 [0.73, 2.53] | +2.73 [1.83, 3.67] |
| (c) His design − faithful AWQPE on more costly extra shots | +10.50 to +22.27 pts (both ε, both n) | |

- **(d) Geometry only, both decoded by the trellis** (ours at no more than his U):

| n | Estimate | 90% interval | Within ±1 pt |
|---|---|---|---|
| 12 | +0.37 | [−0.27, 1.00] | No; the upper end is at the margin |
| 24 | +0.27 | [−0.30, 0.83] | Yes |

- **Descriptive success rates on the same counts:**

| | n = 12 | n = 24 |
|---|---|---|
| His decoder | 0.805 | 0.784 |
| Trellis | 0.818 | 0.810 |
| True answer in his candidate list | 0.983 | 0.972 |
| Literal reading of his pseudocode | 0.680 | 0.505 |

**Aer end to end (VALID, dev seed 20261028).**
- n = 16 and 24, readout 3% and jitter 0.02, EXT and RR arms, 300 trials each, decoded by the noise-aware trellis.
- Aer − kernel success: −4.00 to +4.33 pts, and all 8 intervals include zero.
- The intervals are wide (about ±6 pts), so this rules out large discrepancies only.

## What this establishes
- **Confirmed.** The near-Bayes decoder's gain over AWQPE-type stitching:
  - holds under analytic readout and jitter noise, where it is larger than in the ideal model (D-061);
  - holds at 2- and 6-bit windows against faithful AWQPE;
  - holds against Dr Shukla's design and his own decoder on identical data.
- **Not confirmed.**
  - The trellis's advantage over carry-aware stitching with 6-bit windows.
  - Geometry equivalence at n = 12. It is close: the estimate is +0.37 pts and the upper bound sits at the 1-pt margin.
- **Interpretation.** Once decoded near-optimally, the two overlap geometries perform within about a point of each other. The choice between them is a hardware matter: O-ext needs one more control qubit; shifted windows need more U-queries.

## Caveats
- **His decoder is our reimplementation**, not the authors' code.
  - His factoring-specific candidate check has no counterpart in phase estimation, so we scored the first surviving candidate.
  - Dr Shukla should check the reading (`research/overlap/shukla_vedula.py`, D-063 amendment 1).
- **Noise scope.**
  - Analytic channels only. Depolarising is not covered.
  - Gate-level circuit noise was not run beyond n of about 10, because it is infeasible by repetition.
- **Design scope.** One shot budget per family.
