# D-064 report: equivalence of overlap and informed shots, shot budget, an SMC baseline and depolarising noise

**CONFIRMATORY (D-064).**
- **Run.** Single look on the held-out pool (seed 20261030), `research/results/d064/20261025T162552Z`.
  - 780/780 shards; 7,788 CPU-s; 27 min wall on 5 workers.
  - Clean tree at 136ee03; config hash b59a7a635c12958f; code hashes as frozen (`d064_frozen_hashes.json`).
  - Fingerprint 7c33d87c…b117b9f8 (manifest convention).
- **Pilot.** Dev seed 20261029, `…/20261025T161327Z_pilot`. Used for timing and for the SMC particle count only (10,000, by the pre-declared rule).
- **Summaries.** `research/analysis/tables/d064_{E,S,B,P}_CONFIRMATORY.json`; runtime `d064_runtime_DESCR.json`.

## Why
A referee could still have said that:
- the title's "not overlap" claim rested on development and descriptive evidence only;
- every test used one shot budget;
- no standard Bayesian (particle-filter) decoder had been compared;
- depolarising noise was untested for the trellis;
- runtimes were asserted, not measured.

## Families and results
All families use 3,000 phase clusters per cell, [4]^B windows and the D-061 statistics: a one-sided sign-flip test (p = (b+1)/(N+1)) and Holm correction within each family. PASS requires adjusted p < 0.05 and an estimate of at least 1 point.

**E, equivalence (supports the title): 3 of 3 EQUIVALENT.**
- Comparison: EXT against informed shots (SI) at the last U ≤ U(EXT), both decoded by the trellis.
- Rule: equivalent iff the 90% interval lies within ±1 pt.

| n | EXT − SI | 90% interval | SI cost / EXT cost |
|---|---|---|---|
| 12 | +0.20 | [−0.20, 0.60] | 0.96 |
| 24 | −0.10 | [−0.47, 0.27] | 0.96 |
| 40 | +0.43 | [0.03, 0.80] | 0.95 |

Descriptive comparisons:
- SI at the upper bracket (about 1.36× the cost) is ahead or level: EXT − SI is −0.67, −2.03 and −0.37 pts.
- EXT beats RR at the lower bracket by +1.17, +1.97 and +4.13 pts.

**S, shot budget (n = 24): 7 of 10 PASS.**

| S0 | Trellis − `awqpe_bl` (EXT) | Trellis − faithful, ε_safe (RR) |
|---|---|---|
| 4 | +16.60 PASS | +19.33 PASS |
| 8 | +4.13 PASS | +17.60 PASS |
| 16 | +0.77 FAIL (Holm 0.047, below 1 pt) | +14.90 PASS |
| 32 | +0.13 FAIL | +7.50 PASS |
| 64 | +0.43 FAIL | +4.03 PASS |

- The gain over faithful AWQPE shrinks with budget but persists.
- The gain over `awqpe_bl` on overlap data is a low-shot effect: with 16 or more shots per window and an overlap batch at every boundary, the boundary-local rule rarely misreads a boundary.

**B, SMC baseline (10,000 particles, Liu–West): 0 of 3 PASS.**

| n | Trellis − SMC | 95% CI | Holm p | Success (trellis / SMC) |
|---|---|---|---|---|
| 12 | +0.27 | [−0.10, 0.63] | 0.147 | 0.830 / 0.828 |
| 24 | +0.33 | [−0.10, 0.73] | 0.147 | 0.809 / 0.806 |
| 40 | +0.63 | [0.23, 1.03] | 0.003 | 0.821 / 0.814 |

- At n = 40 the difference is significant but below the 1-pt margin.
- At most 0.1% of SMC trials end on an alias.
- In the run, the SMC's median decode time was 2.4× the trellis's.

**P, depolarising (λ_top = 0.05): 4 of 4 PASS.**
- Trellis − `awqpe_bl`: +2.03 (n = 12) and +4.83 (n = 24).
- Trellis − faithful AWQPE at ε_safe: +12.40 and +17.60.
- Noise-aware minus ideal-model trellis: −0.03 and −0.10 (descriptive). At this strength global depolarising barely changes a decision.

**Runtime (descriptive, one laptop core, median of 5 repeats, n = 8–40).**
- Trellis at D = 16: 15.0, 29.0 and 43.1 ms per trial at n = 12, 24 and 40. The log–log slope in n is 0.98.
- Trellis kernel tables: 9.5–40.4 s, built once per window shape.
- Trellis at D = 12: 1.2–3.4 ms per trial.
- SMC: 42, 84 and 135 ms per trial.
- Faithful AWQPE, `awqpe_bl` and both stitching decoders: under 1 ms.

Two deviations from the pre-entry, both recorded in DECISIONS:
- n stops at 40, the simulator's cap.
- A first single-timing pass was discarded because it ran under load.

## Reading
- **The title claim is now confirmatory.** At equal or lower cost, with near-Bayes decoding on both arms, fixed overlap and informed shots are equivalent within ±1 pt at n = 12, 24 and 40.
- **The decoder gain belongs to near-Bayes decoding, not to the trellis as such.** A tuned particle posterior comes within a point of it. The trellis adds exactness for the truncated model, determinism, no tuning and lower measured cost (about 3×). Paper C now says this in the abstract, introduction, discussion, limitations and conclusion.
- **The gain depends on the budget.** Against faithful AWQPE it is robust. Against `awqpe_bl` on overlap data it vanishes from 16 shots per window.
- Cells of the same geometry share phase clusters (for example S at S0 = 8 and P at n = 24), so tests in different families are not independent replications.

## Paper C changes
- **New layer** `Paper/C/generated_d064`:
  - 127 macros, Table T10 (printed as Table 8) and Fig. F10 (printed as Fig. 7);
  - generator `make_paper_c_assets_d064.py`;
  - tests: 8 of 8 pass.
- **Section 7.6** (design, result, runtime, reading).
- **D-061 reading** now cross-references D-064.
- **Abstract** rewritten to 199 words.
- **Introduction, discussion, limitations and conclusion** updated.
- **SI:**
  - a section on the particle filter;
  - a D-064 row in the frozen-runs table.
- **Bibliography:** liu2001 added. The page range differs between sources, so it is cited by chapter and DOI.
