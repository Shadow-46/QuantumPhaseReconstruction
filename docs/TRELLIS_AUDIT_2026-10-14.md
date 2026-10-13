# Independent audit of the trellis results (2026-10-14)

Scope: a read-only re-verification of D-054 to D-057, the trellis prototype and docs (TRELLIS_FEASIBILITY_REPORT, MEETING_17OCT_BRIEF, ES2_PROTOCOL_DRAFT, NOTE_OVERLAP_PRIOR_ART) at HEAD 3c6fefb. No experiment, no frozen record and no manuscript was changed. The only edits are this file, an appended audit entry in DECISIONS.md, and corrections to the two planning documents.

## 1. Verdict: PASS WITH CAVEATS
- The numbers reproduce from the artifacts.
- The frozen state is intact.
- The derivation and implementation are consistent.
- **Caveats:**
  - A cost-direction wording error in two decision-record entries and the ES2 draft; it changes how "+4.84 pp" must be read.
  - A memory-complexity overstatement.
  - The D=20 stability check covers only two strata.
  - The overlap benefit at n=32 is stratum-heterogeneous.
  - All trellis results are exploratory or post hoc. None is confirmatory.

## 2. Independently verified claims

| Claim | Evidence (recomputed 2026-10-14) | Limitation |
|---|---|---|
| Frozen state unchanged | `git diff`: Paper/C/generated and figures vs c6aa863: 0 files; Papers A/B vs 90bc134: 0; all Paper C sources vs 31300ab: 0; frozen research/awqpe and research/configs modified since the freeze tag: 0. The only additions are the 3 allow-listed ES files. No uncommitted tracked changes. | Untracked raw D=20 parquets are deliberately untracked (as raw shards are); they are covered by the fingerprint. |
| 20 run fingerprints and shard counts | Every row of FREEZE_MANIFEST re-fingerprints identically; shard-file counts equal the manifest's. | — |
| Summary hashes | The 7 new JSON summaries match DECISIONS, except that trellis_gate1b_EXPLORATORY.json (ececd025f9d0366f) was never recorded. | See discrepancy D3. |
| Tests | `pytest research/tests`: 255 passed (239 earlier + 16 prototype). | — |
| n=32 trial populations and metric | Trellis shards joined to frozen ES1 STATIC (ε 0.9) rows: 46,854 = 46,854 one-to-one; phase ids and strata identical; all valid_up. The trellis `best` equals best_nbit_integer(frozen φ). The bl and faithful flags equal the frozen bl_exact and shots_exact_up in every trial. | Same metric (exact numerator) and same trials: verified. |
| Quantum cost | Frozen ledger: U(SHOTS upper)/U(STATIC) = 1.409 in every trial. STATIC's O-ext uses 5 control qubits against 4. | The SHOTS arm is **more** expensive (see D1). |
| n=32 rates (D=16) | trellis STATIC 0.8169; trellis SHOTS 0.8003; awqpe_bl 0.7519; faithful 0.5044 (ε 0.9). Reproduced from the frozen columns. | Exploratory; single frozen pool. |
| trellis(STATIC) − awqpe_bl(STATIC) = +6.50 pp | Identical data, so a pure decoder comparison. Recomputed +6.50 (D=16), +6.46 (D=12), +5.41 (D=8). | The cleanest result. Exploratory. |
| trellis(SHOTS) − awqpe_bl(STATIC) = +4.84 pp | Recomputed. Positive in every stratum: S1 +5.35, S2 +3.38, S4 +5.79. | Confounds decoder and data: SHOTS has 1.41× the U. |
| P1 = trellis(STATIC) − trellis(SHOTS) = +1.66 pp | Recomputed; stable across replicates (1.70 / 1.59 / 1.68) and D (1.42 / 1.65 / 1.66); discordant pairs 3,202 against 2,425. | **Stratum-heterogeneous:** S1 (near-tie) −0.04 [−0.73, 0.65]; S2 (boundary) +3.24 [2.78, 3.71]; S4 (uniform) +1.77 [1.37, 2.19]. Post hoc. |
| Gate 2 (E1) | 2,868 trial-paths (717 × 2 paths × 2 registers); D=16 agreement 100%, Δ 0.00 pp. | The reference is D1-R's midpoint approximation, not certified. At n ≤ 16 and D=16 no digit is dropped. |
| Cross-implementation, ES1 n=12 | 46,854 trials: 100.000% (STATIC) and 99.998% (SHOTS) cell agreement with D-055. | Validates digit-free operation only (n=12 < D/4·4). |
| D16 versus D20 at n=32 | 600 trial-paths, 100% agreement. | Two shards, one S1 and one S2; **no S4**. Supports empirical stability on those trials only, not convergence in general. |
| Gate 1 | DP equals brute force (≤ 7e-15) including digit-dropping cases (n=16, D=8); D=16 equals exhaustive GL128 cell-MAP on 300 (n=8) and 60 (n=12) synthetic trials. | Synthetic, small n. |
| Time complexity O(n·2^D·M) per trial, plus one-off tables | Code: per level, emission = counts @ tableᵀ (2^D × M) and the recursion reduces over 16 low bits (O(2^D)). Profile slope 0.8–1.2 in n. | Table construction is O(2^D·M²) per (level, width), cached and trial-independent. Not stated in the report. |
| Memory | Code materialises E with shape (B+1, T, 2^D) and caches tables of (2^D × M) per level and width. | **The report's "O(2^D) working memory per trial" is wrong for this implementation:** it is O(n·2^D) per trial plus O(n·2^D·M) shared tables. A streaming implementation could reach O(2^D) plus tables. See D2. |
| Derivation models the overlap windows and the cell-MAP target | O-ext_j (offset 4j, width 5) maps to level (n−4j)/4, the same state as chunk j. Emission uses the frozen block_probabilities path. The target is round(2^n φ) via the half-cell shift. Validated by brute force and two independent decoders. | Supports chunk-aligned offsets only (no O-bridge). Ideal kernel model only. |

## 3. Discrepancies (recorded, not silently repaired)
1. **D1 (substantive wording).** DECISIONS D-056 Gate 3 ("better on the cheaper comparator data"), D-057 ("the cheaper-for-overlap comparator's shots") and ES2_PROTOCOL_DRAFT Q2 ("the cheaper comparator's shots") all reverse the cost direction: the SHOTS arm uses 1.41× the STATIC U-queries.
   - **Correct reading:** the near-Bayes decoder on the *more expensive* extra-shots data beats awqpe_bl on overlap by 4.84 pp. On *identical* overlap data it beats awqpe_bl by 6.50 pp.
   - The conclusion that ES1's posterior-free niche fails rests on the identical-data comparison and on the existence of an affordable decoder, not on the cost-confounded one.
2. **D2 (complexity statement).** The report's §2.5 "O(2^D) working memory per trial" should read: O(n·2^D) per trial in this implementation (all levels' emissions are materialised), plus O(n·2^D·M) cached tables; O(2^D) is achievable by streaming the levels. Table construction is O(2^D·M²) per (level, width), once.
3. **D3 (bookkeeping).** The Gate 1b summary hash (ececd025f9d0366f) is missing from DECISIONS.
4. **D4 (scope of a stability claim).** The D16-versus-D20 check covers S1 and S2 shards only; it says nothing about S4.
5. **D5 (framing of the brief).** "Beats it by 4.8–6.5 pp" in the meeting brief mixes the cost-confounded 4.8 with the identical-data 6.5. Corrected in the brief.

## 4. Challenge to the central result
- **Does trellis decoding beat awqpe_bl under the same success criterion?** Yes: same metric, same trials. On identical data, +6.50 pp. Exploratory, one frozen pool.
- **Is the +1.66 pp overlap benefit robust?**
  - It is robust to replicate and to D.
  - It is not uniform across strata: it vanishes on near-tie final-digit phases (S1) and is largest on boundary-hard phases (S2). It is +1.77 pp on uniformly drawn phases (S4).
  - It is a post hoc finding on a frozen test pool, with SHOTS getting 1.41× the U and round-robin allocation.
- **Could it be the sample, register or decoder approximation?**
  - Sampling: replicate stability and the CIs make chance unlikely within this pool.
  - Register: only n=32 is frozen. The development pilot gives n=12–40 with wide CIs: −0.89, 0.00, +1.89, +3.11, +1.44 pp.
  - Decoder approximation: P1 is stable from D=8 to D=16, and D16 equals D20 on 600 trial-paths. An approximation artefact is unlikely, but it is not excluded for S4.
- **What it establishes.**
  - Only that, in the ideal kernel model at n=32, with this static O-ext geometry and this round-robin comparator, overlap decoded by this approximate Bayes decoder scores higher than extra shots decoded by the same decoder.
  - It is **not** a general measurement-design claim. The comparator is not the best affordable shots allocation, the hardware widths differ (5 versus 4 qubits), and noise and other geometries are untested.
- **Evidence needed against the strongest affordable non-overlap design:**
  - (i) Shots allocated by an informative rule computable without a grid posterior. The trellis's forward–backward marginals can supply one; that is method development.
  - (ii) Equal-hardware comparisons (5-qubit chunk windows).
  - (iii) A pre-registered held-out test.

**Separation.**
- **Confirmed:** C-B, E1 and ES1 as frozen (gains over the earlier extended decoder and over faithful AWQPE).
- **Exploratory, verified:** the trellis's accuracy versus the reference; the n=32 rates and differences.
- **Hypotheses:** overlap's value grows with n under near-Bayes decoding; the trellis is near-optimal at n ≥ 24; the results transfer to noise or hardware.

## 5. Novelty and positioning
- **Not new:**
  - the chain structure across scales (Kitaev's consistency reconstruction; Kitaev, Shen and Vyalyi);
  - multi-bit inference across scales (Svore, Hastings and Freedman, arXiv:1304.0741, which also uses continuous rather than rounded per-scale estimates);
  - Bayesian post-processing of multi-scale phase data (BRPE, arXiv:2407.18339; grid Bayesian PE);
  - trellis, BCJR, forward–backward and max-sum dynamic programming (classical);
  - overlapping windowed blocks (Shukla and Vedula, arXiv:2509.05010, with hard consistency stitching).
- **Plausibly new, to be stated carefully:**
  - (a) The exact-transition finite-precision formulation for *windowed multi-bit* blocks, including overlap windows, with the half-cell shift that makes the rounding cell a floor cell.
  - (b) An exact marginal-MAP (cell-MAP) recursion on that truncated model (residual summed before digits are maximised), with complexity O(n·2^D·M).
  - (c) A controlled comparison on frozen, CRN-paired, held-out-protocol data showing that faithful AWQPE and certified stitching lose 6–30 pp to it.
  - Of these, (c) is the most defensible; (a) and (b) are applications of standard machinery whose novelty is "not found in our searches".
- **Proposed contribution statement:** "For windowed QPE we give a chain factorisation of the block likelihood and a finite-precision dynamic program that computes the cell-MAP estimate in time linear in the register size; on frozen, paired held-out data it matches a converged reference decoder and exceeds faithful AWQPE and certified stitching decoders by several to tens of percentage points in the ideal kernel model."
- **Unsafe without further evidence:**
  - "first Bayesian or trellis decoder for QPE";
  - "optimal" or "exact Bayes" decoding;
  - "exact in linear time" (it is approximate at fixed D);
  - "scales to arbitrary n";
  - "overlap beats extra shots" in general;
  - "outperforms the overlapping-block method of 2509.05010" (untested);
  - noise robustness or hardware readiness;
  - "convergence proven" (D16 = D20 on 600 trial-paths only);
  - any confirmatory language for D-055, D-056 or D-057.

## 6. ES2 draft assessment
- **Pre-specification.** The hypotheses are written before any ES2 data. P1 was, however, *generated* from the frozen ES1 n=32 test pool and the development pilot, so ES2 must use a fresh test pool (it does) and must say the hypothesis is post hoc in origin.
- **Separation.** The development seed (20261021) and the proposed fresh test seed are separate: adequate.
- **Sizing.** It uses phase-cluster SDs of per-phase means over 3 replicates, which is the correct clustering. For Holm over 8 tests and δ = 1 pp at 80% power, about (2.73 + 0.84)² · 0.21² / 0.01² ≈ 5,600 clusters per cell, consistent with 6,000.
- **Problems found:**
  1. **P2 is confounded.** It compares different decoders on different data at 1.41× different cost. Replace it with P2′ = trellis(STATIC) − awqpe_bl(STATIC), a decoder comparison on identical data like C-B. Add P2″ = trellis(SHOTS) − faithful(SHOTS) as a secondary.
  2. **Stratum heterogeneity.** Pre-declare S4 (uniform phases) as a key secondary for P1, or make the uniform-prior estimand co-primary if a measurement-design claim is wanted.
  3. **Comparator strength.** The round-robin comparator is not the best affordable shots design. State this as a limitation, or add a secondary arm with shots allocated from trellis marginals, frozen in advance.
  4. **Approximation rule.** Pre-declare D=16, a D=20 subset spanning all strata, and a rule: if agreement < 99.5% on any stratum, report the decoder approximation as unresolved for that cell.
  5. **Exclusions and stopping.** Single look; exclusions only for unreachable matches (none expected). Both need explicit text.
  6. **Most important question.** For the AQT paper the decisive question is the decoder one: how much of faithful AWQPE's loss a scalable near-Bayes decoder recovers, across n, on identical data. That has large effects and is cheap to confirm. P1 (overlap design) is secondary unless Alok wants a measurement-design paper.
- **Feasibility.** About 2–3 CPU-hours including a D=20 subset. Feasible after the exams.
- **Recommendation.** Proceed only after Alok agrees the direction, with the revisions above, a promoted and tested decoder module whose hash is frozen, and a decision record frozen before data.
