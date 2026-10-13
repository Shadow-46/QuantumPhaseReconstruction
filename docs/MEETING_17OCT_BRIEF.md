# Brief for the 17 Oct meeting with Alok Shukla (Paper C) — revised 2026-10-14 after the independent audit

Evidence classes: **[CONF]** frozen confirmatory test; **[EXPL]** exploratory analysis of frozen records (verified by audit); **[DEV]** development-split data; **[HYP]** hypothesis.

## A. Facts

### 1. What is solid [CONF], unchanged
- **Faithful AWQPE at ε = 0.9** has an exact infinite-shot failure floor (closed form); ε_safe removes it.
- **Allocation.** Expected-information-gain allocation beats uniform; Fisher-information allocation is harmful.
- **Credible stopping** holds its coverage out of sample.
- **C-B.** awqpe_bl beats awqpe_ext on identical overlap data.
- **E1** (n = 12, 16) and **ES1** (n = 12, 32): overlap + awqpe_bl beats extra shots decoded by **faithful** AWQPE at equal or greater quantum cost.

### 2. What the trellis decoder establishes [EXPL; audit PASS WITH CAVEATS]
- **The likelihood is a chain.** For windowed QPE with 4-bit chunks and chunk-aligned overlap windows, the likelihood is an exact chain over the digits (Kitaev's cross-scale structure, used with soft likelihoods).
- **A finite-precision dynamic program computes cell-MAP in O(n·2^D·M) time.** It is exact on a truncated model; D is the per-level precision. Memory in this implementation is O(n·2^D) per trial plus tables.
- **Validation.**
  - Equals brute force exactly on small instances.
  - Matches exhaustive exact-model cell-MAP on 360 synthetic trials at D = 16.
  - Matches the converged reference on 2,868 frozen E1 trial-paths, and an independent Bayes decoder on 46,854 frozen ES1 n = 12 trials.
  - **Not certified optimal.** D = 16 and D = 20 agree on 600 n = 32 trial-paths, covering two strata only.
- **On frozen ES1 n = 32, identical overlap data:** trellis 0.817 against awqpe_bl 0.752, so **+6.5 pp**. On the extra-shots data: trellis 0.800 against faithful AWQPE 0.504 (ε 0.9).

### 3. What remains exploratory or hypothetical
- **[EXPL]** At n = 32, overlap decoded by the trellis beats extra shots decoded by the trellis by +1.66 pp. The shots arm gets 1.41× the quantum cost. The effect is **stratum-dependent**: about 0 on near-tie phases, +3.2 on boundary-hard phases, +1.8 on uniform phases.
- **[DEV]** Across n = 12–40 the overlap advantage is about 0 at n ≤ 16 and positive in point estimate at n ≥ 24, with wide intervals.
- **[HYP]** Overlap's value grows with n under near-Bayes decoding; the trellis is near-optimal for n ≥ 24; the findings transfer to noise or hardware.

### 4. How this changes ES1's practical claim
- **The ES1 result stands:** a gain over faithful decoding.
- **Its interpretation does not.** Paper C currently presents awqpe_bl as the practical choice "for pipelines that cannot afford a posterior". A near-Bayes decoder *is* affordable, linear in n at fixed precision, and beats awqpe_bl by 6.5 pp on the same data. The practical recommendation should become "decode with the structured decoder"; overlap is then a separate design question.

### 5. Relation to Alok's overlapping-block method (arXiv:2509.05010)
- His design already uses overlapping blocks with hard consistency stitching (see NOTE_OVERLAP_PRIOR_ART_2509_05010.md).
- ES1's geometry differs: an extra straddling 5-qubit window rather than shifted blocks.
- The trellis decoder could decode **both** designs, given chunk-aligned offsets or an extension to emissions on transitions.
- No head-to-head comparison exists. Do not claim either design is better.

### 6. Novelty (audit §5)
- **Not new:** the cross-scale chain (Kitaev), multi-bit inference (Svore et al.), Bayesian post-processing (BRPE, grid Bayes), trellis/BCJR dynamic programming, and overlapping blocks (2509.05010).
- **Plausibly new:** the exact-transition, finite-precision cell-MAP recursion for windowed multi-bit blocks with overlap windows, and the controlled frozen-data comparison. "Not found in our searches" is **not** a claim of priority.

## B. Decisions needing Alok's input
1. **Direction.**
   - (a) Keep Paper C's scope, revise the ES1/E1 interpretation, and mention the decoder as future work; or
   - (b) reframe Paper C around "decoding is the bottleneck", with the decoder as a contribution and a confirmatory ES2 after the exams; or
   - (c) split: Paper C with honest interpretation, plus a decoder paper (Paper D).
2. **His overlapping-block design:** positioning text only; a head-to-head under a common decoder; or a joint framing.
3. **ES2 scope**, if (b) or (c). The revised draft has a decoder-gain primary on identical data, overlap-versus-shots under the trellis as co-primary or secondary, and S4 pre-declared. It runs after 23 Oct.
4. **Authorship and collaboration:** his role on Paper C (and Paper D, if split), given his group's prior work on AWQPE and overlapping blocks; who writes the decoder method; the code-release timing.
5. **Pending metadata:** funding, competing interests, code repository and DOI.

## C. Pointers
- docs/TRELLIS_AUDIT_2026-10-14.md — verified claims, discrepancies, ES2 assessment.
- docs/TRELLIS_FEASIBILITY_REPORT.md — derivation and gates. Read with the audit's corrections: cost direction, memory, and the D = 20 scope.
- docs/ES2_PROTOCOL_DRAFT.md (revised); docs/DECISIONS.md D-052 to D-058.
