# Paper C: next research plan (2026-10-13)

Status: approved planning document. It is not a frozen experiment record; decisions that run analyses are in docs/DECISIONS.md (D-055 onward). Nothing here changes a frozen result or the manuscript's scientific claims before the 17 Oct meeting.

## 1. Inspection findings
- **Repository.**
  - At inspection, HEAD was 31300ab; 239 tests passed and 15/15 fingerprints matched.
  - The extension-asset tests (research/tests/test_paper_c_assets_ext.py) were untracked; they are now committed (b7851b4).
  - The paper is 23 pp two-column, with a 6 pp supplement.
- **F1, prior art by the mentor's group.** Shukla and Vedula, arXiv:2509.05010 ("A Modular, Adaptive, and Scalable Quantum Factoring Algorithm"), already uses overlapping blocks:
  - a user-chosen overlap vector, typically 2 bits;
  - right-to-left stitching with a pass/fail consistency check plus carry, over the top-k most frequent outcomes per block (max_limit_combos pruning).
  - It reports no quantitative study of overlap versus shots or cost.
  - Paper C cites it only as an application of the modular structure. ES1's fixed overlap at every boundary must be positioned against it: the geometry differs (an extra straddling (m+1)-qubit window, not shifted blocks), the decoder differs (count-based certified substitution, not candidate consistency), and the evidence differs (held-out, equal-U, CRN-paired tests).
- **F2, ES1's scalability premise.**
  - "No posterior is affordable at n=32" holds for the grid posterior (2^(n+r) points). The windowed likelihood, however, has chain structure over bit positions.
  - A trellis or forward-backward decoder with a bounded state (θ quantised at each offset) may approximate Bayes cell-MAP in O(n·2^D) time.
  - No work applying this to windowed QPE was found. Related: Bayesian RPE (arXiv:2407.18339), which is Bayesian post-processing of multi-scale single-qubit data; and Svore, Hastings and Freedman (arXiv:1304.0741), multi-bit inference.
  - If such a decoder works at n=32 it would likely dominate awqpe_bl.
- **F3, the defensible core.**
  - Confirmatory results: the failure floor and its closed-form safe threshold; EIG allocation over uniform, with Fisher harmful; P6; calibrated credible stopping; C-B; and E1 and ES1 as gains over faithful decoding.
  - A unifying thesis supported by D1-R, P5 (D2), P9 and the F6 ladder: in windowed QPE most of the loss is in decoding, not in measurement design.

## 2. Analyses run on 13 Oct (analysis-only, exploratory)
**A1 (D-055): approximate-Bayes replay of the frozen ES1 n=12 trajectories.**
- 313/313 shards were reproduced, and the rebuilt counts re-decode to the stored outcomes in every trial.
- Midpoint R6 and R8 winners agree in 100% of trials, and 128-node Gauss-Legendre agrees with them in 100% of 1,950 sampled trials.

| Quantity (n=12, 15,618 clusters) | Estimate | 95% CI |
|---|---|---|
| Bayes on fixed overlap minus Bayes on round-robin shots (U ratio 1.41) | -0.44 pp | [-0.73, -0.14] |
| awqpe_bl minus Bayes, same overlap data | -2.00 pp | [-2.22, -1.78] |
| awqpe_bl on overlap minus Bayes on shots | -2.45 pp | [-2.76, -2.12] |
| Bayes minus faithful AWQPE, both on shots | +16.7 (eps 0.9) / +11.9 (eps_safe) pp | |

**Reading.** This matches D1-R on E1. Where a Bayes decoder is affordable, extra shots decoded by it beat overlap decoded by awqpe_bl, and almost all of ES1's gain is recovered by better decoding of the shots. ES1's practical value therefore depends on the posterior-free premise (F2).

## 3. Interview (13 Oct)
1. Priority: the strongest journal paper. Willing to delay past exams for a decisive analysis.
2. A structured decoder that might demote awqpe_bl: discuss with Alok first.
3. Pre-meeting effort: a feasibility prototype (analysis-only, exploratory, not in the manuscript).
4. Venue: Advanced Quantum Technologies, where AWQPE itself appeared.
5. arXiv:2509.05010: let Alok decide how it is treated; prepare a comparison note.

## 4. Candidate comparison

| ID | Candidate | Importance | Novelty | Effect on paper | Cost | Main risk | Before 17 Oct | New data | Could change main claim | Go / no-go |
|---|---|---|---|---|---|---|---|---|---|---|
| A0 | Track the untracked tests | med | - | integrity | minutes | none | done | no | no | done |
| A1 | ES1 n=12 approximate-Bayes replay | med | low | sharpens ES1 framing | 0.6 CPU-h | post hoc | done | no | no | done (passed) |
| **A2** | **Trellis near-Bayes decoder: validate on frozen E1 n=12/16 against D1-R, then apply to frozen ES1 n=32** | high | high | decisive for ES1's premise; possible new method | ~1 day of code, a few CPU-h | approximation bias; implementation error | prototype yes | no | yes | Validation: success within 0.3 pp of D1-R cell-MAP and cell agreement >= 99% at n=12 and n=16, else stop |
| B1 | Confirmatory ES1-vs-Bayes test at n=12/16 | low-med | low | makes "use the posterior" confirmatory | ~10 CPU-h plus protocol | cannot reach n=32 | no | yes | no | only if A1/A2 leave a real ambiguity (A1 makes this unlikely) |
| B2 | Head-to-head with the 2509.05010 overlapping-block design at equal U | high | med | positions ES1 | implementation plus protocol | how the design is mapped | no | yes (or a frozen-data reimplementation) | maybe | Alok's decision |
| C1 | Positioning against 2509.05010; decoding-centred thesis | high | - | high | text | tone toward the mentor's work | note only | no | framing | after the meeting |
| C2 | Write up the structured decoder | high | high | high | depends on A2 | - | after exams | no | yes | only if A2 passes |
| C3 | Consolidate repeated qualifiers; fit the AQT length | med | - | readability | text | none | after the meeting | no | no | after the scope decision |
| D | Noise, hardware, width-3, E2, Track A confirmatory, sweeps | low | - | - | high | scope creep | - | yes | - | rejected or deferred |

**Single best next step: A2.** It is analysis-only on frozen records, it tests the premise that ES1's practical claim rests on, and both outcomes are informative.

## 5. A2 protocol outline (decision record D-056 to be written before any validation run)
- **Model.** Write φ = (c + u)/2^n, with c the n-bit answer cell and u in [-1/2, 1/2). A block at offset k and width m observes θ_k = frac(2^k φ).
  - Process offsets from finest to coarsest. The state is θ quantised to D bits (D = m + δ, δ in {2, 4, 6}).
  - Each transition prepends the next chunk's m bits and drops the low bits; u is discretised to Q levels.
  - Overlap blocks enter as additional emission terms on the state.
- **Decoders.** Forward-backward (approximate cell marginal) and Viterbi (joint MAP), at cost O(Q·n·2^D·2^m).
- **Validation (frozen E1, analysis-only).**
  - Capture counts with d1r_refine._hooked_replay on a fixed sample of 20 shards per register.
  - Compare the chosen cell and success with the D1-R midpoint cell-MAP winners (F_win_R10_mid, S_win_R10_mid).
  - Go only if success is within 0.3 pp and cell agreement is at least 99% at both n=12 and n=16, for some declared (D, Q). Otherwise stop and report.
- **Application (only if validation passes).**
  - Replay the frozen ES1 n=32 shards and decode SHOTS (upper match) and STATIC with the trellis decoder.
  - Compare with the stored bl_exact and shots_exact_up, and profile runtime against n.
  - Exploratory; no p-values; not in the manuscript before the meeting.
- **Interpretation rules (declared now).**
  - If trellis-Bayes on SHOTS beats awqpe_bl on STATIC at n=32 by more than 1 pp, ES1's posterior-free niche does not survive. The paper would then be reframed around decoding, with awqpe_bl as a cheap baseline, subject to Alok.
  - If the decoder fails validation, or does not beat awqpe_bl, ES1's niche is supported with evidence.

## 6. Schedule
- **13 Oct.** A0 and A1 done; this document written.
- **14-16 Oct.** D-056, then the A2 prototype and validation, and the n=32 application if validation passes. Meeting pack in docs/:
  - the A1/A2 results note;
  - the comparison note on 2509.05010;
  - decisions for Alok: the structured-decoder direction, how his design is treated, E1 versus ES1 as the headline, and authorship.
- **After 17 Oct.** Manuscript changes (C1-C3), B2 and/or C2 as decided at the meeting. No confirmatory runs before the exams from 23 Oct.

## 7. Status update (2026-10-13, end of night; appended — earlier sections and criteria unchanged)
- **A2 completed** (D-056; docs/TRELLIS_FEASIBILITY_REPORT.md).
  - The derivation holds: the chain in the partial phases is exact and the D-bit transition is exact. The plan's proposed separate Q factor was unnecessary; the residual is the low D-4 bits of the state.
  - Gate 1 PASS. Gate 2 GO under the unchanged thresholds (D=16: 100% agreement, 0.00 pp, both registers and paths).
  - Gate 3 on frozen ES1 n=32: trellis on shots beats awqpe_bl on overlap by +4.84 pp. Under the interpretation rule declared in section 5, **ES1's posterior-free niche does not survive at n=32 under the tested conditions.**
- **D-057 development pilot (new, development split).** Overlap's value under trellis decoding is near zero at n <= 16 and positive in point estimate at n >= 24 (significant only at n=32 at this size). It informs whether to propose ES2.
- **Next, for the meeting:** docs/MEETING_17OCT_BRIEF.md and docs/NOTE_OVERLAP_PRIOR_ART_2509_05010.md. No manuscript change before the meeting.
