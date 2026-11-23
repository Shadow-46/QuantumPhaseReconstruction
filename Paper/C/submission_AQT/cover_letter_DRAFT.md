[Date of submission]

The Editors
*Advanced Quantum Technologies*

Dear Editors,

We submit the manuscript **"Decoding, Not Overlap, Carries the Gain in Windowed Quantum Phase Estimation: Held-Out
Tests of Allocation, Overlap, Decoding, and Stopping"** by Sanjay Lakshmanan R and S. Sountharrajan for consideration
as a Research Article.

**Why this journal.** Windowed quantum phase estimation measures a phase in short blocks of controlled powers and is a
practical route to phase estimation on devices with few qubits. The adaptive windowed algorithm (AWQPE) of Shukla and
Vedula was published in *Advanced Quantum Technologies* (9, e00683, 2026). Our manuscript asks which classical
adaptations of such an estimator pay at controlled quantum cost, and so addresses this journal's readership directly.

**Main findings.** Each confirmatory comparison was declared in advance and run once on held-out phases.
- **Decoding.** The windowed likelihood factorizes as an exact chain, so a finite-state trellis decoder computes the
  most probable answer cell of a truncated model in time linear in the register size. On identical measurement
  records for 12- to 40-bit registers, it raises exact success by 1.97 to 8.80 percentage points over a
  boundary-local stitching decoder and by 11.50 to 33.90 points over AWQPE; all nine pre-declared tests pass after
  Holm correction. Further held-out tests show that the gain over AWQPE persists under readout, jitter and
  depolarizing noise, at 2- and 6-bit windows and at budgets of 4 to 64 shots per window. A sequential Monte Carlo
  posterior comes within one percentage point of the trellis, which suggests that the gain is primarily due to
  near-Bayes decoding; the trellis reaches it deterministically and at lower measured cost.
- **Overlap.** Overlapping windows outperform round-robin shots, but under near-Bayes decoding a pre-declared
  equivalence test finds fixed overlap and information-guided shot allocation equivalent within one percentage
  point at matched quantum cost, in the tested configurations.
- **Other results.** An infinite-shot failure floor of AWQPE at its suggested threshold, characterized in closed form
  and removed by an a priori safe threshold; information-guided shot allocation; and calibrated posterior-credible
  stopping.

All results come from an exact simulation model validated against circuit-level simulation; no hardware experiment is
reported, and the manuscript states this as a limitation.

**Related manuscripts.** Two companion manuscripts by the first author, both in preparation and not submitted, address
windowed phase estimation within a modular Shor pipeline. They share no data or results with this manuscript. This
manuscript has not been submitted elsewhere.

**Code and data.** The code, configurations, decision records and frozen analysis outputs will be released under the
Apache-2.0 license, with an archived DOI, before publication, and can be shared with the editors and reviewers on
request.

**Declarations.** Both authors have read and approved the manuscript. The authors declare no conflict of interest.
The use of a generative AI assistant in preparing the code and text is disclosed in the manuscript ("Use of Generative
AI"); no research data or results were generated or altered by AI.

Yours sincerely,

S. Sountharrajan (corresponding author)
Department of Computer Science and Engineering, Amrita Vishwa Vidyapeetham, Chennai, India
s_sountharrajan@ch.amrita.edu

on behalf of both authors
