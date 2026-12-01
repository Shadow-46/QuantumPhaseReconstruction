[Date of submission]

The Editors
*Advanced Quantum Technologies*

Dear Editors,

We submit the manuscript **"Near-Bayes Decoding, Not Overlap, Drives Accuracy in Windowed Quantum Phase Estimation"**
by Sanjay Lakshmanan R and S. Sountharrajan for consideration as a Research Article.

**Why this journal.** Windowed quantum phase estimation measures a phase in short blocks of controlled powers and is a
practical route to phase estimation on devices with few qubits. The adaptive windowed algorithm (AWQPE) of Shukla and
Vedula was published in *Advanced Quantum Technologies* (9, e00683, 2026). Our manuscript asks which classical choices
of such an estimator pay off at controlled quantum cost, and so addresses this journal's readership directly.

**Main findings.** Each confirmatory comparison was declared in advance and run once on held-out phases.
- **A linear-time near-Bayes decoder.** The windowed likelihood factorizes as an exact chain, so a finite-state trellis
  decoder computes the most probable answer cell of a truncated model deterministically and in time linear in the
  register size. On identical measurement records for 12- to 40-bit registers it raises exact success over AWQPE by
  11.50 to 33.90 percentage points. The gain persists under readout, jitter and depolarizing noise, at 2- and 6-bit
  windows and at budgets of 4 to 64 shots per window. We report where it does not hold: over a good stitching rule it
  falls below one point with 6-bit windows or 16 or more shots per window. A particle-filter posterior comes within a
  point of the trellis, so the contribution of the trellis is computational: the same accuracy deterministically and
  at lower measured cost.
- **What overlap is worth.** Under near-Bayes decoding, a pre-declared equivalence test finds overlapping windows and
  information-guided shot allocation equivalent within one percentage point, with informed shots at no greater quantum
  cost; two propositions explain why.
- **Position among standard estimators.** At exactly equal quantum cost, windowed estimation with the trellis beats
  robust phase estimation (in the tested configuration) but trails iterative and textbook phase estimation, which use
  feed-forward or more control qubits; this places windowed estimators among designs for hardware without mid-circuit
  feed-forward.
- **Other results.** An infinite-shot failure floor of AWQPE at its suggested threshold, given in closed form and
  removed by an a priori safe threshold; information-guided shot allocation; and calibrated posterior-credible
  stopping.

All results come from an exact simulation model validated against circuit-level simulation; no hardware experiment is
reported, and the manuscript states this as a limitation.

**Disclosure.** Dr Alok Shukla, a co-author of AWQPE, gave technical advice on this study and is acknowledged; he is not
an author, did not run the experiments or analyses, and supplied no code. We would be grateful if reviewers with a
close connection to either group could be avoided.

**Related manuscripts.** Two companion manuscripts by the first author, not yet submitted, address windowed phase
estimation within a modular Shor pipeline. They share no data or results with this manuscript. This manuscript has not
been submitted elsewhere.

**Code and data.** The code, configurations, decision records and frozen analysis outputs are public under the
Apache-2.0 license (https://github.com/Shadow-46/QuantumPhaseReconstruction, branch research/awqpe-unified-adaptive);
the raw per-trial records will be archived with a DOI before publication.

**Declarations.** [Keep this sentence only after both authors have approved the final files:] Both authors have read
and approved the manuscript. The use of a generative AI assistant in preparing
the code and text is disclosed in the manuscript ("Use of Generative AI"); no research data or results were generated
or altered by AI.

Yours sincerely,

S. Sountharrajan (corresponding author)
Department of Computer Science and Engineering, Amrita Vishwa Vidyapeetham, Chennai, India
s_sountharrajan@ch.amrita.edu

on behalf of both authors
