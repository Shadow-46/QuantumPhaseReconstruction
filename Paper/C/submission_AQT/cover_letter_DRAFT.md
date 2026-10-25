# Cover letter: DRAFT, not sent

**Status**
- Draft prepared 24 October 2026 for review by the corresponding author.
- Do not send until every co-author has approved the manuscript and every item in `SUBMISSION_CHECKLIST_AQT.md` is closed.
- Square-bracketed items must be completed by the authors. They are deliberately left open rather than invented.

---

[Date]

The Editors
*Advanced Quantum Technologies*

Dear Editors,

We submit the manuscript **"Decoding, Not Overlap, Carries the Gain in Windowed Quantum Phase Estimation: Held-Out
Tests of Allocation, Overlap, Decoding, and Stopping"** by Sanjay Lakshmanan R, S. Sountharrajan and Alok Shukla, for
consideration as a Research Article.

**Why this journal**

Windowed quantum phase estimation measures a phase in short blocks of controlled powers and is a practical route to
phase estimation on devices with few qubits. The adaptive windowed algorithm (AWQPE) of Shukla and Vedula was
published in *Advanced Quantum Technologies* (9(3), e00683, 2026). This manuscript asks which classical adaptations
of such an estimator pay at controlled quantum cost. It therefore addresses this journal's readership directly.

**Main findings**

Each confirmatory comparison was pre-declared and run once on held-out phases.
- **Decoding.** The windowed likelihood is an exact chain in the partial phases. A trellis decoder therefore finds
  the most probable answer in time linear in the register size. On identical measurement data for 12- to 40-bit
  phases, it raises exact success by 2.0–8.8 percentage points over a boundary-local stitching decoder and by
  11.5–33.9 points over AWQPE. All nine pre-declared tests pass after Holm correction. Further held-out tests show
  that the gain over AWQPE persists under readout, jitter and depolarising noise, at 2- and 6-bit windows and at every
  budget from 4 to 64 shots per window. A sequential Monte Carlo (particle-filter) posterior comes within a point of
  the trellis, so the gain is that of near-Bayes decoding; the trellis reaches it exactly, deterministically and
  about three times faster.
- **Overlap.** Overlapping windows outperform round-robin shots, but under near-Bayes decoding a pre-declared
  equivalence test finds them equivalent, within one percentage point, to shots allocated by expected information
  gain at equal or lower quantum cost (12-, 24- and 40-bit phases). This revises the view that overlap is itself the
  practical lever.
- **Other results.**
  - A closed-form infinite-shot failure floor of AWQPE at its suggested threshold, removed by a safe threshold.
  - Information-guided shot allocation.
  - Calibrated posterior-credible stopping.

All results come from an exact simulation model validated against circuit-level simulation; no hardware experiment is
reported.

**Related manuscripts**

Two companion manuscripts by the first author address windowed phase estimation within a modular Shor pipeline:
- a method for confidence-guided reconstruction;
- a controlled failure study.

Both are in preparation and have not been submitted. They share no data or results with this manuscript. No version
of this manuscript has been submitted elsewhere or posted as a preprint [update if an arXiv preprint is posted before
submission].

**Code and data**

The code, configurations, decision records and frozen analysis outputs will be released under the Apache-2.0
licence, with an archived DOI, before publication. They can be shared with the editors and reviewers on request.

**Authorship and declarations**

All authors have read and approved the manuscript [to be true before sending]. The authors declare no competing
interests. [Funding: confirm the statement in the manuscript.]

[Suggested reviewers, if requested by the submission system: to be chosen by the authors. None are proposed here.]

Yours sincerely,

S. Sountharrajan (corresponding author)
Department of Computer Science and Engineering, Amrita Vishwa Vidyapeetham, Chennai, India
s_sountharrajan@ch.amrita.edu
