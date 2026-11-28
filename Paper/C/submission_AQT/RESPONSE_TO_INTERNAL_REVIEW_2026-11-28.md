# Response to the internal review of Dr S. Sountharrajan (28 Nov 2026)

**Manuscript:** Paper C, revised title "Near-Bayes Decoding, Not Overlap, Drives Accuracy in Windowed Quantum Phase Estimation".
**Review received:** 69 annotated comments (`PaperC_annotated_SR_review.pdf`) and a writing guide.
**Decision record:** D-069 in `docs/DECISIONS.md`.

**Note on versions.** The review was made on the 17 Nov PDF. Two revisions followed before it arrived:

- **D-067, 21 Nov.** Dr Shukla asked to be acknowledged rather than listed as an author, so the paper now has two authors.
- **D-068, 25 Nov.** Editorial polish.

Every comment was checked against the current source. Section and table numbers below refer to the revised manuscript.

## New computations (authorised 28 Nov)

| Item | What was done | Class | Result |
|---|---|---|---|
| 7: baselines | **Test 5.** Windowed QPE ([4]^B, 8 shots per chunk, trellis decoder) against iterative QPE (8-shot majority vote with feed-forward), textbook QPE (mode of 8 runs) and robust phase estimation (4 + 4 shots per power). All arms at exactly equal U = 8(2^n − 1), n = 12, 24, 40. The test was declared before any data, piloted for timing only, and run once on 9,000 fresh held-out trials. | Confirmatory | Windowed beats RPE by +3.6 to +6.0 pts. It trails IQPE by 3.5 to 9.7 pts and textbook QPE by 5.3 to 12.1 pts; both gaps grow with n. Holm p ≤ 1.2e-3 throughout. |
| 13: truncation | D = 16 against D = 20 on 1,000 regenerated held-out clusters per register size at n = 12, 24 and 40, on the overlap arm and the informed-shots arm. This replaces the 150-trial check. | Validation | Main text Section 3.3; SI Table S-trunc. |
| 14: unshown evidence | Exponent-per-U-query evaluations for m = 2 to 6: a new figure (Section 6.1) and a JSON table in the repository. | Validation (analytic) | Overlap is more efficient only when \|β − ½\| ≲ 0.17, which covers 28 to 36% of uniform remainders. A 1-bit shift is at least as efficient as a 2-bit shift for 72 to 77% of remainders. |

The baseline result narrows the paper's significance, and it is reported as such. Windowed QPE is now positioned as a design for hardware without mid-circuit feed-forward. In that class it beats RPE; iterative QPE with feed-forward is more accurate at equal cost.

## Major / content issues (19)

| # | Comment | Response |
|---|---|---|
| 1 | Authorship conflict | Dr Shukla is not an author (D-067); he is acknowledged. The Conflict of Interest section now discloses that he co-authored the baseline algorithm and the modular-factoring design, gave technical advice, did not run experiments or analyses, and supplied no code. "We did not have the authors' code" now reads "implemented independently from its published description; no code from its authors was used". |
| 2 | Project-log structure | The main text is rewritten around the decoder result: Introduction, Model, Trellis decoder, Protocol, Results (Sections 5–10), Discussion, Limitations. Run codes appear only in SI Table S1. The old Sections 5–6 (P6, BLAO, C-B, E1, ES1) moved to SI "Earlier overlap tests against stitching decoders". The two-column reading copy is 15 pages. |
| 3 | D2 "exploratory" contradiction | Limitations now states that the D2 arms in the allocation and overlap tests are confirmatory. Only the post hoc replays with an approximate Bayes decoder are exploratory. |
| 4 | 11,004 / 6,000 trial counts | One replicate per phase cluster. Test 1 has 9,000 trials in the primary cells plus 2 × 1,002 in the descriptive 2- and 6-bit cells, giving 11,004. The head-to-head family has 2 cells × 3,000 = 6,000. Explained in SI S1. |
| 5 | Table 1 out of date | Replaced by a current glossary (trellis, carry-aware and SV stitching, SMC) and a table of all confirmatory tests. "Table 1 predates…" removed. |
| 6 | Evidence classes incomplete | The confirmatory-test table lists every test, and SI Table S1 maps each to its decision record and run. |
| 7 | Missing baselines | New Test 5, Section 7. |
| 8 | Code not released | The research branch is pushed to the public repository and named in the Data Availability Statement. Raw per-trial records will go to an archive with a DOI at acceptance. |
| 9 | Title | Adopted as suggested. |
| 10 | Abstract overclaim (6-bit) | The abstract now says that with 6-bit windows a carry-aware stitching rule comes equally close, and that the gain over boundary-local stitching falls below one point at 16 or more shots per window. |
| 11 | Novelty is computational | Stated in the abstract, contribution 1 and the Test 3 paragraph. |
| 12 | Full proof of Prop. 1 | SI S2, a five-step proof. The main text keeps a sketch. |
| 13 | Thin truncation check | Extended; see New computations. |
| 14 | "Numerical evaluations, recorded with the code" | Replaced by a figure, generated macros and a JSON table. |
| 15 | Identical 24.33 [22.80, 25.93] | Confirmed from the data. For 6-bit windows ε_safe = 0.91, and all 3,000 decodes are bit-identical at 0.9 and 0.91. Explained in SI S1. |
| 16 | Runtime omits the 40.44 s table build | Amortised cost: 56.5 ms per trial over a 3,000-trial cell at n = 40, against 135 ms for the SMC. The trellis is cheaper once a window shape is reused for more than 439 trials. |
| 17 | "Tuned particle posterior" | Now reads "fixed on a development pilot by a declared rule, not tuned on test data". |
| 18 | Non-rejection is not agreement | Reworded. The 58 goodness-of-fit tests (4,000 shots per window) are described as "below what these tests can detect, not agreement". The 300-trial end-to-end check "excludes large discrepancies only". |
| 19 | Competing-interest statement | Rewritten (item 1). |

## Grammar (16)

All are applied:

1–3. The abstract is rewritten using the suggested wording.
4. "fixed before its single run".
5. "development stage" is no longer used as an adjective.
6. The "answer in brief" paragraph is removed.
7. "accounted for separately".
8. "credible stopping cost" (the sentence moved to the SI).
9–10. The double-parenthesis macros are replaced by "(C-B)" and "(E1)".
11. The math-mode bug that printed "Δ =-0.013" is fixed.
12–13. The duplicated-count captions moved to the SI cell tables.
14. The sentence is removed in the rewrite.
15. "This paper shares no data".
16. Citation lists are now sorted and compressed (`\biboptions{sort&compress}`).

## Unclear sentences and undefined terms (16)

| # | Response |
|---|---|
| 1 | The sentence is removed. Section 6 opens with the earlier results in separate sentences. |
| 2 | "chooses a batch on a chunk block, a batch on an overlap block, or to stop". |
| 3 | 216 = 2 × 3 × 2 × 2 × 3 × 3 readings of six ambiguous steps (Section 2.3). |
| 4 | Explicit formula, plus "rounded down to the nearest 0.01, less 0.02". |
| 5 | "including grid points, where it is the limit of a 0/0 form". |
| 6 | "log–log slope 0.98 in n up to n = 40, the largest register tested". |
| 7 | "changed point accuracy significantly in only 2 of 12 cells". |
| 8 | The pattern is now described: Aer counts appeared to decode slightly better. |
| 9 | A is defined (at most 2 overlap batches per trial). The budget multiplier r is renamed η, the grid refinement g and the boundary remainder β; r_l now means only the partial phase. |
| 10 | BLAO is spelled out once in the SI and is absent from the main text. |
| 11 | C-B appears only in the SI, where it is defined. |
| 12 | "The novelty check (D3)" is renamed "Agreement at the first decision". |
| 13 | D4/D6 removed from the main text. |
| 14 | Strata S0–S4 defined in the notation table and the protocol section. |
| 15 | [m]^B defined at first use. |
| 16 | Header "Stop (shots) / Fixed (shots) / Saving (shots)". The caption defines saving as fixed minus stop, in mean shots per trial. |

## References (17)

| Ref | Action |
|---|---|
| [3] Nielsen & Chuang | "10th Anniversary Edition" now appears in the title. The bibliography style had reduced the edition field to "10th". |
| [5] | The implementation note is moved out of the bib entry, into Section 2.2. |
| [18] Attia et al. | Inverse Problems 34(9), 095009 (2018). |
| [19] Zhong et al. | No journal version found (arXiv v2, Feb 2025); kept as arXiv. |
| [20] Paper A | C_w is defined in full in SI S3, so no result depends on the unpublished manuscript. |
| [22] | Psychon. Bull. Rev. 28, 795–812 (2021). |
| [23] | Bayesian Anal. 16(3), 961–989 (2021). |
| [39] Paper B | Kept as a disclosure. **Author action:** post it to arXiv, or drop the item. |
| Added | Griffiths & Niu; Parker & Plenio; Abrams & Lloyd; Aspuru-Guzik et al.; Lindley; Chaloner & Verdinelli; Davison & Hinkley; Field & Welsh; Schuirmann; Park & Darwiche; Dutkiewicz–Terhal–O'Brien; Ekerå (2020). |
| Corrected | "Ni, Li & Ying, PRX Quantum 4, 040341" is wrong: 040341 is Blunt et al. on statistical phase estimation. The Ni–Li–Ying paper is *Quantum* 7, 1165 (2023), which is cited instead. |

Each new entry carries its DOI. They were checked against publisher or index records on 28 Nov 2026; please re-check them before final submission.

## Writing guide (Section 6)

- **Structure:** decoder-led, history in the SI.
- **Lab-notebook language:** run codes and internal labels are out of the main text.
- **Scope:** stated once, in a table.
- **Abstract:** two effect sizes.
- **Terms:** window, chunk and block are defined in Section 2.1.
- **Notation:** a notation table, one meaning per symbol, proper minus signs.
- **Figures and tables:** the decoder-gain figure is Figure 1. Tables 6–8 are merged into one summary table, with every cell in the SI. Units are in the headers.
- **Proofs:** full proof of Prop. 1 in the SI.
- **Spelling:** American English throughout (AQT house style).

## Still open (author actions)

1. **Dr Sountharrajan** should approve the Conflict of Interest wording. In particular, confirm that Dr Shukla "did not run the experiments or analyses".
2. Post Paper A and Paper B to arXiv, or drop Paper B from the companion-manuscripts section.
3. Re-check the new reference details on the publishers' pages.
4. Update the cover letter to the new title and the baseline result.
5. Acceptance cannot be guaranteed. The revision addresses every comment, and reports the new baseline result even though it narrows the paper's claim.
