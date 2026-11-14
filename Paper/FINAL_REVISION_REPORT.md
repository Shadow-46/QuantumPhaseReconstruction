# Paper C: final scientific and editorial revision (13 Nov 2026)

**Scope.** Text-only refinement of *Decoding, Not Overlap, Carries the Gain in Windowed Quantum Phase Estimation*. No experiment was run. No configuration, frozen code, raw data, decision record or generated number, table or figure was changed.

**Baseline.**
- Branch `research/awqpe-unified-adaptive`, commit `7dbd644`.
- The tracked working tree was clean. Untracked files are raw run outputs and were not touched.
- Final-draft PDFs in `Faculty_Outcome_Deliverables/PaperC_AQT_final_draft_2026-11-12/` are not overwritten.

**Status.** All changes are uncommitted and unpushed, awaiting your approval.

## 1. Files changed

11 files under `Paper/C/` (141 insertions, 68 deletions):
- `frontmatter.tex`, `preamble.tex`, `backmatter.tex`, `supp_body.tex`;
- `sections/01, 03, 06b, 08, 09, 10, 11`.

Not changed:
- `Paper/A*` and `Paper/B*`;
- `Paper/C/generated*/` and `Paper/C/figures*/`;
- `research/`, `docs/`, configurations, results;
- the master wrapper files (`C_master*.tex`, `C_supplementary*.tex`).

## 2. Scientific wording changes

| # | Location (current line) | Change | Why |
|---|---|---|---|
| A | `frontmatter.tex:31` | "Because the windowed likelihood factorises as an exact chain, a finite-state trellis decoder computes the most probable answer cell of a truncated model in time linear in the register size for fixed state depth and window widths." | The old wording ("finds the most probable answer cell in linear time") did not say the exactness is for a truncated model. |
| A | `01_introduction.tex:51` (Contribution 1) | Separates three claims: the factorisation is exact; the recursion is exact for the truncated model; the truncation is validated numerically, not certified. | Your requested sentence put the quadrature check under "the truncated model". The records say otherwise (§6). |
| A | `06b_trellis_decoding.tex:65` | New sentence stating the three claims, at the start of "Finite-precision state". | Makes the distinction explicit where the derivation is given. |
| A | `09_discussion.tex:15`; `11_conclusion.tex:7` | "Linear time for fixed state depth and window widths"; "the cell-MAP decision of a truncated model … the truncation is validated numerically". | Consistent qualification. |
| B | abstract; `01:63`; `06b:409` (Reading); `09:23`; `11:18` | SMC interpretation as you specified: "comes within one percentage point of the trellis in the tested settings, suggesting that the observed gain is primarily due to near-Bayes decoding"; the trellis is exact "for its finite-state truncated model". | The old "the gain is that of near-Bayes decoding, which the trellis makes exact" overstated the result. |
| C | abstract | Your two sentences on D-063 and D-064 scope, with two corrections (§6): "8 **base** shots", and "falls below the predeclared one-percentage-point margin" instead of "disappears". | Avoids implying that all noise types, widths and budgets were tested together. |
| C | `01:63`; `06b:379`; `06b:409`; `09:23`; `11:18` | "Vanishes / gone from 16 shots per window" becomes "falls below the predeclared one-point margin from 16 shots per window". §7.6 adds that at S0 = 16 the difference is still significant. | D-064 S: +0.77 pts at S0 = 16, 95% CI [0.10, 1.43], Holm p = 0.047. It is FAIL only because it is below 1 pt. |
| D | abstract; `01:46`, `01:84`; `06b:274`, `06b:409`; `09:52`; `11:27` | Equivalence is now always "within a predeclared one-point margin in the tested configurations", with scope (4-bit windows, ideal model, 8 base shots per window) where space allows. | No universal equivalence is implied. |
| E | abstract | "On identical measurement records within each comparison, for 12- to 40-bit registers with 8 base shots per window, it improves exact-numerator success over boundary-local stitching by 1.97 to 8.80 percentage points and over faithful AWQPE by 11.50 to 33.90 percentage points." The numbers are macros (`\SthreeGblTwelve` … `\SthreeGfNineForty`). | D-061 compares G_bl on the EXT arm and G_f on the round-robin arm: identical records within each comparison, not one common dataset. Values checked against the generated macros. |
| §4 | `06b:386` (§7.6, B bullet) | Added: "The results do not establish a practically meaningful accuracy advantage over the tested particle posterior. Rather, they suggest that the trellis reaches a similar level of reconstruction accuracy deterministically and at lower measured computational cost in the tested configurations. A differently configured particle filter could perform differently." | As requested. The last sentence keeps open that a better filter could do better. |
| §4 | `10_limitations.tex:46` | "A stronger or differently configured particle filter could close the remaining sub-point gap; in the tested settings the trellis's advantage over this particle posterior lies in exactness for its truncated model, determinism and measured cost, not in success." | Same qualification in the limitations. |
| §5 | `08_noise_circuit_validation.tex:16` | "Reproduces" becomes "agrees with the kernel model … at the tested sample sizes". Added your sentence: "The agreement is consistent with the analytical sampling model at the tested sample size; it does not establish equivalence between the circuit and analytical models for arbitrarily small deviations." | Avoids implying unrestricted equivalence. The existing power and depolarisation qualifiers are kept. |
| §5 | `10_limitations.tex:6`; `supp_body.tex:798` | The same "agrees … at the tested sample sizes" wording. | Consistency between the main text and the SI. |

## 3. Trellis accessibility (§3 of the task)

- **Algorithm 1** (`06b_trellis_decoding.tex:88`, a one-column float in §7.1) gives the six requested elements, in the notation of the derivation:
  - **Initial state:** finest level; R position bits.
  - **Emission tables:** at bin midpoints, built once per window shape.
  - **Emissions:** per level.
  - **Transition:** prepend the new digit bits.
  - **Sum/max elimination order:** log-sum-exp over position bits first, then max over digit bits with a backpointer.
  - **Backpointer reconstruction and final cell selection.**
- The box was checked line by line against `research/overlap/trellis.py` (`Trellis._run`, `_cell`). That includes the sub-step split when a step drops both position and digit bits, and the final sum over position bits that remain when D > n.
- **Packages:** `algorithm` and `algpseudocode` were added to `preamble.tex:19–20`.
- **No diagram was added.** The pseudocode covers the recursion, and a diagram would add a page without new content. You ranked the pseudocode box first.

## 4. Editorial changes

| Location | Change | Why |
|---|---|---|
| `03_methods_protocol.tex:186` | New paragraph, "The confirmatory tests at a glance". It sorts the tests into three kinds and places P5, P7, P8 and P9: **decoder comparisons** (C-B; D-061; D-063 N and W; D-064 S, B and P), **resource comparisons** (P6, E1, ES1; D-064 E) and the **design comparison** (D-063 H). | Makes C-B, E1, ES1, D-061, D-063 and D-064 distinguishable at a glance, and states that a decoder comparison says nothing on its own about which resource to buy. |
| `01_introduction.tex:46` | "On identical data" becomes "On identical measurement records". | Consistent terminology. |
| `backmatter.tex:43` | Lists D-063 and D-064 with D-061 as post-freeze runs. | The statement was out of date. |
| `backmatter.tex:56` | Code availability now says the repository is public but holds only an early partial snapshot, and that the implementation used here has not yet been released. | It said "not yet public there", which is inaccurate (§7). |
| `supp_body.tex:29` | The SI abstract now mentions the D-064 particle-filter section. | The section was missing from the summary. |

Not done:
- **No length cuts, and no negative results or limitations removed.**
- **The existing wording of P5–P9, C-B, E1 and ES1 is unchanged.** It already states each comparator and its scope. Rewriting it would risk changing interpretations that rest on frozen records.

## 5. Preservation checks

- **Generated layers:** `git status` shows 0 tracked changes under `Paper/C/generated*`, `Paper/C/figures*`, `research/` and `docs/`. Asset tests confirm byte-identical regeneration.
- **Numbers.** Every decimal number in the baseline PDF text is present in the revision, and no new decimal number appears:
  - main text: 845 → 846 occurrences (one repeat of an existing value);
  - SI: 881 → 881 occurrences.
- **Floats.** Table and figure captions and numbers are identical, Tables 4–9 included. Algorithm 1 is a separate float type and renumbers nothing.
- **Evidence labels.** The submission build shows no tags. A temporary internal-review build (`\def\PCInternalReview{}`) shows 88 tags with 0 errors; the temporary files were deleted.

## 6. Requested statements adjusted to match the records

The sources contradicted three requested wordings slightly, so I did not insert them verbatim:

1. **Contribution 1, "agrees with brute-force enumeration and high-order quadrature to numerical precision" for the truncated model.**
   - Brute-force agreement is on the truncated model (90 cases).
   - The 128-node Gauss–Legendre check is on the *untruncated* model, and agrees in cell decisions (fraction 1.000 in every geometry), not to numerical precision in mass.
   - The text now states both precisely.
2. **"Disappears from 16 shots per window."** At S0 = 16 the gain is still +0.77 pts and significant (Holm p = 0.047), but below the 1-pt margin. The text says "falls below the predeclared one-point margin".
3. **"At equal quantum cost" (equivalence).** The informed arm was matched at the last point with no more U-queries: 0.95–0.96× the overlap arm's cost. The text says "at matched quantum cost".

"8 shots per window" became "8 base shots per window": EXT adds one 4-shot overlap batch per boundary, and RR adds 4-shot chunk batches.

## 7. Items needing your or a co-author's attention

1. **Abstract length (AQT limit: 200 words). RESOLVED 14 Nov 2026.**
   - The user chose the 196-word version below, which is now in `frontmatter.tex`, with every number as a generated macro.
   - It keeps every required qualifier (A–E). It drops the allocation and stopping sentence (those results remain in the introduction, Sections 4 and 8, and the conclusion) and the sentence "Decoding gives the largest gains".
   - The earlier 287-word wording is superseded. Rebuilt: 0 errors, 0 undefined references, the same warnings as before, and decimal numbers unchanged.
   > Windowed quantum phase estimation reads a phase in short blocks of controlled powers. Pre-declared tests on held-out phases, in an exact model validated against circuit simulation, ask which classical choices pay at controlled quantum cost. Because the windowed likelihood factorises as an exact chain, a finite-state trellis decoder computes the most probable answer cell of a truncated model in time linear in the register size for fixed state depth and window widths. On identical measurement records within each comparison (12- to 40-bit registers, 8 base shots per window), it improves exact-numerator success over boundary-local stitching by 1.97 to 8.80 and over faithful AWQPE by 11.50 to 33.90 percentage points. Separate held-out tests extend this to readout and jitter noise, 2- and 6-bit windows, a published overlapping-block design, 4 to 64 shots per window and the tested depolarising noise; over boundary-local stitching the advantage falls below one point from 16 shots per window. A sequential Monte Carlo posterior comes within one percentage point of the trellis, suggesting that the gain is primarily due to near-Bayes decoding. At matched quantum cost, fixed overlap and information-guided shot allocation are equivalent within a predeclared one-point margin in the tested configurations.
2. **Code availability (fact found during the check).**
   - `github.com/Shadow-46/QuantumPhaseReconstruction` is **public**.
   - Its branch `research/awqpe-unified-adaptive` (commit `c0d2054`, 29 Sep 2026) contains an early snapshot of 271 research files. It has no trellis or overlap code.
   - The statement now says this. Please confirm the wording, and decide whether that branch should stay public before submission.
   - No DOI exists yet. The text promises one "at acceptance". Nothing was invented.
3. **CRediT.** The roles are internally consistent and unchanged:
   - first author: full set;
   - S. Sountharrajan: Supervision;
   - Alok Shukla: Conceptualization.
   Both co-authors must confirm. "Writing – review & editing" should be added only after they have reviewed. Dr Shukla's consent to authorship is still pending (source comment in `frontmatter.tex`).
4. **Companion manuscripts.**
   - The back matter says Papers A and B are "in preparation and not yet submitted". Paper A was planned for MethodsX in the third week of November; please confirm the status at submission.
   - The descriptions match the code: C_w is imported read-only from Paper A's frozen `Reconstruction/confidence.py`, and Paper C shares no data.
5. **Dr Shukla's review** of our reimplementation of his arXiv:2509.05010 decoder is still open on the submission checklist.

## 8. References

- **Keys.** 40 entries; no duplicate keys, DOIs or titles; nothing cited but undefined.
- **Uncited:** `mcnemar1947` is defined but not cited. BibTeX does not print it; it can be removed at leisure.
- **DOIs:** all are in `10.xxxx/...` form.
- **Entries without DOIs:** books (nielsenchuang, coverthomas2006, efron1993), kitaev1995 (arXiv), svore2014 (QIC issues no DOIs), holm1979 (JSTOR), zhong2024 (arXiv:2403.18072), and paperA/paperB (unpublished). All are as recorded in `docs/REFERENCE_CHECK.md` (25 Oct).
- **AWQPE:** the bib entry and text distinguish the arXiv-v3 implementation from the check against the published version (D-065). No access to the authors' code is claimed.
- **liu2001:** pages are omitted because the sources disagree; it is cited by chapter and DOI.
- **No new references** were added in this revision.

## 9. Build and test results

| Build | Errors | Undefined refs/cites | Overfull | Underfull | Pages (baseline) |
|---|---|---|---|---|---|
| C_master (two-column, primary) | 0 | 0 | 0 | 10 (10) | 25 (24) |
| C_supplementary (two-column, primary) | 0 | 0 | 0 | 3 (3) | 18 (18) |
| C_master_1col (check) | 0 | 0 | 10 (10) | 57 (56) | 58 (56) |
| C_supplementary_1col (check) | 0 | 0 | 12 (12) | 6 (6) | 38 (38) |

- **Baseline comparison.** Baseline counts come from building commit `7dbd644` in a temporary worktree, since removed. The only new warning is one underfull line in the single-column check build. The single-column overfull boxes are all in paragraphs that existed before.
- **Tests:** 96 passed. They cover all Paper C asset layers (byte-identical regeneration, source hashes, macros, forbidden-claim scans), the AWQPE worked examples and the numerical proof checks.
- **Forbidden-claim scan** of all sections, the frontmatter, the back matter and the SI: clean.
- **Visual check** of the abstract (p. 1), the tests-at-a-glance paragraph (p. 7) and Algorithm 1 (p. 14).
- **New PDFs** (the final draft is not overwritten), in `Faculty_Outcome_Deliverables/PaperC_AQT_final_draft_2026-11-12/`:
  - `PaperC_main_REVISION_2026-11-13.pdf`
  - `PaperC_SI_REVISION_2026-11-13.pdf`
  - `PaperC_main_1col_REVISION_2026-11-13.pdf`
  - `PaperC_SI_1col_REVISION_2026-11-13.pdf`

## 10. Submission-readiness assessment

**Scientifically ready.** Every headline claim now names its comparator, its evidence class and its tested scope:
- the trellis's exactness is stated for the truncated model, with the truncation validated rather than certified;
- the particle-filter result is presented as parity in accuracy, with deterministic and cheaper computation;
- the equivalence is bounded by its margin and configurations;
- circuit validation is bounded by sample size;
- every number is unchanged and traceable to frozen records.

**Not yet submittable**, for reasons outside the science:
1. ~~The abstract exceeds AQT's 200 words.~~ Resolved: the 196-word version is in place.
2. Co-author consent and approvals (Dr Shukla's consent; both co-authors' approval; CRediT).
3. Dr Shukla's review of our reimplementation of his decoder.
4. The code-release wording and decision (public repository with an early snapshot; DOI at acceptance).
5. AQT formatting at submission: template, "Figure" style, American English, and the table-of-contents image.
