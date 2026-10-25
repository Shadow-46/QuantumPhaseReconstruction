# Paper C: submission checklist

The original scientific state was frozen at commit `c6aa863` (tag `experiments-frozen-2026-10-07` for the experiments). A user-authorised research phase then added text and theory changes, the ES1 confirmatory test (D-048 to D-050) and the exploratory D1 decoder-ceiling replay (D-047, D-051), on top of it at `fb1d45b` on branch `research/awqpe-unified-adaptive`. None of these commits is pushed or merged. Frozen runs, their results and the approved generated assets (`Paper/C/generated`, `Paper/C/figures`) are unchanged.

## Final builds

| Build | Role | File (`Paper/C/build/`) | Pages | sha256 (prefix) |
|---|---|---|---|---|
| Two-column main (`C_master.tex`) | **Submission (authoritative)** | `C_master.pdf` | 23 | `bb92fb2b798c3f07` |
| Two-column supplement (`C_supplementary.tex`) | **Submission (authoritative)** | `C_supplementary.pdf` | 6 | `932f6c8a676f1412` |
| Single-column main (`C_master_1col.tex`) | Secondary check only | `C_master_1col.pdf` | 50 | `a7565486be2ef9e8` |
| Single-column supplement (`C_supplementary_1col.tex`) | Secondary check only | `C_supplementary_1col.pdf` | 12 | `d8d1b1669e02050b` |

- **Build command:** `cd Paper && latexmk -r C/latexmkrc <master>.tex` (see `C/BUILD.md`).
- **Validated at `31300ab`:**
  - 0 errors and 0 undefined references or citations in all four builds;
  - 0 overfull boxes in both two-column builds; 14 small overfull boxes (at most 22 pt) in the single-column main build, secondary only;
  - 239/239 tests pass;
  - all 15 run fingerprints match (the 11 frozen runs, plus ES dev pilot, ES1, D1 and D1-R);
  - Paper A/B, frozen experiment code and configs, raw data and approved generated assets unchanged; new code and configs are limited to the allow-listed post-freeze additions;
  - forbidden-claim audit clean;
  - no evidence labels and no TODO, FIXME or placeholder text in either submission PDF.
- **Evidence tags** are hidden in the submission build. The internal-review switch is preserved: add `\def\PCInternalReview{}` as the first line of a master file. Never submit that build.
- The rebuilt PDF hashes may change with the build date or the TeX installation. Page counts and content should not.

## Scientific decisions for the author (new)

- [ ] **ES1 as co-headline?** ES1 (posterior-free overlap with `awqpe_bl`, n = 12 and 32) passed all four pre-declared tests with larger effects than E1. The manuscript currently keeps E1 as the primary practical result and reports ES1 in Section 6.6, the abstract and the conclusion. Promoting ES1 is an author decision.
- [ ] **E1 framing after D1-R (D-054).** A converged Bayes decoder shows that overlap carries no extra decision information and that Bayes decoding of the shots alone beats overlap + awqpe_bl by 2-3 pts. E1's advantage is therefore over faithful decoding only; the text now says so. Decide with Alok whether E1 should remain the practical headline, or whether ES1 (posterior-free, where no Bayes decoder is affordable) should carry the practical message.
- [ ] **D1-R convergence criterion.** The pre-declared criterion was not met (99.84/99.88% agreement < 99.9%); the midpoint values are reported as Gauss-Legendre-validated approximations, not a certified ceiling.
- [ ] **Page count.** The two-column main text grew from 18 to 23 pages (supplement 4 to 6). Check the venue limit.
- [ ] **Companion manuscripts.** Papers A and B are cited as unpublished manuscripts (`paperA`, `paperB` in `refs_C.bib`). Update the entries when their status changes.

## Remaining metadata and actions (author decisions)

- [ ] **Authorship and CRediT.** Finalise after the 17 October meeting. The current author list, affiliation and CRediT statement (sole author) stay unchanged until then. Files: `C/frontmatter.tex`, `C/backmatter.tex`, `C/supp_body.tex`.
- [ ] **Funding.** The current statement ("no specific grant") is provisional and must be confirmed. File: `C/backmatter.tex`.
- [ ] **Competing interests.** The current statement ("none") is provisional and must be confirmed. File: `C/backmatter.tex`.
- [ ] **Repository.** The Code availability text currently names `https://github.com/Shadow-46/QuantumPhaseReconstruction` as the release location. The Paper C code exists only on the unpushed branch `research/awqpe-unified-adaptive`. Before submission, either push or merge the branch, or reword the statement. Do not leave the text claiming the remote holds the code until it does. File: `C/backmatter.tex`.
- [ ] **Archive and DOI.** Keep the wording that the archived snapshot and DOI will be supplied at the appropriate stage. At that stage, deposit the snapshot together with the git-ignored raw run directories (now including `es_dev_pilot`, `es_confirm` and `d1_replay_e1`) and `docs/FREEZE_MANIFEST.md`, then insert the DOI. File: `C/backmatter.tex` (Code and Data availability).
- [ ] **AWQPE published version.** Only the AQT metadata could be verified (9(3) e00683, 2026); the full text returned HTTP 403. Confirm that the published text matches arXiv v3 if access becomes available.
- [ ] **Supplementary Table S5.** Keep the internal provenance labels (`RESULTS_LOG`, `original_awqpe`, …) as is. A presentation-only version is an optional later decision; it would require regenerating an approved asset.
- [ ] **Push or merge.** Do not push or merge the research branch until instructed.
