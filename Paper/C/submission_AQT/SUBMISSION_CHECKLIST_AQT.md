# Paper C → Advanced Quantum Technologies: submission checklist

- **Target.** Tentative submission window: second week of November 2026 (9–15 Nov).
- **Status at 24 Oct 2026.** Nothing has been submitted, pushed or e-mailed.

## Blocking (must be closed before submission)
- [ ] **Dr Alok Shukla's consent to authorship**, in writing. He must also confirm:
  - his name form and affiliation (currently "School of Arts and Sciences, Ahmedabad University, Ahmedabad, India", taken from his university page);
  - his e-mail address, which AQT requires for every co-author and which is currently missing;
  - his CRediT role (currently "Conceptualization").
  - If he declines, remove him from `C/frontmatter.tex`, `C/supp_body.tex`, the CRediT statement and the cover letter.
- [ ] **S. Sountharrajan** confirms:
  - the corresponding-author role;
  - his CRediT role (currently "Supervision");
  - the funding statement ("no specific grant").
- [ ] **Both co-authors read and approve** the manuscript and the SI. AQT requires the corresponding author to ensure this.
- [ ] Add "Writing – review & editing" to a co-author's CRediT roles only after he has actually reviewed the manuscript.
- [ ] **Faithful-AWQPE wording.** Limitations and Section 2 say the published AQT version "was not accessible to us".
  - With Dr Shukla as co-author, either check the implementation against the published version and update this text,
  - or keep it and explain it in the cover letter.
- [ ] **Table of Contents image**, 55 × 50 mm (see `TOC_ENTRY.md`).

## Recommended
- [ ] **Length.** About 19,700 words with 17 display items, against a typical 3,000–8,000 words. Decide whether to move:
  - the P7 unified controller;
  - the P9/P10 noise detail;
  - the E1 ladder or the C-B/E1 detail;
  to the SI.
- [ ] **Preprint.** Decide whether to post the submitted version on arXiv (AQT allows it).
- [ ] **Code DOI.** Code is local only (no push, per the 24 Oct decision). The code-availability text promises release before publication; keep that promise or change the text.
- [ ] **Suggested reviewers**, if the submission system asks: chosen by the authors.

## Revision stage (not needed for a free-format first submission)
- [ ] American English throughout.
  - The generated captions in the approved layers are British. Regenerating them needs a decision record and new asset tests.
- [ ] "Figure" instead of "Fig."; "Equation (n)"; axis labels as "variable [unit]"; the AQT LaTeX template.

## Done (24 Oct 2026, D-062)
- [x] Decoder-centred revision.
  - New Section 7 with Table T8 and Figure F9.
  - Every number comes from generated macros with source hashes (`Paper/C/generated_s3`, tests in `research/tests/test_paper_c_assets_s3.py`).
- [x] Abstract at most 200 words, impersonal; title in title case; 7 keywords.
- [x] Three-author front matter with corresponding author and ORCIDs. The consent note is a source comment only and does not appear in the PDF.
- [x] Builds:
  - `Paper/C/build/C_master.pdf`, `C_supplementary.pdf` and both single-column checks;
  - 0 errors, 0 undefined references.
- [x] Cover letter draft (`cover_letter_DRAFT.md`) and guideline check (`AQT_GUIDELINES_CHECK.md`).
