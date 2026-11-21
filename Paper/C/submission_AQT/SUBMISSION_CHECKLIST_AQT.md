# Paper C → Advanced Quantum Technologies: submission checklist

- **Target.** Submission to AQT plus an arXiv preprint by 30 Nov 2026.
- **Status at 21 Nov 2026.** Nothing has been submitted, pushed or e-mailed.
- **Submission files** (AQT accepts a free-format first submission):
  - `Paper/C/build/C_AQT_main.pdf`: single-column, line-numbered manuscript.
  - `Paper/C/build/C_AQT_SI.pdf`: Supporting Information, a separate document with the title and both authors.

## Authorship (D-067, 21 Nov 2026)
- [x] Two authors: Sanjay Lakshmanan R; S. Sountharrajan (corresponding author, institutional e-mail, ORCID).
- [x] Dr Alok Shukla preferred an acknowledgement to co-authorship (meeting of 21 Nov 2026). He was removed from the front matter, the SI and Author Contributions, and thanked in the Acknowledgements.
- [ ] **S. Sountharrajan** confirms:
  - the corresponding-author role;
  - his contribution role (currently "Supervision"; add "Writing – review & editing" only after he has reviewed the manuscript);
  - the funding sentence in the Acknowledgements ("no specific grant").
- [ ] **S. Sountharrajan reads and approves** the final manuscript and the SI. AQT requires the corresponding author to ensure that all authors approve.
- [ ] Optional: send Dr Shukla the final PDF and ask him to confirm the acknowledgement wording.

## AQT format and house style (D-067)
- [x] Abstract: 196 words, impersonal, no references; title in title case; 7 keywords.
- [x] American English throughout the text and every generated caption. One quoted frozen-record string in an SI provenance table keeps its original spelling.
- [x] "Figure" and "Equation" in the text; "Supporting Information".
- [x] Back matter in Wiley order: Supporting Information note, Acknowledgements (with funding), Conflict of Interest, Author Contributions, Data Availability Statement.
- [x] Vector figures; three-rule tables; numbered references, one consistent style.
- [ ] **Table of Contents entry:** 50–60 words (`TOC_ENTRY.md`), and an image of 55 × 50 mm.
- [ ] Final cover letter (`cover_letter_DRAFT.md`): date and signature.
- [ ] Suggested reviewers, if the submission system asks; the authors choose.

## Science and verification (done)
- [x] Held-out tests D-061, D-063 and D-064; claims at their evidence class and tested scope.
- [x] Faithful AWQPE checked against the published AQT version (D-065).
- [x] Neutral naming of the arXiv:2509.05010 design (SV, SV stitching) and a consistent ε = 0.9 floor statement (D-066).
- [x] Every number is a generated macro with source hashes; the tests pass; all builds have 0 errors and 0 undefined references.

## Open, not blocking
- [ ] The decoder reading of arXiv:2509.05010 (SV stitching) has not been confirmed in writing by its authors. The paper says that it is our reimplementation, using the reading most favourable to the design.
- [ ] **Code release.** Push the code and add a Zenodo DOI, or keep "DOI at acceptance". Decide about the early snapshot already visible on the public branch.
- [ ] **arXiv.** Check whether your account needs an endorsement for quant-ph. Post the submitted version after submission.
