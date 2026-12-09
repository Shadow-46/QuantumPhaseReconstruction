# Building Paper C

Paper C is downstream of the experiment freeze (D-046, tag `experiments-frozen-2026-10-07`). Building never touches experiment code, configs or results.

**The AQT builds (`C_AQT_main.tex`, `C_AQT_SI.tex`) are the submission files (D-067).** The two-column builds are reading
copies; the single-column `C_master_1col`/`C_supplementary_1col` builds are validation targets.

```
cd Paper
latexmk -r C/latexmkrc C_master.tex                # PRIMARY: two-column main text (elsarticle final,5p,times)
latexmk -r C/latexmkrc C_supplementary.tex         # PRIMARY: two-column Supplementary Information
latexmk -r C/latexmkrc C_master_1col.tex           # check: single-column preprint
latexmk -r C/latexmkrc C_supplementary_1col.tex    # check: single-column preprint
```

**Two-column line-numbered AQT upload (9 Dec 2026).** `latexmk -r C/latexmkrc C_AQT2col_main.tex` and `C_AQT2col_SI.tex`: the two-column layout of C_master/C_supplementary with line numbers (profile `C/config/aqt2col.tex`); these are the files chosen for upload.

**Advanced Quantum Technologies submission (D-067).** `latexmk -r C/latexmkrc C_AQT_main.tex` and `C_AQT_SI.tex`: single-column, 12 pt, line-numbered review manuscript and Supporting Information (journal profile `C/config/aqt.tex`). AQT accepts a free-format first submission; Wiley typesets the final article.

## Layout

- **Shared bodies.** The two-column and single-column wrappers differ only in their `\documentclass` line. Both input the same body: `C/main_body.tex` for the main text and `C/supp_body.tex` for the supplement.
- **Generated floats are never edited.** A wide float is placed with `\PCwide{<file>}`, defined in `C/preamble.tex`. In two-column mode it sets a generated `figure`/`table` snippet as `figure*`/`table*`; in single-column mode it inputs the snippet unchanged. Generated tables that already use `widetable` span the page on their own.
- **Table width cap.** Any `tabular` wider than its line is scaled down to the line width, and the log records it as `[PC-TABLE-SCALED]`. Keep scaling small: a table that would shrink noticeably should be placed with `\PCwide` instead. Check with `grep PC-TABLE-SCALED C/build/C_master.log`.
- **Page-1 frontmatter.** `longtitle` is deliberately not used, so the text starts on page 1.
- **Benign class warning.** elsarticle 5p reports a 168pt overfull `\hbox` "while \output is active" on page 1, for any document, including a minimal test file. It can be ignored.

## Checks

- MiKTeX's `latexmk`, `pdflatex` and `bibtex` are on PATH. Build products go to `Paper/C/build/`, which is git-ignored. `C/latexmkrc` sets the output directory and adds `Paper/` to `BIBINPUTS`, because bibtex runs inside the output directory.
- **Target:** 0 errors, 0 undefined references, 0 undefined citations, for all four builds. Check with `grep -i "undefined" C/build/*.log`.
- **Generated assets** (`Paper/C/generated/`: `numbers.tex` macros and `tab_*.tex` tables) and figures (`Paper/C/figures/`) are written only by `research/analysis/scripts/make_paper_c_assets.py` and `make_paper_c_figures.py`, from committed frozen summaries. They are never edited by hand, and `research/tests/test_paper_c_assets.py` checks that they regenerate byte-identically.
- **Submission build (default).** Evidence tags (`\CONF`, `\VALID`, `\DEVONLY`, `\EXPLOR`) are hidden. In running text they print nothing; inside a table cell they print their class as a word ("Confirmatory" and so on). Any remaining `\TODO`/`\PLACE` marker stops the build with an error.
- **Internal review build.** Add `\def\PCInternalReview{}` as the first line of a master file to show the tags as `[CONF]`-style superscripts and to allow draft markers. Never submit such a build.
- **Retargeting a journal:** change the two marked lines in `C_master.tex` (and the class line of `C_supplementary.tex`), and add `C/config/<profile>.tex` following the Paper B pattern.
