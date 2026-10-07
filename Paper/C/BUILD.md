# Building Paper C

Paper C is downstream of the experiment freeze (D-046, tag `experiments-frozen-2026-10-07`). Building never touches experiment code, configs or results.

```
cd Paper
latexmk -r C/latexmkrc C_master.tex
latexmk -r C/latexmkrc C_supplementary.tex
```

- MiKTeX's `latexmk`, `pdflatex` and `bibtex` are on PATH. Build products go to `Paper/C/build/`, which is git-ignored. `C/latexmkrc` sets the output directory and adds `Paper/` to `BIBINPUTS`, because bibtex runs inside the output directory.
- **Target:** 0 errors, 0 undefined references, 0 undefined citations. Check with `grep -i "undefined" C/build/C_master.log`.
- **Generated assets** (`Paper/C/generated/`: `numbers.tex` macros and `tab_*.tex` tables) and figures (`Paper/C/figures/`) are written only by `research/analysis/scripts/make_paper_c_assets.py` and `make_paper_c_figures.py`, from committed frozen summaries. They are never edited by hand. The master loads `numbers.tex` with `\InputIfFileExists`, so the skeleton builds before the assets exist.
- **Evidence tags** (`\CONF`, `\VALID`, `\DEVONLY`, `\EXPLOR`) show in drafts. Set `\EvidenceTagsfalse` in `C/preamble.tex` to hide them for submission.
- **Skeleton-only `\nocite{*}`.** The supplementary skeleton includes it so the whole bibliography is exercised; remove it once real citations exist.
- **Retargeting a journal:** change the two marked lines in `C_master.tex` and add `C/config/<profile>.tex`, following the Paper B pattern.
