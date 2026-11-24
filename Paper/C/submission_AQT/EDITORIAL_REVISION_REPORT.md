# Paper C: editorial revision report (D-068, 25 November 2026)

## What changed and what did not

This report answers the senior-editor brief.

- **No results changed.** No number, interval, p-value, sample size, hash or commit was altered, and no experiment was run.
- **Evidence classes.** All four are kept, and Track A stays a development-stage stop.
- **Metrics.** Tolerance success and exact-numerator success are never compared.

**Checks on the rebuilt PDFs** (main text, SI and two-column versions):

- Every decimal printed in the revised PDFs already appears in the previous ones. The only additions are ε = 0.9, section numbers in cross-references, and the existing depolarization macros (42.5–45.9 %).
- Every `numbers*.tex` macro file and every figure PDF is byte-identical.
- No existing table, figure, section or equation number changed. I checked this against HEAD's `.aux` label map. The only new labels are `sec:guide` and `tab:guide`.

**Builds.** All have 0 errors and 0 undefined references.

| Build | Before | After |
|---|---|---|
| AQT main text | 59 pp | 61 pp |
| AQT Supporting Information | 39 pp | 40 pp |
| Two-column main text | 25 pp | 26 pp |
| Two-column SI | 18 pp | 18 pp |

---

## 1. Revised abstract and introduction

### Abstract: unchanged (196 words)

The abstract is kept as it is, at your choice.

- It already gives the decoder result, the overlap equivalence, the floor and the scope in 196 words.
- It is also the text used in the submission metadata and the cover letter.

### Introduction (Section 1): what changed

- **New paragraph, "Three bottlenecks".** It names the three properties that the later sections address, and pairs each with its remedy.

  | Bottleneck | Remedy |
  |---|---|
  | Carries at chunk boundaries: faithful AWQPE at ε = 0.9 resolves a half-way boundary with the wrong carry even with infinitely many shots (Section 2.3) | the safe threshold |
  | Fisher information does not depend on the phase in the ideal model (Section 2.4), so it cannot tell which boundary is hard | information-guided allocation and overlap |
  | A stitching decoder commits at every boundary, so its chances of error add up with n | joint decoding |

- **"The answer in brief" is replaced by "How the tests fit together".** This is a map of the confirmatory tests by role:
  - **Decoder comparisons** on identical records: C-B, D-061, and families N, W, S, B and P of D-063 and D-064.
  - **Resource comparisons** at matched quantum cost: P5, P6, E1, ES1, and family E of D-064. The paragraph states which of these pair different decoders with the two arms.
  - **Design and protocol comparisons:** family H of D-063, and P8.
- **The disclosure is kept.** The early overlap gains were measured against shots decoded by faithful AWQPE or allocated round-robin. With near-Bayes decoding on every arm, overlap and informed shots are equivalent at matched cost.
- **Pointers and units.**
  - "Percentage points (pts)" is defined once.
  - The text points to the glossary (Table 1).
  - The Outline points to the new "When to use what" table.
- **Not changed.** The Contributions list, the Scope paragraph and every macro in them.

---

## 2. Section-by-section plan, as carried out

| Section | Change | Why |
|---|---|---|
| 1 Introduction | Bottlenecks paragraph; the map of tests by role replaces the chronology; "pts" defined; pointers to Tables 1 and 10 | Narrative flow and orientation |
| 3 Methods | Table 1 becomes a glossary; two sentences that described the old Table 1 are rewritten | Step 2; consistency |
| 4–9 Results | Captions only: metric and evidence class now in words | Step 2 |
| 9.2 Circuit validation | Depolarization residual stated in the SI's wording, from existing macros (42.5–45.9 % of the circuit's deviation is unexplained by a global white-noise fit) | Step 3 |
| 10 Discussion | New final subsection 10.4, "When to use what", with Table 10 | Step 2 |
| 11 Limitations | The metric line now names the decoder tests D-060 to D-064 as exact-numerator | Step 3 |
| Back matter | "Reproducibility and Provenance" condensed from two paragraphs to one; the detail stays in the SI's provenance section and frozen-runs table | Step 1 (move detail to the SI) |
| SI | One sentence updated for the new Table 1; SI table captions made explicit | Consistency |

**Already in place, so left unchanged:**

- **Superseded material is already in the SI:** the superseded quadrature analysis, the errata and the D1 grid analysis.
- **The trellis's exactness** is already stated as "exact for the truncated model, validated numerically, not certified" in Section 7, the Discussion and the Conclusion.
- **The companion-paper statement** (Papers A and B) is already in the back matter.

---

## 3. New summary tables

### Table 1: glossary (main text, Methods)

**Decoders**

| Name | Definition | Used in |
|---|---|---|
| Faithful AWQPE | Algorithms 1+2 of Shukla & Vedula (arXiv v3); ε = 0.9 or ε_safe | all tests |
| D2 | grid MAP likelihood decoder over all blocks | P5–P9 |
| awqpe_ext | AWQPE plus overlap blocks (whole-lower-part rule) | P6, C-B |
| awqpe_bl | boundary-local certified use of one overlap block | C-B to D-064 |
| Carry-aware stitch | top-two readings checked on shared bits, ties broken by likelihood | D-063 |
| SV stitching | our reimplementation of the stitching of Ref. [6] | D-063 |
| SMC posterior | Liu–West particle filter with exact kernel likelihoods | D-064 |
| Trellis | exact cell-MAP of the truncated model (D = 16); linear in n | D-060 to D-064 |

**Overlap blocks and arms**

| Name | Definition | Used in |
|---|---|---|
| O-ext / O-bridge | chunk j plus one bit downward / width m_j at offset K_j − 1 | P6 onward |
| F-ext / G-ext | frozen global-EIG overlap trajectory, ungated / gated | P6, C-B, E1 |
| Shots-only | frozen P5 information-gain allocation, no overlap | P6, E1 |
| EXT | one O-ext batch at every boundary (fixed overlap) | D-060 to D-064 |
| SI | next chunk batch by expected digit information per U-query | D-060, D-064 |
| RR | round-robin chunk batches | ES1 to D-064 |
| INF | informed allocator that may also choose overlap windows | D-060 |
| SV / EXTx | shifted tiling of Ref. [6] / EXT at U ≤ U(SV) | D-063 |
| Brackets | last / first comparator point with U ≤ / U ≥ the overlap arm's | cost matching |

**Metrics** (never compared with each other)

| Name | Definition | Used in |
|---|---|---|
| Tolerance | \|φ̂ − φ\| ≤ τ; stopping coverage uses the same criterion | P5–P9 |
| Exact-numerator | the rounded estimate equals the best n-bit numerator N* | C-B, E1, ES1, D-060 to D-064 |

**Evidence classes**

| Name | Definition | Used in |
|---|---|---|
| Confirmatory | held-out test frozen before a single run (P5–P9, C-B, E1, ES1, D-061, D-063, D-064) | carries claims |
| Validation | model or implementation check (P1–P3, P10, V0–V7, trellis toolkit) | supports claims |
| Development | development run or dev-stage stop (Track A, D-060) | no claim |
| Exploratory | exploratory or descriptive (secondary quantities) | no claim |

### Table 10: when to use what (main text, Discussion, Section 10.4)

| Situation | Choice supported | Evidence (class; metric) | Tested scope |
|---|---|---|---|
| Decoding a fixed measurement record | the trellis cell-MAP decoder (D = 16), not a stitching decoder | D-061, Section 7.4 (confirmatory; exact) | [4]^B, ideal model, n = 12–40 |
| Running faithful AWQPE | threshold ε_safe, not ε = 0.9 | Section 2.3 (validation; infinite-shot floor) | infinite-shot limit, swept partitions |
| Many shots per window, overlap at every boundary | awqpe_bl comes close to the trellis: the gain falls below the one-point margin from 16 shots per window | D-064 family S, Section 7.6 (confirmatory; exact) | [4]^B, n = 24 only |
| Wide windows, one overlap batch per boundary | carry-aware stitching comes close to the trellis with 6-bit windows, but not with 2-bit windows | D-063 family W, Section 7.5 (confirmatory; exact) | [2]^20 (n = 40), [6]^6 (n = 36) |
| Readout, jitter or depolarizing noise | the noise-aware trellis | D-063 family N, D-064 family P (confirmatory; exact) | the stated settings, n = 12 and 24 |
| Distributing a fixed shot budget | expected-information allocation, not Fisher information | P5, Section 4 (confirmatory; tolerance) | P5 partitions and budgets |
| Overlap or informed shots, near-Bayes decoding | either: equivalent within ±1 point at matched cost | D-064 family E, Section 7.6 (confirmatory; exact) | [4]^B, ideal model, 8 base shots, n = 12–40 |
| Overlap or extra shots, stitching decoders only | overlap read by awqpe_bl rather than extra shots read by faithful AWQPE | E1 and ES1, Section 6 (confirmatory; exact) | 4-bit windows, n ≤ 32 |
| Overlap or round-robin shots | overlap was ahead (descriptive only; no claim) | D-061 and D-064 secondary quantities (exploratory; exact) | as in D-061 and D-064 |
| Where to place overlap | global information-gain placement; no evidence for a boundary-local criterion | Track A, Section 6.2 (development-stage stop) | BLAO development runs |
| Reaching a target precision with calibrated confidence | posterior-credible stopping, with a likelihood that models the noise | P8 and P9, Sections 8.1 and 9.1 (confirmatory; coverage and shots) | P8 and P9 cells |

Decode times (the runtime figure) are descriptive, and the table deliberately does not use them as guidance.

---

## 4. Caption and typo fix list

### Evidence tags did not print in captions

The evidence-class tags (`\CONF{}` and the others) print nothing outside tables in the submission builds. A caption that carried its class only as a tag therefore showed no class to the reader. Every data caption now names its class and metric in words.

A source-level audit that treats the tags as invisible now finds a class word and a metric word in every caption except three:

- the glossary, which holds definitions only and no data;
- the algorithm float;
- the frozen-runs provenance table, which has no metric.

### Captions changed

Items are named by their content and LaTeX label, because printed numbers differ between the builds. Each metric label was checked against the scoring code.

| Item (label) | Added |
|---|---|
| Model figure (`fig:F1`) | "analytic schematic; no data, so no metric or evidence class" |
| Failure-floor figure (`fig:F2`) | "deterministic validation"; failure rate = one minus exact-numerator success. Verified in `run_verify_epsilon.py`: failure = `~exact_success`. |
| Overlap-vs-shots figure, right panel (`fig:F4`) | "descriptive; counts, not a success rate" |
| V7 figure and table (`fig:F5`, `tab:SV7`) | "deterministic validation". Outcome = the corrected chunk j against the chunk of the best n-bit answer (`blao_validation_v7.json`). |
| Stopping figure and table (`fig:F7`, `tab:T5`) | coverage = share of trials whose estimate lies within the cell's τ (tolerance criterion); mean shots |
| Noise and circuit figure (`fig:F8`) | "(held-out)" on the left and center panels, "(validation)" on the right; left metric named as tolerance success |
| Noise and circuit table (`tab:T6`) | "held-out test" for the noise block. Lower block: "validation … total-variation distance and goodness-of-fit; no success metric". |
| ES1 table (`tab:T7`) | confirmatory tag |
| Runtime figure (`fig:F10`) | "descriptive; wall-clock time, no success metric" |
| Unified controller (`tab:SP7`) | metric: mean shots at the cell's τ |
| P10 provenance (`tab:SP10`) | "a validation … no success metric" |
| D4 diagnostic (`tab:SD4`) | "resource quantities; no success metric" |
| `tab:SD1R`, `tab:SES1`, `tab:SStageThree` | "Metric: exact-numerator success" |
| Development study (`tab:SStageTwo`) | exact-numerator. Verified: scored as `ok_* == sim.best()`, and `best_nbit_integer` gives N* (`research/overlap/arms.py`, `sim.py`). |
| Uniform-phase table (`tab:SUniform`) | "each row uses the metric of its own test (column 2); tolerance rows are not comparable with exact-numerator rows" |

### Items in the brief: checked

| Brief item | Finding |
|---|---|
| "l = 16" in §S1.9 | **Not found.** The text prints "n = 12 … n = 16". |
| Missing counts in Table 6, §S1.9 and §S1.11 | **Not found.** The counts are typeset from generated macros (`\CBTrials`, `\EsTrials` and others) and print correctly. |
| Units | "pts" is defined once in Section 1; ms and s are already used consistently in Section 7.6. |
| Cross-references | All resolve (0 undefined references in six builds). The SI's hand-typed "Table 1 of the main text" still points to Table 1, and its sentence was updated. |
| British spellings, "Fig."/"Eq.", personal pronouns ("his"/"ours") | None in the added text. |

---

## 5. Anticipated reviewer objections and responses

1. **"No hardware."** The Scope and the Limitations say so.
   - The kernel model is validated against Aer circuit simulation (Section 9.2), and end-to-end decoding agrees within sampling error.
   - Depolarization is only approximately global: a global white-noise fit leaves 42.5–45.9 % of the circuit's deviation unexplained. The depolarization conclusions are therefore qualitative.
   - The decoders take counts, so hardware counts can be decoded unchanged. A hardware check would be declared in advance, like every test here.
2. **"The trellis is exact only for a truncated model."** It is stated that way throughout.
   - It matches brute-force enumeration of the truncated model in every Stage 1 test case.
   - At D = 16, its cell decision agrees with 128-node Gauss–Legendre cell-MAP on the exact model.
   - It is "validated numerically, not certified".
3. **"A particle filter nearly matches the trellis, so what is new?"**
   - The claim is that near-Bayes decoding is the lever (D-064 family B).
   - The contribution is the exact chain factorization, which makes the cell-MAP of the truncated model computable deterministically, in time linear in n and at lower measured cost.
   - The SMC particle count was fixed on a pilot by a declared rule, and the text says that a differently configured filter could do differently.
4. **"The baseline is weak: faithful AWQPE at ε = 0.9 has a floor."**
   - Every comparison with faithful AWQPE is also run at ε_safe.
   - The trellis is also compared with awqpe_bl, carry-aware stitching and SV stitching.
   - The floor itself is characterized in closed form and removed by ε_safe.
5. **"Your reimplementation of the SV decoder is unfair."**
   - The reading most favorable to it was fixed before any data. That reading recovers the answer exactly in the infinite-shot limit and reproduces both worked examples.
   - The literal reading is reported only descriptively.
   - The naming is neutral ("our reimplementation", "SV stitching").
6. **"An equivalence result is a null result."**
   - It is a pre-declared two-one-sided test with a ±1-point margin and 90 % intervals.
   - Its scope is stated: 4-bit windows, the ideal model, 8 base shots, n = 12–40.
   - The development study and the held-out secondary quantities show the same pattern, and the paper does not extend the result beyond that scope.
7. **"8 shots per window is a contrived regime."** D-064 family S sweeps 4–64 shots per window at n = 24.
   - The gain over faithful AWQPE passes at every budget.
   - The gain over awqpe_bl falls below the margin from 16 shots per window. This is reported as a finding and is a row of Table 10.
8. **"The results mix two metrics."** They are never compared. The glossary defines both, each caption names its own, and the Limitations section states that they are not comparable.
9. **"The strata over-weight hard phases."** The uniform-phase stratum is reported descriptively (SI uniform-phase table). There, effects are smaller for the boundary-local comparisons and similar for allocation, as the Limitations section states.
10. **"Forking paths and multiple testing."**
    - Each confirmatory test was frozen in a decision record, with configuration and code hashes, before a single run on a fresh pool.
    - Holm correction is applied within each family, and Monte Carlo p-values are reported as (b+1)/(N+1).
    - Development-stage stops and one non-replication (Section 9.2) are reported as such.
11. **"Overlap with the companion papers."** No data, experiments or results are shared. The only reused component is the C_w statistic, imported unchanged as one comparator signal (see "Relation to Companion Manuscripts").
12. **"The runtime claims depend on the machine."** Decode times are labeled descriptive (measured on one laptop core) and are not used as guidance.

---

## Files changed

- **Text:**
  - `Paper/C/sections/01_introduction.tex`, `03_methods_protocol.tex`, `08_noise_circuit_validation.tex`, `09_discussion.tex`, `10_limitations.tex`
  - `Paper/C/backmatter.tex`
  - `Paper/C/supp_body.tex`
- **Generators (strings only):**
  - `make_paper_c_assets.py`
  - `make_paper_c_figures.py`
  - `make_paper_c_assets_ext.py`
  - `make_paper_c_assets_s3.py`
  - `make_paper_c_assets_d064.py`
- **Regenerated:**
  - the `tab_*.tex` files and figure snippets (captions and table strings only);
  - the provenance JSON files (generator hashes).
- **Records:** `docs/DECISIONS.md` (D-068 appended).
