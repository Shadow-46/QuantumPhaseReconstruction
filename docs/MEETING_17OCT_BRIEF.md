# Brief for the 17 Oct meeting with Alok Shukla (Paper C)

Everything below dated after the original freeze is **exploratory** analysis of frozen records, or development-split data. No confirmatory result has changed, and the manuscript has not been changed since the 12 Oct audit.

## 1. What is solid (confirmatory, unchanged)
- **Faithful AWQPE at ε = 0.9** has an exact infinite-shot failure floor (closed form). A safe threshold ε_safe removes it.
- **Allocation.** Allocating shots by expected information gain beats uniform allocation; Fisher-information allocation is harmful.
- **Credible stopping** holds its coverage out of sample.
- **C-B.** awqpe_bl beats awqpe_ext on identical overlap data.
- **E1** (n = 12, 16) and **ES1** (n = 12, 32): overlap + awqpe_bl beats extra shots decoded by **faithful** AWQPE at equal or greater quantum cost.

## 2. What the follow-up analyses found (exploratory)
1. **The decoder is the bottleneck.** On the frozen data, an approximate Bayes cell-MAP decoder (D1-R, D-055) beats both stitching decoders by wide margins. On the extra-shots data alone it also beats overlap + awqpe_bl: by 2.1–3.2 pp at n = 12 and 16, and by 2.45 pp on ES1 n = 12.
2. **A linear-time near-Bayes decoder exists** for this observation model (D-056).
   - **Structure.** With a half-cell phase shift, the windowed likelihood is an exact chain over the 4-bit digits. A D-bit state has an exact shift transition (Kitaev's consistency structure, now used soft and Bayesian). Exact marginal-MAP on the truncated model sums the residual before maximising the digits.
   - **Cost.** O(n · 2^D) time; about 10–40 ms per trial-path at n = 32 with D = 16, depending on load.
   - **Validation.**
     - Equals brute force exactly on small instances.
     - Matches exhaustive exact-model cell-MAP on every tested trial at D = 16.
     - Matches the D1-R reference on 100% of 2,868 frozen E1 trial-paths.
     - Stable from D = 16 to D = 20 at n = 32.
3. **At n = 32** (frozen ES1, 46,854 trials):
   - trellis on extra shots 0.800; trellis on overlap 0.817;
   - awqpe_bl on overlap 0.752; faithful AWQPE on extra shots 0.504 (ε = 0.9).
   - **ES1's practical niche — "the decoder for pipelines that cannot afford a posterior" — does not survive:** an affordable near-Bayes decoder exists and beats it by 4.8–6.5 pp.
4. **Overlap may matter more at large n under good decoding.** With the trellis decoder, overlap beats more expensive extra shots at n = 32: +1.66 pp on frozen ES1, and +3.1 pp in the development pilot. At n ≤ 16 it is neutral. This is not established; it needs a pre-registered test.

## 3. Prior art to discuss
- **Overlapping blocks are in Alok's own arXiv:2509.05010** (hard consistency stitching). Paper C currently cites it only in passing. See docs/NOTE_OVERLAP_PRIOR_ART_2509_05010.md for three treatment options.
- **The chain structure is Kitaev's.** The soft marginal-MAP trellis for windowed multi-bit counts was not found in our literature search; that is a candidate novelty, not an established one.

## 4. Decisions needed from Alok
1. **Direction of Paper C.**
   - (a) Keep the current scope, revise the ES1/E1 interpretation sentences, and mention the structured decoder as future work; or
   - (b) reframe around "decoding is the bottleneck", with the structured decoder as a contribution backed by a new confirmatory test (ES2) after the exams; or
   - (c) split: Paper C as now, with honest interpretation, plus a separate decoder paper (Paper D).
2. **How to treat arXiv:2509.05010:** positioning only; head-to-head on frozen data; or a joint framing.
3. **Headline.** If the structured decoder enters, E1 and ES1 become "gains over faithful decoding". The practical recommendation becomes structured Bayes decoding, with overlap as a resource whose value appears to grow with n.
4. **ES2 (if b or c).**
   - Pre-registered held-out test at n ∈ {16, 24, 32, 40}.
   - P1 = trellis(overlap) − trellis(shots); P2 = trellis(shots) − awqpe_bl.
   - About 6,000 clusters per cell (development-pilot sizing); a few CPU-hours.
   - After 23 Oct exams.
5. **Authorship and metadata** (pending since the freeze).

## 5. Where to look
- docs/TRELLIS_FEASIBILITY_REPORT.md — derivation, gates, results, provenance and recommendation.
- docs/DECISIONS.md D-052 to D-057; docs/NEXT_RESEARCH_PLAN.md.
- research/analysis/prototypes/ — prototype code (exploratory); research/tests/test_trellis_prototype.py.
