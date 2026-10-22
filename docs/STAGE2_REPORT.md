# Stage 2 report: overlap development study (D-060)

**DEV ONLY; exploratory; descriptive.** Development split, fresh seed 20261023, no confirmatory test, no claim. Numbers:
- `research/analysis/tables/overlap_stage2_DEV.json` (sha256 28bfcd36ddfce299…)
- `research/analysis/tables/overlap_stage2_aer_DEV.json` (sha256 450a544dbf0bf42f…)
- Run `research/results/overlap_stage2_dev/20261022_full` (612 + 6 shards; fingerprint f0102309…). Pilot run `…/20261022T064458Z_pilot`.

No frozen code, configuration, run or manuscript changed.

## What ran
- **Pool.** 200 phases per stratum: the D-060 contingency, applied before the full run because the pilot projected 13.9 CPU-h at 300.
  - Strata S1/S2/S4: 600 phase clusters per cell.
- **Cells.** 15 ideal cells (m = 2–6, three n each, up to n = 40) and 36 noise cells (m = 3–5 at two n, six analytic settings). 30,600 trials in all.
- **Arms.** All from a shared 8-shot base:
  - BASE;
  - EXT (one O-ext batch per boundary);
  - SH1 / SH2 (shifted windows, t = 1, 2);
  - RHO (theory rule);
  - INF (informed allocation with overlap windows allowed).
- **Comparators.** Round-robin shots (RR) and informed shots (SI), matched at the first U ≥ U(arm) (upper bracket) and the last U ≤ U(arm) (lower bracket).
- **Decoder.** Trellis D = 16 primary; stitch_top2, awqpe_bl and faithful AWQPE secondary.
- **Compute.** 9.5 CPU-h for the run and the D = 20 check, plus 2.2 CPU-h pilot and 0.1 CPU-h Aer: **11.8 CPU-h**, about 1.8 over the 10 CPU-h guide, mostly the pilot.
  - 1 h 48 min wall on 5 workers; peak 1.2 GB per worker.

## Headline findings
1. **At equal cost, fixed overlap ties informed shots.**
   - For m ≥ 4 the lower bracket is at 96–99% of the overlap arm's U, so it is effectively equal cost.
   - There, Δ(EXT, SI) is −0.5 to +1.0 pts in all 15 ideal cells, every 95% CI including 0.
   - At the upper bracket (shots get 10–42% more U) the difference is −2.7 to +0.7 pts, with the CI excluding 0 in 1 of 15 cells.
2. **Overlap beats round-robin shots, and the gap grows with n:** lower bracket +2.3 / +5.5 / +8.2 pts at m = 2, n = 12 / 24 / 40; +4.3 at m = 6, n = 36. Round-robin is the weak comparator that earlier experiments used.
3. **Letting the informed allocator use overlap windows adds nothing.** INF − SI is −2.8 to +0.7 pts, although, when allowed, it puts 0.1–31 O-ext and 1.3–52 shifted shots per trial into overlap windows.
4. **The theory rule (RHO) is no better than fixed overlap:** −2.3 to +0.7 pts against SI.
5. **The decoder dominates.** On identical data the trellis beats:
   - awqpe_bl by +2.5 to +60 pts;
   - faithful AWQPE on shots by +11 to +51 pts.
   - The carry-aware stitch_top2 is within −0.2 to +2.7 pts of the trellis.
6. **Noise.**
   - Readout (1%, 3%) and per-query depolarising (λ_top = 0.05, 0.2) leave the picture unchanged.
   - Strong jitter (σ = 0.02) makes overlap worse even at equal cost (mean −1.2 pts lower bracket; −6.2 upper bracket at m = 5, n = 20), as Stage 0 §6 predicted.

## Ideal cells (trellis, pts; 95% CI)

| (m, n) | BASE | EXT | EXT − SI (upper) | EXT − SI (lower) | EXT − RR (lower) | INF − SI | U(SI)/U(EXT) up / lo |
|---|---|---|---|---|---|---|---|
| (2, 12) | 0.742 | 0.812 | −1.2 [−3.7, 1.3] | −0.2 [−1.8, 1.7] | +2.3 [0.2, 4.7] | −0.2 | 1.10 / 0.82 |
| (2, 24) | 0.667 | 0.815 | −1.0 [−3.5, 1.5] | +1.0 [−1.0, 3.0] | +5.5 [3.0, 8.2] | 0.0 | 1.10 / 0.82 |
| (2, 40) | 0.600 | 0.818 | −1.8 [−4.5, 0.8] | +0.8 [−1.0, 2.7] | +8.2 [5.5, 11.0] | +0.5 | 1.10 / 0.82 |
| (3, 12) | 0.782 | 0.833 | +0.5 [−2.2, 3.0] | +1.0 [0.0, 2.2] | +2.5 [1.3, 3.8] | −0.7 | 1.27 / 0.91 |
| (3, 24) | 0.752 | 0.842 | −1.2 [−3.7, 1.3] | +0.5 [−0.8, 1.8] | +2.7 [0.8, 4.5] | +0.7 | 1.27 / 0.91 |
| (3, 39) | 0.660 | 0.802 | −1.3 [−3.8, 1.2] | +0.2 [−0.8, 1.3] | +6.2 [4.2, 8.5] | −0.3 | 1.27 / 0.91 |
| (4, 12) | 0.798 | 0.833 | 0.0 [−2.5, 2.5] | 0.0 [−1.2, 1.2] | +1.7 [0.3, 3.2] | −0.2 | 1.35 / 0.96 |
| (4, 24) | 0.727 | 0.803 | −2.3 [−4.8, 0.2] | −0.2 [−1.0, 0.7] | +3.8 [2.0, 5.7] | 0.0 | 1.36 / 0.96 |
| (4, 40) | 0.743 | 0.832 | −0.2 [−2.8, 2.5] | −0.5 [−1.5, 0.5] | +2.8 [1.3, 4.5] | +0.2 | 1.36 / 0.96 |
| (5, 10) | 0.760 | 0.787 | −1.7 [−4.3, 1.0] | +0.3 [−0.7, 1.3] | +0.8 [−0.2, 2.0] | −1.0 | 1.36 / 0.98 |
| (5, 20) | 0.758 | 0.813 | 0.0 [−2.5, 2.3] | +0.5 [−0.7, 1.7] | +1.3 [0.0, 2.7] | −0.2 | 1.39 / 0.98 |
| (5, 40) | 0.673 | 0.768 | −2.7 [−5.2, −0.2] | −0.2 [−1.2, 0.8] | +4.0 [2.2, 6.0] | −0.8 | 1.38 / 0.98 |
| (6, 12) | 0.782 | 0.805 | −1.7 [−3.8, 0.5] | −0.2 [−1.2, 0.8] | +0.5 [−0.7, 1.8] | −2.8 | 1.36 / 0.99 |
| (6, 24) | 0.782 | 0.817 | −1.8 [−4.3, 0.7] | +0.5 [−0.7, 1.7] | +0.8 [−0.3, 2.0] | −1.8 | 1.38 / 0.99 |
| (6, 36) | 0.745 | 0.842 | +0.7 [−1.5, 2.8] | +0.7 [−0.3, 1.7] | +4.3 [2.7, 6.2] | 0.0 | 1.42 / 0.99 |

Notes on the table:
- One O-ext batch per boundary adds 29% (m = 2) down to 2% (m = 6) to the base U, so every effect here is small by design.
- The shifted t = 1 arm (Alok's geometry) tracks EXT closely: EXT − SH1 on the same base is −1.0 to +0.5 pts in every ideal cell.

## Stage 0 predictions (OVERLAP_THEORY §4.4, §6) against the data

| Prediction | Observed | Verdict |
|---|---|---|
| Overlap pays most for boundary-hard phases (S2 > S4 > S1 ≈ 0) | Stratum ordering of EXT − SI is mixed across cells (S2 from −4.0 to +2.0) | **Not supported** at this size |
| Gain concentrated where the hardest boundary has \|r − ½\| < e* ≈ 0.17 | No consistent sign change across the bins. 50–78% of trials fall in the [0, 0.05) bin, because with many boundaries the hardest is almost always near ½ | **Not supported**; the per-trial "hardest boundary" summary saturates |
| The §4 rule predicts where overlap is preferred | Trials predicted "overlap" gain −1.0 to −1.4 pts; trials predicted "shots" gain −1.8 to +3.0 | **Not supported** against an informed comparator |
| Adaptive overlap (RHO) beats fixed overlap | RHO ≈ EXT (both ≈ SI at equal cost) | **Not supported** |
| Shifted t = 1 ≈ O-ext | EXT − SH1 within −1.0 to +0.5 pts | **Supported** |
| Jitter removes the advantage | Overlap worst at σ = 0.02 (−1.2 pts lower bracket on average) | **Supported** |
| The decoder must use the overlap window's likelihood | Trellis ≫ awqpe_bl and faithful; stitch_top2 close to the trellis | **Supported** |

**Reading.** Stage 0's exponent comparison is for one competitor pair against the best single chunk window. An informed shot allocator effectively chooses that best window adaptively, so at equal cost there is little left for overlap to win. The theory's advantage shows up only against round-robin, which spends shots where they are not needed. This is the main scientific result of Stage 2 for the Paper C reframing; it is still development evidence.

## Aer check (n ≤ 12)
- **Readout and fixed-jitter laws hold on overlap windows.** 58 χ² tests on chunk, O-ext and shifted windows (m = 2–6): none rejected (Holm, α = 0.01; smallest raw p 0.029).
- **Gate-level depolarising (p_g = 0.002, by repetition).**
  - The per-query law gives the right scale: implied γ = 0.0006–0.0015, coefficient of variation 24% over 15 windows.
  - The global-depolarising *shape* degrades with q: best-fit TV 0.001 at q = 3 against 0.09 at q = 127. It depends on q, not on whether the window is an overlap window.
- **End to end at n = 8, readout 3%.** Aer-sampled versus kernel-sampled success, trellis decoded: EXT +1.7 [−3.7, 7.0] pts; SHOTS-RR −2.3 [−8.0, 3.3] pts. No evidence of a difference.

## Decoder precision
- D = 16 versus D = 20 on EXT and on SI at the EXT match, (m, n) ∈ {(3, 24), (4, 24)}, one shard per stratum: **100% agreement** (600 decodes).

## Sizing for Stage 3
- Cluster SDs are about 0.40–0.45 per stratum. A 95% half-width of 0.5 pts needs about 11,000–16,500 clusters per cell.
- An equivalence test at ±1.5 pts needs about 3,000 per cell.
- Recommendation and alternatives: `docs/STAGE3_PROTOCOL_DRAFT.md` (not frozen).

## Caveats
- Development data, one sample per cell, 600 clusters, and many estimands: individual CIs that exclude 0 are expected by chance.
- Upper and lower brackets differ because one 4-shot chunk batch at the top chunk is a large share of the budget. Both brackets are reported; neither is exact equal cost for m ≤ 3.
- **Informed allocation:**
  - it is greedy, with a one-shot look-ahead;
  - the declared round-robin fallback was used in 0–14% of trials (most at m = 2, n = 40), mean ≤ 0.3 batches.
- **awqpe_bl at non-4-bit boundaries** applies the awqpe_ext rule (as frozen), which explains its very low success at m = 2, 3.
- **Noise.** Noise-aware decoders and policies; analytic channels only in the grid.

## Decisions for you
1. **Stage 3's primary question.** I recommend an equivalence test (overlap versus informed shots at equal cost) plus overlap versus round-robin, at (2, 40), (4, 40) and (6, 36). The alternatives are a superiority test (expected null) or the decoder gain as the primary.
2. **Whether to bring this to Alok before freezing.** It changes the paper's framing: overlap helps only against naive allocation, and decoding is where the gains are.
3. **Compute for Stage 3:** about 9 CPU-h for the recommended design.
