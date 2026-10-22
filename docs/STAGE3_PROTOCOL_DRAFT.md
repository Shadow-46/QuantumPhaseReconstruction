# Stage 3 protocol: DRAFT for decision (not frozen, not authorised, not run)

> **Update (2026-10-22).** The user chose the decoder gain on identical data as the Stage 3 primary, with overlap versus shots secondary. The current proposal is `docs/D-061_PRE_ENTRY_DRAFT.md`; the recommended design below is kept for the record.

Status: proposal following the Stage 2 development study (D-060, `docs/STAGE2_REPORT.md`). If adopted it becomes **D-061**, frozen by config and code hash before any held-out data exist, and run once on a fresh **test** pool. It supersedes the 13 Oct `docs/ES2_PROTOCOL_DRAFT.md`, which compared only against round-robin shots.

## What Stage 2 changes
- **The question you chose ("overlap vs best shots") is near zero on development data.**
  - At equal cost (lower bracket, 96–99% of the overlap arm's U for m ≥ 4), fixed O-ext overlap ties informed shot allocation in all 15 ideal cells: −0.5 to +1.0 pts, every 95% CI including 0.
  - At equal-or-greater cost (upper bracket, 10–42% more U for the shots arm) overlap minus informed shots ranges from −2.7 to +0.7 pts (CI excludes 0 in 1 of 15 cells).
  - Overlap beats round-robin shots, with the gain growing with n (lower bracket +2.3 → +8.2 pts at m = 2).
- **A superiority test of overlap over informed shots would very likely fail.** The informative confirmatory claims are:
  1. **Equivalence:** at equal quantum cost, overlap gives no advantage over informed shot allocation under a near-Bayes decoder. This turns Alok's "proven trade-off" request into a tested statement that the per-pair Chernoff advantage (Stage 0 §4) does not survive allocation.
  2. **The comparator matters:** overlap beats round-robin, and the gap grows with n.
  3. **The decoder dominates:** on identical data the trellis beats awqpe_bl / faithful AWQPE by 2.5–60 pts.

## Recommended design (for your and Alok's decision)
- **Pool.** Fresh master seed, **test** split, strata S1/S2/S4 (equal weight), 1 replicate per phase.
- **Cells.** [m]^B at (m, n) ∈ {(2, 40), (4, 40), (6, 36)}: the largest register for small, medium and large windows, where the round-robin gap is largest.
- **Arms and comparators.** As Stage 2, on common random numbers, code frozen by hash:
  - EXT;
  - SHOTS-INF (informed, D = 12, chunks only);
  - SHOTS-RR.
- **Decoder.** Trellis cell-MAP at D = 16, noise-free.
- **Primary family (Holm over 3 cells × 2 = 6 tests; p = (b+1)/(N+1), sign-flip on phase clusters, 20,000 flips):**
  - **E(m, n):** equivalence (TOST, margin ±1.5 pts, 90% CI) of P(EXT) − P(SHOTS-INF at the lower bracket).
  - **R(m, n):** one-sided superiority P(EXT) − P(SHOTS-RR at the upper bracket) > 0.
- **Secondary (descriptive, no test):**
  - the upper bracket for E;
  - trellis − awqpe_bl and trellis − faithful on identical data;
  - per-stratum estimates;
  - INF and RHO arms;
  - D = 20 agreement on a fixed subset.
- **Sizing (from Stage 2 cluster SDs, about 0.40–0.45 per stratum).**
  - The development estimate shows 95% half-width 0.5 pts needs about 15,000 clusters.
  - TOST at ±1.5 pts with the true difference within ±0.5 needs 90% half-width ≤ 1.0 pt: about **3,000 clusters per cell** (1,000 per stratum), 9,000 trials in all.
- **Compute.** About 9 CPU-h at the Stage 2 per-trial costs (dominated by m = 2, n = 40). This fits overnight on 5 workers.
- **Freeze procedure (as ES1).**
  1. Pre-entry with config, code hashes and estimand text.
  2. A fresh-seed development pipeline check (no sizing change).
  3. One run on the test pool.
  4. The analysis script refuses any other config hash.

## Alternatives (if you or Alok prefer)
- **Keep a superiority primary** for overlap versus informed shots (expected to be null; reported as such).
- **Make the decoder gain the primary** (large and cheap; fits the "decoding, not measurement design" thesis for AQT).
- **Add a noise cell** (jitter σ = 0.02 at m = 5, n = 20, where overlap was most harmful: −6.2 pts upper bracket).

## Risks and limitations
- The lower bracket gives shots slightly less U (82–99%); for m = 2, 3 it is 82–91%, so equivalence there is conservative for overlap.
- Informed allocation is greedy (one-shot look-ahead) with a declared round-robin fallback (used in up to 14% of trials in the largest cell).
- Decoding is near-Bayes (D = 16), not certified optimal at n ≥ 24; D = 20 agreement is reported.
- The kernel model is ideal; the Aer checks validate readout and jitter laws per window and show the global-depolarising shape degrading with q.
