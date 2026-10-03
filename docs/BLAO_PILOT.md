# BLAO minimal stochastic pilot: record (design r3.1 §7)

**Status.** PILOT / INSTRUMENTATION ONLY.
- **Every paired statistic below is a non-inferential pilot diagnostic; not a confirmatory gate.**
- C-A and C-B are reserved for the later held-out BLAO test pool.
- No selection, tuning or claim is made from these numbers. The only permitted uses are the §7 gate-to-dev and pool sizing (§4.4).

## Provenance

| Item | Value |
|---|---|
| Run | `research/results/blao_pilot/20261003T142606Z` (2/2 shards, 0 failed, 100 s wall time) |
| Code base | commit `3372b19` (V0-V7 checkpoint); pilot code uncommitted at run time (manifest `dirty: true`). File SHA-256 prefixes are in the manifest: `run_blao_pilot.py` 50bca72e8ab96cf1, `overlap/blao_signals.py` 5b3490d3d1243e2b, `decode/awqpe_bl.py` 82fdbdcec7e5a16f, frozen `run_adaptive_overlap.py` f0ce2cd39f483833, `configs/blao_pilot.yaml` 2001f11455eb521c, `docs/BLAO_DESIGN.md` 794ed5ddc205e6ab |
| Config | `research/configs/blao_pilot.yaml`, config_hash `27d8af860ae26a1d` |
| Environment | Python 3.14.4, numpy 2.4.6, scipy 1.17.1, pandas 3.0.3, qiskit 2.4.1, qiskit-aer 0.17.2 |
| Fresh pool | master seed 20261010 (reserved for BLAO), split dev, strata S1_final_half / S2_boundary / S4_uniform, 4 phases per stratum. Guard against 8,549 phases regenerated from every prior config (P2-P10): minimum distance 1.6·10⁻⁶ > 2⁻⁴⁰, PASS. No exact numerator ties. |
| Shard seeds | [4,4,4]: 3115897478702761598; [4,4,4,4]: 3516511242010289352 (P6 seed formula with experiment_id `blao_pilot`) |
| Trajectories | 12 arms × 72 trials = 864 trajectories. Each partition has 12 phase clusters × 3 replicates (24 clusters in total). |
| Settings | S0 = dS = 4, r = 2 (3 steps at n = 12, 4 at n = 16), A = 2. Stream length L = S0 + 6(steps + A)·dS. τ1 = 0.5, τ2 = 0.25 (fixed a priori). |
| Boundaries | n = 12: j = 0, 1 (K_j = 4, 8). n = 16: j = 0, 1, 2 (K_j = 4, 8, 12). Width 4 only. |
| Success | Exact numerator: N̂ = ⌊2^n φ̂ + ½⌋ mod 2^n = N* = ⌊2^n φ + ½⌋ mod 2^n. D2 φ̂ is the grid MAP, refine 3 (n = 12) or 2 (n = 16). |

## Dry-run audit (passed before the run; `research/tests/test_blao_pilot.py`, 11 tests, plus the leakage test)

Frozen P6 code is unchanged since 3372b19 and called directly. The audit covered:
- the bit-identity of the F-ext, F-bridge, G-ext and REF replicas;
- exact equal-U accounting;
- a separate placement stream;
- that BL arms cannot alter the frozen references;
- per-boundary U accounting;
- phase-cluster pairing;
- the fresh-pool configuration and guard;
- observational instrumentation;
- the exact-numerator definition.

During the run, every shard re-asserted:
- bit-identity of the four frozen references against the frozen `run_arm`;
- awqpe_bl mode "ext" equal to the frozen awqpe_ext (V0).

## Arms: mean U-queries and shots per trial

| | n = 12 U | n = 16 U | shots (n = 12 / 16) | mean overlap batches (12 / 16) | overlap share of U (12 / 16) |
|---|---|---|---|---|---|
| REF | 44,660 | 660,905 | 24 / 32 | 0 / 0 | 0 / 0 |
| F-ext | 48,624 | 776,121 | 24 / 32 | 0.92 / 1.61 | 2.2% / 1.7% |
| BL3-ext | 48,624 | 776,121 | 24 / 32 | 0.92 / 1.61 | 2.2% / 1.7% |
| T-ext | 48,624 | 776,121 | 24 / 32 | 0.92 / 1.61 | 2.2% / 1.7% |
| F-bridge | 48,407 | 777,388 | 24 / 32 | 0.94 / 1.81 | 8.8% / 9.1% |
| BL3-bridge | 47,993 | 767,388 | 24 / 32 | 0.97 / 1.81 | 8.9% / 8.8% |
| T-bridge | 48,207 | 760,563 | 24 / 32 | 0.94 / 1.81 | 8.4% / 8.8% |
| BL2-ext / BL2-bridge | 27,933 / 34,825 | 552,156 / 596,945 | 24 / 32 | 2.0 / 2.0 (budget always exhausted) | 8.7%, 26.9% / 3.7%, 13.2% |
| BL1-ext / BL1-bridge | 40,213 / 42,310 | 557,038 / 598,107 | 24 / 32 | 0.83 / 1.19 | 2.2%, 8.0% / 2.6%, 9.3% |
| G-ext | 45,577 | 681,931 | 24 / 32 | 0.14 / 0.17 | 0.6% / 0.4% |

Per-boundary overlap U (means per trial) is in `research/analysis/tables/blao_pilot_arms.csv`.

## Track A (D2, exact numerator; primary conservative equal-U bracket; non-inferential pilot diagnostics; not a confirmatory gate)

| Comparison | Family | Valid matches | Discordant trials | Δ (pts) | 95% CI | p (one-sided) | Holm p |
|---|---|---|---|---|---|---|---|
| BL3-ext vs F-ext | primary | 72/72 | 0 | 0.00 | [0.00, 0.00] | 1.00 | 1.00 |
| BL3-bridge vs F-bridge | primary | 72/72 | 0 | 0.00 | [0.00, 0.00] | 1.00 | 1.00 |
| T-ext vs F-ext | diagnostic | 72/72 | 0 | 0.00 | [0.00, 0.00] | 1.00 | - |
| T-bridge vs F-bridge | diagnostic | 72/72 | 0 | 0.00 | [0.00, 0.00] | 1.00 | - |
| BL2-ext vs F-ext | exploratory | 72/72 | 4 | +2.78 | [−2.78, +8.33] | 0.31 | - |
| BL2-bridge vs F-bridge | exploratory | 72/72 | 5 | −1.39 | [−5.56, +2.78] | 0.88 | - |
| BL1-ext vs F-ext | exploratory | 72/72 | 4 | 0.00 | [−5.56, +5.56] | 0.69 | - |
| BL1-bridge vs F-bridge | exploratory | 72/72 | 4 | 0.00 | [−4.17, +4.17] | 0.75 | - |

**D3 (novelty check; the null rule applies on dev, so these are pilot instrumentation).**

| Arm | n = 12: first decisions | A1 (95% CI) | later decisions, agreement | n = 16: first decisions | A1 (95% CI) | later decisions, agreement |
|---|---|---|---|---|---|---|
| BL3-ext | 23 | **1.00** [1.00, 1.00] | 10, 1.00 | 35 | **1.00** [1.00, 1.00] | 23, 1.00 |
| BL3-bridge | 26 | 0.96 [0.70, 1.00] | 9, 1.00 | 36 | 0.92 [0.83, 1.00] | 29, 0.93 |

**Consistency.** 115 BL-3 trials had every placement agree with the frozen choice, and all 115 have D_t = 0 exactly. This is consistent with §4.3 and confirms the separate placement stream.

## Track B (decoder comparison on identical F-ext trajectories; non-inferential pilot diagnostics; not a confirmatory gate)

| Trajectory | ε | Family | Rescue R | Harm H | P(ext exact) → P(bl exact) | Δ = R − H (pts) | 95% CI | p (one-sided) | Holm p |
|---|---|---|---|---|---|---|---|---|---|
| F-ext | 0.9 | B1 | 14 | 2 | 0.583 → 0.750 | +16.67 | [+2.78, +30.56] | 0.022 | 0.045 |
| F-ext | ε_safe (0.75) | B1 | 14 | 2 | 0.583 → 0.750 | +16.67 | [+2.78, +30.56] | 0.022 | 0.045 |
| BL3-ext | both | exploratory | 14 | 2 | 0.583 → 0.750 | +16.67 | (identical trajectory to F-ext) | | |
| BL2-ext | both | exploratory | 7 | 0 | 0.556 → 0.653 | +9.72 | [+2.78, +19.44] | 0.032 | - |
| BL1-ext | both | exploratory | 4 | 0 | 0.597 → 0.653 | +5.56 | [+1.39, +11.11] | 0.061 | - |
| G-ext | 0.9 / ε_safe | consistency | 0 | 0 | identical | 0 | | | |

- The results coincide for ε = 0.9 and ε_safe = 0.75 because at S ≤ 8 shots per block no attainable count ratio lies in (0.75, 0.9] (as in V7).
- **G-ext consistency.** awqpe_bl equals awqpe_ext on the gated trajectories (the V2 finite-shot discrepancy set did not occur).
- **V7 harm bands, naturally represented** (no tuning). Over the 180 (trial, boundary) pairs, 8.3% have r_j ∈ [0.19, 0.28] (uniform expectation 9%) and 26.7% have r_j ≥ 0.66 (expectation 34%).
  - All 14 rescues and both harms occurred at boundaries outside the two bands.
  - With these counts that is uninformative about the bands; it is reported, not interpreted.

## Diagnostics

- **§7 score non-degeneracy gate.** BL-1 PASS (440 decision steps; ranking differs in 51%). BL-2 PASS (288; 58%). BL-3 PASS (191; 61%). Some boundary has an IQR > 10⁻⁶ for every signal.
- **Firing rates at the provisional thresholds** (reported; not a gate). BL-1 33%, BL-2 100%, BL-3 100% (BL-3 fires at an overlap decision by construction).
- **D5 (BL-2's P_up).** Median 0.485, IQR [0.485, 0.523]; 64% within 0.1 of ½. This confirms the design's caveat that the upper window's sub-bin information is weak at S0 = 4.
- **BL-2 diagnostic record (2026-10-03).** BL-2 fired at 100% of eligible decisions, with median P_up ≈ 0.485 and 64% of values within 0.1 of 0.5. Interpretation: **the τ2=0.25 trigger is effectively non-selective at S0=4 in this pilot.** τ2 and BL-2 are not tuned or altered. BL-2 remains exploratory.
- **D1 (redundancy with exact chunk values;** depth-3 Gini tree, balanced weights, 5-fold CV grouped by phase cluster). Balanced accuracy is 0.44-0.59 for every signal and partition. None is flagged as reconstructible (threshold 0.95).
- **Replayed-timing T.** 0 schedule deviations.

## Pool sizing (the only permitted use of pilot variance; §4.4 rule: 90% CI half-width ≤ δ/2)

- **Track A, BL-3 vs F.** The cluster SD of D_t is 0 for both mechanisms, because no discordant trials occurred, so the pool cannot be sized from the pilot. The exploratory arms would need 16,700-33,500 clusters.
- **Track B, B1.** Corrected and expanded below (2026-10-03). The previous line read "Cluster SD 0.27 implies about 12,550 clusters".

### Track-B sizing derivation (2026-10-03; pilot-derived sizing input)

**Locked 2026-10-03 (D-037; BLAO_DESIGN §10).** The equal-cell-weight figure is adopted: **6,515 clusters per cell, 13,030 in total, 3 replicates each**, with δ_B = 1 pp. The pooled figure of 12,550 is not used. The text below records the derivation.

**Erratum.** The pooled SD of the 24 B1 cluster means is **0.3405**, not 0.27. The figure of about 12,550 clusters was already computed from 0.3405 by `summarize_blao_pilot.py`; only the SD quoted in the text was wrong.

**Inputs** (F-ext, ε = 0.9; identical for ε_safe). For each trial, d = 1[rescue] − 1[harm]:
- 72 trials, with R = 14 and H = 2. The trial-level variance of d is 0.1972.
- Each cluster mean averages one phase's 3 replicates.
- The SD of the cluster means within each cell:
  - s₁₂ = 0.2643 for n = 12 (12 clusters);
  - s₁₆ = 0.4134 for n = 16 (12 clusters).
- The SD pooled across both cells is 0.3405.

**Rule** (r3.1 §4.4 applied to B1). The 90% CI half-width of Δ_B1 must be ≤ δ_B/2 = 0.005, with z = 1.645 and δ_B = 1 pp **retained**. The observed +16.7 pp effect is **not** used.

1. **As implemented** (pooled SD, treating the clusters as one sample): half-width = z·s/√n ≤ δ/2, so n = ⌈(2·z·s/δ)²⌉ = ⌈(2·1.645·0.3405/0.01)²⌉ = ⌈12,549.7⌉ = **12,550 clusters in total**.
2. **Consistent with the analysis estimator.** The analysis estimator gives the two cells equal weight: Δ = ½(Δ₁₂ + Δ₁₆). With n clusters per cell, Var = (s₁₂² + s₁₆²)/(4n). Then n = z²(s₁₂² + s₁₆²)/(4(δ/2)²) = 1.645²·(0.06986 + 0.17088)/(4·0.005²) = 6,514.5, which rounds up to **6,515 clusters per cell, or 13,030 in total**.
   - With the exact z = 1.64485, this is 6,514 per cell.
   - Calculation 2 matches the estimator that will actually be reported, so it is the one that applies. Calculation 1 sits about 4% below it because it uses the pooled SD.
3. Both assume 3 replicates per phase cluster, as in the pilot. They are pilot-variance estimates from only 12 clusters per cell, so their own uncertainty is large. For example, a χ² 90% interval on s₁₆ alone spans roughly ×0.75 to ×1.55 (11 df), which is about ×0.56 to ×2.4 on n.

**Cost** (single core, measured on the pilot phases; B1 needs only the F-ext trajectory plus the awqpe_bl/awqpe_ext decodes):

| Item | n = 12 | n = 16 |
|---|---|---|
| Trials per cell (6,515 × 3) | 19,545 | 19,545 |
| Seconds per trial, with full per-shard frozen-P6 verification | 0.038 | 2.36 |
| CPU time, with full verification | about 12 min | **about 12.8 CPU-h** |
| Seconds per trial, replica-only (bit-identity spot-checked per shard) | 0.038 | 0.40 |
| CPU time, replica-only | about 12 min | about 2.2 CPU-h |
| Wall time on 8 workers (full / replica-only) | under 2 min | about 1.6 h / about 0.3 h |

- Storage: the pilot used about 1.5 KB per trial across all 12 arms. That is **about 60 MB** for a full 12-arm matrix at 39,090 trials, and a few MB for B1-only output (shards are git-ignored).
- Peak memory was not instrumented. The pilot ran within normal per-worker limits.
- **Conclusion:** the pool is computationally practical. Whether to adopt it is a protocol decision that remains open; see the options below.

**Options for Track-B dev, presented without choosing:**
- (a) Retain δ_B = 1 pp and accept a pool of about 6,515 clusters per cell (13,030 in total, 3 replicates each).
- (b) Formally amend δ_B **before** any dev run, on stated grounds that are not result-driven, then re-derive the pool.
- (c) Revise the precision framework, for example a fixed-n design, sequential or group-sequential monitoring, or a different precision target. This would have to be predeclared before dev.

### Track-A minimal D3 dev confirmation (preparation only; not run)

The r3.1 D3 null rule (A1 ≥ 0.95 **and** lower 95% CI ≥ 0.90 → BL-3 is declared not novel) is evaluated **on dev**, per mechanism. The pilot is instrumentation only, so the formal D3 decision is still outstanding:
- **ext.** In the pilot, A1 = 1.00 [1.00, 1.00] at both n.
- **bridge.** In the pilot, A1 = 0.96 [0.70, 1.00] at n = 12 and 0.92 [0.83, 1.00] at n = 16. This is not decisive either way.

**Proposed minimum,** with no full Track-A dev comparison unless the null rule fails:
- Compute only D3's A1 at the first overlap decision on the dev pool (seed 20261011).
- For ext, this needs the BL-3 scoring on F-ext trajectories, which Track B generates anyway.
- For bridge, it additionally needs F-bridge trajectories.
- No confirmatory claim is made from D3.

**Locked 2026-10-03 (D-037; BLAO_DESIGN §10):**
- D3 reuses the Track-B dev pool.
- ext: D3 only.
- bridge: D3 first; the full Track-A comparison remains possible if D3 fails.

### D3 sample-size derivation (2026-10-03): NOT uniquely determined by r3.1; N not frozen

> **Resolved by D-038 (2026-10-03, user decision; BLAO_DESIGN §10).**
> - D3 uses the **entire** Track-B dev pool, 6,515 clusters × 3 replicates per cell, evaluated per mechanism × cell with no pooling. A mechanism is null only if both cells pass.
> - There is no separate minimum-N or power calculation; the sample is frozen by the pool.
> - The CI is a phase-cluster bootstrap with all replicates kept, **percentile two-sided 95%**. This is an implementation specification of a detail r3.1 left unspecified, not a claim about what r3.1 mandated.
> - The analysis below is kept as the record of why a decision was needed. Its candidate minima play no role.
> - **D-039:** A1 is frozen as the per-decision ratio. On every bootstrap replicate, total agreeing first decisions ÷ total first decisions over the resampled whole clusters; it is not an equal-weight mean of cluster-level A1.
>   - The pilot table above paired the per-decision point estimate with a cluster-mean bootstrap CI. Those pilot CIs are therefore not the dev construction; they stay as non-inferential pilot diagnostics.
> - **D-039:** the D3 fallback is symmetric. Either mechanism opens its full Track-A comparison on the same dev pool if either of its cells fails.

**The r3.1 criterion** (§8): A1 ≥ 0.95 **and** the "lower 95% CI bound ≥ 0.90", with A1 carrying "a phase-cluster bootstrap CI". r3.1 does not specify:
1. **The CI type:** percentile, BCa, or a parametric approximation. It also does not say whether "lower 95% CI bound" means the lower end of a two-sided 95% interval or a one-sided 95% lower bound.
2. **The unit of independence.**
   - A phase-cluster bootstrap treats **clusters** (3 replicates of one phase) as the independent units, so first decisions are *not* independent Bernoulli observations.
   - A minimum N in decisions therefore depends on an unknown intra-cluster correlation. A percentile bootstrap has no closed-form minimum.
   - The pilot implementation mixes a decision-weighted point estimate with a cluster-mean bootstrap CI.
3. **Aggregation.** The rule is "per mechanism", but the pilot reports per cell (n = 12, n = 16). It is unspecified whether A1 pools both cells (and with what weights) or whether both cells must pass separately.
4. **What "minimum N" means.**
   - *Feasibility:* the smallest N at which an observed A1 at the boundary 0.95 can give a lower bound ≥ 0.90.
   - *Power:* N such that P(declare null | true A1 = a) ≥ 1 − β.
   - r3.1 declares no power and no design alternative. At a true A1 of exactly 0.95, the probability of declaring the null is about 50% at any N.
5. **Use of the pool.** With the Track-B pool, the number of first decisions is about 0.6-1.0 × 19,545 trials per cell per mechanism (pilot first-decision rates 23/36-36/36). That far exceeds any of the minima below. r3.1 does not say whether D3 uses every first decision in the pool or a frozen subsample of size N.

**Illustration under independent Bernoulli decisions.** This is the boundary/feasibility construction: the smallest N such that an observed Â1 ≥ 0.95, i.e. k = ⌈0.95N⌉, gives a lower bound ≥ 0.90.

| CI construction | two-sided 95% (lower = 2.5%) | one-sided 95% (lower = 5%) |
|---|---|---|
| Wald at Â1 = 0.95 exactly: N ≥ z²·0.95·0.05/0.05² | 73 | 52 |
| Wilson score | 99 (k = 95) | 58 (k = 56) |
| Clopper-Pearson exact | 114 (k = 109) | 76 (k = 73) |

- Wald degenerates when every decision agrees (a zero-width interval at Â1 = 1); the other constructions do not.
- Under clustering, a design-effect inflation of 1 + 2ρ applies (3 replicates; ρ unknown).
- The candidate N therefore ranges from **52 to 114+ decisions per unit of analysis**, depending on choices r3.1 does not make. **No N is frozen. This requires a decision before dev (D-037).**

**Further open issues:**
- (i) Resolved by D-038: the D3 sample is the full dev pool.
- (ii) Resolved 2026-10-03 (D-037): D3 reuses the Track-B dev pool.
- (iii) Resolved by D-038. If bridge fails D3 in either cell, the full Track-A bridge comparison runs on the same dev pool as a dev diagnostic, with no pilot-variance sizing.

## Protocol clarifications after the pilot (2026-10-03; not result-driven)

- **§4.2 sensitivity bracket.** It is defined operationally as the cheaper arm receiving the upper-U allowance (see BLAO_DESIGN §4.2). Primary = conservative upper-U bracket (unchanged).
- **δ_B = 1 pp is preserved.** The sizing above is recorded, not adopted.
- **BL-2 τ2 is unchanged.** It is recorded as non-selective; BL-2 stays exploratory.

## Protocol deviations and open issues (none resolved silently)

1. **BL-1/BL-2 timing** follows the user-approved interpretation (threshold timing), recorded in the config and the manifest.
2. **The §4.2 sensitivity bracket was not computed.** Its r3.1 wording is internally inconsistent ("the opposite bracket" vs "the cheaper arm, whichever it is, gets the upper bracket"), and §7 does not list it as a pilot output. *Resolved 2026-10-03 by a protocol clarification:* the cheaper arm receives the upper-U allowance (BLAO_DESIGN §4.2).
3. **Peak memory was not instrumented.** Only runtime was (100 s for both shards).
4. **The pilot code was uncommitted at run time.** Provenance is by commit 3372b19 plus the per-file SHA-256 recorded in the manifest.
