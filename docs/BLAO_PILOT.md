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
- **D1 (redundancy with exact chunk values;** depth-3 Gini tree, balanced weights, 5-fold CV grouped by phase cluster). Balanced accuracy is 0.44-0.59 for every signal and partition. None is flagged as reconstructible (threshold 0.95).
- **Replayed-timing T.** 0 schedule deviations.

## Pool sizing (the only permitted use of pilot variance; §4.4 rule: 90% CI half-width ≤ δ/2)

- **Track A, BL-3 vs F.** The cluster SD of D_t is 0 for both mechanisms, because no discordant trials occurred, so the pool cannot be sized from the pilot. The exploratory arms would need 16,700-33,500 clusters.
- **Track B, B1.** Cluster SD 0.27 implies about 12,550 clusters for a half-width of δ_B/2 = 0.5 pts. That rule is very demanding relative to the observed effect size (+16.7 pts).

## Protocol deviations and open issues (none resolved silently)

1. **BL-1/BL-2 timing** follows the user-approved interpretation (threshold timing), recorded in the config and the manifest.
2. **The §4.2 sensitivity bracket was not computed.** Its r3.1 wording is internally inconsistent ("the opposite bracket" vs "the cheaper arm, whichever it is, gets the upper bracket"), and §7 does not list it as a pilot output. **It needs a decision before dev.**
3. **Peak memory was not instrumented.** Only runtime was (100 s for both shards).
4. **The pilot code was uncommitted at run time.** Provenance is by commit 3372b19 plus the per-file SHA-256 recorded in the manifest.
