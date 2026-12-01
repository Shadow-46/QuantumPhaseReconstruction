# Results log

Append-only. Each entry names its run directory under `research/results/`. Large shards there are git-ignored; summaries are committed. "Preliminary" means dev-split and/or pilot scale, not a final claim.

---

## P1: Dirichlet-kernel and Fisher validation (2026-09-27)
- **Objective.** Validate the measurement model before any experiment.
- **Configuration.** Unit tests `research/tests/test_kernel.py`: m = 1–8, offsets 0–7; statevector cross-check for m ∈ {2,3,4} and k ∈ {0,2,5}.
- **Results.**
  - **Model accuracy.**
    - Normalisation, symmetry, grid-exactness and Lemma 3.3 bounds all hold.
    - The halfway top-two probabilities are equal and sum to ≥ 8/π².
    - Kernel versus Qiskit statevector: max |Δ| = 7e-15.
    - Fejér versus sin² ratio: 7e-16.
  - **Fisher information agrees.** Analytic Fisher matches finite differences to 3e-9 relative.
  - **Finding F-1: ideal block Fisher information is phase-independent.** For the ideal kernel the per-shot classical Fisher information of a block equals the QFI of its control register for every φ, including grid points via the double-zero limit:

    I_b(φ) = 4^k · (4π²/3)(M²−1)

    Numerically CFI/QFI = 1 ± 5e-10 over 20,001 phases for m = 2, 3, 4, 6.
  - **Finding F-2: under noise, Fisher information depends strongly on φ.**
    - It is lowest at grid-aligned phases. With depolarisation or readout error it is exactly 0 there, because all derivatives vanish.
    - It is highest near half-way points.
    - With jitter σ = 0.02 and m = 4, CFI/QFI ranges 0.20–0.33.
- **Interpretation.**
  - A "Fisher-driven" allocation, evaluated at the true or estimated phase, cannot distinguish ambiguous from unambiguous blocks in the noiseless case. It reduces to a fixed schedule set by (k, m).
  - Under noise, Fisher information is largest exactly where AWQPE's discrete decision is hardest, and zero where it is easiest. Fisher information measures local sensitivity, not bit-decision reliability.
  - These are hypotheses for P4 to test empirically, not conclusions about allocation value.
- **Supports or refutes.** Refutes the prior "Fisher information will flag ambiguous windows" in the ideal model.
- **Next.** P4 compares Fisher information with ambiguity and posterior signals as predictors of the marginal value of shots.

## P2a: Faithful AWQPE in the infinite-shot limit (2026-09-27)
- **Run.** `p2a_infinite_shot_limit/20260926T204034Z` (config `research/configs/p2_infinite_shot_limit.yaml`).
  - The earlier run `20260926T203851Z`, which has no ablation column, is superseded but kept.
- **Objective.** Test Theorem 3.7 with no sampling noise: counts equal the exact kernel probabilities.
- **Configuration.**
  - Eight partitions: [4,4], [2,2,2,2], [3,2,3], [3,3,2], [2,3,3], [4,4,4], [3,3,3,3], [2×6].
  - Dense grid 2^(n+6) at offset 0 (contains dyadic and exact half-way points) and at offset 0.37.
  - ε ∈ {0.5, 0.7, 0.8, 0.9, 0.95}.
- **Results.** P(estimate ≠ best n-bit), where the final-block width is the width of the last partition entry:

  | final block width | ε = 0.5 | ε = 0.9 | ε = 0.95 |
  |---|---|---|---|
  | 2 | 3.4% | 12.8% | 14.4% |
  | 3 | 0% | 4.9–5.1% | 5.7–6.4% |
  | 4 | 0% | 1.8% | 2.5% |

  - **Mechanism, verified.** Every failure has some boundary whose lower bits round, or tie, to exactly 10…0 while the upper block is unflagged, i.e. ε ≥ ε*(k, m).
  - **Thresholds.** ε*(k) ≈ 0.36, 0.61, 0.78, 0.88 and 0.94 for k = 2…6, nearly independent of m. They predict exactly where failures start. For example, [4,4] shows 0% at ε = 0.7 and failures at ε = 0.8, against ε* = 0.779.
  - **The only other failures** are measure-zero exact (n+1)-bit ties on the offset-0 grid.
  - **Ablation.** Disabling the special-chunk rule leaves the failure rates essentially unchanged; it only moves which side of the tie fails.
  - **Failure size.** Median failure error ≈ 7.7 × 2⁻ⁿ. These are chunk-level (catastrophic) errors, not last-bit errors.
- **Interpretation.** Under our reading of v3, AWQPE with the suggested ε ≈ 0.9 has an irreducible failure floor unless each boundary has at least 6 lower bits. ε is a correctness-critical parameter, not only a false-positive trade-off.
- **Supports or refutes.** Refutes "failures are exceptionally rare" for practical small blocks at ε = 0.9. It supports Remark 3.4's claim that low ε is safe, and shows low ε is *required*.
- **Caveat.** Based on arXiv v3; confirm against the published version.
- **Next.** Include ε as a factor everywhere. Consider a "geometry-safe ε" baseline, ε < min_boundaries ε*(k), as a stronger AWQPE-faithful reference.

## P2b: Finite-shot AWQPE baseline Monte Carlo, preliminary (2026-09-27)
- **Run.** `p2b_awqpe_baseline_mc/20260926T204053Z` (config `p2_baseline_mc.yaml`, dev split).
- **Configuration.**
  - Partitions [4,4], [2,2,2,2], [3,2,3], [3,3,2].
  - Shots per block ∈ {16, 32, 64, 128, 256, 1024, 10240}.
  - 206 dev phases (40 per stratum S0–S4, plus 6 paper phases), with 100 replicates each: 20,600 trials per cell.
  - Counts are shared across ε, decoders and the ablation.
- **Results.** P(|err| ≤ 2⁻ⁿ), excluding S1:

  | Configuration | AWQPE, ε=0.9 | AWQPE, ε=0.5 | D2 |
  |---|---|---|---|
  | [4,4], 16 shots/block | 86.6% | 96.2% | 99.6% |
  | [4,4], 256 shots/block | 93.6% | 100.0% | 100.0% |
  | [4,4], 10240 shots/block | 94.5% | 100.0% | 100.0% |
  | [2,2,2,2], 16 shots/block | 71.9% | 90.0% | 98.8% |
  | [2,2,2,2], 10240 shots/block | 88.8% | 99.1% | 100.0% |

  - Most of the ε=0.9 loss is in S2 (boundary stratum): 73% at [3,2,3] with 256 shots, against 99.9% at ε=0.5.
  - **Leakage checks on D2.**
    - Shuffling counts across trials drops D2 to chance (0.88% against 0.81% expected).
    - Shuffling one block drops it to 29%.
    - An independent brute-force MLE agrees on 100% of trials.
- **Interpretation.**
  - At these scales most of AWQPE's error is **decoder-induced**, not shot-limited: more shots cannot remove the ε-floor.
  - A joint-likelihood decoder on the same counts nearly eliminates it with 16 shots per block.
  - For the adaptive programme this means:
    1. Adaptive-allocation claims must be made within a decoder (D-005).
    2. Against faithful AWQPE at ε = 0.9, any method that incidentally changes decoding would look spuriously good.
    3. The headroom left for adaptive *shot* allocation under D2 is small in the noiseless eigenstate setting at n = 8. Adaptive allocation may matter mainly at lower budgets, larger n, or under noise and mixtures. That is to be measured, not assumed.
- **Preliminary.** Dev split, n = 8 only, ideal model. Confidence intervals are pending the analysis script.
- **Next.**
  - P3: initial-state and mixture sensitivity.
  - P4: information signals and marginal-value-of-shots study.
  - Lower-budget regime (1–16 shots per block).
  - n = 12 and 16.

## V1: Independent verification of the ε=0.9 infinite-shot floor (2026-09-27), PRELIMINARY (arXiv-v3 reading)
- **Status.** This is a **potential decoder limitation under our arXiv-v3 implementation**, not a claim about the published algorithm. Earlier entries (P2a) used stronger wording ("refutes"). This entry supersedes that wording; the earlier entries are left unedited per the append-only rule.
- **Run.** `verify_epsilon_floor/20260926T210310Z` (config `research/configs/verify_epsilon.yaml`). 11 shards failed with out-of-memory errors at m=6. They were re-run via `--resume --rerun-failed` after making the kernel memory-linear (identical values; tests unchanged).
- **Tables.** `research/analysis/tables/verify_*.csv`, including every failure record in `verify_failure_records.csv.gz`. Each record carries: phi, partition, ε, affected block, the block's full probability vector, t1/t2 and their probabilities, C2/C1, flag, raw/decoded/true bits, true nearest and reconstructed phase, and circular/absolute error.
- **Results.**
  1. **Independent implementation.** A string-based Algorithm 1–2 decoder written from the pseudocode (`verification/awqpe_strings.py`) agrees with the primary decoder on **262,144/262,144** infinite-shot decodes: 4 partitions × 2 grids × 8 ε.
  2. **Dense ε sweep.** ε from 0.30 to 0.99 in steps of 0.01, over 13 partitions with n = 8–12 and block widths 2–6. On the generic grid (offset 0.37), the exact per-phase theoretical predicate (`verification/theory.py`) gives **0 false positives and 0 false negatives** over 330,904 observed failures (faithful decoder) and 340,264 (special-chunk ablation). On the offset-0 grid, the only mispredictions are exact (n+1)-bit ties, which are measure-zero and excluded from the predicate by construction.
  3. **Threshold.** The empirical failure onset lies in (ε*, ε*+0.01] for every partition, where ε*_min = min over boundaries of ε*(k,m). Checked against the ε* computed from the Dirichlet-kernel probabilities, e.g. [4,4]: ε* = 0.7792, onset 0.79; [6,6]: ε* = 0.9394, onset 0.95. [6,6] and [2,4,6] show 0% failures at ε=0.9, as predicted.
  4. **All plausible readings.** All 216 combinations of the ambiguity readings were tested: flag index, min-mod (3 forms), borrow source, final block, special chunk (3 forms) and ties (3 forms).
     - At ε=0.9 **every reading keeps a failure floor**: per partition, the best reading for [4,4] still fails 1.56% and for [3,2,3] 4.9%.
     - **108/216 readings reproduce all six §6 examples: exactly those that read the borrow MSB from the already-corrected lower chunk (our default).** Every "raw" reading breaks at least one example.
  5. **Failure anatomy at ε=0.9.** In every failure the responsible upper block is unflagged. Errors span 4–455 LSB (median 4–32 LSB by partition).
  6. The paper's worked examples still reproduce (tests `test_verification.py`, `test_awqpe_baseline.py`).
- **Interpretation.** The failure floor is a property of Algorithms 1–2 as written in v3 under every reading we could construct. It is fully explained by one mechanism: the excluded case δ̂_k = 0.5 of Lemma 3.2, left unflagged when ε ≥ ε*(k, m).
- **Next.** Confirm against the published version. The faithful ε=0.9 baseline is kept unchanged. The ε_safe baseline (D-011) is added as a separately labelled condition.

## P3: Initial-state / eigenphase sensitivity (2026-09-27), PRELIMINARY (dev phases, n=8)
- **Run.** `p3_state_sensitivity/20260926T211750Z` (config `p3_state_sensitivity.yaml`). Tables: `research/analysis/tables/p3_*.csv`.
- **Objective.** Establish why the Paper A |1⟩/U_a experiments were not a clean single-eigenphase AWQPE experiment. Separate state preparation, eigenphase, grid location and resulting ambiguity.
- **Configuration.**
  - 142 cases in six families:
    - A: phase gate, 53 stratified phases plus 1/4, 1/6, 1/10.
    - B: 3-qubit diagonal U, 8 basis eigenstates.
    - C: V·D·V† with a Haar-random V, 8 eigenvectors.
    - D: U_a eigenstates |u_s⟩ for (15,2), (21,2), (33,2), (15,4), (21,19), (15,13) and (21,8).
    - E: |1⟩ on the same U_a instances (the Paper A input).
    - F: controlled mixtures, w0 ∈ {1, .9, .75, .5}.
  - Partitions [4,4] and [3,2,3]; shots per block {16, 256, 2048}; 200 replicates.
  - Decoders: AWQPE at ε=0.9, AWQPE at ε_safe (D-011), and D2 (which assumes a single eigenphase, so it is misspecified for mixtures).
- **Verification.**
  - All 111 claimed eigenstates have ‖Uψ − e^{2πiφ}ψ‖ ≤ 2.7e-15.
  - Spectral decomposition of U_a|1⟩ gives weights exactly 1/r on s/r.
  - For every case, real Qiskit circuits (StatePreparation of ψ, controlled U^(2^(k+p)), IQFT) match the mixture-of-kernels prediction to ≤ 2.1e-8.
- **Results.**
  1. **State-preparation route is irrelevant for exact eigenstates.** B (diagonal) and C (V·D·V†) with the same eigenphases differ by ≤ 0.02 in success, which is sampling noise.
  2. **For eigenstates, grid location drives ambiguity and error.**

     | Grid location | mean true top-two ratio | AWQPE ε=0.9 @2048 shots | AWQPE ε_safe @2048 | D2 @2048 |
     |---|---|---|---|---|
     | generic | 0.22 | 1.00 | 1.00 | 1.00 |
     | dyadic_n | 0.28 | 1.00 | 1.00 | 1.00 |
     | final_half | 0.81 | 0.89 | 0.98 | 1.00 |
     | boundary_hard | 0.87 | 0.87 | 0.99 | 1.00 |

     At 16 shots per block, boundary_hard gives 0.61 / 0.75 / 0.99 for the three decoders.
  3. **U_a eigenstates |u_s⟩ work for every instance, dyadic or not.** With 2048 shots, P(|err| ≤ 2⁻ⁿ) = 1.00 with zero ambiguity flags for r = 2, 4, 6 and 10.
  4. **The Paper A input |1⟩ (uniform mixture over s/r) behaves very differently.**
     - Every block's true top-two ratio is exactly 1.0, so AWQPE flags 84–100% of trials as ambiguous, regardless of the phase grid.
     - AWQPE's min(t1, t2) rule then collapses most outputs to 0, the trivial s = 0 component: P(output = 0) = 0.44–1.00.
     - The probability of returning a *useful* nonzero s/r:

       | r | phases | AWQPE | D2 |
       |---|---|---|---|
       | 2 | dyadic | 0.00–0.02 | 0.44–0.54 |
       | 4 | dyadic | 0.47–0.56 | 0.73–0.77 |
       | 6 | non-dyadic | 0.00–0.10 | ≈ 0 |
       | 10 | non-dyadic | 0.04–0.18 | 0–0.25 |

     - For non-dyadic r, independent blocks collapse onto different eigencomponents, so the decoded chunks do not belong to any single phase (cross-block incoherence).
  5. **Mixtures with a dominant component (w0 ≥ 0.75) are nearly harmless.** Success is 1.00 at 2048 shots; degradation begins at w0 = 0.5.
- **Interpretation (answers the P3 question).**
  - The old setup's behaviour was caused **primarily by the non-eigenstate input**: a uniform mixture over s/r creates exact top-two ties in every block, irrespective of phase-grid location.
  - **Phase-grid alignment modulates the damage**: for dyadic s/r (r = 2, 4) later blocks still agree across components; for non-dyadic r they do not.
  - So the answer is **both, interacting**, with the mixture as the dominant cause.
  - Consequence: Paper A's top-two / C_w evidence mostly measured mixture ties, not phase ambiguity. This supports Alok Shukla's point: with a proper eigenstate, the top-two structure reflects grid position and becomes informative.
- **Supports or refutes.** Supports the hypothesis that the initial state, not only the decoder, invalidated the old experiments as AWQPE evidence.
- **Next.**
  - P4 information study on eigenstate inputs, with both D1 conditions and D2.
  - Mixtures return in P9 as a robustness factor.

## P4: Do window signals predict the marginal value of extra shots? (2026-09-27), PRELIMINARY (dev phases, ideal model)
- **Run.** `p4_information_study/20260926T212553Z` (config `p4_information.yaml`; analysis plan D-016 declared before inspection). Tables: `research/analysis/tables/p4_*.csv`.
- **Run incidents, no data lost.**
  - The first attempt lost all 180 shards when an out-of-memory worker death broke the process pool. It was resumed with `--rerun-failed` after two fixes: smaller posterior chunks, and the runner now rebuilds broken pools.
  - A final Windows file-lock on `progress.json` was repaired by a no-op resume. All 180 shards are complete.
- **Design.**
  - Partitions [4,4], [3,2,3], [2,2,2,2] (n=8) and [4,4,4], [3,3,3,3] (n=12).
  - S0 ∈ {4, 16, 64} shots per block; ΔS ∈ {S0, 4·S0}.
  - 206 dev phases × 30 replicates. Each block receives its own pre-drawn extra batch (CRN).
  - Improvement is measured within each decoder: AWQPE ε=0.9, AWQPE ε_safe, and D2.
- **Headroom.** One batch on the best block (oracle) versus a random block.
  - At S0=4, the oracle minus random is 5–14 points in every decoder, largest in the S2 boundary stratum (13.8–16.8 points).
  - At S0 ≥ 16, D2 is already ≥ 99% and has no headroom.
  - **Only 29–49% of AWQPE@0.9 failures are fixable by one extra batch on any block.** The rest is the ε floor (V1). The figures are 47–79% for ε_safe and 72–100% for D2.
- **Which signal predicts benefit?** Greedy one-step policy: put ΔS on the block that maximises the signal.

  | Decoder | Signal | Gain vs random block at S0=4, ΔS=4 (pts) |
  |---|---|---|
  | D2 | eig_cell | +3.1 to +7.2 (95% phase-cluster CIs exclude 0) |
  | D2 | count signals (entropy, c1, margin, ratio, chunk/boundary risk, legacy C_w) | +1.9 to +5.0 |
  | D1 ε_safe | eig_cell | +3.0 to +9.1 |
  | D1 ε_safe | entropy | +2.1 to +7.5 |
  | D1 ε=0.9 | eig_cell | +3.0 to +6.6 |
  | any | Fisher information | −0.4 to −3.2 (CIs exclude 0 for D2) |

  - With ΔS = 16 the gains grow, e.g. ε_safe on [2,2,2,2]: eig_cell +15.4, entropy +12.9.
  - Mean share of oracle headroom captured across all dS=S0 cells:
    - D2 + eig_cell: 78%. D2 + eig_phi: 63%.
    - Best count signal: 49–55% under D2, 26–35% under D1.
    - Fisher: −18% to −46%, i.e. worse than random.
  - Within-failing-trial AUROC for "this block's batch fixes the trial":
    - D2: eig_cell 0.90, eig_phi 0.83.
    - D1: count signals 0.79–0.86.
    - Fisher: 0.25–0.38 (anti-predictive).
- **Mechanism for Fisher.** In the ideal model Fisher is 4^k·const (F-1), so it always chooses the least-significant block. That block has the lowest fix rate (1.1–1.9% at S0=4) against 4–9% for upper blocks.
- **Legacy C_w.** It performs like the plain top-two ratio or margin; it adds nothing beyond simple count statistics.
- **Calibration.** Block-local P(chunk correct) is roughly calibrated. It is overconfident by 5–6 points in the 0.65–0.87 range and underconfident below 0.3.
- **Interpretation (answers G.1 and G.2 for this regime).**
  1. Window evidence *does* predict where an extra batch helps, well above chance.
  2. The most useful signal is a decision-focused expected information gain: the mutual information of an extra shot with the n-bit cell, under the global posterior. It is the best signal for every decoder.
  3. Top-two and count statistics carry about 60% of that value and are interchangeable.
  4. **Fisher information is not a useful allocation signal here; it is harmful.**
  5. Benefits live in the low-shot regime (S0 ≈ 4) and at boundary-hard phases.
  6. For faithful AWQPE@0.9, most failures cannot be fixed by shots at all, so there overlap or a decoder change is required (candidate outcome 4).
- **Caveats.** One-step, single-batch counterfactuals only; ideal model; dev split. Multi-step allocation under a fixed budget (P5) must show whether these one-step gains accumulate.

## P2c: Uniform-shot baseline in the low-shot regime, n = 8/12/16 (2026-09-27), PRELIMINARY (dev split)
- **Run.** `p2c_lowshot_scaling/20260926T220629Z` (config `p2c_lowshot_scaling.yaml`). Table: `research/analysis/tables/p2c_lowshot_scaling.csv` (phase-cluster bootstrap CIs).
- **Run incidents.** The [8,8] partition (m=8, 256 outcomes) exceeded memory in the dense likelihood table. A sparse observed-outcome likelihood path was added, equal to the dense one to 2e-11 on finite entries with 100% MAP agreement.
  - Orphaned workers from the first attempt kept running and starved the re-run. They were stopped, and the runner now takes a per-run lock and clears stale failure files.
  - The [8,8] rows at 8 and 16 shots per block come from the re-run.
- **Design.**
  - Partitions [4,4], [3,2,3], [2,2,2,2], [4,4,4], [3,3,3,3], [6,6], [4,4,4,4] and [8,8].
  - Shots per block ∈ {1, 2, 4, 8, 16}; 206 dev phases × 50 replicates.
  - Decoders on identical counts: AWQPE ε=0.9, AWQPE ε_safe, and D2.
- **Results.** P(|err| ≤ 2⁻ⁿ), all strata:
  - **At 1 shot per block** every decoder is equal (39–66%). There is no information to exploit, and success is set by the number of blocks.
  - **With [4,4,4,4] at n=16:**

    | shots/block | AWQPE ε=0.9 | AWQPE ε_safe | D2 |
    |---|---|---|---|
    | 4 | 68.4% | 68.4% | 79.7% |
    | 16 | 81.3% | 86.9% | 99.4% |

  - **AWQPE@0.9 saturates** at 72–90% by 16 shots per block, well below D2.
  - **ε_safe is not uniformly better.** It helps at ≥ 8 shots but can be *worse* at 4 shots ([2,2,2,2]: 60.1% against 63.6%): with few shots, low ε raises more spurious flags. So the finite-shot ε trade-off is real.
  - **Success depends mainly on the block structure, not on n.** [2,2,2,2] (n=8), [3,3,3,3] (n=12) and [4,4,4,4] (n=16) behave alike at equal shots per block. Fewer, wider blocks do better at equal shots per block, though they cost more U-queries and deeper circuits.
  - **Boundary-hard phases (S2) at 16 shots:** AWQPE@0.9 reaches 59–66%, ε_safe 66–92%, D2 98–99%.
- **Interpretation.** The low-shot regime (2–8 shots per block) is where allocation can matter for every decoder: D2 still has 5–20 points of headroom there, and D1 has more. This regime, at n = 8–16, is the target for P5.

## P5: Multi-step adaptive shot allocation, DEV results (2026-09-27), PRELIMINARY / DEV
- **Hypothesis.** Under a fixed total shot budget, an information-guided sequential allocation raises P(|φ̂−φ| ≤ 2⁻ⁿ) relative to uniform, within each decoder. The effect should be concentrated in shot-fixable ambiguity regimes. Fisher information (negative control) should not help.
- **Configuration.**
  - D-018 grid on the dev split: 6 partitions (n = 8, 12, 16); S0 ∈ {2, 4, 8}; r ∈ {2, 4}; ΔS ∈ {1, S0}.
  - 46 phases × 5 replicates per partition-cell.
  - 7 policies plus 3 decoder-specific greedy oracles.
  - Common-random-number streams. Every trajectory is scored under AWQPE ε=0.9, AWQPE ε_safe and D2.
- **Run.** `p5_adaptive_shots_dev/20260927T0702*`. The analysis used 416/432 shards. The last 16 (n=16, S0=8) finished afterwards; the test analysis uses the full grid.
- **Results.** Paired difference vs uniform in P(tol), phase-cluster bootstrap 95% CI (276 clusters), in percentage points:

  | policy | AWQPE ε=0.9 | AWQPE ε_safe | D2 |
  |---|---|---|---|
  | eig_cell (primary) | **+2.75** [2.26, 3.25] | **+4.51** [3.96, 5.13] | **+2.85** [2.48, 3.24] |
  | legacy_cw | +2.14 [1.55, 2.67] | +2.46 [1.84, 3.06] | +0.45 [0.06, 0.94] |
  | ratio | +1.44 | +1.17 | −0.87 |
  | entropy | +0.60 | +0.21 (ns) | −1.68 |
  | random | −1.41 | −1.16 | −1.33 |
  | fisher (negative control) | **−8.26** | **−12.65** | **−13.86** |
  | greedy oracle (reference) | +9.49 | +7.07 | +2.62 |

- **Efficiency vs the greedy oracle** (eig_cell): 0.29 for ε=0.9, 0.64 for ε_safe, and 1.09 for D2. Above 1 is possible because the oracle is myopic.
- **Regimes** (eig_cell − uniform, points; order: ε=0.9 / ε_safe / D2):
  - **Decoder-limited trials** (AWQPE@0.9 fails even with infinite shots): +0.15. Shot allocation cannot fix the decoder floor.
  - **By S0:** S0=2 gives +4.4 / +7.8 / +5.9; S0=8 gives +1.2 / +1.2 / +0.3.
  - **By stratum:** S2_boundary gives +4.0 / +7.0 / +4.3, the largest of all strata.
  - **By n:** n=16 gives +4.4 / +6.2 / +4.2, versus n=8 +2.4 / +4.5 / +2.5.
  - **By budget:** r=2 gives +3.7 / +6.0 / +4.0; r=4 gives +1.7 / +2.8 / +1.5.
- **Decision analysis.**
  - eig_cell has the lowest error regret of the practical policies: 3.2 LSB for D2, against 9.7 for uniform and 58.9 for Fisher.
  - It has the largest error reduction per extra shot: about 9.0–9.4 LSB per shot, against 7.5–8.2 for uniform and ≈0 for Fisher.
  - Raw signal-vs-realized Spearman is small (0.04–0.07) because most (decision, block) pairs have zero realized gain. The conditional chose-best metric was added for test (D-019).
- **Interpretation (dev only).** The information-gain policy beats uniform for every decoder. The advantage concentrates where theory and P4 predicted: low per-block shots, boundary-hard phases, larger n, and tight budgets. It vanishes for decoder-limited failures. Fisher-driven allocation is strongly harmful. Count-based signals are weak and can hurt under D2.
- **Next.** Held-out test with the frozen configuration (D-019).

## P5: Multi-step adaptive shot allocation, HELD-OUT TEST (2026-09-27)
- **Configuration.** Frozen under D-019 (`research/configs/p5_adaptive_test.yaml`, config_hash 55b4a056e37c1ac1, freeze commit 1c29d1d). The grid is the same as dev: 6 partitions (n = 8, 12, 16), S0 ∈ {2, 4, 8}, r ∈ {2, 4}, ΔS ∈ {1, S0}.
  - 40 held-out phases per partition (disjoint seed domain, no paper phases) × 5 replicates: **240 phase clusters**.
  - 7 policies plus 3 greedy oracles, with common-random-number streams. Each trajectory is scored under all 3 decoders.
- **Run.** `p5_adaptive_shots_test/20260927T084715Z`: 360/360 shards, 0 failed, about 2.5 h. No code or parameter changed after the freeze.
- **Tables.** `research/analysis/tables/p5_test_*.csv`.
- **Primary family** (eig_cell vs uniform, P(|φ̂−φ| ≤ 2⁻ⁿ), paired per phase, 2000-resample phase-cluster bootstrap, 20,000-draw sign-flip test, Holm across 3 decoders):

  | decoder | diff (pts) | 95% CI | p (Holm) | greedy oracle − uniform | efficiency vs oracle |
  |---|---|---|---|---|---|
  | AWQPE ε=0.9 | **+3.06** | [2.47, 3.67] | < 1e-4 | +9.98 | 0.31 |
  | AWQPE ε_safe | **+4.91** | [4.22, 5.60] | < 1e-4 | +7.42 | 0.66 |
  | D2 likelihood | **+2.85** | [2.46, 3.26] | < 1e-4 | +2.67 | 1.06 |

  All three primary hypotheses are supported. No p-value reached the resolution of the permutation test (0/20,000). The TOST ±1 pt equivalence does not hold for any primary comparison.
- **Secondary** (vs uniform, points; order: ε=0.9 / ε_safe / D2):
  - legacy_cw: +3.06 / +3.37 / +0.81.
  - ratio: +2.14 / +1.99 / −0.44 (ns under D2).
  - entropy: +1.23 / +1.10 / −1.22.
  - random: −0.82 / −0.56 / −1.03.
  - **Fisher (negative control): −8.78 / −13.67 / −13.78.**
- **Regimes** (eig_cell − uniform, points; order: ε=0.9 / ε_safe / D2):

  | Regime | Levels |
  |---|---|
  | S0 (shots per block up front) | 2: **+5.0 / +8.6 / +6.1**; 4: +3.1 / +4.8 / +2.3; 8: +1.0 / +1.4 / +0.1 |
  | n | 8: +2.4 / +4.2 / +2.6; 12: +2.9 / +4.9 / +2.8; 16: **+5.2 / +7.3 / +3.7** |
  | r (budget multiplier) | 2: +4.0 / +6.4 / +4.3; 4: +2.1 / +3.5 / +1.4 |
  | stratum | S2_boundary: +3.8 / **+8.0** / +4.2; S1_final_half is the smallest: +1.9 / +2.2 / +1.8 |

  - **Decoder-limited AWQPE@0.9 trials** (fail even with infinite shots): only 600 of 14,400 trial pairs from a few phases. Estimates there are unstable (dev +0.2, test +2.3) and are not interpreted beyond "no larger than in shot-fixable trials".
- **Decision analysis** (does P4's one-step signal survive sequentially?):
  - On informative decisions (some block's next batch changes the outcome), eig_cell picks the realized-best block 56–61% of the time, against 33–36% for uniform and 29–33% for random. Fisher picks it 10–31% of the time.
  - Mean error regret per decision (LSB): eig_cell 3.7 (D2) to 14.3 (ε=0.9); uniform 9.2–22.3; Fisher 57–70.
  - Error reduction per extra shot: eig_cell 8.5–9.6 LSB, the highest of the practical policies; uniform 7.0–8.3; Fisher ≈ 0.
  - Pooled within-decision rank correlation between signal and realized gain is small everywhere (≤ 0.06), because most (decision, block) pairs have zero realized gain.
- **Dev versus test.** Test reproduces dev: eig_cell +2.75 / +4.51 / +2.85 on dev against +3.06 / +4.91 / +2.85 on test.
- **Interpretation.**
  1. Observable window evidence, used as the expected information gain about the final n-bit answer, allocates a fixed global shot budget measurably better than uniform, for every decoder.
  2. The effect is concentrated in identifiable regimes: very few shots per block, tight budgets, larger n, and boundary-hard phases. It is near zero once blocks already have about 8 shots each.
  3. Against the faithful ε=0.9 decoder, adaptive allocation recovers only about 31% of the greedy-oracle headroom, because much of that headroom concerns which failures shots can or cannot fix. With ε_safe it recovers 66%. With D2 it matches or beats the myopic oracle.
  4. Simple count signals are decoder-dependent: they help under AWQPE and are neutral or harmful under D2. Legacy C_w is as good as eig_cell only under ε=0.9.
  5. **Fisher-information allocation is consistently and strongly harmful (−9 to −14 points).** It always targets the least-significant block.
- **Limitations.**
  - Ideal Dirichlet model, eigenstate input, no noise (P9 pending), no Qiskit circuit-level validation of the allocation (P10).
  - The primary endpoint is tolerance 2⁻ⁿ only. Other tolerances are for P8.
  - The oracle is myopic, so "efficiency" above 1 is possible and does not mean optimality.
  - The EIG signal uses the ideal model's posterior; its robustness to model mismatch under noise is untested.
  - Absolute gains are modest (about 3–5 points pooled; up to about 8.6 in the best regime).
- **Next decision (for the user).** Shots help only where uncertainty is shot-fixable. For AWQPE@0.9, most of the remaining oracle headroom lies in outcomes that shots cannot fix. That is the evidence base for P6 (adaptive overlap). P6 is not started, pending review.

### P5 dev addendum (2026-09-27)
- The 6 dev shards that failed with out-of-memory errors were re-run and completed (432/432). The failures were caused by running the dev analysis concurrently with the workers.
- On the full dev grid, eig_cell − uniform is **+2.68 / +4.35 / +2.71** points (ε=0.9 / ε_safe / D2), against +2.75 / +4.51 / +2.85 on 416/432 shards. Fisher is −8.10 / −12.63 / −13.42.
- `p5_dev_*.csv` now reflects the full grid. The test was frozen before these shards finished, and nothing about the test depended on them (D-019).

## P6: Adaptive overlap, PILOT (2026-09-27), PILOT / DEV (not a claim)
- **Run.** `p6_adaptive_overlap_pilot/20260927T152618Z` (config `p6_overlap_pilot.yaml`, design D-020/D-021, commit 327148b). Tables: `research/analysis/tables/p6_pilot_*.csv`.
- **Grid (dev split).**
  - Partitions [4,4], [3,2,3], [2,2,2,2] (n=8) and [4,4,4], [3,3,3,3] (n=12).
  - S0 ∈ {2, 4}, r = 2, ΔS = S0.
  - Strata S2_boundary, S1_final_half and S4_uniform: 24 phases × 4 replicates per partition-cell, 120 phase clusters.
  - 10 overlap variants.
- **Sanity checks.**
  - Overlap rescues 0 failures under faithful AWQPE, which cannot use overlap blocks (as required).
  - Every shot-budget arm uses identical total shots.
  - The no-overlap baselines are identical across variants (CRN).
- **Rescue classification** (P5-policy B2 failures, one extra batch; greedy-oracle capability; counts):

  | decoder | subset | P5 failures | shots only | overlap only | both | neither |
  |---|---|---|---|---|---|---|
  | awqpe_ext (ε=0.9, ext v1) | decoder-limited | 36 | 3 | 21–22 | 5–6 | 6 |
  | awqpe_ext (ε=0.9, ext v1) | shot-fixable class | 208 | 33–45 | 68–71 | 14–17 | 78–90 |
  | awqpe_eps_safe_ext | all (none decoder-limited) | 191 | 48–53 | 54–55 | 27–28 | 56–60 |
  | likelihood D2 (ext or bridge) | all | 77 | 1–8 | 15–26 | 45–59 | 1–9 |

  Practical policies (trigger-chosen overlap vs eig-chosen shots) show the same pattern. For decoder-limited ε=0.9 failures, the lowerhalf-triggered O-ext rescues 24–25 + 3–4 of 36, against 1–2 + 3–4 for extra shots.
- **Practical arms** (P(tol), ext_v1_lowerhalf_A1 / bridge_s1_A2):
  - D2: B2 (P5 eig) 92.0%; B4 (eig + overlap, equal shots) 98.0% / 98.5%; B2u (eig, U-matched) 96.5% / 94.9%.
  - awqpe_ext: B2 74.6%; B4 79.8%; B2u 75.9%.
- **Paired differences** (points; phase-cluster 95% CI; Holm across the 10 variants within a decoder and comparison):
  - **D2, B4 − B2u (equal U):** +1.2 to +3.7 for every variant (CIs exclude 0 except ext_v2 at the edge). Bridge s1 A2: +3.65 [2.2, 5.3], Holm p < 1e-4.
  - **D2, B3 − B1 (overlap alone vs uniform):** +7.5 to +9.7, while B3 uses 23–40% *fewer* U-queries than B1.
  - **awqpe_ext, B4 − B2:** +0.3 to +5.2 at equal shots, +3.9 at equal U (lowerhalf A1). The CI is [−0.6, 8.3]; the pilot is underpowered here.
  - **awqpe_eps_safe_ext, B4 − B2:** −4.5 to +1.0 at equal shots and **−4 to −10 at equal U**, i.e. harmful. B3 − B1 is positive (+2.7 to +4.8).
  - Faithful awqpe / awqpe_eps_safe with overlap arms: lower, because overlap shots are wasted on a decoder that ignores them (expected; not an overlap result).
- **Overlap actions (B4).**
  - Most go to the most-significant boundary: roughly 50% at boundary 1, 30% at boundary 2 and 15% at boundary 3.
  - Immediate effect on the estimate:

    | decoder | improved | worsened |
    |---|---|---|
    | D2 | 24–37% | 5–11% |
    | awqpe_ext | 9–14% | 1–2% |

- **Methodological concerns found.**
  1. **Equal-U matching overshoots.** B2u stops at the first batch reaching the target, and least-significant-block batches are expensive, so B2u received on average about 17% *more* U-queries than B4. The pilot's equal-U results are therefore conservative for overlap. For dev/test: match to the closest cumulative U and report both the under- and over-matched baselines as a bracket.
  2. **B4 uses about 8–12% more U than B2 at equal shots**, and B3 uses 25–40% less than B1. Equal-shot comparisons therefore do not imply equal quantum work; both accountings must be reported (they are).
  3. **The O-ext result under safe-ε is negative** despite positive capability. Hypothesis to check on dev before any test: at safe ε the ambiguity flag already resolves most boundary cases, so overlap batches mostly displace useful chunk shots. This needs a diagnostic, not a tuning fix.
  4. **Pilot phases are ambiguity-enriched** (no S0/S3 strata). Effect sizes will shrink on the predeclared full stratum set, which the full dev/test must use.
  5. **The D1 overlap results depend on the non-paper `awqpe_ext` decoder** (D-020). They are overlap-plus-decoder results and must be labelled as such. Bridge has no D1 counterpart.
  6. **v=2 and A=2 add cost without clear benefit** over v=1 and A=1 in this pilot (dev decision).
- **Assessment.** Worth taking to the full dev grid for D2 (both mechanisms) and for awqpe_ext with the lowerhalf trigger. Pending user review; no full grid started.

## P6 pilot addendum (2026-09-27)
- **Relabel.** The P6 pilot above is a **stress test / pilot on ambiguity-enriched strata**. It is not used to select variants (D-024).
- **Accounting.** Its equal-U comparisons used the overshooting `uq` baselines, which gave the baseline about 17% more U-queries. They are superseded for all future runs by the bracketed matching of D-022.
- **Superseded assessment.** The pilot assessment above ("worth taking … awqpe_ext with the lowerhalf trigger") is superseded by P6D-1: on the predeclared strata the extended-decoder combination is net negative with the current triggers.

## P6 decoder-extension validation, `awqpe_ext` (2026-09-27): VALIDATION, not a performance result
- `research/tests/test_awqpe_ext_validation.py`: 22/22 pass (D-023 A–E).
- The decisive case is D: every recorded ε=0.9 infinite-shot failure phase for [3,2,3], [2,2,2,2], [4,4] and [3,3,3,3] is repaired, and every already-correct phase is bit-identical.

## P6D-1: Safe-ε mechanism diagnostic (2026-09-27), DIAGNOSTIC / DEV (no tuning)
- **Run.** `p6_safe_eps_diagnostic/20260927T155247Z` (config `p6_safe_eps_diagnostic.yaml`). Tables: `research/analysis/tables/p6diag_*.csv`.
- **Setup.**
  - Predeclared strata S0–S5; partitions [4,4], [3,2,3], [2,2,2,2], [4,4,4], [3,3,3,3]; S0 ∈ {2, 4}; r = 2.
  - 46 phases × 4 replicates per cell.
  - O-ext variants: v1-eig, v1-lowerhalf, v2-eig, all with A = 1.
  - One attempt failed on a parquet dtype mismatch (mixed bool/float `tol`). It was fixed and re-run with `--rerun-failed`, and a parquet round-trip was added to the tests.
- **Hypothesis tested.** "Safe ε already resolves many boundary ambiguities, so overlap actions displace more useful shot allocation."
- **Where overlap actions land** (boundary state at action time, under safe ε):

  | state | share of actions |
  |---|---|
  | rule-inapplicable (lower part not 10…0; the extended decoder cannot use the block at all) | 69–83% |
  | resolved by the Algorithm-1 flag | 8–15% |
  | genuinely ambiguous (unflagged) | 9–16% |

  Under ε=0.9 the ambiguous share is 10–18% and the resolved share 5–14%.
- **Immediate gain by state** (B4, safe-ε extended decoder):
  - ambiguous: +17 to +20 LSB mean error reduction, 45–50% of actions improve the estimate;
  - resolved-by-flag: +6 to +11 LSB, 30–38% improve;
  - rule-inapplicable: exactly 0.
- **Rescue of P5-policy (B2) failures by ONE practical overlap batch vs ONE extra eig shot batch, by acted state:**

  | decoder | acted state | failures | overlap rescues | extra shots rescue |
  |---|---|---|---|---|
  | safe-ε ext | ambiguous | 275 | **90.5%** | 23.3% |
  | safe-ε ext | resolved by flag | 66 | 48.5% | 24.2% |
  | safe-ε ext | rule-inapplicable | 355 | **0%** | 31.5% |
  | ε=0.9 ext | ambiguous | 452 | **85.6%** | 15.7% |
  | ε=0.9 ext | resolved by flag | 52 | 40.4% | 7.7% |
  | ε=0.9 ext | rule-inapplicable | 432 | **0%** | 19.4% |
  | D2 | any state | 41–160 | 73–79% | 15–56% |

- **Net effect on the predeclared strata** (B4 − B2, equal shots; mean over trials; descriptive):

  | decoder | B4 − B2 (pts) | shots displaced per trial | U-queries added per trial |
  |---|---|---|---|
  | safe-ε ext | −3.8 to −8.5 | 2.2–2.6 | 1,630–2,130 |
  | ε=0.9 ext | −0.3 to −5.0 | 2.2–2.6 | 1,630–2,130 |
  | D2 | +3.2 to +3.3 | 2.2–2.6 | 1,630–2,130 |

  Split by where B4's actions landed (post-treatment grouping, descriptive only):
  - action on an applicable boundary: +18 to +30 points for the extended D1 decoders;
  - all actions inapplicable: −13 to −16 points;
  - D2: +7.6 and +3 respectively.
- **Interpretation.**
  - The hypothesis is only partly supported. The dominant mechanism is not "already resolved" boundaries (8–15% of actions). It is **actions on boundaries where the extended decoder's rule does not apply** (69–83%): they displace chunk shots and add quantum work for zero decoding benefit.
  - The resolved share does matter at the margin. Under safe ε the applicable-boundary gain is smaller than under ε=0.9, because the flag already fixes part of the problem, so the waste outweighs it sooner.
  - Neither trigger restricts overlap to applicable boundaries. lowerhalf falls back to information gain, and information gain values overlap blocks for the likelihood model, not for the extended D1 decoder.
  - D2 benefits regardless of state, because it fuses every block.
- **Consequences** (proposals only; no test-set involvement):
  1. Report O-ext + extended decoder separately from D2.
  2. A mechanism-motivated trigger that takes overlap only at rule-applicable boundaries (`lowerhalf_gated`) is a natural dev candidate. It must be evaluated on the full dev grid alongside the existing triggers, not adopted from this diagnostic.
  3. v = 2 is dropped on mechanism and cost grounds (D-025, pending review).


## P6: Adaptive overlap, full DEV grid (2026-09-28), PRELIMINARY / DEV
- **Run.** `p6_adaptive_overlap_dev/20260927T174305Z` (config `p6_overlap_dev.yaml`, protocol D-026): 216/216 shards, 0 failed, about 3 h.
- **Grid.**
  - n = 8, 12, 16 (6 partitions); strata S0-S5, 46 phases x 5 replicates per partition-cell.
  - S0 in {2, 4, 8}, r in {2, 4}, batch = S0.
  - 10 variants: O-ext v1 x {eig, lowerhalf, gated} x A in {1, 2}; O-bridge x {s1, half} x A in {1, 2}.
- **Tables.** `research/analysis/tables/p6_dev_*.csv`.
- **Equal-U brackets.** No invalid upper brackets occurred (0 excluded of 8,280 pairs per comparison). Upper-bracket baselines used 2-11% more U-queries than the overlap arm, i.e. the comparison is conservative.
- **Claim A (D2 likelihood; overlap adds information).** B4 (P5 eig + overlap) vs P5 eig:

  | accounting | gain (pts) |
  |---|---|
  | equal shots | +0.6 to +1.7 |
  | equal U, upper bracket | +0.29 to +0.75 (all CIs above 0) |
  | equal U, lower bracket | +0.33 to +0.77 |

  Overlap-only vs uniform: +1.2 to +3.7 at equal shots, +1.2 to +3.7 at equal U (upper). Best O-bridge is shift 1, A = 2; best D2 O-ext is the eig trigger with A = 2.
- **Claim B (O-ext + extended decoder, NOT faithful AWQPE).**
  - Only the **gated** trigger helps: +6.86 (eps 0.9 extended) and +2.73 (safe-eps extended) at equal U (upper).
  - The ungated eig and lowerhalf triggers are null or harmful: -8.5 to +1.1. This replicates the P6D-1 mechanism: without gating, most overlap lands where the extended rule cannot act.
- **Claim C (resource allocation).**
  - With the likelihood decoder, overlap plus eig beats eig with extra shots at matched or greater quantum work, but only by 0.3-0.75 pts. It is a small efficiency gain.
  - With the extended decoder and the gated trigger, the gain is several points at matched quantum work.
- **Rescue classification** (selected variants, P5-policy failures, one or two extra batches, raw counts):

  | decoder | failure type | failures | shots only | overlap only | both | neither |
  |---|---|---|---|---|---|---|
  | awqpe_ext | **decoder-limited** | 196 | 9 | **143** | 20 | 24 |
  | awqpe_ext | shot-fixable class | 1158 | 226 | 350 | 138 | 444 |
  | awqpe_eps_safe_ext | shot-fixable class | 770 | 188 | 216 | 117 | 249 |
  | likelihood (O-ext) | all | 167 | 4 | 60 | 101 | 2 |
  | likelihood (O-bridge) | all | 167 | 7 | 55 | 98 | 7 |

  Oracle capability is shown above; the practical triggers follow the same pattern (for example 154 of 196 decoder-limited failures overlap-only).
- **By n (unexpected).** O-ext rescue under the extended decoder collapses at n = 16: overlap-only 13 of 237 failures, against 379 of 717 at n = 8. The D2 rescue does not collapse (17 of 40 overlap-only at n = 16). A likely cause is that with four blocks at n = 16 fewer failures sit in the lowerhalf situation the extended rule addresses. This is to be characterised, not assumed.
- **By stratum.** Boundary-hard phases (S2) hold the largest share of overlap-only rescues for every decoder.
- **Interpretation (dev).**
  - Changing window geometry does recover failures that extra shots on existing windows do not.
    - Most clearly for decoder-limited failures under the extended decoder: 163 of 196 rescued by overlap, against 29 by shots.
    - Cleanly under D2: about 60 overlap-only rescues against 4-7 shots-only.
  - As a resource-allocation policy the D2 gain is small but consistent under conservative equal-U accounting.
- **Next.** Held-out test, frozen under D-027, run exactly once.


## P10a: Qiskit Aer sampling validation of the Dirichlet-kernel model (2026-09-28), VALIDATION / DEV
- **Run.** `p10a_qiskit_sampling_validation/20260927T205818Z` (config `p10_qiskit_validation.yaml`): 29/29 shards. Tables: `research/analysis/tables/p10a_*.csv`.
- **Design.**
  - Real Qiskit Aer shot sampling of AWQPE block circuits: U = P(2 pi phi) on |1>, the paper's Fig. 1 construction, with transpilation and seeded Aer.
  - **Part A:** 46 phases x widths {2,3,4,5} x offsets {0,2,5} at 4096 shots.
  - **Part B:** end-to-end decoding from Aer counts versus kernel-sampled counts. Partitions [3,2,3] and [4,4]; 4, 16 and 64 shots per block; 36 phases x 10 replicates.
- **Results.**
  - **Part A, 552 blocks.** 72 blocks are deterministic (grid-aligned phase, one pooled bin); they are excluded from the chi-square test and match exactly. On the remaining 480:
    - chi-square p-values are uniform (KS p = 0.72), with 6.0% rejecting at 0.05;
    - mean total-variation distance is 0.0077 (max 0.032), consistent with sampling noise;
    - the top-1 outcome agrees in 100% of 518 non-tie blocks.
  - **Part B.** Success rates from Aer and kernel counts agree within sampling error in all 18 decoder x shot cells (max |z| = 2.33, not significant after multiplicity).
    - The Aer-minus-kernel differences are mostly non-negative (up to +5.8 pts at 4 shots per block).
    - Cells share phases and replicates, and the eps 0.9 and eps_safe cells coincide at 4 shots, so this is not an independent sign test.
    - A phase-cluster paired analysis is the right follow-up if the sign pattern persists.
- **Interpretation.** The Dirichlet-kernel simulator used in P1-P6 reproduces ideal circuit-level Qiskit sampling. No model mismatch is detectable at this resolution.
- **Remaining for P10.** Circuit-level noise channels versus the analytic noise laws (pending P9), and the CPU-vs-GPU benchmark.


## P6: Adaptive overlap, HELD-OUT TEST (2026-09-28)
- **Configuration.** Frozen under D-027 (`p6_overlap_test.yaml`, config_hash a5ffa3c9e917e95f, freeze commit aabb27a); run exactly once.
  - The test split has 40 phases per partition (strata S0-S4, no paper phases) x 5 replicates: 240 phase clusters.
  - Grid: n = 8/12/16, S0 in {2,4,8}, r in {2,4}.
  - Four frozen variants.
- **Run.** `p6_adaptive_overlap_test/20260927T205612Z`: 180/180 shards, 0 failed. Tables: `research/analysis/tables/p6_test_*.csv`.
  - The analysis ran with `--frozen-selection`, so no re-selection took place.
  - 0 invalid upper-bracket matches.
- **Primary family** (B4 = P5 information gain + overlap vs P5 information gain; equal U-queries, upper bracket, where the baseline has 2-10% more U; Holm across the 4):

  | claim | mechanism + decoder | variant | diff (pts) | 95% CI | Holm p |
  |---|---|---|---|---|---|
  | A | O-bridge + D2 likelihood | bridge_s1_A2 | **+0.60** | [0.33, 0.86] | 5e-5 |
  | A | O-ext + D2 likelihood | ext_v1_eig_A2 | **+0.56** | [0.35, 0.79] | < 1e-4 |
  | B | O-ext + awqpe_ext (eps 0.9, extended decoder) | ext_v1_gated_A2 | **+6.60** | [4.87, 8.53] | < 1e-4 |
  | B | O-ext + awqpe_eps_safe_ext (extended decoder) | ext_v1_gated_A1 | **+2.47** | [1.51, 3.56] | < 1e-4 |

- **Secondary** (points; order: bridge-D2 / ext-D2 / ext eps 0.9 / ext safe-eps):
  - equal shots: +1.75 / +1.97 / +7.06 / +3.31;
  - equal U, lower bracket: +0.68 / +0.61 / +6.67 / +2.72;
  - overlap-only vs uniform: equal shots +3.32 / +3.43 / +7.03 / +4.08, equal U (upper) +3.32 / +3.43 / +7.06 / +4.08.
- **Dev versus test.** Test reproduces dev closely: dev primary was +0.75 / +0.51 / +6.86 / +2.73.
- **Rescue of P5-policy failures** (raw counts):

  | decoder | failure type | diagnostic | failures | shots only | overlap only | both | neither |
  |---|---|---|---|---|---|---|---|
  | awqpe_ext | **decoder-limited** | oracle capability | 183 | 14 | **122** | 17 | 30 |
  | awqpe_ext | decoder-limited | practical | 183 | 8 | 131 | 8 | 36 |
  | awqpe_ext | shot-fixable class | oracle | 969 | 213 | 303 | 106 | 347 |
  | awqpe_eps_safe_ext | all | oracle | 675 | 157 | 178 | 103 | 237 |
  | likelihood (O-ext) | all | oracle | 163 | 11 | 48 | 97 | 7 |
  | likelihood (O-bridge) | all | oracle | 163 | 5 | 45 | 103 | 10 |

  The n-dependence seen on dev replicates: extended-decoder overlap-only rescues fall from 251 of 534 failures at n = 8 to 31 of 181 at n = 16. The D2 rescue pattern is stable across n.
- **Interpretation (the three claims, kept separate).**
  - **A. Information (D2; no change to AWQPE decoding).** Adding overlap blocks gives the likelihood decoder information that extra shots on the existing windows do not. About 45-48 P5 failures are rescued only by overlap, against 5-11 only by shots. The resource-matched gain is small (+0.6 pts at equal or greater baseline quantum work) but significant.
  - **B. New extended decoder (not faithful AWQPE).** With a trigger gated to the situations the extension can resolve, O-ext + awqpe_ext rescues most decoder-limited failures of faithful AWQPE at eps 0.9: 122-131 of 183, against 14-22 by extra shots. It raises success by 6.6 pts (eps 0.9) and 2.5 pts (safe eps) at conservative equal-U accounting. Ungated triggers were harmful on dev (not taken to test).
  - **C. Resource allocation.** Under equal U-queries, overlap is preferable to additional shots on the existing windows in every selected configuration. The margin is small for D2 and substantial for the extended decoder.
- **Limitations.**
  - Ideal Dirichlet model, eigenstate input, tolerance 2^-n only.
  - The n = 16 decline of extended-decoder rescue is uncharacterised.
  - The published AWQPE PDF is still unverified.


## P8: Phase tolerance, Mode B, DEV (2026-09-28) -- PRELIMINARY / DEV
Run: `research/results/p8_tolerance_dev/20260927T220813Z` (D-028). Tables: `research/analysis/tables/p8_dev_*.csv`. Kernel model, ideal (noise-free), alpha = 0.05.

- **The stopping rule is calibrated.** Across all stopping arms, trials that stopped with credible mass in (0.95, 0.99] were covered 96.8-97.4% of the time. For (0.99, 0.999] coverage was 99.7-99.8%, and above 0.999 it was 100%. Minimum per-(cell, stratum) coverage was 0.906 (stop_eig, 32 trials); every pooled cell was >= 0.962. There is no systematic under-coverage in the S1/S2 hard strata (stop_eig coverage by stratum: 0.98-1.00).
- **Stopping vs the dev-calibrated fixed S* (D2, the same full|trunc geometry):**
  - Savings grow with precision. At tau = 2^-n: 5.2 shots saved on [4,4] (16 -> 10.8), 8.7 on [4,4,4] (24 -> 15.3), and 42.8 on [4,4,4,4] (64 -> 21.2).
  - At coarse tau the fixed baseline already needs only S0 = 4 per block, and stopping costs slightly more (0.03-1.5 shots), because it sometimes adds a batch.
  - Caveat: S* is chosen on the same dev data, so the fixed baseline is optimistically tuned here. The held-out test decides.
- **Stopping + D2 vs fixed faithful AWQPE (eps_safe) at its own S*:** AWQPE needs 4-16x more shots at the same coverage target. For example, [4,4,4,4] at tau = 2^-16 takes 256 shots vs 21.2 (this is decoder plus stopping, not stopping alone).
- **Allocation (eig vs uniform, both stopping):** a small, consistent saving of 0-5 shots, largest at fine tau (4.6 shots on [4,4,4,4], tau = 2^-16). There is no difference when one block suffices.
- **tau-matched truncation** saves most of the U-queries (e.g. 262k -> ~60 at tau = 2^-3 on n = 16) and 4-13 shots. At fine tau the prefix equals the full partition.
- **Interpretation (dev only).** In the ideal model, a posterior-credible stop meets its nominal coverage, and its benefit over a well-tuned fixed budget is concentrated at high precision.


## P8: Phase tolerance, Mode B, HELD-OUT TEST (2026-09-28)
Run: `research/results/p8_tolerance_test/20260927T221029Z` (frozen under D-029, config_hash 248abb85674d7dd9, run once): 40/40 shards, 60 phase clusters x 4 replicates per partition, strata S0-S4. Tables: `research/analysis/tables/p8_test_*.csv`, analysed with the frozen dev S* table. Ideal kernel model, alpha = 0.05.

**Primary family** (stop_eig[_trunc] + D2 vs dev-calibrated fixed S*[_trunc] + D2; shots saved = fixed - stop; phase-cluster CI; Holm over 9 cells):

| partition | tau | stop shots | fixed S* shots | saved [95% CI] | stop cov | fixed cov | Holm p | positive |
|---|---|---|---|---|---|---|---|---|
| [4,4] | 2^-3 | 4.10 | 4 (S4, trunc) | -0.10 [-0.18, -0.03] | 1.000 | 1.000 | 0.089 | no |
| [4,4] | 2^-4 | 4.25 | 4 (S4, trunc) | -0.25 [-0.37, -0.15] | 0.983 | 0.983 | <1e-3 | no (costs more) |
| [4,4] | 2^-8 | 10.68 | 16 (S8) | +5.32 [4.67, 5.90] | 0.983 | 0.979 | <1e-3 | **yes** |
| [4,4,4] | 2^-3 | 4.02 | 4 (S4, trunc) | -0.02 [-0.05, 0] | 1.000 | 0.996 | 1.0 | no |
| [4,4,4] | 2^-6 | 9.62 | 16 (S8, trunc) | +6.38 [5.87, 6.87] | 0.988 | 0.988 | <1e-3 | **yes** |
| [4,4,4] | 2^-12 | 15.37 | 24 (S8) | +8.63 [7.83, 9.43] | 0.979 | 0.983 | <1e-3 | **yes** |
| [4,4,4,4] | 2^-3 | 4.05 | 4 (S4, trunc) | -0.05 [-0.12, 0] | 1.000 | 0.996 | 0.50 | no |
| [4,4,4,4] | 2^-8 | 9.55 | 8 (S4, trunc) | -1.55 [-2.13, -1.03] | 0.988 | **0.921** | <1e-3 | no (fixed under-covers) |
| [4,4,4,4] | 2^-16 | 21.38 | 64 (S16) | +42.62 [41.35, 43.85] | 0.971 | 0.988 | <1e-3 | **yes** |

- **Positive in 4/9 cells**, all at fine tolerance: a 33-67% shot saving, with U-queries reduced by a similar factor (e.g. 1.05M -> 0.29M on n = 16 at tau = 2^-16).
- At coarse tau the fixed baseline already runs at the minimum S0 = 4 per block. Stopping cannot go lower and costs 0.02-0.25 extra shots.
- **Coverage robustness (the main secondary finding).**
  - All 96 stopping-arm cells reach test coverage >= 0.95 (minimum 0.958).
  - 2/28 dev-calibrated fixed-S* D2 baselines miss 0.95 on test: [4,4,4,4] trunc, tau 2^-6 and 2^-8, at 0.925 and 0.921. That is where the fixed baseline "wins" on shots.
  - 4/27 fixed faithful-AWQPE (eps_safe) S* baselines miss 0.95 on test.
  - The stopping rule adapts its budget to each phase and keeps its nominal coverage; a dev-tuned fixed budget can be marginal out of sample.
- **Calibration on test.** Trials stopped with credible mass in (0.95, 0.99] were covered 95.7-97.0% of the time; (0.99, 0.999] 99.0-99.5%; above 0.999, 99.9%. The per-(cell, stratum) minimum is 0.917 (24 trials, S2/S3), with no pooled cell below 0.958.
- **Secondary.**
  - Allocation (stop_eig vs stop_uniform): 0 to 6.6 shots saved. It is never worse, and the CI excludes 0 in every cell with more than one block in use. The saving is largest at fine tau (4.6-6.6 at tau <= 2^-10 on n >= 12).
  - tau-matched truncation: 0.4-12.7 shots and most of the U-queries.
  - Stopping + D2 vs fixed faithful AWQPE at its own S*: up to 235 shots saved (n = 16). This is decoder plus stopping, not stopping alone.
- **Scope.** Ideal kernel model only; noise is untested (P9). The comparison with AWQPE confounds the decoder with the stopping rule and is reported only as secondary.


## P8: Mode A, tolerance success vs budget (2026-09-28), a re-analysis of the frozen P5 HELD-OUT TEST (secondary)
Script: `research/analysis/scripts/summarize_p8_modeA.py`. Table: `research/analysis/tables/p8_modeA_p5test_tolerance.csv`. No new data; the P5 primary family (tau = 2^-n) is unchanged.

- **eig_cell vs uniform allocation at tau in {2^-3, 2^-(n/2), 2^-n}** (paired, equal cell weight, phase-cluster CI).
  - Every one of the 27 (n, tau, decoder) combinations is positive with a CI excluding 0.
  - The gain grows as tau tightens: +0.1 to +1.7 points at 2^-3, +1.3 to +4.2 at 2^-(n/2), and +2.4 to +7.3 at 2^-n.
  - The largest gains are for faithful AWQPE at eps_safe (n = 16, tau = 2^-16: 82.4% -> 89.6%).
- **Coarse tolerance does not remove the faithful-decoder gap.** At tau = 2^-3, n = 8, AWQPE@0.9 reaches 95.1% under uniform allocation vs 98.8% for D2.
  - When the faithful decoder fails at low budget, it often fails by more than 1/8 of a turn, not by a last-bit rounding error.
- **Consistent with the P5 conclusion.** The information-gain allocation helps at every precision tested, and helps most where the precision target is fine.


## P9: Noise (analytic channels), DEV (2026-09-28) -- PRELIMINARY / DEV
Run: `research/results/p9_noise_dev/20260927T221616Z` (D-030). Tables: `research/analysis/tables/p9_dev_*.csv`.

These are the analytic channels of model/noise.py, not the published paper's noise models, which are still unverified.

- **Faithful AWQPE degrades first.** At S = 16 per block, AWQPE eps_safe success at 2^-n falls from 0.91-0.94 (ideal) to 0.54-0.82 under strong jitter (sigma 0.04). Noise-aware D2 stays at 0.93-0.98.
- **Modelling the noise matters mostly under jitter and heavy depolarisation.** The ideal-likelihood D2 drops to 0.68-0.86 at jt04, against 0.93-0.98 noise-aware. Readout and weak depolarisation cost the misspecified decoder little.
- **Per-query depolarisation at gamma = 1e-4 destroys n = 16.** The last block sees lambda ~ 1. Every decoder fails (0.15-0.31 at S = 16; 0.19-0.63 at S = 64), as the exponential U-cost of low-order blocks implies.
- **Stopping coverage under misspecification.**
  - With the ideal-likelihood posterior, coverage at tau = 2^-n falls to 0.60-0.79 at jt04, 0.15 at dp4 (n = 16) and 0.78 under the combined setting (n = 16).
  - The noise-aware posterior holds 0.93-0.98 in most settings, but not at dp4 on n = 16 (0.82, 20% of trials capped without stopping).
  - The overconfident, misspecified stop spends fewer shots, e.g. 34 vs 44 at jt04, n = 16.
- **Design consequence (D-032).** The primary endpoint moves to S = 16 (S = 64 is at ceiling), and F3 (stopping coverage) is added. The test is run once.


## P7: Unified shots + overlap + stop controller, DEV (2026-09-28) -- PRELIMINARY / DEV
Run: `research/results/p7_unified_dev/20260927T222006Z` (D-031). Tables: `research/analysis/tables/p7_dev_*.csv`. Ideal kernel model, D2 decoder, alpha = 0.05.

- **Unified vs information-gain shots + stop (same stopping rule; overlap is the only difference):**
  - Savings of 0.05 to 1.6 shots (0.5-7.5%), largest at tau = 2^-n on n = 16 (bridge 21.7 -> 20.1, ext 21.7 -> 20.1).
  - 8/12 primary cells are positive on dev. The exceptions are the coarse-tau bridge cells and ext on [4,4] at tau = 2^-4.
  - Coverage is unchanged (0.97-1.00).
- **Overlap use.** The controller spends 0.1-0.95 overlap batches per trial (of at most 2). It uses more at fine tau and on n = 16.
- **U-queries.**
  - Bridge blocks cost more U than the shots they displace (e.g. +7.3k on n = 16, i.e. 2.4%).
  - ext costs slightly more U at coarse tau and saves 18k (6%) at tau = 2^-16 on n = 16.
- **Unified vs uniform + stop:** 1.5-5.9 shots saved in every cell. Most of this comes from information-gain allocation; overlap adds a smaller, separate increment.
- **Interpretation (dev only).** Overlap still adds information once allocation and stopping are adaptive, but its marginal value is small, about the size of one batch at the finest tolerance.


## P9: Noise (analytic channels), HELD-OUT TEST (2026-09-28)
Run: `research/results/p9_noise_test/20260927T222137Z` (frozen under D-032, config_hash bc00d4a31d44329d, run once): 198/198 shards, 60 phase clusters x 4 replicates per partition. Tables: `research/analysis/tables/p9_test_*.csv`.

These are the analytic Dirichlet-level channels, not the published paper's noise models (unverified).

**Primary family** (36 cells, Holm; S = 16 per block; success = error <= 2^-n; settings ro03, dp5, jt02, comb):
- **F1, noise-aware D2 vs faithful AWQPE eps_safe: 12/12 significant.** +6.7 to +20.4 points, the largest being combined noise on n = 16 (97.9% vs 77.5%). All Holm p <= 0.016.
- **F2, noise-aware vs ideal-likelihood D2: 2/12 significant.** Both are the combined setting: +5.0 on n = 12 and +10.4 on n = 16. Under a single weak or moderate channel, a decoder that ignores the noise loses little. In one cell (ro03, n = 16) the difference is -1.25 [-2.9, 0].
- **F3, stopping coverage at tau = 2^-n, noise-aware vs ideal posterior: 5/12 significant.**
  - comb n = 12: +6.3 (0.958 vs 0.896);
  - comb n = 16: +22.1 (0.983 vs 0.762);
  - jt02 n = 12: +6.7;
  - jt02 n = 16: +7.1;
  - dp5 n = 16: +5.4.
  - The misspecified stop falls below 0.95 in 6/12 primary cells. The noise-aware stop falls below 0.95 in none (minimum 0.950).

**Secondary (descriptive).**
- **Strong jitter (sigma 0.04).**
  - The misspecified stop covers 0.867 / 0.725 / 0.533 on n = 8 / 12 / 16. The noise-aware stop covers 0.971 / 0.975 / 0.958, at a cost of 22-42% more shots.
  - Fixed S = 16 success is 0.58-0.79 for AWQPE eps_safe vs 0.94-0.97 for noise-aware D2.
- **Per-query depolarisation gamma = 1e-4 on n = 16.** The last block is essentially white noise. Every decoder fails (0.13-0.39). The noise-aware stop reaches only 0.829 coverage after 685 shots, because many trials hit the cap; the misspecified stop reaches 0.233 coverage after 50 shots. Exponentially costly low-order blocks set a hard precision ceiling under per-query noise.
- **Readout (1-5%).** Mild for every decoder. The misspecified stop dips to 0.92-0.96 at 5%.

**Conclusions.**
1. Under noise, a likelihood decoder that includes the channel beats faithful AWQPE at fixed shots in every tested cell.
2. The value of modelling the noise shows up mainly in the calibration of stopping decisions, not in point accuracy. An ideal-model posterior becomes overconfident and stops early with under-coverage; the noise-aware posterior keeps nominal coverage by spending more shots.


## P7: Unified shots + overlap + stop controller, HELD-OUT TEST (2026-09-28)
Run: `research/results/p7_unified_test/20260927T222810Z` (frozen under D-033, config_hash c861cebca3de3036, run once): 30/30 shards, 80 phase clusters x 4 replicates per partition. Tables: `research/analysis/tables/p7_test_*.csv`. Ideal kernel model, D2, alpha = 0.05.

**Primary family** (unified_<mechanism> vs stop_eig: the same allocation signal and stopping rule, with overlap as the only difference; shots saved per trial; Holm over 12):

| partition | tau | mechanism | stop_eig shots | unified shots | saved [95% CI] | U change (ref - arm) | coverage | Holm p |
|---|---|---|---|---|---|---|---|---|
| [4,4] | 2^-4 | bridge | 8.90 | 8.89 | 0.01 [-0.06, 0.10] | -52 | 0.991 | 1.0 (no) |
| [4,4] | 2^-4 | ext | 8.90 | 8.78 | 0.13 [0.05, 0.20] | -10 | 0.994 | 0.025 |
| [4,4] | 2^-8 | bridge | 10.41 | 9.88 | 0.54 [0.29, 0.80] | -133 | 0.988 | <1e-3 |
| [4,4] | 2^-8 | ext | 10.41 | 9.73 | 0.69 [0.46, 0.94] | -3 | 0.994 | <1e-3 |
| [4,4,4] | 2^-6 | bridge | 13.29 | 13.00 | 0.29 [0.08, 0.55] | -107 | 0.994 | 0.046 |
| [4,4,4] | 2^-6 | ext | 13.29 | 12.95 | 0.34 [0.13, 0.60] | -18 | 1.000 | 0.008 |
| [4,4,4] | 2^-12 | bridge | 15.63 | 14.66 | 0.96 [0.61, 1.36] | -1.6k | 0.984 | <1e-3 |
| [4,4,4] | 2^-12 | ext | 15.63 | 14.66 | 0.96 [0.64, 1.33] | +144 | 0.988 | <1e-3 |
| [4,4,4,4] | 2^-8 | bridge | 18.10 | 17.84 | 0.26 [0.08, 0.48] | -1.8k | 0.991 | 0.046 |
| [4,4,4,4] | 2^-8 | ext | 18.10 | 17.69 | 0.41 [0.21, 0.63] | -102 | 0.991 | <1e-3 |
| [4,4,4,4] | 2^-16 | bridge | 20.75 | 19.40 | 1.35 [0.93, 1.81] | -12.3k | 0.969 | <1e-3 |
| [4,4,4,4] | 2^-16 | ext | 20.75 | 19.44 | 1.31 [0.98, 1.71] | +7.3k | 0.972 | <1e-3 |

- **11/12 cells positive** (shots saved after Holm, and coverage >= 0.95). The savings are small: 0.1-6.5% of shots, largest at the finest tolerance.
- **U-queries.**
  - Bridge blocks cost more U than the shots they replace in every cell: +0.7% to +12%.
  - ext is roughly U-neutral (-2.6% to +0.9%). It saves U at the finest tolerances (0.8% at 2^-12 on n = 12, 2.6% at 2^-16 on n = 16).
  - With U as the cost, the ext variant is the one to prefer.
- **Overlap use.** Overlap is used in 13-60% of trials, most often at fine tau (about 0.8 batches per trial at 2^-16).
- **Coverage.** Stratum coverage stays at 0.97-0.995 for all arms. The unified arms are not worse on the S2 boundary stratum (0.990-0.992 vs 0.982 for stop_eig).
- **The full adaptive stack vs uniform + stop** (secondary):
  - 0.1-5.6 shots saved, e.g. 24.95 -> 19.40 shots at 2^-16 on n = 16.
  - Decomposition at 2^-16 on n = 16: allocation (stop_eig vs uniform) gives 4.2 shots; overlap adds 1.3.

**Interpretation.** Composed with information-gain allocation and credible stopping, adaptive overlap still adds a reliable but small improvement. The overlap result is thus positive at every precision level tested, but it is secondary to allocation and stopping in magnitude.


## P10b: Aer circuit-level noise vs the analytic channels (2026-09-28) -- VALIDATION
Run: `research/results/p10b_aer_noise/20260927T222838Z` (D-034): 9/9 shards, 6 dev phases.

- **Readout: exact agreement.** 24 GOF tests (100k shots each, p in {0.01, 0.05}, blocks (0,3), (2,4)). Only 1 has p < 0.05 (minimum 0.023), as expected by chance. Max TV is 0.004.
- **Jitter: agreement.** Aer exact probabilities averaged over 2000 Gaussian offsets vs the analytic Fejer damping: max |z| over all bins is 2.92 (median of the per-test maxima 1.04; 24 tests of 8-16 bins). Max TV is 0.019, which is Monte Carlo error.
- **Depolarisation: the analytic global-white-noise form is only an approximation of gate-level noise.** The circuits used repeated controlled-U gates, each followed by a two-qubit depolarising error.
  - **Shape.** The best-fitting global form (1 - lam) p + lam / M leaves 43-46% of the circuit's deviation from the ideal distribution unexplained (mean fit TV / noise TV). Local errors dephase individual controls instead of mixing uniformly over outcomes.
  - **Scaling.** The fitted lam grows with block cost roughly as the analytic law predicts (lam = 1 - exp(-c q) fits with R^2 0.94-0.96; c / p_g = 0.45-0.48). It is better described by the block's largest power 2^(k+m-1) (R^2 0.96-0.975).
    - Blocks with the same largest power but different q have lam within 6% of each other; e.g. (k,m) = (3,2), q = 24 and (1,4), q = 30 give 0.0175 vs 0.0179, where the total-q law predicts a 25% difference.
- **Consequence for P9.**
  - The readout and jitter results transfer directly to circuit-level noise of those types.
  - The per-query depolarisation results are for a stylised channel. The qualitative conclusions (low-order blocks become exponentially noisier with k; a misspecified posterior under-covers where a noise-aware one does not) rest on features the circuit noise shares.
  - The exact numbers under depolarisation should not be read as circuit-level predictions.
- **GPU benchmark.** Not run. The circuits here are 3-7 qubits, where CPU Aer is fast. GPU Aer would need installing qiskit-aer-gpu in WSL (Linux-only; Blackwell support uncertain). That software install was deferred rather than done unattended.


## P6 follow-up: why extended-decoder overlap rescue declines at n = 16 (2026-09-28) -- post hoc, descriptive, HELD-OUT TEST data
Script: `research/analysis/scripts/p6_ext_decline.py`. Table: `research/analysis/tables/p6_test_ext_decline.csv`. Variant ext_v1_gated_A2 with awqpe_ext; failures of the P5-eig baseline; practical overlap arm. This analysis is post hoc and enters no primary family.

- **The decline is not in the decoder-limited class.** Overlap rescues 85% / 65% / 69% of decoder-limited failures at n = 8 / 12 / 16. The decoder-limited share of failures is stable (18% / 12% / 19%). The decline is entirely in the shot-fixable class: 56% / 38% / 12%.
- **Not a final-bit effect.** At n = 16, 86% of shot-fixable failures are higher-order errors (more than 16 LSB). This refutes the "lowest block" guess.
- **Mechanism: placement, not efficacy.**
  - Each failure was assigned the responsible boundary j* (the boundary whose upper-chunk LSB scale matches the error).
  - When the controller put overlap at j*, it rescued 93-98% (n = 8), 93-100% (n = 12) and 91% (n = 16) of those failures. When it did not, it rescued at most 29%.
  - Placement at j* falls steeply with the number of chunks below the boundary:
    - boundary 0: 32% (n = 8), 8% (n = 12), 0% (n = 16);
    - boundary 1: 64%, 45%, 0%;
    - the last boundary: 94%, 86%, 29%.
- **Cause.** The gated trigger, like the awqpe_ext substitution rule it guards, fires at boundary j only when ALL lower chunks j+1..B decode to exactly 10...0 (triggers.py). On [4,4,4,4] that is 12 exact bits for boundary 0. Finite-shot failures at upper boundaries almost never present that pattern, so the extended rule cannot act on them.
- **Implication.** The n = 16 decline is a structural property of an extension that keeps faithful AWQPE's whole-lower-part semantics, not a failure of overlap as information: D2 overlap rescue does not decline with n.
  - A boundary-local extended rule (for example, checking only chunk j+1) might remove it. That would be a new decoder, needing its own dev/test cycle; none was run.


## P10a follow-up: Aer-vs-kernel end-to-end sign pattern, replication (2026-09-28) -- VALIDATION
Replication run: `research/results/p10a_replication/20260927T223846Z` (D-035, new seed, 26/26 shards).

- **Original post hoc signal** (phase-cluster paired, 72 clusters): Aer counts decoded better than kernel counts for AWQPE@0.9, +2.4 pts, p = 0.007. For eps_safe and D2 the difference was +1.2 to +1.4, p about 0.055.
- **High-power distribution check on the same blocks** (200k Aer shots per block, 180 blocks): no mismatch. The KS test of GOF p-values gives 0.22, mean TV 0.001, and the top-bin probability difference is -0.00004 +/- 0.0008.
- **Replication (fresh phases and shots): NOT replicated.** AWQPE@0.9 is -1.9 pts, CI [-3.8, -0.05], p = 0.064, the opposite sign. eps_safe -0.6 (p = 0.47), D2 -0.2 (p = 0.83).
- **Pooled over both runs** (132 independent phase clusters):
  - AWQPE@0.9: +0.4 [-1.0, 1.8], p = 0.59;
  - eps_safe: +0.5 [-0.5, 1.5];
  - D2: +0.5 [-0.3, 1.4].
  - There is no evidence of an end-to-end difference between Aer and kernel sampling. The original pattern is recorded as a chance finding.
- **Caveat.** The two runs differ by more than their individual CIs suggest (about 4.5 pts for AWQPE@0.9). Single-run phase-cluster CIs for this small-sample 4-shot comparison may be optimistic, so they should not be used alone to claim sampler differences.


## Clarification to the P6 n = 16 follow-up (2026-09-28): a conditioning caveat (the earlier entry is unchanged)
The follow-up above reports 91-100% rescue "when the controller put overlap at j*".

**The rate is conditional.** In the analysed variant (ext_v1_gated_A2 with awqpe_ext), the trigger (`lowerhalf_mask`) and the decoder's substitution rule (`awqpe_ext_decode`) share the same predicate: the corrected lower part equals 10...0. Placement at j* therefore coincides with exactly the situations in which the decoder can use the widened block.

**What the rate does and does not show.**
- It is a rescue rate *conditional on that predicate*.
- It does not show that overlap placed at j* by some other rule would be used, or would help, under the current decoder.
- The "placement, not efficacy" wording should be read with this qualification.

**Consequence.** A boundary-local trigger for D1-type decoding needs a matching boundary-local decoder rule, as set out in docs/BLAO_DESIGN.md. For D2 the caveat does not apply, because the likelihood uses every block.


## BLAO V0-V7: deterministic validation of the boundary-local decoder awqpe_bl (2026-09-30 to 2026-10-03) -- VALIDATION
Record: docs/BLAO_VALIDATION.md; checkpoint commit 3372b19.
- **V0** (mode "ext" equals the frozen awqpe_ext): 478,320 decodes, 0 differences.
- **V1** (no O-ext shots equals faithful AWQPE): 320,000 decodes, 0 differences.
- **V2** (in the limit, every awqpe_ext substitution is an awqpe_bl substitution): 334,080 substitutions, 0 missed. The finite-shot discrepancy set was enumerated exhaustively: a flagged non-final chunk j+1 with t2 = 8 and t1 in {11..15}.
- **V3/V4** (limit failure set; tie, dyadic and generic grids): 0 violations and 0 new failures. In the limit both decoders are always correct, so any benefit is a finite-shot effect only.
- **V5** (locality): 252,000 decisions, 0 changes. **V6** (special-chunk interaction): 0 worse than awqpe_ext.
- **V7** (exact finite-shot rescue/harm map, S in {4, 8, 16}): integrated R >= H in all 18 cells, smallest margin +0.0143. Harm locally exceeds rescue in two r_j bands, [0.19, 0.28] and >= 0.66. These are finite-shot effects, not counterexamples.

## BLAO stochastic pilot (2026-10-03) -- PILOT / INSTRUMENTATION (non-inferential)
Record: docs/BLAO_PILOT.md; commit 7ab902c; run research/results/blao_pilot/20261003T142606Z (seed 20261010, 24 clusters x 3 replicates, 12 arms).
- **Purpose:** feasibility, instrumentation, the score non-degeneracy gate, and pool sizing (pilot variance only).
- **Gate:** BL-1, BL-2 and BL-3 scores are non-degenerate. BL-2 fired at 100% of eligible decisions with median P_up 0.485, so the tau2 = 0.25 trigger is effectively non-selective at S0 = 4. It was not tuned and BL-2 stays exploratory.
- **Sizing (D-036/D-037):** equal-cell-weight, delta_B = 1 pp, pilot cluster SDs 0.2643 / 0.4134, giving 6,515 clusters per cell. The pilot effect was not used.
- No pilot statistic is evidence.

## BLAO dev run (2026-10-04) and D-040 analysis correction (2026-10-05) -- PRELIMINARY / DEV
Run: research/results/blao_dev/20261004T104509Z, from commit 65ef9bc. 1,086/1,086 shards and 39,090 trials (6,515 clusters x 3 replicates per cell, n = 12 [4,4,4] and n = 16 [4,4,4,4]), seed 20261011. Both pre-selected verification shards were bit-identical to the frozen P6 path. Raw-run fingerprint 30514d30...599a.
- **D-040.** The first analysis keyed D3 first decisions by the shard-local trial index, so only 36 decisions per cell survived. That output is quarantined as research/analysis/tables/blao_dev_summary_v1_INVALID_D040.json. The corrected analysis is research/analysis/tables/blao_dev_summary_v2_D040.json, from the unchanged shards.
- **D3 (Track-A novelty; A1 with a percentile cluster-bootstrap 95% CI):**
  - ext n12: 0.99662 [0.99566, 0.99751]; n16: 0.99462 [0.99351, 0.99567]. **Null rule satisfied in both cells**, so ext records a Track-A null and does not proceed.
  - bridge n12: 0.94878 [0.94513, 0.95223]; n16: 0.91178 [0.90747, 0.91610]. **Fails in both cells**, so the full bridge comparison was opened.
- **Track A, bridge (BL-3 vs F, D2 exact numerator, equal U; dev diagnostic):**
  - Primary bracket: Delta = -0.0128 pts, 95% CI [-0.064, +0.041], 90% CI [-0.056, +0.033], 107 discordant of 39,090, Holm p = 1.0 (family {ext, bridge}, m = 2).
  - Sensitivity bracket: +0.0333 pts [-0.010, +0.077], Holm p = 0.17.
  - The 90% upper bound is below delta_A = 0.25 pts, so this is a dev-stage stop under r3.1 §8: **boundary-local placement shows no practically meaningful advantage over global-EIG placement.** C-A is not run.
- **Track B, B1 (awqpe_bl vs awqpe_ext on identical F-ext trajectories; PRELIMINARY):**
  - eps 0.9: P(ext exact) 0.61898, P(bl exact) 0.80936, Delta +19.038 pts, 95% CI [18.573, 19.506]; 7,681 rescues, 239 harms.
  - eps_safe: 0.61898 -> 0.80947, +19.048 [18.583, 19.517]; 7,685 rescues, 239 harms.
  - Per cell: n12 +15.83 pts; n16 +22.25 / +22.27 pts.
  - **This is a dev result only. The confirmatory test is C-B on the fresh test pool (D-041).**
- **V7 band localisation (descriptive).** Of the 239 harms, 34 fall in the low band [0.19, 0.28] and 6 in the high band (>= 0.66); 199 fall outside both. The V7 bands do not explain most harms. Rescues: 163 / 32 / 7,486 (eps 0.9).
- **D4/D6 diagnostics** (research/analysis/tables/blao_dev_D4_*.csv, blao_dev_D6_*.csv; descriptive):
  - Overlap budget exhaustion for F-ext: 27% at n12, 52% at n16.
  - B1 gains are largest in S2_boundary (+27.0 / +36.3 pts at n12 / n16) and smallest in S1_final_half (+7.6 / +11.8).
  - The V2 finite-shot discrepancy set did not occur (0 trial-boundaries).
- **Scope of the preliminary Track-B result:** it is conditional on the frozen F-ext placement at S0 = 4, r = 2, A = 2, width 4, n in {12, 16}.

## P5 erratum: decision-analysis "error reduction per extra shot" (2026-10-05, D-042) -- ANALYSIS CORRECTION
- summarize_p5.py grouped the decision analysis by a shard-local trial index, which merged trials across phase-chunk shards. The key is now (widths, S0, r, dS, phase_id, replicate_id).
- Re-run on the unchanged P5 raw runs: p5_test_primary, final_summary and regimes are byte-identical, so **the P5 primary results are unchanged**.
- **Test (held-out) figures above are unchanged** (max |change| 1.8e-15): eig_cell 8.5-9.6, uniform 7.0-8.3 LSB per shot.
- **Dev figures change by at most 0.09 LSB per shot.** Corrected dev values: eig_cell 8.67-9.11 (awqpe, eps_safe, D2: 8.67 / 9.11 / 9.00) and uniform 7.14-8.02.
  - Note: the dev entry's earlier text ("about 9.0-9.4 ... 7.5-8.2") already differed from the committed dev table (8.73-9.16 / 7.23-7.95) before this fix.
- A separate, pre-existing observation: re-running summarize_p5 reproduces the committed p5_dev_primary.csv point estimates exactly, but not its bootstrap CI bounds and sign-flip p-values, which differ by up to about 0.0005 in proportion (0.05 pts) and 0.001 in p. The committed dev table was evidently produced with different resampling settings. It is dev-only and not corrected; the held-out p5_test tables reproduce byte-identically.


## BLAO C-B confirmatory test (2026-10-05/06, D-041, D-043) -- CONFIRMATORY (held-out, single look)
Run research/results/blao_test/20261005T172441Z (split test, seed 20261012, launched from 8f4976f with code frozen at 9cfbe50, config hash 219b67202defc558).
- 1,086/1,086 shards, 0 failed, 39,090 trials (6,515 clusters x 3 replicates per cell). All trials are valid; there are no exclusions.
- Pre-launch frozen-P6 bit-identity: w4-4-4_c0074 PASS, w4-4-4-4_c0182 PASS.
- Raw-run fingerprint 56c78c0c...f7fe (unchanged by the analysis). Output research/analysis/tables/blao_test_CB_confirmatory_D041.json, sha256 7da95f7e...2308. Analysis sha256 5e82042c...4825.

| eps | P(ext exact) | P(bl exact) | Delta (pts) | 95% CI | 90% CI | one-sided p | Holm p | D-041 decision |
|---|---|---|---|---|---|---|---|---|
| 0.9 | 0.62118 | 0.80929 | +18.81 | [18.34, 19.27] | [18.41, 19.20] | 1/20001 = 5.0e-5 | 1.0e-4 | **PASS** |
| eps_safe | 0.62134 | 0.80954 | +18.82 | [18.35, 19.28] | [18.42, 19.21] | 1/20001 = 5.0e-5 | 1.0e-4 | **PASS** |

- **p-value convention (D-043).** No permutation reached the observed statistic (b = 0 of N = 20,000). The frozen output stores b/N = 0. The reported valid Monte Carlo value is (b+1)/(N+1). The decision is unchanged.
- **Rescues / harms:** eps 0.9: 7,608 / 255; eps_safe: 7,612 / 255.
- **Per cell (descriptive):**
  - n12: 0.6592 -> 0.8162, +15.70 pts (3,173 / 105).
  - n16: 0.5832 -> 0.8024, +21.92 pts (4,435 / 150) at eps 0.9; 0.5835 -> 0.8029, +21.94 pts (4,439 / 150) at eps_safe.
- **V7 bands (descriptive):** of the 255 harms, 43 are in the low band, 1 in the high band and 211 elsewhere. The bands do not account for most harms.
- **By stratum (descriptive, eps 0.9):** S1 1,389 / 84, S2 4,080 / 76, S4 2,139 / 95.
- **Agreement with dev (descriptive):** the dev estimates (+19.04 / +19.05) lie inside the confirmatory 95% CIs. The dev result stays recorded separately as preliminary evidence.
- **Scope:** awqpe_bl vs awqpe_ext on the identical frozen F-ext (ext_v1_eig_A2) overlap trajectories, at S0 = dS = 4, r = 2, A = 2, width-4 boundaries and n in {12, 16}, in the ideal Dirichlet-kernel model. This is a decoder comparison given that overlap placement. It is not a test of overlap versus no overlap.
- **Experimental data collection for this research direction is CLOSED (D-043).**


## E1: overlap + awqpe_bl vs equal-or-greater-U shots-only faithful AWQPE (2026-10-07, D-044, D-045) -- CONFIRMATORY (held-out, single look)
Run research/results/blao_e1/20261006T193601Z (split test, seed 20261013, launched from e58779f, config hash 0ae998392538c646).
- 1,086/1,086 shards, 0 failed, 0 retries, 3,057 s on 4 workers. 39,090 trials; **0 exclusions** (every upper-bracket match was reachable). CRN held in every row.
- Pre-launch frozen-path bit-identity (F-ext, G-ext, shots-only path vs P6): w4-4-4_c0428 PASS, w4-4-4-4_c0124 PASS.
- Raw fingerprint bd2eda25...7663. Output research/analysis/tables/blao_e1_confirmatory_D044.json, sha256 99e6d247...cea9. Analysis sha256 c9e939c1...418b.

| eps | P(awqpe_bl, F-ext) | P(faithful AWQPE, shots-only, U >= U(F)) | Delta_E (pts) | 95% CI | 90% CI | p | Holm p | D-044 |
|---|---|---|---|---|---|---|---|---|
| 0.9 | 0.8061 | 0.6639 | **+14.22** | [13.72, 14.72] | [13.80, 14.64] | 1/20001 = 5.0e-5 | 1.0e-4 | **PASS** |
| eps_safe | 0.8064 | 0.7041 | **+10.23** | [9.77, 10.68] | [9.85, 10.60] | 5.0e-5 | 1.0e-4 | **PASS** |

- **Comparator U.** The shots-only comparator had on average 1.199x the U-queries of F-ext. The equal-U bracket favours the comparator.
- **Per cell (Delta_E):**
  - eps 0.9: n12 +13.37, n16 +15.07.
  - eps_safe: n12 +10.12, n16 +10.34.
- **Rescues / harms vs shots-only:** eps 0.9: 7,044 / 1,486; eps_safe: 5,565 / 1,567.
- **Descriptive arms (eps 0.9):**
  - awqpe_ext on F-ext: 0.620.
  - G-ext (gated) + awqpe_ext: 0.698, against its own shots-only match at 0.650.
  - D2: on F-ext 0.782; on shots-only (U >= U(F)) 0.780; on G-ext 0.773.
- **Descriptive strata (eps 0.9, bl vs shots):** S1 0.605 vs 0.560; S2 0.898 vs 0.593; S4 0.915 vs 0.840.
- **Interpretation (D-044 rule):** PASS at both eps. At equal-or-greater quantum cost, overlap placed by the frozen global-EIG controller and decoded by the boundary-local rule beats spending that cost on extra shots decoded by faithful AWQPE. The effect is +14.2 pts at eps 0.9 and +10.2 at eps_safe; the scope is the same as C-B.

## Exploratory: awqpe_bl vs D2 on the identical C-B F-ext trajectories (2026-10-07) -- DESCRIPTIVE, existing C-B data only
Script research/analysis/scripts/explore_cb_d2_vs_bl.py; output research/analysis/tables/cb_d2_vs_bl_EXPLORATORY.json (sha256 4a684871...5e79). The C-B fingerprint is unchanged.
- eps 0.9: P(bl) 0.8093 vs P(D2) 0.7773, Delta +3.20 pts [2.62, 3.77]. bl right / D2 wrong: 4,473; D2 right / bl wrong: 3,222.
- eps_safe: +3.23 pts [2.65, 3.79].
- Per cell: n12 0.816 vs 0.804; n16 0.802 vs 0.751.
- **Caveat.** D2 here is the frozen grid-MAP point decoder: argmax of the posterior on a 2^(n+refine) grid, then rounding. It is not a numerator-MAP rule, which maximises the posterior mass of each n-bit numerator. "awqpe_bl beats the likelihood decoder" holds only for this D2 variant, on the exact metric. It is descriptive, with no confirmatory status.


## Provenance note (2026-10-07): P10b and P10a-replication figures recomputed from frozen runs (analysis-only)
Committed summaries now exist (see the docs/FREEZE_MANIFEST.md addendum). Corrections to the earlier P10 entries, which stay unchanged above:
- **P10b jitter max TV** is 0.0185; "0.019" was rounded up.
- **P10b depolarisation fit R^2 values** (0.94-0.975) cannot be reproduced from the frozen run with a stated method. The recomputed values are 0.82-0.86, and the original fitting method was not recorded.
- **P10a pooled analysis** covers 144 clusters, not 132: awqpe +0.25 [-1.06, 1.60], p 0.73.
- **The "200k-shot high-power check"** is not in any frozen artefact and is UNAVAILABLE.
- No conclusion changes.

## 2026-10-22: Stage 2 overlap development study (D-060). DEV ONLY; exploratory
- Equal cost: fixed overlap ties informed shot allocation under trellis decoding (-0.5 to +1.0 pts, 15 ideal cells, m = 2-6, n <= 40). Overlap beats round-robin shots (+2.3 to +8.2 pts lower bracket at m = 2, growing with n). Decoder gains dominate (trellis - awqpe_bl up to +60 pts). Not confirmatory; see docs/STAGE2_REPORT.md.

## 2026-10-23: Stage 3 confirmatory test (D-061). CONFIRMATORY
- Trellis cell-MAP beats awqpe_bl (identical overlap data) by +1.97 / +5.10 / +8.80 pts and faithful AWQPE (identical shots data) by +16.1 / +24.2 / +33.9 (eps 0.9) and +11.5 / +16.7 / +23.7 (eps_safe) pts at n = 12 / 24 / 40 ([4]^B, 3,000 clusters per cell). 9/9 tests PASS (Holm). Overlap vs shots (secondary, descriptive): no advantage at equal cost against informed allocation; advantage only against round-robin. docs/STAGE3_REPORT.md.

## 2026-11-28: D-069 (response to the internal review). CONFIRMATORY (Part Q) and VALIDATION (Parts V, X)
- Part Q, equal-U windowless baselines, single look (seed 20261201): windowed + trellis beats RPE by +3.6 to +6.0 pts (3/3), and trails IQPE (8-shot majority, feedback) by 3.5 to 9.7 pts and textbook QPE (mode of 8 runs) by 5.3 to 12.1 pts (3/3 each), n = 12-40.

## 2026-12-01: D-069 Part W, truncation check on Test 2's width cells (VALIDATION)
Run research/results/d069_trunc_w/20261130T194521Z (40/40 shards; replay gate passed against D-063 run 20261025T065202Z; fingerprint 98f30fcf...5eea58). D = 16 vs D = 20 on 1,000 held-out clusters per cell: [2]^20 (n = 40) 0 of 2,000 decodes differ; [6]^6 (n = 36) 4 of 2,000 differ (all on EXT), success +0.19 pts [-0.19, 0.57] at D = 20. Test 2 decisions unaffected. Summary research/analysis/tables/d069_trunc_w_VALID.json.
