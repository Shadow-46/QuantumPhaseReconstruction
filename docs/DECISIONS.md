# Decisions log

Entries are append-only. A decision that changes later gets a new entry that references the old one; the old entry is not edited.

---

### D-001 (2026-09-27): Separate branch, worktree and package
- **Decision.**
  - New branch `research/awqpe-unified-adaptive`, created from tag `paper-a-v1.0-frozen` (90bc134).
  - It is checked out as a git worktree at `../QPR-awqpe`, because the main checkout holds uncommitted Paper A/B edits.
  - All new code lives in `research/awqpe/`.
  - Old modules are never edited.
- **Why.** This preserves the frozen Paper A and keeps the user's in-progress manuscript edits untouched.
- **Rejected.** Putting new folders at the repo root: `experiments/` would collide with `Experiments/` on case-insensitive Windows.

### D-002 (2026-09-27): Separate environment `.venv-awqpe`
- **Decision.**
  - Create a Windows venv from Python 3.14 with the Paper A pins (qiskit 2.4.1, qiskit-aer 0.17.2, numpy 2.4.6, scipy 1.17.1, pandas 3.0.3, matplotlib 3.11.0), plus pyarrow 25.0.1, PyYAML 6.0.3 and pytest 9.1.1.
  - Pin these in `research/requirements-awqpe.txt`.
- **Why.** The repository `.venv` is a WSL venv without Aer. `C:\Python314` is Paper A's reproducibility environment and must not change.

### D-003 (2026-09-27): Kernel implemented in Fejér form
- **Decision.** Evaluate K_M(θ) = M⁻² Σ_{|d|<M} (M−|d|) cos(2πdθ).
- **Why.**
  - It is algebraically identical to the paper's sin² ratio: the tests find agreement to 1e-13, and agreement with the Qiskit statevector to 7e-15.
  - It has no removable singularity.
  - It gives exact K′ and K″ for Fisher information.
  - Gaussian phase jitter becomes an exact per-frequency damping.
- **Not an approximation.** No approximation of the paper's model is introduced.

### D-004 (2026-09-27): Interpretations where arXiv v3 is ambiguous
- **(a) Ties** are broken uniformly at random, using U(0, 0.5) jitter drawn from a seeded generator.
- **(b) Eq. 2.1** is silent on non-wrap pairs that contain 0 or n−1. These use the ordinary minimum.
- **(c) Flag indexing.** Algorithm 2 line 17 reads chunk j's flag as `A[j−1]` in 0-indexed Python.
- **(d) Borrow source.** The borrow reads chunk j+1's most-significant bit after chunk j+1's own correction (a verbatim in-place loop).
- **(e) Final block.** If the final block is ambiguous, its flag is set and b_ml stays t1.

### D-005 (2026-09-27): Two decoders as a crossed factor
- **Decision.**
  - D1 = faithful AWQPE (Algorithms 1+2).
  - D2 = grid-likelihood MAP over φ (G = 2^(n+4)) using all counts of all blocks.
  - Every allocation or overlap comparison is reported within each decoder.
- **Why.** Otherwise a gain from better decoding could be attributed to adaptive allocation. D2 is also the principled way to fuse overlapping blocks.
- **Status.** D2 is not AWQPE and is never labelled as such.

### D-006 (2026-09-27): Primary budget = total shots (user decision)
- **Decision.** Total shots is the primary budget. Controlled-U queries, Σ shots·2^k(2^m−1), are always co-reported. Cost-aware policy variants are included.

### D-007 (2026-09-27): Special-chunk ablation decoder
- **Decision.** `awqpe_ablate_special` disables only the S_idx borrow suppression.
- **Why.** It was added to test causally whether the special-chunk rule explains the infinite-shot failures (it does not; see RESULTS_LOG P2a).
- **Status.** Diagnostic only; never called AWQPE.

### D-008 (2026-09-27): Tolerance metric for baseline summaries
- **Decision.** Baseline summaries report P(|φ̂−φ|_circ ≤ 2⁻ⁿ) and exclude stratum S1 from exact-best-n-bit summaries.
- **Why.** In S1 the best n-bit value itself is within 5% of a tie, so "exact" is ill-defined there. Tolerance 2⁻ⁿ accepts either neighbouring grid point.
- **Scope.** The full tolerance study (τ grid) is Phase 8.

### D-009 (2026-09-27): Dev/test split by seed domain
- **Decision.**
  - Phases for tuning come from `split=dev`.
  - Held-out claims come from `split=test`, which is generated from a disjoint seed domain.
  - The paper's example phases (S5) appear only in dev.
- **Rule.** Phases 2–4 are characterisation runs and use dev only. Test is first touched after policy constants are frozen (Phase 5+).

### D-010 (2026-09-27): Independent verification implementation
- **Decision.** `research/awqpe/verification/awqpe_strings.py` is a second, string-based implementation of Algorithms 1–2 with switchable readings of every ambiguity.
- **Status.** Verification only. The faithful baseline (`baseline/awqpe.py`) is unchanged, and no reading is substituted into it.

### D-011 (2026-09-27): Safe-epsilon baseline, a separate labelled condition
- **Rule, fixed a priori with no tuning on any split:**

  ε_safe(partition) = floor_{0.01}(min_j ε*(k_j, m_j)) − 0.02

  where ε*(k, m) = K_M((½ + 2^−(k+1))/M) / K_M((½ − 2^−(k+1))/M), k = bits below boundary j, and m = width of the block above it.
- **Examples.** [4,4] → 0.75; [3,2,3] → 0.60; [2,2,2,2] → 0.35; [6,6] → 0.91.
- **Verification.** Zero infinite-shot failures at ε_safe for all 13 swept partitions (`verify_safe_epsilon.csv`).
- **Usage.** Always reported *alongside* the faithful ε=0.9 condition, never replacing it. Its finite-shot behaviour (more flags from sampling noise) is measured, not assumed.

### D-012 (2026-09-27): Terminology for the ε floor
- **Decision.** Call it a "potential decoder limitation under the arXiv-v3 implementation" until the published version is checked. Do not call it an "AWQPE flaw".

### D-013 (2026-09-27): Circuit-level verification uses explicit controlled matrices
- **Decision.** `general_unitary_block` applies controlled-U^(2^(k+p)) as an explicit (2·dim)×(2·dim) `UnitaryGate` on [control, *targets] rather than `UnitaryGate(U^p).control(1)`.
- **Why.** Identical mathematics, without Qiskit's synthesis of large controlled unitaries: about 70× faster and more accurate (1e-15 against 1e-13).
- **Status.** This is a verification construction. Depth-realistic circuits for noise are a Phase 10 concern.

### D-014 (2026-09-27): Mixture success metrics
- **Decision.** For non-eigenstate inputs, report P(hit a nonzero eigenphase s/r) and P(output = 0) separately.
- **Why.** "Hit any eigenphase" is inflated by the trivial s = 0 component, which the min(t1, t2) rule selects under ties.

### D-015 (2026-09-27): Signal definitions fixed a priori
- **Boundary risk.** Uses a half-width of 0.15 outcome units.
- **Local posterior grid.** 2^(m+6) points, uniform prior on δ_b.
- **Global information gain.** eig_phi and eig_cell are the exact mutual information (bits) of one extra shot, taken from the D2 grid posterior (G = 2^(n+4)).
- **Legacy C_w.** Imported unchanged from the frozen Paper A code.
- **Status.** None of these were tuned.

### D-016 (2026-09-27): P4 analysis plan, declared before the full P4 results were inspected
- **Signal orientation ("higher = more need for shots").** This is fixed in advance:
  - Oriented as-is: ratio, entropy, local_post_sd, chunk_risk, boundary_risk, eig_phi, eig_cell and fisher_phi, i.e. a Fisher-driven allocator gives shots where Fisher information is largest.
  - Negated: c1, margin, p_chunk_correct and legacy_cw.
  - global_risk is trial-level; it is used for stopping, not for choosing a block.
- **Units.** Unit = (trial, block) pair within a decoder and cell (partition, S0, ΔS).
- **Metrics:**
  - Spearman ρ between the oriented signal and Δerr = err0 − err1.
  - AUROC for "fix" (tol0 = False and tol1 = True, τ = 2⁻ⁿ) over all pairs, and within initially failing trials only (the "which block to fix" question).
  - Greedy one-step policy value: P(tol1) when the batch goes to argmax(signal) in each trial, against a random block (mean over blocks) and the oracle-best block.
  - Calibration of p_chunk_correct against t1_correct, in 10 bins.
- **Breakdowns.** By stratum, block position, n and m.
- **Inference.** Phase-cluster bootstrap CIs (1000 resamples) for the policy-value differences.
- **Status.** P4 is dev-split characterisation. Its conclusions choose which signals go into P5; they are not final claims.

### D-017 (2026-09-27): Signals carried into P5 (chosen from P4 evidence)
- **Primary adaptive signal:** eig_cell.
- **Simple comparator:** entropy, representing the interchangeable count/top-two family.
- **Legacy comparator:** C_w.
- **Negative control:** Fisher information. Keep it in P5 to test whether one-step harm persists under multi-step allocation, and because P1-F2 predicts it becomes phase-dependent under noise (P9).
- **Reference arms:** uniform (budget-matched, tuned on dev) and oracle (reference only, `is_oracle=True`).
- **Decoders stay separate arms:** uniform+D1 vs adaptive+D1, and uniform+D2 vs adaptive+D2.
- **Deferred.** The unified {shots, overlap, stop} controller is not built until P5 and P6 show which actions pay.

### D-018 (2026-09-27): P5 design and protocol, declared BEFORE the dev run
- **Budget.** Every trial gets S0 shots per block up front. A further (r−1)·S0·B shots follow in batches of ΔS, one block per decision. The total r·S0·B is identical for every policy.
  - Uniform is round-robin and ends with exactly r·S0 shots per block.
  - Every block owns a pre-generated outcome stream (common random numbers), so policies are paired shot for shot.
- **Factors.**
  - S0 ∈ {2, 4, 8}, r ∈ {2, 4}, ΔS ∈ {1, S0}.
  - Partitions [4,4], [3,2,3], [2,2,2,2], [4,4,4], [3,3,3,3] and [4,4,4,4] (n = 8, 12, 16).
  - Decoder is a crossed factor: every trajectory is scored under AWQPE ε=0.9, AWQPE ε_safe and D2.
- **ΔS = 4·S0 is dropped.** With r ∈ {2, 4} the extra budget per block is only S0 or 3·S0, so ΔS = 4·S0 allows at most (r−1)·B/4 decisions, often zero or one. That is not a sequential policy.
- **Policies.** uniform, eig_cell (primary), entropy, ratio, legacy_cw, fisher (negative control) and random.
  - greedy_oracle[decoder] is a myopic one-step oracle that uses realized counterfactuals. It is an analysis reference, tagged is_oracle.
- **Fixed constants, not tuned.**
  - EIG support: posterior tail 1e-6, at most 8192 grid points. The dropped mass is checked on dev.
  - Likelihood grid refine: 3 for n = 8 and 12, 2 for n = 16.
  - Tie-breaking uses a seeded random choice.
- **What dev may decide.** Only:
  1. feasibility (cells whose runtime is prohibitive may be removed from the test grid, with the reason logged);
  2. test sample size (phases per stratum and replicates), from dev variance;
  3. confirmation that EIG support truncation is negligible.

  No policy, signal, threshold or ΔS is chosen from dev accuracy. Both ΔS values stay as factors in test.
- **Test (held-out split). The primary family is 3 comparisons: eig_cell vs uniform within each decoder.**
  - Endpoint: final P(|φ̂−φ| ≤ 2⁻ⁿ), with equal weight on every test cell.
  - Paired difference per phase, averaged over cells and replicates. The CI is a phase-cluster bootstrap (2000 resamples).
  - The p-value is a two-sided sign-flip permutation test on per-phase mean differences, with Holm correction across the 3 decoders.
  - TOST margin ±1 percentage point for "no difference".
- **Secondary** (reported, no multiplicity claims):
  - every other policy vs uniform;
  - regimes: stratum, n, partition, S0, r, ΔS and decoder-limited status;
  - efficiency (adaptive − uniform)/(oracle − uniform);
  - RMSE, median error and exact-n-bit rate;
  - U-queries and the shot distribution;
  - decision analysis: chose-best rate, regret, and the Spearman correlation of signal vs realized gain.
- **Decoder-limited trials** (the decoder fails even in the infinite-shot limit) are labelled `limit_correct = False` and analysed separately from shot-fixable trials.

### D-019 (2026-09-27): P5 configuration FROZEN for the held-out test
- **Test config.** `research/configs/p5_adaptive_test.yaml`
  - sha256 b4494f0b…331f7d
  - resolved config_hash 55b4a056e37c1ac1
- **Code at freeze.**
  - `allocation/policies.py` sha256 19de6cff…c04b
  - `run_adaptive_shots.py` sha256 2063f512…2a59f
  - `summarize_p5.py` sha256 7f5cfbb8…01cc
  - The commit that contains this entry is the freeze commit.
- **Identical to dev** (D-018 grid) except `split: test`, the experiment id, the status text, and removal of the pilot overrides. The test split draws phases from a disjoint seed domain and excludes the paper's example phases.
- **What dev decided (only what D-018 allows):**
  1. Feasibility: the whole grid ran in about 2 h on dev, so no cell is dropped.
  2. Sample size: kept at 8 phases per stratum × 5 replicates. Dev phase-cluster 95% CIs on the primary differences were about ±0.5 points, adequate to detect effects of ~1 point.
  3. EIG support truncation: fixed at tail 1e-6 with at most 8192 points, unchanged.
- **Not chosen from dev accuracy:** no policy, signal, ΔS or constant. Both ΔS values remain factors.
- **Analysis addition before test** (descriptive; not part of the primary family): the decision table gains `p_chose_best_when_informative`, the chose-best rate restricted to decisions where some block's next batch changes tolerance success or error. Without it the unconditional rate is dominated by ties.
- **Primary family unchanged from D-018:** eig_cell vs uniform within each decoder, with Holm across the 3 decoders.

### D-020 (2026-09-27): Phase 6 design; P5 artefacts frozen
- **P5 frozen.** P5 is frozen at commit 6fd3a1d with config hash 55b4a056e37c1ac1. P6 code, configs and results are new files: `run_adaptive_overlap.py`, `overlap/`, `decode/awqpe_overlap.py`, `configs/p6_*`, `results/p6_*`. P5 files are only imported, never modified.
- **Unchanged from P5:**
  - the same phase generator and dev/test split;
  - the same CRN outcome-stream strategy. Chunk streams are identical across every arm and variant of a shard; overlap blocks get their own streams.
  - the same three decoders, the same τ = 2⁻ⁿ primary metric, and the same phase-cluster bootstrap with Holm correction;
  - the same leakage firewall. The overlap triggers live in `overlap/`, which the AST test covers.
- **Methodological constraint: faithful AWQPE cannot use overlap blocks.** Algorithms 1–2 have no input for extra blocks.
  - **O-ext under D1:** handled by a separately labelled NON-PAPER decoder, `awqpe_ext`. When Algorithm 2 reaches boundary j and the already-corrected lower part is exactly 10…0 (the observable ε-floor situation, V1), chunk j is set to floor(t1_ext / 2^v); otherwise Algorithm 2 is unchanged.
    - Unconditional substitution was tried first and **rejected**: the widened reading's own rounding carries into chunk j about 2^−(v+1) of the time, which raised infinite-shot failures to 16–54%.
    - The conditional rule gives 0% infinite-shot failures on all partitions tested, and is bit-identical to faithful AWQPE when no widened block exists (tests).
  - **O-bridge:** has no D1 interpretation without new stitching logic, so it is evaluated with D2 only. Faithful D1 ignores the block; those rows are reported as "not usable by D1", not as bridge results.
- **Arms.**
  - B1 uniform; B2 P5 information gain (eig).
  - B3 overlap alone: A overlap batches chosen by the trigger, then uniform chunk shots.
  - B4 eig + overlap: the trigger chooses among chunks and at most A overlap batches.
  - B1u and B2u: uniform or eig on chunks with a per-trial U-query budget equal to what B3 or B4 consumed (equal quantum work; any overshoot favours the baseline).
  - Rescue continuations of B2 by A batches: greedy-oracle shots, greedy-oracle overlap, practical eig shots, practical trigger overlap.
- **Triggers.**
  - `eig`: the P5 one-shot cell information.
  - `lowerhalf`: overlap first at boundaries whose decoded lower part is 10…0, with eig as the fallback.
- **Cost accounting.** Every row carries total shots, chunk shots, overlap shots and U-queries.
- **Dev decides** (after the pilot, before the full dev and test runs): trigger, v, bridge shift, A_max and budgets. Nothing is tuned on test.

### D-021 (2026-09-27): P6 pilot configuration
- **Config.** `research/configs/p6_overlap_pilot.yaml` (dev split only).
- **Grid.**
  - Partitions: n=8 ([4,4], [3,2,3], [2,2,2,2]) and n=12 ([4,4,4], [3,3,3,3]).
  - S0 ∈ {2, 4}, r = 2, ΔS = S0.
  - Strata S2_boundary, S1_final_half and S4_uniform, 8 phases each × 4 replicates.
- **Variants (10).**
  - ext: v ∈ {1, 2}, trigger ∈ {eig, lowerhalf}, A ∈ {1, 2}.
  - bridge: shift ∈ {half, 1}, A ∈ {1, 2}.
- **Status.** The pilot is exploratory. Its results choose the variants for the full dev run; they are not claims.

### D-022 (2026-09-27): Corrected equal-U-query matching (supersedes the `uq` baselines of the P6 pilot)
- **Problem.** The pilot's B1u/B2u stopped at the first batch reaching the overlap arm's U cost. Because least-significant-block batches are expensive, they overshot by about 17% on average, which favoured the baselines. The pilot results stay as recorded and are labelled preliminary.
- **Procedure** (`baseline_path` / `match_to_target` in `run_adaptive_overlap.py`):
  1. For each shard, run the baseline chunk-only policy (uniform for B1, P5 eig for B2) on the same CRN streams. Use the same decision rule and tie-breaking seed as the nominal B1/B2 arms. Decode after every batch and record cumulative U-queries, until every trial's U reaches the largest target.
     - Decisions never depend on the target, so one path serves every comparison.
     - At the nominal budget the path reproduces B1/B2 exactly (tested).
  2. For each trial and overlap arm (target = that arm's realised U-queries), take the baseline state at the **last path point with U ≤ target (lower)** and at the **first point with U ≥ target (upper)**.
     - Both are recorded as rows, with `u_queries`, `u_target` and `u_diff_vs_target`.
     - The upper bracket is invalid (NaN, `match_valid = False`) if the path cap is reached; this is reported.
  3. **Primary equal-U comparison, conservative for the claim being made:**
     - a superiority claim for overlap is tested against the **upper** bracket (baseline with ≥ the same quantum work);
     - an inferiority claim is tested against the **lower** bracket;
     - both brackets and the U differences are always reported.
- **No truth** enters the path, the matching or the decisions.

### D-023 (2026-09-27): The `awqpe_ext` decoder extension, validated deterministically
- **Validation suite.** `research/tests/test_awqpe_ext_validation.py`, 22 cases:
  - (A) no overlap block, or blocks with no shots → bit-identical to faithful AWQPE;
  - (B) overlap present but trigger false → identical;
  - (C) trigger true → only bits at or above the least-significant triggered boundary can change;
  - (D) infinite shots → every recorded ε=0.9 failure phase (V1 failure records) is repaired, and every already-correct phase is untouched;
  - (E) no evaluator, simulator-truth or oracle import in the decoder or trigger code, and no phase argument in the decoder signature.
- **Status.** This validates the decoder extension, not P6 performance.
- **Terminology (binding).** `awqpe_ext` is a NEW EXPERIMENTAL DECODER EXTENSION.
  - Results using it are "adaptive overlap + extended decoder", never "overlap improves AWQPE".
  - O-bridge stays D2-only; no D1 stitching rule is invented.

### D-024 (2026-09-27): P6 pilot relabelled as a stress test
- **Relabel.** The P6 pilot (`p6_adaptive_overlap_pilot/20260927T152618Z`) used ambiguity-enriched strata only. It is a stress test and pilot; it is not used to select P6 variants.
- **Evidence.** The safe-ε diagnostic on the predeclared strata (P6D-1) shows that its positive `awqpe_ext` B4 − B2 does not carry over.

### D-025 (2026-09-27): Dropping O-ext v = 2 (mechanism and cost, not pilot accuracy); proposed, pending review
- **Theory.** v = 1 already removes the infinite-shot floor, with 0 failures on every partition (D-023 D). In the danger band, 2^v·δ rounds without carry for any v ≥ 1, so v > 1 adds no resolving power for the targeted situation.
- **Cost.** An O-ext block's U per shot is 2^k(2^(m+v) − 1), about 2× for v = 2. On dev (P6D-1), v = 2 added about 28% more U-queries per trial than v = 1 (2129 against 1665) with no larger immediate gain.
- **Approved by the user (2026-09-27).**

### D-026 (2026-09-27): P6 full DEV protocol and selection rule, declared BEFORE the dev run
- **Grid** (`research/configs/p6_overlap_dev.yaml`):
  - The P5 partitions [4,4], [3,2,3], [2,2,2,2], [4,4,4], [3,3,3,3] and [4,4,4,4] (n = 8, 12, 16).
  - All predeclared strata S0–S5, 8 phases per stratum (S5 = the paper's six phases), 5 replicates.
  - S0 ∈ {2, 4, 8}, r ∈ {2, 4}. The batch size is fixed at ΔS = S0.
- **Excluded: 1-shot batches (ΔS = 1) and S0 = 1.**
  - Each overlap action is one batch. With ΔS = 1 an overlap action would be a single shot of the overlap block, and the number of decisions per trial would grow by ×S0, multiplying compute.
  - S0 = 1 gives zero-information initial windows (P2c: all decoders equal at 1 shot per block).
  - This is a compute and design decision, not an accuracy-based one.
- **Arms.**
  - Uniform (B1), P5 information gain (B2), overlap-only (B3), information gain + overlap (B4).
  - Lower and upper U-matched B1/B2 baselines (D-022).
  - Rescue diagnostics: practical extra eig batch and practical trigger-overlap batch, plus greedy-oracle shot and overlap batches for awqpe, awqpe_eps_safe, awqpe_ext, awqpe_eps_safe_ext and likelihood.
- **Variants.**
  - O-ext v = 1 with triggers {eig, lowerhalf, lowerhalf_gated} × A ∈ {1, 2}.
  - O-bridge (D2 only) with shift ∈ {1, half} × A ∈ {1, 2}, eig trigger.
- **`lowerhalf_gated` (dev candidate, approved).** Overlap candidates are eligible only at boundaries whose current decoded lower part (faithful ε=0.9 chunk decode) is exactly 10…0.
  - In the overlap-only arm, a batch with no eligible boundary goes to the next uniform chunk, keeping shots equal.
  - In the rescue diagnostic it takes no action (no fallback), so "overlap rescue" is never contaminated by shots.
- **Performance-only changes (results bit-identical, tested):**
  - Chunk-only arms (B1, B2, extra-shot rescues, oracle-shot rescues, U-matching paths) are computed once per shard rather than once per variant. They are identical across variants: same chunk streams, seeds and arm keys. Verified against the frozen 9af6716 runner: 2,628/2,628 final rows and all action rows identical.
  - The P6 runner uses `allocation/eig_cached.py`, a memoised line-for-line copy of the frozen P5 signal. It is asserted bit-identical to `policies.eig_cell_support`, and the P5 file is untouched.
- **Analysis** (`summarize_p6.py`, tested):
  - Equal-U comparisons use only the D-022 brackets.
  - The **upper bracket is PRIMARY** for positive overlap claims; the lower bracket is a sensitivity analysis.
  - Invalid upper brackets are excluded and counted.
  - Legacy `*Umatched*` arms are refused.
- **Selection rule (fixed now, before any dev result):**
  - For each (mechanism, decoder) where the decoder can use the mechanism (ext: awqpe_ext, awqpe_eps_safe_ext, likelihood; bridge: likelihood), select the variant with the largest dev difference **B4 − B2m_upper** (equal U, conservative), pooled over all dev cells with equal cell weight via phase clusters.
  - Report its phase-cluster 95% CI and the Holm-adjusted p (across variants within that mechanism and decoder).
  - The lower bracket is reported as a sensitivity analysis. Lower mean U breaks ties only.
  - Faithful decoders are never selected (they cannot use overlap).
  - A selected variant whose CI includes 0 is still recorded, with the CI. Whether to take it to test is decided at user review.
- **Claims kept separate:**
  - (A) D2: overlap geometry adds information.
  - (B) O-ext + `awqpe_ext`: a new extended decoder can exploit O-ext.
  - (C) Resource allocation: overlap versus extra shots at equal U-queries.


### D-027 (2026-09-28): P6 variants FROZEN for the held-out test (selection by the D-026 rule on dev)
- **Dev run.** `p6_adaptive_overlap_dev/20260927T174305Z`: 216/216 shards, 0 failed.
- **Selected** (primary = B4 - B2m_upper at equal U, phase-cluster CI, Holm across variants within mechanism x decoder):
  - O-bridge, D2 likelihood: **bridge_s1_A2**, +0.75 pts [0.50, 1.00], Holm p < 1e-4 (runner-up bridge_half_A2, +0.59).
  - O-ext, D2 likelihood: **ext_v1_eig_A2**, +0.51 [0.31, 0.70], Holm p < 1e-4 (runner-up ext_v1_lowerhalf_A1, +0.36).
  - O-ext + awqpe_ext (eps 0.9, extended decoder): **ext_v1_gated_A2**, +6.86 [5.12, 8.74], Holm p < 1e-4 (runner-up ext_v1_gated_A1, +6.85; A2 also has the lower U).
  - O-ext + awqpe_eps_safe_ext (extended decoder): **ext_v1_gated_A1**, +2.73 [1.81, 3.72], Holm p < 1e-4 (runner-up ext_v1_gated_A2, +2.72).
- **Test config.** `research/configs/p6_overlap_test.yaml`: the D-026 grid on the test split, restricted to these four variants. S5 (paper phases) never appears in test. config_hash a5ffa3c9e917e95f, sha256 7f7ed4d6b1f2a292.
- **Frozen selection file.** `research/configs/p6_frozen_selection.csv`, sha256 7a5e30b2e1b57b20.
- **Test primary family.** The 4 (mechanism, decoder, variant) triples above, comparison B4 vs B2m_upper (equal U, conservative), Holm across all 4. `summarize_p6.py --tag test --frozen-selection` refuses to re-select.
- **Secondary.** Equal-shot and lower-bracket comparisons, overlap-only vs uniform, the rescue table and strata. No multiplicity claims.
- **Test is run exactly once.** No parameter may change after test data exist.


### D-028 (2026-09-28): Phase 8 phase-tolerance design, declared before any P8 data
- **Question (Mode B).** For a declared tolerance tau and alpha = 0.05, what resources give realised coverage P(|phi_hat - phi|_circle <= tau) >= 1 - alpha? Do posterior-credible stopping and information-guided allocation reduce them relative to a fair fixed-budget baseline?
- **Tolerance grid.** tau = 2^-j, j in {3, 4, 6, 8, 10, 12, 14, 16}, with j <= n.
- **tau-matched truncation.** tau_bits(tau) = ceil(log2 1/tau) - 1, because rounding to K bits has error <= 2^-(K+1). The "_trunc" arms use the shortest MSB-first block prefix with at least tau_bits(tau) bits. Every arm is run on both the full partition and the prefix, so the saving from stopping is kept separate from the trivial saving of measuring fewer (and U-expensive) low-order bits.
- **Arms.** All arms share per-block common-random-number streams.
  - fixed_S (S in {4, 8, 16, 32, 64, 128} per block), decoded by D2 (grid MAP) and by D1 = faithful AWQPE at eps_safe. A one-block prefix uses eps 0.9, where eps is inert.
  - stop_uniform: S0 = 4 per block, then round-robin batches of 4.
  - stop_eig: S0 = 4, then batches of 4 to the block maximising the frozen P5 information-gain signal. The cell resolution is set to tau_bits(tau) rather than n. This is the only change, and it is declared here.
  - The cap is 128 shots per block. Trials that reach the cap without stopping are kept (stopped = False) and scored.
- **Stopping rule** (`stopping/rules.py`, inside the leakage firewall). Stop when the uniform-prior grid posterior mass within tau of the MAP is >= 1 - alpha. alpha is fixed at 0.05 and is not tuned.
- **Dev calibration (the only tuned quantity).** For each (partition, tau, full|trunc, decoder), S* = the smallest fixed S whose dev coverage (pooled over strata S0-S4, equal weight) is >= 0.95. This fixed-S* arm is the "tau-matched fixed" baseline. If no S in the grid reaches coverage, the cell has no baseline and is reported as such.
- **Test primary family** (Holm, predeclared). Partitions [4,4], [4,4,4], [4,4,4,4]; tau in {2^-3, 2^-(n/2), 2^-n}. That gives 9 cells, each comparing stop_eig_trunc (or stop_eig where the prefix is the full partition) against fixed_S*_trunc with D2.
  - Endpoint: the paired difference in mean total shots per trial, with a phase-cluster bootstrap CI and a sign-flip permutation p.
  - A cell counts as a positive result only if (i) the difference favours stopping after Holm and (ii) stop_eig realised test coverage is >= 0.95 at the point estimate. Coverage is also reported with its cluster CI.
  - U-queries are co-reported for every comparison.
- **Secondary (no multiplicity claims):**
  - stop_eig vs stop_uniform (allocation effect);
  - full vs trunc (truncation effect);
  - D1 fixed S* vs D2 fixed S*;
  - coverage per stratum, including under-coverage in S1/S2;
  - calibration of credible mass vs realised coverage.
- **Mode A** (tolerance success vs budget) is a re-analysis of the frozen P5 test run at several tau. No new data; it is labelled as a re-analysis.
- **Pipeline.** Pilot, then the dev grid (`research/configs/p8_tolerance_dev.yaml`), then a freeze record with the S* table and test config hash, then one test run.


### D-029 (2026-09-28): P8 FROZEN for the held-out test
- **Dev run.** `p8_tolerance_dev/20260927T220813Z`: 25/25 shards, 0 failed, 40 phase clusters x 4 replicates per partition.
- **Frozen S* table.** `research/configs/p8_frozen_sstar.csv` (sha256 79838c7bc0465356): the smallest fixed S per block with pooled dev coverage >= 0.95, per (partition, tau, full|trunc, decoder). Nothing else was tuned. alpha, S0, cap, the grids and the stopping rule are unchanged from D-028.
- **Test config.** `research/configs/p8_tolerance_test.yaml`: the D-028 design on the test split, 12 phases per stratum (S0-S4), 4 replicates. config_hash 248abb85674d7dd9.
- **Primary family.** 9 cells, Holm, as declared in D-028.
  - Where dev already shows the stopping arm spending more shots than the fixed S* baseline (coarse tau, where S* = S0 = 4), the cell stays in the family. It was declared before the data; it is not dropped.
  - `summarize_p8 --tag test` refuses to run without the frozen S* table.
- **Test is run exactly once.**


### D-030 (2026-09-28): Phase 9 noise design, declared before dev data
- **The published noise models are unverified.** The published AQT version mentions noise models that arXiv v3 lacks, and the published PDF has not been supplied (docs/refs/ is empty). P9 therefore uses only the analytic channels of `model/noise.py` and makes no claim about the paper's noise results. When the PDF arrives, its noise models are to be diffed and, if needed, added as a separate P9b.
- **Settings.**
  - Ideal.
  - Symmetric readout p in {0.01, 0.03, 0.05}.
  - Per-query global depolarisation gamma in {1e-6, 1e-5, 1e-4}, with lambda = 1 - exp(-gamma q) and q = 2^k (2^m - 1). This makes low-order blocks exponentially noisier.
  - Fixed control-phase jitter sigma in {0.01, 0.02, 0.04}.
  - Combined (readout 0.02, gamma 1e-5, jitter 0.02).
  - Partitions [4,4], [4,4,4], [4,4,4,4]; strata S0-S4.
- **Arms.**
  - fixed S in {16, 64, 256} per block, decoded by AWQPE eps 0.9, AWQPE eps_safe, D2 with the ideal likelihood (misspecified), and D2 noise-aware (true channel in the likelihood).
  - P8 credible stopping (uniform, S0 = 4, cap 256, alpha 0.05) at tau = 2^-(n/2) and 2^-n, with the ideal vs the noise-aware posterior.
  - Common random numbers across arms within a setting.
- **Nothing is tuned.** Dev is exploratory. The test split uses the identical config.
- **Test primary family** (Holm over 24 cells). Endpoint: success at 2^-n, fixed S = 64, paired per trial and clustered by phase. Cells are the 3 partitions x {ro03, dp5, jt02, comb}, in two families:
  - (F1) D2 noise-aware minus faithful AWQPE eps_safe;
  - (F2) D2 noise-aware minus D2 ideal-likelihood (the value of modelling the noise).
- **Predeclared descriptive audit (no test).** Realised coverage of the stopping arms, ideal vs noise-aware posterior, against 0.95, per setting. A misspecified posterior is expected to be overconfident; this is to be measured, not assumed.


### D-031 (2026-09-28): Phase 7 unified controller design, declared before any P7 data
- **Controller** (`research/awqpe/controller.py`, inside the leakage firewall). Each step either stops or takes one action, per trial.
  - Action: a batch of S0 = 4 shots on the eligible block (chunk, or overlap candidate) with the largest expected information gain about the tau-resolution cell (P5 signal; cell bits = tau_bits(tau)).
  - At most A = 2 overlap batches per trial; chunks are capped at 128 shots.
  - Stop: the P8 credible rule, alpha = 0.05. Decoder: D2.
  - With no overlap candidates it is bit-identical to the P8 stop_eig arm (tested).
- **No new tuning.** The overlap mechanisms and A are the P6 D2 selections frozen under D-027 (bridge_s1_A2, ext_v1_eig_A2). tau in {2^-(n/2), 2^-n} (full partitions; overlap acts at internal boundaries).
- **Arms.** stop_uniform, stop_eig, unified_bridge, unified_ext, all sharing CRN streams.
- **Test primary family** (Holm over 12 cells). Partitions [4,4], [4,4,4], [4,4,4,4] x tau {2^-(n/2), 2^-n} x mechanism {bridge, ext}. Each cell compares unified_<mechanism> vs stop_eig on mean total shots saved (overlap shots included), with a phase-cluster CI and sign-flip p.
  - A cell is positive only if shots are saved after Holm and unified coverage is >= 0.95.
  - U-queries are co-reported. An overlap block is cheaper than the lower chunk it partly replaces, so U may move in either direction.
- **Secondary.** unified vs stop_uniform; how often the controller uses overlap (overlap_batches); coverage by stratum.
- **Dev is exploratory.** The test split uses the identical config, run once.


### D-032 (2026-09-28): P9 revisions from dev (before any test data), then FROZEN
- **Dev run.** `p9_noise_dev/20260927T221616Z`: 99/99 shards, 0 failed.
- **Primary endpoint moved from fixed S = 64 to S = 16 per block.** At S = 64 the D2 arms are at 100% in nearly every setting on dev (a ceiling), so F1/F2 would have no power. The reason is power, not the direction of any effect. At S = 16 the dev success is below 1 for every decoder in at least some settings.
- **Added F3.** Stopping-rule coverage at tau = 2^-n, noise-aware minus ideal-likelihood posterior, in the same 12 cells. On dev, the misspecified posterior is the largest noise effect seen.
- **Settings kept as declared.** The primary settings stay {ro03, dp5, jt02, comb}. They were NOT replaced by the settings with the largest dev effects (jt04, dp4), which are reported as secondary.
- **Primary family.** 36 cells (F1, F2, F3 x 3 partitions x 4 settings), Holm across all 36.
- **Test config.** `research/configs/p9_noise_test.yaml`, 12 phases per stratum, 4 replicates, otherwise identical to dev. config_hash bc00d4a31d44329d. The analysis is `summarize_p9.py` with PRIMARY_ARM = fixed_S16.
- **Test is run exactly once.**


### D-033 (2026-09-28): P7 FROZEN for the held-out test
- **Dev run.** `p7_unified_dev/20260927T222006Z`: 25/25 shards, 0 failed. Nothing was tuned on dev; the design is unchanged from D-031.
- **Test config.** `research/configs/p7_unified_test.yaml`, config_hash c861cebca3de3036.
  - The primary partitions only ([4,4], [4,4,4], [4,4,4,4]).
  - 16 phases per stratum (80 clusters per partition, up from 40 on dev) for power, because dev effects are about 0.5-1.6 shots.
- **Primary family.** The 12 cells of D-031, Holm. `summarize_p7.py` marks a cell positive only if Holm p < 0.05, shots are saved, and unified coverage is >= 0.95.
- **Test is run exactly once.**


### D-034 (2026-09-28): Phase 10b, Aer circuit-level noise vs the analytic channels (validation, no tuning)
- **Readout.** Aer ReadoutError, symmetric p in {0.01, 0.05}, 100k shots, blocks (k, m) in {(0,3), (2,4)}. Chi-square GOF vs apply_readout. An exact match is expected.
- **Jitter.** Aer exact block probabilities averaged over K = 2000 offsets xi ~ N(0, sigma^2), running the block at phi + xi / 2^k, compared bin by bin (Monte Carlo z) with the analytic damping law, sigma in {0.02, 0.04}.
  - Design note, found while building: pooling shot counts over a finite set of K offsets tests the empirical K-point mixture, not the Gaussian mixture. At 100k shots and K = 500 that rejects the correct law (chi-square p ~ 1e-238), even though the analytic law matches direct Monte Carlo averaging to 8e-4. The exact-probability design removes this artefact.
- **Depolarisation.** U applied by repetition (q = 2^k (2^m - 1) labelled controlled-phase gates), each followed by a two-qubit depolarising error p_g in {1e-3, 3e-3, 1e-2}; H and the inverse QFT are noiseless; density-matrix exact probabilities; k in 0-3, m in 2-4. Reported:
  - lambda_hat, the least-squares global-depolarising fit;
  - the residual TV of that best fit, i.e. how far circuit noise is from the analytic white-noise form;
  - the scaling of lambda_hat with q, against the analytic per-query law lambda = 1 - exp(-gamma q).
- **Phases.** 6 dev phases (S4 uniform, S1 final-half).


### D-035 (2026-09-28): Replication of a P10a sign pattern, declared before running
- **The signal.** A post hoc phase-cluster paired analysis of the P10a end-to-end data (72 clusters) finds Aer-sampled counts decoding slightly better than kernel-sampled counts:
  - AWQPE@0.9: +2.4 pts, CI [0.7, 4.1], sign-flip p = 0.007;
  - eps_safe and D2: +1.2 to +1.4, p about 0.055.
- **Already ruled out.** A high-power check on exactly those blocks (200k Aer shots per block, 180 blocks) finds no distribution mismatch: KS of GOF p-values = 0.22, mean TV 0.001, top-bin difference -0.00004 +/- 0.0008. Both samplers are exact multinomials.
- **Replication.** `research/configs/p10a_replication.yaml`: the same end-to-end design with a new master seed (20261002), hence new phases and shots.
- **Criterion.**
  - Primary: the paired Aer-minus-kernel difference for AWQPE@0.9 (the flagged decoder), phase-cluster sign-flip test, two-sided.
  - The pattern counts as replicated if p < 0.05 with the same sign. Otherwise it is recorded as a chance finding.


### D-036 (2026-10-03): BLAO pilot protocol record and post-pilot clarifications (not result-driven)
- **Pilot as run.** Commit 7ab902c. Run `research/results/blao_pilot/20261003T142606Z`, config_hash 27d8af860ae26a1d, base checkpoint 3372b19. The per-file SHA-256 prefixes are in the manifest and in `docs/BLAO_PILOT.md`. All statistics are non-inferential pilot diagnostics; none is a confirmatory gate.
- **Pilot implementation interpretations** (user decisions recorded at run time):
  - BL-1/BL-2 use threshold timing: they fire at the best eligible boundary with s_j > tau; otherwise they take the frozen chunk-shot action.
  - D1 uses an in-house depth-3 Gini tree with balanced weights and 5-fold CV grouped by phase cluster, scored by balanced accuracy.
  - BL-3 "firing" is defined as a placement at each overlap decision.
- **Sensitivity bracket (BLAO_DESIGN §4.2), clarified.**
  - Primary = the conservative upper-U bracket (unchanged).
  - Sensitivity = the cheaper arm receives the upper-U allowance; it is continued to the first batch with U >= the other arm's U. The two brackets coincide when F is the cheaper arm.
  - This clarifies inconsistent r3.1 wording. It was not computed in the pilot.
- **Track-B precision.**
  - delta_B = 1 pp is preserved, and the pilot effect (+16.7 pp) is not used for sizing.
  - The derived requirement is 6,515 clusters per cell (13,030 in total, 3 replicates) with the equal-cell-weight estimator; the pooled-SD shortcut gives 12,550. The derivation and cost are in BLAO_PILOT.md.
  - The pool is **not adopted**. The choice among retaining delta_B, amending it before dev, or revising the precision framework is pending.
- **BL-2.** The tau2=0.25 trigger is effectively non-selective at S0=4 in this pilot (fires 100%, median P_up 0.485, 64% within 0.1 of 0.5). It is not tuned, and BL-2 stays exploratory.
- **Track A.** No full dev comparison. Only the minimal D3 null-rule confirmation is prepared (not run). Its sample size is unspecified and is open.
- **No dev or confirmatory run has been started.** P6-P10 are untouched.


### D-037 (2026-10-03): BLAO dev protocol locks (user decisions; dev NOT run)
Labels: [SPEC] protocol specification, [PILOT-INPUT] pilot-derived sizing input, [IMPL] implementation interpretation, [OPEN] unresolved. Details are in BLAO_DESIGN §10 and BLAO_PILOT.md.
- **[SPEC] Track-B pool.**
  - Equal-cell-weight estimator; delta_B = 1 pp.
  - **6,515 phase clusters per cell (n=12 and n=16), 13,030 in total, 3 replicates each.** The pooled 12,550 is not used, and the +16.7 pp pilot effect is not used.
  - [PILOT-INPUT] s12 = 0.2643 and s16 = 0.4134, from 12 pilot clusters per cell. This variance estimate is substantially uncertain, and that uncertainty does **not** modify the target.
- **[SPEC] D3 pool.** D3 reuses the Track-B dev pool (master seed 20261011); there is no separate pool. D3 is a separate diagnostic and does not affect Track-B sizing.
- **[SPEC] Track A.**
  - ext: the minimal D3 confirmation only. There is no full dev comparison if the null criterion holds.
  - bridge: D3 first; the full Track-A dev comparison is retained if D3 fails.
  - No claim is made from the pilot.
- **[IMPL] Verification.**
  - The main run uses replica-only frozen-P6 trajectories, with the frozen P6 code unchanged.
  - One shard is pre-selected for full verification by a seeded draw, SeedSequence(20261011, "blao_dev_fullverify"). It runs the actual frozen P6 run_arm path and is compared bit-for-bit with the replica.
  - Any mismatch aborts the run. The shard ID, seed and result go in the manifest.
  - Verification cannot alter any trajectory or outcome.
- **[OPEN] D3 minimum N and CI construction.** r3.1 does not determine them uniquely:
  - CI type, and two-sided vs one-sided;
  - cluster vs Bernoulli independence;
  - per-cell vs pooled aggregation;
  - feasibility vs power definition;
  - full pool vs subsample.
  - Under independent Bernoulli decisions, the candidate minima range from 52 to 114 depending on the construction.
  - Not frozen; it needs a decision before dev.
- **[OPEN] Stratum allocation.** 6,515 is not divisible by 3 strata.
- **[OPEN] Sizing and pool of a possible bridge full Track-A dev comparison.** It cannot be sized from the pilot.
- No dev or confirmatory run has been started. P6-P10 are untouched.


### D-038 (2026-10-03): BLAO dev protocol finalised (user decisions); dev runner built, dry-run only
Labels as in D-037. The dev pool has NOT been run.
- **[SPEC] D3 sample.** The entire Track-B dev pool: per cell (n=12, n=16), all 6,515 phase clusters × 3 replicates. There is no separate minimum-N or power calculation, and D-037's open D3-N item is closed by this.
- **[SPEC] D3 aggregation.**
  - Evaluated independently for ext/n12, ext/n16, bridge/n12 and bridge/n16, with no pooling over cells.
  - A cell passes iff A1 >= 0.95 and the lower 95% bound >= 0.90. A mechanism is null only if both cells pass.
- **[IMPL] D3 CI**, an implementation specification of an underspecified r3.1 detail.
  - r3.1 specifies a phase-cluster bootstrap CI but not its construction.
  - Frozen here: resample clusters with all 3 replicates kept, recompute A1 = agreeing first decisions / first decisions, percentile two-sided 95%, 5,000 resamples, seed 20261011.
  - This is not a claim about what r3.1 mandated.
- **[SPEC] Track A.**
  - ext: D3 only.
  - bridge: D3 first. If either cell fails, the full Track-A bridge comparison runs on the same pool: primary bracket, with the sensitivity bracket reported.
  - It is a dev diagnostic with no pilot-variance sizing. Any later confirmatory bridge experiment is sized from the frozen dev result.
- **[OPEN]** An ext D3 failure has no pre-specified consequence. The analysis withholds the ext Track-A result until a decision is recorded.
- **[SPEC] Stratum allocation.** S1 2,172 / S2 2,172 / S4 2,171 = 6,515 per cell. Deterministic, with each stratum drawn from its own seed domain with its own count; recorded in the manifest.
- **[SPEC] Track B.** Unchanged from D-037: delta_B = 1 pp, 6,515 clusters/cell, 2 cells, 3 replicates, 39,090 trials, equal-cell-weight sizing; the pilot effect is not used.
- **[SPEC] Dev scope.** Arms F-ext, F-bridge, BL3-ext and BL3-bridge. T, BL-1, BL-2, G-ext, REF, B2 and B2m are not run.
- **[IMPL] Verification.**
  - Replica-only main run.
  - Pre-selected shard w4-4-4_c0271 (index 271 of 1,086; generator(20261011, stable_int("blao_dev_fullverify"))). It is re-run through the actual frozen P6 run_arm and compared bit-for-bit before any shard is scheduled. A mismatch aborts the launch.
  - The shard ID, seed and result go in the manifest.
- **[IMPL] Implementation.**
  - `research/awqpe/run_blao_dev.py`, `research/configs/blao_dev.yaml` and `research/analysis/scripts/summarize_blao_dev.py`.
  - The dry-run audit is `research/tests/test_blao_dev.py` (20 tests, executed only on spent pilot-pool phases).
  - Frozen P6 and pilot code are unchanged.


### D-039 (2026-10-03): BLAO dev protocol, final clarifications before launch (user decisions); dev NOT run
- **[SPEC] Symmetric D3 fallback.**
  - If either ext cell (n=12 or n=16) fails the D3 null criterion, the full Track-A ext comparison is opened on the SAME dev pool. This mirrors bridge (D-038).
  - Primary bracket, with the sensitivity bracket reported. It is a dev diagnostic only.
  - This closes D-038's open ext-failure branch.
- **[SPEC] A1 estimator, frozen as implemented.**
  - On each bootstrap replicate: A1* = total agreeing first decisions / total first decisions across the resampled clusters.
  - Whole phase clusters are resampled, with all 3 replicates of each selected cluster retained.
  - Cluster-level A1 values are NOT averaged with equal cluster weights.
  - This preserves the per-decision A1 estimand while respecting the phase-cluster bootstrap unit. Percentile two-sided 95%, 5,000 resamples, seed 20261011 (D-038).
- **[IMPL] Full verification: one pre-selected shard per cell**, drawn by generator(20261011, stable_int("blao_dev_fullverify"), stable_int(cell)) over the cell's 543 shards before any dev outcome is observed.
  - n=12: w4-4-4_c0073.
  - n=16: w4-4-4-4_c0094.
  - Each runs the actual frozen P6 run_arm and is compared bit-for-bit with the replica before any shard is scheduled. A mismatch aborts. The shard ID, seed and result go in the manifest.
  - The main pool remains replica-only. This replaces D-038's single shard (w4-4-4_c0271); no dev shard had been run.
- **[IMPL] Launch with 4 workers** (the runner's default; `launch_max_workers: 4` in the config). It is an execution parameter only: measured n=16 peak about 1.6 GB per worker against current free memory. Shards are independent and deterministic, so the worker count cannot alter results.
- Trajectories and outcomes are unchanged by these clarifications. Frozen P6 and pilot code are unchanged.


### D-040 (2026-10-05): BLAO dev analysis bug: D3 trial-key collision (analysis-only fix)
- **Bug.** `summarize_blao_dev.py` (as of 65ef9bc) took each trial's first BL-3 overlap decision by deduplicating on (cell, arm, trial). `trial` is the shard-local index (0-35), which restarts in every shard. Across 543 shards per cell, only 36 first decisions per cell survived, chosen as the earliest step among colliding trial indices.
  - The test fixture used globally unique trial indices, so the dry-run audit did not catch it.
- **Quarantine.** The first output, `blao_dev_summary.json` (sha256 eaa48707...fc6b), was renamed byte-for-byte to `research/analysis/tables/blao_dev_summary_v1_INVALID_D040.json`. Its D3 section and Track-A gating are INVALID and were not used for any implementation choice.
- **Fix (analysis only).** The trial key is now (widths, shard_id, trial, phase_id, replicate_id).
  - Invariant, asserted on every run (`check_trial_key_invariant`): on the final rows, every arm has exactly one row per key, and (cell, shard, local trial) <-> (cell, phase, replicate) is a bijection. Every D3 row maps to an existing trial.
  - On the frozen dev run: 39,090 unique trials, 39,090 final rows per arm, no phase split across shards, no nulls.
- **Unchanged:** the A1 estimator, the cluster bootstrap (5,000 resamples, percentile two-sided 95%, seed 20261011), per-cell evaluation, the D3 pass rule, the Track-B B1 estimator, both brackets and the symmetric fallback.
- **Regression tests** (`test_d040_*`): data with colliding local trial ids across 4 shards and 2 cells, where odd shards have earlier first steps. They fail on the 65ef9bc implementation (24 of 96 first decisions kept; no invariant check) and pass on the fix (all 96 kept, exact A1).
- **Added reports**, computed from the same rows, with no change to the underlying comparisons:
  - (A) Track-A Holm over the r3.1 §4.3 family {BL-3 vs F} x {ext, bridge}, m = 2. A comparison not opened by D3 enters as not rejected (p = 1). The sensitivity bracket gets the same Holm, descriptively.
  - (B) Track-B exact-success rates per eps and per cell.
  - (C) V7 harm-band localisation, using the pilot's frozen attribution rule: lo [0.19, 0.28], hi >= 0.66, precedence lo > hi > other.
- **Re-run** on the unchanged frozen shards `research/results/blao_dev/20261004T104509Z`. The run-directory fingerprint is identical before and after (30514d30...599a).
  - Corrected D3 first-decision counts match the independent count: ext n12 15,081; bridge n12 16,653; ext n16 17,283; bridge n16 18,749.
  - The Track-B and Track-A counts are unchanged.
  - Output: `research/analysis/tables/blao_dev_summary_v2_D040.json`.
- `test_dry_run_cli_launches_nothing` now checks that a dry run adds no run directory; it previously asserted that no `blao_dev` directory existed, which stopped holding once the real run existed.


### D-041 (2026-10-05): BLAO confirmatory test C-B, protocol FROZEN before any C-B data (user decisions); NOT yet run
**Scope.**
- The only remaining confirmatory experiment is C-B (r3.1 §8): awqpe_bl vs awqpe_ext on identical frozen F-ext (ext_v1_eig_A2) overlap trajectories.
- **Not run:** C-A (dev-stage stop: ext D3 null; bridge dev 90% UB +0.033 < delta_A = 0.25 pts), B2, BL-1, BL-2, T, new widths/budgets/eps/partitions, V7-band tuning, overlap + awqpe_bl vs shots-only, and P9b.

**Protocol (exact).**
- **Estimand:** Delta_B1 = P(awqpe_bl exact) - P(awqpe_ext exact) on identical F-ext trajectories. It is computed as the mean over cells (equal weight) of the mean over phase clusters of the per-cluster mean D_t = 1[rescue] - 1[harm].
- **Metric:** exact-numerator success, N_hat = floor(2^n phi_hat + 1/2) mod 2^n == N*. The true phase is used only for evaluation.
- **Baseline:** awqpe_ext (frozen P6). **Decoder:** awqpe_bl (3372b19): width-4 boundaries, Y_safe = {4, ..., 10}, v = 1.
- **eps:** 0.9 and eps_safe, both primary, Holm over the two. Neither is chosen post hoc.
- **Cells:** n = 12 [4,4,4] and n = 16 [4,4,4,4].
- **Strata per cell:** S1_final_half 2,172, S2_boundary 2,172, S4_uniform 2,171.
- **Budget:** S0 = dS = 4, r = 2, A = 2. U is not matched, because both decoders read identical data.
- **Sample:** 6,515 phase clusters per cell (13,030 in total) x 3 replicates = 39,090 trials.
  - Sized by r3.1 §4.4 from PILOT variance only (s12 = 0.2643, s16 = 0.4134; equal-cell-weight; 90% CI half-width <= delta_B/2).
  - The dev variance and the dev effect (+19 pp) are not used.
- **Pool:** split test, master_seed 20261012 (reserved in r3.1 §7), experiment_id blao_test.
  - The fresh-pool guard (now including the stratum_allocation dev pool) passes: 13,030 unique phases, min distance 7.9e-10 to the 21,627 prior phase values.
- **Pairing:** both decoders read the same per-block counts (CRN streams), shot allocation, overlap geometry, eps and jitter.
- **Hypotheses:** H0: Delta <= 0; H1: Delta > 0.
- **CI:** phase-cluster percentile bootstrap within cells (equal cell weight), 5,000 resamples (seed 0), 95% and 90%.
- **Test:** one-sided sign-flip of cluster means within cells, 20,000 permutations (seed 1).
- **Multiplicity:** Holm over {0.9, eps_safe}.
- **Decision per eps:**
  - **PASS** iff Holm p < 0.05 and Delta >= 1 pp;
  - **FALSIFIED** iff 90% UB < 1 pp;
  - otherwise **INCONCLUSIVE**.
  - Track B is rejected if C-B is falsified at both eps (r3.1 §8).
- **Single look;** no stopping rule, no exclusions, and every trial counts.
- **Failures:** shards are deterministic. A failed shard is re-run with `--resume <run_dir> --rerun-failed` at the identical seed. The analysis refuses anything but 1,086/1,086 done.
- **Descriptive only (no claims):** per-cell Delta, exact-success rates, per-stratum R/H, and V7 band localisation. The runner also writes BL-3 arms, D3 rows and Track-A matches; these are not analysed.

**Frozen artefacts (code commit 9cfbe500bfabbbdf91212265466e695d4701e7a7).**
- Config `research/configs/blao_test.yaml`:
  - runner config_hash **219b67202defc558**;
  - file sha256 b3eb1de50f1f25eedfb5fee0c586820bcf87c4ec938fa22d20367be40051eb88.
- Runner `research/awqpe/run_blao_dev.py`: sha256 4fd8f558fd0d8c060ad61b14622d3ab8e18ef11193f8e10fcfb84b9438c66660.
- **Analysis** `research/analysis/scripts/summarize_blao_dev.py`: sha256 **5e82042c74e18cb19661ef43c03113ac195be66dbfcd277f42d15e0705714825**.
  - Command: `python -m research.analysis.scripts.summarize_blao_dev --mode cb_confirmatory --run research/results/blao_test/<run_id> --output blao_test_CB_confirmatory_D041.json`.
  - It refuses any run whose experiment_id, split, seed or config hash differ, or that is incomplete or unverified.
- Unchanged frozen dependencies (sha256 prefixes):
  - run_blao_pilot.py 50bca72e8ab96cf1;
  - decode/awqpe_bl.py 82fdbdcec7e5a16f;
  - run_adaptive_overlap.py f0ce2cd39f483833;
  - overlap/blao_signals.py 5b3490d3d1243e2b.
- **Launch:** from the commit recording this decision (or a descendant). The manifest's file_sha256_16 must match the prefixes above.
  - Command: `python -m research.awqpe.run_blao_dev --config research/configs/blao_test.yaml --max-workers 4`.

**Verification.**
- Replica-only main run.
- Pre-selected full frozen-P6 bit-identity shards, drawn by generator(20261012, stable_int("blao_dev_fullverify"), stable_int(cell)) and fixed by the dry run:
  - n = 12: **w4-4-4_c0074**;
  - n = 16: **w4-4-4-4_c0182**.
- Both are checked before any shard is scheduled; a mismatch aborts.

**Resources.**
- 1,086 shards (543 per cell, 12 clusters per shard), 39,090 trials.
- About 1.6 h on 4 workers, measured on the identical dev design (5,758 s), plus about 20 s of verification.
- About 1.6 GB peak per n = 16 worker (about 6.4 GB on 4 workers); about 37 MB of output.
- Atomic per-shard writes, `--resume` / `--rerun-failed`, and a lock file. An out-of-memory pool retries with half the workers, which never changes results.

**Confirmation.** No parameter of this protocol was selected using the +19 pp development result, the dev variance, or any dev outcome:
- the estimand, eps, delta_B, the rule, the strata and the budget are r3.1;
- the sample size comes from the pilot (D-037);
- the seed and split were reserved in r3.1 §7;
- the verification draw is the D-039 mechanism.

### D-042 (2026-10-05): P5 decision-metric trial-key fix (analysis-only erratum)
- **Defect.** summarize_p5.py's decision analysis keyed trials by (widths, S0, r, dS, trial). `trial` is shard-local, and P5 cells span several phase-chunk shards, so trials were merged.
- **Fix.** The key is now (widths, S0, r, dS, phase_id, replicate_id). Commit 8caf38c.
- **Re-run on the unchanged P5 raw runs:**
  - the test primary, final_summary and regimes tables are byte-identical;
  - only `err_reduction_lsb_per_extra_shot` in p5_{dev,test}_decisions.csv changes: test max |change| 1.8e-15, dev max 0.09 LSB per shot;
  - erratum table: research/analysis/tables/p5_lsb_per_shot_erratum_D042.csv.
- **The P5 primary results and held-out claims are unchanged.**
- **Recorded, not corrected:** the committed dev p5_dev_primary.csv bootstrap bounds and p-values are not byte-reproducible by the current script (point estimates identical; differences up to about 0.0005 in proportion). It is dev-only.
- **Scope check.** P6-P9 analyses pair on phase_id + replicate_id (or cluster + replicate_id), so they are not affected.


### D-043 (2026-10-06): C-B confirmatory result recorded; p-value reporting convention; data collection CLOSED
- **C-B was run exactly as frozen by D-041.**
  - Run 20261005T172441Z: 1,086/1,086 shards, 0 failures, both verification shards PASS. Raw fingerprint 56c78c0c...f7fe.
  - Analysed once with the frozen command. Output sha256 7da95f7e...2308.
  - No code, config, seed, sample size, eps, threshold or analysis setting was changed, and nothing was re-run.
- **Result:** PASS at eps 0.9 (+18.81 pts [18.34, 19.27]) and at eps_safe (+18.82 pts [18.35, 19.28]).
- **p-value reporting.**
  - The frozen sign-flip implementation returns b/N, the fraction of N = 20,000 random sign flips with a statistic >= the observed value, and stores 0.0 here (b = 0).
  - A Monte Carlo permutation p-value of 0 is not valid. Results are reported as p = (b+1)/(N+1) = 1/20,001 = 5.0e-5 (Phipson & Smyth 2010), with Holm (m = 2) giving 1.0e-4 for both eps.
  - The frozen output file is kept byte-identical, and the decision is unchanged.
  - **The same convention applies to every earlier "p = 0" reported in this project.** Those values mean p <= 1/(N+1) for that run's N; no decision depends on the difference.
- **Evidence classes,** kept separate in all reporting:
  - (a) confirmatory / held-out: P5-P9 tests and C-B;
  - (b) development / preliminary: all dev runs, including BLAO dev Track B (+19.04 pts);
  - (c) dev-stage stop: BLAO Track A (D3 null for ext; bridge 90% UB < delta_A);
  - (d) validation: V1, BLAO V0-V7, P10a/b;
  - (e) exploratory / descriptive diagnostics: D4/D6, V7 band localisation, per-stratum and per-cell breakdowns, and the P6 follow-up.
- **Data collection for this research direction is CLOSED.** No further experiment will run unless Alok Shukla explicitly requests one. Frozen methods, protocols, configs, decoders, eps values, budgets, partitions and analyses are not to be changed.
- Provenance: research/analysis/tables/blao_test_CB_provenance_D043.json. Run manifests for blao_dev and blao_test are committed; shards are git-ignored.


### D-044 (2026-10-07): E1, the final Class-A experiment, protocol FROZEN before any E1 data (user-approved); NOT yet run
**Question.** At equal-or-greater quantum cost, does overlap + boundary-local decoding beat spending that cost on extra shots decoded by faithful AWQPE? This addresses the closure-audit finding that C-B's comparator, awqpe_ext on ungated eig-placed overlap, is a pairing P6 dev found null or harmful against equal-U shots.

**Protocol (exact).**
- **Estimand:** Delta_E = P(awqpe_bl exact on F-ext) - P(faithful AWQPE exact on the shots-only path at U >= U(F-ext)), at the same eps.
  - Computed as the mean over cells (equal weight) of the mean over phase clusters of per-cluster mean D = bl_exact_F - shots_exact_F.
  - **Metric:** exact-numerator success. The P5-P9 tolerance metric is not used.
- **Arms** (one CRN context per variant; chunk streams and jitter identical across arms, asserted per shard):
  1. ARM 1: frozen F-ext (ext_v1_eig_A2) replica, decoded by awqpe_bl (primary) and awqpe_ext.
  2. ARM 2: the frozen P6 shots-only path, `baseline_path(ctx_ext, "eig", max(U_F, U_G), seed, "B2")`, matched to U(F-ext) by the frozen P6 `match_to_target` UPPER bracket (comparator U >= U(F-ext); conservative for the comparator), decoded by faithful AWQPE (`awqpe` at 0.9, `awqpe_eps_safe` at eps_safe).
  3. ARM 3 (descriptive only): frozen G-ext (ext_v1_gated_A2) replica, decoded by awqpe_ext, with its own upper-bracket shots-only match.
  - D2 on every arm is descriptive only.
- **Hypotheses:** H0: Delta_E <= 0; H1: Delta_E > 0. **eps:** 0.9 and eps_safe, Holm over the two.
- **Pool:** split test, master_seed **20261013** (reserved here before any data), experiment_id blao_e1.
  - n = 12 [4,4,4] and n = 16 [4,4,4,4]; S0 = dS = 4, r = 2, A = 2.
  - Strata per cell: S1 2,172, S2 2,172, S4 2,171. **6,515 clusters per cell x 3 replicates = 39,090 trials.**
- **Sizing (pilot variance only).** From the BLAO pilot's paired per-trial values of exactly this estimand (awqpe_bl on F-ext vs faithful AWQPE on the upper-bracket shots-only match; all 72 matches valid):
  - eps 0.9: cluster SDs 0.3178 (n12) and 0.3333 (n16), giving n = 1.645^2 (s12^2 + s16^2) / (4 (0.005)^2) = 5,741 per cell.
  - eps_safe: 0.3178 / 0.3001, giving 5,171.
  - The maximum, 5,741, is <= 6,515, so 6,515 is used for parity with C-B, per the user's rule. No C-B, dev or E1 effect was used.
- **CI:** phase-cluster percentile bootstrap within cells, 5,000 resamples (seed 0), 95% and 90%.
- **Test:** one-sided sign-flip within cells, 20,000 random flips (seed 1); **p = (b+1)/(N+1)**, never 0. **Multiplicity:** Holm over {0.9, eps_safe}.
- **Decision, with delta_E = 1 pp fixed before data:**
  - **PASS** iff Holm p < 0.05 and Delta_E >= 1 pp;
  - **FAIL** iff Delta_E <= 0 or 90% UB < 1 pp;
  - otherwise **INCONCLUSIVE**.
  - On PASS, the paper may claim that overlap + boundary-local decoding beats spending the same quantum cost on extra shots with faithful AWQPE. On FAIL, the claim narrows to "the boundary-local decoder improves reconstruction when overlap data are already available".
- **Exclusions:** only trials whose upper-bracket match is unreachable within the frozen cap. They are excluded from the primary and counted. Every other trial counts.
- **Single look;** no interim analysis, no stopping rule. Failed shards are re-run deterministically with `--resume --rerun-failed`. The analysis refuses anything but 1,086/1,086 done, both verification shards PASS, and the frozen config hash.

**Frozen artefacts (code commit fe11e1f4de4fe2000610b557b608d115711cf5dd; tests made robust in 120d796).**
- Config `research/configs/blao_e1.yaml`: config_hash **0ae998392538c646**; sha256 c80d9f6f6f6022cfc6950b2660cf448e563ee600cb7b100dc21fc2ce9a727a50.
- Runner `research/awqpe/run_blao_e1.py`: sha256 f565d32fe15515272c291cc4cc9e18d4e458d271b4d6496a9a42389298c89ed6. It imports only frozen code: P6 baseline_path, match_to_target and run_arm; the pilot blao_arm; dev shards and preflight; the decoders.
- **Analysis** `research/analysis/scripts/summarize_blao_e1.py`: sha256 **c9e939c17a15ed17720280c753a59dfdda2a4badbcebcb0a9ffb86854af4418b**.
  - Command: `python -m research.analysis.scripts.summarize_blao_e1 --run research/results/blao_e1/<run_id> --output blao_e1_confirmatory_D044.json`.
- **Launch:** `python -m research.awqpe.run_blao_e1 --config research/configs/blao_e1.yaml --max-workers 4`, from this decision's commit or a descendant with these files byte-identical.

**Verification.**
- Replica-only main run.
- Pre-selected full-verification shards, drawn by generator(20261013, stable_int("blao_dev_fullverify"), stable_int(cell)):
  - n12: **w4-4-4_c0428**;
  - n16: **w4-4-4-4_c0124**.
- Each must be bit-identical before launch:
  - F-ext and G-ext against P6 run_arm;
  - the shots-only path at row `steps` against P6 run_arm arm B2;
  - the path must be target-independent (a prefix of the uncapped path).
- A mismatch aborts before any shard is scheduled.
- The fresh-pool guard passes against 34,657 prior phase values, including the BLAO dev and C-B pools: min distance 1.5e-9.

**Pre-launch checks (pilot phases / synthetic data only):**
- All three frozen paths are bit-identical at n12 and n16.
- Mismatch injection aborts.
- The upper bracket is the first path point with U >= target, and an unreachable target is invalid.
- Swapping the evaluation truth leaves every trajectory and match unchanged (no leakage).
- The main run is replica-only and deterministic.
- Sign-flip draws are identical to the frozen C-B implementation, and p is never 0.
- Full suite: 191 passed.

**Confirmation.** No E1 trajectory has been computed. No parameter was chosen using the C-B +18.8 pp, dev +19 pp, or any E1 outcome.


### D-045 (2026-10-07): E1 result recorded; experimental data collection CLOSED again
- **E1 ran exactly as frozen by D-044.** Run 20261006T193601Z: 1,086/1,086 shards, 0 failures, 0 exclusions, both verification shards PASS. Raw fingerprint bd2eda25...7663. Analysed once, output sha256 99e6d247...cea9.
- **Result: PASS at both eps.** Delta_E = +14.22 pts [13.72, 14.72] (eps 0.9) and +10.23 [9.77, 10.68] (eps_safe); p = 1/20001, Holm 1.0e-4.
- **The combined-method claim survives.** At equal-or-greater U, overlap (frozen global-EIG placement) + awqpe_bl beats extra shots with faithful AWQPE, in the C-B scope (ideal kernel model; n in {12, 16}; width 4; S0 = dS = 4, r = 2, A = 2).
- **Exploratory, existing C-B data:** awqpe_bl vs frozen grid-MAP D2 on identical trajectories, +3.2 pts (descriptive only; caveat in RESULTS_LOG).
- **E2 is not authorised.** Per the closure stop rule, experimentation freezes on 2026-10-12. No new experiment without a concrete validity problem in a primary claim.


### D-046 (2026-10-07): experiments FROZEN (user decision)
- **The experimental program is frozen as of 2026-10-07.** Tag: `experiments-frozen-2026-10-07`. Provenance: docs/FREEZE_MANIFEST.md, with every run used by the paper, its launch commit, config hash, output hashes, raw fingerprint and evidence class.
- **E1 is the final Class-A experiment** (D-044, PASS per D-045). **E2 is explicitly declined.** BLAO's S0 = 4 scope is a stated limitation, not a pending experiment.
- **Stop rule (closure audit, 2026-10-07).** No further experiment, before the 17 Oct meeting or after it, unless a concrete validity problem is found in a primary claim of the frozen evidence. A new parameter, reviewer speculation, a more complete figure, an interesting question, another noise model, width or eigenstate is never a reason; those become limitations or future work.
- **Operating rule for the paper (Paper C).**
  - Paper C is strictly downstream of this freeze: it may read frozen outputs but must not change the scientific experiment state.
  - Writing ambiguity → fix the writing.
  - Limitation → document it.
  - Open question → future work.
  - Numerical inconsistency → trace it to frozen data and fix the analysis or provenance, never the experiment.
  - A validity problem that changes a primary claim → stop and report to the user.


### D-047 (2026-10-10): D1, deterministic replay of the frozen E1 run and a Bayes-optimal (cell-MAP) decoder; EXPLORATORY, analysis-only (user-authorised research phase, docs/PAPER_C_RESEARCH_OPPORTUNITIES.md)
- **Status.** This adds no experiment. It does not change any frozen run, result, estimand, p-value or decision. Its outputs are EXPLORATORY/DESCRIPTIVE and never confirmatory.
- **Why.** The frozen E1 shards store outcome flags but not per-block counts. The runs are deterministic, because common-random-number streams are derived from the config and the shard. The counts can therefore be regenerated exactly and checked against every stored column.
- **Pre-declared questions** (equal cell weight, phase-cluster percentile bootstrap 95% CI, 5,000 resamples, seed 0; no p-values, no Holm, no decision rule):
  - Q1: cell-MAP exact success on F-ext minus cell-MAP exact success on the shots-only path at the same matched row (U >= U(F)). This asks whether overlap carries more decision-relevant information than extra shots at equal-or-greater cost, independent of the decoder.
  - Q2: awqpe_bl minus cell-MAP on F-ext. This is the gap between the boundary-local decoder and the Bayes decoder on the same data.
  - Q3: cell-MAP minus faithful AWQPE on the shots-only path. This measures how much faithful decoding loses on the comparator.
  - Also reported: the model-based expected success E[max_c pi(c | data)] (uniform prior), and the same quantities for G-ext (descriptive), at eps 0.9 and eps_safe where a decoder depends on eps.
- **Definitions.**
  - cell-MAP: the argmax over n-bit numerators c of the grid posterior mass of cell c. It uses the frozen GridPosterior log-likelihood with a uniform prior and the same cell map as d2_numerator, ((g + 2^(refine-1)) >> refine) mod 2^n.
  - Cell-MAP is Bayes-optimal for exact-numerator success only under the uniform prior and the correct model. The E1 phases come from enriched strata, so cell-MAP is not claimed to be optimal for that mix.
  - The true phase is used only to score.
- **Pilot first.**
  - Replay the D-044 pre-selected verification shard w4-4-4_c0428, using the frozen config dictionary from the E1 manifest and code whose file sha256 prefixes match the manifest.
  - Recompute every stored column and require exact equality with the frozen shard file.
  - Then do the same for w4-4-4-4_c0124.
  - Any mismatch stops D1, and the mismatch is documented. Nothing is repaired or reinterpreted.
- **Full replay** (only if both pilot shards pass): all 1,086 shards. Every shard must reproduce every stored column, or it is excluded and reported.
- **Outputs and storage.**
  - research/results/d1_replay_e1/<run_id>/ (git-ignored shards, with a manifest holding code hashes and a raw fingerprint);
  - research/analysis/tables/d1_decoder_ceiling_EXPLORATORY.json.
  - The frozen E1 run directory is read-only, and its fingerprint is checked before and after.
- **C-B trajectories** are not replayed. E1's F-ext arm already carries both awqpe_ext and awqpe_bl on the same overlap design, so a C-B replay would add nothing to Q1–Q3.


### D-048 (2026-10-10): E-S development pilot: posterior-free overlap with awqpe_bl at larger n; DEV ONLY (user-authorised research phase). Supersedes D-046 for this development pilot only.
- **Scope.** This is a development-split pilot. It cannot support any claim. Any confirmatory test would need its own frozen decision record. Frozen runs P5–P10, Track A, C-B and E1 are untouched, and results go to research/results/es_dev_pilot/.
- **Question.** Without any grid posterior (the classical pipeline is O(n) per trial), does overlap decoded by awqpe_bl beat spending equal-or-greater U-queries on extra chunk shots decoded by faithful AWQPE?
- **Cells.**
  - [4,4,4] (n=12) and [4,4,4,4,4,4,4,4] (n=32).
  - Dev split, master_seed 20261014 (new), strata S1_final_half, S2_boundary and S4_uniform, 100 phases each, 3 replicates.
  - That gives 900 trials and 300 clusters per cell.
- **Arms.** All share common random numbers; the chunk streams are identical.
  - CHUNK: 8 shots on every chunk (uniform; r = 2, S0 = 4).
  - STATIC: CHUNK plus one O-ext batch (v = 1, 4 shots) at every internal boundary. Placement is fixed and uses no data.
  - LOCAL: CHUNK plus one O-ext batch at boundary j if and only if the upper chunk j's top-two raw outcomes are adjacent mod M and C(t2)/C(t1) >= 0.5. This is BLAO design §3.3 U_j with tau1 = 0.5, fixed a priori. It reads only that chunk's counts.
  - SHOTS (comparator): from the CHUNK state, round-robin batches of 4 shots over chunks 0..B-1 (the frozen P6 "uniform" policy semantics), until U >= U(arm). Decoded after every batch.
- **Decoders.**
  - Overlap arms: awqpe_bl (primary) and awqpe_ext (descriptive).
  - SHOTS: faithful AWQPE at the same eps.
  - eps is 0.9 and eps_safe.
- **Metric.** Exact-numerator success. The true phase is used only for scoring; the trigger and allocation functions never receive phi.
- **Estimand.** Delta = P(awqpe_bl exact on arm) - P(faithful exact on SHOTS at the matched point), averaged over clusters with equal cell weight.
  - The UPPER bracket (first SHOTS point with U >= U(arm)) is primary, because it is conservative for the overlap claim.
  - The LOWER bracket (last point with U <= U(arm)) is reported for sensitivity.
  - Phase-cluster percentile bootstrap 95% CI (2,000 resamples, seed 0). There are no p-values. S4-only values are reported descriptively.
- **Implementation checks** (pilot is invalid if any fails):
  1. awqpe_bl with no O-ext shots equals faithful AWQPE on every pilot trial (V1);
  2. the CHUNK state equals the first 8 stream entries per chunk, and the SHOTS path extends the same streams (CRN);
  3. at n = 12 the SHOTS path's U sequence and faithful decodes equal the frozen P6 baseline_path(policy="uniform") on the same context;
  4. the trigger and allocation code has no phi argument.
- **Go/no-go rule** (fixed before any data). Propose a confirmatory test only if, for the arm with the larger eps_safe Delta at n = 32 under the upper bracket:
  - the 95% lower bound of Delta(eps_safe, n = 32, upper) is > 0, AND
  - Delta(eps_safe, n = 12, upper) is > 0.
  - Otherwise record a negative or inconclusive finding. Nothing is tuned towards a positive result.
- **Classical cost.**
  - Record wall-clock decode time per trial.
  - The D2/EIG grid at n = 32 would hold 2^(32+refine) points per trial (refine >= 2: at least 1.4e11 bytes in float64 for a single trial). It is infeasible and is not run.
- **Confirmatory test.** A confirmatory test is NOT authorised by this record.


### D-049 (2026-10-10): ES1, confirmatory test of posterior-free overlap with awqpe_bl at n = 12 and n = 32; protocol FROZEN before any ES1 data (user-authorised research phase). Supersedes D-046 for this experiment only.
- **Basis.** The D-048 development pilot (research/results/es_dev_pilot/20261009T193556Z) met its pre-declared go/no-go rule.
  - The rule selected STATIC as the arm with the larger eps_safe upper-bracket Delta at n = 32: +14.9 pts [10.9, 19.0], 95% lower bound > 0.
  - At n = 12, Delta(eps_safe, upper) was +7.7 > 0.
  - Pilot effects are not used for sizing or for any threshold.
- **Question.** With no grid posterior anywhere (an O(n) classical pipeline), does fixed overlap at every boundary, decoded by awqpe_bl, beat spending equal-or-greater U-queries on extra chunk shots decoded by faithful AWQPE?
- **Arms** (code: research/awqpe/run_es_pilot.py es_shard, unchanged from the pilot):
  - STATIC: 8 shots per chunk, plus one O-ext batch (v = 1, 4 shots) at every internal boundary. Primary; decoded by awqpe_bl.
  - SHOTS: from the same 8-per-chunk state, round-robin batches of 4 over chunks 0..B-1 (the frozen P6 "uniform" semantics). Decoded by faithful AWQPE at the same eps, at the first path point with U >= U(STATIC) (upper bracket, conservative).
  - Descriptive only: LOCAL, awqpe_ext, the lower bracket, and the chunk-only state.
  - Common random numbers throughout. The true phase is used only to score.
- **Metric.** Exact-numerator success.
- **Estimand per test.** Delta = mean over phase clusters of [per-cluster mean awqpe_bl exact (STATIC) - per-cluster mean faithful exact (SHOTS, upper)]. Strata have equal cluster counts, so strata are weighted equally.
- **Family.** n in {12 ([4,4,4]), 32 ([4]*8)} x eps in {0.9, eps_safe}: 4 one-sided tests, Holm over the 4.
- **Sample.**
  - Split test, master_seed 20261015 (new). Strata S1_final_half / S2_boundary / S4_uniform at 5,206 phases each, giving 15,618 clusters per cell.
  - 3 replicates, so 46,854 trials per cell.
  - Sizing used pilot variance only. The largest cluster SD was 0.3798 (n = 32, eps 0.9), so (1.645 x 0.3798 / 0.005)^2 = 15,615 clusters; 15,618 is the next multiple of 3.
- **Inference.**
  - Percentile cluster bootstrap, 5,000 resamples (seed 0), 95% and 90%.
  - One-sided sign-flip of cluster means, 20,000 flips (seed 1), p = (b+1)/(N+1).
- **Decision per test, with delta = 1 pp fixed before data:**
  - PASS iff Holm p < 0.05 and Delta >= 1 pp;
  - FAIL iff Delta <= 0 or 90% UB < 1 pp;
  - otherwise INCONCLUSIVE.
- **Exclusions.** Only trials whose upper-bracket match is unreachable within the stream cap. They are counted. Every other trial counts.
- **Single look.** No interim analysis and no stopping rule. Failed shards are re-run deterministically with --resume --rerun-failed. The analysis refuses an incomplete run or any config hash other than the frozen one.
- **Implementation checks,** asserted in every shard:
  - CRN: the 8-shot chunk state equals the first stream entries;
  - V1: awqpe_bl without O-ext shots equals faithful AWQPE;
  - at n = 12, chunk_index 0, the SHOTS path equals the frozen P6 baseline_path(uniform), both U and faithful decodes.
  - The code takes no phi argument in the trigger or allocation.
- **Fresh pool.**
  - n = 12 test phases: min circular distance 1.5e-9 to the 19,545 BLAO dev, C-B and E1 phases, and 5.4e-9 to the dev pilot.
  - n = 32: 7.1e-8 to the dev pilot.
  - All 15,618 phases per cell are unique.
- **Frozen artefacts** (code commit 87d91280c565ae04fe65bdfa464c47533c552416; sha256 prefixes):
  - research/configs/es_confirm.yaml 16cc063e6d174339, config_hash b33d6b4c224cc407;
  - research/awqpe/run_es_pilot.py 179b8fe7e10b284d;
  - research/analysis/scripts/summarize_es_confirm.py 74d1ea406e07579e;
  - research/awqpe/decode/awqpe_bl.py 82fdbdcec7e5a16f (frozen BLAO decoder, unchanged);
  - research/awqpe/baseline/awqpe.py ade10d261d69de3a;
  - research/awqpe/run_adaptive_shots.py 2063f5127ebc40c8;
  - research/awqpe/phases.py 69770475fa446b41.
- **Commands:**
  - `python -m research.awqpe.run_es_pilot --config research/configs/es_confirm.yaml --max-workers 4`;
  - then `python -m research.analysis.scripts.summarize_es_confirm --run research/results/es_confirm/<run_id>`.
- **Scope of any claim:**
  - ideal kernel model; eigenstate input; 4-bit chunks; 8 shots per chunk plus one 4-shot O-ext batch per boundary;
  - O-ext windows need 5 control qubits, whereas the chunks need 4;
  - round-robin comparator; exact-numerator metric.
- **Not a substitute.** ES1 does not replace C-B or E1, which stay as frozen.


### D-050 (2026-10-10): ES1 result recorded (run exactly as frozen by D-049)
- **Run.** research/results/es_confirm/20261009T194024Z.
  - 626/626 shards, 0 failures; every per-shard implementation check passed (CRN, V1, P6-path equality at n = 12).
  - Raw fingerprint ed7714315544f083940e996da2553a586d18da49689eba957d64d61a36a7374b.
  - Analysed once with the frozen script. Output research/analysis/tables/es1_confirmatory_D049.json, sha256 830b9f5a6e05b849191eb52abcb7928c3254c67ee769b39820399b565b35fe3f.
- **Result: PASS in all 4 tests** (0 exclusions; p = 1/20001; Holm p = 2.0e-4; on average the comparator had 1.41x the U-queries):

| Cell | Delta (pts) | 95% CI | Exact success, awqpe_bl (STATIC) | Exact success, faithful (SHOTS) |
|---|---|---|---|---|
| n12, eps 0.9 | +14.28 | [13.76, 14.79] | 0.792 | 0.649 |
| n12, eps_safe | +9.42 | [8.97, 9.89] | 0.792 | 0.698 |
| n32, eps 0.9 | +24.74 | [24.15, 25.32] | 0.752 | 0.504 |
| n32, eps_safe | +15.99 | [15.45, 16.53] | 0.752 | 0.592 |

- **Descriptive only:**
  - S4 uniform phases (eps 0.9 / eps_safe): n12 +6.63 / +3.72 [3.08, 4.34]; n32 +20.85 / +12.34 [11.47, 13.23].
  - The lower bracket is larger in every cell.
  - Same STATIC overlap decoded by awqpe_ext instead of awqpe_bl: n12 +3.45 / -1.40; n32 -2.50 / -11.25. The gain belongs to the pairing with the boundary-local decoder.
  - LOCAL arm: n12 +10.03 / +5.81 (0.52 overlap batches per trial); n32 +16.52 / +8.63 (1.43 batches).
- **Scope.** Ideal kernel model; eigenstate input; 4-bit chunks; 8 shots per chunk plus one 4-shot O-ext batch per boundary; O-ext windows use 5 control qubits; round-robin comparator; exact-numerator metric. No grid posterior is used anywhere.
- C-B and E1 are unchanged.

### D-051 (2026-10-10): D1 result recorded (EXPLORATORY; analysis-only replay of frozen E1, per D-047)
- **Replay.** research/results/d1_replay_e1/20261009T193140Z. 1,086/1,086 shards reproduce all 38 stored E1 columns exactly; 0 exclusions. Raw fingerprint b45dd2fe5360e4fa3239cf503e430fde1416821e2ef716075713f36c08bccf16. Frozen E1 fingerprint bd2eda25fbf0178e... unchanged before and after.
- **Summary.** research/analysis/tables/d1_decoder_ceiling_EXPLORATORY.json (sha256 9516f31a...), from summarize_d1.py (sha256 8732c39f...). The E1 Delta is reproduced from the replay (+10.23 pts at eps_safe, matching the frozen value).
- **Pre-declared quantities (pooled, equal cell weight, 95% cluster-bootstrap CI):**
  - Q1 cell-MAP(F-ext) - cell-MAP(shots): +0.25 [0.06, 0.45] at both eps.
  - Q2 awqpe_bl - cell-MAP(F-ext): +2.19 [1.64, 2.77] (eps 0.9); +2.22 [1.67, 2.79] (eps_safe).
  - Q3 cell-MAP(shots) - faithful(shots): +11.77 [11.08, 12.47] (eps 0.9); +7.75 [7.10, 8.41] (eps_safe).
- **Finding not anticipated by D-047.** Cell masses come from the frozen likelihood grid with 2^refine points per cell (refine 3 at n=12, 2 at n=16). At n=16 awqpe_bl beats grid cell-MAP by +3.87 [2.95, 4.82] (and by +4.3 on S4 uniform phases), so the grid decoder is not at the Bayes ceiling there. At n=12: Q2 +0.52 [-0.11, 1.15] (S4 -0.20) and Q1 +0.01 [-0.31, 0.30].
- **Added after the full run (descriptive):** a per-register breakdown (by_cell) in the summary JSON. No pre-declared number changed.
- **Interpretation for the paper.** Where the ceiling can be measured (n=12), overlap carries no measurable extra decision-relevant information over equal-or-greater-cost shots; the E1 gain is information faithful AWQPE discards on the shots path, which awqpe_bl recovers from the overlap. At n=16 Q1 is not decoder-independent. No confirmatory claim; C-B and E1 unchanged.
- **Not done (possible follow-up).** A continuous-prior ceiling at n=16 would need finer cell quadrature (replay with refine >= 4); not run.

### D-052 (2026-10-11): D1-R, converged cell-MAP decoder ceiling by quadrature refinement; EXPLORATORY, analysis-only (user-authorised)
- **Why.** D-051 found that grid cell-MAP is not at the Bayes ceiling at n=16, because the frozen grid has 2^2 points per cell there. D1-R recomputes cell-MAP with cell masses converged in the quadrature resolution, so that Q1/Q2 can be stated against a justified approximation of the continuous uniform-prior decoder. Nothing frozen changes; D1 (D-051) outputs are kept as they are.
- **Replay.** The same deterministic replay as D-047, of every E1 shard, with the frozen config and code-hash check, and the same exact-agreement check of all 38 stored columns. In addition, the per-block counts of the F-ext arm and of every step of the shots-only path are captured in memory. Nothing feeds back into any decision.
- **Likelihood.** The ideal model, evaluated through the same block_probabilities path and LOG_FLOOR as the frozen GridPosterior, at dyadic phases with exact integer phase reduction (float64).
- **Cell masses.** Uniform prior. For cell c and level R, mass_R(c) = logsumexp of log L over 2^R points per cell.
  - "grid" rule: the frozen points g/2^(n+R) with cell map ((g + 2^(R-1)) >> R) mod 2^n.
  - "mid" rule: midpoints (2j+1)/2^(n+R+1).
  - Levels: R in {2,3,4,5,6,8,10} at n=16 and R in {3,4,5,6,8,10} at n=12.
- **Candidate cells.** All cells whose frozen-resolution grid mass is >= 1e-6 x the maximum (at least 2, at most 64), taken from the frozen-resolution grid. The refined argmax is taken over the candidates; the frozen-resolution rank of the refined winner is recorded to check the truncation.
- **Validation (required before any interpretation).** At the frozen resolution (R = refine, grid rule), the independent evaluation must reproduce the stored D1 cellmap_exact_F and cellmap_shots_exact_F for every trial. A pilot on shards w4-4-4_c0428 and w4-4-4-4_c0124 must reproduce the stored columns first.
- **Convergence criterion (pre-declared).** Cell-MAP is called converged at level R if (a) grid and mid rules agree on the argmax in >= 99.9% of trials, and (b) the pooled success rate changes by < 0.05 points between R and the next level for both rules. Only a converged level may be described as the Bayes (cell-MAP) ceiling, and only under the uniform prior and the ideal model.
- **Outputs.**
  - research/results/d1r_refine_e1/<run_id>/ (shards plus a manifest with code hashes, runtime and peak memory per shard);
  - research/analysis/tables/d1r_ceiling_convergence_EXPLORATORY.json.
  - Quantities: Q1 and Q2 per register at every level (equal cell weight, phase-cluster bootstrap 95% CI, 5,000 resamples, seed 0). No p-values, no decision rule, no confirmatory claim.

### D-053 (2026-10-11): ES1 independent audit and classical-cost profile; analysis-only (user-authorised)
- **Scope.** Read-only checks of the frozen ES1 run (D-049/D-050). No new experiment, no retuning, and no change to any ES1 estimand, test or decision. Scripts: research/analysis/scripts/es1_audit.py and es_profile.py.
- **A. Code identity.** The current sha256 prefixes of run_es_pilot.py, es_confirm.yaml, summarize_es_confirm.py and awqpe_bl.py equal D-049's. git shows no change to them since 87d9128. (The run manifest is marked dirty because of uncommitted manuscript files at launch; it records no per-file hashes.)
- **B. Deterministic replay.** All 626 ES1 shards were re-run with the committed code; every stored column except the two wall-clock timing columns is identical (193 s CPU).
- **C. Ledger from first principles.** U per shot = sum over the block's powers 2^(k+p).
  - Chunks: 15 x 16^j. O-ext (offset 4j, 5 qubits): 31 x 16^j.
  - The stored u_arm equals 8 x sum(u_chunk) + 4 x sum(u_oext) for every STATIC trial.
  - The comparator cost at the matched point equals the round-robin ledger, with upper >= arm >= lower in every trial.
  - The comparator stops after exactly B batches in every trial (3 at n=12, 8 at n=32): one extra 4-shot batch on every chunk. U ratio 1.409 upper, 0.969 lower.
  - O-ext uses 5 control qubits against 4 for chunks. Its largest power is 2^(n-4) against 2^(n-1) for the chunks, so overlap does not increase maximum depth.
- **D. Estimates.** The primary Delta recomputed independently as a cluster mean and as a stratum-weighted mean agrees with the frozen values to floating-point precision. Strata have 5,206 clusters each, phase ids are unique across strata, and there are 3 replicates per phase.
- **E. Classical cost (synthetic phases from seed 20261099; timing only).**
  - The awqpe_bl and faithful decoders scale linearly in n: log-log slopes 1.09 and 1.06 over n = 12..52 (minimum of 15 interleaved repeats), about 0.8 to 3.7 microseconds per trial (vectorised).
  - Shard memory is linear (4.8 MB to 20.7 MB for 1,000 trials, n = 12..48).
  - The comparator path, decoded after each of B batches, is O(n^2), but this is evaluation scaffolding, not part of either method.
  - Limits: the int64 numerator limits the implementation to n <= 62, and float64 phases limit the simulator's outcome fidelity above about n = 40. Neither affects n <= 32.
- **D-052 amendment (2026-10-11, before any full-run result was examined).** The first full launch stored only per-level correct/incorrect flags. That cannot verify convergence criterion (a), agreement of the chosen cell between the rules. It was stopped after about 66 n=12 shards, kept as research/results/d1r_refine_e1/20261011T125844Z_ABORTED_no_winner_columns (not analysed), and relaunched with the winning cell stored per level and rule. Nothing else changed.
- **D-052 amendment 2 (2026-10-11).** Declared after a dry run of the summary on the first 20 n=12 shards (all stratum S1, near-tie). There, the mid-rule winners were identical at every level from R=3 to R=10, and the grid rule disagreed with them on 0.5% of trials at R=10, all near-ties. The grid rule weights the cell's left edge (first order), so near-ties may keep criterion (a) from being met even when the cell masses are accurate. Nothing in D-052 is changed. A further independent check is added: on a fixed sample of 4 shards per register (evenly spaced over the sorted shard ids), each candidate cell's mass is computed by Gauss-Legendre quadrature with N in {32, 64, 128} nodes, evaluating the likelihood at non-dyadic phases directly, and its argmax is compared with the mid and grid winners at every level. The full-run summary reports criterion (a)/(b) exactly as pre-declared. Gauss-Legendre agreement is reported alongside it as validation evidence; it does not replace the criterion.

### D-054 (2026-10-11): D1-R result recorded (EXPLORATORY; per D-052 and its amendments)
- **Run.** research/results/d1r_refine_e1/20261011T131217Z: 1,086/1,086 shards reproduce all 38 stored E1 columns and the stored D1 cellmap columns exactly. Raw fingerprint 880278731d32262938fa69423ceba452bcb180c9d8676cb202e5631991ef6425. Cost 150,254 CPU-s (41.7 CPU-h), 13,679 s wall on 11 workers, peak 1.31 GB per worker. Float64, exact integer phase reduction, LOG_FLOOR as frozen. Candidate truncation: maximum frozen-resolution rank of the R=10 winner is 2 (n=12) and 7 (n=16), against a cap of 64.
- **Pre-declared convergence criterion: NOT MET at any level.** Grid/mid agreement reaches only 99.84% (n=12) and 99.88% (n=16) at R=10, the highest level, below 99.9%, and there is no higher level to compare with. This is recorded as a failure of the criterion as declared.
- **Supporting evidence (not a substitute for the criterion).**
  - The mid-rule winners change across levels in at most 6 of 19,545 trials per path and register, i.e. near-exact ties.
  - The mid-rule success rates are identical to 4 decimals at every level.
  - The grid rule approaches them from below (R=8 to 10 changes are at most 0.05 points; at R=10 it is within 0.06 points of the mid rule).
  - In the declared Gauss-Legendre sample (564 trial-paths), the mid winners equal GL128 at every level and GL32/64/128 agree.
  - On this evidence the mid-rule cell-MAP is treated as an accurate approximation of the uniform-prior Bayes decoder. The paper must state that the pre-declared criterion was not met and why.
- **Results (mid rule, R=10; equal-weight phase-cluster bootstrap 95% CI; descriptive).**

  | Register | Cell-MAP, F-ext | Cell-MAP, shots | awqpe_bl | Q1 = cell-MAP F - cell-MAP shots | Q2 = awqpe_bl - cell-MAP F (eps 0.9) | awqpe_bl - cell-MAP shots |
  |---|---|---|---|---|---|---|
  | n=12 | 0.8299 | 0.8321 | 0.8113 | -0.23 [-0.54, 0.09] | -1.86 [-2.18, -1.55] | -2.09 [-2.49, -1.68] |
  | n=16 | 0.8299 | 0.8331 | 0.8009 | -0.32 [-0.64, -0.01] | -2.90 [-3.23, -2.56] | -3.22 [-3.65, -2.79] |

  - S4 (uniform phases): Q2 -2.23 / -3.09; Q1 -0.35 / -0.23.
- **What changes relative to D-051.**
  - D-051's n=12 reading (awqpe_bl within +0.52 of cell-MAP, "close to the ceiling") is withdrawn. The frozen grid decoder was itself about 2.4 points below the converged decoder at n=12 (first-order quadrature, 2^3 points per cell). The D-051 numbers stay as recorded, as a frozen-grid analysis.
- **Interpretation for the paper (exploratory).**
  - (i) Overlap carries no more decision-relevant information than the equal-or-greater-cost shots path, and slightly less at n=16.
  - (ii) awqpe_bl is not Bayes-optimal: it falls 1.9 to 2.9 points below the converged Bayes decoder on the same overlap data.
  - (iii) Within E1's own pipeline, which already holds a grid posterior for placement, Bayes cell-MAP decoding of the shots-only data would beat overlap plus awqpe_bl by 2.1 to 3.2 points.
  - The E1 gain is therefore a gain over faithful AWQPE decoding, not over the best use of the posterior that E1's controller already computes. The practical case for awqpe_bl rests where no posterior is affordable (ES1).
  - E1, C-B and ES1 confirmatory results are unchanged.
- **D-054 correction (2026-10-12).** "At most 6 of 19,545 trials" above summed level-pair differences and so counted the same trial more than once. Counted per trial (cell chosen at any level differs from the R=10 choice), the mid-rule changes are 1 (F) and 1 (S) at n=12, and 0 (F) and 1 (S) at n=16. Recorded in the D1-R summary as mid_winner_changes.

### D-055 (2026-10-13): A1, approximate-Bayes replay of the frozen ES1 n=12 trajectories; EXPLORATORY, analysis-only (approved research plan)
- **Scope.** This reads the frozen ES1 run (D-049/D-050). It changes no ES1 estimand, test or decision. Its outputs are exploratory and are not added to the manuscript before the 17 Oct meeting.
- **Reconstruction.**
  - Every n=12 ES1 shard is first re-run with the committed es_shard, and all stored non-timing columns must match the frozen shard.
  - The per-block outcome streams are then rebuilt exactly as in es_shard (same seed derivation, make_streams, block order and jitter stream).
  - STATIC counts = first 8 chunk entries plus the first 4 O-ext entries per boundary.
  - SHOTS counts at the upper match = first 8 + 4 x (round-robin batches on that chunk up to k_up) entries.
  - Validation, per trial: awqpe_bl on the rebuilt STATIC counts must equal the stored bl_exact, and faithful AWQPE on the rebuilt SHOTS counts must equal the stored shots_exact_up, at both eps. Any mismatch excludes the shard and is reported.
- **Bayes decoder.** As in D-052, the uniform-prior ideal model and LOG_FLOOR as frozen.
  - Candidates are cells within 1e-6 of the maximum (2 to 64) on a refine-3 grid.
  - Midpoint-rule cell masses at R = 6 and R = 8, plus the grid rule at R = 3 for reference.
  - Gauss-Legendre (128 nodes) on a fixed sample: shards with chunk_index divisible by 25.
- **Agreement check.** R=6 and R=8 midpoint winners agree in at least 99.9% of trials, and the GL sample agrees in at least 99.9%. If either fails, it is reported and the values are not called accurate.
- **Quantities.** Per eps, equal-weight phase-cluster bootstrap 95% CI (5,000 resamples, seed 0), S4 descriptive; no p-values:
  - Bayes(STATIC) - Bayes(SHOTS);
  - awqpe_bl(STATIC) - Bayes(STATIC);
  - awqpe_bl(STATIC) - Bayes(SHOTS);
  - Bayes(SHOTS) - faithful(SHOTS).
- **Outputs.** research/results/es1_bayes_replay/<run_id>/ and research/analysis/tables/es1_bayes_n12_EXPLORATORY.json.
- **D-055 result (2026-10-13).**
  - **Run.** research/results/es1_bayes_replay/20261012T194417Z: 313/313 n=12 shards. Every stored non-timing ES1 column was reproduced, and the rebuilt counts re-decode to the stored awqpe_bl and faithful outcomes in every trial. Raw fingerprint b18aea81db7263c14aaf539d936f603b4f226535cbb02a60c5d4d0de99d4aebb. Summary es1_bayes_n12_EXPLORATORY.json (sha256 33690b89...). Cost: 2,263 CPU-s, 229 s wall on 10 workers.
  - **Accuracy.** mid R6 and R8 winners agree in 100% of trials; GL128 agrees with mid R8 in 100% of 1,950 sampled trials; the frozen-style grid R3 agrees in only 88.6%.
  - **Results (46,854 trials, 15,618 clusters, equal weight; exploratory):**
    - Bayes(STATIC) - Bayes(SHOTS) = -0.44 pp [-0.73, -0.14];
    - awqpe_bl - Bayes(STATIC) = -2.00 [-2.22, -1.78];
    - awqpe_bl - Bayes(SHOTS) = -2.45 [-2.76, -2.12] (S4 -2.78);
    - Bayes(SHOTS) - faithful(SHOTS) = +16.72 (eps 0.9) / +11.87 (eps_safe);
    - the ES1 Delta reproduces (+14.28 / +9.42).
  - **Reading.** The D1-R pattern holds for ES1's static overlap and round-robin comparator at n=12. Where a Bayes decoder is affordable, the shots alone decoded by it beat overlap decoded by awqpe_bl. ES1's practical value is confined to pipelines without a posterior.

### D-056 (2026-10-13): A2, trellis (finite-precision chain) cell-MAP decoder; prototype and validation, EXPLORATORY, analysis-only
- **Derivation.** docs/TRELLIS_FEASIBILITY_REPORT.md §2. The windowed likelihood is an exact chain in the partial phases r_l (after the half-cell shift psi = phi + 2^-(n+1)). The D-bit state transition is exact; the only approximations are midpoint evaluation of the emissions (error <= 2^-(D+1)) and a 2^(D-4)-bin rule for the residual. The target is cell-MAP (marginal MAP), implemented exactly on the truncated model by summing residual groups before maximising digits. Viterbi (joint MAP) is a contrast only.
- **Gate 1, tiny instances.** Before any frozen data is used:
  - (a) the DP objective and argmax equal a brute-force enumeration of the same truncated model for every cell (n = 8, 12; D = 8, 12, 16; synthetic counts including edge phases, zero-count blocks, wrap phases and O-ext blocks); max |log-mass difference| <= 1e-9;
  - (b) as D grows, the truncated-model cell-MAP agrees with 128-node Gauss-Legendre cell-MAP on the exact model.
  - Any failure of (a) stops A2.
- **Gate 2, E1 validation (thresholds from docs/NEXT_RESEARCH_PLAN.md, unchanged).**
  - Fixed sample: 20 shards per register, evenly spaced over the sorted shard ids, replayed with d1r_refine._hooked_replay. Every stored E1 column must match.
  - Compare the trellis cell-MAP on F-ext and on the shots-only path against the D1-R midpoint R10 winners (F_win_R10_mid, S_win_R10_mid).
  - **GO** only if, at D = 16, both n = 12 and n = 16 have exact-success rates within 0.3 pp of the reference and selected-cell agreement >= 99%, for each path. D = 8 and 12 are reported, not used for the decision.
  - The reference is an accurate approximation, not certified (D-054). It is described as such.
- **Gate 3, ES1 n = 32 (only on GO).**
  - Rebuild all 313 n=32 ES1 shards (es1_bayes_replay.rebuild, with the stored-outcome checks of D-055). Decode STATIC and SHOTS with the trellis at D = 8, 12, 16.
  - Compare with the stored bl_exact and shots_exact_up (equal-weight cluster bootstrap, 95% CI). Report runtime and memory. No p-values.
  - Interpretation rule from the plan: trellis-Bayes on SHOTS beating awqpe_bl on STATIC by > 1 pp means ES1's posterior-free niche does not survive under the tested conditions.
- **Locations.** research/analysis/prototypes/ (code), research/tests/test_trellis_prototype.py, research/results/trellis_e1_validation/, research/results/trellis_es1_n32/, research/analysis/tables/trellis_*_EXPLORATORY.json.
- **D-056 Gate 1 (2026-10-13).** (a) PASS: the DP objective equals brute-force enumeration of the truncated model to <= 7e-15 and the argmax is identical on every non-tied trial (n=8, D=8/12/16; n=12, D=8/12; n=16, D=8 (two digit drops) and D=12; synthetic data with edge, wrap and zero-count blocks). research/tests/test_trellis_prototype.py: 16/16 pass. (b) Convergence to exhaustive GL128 cell-MAP: >= 99% at n=8, D=16 (test); the larger n=8/12 sweep was still running when Gate 2 started.
- **D-056 Gate 2 result (2026-10-13).** **GO.**
  - Run research/results/trellis_e1_validation/20261012T204105Z: 40/40 sample shards replay every stored E1 column. Fingerprint 08aaf083ae5c74bc010a46cb98c280bced67c1ab7a40be2c90e97c0d31765b94; summary trellis_e1_validation_EXPLORATORY.json (sha256 7bfc2d256ad5e42d...).
  - At D=16, against the D1-R midpoint reference: n=12 F 100.0% agreement and +0.00 pp; n=12 S 100.0% and +0.00; n=16 F 100.0% and +0.00; n=16 S 100.0% and +0.00. D=12 would fail at n=16 F (+0.42 pp, 99.30%); D=8 fails more widely.
  - **Caveat.** At D=16 with n <= 16 the state holds every digit, so Gate 2 validates the emission and residual approximation (resolution 2^-17 per level) but not the digit-dropping that n=32 needs. Dropping is exact by Gate 1a; its accuracy is governed by the same per-level bound, but n=32 has twice the levels.
- **D-056 amendment 3 (declared before Gate 3).** An internal convergence check at n=32 is added: D=20 on two fixed ES1 n=32 shards (the first and the middle of the sorted ids), in a single process because the tables are large. Report D16-versus-D20 cell agreement on both arms. Gate 3's interpretation rule is unchanged.
- **D-056 Gate 3 result (2026-10-13). EXPLORATORY; no p-values.**
  - **Run.** research/results/trellis_es1_n32/20261012T204523Z: 313/313 n=32 ES1 shards. Every stored non-timing column was reproduced, and the rebuilt counts re-decode to the stored awqpe_bl and faithful outcomes. Fingerprint f32edb04921e81eb2ab5382ff2303ced15776d205fc8f8adaabde392ef0225e2; summary trellis_es1_n32_EXPLORATORY.json (sha256 9b185e45452aa3bb...). Cost: 505 s wall on 8 workers, 4,013 CPU-s, peak 471 MB per worker; D=16 runs at 38.9 ms per trial-path (median).
  - **Success at D=16 (46,854 trials, 15,618 clusters):**
    - trellis on STATIC 0.8169; trellis on SHOTS 0.8003;
    - awqpe_bl 0.7519 (both eps);
    - faithful on SHOTS 0.5044 (eps 0.9) / 0.5920 (eps_safe).
  - **Differences (equal-weight cluster bootstrap 95% CI):**
    - trellis(SHOTS) - awqpe_bl(STATIC) = +4.84 pp [4.47, 5.22] (S4 +5.79);
    - awqpe_bl - trellis(STATIC) = -6.50 [-6.78, -6.22];
    - trellis(STATIC) - trellis(SHOTS) = +1.66 [1.35, 1.97], with SHOTS using 1.41x the STATIC U-queries;
    - trellis(SHOTS) - faithful(SHOTS) = +29.59 (eps 0.9) / +20.83 (eps_safe).
  - **D sensitivity.** D=12 versus D=16 cell agreement 99.38% (STATIC) and 99.52% (SHOTS), with rates within 0.04 pp. D=8 versus D=16: 93.8% / 94.0%.
  - **Amendment-3 check.** research/results/trellis_es1_n32_D20check/ (fingerprint above): D=16 versus D=20 agreement 100% on both arms, on both fixed shards (600 trial-paths), with identical success. D=20 costs 0.18-0.58 s per trial-path and 4.2 GB.
  - **Interpretation (rule declared in D-056).** trellis(SHOTS) beats awqpe_bl(STATIC) by more than 1 pp, so under the tested conditions ES1's posterior-free practical niche does not survive at n=32: a linear-time approximate-Bayes decoder is affordable and better on the cheaper comparator data.
  - **New exploratory observation.** At n=32, overlap decoded by the trellis beats more expensive extra shots decoded by the trellis (+1.66 pp); at n=12 the Bayes comparison went the other way (-0.44 pp, D-055). This is post hoc and needs a pre-registered test before any claim.
- **Scaling profile.** trellis_profile_EXPLORATORY.json (synthetic, timing only): log-log slope in n is 1.22 / 0.82 / 0.81 at D=8/12/16 (n=12..60). At D=16 the cost is 4.3 ms per trial at n=12 and 16.9 ms at n=60; tables are 56 MB to 344 MB.
  - D20-check fingerprint 3336b89290aec996c699bdd961be120e512e80d5d9a58116710024dbf62a711c; profile JSON sha256 d7748e6a4670d5e5...

### D-057 (2026-10-13): ES2 development pilot (dev split only): does overlap's value under trellis decoding change with n? EXPLORATORY; no claim
- **Why.** D-055 and D-056 suggest that, under near-Bayes decoding, overlap is roughly neutral at n=12 (-0.44 pp) and positive at n=32 (+1.66 pp). Those are two frozen points from different pools. Before any confirmatory ES2 can be proposed, the trend, effect sizes and cluster variances need development-split estimates. The pilot generates new simulated data on the **development split only**; it can support no claim, and any confirmatory ES2 would use a fresh test pool and its own frozen record.
- **Configuration** (embedded in research/analysis/prototypes/es2_dev_pilot.py; no new file under research/configs):
  - experiment_id es2_dev_pilot; master_seed 20261021 (not used before); split dev; strata S1_final_half, S2_boundary, S4_uniform; 100 phases per stratum; 3 replicates;
  - partitions [4]*B for n in {12, 16, 24, 32, 40};
  - 8 chunk shots, batch 4, max_extra_batches_per_chunk 8, local_tau 0.5 (the ES1 design, generated by the committed es_shard).
- **Arms.** As ES1, from es_shard: STATIC overlap (one 4-shot O-ext per boundary) and SHOTS (round-robin to the first U >= U(STATIC)).
- **Decoders.** awqpe_bl and faithful as recorded by es_shard; trellis cell-MAP (prototype) at D = 12 and 16 on STATIC and on SHOTS at the upper match. The rebuilt counts must re-decode to es_shard's awqpe_bl and faithful outcomes.
- **Quantities per n** (descriptive; equal-weight phase-cluster bootstrap 95% CI, 5,000 resamples, seed 0; cluster SDs for sizing; no p-values):
  - P1 = trellis(STATIC) - trellis(SHOTS);
  - P2 = trellis(SHOTS) - awqpe_bl(STATIC);
  - P3 = trellis(STATIC) - awqpe_bl(STATIC);
  - the U ratio;
  - D12-versus-D16 agreement.
- **Use.** This only informs whether to propose a confirmatory ES2 to Alok, and with what cells and size. Outputs: research/results/es2_dev_pilot/<run_id>/ and research/analysis/tables/es2_dev_pilot_DEV.json.
- **D-057 result (2026-10-13). DEV ONLY; exploratory.**
  - **Run.** research/results/es2_dev_pilot/20261012T212630Z: 60/60 shards; every rebuild re-decodes to es_shard's outcomes. Config sha256 2ac02cdd7c4ad70c; fingerprint c2badf60a71f86f42eafd951b4b3eeb0571c002468842ce09be5b34e268deefb; summary es2_dev_pilot_DEV.json (sha256 338d034c01b1e0dc...). 111 s wall on 8 workers.
  - **Design.** 900 trials and 300 clusters per n; U ratio 1.409 at every n; D12 versus D16 agreement >= 99.0%.

  | n | P1 = trellis(STATIC) - trellis(SHOTS) | P2 = trellis(SHOTS) - awqpe_bl | P3 = trellis(STATIC) - awqpe_bl |
  |---|---|---|---|
  | 12 | -0.89 [-3.11, 1.22] | +3.44 [1.00, 6.00] | +2.56 |
  | 16 | 0.00 [-2.33, 2.22] | +2.67 [0.22, 5.22] | +2.67 |
  | 24 | +1.89 [-0.22, 4.00] | +3.44 [0.89, 6.00] | +5.33 |
  | 32 | +3.11 [0.78, 5.44] | +4.11 [1.33, 6.89] | +7.22 |
  | 40 | +1.44 [-1.11, 3.89] | +7.56 [4.44, 10.56] | +9.00 |

  - Cluster SDs for P1 are 0.19-0.22, so a 95% half-width of 0.5 pp needs about 5,400-7,600 clusters per cell.
  - **Reading.** P2 > 0 at every n (the trellis on the cheaper-for-overlap comparator's shots beats awqpe_bl), consistent with D-056. P1 is near zero at n <= 16 and positive in point estimate at n >= 24, but only n=32 excludes zero at this size. Consistent with, but not establishing, overlap's value growing with n under near-Bayes decoding.
- D-056 Gate 1(b) result: trellis_gate1b_EXPLORATORY.json. D=16 agrees 100% with exhaustive GL128 cell-MAP (n=8: 300 trials; n=12: 60); D=12: 100%/98.3%; D=8: 98.0%/96.7%; GL64=GL128 100%; Viterbi agrees 99.3%/98.3% and has lower success.
- **D-056 amendment 4 (2026-10-13, declared before running).** Cross-implementation check: trellis cell-MAP (D=16) on the frozen ES1 n=12 records, against D-055's midpoint R8 winners (static_mid8, shots_mid8) on all 313 shards. Report cell agreement and success difference for both arms. Validation only; no new estimand.
- **D-056 amendment 4 result.** Trellis D=16 versus D-055 midpoint R8 on all 46,854 ES1 n=12 trials: STATIC 100.000% cell agreement; SHOTS 99.998% (1 trial). Success 0.8122/0.8122 (STATIC) and 0.8167/0.8167 (SHOTS). Two independent Bayes implementations agree. trellis_es1_n12_crosscheck_EXPLORATORY.json (sha256 0aa006ca3061ce23...); 140 s on 8 workers.

### D-058 (2026-10-14): independent audit of D-054 to D-057 (read-only; docs/TRELLIS_AUDIT_2026-10-14.md)
- **Verdict: PASS WITH CAVEATS.** All 20 fingerprints, shard counts, summary hashes and the 255 tests verify. The n=32 populations, metric and costs match the frozen ES1 columns exactly. No frozen data, configuration, approved asset or manuscript changed.
- **Errata, appended; earlier entries are left as written.**
  - (1) D-056 Gate 3 "better on the cheaper comparator data" and D-057 "cheaper-for-overlap comparator" reverse the cost direction: the SHOTS arm uses 1.41x the STATIC U-queries. Correct reading: trellis(SHOTS) - awqpe_bl(STATIC) = +4.84 pp is on the *more expensive* data; the cost-free decoder comparison is trellis(STATIC) - awqpe_bl(STATIC) = +6.50 pp on identical data.
  - (2) The trellis report's "O(2^D) working memory per trial" is wrong for this implementation: it is O(n*2^D) per trial plus O(n*2^D*M) cached tables (table construction O(2^D*M^2) per level and width, once).
  - (3) The missing Gate 1b summary hash: trellis_gate1b_EXPLORATORY.json sha256 ececd025f9d0366f...
  - (4) The D16-versus-D20 check covers S1 and S2 shards only.
- **New descriptive finding from the audit.** At n=32, P1 = trellis(STATIC) - trellis(SHOTS) is stratum-heterogeneous: S1 -0.04 [-0.73, 0.65]; S2 +3.24 [2.78, 3.71]; S4 +1.77 [1.37, 2.19]. It is stable across replicates (1.59-1.70).

### D-059 pre-entry (2026-10-22): Stage 1 overlap tooling (research/overlap/); no experiment
- **What.** Build and test a general overlap toolkit in a new package `research/overlap/` (geometry, likelihood, generalised trellis with marginals, Chernoff numbers, carry-aware top-2 stitching, common-random-number simulator with exact phase reduction, allocation policies, Aer circuit builder), plus `research/analysis/scripts/stage1_validate.py` and `docs/STAGE1_REPORT.md`. Plan: Stage 1 of the plan approved on 19 Oct (docs/OVERLAP_THEORY.md is Stage 0).
- **Not.** No experiment, no data campaign, no claim, no new estimand. Synthetic data only at unit scale (development seeds); the frozen ES1 n=32 shards are rebuilt read-only for a backward-compatibility check only. No edit to research/awqpe/**, research/configs/**, frozen runs, Paper A/B/C sources or assets. Nothing named AWQPE except the faithful baseline.
- **Acceptance checks (all must pass; any failure stops Stage 1 and is reported).**
  1. Exactness: generalised trellis = brute force (<= 1e-9 log-mass, same argmax) for m = 2..6, t = 0..m-1 and O-ext, n <= 12, D in {8, 12, 16}.
  2. Convergence: D = 16 agrees with exhaustive Gauss-Legendre cell-MAP on >= 99% of 200 synthetic trials per geometry, n <= 12.
  3. Backward compatibility: identical cells to the 4-bit prototype on >= 10 rebuilt frozen ES1 n=32 shards (all 313 if time allows: success 0.8169 STATIC / 0.8003 SHOTS at D = 16).
  4. Stitching: infinite-shot mode reproduces Stage 0 Theorem 1; at finite shots on [4]^B (t = 0 + O-ext) no worse than awqpe_bl on 2,000 dev-like synthetic trials (sanity check, not a claim).
  5. Marginals sum to 1 and equal brute-force posteriors to 1e-9 on tiny n.
  6. Allocation: informed policy never reads phi (firewall test), deterministic given seeds, per-decision runtime at n = 40, m = 4 reported and < 1 s per trial-decision.
  7. Precision: exact-reduction simulator matches float64 to 1e-12 at n <= 30; at n = 40 differs only where float64 is known to fail.
  8. Circuits: statevector = kernel to 1e-12 (m = 2..7, several k); Aer readout and jitter checks pass chi-square at alpha = 0.01, Holm-corrected.
  9. Integrity: all existing tests plus new ones pass; frozen-path diff 0; all 20 FREEZE_MANIFEST fingerprints re-verify.
- **D-059 result (2026-10-22). Stage 1 tooling; no experiment.** All 9 acceptance checks PASS (research/analysis/tables/stage1_validation.json; docs/STAGE1_REPORT.md).
  - (1) trellis = brute force on 90 cases (m = 2-6, every t, O-ext, D = 8/12/16), max log-mass error 3.6e-15; (2) D = 16 = exhaustive GL128 cell-MAP on 100% of 200 trials in all 25 geometries; (3) all 313 frozen ES1 n=32 shards decode to the stored prototype cells, success 0.8169 STATIC / 0.8003 SHOTS at D = 16; (4) infinite-shot stitching reproduces Theorem 1, finite-shot stitch_top2 >= awqpe_bl on 2,001 dev trials at n = 12/16/32 (sanity check, not a claim); (5) marginals = brute force to 1.8e-14; (6) firewall, determinism, 0.013 s (D=12) / 0.16 s (D=16) per trial-decision at n = 40, m = 4; (7) exact reduction = float64 at n <= 30, within float resolution at n = 40; (8) statevector = kernel to 2.6e-14, 18 Aer readout/jitter tests not rejected (Holm, alpha 0.01); (9) 349 tests pass, 20/20 fingerprints match, frozen paths unchanged.
  - Open for the user: allocation D (12 vs 16), the O-ext stitching union rule, the informed-score approximation, the Aer jitter test method. Stage 2 not started.

### D-060 pre-entry (2026-10-22): Stage 2 overlap development study (dev split only; no confirmatory test)
- **Approved plan:** C:\Users\sanja\.claude\plans\plan-and-proceed-with-synchronous-lamport.md (user approval 2026-10-22). Uses the Stage 1 toolkit (D-059). Stage 3 (one frozen test) will be D-061 and is not part of this record.
- **User choices:** decode at D = 16, allocate at D = 12; the O-ext union stitching rule; the I(Y;G)/U informed score; the one-shot-per-draw Aer jitter test; primary aim overlap versus best shots; compute cap 10 CPU-h; noise = analytic grid + Aer check at n <= 12.
- **Pool.** fresh_phase_pool, split dev, master seed 20261023 (fresh), strata S1_final_half / S2_boundary / S4_uniform, 300 phases each, 1 replicate (900 clusters per cell). A pool is generated per partition (make_phase_table keys on widths).
- **Grid.** [m]^B for (m; n): (2; 12, 24, 40), (3; 12, 24, 39), (4; 12, 24, 40), (5; 10, 20, 40), (6; 12, 24, 36).
- **Common state.** 8 shots on every chunk; every extra batch is 4 shots; CRN streams of research/overlap/sim.py keyed by (master seed, phase key, replicate, window).
- **Arms.** BASE (chunks only); EXT (one O-ext (k_j, m+1) batch at every boundary); SH1 / SH2 (one shifted window (K-m+t, m) batch at every boundary, t = 1, 2; SH2 for m >= 3); RHO (O-ext batch only where allocate.rho_rule on the BASE counts says overlap; e* = e_star(m, "ext") with the cell's noise for readout/jitter cells and ideal e* otherwise); INF-ALL (allocate.Informed, D = 12, over chunks + all O-ext + all t = 1 windows, until U >= U(EXT)).
- **Comparators.** SHOTS-RR (round-robin chunk batches) and SHOTS-INF (Informed, D = 12, chunks only), from the BASE state, each until U >= the largest arm U of the trial. Informed policies make at most 8B decisions per trial; if the target is not reached by then, remaining batches go round-robin over the chunks (declared safeguard; its use is counted and reported).
- **Matching.** For every overlap arm X and comparator C: the first step with U >= U(X) (primary, upper bracket) and the last with U <= U(X) (lower bracket, EXT only, descriptive). Unreachable matches are excluded and counted.
- **Decoders.** Primary: trellis cell-MAP, D = 16, noise-aware. Secondary: stitch_top2 (overlap arms); faithful AWQPE at eps 0.9 and eps_safe (SHOTS arms at the EXT match and BASE); awqpe_bl on EXT (at non-4-bit boundaries it applies the awqpe_ext rule, as frozen). D = 20 descriptive check on EXT and SHOTS-INF@EXT for (m, n) in {(3, 24), (4, 24)}, one shard per stratum.
- **Noise sub-grid.** (m; n) in {(3; 12, 24), (4; 12, 24), (5; 10, 20)} x {readout 1%, readout 3%, fixed jitter 0.01, fixed jitter 0.02, per-query depolarising with gamma = -ln(1 - lambda)/q(top chunk) for lambda = 0.05, 0.2}; the ideal cells are shared with the main grid; decoders and policies know the noise model.
- **Aer check (n <= 12).** Per-window distributions for chunk, O-ext and shifted windows, m = 2..6, small offsets: readout and jitter chi-square (Holm, alpha 0.01) and gate-level depolarising by repetition (fitted lambda vs the per-query law, TV of the best global fit; descriptive). End-to-end: n = 8, m = 4, EXT and SHOTS-RR, Aer-sampled counts with readout noise vs kernel-sampled counts, trellis success difference with a cluster-bootstrap CI.
- **Estimands (all descriptive; equal-weight phase-cluster bootstrap 95% CI, 5,000 resamples, seed 0; no p-values).**
  - Primary family: Delta(X, C) = P(trellis exact | X) - P(trellis exact | C at the first U >= U(X)), X in {EXT, SH1, SH2, RHO, INF-ALL}, C in {SHOTS-INF (key), SHOTS-RR}; per (m, n, noise), pooled over strata (equal weight) and per stratum; with the U ratio.
  - Secondary: trellis - stitch_top2 and trellis - awqpe_bl on EXT (identical data); trellis - faithful on SHOTS; D = 16 vs D = 20 agreement; lower bracket; informed safeguard use.
  - Theory checks (OVERLAP_THEORY section 4.4): stratum ordering S2 > S4 > S1 ~ 0; per-boundary EXT vs SHOTS-INF gain binned by the true |r - 1/2| at that boundary (crossover near e* ~ 0.17); EXT ~ SH1; jitter removes the advantage; observed preference vs chernoff.predicted_preference at the true r.
  - Sizing: cluster SDs per estimand and clusters needed for a 95% half-width of 0.5 pp per candidate Stage 3 cell.
- **Procedure.** Code + tests + summary script committed before data. Pilot (2 shards per cell) checks the pipeline only; no design change from its numbers except documented bug fixes. If the pilot projects more than 10 CPU-h, phases per stratum drop to 200 (recorded before the full run). Outputs: research/results/overlap_stage2_dev/<run_id>/, research/analysis/tables/overlap_stage2_DEV.json, docs/STAGE2_REPORT.md, docs/STAGE3_PROTOCOL_DRAFT.md (not frozen). Then stop and report.
- **D-060 amendment 1 (2026-10-22, before the full run; contingency as pre-declared).** Pilot research/results/overlap_stage2_dev/20261022T064458Z_pilot: 102/102 shards PASS, 5,100 trials, 0 unreachable matches, every matched U >= the arm's U, informed fallback used in 2-3% of trials (mean 0.2 batches), peak memory 1.2 GB per worker, 7,936 CPU-s. Projected full-run cost 13.9 CPU-h at 300 phases per stratum (> 10 CPU-h cap), so the pre-declared contingency applies: **200 phases per stratum** (600 clusters per cell), projected 9.5 CPU-h. Applied as the runner's `--per-stratum 200` override, recorded in the run manifest; the committed config file and its hash are unchanged. The pilot's numbers were not used for anything else.
- **D-060 result (2026-10-22). DEV ONLY; exploratory; descriptive.** Run research/results/overlap_stage2_dev/20261022_full (612/612 shards + 6 D=20 shards PASS; 30,600 trials; config hash 1fc2f3f08a1eb2ad = pre-entry; code at 2535ce6, clean; fingerprint f010230902cc4ce4be9d9064b15de2e2df39e2bac3c3ec02ee6820de195aaff1). Summary overlap_stage2_DEV.json; Aer check overlap_stage2_aer_DEV.json; report docs/STAGE2_REPORT.md.
  - At equal cost (lower bracket, 82-99% of U(EXT); 96-99% for m >= 4) fixed O-ext overlap ties informed shots: Delta(EXT, SI) -0.5 to +1.0 pts in all 15 ideal cells, every CI including 0. Upper bracket (10-42% more U for shots): -2.7 to +0.7.
  - Overlap beats round-robin shots, growing with n (lower bracket +2.3 to +8.2 pts at m = 2). Informed allocation with overlap windows allowed (INF) and the theory rule (RHO) add nothing over SI.
  - Stage 0 predictions: stratum ordering, |r - 1/2| crossover and the section 4 rule not supported against an informed comparator; SH1 ~ EXT and the jitter penalty supported. Decoder gains on identical data: trellis - awqpe_bl +2.5 to +60 pts; trellis - faithful +11 to +51 pts.
  - Aer: 0/58 readout/jitter tests rejected (Holm 0.01); depolarising per-query scale right, global shape degrades with q (TV up to 0.09 at q = 127); end-to-end Aer = kernel within CI. D = 16 = D = 20 on 600/600 decodes.
  - Compute 11.8 CPU-h including pilot (guide 10). Stage 3 (D-061) not frozen: docs/STAGE3_PROTOCOL_DRAFT.md awaits the user's and Alok's decision.

### D-061 pre-entry (2026-10-22): Stage 3 confirmatory test: decoder gain on identical data (primary), overlap versus shots (secondary)

**Why.** Stage 2 (D-060, development) found:
- **decoding dominates:** on identical data the trellis beat awqpe_bl by +2.5 to +60 pts and faithful AWQPE by +11 to +51 pts;
- **overlap versus shots:** at equal cost, overlap tied informed shots and beat only round-robin.

The user chose the decoder gain as the confirmatory question (2026-10-22); overlap versus shots is secondary and descriptive. The hypothesis is development-derived (D-060) and is tested on a fresh held-out pool.

**Pool**
- Test split, a new master seed **20261024**: fresh, checked against every prior pool by `fresh_phase_pool`, which needs a D-061 change to allow `split="test"`; see Implementation.
- Strata S1_final_half / S2_boundary / S4_uniform, equal weight; 1 replicate per phase.

**Cells**

| Use | Partition | n | Clusters |
|---|---|---|---|
| Primary | [4]^B (the frozen ES1/E1 geometry, where awqpe_bl is defined) | 12, 24, 40 | **3,000 per cell** (1,000 per stratum) |
| Secondary only (window-size generality) | [2]^20 | 40 | 1,000 |
| Secondary only | [6]^6 | 36 | 1,000 |

**Measurement (identical to Stage 2; code frozen by hash).**
- 8 shots per chunk.
- EXT: one 4-shot O-ext batch per boundary.
- SHOTS-RR and SHOTS-INF from the same base state, to the first U ≥ U(EXT) (upper bracket) and the last U ≤ U(EXT) (lower bracket).
- Common random numbers. The other Stage 2 arms (SH1, SH2, RHO, INF) run unchanged and are descriptive.
- Ideal kernel; no noise.

**Decoders**
- Trellis cell-MAP, D = 16.
- awqpe_bl at ε = 0.9 and ε_safe.
- Faithful AWQPE at ε = 0.9 and ε_safe.
- stitch_top2.

**Primary family (9 one-sided tests, H1: Δ > 0; Holm over all 9)**
- **G_bl(n) = P(trellis exact | EXT) − P(awqpe_bl, ε = 0.9, exact | EXT)**, n ∈ {12, 24, 40}.
  - Identical overlap data; a decoder comparison like C-B.
  - ε_safe gave identical awqpe_bl outcomes on [4]^B in development, so it is secondary and not double-counted.
- **G_f(n, ε) = P(trellis exact | SHOTS-RR at the upper match) − P(faithful AWQPE at ε, exact | same counts)**, n ∈ {12, 24, 40}, **ε ∈ {0.9, ε_safe}** (user decision, 2026-10-22).
  - Identical shots data.
  - ε = 0.9 is the published default; ε_safe is the stronger baseline.
- **Statistic.** The equal-weight-strata mean of paired per-cluster differences.
  - p-value: sign-flip randomisation within strata on cluster differences, 20,000 flips, seed 0, p = (b+1)/(N+1).
  - 95% CI: equal-weight phase-cluster bootstrap (clusters resampled within strata), 5,000 resamples.
- **Decision rule.** For each test, **PASS** if the Holm-adjusted p < 0.05 **and** Δ̂ ≥ 1 pp; otherwise FAIL. Each test is reported separately; there is no global claim beyond the passing cells.

**Secondary (descriptive; CIs, no tests)**
- Decoder gains:
  - G_bl at ε_safe;
  - trellis − faithful on SHOTS-INF;
  - trellis − stitch_top2 on EXT.
- At (2, 40) and (6, 36), the same decoder gains. awqpe_bl there applies the awqpe_ext rule at non-4-bit boundaries, as frozen, and is labelled so.
- Overlap versus shots:
  - EXT − SHOTS-INF at the lower bracket (equal cost) and the upper bracket;
  - EXT − SHOTS-RR at both brackets;
  - each per cell and per stratum, with U ratios.
- The other Stage 2 arms (SH1, SH2, RHO, INF) against SHOTS-INF.
- D = 16 versus D = 20 agreement on (4, 24), one shard per stratum.
- Unreachable matches (excluded) and informed-fallback use, counted.

**Sizing**
- Development cluster SDs for the primary differences are 0.30–0.36 (G_bl) and 0.45–0.50 (G_f) per stratum.
- Development effects at n = 12 / 24 / 40: G_bl = +2.5 / +4.2 / +8.8 pp; G_f at ε_safe = +9.5 / +16.8 / +23.0 pp; G_f at ε = 0.9 = +14.2 / +22.7 / +32.2 pp.
- With 3,000 clusters, SE ≈ 0.55 pp (G_bl) and ≈ 0.9 pp (G_f).
- Power to pass at the strictest Holm level (one-sided α = 0.05/9):
  - above 0.97 for every development effect;
  - for a true G_bl of 1.5 pp, about 0.6 at the strictest step to 0.85 at the last.
- The secondary equal-cost overlap estimate has a 95% half-width of about 1.1 pp per primary cell.

**Compute.** About 4.2 CPU-h at Stage 2 per-trial costs:
- [4]^B: 3,000 × (0.41 + 0.43 + 1.96) s;
- (2, 40): 1,000 × 5.3 s;
- (6, 36): 1,000 × 1.1 s;
- plus D = 20 and the pipeline check.
- About 1 h wall on 5 workers.

**Implementation, before the freeze**
1. `research/overlap/sim.py::fresh_phase_pool` gets an explicit test-split path that is allowed only with the D-061 config. Test included.
2. `research/overlap/configs/stage3_test.yaml` holds the cells and clusters above. The runner takes `--config`; the Stage 2 runner is reused unchanged otherwise.
3. `research/analysis/scripts/summarize_stage3.py`:
   - implements exactly the estimands, tests and decision rule above;
   - refuses any config hash other than the frozen one;
   - has unit tests: the sign-flip p-value on known data, Holm, and the decision rule.
4. Commit, then record the config hash and code sha256 (the arms, runner, trellis, stitch, allocate, sim and summary files) in the final pre-entry.
5. **Pipeline check:** 2 shards per cell on a fresh *development* seed (20261025, checked fresh). Pipeline only: no change of design or sizing from its numbers.
6. **One run** on the test pool. Single look; no interim analysis.

**Exclusions and limitations (stated in advance)**
- Unreachable matches only (none occurred in development).
- Near-Bayes decoding (D = 16), not certified optimal at n ≥ 24.
- Ideal kernel model only.
- Faithful AWQPE and awqpe_bl are decoded as frozen.
- The overlap-versus-shots results are secondary and cannot support a confirmatory claim.

**Approval and freeze record (2026-10-22).**
- The user approved this design with one change: G_f is tested at both ε = 0.9 and ε_safe. That makes 9 primary tests with Holm over 9; the "8" in the approval message was the assistant's own miscount (3 G_bl + 6 G_f).
- Review points 2–4 were accepted as drafted: [4]^B primary cells only, the 1 pp margin, and seeds 20261024 (test) and 20261025 (pipeline check).
- Point 5 (whether Alok sees the Stage 2 report first) is left to the user. The test run does not start without the user's go-ahead.
- Frozen config `research/overlap/configs/stage3_test.yaml`: hash 6114e1b863a61687 (sha256 of the LF content, first 16 hex characters).
- Frozen code hashes are listed in `research/overlap/configs/stage3_frozen_hashes.json` (sha256 08d6c7dfbb6c7a5b…): arms, run_stage2, trellis, likelihood, allocate, stitch, sim, geometry, chernoff, run_stage3 and summarize_stage3 at commit 209f317.
- summarize_stage3.py refuses any other config hash, any other code hash, or a run launched from a dirty tree.

- **D-061 pipeline check (2026-10-22; development seed 20261025; pipeline only, not a result).**
  - Run: research/results/overlap_stage3/20261022T102727Z_pipeline; 10 + 1 (D = 20) shards PASS, 404 trials; launched from a clean tree at 384d1a9; fingerprint 048565e9b89c248d73448ab75edd7a802d645c83433b7ddfa79d8166da784c69.
  - summarize_stage3.py accepted the frozen config and code hashes and produced every primary, secondary and D = 20 output (D = 16 = D = 20 on 50/50). No design or sizing change.
  - **The test run (seed 20261024) has NOT been started; it waits for the user's go-ahead.**
- **D-061 result (2026-10-23). CONFIRMATORY, single look.**
  - Run research/results/overlap_stage3/20261022T173613Z: 225/225 shards PASS; 11,004 trials; clean tree at 67b90a5; config and code hashes as frozen; 0 exclusions; fingerprint 1da8f785ec608fd2c2dba9849760d09aa2e91f0ae33b4e18e59d442addb69256.
  - Summary overlap_stage3_CONFIRMATORY.json (sha256 34ea7340c17f192e...); report docs/STAGE3_REPORT.md.
  - **All 9 primary tests PASS** (each p = 0.00005, the minimum at 20,000 flips; Holm 0.00045):

    | n | G_bl (trellis - awqpe_bl 0.9) | G_f eps 0.9 | G_f eps_safe |
    |---|---|---|---|
    | 12 | +1.97 [1.13, 2.80] | +16.07 [14.67, 17.47] | +11.50 [10.23, 12.80] |
    | 24 | +5.10 [4.03, 6.13] | +24.23 [22.60, 25.83] | +16.73 [15.27, 18.20] |
    | 40 | +8.80 [7.63, 10.03] | +33.90 [32.10, 35.70] | +23.70 [22.00, 25.43] |

  - Secondary (descriptive): at equal cost EXT - SHOTS-INF within +-0.7 pts in all 5 cells; upper bracket (shots 1.10-1.40x U) -1.3 to -2.1 pts; EXT - SHOTS-RR at equal cost +1.7 to +8.5 pts; INF/RHO/SH1 do not beat SHOTS-INF; D16 = D20 150/150.

### D-062 pre-entry (2026-10-24): Paper C revision to a decoder-centred framing; AQT submission package. No experiment.
- **Why.** The 12 Oct draft (31300ab) presents overlap (E1) as the practical headline. Stages 0-3 (D-059 to D-061) show that at equal quantum cost overlap gives no advantage over informed shot allocation, and that the confirmed gains come from decoding (D-061: 9/9 PASS).
- **User decisions (24 Oct).** Decoder-centred rewrite. Authors: Sanjay Lakshmanan R; S. Sountharrajan (corresponding author); Alok Shukla (co-author, consent pending; not to be shown as confirmed until he agrees). Code kept local, no push. Scope: Paper C rewrite and rebuild plus an AQT (Advanced Quantum Technologies) submission package. Tentative target submission window: second week of November 2026. Paper A (third week, MethodsX) and Paper B (deferred) are not touched.
- **Rules.** No new experiment or data. Every number in the revised text comes from a committed summary through a generated macro or table, with source hashes: the approved layers `Paper/C/generated`, `generated_ext` and `figures` stay byte-identical; the Stage 0-3 numbers enter through a new layer `Paper/C/generated_s3` (+ `figures_s3`) with its own tests. Development (Stage 2) numbers are labelled development and never appear as confirmatory. Frozen code, configs, runs and Papers A/B unchanged. Nothing is submitted, pushed or e-mailed.
- **D-062 result (2026-10-24).** Paper C revised to the decoder-centred framing; no experiment, no new data.
  - **Asset layer.** `Paper/C/generated_s3` + `figures_s3` (73 macros, 3 tables, F9) from committed summaries only, with source sha256 (`research/analysis/scripts/make_paper_c_assets_s3.py`; tests `research/tests/test_paper_c_assets_s3.py`, 10/10). Approved layers `generated`, `generated_ext`, `figures` byte-identical.
  - **Text.** New Section 7 (trellis decoder, Stage 0 theory, Stage 2 DEV study, D-061 with Table T8 and Fig. F9); title, abstract (200 words, impersonal, per AQT), introduction, discussion, limitations, conclusion rewritten; E1/ES1 interpretations qualified; Aer overlap-window checks in Section 8; SI sections S-Stage 1-3 and two runs added to the frozen-runs table.
  - **Authors.** Three authors; Shukla consent pending (source comment only, nothing in the PDF); CRediT for co-authors limited to documented roles (Supervision; Conceptualization), to be confirmed by them. Shukla affiliation from ahduni.edu.in.
  - **AQT package.** `Paper/C/submission_AQT/` (guideline check read 24 Oct 2026, ToC text, cover letter DRAFT, checklist). Not submitted, not sent.
  - **Integrity.** pytest 378/378; 20/20 manifest fingerprints plus Stage 2 full and D-061 runs match; no frozen file modified since the freeze tag (only the three earlier ES1 additions); Papers A/B unchanged since 90bc134; forbidden-claim scan clean; hand-typed numbers in the revised text are design constants only. Builds: C_master 25 pp, C_supplementary 7 pp, both single-column checks; 0 errors, 0 undefined references.
  - **Open.** Shukla consent and e-mail; co-author approval; ToC image; length (about 19,700 words); American English at revision; the "published version not accessible" wording. Nothing pushed.
- **D-062 addendum (2026-10-24, user request).** Length trim: E1 ladder (with F6), P7 detail and P9/P10 detail (with T6, F8) moved verbatim to new SI sections; main text keeps summaries with the original labels; every number remains a generated macro. Main 25 -> 23 pp (about 19,700 -> 18,000 words), 14 display items; SI 7 -> 10 pp. Builds 0 errors / 0 undefined; asset tests 58/58; forbidden scan clean.
- **D-062 addendum 2 (2026-10-25, user request).** Methods trim: the full Section 3 moved verbatim to SI "Detailed methods" (references outside Section 3 rewritten as main-text numbers; propositions and Table T1 replaced there by pointers); the main text keeps a compact Section 3 (1,831 words) with every label, both propositions and Eqs. (7)-(8). Main 23 -> 19 pp (about 15,300 words); SI 10 -> 15 pp. Equation, proposition, figure and section numbers unchanged. Builds 0 errors / 0 undefined; asset tests 58/58; forbidden scan clean.
- **D-062 addendum 3 (2026-10-25, user request).** Plan Stage 4 gaps closed: arXiv:2509.05010 (published as EPJ Plus 141, 474; bib key modularshor2025, arXiv id added) positioned in Section 3.3 (shifted t = 2 tiling with consistency-check stitching, described from its arXiv version) and Section 7.3 (SH2 arm = its window shape); limitation added that its full tiling and decoder were not tested. New generated macros: EXT - SH2 on the same base, Stage 2 DEV -0.83 to 0.67 pts, D-061 held-out descriptive -0.50 to 0.20 pts (4 geometries). Outdated SI sentence ('the practical case for awqpe_bl lies where no posterior is affordable') replaced: the trellis also needs no grid posterior and beats awqpe_bl in every D-061 test. Builds 0 errors / 0 undefined (main 20 pp, SI 15 pp); asset tests 58/58; forbidden scan clean.
- **D-062 addendum 4 (2026-10-25, user request; theory only, no experiment).** Section 7.1 gains the general overlap model (windows (k,m), overlap t_i = k_i + m_i - k_{i+1}, Eqs. 9-11: overlap, joint likelihood, offset-indexed chain) and the carry-under-likelihood argument. Section 7.2 states Proposition 4 (carry-aware hard stitching is exact a.e. when every t_i >= 1; with t_i = 0 it fails exactly on ties in the lower half of the rounding cell, probability sum 2^-(s_i+1)) and Proposition 5 (aliasing; Bhattacharyya upper bound and Chernoff exponent; the exponent per U-query of any extra-budget allocation is at most max_W C_W/q(W), attained by one window). Proofs in the new SI section 'Proofs for the overlap model' (Lemmas S1 top outcome = nearest, S2 carry identity). The theory note's claim that any top-outcome decoder fails on half the ties was not carried over (an upper window can sometimes separate the two cases); Proposition 4 is stated for the carry-aware algorithm only. Exponents stay numerical (no closed forms); the failed Stage 0 predictions are stated. Refs added: chernoff1952, coverthomas2006. Builds 0 errors / 0 undefined / 0 overfull (two-column); main 20 pp, SI 16 pp; asset tests 58/58; forbidden scan clean.

### D-063 pre-entry (2026-10-25): noise, window-width and design head-to-head tests (confirmatory, three Holm families)
- **Why.** Dr Shukla's 19 Oct requests 5 (window sizes) and 6 (analytic and simulated noise) are met only partly by D-061 (ideal model, 4-bit windows). His overlapping-block design (arXiv:2509.05010 v5; EPJ Plus 141, 474) has not been tested. User decisions (25 Oct): one record, three families, dev pilot first, about 20 CPU-h; run the head-to-head now and tell Dr Shukla later, labelling the decoder as our reimplementation.
- **Common design.** Strata S1_final_half, S2_boundary, S4_uniform; one trial per phase cluster; 8 shots per window base, 4-shot batches; D = 16; equal-weight-strata estimates; one-sided sign-flip test within strata (20,000 flips, seed 0, p = (b+1)/(N+1)); 5,000-resample cluster bootstrap; Holm within each family; PASS iff Holm p < 0.05 and estimate >= 1 pt, else FAIL. Exclusions: only trials whose upper-bracket match is unreachable. Seeds (fresh against prior_master_seeds): dev pilot 20261026, test 20261027, Aer validation 20261028. The test split is guarded by a new research/overlap/d063.py (authorisation "D-063", config d063_test.yaml); D-061's frozen code is not edited. Single look: research/results/d063/ may hold one test run.
- **Size.** 1,000 phases per stratum per cell (3,000 clusters, as D-061). The pilot (100 per stratum per cell, dev seed) is used for timing and pipeline checks only; the test size may be reduced to no fewer than 500 per stratum per cell only if the pilot projects more than 15 CPU-h. Pilot effect sizes are not used.
- **Family N (noise), 18 tests.** Cells [4]^B, n in {12, 24} x settings {readout 3%, jitter 0.02 (fixed), combined = readout 2% + jitter 0.02}. Arms: BASE (8 per chunk), EXT (+ one O-ext batch per boundary), RR (round-robin chunk batches to the first U >= U(EXT)). The simulator applies the noise; the trellis and stitch_top2 receive the NoiseSpec (noise-aware); awqpe_bl and faithful AWQPE take no noise model. Tests per cell: G_bl = trellis(EXT) - awqpe_bl(EXT, eps 0.9); G_f(eps) = trellis(RR at the upper match) - faithful(eps, same counts), eps in {0.9, eps_safe}. Secondary (descriptive): noise-aware minus ideal-model trellis on EXT and on RR; EXT vs RR at the lower bracket.
- **Family W (widths), 6 tests.** Cells [2]^20 (n = 40) and [6]^6 (n = 36), ideal. Arms BASE, EXT, RR as in N. Tests per cell: trellis(RR) - faithful(RR, eps) for eps in {0.9, eps_safe}; trellis(EXT) - stitch_top2(EXT) on identical overlap data. Descriptive: awqpe_bl (frozen extended-rule fallback at non-4-bit boundaries).
- **Family H (head-to-head with arXiv:2509.05010), 8 tests + 2 equivalence decisions.** Cells m = 4, n in {12, 24}, ideal, phases drawn with [4]^B strata. Arms: SV = shifted tiling geometry.shifted(n, 4, 2) (n = 12: 5 windows; n = 24: 11), 8 shots per window; EXT as above (U(EXT) < U(SV)); RRsv = chunks from 8 shots plus round-robin chunk batches to the first U >= U(SV); EXTx = EXT plus round-robin chunk batches to the last U <= U(SV).
  - **His decoder (our reimplementation, research/overlap/shukla_vedula.py)**, readings fixed before data: each window's outcomes with nonzero count, top 8 by count, ties by outcome value; candidates as m-bit strings MSB first; right-to-left combination exactly as his Algorithm 3: for the right neighbour s_right with t shared bits, c = bit of s_right at 0-indexed position t from the left, accept s_left iff (tail(s_left, t) - c) mod 2^t = head(s_right, t); iteration over current sequences in order and over candidates in order; stop at 64 combinations; empty result = failure. Stitched value: the last window's full reading, then for each window to the left the top m - t bits of (s_left - c) mod 2^m prepended. This reading reproduces both of his worked examples (Secs. 3.1, 3.2: 384/512 and 128/512; 24/32 and 16/32) and is carry-correct; the literal head/tail concatenations in his pseudocode and text double-count a carry (e.g. phi = 7/16, m = 3, t = 2 gives 9 instead of 7) and are not used. Primary output: the first surviving sequence; descriptive: success if N* is anywhere in the deduplicated list.
  - **Tests per n (one-sided, Holm over 8):** (a) trellis(SV) - his(SV), identical counts; (b) trellis(EXT) - his(SV), ours at lower U; (c) his(SV) - faithful(RRsv, eps), eps in {0.9, eps_safe}, comparator at >= U(SV).
  - **(d) Geometry equivalence (outside the Holm family):** trellis(EXTx) - trellis(SV), EXTx at <= U(SV); EQUIVALENT iff the 90% cluster-bootstrap interval lies within [-1, +1] pt (TOST at 5%), else NOT EQUIVALENT, with the interval reported.
- **Aer validation (VALID class, dev seed 20261028).** End to end at n = 16 and 24, m = 4, 100 phases per stratum: EXT and RR arms, readout 3% (Aer ReadoutError) and jitter 0.02 (one Aer shot per Gaussian draw on delta), circuits from exact deltas (window_circuit_from_delta); Aer counts against kernel counts on the same phases, both decoded by the noise-aware trellis; success difference with bootstrap CI. Descriptive; no test split. Gate-level depolarising is not run (infeasible beyond n of about 10).
- **Outputs.** research/results/d063/<run_id>, research/analysis/tables/d063_{N,W,H}_CONFIRMATORY.json, d063_aer_VALID.json, docs/D063_REPORT.md; Paper C layer Paper/C/generated_d063 with its own generator and tests.
- **D-063 amendment 1 (2026-10-25, before any D-063 data; found while unit-testing the reimplementation).** The pre-entry's stitched-value rule (subtract the raw neighbour's bit c) is not carry-correct when a carry runs through several windows: in the infinite-shot limit (counts = exact probabilities) it recovers N* in only 88% of uniform phases at n = 12. Its check written against the neighbour's raw reading, as Algorithm 3 line 7 reads literally, also rejects the true combination when that reading carries a rounding carry (first candidate 90% at n = 12, 75% at n = 24 in the limit). Both worked examples of the paper are reproduced by every variant, so they cannot decide. Fixed reading, choosing the most favourable to his design: **primary "carry" variant**, in which the check and the value use the right neighbour's carry-corrected value v_right (v = (s_left - c) mod 2^m, c = bit t of v_right; the last window is its own value), so the carry propagates through every window; it recovers N* in 100% of 3,000 uniform phases at n = 12 and 24 in the limit. **Descriptive "literal" variant**: the check uses the raw neighbour reading as written; reported as list and first-candidate success, not tested. All other readings (top 8, ties by value, cap 64, empty = failure, first sequence primary, list descriptive) are unchanged.
- **D-063 pilot (2026-10-25; dev seed 20261026; DEV, not a result).** Run research/results/d063/20261025T063708Z_pilot: 60/60 shards, 3,308 CPU-s, 846 s wall on 5 workers, fingerprint 0269a0018ef34e599bfbdb7bacf2e255bedb356903890bcc73581e0d5f16be0a; summary research/analysis/tables/d063_PILOT.json. Projected test cost at 1,000 per stratum: about 9.2 CPU-h (< 15), so the test keeps 1,000 phases per stratum per cell as pre-declared. Pipeline checks: every column populated, costs ordered as designed (U_EXT < U_EXTx <= U_SV <= U_RRsv), the carry variant of the reimplemented decoder returns no candidate in about 1% of trials (literal variant 3-11%). No design flaw; no parameter changed. Frozen code hashes written to research/overlap/configs/d063_frozen_hashes.json before the test run.
- **D-063 result (2026-10-25; single look, test seed 20261027; CONFIRMATORY).** Run research/results/d063/20261025T065202Z: 600/600 shards, 8,607 CPU-s, 1,790 s wall, clean tree, fingerprint 00867713efd6b4b074fb5921542c98155933a39e45c56a53057ffdded1350f70. Summaries d063_{N,W,H}_CONFIRMATORY.json. **N (noise): 18/18 PASS** (trellis vs awqpe_bl +5.8 to +36.7 pts; vs faithful +13.2 to +35.2). **W (widths): 5/6 PASS** (vs faithful +24.3 to +52.9; trellis vs stitch_top2 +1.47 at m=2 PASS, +0.17 at m=6 FAIL). **H (arXiv:2509.05010 design, our carry-correct reimplementation): 8/8 PASS**: (a) trellis vs his decoder on his data +1.37 (n=12) / +2.53 (n=24); (b) our EXT+trellis at lower cost vs his +1.63 / +2.73; (c) his design vs faithful AWQPE on more-costly shots +10.5 to +22.3. Equivalence (d), our geometry vs his under the trellis: n=12 +0.37, 90% [-0.27, 1.00] NOT EQUIVALENT (upper bound at the margin); n=24 +0.27 [-0.30, 0.83] EQUIVALENT. Aer validation and the Paper C update are still to do.
- **D-063 fingerprint correction (2026-10-25).** The fingerprints recorded above for the D-063 pilot and test runs were computed from inside each run directory (paths ./shards/...), not from the repository root as the FREEZE_MANIFEST convention requires (paths research/results/...; stage1_validate.run_fingerprint). Same files, different listing. Manifest-convention fingerprints: test run 20261025T065202Z = 9faba89b4f81a79730448c565b0d95b038b8739da0314fc72f0c4cfda7bc361c; pilot 20261025T063708Z_pilot = 9dd1650747076122c8f2109a9b5d6743244de966f8f5851618fd71eb4b976d8e. The manifest addendum, the SI frozen-runs table and docs/D063_REPORT.md use these.
- **D-063 Paper C update (2026-10-25).** New layer Paper/C/generated_d063 (65 macros, Table T9 and SI noise table; make_paper_c_assets_d063.py, tests 8/8). Section 7.5 (design, results, reading), Section 9.2 Aer sentence, abstract (187 words), introduction, discussion, limitations and conclusion updated; SI section on the noise family and the reimplemented decoder; D-063 run in the SI frozen-runs table. Checks: pytest 410/410; 20/20 frozen fingerprints plus Stage 2, D-061 and D-063 runs match; Papers A/B and frozen code unchanged; forbidden scan clean; builds 0 errors / 0 undefined / 0 overfull (main 22 pp, SI 17 pp). Report docs/D063_REPORT.md. Open: Dr Shukla to check the reimplementation of his decoder.

### D-064 pre-entry (2026-10-25): equivalence of overlap and informed shots, shot-budget dependence, a Bayesian SMC baseline and depolarising noise (confirmatory, four families)
- **Why.** Referee-proofing Paper C (user decisions, 25 Oct):
  - the title's "not overlap" claim rested only on development and descriptive evidence;
  - every test used one shot budget;
  - no standard Bayesian (sequential Monte Carlo) baseline had been run;
  - the trellis had not been tested under depolarising noise.
- **Common design.** As D-063: strata S1_final_half, S2_boundary, S4_uniform; one trial per phase cluster; 8 shots per window base and 4-shot batches unless stated; D = 16; equal-weight-strata estimates; one-sided sign-flip within strata (20,000 flips, p = (b+1)/(N+1)); 5,000-resample cluster bootstrap; Holm within each family; PASS iff Holm p < 0.05 and estimate >= 1 pt. Exclusions only for unreachable matches. Seeds (fresh): dev pilot 20261029, test 20261030. Guard: research/overlap/d064.py (authorisation "D-064", config d064_test.yaml); earlier frozen code is not edited. Single look: research/results/d064/ may hold one test run. Size 1,000 phases per stratum per cell (3,000 clusters); reduced to no fewer than 500 only if the pilot projects more than 25 CPU-h; pilot effects not used.
- **Family E (equivalence, 3 decisions, no Holm).** m = 4, n in {12, 24, 40}, ideal. EXT (8 per chunk + one O-ext batch per boundary) against SI (the frozen informed chunk allocator, arms.informed_path, D_alloc = 12, cap 8 per chunk then round-robin) at the last U <= U(EXT) (lower bracket), both decoded by the trellis. Estimate trellis(EXT) - trellis(SI lower); EQUIVALENT iff the 90% equal-weight cluster bootstrap interval lies within [-1, +1] pt (TOST at 5%), else NOT EQUIVALENT. Descriptive: the upper bracket (SI at the first U >= U(EXT)), RR at both brackets, cost ratios.
- **Family S (shot budget, 10 tests).** m = 4, n = 24, ideal, base shots per chunk S0 in {4, 8, 16, 32, 64}; one O-ext batch of S0/2 shots per boundary (EXT); RR adds S0/2-shot chunk batches to the first U >= U(EXT). Tests per S0: G_bl = trellis(EXT) - awqpe_bl(EXT, eps 0.9); G_f = trellis(RR) - faithful(RR, eps_safe). Descriptive: the gains against S0, trellis success, both decoders' success.
- **Family B (Bayesian SMC baseline, 3 tests).** m = 4, n in {12, 24, 40}, ideal, EXT data. Test: trellis(EXT) - SMC(EXT) on identical counts. SMC (research/overlap/smc.py, evaluation-blind, counts only): N particles uniform on [0, 1); windows processed in increasing offset (coarse first), each window's counts applied as one likelihood factor with the exact kernel; after each window, if the effective sample size falls below N/2, systematic resampling then a Liu-West move on the circle (a = 0.98); estimate = the n-bit cell with the largest particle weight. Particle count fixed before the test from {1,000; 10,000; 100,000} on the dev pilot by this rule: the largest success rate, pooled over the three registers, among counts whose median decode time per trial is at most 50 times the trellis's; ties to the smaller count. Descriptive: runtimes, success, and the fraction of failures in which the SMC's chosen cell differs from the truth by a multiple of 2^(n - k) (an alias).
- **Family P (depolarising, 4 tests).** m = 4, n in {12, 24}, per-query global depolarising with lambda_top = 0.05 (arms.noise_spec semantics), BASE/EXT/RR arms as D-063 family N. Tests per n: noise-aware trellis(EXT) - awqpe_bl(EXT, 0.9); noise-aware trellis(RR) - faithful(RR, eps_safe). Descriptive: noise-aware minus ideal-model trellis.
- **Runtime benchmark (descriptive, dev seed 20261031).** Median wall-clock per trial on this machine, n = 8 to 60 ([4]^B, EXT data, 200 trials), for the trellis (D = 12, 16), stitch_top2, faithful AWQPE, awqpe_bl, our reimplementation of the arXiv:2509.05010 decoder (shifted tiling) and the SMC at the chosen particle count; table construction time reported separately.
- **Outputs.** research/results/d064/<run_id>; research/analysis/tables/d064_{E,S,B,P}_CONFIRMATORY.json, d064_PILOT.json, d064_runtime_DESCR.json; docs/D064_REPORT.md; Paper C layer Paper/C/generated_d064.
- **D-064 pilot (2026-10-25; dev seed 20261029; DEV, not a result).** Run research/results/d064/20261025T161327Z_pilot: 78/78 shards, 3,372 CPU-s, 699 s wall; manifest-convention fingerprint 9b973098c3be39be56e20da501d5d807bd83f4479add27a6a4d08234983262ee; summary research/analysis/tables/d064_PILOT.json. **SMC particle count by the pre-declared rule: 10,000** (median decode time per trial 0.087 s, 2.7x the trellis's 0.032 s; pooled success 0.819, equal to 100,000 particles (0.819, 25.7x) and above 1,000 (0.802); tie to the smaller count). Projected test cost at 1,000 per stratum is below 25 CPU-h, so sizes stay as declared. No design flaw; pilot effects not used. Config set to smc_particles [10000] (config hash b59a7a635c12958f) and code hashes frozen in research/overlap/configs/d064_frozen_hashes.json before the test run.
- **D-064 result (2026-10-25; single look, test seed 20261030; CONFIRMATORY).** Run research/results/d064/20261025T162552Z: 780/780 shards, 7,788 CPU-s, 1,605 s wall on 5 workers, clean tree at 136ee03, config hash b59a7a635c12958f and code hashes as frozen, 0 exclusions; manifest-convention fingerprint 7c33d87c22bd9a2024ced9788e1b2ed6db0bf970b77579f82122f048b117b9f8. Summaries d064_{E,S,B,P}_CONFIRMATORY.json.
  - **E (equivalence): 3/3 EQUIVALENT.** trellis(EXT) - trellis(SI at the last U <= U(EXT)): n=12 +0.20, 90% [-0.20, 0.60]; n=24 -0.10 [-0.47, 0.27]; n=40 +0.43 [0.03, 0.80]. SI cost 0.95-0.96 x U(EXT). Descriptive: SI at the upper bracket (1.35-1.36 x U) ahead by 0.37-2.03 pts; EXT ahead of RR at the lower bracket by +1.17, +1.97, +4.13 pts.
  - **S (shot budget, n=24): 7/10 PASS.** G_f (trellis vs faithful, eps_safe, RR) PASS at every S0: +19.33, +17.60, +14.90, +7.50, +4.03 pts for S0 = 4, 8, 16, 32, 64. G_bl (trellis vs awqpe_bl, EXT) PASS at S0 = 4 (+16.60) and 8 (+4.13); FAIL at 16 (+0.77, Holm 0.047, below 1 pt), 32 (+0.13) and 64 (+0.43). The gain over awqpe_bl on overlap data vanishes from 16 shots per chunk; the gain over faithful AWQPE shrinks but persists.
  - **B (SMC baseline, 10,000 particles): 0/3 PASS.** trellis - SMC: n=12 +0.27 [-0.10, 0.63]; n=24 +0.33 [-0.10, 0.73]; n=40 +0.63 [0.23, 1.03] (Holm p = 0.0033, significant but below the 1-pt threshold). Success 0.830/0.828, 0.809/0.806, 0.821/0.814; SMC alias failures <= 0.1% of trials; SMC median decode time 2.4 x the trellis's. Reading: the decoder gain is a near-Bayes gain; a well-tuned particle posterior obtains it as well, and the trellis is an exact, deterministic route to the same decision.
  - **P (depolarising lambda_top = 0.05): 4/4 PASS.** vs awqpe_bl +2.03 (n=12), +4.83 (n=24); vs faithful eps_safe +12.40, +17.60. Noise-aware minus ideal-model trellis -0.03 and -0.10 pts (descriptive): at this strength global depolarising barely changes any decision.
  - **Note.** Cells of the same geometry (e.g. S at S0 = 8, P at n = 24, B and E at n = 24) share phase clusters by construction of the phase pool; tests in different families are therefore not independent replications. Holm applies within families as declared.

### D-065 (2026-11-12): faithful AWQPE checked against the published AQT version. No experiment.
- **Source.** The user supplied the published article (Shukla and Vedula, Advanced Quantum Technologies 9, e00683, 2026; received 22 Aug 2025, revised 1 Feb 2026, accepted 5 Feb 2026; doi 10.1002/qute.202500683). Stored git-ignored as docs/refs/Shukla_Vedula_2026_AWQPE_AQT_published.pdf, sha256 1220fddd512a8fb74346e64b2c441fa56a3d18ca77e0b5205d77cbc108a53f5a. All 18 pages read.
- **Algorithms.** Algorithm 1 (top two outcomes, random tie-break, flag iff C(t2)/C(t1) > eps with eps "typically around 0.9", modular minimum only for a non-final block) and Algorithm 2 (special chunk = rightmost non-zero chunk equal to 10...0; LSB-to-MSB borrow of the next chunk's MSB, suppressed if the chunk is flagged or the next chunk is special; in-place update) and Eq. 2.1 are unchanged from arXiv v3. The published text states the 0- versus 1-indexing of the flag list explicitly. Readings D-004 (a), (c) and (e) are therefore stated in the text as we read them; (b) (the Eq. 2.1 gap) and (d) (borrow source) remain readings, (d) being the one the worked examples select.
- **Theory.** The correctness theorem is now Theorem 2.5 with its proof in Appendix A; the preliminaries still assume delta_hat_k != 0.5 (A.2), and Remark 2.1 still treats the exact half-way case as rare. The eps = 0.9 failure floor (Proposition floor, Paper C Section 2.3) is therefore unaffected: it lies in the case the theorem assumes away. Remark A.4 notes that a lower eps (e.g. 0.5) is benign because the modular minimum rounds down pre-emptively, consistent with eps_safe.
- **Worked examples.** research/tests/test_awqpe_baseline.py (14/14) reproduces all six published numerical examples (Table 2 and the Section 5.1 walkthrough with its printed counts) bit for bit. The v3 erratum in Table 2 case 4 (nine 3-bit blocks for 30-bit strings) is corrected in the published version (ten blocks).
- **Noise.** The published version adds Section 6: gate-level Pauli (bit-flip, phase-flip, combined, depolarising) and dephasing noise in Qiskit Aer, comparing AWQPE with standard QPE and IQPE (circular error; success d < 2^-(n+1)). Its decoder takes no noise model, as in our comparisons. We did not reproduce those simulations.
- **Paper C.** Sections 2.2 and 3.7, Limitations ("Reference algorithm"), SI (noise channels; implementation of faithful AWQPE) and the bib note updated: the "full text not accessible" caveat is replaced by the check. No number, macro, table or figure changes. Submission checklist item ticked.

### D-066 (2026-11-17): neutral wording for the head-to-head; consistent eps = 0.9 floor statement. No experiment; no number changed.
- **Why.** The user asked that personal terms ("his", "ours") be removed from Paper C before the final version goes to Dr Shukla, and that the paper be final.
- **Generator (presentation only).** research/analysis/scripts/make_paper_c_assets_d063.py: Table 7 (tab_T9_d063) labels and caption now name the arXiv:2509.05010 design neutrally: "SV" (the shifted tiling), "SV stitching" (our reimplementation of its consistency-check stitching), "SV design" (SV data decoded by SV stitching) and "EXT + trellis" or "EXTx" in place of "Ours". Regenerated with --clean; numbers_d063.tex, the provenance file and every macro are byte-identical; only tab_T9_d063.tex changes.
- **Text.** Sections 3 and 7.5 use "the O-ext design" and "SV" in place of "ours", "his decoder" and "his design". Section 7.5 no longer says awqpe_bl decodes "as published" (it is not a published decoder). The eps = 0.9 floor is now stated consistently in Section 2.3, Limitations and the SI as a property of the algorithm as specified at that threshold, in the half-way case its correctness analysis (Theorem 2.5, Appendix A) excludes by assumption; Section 2.3 previously said "a limitation of our implementation", which D-065 made inaccurate. "predeclared" unified to "pre-declared".
- **Checks.** All decimal numbers in the main and SI PDFs unchanged; four builds 0 errors / 0 undefined; warnings at baseline.

### D-067 (2026-11-21): authorship and AQT format. No experiment; no number changed.
- **Authorship.** At the meeting of 21 Nov 2026 Dr Alok Shukla said he preferred an acknowledgement to co-authorship, because the scholar did most of the work. Paper C now has two authors (Sanjay Lakshmanan R; S. Sountharrajan, corresponding author). Dr Shukla is removed from the front matter, the SI and Author Contributions, and thanked in a new Acknowledgements section for technical discussions and suggestions that shaped the direction of the study.
- **AQT house style.**
  - American English in the text and in every generated caption. Generators changed for printed strings only: make_paper_c_assets.py (Tables 3, S6 and the P10 provenance table; their provenance rows are relabeled), make_paper_c_assets_d064.py (Table 8) and make_paper_c_figures.py (the F8 caption). One quoted string from a frozen summary JSON keeps its original spelling. Figure PDFs and every macro are byte-identical.
  - "Figure"/"Equation" for "Fig."/"Eq."; "Supporting Information" for "Supplementary Information".
  - Back matter in Wiley order: Supporting Information note, Acknowledgements (with funding), Conflict of Interest, Author Contributions, Data Availability Statement (code and data merged), Relation to Companion Manuscripts, Reproducibility and Provenance. The ethics statement was removed (simulation only; not required by AQT).
- **Builds.** New AQT submission build: journal profile Paper/C/config/aqt.tex, masters Paper/C_AQT_main.tex and Paper/C_AQT_SI.tex (single column, 12 pt, Times, line-numbered, emergency stretch). Proposition 5, item 2 now displays its two bounds; the mathematics is unchanged.
- **Checks.** Decimal numbers in the main and SI PDFs unchanged. The AQT and two-column builds have 0 errors, 0 undefined references and 0 overfull lines. Abstract 196 words.
- **D-067 addendum (2026-11-23): submission package.** Added a "Use of Generative AI" statement to the back matter (Wiley requires disclosure of substantial AI assistance at submission); wording to be confirmed by both authors. Table-of-Contents image (55 x 50 mm; PDF, 600-dpi PNG and TIFF) generated by research/analysis/scripts/make_paper_c_toc.py from overlap_stage3_CONFIRMATORY.json (D-061 gains). ToC text 56 words. Cover letter finalized to the paper's claims (date left for the submitting author). No number changed.

### D-068 (2026-11-25): editorial polish for AQT. No experiment; no number changed.
- **Scope.** A senior-editor brief asked for narrative tightening, a glossary, a "when to use what" table, captions that state their metric and evidence class, calibrated caveats and copy-editing, with every number, interval, p-value, sample size, hash and commit unchanged. The user chose a targeted polish: the section order and the 196-word abstract are kept.
- **Glossary.** Table 1 (tab:T1) is now a glossary of every decoder (adding carry-aware stitching, SV stitching, the SMC posterior and the trellis), every arm (O-ext/O-bridge, F-ext/G-ext, shots-only, EXT, SI, RR, INF, SV/EXTx, brackets), the two metrics and the four evidence classes. Changed in make_paper_c_assets.py (strings only; footnotesize, single spacing). Its number is unchanged.
- **Guide.** New Discussion subsection "When to use what" (sec:guide) with a hand-written Table 10 (tab:guide). Each row is a pointer to an existing result with its class, metric and tested scope; it adds no number. Decode times stay descriptive and are not used for guidance.
- **Captions.** Evidence tags print nothing outside tables in the submission builds, so every data caption now names its class and metric in words. Strings changed in make_paper_c_assets.py (T5, T6, S-P7, S-P10, S-V7, S-D4), make_paper_c_figures.py (F1, F2, F4, F5, F7, F8), make_paper_c_assets_ext.py (T7, S-D1R, S-ES1, S-Uniform), make_paper_c_assets_s3.py (S-Stage2, S-Stage3) and make_paper_c_assets_d064.py (F10). The metric labels were checked against the code: the F2 failure rate is one minus exact-numerator success (run_verify_epsilon.py); D-060 and D-061 score ok_* == sim.best() = N* (research/overlap/arms.py).
- **Text.** The introduction gains a "Three bottlenecks" paragraph and replaces the chronological "answer in brief" with a map of the tests by role (decoder, resource, design/protocol comparisons), keeping the disclosure that the early overlap gains were measured against faithful or round-robin comparators. §9.2 now states the depolarization residual from the existing P10b macros (42.5-45.9% unexplained by a global white-noise fit), worded as in the SI. The back-matter provenance section is condensed, with its detail in the SI; the Limitations metric line now names the decoder tests; two Methods sentences and one SI sentence that described the old Table 1 are updated.
- **Checks.** Every decimal in the new main, SI and two-column PDFs already occurs in the previous ones; the only additions are eps = 0.9, section numbers in cross-references and the existing 42.5/45.9 macros. No label number changed (aux comparison with HEAD); new labels sec:guide and tab:guide only. Every numbers*.tex and figure PDF is byte-identical. Six builds: 0 errors, 0 undefined references; the overfull counts equal HEAD's (AQT main 2 vbox at the title page, single-column checks 9 and 11). Abstract 196 words.

### D-069 (2026-11-28): response to the internal review of Dr S. Sountharrajan (28 Nov 2026). Validation checks and one new held-out baseline test.
- **Why.** The internal review of the 17 Nov PDF (69 annotated comments plus a writing guide) asked for, among text changes: a larger D = 16 vs D = 20 truncation check including n = 40 (item 13); a figure or table for the per-U-query exponent evaluations of Section 7.2 (item 14); and an equal-cost comparison with standard windowless baselines, i.e. iterative (Kitaev) phase estimation and robust phase estimation (item 7). The user authorised all three on 28 Nov 2026, and authorised pushing the research branch to the public origin (item 8).
- **Part V (VALIDATION; no test).** research/overlap/run_d069_trunc.py re-decodes every third 50-phase shard of the D-061 held-out pool (seed 20261024; regenerated bit for bit by the unchanged harness, arms.d20_shard) at n = 12, 24, 40: 1,000 phase clusters per register size, 3,000 trials, EXT arm and informed shots at the EXT match, D = 16 and D = 20. Reported: fraction of identical cells per (n, arm), and the success difference D20 - D16 with a cluster-bootstrap CI. It re-decodes existing records; it is not a new look at any hypothesis, and no D-061 decision can change.
- **Part X (VALIDATION/DESCRIPTIVE).** The per-U-query Chernoff exponents rho_W of Section 7.2 (research/overlap/chernoff.py, unchanged) are tabulated and plotted against the boundary remainder for chunk windows and one- and two-bit overlap windows, m = 2-6. No data.
- **Part Q (CONFIRMATORY; pre-entry follows before any data).** Equal-cost windowless baselines; design recorded in the D-069 Part Q pre-entry below.

### D-069 Part Q pre-entry (2026-11-28, before any Part Q data): windowed QPE against windowless baselines at equal cost (confirmatory, one family)
- **Question.** At exactly equal quantum cost (U = 8 (2^n - 1) controlled-U applications per trial), how does the paper's base windowed design, [4]^B chunks with 8 shots each decoded by the trellis cell-MAP decoder (D = 16), compare in exact-numerator success with three standard windowless estimators? Item 7 of the internal review.
- **Arms** (research/overlap/d069q.py; all in the ideal analytic model, exact integer phases):
  - WIN: as above (the BASE arm of D-064, without overlap).
  - IQPE: iterative phase estimation with one control qubit and phase feedback, least significant bit first, 8 shots per bit at the same feedback angle, per-bit majority vote, exact 4-4 ties by a fair coin.
  - QPE: the textbook QPE outcome distribution (n control qubits, or one with feed-forward), 8 independent single-shot runs, estimate = most frequent outcome, ties by a fair coin among the tied outcomes.
  - RPE: robust phase estimation (Kimmel et al. 2015), one control qubit, no feedback, 4 cosine-basis and 4 sine-basis shots at every power 2^k, k = 0..n-1; atan2 angle per power; branch closest to the previous estimate.
- **Pool.** Fresh master seed 20261201 (test), strata S1_final_half, S2_boundary, S4_uniform (the D-061 strata, keyed to [4]^B), 1,000 phase clusters per stratum, one trial per cluster; n in {12, 24, 40}; 9,000 trials. Pilot: dev seed 20261202, 50 per stratum, used only to check the pipeline and timing; no design change follows from pilot results except a bug fix, which would be recorded here before the test.
- **Family Q (9 tests, Holm over the nine).** Per n: Q_IQPE = WIN - IQPE, Q_QPE = WIN - QPE, Q_RPE = WIN - RPE. Two-sided sign-flip within strata (20,000 flips, seed 0, p = min(1, 2 min(p+, p-)) with one-sided (b+1)/(N+1)). Decision: WINDOWED BETTER iff Holm p < 0.05 and est >= +1 pt; BASELINE BETTER iff Holm p < 0.05 and est <= -1 pt; otherwise EQUIVALENT iff the 90% cluster-bootstrap interval lies within [-1, +1] pt; otherwise INCONCLUSIVE. Two-sided because the direction is not predicted: the windowless arms need feed-forward (IQPE, QPE with one qubit), n control qubits (QPE) or no adaptivity (RPE), and none of them shares the boundary failure mode of the windowed design.
- **Descriptive.** Success of every arm per n (equal-weight and uniform stratum), single-shot textbook QPE success, faithful AWQPE (eps 0.9 and eps_safe) on the WIN data, WIN decode time.
- **What it can and cannot show.** Equal cost is in U-queries only; the arms differ in control qubits (WIN 4, IQPE/RPE 1, QPE n) and in feed-forward (IQPE and single-qubit QPE need it; WIN and RPE do not). The result is a statement about accuracy at equal U in the ideal model, not about hardware cost.
- **Code and analysis.** research/overlap/{d069q.py, run_d069q.py}, configs/d069q_test.yaml, research/analysis/scripts/summarize_d069q.py, tests research/tests/test_d069q.py (6/6). Hashes frozen in research/overlap/configs/d069q_frozen_hashes.json before the test; the runner refuses to start on any difference or on a second test run.
- **D-069 Part Q pilot (2026-11-28; dev seed 20261202; DEV, not a result).** Run research/results/d069q/20261128T073635Z_pilot, 9/9 shards, 20 s wall; summary research/analysis/tables/d069q_PILOT.json. Pipeline and timing only; no design change.
- **D-069 Part Q result (2026-11-28; single look, test seed 20261201; CONFIRMATORY).** Run research/results/d069q/20261128T073719Z: 180/180 shards, 268 CPU-s, 130 s wall, clean tree at 826a0c8, config hash 1be6b909c3027fd8 and code hashes as frozen, 9,000 trials, 0 exclusions; fingerprint (sha256 of the sorted per-shard sha256sum lines) 562a6c18576ec752fc30b94fdb34cb51f9574bdb7d36b46755a3d5c5dadcabf6. Summary research/analysis/tables/d069q_Q_CONFIRMATORY.json.
  - **Q_RPE: 3/3 WINDOWED BETTER.** WIN - RPE = +4.50 [2.50, 6.50] (n = 12), +3.57 [1.40, 5.67] (n = 24), +6.03 [3.80, 8.30] (n = 40) pts; Holm p <= 0.0012.
  - **Q_IQPE: 3/3 BASELINE BETTER.** WIN - IQPE = -3.53 [-5.47, -1.63], -6.70 [-8.67, -4.70], -9.70 [-11.70, -7.70] pts.
  - **Q_QPE: 3/3 BASELINE BETTER.** WIN - QPE = -5.33 [-7.17, -3.47], -6.53 [-8.40, -4.60], -12.13 [-14.17, -10.17] pts.
  - **Descriptive.** Success (equal weight) WIN 0.759 / 0.737 / 0.690; IQPE 0.795 / 0.804 / 0.787; QPE (mode of 8) 0.813 / 0.803 / 0.811; single-shot QPE 0.658 / 0.656 / 0.660; RPE 0.714 / 0.702 / 0.629; faithful AWQPE on the WIN data 0.604 / 0.516 / 0.405 (identical at both thresholds: with 8 shots per window no top-two ratio lies between eps_safe = 0.75 and 0.9).
  - **Reading.** At equal U in the ideal model, the estimators that use feed-forward (IQPE; QPE with one control qubit) or n control qubits (QPE) are more accurate than the windowed design, and the gap grows with n; the feed-forward-free single-qubit estimator (RPE) is less accurate. Windowed QPE is therefore a feed-forward-free design whose accuracy, once decoded near-optimally, lies between RPE and the feed-forward estimators. This qualifies the scope of every windowed result in Paper C and enters its Discussion and Limitations.
- **D-069 Part V result (2026-11-28; VALIDATION).** Run research/results/d069_trunc/20261128T073031Z (resumed once after a session interruption; existing shards kept), 60/60 shards; summary research/analysis/tables/d069_trunc_VALID.json. 1,000 clusters per n, EXT and SI arms: D = 16 and D = 20 disagree in 0/0 (n = 12), 1/1 (n = 24) and 0/2 (n = 40) trials; success differs by at most 0.11 pts. No D-061 decision is affected.
- **D-069 Paper C revision.** Main text restructured around the decoder result (sections_v2), run codes moved to SI Table S1, history (old Sections 5-6) to the SI, full proof of Proposition 1, C_w definition, Test 5 and the exponent figure added; title, abstract, conflict-of-interest disclosure, references and cover letter revised. Response document Paper/C/submission_AQT/RESPONSE_TO_INTERNAL_REVIEW_2026-11-28.md.

### D-069 Part W pre-entry (2026-11-30): trellis truncation check D = 16 vs D = 20 on Test 2's width cells (VALIDATION; no test)
- **Why.** The pre-submission audit (29 Nov, open item 1) noted that the held-out D = 16 vs D = 20 check (Part V) covers 4-bit windows only; for the 2- and 6-bit cells of Test 2 the truncation rested on the synthetic Gauss-Legendre check. User request (30 Nov): run it.
- **Design.** research/overlap/run_d069_trunc_w.py (new; no frozen file edited) regenerates every third 50-phase shard of the two D-063 family W cells ([2]^20 at n = 40, [6]^6 at n = 36; held-out seed 20261027; 20 shards = 1,000 clusters per cell, about a third of each stratum) with the frozen D-063 pieces, and decodes Test 2's two trellis arms, EXT and RR at the upper U match, at D = 16 and D = 20. Replay gate: per shard, `best` and the D = 16 success flags must equal the frozen D-063 shard (run 20261025T065202Z) trial by trial, else the shard FAILs and nothing is summarised. Reported per cell and arm: trials where D = 16 and D = 20 return different cells, success at each D, and D20 - D16 with a 5,000-resample cluster bootstrap CI (equal-weight strata). It re-decodes existing records; no hypothesis is tested and no D-063 decision can change. If D = 20 differs materially, it is reported as found and the Test 2 numbers are not edited.
- **Scope.** Covers Test 2's width cells only. The 2- and 6-bit descriptive cells of the D-061 pool (Test 1) are not re-decoded here.
- **Order disclosure.** A one-shard-per-cell pilot (shard c000 of each cell; timing, memory and replay gate only) was started minutes before this entry was written; its output is kept apart (research/results/d069_trunc_w/*_pilot) and not used in the summary.
- **D-069 Part W result (2026-12-01; VALIDATION).** Pilot research/results/d069_trunc_w/20261129T191921Z_pilot (2/2 shards, replay gate passed; timing only: about 2.3 min and 3.0 GiB per shard at m = 2, about 40 min and 6.6 GiB at m = 6). Full run research/results/d069_trunc_w/20261130T194521Z as pre-declared (user choice of the full size over a reduced m = 6 sample): 40/40 shards, every shard identical to D-063 run 20261025T065202Z at D = 16 (replay gate), 1 worker, 24,285 s wall, launch commit 737d832 (clean research/overlap tree), config hash e1cefdae025b7acf, fingerprint (repository-root convention) 98f30fcfdea3bcff0bcf531b4dee654921f7247171d3578e47729a558e5eea58. Summary research/analysis/tables/d069_trunc_w_VALID.json. 1,000 clusters per cell: [2]^20, n = 40: EXT and RR identical at D = 16 and D = 20 (0 disagreements). [6]^6, n = 36: EXT 4 disagreements (agreement 0.9960), success 0.808 vs 0.810, D20 - D16 = +0.19 pts [-0.19, 0.57]; RR 0 disagreements. In all, 4 of 4,000 decodes differ. No D-063 decision is affected; Test 2's numbers are unchanged. Paper C: one sentence in Section 3.3, SI Table S-trunc-W (tab_S_trunc_w, generated), SI Table S1 row; new macros TruncW* in numbers_d069.tex (existing macros unchanged).
- **D-069 Part Y: final submission audit corrections (2026-12-01; no new data).** Audit report: Faculty_Outcome_Deliverables/PaperC_AQT_REVISION_2026-12-01/07_FINAL_SUBMISSION_AUDIT_2026-12-01.md (outside this repository). Recomputations: Test 1 and Test 5 summaries re-derived from the raw shards are identical to the committed JSONs (except the date field); Table S23 fingerprints match. Changes: (1) Part X fractions: the "overlap window better" share was a k/97 count on the coarse grid [0.02, 0.98]; it is now the exact measure 2e* (31-34%, was 32-36%), and the t = 1 vs t = 2 share uses a 20,000-point midpoint grid over [0, 1) (73-76%, was 72-77%); d069x_exponents.json gains the fine-grid fields; the figure is unchanged. (2) New descriptive macros QUni* (uniform stratum S4 of Test 5, already in d069q_Q_CONFIRMATORY.json). (3) Text: textbook QPE added to the abstract, introduction, discussion and conclusion sentences on Test 5; Test 5 scoped (RPE configuration, standard baseline estimators); uniform-prior scope of Proposition 2; record symbol D -> \mathcal{D}; Table 2 caption no longer claims one meaning per symbol; decoder cost O(N_W 2^D Mbar); "point estimate" in the superiority rule; Test 4 upper-bracket values stated; break-even "439 or more trials". (4) SI: eight wrong pointers to main-text propositions, tables, figures and sections fixed; Table S23 lists public launch commits and adds the D-069 Q, V and W runs. (5) refs_C.bib: issue number of Cleve et al. removed. No result, seed, trial count or analysis setting changed. Title kept: "Near-Bayes Decoding, Not Overlap, Drives Accuracy in Windowed Quantum Phase Estimation" (user left the choice to the assistant, 1 Dec 2026).
