# Trellis-decoder feasibility report (A2; DECISIONS D-056)

Status: EXPLORATORY, analysis-only. Nothing here changes a frozen result, protocol or the Paper C manuscript.
Sections 5-9 are filled in as the gated phases complete; a phase that fails stops the report there.

## 1. Repository and artifact integrity (checked 2026-10-13, before any change)
- **Commits.** HEAD 1c2d472, local and not pushed. There are no uncommitted tracked changes. The untracked files are SUBMISSION_CHECKLIST.md and pre-existing unrelated outputs (blao_v7 partial CSVs and p2c/p4 `failed/` logs).
- **Frozen paths.** These are unchanged:
  - Paper/C/generated and Paper/C/figures since c6aa863;
  - Papers A and B since 90bc134;
  - no frozen file under research/awqpe or research/configs modified since experiments-frozen-2026-10-07;
  - the Paper C manuscript since the audit commit 31300ab.
- **Run fingerprints.** All 15 runs in docs/FREEZE_MANIFEST.md re-fingerprint identically.
- **D-055 artifacts, verified independently** by recomputing from the shards with code separate from the original summariser:
  - raw fingerprint b18aea81db7263c1…, and summary sha256 33690b89…, both as recorded;
  - 313/313 shards PASS, each with a successful rebuild and no column mismatches;
  - 46,854 trials and 15,618 phases;
  - Bayes(STATIC) − Bayes(SHOTS) −0.44 pp, awqpe_bl − Bayes(SHOTS) −2.45 pp, awqpe_bl − Bayes(STATIC) −2.00 pp;
  - the ES1 Δ is reproduced (+14.28 / +9.42 pp, equal to the frozen D-049 values);
  - GL128 agreement is 100% on 1,950 sampled trials.
- **Discrepancy found.** The D-055 run is not yet listed in docs/FREEZE_MANIFEST.md (bookkeeping only; to be added).

## 2. Observation model, exact objective and the trellis derivation

### 2.1 Observation model (as implemented)
- A block with offset k and width w (M = 2^w) returns one outcome y ∈ {0,…,M−1} per shot, with probability
  `p(y|φ) = K_M(frac(2^k φ) − y/M)`, where `K_M(θ) = sin²(Mπθ)/(M² sin²(πθ))` is periodic in θ with period 1.
  - Code path: research/awqpe/model/kernel.py, `block_probabilities` and `block_thetas`.
  - The decoders' likelihood uses `log max(p, LOG_FLOOR)`, with LOG_FLOOR = 1e-300 (research/awqpe/decode/likelihood.py).
- Shots are independent given φ. Outcomes are drawn by inverse CDF from pre-generated uniform streams, so each is an exact draw from p(·|φ).
- **Arms.** Every partition here is [4,…,4]: chunk j has offset 4j and width 4, B = n/4.
  - **ES1 STATIC:** each chunk has 8 shots (M=16); each O-ext_j (j = 0…B−2) has offset 4j, width 5 (M=32) and 4 shots (research/awqpe/blocks/geometry.py::extension_block).
  - **ES1 SHOTS (upper match):** chunk j has 8 + 4·nb_j shots, with nb_j the number of round-robin batches it received.
  - **E1 F-ext / G-ext:** chunks with S0 = 4 plus adaptive batches; O-ext_j blocks (mechanism ext, v=1; no bridge blocks in E1) with adaptive shot counts.
  - **E1 shots-only path:** chunks with EIG-adaptive shot counts.
- **Adaptive designs are ignorable.** Every placement or allocation decision depends only on past outcomes and on randomness independent of φ. The likelihood is therefore the product of the observed blocks' terms:

  `L(φ) = Π_b Π_y K_{M_b}(frac(2^{k_b} φ) − y/M_b)^{n_b(y)}`

- **Prior.** Uniform on [0,1), as in D1-R.

### 2.2 The decision target (identical to D1-R)
- The cell of φ is c(φ) = round(2^n φ) mod 2^n (`best_nbit_integer`). Success means the decoder returns c(φ_true).
- D1-R's target is **cell-MAP**, `c* = argmax_c ∫_{cell c} L(φ) dφ` (uniform prior). This is a marginal-MAP problem: maximise over the cell, integrate over the position inside it. It is distinct from:
  - **ML / joint MAP:** argmax_φ L(φ), then round. This is a max over the within-cell position too, i.e. the Viterbi/max-product objective if v is maximised.
  - **Per-digit marginal MAP:** argmax of each digit's sum-product marginal. It can combine digits into a cell that is not the cell-MAP.
  - **Sum-product (forward–backward) marginals:** these give posteriors, not a cell decision.
- The prototype implements the **cell-MAP** target exactly for a truncated model (§2.4). Joint-MAP (Viterbi) is reported only as a contrast.

### 2.3 Exact chain structure
- **Shift.** Let `ψ = φ + 2^{−(n+1)} mod 1`, `c = ⌊2^n ψ⌋`, `v = frac(2^n ψ) ∈ [0,1)`. Then c = round(2^n φ) mod 2^n, so the rounding cell of φ is the floor cell of ψ. Cell 0 becomes the contiguous interval [0, 2^{−n}) of ψ, which removes the wraparound at φ ≈ 0.
- **Digits.** `d_i = ⌊c/16^i⌋ mod 16`, with d_0 the least significant.
- **Partial phases.** For level ℓ = 1…B, `r_ℓ = ((c mod 2^{4ℓ}) + v) / 2^{4ℓ} ∈ [0,1)`. Then:
  - `r_1 = (d_0 + v)/16`;
  - `r_{ℓ+1} = (d_ℓ + r_ℓ)/16` (exact);
  - `r_B = ψ`.
- **Emission.** A block with offset k = n − 4ℓ (chunk j = B − ℓ and its O-ext_j) observes
  `frac(2^k φ) = r_ℓ − 2^{−(4ℓ+1)} (mod 1)`.
- **Numerical check (in memory, 200,000 random phases plus edge phases at n = 12, 16, 32):**
  - the cell identity is exact;
  - |θ − (r_ℓ − 2^{−(4ℓ+1)})| ≤ 4.6e-13 (float rounding);
  - the transition error is 0.
- **Consequence.** The likelihood is a chain: `L(c,v) = Π_ℓ E_ℓ(r_ℓ)`.
  - E_ℓ is the product of all blocks at level ℓ: the chunk plus O-ext. An O-ext window shares the state of the chunk with the same offset; its extra qubit only raises the resolution in r_ℓ (M = 32).
  - All blocks share (c, v). r_ℓ depends on d_0…d_{ℓ−1} and v, with weight 16^{−(ℓ−1−i)} on d_i.

### 2.4 Finite-precision state and exact transition
- **State.** `s_ℓ = ⌊2^D r_ℓ⌋ ∈ {0,…,2^D−1}`, with D a multiple of 4 and D ≥ 8.
- **Transition (exact, no approximation).**
  - Since ⌊x/16⌋ = ⌊⌊x⌋/16⌋, we have `s_{ℓ+1} = d_ℓ·2^{D−4} + ⌊s_ℓ/16⌋`: prepend the new digit and drop the low 4 bits.
  - Initial state: `s_1 = d_0·2^{D−4} + ⌊2^{D−4} v⌋`.
  - The residual v is therefore represented by the low D−4 bits of s_1. **There is no separate Q parameter:** Q = 2^{D−4} is implied.
- **The only approximation (truncated model T_D).**
  - Each E_ℓ is evaluated at the bin midpoint `r̂_ℓ = (s_ℓ + ½)/2^D`, with |r_ℓ − r̂_ℓ| ≤ 2^{−(D+1)} at every level.
  - The v-integral becomes a sum over the 2^{D−4} v-bins with weight 2^{−(D−4)}:

    `L_D(c) = 2^{−(D−4)} Σ_{w=0}^{2^{D−4}−1} Π_ℓ E_ℓ(r̂_ℓ(c, w))`

  - L_D(c) → ∫ L(c,v) dv as D → ∞, because each factor is continuous in r_ℓ wherever it is above the floor, and the error per factor argument is bounded by 2^{−(D+1)} independently of n.
- **Exact marginal-MAP on T_D by variable elimination.**
  - The state's low bits hold v and its high bits hold digits, so at every transition the dropped 4-bit group is either a v-group (while 4ℓ < D) or a whole digit d_{ℓ−D/4}. With D a multiple of 4, no group mixes the two.
  - Dropped v-groups are summed (log-sum-exp); dropped digits are maximised, with a 4-bit backpointer.
  - All v-groups leave the state before any digit, so every summation happens inside every maximisation. This is the valid order for `max_c Σ_v`, and the recursion returns exactly `argmax_c L_D(c)`.
  - At the last level, any remaining v-bits (when B < D/4) are summed, then the digit part is maximised. The cell is recovered by backtracking.
  - Viterbi (max over v as well) is a different objective (joint MAP) and is reported only as a contrast.
- **Wraparound and boundaries.**
  - The kernel is 1-periodic, so evaluating E_ℓ at r̂ − 2^{−(4ℓ+1)} needs no reduction.
  - ψ's floor cells cover [0,1) without wrap. Every partition here has width 4, so n is a multiple of 4.
- **Ties.** The argmax takes the lowest index at each maximisation (numpy). Tie handling can differ from the reference's; ties are counted and reported.

### 2.5 Complexity (per trial, per arm)
- **Emissions.** For each level, a trial-independent log-probability table of shape (2^D × M) is computed once and cached. Each trial's emission vector is then `counts (M) @ tableᵀ`, and batched over trials this is a matrix product. Time O(2^D · Σ_b M_b); memory O(2^D · M) per (level, width) table.
- **Recursion.** Reshape the 2^D-vector to (2^{D−4}, 16), reduce over the last axis (sum or max), and tile over the 16 new digits. Time O(2^D) per level, **not** O(Q·2^D·2^4) as first proposed. Memory O(2^D) for the forward vector plus O(B·2^{D−4}) bytes of backpointers.
- **Total.** O((n/4) · 2^D · M̄) time and O(2^D) working memory per trial.
- **Linear in n requires** fixed D, fixed chunk width (4), fixed maximum window (M ≤ 32) and a bounded number of blocks per level.
  - Whether a fixed D keeps the decisions accurate as n grows is an empirical question: the per-factor error is n-independent, but there are more factors.
  - It is checked by varying D at n = 12, 16 and 32.
- **Approximation sources.**
  1. Midpoint evaluation of emissions (error ≤ 2^{−(D+1)} in θ).
  2. The v-integral by a 2^{D−4}-bin rule.
  3. LOG_FLOOR, as frozen. This is part of the model, the same as in D1-R.
  4. Float64.
  - There is **no pruning and no candidate truncation** (unlike D1-R's candidate cells).

## 3. Prior art (verifiable)
- **Kitaev's reconstruction** (Kitaev 1995; Kitaev, Shen and Vyalyi 2002) estimates 2^{k−1}φ mod 1 at each scale and fixes φ's bits by consistency across scales with hard rounding. The chain r_{ℓ+1} = (d_ℓ + r_ℓ)/16 is this structure, so **the chain itself is not new**. Secondary description: arXiv:1902.11168; also arXiv:0904.3426.
- **Svore, Hastings and Freedman**, "Faster Phase Estimation", arXiv:1304.0741 (QIC 14, 2014): multi-bit inference across scales with efficient classical post-processing.
- **Bayesian phase estimation on grids:** Wiebe and Granade, arXiv:1508.00869; adaptive grid refinement, arXiv:2009.07898.
- **Bayesian robust phase estimation:** Hurant, Sun, Jia, Kim and Brown, arXiv:2407.18339 (2024). It replaces RPE's trigonometric step with Bayesian estimation, for single-qubit calibration.
- **Overlapping windowed blocks with consistency stitching:** Shukla and Vedula, arXiv:2509.05010. Hard pass/fail consistency over top-k candidates.
- **Trellis (BCJR) inference over quantised phase states** is standard in communications for phase noise; this is an analogy, not a QPE result.
- **Closest "soft" precedent.** Svore, Hastings and Freedman (arXiv:1304.0741) modify Kitaev's inference to use the continuous per-scale estimate instead of the rounded octant. That keeps more information, but it is not a Bayesian or trellis decoder over windowed counts.
- **Related but distinct.** QPE multi-eigenvalue Bayesian or time-series post-processing (O'Brien, Tarasinski and Terhal, arXiv:1809.09697). Soft (BP/BCJR) decoding is standard in quantum error correction, but it decodes syndromes, not phase digits.
- **Not found in our searches** (two further extended searches on 2026-10-13): exact marginal-MAP (soft, Bayesian) trellis decoding over the digit chain for windowed multi-bit QPE counts, with a cell-MAP target. This is a **conjectured** gap, not an established novelty claim.

## 4. Prototype design
- Implementation: research/analysis/prototypes/trellis_decoder.py. It is separate from the production decoders and imports frozen code read-only.
- Decoders:
  - `cell_map` — exact marginal-MAP on T_D, the target;
  - `joint_map` — Viterbi, as a contrast;
  - `log_mass(c)` — the truncated-model evaluator used by the brute-force tests.
- D ∈ {8, 12, 16}.

## 5. Tiny-instance correctness and convergence (Gate 1): PASS
- **(a) DP correctness.** The DP objective equals brute-force enumeration of the same truncated model to at most 7e-15, and the argmax is identical on every non-tied trial. Configurations covered:
  - n=8 at D=8, 12, 16 (residual left in the final state);
  - n=12 at D=8 (one digit drop) and D=12 (boundary case);
  - n=16 at D=8 (two digit drops) and D=12.
  - The synthetic data included cell-edge, wrap (φ≈0, φ≈1), centre and zero-count blocks, plus O-ext blocks.
  - Encoded in research/tests/test_trellis_prototype.py (16 tests, all passing). The tests also cover the chain identities (n = 8…32, with float tolerance 2^(k−52)), exact integer transitions, determinism, table caching and failure handling (bad n, bad D, a non-chunk offset, a count-shape mismatch).
- **(b) Convergence to exhaustive exact-model cell-MAP** (trellis_gate1b_EXPLORATORY.json). Reference: 128-node Gauss–Legendre masses over **all** 2^n cells; GL64 and GL128 agree 100%.

| Case | D=8 agree / success | D=12 agree / success | D=16 agree / success | Exact (GL128) success | Viterbi D=16 agree / success |
|---|---|---|---|---|---|
| n=8, 300 trials | 98.0% / 0.917 | 100% / 0.917 | 100% / 0.917 | 0.917 | 99.3% / 0.913 |
| n=12, 60 trials | 96.7% / 0.867 | 98.3% / 0.883 | 100% / 0.900 | 0.900 | 98.3% / 0.883 |

- **Reading.**
  - Cell-MAP on the truncated model converges to exact-model cell-MAP as D grows, and D=16 matched it on every tested trial.
  - The joint-MAP (Viterbi) objective is measurably different and slightly worse, confirming that the decision target matters.
  - Ties: none occurred in the brute-force tests beyond the excluded near-ties (< 1e-9).

## 6. E1 validation and go/no-go (Gate 2): GO
- **Sample.** Fixed in D-056: 20 shards per register, evenly spaced over the sorted ids; 717 trials per register and path. All 40 shards replay every stored E1 column exactly.
- **Reference.** The D1-R midpoint R10 cell-MAP winners. They are an accurate approximation (Gauss-Legendre validated), not a certified optimum: D-054's own criterion was not met.

| Register, path | Ref. success | D=8: Δ pp / agreement | D=12: Δ pp / agreement | **D=16: Δ pp / agreement** |
|---|---|---|---|---|
| n=12, F-ext | 0.8285 | −0.84 / 96.65% | +0.00 / 100% | **+0.00 / 100%** |
| n=12, shots | 0.8103 | −0.28 / 98.05% | −0.14 / 99.86% | **+0.00 / 100%** |
| n=16, F-ext | 0.8298 | +0.28 / 95.26% | +0.42 / 99.30% | **+0.00 / 100%** |
| n=16, shots | 0.8368 | −0.98 / 95.40% | −0.28 / 99.72% | **+0.00 / 100%** |

- **Decision.** The pre-declared rule (D=16; |Δ| ≤ 0.3 pp and agreement ≥ 99% on every register and path) is met. D=12 would have failed at n=16 F-ext; the thresholds were not changed.
- **Caveat.** At D=16 with n ≤ 16 the state holds every digit, so Gate 2 validates the emission and residual approximation at resolution 2^−17, not the digit dropping used at n=32.
  - Digit dropping is exact by Gate 1(a), including n=16 at D=8 (two drops) against brute force.
  - Its accuracy is set by the same per-level bound. At n=32 this was checked internally (§7).
- **Cross-implementation check** (D-056 amendment 4): on all 46,854 frozen ES1 n=12 trials, the trellis (D=16) and D-055's independent midpoint/candidate Bayes decoder choose the same cell in 100.000% (overlap arm) and 99.998% (shots arm; 1 trial) of trials, with identical success. This covers ES1's static design: a 4-shot O-ext at every boundary, and round-robin shots.
- **Viterbi contrast.** Joint-MAP success on F-ext at D=16: 0.8215 (n=12) and 0.8312 (n=16). It differs from cell-MAP, as expected for a different objective.

## 7. ES1 n=32 (Gate 3; authorised by the GO). EXPLORATORY
- **Data.** All 313 n=32 shards. Every stored non-timing column was reproduced, and the rebuilt counts re-decode to the stored awqpe_bl and faithful outcomes in every trial. 46,854 trials, 15,618 phase clusters.
- **Costs.** From the D-053 ledger: STATIC has 8 shots per chunk plus 4 per O-ext (5 control qubits); SHOTS at the upper match has one extra 4-shot batch per chunk, at **1.41×** STATIC's U-queries. The arms are **not** equal-cost.

| Decoder and arm (D=16) | Exact success |
|---|---|
| trellis cell-MAP, STATIC (overlap) | 0.8169 |
| trellis cell-MAP, SHOTS | 0.8003 |
| awqpe_bl, STATIC (frozen ES1 outcome) | 0.7519 |
| faithful AWQPE, SHOTS (frozen ES1 outcome) | 0.5044 (ε=0.9) / 0.5920 (ε_safe) |

| Difference (equal-weight cluster bootstrap, 95% CI; no p-values) | Estimate |
|---|---|
| trellis(SHOTS) − awqpe_bl(STATIC) | **+4.84 pp [4.47, 5.22]** (S4: +5.79) |
| awqpe_bl − trellis, both on identical STATIC data | −6.50 pp [−6.78, −6.22] |
| trellis(STATIC) − trellis(SHOTS) | **+1.66 pp [1.35, 1.97]** |
| trellis(SHOTS) − faithful(SHOTS) | +29.59 (ε=0.9) / +20.83 (ε_safe) pp |

- **Sensitivity to D.**
  - D=12 versus D=16: cell agreement 99.38% (STATIC) and 99.52% (SHOTS), with rates within 0.04 pp. D=8 versus D=16: about 94%.
  - Amendment 3, D=16 versus D=20 on two fixed shards (600 trial-paths): 100% agreement and identical success.
  - The D=16 decisions are stable to the precision checked. This is an internal check, not an external reference; no exact n=32 reference is feasible.
- **Reading under the rule declared before the run.**
  - trellis(SHOTS) beats awqpe_bl(STATIC) by more than 1 pp, so **ES1's posterior-free practical niche does not survive at n=32 under the tested conditions.** A linear-time approximate-Bayes decoder is affordable, and on the extra-shots data alone it beats overlap decoded by awqpe_bl. On identical overlap data it beats awqpe_bl by 6.5 pp.
  - The frozen ES1 confirmatory result itself is unaffected: overlap + awqpe_bl beats extra shots + faithful AWQPE.
- **New, post hoc observation.**
  - Under the trellis decoder, overlap beats more expensive extra shots at n=32 (+1.66 pp), whereas under approximate Bayes at n=12 extra shots were slightly better (−0.44 pp, D-055).
  - If it replicates, overlap's value grows with the register size even under near-optimal decoding.
  - It is exploratory and confounded with the comparator's cost composition; it needs a pre-registered held-out test.

## 7b. Development pilot of a possible ES2 (D-057; development split only; no claim)
- **Design.** New development-split data (seed 20261021) generated by the committed es_shard for n ∈ {12, 16, 24, 32, 40}; 900 trials and 300 clusters per n; U ratio 1.409. Every rebuild re-decodes to es_shard's outcomes; D12 versus D16 agreement ≥ 99.0%.

| n | P1 = trellis(overlap) − trellis(shots) | P2 = trellis(shots) − awqpe_bl(overlap) | trellis(overlap) − awqpe_bl |
|---|---|---|---|
| 12 | −0.89 [−3.11, 1.22] | +3.44 [1.00, 6.00] | +2.56 |
| 16 | 0.00 [−2.33, 2.22] | +2.67 [0.22, 5.22] | +2.67 |
| 24 | +1.89 [−0.22, 4.00] | +3.44 [0.89, 6.00] | +5.33 |
| 32 | +3.11 [0.78, 5.44] | +4.11 [1.33, 6.89] | +7.22 |
| 40 | +1.44 [−1.11, 3.89] | +7.56 [4.44, 10.56] | +9.00 |

- **Reading.**
  - P2 is positive at every n, matching the frozen n=32 analysis.
  - P1 is near zero at n ≤ 16 and positive in point estimate at n ≥ 24, but only n=32 excludes zero at this sample size.
  - The pattern matches the frozen results (n=12: −0.44 pp; n=32: +1.66 pp) without establishing a trend.
- **Sizing.** Cluster SDs are 0.19–0.22, so a ±0.5 pp 95% half-width needs about 5,400–7,600 clusters per cell. Trellis D=16 cost at n=40 is about 50 ms per trial-path. A confirmatory ES2 with about 6,000 clusters × 3 replicates per cell at 4 registers is a few CPU-hours, feasible after the exams.

## 8. Runtime and memory scaling
- **Synthetic profile** (trellis_profile_EXPLORATORY.json; timing only; ES1-like design; batch T=50; minimum of 3 repeats):
  - log-log slope of time against n is 1.22, 0.82 and 0.81 at D = 8, 12 and 16 (n = 12…60);
  - at D=16, 4.3 ms per trial at n=12 and 16.9 ms at n=60;
  - cached tables are 56–344 MB, linear in n;
  - decode working memory with T=50 is 203–529 MB.
- **On the frozen n=32 data:** a median 38.9 ms per trial-path at D=16 (8 concurrent workers); 4,013 CPU-s for all 313 shards and all three D values; peak 471 MB per worker.
- D=20 is feasible but costs about 15× the time and 4.2 GB.
- **Implementation limits.** n ≤ 62 (int64 cells). Float64 resolution of frac(2^k φ) is about 2^(k−52), i.e. about 6e-8 at k=28, far below the kernel resolution of 1/32. The simulator's outcome fidelity degrades above about n=40 (D-053).

## 9. Commands, hashes, tests, outputs
- **Tests.** `python -m pytest -q research/tests`: 255 passed, comprising 239 pre-existing tests plus 16 prototype tests (research/tests/test_trellis_prototype.py).
- **Commands:**
  - `python -m research.analysis.prototypes.trellis_e1_validate --max-workers 9` (Gate 2)
  - `python -m research.analysis.prototypes.trellis_es1_n32 --max-workers 8` (Gate 3; refuses without a Gate-2 GO)
  - D=20 check: inline driver over `trellis_es1_n32.shard` with DS=(16, 20), BATCH=5, on the first and middle sorted n=32 shards (output in research/results/trellis_es1_n32_D20check/)
  - `python -m research.analysis.prototypes.trellis_profile`
  - `python -m research.analysis.prototypes.trellis_gate1b`
- **Outputs and fingerprints** (`find <run> -type f | sort | xargs sha256sum | sha256sum`):
  - Gate 2: research/results/trellis_e1_validation/20261012T204105Z, fingerprint 08aaf083ae5c74bc…; table trellis_e1_validation_EXPLORATORY.json (sha256 7bfc2d256ad5e42d…).
  - Gate 3: research/results/trellis_es1_n32/20261012T204523Z, fingerprint f32edb04921e81eb…; table trellis_es1_n32_EXPLORATORY.json (sha256 9b185e45452aa3bb…).
  - D=20 check: research/results/trellis_es1_n32_D20check/, fingerprint 3336b89290aec996….
  - Profile: trellis_profile_EXPLORATORY.json (sha256 d7748e6a4670d5e5…).
- **Code.** Every manifest records the sha256 prefixes of the prototype files. Frozen code is imported read-only; git shows no change under frozen paths.

## 10. Recommendation for Paper C
1. **Do not keep ES1's "posterior-free practical niche" as a conclusion.**
   - The confirmatory ES1 result stands as stated: overlap + awqpe_bl beats extra shots + faithful AWQPE.
   - The manuscript's current interpretive sentences ("the stronger practical result for pipelines that cannot afford a posterior") are now contradicted by exploratory evidence that such a posterior is affordable in O(n·2^D). They should be revised after the meeting. The manuscript is untouched tonight.
2. **Reframe around decoding.**
   - The evidence chain (D1-R, D-055, D-056) supports a single thesis: in windowed QPE, most of the loss sits in the stitching decoder, and a structured near-Bayes decoder recovers it at linear cost.
   - On the frozen n=32 records it adds about 21–30 pp over faithful AWQPE on the same shots, and 6.5 pp over awqpe_bl on the same overlap.
3. **The structured decoder is the strongest candidate contribution, but it is not yet a claim.**
   - Required before claiming it: a pre-registered held-out test (sketch below), a written method section with the derivation of §2, and a careful novelty statement. The chain structure is Kitaev's; the soft marginal-MAP trellis was not found in prior work.
   - Given exams from 23 Oct, the test belongs after the exams.
4. **Overlap's role becomes an empirical question worth one confirmatory test:** does overlap beat extra shots under near-Bayes decoding, and does the advantage grow with n?
5. **Do not abandon the direction.** Do not overstate it either: there is no evidence beyond n=32, no noise, no comparison with Alok's overlapping-block design yet, and no certified optimum.

**Proposed confirmatory test (ES2; protocol sketch only, not authorised or run).**
- Fresh held-out pool with a new seed; n ∈ {16, 24, 32, 40}, all [4,…,4].
- Arms: STATIC overlap (as ES1) and round-robin SHOTS to U ≥ U(STATIC), both decoded by the trellis at D=16, with awqpe_bl and faithful as secondary decoders.
- Primary estimands per n:
  - P1 = trellis(STATIC) − trellis(SHOTS), the value of overlap under near-Bayes decoding;
  - P2 = trellis(SHOTS) − awqpe_bl(STATIC).
- Holm over 8 tests; sizing from a development pilot only; D=20 convergence check on a fixed subset.
- It needs its own decision record superseding nothing, and an explicit statement that the result is a different estimand from ES1.
