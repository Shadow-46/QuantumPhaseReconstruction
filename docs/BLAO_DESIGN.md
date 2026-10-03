# Boundary-Local Adaptive Overlap (BLAO): design, revision 3.1 (accepted baseline)

**Status.**
- The design r3.1 is accepted.
- The Track-B decoder `awqpe_bl` is implemented (`research/awqpe/decode/awqpe_bl.py`) and has passed deterministic validation V0-V6, with V7 reported: the integrated gate passes in all 18 cells (record: `docs/BLAO_VALIDATION.md`).
- No Track-A signal code exists, and no stochastic pilot, dev or test run has been made. **No BLAO performance result exists.**
- P5-P10b are frozen and untouched.

**Revision history.**
- **r1 (2026-09-28).** First draft.
- **r2 (2026-09-29).** Qualified the conditional-rescue claim; split the design into Track A and Track B; added the n = 16 example, falsification criteria and the pilot.
- **r3 (2026-09-30).** Applied the corrections from the scientific review:
  - BL-1's rationale is corrected, and BL-1 is downgraded to exploratory.
  - BL-2 uses a full-circle posterior and is labelled a heuristic.
  - BL-3 now targets the local (K_j+1)-bit cell, with a stable decision rule.
  - A Track-A estimand compares BLAO directly with the frozen strategy at equal U.
  - A replayed-timing diagnostic (originally called a "timing-matched control") and per-boundary U logging are added.
- **r3.1 (2026-09-30).** Clarification pass:
  - BL-3's timing now comes from the frozen global rule, so κ and η are removed; alternatives A and B are evaluated and rejected.
  - T is relabelled a partial, replayed-timing diagnostic.
  - D3 becomes a predeclared novelty check with a null rule.
  - The finite-shot D2 figure in the worked example is marked unresolved, with the limit argued.
  - B1's held-fixed inputs are enumerated.
  - δ_A and δ_B are declared pragmatic thresholds, fixed before data.
  - Track B locality, widths, the raw-reading definition and a harm rate are specified.
  - The worked-example metric is corrected.
  - Falsification is split into protocol rules, confirmatory criteria and diagnostics.
  - The pilot arm count and gate are corrected.

---

## 0. What the P6 follow-up does and does NOT establish

Revision 1 cited "overlap placed at the responsible boundary j* rescues 91-100%". **That is withdrawn as evidence for BLAO.**
- In the analysed variant (ext_v1_gated_A2 with awqpe_ext), the trigger `lowerhalf_mask` and the decoder rule in `awqpe_ext_decode` require the **same** predicate: the corrected chunks j+1..B equal exactly 10...0.
- The 91-100% is therefore a rescue rate within a subset selected by that shared predicate. It says nothing about overlap placed at j* for any other reason, under any decoder.

What the follow-up does establish:
- (i) At n = 16, the frozen trigger essentially never places overlap at upper boundaries.
- (ii) The shot-fixable failures there are mostly higher-order errors.

## 1. Notation

**Chunks and boundaries.**
- Chunks i = 0..B−1 are MSB-first, with widths m_i > 1, offsets k_i = Σ_{l<i} m_l, and M_i = 2^(m_i).
- Boundary j (0 ≤ j ≤ B−2) separates chunk j from chunk j+1. It has K_j = k_{j+1} bits above it.

**The boundary variables.**
- x_j = 2^(K_j) φ, q_j = ⌊x_j⌋, q'_j = q_j mod M_j, and r_j = frac(x_j) ∈ [0,1).
- β_j = 1[r_j ≥ 1/2].
- The local cell is C_j(φ) = ⌊2^(K_j+1) φ + 1/2⌋ mod 2^(K_j+1), the best (K_j+1)-bit numerator.

**Block law** (paper, Lemma 3.3).
- Chunk i's block sees δ_i = frac(2^(k_i) φ), with P(y|φ) = K_(M_i)(δ_i − y/M_i).
- The chunk-(j+1) block sees δ_(j+1) = r_j exactly.
- The chunk-j block sees M_j δ_j = q'_j + r_j.

**Target.** N* = ⌊2^n φ + 1/2⌋.

**Raw reading of a block** (Track B uses only this).
- t1 = argmax_y N(y), with ties broken by the decoder's seeded jitter.
- It is taken **before** Algorithm 1's ambiguity rule (min(t1,t2) for flagged non-final chunks) and **before** any Algorithm 2 correction.

**Overlap actions** (unchanged from P6).
- O-ext_j: chunk j re-measured with width m_j + 1 (v = 1).
- O-bridge_j: width m_j at offset K_j − 1.
- A batch is S0 shots, with at most A overlap batches per trial.
- The mechanisms are never mixed within an arm.

**U-query cost of one shot of a block (k, m):** q(k,m) = 2^k (2^m − 1), as in P6 and the paper's Table 1. A trial's U is Σ over blocks of shots × q.

**Observables at decision time t.**
- The counts of all chunk and overlap blocks, and the shot and U ledger.
- The D2 grid log-likelihood ℓ_t(g) on φ_g = g/G.
- Nothing else: not φ, j*, strata or cell labels.

**Success metric for every BLAO analysis: exact numerator.**
- S = 1[ N̂ = N* ], where N̂ is the decoder's n-bit numerator. For D2 that is N̂ = ⌊2^n φ̂_MAP + 1/2⌋ mod 2^n.
- This is stricter than the tolerance criterion `tol` used for the P6 primary tables, so BLAO numbers are not comparable with P6 tables. The frozen comparators are re-run on the fresh pools.

---

## 2. Two separate research questions

| | **Track A: BLAO-D2** | **Track B: boundary-local extended decoder `awqpe_bl`** |
|---|---|---|
| Question | Does a boundary-local overlap-selection signal outperform the frozen P6 **global-EIG** selection, under D2, at equal U? | Can a D1-type decoder use an O-ext block at boundary j via a locally certified substitution, instead of the whole-lower-part 10...0 predicate? |
| What varies | The trigger only. The decoder (D2) is fixed and uses every block. | The decoder rule only (primary). Triggers are secondary. |
| Frozen comparator | ext_v1_eig_A2 and bridge_s1_A2 (P6 D2 selections; `trigger: eig`, global n-bit cell) | awqpe_ext on the same trajectories (primary); awqpe_ext + lowerhalf_gated, i.e. ext_v1_gated_A2 (secondary) |
| Mechanisms | O-ext and O-bridge (separate arms) | O-ext only |
| Primary signal | BL-3 | none: the decoder is compared on identical data |

**Rules against conflation.**
- Each track has its own primary family.
- A Track-A result is never evidence for Track B, or the reverse.
- Trajectories may be *shared* where the trigger does not depend on the decoder being evaluated (§7). Each track's estimand is still computed separately.
- No D2 decode is ever combined with an awqpe_bl decode.

---

## 3. Track A: signals

**Common protocol.**
- Each arm is P6's B4-style process: information-gain (frozen P5 `eig_cell`) chunk shots, plus at most A overlap batches. S0, r and A are as in P6.
- What differs between arms is only how overlap timing and placement are decided (§3.4, §4).

### 3.1 BL-3: boundary-local EIG on the local cell (PRIMARY Track-A signal)

**Target hypothesis set.** At boundary j, the overlap block O_j is meant to distinguish competing values of the local cell C_j: the hypotheses H_c : C_j(φ) = c, over the values c that carry posterior mass.
- **Motivating failure type** (an empirical hypothesis; the pilot instruments it): the D2 posterior splits between φ and φ ± 2^−K_j. These differ by 2 in C_j, so the target separates them.
- They share β_j, so a target based on β_j could not separate them; revision 2's BL-3 target was wrong for this reason.

**Score.** Let π_t(g) ∝ exp ℓ_t(g) on the posterior support (tail mass ≤ 10^−6, as in eig_cell_support). Let c_j(g) = C_j(φ_g), precomputed per (G, K_j). Then

  I_j = I(C_j ; Y_(O_j)) = H( Σ_g π_t(g) p_(O_j)(·|g) ) − Σ_c π_t(C_j = c) · H( Σ_(g: c_j(g)=c) π_t(g|c) p_(O_j)(·|g) ).

This is exactly the frozen `eig_cell_support` computation with cell resolution K_j + 1 instead of n, restricted to the candidate overlap block. C_j is essentially a coarsening of the n-bit cell (up to double-rounding ties), so I_j ≲ I(C_n ; Y_(O_j)), the frozen global score of the same block.

**Decision rule** (the single definition; no free constant). At each step t, on the arm's own posterior π_t:
1. **When (the frozen rule, unchanged).** Compute the frozen global scores I(C_n ; Y_a) for every eligible action a: all chunk blocks, and every overlap candidate O_j of the arm's mechanism, while the overlap budget remains.
   - If the frozen argmax is a chunk block, take that chunk-shot batch.
   - If it is any overlap candidate, this is an overlap step.
2. **Where (the local surrogate).** On an overlap step, place the batch at j_t = argmax_j I(C_j ; Y_(O_j)) over budget-eligible boundaries, with ties broken by seeded jitter.

**Justification.**
- The decision to spend an overlap batch at all is the frozen, already-validated global rule, applied to the same objective (n-bit cell) for every competing action. No local-to-global comparison is ever made, so no scale constant is needed.
- The only thing BL-3 changes is *which boundary* an overlap batch goes to.
- Under common random numbers, the BL-3 arm and the frozen arm are identical up to and including the first overlap decision. That decision is made on an identical posterior, and the arms can differ only in its placement.

**Alternatives considered and rejected.**
- **(A) The global n-bit objective, restricted to candidate j.** The score of boundary j would be I(C_n ; Y_(O_j)), which is *exactly* the frozen arm's score for that candidate. Its argmax over boundaries reproduces the frozen placement identically. **A collapses to the frozen strategy and would provide no Track-A signal.** Scoring the same objective from restricted (local-only) evidence would only give a noisier estimate of the same quantity, so it is not a distinct hypothesis either.
- **(B) A local-to-global information ratio.** I(C_j;Y)/I(C_n;Y) for the *same* block is well defined: it is the share of that block's information about the local cell. But no ratio comparing local-cell information of an overlap block with global information of a chunk block has a decision-theoretic interpretation. Rejected.
- **(C) The local-cell surrogate for placement only, with global timing: ADOPTED (above).** The Track-A hypothesis is therefore stated explicitly as: **"placing overlap batches by a boundary-local surrogate objective, I(C_j ; Y), improves the global exact-numerator success relative to placing them by the global objective, when the decision to take an overlap batch is made by the same global rule."**

### 3.2 BL-2: adjacent-window consistency (EXPLORATORY; secondary in both tracks)

**Full-circle local posteriors** (flat priors, grids of 64·M points on [0,1)). Neither window is anchored on a noisy argmax.
- **Upper (chunk j).** π_up(δ) ∝ Π_y K_(M_j)(δ − y/M_j)^(N_j(y)) for δ ∈ [0,1).
  - Since frac(M_j δ_j) = r_j, P_up = Σ_δ π_up(δ) · 1[frac(M_j δ) ≥ 1/2].
- **Lower (chunk j+1).** π_low(r) ∝ Π_y K_(M_(j+1))(r − y/M_(j+1))^(N_(j+1)(y)).
  - P_low = Σ_r π_low(r) · 1[r ≥ 1/2].

  s_j^(BL2) = P_up (1 − P_low) + (1 − P_up) P_low.

**Status.** This is a **heuristic statistic** formed from two *marginal* posteriors under *separate* flat priors. It is **not** a joint posterior probability of disagreement, or of anything else. The joint posterior of β_j given both blocks would multiply the likelihoods.

**Relevance.** It concerns β_j, the borrow bit. That makes it more pertinent to Track B's borrow decision than to Track A's C_j target.

**Known weakness, measured not assumed.** With few shots, the upper window's sub-bin information may be weak, so P_up ≈ 1/2.

### 3.3 BL-1: local split statistics (EXPLORATORY ablation; secondary in both tracks)

For block i, ρ_i = N_i(t2_i)/N_i(t1_i).

- **U_j = ρ_j · 1[t2_j ≡ t1_j ± 1 (mod M_j)].**
  - The chunk-j peak straddles two adjacent values when frac(M_j δ_j) = r_j ≈ 1/2.
  - This is a defensible local proxy for "r_j near 1/2": the regime where chunk j's raw reading is unreliable (case B of §6).
- **L_j = ρ_(j+1) · 1[{t1_(j+1), t2_(j+1)} = {M/2 − 1, M/2}],** with M = M_(j+1).
  - The chunk-(j+1) reading flips between M/2 − 1 and M/2 at M r_j = M/2 − 1/2, i.e. **r_j ≈ 1/2 − 1/(2M)** (15/32 for M = 16), **not** at r_j = 1/2. Near r_j = 1/2 that block reads M/2 sharply, so L_j ≈ 0 there.
  - **L_j does not measure β_j uncertainty.** It detects boundaries where the raw MSB of chunk j+1 is unstable. There, Algorithm 2's borrow into chunk j is decided by the *correction of chunk j+1 from chunk j+2*: the borrow is not locally determined by the adjacent pair.
  - This is relevant to Track B, because awqpe_bl's substitution would bypass that non-local path. It is not aligned with Track A's C_j target.
- s_j^(BL1) = max(U_j, L_j), with τ1 fixed at 0.5 for the pilot.
- **BL-1 contains an exact-value indicator**, so it is subject to the redundancy diagnostic D1 (§8). It is an ablation, not a hypothesis carrier.

### 3.4 Replayed-timing diagnostic (T): a partial timing control, NOT a clean causal isolation

**Definition.**
1. For each trial, run the frozen arm F (same mechanism) and record the step indices at which F took an overlap batch.
2. Arm T takes overlap batches at exactly those step indices, placed at argmax_j I(C_j ; Y_(O_j)) on T's own posterior.
3. At every other step T takes the frozen chunk-shot action on its own posterior.

**What T identifies.**
- At F's *first* overlap step, T, F and BL-3 have identical histories under CRN, so the three placements are compared on an identical posterior. That single decision is a clean placement comparison, and it is exactly what diagnostic D3 (§8) measures.
- After the first placement that differs, the trajectories diverge:
  - T's later overlap steps are forced to F's step indices, which were chosen on *F's* posterior, not T's.
  - T's later chunk actions respond to T's own posterior.
- So after divergence, T mixes placement with an externally imposed schedule.
- **T vs F is therefore a diagnostic of "BL-3 placement under F's schedule". It does not isolate boundary-selection quality from timing, and no claim is based on it.**
- Since BL-3 (§3.1) already uses the frozen timing *rule*, BL-3 vs F is the policy-level primary comparison. T is kept only to show whether the result depends on the schedule.
- T's U differs from F's, so T vs F uses the §4.2 equal-U procedure as well.

**Per-boundary U logging (all arms).** For every overlap batch, log the boundary, the mechanism, the batch's shots and U, and the step index. Report U spent per boundary, and the composition of total U (chunk vs overlap).

---

## 4. Track A: primary estimand (BLAO vs frozen global-EIG, at equal U)

### 4.1 Units and metric
- **Outcome.** Exact-numerator success S ∈ {0,1} (§1), decoded by D2.
- **Pairing.** Arms share per-block common-random-number outcome streams, the phase and the replicate. One trial = one (phase, replicate, cell), where cell = (partition, S0, r).
- **Cluster unit.** The phase (phase_id within partition). Replicates are nested in phases.
- **U accounting.** Per trial, U = Σ_blocks shots × q(k,m), including overlap blocks.

### 4.2 Equal-U procedure: direct matching between the two arms
For a trial with BL-arm cost U_L and frozen-arm cost U_F, the cheaper arm is continued with frozen P5 `eig_cell` chunk-shot batches of size S0, on the same CRN streams, after its own process ends. Success is recorded after each batch.
- **Primary: the conservative bracket, which favours the comparator.**
  - If U_F ≤ U_L: F is continued to the **first** batch with U ≥ U_L (upper bracket), and L is used as is.
  - If U_L < U_F: L is continued only to the **last** batch with U ≤ U_F (lower bracket), and F is used as is.
  - So the comparator never has less U than the BL arm, and the BL arm never has more.
- **Sensitivity bracket (cheaper-arm upper allowance).** Whichever arm is cheaper receives the upper-U allowance:
  - If U_F ≤ U_L, F is continued to the first batch with U ≥ U_L, and L is used as is. This is identical to the primary bracket in this case.
  - If U_L < U_F, L is continued to the **first** batch with U ≥ U_F (upper bracket), and F is used as is.
  - It is always reported, never used for claims, and invalid matches are counted as for the primary.
  - *Protocol clarification (2026-10-03), not result-driven.* r3.1's "the opposite bracket" did not say which arm receives the upper allowance and contradicted "the cheaper arm, whichever it is, gets the upper bracket". The sensitivity bracket was not computed in the pilot. The primary bracket is unchanged.
- **Invalid matches.** If a continuation reaches the per-block stream cap before the target, the trial is excluded from that comparison, and the exclusions are counted and reported per arm (as in D-022).
- Separate shots-only (B2m) brackets, as in P6, are still computed and reported for context. They are **not** the BL-vs-frozen estimand.

### 4.3 Effect size, inference and multiplicity
- **Per-trial difference.** D_t = S(L_cons) − S(F_cons).
- **Primary effect.** Δ = the mean over phase clusters of the per-cluster mean D_t, in percentage points. Cells get equal weight.
- **CI.** 95% phase-cluster bootstrap (percentile, 5,000 resamples). Also a 90% interval, used for the equivalence decision.
- **Test.** A one-sided sign-flip permutation test on cluster means (H1: Δ > 0; 20,000 permutations).
- **Primary family (Holm).** {BL-3 vs F} × {ext, bridge}: 2 comparisons.
- **What the primary identifies.** BL-3 and F share the timing *rule* and differ in the placement rule. The contrast is a **policy-level** effect of the placement rule; it is well defined under CRN.
  - It is not a per-step isolation: after the first differing placement, the two trajectories' posteriors, and hence their later timing, legitimately differ.
  - Trials in which every overlap decision agrees produce identical trajectories, so D_t = 0 exactly (see D3).
- **Secondary (no claims).** T vs F (replayed-timing diagnostic, §3.4), BL-1 vs F, BL-2 vs F, equal-shot versions, and the sensitivity bracket.

### 4.4 Minimum practically meaningful effect (a pragmatic design threshold)
- **δ_A = 0.25 percentage points** of exact success.
- **This is a pragmatic design threshold, not a statistically derived one.** It encodes the smallest improvement this project would consider worth reporting as a better overlap *strategy*. That is set at roughly half the size of the entire frozen P6 D2 overlap benefit (+0.56 pts).
- **Caveat.** That benefit was measured with a different metric (`tol`, not exact numerator), so the correspondence is approximate and δ_A carries no inferential meaning beyond its stated purpose.
- **δ_A is fixed now, before any BLAO data, and may not be changed after the pilot or dev.** Pilot variance is used only to size the pools (below), never to choose δ.
- **Decision rule** (§8, C-A).
  - **Pass:** Holm-adjusted p < 0.05 and Δ ≥ δ_A.
  - **Falsified (no practically meaningful gain):** the upper bound of the 90% CI is < δ_A, i.e. the one-sided test of Δ < δ_A rejects at 5%. This covers both "equivalent" and "worse".
  - **Otherwise inconclusive.** That is reported, and never counted as a pass.

**Power.** The pilot's per-cluster variance of D_t is used **only** to size the dev and test pools, so that the 90% CI half-width is ≤ δ_A/2. It is not used for any decision.

---

## 5. Track B: the boundary-local extended decoder `awqpe_bl`

### 5.1 Lemmas (infinite-shot limit; proven)

**L1.** Write x_j = q_j + r_j. In the limit (mode of the kernel), O-ext_j reads w = 2 q'_j + round(2 r_j) mod 2^(m_j+1). Hence ⌊w/2⌋ = q'_j iff r_j < 3/4.
- At r_j = 3/4 the widened peak is an exact tie between readings that floor differently; the strict inequality excludes it.
- The tie at r_j = 1/4 is harmless: both candidates floor to q'_j.

**L2.** The best n-bit chunk j equals q'_j unless r_j ≥ 1 − 2^−(n−K_j+1). Since n − K_j ≥ 2, that threshold is ≥ 7/8.

**Certificate.** In the limit the chunk-(j+1) raw reading is y = round(M r_j) mod M, with M = M_(j+1). If y ∈ Y_safe = {M/4, …, 3M/4 − 2}, then r_j < (y + 1/2)/M ≤ (3M/4 − 3/2)/M < 3/4.
- Y_safe excludes the wrap reading 0, which could mean r_j ≈ 1.
- Any finite-shot false certificate needs a misreading of at least 2 bins, because r_j ≥ 3/4 means y_true ≥ 3M/4.

### 5.2 Width restriction (resolved)
- **The substitution is defined only at boundaries with m_(j+1) = 4** (M = 16, Y_safe = {4, …, 10}).
- At any other boundary, awqpe_bl applies awqpe_ext's rule unchanged.
- **Width 2 is excluded.**
  - With the 2-bin margin, Y_safe = {1}, which certifies only r_j < 3/8 and misses r_j ≈ 1/2 entirely: useless.
  - With a 1-bin margin, a false certificate needs only an adjacent misreading: unsafe.
- **Width 3 is excluded (deferred).**
  - Property P2 (equality with awqpe_ext on 10...0 lower parts) requires 5 ∈ Y_safe. The raw reading may be M/2 + 1 when the corrected value is M/2.
  - That forces a 1-bin margin, and a false certificate would then need only an adjacent misreading.
  - Width 3 would need its own analysis and a new decision record before any use.
- **Width ≥ 5** is not needed by any BLAO partition and is out of scope.
- **All BLAO partitions have m = 4** ([4,4,4], [4,4,4,4]).

### 5.3 The rule
Algorithm 2 runs LSB to MSB unchanged, except at an eligible boundary j (upper chunk j): **if** O-ext_j has at least one shot **and** the raw reading of the chunk-(j+1) block lies in Y_safe, **then** set chunk j := ⌊t1(O-ext_j) / 2⌋ mod M_j, with no borrow. Otherwise apply Algorithm 2's rule. Here t1(O-ext_j) is that block's raw reading.

### 5.4 Locality (what is and is not local)
- **Local.** The substitution *decision* and the *substituted value*. They use only the O-ext_j block and the chunk-(j+1) block's raw reading.
- **Not local: the fallback path.** When the rule does not fire, Algorithm 2 uses the *corrected* chunk j+1, whose correction depends on chunk j+2's MSB, recursively down to chunk B.
- **Not local: special-chunk handling.** Algorithm 2 step 1 finds the rightmost nonzero raw chunk equal to 10...0, a global scan, and it affects b_corr at boundary j−1.
  - After a substitution at boundary j, the special-chunk test at boundary j−1 still refers to the *raw* chunk j, as in Algorithm 2.
  - This interaction is left exactly as in Algorithm 2 and is exercised by validation item V6.
- **So the claim is:** awqpe_bl makes a *locally certified substitution* inside an otherwise unchanged, non-local Algorithm 2. It is not a fully local decoder.

### 5.5 Deterministic validation (all must pass before any Track-B stochastic run)
- **V1.** With no O-ext blocks: equal to faithful AWQPE, bit for bit.
- **V2 (P2, in the infinite-shot limit).** Wherever awqpe_ext would substitute, awqpe_bl substitutes the same value.
  - In the limit, awqpe_ext substitutes only when the corrected chunk j+1 is 8 with all lower chunks corrected to 0. Chunk j+2's corrected MSB is then 0, so **no borrow into chunk j+1 is possible**, and chunk j+1's Algorithm-1 value must itself be 8. Unflagged, the raw reading is exactly 8. Flagged with an adjacent top pair, the pair is {8, 9}, so the raw reading is 8 or 9. All of these lie in Y_safe. (Erratum, corrected after deterministic validation: r3.1 wrongly allowed a raw 9 "via a borrow". The property is unaffected.)
  - **At finite shots the implication can fail.** Algorithm 1 sets min(t1,t2) for a flagged chunk even when t1 and t2 are *not* adjacent (e.g. t1 = 13, t2 = 8 gives 8). awqpe_ext may then substitute while awqpe_bl, reading t1 = 13 ∉ Y_safe, falls back to Algorithm 2.
  - V2 therefore verifies the limit statement exhaustively, and enumerates the finite-shot discrepancy set. Its frequency is reported as diagnostic D6.
- **V3.** Infinite-shot limit on the V1 failure set: never worse than awqpe_ext.
- **V4.** Infinite-shot limit on a dense generic grid: zero new failures (carry and tie checks, including r_j = 3/4).
- **V5.** Locality of the decision: resampling chunks j+2..B never changes the substitution decision or value at boundary j (unit test).
- **V6.** Special-chunk interaction: exhaustive check over raw-chunk configurations of [4,4,4] that substitution plus the unchanged step-1 scan never produces an output worse than awqpe_ext in the limit.
- **V7 (finite-shot harm and rescue, exact from the kernel).** For r_j on a fine grid in [0,1), m = 4, and S ∈ {4, 8, 16}, compute:
  - the rescue probability R(r_j, S) = P(awqpe_ext wrong, awqpe_bl right) at boundary j;
  - the harm probability H(r_j, S) = P(awqpe_ext right, awqpe_bl wrong).
  - Report where H exceeds R. It is expected near the top of Y_safe (r_j ≈ 0.55-0.66), where the widened peak can slip up from 2q'+1 to 2q'+2, and at S = 4, where ties among spread outcomes can yield far raw readings.
  - This is reported before the pilot. **It is not a pass/fail gate unless H > R integrated over r_j uniform**, in which case Track B stops.

### 5.6 Track-B estimands
- **Primary B1: a DECODER comparison on identical data** (not an overlap-placement experiment).
  - For each trial of the Track-A frozen O-ext arm F-ext, the two decoders receive **exactly the same input object**, and only the decoding rule differs. Held fixed:
    - the phase φ and the replicate;
    - the per-block random streams (CRN seed), and hence the **measurement counts of every chunk block and every O-ext block**;
    - the shot allocation per block (the whole trajectory);
    - the overlap geometry: which boundaries received O-ext blocks, v = 1, and the batch counts;
    - ε (both at 0.9, or both at ε_safe), and hence Algorithm 1's flags and b_ml values;
    - the tie-breaking jitter arrays, which are generated once per trial and passed to both decoders.
  - F-ext's trigger is the D2-posterior global EIG. It does not depend on either D1-type decoder's output, so the trajectory is exogenous to the comparison.
  - Identical data means identical U, so no bracketing is needed.
  - B1 measures the value of the local substitution rule *given F-ext's overlap placement*. The result is conditional on that placement distribution and says nothing about where overlap should be placed.
  - Per trial, D_t = S(awqpe_bl) − S(awqpe_ext). Δ_B1 = R − H, the cluster mean. Also report the paired rescue rate R and harm rate H separately.
- **Secondary B2: against the frozen best.** The best awqpe_bl configuration vs awqpe_ext + lowerhalf_gated (ext_v1_gated_A2), with the §4.2 equal-U procedure. Continuations are decoded by each arm's own decoder.
- **Shots-only context brackets (B2m).** Decoded by faithful AWQPE at the same ε (awqpe_vectorised). This equals both awqpe_ext and awqpe_bl without overlap blocks (V1).
- **Primary family (Holm).** B1 at ε ∈ {0.9, ε_safe}: 2 comparisons.
- **Pool sizing (clarification, 2026-10-03).** The §4.4 sizing rule is applied to B1 with δ_B: the 90% CI half-width of Δ_B1 must be ≤ δ_B/2. The pilot's derived requirement and its cost are recorded in docs/BLAO_PILOT.md. δ_B is unchanged, and the observed pilot effect is not used to reduce the sample size. The required pool has **not** been adopted; that decision is pending.
- **Minimum effect.** δ_B = 1.0 percentage point. Like δ_A, this is a **pragmatic design threshold**, not statistically derived.
  - It is roughly half the smallest frozen P6 extended-decoder primary effect (+2.47 pts, measured under `tol`).
  - It is fixed now and may not be changed after seeing any BLAO data.
  - The decision rule is as in §4.4.

---

## 6. Worked example: n = 16, [4,4,4,4] (a constructed illustration; NOT evidence)

This single phase was **constructed** to sit at r_0 ≈ 1/2. It illustrates a *mechanism*.
- It says nothing about how often that mechanism occurs in a population of phases.
- It is **not** evidence for Track A or Track B performance.
- The numbers come from the existing decoders in an exploratory scratch calculation (not a pilot).

  2^16 φ = 5·4096 + 2051.3 = 22531.3,  N* = 22531 = 0101 1000 0000 0011 → chunks (5, 8, 0, 3).
  Boundary 0: x_0 = 16φ = 5.50081, so q_0 = 5 and r_0 = 0.50081.

**Block readings.** The kernel probabilities below are also checked analytically.

| Block | Phase × M | Most likely outcomes |
|---|---|---|
| chunk 0 (k = 0) | 5.5008 | 6 (0.408), 5 (0.405), 7 (0.046) |
| chunk 1 (k = 4) | 8.0129 | 8 (≈ 1 − (π·0.0129)²/3 ≈ 0.9995) |
| chunk 2 (k = 8) | 0.2062 | 0 (0.868) |
| chunk 3 (k = 12) | 3.3000 | 3 (0.738) |
| O-ext_0 (k = 0, m = 5) | 32φ = 11.0016 | 11 (≈ 0.99999) |

**Mechanism (deterministic given the raw readings).**
- Chunk 2 (raw 0) and chunk 3 (raw 3) both have MSB 0, so chunk 1 stays 8 with MSB 1. There is no special chunk (the rightmost nonzero chunk is 3).
- So chunk 0 borrows whenever it is unflagged.
- A raw 5 then becomes 4: an error of 4096 LSB. Algorithm 2 assumes the raw chunk is the rounded value, while here it is the floor.
- **lowerhalf_gated cannot fire.** The lower parts are 1000 0000 0011, 0000 0011 and 0011; none is 10...0. Firing at boundary 0 would require chunk 3 to read 0, about 0.7% per shot needing a plurality of 16.
- **awqpe_bl's certificate holds.** The chunk-1 raw reading 8 ∈ Y_safe, and ⌊11/2⌋ = 5 = q'_0 by L1 and L2. Chunks 2 and 3 are not consulted by the substitution.

**Illustrative figures** (ε = 0.9, 16 shots per block, 200,000 trials):

| Case | Probability | Algorithm 2 output | Exact success given the case |
|---|---|---|---|
| A: t1 = 6, unflagged | 0.450 | 5 | 0.999 |
| B: t1 = 5, unflagged | 0.440 | 4 | ≈ 2·10^−4 (only via a chunk-1 misreading) |
| C: flagged | 0.109 | min(5,6) = 5 | 0.994 |

- Faithful AWQPE exact success: 0.558.
- awqpe_ext output equals faithful AWQPE in all trials.
- **Case B is specific to ε = 0.9.** At ε_safe, chunk 0 is flagged more often and case B shrinks.

**D2 on this phase: exact-numerator result (computed during deterministic validation; see docs/BLAO_VALIDATION.md).**
- The r2 figure of 99.4% used a tolerance criterion (error ≤ 2^−16), which also accepts the neighbouring numerator 22532 (0.7 LSB away). **It is withdrawn and not used.**
- **Finite shots (S = 16), exact-numerator criterion, identical counts for both decoders.** This is **one constructed phase, 10,000 trials**: an illustration, **not a population result**.

  | Decoder | Exact success | Wilson 95% CI |
  |---|---|---|
  | Faithful AWQPE (ε = 0.9) | 55.3% | 54.3-56.3% |
  | D2 (grid refinement 2) | 86.0% | 85.3-86.7% |

  - D2's failures are mostly the neighbouring numerator 22532 (13.1% of trials): a last-bit rounding error driven by the finest block (16δ₃ = 3.3), not the boundary-0 mechanism. About 0.9% are ±4096 (boundary-0) errors.
  - **D2 does not "handle" this example at finite shots on the exact metric.**
- **Infinite-shot limit** (argued, not rigorously proven).
  - The expected log-likelihood is maximised at θ = φ and is locally quadratic.
  - With the scratch grid G = 2^18, φ·G = 90125.2, so the nearest grid point is g = 90125. It is 0.2 grid steps away, against 0.8 for g = 90126.
  - In the finest block (k = 12), these two points lie 0.05 and 0.20 bins from the truth, where the local-quadratic approximation is accurate.
  - So the limit MAP is g = 90125, and N̂ = ⌊2^16·90125/2^18 + 1/2⌋ = ⌊22531.25 + 0.5⌋ = 22531 = N*.
  - This establishes limit consistency only, not finite-shot performance.
- **Relevance.** Regardless of the D2 figure, the example was constructed for the D1 mechanism. **It provides no evidence for Track A**, and it illustrates only the Track-B mechanism.

---

## 7. Minimal pilot (DESIGN ONLY; not implemented, not run)

**Purpose.** Feasibility and instrumentation only. No selection, tuning or claim is made from pilot data. The one permitted use of pilot data is sizing the pools (§4.4).

**Fresh phase pool.**
- `make_phase_table` with a new master seed 20261010, split "dev", strata S1_final_half, S2_boundary and S4_uniform. S5's fixed paper phases are excluded.
- Asserted before running: no φ within 2^−40 of any φ in the P5-P9 or P10 phase tables. The phases are logged.
- Seeds 20261011 (BLAO dev) and 20261012 (BLAO test) are reserved.

**Settings.**
- Partitions [4,4,4] and [4,4,4,4], so every boundary is Track-B eligible (m_(j+1) = 4).
- 4 phases per stratum and 3 replicates, i.e. 36 trials per partition.
- S0 = 4, dS = S0, r = 2, A = 2.
- Constants fixed a priori: τ1 = 0.5 (BL-1) and τ2 = 0.25 (BL-2).
- BL-3 has no free constant: its timing is the frozen rule, and its placement is an argmax (§3.1).

**Trajectory arms.** Each is simulated once per trial; decoders are applied afterwards.

| # | Arm | Trigger / placement | Mechanism | Decoded by |
|---|---|---|---|---|
| 1 | REF: B2, P5 eig shots, no overlap | none | none | D2; faithful at ε = 0.9 and ε_safe |
| 2-3 | F-ext, F-bridge (frozen P6) | global EIG (`eig`) | ext / bridge | D2; F-ext also awqpe_ext and awqpe_bl at both ε (Track B primary B1) |
| 4-5 | BL3-ext, BL3-bridge | BL-3 (§3.1): frozen timing rule, local-cell placement | ext / bridge | D2; BL3-ext also awqpe_bl at both ε (B2 candidate) |
| 6-7 | T-ext, T-bridge (replayed-timing diagnostic) | F's overlap step indices, BL-3 placement | ext / bridge | D2 |
| 8-9 | BL2-ext, BL2-bridge | BL-2 > τ2 | ext / bridge | D2; BL2-ext also awqpe_bl at both ε (exploratory) |
| 10-11 | BL1-ext, BL1-bridge | BL-1 > τ1 | ext / bridge | D2; BL1-ext also awqpe_bl at both ε (exploratory) |
| 12 | G-ext (frozen ext_v1_gated_A2) | lowerhalf_gated | ext | awqpe_ext at ε = 0.9 and ε_safe; also awqpe_bl as a V2 consistency check (expected identical apart from the V2 finite-shot discrepancy set) |

**Exact counts.**

| Kind | Count |
|---|---|
| Reference arms | 1 (#1) |
| Track-A arms | 10 (#2-11), of which frozen comparators 2, BL-3 2, replayed-timing diagnostics 2, BL-2 2, BL-1 2 |
| Track-B trajectory arms | 1 (#12). Track B's primary B1 uses arm #2's trajectories, and its exploratory decodings use #4, #8 and #10. These reuse trajectories; they are not new arms. |
| Replayed-timing diagnostics (T) | 2 (#6, #7), included in the Track-A count; diagnostic only (§3.4) |
| **Total trajectory arms** | **12** |
| Track-B decoder evaluations on shared trajectories | 4 trajectories (#2, #4, #8, #10) × awqpe_bl × 2 ε |

- Equal-U continuations (§4.2) and B2m brackets are *derived* runs, not arms.
- Trajectory sharing is legitimate because every shared trigger (global EIG, BL-3, BL-2, BL-1) is computed from counts or the D2 posterior, never from the awqpe_ext or awqpe_bl output. The Track-A and Track-B estimands stay separate.
- Revision 2's arm "awqpe_bl + lowerhalf_gated (isolates the decoder change)" was wrong. By P2, that trigger fires only where awqpe_bl ≡ awqpe_ext (up to the V2 finite-shot discrepancy set). It is replaced by B1, and kept (#12) only as a consistency check.

**Instrumentation outputs (no inference).**
- Per-boundary firing rate, placement distribution and U spent.
- The share of U spent on overlap.
- D3: the agreement between BL-3's and the frozen EIG's boundary choice (definition and rule in §8). At the pilot this is instrumentation only; the null rule is applied on dev.
- Score distributions of BL-1/2/3, and the P_up distribution.
- The redundancy diagnostic D1.
- The overlap budget exhaustion rate.
- The equal-U match validity rate.
- Paired R and H for B1.
- Runtime and peak memory.
- Invariants: leakage test; bit-identity of arms #2, #3 and #12 with the P6 code paths; V1-V6.
- **j*-placement statistics are recorded as instrumentation only.** At about 36 trials per partition with a low D2 failure rate they are **not estimable** and are not used for any gate or claim.

**Gate from pilot to dev** (all must hold):
1. **Validation and invariants.** V1-V6 pass, V7 is reported, and the pilot invariants pass.
2. **No failures.** No crashes, and runtime and memory are within budget.
3. **Non-degenerate score, per signal (BL-1, BL-2, BL-3).**
   - (a) Within at least one boundary, the score's distribution across decisions has an interquartile range > 10^−6.
   - (b) In at least 10% of decision steps, its ranking of boundaries differs from its modal ranking.
   - A signal failing (a) or (b) is dropped from dev.
   - **Firing rate at the provisional threshold is reported but is not a gate.** A signal is never rejected merely for firing near 0% or 100% under a provisional constant.
4. **Pilot performance numbers are never gates.**

**Estimated cost.** 12 trajectory arms × 72 trials, plus continuations: minutes on the existing CPU runner.

---

## 8. Falsification framework

### A. Protocol rules (not tests)
- **P1.** Fresh pools only (seeds 20261010-12). No P5-P9 phase is used for BLAO selection, tuning or claims. (Replaces r2's F1, which was not evaluable.)
- **P2.** BL-3 has no tunable constant. Dev decides only whether the exploratory signals (BL-1, BL-2) continue. δ_A and δ_B are fixed in this document and never changed. Nothing is tuned on test.
- **P3.** A decision record with config hashes freezes the design before the single test run.
- **P4.** Track separation (§2).
- **P5.** No Track-B stochastic run before V1-V6 pass.
- **P6.** Invalid equal-U matches are excluded and counted, never imputed.

### B. Confirmatory criteria (evaluated on the fresh BLAO test pool; dev results are preliminary)

| ID | Metric | Comparator | Equal-U rule | Minimum effect | Test | Family | Outcome |
|---|---|---|---|---|---|---|---|
| C-A | Exact-numerator success, D2 | BL-3 vs frozen F, per mechanism (ext, bridge) | §4.2 direct matching, conservative bracket primary | δ_A = 0.25 pts | One-sided cluster sign-flip; 95% and 90% cluster-bootstrap CIs | Holm over 2 | **Pass:** Holm p < 0.05 and Δ ≥ δ_A. **Falsified:** 90% upper bound < δ_A. **Otherwise inconclusive.** |
| C-B | Exact-numerator success | awqpe_bl vs awqpe_ext on identical F-ext trajectories, per ε (0.9, ε_safe) | Identical data (none needed) | δ_B = 1.0 pt | As C-A, on the paired D_t (= R − H) | Holm over 2 | As C-A. Additionally **falsified** if V1-V6 fail, or if V7 shows harm exceeding rescue integrated over r_j. |

**Track-level conclusions.**
- **Track A** is rejected if C-A is falsified for both mechanisms.
- **Track B** is rejected if C-B is falsified at both ε.
- **Dev-stage early stops.** Test is not run, and the negative or null result is recorded, if either:
  - the dev 90% upper bound is < δ for both mechanisms (Track A) or both ε (Track B); or
  - the D3 null rule below triggers (Track A).

### C. Diagnostics (reported; never falsification by themselves)
- **D1: trigger redundancy** (replaces the Cohen's-κ criterion).
  - (i) **Pre-data definition audit.** Each signal's definition is classified by whether it contains exact-value indicators. BL-1 does; BL-2 and BL-3 do not.
  - (ii) **Pre-specified predictability test.**
    - Features: the raw readings of chunks j..B plus the boundary index.
    - Classifier: a depth-3 decision tree predicting fire/no-fire per (trial, step, boundary).
    - Evaluation: 5-fold cross-validation grouped by phase cluster.
    - Metric: balanced accuracy (insensitive to class imbalance), with a cluster-bootstrap CI.
    - A signal with balanced accuracy ≥ 0.95 is flagged as *reconstructible from exact chunk values*.
  - This is a diagnostic of redundancy with an exact-value rule. **It is not a proof that a signal is or is not "hard-coded".**
- **D2: placement at j*.** An analysis-only truth label, among baseline failures. Not estimable at pilot scale; reported at dev and test with CIs. It was r2's F6.
- **D3: the Track-A novelty check** (predeclared; it has a pre-set consequence).
  - **D3a, clean.** At the first overlap decision of each trial, the BL-3 and frozen arms have identical posteriors under CRN. The agreement rate there is A1 = P(argmax_j I(C_j;Y_(O_j)) = frozen placement), with a phase-cluster bootstrap CI.
  - **D3b, descriptive.** At every later overlap decision of the BL-3 arm, compare its placement with the placement the frozen score would choose on the same (BL-3-arm) posterior.
  - **Null rule, applied on dev per mechanism.** If A1 ≥ 0.95 with the lower 95% CI bound ≥ 0.90, then BL-3 is declared *not a distinct placement policy* for that mechanism. Track A records a **null result** for it ("global EIG already places overlap at the boundary the local surrogate selects"), and that mechanism does not proceed to test.
  - **The question that would remain** if agreement is near total: none for Track A. The design must not try to manufacture a distinction.
  - **Structural reason.** Trials whose placements all agree yield D_t = 0 exactly, so any Track-A effect can only come from disagreement trials. D3a therefore bounds how large Δ can be.
  - **Reporting.** Δ restricted to disagreement trials is reported descriptively. It is conditional on a post-treatment event, so it carries no claims.
- **D4.** Overlap budget exhaustion rate, and per-boundary U composition. It was r2's F7.
- **D5.** BL-2's P_up distribution (the weakness check).
- **D6.** Track-B R and H by boundary and stratum; V7's analytic harm map; the frequency of the V2 finite-shot discrepancy set.
- **D7.** Equal-shot comparisons, and the sensitivity (opposite) bracket.

---

## 9. Readiness

**Mathematically established** (proven, §5.1):
- Lemmas L1 and L2, and the Y_safe certificate in the infinite-shot limit, for v = 1 and m_(j+1) = 4.
- The worked-example case analysis given raw readings.
- BL-3 = I(C_j ; Y) as a correct mutual-information formula, approximately bounded by the frozen global score of the same block.
- BL-1 and BL-2 as well-defined statistics.

**Empirical (untested):**
- Any finite-shot benefit in Track A or Track B.
- Whether D2's residual failures have the targeted C_j-bimodal structure.
- Whether BL-3's placements differ from global EIG's often enough to matter.
- BL-2's informativeness.
- The finite-shot sufficiency of the 2-bin Y_safe margin, especially at S0 = 4.
- The frequency of the V2 finite-shot discrepancy set.
- Whether awqpe_bl's rescues exceed its harms.

**Corrections made in r3.** BL-1 rationale corrected and downgraded; BL-2 full-circle and labelled heuristic; BL-3 retargeted to C_j (its absolute-floor κ/η rule is superseded in r3.1); direct BL-vs-frozen equal-U estimand with δ_A, CI, test and family; timing-matched control and per-boundary U; Track-B locality stated precisely; width 2 and width 3 excluded with justification; raw reading defined; V2 limited to the infinite-shot limit, with a finite-shot discrepancy set; V7 harm and rescue added; B1 decoder isolation replaces the invalid arm; worked-example metric corrected and D2's 99.4% withdrawn as a success figure; falsification split into protocol, confirmatory and diagnostic, with D1 replacing κ; arm counts recomputed; the gate now uses score non-degeneracy.

**Corrections made in r3.1.**
- BL-3 has a single definition: the frozen global rule decides *when*, the local-cell surrogate decides *where*, with no free constant. Alternative A would collapse to the frozen placement; alternative B has no decision-theoretic interpretation.
- T is a partial, replayed-timing diagnostic. Only the first overlap decision is a clean placement comparison.
- D3 is a predeclared novelty check with a null rule.
- The worked example's finite-shot D2 figure is unresolved; only the limit is argued.
- B1's held-fixed inputs are enumerated, and B1 is labelled a decoder comparison.
- δ_A and δ_B are declared pragmatic thresholds, fixed before data.

**Deterministic validation that must pass first:** V1-V6, with V7 reported (§5.5). The exact-numerator worked-example figures (faithful and D2, at S = 16) are recomputed there.

**Outcome (2026-10-03; see docs/BLAO_VALIDATION.md).**
- **V0-V6.** All pass.
- **V7.** Integrated R ≥ H in all 18 (boundary structure × S × ε) cells; the smallest margin is +0.0143.
- **Recorded caveat.** Harm locally exceeds rescue in two r_j bands:
  - (i) r_j ≈ 0.19-0.28, at the lower edge of Y_safe, where the widened block is itself at a half-bin tie (local maximum H = 0.063 vs R = 0.023 at S = 4);
  - (ii) r_j ≳ 0.66, above Y_safe (finite-shot false certificates and the widened peak slipping up a bin).
- These are finite-shot effects, not deterministic counterexamples. V7 is boundary-local and does not imply population-level performance, which is the question B1 addresses.

**What the stochastic pilot will test:** feasibility and instrumentation only (§7). No hypothesis is tested by the pilot.

**No BLAO performance result exists.**

---

## 10. Dev protocol (locked 2026-10-03, after the pilot; D-037, D-038, D-039)

Every item is labelled by its status:
- **[SPEC]** protocol specification;
- **[PILOT-INPUT]** a pilot-derived sizing input;
- **[IMPL]** an implementation interpretation;
- **[OPEN]** not yet determined; it must be resolved before dev.

No pilot diagnostic is used as evidence. The non-inferential pilot diagnostics stay in docs/BLAO_PILOT.md.

**Track B (B1, awqpe_bl vs awqpe_ext on identical F-ext trajectories).**
- [SPEC] δ_B = 1 pp, unchanged. Rule (§4.4 applied to B1): the 90% CI half-width of Δ_B1 must be ≤ δ_B/2, with z = 1.645.
- [SPEC] Estimator: equal cell weight over the two cells n = 12 ([4,4,4]) and n = 16 ([4,4,4,4]), matching the analysis.
- [PILOT-INPUT] SDs of the cluster means: s₁₂ = 0.2643 and s₁₆ = 0.4134, each from 12 pilot clusters.
  - n = z²(s₁₂² + s₁₆²)/(4(δ_B/2)²) = 6,514.5.
  - **6,515 phase clusters per cell, 13,030 in total, 3 replicates per cluster (39,090 trials).**
  - The pooled-SD figure of 12,550 is **not** used.
  - The observed pilot effect is **not** used.
  - The variance estimate rests on only 12 clusters per cell, so it is substantially uncertain: roughly ×0.56 to ×2.4 on n at 90%. **That uncertainty does not modify the target.**
- [SPEC] The dev pool uses master seed 20261011 (reserved in §7), the same strata as the pilot (S1_final_half, S2_boundary, S4_uniform), and a fresh-pool guard against every prior phase table, including the BLAO pilot.
- [SPEC] **Stratum allocation (D-038).** Each cell has S1_final_half 2,172, S2_boundary 2,172 and S4_uniform 2,171 clusters, so 6,515 exactly. Each stratum is drawn deterministically with its own count from its own seed domain (`make_phase_table(..., strata=(s,))`). The allocation is recorded in the run manifest.

**D3 (Track-A novelty check).**
- [SPEC] D3 reuses the Track-B dev pool. No separate phase pool is created.
- [SPEC] D3 is a separate diagnostic and does not alter the Track-B sizing.
- [SPEC] **D3 sample (D-038).** The entire Track-B dev pool: all 6,515 phase clusters per cell, 3 replicates each. There is no separate minimum-N or power calculation; the sample is frozen by the pool itself.
- [SPEC] **D3 aggregation (D-038).** D3 is evaluated independently for ext n=12, ext n=16, bridge n=12 and bridge n=16; n=12 and n=16 are never pooled. A cell passes iff A1 ≥ 0.95 **and** the lower 95% bound ≥ 0.90. A mechanism satisfies the null rule only if **both** of its cells pass.
- [SPEC] **D3 estimator (frozen, D-039).** A1 = (first overlap decisions on which BL-3 and the frozen rule agree) / (first overlap decisions) in the cell. There is one first decision per trial that reaches an overlap decision; later decisions are D3b, descriptive only.
  - **On every bootstrap replicate:** A1* = total agreeing first decisions ÷ total first decisions, summed across the resampled clusters.
  - Whole phase clusters are resampled with all 3 replicates kept. Cluster-level A1 values are **not** averaged with equal cluster weights.
  - This preserves the per-decision A1 estimand while respecting the phase-cluster bootstrap unit.
- [IMPL] **D3 CI (D-038), an implementation specification of an underspecified r3.1 detail.**
  - r3.1 specifies a phase-cluster bootstrap CI but not the interval construction.
  - Frozen for this dev run: phase clusters are resampled with replacement, every resampled cluster keeps all 3 replicates, and the same ratio is recomputed on each resample. The interval is the **percentile two-sided 95%** interval from 5,000 resamples (bootstrap seed 20261011). Its lower bound is used for the criterion.
  - This is **not** a claim about what r3.1 originally mandated.

**Track A.**
- [SPEC] **Symmetric D3 fallback (D-039).** For each mechanism (ext, bridge), D3 is evaluated first.
  - If both of its cells pass, no full Track-A dev comparison is run for it.
  - If **either** cell (n=12 or n=16) fails, the pre-specified full Track-A comparison for that mechanism (§4.3: BL-3 vs F, D_t on the primary conservative bracket, with the sensitivity bracket reported) is evaluated on the **same** dev pool.
  - No separate pool is created for it, and no sample-size calculation is derived from the pilot's D_t variance, which was effectively zero.
  - It is a **dev diagnostic**. A later confirmatory claim for either mechanism would need a separately powered experiment, sized from the frozen dev result. This dev pool is never retroactively treated as confirmatory.
- [IMPL] The BL-3 and F trajectories and both equal-U brackets are computed for every trial of both mechanisms in the single dev run. The analysis evaluates D3 first and opens the Track-A comparison only through this gate (`summarize_blao_dev.py`).
- [SPEC] No claim is made from the pilot.

**Verification of the frozen P6 path.**
- [IMPL] The main dev run uses replica-only frozen-P6 trajectories. The frozen P6 code stays byte-unchanged (asserted against 3372b19).
- [IMPL] **One dev shard per cell** (n=12 and n=16; D-039) is selected for full verification before the run, by a seeded draw over that cell's shards that is independent of outcomes: `generator(20261011, stable_int("blao_dev_fullverify"), stable_int(cell))`. Each selected shard additionally runs the actual frozen P6 `run_arm` path and is compared bit-for-bit with the replica.
- [IMPL] **Any mismatch aborts the run.** The shard ID, its seed and the verification result are recorded in the manifest.
- [SPEC] The verification strategy cannot change any trajectory or outcome. Replica trajectories are computed identically in every shard; the full-verification shard only adds a comparison.
- [IMPL] **Pre-selected full-verification shards (D-039).** Drawn before any dev outcome; each shard's seed is recorded in the manifest at launch.
  - n=12: `w4-4-4_c0073`, index 73 of 543.
  - n=16: `w4-4-4-4_c0094`, index 94 of 543.
  - These replace the single shard `w4-4-4_c0271` of D-038. No dev shard had been run.
- [IMPL] **Workers: 4 for the launch (D-039).** This is an execution parameter only: n=16 workers peak at about 1.6 GB, and shards are independent and deterministic. It never affects results.

**Dev scope (D-038).**
- [SPEC] Arms: F-ext, F-bridge (frozen replicas), BL3-ext and BL3-bridge.
- [SPEC] Not run on dev: T, BL-1, BL-2, G-ext, REF, B2 and B2m. These are exploratory, diagnostic or secondary, and none of them is part of the locked dev design.
- [IMPL] Shards hold 12 phase clusters, all 3 replicates of a cluster in the same shard, giving 543 shards per cell. The shard seed uses the pilot formula with experiment_id `blao_dev` and chunk_index = shard index.
