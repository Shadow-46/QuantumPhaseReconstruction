# Overlap in windowed QPE: model, carry, decoder and the cost–benefit trade-off (Stage 0 theory)

**Status.** Theory note responding to Alok Shukla's six requests at the 19 Oct 2026 meeting. The numbers below come from model calculations (`research/analysis/scripts/overlap_theory_check.py` → `research/analysis/tables/overlap_theory_checks_STAGE0.json`). They use no experiment data and touch no frozen run.

**Requests and where they are addressed:**

| # | Request | Section |
|---|---|---|
| 1 | Mathematical model for overlap | §1 |
| 2 | Carry handled under overlap | §2, §3 |
| 3 | Better decoder with a mathematical model | §2, §5 |
| 4 | Gain versus extra shots, proved | §4 |
| 5 | Different window sizes | m = 2–6 throughout |
| 6 | Analytic and simulated noise | §6 (simulated Aer noise is Stage 2) |

---

## 1. A general model of overlapping windows

**Target.** φ ∈ [0, 1) is the eigenphase, and the target is the numerator N* = ⌊2^n φ + ½⌋ mod 2^n.

**One window.** A window W = (k, m) applies controlled-U^(2^(k+p)) for p = 0…m−1. It returns y ∈ {0,…,M−1}, M = 2^m, with probability

  p_W(y | φ) = K_M( frac(2^k φ) − y/M ),  K_M(θ) = sin²(Mπθ) / (M² sin²(πθ)).

**A design.** A design is a list of windows W_i = (k_i, m_i), each run for S_i shots.

**Overlap.** The overlap between consecutive windows is t_i = k_i + m_i − k_{i+1}, the number of bit positions both windows measure.

| Design | Overlap |
|---|---|
| AWQPE (disjoint chunks) | t = 0 |
| Shifted blocks of arXiv:2509.05010 | t ≥ 1 (the examples use t = 2) |
| Our extension window O-ext_j | a second window (k_j, m+1) at chunk j's offset, one qubit wider; it shares m bits with chunk j and 1 bit with chunk j+1 |

**Cost.** One shot of W costs q(W) = 2^k (2^m − 1) applications of controlled-U, so a design costs U = Σ_i S_i q(W_i). Hardware needs max m_i control qubits, and circuit depth is set by the largest power, 2^(k+m−1).

**Joint likelihood (no double counting).** Every shot of every window is an independent draw from p_{W_i}(· | φ) with the same φ, so

  L(φ) = Π_i Π_y p_{W_i}(y | φ)^{n_i(y)}.

Shared bit positions are not counted twice: they are not separate data. Each window contributes one likelihood factor of the same latent φ, and overlap enters only through how those factors depend jointly on φ.

## 2. Carry under likelihood decoding

**Lemma 1 (carry is exact under the likelihood).** Let ψ = φ + 2^−(n+1) mod 1. Then:
1. N* = ⌊2^n ψ⌋, so the rounding cell of φ is the floor cell of ψ.
2. A window at offset k sees frac(2^k φ) = frac(2^k ψ) − 2^(k−n−1). That is a fixed, known shift of a quantity built only from the bits of ψ.
3. So every carry produced by rounding (for example 0111|1 → 1000|0) is already inside the map ψ ↦ (frac(2^k ψ))_k.
4. A decoder that maximises the integrated likelihood over cells of ψ therefore needs no separate carry logic. It cannot make a carry error that is not also a likelihood error.

The trellis decoder uses exactly this structure (`docs/TRELLIS_FEASIBILITY_REPORT.md` §2). Its chain identities are verified to 4.6e-13 at n = 12, 16 and 32 (D-056).

**Proposition 1 (infinite-shot identifiability).** In the infinite-shot limit, the full outcome distribution of a single window determines frac(2^k φ) exactly, because K_M is injective on [0, 1) up to its symmetry. So a likelihood decoder is exact in the limit for every geometry, including t = 0.

> **Consequence.** In the infinite-shot limit a likelihood decoder never needs overlap. Overlap is needed by decoders that use only the top outcome (§3). At finite shots, its value is a trade-off (§4).

## 3. Carry under hard (top-outcome) stitching

**Readings.** In the infinite-shot limit a window's top outcome is its exact rounding u_i = round(2^(k_i+m) φ) mod 2^m. Let s_i = n − k_i − m be the number of bits of N* below window i.

**Carry identity.** If the bits of N* below window i are known, then

  u_i ≡ ⌊N*/2^(s_i)⌋ + c_i (mod 2^m),  c_i = 1[N* mod 2^(s_i) > 2^(s_i−1)],

except on the **tie set** N* mod 2^(s_i) = 2^(s_i−1), where the lower part is exactly 10…0. On a tie the carry is not determined by N* at all; it depends on bits beyond precision n.

**Algorithm (carry-aware stitching).** Work from the least significant window upward. For each window i:
1. Compute c_i from the bits already reconstructed.
2. If the lower part is a tie and t_i ≥ 1, choose the c ∈ {0, 1} for which u_i − c agrees with the t_i shared bits that are already known.
3. If the lower part is a tie and t_i = 0, nothing can be checked, so assume round-half-up.
4. Set the new bits from u_i − c_i.

At finite shots the same check is applied to each window's top-k candidates, keeping only consistent combinations. This is a carry-correct generalisation of the consistency stitching in arXiv:2509.05010 and of our `awqpe_bl` certificate.

**Theorem 1 (overlap is necessary and sufficient for carry-correct hard stitching).** In the infinite-shot limit:
- **(a)** If every t_i ≥ 1, the algorithm reconstructs N* exactly for every φ, up to measure-zero exact (n+1)-bit ties.
- **(b)** If t_i = 0, it fails on exactly half of the tie set at each boundary.
- **(c)** For uniform φ, the failure probability is therefore Σ_i 2^−(s_i+1).
- **(d)** This is the same tie mechanism as the faithful-AWQPE floor at ε = 0.9 (Paper C, Proposition 2). There, the ambiguity flag resolves the tie only when ε < ε*.

*Proof sketch.*
- Away from ties, the carry identity determines c_i, and u_i − c_i gives the next bits.
- On a tie, the two candidate carries give u_i − 0 and u_i − 1. These differ in their lowest bit, so their low t_i bits differ whenever t_i ≥ 1. Exactly one of them matches the shared bits, which were reconstructed correctly by induction.
- With t_i = 0 there are no shared bits. The true carry on a tie is 1 on exactly half of that interval (where the remaining real-valued part is ≥ ½), so any fixed convention is wrong half the time. ∎

**Numerical check.** 200,000 uniform phases per geometry, m = 2…6, t = 0…m−1, n = 7–21.

| Overlap | Failures | Detail |
|---|---|---|
| t ≥ 1 | **0** for every (m, t) | 0 inconsistent windows |
| t = 0 | every failure lies in the tie set | m = 4, n = 16: 0.0329, against the predicted 2^−13 + 2^−9 + 2^−5 = 0.0333 |

## 4. The trade-off: when is overlap worth more than extra shots?

### 4.1 The decision overlap can help with

Take a chunk boundary with K bits above it, and let r = frac(2^K φ) be the fraction below it. The error overlap targets is a wrong digit just above the boundary: confusing φ with φ′ = φ ± 2^−K.

**Aliasing.** A window at offset k ≥ K sees frac(2^k φ′) = frac(2^k φ), so its shots carry exactly zero information about this error. Only windows with k < K can help:
- the chunk above the boundary, (K−m, m);
- the extension window, (K−m, m+1);
- shifted windows straddling the boundary, (K−m+t, m) for t = 1…m−1.

### 4.2 Exponents

For a window W, let C_W(r) be the Chernoff information between p_W(·|φ) and p_W(·|φ′):

  C_W = −min_{s∈[0,1]} log Σ_y p_W(y|φ)^s p_W(y|φ′)^(1−s),

and let B_W be the Bhattacharyya value (s = ½).

**Theorem 2 (the exponent per U-query decides the trade-off).** Consider the binary decision φ vs φ′, with S_W independent shots on each window W.

- **Upper bound, any design.** P_err ≤ ½ exp(−Σ_W S_W B_W). This is the Bhattacharyya bound for the likelihood-ratio (Bayes) test.
- **Lower bound, any decoder, even one told the answer is φ or φ′.** P_err ≥ exp(−Σ_W S_W C_W (1 + o(1))). Since C_W ≥ B_W, the two bounds agree to first order; here s* ≈ ½.
- **Best use of extra budget.** Maximising the exponent Σ S_W C_W with an extra budget ΔU is a linear programme. It puts the whole budget on the window with the largest **exponent per U-query**:

  ρ_W(r) = C_W(r) / q(W).

So, for this decision, adding an overlap window beats adding extra chunk shots if and only if ρ_overlap(r) > ρ_chunk(r). ∎

The full cell decision is a union over competitors (every boundary plus the final digit). The design problem then becomes max–min over competitors, with these same per-U-query values as its coefficients.

### 4.3 What the exponents say

Exact values from K_M, with m = 2…6 and K = 12:

| \|r − ½\| | O-ext ρ / chunk ρ | shifted t=1 ρ / chunk ρ | shifted t=2 ρ / chunk ρ |
|---|---|---|---|
| 0 (exact half-way) | ≥ 40 (numerically infinite for small m) | ≥ 40 | ≥ 40 |
| 0.05 | **≈ 4.6** | **≈ 4.7** | 1.8–2.0 |
| 0.20 | 0.70–0.73 | 0.69–0.74 | 0.84–0.99 |
| 0.30 | 0.35–0.41 | 0.27–0.41 | — |
| 0.45 | 0.40–0.46 | 0.40–0.47 | — |

At exact half-way the overlap window's grid contains the half-way point, so its two hypotheses are nearly disjoint and the exponent becomes very large.

**Findings:**
- **Crossover.** Overlap is more efficient per U-query exactly when |r − ½| < e*. Here e* = 0.165–0.171 for O-ext and 0.153–0.171 for shifted t = 1, almost independent of m. For a uniform phase, about **34%** of boundaries fall in the region that favours overlap.
- **Larger overlaps.** t ≥ 2 costs 2^t times more per shot and is less efficient than t = 1, except at exact half-way.
- **Monte Carlo check of the exponents.**
  - Chunk window: the optimal test's error decays with slopes 0.24, 0.43 and 0.29 (S = 8–32), against predicted C = 0.22, 0.46 and 0.26. The gap is the finite-S prefactor.
  - O-ext window: the error was already zero by S = 8 in 200,000 trials, consistent with its far larger exponent.

### 4.4 Predictions

These are to be tested in Stages 2 and 3; none is established yet.

1. **Overlap pays where the boundary remainder is near half-way.**
   - Boundary-hard phases (S2) should gain most.
   - Phases whose only near-tie is in the final digit (S1) should gain nothing.
   - Uniform phases (S4) should gain partially.
   - The exploratory n = 32 pattern (S1 −0.04, S2 +3.24, S4 +1.77 pp; D-058) is consistent with this. It was seen post hoc, so it does not yet confirm it.
2. **The optimal design is adaptive.** Overlap goes where the posterior of r concentrates near ½, and extra shots go elsewhere. This gives Alok's original adaptive-overlap idea a precise criterion.
3. **His design and ours are nearly equivalent.** Shifted t = 1 windows (his) and O-ext windows (ours) have almost the same efficiency. The choice is about hardware: O-ext needs m+1 control qubits, while shifted windows need m but use twice the power.
4. **The decoder must use the overlap window's likelihood.** Hard stitching throws this information away; Theorem 1 covers only the infinite-shot limit. That is why decoding dominated in the earlier experiments.

## 5. A decoder for any window sizes and overlaps

The trellis decoder generalises from 4-bit chunks to any set of window offsets:

1. **Chain.** Order the distinct offsets k^(1) > k^(2) > …. The chain steps between consecutive offsets, with step width b = k^(j) − k^(j+1).
2. **State.** The state is the partial phase, quantised to D bits.
3. **Transition.** The transition is exact: s′ = d·2^(D−b) + ⌊s/2^b⌋, where d ranges over the b new bits.
4. **Emissions.** Every window at offset k contributes its emission at that offset's level. Overlapping windows of any width simply add factors at their level.
5. **Decision.** Summing the residual before maximising the digits gives exact cell-MAP on the truncated model.

The cost is O(Σ_steps 2^D · 2^b · M̄) per trial. Implementation and validation are Stage 1: brute-force equality for every (m, t), and reproducing the 4-bit prototype's frozen n = 32 numbers.

## 6. Noise (analytic channels)

The analytic channels of `research/awqpe/model/noise.py` enter the per-shot distributions. Exponents recomputed at m = 4, K = 12, |r − ½| = 0.05:

| Noise | O-ext ρ / chunk ρ | Reading |
|---|---|---|
| none | 4.6 | — |
| depolarising, γ = 1e-5 per query | 3.5 | Advantage reduced but clear. The wider window costs more queries, so it is noisier. |
| readout 3% | 4.6 | Advantage kept. |
| fixed control-phase jitter σ = 0.02 | **≈ 1.0** | **Advantage gone.** Jitter blurs the wider window's finer grid by more than it gains in resolution. |

Simulated noise (Aer gate-level) belongs to Stage 2, where it validates these analytic laws for overlap windows at n ≤ 12.

## 7. Limits of this note

- **Scope of Theorem 2.** It concerns single competitor pairs and large S. The union over competitors and the finite-S prefactors are handled numerically, not in closed form.
- **No closed forms yet.** C_W(r) is not yet derived analytically; the values above are exact numerical evaluations of the definition. The next analytic step is a small-separation expansion, C ≈ ⅛ (Δθ)² · Fisher.
- **Comparator.** The experiments' extra-shots comparator was round-robin. The theorem compares against the best shots, i.e. the most efficient chunk window. Stage 2 uses an informed allocation.
- **Evidence status.** Nothing here is confirmatory. Stage 2 (development) and Stage 3 (one frozen test) follow the approved plan.
