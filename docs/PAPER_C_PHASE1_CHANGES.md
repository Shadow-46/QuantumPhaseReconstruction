# Paper C: proposed change list (research phase, 2026-10-10)

Every change is to Paper C only. Papers A/B, the frozen experiments and the approved generated assets (`Paper/C/generated`, `Paper/C/figures`) are untouched. New numbers come from a separate, tested extension layer, `Paper/C/generated_ext/`, written by `research/analysis/scripts/make_paper_c_assets_ext.py` from committed summaries.

## A. Verification of every mathematical claim

| Claim | Status | Evidence |
|---|---|---|
| **Prop. 1 (Bayes-optimal decoder).** Under prior p and the correct likelihood, P(d(D) = N*) = E[π(C_n = d(D) \| D)] ≤ E[max_c π(c \| D)], with equality for cell-MAP. For tolerance τ, the optimum maximises the posterior arc mass. | Proven: the tower property plus maximisation inside the expectation. | Standard decision theory. Implemented as `cell_mass` (`d1_replay.py`), with the same cell map as `d2_numerator`. |
| **Prop. 2 (infinite-shot failure measure).** F(ε) = Σ_j max(0, 2^-(k_j+1) − w_{m_j}(ε)), where w_m(ε) solves ρ_m(½ + w) = ε, ρ is the top-two ratio, and φ is uniform. F = 0 iff ε ≤ min_j ε*(k_j, m_j). | Derived from the exhaustively verified predicate (`verification/theory.py`): failure iff the lower part rounds to 10…0, the upper block is unflagged, and δ > ½ (special-chunk rule). The bands of different boundaries are disjoint, because r_{j'} = frac(2^d v) lies near 0 or 1 when \|v\| < 2^-(k_j+1). | Monte Carlo of the predicate on 4×10^6 uniform phases, 14 partitions × 11 ε values: max deviation 1.51 SE. Reproduces 1.80% ([4,4], ε = 0.9) and 12.85% ([2,2,2,2]). F(ε_safe) = 0 for all checked partitions. ρ is strictly decreasing on the band for m = 2…6 (numerical check). |
| **Prop. 3 (credible-stopping calibration).** If φ ~ p, the likelihood is correct, the stopping time is data-measurable, and every trial stops by the rule with credible mass ≥ 1−α, then P(φ ∈ C_σ) = E[π(C_σ \| D_σ)] ≥ 1−α. | Proven: tower property; the stopping rule is ignorable for the posterior because σ depends on data only. | Limitations stated: the guarantee is averaged over the prior (not per stratum); grid discretisation; capped trials; misspecified models (P9). |
| **Resource facts.** An O-ext_j block has m_j + 1 control qubits. Its largest controlled power is 2^(k_j + m_j) = 2^(k_{j+1}), which never exceeds the last chunk's largest power 2^(n−1). U per shot is 2^(k_j)(2^(m_j+1) − 1). | Follows from `blocks/geometry.extension_block` (same offset, width m + v). | — |
| **Classical cost.** The grid posterior, EIG and D2 cost Θ(G·Σ_b M_b) per update with G = 2^(n+r). Faithful AWQPE and `awqpe_bl` cost O(Σ_b M_b) per decode. At n = 32 the grid would hold ≥ 2^34 points per trial. | From the code (`GridPosterior`, `awqpe_vectorised`). | ES1 timings recorded per shard. |

## B. Citations added (each verified)

| Reference | Verified |
|---|---|
| Berry, Higgins, Bartlett, Mitchell, Pryde, Wiseman, PRA 80, 052114 (2009) | arXiv journal-ref, doi:10.1103/PhysRevA.80.052114 |
| Higgins, Berry, Bartlett, Mitchell, Wiseman, Pryde, NJP 11, 073023 (2009) | doi:10.1088/1367-2630/11/7/073023 |
| Ferrie, Granade, Cory, QIP 12, 611 (2013) | doi:10.1007/s11128-012-0407-6 |
| Attia, Alexanderian, Saibaba, Inverse Problems (2018) | doi:10.1088/1361-6420/aad210 (arXiv:1802.06517) |
| Zhong, Shen, Catanach, Huan (2024) | arXiv:2403.18072 |
| Lin, Tong, PRX Quantum 3, 010318 (2022) | arXiv journal-ref |
| Ding, Lin, PRX Quantum 4, 020331 (2023) | DOAJ/arXiv |
| Rudinger, Kimmel, Lobser, Maunz, PRL 118, 190502 (2017) | citing reference list |
| de Heide, Grünwald, Psychon. Bull. Rev. (2021) | doi:10.3758/s13423-020-01803-x |
| Hendriksen, de Heide, Grünwald, Bayesian Analysis (2021) | doi:10.1214/20-BA1234 |
| Kristjuhan, Berry, Quantum 10, 2193 (2026) | arXiv abs page |
| Akoramurthy, Surendiran, Cheng, Mohanty, Front. Quantum Sci. Technol. 5 (2026) | doi:10.3389/frqst.2026.1862834 |
| Papers A and B | Cited as companion manuscripts. Their publication status is a metadata item for the author. |

## C. Text changes (two-column build authoritative)

1. **§2.2 / Limitations: AWQPE published version.**
   - Published in *Adv. Quantum Technol.* 9(3) e00683, first online 20 Mar 2026.
   - Its full text was not accessible to us, so we implement from arXiv v3 (15 Nov 2025), the last public version.
   - We make no claim about differences.
2. **§2.3:** Prop. 2 with derivation sketch and validation. ε_safe is justified analytically.
3. **§2.4:**
   - Fisher positioning (Ferrie et al.; Berry et al.; Higgins et al.).
   - Contrast with recent Bayesian QPE that uses expected Fisher information (Akoramurthy et al. 2026).
4. **§3.1:** Prop. 1 (Bayes-optimal decoder and success ceiling). D2 is point-MAP.
5. **§3.2:** eig_cell named as goal-oriented EIG (Attia et al.; Zhong et al.).
6. **§3.3:** Overlap positioned as cross-scale redundancy (Kitaev; Svore et al.; RPE: Kimmel et al., Rudinger et al.; Higgins et al.). The novelty is stated precisely.
7. **New §3.x, resource accounting:**
   - control qubits, maximal power, total evolution time (Lin–Tong; Ding–Lin terminology);
   - classical cost;
   - explicitly: E1's placement needs the grid posterior; ES1 does not.
8. **§3.5:** Prop. 3 (calibration) with its limits. Cite de Heide & Grünwald; Hendriksen et al.; Kristjuhan & Berry.
9. **Terminology.**
   - "BLAO" is defined once as a project label for the boundary-local track, whose adaptive-placement component stopped at the development stage.
   - The surviving contribution is the boundary-local *decoder* (`awqpe_bl`).
   - Prose avoids "BLAO" where it could suggest that adaptive placement succeeded.
10. **New §3.x protocol and §6.x result for ES1** (D-048 pilot, D-049 frozen protocol, D-050 result).
    - It is presented as a second confirmatory practical result: posterior-free, O(n) classical pipeline, n = 12 and 32.
    - E1 remains the primary practical result as previously specified. Whether ES1 should become co-headline is an author decision.
11. **§6.5:** D1 exploratory decoder-ceiling results (if the replay passes). Clearly labelled post hoc and exploratory.
12. **Uniform-phase (S4) sensitivity:** one sentence each in §4, §6 and §7, plus a supplementary table. Descriptive; distinguished from the primary equal-weight stratified estimands.
13. **Backmatter: "Relation to companion manuscripts" (Papers A, B).**
    - What is distinct.
    - What is reused: Paper A's C_w statistic is imported unchanged as a P5 comparator. No data or results are shared.
14. **Abstract, Introduction, Conclusion:** add ES1 and the Bayes-optimal and stopping propositions. No change to the E1/C-B framing.
15. **Supplement:**
    - ES1 cell table, including the LOCAL arm and the lower bracket;
    - D1 table;
    - uniform-phase (S4) table;
    - resource and classical-cost table;
    - Prop. 2 derivation details.
