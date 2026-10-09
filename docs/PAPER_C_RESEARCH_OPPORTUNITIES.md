# Paper C: research opportunities and skeptical audit

Status: research reconnaissance (2026-10-08). Nothing here has been implemented or run. All frozen results (P5–P10, Track A, C-B, E1) are taken as is.

**Governance note.** D-046 forbids new experiments unless a concrete validity problem is found in a primary claim. Every item below that needs new data would therefore need a new decision record that explicitly supersedes D-046 for that item. None of the findings below is a validity defect in a frozen primary claim. Several of them are interpretation and positioning risks that a reviewer will raise.

## 1. Executive assessment

**Paper C is a sound, honest, well-controlled paper.** Its strengths are rare in this literature:
- pre-declared held-out tests;
- common-random-number (CRN) pairing;
- conservative equal-U brackets;
- explicit evidence classes;
- every number generated from frozen outputs.

As a rigorous empirical study of adaptivity in windowed QPE it is close to complete.

**Its scientific impact is limited by five issues.** None of them invalidates a result. Together they decide whether a strong referee calls the contribution "incremental" or "important".

1. **The practical E1 result depends on the decoder, and the paper does not yet show what a decoder-independent analysis would say.**
   - In the E1 run, the likelihood decoder D2 gives nearly the same exact success on F-ext overlap (0.782) as on the shots-only comparator (0.780) (descriptive).
   - The +14.22 pt E1 gain is therefore, mostly or entirely, faithful AWQPE wasting information that `awqpe_bl` recovers when given overlap. It is not evidence that overlap carries more information than shots at equal cost.
   - The paper says "the gain is an interaction" (§6.5), which is correct. But it has no decoder-independent measure, such as Bayes-optimal success, to settle the question.
2. **The "use a cheap stitching decoder" rationale is undercut by the controller.**
   - The F-ext overlap placement used in C-B and E1 is chosen by global expected information gain (EIG) computed from the D2 grid posterior, which grows as 2^(n+4).
   - Anyone running that controller already holds the full posterior, and can decode with it at no extra cost.
   - A referee will ask: why not just use D2 (0.780 on shots-only) or the Bayes-optimal cell-MAP decoder?
   - The paper says classical cost is "not accounted" (Limitations). That is honest, but it leaves the practical motivation for `awqpe_bl` unsupported inside the E1 pipeline.
3. **No scalability evidence beyond n = 16.**
   - Windowed QPE exists for scale, but every adaptive controller here needs a 2^n grid posterior, and the boundary-local results cover only n ∈ {12, 16}.
4. **Strata enrich hard phases.**
   - Headline effects are equal-weight averages over strata chosen to over-represent boundary-hard and near-tie phases.
   - For E1 at ε = 0.9 the descriptive per-stratum gains are:
     - S1 (near-tie): 0.605 vs 0.560, +4.5;
     - S2 (boundary): 0.898 vs 0.593, +30.5;
     - S4 (uniform): 0.915 vs 0.840, +7.5.
   - For uniformly random phases (S4), the practical effect is about half the headline.
   - The headline is valid for its pre-declared estimand, but a reviewer will ask for the uniform-prior number.
5. **Positioning against close prior work is thin.** The classical literature already contains several of the paper's qualitative findings:
   - Fisher information misleads allocation because it ignores ambiguity, and coarse measurements need more repetitions (Berry et al. 2009; Higgins et al. 2009);
   - coarse-to-fine redundancy across scales resolves carries (Kitaev 1995; Kimmel et al. 2015, robust phase estimation (RPE); Svore et al. 2014);
   - "information about the target quantity" is goal-oriented Bayesian design (Attia et al. 2018; Zhong et al. 2024).
   - Paper C's novelty is applying and testing these ideas inside windowed AWQPE with a stitching decoder, under held-out protocol. It needs to say so explicitly, and to cite Papers A/B and the published AWQPE version.

**Bottom line.**
- The cheapest high-value improvements are theory and positioning: propositions and citations, with no new data.
- One analysis-only addition, deterministic replay of frozen trajectories to compute a Bayes-optimal decoder ceiling, would remove the biggest interpretive ambiguity.
- One small new experiment, posterior-free static overlap with `awqpe_bl` at n up to 32, could change the paper's practical impact: a fully cheap, scalable pipeline. It should be piloted before anything is decided.

## 2. Literature and reviewer landscape

| Area | Key prior work | What it means for Paper C |
|---|---|---|
| AWQPE itself | Shukla & Vedula, arXiv:2507.22460 v1–v3; published as *Adv. Quantum Technol.* 9(3) e00683 (2026), doi:10.1002/qute.202500683. The text describes "independent blocks" with no overlap, fixed equal shots per window, no noise model and no Bayesian comparison. Theorem 3.7 is stated "with high probability" for "sufficiently large n", and its induction proof omits details. | The published version exists (2026). The "published noise models unverified" caveat should be checked against the AQT version. If identical to v3 (likely, since v3 is dated Nov 2025), remove the caveat. Our ε = 0.9 floor is a concrete finite-block limitation of Thm 3.7 as stated. Frame it diplomatically (A. Shukla may become a co-author). |
| Coarse-to-fine and redundancy | Kitaev 1995 (consistency across scales); Kitaev, Shen & Vyalyi 2002; Svore, Hastings & Freedman 2014; RPE (Kimmel, Low & Yoder 2015, PRA 92, 062315; experiment Rudinger et al. 2017, arXiv:1702.01763; 2025 entangling-gate RPE, arXiv:2502.06698) | Overlap blocks are a form of cross-scale redundancy. Reviewers will ask how O-ext/O-bridge relate to Kitaev/RPE redundancy. Novelty is adaptive insertion plus a stitching decoder that uses it, not redundancy itself. |
| Ambiguity-aware allocation | Berry et al. 2009 "How to perform the most accurate possible phase measurements" (arXiv:0907.0014; high-Fisher measurements are ambiguous; optimal designs give more repetitions to coarse powers); Higgins et al. 2007 (Nature) and 2009 (NJP, non-adaptive unambiguous estimation) | P5's Fisher-harm result and "information about the answer cell" are consistent with known theory. Cite as confirmation, not discovery. P5's novelty is data-driven, decoder-specific, held-out evidence inside windowed AWQPE. |
| Fisher vs Bayesian, few data | Ferrie, Granade & Cory 2013 (QIP 12, 611; ideal Fisher information is parameter-independent for periodic likelihoods); Rubio & Dunningham 2020 (PRA 101, 032114, limited data) | Our Eq. (5) result (phase-independent ideal CFI) is a known structural fact for periodic likelihoods. Cite rather than present as new. |
| Bayesian adaptive phase estimation | Wiebe & Granade 2016; Granade et al. 2012; Paesani et al. 2017; Smith, Barnes & Arvidsson-Shukur 2023 (arXiv:2303.01517); time-adaptive PE (arXiv:2405.08930; PRR 7, 023070, 2025); window-expansion BED (arXiv:2508.07120, 2025); benchmarking Bayesian estimation (Cimini et al., arXiv:2401.14900) | Our allocation and stopping rules are standard Bayesian-design tools applied to windowed QPE. Cite the 2025 work to show currency. |
| Goal-oriented design | Attia, Alexanderian & Saibaba 2018 (arXiv:1802.06517); Zhong et al. 2024 (arXiv:2403.18072) | eig_cell is goal-oriented EIG with the n-bit answer cell as the quantity of interest. Naming it so strengthens the theory framing at no cost. |
| Cost models | Lin & Tong 2022 (PRX Quantum 3, 010318); Ding & Lin 2023 (QCELS, PRX Quantum 4, 020331); arXiv:2405.03754; arXiv:2409.07749 | The standard currencies are total evolution time (= our U-queries) and maximal evolution time (max depth). Paper C reports the first only, and does not report qubit count per block (see R7). |
| Optimal confidence intervals | Kristjuhan & Berry 2026 (Quantum 10, 2193; DPSS states with 3 control qubits) | Recent, relevant to credible intervals and few control qubits. Cite in the stopping discussion. |
| Optional stopping and calibration | de Heide & Grünwald 2021 (arXiv:1708.08278); Hendriksen, de Heide & Grünwald 2021 (arXiv:1807.09077) | Supports a proposition explaining P8 coverage (calibration under the prior) and P9 under-coverage (prior or model mismatch). |
| Companion work | Paper A "Confidence-Guided Adaptive Reconstruction for Windowed QPE" (the C_w statistic); Paper B "Where Windowed Shor's Algorithm Actually Fails…" | Paper C uses Paper A's C_w as a P5 comparator ("legacy C_w") without citing it. It needs a "relation to companion articles" statement to pre-empt dual-publication or salami concerns. |

## 3. Candidate improvements

Each entry gives: what is added, the question it answers, why a reviewer cares, novelty, data need, cost, risk, role, and the recommendation.

### Theory and analysis (no new data)

**T1. Bayes-optimal decoder proposition and "decoder ceiling".**
- **What:** for a given model and prior, the decoder maximising exact-numerator success is MAP over the answer cell (cell-MAP). For tolerance success it is MAP over the τ-window mass. Every decoder's success is at most E[max_c π(c | data)].
- **Question:** what decoder-independent information does a resource carry?
- **Why it matters:**
  - it turns the D2 "point-MAP vs numerator-MAP" caveat into a theorem;
  - it bounds `awqpe_bl`;
  - it gives the right yardstick for overlap vs shots.
- **Novelty:** standard decision theory, new in this context.
- **Data and cost:**
  - the proposition is text only, 1–2 h;
  - the numerical ceiling needs counts, which is item D1 below.
- **Risk:** none for the text.
- **Role:** Methods/Discussion.
- **Recommendation: A.**

**T2. Exact infinite-shot failure measure of faithful AWQPE.**
- **What:** derive a closed form for the infinite-shot failure fraction as a function of ε and the partition. Use the ε*(k,m) boundary condition and the width of the r-interval around ½ in which the upper block stays unflagged.
- **Validation:** the formula must reproduce F2 and `verify_epsilon_sweep.csv` exactly. That is analysis of a committed table, not new data.
- **Why it matters:** it turns an empirical floor into a proposition, and it justifies ε_safe analytically.
- **Novelty:** new; this is a limitation of AWQPE Thm 3.7 that AWQPE does not analyse.
- **Cost:** about 1 day including the check.
- **Risk:** low. If the formula misses the table, the mechanism description needs refinement, but the result stands because it was verified exhaustively.
- **Role:** Section 2 proposition.
- **Recommendation: A** if time allows before 22 Oct; otherwise B.

**T3. Calibration proposition for credible stopping.**
- **What:** under the correct likelihood and phases drawn from the prior, a rule that stops when posterior credible mass ≥ 1−α has prior-averaged coverage ≥ 1−α, whatever the stopping time.
- **Explains:**
  - P8: coverage is held in all cells;
  - P9: a misspecified likelihood loses the guarantee.
- **Caveats to state:**
  - test phases come from enriched strata, not the uniform prior, so per-stratum coverage is not guaranteed;
  - grid discretisation.
- **Cite:** de Heide & Grünwald; Hendriksen et al.
- **Cost:** text, about 2 h.
- **Recommendation: A.**

**T4. Positioning of Fisher and allocation results.**
- **What:** cite the phase-independence of ideal CFI (Ferrie, Granade & Cory 2013) and the ambiguity-aware repetition schedules (Berry et al. 2009; Higgins et al. 2009). Reframe P5 as held-out confirmation, in windowed AWQPE, of a principle known in single-probe metrology.
- **Name** eig_cell as goal-oriented EIG (Attia et al.; Zhong et al.).
- **Cost:** text, 2–3 h.
- **Risk:** it reduces apparent novelty but pre-empts the reviewer.
- **Recommendation: A.**

**T5. Positioning of overlap.**
- **What:** relate O-ext/O-bridge to cross-scale redundancy (Kitaev; Svore et al.; RPE).
- **State the novelty precisely:**
  - adaptive placement at equal total evolution time;
  - plus a stitching rule (`awqpe_bl`) with a local certificate (Lemmas 1–2, V0–V7).
- **Recommendation: A.**

**T6. Information-per-U analysis of overlap vs chunk shots.**
- **What:** compute I(C_n; Y_block)/q(block) for overlap vs chunk blocks on canonical posteriors (boundary-straddling, near-tie, uniform), analytically from the kernel. This explains when overlap pays.
- **Novelty:** moderate.
- **Data:** none.
- **Cost:** 1–2 days.
- **Role:** supplementary figure.
- **Recommendation: C** (nice to have, not needed).

### Analysis-only additions on frozen data

**D1. Deterministic replay plus Bayes-optimal (cell-MAP) decoding of the frozen C-B and E1 trajectories.**
- **Data situation:** the shards store outcome flags, U and seeds, but not per-block counts. Runs are deterministic, though: CRN streams come from `shard_seed`, and replica code exists. Counts can therefore be regenerated bit-identically and checked against the stored `bl_exact`, `ext_exact`, `shots_exact` and `d2_exact` columns as checksums.
- **Compute on identical data:**
  - cell-MAP success on F-ext;
  - cell-MAP success on the shots-only U ≥ U(F) path;
  - the Bayes ceiling for each.
- **Question answered:** is overlap more informative than shots at equal or greater cost, independent of the decoder? And how close is `awqpe_bl` to optimal?
- **Why it matters:** this resolves Issue 1. It is the single most important interpretive gap.
- **Novelty:** high value for the argument.
- **Cost:** about 1 h compute (the E1 run took 3,057 s on 4 workers), plus 1 day of code and verification.
- **Risk:**
  - The ceiling may show overlap ≈ shots in information (D2 already suggests 0.782 vs 0.780). The paper would then be reframed honestly: the E1 gain is decoder rescue enabled by overlap, not more information.
  - It may also show cell-MAP beating `awqpe_bl`, which weakens any "awqpe_bl matches likelihood decoding" impression. The paper already avoids that claim.
- **Effect on frozen results:** none. This is an exploratory/descriptive analysis and cannot alter C-B or E1.
- **Governance:** needs a decision record. Replay is not a new experiment, but it re-executes the simulator.
- **Recommendation: B** (pilot: replay one shard and confirm checksums; then decide). This is the top analysis opportunity.

**D2. Uniform-prior (S4) sensitivity of the headline effects.**
- **What:** report the S4-only estimates descriptively, as a uniform-phase view, from the committed per-stratum summaries:
  - E1 and C-B `by_stratum`;
  - the P5 regimes table;
  - the P6–P9 stratum breakdowns where present.
- **Why it matters:** it pre-empts the "enriched strata" objection (Issue 4).
- **Data:** existing committed tables. A CI for S4 alone may need recomputation from shards (summary scripts exist).
- **Cost:** 0.5–1 day.
- **Risk:** it shows smaller effects (E1 S4 about +7.5 pts at ε = 0.9). That is honest and still positive.
- **Role:** a supplementary table plus one sentence in Results/Limitations.
- **Recommendation: A** (descriptive, clearly labelled post hoc).

**D3. RMSE and error scaling vs total U from frozen P5/P8 outputs.**
- **What:** plot the stored secondary metrics against total evolution time.
- **Question:** does adaptivity change the scaling constant or only the success rate?
- **Why it matters:** metrology reviewers think in RMSE-vs-time.
- **Data:** P5 secondary columns exist (`error`, `u_queries`).
- **Cost:** 0.5 day.
- **Value:** moderate.
- **Recommendation: C.**

### New experiments (each would need a new decision record superseding D-046)

**E-S. Posterior-free ("static") overlap plus `awqpe_bl` at scale.**
- **Arms:**
  - one O-ext batch at every eligible 4-bit boundary, placed with no posterior and no EIG, decoded by `awqpe_bl`;
  - against shots-only faithful AWQPE at U ≥ U(arm) (upper bracket).
- **Cells:** n ∈ {12, 16, 24, 32} ([4,…,4]), ε ∈ {0.9, ε_safe}, exact metric, CRN, held-out.
- **Questions answered:**
  - Does the practical benefit survive when the whole pipeline is classically O(n), with no 2^n posterior anywhere?
  - Does it grow with n?
- **Why it matters:** it answers Issues 2 and 3 together. It turns "a decoder that needs a grid-posterior controller" into a cheap, scalable method. That is the version of the contribution AWQPE practitioners would adopt.
- **Novelty:** high. The current paper has no posterior-free adaptive-overlap result and no evidence beyond n = 16.
- **Feasibility:** the analytical kernel simulator samples n = 32 trivially; faithful AWQPE and `awqpe_bl` are O(n); truth is used only to score. Equal-U matching uses the frozen `baseline_path` logic with a non-posterior allocation (uniform shots-only, to keep the comparator posterior-free too).
- **Cost:**
  - code about 1–2 days (reuse `run_blao_e1` components, without the posterior);
  - compute minutes to an hour;
  - governance (dev pilot, then freeze, then a single test run) about 2 days.
- **Statistics:** pilot SDs from the E1 pilot suggest about 6,000 clusters per cell for a 0.5 pt half-width. Reuse the E1 sizing logic.
- **Risks:**
  - Static overlap spends U on boundaries that do not need it, so at equal U it may lose to shots.
  - A negative result would be informative: practical value requires targeted placement.
  - It must not be presented as rescuing anything if it fails.
- **Role:** a new primary practical result, or a stated negative result.
- **Recommendation: B.** A quick dev pilot (n = 12 and 32, a few hundred clusters) decides. This is the top opportunity for impact.

**E-R. Single-ancilla baselines at equal total evolution time (Kitaev iterative, RPE, Bayesian adaptive single-qubit).**
- **Questions answered:**
  - Is windowed QPE competitive per unit of quantum work?
  - Why windowed at all?
- **Why it matters:** a quantum-algorithms referee may ask.
- **Risk:** high. Windowed AWQPE may be dominated on U-efficiency. This changes the paper's question from "where adaptivity pays inside windowed QPE" to "windowed vs other QPE", which is out of scope and belongs in a separate paper.
- **Recommendation: C.** Address in Discussion: windowing trades qubits for classical stitching, and comparing to single-ancilla schemes is future work.

**E-W. Other budgets, widths and noise for `awqpe_bl` (the declined E2: S0 ∈ {2, 8}, width-3 certificate, noise).**
- **Recommendation: D** for now. It extends scope without changing the argument, and the width-3 case needs new theory.

**E-H. Qiskit, Aer or hardware runs of `awqpe_bl`.**
- **Recommendation: D.** P10a already validates the kernel model. Hardware adds risk and cost but no decisive evidence for a decoder-level claim.

**E-A. Confirmatory Track A (placement).**
- **Recommendation: D.** The development stop is principled; D3 shows near-identical placement.

### Presentation, accounting and narrative (text only; requires the user to unfreeze the manuscript)

**R7. Resource accounting completeness.** State three facts:
- (a) O-ext needs m+1 control qubits, a 5-qubit window for 4-bit chunks, so overlap arms are not equal-hardware with shots-only arms. O-bridge needs m.
- (b) The maximal power or depth is unchanged by overlap: O-ext_j's largest power is 2^(k_{j+1}) ≤ the last chunk's largest power.
- (c) U-queries = "total evolution time" in the Lin–Tong terminology.
- **Why:** (a) is a genuine fairness point a referee will raise against E1 and C-B.
- **Recommendation: A** (text; and add qubit count to Table T1/T4 captions in a later presentation-only change).

**R8. Classical-cost statement.** Give the asymptotic classical cost of each component:
- grid posterior, EIG and D2: O(2^(n+r)·B) per decision or decode, with support truncation;
- faithful AWQPE and `awqpe_bl`: O(n).
- Say plainly that the E1 pipeline's placement needs the grid posterior. That is the motivation for E-S.
- **Recommendation: A.**

**R9. Relation to companion articles.**
- Cite Paper A (C_w) and Paper B.
- State that no result is shared and what each paper contributes. Follow Paper B's model section.
- **Recommendation: A.**

**R10. Published-version check.** Read the AQT (2026) version and update the "arXiv v3 / published version unverified" caveats. **Recommendation: A** (cost 1 h, if access is available).

**R11. Terminology.**
- "BLAO" means Boundary-Local *Adaptive Overlap*, but the adaptive-placement part was a null. In the paper, name the decoder for what it is (a boundary-certified substitution decoder) and keep BLAO only as a project label in the provenance tables.
- "U-queries" → "total evolution time (controlled-U applications)".
- **Recommendation: A** (light touch).

**R12. Global multiplicity statement.** Families are per phase, and the paper has seven confirmatory families. Add one sentence acknowledging that there is no cross-family correction and why that is acceptable: separate pre-declared questions. **Recommendation: C.**

## 4. Things that look attractive but add little (D)

- **More noise models:** P9 and P10 already make the qualitative calibration point.
- **Larger Aer validation:** the 200k-shot check is unavailable, and P10a already passes.
- **Hardware runs.**
- **Re-running E1 with D2 as comparator:** D2 data already exist descriptively, and making it a primary test after seeing the data is not allowed.
- **Confirmatory Track A.**
- **A new figure for every descriptive breakdown.**
- **Resurrecting the conditional 91–100% rescue rates:** withdrawn; must not return.

## 5. Top opportunities that could change impact

1. **E-S: posterior-free static overlap plus `awqpe_bl` at n up to 32 (B, pilot first).** If positive, the practical result becomes cheap and scalable, answering the two strongest objections (classical cost, scalability) together. If negative, it is a clean, publishable boundary on where overlap pays.
2. **D1: deterministic replay plus Bayes-optimal decoder ceiling on the frozen C-B and E1 data (B, pilot = checksum replay of one shard).** This settles whether overlap carries more information than shots at equal cost, decoder-independently, and states E1's meaning exactly.
3. **Theory and positioning package T1–T5 plus R7–R10 (A, text only, about 2–3 days in total).** It converts empirical observations into propositions (Bayes-optimal decoder, failure measure, stopping calibration), and aligns the paper with the classical metrology and design literature. It also fixes a real fairness disclosure (R7a: O-ext uses one extra qubit). This raises the paper's standing with theory-minded referees at minimal risk.
4. **D2: uniform-prior sensitivity (A).** It pre-empts the "enriched strata" objection with existing data.

## 6. Recommendation summary

| ID | Item | Class | New data? | Cost |
|---|---|---|---|---|
| T1 | Bayes-optimal decoder proposition | A | no | hours |
| T2 | Exact ε-floor failure measure | A (B if time-short) | no (checks a committed table) | ~1 day |
| T3 | Stopping calibration proposition | A | no | hours |
| T4 | Fisher and allocation positioning (Berry, Higgins, Ferrie, GO-OED) | A | no | hours |
| T5 | Overlap positioning (Kitaev, Svore, RPE) | A | no | hours |
| R7 | Qubit/depth/total-time accounting (O-ext uses m+1 qubits) | A | no | hours |
| R8 | Classical-cost statement | A | no | hours |
| R9 | Relation to Papers A/B | A | no | hours |
| R10 | Check published AQT version | A | no | 1 h |
| R11 | Terminology (BLAO, U-queries) | A | no | hours |
| D2 | Uniform-prior (S4) sensitivity | A | committed tables; S4 CIs may need re-summarising | 0.5–1 day |
| D1 | Replay plus cell-MAP decoder ceiling | B | replay of frozen trajectories | ~2 days |
| E-S | Static overlap plus `awqpe_bl`, n ≤ 32 | B | yes (new decision record) | ~3–5 days |
| T6 | Information-per-U analysis | C | no | 1–2 days |
| D3 | RMSE vs total time | C | frozen | 0.5 day |
| E-R | Single-ancilla baselines | C | yes | days; scope change |
| R12 | Cross-family multiplicity sentence | C | no | minutes |
| E-W | E2 budgets/widths/noise | D | yes | — |
| E-H | Qiskit/hardware for `awqpe_bl` | D | yes | — |
| E-A | Confirmatory Track A | D | yes | — |

**Timing:**
- The 17 Oct meeting and the 22 Oct submission target leave room for the A items (text only, after the user unfreezes the manuscript).
- Two quick pilots fit before the meeting: a single-shard checksum replay for D1, and a small dev pilot for E-S.
- Full E-S and D1 runs should be decided at or after the meeting. They could go into this paper (revision) or a short follow-up.

## 7. Verdict

**"There are worthwhile extensions; investigate D1 (Bayes-optimal decoder ceiling by deterministic replay), E-S (posterior-free static overlap with `awqpe_bl` at n up to 32) and the theory/positioning package T1–T5 + R7–R10 before final submission."**

The A items are low-risk text improvements that should go in regardless. D1 and E-S should start with quick pilots. If both pilots are uninformative or negative, the current paper with the A items is at its sensible scope and should be submitted.

## Sources
- [AWQPE arXiv:2507.22460 (abs, versions, AQT DOI)](https://arxiv.org/abs/2507.22460) · [v3 HTML](https://arxiv.org/html/2507.22460v3)
- [Berry et al. 2009, arXiv:0907.0014](https://arxiv.org/pdf/0907.0014)
- [Ferrie, Granade, Cory 2013, arXiv:1110.3067](https://arxiv.org/pdf/1110.3067)
- [Kimmel, Low, Yoder RPE, arXiv:1502.02677](https://arxiv.org/abs/1502.02677v3) · [Rudinger et al. 2017, arXiv:1702.01763](https://arxiv.org/pdf/1702.01763) · [RPE for entangling gates 2025, arXiv:2502.06698](https://arxiv.org/pdf/2502.06698)
- [O'Brien, Tarasinski, Terhal 2019, arXiv:1809.09697](https://arxiv.org/pdf/1809.09697)
- [Ni, Li, Ying 2023, Quantum 7, 1165](https://quantum-journal.org/papers/q-2023-11-06-1165/) · [adaptive robust multiple-phase, arXiv:2303.08099](https://arxiv.org/pdf/2303.08099)
- [Lin & Tong, arXiv:2102.11340](https://arxiv.org/pdf/2102.11340) · [EFTQC in practice, arXiv:2405.03754](https://arxiv.org/pdf/2405.03754) · [Gaussian-filter SPE, arXiv:2409.07749](https://arxiv.org/pdf/2409.07749)
- [Smith, Barnes, Arvidsson-Shukur, arXiv:2303.01517](https://arxiv.org/pdf/2303.01517) · [Time-adaptive PE, arXiv:2405.08930 / PRR 7, 023070](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.7.023070) · [WES BED 2025, arXiv:2508.07120](https://arxiv.org/abs/2508.07120) · [Benchmarking Bayesian estimation, arXiv:2401.14900](https://arxiv.org/pdf/2401.14900)
- [Rubio & Dunningham, arXiv:1906.04123](https://arxiv.org/pdf/1906.04123)
- [Attia et al. GO-OED, arXiv:1802.06517](https://arxiv.org/pdf/1802.06517) · [Zhong et al., arXiv:2403.18072](https://arxiv.org/pdf/2403.18072)
- [de Heide & Grünwald, arXiv:1708.08278](https://ar5iv.labs.arxiv.org/html/1708.08278) · [Hendriksen, de Heide, Grünwald, arXiv:1807.09077](https://arxiv.org/pdf/1807.09077)
- [Kristjuhan & Berry 2026, arXiv:2601.16474](https://arxiv.org/pdf/2601.16474)
- Local: `docs/RESULTS_LOG.md` (E1 strata, D2 descriptive rungs), `docs/DECISIONS.md` D-041/D-044/D-046, the frozen shard schemas (no per-block counts; deterministic CRN replay possible), Paper A `A_method.tex` (title), Paper B `B/frontmatter.tex`.
