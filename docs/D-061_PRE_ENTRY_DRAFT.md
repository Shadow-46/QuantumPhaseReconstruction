# D-061 pre-entry: review copy (APPROVED 2026-10-22; appended to DECISIONS.md, where the binding text lives)

> Review copy. On your approval this text, with any changes, is appended to `docs/DECISIONS.md` as the D-061 pre-entry. The config and code are then committed and hashed, a development pipeline check runs, and the test runs once. Until then nothing below is in force.

### D-061 pre-entry (2026-10-xx): Stage 3 confirmatory test: decoder gain on identical data (primary), overlap versus shots (secondary)

**Why.** Stage 2 (D-060, development) found:
- **decoding dominates:** on identical data the trellis beat awqpe_bl by +2.5 to +60 pts and faithful AWQPE by +11 to +51 pts;
- **overlap versus shots:** at equal cost, overlap tied informed shots and beat only round-robin.

The user chose the decoder gain as the confirmatory question (2026-10-2x); overlap versus shots is secondary and descriptive. The hypothesis is development-derived (D-060) and is tested on a fresh held-out pool.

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

---

**Points for your review**
1. **Faithful baseline ε for G_f:** RESOLVED: both ε values; 9 primary tests, Holm over 9.
2. **Primary cells:** [4]^B at n = 12, 24, 40 only (proposed), or also (2, 40) and (6, 36). For those two, awqpe_bl is not defined as designed, so I left them secondary.
3. **Margin:** PASS requires Δ̂ ≥ 1 pp as well as significance (the ES2-draft pattern). Keep it?
4. **Seeds:** test 20261024; pipeline-check development seed 20261025.
5. **Alok:** freeze before or after he sees the Stage 2 report?
