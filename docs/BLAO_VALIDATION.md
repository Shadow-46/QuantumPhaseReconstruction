# BLAO Track B: deterministic validation record (design r3.1, §5.5 V1-V6)

**Status.** DETERMINISTIC VALIDATION ONLY.
- This is not the stochastic pilot, and there is no population experiment. Nothing is tuned.
- P5-P10b artefacts are untouched.

**Date.** 2026-09-30.

**Files.**
- Decoder: `research/awqpe/decode/awqpe_bl.py`.
- Validation: `research/analysis/scripts/validate_awqpe_bl.py`, with full output in `research/analysis/tables/blao_validation_v1_v6.json`.
- Regression tests: `research/tests/test_awqpe_bl_validation.py` (7 tests pass; the full suite passes with 124 tests).

## Correspondence of the implementation with design r3.1 §5.3 (checked before running)

| Design r3.1 | Implementation |
|---|---|
| Substitution only at boundary j whose lower chunk j+1 has width 4 | `widths[j] == ELIGIBLE_WIDTH (4)`, in the 1-indexed loop, lower chunk index j |
| Y_safe = {M/4 … 3M/4 − 2} = {4…10} | `y_safe_bounds(16) == (4, 10)` (tested) |
| Raw reading = argmax of counts + seeded jitter, before the min rule and before Algorithm 2 | `awqpe_vectorised()["top1"]`, the same argsort as Algorithm 1 |
| Requires ≥ 1 shot in O-ext_j | the `has` mask |
| chunk j := ⌊t1(O-ext_j)/2⌋ mod M_j, no borrow | `(t1 >> 1) % 2^(m_j)`, replacing the Algorithm-2 value |
| Otherwise Algorithm 2 unchanged; the special-chunk scan unchanged | the same code path as awqpe_vectorised and awqpe_ext |
| Non-width-4 boundaries use awqpe_ext's rule unchanged | the `else` branch, identical to `awqpe_ext_decode` (V0) |
| v = 1 only | v ≠ 1 raises |

## Results

**Infinite-shot limit.** Inputs are exact kernel probabilities, as in the frozen awqpe_ext test D. Every limit check was run:
- at ε ∈ {0.9, ε_safe = 0.75};
- with tie-breaking to the lowest and to the highest index;
- on the grids generic (2 × 2^(n+3) points at offsets 0.37 and 0.8123), dyadic (all 2^n) and tie (r_j ∈ {1/4, 1/2, 3/4} at every boundary);
- for partitions [4,4,4] and [4,4,4,4].

| Property | Result | Evidence |
|---|---|---|
| V0 (harness): mode="ext" reproduces the frozen awqpe_ext bit for bit | PASS | 478,320 decodes, 0 differences (finite and limit) |
| V1: no O-ext blocks, or none with shots, equals faithful AWQPE | PASS | 320,000 decodes, 5 partitions × 4 shot levels × 2 ε; 0 differences |
| V2: in the limit, every awqpe_ext substitution is also an awqpe_bl substitution | PASS | 334,080 awqpe_ext substitutions, 0 missed |
| V3: on the limit failure set of faithful AWQPE, never wrong where awqpe_ext is right | PASS | 43,520 faithful-failure phases, 0 violations |
| V4: in the limit, zero new failures vs awqpe_ext, including tie and dyadic grids | PASS | 0 new failures in every one of 24 grid × ε × tie-break cells; 0 substitutions at r_j = 3/4 |
| V5: locality of the decision and value (resampling chunks j+2..B and lower O-ext blocks) | PASS | 252,000 decisions, 0 changes |
| V6: special-chunk interaction on [4,4,4] | PASS | 19,584 phases with both a special chunk and a substitution; 0 worse than awqpe_ext |

**Observation (not a failure).** In the limit, awqpe_ext and awqpe_bl are *both* correct on every grid point tested (both_wrong = 0 and bl_right_ext_wrong = 0 in every cell).
- V3 and V4 therefore establish that awqpe_bl is **no worse** in the limit.
- They show **no limit advantage**. Any benefit of awqpe_bl is purely a finite-shot effect, which is what V7 and the pilot must measure.

**V2 finite-shot discrepancy set (enumerated exhaustively).** awqpe_ext substitutes but awqpe_bl does not **only** when the non-final chunk j+1 is flagged with t2 = 8 and t1 ∈ {11, 12, 13, 14, 15}. Algorithm 1's min rule then gives 8 from a non-adjacent pair. For a final chunk j+1 there is no discrepancy.

## Design erratum found (rationale only; the property is unaffected; corrected in BLAO_DESIGN.md §5.5 V2 on 2026-09-30)

Design r3.1 §5.5 V2 states: "the raw reading is then 8 or 9 (unflagged, with or without a borrow)".
- When all lower chunks are corrected to 0, chunk j+2's corrected MSB is 0, so **no borrow into chunk j+1 is possible**.
- The unflagged raw reading is then exactly 8, and flagged adjacent pairs are {8, 9} with t1 ∈ {8, 9}.
- The conclusion "all such readings lie in Y_safe" is unchanged, and V2 passes.
- The sentence should be corrected at the next design revision.

## Worked example (design §6): exact-numerator result on identical counts
**Setup.** One constructed phase, 2^16 φ = 22531.3 (N* = 22531), [4,4,4,4], 16 shots per block, 10,000 trials. D2 uses the grid refinement 2 of the scratch computation. Both decoders get the same counts and jitter, and both use the exact-numerator criterion. This is not a population result.

| Decoder | Exact success | Wilson 95% CI |
|---|---|---|
| Faithful AWQPE, ε = 0.9 | 0.5531 | [0.5433, 0.5628] |
| D2 | 0.8599 | [0.8530, 0.8666] |

**D2's wrong numerators.**
- 22532: 13.1%. A last-bit rounding error driven by the finest block (16δ₃ = 3.3), unrelated to the boundary-0 mechanism.
- 26627 and 18435/18436: about 0.8% (±4096, boundary-0 errors).
- 26628: 0.06%.

**Consequences.**
- The withdrawn tolerance figure (99.4%) counted the 22532 near-misses as successes.
- D2 does **not** "handle" this example at finite shots on the exact metric.
- The example still provides no evidence for Track A.

## V7: exact finite-shot rescue/harm map (completed 2026-10-03)

**Files.**
- Script: `research/analysis/scripts/validate_awqpe_bl_v7.py`.
- Results: `research/analysis/tables/blao_validation_v7.json` (per cell) and `blao_validation_v7_curves.csv` (R, H, p_ext_ok, p_bl_ok and p_faith_ok vs r_j).
- Checkpoints: `blao_v7_partial_S{4,8,16}_n512.csv`.
- Infrastructure note. The 512-point run first launched on 2026-09-30 was interrupted with no output. Per-point checkpointing was then added, as an orchestration change only. A re-run of the 8-point smoke configuration matched the pre-change output to 2·10⁻²⁵.

**Method** (frozen r3.1; nothing tuned).
- **Exact laws.** For each block, the exact law of (top1, top2, c1, c2) under Multinomial(S, Dirichlet-kernel probabilities), with random tie order. The blocks combine exactly at boundary j: chunk j, a single O-ext block at j, and the lower chain j+1..B−1.
- **Outcome.** Boundary-local: the corrected chunk j vs the best-n-bit chunk j.
- **R and H.** R = P(awqpe_ext wrong ∧ awqpe_bl right); H = P(awqpe_ext right ∧ awqpe_bl wrong).
- **Shots.** S shots on every block.
- **Weighting.** φ uniform, i.e. r_j uniform on [0,1) via a 512-point Kronecker sequence, and q' uniform on 0..15, averaged exactly.

**Checks.**
- Per-block laws sum to 1 (|error| ≤ 1.3·10⁻¹⁵).
- All probabilities lie in [0, 1].
- The identity p_bl − p_ext = R − H holds to 4.6·10⁻¹⁵.
- Monte Carlo against the real decoders (200,000 trials each) at 6 points × 4 quantities: all |z| ≤ 2.47, consistent with sampling noise.
- The worked-example point (r = 0.5008, q' = 5, S = 16, ε = 0.9, L = 3): exact faithful = awqpe_ext = 0.5588, awqpe_bl = 1.0000. This is consistent with the independent 10,000-trial measurement of 55.3% [54.3, 56.3].

**Structures.** L = lower-chain length:
- L = 1: [4,4,4] j = 1 and [4,4,4,4] j = 2;
- L = 2: [4,4,4] j = 0 and [4,4,4,4] j = 1;
- L = 3: [4,4,4,4] j = 0.

| L | S | ε | R | H | R − H | gate (R ≥ H) | P(faithful ok) | P(ext ok) | P(bl ok) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 0.9 / 0.75 | 0.06156 | 0.00963 | +0.05192 | PASS | 0.8912 | 0.9195 | 0.9714 |
| 1 | 8 | 0.9 / 0.75 | 0.03728 | 0.00132 | +0.03596 | PASS | 0.9288 | 0.9563 | 0.9922 |
| 1 | 16 | 0.9 | 0.02332 | 0.00006 | +0.02326 | PASS | 0.9449 | 0.9732 | 0.9964 |
| 1 | 16 | 0.75 | 0.01436 | 0.00006 | +0.01430 | PASS | 0.9607 | 0.9822 | 0.9965 |
| 2 | 4 | 0.9 / 0.75 | 0.08558 | 0.00970 | +0.07588 | PASS | 0.8942 | 0.8963 | 0.9722 |
| 2 | 8 | 0.9 / 0.75 | 0.05971 | 0.00132 | +0.05839 | PASS | 0.9327 | 0.9349 | 0.9932 |
| 2 | 16 | 0.9 | 0.04522 | 0.00006 | +0.04516 | PASS | 0.9498 | 0.9520 | 0.9971 |
| 2 | 16 | 0.75 | 0.02999 | 0.00006 | +0.02993 | PASS | 0.9664 | 0.9681 | 0.9980 |
| 3 | 4 | 0.9 / 0.75 | 0.08670 | 0.00970 | +0.07700 | PASS | 0.8944 | 0.8953 | 0.9723 |
| 3 | 8 | 0.9 / 0.75 | 0.06068 | 0.00132 | +0.05936 | PASS | 0.9330 | 0.9338 | 0.9932 |
| 3 | 16 | 0.9 | 0.04603 | 0.00006 | +0.04597 | PASS | 0.9501 | 0.9510 | 0.9969 |
| 3 | 16 | 0.75 | 0.03060 | 0.00006 | +0.03054 | PASS | 0.9668 | 0.9675 | 0.9980 |

(18 cells; rows marked "0.9 / 0.75" are two cells with identical values.)

**Why ε = 0.9 and 0.75 coincide at S ≤ 8.** With c1 + c2 ≤ S ≤ 8, no attainable ratio c2/c1 lies in (0.75, 0.9] (7/8 or 4/5 would need more than 8 shots). So both thresholds flag exactly the same count patterns. This is expected, not an error.

**Where rescue comes from.** Rescue is concentrated at r_j ∈ [0.25, 0.656), and above all around r_j ≈ 1/2. There, for L = 3, R is 0.36 (S = 4), 0.32 (S = 8), and 0.20 / 0.29 (S = 16, ε = 0.75 / 0.9) in [0.4375, 0.5625). Chunk j's own block straddles q' and q'+1, while the O-ext block reads 2q'+1 sharply.

**Where harm comes from. Locally, H exceeds R** (it is outweighed when integrated) in two bands, at every S:
- **(i) r_j ≈ 0.19-0.28, the lower edge of Y_safe.**
  - At r_j ≈ 1/4 the certificate fires (chunk j+1 reads 4), but the widened block's own phase 2r_j ≈ 1/2 is a half-bin tie. A low-shot widened reading can then fall to 2q'−1 and floor to q'−1.
  - Meanwhile Algorithm 2 is reliable there, because chunk j's block is sharp.
  - The maximum local harm is H = 0.063 vs R = 0.023 at r_j = 0.248, S = 4.
- **(ii) r_j ≈ 0.66-1.0, above Y_safe.**
  - Finite-shot misreadings of chunk j+1 into Y_safe trigger substitution with r_j ≥ 3/4, i.e. the false-certificate events.
  - Near the top of Y_safe, the widened peak slips up from 2q'+1 to 2q'+2.
  - At S = 16 band (ii) shrinks to r_j ≈ 0.66-0.75, with H ≤ 0.0016.

Both bands are mechanisms the design anticipated (§5.5 V7). They are finite-shot probabilistic events, **not deterministic counterexamples**. In the limit, V1-V6 show no failures.

**Gate.** The integrated harm is below the integrated rescue in **all 18 cells**:
- The smallest margin is R − H = +0.0143 (L = 1, S = 16, ε = 0.75; R/H ≈ 240).
- The smallest ratio is R/H ≈ 6.4 (L = 1, S = 4).
- **The V7 stop condition is not triggered.**

## Clearance status
- **V1-V6: PASS. V7: reported, and the integrated gate passes in all 18 cells.** The deterministic prerequisites of design §7 for a Track-B stochastic run are met.
- **Caveat for the pilot's interpretation.** V7 is boundary-local, with every block at the same S, a single O-ext block, and uniform phases. Local harm bands exist, at the lower edge of Y_safe and above Y_safe. Population-level performance, B1, remains to be measured; it is not implied by V7.


## Confirmatory population result: C-B (2026-10-06; D-041, D-043)
The deterministic validation above (V0-V7) was followed by the pilot (instrumentation), the dev run (preliminary) and one frozen, held-out confirmatory test.
- **C-B (test pool, seed 20261012, 39,090 trials).** awqpe_bl vs awqpe_ext on identical F-ext trajectories:
  - eps 0.9: Delta = +18.81 pts [18.34, 19.27];
  - eps_safe: Delta = +18.82 pts [18.35, 19.28];
  - one-sided p = 1/20001 at both eps, Holm 1.0e-4: **PASS at both eps**.
- **Relation to V7.** V7 predicted integrated R >= H at S in {4, 8, 16}. The confirmatory harm rate is 255/39,090 = 0.65%, against a rescue rate of 19.5%. The local V7 harm bands contain only 44 of the 255 harms.
- Records: docs/RESULTS_LOG.md; research/analysis/tables/blao_test_CB_confirmatory_D041.json; research/analysis/tables/blao_test_CB_provenance_D043.json.
