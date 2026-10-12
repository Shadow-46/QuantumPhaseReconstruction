# ES2 protocol — DRAFT for discussion (not frozen, not authorised, not run)

Status: a proposal for the 17 Oct meeting. If adopted, it becomes a decision record (D-058 or later) frozen by hash before any held-out data exist, and runs only after the exams (from 23 Oct). Sizing uses development-split data only (D-057).

## Questions
- **Q1 (primary).** Under a near-Bayes decoder, does fixed overlap beat extra shots at equal or greater quantum cost, and does the answer depend on n?
- **Q2 (primary).** Is the certified stitching rule awqpe_bl dominated by a linear-time near-Bayes decoder that sees only the cheaper comparator's shots?

## Design
- **Pool.** Fresh held-out test pool: new master seed, test split, strata S1/S2/S4 (equal weight, as in ES1), and 3 replicates per phase.
- **Registers.** n ∈ {16, 24, 32, 40}, partitions [4,…,4]. n = 12 is omitted because it is already covered by the frozen E1/ES1 analyses; n ≤ 40 because of simulator float fidelity (D-053).
- **Arms.** As ES1, on common random numbers:
  - STATIC: 8 shots per chunk plus one 4-shot O-ext (width 5) per boundary.
  - SHOTS: round-robin 4-shot batches from the same 8-shot state, to the first U ≥ U(STATIC) (upper bracket).
  - The cost ledger is recorded per trial (U ratio about 1.41; O-ext uses one extra control qubit).
- **Decoders.**
  - The trellis cell-MAP decoder at D = 16, promoted from the prototype to a production module with the prototype's tests, its code hash frozen.
  - awqpe_bl (STATIC) and faithful AWQPE (SHOTS) as secondary.
- **Metric.** Exact-numerator success.

## Estimands and tests (per n; 8 tests; Holm over all 8)
- **P1(n) = P(trellis exact | STATIC) − P(trellis exact | SHOTS).**
  - Two-sided: the sign is of interest, and the development data are near zero at n ≤ 16.
  - Sign-flip test on phase-cluster means, 20,000 flips, p = (b+1)/(N+1).
- **P2(n) = P(trellis exact | SHOTS) − P(awqpe_bl exact | STATIC).** One-sided, H1: P2 > 0.
- **Decision rules.**
  - P1: "overlap advantage" if Holm p < 0.05 and P1 > 0; "shots advantage" if Holm p < 0.05 and P1 < 0; otherwise inconclusive. The 95% CI is reported in every case.
  - P2: PASS if Holm p < 0.05 and P2 ≥ 1 pp.
- **Descriptive only.** S4 (uniform phases), the lower bracket, D = 20 agreement on a fixed subset, and P1's trend in n (no test).

## Sizing (from D-057 development data)
- Cluster SDs of P1 are 0.19–0.22. 6,000 clusters per cell give a 95% half-width of about 0.5 pp; P2's development effects (+2.7 to +7.6 pp) are far above that.
- Proposed: 2,000 phases per stratum × 3 strata = 6,000 clusters per cell; 18,000 trials per cell; 72,000 trials in total.

## Compute
- The trellis at D = 16 costs about 10–50 ms per trial-path, so about 2 × 72,000 × 0.04 s ≈ 1.6 CPU-hours, plus the es_shard simulation (minutes).
- The D = 20 check on a fixed subset adds about 1 CPU-hour (4 GB per process).

## Freeze procedure (as ES1)
1. Promote the decoder and tests and commit them.
2. Run a development pilot on a fresh development seed. It is used only to check the pipeline, not for sizing changes.
3. Write the decision record with the config, file hashes and the estimand text.
4. Run once on the test pool.
5. Analysis script refuses any other config hash.

## Risks
- **The trellis is an approximation of Bayes.** D = 16 is validated (D-056), but there is no certified optimum at n ≥ 24.
- **P1 may be inconclusive at n ≤ 24.** That is an acceptable outcome and is reported as such.
- **Not equal-hardware.** The comparison is not equal-hardware (5- versus 4-qubit windows), and the U ratio favours SHOTS; it is conservative for overlap.
- **Scope.** The findings remain within the ideal kernel model.
