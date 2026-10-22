# Stage 1 report: the general overlap toolkit (D-059)

**STAGE 1 VALIDATION, no experiment data.** This stage built and tested software; it ran no experiment and supports no claim. Numbers: `research/analysis/tables/stage1_validation.json` (script `research/analysis/scripts/stage1_validate.py`, seed 20261022, dev split only). No frozen file, configuration or manuscript changed.

## What was built (`research/overlap/`)

| Module | Contents |
|---|---|
| `geometry.py` | `Design(n, windows, shots)` over the frozen `BlockSpec`; `disjoint`, `shifted(n, m, t)`, `with_extension` (O-ext), `mixed`; `u_queries()`, `overlaps()`; checks coverage, n ≤ 40, widths 2–7. |
| `likelihood.py` | `window_probs`, `probs_from_delta`, cached read-only `log_table(W, D, n, noise)` (the prototype's float path, generalised to any (k, m) and noise). |
| `trellis.py` | Generalised chain decoder: exact `cell_map`, `joint_map` (Viterbi contrast), forward–backward `marginals` (digit groups, state posteriors, evidence), brute-force references. |
| `chernoff.py` | Stage 0 functions (moved), plus `rho(W, K, r, noise)`, `e_star`, `predicted_preference` (the §4 rule). |
| `stitch.py` | Stage 0 infinite-shot `stitch` (moved) and the finite-shot `stitch_top2` (top-2 readings, carry identity, shared-bit consistency, likelihood tie-break; labelled t = 0 rules `likelihood` / `half_up` / `ratio`). |
| `sim.py` | CRN simulator: exact integer phase reduction (numerators over 2^128), per-(trial, window) PCG64 streams, ledger (shots, U, max width), `match_brackets`, fresh-pool guard. Holds the truth; decision code may not import it. |
| `allocate.py` | `RoundRobin` (reference), `Informed` (greedy expected information per U-query), `rho_rule`, `run_allocation`. |
| `circuits.py` | Aer circuits for any (k, m) (frozen `phase_gate_block`), delta form, readout/jitter χ² tests, optional depolarising fit, Holm. |

Tests: `research/tests/test_overlap_{geometry,trellis,stitch_chernoff,sim,allocate,firewall,circuits}.py`. The Stage 0 script now imports the moved functions and still reproduces `overlap_theory_checks_STAGE0.json` byte for byte (LF).

**Design choices worth knowing**
- *Trellis group rule.* Residual bits always sit below digit bits, so a step of b bits is split into at most two emission-free sub-steps (residual bits summed first, then digit bits maximised). This makes cell-MAP exact for any step widths and any D ≥ the lowest level's bits; for [4]^B with D a multiple of 4 it is the prototype's schedule and float path.
- *Memory.* `cell_map` forms emissions one level at a time (O(T·2^D) floats live plus uint8 backpointers); `marginals` keeps one forward vector per level.
- *Stitching with several windows per offset (O-ext).* Candidates are every top-2 (reading, carry) hypothesis consistent with the shared bits (vacuous when t = 0); the group's count-weighted kernel score picks among them; with none consistent, all allowed hypotheses compete. For single-window chains this is exactly the plan's rule.
- *Informed allocation.* Score = I(Y_W; G_j)/q(W), the one-shot mutual information between the window's outcome and the digit part of its level's state. It is bounded above by the information about the cell (tested); when the state holds only digits it reduces to H(Y) − post·H(Y|s) with H(Y|s) cached.
- *Precision.* Float64 phases convert exactly, so exact and float reduction agree exactly on them; `refine()` adds random bits below 2^-60 so every window at n = 40 sees a full-precision delta.
- *Firewall.* The static scan caught one real leak during the build: the Stage 0 helper `window_readings(phi, …)` computes readings from the true phase, so it moved from `stitch.py` to `sim.py`.

## Acceptance checks

| # | Check | Result | Numbers |
|---|---|---|---|
| 1 | Exactness vs brute force | **PASS** | 90 cases: m = 2–6, t = 0…m−1 and O-ext (25 geometries), D ∈ {8, 12, 16}, n = 8–12, plus readout-noise cases; max \|Δ log-mass\| 3.6e-15; same argmax everywhere; 14 cases exercise the mixed residual/digit split. |
| 2 | Convergence to exhaustive GL128 cell-MAP | **PASS** | 200 synthetic trials × 25 geometries (n = 8–12): D = 16 agrees on **100%** in every geometry (D = 12 ≥ 99.5%, D = 8 ≥ 95%). The GL evaluator (closed-form kernel at observed outcomes) equals the committed `gl_winner` on the check sample. |
| 3 | Backward compatibility, frozen ES1 n = 32 | **PASS** | 10 sample shards (first, last, evenly spaced): identical cells to a fresh prototype run and to the stored prototype cells, both arms. **All 313 shards (46,854 trials):** identical to the stored prototype cells; success at D = 16 **0.8169 STATIC / 0.8003 SHOTS**. 1,056 s on 4 workers. |
| 4 | Stitching | **PASS** | Infinite-shot mode, 50,000 phases per (m, t): t ≥ 1 → 0 failures for every m = 2–6; t = 0 → failures only on ties, rates 0.168 / 0.070 / 0.033 / 0.016 / 0.0076 vs predicted Σ2^-(s_i+1) = 0.167 / 0.071 / 0.033 / 0.016 / 0.0079 (m = 2…6). Finite shots, [4]^B + O-ext (8 + 4 shots), 2,001 dev trials each: stitch_top2 − awqpe_bl = **+1.6 / +2.7 / +7.2 pts** at n = 12 / 16 / 32 (ε = 0.9 and ε_safe identical). Sanity check only: one synthetic sample, not a claim. |
| 5 | Marginals | **PASS** | 20 cases (5 geometries × D ∈ {8, 10} × ideal/depolarising): group marginals sum to 1 and equal brute-force posteriors, max error 1.8e-14; log-evidence agrees to 1e-9. |
| 6 | Allocation | **PASS** | Firewall passes; two seeded runs give identical choices, counts and U. Runtime at n = 40, m = 4 (19 candidate windows): **0.013 s** per trial-decision at D = 12, **0.16 s** at D = 16 (after a one-off table build: 2.7 s / 42 s). |
| 7 | Precision | **PASS** | n = 8, 16, 24, 30 (1,300 phases each, all k < n): exact − float64 delta = 0 (≤ 1e-12), N* identical. n = 40 with refined phases: every delta difference within float64 resolution 2^(k−52) (worst 0.4% of it); 0 target-cell disagreements. None of the 1,900 phases lay within float rounding of a cell edge, so the "differs only where float64 fails" clause was not exercised by this sample (the unit test covers the logic). |
| 8 | Circuits | **PASS** | Statevector = kernel, max 2.6e-14 (m = 2–7, k ∈ {0, 3, 9, 17, 30}). 18 Aer tests (12 readout, m = 2–7, p ∈ {2%, 5%}; 6 jitter, σ ∈ {0.02, 0.05}): none rejected by Holm at α = 0.01 (smallest raw p 0.019, readout on m = 7). Optional depolarising fit reported descriptively. |
| 9 | Integrity | **PASS** | All 20 FREEZE_MANIFEST fingerprints recomputed and matched; frozen research/awqpe and research/configs unchanged since the freeze tag and clean; no tracked Paper changes. Test suite: **349 passed** (255 pre-existing + 94 new) in 16 min 40 s. |

## Runtimes (this machine)
- Full validation about 1 h 15 min: ES1 all shards 18 min (4 workers), GL convergence 16 min, stitching 8 min, exactness 6 min, the rest under 2 min each.
- Trellis at n = 32, D = 16: about 3 s per 150-trial shard and arm once tables are cached; a D = 16 table for a width-7 window takes about 10 s to build once.

## Things that need your decision
1. **Allocation precision.** D = 12 is the informed policy's default (0.013 s per decision). D = 16 is affordable per decision (0.16 s) but costs about 42 s of one-off table building per design at n = 40. Which D should Stage 2 use?
2. **O-ext stitching rule.** The plan's rule is for one window per offset; for O-ext (two windows at one offset) I used the union rule above. Please confirm it or name an alternative before Stage 2.
3. **Informed score.** It is I(Y; G_j) per U-query (bounded by the information about the cell), not the exact cell information, so that n = 40 stays fast. Acceptable for Stage 2?
4. **Aer jitter test.** One shot per Gaussian draw (an exact sample of the mixture, χ² test) replaces P10b's per-bin z statistic, so that a Holm-corrected p-value exists.
5. **Stage 2 is not started.** The development study needs your go-ahead and its own pre-entry.
