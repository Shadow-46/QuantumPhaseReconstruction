# Stage 3 report: D-061 confirmatory test (decoder gain on identical data)

**CONFIRMATORY (D-061).**
- **Run.** Single look on the held-out test pool, seed 20261024: run `research/results/overlap_stage3/20261022T173613Z`.
  - 225/225 shards PASS; 11,004 trials.
  - Launched from a clean tree at 67b90a5; config hash 6114e1b863a61687 and code hashes as frozen.
  - Fingerprint 1da8f785…69256.
  - 1 h 56 min wall on 5 workers, 5.1 CPU-h.
- **Summary.** `research/analysis/tables/overlap_stage3_CONFIRMATORY.json` (sha256 34ea7340c17f192e…), produced by the frozen `summarize_stage3.py`.
- **Exclusions.** None (0 unreachable matches).

## Primary family: 9 one-sided tests, Holm over 9 (all PASS)
- [4]^B, 3,000 phase clusters per cell (1,000 per stratum, equal weight).
- Estimates in pts with 95% cluster-bootstrap CIs; sign-flip p = (b+1)/(N+1) with N = 20,000, so the smallest possible p is 0.00005.

| Test | n = 12 | n = 24 | n = 40 |
|---|---|---|---|
| **G_bl**: trellis − awqpe_bl (ε = 0.9), identical overlap data | **+1.97** [1.13, 2.80] | **+5.10** [4.03, 6.13] | **+8.80** [7.63, 10.03] |
| **G_f (ε = 0.9)**: trellis − faithful AWQPE, identical shots data | **+16.07** [14.67, 17.47] | **+24.23** [22.60, 25.83] | **+33.90** [32.10, 35.70] |
| **G_f (ε_safe)**: trellis − faithful AWQPE, identical shots data | **+11.50** [10.23, 12.80] | **+16.73** [15.27, 18.20] | **+23.70** [22.00, 25.43] |

- Every test: p = 0.00005, Holm-adjusted p = 0.00045 < 0.05, estimate ≥ 1 pp → **PASS**.
- The smallest gain, G_bl at n = 12 (+1.97 pts), clears the 1 pp margin with its whole CI above 1.
- The decoder gain grows with n in all three families.

## Secondary (descriptive; no tests)

| Cell | EXT − SHOTS-INF, equal cost (lower bracket) | EXT − SHOTS-INF, upper bracket (×1.10–1.40 U) | EXT − SHOTS-RR, lower bracket | EXT − SHOTS-RR, upper bracket | trellis − stitch_top2 (EXT) |
|---|---|---|---|---|---|
| [4]^3, n = 12 | +0.7 [0.1, 1.2] | −1.3 [−2.4, −0.2] | +1.7 [1.0, 2.3] | −0.1 [−1.3, 1.1] | +0.5 [−0.2, 1.3] |
| [4]^6, n = 24 | +0.4 [−0.1, 0.9] | −1.9 [−2.9, −0.8] | +2.6 [1.9, 3.4] | +0.5 [−0.7, 1.8] | +0.2 [−0.5, 0.9] |
| [4]^10, n = 40 | −0.3 [−0.8, 0.2] | −2.1 [−3.2, −1.0] | +3.3 [2.5, 4.2] | +1.9 [0.6, 3.2] | +0.5 [−0.2, 1.3] |
| [2]^20, n = 40 | +0.2 [−1.4, 1.8] | −1.6 [−3.6, 0.3] | +8.5 [6.2, 10.8] | +6.9 [4.3, 9.5] | +2.7 [0.9, 4.4] |
| [6]^6, n = 36 | +0.1 [−0.8, 0.9] | −1.4 [−3.2, 0.3] | +2.4 [1.2, 3.6] | +1.0 [−1.1, 3.0] | +1.1 [−0.1, 2.4] |

- **Overlap versus shots** (secondary; it cannot support a confirmatory claim). The held-out data reproduce Stage 2:
  - at equal cost, fixed overlap and informed shots are within ±0.7 pts;
  - when the shots arm gets 10–40% more U it is ahead by 1.3–2.1 pts;
  - overlap beats round-robin at equal cost (+1.7 to +8.5 pts), most at m = 2, n = 40.
- **Other arms against SHOTS-INF** (upper bracket):

  | Arm | Range |
  |---|---|
  | INF | −1.8 to −0.2 pts |
  | RHO | −2.6 to −0.7 pts |
  | SH1 | −3.3 to −0.8 pts |

  None helps.
- **Window-size generality.** Trellis − awqpe_bl is +59.8 pts at [2]^20 and +28.5 at [6]^6, where awqpe_bl applies the frozen awqpe_ext rule. Trellis − faithful (ε_safe, on SHOTS-INF) is +24.4 and +18.0.
- **Decoder precision.** D = 16 = D = 20 on 150/150 trials in both arms at [4]^6, one shard per stratum.
- **Informed fallback.** Used in 0–7% of trials (largest at n = 40), as declared.

## What this establishes
- **Confirmed (D-061, held-out).** For the [4]^B windowed-QPE geometry at n = 12–40, the linear-time trellis cell-MAP decoder gives substantially higher exact success than both stitching decoders on identical data:
  - awqpe_bl on overlap data;
  - faithful AWQPE on shots data, at both ε values.
- **Not confirmed (descriptive).** Overlap's value relative to shot allocation. It is consistent with Stage 2: no advantage at equal cost against informed allocation, and an advantage only against round-robin.

The scope is the ideal kernel model; the decoder is near-Bayes, D = 16.
