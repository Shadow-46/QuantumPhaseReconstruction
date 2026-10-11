# Paper C research phase: progress log (from 2026-10-10)

Source of the plan: docs/PAPER_C_RESEARCH_OPPORTUNITIES.md. The frozen runs and their results are untouched. New work is recorded here with decision records D-047 onward.

- 2026-10-10: The published AQT version is confirmed from its metadata: *Advanced Quantum Technologies* 9(3) e00683, first published 20 Mar 2026, title "Toward Practical Quantum Phase Estimation: A Modular, Scalable, and Adaptive Approach". The full text is paywalled (HTTP 403), so the content could not be compared with arXiv v3; arXiv v3 (15 Nov 2025) is the last public version.
- 2026-10-10: T2, the closed-form infinite-shot failure measure F(eps) = sum_j max(0, 2^-(k_j+1) - w_{m_j}(eps)), was derived from the verified predicate. It reproduces the logged 1.8% ([4,4]) and 12.8% ([2,2,2,2]) at eps 0.9. Differences from the sweep grid are explained by grid quantisation; a Monte Carlo check against the predicate is running.
- 2026-10-10: D-047 (D1 replay protocol) recorded before any replay.
- 2026-10-10: D1 replay pilot PASS (w4-4-4_c0428 and w4-4-4-4_c0124 reproduce all 38 stored columns exactly). Full replay launched.
- 2026-10-10: E-S development pilot (D-048) met its go/no-go rule (STATIC; n32 eps_safe +14.9 [10.9, 19.0]; n12 +7.7).
- 2026-10-10: D-049 froze the ES1 confirmatory protocol before any data (commit 87d9128 code, c6b7672 record).
- 2026-10-10: ES1 PASS in all 4 tests (D-050). Uniform-phase (S4) values are smaller (n12 eps_safe +3.7, n32 +12.3) but positive. awqpe_ext on the same overlap loses to shots.
- 2026-10-10: Full D1 replay PASS (1,086/1,086 shards exact). D-051 recorded. Grid cell-MAP is near the ceiling at n=12 only (refine 3); at n=16 (refine 2) awqpe_bl beats it by +3.9 pts, so the decoder-independent reading is restricted to n=12 (Q1 +0.01 [-0.31, 0.30]).
- 2026-10-10: Test guard for frozen code now allows only the named post-freeze additions (commit 3920d78). Paper C text updated for D1 (Sections 3.1, 6, 9; SI); freeze table extended with ES dev, ES1 and D1 rows.
- 2026-10-11: D-052 (D1-R quadrature-refined cell-MAP) recorded before computing. Pilot PASS: w4-4-4_c0428 and w4-4-4-4_c0124 reproduce all 38 stored E1 columns and the stored D1 cellmap columns exactly; max candidate rank 4 (cap 64). Full run launched (10 workers; pilot cost 273 s per n=16 shard, 54 s per n=12 shard; peak 1.24 GB per worker).
- 2026-10-11: D-053 ES1 audit PASS: code identity, full replay of 626/626 shards bit-identical, ledger rebuilt from geometry, estimates recomputed (cluster and stratum-weighted). Decoders linear in n (slopes 1.09/1.06, n=12..52). Text corrected: 'whole pipeline O(n)' narrowed to posterior-free placement and O(n) decoding (comparator evaluation is O(n^2) scaffolding); limitations no longer say 'equal' total evolution time; ES1 comparator composition stated; abstract notes the extra control qubit.
- 2026-10-11: D1-R first full launch stopped (it lacked winner-cell columns needed for the rule-agreement criterion) and relaunched with them; aborted directory kept, not analysed (D-052 amendment). summarize_d1r.py written before results.
