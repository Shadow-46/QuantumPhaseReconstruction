# Paper C research phase: progress log (from 2026-10-10)

Source of the plan: docs/PAPER_C_RESEARCH_OPPORTUNITIES.md. The frozen runs and their results are untouched. New work is recorded here with decision records D-047 onward.

- 2026-10-10: The published AQT version is confirmed from its metadata: *Advanced Quantum Technologies* 9(3) e00683, first published 20 Mar 2026, title "Toward Practical Quantum Phase Estimation: A Modular, Scalable, and Adaptive Approach". The full text is paywalled (HTTP 403), so the content could not be compared with arXiv v3; arXiv v3 (15 Nov 2025) is the last public version.
- 2026-10-10: T2, the closed-form infinite-shot failure measure F(eps) = sum_j max(0, 2^-(k_j+1) - w_{m_j}(eps)), was derived from the verified predicate. It reproduces the logged 1.8% ([4,4]) and 12.8% ([2,2,2,2]) at eps 0.9. Differences from the sweep grid are explained by grid quantisation; a Monte Carlo check against the predicate is running.
- 2026-10-10: D-047 (D1 replay protocol) recorded before any replay.
