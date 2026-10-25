# Prior-art search for the trellis decoder (25 Oct 2026)

**Question.** Is a dynamic-programming (trellis, HMM, forward–backward) decoder for windowed or iterative QPE records already published?

**Method.** Web and literature searches (extended mode) on:
- Viterbi, trellis or HMM decoding of QPE bits;
- Bayesian or MAP decoding of iterative or semiclassical QPE;
- maximum-likelihood combination of multi-power QPE circuits;
- SMC phase estimation;
- robust phase estimation.

Candidate papers were read at abstract level, and their citation data was verified on arXiv and Crossref.

## Closest work and how it differs
| Work | What it does | Difference from Paper C's trellis |
|---|---|---|
| Wiebe & Granade, PRL 117, 010503 (2016); Granade et al., NJP 14, 103013 (2012) | Bayesian phase or Hamiltonian estimation with rejection filtering or SMC particle posteriors | Posterior over a continuous parameter, sampled; no exact cell-MAP decision; not windowed |
| Yamamoto et al., PRR 6, 013221 (2024) | Bayesian QPE with a noise-aware likelihood on hardware, with quantum error detection | Grid or particle posterior over the phase; iterative single-ancilla circuits, not multi-bit windows |
| O'Brien, Tarasinski, Terhal, NJP 21, 023022 (2019) | Multiple-eigenvalue QPE; a Prony-like estimator and a Bayesian estimator | Continuous-phase estimators; no exploitation of bit or chain structure |
| Dutkiewicz et al., PRX Quantum 6, 040318 (2025) | Unbiased MLE post-processing of divided QFT-based QPE circuits (EUMLE) | ML over the phase for divided circuits; no linear-time exact discrete decision |
| Akoramurthy et al., Front. Quantum Sci. Technol. (2026) | Bayesian QPE beyond the eigenstate approximation, with Fisher and Cramér–Rao bounds | Bounds and adaptive protocol; no trellis decoder |
| Kimmel, Low, Yoder, PRA 92, 062315 (2015); Rudinger et al., PRL 118, 190502 (2017) | Robust phase estimation with a recursive multi-scale estimator | Robust recursive estimator, not a posterior decoder |
| Svore, Hastings, Freedman, QIC 14, 306 (2014) | Faster phase estimation via better classical processing | Different circuit family and estimator; not exact cell-MAP |
| Smith, Barnes, Arvidsson-Shukur, arXiv:2303.01517 | Adaptive Bayesian phase estimation with MAP and MMSE estimators | Adaptive continuous posterior |
| Shukla & Vedula, AQT 9, e00683 (2026); EPJ Plus 141, 474 (2026) | Windowed QPE with stitching (AWQPE) and an overlapping-block design | Stitching and consistency decoders; compared directly in D-061 and D-063 |

**Conclusion.** No published decoder was found that uses the exact chain structure of windowed outcomes to make the cell-MAP decision exact, for a truncated model, in time linear in n. HMM and Viterbi machinery is standard (Rabiner 1989; Forney 1973) and is now cited. The novelty claim is therefore the application and exactness argument, not the dynamic-programming technique. D-064 family B compares the trellis against an SMC posterior on identical data.

**Paper change.** A related-work paragraph was added to Section 10.2, with the citations above. New bib entries yamamoto2024, obrien2019, dutkiewicz2025, rabiner1989 and forney1973 were added, all verified on Crossref.

**Limits.** The search covered the open web and arXiv abstracts. It did not include the full text of every paper or non-English literature.
