# Experiment freeze manifest (D-046, 2026-10-07; tag `experiments-frozen-2026-10-07`)

These are the frozen runs whose outputs Paper C may use. Paper C reads committed summaries only. Nothing listed here may be re-run, modified or regenerated as an experiment. Fingerprints were recomputed twice on 2026-10-07 and were identical.

## Runs

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| P5 adaptive shots, test | `p5_adaptive_shots_test/20260927T084715Z` | 1c29d1d | 55b4a056e37c1ac1 | 360/360 | `7897e5070b04aaab42e58b9419846e7befdf624d85ab0474496184e8949242a7` | confirmatory (held-out) |
| P6 adaptive overlap, test | `p6_adaptive_overlap_test/20260927T205612Z` | aabb27a | a5ffa3c9e917e95f | 180/180 | `8b51282b3b7ef348b27e75eed3839a034657893366ede067fc64d501572e5ab4` | confirmatory (held-out) |
| P7 unified controller, test | `p7_unified_test/20260927T222810Z` | 9f87f2f | c861cebca3de3036 | 30/30 | `70bdb0ac14a91926ca58f71e9d28be27563ea6637c111f2ace9e7fa8b8deb89a` | confirmatory (held-out; small effects, 3 borderline cells) |
| P8 tolerance stopping, test | `p8_tolerance_test/20260927T221029Z` | 697b37a | 248abb85674d7dd9 | 40/40 | `39707d665d9ba62a19516fafc82714915fe242c931911d64560ac10dabea0f5e` | confirmatory (held-out) |
| P9 analytic noise, test | `p9_noise_test/20260927T222137Z` | 481501a | bc00d4a31d44329d | 198/198 | `6eb5e8625274f4be9e6c32e8343c9e644f2ae727d07484f4b9f439e91c371544` | confirmatory (held-out; stylised channels) |
| P10a Aer sampling | `p10a_qiskit_sampling_validation/20260927T205818Z` | aabb27a | 85404b11530f7864 | 29/29 | `34c014774d579b47d39c268cd5b6477b8012b6a38d5501f009b485f9ebf1aa14` | validation |
| P10a replication | `p10a_replication/20260927T223846Z` | 3311b55 | f2c38175cd1fb11c | 26/26 | `7f5420e50ab06707fb60aa29be14dd47426e90c676fa14be077bc22227a3d6b1` | validation (pre-declared replication, D-035) |
| P10b Aer noise | `p10b_aer_noise/20260927T222838Z` | 9f87f2f | 44f4822109141b31 | 9/9 | `1a07222570e9f54ab82bebfb4f9dd1c47cbd0e7794e175efef9228df1250abc7` | validation |
| BLAO dev | `blao_dev/20261004T104509Z` | 65ef9bc | b2cc2fa3873544ea | 1086/1086 | `30514d3092485166b9c920b08c21f0175428e9cfb9e10e9e711cfa89292e599a` | dev-only (Track B preliminary; Track A dev-stage stop) |
| BLAO C-B | `blao_test/20261005T172441Z` | 8f4976f | 219b67202defc558 | 1086/1086 | `56c78c0cb6c3e1d39e2ac4eda6dbd0ef11ae500cdf74ac9bc6ed9e7886c8f7fe` | confirmatory (decoder comparison on identical overlap data) |
| BLAO E1 | `blao_e1/20261006T193601Z` | e58779f | 0ae998392538c646 | 1086/1086 | `bd2eda25fbf0178ecb06430456a3789694fc7b07e8e0bca4f584a41c41167663` | confirmatory (practical equal-cost comparison) |

Deterministic validations without a sharded run are recorded with their committed outputs below: P1/P2/P3, V1 (`verify_*`) and BLAO V0-V7.

## Committed summary outputs (sha256)

| Run | File (`research/analysis/tables/`) | sha256 | Class |
|---|---|---|---|
| P5 | p5_test_primary.csv | `1ed54e2d2544b00f4aa828fc277bec830c1a25e231298fbc427aa9992a67bfb4` | confirmatory |
| P5 | p5_test_final_summary.csv | `21cce5d64cd202ffbf89ef4d2393c5682576e69a565054b562878372ffd482de` | confirmatory |
| P5 | p5_test_regimes.csv | `e8c4ee740960b319907fce573d793f0bd44b03c81bd6e3032746e4924bc951e8` | descriptive |
| P5 | p5_test_decisions.csv (D-042 corrected) | `6b5d05c5a02355d9af98d5adc4b71df7d578c9b52c74409216101713d29edf0d` | descriptive |
| P6 | p6_test_primary_family.csv | `756f80a45de4bca205bc306c7b846a2c2da588bd06758d81c4d34f5654886523` | confirmatory |
| P6 | p6_test_comparisons.csv | `358b67a4a190344a37f5f5b4e4751750b30990f680f2b6ea01b1e6e22cd83b9f` | secondary |
| P6 | p6_test_rescue.csv | `06b08214b3ec24ac3e6f6b8b492b271a2a30356eedaedcb7bf01771f509c9cba` | descriptive |
| P6 | p6_test_ext_decline.csv | `8304d6fe0fa190508196a7b7d521774fcdc385c8304287901f08178d74fc0950` | post hoc, descriptive |
| P7 | p7_test_comparisons.csv | `a293621d6030e94f93669054235b736b47c43b7a2c8280d0ae2448cc19615c3b` | confirmatory |
| P7 | p7_test_cells.csv | `d8425258b0a808e4c88f222c54fba9536e555f156d1054d1ce6df84bda76bb62` | descriptive |
| P8 | p8_test_comparisons.csv | `4f359b53c1fb0106813ec2d8dba42652f17062c14aec8da070d14252db637a12` | confirmatory |
| P8 | p8_test_cells.csv | `28a078ee887c4782bd696a9449b3400f7249f4463b3cfc3849a6ef8fe42ef758` | confirmatory (coverage) |
| P8 | p8_test_calibration.csv | `6b359e882750963e29c14e529e912781147cd1e71511ac423391a5751d9d2f0a` | descriptive |
| P8 Mode A | p8_modeA_p5test_tolerance.csv | `1b3bdd99096923eda8d7fc142321ef1dda4f69ad4fc24c5d05823ea8c6d0e237` | secondary re-analysis of P5 test |
| P9 | p9_test_primary.csv | `392e0a6d7b22d7b6380ad9f5ca953b93606e16eace40a87a71ee4d030fd04937` | confirmatory |
| P9 | p9_test_cells.csv | `bb49a1f760e933f2f096f8131b6a72b5d80faacae8033b3d98678a9ffef5536c` | descriptive |
| P9 | p9_test_coverage.csv | `971b5781dcb87537b4786f5a4ce8ad52b6ace227b2dbbb01708633d013716e10` | confirmatory (coverage) |
| P10a | p10a_distribution.csv | `c4e14352aaefb8188e3054a345b0066d1598e1c7a2c88f08298c284946931f61` | validation |
| P10a | p10a_end_to_end.csv | `998e69cda7b011629ff3068d60a50c896ba55600feb0918e3bb8821136a3e3bd` | validation |
| BLAO V1-V6 | blao_validation_v1_v6.json | `a5f068b356db94399364fe7a1c1adec46324b8884339595e51c974c038c3cdfa` | validation |
| BLAO V7 | blao_validation_v7.json | `723f45142add1538323beffca97eafd6bcbb11564e02cd94a9032edf4ff3ee95` | validation |
| BLAO dev | blao_dev_summary_v2_D040.json | `bb7d5d8e05f7de19a468aa634b6284c1a926f528fe58d4e17b1451954e9a3727` | dev-only (v1 quarantined as INVALID, D-040) |
| C-B | blao_test_CB_confirmatory_D041.json | `7da95f7e4e6cad9fecd50edcfb376e8c6587145072366be20769298ab7bd2308` | confirmatory |
| C-B | blao_test_CB_provenance_D043.json | `963e21703ce213db79547e954033d6eb837861a257bdb72fd2f3956b1cec1f5f` | provenance |
| E1 | blao_e1_confirmatory_D044.json | `99e6d24745dc55620d99e15aa6a59a132b61ce0474957643daab10ce3162cea9` | confirmatory |
| C-B data | cb_d2_vs_bl_EXPLORATORY.json | `4a6848718851c32e43022ae59d1b76fa65d745f3a85dc3c06c35add2f1915e79` | exploratory (descriptive) |

## Conventions and caveats
- **Raw fingerprint** = `find <run> -type f | sort | xargs sha256sum | sha256sum`. It is run from the repository root on the run directory under `research/results/` and covers every file in it: manifest.json, progress.json and all shards.
- **Hashing convention.** File hashes are of LF (git-blob) content. On Windows with `core.autocrlf=true`, a fresh checkout writes CRLF working copies, whose sha256 differ. Verify against `git show <commit>:<path> | sha256sum`, or check out with `-c core.autocrlf=false`. Parquet shards are binary and unaffected.
- **Raw shards are git-ignored** (`research/results/**/shards/`). Manifests and progress records are committed. At submission the raw run directories will be archived (Zenodo or an equivalent DOI-issuing archive) with this manifest, so the fingerprints above can be re-verified.
- **Code provenance.**
  - Every run records its launch commit. All manifests here carry `dirty: true`; the runner's flag reflects `git status --porcelain -- research`, which includes untracked files. For BLAO dev, C-B and E1 the manifests also record per-file sha256 prefixes of the code actually run, and these match the commits.
  - For P5-P10 runs no per-file code hashes were recorded. Their code provenance is the launch commit, and uncommitted working-tree differences at launch cannot be excluded retrospectively. This is a documented limitation; the held-out results were each produced by a single frozen run.
- **Known gap.** P10b and the P10a replication have no committed summary table; their numbers exist in docs/RESULTS_LOG.md and in the raw shards. Before Paper C cites them, an analysis-only summary must be produced from these frozen raw runs and committed with its hash. This is not an experiment.

## Addendum (2026-10-07): P10b and P10a-replication summaries (analysis-only; closes the known gap)
- **Script:** `research/analysis/scripts/summarize_p10_frozen.py`, commit 18dabe3, sha256 `9aa9dcb1bb85363e3e4c6aa81e4cefd05605ee37f9af67eb650656d9d5f2c5d7`.
- **Sources:** the frozen raw runs only, with fingerprints verified unchanged before and after:
  - P10b `1a072225…abc7`;
  - P10a `34c01477…aa14`;
  - P10a replication `7f5420e5…d6b1`.
- **Determinism:** the outputs are deterministic; an in-memory recomputation is identical.

| Output (`research/analysis/tables/`) | sha256 | Class |
|---|---|---|
| p10b_summary_FROZEN.json | `6629d29fbc30cabb23dbd7d8dd7075302115e003ece7c6674ce06fa733594ef2` | validation |
| p10b_depol_blocks_FROZEN.csv | `cd8d5f44c7ca5c6c60541e4c2528bdd93eef5f7b46699254cc5c40a94b12ae9f` | validation |
| p10a_replication_summary_FROZEN.json | `e6440891dc337313a69b38db6fd93ae6c9fcf6bcd505f72d24508cedaa82a4a6` | validation |

**Reproducibility status of the RESULTS_LOG figures.** Paper C cites only the recomputed values from these outputs.
- **P10b readout:** REPRODUCED. 24 tests, 1 with p < 0.05 (min 0.0227), max TV 0.0043.
- **P10b jitter:**
  - Max |z| 2.915 and the median of per-test maxima 1.043: REPRODUCED.
  - Max TV is 0.0185 in the frozen data. The log's "0.019" rounded up, which is why the script labels jitter NOT_REPRODUCED; the difference is in the third decimal only.
- **P10b depolarisation:**
  - Unexplained share (mean fit TV / noise TV) is 42.5-45.9% by p_g: REPRODUCED (log 43-46%).
  - The same-largest-power pair at p_g = 0.001, lambda 0.0175 (k,m = 3,2) vs 0.0179 (1,4): REPRODUCED.
  - Fit R^2 is **NOT REPRODUCIBLE as logged.** Under the stated method (unweighted least squares on all phase x block rows, per p_g), R^2 is 0.82-0.84 for the q-law and 0.83-0.86 for the largest-power law, against 0.94-0.96 and 0.96-0.975 in the log. The original fitting method was not committed and is not reconstructed.
  - c/p_g for the q-law is 0.45-0.47 (log 0.45-0.48). The qualitative ordering, largest power fitting at least as well as q, holds.
- **P10a original post hoc** (awqpe +2.41 pts [0.79, 4.12], p = 0.0066, 72 clusters) and the **replication** (-1.90 [-3.75, -0.05], p = 0.064; eps_safe -0.56, p 0.47; D2 -0.19, p 0.83): REPRODUCED.
- **P10a pooled:** NOT REPRODUCED as logged. The frozen runs contain 72 + 72 = **144** clusters, not 132. Recomputed:
  - awqpe +0.25 [-1.06, 1.60], p = 0.73;
  - eps_safe +0.44 [-0.56, 1.44];
  - D2 +0.49 [-0.35, 1.30].
  - The conclusion, no evidence of an Aer-vs-kernel end-to-end difference, is unchanged.
- **"High-power check" (200k shots per block, 180 blocks):** UNAVAILABLE. No frozen artefact contains it; both frozen runs use 4,096-shot distributions. Paper C must not cite it.

## Addendum (2026-10-10): post-freeze runs under D-047 to D-051
These runs were added after the freeze tag under their own decision records. The frozen runs above are unchanged (E1 fingerprint re-verified after the D1 replay).

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| ES dev pilot (D-048) | es_dev_pilot/20261009T193556Z | c6aa863 (dirty; code committed in 87d9128) | 7f44e4b5eebff88e | 24 | 79516b529dbe94720f57801233f93874090f03de532d36b59c5036955b18692a | development |
| ES1 (D-049/D-050) | es_confirm/20261009T194024Z | c6b7672 | b33d6b4c224cc407 | 626 | ed7714315544f083940e996da2553a586d18da49689eba957d64d61a36a7374b | confirmatory |
| D1 replay (D-047/D-051) | d1_replay_e1/20261009T193140Z | 87d9128 code | 0ae998392538c646 (frozen E1) | 1,086 | b45dd2fe5360e4fa3239cf503e430fde1416821e2ef716075713f36c08bccf16 | exploratory |
| D1-R refined replay (D-052/D-054) | d1r_refine_e1/20261011T131217Z | a63ffcd code | 0ae998392538c646 (frozen E1) | 1,086 | 880278731d32262938fa69423ceba452bcb180c9d8676cb202e5631991ef6425 | exploratory |
| ES1 n=12 approx-Bayes replay (D-055) | es1_bayes_replay/20261012T194417Z | 2a05b9f code | b33d6b4c224cc407 (frozen ES1) | 313 | b18aea81db7263c14aaf539d936f603b4f226535cbb02a60c5d4d0de99d4aebb | exploratory |
| Trellis E1 validation (D-056 Gate 2) | trellis_e1_validation/20261012T204105Z | b696ff3 code | 0ae998392538c646 (frozen E1) | 40 | 08aaf083ae5c74bc010a46cb98c280bced67c1ab7a40be2c90e97c0d31765b94 | exploratory |
| Trellis ES1 n=32 (D-056 Gate 3) | trellis_es1_n32/20261012T204523Z | b696ff3 code | b33d6b4c224cc407 (frozen ES1) | 313 | f32edb04921e81eb2ab5382ff2303ced15776d205fc8f8adaabde392ef0225e2 | exploratory |
| Trellis D=20 check (D-056 amend. 3) | trellis_es1_n32_D20check/20261012T205438Z | b696ff3 code | b33d6b4c224cc407 (frozen ES1) | 2 | 3336b89290aec996c699bdd961be120e512e80d5d9a58116710024dbf62a711c | exploratory |
| ES2 dev pilot (D-057) | es2_dev_pilot/20261012T212630Z | uncommitted at run; code committed with this row | 2ac02cdd7c4ad70c (embedded) | 60 | c2badf60a71f86f42eafd951b4b3eeb0571c002468842ce09be5b34e268deefb | development |

| Output (`research/analysis/tables/`) | sha256 | Class |
|---|---|---|
| es_dev_pilot_summary_DEV.json | `04a81cb82c56c847cf199c7ba54745fcac68bfcdc55a9b3cbfa87c45ca16dd4e` | development |
| es1_confirmatory_D049.json | `830b9f5a6e05b849191eb52abcb7928c3254c67ee769b39820399b565b35fe3f` | confirmatory |
| d1_decoder_ceiling_EXPLORATORY.json | `9516f31adb3f1986f0ed6bd90de128f160d349bc27cc4cead8e85fbbc2102550` | exploratory |

Further outputs (`research/analysis/tables/`): es1_audit_D053.json, es_profile_D053.json (validation, D-053); d1r_ceiling_convergence_EXPLORATORY.json, d1r_gl_check_EXPLORATORY.json (exploratory, D-052/D-054). Their sha256 values are recorded in Paper/C/generated_ext/ASSETS_EXT_PROVENANCE.json. The aborted first D1-R launch (20261011T125844Z_ABORTED_no_winner_columns) and the D1-R pilot are not analysed.

## Addendum (2026-10-22): Stage 2 development runs (D-060)

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| Stage 2 pilot (D-060) | overlap_stage2_dev/20261022T064458Z_pilot | 557ccc4 code | 1fc2f3f08a1eb2ad | 102 | 063718f6b68ace51efe59665156c1a63c719f21ed57c535a00dc8dee7e9558a0 | development (pipeline check) |
| Stage 2 full (D-060) | overlap_stage2_dev/20261022_full | 2535ce6 | 1fc2f3f08a1eb2ad (200 per stratum override) | 612 + 6 (d20) | f010230902cc4ce4be9d9064b15de2e2df39e2bac3c3ec02ee6820de195aaff1 | development |

The 20 runs listed above are unchanged. The d20/ parquets are deliberately left untracked, like the raw shards; the fingerprint covers them.

## Addendum (2026-10-23): Stage 3 runs (D-061)

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| Stage 3 pipeline check (D-061) | overlap_stage3/20261022T102727Z_pipeline | 384d1a9 | 6114e1b863a61687 | 10 + 1 (d20) | 048565e9b89c248d73448ab75edd7a802d645c83433b7ddfa79d8166da784c69 | development (pipeline check) |
| Stage 3 confirmatory (D-061) | overlap_stage3/20261022T173613Z | 67b90a5 | 6114e1b863a61687 | 222 + 3 (d20) | 1da8f785ec608fd2c2dba9849760d09aa2e91f0ae33b4e18e59d442addb69256 | confirmatory (held-out, single look) |

## Addendum (2026-10-25): D-063 runs

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| D-063 dev pilot | d063/20261025T063708Z_pilot | 65fa9a0 | e1cefdae025b7acf | 60 | 9dd1650747076122c8f2109a9b5d6743244de966f8f5851618fd71eb4b976d8e | development (pilot) |
| D-063 confirmatory | d063/20261025T065202Z | 751173f | e1cefdae025b7acf | 600 (no d20) | 9faba89b4f81a79730448c565b0d95b038b8739da0314fc72f0c4cfda7bc361c | confirmatory (held-out, single look) |

## Addendum (2026-10-25): D-064 runs

| Run | Path (`research/results/...`) | Launch commit | Config hash | Shards | Raw fingerprint (sha256) | Evidence class |
|---|---|---|---|---|---|---|
| D-064 dev pilot | d064/20261025T161327Z_pilot | 5d59e12 | 64dc5f2e6fd1268e | 78 | 9b973098c3be39be56e20da501d5d807bd83f4479add27a6a4d08234983262ee | development (pilot) |
| D-064 confirmatory | d064/20261025T162552Z | 136ee03 | b59a7a635c12958f | 780 (no d20) | 7c33d87c22bd9a2024ced9788e1b2ed6db0bf970b77579f82122f048b117b9f8 | confirmatory (held-out, single look) |

## Addendum (2026-12-01): D-069 runs and public launch commits

Fingerprints use the repository-root convention (`find research/results/<run> -type f | sort | xargs sha256sum | sha256sum`), recomputed on 1 Dec 2026. The D-069 Part Q entry in `docs/DECISIONS.md` records a different convention (sha256 of the sorted per-shard sha256sum lines); both are kept.

| Run | Path (`research/results/...`) | Launch commit (public) | Config hash | Shards | Raw fingerprint (prefix) | Evidence class |
|---|---|---|---|---|---|---|
| D-069 Part Q confirmatory (Test 5) | d069q/20261128T073719Z | a00f634 (orig. 826a0c8) | 1be6b909c3027fd8 | 180 | 69195685a6245fd2 | confirmatory (held-out, single look) |
| D-069 Part V (truncation, D-061 pool) | d069_trunc/20261128T073031Z | ef03b6a (orig. 27ae902) | 6114e1b863a61687 | 60 | d5c05112f22d66fb | validation |
| D-069 Part W (truncation, D-063 widths) | d069_trunc_w/20261130T194521Z | 737d832 | e1cefdae025b7acf | 40 | 98f30fcfdea3bcff | validation |

**Public equivalents of rewritten launch commits.** The 28 Nov 2026 history rewrite removed internal meeting notes (`docs/ALOK_MEETING_*`) and changed every commit hash from 13 Oct 2026 onward. The original hashes above and in earlier addenda resolve only through the local branch `backup/pre-purge-2026-11-28`. Each public commit below has the same message and author date, and `git diff --name-only <orig> <public>` lists only the removed meeting notes: no code, configuration or data differs.

| Original | Public | Run |
|---|---|---|
| 2535ce6 | b6556b0 | Stage 2 full (D-060) |
| 67b90a5 | e21cade | Stage 3 confirmatory (D-061) |
| 751173f | 4a547ac | D-063 confirmatory |
| 136ee03 | f02a51d | D-064 confirmatory |
| 826a0c8 | a00f634 | D-069 Part Q |
| 27ae902 | ef03b6a | D-069 Part V |
