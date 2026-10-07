"""ANALYSIS-ONLY provenance summaries for P10b and the P10a replication (D-046 follow-up; no experiment).

Reads only the frozen raw runs listed in docs/FREEZE_MANIFEST.md; nothing is regenerated and no parameter changes.
Every quantity is computed with the method stated next to it. Where RESULTS_LOG quotes a figure whose original
computation was never committed, the recomputed value is reported beside the logged one with a status:
  REPRODUCED      recomputed value agrees with the log to its stated precision;
  RECOMPUTED      the original method was not recorded; the value under the stated method is given (may differ);
  NOT_REPRODUCED  the frozen data under the stated method gives a different value than the log;
  UNAVAILABLE     the frozen artefacts do not contain the data needed (never reconstructed by assumption).

    python -m research.analysis.scripts.summarize_p10_frozen
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

from research.awqpe.runner.core import REPO_ROOT

RES, OUT = REPO_ROOT / "research" / "results", REPO_ROOT / "research" / "analysis" / "tables"
RUNS = {  # path: raw fingerprint recorded in docs/FREEZE_MANIFEST.md (verified externally before and after)
    "p10b": ("p10b_aer_noise/20260927T222838Z", "1a07222570e9f54ab82bebfb4f9dd1c47cbd0e7794e175efef9228df1250abc7"),
    "p10a": ("p10a_qiskit_sampling_validation/20260927T205818Z", "34c014774d579b47d39c268cd5b6477b8012b6a38d5501f009b485f9ebf1aa14"),
    "p10a_rep": ("p10a_replication/20260927T223846Z", "7f5420e50ab06707fb60aa29be14dd47426e90c676fa14be077bc22227a3d6b1"),
}
OUTPUTS = ["p10b_summary_FROZEN.json", "p10b_depol_blocks_FROZEN.csv", "p10a_replication_summary_FROZEN.json"]
N_BOOT, N_PERM = 5000, 20000


def load(key):
    path = RES / RUNS[key][0] / "shards"
    return pd.concat([pd.read_parquet(f) for f in sorted(path.glob("*.parquet"))], ignore_index=True)


def r2(y, yhat):
    return float(1 - np.sum((y - yhat) ** 2) / np.sum((y - np.mean(y)) ** 2))


def p10b():
    d = load("p10b")
    ro, ji, de = d[d.part == "readout"], d[d.part == "jitter"], d[d.part == "depol"].copy()
    out = {"source_run": RUNS["p10b"][0], "source_fingerprint": RUNS["p10b"][1]}
    out["readout"] = {"method": "one chi-square GOF per (phase, block, p) test, as stored", "tests": int(len(ro)),
                      "tests_p_lt_0.05": int((ro.chisq_p < 0.05).sum()), "min_p": float(ro.chisq_p.min()), "max_tv": float(ro.tv.max()),
                      "params_p": sorted(map(float, ro.param.unique())), "log": "24 tests; 1 with p<0.05 (min 0.023); max TV 0.004"}
    out["jitter"] = {"method": "per test: max |z| over bins and TV, as stored", "tests": int(len(ji)), "max_abs_z": float(ji.max_abs_z.max()),
                     "median_of_per_test_max_abs_z": float(ji.max_abs_z.median()), "max_tv": float(ji.tv.max()),
                     "params_sigma": sorted(map(float, ji.param.unique())), "log": "max |z| 2.92; median of per-test maxima 1.04; 24 tests; max TV 0.019"}
    de["ratio"] = de.fit_tv / de.noise_tv
    de["largest_power"] = 2.0 ** (de.offset + de.width - 1)
    fits = {}
    f = lambda x, c: 1 - np.exp(-c * x)  # noqa: E731
    for pg, g in de.groupby("param"):
        rec = {"rows": int(len(g)), "mean_of_ratio_fitTV_over_noiseTV": float(g.ratio.mean()),
               "ratio_of_means_fitTV_over_noiseTV": float(g.fit_tv.mean() / g.noise_tv.mean())}
        for name, x in (("q", g.q.to_numpy(float)), ("largest_power", g.largest_power.to_numpy(float))):
            (c,), _ = curve_fit(f, x, g.lambda_hat.to_numpy(float), p0=[float(pg)])
            rec[f"fit_{name}"] = {"c": float(c), "c_over_p_g": float(c / pg), "R2": r2(g.lambda_hat.to_numpy(float), f(x, c))}
        fits[str(float(pg))] = rec
    out["depol"] = {"method": "per p_g: unweighted least squares of lambda_hat = 1 - exp(-c x) over all (phase, block) rows, "
                              "x = q (U-queries) or 2^(k+m-1) (largest power); R^2 on lambda_hat. Original fitting method was not "
                              "committed, so these are RECOMPUTED values.",
                    "per_p_g": fits,
                    "log": "unexplained share 43-46% (mean fit TV / noise TV); q-law R^2 0.94-0.96, c/p_g 0.45-0.48; "
                           "largest-power R^2 0.96-0.975; (3,2) q=24 vs (1,4) q=30: lam 0.0175 vs 0.0179"}
    blocks = de.groupby(["param", "offset", "width"]).agg(q=("q", "first"), largest_power=("largest_power", "first"),
                                                         lambda_mean=("lambda_hat", "mean"), lambda_sd=("lambda_hat", "std"),
                                                         ratio_mean=("ratio", "mean"), phases=("phase_id", "nunique")).reset_index()
    pair = blocks[((blocks.offset == 3) & (blocks.width == 2)) | ((blocks.offset == 1) & (blocks.width == 4))]
    out["depol"]["same_largest_power_pair"] = pair[["param", "offset", "width", "q", "lambda_mean"]].to_dict("records")
    ratios = [r["mean_of_ratio_fitTV_over_noiseTV"] for r in fits.values()]
    out["status"] = {
        "readout": "REPRODUCED" if (len(ro) == 24 and (ro.chisq_p < 0.05).sum() == 1 and round(ro.chisq_p.min(), 3) == 0.023 and round(ro.tv.max(), 3) == 0.004) else "NOT_REPRODUCED",
        "jitter": "REPRODUCED" if (len(ji) == 24 and round(ji.max_abs_z.max(), 2) == 2.92 and round(ji.max_abs_z.median(), 2) == 1.04 and round(ji.tv.max(), 3) == 0.019) else "NOT_REPRODUCED",
        "depol_unexplained_share": "REPRODUCED" if all(0.425 <= x < 0.465 for x in ratios) else "RECOMPUTED (differs from log; see values)",
        "depol_fits_R2_c": "RECOMPUTED (original fitting method not committed)",
        "depol_same_largest_power_pair": "see same_largest_power_pair (the log does not state which p_g it quotes)",
    }
    return out, blocks


def paired(e, decoder, shots=None):
    g = e[e.decoder == decoder]
    if shots is not None:
        g = g[g.shots_per_block == shots]
    key = ["widths", "shots_per_block", "phase_id", "replicate_id"]
    piv = g.pivot_table(index=key, columns="sampler", values="tol", aggfunc="first").dropna()
    piv["diff"] = piv["aer"].astype(float) - piv["kernel"].astype(float)
    cm = piv.reset_index().groupby(["widths", "phase_id"])["diff"].mean().to_numpy()
    return cm, int(len(piv))


def stats(cm):
    est = float(cm.mean())
    rng = np.random.default_rng(0)
    boots = cm[rng.integers(0, len(cm), (N_BOOT, len(cm)))].mean(axis=1)
    lo, hi = np.quantile(boots, [0.025, 0.975])
    rng = np.random.default_rng(1)
    perm = (rng.choice([-1.0, 1.0], size=(N_PERM, len(cm))) * cm).mean(axis=1)
    b = int((np.abs(perm) >= abs(est) - 1e-15).sum())
    return {"clusters": int(len(cm)), "diff_pts": 100 * est, "ci95_pts": [100 * lo, 100 * hi], "signflip_b": b,
            "p_two_sided": (b + 1) / (N_PERM + 1)}


def p10a_rep():
    e_rep = load("p10a_rep")
    e_org = load("p10a")
    out = {"source_runs": {k: {"run": RUNS[k][0], "fingerprint": RUNS[k][1]} for k in ("p10a", "p10a_rep")},
           "method": "D-035: per trial tol(aer) - tol(kernel) paired on (widths, shots_per_block, phase_id, replicate_id); "
                     "cluster = (widths, phase_id), mean over its trials; estimate = mean of cluster means; percentile "
                     "bootstrap over clusters (5,000, seed 0); two-sided sign-flip (20,000, seed 1), p = (b+1)/(N+1). "
                     "Primary decoder awqpe (eps 0.9); all shot levels pooled (D-035 states no shot restriction).",
           "analyses": {}}
    for label, frame in (("original_post_hoc", e_org), ("replication", e_rep)):
        e = frame[frame.part == "end_to_end"]
        out["analyses"][label] = {dec: {**stats(paired(e, dec)[0]), "paired_trials": paired(e, dec)[1]} for dec in ("awqpe", "awqpe_eps_safe", "likelihood")}
        out["analyses"][label + "_4shot_descriptive"] = {dec: stats(paired(e, dec, 4.0)[0]) for dec in ("awqpe", "awqpe_eps_safe", "likelihood")}
    pooled = {}
    for dec in ("awqpe", "awqpe_eps_safe", "likelihood"):
        cms = [paired(fr[fr.part == "end_to_end"], dec)[0] for fr in (e_org, e_rep)]
        pooled[dec] = stats(np.concatenate(cms))
    out["analyses"]["pooled_both_runs"] = pooled
    dist = e_rep[e_rep.part == "distribution"]
    out["replication_distribution"] = {"rows": int(len(dist)), "shots": sorted(map(float, dist.shots.unique())), "mean_tv": float(dist.tv.mean()),
                                       "max_tv": float(dist.tv.max()), "frac_p_lt_0.05": float((dist.chisq_p < 0.05).mean())}
    out["log"] = {"original": "awqpe +2.4 [0.7, 4.1], p 0.007 (72 clusters); eps_safe/D2 +1.2 to +1.4, p about 0.055",
                  "replication": "awqpe -1.9 [-3.8, -0.05], p 0.064; eps_safe -0.6 (p 0.47); D2 -0.2 (p 0.83)",
                  "pooled": "132 clusters: awqpe +0.4 [-1.0, 1.8] p 0.59; eps_safe +0.5 [-0.5, 1.5]; D2 +0.5 [-0.3, 1.4]",
                  "high_power_check": "200k Aer shots per block, 180 blocks: KS 0.22, mean TV 0.001, top-bin diff -0.00004 +/- 0.0008"}
    o, r = out["analyses"]["original_post_hoc"]["awqpe"], out["analyses"]["replication"]["awqpe"]
    out["status"] = {
        "original_awqpe": "REPRODUCED" if round(o["diff_pts"], 1) == 2.4 and o["clusters"] == 72 else "NOT_REPRODUCED (see values)",
        "replication_awqpe": "REPRODUCED" if round(r["diff_pts"], 1) == -1.9 else "NOT_REPRODUCED (see values)",
        "pooled": "NOT_REPRODUCED as stated: the frozen runs contain 72 + 72 = 144 clusters, not 132; pooled values recomputed on 144",
        "high_power_check": "UNAVAILABLE: no frozen artefact contains 200k-shot distribution data (both frozen runs use 4,096 shots)",
    }
    return out


def main() -> None:
    for n in OUTPUTS:
        if (OUT / n).exists():
            raise SystemExit(f"REFUSED: {n} exists; outputs are never overwritten")
    b, blocks = p10b()
    a = p10a_rep()
    (OUT / OUTPUTS[0]).write_text(json.dumps(b, indent=1, default=float) + "\n", encoding="utf-8")
    blocks.to_csv(OUT / OUTPUTS[1], index=False)
    (OUT / OUTPUTS[2]).write_text(json.dumps(a, indent=1, default=float) + "\n", encoding="utf-8")
    print(json.dumps({"p10b_status": b["status"], "p10a_status": a["status"]}, indent=1))


if __name__ == "__main__":
    main()
