"""Summarise the E-S development pilot (DECISIONS D-048). DEV ONLY; descriptive; no p-values.

Delta = P(awqpe_bl exact on arm) - P(faithful AWQPE exact on SHOTS at the matched point), per (cell, arm, eps, bracket).
The estimate is the mean over phase clusters of the per-cluster mean difference, with a percentile cluster bootstrap 95% CI
(2,000 resamples, seed 0). S4-only values are descriptive.

    python -m research.analysis.scripts.summarize_es_pilot --run research/results/es_dev_pilot/<run_id>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "es_dev_pilot_summary_DEV.json"


def cluster_stats(d: pd.DataFrame, a: str, b: str) -> dict:
    g = d.groupby("phase_id")
    cm = (g[a].mean() - g[b].mean()).to_numpy()
    rng = np.random.default_rng(0)
    boots = cm[rng.integers(0, len(cm), (2000, len(cm)))].mean(axis=1)
    lo, hi = np.quantile(boots, [0.025, 0.975])
    return {"delta_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)], "clusters": int(len(cm)),
            "p_arm": float(d[a].mean()), "p_cmp": float(d[b].mean())}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    out = {"design": "docs/DECISIONS.md D-048", "label": "DEV PILOT ONLY - no claim", "run": run.relative_to(REPO_ROOT).as_posix(),
           "rows": int(len(d)), "invalid_upper_matches": int((~d.valid_up).sum()), "cells": {}}
    for (w, arm, eps), g in d.groupby(["widths", "arm", "eps"]):
        rec = {"n": int(g.n.iloc[0]), "mean_overlap_batches": float(g.n_ovl.mean()),
               "u_ratio_upper_mean": float((g.u_shots_up / g.u_arm).mean()), "u_ratio_lower_mean": float((g.u_shots_lo / g.u_arm).mean()),
               "upper": cluster_stats(g[g.valid_up], "bl_exact", "shots_exact_up"),
               "lower": cluster_stats(g[g.valid_lo], "bl_exact", "shots_exact_lo"),
               "S4_upper_descriptive": cluster_stats(g[g.valid_up & (g.stratum == "S4_uniform")], "bl_exact", "shots_exact_up"),
               "ext_vs_upper_descriptive": cluster_stats(g[g.valid_up], "ext_exact", "shots_exact_up"),
               "bl_vs_chunk_only_descriptive": cluster_stats(g, "bl_exact", "chunk_faithful_exact"),
               "sec_bl_decode_per_trial": float(g.sec_bl_decode_per_trial.mean()),
               "sec_shots_path_per_trial": float(g.sec_shots_path_per_trial.mean())}
        out["cells"][f"{w}|{arm}|{eps}"] = rec
    # D-048 go/no-go: arm with the larger eps_safe upper-bracket Delta at n = 32
    n32 = [k for k in out["cells"] if out["cells"][k]["n"] == 32 and k.endswith("|eps_safe")]
    pick = max(n32, key=lambda k: out["cells"][k]["upper"]["delta_pts"])
    arm = pick.split("|")[1]
    n12 = next(k for k in out["cells"] if out["cells"][k]["n"] == 12 and k.endswith(f"|{arm}|eps_safe"))
    go = out["cells"][pick]["upper"]["ci95_pts"][0] > 0 and out["cells"][n12]["upper"]["delta_pts"] > 0
    out["go_no_go"] = {"selected_arm": arm, "n32_eps_safe_upper": out["cells"][pick]["upper"],
                       "n12_eps_safe_upper": out["cells"][n12]["upper"], "decision": "GO (propose confirmatory)" if go else "NO-GO"}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for k, r in out["cells"].items():
        print(f"{k:40s} ovl={r['mean_overlap_batches']:.2f} Uup/Uarm={r['u_ratio_upper_mean']:.2f} "
              f"up={r['upper']['delta_pts']:+.2f} [{r['upper']['ci95_pts'][0]:+.2f},{r['upper']['ci95_pts'][1]:+.2f}] "
              f"lo={r['lower']['delta_pts']:+.2f} S4up={r['S4_upper_descriptive']['delta_pts']:+.2f} "
              f"bl={r['upper']['p_arm']:.3f} shots_up={r['upper']['p_cmp']:.3f}")
    print(json.dumps(out["go_no_go"], indent=1))


if __name__ == "__main__":
    main()
