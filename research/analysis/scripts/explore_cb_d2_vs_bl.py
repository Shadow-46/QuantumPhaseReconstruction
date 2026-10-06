"""EXPLORATORY / DESCRIPTIVE (no confirmatory status): awqpe_bl vs the D2 likelihood decoder on the identical frozen
F-ext trajectories of the completed C-B run (research/results/blao_test/20261005T172441Z). Analysis only; no new
trajectories. Same estimator and resampling as the C-B family (equal cell weight over phase-cluster means;
5,000-resample percentile bootstrap, seed 0; sign-flip b with p = (b+1)/(N+1)), reported as descriptive.
Trials keyed globally (D-040).

    python -m research.analysis.scripts.explore_cb_d2_vs_bl --run research/results/blao_test/20261005T172441Z --output cb_d2_vs_bl_EXPLORATORY.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from research.analysis.scripts.summarize_blao_dev import TRIAL_KEY, check_trial_key_invariant
from research.analysis.scripts.summarize_blao_e1 import signflip_count
from research.analysis.scripts.summarize_blao_pilot import cluster_means, pooled_effect
from research.awqpe.runner.core import REPO_ROOT

N_PERM = 20000


def compare(tb: pd.DataFrame, fin: pd.DataFrame) -> list[dict]:
    d2 = fin[fin.arm == "F-ext"][TRIAL_KEY + ["d2_exact"]]
    rows = []
    for eps, g in tb[tb.arm == "F-ext"].groupby("eps"):
        m = g.drop(columns=["d2_exact"], errors="ignore").merge(d2, on=TRIAL_KEY, how="inner", validate="one_to_one")  # trackB rows carry an empty d2_exact
        if len(m) != len(g):
            raise SystemExit("trial mismatch between Track-B and final rows")
        bl, d2e = m.bl_exact.astype(bool), m.d2_exact.astype(bool)
        m = m.assign(D=bl.astype(int) - d2e.astype(int))
        cm = cluster_means(m, "D")
        est, ci95, ci90 = pooled_effect(cm, "D")
        b_pos = signflip_count(cm, "D")
        b_neg = signflip_count(cm.assign(D=-cm.D), "D")
        cells = {w: {"trials": int(len(gw)), "p_bl": float(gw.bl_exact.astype(float).mean()), "p_d2": float(gw.d2_exact.astype(float).mean()),
                     "p_ext": float(gw.ext_exact.astype(float).mean())} for w, gw in m.groupby("widths")}
        rows.append({"eps": eps, "trials": int(len(m)), "p_bl": float(bl.mean()), "p_d2": float(d2e.mean()), "p_ext": float(m.ext_exact.astype(float).mean()),
                     "delta_bl_minus_d2_pts": 100 * est, "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "bl_right_d2_wrong": int((bl & ~d2e).sum()), "d2_right_bl_wrong": int((~bl & d2e).sum()), "both_right": int((bl & d2e).sum()),
                     "both_wrong": int((~bl & ~d2e).sum()), "p_bl_gt_d2_one_sided": (b_pos + 1) / (N_PERM + 1),
                     "p_d2_gt_bl_one_sided": (b_neg + 1) / (N_PERM + 1), "cells": cells})
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    out = REPO_ROOT / "research" / "analysis" / "tables" / args.output
    if out.exists():
        raise SystemExit(f"REFUSED: {out.name} exists")
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    check_trial_key_invariant(d)
    res = {"label": "EXPLORATORY / DESCRIPTIVE: awqpe_bl vs D2 on identical C-B F-ext trajectories (no confirmatory status)",
           "run": run.relative_to(REPO_ROOT).as_posix(), "rows": compare(d[d.row_type == "trackB"], d[d.row_type == "final"])}
    out.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
