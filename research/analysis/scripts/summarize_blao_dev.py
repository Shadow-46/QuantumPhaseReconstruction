"""BLAO dev analysis (docs/BLAO_DESIGN.md r3.1 §10; D-037, D-038). Order of evaluation is fixed:

1. D3 (Track-A novelty check), per mechanism x cell, never pooled over cells.
   A1 = agreeing first overlap decisions / first overlap decisions in the cell (one first decision per trial that
   reaches an overlap decision). CI: phase-cluster bootstrap, all replicates of a resampled cluster kept, the same
   ratio recomputed per resample, percentile two-sided 95%, 5,000 resamples. Cell passes iff A1 >= 0.95 and the
   lower 95% bound >= 0.90. A mechanism satisfies the null rule only if BOTH cells pass.
   (r3.1 specifies a phase-cluster bootstrap CI but not the interval construction; the percentile two-sided 95%
   interval is an implementation specification frozen for this dev run, D-038.)
2. Track B, B1 (primary, dev = preliminary): Delta_B1 = R - H, equal cell weight over phase-cluster means;
   95% / 90% percentile cluster bootstrap; one-sided sign-flip; Holm over eps in {0.9, eps_safe}; §4.4 rule with delta_B.
3. Track A full comparison (BL-3 vs F at equal U; primary bracket + sensitivity bracket), evaluated ONLY as the
   pre-specified fallback: bridge if either bridge D3 cell fails. Dev diagnostic; never confirmatory.
   ext: not evaluated if its D3 null holds; if it fails, the result is withheld pending a decision (not pre-specified).

    python -m research.analysis.scripts.summarize_blao_dev --run research/results/blao_dev/<run_id>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_blao_pilot import cluster_means, holm, pooled_effect, signflip_one_sided
from research.awqpe.runner.core import REPO_ROOT

D3_A1_MIN, D3_LOWER_MIN, D3_B, D3_SEED = 0.95, 0.90, 5000, 20261011
DELTA_A, DELTA_B = 0.0025, 0.01
LABEL = "BLAO dev (preliminary; C-A / C-B are evaluated only on the BLAO test pool)"


def d3_first_decisions(d3: pd.DataFrame) -> pd.DataFrame:
    """One row per (cell, mechanism, trial): the BL-3 arm's first overlap decision (D3a)."""
    d = d3.sort_values(["widths", "arm", "trial", "step"], kind="mergesort")
    d = d[~d.duplicated(["widths", "arm", "trial"])].copy()
    d["mechanism"] = d.arm.str.split("-").str[1]
    d["agree"] = (d.frozen_boundary == d.bl3_boundary).astype(int)
    return d


def cluster_ratio_bootstrap(a: np.ndarray, m: np.ndarray, B=D3_B, seed=D3_SEED, chunk=250):
    """Ratio sum(a)/sum(m) over clusters; percentile two-sided 95% CI from resampling clusters with replacement
    (every resampled cluster keeps all of its trials). Clusters with m = 0 are part of the resampling population."""
    a, m = np.asarray(a, float), np.asarray(m, float)
    C = len(a)
    rng = np.random.default_rng(seed)
    stats = []
    for s in range(0, B, chunk):
        idx = rng.integers(0, C, (min(chunk, B - s), C))
        num, den = a[idx].sum(axis=1), m[idx].sum(axis=1)
        stats.append(np.where(den > 0, num / np.maximum(den, 1), np.nan))
    stats = np.concatenate(stats)
    lo, hi = np.nanquantile(stats, [0.025, 0.975])
    return float(a.sum() / m.sum()) if m.sum() > 0 else float("nan"), float(lo), float(hi), int(np.isnan(stats).sum())


def d3_table(d: pd.DataFrame, clusters: pd.DataFrame) -> list[dict]:
    """`clusters`: every (widths, phase_id) of the pool, so clusters without any first decision are resampled too."""
    first = d3_first_decisions(d)
    rows = []
    for (w, mech), g in first.groupby(["widths", "mechanism"]):
        cl = clusters[clusters.widths == w][["phase_id"]].drop_duplicates()
        agg = g.groupby("phase_id").agg(a=("agree", "sum"), m=("agree", "size")).reindex(cl.phase_id).fillna(0)
        A1, lo, hi, nan = cluster_ratio_bootstrap(agg.a.to_numpy(), agg.m.to_numpy())
        rows.append({"cell": w, "mechanism": mech, "clusters": int(len(cl)), "first_decisions": int(agg.m.sum()), "agreements": int(agg.a.sum()),
                     "A1": A1, "ci95_percentile": [lo, hi], "degenerate_resamples": nan,
                     "cell_passes_null": bool(A1 >= D3_A1_MIN and lo >= D3_LOWER_MIN)})
    return rows


def d3_decisions(rows: list[dict], cells) -> dict:
    out = {}
    for mech in ("ext", "bridge"):
        r = {x["cell"]: x for x in rows if x["mechanism"] == mech}
        missing = [c for c in cells if c not in r]
        out[mech] = {"cells": {c: r[c]["cell_passes_null"] for c in r}, "missing_cells": missing,
                     "null_satisfied": (not missing) and all(r[c]["cell_passes_null"] for c in cells)}
    return out


def rule_4_4(est, ci90, p_holm, delta):
    if p_holm is not None and p_holm < 0.05 and est >= delta:
        return "pass_criterion_met (dev; preliminary)"
    if ci90[1] < delta:
        return "no_practically_meaningful_gain (dev; preliminary)"
    return "inconclusive (dev; preliminary)"


def trackb_table(tb: pd.DataFrame) -> list[dict]:
    rows, pv = [], {}
    for eps, g in tb[tb.arm == "F-ext"].groupby("eps"):
        g = g.assign(dd=g.rescue.astype(int) - g.harm.astype(int))
        cm = cluster_means(g, "dd")
        est, ci95, ci90 = pooled_effect(cm, "dd")
        p = signflip_one_sided(cm, "dd")
        pv[eps] = p
        cells = {w: {"clusters": int(len(c)), "trials": int((g.widths == w).sum()), "rescue": int(g[g.widths == w].rescue.sum()),
                     "harm": int(g[g.widths == w].harm.sum()), "cluster_sd": float(c.dd.std(ddof=1))} for w, c in cm.groupby("widths")}
        rows.append({"family": "B1", "eps": eps, "trials": int(len(g)), "rescue": int(g.rescue.sum()), "harm": int(g.harm.sum()),
                     "delta_pts": 100 * est, "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "ci90_halfwidth_pts": 50 * (ci90[1] - ci90[0]), "p_one_sided": p, "cells": cells, "_est": est, "_ci90": ci90})
    adj = holm(pv)
    for r in rows:
        r["p_holm"] = adj[r["eps"]]
        r["rule_4_4_deltaB"] = rule_4_4(r.pop("_est"), r.pop("_ci90"), r["p_holm"], DELTA_B)
    return rows


def tracka_table(match: pd.DataFrame, mech: str) -> list[dict]:
    rows = []
    for bracket, g in match[match.mechanism == mech].groupby("bracket"):
        v = g[g.match_valid.astype(bool)]
        cm = cluster_means(v.assign(dd=v.d.astype(float)), "dd")
        est, ci95, ci90 = pooled_effect(cm, "dd")
        rows.append({"mechanism": mech, "bracket": bracket, "role": "primary" if bracket == "primary_conservative" else "sensitivity (no claims)",
                     "valid": int(len(v)), "invalid": int(len(g) - len(v)), "discordant": int((v.d != 0).sum()), "delta_pts": 100 * est,
                     "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "p_one_sided": signflip_one_sided(cm, "dd"), "status": "dev diagnostic (not confirmatory)"})
    return rows


def analyse(d: pd.DataFrame) -> dict:
    cells = sorted(d.widths.dropna().unique())
    clusters = d[d.row_type == "final"][["widths", "phase_id"]].drop_duplicates()
    rows = d3_table(d[d.row_type == "d3"], clusters)
    dec = d3_decisions(rows, cells)
    res = {"label": LABEL, "D3": {"rows": rows, "decisions": dec,
                                  "ci_spec": "phase-cluster bootstrap, all replicates kept, percentile two-sided 95%, 5000 resamples (implementation specification, D-038)"},
           "trackB": trackb_table(d[d.row_type == "trackB"])}
    m = d[d.row_type == "match"]
    ta = {}
    if dec["bridge"]["null_satisfied"]:
        ta["bridge"] = "not evaluated: D3 null rule satisfied in both cells (Track A records a null result for bridge)"
    else:
        ta["bridge"] = tracka_table(m, "bridge")
    if dec["ext"]["null_satisfied"]:
        ta["ext"] = "not evaluated: D3 null rule satisfied in both cells (Track A records a null result for ext)"
    else:
        ta["ext"] = "WITHHELD: ext D3 null not satisfied; an ext full Track-A dev comparison was not pre-specified (decision required)"
    res["trackA"] = ta
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    res = analyse(d)
    res["run"] = run.relative_to(REPO_ROOT).as_posix()
    out = REPO_ROOT / "research" / "analysis" / "tables" / "blao_dev_summary.json"
    out.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
