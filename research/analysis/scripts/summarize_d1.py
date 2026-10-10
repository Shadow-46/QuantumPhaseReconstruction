"""D1 (DECISIONS D-047) summary: Bayes-optimal (cell-MAP) decoder on the replayed, verified E1 trajectories. EXPLORATORY.

Pre-declared questions, each with an equal-cell-weight estimate and a percentile phase-cluster bootstrap 95% CI
(5,000 resamples, seed 0). There are no p-values and no decision rule.
  Q1  cell-MAP(F-ext) - cell-MAP(shots-only at U >= U(F)): is overlap more decision-informative at equal or greater cost?
  Q2  awqpe_bl(F-ext) - cell-MAP(F-ext): gap between the boundary-local decoder and the Bayes decoder on the same data.
  Q3  cell-MAP(shots-only) - faithful AWQPE(shots-only): loss of faithful decoding on the comparator.
Also reported: model-based expected success E[max_c pi(c|data)] under the uniform prior, and the same quantities for G-ext
and per stratum (descriptive).

    python -m research.analysis.scripts.summarize_d1 --run research/results/d1_replay_e1/<run_id>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "d1_decoder_ceiling_EXPLORATORY.json"


def cell_weighted(d: pd.DataFrame, a: str, b: str | None) -> dict:
    """Equal-cell-weight mean of per-cluster means of (a - b) (or of a), with a cluster bootstrap within cells."""
    per_cell, boots = [], []
    rng = np.random.default_rng(0)
    for _, g in d.groupby("widths"):
        x = g[a].astype(float) - (g[b].astype(float) if b else 0.0)
        cm = x.groupby(g["phase_id"]).mean().to_numpy()
        per_cell.append(cm.mean())
        boots.append(cm[rng.integers(0, len(cm), (5000, len(cm)))].mean(axis=1))
    est = float(np.mean(per_cell))
    lo, hi = np.quantile(np.mean(boots, axis=0), [0.025, 0.975])
    return {"est_pts": 100 * est, "ci95_pts": [100 * float(lo), 100 * float(hi)], "per_cell_pts": [100 * float(v) for v in per_cell]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if man["shards_passed"] != man["shards_requested"]:
        raise SystemExit(f"REFUSED: {man['shards_requested'] - man['shards_passed']} shards failed replay; see manifest")
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    refine = json.loads((REPO_ROOT / man["frozen_run"] / "manifest.json").read_text(encoding="utf-8"))["config"]["likelihood_refine"]

    def nbits(widths: str) -> int:
        return sum(int(w) for w in widths.split("-"))

    out = {"design": "docs/DECISIONS.md D-047", "label": "EXPLORATORY (analysis-only replay of frozen E1); not confirmatory",
           "run": run.relative_to(REPO_ROOT).as_posix(), "shards": man["shards_passed"], "trials": int(d.trial.groupby([d.shard_id, d.eps]).size().sum() // 2),
           "decoder_note": "cell-MAP = argmax posterior cell mass under the uniform prior and the correct ideal model (Bayes-optimal "
                           "for exact-numerator success under that prior only; E1 phases come from enriched strata).", "by_eps": {}}
    for eps, g in d.groupby("eps"):
        v = g[g.match_valid_F]
        rec = {
            "rates": {k: float(v[c].mean()) for k, c in [("bl_F", "bl_exact_F"), ("ext_F", "ext_exact_F"), ("d2_F", "d2_exact_F"),
                                                       ("cellmap_F", "cellmap_exact_F"), ("faithful_shots", "shots_exact_F"),
                                                       ("d2_shots", "d2_shots_exact_F"), ("cellmap_shots", "cellmap_shots_exact_F"),
                                                       ("cellmap_G", "cellmap_exact_G"), ("gext_G", "gext_exact_G")]},
            "expected_success_uniform_prior": {"F": float(v.cellmax_F.mean()), "shots": float(v.cellmax_shots_F.mean()), "G": float(v.cellmax_G.mean())},
            "Q1_cellmapF_minus_cellmapShots": cell_weighted(v, "cellmap_exact_F", "cellmap_shots_exact_F"),
            "Q2_bl_minus_cellmapF": cell_weighted(v, "bl_exact_F", "cellmap_exact_F"),
            "Q3_cellmapShots_minus_faithfulShots": cell_weighted(v, "cellmap_shots_exact_F", "shots_exact_F"),
            "check_E1_delta_reproduced": cell_weighted(v, "bl_exact_F", "shots_exact_F"),
            "bl_minus_cellmapShots": cell_weighted(v, "bl_exact_F", "cellmap_shots_exact_F"),
            "d2_minus_cellmap_F": cell_weighted(v, "d2_exact_F", "cellmap_exact_F"),
            "by_stratum": {s: {"Q1": cell_weighted(gs, "cellmap_exact_F", "cellmap_shots_exact_F")["est_pts"],
                               "Q2": cell_weighted(gs, "bl_exact_F", "cellmap_exact_F")["est_pts"],
                               "bl_minus_faithful": cell_weighted(gs, "bl_exact_F", "shots_exact_F")["est_pts"]}
                           for s, gs in v.groupby("stratum")},
            # Added after the full run (descriptive): grid cell masses are a quadrature with 2^refine points per cell,
            # so how close cell-MAP is to the continuous-prior ceiling depends on the register. Per-cell estimates show
            # where the ceiling reading holds.
            "by_cell": {f"n{nbits(c)}": {"likelihood_refine": int(refine[str(nbits(c))]),
                                         "Q1": cell_weighted(gc, "cellmap_exact_F", "cellmap_shots_exact_F"),
                                         "Q2": cell_weighted(gc, "bl_exact_F", "cellmap_exact_F"),
                                         "Q2_S4_pts": cell_weighted(gc[gc.stratum == "S4_uniform"], "bl_exact_F", "cellmap_exact_F")["est_pts"]}
                        for c, gc in v.groupby("widths")}}
        out["by_eps"][eps] = rec
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for eps, r in out["by_eps"].items():
        print(eps, {k: round(x, 4) for k, x in r["rates"].items()})
        for q in ("Q1_cellmapF_minus_cellmapShots", "Q2_bl_minus_cellmapF", "Q3_cellmapShots_minus_faithfulShots", "check_E1_delta_reproduced"):
            print("  ", q, round(r[q]["est_pts"], 2), [round(x, 2) for x in r[q]["ci95_pts"]])
        print("   strata", {s: {k: round(x, 1) for k, x in t.items()} for s, t in r["by_stratum"].items()})


if __name__ == "__main__":
    main()
