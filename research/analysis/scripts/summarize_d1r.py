"""D1-R (DECISIONS D-052) summary: convergence of quadrature-refined cell-MAP and Q1/Q2 per register. EXPLORATORY.

Per register n and level R (grid and mid rules), on trials with a valid shots-path match (as in D1):
  rates      cell-MAP exact success on F-ext and on the shots path, and awqpe_bl at eps 0.9 / eps_safe;
  agreement  share of trials where the grid and mid rules choose the same cell (F and shots paths);
  Q1(R)      cell-MAP(F-ext) - cell-MAP(shots); Q2(R) awqpe_bl - cell-MAP(F-ext); phase-cluster bootstrap 95% CI
             (5,000 resamples, seed 0); Q2 also on stratum S4 (uniform phases).
Converged level (pre-declared, D-052): the smallest R with grid/mid agreement >= 99.9% on both paths and a change in
success of < 0.05 points to the next level, for both rules and both paths. Without such a level nothing is called a
ceiling.

    python -m research.analysis.scripts.summarize_d1r --run research/results/d1r_refine_e1/<run_id>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "d1r_ceiling_convergence_EXPLORATORY.json"
AGREE, DRATE = 0.999, 0.05  # D-052 criterion: agreement share; success change in points


def boot(x: pd.Series, clusters: pd.Series) -> dict:
    cm = x.astype(float).groupby(clusters).mean().to_numpy()
    rng = np.random.default_rng(0)
    bt = cm[rng.integers(0, len(cm), (5000, len(cm)))].mean(axis=1)
    lo, hi = np.quantile(bt, [0.025, 0.975])
    return {"est_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)], "clusters": int(len(cm))}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if man["shards_passed"] != man["shards_requested"]:
        raise SystemExit("REFUSED: some shards failed replay or D1 reproduction; see manifest")
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    out = {"design": "docs/DECISIONS.md D-052", "label": "EXPLORATORY (analysis-only quadrature refinement on replayed frozen E1)",
           "run": run.relative_to(REPO_ROOT).as_posix(), "shards": man["shards_passed"],
           "criterion": {"agreement_min": AGREE, "rate_change_max_pts": DRATE},
           "runtime": {"wall_seconds": man["wall_seconds"], "cpu_seconds_sum_of_shards": man["cpu_seconds_sum_of_shards"],
                       "workers": man["workers"], "peak_mem_mb_max": man["peak_mem_mb_max"]},
           "precision": man["precision"], "candidate_rule": man["candidate_rule"], "by_n": {}}
    for n, g in d.groupby("n"):
        v = g[g.match_valid_F].copy()
        cl = v.phase_id
        levels = sorted({int(c.split("_R")[1].split("_")[0]) for c in v.columns
                         if c.startswith("F_ok_R") and v[c].notna().all()})  # registers have different level sets
        lev = {}
        for R in levels:
            row = {"agree_F": float((v[f"F_win_R{R}_grid"] == v[f"F_win_R{R}_mid"]).mean()),
                   "agree_S": float((v[f"S_win_R{R}_grid"] == v[f"S_win_R{R}_mid"]).mean())}
            for rule in ("grid", "mid"):
                row[f"cellF_{rule}"] = float(v[f"F_ok_R{R}_{rule}"].mean())
                row[f"cellS_{rule}"] = float(v[f"S_ok_R{R}_{rule}"].mean())
            lev[R] = row
        conv = None
        for i, R in enumerate(levels[:-1]):
            nxt = lev[levels[i + 1]]
            ok_agree = lev[R]["agree_F"] >= AGREE and lev[R]["agree_S"] >= AGREE
            ok_rate = all(abs(100 * (lev[R][k] - nxt[k])) < DRATE for k in ("cellF_grid", "cellF_mid", "cellS_grid", "cellS_mid"))
            if ok_agree and ok_rate:
                conv = R
                break
        top = levels[-1]
        changes = {p: int(np.any([(v[f"{p}_win_R{R}_mid"] != v[f"{p}_win_R{top}_mid"]).to_numpy() for R in levels], axis=0).sum())
                   for p in ("F", "S")}  # trials whose mid-rule cell differs from the finest level at any level
        rec = {"refine_frozen": int(g.refine_frozen.iloc[0]), "levels": {str(R): lev[R] for R in levels},
               "mid_winner_changes": changes,
               "converged_level": conv, "trials_valid": int(len(v)),
               "bl_rate": {"0.9": float(v["bl_exact_F_0.9"].mean()), "eps_safe": float(v["bl_exact_F_eps_safe"].mean())},
               "faithful_shots_rate_0.9": float(v["shots_exact_F_0.9"].mean()),
               "candidate_rank_max": {"F": int(v[f"F_rank_frozen_of_R{levels[-1]}_grid"].max()),
                                      "S": int(v[f"S_rank_frozen_of_R{levels[-1]}_grid"].max())},
               "ncand_max": {"F": int(v.F_ncand.max()), "S": int(v.S_ncand.max())}, "Q": {}}
        for R in levels:
            q = {"Q1_mid": boot(v[f"F_ok_R{R}_mid"].astype(float) - v[f"S_ok_R{R}_mid"].astype(float), cl),
                 "Q1_grid": boot(v[f"F_ok_R{R}_grid"].astype(float) - v[f"S_ok_R{R}_grid"].astype(float), cl)}
            for e in ("0.9", "eps_safe"):
                q[f"Q2_mid_{e}"] = boot(v[f"bl_exact_F_{e}"].astype(float) - v[f"F_ok_R{R}_mid"].astype(float), cl)
                # added after the full run (descriptive): awqpe_bl on F-ext against the Bayes decoder on the shots path
                q[f"Q4_bl_minus_cellS_mid_{e}"] = boot(v[f"bl_exact_F_{e}"].astype(float) - v[f"S_ok_R{R}_mid"].astype(float), cl)
            s4 = v.stratum == "S4_uniform"
            q["Q2_mid_0.9_S4_pts"] = 100 * float((v[s4]["bl_exact_F_0.9"].astype(float) - v[s4][f"F_ok_R{R}_mid"].astype(float)).mean())
            q["Q1_mid_S4_pts"] = 100 * float((v[s4][f"F_ok_R{R}_mid"].astype(float) - v[s4][f"S_ok_R{R}_mid"].astype(float)).mean())
            rec["Q"][str(R)] = q
        out["by_n"][f"n{n}"] = rec
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for c, r in out["by_n"].items():
        print(c, "converged at R =", r["converged_level"], "rank max", r["candidate_rank_max"], "bl", {k: round(x, 4) for k, x in r["bl_rate"].items()})
        for R, L in r["levels"].items():
            q = r["Q"][R]
            print(f"  R{R:>2} agreeF {L['agree_F']:.4f} agreeS {L['agree_S']:.4f} cellF g/m {L['cellF_grid']:.4f}/{L['cellF_mid']:.4f} "
                  f"cellS g/m {L['cellS_grid']:.4f}/{L['cellS_mid']:.4f}  Q1mid {q['Q1_mid']['est_pts']:+.2f} {[round(x, 2) for x in q['Q1_mid']['ci95_pts']]}"
                  f"  Q2mid0.9 {q['Q2_mid_0.9']['est_pts']:+.2f} {[round(x, 2) for x in q['Q2_mid_0.9']['ci95_pts']]}")


if __name__ == "__main__":
    main()
