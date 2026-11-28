"""D-069 Part Q analysis (DECISIONS D-069 Part Q). Written and committed before any D-069 Part Q data.

Family Q (9 two-sided tests, Holm over the nine): per n in {12, 24, 40},
  Q_IQPE = WIN - IQPE (8 shots per bit, majority vote), Q_QPE = WIN - QPE (mode of 8 single-shot runs),
  Q_RPE = WIN - RPE (4 + 4 shots per power); WIN = trellis cell-MAP on [4]^B, 8 shots per chunk. Equal U per trial.
Statistic: equal-weight-strata mean of per-cluster differences in exact-numerator success (one trial per cluster).
Two-sided sign-flip p = min(1, 2 min(p+, p-)), each one-sided p = (b+1)/(N+1), N = 20,000 flips, seed 0.
CI: 95% (and 90%) equal-weight cluster bootstrap, 5,000 resamples.
Decision per test: "WINDOWED BETTER" iff Holm p < 0.05 and est >= +1 pt; "BASELINE BETTER" iff Holm p < 0.05 and
est <= -1 pt; otherwise "EQUIVALENT" iff the 90% interval lies within [-1, +1] pt (two one-sided tests at 5%), else
"INCONCLUSIVE". Descriptive: success rates of every arm, faithful AWQPE on the WIN data, single-shot textbook QPE.

    python -m research.analysis.scripts.summarize_d069q --run research/results/d069q/<run_id> [--pilot]
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_d063 import boot90
from research.analysis.scripts.summarize_stage2 import boot
from research.analysis.scripts.summarize_stage3 import holm, sign_flip_p

REPO = Path(__file__).resolve().parents[3]
TABLES = REPO / "research" / "analysis" / "tables"
MARGIN, ALPHA = 1.0, 0.05
TESTS = [("Q_IQPE", "ok_IQPE_mv"), ("Q_QPE", "ok_QPE_mode"), ("Q_RPE", "ok_RPE")]


def decide(est, p_holm, ci90):
    if p_holm < ALPHA and est >= MARGIN:
        return "WINDOWED BETTER"
    if p_holm < ALPHA and est <= -MARGIN:
        return "BASELINE BETTER"
    if ci90[0] > -MARGIN and ci90[1] < MARGIN:
        return "EQUIVALENT"
    return "INCONCLUSIVE"


def primary(df):
    rows = []
    for n, d in df.groupby("n"):
        s = d.stratum.to_numpy()
        for name, col in TESTS:
            x = d.ok_WIN_trellis.astype(float).to_numpy() - d[col].astype(float).to_numpy()
            T, p_plus = sign_flip_p(x, s)
            _, p_minus = sign_flip_p(-x, s)
            ci = boot(x, s)
            rows.append({"family": "Q", "test": name, "n": int(n), "clusters": int(len(d)), "est_pts": 100 * T,
                         "ci95_pts": ci["ci95_pts"], "ci90_pts": boot90(x, s), "p_two_sided": min(1.0, 2 * min(p_plus, p_minus))})
    adj = holm([r["p_two_sided"] for r in rows])
    for r, a in zip(rows, adj):
        r["p_holm"] = float(a)
        r["decision"] = decide(r["est_pts"], r["p_holm"], r["ci90_pts"])
    return rows


def descriptive(df):
    out = {}
    for n, d in df.groupby("n"):
        s = d.stratum.to_numpy()
        cols = [c for c in d.columns if c.startswith("ok_")]
        out[f"n{n}"] = {"trials": int(len(d)),
                        "success_equal_weight": {c: boot(d[c].astype(float).to_numpy(), s)["est_pts"] / 100 for c in cols},
                        "success_uniform_stratum": {c: float(d.loc[d.stratum == "S4_uniform", c].astype(float).mean()) for c in cols},
                        "median_sec_WIN_per_trial": float((d.sec_WIN / d.groupby("shard_id").trial.transform("count")).median())}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--pilot", action="store_true")
    a = ap.parse_args(argv)
    run = Path(a.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    res = {"label": "PILOT (dev; not a result)" if a.pilot else "CONFIRMATORY (D-069 Part Q)", "design": "docs/DECISIONS.md D-069 Part Q",
           "date": str(date.today()), "run_id": man["run_id"], "split": man["split"], "config_hash": man["config_hash"],
           "trials": int(len(df)), "primary": primary(df), "descriptive": descriptive(df)}
    name = "d069q_PILOT.json" if a.pilot else "d069q_Q_CONFIRMATORY.json"
    (TABLES / name).write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    for r in res["primary"]:
        print(f"{r['test']:7s} n={r['n']:2d}  {r['est_pts']:+7.2f} [{r['ci95_pts'][0]:+.2f}, {r['ci95_pts'][1]:+.2f}]  Holm p={r['p_holm']:.2g}  {r['decision']}")
    print(json.dumps(res["descriptive"], indent=1))


if __name__ == "__main__":
    main()
