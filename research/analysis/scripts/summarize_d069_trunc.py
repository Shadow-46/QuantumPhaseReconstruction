"""D-069 Part V summary (VALIDATION): agreement of the trellis at D = 16 and D = 20 on regenerated D-061 records.

    python -m research.analysis.scripts.summarize_d069_trunc --run research/results/d069_trunc/<run_id>
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import pandas as pd

from research.analysis.scripts.summarize_stage2 import boot

REPO = Path(__file__).resolve().parents[3]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    a = ap.parse_args(argv)
    run = Path(a.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "d20").glob("*.parquet"))], ignore_index=True)
    out = {"label": "VALIDATION (D-069 Part V; re-decode of the D-061 held-out pool)", "design": "docs/DECISIONS.md D-069",
           "date": str(date.today()), "run_id": man["run_id"], "trials": int(len(df)), "by_n": {}}
    for n, d in df.groupby("n"):
        s = d.stratum.to_numpy()
        row = {"trials": int(len(d))}
        for arm, pre in (("EXT", "EXT"), ("SI", "SI_EXT")):
            a16, a20 = d[f"{pre}_D16"].to_numpy(), d[f"{pre}_D20"].to_numpy()
            ok16, ok20 = (a16 == d.best.to_numpy()).astype(float), (a20 == d.best.to_numpy()).astype(float)
            row[arm] = {"agree": float((a16 == a20).mean()), "disagree_trials": int((a16 != a20).sum()),
                        "success_D16": float(ok16.mean()), "success_D20": float(ok20.mean()), "D20_minus_D16": boot(ok20 - ok16, s)}
        out["by_n"][str(int(n))] = row
    (REPO / "research/analysis/tables/d069_trunc_VALID.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
