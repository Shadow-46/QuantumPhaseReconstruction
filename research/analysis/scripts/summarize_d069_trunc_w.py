"""D-069 Part W summary (VALIDATION): agreement of the trellis at D = 16 and D = 20 on Test 2's width cells
(regenerated D-063 family W records). Refuses to summarise a run with any failed shard (replay gate).

    python -m research.analysis.scripts.summarize_d069_trunc_w --run research/results/d069_trunc_w/<run_id>
"""

from __future__ import annotations

import argparse
import json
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
    if man["failures"] or man["shards_pass"] != man["shards_total"] or "PILOT" in man["label"]:
        raise SystemExit("REFUSED: pilot run or failed shards (replay gate); nothing summarised")
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "d20").glob("*.parquet"))], ignore_index=True)
    out = {"label": "VALIDATION (D-069 Part W; re-decode of the D-063 family W held-out pool)",
           "design": "docs/DECISIONS.md D-069 Part W", "run_id": man["run_id"], "git_commit": man["git_commit"],
           "trials": int(len(df)), "replay_gate": "all shards identical to D-063 run 20261025T065202Z at D = 16",
           "by_cell": {}}
    for (m, n), d in df.groupby(["m", "n"]):
        s, best = d.stratum.to_numpy(), d.best.to_numpy()
        row = {"m": int(m), "n": int(n), "trials": int(len(d))}
        for arm in ("EXT", "RR"):
            a16, a20 = d[f"{arm}_D16"].to_numpy(), d[f"{arm}_D20"].to_numpy()
            ok16, ok20 = (a16 == best).astype(float), (a20 == best).astype(float)
            row[arm] = {"agree": float((a16 == a20).mean()), "disagree_trials": int((a16 != a20).sum()),
                        "success_D16": boot(ok16, s)["est_pts"] / 100, "success_D20": boot(ok20, s)["est_pts"] / 100,
                        "D20_minus_D16": boot(ok20 - ok16, s)}
        out["by_cell"][f"m{int(m)}_n{int(n)}"] = row
    (REPO / "research/analysis/tables/d069_trunc_w_VALID.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
