"""BLAO dev diagnostics D4 and D6 (docs/BLAO_DESIGN.md r3.1 §8 C). DEV, descriptive only; never falsification.

D4  overlap budget exhaustion rate (n_overlap_batches >= A) and per-boundary overlap-U composition, per arm x cell.
D6  Track-B rescues R and harms H (B1, F-ext) by boundary and by stratum, and the frequency of the V2 finite-shot
    discrepancy set (awqpe_ext substitutes at a boundary where awqpe_bl does not). A rescue/harm trial is attributed
    to every boundary at which the two decoders' substitution decisions differ. V7's analytic harm map is in
    docs/BLAO_VALIDATION.md and is not recomputed here.
Trials are keyed globally (D-040). Reads the frozen shards only; refuses to overwrite outputs.

    python -m research.analysis.scripts.summarize_blao_dev_diagnostics --run research/results/blao_dev/20261004T104509Z
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from research.analysis.scripts.summarize_blao_dev import TRIAL_KEY, check_trial_key_invariant
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables"
STATUS = "DEV / descriptive diagnostic (r3.1 §8 C); not evidence"


def d4(d: pd.DataFrame, A: int) -> pd.DataFrame:
    f = d[d.row_type == "final"]
    a = d[d.row_type == "action"]
    rows = []
    for (w, arm), g in f.groupby(["widths", "arm"]):
        aa = a[(a.widths == w) & (a.arm == arm)]
        tot_u = float(g.u_queries.sum())
        row = {"cell": w, "arm": arm, "trials": int(len(g)), "budget_exhausted_rate": float((g.n_overlap_batches >= A).mean()),
               "mean_overlap_batches": float(g.n_overlap_batches.mean()), "overlap_u_share": float(g.overlap_u.sum()) / tot_u}
        for j, gb in aa.groupby("boundary"):
            row[f"overlap_u_share_b{int(j)}"] = float(gb.u_batch.sum()) / tot_u
            row[f"overlap_batches_b{int(j)}_per_trial"] = float(len(gb)) / len(g)
        rows.append(row)
    return pd.DataFrame(rows)


def d6(tb: pd.DataFrame):
    bnds = sorted(int(c.split("_b")[1]) for c in tb.columns if c.startswith("bl_subst_b"))
    by_b, by_s, v2 = [], [], []
    for (eps, w), g in tb.groupby(["eps", "widths"]):
        for j in bnds:
            bl, ex = g[f"bl_subst_b{j}"], g[f"ext_subst_b{j}"]
            ok = bl.notna()
            if not ok.any():
                continue
            blb, exb = bl[ok].astype(bool), ex[ok].astype(bool)
            differ = blb != exb
            gg = g[ok]
            by_b.append({"eps": eps, "cell": w, "boundary": j, "trials": int(ok.sum()),
                         "rescue_trials_attributed": int((gg.rescue.astype(bool) & differ).sum()),
                         "harm_trials_attributed": int((gg.harm.astype(bool) & differ).sum()),
                         "bl_substitutes": int(blb.sum()), "ext_substitutes": int(exb.sum())})
            v2.append({"eps": eps, "cell": w, "boundary": j, "trials": int(ok.sum()),
                       "ext_substitutes_bl_does_not": int((exb & ~blb).sum()), "rate_ext_not_bl": float((exb & ~blb).mean()),
                       "bl_substitutes_ext_does_not": int((blb & ~exb).sum()), "rate_bl_not_ext": float((blb & ~exb).mean())})
        for s, gs in g.groupby("stratum"):
            by_s.append({"eps": eps, "cell": w, "stratum": s, "trials": int(len(gs)), "rescue": int(gs.rescue.sum()), "harm": int(gs.harm.sum()),
                         "delta_pts_trial_level": 100.0 * (gs.rescue.astype(int) - gs.harm.astype(int)).mean()})
    return pd.DataFrame(by_b), pd.DataFrame(by_s), pd.DataFrame(v2)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    names = ["blao_dev_D4_overlap_budget.csv", "blao_dev_D6_by_boundary.csv", "blao_dev_D6_by_stratum.csv", "blao_dev_D6_v2_discrepancy.csv"]
    for n in names:
        if (OUT / n).exists():
            raise SystemExit(f"REFUSED: {n} exists; outputs are never overwritten")
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    check_trial_key_invariant(d)
    tb = d[(d.row_type == "trackB") & (d.arm == "F-ext")]
    if tb.duplicated(TRIAL_KEY + ["eps"]).any():
        raise SystemExit("duplicate Track-B trial keys")
    A = int(d.A.dropna().iloc[0])
    tag = run.relative_to(REPO_ROOT).as_posix()
    tables = [d4(d, A), *d6(tb)]
    for n, t in zip(names, tables):
        t.assign(run=tag, status=STATUS).to_csv(OUT / n, index=False)
        print(f"== {n}\n{t.to_string(index=False)}\n")


if __name__ == "__main__":
    main()
