"""D1-R Gauss-Legendre validation (DECISIONS D-052, amendment 2). EXPLORATORY, analysis-only.

On a fixed sample of shards (4 per register, evenly spaced over the sorted shard ids), replays the frozen E1 run exactly
as d1r_refine does (same hooks, same checks). For every trial and both paths it then computes each candidate cell's
likelihood mass by Gauss-Legendre quadrature with N nodes on the cell [c - 1/2, c + 1/2] / 2^n, evaluating the ideal
likelihood directly at non-dyadic phases (float64; LOG_FLOOR as frozen). It records the GL winner for each N and the mid-
and grid-rule winners at every D-052 level, for comparison.

    python -m research.analysis.scripts.d1r_gl_check --max-workers 4
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from research.analysis.scripts import d1_replay as R1
from research.analysis.scripts import d1r_refine as RR
from research.awqpe.decode.likelihood import LOG_FLOOR
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "d1r_gl_check_EXPLORATORY.json"
NODES = (32, 64, 128)


def gl_winner(blocks, cands: np.ndarray, n: int, N: int) -> int:
    x, w = np.polynomial.legendre.leggauss(N)
    phi = (cands[:, None] + 0.5 * x[None, :]) / float(1 << n)  # cell c spans (c - 1/2, c + 1/2) / 2^n
    phi = np.mod(phi, 1.0)
    ll = np.zeros(phi.shape)
    for spec, c in blocks:
        p = block_probabilities(phi.ravel(), spec.offset, spec.width)
        ll += (np.log(np.maximum(p, LOG_FLOOR)) @ c.astype(float)).reshape(phi.shape)
    m = ll.max(axis=1)
    lm = m + np.log((np.exp(ll - m[:, None]) * w[None, :]).sum(axis=1))
    return int(cands[int(np.argmax(lm))])


def check_shard(cfg, spec):
    rows, cap = RR._hooked_replay(cfg, spec)
    chk = R1.check_against_frozen(rows, spec["shard_id"])
    if chk["status"] != "PASS":
        return {"shard_id": spec["shard_id"], "status": "FAIL"}
    ctx, F, snaps = cap["ctx"], cap["F"], cap["snaps"]
    n, T, Btot = int(sum(spec["widths"])), ctx.T, ctx.Btot
    e = rows[rows.eps == "0.9"].sort_values("trial")
    kF = np.maximum(e.k_F.to_numpy(), 0)
    gpS = RR.GridPosterior(n, T, ctx.refine)
    for b in range(Btot):
        gpS.add_counts(ctx.specs[b], np.stack([snaps[kF[t]][b][t] for t in range(T)]))
    masses = {"F": R1.cell_mass(F.gp.loglik, n, ctx.refine), "S": R1.cell_mass(gpS.loglik, n, ctx.refine)}
    counts = {"F": lambda t: [F.counts[b][t] for b in range(Btot)], "S": lambda t: [snaps[kF[t]][b][t] for b in range(Btot)]}
    recs = []
    for path in ("F", "S"):
        for t in range(T):
            cands = RR.candidates(masses[path][t])
            blocks = [(ctx.specs[b], c) for b, c in enumerate(counts[path](t)) if c.sum() > 0]
            r = {"shard_id": spec["shard_id"], "n": n, "path": path, "trial": t, "stratum": e.stratum.iloc[t]}
            for N in NODES:
                r[f"gl{N}"] = gl_winner(blocks, cands, n, N)
            for Rv in RR.LEVELS[n]:
                for rule in ("grid", "mid"):
                    r[f"R{Rv}_{rule}"] = RR.refined_winner(blocks, cands, n, Rv, rule)
            recs.append(r)
    return {"shard_id": spec["shard_id"], "status": "PASS", "rows": recs}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-workers", type=int, default=4)
    args = ap.parse_args()
    cfg, _ = R1.frozen_config()
    specs = R1.D.shards(cfg)
    chosen = []
    for w in sorted({s["shard_id"].split("_c")[0] for s in specs}):
        group = sorted((s for s in specs if s["shard_id"].startswith(w + "_c")), key=lambda s: s["shard_id"])
        chosen += [group[i] for i in np.linspace(0, len(group) - 1, 4).round().astype(int)]
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        res = list(ex.map(check_shard, [cfg] * len(chosen), chosen))
    if any(r["status"] != "PASS" for r in res):
        raise SystemExit("replay check failed on a sample shard")
    d = pd.DataFrame([row for r in res for row in r["rows"]])
    out = {"design": "docs/DECISIONS.md D-052 amendment 2", "label": "EXPLORATORY validation",
           "shards": [r["shard_id"] for r in res], "by_n": {}}
    for n, g in d.groupby("n"):
        rec = {"trials_x_paths": int(len(g)), "strata": g.stratum.value_counts().to_dict(),
               "gl_self_agreement": {f"gl{a}_vs_gl{b}": float((g[f"gl{a}"] == g[f"gl{b}"]).mean()) for a, b in ((32, 128), (64, 128))},
               "agreement_with_gl128": {c: float((g[c] == g["gl128"]).mean()) for c in g.columns if c.startswith("R")}}
        out["by_n"][f"n{n}"] = rec
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
