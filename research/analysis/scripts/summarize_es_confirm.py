"""ES1 confirmatory analysis (DECISIONS D-049). Run once, on the frozen run only.

Primary family: 4 tests (n in {12, 32} x eps in {0.9, eps_safe}), Holm over the 4.
  Delta = mean over phase clusters of [mean awqpe_bl exact (STATIC) - mean faithful exact (SHOTS, upper bracket)].
  CI: percentile cluster bootstrap, 5,000 resamples (seed 0), 95% and 90%.
  Test: one-sided sign-flip of cluster-mean differences, 20,000 random flips (seed 1), p = (b+1)/(N+1).
  Decision: PASS iff Holm p < 0.05 and Delta >= 1 pp; FAIL iff Delta <= 0 or 90% UB < 1 pp; else INCONCLUSIVE.
  Exclusions: only trials whose upper-bracket match is unreachable (counted).
Secondary (descriptive, no tests): lower bracket, S4-only, LOCAL arm, awqpe_ext, U ratios, per stratum.

    python -m research.analysis.scripts.summarize_es_confirm --run research/results/es_confirm/<run_id>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

FROZEN_CONFIG_HASH = "b33d6b4c224cc407"  # research/configs/es_confirm.yaml (D-049); any other run is refused
OUT = REPO_ROOT / "research" / "analysis" / "tables" / "es1_confirmatory_D049.json"
N_BOOT, N_FLIP, DELTA = 5000, 20000, 0.01


def cluster_means(d, a, b):
    g = d.groupby("phase_id")
    return (g[a].mean() - g[b].mean()).to_numpy()


def boot_ci(cm):
    rng = np.random.default_rng(0)
    bt = cm[rng.integers(0, len(cm), (N_BOOT, len(cm)))].mean(axis=1)
    return np.quantile(bt, [0.025, 0.975]), np.quantile(bt, [0.05, 0.95])


def signflip_one_sided(cm):
    rng = np.random.default_rng(1)
    obs = cm.mean()
    stats = (rng.choice([-1.0, 1.0], size=(N_FLIP, len(cm))) * cm).mean(axis=1)
    b = int((stats >= obs - 1e-15).sum())
    return (b + 1) / (N_FLIP + 1), b


def holm(ps: dict) -> dict:
    keys = sorted(ps, key=ps.get)
    out, run, m = {}, 0.0, len(keys)
    for i, k in enumerate(keys):
        run = max(run, min(1.0, (m - i) * ps[k]))
        out[k] = run
    return out


def describe(d, a, b):
    cm = cluster_means(d, a, b)
    (lo, hi), _ = boot_ci(cm)
    return {"delta_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)], "clusters": int(len(cm))}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if man["experiment_id"] != "es_confirm" or man["config"]["split"] != "test" or man["config_hash"] != FROZEN_CONFIG_HASH:
        raise SystemExit("REFUSED: not the frozen ES1 run (experiment id, split or config hash differs)")
    if any(v != "done" for v in man["shards"].values()):
        raise SystemExit("REFUSED: run incomplete")
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    res, ps = {}, {}
    st = d[d.arm == "STATIC"]
    for (w, eps), g in st.groupby(["widths", "eps"]):
        key = f"n{int(g.n.iloc[0])}|{eps}"
        excl = int((~g.valid_up).sum())
        gv = g[g.valid_up]
        cm = cluster_means(gv, "bl_exact", "shots_exact_up")
        (lo, hi), (lo90, hi90) = boot_ci(cm)
        p, b = signflip_one_sided(cm)
        ps[key] = p
        res[key] = {"widths": w, "eps": eps, "trials": int(len(g)), "excluded_unreachable": excl, "clusters": int(len(cm)),
                    "p_bl": float(gv.bl_exact.mean()), "p_shots_upper": float(gv.shots_exact_up.mean()),
                    "delta_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)],
                    "ci90_pts": [100 * float(lo90), 100 * float(hi90)], "signflip_b": b, "signflip_N": N_FLIP, "p_one_sided": p,
                    "u_ratio_upper_mean": float((gv.u_shots_up / gv.u_arm).mean()),
                    "secondary_descriptive": {
                        "lower_bracket": describe(g[g.valid_lo], "bl_exact", "shots_exact_lo"),
                        "S4_uniform_upper": describe(gv[gv.stratum == "S4_uniform"], "bl_exact", "shots_exact_up"),
                        "by_stratum_upper": {s: describe(gs, "bl_exact", "shots_exact_up") for s, gs in gv.groupby("stratum")},
                        "ext_vs_shots_upper": describe(gv, "ext_exact", "shots_exact_up"),
                        "bl_vs_chunk_only": describe(g, "bl_exact", "chunk_faithful_exact")}}
    adj = holm(ps)
    for k, r in res.items():
        r["p_holm"] = adj[k]
        r["decision"] = ("PASS" if (adj[k] < 0.05 and r["delta_pts"] >= 100 * DELTA) else
                         "FAIL" if (r["delta_pts"] <= 0 or r["ci90_pts"][1] < 100 * DELTA) else "INCONCLUSIVE")
    local = {}
    for (w, eps), g in d[d.arm == "LOCAL"].groupby(["widths", "eps"]):
        gv = g[g.valid_up]
        local[f"n{int(g.n.iloc[0])}|{eps}"] = describe(gv, "bl_exact", "shots_exact_up") | {"mean_overlap_batches": float(g.n_ovl.mean())}
    out = {"label": "ES1 confirmatory (D-049)", "run": run.relative_to(REPO_ROOT).as_posix(), "config_hash": man["config_hash"],
           "primary": res, "local_arm_descriptive": local}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for k, r in res.items():
        print(f"{k:14s} Delta {r['delta_pts']:+.2f} [{r['ci95_pts'][0]:+.2f}, {r['ci95_pts'][1]:+.2f}] p={r['p_one_sided']:.2e} "
              f"Holm={r['p_holm']:.2e} {r['decision']}  (bl {r['p_bl']:.3f} vs shots {r['p_shots_upper']:.3f}; excl {r['excluded_unreachable']})")


if __name__ == "__main__":
    main()
