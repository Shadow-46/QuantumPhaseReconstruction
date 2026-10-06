"""E1 frozen analysis (DECISIONS D-044). Single look, run once on the complete frozen E1 run.

Primary (per eps in {0.9, eps_safe}; Holm over the two):
  Delta_E = P(awqpe_bl exact on F-ext) - P(faithful AWQPE exact on the shots-only path at U >= U(F-ext)),
  exact-numerator success; per-trial D = bl_exact_F - shots_exact_F on trials with a valid upper-bracket match
  (invalid matches excluded and counted, pre-specified). Mean over cells (equal weight) of the mean over phase
  clusters (cluster = widths + phase_id, all 3 replicates) of the per-cluster mean D.
  CI: phase-cluster percentile bootstrap within cells, 5,000 resamples (seed 0), 95% and 90%.
  Test: one-sided sign-flip of cluster means within cells, 20,000 random flips (seed 1); p = (b + 1) / (N + 1),
  b = number of flips with statistic >= observed. Never reported as 0.
  Decision (delta_E = 1 pp, fixed before data): PASS iff Holm p < 0.05 and Delta_E >= 1 pp;
  FAIL iff Delta_E <= 0 or 90% upper bound < 1 pp; otherwise INCONCLUSIVE.
Descriptive only (no confirmatory status): exact success of every arm/decoder, per-cell and per-stratum results,
rescue/harm counts vs the shots-only path, U ratios, G-ext (gated) vs its own shots-only match, and D2 on every arm.

    python -m research.analysis.scripts.summarize_blao_e1 --run research/results/blao_e1/<run_id> --output blao_e1_confirmatory_D044.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_blao_pilot import cluster_means, holm, pooled_effect
from research.awqpe.runner.core import REPO_ROOT

E1_EXPERIMENT_ID, E1_SPLIT, E1_MASTER_SEED, E1_CONFIG_HASH = "blao_e1", "test", 20261013, "0ae998392538c646"
E1_SHARDS, E1_TRIALS, E1_EPS, DELTA_E, N_PERM = 1086, 39090, ("0.9", "eps_safe"), 0.01, 20000
TRIAL_KEY = ["widths", "shard_id", "trial", "phase_id", "replicate_id"]
LABEL = "BLAO E1 CONFIRMATORY (D-044): overlap + awqpe_bl vs equal-or-greater-U shots-only faithful AWQPE; single look"


def signflip_count(cm: pd.DataFrame, value: str, N: int = N_PERM, seed: int = 1) -> int:
    """Number b of random within-cell sign flips whose equal-cell-weight statistic >= the observed one. The draws are
    identical to summarize_blao_pilot.signflip_one_sided (which returns b / N)."""
    rng = np.random.default_rng(seed)
    cells = [g[value].to_numpy(float) for _, g in cm.groupby("widths")]
    obs = np.mean([c.mean() for c in cells])
    perm = np.mean([(rng.choice([-1.0, 1.0], size=(N, len(c))) * c).mean(axis=1) for c in cells], axis=0)
    return int((perm >= obs - 1e-15).sum())


def e1_decision(est: float, ci90: tuple, p_holm: float, delta: float = DELTA_E) -> str:
    if p_holm < 0.05 and est >= delta:
        return "PASS"
    if est <= 0 or ci90[1] < delta:
        return "FAIL"
    return "INCONCLUSIVE"


def check_e1_run(manifest: dict, n_shard_files: int) -> None:
    cfg, problems = manifest.get("config", {}), []
    if manifest.get("experiment_id") != E1_EXPERIMENT_ID:
        problems.append(f"experiment_id {manifest.get('experiment_id')!r} != {E1_EXPERIMENT_ID!r}")
    if cfg.get("split") != E1_SPLIT or int(cfg.get("master_seed", -1)) != E1_MASTER_SEED:
        problems.append("split/master_seed differ from the frozen E1 pool")
    if manifest.get("config_hash") != E1_CONFIG_HASH:
        problems.append(f"config_hash {manifest.get('config_hash')} != frozen {E1_CONFIG_HASH}")
    states = list(manifest.get("shards", {}).values())
    if len(states) != E1_SHARDS or any(s != "done" for s in states) or n_shard_files != E1_SHARDS:
        problems.append(f"run incomplete: {states.count('done')}/{E1_SHARDS} done, {n_shard_files} shard files")
    ver = manifest.get("preflight", {}).get("verification_shards", [])
    if len(ver) != 2 or any(v.get("status") != "PASS" for v in ver):
        problems.append("pre-launch full frozen-path verification not recorded as PASS for both cells")
    if problems:
        raise SystemExit("REFUSED (E1): " + "; ".join(problems))


def _rate(s: pd.Series) -> float:
    return float(s.astype(float).mean())


def descriptive(g: pd.DataFrame) -> dict:
    v = g[g.match_valid_F.astype(bool)]
    vg = g[g.match_valid_G.astype(bool)]
    bl, sh = v.bl_exact_F.astype(bool), v.shots_exact_F.astype(bool)
    return {"trials": int(len(g)), "valid_F": int(len(v)), "invalid_F": int(len(g) - len(v)), "invalid_G": int(len(g) - len(vg)),
            "p_bl_F": _rate(v.bl_exact_F), "p_shots_F": _rate(v.shots_exact_F), "p_ext_F": _rate(v.ext_exact_F),
            "p_gext_G": _rate(vg.gext_exact_G), "p_shots_G": _rate(vg.shots_exact_G),
            "p_d2_F": _rate(v.d2_exact_F), "p_d2_shots_F": _rate(v.d2_shots_exact_F), "p_d2_G": _rate(vg.d2_exact_G), "p_d2_shots_G": _rate(vg.d2_shots_exact_G),
            "rescue_vs_shots": int((bl & ~sh).sum()), "harm_vs_shots": int((~bl & sh).sum()),
            "mean_u_ratio_shots_over_F": float((v.u_shots_F / v.u_F).mean()), "mean_u_ratio_shots_over_G": float((vg.u_shots_G / vg.u_G).mean())}


def analyse_e1(d: pd.DataFrame) -> dict:
    e = d[d.row_type == "e1"]
    for eps in E1_EPS:
        g = e[e.eps == eps]
        if len(g) != E1_TRIALS or g.duplicated(TRIAL_KEY).any() or g[TRIAL_KEY].isna().any().any():
            raise SystemExit(f"REFUSED: eps {eps}: {len(g)} rows / duplicate or missing trial keys (expected {E1_TRIALS} unique)")
    if not e.crn_ok.astype(bool).all():
        raise SystemExit("REFUSED: CRN flag false in some rows")
    rows, pv = [], {}
    for eps in E1_EPS:
        g = e[e.eps == eps]
        v = g[g.match_valid_F.astype(bool)].assign(D=lambda x: x.bl_exact_F.astype(int) - x.shots_exact_F.astype(int))
        cm = cluster_means(v, "D")
        est, ci95, ci90 = pooled_effect(cm, "D")
        b = signflip_count(cm, "D")
        p = (b + 1) / (N_PERM + 1)
        pv[eps] = p
        rows.append({"eps": eps, "delta_E_pts": 100 * est, "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "signflip_b": b, "signflip_N": N_PERM, "p_one_sided": p, "_est": est, "_ci90": ci90,
                     "overall_descriptive": descriptive(g),
                     "cells_descriptive": {w: {**descriptive(gw), "delta_E_pts_cluster": 100 * float(cm[cm.widths == w].D.mean())} for w, gw in g.groupby("widths")},
                     "strata_descriptive": {s: descriptive(gs) for s, gs in g.groupby("stratum")}})
    adj = holm(pv)
    for r in rows:
        r["p_holm"] = adj[r["eps"]]
        r["decision"] = e1_decision(r.pop("_est"), r.pop("_ci90"), r["p_holm"])
    return {"label": LABEL, "family": "E1: {eps 0.9, eps_safe}, Holm m = 2", "delta_E": DELTA_E,
            "decision_rule": "PASS iff Holm p < 0.05 and Delta_E >= 1 pp; FAIL iff Delta_E <= 0 or 90% UB < 1 pp; else INCONCLUSIVE",
            "bootstrap": "phase-cluster percentile, equal cell weight, 5,000 resamples (seed 0); 95% and 90%",
            "test": "one-sided sign-flip within cells, 20,000 random flips (seed 1); p = (b+1)/(N+1)",
            "invalid_match_rule": "trials whose upper-bracket shots-only match is unreachable are excluded from the primary and counted",
            "E1": rows, "descriptive_only": ["overall_descriptive", "cells_descriptive", "strata_descriptive"]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--output", required=True, help="file name under research/analysis/tables/")
    args = ap.parse_args()
    run = Path(args.run).resolve()
    out = REPO_ROOT / "research" / "analysis" / "tables" / args.output
    if out.exists():
        raise SystemExit(f"REFUSED: {out.name} exists; outputs are never overwritten")
    files = sorted((run / "shards").glob("*.parquet"))
    check_e1_run(json.loads((run / "manifest.json").read_text(encoding="utf-8")), len(files))
    res = analyse_e1(pd.concat([pd.read_parquet(f) for f in files], ignore_index=True))
    res["run"] = run.relative_to(REPO_ROOT).as_posix()
    out.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
