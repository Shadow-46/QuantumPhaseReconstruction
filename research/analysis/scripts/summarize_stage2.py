"""Summary of the Stage 2 development run (DECISIONS D-060). DEV ONLY; exploratory; descriptive (no p-values).

Written and committed before the full run. Refuses a run whose config hash differs from the config committed with the
D-060 pre-entry (commit 6216950). Estimands exactly as pre-declared:
  primary   Delta(X, C) = P(trellis | X) - P(trellis | C at the first U >= U(X)), X in {EXT, SH1, SH2, RHO, INF},
            C in {SI (key), RR}; per (m, n, noise), pooled over strata with equal weight and per stratum; U ratio
  secondary decoder gains on identical data; lower bracket; informed fallback use; D = 16 vs D = 20 agreement
  theory    stratum ordering; Delta(EXT, SI) binned by the hardest boundary's |r - 1/2|; EXT vs SH1; jitter; the
            section 4 predicted preference vs the observed gain
  sizing    cluster SDs and clusters needed for a 95% half-width of 0.5 pp (equal-weight strata)
CIs: equal-weight phase-cluster bootstrap (clusters resampled within strata), 5,000 resamples, seed 0.

    python -m research.analysis.scripts.summarize_stage2 --run research/results/overlap_stage2_dev/<run_id>
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "research" / "analysis" / "tables" / "overlap_stage2_DEV.json"
PRE_ENTRY_COMMIT = "6216950"
CONFIG_PATH = "research/overlap/configs/stage2_dev.yaml"
ARMS_X = ("EXT", "SH1", "SH2", "RHO", "INF")
COMPS = ("SI", "RR")
BINS = [0.0, 0.05, 0.10, 0.17, 0.25, 0.35, 0.5000001]
B_RESAMPLES, H = 5000, 0.005


def expected_hash() -> str:
    blob = subprocess.run(["git", "show", f"{PRE_ENTRY_COMMIT}:{CONFIG_PATH}"], cwd=REPO, capture_output=True, check=True).stdout
    return hashlib.sha256(blob.replace(b"\r\n", b"\n")).hexdigest()[:16]


def boot(x: np.ndarray, stratum: np.ndarray, seed: int = 0) -> dict:
    """Equal-weight-strata mean of per-trial values x (one trial per phase cluster) with a cluster bootstrap CI."""
    x = np.asarray(x, dtype=float)
    groups = [x[stratum == s] for s in np.unique(stratum)]
    groups = [g for g in groups if len(g)]
    est = float(np.mean([g.mean() for g in groups]))
    rng = np.random.default_rng(seed)
    bs = np.mean([g[rng.integers(0, len(g), (B_RESAMPLES, len(g)))].mean(axis=1) for g in groups], axis=0)
    lo, hi = np.quantile(bs, [0.025, 0.975])
    sds = [float(g.std(ddof=1)) if len(g) > 1 else float("nan") for g in groups]
    need = float(1.96 ** 2 * np.nansum(np.square(sds)) / (len(groups) * H ** 2))
    return {"est_pts": 100 * est, "ci95_pts": [100 * float(lo), 100 * float(hi)], "clusters": int(sum(len(g) for g in groups)),
            "stratum_sd": sds, "clusters_for_halfwidth_0.5pp": int(np.ceil(need))}


def diff(df, a, b, mask=None):
    m = np.ones(len(df), dtype=bool) if mask is None else mask
    d = df.loc[m]
    return boot(d[a].astype(float).to_numpy() - d[b].astype(float).to_numpy(), d.stratum.to_numpy())


def per_cell(d: pd.DataFrame) -> dict:
    rec = {"trials": int(len(d)), "rates": {}, "primary": {}, "primary_by_stratum": {}, "secondary": {}, "fallback": {}}
    for c in [c for c in d.columns if c.startswith("ok_")]:
        rec["rates"][c[3:]] = float(d[c].mean())
    for X in ARMS_X:
        if f"ok_{X}_trellis" not in d:
            continue
        for C in COMPS:
            v = d[f"valid_{C}_{X}"].to_numpy(bool)
            r = diff(d, f"ok_{X}_trellis", f"ok_{C}_{X}_trellis", v)
            r["excluded_unreachable"] = int((~v).sum())
            r["U_ratio_mean"] = float((d.loc[v, f"U_{C}_{X}"] / d.loc[v, f"U_{X}"]).mean())
            rec["primary"][f"{X}_vs_{C}"] = r
            rec["primary_by_stratum"][f"{X}_vs_{C}"] = {
                s: diff(d[d.stratum == s], f"ok_{X}_trellis", f"ok_{C}_{X}_trellis", v[d.stratum.to_numpy() == s])
                for s in sorted(d.stratum.unique())}
    sec = rec["secondary"]
    sec["EXT_trellis_minus_stitch"] = diff(d, "ok_EXT_trellis", "ok_EXT_stitch")
    for e in ("0.9", "eps_safe"):
        sec[f"EXT_trellis_minus_bl_{e}"] = diff(d, "ok_EXT_trellis", f"ok_EXT_bl_{e}")
        for C in COMPS:
            sec[f"{C}@EXT_trellis_minus_faithful_{e}"] = diff(d, f"ok_{C}_EXT_trellis", f"ok_{C}_EXT_faith_{e}", d[f"valid_{C}_EXT"].to_numpy(bool))
    for C in COMPS:
        v = d[f"valid_lo_{C}_EXT"].to_numpy(bool)
        sec[f"EXT_vs_{C}_lower_bracket"] = diff(d, "ok_EXT_trellis", f"ok_lo_{C}_EXT_trellis", v)
    for X in ("SH1", "SH2", "RHO", "INF"):
        if f"ok_{X}_trellis" in d:
            sec[f"EXT_minus_{X}_trellis_same_base"] = diff(d, "ok_EXT_trellis", f"ok_{X}_trellis")
    rec["fallback"] = {"inf_trials_with_fallback": int((d.inf_fallback > 0).sum()), "si_trials_with_fallback": int((d.si_fallback > 0).sum()),
                       "rho_mean_ext_batches": float(d.n_rho_ext.mean()), "inf_mean_ext_shots": float(d.inf_ext_shots.mean()),
                       "inf_mean_sh1_shots": float(d.inf_sh1_shots.mean())}
    return rec


def theory(ideal: pd.DataFrame, noise: pd.DataFrame) -> dict:
    out = {"stratum_ordering_EXT_vs_SI": {}, "binned_by_hard_abs_r_half": {}, "predicted_preference": {}, "noise_EXT_vs_SI_pts": {}}
    for (m, n), d in ideal.groupby(["m", "n"]):
        v = d.valid_SI_EXT.to_numpy(bool)
        g = (d.ok_EXT_trellis.astype(float) - d.ok_SI_EXT_trellis.astype(float))[v]
        out["stratum_ordering_EXT_vs_SI"][f"m{m}_n{n}"] = {s: 100 * float(g[d.stratum[v] == s].mean()) for s in sorted(d.stratum.unique())}
    for m, d in ideal.groupby("m"):
        dd = d[d.valid_SI_EXT.to_numpy(bool)]
        b = np.digitize(dd.hard_abs_r_half, BINS) - 1
        x = dd.ok_EXT_trellis.astype(float).to_numpy() - dd.ok_SI_EXT_trellis.astype(float).to_numpy()
        rec = {}
        for i in range(len(BINS) - 1):
            sel = b == i
            if sel.sum() >= 10:
                rec[f"[{BINS[i]:.2f},{min(BINS[i + 1], 0.5):.2f})"] = boot(x[sel], np.zeros(sel.sum())) | {"trials": int(sel.sum())}
        out["binned_by_hard_abs_r_half"][f"m{m}"] = rec
        p = dd.pred_ext_preferred_hard.to_numpy(bool)
        out["predicted_preference"][f"m{m}"] = {"pred_overlap_trials": int(p.sum()), "pred_shots_trials": int((~p).sum()),
                                                "gain_when_pred_overlap_pts": 100 * float(x[p].mean()) if p.any() else None,
                                                "gain_when_pred_shots_pts": 100 * float(x[~p].mean()) if (~p).any() else None}
    if len(noise):
        keys = set(map(tuple, noise[["m", "n"]].drop_duplicates().to_numpy()))
        both = pd.concat([noise, ideal[[(a, b) in keys for a, b in zip(ideal.m, ideal.n)]]])
        for (m, n, nz), d in both.groupby(["m", "n", "noise"]):
            out["noise_EXT_vs_SI_pts"][f"m{m}_n{n}_{nz}"] = diff(d, "ok_EXT_trellis", "ok_SI_EXT_trellis", d.valid_SI_EXT.to_numpy(bool))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args(argv)
    run = Path(args.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    exp = expected_hash()
    if man["config_hash"] != exp:
        raise SystemExit(f"REFUSED: run config hash {man['config_hash']} != pre-entry config hash {exp}")
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    ideal, noise = df[df.noise == "ideal"], df[df.noise != "ideal"]
    cells = {f"m{m}_n{n}_{nz}": per_cell(d) for (m, n, nz), d in df.groupby(["m", "n", "noise"])}
    d20 = {}
    files = sorted((run / "d20").glob("*.parquet"))
    if files:
        z = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
        for (m, n, s), d in z.groupby(["m", "n", "stratum"]):
            d20[f"m{m}_n{n}_{s}"] = {"trials": int(len(d)), "EXT_agree": float((d.EXT_D16 == d.EXT_D20).mean()),
                                     "SI_EXT_agree": float((d.SI_EXT_D16 == d.SI_EXT_D20).mean()),
                                     "EXT_success_D16_D20": [float((d.EXT_D16 == d.best).mean()), float((d.EXT_D20 == d.best).mean())]}
    parts = man.get("parts", [])
    out = {"label": "DEV ONLY; exploratory (Stage 2, D-060)", "design": "docs/DECISIONS.md D-060", "date": date.today().isoformat(),
           "run_id": man["run_id"], "config_hash": man["config_hash"], "per_stratum": man["config"]["per_stratum"],
           "per_stratum_override": man["config"].get("per_stratum_override"), "trials": int(len(df)), "shard_files": int(df.shard_id.nunique()),
           "cells": cells, "theory": theory(ideal, noise), "d20": d20,
           "runtime": {"cpu_seconds_sum_of_shards": sum(p["cpu_seconds_sum_of_shards"] for p in parts),
                       "wall_seconds": sum(p["wall_seconds"] for p in parts),
                       "parts": [{k: p[k] for k in ("part", "workers", "wall_seconds", "cpu_seconds_sum_of_shards", "shards_pass", "shards_total")}
                                 for p in parts]}}
    Path(args.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: {X: round(v["primary"][X]["est_pts"], 2) for X in v["primary"]} for k, v in cells.items()}, indent=0))


if __name__ == "__main__":
    main()
