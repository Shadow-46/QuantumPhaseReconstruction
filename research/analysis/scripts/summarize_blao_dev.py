"""BLAO dev analysis (docs/BLAO_DESIGN.md r3.1 §10; D-037, D-038). Order of evaluation is fixed:

1. D3 (Track-A novelty check), per mechanism x cell, never pooled over cells.
   A1 = agreeing first overlap decisions / first overlap decisions in the cell (one first decision per trial that
   reaches an overlap decision). CI: phase-cluster bootstrap, whole clusters resampled with all 3 replicates kept;
   per resample A1* = total agreeing first decisions / total first decisions over the resampled clusters (NOT an
   equal-weight mean of cluster-level A1); percentile two-sided 95%, 5,000 resamples. This keeps the per-decision
   A1 estimand while respecting the phase-cluster bootstrap unit (D-039). Cell passes iff A1 >= 0.95 and the
   lower 95% bound >= 0.90. A mechanism satisfies the null rule only if BOTH cells pass.
   (r3.1 specifies a phase-cluster bootstrap CI but not the interval construction; the percentile two-sided 95%
   interval is an implementation specification frozen for this dev run, D-038.)
2. Track B, B1 (primary, dev = preliminary): Delta_B1 = R - H, equal cell weight over phase-cluster means;
   95% / 90% percentile cluster bootstrap; one-sided sign-flip; Holm over eps in {0.9, eps_safe}; §4.4 rule with delta_B.
3. Track A full comparison (BL-3 vs F at equal U; primary bracket + sensitivity bracket), evaluated ONLY as the
   pre-specified fallback, symmetrically per mechanism (D-039): ext or bridge is opened iff either of its D3 cells
   fails. Same dev pool; dev diagnostic; never confirmatory. Holm over the r3.1 §4.3 family {ext, bridge} (m = 2).
D-040 (analysis bug fix): trials are keyed globally by (cell, shard, local trial, phase, replicate); the shard-local
trial index alone restarts in every shard. Also reported: Track-B exact-success rates and the frozen V7 band
localisation. Output: research/analysis/tables/blao_dev_summary_v2_D040.json (v1 quarantined as INVALID).

    python -m research.analysis.scripts.summarize_blao_dev --mode dev --run research/results/blao_dev/<run_id> --output <name>.json
    python -m research.analysis.scripts.summarize_blao_dev --mode cb_confirmatory --run research/results/blao_test/<run_id> \\
        --output blao_test_CB_confirmatory_D041.json

C-B confirmatory mode (D-041): only the C-B family (B1 at eps 0.9 and eps_safe, Holm over the two) with the D-040
trial identity, the locked estimator, bootstrap and sign-flip test, and the D-041 decision rule. It refuses any run
that is not the complete frozen C-B run (experiment id, split, seed, config hash, 1,086/1,086 shards, verification).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_blao_pilot import BAND_HI, BAND_LO, cluster_means, holm, pooled_effect, signflip_one_sided
from research.awqpe.runner.core import REPO_ROOT

D3_A1_MIN, D3_LOWER_MIN, D3_B, D3_SEED = 0.95, 0.90, 5000, 20261011
DELTA_A, DELTA_B = 0.0025, 0.01
LABEL = "BLAO dev (preliminary; C-A / C-B are evaluated only on the BLAO test pool)"
OUTPUT = "blao_dev_summary_v2_D040.json"
INVALID_V1 = {"file": "blao_dev_summary_v1_INVALID_D040.json",
              "sha256": "eaa4870753b44ef3bf2ca0b56d461d2f1d016904843f4b08d36ec553e2f4fc6b",
              "reason": "D-040: D3 first decisions keyed by the shard-local trial index (restarts in every shard); D3 and its Track-A gating invalid"}
# D-040: the per-shard `trial` index restarts at 0 in every shard, so a trial is identified globally by
# (cell, shard, local trial), which the runner pairs one-to-one with (cell, phase cluster, replicate).
TRIAL_KEY = ["widths", "shard_id", "trial", "phase_id", "replicate_id"]


def check_trial_key_invariant(d: pd.DataFrame) -> dict:
    """Every actual trial has exactly one analysis key per arm, and (cell, shard, local trial) <-> (cell, phase,
    replicate) is a bijection. Raises on any violation."""
    f = d[d.row_type == "final"]
    if f[TRIAL_KEY].isna().any().any():
        raise AssertionError("missing trial-key columns in final rows")
    per_arm = {a: int(len(g)) for a, g in f.groupby("arm")}
    for a, g in f.groupby("arm"):
        if g.duplicated(TRIAL_KEY).any():
            raise AssertionError(f"duplicate trial key in arm {a}")
    m = f[TRIAL_KEY].drop_duplicates()
    if m.duplicated(["widths", "shard_id", "trial"]).any() or m.duplicated(["widths", "phase_id", "replicate_id"]).any():
        raise AssertionError("(cell, shard, local trial) and (cell, phase, replicate) are not one-to-one")
    keys = set(map(tuple, m.to_numpy()))
    d3 = d[d.row_type == "d3"]
    if not set(map(tuple, d3[TRIAL_KEY].drop_duplicates().to_numpy())) <= keys:
        raise AssertionError("D3 rows reference trials absent from the final rows")
    return {"trial_key": TRIAL_KEY, "unique_trials": int(len(m)), "final_rows_per_arm": per_arm}


def d3_first_decisions(d3: pd.DataFrame) -> pd.DataFrame:
    """One row per (trial, BL-3 arm): the arm's first overlap decision (D3a). Trials keyed globally (D-040)."""
    d = d3.sort_values(TRIAL_KEY + ["arm", "step"], kind="mergesort")
    d = d[~d.duplicated(TRIAL_KEY + ["arm"])].copy()
    d["mechanism"] = d.arm.str.split("-").str[1]
    d["agree"] = (d.frozen_boundary == d.bl3_boundary).astype(int)
    return d


def cluster_ratio_bootstrap(a: np.ndarray, m: np.ndarray, B=D3_B, seed=D3_SEED, chunk=250):
    """Ratio sum(a)/sum(m) over clusters; percentile two-sided 95% CI from resampling clusters with replacement
    (every resampled cluster keeps all of its trials). Clusters with m = 0 are part of the resampling population."""
    a, m = np.asarray(a, float), np.asarray(m, float)
    C = len(a)
    rng = np.random.default_rng(seed)
    stats = []
    for s in range(0, B, chunk):
        idx = rng.integers(0, C, (min(chunk, B - s), C))
        num, den = a[idx].sum(axis=1), m[idx].sum(axis=1)
        stats.append(np.where(den > 0, num / np.maximum(den, 1), np.nan))
    stats = np.concatenate(stats)
    lo, hi = np.nanquantile(stats, [0.025, 0.975])
    return float(a.sum() / m.sum()) if m.sum() > 0 else float("nan"), float(lo), float(hi), int(np.isnan(stats).sum())


def d3_table(d: pd.DataFrame, clusters: pd.DataFrame) -> list[dict]:
    """`clusters`: every (widths, phase_id) of the pool, so clusters without any first decision are resampled too."""
    first = d3_first_decisions(d)
    rows = []
    for (w, mech), g in first.groupby(["widths", "mechanism"]):
        cl = clusters[clusters.widths == w][["phase_id"]].drop_duplicates()
        agg = g.groupby("phase_id").agg(a=("agree", "sum"), m=("agree", "size")).reindex(cl.phase_id).fillna(0)
        A1, lo, hi, nan = cluster_ratio_bootstrap(agg.a.to_numpy(), agg.m.to_numpy())
        rows.append({"cell": w, "mechanism": mech, "clusters": int(len(cl)), "first_decisions": int(agg.m.sum()), "agreements": int(agg.a.sum()),
                     "A1": A1, "ci95_percentile": [lo, hi], "degenerate_resamples": nan,
                     "cell_passes_null": bool(A1 >= D3_A1_MIN and lo >= D3_LOWER_MIN)})
    return rows


def d3_decisions(rows: list[dict], cells) -> dict:
    out = {}
    for mech in ("ext", "bridge"):
        r = {x["cell"]: x for x in rows if x["mechanism"] == mech}
        missing = [c for c in cells if c not in r]
        out[mech] = {"cells": {c: r[c]["cell_passes_null"] for c in r}, "missing_cells": missing,
                     "null_satisfied": (not missing) and all(r[c]["cell_passes_null"] for c in cells)}
    return out


def rule_4_4(est, ci90, p_holm, delta):
    if p_holm is not None and p_holm < 0.05 and est >= delta:
        return "pass_criterion_met (dev; preliminary)"
    if ci90[1] < delta:
        return "no_practically_meaningful_gain (dev; preliminary)"
    return "inconclusive (dev; preliminary)"


def exact_rates(g: pd.DataFrame) -> dict:
    """Trial-level exact-success rates of the two decoders on the identical trajectories (descriptive)."""
    pe, pb = float(g.ext_exact.astype(float).mean()), float(g.bl_exact.astype(float).mean())
    return {"p_ext_exact": pe, "p_bl_exact": pb, "p_diff_pts": 100 * (pb - pe)}


def band_localisation(g: pd.DataFrame) -> dict:
    """V7 harm-band attribution exactly as frozen in the pilot (summarize_blao_pilot, 7ab902c): a rescue/harm trial
    counts in lo_band if any boundary where the two decoders' substitution differs has r_j in [0.19, 0.28], else in
    hi_band if any such r_j >= 0.66, else other."""
    bnds = sorted(int(c.split("_b")[1]) for c in g.columns if c.startswith("bl_subst_b"))
    band = {k: {"lo_band": 0, "hi_band": 0, "other": 0} for k in ("rescue", "harm")}
    for kind in ("rescue", "harm"):
        for _, row in g[g[kind].astype(bool)].iterrows():
            diff = [j for j in bnds if pd.notna(row[f"bl_subst_b{j}"]) and bool(row[f"bl_subst_b{j}"]) != bool(row[f"ext_subst_b{j}"])]
            rr = [row[f"r_b{j}"] for j in diff]
            key = "lo_band" if any(BAND_LO[0] <= x <= BAND_LO[1] for x in rr) else ("hi_band" if any(x >= BAND_HI for x in rr) else "other")
            band[kind][key] += 1
    return {"definition": f"lo_band r_j in [{BAND_LO[0]}, {BAND_LO[1]}]; hi_band r_j >= {BAND_HI}; precedence lo > hi > other (pilot, frozen)",
            **band}


def trackb_table(tb: pd.DataFrame) -> list[dict]:
    rows, pv = [], {}
    for eps, g in tb[tb.arm == "F-ext"].groupby("eps"):
        g = g.assign(dd=g.rescue.astype(int) - g.harm.astype(int))
        cm = cluster_means(g, "dd")
        est, ci95, ci90 = pooled_effect(cm, "dd")
        p = signflip_one_sided(cm, "dd")
        pv[eps] = p
        cells = {w: {"clusters": int(len(c)), "trials": int((g.widths == w).sum()), "rescue": int(g[g.widths == w].rescue.sum()),
                     "harm": int(g[g.widths == w].harm.sum()), "cluster_sd": float(c.dd.std(ddof=1)),
                     **exact_rates(g[g.widths == w])} for w, c in cm.groupby("widths")}
        rows.append({"family": "B1", "eps": eps, "trials": int(len(g)), "rescue": int(g.rescue.sum()), "harm": int(g.harm.sum()),
                     **exact_rates(g), "band_localisation": band_localisation(g),
                     "delta_pts": 100 * est, "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "ci90_halfwidth_pts": 50 * (ci90[1] - ci90[0]), "p_one_sided": p, "cells": cells, "_est": est, "_ci90": ci90})
    adj = holm(pv)
    for r in rows:
        r["p_holm"] = adj[r["eps"]]
        r["rule_4_4_deltaB"] = rule_4_4(r.pop("_est"), r.pop("_ci90"), r["p_holm"], DELTA_B)
    return rows


def tracka_table(match: pd.DataFrame, mech: str) -> list[dict]:
    rows = []
    for bracket, g in match[match.mechanism == mech].groupby("bracket"):
        v = g[g.match_valid.astype(bool)]
        cm = cluster_means(v.assign(dd=v.d.astype(float)), "dd")
        est, ci95, ci90 = pooled_effect(cm, "dd")
        rows.append({"mechanism": mech, "bracket": bracket, "role": "primary" if bracket == "primary_conservative" else "sensitivity (no claims)",
                     "valid": int(len(v)), "invalid": int(len(g) - len(v)), "discordant": int((v.d != 0).sum()), "delta_pts": 100 * est,
                     "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                     "p_one_sided": signflip_one_sided(cm, "dd"), "status": "dev diagnostic (not confirmatory)"})
    return rows


def tracka_holm(ta: dict) -> dict:
    """r3.1 §4.3 primary family: {BL-3 vs F} x {ext, bridge} on the primary bracket, Holm, m = 2 fixed by the protocol.
    A mechanism whose Track-A comparison is not opened (D3 null) has no test; it enters the family as not rejected
    (p = 1), so m stays 2. The sensitivity bracket gets the same two-member Holm, descriptive only (no claims)."""
    out = {}
    for bracket in ("primary_conservative", "sensitivity_cheaper_upper"):
        p = {}
        for mech in ("ext", "bridge"):
            rows = ta[mech] if isinstance(ta[mech], list) else []
            r = [x for x in rows if x["bracket"] == bracket]
            p[mech] = r[0]["p_one_sided"] if r else 1.0
        adj = holm(p)
        out[bracket] = {"family": "{BL-3 vs F} x {ext, bridge}, m = 2 (r3.1 §4.3); unopened comparison enters as p = 1",
                        "p_raw": p, "p_holm": adj, "opened": {m: isinstance(ta[m], list) for m in ("ext", "bridge")}}
    return out


def analyse(d: pd.DataFrame) -> dict:
    cells = sorted(d.widths.dropna().unique())
    inv = check_trial_key_invariant(d)
    clusters = d[d.row_type == "final"][["widths", "phase_id"]].drop_duplicates()
    rows = d3_table(d[d.row_type == "d3"], clusters)
    dec = d3_decisions(rows, cells)
    res = {"label": LABEL, "D3": {"rows": rows, "decisions": dec,
                                  "ci_spec": "phase-cluster bootstrap, all replicates kept, percentile two-sided 95%, 5000 resamples (implementation specification, D-038)"},
           "trackB": trackb_table(d[d.row_type == "trackB"])}
    m = d[d.row_type == "match"]
    ta = {}
    for mech in ("ext", "bridge"):  # symmetric fallback (D-039)
        if dec[mech]["null_satisfied"]:
            ta[mech] = f"not evaluated: D3 null rule satisfied in both cells (Track A records a null result for {mech})"
        else:
            ta[mech] = tracka_table(m, mech)
    res["trackA"] = ta
    res["trackA_holm"] = tracka_holm(ta)
    res["trial_key_invariant"] = inv
    res["supersedes_invalid"] = INVALID_V1
    return res


# ---- C-B confirmatory mode (D-041). Only the C-B family; no D3, no Track A; refuses anything but the frozen run. ----
CB_EXPERIMENT_ID, CB_SPLIT, CB_MASTER_SEED, CB_CONFIG_HASH = "blao_test", "test", 20261012, "219b67202defc558"
CB_SHARDS, CB_TRIALS, CB_EPS = 1086, 39090, ("0.9", "eps_safe")
CB_LABEL = "BLAO C-B CONFIRMATORY (D-041): awqpe_bl vs awqpe_ext on identical F-ext trajectories; single look"


def cb_decision(est: float, ci90: tuple, p_holm: float, delta: float = DELTA_B) -> str:
    """D-041 / r3.1 §8 C-B: PASS iff Holm p < 0.05 and Delta >= delta_B; FALSIFIED iff 90% upper bound < delta_B;
    otherwise INCONCLUSIVE."""
    if p_holm < 0.05 and est >= delta:
        return "PASS"
    if ci90[1] < delta:
        return "FALSIFIED"
    return "INCONCLUSIVE"


def check_cb_run(manifest: dict, n_shard_files: int) -> None:
    """Refuse (SystemExit) unless this is the complete, frozen C-B run."""
    cfg = manifest.get("config", {})
    problems = []
    if manifest.get("experiment_id") != CB_EXPERIMENT_ID:
        problems.append(f"experiment_id {manifest.get('experiment_id')!r} != {CB_EXPERIMENT_ID!r}")
    if cfg.get("split") != CB_SPLIT or int(cfg.get("master_seed", -1)) != CB_MASTER_SEED:
        problems.append("split/master_seed differ from the frozen C-B pool")
    if manifest.get("config_hash") != CB_CONFIG_HASH:
        problems.append(f"config_hash {manifest.get('config_hash')} != frozen {CB_CONFIG_HASH}")
    states = list(manifest.get("shards", {}).values())
    if len(states) != CB_SHARDS or any(s != "done" for s in states) or n_shard_files != CB_SHARDS:
        problems.append(f"run incomplete: {states.count('done')}/{CB_SHARDS} done, {n_shard_files} shard files")
    ver = manifest.get("preflight", {}).get("verification_shards", [])
    if len(ver) != 2 or any(v.get("status") != "PASS" for v in ver):
        problems.append("pre-launch full frozen-P6 verification not recorded as PASS for both cells")
    if problems:
        raise SystemExit("REFUSED (C-B confirmatory mode): " + "; ".join(problems))


def analyse_cb(d: pd.DataFrame) -> dict:
    inv = check_trial_key_invariant(d)
    if inv["unique_trials"] != CB_TRIALS:
        raise SystemExit(f"REFUSED: {inv['unique_trials']} unique trials, expected {CB_TRIALS}")
    tb = d[(d.row_type == "trackB") & (d.arm == "F-ext")]
    if sorted(tb.eps.unique()) != sorted(CB_EPS) or any((tb.eps == e).sum() != CB_TRIALS for e in CB_EPS):
        raise SystemExit("REFUSED: Track-B rows are not exactly one per trial and eps")
    if tb.duplicated(TRIAL_KEY + ["eps"]).any():
        raise SystemExit("REFUSED: duplicate Track-B trial keys")
    rows = trackb_table(tb)  # the locked B1 estimator, bootstrap (5,000, seed 0), sign-flip (20,000, seed 1), Holm over eps
    out = []
    for r in rows:
        est, ci90 = r["delta_pts"] / 100, (r["ci90_pts"][0] / 100, r["ci90_pts"][1] / 100)
        r.pop("rule_4_4_deltaB")
        r["decision"] = cb_decision(est, ci90, r["p_holm"])
        r["family"] = "C-B"
        tbe = tb[tb.eps == r["eps"]]
        r["by_stratum_descriptive"] = {s: {"trials": int(len(g)), "rescue": int(g.rescue.sum()), "harm": int(g.harm.sum())}
                                       for s, g in tbe.groupby("stratum")}
        out.append(r)
    return {"label": CB_LABEL, "family": "C-B: {eps 0.9, eps_safe}, Holm m = 2", "delta_B": DELTA_B,
            "decision_rule": "PASS iff Holm p < 0.05 and Delta >= 1 pp; FALSIFIED iff 90% upper bound < 1 pp; else INCONCLUSIVE",
            "bootstrap": "phase-cluster percentile, equal cell weight, 5,000 resamples (seed 0); 95% and 90%",
            "test": "one-sided sign-flip on cluster means within cells, 20,000 permutations (seed 1)",
            "C-B": out, "descriptive_only": ["cells", "p_ext_exact/p_bl_exact", "band_localisation", "by_stratum_descriptive"],
            "trial_key_invariant": inv}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--mode", required=True, choices=["dev", "cb_confirmatory"], help="no default: the mode is never inferred")
    ap.add_argument("--output", required=True, help="file name under research/analysis/tables/")
    args = ap.parse_args()
    run = Path(args.run).resolve()
    files = sorted((run / "shards").glob("*.parquet"))
    out = REPO_ROOT / "research" / "analysis" / "tables" / args.output
    if out.exists():
        raise SystemExit(f"REFUSED: {out.name} exists; outputs are never overwritten")
    if args.mode == "cb_confirmatory":
        check_cb_run(json.loads((run / "manifest.json").read_text(encoding="utf-8")), len(files))
        res = analyse_cb(pd.concat([pd.read_parquet(f) for f in files], ignore_index=True))
    else:
        res = analyse(pd.concat([pd.read_parquet(f) for f in files], ignore_index=True))
    res["run"] = run.relative_to(REPO_ROOT).as_posix()
    res["mode"] = args.mode
    out.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
