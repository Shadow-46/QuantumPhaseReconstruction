"""Summary of the BLAO minimal stochastic pilot (docs/BLAO_DESIGN.md r3.1 §7).

ALL STATISTICS HERE ARE NON-INFERENTIAL PILOT DIAGNOSTICS; NOT A CONFIRMATORY GATE. C-A and C-B are reserved for
the later held-out BLAO test pool. The only permitted use of pilot numbers is sizing the dev/test pools (§4.4)
and the §7 gate-to-dev (validation/invariants, no crash, score non-degeneracy).

D1 decision tree (in-house; user decision 2026-10-03): Gini impurity, balanced class weights, max depth 3,
5-fold CV with folds grouped by phase cluster (clusters assigned round-robin in sorted order), balanced accuracy.

    python -m research.analysis.scripts.summarize_blao_pilot --run research/results/blao_pilot/<run>
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables"
LABEL = "non-inferential pilot diagnostics; not a confirmatory gate"
DELTA_A, DELTA_B = 0.0025, 0.01  # pragmatic design thresholds (r3.1 §4.4, §5.6), used here only for pool sizing
BAND_LO, BAND_HI = (0.19, 0.28), 0.66  # V7 local harm bands (docs/BLAO_VALIDATION.md)


def cluster_means(df, value):
    df = df.assign(cluster=df.widths + "|" + df.phase_id)
    return df.groupby(["widths", "cluster"])[value].mean().reset_index()


def pooled_effect(cm, value, B=5000, seed=0):
    """Equal cell weight: mean over cells of the cell mean of cluster means; bootstrap clusters within cells."""
    rng = np.random.default_rng(seed)
    cells = [g[value].to_numpy(float) for _, g in cm.groupby("widths")]
    est = float(np.mean([c.mean() for c in cells]))
    boots = np.array([np.mean([c[rng.integers(0, len(c), len(c))].mean() for c in cells]) for _ in range(B)])
    return est, np.quantile(boots, [0.025, 0.975]), np.quantile(boots, [0.05, 0.95])


def signflip_one_sided(cm, value, N=20000, seed=1):
    """H1: effect > 0. Sign flips of cluster means within cells, equal cell weight."""
    rng = np.random.default_rng(seed)
    cells = [g[value].to_numpy(float) for _, g in cm.groupby("widths")]
    obs = np.mean([c.mean() for c in cells])
    perm = np.mean([(rng.choice([-1.0, 1.0], size=(N, len(c))) * c).mean(axis=1) for c in cells], axis=0)
    return float((perm >= obs - 1e-15).mean())


def holm(pvals: dict) -> dict:
    keys = sorted(pvals, key=lambda k: pvals[k])
    out, running, m = {}, 0.0, len(keys)
    for i, k in enumerate(keys):
        running = max(running, min(1.0, (m - i) * pvals[k]))
        out[k] = running
    return out


def _gini(w0, w1):
    s = w0 + w1
    return 0.0 if s <= 0 else 1.0 - (w0 / s) ** 2 - (w1 / s) ** 2


def fit_tree(X, y, w, depth=3):
    w0, w1 = float(w[y == 0].sum()), float(w[y == 1].sum())
    leaf = {"leaf": int(w1 > w0)}
    if depth == 0 or w0 == 0 or w1 == 0:
        return leaf
    best = None
    parent = _gini(w0, w1) * (w0 + w1)
    for f in range(X.shape[1]):
        vals = np.unique(X[:, f])
        for thr in (vals[:-1] + vals[1:]) / 2.0:
            L = X[:, f] <= thr
            l0, l1 = float(w[L & (y == 0)].sum()), float(w[L & (y == 1)].sum())
            r0, r1 = w0 - l0, w1 - l1
            imp = _gini(l0, l1) * (l0 + l1) + _gini(r0, r1) * (r0 + r1)
            if best is None or imp < best[0] - 1e-15:
                best = (imp, f, thr)
    if best is None or best[0] >= parent - 1e-15:
        return leaf
    _, f, thr = best
    L = X[:, f] <= thr
    return {"f": f, "thr": thr, "l": fit_tree(X[L], y[L], w[L], depth - 1), "r": fit_tree(X[~L], y[~L], w[~L], depth - 1)}


def predict_tree(t, X):
    out = np.empty(len(X), dtype=int)
    for i, x in enumerate(X):
        node = t
        while "leaf" not in node:
            node = node["l"] if x[node["f"]] <= node["thr"] else node["r"]
        out[i] = node["leaf"]
    return out


def d1_balanced_accuracy(df, feat_cols, k=5):
    y = df.fired.to_numpy(int)
    if y.min() == y.max():
        return {"n": int(len(y)), "positives": int(y.sum()), "balanced_accuracy": None, "note": "single class; BA undefined"}
    X = df[feat_cols].to_numpy(float)
    clusters = np.array(sorted(df.cluster.unique()))
    fold_of = {c: i % k for i, c in enumerate(clusters)}
    fold = df.cluster.map(fold_of).to_numpy()
    pred = np.zeros(len(y), dtype=int)
    for f in range(k):
        tr, te = fold != f, fold == f
        if te.sum() == 0:
            continue
        ytr = y[tr]
        n0, n1 = (ytr == 0).sum(), (ytr == 1).sum()
        if n0 == 0 or n1 == 0:
            pred[te] = int(n1 > n0)
            continue
        w = np.where(ytr == 1, len(ytr) / (2.0 * n1), len(ytr) / (2.0 * n0))  # balanced class weights
        pred[te] = predict_tree(fit_tree(X[tr], ytr, w, depth=3), X[te])
    rec1 = float(((pred == 1) & (y == 1)).sum() / max((y == 1).sum(), 1))
    rec0 = float(((pred == 0) & (y == 0)).sum() / max((y == 0).sum(), 1))
    ba = 0.5 * (rec0 + rec1)
    return {"n": int(len(y)), "positives": int(y.sum()), "balanced_accuracy": ba, "flag_reconstructible_ge_0.95": bool(ba >= 0.95)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    manifest = json.loads((run / "manifest.json").read_text())
    res = {"label": LABEL, "run": run.relative_to(REPO_ROOT).as_posix(), "config_hash": manifest.get("config_hash"),
           "git": manifest.get("git"), "file_sha256_16": manifest.get("file_sha256_16"),
           "fresh_pool_guard": {k: v for k, v in manifest.get("fresh_pool_guard", {}).items() if k != "tables"}}
    f = d[d.row_type == "final"].copy()
    A = int(f.A.iloc[0])
    bcols = [c for c in f.columns if c.startswith("overlap_u_b")]
    arm = f.groupby(["widths", "arm"]).agg(trials=("trial", "size"), d2_exact=("d2_exact", "mean"), awqpe_exact=("awqpe_exact", "mean"),
                                           awqpe_eps_safe_exact=("awqpe_eps_safe_exact", "mean"), mean_u=("u_queries", "mean"),
                                           mean_shots=("total_shots", "mean"), overlap_u_sum=("overlap_u", "sum"), total_u=("u_queries", "sum"),
                                           mean_overlap_batches=("n_overlap_batches", "mean"),
                                           budget_exhausted=("n_overlap_batches", lambda s: float((s >= A).mean())),
                                           **{f"mean_{c}": (c, "mean") for c in bcols}).reset_index()
    arm["overlap_u_share"] = arm.overlap_u_sum / arm.total_u
    arm = arm.drop(columns=["overlap_u_sum", "total_u"]).assign(label=LABEL)
    arm.to_csv(OUT / "blao_pilot_arms.csv", index=False)
    m = d[d.row_type == "match"].copy()
    rows, pv = [], {}
    for (arm_name, mech), g in m.groupby(["arm", "mechanism"]):
        valid = g[g.match_valid.astype(bool)]
        cm = cluster_means(valid, "d")
        est, ci95, ci90 = pooled_effect(cm, "d")
        p = signflip_one_sided(cm, "d")
        fam = "primary_family" if arm_name.startswith("BL3") else "secondary"
        if fam == "primary_family":
            pv[arm_name] = p
        sd = float(cm.d.std(ddof=1)) if len(cm) > 1 else float("nan")
        need = math.ceil((2 * 1.645 * sd / DELTA_A) ** 2) if (sd == sd and sd > 0) else None
        rows.append({"comparison": f"{arm_name} vs {g.ref_arm.iloc[0]}", "family": fam, "mechanism": mech, "trials": int(len(g)),
                     "invalid_matches": int((~g.match_valid.astype(bool)).sum()), "f_cheaper_frac": float(g.f_cheaper.astype(float).mean()),
                     "s_arm": float(valid.s_arm.astype(float).mean()), "s_ref": float(valid.s_ref.astype(float).mean()), "delta_pts": 100 * est,
                     "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]], "p_one_sided": p,
                     "discordant_trials": int((valid.d != 0).sum()), "cluster_sd": sd, "clusters_needed_for_ci90_halfwidth_le_deltaA_over_2": need})
    adj = holm(pv)
    for r in rows:
        r["p_holm"] = adj.get(r["comparison"].split(" vs ")[0]) if r["family"] == "primary_family" else None
    res["trackA"] = rows
    d3 = d[(d.row_type == "d3") & d.arm.str.startswith("BL3")].copy().sort_values(["widths", "arm", "trial", "step"])
    d3["agree"] = d3.frozen_boundary == d3.bl3_boundary
    d3["first"] = ~d3.duplicated(["widths", "arm", "trial"])
    d3_rows = []
    for (w, a), g in d3.groupby(["widths", "arm"]):
        first = g[g["first"]]
        cm = cluster_means(first.assign(agree_f=first.agree.astype(float)), "agree_f")
        _, ci95, _ = pooled_effect(cm, "agree_f")
        later = g[~g["first"]]
        d3_rows.append({"widths": w, "arm": a, "first_decisions": int(len(first)), "A1_agreement": float(first.agree.mean()),
                        "A1_ci95": [float(ci95[0]), float(ci95[1])], "later_decisions": int(len(later)),
                        "D3b_agreement": float(later.agree.mean()) if len(later) else None})
    allagree = d3.groupby(["widths", "arm", "trial"]).agree.all().reset_index()
    mm = m[m.arm.str.startswith("BL3")].merge(allagree, on=["widths", "arm", "trial"], how="left")
    res["D3"] = {"rows": d3_rows, "all_agree_trials": int((mm.agree == True).sum()),  # noqa: E712
                 "all_agree_trials_with_nonzero_d": int(((mm.agree == True) & (mm.d != 0)).sum())}  # noqa: E712
    tb = d[d.row_type == "trackB"].copy()
    tb_rows, pvB = [], {}
    for (name, eps), g in tb.groupby(["arm", "eps"]):
        g = g.assign(dd=g.rescue.astype(int) - g.harm.astype(int))
        cm = cluster_means(g, "dd")
        est, ci95, ci90 = pooled_effect(cm, "dd")
        p = signflip_one_sided(cm, "dd")
        fam = "primary_family_B1" if name == "F-ext" else ("consistency_check" if name == "G-ext" else "exploratory")
        if fam == "primary_family_B1":
            pvB[eps] = p
        bnds = sorted(int(c.split("_b")[1]) for c in g.columns if c.startswith("bl_subst_b"))
        band = {"rescue": {"lo_band": 0, "hi_band": 0, "other": 0}, "harm": {"lo_band": 0, "hi_band": 0, "other": 0}}
        for kind in ("rescue", "harm"):
            for _, row in g[g[kind].astype(bool)].iterrows():
                diff = [j for j in bnds if bool(row[f"bl_subst_b{j}"]) != bool(row[f"ext_subst_b{j}"])]
                rr = [row[f"r_b{j}"] for j in diff]
                key = "lo_band" if any(BAND_LO[0] <= x <= BAND_LO[1] for x in rr) else ("hi_band" if any(x >= BAND_HI for x in rr) else "other")
                band[kind][key] += 1
        sd = float(cm.dd.std(ddof=1)) if len(cm) > 1 else float("nan")
        tb_rows.append({"trajectory": name, "eps": eps, "family": fam, "trials": int(len(g)), "rescue": int(g.rescue.sum()), "harm": int(g.harm.sum()),
                        "p_ext_exact": float(g.ext_exact.astype(float).mean()), "p_bl_exact": float(g.bl_exact.astype(float).mean()),
                        "delta_R_minus_H_pts": 100 * est, "ci95_pts": [100 * ci95[0], 100 * ci95[1]], "ci90_pts": [100 * ci90[0], 100 * ci90[1]],
                        "p_one_sided": p, "band_attribution": band,
                        "clusters_needed_for_ci90_halfwidth_le_deltaB_over_2": math.ceil((2 * 1.645 * sd / DELTA_B) ** 2) if (sd == sd and sd > 0) else None})
    adjB = holm(pvB)
    for r in tb_rows:
        r["p_holm"] = adjB.get(r["eps"]) if r["family"] == "primary_family_B1" else None
    res["trackB"] = tb_rows
    fe = tb[(tb.arm == "F-ext") & (tb.eps == "0.9")]
    rv = fe[[c for c in fe.columns if c.startswith("r_b")]].to_numpy(float).ravel()
    rv = rv[~np.isnan(rv)]
    res["band_representation"] = {"n_trial_boundaries": int(len(rv)), "frac_lo_band": float(((rv >= BAND_LO[0]) & (rv <= BAND_LO[1])).mean()),
                                  "frac_hi_band": float((rv >= BAND_HI).mean()), "uniform_expectation": [BAND_LO[1] - BAND_LO[0], 1 - BAND_HI]}
    b2 = d[d.row_type == "b2m"]
    res["B2m_context"] = b2.groupby(["widths", "arm"])[["awqpe_exact", "awqpe_eps_safe_exact", "likelihood_exact", "match_valid"]].mean().reset_index().to_dict("records")
    sc = d[d.row_type == "score"].copy()
    sc["cluster"] = sc.widths + "|" + sc.phase_id
    gate, d1 = {}, []
    for sig, g in sc.groupby("signal"):
        src = g if sig != "BL3" else g[g.arm.str.startswith("BL3")]
        iqr_ok = any((q.score.quantile(0.75) - q.score.quantile(0.25)) > 1e-6 for _, q in src.groupby(["widths", "arm", "boundary"]))
        steps_total = steps_diff = 0
        for _, q in src.groupby(["widths", "arm"]):
            piv = q.pivot_table(index=["trial", "step"], columns="boundary", values="score")
            ranks = [tuple(np.argsort(-r, kind="stable")) for r in piv.to_numpy()]
            modal = pd.Series(ranks).value_counts().index[0]
            steps_total += len(ranks)
            steps_diff += sum(rk != modal for rk in ranks)
        frac = steps_diff / steps_total if steps_total else 0.0
        gate[sig] = {"decision_steps": steps_total, "iqr_gt_1e-6_some_boundary": bool(iqr_ok), "ranking_differs_frac": frac,
                     "pass": bool(iqr_ok and frac >= 0.10), "firing_rate_at_provisional_threshold": float(src.groupby(["widths", "arm", "trial", "step"]).fired.max().mean())}
        for (w, a), q in src.groupby(["widths", "arm"]):
            feats = [c for c in q.columns if c.startswith("raw") and q[c].notna().all()] + ["boundary"]
            d1.append({"signal": sig, "widths": w, "arm": a, **d1_balanced_accuracy(q, feats)})
    res["gate_score_nondegeneracy"] = gate
    res["D1"] = d1
    if "p_up" in sc:
        pu = sc[sc.signal == "BL2"].p_up.dropna()
        res["D5_p_up"] = {"n": int(len(pu)), "quantiles_05_25_50_75_95": [float(x) for x in pu.quantile([0.05, 0.25, 0.5, 0.75, 0.95])],
                          "frac_within_0.1_of_half": float((pu.sub(0.5).abs() < 0.1).mean())}
    res["T_schedule_deviations"] = int((d.row_type == "t_dev").sum())
    prog = run / "progress.json"
    res["progress"] = json.loads(prog.read_text()) if prog.exists() else None
    (OUT / "blao_pilot_summary.json").write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
