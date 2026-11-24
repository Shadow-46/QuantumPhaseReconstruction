"""Paper C extension assets (research phase, D-047..D-050): numbers and tables for ES1, D1, the uniform-phase
sensitivity and the analytic failure measure. Reads ONLY committed summaries (never raw shards) plus the analytic
failure-measure formula. The approved assets in Paper/C/generated are not touched.

    python -m research.analysis.scripts.make_paper_c_assets_ext            # refuses if outputs exist
    python -m research.analysis.scripts.make_paper_c_assets_ext --clean    # deletes only these generated files first
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from scipy.optimize import brentq

from research.analysis.scripts.make_paper_c_assets import f_int, f_p, f_prob, f_pts, tab
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import partition_epsilon_star, safe_epsilon, top_two_ratio

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
DEFAULT_OUT = REPO_ROOT / "Paper" / "C" / "generated_ext"
SOURCES = ["es1_confirmatory_D049.json", "d1_decoder_ceiling_EXPLORATORY.json", "blao_e1_confirmatory_D044.json",
           "blao_test_CB_confirmatory_D041.json", "p5_test_regimes.csv", "p5_test_primary.csv", "p8_test_strata.csv",
           "es1_audit_D053.json", "es_profile_D053.json", "d1r_ceiling_convergence_EXPLORATORY.json",
           "d1r_gl_check_EXPLORATORY.json"]
ANALYTIC = "analytic: research/awqpe/verification/theory.py (Prop. 2)"
CELL = {"n12": "Ntwelve", "n32": "Nthirtytwo"}
EPS = {"0.9": "Nine", "eps_safe": "Safe"}
EPSTEX = {"0.9": "$0.9$", "eps_safe": "$\\epssafe$"}


def src(name):
    if name not in SOURCES:
        raise ValueError(f"{name} is not a whitelisted committed summary")
    p = TABLES / name
    return json.loads(p.read_text(encoding="utf-8")) if name.endswith(".json") else pd.read_csv(p)


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def failure_measure(widths, eps: float) -> float:
    """Prop. 2: infinite-shot failure fraction of faithful AWQPE for uniform phi."""
    n, K, tot = sum(widths), 0, 0.0
    for m in widths[:-1]:
        K += m
        k = n - K
        edge = 2.0 ** -(k + 1)

        def g(w, m=m):
            return float(top_two_ratio(0.5 + w, m)) - eps

        if g(edge) >= 0:
            continue
        w = 0.0 if g(1e-15) <= 0 else brentq(g, 1e-15, edge, xtol=1e-15)
        tot += edge - w
    return tot


class Ext:
    def __init__(self):
        self.macros, self.tables = {}, {}

    def m(self, name, text, raw, source, selector, evidence):
        if not name.isalpha() or name in self.macros:
            raise ValueError(f"bad or duplicate macro {name}")
        if source != ANALYTIC and source not in SOURCES:
            raise ValueError(f"{source} not whitelisted")
        self.macros[name] = {"text": text, "raw": raw, "source": source, "selector": selector, "evidence": evidence}

    def t(self, name, tex, sources, evidence):
        self.tables[name] = {"tex": tex, "sources": sources, "evidence": evidence}


def es1(X: Ext):
    s, d = "es1_confirmatory_D049.json", src("es1_confirmatory_D049.json")
    rows = []
    for key, r in d["primary"].items():
        c, e = key.split("|")
        p = f"{CELL[c]}{EPS[e]}"
        X.m(f"EsDelta{p}", f_pts(r["delta_pts"]), r["delta_pts"], s, f"primary[{key}].delta_pts", "CONF")
        X.m(f"EsCILo{p}", f_pts(r["ci95_pts"][0]), r["ci95_pts"][0], s, f"primary[{key}].ci95_pts[0]", "CONF")
        X.m(f"EsCIHi{p}", f_pts(r["ci95_pts"][1]), r["ci95_pts"][1], s, f"primary[{key}].ci95_pts[1]", "CONF")
        X.m(f"EsP{p}", f_p(r["p_one_sided"]), r["p_one_sided"], s, f"primary[{key}].p_one_sided ((b+1)/(N+1))", "CONF")
        X.m(f"EsHolm{p}", f_p(r["p_holm"]), r["p_holm"], s, f"primary[{key}].p_holm", "CONF")
        X.m(f"EsPbl{p}", f_prob(r["p_bl"]), r["p_bl"], s, f"primary[{key}].p_bl", "CONF")
        X.m(f"EsPshots{p}", f_prob(r["p_shots_upper"]), r["p_shots_upper"], s, f"primary[{key}].p_shots_upper", "CONF")
        X.m(f"EsDecision{p}", r["decision"], r["decision"], s, f"primary[{key}].decision", "CONF")
        sec = r["secondary_descriptive"]
        for nm, k2 in (("SFour", "S4_uniform_upper"), ("Lower", "lower_bracket"), ("Ext", "ext_vs_shots_upper")):
            X.m(f"Es{nm}{p}", f_pts(sec[k2]["delta_pts"]), sec[k2]["delta_pts"], s, f"primary[{key}].secondary_descriptive.{k2}.delta_pts", "DESCR")
        X.m(f"EsSFourCILo{p}", f_pts(sec["S4_uniform_upper"]["ci95_pts"][0]), sec["S4_uniform_upper"]["ci95_pts"][0], s, f"primary[{key}].S4 ci95[0]", "DESCR")
        X.m(f"EsSFourCIHi{p}", f_pts(sec["S4_uniform_upper"]["ci95_pts"][1]), sec["S4_uniform_upper"]["ci95_pts"][1], s, f"primary[{key}].S4 ci95[1]", "DESCR")
        loc = d["local_arm_descriptive"][key]
        X.m(f"EsLocal{p}", f_pts(loc["delta_pts"]), loc["delta_pts"], s, f"local_arm_descriptive[{key}].delta_pts", "DESCR")
        rows.append((c, e, r, sec, loc))
    first = next(iter(d["primary"].values()))
    excl = sum(r["excluded_unreachable"] for r in d["primary"].values())
    X.m("EsTrials", f_int(first["trials"]), first["trials"], s, "primary[*].trials (per cell)", "CONF")
    X.m("EsClusters", f_int(first["clusters"]), first["clusters"], s, "primary[*].clusters (per cell)", "CONF")
    X.m("EsExclusions", f_int(excl), excl, s, "sum primary[*].excluded_unreachable", "CONF")
    X.m("EsUratio", f"{first['u_ratio_upper_mean']:.2f}", first["u_ratio_upper_mean"], s, "primary[*].u_ratio_upper_mean", "DESCR")
    for c in ("n12", "n32"):
        loc = d["local_arm_descriptive"][f"{c}|0.9"]
        X.m(f"EsLocalBatches{CELL[c]}", f"{loc['mean_overlap_batches']:.2f}", loc["mean_overlap_batches"], s,
            f"local_arm_descriptive[{c}|0.9].mean_overlap_batches", "DESCR")
    nn = {"n12": "$12$", "n32": "$32$"}
    body = []
    for c, e, r, _, _ in rows:
        body.append(f"{nn[c]} & {EPSTEX[e]} & faithful \\awqpe{{}}, round-robin shots, $U\\ge U(\\mathrm{{arm}})$ ({f_prob(r['p_shots_upper'])}) & "
                    f"static O-ext + \\awqpebl{{}} ({f_prob(r['p_bl'])}) & {f_pts(r['delta_pts'])} & "
                    f"[{f_pts(r['ci95_pts'][0])}, {f_pts(r['ci95_pts'][1])}] & ${f_p(r['p_holm'])}$ & \\CONF{{}}")
    X.t("tab_T7", tab(
        f"Posterior-free overlap at larger registers (ES1 \\CONF{{}}, a separate held-out test frozen before data,{X.macros['EsTrials']['text']} "
        "trials per cell). Metric: \\exactmetric{}. One O-ext batch at every internal boundary, placed with no posterior and "
        "decoded by \\awqpebl{}, against round-robin extra chunk shots decoded by faithful \\awqpe{} at the first point with at "
        f"least the same U-queries (on average {X.macros['EsUratio']['text']} times the overlap arm's). No grid posterior is used "
        "anywhere. Success rates in parentheses. Adjusted $p$: Holm over the four tests, one-sided sign-flip, $p=(b+1)/(N+1)$.",
        "tab:T7", "llp{0.27\\linewidth}p{0.18\\linewidth}rlll",
        "$n$ & $\\varepsilon$ & Baseline & Proposed & $\\Delta$ (pts) & 95\\% CI & Adjusted $p$ & Evidence class", body, wide=True),
        [s], "CONF")
    body2 = []
    for c, e, r, sec, loc in rows:
        s4 = sec["S4_uniform_upper"]
        body2.append(f"{nn[c]} & {EPSTEX[e]} & {f_pts(sec['lower_bracket']['delta_pts'])} & {f_pts(s4['delta_pts'])} "
                     f"[{f_pts(s4['ci95_pts'][0])}, {f_pts(s4['ci95_pts'][1])}] & {f_pts(sec['ext_vs_shots_upper']['delta_pts'])} & "
                     f"{f_pts(loc['delta_pts'])}")
    X.t("tab_S_ES1", tab(
        "ES1 secondary quantities \\EXPLOR{} (descriptive; no tests). Metric: \\exactmetric{}. $\\Delta$ in points against the round-robin shots "
        "comparator. Lower bracket; uniform-phase stratum S4 only (95\\% CI); the same static overlap decoded by \\awqpeext{} "
        "instead of \\awqpebl{}; and the counts-only LOCAL trigger arm.",
        "tab:SES1", "llrlrr", "$n$ & $\\varepsilon$ & Lower bracket & S4 only & \\awqpeext{} & LOCAL", body2), [s], "EXPLOR")


def audit(X: Ext):
    """ES1 audit (D-053): replay, first-principles ledger and classical-cost scaling. Validation, not a test."""
    s, a = "es1_audit_D053.json", src("es1_audit_D053.json")
    if not (a["A_code_identity"]["match_D049"] and a["B_replay"]["all_identical"]):
        raise ValueError("ES1 audit did not pass; refusing to typeset it")
    X.m("EsReplayShards", f_int(len(a["B_replay"]["shards"])), len(a["B_replay"]["shards"]), s, "B_replay.shards (count, all identical)", "VALID")
    led = a["C_ledger"]
    for c, nm in (("n12", "Ntwelve"), ("n32", "Nthirtytwo")):
        k = [int(v) for v in led[c]["k_up_values"]]
        if len(k) != 1:
            raise ValueError("comparator batch count is not constant; text assumes it is")
        X.m(f"EsCompBatches{nm}", f_int(k[0]), k[0], s, f"C_ledger.{c}.k_up_values (single value)", "VALID")
    lo = led["n32"]["u_ratio_lower"]
    X.m("EsUratioLower", f"{lo:.2f}", lo, s, "C_ledger.n32.u_ratio_lower", "VALID")
    s2, p = "es_profile_D053.json", src("es_profile_D053.json")["decoder_microbench"]
    X.m("EsScaleBlSlope", f"{p['loglog_slope']['awqpe_bl']:.2f}", p["loglog_slope"]["awqpe_bl"], s2, "decoder_microbench.loglog_slope.awqpe_bl", "VALID")
    X.m("EsScaleFaithSlope", f"{p['loglog_slope']['faithful']:.2f}", p["loglog_slope"]["faithful"], s2, "decoder_microbench.loglog_slope.faithful", "VALID")
    X.m("EsScaleNmin", f_int(min(p["n"])), min(p["n"]), s2, "decoder_microbench.n (min)", "VALID")
    X.m("EsScaleNmax", f_int(max(p["n"])), max(p["n"]), s2, "decoder_microbench.n (max)", "VALID")


def d1(X: Ext):
    s, d = "d1_decoder_ceiling_EXPLORATORY.json", src("d1_decoder_ceiling_EXPLORATORY.json")
    X.m("DoneShards", f_int(d["shards"]), d["shards"], s, "shards (replayed, all stored columns reproduced)", "EXPLOR")
    rows = []
    for e, r in d["by_eps"].items():
        p = EPS[e]
        for q, k in (("Qone", "Q1_cellmapF_minus_cellmapShots"), ("Qtwo", "Q2_bl_minus_cellmapF"), ("Qthree", "Q3_cellmapShots_minus_faithfulShots")):
            X.m(f"Done{q}{p}", f_pts(r[k]["est_pts"]), r[k]["est_pts"], s, f"by_eps[{e}].{k}.est_pts", "EXPLOR")
            X.m(f"Done{q}CILo{p}", f_pts(r[k]["ci95_pts"][0]), r[k]["ci95_pts"][0], s, f"by_eps[{e}].{k}.ci95_pts[0]", "EXPLOR")
            X.m(f"Done{q}CIHi{p}", f_pts(r[k]["ci95_pts"][1]), r[k]["ci95_pts"][1], s, f"by_eps[{e}].{k}.ci95_pts[1]", "EXPLOR")
        for nm, k in (("CellF", "cellmap_F"), ("CellShots", "cellmap_shots"), ("Bl", "bl_F"), ("Faith", "faithful_shots"), ("DtwoF", "d2_F")):
            X.m(f"Done{nm}{p}", f_prob(r["rates"][k]), r["rates"][k], s, f"by_eps[{e}].rates.{k}", "EXPLOR")
        X.m(f"DoneQtwoSFour{p}", f_pts(r["by_stratum"]["S4_uniform"]["Q2"]), r["by_stratum"]["S4_uniform"]["Q2"], s,
            f"by_eps[{e}].by_stratum.S4_uniform.Q2", "EXPLOR")
        rows.append((e, r))
    # Per register (descriptive): the grid cell masses are a 2^refine-point quadrature, coarser at n=16.
    bc = d["by_eps"]["0.9"]["by_cell"]
    for c, nm in (("n12", "Ntwelve"), ("n16", "Nsixteen")):
        X.m(f"DoneRefine{nm}", f_int(bc[c]["likelihood_refine"]), bc[c]["likelihood_refine"], s, f"by_eps[0.9].by_cell.{c}.likelihood_refine", "EXPLOR")
        for q, k in (("Qone", "Q1"), ("Qtwo", "Q2")):
            r = bc[c][k]
            X.m(f"Done{q}{nm}", f_pts(r["est_pts"]), r["est_pts"], s, f"by_eps[0.9].by_cell.{c}.{k}.est_pts", "EXPLOR")
            X.m(f"Done{q}CILo{nm}", f_pts(r["ci95_pts"][0]), r["ci95_pts"][0], s, f"by_eps[0.9].by_cell.{c}.{k}.ci95_pts[0]", "EXPLOR")
            X.m(f"Done{q}CIHi{nm}", f_pts(r["ci95_pts"][1]), r["ci95_pts"][1], s, f"by_eps[0.9].by_cell.{c}.{k}.ci95_pts[1]", "EXPLOR")
        X.m(f"DoneQtwoSFour{nm}", f_pts(bc[c]["Q2_S4_pts"]), bc[c]["Q2_S4_pts"], s, f"by_eps[0.9].by_cell.{c}.Q2_S4_pts", "EXPLOR")
    body = [f"{EPSTEX[e]} & {f_prob(r['rates']['faithful_shots'])} & {f_prob(r['rates']['cellmap_shots'])} & {f_prob(r['rates']['bl_F'])} & "
            f"{f_prob(r['rates']['cellmap_F'])} & {f_pts(r['Q1_cellmapF_minus_cellmapShots']['est_pts'])} & "
            f"{f_pts(r['Q2_bl_minus_cellmapF']['est_pts'])} & {f_pts(r['Q3_cellmapShots_minus_faithfulShots']['est_pts'])}" for e, r in rows]
    X.t("tab_S_D1", tab(
        "Frozen-grid cell-MAP on the E1 data, first analysis \\EXPLOR{} (superseded by the refined analysis of Table~\\ref{tab:SD1R}; post hoc, analysis-only replay of the frozen E1 run; every stored column "
        f"of all {X.macros['DoneShards']['text']} shards reproduced exactly). Exact-numerator success of faithful \\awqpe{{}} and "
        "of the Bayes cell-MAP decoder on the shots-only comparator, and of \\awqpebl{} and cell-MAP on F-ext. "
        "Q1 = cell-MAP(F-ext) $-$ cell-MAP(shots); Q2 = \\awqpebl{} $-$ cell-MAP on F-ext; Q3 = cell-MAP $-$ faithful on shots "
        "(points). Cell-MAP takes cell masses from the frozen likelihood grid ($2^r$ points per cell; $r=3$ at $n=12$, "
        "$r=2$ at $n=16$). It approximates the Bayes decoder under the uniform prior closely at $n=12$ and less closely at "
        "$n=16$; E1 phases come from enriched strata.",
        "tab:SD1", "lrrrrrrr", "$\\varepsilon$ & Faithful (shots) & Cell-MAP (shots) & \\awqpebl{} (F) & Cell-MAP (F) & Q1 & Q2 & Q3",
        body, wide=True), [s], "EXPLOR")


def d1r(X: Ext):
    """D1-R (D-052): quadrature-refined cell-MAP on the replayed E1 data, with its Gauss-Legendre validation. EXPLORATORY."""
    s, d = "d1r_ceiling_convergence_EXPLORATORY.json", src("d1r_ceiling_convergence_EXPLORATORY.json")
    s2, gl = "d1r_gl_check_EXPLORATORY.json", src("d1r_gl_check_EXPLORATORY.json")
    rt = d["runtime"]
    X.m("DrShards", f_int(d["shards"]), d["shards"], s, "shards (replayed; stored E1 and D1 columns reproduced)", "EXPLOR")
    X.m("DrCpuHours", f"{rt['cpu_seconds_sum_of_shards'] / 3600:.0f}", rt["cpu_seconds_sum_of_shards"] / 3600, s, "runtime.cpu_seconds_sum_of_shards / 3600", "EXPLOR")
    X.m("DrWallHours", f"{rt['wall_seconds'] / 3600:.1f}", rt["wall_seconds"] / 3600, s, "runtime.wall_seconds / 3600", "EXPLOR")
    X.m("DrPeakGB", f"{rt['peak_mem_mb_max'] / 1024:.1f}", rt["peak_mem_mb_max"] / 1024, s, "runtime.peak_mem_mb_max / 1024", "EXPLOR")
    X.m("DrWorkers", f_int(rt["workers"]), rt["workers"], s, "runtime.workers", "EXPLOR")
    ch = max(max(r["mid_winner_changes"].values()) for r in d["by_n"].values())
    X.m("DrMidChangesMax", f_int(ch), ch, s, "max over registers and paths of by_n.*.mid_winner_changes", "EXPLOR")
    X.m("DrTrialsValid", f_int(d["by_n"]["n16"]["trials_valid"]), d["by_n"]["n16"]["trials_valid"], s, "by_n.n16.trials_valid", "EXPLOR")
    body = []
    for c, nm in (("n12", "Ntwelve"), ("n16", "Nsixteen")):
        r = d["by_n"][c]
        top = str(max(int(k) for k in r["levels"]))
        conv = r["converged_level"]
        X.m(f"DrConv{nm}", "none" if conv is None else f_int(conv), conv, s, f"by_n.{c}.converged_level (D-052 criterion)", "EXPLOR")
        X.m(f"DrTop{nm}", f_int(int(top)), int(top), s, f"by_n.{c}.levels (max)", "EXPLOR")
        L, Q = r["levels"][top], r["Q"][top]
        X.m(f"DrCellF{nm}", f_prob(L["cellF_mid"]), L["cellF_mid"], s, f"by_n.{c}.levels[{top}].cellF_mid", "EXPLOR")
        X.m(f"DrCellS{nm}", f_prob(L["cellS_mid"]), L["cellS_mid"], s, f"by_n.{c}.levels[{top}].cellS_mid", "EXPLOR")
        X.m(f"DrBl{nm}", f_prob(r["bl_rate"]["0.9"]), r["bl_rate"]["0.9"], s, f"by_n.{c}.bl_rate[0.9]", "EXPLOR")
        X.m(f"DrGridAgree{nm}", f"{100 * L['agree_F']:.2f}",100 * L["agree_F"], s, f"by_n.{c}.levels[{top}].agree_F (percent)", "EXPLOR")
        for q, k in (("Qone", "Q1_mid"), ("Qtwo", "Q2_mid_0.9"), ("QtwoSafe", "Q2_mid_eps_safe"),
                     ("Qfour", "Q4_bl_minus_cellS_mid_0.9")):
            v = Q[k]
            X.m(f"Dr{q}{nm}", f_pts(v["est_pts"]), v["est_pts"], s, f"by_n.{c}.Q[{top}].{k}.est_pts", "EXPLOR")
            X.m(f"Dr{q}CILo{nm}", f_pts(v["ci95_pts"][0]), v["ci95_pts"][0], s, f"by_n.{c}.Q[{top}].{k}.ci95_pts[0]", "EXPLOR")
            X.m(f"Dr{q}CIHi{nm}", f_pts(v["ci95_pts"][1]), v["ci95_pts"][1], s, f"by_n.{c}.Q[{top}].{k}.ci95_pts[1]", "EXPLOR")
        X.m(f"DrQtwoSFour{nm}", f_pts(Q["Q2_mid_0.9_S4_pts"]), Q["Q2_mid_0.9_S4_pts"], s, f"by_n.{c}.Q[{top}].Q2_mid_0.9_S4_pts", "EXPLOR")
        X.m(f"DrQoneSFour{nm}", f_pts(Q["Q1_mid_S4_pts"]), Q["Q1_mid_S4_pts"], s, f"by_n.{c}.Q[{top}].Q1_mid_S4_pts", "EXPLOR")
        nn = "$n=12$" if c == "n12" else "$n=16$"
        for R in sorted(r["levels"], key=int):
            Lr, Qr = r["levels"][R], r["Q"][R]
            body.append(f"{nn} & {R} & {100 * Lr['agree_F']:.2f} &{f_prob(Lr['cellF_grid'])} & {f_prob(Lr['cellF_mid'])} & "
                        f"{f_prob(Lr['cellS_mid'])} & {f_pts(Qr['Q1_mid']['est_pts'])} & {f_pts(Qr['Q2_mid_0.9']['est_pts'])}")
        g = gl["by_n"][c]
        mids = [v for k, v in g["agreement_with_gl128"].items() if k.endswith("_mid") and int(k[1:].split("_")[0]) in map(int, r["levels"])]
        X.m(f"DrGlMidAgree{nm}", f"{100 * min(mids):.0f}", 100 * min(mids), s2, f"by_n.{c}.agreement_with_gl128 (min over mid levels, percent)", "EXPLOR")
        X.m(f"DrGlTrials{nm}", f_int(g["trials_x_paths"]), g["trials_x_paths"], s2, f"by_n.{c}.trials_x_paths", "EXPLOR")
        X.m(f"DrGlGridAgreeLow{nm}", f"{100 * g['agreement_with_gl128'][f'R{min(map(int, r['levels']))}_grid']:.0f}",
            100 * g["agreement_with_gl128"][f"R{min(map(int, r['levels']))}_grid"], s2, f"by_n.{c}.agreement_with_gl128[R(min)_grid] (percent)", "EXPLOR")
    X.t("tab_S_D1R", tab(
        "Refined Bayes cell-MAP decoder on the E1 data \\EXPLOR{} (post hoc; D-052). Metric: \\exactmetric{}. Cell masses by quadrature with $2^R$ points "
        "per cell: the frozen grid rule (left-edge weighted) and the midpoint rule. Agreement: share of F-ext trials in "
        "which the two rules choose the same cell (\\%). Success of cell-MAP on F-ext (grid, mid) and on the shots-only path "
        "(mid); Q1 = cell-MAP(F-ext) $-$ cell-MAP(shots), Q2 = \\awqpebl{} $-$ cell-MAP(F-ext) at $\\varepsilon=0.9$, in "
        "points, both with the midpoint rule. The pre-declared convergence criterion (agreement $\\ge99.9\\%$ and a change "
        "below 0.05 points to the next level) was not met at any level, because the grid rule converges slowly on near-tie "
        "phases. Midpoint winners matched 128-node Gauss--Legendre quadrature in every sampled trial.",
        "tab:SD1R", "lrrrrrrr", "Register & $R$ & Agree. & Cell F (grid) & Cell F (mid) & Cell S (mid) & Q1 & Q2", body, wide=True),
        [s, s2], "EXPLOR")


def uniform(X: Ext):
    p5 = src("p5_test_regimes.csv")
    p5p = src("p5_test_primary.csv").set_index(["policy", "decoder"])
    e1 = {r["eps"]: r for r in src("blao_e1_confirmatory_D044.json")["E1"]}
    cb = {r["eps"]: r for r in src("blao_test_CB_confirmatory_D041.json")["C-B"]}
    es = src("es1_confirmatory_D049.json")["primary"]
    p8 = src("p8_test_strata.csv")
    label = {"awqpe": "\\awqpe{} ($0.9$)", "awqpe_eps_safe": "\\awqpe{} ($\\epssafe$)", "likelihood": "\\Dtwo{}"}
    rows = []
    for dec, nm in (("awqpe", "Nine"), ("awqpe_eps_safe", "Safe"), ("likelihood", "Dtwo")):
        sel = (p5.factor == "stratum") & (p5.policy == "eig_cell") & (p5.decoder == dec) & (p5.level == "S4_uniform")
        v = float(p5[sel]["mean"].iloc[0]) * 100
        X.m(f"UniPfive{nm}", f_pts(v), v, "p5_test_regimes.csv", f"factor=stratum,policy=eig_cell,decoder={dec},level=S4_uniform.mean*100", "DESCR")
        prim = float(p5p.loc[("eig_cell", dec), "diff_p_tol"]) * 100
        rows.append(f"P5 allocation, {label[dec]} & tolerance & {f_pts(prim)} & {f_pts(v)}")
    for e, nm in (("0.9", "Nine"), ("eps_safe", "Safe")):
        st = e1[e]["strata_descriptive"]["S4_uniform"]
        v = 100 * (st["p_bl_F"] - st["p_shots_F"])
        X.m(f"UniEone{nm}", f_pts(v), v, "blao_e1_confirmatory_D044.json", f"E1[eps={e}].strata_descriptive.S4_uniform.(p_bl_F-p_shots_F)*100", "DESCR")
        rows.append(f"E1, {EPSTEX[e]} & exact & {f_pts(e1[e]['delta_E_pts'])} & {f_pts(v)}")
    for e, nm in (("0.9", "Nine"), ("eps_safe", "Safe")):
        st = cb[e]["by_stratum_descriptive"]["S4_uniform"]
        v = 100 * (st["rescue"] - st["harm"]) / st["trials"]
        X.m(f"UniCB{nm}", f_pts(v), v, "blao_test_CB_confirmatory_D041.json", f"C-B[eps={e}].by_stratum_descriptive.S4_uniform.(rescue-harm)/trials*100", "DESCR")
        rows.append(f"C-B, {EPSTEX[e]} & exact & {f_pts(cb[e]['delta_pts'])} & {f_pts(v)}")
    for c in ("n12", "n32"):
        for e in ("0.9", "eps_safe"):
            r = es[f"{c}|{e}"]
            rows.append(f"ES1, $n={c[1:]}$, {EPSTEX[e]} & exact & {f_pts(r['delta_pts'])} & "
                        f"{f_pts(r['secondary_descriptive']['S4_uniform_upper']['delta_pts'])}")
    s4 = p8[(p8.stratum == "S4_uniform") & p8.arm.str.startswith("stop")]
    X.m("UniPeightMinCov", f_prob(float(s4.coverage.min())), float(s4.coverage.min()), "p8_test_strata.csv", "min coverage, stop arms, S4_uniform", "DESCR")
    X.t("tab_S_Uniform", tab(
        "Uniform-phase sensitivity \\EXPLOR{} (descriptive). Each row uses the metric of its own test (column 2), and "
        "tolerance rows are not comparable with exact-numerator rows. The primary estimands weight the pre-declared strata equally, "
        "and several strata over-represent boundary-hard or near-tie phases. Shown here is the effect restricted to the "
        "uniform stratum S4, which corresponds to a uniform prior on $\\varphi$, next to the primary estimate (points). "
        "S4 values are point estimates from committed per-stratum summaries; P6 has no per-stratum primary summary. "
        f"The minimum P8 stopping coverage in S4 is {X.macros['UniPeightMinCov']['text']}.",
        "tab:SUniform", "llrr", "Comparison & Metric & Primary & S4 only", rows),
        ["p5_test_regimes.csv", "p5_test_primary.csv", "blao_e1_confirmatory_D044.json", "blao_test_CB_confirmatory_D041.json",
         "es1_confirmatory_D049.json", "p8_test_strata.csv"], "EXPLOR")


def theory(X: Ext):
    for w, nm in (([4, 4], "FourFour"), ([4, 4, 4, 4], "FourFourFourFour"), ([2, 2, 2, 2], "TwoTwoTwoTwo"), ([4] * 8, "FourEight")):
        f = 100 * failure_measure(w, 0.9)
        X.m(f"FailNine{nm}", f_pts(f), f, ANALYTIC, f"F({w}, eps=0.9)*100", "VALID")
        if failure_measure(w, safe_epsilon(w)) != 0:
            raise AssertionError("Prop. 2 must give zero failures at eps_safe")
    X.m("EpsStarFourFour", f"{partition_epsilon_star([4, 4]):.4f}", partition_epsilon_star([4, 4]), ANALYTIC, "min_j eps*(k_j,m_j) for [4,4]", "VALID")


def build() -> Ext:
    X = Ext()
    es1(X)
    audit(X)
    d1(X)
    d1r(X)
    uniform(X)
    theory(X)
    return X


def render(X: Ext) -> dict:
    files = {}
    num = ["%% GENERATED by research/analysis/scripts/make_paper_c_assets_ext.py from committed summaries. Do not edit."]
    num += [f"\\newcommand{{\\{k}}}{{{v['text']}}}  % {v['evidence']}: {v['source']} :: {v['selector']}" for k, v in sorted(X.macros.items())]
    files["numbers_ext.tex"] = "\n".join(num) + "\n"
    for k, v in X.tables.items():
        files[f"{k}.tex"] = f"%% GENERATED ({k}); sources: {', '.join(v['sources'])}; evidence: {v['evidence']}\n" + v["tex"]
    used = sorted({v["source"] for v in X.macros.values() if v["source"] != ANALYTIC} | {s for t in X.tables.values() for s in t["sources"]})
    prov = {"generator": "research/analysis/scripts/make_paper_c_assets_ext.py", "generator_sha256": sha(Path(__file__)),
            "p_value_convention": "(b+1)/(N+1), N = 20000", "sources_sha256": {s: sha(TABLES / s) for s in used},
            "macros": {k: dict(v) for k, v in sorted(X.macros.items())},
            "tables": {k: {"sources": v["sources"], "evidence": v["evidence"]} for k, v in X.tables.items()}}
    files["ASSETS_EXT_PROVENANCE.json"] = json.dumps(prov, indent=1, default=float) + "\n"
    return files


def write_all(out: Path, clean: bool) -> dict:
    files = render(build())
    out.mkdir(parents=True, exist_ok=True)
    if clean:
        for name in files:
            (out / name).unlink(missing_ok=True)
    clash = [n for n in files if (out / n).exists()]
    if clash:
        raise SystemExit(f"REFUSED: extension assets exist ({', '.join(clash)}); use --clean to regenerate")
    for name, text in files.items():
        (out / name).write_text(text, encoding="utf-8", newline="\n")
    return files


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--clean", action="store_true")
    args = ap.parse_args()
    files = write_all(Path(args.out), args.clean)
    print(f"wrote {len(files)} files to {args.out}")


if __name__ == "__main__":
    main()
