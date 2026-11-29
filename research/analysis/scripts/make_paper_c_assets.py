"""Paper C numerical assets: numbers.tex macros, tables T1-T6 and supplementary tables, with provenance.

Downstream of the experiment freeze (D-046). Reads ONLY committed summary outputs in research/analysis/tables/
(whitelisted below; never raw shards, never research/results). Every macro and table records its source file,
selector and evidence class in Paper/C/generated/ASSETS_PROVENANCE.json, together with the sha256 of every source.

p-values (D-043): frozen P5-P9 and C-B summaries store Monte Carlo sign-flip p as b/N (N = 20,000). They are
converted to p = (b+1)/(N+1) and Holm is recomputed within each frozen primary family (after checking that Holm on
the stored values reproduces the stored adjusted column, which validates the family membership). The script aborts
if any significance decision changes. E1 and the P10a summaries already store (b+1)/(N+1).

Excluded by design (not reproducible from a frozen artefact; FREEZE_MANIFEST addendum): P10b depolarisation fit
R^2 as logged (0.94-0.975), the P10a pooled "132 clusters" result, the "200k-shot / 180-block" high-power check, and
P10a "KS p 0.72 / 480 blocks" (not in any committed table).

    python -m research.analysis.scripts.make_paper_c_assets            # refuses if any output exists
    python -m research.analysis.scripts.make_paper_c_assets --clean    # deletes ONLY generated Paper C assets first
    python -m research.analysis.scripts.make_paper_c_assets --out DIR  # e.g. a temporary directory (tests)
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from research.awqpe.runner.core import REPO_ROOT

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
DEFAULT_OUT = REPO_ROOT / "Paper" / "C" / "generated"
N_PERM = 20000
SOURCES = [  # the only files this script may read
    "p5_test_primary.csv", "p5_test_regimes.csv", "p6_test_primary_family.csv", "p6_test_rescue.csv",
    "p7_test_comparisons.csv", "p8_test_comparisons.csv", "p8_test_cells.csv", "p9_test_primary.csv",
    "p9_test_coverage.csv", "p10a_distribution.csv", "p10a_end_to_end.csv", "p10b_summary_FROZEN.json",
    "p10a_replication_summary_FROZEN.json", "blao_validation_v1_v6.json", "blao_validation_v7.json",
    "blao_dev_summary_v2_D040.json", "blao_dev_D4_overlap_budget.csv", "blao_test_CB_confirmatory_D041.json",
    "blao_e1_confirmatory_D044.json", "cb_d2_vs_bl_EXPLORATORY.json",
]
EXCLUDED = {
    "P10b depolarization fit R^2 0.94-0.975 (RESULTS_LOG)": "not reproducible from the frozen run (recomputed 0.82-0.86; method unrecorded)",
    "P10a pooled 132 clusters (RESULTS_LOG)": "frozen runs contain 144 clusters; only the 144-cluster recomputation is generated, labeled",
    "200k-shot / 180-block high-power check": "UNAVAILABLE: no frozen artifact contains it",
    "P10a KS p 0.72 / 480 blocks (RESULTS_LOG)": "not in any committed P10a table",
}
CELL = {"4-4-4": "Ntwelve", "4-4-4-4": "Nsixteen"}
EPS = {"0.9": "Nine", "eps_safe": "Safe"}
S0_WORD = {"2": "Two", "4": "Four", "8": "Eight"}


# ---------------------------------------------------------------------------------------------------------- I/O
def src(name: str):
    if name not in SOURCES:
        raise ValueError(f"{name} is not a whitelisted frozen summary")
    path = TABLES / name
    return json.loads(path.read_text(encoding="utf-8")) if name.endswith(".json") else pd.read_csv(path)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------- formatting
def f_pts(x, d=2):
    s = f"{x:.{d}f}"
    return s.replace("-", "$-$") if s.startswith("-") else s


def f_prob(x, d=3):
    return f"{x:.{d}f}"


def f_int(n):
    return f"{int(n):,}".replace(",", "{,}")


def f_p(p):
    """p-value text for math mode (never 0)."""
    if p <= 0:
        raise ValueError("p = 0 is never reported (D-043)")
    if p >= 0.001:
        return f"{p:.3f}" if p < 0.9995 else "1.000"
    m, e = f"{p:.1e}".split("e")
    return f"{m}\\times10^{{{int(e)}}}"


def corrected_p(p_stored: float) -> float:
    b = round(p_stored * N_PERM)
    if abs(b - p_stored * N_PERM) > 1e-6:
        raise ValueError(f"stored p {p_stored} is not b/{N_PERM}")
    return (b + 1) / (N_PERM + 1)


def holm(p: dict) -> dict:
    keys = sorted(p, key=lambda k: p[k])
    out, run, m = {}, 0.0, len(keys)
    for i, k in enumerate(keys):
        run = max(run, min(1.0, (m - i) * p[k]))
        out[k] = run
    return out


def family_holm(df: pd.DataFrame, p_col: str, holm_col: str, label: str) -> pd.DataFrame:
    """Verify the stored Holm column, then attach D-043 corrected p and Holm; abort if a decision flips."""
    d = df.copy().reset_index(drop=True)
    stored = holm({i: float(v) for i, v in d[p_col].items()})
    for i, v in stored.items():
        if abs(v - float(d.loc[i, holm_col])) > 1e-9:
            raise AssertionError(f"{label}: stored Holm column not reproduced (row {i}); family membership unclear")
    d["p_corr"] = [corrected_p(float(v)) for v in d[p_col]]
    hc = holm(dict(enumerate(d["p_corr"])))
    d["holm_corr"] = [hc[i] for i in range(len(d))]
    flips = int(((d[holm_col] < 0.05) != (d["holm_corr"] < 0.05)).sum())
    if flips:
        raise AssertionError(f"{label}: {flips} significance decisions change under D-043 correction")
    return d


# ------------------------------------------------------------------------------------------------------ registry
class Assets:
    def __init__(self):
        self.macros, self.tables = {}, {}

    def m(self, name, text, raw, source, selector, evidence):
        if not name.isalpha():
            raise ValueError(f"macro name must be letters only: {name}")
        if name in self.macros:
            raise ValueError(f"duplicate macro {name}")
        if source not in SOURCES:
            raise ValueError(f"{name}: source {source} not whitelisted")
        self.macros[name] = {"text": str(text), "raw": raw, "source": source, "selector": selector, "evidence": evidence}

    def t(self, name, tex, sources, evidence):
        self.tables[name] = {"tex": tex, "sources": sources, "evidence": evidence}


# ---------------------------------------------------------------------------------------------------- sections
def e1(A: Assets):
    s = "blao_e1_confirmatory_D044.json"
    r = src(s)
    for row in r["E1"]:
        e, o = EPS[row["eps"]], row["overall_descriptive"]
        sel = f"E1[eps={row['eps']}]"
        A.m(f"EoneDelta{e}", f_pts(row["delta_E_pts"]), row["delta_E_pts"], s, sel + ".delta_E_pts", "CONF")
        A.m(f"EoneCILo{e}", f_pts(row["ci95_pts"][0]), row["ci95_pts"][0], s, sel + ".ci95_pts[0]", "CONF")
        A.m(f"EoneCIHi{e}", f_pts(row["ci95_pts"][1]), row["ci95_pts"][1], s, sel + ".ci95_pts[1]", "CONF")
        A.m(f"EoneNinetyLo{e}", f_pts(row["ci90_pts"][0]), row["ci90_pts"][0], s, sel + ".ci90_pts[0]", "CONF")
        A.m(f"EoneNinetyHi{e}", f_pts(row["ci90_pts"][1]), row["ci90_pts"][1], s, sel + ".ci90_pts[1]", "CONF")
        A.m(f"EoneP{e}", f_p(row["p_one_sided"]), row["p_one_sided"], s, sel + ".p_one_sided ((b+1)/(N+1))", "CONF")
        A.m(f"EoneHolm{e}", f_p(row["p_holm"]), row["p_holm"], s, sel + ".p_holm", "CONF")
        A.m(f"EoneDecision{e}", row["decision"], row["decision"], s, sel + ".decision", "CONF")
        for k, nm in (("p_bl_F", "Pbl"), ("p_shots_F", "Pshots"), ("p_ext_F", "Pext"), ("p_gext_G", "PgextG"), ("p_shots_G", "PshotsG"),
                      ("p_d2_F", "PdtwoF"), ("p_d2_shots_F", "PdtwoShots")):
            ev = "CONF" if k in ("p_bl_F", "p_shots_F") else ("EXPLOR" if "d2" in k else "DESCR")
            A.m(f"Eone{nm}{e}", f_prob(o[k]), o[k], s, sel + f".overall_descriptive.{k}", ev)
        A.m(f"EoneRescue{e}", f_int(o["rescue_vs_shots"]), o["rescue_vs_shots"], s, sel + ".overall_descriptive.rescue_vs_shots", "DESCR")
        A.m(f"EoneHarm{e}", f_int(o["harm_vs_shots"]), o["harm_vs_shots"], s, sel + ".overall_descriptive.harm_vs_shots", "DESCR")
        for w, cn in CELL.items():
            c = row["cells_descriptive"][w]
            A.m(f"EoneDelta{e}{cn}", f_pts(c["delta_E_pts_cluster"]), c["delta_E_pts_cluster"], s, sel + f".cells_descriptive[{w}].delta_E_pts_cluster", "DESCR")
    o = r["E1"][0]["overall_descriptive"]
    A.m("EoneTrials", f_int(o["trials"]), o["trials"], s, "E1[0].overall_descriptive.trials", "CONF")
    A.m("EoneExclusions", f_int(o["invalid_F"]), o["invalid_F"], s, "E1[0].overall_descriptive.invalid_F", "CONF")
    A.m("EoneUratio", f"{o['mean_u_ratio_shots_over_F']:.2f}", o["mean_u_ratio_shots_over_F"], s, "E1[0].overall_descriptive.mean_u_ratio_shots_over_F", "DESCR")
    if o["invalid_F"] != 0 or o["trials"] != 39090:
        raise AssertionError("E1 trial accounting differs from the frozen record")


def cb(A: Assets):
    s = "blao_test_CB_confirmatory_D041.json"
    r = src(s)
    rows = {row["eps"]: row for row in r["C-B"]}
    pc = {e: corrected_p(rows[e]["p_one_sided"]) for e in rows}
    hc = holm(pc)
    for eps, row in rows.items():
        e, sel = EPS[eps], f"C-B[eps={eps}]"
        if (row["p_holm"] < 0.05) != (hc[eps] < 0.05) or row["decision"] != "PASS":
            raise AssertionError("C-B decision changed under D-043")
        A.m(f"CBDelta{e}", f_pts(row["delta_pts"]), row["delta_pts"], s, sel + ".delta_pts", "CONF")
        A.m(f"CBCILo{e}", f_pts(row["ci95_pts"][0]), row["ci95_pts"][0], s, sel + ".ci95_pts[0]", "CONF")
        A.m(f"CBCIHi{e}", f_pts(row["ci95_pts"][1]), row["ci95_pts"][1], s, sel + ".ci95_pts[1]", "CONF")
        A.m(f"CBNinetyHi{e}", f_pts(row["ci90_pts"][1]), row["ci90_pts"][1], s, sel + ".ci90_pts[1]", "CONF")
        A.m(f"CBP{e}", f_p(pc[eps]), pc[eps], s, sel + ".p_one_sided -> (b+1)/(N+1)", "CONF")
        A.m(f"CBHolm{e}", f_p(hc[eps]), hc[eps], s, sel + ".Holm over eps of (b+1)/(N+1)", "CONF")
        A.m(f"CBDecision{e}", row["decision"], row["decision"], s, sel + ".decision", "CONF")
        A.m(f"CBPext{e}", f_prob(row["p_ext_exact"]), row["p_ext_exact"], s, sel + ".p_ext_exact", "CONF")
        A.m(f"CBPbl{e}", f_prob(row["p_bl_exact"]), row["p_bl_exact"], s, sel + ".p_bl_exact", "CONF")
        A.m(f"CBRescue{e}", f_int(row["rescue"]), row["rescue"], s, sel + ".rescue", "DESCR")
        A.m(f"CBHarm{e}", f_int(row["harm"]), row["harm"], s, sel + ".harm", "DESCR")
        for w, cn in CELL.items():
            c = row["cells"][w]
            A.m(f"CBDelta{e}{cn}", f_pts(c["p_diff_pts"]), c["p_diff_pts"], s, sel + f".cells[{w}].p_diff_pts", "DESCR")
        b = row["band_localisation"]["harm"]
        A.m(f"CBHarmLoBand{e}", f_int(b["lo_band"]), b["lo_band"], s, sel + ".band_localisation.harm.lo_band", "EXPLOR")
        A.m(f"CBHarmHiBand{e}", f_int(b["hi_band"]), b["hi_band"], s, sel + ".band_localisation.harm.hi_band", "EXPLOR")
        A.m(f"CBHarmOutside{e}", f_int(b["other"]), b["other"], s, sel + ".band_localisation.harm.other", "EXPLOR")
    A.m("CBTrials", f_int(rows["0.9"]["trials"]), rows["0.9"]["trials"], s, "C-B[eps=0.9].trials", "CONF")
    s2 = "cb_d2_vs_bl_EXPLORATORY.json"
    for row in src(s2)["rows"]:
        e, sel = EPS[row["eps"]], f"rows[eps={row['eps']}]"
        A.m(f"CBDtwoDelta{e}", f_pts(row["delta_bl_minus_d2_pts"]), row["delta_bl_minus_d2_pts"], s2, sel + ".delta_bl_minus_d2_pts", "EXPLOR")
        A.m(f"CBDtwoCILo{e}", f_pts(row["ci95_pts"][0]), row["ci95_pts"][0], s2, sel + ".ci95_pts[0]", "EXPLOR")
        A.m(f"CBDtwoCIHi{e}", f_pts(row["ci95_pts"][1]), row["ci95_pts"][1], s2, sel + ".ci95_pts[1]", "EXPLOR")
        A.m(f"CBPdtwo{e}", f_prob(row["p_d2"]), row["p_d2"], s2, sel + ".p_d2", "EXPLOR")
    return hc


def blao_dev_validation(A: Assets):
    s = "blao_dev_summary_v2_D040.json"
    r = src(s)
    for row in r["D3"]["rows"]:
        nm = f"DthreeAone{row['mechanism'].capitalize()}{CELL[row['cell']]}"
        A.m(nm, f_prob(row["A1"], 4), row["A1"], s, f"D3.rows[{row['mechanism']},{row['cell']}].A1", "DEVONLY")
        A.m(nm + "Lo", f_prob(row["ci95_percentile"][0], 4), row["ci95_percentile"][0], s, f"D3.rows[{row['mechanism']},{row['cell']}].ci95_percentile[0]", "DEVONLY")
    prim = next(x for x in r["trackA"]["bridge"] if x["bracket"] == "primary_conservative")
    A.m("TrackABridgeDelta", f_pts(prim["delta_pts"], 3), prim["delta_pts"], s, "trackA.bridge[primary_conservative].delta_pts", "DEVONLY")
    A.m("TrackABridgeNinetyHi", f_pts(prim["ci90_pts"][1], 3), prim["ci90_pts"][1], s, "trackA.bridge[primary_conservative].ci90_pts[1]", "DEVONLY")
    A.m("TrackABridgeDiscordant", f_int(prim["discordant"]), prim["discordant"], s, "trackA.bridge[primary_conservative].discordant", "DEVONLY")
    for row in r["trackB"]:
        A.m(f"DevBDelta{EPS[row['eps']]}", f_pts(row["delta_pts"]), row["delta_pts"], s, f"trackB[eps={row['eps']}].delta_pts", "DEVONLY")
    v = src("blao_validation_v1_v6.json")
    for k, nm, fld in (("V0_harness", "VzeroChecked", "checked"), ("V1", "VoneChecked", "checked"), ("V2", "VtwoChecked", "checked_ext_substitutions"),
                       ("V3", "VthreePhases", "failure_phases"), ("V5", "VfiveChecked", "checked"), ("V6", "VsixPhases", "phases")):
        if not v[k].get("pass", True):
            raise AssertionError(f"{k} not PASS in the frozen validation record")
        A.m(nm, f_int(v[k][fld]), v[k][fld], "blao_validation_v1_v6.json", f"{k}.{fld}", "VALID")
    v7 = src("blao_validation_v7.json")["cells"]
    margins = [c["net_R_minus_H"] for c in v7]
    n_ok = sum(bool(c["gate_R_ge_H"]) for c in v7)
    A.m("VsevenCells", f_int(len(v7)), len(v7), "blao_validation_v7.json", "len(cells)", "VALID")
    A.m("VsevenCellsRgeH", f_int(n_ok), n_ok, "blao_validation_v7.json", "sum(cells.gate_R_ge_H)", "VALID")
    A.m("VsevenMinMargin", f"{min(margins):.4f}", min(margins), "blao_validation_v7.json", "min(cells.net_R_minus_H)", "VALID")
    return r, v7


def p5(A: Assets):
    s = "p5_test_primary.csv"
    d = src(s)
    prim = family_holm(d[d.family == "primary"], "p_signflip", "p_holm_primary", "P5 primary")
    dec = {"awqpe": "Nine", "awqpe_eps_safe": "Safe", "likelihood": "Dtwo"}
    for _, r in prim.iterrows():
        k, sel = dec[r.decoder], f"policy=eig_cell,decoder={r.decoder}"
        A.m(f"PfiveEigDelta{k}", f_pts(100 * r.diff_p_tol), 100 * r.diff_p_tol, s, sel + ".diff_p_tol*100", "CONF")
        A.m(f"PfiveEigCILo{k}", f_pts(100 * r.ci_lo), 100 * r.ci_lo, s, sel + ".ci_lo*100", "CONF")
        A.m(f"PfiveEigCIHi{k}", f_pts(100 * r.ci_hi), 100 * r.ci_hi, s, sel + ".ci_hi*100", "CONF")
        A.m(f"PfiveEigHolm{k}", f_p(r.holm_corr), r.holm_corr, s, sel + ".Holm of (b+1)/(N+1)", "CONF")
        A.m(f"PfiveEigEff{k}", f"{r.efficiency_vs_oracle:.2f}", r.efficiency_vs_oracle, s, sel + ".efficiency_vs_oracle", "DESCR")
    for _, r in d[d.policy == "fisher"].iterrows():
        k, sel = dec[r.decoder], f"policy=fisher,decoder={r.decoder}"
        A.m(f"PfiveFisherDelta{k}", f_pts(100 * r.diff_p_tol), 100 * r.diff_p_tol, s, sel + ".diff_p_tol*100", "CONF")
        A.m(f"PfiveFisherCILo{k}", f_pts(100 * r.ci_lo), 100 * r.ci_lo, s, sel + ".ci_lo*100", "CONF")
        A.m(f"PfiveFisherCIHi{k}", f_pts(100 * r.ci_hi), 100 * r.ci_hi, s, sel + ".ci_hi*100", "CONF")
        A.m(f"PfiveFisherP{k}", f_p(corrected_p(r.p_signflip)), corrected_p(r.p_signflip), s, sel + ".p_signflip -> (b+1)/(N+1)", "CONF")
    A.m("PfiveClusters", f_int(prim.phases.iloc[0]), int(prim.phases.iloc[0]), s, "primary.phases", "CONF")
    g = src("p5_test_regimes.csv")
    g = g[(g.policy == "eig_cell") & (g.factor == "S0")]
    for _, r in g.iterrows():
        A.m(f"PfiveRegimeSzero{S0_WORD[str(r.level)]}{dec[r.decoder]}", f_pts(100 * r["mean"]), 100 * r["mean"],
            "p5_test_regimes.csv", f"eig_cell,S0={r.level},decoder={r.decoder}.mean*100", "DESCR")
    return prim


def p6(A: Assets):
    s = "p6_test_primary_family.csv"
    d = family_holm(src(s), "p_signflip", "p_holm_primary_family", "P6 primary")
    nm = {("bridge_s1_A2", "likelihood"): "DtwoBridge", ("ext_v1_eig_A2", "likelihood"): "DtwoExt",
          ("ext_v1_gated_A2", "awqpe_ext"): "ExtNine", ("ext_v1_gated_A1", "awqpe_eps_safe_ext"): "ExtSafe"}
    for _, r in d.iterrows():
        k, sel = nm[(r.variant, r.decoder)], f"variant={r.variant},decoder={r.decoder}"
        A.m(f"Psix{k}Delta", f_pts(100 * r.diff_p_tol), 100 * r.diff_p_tol, s, sel + ".diff_p_tol*100", "CONF")
        A.m(f"Psix{k}CILo", f_pts(100 * r.ci_lo), 100 * r.ci_lo, s, sel + ".ci_lo*100", "CONF")
        A.m(f"Psix{k}CIHi", f_pts(100 * r.ci_hi), 100 * r.ci_hi, s, sel + ".ci_hi*100", "CONF")
        A.m(f"Psix{k}Holm", f_p(r.holm_corr), r.holm_corr, s, sel + ".Holm of (b+1)/(N+1)", "CONF")
    resc = src("p6_test_rescue.csv")
    sums = resc.groupby(["variant", "decoder", "diagnostic", "failure_type"])[["p5_failures", "shots_only", "overlap_only", "both", "neither"]].sum()
    pick = {"ExtDecLim": ("ext_v1_gated_A2", "awqpe_ext", "oracle_capability", "decoder_limited"),
            "DtwoExt": ("ext_v1_eig_A2", "likelihood", "oracle_capability", "shot_fixable_class"),
            "DtwoBridge": ("bridge_s1_A2", "likelihood", "oracle_capability", "shot_fixable_class")}
    expect = {"ExtDecLim": (183, 14, 122, 17, 30), "DtwoExt": (163, 11, 48, 97, 7), "DtwoBridge": (163, 5, 45, 103, 10)}
    for k, key in pick.items():
        row = sums.loc[key]
        vals = tuple(int(row[c]) for c in ("p5_failures", "shots_only", "overlap_only", "both", "neither"))
        if vals != expect[k]:
            raise AssertionError(f"P6 rescue {k}: {vals} != committed record {expect[k]}")
        for c, lab in zip(("p5_failures", "shots_only", "overlap_only", "both", "neither"), ("Failures", "ShotsOnly", "OverlapOnly", "Both", "Neither")):
            A.m(f"PsixRescue{k}{lab}", f_int(row[c]), int(row[c]), "p6_test_rescue.csv", f"sum over strata/n of {key}.{c}", "DESCR")
    return d


def p7(A: Assets):
    s = "p7_test_comparisons.csv"
    raw = src(s)
    d = family_holm(raw[raw.family == "primary"], "p_shots", "p_holm", "P7 primary")
    pct = 100 * d.d_shots / d.ref_shots
    A.m("PsevenCells", f_int(len(d)), len(d), s, "primary rows", "CONF")
    A.m("PsevenPositive", f_int(int(d.positive.sum())), int(d.positive.sum()), s, "primary.positive (stored)", "CONF")
    A.m("PsevenSavingMin", f_pts(pct.min(), 1), pct.min(), s, "min(100*d_shots/ref_shots) over primary", "DESCR")
    A.m("PsevenSavingMax", f_pts(pct.max(), 1), pct.max(), s, "max(100*d_shots/ref_shots) over primary", "DESCR")
    border = d[d.positive.astype(bool) & (d.holm_corr >= 0.01) & (d.holm_corr < 0.05)]
    A.m("PsevenBorderline", f_int(len(border)), len(border), s, "positive primary cells significant at 0.05 but not at 0.01 (0.01 <= Holm(corrected) < 0.05)", "CONF")
    return d


def p8(A: Assets):
    s = "p8_test_comparisons.csv"
    raw = src(s)
    d = family_holm(raw[raw.family == "primary"], "p_shots", "p_holm", "P8 primary")
    cells = src("p8_test_cells.csv")
    stop = cells[cells.arm.str.startswith("stop")]
    A.m("PeightStopCells", f_int(len(stop)), len(stop), "p8_test_cells.csv", "arm startswith stop", "CONF")
    A.m("PeightMinCoverage", f_prob(stop.coverage.min()), stop.coverage.min(), "p8_test_cells.csv", "min coverage over stop cells", "CONF")
    A.m("PeightCellsBelow", f_int(int((stop.coverage < 0.95).sum())), int((stop.coverage < 0.95).sum()), "p8_test_cells.csv", "count coverage<0.95 over stop cells", "CONF")
    pos = d[d.positive.astype(bool)]
    pct = 100 * pos.d_shots / pos.ref_shots
    A.m("PeightPrimaryCells", f_int(len(d)), len(d), s, "primary rows", "CONF")
    A.m("PeightPositive", f_int(len(pos)), len(pos), s, "primary.positive (stored)", "CONF")
    A.m("PeightSavingMin", f_pts(pct.min(), 0), pct.min(), s, "min(100*d_shots/ref_shots) over positive primary", "CONF")
    A.m("PeightSavingMax", f_pts(pct.max(), 0), pct.max(), s, "max(100*d_shots/ref_shots) over positive primary", "CONF")
    coarse = d[(d.tau_exp <= 4) & (d.d_shots < 0)]
    A.m("PeightCoarseCostMin", f_pts(-coarse.d_shots.max()), -coarse.d_shots.max(), s, "min extra shots, primary tau_exp<=4 with d_shots<0", "DESCR")
    A.m("PeightCoarseCostMax", f_pts(-coarse.d_shots.min()), -coarse.d_shots.min(), s, "max extra shots, primary tau_exp<=4 with d_shots<0", "DESCR")
    return d


def p9(A: Assets):
    s = "p9_test_primary.csv"
    raw = src(s)
    allp = family_holm(raw, "p", "p_holm", "P9 primary (36 cells, one Holm family per D-032)")
    fam = {f: g for f, g in allp.groupby("family")}
    f1, f2, f3 = fam["F1_aware_vs_awqpe_safe"], fam["F2_aware_vs_ideal_model"], fam["F3_stop_coverage_aware_vs_ideal"]
    A.m("PnineFoneMin", f_pts(f1.diff_pts.min(), 1), f1.diff_pts.min(), s, "F1.min(diff_pts)", "CONF")
    A.m("PnineFoneMax", f_pts(f1.diff_pts.max(), 1), f1.diff_pts.max(), s, "F1.max(diff_pts)", "CONF")
    for lab, f in (("Fone", f1), ("Ftwo", f2), ("Fthree", f3)):
        n = int((f.holm_corr < 0.05).sum())
        A.m(f"Pnine{lab}Sig", f_int(n), n, s, f"{lab}: count Holm(corrected)<0.05", "CONF")
    A.m("PnineCells", f_int(len(f1)), len(f1), s, "F1 rows", "CONF")
    big = f1[(f1.noise_id == "comb") & (f1.widths == "4-4-4-4")].iloc[0]
    A.m("PnineCombSixteenAware", f_pts(100 * big.p_tol, 1), 100 * big.p_tol, s, "F1[comb,4-4-4-4].p_tol*100", "CONF")
    A.m("PnineCombSixteenSafe", f_pts(100 * big.ref_p_tol, 1), 100 * big.ref_p_tol, s, "F1[comb,4-4-4-4].ref_p_tol*100", "CONF")
    cov = src("p9_test_coverage.csv")
    n_of = {"4-4": 8, "4-4-4": 12, "4-4-4-4": 16}
    prim = cov[cov.noise_id.isin(["ro03", "dp5", "jt02", "comb"]) & (cov.arm == cov.widths.map(lambda w: f"stop_tau{n_of[w]}"))]
    aw, idl = prim[prim.decoder == "likelihood_aware"], prim[prim.decoder == "likelihood_ideal"]
    sc = "p9_test_coverage.csv"
    A.m("PnineAwareMinCoverage", f_prob(aw.coverage.min()), aw.coverage.min(), sc, "primary stop_tau{n}, aware: min coverage", "CONF")
    A.m("PnineIdealBelow", f_int(int((idl.coverage < 0.95).sum())), int((idl.coverage < 0.95).sum()), sc, "primary stop_tau{n}, ideal: count coverage<0.95", "CONF")
    A.m("PnineAwareBelow", f_int(int((aw.coverage < 0.95).sum())), int((aw.coverage < 0.95).sum()), sc, "primary stop_tau{n}, aware: count coverage<0.95", "CONF")
    A.m("PninePrimaryStopCells", f_int(len(aw)), len(aw), sc, "primary stop_tau{n} cells per decoder", "CONF")
    jt = cov[(cov.noise_id == "jt04") & (cov.widths == "4-4-4-4") & (cov.arm == "stop_tau16")].set_index("decoder").coverage
    A.m("PnineStrongJitterIdeal", f_prob(jt["likelihood_ideal"]), jt["likelihood_ideal"], sc, "jt04,4-4-4-4,stop_tau16,ideal.coverage", "DESCR")
    A.m("PnineStrongJitterAware", f_prob(jt["likelihood_aware"]), jt["likelihood_aware"], sc, "jt04,4-4-4-4,stop_tau16,aware.coverage", "DESCR")
    return f1, prim


def p10(A: Assets):
    dist = src("p10a_distribution.csv")
    sd = "p10a_distribution.csv"
    A.m("PtenaBlocks", f_int(dist.blocks.sum()), int(dist.blocks.sum()), sd, "sum(blocks)", "VALID")
    mean_tv = float((dist.mean_tv * dist.blocks).sum() / dist.blocks.sum())
    A.m("PtenaMeanTV", f"{mean_tv:.4f}", mean_tv, sd, "blocks-weighted mean of mean_tv", "VALID")
    A.m("PtenaMaxTV", f"{dist.max_tv.max():.4f}", float(dist.max_tv.max()), sd, "max(max_tv)", "VALID")
    frac = float((dist.frac_p05 * dist.blocks).sum() / dist.blocks.sum())
    A.m("PtenaFracPfive", f"{frac:.3f}", frac, sd, "blocks-weighted frac_p05", "VALID")
    e2e = src("p10a_end_to_end.csv")
    A.m("PtenaEtoEMaxAbsZ", f"{e2e.z.abs().max():.2f}", float(e2e.z.abs().max()), "p10a_end_to_end.csv", "max|z| over cells", "VALID")
    sr = "p10a_replication_summary_FROZEN.json"
    rep = src(sr)
    for lab, key in (("Original", "original_post_hoc"), ("Replication", "replication"), ("Pooled", "pooled_both_runs")):
        x = rep["analyses"][key]["awqpe"]
        A.m(f"Ptena{lab}Delta", f_pts(x["diff_pts"]), x["diff_pts"], sr, f"analyses.{key}.awqpe.diff_pts", "VALID")
        A.m(f"Ptena{lab}P", f_p(x["p_two_sided"]), x["p_two_sided"], sr, f"analyses.{key}.awqpe.p_two_sided", "VALID")
        A.m(f"Ptena{lab}Clusters", f_int(x["clusters"]), x["clusters"], sr, f"analyses.{key}.awqpe.clusters", "VALID")
    if rep["analyses"]["pooled_both_runs"]["awqpe"]["clusters"] != 144:
        raise AssertionError("pooled P10a must be the 144-cluster frozen recomputation")
    sb = "p10b_summary_FROZEN.json"
    b = src(sb)
    A.m("PtenbReadoutTests", f_int(b["readout"]["tests"]), b["readout"]["tests"], sb, "readout.tests", "VALID")
    A.m("PtenbReadoutSig", f_int(b["readout"]["tests_p_lt_0.05"]), b["readout"]["tests_p_lt_0.05"], sb, "readout.tests_p_lt_0.05", "VALID")
    A.m("PtenbReadoutMaxTV", f"{b['readout']['max_tv']:.4f}", b["readout"]["max_tv"], sb, "readout.max_tv", "VALID")
    A.m("PtenbJitterMaxZ", f"{b['jitter']['max_abs_z']:.2f}", b["jitter"]["max_abs_z"], sb, "jitter.max_abs_z", "VALID")
    A.m("PtenbJitterMaxTV", f"{b['jitter']['max_tv']:.4f}", b["jitter"]["max_tv"], sb, "jitter.max_tv (frozen value; log rounded to 0.019)", "VALID")
    sh = [v["mean_of_ratio_fitTV_over_noiseTV"] for v in b["depol"]["per_p_g"].values()]
    A.m("PtenbDepolUnexplainedMin", f_pts(100 * min(sh), 1), 100 * min(sh), sb, "min over p_g of mean fit_tv/noise_tv *100", "VALID")
    A.m("PtenbDepolUnexplainedMax", f_pts(100 * max(sh), 1), 100 * max(sh), sb, "max over p_g of mean fit_tv/noise_tv *100", "VALID")
    pair = {(p["offset"], p["width"]): p["lambda_mean"] for p in b["depol"]["same_largest_power_pair"] if p["param"] == 0.001}
    A.m("PtenbLambdaThreeTwo", f"{pair[(3, 2)]:.4f}", pair[(3, 2)], sb, "same_largest_power_pair[p_g=0.001,k=3,m=2].lambda_mean", "VALID")
    A.m("PtenbLambdaOneFour", f"{pair[(1, 4)]:.4f}", pair[(1, 4)], sb, "same_largest_power_pair[p_g=0.001,k=1,m=4].lambda_mean", "VALID")
    return rep, b


# -------------------------------------------------------------------------------------------------------- tables
def tab(caption, label, colspec, header, rows, wide=False):
    env = "widetable" if wide else "table"
    lines = [f"\\begin{{{env}}}", "\\centering\\small", f"\\caption{{{caption}}}\\label{{{label}}}",
             f"\\begin{{tabular}}{{{colspec}}}", "\\toprule", header + " \\\\", "\\midrule"]
    lines += [r if (r == "\\midrule" or r.rstrip().endswith("\\\\")) else r + " \\\\" for r in rows]
    lines += ["\\bottomrule", "\\end{tabular}", f"\\end{{{env}}}"]
    return "\n".join(lines) + "\n"


def ci(lo, hi):
    return f"[{lo}, {hi}]"


def tex_escape(s: str) -> str:
    return s.replace("\\", "\\textbackslash{}").replace("_", "\\_").replace("^", "\\^{}").replace("%", "\\%").replace("&", "\\&")


def build_tables(A: Assets, p5prim, p6d, p7d, p8d, p9f1, p9prim, dev, v7, rep, b):
    M = lambda n: A.macros[n]["text"]  # noqa: E731
    A.t("tab_T1", (lambda s: s.replace("\\centering\\small", "\\centering\\footnotesize\\linespread{1}\\selectfont", 1))(tab(
        "Glossary of the decoders, measurement arms, metrics and evidence classes used in this paper (definitions "
        "only; no data). Only faithful \\awqpe{} is the algorithm of Ref.~\\cite{wqpe2025}; the other decoders, "
        "including \\Dtwo{}, \\awqpeext{} and \\awqpebl{}, are not \\awqpe{}.",
        "tab:T1", "p{0.2\\linewidth}p{0.55\\linewidth}>{\\raggedright\\arraybackslash}p{0.17\\linewidth}",
        "Name & Definition & Used in",
        ["\\multicolumn{3}{l}{\\emph{Decoders}}",
         "Faithful \\awqpe{} & Algorithms 1+2 of Shukla \\& Vedula (arXiv v3); $\\varepsilon=0.9$ or $\\epssafe$ & all tests",
         "\\Dtwo{} & grid MAP likelihood decoder over all blocks & P5--P9",
         "\\awqpeext{} & \\awqpe{} plus overlap blocks (whole-lower-part rule) & P6, C-B",
         "\\awqpebl{} & boundary-local certified use of one overlap block & C-B to D-064",
         "Carry-aware stitch & top-two readings checked on shared bits, ties by likelihood & D-063",
         "SV stitching & our reimplementation of the stitching of Ref.~\\cite{modularshor2025} & D-063",
         "SMC posterior & Liu--West particle filter with exact kernel likelihoods & D-064",
         "Trellis & exact cell-MAP of the truncated model ($D=16$); linear in $n$ & D-060 to D-064",
         "\\midrule",
         "\\multicolumn{3}{l}{\\emph{Overlap blocks and arms}}",
         "O-ext / O-bridge & chunk $j$ plus one bit downward / width $m_j$ at offset $K_j-1$ & P6 onward",
         "F-ext / G-ext & frozen global-EIG overlap trajectory, ungated / gated & P6, C-B, E1",
         "Shots-only & frozen P5 information-gain allocation, no overlap & P6, E1",
         "EXT & one O-ext batch at every boundary (fixed overlap) & D-060 to D-064",
         "SI & next chunk batch by expected digit information per U-query & D-060, D-064",
         "RR & round-robin chunk batches & ES1 to D-064",
         "INF & informed allocator that may also choose overlap windows & D-060",
         "SV / EXTx & shifted tiling of Ref.~\\cite{modularshor2025} / EXT at $U\\le U(\\text{SV})$ & D-063",
         "Brackets & last / first comparator point with $U\\le$ / $U\\ge$ the overlap arm's & cost matching",
         "\\midrule",
         "\\multicolumn{3}{l}{\\emph{Metrics (never compared with each other)}}",
         "Tolerance & $|\\hat\\varphi-\\varphi|_{\\circ}\\le\\tau$; stopping coverage uses the same criterion & P5--P9",
         "Exact-numerator & rounded estimate equals the best $n$-bit numerator $N^\\ast$ & C-B, E1, ES1, D-060 to D-064",
         "\\midrule",
         "\\multicolumn{3}{l}{\\emph{Evidence classes}}",
         "\\CONF{} & held-out test frozen before a single run (P5--P9, C-B, E1, ES1, D-061, D-063, D-064) & carries claims",
         "\\VALID{} & model or implementation check (P1--P3, P10, V0--V7, trellis toolkit) & supports claims",
         "\\DEVONLY{} & development run or dev-stage stop (Track A, D-060) & no claim",
         "\\EXPLOR{} & exploratory or descriptive (secondary quantities) & no claim"])),
        [], "mixed")
    dn = {"awqpe": "\\awqpe{} ($\\varepsilon=0.9$)", "awqpe_eps_safe": "\\awqpe{} ($\\epssafe$)", "likelihood": "\\Dtwo{}"}
    kk = {"awqpe": "Nine", "awqpe_eps_safe": "Safe", "likelihood": "Dtwo"}
    rows = []
    for _, r in p5prim.iterrows():
        k = kk[r.decoder]
        rows.append(f"{dn[r.decoder]} & {M('PfiveEigDelta' + k)} & {ci(M('PfiveEigCILo' + k), M('PfiveEigCIHi' + k))} & "
                    f"${M('PfiveEigHolm' + k)}$ & {M('PfiveFisherDelta' + k)} {ci(M('PfiveFisherCILo' + k), M('PfiveFisherCIHi' + k))}")
    A.t("tab_T2", tab(
        f"Information-guided shot allocation, held-out test, confirmatory \\CONF{{}} ({M('PfiveClusters')} phase clusters). Metric: \\tolmetric{{}}. "
        "Differences in percentage points against budget-matched uniform allocation; 95\\% phase-cluster bootstrap CIs; "
        "Holm over the three decoders, $p=(b+1)/(N+1)$. Fisher-information allocation is a pre-declared negative control.",
        "tab:T2", "lllll", "Decoder & EIG $-$ uniform & 95\\% CI & Holm $p$ & Fisher $-$ uniform [95\\% CI]", rows), ["p5_test_primary.csv"], "CONF")
    lab = {"DtwoBridge": ("A", "O-bridge + \\Dtwo{}"), "DtwoExt": ("A", "O-ext + \\Dtwo{}"),
           "ExtNine": ("B", "O-ext (gated) + \\awqpeext{}, $\\varepsilon=0.9$"), "ExtSafe": ("B", "O-ext (gated) + \\awqpeext{}, $\\epssafe$")}
    A.t("tab_T3", tab(
        "Adaptive overlap versus additional shots at equal U-queries, held-out test \\CONF{}. Metric: \\tolmetric{}. "
        "Overlap arm minus a shots-only arm continued to the first point with at least the overlap arm's U-queries "
        "(upper bracket, favoring the comparator). Holm over the four comparisons, $p=(b+1)/(N+1)$.",
        "tab:T3", "llrll", "Claim & Mechanism and decoder & $\\Delta$ (pts) & 95\\% CI & Holm $p$",
        [f"{lab[k][0]} & {lab[k][1]} & {M('Psix' + k + 'Delta')} & {ci(M('Psix' + k + 'CILo'), M('Psix' + k + 'CIHi'))} & ${M('Psix' + k + 'Holm')}$" for k in lab]),
        ["p6_test_primary_family.csv"], "CONF")
    epsname = {"Nine": "$0.9$", "Safe": "$\\epssafe$"}
    rows_a = [f"C-B & {epsname[e]} & \\awqpeext{{}} on F-ext ({M('CBPext' + e)}) & \\awqpebl{{}} on F-ext ({M('CBPbl' + e)}) & "
              f"{M('CBDelta' + e)} & {ci(M('CBCILo' + e), M('CBCIHi' + e))} & ${M('CBHolm' + e)}$ & \\CONF{{}}" for e in ("Nine", "Safe")]
    rows_b = [f"E1 & {epsname[e]} & faithful \\awqpe{{}}, shots-only, $U\\ge U(\\mathrm{{F}})$ ({M('EonePshots' + e)}) & "
              f"F-ext overlap + \\awqpebl{{}} ({M('EonePbl' + e)}) & {M('EoneDelta' + e)} & "
              f"{ci(M('EoneCILo' + e), M('EoneCIHi' + e))} & ${M('EoneHolm' + e)}$ & \\CONF{{}}" for e in ("Nine", "Safe")]
    A.t("tab_T4", tab(
        f"Boundary-local decoding: two different estimands \\CONF{{}}, each a single frozen held-out test "
        f"({M('CBTrials')} and {M('EoneTrials')} trials). Metric: \\exactmetric{{}}. "
        "Panel A (C-B) compares two decoders on \\emph{identical} overlap data and isolates the decoder. "
        "Panel B (E1) compares overlap plus the boundary-local decoder against spending at least the same U-queries on "
        "additional shots decoded by faithful \\awqpe{}; it is the practical equal-cost comparison. The two differences "
        "answer different questions and are not interchangeable. Success rates in parentheses. Adjusted $p$: Holm over "
        "$\\varepsilon$ within each test, one-sided sign-flip, $p=(b+1)/(N+1)$.",
        "tab:T4", "llp{0.22\\linewidth}p{0.2\\linewidth}rlll",
        "Comparison & $\\varepsilon$ & Baseline & Proposed & $\\Delta$ (pts) & 95\\% CI & Adjusted $p$ & Evidence class",
        ["\\multicolumn{8}{l}{\\textit{A. C-B: decoder comparison on identical overlap data}} \\\\"] + rows_a +
        ["\\midrule", "\\multicolumn{8}{l}{\\textit{B. E1: equal-or-greater-U comparison against additional shots}} \\\\"] + rows_b,
        wide=True), ["blao_test_CB_confirmatory_D041.json", "blao_e1_confirmatory_D044.json"], "CONF")
    p8rows = [f"{r.widths} & $2^{{-{int(r.tau_exp)}}}$ & {r.arm_shots:.1f} & {r.ref_shots:.1f} & {f_pts(r.d_shots)} & "
              f"{r.arm_coverage:.3f} / {r.ref_coverage:.3f} & ${f_p(r.holm_corr)}$ & {'yes' if r.positive else 'no'}" for _, r in p8d.iterrows()]
    A.t("tab_T5", tab(
        f"Posterior-credible stopping, held-out primary cells, confirmatory \\CONF{{}}. Metrics: mean shots, and coverage, the share of "
        f"trials whose estimate lies within the cell's tolerance $\\tau$ (the tolerance criterion). Mean shots for the stopping rule and the dev-tuned "
        f"fixed budget, saving (fixed minus stop, in mean shots per trial; negative when stopping costs more), coverage "
        f"(stop / fixed), Holm $p$ over the {M('PeightPrimaryCells')} cells, $p=(b+1)/(N+1)$. "
        f"Across all {M('PeightStopCells')} stopping cells the minimum coverage is {M('PeightMinCoverage')}.",
        "tab:T5", "llrrrlll", "Partition & $\\tau$ & Stop (shots) & Fixed (shots) & Saving (shots) & Coverage & Holm $p$ & Saves", p8rows),
        ["p8_test_comparisons.csv", "p8_test_cells.csv"], "CONF")
    cov = p9prim.set_index(["noise_id", "widths", "decoder"]).coverage
    p9rows = [f"{r.noise_id} & {r.widths} & {100 * r.p_tol:.1f} / {100 * r.ref_p_tol:.1f} & {r.diff_pts:.1f} & ${f_p(r.holm_corr)}$ & "
              f"{cov[(r.noise_id, r.widths, 'likelihood_aware')]:.3f} / {cov[(r.noise_id, r.widths, 'likelihood_ideal')]:.3f}"
              for _, r in p9f1.sort_values(["noise_id", "widths"]).iterrows()]
    p9rows += ["\\midrule",
               f"\\multicolumn{{6}}{{p{{0.9\\linewidth}}}}{{P10a \\VALID{{}}: {M('PtenaBlocks')} Aer-sampled blocks, mean TV {M('PtenaMeanTV')}, max TV "
               f"{M('PtenaMaxTV')}. A post hoc Aer$-$kernel end-to-end pattern did not replicate ({M('PtenaReplicationDelta')} pts, "
               f"$p={M('PtenaReplicationP')}$).}} \\\\",
               f"\\multicolumn{{6}}{{p{{0.9\\linewidth}}}}{{P10b \\VALID{{}}: readout {M('PtenbReadoutSig')} of {M('PtenbReadoutTests')} GOF tests "
               f"with $p<0.05$; jitter max $|z|={M('PtenbJitterMaxZ')}$; global depolarization leaves "
               f"{M('PtenbDepolUnexplainedMin')}--{M('PtenbDepolUnexplainedMax')}\\% of the circuit deviation unexplained.}} \\\\"]
    A.t("tab_T6", tab(
        "Noise (analytic channels; held-out test) \\CONF{} and circuit-level validation \\VALID{}. Upper block: noise-aware \\Dtwo{} vs "
        "faithful \\awqpe{} ($\\epssafe$) success at fixed shots (\\tolmetric{}), and stopping coverage noise-aware / ideal-model "
        "posterior at $\\tau=2^{-n}$. Holm within each family, $p=(b+1)/(N+1)$. Lower block \\VALID{}: Aer validation from frozen "
        "summaries only (total-variation distance and goodness-of-fit; no success metric).",
        "tab:T6", "llllll", "Noise & Partition & Success aware / \\awqpe{} (\\%) & $\\Delta$ & Holm $p$ & Coverage aware / ideal",
        p9rows, wide=True), ["p9_test_primary.csv", "p9_test_coverage.csv", "p10a_distribution.csv", "p10a_replication_summary_FROZEN.json", "p10b_summary_FROZEN.json"], "mixed")
    # ---------------- supplementary
    A.t("tab_S_Pseven", tab(
        "Unified controller, held-out primary cells \\CONF{}: shots saved against the same controller without overlap "
        "(metric: mean shots at the cell's tolerance $\\tau$). "
        "Holm over the 12 cells, $p=(b+1)/(N+1)$; cells significant at 0.05 but not at 0.01 are borderline.",
        "tab:SP7", "llllrll", "Partition & $\\tau$ & Arm & Saved shots & 95\\% CI & Holm $p$ & Positive",
        [f"{r.widths} & $2^{{-{int(r.tau_exp)}}}$ & {tex_escape(r.arm)} & {f_pts(r.d_shots, 3)} & [{f_pts(r.d_shots_lo, 3)}, {f_pts(r.d_shots_hi, 3)}] & "
         f"${f_p(r.holm_corr)}$ & {'yes' if r.positive else 'no'}" for _, r in p7d.iterrows()]), ["p7_test_comparisons.csv"], "CONF")
    A.t("tab_S_TrackA", tab(
        "BLAO development run \\DEVONLY{}: D3 placement agreement $A_1$ at the first overlap decision (percentile cluster "
        "bootstrap) and the Track-A bridge comparison (dev-stage stop; not a confirmatory test).",
        "tab:STrackA", "lllll", "Mechanism & Cell & First decisions & $A_1$ & 95\\% CI",
        [f"{r['mechanism']} & {r['cell']} & {f_int(r['first_decisions'])} & {r['A1']:.4f} & [{r['ci95_percentile'][0]:.4f}, {r['ci95_percentile'][1]:.4f}]"
         for r in dev["D3"]["rows"]] +
        ["\\midrule", f"\\multicolumn{{5}}{{l}}{{Track A bridge, primary bracket: $\\Delta={M('TrackABridgeDelta')}$ pts; 90\\% upper bound "
                      f"{M('TrackABridgeNinetyHi')} $<\\delta_A=0.25$ pts.}} \\\\"]),
        ["blao_dev_summary_v2_D040.json"], "DEVONLY")
    d4 = src("blao_dev_D4_overlap_budget.csv")
    A.t("tab_S_Dfour", tab(
        "BLAO development diagnostic D4 \\EXPLOR{}: overlap budget exhaustion and overlap share of U-queries (resource "
        "quantities; no success metric).",
        "tab:SD4", "llrrr", "Cell & Arm & Exhausted & Mean batches & Overlap U share",
        [f"{r.cell} & {r.arm} & {r.budget_exhausted_rate:.3f} & {r.mean_overlap_batches:.3f} & {r.overlap_u_share:.4f}" for _, r in d4.iterrows()]),
        ["blao_dev_D4_overlap_budget.csv"], "EXPLOR")
    A.t("tab_S_Vseven", tab(
        f"V7 exact finite-shot rescue $R$ and harm $H$ per cell, a deterministic validation \\VALID{{}} ({M('VsevenCellsRgeH')}/{M('VsevenCells')} cells with $R\\ge H$). "
        "Outcome: the corrected chunk $j$ against the chunk of the best $n$-bit answer (boundary-local, computed exactly "
        "from the kernel).",
        "tab:SV7", "lllrrr", "Lower chain $L$ & $S$ & $\\varepsilon$ & $R$ & $H$ & $R-H$",
        [f"{c['lower_chain_L']} & {c['S']} & {c['eps']} & {c['R']:.4f} & {c['H']:.4f} & {c['net_R_minus_H']:.4f}" for c in v7]),
        ["blao_validation_v7.json"], "VALID")
    status = {**{f"P10a {k}": v for k, v in rep["status"].items()}, **{f"P10b {k}": v for k, v in b["status"].items()}}
    A.t("tab_S_Pten", tab(
        "P10 reproducibility from frozen artifacts, a validation \\VALID{} (provenance addendum, 2026-10-07; no success metric). Only "
        "reproducible quantities are cited.",
        "tab:SP10", "p{0.4\\linewidth}p{0.5\\linewidth}", "Quantity & Status",
        [f"{tex_escape(k)} & {tex_escape(v)}" for k, v in status.items()] +
        [f"{tex_escape(k)} & excluded: {tex_escape(v)}" for k, v in EXCLUDED.items()]),
        ["p10a_replication_summary_FROZEN.json", "p10b_summary_FROZEN.json"], "VALID")


def build(A: Assets):
    e1(A)
    cb(A)
    dev, v7 = blao_dev_validation(A)
    p5prim = p5(A)
    p6d = p6(A)
    p7d = p7(A)
    p8d = p8(A)
    p9f1, p9prim = p9(A)
    rep, b = p10(A)
    build_tables(A, p5prim, p6d, p7d, p8d, p9f1, p9prim, dev, v7, rep, b)
    return A


def render(A: Assets) -> dict:
    """Return {filename: text} for every generated asset (deterministic)."""
    files = {}
    num = ["%% GENERATED by research/analysis/scripts/make_paper_c_assets.py from frozen summaries. Do not edit.",
           "%% Evidence class and source of each macro are in ASSETS_PROVENANCE.json."]
    num += [f"\\newcommand{{\\{k}}}{{{v['text']}}}  % {v['evidence']}: {v['source']} :: {v['selector']}" for k, v in sorted(A.macros.items())]
    files["numbers.tex"] = "\n".join(num) + "\n"
    for k, v in A.tables.items():
        files[f"{k}.tex"] = f"%% GENERATED ({k}); sources: {', '.join(v['sources']) or 'static text'}; evidence: {v['evidence']}\n" + v["tex"]
    used = sorted({v["source"] for v in A.macros.values()} | {s for t in A.tables.values() for s in t["sources"]})
    prov = {"generator": "research/analysis/scripts/make_paper_c_assets.py", "generator_sha256": sha(Path(__file__)),
            "p_value_convention": "(b+1)/(N+1), N = 20000 (D-043); Holm recomputed within each frozen family",
            "sources_sha256": {s: sha(TABLES / s) for s in used}, "excluded": EXCLUDED,
            "macros": {k: dict(v) for k, v in sorted(A.macros.items())},
            "tables": {k: {"sources": v["sources"], "evidence": v["evidence"]} for k, v in A.tables.items()}}
    files["ASSETS_PROVENANCE.json"] = json.dumps(prov, indent=1, default=float) + "\n"
    return files


def write_all(out: Path, clean: bool) -> dict:
    files = render(build(Assets()))
    out.mkdir(parents=True, exist_ok=True)
    if clean:
        for name in files:
            (out / name).unlink(missing_ok=True)
    clash = [n for n in files if (out / n).exists()]
    if clash:
        raise SystemExit(f"REFUSED: generated assets exist ({', '.join(clash)}); use --clean to regenerate")
    for name, text in files.items():
        (out / name).write_text(text, encoding="utf-8", newline="\n")
    return files


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--clean", action="store_true", help="delete only the generated Paper C assets, then regenerate")
    args = ap.parse_args()
    files = write_all(Path(args.out), args.clean)
    print(f"wrote {len(files)} files to {args.out}")


if __name__ == "__main__":
    main()
