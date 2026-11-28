"""Paper C Stage 0-3 assets (DECISIONS D-059..D-062): numbers, tables and the decoder-gain figure for the overlap
toolkit validation (Stage 1), the development study (Stage 2, DEV ONLY) and the held-out confirmatory decoder test
(Stage 3, D-061). Reads ONLY committed summaries. The approved layers Paper/C/generated, generated_ext and figures
are not touched.

    python -m research.analysis.scripts.make_paper_c_assets_s3            # refuses if outputs exist
    python -m research.analysis.scripts.make_paper_c_assets_s3 --clean    # deletes only these generated files first
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from research.analysis.scripts.make_paper_c_assets import f_int, f_p, f_prob, f_pts, tab  # noqa: E402
from research.analysis.scripts.make_paper_c_figures import C as COLOURS  # noqa: E402  (importing applies the rcParams)
from research.analysis.scripts.make_paper_c_figures import save  # noqa: E402
from research.awqpe.runner.core import REPO_ROOT  # noqa: E402

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
DEFAULT_OUT = REPO_ROOT / "Paper" / "C" / "generated_s3"
DEFAULT_FIG = REPO_ROOT / "Paper" / "C" / "figures_s3"
SOURCES = ["overlap_stage3_CONFIRMATORY.json", "overlap_stage2_DEV.json", "overlap_stage2_aer_DEV.json",
           "stage1_validation.json"]
EVIDENCE = {"CONF", "DESCR", "DEV", "VALID"}
NWORD = {12: "Twelve", 24: "TwentyFour", 36: "ThirtySix", 40: "Forty"}
MWORD = {2: "Two", 4: "Four", 6: "Six"}
EPSW = {"0.9": "Nine", "eps_safe": "Safe"}
EPSTEX = {"0.9": "$0.9$", "eps_safe": "$\\epssafe$"}


def src(name):
    if name not in SOURCES:
        raise ValueError(f"{name} is not a whitelisted committed summary")
    return json.loads((TABLES / name).read_text(encoding="utf-8"))


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fp(x, d=2):
    """f_pts without a negative zero (a value that rounds to 0 prints as 0.00)."""
    return f_pts(0.0 if round(x, d) == 0 else x, d)


def ci(r):
    return f"[{fp(r['ci95_pts'][0])}, {fp(r['ci95_pts'][1])}]"


def cell_mn(key):
    parts = key.split("_")
    return int(parts[0][1:]), int(parts[1][1:])


class S3:
    def __init__(self):
        self.macros, self.tables = {}, {}

    def m(self, name, text, raw, source, selector, evidence):
        if not name.isalpha() or name in self.macros:
            raise ValueError(f"bad or duplicate macro {name}")
        if source not in SOURCES:
            raise ValueError(f"{source} not whitelisted")
        if evidence not in EVIDENCE:
            raise ValueError(evidence)
        self.macros[name] = {"text": text, "raw": raw, "source": source, "selector": selector, "evidence": evidence}

    def t(self, name, tex, sources, evidence):
        if evidence not in EVIDENCE:
            raise ValueError(evidence)
        self.tables[name] = {"tex": tex, "sources": sources, "evidence": evidence}


# ------------------------------------------------------------------ Stage 3 (D-061): held-out confirmatory
def stage3(X: S3):
    s, d = "overlap_stage3_CONFIRMATORY.json", src("overlap_stage3_CONFIRMATORY.json")
    if d["split"] != "test" or "CONFIRMATORY" not in d["label"]:
        raise ValueError("Stage 3 summary is not the confirmatory test-split run")
    rows = list(d["primary"])
    for r in rows:
        key = "Gbl" if r["test"] == "G_bl" else f"Gf{EPSW[r['eps']]}"
        p = f"Sthree{key}{NWORD[r['n']]}"
        sel = f"primary[test={r['test']},n={r['n']},eps={r['eps']}]"
        X.m(p, fp(r["est_pts"]), r["est_pts"], s, sel + ".est_pts", "CONF")
        X.m(p + "CILo", fp(r["ci95_pts"][0]), r["ci95_pts"][0], s, sel + ".ci95_pts[0]", "CONF")
        X.m(p + "CIHi", fp(r["ci95_pts"][1]), r["ci95_pts"][1], s, sel + ".ci95_pts[1]", "CONF")
    ps, holm = {r["p_one_sided"] for r in rows}, {r["p_holm"] for r in rows}
    if len(ps) != 1 or len(holm) != 1:
        raise ValueError("text assumes a common p and Holm-adjusted p across the family")
    X.m("SthreeP", f_p(rows[0]["p_one_sided"]), rows[0]["p_one_sided"], s, "primary[*].p_one_sided (common)", "CONF")
    X.m("SthreeHolm", f_p(rows[0]["p_holm"]), rows[0]["p_holm"], s, "primary[*].p_holm (common)", "CONF")
    npass = sum(r["decision"] == "PASS" for r in rows)
    X.m("SthreeTests", f_int(len(rows)), len(rows), s, "len(primary)", "CONF")
    X.m("SthreePass", f_int(npass), npass, s, "count(primary.decision == PASS)", "CONF")
    X.m("SthreeTrials", f_int(d["trials"]), d["trials"], s, "trials", "CONF")
    clus = {r["clusters"] for r in rows}
    if len(clus) != 1:
        raise ValueError("text assumes a common cluster count")
    X.m("SthreeClusters", f_int(rows[0]["clusters"]), rows[0]["clusters"], s, "primary[*].clusters (common)", "CONF")
    excl = sum(r["excluded_unreachable"] for r in rows)
    X.m("SthreeExcluded", f_int(excl), excl, s, "sum primary[*].excluded_unreachable", "CONF")
    lab = {"G_bl": "Trellis $-$ \\awqpebl{}, overlap data", "G_f": "Trellis $-$ faithful \\awqpe{}, shots data"}
    order = sorted(rows, key=lambda r: (r["test"] != "G_bl", r["eps"] or "", r["n"]))
    body = [f"{lab[r['test']]} & {EPSTEX.get(r['eps'], '$0.9$')} & ${r['n']}$ & {fp(r['est_pts'])} & {ci(r)} & "
            f"${f_p(r['p_holm'])}$ & {r['decision']}" for r in order]
    X.t("tab_T8_decoder_gain", tab(
        "Decoder gain on identical measurement data \\CONF{} (D-061: held-out phases, single look, configuration and code "
        f"hashes frozen before any test data; {X.macros['SthreeClusters']['text']} phase clusters per register size, "
        f"{X.macros['SthreeTrials']['text']} trials in all, {X.macros['SthreeExcluded']['text']} exclusions). Metric: "
        "\\exactmetric{}, in points. Each row compares two decoders on the same counts: the trellis cell-MAP decoder "
        "($D=16$) against \\awqpebl{} on $[4]^{B}$ windows plus one O-ext batch per boundary, and against faithful "
        "\\awqpe{} on round-robin chunk shots at the first point with $U\\ge U(\\text{overlap})$. One-sided sign-flip test "
        "within strata ($20{,}000$ flips, $p=(b+1)/(N+1)$), Holm over the nine tests; PASS requires adjusted $p<0.05$ "
        "and $\\Delta\\ge1$ point.",
        "tab:T8", "p{0.30\\linewidth}lrrlll",
        "Comparison & $\\varepsilon$ & $n$ & $\\Delta$ & 95\\% CI & Adjusted $p$ & Decision", body, wide=True), [s], "CONF")

    # Secondary quantities: held-out but descriptive (no tests)
    sec = d["secondary"]
    body2, eq, rr = [], [], []
    for cell in sorted(sec, key=lambda c: (cell_mn(c)[0] != 4, cell_mn(c))):
        c = sec[cell]
        m, n = cell_mn(cell)
        lo, up = c["secondary"]["EXT_vs_SI_lower_bracket"], c["primary"]["EXT_vs_SI"]
        rlo = c["secondary"]["EXT_vs_RR_lower_bracket"]
        st = c["secondary"]["EXT_trellis_minus_stitch"]
        eq.append(lo["est_pts"])
        rr.append(rlo["est_pts"])
        w = f"M{MWORD[m]}N{NWORD[n]}"
        X.m(f"SthreeEqCost{w}", fp(lo["est_pts"]), lo["est_pts"], s,
            f"secondary.{cell}.secondary.EXT_vs_SI_lower_bracket.est_pts", "DESCR")
        X.m(f"SthreeVsRR{w}", fp(rlo["est_pts"]), rlo["est_pts"], s,
            f"secondary.{cell}.secondary.EXT_vs_RR_lower_bracket.est_pts", "DESCR")
        body2.append(f"$[{m}]$ & ${n}$ & {fp(lo['est_pts'])} {ci(lo)} & {fp(up['est_pts'])} {ci(up)} & "
                     f"{f_prob(up['U_ratio_mean'], 2)} & {fp(rlo['est_pts'])} {ci(rlo)} & {fp(st['est_pts'])}")
    X.m("SthreeEqCostMin", fp(min(eq)), min(eq), s, "min over cells of EXT_vs_SI_lower_bracket.est_pts", "DESCR")
    X.m("SthreeEqCostMax", fp(max(eq)), max(eq), s, "max over cells of EXT_vs_SI_lower_bracket.est_pts", "DESCR")
    X.m("SthreeVsRRMin", fp(min(rr)), min(rr), s, "min over cells of EXT_vs_RR_lower_bracket.est_pts", "DESCR")
    X.m("SthreeVsRRMax", fp(max(rr)), max(rr), s, "max over cells of EXT_vs_RR_lower_bracket.est_pts", "DESCR")
    X.m("SthreeSecCells", f_int(len(sec)), len(sec), s, "len(secondary)", "DESCR")
    # Shifted t = 2 windows (the window shape of arXiv:2509.05010) against O-ext on the same base; m >= 3 only.
    sh2 = [c["secondary"]["EXT_minus_SH2_trellis_same_base"]["est_pts"] for c in sec.values()]
    sh2 = [x for x in sh2 if x == x]
    X.m("SthreeExtShTwoMin", fp(min(sh2)), min(sh2), s, "min over cells (m>=3) of EXT_minus_SH2_trellis_same_base", "DESCR")
    X.m("SthreeExtShTwoMax", fp(max(sh2)), max(sh2), s, "max over cells (m>=3) of EXT_minus_SH2_trellis_same_base", "DESCR")
    X.m("SthreeShTwoCells", f_int(len(sh2)), len(sh2), s, "count of cells with an SH2 arm", "DESCR")
    X.t("tab_S_Stage3_secondary", tab(
        "D-061 secondary quantities \\EXPLOR{} (held-out data, descriptive, no tests). Metric: \\exactmetric{}. Overlap arm EXT (one O-ext batch "
        "per boundary) against informed shot allocation over chunks (SI) and round-robin chunk shots (RR), all decoded by "
        "the trellis decoder, in points. Lower bracket: last comparator point with $U\\le U(\\text{EXT})$ (equal or lower "
        "cost); upper bracket: first point with $U\\ge U(\\text{EXT})$, with the mean cost ratio. Last column: trellis "
        "$-$ carry-aware top-2 stitching on the same overlap data.",
        "tab:SStageThree", "llllrll",
        "Window & $n$ & EXT $-$ SI (lower) & EXT $-$ SI (upper) & $U$ ratio & EXT $-$ RR (lower) & Trellis $-$ stitch",
        body2, wide=True), [s], "DESCR")
    agree = [v["EXT_agree"] for v in d["d20"].values()] + [v["SI_EXT_agree"] for v in d["d20"].values()]
    ntr = sum(v["trials"] for v in d["d20"].values())
    X.m("SthreeDtwentyAgree", f_prob(min(agree)), min(agree), s, "min over d20 strata and arms of agreement", "VALID")
    X.m("SthreeDtwentyTrials", f_int(ntr), ntr, s, "sum d20[*].trials", "VALID")
    return rows


# ------------------------------------------------------------------ Stage 2 (D-060): development only
def stage2(X: S3):
    s, d = "overlap_stage2_DEV.json", src("overlap_stage2_DEV.json")
    if "DEV" not in d["label"]:
        raise ValueError("Stage 2 summary is not labelled development")
    ideal = {k: v for k, v in d["cells"].items() if k.endswith("_ideal")}
    series = {
        "EqCost": [v["secondary"]["EXT_vs_SI_lower_bracket"]["est_pts"] for v in ideal.values()],
        "EqCostUpper": [v["primary"]["EXT_vs_SI"]["est_pts"] for v in ideal.values()],
        "VsRR": [v["secondary"]["EXT_vs_RR_lower_bracket"]["est_pts"] for v in ideal.values()],
        "Inf": [v["primary"]["INF_vs_SI"]["est_pts"] for v in ideal.values()],
    }
    sel = {"EqCost": "secondary.EXT_vs_SI_lower_bracket", "EqCostUpper": "primary.EXT_vs_SI",
           "VsRR": "secondary.EXT_vs_RR_lower_bracket", "Inf": "primary.INF_vs_SI"}
    for nm, vals in series.items():
        X.m(f"Stwo{nm}Min", fp(min(vals)), min(vals), s, f"min over ideal cells of {sel[nm]}.est_pts", "DEV")
        X.m(f"Stwo{nm}Max", fp(max(vals)), max(vals), s, f"max over ideal cells of {sel[nm]}.est_pts", "DEV")
    sh2 = [v["secondary"]["EXT_minus_SH2_trellis_same_base"]["est_pts"] for v in ideal.values()]
    sh2 = [x for x in sh2 if x == x]
    X.m("StwoExtShTwoMin", fp(min(sh2)), min(sh2), s, "min over ideal cells (m>=3) of EXT_minus_SH2_trellis_same_base", "DEV")
    X.m("StwoExtShTwoMax", fp(max(sh2)), max(sh2), s, "max over ideal cells (m>=3) of EXT_minus_SH2_trellis_same_base", "DEV")
    X.m("StwoTrials", f_int(d["trials"]), d["trials"], s, "trials", "DEV")
    X.m("StwoIdealCells", f_int(len(ideal)), len(ideal), s, "count of *_ideal cells", "DEV")
    X.m("StwoCells", f_int(len(d["cells"])), len(d["cells"]), s, "len(cells)", "DEV")
    body = []
    for k in sorted(ideal, key=cell_mn):
        v = ideal[k]
        m, n = cell_mn(k)
        a, b = v["secondary"]["EXT_vs_SI_lower_bracket"], v["primary"]["EXT_vs_SI"]
        c, e = v["secondary"]["EXT_vs_RR_lower_bracket"], v["primary"]["INF_vs_SI"]
        body.append(f"${m}$ & ${n}$ & {fp(a['est_pts'])} {ci(a)} & {fp(b['est_pts'])} {ci(b)} & "
                    f"{fp(c['est_pts'])} {ci(c)} & {fp(e['est_pts'])}")
    X.t("tab_S_Stage2", tab(
        "Development study (D-060) \\DEVONLY{}, metric \\exactmetric{}: overlap against shots across window widths $m=2$--$6$ and registers up to "
        f"$n=40$ ({X.macros['StwoTrials']['text']} trials over {X.macros['StwoCells']['text']} cells; the "
        f"{X.macros['StwoIdealCells']['text']} noiseless cells are shown). EXT $-$ SI: one O-ext batch per boundary "
        "against informed shot allocation over chunks, at the lower (equal or lower cost) and upper bracket. EXT $-$ RR: "
        "against round-robin chunk shots, lower bracket. INF $-$ SI: informed allocation allowed to choose overlap "
        "windows as well as chunks. All arms are decoded by the trellis decoder; points, with 95\\% cluster-bootstrap "
        "intervals.",
        "tab:SStageTwo", "rrllll", "$m$ & $n$ & EXT $-$ SI (lower) & EXT $-$ SI (upper) & EXT $-$ RR (lower) & INF $-$ SI",
        body, wide=True), [s], "DEV")


def aer(X: S3):
    s, d = "overlap_stage2_aer_DEV.json", src("overlap_stage2_aer_DEV.json")
    X.m("AerTwoTests", f_int(d["window_tests_family"]), d["window_tests_family"], s, "window_tests_family", "VALID")
    X.m("AerTwoRejected", f_int(d["window_tests_rejected_holm_0.01"]), d["window_tests_rejected_holm_0.01"], s,
        "window_tests_rejected_holm_0.01", "VALID")
    X.m("AerTwoMinP", f_prob(d["min_raw_p"]), d["min_raw_p"], s, "min_raw_p", "VALID")
    ds = d["depol_summary"]
    X.m("AerTwoDepolWindows", f_int(ds["windows"]), ds["windows"], s, "depol_summary.windows", "VALID")
    X.m("AerTwoDepolMaxTV", f_prob(ds["max_fit_tv"]), ds["max_fit_tv"], s, "depol_summary.max_fit_tv", "VALID")


def stage1(X: S3):
    s, d = "stage1_validation.json", src("stage1_validation.json")
    if not d["all_pass"]:
        raise ValueError("Stage 1 validation did not pass")
    c = d["checks"]
    npass = sum(bool(v.get("pass")) for v in c.values())
    X.m("SoneChecks", f_int(len(c)), len(c), s, "len(checks)", "VALID")
    X.m("SonePass", f_int(npass), npass, s, "count(checks[*].pass)", "VALID")
    X.m("SoneExactCases", f_int(c["1"]["cases"]), c["1"]["cases"], s, "checks.1.cases", "VALID")
    X.m("SoneGLAgree", f_prob(c["2"]["min_D16_agreement"]), c["2"]["min_D16_agreement"], s,
        "checks.2.min_D16_agreement", "VALID")
    X.m("SoneESOneTrials", f_int(c["3"]["trials"]), c["3"]["trials"], s, "checks.3.trials", "VALID")
    X.m("SoneFingerprints", f_int(c["9"]["fingerprints_checked"]), c["9"]["fingerprints_checked"], s,
        "checks.9.fingerprints_checked", "VALID")


# ------------------------------------------------------------------ figure F9
SERIES = [("G_bl", None, "vs awqpe_bl (eps 0.9), overlap data", "conf", "o"),
          ("G_f", "0.9", "vs faithful AWQPE (eps 0.9), shots data", "desc", "s"),
          ("G_f", "eps_safe", "vs faithful AWQPE (eps_safe), shots data", "expl", "^")]


def figure(rows, out_fig: Path):
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    for i, (t, e, label, col, mk) in enumerate(SERIES):
        rs = sorted([r for r in rows if r["test"] == t and r["eps"] == e], key=lambda r: r["n"])
        x = [r["n"] + (i - 1) * 0.8 for r in rs]
        y = [r["est_pts"] for r in rs]
        err = [[r["est_pts"] - r["ci95_pts"][0] for r in rs], [r["ci95_pts"][1] - r["est_pts"] for r in rs]]
        ax.errorbar(x, y, yerr=err, fmt=mk + "-", color=COLOURS[col], ms=3.5, lw=1, capsize=2, label=label)
    ax.axhline(0, color=COLOURS["base"], lw=0.6)
    ax.set_xticks([12, 24, 40])
    ax.set_ylim(0, 1.4 * max(r["ci95_pts"][1] for r in rows))  # headroom so the legend clears the data
    ax.set_xlabel("register size n (bits)")
    ax.set_ylabel("trellis gain (percentage points)")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    save(fig, out_fig / "F9_decoder_gain.pdf")
    plt.close(fig)
    cap = ("Decoding is the largest lever (Test~1, held-out, confirmatory). Gain in exact-numerator success of the "
           "trellis cell-MAP decoder over \\awqpebl{} on overlap records and over faithful \\awqpe{} on round-robin shot "
           "records, each on identical records; 3{,}000 phase clusters per register size, with 95\\% cluster-bootstrap "
           "intervals (points slightly offset in $n$ for legibility). All nine comparisons pass after Holm correction "
           "(Table~\\ref{tab:decsummary}).")
    return ("% GENERATED by make_paper_c_assets_s3.py (F9_decoder_gain); do not edit.\n\\begin{figure}[t]\n\\centering\n"
            "\\includegraphics[width=0.75\\linewidth]{C/figures_s3/F9_decoder_gain.pdf}\n"
            f"\\caption{{{cap}}}\\label{{fig:F9}}\n\\end{{figure}}\n")


def build():
    X = S3()
    rows = stage3(X)
    stage2(X)
    aer(X)
    stage1(X)
    return X, rows


def render(X: S3) -> dict:
    files = {}
    num = ["% GENERATED by research/analysis/scripts/make_paper_c_assets_s3.py from committed summaries. Do not edit."]
    num += [f"\\newcommand{{\\{k}}}{{{v['text']}}}  % {v['evidence']}: {v['source']} :: {v['selector']}"
            for k, v in sorted(X.macros.items())]
    files["numbers_s3.tex"] = "\n".join(num) + "\n"
    for k, v in X.tables.items():
        files[f"{k}.tex"] = f"% GENERATED ({k}); sources: {', '.join(v['sources'])}; evidence: {v['evidence']}\n" + v["tex"]
    return files


def write_all(out: Path, out_fig: Path, clean: bool) -> dict:
    X, rows = build()
    files = render(X)
    targets = [out / n for n in list(files) + ["ASSETS_S3_PROVENANCE.json"]]
    targets += [out_fig / n for n in ("F9_decoder_gain.pdf", "F9_decoder_gain.tex")]
    out.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)
    if clean:
        for p in targets:
            p.unlink(missing_ok=True)
    clash = [p.name for p in targets if p.exists()]
    if clash:
        raise SystemExit(f"REFUSED: Stage 0-3 assets exist ({', '.join(clash)}); use --clean to regenerate")
    for name, text in files.items():
        (out / name).write_text(text, encoding="utf-8", newline="\n")
    tex = figure(rows, out_fig)
    (out_fig / "F9_decoder_gain.tex").write_text(tex, encoding="utf-8", newline="\n")
    used = sorted({v["source"] for v in X.macros.values()} | {s for t in X.tables.values() for s in t["sources"]})
    prov = {"generator": "research/analysis/scripts/make_paper_c_assets_s3.py", "design": "docs/DECISIONS.md D-062",
            "p_value_convention": "(b+1)/(N+1), N = 20000 sign flips",
            "sources_sha256": {s: sha(TABLES / s) for s in used},
            "macros": {k: dict(v) for k, v in sorted(X.macros.items())},
            "tables": {k: {"sources": v["sources"], "evidence": v["evidence"]} for k, v in X.tables.items()},
            "figures": {"F9_decoder_gain": {"path": "Paper/C/figures_s3/F9_decoder_gain.pdf",
                                            "sources": ["overlap_stage3_CONFIRMATORY.json"], "evidence": "CONF",
                                            "matplotlib": matplotlib.__version__,
                                            "sha256": sha(out_fig / "F9_decoder_gain.pdf")}}}
    (out / "ASSETS_S3_PROVENANCE.json").write_text(json.dumps(prov, indent=1) + "\n", encoding="utf-8", newline="\n")
    return prov


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--fig-out", default=str(DEFAULT_FIG))
    ap.add_argument("--clean", action="store_true")
    args = ap.parse_args()
    prov = write_all(Path(args.out), Path(args.fig_out), args.clean)
    print(f"wrote {len(prov['macros'])} macros, {len(prov['tables'])} tables and 1 figure")


if __name__ == "__main__":
    main()
