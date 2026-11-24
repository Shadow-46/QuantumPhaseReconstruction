"""Paper C D-064 assets: numbers, Table T10 and the runtime figure F10 for the equivalence (E), shot-budget (S),
SMC-baseline (B) and depolarising (P) families and the runtime benchmark. Reads ONLY committed summaries.

    python -m research.analysis.scripts.make_paper_c_assets_d064 [--clean]
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from research.analysis.scripts.make_paper_c_assets import f_int, f_p, f_prob, tab  # noqa: E402
from research.analysis.scripts.make_paper_c_assets_s3 import fp  # noqa: E402
from research.analysis.scripts.make_paper_c_figures import C as COLOURS  # noqa: E402
from research.analysis.scripts.make_paper_c_figures import save  # noqa: E402
from research.awqpe.runner.core import REPO_ROOT  # noqa: E402

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
DEFAULT_OUT = REPO_ROOT / "Paper" / "C" / "generated_d064"
SOURCES = ["d064_E_CONFIRMATORY.json", "d064_S_CONFIRMATORY.json", "d064_B_CONFIRMATORY.json", "d064_P_CONFIRMATORY.json",
           "d064_runtime_DESCR.json"]
EVIDENCE = {"CONF", "DESCR"}
NW = {12: "Twelve", 24: "TwentyFour", 40: "Forty"}
SW = {4: "Four", 8: "Eight", 16: "Sixteen", 32: "ThirtyTwo", 64: "SixtyFour"}
RW = {8: "Eight", 12: "Twelve", 16: "Sixteen", 24: "TwentyFour", 32: "ThirtyTwo", 40: "Forty", 48: "FortyEight", 60: "Sixty"}


def src(name):
    if name not in SOURCES:
        raise ValueError(name)
    return json.loads((TABLES / name).read_text(encoding="utf-8"))


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ci(v):
    return f"[{fp(v[0])}, {fp(v[1])}]"


class L:
    def __init__(self):
        self.macros, self.tables = {}, {}

    def m(self, name, text, raw, source, selector, evidence):
        if not name.isalpha() or name in self.macros or source not in SOURCES or evidence not in EVIDENCE:
            raise ValueError(f"bad macro {name}")
        self.macros[name] = {"text": text, "raw": raw, "source": source, "selector": selector, "evidence": evidence}

    def est(self, base, r, source, sel, key="ci95_pts"):
        self.m(base, fp(r["est_pts"]), r["est_pts"], source, sel + ".est_pts", "CONF")
        self.m(base + "Lo", fp(r[key][0]), r[key][0], source, f"{sel}.{key}[0]", "CONF")
        self.m(base + "Hi", fp(r[key][1]), r[key][1], source, f"{sel}.{key}[1]", "CONF")


def _check(d):
    if d["split"] != "test" or "CONFIRMATORY" not in d["label"]:
        raise ValueError("not a confirmatory test-split summary")


def build():
    X = L()
    body = []
    s, d = "d064_E_CONFIRMATORY.json", src("d064_E_CONFIRMATORY.json")
    _check(d)
    eq = 0
    for r in d["primary"]:
        n = int(r["cell"][1:])
        base, sel = f"DsfE{NW[n]}", f"primary[cell={r['cell']}]"
        X.est(base, r, s, sel, "ci90_pts")
        X.m(base + "Decision", r["decision"].lower(), r["decision"], s, sel + ".decision", "CONF")
        ratio = r["descriptive"]["U_ratio_SIlo"]
        X.m(base + "URatio", f_prob(ratio, 2), ratio, s, sel + ".descriptive.U_ratio_SIlo", "DESCR")
        ratio = r["descriptive"]["U_ratio_SIup"]
        X.m(base + "URatioUp", f_prob(ratio, 2), ratio, s, sel + ".descriptive.U_ratio_SIup", "DESCR")
        for key, nm in (("upper_SI", "Up"), ("lower_RR", "RR")):
            v = r["descriptive"][key]["est_pts"]
            X.m(base + nm, fp(v), v, s, f"{sel}.descriptive.{key}.est_pts", "DESCR")
        eq += r["decision"] == "EQUIVALENT"
        body.append(f"E & $n={n}$ & Overlap (EXT) $-$ informed shots (SI, $U\\le U(\\text{{EXT}})$), both trellis & "
                    f"{fp(r['est_pts'])} & {ci(r['ci90_pts'])}$^{{\\ast}}$ & -- & {r['decision'].lower()}")
    X.m("DsfEEquivalent", f_int(eq), eq, s, "count EQUIVALENT", "CONF")
    X.m("DsfECells", f_int(len(d["primary"])), len(d["primary"]), s, "len(primary)", "CONF")
    lab = {("S", "G_bl"): "Trellis $-$ \\awqpebl{} (EXT)", ("S", "G_f"): "Trellis $-$ faithful \\awqpe{} (RR)",
           ("B", "trellis_minus_smc"): "Trellis $-$ SMC posterior (EXT)",
           ("P", "G_bl"): "Trellis $-$ \\awqpebl{} (EXT)", ("P", "G_f"): "Trellis $-$ faithful \\awqpe{} (RR)"}
    for fam in ("S", "B", "P"):
        s, d = f"d064_{fam}_CONFIRMATORY.json", src(f"d064_{fam}_CONFIRMATORY.json")
        _check(d)
        P = d["primary"]
        npass = sum(r["decision"] == "PASS" for r in P)
        X.m(f"Dsf{fam}Tests", f_int(len(P)), len(P), s, "len(primary)", "CONF")
        X.m(f"Dsf{fam}Pass", f_int(npass), npass, s, "count PASS", "CONF")
        for r in P:
            if fam == "S":
                S0 = int(r["cell"].split("_")[1])
                base, cell_tex = f"DsfS{'Gbl' if r['test'] == 'G_bl' else 'Gf'}{SW[S0]}", f"$S_0={S0}$"
            else:
                n = int(r["cell"][1:])
                tag = "" if fam == "B" else ("Gbl" if r["test"] == "G_bl" else "Gf")
                base, cell_tex = f"Dsf{fam}{tag}{NW[n]}", f"$n={n}$"
            sel = f"primary[cell={r['cell']},test={r['test']}]"
            X.est(base, r, s, sel)
            X.m(base + "Decision", r["decision"], r["decision"], s, sel + ".decision", "CONF")
            eps = {"0.9": "$0.9$", "eps_safe": "$\\epssafe$"}.get(r.get("eps"), "")
            comp = f"{lab[(fam, r['test'])]} {eps}".rstrip()
            body.append(f"{fam} & {cell_tex} & {comp} & {fp(r['est_pts'])} & {ci(r['ci95_pts'])} & "
                        f"${f_p(r['p_holm'])}$ & {r['decision']}")
        if fam == "P":
            for key, v in d["descriptive"].items():
                n, a = int(key.split("_")[1]), v["differences"]["aware_minus_ideal"]["est_pts"]
                X.m(f"DsfPAware{NW[n]}", fp(a), a, s, f"descriptive.{key}.differences.aware_minus_ideal.est_pts", "DESCR")
        if fam == "B":
            N = int(d["smc_particles"])
            al = max(v["rates"][f"alias_smc_{N}"] for v in d["descriptive"].values())
            X.m("DsfSmcAliasMax", f_prob(100 * al, 1), 100 * al, s, "max over descriptive of rates.alias_smc_N, percent",
                "DESCR")
            X.m("DsfSmcParticles", f_int(N), N, s, "smc_particles", "DESCR")
            ratio = d["timing"]["counts"][str(N)]["ratio_to_trellis"]
            X.m("DsfSmcTimeRatio", f_prob(ratio, 1), ratio, s, "timing.counts[N].ratio_to_trellis", "DESCR")
            for key, v in d["descriptive"].items():
                n = int(key.split("_")[1])
                for col, nm in (("ok_EXT_trellis", "Trellis"), (f"ok_EXT_smc_{N}", "Smc")):
                    X.m(f"DsfB{nm}Rate{NW[n]}", f_prob(v["rates"][col]), v["rates"][col], s,
                        f"descriptive.{key}.rates.{col}", "DESCR")
    X.tables["tab_T10_d064"] = {"tex": tab(
        "Held-out test D-064 \\CONF{}: overlap against informed shots (E, equivalence), the decoder gain against the "
        "number of shots per chunk $S_0$ at $n=24$ (S), the trellis against a sequential Monte Carlo (SMC) Bayesian "
        f"decoder with {X.macros['DsfSmcParticles']['text']} particles on identical data (B), and per-query depolarizing "
        "noise with $\\lambda_{\\rm top}=0.05$ (P). 3{,}000 phase clusters per cell, single look. Metric: \\exactmetric{}, "
        "points. Holm within each family; PASS requires adjusted $p<0.05$ and $\\Delta\\ge1$ point. $^{\\ast}$90\\% "
        "interval; equivalent if within $\\pm1$ point.",
        "tab:T10", "llp{0.36\\linewidth}llll", "Family & Cell & Comparison & $\\Delta$ & CI & Adjusted $p$ & Decision",
        body, wide=True), "sources": SOURCES[:4], "evidence": "CONF"}
    s, rt = "d064_runtime_DESCR.json", src("d064_runtime_DESCR.json")
    smc_key = f"smc_{rt['smc_particles']}_ms_per_trial"
    for r in rt["rows"]:
        if r["n"] in (12, 24, 40):
            for col, nm in (("trellis_D16_ms_per_trial", "Trellis"), ("faithful_ms_per_trial", "Faithful"),
                            ("sv_decoder_ms_per_trial", "Sv"), (smc_key, "Smc"), ("trellis_D16_tables_s", "TrellisTables")):
                X.m(f"DsfRt{nm}{RW[r['n']]}", f_prob(r[col], 2), r[col], s, f"rows[n={r['n']}].{col}", "DESCR")
    ns = np.array([r["n"] for r in rt["rows"]], dtype=float)
    tt = np.array([r["trellis_D16_ms_per_trial"] for r in rt["rows"]])
    slope = float(np.polyfit(np.log(ns), np.log(tt), 1)[0])
    X.m("DsfRtTrellisSlope", f_prob(slope, 2), slope, s, "log-log slope of trellis_D16_ms_per_trial against n", "DESCR")
    return X, rt


def figure(rt, out: Path):
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    ns = [r["n"] for r in rt["rows"]]
    smc_key = f"smc_{rt['smc_particles']}_ms_per_trial"
    series = [("trellis_D16_ms_per_trial", "trellis, D = 16", COLOURS["conf"], "o", 1.0),
              ("trellis_D12_ms_per_trial", "trellis, D = 12", COLOURS["conf"], "s", 0.5),
              (smc_key, f"SMC, {rt['smc_particles']} particles", COLOURS["expl"], "^", 1.0),
              ("sv_decoder_ms_per_trial", "overlapping-block stitching", COLOURS["desc"], "v", 1.0),
              ("stitch_top2_ms_per_trial", "carry-aware stitching", COLOURS["base"], "d", 1.0),
              ("faithful_ms_per_trial", "faithful AWQPE", COLOURS["neg"], "x", 1.0)]
    for key, label, col, mk, alpha in series:
        ax.plot(ns, [r[key] for r in rt["rows"]], mk + "-", color=col, ms=3.5, lw=1, label=label, alpha=alpha)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([8, 12, 16, 24, 32, 40])
    ax.set_xticklabels(["8", "12", "16", "24", "32", "40"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("register size n (bits)")
    ax.set_ylabel("decode time per trial (ms)")
    ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    fig.subplots_adjust(bottom=0.36)
    save(fig, out / "F10_runtime.pdf")
    plt.close(fig)
    cap = ("Decode time per trial on one laptop core against register size (descriptive \\EXPLOR{}; wall-clock time, "
           "no success metric): the trellis decoder at "
           "$D=12$ and $16$ after its kernel tables are built, the SMC posterior, our reimplementation of the "
           "overlapping-block stitching of Ref.~\\cite{modularshor2025}, carry-aware stitching and faithful \\awqpe{}. "
           "Log--log axes; table construction is reported in the text.")
    return ("% GENERATED by make_paper_c_assets_d064.py (F10_runtime); do not edit.\n\\begin{figure}[t]\n\\centering\n"
            "\\includegraphics[width=0.75\\linewidth]{C/generated_d064/F10_runtime.pdf}\n"
            f"\\caption{{{cap}}}\\label{{fig:F10}}\n\\end{{figure}}\n")


def write_all(out: Path, clean: bool) -> dict:
    X, rt = build()
    num = ["% GENERATED by research/analysis/scripts/make_paper_c_assets_d064.py from committed summaries. Do not edit."]
    num += [f"\\newcommand{{\\{k}}}{{{v['text']}}}  % {v['evidence']}: {v['source']} :: {v['selector']}"
            for k, v in sorted(X.macros.items())]
    files = {"numbers_d064.tex": "\n".join(num) + "\n"}
    for k, v in X.tables.items():
        files[f"{k}.tex"] = f"% GENERATED ({k}); sources: {', '.join(v['sources'])}; evidence: {v['evidence']}\n" + v["tex"]
    targets = [out / n for n in list(files) + ["F10_runtime.pdf", "F10_runtime.tex", "ASSETS_D064_PROVENANCE.json"]]
    out.mkdir(parents=True, exist_ok=True)
    if clean:
        for p in targets:
            p.unlink(missing_ok=True)
    clash = [p.name for p in targets if p.exists()]
    if clash:
        raise SystemExit(f"REFUSED: D-064 assets exist ({', '.join(clash)}); use --clean to regenerate")
    for name, text in files.items():
        (out / name).write_text(text, encoding="utf-8", newline="\n")
    (out / "F10_runtime.tex").write_text(figure(rt, out), encoding="utf-8", newline="\n")
    prov = {"generator": "research/analysis/scripts/make_paper_c_assets_d064.py", "design": "docs/DECISIONS.md D-064",
            "p_value_convention": "(b+1)/(N+1), N = 20000 sign flips",
            "sources_sha256": {s: sha(TABLES / s) for s in SOURCES},
            "macros": {k: dict(v) for k, v in sorted(X.macros.items())},
            "tables": {k: {"sources": v["sources"], "evidence": v["evidence"]} for k, v in X.tables.items()},
            "figures": {"F10_runtime": {"sources": ["d064_runtime_DESCR.json"], "evidence": "DESCR",
                                        "matplotlib": matplotlib.__version__, "sha256": sha(out / "F10_runtime.pdf")}}}
    (out / "ASSETS_D064_PROVENANCE.json").write_text(json.dumps(prov, indent=1) + "\n", encoding="utf-8", newline="\n")
    return prov


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--clean", action="store_true")
    args = ap.parse_args()
    prov = write_all(Path(args.out), args.clean)
    print(f"wrote {len(prov['macros'])} macros, {len(prov['tables'])} tables and 1 figure")


if __name__ == "__main__":
    main()
