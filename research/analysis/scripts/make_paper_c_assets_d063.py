"""Paper C D-063 assets: numbers and tables for the noise (N), window-width (W) and arXiv:2509.05010 head-to-head (H)
confirmatory tests and the Aer end-to-end validation. Reads ONLY committed summaries; earlier layers are untouched.

    python -m research.analysis.scripts.make_paper_c_assets_d063            # refuses if outputs exist
    python -m research.analysis.scripts.make_paper_c_assets_d063 --clean    # deletes only these generated files first
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from research.analysis.scripts.make_paper_c_assets import f_int, f_p, f_prob, tab
from research.analysis.scripts.make_paper_c_assets_s3 import fp
from research.awqpe.runner.core import REPO_ROOT

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
DEFAULT_OUT = REPO_ROOT / "Paper" / "C" / "generated_d063"
SOURCES = ["d063_N_CONFIRMATORY.json", "d063_W_CONFIRMATORY.json", "d063_H_CONFIRMATORY.json", "d063_aer_VALID.json"]
EVIDENCE = {"CONF", "DESCR", "VALID"}
NW = {12: "Twelve", 24: "TwentyFour"}
NOISE_TEX = {"readout_3": "readout 3\\%", "jitter_02": "jitter $0.02$", "combined": "combined"}
EPS_TEX = {"0.9": "$0.9$", "eps_safe": "$\\epssafe$", None: ""}


def src(name):
    if name not in SOURCES:
        raise ValueError(f"{name} is not a whitelisted committed summary")
    return json.loads((TABLES / name).read_text(encoding="utf-8"))


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ci(lohi):
    return f"[{fp(lohi[0])}, {fp(lohi[1])}]"


class L:
    def __init__(self):
        self.macros, self.tables = {}, {}

    def m(self, name, text, raw, source, selector, evidence):
        if not name.isalpha() or name in self.macros or source not in SOURCES or evidence not in EVIDENCE:
            raise ValueError(f"bad macro {name}")
        self.macros[name] = {"text": text, "raw": raw, "source": source, "selector": selector, "evidence": evidence}

    def rng(self, base, vals, source, selector, evidence):
        self.m(base + "Min", fp(min(vals)), min(vals), source, f"min of {selector}", evidence)
        self.m(base + "Max", fp(max(vals)), max(vals), source, f"max of {selector}", evidence)


def _check(d, label):
    if d["split"] != "test" or "CONFIRMATORY" not in d["label"]:
        raise ValueError(f"{label} is not the confirmatory test-split summary")


def family_n(X: L):
    s, d = "d063_N_CONFIRMATORY.json", src("d063_N_CONFIRMATORY.json")
    _check(d, "N")
    P = d["primary"]
    npass = sum(r["decision"] == "PASS" for r in P)
    X.m("DsxNTests", f_int(len(P)), len(P), s, "len(primary)", "CONF")
    X.m("DsxNPass", f_int(npass), npass, s, "count PASS", "CONF")
    X.m("DsxNTrials", f_int(d["trials"]), d["trials"], s, "trials", "CONF")
    X.rng("DsxNGbl", [r["est_pts"] for r in P if r["test"] == "G_bl"], s, "primary[test=G_bl].est_pts", "CONF")
    for e, w in (("0.9", "Nine"), ("eps_safe", "Safe")):
        X.rng(f"DsxNGf{w}", [r["est_pts"] for r in P if r["test"] == "G_f" and r["eps"] == e], s,
              f"primary[test=G_f,eps={e}].est_pts", "CONF")
    aware = [v["differences"]["EXT_aware_minus_ideal"]["est_pts"] for v in d["descriptive"].values()]
    X.rng("DsxNAware", aware, s, "descriptive[*].differences.EXT_aware_minus_ideal.est_pts", "DESCR")
    holm = max(r["p_holm"] for r in P)
    X.m("DsxNHolmMax", f_p(holm), holm, s, "max primary[*].p_holm", "CONF")
    kinds = ["readout_3", "jitter_02", "combined"]
    order = sorted(P, key=lambda r: (kinds.index(r["cell"].rsplit("_n", 1)[0]), int(r["cell"].rsplit("_n", 1)[1]),
                                     r["test"] != "G_bl", r["eps"]))
    body = []
    for r in order:
        noise, n = r["cell"].rsplit("_n", 1)
        comp = "Trellis $-$ \\awqpebl{} (EXT)" if r["test"] == "G_bl" else "Trellis $-$ faithful \\awqpe{} (RR)"
        body.append(f"{NOISE_TEX[noise]} & ${n}$ & {comp} & {EPS_TEX[r['eps']]} & {fp(r['est_pts'])} & {ci(r['ci95_pts'])} & "
                    f"${f_p(r['p_holm'])}$ & {r['decision']}")
    X.tables["tab_S_d063_noise"] = {"tex": tab(
        "D-063 family N \\CONF{}: decoder gain under analytic noise on identical data ($[4]^B$, held-out, single look; "
        f"{X.macros['DsxNTrials']['text']} trials, 3{{,}}000 phase clusters per cell, no exclusions). The trellis "
        "uses the noise model; \\awqpebl{} and faithful \\awqpe{} take none, as published. Combined: readout 2\\% and "
        "jitter $0.02$. Metric: \\exactmetric{}, points. Holm over the 18 tests; PASS requires adjusted $p<0.05$ and "
        "$\\Delta\\ge1$ point.",
        "tab:SDsixNoise", "lrllllll", "Noise & $n$ & Comparison & $\\varepsilon$ & $\\Delta$ & 95\\% CI & Adjusted $p$ & Decision",
        body, wide=True), "sources": [s], "evidence": "CONF"}


def family_wh(X: L):
    sw, dw = "d063_W_CONFIRMATORY.json", src("d063_W_CONFIRMATORY.json")
    sh, dh = "d063_H_CONFIRMATORY.json", src("d063_H_CONFIRMATORY.json")
    _check(dw, "W")
    _check(dh, "H")
    W, H = dw["primary"], dh["primary"]
    for fam, P, s in (("W", W, sw), ("H", H, sh)):
        npass = sum(r["decision"] == "PASS" for r in P)
        X.m(f"Dsx{fam}Tests", f_int(len(P)), len(P), s, "len(primary)", "CONF")
        X.m(f"Dsx{fam}Pass", f_int(npass), npass, s, "count PASS", "CONF")
    X.rng("DsxWF", [r["est_pts"] for r in W if r["test"] == "F"], sw, "primary[test=F].est_pts", "CONF")
    for r in [r for r in W if r["test"] == "S"]:
        w = "Two" if r["cell"].startswith("m2") else "Six"
        sel = f"primary[test=S,cell={r['cell']}]"
        X.m(f"DsxWS{w}", fp(r["est_pts"]), r["est_pts"], sw, sel + ".est_pts", "CONF")
        X.m(f"DsxWS{w}Lo", fp(r["ci95_pts"][0]), r["ci95_pts"][0], sw, sel + ".ci95_pts[0]", "CONF")
        X.m(f"DsxWS{w}Hi", fp(r["ci95_pts"][1]), r["ci95_pts"][1], sw, sel + ".ci95_pts[1]", "CONF")
        X.m(f"DsxWS{w}Holm", f_p(r["p_holm"]), r["p_holm"], sw, sel + ".p_holm", "CONF")
    for r in H:
        n = int(r["cell"][1:])
        if r["test"] in ("a", "b"):
            base, sel = f"DsxH{r['test']}{NW[n]}", f"primary[test={r['test']},cell={r['cell']}]"
            X.m(base, fp(r["est_pts"]), r["est_pts"], sh, sel + ".est_pts", "CONF")
            X.m(base + "Lo", fp(r["ci95_pts"][0]), r["ci95_pts"][0], sh, sel + ".ci95_pts[0]", "CONF")
            X.m(base + "Hi", fp(r["ci95_pts"][1]), r["ci95_pts"][1], sh, sel + ".ci95_pts[1]", "CONF")
    X.rng("DsxHc", [r["est_pts"] for r in H if r["test"] == "c"], sh, "primary[test=c].est_pts", "CONF")
    for e in dh["equivalence"]:
        n = int(e["cell"][1:])
        base, sel = f"DsxHd{NW[n]}", f"equivalence[cell={e['cell']}]"
        X.m(base, fp(e["est_pts"]), e["est_pts"], sh, sel + ".est_pts", "CONF")
        X.m(base + "Lo", fp(e["ci90_pts"][0]), e["ci90_pts"][0], sh, sel + ".ci90_pts[0]", "CONF")
        X.m(base + "Hi", fp(e["ci90_pts"][1]), e["ci90_pts"][1], sh, sel + ".ci90_pts[1]", "CONF")
        X.m(base + "Decision", e["decision"].lower(), e["decision"], sh, sel + ".decision", "CONF")
    for key, v in dh["descriptive"].items():
        n = int(key.split("_")[2])
        r = v["rates"]
        for col, nm in (("ok_SV_sv", "SvRate"), ("ok_SV_svlist", "SvList"), ("ok_SV_svlit", "SvLit"),
                        ("ok_SV_trellis", "SvTrellis"), ("fail_SV_sv", "SvFail")):
            X.m(f"Dsx{nm}{NW[n]}", f_prob(r[col]), r[col], sh, f"descriptive.{key}.rates.{col}", "DESCR")
    X.m("DsxWTrials", f_int(dw["trials"]), dw["trials"], sw, "trials", "CONF")
    X.m("DsxHTrials", f_int(dh["trials"]), dh["trials"], sh, "trials", "CONF")
    lab = {("W", "F"): "Trellis $-$ faithful \\awqpe{} (RR)", ("W", "S"): "Trellis $-$ carry-aware stitching (EXT)",
           ("H", "a"): "Trellis $-$ SV stitching, both on SV data", ("H", "b"): "EXT + trellis $-$ SV design",
           ("H", "c"): "SV design $-$ faithful \\awqpe{} (RRsv)"}
    body = []
    for r in W:
        m, n = r["cell"].split("_")
        body.append(f"W & $[{m[1:]}]$, $n={n[1:]}$ & {lab[('W', r['test'])]} & {EPS_TEX[r['eps']]} & {fp(r['est_pts'])} & "
                    f"{ci(r['ci95_pts'])} & ${f_p(r['p_holm'])}$ & {r['decision']}")
    for r in sorted(H, key=lambda r: (int(r["cell"][1:]), r["test"], r["eps"] or "")):
        body.append(f"H & $n={r['cell'][1:]}$ & {lab[('H', r['test'])]} & {EPS_TEX[r['eps']]} & {fp(r['est_pts'])} & "
                    f"{ci(r['ci95_pts'])} & ${f_p(r['p_holm'])}$ & {r['decision']}")
    for e in dh["equivalence"]:
        body.append(f"H & $n={e['cell'][1:]}$ & EXTx $-$ SV, both decoded by the trellis & & {fp(e['est_pts'])} & "
                    f"{ci(e['ci90_pts'])}$^{{\\ast}}$ & -- & {e['decision'].lower()}")
    X.tables["tab_T9_d063"] = {"tex": tab(
        "Window widths (W) and the overlapping-block design of Ref.~\\cite{modularshor2025} (H), D-063 \\CONF{} "
        f"(held-out, single look; 3{{,}}000 phase clusters per cell; {X.macros['DsxWTrials']['text']} and "
        f"{X.macros['DsxHTrials']['text']} trials). SV: the shifted tiling of Ref.~\\cite{{modularshor2025}} with two shared bits, 8 shots "
        "per window. SV stitching: our reimplementation of the consistency-check stitching of that reference "
        "(carry-correct reading). SV design: SV data decoded by SV stitching. EXT costs less than SV; RR and RRsv are "
        "matched at the first point with at least the other arm's U-queries, EXTx at the last point with at most "
        "U(SV). Metric: \\exactmetric{}, points. Holm within each family; PASS requires adjusted $p<0.05$ and "
        "$\\Delta\\ge1$ point. $^{\\ast}$90\\% interval; equivalent if within $\\pm1$ point.",
        "tab:T9", "llp{0.30\\linewidth}lllll", "Family & Cell & Comparison & $\\varepsilon$ & $\\Delta$ & 95\\% CI & Adjusted $p$ & Decision",
        body, wide=True), "sources": [sw, sh], "evidence": "CONF"}


def aer(X: L):
    s, d = "d063_aer_VALID.json", src("d063_aer_VALID.json")
    diffs, zero, trials = [], 0, 0
    for c in d["cells"]:
        trials = c["trials"]
        for a in c["arms"].values():
            e = a["aer_minus_kernel"]
            diffs.append(e["est_pts"])
            zero += int(e["ci95_pts"][0] <= 0 <= e["ci95_pts"][1])
    X.m("DsxAerComparisons", f_int(len(diffs)), len(diffs), s, "cells x arms", "VALID")
    X.m("DsxAerZero", f_int(zero), zero, s, "count of 95% CIs containing 0", "VALID")
    X.m("DsxAerTrials", f_int(trials), trials, s, "cells[*].trials", "VALID")
    X.rng("DsxAer", diffs, s, "cells[*].arms[*].aer_minus_kernel.est_pts", "VALID")


def build():
    X = L()
    family_n(X)
    family_wh(X)
    aer(X)
    return X


def render(X: L) -> dict:
    num = ["% GENERATED by research/analysis/scripts/make_paper_c_assets_d063.py from committed summaries. Do not edit."]
    num += [f"\\newcommand{{\\{k}}}{{{v['text']}}}  % {v['evidence']}: {v['source']} :: {v['selector']}"
            for k, v in sorted(X.macros.items())]
    files = {"numbers_d063.tex": "\n".join(num) + "\n"}
    for k, v in X.tables.items():
        files[f"{k}.tex"] = f"% GENERATED ({k}); sources: {', '.join(v['sources'])}; evidence: {v['evidence']}\n" + v["tex"]
    return files


def write_all(out: Path, clean: bool) -> dict:
    X = build()
    files = render(X)
    targets = [out / n for n in list(files) + ["ASSETS_D063_PROVENANCE.json"]]
    out.mkdir(parents=True, exist_ok=True)
    if clean:
        for p in targets:
            p.unlink(missing_ok=True)
    clash = [p.name for p in targets if p.exists()]
    if clash:
        raise SystemExit(f"REFUSED: D-063 assets exist ({', '.join(clash)}); use --clean to regenerate")
    for name, text in files.items():
        (out / name).write_text(text, encoding="utf-8", newline="\n")
    used = sorted({v["source"] for v in X.macros.values()} | {s for t in X.tables.values() for s in t["sources"]})
    prov = {"generator": "research/analysis/scripts/make_paper_c_assets_d063.py", "design": "docs/DECISIONS.md D-063",
            "p_value_convention": "(b+1)/(N+1), N = 20000 sign flips",
            "sources_sha256": {s: sha(TABLES / s) for s in used},
            "macros": {k: dict(v) for k, v in sorted(X.macros.items())},
            "tables": {k: {"sources": v["sources"], "evidence": v["evidence"]} for k, v in X.tables.items()}}
    (out / "ASSETS_D063_PROVENANCE.json").write_text(json.dumps(prov, indent=1) + "\n", encoding="utf-8", newline="\n")
    return prov


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--clean", action="store_true")
    args = ap.parse_args()
    prov = write_all(Path(args.out), args.clean)
    print(f"wrote {len(prov['macros'])} macros and {len(prov['tables'])} tables")


if __name__ == "__main__":
    main()
