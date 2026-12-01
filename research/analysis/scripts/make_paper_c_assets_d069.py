"""Paper C assets for the D-069 revision (response to the internal review of 28 Nov 2026).

Reads only committed summaries in research/analysis/tables/ and writes Paper/C/generated_d069/:
  numbers_d069.tex          macros (baselines, truncation check, amortised runtime, D-061 trial breakdown)
  tab_decoder_summary.tex   one row per family of the three held-out decoder tests (main text)
  tab_baselines.tex         the equal-cost windowless baseline test (main text)
  tab_S_trunc.tex           the D = 16 versus D = 20 truncation check (SI)
Never edit the outputs by hand; rerun this script.

    python -m research.analysis.scripts.make_paper_c_assets_d069
"""

from __future__ import annotations

import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
T = REPO / "research" / "analysis" / "tables"
OUT = REPO / "Paper" / "C" / "generated_d069"
WORDS = {12: "Twelve", 24: "TwentyFour", 40: "Forty"}


def J(name):
    return json.loads((T / f"{name}.json").read_text(encoding="utf-8"))


def f2(x):
    return f"{x:.2f}"


def sgn(x):
    return ("$+$" if x >= 0 else "$-$") + f"{abs(x):.2f}"


def neg(x):
    """Unsigned positive, typeset minus for negatives (no leading plus), two decimals."""
    return ("$-$" if x < 0 else "") + f"{abs(x):.2f}"


def rng(vals):
    lo, hi = min(vals), max(vals)
    return f"{sgn(lo)} to {sgn(hi)}" if abs(hi - lo) > 1e-9 else sgn(lo)


def thousands(x):
    return f"{x:,}".replace(",", "{,}")


def p_tex(p):
    if p >= 0.01:
        return f"{p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def baselines(mac):
    q = J("d069q_Q_CONFIRMATORY")
    rows = {(r["test"], r["n"]): r for r in q["primary"]}
    names = {"Q_IQPE": "IQPE", "Q_QPE": "QPE", "Q_RPE": "RPE"}
    for (t, n), r in rows.items():
        k = names[t] + WORDS[n]
        mac[f"Q{k}"] = f2(r["est_pts"])
        mac[f"Q{k}Lo"], mac[f"Q{k}Hi"] = f2(r["ci95_pts"][0]), f2(r["ci95_pts"][1])
    for t in names:
        v = [abs(rows[(t, n)]["est_pts"]) for n in (12, 24, 40)]
        mac[f"Q{names[t]}AbsMin"], mac[f"Q{names[t]}AbsMax"] = f2(min(v)), f2(max(v))
    mac["QHolmMax"] = p_tex(max(r["p_holm"] for r in q["primary"]))
    for n in (12, 24, 40):
        sr = q["descriptive"][f"n{n}"]["success_equal_weight"]
        for col, key in (("ok_WIN_trellis", "Win"), ("ok_IQPE_mv", "Iqpe"), ("ok_QPE_mode", "Qpe"), ("ok_RPE", "Rpe"),
                         ("ok_QPE_single", "QpeSingle"), ("ok_WIN_faith_eps_safe", "WinFaith")):
            mac[f"QRate{key}{WORDS[n]}"] = f"{sr[col]:.3f}"
        # uniform stratum S4 (descriptive; 1 Dec 2026 audit): same arms, uniformly drawn phases only
        su = q["descriptive"][f"n{n}"]["success_uniform_stratum"]
        for col, key in (("ok_WIN_trellis", "Win"), ("ok_IQPE_mv", "Iqpe"), ("ok_QPE_mode", "Qpe"), ("ok_RPE", "Rpe")):
            mac[f"QUni{key}{WORDS[n]}"] = f"{su[col]:.3f}"
    cols ={"Q_IQPE": "ok_IQPE_mv", "Q_QPE": "ok_QPE_mode", "Q_RPE": "ok_RPE"}
    labs = {"Q_IQPE": "IQPE, 8 shots per bit, majority vote", "Q_QPE": "textbook QPE, mode of 8 runs",
            "Q_RPE": "RPE, 4 + 4 shots per power"}
    lines = []
    for n in (12, 24, 40):
        sr = q["descriptive"][f"n{n}"]["success_equal_weight"]
        for t in ("Q_IQPE", "Q_QPE", "Q_RPE"):
            r = rows[(t, n)]
            dec = {"WINDOWED BETTER": "windowed better", "BASELINE BETTER": "baseline better"}.get(r["decision"], r["decision"].lower())
            lines.append(f"${n}$ & {labs[t]} & {sr['ok_WIN_trellis']:.3f} & {sr[cols[t]]:.3f} & {sgn(r['est_pts'])} & "
                         f"[{neg(r['ci95_pts'][0])}, {neg(r['ci95_pts'][1])}] & {p_tex(r['p_holm'])} & {dec} \\\\")
    head = ("% GENERATED (tab_baselines); sources: d069q_Q_CONFIRMATORY.json; evidence: CONF\n"
            "\\begin{widetable}\n\\centering\\footnotesize\\linespread{1}\\selectfont\n"
            "\\caption{Windowed QPE against windowless estimators at equal quantum cost (held-out test, single look, "
            "confirmatory; 3{,}000 phase clusters per register size, 9{,}000 trials, 0 exclusions). Every arm costs "
            "$U=8\\,(2^n-1)$ controlled-$U$ applications per trial. Windowed: $[4]^B$ chunks, 8 shots per chunk, trellis "
            "decoder ($D=16$); 4 control qubits, no feed-forward. IQPE: one control qubit with feed-forward. Textbook QPE: "
            "$n$ control qubits, or one with feed-forward. RPE: one control qubit, no feed-forward. Columns 3 and 4: "
            "exact-numerator success; $\\Delta$ = windowed minus baseline, in percentage points, with 95\\% cluster-bootstrap "
            "CI. Two-sided sign-flip tests, Holm over the nine; a direction is declared when the adjusted $p<0.05$ and "
            "$|\\Delta|\\ge1$ point.}\\label{tab:baselines}\n"
            "\\begin{tabular}{r>{\\raggedright\\arraybackslash}p{0.27\\linewidth}rrrlll}\n\\toprule\n"
            " & & Windowed & Baseline & Difference & 95\\% CI & Adjusted & \\\\\n"
            "$n$ & Baseline method & success & success & $\\Delta$ (pts) & of $\\Delta$ & $p$ & Decision \\\\\n\\midrule\n")
    (OUT / "tab_baselines.tex").write_text(head + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n\\end{widetable}\n",
                                           encoding="utf-8")


def decoder_summary():
    fam = []

    def add(test, family, comparison, scope, rs):
        v = [r["est_pts"] for r in rs]
        npass = sum(r["decision"] == "PASS" for r in rs)
        fam.append(f"{test} & {family} & {comparison} & {scope} & {rng(v)} & {npass}/{len(rs)} \\\\")

    p = J("overlap_stage3_CONFIRMATORY")["primary"]
    add("1", "ideal model", "trellis $-$ \\awqpebl{}, overlap data", "$[4]^B$; $n=12,24,40$", [r for r in p if r["test"] == "G_bl"])
    add("1", "ideal model", "trellis $-$ faithful \\awqpe{}, shots data", "$[4]^B$; $n=12,24,40$; both $\\varepsilon$",
        [r for r in p if r["test"] == "G_f"])
    N, W, H = J("d063_N_CONFIRMATORY")["primary"], J("d063_W_CONFIRMATORY")["primary"], J("d063_H_CONFIRMATORY")["primary"]
    add("2", "readout, jitter", "noise-aware trellis $-$ \\awqpebl{}", "$[4]^B$; $n=12,24$; 3 settings", [r for r in N if r["test"] == "G_bl"])
    add("2", "readout, jitter", "noise-aware trellis $-$ faithful \\awqpe{}", "$[4]^B$; $n=12,24$; 3 settings",
        [r for r in N if r["test"] == "G_f"])
    add("2", "window width", "trellis $-$ faithful \\awqpe{}", "$[2]^{20}$, $[6]^{6}$", [r for r in W if r["test"] == "F"])
    add("2", "window width", "trellis $-$ carry-aware stitching", "$[2]^{20}$, $[6]^{6}$", [r for r in W if r["test"] == "S"])
    add("2", "other design", "trellis $-$ SV stitching, SV data", "$n=12,24$", [r for r in H if r["test"] == "a"])
    add("2", "other design", "O-ext + trellis $-$ SV design", "$n=12,24$", [r for r in H if r["test"] == "b"])
    add("2", "other design", "SV design $-$ faithful \\awqpe{}", "$n=12,24$; both $\\varepsilon$", [r for r in H if r["test"] == "c"])
    S, B, P = J("d064_S_CONFIRMATORY")["primary"], J("d064_B_CONFIRMATORY")["primary"], J("d064_P_CONFIRMATORY")["primary"]
    add("3", "shot budget", "trellis $-$ \\awqpebl{}, overlap data", "$n=24$; $S_0=4$--$64$", [r for r in S if r["test"] == "G_bl"])
    add("3", "shot budget", "trellis $-$ faithful \\awqpe{} ($\\epssafe$)", "$n=24$; $S_0=4$--$64$", [r for r in S if r["test"] == "G_f"])
    add("3", "Bayesian baseline", "trellis $-$ SMC posterior, overlap data", "$[4]^B$; $n=12,24,40$", B)
    add("3", "depolarizing", "noise-aware trellis $-$ \\awqpebl{} or faithful \\awqpe{}", "$[4]^B$; $n=12,24$", P)
    head = ("% GENERATED (tab_decoder_summary); sources: overlap_stage3, d063_{N,W,H}, d064_{S,B,P}_CONFIRMATORY.json; evidence: CONF\n"
            "\\begin{widetable}\n\\centering\\footnotesize\\linespread{1}\\selectfont\n"
            "\\caption{The three held-out decoder tests (confirmatory). Each row is one family of pre-declared comparisons "
            "of two decoders on identical measurement records, except the last two rows of Test~2, which compare complete "
            "designs (SV design: the SV tiling decoded by SV stitching); 3{,}000 phase clusters per register size and "
            "comparison, single look. Metric: exact-numerator success; $\\Delta$ in percentage "
            "points (range over the cells of the row). A test passes if its Holm-adjusted $p<0.05$ (Holm within each "
            "family) and the point estimate $\\Delta\\ge1$ point. Every cell, with its 95\\% confidence interval and adjusted $p$, is listed "
            "in the \\SI{}.}\\label{tab:decsummary}\n"
            "\\begin{tabular}{c>{\\raggedright\\arraybackslash}p{0.15\\linewidth}>{\\raggedright\\arraybackslash}p{0.28\\linewidth}"
            ">{\\raggedright\\arraybackslash}p{0.19\\linewidth}lr}\n\\toprule\n"
            "Test & Family & Comparison & Cells & $\\Delta$ (pts) & Passed \\\\\n\\midrule\n")
    (OUT / "tab_decoder_summary.tex").write_text(head + "\n".join(fam) + "\n\\bottomrule\n\\end{tabular}\n\\end{widetable}\n",
                                                 encoding="utf-8")


def truncation(mac):
    if not (T / "d069_trunc_VALID.json").exists():
        return
    tr = J("d069_trunc_VALID")
    by = tr["by_n"]
    mac["TruncTrials"] = thousands(tr["trials"])
    mac["TruncPerN"] = thousands(by["24"]["trials"])
    mac["TruncAgreeMin"] = f"{min(by[n][a]['agree'] for n in by for a in ('EXT', 'SI')):.4f}"
    mac["TruncDisagreeMax"] = str(max(by[n][a]["disagree_trials"] for n in by for a in ("EXT", "SI")))
    mac["TruncDisagreeTotal"] = str(sum(by[n][a]["disagree_trials"] for n in by for a in ("EXT", "SI")))
    mac["TruncDiffMaxAbs"] = f"{max(abs(by[n][a]['D20_minus_D16']['est_pts']) for n in by for a in ('EXT', 'SI')):.2f}"
    rr = []
    for n in sorted(by, key=int):
        for a, lab in (("EXT", "overlap (EXT)"), ("SI", "informed shots")):
            x = by[n][a]
            rr.append(f"${n}$ & {lab} & {x['agree']:.4f} & {x['disagree_trials']} & {x['success_D16']:.3f} & "
                      f"{x['success_D20']:.3f} & {sgn(x['D20_minus_D16']['est_pts'])} \\\\")
    head = ("% GENERATED (tab_S_trunc); sources: d069_trunc_VALID.json; evidence: VALID\n"
            "\\begin{table}\n\\centering\\footnotesize\n\\caption{Truncation check of the trellis decoder (validation): "
            f"$D=16$ against $D=20$ on {mac['TruncPerN']} phase clusters per register size, regenerated bit for bit from the "
            "held-out pool of the first decoder test (every third 50-phase shard, all three strata). Agreement: fraction of "
            "trials with the same decoded cell. Success: exact-numerator success. Difference in percentage points.}"
            "\\label{tab:Strunc}\n\\begin{tabular}{rlrrrrr}\n\\toprule\n"
            "$n$ & Arm & Agreement & Disagreeing trials & Success, $D=16$ & Success, $D=20$ & $D_{20}-D_{16}$ (pts) \\\\\n\\midrule\n")
    (OUT / "tab_S_trunc.tex").write_text(head + "\n".join(rr) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n", encoding="utf-8")


def truncation_w(mac):
    """D-069 Part W: the same check on Test 2's width cells (D-063 family W), as a separate SI table."""
    if not (T / "d069_trunc_w_VALID.json").exists():
        return
    tr = J("d069_trunc_w_VALID")
    cells = sorted(tr["by_cell"].values(), key=lambda r: r["m"])
    arms = (("EXT", "overlap (EXT)"), ("RR", "round-robin shots"))
    mac["TruncWPerCell"] = thousands(cells[0]["trials"])
    mac["TruncWDecodes"] = thousands(2 * tr["trials"])
    mac["TruncWAgreeMin"] = f"{min(r[a]['agree'] for r in cells for a, _ in arms):.4f}"
    mac["TruncWDisagreeTotal"] = str(sum(r[a]["disagree_trials"] for r in cells for a, _ in arms))
    mac["TruncWDiffMaxAbs"] = f"{max(abs(r[a]['D20_minus_D16']['est_pts']) for r in cells for a, _ in arms):.2f}"
    rr = []
    for r in cells:
        for a, lab in arms:
            x = r[a]
            lo, hi = x["D20_minus_D16"]["ci95_pts"]
            rr.append(f"$[{r['m']}]^{{{r['n'] // r['m']}}}$, $n={r['n']}$ & {lab} & {x['agree']:.4f} & {x['disagree_trials']} & "
                      f"{x['success_D16']:.3f} & {x['success_D20']:.3f} & {sgn(x['D20_minus_D16']['est_pts'])} "
                      f"[{neg(lo)}, {neg(hi)}] \\\\")
    head = ("% GENERATED (tab_S_trunc_w); sources: d069_trunc_w_VALID.json; evidence: VALID\n"
            "\\begin{table}\n\\centering\\footnotesize\n\\caption{Truncation check on the window-width cells of Test 2 "
            f"(validation): $D=16$ against $D=20$ on {mac['TruncWPerCell']} phase clusters per cell, regenerated bit for bit "
            "from the held-out pool of Test 2 (every third 50-phase shard, all three strata); at $D=16$ every regenerated "
            "record reproduces the original decisions trial by trial. Arms as in Test 2: the overlap arm and round-robin "
            "chunk shots at the upper cost match. Agreement: fraction of trials with the same decoded cell. Success: "
            "exact-numerator success, equal-weight strata. Difference in percentage points with 95\\% cluster-bootstrap CI.}"
            "\\label{tab:StruncW}\n\\begin{tabular}{llrrrrl}\n\\toprule\n"
            "Cell & Arm & Agreement & Disagreeing trials & Success, $D=16$ & Success, $D=20$ & $D_{20}-D_{16}$ (pts) \\\\\n"
            "\\midrule\n")
    (OUT / "tab_S_trunc_w.tex").write_text(head + "\n".join(rr) + "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n",
                                           encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mac = {}
    s3 = J("overlap_stage3_CONFIRMATORY")
    mac["SthreePrimaryTrials"] = thousands(s3["primary"][0]["clusters"] * 3)
    mac["SthreeSecondaryTrials"] = thousands(sum(v["trials"] for k, v in s3["secondary"].items() if not k.startswith("m4")))
    mac["SthreeSecondaryPerCell"] = thousands(s3["secondary"]["m2_n40"]["trials"])
    r40 = {r["n"]: r for r in J("d064_runtime_DESCR")["rows"]}[40]
    per, tab, smc = r40["trellis_D16_ms_per_trial"], r40["trellis_D16_tables_s"], r40["smc_10000_ms_per_trial"]
    mac["AmortTrellisFortyThreeK"] = f"{per + 1000 * tab / 3000:.1f}"
    mac["AmortBreakEvenForty"] = thousands(int(-(-1000 * tab // (smc - per))))
    baselines(mac)
    decoder_summary()
    truncation(mac)
    truncation_w(mac)
    lines = ["%% GENERATED by research/analysis/scripts/make_paper_c_assets_d069.py. Do not edit."]
    lines += ["\\newcommand{\\" + k + "}{" + v + "}" for k, v in sorted(mac.items())]
    (OUT / "numbers_d069.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(mac)} macros; tables written to {OUT}")


if __name__ == "__main__":
    main()
