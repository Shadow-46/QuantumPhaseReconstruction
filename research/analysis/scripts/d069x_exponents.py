"""D-069 Part X (VALIDATION/DESCRIPTIVE; no data): the per-U-query Chernoff exponents behind Paper C Section 7.2.

For a chunk boundary with K = 12 bits above it and boundary remainder r = frac(2^K phi), computes rho_W(r) = C_W(r)/q(W)
(research/overlap/chernoff.py, unchanged) for the chunk window above the boundary, the O-ext window (one extra bit, +1
control qubit) and shifted windows sharing t = 1 and t = 2 bits with the chunk, for m = 2..6, on a grid of r.
Writes research/analysis/tables/d069x_exponents.json, the figure Paper/C/figures_d069/F_exponents.pdf and the macro
file Paper/C/generated_d069/numbers_d069x.tex.

    python -m research.analysis.scripts.d069x_exponents
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from research.overlap.chernoff import e_star, rho
from research.overlap.geometry import window

REPO = Path(__file__).resolve().parents[3]
K, MS = 12, (2, 3, 4, 5, 6)
R = np.round(np.linspace(0.02, 0.98, 97), 4)
NF = 20000
RF = (np.arange(NF) + 0.5) / NF  # midpoint grid over [0, 1) for fractions of uniformly distributed remainders
NAMES = {"ext": "O-ext (one extra bit)", "sh1": "shifted, t = 1", "sh2": "shifted, t = 2"}


def windows(m):
    w = {"chunk": window(K - m, m), "ext": window(K - m, m + 1, "ext"), "sh1": window(K - m + 1, m, "bridge")}
    if m > 2:
        w["sh2"] = window(K - m + 2, m, "bridge")
    return w


def main():
    out = {"label": "VALIDATION/DESCRIPTIVE (D-069 Part X; analytic, no data)", "K": K, "r_grid": R.tolist(), "m": {}}
    for m in MS:
        ws = windows(m)
        rows = {k: [rho(w, K, float(r)) for r in R] for k, w in ws.items()}
        ratio = {k: (np.array(v) / np.array(rows["chunk"])).tolist() for k, v in rows.items() if k != "chunk"}
        win = {k: float(np.mean(np.array(v) > 1.0)) for k, v in ratio.items()}
        e_ext, e_sh1 = e_star(m, "ext", None, K), e_star(m, "shifted1", None, K)
        sh_cmp = (float(np.mean(np.array(rows["sh1"]) >= np.array(rows["sh2"]))) if "sh2" in rows else None)
        # Fractions of uniformly distributed remainders (1 Dec 2026 audit): the coarse grid R covers only [0.02, 0.98]
        # in steps of 0.01, so fractions on it are k/97 counts. Use a fine midpoint grid over [0, 1) instead.
        fine = {k: np.array([rho(w, K, float(r)) for r in RF]) for k, w in ws.items()}
        win_f = {k: float(np.mean(v > fine["chunk"])) for k, v in fine.items() if k != "chunk"}
        sh_f = float(np.mean(fine["sh1"] >= fine["sh2"])) if "sh2" in fine else None
        # the overlap-better region is the single interval |beta - 1/2| < e*, so its measure is 2 e*
        assert abs(win_f["ext"] - 2 * e_ext) < 2e-3 and abs(win_f["sh1"] - 2 * e_sh1) < 2e-3, (m, win_f, e_ext, e_sh1)
        out["m"][str(m)] = {"rho": rows, "ratio_to_chunk": ratio, "fraction_of_r_overlap_better": win,
                            "e_star_ext": e_ext, "e_star_sh1": e_sh1, "fraction_of_r_t1_at_least_t2": sh_cmp,
                            "fine_grid_fraction_overlap_better": win_f, "fine_grid_fraction_t1_at_least_t2": sh_f}
    (REPO / "research/analysis/tables/d069x_exponents.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.5))
    d = out["m"]["4"]
    for k, c, ls in (("ext", "#1b7837", "-"), ("sh1", "#2166ac", "--"), ("sh2", "#b2182b", ":")):
        ax[0].plot(R, d["ratio_to_chunk"][k], color=c, ls=ls, lw=1.4, label=NAMES[k])
    ax[0].axhline(1.0, color="0.4", lw=0.8)
    ax[0].set_yscale("log")
    ax[0].set_xlabel(r"boundary remainder $\beta=\mathrm{frac}(2^K\varphi)$")
    ax[0].set_ylabel(r"$\rho_W/\rho_{\mathrm{chunk}}$  ($m=4$)")
    ax[0].legend(frameon=False, fontsize=7, loc="upper left")
    ms = np.array(MS)
    ax[1].plot(ms, [out["m"][str(m)]["e_star_ext"] for m in MS], "o-", color="#1b7837", label=NAMES["ext"])
    ax[1].plot(ms, [out["m"][str(m)]["e_star_sh1"] for m in MS], "s--", color="#2166ac", label=NAMES["sh1"])
    ax[1].set_xlabel("window width $m$ (bits)")
    ax[1].set_ylabel(r"crossover $|\beta-\frac{1}{2}|$")
    ax[1].set_xticks(ms)
    ax[1].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fdir = REPO / "Paper/C/figures_d069"
    fdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fdir / "F_exponents.pdf", metadata={"CreationDate": None, "ModDate": None})

    f = lambda x: f"{x:.3f}"  # noqa: E731
    es = [out["m"][str(m)]["e_star_ext"] for m in MS]
    e1 = [out["m"][str(m)]["e_star_sh1"] for m in MS]
    t12 = [out["m"][str(m)]["fine_grid_fraction_t1_at_least_t2"] for m in MS if out["m"][str(m)]["fine_grid_fraction_t1_at_least_t2"] is not None]
    # the main text states this range for the O-ext and one-bit-shifted windows only (not t = 2); exact measure 2 e*
    fr = [2 * x for x in es + e1]
    mac = {"XestarExtMin": f(min(es)), "XestarExtMax": f(max(es)), "XestarShOneMin": f(min(e1)), "XestarShOneMax": f(max(e1)),
           "XtOneBeatsTwoMin": f"{100 * min(t12):.0f}", "XtOneBeatsTwoMax": f"{100 * max(t12):.0f}",
           "XovlBetterFracMin": f"{100 * min(fr):.0f}", "XovlBetterFracMax": f"{100 * max(fr):.0f}"}
    lines = ["%% GENERATED by research/analysis/scripts/d069x_exponents.py (D-069 Part X; analytic, VALIDATION). Do not edit."]
    lines += ["\\newcommand{\\" + k + "}{" + v + "}" for k, v in mac.items()]
    (REPO / "Paper/C/generated_d069").mkdir(parents=True, exist_ok=True)
    (REPO / "Paper/C/generated_d069/numbers_d069x.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    for m in MS:
        print(m, {k: round(v, 3) for k, v in out["m"][str(m)]["fraction_of_r_overlap_better"].items()},
              round(out["m"][str(m)]["e_star_ext"], 3), round(out["m"][str(m)]["e_star_sh1"], 3), out["m"][str(m)]["fraction_of_r_t1_at_least_t2"])


if __name__ == "__main__":
    main()
