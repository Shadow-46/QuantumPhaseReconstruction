"""Table-of-Contents image for the Advanced Quantum Technologies submission of Paper C (55 x 50 mm, w x h).

Message: decoding, not overlap, carries the gain. Data: the confirmatory D-061 gains (trellis minus boundary-local
stitching awqpe_bl, and trellis minus faithful AWQPE at eps_safe) read from the committed summary
overlap_stage3_CONFIRMATORY.json, the same source as Table 6 and Figure 6 of the paper.

    python -m research.analysis.scripts.make_paper_c_toc
"""

from __future__ import annotations

import hashlib
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

from research.analysis.scripts.make_paper_c_figures import C, save  # noqa: E402
from research.awqpe.runner.core import REPO_ROOT  # noqa: E402

SOURCE = REPO_ROOT / "research" / "analysis" / "tables" / "overlap_stage3_CONFIRMATORY.json"
OUT = REPO_ROOT / "Paper" / "C" / "submission_AQT" / "toc"
MM = 1 / 25.4
NS = (12, 24, 40)


def gains():
    d = json.loads(SOURCE.read_text(encoding="utf-8"))
    pick = {}
    for r in d["primary"]:
        if r["test"] == "G_bl":
            pick[("bl", r["n"])] = r["est_pts"]
        elif r["test"] == "G_f" and r["eps"] == "eps_safe":
            pick[("f", r["n"])] = r["est_pts"]
    return [pick[("f", n)] for n in NS], [pick[("bl", n)] for n in NS]


def figure():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42})
    g_f, g_bl = gains()
    fig = plt.figure(figsize=(55 * MM, 50 * MM))
    fig.text(0.5, 0.955, "Decoding, not overlap, carries the gain", ha="center", va="center", fontsize=6.4,
             fontweight="bold", color="#16324F")

    # schematic: three 4-bit chunk windows, one overlap window, feeding the trellis decoder
    ax0 = fig.add_axes([0.03, 0.66, 0.94, 0.25])
    ax0.set_xlim(0, 20)
    ax0.set_ylim(0, 4)
    ax0.axis("off")
    for i in range(3):
        ax0.add_patch(Rectangle((0.3 + 4 * i, 2.3), 3.8, 1.3, facecolor="#E3EDF3", edgecolor="#16324F", lw=0.6))
        ax0.text(2.2 + 4 * i, 2.95, f"chunk {i + 1}", ha="center", va="center", fontsize=5.2, color="#16324F")
    ax0.add_patch(Rectangle((3.2, 0.5), 3.8, 1.3, facecolor="white", edgecolor="#7f7f7f", lw=0.6, ls="--"))
    ax0.text(5.1, 1.15, "overlap", ha="center", va="center", fontsize=5.2, color="#555555")
    ax0.add_patch(FancyArrowPatch((12.6, 2.0), (14.3, 2.0), arrowstyle="-|>", mutation_scale=6, lw=0.7,
                                  color="#16324F"))
    ax0.add_patch(Rectangle((14.5, 0.9), 5.3, 2.3, facecolor=C["conf"], edgecolor=C["conf"], lw=0.6))
    ax0.text(17.15, 2.05, "trellis\ndecoder", ha="center", va="center", fontsize=5.6, color="white",
             fontweight="bold", linespacing=1.0)

    # confirmatory gains on identical measurement records (D-061)
    ax = fig.add_axes([0.20, 0.13, 0.77, 0.45])
    x = range(len(NS))
    w = 0.38
    b1 = ax.bar([i - w / 2 for i in x], g_f, w, color=C["conf"], label="vs faithful AWQPE")
    b2 = ax.bar([i + w / 2 for i in x], g_bl, w, color=C["desc"], label="vs boundary-local stitching")
    for bars in (b1, b2):
        for b in bars:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.5, f"{b.get_height():.1f}", ha="center",
                    va="bottom", fontsize=5)
    ax.set_xticks(list(x))
    ax.set_xticklabels([f"n = {n}" for n in NS], fontsize=5.6)
    ax.set_ylabel("gain in exact\nsuccess (pts)", fontsize=5.2, linespacing=1.0)
    ax.set_ylim(0, max(g_f) * 1.35)
    ax.tick_params(axis="y", labelsize=5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=5, loc="upper left", handlelength=1, borderaxespad=0.1)
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fig = figure()
    save(fig, OUT / "TOC_image_55x50mm.pdf")
    fig.savefig(OUT / "TOC_image_55x50mm.png", dpi=600, metadata={"Software": None})
    fig.savefig(OUT / "TOC_image_55x50mm.tiff", dpi=600)
    plt.close(fig)
    prov = {"generator": "research/analysis/scripts/make_paper_c_toc.py",
            "source": "research/analysis/tables/overlap_stage3_CONFIRMATORY.json",
            "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            "content": "D-061 primary: G_f at eps_safe and G_bl, n = 12, 24, 40 (est_pts)",
            "size_mm": [55, 50], "dpi_raster": 600}
    (OUT / "TOC_IMAGE_PROVENANCE.json").write_text(json.dumps(prov, indent=1) + "\n", encoding="utf-8")
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
