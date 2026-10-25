"""Build a self-contained, local-only code and data release of the Paper C research (not published or pushed).

    python release/make_release.py            # writes release/build/paper_c_release/ and a zip next to it

Contents: the research code (research/awqpe, research/overlap, research/analysis/scripts, research/tests), all
configurations, the committed summaries (research/analysis/tables), the decision records and reports (docs/), the
Paper C LaTeX sources with every generated layer, the licence, a pinned requirements lock, REPRODUCE.md (every generated
table, macro layer and figure mapped to its generator and source summaries, read from the provenance files) and
MANIFEST.sha256. Raw per-trial run shards (research/results) are not copied; their fingerprints are listed in
docs/FREEZE_MANIFEST.md so the archive can be checked against them.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "release" / "build" / "paper_c_release"
# Scientific records only; meeting briefings, slides and planning notes stay out of the release.
DOCS = ["DECISIONS.md", "FREEZE_MANIFEST.md", "EXPERIMENT_PROTOCOL.md", "AWQPE_IMPLEMENTATION_NOTES.md", "BLAO_DESIGN.md",
        "BLAO_PILOT.md", "BLAO_VALIDATION.md", "OVERLAP_THEORY.md", "STAGE1_REPORT.md", "STAGE2_REPORT.md",
        "STAGE3_REPORT.md", "D063_REPORT.md", "D064_REPORT.md", "TRELLIS_AUDIT_2026-10-14.md",
        "TRELLIS_FEASIBILITY_REPORT.md", "NOTE_OVERLAP_PRIOR_ART_2509_05010.md", "PRIOR_ART_D064.md",
        "REFERENCE_CHECK.md", "RESULTS_SUMMARY.md", "PAPER_C_PHASE_LOG.md"]
HOME = re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s]+")  # local home directories are replaced by <home>
COPY = ["research/awqpe", "research/overlap", "research/analysis/scripts", "research/analysis/tables", "research/tests",
        "research/configs", *(f"docs/{d}" for d in DOCS), "Paper/C", "Paper/refs_C.bib", "Paper/C_master.tex", "Paper/C_supplementary.tex",
        "Paper/C_master_1col.tex", "Paper/C_supplementary_1col.tex", "LICENSE", "requirements.txt", "pytest.ini",
        "research/__init__.py", "research/analysis/__init__.py"]
SKIP_PARTS = {"__pycache__", "build", ".pytest_cache", "submission_AQT"}  # no submission drafts in the release
LAYERS = ["Paper/C/generated", "Paper/C/generated_ext", "Paper/C/generated_s3", "Paper/C/generated_d063",
          "Paper/C/generated_d064", "Paper/C/figures", "Paper/C/figures_s3"]
PROV = ("ASSETS_PROVENANCE.json", "ASSETS_EXT_PROVENANCE.json", "ASSETS_S3_PROVENANCE.json", "ASSETS_D063_PROVENANCE.json",
        "ASSETS_D064_PROVENANCE.json", "FIGURES_PROVENANCE.json")


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def copy_tree(rel: str) -> int:
    src = REPO / rel
    if not src.exists():
        return 0
    if src.is_file():
        (OUT / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, OUT / rel)
        return 1
    n = 0
    for p in src.rglob("*"):
        if p.is_file() and not (SKIP_PARTS & set(p.relative_to(REPO).parts)):
            dst = OUT / p.relative_to(REPO)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, dst)
            n += 1
    return n


def reproduce_md() -> str:
    lines = ["# Reproducing every number, table and figure of Paper C", "",
             "Every quantity in the manuscript is typeset from a generated layer. Each layer is written by one script from",
             "committed summaries in `research/analysis/tables/`, and each summary comes from a frozen run. Regenerate a",
             "layer with `python -m <generator module> --clean`; its tests check byte-identical regeneration and current",
             "source hashes.", ""]
    for layer in LAYERS:
        prov = next((json.loads((REPO / layer / f).read_text(encoding="utf-8")) for f in PROV if (REPO / layer / f).exists()), None)
        if prov is None:
            continue
        srcs = sorted(prov.get("sources_sha256", {}) or {})
        if not srcs and "figures" in prov:  # the figure layer records its sources per figure
            srcs = sorted({s for f in prov["figures"].values() for s in f.get("sources", [])})
        lines += [f"## `{layer}`", f"- generator: `{prov.get('generator', 'see provenance file')}`",
                  f"- sources ({len(srcs)}): " + (", ".join(f"`{s}`" for s in srcs) if srcs else "see provenance file"), ""]
    lines += ["## `Paper/C/figures_s3`", "- written by `research/analysis/scripts/make_paper_c_assets_s3.py` (F9) and "
              "recorded in `Paper/C/generated_s3/ASSETS_S3_PROVENANCE.json`", ""]
    lines += ["## Runs", "Raw run directories are not included. Their launch commits, configuration hashes and fingerprints are",
              "in `docs/FREEZE_MANIFEST.md`; a run regenerated from its configuration and seed reproduces its fingerprint",
              "(`research/analysis/scripts/stage1_validate.py::run_fingerprint`).", "",
              "## Tests", "`python -m pytest research/tests` (about 20 minutes on a laptop)."]
    return "\n".join(lines) + "\n"


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    n = sum(copy_tree(r) for r in COPY)
    for p in OUT.rglob("*"):
        if p.suffix in {".md", ".py", ".yaml", ".yml", ".json", ".tex", ".txt", ".csv"}:
            try:
                t = p.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            if HOME.search(t):
                p.write_text(HOME.sub("<home>", t), encoding="utf-8", newline="")
    lock = subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True).stdout
    (OUT / "requirements-lock.txt").write_text(lock, encoding="utf-8")
    (OUT / "REPRODUCE.md").write_text(reproduce_md(), encoding="utf-8")
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    (OUT / "README.md").write_text(
        "# Paper C: code and data release (local build; not yet published)\n\n"
        f"Built from commit `{commit}`.\n\n"
        "This archive accompanies *Decoding, Not Overlap, Carries the Gain in Windowed Quantum Phase Estimation*. It\n"
        "contains the simulator, the decoders (trellis, carry-aware stitching, faithful AWQPE as implemented from the arXiv\n"
        "text, the boundary-local decoder, our reimplementation of the arXiv:2509.05010 stitching and an SMC baseline), the\n"
        "adaptive controllers, every experiment configuration, the decision records (`docs/DECISIONS.md`), the committed\n"
        "summaries and the LaTeX sources with all generated layers. See `REPRODUCE.md`.\n\n"
        "Install: `python -m venv .venv`, then `pip install -r requirements-lock.txt` inside it.\n"
        "Licence: Apache-2.0 (`LICENSE`).\n", encoding="utf-8")
    files = sorted(p for p in OUT.rglob("*") if p.is_file())
    (OUT / "MANIFEST.sha256").write_text("".join(f"{sha(p)}  {p.relative_to(OUT).as_posix()}\n" for p in files), encoding="utf-8")
    zp = shutil.make_archive(str(OUT), "zip", OUT.parent, OUT.name)
    print(f"copied {n} files; {len(files) + 1} in the release; archive {zp} ({Path(zp).stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
