"""Paper C D-063 asset layer: deterministic regeneration, provenance, agreement with the committed D-063 summaries,
p-value convention, evidence labels and untouched earlier layers."""

from __future__ import annotations

import json
import re
import subprocess

import pytest

from research.analysis.scripts import make_paper_c_assets_d063 as A
from research.awqpe.runner.core import REPO_ROOT

GEN = REPO_ROOT / "Paper" / "C" / "generated_d063"


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


@pytest.fixture(scope="module")
def prov():
    return json.loads((GEN / "ASSETS_D063_PROVENANCE.json").read_text(encoding="utf-8"))


def test_regeneration_is_byte_identical(tmp_path):
    A.write_all(tmp_path, clean=False)
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == sorted(p.name for p in GEN.iterdir())
    for n in names:
        assert (tmp_path / n).read_bytes() == (GEN / n).read_bytes(), n


def test_sources_committed_and_hashes_current(prov):
    tracked = set(git("ls-files", "research/analysis/tables").split())
    assert set(prov["sources_sha256"]) == set(A.SOURCES)
    for s, h in prov["sources_sha256"].items():
        assert f"research/analysis/tables/{s}" in tracked, s
        assert A.sha(A.TABLES / s) == h, s


def test_macros_match_sources_independently(prov):
    m = prov["macros"]
    N = json.loads((A.TABLES / "d063_N_CONFIRMATORY.json").read_text(encoding="utf-8"))
    H = json.loads((A.TABLES / "d063_H_CONFIRMATORY.json").read_text(encoding="utf-8"))
    assert m["DsxNPass"]["raw"] == sum(r["decision"] == "PASS" for r in N["primary"]) and m["DsxNTests"]["raw"] == 18
    assert m["DsxNGblMax"]["raw"] == max(r["est_pts"] for r in N["primary"] if r["test"] == "G_bl")
    for r in H["primary"]:
        if r["test"] in ("a", "b"):
            name = f"DsxH{r['test']}{A.NW[int(r['cell'][1:])]}"
            assert m[name]["raw"] == r["est_pts"] and m[name]["evidence"] == "CONF"
    for e in H["equivalence"]:
        assert m[f"DsxHd{A.NW[int(e['cell'][1:])]}Decision"]["raw"] == e["decision"]


def test_tables_have_all_rows():
    t9 = (GEN / "tab_T9_d063.tex").read_text(encoding="utf-8")
    assert sum(ln.startswith(("W &", "H &")) for ln in t9.splitlines()) == 6 + 8 + 2
    sn = (GEN / "tab_S_d063_noise.tex").read_text(encoding="utf-8")
    assert sum(" & Trellis" in ln for ln in sn.splitlines()) == 18


def test_no_zero_p_and_no_negative_zero(prov):
    bad = re.compile(r"p\s*(=|<)\s*\$?\s*0(\.0+)?\s*\$?(?![.\d])|\$0(\.0+)?\$\s*&|&\s*\$0(\.0+)?\$")
    for f in GEN.glob("*.tex"):
        t = f.read_text(encoding="utf-8")
        assert not bad.search(t) and "$-$0.00" not in t, f.name


def test_evidence_labels(prov):
    for k, v in prov["macros"].items():
        if k.startswith("DsxAer"):
            assert v["evidence"] == "VALID", k
    assert "\\CONF{}" in (GEN / "tab_T9_d063.tex").read_text(encoding="utf-8")


def test_no_forbidden_claims():
    from research.tests.test_paper_c_assets import forbidden_hits
    for f in GEN.glob("*.tex"):
        assert forbidden_hits(f.read_text(encoding="utf-8")) == [], f.name


def test_earlier_layers_untouched():
    assert git("diff", "--name-only", "HEAD", "--", "Paper/C/generated", "Paper/C/generated_ext", "Paper/C/figures",
               "Paper/C/generated_s3", "Paper/C/figures_s3") == ""
