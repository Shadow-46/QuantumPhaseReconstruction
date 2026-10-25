"""Paper C D-064 asset layer: deterministic regeneration, provenance, agreement with the committed D-064 summaries,
p-value convention, evidence labels and untouched earlier layers."""

from __future__ import annotations

import json
import re
import subprocess

import pytest

from research.analysis.scripts import make_paper_c_assets_d064 as A
from research.awqpe.runner.core import REPO_ROOT

GEN = REPO_ROOT / "Paper" / "C" / "generated_d064"


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


@pytest.fixture(scope="module")
def prov():
    return json.loads((GEN / "ASSETS_D064_PROVENANCE.json").read_text(encoding="utf-8"))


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
    for fam in ("S", "B", "P"):
        d = json.loads((A.TABLES / f"d064_{fam}_CONFIRMATORY.json").read_text(encoding="utf-8"))
        assert m[f"Dsf{fam}Pass"]["raw"] == sum(r["decision"] == "PASS" for r in d["primary"])
    E = json.loads((A.TABLES / "d064_E_CONFIRMATORY.json").read_text(encoding="utf-8"))
    for r in E["primary"]:
        name = f"DsfE{A.NW[int(r['cell'][1:])]}"
        assert m[name]["raw"] == r["est_pts"] and m[name + "Decision"]["raw"] == r["decision"]


def test_table_has_all_rows():
    t = (GEN / "tab_T10_d064.tex").read_text(encoding="utf-8")
    assert sum(ln.startswith(("E &", "S &", "B &", "P &")) for ln in t.splitlines()) == 3 + 10 + 3 + 4


def test_no_zero_p_and_no_negative_zero(prov):
    bad = re.compile(r"p\s*(=|<)\s*\$?\s*0(\.0+)?\s*\$?(?![.\d])|\$0(\.0+)?\$\s*&|&\s*\$0(\.0+)?\$")
    for f in GEN.glob("*.tex"):
        t = f.read_text(encoding="utf-8")
        assert not bad.search(t) and "$-$0.00" not in t, f.name


def test_evidence_labels(prov):
    for k, v in prov["macros"].items():
        if k.startswith("DsfRt"):
            assert v["evidence"] == "DESCR", k
    assert "\\CONF{}" in (GEN / "tab_T10_d064.tex").read_text(encoding="utf-8")


def test_no_forbidden_claims():
    from research.tests.test_paper_c_assets import forbidden_hits
    for f in GEN.glob("*.tex"):
        assert forbidden_hits(f.read_text(encoding="utf-8")) == [], f.name


def test_earlier_layers_untouched():
    assert git("diff", "--name-only", "HEAD", "--", "Paper/C/generated", "Paper/C/generated_ext", "Paper/C/figures",
               "Paper/C/generated_s3", "Paper/C/figures_s3", "Paper/C/generated_d063") == ""
