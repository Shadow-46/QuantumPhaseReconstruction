"""Paper C Stage 0-3 asset layer (D-062): deterministic regeneration, provenance, agreement with the committed D-061
summary, p-value convention, evidence-label discipline (Stage 2 development only) and untouched approved layers."""

from __future__ import annotations

import json
import re
import subprocess

import pytest

from research.analysis.scripts import make_paper_c_assets_s3 as S
from research.awqpe.runner.core import REPO_ROOT

GEN = REPO_ROOT / "Paper" / "C" / "generated_s3"
FIG = REPO_ROOT / "Paper" / "C" / "figures_s3"


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


@pytest.fixture(scope="module")
def prov():
    return json.loads((GEN / "ASSETS_S3_PROVENANCE.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def d061():
    return json.loads((S.TABLES / "overlap_stage3_CONFIRMATORY.json").read_text(encoding="utf-8"))


def test_regeneration_is_byte_identical(tmp_path):
    out, fig = tmp_path / "gen", tmp_path / "fig"
    S.write_all(out, fig, clean=False)
    for new, ref in ((out, GEN), (fig, FIG)):
        names = sorted(p.name for p in new.iterdir())
        assert names == sorted(p.name for p in ref.iterdir())
        for n in names:
            assert (new / n).read_bytes() == (ref / n).read_bytes(), n


def test_refuses_to_overwrite_without_clean(tmp_path):
    S.write_all(tmp_path / "g", tmp_path / "f", clean=False)
    with pytest.raises(SystemExit):
        S.write_all(tmp_path / "g", tmp_path / "f", clean=False)


def test_sources_committed_and_hashes_current(prov):
    tracked = set(git("ls-files", "research/analysis/tables").split())
    assert set(prov["sources_sha256"]) == set(S.SOURCES)
    for s, h in prov["sources_sha256"].items():
        assert f"research/analysis/tables/{s}" in tracked, s
        assert S.sha(S.TABLES / s) == h, s


def test_d061_macros_match_source_independently(prov, d061):
    assert d061["split"] == "test" and "CONFIRMATORY" in d061["label"]
    key = {("G_bl", None): "Gbl", ("G_f", "0.9"): "GfNine", ("G_f", "eps_safe"): "GfSafe"}
    word = {12: "Twelve", 24: "TwentyFour", 40: "Forty"}
    assert len(d061["primary"]) == 9
    m = prov["macros"]
    for r in d061["primary"]:
        name = f"Sthree{key[(r['test'], r['eps'])]}{word[r['n']]}"
        assert m[name]["raw"] == r["est_pts"] and m[name]["evidence"] == "CONF"
        assert m[name + "CILo"]["raw"] == r["ci95_pts"][0] and m[name + "CIHi"]["raw"] == r["ci95_pts"][1]
        assert m[name]["text"] == f"{r['est_pts']:.2f}"
        assert r["decision"] == "PASS"
    assert m["SthreePass"]["raw"] == 9 and m["SthreeTrials"]["raw"] == d061["trials"]


def test_t8_table_has_nine_rows_matching_source(d061):
    tex = (GEN / "tab_T8_decoder_gain.tex").read_text(encoding="utf-8")
    rows = [ln for ln in tex.splitlines() if ln.startswith("Trellis")]
    assert len(rows) == 9
    for r in d061["primary"]:
        cell = f"& ${r['n']}$ & {r['est_pts']:.2f} & [{r['ci95_pts'][0]:.2f}, {r['ci95_pts'][1]:.2f}]"
        assert any(cell in ln for ln in rows), r


def test_no_p_value_is_zero(prov):
    for k in ("SthreeP", "SthreeHolm"):
        assert prov["macros"][k]["raw"] >= 1 / 20001 - 1e-15, k
    bad = re.compile(r"p\s*(=|<)\s*\$?\s*0(\.0+)?\s*\$?(?![.\d])|\$0(\.0+)?\$\s*&|&\s*\$0(\.0+)?\$")
    for f in GEN.glob("*.tex"):
        assert not bad.search(f.read_text(encoding="utf-8")), f.name


def test_evidence_labels(prov):
    for k, v in prov["macros"].items():
        if k.startswith("Stwo"):
            assert v["evidence"] == "DEV" and v["source"] == "overlap_stage2_DEV.json", k
        if k.startswith("Sthree") and v["evidence"] == "CONF":
            assert v["source"] == "overlap_stage3_CONFIRMATORY.json", k
    assert prov["tables"]["tab_S_Stage2"]["evidence"] == "DEV"
    assert "\\DEVONLY{}" in (GEN / "tab_S_Stage2.tex").read_text(encoding="utf-8")
    assert "\\CONF{}" in (GEN / "tab_T8_decoder_gain.tex").read_text(encoding="utf-8")
    assert "\\EXPLOR{}" in (GEN / "tab_S_Stage3_secondary.tex").read_text(encoding="utf-8")


def test_no_negative_zero():
    for f in list(GEN.glob("*.tex")) + list(FIG.glob("*.tex")):
        assert "$-$0.00" not in f.read_text(encoding="utf-8"), f.name


def test_no_forbidden_claims_in_s3_layer():
    from research.tests.test_paper_c_assets import forbidden_hits
    for f in list(GEN.glob("*.tex")) + list(FIG.glob("*.tex")):
        assert forbidden_hits(f.read_text(encoding="utf-8")) == [], f.name


def test_approved_layers_untouched():
    assert git("diff", "--name-only", "HEAD", "--", "Paper/C/generated", "Paper/C/generated_ext", "Paper/C/figures") == ""
