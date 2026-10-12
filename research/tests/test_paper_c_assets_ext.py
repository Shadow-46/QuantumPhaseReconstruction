"""Paper C extension asset layer (research phase, D-047..D-050): determinism, provenance, p-value convention,
agreement with sources, Prop. 2 against the verified predicate, and label discipline (ES1 confirmatory; D1 exploratory)."""

from __future__ import annotations

import json
import re
import subprocess

import numpy as np
import pytest

from research.analysis.scripts import make_paper_c_assets_ext as X
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import predicted_failure, safe_epsilon

GEN = REPO_ROOT / "Paper" / "C" / "generated_ext"


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


@pytest.fixture(scope="module")
def prov():
    return json.loads((GEN / "ASSETS_EXT_PROVENANCE.json").read_text(encoding="utf-8"))


def test_regeneration_is_byte_identical(tmp_path):
    X.write_all(tmp_path, clean=False)
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == sorted(p.name for p in GEN.iterdir())
    for n in names:
        assert (tmp_path / n).read_bytes() == (GEN / n).read_bytes(), n


def test_sources_committed_and_hashes_current(prov):
    tracked = set(git("ls-files", "research/analysis/tables").split())
    for s, h in prov["sources_sha256"].items():
        assert f"research/analysis/tables/{s}" in tracked, s
        assert X.sha(X.TABLES / s) == h, s


def test_no_p_value_is_zero(prov):
    ps = {k: v for k, v in prov["macros"].items() if k.startswith(("EsP", "EsHolm")) and not k.startswith(("EsPbl", "EsPshots"))}
    assert len(ps) == 8
    for k, v in ps.items():
        assert v["raw"] >= 1 / 20001 - 1e-15, k


def test_es1_macros_match_source_and_are_confirmatory(prov):
    d = json.loads((X.TABLES / "es1_confirmatory_D049.json").read_text(encoding="utf-8"))["primary"]
    for key, r in d.items():
        c, e = key.split("|")
        name = f"EsDelta{X.CELL[c]}{X.EPS[e]}"
        assert prov["macros"][name]["raw"] == r["delta_pts"]
        assert prov["macros"][name]["evidence"] == "CONF"
        assert r["decision"] in {"PASS", "FAIL", "INCONCLUSIVE"}


def test_d1_is_exploratory_only(prov):
    d1 = {k: v for k, v in prov["macros"].items() if k.startswith("Done")}
    assert d1 and all(v["evidence"] == "EXPLOR" for v in d1.values())
    assert "EXPLORATORY" in X.src("d1_decoder_ceiling_EXPLORATORY.json")["label"]


def test_failure_measure_matches_verified_predicate():
    rng = np.random.default_rng(11)
    phi = rng.random(400_000)
    for widths in ([4, 4], [2, 2, 2, 2], [3, 2, 3], [6, 4, 2]):
        for eps in (0.5, 0.8, 0.9, 0.99):
            f = X.failure_measure(widths, eps)
            mc = predicted_failure(phi, widths, eps)[0].mean()
            se = max(np.sqrt(f * (1 - f) / len(phi)), 1e-6)
            assert abs(f - mc) <= 5 * se, (widths, eps, f, mc)
        assert X.failure_measure(widths, safe_epsilon(widths)) == 0.0


def test_approved_generated_assets_untouched():
    assert git("diff", "--name-only", "HEAD", "--", "Paper/C/generated", "Paper/C/figures") == ""


def test_no_forbidden_claims_in_extension_layer():
    from research.tests.test_paper_c_assets import forbidden_hits
    for f in GEN.glob("*.tex"):
        assert forbidden_hits(f.read_text(encoding="utf-8")) == [], f.name


def test_no_zero_p_text_in_extension_tables():
    bad = re.compile(r"p\s*(=|<)\s*\$?\s*0(\.0+)?\s*\$?(?![.\d])|\$0(\.0+)?\$\s*&|&\s*\$0(\.0+)?\$")
    for f in GEN.glob("*.tex"):
        assert not bad.search(f.read_text(encoding="utf-8")), f.name
