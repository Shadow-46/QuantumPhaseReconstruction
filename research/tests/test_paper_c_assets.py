"""Paper C numerical/figure layer: determinism, provenance, p-value convention (D-043), C-B/E1 separation,
P10 exclusions, no raw-shard reads, frozen papers untouched, and the forbidden-claim scanner."""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from research.analysis.scripts import make_paper_c_assets as MA
from research.analysis.scripts import make_paper_c_figures as MF
from research.awqpe.runner.core import REPO_ROOT

GEN = REPO_ROOT / "Paper" / "C" / "generated"
FIG = REPO_ROOT / "Paper" / "C" / "figures"
N = MA.N_PERM
P_MIN = 1 / (N + 1)
FREEZE_TAG = "experiments-frozen-2026-10-07"
PAPER_AB_BASE = "90bc134"


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


@pytest.fixture(scope="module")
def assets_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("assets")
    MA.write_all(out, clean=False)
    return out


@pytest.fixture(scope="module")
def figs_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("figs")
    MF.write_all(out, clean=False)
    return out


@pytest.fixture(scope="module")
def prov():
    return json.loads((GEN / "ASSETS_PROVENANCE.json").read_text(encoding="utf-8"))


def generated_tex() -> dict[str, str]:
    files = sorted(GEN.glob("*.tex")) + sorted(FIG.glob("*.tex"))
    return {f.name: f.read_text(encoding="utf-8") for f in files}


def parse_text(t: str):
    """Displayed macro text -> (value, half-unit of the last displayed digit); None if not numeric."""
    s = t.replace("{,}", "").replace("$-$", "-").strip()
    m = re.fullmatch(r"(-?\d+(?:\.(\d+))?)\\times10\^\{(-?\d+)\}", s)
    if m:
        dec, exp = len(m.group(2) or ""), int(m.group(3))
        return float(m.group(1)) * 10.0 ** exp, 0.5 * 10.0 ** (exp - dec)
    m = re.fullmatch(r"-?\d+(?:\.(\d+))?", s)
    if m:
        return float(s), 0.5 * 10.0 ** -len(m.group(1) or "")
    return None


# ---------------------------------------------------------------------------------------------- determinism
def test_assets_regeneration_is_byte_identical_to_committed(assets_out):
    names = sorted(p.name for p in assets_out.iterdir())
    assert names == sorted(p.name for p in GEN.iterdir() if p.name != "README.md")
    for n in names:
        assert (assets_out / n).read_bytes() == (GEN / n).read_bytes(), n


def test_assets_two_runs_identical(assets_out, tmp_path):
    MA.write_all(tmp_path, clean=False)
    for p in assets_out.iterdir():
        assert (tmp_path / p.name).read_bytes() == p.read_bytes(), p.name


def test_figures_regeneration_is_byte_identical(figs_out):
    for n in MF.output_names():
        assert (figs_out / n).read_bytes() == (FIG / n).read_bytes(), n


def test_generators_refuse_overwrite_without_clean(assets_out, figs_out):
    with pytest.raises(SystemExit, match="REFUSED"):
        MA.write_all(assets_out, clean=False)
    with pytest.raises(SystemExit, match="REFUSED"):
        MF.write_all(figs_out, clean=False)


def test_clean_mode_only_touches_generated_files(tmp_path):
    keep = tmp_path / "README.md"
    keep.write_text("keep", encoding="utf-8")
    MF.write_all(tmp_path, clean=False)
    MF.write_all(tmp_path, clean=True)
    assert keep.read_text(encoding="utf-8") == "keep"


# ---------------------------------------------------------------------------------------------- provenance
def test_all_sources_exist_and_are_committed():
    tracked = set(git("ls-files", "research/analysis/tables").split())
    for s in set(MA.SOURCES) | set(MF.SOURCES):
        assert (MA.TABLES / s).exists(), s
        assert f"research/analysis/tables/{s}" in tracked, f"{s} is not committed"


def test_provenance_hashes_match_current_sources(prov):
    for s, h in prov["sources_sha256"].items():
        assert MA.sha(MA.TABLES / s) == h, s
    fp = json.loads((FIG / "FIGURES_PROVENANCE.json").read_text(encoding="utf-8"))
    for name, rec in fp["figures"].items():
        for s, h in rec["sources_sha256"].items():
            assert MA.sha(MA.TABLES / s) == h, (name, s)
        assert MA.sha(FIG / f"{name}.pdf") == rec["pdf_sha256"], name
    assert set(fp["figures"]) == {f"F{i}_{x}" for i, x in [(1, "model"), (2, "failure_floor"), (3, "allocation"),
                                  (4, "overlap_vs_shots"), (5, "v7"), (6, "ladder"), (7, "stopping"), (8, "noise_validation")]}


def test_every_macro_in_numbers_tex_is_registered_with_a_whitelisted_source(prov):
    tex = (GEN / "numbers.tex").read_text(encoding="utf-8")
    defined = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}  % ", tex))
    assert defined and set(defined) == set(prov["macros"])
    for name, rec in prov["macros"].items():
        assert defined[name] == rec["text"], name
        assert rec["source"] in MA.SOURCES, name
        assert rec["evidence"] in {"CONF", "VALID", "DEVONLY", "EXPLOR", "DESCR"}, name


def test_every_numeric_macro_text_matches_its_raw_value(prov):
    checked = 0
    for name, rec in prov["macros"].items():
        parsed = parse_text(rec["text"])
        if parsed is None or not isinstance(rec["raw"], (int, float)):
            continue
        val, half = parsed
        assert abs(val - rec["raw"]) <= half + 1e-12 * max(1, abs(val)), (name, rec["text"], rec["raw"])
        checked += 1
    assert checked >= 200


def test_key_macros_match_frozen_sources_independently(prov):
    mac = {k: v["raw"] for k, v in prov["macros"].items()}
    e1 = {r["eps"]: r for r in json.loads((MA.TABLES / "blao_e1_confirmatory_D044.json").read_text(encoding="utf-8"))["E1"]}
    cb = {r["eps"]: r for r in json.loads((MA.TABLES / "blao_test_CB_confirmatory_D041.json").read_text(encoding="utf-8"))["C-B"]}
    assert mac["EoneDeltaNine"] == e1["0.9"]["delta_E_pts"] and mac["EoneDeltaSafe"] == e1["eps_safe"]["delta_E_pts"]
    assert mac["CBDeltaNine"] == cb["0.9"]["delta_pts"] and mac["CBDeltaSafe"] == cb["eps_safe"]["delta_pts"]
    assert round(mac["EoneDeltaNine"], 2) == 14.22 and round(mac["EoneDeltaSafe"], 2) == 10.23
    assert round(mac["CBDeltaNine"], 2) == 18.81
    p5 = pd.read_csv(MA.TABLES / "p5_test_primary.csv").set_index(["policy", "decoder"])
    assert mac["PfiveEigDeltaNine"] == pytest.approx(100 * p5.loc[("eig_cell", "awqpe"), "diff_p_tol"])
    assert mac["PfiveEigDeltaDtwo"] == pytest.approx(100 * p5.loc[("eig_cell", "likelihood"), "diff_p_tol"])
    p6 = pd.read_csv(MA.TABLES / "p6_test_primary_family.csv").set_index(["variant", "decoder"])
    assert mac["PsixExtNineDelta"] == pytest.approx(100 * p6.loc[("ext_v1_gated_A2", "awqpe_ext"), "diff_p_tol"])
    b = json.loads((MA.TABLES / "p10b_summary_FROZEN.json").read_text(encoding="utf-8"))
    assert mac["PtenbJitterMaxTV"] == b["jitter"]["max_tv"] and prov["macros"]["PtenbJitterMaxTV"]["text"] == "0.0185"
    rep = json.loads((MA.TABLES / "p10a_replication_summary_FROZEN.json").read_text(encoding="utf-8"))
    assert mac["PtenaPooledClusters"] == rep["analyses"]["pooled_both_runs"]["awqpe"]["clusters"] == 144


# ---------------------------------------------------------------------------------------------- p-values (D-043)
def p_macros(prov):
    return {k: v for k, v in prov["macros"].items()
            if re.search(r"\(b\+1\)/\(N\+1\)|Holm|p_two_sided", v["selector"]) and not re.search(r"count", v["selector"])}


def test_no_p_value_is_zero_and_all_follow_phipson_smyth(prov):
    pm = p_macros(prov)
    assert len(pm) >= 20
    for name, rec in pm.items():
        assert rec["raw"] >= P_MIN - 1e-15, name
        assert parse_text(rec["text"])[0] > 0, name
        if "Holm" not in rec["selector"] and "Holm" not in name:
            b = rec["raw"] * (N + 1) - 1
            assert abs(b - round(b)) < 1e-6, (name, rec["raw"])


def test_corrected_p_and_holm_helpers():
    assert MA.corrected_p(0.0) == pytest.approx(1 / 20001)
    assert MA.corrected_p(0.00075) == pytest.approx(16 / 20001)
    with pytest.raises(ValueError):
        MA.corrected_p(0.123456789)
    h = MA.holm({"a": 0.01, "b": 0.04, "c": 0.03})
    assert h == pytest.approx({"a": 0.03, "b": 0.06, "c": 0.06})


def test_no_zero_p_in_any_generated_tex():
    bad = re.compile(r"p\s*(=|<)\s*\$?\s*0(\.0+)?\s*\$?(?![.\d])|\$0(\.0+)?\$\s*&|&\s*\$0(\.0+)?\$")
    for name, txt in generated_tex().items():
        hit = bad.search(txt)
        assert not hit, (name, hit.group(0) if hit else "")


# ---------------------------------------------------------------------------------------------- C-B vs E1
def test_cb_and_e1_macros_are_disjoint_by_source(prov):
    for name, rec in prov["macros"].items():
        if name.startswith("Eone"):
            assert rec["source"] == "blao_e1_confirmatory_D044.json", name
        if name.startswith("CB"):
            assert rec["source"] != "blao_e1_confirmatory_D044.json", name


def test_t4_has_separate_cb_and_e1_panels_with_required_columns():
    t4 = (GEN / "tab_T4.tex").read_text(encoding="utf-8")
    assert "Comparison & $\\varepsilon$ & Baseline & Proposed & $\\Delta$ (pts) & 95\\% CI & Adjusted $p$ & Evidence class" in t4
    a, b = t4.index("A. C-B: decoder comparison on identical overlap data"), t4.index("B. E1: equal-or-greater-U comparison")
    assert a < b
    panel_a, panel_b = t4[a:b], t4[b:]
    assert "faithful" not in panel_a and "awqpeext" not in panel_b
    assert re.findall(r"^C-B &", panel_a, re.M) and not re.findall(r"^E1 &", panel_a, re.M)
    assert re.findall(r"^E1 &", panel_b, re.M) and not re.findall(r"^C-B &", panel_b, re.M)
    assert t4.count("\\CONF{} \\\\") == 4


def test_f6_caption_states_the_three_required_points():
    cap = (FIG / "F6_ladder.tex").read_text(encoding="utf-8")
    assert "decoder comparison" in cap and "equal-cost comparison" in cap
    assert "Not every step is a hypothesis test" in cap
    assert "\\EoneDeltaNine" in cap and "\\CBDeltaNine" in cap and "\\DEVONLY" in cap


# ---------------------------------------------------------------------------------------------- P10 exclusions
def test_p10_unreproducible_quantities_are_excluded(prov):
    assert set(prov["excluded"]) == set(MA.EXCLUDED)
    assert not any("R2" in k or "Rsq" in k for k in prov["macros"])
    p10 = {k: v for k, v in prov["macros"].items() if k.startswith("Pten")}
    assert p10 and all(v["raw"] != 132 for v in p10.values())
    for name, txt in generated_tex().items():
        for line in txt.splitlines():
            if re.search(r"\b132\b|0\.94\b|200k|R\\\^\{\}2|KS p 0\.72", line):
                assert name == "tab_S_Pten.tex" and re.search(r"excluded|NOT\\_REPRODUCED|UNAVAILABLE", line), (name, line)


# ---------------------------------------------------------------------------------------------- no raw shards
def test_generators_do_not_reference_raw_results():
    for mod in (MA, MF):
        code = Path(mod.__file__).read_text(encoding="utf-8").split('"""', 2)[2]  # code after the module docstring
        for tok in ("read_parquet", "research/results", '"results"', "shards", "glob("):
            assert tok not in code, (mod.__name__, tok)


def test_runtime_reads_only_whitelisted_tables(tmp_path, monkeypatch):
    seen = []
    orig_csv, orig_text = pd.read_csv, Path.read_text

    def rec_csv(p, *a, **k):
        seen.append(Path(p))
        return orig_csv(p, *a, **k)

    def rec_text(self, *a, **k):
        seen.append(Path(self))
        return orig_text(self, *a, **k)

    def boom(*a, **k):
        raise AssertionError("raw parquet read attempted")

    monkeypatch.setattr(pd, "read_csv", rec_csv)
    monkeypatch.setattr(pd, "read_parquet", boom)
    monkeypatch.setattr(Path, "read_text", rec_text)
    MA.write_all(tmp_path / "a", clean=False)
    MF.write_all(tmp_path / "f", clean=False)
    root = REPO_ROOT.resolve()
    repo = [p.resolve() for p in seen if root in p.resolve().parents]
    assert repo
    for p in repo:
        assert p.parent == MA.TABLES.resolve() and p.name in set(MA.SOURCES) | set(MF.SOURCES), p


# ---------------------------------------------------------------------------------------------- frozen papers / code
def test_paper_a_and_b_untouched():
    paths = [p for p in git("ls-tree", "-r", "--name-only", PAPER_AB_BASE, "--", "Paper").split()
             if not (p.startswith("Paper/C/") or p.startswith("Paper/C_") or p == "Paper/refs_C.bib")]
    assert paths
    assert git("diff", "--name-only", PAPER_AB_BASE, "--", *paths) == ""


# Files added after the freeze under their own decision records (D-048 dev pilot, D-049 ES1 freeze). They are new
# experiments; no file present at the freeze tag may change.
POST_FREEZE_ADDITIONS = {
    "research/awqpe/run_es_pilot.py",
    "research/configs/es_dev_pilot.yaml",
    "research/configs/es_confirm.yaml",
}


def test_frozen_experiment_code_and_configs_untouched():
    scope = ("research/awqpe", "research/configs")
    assert git("diff", "--name-only", "--diff-filter=a", FREEZE_TAG, "--", *scope) == ""
    added = set(git("diff", "--name-only", "--diff-filter=A", FREEZE_TAG, "--", *scope).split())
    assert added <= POST_FREEZE_ADDITIONS, added - POST_FREEZE_ADDITIONS


# ---------------------------------------------------------------------------------------------- forbidden claims
FORBIDDEN = [
    r"improves\s+(\\awqpe\{\}|AWQPE)\s+by",
    r"BLAO\s+improves",
    r"superior\s+placement|placement\s+algorithm\s+(is\s+)?superior",
    r"boundary-local\s+placement\s+(beats|outperforms|is\s+better)",
    r"beats\s+global[- ]EIG",
    r"universal(ly)?\s+(improve|better|advantage)",
    r"(hardware|noise)[- ]robust(ness)?\s+of\s+(BLAO|\\awqpebl)",
    r"bands?\s+explain(s)?\s+all\s+harms",
    # D2 / awqpe_ext / awqpe_bl must never be named AWQPE
    r"(\\Dtwo\{\}|\bD2\b|\\awqpeext\{\}|\\awqpebl\{\}|awqpe\\?_(ext|bl))\s*(\(|is\s+|=\s*|,\s*i\.e\.\s*)(\\awqpe\{\}|AWQPE\b)",
    r"(\\awqpe\{\}|AWQPE)[- ](D2|ext|bl)\b",
]


def forbidden_hits(text: str) -> list[str]:
    return [m.group(0) for pat in FORBIDDEN for m in re.finditer(pat, text, re.I)]


@pytest.mark.parametrize("bad", [
    "awqpe_bl improves AWQPE by 18.8 points", "BLAO improves AWQPE by 19 points", "a superior placement rule",
    "boundary-local placement beats global EIG", "universally better", "noise robustness of BLAO",
    "the V7 bands explain all harms", "\\Dtwo{} (\\awqpe{})", "AWQPE-bl decoder", "\\awqpebl{} is AWQPE"])
def test_forbidden_scanner_flags_bad_claims(bad):
    assert forbidden_hits(bad)


@pytest.mark.parametrize("ok", [
    "faithful \\awqpe{} ($\\varepsilon=0.9$)", "\\Dtwo{}, \\awqpeext{} and \\awqpebl{} are not \\awqpe{}.",
    "versus spending the same U-queries on shots decoded by faithful \\awqpe{}", "it is not an improvement of \\awqpe{} itself",
    "AWQPE ($\\varepsilon_{\\rm safe}$)", "not an account of all harms", "no measurable advantage over global-EIG placement"])
def test_forbidden_scanner_allows_legitimate_awqpe_uses(ok):
    assert forbidden_hits(ok) == []


def test_generated_layer_has_no_forbidden_claims():
    for name, txt in generated_tex().items():
        assert forbidden_hits(txt) == [], name
