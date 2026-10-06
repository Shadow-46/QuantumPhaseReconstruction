"""Pre-launch audit of the frozen C-B confirmatory configuration, fresh-pool guard and analysis mode (D-041).

Nothing here computes a C-B trajectory: the test pool is generated only as phase values, and every analysis test
uses synthetic frames or the (already analysed) dev manifest.
"""

import json
import sys

import numpy as np
import pandas as pd
import pytest

from research.analysis.scripts import summarize_blao_dev as S
from research.awqpe import run_blao_dev as D
from research.awqpe.decode.awqpe_bl import ELIGIBLE_WIDTH, y_safe_bounds
from research.awqpe.runner.core import REPO_ROOT, common_arguments, config_hash, load_config, resolve_config

CONF = REPO_ROOT / "research" / "configs"
TEST = load_config(CONF / "blao_test.yaml")
DEV = load_config(CONF / "blao_dev.yaml")
DEV_RUN = REPO_ROOT / "research" / "results" / "blao_dev" / "20261004T104509Z"
TRAJECTORY_KEYS = ["strata", "stratum_allocation", "partitions", "replicates", "phases_per_shard", "S0", "r", "A", "dS",
                   "stream_multiplier", "continuation_cap_factor", "likelihood_refine", "variants", "verification", "base_commit"]


@pytest.fixture(scope="module")
def test_specs():
    return D.shards(TEST)


# --- frozen configuration --------------------------------------------------------------------------------------

def test_cb_config_exact_values():
    assert (TEST["experiment_id"], TEST["split"], TEST["master_seed"]) == ("blao_test", "test", 20261012)
    assert TEST["partitions"] == [[4, 4, 4], [4, 4, 4, 4]] and TEST["replicates"] == 3
    assert TEST["stratum_allocation"] == {"S1_final_half": 2172, "S2_boundary": 2172, "S4_uniform": 2171}
    assert (TEST["S0"], TEST["dS"], TEST["r"], TEST["A"]) == (4, "S0", 2, 2)
    assert [v["label"] for v in TEST["variants"]][0] == "ext_v1_eig_A2"
    assert TEST["trackB"]["eps"] == ["0.9", "eps_safe"] and TEST["trackB"]["delta_B"] == 0.01
    assert TEST["decoder"] == {"primary": "awqpe_bl", "baseline": "awqpe_ext", "eligible_width": 4, "y_safe": [4, 10]}
    assert ELIGIBLE_WIDTH == TEST["decoder"]["eligible_width"] and list(y_safe_bounds(16)) == TEST["decoder"]["y_safe"]


def test_cb_config_differs_from_dev_only_in_pool_identity():
    for k in TRAJECTORY_KEYS:
        assert TEST[k] == DEV[k], k
    assert (TEST["master_seed"], TEST["split"], TEST["experiment_id"]) != (DEV["master_seed"], DEV["split"], DEV["experiment_id"])


def test_cb_config_hash_frozen(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["x", "--config", str(CONF / "blao_test.yaml")])
    cfg = resolve_config(common_arguments("", "blao_test.yaml").parse_args())
    assert config_hash(cfg) == S.CB_CONFIG_HASH == "219b67202defc558"


def test_cb_pool_and_shards(test_specs):
    pf = D.preflight(TEST, test_specs)
    for w in ("4-4-4", "4-4-4-4"):
        p = pf["pool"][w]
        assert (p["clusters"], p["trials"], p["shards"], p["exact_numerator_ties"]) == (6515, 19545, 543, 0)
        assert p["by_stratum"] == TEST["stratum_allocation"]
    assert sum(p["trials"] for p in pf["pool"].values()) == 39090 and len(test_specs) == 1086
    assert [p["phase_id"].split(":")[0] for p in test_specs[0]["phases"]] == ["test"] * 12


def test_cb_verification_shards_fixed(test_specs):
    v = D.select_verification_shards(TEST, test_specs)
    assert [(x["cell"], x["shard_id"]) for x in v] == [("4-4-4", "w4-4-4_c0074"), ("4-4-4-4", "w4-4-4-4_c0182")]


# --- fresh-pool guard ------------------------------------------------------------------------------------------

def test_guard_sees_dev_pool_and_test_pool_is_distinct(test_specs):
    g = D.fresh_pool_check(test_specs, TEST)
    others = [c for c in CONF.glob("*.yaml") if "stratum_allocation" in load_config(c) and load_config(c)["experiment_id"] != "blao_test"]
    assert g["pass"] and g["n_prior_allocation_pools"] == 13030 * len(others)  # every other allocation pool (dev, E1, ...)
    assert any(t.startswith("blao_dev.yaml") for t in g["tables"]) and not any(t.startswith("blao_test.yaml") for t in g["tables"])
    dev = np.concatenate([D.phase_pool(DEV, w).phi.to_numpy() for w in DEV["partitions"]])
    new = np.concatenate([[p["phi"] for p in s["phases"]] for s in test_specs])
    assert not np.intersect1d(dev, new).size


def test_guard_rejects_accidental_reuse_of_dev_pool():
    reuse = {**TEST, "master_seed": DEV["master_seed"], "split": DEV["split"]}  # a test config that regenerates the dev pool
    g = D.fresh_pool_check(D.shards(reuse), reuse)
    assert not g["pass"] and g["min_distance"] == 0.0


def test_guard_dev_behaviour_unchanged():
    specs = D.shards(DEV)
    pf = D.preflight(DEV, specs)
    assert [(v["cell"], v["shard_id"]) for v in pf["verification_shards"]] == [("4-4-4", "w4-4-4_c0073"), ("4-4-4-4", "w4-4-4-4_c0094")]
    others = [c for c in CONF.glob("*.yaml") if "stratum_allocation" in load_config(c) and load_config(c)["experiment_id"] != "blao_dev"]
    assert pf["fresh_pool_guard"]["pass"] and pf["fresh_pool_guard"]["n_prior_allocation_pools"] == 13030 * len(others)  # sees test (and later) pools
    assert any(t.startswith("blao_test.yaml") for t in pf["fresh_pool_guard"]["tables"])
    man = json.loads((DEV_RUN / "manifest.json").read_text(encoding="utf-8"))
    assert pf["pool"] == man["preflight"]["pool"]  # the dev pool is exactly the one that was run


def test_file_hashes_record_the_config_actually_run():
    assert "research/configs/blao_test.yaml" in D.file_hashes(CONF / "blao_test.yaml")
    assert "research/configs/blao_dev.yaml" in D.file_hashes()


# --- C-B analysis mode -----------------------------------------------------------------------------------------

def test_cb_decision_rule():
    assert S.cb_decision(0.012, (0.005, 0.02), 0.01) == "PASS"
    assert S.cb_decision(0.012, (0.005, 0.02), 0.06) == "INCONCLUSIVE"  # Holm p not < 0.05
    assert S.cb_decision(0.009, (0.004, 0.0099), 0.001) == "FALSIFIED"  # significant but 90% UB < 1 pp
    assert S.cb_decision(0.009, (0.004, 0.012), 0.001) == "INCONCLUSIVE"  # Delta < 1 pp, UB >= 1 pp
    assert S.cb_decision(0.010, (0.006, 0.014), 0.049) == "PASS"  # boundary: Delta = delta_B exactly


def _cb_manifest(**over):
    m = {"experiment_id": "blao_test", "config": {"split": "test", "master_seed": 20261012}, "config_hash": S.CB_CONFIG_HASH,
         "shards": {f"s{i}": "done" for i in range(1086)}, "preflight": {"verification_shards": [{"status": "PASS"}, {"status": "PASS"}]}}
    m.update(over)
    return m


def test_cb_mode_refuses_anything_but_the_frozen_complete_run():
    S.check_cb_run(_cb_manifest(), 1086)  # accepted
    dev_manifest = json.loads((DEV_RUN / "manifest.json").read_text(encoding="utf-8"))
    for bad, n in ((dev_manifest, 1086), (_cb_manifest(config_hash="0" * 16), 1086), (_cb_manifest(), 1085),
                   (_cb_manifest(shards={**{f"s{i}": "done" for i in range(1085)}, "x": "failed"}), 1086),
                   (_cb_manifest(preflight={"verification_shards": [{"status": "PASS"}]}), 1086),
                   (_cb_manifest(config={"split": "dev", "master_seed": 20261011}), 1086)):
        with pytest.raises(SystemExit, match="REFUSED"):
            S.check_cb_run(bad, n)


def _cb_frame(n_clusters=40, shards=4):
    """Synthetic C-B frame with colliding shard-local trial ids (D-040 identity)."""
    rows = []
    per = n_clusters // shards
    for w in ("4-4-4", "4-4-4-4"):
        for k in range(shards):
            for t in range(per * 3):
                c, rep = k * per + t // 3, t % 3
                key = {"widths": w, "shard_id": f"w{w}_c{k:04d}", "trial": t, "phase_id": f"test:S4_uniform:{c}", "replicate_id": rep,
                       "stratum": "S4_uniform"}
                for arm in ("F-ext", "BL3-ext", "F-bridge", "BL3-bridge"):
                    rows.append({**key, "row_type": "final", "arm": arm})
                for eps in ("0.9", "eps_safe"):
                    resc, harm = (c % 4 == 0), (c % 17 == 1)
                    rows.append({**key, "row_type": "trackB", "arm": "F-ext", "eps": eps, "rescue": resc, "harm": harm,
                                 "ext_exact": harm, "bl_exact": resc, "bl_subst_b0": resc, "ext_subst_b0": harm, "r_b0": 0.5})
    return pd.DataFrame(rows)


def test_cb_analysis_only_cb_family(monkeypatch):
    d = _cb_frame()
    monkeypatch.setattr(S, "CB_TRIALS", d[d.row_type == "trackB"].shape[0] // 2)
    r = S.analyse_cb(d)
    assert set(r) == {"label", "family", "delta_B", "decision_rule", "bootstrap", "test", "C-B", "descriptive_only", "trial_key_invariant"}
    assert "D3" not in r and "trackA" not in r
    assert [x["eps"] for x in r["C-B"]] == ["0.9", "eps_safe"]
    tb = S.trackb_table(d[d.row_type == "trackB"])  # identical locked estimator and Holm
    for a, b in zip(r["C-B"], tb):
        assert (a["delta_pts"], a["ci95_pts"], a["ci90_pts"], a["p_one_sided"], a["p_holm"]) == (b["delta_pts"], b["ci95_pts"], b["ci90_pts"], b["p_one_sided"], b["p_holm"])
        assert a["decision"] in {"PASS", "FALSIFIED", "INCONCLUSIVE"} and a["family"] == "C-B"
    rescues = d[(d.row_type == "trackB") & (d.eps == "0.9")].rescue.sum()
    assert r["C-B"][0]["rescue"] == rescues  # colliding local trial ids lose nothing


def test_cb_analysis_refuses_wrong_trial_count_or_duplicates(monkeypatch):
    d = _cb_frame()
    monkeypatch.setattr(S, "CB_TRIALS", 39090)
    with pytest.raises(SystemExit, match="REFUSED"):
        S.analyse_cb(d)
    monkeypatch.setattr(S, "CB_TRIALS", d[d.row_type == "trackB"].shape[0] // 2)
    dup = pd.concat([d, d[d.row_type == "trackB"].head(1)], ignore_index=True)
    with pytest.raises(SystemExit, match="REFUSED"):
        S.analyse_cb(dup)


def test_cli_requires_mode_and_never_overwrites(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["x", "--run", str(DEV_RUN), "--output", "never.json"])
    with pytest.raises(SystemExit):  # argparse: --mode is required (no silent fallback)
        S.main()
    monkeypatch.setattr(sys, "argv", ["x", "--mode", "dev", "--run", str(DEV_RUN), "--output", "blao_dev_summary_v2_D040.json"])
    with pytest.raises(SystemExit, match="REFUSED"):
        S.main()
    monkeypatch.setattr(sys, "argv", ["x", "--mode", "cb_confirmatory", "--run", str(DEV_RUN), "--output", "never_cb.json"])
    with pytest.raises(SystemExit, match="REFUSED"):  # the dev run is not the C-B run
        S.main()
    assert not (REPO_ROOT / "research" / "analysis" / "tables" / "never_cb.json").exists()
