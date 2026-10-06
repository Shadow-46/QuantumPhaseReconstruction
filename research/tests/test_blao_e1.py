"""Pre-launch audit of E1 (D-044). No E1-pool trajectory is computed: executed shards use the spent BLAO PILOT
phases (seed 20261010); the E1 pool (seed 20261013) is only generated as phase values and counted."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from research.analysis.scripts import summarize_blao_e1 as S
from research.analysis.scripts import summarize_blao_pilot as SP
from research.awqpe import run_adaptive_overlap as P6
from research.awqpe import run_blao_dev as D
from research.awqpe import run_blao_e1 as E
from research.awqpe import run_blao_pilot as BP
from research.awqpe.phases import make_phase_table
from research.awqpe.runner.core import REPO_ROOT, common_arguments, config_hash, load_config, resolve_config

CONF = REPO_ROOT / "research" / "configs"
CFG = load_config(CONF / "blao_e1.yaml")
CB = load_config(CONF / "blao_test.yaml")
PILOT = load_config(CONF / "blao_pilot.yaml")
DRY = {**CFG, "master_seed": PILOT["master_seed"], "experiment_id": "blao_e1_dryrun"}  # never the E1 pool
SHARED_KEYS = ["strata", "stratum_allocation", "partitions", "replicates", "phases_per_shard", "S0", "r", "A", "dS",
               "stream_multiplier", "continuation_cap_factor", "likelihood_refine", "verification", "base_commit", "split"]


def _pilot_spec(widths, k=2):
    t = make_phase_table(widths, 4, "dev", PILOT["master_seed"], strata=tuple(PILOT["strata"]))
    return {"shard_id": "dry", "widths": widths, "chunk_index": 0, "phases": t[["phase_id", "stratum", "phi"]].head(k).to_dict("records")}


@pytest.fixture(scope="module")
def specs():
    return D.shards(CFG)


@pytest.fixture(scope="module")
def dry12():
    return E.e1_shard(DRY, _pilot_spec([4, 4, 4], k=4))


# --- frozen configuration ---------------------------------------------------------------------------------------

def test_config_locks_and_hash(monkeypatch):
    assert (CFG["experiment_id"], CFG["split"], CFG["master_seed"]) == ("blao_e1", "test", 20261013)
    for k in SHARED_KEYS:
        assert CFG[k] == CB[k], k  # identical trajectory settings to C-B
    assert [v["label"] for v in CFG["variants"]] == ["ext_v1_eig_A2", "ext_v1_gated_A2"]
    pv = {v["label"]: v for v in PILOT["variants"]}
    for v in CFG["variants"]:
        assert v == pv[v["label"]], v["label"]  # the frozen P6/pilot variant definitions, unchanged
    assert CFG["e1"]["eps"] == ["0.9", "eps_safe"] and CFG["e1"]["delta_E"] == 0.01 == S.DELTA_E
    monkeypatch.setattr(sys, "argv", ["x", "--config", str(CONF / "blao_e1.yaml")])
    assert config_hash(resolve_config(common_arguments("", "blao_e1.yaml").parse_args())) == S.E1_CONFIG_HASH == "0ae998392538c646"


def test_pool_allocation_guard_and_verification_shards(specs):
    pf = D.preflight(CFG, specs)
    for w in ("4-4-4", "4-4-4-4"):
        p = pf["pool"][w]
        assert (p["clusters"], p["trials"], p["shards"], p["exact_numerator_ties"]) == (6515, 19545, 543, 0)
        assert p["by_stratum"] == CFG["stratum_allocation"]
    g = pf["fresh_pool_guard"]
    assert g["pass"] and g["n_prior_allocation_pools"] == 26060  # sees both the BLAO dev and C-B test pools
    assert {t.split(":")[0] for t in g["tables"]} >= {"blao_dev.yaml", "blao_test.yaml"}
    assert [(v["cell"], v["shard_id"]) for v in pf["verification_shards"]] == [(v["cell"], v["shard_id"]) for v in D.select_verification_shards(CFG, specs)]


def test_guard_rejects_reuse_of_cb_pool():
    reuse = {**CFG, "master_seed": CB["master_seed"]}  # would regenerate the C-B test pool
    g = D.fresh_pool_check(D.shards(reuse), reuse)
    assert not g["pass"] and g["min_distance"] == 0.0


# --- frozen-path identity ---------------------------------------------------------------------------------------

def test_full_verification_all_three_frozen_paths():
    for w, k in (([4, 4, 4], 2), ([4, 4, 4, 4], 1)):
        out = E.run_full_verification(DRY, _pilot_spec(w, k=k))
        assert out["status"] == "PASS" and set(out["result"]) == {"F-ext", "G-ext", "shots-only"}


@pytest.mark.parametrize("target", ["F", "B2"])
def test_full_verification_aborts_on_mismatch(monkeypatch, target):
    real = P6.run_arm

    def corrupted(ctx, segs, A, *a, **k):
        final, shots, u, n_ovl, acts = real(ctx, segs, A, *a, **k)
        if (target == "B2") == (k.get("arm") == "B2"):
            u = u.copy()
            u[0] += 1
        return final, shots, u, n_ovl, acts

    monkeypatch.setattr(E, "run_arm", corrupted)
    with pytest.raises(AssertionError):
        E.run_full_verification(DRY, _pilot_spec([4, 4, 4], k=1))


def test_main_aborts_before_pool_on_mismatch(monkeypatch, tmp_path):
    launched = []
    monkeypatch.setattr(E, "run_full_verification", lambda cfg, spec: (_ for _ in ()).throw(AssertionError("injected")))
    monkeypatch.setattr(E, "run_sharded", lambda *a, **k: launched.append(1))
    monkeypatch.setattr(sys, "argv", ["run_blao_e1", "--output", str(tmp_path)])
    with pytest.raises(SystemExit, match="ABORT"):
        E.main()
    assert not launched


def test_launch_verifies_both_cells_then_uses_4_workers(monkeypatch, tmp_path):
    verified, launched = [], []
    monkeypatch.setattr(E, "run_full_verification", lambda cfg, spec: verified.append(spec["shard_id"]) or {"status": "PASS"})
    monkeypatch.setattr(E, "run_sharded", lambda args, cfg, specs, fn, extra_manifest: launched.append((args.max_workers, fn, extra_manifest)))
    monkeypatch.setattr(sys, "argv", ["run_blao_e1", "--output", str(tmp_path)])
    E.main()
    assert verified == [v["shard_id"] for v in D.select_verification_shards(CFG, D.shards(CFG))]
    assert launched[0][0] == 4 and launched[0][1] is E.e1_shard
    assert "research/configs/blao_e1.yaml" in launched[0][2]["file_sha256_16"]


# --- shard semantics ----------------------------------------------------------------------------------------------

def test_crn_and_upper_bracket_matching(dry12):
    assert dry12.crn_ok.all() and set(dry12.eps) == {"0.9", "eps_safe"} and len(dry12) == 2 * 12
    v = dry12[dry12.match_valid_F]
    assert (v.u_shots_F >= v.u_F).all() and (v.k_F >= 0).all()
    vg = dry12[dry12.match_valid_G]
    assert (vg.u_shots_G >= vg.u_G).all()
    assert (dry12.groupby("trial").u_F.nunique() == 1).all()  # identical trajectory for both eps


def test_upper_bracket_is_first_path_point_at_or_above_target():
    U = np.array([[10, 10, 10], [14, 12, 11], [18, 15, 12]], float)
    lo, hi = P6.match_to_target(U, np.array([14.0, 13.0, 20.0]))
    assert list(hi) == [1, 2, -1]  # exact hit, first above, unreachable -> invalid (excluded and counted)


def test_replica_only_main_run_deterministic(monkeypatch):
    spec = _pilot_spec([4, 4, 4], k=2)
    a = E.e1_shard(DRY, spec)
    monkeypatch.setattr(E, "run_arm", lambda *x, **k: (_ for _ in ()).throw(RuntimeError("run_arm called in main run")))
    b = E.e1_shard(DRY, spec)
    pd.testing.assert_frame_equal(a, b)


def test_truth_never_enters_decisions(monkeypatch):
    """Replace the evaluation truth: every trajectory and match column must be unchanged (only exact labels may move)."""
    spec = _pilot_spec([4, 4, 4], k=2)
    a = E.e1_shard(DRY, spec)
    monkeypatch.setattr(E, "best_nbit_integer", lambda phis, n: (np.arange(len(phis)) * 37) % (1 << n))
    b = E.e1_shard(DRY, spec)
    traj = ["u_F", "u_shots_F", "k_F", "match_valid_F", "n_overlap_F", "shots_total_F", "u_G", "u_shots_G", "k_G", "match_valid_G", "n_overlap_G", "path_len"]
    pd.testing.assert_frame_equal(a[traj], b[traj])


def test_dry_run_cli_launches_nothing():
    root = REPO_ROOT / "research" / "results" / "blao_e1"
    before = sorted(p.name for p in root.iterdir()) if root.exists() else []
    out = subprocess.run([str(REPO_ROOT / ".venv-awqpe" / "Scripts" / "python.exe"), "-m", "research.awqpe.run_blao_e1", "--dry-run"],
                         cwd=REPO_ROOT, capture_output=True, text=True)
    assert out.returncode == 0 and "DRY RUN" in out.stdout
    assert (sorted(p.name for p in root.iterdir()) if root.exists() else []) == before


# --- analysis -----------------------------------------------------------------------------------------------------

def test_signflip_count_matches_frozen_draws():
    rng = np.random.default_rng(3)
    cm = pd.DataFrame({"widths": np.repeat(["4-4-4", "4-4-4-4"], 50), "D": rng.normal(0.02, 0.3, 100)})
    b = S.signflip_count(cm, "D")
    assert b / S.N_PERM == SP.signflip_one_sided(cm, "D")


def test_e1_decision_rule():
    assert S.e1_decision(0.05, (0.03, 0.07), 0.001) == "PASS"
    assert S.e1_decision(0.010, (0.006, 0.014), 0.049) == "PASS"  # boundary Delta = delta_E
    assert S.e1_decision(0.012, (0.0, 0.03), 0.2) == "INCONCLUSIVE"
    assert S.e1_decision(0.008, (0.004, 0.012), 0.001) == "INCONCLUSIVE"  # significant but below the threshold, UB >= 1 pp
    assert S.e1_decision(0.006, (0.003, 0.009), 0.001) == "FAIL"  # 90% UB < 1 pp
    assert S.e1_decision(-0.01, (-0.03, 0.02), 0.9) == "FAIL"  # Delta <= 0


def _frame(n_clusters=30, shards=3, bl_better=True):
    rows = []
    per = n_clusters // shards
    for w in ("4-4-4", "4-4-4-4"):
        for k in range(shards):
            for t in range(per * 3):
                c, rep = k * per + t // 3, t % 3
                for eps in ("0.9", "eps_safe"):
                    bl = c % 3 != 0
                    sh = (c % 5 == 0) if bl_better else bl
                    rows.append({"row_type": "e1", "widths": w, "shard_id": f"w{w}_c{k:04d}", "trial": t, "phase_id": f"test:S4_uniform:{c}",
                                 "replicate_id": rep, "stratum": "S4_uniform", "eps": eps, "crn_ok": True,
                                 "match_valid_F": not (c == 1 and rep == 0), "match_valid_G": True, "bl_exact_F": bl, "shots_exact_F": sh,
                                 "ext_exact_F": sh, "gext_exact_G": sh, "shots_exact_G": sh, "d2_exact_F": bl, "d2_shots_exact_F": sh,
                                 "d2_exact_G": sh, "d2_shots_exact_G": sh, "u_F": 10.0, "u_shots_F": 11.0, "u_G": 10.0, "u_shots_G": 12.0})
    return pd.DataFrame(rows)


def test_analysis_primary_holm_pvalue_and_exclusions(monkeypatch):
    d = _frame()
    monkeypatch.setattr(S, "E1_TRIALS", len(d[d.eps == "0.9"]))
    r = S.analyse_e1(d)
    assert [x["eps"] for x in r["E1"]] == ["0.9", "eps_safe"]
    for x in r["E1"]:
        assert x["p_one_sided"] == (x["signflip_b"] + 1) / (S.N_PERM + 1) > 0  # never 0
        assert x["overall_descriptive"]["invalid_F"] == 2  # one invalid trial per cell, excluded and counted
        assert x["decision"] == "PASS" and x["delta_E_pts"] > 1
    assert r["E1"][0]["p_holm"] == min(1.0, 2 * min(x["p_one_sided"] for x in r["E1"]))
    d0 = _frame(bl_better=False)
    r0 = S.analyse_e1(d0)
    assert all(x["delta_E_pts"] == 0 and x["decision"] == "FAIL" for x in r0["E1"])


def test_analysis_refuses_bad_input(monkeypatch):
    d = _frame()
    monkeypatch.setattr(S, "E1_TRIALS", len(d[d.eps == "0.9"]))
    with pytest.raises(SystemExit, match="REFUSED"):
        S.analyse_e1(pd.concat([d, d.head(1)], ignore_index=True))
    with pytest.raises(SystemExit, match="REFUSED"):
        S.analyse_e1(d.assign(crn_ok=False))
    cb = json.loads((REPO_ROOT / "research" / "results" / "blao_test" / "20261005T172441Z" / "manifest.json").read_text(encoding="utf-8"))
    with pytest.raises(SystemExit, match="REFUSED"):
        S.check_e1_run(cb, 1086)  # the C-B run is not the E1 run


# --- frozen code ------------------------------------------------------------------------------------------------

def test_frozen_code_unchanged():
    frozen = ["research/awqpe/run_adaptive_overlap.py", "research/awqpe/run_adaptive_shots.py", "research/awqpe/decode",
              "research/awqpe/allocation", "research/awqpe/sim", "research/awqpe/phases.py", "research/awqpe/runner"]
    assert subprocess.run(["git", "diff", "--quiet", "3372b19", "--", *frozen], cwd=REPO_ROOT).returncode == 0
    assert subprocess.run(["git", "diff", "--quiet", "7ab902c", "--", "research/awqpe/run_blao_pilot.py",
                           "research/analysis/scripts/summarize_blao_pilot.py"], cwd=REPO_ROOT).returncode == 0
    assert subprocess.run(["git", "diff", "--quiet", "9cfbe50", "--", "research/awqpe/run_blao_dev.py",
                           "research/analysis/scripts/summarize_blao_dev.py", "research/configs/blao_test.yaml"], cwd=REPO_ROOT).returncode == 0
    assert E.baseline_path is P6.baseline_path and E.match_to_target is P6.match_to_target and E.blao_arm is BP.blao_arm
