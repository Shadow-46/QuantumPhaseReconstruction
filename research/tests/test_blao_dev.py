"""Dry-run audit of the BLAO dev runner and analysis (docs/BLAO_DESIGN.md §10; D-037, D-038).

No dev trajectory is computed here: every executed shard uses phases from the already-spent BLAO PILOT pool
(master seed 20261010); the dev pool (20261011) is only generated as phase values and counted.
"""

import subprocess

import numpy as np
import pandas as pd
import pytest

from research.analysis.scripts import summarize_blao_dev as S
from research.awqpe import run_adaptive_overlap as P6
from research.awqpe import run_blao_dev as D
from research.awqpe import run_blao_pilot as BP
from research.awqpe.phases import make_phase_table
from research.awqpe.runner.core import REPO_ROOT, load_config

CFG = load_config(REPO_ROOT / "research" / "configs" / "blao_dev.yaml")
PILOT = load_config(REPO_ROOT / "research" / "configs" / "blao_pilot.yaml")
DRY_CFG = {**CFG, "master_seed": PILOT["master_seed"], "experiment_id": "blao_dev_dryrun"}  # never the dev pool


def _pilot_spec(widths, k=2, chunk_index=0, sid="dry"):
    t = make_phase_table(widths, 4, "dev", PILOT["master_seed"], strata=tuple(PILOT["strata"]))
    return {"shard_id": sid, "widths": widths, "chunk_index": chunk_index, "phases": t[["phase_id", "stratum", "phi"]].head(k).to_dict("records")}


@pytest.fixture(scope="module")
def specs():
    return D.shards(CFG)


@pytest.fixture(scope="module")
def dry12():
    return D.blao_dev_shard(DRY_CFG, _pilot_spec([4, 4, 4], k=4))


@pytest.fixture(scope="module")
def dry16():
    return D.blao_dev_shard(DRY_CFG, _pilot_spec([4, 4, 4, 4], k=2))


# --- configuration and pool -------------------------------------------------------------------------------------

def test_config_locks():
    assert CFG["master_seed"] == 20261011 and CFG["split"] == "dev" and CFG["replicates"] == 3
    assert CFG["partitions"] == [[4, 4, 4], [4, 4, 4, 4]]
    assert CFG["stratum_allocation"] == {"S1_final_half": 2172, "S2_boundary": 2172, "S4_uniform": 2171}
    assert (CFG["S0"], CFG["r"], CFG["A"]) == (PILOT["S0"], PILOT["r"], PILOT["A"])
    assert CFG["d3"]["a1_min"] == 0.95 and CFG["d3"]["lower_ci_min"] == 0.90 and CFG["trackB"]["delta_B"] == 0.01
    assert (S.D3_A1_MIN, S.D3_LOWER_MIN, S.D3_B, S.DELTA_B) == (0.95, 0.90, 5000, 0.01)


def test_pool_counts_and_allocation(specs):
    pf = D.preflight(CFG, specs)
    for w in ("4-4-4", "4-4-4-4"):
        p = pf["pool"][w]
        assert p["clusters"] == 6515 and p["unique_phase_ids"] == 6515 and p["trials"] == 19545 and p["exact_numerator_ties"] == 0
        assert p["by_stratum"] == {"S1_final_half": 2172, "S2_boundary": 2172, "S4_uniform": 2171}
    assert pf["fresh_pool_guard"]["pass"] and pf["fresh_pool_guard"]["n_new_unique"] == 13030
    assert len(specs) == 1086 and len({s["shard_id"] for s in specs}) == 1086


def test_allocation_is_deterministic_per_stratum():
    w = [4, 4, 4]
    t = D.phase_pool(CFG, w)
    full = make_phase_table(w, 2172, "dev", CFG["master_seed"], strata=("S1_final_half", "S2_boundary"))
    assert np.array_equal(t[t.stratum != "S4_uniform"].phi.to_numpy(), full.phi.to_numpy())  # own seed domain per stratum
    assert t.equals(D.phase_pool(CFG, w))


def test_shards_keep_clusters_whole_and_seeds_distinct(specs):
    for w in ([4, 4, 4], [4, 4, 4, 4]):
        cell = [s for s in specs if s["widths"] == w]
        assert [s["chunk_index"] for s in cell] == list(range(543))
        assert sum(len(s["phases"]) for s in cell) == 6515 and max(len(s["phases"]) for s in cell) == 12
        ids = [p["phase_id"] for s in cell for p in s["phases"]]
        assert len(ids) == len(set(ids))
    seeds = {D.build_contexts(CFG, s["widths"], np.array([0.1]), s["chunk_index"])[1] for s in specs[:5] + specs[543:548]}
    assert len(seeds) == 10


def test_three_replicates_and_cluster_pairing(dry12):
    f = dry12[dry12.row_type == "final"]
    per = f.groupby(["arm", "phase_id"]).replicate_id.apply(lambda s: tuple(sorted(s)))
    assert (per == (0, 1, 2)).all()
    key = dry12.dropna(subset=["phase_id"]).groupby("trial")[["phase_id", "replicate_id", "phi"]].nunique()
    assert (key == 1).all().all()
    assert set(f.arm) == {"F-ext", "F-bridge", "BL3-ext", "BL3-bridge"}


# --- verification ------------------------------------------------------------------------------------------------

def test_verification_shards_preselected_one_per_cell(specs):
    a, b = D.select_verification_shards(CFG, specs), D.select_verification_shards(CFG, specs)
    assert a == b and [v["cell"] for v in a] == ["4-4-4", "4-4-4-4"]
    for v in a:
        cell = [s for s in specs if "-".join(map(str, s["widths"])) == v["cell"]]
        assert cell[v["index_in_cell"]]["shard_id"] == v["shard_id"] and v["shard_id"].startswith(f"w{v['cell']}_c")


def test_launch_verifies_both_cells_then_uses_4_workers(monkeypatch, tmp_path):
    verified, launched = [], []
    monkeypatch.setattr(D, "run_full_verification", lambda cfg, spec: verified.append(spec["shard_id"]) or {"status": "PASS"})
    monkeypatch.setattr(D, "run_sharded", lambda args, cfg, specs, fn, extra_manifest: launched.append((args.max_workers, extra_manifest)))
    monkeypatch.setattr("sys.argv", ["run_blao_dev", "--output", str(tmp_path)])
    D.main()
    want = [v["shard_id"] for v in D.select_verification_shards(CFG, D.shards(CFG))]
    assert verified == want and len(launched) == 1 and launched[0][0] == 4
    assert [v["status"] for v in launched[0][1]["preflight"]["verification_shards"]] == ["PASS", "PASS"]


def test_full_verification_runs_actual_frozen_path():
    for w in ([4, 4, 4], [4, 4, 4, 4]):
        out = D.run_full_verification(DRY_CFG, _pilot_spec(w, k=2))
        assert out["status"] == "PASS" and out["result"] == {"F-ext": "bit-identical", "F-bridge": "bit-identical"}


def test_full_verification_aborts_on_mismatch(monkeypatch):
    real = P6.run_arm

    def corrupted(*a, **k):
        final, shots, u, n_ovl, acts = real(*a, **k)
        shots = shots.copy()
        shots[0, 0] += 1
        return final, shots, u, n_ovl, acts

    monkeypatch.setattr(D, "run_arm", corrupted)
    with pytest.raises(AssertionError):
        D.run_full_verification(DRY_CFG, _pilot_spec([4, 4, 4], k=1))


def test_main_aborts_before_pool_on_mismatch(monkeypatch, tmp_path):
    def fail(cfg, spec):
        raise AssertionError("injected mismatch")

    launched = []
    monkeypatch.setattr(D, "run_full_verification", fail)
    monkeypatch.setattr(D, "run_sharded", lambda *a, **k: launched.append(1))
    monkeypatch.setattr("sys.argv", ["run_blao_dev", "--output", str(tmp_path)])
    with pytest.raises(SystemExit, match="ABORT"):
        D.main()
    assert not launched


def test_main_run_is_replica_only_and_verification_cannot_alter_outcomes(monkeypatch):
    spec = _pilot_spec([4, 4, 4], k=2)
    a = D.blao_dev_shard(DRY_CFG, spec)
    D.run_full_verification(DRY_CFG, spec)  # a verification in between must not change anything
    monkeypatch.setattr(D, "run_arm", lambda *x, **k: (_ for _ in ()).throw(RuntimeError("run_arm called in main run")))
    b = D.blao_dev_shard(DRY_CFG, spec)
    pd.testing.assert_frame_equal(a, b)


def test_dry_run_cli_launches_nothing():
    never = REPO_ROOT / "research" / "results" / "_never"
    dev = REPO_ROOT / "research" / "results" / "blao_dev"
    before = sorted(p.name for p in dev.iterdir()) if dev.exists() else []
    out = subprocess.run([str(REPO_ROOT / ".venv-awqpe" / "Scripts" / "python.exe"), "-m", "research.awqpe.run_blao_dev", "--dry-run",
                          "--output", str(never)], cwd=REPO_ROOT, capture_output=True, text=True)
    assert out.returncode == 0 and "DRY RUN" in out.stdout
    assert not never.exists()
    assert (sorted(p.name for p in dev.iterdir()) if dev.exists() else []) == before  # a dry run adds no run directory


# --- outcome definitions ----------------------------------------------------------------------------------------

def test_trackB_B1_definitions(dry12, dry16):
    for d in (dry12, dry16):
        tb = d[d.row_type == "trackB"]
        assert set(tb.arm) == {"F-ext"} and set(tb.eps) == {"0.9", "eps_safe"}
        e, b = tb.ext_exact.astype(bool), tb.bl_exact.astype(bool)
        assert (tb.rescue.astype(bool) == (~e & b)).all() and (tb.harm.astype(bool) == (e & ~b)).all()
        f = d[(d.row_type == "final") & (d.arm == "F-ext")].set_index("trial").u_queries
        assert (tb.u_queries.to_numpy() == f.reindex(tb.trial).to_numpy()).all()  # the identical F-ext trajectory


def test_d3_instrumentation_first_decision(dry12, dry16):
    seen = 0
    for d in (dry12, dry16):
        d3 = d[d.row_type == "d3"]
        assert set(d3.arm) <= {"BL3-ext", "BL3-bridge"}
        first = S.d3_first_decisions(d3)
        assert not first.duplicated(["widths", "arm", "trial"]).any()
        assert (first.frozen_boundary >= 0).all()  # the first BL-3 overlap step is a frozen overlap step (timing = frozen rule)
        acts = d[d.row_type == "action"]
        for _, r in first.iterrows():  # clean comparison: F's first overlap action is at the same step, frozen boundary
            fa = acts[(acts.arm == r.arm.replace("BL3", "F")) & (acts.trial == r.trial)].sort_values("step")
            assert len(fa) and int(fa.step.iloc[0]) == int(r.step) and int(fa.boundary.iloc[0]) == int(r.frozen_boundary)
            seen += 1
    assert seen > 0


def test_equal_u_primary_bracket(dry12, dry16):
    for d in (dry12, dry16):
        m = d[(d.row_type == "match") & (d.bracket == "primary_conservative")]
        v = m[m.match_valid.astype(bool)]
        fc = v.f_cheaper.astype(bool)
        assert (v[fc].u_ref >= v[fc].u_arm_own).all() and (v[fc].u_arm == v[fc].u_arm_own).all()
        assert (v[~fc].u_arm <= v[~fc].u_ref_own).all() and (v[~fc].u_ref == v[~fc].u_ref_own).all()
        assert (v.u_arm <= v.u_ref).all()


def test_sensitivity_bracket(dry12, dry16):
    cols = ["u_arm", "u_ref", "s_arm", "s_ref", "match_valid"]
    for d in (dry12, dry16):
        m = d[d.row_type == "match"]
        p = m[m.bracket == "primary_conservative"].set_index(["mechanism", "trial"]).sort_index()
        s = m[m.bracket == "sensitivity_cheaper_upper"].set_index(["mechanism", "trial"]).sort_index()
        fc = s.f_cheaper.astype(bool)
        assert (s[fc][cols] == p[fc][cols]).all().all()  # F cheaper: identical to the primary
        v = s[~fc & s.match_valid.astype(bool)]
        assert (v.u_arm >= v.u_ref_own).all() and (v.u_ref == v.u_ref_own).all()


def test_bracket_functions_synthetic():
    # trial 0: F cheaper (U_F 10 < U_L 15); trial 1: L cheaper (U_L 10 < U_F 15)
    U_L = np.array([[15, 10], [20, 14], [25, 18]], float)
    U_F = np.array([[10, 15], [16, 20], [30, 25]], float)
    N = np.zeros((3, 2), dtype=np.int64)
    best = np.zeros(2, dtype=np.int64)
    p = BP.equal_u_match(U_L, N, U_F, N, best)
    s = D.equal_u_match_sensitivity(U_L, N, U_F, N, best)
    assert (p["kF"][0], p["kL"][0]) == (1, 0) and (s["kF"][0], s["kL"][0]) == (1, 0)  # F to first U >= 15
    assert (p["kF"][1], p["kL"][1]) == (0, 1)  # primary: L to the last U <= 15 (14)
    assert (s["kF"][1], s["kL"][1]) == (0, 2)  # sensitivity: L to the first U >= 15 (18)
    U_L2 = np.array([[15, 10], [20, 12], [25, 13]], float)  # L never reaches U_F within the cap
    assert not D.equal_u_match_sensitivity(U_L2, N, U_F, N, best)["valid"][1]


# --- analysis: bootstrap, per-cell D3, fallback gating ----------------------------------------------------------

def test_percentile_cluster_bootstrap():
    A1, lo, hi, nan = S.cluster_ratio_bootstrap(np.full(50, 3), np.full(50, 3))
    assert (A1, lo, hi, nan) == (1.0, 1.0, 1.0, 0)
    rng = np.random.default_rng(5)
    m = rng.integers(1, 4, 200)
    a = rng.binomial(m, 0.9)
    A1, lo, hi, _ = S.cluster_ratio_bootstrap(a, m, B=400, seed=7, chunk=64)
    r = np.random.default_rng(7)
    ref = []
    for s in range(0, 400, 64):  # brute force with the same draws: explicit cluster resampling, all trials kept
        idx = r.integers(0, 200, (min(64, 400 - s), 200))
        ref += [a[i].sum() / m[i].sum() for i in idx]
    assert A1 == a.sum() / m.sum()
    assert np.isclose(lo, np.quantile(ref, 0.025)) and np.isclose(hi, np.quantile(ref, 0.975))


def test_a1_is_pooled_ratio_not_mean_of_cluster_a1():
    a, m = np.array([0, 3, 3, 3]), np.array([1, 3, 3, 3])  # cluster A1s 0,1,1,1: equal-weight mean 0.75; per-decision 0.9
    A1, lo, hi, _ = S.cluster_ratio_bootstrap(a, m, B=2000, seed=3)
    assert A1 == 0.9
    r = np.random.default_rng(3)
    ref = np.concatenate([[a[i].sum() / m[i].sum() for i in r.integers(0, 4, (min(250, 2000 - s), 4))] for s in range(0, 2000, 250)])
    assert np.isclose(lo, np.quantile(ref, 0.025)) and np.isclose(hi, np.quantile(ref, 0.975))
    assert not np.isclose(A1, np.mean(a / m))


def _fake(cells_pass):
    """Synthetic frame: D3 agreement controlled per (mechanism, cell); failing cells have A1 = 0.8."""
    rows = []
    for w in ("4-4-4", "4-4-4-4"):
        for c in range(300):
            for rep in range(3):
                t = c * 3 + rep
                for mech in ("ext", "bridge"):
                    agree = cells_pass[(mech, w)] or (c % 5 != 0)
                    base = {"widths": w, "trial": t, "phase_id": f"p{c}", "shard_id": f"w{w}_c0000", "replicate_id": rep}
                    rows.append({**base, "row_type": "d3", "arm": f"BL3-{mech}", "step": 2, "frozen_boundary": 1, "bl3_boundary": 1 if agree else 0})
                    rows.append({**base, "row_type": "d3", "arm": f"BL3-{mech}", "step": 5, "frozen_boundary": 1, "bl3_boundary": 0})  # later: not A1
                    rows.append({**base, "row_type": "final", "arm": f"F-{mech}"})
                    for br in ("primary_conservative", "sensitivity_cheaper_upper"):
                        rows.append({**base, "row_type": "match", "mechanism": mech, "bracket": br, "match_valid": True, "d": 0})
                for eps in ("0.9", "eps_safe"):
                    resc = rep == 0 and c % 10 == 0
                    rows.append({"widths": w, "trial": t, "phase_id": f"p{c}", "shard_id": f"w{w}_c0000", "replicate_id": rep, "row_type": "trackB",
                                 "arm": "F-ext", "eps": eps, "rescue": resc, "harm": False, "ext_exact": not resc, "bl_exact": True,
                                 "bl_subst_b0": resc, "ext_subst_b0": False, "r_b0": 0.5})
    return pd.DataFrame(rows)


def test_d3_per_cell_aggregation_and_fallback_gating():
    allpass = {(m, w): True for m in ("ext", "bridge") for w in ("4-4-4", "4-4-4-4")}
    r = S.analyse(_fake(allpass))
    assert len(r["D3"]["rows"]) == 4 and all(x["A1"] == 1.0 for x in r["D3"]["rows"])  # later decisions excluded
    assert r["D3"]["decisions"]["ext"]["null_satisfied"] and r["D3"]["decisions"]["bridge"]["null_satisfied"]
    assert r["trackA"]["bridge"].startswith("not evaluated") and r["trackA"]["ext"].startswith("not evaluated")
    r = S.analyse(_fake({**allpass, ("bridge", "4-4-4-4"): False}))
    rows = {(x["mechanism"], x["cell"]): x for x in r["D3"]["rows"]}
    assert rows[("bridge", "4-4-4")]["cell_passes_null"] and not rows[("bridge", "4-4-4-4")]["cell_passes_null"]
    assert abs(rows[("bridge", "4-4-4-4")]["A1"] - 0.8) < 1e-12
    assert not r["D3"]["decisions"]["bridge"]["null_satisfied"]  # no pooling: one failing cell fails the mechanism
    assert {x["bracket"] for x in r["trackA"]["bridge"]} == {"primary_conservative", "sensitivity_cheaper_upper"}
    assert r["trackA"]["ext"].startswith("not evaluated")
    r = S.analyse(_fake({**allpass, ("ext", "4-4-4"): False}))  # symmetric fallback (D-039)
    assert not r["D3"]["decisions"]["ext"]["null_satisfied"]
    assert {x["bracket"] for x in r["trackA"]["ext"]} == {"primary_conservative", "sensitivity_cheaper_upper"}
    assert r["trackA"]["bridge"].startswith("not evaluated")
    tb = {x["eps"]: x for x in r["trackB"]}
    assert set(tb) == {"0.9", "eps_safe"} and tb["0.9"]["rescue"] == 60 and tb["0.9"]["harm"] == 0


def _colliding_d3(n_shards=4, per_shard=6):
    """D-040 regression data: every shard reuses local trial ids 0..per_shard-1 (as the runner writes them).
    Shards with even index agree on every first decision, odd shards disagree; later decisions always disagree."""
    rows, final = [], []
    for w in ("4-4-4", "4-4-4-4"):
        for k in range(n_shards):
            sid = f"w{w}_c{k:04d}"
            for t in range(per_shard):
                c, rep = k * (per_shard // 3) + t // 3, t % 3
                key = {"widths": w, "shard_id": sid, "trial": t, "phase_id": f"dev:S4_uniform:{c}", "replicate_id": rep}
                for mech in ("ext", "bridge"):
                    first_step = 3 - (k % 2)  # odd shards have an EARLIER first step: the old key picks them first
                    rows.append({**key, "row_type": "d3", "arm": f"BL3-{mech}", "step": first_step, "frozen_boundary": 1,
                                 "bl3_boundary": 1 if k % 2 == 0 else 0})
                    rows.append({**key, "row_type": "d3", "arm": f"BL3-{mech}", "step": 9, "frozen_boundary": 1, "bl3_boundary": 0})
                    final.append({**key, "row_type": "final", "arm": f"F-{mech}"})
    return pd.DataFrame(rows), pd.DataFrame(rows + final)


def test_d040_colliding_local_trial_ids_keep_every_first_decision():
    d3, full = _colliding_d3()
    first = S.d3_first_decisions(d3)
    assert len(first) == 2 * 2 * 4 * 6  # cells x BL-3 arms x shards x trials: nothing dropped by the collision
    assert (first.step < 9).all()  # only first decisions, never a later one
    clusters = full[full.row_type == "final"][["widths", "phase_id"]].drop_duplicates()
    rows = S.d3_table(d3, clusters)
    assert {(r["cell"], r["mechanism"]) for r in rows} == {(w, m) for w in ("4-4-4", "4-4-4-4") for m in ("ext", "bridge")}
    for r in rows:
        assert r["first_decisions"] == 24 and r["agreements"] == 12 and r["A1"] == 0.5 and r["clusters"] == 8


def test_d040_trial_key_invariant():
    _, full = _colliding_d3()
    inv = S.check_trial_key_invariant(full)
    assert inv["unique_trials"] == 48 and inv["trial_key"] == ["widths", "shard_id", "trial", "phase_id", "replicate_id"]
    bad = full.copy()
    bad.loc[(bad.row_type == "final") & (bad.shard_id == "w4-4-4_c0001"), "phase_id"] = "dev:S4_uniform:0"  # two keys -> one cluster/rep
    with pytest.raises(AssertionError):
        S.check_trial_key_invariant(bad)


def test_analysis_runs_on_dry_shards(dry12, dry16):
    r = S.analyse(pd.concat([dry12, dry16], ignore_index=True))
    assert {x["cell"] for x in r["D3"]["rows"]} <= {"4-4-4", "4-4-4-4"}
    assert len(r["trackB"]) == 2


# --- frozen code ------------------------------------------------------------------------------------------------

def test_no_p6_to_p10_or_pilot_changes():
    frozen = ["research/awqpe/run_adaptive_overlap.py", "research/awqpe/run_adaptive_shots.py", "research/awqpe/decode",
              "research/awqpe/overlap", "research/awqpe/allocation", "research/awqpe/run_unified.py", "research/awqpe/run_tolerance.py",
              "research/awqpe/run_noise.py", "research/awqpe/run_qiskit_validation.py", "research/awqpe/stopping", "research/awqpe/model",
              "research/awqpe/sim", "research/awqpe/phases.py", "research/awqpe/runner", "research/configs/p6_adaptive_overlap.yaml"]
    frozen = [f for f in frozen if (REPO_ROOT / f).exists()]
    excl = ":(exclude)research/awqpe/overlap/blao_signals.py"  # added by the pilot commit; checked against 7ab902c below
    assert subprocess.run(["git", "diff", "--quiet", "3372b19", "--", *frozen, excl], cwd=REPO_ROOT).returncode == 0
    pilot = ["research/awqpe/run_blao_pilot.py", "research/awqpe/overlap/blao_signals.py", "research/configs/blao_pilot.yaml", "research/analysis/scripts/summarize_blao_pilot.py"]
    assert subprocess.run(["git", "diff", "--quiet", "7ab902c", "--", *pilot], cwd=REPO_ROOT).returncode == 0
    assert D.run_arm is P6.run_arm and D.Ctx is P6.Ctx and D.blao_arm is BP.blao_arm
