"""D-063 harness, runner and analysis (written before any D-063 data): the test-split guard, tiny shards of every
family (columns, cost ordering of the matched arms, determinism), the analysis families on synthetic data, the frozen
config hash and the single-look refusal."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from research.analysis.scripts import summarize_d063 as SUM
from research.awqpe.phases import make_phase_table
from research.overlap import d063, run_d063

STRATA = ("S1_final_half", "S2_boundary", "S4_uniform")
CFG = {"master_seed": 999001, "D_decode": 10, "chunk_shots": 8, "batch": 4, "sv_shared_bits": 2, "sv_candidates": 8,
       "sv_cap": 64}


def _phases(widths, per=3, seed=999001):
    return make_phase_table(list(widths), per, "dev", seed, strata=STRATA)


# ---------------------------------------------------------------------- guard and noise
def test_test_split_guard(monkeypatch):
    monkeypatch.setattr(d063, "prior_master_seeds", lambda exclude=None: {123})
    with pytest.raises(ValueError):
        d063.d063_phase_pool([4, 4], 2, 777, STRATA, split="test", own_config="d063_test.yaml", authorisation=None)
    with pytest.raises(ValueError):
        d063.d063_phase_pool([4, 4], 2, 777, STRATA, split="test", own_config="stage3_test.yaml", authorisation="D-063")
    with pytest.raises(ValueError):
        d063.d063_phase_pool([4, 4], 2, 123, STRATA, split="dev", own_config="d063_test.yaml")
    with pytest.raises(ValueError):
        d063.d063_phase_pool([4, 4], 2, 777, STRATA, split="other")
    tab = d063.d063_phase_pool([4, 4], 2, 777, STRATA, split="dev")
    assert len(tab) == 6


def test_noise_of():
    assert d063.noise_of(None) is None
    nz = d063.noise_of({"readout": 0.02, "jitter": 0.02})
    assert nz.readout_p01 == nz.readout_p10 == 0.02 and nz.jitter_sigma == 0.02 and nz.jitter_mode == "fixed"
    with pytest.raises(ValueError):
        d063.noise_of({"depol": 0.1})


# ---------------------------------------------------------------------- shards
NCELL = {"family": "N", "m": 4, "n": 8, "noise": "combined", "setting": {"readout": 0.02, "jitter": 0.02}}


@pytest.fixture(scope="module")
def n_shard():
    return d063.run_shard(CFG, NCELL, _phases([4, 4]), "N_test_c000")


def test_noise_shard_columns_and_costs(n_shard):
    df = n_shard
    for c in ("ok_EXT_trellis", "ok_EXT_trellis_ideal", "ok_RR_trellis", "ok_RR_trellis_ideal", "ok_lo_RR_trellis",
              "ok_EXT_stitch", "ok_EXT_bl_0.9", "ok_EXT_bl_eps_safe", "ok_RR_faith_0.9", "ok_RR_faith_eps_safe"):
        assert c in df and df[c].dtype == bool, c
    v = df.valid_RR.to_numpy()
    assert v.all() and (df.U_RR[v] >= df.U_EXT[v]).all()
    lv = df.valid_lo_RR.to_numpy()
    assert (df.U_lo_RR[lv] <= df.U_EXT[lv]).all()


def test_shards_are_deterministic(n_shard):
    again = d063.run_shard(CFG, NCELL, _phases([4, 4]), "N_test_c000")
    cols = [c for c in n_shard.columns if c != "sec_total"]
    pd.testing.assert_frame_equal(n_shard[cols], again[cols])


def test_width_shard_runs():
    cell = {"family": "W", "m": 2, "n": 8, "noise": None, "setting": None}
    df = d063.run_shard(CFG, cell, _phases([2, 2, 2, 2]), "W_test_c000")
    assert "ok_EXT_trellis_ideal" not in df and {"ok_RR_faith_0.9", "ok_EXT_stitch"} <= set(df.columns)
    assert df.ok_EXT_trellis.mean() > 0


def test_head_to_head_shard_costs_and_columns():
    cell = {"family": "H", "m": 4, "n": 8, "noise": None, "setting": None}
    df = d063.run_shard(CFG, cell, _phases([4, 4]), "H_test_c000")
    for c in ("ok_SV_sv", "ok_SV_svlist", "ok_SV_svlit", "ok_SV_svlitlist", "fail_SV_sv", "ok_SV_trellis",
              "ok_EXT_trellis", "ok_RRsv_faith_0.9", "ok_RRsv_faith_eps_safe", "ok_EXTx_trellis"):
        assert c in df, c
    assert (df.U_EXT < df.U_SV).all()
    v = df.valid_RRsv.to_numpy()
    assert v.all() and (df.U_RRsv >= df.U_SV).all()
    lv = df.valid_lo_EXTx.to_numpy()
    assert lv.all() and (df.U_EXTx <= df.U_SV).all() and (df.U_EXTx >= df.U_EXT).all()
    assert (df.ok_SV_svlist >= df.ok_SV_sv).all()


def test_head_to_head_refuses_noise_or_other_widths():
    with pytest.raises(ValueError):
        d063.run_shard(CFG, {"family": "H", "m": 2, "n": 8, "noise": None, "setting": None}, _phases([2, 2, 2, 2]), "x")


# ---------------------------------------------------------------------- analysis on synthetic data
def _synthetic(family, cells, gain=0.3, T=90, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for cell in cells:
        st = np.repeat(STRATA, T // 3)
        base = rng.random(T) < 0.5
        good = base | (rng.random(T) < gain)
        d = {"family": family, "stratum": st, "shard_id": "s", "sec_total": 1.0, **cell}
        for c in ("ok_EXT_trellis", "ok_RR_trellis", "ok_SV_trellis", "ok_EXTx_trellis"):
            d[c] = good
        for c in ("ok_EXT_bl_0.9", "ok_RR_faith_0.9", "ok_RR_faith_eps_safe", "ok_EXT_stitch", "ok_SV_sv",
                  "ok_RRsv_faith_0.9", "ok_RRsv_faith_eps_safe"):
            d[c] = base
        for c in ("valid_RR", "valid_RRsv", "valid_lo_EXTx"):
            d[c] = np.ones(T, bool)
        rows.append(pd.DataFrame(d))
    return pd.concat(rows, ignore_index=True)


def test_family_sizes_and_decisions():
    N = _synthetic("N", [{"m": 4, "n": n, "noise": z} for z in ("readout_3", "jitter_02", "combined") for n in (12, 24)])
    W = _synthetic("W", [{"m": 2, "n": 40, "noise": "ideal"}, {"m": 6, "n": 36, "noise": "ideal"}])
    H = _synthetic("H", [{"m": 4, "n": 12, "noise": "ideal"}, {"m": 4, "n": 24, "noise": "ideal"}])
    fN, fW, fH = SUM.finalise(SUM.family_N(N)), SUM.finalise(SUM.family_W(W)), SUM.finalise(SUM.family_H(H))
    assert (len(fN), len(fW), len(fH)) == (18, 6, 8)
    assert all(r["decision"] == "PASS" for r in fN + fW)
    assert all(r["p_one_sided"] >= 1 / 20001 for r in fN + fW + fH)
    H["ok_EXTx_trellis"] = H["ok_SV_trellis"]  # identical columns: difference exactly 0
    assert [r["decision"] for r in SUM.equivalence_H(H)] == ["EQUIVALENT", "EQUIVALENT"]


def test_equivalence_detects_a_gap():
    H = _synthetic("H", [{"m": 4, "n": 12, "noise": "ideal"}], T=300)
    H["ok_EXTx_trellis"] = True
    H["ok_SV_trellis"] = False
    assert SUM.equivalence_H(H)[0]["decision"] == "NOT EQUIVALENT"


# ---------------------------------------------------------------------- config, runner
def test_config_hash_is_frozen():
    assert run_d063.load_config()[1] == SUM.FROZEN_CONFIG_HASH


def test_config_seeds_are_fresh_and_distinct():
    cfg, _ = run_d063.load_config()
    from research.overlap.sim import prior_master_seeds
    seeds = {cfg["master_seed"], cfg["pilot_master_seed"], cfg["aer_master_seed"]}
    assert len(seeds) == 3 and not seeds & prior_master_seeds(exclude=run_d063.CONFIG)


def test_runner_requires_single_look_and_refuses_a_second(tmp_path, monkeypatch):
    with pytest.raises(SystemExit):
        run_d063.main(["--test"])
    monkeypatch.setattr(run_d063, "OUT_ROOT", tmp_path)
    (tmp_path / "20261101T000000Z").mkdir()
    with pytest.raises(SystemExit):
        run_d063.main(["--test", "--single-look"])


def test_code_list_covers_the_new_files():
    for f in ("research/overlap/d063.py", "research/overlap/shukla_vedula.py", "research/overlap/run_d063.py",
              "research/analysis/scripts/summarize_d063.py"):
        assert f in run_d063.CODE
