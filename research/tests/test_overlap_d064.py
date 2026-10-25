"""D-064 harness, SMC decoder, runner and analysis (written before any D-064 data)."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from research.analysis.scripts import summarize_d064 as SUM
from research.awqpe.phases import make_phase_table
from research.overlap import d064, run_d064, smc

STRATA = ("S1_final_half", "S2_boundary", "S4_uniform")
CFG = {"master_seed": 999002, "D_decode": 10, "D_alloc": 8, "chunk_shots": 8, "batch": 4, "informed_cap_per_chunk": 8,
       "smc_particles": [300, 1000]}


def _phases(widths, per=3, seed=999002):
    return make_phase_table(list(widths), per, "dev", seed, strata=STRATA)


def test_guard(monkeypatch):
    monkeypatch.setattr(d064, "prior_master_seeds", lambda exclude=None: {5})
    with pytest.raises(ValueError):
        d064.d064_phase_pool([4, 4], 2, 7, STRATA, split="test", own_config="d064_test.yaml", authorisation="D-063")
    with pytest.raises(ValueError):
        d064.d064_phase_pool([4, 4], 2, 5, STRATA, split="dev")
    assert len(d064.d064_phase_pool([4, 4], 2, 7, STRATA, split="dev")) == 6


def test_e_shard_brackets():
    df = d064.run_shard(CFG, {"family": "E", "m": 4, "n": 8}, _phases([4, 4]), "E_t")
    lv, uv = df.valid_SIlo.to_numpy(), df.valid_SIup.to_numpy()
    assert (df.U_SIlo[lv] <= df.U_EXT[lv]).all() and (df.U_SIup[uv] >= df.U_EXT[uv]).all()
    assert {"ok_EXT_trellis", "ok_SIlo_trellis", "ok_SIup_trellis", "ok_RRlo_trellis", "ok_RRup_trellis"} <= set(df.columns)


def test_s_and_p_shards():
    s = d064.run_shard(CFG, {"family": "S", "m": 4, "n": 8, "S0": 4}, _phases([4, 4]), "S_t")
    assert (s.S0 == 4).all() and s.valid_RR.all() and (s.U_RR >= s.U_EXT).all()
    p = d064.run_shard(CFG, {"family": "P", "m": 4, "n": 8, "noise": "depol_05", "setting": {"depol_lambda_top": 0.05}},
                       _phases([4, 4]), "P_t")
    assert "ok_EXT_trellis_ideal" in p and {"ok_EXT_bl_0.9", "ok_RR_faith_eps_safe"} <= set(p.columns)


def test_b_shard_columns():
    df = d064.run_shard(CFG, {"family": "B", "m": 4, "n": 8}, _phases([4, 4]), "B_t")
    for N in CFG["smc_particles"]:
        assert {f"ok_EXT_smc_{N}", f"sec_smc_{N}", f"alias_smc_{N}"} <= set(df.columns)
    assert "sec_trellis_warm" in df


def test_smc_recovers_the_phase_from_many_shots():
    from research.awqpe.model.kernel import block_probabilities
    from research.overlap.arms import cell_windows
    rng = np.random.default_rng(1)
    n = 12
    cw = cell_windows(n, 4)
    wins = cw["chunks"] + cw["ext"]
    phis = rng.random(30)
    counts = [np.stack([rng.multinomial(200, block_probabilities(float(p), w.offset, w.width)) for p in phis]) for w in wins]
    est = smc.decode(wins, counts, n, 3000, [1])
    best = np.floor(phis * 2**n + 0.5).astype(int) % 2**n
    assert np.mean(est == best) >= 0.9


def test_smc_is_counts_only_and_deterministic():
    tree = ast.parse(Path(smc.__file__).read_text(encoding="utf-8"))
    mods = [n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)] + \
           [a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names]
    assert not any(m and m.startswith(("research.overlap.sim", "research.awqpe.phases", "research.awqpe.evaluation")) for m in mods)
    c = [np.array([[3, 1, 0, 0]]), np.array([[0, 4, 0, 0]])]
    w = [(0, 2), (2, 2)]
    assert smc.decode(w, c, 4, 500, [3]).tolist() == smc.decode(w, c, 4, 500, [3]).tolist()


def _synth(fam, cells, T=90, gain=0.3):
    rng = np.random.default_rng(0)
    out = []
    for cell in cells:
        base = rng.random(T) < 0.5
        good = base | (rng.random(T) < gain)
        d = {"family": fam, "stratum": np.repeat(STRATA, T // 3), "shard_id": "s", "sec_total": 1.0, "trial": np.arange(T),
             "noise": "ideal", "S0": 8, "m": 4, **cell}
        for col in ("ok_EXT_trellis", "ok_RR_trellis"):
            d[col] = good
        for col in ("ok_EXT_bl_0.9", "ok_RR_faith_eps_safe", "ok_EXT_smc_1000"):
            d[col] = base
        d["ok_SIlo_trellis"] = d["ok_SIup_trellis"] = d["ok_RRlo_trellis"] = good
        for col in ("valid_RR", "valid_SIlo", "valid_SIup", "valid_RRlo"):
            d[col] = np.ones(T, bool)
        d["U_EXT"], d["U_SIlo"], d["U_SIup"], d["si_fallback"] = 10, 9, 11, 0
        d["sec_trellis_warm"], d["sec_smc_1000"] = 1.0, 2.0
        out.append(pd.DataFrame(d))
    return pd.concat(out, ignore_index=True)


def test_family_sizes_and_rules():
    S = _synth("S", [{"n": 24, "S0": s} for s in (4, 8, 16, 32, 64)])
    B = _synth("B", [{"n": n} for n in (12, 24, 40)])
    P = _synth("P", [{"n": n} for n in (12, 24)])
    E = _synth("E", [{"n": n} for n in (12, 24, 40)])
    assert len(SUM.finalise(SUM.family_S(S))) == 10
    assert len(SUM.finalise(SUM.family_B(B, 1000))) == 3
    assert len(SUM.finalise(SUM.family_P(P))) == 4
    eq = SUM.family_E(E)
    assert len(eq) == 3 and all(r["decision"] == "EQUIVALENT" for r in eq)
    ch = SUM.smc_choice(B, [1000])
    assert ch["chosen"] == 1000 and ch["counts"]["1000"]["eligible"]


def test_runner_single_look(tmp_path, monkeypatch):
    with pytest.raises(SystemExit):
        run_d064.main(["--test"])
    monkeypatch.setattr(run_d064, "OUT_ROOT", tmp_path)
    (tmp_path / "20261101T000000Z").mkdir()
    with pytest.raises(SystemExit):
        run_d064.main(["--test", "--single-look"])


def test_config_seeds_fresh():
    cfg, _ = run_d064.load_config()
    from research.overlap.sim import prior_master_seeds
    seeds = {cfg["master_seed"], cfg["pilot_master_seed"], cfg["runtime_master_seed"]}
    assert len(seeds) == 3 and not seeds & prior_master_seeds(exclude=run_d064.CONFIG)
