"""Stage 2 (D-060) harness: determinism, CRN, ledger and matching, rebuilt counts, firewall, a tiny shard."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from research.overlap import arms as A
from research.overlap import geometry as G
from research.overlap.sim import Simulator

CFG = yaml.safe_load((Path(__file__).resolve().parents[1] / "overlap" / "configs" / "stage2_dev.yaml").read_text(encoding="utf-8"))


def _phases(T=6, n=8, seed=3):
    rng = np.random.default_rng(seed)
    phi = rng.random(T)
    return pd.DataFrame({"phase_id": [f"dev:S4_uniform:{i}" for i in range(T)], "stratum": "S4_uniform", "phi": phi})


@pytest.fixture(scope="module")
def shard():
    cfg = dict(CFG, D_decode=10, D_alloc=8)
    ph = _phases()
    return cfg, ph, A.run_shard(cfg, {"m": 4, "n": 8, "noise": None}, ph, "t")


def test_cell_windows():
    cw = A.cell_windows(12, 4)
    assert cw["K"] == [4, 8]
    assert [(w.offset, w.width) for w in cw["ext"]] == [(0, 5), (4, 5)]
    assert [(w.offset, w.width) for w in cw["sh1"]] == [(1, 4), (5, 4)]
    assert [(w.offset, w.width) for w in cw["sh2"]] == [(2, 4), (6, 4)]
    assert A.cell_windows(8, 2)["sh2"] == []


def test_noise_spec_depol_scale():
    nz = A.noise_spec({"depol_lambda_top": 0.2}, 12, 4)
    q_top = (1 << 8) * 15
    assert abs(-np.expm1(-nz.depol_gamma * q_top) - 0.2) < 1e-12
    assert A.noise_spec(None, 12, 4) is None


def test_shard_is_deterministic_and_well_formed(shard):
    cfg, ph, df = shard
    again = A.run_shard(cfg, {"m": 4, "n": 8, "noise": None}, ph, "t")
    cols = [c for c in df.columns if not c.startswith("sec_")]
    assert df[cols].equals(again[cols])
    assert len(df) == len(ph)
    for X in A.OVERLAP_ARMS:
        for C in A.COMPARATORS:
            v = df[f"valid_{C}_{X}"]
            assert v.all()
            assert (df[f"U_{C}_{X}"] >= df[f"U_{X}"]).all()  # upper bracket: equal-or-greater U


def test_ledger_matches_geometry(shard):
    _, _, df = shard
    cw = A.cell_windows(8, 4)
    q = lambda ws: sum(w.u_queries_per_shot for w in ws)  # noqa: E731
    assert (df.U_BASE == 8 * q(cw["chunks"])).all()
    assert (df.U_EXT == 8 * q(cw["chunks"]) + 4 * q(cw["ext"])).all()
    assert (df.U_SH2 == 8 * q(cw["chunks"]) + 4 * q(cw["sh2"])).all()
    assert (df.U_INF >= df.U_EXT).all()
    assert (df.U_RHO <= df.U_EXT).all()


def test_crn_base_state_is_the_stream_prefix():
    ph = _phases()
    cw = A.cell_windows(8, 4)
    sim = Simulator(8, CFG["master_seed"], list(range(len(ph))), phases=ph.phi.to_numpy())
    for c in cw["chunks"]:
        s = sim.stream(c, 40)
        assert np.array_equal(sim.prefix_counts(c, np.full(len(ph), 8)),
                              np.stack([np.bincount(s[t, :8], minlength=c.M) for t in range(len(ph))]))


def test_informed_path_rebuild_equals_live_counts():
    ph = _phases()
    cw = A.cell_windows(8, 4)
    sim = Simulator(8, 11, list(range(len(ph))), phases=ph.phi.to_numpy())
    wins = cw["chunks"] + cw["ext"]
    S0 = np.zeros((len(ph), len(wins)), dtype=np.int64)
    S0[:, :2] = 8
    target = np.full(len(ph), 8 * 3 + 8 * 15 * 16 + 4 * 31 * 16)
    P, U, fb = A.informed_path(wins, 8, sim, S0, target, 4, 4, 8, None, [0, 1])
    assert (U[-1] >= target).all() and P.shape[0] == U.shape[0]
    q = np.array([w.u_queries_per_shot for w in wins])
    assert np.array_equal(U, P @ q)
    assert (np.diff(P, axis=0) >= 0).all() and set(np.unique(np.diff(P, axis=0))) <= {0, 4}


def test_rr_path_cycles():
    chunks = A.cell_windows(12, 4)["chunks"]
    P, U = A.rr_path(chunks, 8, np.full(2, 10 ** 6), 4)
    assert (U[-1] >= 10 ** 6).all()
    assert P[1, 0].tolist() == [12, 8, 8] and P[2, 0].tolist() == [12, 12, 8]


def test_harness_policies_receive_counts_only():
    """The firewall pattern for arms.py: allocate/stitch are called with counts; arms never passes phi to them."""
    tree = ast.parse((Path(A.__file__)).read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, (ast.Name, ast.Attribute)):
            name = node.func.id if isinstance(node.func, ast.Name) else node.func.attr
            if name in {"Informed", "rho_rule", "choose", "stitch_top2", "_stitch_used"}:
                names = {n.id for a in node.args + [k.value for k in node.keywords] for n in ast.walk(a) if isinstance(n, ast.Name)}
                assert not names & {"phases", "phi", "best", "sim"}, (name, names)


def test_d20_shard_runs():
    cfg = dict(CFG, D_decode=10, D_alloc=8)
    out = A.d20_shard(cfg, {"m": 4, "n": 8, "noise": None}, _phases(3), "d")
    assert {"EXT_D10", "EXT_D20", "SI_EXT_D10", "SI_EXT_D20"} <= set(out.columns)
    assert (out.EXT_D10 == out.EXT_D20).mean() >= 2 / 3


def test_stitch_ignores_unused_windows():
    rng = np.random.default_rng(1)
    phi = rng.random(8)
    cw = A.cell_windows(12, 4)
    sim = Simulator(12, 5, list(range(8)), phases=phi)
    wins = cw["chunks"] + cw["sh1"]
    counts = [sim.prefix_counts(w, np.full(8, 8 if w.role == "chunk" else 0)) for w in wins]
    a = A._stitch_used(wins, counts, 12, None)
    from research.overlap.stitch import stitch_top2
    b = stitch_top2(G.disjoint(12, 4), counts[:3])
    assert np.array_equal(a, b)
