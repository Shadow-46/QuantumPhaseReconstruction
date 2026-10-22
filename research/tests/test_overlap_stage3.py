"""Stage 3 (D-061) analysis and guards. No test-pool phases or outcomes are generated here."""

from __future__ import annotations

import json

import numpy as np
import pytest

from research.analysis.scripts import summarize_stage3 as S3
from research.overlap import run_stage3 as R3
from research.overlap import sim


def test_sign_flip_extremes():
    st = np.repeat(np.array(["a", "b", "c"]), 10)
    T, p = S3.sign_flip_p(np.ones(30), st, flips=2000)
    assert T == 1.0 and p == pytest.approx(1 / 2001)
    T, p = S3.sign_flip_p(np.zeros(30), st, flips=2000)
    assert T == 0.0 and p == 1.0


def test_sign_flip_null_is_roughly_uniform():
    rng = np.random.default_rng(1)
    st = np.repeat(np.array(["a", "b", "c"]), 50)
    ps = [S3.sign_flip_p(rng.choice([-1.0, 0.0, 1.0], 150), st, flips=500, seed=i)[1] for i in range(60)]
    assert 0.3 < np.mean(ps) < 0.7


def test_holm_adjusted_values():
    assert np.allclose(S3.holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
    assert np.allclose(S3.holm([0.5]), [0.5])


def test_decision_rule():
    assert S3.decide(2.0, 0.01) == "PASS"
    assert S3.decide(0.5, 1e-6) == "FAIL"  # below the 1 pp margin
    assert S3.decide(5.0, 0.06) == "FAIL"


def test_test_split_guard(monkeypatch):
    monkeypatch.setattr(sim, "make_phase_table", lambda *a, **k: "stub")
    monkeypatch.setattr(sim, "prior_master_seeds", lambda exclude=None: set())
    with pytest.raises(ValueError):
        sim.fresh_phase_pool([4, 4], 5, 1, split="test")
    with pytest.raises(ValueError):
        sim.fresh_phase_pool([4, 4], 5, 1, split="test", own_config=R3.CONFIG)  # no authorisation
    with pytest.raises(ValueError):
        sim.fresh_phase_pool([4, 4], 5, 1, split="test", own_config="stage2_dev.yaml", authorisation="D-061")
    assert sim.fresh_phase_pool([4, 4], 5, 1, split="test", own_config=R3.CONFIG, authorisation="D-061") == "stub"


def test_config_hash_matches_frozen_constant():
    _, h = R3.load_config()
    assert h == S3.FROZEN_CONFIG_HASH


def test_test_run_needs_single_look_flag_and_refuses_a_second_look(tmp_path, monkeypatch):
    with pytest.raises(SystemExit):
        R3.main(["--test"])
    monkeypatch.setattr(R3, "OUT_ROOT", tmp_path)
    (tmp_path / "20261101T000000Z").mkdir()
    with pytest.raises(SystemExit, match="single look"):
        R3.main(["--test", "--single-look"])


def test_summary_refuses_wrong_config_hash(tmp_path):
    (tmp_path / "manifest.json").write_text(json.dumps({"config_hash": "deadbeef", "code_sha256_16": {}, "mode": "test"}))
    with pytest.raises(SystemExit, match="config hash"):
        S3.main(["--run", str(tmp_path)])


def test_shard_layout():
    cfg, _ = R3.load_config()
    prim = [c for c in cfg["cells"] if c["role"] == "primary"]
    assert len(prim) == 3 and all(c["m"] == 4 and c["per_stratum"] == 1000 for c in prim)
    assert len(R3.shard_ids(cfg, prim[0])) == 60
