"""Stage 1 (D-059): carry-aware stitching (Theorem 1 in the infinite-shot limit) and the Chernoff decision numbers."""

from __future__ import annotations

import numpy as np
import pytest

from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.noise import NoiseSpec
from research.overlap import geometry as G
from research.overlap.chernoff import boundary_table, e_star, predicted_preference, rho
from research.overlap.likelihood import window_probs
from research.overlap.sim import window_readings
from research.overlap.stitch import stitch, stitch_top2


def _tie_set(N, design):
    tie = np.zeros(N.shape, dtype=bool)
    for w in design.windows[:-1]:
        s = design.n - w.offset - w.width
        if s > 0:
            tie |= (N & ((1 << s) - 1)) == (1 << (s - 1))
    return tie


@pytest.mark.parametrize("m", [2, 3, 4, 5, 6])
def test_infinite_shot_mode_reproduces_theorem_1(m):
    rng = np.random.default_rng(100 + m)
    for t in range(m):
        step = m - t
        n = 3 * step + m
        d = G.shifted(n, m, t)
        phi = rng.random(4000)
        best = best_nbit_integer(phi, n)
        N = stitch_top2(d, [window_probs(phi, w) for w in d.windows], t0_rule="half_up")
        ref, bad = stitch(window_readings(phi, [w.offset for w in d.windows], m), [w.offset for w in d.windows], m, n)
        if t >= 1:
            assert np.array_equal(N, best) and not bad.any()  # (a): exact for every phi
        else:
            assert np.array_equal(N, ref)  # identical to the Stage 0 rule
            assert np.all(_tie_set(best, d)[N != best])  # (b): failures only on ties


def test_theorem_1c_failure_rate_t0():
    rng = np.random.default_rng(7)
    n, m = 16, 4
    d = G.disjoint(n, m)
    phi = rng.random(200_000)
    N = stitch_top2(d, [window_probs(phi, w) for w in d.windows], t0_rule="half_up")
    rate = np.mean(N != best_nbit_integer(phi, n))
    pred = sum(2.0 ** -(n - w.offset - m + 1) for w in d.windows[:-1])  # sum_i 2^-(s_i + 1)
    assert abs(rate - pred) < 4 * np.sqrt(pred / 200_000)


def test_finite_shot_stitch_runs_and_is_deterministic():
    rng = np.random.default_rng(3)
    d = G.with_extension(12, 4)
    phi = rng.random(300)
    counts = [np.stack([rng.multinomial(4 if w.role == "ext" else 8, p) for p in window_probs(phi, w)]) for w in d.windows]
    a, det = stitch_top2(d, counts, return_details=True)
    assert np.array_equal(a, stitch_top2(d, counts))
    assert ((0 <= a) & (a < 1 << 12)).all() and len(det["groups"]) == 3
    assert np.mean(a == best_nbit_integer(phi, 12)) > 0.6
    for rule in ("half_up", "ratio"):
        assert stitch_top2(d, counts, t0_rule=rule).shape == (300,)
    with pytest.raises(ValueError):
        stitch_top2(d, counts, t0_rule="nope")
    with pytest.raises(ValueError):
        stitch_top2(G.mixed(8, [(0, 4), (4, 5, "ext")]), [np.zeros((1, 16)), np.zeros((1, 32))])  # k + m > n


def test_stitch_uses_counts_only():
    """Same counts give the same answer whatever phi produced them (no hidden truth)."""
    d = G.shifted(10, 4, 1)
    counts = [np.eye(16, dtype=int)[[3, 5]] * 4 for _ in d.windows]
    assert np.array_equal(stitch_top2(d, counts), stitch_top2(d, [c.copy() for c in counts]))


def test_boundary_table_matches_stage0_numbers():
    rows = {r["window"]: r for r in boundary_table(4, 12, [0.05]) if r["e"] == 0.05}
    assert 4.0 < rows["O-ext (+1 qubit)"]["rho_vs_chunk"] < 5.2  # Stage 0 table: about 4.6
    assert 4.0 < rows["shifted, t=1"]["rho_vs_chunk"] < 5.4  # about 4.7


def test_rho_aliasing_and_estar():
    K = 12
    assert rho(G.window(12, 4), K, 0.3) == 0.0  # offset >= K aliases phi and phi + 2^-K
    for m in (3, 4, 5):
        e = e_star(m)
        assert 0.15 < e < 0.18  # Stage 0: 0.165-0.171
    assert e_star(4, noise=NoiseSpec(jitter_sigma=0.02)) < e_star(4)


def test_predicted_preference_follows_the_crossover():
    d = G.with_extension(12, 4)
    near = {8: ([0.52], [1.0]), 4: ([0.9], [1.0])}
    pref = {p["K"]: p["preference"] for p in predicted_preference(d, near)}
    assert pref == {8: "overlap", 4: "shots"}
