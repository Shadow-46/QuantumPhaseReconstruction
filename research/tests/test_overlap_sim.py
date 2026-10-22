"""Stage 1 (D-059): CRN simulator, exact phase reduction (acceptance check 7), ledger, matching, fresh pools."""

from __future__ import annotations

import numpy as np
import pytest

from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.run_adaptive_overlap import match_to_target
from research.overlap import geometry as G
from research.overlap.likelihood import window_probs
from research.overlap.sim import (Simulator, exact_best, exact_deltas, fresh_phase_pool, match_brackets, prior_master_seeds,
                                  refine, to_exact, to_float, trial_keys)


def _phases(T, seed, n):
    rng = np.random.default_rng(seed)
    N = 1 << n
    return np.concatenate([rng.random(T), (rng.integers(0, N, T) + rng.uniform(0.45, 0.55, T)) / N,
                           [0.0, 0.5, 1 - 2.0 ** -53, 2.0 ** -(n + 1)]])


@pytest.mark.parametrize("n", [8, 16, 24, 30])
def test_exact_reduction_matches_float64_at_n_le_30(n):
    phi = _phases(2000, n, n)
    A = to_exact(phi)
    assert np.array_equal(to_float(A), phi)
    for k in range(0, n):
        d_exact, d_float = exact_deltas(A, k), np.mod(np.ldexp(phi, k), 1.0)
        assert np.abs(d_exact - d_float).max() <= 1e-12
    assert np.array_equal(exact_best(A, n), best_nbit_integer(phi, n))


def test_refined_phases_at_n40_differ_only_where_float64_fails():
    n = 40
    phi = _phases(3000, 1, n)
    A = refine(to_exact(phi), (5, 40))
    f = to_float(A)  # what a float64 simulator can hold
    for k in (0, 20, 36):
        diff = np.abs(np.mod(exact_deltas(A, k) - np.mod(np.ldexp(f, k), 1.0) + 0.5, 1.0) - 0.5)
        assert diff.max() <= 2.0 ** (k - 52)  # float64 resolution of frac(2^k phi)
    b_exact, b_float = exact_best(A, n), best_nbit_integer(f, n)
    bad = b_exact != b_float
    # disagreements only for phases whose rounding point 2^n phi + 1/2 is within float resolution of an integer
    frac = np.array([((((int(a) << n) + (1 << 127)) & ((1 << 128) - 1)) >> 64) / 2.0**64 for a in A])
    near = np.minimum(frac, 1 - frac) < 2.0 ** (n - 52)
    assert np.all(near[bad])


def test_streams_are_crn_and_order_independent():
    phi = _phases(20, 3, 12)
    keys = list(range(len(phi)))
    w1, w2 = G.window(0, 4), G.window(4, 5, "ext")
    s1 = Simulator(12, 77, keys, phases=phi)
    a1, b1 = s1.draw(w1, 6), s1.draw(w2, 3)
    s2 = Simulator(12, 77, keys, phases=phi)
    b2, a2 = s2.draw(w2, 3), s2.draw(w1, 6)
    assert np.array_equal(a1, a2) and np.array_equal(b1, b2)
    more = s1.draw(w1, 6)
    assert np.array_equal(a1 + more, Simulator(12, 77, keys, phases=phi).prefix_counts(w1, 12))
    assert np.array_equal(s1.stream(w1, 10)[:, :10], s1.stream(w1, 200)[:, :10])  # extension keeps the prefix
    assert not np.array_equal(Simulator(12, 78, keys, phases=phi).prefix_counts(w1, 12), s1.prefix_counts(w1, 12))


def test_float_and_exact_simulators_agree_on_float_phases():
    phi = _phases(30, 4, 20)
    keys = list(range(len(phi)))
    w = G.window(12, 5)
    se, sf = Simulator(20, 1, keys, phases=phi), Simulator(20, 1, keys, phases=phi, exact=False)
    assert np.array_equal(se.prefix_counts(w, 40), sf.prefix_counts(w, 40))
    assert np.array_equal(se.best(), sf.best())


def test_stream_distribution_and_ledger():
    phi = np.full(2, 0.3141)
    s = Simulator(10, 9, [1, 2], phases=phi)
    w = G.window(2, 3)
    c = s.prefix_counts(w, 20000)
    p = window_probs(phi, w)
    assert np.abs(c / 20000 - p).max() < 0.02
    s.draw(w, 4)
    s.draw(G.window(0, 2), np.array([1, 0]))
    assert s.shots.tolist() == [5, 4]
    assert s.U.tolist() == [4 * 4 * 7 + 3, 4 * 4 * 7]
    assert s.max_width.tolist() == [3, 3]
    with pytest.raises(ValueError):
        Simulator(10, 9, [1, 2])


def test_match_brackets_semantics():
    U = np.array([[10, 10, 10], [20, 25, 30], [40, 35, 50]])
    lo, up = match_brackets(U, np.array([20, 30, 60]))
    assert lo.tolist() == [1, 1, 2] and up.tolist() == [1, 2, -1]
    lo2, up2 = match_to_target(U, np.array([20, 30, 60]))
    assert np.array_equal(up, up2) and np.array_equal(lo, lo2)
    assert match_brackets(U, np.array([5, 5, 5]))[0].tolist() == [-1, -1, -1]


def test_fresh_phase_pool_guard():
    seeds = prior_master_seeds()
    assert {20261015, 20260927, 20261021} <= seeds
    with pytest.raises(ValueError):
        fresh_phase_pool([4, 4, 4], 5, 20261015)
    with pytest.raises(ValueError):
        fresh_phase_pool([4, 4, 4], 5, 20261022, split="test")
    t = fresh_phase_pool([4, 4, 4], 5, 20261022)
    assert set(t.stratum) == {"S1_final_half", "S2_boundary", "S4_uniform"} and (t.split == "dev").all()
    keys, reps, row = trial_keys(t, 3)
    assert len(keys) == 45 and reps[:3] == [0, 1, 2] and row[:3].tolist() == [0, 0, 0]
