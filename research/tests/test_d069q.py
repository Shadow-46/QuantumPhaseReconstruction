"""Unit tests for the D-069 Part Q baselines (research/overlap/d069q.py)."""

import itertools

import numpy as np

from research.overlap import d069q
from research.overlap.sim import to_exact, exact_best


def _kernel(theta, M):
    s = np.sin(np.pi * theta)
    return 1.0 if abs(s) < 1e-15 else (np.sin(M * np.pi * theta) / (M * s)) ** 2


def test_single_shot_iqpe_reproduces_textbook_qpe_distribution():
    n = 4
    for phi in (0.0, 0.3, 0.53125, 0.77, 0.999):
        dl = [np.mod(phi * 2 ** k, 1.0) for k in range(n)]
        probs = {}
        for bits in itertools.product((0, 1), repeat=n):  # bits[0] = x_n (measured first) ... bits[-1] = x_1
            p, omega, y = 1.0, 0.0, 0
            for idx, j in enumerate(range(n, 0, -1)):
                p1 = np.sin(np.pi * (dl[j - 1] - omega)) ** 2
                x = bits[idx]
                p *= p1 if x else 1 - p1
                omega = (omega + x / 2.0) / 2.0
                y += x << (n - j)
            probs[y] = probs.get(y, 0.0) + p
        for y in range(2 ** n):
            assert abs(probs[y] - _kernel(phi - y / 2 ** n, 2 ** n)) < 1e-12


def test_iqpe_sampler_matches_enumeration_statistically():
    n, phi, R = 3, 0.41, 40000
    A = to_exact([phi])
    Y = d069q.simulate_iqpe(A, n, 1, R, [7, 8], "single")[0]
    emp = np.bincount(Y, minlength=8) / R
    exact = np.array([_kernel(phi - y / 8, 8) for y in range(8)])
    assert np.abs(emp - exact).max() < 0.01


def test_majority_ties_take_the_coin():
    ones = np.array([0, 4, 5, 4])
    coin = np.array([1, 0, 0, 1])
    assert list(d069q.majority_bit(ones, 8, coin)) == [0, 0, 1, 1]


def test_mode_estimate_breaks_ties_uniformly():
    Y = np.array([[3, 3, 5, 5, 1]])
    assert d069q.mode_estimate(Y, np.array([0.1]))[0] == 3
    assert d069q.mode_estimate(Y, np.array([0.9]))[0] == 5


def test_rpe_recovers_the_answer_with_noiseless_counts():
    rng = np.random.default_rng(1)
    for n in (6, 24, 40):
        phis = rng.random(50)
        A = to_exact(phis)
        best = exact_best(A, n)
        dl = np.stack([np.array([float(((a << k) & ((1 << 128) - 1)) >> 64) / 2 ** 64 for a in A]) for k in range(n)], 1)
        S = 10 ** 9  # counts equal to S * probability: the infinite-shot limit
        n0c = np.round(S * np.cos(np.pi * dl) ** 2)
        n0s = np.round(S * np.cos(np.pi * (dl - 0.25)) ** 2)
        est = d069q.rpe_estimate(n0c, n0s, S, n)
        # in the noiseless limit RPE returns round(2^n phi) except within float error of a half-way point
        assert np.mean(est == best) == 1.0


def test_equal_cost():
    from research.overlap.arms import _q, cell_windows
    for n in (12, 24, 40):
        chunks = cell_windows(n, 4)["chunks"]
        assert 8 * int(_q(chunks).sum()) == 8 * (2 ** n - 1)          # WIN
        assert 8 * sum(2 ** k for k in range(n)) == 8 * (2 ** n - 1)  # IQPE (8 shots per bit), QPE (8 runs)
        assert 2 * 4 * sum(2 ** k for k in range(n)) == 8 * (2 ** n - 1)  # RPE (4 + 4 shots per power)
