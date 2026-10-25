"""Numerical checks of the overlap-model statements in Paper C (Section 7.2 and the SI proofs): Lemma S1 (the most
frequent outcome is the nearest grid point; K_M decreasing on [0, 1/M]), Lemma S2 (carry identity), Proposition 4
(carry-aware hard stitching) and Proposition 5 (aliasing, Bhattacharyya bound, one-window optimum). Independent of the
decoder code: the stitching rule is re-implemented here from the paper's description."""

from __future__ import annotations

import itertools
from math import comb, exp, floor, log

import numpy as np

from research.awqpe.model.kernel import block_probabilities


def K(M, theta):
    theta = np.asarray(theta, dtype=float)
    num, den = np.sin(M * np.pi * theta) ** 2, (M * np.sin(np.pi * theta)) ** 2
    safe = np.abs(den) < 1e-300
    return np.where(safe, 1.0, num / np.where(safe, 1.0, den))


# ---------------------------------------------------------------------- Lemma S1
def test_kernel_decreasing_on_main_lobe():
    for M in (4, 8, 16, 32, 64, 128):
        th = np.linspace(0, 1 / M, 20001)
        assert np.all(np.diff(K(M, th)) <= 1e-15), M


def test_top_outcome_is_nearest_grid_point():
    rng = np.random.default_rng(0)
    for m in range(1, 8):
        M = 1 << m
        d = rng.random(20000)
        P = np.stack([K(M, d - y / M) for y in range(M)], axis=1)
        nearest = np.floor(M * d + 0.5).astype(int) % M
        assert np.array_equal(P.argmax(axis=1), nearest), m


def test_bounds_used_in_lemma_s1():
    for M in (2, 4, 8, 16, 64, 1024):
        assert K(M, 1 / (2 * M)) >= 4 / np.pi**2 - 1e-12
        th = np.linspace(1 / M, 0.5, 5001)
        assert np.all(K(M, th) <= 0.25 + 1e-12)


# ---------------------------------------------------------------------- Lemma S2 (carry identity)
def _reading(phi, k, m):
    return floor(2 ** (k + m) * phi + 0.5) % (1 << m)


def test_carry_identity_exhaustive_small():
    for n in (6, 8, 10):
        for N in range(1 << n):
            for e in (-0.5, -0.25, -1e-9, 0.0, 0.25, 0.4999):
                phi = ((N + e) / 2**n) % 1.0
                A = floor(2**n * phi + 0.5)
                Nstar = A % (1 << n)
                ee = 2**n * phi - A
                for m in (2, 3, 4):
                    for s in range(0, n - m + 1):
                        k = n - m - s
                        R = A % (1 << s) if s else 0
                        if s == 0:
                            c = 0
                        elif R > 2 ** (s - 1):
                            c = 1
                        elif R < 2 ** (s - 1):
                            c = 0
                        else:
                            c = 1 if ee >= 0 else 0
                        assert _reading(phi, k, m) == ((Nstar >> s) + c) % (1 << m), (n, N, e, m, s)


# ---------------------------------------------------------------------- Proposition 4 (carry-aware stitching)
def _stitch(phi, n, wins):
    """Carry-aware stitching from infinite-shot readings (windows most significant first, (k, m) each)."""
    known, nbits = 0, 0  # N* mod 2^nbits
    for i in range(len(wins) - 1, -1, -1):
        k, m = wins[i]
        s = n - k - m
        u = _reading(phi, k, m)
        t = (nbits - s) if i < len(wins) - 1 else 0
        if s == 0:
            c = 0
        else:
            R = known % (1 << s)
            if R > 2 ** (s - 1):
                c = 1
            elif R < 2 ** (s - 1):
                c = 0
            elif t >= 1:
                shared = (known >> s) % (1 << t)
                c = next(cc for cc in (0, 1) if ((u - cc) % (1 << m)) % (1 << t) == shared)
            else:
                c = 1
        known = (((u - c) % (1 << m)) << s) | (known % (1 << s))
        nbits = s + m
    return known


def _tilings(n):
    out = []
    for m, step in ((4, 2), (4, 3), (3, 2), (5, 3), (4, 4), (3, 3), (2, 2)):
        if (n - m) % step == 0:
            out.append([(k, m) for k in range(0, n - m + 1, step)])
    return out


def test_proposition_4_exact_with_overlap_and_tie_rate_without():
    rng = np.random.default_rng(2)
    n = 12
    phis = rng.random(40000)
    best = np.floor(phis * 2**n + 0.5).astype(int) % 2**n
    for wins in _tilings(n):
        t = [wins[i - 1][0] + wins[i - 1][1] - wins[i][0] for i in range(1, len(wins))]
        got = np.array([_stitch(p, n, wins) for p in phis])
        if all(x >= 1 for x in t):
            assert np.array_equal(got, best), wins
        else:
            s = [n - k - m for k, m in wins]
            pred = sum(2.0 ** -(s[i] + 1) for i in range(len(wins) - 1) if t[i] == 0)
            rate = float(np.mean(got != best))
            se = np.sqrt(pred * (1 - pred) / len(phis))
            assert abs(rate - pred) <= 5 * se + 1e-4, (wins, rate, pred)


# ---------------------------------------------------------------------- Proposition 5
def _mu(p, q, s):
    return -log(float(np.sum(p**s * q ** (1 - s))))


def test_aliasing_windows_above_the_boundary_are_blind():
    rng = np.random.default_rng(3)
    for K_ in (4, 6, 9):
        for phi in rng.random(50):
            for k in range(K_, K_ + 4):
                for sign in (1, -1):
                    p = block_probabilities(float(phi), k, 4)
                    q = block_probabilities(float((phi + sign * 2.0**-K_) % 1), k, 4)
                    assert np.allclose(p, q, atol=1e-12)


def test_bhattacharyya_bounds_the_exact_bayes_error():
    rng = np.random.default_rng(4)
    for _ in range(30):
        m, K_ = 3, 6
        phi = float(rng.random())
        k = K_ - m
        p = block_probabilities(phi, k, m)
        q = block_probabilities((phi + 2.0**-K_) % 1, k, m)
        B = -log(float(np.sum(np.sqrt(p * q))))
        for S in (1, 2, 3, 4):
            err = 0.0
            for cnt in itertools.product(range(S + 1), repeat=len(p)):
                if sum(cnt) != S:
                    continue
                coef, rest = 1.0, S
                for c_ in cnt:
                    coef *= comb(rest, c_)
                    rest -= c_
                lp = coef * float(np.prod(p ** np.array(cnt)))
                lq = coef * float(np.prod(q ** np.array(cnt)))
                err += 0.5 * min(lp, lq)
            assert err <= 0.5 * exp(-S * B) + 1e-12


def test_one_window_attains_the_best_exponent_per_query():
    rng = np.random.default_rng(5)
    s_grid = np.linspace(0.0, 1.0, 401)
    for _ in range(20):
        K_, phi = 8, float(rng.random())
        wins = [(K_ - 4, 4), (K_ - 4, 5), (K_ - 3, 4), (K_ - 2, 4)]
        mus, qs = [], []
        for k, m in wins:
            p = block_probabilities(phi, k, m) + 1e-300
            q = block_probabilities((phi + 2.0**-K_) % 1, k, m) + 1e-300
            mus.append(np.array([_mu(p, q, s) for s in s_grid]))
            qs.append(2**k * (2**m - 1))
        rho = [mu.max() / qq for mu, qq in zip(mus, qs)]
        for _ in range(50):
            a = rng.dirichlet(np.ones(len(wins)))
            E = max(sum(a[j] * mus[j][i] / qs[j] for j in range(len(wins))) for i in range(len(s_grid)))
            assert E <= max(rho) + 1e-12
        j = int(np.argmax(rho))
        E1 = max(mus[j][i] / qs[j] for i in range(len(s_grid)))
        assert abs(E1 - max(rho)) < 1e-12
