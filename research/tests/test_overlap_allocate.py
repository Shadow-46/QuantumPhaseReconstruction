"""Stage 1 (D-059): allocation policies (acceptance check 6: determinism and the n = 40 runtime)."""

from __future__ import annotations

import time

import numpy as np

from research.overlap import geometry as G
from research.overlap.allocate import Informed, RoundRobin, rho_rule, run_allocation
from research.overlap.likelihood import window_probs
from research.overlap.sim import Simulator, refine, to_exact
from research.overlap.trellis import Trellis


def _sim(design, phi, seed=1):
    return Simulator(design.n, seed, list(range(len(phi))), numerators=refine(to_exact(phi), (seed, 99)))


def test_round_robin_cycles_chunks():
    d = G.with_extension(12, 4)
    rr = RoundRobin(d)
    chunks = [i for i, w in enumerate(d.windows) if w.role == "chunk"]
    assert [rr.choose([np.zeros((2, 16))], s)[0] for s in range(4)] == chunks + chunks[:1]


def test_informed_information_is_bounded_by_the_cell_information():
    d = G.with_extension(6, 3)
    rng = np.random.default_rng(2)
    phi = rng.random(3)
    counts = [np.stack([rng.multinomial(3, p) for p in window_probs(phi, w)]) for w in d.windows]
    pol = Informed(d, D=8)
    I = pol.information(counts)
    tr = pol.tr
    W = tr.joint_log_weights_bruteforce(counts)  # (T, cells, residual bins)
    post = np.exp(W - np.logaddexp.reduce(W.reshape(3, -1), axis=1)[:, None, None])
    X = (np.arange(1 << d.n)[:, None] << tr.R) + np.arange(1 << tr.R)[None, :]
    for i, w in enumerate(d.windows):
        j = pol.level[i]
        s = (X & ((1 << (tr.a[j] + tr.R)) - 1)) >> (tr.a[j] - tr.a[0])
        P = pol._p(i)[s]  # (cells, bins, M)
        q = np.einsum("tcr,crm->tcm", post, P)  # joint of (cell, outcome)
        pc, py = q.sum(2, keepdims=True), q.sum(1, keepdims=True)
        Ic = np.where(q > 0, q * (np.log(q) - np.log(pc) - np.log(py)), 0).sum(axis=(1, 2))
        assert np.all(I[:, i] >= -1e-12) and np.all(I[:, i] <= Ic + 1e-9)


def test_entropy_shortcut_equals_the_general_mutual_information():
    d = G.with_extension(16, 4)
    rng = np.random.default_rng(1)
    phi = rng.random(5)
    counts = [np.stack([rng.multinomial(8 if w.role == "chunk" else 0, p) for p in window_probs(phi, w)]) for w in d.windows]
    pol = Informed(d, D=12)
    fast = pol.information(counts)
    mg = pol.tr.marginals(counts, states=True)
    assert any(pol.tr.a[pol.level[i]] >= 12 for i in pol.eligible)  # the shortcut is exercised
    for i in pol.eligible:
        j = pol.level[i]
        res = max(0, 12 - pol.tr.a[j])
        post = mg["states"][j].reshape(5, 1 << (12 - res), 1 << res)
        q = np.einsum("tgr,grm->tgm", post, pol._p(i).reshape(1 << (12 - res), 1 << res, -1))
        pg, py = q.sum(2, keepdims=True), q.sum(1, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            ref = np.where(q > 0, q * (np.log(q) - np.log(pg) - np.log(py)), 0).sum(axis=(1, 2))
        assert np.abs(fast[:, i] - ref).max() < 1e-12


def test_informed_is_deterministic_given_seeds():
    d = G.with_extension(12, 4)
    phi = np.random.default_rng(4).random(6)
    runs = []
    for _ in range(2):
        sim = _sim(d, phi)
        counts, ch = run_allocation(lambda i, S: sim.draw(d.windows[i], S), d, Informed(d, D=10), 4, 4, 5)
        runs.append((ch, [c.copy() for c in counts], sim.U.copy()))
    assert np.array_equal(runs[0][0], runs[1][0]) and np.array_equal(runs[0][2], runs[1][2])
    assert all(np.array_equal(a, b) for a, b in zip(runs[0][1], runs[1][1]))
    assert (runs[0][2] > 0).all()


def test_informed_runtime_at_n40_m4():
    d = G.with_extension(40, 4)
    phi = np.random.default_rng(5).random(4)
    sim = _sim(d, phi)
    counts = [sim.draw(w, 8 if w.role == "chunk" else 0) for w in d.windows]
    pol = Informed(d, D=12)
    pol.choose(counts)  # warm the cached tables
    t0 = time.perf_counter()
    ch = pol.choose(counts)
    per = (time.perf_counter() - t0) / len(phi)
    assert per < 1.0, per
    assert ch.shape == (4,) and all(0 <= c < len(d.windows) for c in ch)


def test_rho_rule_follows_the_boundary_remainder():
    d = G.with_extension(8, 4)
    K = 4
    near, far = (5 + 0.52) / 16, (5 + 0.9) / 16  # frac(2^K phi) = 0.52 and 0.9
    phi = np.array([near, far])
    counts = [np.round(window_probs(phi, w) * (200 if w.role == "chunk" else 0)).astype(int) for w in d.windows]
    r = rho_rule(d, counts, D=12)
    assert r[K].tolist() == [True, False]
    assert np.all((0 <= r[("mass", K)]) & (r[("mass", K)] <= 1 + 1e-12))


def test_policies_never_take_phi():
    import inspect
    for f in (Informed.__init__, Informed.choose, Informed.information, RoundRobin.choose, rho_rule, run_allocation):
        assert not {"phi", "phis", "phase", "phases"} & set(inspect.signature(f).parameters)
    assert Trellis  # imported for the bound check above
