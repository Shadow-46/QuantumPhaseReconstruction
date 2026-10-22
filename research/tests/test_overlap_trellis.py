"""Stage 1 (D-059): generalised trellis = brute force on the truncated model, = the 4-bit prototype, marginals.

Unit-scale versions of acceptance checks 1, 2, 3 (synthetic part) and 5; the full grids run in
research/analysis/scripts/stage1_validate.py."""

from __future__ import annotations

import numpy as np
import pytest

from research.analysis.prototypes.trellis_decoder import ChainDecoder
from research.awqpe.model.noise import NoiseSpec
from research.overlap import geometry as G
from research.overlap.likelihood import window_probs
from research.overlap.trellis import Trellis


def synth(design, T, seed, shots=6, ext_shots=3, edges=True):
    rng = np.random.default_rng(seed)
    n = design.n
    phi = rng.random(T)
    if edges:
        e = [0.0, 1 - 2.0 ** -(n + 1) + 1e-13, 2.0 ** -(n + 1) - 1e-13, 0.5, 1 - 1e-15]
        phi[: min(T, len(e))] = e[: min(T, len(e))]
    counts = [np.stack([rng.multinomial(ext_shots if w.role == "ext" else shots, p / p.sum()) for p in window_probs(phi, w)])
              for w in design.windows]
    return phi, counts


def geometries(nmax):
    """(label, design) for every m = 2..6 and t = 0..m-1 (shifted), plus O-ext, with the largest n <= nmax."""
    out = []
    for m in range(2, 7):
        for t in range(m):
            step = m - t
            n = m + ((nmax - m) // step) * step
            if n > m:
                out.append((f"m{m}t{t}n{n}", G.shifted(n, m, t)))
        B = nmax // m
        if B >= 2:
            out.append((f"m{m}ext_n{m * B}", G.with_extension(m * B, m)))
    return out


def _check_exact(design, D, T, seed):
    _, counts = synth(design, T, seed)
    counts[-1] = np.zeros_like(counts[-1])  # a zero-count window
    tr = Trellis(design, D)
    c, val = tr.cell_map(counts)
    bf = tr.log_mass_bruteforce(counts)
    assert np.abs(val - bf.max(axis=1)).max() < 1e-9
    top2 = np.sort(bf, axis=1)[:, -2:]
    clear = (top2[:, 1] - top2[:, 0]) > 1e-9
    assert np.array_equal(c[clear], bf.argmax(axis=1)[clear])
    assert np.allclose(val, bf[np.arange(T), c], atol=1e-9)  # the returned cell attains the maximum
    return clear.mean()


@pytest.mark.parametrize("label,design", geometries(9))
def test_cell_map_equals_bruteforce_D8_D12(label, design):
    for D in (8, 12):
        if D >= design.n - design.windows[-1].offset:
            _check_exact(design, D, 4, seed=sum(map(ord, label)) + D)


@pytest.mark.parametrize("label,design", [g for g in geometries(7)][::3])
def test_cell_map_equals_bruteforce_D16(label, design):
    _check_exact(design, 16, 2, seed=16)


def test_mixed_step_schedule_is_exercised():
    tr = Trellis(G.shifted(9, 3, 0), 8)  # a1 = 3, R = 5, steps of 3: the second step mixes 2 residual + 1 digit bits
    assert tr.schedule[1] == [(2, "res"), (1, "dig")]
    _check_exact(G.shifted(9, 3, 0), 8, 6, seed=1)


def test_joint_map_is_the_max_over_cells_and_residual():
    d = G.shifted(8, 4, 2)
    _, counts = synth(d, 5, 3)
    tr = Trellis(d, 10)
    c, val = tr.joint_map(counts)
    W = tr.joint_log_weights_bruteforce(counts)
    assert np.allclose(val, W.max(axis=(1, 2)) - tr.R * np.log(2.0), atol=1e-9)
    assert np.allclose(W.max(axis=2)[np.arange(5), c], W.max(axis=(1, 2)), atol=1e-9)


def test_noise_tables_enter_the_recursion():
    d = G.with_extension(8, 4)
    _, counts = synth(d, 4, 9)
    nz = NoiseSpec(readout_p01=0.03, readout_p10=0.03, depol_gamma=1e-3)
    tr = Trellis(d, 12, nz)
    c, val = tr.cell_map(counts)
    bf = tr.log_mass_bruteforce(counts)
    assert np.abs(val - bf.max(axis=1)).max() < 1e-9
    assert not np.allclose(val, Trellis(d, 12).cell_map(counts)[1])


@pytest.mark.parametrize("n,D", [(8, 8), (12, 12), (16, 16), (32, 12)])
def test_reproduces_4bit_prototype_exactly(n, D):
    d = G.with_extension(n, 4)
    _, counts = synth(d, 20, seed=n + D, shots=8, ext_shots=4)
    proto = ChainDecoder(n, D)
    # prototype block order: chunks first, then O-ext (es_shard order)
    order = [i for i, w in enumerate(d.windows) if w.role == "chunk"] + [i for i, w in enumerate(d.windows) if w.role == "ext"]
    pc, pv = proto.cell_map(proto.emissions([(d.windows[i], counts[i]) for i in order]))
    tr = Trellis([d.windows[i] for i in order], D, n=n)
    c, v = tr.cell_map([counts[i] for i in order])
    assert np.array_equal(c, pc) and np.array_equal(v, pv)
    pj, _ = proto.joint_map(proto.emissions([(d.windows[i], counts[i]) for i in order]))
    assert np.array_equal(tr.joint_map([counts[i] for i in order])[0], pj)
    # chunks-only path (the SHOTS arm)
    ch = [i for i in order if d.windows[i].role == "chunk"]
    pc2, _ = proto.cell_map(proto.emissions([(d.windows[i], counts[i]) for i in ch]))
    assert np.array_equal(Trellis([d.windows[i] for i in ch], D, n=n).cell_map([counts[i] for i in ch])[0], pc2)


@pytest.mark.parametrize("design", [G.shifted(7, 3, 1), G.with_extension(6, 2), G.shifted(9, 3, 0), G.mixed(6, [(0, 4), (2, 4), (3, 3)])])
def test_marginals_sum_to_one_and_match_bruteforce(design):
    _, counts = synth(design, 3, 11, shots=3)
    for D in (8, 10):
        tr = Trellis(design, D)
        mg = tr.marginals(counts, states=True)
        W = tr.joint_log_weights_bruteforce(counts)
        cell_lw = np.logaddexp.reduce(W, axis=2)
        logZ = np.logaddexp.reduce(cell_lw, axis=1)
        assert np.allclose(mg["log_evidence"], logZ - tr.R * np.log(2.0), atol=1e-9)
        post = np.exp(cell_lw - logZ[:, None])
        cells = np.arange(1 << design.n)
        for lo, bits, P in mg["groups"]:
            assert np.allclose(P.sum(axis=1), 1.0, atol=1e-12)
            ref = np.stack([post[:, ((cells >> lo) & ((1 << bits) - 1)) == v].sum(axis=1) for v in range(1 << bits)], axis=1)
            assert np.abs(P - ref).max() < 1e-9
        for p in mg["states"]:
            assert np.allclose(p.sum(axis=1), 1.0, atol=1e-12)
        assert sum(b for _, b, _ in mg["groups"]) == design.n


def test_converges_to_gauss_legendre_cell_map():
    from research.analysis.scripts.d1r_gl_check import gl_winner
    for d in (G.shifted(8, 4, 2), G.with_extension(8, 4), G.shifted(9, 3, 1)):
        cells = np.arange(1 << d.n)
        phi, counts = synth(d, 30, seed=5)
        gl = np.array([gl_winner([(w, c[t]) for w, c in zip(d.windows, counts) if c[t].sum() > 0], cells, d.n, 128) for t in range(30)])
        c, _ = Trellis(d, 16).cell_map(counts)
        assert np.mean(c == gl) >= 0.98


def test_deterministic_and_failures():
    d = G.shifted(10, 4, 1)
    _, counts = synth(d, 6, 3)
    a, b = Trellis(d, 12).cell_map(counts), Trellis(d, 12).cell_map(counts)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    with pytest.raises(ValueError):
        Trellis(G.disjoint(12, 6), 5)  # D below the least significant level's 6 bits
    with pytest.raises(ValueError):
        Trellis(d, 12).cell_map(counts[:-1])
    with pytest.raises(ValueError):
        Trellis([G.window(4, 4)], 8, n=8)  # no offset-0 window
