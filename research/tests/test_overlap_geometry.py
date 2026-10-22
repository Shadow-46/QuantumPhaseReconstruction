"""Stage 1 (D-059): overlap geometry and per-window likelihood tables."""

from __future__ import annotations

import numpy as np
import pytest

from research.analysis.prototypes.trellis_decoder import _log_table as proto_table
from research.awqpe.blocks.geometry import BlockSpec
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities
from research.overlap import geometry as G
from research.overlap.likelihood import LOG_FLOOR, log_table, probs_from_delta, window_probs


def test_disjoint_matches_awqpe_partition():
    d = G.disjoint(12, 4, shots=8)
    assert [(w.offset, w.width) for w in d.windows] == [(0, 4), (4, 4), (8, 4)]
    assert d.overlaps() == [0, 0]
    assert d.u_queries() == 8 * sum((1 << k) * 15 for k in (0, 4, 8))
    assert d.boundaries() == [4, 8]


@pytest.mark.parametrize("m", [2, 3, 4, 5, 6])
def test_shifted_overlaps_and_cost(m):
    for t in range(m):
        n = m + 3 * (m - t)
        d = G.shifted(n, m, t, shots=2)
        assert all(x == t for x in d.overlaps())
        assert d.offsets() == sorted({w.offset for w in d.windows}, reverse=True)
        assert d.u_queries() == 2 * sum(w.u_queries_per_shot for w in d.windows)


def test_extension_design():
    d = G.with_extension(16, 4, chunk_shots=8, ext_shots=4)
    ext = [w for w in d.windows if w.role == "ext"]
    assert [(w.offset, w.width) for w in ext] == [(0, 5), (4, 5), (8, 5)]
    assert d.max_width() == 5
    assert d.shots == tuple(8 if w.role == "chunk" else 4 for w in d.windows)
    d7 = G.with_extension(12, 6)
    assert d7.max_width() == 7  # O-ext on m = 6
    assert [w.offset for w in d.windows] == sorted(w.offset for w in d.windows)


def test_validation_failures():
    with pytest.raises(ValueError):
        G.mixed(8, [(0, 4)])  # bits 4..7 uncovered
    with pytest.raises(ValueError):
        G.mixed(41, [(k, 4) for k in range(0, 41, 4)])  # n > 40
    with pytest.raises(ValueError):
        G.mixed(8, [(0, 8)])  # width 8 > 7
    with pytest.raises(ValueError):
        G.mixed(8, [(0, 4), (4, 4), (4, 4)])  # duplicate
    with pytest.raises(ValueError):
        G.shifted(11, 4, 2)  # (n - m) = 7 not a multiple of m - t = 2
    with pytest.raises(ValueError):
        G.Design(8, (BlockSpec(0, 4), BlockSpec(4, 4)), (1,))  # shots length


def test_mixed_sorted_and_keys():
    d = G.mixed(8, [(4, 4), (0, 5, "ext"), (0, 4)], shots=[1, 2, 3])
    assert [(w.offset, w.width) for w in d.windows] == [(0, 4), (0, 5), (4, 4)]
    assert d.shots == (3, 2, 1)
    assert d.windows[1].key == (0, 5)


@pytest.mark.parametrize("m", [2, 3, 4, 5, 6, 7])
def test_window_probs_and_delta_path(m):
    rng = np.random.default_rng(m)
    phi = rng.random(200)
    for k in (0, 3, 11):
        w = G.window(k, m)
        p = window_probs(phi, w)
        assert np.allclose(p.sum(axis=1), 1.0)
        assert np.array_equal(p, block_probabilities(phi, k, m))
        delta = np.mod(np.ldexp(phi, k), 1.0)
        assert np.array_equal(probs_from_delta(delta, w), p)
        nz = NoiseSpec(depol_gamma=1e-4, readout_p01=0.02, readout_p10=0.03, jitter_sigma=0.01)
        assert np.allclose(probs_from_delta(delta, w, nz), noisy_block_probabilities(phi, k, m, nz), atol=1e-15)


def test_log_table_reproduces_prototype_bitwise():
    n = 12
    for D in (8, 12):
        for level in (1, 2, 3):
            k = n - 4 * level
            for width in (4, 5):
                assert np.array_equal(log_table(G.window(k, width), D, n), proto_table(n, D, level, width))


def test_log_table_cached_readonly_and_floored():
    w = G.window(2, 3)
    t = log_table(w, 8, 10)
    assert t is log_table(w, 8, 10) and t.shape == (256, 8) and not t.flags.writeable
    assert t.min() >= np.log(LOG_FLOOR)
    tn = log_table(w, 8, 10, NoiseSpec(readout_p01=0.05, readout_p10=0.05))
    assert not np.array_equal(t, tn)
    assert log_table(w, 8, 10, NoiseSpec()) is t  # ideal spec == no noise
