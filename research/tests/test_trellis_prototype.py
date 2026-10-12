"""Exploratory trellis prototype (DECISIONS D-056): chain identities, DP = brute force on the truncated model,
convergence towards exact-model cell-MAP, determinism and failure handling. Small instances only."""

from __future__ import annotations

import numpy as np
import pytest

from research.analysis.prototypes.trellis_decoder import ChainDecoder, _log_table
from research.awqpe.blocks.geometry import extension_block, partition_blocks
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.kernel import block_probabilities

EDGES = lambda n: [0.0, 1 - 2.0 ** -(n + 1) + 1e-13, 2.0 ** -(n + 1) - 1e-13, 2.0 ** -(n + 1) + 1e-13, 0.5, 1 - 1e-15]  # noqa: E731


def synth(n, T, seed, shots=8, ext=4):
    rng = np.random.default_rng(seed)
    ch = partition_blocks([4] * (n // 4))
    specs = ch + [extension_block(c, 1) for c in ch[:-1]]
    phi = rng.random(T)
    e = EDGES(n)
    phi[: min(T, len(e))] = e[: min(T, len(e))]
    blocks = [(s, np.stack([rng.multinomial(shots if s.width == 4 else ext, p / p.sum())
                            for p in block_probabilities(phi, s.offset, s.width)])) for s in specs]
    return phi, blocks


@pytest.mark.parametrize("n", [8, 12, 16, 32])
def test_chain_identities(n):
    rng = np.random.default_rng(n)
    phi = np.concatenate([rng.random(20000), EDGES(n)])
    psi = np.mod(phi + 2.0 ** -(n + 1), 1.0)
    c = np.floor(psi * 2**n).astype(np.int64) % (1 << n)
    v = psi * 2**n - np.floor(psi * 2**n)
    assert np.array_equal(c, best_nbit_integer(phi, n))
    for a in range(4, n + 1, 4):
        r = ((c % (1 << a)) + v) / 2.0**a
        d = np.mod(r - 2.0 ** -(a + 1) - np.mod(2.0 ** (n - a) * phi, 1.0) + 0.5, 1.0) - 0.5
        # float64 resolution of frac(2^k phi) is about 2^(k-52); at n=32, k=28 this is ~6e-8 (not an identity error)
        assert np.abs(d).max() < max(1e-12, 2.0 ** (n - a - 50))
        if a + 4 <= n:
            # float64 identity (the integer state transition is tested exactly below)
            assert np.abs(((c % (1 << (a + 4))) + v) / 2.0 ** (a + 4) - (((c >> a) & 15) + r) / 16).max() < 1e-12


@pytest.mark.parametrize("D", [8, 12, 16])
def test_quantised_transition_is_exact(D):
    rng = np.random.default_rng(D)
    r = rng.random(50000)
    d = rng.integers(0, 16, 50000)
    s = np.floor(r * 2**D).astype(np.int64)
    assert np.array_equal(np.floor((d + r) / 16 * 2**D).astype(np.int64), (d << (D - 4)) + (s >> 4))


@pytest.mark.parametrize("n,D,T", [(8, 8, 30), (8, 12, 30), (8, 16, 10), (12, 8, 30), (12, 12, 20), (16, 8, 4)])
def test_dp_equals_bruteforce_on_truncated_model(n, D, T):
    _, blocks = synth(n, T, seed=n * 100 + D)
    blocks[-1] = (blocks[-1][0], np.zeros_like(blocks[-1][1]))  # a zero-count block
    dec = ChainDecoder(n, D)
    E = dec.emissions(blocks)
    c, val = dec.cell_map(E)
    bf = dec.log_mass_bruteforce(E)
    assert np.abs(val - bf.max(axis=1)).max() < 1e-9
    top2 = np.sort(bf, axis=1)[:, -2:]
    clear = (top2[:, 1] - top2[:, 0]) > 1e-9
    assert np.array_equal(c[clear], bf.argmax(axis=1)[clear])


def test_converges_to_exact_model_cell_map():
    from research.analysis.scripts.d1r_gl_check import gl_winner
    n, T = 8, 120
    phi, blocks = synth(n, T, seed=5, shots=6, ext=3)
    cells = np.arange(1 << n)
    gl = np.array([gl_winner([(s, cnt[t]) for s, cnt in blocks if cnt[t].sum() > 0], cells, n, 128) for t in range(T)])
    c, _ = ChainDecoder(n, 16).cell_map(ChainDecoder(n, 16).emissions(blocks))
    assert np.mean(c == gl) >= 0.99


def test_deterministic_and_cached():
    _, blocks = synth(12, 10, seed=3)
    dec = ChainDecoder(12, 12)
    a = dec.cell_map(dec.emissions(blocks))
    b = dec.cell_map(dec.emissions(blocks))
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert _log_table(12, 12, 1, 4) is _log_table(12, 12, 1, 4)


def test_failure_handling():
    with pytest.raises(ValueError):
        ChainDecoder(10, 8)
    with pytest.raises(ValueError):
        ChainDecoder(12, 10)
    dec = ChainDecoder(12, 8)
    with pytest.raises(ValueError):
        dec.level_of(2)
    spec = partition_blocks([4, 4, 4])[0]
    with pytest.raises(ValueError):
        dec.emissions([(spec, np.zeros((3, 8)))])
