"""Stage 1 (D-059): Aer circuits for general windows (acceptance check 8, unit scale)."""

from __future__ import annotations

import numpy as np
import pytest

from research.overlap import geometry as G
from research.overlap.circuits import (aer_jitter_test, aer_readout_test, holm, statevector_probs, window_circuit,
                                       window_circuit_from_delta)
from research.overlap.likelihood import window_probs

pytest.importorskip("qiskit_aer")


@pytest.mark.parametrize("m", [2, 3, 4, 5, 6, 7])
def test_statevector_equals_kernel(m):
    from research.awqpe.circuits.qiskit_blocks import block_statevector_probabilities
    rng = np.random.default_rng(m)
    for k in (0, 3, 9, 17):
        for phi in list(rng.random(3)) + [0.0, 0.5]:
            w = G.window(k, m)
            ref = window_probs(phi, w)
            assert np.abs(statevector_probs(phi, w) - ref).max() < 1e-12
            delta = float(np.mod(np.ldexp(phi, k), 1.0))
            sv = block_statevector_probabilities(window_circuit_from_delta(delta, w, measure=False), m)
            assert np.abs(sv - ref).max() < 1e-12


def test_delta_form_has_identical_gate_angles():
    phi, w = 0.637281, G.window(5, 4)
    a = [inst.operation.params for inst in window_circuit(phi, w).data if inst.operation.name == "cp"]
    b = [inst.operation.params for inst in window_circuit_from_delta(np.mod(np.ldexp(phi, 5), 1.0), w).data
         if inst.operation.name == "cp"]
    assert len(a) == 4 and all(abs(x[0] - y[0]) < 1e-12 for x, y in zip(a, b))


def test_aer_noise_checks_pass_small():
    res = [aer_readout_test(0.3141, G.window(2, 3), 0.03, 4000, 11),
           aer_jitter_test(0.3141, G.window(2, 3), 0.03, 600, 12)]
    assert all(r["df"] >= 1 for r in res)
    assert not any(holm([r["p_value"] for r in res], 0.01))


def test_holm():
    assert holm([0.001, 0.02, 0.5], 0.05) == [True, True, False]
    assert holm([0.04, 0.03], 0.05) == [False, False]
