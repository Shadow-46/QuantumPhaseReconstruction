"""Qiskit/Aer circuits for any window W = (k, m) on an exact eigenstate (Stage 1 tooling).

The circuit is the frozen research/awqpe/circuits/qiskit_blocks.py::phase_gate_block: U = P(2 pi phi) on |1>, H on m
controls, controlled U^(2^(k+p)) from control p, inverse QFT, measure. It already accepts any (k, m); this module only
adds the delta form used with exact phase reduction: U^(2^(k+p)) has eigenphase frac(2^p delta) with
delta = frac(2^k phi), so phase_gate_block(delta, 0, m) is the same circuit (identical gate angles) without forming phi.

Validation helpers (light CPU):
  aer_readout_test  Aer ReadoutError on every control vs the analytic per-bit channel (pooled chi-square, as P10b).
  aer_jitter_test   one Aer shot per Gaussian draw xi ~ N(0, sigma^2) on delta (the "fixed" jitter law), so the pooled
                    counts are an exact sample of the Gaussian mixture; pooled chi-square against the Fejer damping.
  aer_depol_fit     optional gate-level depolarising check by repetition (frozen run_aer_noise.depol_row).
  holm              Holm step-down over a family of p-values.
"""

from __future__ import annotations

import numpy as np

from research.awqpe.circuits.qiskit_blocks import block_statevector_probabilities, phase_gate_block
from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities


def window_circuit(phi: float, w, measure: bool = True):
    """Window (k, m) circuit for U = P(2 pi phi) (float64 phase)."""
    return phase_gate_block(float(phi), w.offset, w.width, measure)


def window_circuit_from_delta(delta: float, w, measure: bool = True):
    """The same circuit from delta = frac(2^k phi) (exact-reduction path): controlled angles 2 pi frac(2^p delta)."""
    qc = phase_gate_block(float(delta) % 1.0, 0, w.width, measure)
    qc.name = f"OVL_k{w.offset}_m{w.width}"
    return qc


def statevector_probs(phi: float, w) -> np.ndarray:
    return block_statevector_probabilities(window_circuit(phi, w, measure=False), w.width)


def _counts(res, width):
    out = np.zeros(1 << width, dtype=np.int64)
    for key, c in res.items():
        out[int(key.replace(" ", ""), 2)] += c
    return out


def aer_readout_test(phi: float, w, p: float, shots: int, seed: int) -> dict:
    """Frozen P10b readout_row on window w, then the pooled chi-square of the Aer counts against apply_readout."""
    from research.awqpe.run_aer_noise import readout_row
    from research.awqpe.run_qiskit_validation import chisq_pooled
    obs, ref = readout_row(float(phi), w.offset, w.width, float(p), int(shots), int(seed))
    pv, df = chisq_pooled(obs, ref)
    return {"test": "readout", "offset": w.offset, "width": w.width, "param": p, "shots": int(obs.sum()), "p_value": pv,
            "df": df, "tv": 0.5 * float(np.abs(obs / obs.sum() - ref).sum())}


def aer_jitter_test(phi: float, w, sigma: float, draws: int, seed: int) -> dict:
    """One shot per jitter draw (an exact sample of the Gaussian mixture), pooled chi-square against the analytic law."""
    from qiskit import transpile
    from qiskit_aer import AerSimulator

    from research.awqpe.run_qiskit_validation import chisq_pooled
    rng = np.random.default_rng(seed)
    delta = float(np.mod(np.ldexp(phi, w.offset), 1.0))
    sim = AerSimulator(seed_simulator=int(seed))
    circs = [window_circuit_from_delta((delta + xi) % 1.0, w) for xi in rng.normal(0.0, sigma, int(draws))]
    res = sim.run(transpile(circs, sim, optimization_level=0), shots=1).result()
    obs = np.zeros(w.M, dtype=np.int64)
    for i in range(len(circs)):
        obs += _counts(res.get_counts(i), w.width)
    ref = noisy_block_probabilities(phi, w.offset, w.width, NoiseSpec(jitter_sigma=sigma, jitter_mode="fixed"))
    pv, df = chisq_pooled(obs, ref)
    return {"test": "jitter", "offset": w.offset, "width": w.width, "param": sigma, "shots": int(obs.sum()), "p_value": pv,
            "df": df, "tv": 0.5 * float(np.abs(obs / obs.sum() - ref).sum())}


def aer_depol_fit(phi: float, w, p_g: float) -> dict:
    """Optional: gate-level depolarising noise by repetition (2^(k+p) labelled CP gates); fitted global lambda."""
    from research.awqpe.run_aer_noise import depol_row
    _, _, lam, fit_tv, raw_tv = depol_row(float(phi), w.offset, w.width, float(p_g))
    return {"test": "depol", "offset": w.offset, "width": w.width, "param": p_g, "q": w.u_queries_per_shot,
            "lambda_hat": lam, "fit_tv": fit_tv, "noise_tv": raw_tv}


def holm(pvalues, alpha: float = 0.01) -> list[bool]:
    """Holm step-down: True where the null is rejected at family-wise level alpha."""
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    reject = np.zeros(len(p), dtype=bool)
    for rank, i in enumerate(order):
        if p[i] <= alpha / (len(p) - rank):
            reject[i] = True
        else:
            break
    return reject.tolist()
