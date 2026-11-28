"""D-069 Part Q harness (DECISIONS D-069 Part Q): windowed QPE against windowless phase-estimation baselines at exactly
equal quantum cost, in the ideal analytic model. Evaluation-side code: it owns the truth (exact integer phases) and
draws outcomes; each estimator below sees measured outcomes only.

Arms, all with total cost U = 8 (2^n - 1) controlled-U applications per trial:
  WIN    windowed QPE, [4]^B chunks, 8 shots per chunk, trellis cell-MAP decoder (D = 16): the paper's base design.
  IQPE   iterative QPE with one control qubit and phase feedback (Kitaev; Griffiths-Niu semiclassical QFT; Dobsicek
         et al.), least significant bit first, 8 shots per bit at the same feedback angle, per-bit majority vote
         (exact ties broken by a fair coin).
  QPE    textbook QPE outcome distribution, 8 independent single-shot runs (equivalently 8 single-shot IQPE runs),
         estimate = most frequent n-bit outcome (ties by a fair coin among the tied outcomes). Needs n control qubits,
         or one control qubit with feed-forward.
  RPE    robust phase estimation (Kimmel, Low, Yoder 2015): one control qubit, no feedback, powers 2^k for k = 0..n-1,
         4 shots in the cosine and 4 in the sine basis per power; angle by atan2, branch chosen closest to the previous
         estimate.
Scoring: exact-numerator success, estimate == N* = floor(2^n phi + 1/2) mod 2^n (exact integers).

Width-1 probabilities (Hadamard test): P(1 | theta) = sin^2(pi theta) for control phase 2 pi theta, which is
K_2(theta - 1/2) of Eq. (1); a sine-basis shot measures theta - 1/4.
"""

from __future__ import annotations

import time

import numpy as np
import pandas as pd

from research.awqpe.sim.seeds import generator, stable_int
from research.overlap.arms import _decode, _q, cell_windows
from research.overlap.sim import Simulator, exact_deltas, P_DEFAULT


# ---------------------------------------------------------------------- estimators (outcomes only)
def majority_bit(ones: np.ndarray, S: int, coin: np.ndarray) -> np.ndarray:
    """Majority of S binary outcomes; an exact tie (S even) takes the fair coin."""
    return np.where(2 * ones > S, 1, np.where(2 * ones < S, 0, coin)).astype(np.int64)


def mode_estimate(Y: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Most frequent value per row of Y (T, R); ties broken uniformly by u (T,) in [0, 1)."""
    out = np.empty(Y.shape[0], dtype=np.int64)
    for t in range(Y.shape[0]):
        vals, cnt = np.unique(Y[t], return_counts=True)
        top = vals[cnt == cnt.max()]
        out[t] = top[min(int(u[t] * len(top)), len(top) - 1)]
    return out


def rpe_estimate(n0_cos: np.ndarray, n0_sin: np.ndarray, S: int, n: int) -> np.ndarray:
    """Robust phase estimation from per-power zero counts (T, n) in the cosine and sine bases, S shots each.
    Returns round(2^n phi_hat) mod 2^n, tracked in exact integers: phi_hat_k = (J_k + f_k) / 2^k."""
    c = 2.0 * n0_cos / S - 1.0
    s = 2.0 * n0_sin / S - 1.0
    f = np.mod(np.arctan2(s, c) / (2.0 * np.pi), 1.0)  # (T, n): estimates of frac(2^k phi)
    T = f.shape[0]
    J = [0] * T
    fk = f[:, 0]
    for k in range(1, n):
        step = np.floor(2.0 * fk - f[:, k] + 0.5).astype(np.int64)  # branch nearest to the previous estimate
        J = [2 * a + int(b) for a, b in zip(J, step)]
        fk = f[:, k]
    mod = 1 << n
    return np.array([(2 * a + int(np.floor(2.0 * b + 0.5))) % mod for a, b in zip(J, fk)], dtype=np.int64)


# ---------------------------------------------------------------------- simulation of the windowless arms
def _deltas(A, n):
    return [exact_deltas(A, k, P_DEFAULT) for k in range(n)]  # delta_k = frac(2^k phi), k = 0..n-1


def iqpe_runs(A, n: int, S: int, R: int, u, rule: str, coin) -> np.ndarray:
    """IQPE, least significant bit first, with feedback. rule 'majority': S shots per bit, majority vote; rule
    'single': one shot per bit (S = 1). u: uniforms (T, R, n, S); coin: fair bits (T, R, n). Returns (T, R) ints."""
    T = len(A)
    dl = _deltas(A, n)
    Y = [[0] * R for _ in range(T)]
    omega = np.zeros((T, R))  # feedback angle in turns: 0.0 x_{j+1} x_{j+2} ... x_n (at most n <= 53 bits: exact)
    for idx, j in enumerate(range(n, 0, -1)):  # bit x_j of phi = 0.x_1 x_2 ... uses the power 2^(j-1)
        theta = dl[j - 1][:, None] - omega
        p1 = np.sin(np.pi * theta) ** 2
        ones = (u[:, :, idx, :S] < p1[:, :, None]).sum(axis=2)
        x = majority_bit(ones, S, coin[:, :, idx]) if rule == "majority" else ones.astype(np.int64)
        omega = (omega + x / 2.0) / 2.0
        w = 1 << (n - j)
        for t in range(T):
            for r in range(R):
                Y[t][r] += int(x[t, r]) * w
    return np.array(Y, dtype=np.int64)


def simulate_iqpe(A, n, S, R, seed_parts, rule):
    T = len(A)
    u = np.stack([generator(*seed_parts, stable_int(rule), t).random((R, n, S)) for t in range(T)])
    coin = np.stack([generator(*seed_parts, stable_int(rule + "-coin"), t).integers(0, 2, (R, n)) for t in range(T)])
    return iqpe_runs(A, n, S, R, u, rule, coin)


def simulate_rpe(A, n, S, seed_parts):
    T = len(A)
    dl = np.stack(_deltas(A, n), axis=1)  # (T, n)
    p0c = np.cos(np.pi * dl) ** 2
    p0s = np.cos(np.pi * (dl - 0.25)) ** 2
    u = np.stack([generator(*seed_parts, stable_int("rpe"), t).random((2, n, S)) for t in range(T)])
    n0c = (u[:, 0] < p0c[:, :, None]).sum(axis=2)
    n0s = (u[:, 1] < p0s[:, :, None]).sum(axis=2)
    return rpe_estimate(n0c, n0s, S, n)


# ---------------------------------------------------------------------- one shard
def q_shard(cfg, cell, phases, shard_id):
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.verification.theory import safe_epsilon
    t0 = time.perf_counter()
    m, n = int(cell["m"]), int(cell["n"])
    cw = cell_windows(n, m)
    chunks, B = cw["chunks"], len(cw["chunks"])
    keys = [stable_int(f"{m}x{B}:{p}") for p in phases["phase_id"]]
    sim = Simulator(n, int(cfg["master_seed"]), keys, phases=phases["phi"].to_numpy())
    T, best, A = sim.T, sim.best(), sim.A
    S = int(cfg["shots"])
    base = [sim.prefix_counts(c, np.full(T, S, dtype=np.int64)) for c in chunks]
    U_win = int(S * _q(chunks).sum())
    if U_win != S * ((1 << n) - 1):
        raise AssertionError("windowed cost differs from S (2^n - 1)")
    out = {"shard_id": shard_id, "m": m, "n": n, "trial": np.arange(T), "phase_id": phases["phase_id"].to_numpy(),
           "stratum": phases["stratum"].to_numpy(), "best": best, "U": np.full(T, U_win)}
    tt = time.perf_counter()
    out["ok_WIN_trellis"] = _decode(chunks, base, n, int(cfg["D_decode"]), None) == best
    out["sec_WIN"] = time.perf_counter() - tt
    seed = [int(cfg["master_seed"]), stable_int("d069q"), stable_int(shard_id)]
    out["ok_IQPE_mv"] = simulate_iqpe(A, n, S, 1, seed, "majority")[:, 0] == best
    Y = simulate_iqpe(A, n, 1, S, seed, "single")
    tie = generator(*seed, stable_int("mode-tie")).random(T)
    out["ok_QPE_mode"] = mode_estimate(Y, tie) == best
    out["ok_QPE_single"] = Y[:, 0] == best  # one single-shot run: textbook QPE success probability (descriptive)
    out["ok_RPE"] = simulate_rpe(A, n, S // 2, seed) == best
    widths = [m] * B
    jr = generator(int(cfg["master_seed"]), stable_int("awqpe-jitter"), stable_int(shard_id))
    jit = [jr.random((T, c.M)) * 0.5 for c in chunks]
    for e, v in {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}.items():
        out[f"ok_WIN_faith_{e}"] = awqpe_vectorised(base, widths, v, jitter=jit)["estimate"] == best
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df
