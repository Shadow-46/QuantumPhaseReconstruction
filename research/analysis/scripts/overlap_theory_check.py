"""Stage-0 numerical checks for docs/OVERLAP_THEORY.md (model analysis only; no experiment data).

1. Carry lemma for t-bit overlapping windows: in the infinite-shot limit (each window reports its exact
   rounding u_i = round(2^(k_i+m) phi) mod 2^m), the carry-aware stitching rule reconstructs
   N* = round(2^n phi) mod 2^n exactly when t >= 1, and fails only on rounding ties when t = 0.
2. Boundary trade-off: per-shot Chernoff information C(W) and its value per U-query rho(W) = C / q(W) for
   separating the two digit hypotheses phi and phi + 2^-K at a boundary with K bits above it, for the chunk
   window, the extension window (O-ext) and t-bit shifted windows, ideal and under analytic noise.
3. Monte Carlo check that the optimal binary test's error decays with exponent C (Chernoff).

Usage: python -m research.analysis.scripts.overlap_theory_check [--out research/analysis/tables/overlap_theory_checks_STAGE0.json]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from research.awqpe.model.kernel import block_probabilities
from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities


# ---------------------------------------------------------------- 1. carry-aware stitching
def round_half_up(x):
    return np.floor(np.asarray(x) + 0.5).astype(np.int64)


def window_readings(phi, offsets, m):
    """Infinite-shot reading of each window: the exact rounding round(2^(k+m) phi) mod 2^m."""
    return [round_half_up(np.ldexp(phi, k + m)) % (1 << m) for k in offsets]


def stitch(readings, offsets, m, n):
    """Carry-aware stitching from the least significant window upward.

    Window i reads u_i ~ floor(N / 2^s_i) + c_i (mod 2^m), with s_i = n - k_i - m bits of N below it and
    carry c_i = [N mod 2^s_i >= 2^(s_i - 1)] from rounding. When the known lower part is exactly 10...0 the
    carry is ambiguous (a rounding tie): with t >= 1 shared bits the window's own low t bits select the
    consistent carry; with t = 0 there is nothing to check and round-half-up (c = 1) is assumed.
    Returns (N_hat, n_inconsistent) where n_inconsistent counts windows whose shared bits matched no carry.
    """
    T = readings[0].shape[0]
    N = readings[-1].astype(np.int64)          # lowest window gives N mod 2^m directly (s = 0)
    known = m                                   # number of low bits of N fixed so far
    bad = np.zeros(T, dtype=np.int64)
    for i in range(len(offsets) - 2, -1, -1):
        s = n - offsets[i] - m
        t = known - s                           # bits shared with what is already known
        low = N & ((1 << s) - 1) if s > 0 else np.zeros(T, dtype=np.int64)
        half = (1 << (s - 1)) if s > 0 else 0
        c_det = (low > half).astype(np.int64) if s > 0 else np.zeros(T, dtype=np.int64)
        tie = (low == half) if s > 0 else np.zeros(T, dtype=bool)
        u = readings[i].astype(np.int64)
        shared_known = (N >> s) & ((1 << t) - 1) if t > 0 else np.zeros(T, dtype=np.int64)
        if t > 0:
            ok0 = ((u - 0) & ((1 << t) - 1)) == shared_known
            ok1 = ((u - 1) & ((1 << t) - 1)) == shared_known
            c = np.where(tie, np.where(ok1 & ~ok0, 1, np.where(ok0 & ~ok1, 0, 1)), c_det)
            consistent = np.where(c == 1, ok1, ok0)
            bad += (~consistent).astype(np.int64)
        else:
            c = np.where(tie, 1, c_det)
        upper = (u - c) & ((1 << m) - 1)        # floor(N / 2^s) mod 2^m
        N = (N & ((1 << (s + t)) - 1)) | ((upper >> t) << (s + t))
        known = s + m
    return N & ((1 << n) - 1), bad


def check_stitching(m, t, B, n_phase, rng):
    step = m - t
    offsets = [i * step for i in range(B)]
    n = offsets[-1] + m
    phi = rng.random(n_phase)
    N_true = round_half_up(np.ldexp(phi, n)) % (1 << n)
    N_hat, bad = stitch(window_readings(phi, offsets, m), offsets, m, n)
    fail = N_hat != N_true
    # exact ties: some boundary whose lower part of N is exactly 10...0 (measure of the failure set for t = 0)
    tie_any = np.zeros(n_phase, dtype=bool)
    for i in range(B - 1):
        s = n - offsets[i] - m
        if s > 0:
            tie_any |= (N_true & ((1 << s) - 1)) == (1 << (s - 1))
    return {"m": m, "t": t, "windows": B, "n": n, "phases": n_phase, "fail_rate": float(fail.mean()),
            "inconsistent_windows": int(bad.sum()), "tie_rate": float(tie_any.mean()),
            "fail_subset_of_ties": bool(np.all(tie_any[fail])) if fail.any() else True}


# ---------------------------------------------------------------- 2. Chernoff information per U-query
def chernoff(p, q):
    """C(P, Q) = -min_{s in [0,1]} log sum p^s q^(1-s); returns (C, s*, Bhattacharyya at s = 1/2)."""
    mask = (p > 0) & (q > 0)
    if not np.any(mask):
        return float("inf"), 0.5, float("inf")

    def f(s):
        return float(np.log(np.sum(p[mask] ** s * q[mask] ** (1 - s))))

    res = minimize_scalar(f, bounds=(0.0, 1.0), method="bounded", options={"xatol": 1e-10})
    return -res.fun, float(res.x), -f(0.5)


def boundary_windows(m, K):
    """Windows that can separate phi from phi + 2^-K at a boundary with K bits above it (window offset k < K).
    Windows at offset >= K alias the two hypotheses and carry zero information about this decision."""
    win = [("chunk", K - m, m), ("O-ext (+1 qubit)", K - m, m + 1)]
    for t in range(1, m):
        win.append((f"shifted, t={t}", K - m + t, m))
    return win


def q_cost(k, w):
    return (1 << k) * ((1 << w) - 1)


def boundary_table(m, K, e_values, noise=None):
    rows = []
    for e in e_values:
        # lower fraction r = frac(2^K phi) = 1/2 + e, upper digit 5 (any digit is equivalent by periodicity)
        phi = (5 + 0.5 + e) / (1 << K)
        phi2 = phi + 1.0 / (1 << K)
        base = None
        for name, k, w in boundary_windows(m, K):
            if noise is None:
                p, q = block_probabilities(phi, k, w), block_probabilities(phi2, k, w)
            else:
                p, q = noisy_block_probabilities(phi, k, w, noise), noisy_block_probabilities(phi2, k, w, noise)
            C, s_opt, Bh = chernoff(np.asarray(p, float), np.asarray(q, float))
            cost = q_cost(k, w)
            rho = C / cost
            if name == "chunk":
                base = rho
            rows.append({"m": m, "K": K, "e": e, "window": name, "offset": k, "width": w, "U_per_shot": cost,
                         "chernoff": C, "s_opt": s_opt, "bhattacharyya": Bh, "rho": rho,
                         "rho_vs_chunk": (rho / base) if base and np.isfinite(base) and base > 0 else None})
    return rows


# ---------------------------------------------------------------- 3. Monte Carlo of the optimal binary test
def mc_binary_test(p, q, S_values, trials, rng):
    """Equal-prior likelihood-ratio test on S i.i.d. shots; returns error rates per S."""
    lr = np.log(np.clip(p, 1e-300, None)) - np.log(np.clip(q, 1e-300, None))
    out = []
    for S in S_values:
        x = rng.choice(len(p), size=(trials, S), p=p)
        y = rng.choice(len(q), size=(trials, S), p=q)
        e1 = np.mean(lr[x].sum(1) < 0) + 0.5 * np.mean(lr[x].sum(1) == 0)
        e2 = np.mean(lr[y].sum(1) > 0) + 0.5 * np.mean(lr[y].sum(1) == 0)
        out.append({"S": S, "error": 0.5 * (e1 + e2)})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="research/analysis/tables/overlap_theory_checks_STAGE0.json")
    args = ap.parse_args(argv)
    rng = np.random.default_rng(20261019)

    stitching = []
    for m in (2, 3, 4, 5, 6):
        for t in range(0, m):
            B = max(3, min(6, 18 // max(m - t, 1)))
            stitching.append(check_stitching(m, t, B, 200_000, rng))

    e_vals = [0.0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.45]
    ideal = [r for m in (2, 3, 4, 5, 6) for r in boundary_table(m, 12, e_vals)]
    noises = {
        "depol_gamma_1e-5": NoiseSpec(depol_gamma=1e-5),
        "jitter_0.02": NoiseSpec(jitter_sigma=0.02),
        "readout_0.03": NoiseSpec(readout_p01=0.03, readout_p10=0.03),
    }
    noisy = {name: [r for m in (3, 4, 5) for r in boundary_table(m, 12, [0.0, 0.05, 0.2], nz)] for name, nz in noises.items()}

    mc = []
    for m, e in ((4, 0.05), (4, 0.2), (3, 0.1)):
        K = 12
        phi = (5.5 + e) / (1 << K)
        for name, k, w in boundary_windows(m, K)[:2]:
            p = block_probabilities(phi, k, w)
            q = block_probabilities(phi + 1.0 / (1 << K), k, w)
            C, _, _ = chernoff(p, q)
            res = mc_binary_test(p, q, [2, 4, 8, 16, 32], 200_000, rng)
            Ss = np.array([r["S"] for r in res], float)
            errs = np.array([max(r["error"], 1e-7) for r in res])
            slope = float(-np.polyfit(Ss[-3:], np.log(errs[-3:]), 1)[0])
            mc.append({"m": m, "e": e, "window": name, "chernoff": C, "mc_slope_last3": slope, "errors": res})

    out = {"label": "STAGE-0 MODEL CHECKS (no experiment data)", "design": "docs/OVERLAP_THEORY.md",
           "stitching": stitching, "boundary_ideal": ideal, "boundary_noisy": noisy, "chernoff_mc": mc}
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({"stitching": [(s["m"], s["t"], round(s["fail_rate"], 5), round(s["tie_rate"], 5), s["fail_subset_of_ties"]) for s in stitching]}))
    for r in ideal:
        if r["e"] in (0.0, 0.05, 0.2):
            print(r["m"], r["e"], f'{r["window"]:<18}', "C=%.4g" % r["chernoff"], "rho/chunk=%s" % (None if r["rho_vs_chunk"] is None else round(r["rho_vs_chunk"], 3)))
    for r in mc:
        print("MC", r["m"], r["e"], r["window"], "C=%.4f" % r["chernoff"], "slope=%.4f" % r["mc_slope_last3"])


if __name__ == "__main__":
    main()
