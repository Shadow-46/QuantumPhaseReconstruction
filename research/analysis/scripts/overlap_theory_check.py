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

from research.awqpe.model.kernel import block_probabilities
from research.awqpe.model.noise import NoiseSpec
from research.overlap.chernoff import boundary_table, boundary_windows, chernoff, q_cost  # noqa: F401
from research.overlap.sim import window_readings
from research.overlap.stitch import round_half_up, stitch


# ---------------------------------------------------------------- 1. carry-aware stitching
# round_half_up and stitch now live in research/overlap/stitch.py, window_readings in research/overlap/sim.py (Stage 1, D-059).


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
# chernoff, boundary_windows, q_cost and boundary_table now live in research/overlap/chernoff.py (Stage 1, D-059).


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
