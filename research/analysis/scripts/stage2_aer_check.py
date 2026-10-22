"""Stage 2 Aer check (DECISIONS D-060, n <= 12). DEV ONLY; validation of the analytic noise laws on overlap windows.

1. Per-window distributions for chunk (k, m), O-ext (k, m+1) and shifted (k+1, m) windows, m = 2..6:
   readout (p = 1%, 3%; 4,000 shots) and fixed jitter (sigma = 0.01, 0.02; 1,500 one-shot draws) chi-square tests,
   Holm over the whole family at alpha = 0.01.
2. Gate-level depolarising noise by repetition (p_g = 0.002 per controlled-U, two-qubit channel): fitted global
   lambda per window, the implied per-query gamma = -ln(1 - lambda)/q, its spread across windows, and the TV of the
   best global fit (descriptive).
3. End to end, n = 8, m = 4, readout 3%: EXT (8 chunk + 4 O-ext shots) and SHOTS-RR (to U >= U(EXT)); counts sampled
   through Aer versus sampled from the analytic distribution with an independent seed, both decoded by the noise-aware
   trellis (D = 16); success difference with a phase-cluster bootstrap CI.

    python -m research.analysis.scripts.stage2_aer_check
"""

from __future__ import annotations

import json
import time
from datetime import date
from pathlib import Path

import numpy as np

from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities
from research.awqpe.sim.seeds import generator, stable_int
from research.overlap import geometry as G
from research.overlap.circuits import aer_depol_fit, aer_jitter_test, aer_readout_test, holm, window_circuit

REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO / "research" / "overlap" / "configs" / "stage2_dev.yaml"
OUT = REPO / "research" / "analysis" / "tables" / "overlap_stage2_aer_DEV.json"
POOL_SEED = 20261023  # the Stage 2 development pool (D-060)


def _seed(*parts):
    return int(generator(POOL_SEED, *[stable_int(str(p)) for p in parts]).integers(0, 2**31))


def window_tests():
    rng = np.random.default_rng(_seed("aer-phases"))
    tests = []
    for m in range(2, 7):
        for role, w in [("chunk", G.window(2, m)), ("ext", G.window(2, m + 1, "ext")), ("shifted", G.window(3, m, "bridge"))]:
            phi = float(rng.random())
            for p in (0.01, 0.03):
                tests.append(aer_readout_test(phi, w, p, 4000, _seed("ro", m, role, p)) | {"role": role, "m": m})
            if w.width <= 6:
                for s in (0.01, 0.02):
                    tests.append(aer_jitter_test(phi, w, s, 1500, _seed("jit", m, role, s)) | {"role": role, "m": m})
    rej = holm([t["p_value"] for t in tests], 0.01)
    for t, r in zip(tests, rej):
        t["holm_reject_0.01"] = r
    return tests


def depol_fits():
    out = []
    for m in range(2, 7):
        for role, w in [("chunk", G.window(0, m)), ("ext", G.window(0, m + 1, "ext")), ("shifted", G.window(1, m, "bridge"))]:
            if w.u_queries_per_shot > 130:  # density-matrix repetition cost
                continue
            r = aer_depol_fit(0.15707963267948966, w, 0.002)
            lam = r["lambda_hat"]
            r["gamma_hat"] = float(-np.log1p(-lam) / w.u_queries_per_shot) if lam < 1 else None
            out.append(r | {"role": role, "m": m})
    g = np.array([r["gamma_hat"] for r in out if r["gamma_hat"]])
    return out, {"windows": len(out), "gamma_mean": float(g.mean()), "gamma_cv": float(g.std() / g.mean()),
                 "max_fit_tv": max(r["fit_tv"] for r in out)}


def end_to_end():
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, ReadoutError

    from research.analysis.scripts.summarize_stage2 import boot
    from research.overlap.sim import exact_best, fresh_phase_pool, to_exact
    from research.overlap.trellis import Trellis
    p = 0.03
    nz = NoiseSpec(readout_p01=p, readout_p10=p)
    tab = fresh_phase_pool([4, 4], 100, POOL_SEED, own_config=CONFIG)
    phi, strata = tab.phi.to_numpy(), tab.stratum.to_numpy()
    T = len(phi)
    chunks, ext = [G.window(0, 4), G.window(4, 4)], [G.window(0, 5, "ext")]
    cost = lambda S, ws: sum(s * w.u_queries_per_shot for s, w in zip(S, ws))  # noqa: E731
    U_ext = cost([8, 8], chunks) + cost([4], ext)
    S_rr, step = [8, 8], 0
    while cost(S_rr, chunks) < U_ext:
        S_rr[step % 2] += 4
        step += 1
    arms = {"EXT": (chunks + ext, [8, 8, 4]), "SHOTS-RR": (chunks, list(S_rr))}
    nm = NoiseModel()
    nm.add_all_qubit_readout_error(ReadoutError([[1 - p, p], [p, 1 - p]]))
    sim = AerSimulator(noise_model=nm, seed_simulator=_seed("e2e-aer"))
    rng = np.random.default_rng(_seed("e2e-kernel"))
    best = exact_best(to_exact(phi), 8)
    out = {"arms": {}, "U_EXT": U_ext, "U_RR": cost(S_rr, chunks), "trials": T, "readout": p}
    for name, (wins, shots) in arms.items():
        aer_counts, ker_counts = [], []
        for w, S in zip(wins, shots):
            circs = [window_circuit(float(x), w) for x in phi]
            res = sim.run(transpile(circs, sim, optimization_level=0), shots=S).result()
            ac = np.zeros((T, w.M), dtype=np.int64)
            for t in range(T):
                for key, c in res.get_counts(t).items():
                    ac[t, int(key.replace(" ", ""), 2)] += c
            aer_counts.append(ac)
            P = noisy_block_probabilities(phi, w.offset, w.width, nz)
            ker_counts.append(np.stack([rng.multinomial(S, P[t] / P[t].sum()) for t in range(T)]))
        tr = Trellis(wins, 16, nz, n=8)
        a = tr.cell_map(aer_counts)[0] == best
        k = tr.cell_map(ker_counts)[0] == best
        out["arms"][name] = {"aer_success": float(a.mean()), "kernel_success": float(k.mean()),
                             "aer_minus_kernel": boot(a.astype(float) - k.astype(float), strata)}
    return out


def main():
    t0 = time.time()
    tests = window_tests()
    depol, depol_summary = depol_fits()
    e2e = end_to_end()
    out = {"label": "DEV ONLY; Stage 2 Aer check (D-060)", "date": date.today().isoformat(), "window_tests": tests,
           "window_tests_family": len(tests), "window_tests_rejected_holm_0.01": int(sum(t["holm_reject_0.01"] for t in tests)),
           "min_raw_p": float(min(t["p_value"] for t in tests)), "depol": depol, "depol_summary": depol_summary,
           "end_to_end": e2e, "seconds": round(time.time() - t0, 1)}
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    print(json.dumps({k: out[k] for k in ("window_tests_family", "window_tests_rejected_holm_0.01", "min_raw_p", "depol_summary", "seconds")}))
    print(json.dumps(e2e["arms"], indent=1))


if __name__ == "__main__":
    main()
