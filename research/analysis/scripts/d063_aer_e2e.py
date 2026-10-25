"""D-063 Aer end-to-end validation (VALID class, dev split; DECISIONS D-063). Not a confirmatory test.

For n = 16 and 24 ([4]^B), 100 phases per stratum from the D-063 Aer pool, and two noise laws:
  readout 3%  (Aer ReadoutError on every measured qubit, one circuit per window with S shots);
  jitter 0.02 (one Aer shot per Gaussian draw xi on delta = frac(2^k phi), the "fixed" law),
the EXT arm (8 shots per chunk + one 4-shot O-ext batch per boundary) and the RR arm (chunk batches to the first
U >= U(EXT)) are sampled twice: through Aer circuits built from the exact window phase (window_circuit_from_delta) and
from the analytic noisy kernel with an independent seed. Both are decoded by the noise-aware trellis (D = 16); the
success difference is reported with an equal-weight cluster bootstrap interval. Gate-level depolarising noise is not
run: by repetition it needs about 2^(k+m) noisy gates per window (infeasible beyond n of about 10).

    python -m research.analysis.scripts.d063_aer_e2e
"""

from __future__ import annotations

import json
import time
from datetime import date
from pathlib import Path

import numpy as np
import yaml

from research.awqpe.model.noise import NoiseSpec, noisy_block_probabilities
from research.awqpe.sim.seeds import generator, stable_int

REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO / "research" / "overlap" / "configs" / "d063_test.yaml"
OUT = REPO / "research" / "analysis" / "tables" / "d063_aer_VALID.json"
NS = (16, 24)
PER_STRATUM = 100
LAWS = {"readout_3": NoiseSpec(readout_p01=0.03, readout_p10=0.03), "jitter_02": NoiseSpec(jitter_sigma=0.02, jitter_mode="fixed")}


def _seed(base, *parts):
    return int(generator(int(base), *[stable_int(str(p)) for p in parts]).integers(0, 2**31))


def _aer_counts(sim_aer, deltas, w, S, law, nz, seed):
    """Aer counts (T, 2^m) for window w with S shots per trial under one noise law."""
    from qiskit import transpile

    from research.overlap.circuits import window_circuit_from_delta
    T = len(deltas)
    out = np.zeros((T, w.M), dtype=np.int64)
    if law == "readout_3":
        circs = [window_circuit_from_delta(float(d), w) for d in deltas]
        res = sim_aer.run(transpile(circs, sim_aer, optimization_level=0), shots=int(S), seed_simulator=seed).result()
        for t in range(T):
            for key, c in res.get_counts(t).items():
                out[t, int(key.replace(" ", ""), 2)] += c
        return out
    rng = np.random.default_rng(seed)
    xi = rng.normal(0.0, nz.jitter_sigma, (T, int(S)))
    circs = [window_circuit_from_delta(float((deltas[t] + xi[t, s]) % 1.0), w) for t in range(T) for s in range(int(S))]
    res = sim_aer.run(transpile(circs, sim_aer, optimization_level=0), shots=1, seed_simulator=seed).result()
    for i in range(len(circs)):
        for key, c in res.get_counts(i).items():
            out[i // int(S), int(key.replace(" ", ""), 2)] += c
    return out


def run_cell(cfg, n, law):
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, ReadoutError

    from research.analysis.scripts.summarize_stage2 import boot
    from research.overlap.arms import _q, cell_windows, rr_path
    from research.overlap.d063 import d063_phase_pool
    from research.overlap.sim import Simulator, match_brackets
    from research.overlap.trellis import Trellis
    nz = LAWS[law]
    base_seed = int(cfg["aer_master_seed"])
    cw = cell_windows(n, 4)
    chunks, ext = cw["chunks"], cw["ext"]
    B = len(chunks)
    tab = d063_phase_pool([4] * B, PER_STRATUM, base_seed, cfg["strata"], split="dev", own_config=CONFIG)
    keys = [stable_int(f"4x{B}:{p}") for p in tab.phase_id]
    sim = Simulator(n, base_seed, keys, phases=tab.phi.to_numpy())  # evaluator side: exact deltas and N*
    best, strata, T = sim.best(), tab.stratum.to_numpy(), len(tab)
    U_ext = int(8 * _q(chunks).sum() + 4 * _q(ext).sum())
    P, Up = rr_path(chunks, 8, np.full(T, U_ext), 4)
    _, up = match_brackets(Up, np.full(T, U_ext))
    S_rr = P[up[0], 0]  # the round-robin path is shared by every trial
    arms = {"EXT": (chunks + ext, [8] * B + [4] * len(ext)), "RR": (chunks, [int(s) for s in S_rr])}
    if law == "readout_3":
        nm = NoiseModel()
        nm.add_all_qubit_readout_error(ReadoutError([[1 - nz.readout_p01, nz.readout_p01], [nz.readout_p10, 1 - nz.readout_p10]]))
        sim_aer = AerSimulator(noise_model=nm)
    else:
        sim_aer = AerSimulator()
    krng = np.random.default_rng(_seed(base_seed, "kernel", n, law))
    out = {"n": n, "law": law, "trials": T, "U_EXT": U_ext, "U_RR": int(Up[up[0], 0]), "arms": {}}
    for arm, (wins, shots) in arms.items():
        aer_c, ker_c = [], []
        for w, S in zip(wins, shots):
            d = sim.deltas(w.offset)
            aer_c.append(_aer_counts(sim_aer, d, w, S, law, nz, _seed(base_seed, "aer", n, law, arm, w.offset, w.width)))
            Pk = np.stack([noisy_block_probabilities(float(x), 0, w.width, nz) for x in d])
            ker_c.append(np.stack([krng.multinomial(int(S), p / p.sum()) for p in Pk]))
        tr = Trellis(wins, 16, nz, n=n)
        a = tr.cell_map(aer_c)[0] == best
        k = tr.cell_map(ker_c)[0] == best
        out["arms"][arm] = {"shots": shots, "aer_success": float(a.mean()), "kernel_success": float(k.mean()),
                            "aer_minus_kernel": boot(a.astype(float) - k.astype(float), strata)}
    return out


def main():
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    t0 = time.time()
    cells = []
    for n in NS:
        for law in LAWS:
            c0 = time.time()
            cells.append(run_cell(cfg, n, law) | {"seconds": round(time.time() - c0, 1)})
            r = cells[-1]
            print(f"n={n} {law}: " + "; ".join(f"{a} aer {v['aer_success']:.3f} kernel {v['kernel_success']:.3f} "
                                              f"diff {v['aer_minus_kernel']['est_pts']:+.2f} {np.round(v['aer_minus_kernel']['ci95_pts'], 2)}"
                                              for a, v in r["arms"].items()), flush=True)
    out = {"label": "VALIDATION (D-063 Aer end to end; dev split; descriptive)", "design": "docs/DECISIONS.md D-063",
           "date": date.today().isoformat(), "pool_seed": int(cfg["aer_master_seed"]), "per_stratum": PER_STRATUM,
           "cells": cells, "seconds": round(time.time() - t0, 1)}
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
