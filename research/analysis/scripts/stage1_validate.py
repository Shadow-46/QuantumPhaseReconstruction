"""Stage 1 validation report (DECISIONS D-059): every acceptance check of the Stage 1 plan, in one run.

STAGE 1 VALIDATION, no experiment data. Synthetic data come from dev-split phase pools under a fresh master seed
(research/overlap/sim.py::fresh_phase_pool) or from local generators; the frozen ES1 n=32 shards are rebuilt read-only
for the backward-compatibility check only. No frozen file is written.

Checks: 1 exactness, 2 GL convergence, 3 ES1 n=32 backward compatibility, 4 stitching, 5 marginals, 6 allocation,
7 precision, 8 circuits, 9 integrity (frozen-path diff and FREEZE_MANIFEST fingerprints; the test suite is run
separately and its result passed in with --pytest-summary).

    python -m research.analysis.scripts.stage1_validate [--es1-all] [--workers 4] [--pytest-summary "..."]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import date

import numpy as np
import pandas as pd

from research.awqpe.decode.likelihood import LOG_FLOOR
from research.awqpe.model.kernel import kernel_closed_form
from research.awqpe.model.noise import NoiseSpec
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.sim.seeds import generator, stable_int
from research.overlap import geometry as G
from research.overlap.likelihood import window_probs
from research.overlap.trellis import Trellis

OUT_JSON = REPO_ROOT / "research" / "analysis" / "tables" / "stage1_validation.json"
SEED = 20261022  # fresh: checked against every prior pool by fresh_phase_pool
LABEL = "STAGE 1 VALIDATION, no experiment data"
FREEZE_TAG = "experiments-frozen-2026-10-07"


def _rng(*parts):
    return generator(SEED, *[stable_int(p) if isinstance(p, str) else int(p) for p in parts])


def synth(design, T, label, shots=6, ext_shots=3):
    rng = _rng("synth", label)
    n = design.n
    phi = rng.random(T)
    e = [0.0, 1 - 2.0 ** -(n + 1) + 1e-13, 2.0 ** -(n + 1) - 1e-13, 0.5, 1 - 1e-15]
    phi[: min(T, len(e))] = e[: min(T, len(e))]
    counts = [np.stack([rng.multinomial(ext_shots if w.role == "ext" else shots, p / p.sum()) for p in window_probs(phi, w)])
              for w in design.windows]
    return phi, counts


def geometry_grid(n_of):
    """Every m = 2..6, t = 0..m-1 (shifted) and O-ext; n chosen by n_of(m, step, ext) (<= 12)."""
    out = []
    for m in range(2, 7):
        for t in range(m):
            n = n_of(m, m - t)
            out.append((f"m{m}_t{t}_n{n}", G.shifted(n, m, t)))
        n = n_of(m, m, ext=True)
        out.append((f"m{m}_ext_n{n}", G.with_extension(n, m)))
    return out


def _largest_n(m, step, limit):
    return m + ((limit - m) // step) * step


# ------------------------------------------------------------------------------------------------ 1. exactness
def check_exactness():
    rows, worst = [], 0.0
    for D in (8, 12, 16):
        budget = 1 << 27

        def n_of(m, step, ext=False, D=D):
            lim = 12
            while True:
                n = (m * max(2, lim // m)) if ext else _largest_n(m, step, lim)
                L = n // step + 1
                if (1 << n) * (1 << max(0, D - m)) * L * 3 <= budget or lim <= m + step:
                    return n
                lim -= 1
        for label, d in geometry_grid(n_of):
            if D < d.n - d.windows[-1].offset:
                continue
            for noise in (None, NoiseSpec(readout_p01=0.02, readout_p10=0.02)) if label.startswith("m4") else (None,):
                _, counts = synth(d, 3, f"{label}D{D}{noise}")
                tr = Trellis(d, D, noise)
                c, val = tr.cell_map(counts)
                bf = tr.log_mass_bruteforce(counts)
                err = float(np.abs(val - bf.max(axis=1)).max())
                top2 = np.sort(bf, axis=1)[:, -2:]
                clear = (top2[:, 1] - top2[:, 0]) > 1e-9
                same = bool(np.array_equal(c[clear], bf.argmax(axis=1)[clear]))
                attained = bool(np.allclose(bf[np.arange(3), c], val, atol=1e-9))
                worst = max(worst, err)
                rows.append({"geometry": label, "n": d.n, "D": D, "noise": None if noise is None else "readout 2%",
                             "max_abs_logmass_err": err, "same_argmax": same and attained, "clear_trials": int(clear.sum()),
                             "schedule_mixed": any(len(s) == 2 for s in tr.schedule)})
    ok = all(r["same_argmax"] and r["max_abs_logmass_err"] <= 1e-9 for r in rows)
    return {"pass": ok, "cases": len(rows), "max_abs_logmass_err": worst,
            "geometries": sorted({r["geometry"].rsplit("_n", 1)[0] for r in rows}), "rows": rows}


# ------------------------------------------------------------------------------------------------ 2. convergence
def gl_cell_map(windows, counts_t, n, N=128):
    """Exhaustive Gauss-Legendre cell-MAP over all 2^n cells (the d1r_gl_check.gl_winner method), evaluated with the
    closed-form kernel at the observed outcomes only (same model; avoids the O(M^2) Fejer sum for wide windows)."""
    x, wq = np.polynomial.legendre.leggauss(N)
    cells = np.arange(1 << n)
    phi = np.mod((cells[:, None] + 0.5 * x[None, :]) / float(1 << n), 1.0)
    ll = np.zeros(phi.shape)
    for w, c in zip(windows, counts_t):
        delta = np.mod(np.ldexp(phi, w.offset), 1.0)
        for y in np.flatnonzero(c):
            ll += c[y] * np.log(np.maximum(kernel_closed_form(delta - y / w.M, w.M), LOG_FLOOR))
    m = ll.max(axis=1)
    lm = m + np.log((np.exp(ll - m[:, None]) * wq[None, :]).sum(axis=1))
    return int(np.argmax(lm))


def check_convergence(T=200):
    from research.analysis.scripts.d1r_gl_check import gl_winner
    # reference cross-check: this GL evaluator equals the committed gl_winner on a small case
    d0 = G.with_extension(8, 4)
    _, c0 = synth(d0, 20, "glcheck")
    ref = [gl_winner([(w, c[t]) for w, c in zip(d0.windows, c0) if c[t].sum() > 0], np.arange(256), 8, 128) for t in range(20)]
    mine = [gl_cell_map(d0.windows, [c[t] for c in c0], 8) for t in range(20)]
    gl_same = ref == mine

    def n_of(m, step, ext=False):
        if ext:
            return m * max(2, -(-8 // m))
        n = m + step
        while n < 8:
            n += step
        return n
    rows = []
    for label, d in geometry_grid(n_of):
        _, counts = synth(d, T, "conv" + label)
        gl = np.array([gl_cell_map(d.windows, [c[t] for c in counts], d.n) for t in range(T)])
        rec = {"geometry": label, "n": d.n, "trials": T}
        for D in (8, 12, 16):
            if D >= d.n - d.windows[-1].offset:
                rec[f"D{D}_agree_gl128"] = float(np.mean(Trellis(d, D).cell_map(counts)[0] == gl))
        rows.append(rec)
    ok = gl_same and all(r["D16_agree_gl128"] >= 0.99 for r in rows)
    return {"pass": ok, "gl_evaluator_equals_gl_winner": gl_same, "min_D16_agreement": min(r["D16_agree_gl128"] for r in rows),
            "rows": rows}


# ------------------------------------------------------------------------------------------------ 3. ES1 n=32
def _es1_shard(cfg, spec, with_proto):
    from research.analysis.prototypes.trellis_decoder import ChainDecoder
    from research.analysis.scripts.es1_bayes_replay import FROZEN_RUN, prefix_counts, rebuild
    from research.awqpe.evaluation.metrics import best_nbit_integer
    widths, phis, specs, streams, jit, Sc, dS = rebuild(cfg, spec)
    n, B, T = sum(widths), len(widths), len(phis)
    fro = pd.read_parquet(FROZEN_RUN / "shards" / f"{spec['shard_id']}.parquet")
    st = fro[fro.arm == "STATIC"].sort_values(["eps", "trial"])
    k_up = st[st.eps == "0.9"].k_up.to_numpy()
    chunk = [prefix_counts(streams[b], np.full(T, Sc), specs[b].M) for b in range(B)]
    ovl = [prefix_counts(streams[B + i], np.full(T, dS), specs[B + i].M) for i in range(B - 1)]
    shots = [prefix_counts(streams[b], Sc + dS * (k_up // B + (b < k_up % B)), specs[b].M) for b in range(B)]
    best = best_nbit_integer(phis, n)
    stored = pd.read_parquet(REPO_ROOT / "research/results/trellis_es1_n32/20261012T204523Z/shards" / f"{spec['shard_id']}.parquet")
    out = {"shard_id": spec["shard_id"], "T": T}
    for arm, sp, cn in (("static", specs, chunk + ovl), ("shots", specs[:B], shots)):
        tr = Trellis(list(sp), 16, n=n)
        mine = np.empty(T, dtype=np.int64)
        proto = np.empty(T, dtype=np.int64) if with_proto else None
        dec = ChainDecoder(n, 16) if with_proto else None
        for a in range(0, T, 25):
            sl = slice(a, min(T, a + 25))
            mine[sl] = tr.cell_map([c[sl] for c in cn])[0]
            if with_proto:
                proto[sl] = dec.cell_map(dec.emissions([(s, c[sl]) for s, c in zip(sp, cn)]))[0]
        out[f"{arm}_equal_stored"] = bool(np.array_equal(mine, stored[f"{arm}_D16"].to_numpy()))
        out[f"{arm}_equal_proto_rerun"] = None if not with_proto else bool(np.array_equal(mine, proto))
        out[f"{arm}_success"] = int((mine == best).sum())
    out["best_equal_stored"] = bool(np.array_equal(best, stored.best.to_numpy()))
    return out


def check_es1(all_shards: bool, workers: int):
    from research.analysis.scripts.es1_bayes_replay import FROZEN_RUN
    from research.awqpe import run_es_pilot as ES
    cfg = json.loads((FROZEN_RUN / "manifest.json").read_text(encoding="utf-8"))["config"]
    specs = [s for s in ES.shard_specs(cfg) if sum(s["widths"]) == 32]
    idx = sorted(set(np.linspace(0, len(specs) - 1, 10).round().astype(int).tolist()))
    t0 = time.time()
    sample = [_es1_shard(cfg, specs[i], True) for i in idx]
    out = {"sample_shards": [s["shard_id"] for s in sample], "sample": sample, "sample_seconds": round(time.time() - t0, 1)}
    ok = all(s["static_equal_stored"] and s["shots_equal_stored"] and s["static_equal_proto_rerun"] and s["shots_equal_proto_rerun"]
             and s["best_equal_stored"] for s in sample)
    if all_shards:
        t0 = time.time()
        rest = [specs[i] for i in range(len(specs)) if i not in idx]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            res = sample + list(ex.map(_es1_shard, [cfg] * len(rest), rest, [False] * len(rest)))
        T = sum(r["T"] for r in res)
        out.update({"all_shards": len(res), "trials": T, "all_seconds": round(time.time() - t0, 1),
                    "all_equal_stored": all(r["static_equal_stored"] and r["shots_equal_stored"] for r in res),
                    "success_static_D16": sum(r["static_success"] for r in res) / T,
                    "success_shots_D16": sum(r["shots_success"] for r in res) / T})
        ok = ok and out["all_equal_stored"] and round(out["success_static_D16"], 4) == 0.8169 and round(out["success_shots_D16"], 4) == 0.8003
    out["pass"] = ok
    return out


# ------------------------------------------------------------------------------------------------ 4. stitching
def check_stitching():
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    from research.awqpe.evaluation.metrics import best_nbit_integer
    from research.awqpe.verification.theory import safe_epsilon
    from research.overlap.sim import Simulator, fresh_phase_pool, trial_keys
    from research.overlap.stitch import stitch_top2
    inf = []
    for m in range(2, 7):
        for t in range(m):
            step = m - t
            B = max(3, min(6, 18 // step))
            n = (B - 1) * step + m
            d = G.shifted(n, m, t)
            phi = _rng("inf", m, t).random(50_000)
            best = best_nbit_integer(phi, n)
            N = stitch_top2(d, [window_probs(phi, w) for w in d.windows], t0_rule="half_up")
            fail = N != best
            tie = np.zeros(len(phi), dtype=bool)
            for w in d.windows[:-1]:
                s = n - w.offset - m
                if s > 0:
                    tie |= (best & ((1 << s) - 1)) == (1 << (s - 1))
            pred = sum(2.0 ** -(n - w.offset - m + 1) for w in d.windows[:-1]) if t == 0 else 0.0
            inf.append({"m": m, "t": t, "n": n, "phases": len(phi), "fail_rate": float(fail.mean()), "predicted": pred,
                        "failures_subset_of_ties": bool(np.all(tie[fail]))})
    ok_inf = all((r["fail_rate"] == 0.0) if r["t"] >= 1 else (r["failures_subset_of_ties"] and abs(r["fail_rate"] - r["predicted"])
                 < 4 * np.sqrt(r["predicted"] / r["phases"]) + 1e-12) for r in inf)
    fin = []
    for n in (12, 16, 32):
        widths = [4] * (n // 4)
        B = len(widths)
        tab = fresh_phase_pool(widths, 667, SEED)
        keys, reps, row = trial_keys(tab, 1)
        d = G.with_extension(n, 4)
        sim = Simulator(n, SEED, keys, phases=tab.phi.to_numpy()[row], replicates=reps)
        counts = [sim.draw(w, 4 if w.role == "ext" else 8) for w in d.windows]
        best, T = sim.best(), sim.T
        jr = _rng("jitter", n)
        chunks = [counts[i] for i, w in enumerate(d.windows) if w.role == "chunk"]
        exts = [counts[i] for i, w in enumerate(d.windows) if w.role == "ext"]
        jit = [jr.random(c.shape) * 0.5 for c in chunks]
        ejit = [jr.random(c.shape) * 0.5 for c in exts]
        ext = {j: (exts[j], 1, np.ones(T, dtype=bool), ejit[j]) for j in range(B - 1)}
        st = stitch_top2(d, counts) == best
        rec = {"n": n, "trials": T, "stitch_top2": float(st.mean()), "U_per_trial": int(sim.U[0])}
        for e, v in (("0.9", 0.9), ("eps_safe", safe_epsilon(widths))):
            bl = awqpe_bl_decode(chunks, widths, v, jit, ext) == best
            rec[f"awqpe_bl_{e}"] = float(bl.mean())
            rec[f"diff_vs_bl_{e}_pts"] = 100 * float((st.astype(float) - bl).mean())
            rec[f"discordant_{e}"] = [int((st & ~bl).sum()), int((~st & bl).sum())]
        rec["faithful_awqpe_chunks_0.9"] = float((awqpe_vectorised(chunks, widths, 0.9, jitter=jit)["estimate"] == best).mean())
        fin.append(rec)
    ok_fin = all(r["stitch_top2"] >= r["awqpe_bl_0.9"] and r["stitch_top2"] >= r["awqpe_bl_eps_safe"] for r in fin)
    return {"pass": ok_inf and ok_fin, "infinite_shot_theorem1": ok_inf, "finite_no_worse_than_bl": ok_fin,
            "infinite": inf, "finite": fin, "note": "sanity check, not a claim (dev-split synthetic data, single sample)"}


# ------------------------------------------------------------------------------------------------ 5. marginals
def check_marginals():
    rows = []
    for label, d in (("shifted_7_3_1", G.shifted(7, 3, 1)), ("ext_6_2", G.with_extension(6, 2)), ("disjoint_9_3", G.shifted(9, 3, 0)),
                     ("mixed_6", G.mixed(6, [(0, 4), (2, 4), (3, 3)])), ("ext_8_4", G.with_extension(8, 4))):
        for D in (8, 10):
            for noise in (None, NoiseSpec(depol_gamma=1e-3)):
                _, counts = synth(d, 3, f"marg{label}{D}{noise}", shots=3)
                tr = Trellis(d, D, noise)
                mg = tr.marginals(counts, states=True)
                W = tr.joint_log_weights_bruteforce(counts)
                cl = np.logaddexp.reduce(W, axis=2)
                lz = np.logaddexp.reduce(cl, axis=1)
                post = np.exp(cl - lz[:, None])
                cells = np.arange(1 << d.n)
                err, sum_err = 0.0, 0.0
                for lo, bits, P in mg["groups"]:
                    sum_err = max(sum_err, float(np.abs(P.sum(axis=1) - 1).max()))
                    ref = np.stack([post[:, ((cells >> lo) & ((1 << bits) - 1)) == v].sum(axis=1) for v in range(1 << bits)], axis=1)
                    err = max(err, float(np.abs(P - ref).max()))
                rows.append({"geometry": label, "D": D, "noise": noise is not None, "max_abs_err": err, "max_sum_err": sum_err,
                             "log_evidence_err": float(np.abs(mg["log_evidence"] - (lz - tr.R * np.log(2))).max())})
    ok = all(r["max_abs_err"] <= 1e-9 and r["max_sum_err"] <= 1e-9 and r["log_evidence_err"] <= 1e-9 for r in rows)
    return {"pass": ok, "max_abs_err": max(r["max_abs_err"] for r in rows), "rows": rows}


# ------------------------------------------------------------------------------------------------ 6. allocation
def check_allocation():
    import research.tests.test_overlap_firewall as FW
    from research.overlap.allocate import Informed, run_allocation
    from research.overlap.sim import Simulator, fresh_phase_pool, refine, to_exact, trial_keys
    fw = True
    try:
        FW.test_overlap_decision_code_does_not_import_truth()
        FW.test_allocate_and_stitch_never_name_the_phase()
    except AssertionError:
        fw = False
    d12 = G.with_extension(12, 4)
    tab = fresh_phase_pool([4, 4, 4], 4, SEED)
    keys, reps, row = trial_keys(tab, 1)
    runs = []
    for _ in range(2):
        sim = Simulator(12, SEED, keys, phases=tab.phi.to_numpy()[row], replicates=reps)
        counts, ch = run_allocation(lambda i, S: sim.draw(d12.windows[i], S), d12, Informed(d12, D=12), 4, 4, 6)
        runs.append((ch, sim.U.copy(), [c.copy() for c in counts]))
    det = bool(np.array_equal(runs[0][0], runs[1][0]) and np.array_equal(runs[0][1], runs[1][1])
               and all(np.array_equal(a, b) for a, b in zip(runs[0][2], runs[1][2])))
    d40 = G.with_extension(40, 4)
    tab40 = fresh_phase_pool([4] * 10, 2, SEED)
    keys, reps, row = trial_keys(tab40, 1)
    sim = Simulator(40, SEED, keys, numerators=refine(to_exact(tab40.phi.to_numpy()[row]), (SEED, 40)), replicates=reps)
    counts = [sim.draw(w, 8 if w.role == "chunk" else 0) for w in d40.windows]
    timing = {}
    for D in (12, 16):
        pol = Informed(d40, D=D)
        t0 = time.perf_counter()
        pol.choose(counts)
        build = time.perf_counter() - t0
        t0 = time.perf_counter()
        for _ in range(3):
            pol.choose(counts)
        timing[f"D{D}"] = {"sec_per_trial_decision": (time.perf_counter() - t0) / (3 * sim.T), "trials": sim.T,
                           "first_call_with_table_build_sec": build, "windows": len(d40.windows)}
    ok = fw and det and timing["D12"]["sec_per_trial_decision"] < 1.0
    return {"pass": ok, "firewall": fw, "deterministic": det, "runtime_n40_m4": timing,
            "note": "D = 12 is the allocation default; D = 16 reported for comparison"}


# ------------------------------------------------------------------------------------------------ 7. precision
def check_precision():
    from research.awqpe.evaluation.metrics import best_nbit_integer
    from research.overlap.sim import exact_best, exact_deltas, fresh_phase_pool, refine, to_exact, to_float
    rows = []
    for n in (8, 16, 24, 30):
        widths = [4] * (n // 4) if n % 4 == 0 else [n // 2, n - n // 2]
        phi = np.concatenate([fresh_phase_pool(widths, 300, SEED).phi.to_numpy(), _rng("prec", n).random(1000)])
        A = to_exact(phi)
        err = max(float(np.abs(exact_deltas(A, k) - np.mod(np.ldexp(phi, k), 1.0)).max()) for k in range(n))
        rows.append({"n": n, "phases": len(phi), "max_abs_delta_diff_float_phases": err,
                     "best_equal": bool(np.array_equal(exact_best(A, n), best_nbit_integer(phi, n)))})
    ok_le30 = all(r["max_abs_delta_diff_float_phases"] <= 1e-12 and r["best_equal"] for r in rows)
    n = 40
    phi = np.concatenate([fresh_phase_pool([4] * 10, 300, SEED).phi.to_numpy(), _rng("prec", 40).random(1000)])
    A = refine(to_exact(phi), (SEED, 4040))
    f = to_float(A)
    over, worst_ratio = 0, 0.0
    for k in range(n):
        diff = np.abs(np.mod(exact_deltas(A, k) - np.mod(np.ldexp(f, k), 1.0) + 0.5, 1.0) - 0.5)
        over += int((diff > 2.0 ** (k - 52)).sum())
        worst_ratio = max(worst_ratio, float(diff.max() / 2.0 ** (k - 52)))
    bad = exact_best(A, n) != best_nbit_integer(f, n)
    frac = np.array([((((int(a) << n) + (1 << 127)) & ((1 << 128) - 1)) >> 64) / 2.0 ** 64 for a in A])
    near = np.minimum(frac, 1 - frac) < 2.0 ** (n - 52)
    n40 = {"n": 40, "phases": len(A), "refined_below": "2^-60", "delta_diffs_beyond_float_resolution": over,
           "max_delta_diff_over_2^(k-52)": worst_ratio, "best_cell_disagreements": int(bad.sum()),
           "disagreements_all_within_float_rounding_of_a_cell_edge": bool(np.all(near[bad])),
           "phases_within_float_rounding_of_a_cell_edge": int(near.sum())}
    ok40 = over == 0 and n40["disagreements_all_within_float_rounding_of_a_cell_edge"]
    return {"pass": ok_le30 and ok40, "n_le_30": rows, "n40": n40}


# ------------------------------------------------------------------------------------------------ 8. circuits
def check_circuits():
    from research.overlap.circuits import aer_depol_fit, aer_jitter_test, aer_readout_test, holm, statevector_probs
    rng = _rng("circ")
    sv_err = 0.0
    for m in range(2, 8):
        for k in (0, 3, 9, 17, 30):
            for phi in list(rng.random(4)) + [0.0, 0.5]:
                w = G.window(k, m)
                sv_err = max(sv_err, float(np.abs(statevector_probs(phi, w) - window_probs(phi, w)).max()))
    tests = []
    phis = rng.random(2)
    for i, (k, m) in enumerate([(0, 2), (2, 3), (5, 4), (1, 5), (3, 6), (0, 7)]):
        for p in (0.02, 0.05):
            tests.append(aer_readout_test(phis[i % 2], G.window(k, m), p, 4000, 1000 + 10 * i + int(100 * p)))
    for i, (k, m) in enumerate([(2, 3), (5, 4), (1, 5)]):
        for s in (0.02, 0.05):
            tests.append(aer_jitter_test(phis[i % 2], G.window(k, m), s, 1500, 2000 + 10 * i + int(100 * s)))
    rej = holm([t["p_value"] for t in tests], 0.01)
    for t, r in zip(tests, rej):
        t["holm_reject_0.01"] = r
    depol = [aer_depol_fit(0.3141, G.window(k, m), 0.002) for k, m in ((0, 2), (0, 3), (1, 3))]
    ok = sv_err <= 1e-12 and not any(rej)
    return {"pass": ok, "statevector_max_abs_err": sv_err, "windows_m": "2..7", "offsets": [0, 3, 9, 17, 30],
            "aer_tests": tests, "holm_family": len(tests), "depol_optional_descriptive": depol}


# ------------------------------------------------------------------------------------------------ 9. integrity
def _git(*args):
    return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout


def run_fingerprint(path: str) -> str:
    """find <run> -type f | sort | xargs sha256sum | sha256sum, run from the repository root (FREEZE_MANIFEST).

    The recorded fingerprints were made with Git Bash on Windows, whose sha256sum marks files read in binary mode:
    each line is "<hash> *<path>" (one space and an asterisk). Paths are sorted bytewise (C-locale sort)."""
    root = REPO_ROOT / path
    files = sorted(p.relative_to(REPO_ROOT).as_posix() for p in root.rglob("*") if p.is_file())
    lines = "".join(f"{hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()} *{f}\n" for f in files)
    return hashlib.sha256(lines.encode()).hexdigest()


def check_integrity(pytest_summary: str | None):
    man = (REPO_ROOT / "docs" / "FREEZE_MANIFEST.md").read_text(encoding="utf-8")
    rows = re.findall(r"^\|[^|]+\|\s*`?([\w/.-]+/\d{8}T\d{6}Z)`?\s*\|[^|]+\|[^|]+\|\s*([\d,/]+)\s*\|\s*`?([0-9a-f]{64})`?\s*\|", man, re.M)
    fps = []
    for path, shards, fp in rows:
        got = run_fingerprint("research/results/" + path)
        fps.append({"run": path, "expected": fp, "recomputed": got, "match": got == fp})
    modified = _git("diff", "--name-only", "--diff-filter=a", FREEZE_TAG, "--", "research/awqpe", "research/configs").split()
    dirty = [x for x in _git("status", "--porcelain", "--", "research/awqpe", "research/configs").split("\n") if x.strip()]
    papers = [x for x in _git("status", "--porcelain", "--", "Paper").split("\n") if x.strip() and not x.startswith("??")]
    out = {"fingerprints": fps, "fingerprints_checked": len(fps), "fingerprints_match": all(f["match"] for f in fps),
           "frozen_paths_modified_since_freeze_tag": modified, "frozen_paths_uncommitted_changes": dirty,
           "paper_tracked_changes": papers, "pytest": pytest_summary}
    out["pass"] = (len(fps) == 20 and out["fingerprints_match"] and not modified and not dirty and not papers
                   and bool(pytest_summary) and "failed" not in pytest_summary and "error" not in pytest_summary.lower())
    return out


# ------------------------------------------------------------------------------------------------ main
CHECKS = {"1": ("Exactness", check_exactness), "2": ("Convergence", check_convergence), "3": ("Backward compatibility", None),
          "4": ("Stitching", check_stitching), "5": ("Marginals", check_marginals), "6": ("Allocation", check_allocation),
          "7": ("Precision", check_precision), "8": ("Circuits", check_circuits), "9": ("Integrity", None)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--es1-all", action="store_true", help="also decode all 313 ES1 n=32 shards (~minutes)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", default="", help="comma-separated check numbers")
    ap.add_argument("--pytest-summary", default=None, help="the final line of `pytest -q research/tests`")
    args = ap.parse_args(argv)
    only = set(args.only.split(",")) if args.only else set(CHECKS)
    prev = json.loads(OUT_JSON.read_text(encoding="utf-8")) if OUT_JSON.exists() else {}
    res = prev.get("checks", {})
    for key, (name, fn) in CHECKS.items():
        if key not in only:
            continue
        t0 = time.time()
        if key == "3":
            r = check_es1(args.es1_all, args.workers)
        elif key == "9":
            r = check_integrity(args.pytest_summary)
        else:
            r = fn()
        r["name"], r["seconds"] = name, round(time.time() - t0, 1)
        res[key] = r
        print(f"[{key}] {name}: {'PASS' if r['pass'] else 'FAIL'} ({r['seconds']} s)", flush=True)
    out = {"label": LABEL, "design": "docs/DECISIONS.md D-059", "date": date.today().isoformat(),
           "commit": _git("rev-parse", "--short", "HEAD").strip(), "seed": SEED,
           "all_pass": all(res.get(k, {}).get("pass") for k in CHECKS), "checks": dict(sorted(res.items()))}
    OUT_JSON.write_text(json.dumps(out, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: v.get("pass") for k, v in out["checks"].items()} | {"all_pass": out["all_pass"]}))


if __name__ == "__main__":
    main()
