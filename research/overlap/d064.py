"""D-064 harness (DECISIONS D-064): equivalence of overlap and informed shots (E), shot-budget dependence (S), a
Bayesian SMC baseline (B) and depolarising noise (P), plus the D-064 test-split guard. Evaluation-side code: it owns the
simulator and scores outcomes; every decoder and policy it calls receives counts and designs only.

Reuses the Stage 2 harness read-only (research/overlap/arms.py); earlier frozen code is not edited.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.sim.seeds import generator, stable_int
from research.overlap import smc
from research.overlap.arms import _decode, _q, cell_windows, informed_path, noise_spec, rr_path
from research.overlap.sim import Simulator, match_brackets, prior_master_seeds

TEST_CONFIG_NAME = "d064_test.yaml"
FAMILIES = ("E", "S", "B", "P")


def d064_phase_pool(widths, per_stratum: int, master_seed: int, strata, split: str = "dev", own_config=None,
                    authorisation: str | None = None) -> pd.DataFrame:
    """Phase table under a fresh master seed; the test split only for the D-064 run (authorisation "D-064")."""
    from research.awqpe.phases import make_phase_table
    if split == "test":
        name = None if own_config is None else Path(own_config).name
        if authorisation != "D-064" or name != TEST_CONFIG_NAME:
            raise ValueError("the test split is reserved for the D-064 confirmatory run (d064_test.yaml)")
    elif split != "dev":
        raise ValueError("split must be 'dev' or 'test'")
    if int(master_seed) in prior_master_seeds(exclude=own_config):
        raise ValueError(f"master_seed {master_seed} was used by a prior pool; choose a fresh one")
    return make_phase_table(list(widths), int(per_stratum), split, int(master_seed), strata=tuple(strata))


def _setup(cfg, cell, phases):
    m, n = int(cell["m"]), int(cell["n"])
    noise = noise_spec(cell.get("setting"), n, m)
    cw = cell_windows(n, m)
    B = len(cw["chunks"])
    keys = [stable_int(f"{m}x{B}:{p}") for p in phases["phase_id"]]
    sim = Simulator(n, int(cfg["master_seed"]), keys, phases=phases["phi"].to_numpy(), noise=noise)
    return m, n, noise, cw, B, sim


def _jit(cfg, shard_id, T, chunks, ext_wins):
    jr = generator(int(cfg["master_seed"]), stable_int("awqpe-jitter"), stable_int(shard_id))
    return [jr.random((T, c.M)) * 0.5 for c in chunks], [jr.random((T, w.M)) * 0.5 for w in ext_wins]


def _at(sim, wins, P, k, rows):
    S = P[np.maximum(k, 0), rows]
    return [sim.prefix_counts(w, S[:, b]) for b, w in enumerate(wins)]


def _head(cell, phases, best, shard_id):
    return {"shard_id": shard_id, "family": cell["family"], "m": int(cell["m"]), "n": int(cell["n"]),
            "S0": int(cell.get("S0", 8)), "noise": cell.get("noise") or "ideal", "trial": np.arange(len(best)),
            "phase_id": phases["phase_id"].to_numpy(), "stratum": phases["stratum"].to_numpy(), "best": best}


# ---------------------------------------------------------------------- E: overlap vs informed shots
def e_shard(cfg, cell, phases, shard_id):
    t0 = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    D, S0, dS, T = int(cfg["D_decode"]), int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks, ext_w, rows = cw["chunks"], cw["ext"], np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_cnt = base + [sim.prefix_counts(w, full(dS)) for w in ext_w]
    U_ext = full(int(S0 * _q(chunks).sum() + dS * _q(ext_w).sum()))
    out = _head(cell, phases, best, shard_id) | {"U_EXT": U_ext}
    out["ok_EXT_trellis"] = _decode(chunks + ext_w, ext_cnt, n, D, noise) == best
    cap = int(cfg["informed_cap_per_chunk"]) * B
    Pi, Ui, fb = informed_path(chunks, n, sim, np.full((T, B), S0, dtype=np.int64), U_ext, dS, cap, int(cfg["D_alloc"]),
                               noise, list(range(B)))
    Pr, Ur = rr_path(chunks, S0, U_ext, dS)
    for C, (P, Up) in {"SI": (Pi, Ui), "RR": (Pr, Ur)}.items():
        lo, up = match_brackets(Up, U_ext)
        for tag, k in (("lo", lo), ("up", up)):
            out[f"valid_{C}{tag}"] = k >= 0
            out[f"U_{C}{tag}"] = Up[np.maximum(k, 0), rows]
            out[f"ok_{C}{tag}_trellis"] = (k >= 0) & (_decode(chunks, _at(sim, chunks, P, k, rows), n, D, noise) == best)
    out["si_fallback"] = fb
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df


# ---------------------------------------------------------------------- S: shot budget; P: depolarising
def sp_shard(cfg, cell, phases, shard_id):
    """BASE (S0 per chunk), EXT (+ one O-ext batch of e per boundary), RR (chunk batches of e to U >= U(EXT)), with
    e = S0/2 in family S and the D-063 batch (4) in family P."""
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    from research.awqpe.verification.theory import safe_epsilon
    t0 = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    D, T = int(cfg["D_decode"]), sim.T
    S0 = int(cell.get("S0", cfg["chunk_shots"]))
    e = max(1, S0 // 2) if cell["family"] == "S" else int(cfg["batch"])
    chunks, ext_w, widths, rows = cw["chunks"], cw["ext"], [m] * B, np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_cnt = base + [sim.prefix_counts(w, full(e)) for w in ext_w]
    U_ext = full(int(S0 * _q(chunks).sum() + e * _q(ext_w).sum()))
    P, Up = rr_path(chunks, S0, U_ext, e)
    _, up = match_brackets(Up, U_ext)
    cu = _at(sim, chunks, P, up, rows)
    out = _head(cell, phases, best, shard_id) | {"U_EXT": U_ext, "valid_RR": up >= 0, "U_RR": Up[np.maximum(up, 0), rows]}
    out["ok_EXT_trellis"] = _decode(chunks + ext_w, ext_cnt, n, D, noise) == best
    out["ok_RR_trellis"] = (up >= 0) & (_decode(chunks, cu, n, D, noise) == best)
    if noise is not None:
        out["ok_EXT_trellis_ideal"] = _decode(chunks + ext_w, ext_cnt, n, D, None) == best
    jit, ejit = _jit(cfg, shard_id, T, chunks, ext_w)
    ext = {j: (ext_cnt[B + j], 1, np.ones(T, dtype=bool), ejit[j]) for j in range(B - 1)}
    for eps, v in {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}.items():
        out[f"ok_EXT_bl_{eps}"] = awqpe_bl_decode(base, widths, v, jit, ext) == best
        out[f"ok_RR_faith_{eps}"] = (up >= 0) & (awqpe_vectorised(cu, widths, v, jitter=jit)["estimate"] == best)
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df


# ---------------------------------------------------------------------- B: Bayesian SMC baseline
def b_shard(cfg, cell, phases, shard_id):
    t0 = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    D, S0, dS, T = int(cfg["D_decode"]), int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks, ext_w = cw["chunks"], cw["ext"]
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    wins = chunks + ext_w
    cnt = [sim.prefix_counts(c, full(S0)) for c in chunks] + [sim.prefix_counts(w, full(dS)) for w in ext_w]
    out = _head(cell, phases, best, shard_id)
    tt = time.perf_counter()
    out["ok_EXT_trellis"] = _decode(wins, cnt, n, D, None) == best
    out["sec_trellis"] = time.perf_counter() - tt  # includes building the kernel tables on first use
    tt = time.perf_counter()
    _decode(wins, cnt, n, D, None)
    out["sec_trellis_warm"] = time.perf_counter() - tt  # tables cached: the per-trial decode cost
    for N in cfg["smc_particles"]:
        ts = time.perf_counter()
        est = smc.decode(wins, cnt, n, int(N), [int(cfg["master_seed"]), stable_int("smc"), stable_int(shard_id)])
        out[f"sec_smc_{N}"] = time.perf_counter() - ts
        out[f"ok_EXT_smc_{N}"] = est == best
        out[f"alias_smc_{N}"] = (est != best) & (np.mod(est - best, 1 << 4) == 0)
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df


def run_shard(cfg, cell, phases, shard_id):
    f = cell["family"]
    if f == "E":
        return e_shard(cfg, cell, phases, shard_id)
    if f in ("S", "P"):
        return sp_shard(cfg, cell, phases, shard_id)
    if f == "B":
        return b_shard(cfg, cell, phases, shard_id)
    raise ValueError(f)
