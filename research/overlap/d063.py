"""D-063 harness (DECISIONS D-063 and amendment 1): noise (N), window-width (W) and arXiv:2509.05010 head-to-head (H)
shards, and the D-063 test-split guard. Evaluation-side code: it owns the simulator (truth) and scores outcomes; the
decoders it calls (trellis, stitch_top2, awqpe_bl, faithful AWQPE, shukla_vedula) receive counts and designs only.

It reuses the Stage 2 harness read-only (research/overlap/arms.py); D-061's frozen code is not edited.

Arms (every window starts at 8 shots; extra batches are 4 shots):
  BASE   chunks [m]^B
  EXT    + one O-ext (K-m, m+1) batch at every boundary K
  RR     chunks + round-robin chunk batches to the first U >= U(EXT) (upper match; the last U <= U(EXT) is recorded)
  SV     shifted tiling geometry.shifted(n, 4, 2) (family H)
  RRsv   chunks + round-robin chunk batches to the first U >= U(SV) (family H)
  EXTx   EXT + round-robin chunk batches to the last U <= U(SV) (family H)
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.model.noise import NoiseSpec
from research.awqpe.sim.seeds import generator, stable_int
from research.overlap import geometry as G
from research.overlap import shukla_vedula as SV
from research.overlap.arms import _decode, _q, _stitch_used, cell_windows, rr_path
from research.overlap.sim import Simulator, match_brackets, prior_master_seeds

TEST_CONFIG_NAME = "d063_test.yaml"
FAMILIES = ("N", "W", "H")


# ---------------------------------------------------------------------- test-split guard (D-063 only)
def d063_phase_pool(widths, per_stratum: int, master_seed: int, strata, split: str = "dev", own_config=None,
                    authorisation: str | None = None) -> pd.DataFrame:
    """Phase table under a fresh master seed. The held-out test split is allowed only for the D-063 confirmatory run
    (authorisation "D-063" and own_config named d063_test.yaml)."""
    from research.awqpe.phases import make_phase_table
    if split == "test":
        name = None if own_config is None else Path(own_config).name
        if authorisation != "D-063" or name != TEST_CONFIG_NAME:
            raise ValueError("the test split is reserved for the D-063 confirmatory run (d063_test.yaml)")
    elif split != "dev":
        raise ValueError("split must be 'dev' or 'test'")
    if int(master_seed) in prior_master_seeds(exclude=own_config):
        raise ValueError(f"master_seed {master_seed} was used by a prior pool; choose a fresh one")
    return make_phase_table(list(widths), int(per_stratum), split, int(master_seed), strata=tuple(strata))


def noise_of(setting: dict | None) -> NoiseSpec | None:
    """{"readout": p} and/or {"jitter": sigma} (fixed mode); None or {} is ideal."""
    if not setting:
        return None
    if set(setting) - {"readout", "jitter"}:
        raise ValueError(f"unknown noise setting {setting}")
    p = float(setting.get("readout", 0.0))
    s = float(setting.get("jitter", 0.0))
    return NoiseSpec(readout_p01=p, readout_p10=p, jitter_sigma=s, jitter_mode="fixed")


# ---------------------------------------------------------------------- shared pieces
def _setup(cfg, cell, phases):
    m, n = int(cell["m"]), int(cell["n"])
    noise = noise_of(cell.get("setting"))
    cw = cell_windows(n, m)
    B = len(cw["chunks"])
    keys = [stable_int(f"{m}x{B}:{p}") for p in phases["phase_id"]]
    sim = Simulator(n, int(cfg["master_seed"]), keys, phases=phases["phi"].to_numpy(), noise=noise)
    return m, n, noise, cw, B, sim


def _awqpe_inputs(cfg, shard_id, T, chunks, ext_wins):
    jr = generator(int(cfg["master_seed"]), stable_int("awqpe-jitter"), stable_int(shard_id))
    jit = [jr.random((T, c.M)) * 0.5 for c in chunks]
    ejit = [jr.random((T, w.M)) * 0.5 for w in ext_wins]
    return jit, ejit


def _counts_at(sim, chunks, P, k, rows):
    S = P[np.maximum(k, 0), rows]
    return [sim.prefix_counts(c, S[:, b]) for b, c in enumerate(chunks)]


# ---------------------------------------------------------------------- families N and W
def nw_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    """BASE, EXT and RR on CRN; trellis (noise-aware, and ideal-model when noisy), stitch_top2, awqpe_bl, faithful."""
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    from research.awqpe.verification.theory import safe_epsilon

    t0 = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    D, S0, dS, T = int(cfg["D_decode"]), int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks, ext_w, widths, rows_ix = cw["chunks"], cw["ext"], [m] * B, np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_cnt = base + [sim.prefix_counts(w, full(dS)) for w in ext_w]
    U_ext = full(int(S0 * _q(chunks).sum() + dS * _q(ext_w).sum()))
    P, Up = rr_path(chunks, S0, U_ext, dS)
    lo, up = match_brackets(Up, U_ext)
    cu, cl = _counts_at(sim, chunks, P, up, rows_ix), _counts_at(sim, chunks, P, lo, rows_ix)
    out = {"shard_id": shard_id, "family": cell["family"], "m": m, "n": n, "noise": cell.get("noise") or "ideal",
           "trial": rows_ix, "phase_id": phases["phase_id"].to_numpy(), "stratum": phases["stratum"].to_numpy(),
           "best": best, "U_EXT": U_ext, "valid_RR": up >= 0, "U_RR": Up[np.maximum(up, 0), rows_ix],
           "valid_lo_RR": lo >= 0, "U_lo_RR": Up[np.maximum(lo, 0), rows_ix]}
    out["ok_EXT_trellis"] = _decode(chunks + ext_w, ext_cnt, n, D, noise) == best
    out["ok_RR_trellis"] = (up >= 0) & (_decode(chunks, cu, n, D, noise) == best)
    out["ok_lo_RR_trellis"] = (lo >= 0) & (_decode(chunks, cl, n, D, noise) == best)
    if noise is not None:
        out["ok_EXT_trellis_ideal"] = _decode(chunks + ext_w, ext_cnt, n, D, None) == best
        out["ok_RR_trellis_ideal"] = (up >= 0) & (_decode(chunks, cu, n, D, None) == best)
    out["ok_EXT_stitch"] = _stitch_used(chunks + ext_w, ext_cnt, n, noise) == best
    jit, ejit = _awqpe_inputs(cfg, shard_id, T, chunks, ext_w)
    ext = {j: (ext_cnt[B + j], 1, np.ones(T, dtype=bool), ejit[j]) for j in range(B - 1)}
    for e, v in {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}.items():
        out[f"ok_EXT_bl_{e}"] = awqpe_bl_decode(base, widths, v, jit, ext) == best
        out[f"ok_RR_faith_{e}"] = (up >= 0) & (awqpe_vectorised(cu, widths, v, jitter=jit)["estimate"] == best)
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df


# ---------------------------------------------------------------------- family H
def h_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    """SV (shifted t = 2 tiling) decoded by our reimplementation of arXiv:2509.05010 (carry and literal variants) and
    by the trellis; EXT by the trellis; RRsv by faithful AWQPE; EXTx by the trellis."""
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.verification.theory import safe_epsilon

    t0 = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    if m != 4 or noise is not None:
        raise ValueError("family H is defined for m = 4, ideal model")
    D, S0, dS, T = int(cfg["D_decode"]), int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks, ext_w, widths, rows_ix = cw["chunks"], cw["ext"], [m] * B, np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    d_sv = G.shifted(n, 4, int(cfg["sv_shared_bits"]))
    sv_w = list(d_sv.windows)
    sv_cnt = [sim.prefix_counts(w, full(S0)) for w in sv_w]
    U_sv = full(int(S0 * _q(sv_w).sum()))
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_part = int(dS * _q(ext_w).sum())
    ext_cnt = base + [sim.prefix_counts(w, full(dS)) for w in ext_w]
    U_ext = full(int(S0 * _q(chunks).sum()) + ext_part)
    k, cap = int(cfg["sv_candidates"]), int(cfg["sv_cap"])
    out = {"shard_id": shard_id, "family": "H", "m": m, "n": n, "noise": "ideal", "trial": rows_ix,
           "phase_id": phases["phase_id"].to_numpy(), "stratum": phases["stratum"].to_numpy(), "best": best,
           "U_SV": U_sv, "U_EXT": U_ext}
    for var in SV.VARIANTS:
        first, lists = SV.decode(d_sv, sv_cnt, k=k, cap=cap, variant=var)
        tag = "sv" if var == "carry" else "svlit"
        out[f"ok_SV_{tag}"] = first == best
        out[f"ok_SV_{tag}list"] = np.array([b in L for b, L in zip(best, lists)])
        out[f"fail_SV_{tag}"] = first < 0
        out[f"len_SV_{tag}"] = np.array([len(L) for L in lists])
    out["ok_SV_trellis"] = _decode(sv_w, sv_cnt, n, D, None) == best
    out["ok_EXT_trellis"] = _decode(chunks + ext_w, ext_cnt, n, D, None) == best
    # RRsv: chunk shots to the first U >= U(SV), faithful AWQPE (and the trellis, descriptive)
    P, Up = rr_path(chunks, S0, U_sv, dS)
    _, up = match_brackets(Up, U_sv)
    cu = _counts_at(sim, chunks, P, up, rows_ix)
    out["valid_RRsv"], out["U_RRsv"] = up >= 0, Up[np.maximum(up, 0), rows_ix]
    out["ok_RRsv_trellis"] = (up >= 0) & (_decode(chunks, cu, n, D, None) == best)
    jit, _ = _awqpe_inputs(cfg, shard_id, T, chunks, ext_w)
    for e, v in {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}.items():
        out[f"ok_RRsv_faith_{e}"] = (up >= 0) & (awqpe_vectorised(cu, widths, v, jitter=jit)["estimate"] == best)
    # EXTx: EXT plus chunk shots to the last U <= U(SV)
    target = U_sv - ext_part
    Px, Ux = rr_path(chunks, S0, target, dS)
    lo, _ = match_brackets(Ux, target)
    cx = _counts_at(sim, chunks, Px, lo, rows_ix)
    ext_add = [sim.prefix_counts(w, full(dS)) for w in ext_w]
    out["valid_lo_EXTx"], out["U_EXTx"] = lo >= 0, Ux[np.maximum(lo, 0), rows_ix] + ext_part
    out["ok_EXTx_trellis"] = (lo >= 0) & (_decode(chunks + ext_w, cx + ext_add, n, D, None) == best)
    df = pd.DataFrame(out)
    df["sec_total"] = time.perf_counter() - t0
    return df


def run_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    if cell["family"] in ("N", "W"):
        return nw_shard(cfg, cell, phases, shard_id)
    if cell["family"] == "H":
        return h_shard(cfg, cell, phases, shard_id)
    raise ValueError(cell["family"])
