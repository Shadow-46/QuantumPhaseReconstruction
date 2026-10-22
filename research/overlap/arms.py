"""Stage 2 (DECISIONS D-060) arm harness: every arm and comparator of one shard on common random numbers.

This is evaluation-side harness code: it owns the simulator (truth) and scores outcomes. The policies it calls
(allocate.Informed, allocate.rho_rule, round-robin) and the decoders (trellis, stitch, frozen AWQPE decoders) receive
counts and designs only.

Arms (from the shared BASE state: 8 shots per chunk; every extra batch is 4 shots):
  BASE     chunks only
  EXT      + one O-ext (K-m, m+1) batch at every boundary K
  SH1/SH2  + one shifted (K-m+t, m) batch at every boundary (t = 1, 2; SH2 needs m >= 3)
  RHO      + an O-ext batch only where rho_rule(BASE counts) says overlap
  INF      Informed (D_alloc) over chunks + all O-ext + all t = 1 windows until U >= U(EXT)
Comparators: RR (round-robin chunk batches) and SI (Informed over chunks), run until U >= the trial's largest arm U.
Informed policies make at most cap = informed_cap_per_chunk * B decisions per trial, then continue round-robin.
"""

from __future__ import annotations

import time

import numpy as np
import pandas as pd

from research.awqpe.model.noise import NoiseSpec
from research.awqpe.sim.seeds import generator, stable_int
from research.overlap import geometry as G
from research.overlap.allocate import Informed, rho_rule
from research.overlap.sim import Simulator, match_brackets
from research.overlap.stitch import stitch_top2
from research.overlap.trellis import Trellis

ARMS = ("BASE", "EXT", "SH1", "SH2", "RHO", "INF")
OVERLAP_ARMS = ("EXT", "SH1", "SH2", "RHO", "INF")
COMPARATORS = ("RR", "SI")
DECODE_BATCH = 25


# ---------------------------------------------------------------------- geometry and noise of a cell
def cell_windows(n: int, m: int) -> dict:
    """Chunks, boundaries and the overlap windows at each boundary K for [m]^B."""
    chunks = list(G.disjoint(n, m).windows)
    Ks = [c.offset for c in chunks[1:]]
    out = {"chunks": chunks, "K": Ks, "ext": [G.window(K - m, m + 1, "ext") for K in Ks]}
    for t in (1, 2):
        out[f"sh{t}"] = [G.window(K - m + t, m, "bridge") for K in Ks] if t < m else []
    return out


def noise_spec(setting: dict | None, n: int, m: int) -> NoiseSpec | None:
    if not setting:
        return None
    if "readout" in setting:
        p = float(setting["readout"])
        return NoiseSpec(readout_p01=p, readout_p10=p)
    if "jitter" in setting:
        return NoiseSpec(jitter_sigma=float(setting["jitter"]), jitter_mode="fixed")
    if "depol_lambda_top" in setting:
        q_top = (1 << (n - m)) * ((1 << m) - 1)
        return NoiseSpec(depol_gamma=float(-np.log1p(-float(setting["depol_lambda_top"])) / q_top), depol_mode="per_query")
    raise ValueError(f"unknown noise setting {setting}")


# ---------------------------------------------------------------------- helpers
def _decode(windows, counts, n, D, noise) -> np.ndarray:
    tr = Trellis(list(windows), D, noise, n=n)
    T = counts[0].shape[0]
    out = np.empty(T, dtype=np.int64)
    for a in range(0, T, DECODE_BATCH):
        sl = slice(a, min(T, a + DECODE_BATCH))
        out[sl] = tr.cell_map([c[sl] for c in counts])[0]
    return out


def _q(windows) -> np.ndarray:
    return np.array([w.u_queries_per_shot for w in windows], dtype=np.int64)


def informed_path(windows, n, sim: Simulator, S_init: np.ndarray, target: np.ndarray, batch: int, cap: int, D: int,
                  noise, chunk_idx):
    """Greedy Informed allocation over `windows` (caller order) from shots S_init (T, W) until U >= target per trial.

    After `cap` decisions a trial continues round-robin over chunk_idx. Returns (shots path (K+1, T, W),
    U path (K+1, T), number of round-robin fallback batches per trial)."""
    T, W = S_init.shape
    d = G.mixed(n, windows)
    inv = [windows.index(w) for w in d.windows]  # design index -> caller index
    pol = Informed(d, D=D, noise=noise)
    q = _q(windows)
    S = S_init.copy()
    counts = [sim.prefix_counts(w, S[:, i]) for i, w in enumerate(windows)]
    paths, U = [S.copy()], [S @ q]
    decisions = np.zeros(T, dtype=np.int64)
    rr = np.zeros(T, dtype=np.int64)
    fallback = np.zeros(T, dtype=np.int64)
    while True:
        active = np.flatnonzero(U[-1] < target)
        if active.size == 0:
            break
        choice = np.empty(active.size, dtype=np.int64)
        use_inf = decisions[active] < cap
        if use_inf.any():
            sub = [counts[inv[j]][active[use_inf]] for j in range(W)]  # design order, counts only
            choice[use_inf] = [inv[p] for p in pol.choose(sub)]
        if (~use_inf).any():
            rest = active[~use_inf]
            choice[~use_inf] = np.asarray(chunk_idx)[rr[rest] % len(chunk_idx)]
            rr[rest] += 1
            fallback[rest] += 1
        decisions[active] += 1
        for i in np.unique(choice):
            rows = active[choice == i]
            S[rows, i] += batch
            counts[i][rows] = sim.prefix_counts(windows[i], S[:, i])[rows]
        paths.append(S.copy())
        U.append(S @ q)
    return np.stack(paths), np.stack(U), fallback


def _stitch_used(windows, counts, n, noise) -> np.ndarray:
    """stitch_top2 on the windows that received shots in each trial (trials grouped by that pattern)."""
    T = counts[0].shape[0]
    used = np.stack([c.sum(axis=1) > 0 for c in counts], axis=1)
    out = np.empty(T, dtype=np.int64)
    pats, inv = np.unique(used, axis=0, return_inverse=True)
    for p, pat in enumerate(pats):
        rows = np.flatnonzero(inv.ravel() == p)
        wins = [w for w, u in zip(windows, pat) if u]
        d = G.mixed(n, wins)
        cs = [counts[windows.index(w)][rows] for w in d.windows]
        out[rows] = stitch_top2(d, cs, noise=noise)
    return out


def rr_path(chunks, S0: int, target: np.ndarray, batch: int):
    """Round-robin chunk batches from S0 until U >= target for every trial (one path shared by all trials)."""
    T, B = len(target), len(chunks)
    q = _q(chunks)
    S = np.full((T, B), S0, dtype=np.int64)
    paths, U = [S.copy()], [S @ q]
    step = 0
    while (U[-1] < target).any():
        S[:, step % B] += batch
        paths.append(S.copy())
        U.append(S @ q)
        step += 1
    return np.stack(paths), np.stack(U)


def _setup(cfg, cell, phases):
    m, n = int(cell["m"]), int(cell["n"])
    noise = noise_spec(cell.get("setting"), n, m)
    cw = cell_windows(n, m)
    B = len(cw["chunks"])
    keys = [stable_int(f"{m}x{B}:{p}") for p in phases["phase_id"]]
    sim = Simulator(n, int(cfg["master_seed"]), keys, phases=phases["phi"].to_numpy(), noise=noise)
    return m, n, noise, cw, B, sim


def _si_path(cfg, sim, cw, n, noise, target):
    chunks, B = cw["chunks"], len(cw["chunks"])
    cap = int(cfg["informed_cap_per_chunk"]) * B
    S0 = np.full((sim.T, B), int(cfg["chunk_shots"]), dtype=np.int64)
    return informed_path(chunks, n, sim, S0, target, int(cfg["batch"]), cap, int(cfg["D_alloc"]), noise, list(range(B)))


# ---------------------------------------------------------------------- one shard
def run_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    """All arms, comparators and decoders for one shard. cell: {"m", "n", "noise" (name or None), "setting"}."""
    from research.awqpe.baseline.awqpe import awqpe_vectorised
    from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
    from research.awqpe.verification.theory import safe_epsilon
    from research.overlap.chernoff import boundary_candidates, e_star, rho

    t_start = time.perf_counter()
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    D, Da, S0, dS = int(cfg["D_decode"]), int(cfg["D_alloc"]), int(cfg["chunk_shots"]), int(cfg["batch"])
    chunks, Ks, widths = cw["chunks"], cw["K"], [m] * B
    cap = int(cfg["informed_cap_per_chunk"]) * B
    T = sim.T
    rows_ix = np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()  # evaluator only
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    U_base = int(S0 * _q(chunks).sum())

    # ---- fixed overlap arms
    arm_win, arm_cnt, U = {"BASE": chunks}, {"BASE": base}, {"BASE": full(U_base)}
    for arm, key in (("EXT", "ext"), ("SH1", "sh1"), ("SH2", "sh2")):
        if cw[key]:
            arm_win[arm] = chunks + cw[key]
            arm_cnt[arm] = base + [sim.prefix_counts(w, full(dS)) for w in cw[key]]
            U[arm] = full(U_base + dS * int(_q(cw[key]).sum()))
    # ---- RHO: the theory rule on the BASE posterior
    jitter_or_readout = noise is not None and (noise.jitter_sigma > 0 or noise.readout_p01 > 0)
    es = e_star(m, "ext", noise if jitter_or_readout else None)
    rr_ = rho_rule(G.Design(n, tuple(chunks)), base, D=Da, noise=noise, estar={K: es for K in Ks})
    use = np.stack([rr_[K] for K in Ks], axis=1)  # (T, B-1)
    arm_win["RHO"] = chunks + cw["ext"]
    arm_cnt["RHO"] = base + [sim.prefix_counts(w, np.where(use[:, j], dS, 0)) for j, w in enumerate(cw["ext"])]
    U["RHO"] = U_base + (use * (dS * _q(cw["ext"]))[None, :]).sum(axis=1)
    # ---- INF: informed over chunks + O-ext + t = 1 windows, to U >= U(EXT)
    t0 = time.perf_counter()
    inf_w = chunks + cw["ext"] + cw["sh1"]
    S_init = np.zeros((T, len(inf_w)), dtype=np.int64)
    S_init[:, :B] = S0
    P_inf, U_inf, fb_inf = informed_path(inf_w, n, sim, S_init, U["EXT"], dS, cap, Da, noise, list(range(B)))
    S_inf = P_inf[-1]
    arm_win["INF"] = inf_w
    arm_cnt["INF"] = [sim.prefix_counts(w, S_inf[:, i]) for i, w in enumerate(inf_w)]
    U["INF"] = U_inf[-1]
    t_inf = time.perf_counter() - t0
    # ---- comparators to the largest arm U of each trial
    target = np.max(np.stack([U[a] for a in U]), axis=0)
    t0 = time.perf_counter()
    P_rr, U_rr = rr_path(chunks, S0, target, dS)
    P_si, U_si, fb_si = _si_path(cfg, sim, cw, n, noise, target)
    t_paths = time.perf_counter() - t0
    paths = {"RR": (P_rr, U_rr), "SI": (P_si, U_si)}

    # ---- decoding
    t0 = time.perf_counter()
    rows = {"shard_id": shard_id, "m": m, "n": n, "noise": cell.get("noise") or "ideal", "trial": rows_ix,
            "phase_id": phases["phase_id"].to_numpy(), "stratum": phases["stratum"].to_numpy(), "best": best,
            "n_rho_ext": use.sum(axis=1), "inf_fallback": fb_inf, "si_fallback": fb_si,
            "inf_ext_shots": S_inf[:, B:B + len(cw["ext"])].sum(axis=1), "inf_sh1_shots": S_inf[:, B + len(cw["ext"]):].sum(axis=1),
            "inf_chunk_extra_shots": S_inf[:, :B].sum(axis=1) - S0 * B}
    for arm in arm_win:
        rows[f"U_{arm}"] = U[arm]
        rows[f"ok_{arm}_trellis"] = _decode(arm_win[arm], arm_cnt[arm], n, D, noise) == best
        if arm != "BASE":
            rows[f"ok_{arm}_stitch"] = _stitch_used(arm_win[arm], arm_cnt[arm], n, noise) == best
    jr = generator(int(cfg["master_seed"]), stable_int("awqpe-jitter"), stable_int(shard_id))
    jit = [jr.random((T, c.M)) * 0.5 for c in chunks]
    ejit = [jr.random((T, w.M)) * 0.5 for w in cw["ext"]]
    epss = {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}
    ext = {j: (arm_cnt["EXT"][B + j], 1, np.ones(T, dtype=bool), ejit[j]) for j in range(B - 1)}
    for e, v in epss.items():
        rows[f"ok_EXT_bl_{e}"] = awqpe_bl_decode(base, widths, v, jit, ext) == best
        rows[f"ok_BASE_faith_{e}"] = awqpe_vectorised(base, widths, v, jitter=jit)["estimate"] == best
    for C, (P, Up) in paths.items():
        for X in [a for a in OVERLAP_ARMS if a in U]:
            lo, up = match_brackets(Up, U[X])
            rows[f"valid_{C}_{X}"] = up >= 0
            ku = np.maximum(up, 0)
            rows[f"U_{C}_{X}"] = Up[ku, rows_ix]
            S_m = P[ku, rows_ix]  # (T, B) chunk shots at the match
            cc = [sim.prefix_counts(c, S_m[:, b]) for b, c in enumerate(chunks)]
            rows[f"ok_{C}_{X}_trellis"] = (up >= 0) & (_decode(chunks, cc, n, D, noise) == best)
            if X == "EXT":
                for e, v in epss.items():
                    rows[f"ok_{C}_EXT_faith_{e}"] = (up >= 0) & (awqpe_vectorised(cc, widths, v, jitter=jit)["estimate"] == best)
                kl = np.maximum(lo, 0)
                S_l = P[kl, rows_ix]
                cl = [sim.prefix_counts(c, S_l[:, b]) for b, c in enumerate(chunks)]
                rows[f"valid_lo_{C}_EXT"] = lo >= 0
                rows[f"U_lo_{C}_EXT"] = Up[kl, rows_ix]
                rows[f"ok_lo_{C}_EXT_trellis"] = (lo >= 0) & (_decode(chunks, cl, n, D, noise) == best)
    t_dec = time.perf_counter() - t0
    # ---- theory check (evaluator side): the hardest boundary and the section 4 preference at its true r
    t0 = time.perf_counter()
    r = np.stack([sim.deltas(K) for K in Ks], axis=1)  # frac(2^K phi), (T, B-1)
    hard = np.argmin(np.abs(r - 0.5), axis=1)
    rows["hard_boundary"] = np.asarray(Ks)[hard]
    rows["hard_abs_r_half"] = np.abs(r[rows_ix, hard] - 0.5)
    d_ext = G.Design(n, tuple(chunks + cw["ext"]))
    pref = []
    for t in range(T):
        K, rt = Ks[hard[t]], float(r[t, hard[t]])
        ch, ov = boundary_candidates(d_ext, K)
        pref.append(rho(ov[0], K, rt, noise) > rho(ch, K, rt, noise))
    rows["pred_ext_preferred_hard"] = np.array(pref)
    t_theory = time.perf_counter() - t0
    out = pd.DataFrame(rows)
    out["sec_total"] = time.perf_counter() - t_start
    out["sec_inf"], out["sec_paths"], out["sec_decode"], out["sec_theory"] = t_inf, t_paths, t_dec, t_theory
    return out


def d20_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    """D = 20 versus D_decode on EXT and on SHOTS-INF at the EXT match (descriptive convergence check)."""
    m, n, noise, cw, B, sim = _setup(cfg, cell, phases)
    S0, dS, T = int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks = cw["chunks"]
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_cnt = base + [sim.prefix_counts(w, full(dS)) for w in cw["ext"]]
    U_ext = full(int(S0 * _q(chunks).sum() + dS * _q(cw["ext"]).sum()))
    P, Up, _ = _si_path(cfg, sim, cw, n, noise, U_ext)
    _, up = match_brackets(Up, U_ext)
    S_m = P[np.maximum(up, 0), np.arange(T)]
    si_cnt = [sim.prefix_counts(c, S_m[:, b]) for b, c in enumerate(chunks)]
    best = sim.best()
    out = {"shard_id": shard_id, "m": m, "n": n, "trial": np.arange(T), "stratum": phases["stratum"].to_numpy()}
    for D in (int(cfg["D_decode"]), 20):
        out[f"EXT_D{D}"] = _decode(chunks + cw["ext"], ext_cnt, n, D, noise)
        out[f"SI_EXT_D{D}"] = _decode(chunks, si_cnt, n, D, noise)
        from research.overlap.likelihood import _table
        _table.cache_clear()
    df = pd.DataFrame(out)
    df["best"] = best
    return df
