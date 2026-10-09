"""E-S development pilot (DECISIONS D-048): posterior-free overlap + awqpe_bl vs equal-or-greater-U extra chunk shots.

DEV ONLY. No grid posterior is used anywhere in the arms or the comparator. The classical work per trial is the
O(n)-time stitching decoders. The true phase is used only to score; local_trigger() and the SHOTS path never receive phi.

Per trial, on common random numbers (one stream per block, chunks first):
  CHUNK   8 shots on every chunk;
  STATIC  CHUNK + one O-ext batch (v = 1, 4 shots) at every internal boundary;
  LOCAL   CHUNK + one O-ext batch at boundary j iff chunk j's top-two raw outcomes are adjacent mod M and
          C(t2)/C(t1) >= tau (BLAO design 3.3, tau = 0.5);
  SHOTS   from CHUNK, round-robin batches of 4 over chunks 0..B-1, decoded by faithful AWQPE after every batch.
Matching: upper bracket = first SHOTS point with U >= U(arm) (primary); lower = last point with U <= U(arm).

    python -m research.awqpe.run_es_pilot --config research/configs/es_dev_pilot.yaml --max-workers 4
"""

from __future__ import annotations

import time

import numpy as np
import pandas as pd

from research.awqpe.baseline.awqpe import awqpe_vectorised
from research.awqpe.blocks.geometry import partition_blocks
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.overlap.candidates import overlap_candidates
from research.awqpe.phases import make_phase_table
from research.awqpe.run_adaptive_shots import batch_counts, make_streams
from research.awqpe.runner.core import common_arguments, resolve_config, run_sharded
from research.awqpe.sim.seeds import generator, stable_int
from research.awqpe.verification.theory import safe_epsilon


def local_trigger(chunk_counts, jit, widths, tau):
    """(T, B-1) bool: upper chunk j's top-two raw outcomes adjacent (mod M) and C(t2)/C(t1) >= tau. Counts only."""
    T, out = chunk_counts[0].shape[0], []
    rows = np.arange(T)
    for j in range(len(widths) - 1):
        c = chunk_counts[j].astype(float)
        M = c.shape[1]
        s = c + jit[j]
        t1 = np.argmax(s, axis=1)
        s2 = s.copy()
        s2[rows, t1] = -np.inf
        t2 = np.argmax(s2, axis=1)
        d = (t2 - t1) % M
        ratio = c[rows, t2] / np.maximum(c[rows, t1], 1.0)
        out.append(((d == 1) | (d == M - 1)) & (ratio >= tau))
    return np.stack(out, axis=1)


def shard_specs(cfg):
    out = []
    for widths in cfg["partitions"]:
        t = make_phase_table(widths, int(cfg["per_stratum"]), cfg["split"], int(cfg["master_seed"]), strata=tuple(cfg["strata"]))
        recs = t[["phase_id", "stratum", "phi"]].to_dict("records")
        per, w = int(cfg["phases_per_shard"]), "-".join(map(str, widths))
        for k in range((len(recs) + per - 1) // per):
            out.append({"shard_id": f"w{w}_c{k:04d}", "widths": widths, "chunk_index": k, "phases": recs[k * per:(k + 1) * per]})
    return out


def es_shard(cfg: dict, spec: dict) -> pd.DataFrame:
    widths = [int(m) for m in spec["widths"]]
    B, n = len(widths), int(sum(widths))
    R = int(cfg["replicates"])
    phases = pd.DataFrame(spec["phases"])
    meta = phases.loc[phases.index.repeat(R)].reset_index(drop=True)
    meta["replicate_id"] = np.tile(np.arange(R), len(phases))
    phis = meta["phi"].to_numpy()
    T = len(phis)
    seed = int(generator(cfg["master_seed"], stable_int(cfg["experiment_id"]), stable_int("-".join(map(str, widths))),
                         spec["chunk_index"]).integers(0, 2**62))
    chunks = partition_blocks(widths)
    cands = overlap_candidates(widths, "ext", v=1)
    specs = chunks + [c[1] for c in cands]
    Sc, dS = int(cfg["chunk_shots"]), int(cfg["batch"])
    L = Sc + dS * int(cfg["max_extra_batches_per_chunk"])
    streams = make_streams(phis, specs, L, generator(seed, 1))  # chunks first (same construction as the frozen P6 Ctx)
    jrng = generator(seed, 2)
    jit = [jrng.random((T, s.M)) * 0.5 for s in specs]
    u = np.array([s.u_queries_per_shot for s in specs], dtype=np.int64)
    zero = np.zeros(T, dtype=np.int64)
    chunk = [batch_counts(streams[b], zero, Sc, specs[b].M) for b in range(B)]
    for b in range(B):  # CRN check: CHUNK state = first Sc entries of each chunk stream
        direct = np.stack([np.bincount(streams[b][t, :Sc], minlength=specs[b].M) for t in range(T)])
        if not np.array_equal(direct, chunk[b]):
            raise AssertionError("CRN: CHUNK counts are not the first stream entries")
    ovl = [batch_counts(streams[B + i], zero, dS, specs[B + i].M) for i in range(B - 1)]
    t0 = time.perf_counter()
    trig = {"STATIC": np.ones((T, B - 1), dtype=bool), "LOCAL": local_trigger(chunk, jit[:B], widths, float(cfg["local_tau"]))}
    U_chunk = np.full(T, Sc * int(u[:B].sum()), dtype=np.int64)
    U_arm = {a: U_chunk + (m * (dS * u[B:])[None, :]).sum(axis=1) for a, m in trig.items()}
    # SHOTS path (posterior-free round robin), decoded by faithful AWQPE after every batch
    eps_vals = {"0.9": 0.9, "eps_safe": safe_epsilon(widths)}
    counts = [c.copy() for c in chunk]
    shots = np.full((T, B), Sc, dtype=np.int64)
    Upath = [U_chunk.copy()]
    Dpath = {e: [awqpe_vectorised(counts, widths, v, jitter=jit[:B])["estimate"]] for e, v in eps_vals.items()}
    goal = int(max(U_arm["STATIC"].max(), U_arm["LOCAL"].max()))
    step = 0
    while Upath[-1].min() < goal:
        b = step % B
        if shots[0, b] + dS > L:
            raise AssertionError("stream cap reached before the U goal")
        counts[b] = counts[b] + batch_counts(streams[b], shots[:, b], dS, specs[b].M)
        shots[:, b] += dS
        Upath.append(Upath[-1] + dS * u[b])
        for e, v in eps_vals.items():
            Dpath[e].append(awqpe_vectorised(counts, widths, v, jitter=jit[:B])["estimate"])
        step += 1
    Upath = np.array(Upath)
    t_shots = time.perf_counter() - t0
    best = best_nbit_integer(phis, n)  # evaluation only, after every decision
    cols = np.arange(T)
    rows = []
    for e, v in eps_vals.items():
        none = {j: (np.zeros_like(ovl[j]), 1, np.zeros(T, dtype=bool), jit[B + j]) for j in range(B - 1)}
        if not np.array_equal(awqpe_bl_decode(chunk, widths, v, jit[:B], none), awqpe_vectorised(chunk, widths, v, jitter=jit[:B])["estimate"]):
            raise AssertionError("V1 violated: awqpe_bl without O-ext shots differs from faithful AWQPE")
        faithful_chunk = awqpe_vectorised(chunk, widths, v, jitter=jit[:B])["estimate"] == best
        P = np.array(Dpath[e])
        for arm, m in trig.items():
            ext = {j: (np.where(m[:, j:j + 1], ovl[j], 0), 1, m[:, j], jit[B + j]) for j in range(B - 1)}
            t1 = time.perf_counter()
            bl = awqpe_bl_decode(chunk, widths, v, jit[:B], ext)
            t_bl = (time.perf_counter() - t1) / T
            ex = awqpe_ext_decode(chunk, widths, v, jit[:B], ext)
            ge = Upath >= U_arm[arm][None, :]
            le = Upath <= U_arm[arm][None, :]
            k_up = np.where(ge.any(axis=0), np.argmax(ge, axis=0), -1)
            k_lo = np.where(le.any(axis=0), Upath.shape[0] - 1 - np.argmax(le[::-1], axis=0), -1)
            rows.append(pd.DataFrame({
                "trial": cols, "eps": e, "eps_value": v, "arm": arm, "n_ovl": m.sum(axis=1),
                "u_arm": U_arm[arm], "bl_exact": bl == best, "ext_exact": ex == best, "chunk_faithful_exact": faithful_chunk,
                "valid_up": k_up >= 0, "k_up": k_up, "u_shots_up": Upath[np.maximum(k_up, 0), cols],
                "shots_exact_up": (k_up >= 0) & (P[np.maximum(k_up, 0), cols] == best),
                "valid_lo": k_lo >= 0, "k_lo": k_lo, "u_shots_lo": Upath[np.maximum(k_lo, 0), cols],
                "shots_exact_lo": (k_lo >= 0) & (P[np.maximum(k_lo, 0), cols] == best),
                "sec_bl_decode_per_trial": t_bl}))
    out = pd.concat(rows, ignore_index=True)
    m = meta.reset_index().rename(columns={"index": "trial"})[["trial", "phase_id", "stratum", "phi", "replicate_id"]]
    out = out.merge(m, on="trial", how="left")
    out["widths"], out["n"], out["shard_id"], out["shard_seed"] = "-".join(map(str, widths)), n, spec["shard_id"], str(seed)
    out["sec_shots_path_per_trial"] = t_shots / T
    if n == 12 and spec["chunk_index"] == 0:
        _check_against_frozen_p6(cfg, widths, phis, seed, L, Upath, Dpath, Sc, dS)
    return out


def _check_against_frozen_p6(cfg, widths, phis, seed, L, Upath, Dpath, Sc, dS):
    """Implementation check 3 (D-048): the SHOTS path equals the frozen P6 baseline_path(policy='uniform') at n = 12."""
    from research.awqpe.run_adaptive_overlap import Ctx, baseline_path
    ctx = Ctx(cfg, widths, Sc, dS, len(widths), {"mechanism": "ext", "v": 1, "label": "es_check"}, phis, seed, L)
    U, _, P = baseline_path(ctx, "uniform", np.full(len(phis), float(Upath[-1].max())), seed, "B1")
    K = min(U.shape[0], Upath.shape[0])
    n = sum(widths)
    if not np.array_equal(U[:K], Upath[:K]):
        raise AssertionError("SHOTS path U differs from frozen P6 baseline_path(uniform)")
    for e, key in (("0.9", "awqpe"), ("eps_safe", "awqpe_eps_safe")):
        if not np.array_equal(np.round(P[key][:K] * 2**n).astype(np.int64), np.array(Dpath[e])[:K]):
            raise AssertionError(f"SHOTS path faithful decode ({e}) differs from frozen P6 baseline_path(uniform)")


def main() -> None:
    ap = common_arguments(__doc__, "es_dev_pilot.yaml")
    ap.set_defaults(max_workers=4)
    args = ap.parse_args()
    cfg = resolve_config(args)
    specs = shard_specs(cfg)
    run_sharded(args, cfg, specs, es_shard, extra_manifest={"design": "docs/DECISIONS.md D-048", "status": cfg["status"]})


if __name__ == "__main__":
    main()
