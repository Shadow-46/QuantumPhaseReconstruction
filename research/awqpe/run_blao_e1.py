"""E1 (DECISIONS D-044): overlap + boundary-local decoding vs extra shots with faithful AWQPE, at equal-or-greater U.

Per trial, on common random numbers (one context per variant; chunk streams identical across variants):
  ARM 1  frozen F-ext (ext_v1_eig_A2) replica, decoded by awqpe_bl (primary) and awqpe_ext;
  ARM 2  the frozen P6 shots-only path baseline_path(ctx_ext, "eig", ..., "B2") matched to U(F-ext) with the frozen
         P6 match_to_target UPPER bracket (comparator gets U >= U(F-ext)), decoded by faithful AWQPE (same eps);
  ARM 3  frozen G-ext (ext_v1_gated_A2) replica decoded by awqpe_ext, with its own upper-bracket shots-only match
         (descriptive only).
D2 on every arm is descriptive. The true phase is used only for the exact-numerator labels after all decisions.
Everything is imported unchanged from frozen code (P6 run_adaptive_overlap, pilot run_blao_pilot, dev run_blao_dev).

Verification (D-044): replica-only main run. Before the pool is launched, one pre-selected shard per cell is re-run
through the actual frozen paths and compared bit for bit: F-ext and G-ext against P6 run_arm, and the shots-only path
against P6 run_arm arm B2 (row `steps`) plus target independence (prefix of the uncapped path). Mismatch aborts.

    python -m research.awqpe.run_blao_e1 --config research/configs/blao_e1.yaml --dry-run
    python -m research.awqpe.run_blao_e1 --config research/configs/blao_e1.yaml --max-workers 4
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe import run_blao_dev as D
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.run_adaptive_overlap import Ctx, baseline_path, match_to_target, run_arm
from research.awqpe.run_blao_pilot import _assert_identical, blao_arm, d2_numerator, phi_to_numerator
from research.awqpe.runner.core import REPO_ROOT, common_arguments, resolve_config, run_sharded
from research.awqpe.sim.seeds import generator, stable_int
from research.awqpe.verification.theory import safe_epsilon

VARIANT = {"ext": "ext_v1_eig_A2", "gated": "ext_v1_gated_A2"}
FAITHFUL = {"0.9": "awqpe", "eps_safe": "awqpe_eps_safe"}  # baseline_path decoder keys (faithful AWQPE)


def build_contexts(cfg, widths, phis, chunk_index):
    """Seed formula and stream construction of the pilot/dev/C-B runs (experiment_id blao_e1); ext and gated."""
    S0, r, A = int(cfg["S0"]), int(cfg["r"]), int(cfg["A"])
    dS, B = S0, len(widths)
    steps = (r - 1) * S0 * B // dS
    seed = int(generator(cfg["master_seed"], stable_int(cfg["experiment_id"]), stable_int("-".join(map(str, widths))), S0, r,
                         stable_int("S0"), chunk_index).integers(0, 2**62))
    L = S0 + int(cfg["stream_multiplier"]) * (steps + A) * dS
    var = {v["label"]: v for v in cfg["variants"]}
    ctx = {m: Ctx(cfg, widths, S0, dS, steps, var[VARIANT[m]], phis, seed, L) for m in VARIANT}
    return ctx, seed, steps, A


def crn_check(ctx):
    """Common random numbers: chunk-block streams and jitter are identical in every arm's context."""
    e, g = ctx["ext"], ctx["gated"]
    return all(np.array_equal(e.streams[b], g.streams[b]) and np.array_equal(e.jit[b], g.jit[b]) for b in range(e.B))


def ext_inputs(cx, st):
    return {j: (st.counts[cx.B + i], ve, st.shots[:, cx.B + i] > 0, cx.jit[cx.B + i]) for i, (j, _, ve) in enumerate(cx.cands)}


def verify_frozen_e1(ctx, seed, steps, A):
    """FULL verification against the actual frozen paths (raises AssertionError on any difference)."""
    out = {}
    for name, c, mode, segs in (("F-ext", "ext", "F", [("eig", "all", steps)]), ("G-ext", "gated", "G", [("lowerhalf_gated", "all", steps)])):
        p6 = run_arm(ctx[c], segs, A, seed=seed, record_actions=True, arm="B4")
        st, _ = blao_arm(ctx[c], mode, steps, A, seed, name)
        _assert_identical(p6, st, ctx[c], name)
        out[name] = "bit-identical to P6 run_arm"
    cx = ctx["ext"]
    final, shots, u_used, _, _ = run_arm(cx, [("eig", "chunks", steps)], 1, seed=seed, arm="B2")
    U_long, S_long, P_long = baseline_path(cx, "eig", np.full(cx.T, np.inf), seed, "B2")
    if U_long.shape[0] <= steps or not np.array_equal(U_long[steps], u_used) or not np.array_equal(S_long[steps], shots.sum(axis=1)):
        raise AssertionError("shots-only path: U or shots at row `steps` differ from P6 run_arm arm B2")
    for d, v in final.items():
        if not np.array_equal(P_long[d][steps], v):
            raise AssertionError(f"shots-only path: decoder {d} at row `steps` differs from P6 run_arm arm B2")
    F, _ = blao_arm(ctx["ext"], "F", steps, A, seed, "F-ext")
    G, _ = blao_arm(ctx["gated"], "G", steps, A, seed, "G-ext")
    U, S, P = baseline_path(cx, "eig", np.maximum(F.u, G.u).astype(float), seed, "B2")
    K = U.shape[0]
    if not (np.array_equal(U, U_long[:K]) and np.array_equal(S, S_long[:K]) and all(np.array_equal(P[d], P_long[d][:K]) for d in P)):
        raise AssertionError("shots-only path depends on its target (not a prefix of the uncapped path)")
    out["shots-only"] = "row `steps` bit-identical to P6 run_arm B2; target-independent prefix"
    return out


def e1_shard(cfg: dict, spec: dict) -> pd.DataFrame:
    widths = spec["widths"]
    B, n = len(widths), int(sum(widths))
    meta = D.shard_trials(cfg, spec)
    phis = meta["phi"].to_numpy()
    T = len(phis)
    ctx, seed, steps, A = build_contexts(cfg, widths, phis, spec["chunk_index"])
    if not crn_check(ctx):
        raise AssertionError("CRN violated: chunk streams differ between arm contexts")
    F, _ = blao_arm(ctx["ext"], "F", steps, A, seed, "F-ext")  # replica-only (no run_arm call in the main run)
    G, _ = blao_arm(ctx["gated"], "G", steps, A, seed, "G-ext")
    U, S, P = baseline_path(ctx["ext"], "eig", np.maximum(F.u, G.u).astype(float), seed, "B2")
    _, hiF = match_to_target(U, F.u.astype(float))
    _, hiG = match_to_target(U, G.u.astype(float))
    vF, vG = hiF >= 0, hiG >= 0
    kF, kG = np.maximum(hiF, 0), np.maximum(hiG, 0)
    cols = np.arange(T)
    best = best_nbit_integer(phis, n)  # evaluation only, after every decision
    cx, cg = ctx["ext"], ctx["gated"]
    rows = []
    for eps_name in ("0.9", "eps_safe"):
        eps = 0.9 if eps_name == "0.9" else safe_epsilon(widths)
        e_ext = awqpe_ext_decode(F.counts[:B], widths, eps, cx.jit[:B], ext_inputs(cx, F))
        d_bl = awqpe_bl_decode(F.counts[:B], widths, eps, cx.jit[:B], ext_inputs(cx, F), return_details=True)
        d_ex = awqpe_bl_decode(F.counts[:B], widths, eps, cx.jit[:B], ext_inputs(cx, F), mode="ext", return_details=True)
        if not np.array_equal(e_ext, d_ex["estimate"]):
            raise AssertionError("awqpe_bl mode='ext' differs from frozen awqpe_ext (V0 violated)")
        g_ext = awqpe_ext_decode(G.counts[:B], widths, eps, cg.jit[:B], ext_inputs(cg, G))
        fa = P[FAITHFUL[eps_name]]
        rows.append(pd.DataFrame({
            "trial": cols, "eps": eps_name, "eps_value": eps,
            "bl_exact_F": d_bl["estimate"] == best, "ext_exact_F": e_ext == best,
            "shots_exact_F": vF & (phi_to_numerator(fa[kF, cols], n) == best), "match_valid_F": vF,
            "u_F": F.u, "u_shots_F": U[kF, cols], "k_F": hiF, "n_overlap_F": F.n_ovl, "shots_total_F": F.shots.sum(axis=1),
            "gext_exact_G": g_ext == best, "shots_exact_G": vG & (phi_to_numerator(fa[kG, cols], n) == best), "match_valid_G": vG,
            "u_G": G.u, "u_shots_G": U[kG, cols], "k_G": hiG, "n_overlap_G": G.n_ovl,
            "d2_exact_F": d2_numerator(F.gp.loglik, n, cx.refine) == best, "d2_exact_G": d2_numerator(G.gp.loglik, n, cg.refine) == best,
            "d2_shots_exact_F": vF & (phi_to_numerator(P["likelihood"][kF, cols], n) == best),
            "d2_shots_exact_G": vG & (phi_to_numerator(P["likelihood"][kG, cols], n) == best),
            "crn_ok": True}))
    out = pd.concat(rows, ignore_index=True)
    out["row_type"] = "e1"
    m = meta.reset_index().rename(columns={"index": "trial"})[["trial", "phase_id", "stratum", "phi", "replicate_id"]]
    out = out.merge(m, on="trial", how="left")
    out["widths"], out["n"], out["S0"], out["r"], out["A"], out["split"] = "-".join(map(str, widths)), n, int(cfg["S0"]), int(cfg["r"]), A, cfg["split"]
    out["shard_id"], out["shard_seed"], out["path_len"] = spec["shard_id"], str(seed), int(U.shape[0])
    return out


def run_full_verification(cfg, spec):
    meta = D.shard_trials(cfg, spec)
    ctx, seed, steps, A = build_contexts(cfg, spec["widths"], meta["phi"].to_numpy(), spec["chunk_index"])
    if not crn_check(ctx):
        raise AssertionError("CRN violated")
    result = verify_frozen_e1(ctx, seed, steps, A)
    return {"shard_id": spec["shard_id"], "shard_seed": str(seed), "trials": int(len(meta)), "result": result, "status": "PASS"}


def file_hashes(config_path):
    cfg_rel = Path(config_path).resolve().relative_to(REPO_ROOT).as_posix()
    files = ["research/awqpe/run_blao_e1.py", "research/awqpe/run_blao_dev.py", "research/awqpe/run_blao_pilot.py",
             "research/awqpe/decode/awqpe_bl.py", "research/awqpe/run_adaptive_overlap.py", cfg_rel,
             "research/analysis/scripts/summarize_blao_e1.py"]
    return {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in files}


def main() -> None:
    ap = common_arguments(__doc__, "blao_e1.yaml")
    ap.add_argument("--dry-run", action="store_true", help="pre-flight checks only; no E1 trajectory is computed")
    ap.set_defaults(max_workers=4)
    args = ap.parse_args()
    cfg = resolve_config(args)
    specs = D.shards(cfg)
    pf = D.preflight(cfg, specs)  # pool counts, stratum allocation, fresh-pool guard (incl. dev/test pools), shard draw
    if args.dry_run:
        print(json.dumps({k: v for k, v in pf.items() if k != "fresh_pool_guard"} | {"fresh_pool_guard": {k: v for k, v in pf["fresh_pool_guard"].items() if k != "tables"}},
                         indent=1, default=str))
        print("DRY RUN: no E1 trajectory computed, no shard scheduled.")
        return
    for v in pf["verification_shards"]:
        vspec = next(s for s in specs if s["shard_id"] == v["shard_id"])
        try:
            v.update(run_full_verification(cfg, vspec))
        except AssertionError as e:
            raise SystemExit(f"ABORT: full frozen-path verification failed on {vspec['shard_id']}: {e}")
    run_sharded(args, cfg, specs, e1_shard, extra_manifest={"status": cfg["status"], "preflight": pf, "file_sha256_16": file_hashes(args.config),
                                                          "design": "docs/DECISIONS.md D-044", "base_commit": "3372b19",
                                                          "verification": "replica-only main run; full frozen-path verification of the pre-selected n=12 and n=16 shards passed before launch"})


if __name__ == "__main__":
    main()
