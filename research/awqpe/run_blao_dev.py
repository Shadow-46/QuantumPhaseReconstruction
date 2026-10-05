"""BLAO dev run (docs/BLAO_DESIGN.md r3.1 §10; DECISIONS D-037, D-038).

Arms per shard (identical CRN streams, phases and replicates): F-ext, F-bridge (frozen P6 ext_v1_eig_A2 /
bridge_s1_A2, computed by the replica loop) and BL3-ext, BL3-bridge. Rows written:
  final   per (arm, trial): D2 exact-numerator success, U, overlap use;
  trackB  B1: awqpe_bl vs awqpe_ext on the identical F-ext trajectory, eps in {0.9, eps_safe};
  d3      every BL-3 overlap decision with the frozen placement on the same posterior (first one = D3a);
  match   Track A, BL3 vs F at equal U: primary (conservative) and sensitivity brackets (§4.2);
  action  overlap batches.
The frozen P6 code is imported unchanged; the pilot's replica loop (run_blao_pilot, commit 7ab902c) is reused.

Verification (D-037, D-039): the main run is replica-only. Before the pool is launched, ONE shard PER CELL
(n=12 and n=16), pre-selected by generator(master_seed, stable_int("blao_dev_fullverify"), stable_int(cell))
over that cell's shards, is re-run through the actual frozen P6 run_arm and compared bit for bit with the
replica; any mismatch aborts before any shard is scheduled. The check only compares;
it cannot change a trajectory (the replica computation is identical in every shard).

    python -m research.awqpe.run_blao_dev --config research/configs/blao_dev.yaml --dry-run
    python -m research.awqpe.run_blao_dev --config research/configs/blao_dev.yaml --max-workers 4   # the dev run (D-039)
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer, final_residual
from research.awqpe.phases import make_phase_table
from research.awqpe.run_adaptive_overlap import Ctx, run_arm
from research.awqpe.run_blao_pilot import (_assert_identical, blao_arm, continue_path, d2_numerator, equal_u_match,
                                           prior_phase_values)
from research.awqpe.runner.core import REPO_ROOT, common_arguments, load_config, resolve_config, run_sharded
from research.awqpe.sim.seeds import generator, stable_int
from research.awqpe.verification.theory import safe_epsilon

MECHS = ("ext", "bridge")
VARIANT = {"ext": "ext_v1_eig_A2", "bridge": "bridge_s1_A2"}
CLUSTERS_PER_CELL = 6515


def equal_u_match_sensitivity(U_L, N_L, U_F, N_F, best):
    """§4.2 SENSITIVITY bracket (cheaper-arm upper allowance): if U_F <= U_L, F is continued to the first batch with
    U >= U_L (identical to the primary); if U_L < U_F, L is continued to the FIRST batch with U >= U_F, F as is."""
    T = U_L.shape[1]
    cols = np.arange(T)
    uL0, uF0 = U_L[0], U_F[0]
    f_cheaper = uF0 <= uL0
    ge_f = U_F >= uL0[None, :]
    f_up = np.where(ge_f.any(axis=0), np.argmax(ge_f, axis=0), -1)
    ge_l = U_L >= uF0[None, :]
    l_up = np.where(ge_l.any(axis=0), np.argmax(ge_l, axis=0), -1)
    kF = np.where(f_cheaper, f_up, 0)
    kL = np.where(f_cheaper, 0, l_up)
    valid = (kF >= 0) & (kL >= 0)
    kFc, kLc = np.maximum(kF, 0), np.maximum(kL, 0)
    return {"f_cheaper": f_cheaper, "valid": valid, "uL": U_L[kLc, cols], "uF": U_F[kFc, cols], "kL": kLc, "kF": kFc,
            "sL": N_L[kLc, cols] == best, "sF": N_F[kFc, cols] == best}


def build_contexts(cfg, widths, phis, chunk_index):
    """Same seed formula and stream construction as the pilot (experiment_id blao_dev); ext and bridge only."""
    S0, r, A = int(cfg["S0"]), int(cfg["r"]), int(cfg["A"])
    dS, B = S0, len(widths)
    steps = (r - 1) * S0 * B // dS
    seed = int(generator(cfg["master_seed"], stable_int(cfg["experiment_id"]), stable_int("-".join(map(str, widths))), S0, r,
                         stable_int("S0"), chunk_index).integers(0, 2**62))
    L = S0 + int(cfg["stream_multiplier"]) * (steps + A) * dS
    var = {v["label"]: v for v in cfg["variants"]}
    ctx = {m: Ctx(cfg, widths, S0, dS, steps, var[VARIANT[m]], phis, seed, L) for m in MECHS}
    return ctx, seed, steps, A


def shard_trials(cfg, spec):
    R = int(cfg["replicates"])
    phases = pd.DataFrame(spec["phases"])
    meta = phases.loc[phases.index.repeat(R)].reset_index(drop=True)
    meta["replicate_id"] = np.tile(np.arange(R), len(phases))
    return meta


def verify_frozen(ctx, seed, steps, A):
    """FULL verification: the actual frozen P6 run_arm vs the replica, bit for bit (raises AssertionError)."""
    out = {}
    for mech in MECHS:
        p6 = run_arm(ctx[mech], [("eig", "all", steps)], A, seed=seed, record_actions=True, arm="B4")
        st, _ = blao_arm(ctx[mech], "F", steps, A, seed, f"F-{mech}")
        _assert_identical(p6, st, ctx[mech], f"F-{mech}")
        out[f"F-{mech}"] = "bit-identical"
    return out


def blao_dev_shard(cfg: dict, spec: dict) -> pd.DataFrame:
    widths = spec["widths"]
    B, n = len(widths), int(sum(widths))
    meta = shard_trials(cfg, spec)
    phis = meta["phi"].to_numpy()
    T = len(phis)
    ctx, seed, steps, A = build_contexts(cfg, widths, phis, spec["chunk_index"])
    best = best_nbit_integer(phis, n)
    rec = {"score": [], "d3": [], "t_dev": []}
    arms, acts = {}, []
    for mech in MECHS:  # replica-only frozen F (no run_arm call in the main run)
        for mode in ("F", "BL3"):
            name = f"{mode}-{mech}"
            st, a = blao_arm(ctx[mech], mode, steps, A, seed, name, rec=rec if mode == "BL3" else None)
            arms[name] = (st, mech)
            acts += a
    rows = []
    for name, (st, c) in arms.items():
        cx = ctx[c]
        bmask = np.zeros(T, dtype=np.int64)
        for i, (j, _, _) in enumerate(cx.cands):
            bmask |= (st.shots[:, B + i] > 0).astype(np.int64) << j
        rows.append(pd.DataFrame({"trial": np.arange(T), "arm": name, "mechanism": c, "d2_exact": d2_numerator(st.gp.loglik, n, cx.refine) == best,
                                  "total_shots": st.shots.sum(axis=1), "u_queries": st.u, "overlap_u": st.shots[:, B:] @ cx.u[B:],
                                  "n_overlap_batches": st.n_ovl, "overlap_boundary_mask": bmask}))
    final = pd.concat(rows, ignore_index=True)
    final["row_type"] = "final"
    cap = int(cfg["continuation_cap_factor"]) * (steps + A + 2)
    match_rows = []
    for mech in MECHS:
        F_st, _ = arms[f"F-{mech}"]
        L_st, _ = arms[f"BL3-{mech}"]
        UF, NF = continue_path(ctx[mech], F_st, L_st.u.astype(float), seed, f"F-{mech}", cap)
        UL, NL = continue_path(ctx[mech], L_st, F_st.u.astype(float), seed, f"BL3-{mech}", cap)
        for bracket, fn in (("primary_conservative", equal_u_match), ("sensitivity_cheaper_upper", equal_u_match_sensitivity)):
            mt = fn(UL, NL, UF, NF, best)
            match_rows.append(pd.DataFrame({"trial": np.arange(T), "arm": f"BL3-{mech}", "ref_arm": f"F-{mech}", "mechanism": mech,
                                            "bracket": bracket, "f_cheaper": mt["f_cheaper"], "match_valid": mt["valid"],
                                            "u_arm": mt["uL"], "u_ref": mt["uF"], "k_arm": mt["kL"], "k_ref": mt["kF"],
                                            "u_arm_own": L_st.u, "u_ref_own": F_st.u, "s_arm": mt["sL"], "s_ref": mt["sF"],
                                            "d": mt["sL"].astype(int) - mt["sF"].astype(int)}))
    match = pd.concat(match_rows, ignore_index=True)
    match["row_type"] = "match"
    st, cx = arms["F-ext"][0], ctx["ext"]
    tb = []
    for eps_name, eps in (("0.9", 0.9), ("eps_safe", safe_epsilon(widths))):
        ext = {j: (st.counts[B + i], ve, st.shots[:, B + i] > 0, cx.jit[B + i]) for i, (j, _, ve) in enumerate(cx.cands)}
        e_ext = awqpe_ext_decode(st.counts[:B], widths, eps, cx.jit[:B], ext)
        d_bl = awqpe_bl_decode(st.counts[:B], widths, eps, cx.jit[:B], ext, return_details=True)
        d_ex = awqpe_bl_decode(st.counts[:B], widths, eps, cx.jit[:B], ext, mode="ext", return_details=True)
        if not np.array_equal(e_ext, d_ex["estimate"]):
            raise AssertionError("awqpe_bl mode='ext' differs from frozen awqpe_ext (V0 violated)")
        ok_e, ok_b = e_ext == best, d_bl["estimate"] == best
        df = pd.DataFrame({"trial": np.arange(T), "arm": "F-ext", "eps": eps_name, "eps_value": eps, "ext_exact": ok_e, "bl_exact": ok_b,
                           "rescue": ~ok_e & ok_b, "harm": ok_e & ~ok_b, "u_queries": st.u})
        for j in range(B - 1):
            df[f"bl_subst_b{j}"] = d_bl["substituted"][:, j]
            df[f"ext_subst_b{j}"] = d_ex["substituted"][:, j]
            df[f"r_b{j}"] = np.mod(np.ldexp(phis, int(cx.chunks[j + 1].offset)), 1.0)  # analysis-only label; never used by a decoder
        tb.append(df)
    trackb = pd.concat(tb, ignore_index=True)
    trackb["row_type"] = "trackB"
    parts = [final, match, trackb]
    if rec["d3"]:
        d3 = pd.DataFrame(rec["d3"])
        d3["row_type"] = "d3"
        parts.append(d3)
    if acts:
        a = pd.DataFrame(acts)
        a["row_type"] = "action"
        parts.append(a)
    out = pd.concat(parts, ignore_index=True, sort=False)
    m = meta.reset_index().rename(columns={"index": "trial"})[["trial", "phase_id", "stratum", "phi", "replicate_id"]]
    out = out.merge(m, on="trial", how="left")
    out["widths"], out["n"], out["S0"], out["r"], out["A"], out["split"] = "-".join(map(str, widths)), n, int(cfg["S0"]), int(cfg["r"]), A, cfg["split"]
    out["shard_id"], out["shard_seed"] = spec["shard_id"], str(seed)
    return out


def phase_pool(cfg, widths):
    """Deterministic per-stratum allocation (D-038): each stratum drawn with its own count from its own seed domain."""
    alloc = cfg["stratum_allocation"]
    if list(alloc) != list(cfg["strata"]):
        raise ValueError("stratum_allocation must list the strata in config order")
    t = pd.concat([make_phase_table(widths, int(alloc[s]), cfg["split"], int(cfg["master_seed"]), strata=(s,)) for s in cfg["strata"]],
                  ignore_index=True)
    return t


def shards(cfg):
    per = int(cfg["phases_per_shard"])
    out = []
    for widths in cfg["partitions"]:
        t = phase_pool(cfg, widths)
        recs = t[["phase_id", "stratum", "phi"]].to_dict("records")
        w = "-".join(map(str, widths))
        for k in range(math.ceil(len(recs) / per)):
            out.append({"shard_id": f"w{w}_c{k:04d}", "widths": widths, "chunk_index": k, "phases": recs[k * per:(k + 1) * per]})
    return out


def select_verification_shards(cfg, specs):
    """One pre-selected full-verification shard per cell (D-039); depends only on the seed and the shard list."""
    draw = cfg["verification"]["full_verify_draw"]
    out = []
    for widths in cfg["partitions"]:
        w = "-".join(map(str, widths))
        cell = [s for s in specs if s["widths"] == widths]
        i = int(generator(int(cfg["master_seed"]), stable_int(draw), stable_int(w)).integers(0, len(cell)))
        out.append({"cell": w, "shard_id": cell[i]["shard_id"], "index_in_cell": i, "n_shards_in_cell": len(cell),
                    "draw": f"generator({cfg['master_seed']}, stable_int('{draw}'), stable_int('{w}')).integers(0, {len(cell)})"})
    return out


def prior_allocation_pools(config_dir, exclude_experiment_id):
    """Phases of every BLAO config that defines its pool by `stratum_allocation` (blao_dev, blao_test, ...), except
    the config being run. The pilot-era `prior_phase_values` only reads `phases_per_stratum` configs (D-041)."""
    vals, used = [], []
    for p in sorted(Path(config_dir).glob("*.yaml")):
        c = load_config(p)
        if "stratum_allocation" not in c or c.get("experiment_id") == exclude_experiment_id:
            continue
        for w in c["partitions"]:
            vals.append(phase_pool(c, w).phi.to_numpy())
            used.append(f"{p.name}:{w}")
    return (np.concatenate(vals) if vals else np.array([])), used


def fresh_pool_check(specs, cfg=None):
    exp = (cfg or {}).get("experiment_id", "blao_dev")
    config_dir = REPO_ROOT / "research" / "configs"
    prior, used = prior_phase_values(config_dir, exp)
    alloc, used_alloc = prior_allocation_pools(config_dir, exp)
    prior, used = np.concatenate([prior, alloc]), used + used_alloc
    new = np.concatenate([[p["phi"] for p in s["phases"]] for s in specs])
    srt = np.sort(prior)
    idx = np.clip(np.searchsorted(srt, new), 1, len(srt) - 1)
    dmin = float(np.min(np.minimum(np.abs(new - srt[idx - 1]), np.abs(new - srt[idx]))))
    return {"n_new": int(len(new)), "n_new_unique": int(len(np.unique(new))), "n_prior": int(len(prior)), "n_prior_allocation_pools": int(len(alloc)),
            "min_distance": dmin, "pass": dmin > 2.0**-40 and len(np.unique(new)) == len(new), "tables": used}


def pool_summary(cfg, specs):
    out = {}
    for widths in cfg["partitions"]:
        w = "-".join(map(str, widths))
        ph = pd.DataFrame([p for s in specs if s["widths"] == widths for p in s["phases"]])
        n = int(sum(widths))
        ties = int((np.abs(final_residual(ph.phi.to_numpy(), n) - 0.5) < 1e-12).sum())
        out[w] = {"clusters": int(len(ph)), "unique_phase_ids": int(ph.phase_id.nunique()), "by_stratum": ph.stratum.value_counts().reindex(cfg["strata"]).astype(int).to_dict(),
                  "trials": int(len(ph)) * int(cfg["replicates"]), "shards": int(sum(1 for s in specs if s["widths"] == widths)), "exact_numerator_ties": ties}
    return out


def file_hashes(config_path="research/configs/blao_dev.yaml"):
    cfg_rel = Path(config_path).resolve().relative_to(REPO_ROOT).as_posix()
    files = ["research/awqpe/run_blao_dev.py", "research/awqpe/run_blao_pilot.py", "research/awqpe/overlap/blao_signals.py",
             "research/awqpe/decode/awqpe_bl.py", "research/awqpe/run_adaptive_overlap.py", cfg_rel,
             "research/analysis/scripts/summarize_blao_dev.py", "docs/BLAO_DESIGN.md"]
    return {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in files}


def preflight(cfg, specs):
    """Everything checked before any dev trajectory: pool, allocation, guard, verification-shard selection."""
    pool = pool_summary(cfg, specs)
    for w, p in pool.items():
        want = cfg["stratum_allocation"]
        if p["clusters"] != CLUSTERS_PER_CELL or p["unique_phase_ids"] != CLUSTERS_PER_CELL or p["by_stratum"] != {k: int(v) for k, v in want.items()}:
            raise SystemExit(f"pool check failed for cell {w}: {p}")
        if p["exact_numerator_ties"]:
            raise SystemExit(f"exact-numerator ties in cell {w}")
    if int(cfg["replicates"]) != 3:
        raise SystemExit("replicates must be 3")
    guard = fresh_pool_check(specs, cfg)
    if not guard["pass"]:
        raise SystemExit(f"fresh-pool guard failed: {guard['min_distance']}")
    return {"pool": pool, "fresh_pool_guard": guard, "verification_shards": select_verification_shards(cfg, specs)}


def run_full_verification(cfg, spec):
    meta = shard_trials(cfg, spec)
    ctx, seed, steps, A = build_contexts(cfg, spec["widths"], meta["phi"].to_numpy(), spec["chunk_index"])
    result = verify_frozen(ctx, seed, steps, A)  # raises on any mismatch
    return {"shard_id": spec["shard_id"], "shard_seed": str(seed), "trials": int(len(meta)), "result": result, "status": "PASS"}


def main() -> None:
    ap = common_arguments(__doc__, "blao_dev.yaml")
    ap.add_argument("--dry-run", action="store_true", help="pre-flight checks only; no dev trajectory is computed")
    ap.set_defaults(max_workers=4)  # D-039: execution parameter only (n=16 workers peak at ~1.6 GB); never affects results
    args = ap.parse_args()
    cfg = resolve_config(args)
    specs = shards(cfg)
    pf = preflight(cfg, specs)
    if args.dry_run:
        print(json.dumps({k: v for k, v in pf.items() if k != "fresh_pool_guard"} | {"fresh_pool_guard": {k: v for k, v in pf["fresh_pool_guard"].items() if k != "tables"}},
                         indent=1, default=str))
        print("DRY RUN: no dev trajectory computed, no shard scheduled.")
        return
    for v in pf["verification_shards"]:
        vspec = next(s for s in specs if s["shard_id"] == v["shard_id"])
        try:
            v.update(run_full_verification(cfg, vspec))
        except AssertionError as e:
            raise SystemExit(f"ABORT: full frozen-P6 verification failed on {vspec['shard_id']}: {e}")
    run_sharded(args, cfg, specs, blao_dev_shard, extra_manifest={"status": cfg["status"], "preflight": pf, "file_sha256_16": file_hashes(args.config),
                                                                "design": "docs/BLAO_DESIGN.md r3.1 §10", "base_commit": "3372b19",
                                                                "verification": "replica-only main run; full frozen-P6 verification of the pre-selected n=12 and n=16 shards passed before launch"})


if __name__ == "__main__":
    main()
