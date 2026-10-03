"""BLAO minimal stochastic pilot (docs/BLAO_DESIGN.md r3.1 §7). INSTRUMENTATION / FEASIBILITY ONLY.

Trajectory arms (12): REF (P5 eig shots), F-ext / F-bridge (frozen P6 ext_v1_eig_A2 / bridge_s1_A2),
BL3-ext / BL3-bridge, T-ext / T-bridge (replayed-timing diagnostic), BL2-ext / BL2-bridge, BL1-ext / BL1-bridge,
G-ext (frozen P6 ext_v1_gated_A2). Decoders: D2 (exact numerator, primary for Track A); faithful AWQPE,
awqpe_ext and awqpe_bl (Track B, on identical trajectories).

Frozen code paths: the frozen P6 `run_arm` is CALLED (unchanged) for REF, F-ext, F-bridge and G-ext; a replica
loop (`blao_arm`) reproduces those four bit for bit (asserted per shard; the shard aborts otherwise) and supplies
the internal state needed for the BLAO arms, equal-U continuations and Track-B decoding.

r3.1 implementation interpretation for BL-1/BL-2 timing; the design specifies tau-triggered arms but does not
explicitly define their timing rule (user decision 2026-10-03): at each eligible overlap decision (overlap budget
left and >= 1 eligible candidate) compute the score; it fires at boundary j when s_j > tau (tau1 = 0.5, tau2 = 0.25);
if several boundaries qualify the highest-scoring eligible one is taken; otherwise the frozen chunk-shot action.

    python -m research.awqpe.run_blao_pilot --config research/configs/blao_pilot.yaml [--max-workers N]
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe.allocation.eig_cached import eig_cell_support
from research.awqpe.allocation.policies import AllocationState
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.decode.likelihood import GridPosterior
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.overlap.blao_signals import bl1_scores, bl2_scores, bl3_scores
from research.awqpe.phases import make_phase_table
from research.awqpe.run_adaptive_overlap import Ctx, baseline_path, lowerhalf_candidates, match_to_target, run_arm
from research.awqpe.run_adaptive_shots import batch_counts
from research.awqpe.runner.core import REPO_ROOT, common_arguments, load_config, resolve_config, run_sharded
from research.awqpe.sim.seeds import generator, stable_int
from research.awqpe.verification.theory import safe_epsilon

FROZEN_ARM_KEY = {"F": "B4", "G": "B4", "REF": "B2"}  # P6 arm keys -> identical P6 random streams


def d2_numerator(loglik, n, refine):
    """N_hat = floor(2^n phi_hat + 1/2) mod 2^n with phi_hat = argmax / G, G = 2^(n+refine) (exact integer arithmetic)."""
    g = np.argmax(loglik, axis=1).astype(np.int64)
    return ((g + (1 << (refine - 1))) >> refine) % (1 << n)


def phi_to_numerator(phi_hat, n):
    """floor(2^n phi_hat + 1/2) mod 2^n for decoder outputs given as fractions."""
    return np.mod(np.floor(np.ldexp(np.asarray(phi_hat, dtype=float), n) + 0.5), 1 << n).astype(np.int64)


class ArmState:
    def __init__(self, ctx, seed, arm_key, place_key):
        T, B, Btot = ctx.T, ctx.B, ctx.Btot
        self.shots = np.zeros((T, Btot), dtype=np.int64)
        self.shots[:, :B] = ctx.S0
        self.counts = [batch_counts(ctx.streams[b], np.zeros(T, dtype=np.int64), ctx.S0, ctx.specs[b].M) if b < B
                       else np.zeros((T, ctx.specs[b].M), dtype=np.int64) for b in range(Btot)]
        self.gp = GridPosterior(ctx.n, T, ctx.refine)
        for b in range(B):
            self.gp.add_counts(ctx.specs[b], self.counts[b])
        self.u = self.shots @ ctx.u
        self.n_ovl = np.zeros(T, dtype=np.int64)
        self.prng = generator(seed, stable_int(arm_key), 11)  # identical to the frozen P6 arm stream
        self.place_rng = generator(seed, stable_int(place_key), 13)  # separate stream: BLAO placement tie-breaks only
        self.step = 0


def _apply(ctx, st, chosen, ok, actions, label):
    dS, B = ctx.dS, ctx.B
    for b in np.unique(chosen[ok]):
        m = ok & (chosen == b)
        d = batch_counts(ctx.streams[b], np.minimum(st.shots[:, b], ctx.L - dS), dS, ctx.specs[b].M)
        d[~m] = 0
        st.counts[b] += d
        st.shots[m, b] += dS
        st.gp.add_counts(ctx.specs[b], d)
        st.u[m] += dS * ctx.u[b]
        if b >= B:
            st.n_ovl[m] += 1
            for t in np.flatnonzero(m):
                actions.append({"arm": label, "trial": int(t), "step": st.step, "boundary": int(ctx.cands[b - B][0]),
                                "block": int(b), "u_batch": int(dS * ctx.u[b]), "shots_batch": int(dS)})


def _record_scores(rec, label, signal, ctx, st, t, scores, elig, fired, parts=None):
    top1 = [int(np.argmax(st.counts[i][t] + ctx.jit[i][t])) for i in range(ctx.B)]
    for i, (j, _, _) in enumerate(ctx.cands):
        row = {"arm": label, "signal": signal, "trial": int(t), "step": st.step, "boundary": int(j), "score": float(scores[i]),
               "eligible": bool(elig[i]), "fired": int(fired == j)}
        for c in range(ctx.B):
            row[f"raw{c}"] = top1[c] if c >= j else -1  # raw readings of chunks j..B-1 (D1 features)
        if parts is not None:
            row["p_up"], row["p_low"] = float(parts[0][j]), float(parts[1][j])
        rec["score"].append(row)


def blao_arm(ctx, mode, steps, A, seed, label, tau=None, f_steps=None, rec=None):
    """mode in {REF, F, G, BL3, T, BL1, BL2}. `rec` (passive instrumentation) never feeds back into decisions."""
    T, B, Btot = ctx.T, ctx.B, ctx.Btot
    st = ArmState(ctx, seed, FROZEN_ARM_KEY.get(mode, "B4"), f"{label}|place")
    actions = []
    rows = np.arange(T)
    for it in range(steps):
        E = np.zeros((T, Btot), dtype=bool)
        E[:, :B] = True
        if mode != "REF":
            E[:, B:] = (st.n_ovl < A)[:, None]
        if mode == "G":
            E[:, B:] &= lowerhalf_candidates(ctx, st.counts)
        E &= st.shots + ctx.dS <= ctx.L
        sig, _ = eig_cell_support(AllocationState(ctx.specs, ctx.n, st.counts, st.shots, st.gp.loglik, ctx.G, 0, st.prng, st.step))
        noisy = np.where(E, sig, -np.inf) + st.prng.random(sig.shape) * 1e-12  # the frozen P6 draw, every step, every mode
        frozen = np.argmax(noisy, axis=1)  # frozen global rule (B4 / G / REF)
        chunk_choice = np.argmax(noisy[:, :B], axis=1)  # frozen chunk-shot action
        chosen = frozen
        if mode in ("BL3", "T"):
            elig_c = E[:, B:]
            if mode == "BL3":
                ovl_step = frozen >= B  # WHEN: the frozen global rule
                base = frozen
            else:
                wanted = np.array([(t, st.step) in f_steps for t in range(T)])  # WHEN: F's recorded step indices
                ovl_step = wanted & elig_c.any(axis=1)
                base = chunk_choice
                if rec is not None:
                    for t in np.flatnonzero(wanted & ~ovl_step):
                        rec["t_dev"].append({"arm": label, "trial": int(t), "step": st.step})
            chosen = base
            if ovl_step.any():
                I = bl3_scores(st.gp.loglik, ctx.G, ctx.chunks, ctx.cands, st.place_rng)
                pick = np.argmax(np.where(elig_c, I, -np.inf) + st.place_rng.random(I.shape) * 1e-12, axis=1)  # WHERE
                chosen = np.where(ovl_step, B + pick, base)
                if rec is not None:
                    for t in np.flatnonzero(ovl_step):
                        rec["d3"].append({"arm": label, "trial": int(t), "step": st.step, "frozen_choice_block": int(frozen[t]),
                                          "frozen_boundary": int(ctx.cands[frozen[t] - B][0]) if frozen[t] >= B else -1,
                                          "bl3_boundary": int(ctx.cands[pick[t]][0])})
                        _record_scores(rec, label, "BL3", ctx, st, t, I[t], elig_c[t], fired=int(ctx.cands[pick[t]][0]))
        elif mode in ("BL1", "BL2"):
            elig_c = E[:, B:]
            decide = (st.n_ovl < A) & elig_c.any(axis=1)
            parts = None
            if mode == "BL1":
                s = bl1_scores(st.counts[:B], ctx.jit[:B], ctx.widths)
            else:
                s, p_up, p_low = bl2_scores(st.counts[:B], ctx.widths, return_parts=True)
                parts = (p_up, p_low)
            sc = s[:, [c[0] for c in ctx.cands]]  # one candidate per boundary, boundary order
            qual = elig_c & (sc > tau) & decide[:, None]
            fire = qual.any(axis=1)
            pick = np.argmax(np.where(qual, sc, -np.inf) + st.place_rng.random(sc.shape) * 1e-12, axis=1)
            chosen = np.where(fire, B + pick, chunk_choice)
            if rec is not None:
                for t in np.flatnonzero(decide):
                    _record_scores(rec, label, mode, ctx, st, t, sc[t], elig_c[t], fired=int(ctx.cands[pick[t]][0]) if fire[t] else -1,
                                   parts=None if parts is None else (parts[0][t], parts[1][t]))
        elif mode not in ("F", "G", "REF"):
            raise ValueError(mode)
        ok = E[rows, chosen]
        if not ok.any():
            break
        _apply(ctx, st, chosen, ok, actions, label)
        st.step += 1
    return st, actions


def continue_path(ctx, st, goal, seed, label, cap_steps):
    """Continue an arm with frozen P5 eig_cell chunk-shot batches of size S0 (separate stream). Returns U and D2 N_hat
    after 0, 1, 2, ... continuation batches; the arm's own state is not modified."""
    T, B, Btot, dS = ctx.T, ctx.B, ctx.Btot, ctx.dS
    shots, counts = st.shots.copy(), [c.copy() for c in st.counts]
    gp = GridPosterior(ctx.n, T, ctx.refine)
    gp.loglik = st.gp.loglik.copy()
    u = st.u.copy()
    prng = generator(seed, stable_int(f"{label}|cont"), 17)
    U, N = [u.copy()], [d2_numerator(gp.loglik, ctx.n, ctx.refine)]
    for k in range(cap_steps):
        if (u >= goal).all():
            break
        E = np.zeros((T, Btot), dtype=bool)
        E[:, :B] = shots[:, :B] + dS <= ctx.L
        if not E.any():
            break
        sig, _ = eig_cell_support(AllocationState(ctx.specs, ctx.n, counts, shots, gp.loglik, ctx.G, 0, prng, k))
        chosen = np.argmax(np.where(E, sig, -np.inf) + prng.random(sig.shape) * 1e-12, axis=1)
        for b in np.unique(chosen):
            m = (chosen == b) & E[:, b]
            d = batch_counts(ctx.streams[b], np.minimum(shots[:, b], ctx.L - dS), dS, ctx.specs[b].M)
            d[~m] = 0
            counts[b] += d
            shots[m, b] += dS
            gp.add_counts(ctx.specs[b], d)
            u[m] += dS * ctx.u[b]
        U.append(u.copy())
        N.append(d2_numerator(gp.loglik, ctx.n, ctx.refine))
    return np.array(U), np.array(N)


def equal_u_match(U_L, N_L, U_F, N_F, best):
    """Design §4.2 PRIMARY (conservative) bracket: if U_F <= U_L, F is continued to the first batch with U >= U_L and L is
    used as is; if U_L < U_F, L is continued to the last batch with U <= U_F and F is used as is."""
    T = U_L.shape[1]
    cols = np.arange(T)
    uL0, uF0 = U_L[0], U_F[0]
    f_cheaper = uF0 <= uL0
    ge = U_F >= uL0[None, :]
    f_up = np.where(ge.any(axis=0), np.argmax(ge, axis=0), -1)
    le = U_L <= uF0[None, :]
    l_lo = np.where(le.any(axis=0), U_L.shape[0] - 1 - np.argmax(le[::-1], axis=0), -1)
    kF = np.where(f_cheaper, f_up, 0)
    kL = np.where(f_cheaper, 0, l_lo)
    valid = (kF >= 0) & (kL >= 0)
    kFc, kLc = np.maximum(kF, 0), np.maximum(kL, 0)
    return {"f_cheaper": f_cheaper, "valid": valid, "uL": U_L[kLc, cols], "uF": U_F[kFc, cols], "kL": kLc, "kF": kFc,
            "sL": N_L[kLc, cols] == best, "sF": N_F[kFc, cols] == best}


def _assert_identical(p6, st, ctx, name):
    final, shots, u_used, n_ovl, _ = p6
    rep = ctx.decode(st.counts, st.shots, st.gp.loglik)
    for d in final:
        if not np.array_equal(final[d], rep[d]):
            raise AssertionError(f"{name}: decoder {d} differs from frozen P6 run_arm")
    for a, b, what in ((shots, st.shots, "shots"), (u_used, st.u, "u"), (n_ovl, st.n_ovl, "n_ovl")):
        if not np.array_equal(a, b):
            raise AssertionError(f"{name}: {what} differs from frozen P6 run_arm")


def build_contexts(cfg, widths, phis, chunk_index):
    S0, r, A = int(cfg["S0"]), int(cfg["r"]), int(cfg["A"])
    dS, B = S0, len(widths)
    steps = (r - 1) * S0 * B // dS
    seed = int(generator(cfg["master_seed"], stable_int(cfg["experiment_id"]), stable_int("-".join(map(str, widths))), S0, r,
                         stable_int("S0"), chunk_index).integers(0, 2**62))
    L = S0 + int(cfg["stream_multiplier"]) * (steps + A) * dS
    var = {v["label"]: v for v in cfg["variants"]}
    ctx = {"ext": Ctx(cfg, widths, S0, dS, steps, var["ext_v1_eig_A2"], phis, seed, L),
           "bridge": Ctx(cfg, widths, S0, dS, steps, var["bridge_s1_A2"], phis, seed, L),
           "gated": Ctx(cfg, widths, S0, dS, steps, var["ext_v1_gated_A2"], phis, seed, L)}
    return ctx, seed, steps, A


def run_frozen_and_replicas(ctx, seed, steps, A):
    """Frozen P6 run_arm (called unchanged) + replicas; asserts bit-identity. Returns replica states and actions."""
    p6 = {"F-ext": run_arm(ctx["ext"], [("eig", "all", steps)], A, seed=seed, record_actions=True, arm="B4"),
          "F-bridge": run_arm(ctx["bridge"], [("eig", "all", steps)], A, seed=seed, record_actions=True, arm="B4"),
          "G-ext": run_arm(ctx["gated"], [("lowerhalf_gated", "all", steps)], A, seed=seed, record_actions=True, arm="B4"),
          "REF": run_arm(ctx["ext"], [("eig", "chunks", steps)], 1, seed=seed, arm="B2")}
    arms, acts = {}, []
    for name, mode, c in (("F-ext", "F", "ext"), ("F-bridge", "F", "bridge"), ("G-ext", "G", "gated"), ("REF", "REF", "ext")):
        st, a = blao_arm(ctx[c], mode, steps, A if mode != "REF" else 1, seed, name)
        _assert_identical(p6[name], st, ctx[c], name)
        arms[name] = (st, c)
        acts += a
    return arms, acts


def blao_shard(cfg: dict, spec: dict) -> pd.DataFrame:
    widths = spec["widths"]
    R = int(cfg["replicates"])
    B, n = len(widths), int(sum(widths))
    phases = pd.DataFrame(spec["phases"])
    meta = phases.loc[phases.index.repeat(R)].reset_index(drop=True)
    meta["replicate_id"] = np.tile(np.arange(R), len(phases))
    phis = meta["phi"].to_numpy()
    T = len(phis)
    ctx, seed, steps, A = build_contexts(cfg, widths, phis, spec["chunk_index"])
    best = best_nbit_integer(phis, n)
    rec = {"score": [], "d3": [], "t_dev": []}
    arms, acts = run_frozen_and_replicas(ctx, seed, steps, A)
    for mech in ("ext", "bridge"):
        f_steps = {(a["trial"], a["step"]) for a in acts if a["arm"] == f"F-{mech}"}
        for mode, tau in (("BL3", None), ("T", None), ("BL2", float(cfg["tau2"])), ("BL1", float(cfg["tau1"]))):
            name = f"{mode}-{mech}"
            st, a = blao_arm(ctx[mech], mode, steps, A, seed, name, tau=tau, f_steps=f_steps, rec=rec)
            arms[name] = (st, mech)
            acts += a
    rows = []
    for name, (st, c) in arms.items():
        cx = ctx[c]
        dec = cx.decode(st.counts, st.shots, st.gp.loglik)
        bmask = np.zeros(T, dtype=np.int64)
        for i, (j, _, _) in enumerate(cx.cands):
            bmask |= (st.shots[:, B + i] > 0).astype(np.int64) << j
        row = {"trial": np.arange(T), "arm": name, "mechanism": "none" if name == "REF" else ("bridge" if c == "bridge" else "ext"),
               "d2_exact": d2_numerator(st.gp.loglik, n, cx.refine) == best, "total_shots": st.shots.sum(axis=1), "u_queries": st.u,
               "chunk_u": st.shots[:, :B] @ cx.u[:B], "overlap_u": st.shots[:, B:] @ cx.u[B:], "n_overlap_batches": st.n_ovl,
               "overlap_boundary_mask": bmask}
        for i, (j, _, _) in enumerate(cx.cands):
            row[f"overlap_u_b{j}"] = st.shots[:, B + i] * cx.u[B + i]
        for d in ("awqpe", "awqpe_eps_safe"):
            row[f"{d}_exact"] = phi_to_numerator(dec[d], n) == best
        rows.append(pd.DataFrame(row))
    final = pd.concat(rows, ignore_index=True)
    final["row_type"] = "final"
    cap = int(cfg["continuation_cap_factor"]) * (steps + A + 2)
    match_rows = []
    for mech in ("ext", "bridge"):
        F_st, _ = arms[f"F-{mech}"]
        others = ("BL3", "T", "BL2", "BL1")
        goal_F = np.max([arms[f"{m}-{mech}"][0].u for m in others], axis=0).astype(float)
        UF, NF = continue_path(ctx[mech], F_st, goal_F, seed, f"F-{mech}", cap)
        for m in others:
            X_st, _ = arms[f"{m}-{mech}"]
            UX, NX = continue_path(ctx[mech], X_st, F_st.u.astype(float), seed, f"{m}-{mech}", cap)
            mt = equal_u_match(UX, NX, UF, NF, best)
            match_rows.append(pd.DataFrame({"trial": np.arange(T), "arm": f"{m}-{mech}", "ref_arm": f"F-{mech}", "mechanism": mech,
                                            "bracket": "primary_conservative", "f_cheaper": mt["f_cheaper"], "match_valid": mt["valid"],
                                            "u_arm": mt["uL"], "u_ref": mt["uF"], "k_arm": mt["kL"], "k_ref": mt["kF"],
                                            "u_arm_own": X_st.u, "u_ref_own": F_st.u,
                                            "s_arm": mt["sL"], "s_ref": mt["sF"], "d": mt["sL"].astype(int) - mt["sF"].astype(int)}))
    match = pd.concat(match_rows, ignore_index=True)
    match["row_type"] = "match"
    tb = []
    for name in ("F-ext", "BL3-ext", "BL2-ext", "BL1-ext", "G-ext"):
        st, c = arms[name]
        cx = ctx[c]
        for eps_name, eps in (("0.9", 0.9), ("eps_safe", safe_epsilon(widths))):
            ext = {j: (st.counts[B + i], ve, st.shots[:, B + i] > 0, cx.jit[B + i]) for i, (j, _, ve) in enumerate(cx.cands)}
            e_ext = awqpe_ext_decode(st.counts[:B], widths, eps, cx.jit[:B], ext)
            d_bl = awqpe_bl_decode(st.counts[:B], widths, eps, cx.jit[:B], ext, return_details=True)
            d_ex = awqpe_bl_decode(st.counts[:B], widths, eps, cx.jit[:B], ext, mode="ext", return_details=True)
            if not np.array_equal(e_ext, d_ex["estimate"]):
                raise AssertionError("awqpe_bl mode='ext' differs from frozen awqpe_ext (V0 violated)")
            ok_e, ok_b = e_ext == best, d_bl["estimate"] == best
            df = pd.DataFrame({"trial": np.arange(T), "arm": name, "eps": eps_name, "eps_value": eps, "ext_exact": ok_e, "bl_exact": ok_b,
                               "rescue": ~ok_e & ok_b, "harm": ok_e & ~ok_b, "u_queries": st.u})
            for j in range(B - 1):
                df[f"bl_subst_b{j}"] = d_bl["substituted"][:, j]
                df[f"ext_subst_b{j}"] = d_ex["substituted"][:, j]
                df[f"r_b{j}"] = np.mod(np.ldexp(phis, int(cx.chunks[j + 1].offset)), 1.0)  # analysis-only label; never used by any decoder
            tb.append(df)
    trackb = pd.concat(tb, ignore_index=True)
    trackb["row_type"] = "trackB"
    tgt = np.maximum(arms["F-ext"][0].u, arms["G-ext"][0].u).astype(float)
    Ub, _, Pb = baseline_path(ctx["ext"], "eig", tgt, seed, "B2")
    b2m = []
    for name in ("F-ext", "G-ext"):
        lo, hi = match_to_target(Ub, arms[name][0].u.astype(float))
        for side, idx in (("lower", lo), ("upper", hi)):
            valid = idx >= 0
            k = np.maximum(idx, 0)
            row = {"trial": np.arange(T), "arm": f"B2m_{side}_{name}", "match_valid": valid, "u_queries": np.where(valid, Ub[k, np.arange(T)], np.nan)}
            for d in ("awqpe", "awqpe_eps_safe", "likelihood"):
                row[f"{d}_exact"] = valid & (phi_to_numerator(Pb[d][k, np.arange(T)], n) == best)
            b2m.append(pd.DataFrame(row))
    b2 = pd.concat(b2m, ignore_index=True)
    b2["row_type"] = "b2m"
    parts = [final, match, trackb, b2]
    for key, rt in (("score", "score"), ("d3", "d3"), ("t_dev", "t_dev")):
        if rec[key]:
            df = pd.DataFrame(rec[key])
            df["row_type"] = rt
            parts.append(df)
    if acts:
        a = pd.DataFrame(acts)
        a["row_type"] = "action"
        parts.append(a)
    out = pd.concat(parts, ignore_index=True, sort=False)
    m = meta.reset_index().rename(columns={"index": "trial"})[["trial", "phase_id", "stratum", "phi", "replicate_id"]]
    out = out.merge(m, on="trial", how="left")
    out["widths"], out["n"], out["S0"], out["r"], out["A"], out["split"] = "-".join(map(str, widths)), n, int(cfg["S0"]), int(cfg["r"]), A, cfg["split"]
    return out


def prior_phase_values(config_dir: Path, exclude: str):
    vals, used = [], []
    for p in sorted(config_dir.glob("*.yaml")):
        if p.stem == exclude:
            continue
        c = load_config(p)
        for variant in (c, {**c, **c.get("pilot_overrides", {})}):
            for parts_key, per_key in (("partitions", "phases_per_stratum"), ("e2e_partitions", "e2e_phases_per_stratum")):
                if parts_key not in variant or per_key not in variant or "master_seed" not in variant:
                    continue
                for w in variant[parts_key]:
                    try:
                        kw = {"strata": tuple(variant["strata"])} if "strata" in variant else {}
                        t = make_phase_table(w, int(variant[per_key]), variant.get("split", "dev"), int(variant["master_seed"]), **kw)
                    except Exception as e:  # noqa: BLE001 - recorded in the manifest, not silently ignored
                        used.append(f"{p.name}:{w}:ERROR {type(e).__name__}")
                        continue
                    vals.append(t.phi.to_numpy())
                    used.append(f"{p.name}:{w}")
    return (np.concatenate(vals) if vals else np.array([])), used


def shards(cfg):
    out = []
    for widths in cfg["partitions"]:
        table = make_phase_table(widths, int(cfg["phases_per_stratum"]), cfg["split"], int(cfg["master_seed"]), strata=tuple(cfg["strata"]))
        out.append({"shard_id": f"w{'-'.join(map(str, widths))}", "widths": widths, "chunk_index": 0,
                    "phases": table[["phase_id", "stratum", "phi"]].to_dict("records")})
    return out


def fresh_pool_check(specs):
    prior, used = prior_phase_values(REPO_ROOT / "research" / "configs", "blao_pilot")
    new = np.concatenate([[p["phi"] for p in s["phases"]] for s in specs])
    srt = np.sort(prior)
    idx = np.clip(np.searchsorted(srt, new), 1, len(srt) - 1)
    dmin = float(np.min(np.minimum(np.abs(new - srt[idx - 1]), np.abs(new - srt[idx]))))
    return {"n_new": int(len(new)), "n_prior": int(len(prior)), "min_distance": dmin, "pass": dmin > 2.0**-40, "tables": used}


def file_hashes():
    files = ["research/awqpe/run_blao_pilot.py", "research/awqpe/overlap/blao_signals.py", "research/awqpe/decode/awqpe_bl.py",
             "research/awqpe/run_adaptive_overlap.py", "research/configs/blao_pilot.yaml", "docs/BLAO_DESIGN.md"]
    return {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in files}


def main() -> None:
    args = common_arguments(__doc__, "blao_pilot.yaml").parse_args()
    cfg = resolve_config(args)
    specs = shards(cfg)
    guard = fresh_pool_check(specs)
    if not guard["pass"]:
        raise SystemExit(f"fresh-pool guard failed: min distance {guard['min_distance']}")
    run_sharded(args, cfg, specs, blao_shard, extra_manifest={"status": cfg["status"], "fresh_pool_guard": guard, "file_sha256_16": file_hashes(),
                                                               "design": "docs/BLAO_DESIGN.md r3.1", "base_commit": "3372b19",
                                                               "bl12_timing_interpretation": cfg["bl12_timing_interpretation"]})


if __name__ == "__main__":
    main()
