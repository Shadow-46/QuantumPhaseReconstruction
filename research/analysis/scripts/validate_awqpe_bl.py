"""Deterministic validation V1-V6 of the BLAO Track-B decoder `awqpe_bl` (docs/BLAO_DESIGN.md r3.1, §5.5).

Deterministic only: infinite-shot-limit inputs are the exact kernel probabilities (as in the frozen
awqpe_ext test D); finite-shot inputs are fixed-seed synthetic counts used only for the purely
structural properties V0, V1 and V5. This is NOT the stochastic BLAO pilot and produces no
performance estimate.

  V0  harness check: awqpe_bl_decode(mode="ext") == frozen awqpe_ext_decode, bit for bit
  V1  no O-ext blocks (or none with shots)       -> == faithful AWQPE, bit for bit
  V2  limit: wherever awqpe_ext substitutes, awqpe_bl substitutes the same value
      + exhaustive enumeration of the finite-shot discrepancy set (chunk j+1 raw configurations)
  V3  limit, faithful-AWQPE failure set: awqpe_bl never wrong where awqpe_ext is right
  V4  limit, generic + tie + dyadic grids: zero new failures vs awqpe_ext (incl. r_j = 1/4, 1/2, 3/4)
  V5  locality: resampling chunks j+2..B (and lower O-ext blocks) never changes the substitution
      decision or the substituted value at eligible boundary j
  V6  special-chunk interaction on [4,4,4]: substitution + unchanged step-1 scan never worse than awqpe_ext

    python -m research.analysis.scripts.validate_awqpe_bl
"""

from __future__ import annotations

import json

import numpy as np

from research.awqpe.baseline.awqpe import awqpe_vectorised
from research.awqpe.blocks.geometry import partition_blocks
from research.awqpe.decode.awqpe_bl import ELIGIBLE_WIDTH, awqpe_bl_decode, y_safe_bounds
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.overlap.candidates import overlap_candidates
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.sim.oracle_sim import batch_block_counts
from research.awqpe.verification.theory import safe_epsilon

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "blao_validation_v1_v6.json"
LIMIT_PARTS = ([4, 4, 4], [4, 4, 4, 4])
FINITE_PARTS = ([4, 4, 4], [4, 4, 4, 4], [3, 4, 4], [4, 2, 4], [3, 2, 3])


def _jit(shape, mode):
    """Tie-break jitter: 'low' keeps the lowest index among exact ties, 'high' the highest (1e-13 scale)."""
    if mode == "low":
        return np.zeros(shape)
    return np.broadcast_to(np.arange(shape[1]) * 1e-13 / shape[1], shape).copy()


def limit_inputs(phis, widths, mode="low"):
    P = [block_probabilities(phis, s.offset, s.width) for s in partition_blocks(widths)]
    J = [_jit(p.shape, mode) for p in P]
    T = len(phis)
    ext = {}
    for j, s, v in overlap_candidates(widths, "ext", 1):
        p = block_probabilities(phis, s.offset, s.width)
        ext[j] = (p, v, np.ones(T, bool), _jit(p.shape, mode))
    return P, J, ext


def finite_inputs(widths, shots, T, seed, has_prob=1.0):
    rng = np.random.default_rng(seed)
    phis = rng.random(T)
    C = [batch_block_counts(phis, s, shots, rng) for s in partition_blocks(widths)]
    J = [rng.random(c.shape) * 0.5 for c in C]
    ext = {}
    for j, s, v in overlap_candidates(widths, "ext", 1):
        c = batch_block_counts(phis, s, shots, rng)
        ext[j] = (c, v, rng.random(T) < has_prob, rng.random(c.shape) * 0.5)
    return phis, C, J, ext


def grids(n):
    """Generic grid (two non-dyadic offsets), dyadic n-bit points, and tie points r_j in {1/4,1/2,3/4}."""
    G = 1 << (n + 3)
    generic = np.concatenate([(np.arange(G) + 0.37) / G, (np.arange(G) + 0.8123) / G])
    dyadic = np.arange(1 << n) / (1 << n)
    ties = []
    K = 0
    for m in ([4] * (n // 4))[:-1]:
        K += m
        base = np.arange(1 << K)
        for f in (0.25, 0.5, 0.75):
            ties.append((base + f) / (1 << K))
    return {"generic": generic, "dyadic": dyadic, "tie": np.concatenate(ties)}


def batched(phis, size=65536):
    for a in range(0, len(phis), size):
        yield phis[a:a + size]


def v0_harness():
    bad = checked = 0
    for w in FINITE_PARTS:
        for shots in (1, 2, 4, 16):
            for eps in (0.9, safe_epsilon(w)):
                _, C, J, ext = finite_inputs(w, shots, 4000, seed=11 * shots + len(w), has_prob=0.7)
                a = awqpe_ext_decode(C, w, eps, J, ext)
                b = awqpe_bl_decode(C, w, eps, J, ext, mode="ext")
                bad += int((a != b).sum())
                checked += len(a)
    for w in LIMIT_PARTS:
        for mode in ("low", "high"):
            phis = grids(sum(w))["generic"][::7]
            P, J, ext = limit_inputs(phis, w, mode)
            bad += int((awqpe_ext_decode(P, w, 0.9, J, ext) != awqpe_bl_decode(P, w, 0.9, J, ext, mode="ext")).sum())
            checked += len(phis)
    return {"checked": checked, "violations": bad, "pass": bad == 0}


def v1_no_overlap():
    bad = checked = 0
    for w in FINITE_PARTS:
        for shots in (1, 2, 4, 16):
            for eps in (0.9, safe_epsilon(w)):
                _, C, J, ext = finite_inputs(w, shots, 4000, seed=100 + shots)
                base = awqpe_vectorised(C, w, eps, jitter=J)["estimate"]
                none = {j: (c, v, np.zeros_like(h), jj) for j, (c, v, h, jj) in ext.items()}
                for e in ({}, none):
                    out = awqpe_bl_decode(C, w, eps, J, e)
                    bad += int((out != base).sum())
                    checked += len(out)
    return {"checked": checked, "violations": bad, "pass": bad == 0}


def _limit_compare(w, phis, eps, mode):
    P, J, ext = limit_inputs(phis, w, mode)
    d_bl = awqpe_bl_decode(P, w, eps, J, ext, return_details=True)
    d_ex = awqpe_bl_decode(P, w, eps, J, ext, mode="ext", return_details=True)
    faith = awqpe_vectorised(P, w, eps, jitter=J)["estimate"]
    return d_bl, d_ex, faith, best_nbit_integer(phis, sum(w))


def v2_to_v4_v6():
    res = {"V2": {"checked_ext_substitutions": 0, "violations": 0, "examples": []},
           "V3": {"failure_phases": 0, "ext_right_bl_wrong": 0, "bl_right_ext_wrong": 0, "examples": []},
           "V4": {}, "V6": {"phases": 0, "special_and_substitution": 0, "ext_right_bl_wrong": 0, "examples": []}}
    for w in LIMIT_PARTS:
        K = np.cumsum(w)[:-1]
        for gname, g in grids(sum(w)).items():
            for eps in (0.9, safe_epsilon(w)):
                for mode in ("low", "high"):
                    key = f"{'-'.join(map(str, w))}|{gname}|eps={eps}|jitter={mode}"
                    tot = {"phases": 0, "ext_right_bl_wrong": 0, "bl_right_ext_wrong": 0, "both_wrong": 0,
                           "bl_substitutions": 0, "subst_at_r_three_quarters": 0, "examples": []}
                    for phis in batched(g):
                        d_bl, d_ex, faith, best = _limit_compare(w, phis, eps, mode)
                        miss = d_ex["substituted"] & ~d_bl["substituted"]
                        res["V2"]["checked_ext_substitutions"] += int(d_ex["substituted"].sum())
                        res["V2"]["violations"] += int(miss.sum())
                        for t in np.flatnonzero(miss.any(axis=1))[:3]:
                            res["V2"]["examples"].append({"cell": key, "phi": float(phis[t])})
                        ok_bl, ok_ex = d_bl["estimate"] == best, d_ex["estimate"] == best
                        new_fail = ok_ex & ~ok_bl
                        tot["phases"] += len(phis)
                        tot["ext_right_bl_wrong"] += int(new_fail.sum())
                        tot["bl_right_ext_wrong"] += int((ok_bl & ~ok_ex).sum())
                        tot["both_wrong"] += int((~ok_bl & ~ok_ex).sum())
                        tot["bl_substitutions"] += int(d_bl["substituted"].sum())
                        for j, Kj in enumerate(K):
                            r = np.mod(np.ldexp(phis, int(Kj)), 1.0)
                            tot["subst_at_r_three_quarters"] += int((d_bl["substituted"][:, j] & (np.abs(r - 0.75) < 1e-12)).sum())
                        for t in np.flatnonzero(new_fail)[:3]:
                            tot["examples"].append({"phi": float(phis[t]), "best": int(best[t]), "bl": int(d_bl["estimate"][t]), "ext": int(d_ex["estimate"][t])})
                        ff = faith != best
                        res["V3"]["failure_phases"] += int(ff.sum())
                        res["V3"]["ext_right_bl_wrong"] += int((ff & new_fail).sum())
                        res["V3"]["bl_right_ext_wrong"] += int((ff & ok_bl & ~ok_ex).sum())
                        for t in np.flatnonzero(ff & new_fail)[:3]:
                            res["V3"]["examples"].append({"cell": key, "phi": float(phis[t])})
                        if w == [4, 4, 4]:
                            inter = (d_bl["special_index"] > 0) & d_bl["substituted"].any(axis=1)
                            res["V6"]["phases"] += len(phis)
                            res["V6"]["special_and_substitution"] += int(inter.sum())
                            res["V6"]["ext_right_bl_wrong"] += int((inter & new_fail).sum())
                            for t in np.flatnonzero(inter & new_fail)[:3]:
                                res["V6"]["examples"].append({"cell": key, "phi": float(phis[t])})
                    res["V4"][key] = tot
    res["V2"]["pass"] = res["V2"]["violations"] == 0
    res["V3"]["pass"] = res["V3"]["ext_right_bl_wrong"] == 0
    res["V4"]["pass"] = all(v["ext_right_bl_wrong"] == 0 and v["subst_at_r_three_quarters"] == 0 for k, v in res["V4"].items())
    res["V6"]["pass"] = res["V6"]["ext_right_bl_wrong"] == 0
    return res


def v2_finite_discrepancy_set():
    """Exhaustive over raw configurations (t1, t2, flag) of a NON-FINAL width-4 chunk j+1 whose lower chunks
    are all corrected to 0 (so no borrow into it): awqpe_ext substitutes iff Algorithm-1 value b_ml == M/2;
    awqpe_bl substitutes iff raw t1 in Y_safe."""
    M = 1 << ELIGIBLE_WIDTH
    lo, hi = y_safe_bounds(M)
    ext_only, both, bl_only = [], 0, 0
    for t1 in range(M):
        for t2 in range(M):
            if t1 == t2:
                continue
            for flag in (False, True):
                wrap = (t1 == 0 and t2 == M - 1) or (t1 == M - 1 and t2 == 0)
                b = (M - 1 if wrap else min(t1, t2)) if flag else t1
                ext_sub, bl_sub = b == M // 2, lo <= t1 <= hi
                if ext_sub and not bl_sub:
                    ext_only.append({"t1": t1, "t2": t2, "flagged": flag})
                both += int(ext_sub and bl_sub)
                bl_only += int(bl_sub and not ext_sub)
    return {"ext_substitutes_bl_does_not": ext_only, "both": both, "bl_only_configs": bl_only,
            "note": "final chunk j+1 has no min rule (b_ml = t1), so there ext substitutes only at t1 = 8 in Y_safe: no discrepancy"}


def v5_locality():
    viol = checked = 0
    for w in ([4, 4, 4], [4, 4, 4, 4], [3, 4, 4]):
        B = len(w)
        specs = partition_blocks(w)
        for shots in (1, 2, 4, 16):
            phis, C, J, ext = finite_inputs(w, shots, 3000, seed=500 + shots)
            base = awqpe_bl_decode(C, w, 0.9, J, ext, return_details=True)
            for j in range(B - 1):
                if w[j + 1] != ELIGIBLE_WIDTH:
                    continue
                for rep in range(3):
                    rng = np.random.default_rng(10_000 * shots + 100 * j + rep)
                    C2, J2, ext2 = list(C), list(J), dict(ext)
                    for i in range(j + 2, B):
                        C2[i] = batch_block_counts(rng.random(len(phis)), specs[i], shots, rng)
                        J2[i] = rng.random(C2[i].shape) * 0.5
                    for jj, s, v in overlap_candidates(w, "ext", 1):
                        if jj >= j + 1:
                            c = batch_block_counts(rng.random(len(phis)), s, shots, rng)
                            ext2[jj] = (c, v, rng.random(len(phis)) < 0.5, rng.random(c.shape) * 0.5)
                    new = awqpe_bl_decode(C2, w, 0.9, J2, ext2, return_details=True)
                    s0, s1 = base["substituted"][:, j], new["substituted"][:, j]
                    viol += int((s0 != s1).sum())
                    viol += int((s0 & (base["corrected"][:, j] != new["corrected"][:, j])).sum())
                    checked += len(phis)
    return {"checked": checked, "violations": viol, "pass": viol == 0}


def main() -> None:
    out = {"design": "docs/BLAO_DESIGN.md r3.1", "status": "DETERMINISTIC VALIDATION (not the stochastic pilot)"}
    out["V0_harness"] = v0_harness()
    out["V1"] = v1_no_overlap()
    lim = v2_to_v4_v6()
    out["V2"] = lim["V2"] | {"finite_shot_discrepancy_set": v2_finite_discrepancy_set()}
    out["V3"], out["V4"], out["V6"] = lim["V3"], lim["V4"], lim["V6"]
    out["V5"] = v5_locality()
    OUT.write_text(json.dumps(out, indent=1, default=str))
    for k in ("V0_harness", "V1", "V2", "V3", "V5", "V6"):
        print(k, "PASS" if out[k]["pass"] else "FAIL", {kk: vv for kk, vv in out[k].items() if kk not in ("examples", "finite_shot_discrepancy_set", "pass")})
    print("V4", "PASS" if out["V4"]["pass"] else "FAIL")
    for key, v in out["V4"].items():
        if key != "pass":
            print("   ", key, {kk: vv for kk, vv in v.items() if kk != "examples"})
    print("V2 finite-shot discrepancy set:", out["V2"]["finite_shot_discrepancy_set"]["ext_substitutes_bl_does_not"])


if __name__ == "__main__":
    main()
