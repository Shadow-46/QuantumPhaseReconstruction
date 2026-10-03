"""BLAO Track B deterministic validation V7 (docs/BLAO_DESIGN.md r3.1 §5.5): exact finite-shot rescue/harm map.

Boundary-local outcome at an eligible boundary j (lower chunk j+1 of width 4), with ONE O-ext block at j
(v = 1) and no other overlap blocks; every block (chunks j..B-1 and O-ext_j) receives S shots.
  rescue R = P(awqpe_ext's chunk j wrong AND awqpe_bl's chunk j right)
  harm   H = P(awqpe_ext's chunk j right AND awqpe_bl's chunk j wrong)
Chunk j's target is the best-n-bit chunk j, (q' + carry) mod 16, carry iff r_j >= 1 - 2^-(n-K_j+1).

EXACT computation (no sampling): for each block the joint law of (top1, top2, c1, c2) under
Multinomial(S, Dirichlet-kernel probabilities) with uniformly random tie order (what the seeded
continuous jitter implements) is computed by a generating-function DP; blocks are independent, and
chunk j's decision depends on the lower chain only through (MSB of corrected chunk j+1, awqpe_ext
predicate, chunk j+1 special, raw chunk j+1 in Y_safe), which is enumerated exactly.
Only chunks j..B-1 affect chunk j (Algorithm 2 runs LSB -> MSB), so the structure is determined by
the lower-chain length L = B-1-j (n - K_j = 4L).

Phase weighting: phi uniform  <=>  r_j uniform on [0,1) and q' = floor(2^K_j phi) mod 16 uniform on
{0..15} (averaged exactly). r_j is sampled by a Kronecker (golden-ratio) sequence so that the induced
lower-chunk phases frac(16 r), frac(256 r) are equidistributed (a regular r grid would pin them).

Cross-check: exact values are compared with Monte-Carlo runs of the REAL decoders
(awqpe_bl_decode, and mode="ext" == frozen awqpe_ext by V0) at fixed (r, q', S, eps, L).

    python -m research.analysis.scripts.validate_awqpe_bl_v7 [--npoints 512]
"""

from __future__ import annotations

import argparse
import json
import math

import numpy as np
import pandas as pd

from research.awqpe.blocks.geometry import extension_block, partition_blocks
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode, y_safe_bounds
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.model.kernel import block_probabilities
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import safe_epsilon

TABLES = REPO_ROOT / "research" / "analysis" / "tables"
M = 16
LO, HI = y_safe_bounds(M)
STRUCTURES = {1: ["[4,4,4] j=1", "[4,4,4,4] j=2"], 2: ["[4,4,4] j=0", "[4,4,4,4] j=1"], 3: ["[4,4,4,4] j=0"]}


# ---------------------------------------------------------------- exact per-block statistics
def _others_product(q, S, caps):
    """H[c, z, k] = sum over count vectors of outcomes with probs q, all counts <= caps[c], total z,
    exactly k counts equal to caps[c], of prod q_i^{m_i}/m_i!."""
    caps = np.asarray(caps)
    H = np.zeros((len(caps), S + 1, len(q) + 1))
    H[:, 0, 0] = 1.0
    fact = np.array([math.factorial(m) for m in range(S + 1)], dtype=float)
    for qi in q:
        e = qi ** np.arange(S + 1) / fact
        new = np.zeros_like(H)
        for m in range(S + 1):
            lt = caps > m
            if lt.any():
                new[lt, m:, :] += e[m] * H[lt, : S + 1 - m, :]
            eq = caps == m
            if eq.any():
                new[eq, m:, 1:] += e[m] * H[eq, : S + 1 - m, :-1]
        H = new
    return H


def pair_dist(p, S):
    """P[t1, t2, x, y] exactly; t2 = len(p) encodes 'second count is 0' (identity then irrelevant: unflagged)."""
    Mb = len(p)
    out = np.zeros((Mb, Mb + 1, S + 1, S + 1))
    fS = math.factorial(S)
    for a in range(Mb):
        out[a, Mb, S, 0] = p[a] ** S
    caps = list(range(1, S // 2 + 1))
    if not caps:
        return out
    for a in range(Mb):
        for b in range(Mb):
            if a == b:
                continue
            H = _others_product(np.delete(p, [a, b]), S, caps)
            k = np.arange(H.shape[2])
            for y in caps:
                for x in range(y, S - y + 1):
                    w = 1.0 / (k + 1) if x > y else 1.0 / ((k + 1) * (k + 2))
                    s = float((H[y - 1, S - x - y, :] * w).sum())
                    if s:
                        out[a, b, x, y] = fS * p[a] ** x / math.factorial(x) * p[b] ** y / math.factorial(y) * s
    return out


def top1_dist(p, S):
    """P[t1 = a] exactly (random tie order)."""
    out = np.zeros(len(p))
    fS = math.factorial(S)
    caps = list(range(1, S + 1))
    for a in range(len(p)):
        H = _others_product(np.delete(p, a), S, caps)
        k = np.arange(H.shape[2])
        for x in caps:
            out[a] += fS * p[a] ** x / math.factorial(x) * float((H[x - 1, S - x, :] / (k + 1)).sum())
    return out


def _modmin(t1, t2):
    wrap = ((t1 == 0) & (t2 == M - 1)) | ((t1 == M - 1) & (t2 == 0))
    return np.where(wrap, M - 1, np.minimum(t1, t2))


def _pair_arrays(P, eps, shift=0):
    """Flattened (prob, t1, b, flag) of a NON-final width-4 chunk, outcomes relabelled by +shift (mod 16)."""
    t1, t2, x, y = np.nonzero(P)
    pr = P[t1, t2, x, y]
    has2 = t2 < M
    flag = np.zeros(len(pr), bool)
    flag[has2] = (y[has2] / x[has2]) > eps
    a1 = (t1 + shift) % M
    a2 = (np.where(has2, t2, 0) + shift) % M
    return pr, a1, np.where(flag, _modmin(a1, a2), a1), flag


# ---------------------------------------------------------------- exact combination at boundary j
def chain_summary(chain_P, eps):
    """Exact law over key = msb*8 + pred*4 + spec*2 + inY for the lower chain chunks j+1..B-1."""
    L = len(chain_P)
    tabs = []
    for i, P in enumerate(chain_P):
        if i == L - 1:  # final chunk: b = t1; its flag is never used
            t1p = P.sum(axis=(1, 2, 3))
            nz = np.flatnonzero(t1p)
            tabs.append((t1p[nz], nz, nz, np.zeros(len(nz), bool)))
        else:
            pr, t1, b, fl = _pair_arrays(P, eps)
            df = pd.DataFrame({"t1": t1, "b": b, "f": fl, "p": pr}).groupby(["t1", "b", "f"], as_index=False).p.sum()
            tabs.append((df.p.to_numpy(), df.t1.to_numpy(), df.b.to_numpy(), df.f.to_numpy()))
    idx = [g.ravel() for g in np.meshgrid(*[np.arange(len(t[0])) for t in tabs], indexing="ij")]
    prob = np.ones(len(idx[0]))
    b = np.zeros((L, len(prob)), dtype=np.int64)
    fl = np.zeros((L, len(prob)), dtype=bool)
    for i, (p_, t1_, b_, f_) in enumerate(tabs):
        prob *= p_[idx[i]]
        b[i], fl[i] = b_[idx[i]], f_[idx[i]]
    t1_0 = tabs[0][1][idx[0]]
    special = np.full(len(prob), -1)  # Algorithm 2 step 1, restricted to the chain
    decided = np.zeros(len(prob), bool)
    for i in range(L - 1, -1, -1):
        nz = (b[i] != 0) & ~decided
        special = np.where(nz & (b[i] == M // 2), i, special)
        decided |= nz
    corr = b.copy()
    for i in range(L - 2, -1, -1):
        bc = np.where(fl[i] | (special == i + 1), 0, (corr[i + 1] >> 3) & 1)
        corr[i] = (b[i] - bc) % M
    pred = corr[0] == M // 2
    for i in range(1, L):
        pred &= corr[i] == 0
    key = ((corr[0] >> 3) & 1) * 8 + pred * 4 + (special == 0) * 2 + ((t1_0 >= LO) & (t1_0 <= HI))
    return np.bincount(key, weights=prob, minlength=16)


def combine(Pj0, sub0, summ, eps, L, r):
    """Per-q' [R, H, P(ext ok), P(bl ok), P(faithful ok)] (16, 5)."""
    carry = int(r >= 1 - 2.0 ** -(4 * L + 1))
    k = np.arange(16)
    s_msb, s_pred, s_spec, s_iny = (k >> 3) & 1, ((k >> 2) & 1).astype(bool), ((k >> 1) & 1).astype(bool), (k & 1).astype(bool)
    res = np.zeros((16, 5))
    for qp in range(M):
        pr, _, bj, flag = _pair_arrays(Pj0, eps, shift=qp)
        target = (qp + carry) % M
        p_sub_ok = float(np.roll(sub0, qp)[target])
        acc = np.zeros(5)
        for key in range(16):
            ps = summ[key]
            if ps == 0:
                continue
            bc = np.where(flag | s_spec[key], 0, s_msb[key])
            p_def_ok = float((pr * (((bj - bc) % M) == target)).sum())
            p_def_bad = float(pr.sum()) - p_def_ok
            e_ok = p_sub_ok if s_pred[key] else p_def_ok
            b_ok = p_sub_ok if s_iny[key] else p_def_ok
            if s_iny[key] and not s_pred[key]:  # bl substitutes, ext keeps Algorithm 2
                r_, h_ = p_sub_ok * p_def_bad, (1 - p_sub_ok) * p_def_ok
            elif s_pred[key] and not s_iny[key]:  # ext substitutes, bl keeps Algorithm 2
                r_, h_ = (1 - p_sub_ok) * p_def_ok, p_sub_ok * p_def_bad
            else:
                r_ = h_ = 0.0
            acc += ps * np.array([r_, h_, e_ok, b_ok, p_def_ok])
        res[qp] = acc
    return res


def blocks_at(r, S):
    Pj0 = pair_dist(block_probabilities(np.array([r / M]), 0, 4)[0], S)  # chunk j at q' = 0
    chain = [pair_dist(block_probabilities(np.array([(16.0 ** i * r) % 1.0]), 0, 4)[0], S) for i in range(3)]
    Pe = top1_dist(block_probabilities(np.array([r / M]), 0, 5)[0], S)  # O-ext_j at q' = 0
    sub0 = np.bincount(np.arange(32) >> 1, weights=Pe, minlength=16)
    return Pj0, chain, sub0


# ---------------------------------------------------------------- Monte-Carlo cross-check with the real decoders
def mc_check(r, qp, S, eps, L, T=200000, seed=0):
    widths, n = [4] * (L + 1), 4 * (L + 1)
    phi = (qp + r) / 16.0  # chunk j = chunk 0 of this local partition: 16 phi = q' + r
    rng = np.random.default_rng(seed)
    specs = partition_blocks(widths)
    C = [rng.multinomial(S, block_probabilities(np.array([phi]), s.offset, s.width)[0], size=T) for s in specs]
    J = [rng.random(c.shape) * 0.5 for c in C]
    es = extension_block(specs[0], 1)
    ce = rng.multinomial(S, block_probabilities(np.array([phi]), es.offset, es.width)[0], size=T)
    ext = {0: (ce, 1, np.ones(T, bool), rng.random(ce.shape) * 0.5)}
    target = (int(best_nbit_integer(np.array([phi]), n)[0]) >> (n - 4)) % 16
    okb = awqpe_bl_decode(C, widths, eps, J, ext, return_details=True)["corrected"][:, 0] == target
    oke = awqpe_bl_decode(C, widths, eps, J, ext, mode="ext", return_details=True)["corrected"][:, 0] == target
    return {"R": float((~oke & okb).mean()), "H": float((oke & ~okb).mean()), "p_ext_ok": float(oke.mean()), "p_bl_ok": float(okb.mean()), "T": T}


def _partial_path(S, npoints):
    return TABLES / f"blao_v7_partial_S{S}_n{npoints}.csv"


def compute_part(S, rs, eps_list):
    """Checkpointed map for one shot level: one row block per r index, appended and flushed (resumable)."""
    path = _partial_path(S, len(rs))
    done = set(pd.read_csv(path).i.unique()) if path.exists() else set()
    for i, r in enumerate(rs):
        if i in done:
            continue
        Pj0, chain, sub0 = blocks_at(float(r), S)
        rows = []
        for L in (1, 2, 3):
            for eps in eps_list:
                m = combine(Pj0, sub0, chain_summary(chain[:L], eps), eps, L, float(r)).mean(axis=0)
                rows.append({"i": i, "L": L, "S": S, "eps": eps, "r": float(r), "R": m[0], "H": m[1], "p_ext_ok": m[2], "p_bl_ok": m[3], "p_faith_ok": m[4]})
        pd.DataFrame(rows).to_csv(path, mode="a", header=not path.exists(), index=False)
        if i % 32 == 0:
            print("S", S, "point", i, flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--npoints", type=int, default=512)
    ap.add_argument("--part", type=int, default=None, help="compute (resumably) only the map for this shot level S")
    args = ap.parse_args()
    golden = (math.sqrt(5) - 1) / 2
    rs = np.sort(np.mod(0.5 + golden * np.arange(args.npoints), 1.0))
    eps_list = sorted({0.9, safe_epsilon([4, 4, 4]), safe_epsilon([4, 4, 4, 4])}, reverse=True)
    if args.part is not None:
        compute_part(args.part, rs, eps_list)
        return
    sanity = []
    for S in (4, 16):
        sanity.append({"S": S, "pair_law_total": float(pair_dist(block_probabilities(np.array([0.37]), 0, 4)[0], S).sum()),
                       "top1_total": float(top1_dist(block_probabilities(np.array([0.37 / 16]), 0, 5)[0], S).sum())})
    print("sanity", sanity, flush=True)
    cross = []
    for (r, qp, S, eps, L) in [(0.5008, 5, 16, 0.9, 3), (0.62, 3, 4, 0.9, 1), (0.3, 11, 4, eps_list[-1], 2), (0.64, 0, 8, 0.9, 2), (0.47, 15, 4, 0.9, 3), (0.58, 7, 4, eps_list[-1], 3)]:
        Pj0, chain, sub0 = blocks_at(r, S)
        ex = dict(zip(["R", "H", "p_ext_ok", "p_bl_ok", "p_faith_ok"], combine(Pj0, sub0, chain_summary(chain[:L], eps), eps, L, r)[qp]))
        mc = mc_check(r, qp, S, eps, L)
        z = {k: (ex[k] - mc[k]) / max(math.sqrt(max(mc[k] * (1 - mc[k]), 1e-12) / mc["T"]), 1e-9) for k in ("R", "H", "p_ext_ok", "p_bl_ok")}
        cross.append({"r": r, "q_prime": qp, "S": S, "eps": eps, "L": L, "exact": ex, "mc": mc, "z": z})
        print("cross-check", (r, qp, S, eps, L), "exact", {k: round(v, 5) for k, v in ex.items()}, "MC", {k: round(v, 5) for k, v in mc.items() if k != "T"}, "z", {k: round(v, 2) for k, v in z.items()}, flush=True)
    parts = []
    for S in (4, 8, 16):
        compute_part(S, rs, eps_list)  # no-op for indices already checkpointed
        p = pd.read_csv(_partial_path(S, len(rs)))
        assert sorted(p.i.unique()) == list(range(len(rs))), f"S={S}: incomplete checkpoint"
        assert len(p) == len(rs) * 3 * len(eps_list), f"S={S}: duplicate or missing rows"
        parts.append(p)
    df = pd.concat(parts, ignore_index=True).drop(columns="i").sort_values(["L", "S", "eps", "r"])
    df.to_csv(TABLES / "blao_validation_v7_curves.csv", index=False)
    summ = []
    edges = np.linspace(0, 1, 33)
    for (L, S, eps), g in df.groupby(["L", "S", "eps"]):
        by = g.groupby(pd.cut(g.r, edges), observed=True)[["R", "H"]].mean()
        summ.append({"lower_chain_L": int(L), "boundaries": STRUCTURES[int(L)], "S": int(S), "eps": float(eps),
                     "R": float(g.R.mean()), "H": float(g.H.mean()), "net_R_minus_H": float(g.R.mean() - g.H.mean()),
                     "gate_R_ge_H": bool(g.R.mean() >= g.H.mean()),
                     "p_faith_ok": float(g.p_faith_ok.mean()), "p_ext_ok": float(g.p_ext_ok.mean()), "p_bl_ok": float(g.p_bl_ok.mean()),
                     "bins_bl_better": [str(i) for i, v in by.iterrows() if v.R - v.H > 1e-6],
                     "bins_bl_worse": [str(i) for i, v in by.iterrows() if v.H - v.R > 1e-6],
                     "bins_net": {str(i): round(float(v.R - v.H), 6) for i, v in by.iterrows()}})
    out = {"design": "docs/BLAO_DESIGN.md r3.1 §5.5 V7", "status": "DETERMINISTIC VALIDATION (exact; not the stochastic pilot)",
           "weighting": f"phi uniform: r_j uniform on [0,1) via a Kronecker sequence (n = {args.npoints}); q' uniform on 0..15 (exact average)",
           "outcome": "boundary-local: corrected chunk j vs best-n-bit chunk j; one O-ext block at j; S shots on every block",
           "sanity": sanity, "cross_check": cross, "cells": summ}
    (TABLES / "blao_validation_v7.json").write_text(json.dumps(out, indent=1))
    for s in summ:
        print("L", s["lower_chain_L"], "S", s["S"], "eps", s["eps"], "R=%.5f H=%.5f net=%+.5f faith=%.4f ext=%.4f bl=%.4f" % (s["R"], s["H"], s["net_R_minus_H"], s["p_faith_ok"], s["p_ext_ok"], s["p_bl_ok"]))


if __name__ == "__main__":
    main()
