"""ES2 development pilot (DECISIONS D-057). DEV SPLIT ONLY; exploratory; no claim.

Generates ES1-design trials with the committed es_shard (STATIC overlap vs round-robin SHOTS at U >= U(STATIC)) on the
development split for n in {12, 16, 24, 32, 40}, rebuilds the outcome streams, checks that the rebuilt counts re-decode
to es_shard's awqpe_bl and faithful outcomes, and decodes both arms with the trellis cell-MAP prototype (D = 12, 16).

    python -m research.analysis.prototypes.es2_dev_pilot --max-workers 8
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.prototypes.trellis_decoder import ChainDecoder
from research.analysis.prototypes.trellis_es1_n32 import decode_batched
from research.analysis.scripts.es1_bayes_replay import prefix_counts, rebuild
from research.awqpe import run_es_pilot as ES
from research.awqpe.baseline.awqpe import awqpe_vectorised
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import safe_epsilon

CFG = {"experiment_id": "es2_dev_pilot", "master_seed": 20261021, "split": "dev",
       "strata": ["S1_final_half", "S2_boundary", "S4_uniform"], "per_stratum": 100, "replicates": 3,
       "partitions": [[4] * b for b in (3, 4, 6, 8, 10)], "phases_per_shard": 25, "chunk_shots": 8, "batch": 4,
       "local_tau": 0.5, "max_extra_batches_per_chunk": 8, "likelihood_refine": {"12": 3}}
OUT_ROOT = REPO_ROOT / "research" / "results" / "es2_dev_pilot"
OUT_JSON = REPO_ROOT / "research" / "analysis" / "tables" / "es2_dev_pilot_DEV.json"
DS = (12, 16)


def shard(spec):
    t0 = time.time()
    rows = ES.es_shard(CFG, spec)
    st = rows[rows.arm == "STATIC"].sort_values(["eps", "trial"])
    widths, phis, specs, streams, jit, Sc, dS = rebuild(CFG, spec)
    n, B, T = sum(widths), len(widths), len(phis)
    best = best_nbit_integer(phis, n)
    k_up = st[st.eps == "0.9"].k_up.to_numpy()
    chunk = [prefix_counts(streams[b], np.full(T, Sc), specs[b].M) for b in range(B)]
    ovl = [prefix_counts(streams[B + i], np.full(T, dS), specs[B + i].M) for i in range(B - 1)]
    shots = [prefix_counts(streams[b], Sc + dS * (k_up // B + (b < k_up % B)), specs[b].M) for b in range(B)]
    flags = {}
    for e, v in (("0.9", 0.9), ("eps_safe", safe_epsilon(widths))):
        ext = {j: (ovl[j], 1, np.ones(T, dtype=bool), jit[B + j]) for j in range(B - 1)}
        bl = awqpe_bl_decode(chunk, widths, v, jit[:B], ext) == best
        fa = awqpe_vectorised(shots, widths, v, jitter=jit[:B])["estimate"] == best
        se = st[st.eps == e]
        if not (np.array_equal(bl, se.bl_exact.to_numpy()) and np.array_equal(fa, se.shots_exact_up.to_numpy())):
            return None, {"shard_id": spec["shard_id"], "status": "FAIL", "reason": f"rebuild mismatch ({e})"}
        flags[f"bl_ok_{e}"], flags[f"faith_shots_ok_{e}"] = bl, fa
    meta = st[st.eps == "0.9"]
    out = pd.DataFrame({"shard_id": spec["shard_id"], "n": n, "trial": np.arange(T), "phase_id": meta.phase_id.to_numpy(),
                        "stratum": meta.stratum.to_numpy(), "best": best, "k_up": k_up,
                        "u_ratio": (meta.u_shots_up / meta.u_arm).to_numpy(), **flags})
    for D in DS:
        dec = ChainDecoder(n, D)
        out[f"static_D{D}"] = decode_batched(dec, specs, chunk + ovl, T)
        out[f"shots_D{D}"] = decode_batched(dec, specs[:B], shots, T)
    return out, {"shard_id": spec["shard_id"], "status": "PASS", "seconds": round(time.time() - t0, 1)}


def _work(spec, out_dir):
    df, chk = shard(spec)
    if df is not None:
        df.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    return chk


def boot(x, cl) -> dict:
    cm = pd.Series(x).groupby(cl.to_numpy()).mean().to_numpy()
    rng = np.random.default_rng(0)
    lo, hi = np.quantile(cm[rng.integers(0, len(cm), (5000, len(cm)))].mean(axis=1), [0.025, 0.975])
    return {"est_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)],
            "cluster_sd": float(cm.std(ddof=1)), "clusters": int(len(cm))}


def summarize(d: pd.DataFrame) -> dict:
    out = {}
    for n, g in d.groupby("n"):
        ok = lambda c: (g[c] == g.best).astype(float).to_numpy()  # noqa: E731
        cl = g.phase_id
        tS, tH, bl = ok("static_D16"), ok("shots_D16"), g["bl_ok_0.9"].astype(float).to_numpy()
        s4 = (g.stratum == "S4_uniform").to_numpy()
        out[f"n{n}"] = {"trials": int(len(g)), "u_ratio_mean": float(g.u_ratio.mean()),
                        "rates": {"trellis_static": float(tS.mean()), "trellis_shots": float(tH.mean()), "bl": float(bl.mean()),
                                  "faith_shots_0.9": float(g["faith_shots_ok_0.9"].mean())},
                        "P1_trellisStatic_minus_trellisShots": boot(tS - tH, cl),
                        "P2_trellisShots_minus_bl": boot(tH - bl, cl),
                        "P3_trellisStatic_minus_bl": boot(tS - bl, cl),
                        "S4": {"P1_pts": 100 * float((tS - tH)[s4].mean()), "P2_pts": 100 * float((tH - bl)[s4].mean())},
                        "D12_vs_D16": {"static": float((g.static_D12 == g.static_D16).mean()),
                                       "shots": float((g.shots_D12 == g.shots_D16).mean())}}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-workers", type=int, default=8)
    args = ap.parse_args()
    specs = ES.shard_specs(CFG)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, s, str(out_dir)) for s in specs]
        for f in as_completed(futs):
            checks.append(f.result())
    passed = sum(c["status"] == "PASS" for c in checks)
    man = {"design": "docs/DECISIONS.md D-057", "label": "DEV PILOT (development split; no claim)", "config": CFG,
           "config_sha256_16": hashlib.sha256(json.dumps(CFG, sort_keys=True).encode()).hexdigest()[:16],
           "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in
                              ("research/analysis/prototypes/es2_dev_pilot.py", "research/analysis/prototypes/trellis_decoder.py",
                               "research/awqpe/run_es_pilot.py")},
           "workers": args.max_workers, "wall_seconds": round(time.time() - t0, 1),
           "shards_requested": len(specs), "shards_passed": passed, "checks": sorted(checks, key=lambda c: c["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1) + "\n", encoding="utf-8")
    if passed != len(specs):
        raise SystemExit(f"{len(specs) - passed} shards failed; see manifest")
    d = pd.concat([pd.read_parquet(f) for f in sorted((out_dir / "shards").glob("*.parquet"))], ignore_index=True)
    summ = {"design": "docs/DECISIONS.md D-057", "label": "DEV PILOT (development split; exploratory; no claim)",
            "run": out_dir.relative_to(REPO_ROOT).as_posix(), "decoder": "trellis cell-MAP prototype, D=16 primary",
            "by_n": summarize(d)}
    OUT_JSON.write_text(json.dumps(summ, indent=1) + "\n", encoding="utf-8")
    for k, r in summ["by_n"].items():
        print(k, {q: round(r[q]["est_pts"], 2) for q in ("P1_trellisStatic_minus_trellisShots", "P2_trellisShots_minus_bl",
                                                          "P3_trellisStatic_minus_bl")}, "U", round(r["u_ratio_mean"], 3), r["D12_vs_D16"])


if __name__ == "__main__":
    main()
