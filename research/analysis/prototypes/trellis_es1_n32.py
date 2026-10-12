"""Gate 3 of D-056 (run only after a Gate-2 GO): trellis cell-MAP on the frozen ES1 n=32 records. EXPLORATORY.

Per shard: re-run the committed es_shard and require every stored non-timing column to match; rebuild the outcome
streams (es1_bayes_replay.rebuild) and require the rebuilt counts to re-decode to the stored awqpe_bl (STATIC) and faithful
(SHOTS, upper match) outcomes; then decode STATIC (chunks + O-ext) and SHOTS (chunks at k_up) with the trellis at
D = 8, 12, 16. No p-values; equal-weight phase-cluster bootstrap CIs. Quantum costs are the stored ledger (D-053): SHOTS
at the upper match uses 1.41x the STATIC arm's U-queries; the arms are NOT equal-cost.

    python -m research.analysis.prototypes.trellis_es1_n32 --max-workers 8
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
from research.analysis.scripts.es1_audit import TIMING, part_a
from research.analysis.scripts.es1_bayes_replay import FROZEN_RUN, prefix_counts, rebuild
from research.awqpe import run_es_pilot as ES
from research.awqpe.baseline.awqpe import awqpe_vectorised
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.runner.core import REPO_ROOT
from research.awqpe.verification.theory import safe_epsilon

OUT_ROOT = REPO_ROOT / "research" / "results" / "trellis_es1_n32"
OUT_JSON = REPO_ROOT / "research" / "analysis" / "tables" / "trellis_es1_n32_EXPLORATORY.json"
DS, BATCH = (8, 12, 16), 25


def decode_batched(dec: ChainDecoder, specs, counts, T: int) -> np.ndarray:
    out = np.empty(T, dtype=np.int64)
    for a in range(0, T, BATCH):
        sl = slice(a, min(T, a + BATCH))
        out[sl] = dec.cell_map(dec.emissions([(s, c[sl]) for s, c in zip(specs, counts)]))[0]
    return out


def shard(cfg, spec):
    t0 = time.time()
    rows = ES.es_shard(cfg, spec)
    fro = pd.read_parquet(FROZEN_RUN / "shards" / f"{spec['shard_id']}.parquet")
    cols = [c for c in fro.columns if c not in TIMING]
    bad = [c for c in cols if not np.array_equal(rows[c].astype(str).to_numpy(), fro[c].astype(str).to_numpy())]
    chk = {"shard_id": spec["shard_id"], "mismatched": bad}
    if bad:
        return None, chk | {"status": "FAIL"}
    widths, phis, specs, streams, jit, Sc, dS = rebuild(cfg, spec)
    n, B, T = sum(widths), len(widths), len(phis)
    best = best_nbit_integer(phis, n)
    st = fro[fro.arm == "STATIC"].sort_values(["eps", "trial"])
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
            return None, chk | {"status": "FAIL", "reason": f"rebuilt counts do not reproduce stored outcomes ({e})"}
        flags[f"bl_ok_{e}"], flags[f"faith_shots_ok_{e}"] = bl, fa
    meta = st[st.eps == "0.9"]
    out = pd.DataFrame({"shard_id": spec["shard_id"], "trial": np.arange(T), "phase_id": meta.phase_id.to_numpy(),
                        "stratum": meta.stratum.to_numpy(), "best": best, "k_up": k_up, **flags})
    timing = {}
    for D in DS:
        dec = ChainDecoder(n, D)
        t1 = time.perf_counter()
        out[f"static_D{D}"] = decode_batched(dec, specs, chunk + ovl, T)
        out[f"shots_D{D}"] = decode_batched(dec, specs[:B], shots, T)
        timing[f"D{D}_ms_per_trial_path"] = 1e3 * (time.perf_counter() - t1) / (2 * T)
    import psutil
    mi = psutil.Process().memory_info()
    return out, chk | timing | {"status": "PASS", "seconds": round(time.time() - t0, 1),
                                "peak_mem_mb": round(getattr(mi, "peak_wset", mi.rss) / 2**20)}


def _work(cfg, spec, out_dir):
    df, chk = shard(cfg, spec)
    if df is not None:
        df.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    return chk


def boot(x, cl) -> dict:
    cm = pd.Series(x).astype(float).groupby(cl.to_numpy()).mean().to_numpy()
    rng = np.random.default_rng(0)
    lo, hi = np.quantile(cm[rng.integers(0, len(cm), (5000, len(cm)))].mean(axis=1), [0.025, 0.975])
    return {"est_pts": 100 * float(cm.mean()), "ci95_pts": [100 * float(lo), 100 * float(hi)]}


def summarize(d: pd.DataFrame) -> dict:
    ok = lambda col: (d[col] == d.best).astype(float).to_numpy()  # noqa: E731
    cl, s4 = d.phase_id, (d.stratum == "S4_uniform").to_numpy()
    out = {"trials": int(len(d)), "clusters": int(d.phase_id.nunique()),
           "rates": {"bl_0.9": float(d["bl_ok_0.9"].mean()), "bl_eps_safe": float(d["bl_ok_eps_safe"].mean()),
                     "faith_shots_0.9": float(d["faith_shots_ok_0.9"].mean()),
                     "faith_shots_eps_safe": float(d["faith_shots_ok_eps_safe"].mean())},
           "convergence": {"static_D12_vs_D16": float((d.static_D12 == d.static_D16).mean()),
                           "shots_D12_vs_D16": float((d.shots_D12 == d.shots_D16).mean()),
                           "static_D8_vs_D16": float((d.static_D8 == d.static_D16).mean()),
                           "shots_D8_vs_D16": float((d.shots_D8 == d.shots_D16).mean())}, "by_D": {}}
    for D in DS:
        tS, tH = ok(f"static_D{D}"), ok(f"shots_D{D}")
        r = {"trellis_static": float(tS.mean()), "trellis_shots": float(tH.mean()),
             "trellisShots_minus_trellisStatic": boot(tH - tS, cl)}
        for e in ("0.9", "eps_safe"):
            bl = d[f"bl_ok_{e}"].astype(float).to_numpy()
            fa = d[f"faith_shots_ok_{e}"].astype(float).to_numpy()
            r[f"trellisShots_minus_bl_{e}"] = boot(tH - bl, cl)
            r[f"bl_minus_trellisStatic_{e}"] = boot(bl - tS, cl)
            r[f"trellisShots_minus_faithShots_{e}"] = boot(tH - fa, cl)
            r[f"S4_trellisShots_minus_bl_{e}_pts"] = 100 * float((tH - bl)[s4].mean())
        out["by_D"][f"D{D}"] = r
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    gate = json.loads((REPO_ROOT / "research/analysis/tables/trellis_e1_validation_EXPLORATORY.json").read_text(encoding="utf-8"))
    if not gate.get("GO"):
        raise SystemExit("REFUSED: Gate 2 (E1 validation) did not return GO; n=32 application not authorised (D-056)")
    idn = part_a()
    if not idn["match_D049"] or idn["git_changed_since_freeze"]:
        raise SystemExit("ABORT: frozen ES1 code differs from D-049")
    man0 = json.loads((FROZEN_RUN / "manifest.json").read_text(encoding="utf-8"))
    cfg = man0["config"]
    specs = [s for s in ES.shard_specs(cfg) if sum(s["widths"]) == 32]
    if args.limit:
        specs = specs[:args.limit]
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.limit else "")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, cfg, s, str(out_dir)) for s in specs]
        for f in as_completed(futs):
            checks.append(f.result())
            if len(checks) % 25 == 0:
                print(f"{len(checks)}/{len(specs)} ({time.time() - t0:.0f}s)", flush=True)
    passed = sum(c["status"] == "PASS" for c in checks)
    man = {"design": "docs/DECISIONS.md D-056 (Gate 3)", "label": "EXPLORATORY trellis decoding of frozen ES1 n=32",
           "frozen_run": FROZEN_RUN.relative_to(REPO_ROOT).as_posix(), "frozen_config_hash": man0["config_hash"], "D": list(DS),
           "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in
                              ("research/analysis/prototypes/trellis_decoder.py", "research/analysis/prototypes/trellis_es1_n32.py",
                               "research/analysis/scripts/es1_bayes_replay.py")},
           "workers": args.max_workers, "wall_seconds": round(time.time() - t0, 1),
           "cpu_seconds_sum_of_shards": round(sum(c.get("seconds", 0) for c in checks), 1),
           "peak_mem_mb_max": max(c.get("peak_mem_mb", 0) for c in checks),
           "shards_requested": len(specs), "shards_passed": passed, "checks": sorted(checks, key=lambda c: c["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"run": out_dir.relative_to(REPO_ROOT).as_posix(), "passed": passed, "requested": len(specs)}, indent=1))
    if passed == len(specs) and not args.limit:
        d = pd.concat([pd.read_parquet(f) for f in sorted((out_dir / "shards").glob("*.parquet"))], ignore_index=True)
        summ = {"design": "docs/DECISIONS.md D-056 (Gate 3)", "label": "EXPLORATORY", "run": out_dir.relative_to(REPO_ROOT).as_posix(),
                "cost_note": "SHOTS at the upper match uses 1.41x the STATIC arm's U-queries (D-053 ledger); arms are not equal-cost",
                **summarize(d)}
        OUT_JSON.write_text(json.dumps(summ, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
