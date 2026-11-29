"""D-069 Part W (VALIDATION, not a test): trellis truncation check D = 16 against D = 20 on the window-width cells of
Test 2 (D-063 family W: [2]^20 at n = 40 and [6]^6 at n = 36), extending Part V (4-bit windows) to 2- and 6-bit windows.

Every third 50-phase shard of each W cell of the D-063 held-out pool (seed 20261027) is regenerated bit for bit with the
frozen D-063 pieces (d063._setup, rr_path, match_brackets, d063._counts_at; none edited), and the two trellis arms of
Test 2 are decoded at D = 16 and D = 20: EXT (chunks + one O-ext batch per boundary) and RR at the upper U match.
Replay check: for every shard, `best` and the D = 16 success flags must equal the frozen D-063 shard trial by trial;
a mismatch is recorded as FAIL and the run is not summarised. No hypothesis is tested; the D-063 decisions are
unaffected. Output: research/results/d069_trunc_w/<run_id>/{d20/*.parquet, manifest.json}.

    python -m research.overlap.run_d069_trunc_w --pilot          # one shard per cell, timing and memory only
    python -m research.overlap.run_d069_trunc_w [--workers 1]
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from research.overlap.run_d063 import CONFIG, load_config, phase_table, shard_ids
from research.overlap.run_stage2 import lf_sha

REPO = Path(__file__).resolve().parents[2]
OUT_ROOT = REPO / "research" / "results" / "d069_trunc_w"
FROZEN = REPO / "research" / "results" / "d063" / "20261025T065202Z" / "shards"
D_HIGH = 20


def w_d20_shard(cfg: dict, cell: dict, phases: pd.DataFrame, shard_id: str) -> pd.DataFrame:
    """Counts exactly as d063.nw_shard (ideal W cells); trellis on EXT and on RR(upper match) at D_decode and D = 20."""
    from research.overlap import d063
    from research.overlap.arms import _decode, _q, rr_path
    from research.overlap.likelihood import _table
    from research.overlap.sim import match_brackets

    m, n, noise, cw, B, sim = d063._setup(cfg, cell, phases)
    D, S0, dS, T = int(cfg["D_decode"]), int(cfg["chunk_shots"]), int(cfg["batch"]), sim.T
    chunks, ext_w, rows_ix = cw["chunks"], cw["ext"], np.arange(T)
    full = lambda S: np.full(T, S, dtype=np.int64)  # noqa: E731
    best = sim.best()
    base = [sim.prefix_counts(c, full(S0)) for c in chunks]
    ext_cnt = base + [sim.prefix_counts(w, full(dS)) for w in ext_w]
    U_ext = full(int(S0 * _q(chunks).sum() + dS * _q(ext_w).sum()))
    P, Up = rr_path(chunks, S0, U_ext, dS)
    _, up = match_brackets(Up, U_ext)
    cu = d063._counts_at(sim, chunks, P, up, rows_ix)
    out = {"shard_id": shard_id, "m": m, "n": n, "trial": rows_ix, "phase_id": phases["phase_id"].to_numpy(),
           "stratum": phases["stratum"].to_numpy(), "best": best, "valid_RR": up >= 0}
    sec = {}
    for Dx in (D, D_HIGH):
        t0 = time.perf_counter()
        out[f"EXT_D{Dx}"] = _decode(chunks + ext_w, ext_cnt, n, Dx, noise)
        out[f"RR_D{Dx}"] = np.where(up >= 0, _decode(chunks, cu, n, Dx, noise), -1)
        _table.cache_clear()
        sec[Dx] = time.perf_counter() - t0
    df = pd.DataFrame(out)
    for Dx in (D, D_HIGH):
        df[f"sec_D{Dx}"] = sec[Dx]
    return df


def replay_check(df: pd.DataFrame, shard_id: str, D: int) -> str | None:
    """None if `best` and the D = 16 success flags equal the frozen D-063 shard trial by trial, else the reason."""
    f = FROZEN / f"{shard_id}.parquet"
    if not f.exists():
        return f"frozen shard {f.name} missing"
    fr = pd.read_parquet(f, columns=["phase_id", "best", "ok_EXT_trellis", "ok_RR_trellis"])
    if len(fr) != len(df) or not (fr.phase_id.to_numpy() == df.phase_id.to_numpy()).all():
        return "phase ids differ"
    if not (fr.best.to_numpy() == df.best.to_numpy()).all():
        return "best differs"
    if not (fr.ok_EXT_trellis.to_numpy() == (df[f"EXT_D{D}"] == df.best).to_numpy()).all():
        return "EXT D16 success differs"
    if not (fr.ok_RR_trellis.to_numpy() == ((df[f"RR_D{D}"] == df.best) & df.valid_RR).to_numpy()).all():
        return "RR D16 success differs"
    return None


def run_one(cfg, cell, out_dir, sid, i, per_stratum):
    from research.overlap.likelihood import _table
    _table.cache_clear()
    seed = int(cfg["master_seed"])
    tab = phase_table(cfg, cell, "test", seed, per_stratum)
    per = int(cfg["phases_per_shard"])
    f = Path(out_dir) / "d20" / f"{sid}.parquet"
    if f.exists():
        return {"shard_id": sid, "status": "SKIP (exists)"}
    ph = tab.iloc[i * per:(i + 1) * per].reset_index(drop=True)
    t0 = time.time()
    try:
        df = w_d20_shard(dict(cfg, master_seed=seed), cell, ph, sid)
        why = replay_check(df, sid, int(cfg["D_decode"]))
        try:
            import psutil
            peak = round(psutil.Process().memory_info().peak_wset / 2**30, 2)
        except Exception:  # noqa: BLE001  (memory is informational only)
            peak = None
        if why is not None:
            return {"shard_id": sid, "status": f"FAIL: replay {why}", "peak_GiB": peak}
        tmp = f.with_suffix(".tmp")
        df.to_parquet(tmp, index=False)
        tmp.replace(f)
        return {"shard_id": sid, "status": "PASS", "seconds": round(time.time() - t0, 1), "trials": len(df),
                "sec_D16": round(float(df.sec_D16.iloc[0]), 1), "sec_D20": round(float(df.sec_D20.iloc[0]), 1),
                "peak_GiB": peak}
    except Exception as e:  # recorded, never hidden
        return {"shard_id": sid, "status": f"FAIL: {type(e).__name__}: {e}"}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--pilot", action="store_true", help="one shard per cell (timing and memory only)")
    ap.add_argument("--resume", default=None)
    args = ap.parse_args(argv)
    cfg, chash = load_config()
    per_stratum = int(cfg["per_stratum_test"])
    run_id = args.resume or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.pilot else "")
    out_dir = OUT_ROOT / run_id
    (out_dir / "d20").mkdir(parents=True, exist_ok=True)
    tasks = []
    for cell in (c for c in cfg["cells"] if c["family"] == "W"):
        ids = shard_ids(cfg, cell, per_stratum)
        for sid, i in (ids[:1] if args.pilot else ids[::3]):  # every third shard: 20 per cell, 1,000 trials
            tasks.append((cell, sid, i))
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_one, cfg, c, str(out_dir), sid, i, per_stratum): sid for c, sid, i in tasks}
        for f in as_completed(futs):
            r = f.result()
            checks.append(r)
            print(f"[{len(checks)}/{len(tasks)}] {r}", flush=True)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "research/overlap"], cwd=REPO, capture_output=True,
                                text=True).stdout.strip())
    man = {"design": "docs/DECISIONS.md D-069 (part W)",
           "label": "VALIDATION (truncation check; re-decode of the D-063 family W pool)" + (" PILOT" if args.pilot else ""),
           "run_id": run_id, "seed": int(cfg["master_seed"]), "config": CONFIG.name, "config_hash": chash,
           "git_commit": commit, "code_dirty": dirty,
           "code_sha256_16": {f: lf_sha(REPO / f)[:16] for f in ["research/overlap/d063.py", "research/overlap/arms.py",
                                                                   "research/overlap/trellis.py",
                                                                   "research/overlap/run_d069_trunc_w.py"]},
           "workers": args.workers, "wall_seconds": round(time.time() - t0, 1),
           "shards_pass": sum(r["status"] in ("PASS", "SKIP (exists)") for r in checks), "shards_total": len(checks),
           "failures": [r for r in checks if r["status"].startswith("FAIL")],
           "finished_utc": datetime.now(timezone.utc).isoformat(), "checks": sorted(checks, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: man[k] for k in ("shards_pass", "shards_total", "wall_seconds")}))


if __name__ == "__main__":
    main()
