"""Stage 3 runner (DECISIONS D-061): the confirmatory test, and its development pipeline check.

    python -m research.overlap.run_stage3 --pipeline [--workers 5]              # dev seed, 2 shards per cell + D=20
    python -m research.overlap.run_stage3 --test --single-look [--workers 5]    # held-out pool, run once

The measurement and decoding code is the Stage 2 harness (research/overlap/arms.py), unchanged. Cells, pool sizes and
seeds come from research/overlap/configs/stage3_test.yaml. --test refuses to start if any test run already exists
(single look). Output: research/results/overlap_stage3/<run_id>/{shards,d20}/*.parquet and manifest.json.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import yaml

from research.overlap.run_stage2 import CODE as CODE2
from research.overlap.run_stage2 import lf_sha

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "research" / "overlap" / "configs" / "stage3_test.yaml"
OUT_ROOT = REPO / "research" / "results" / "overlap_stage3"
CODE = CODE2 + ["research/overlap/run_stage3.py", "research/analysis/scripts/summarize_stage3.py"]


def load_config():
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8")), lf_sha(CONFIG)[:16]


def phase_table(cfg, cell, split, seed):
    from research.overlap.sim import fresh_phase_pool
    m, n = int(cell["m"]), int(cell["n"])
    return fresh_phase_pool([m] * (n // m), int(cell["per_stratum"]), int(seed), strata=tuple(cfg["strata"]), split=split,
                            own_config=CONFIG, authorisation="D-061" if split == "test" else None)


def shard_ids(cfg, cell):
    per = int(cfg["phases_per_shard"])
    total = len(cfg["strata"]) * int(cell["per_stratum"])
    return [(f"m{cell['m']}_n{cell['n']}_c{i:03d}", i) for i in range((total + per - 1) // per)]


def run_cell(cfg, cell, out_dir, which, mode, split, seed):
    from research.overlap import arms
    from research.overlap.likelihood import _table
    _table.cache_clear()
    tab = phase_table(cfg, cell, split, seed)
    per = int(cfg["phases_per_shard"])
    run_cfg = dict(cfg, master_seed=int(seed))  # the simulator and tie jitter are keyed by the pool's seed
    sub = Path(out_dir) / ("d20" if mode == "d20" else "shards")
    results = []
    for sid, i in which:
        f = sub / f"{sid}.parquet"
        if f.exists():
            results.append({"shard_id": sid, "status": "SKIP (exists)"})
            continue
        ph = tab.iloc[i * per:(i + 1) * per].reset_index(drop=True)
        t0 = time.time()
        try:
            df = (arms.d20_shard if mode == "d20" else arms.run_shard)(run_cfg, {"m": cell["m"], "n": cell["n"], "noise": None}, ph, sid)
            df["role"] = cell["role"]
            tmp = f.with_suffix(".tmp")
            df.to_parquet(tmp, index=False)
            tmp.replace(f)
            results.append({"shard_id": sid, "status": "PASS", "seconds": round(time.time() - t0, 1), "trials": len(df)})
        except Exception as e:  # recorded, never hidden
            results.append({"shard_id": sid, "status": f"FAIL: {type(e).__name__}: {e}"})
    _table.cache_clear()
    return results


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pipeline", action="store_true")
    g.add_argument("--test", action="store_true")
    ap.add_argument("--single-look", action="store_true", help="required with --test")
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args(argv)
    cfg, chash = load_config()
    if args.test:
        if not args.single_look:
            raise SystemExit("--test needs --single-look")
        prior = [p for p in OUT_ROOT.glob("*") if p.is_dir() and not p.name.endswith("_pipeline")] if OUT_ROOT.exists() else []
        if prior:
            raise SystemExit(f"REFUSED: a test run already exists ({prior[0].name}); D-061 allows a single look")
        split, seed, tag = "test", int(cfg["master_seed"]), ""
    else:
        split, seed, tag = "dev", int(cfg["pipeline_master_seed"]), "_pipeline"
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + tag
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True, exist_ok=True)
    (out_dir / "d20").mkdir(parents=True, exist_ok=True)
    tasks = []
    for cell in cfg["cells"]:
        ids = shard_ids(cfg, cell)
        tasks.append((cell, [ids[0], ids[-1]] if args.pipeline else ids, "main"))
    d20 = []
    for m, n in cfg["d20_cells"]:
        cell = next(c for c in cfg["cells"] if c["m"] == m and c["n"] == n)
        ids = shard_ids(cfg, cell)
        step = int(cell["per_stratum"]) // int(cfg["phases_per_shard"])
        d20.append((cell, [ids[0]] if args.pipeline else [ids[s * step] for s in range(len(cfg["strata"]))], "d20"))
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_cell, cfg, c, str(out_dir), w, mode, split, seed): c for c, w, mode in tasks}
        for f in as_completed(futs):
            res = f.result()
            checks += res
            c = futs[f]
            print(f"[{len(checks)}] m{c['m']} n{c['n']}: {sum(r['status'] == 'PASS' for r in res)}/{len(res)} PASS ({time.time() - t0:.0f} s)", flush=True)
    for c, w, mode in d20:  # D = 20 tables need ~2 GB: serial, after the pool
        checks += run_cell(cfg, c, str(out_dir), w, mode, split, seed)
        print(f"[d20] m{c['m']} n{c['n']} done ({time.time() - t0:.0f} s)", flush=True)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", "research/overlap", "research/analysis/scripts/summarize_stage3.py"],
                           cwd=REPO, capture_output=True, text=True).stdout
    man = {"design": "docs/DECISIONS.md D-061", "label": "CONFIRMATORY (D-061)" if args.test else "PIPELINE CHECK (dev seed; D-061)",
           "run_id": run_id, "mode": "test" if args.test else "pipeline", "split": split, "seed": seed, "config": cfg,
           "config_hash": chash, "code_sha256_16": {f: lf_sha(REPO / f)[:16] for f in CODE}, "git_commit": commit,
           "code_tree_dirty": bool(dirty.strip()), "workers": args.workers, "wall_seconds": round(time.time() - t0, 1),
           "cpu_seconds_sum_of_shards": round(sum(r.get("seconds", 0) for r in checks), 1),
           "shards_pass": sum(r["status"] == "PASS" for r in checks), "shards_total": len(checks),
           "failures": [r for r in checks if r["status"].startswith("FAIL")],
           "finished_utc": datetime.now(timezone.utc).isoformat(), "checks": sorted(checks, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: man[k] for k in ("mode", "shards_pass", "shards_total", "wall_seconds", "cpu_seconds_sum_of_shards", "code_tree_dirty")}))


if __name__ == "__main__":
    main()
