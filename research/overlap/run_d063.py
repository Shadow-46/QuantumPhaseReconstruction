"""D-063 runner: the development pilot and the single-look confirmatory test (DECISIONS D-063 and amendment 1).

    python -m research.overlap.run_d063 --pilot [--workers 5]               # dev seed, per_stratum_pilot phases
    python -m research.overlap.run_d063 --test --single-look [--workers 5]  # held-out pool, run once

Cells, sizes and seeds come from research/overlap/configs/d063_test.yaml; the shards are research/overlap/d063.py.
--test refuses to start if any test run already exists. Output: research/results/d063/<run_id>/shards/*.parquet and
manifest.json (config hash, code hashes, commit, dirty flag, timings).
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
CONFIG = REPO / "research" / "overlap" / "configs" / "d063_test.yaml"
OUT_ROOT = REPO / "research" / "results" / "d063"
CODE = CODE2 + ["research/overlap/d063.py", "research/overlap/shukla_vedula.py", "research/overlap/run_d063.py",
                "research/analysis/scripts/summarize_d063.py"]


def load_config():
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8")), lf_sha(CONFIG)[:16]


def cell_id(cell) -> str:
    return f"{cell['family']}_m{cell['m']}_n{cell['n']}_{cell['noise'] or 'ideal'}"


def phase_table(cfg, cell, split, seed, per_stratum):
    from research.overlap.d063 import d063_phase_pool
    m, n = int(cell["m"]), int(cell["n"])
    return d063_phase_pool([m] * (n // m), per_stratum, int(seed), cfg["strata"], split=split, own_config=CONFIG,
                           authorisation="D-063" if split == "test" else None)


def shard_ids(cfg, cell, per_stratum):
    per = int(cfg["phases_per_shard"])
    total = len(cfg["strata"]) * int(per_stratum)
    return [(f"{cell_id(cell)}_c{i:03d}", i) for i in range((total + per - 1) // per)]


def run_cell(cfg, cell, out_dir, which, split, seed, per_stratum):
    from research.overlap import d063
    from research.overlap.likelihood import _table
    _table.cache_clear()
    tab = phase_table(cfg, cell, split, seed, per_stratum)
    per = int(cfg["phases_per_shard"])
    run_cfg = dict(cfg, master_seed=int(seed))  # the simulator and tie jitter are keyed by the pool's seed
    results = []
    for sid, i in which:
        f = Path(out_dir) / "shards" / f"{sid}.parquet"
        if f.exists():
            results.append({"shard_id": sid, "status": "SKIP (exists)"})
            continue
        ph = tab.iloc[i * per:(i + 1) * per].reset_index(drop=True)
        t0 = time.time()
        try:
            df = d063.run_shard(run_cfg, cell, ph, sid)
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
    g.add_argument("--pilot", action="store_true")
    g.add_argument("--test", action="store_true")
    ap.add_argument("--single-look", action="store_true", help="required with --test")
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args(argv)
    cfg, chash = load_config()
    if args.test:
        if not args.single_look:
            raise SystemExit("--test needs --single-look")
        prior = [p for p in OUT_ROOT.glob("*") if p.is_dir() and not p.name.endswith("_pilot")] if OUT_ROOT.exists() else []
        if prior:
            raise SystemExit(f"REFUSED: a test run already exists ({prior[0].name}); D-063 allows a single look")
        split, seed, per_stratum, tag = "test", int(cfg["master_seed"]), int(cfg["per_stratum_test"]), ""
    else:
        split, seed, per_stratum, tag = "dev", int(cfg["pilot_master_seed"]), int(cfg["per_stratum_pilot"]), "_pilot"
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + tag
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True, exist_ok=True)
    # split every cell into chunks of shards so the pool stays busy
    tasks = []
    for cell in cfg["cells"]:
        ids = shard_ids(cfg, cell, per_stratum)
        step = max(1, len(ids) // 6)
        tasks += [(cell, ids[i:i + step]) for i in range(0, len(ids), step)]
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_cell, cfg, c, str(out_dir), w, split, seed, per_stratum): c for c, w in tasks}
        for f in as_completed(futs):
            res = f.result()
            checks += res
            c = futs[f]
            print(f"[{len(checks)}] {cell_id(c)}: {sum(r['status'] == 'PASS' for r in res)}/{len(res)} PASS "
                  f"({time.time() - t0:.0f} s)", flush=True)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--"] + CODE + ["research/overlap/configs/d063_test.yaml"],
                           cwd=REPO, capture_output=True, text=True).stdout
    man = {"design": "docs/DECISIONS.md D-063", "label": "CONFIRMATORY (D-063)" if args.test else "DEV PILOT (D-063; not a result)",
           "run_id": run_id, "mode": "test" if args.test else "pilot", "split": split, "seed": seed, "per_stratum": per_stratum,
           "config": cfg, "config_hash": chash, "code_sha256_16": {f: lf_sha(REPO / f)[:16] for f in CODE},
           "git_commit": commit, "code_tree_dirty": bool(dirty.strip()), "workers": args.workers,
           "wall_seconds": round(time.time() - t0, 1),
           "cpu_seconds_sum_of_shards": round(sum(r.get("seconds", 0) for r in checks), 1),
           "shards_pass": sum(r["status"] == "PASS" for r in checks), "shards_total": len(checks),
           "failures": [r for r in checks if r["status"].startswith("FAIL")],
           "finished_utc": datetime.now(timezone.utc).isoformat(), "checks": sorted(checks, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: man[k] for k in ("mode", "shards_pass", "shards_total", "wall_seconds", "cpu_seconds_sum_of_shards",
                                         "code_tree_dirty")}))


if __name__ == "__main__":
    main()
