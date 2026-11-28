"""D-069 Part Q runner: windowed QPE against windowless baselines at equal cost (DECISIONS D-069 Part Q).

    python -m research.overlap.run_d069q --pilot [--workers 5]              # dev seed, pilot_per_stratum per stratum
    python -m research.overlap.run_d069q --test --single-look [--workers 5] # held-out pool, run once

Output: research/results/d069q/<run_id>/{shards/*.parquet, manifest.json}. --test refuses to start if any test run
already exists (single look) or if the code differs from the hashes frozen in configs/d069q_frozen_hashes.json.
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

from research.overlap.run_stage2 import lf_sha

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "research" / "overlap" / "configs" / "d069q_test.yaml"
FROZEN = REPO / "research" / "overlap" / "configs" / "d069q_frozen_hashes.json"
OUT_ROOT = REPO / "research" / "results" / "d069q"
CODE = ["research/overlap/d069q.py", "research/overlap/run_d069q.py", "research/overlap/trellis.py",
        "research/overlap/sim.py", "research/overlap/arms.py", "research/analysis/scripts/summarize_d069q.py"]


def phase_table(cfg, cell, split, seed, per_stratum):
    from research.awqpe.phases import make_phase_table
    from research.overlap.sim import prior_master_seeds
    if int(seed) in prior_master_seeds(exclude=CONFIG):
        raise ValueError(f"master seed {seed} was used by a prior pool")
    m, n = int(cell["m"]), int(cell["n"])
    return make_phase_table([m] * (n // m), int(per_stratum), split, int(seed), strata=tuple(cfg["strata"]))


def run_cell(cfg, cell, out_dir, split, seed, per_stratum):
    from research.overlap.d069q import q_shard
    from research.overlap.likelihood import _table
    tab = phase_table(cfg, cell, split, seed, per_stratum)
    per = int(cfg["phases_per_shard"])
    run_cfg = dict(cfg, master_seed=int(seed))
    res = []
    for i in range((len(tab) + per - 1) // per):
        sid = f"m{cell['m']}_n{cell['n']}_c{i:03d}"
        f = Path(out_dir) / "shards" / f"{sid}.parquet"
        if f.exists():
            res.append({"shard_id": sid, "status": "SKIP (exists)"})
            continue
        t0 = time.time()
        try:
            df = q_shard(run_cfg, cell, tab.iloc[i * per:(i + 1) * per].reset_index(drop=True), sid)
            tmp = f.with_suffix(".tmp")
            df.to_parquet(tmp, index=False)
            tmp.replace(f)
            res.append({"shard_id": sid, "status": "PASS", "seconds": round(time.time() - t0, 1), "trials": len(df)})
        except Exception as e:  # recorded, never hidden
            res.append({"shard_id": sid, "status": f"FAIL: {type(e).__name__}: {e}"})
    _table.cache_clear()
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pilot", action="store_true")
    g.add_argument("--test", action="store_true")
    ap.add_argument("--single-look", action="store_true")
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args(argv)
    cfg, chash = yaml.safe_load(CONFIG.read_text(encoding="utf-8")), lf_sha(CONFIG)[:16]
    code = {f: lf_sha(REPO / f)[:16] for f in CODE}
    if args.test:
        if not args.single_look:
            raise SystemExit("--test needs --single-look")
        prior = [p for p in OUT_ROOT.glob("*") if p.is_dir() and not p.name.endswith("_pilot")] if OUT_ROOT.exists() else []
        if prior:
            raise SystemExit(f"REFUSED: a test run already exists ({prior[0].name}); D-069 Part Q allows a single look")
        frozen = json.loads(FROZEN.read_text(encoding="utf-8"))
        if frozen.get("config") != chash or frozen.get("code") != code:
            raise SystemExit("REFUSED: config or code differs from the frozen hashes")
        split, seed, per, tag = "test", int(cfg["master_seed"]), None, ""
    else:
        split, seed, per, tag = "dev", int(cfg["pilot_master_seed"]), int(cfg["pilot_per_stratum"]), "_pilot"
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + tag
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True, exist_ok=True)
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_cell, cfg, c, str(out_dir), split, seed, per or c["per_stratum"]): c for c in cfg["cells"]}
        for f in as_completed(futs):
            r = f.result()
            checks += r
            c = futs[f]
            print(f"n{c['n']}: {sum(x['status'] == 'PASS' for x in r)}/{len(r)} PASS ({time.time() - t0:.0f} s)", flush=True)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", *CODE], cwd=REPO, capture_output=True, text=True).stdout
    man = {"design": "docs/DECISIONS.md D-069 Part Q", "label": "CONFIRMATORY (D-069 Part Q)" if args.test else "PILOT (dev seed)",
           "run_id": run_id, "split": split, "seed": seed, "config_hash": chash, "code_sha256_16": code, "git_commit": commit,
           "code_tree_dirty": bool(dirty.strip()), "wall_seconds": round(time.time() - t0, 1),
           "cpu_seconds_sum_of_shards": round(sum(x.get("seconds", 0) for x in checks), 1),
           "shards_pass": sum(x["status"] == "PASS" for x in checks), "shards_total": len(checks),
           "failures": [x for x in checks if x["status"].startswith("FAIL")],
           "finished_utc": datetime.now(timezone.utc).isoformat(), "checks": sorted(checks, key=lambda x: x["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: man[k] for k in ("label", "shards_pass", "shards_total", "wall_seconds", "code_tree_dirty")}))


if __name__ == "__main__":
    main()
