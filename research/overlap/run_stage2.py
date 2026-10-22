"""Stage 2 runner (DECISIONS D-060): DEV ONLY overlap development study.

    python -m research.overlap.run_stage2 --part ideal|noise|d20|all [--pilot] [--workers 4] [--run-id ID]

One task per (m, n, noise) cell; each task runs that cell's shards in order (resumable: finished shard parquets are
skipped) and clears the likelihood-table cache first, so a worker holds one cell's tables at a time. Output:
research/results/overlap_stage2_dev/<run_id>/{shards,d20}/*.parquet and manifest.json (config hash, code hashes,
per-shard status and timings). --pilot runs 2 shards per cell (first and last) for the pipeline check only.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "research" / "overlap" / "configs" / "stage2_dev.yaml"
OUT_ROOT = REPO / "research" / "results" / "overlap_stage2_dev"
CODE = ["research/overlap/arms.py", "research/overlap/run_stage2.py", "research/overlap/trellis.py", "research/overlap/likelihood.py",
        "research/overlap/allocate.py", "research/overlap/stitch.py", "research/overlap/sim.py", "research/overlap/geometry.py",
        "research/overlap/chernoff.py"]


def lf_sha(path: Path) -> str:
    """sha256 of the LF-normalised file (independent of the Windows CRLF working copy)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def load_config():
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    return cfg, lf_sha(CONFIG)[:16]


def cells(cfg, part):
    out = []
    if part in ("ideal", "all"):
        out += [{"m": int(m), "n": int(n), "noise": None, "setting": None} for m, ns in cfg["grid"].items() for n in ns]
    if part in ("noise", "all"):
        out += [{"m": int(m), "n": int(n), "noise": name, "setting": s}
                for m, ns in cfg["noise_cells"].items() for n in ns for name, s in cfg["noise_settings"].items()]
    return out


def phase_table(cfg, m, n):
    from research.overlap.sim import fresh_phase_pool
    return fresh_phase_pool([m] * (n // m), int(cfg["per_stratum"]), int(cfg["master_seed"]), strata=tuple(cfg["strata"]),
                            own_config=CONFIG)


def shard_ids(cfg, cell):
    per = int(cfg["phases_per_shard"])
    k = (len(cfg["strata"]) * int(cfg["per_stratum"]) + per - 1) // per
    tag = cell["noise"] or "ideal"
    return [(f"m{cell['m']}_n{cell['n']}_{tag}_c{i:02d}", i) for i in range(k)]


def run_cell(cfg, cell, out_dir, which, mode):
    from research.overlap import arms
    from research.overlap.likelihood import _table
    _table.cache_clear()
    tab = phase_table(cfg, cell["m"], cell["n"])
    per = int(cfg["phases_per_shard"])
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
            df = (arms.d20_shard if mode == "d20" else arms.run_shard)(cfg, cell, ph, sid)
            tmp = f.with_suffix(".tmp")
            df.to_parquet(tmp, index=False)
            tmp.replace(f)
            results.append({"shard_id": sid, "status": "PASS", "seconds": round(time.time() - t0, 1), "trials": len(df)})
        except Exception as e:  # recorded, never hidden
            results.append({"shard_id": sid, "status": f"FAIL: {type(e).__name__}: {e}"})
    _table.cache_clear()
    import psutil
    mi = psutil.Process().memory_info()
    for r in results:
        r["peak_mem_mb"] = round(getattr(mi, "peak_wset", mi.rss) / 2**20)
    return results


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--part", choices=["ideal", "noise", "d20", "all"], default="all")
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--per-stratum", type=int, default=None,
                    help="D-060 contingency: phases per stratum when the pilot projects more than 10 CPU-h (200)")
    args = ap.parse_args(argv)
    cfg, chash = load_config()
    if args.per_stratum is not None:
        if args.per_stratum != 200:
            raise SystemExit("only the pre-declared D-060 contingency (200 per stratum) is allowed")
        cfg = dict(cfg, per_stratum=200, per_stratum_override="200 (D-060 contingency; pilot projected > 10 CPU-h)")
    run_id = args.run_id or (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ("_pilot" if args.pilot else ""))
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True, exist_ok=True)
    (out_dir / "d20").mkdir(parents=True, exist_ok=True)
    tasks = []
    if args.part == "d20":
        for m, n in cfg["d20_cells"]:
            cell = {"m": int(m), "n": int(n), "noise": None, "setting": None}
            ids = shard_ids(cfg, cell)
            step = int(cfg["per_stratum"]) // int(cfg["phases_per_shard"])
            tasks.append((cell, [ids[s * step] for s in range(len(cfg["strata"]))], "d20"))
        args.workers = 1  # D = 20 tables need ~2 GB; one process
    else:
        for cell in cells(cfg, args.part):
            ids = shard_ids(cfg, cell)
            tasks.append((cell, [ids[0], ids[-1]] if args.pilot else ids, "main"))
    tasks.sort(key=lambda t: -t[0]["n"] * len(t[1]))  # big cells first for load balance
    t0 = time.time()
    checks = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_cell, cfg, c, str(out_dir), w, mode): c for c, w, mode in tasks}
        for f in as_completed(futs):
            res = f.result()
            checks += res
            c = futs[f]
            print(f"[{len(checks)}] m{c['m']} n{c['n']} {c['noise'] or 'ideal'}: "
                  f"{sum(r['status'] == 'PASS' for r in res)}/{len(res)} PASS ({time.time() - t0:.0f} s)", flush=True)
    man_f = out_dir / "manifest.json"
    prev = json.loads(man_f.read_text(encoding="utf-8")) if man_f.exists() else {"parts": []}
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", "research/overlap"], cwd=REPO, capture_output=True, text=True).stdout
    prev["parts"].append({"part": args.part, "pilot": args.pilot, "workers": args.workers, "wall_seconds": round(time.time() - t0, 1),
                          "cpu_seconds_sum_of_shards": round(sum(r.get("seconds", 0) for r in checks), 1),
                          "shards_pass": sum(r["status"] == "PASS" for r in checks), "shards_total": len(checks),
                          "failures": [r for r in checks if r["status"].startswith("FAIL")], "git_commit": commit,
                          "overlap_tree_dirty": bool(dirty.strip()), "finished_utc": datetime.now(timezone.utc).isoformat(),
                          "checks": sorted(checks, key=lambda r: r["shard_id"])})
    prev.update({"design": "docs/DECISIONS.md D-060", "label": "DEV ONLY; exploratory (Stage 2)", "run_id": run_id,
                 "config": cfg, "config_hash": chash, "code_sha256_16": {f: lf_sha(REPO / f)[:16] for f in CODE}})
    man_f.write_text(json.dumps(prev, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: prev["parts"][-1][k] for k in ("part", "shards_pass", "shards_total", "wall_seconds", "cpu_seconds_sum_of_shards")}))


if __name__ == "__main__":
    main()
