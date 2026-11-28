"""D-069 part V (VALIDATION, not a test): the trellis truncation check D = 16 against D = 20, extended from 150 trials
at n = 24 to every third primary D-061 shard at n = 12, 24 and 40 (1,000 phase clusters per register size, all three
strata; 3,000 trials in all).

Requested in the internal review of 28 Nov 2026 (item 13). The measurement records are regenerated bit for bit from
the D-061 test pool seed with the unchanged Stage 2/3 harness (research/overlap/arms.d20_shard). Nothing is a new
draw and no hypothesis is tested; the D-061 decisions are unaffected. The quantity reported is the fraction of trials
in which D = 16 and D = 20 return the same cell, on the overlap arm (EXT) and on the informed-shots arm at the EXT match.

    python -m research.overlap.run_d069_trunc [--workers 3]
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone

from research.overlap.run_stage3 import REPO, load_config, run_cell, shard_ids
from research.overlap.run_stage2 import lf_sha

OUT_ROOT = REPO / "research" / "results" / "d069_trunc"
CELLS = [(4, 12), (4, 24), (4, 40)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--resume", default=None, help="existing run id to complete")
    args = ap.parse_args(argv)
    cfg, chash = load_config()
    seed = int(cfg["master_seed"])  # the D-061 held-out pool, regenerated (validation re-decode only)
    run_id = args.resume or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_dir = OUT_ROOT / run_id
    (out_dir / "d20").mkdir(parents=True, exist_ok=True)
    tasks = []
    for m, n in CELLS:
        cell = next(c for c in cfg["cells"] if c["m"] == m and c["n"] == n)
        for sid in shard_ids(cfg, cell)[::3]:  # every third 50-phase shard: 20 shards, ~1/3 of each stratum
            tasks.append((cell, [sid]))
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_cell, cfg, c, str(out_dir), w, "d20", "test", seed): w[0][0] for c, w in tasks}
        for f in as_completed(futs):
            res = f.result()
            checks += res
            print(f"[{len(checks)}/{len(tasks)}] {futs[f]}: {res[0]['status']} ({time.time() - t0:.0f} s)", flush=True)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    man = {"design": "docs/DECISIONS.md D-069 (part V)", "label": "VALIDATION (truncation check; re-decode of the D-061 pool)",
           "run_id": run_id, "seed": seed, "config_hash": chash, "git_commit": commit,
           "code_sha256_16": {f: lf_sha(REPO / f)[:16] for f in ["research/overlap/arms.py", "research/overlap/trellis.py",
                                                                   "research/overlap/run_d069_trunc.py"]},
           "workers": args.workers, "wall_seconds": round(time.time() - t0, 1),
           "shards_pass": sum(r["status"] in ("PASS", "SKIP (exists)") for r in checks), "shards_total": len(checks),
           "failures": [r for r in checks if r["status"].startswith("FAIL")],
           "finished_utc": datetime.now(timezone.utc).isoformat(), "checks": sorted(checks, key=lambda r: r["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(man, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: man[k] for k in ("shards_pass", "shards_total", "wall_seconds")}))


if __name__ == "__main__":
    main()
