"""Gate 2 of D-056: validate the trellis cell-MAP prototype on frozen E1 records against the D1-R reference. EXPLORATORY.

Fixed sample: 20 shards per register, evenly spaced over the sorted shard ids. Each shard is replayed with the D1-R hooks
(d1r_refine._hooked_replay); every stored E1 column must match. The trellis decodes the F-ext arm and the shots-only path
at the upper match (D = 8, 12, 16) and is compared with the stored D1-R midpoint R10 winners (F_win_R10_mid, S_win_R10_mid;
shots path only where match_valid_F, as in D1-R).
GO (D-056 / NEXT_RESEARCH_PLAN): at D = 16, for each register and path, |success difference| <= 0.3 pp and selected-cell
agreement >= 99%.

    python -m research.analysis.prototypes.trellis_e1_validate --max-workers 10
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
from research.analysis.scripts import d1_replay as R1
from research.analysis.scripts import d1r_refine as RR
from research.awqpe.evaluation.metrics import best_nbit_integer
from research.awqpe.runner.core import REPO_ROOT

D1R_RUN = REPO_ROOT / "research" / "results" / "d1r_refine_e1" / "20261011T131217Z"
OUT_ROOT = REPO_ROOT / "research" / "results" / "trellis_e1_validation"
OUT_JSON = REPO_ROOT / "research" / "analysis" / "tables" / "trellis_e1_validation_EXPLORATORY.json"
DS, PER_REGISTER, GO_D, TOL_PP, AGREE = (8, 12, 16), 20, 16, 0.3, 0.99


def sample(specs):
    chosen = []
    for w in sorted({s["shard_id"].split("_c")[0] for s in specs}):
        group = sorted((s for s in specs if s["shard_id"].startswith(w + "_c")), key=lambda s: s["shard_id"])
        chosen += [group[i] for i in np.linspace(0, len(group) - 1, PER_REGISTER).round().astype(int)]
    return chosen


def validate_shard(cfg, spec):
    t0 = time.time()
    rows, cap = RR._hooked_replay(cfg, spec)
    chk = R1.check_against_frozen(rows, spec["shard_id"])
    if chk["status"] != "PASS":
        return None, chk
    ctx, F, snaps = cap["ctx"], cap["F"], cap["snaps"]
    n, T, Btot = int(sum(spec["widths"])), ctx.T, ctx.Btot
    e = rows[rows.eps == "0.9"].sort_values("trial")
    kF = np.maximum(e.k_F.to_numpy(), 0)
    best = best_nbit_integer(e.phi.to_numpy(), n)
    ref = pd.read_parquet(D1R_RUN / "shards" / f"{spec['shard_id']}.parquet").sort_values("trial")
    blocksF = [(ctx.specs[b], F.counts[b]) for b in range(Btot)]
    blocksS = [(ctx.specs[b], np.stack([snaps[kF[t]][b][t] for t in range(T)])) for b in range(Btot)]
    out = pd.DataFrame({"shard_id": spec["shard_id"], "n": n, "trial": np.arange(T), "stratum": e.stratum.to_numpy(),
                        "best": best, "match_valid_F": e.match_valid_F.to_numpy(),
                        "ref_F": ref.F_win_R10_mid.to_numpy(), "ref_S": ref.S_win_R10_mid.to_numpy()})
    timing = {}
    for D in DS:
        dec = ChainDecoder(n, D)
        t1 = time.perf_counter()
        out[f"tr_F_D{D}"] = dec.cell_map(dec.emissions(blocksF))[0]
        out[f"tr_S_D{D}"] = dec.cell_map(dec.emissions(blocksS))[0]
        timing[f"D{D}_ms_per_trial_path"] = 1e3 * (time.perf_counter() - t1) / (2 * T)
        if D == GO_D:
            out[f"vit_F_D{D}"] = dec.joint_map(dec.emissions(blocksF))[0]
    return out, chk | timing | {"seconds": round(time.time() - t0, 1)}


def _work(cfg, spec, out_dir):
    df, chk = validate_shard(cfg, spec)
    if df is not None:
        df.to_parquet(Path(out_dir) / "shards" / f"{spec['shard_id']}.parquet", index=False)
    return chk


def summarize(d: pd.DataFrame) -> dict:
    res = {}
    for n, g in d.groupby("n"):
        r = {}
        for path in ("F", "S"):
            v = g if path == "F" else g[g.match_valid_F]
            ref_ok = (v[f"ref_{path}"] == v.best).mean()
            r[path] = {"trials": int(len(v)), "ref_success": float(ref_ok)}
            for D in DS:
                tr = v[f"tr_{path}_D{D}"]
                r[path][f"D{D}"] = {"success": float((tr == v.best).mean()),
                                    "success_minus_ref_pp": 100 * float((tr == v.best).mean() - ref_ok),
                                    "agreement": float((tr == v[f"ref_{path}"]).mean())}
            if path == "F":
                r[path]["viterbi_D16_success"] = float((v[f"vit_F_D{GO_D}"] == v.best).mean())
        go = all(abs(r[p][f"D{GO_D}"]["success_minus_ref_pp"]) <= TOL_PP and r[p][f"D{GO_D}"]["agreement"] >= AGREE for p in ("F", "S"))
        r["go"] = bool(go)
        res[f"n{n}"] = r
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-workers", type=int, default=10)
    args = ap.parse_args()
    cfg, man = R1.frozen_config()
    chosen = sample(R1.D.shards(cfg))
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_dir = OUT_ROOT / run_id
    (out_dir / "shards").mkdir(parents=True)
    t0, checks = time.time(), []
    with ProcessPoolExecutor(max_workers=args.max_workers) as ex:
        futs = [ex.submit(_work, cfg, s, str(out_dir)) for s in chosen]
        for f in as_completed(futs):
            checks.append(f.result())
    passed = sum(c["status"] == "PASS" for c in checks)
    manifest = {"design": "docs/DECISIONS.md D-056 (Gate 2)", "label": "EXPLORATORY prototype validation on frozen E1",
                "frozen_run": R1.FROZEN_RUN.relative_to(REPO_ROOT).as_posix(), "reference_run": D1R_RUN.relative_to(REPO_ROOT).as_posix(),
                "sample": [s["shard_id"] for s in chosen], "D": list(DS), "go_rule": {"D": GO_D, "tol_pp": TOL_PP, "agreement": AGREE},
                "code_sha256_16": {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in
                                   ("research/analysis/prototypes/trellis_decoder.py", "research/analysis/prototypes/trellis_e1_validate.py",
                                    "research/analysis/scripts/d1r_refine.py", "research/analysis/scripts/d1_replay.py")},
                "workers": args.max_workers, "wall_seconds": round(time.time() - t0, 1),
                "shards_requested": len(chosen), "shards_passed": passed, "checks": sorted(checks, key=lambda c: c["shard_id"])}
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    if passed != len(chosen):
        raise SystemExit(f"replay check failed on {len(chosen) - passed} shards; see manifest")
    d = pd.concat([pd.read_parquet(f) for f in sorted((out_dir / "shards").glob("*.parquet"))], ignore_index=True)
    summ = {"design": "docs/DECISIONS.md D-056 (Gate 2)", "run": out_dir.relative_to(REPO_ROOT).as_posix(),
            "label": "EXPLORATORY", "reference": "D1-R midpoint R10 cell-MAP (accurate approximation; D-054 criterion not met)",
            "by_n": summarize(d)}
    summ["GO"] = all(r["go"] for r in summ["by_n"].values())
    OUT_JSON.write_text(json.dumps(summ, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
