"""ES1 independent audit (DECISIONS D-053). Analysis-only; reads the frozen ES1 run, never writes to it.

  A  code identity: current sha256 prefixes of the frozen files equal D-049's, and git shows no change since 87d9128;
  B  deterministic replay of a pre-chosen shard sample (first, last and evenly spaced, per register) with the committed
     code; every stored column except wall-clock timings must be identical;
  C  resource ledger from first principles: U-queries per shot of every block from its geometry, the arm cost, and the
     round-robin comparator cost at the matched points (upper >= arm >= lower), plus control qubits and maximum power;
  D  primary estimates recomputed independently (cluster means, and stratum-weighted means), with phase-id checks.

    python -m research.analysis.scripts.es1_audit --run research/results/es_confirm/20261009T194024Z --replay-per-n 6
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

from research.awqpe import run_es_pilot as ES
from research.awqpe.blocks.geometry import partition_blocks
from research.awqpe.overlap.candidates import overlap_candidates
from research.awqpe.runner.core import REPO_ROOT

OUT = REPO_ROOT / "research" / "analysis" / "tables" / "es1_audit_D053.json"
FROZEN_FILES = {"research/awqpe/run_es_pilot.py": "179b8fe7e10b284d", "research/configs/es_confirm.yaml": "16cc063e6d174339",
                "research/analysis/scripts/summarize_es_confirm.py": "74d1ea406e07579e",
                "research/awqpe/decode/awqpe_bl.py": "82fdbdcec7e5a16f"}
FREEZE_COMMIT = "87d91280c565ae04fe65bdfa464c47533c552416"
TIMING = {"sec_bl_decode_per_trial", "sec_shots_path_per_trial"}


def u_from_geometry(offset: int, width: int) -> int:
    """Controlled-U applications per shot of a block measuring powers 2^offset .. 2^(offset+width-1)."""
    return sum(1 << (offset + p) for p in range(width))


def part_a() -> dict:
    hashes = {f: hashlib.sha256((REPO_ROOT / f).read_bytes()).hexdigest()[:16] for f in FROZEN_FILES}
    diff = subprocess.run(["git", "diff", "--name-only", FREEZE_COMMIT, "HEAD", "--", *FROZEN_FILES], cwd=REPO_ROOT,
                          capture_output=True, text=True, check=True).stdout.split()
    return {"sha256_16": hashes, "match_D049": all(hashes[f] == h for f, h in FROZEN_FILES.items()),
            "git_changed_since_freeze": diff}


def part_b(cfg: dict, run: Path, per_n: int) -> dict:
    specs = ES.shard_specs(cfg)
    chosen = []
    for w in sorted({s["shard_id"].split("_c")[0] for s in specs}):
        group = [s for s in specs if s["shard_id"].startswith(w + "_c")]
        idx = sorted(set(np.linspace(0, len(group) - 1, per_n).round().astype(int)))
        chosen += [group[i] for i in idx]
    out = []
    for spec in chosen:
        t0 = time.time()
        rep = ES.es_shard(cfg, spec)
        fro = pd.read_parquet(run / "shards" / f"{spec['shard_id']}.parquet")
        cols = [c for c in fro.columns if c not in TIMING]
        bad = [c for c in cols if not np.array_equal(rep[c].astype(str).to_numpy(), fro[c].astype(str).to_numpy())]
        out.append({"shard_id": spec["shard_id"], "rows": len(fro), "columns_checked": len(cols), "mismatched": bad,
                    "seconds": round(time.time() - t0, 1)})
    return {"shards": out, "all_identical": all(not r["mismatched"] for r in out)}


def part_c(cfg: dict, d: pd.DataFrame) -> dict:
    res = {}
    Sc, dS = int(cfg["chunk_shots"]), int(cfg["batch"])
    for widths in cfg["partitions"]:
        n, B = sum(widths), len(widths)
        chunks = partition_blocks(widths)
        exts = [c[1] for c in overlap_candidates(widths, "ext", v=1)]
        u_c = [u_from_geometry(s.offset, s.width) for s in chunks]
        u_e = [u_from_geometry(s.offset, s.width) for s in exts]
        code_u_ok = all(u == s.u_queries_per_shot for u, s in zip(u_c + u_e, chunks + exts))
        U_chunk, U_static = Sc * sum(u_c), Sc * sum(u_c) + dS * sum(u_e)
        g = d[(d.n == n) & (d.arm == "STATIC")]

        def path_u(k):  # cost after k round-robin batches over chunks 0..B-1
            return U_chunk + dS * sum(u_c[i % B] for i in range(int(k)))

        ku = g.k_up.to_numpy()
        res[f"n{n}"] = {
            "u_per_shot_chunks": u_c, "u_per_shot_oext": u_e, "u_from_geometry_matches_code": bool(code_u_ok),
            "U_chunk_state": U_chunk, "U_static_arm": U_static,
            "stored_u_arm_equals_ledger": bool((g.u_arm == U_static).all()),
            "upper_ge_arm": bool((g.u_shots_up >= g.u_arm).all()), "lower_le_arm": bool((g.u_shots_lo <= g.u_arm).all()),
            "upper_path_cost_reproduced": bool(all(path_u(k) == u for k, u in zip(ku, g.u_shots_up))),
            "k_up_values": {str(int(k)): int(c) for k, c in zip(*np.unique(ku, return_counts=True))},
            "u_ratio_upper": float((g.u_shots_up / g.u_arm).mean()), "u_ratio_lower": float((g.u_shots_lo / g.u_arm).mean()),
            "control_qubits": {"chunks": sorted({s.width for s in chunks}), "oext": sorted({s.width for s in exts})},
            "max_power_exponent": {"chunks": max(s.offset + s.width - 1 for s in chunks),
                                   "oext": max(s.offset + s.width - 1 for s in exts)},
            "oext_geometry": [(s.offset, s.width) for s in exts]}
    return res


def part_d(d: pd.DataFrame, primary: dict) -> dict:
    out = {}
    st = d[(d.arm == "STATIC") & d.valid_up]
    for (n, eps), g in st.groupby(["n", "eps"]):
        key = f"n{n}|{eps}"
        diff = g.bl_exact.astype(float) - g.shots_exact_up.astype(float)
        by_phase = diff.groupby([g.stratum, g.phase_id]).mean()
        strata_sizes = by_phase.groupby(level=0).size().to_dict()
        stratum_weighted = float(by_phase.groupby(level=0).mean().mean())
        out[key] = {"delta_pts_cluster_mean": 100 * float(by_phase.mean()), "delta_pts_stratum_weighted": 100 * stratum_weighted,
                    "delta_pts_frozen": primary[key]["delta_pts"], "clusters_per_stratum": strata_sizes,
                    "phase_id_unique_across_strata": bool(g.groupby("phase_id").stratum.nunique().max() == 1),
                    "replicates_per_phase": sorted(g.groupby("phase_id").size().unique().tolist())}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--replay-per-n", type=int, default=6)
    args = ap.parse_args()
    run = Path(args.run).resolve()
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    cfg = man["config"]
    d = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    primary = json.loads((REPO_ROOT / "research/analysis/tables/es1_confirmatory_D049.json").read_text(encoding="utf-8"))["primary"]
    out = {"label": "ES1 audit (D-053), analysis-only", "run": run.relative_to(REPO_ROOT).as_posix(), "config_hash": man["config_hash"],
           "A_code_identity": part_a(), "C_ledger": part_c(cfg, d), "D_estimates": part_d(d, primary),
           "B_replay": part_b(cfg, run, args.replay_per_n)}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "B_replay"}, indent=1)[:6000])
    print("replay all identical:", out["B_replay"]["all_identical"], [(r["shard_id"], r["mismatched"], r["seconds"]) for r in out["B_replay"]["shards"]])


if __name__ == "__main__":
    main()
