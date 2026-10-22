"""Stage 3 analysis (DECISIONS D-061). Written and committed before any Stage 3 data.

Primary family (9 one-sided tests, H1: Delta > 0, Holm over 9), cells with role "primary" ([4]^B, n = 12, 24, 40):
  G_bl(n)      = P(trellis exact | EXT) - P(awqpe_bl eps 0.9 exact | EXT)                        (identical data)
  G_f(n, eps)  = P(trellis exact | SHOTS-RR at the upper match) - P(faithful AWQPE eps | same counts),
                 eps in {0.9, eps_safe}                                                          (identical data)
Statistic: equal-weight-strata mean of paired per-cluster differences (one trial per phase cluster).
p-value: sign-flip randomisation within strata, 20,000 flips, seed 0, p = (b+1)/(N+1), b = #{T* >= T}.
CI: equal-weight phase-cluster bootstrap within strata (5,000, seed 0). Holm step-down adjusted p-values.
Decision per test: PASS iff Holm-adjusted p < 0.05 and estimate >= 1 pp.
Secondary (descriptive): every Stage 2 estimand per cell (summarize_stage2.per_cell), D = 16 vs D = 20 agreement.

Refuses a run whose config hash or code hashes differ from the frozen values. --pipeline accepts only the
development pipeline-check run (written to *_PIPELINE.json, labelled as such).

    python -m research.analysis.scripts.summarize_stage3 --run research/results/overlap_stage3/<run_id> [--pipeline]
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_stage2 import boot, per_cell

REPO = Path(__file__).resolve().parents[3]
FROZEN_CONFIG_HASH = "6114e1b863a61687"
FROZEN_CODE = REPO / "research" / "overlap" / "configs" / "stage3_frozen_hashes.json"
TABLES = REPO / "research" / "analysis" / "tables"
FLIPS, ALPHA, MARGIN = 20000, 0.05, 0.01


def sign_flip_p(d: np.ndarray, stratum: np.ndarray, flips: int = FLIPS, seed: int = 0) -> tuple[float, float]:
    """One-sided sign-flip test of the equal-weight-strata mean of d. Returns (T, p = (b+1)/(N+1))."""
    d = np.asarray(d, dtype=float)
    groups = [d[stratum == s] for s in np.unique(stratum)]
    T = float(np.mean([g.mean() for g in groups]))
    rng = np.random.default_rng(seed)
    b, done = 0, 0
    while done < flips:
        k = min(2000, flips - done)
        Ts = np.mean([(np.where(rng.random((k, len(g))) < 0.5, -1.0, 1.0) * g).mean(axis=1) for g in groups], axis=0)
        b += int((Ts >= T - 1e-15).sum())
        done += k
    return T, (b + 1) / (flips + 1)


def holm(p) -> np.ndarray:
    """Holm step-down adjusted p-values."""
    p = np.asarray(p, dtype=float)
    m, order = len(p), np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * p[i]))
        adj[i] = run
    return adj


def decide(est_pts: float, p_holm: float, alpha: float = ALPHA, margin_pp: float = 100 * MARGIN) -> str:
    return "PASS" if (p_holm < alpha and est_pts >= margin_pp) else "FAIL"


def primary(df: pd.DataFrame) -> list[dict]:
    rows = []
    for n, d in df[df.role == "primary"].groupby("n"):
        s = d.stratum.to_numpy()
        tests = [("G_bl", None, d.ok_EXT_trellis.astype(float) - d["ok_EXT_bl_0.9"].astype(float), np.ones(len(d), bool))]
        v = d.valid_RR_EXT.to_numpy(bool)
        for e in ("0.9", "eps_safe"):
            tests.append(("G_f", e, d.ok_RR_EXT_trellis.astype(float) - d[f"ok_RR_EXT_faith_{e}"].astype(float), v))
        for name, eps, diff, mask in tests:
            x = diff.to_numpy()[mask]
            T, p = sign_flip_p(x, s[mask])
            ci = boot(x, s[mask])
            rows.append({"test": name, "n": int(n), "eps": eps, "clusters": int(mask.sum()), "excluded_unreachable": int((~mask).sum()),
                         "est_pts": 100 * T, "ci95_pts": ci["ci95_pts"], "p_one_sided": p})
    adj = holm([r["p_one_sided"] for r in rows])
    for r, a in zip(rows, adj):
        r["p_holm"] = float(a)
        r["decision"] = decide(r["est_pts"], r["p_holm"])
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--pipeline", action="store_true")
    args = ap.parse_args(argv)
    run = Path(args.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if man["config_hash"] != FROZEN_CONFIG_HASH:
        raise SystemExit(f"REFUSED: config hash {man['config_hash']} != frozen {FROZEN_CONFIG_HASH}")
    frozen = json.loads(FROZEN_CODE.read_text(encoding="utf-8"))
    bad = {f: (man["code_sha256_16"].get(f), h) for f, h in frozen.items() if man["code_sha256_16"].get(f) != h}
    if bad:
        raise SystemExit(f"REFUSED: code differs from the frozen hashes: {bad}")
    if man.get("code_tree_dirty"):
        raise SystemExit("REFUSED: the run was launched from a dirty code tree")
    if (man["mode"] == "test") == args.pipeline:
        raise SystemExit("REFUSED: --pipeline must match the run's mode")
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    out = {"label": "PIPELINE CHECK (dev seed; not a result)" if args.pipeline else "CONFIRMATORY (D-061)",
           "design": "docs/DECISIONS.md D-061", "date": date.today().isoformat(), "run_id": man["run_id"], "split": man["split"],
           "config_hash": man["config_hash"], "trials": int(len(df)), "primary": primary(df),
           "secondary": {f"m{m}_n{n}": per_cell(d) for (m, n), d in df.groupby(["m", "n"])}, "d20": {}}
    files = sorted((run / "d20").glob("*.parquet"))
    if files:
        z = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
        for (m, n, s), d in z.groupby(["m", "n", "stratum"]):
            out["d20"][f"m{m}_n{n}_{s}"] = {"trials": int(len(d)), "EXT_agree": float((d.EXT_D16 == d.EXT_D20).mean()),
                                            "SI_EXT_agree": float((d.SI_EXT_D16 == d.SI_EXT_D20).mean())}
    name = "overlap_stage3_PIPELINE.json" if args.pipeline else "overlap_stage3_CONFIRMATORY.json"
    (TABLES / name).write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    for r in out["primary"]:
        print(f"{r['test']:5s} n={r['n']:2d} eps={r['eps']}: {r['est_pts']:+.2f} pts {r['ci95_pts']}, p={r['p_one_sided']:.5f}, "
              f"Holm {r['p_holm']:.5f} -> {r['decision']}")


if __name__ == "__main__":
    main()
