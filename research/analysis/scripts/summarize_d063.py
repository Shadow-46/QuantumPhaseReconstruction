"""D-063 analysis (DECISIONS D-063 and amendment 1). Written and committed before any D-063 data.

Families (one-sided sign-flip tests, H1: Delta > 0, Holm within each family; PASS iff Holm p < 0.05 and est >= 1 pt):
  N (18): per (noise, n): G_bl = trellis(EXT) - awqpe_bl(EXT, 0.9); G_f(eps) = trellis(RR) - faithful(RR, eps)
  W (6):  per (m, n): F(eps) = trellis(RR) - faithful(RR, eps); S = trellis(EXT) - stitch_top2(EXT)
  H (8):  per n: a = trellis(SV) - sv(SV); b = trellis(EXT) - sv(SV); c(eps) = sv(SV) - faithful(RRsv, eps)
  H equivalence (per n, outside Holm): trellis(EXTx) - trellis(SV); EQUIVALENT iff the 90% equal-weight cluster
     bootstrap interval lies within [-1, +1] pt.
Statistic: equal-weight-strata mean of per-cluster differences; masks drop only unreachable matches.
p-value: sign-flip within strata, 20,000 flips, seed 0, p = (b+1)/(N+1). CI: 5,000-resample cluster bootstrap.
Secondary (descriptive): success rates of every decoder column per cell, noise-aware minus ideal-model trellis,
EXT minus RR at the lower bracket, list success, the literal variant, failure rates, mean candidate-list length.

    python -m research.analysis.scripts.summarize_d063 --run research/results/d063/<run_id> [--pilot]
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_stage2 import boot
from research.analysis.scripts.summarize_stage3 import decide, holm, sign_flip_p

REPO = Path(__file__).resolve().parents[3]
FROZEN_CONFIG_HASH = "e1cefdae025b7acf"
FROZEN_CODE = REPO / "research" / "overlap" / "configs" / "d063_frozen_hashes.json"
TABLES = REPO / "research" / "analysis" / "tables"
EQ_MARGIN_PTS, B_EQ = 1.0, 5000
EPS = ("0.9", "eps_safe")


def _f(d, col):
    return d[col].astype(float).to_numpy()


def _test(rows, family, cell, name, eps, diff, mask, stratum):
    x = diff[mask]
    T, p = sign_flip_p(x, stratum[mask])
    ci = boot(x, stratum[mask])
    rows.append({"family": family, "cell": cell, "test": name, "eps": eps, "clusters": int(mask.sum()),
                 "excluded_unreachable": int((~mask).sum()), "est_pts": 100 * T, "ci95_pts": ci["ci95_pts"],
                 "stratum_sd": ci["stratum_sd"], "p_one_sided": p})


def family_N(df) -> list[dict]:
    rows = []
    for (noise, n), d in df[df.family == "N"].groupby(["noise", "n"]):
        s, cell, allm = d.stratum.to_numpy(), f"{noise}_n{n}", np.ones(len(d), bool)
        v = d.valid_RR.to_numpy(bool)
        _test(rows, "N", cell, "G_bl", "0.9", _f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_bl_0.9"), allm, s)
        for e in EPS:
            _test(rows, "N", cell, "G_f", e, _f(d, "ok_RR_trellis") - _f(d, f"ok_RR_faith_{e}"), v, s)
    return rows


def family_W(df) -> list[dict]:
    rows = []
    for (m, n), d in df[df.family == "W"].groupby(["m", "n"]):
        s, cell, v = d.stratum.to_numpy(), f"m{m}_n{n}", d.valid_RR.to_numpy(bool)
        for e in EPS:
            _test(rows, "W", cell, "F", e, _f(d, "ok_RR_trellis") - _f(d, f"ok_RR_faith_{e}"), v, s)
        _test(rows, "W", cell, "S", None, _f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_stitch"), np.ones(len(d), bool), s)
    return rows


def family_H(df) -> list[dict]:
    rows = []
    for n, d in df[df.family == "H"].groupby("n"):
        s, cell, allm, v = d.stratum.to_numpy(), f"n{n}", np.ones(len(d), bool), d.valid_RRsv.to_numpy(bool)
        _test(rows, "H", cell, "a", None, _f(d, "ok_SV_trellis") - _f(d, "ok_SV_sv"), allm, s)
        _test(rows, "H", cell, "b", None, _f(d, "ok_EXT_trellis") - _f(d, "ok_SV_sv"), allm, s)
        for e in EPS:
            _test(rows, "H", cell, "c", e, _f(d, "ok_SV_sv") - _f(d, f"ok_RRsv_faith_{e}"), v, s)
    return rows


def boot90(x, stratum, seed: int = 0) -> list[float]:
    groups = [x[stratum == s] for s in np.unique(stratum)]
    groups = [g for g in groups if len(g)]
    rng = np.random.default_rng(seed)
    bs = np.mean([g[rng.integers(0, len(g), (B_EQ, len(g)))].mean(axis=1) for g in groups], axis=0)
    lo, hi = np.quantile(bs, [0.05, 0.95])
    return [100 * float(lo), 100 * float(hi)]


def equivalence_H(df) -> list[dict]:
    out = []
    for n, d in df[df.family == "H"].groupby("n"):
        mask = d.valid_lo_EXTx.to_numpy(bool)
        x = (_f(d, "ok_EXTx_trellis") - _f(d, "ok_SV_trellis"))[mask]
        s = d.stratum.to_numpy()[mask]
        est = 100 * float(np.mean([x[s == k].mean() for k in np.unique(s)]))
        ci = boot90(x, s)
        out.append({"cell": f"n{n}", "test": "d", "clusters": int(mask.sum()), "excluded": int((~mask).sum()),
                    "est_pts": est, "ci90_pts": ci, "margin_pts": EQ_MARGIN_PTS,
                    "decision": "EQUIVALENT" if (ci[0] > -EQ_MARGIN_PTS and ci[1] < EQ_MARGIN_PTS) else "NOT EQUIVALENT"})
    return out


def finalise(rows):
    adj = holm([r["p_one_sided"] for r in rows])
    for r, a in zip(rows, adj):
        r["p_holm"] = float(a)
        r["decision"] = decide(r["est_pts"], r["p_holm"])
    return rows


def descriptive(df) -> dict:
    out = {}
    for key, d in df.groupby(["family", "m", "n", "noise"]):
        cell = "_".join(str(k) for k in key)
        s = d.stratum.to_numpy()
        rates = {c: float(d[c].astype(float).mean()) for c in d.columns if c.startswith(("ok_", "fail_"))}
        diffs = {}
        if "ok_EXT_trellis_ideal" in d and d["ok_EXT_trellis_ideal"].notna().all():
            diffs["EXT_aware_minus_ideal"] = boot(_f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_trellis_ideal"), s)
            v = d.valid_RR.to_numpy(bool)
            diffs["RR_aware_minus_ideal"] = boot((_f(d, "ok_RR_trellis") - _f(d, "ok_RR_trellis_ideal"))[v], s[v])
        if "ok_lo_RR_trellis" in d and d["ok_lo_RR_trellis"].notna().all():
            v = d.valid_lo_RR.to_numpy(bool)
            diffs["EXT_minus_RR_lower"] = boot((_f(d, "ok_EXT_trellis") - _f(d, "ok_lo_RR_trellis"))[v], s[v])
            v = d.valid_RR.to_numpy(bool)
            diffs["EXT_minus_RR_upper"] = boot((_f(d, "ok_EXT_trellis") - _f(d, "ok_RR_trellis"))[v], s[v])
            diffs["trellis_minus_bl_eps_safe"] = boot(_f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_bl_eps_safe"), s)
        if "ok_SV_sv" in d and d["ok_SV_sv"].notna().all():
            diffs["sv_list_minus_first"] = boot(_f(d, "ok_SV_svlist") - _f(d, "ok_SV_sv"), s)
            diffs["sv_carry_minus_literal"] = boot(_f(d, "ok_SV_sv") - _f(d, "ok_SV_svlit"), s)
            diffs["trellis_EXT_minus_SV_upper_cost"] = boot(_f(d, "ok_EXT_trellis") - _f(d, "ok_SV_trellis"), s)
        costs = {c: float(d[c].mean()) for c in d.columns if c.startswith(("U_", "len_")) and d[c].notna().all()}
        out[cell] = {"trials": int(len(d)), "rates": rates, "differences": diffs, "means": costs,
                     "seconds_per_shard": float(d.groupby("shard_id").sec_total.first().mean())}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args(argv)
    run = Path(args.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if man["config_hash"] != FROZEN_CONFIG_HASH:
        raise SystemExit(f"REFUSED: config hash {man['config_hash']} != frozen {FROZEN_CONFIG_HASH}")
    if not args.pilot:
        frozen = json.loads(FROZEN_CODE.read_text(encoding="utf-8"))
        bad = {f: (man["code_sha256_16"].get(f), h) for f, h in frozen.items() if man["code_sha256_16"].get(f) != h}
        if bad:
            raise SystemExit(f"REFUSED: code differs from the frozen hashes: {bad}")
        if man.get("code_tree_dirty"):
            raise SystemExit("REFUSED: the run was launched from a dirty code tree")
    if (man["mode"] == "test") == args.pilot:
        raise SystemExit("REFUSED: --pilot must match the run's mode")
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    fams = {"N": finalise(family_N(df)), "W": finalise(family_W(df)), "H": finalise(family_H(df))}
    eq = equivalence_H(df)
    desc = descriptive(df)
    common = {"design": "docs/DECISIONS.md D-063 (and amendment 1)", "date": date.today().isoformat(), "run_id": man["run_id"],
              "split": man["split"], "config_hash": man["config_hash"], "cpu_seconds": man["cpu_seconds_sum_of_shards"]}
    if args.pilot:
        out = dict(common, label="DEV PILOT (D-063; timing, pipeline and variance only; not a result)", trials=int(len(df)),
                   families=fams, equivalence=eq, descriptive=desc)
        (TABLES / "d063_PILOT.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    else:
        for fam, rows in fams.items():
            sub = df[df.family == fam]
            out = dict(common, label=f"CONFIRMATORY (D-063, family {fam})", trials=int(len(sub)), primary=rows,
                       descriptive={k: v for k, v in desc.items() if k.startswith(fam + "_")})
            if fam == "H":
                out["equivalence"] = eq
            (TABLES / f"d063_{fam}_CONFIRMATORY.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    for fam, rows in fams.items():
        for r in rows:
            print(f"{fam} {r['cell']:16s} {r['test']:4s} eps={r['eps']}: {r['est_pts']:+.2f} pts {np.round(r['ci95_pts'], 2)}, "
                  f"p={r['p_one_sided']:.5f}, Holm {r['p_holm']:.5f} -> {r['decision']}")
    for r in eq:
        print(f"H {r['cell']} d: {r['est_pts']:+.2f} pts, 90% {np.round(r['ci90_pts'], 2)} -> {r['decision']}")


if __name__ == "__main__":
    main()
