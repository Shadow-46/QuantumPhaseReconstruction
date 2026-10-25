"""D-064 analysis (DECISIONS D-064). Written and committed before any D-064 data.

Families (sign-flip one-sided tests, Holm within each, PASS iff Holm p < 0.05 and est >= 1 pt; E is an equivalence):
  E (3 decisions): per n, trellis(EXT) - trellis(SI at the last U <= U(EXT)); EQUIVALENT iff the 90% equal-weight
     cluster bootstrap interval lies within [-1, +1] pt.
  S (10): per S0, G_bl = trellis(EXT) - awqpe_bl(EXT, 0.9); G_f = trellis(RR) - faithful(RR, eps_safe).
  B (3):  per n, trellis(EXT) - SMC(EXT) at the particle count fixed by the pilot rule.
  P (4):  per n, noise-aware trellis(EXT) - awqpe_bl(EXT, 0.9); noise-aware trellis(RR) - faithful(RR, eps_safe).
Pilot rule for the SMC particle count: the largest success pooled over the three registers among counts whose median
decode time per trial is at most 50 x the trellis's (tables cached); ties to the smaller count.

    python -m research.analysis.scripts.summarize_d064 --run research/results/d064/<run_id> [--pilot]
"""

from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from research.analysis.scripts.summarize_d063 import _f, _test, boot90, finalise
from research.analysis.scripts.summarize_stage2 import boot

REPO = Path(__file__).resolve().parents[3]
FROZEN_CONFIG_HASH = "b59a7a635c12958f"
FROZEN_CODE = REPO / "research" / "overlap" / "configs" / "d064_frozen_hashes.json"
TABLES = REPO / "research" / "analysis" / "tables"
EQ_MARGIN_PTS, TIME_FACTOR = 1.0, 50.0


def family_E(df) -> list[dict]:
    out = []
    for n, d in df[df.family == "E"].groupby("n"):
        mask = d.valid_SIlo.to_numpy(bool)
        x = (_f(d, "ok_EXT_trellis") - _f(d, "ok_SIlo_trellis"))[mask]
        s = d.stratum.to_numpy()[mask]
        est = 100 * float(np.mean([x[s == k].mean() for k in np.unique(s)]))
        ci = boot90(x, s)
        vu, vr = d.valid_SIup.to_numpy(bool), d.valid_RRlo.to_numpy(bool)
        st = d.stratum.to_numpy()
        desc = {"upper_SI": boot((_f(d, "ok_EXT_trellis") - _f(d, "ok_SIup_trellis"))[vu], st[vu]),
                "lower_RR": boot((_f(d, "ok_EXT_trellis") - _f(d, "ok_RRlo_trellis"))[vr], st[vr]),
                "U_ratio_SIlo": float((d.U_SIlo / d.U_EXT)[mask].mean()), "U_ratio_SIup": float((d.U_SIup / d.U_EXT).mean()),
                "si_fallback_rate": float((d.si_fallback > 0).mean())}
        out.append({"family": "E", "cell": f"n{n}", "test": "equivalence", "clusters": int(mask.sum()),
                    "excluded": int((~mask).sum()), "est_pts": est, "ci90_pts": ci, "margin_pts": EQ_MARGIN_PTS,
                    "decision": "EQUIVALENT" if (ci[0] > -EQ_MARGIN_PTS and ci[1] < EQ_MARGIN_PTS) else "NOT EQUIVALENT",
                    "descriptive": desc})
    return out


def family_S(df) -> list[dict]:
    rows = []
    for S0, d in df[df.family == "S"].groupby("S0"):
        s, cell, v = d.stratum.to_numpy(), f"S0_{S0}", d.valid_RR.to_numpy(bool)
        _test(rows, "S", cell, "G_bl", "0.9", _f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_bl_0.9"), np.ones(len(d), bool), s)
        _test(rows, "S", cell, "G_f", "eps_safe", _f(d, "ok_RR_trellis") - _f(d, "ok_RR_faith_eps_safe"), v, s)
    return rows


def family_B(df, N: int) -> list[dict]:
    rows = []
    for n, d in df[df.family == "B"].groupby("n"):
        _test(rows, "B", f"n{n}", "trellis_minus_smc", None, _f(d, "ok_EXT_trellis") - _f(d, f"ok_EXT_smc_{N}"),
              np.ones(len(d), bool), d.stratum.to_numpy())
    return rows


def family_P(df) -> list[dict]:
    rows = []
    for n, d in df[df.family == "P"].groupby("n"):
        s, cell, v = d.stratum.to_numpy(), f"n{n}", d.valid_RR.to_numpy(bool)
        _test(rows, "P", cell, "G_bl", "0.9", _f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_bl_0.9"), np.ones(len(d), bool), s)
        _test(rows, "P", cell, "G_f", "eps_safe", _f(d, "ok_RR_trellis") - _f(d, "ok_RR_faith_eps_safe"), v, s)
    return rows


def smc_choice(df, counts) -> dict:
    """The pre-declared particle-count rule, and the timing and success behind it."""
    d = df[df.family == "B"]
    agg = {"trials": ("trial", "size"), "tr": ("sec_trellis_warm", "first")}
    agg.update({f"s{N}": (f"sec_smc_{N}", "first") for N in counts})
    per = d.groupby("shard_id").agg(**agg)
    t_tr = float(np.median(per.tr / per.trials))
    info = {"trellis_sec_per_trial_median": t_tr, "counts": {}}
    ok = []
    for N in counts:
        t = float(np.median(per[f"s{N}"] / per.trials))
        succ = float(d[f"ok_EXT_smc_{N}"].mean())
        eligible = t <= TIME_FACTOR * t_tr
        info["counts"][str(N)] = {"sec_per_trial_median": t, "ratio_to_trellis": t / t_tr, "success_pooled": succ,
                                  "eligible": eligible}
        if eligible:
            ok.append((succ, -N, N))
    info["chosen"] = int(max(ok)[2]) if ok else int(min(counts))
    info["trellis_success_pooled"] = float(d.ok_EXT_trellis.mean())
    return info


def descriptive(df) -> dict:
    out = {}
    for key, d in df.groupby(["family", "n", "S0", "noise"]):
        cell = "_".join(str(k) for k in key)
        rates = {c: float(d[c].astype(float).mean()) for c in d.columns if c.startswith(("ok_", "alias_")) and d[c].notna().all()}
        extra = {}
        if "ok_EXT_trellis_ideal" in d and d["ok_EXT_trellis_ideal"].notna().all():
            extra["aware_minus_ideal"] = boot(_f(d, "ok_EXT_trellis") - _f(d, "ok_EXT_trellis_ideal"), d.stratum.to_numpy())
        out[cell] = {"trials": int(len(d)), "rates": rates, "differences": extra,
                     "seconds_per_shard": float(d.groupby("shard_id").sec_total.first().mean())}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args(argv)
    run = Path(args.run)
    man = json.loads((run / "manifest.json").read_text(encoding="utf-8"))
    if (man["mode"] == "test") == args.pilot:
        raise SystemExit("REFUSED: --pilot must match the run's mode")
    if not args.pilot:
        if man["config_hash"] != FROZEN_CONFIG_HASH:
            raise SystemExit(f"REFUSED: config hash {man['config_hash']} != frozen {FROZEN_CONFIG_HASH}")
        frozen = json.loads(FROZEN_CODE.read_text(encoding="utf-8"))
        bad = {f: (man["code_sha256_16"].get(f), h) for f, h in frozen.items() if man["code_sha256_16"].get(f) != h}
        if bad:
            raise SystemExit(f"REFUSED: code differs from the frozen hashes: {bad}")
        if man.get("code_tree_dirty"):
            raise SystemExit("REFUSED: the run was launched from a dirty code tree")
    df = pd.concat([pd.read_parquet(f) for f in sorted((run / "shards").glob("*.parquet"))], ignore_index=True)
    counts = [int(c) for c in man["config"]["smc_particles"]]
    common = {"design": "docs/DECISIONS.md D-064", "date": date.today().isoformat(), "run_id": man["run_id"],
              "split": man["split"], "config_hash": man["config_hash"], "cpu_seconds": man["cpu_seconds_sum_of_shards"]}
    if args.pilot:
        choice = smc_choice(df, counts)
        fams = {"E": family_E(df), "S": finalise(family_S(df)), "B": finalise(family_B(df, choice["chosen"])),
                "P": finalise(family_P(df))}
        out = dict(common, label="DEV PILOT (D-064; timing, pipeline, SMC particle count; not a result)", trials=int(len(df)),
                   smc_choice=choice, families=fams, descriptive=descriptive(df))
        (TABLES / "d064_PILOT.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
        print(json.dumps(choice, indent=1))
    else:
        if len(counts) != 1:
            raise SystemExit("REFUSED: the test config must name exactly one SMC particle count")
        fams = {"E": family_E(df), "S": finalise(family_S(df)), "B": finalise(family_B(df, counts[0])),
                "P": finalise(family_P(df))}
        desc = descriptive(df)
        for fam, rows in fams.items():
            sub = df[df.family == fam]
            out = dict(common, label=f"CONFIRMATORY (D-064, family {fam})", trials=int(len(sub)),
                       primary=rows, descriptive={k: v for k, v in desc.items() if k.startswith(fam + "_")})
            if fam == "B":
                out["smc_particles"] = counts[0]
                out["timing"] = smc_choice(df, counts)
            (TABLES / f"d064_{fam}_CONFIRMATORY.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    for fam, rows in fams.items():
        for r in rows:
            ci = r.get("ci95_pts", r.get("ci90_pts"))
            tail = f"p={r['p_one_sided']:.5f}, Holm {r['p_holm']:.5f}" if "p_holm" in r else "90% interval"
            print(f"{fam} {r['cell']:10s} {r['test']:18s} {r.get('eps')}: {r['est_pts']:+.2f} pts {np.round(ci, 2)}, "
                  f"{tail} -> {r['decision']}")


if __name__ == "__main__":
    main()
