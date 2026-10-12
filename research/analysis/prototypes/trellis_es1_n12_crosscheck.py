"""D-056 amendment 4: cross-implementation check of the trellis (D=16) against D-055's midpoint R8 Bayes winners on the
frozen ES1 n=12 records (both arms). Validation only; exploratory.

    python -m research.analysis.prototypes.trellis_es1_n12_crosscheck
"""

from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from research.analysis.prototypes.trellis_decoder import ChainDecoder
from research.analysis.prototypes.trellis_es1_n32 import decode_batched
from research.analysis.scripts.es1_bayes_replay import FROZEN_RUN, prefix_counts, rebuild
from research.awqpe import run_es_pilot as ES
from research.awqpe.runner.core import REPO_ROOT

REF = REPO_ROOT / "research" / "results" / "es1_bayes_replay" / "20261012T194417Z" / "shards"
OUT = REPO_ROOT / "research" / "analysis" / "tables" / "trellis_es1_n12_crosscheck_EXPLORATORY.json"
CFG = json.loads((FROZEN_RUN / "manifest.json").read_text(encoding="utf-8"))["config"]


def work(spec):
    widths, phis, specs, streams, jit, Sc, dS = rebuild(CFG, spec)
    B, T = len(widths), len(phis)
    ref = pd.read_parquet(REF / f"{spec['shard_id']}.parquet").sort_values("trial")
    k_up = ref.k_up.to_numpy()
    chunk = [prefix_counts(streams[b], np.full(T, Sc), specs[b].M) for b in range(B)]
    ovl = [prefix_counts(streams[B + i], np.full(T, dS), specs[B + i].M) for i in range(B - 1)]
    shots = [prefix_counts(streams[b], Sc + dS * (k_up // B + (b < k_up % B)), specs[b].M) for b in range(B)]
    dec = ChainDecoder(sum(widths), 16)
    return pd.DataFrame({"best": ref.best.to_numpy(), "ref_S": ref.static_mid8.to_numpy(), "ref_H": ref.shots_mid8.to_numpy(),
                         "tS": decode_batched(dec, specs, chunk + ovl, T), "tH": decode_batched(dec, specs[:B], shots, T)})


def main() -> None:
    specs = [s for s in ES.shard_specs(CFG) if sum(s["widths"]) == 12]
    t0 = time.time()
    with ProcessPoolExecutor(8) as ex:
        d = pd.concat(list(ex.map(work, specs)), ignore_index=True)
    out = {"design": "docs/DECISIONS.md D-056 amendment 4", "label": "EXPLORATORY cross-implementation validation",
           "trials": int(len(d)), "static_agreement": float((d.tS == d.ref_S).mean()), "shots_agreement": float((d.tH == d.ref_H).mean()),
           "static_success_trellis": float((d.tS == d.best).mean()), "static_success_ref": float((d.ref_S == d.best).mean()),
           "shots_success_trellis": float((d.tH == d.best).mean()), "shots_success_ref": float((d.ref_H == d.best).mean()),
           "wall_seconds": round(time.time() - t0, 1)}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
