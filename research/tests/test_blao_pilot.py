"""Dry-run audit of the BLAO pilot implementation (docs/BLAO_DESIGN.md r3.1 §7). Tiny n = 12 configuration only;
this is NOT the pilot. Each test maps to one audit item."""

import hashlib
import subprocess

import numpy as np
import pytest

from research.awqpe import run_adaptive_overlap as P6
from research.awqpe import run_blao_pilot as BP
from research.awqpe.evaluation.metrics import best_nbit_integer, final_residual
from research.awqpe.phases import make_phase_table
from research.awqpe.runner.core import REPO_ROOT, load_config

CFG = load_config(REPO_ROOT / "research" / "configs" / "blao_pilot.yaml")
W = [4, 4, 4]


def _tiny(widths=W, per=1, reps=1):
    t = make_phase_table(widths, per, CFG["split"], CFG["master_seed"], strata=tuple(CFG["strata"]))
    phis = np.repeat(t.phi.to_numpy(), reps)
    ctx, seed, steps, A = BP.build_contexts(CFG, widths, phis, 0)
    return t, phis, ctx, seed, steps, A


def _digest(ctx):
    h = hashlib.sha256()
    for c in ctx.values():
        for a in c.streams + c.jit:
            h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def test_audit1_frozen_p6_code_unchanged_and_called():
    out = subprocess.run(["git", "diff", "--quiet", "3372b19", "--", "research/awqpe/run_adaptive_overlap.py",
                          "research/awqpe/run_adaptive_shots.py", "research/awqpe/decode/awqpe_overlap.py",
                          "research/awqpe/overlap/triggers.py", "research/awqpe/overlap/candidates.py",
                          "research/awqpe/allocation", "research/awqpe/decode/likelihood.py", "research/awqpe/decode/awqpe_bl.py"],
                         cwd=REPO_ROOT)
    assert out.returncode == 0
    assert BP.run_arm is P6.run_arm and BP.baseline_path is P6.baseline_path and BP.match_to_target is P6.match_to_target and BP.Ctx is P6.Ctx


def test_audit2_frozen_references_bit_identical():
    _, _, ctx, seed, steps, A = _tiny(per=2)
    arms, _ = BP.run_frozen_and_replicas(ctx, seed, steps, A)  # raises on any difference
    assert set(arms) == {"F-ext", "F-bridge", "G-ext", "REF"}


def test_audit2b_frozen_references_bit_identical_n16():
    _, _, ctx, seed, steps, A = _tiny(widths=[4, 4, 4, 4])
    BP.run_frozen_and_replicas(ctx, seed, steps, A)


def test_audit4_placement_uses_separate_stream(monkeypatch):
    """If BL-3's placement equals the frozen placement, the BL-3 trajectory is bit-identical to F."""
    _, _, ctx, seed, steps, A = _tiny(per=2)
    for mech in ("ext", "bridge"):
        F, _ = BP.blao_arm(ctx[mech], "F", steps, A, seed, f"F-{mech}")

        def frozen_scores(loglik, G, chunks, cands, rng, _c=ctx[mech]):
            from research.awqpe.allocation.eig_cached import eig_cell_support
            from research.awqpe.allocation.policies import AllocationState
            T = loglik.shape[0]
            st = AllocationState([c[1] for c in cands], _c.n, [np.zeros((T, c[1].M)) for c in cands],
                                 np.zeros((T, len(cands)), dtype=np.int64), loglik, G, 0, rng, 0)
            return eig_cell_support(st)[0]

        monkeypatch.setattr(BP, "bl3_scores", frozen_scores)
        X, _ = BP.blao_arm(ctx[mech], "BL3", steps, A, seed, f"BL3-{mech}")
        monkeypatch.undo()
        assert np.array_equal(F.shots, X.shots) and np.array_equal(F.u, X.u) and np.array_equal(F.gp.loglik, X.gp.loglik)


def test_audit5_bl_arms_cannot_alter_frozen_references():
    _, _, ctx, seed, steps, A = _tiny(per=2)
    d0 = _digest(ctx)
    F0, _ = BP.blao_arm(ctx["ext"], "F", steps, A, seed, "F-ext")
    for mode, tau in (("BL3", None), ("T", None), ("BL2", 0.25), ("BL1", 0.5)):
        BP.blao_arm(ctx["ext"], mode, steps, A, seed, f"{mode}-ext", tau=tau, f_steps=set(), rec={"score": [], "d3": [], "t_dev": []})
    F1, _ = BP.blao_arm(ctx["ext"], "F", steps, A, seed, "F-ext")
    assert _digest(ctx) == d0
    assert np.array_equal(F0.shots, F1.shots) and np.array_equal(F0.gp.loglik, F1.gp.loglik)


def test_audit9_instrumentation_is_observational():
    _, _, ctx, seed, steps, A = _tiny(per=2)
    for mode, tau in (("BL3", None), ("BL2", 0.25), ("BL1", 0.5)):
        a, _ = BP.blao_arm(ctx["ext"], mode, steps, A, seed, f"{mode}-ext", tau=tau, f_steps=set(), rec=None)
        b, _ = BP.blao_arm(ctx["ext"], mode, steps, A, seed, f"{mode}-ext", tau=tau, f_steps=set(), rec={"score": [], "d3": [], "t_dev": []})
        assert np.array_equal(a.shots, b.shots) and np.array_equal(a.gp.loglik, b.gp.loglik)


@pytest.fixture(scope="module")
def dry_shard():
    t = make_phase_table(W, 1, CFG["split"], CFG["master_seed"], strata=tuple(CFG["strata"]))
    cfg = {**CFG, "replicates": 2}
    return BP.blao_shard(cfg, {"widths": W, "chunk_index": 0, "phases": t[["phase_id", "stratum", "phi"]].to_dict("records")})


def test_audit3_equal_u_accounting_exact(dry_shard):
    m = dry_shard[dry_shard.row_type == "match"]
    v = m[m.match_valid.astype(bool)]
    fc = v.f_cheaper.astype(bool)
    assert (v[fc].u_ref >= v[fc].u_arm_own).all() and (v[fc].u_arm == v[fc].u_arm_own).all()
    assert (v[~fc].u_arm <= v[~fc].u_ref_own).all() and (v[~fc].u_ref == v[~fc].u_ref_own).all()
    assert (v.u_arm <= v.u_ref).all()  # primary: comparator never has less U than the BL arm


def test_audit6_per_boundary_u_accounting(dry_shard):
    f = dry_shard[dry_shard.row_type == "final"]
    bcols = [c for c in f.columns if c.startswith("overlap_u_b")]
    assert np.array_equal(f.chunk_u + f.overlap_u, f.u_queries)
    assert np.allclose(f[bcols].fillna(0).sum(axis=1), f.overlap_u)
    a = dry_shard[dry_shard.row_type == "action"]
    per = a.groupby(["arm", "trial"]).u_batch.sum()
    ff = f.set_index(["arm", "trial"]).overlap_u
    assert (ff.reindex(per.index) == per).all()


def test_audit7_phase_cluster_pairing(dry_shard):
    key = dry_shard.dropna(subset=["phase_id"]).groupby("trial")[["phase_id", "replicate_id", "phi"]].nunique()
    assert (key == 1).all().all()  # every row type maps a trial index to exactly one (phase, replicate)
    f = dry_shard[dry_shard.row_type == "final"]
    assert f.groupby("arm").trial.apply(lambda s: tuple(sorted(s))).nunique() == 1


def test_audit8_fresh_pool_config_and_guard():
    assert CFG["master_seed"] == 20261010 and CFG["split"] == "dev"
    assert CFG["strata"] == ["S1_final_half", "S2_boundary", "S4_uniform"] and CFG["partitions"] == [[4, 4, 4], [4, 4, 4, 4]]
    assert (CFG["phases_per_stratum"], CFG["replicates"], CFG["S0"], CFG["r"], CFG["A"]) == (4, 3, 4, 2, 2)
    assert (CFG["tau1"], CFG["tau2"]) == (0.5, 0.25)
    specs = BP.shards(CFG)
    g = BP.fresh_pool_check(specs)
    assert g["pass"] and g["n_new"] == 24 and not any("ERROR" in u for u in g["tables"])
    for s, w in zip(specs, CFG["partitions"]):
        phis = np.array([p["phi"] for p in s["phases"]])
        assert not (np.abs(final_residual(phis, sum(w)) - 0.5) < 1e-12).any()  # no exact numerator ties


def test_audit10_exact_numerator():
    for n, refine in ((12, 3), (16, 2)):
        G = 1 << (n + refine)
        ll = np.full((64, G), -1.0)
        pick = np.random.default_rng(0).choice(G, 64, replace=False)
        pick[:4] = [0, G - 1, (1 << refine) // 2, G - (1 << refine) // 2]  # half-up and wrap cases
        ll[np.arange(64), pick] = 0.0
        assert np.array_equal(BP.d2_numerator(ll, n, refine), best_nbit_integer(pick / G, n))
        assert np.array_equal(BP.phi_to_numerator(pick / G, n), best_nbit_integer(pick / G, n))
