"""Regression tests for BLAO Track-B decoder `awqpe_bl` (docs/BLAO_DESIGN.md r3.1, §5.5 V1-V6).

Small, fast versions of research/analysis/scripts/validate_awqpe_bl.py (the full deterministic run).
Not a performance test; not the stochastic pilot.
"""

import numpy as np

from research.analysis.scripts import validate_awqpe_bl as V
from research.awqpe.decode.awqpe_bl import awqpe_bl_decode, y_safe_bounds
from research.awqpe.decode.awqpe_overlap import awqpe_ext_decode
from research.awqpe.evaluation.metrics import best_nbit_integer


def test_y_safe_width4():
    assert y_safe_bounds(16) == (4, 10)


def test_v0_ext_mode_reproduces_frozen_awqpe_ext():
    for w in ([4, 4, 4], [3, 4, 4], [3, 2, 3]):
        _, C, J, ext = V.finite_inputs(w, 4, 2000, seed=3, has_prob=0.7)
        assert np.array_equal(awqpe_ext_decode(C, w, 0.9, J, ext), awqpe_bl_decode(C, w, 0.9, J, ext, mode="ext"))


def test_v1_no_overlap_equals_faithful():
    from research.awqpe.baseline.awqpe import awqpe_vectorised

    for w in ([4, 4, 4], [4, 2, 4]):
        _, C, J, ext = V.finite_inputs(w, 2, 2000, seed=5)
        base = awqpe_vectorised(C, w, 0.9, jitter=J)["estimate"]
        assert np.array_equal(base, awqpe_bl_decode(C, w, 0.9, J, {}))
        none = {j: (c, v, np.zeros_like(h), jj) for j, (c, v, h, jj) in ext.items()}
        assert np.array_equal(base, awqpe_bl_decode(C, w, 0.9, J, none))


def test_v2_v4_limit_subsample():
    w = [4, 4, 4]
    for gname, g in V.grids(12).items():
        phis = g[::5]
        for mode in ("low", "high"):
            d_bl, d_ex, _, best = V._limit_compare(w, phis, 0.9, mode)
            assert not (d_ex["substituted"] & ~d_bl["substituted"]).any(), gname
            assert not ((d_ex["estimate"] == best) & (d_bl["estimate"] != best)).any(), gname


def test_v2_finite_discrepancy_set_is_exactly_flagged_nonadjacent():
    s = V.v2_finite_discrepancy_set()["ext_substitutes_bl_does_not"]
    assert {(d["t1"], d["t2"], d["flagged"]) for d in s} == {(t1, 8, True) for t1 in range(11, 16)}


def test_v5_locality_small():
    w = [4, 4, 4]
    phis, C, J, ext = V.finite_inputs(w, 4, 1500, seed=9)
    base = awqpe_bl_decode(C, w, 0.9, J, ext, return_details=True)
    rng = np.random.default_rng(1)
    C2, J2 = list(C), list(J)
    C2[2] = rng.integers(0, 3, size=C[2].shape)
    J2[2] = rng.random(C[2].shape) * 0.5
    new = awqpe_bl_decode(C2, w, 0.9, J2, ext, return_details=True)
    s = base["substituted"][:, 0]
    assert np.array_equal(s, new["substituted"][:, 0])
    assert np.array_equal(base["corrected"][s, 0], new["corrected"][s, 0])


def test_worked_example_limit_substitution():
    phi = np.array([(5 * 4096 + 2051.3) / 65536])
    P, J, ext = V.limit_inputs(phi, [4, 4, 4, 4])
    d = awqpe_bl_decode(P, [4, 4, 4, 4], 0.9, J, ext, return_details=True)
    assert d["substituted"][0, 0] and d["corrected"][0, 0] == 5
    assert d["estimate"][0] == best_nbit_integer(phi, 16)[0] == 22531
