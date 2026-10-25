"""D-063: our reimplementation of the overlapping-block stitching of arXiv:2509.05010 (Shukla and Vedula, Alg. 3).

Checks: the two worked examples of the paper (Secs. 3.1 and 3.2), carry-correctness in the infinite-shot limit,
the combination cap, empty-result failure, counts-only operation (firewall)."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np

from research.overlap import geometry as G
from research.overlap import shukla_vedula as SV


def _b(s: str) -> int:
    return int(s, 2)


def test_worked_example_section_3_2():
    # m = [3, 4], T = [0, 2], cap 2, two candidates per block, in the paper's table order
    cands = [[_b("100"), _b("110")], [_b("1000"), _b("0000")]]
    vals = SV.stitch_candidates(cands, widths=[3, 4], overlaps=[0, 2], cap=2)
    assert vals == [24, 16]  # 11000 (3/4) first, 10000 (1/2)


def test_worked_example_section_3_1():
    cands = [[_b("110"), _b("010")], [_b("1000"), _b("0000")], [_b("0000")], [_b("00000")]]
    vals = SV.stitch_candidates(cands, widths=[3, 4, 4, 5], overlaps=[0, 2, 3, 2], cap=2)
    assert vals == [384, 128]  # 110000000 (3/4) and 010000000 (1/4), n_total = 9


def test_carry_case_that_the_literal_concatenation_gets_wrong():
    # phi = 7/16, m = 3, t = 2: readings round(8 phi) = 4 -> 100 and round(16 phi) = 7 -> 111; the answer is 0111 = 7
    assert SV.stitch_candidates([[4], [7]], widths=[3, 3], overlaps=[0, 2], cap=64) == [7]


def test_inconsistent_candidates_give_failure():
    # right 0000: head 00, c = 0; left 110 has tail 10 != 00
    assert SV.stitch_candidates([[_b("110")], [_b("0000")]], widths=[3, 4], overlaps=[0, 2], cap=64) == []


def test_cap_limits_the_list():
    cands = [[0, 4, 8, 12, 1, 2, 3, 5], [0]]  # tail 00 matches head 00 with c = 0 for 0, 4, 8, 12
    assert len(SV.stitch_candidates(cands, widths=[4, 4], overlaps=[0, 2], cap=3)) == 3


def test_top_candidates_order_by_count_then_value():
    counts = np.array([0, 3, 5, 3, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    assert SV.top_candidates(counts, k=8) == [2, 1, 3, 5]
    assert SV.top_candidates(counts, k=2) == [2, 1]


def _exact_counts(phis, wins, scale=10**6):
    from research.awqpe.model.kernel import block_probabilities
    return [np.rint(np.stack([block_probabilities(float(p), w.offset, w.width) for p in phis]) * scale).astype(np.int64)
            for w in wins]


def test_both_variants_reproduce_the_worked_examples():
    for v in SV.VARIANTS:
        assert SV.stitch_candidates([[4, 6], [8, 0]], [3, 4], [0, 2], 2, v) == [24, 16]
        assert SV.stitch_candidates([[6, 2], [8, 0], [0], [0]], [3, 4, 4, 5], [0, 2, 3, 2], 2, v) == [384, 128]


def test_infinite_shot_limit_carry_variant_is_exact():
    rng = np.random.default_rng(5)
    for n in (12, 24):
        d = G.shifted(n, 4, 2)
        phis = rng.random(400)
        first, lists = SV.decode(d, _exact_counts(phis, d.windows), variant="carry")
        best = np.floor(phis * 2**n + 0.5).astype(np.int64) % 2**n
        assert np.array_equal(first, best)


def test_infinite_shot_limit_literal_variant_can_reject_the_truth():
    # documented property of the check written against the raw neighbour reading (descriptive variant)
    phis = np.array([220.9002 / 4096])
    d = G.shifted(12, 4, 2)
    first, _ = SV.decode(d, _exact_counts(phis, d.windows), variant="literal")
    carry, _ = SV.decode(d, _exact_counts(phis, d.windows), variant="carry")
    assert carry[0] == 221 and first[0] != 221


def test_decode_reports_failure_as_minus_one():
    d = G.shifted(12, 4, 2)  # 5 windows; readings 0, 8, 0, 0, 0: window 0 (0000) cannot precede 1000 (head 10, c 0)
    counts = [np.zeros((1, 16), dtype=np.int64) for _ in d.windows]
    for i, y in enumerate([0, 8, 0, 0, 0]):
        counts[i][0, y] = 1
    first, lists = SV.decode(d, counts)
    assert first[0] == -1 and lists[0] == []


def test_module_is_counts_only():
    tree = ast.parse(Path(SV.__file__).read_text(encoding="utf-8"))
    mods = [n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)] + \
           [a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names]
    banned = ("research.overlap.sim", "research.awqpe.phases", "research.awqpe.evaluation", "research.awqpe.oracle")
    assert not any(m and m.startswith(banned) for m in mods)
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | {n.arg for n in ast.walk(tree) if isinstance(n, ast.arg)}
    assert not names & {"phi", "phis", "phi_true", "true_phase", "best"}
