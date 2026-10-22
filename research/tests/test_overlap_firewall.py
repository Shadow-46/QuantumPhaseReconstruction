"""Leakage firewall for research/overlap (the test_leakage.py pattern, extended to the Stage 1 decision code).

Decision modules (allocate, stitch) and everything they rely on inside research/overlap may not import the evaluator,
the frozen oracle simulator, the oracle package or research.overlap.sim (which holds the true phases), and may not
reference truth attributes. allocate and stitch additionally may not bind or read a variable named phi / phis.
"""

import ast
from pathlib import Path

PKG = Path(__file__).resolve().parents[1] / "overlap"
DECISION = ("allocate.py", "stitch.py")
SUPPORT = ("trellis.py", "likelihood.py", "geometry.py", "chernoff.py")
FORBIDDEN_MODULES = ("research.awqpe.evaluation", "research.awqpe.sim.oracle_sim", "research.awqpe.oracle",
                     "research.overlap.sim", "research.awqpe.phases")
FORBIDDEN_ATTRS = {"true_phase", "_phases", "phi_true", "_phi", "A", "best"}
FORBIDDEN_NAMES = {"phi", "phis", "phi_true", "true_phase"}


def _imports(tree):
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            yield from (a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            yield node.module
            if node.module == "research.overlap":
                yield from (f"research.overlap.{a.name}" for a in node.names)


def test_overlap_decision_code_does_not_import_truth():
    offenders = []
    for name in DECISION + SUPPORT:
        tree = ast.parse((PKG / name).read_text(encoding="utf-8"))
        for m in _imports(tree):
            if any(m == f or m.startswith(f + ".") for f in FORBIDDEN_MODULES):
                offenders.append(f"{name}: imports {m}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute) and node.attr in FORBIDDEN_ATTRS:
                offenders.append(f"{name}: uses .{node.attr}")
    assert not offenders, offenders


def test_allocate_and_stitch_never_name_the_phase():
    offenders = []
    for name in DECISION:
        tree = ast.parse((PKG / name).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES:
                offenders.append(f"{name}: name {node.id}")
            if isinstance(node, ast.arg) and node.arg in FORBIDDEN_NAMES:
                offenders.append(f"{name}: argument {node.arg}")
    assert not offenders, offenders


def test_scanner_catches_a_violation():
    bad = ast.parse("from research.overlap import sim\nphi = sim.x\n")
    assert any(m == "research.overlap.sim" for m in _imports(bad))
    assert any(isinstance(n, ast.Name) and n.id == "phi" for n in ast.walk(bad))
