"""Stage 1 overlap toolkit (DECISIONS D-059): general overlapping-window designs for windowed QPE.

Tooling only. Nothing in this package runs an experiment or is AWQPE: the faithful AWQPE baseline lives in
research/awqpe (frozen, imported read-only). Theory: docs/OVERLAP_THEORY.md. Validation: docs/STAGE1_REPORT.md.

Modules
  geometry    Window and Design types; disjoint, shifted, O-ext and mixed constructors.
  likelihood  Per-window outcome distributions and trial-independent log-probability tables.
  trellis     Generalised chain decoder: exact cell-MAP, Viterbi contrast, forward-backward marginals.
  chernoff    Per-U-query Chernoff exponents and the overlap-versus-shots decision rule (theory numbers).
  stitch      Carry-aware hard stitching (infinite-shot Stage 0 rule and the finite-shot top-2 decoder).
  sim         Common-random-number simulator with exact integer phase reduction and a cost ledger.
  allocate    Allocation policies (round-robin reference, informed EIG, theory-derived rho rule).
  circuits    Qiskit/Aer circuits for any window (k, m).
"""
