"""Shot and overlap allocation policies (Stage 1 tooling; docs/OVERLAP_THEORY.md section 4.4, prediction 2).

Every policy sees only the design (the candidate windows) and the counts observed so far; none receives the phase or
imports the simulator (research/tests/test_overlap_firewall.py). Ties go to the lowest window index, so a policy is a
deterministic function of the counts.

  RoundRobin  The reference: batches over the chunks 0..B-1 in turn (the es_shard SHOTS path).
  Informed    Greedy, one batch at a time: the window with the largest expected information gain about the answer
              cell per U-query, from the trellis state posteriors and a one-shot look-ahead over that window's
              outcome distribution.
  rho_rule    The theory-derived adaptive rule: use the overlap window at boundary K iff the posterior mass of
              |r - 1/2| < e* (r = frac(2^K phi), e* from research/overlap/chernoff.py) exceeds 1/2.

Information gain (documented approximation). A window at level j depends on the cell only through r_j, i.e. through
the digit part G_j of the level-j state (c bits [a_j - min(a_j, D), a_j)) and the residual. The look-ahead value is the
mutual information I(Y; G_j) between one shot's outcome and G_j under the current posterior,
  I = sum_{g,y} q(g,y) log(q(g,y) / (p(g) p(y))),  q(g,y) = sum_res post_j(g,res) p(y | s = (g,res)),
which equals the information about the cell up to the (small) dependence of the residual's posterior on higher digits.
Score = I / q(W). Cost per decision O(sum_W 2^D M_W) after one forward-backward pass.
"""

from __future__ import annotations

import numpy as np

from research.awqpe.model.noise import NoiseSpec
from research.overlap.chernoff import e_star
from research.overlap.geometry import Design
from research.overlap.likelihood import log_table
from research.overlap.trellis import Trellis


class RoundRobin:
    """Reference policy: the step-th batch goes to chunk step mod B (chunks in design order, most significant first)."""

    def __init__(self, design: Design):
        self.chunks = [i for i, w in enumerate(design.windows) if w.role == "chunk"]

    def choose(self, counts, step: int) -> np.ndarray:
        T = np.atleast_2d(counts[0]).shape[0]
        return np.full(T, self.chunks[step % len(self.chunks)], dtype=np.int64)


class Informed:
    """Greedy expected-information-gain-per-U-query allocation over the design's windows (chunks and overlap windows)."""

    def __init__(self, design: Design, D: int = 12, noise: NoiseSpec | None = None, eligible=None):
        self.design, self.noise = design, noise
        self.tr = Trellis(design, D, noise)
        self.eligible = list(range(len(design.windows))) if eligible is None else list(eligible)
        self.level = {i: self.tr.offsets.index(w.offset) for i, w in enumerate(design.windows)}
        self.cost = np.array([w.u_queries_per_shot for w in design.windows], dtype=np.float64)
        self._ptab = {}

    def _p(self, i):
        if i not in self._ptab:
            w = self.design.windows[i]
            self._ptab[i] = np.exp(log_table(w, self.tr.D, self.tr.n, self.noise))
        return self._ptab[i]

    def information(self, counts) -> np.ndarray:
        """(T, n_windows) one-shot mutual information I(Y_W; G_level(W)) in nats (NaN for ineligible windows)."""
        mg = self.tr.marginals(counts, states=True)
        T = mg["states"][0].shape[0]
        D = self.tr.D
        out = np.full((T, len(self.design.windows)), np.nan)
        for i in self.eligible:
            j = self.level[i]
            res = max(0, D - self.tr.a[j])
            post = mg["states"][j]
            if res == 0:
                # the whole state is digits: I = H(Y) - sum_s post(s) H(Y | s), with H(Y | s) trial-independent
                py = post @ self._p(i)
                hy = -(py * np.log(np.where(py > 0, py, 1.0))).sum(axis=1)
                out[:, i] = np.maximum(hy - post @ self._h(i), 0.0)
                continue
            post = post.reshape(T, 1 << (D - res), 1 << res)
            P = self._p(i).reshape(1 << (D - res), 1 << res, -1)
            q = np.einsum("tgr,grm->tgm", post, P, optimize=True)  # joint of (digit part, outcome)
            pg = q.sum(axis=2, keepdims=True)
            py = q.sum(axis=1, keepdims=True)
            with np.errstate(divide="ignore", invalid="ignore"):
                term = np.where(q > 0, q * (np.log(q) - np.log(pg) - np.log(py)), 0.0)
            out[:, i] = np.maximum(term.sum(axis=(1, 2)), 0.0)
        return out

    def _h(self, i):
        """Outcome entropy H(Y | state s) at every state midpoint of window i's level (cached)."""
        key = ("H", i)
        if key not in self._ptab:
            P = self._p(i)
            self._ptab[key] = -(P * np.log(np.where(P > 0, P, 1.0))).sum(axis=1)
        return self._ptab[key]

    def scores(self, counts) -> np.ndarray:
        return self.information(counts) / self.cost[None, :]

    def choose(self, counts, step: int = 0) -> np.ndarray:
        s = self.scores(counts)
        return np.argmax(np.where(np.isnan(s), -np.inf, s), axis=1)


def rho_rule(design: Design, counts, D: int = 12, noise: NoiseSpec | None = None, estar=None) -> dict:
    """Per boundary K: True (use the overlap window) iff P(|frac(2^K phi) - 1/2| < e*) > 1/2 under the posterior.

    estar: dict K -> e* (default e_star(m, "ext", noise) for the chunk width m above K). Returns {K: (T,) bool} and
    the posterior masses under key ("mass", K)."""
    tr = Trellis(design, D, noise)
    mg = tr.marginals(counts, states=True)
    out = {}
    for K in design.boundaries():
        chunk = [w for w in design.windows if w.role == "chunk" and w.offset + w.width == K][0]
        e = (estar or {}).get(K, e_star(chunk.width, "ext", noise))
        j = tr.offsets.index(K)
        near = np.abs(tr.r_midpoints(j) - 0.5) < e
        mass = mg["states"][j][:, near].sum(axis=1)
        out[K] = mass > 0.5
        out[("mass", K)] = mass
    return out


def run_allocation(draw, design: Design, policy, S0: int, dS: int, steps: int):
    """Drive a policy for `steps` batches. draw(i, dS_per_trial) must return counts (T, M_i) for window i (the
    simulator's draw, bound by the caller); every chunk starts with S0 shots, every other window with 0.
    Returns (counts list, choices (steps, T))."""
    counts = [draw(i, S0 if w.role == "chunk" else 0) for i, w in enumerate(design.windows)]
    T = counts[0].shape[0]
    choices = np.zeros((steps, T), dtype=np.int64)
    for step in range(steps):
        ch = policy.choose(counts, step)
        choices[step] = ch
        for i in np.unique(ch):
            counts[i] = counts[i] + draw(int(i), np.where(ch == i, dS, 0))
    return counts, choices
