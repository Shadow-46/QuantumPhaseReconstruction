"""Common-random-number simulation of any overlap design, with exact integer phase reduction and a cost ledger.

Truth lives here and only here (the decision modules allocate/stitch never import this module; see
research/tests/test_overlap_firewall.py).

Phases. Phases come from research/awqpe/phases.py (strata S1/S2/S4, dev split only) under a master seed that must not
have been used by any prior pool (fresh_phase_pool). Each phase is held exactly as an integer numerator A over 2^P
(P = 128 by default). Float64 phases convert exactly; refine() optionally adds independent random bits below float
precision so that every window sees a delta with full 53-bit resolution even at n = 40.

Exact reduction. delta_k = frac(2^k phi) = ((A << k) mod 2^P) / 2^P, rounded once to float64 (top 64 bits, then the
correctly rounded int -> float conversion); the target N* = floor(2^n phi + 1/2) mod 2^n is computed in integers. For a
float64 phase this equals the float path np.mod(np.ldexp(phi, k), 1) exactly; for a refined phase the float path can
only see the float-rounded phase (error up to 2^(k-53) in delta), which is where float64 is known to fail.

Streams. One outcome stream per (trial, window key (k, m)), drawn by inverse CDF (the make_streams rule) from
uniforms of generator(master_seed, phase_key, replicate, k, m) (PCG64, research/awqpe/sim/seeds.py), so every design
and arm that uses a window sees the same outcomes in the same order (CRN). Streams extend on demand (the uniforms of
a longer draw start with those of a shorter one).
"""

from __future__ import annotations

import re
from fractions import Fraction
from pathlib import Path

import numpy as np

from research.awqpe.model.noise import NoiseSpec
from research.awqpe.phases import make_phase_table
from research.awqpe.sim.seeds import generator, stable_int
from research.overlap.likelihood import probs_from_delta

P_DEFAULT = 128
REPO = Path(__file__).resolve().parents[2]
DEV_STRATA = ("S1_final_half", "S2_boundary", "S4_uniform")


# ---------------------------------------------------------------------- exact phases
def to_exact(phis, P: int = P_DEFAULT) -> list[int]:
    """Exact numerators A with phi = A / 2^P for float64 phases in [0, 1) (raises if a phase needs more than P bits)."""
    out = []
    for x in np.asarray(phis, dtype=np.float64).ravel():
        if not 0.0 <= x < 1.0:
            raise ValueError("phases must lie in [0, 1)")
        num, den = float(x).as_integer_ratio()
        e = den.bit_length() - 1
        if e > P:
            raise ValueError(f"phase {x!r} needs {e} bits > P = {P}")
        out.append(num << (P - e))
    return out


def refine(A, seed_parts, P: int = P_DEFAULT, below: int = 60) -> list[int]:
    """Add independent uniform bits below 2^-below (phi -> phi + U[0, 2^-below)), keyed by seed_parts."""
    rng = generator(*seed_parts)
    span = P - below
    out = []
    for a in A:
        r = int.from_bytes(rng.bytes((span + 7) // 8), "big") & ((1 << span) - 1)
        out.append((int(a) + r) & ((1 << P) - 1))
    return out


def exact_deltas(A, k: int, P: int = P_DEFAULT) -> np.ndarray:
    """frac(2^k phi) for every exact phase, rounded once to float64."""
    mask = (1 << P) - 1
    sh = max(P - 64, 0)
    d = np.array([float(((int(a) << k) & mask) >> sh) for a in A], dtype=np.float64) / float(1 << (P - sh))
    return np.mod(d, 1.0)  # a refined delta within 2^-54 of 1 rounds to 1.0; the kernel is 1-periodic


def exact_best(A, n: int, P: int = P_DEFAULT) -> np.ndarray:
    """N* = floor(2^n phi + 1/2) mod 2^n in exact integer arithmetic."""
    return np.array([((((int(a) << n) + (1 << (P - 1))) >> P) & ((1 << n) - 1)) for a in A], dtype=np.int64)


def to_float(A, P: int = P_DEFAULT) -> np.ndarray:
    """Correctly rounded float64 of each exact phase (what a float64 simulator would hold)."""
    return np.array([float(Fraction(int(a), 1 << P)) % 1.0 for a in A], dtype=np.float64)


# ---------------------------------------------------------------------- fresh phase pools
def prior_master_seeds(exclude=None) -> set[int]:
    """Master seeds of every prior phase pool: research/configs/*.yaml, research/overlap/configs/*.yaml and seeds
    embedded in analysis scripts. `exclude` (a path) skips the config of the run being launched."""
    seeds = set()
    pat = re.compile(r"master_seed[\"']?\s*[:=]\s*(\d+)")
    files = (list((REPO / "research" / "configs").glob("*.yaml")) + list((REPO / "research" / "overlap" / "configs").glob("*.yaml"))
             + list((REPO / "research" / "analysis").rglob("*.py")))
    skip = None if exclude is None else Path(exclude).resolve()
    for p in files:
        if skip is not None and p.resolve() == skip:
            continue
        seeds.update(int(s) for s in pat.findall(p.read_text(encoding="utf-8", errors="ignore")))
    return seeds


def fresh_phase_pool(widths, per_stratum: int, master_seed: int, strata=DEV_STRATA, split: str = "dev", own_config=None,
                     authorisation: str | None = None):
    """Phase table from research/awqpe/phases.py under a master seed no prior pool used (own_config: the launching
    run's config file, which is allowed to name the seed). The held-out test split is allowed only for the D-061
    confirmatory run: authorisation == "D-061" and own_config is research/overlap/configs/stage3_test.yaml."""
    if split == "test":
        cfg_name = None if own_config is None else Path(own_config).name
        if authorisation != "D-061" or cfg_name != "stage3_test.yaml":
            raise ValueError("the test split is reserved for the D-061 confirmatory run (stage3_test.yaml)")
    elif split != "dev":
        raise ValueError("split must be 'dev' or 'test'")
    if int(master_seed) in prior_master_seeds(exclude=own_config):
        raise ValueError(f"master_seed {master_seed} was used by a prior pool; choose a fresh one")
    return make_phase_table(list(widths), int(per_stratum), split, int(master_seed), strata=tuple(strata))


# ---------------------------------------------------------------------- simulator
class Simulator:
    """CRN outcome streams and a per-trial cost ledger for any windows.

    Give either float64 `phases` or exact `numerators` (over 2^P). exact=False keeps the float64 path (for comparison).
    phase_keys: one non-negative int per trial (e.g. stable_int(phase_id)); replicates: one int per trial."""

    def __init__(self, n: int, master_seed: int, phase_keys, phases=None, numerators=None, replicates=None,
                 noise: NoiseSpec | None = None, exact: bool = True, P: int = P_DEFAULT):
        self.n, self.master, self.noise, self.exact, self.P = int(n), int(master_seed), noise, bool(exact), int(P)
        if (phases is None) == (numerators is None):
            raise ValueError("give exactly one of phases (float64) or numerators (exact)")
        if numerators is not None:
            if not exact:
                raise ValueError("numerators need the exact path")
            self.A = [int(a) for a in numerators]
        elif exact:
            self.A = to_exact(phases, P)
        else:
            self._phi = np.asarray(phases, dtype=np.float64)
        self.T = len(self.A) if exact else len(self._phi)
        self.keys = [int(k) for k in phase_keys]
        self.reps = [0] * self.T if replicates is None else [int(r) for r in replicates]
        if len(self.keys) != self.T or len(self.reps) != self.T:
            raise ValueError("one phase key and replicate per trial is required")
        self._streams: dict = {}
        self._ptr: dict = {}
        self.shots = np.zeros(self.T, dtype=np.int64)
        self.U = np.zeros(self.T, dtype=np.int64)
        self.max_width = np.zeros(self.T, dtype=np.int64)

    # truth, for scoring only
    def best(self) -> np.ndarray:
        if self.exact:
            return exact_best(self.A, self.n, self.P)
        from research.awqpe.evaluation.metrics import best_nbit_integer
        return best_nbit_integer(self._phi, self.n)

    def deltas(self, k: int) -> np.ndarray:
        return exact_deltas(self.A, k, self.P) if self.exact else np.mod(np.ldexp(self._phi, k), 1.0)

    def window_distribution(self, w) -> np.ndarray:
        return probs_from_delta(self.deltas(w.offset), w, self.noise)

    def stream(self, w, L: int) -> np.ndarray:
        """Outcomes (T, >= L) of window w; extended on demand with the same uniforms."""
        key = (w.offset, w.width)
        cur = self._streams.get(key)
        if cur is not None and cur.shape[1] >= L:
            return cur
        L = max(L, 2 * (0 if cur is None else cur.shape[1]), 16)
        cdf = np.cumsum(self.window_distribution(w), axis=1)
        cdf /= cdf[:, -1:]
        y = np.empty((self.T, L), dtype=np.int16)
        for t in range(self.T):
            u = generator(self.master, self.keys[t], self.reps[t], w.offset, w.width).random(L)
            y[t] = np.minimum(np.searchsorted(cdf[t], u, side="right"), w.M - 1)
        self._streams[key] = y
        return y

    def draw(self, w, dS, mask=None) -> np.ndarray:
        """Next dS shots of window w for the trials in mask (all if None); counts (T, M), zero rows elsewhere.
        Updates the ledger: shots, U-queries (q(w) per shot) and maximum width."""
        mask = np.ones(self.T, dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
        key = (w.offset, w.width)
        ptr = self._ptr.setdefault(key, np.zeros(self.T, dtype=np.int64))
        dS = np.broadcast_to(np.asarray(dS, dtype=np.int64), (self.T,)) * mask
        y = self.stream(w, int((ptr + dS).max()) if self.T else 0)
        c = np.zeros((self.T, w.M), dtype=np.int64)
        for t in np.flatnonzero(dS):
            c[t] = np.bincount(y[t, ptr[t]:ptr[t] + dS[t]], minlength=w.M)
        ptr += dS
        self.shots += dS
        self.U += dS * w.u_queries_per_shot
        self.max_width = np.where(dS > 0, np.maximum(self.max_width, w.width), self.max_width)
        return c

    def prefix_counts(self, w, S) -> np.ndarray:
        """Counts of the first S outcomes of window w (no ledger change): the CRN state of an arm with S shots."""
        S = np.broadcast_to(np.asarray(S, dtype=np.int64), (self.T,))
        y = self.stream(w, int(S.max()) if self.T else 0)
        return np.stack([np.bincount(y[t, :S[t]], minlength=w.M) for t in range(self.T)])


def window_readings(phi, offsets, m):
    """Infinite-shot reading of each window: the exact rounding round(2^(k+m) phi) mod 2^m (Stage 0; truth side)."""
    return [np.floor(np.ldexp(np.asarray(phi), k + m) + 0.5).astype(np.int64) % (1 << m) for k in offsets]


def match_brackets(U_path: np.ndarray, target: np.ndarray):
    """Per trial on a path of cumulative costs U_path (K, T): (k_lo, k_up) = last index with U <= target and first
    index with U >= target, -1 when none (the es_shard / match_to_target semantics, with -1 for a missing lower)."""
    U_path = np.asarray(U_path)
    K = U_path.shape[0]
    ge, le = U_path >= target[None, :], U_path <= target[None, :]
    k_up = np.where(ge.any(axis=0), np.argmax(ge, axis=0), -1)
    k_lo = np.where(le.any(axis=0), K - 1 - np.argmax(le[::-1], axis=0), -1)
    return k_lo, k_up


def trial_keys(table, replicates: int):
    """(phase keys, replicate ids, row index) for a phase table repeated `replicates` times (es_shard order)."""
    keys = [stable_int(p) for p in table["phase_id"]]
    return ([k for k in keys for _ in range(replicates)], [r for _ in keys for r in range(replicates)],
            np.repeat(np.arange(len(keys)), replicates))
