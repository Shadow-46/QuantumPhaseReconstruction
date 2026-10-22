"""Windows and designs for overlapping windowed QPE (docs/OVERLAP_THEORY.md section 1).

A window W = (k, m) applies controlled-U^(2^(k+p)), p = 0..m-1, and reads m bits of frac(2^k phi), i.e. bits
k+1 .. k+m of phi (MSB first). One shot costs q(W) = 2^k (2^m - 1) controlled-U applications. A design is a list of
windows on an n-bit target, each with a shot count. Windows are kept sorted by (offset, width, role).

Offsets follow research/awqpe/blocks/geometry.py: offset 0 is the most significant window. The overlap between
consecutive windows (sorted by offset) is t_i = k_i + m_i - k_(i+1).

The frozen BlockSpec type is reused for every window (it already accepts any offset/width and the roles
chunk / ext / bridge), so designs plug into the frozen decoders and likelihood code unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from research.awqpe.blocks.geometry import BlockSpec, extension_block, partition_blocks

MAX_N = 40
MIN_WIDTH, MAX_WIDTH = 2, 7  # O-ext on m = 6 needs width 7

Window = BlockSpec  # (offset k, width m, role); .u_queries_per_shot = q(W), .max_power, .key = (k, m)


def window(offset: int, width: int, role: str = "chunk") -> Window:
    return BlockSpec(int(offset), int(width), role)


def q(w: Window) -> int:
    """Controlled-U applications per shot: 2^k (2^m - 1)."""
    return w.u_queries_per_shot


@dataclass(frozen=True)
class Design:
    """n-bit target, windows sorted by (offset, width, role), and one shot count per window."""

    n: int
    windows: tuple
    shots: tuple = field(default=())

    def __post_init__(self) -> None:
        if self.shots and len(self.shots) != len(self.windows):
            raise ValueError("one non-negative shot count per window is required")
        order = sorted(range(len(self.windows)), key=lambda i: (self.windows[i].offset, self.windows[i].width, self.windows[i].role))
        wins = tuple(self.windows[i] for i in order)
        shots = tuple(int(self.shots[i]) for i in order) if self.shots else (0,) * len(wins)
        object.__setattr__(self, "windows", wins)
        object.__setattr__(self, "shots", shots)
        self.validate()

    # ------------------------------------------------------------------ checks
    def validate(self) -> None:
        n = self.n
        if not 1 <= n <= MAX_N:
            raise ValueError(f"n must lie in 1..{MAX_N}")
        if not self.windows:
            raise ValueError("a design needs at least one window")
        if len(self.shots) != len(self.windows) or any(s < 0 for s in self.shots):
            raise ValueError("one non-negative shot count per window is required")
        if len(set((w.offset, w.width, w.role) for w in self.windows)) != len(self.windows):
            raise ValueError("duplicate window")
        covered = [False] * n
        for w in self.windows:
            if not MIN_WIDTH <= w.width <= MAX_WIDTH:
                raise ValueError(f"window width {w.width} outside {MIN_WIDTH}..{MAX_WIDTH}")
            if not 0 <= w.offset <= n - 1:
                raise ValueError(f"window offset {w.offset} outside 0..{n - 1}")
            for b in range(w.offset, min(n, w.offset + w.width)):
                covered[b] = True
        if not all(covered):
            raise ValueError(f"bits {[b for b in range(n) if not covered[b]]} of the target are not covered")

    # ------------------------------------------------------------------ derived quantities
    def u_queries(self) -> int:
        """U = sum_i S_i q(W_i)."""
        return int(sum(s * q(w) for s, w in zip(self.shots, self.windows)))

    def overlaps(self) -> list[int]:
        """t_i = k_i + m_i - k_(i+1) for consecutive windows in sorted order (windows sharing an offset give t = m_i)."""
        w = self.windows
        return [w[i].offset + w[i].width - w[i + 1].offset for i in range(len(w) - 1)]

    def max_width(self) -> int:
        return max(w.width for w in self.windows)

    def offsets(self) -> list[int]:
        """Distinct window offsets, descending (the trellis levels, least significant first)."""
        return sorted({w.offset for w in self.windows}, reverse=True)

    def chunks(self) -> list[Window]:
        return [w for w in self.windows if w.role == "chunk"]

    def boundaries(self) -> list[int]:
        """Chunk boundaries K (bits above the boundary): offsets of every chunk except the most significant."""
        return sorted({w.offset for w in self.chunks()} - {0})

    def with_shots(self, shots) -> "Design":
        if isinstance(shots, int):
            shots = [shots] * len(self.windows)
        return Design(self.n, self.windows, tuple(int(s) for s in shots))

    def index(self, w: Window) -> int:
        return self.windows.index(w)


# ---------------------------------------------------------------------- constructors
def from_widths(widths, shots: int = 0) -> Design:
    """AWQPE partition [m_1 .. m_B] (MSB chunk first) as a disjoint design."""
    specs = partition_blocks(widths)
    return Design(int(sum(int(m) for m in widths)), tuple(specs), (int(shots),) * len(specs))


def disjoint(n: int, m: int, shots: int = 0) -> Design:
    """AWQPE chunks: n/m disjoint windows of width m (t = 0)."""
    if n % m:
        raise ValueError("disjoint(n, m) needs m to divide n")
    return from_widths([m] * (n // m), shots)


def shifted(n: int, m: int, t: int, shots: int = 0) -> Design:
    """Shifted windows of width m with t shared bits (arXiv:2509.05010 style): offsets 0, m-t, 2(m-t), ..., n-m."""
    if not 0 <= t < m:
        raise ValueError("shifted windows need 0 <= t < m")
    step = m - t
    if n < m or (n - m) % step:
        raise ValueError(f"(n - m) must be a multiple of m - t = {step}")
    wins = tuple(window(k, m, "chunk" if t == 0 else "bridge") for k in range(0, n - m + 1, step))
    return Design(n, wins, (int(shots),) * len(wins))


def with_extension(n: int, m: int, boundaries=None, chunk_shots: int = 0, ext_shots: int = 0) -> Design:
    """Disjoint chunks of width m plus O-ext windows (k_j, m+1) at the chosen chunk indices j (default: every chunk
    except the least significant, j = 0..B-2). O-ext_j shares m bits with chunk j and 1 bit with chunk j+1."""
    base = disjoint(n, m)
    ch = list(base.windows)
    B = len(ch)
    js = range(B - 1) if boundaries is None else [int(j) for j in boundaries]
    if any(not 0 <= j <= B - 2 for j in js):
        raise ValueError("O-ext indices must lie in 0..B-2")
    ext = [extension_block(ch[j], 1) for j in js]
    return Design(n, tuple(ch + ext), (int(chunk_shots),) * B + (int(ext_shots),) * len(ext))


def mixed(n: int, windows, shots=None) -> Design:
    """Any list of windows (Window objects or (offset, width[, role]) tuples)."""
    wins = tuple(w if isinstance(w, BlockSpec) else window(*w) for w in windows)
    return Design(int(n), wins, tuple(int(s) for s in shots) if shots is not None else ())
