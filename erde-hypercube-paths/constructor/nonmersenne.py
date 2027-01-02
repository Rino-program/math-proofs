"""Uniform higher-weight non-Mersenne construction (sections 4 and 5).

Public API
----------
``nonmersenne_max_paths(n, d) -> list[list[int]]``
    Explicit edge decomposition of Q_n into paths of maximal length
    ``M_d = d * 2**(n-r-1)`` where ``r = floor(log2(d))``.

``iter_nonmersenne_paths(n, d, as_array=True)``
    Streaming version yielding the same paths one at a time.  For the smallest
    genuine parameter (n=22, d=11) a path has 2,883,585 vertices; storing all
    16 paths as Python lists needs well over a gigabyte, while the streaming
    generator keeps only one array of ~12 MB plus the compact schedule data.

The construction follows the Lean formalization referenced in the repository:

* Base Hamiltonian decomposition of Q_{2m} (`hamilton.hamilton_cycles`).
* ``R-2`` standard square lifts ("source" stage), one profile stage with
  selector S = {0} (A=2) or {0,...,A/2-1} union {A} (A>=4), and one upper
  square lift, producing P=2**R Hamiltonian factors of G = Q_{2mP}.
* Reciprocal paired profile arcs choose the orientation origins of the two
  profile twins; this is implemented by the explicit phase-fiber avoidance
  from `PairedArc.lift` / `PhaseArc.prescribe_avoiding`.
* Assigned H factors (`SourceHostPartition.association`), fine Euler traversal
  of the subdivided torus (`AACFine`), mark extraction and post-flip
  (`AACInduction.turnsAfter`), and the balanced arithmetic surjectivity of the
  oriented source clocks.
* Noncrossing stack matching of balanced mark words, Hall marriage coloring of
  the resulting b-regular bipartite multigraph into the m*b J-cycles, closed
  layers (`LayerPartition`), numeric fold (`AACFoldClock`), and the fork
  opening (`AACFoldFork` / `AACIsolatedOpening`).

Conventions
-----------
* Cube vertices are Python integers; bit i is coordinate i (LSB first).
* The three coordinate blocks are concatenated as
  ``vertex = G | (H << dimG) | (J << (dimG + dimH))``.
* ``d = P + L + b`` with P=2**R the largest power of two <= d, L the largest
  power of two <= d-P, and b = d-P-L.  ``A = P/L = 2**a``.
* The non-Mersenne branch requires either A>=4 or A==2 with b<=L-3.
"""

from __future__ import annotations

from array import array
from collections import deque
from dataclasses import dataclass
from functools import lru_cache
from typing import Callable, Iterable, Iterator, List, Optional, Sequence, Tuple

from hamilton import hamilton_cycles

__all__ = [
    "NonMersenneParams",
    "extract_params",
    "anti_core",
    "build_fine_data",
    "nonmersenne_max_paths",
    "iter_nonmersenne_paths",
]

# Materialising a G-cycle array is only sensible when its length is moderate.
# Even at dimG=24 this is 16M entries; genuine n=22,26 have dimG=16.
_MAX_G_ARRAY = 1 << 24


# ---------------------------------------------------------------------------
# 1. Arithmetic parameters
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class NonMersenneParams:
    n: int
    d: int
    m: int
    e: int
    R: int
    P: int
    L: int
    A: int
    a: int
    b: int
    s: int
    k: int
    h: int
    z: int

    # derived quantities
    dim_source: int
    dimD: int
    dimG: int
    dimH: int
    dimJ: int
    dimY: int
    NG: int
    B: int
    NJ: int
    rJ: int
    K: int
    E: int
    q: int
    path_length: int
    num_paths: int

    @property
    def isolated(self) -> bool:
        return self.A == 2


def extract_params(n: int, d: int) -> NonMersenneParams:
    """Validate and extract the parameters of the non-Mersenne branch."""
    if not isinstance(n, int) or not isinstance(d, int):
        raise TypeError("n and d must be integers")
    if n < 2 or n % 2:
        raise ValueError(f"n must be even >= 2, got {n}")
    if d < 3 or d % 2 == 0:
        raise ValueError(f"d must be odd >= 3, got {d}")
    if n % d:
        raise ValueError(f"d={d} must divide n={n}")
    if d.bit_count() < 3:
        raise ValueError(f"d={d} must have at least three binary one-bits")
    m = n // (2 * d)
    if m < 1:
        raise ValueError(f"n={n} must be at least 2*d={2*d}")
    R = d.bit_length() - 1
    P = 1 << R
    rem = d - P
    s = rem.bit_length() - 1
    L = 1 << s
    b = rem - L
    a = R - s
    A = 1 << a
    if L < 2:
        raise ValueError(f"non-Mersenne form needs L>=2, got L={L}")
    if not (1 <= b < L and b % 2 == 1):
        raise ValueError(f"bad lower odd remainder b={b} for L={L}, d={d}")
    if A == 2 and b == L - 1:
        raise ValueError(f"d={d} is a Mersenne coefficient (A=2, b=L-1)")
    if not (A >= 4 or (A == 2 and b <= L - 3)):
        raise ValueError(
            f"d={d} is not in the non-Mersenne branch "
            f"(A={A}, b={b}, L={L}); Mersenne/d=7/d=15 excluded"
        )
    if R < 3:
        raise ValueError(f"non-Mersenne branch requires r>=3, got r={R}")

    e = 2 * m
    k = R - 2
    h = 1
    # source torus dimension e*2^k; its size is 2**dim_source.
    dim_source = e * (1 << k)
    dimD = 2 * dim_source
    dimG = e * P              # = 4*dim_source
    dimH = e * L
    dimJ = 2 * m * b
    dimY = dimG + dimH
    NG = 1 << dimG
    B = 1 << dimH
    NJ = 1 << dimJ
    rJ = NJ // 2
    assert dimG == 4 * dim_source
    K = NG // A
    if K % (2 * L) != 0:
        raise AssertionError("turn period does not divide coarse K")
    E = K * B * (A + 1)
    q = b * (NG // P) * B      # = b*K*B/L
    if q % 2:
        raise AssertionError("mark word length must be even")
    path_length = rJ * (E + q)
    expected = d * (1 << (n - R - 1))
    if path_length != expected:
        raise AssertionError(("length formula mismatch", path_length, expected))
    num_paths = 2 * m * P
    if num_paths * path_length != n * (1 << (n - 1)):
        raise AssertionError("edge count arithmetic mismatch")
    z = 1 if A == 2 else 2
    return NonMersenneParams(
        n=n, d=d, m=m, e=e, R=R, P=P, L=L, A=A, a=a, b=b, s=s, k=k, h=h, z=z,
        dim_source=dim_source, dimD=dimD, dimG=dimG, dimH=dimH, dimJ=dimJ,
        dimY=dimY, NG=NG, B=B, NJ=NJ, rJ=rJ, K=K, E=E, q=q,
        path_length=path_length, num_paths=num_paths,
    )


def _array_code(bits: int) -> str:
    if bits <= 32:
        return "I"
    if bits <= 64:
        return "Q"
    raise ValueError(f"vertex bit width {bits} exceeds 64-bit array storage")


# ---------------------------------------------------------------------------
# 2. Turn patterns and fine Euler traversal of the subdivided torus
# ---------------------------------------------------------------------------


def anti_core(L: int, b: int, n: int) -> bool:
    """The anti-L turn pattern from `TurnPatterns.antiCore` (Nat subtraction)."""
    if n < L:
        t = n - b if n >= b else 0
        return (t & 1) == 1
    t = n - L - b if n >= L + b else 0
    return not ((t & 1) == 1)


def _turns_table(K: int, L: int, b: int) -> bytearray:
    period = 2 * L
    row = bytearray(K)
    for i in range(K):
        row[i] = 1 if anti_core(L, b, i % period) else 0
    return row


@dataclass
class FineData:
    params: NonMersenneParams
    xs: Sequence[int]          # G cyclic coordinate on fine vertex (0..NG-1)
    js: Sequence[int]          # H row index (0..B-1)
    mark_pos: List[int]        # original fine indices of marks (increasing)
    first: int                 # first mark position (cut index)
    mark_cut: List[int]        # mark positions in the cut word, mark_cut[0]=0
    gaps: List[int]            # gapLength in the cut word, sum = E
    turns0: bytearray          # base turn word on columns 0..K-1


def build_fine_data(params: NonMersenneParams) -> FineData:
    """Construct the coarse Euler orbit, fine vertex word, and mark positions.

    This is the explicit translation of `AACFineClock.numeric_fine_euler`
    with the repeated anti-L turns after flipping column 0 in rows < B-1

    (`AACInduction.turnsAfter hK t (B-1)`).
    """
    K, A, B, L, b, z = (
        params.K, params.A, params.B, params.L, params.b, params.z
    )
    turns0 = _turns_table(K, L, b)

    def turn(i: int, j: int) -> bool:
        v = turns0[i]
        if i == 0 and j < B - 1:
            v ^= 1
        return bool(v)

    # transition orbit from (0, 0, Port.up=0)
    i = j = p = 0
    orbit = array("I" if 4 * K * B <= 0xFFFFFFFF else "Q")
    target_len = 2 * K * B
    while True:
        state = ((i * B + j) << 2) | p
        orbit.append(state)
        t = turns0[i]
        if i == 0 and j < B - 1:
            t ^= 1
        # pair(t, p)
        q = (p ^ 1) if t == 0 else (p ^ 3)
        if q == 0:      # up: (i+1, j, down=2)
            i += 1
            if i == K:
                i = 0
            p = 2
        elif q == 1:    # right: (i, j+1, left=3)
            j += 1
            if j == B:
                j = 0
            p = 3
        elif q == 2:    # down: (i-1, j, up=0)
            i -= 1
            if i < 0:
                i = K - 1
            p = 0
        else:           # left: (i, j-1, right=1)
            j -= 1
            if j < 0:
                j = B - 1
            p = 1
        if i == 0 and j == 0 and p == 0:
            break
        if len(orbit) > 4 * K * B:
            raise AssertionError("coarse transition orbit did not close")
    if len(orbit) != target_len:
        raise AssertionError(
            ("coarse orbit length", len(orbit), target_len, "seed=(0,0,up)")
        )

    E = params.E
    xs = array(_array_code(params.dimG), [0]) * E
    js = array(_array_code(max(1, params.dimH)), [0]) * E
    mark_pos: List[int] = []
    pos = 0

    # Local variables for speed.
    turn_row = turns0
    Bm1 = B - 1
    Am1 = A - 1
    for st in orbit:
        cell = st >> 2
        p_in = st & 3
        i = cell // B
        j = cell - i * B
        t = turn_row[i]
        if i == 0 and j < Bm1:
            t ^= 1
        q = (p_in ^ 1) if t == 0 else (p_in ^ 3)
        if q == 0:  # up, weight A
            base_x = A * i
            in_row = (i == 0 and j < Bm1)
            next_i = i + 1
            if next_i == K:
                next_i = 0
            t_next = turn_row[next_i]
            if next_i == 0 and j < Bm1:
                t_next ^= 1
            agree = (t == t_next)
            for kk in range(A):
                xs[pos] = base_x + kk
                js[pos] = j
                if kk == z and agree:
                    mark_pos.append(pos)
                pos += 1
        elif q == 2:  # down, weight A
            pred_i = i - 1 if i > 0 else K - 1
            t_pred = turn_row[pred_i]
            if pred_i == 0 and j < Bm1:
                t_pred ^= 1
            agree = (t_pred == t)
            # kk=0 is the grid point at column i
            xs[pos] = A * i
            js[pos] = j
            if z == 0 and agree:   # never for z>=1, kept for clarity
                mark_pos.append(pos)
            pos += 1
            pred_base = A * pred_i
            for kk in range(1, A):
                d = A - kk
                xs[pos] = pred_base + d
                js[pos] = j
                if d == z and agree:
                    mark_pos.append(pos)
                pos += 1
        else:  # right or left: weight 1, grid point
            xs[pos] = A * i
            js[pos] = j
            pos += 1
    if pos != E:
        raise AssertionError(("fine length mismatch", pos, E))
    q = params.q
    if len(mark_pos) != q:
        raise AssertionError(("mark count mismatch", len(mark_pos), q))
    if not mark_pos:
        raise AssertionError("no marks")
    first = mark_pos[0]
    mark_cut = [t - first for t in mark_pos]
    gaps = [
        (mark_cut[j + 1] if j + 1 < q else E) - mark_cut[j]
        for j in range(q)
    ]
    if sum(gaps) != E:
        raise AssertionError("gap partition arithmetic")
    return FineData(
        params=params, xs=xs, js=js, mark_pos=mark_pos,
        first=first, mark_cut=mark_cut, gaps=gaps, turns0=turns0,
    )


# ---------------------------------------------------------------------------
# 3. Source / profile / upper-square clocks on G = Q_{2mP}
# ---------------------------------------------------------------------------


class RawGClock:
    """Raw (unoriented) profile+upper-square clock for one base factor f.

    The source address bits are the first k bits of `address` but only their
    tuple is needed here; the code-specific parts are supplied to the methods.
    """

    def __init__(self, params: NonMersenneParams, f: int):
        self.p = params
        self.f = f
        base_cycles = hamilton_cycles(params.e)
        if len(base_cycles) != params.m:
            raise AssertionError("hamilton_cycles returned wrong factor count")
        self.base_cycle = list(base_cycles[f])
        n0 = len(self.base_cycle)
        if n0 != (1 << params.e):
            raise AssertionError("base cycle length")
        self.base_pos = [0] * n0
        for idx, v in enumerate(self.base_cycle):
            self.base_pos[v] = idx
        self.Nsrc = 1 << params.dim_source
        self.M = self.Nsrc * self.Nsrc  # profile clock length = 2^dimD
        self._prefix_cache: dict[Tuple[int, ...], Tuple[List[int], List[int]]] = {}
        self._profile_cache: dict[Tuple[Tuple[int, ...], int], Tuple[List[int], List[int]]] = {}

    # -- lower prefix squarings (k = R-2 levels) ---------------------------
    def _prefix_arrays(self, bits: Tuple[int, ...]) -> Tuple[List[int], List[int]]:
        got = self._prefix_cache.get(bits)
        if got is not None:
            return got
        p = self.p
        if len(bits) != p.k:
            raise ValueError(("source bits length", len(bits), p.k))
        cur_cyc = self.base_cycle
        cur_pos = self.base_pos
        cur_dim = p.e
        for bit in bits:
            L = len(cur_cyc)
            mask = L - 1
            new_cyc = [0] * (L * L)
            new_pos = [0] * (L * L)
            if bit == 0:
                for t in range(L * L):
                    i, j = divmod(t, L)
                    new_cyc[t] = cur_cyc[i] | (cur_cyc[(i - j) % L] << cur_dim)
                for x in range(L * L):
                    p1 = cur_pos[x & mask]
                    p2 = cur_pos[x >> cur_dim]
                    new_pos[x] = L * p1 + ((p1 - p2) % L)
            else:
                for t in range(L * L):
                    i, j = divmod(t, L)
                    new_cyc[t] = cur_cyc[(j - i) % L] | (
                        cur_cyc[(-i) % L] << cur_dim
                    )
                for x in range(L * L):
                    p1 = cur_pos[x & mask]
                    p2 = cur_pos[x >> cur_dim]
                    new_pos[x] = L * ((-p2) % L) + ((p1 - p2) % L)
            cur_cyc, cur_pos = new_cyc, new_pos
            cur_dim *= 2
        if len(cur_cyc) != self.Nsrc:
            raise AssertionError("prefix array length")
        self._prefix_cache[bits] = (cur_cyc, cur_pos)
        return cur_cyc, cur_pos

    # -- profile selector S -------------------------------------------------
    def _selector_card(self, color: int) -> int:
        p = self.p
        if p.a == 1:
            card_s = 1
        else:
            card_s = p.A // 2 + 1
        return card_s if color == 0 else self.Nsrc - card_s

    def _selector_prefix(self, h: int, color: int) -> int:
        p = self.p
        if p.a == 1:
            # S = {0}
            pc = 1 if h > 0 else 0
        else:
            u = p.A // 2
            pc = min(h, u) + (1 if p.A < h else 0)
        return pc if color == 0 else h - pc

    def _profile_arrays(
        self, bits: Tuple[int, ...], color: int
    ) -> Tuple[List[int], List[int]]:
        key = (bits, color)
        got = self._profile_cache.get(key)
        if got is not None:
            return got
        p = self.p
        pref_cyc, _ = self._prefix_arrays(bits)
        N = self.Nsrc
        M = self.M
        card = self._selector_card(color)
        cyc = [0] * M
        pos = [0] * M
        if p.a == 1:
            for t in range(M):
                a1, a2 = divmod(t, N)
                pr = 1 if a2 > 0 else 0
                if color:
                    pr = a2 - pr
                x = (a1 * card + pr) % N
                y = (a2 - x) % N
                D = pref_cyc[x] | (pref_cyc[y] << p.dim_source)
                cyc[t] = D
                pos[D] = t
        else:
            u = p.A // 2
            A = p.A
            for t in range(M):
                a1, a2 = divmod(t, N)
                pc = min(a2, u) + (1 if A < a2 else 0)
                pr = a2 - pc if color else pc
                x = (a1 * card + pr) % N
                y = (a2 - x) % N
                D = pref_cyc[x] | (pref_cyc[y] << p.dim_source)
                cyc[t] = D
                pos[D] = t
        self._profile_cache[key] = (cyc, pos)
        return cyc, pos

    def profile_cycle(self, t: int, color: int, bits: Tuple[int, ...]) -> int:
        cyc, _ = self._profile_arrays(bits, color)
        return cyc[t]

    def profile_pos(self, D: int, color: int, bits: Tuple[int, ...]) -> int:
        _, pos = self._profile_arrays(bits, color)
        return pos[D]

    # -- raw upper square clock (length NG) --------------------------------
    def raw_cycle(
        self, t: int, bits: Tuple[int, ...], eps: int, up: int
    ) -> int:
        p = self.p
        cyc, _ = self._profile_arrays(bits, eps)
        M = self.M
        i, j = divmod(t, M)
        if up == 0:
            c1 = cyc[i]
            c2 = cyc[(i - j) % M]
        else:
            c1 = cyc[(j - i) % M]
            c2 = cyc[(-i) % M]
        return c1 | (c2 << p.dimD)

    def raw_pos(
        self, g: int, bits: Tuple[int, ...], eps: int, up: int
    ) -> int:
        p = self.p
        _, pos = self._profile_arrays(bits, eps)
        M = self.M
        mask = M - 1
        D1 = g & mask
        D2 = g >> p.dimD
        p1 = pos[D1]
        p2 = pos[D2]
        if up == 0:
            return M * p1 + ((p1 - p2) % M)
        return M * ((-p2) % M) + ((p1 - p2) % M)


def decode_code(params: NonMersenneParams, code: int) -> Tuple[int, Tuple[int, ...], int, int]:
    """Decode a full R-bit code.

    Returns ``(eps, source_bits, upper_bit, code_false)`` where source_bits is
    the tuple of the first k address bits.  The address bits live at code
    positions p(i)=i for i<a and p(i)=i+1 for i>=a; bit a is the profile twin.
    """
    p = params
    if not (0 <= code < p.P):
        raise ValueError(("code out of range", code))
    eps = (code >> p.a) & 1
    addr = [
        (code >> (i if i < p.a else i + 1)) & 1
        for i in range(p.R - 1)
    ]
    source_bits = tuple(addr[: p.k])
    upper_bit = addr[p.k]
    code_false = code - eps * p.A
    return eps, source_bits, upper_bit, code_false


class OrientedGFactor:
    """One oriented source factor clock on G = Q_{2mP}."""

    def __init__(self, params: NonMersenneParams, raw: RawGClock, code: int):
        p = params
        self.p = params
        self.raw = raw
        self.code = code
        self.eps, self.bits, self.up, self.code_false = decode_code(params, code)
        self._select_endpoint()
        self.NG = p.NG
        if self.eps:
            self.start = (self.ept - p.z) % self.NG
        else:
            self.start = (self.epf + p.z) % self.NG
        self._cycle: Optional[Sequence[int]] = None
        self._gpos: Optional[Sequence[int]] = None

    def _select_endpoint(self) -> None:
        p = self.p
        raw = self.raw
        bits = self.bits
        up = self.up
        c0 = self.code_false
        P = p.P
        A = p.A
        M = raw.M
        # The profile arcs at observation indices i=0..A in both twin clocks.
        pf = [raw.profile_cycle(i, 0, bits) for i in range(A + 1)]
        pt = [raw.profile_cycle(i, 1, bits) for i in range(A + 1)]
        if up == 0:
            target = (A + c0) % P
        else:
            target = (-c0) % P
        chosen = None
        for q in range(3):
            tw0 = P * q + target
            if tw0 >= M:
                raise AssertionError("phase fiber candidate exceeds parent length")
            w = raw.profile_cycle(tw0, 0, bits)
            if w not in pf and w not in pt:
                chosen = (tw0, w)
                break
        if chosen is None:
            raise AssertionError("no avoiding phase-fiber candidate")
        tw0, w = chosen
        tw1 = raw.profile_pos(w, 1, bits)
        if tw1 % P != target:
            raise AssertionError(("twin phase mismatch at parent", tw1, target, P))
        if up == 0:
            epf = M * tw0 + ((tw0 - A) % M)
            ept = M * tw1 + (tw1 % M)
        else:
            epf = M * ((-tw0) % M) + ((-tw0) % M)
            ept = M * ((-tw1) % M) + ((A - tw1) % M)
        if epf % P != c0:
            raise AssertionError(("false endpoint phase", epf % P, c0))
        true_code = c0 + A
        if ept % P != true_code % P:
            raise AssertionError(("true endpoint phase", ept % P, true_code % P))
        self.w = w
        self.tw0 = tw0
        self.tw1 = tw1
        self.epf = epf
        self.ept = ept
        self.pf = pf
        self.pt = pt

    def oriented_cycle_at(self, t: int) -> int:
        p = self.p
        if self.eps:
            r = (self.start + t) % self.NG
        else:
            r = (self.start - t) % self.NG
        return self.raw.raw_cycle(r, self.bits, self.eps, self.up)

    def raw_position(self, g: int) -> int:
        return self.raw.raw_pos(g, self.bits, self.eps, self.up)

    def oriented_position(self, g: int) -> int:
        r = self.raw_position(g)
        if self.eps:
            return (r - self.start) % self.NG
        return (self.start - r) % self.NG

    def cycle_array(self) -> Sequence[int]:
        p = self.p
        if self._cycle is not None:
            return self._cycle
        if p.NG > _MAX_G_ARRAY:
            raise MemoryError(
                f"G-cycle of length 2^{p.dimG} is too large to materialise; "
                "the full explicit path output has the same impractical size"
            )
        dtype = _array_code(p.dimG)
        arr = array(dtype, [0]) * p.NG
        rc = self.raw.raw_cycle
        bits, eps, up = self.bits, self.eps, self.up
        NG = p.NG
        start = self.start
        if eps:
            for t in range(NG):
                arr[t] = rc((start + t) % NG, bits, eps, up)
        else:
            for t in range(NG):
                arr[t] = rc((start - t) % NG, bits, eps, up)
        self._cycle = arr
        return arr

    def position_array(self) -> Sequence[int]:
        """Inverse of `cycle_array`: physical G vertex -> oriented position."""
        if self._gpos is not None:
            return self._gpos
        cyc = self.cycle_array()
        p = self.p
        if p.NG > _MAX_G_ARRAY:
            raise MemoryError("G position array too large")
        pos = array(_array_code(p.dimG), [0]) * p.NG
        for t, g in enumerate(cyc):
            pos[g] = t
        self._gpos = pos
        return pos

    def oriented_position_fast(self, g: int) -> int:
        if self._gpos is not None:
            return self._gpos[g]
        return self.oriented_position(g)


# ---------------------------------------------------------------------------
# 4. H and J Hamiltonian factors (normalised / paired to the physical zero)
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def _cached_hamilton(dim: int) -> Tuple[Tuple[int, ...], ...]:
    return tuple(tuple(c) for c in hamilton_cycles(dim))


def normalized_h_factors(dim_h: int) -> List[List[int]]:
    """H factors rotated so that every factor ends at physical vertex 0."""
    cycles = _cached_hamilton(dim_h)
    out: List[List[int]] = []
    for cyc in cycles:
        N = len(cyc)
        p0 = cyc.index(0)
        # start = successor(position 0); last vertex is then 0
        out.append([cyc[(p0 + 1 + t) % N] for t in range(N)])
    return out


class JLayerCycle:
    """Paired-layers CycleData for one Hamilton factor of J = Q_{2mb}.

    Mirrors `CubeCycle.pairedCube`: rotate the cycle so physical vertex 0 is at
    index 0, then use index(t,b) = 2*t+b.  Parity of physical vertices equals
    the index parity.
    """

    __slots__ = ("N", "r", "R", "v2q", "permA", "permB")

    def __init__(self, cycle: Sequence[int]):
        N = len(cycle)
        self.N = N
        self.r = N // 2
        p0 = cycle.index(0)
        R = [cycle[(p0 + t) % N] for t in range(N)]
        v2q = [0] * N
        for q, v in enumerate(R):
            v2q[v] = q
        permA = [0] * N
        permB = [0] * N
        for v in range(N):
            q = v2q[v]
            permA[v] = R[q ^ 1]
            q2 = (q - 1) % N if (q & 1) == 0 else (q + 1) % N
            permB[v] = R[q2]
        self.R = R
        self.v2q = v2q
        self.permA = permA
        self.permB = permB

    def vertex(self, t: int, b: int) -> int:
        return self.R[2 * t + (1 if b else 0)]

    def coordinate(self, x: int) -> Tuple[int, int]:
        q = self.v2q[x]
        return q // 2, q & 1


def build_j_layers(params: NonMersenneParams) -> List[JLayerCycle]:
    cycles = _cached_hamilton(params.dimJ)
    if len(cycles) != params.m * params.b:
        raise AssertionError("J Hamilton decomposition count")
    return [JLayerCycle(c) for c in cycles]


# ---------------------------------------------------------------------------
# 5. Mark words, noncrossing stack matching, and Hall edge coloring
# ---------------------------------------------------------------------------


def stack_noncrossing_matching(parities: Sequence[int]) -> Tuple[List[Tuple[int, int]], int]:
    """Noncrossing perfect matching of balanced opposite-parity positions.

    Uses the canonical stack reduction; returns the list of pairs (a<b) and
    the partner `mate0` of occurrence 0.
    """
    st: List[int] = []
    pairs: List[Tuple[int, int]] = []
    mate0 = -1
    for idx, pv in enumerate(parities):
        if pv not in (0, 1):
            raise ValueError("parity must be 0 or 1")
        if st and parities[st[-1]] != pv:
            a = st.pop()
            pairs.append((a, idx))
            if a == 0:
                mate0 = idx
        else:
            st.append(idx)
    if st:
        raise AssertionError(("unbalanced mark word", len(parities), len(st)))
    if not pairs:
        raise AssertionError("empty matching")
    if mate0 < 0:
        raise AssertionError("occurrence 0 was not matched")
    pairs.sort()
    return pairs, mate0


def _hopcroft_karp_perfect(
    n_left: int,
    n_right: int,
    adj: List[List[int]],
    edge_left: List[int],
    edge_right: List[int],
    alive: bytearray,
) -> List[int]:
    """Return a perfect matching as a list of matched edge ids for all left."""
    matchL = [-1] * n_left
    matchR = [-1] * n_right
    inf = 1 << 60

    import sys

    old_limit = sys.getrecursionlimit()
    need = max(old_limit, 4 * n_left + 1000)
    if need > old_limit:
        sys.setrecursionlimit(need)

    def bfs() -> List[int]:
        dist = [-1] * n_left
        dq = deque()
        for l in range(n_left):
            if matchL[l] == -1:
                dist[l] = 0
                dq.append(l)
        found = False
        while dq:
            l = dq.popleft()
            dl = dist[l]
            for eid in adj[l]:
                if not alive[eid]:
                    continue
                r = edge_right[eid]
                me = matchR[r]
                if me == -1:
                    found = True
                else:
                    l2 = edge_left[me]
                    if dist[l2] == -1:
                        dist[l2] = dl + 1
                        dq.append(l2)
        return dist if found else []

    sys.setrecursionlimit(need)

    def dfs(l: int, dist: List[int]) -> bool:
        for eid in adj[l]:
            if not alive[eid]:
                continue
            r = edge_right[eid]
            me = matchR[r]
            if me == -1 or (
                dist[edge_left[me]] == dist[l] + 1 and dfs(edge_left[me], dist)
            ):
                matchL[l] = eid
                matchR[r] = eid
                return True
        dist[l] = -1
        return False

    matching_size = 0
    while True:
        dist = bfs()
        if not dist:
            break
        augmented = 0
        for l in range(n_left):
            if matchL[l] == -1 and dfs(l, dist):
                augmented += 1
        if augmented == 0:
            break
        matching_size += augmented
    if matching_size != n_left:
        raise AssertionError(
            ("no perfect matching", matching_size, n_left, n_right)
        )
    return matchL


def color_regular_bipartite_chords(
    chords: Sequence[Tuple[int, int]], b: int
) -> List[int]:
    """Edge-color a b-regular bipartite multigraph given by chord endpoints.

    Each chord is a pair of physical vertices of opposite physical parity.
    Returns a color in 0..b-1 for each chord so that incident chords at every
    vertex have pairwise distinct colors.
    """
    if b < 1:
        raise ValueError("b must be positive")
    if b == 1:
        return [0] * len(chords)
    left_id: dict[int, int] = {}
    right_id: dict[int, int] = {}
    edge_left: List[int] = []
    edge_right: List[int] = []
    for Y1, Y2 in chords:
        p1 = Y1.bit_count() & 1
        p2 = Y2.bit_count() & 1
        if p1 == p2:
            raise AssertionError("chord endpoints must have opposite parity")
        if p1 == 0:
            Yl, Yr = Y1, Y2
        else:
            Yl, Yr = Y2, Y1
        l = left_id.get(Yl)
        if l is None:
            l = len(left_id)
            left_id[Yl] = l
        r = right_id.get(Yr)
        if r is None:
            r = len(right_id)
            right_id[Yr] = r
        edge_left.append(l)
        edge_right.append(r)
    nl = len(left_id)
    nr = len(right_id)
    if nl != nr:
        raise AssertionError(("unequal sides", nl, nr))
    m = len(chords)
    if m != b * nl:
        raise AssertionError(("edge count is not b*|left|", m, b, nl))
    adj: List[List[int]] = [[] for _ in range(nl)]
    for eid, l in enumerate(edge_left):
        adj[l].append(eid)
    # Verify degree b at every vertex.
    deg_l = [len(a) for a in adj]
    if any(d != b for d in deg_l):
        raise AssertionError("left degree is not b")
    deg_r = [0] * nr
    for r in edge_right:
        deg_r[r] += 1
    if any(d != b for d in deg_r):
        raise AssertionError("right degree is not b")
    alive = bytearray([1]) * m
    colors = [-1] * m
    for k in range(b):
        # compact remaining adjacency for currently alive edges
        cur_adj: List[List[int]] = [
            [eid for eid in adj[l] if alive[eid]] for l in range(nl)
        ]
        matchL = _hopcroft_karp_perfect(
            nl, nr, cur_adj, edge_left, edge_right, alive
        )
        for eid in matchL:
            if eid < 0 or not alive[eid]:
                raise AssertionError("invalid matching edge")
            alive[eid] = 0
            colors[eid] = k
    if any(alive):
        raise AssertionError("uncolored chords remain")
    return colors


# ---------------------------------------------------------------------------
# 6. Folded cycles and fork opening
# ---------------------------------------------------------------------------


def fold_cycle(
    mark_cut: Sequence[int],
    gaps: Sequence[int],
    baseY_cut: Sequence[int],
    labels: Sequence[int],
    active_close: int,
    jlayers: Sequence[JLayerCycle],
    color: int,
    rJ: int,
    dimY: int,
    dtype: str,
) -> array:
    """Generate one of the two folded cycles for a single source factor.

    Sequence order is the numeric order of `AACFoldClock.numeric`: for each J
    half-index t and each chronological mark j, emit the arrival vertex
    followed by the `gap j` departure vertices k=0..gapLength_j-1.  The
    arrival vertex has base = mark_cut[j] and J = prefixApply(word,j)(start);
    departure vertices all have the same base indices mark_cut[j]+k and the
    same J = choose_layer_j(...) applied to that arrival J.
    """
    q = len(mark_cut)
    out = array(dtype)
    append = out.append
    active_layer = jlayers[labels[0]]
    # Precompute the matching involution used at each mark for this color.
    perm_choice: List[Sequence[int]] = [None] * q  # type: ignore[list-item]
    for j in range(q):
        layer = jlayers[labels[j]]
        sel = (j == active_close) ^ bool(color)
        perm_choice[j] = layer.permB if sel else layer.permA
    mark_cut_l = mark_cut
    gaps_l = gaps
    base_l = baseY_cut
    for t in range(rJ):
        Jcur = active_layer.vertex(t, color)
        for j in range(q):
            tb = mark_cut_l[j]
            gl = gaps_l[j]
            append(base_l[tb] | (Jcur << dimY))
            Jcur = perm_choice[j][Jcur]
            tag = Jcur << dimY
            end = tb + gl
            for idx in range(tb, end):
                append(base_l[idx] | tag)
    return out


def _opened_path(
    cycle: Sequence[int],
    idx: int,
    direction: int,
    external: int,
    dtype: str,
) -> array:
    """ForkPair.vertices: [external] + cycle[0], cycle[L-1], ..., cycle[1]."""
    L = len(cycle)
    out = array(dtype)
    append = out.append
    append(external)
    append(cycle[idx])
    pos = idx
    if direction == 1:
        # oriented cycle C_arr[k] = cycle[idx + k]; reverse gives idx-1,...
        for _ in range(L - 1):
            pos = pos - 1 if pos > 0 else L - 1
            append(cycle[pos])
    else:
        # oriented cycle C_arr[k] = cycle[idx - k]; reverse gives idx+1,...
        for _ in range(L - 1):
            pos = pos + 1
            if pos == L:
                pos = 0
            append(cycle[pos])
    return out


def fork_open_cycles(
    C: Sequence[int],
    D: Sequence[int],
    u: int,
    maskY: int,
    dtype: str,
    isolated: bool,
    internal_pred: Optional[Callable[[int], bool]] = None,
) -> Tuple[array, array]:
    """Open two cycles that meet at u using the two exclusive neighbors.

    For buffered (A>=4) folds, u is a mark vertex with one J-direction and one
    base-direction neighbor in each cycle; the base-direction neighbor is the
    exclusive one.  For isolated (A=2) folds, u is an unmarked grid occurrence
    and one of its two base neighbors is the internal offset-1 vertex; the
    predicate `internal_pred` identifies it.
    """
    L = len(C)
    if len(D) != L:
        raise AssertionError("cycle length mismatch")
    uY = u & maskY

    def neighbours(X: Sequence[int], idx: int) -> Tuple[int, int]:
        return X[idx - 1 if idx > 0 else L - 1], X[idx + 1 if idx + 1 < L else 0]

    idxC = C.index(u)
    idxD = D.index(u)
    cprev, cnext = neighbours(C, idxC)
    dprev, dnext = neighbours(D, idxD)

    if isolated:
        if internal_pred is None:
            raise ValueError("internal predicate required for isolated fork")
        c_cands = [
            v for v in (cnext, cprev)
            if (v & maskY) != uY and internal_pred(v)
        ]
        d_cands = [
            v for v in (dnext, dprev)
            if (v & maskY) != uY and internal_pred(v)
        ]
        if len(c_cands) != 1 or len(d_cands) != 1:
            raise AssertionError(
                ("isolated neighbor selection", len(c_cands), len(d_cands), u)
            )
        v = c_cands[0]
        w = d_cands[0]
        dirC = 1 if v == cnext else -1
        dirD = 1 if w == dnext else -1
    else:
        # Buffered mark: one neighbour shares the base vertex (the J edge).
        c_cands = [v for v in (cnext, cprev) if (v & maskY) != uY]
        d_cands = [v for v in (dnext, dprev) if (v & maskY) != uY]
        if len(c_cands) != 1 or len(d_cands) != 1:
            raise AssertionError(
                ("buffered neighbor selection", len(c_cands), len(d_cands), u)
            )
        v = c_cands[0]
        w = d_cands[0]
        dirC = 1 if v == cnext else -1
        dirD = 1 if w == dnext else -1
    if v == w:
        raise AssertionError("exclusive fork neighbours coincide")
    # path_false = opened(C, external=w); path_true = opened(D, external=v)
    path_false = _opened_path(C, idxC, dirC, w, dtype)
    path_true = _opened_path(D, idxD, dirD, v, dtype)
    return path_false, path_true


# ---------------------------------------------------------------------------
# 7. Assembly of all factors
# ---------------------------------------------------------------------------


_DEFAULT_MAX_PATH_ELEMENTS = 1 << 27


def iter_nonmersenne_paths(
    n: int, d: int, as_array: bool = True,
    *, max_path_elements: Optional[int] = None,
) -> Iterator[Sequence[int]]:
    """Yield the 2*m*P explicit paths of the non-Mersenne construction.

    With ``as_array=True`` each path is an `array('I'/'Q')`; with
    ``as_array=False`` each is converted to a Python list.  Only the compact
    schedule of one base-factor group and one pair of cycles is held at a time.

    A default per-path element guard (2^27) rejects astronomically large
    parameters before allocating the fine schedule arrays.  Override only with
    enough available memory.
    """
    params = extract_params(n, d)
    p = params
    limit = _DEFAULT_MAX_PATH_ELEMENTS if max_path_elements is None else max_path_elements
    if p.path_length + 1 > limit:
        raise MemoryError(
            f"non-Mersenne path length {p.path_length} exceeds the explicit "
            f"element limit {limit}; pass max_path_elements only if enough "
            "memory is available."
        )
    fine = build_fine_data(p)
    mark_cut = fine.mark_cut
    gaps = fine.gaps
    mark_pos = fine.mark_pos
    xs = fine.xs
    js = fine.js
    dtypeG = _array_code(p.dimG)
    dtypeY = _array_code(p.dimY)
    dtypePath = _array_code(p.n)
    dimY = p.dimY
    maskG = (1 << p.dimG) - 1
    maskY = (1 << dimY) - 1

    # H and J factors are global.
    h_factors = normalized_h_factors(p.dimH)
    if len(h_factors) != p.m * p.L:
        raise AssertionError("H factor count")
    j_layers = build_j_layers(p)

    # Cache raw clocks and oriented factors per base group.
    for f in range(p.m):
        raw = RawGClock(p, f)
        gf_list: List[OrientedGFactor] = []
        hcycles: List[Sequence[int]] = []
        mark_words: List[array] = []
        for code in range(p.P):
            gf = OrientedGFactor(p, raw, code)
            gf_list.append(gf)
            eps = gf.eps
            high = code >> (p.a + 1)
            hidx = p.L * f + (p.L // 2) * eps + high
            if not (0 <= hidx < len(h_factors)):
                raise AssertionError(("H factor index", hidx))
            hcyc = h_factors[hidx]
            hcycles.append(hcyc)
            Gc = gf.cycle_array()
            # mark word physical Y vertices
            mw = array(dtypeY, [0]) * p.q
            for j, orig in enumerate(mark_pos):
                mw[j] = Gc[xs[orig]] | (hcyc[js[orig]] << p.dimG)
            mark_words.append(mw)

        # Build chord matching and label arrays for this f-group.
        labels_per_word: List[List[int]] = []
        active_close_per_word: List[int] = []
        if p.b == 1:
            for wi in range(p.P):
                mw = mark_words[wi]
                par = [v.bit_count() & 1 for v in mw]
                pairs, mate0 = stack_noncrossing_matching(par)
                # labels are constant global label f for this group
                labels_per_word.append([f] * p.q)
                active_close_per_word.append(mate0)
        else:
            word_pairs: List[List[Tuple[int, int, int]]] = []
            chords: List[Tuple[int, int]] = []
            for wi in range(p.P):
                mw = mark_words[wi]
                par = [v.bit_count() & 1 for v in mw]
                pairs, mate0 = stack_noncrossing_matching(par)
                active_close_per_word.append(mate0)
                wp = []
                for a, b in pairs:
                    eid = len(chords)
                    chords.append((mw[a], mw[b]))
                    wp.append((a, b, eid))
                word_pairs.append(wp)
            local_colors = color_regular_bipartite_chords(chords, p.b)
            for wi in range(p.P):
                lab = [-1] * p.q
                for a, b, eid in word_pairs[wi]:
                    col = f * p.b + local_colors[eid]
                    lab[a] = col
                    lab[b] = col
                if any(x < 0 for x in lab):
                    raise AssertionError("unfilled label occurrence")
                labels_per_word.append(lab)
            # free mark words as soon as labels are built? folding needs baseY only
        # Fold each factor in this group and open the fork.
        for code in range(p.P):
            gf = gf_list[code]
            hcyc = hcycles[code]
            Gc = gf.cycle_array()
            # baseY for every cut index
            E = p.E
            baseY = array(dtypeY, [0]) * E
            first = fine.first
            for cut in range(E):
                orig = cut + first
                if orig >= E:
                    orig -= E
                baseY[cut] = Gc[xs[orig]] | (hcyc[js[orig]] << p.dimG)
            labels = labels_per_word[code]
            active_close = active_close_per_word[code]
            C = fold_cycle(
                mark_cut, gaps, baseY, labels, active_close,
                j_layers, 0, p.rJ, dimY, dtypePath,
            )
            D = fold_cycle(
                mark_cut, gaps, baseY, labels, active_close,
                j_layers, 1, p.rJ, dimY, dtypePath,
            )
            if len(C) != p.path_length or len(D) != p.path_length:
                raise AssertionError("folded cycle length mismatch")
            # Fork vertex u = (Y_u, J=0).
            if p.isolated:
                i0 = p.b + 1
                # physical Y of grid (column i0, last H row B-1)
                Y_u = Gc[p.A * i0] | (hcyc[p.B - 1] << p.dimG)
                # internal offset-1 predicate uses oriented G position mod A ==1
                def internal_pred(v: int) -> bool:
                    g = v & maskG
                    return (gf.oriented_position_fast(g) % p.A) == 1
                paths = fork_open_cycles(
                    C, D, Y_u, maskY, dtypePath, True, internal_pred
                )
            else:
                # second mark in the cut word (chronological mark ordinal 1)
                Y_u = baseY[mark_cut[1]]
                paths = fork_open_cycles(
                    C, D, Y_u, maskY, dtypePath, False, None
                )
            for path in paths:
                if len(path) != p.path_length + 1:
                    raise AssertionError("opened path length mismatch")
                yield path if as_array else list(path)
        # end factor loop
        # release group arrays before next f
        del gf_list, hcycles, mark_words, labels_per_word, active_close_per_word


def nonmersenne_max_paths(n: int, d: int) -> List[List[int]]:
    """Return explicit paths of maximal length M_d partitioning E(Q_n).

    Requires the non-Mersenne higher-weight branch described in the module
    docstring.  For large parameters prefer `iter_nonmersenne_paths` to avoid
    holding all paths in memory simultaneously.
    """
    return [list(path) for path in iter_nonmersenne_paths(n, d, as_array=True)]


# ---------------------------------------------------------------------------
# Command-line partial / streaming check
# ---------------------------------------------------------------------------


def _main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    import time

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n", type=int)
    ap.add_argument("d", type=int)
    ap.add_argument(
        "--limit", type=int, default=0,
        help="only build/yield this many paths (0 = all)",
    )
    ap.add_argument(
        "--check", action="store_true",
        help="verify yielded paths are simple with cube edges (no edge-uniqueness check)",
    )
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    p = extract_params(args.n, args.d)
    print(
        f"n={p.n} d={p.d} m={p.m} P={p.P} L={p.L} A={p.A} b={p.b} "
        f"length={p.path_length} paths={p.num_paths}"
    )
    count = 0
    for path in iter_nonmersenne_paths(args.n, args.d, as_array=True):
        count += 1
        if args.check:
            if len(path) != p.path_length + 1:
                raise AssertionError(("length", count, len(path)))
            if len(set(path)) != len(path):
                raise AssertionError(("not simple", count))
            for a, b in zip(path, path[1:]):
                x = a ^ b
                if not (x and (x & (x - 1)) == 0):
                    raise AssertionError(("non-edge", count, a, b))
        if count <= 3 or count % max(1, p.num_paths // 8) == 0:
            print(f"  path {count}/{p.num_paths} ok ({time.perf_counter()-t0:.2f}s)")
        if args.limit and count >= args.limit:
            break
    print(f"done: {count} paths in {time.perf_counter()-t0:.2f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
