"""Mersenne odd-part construction (proof exposition section 6).

This module implements the Mersenne branch ``d = 2^(r+1) - 1`` (``r >= 2``) of
the uniform even-hypercube path decomposition.  The tested, fully materialised
case is the boundary ``d = 7`` with ``n = 14`` (``m = 1``); it produces the
8 simple paths of length ``M_7 = 7 * 2^11 = 14336`` whose edges partition
``E(Q_14)``.

Public API
----------
``iter_mersenne_paths(n, d, as_array=True) -> Iterator[Sequence[int]]``
    Streaming generator yielding the maximal Mersenne paths one at a time.

``mersenne_max_paths(n, d) -> list[list[int]]``
    Eager wrapper returning all paths as lists of Python ints.

The streaming pipeline uniformly implements the d=7 boundary for all m>=1,
the d=15 boundary for all m>=1, and the general Mersenne branch r>=4
(source depth K, profile twins, h upper lifts, Mersenne codes, H/J
association, long turn word, AAC/marks, noncrossing/Hall labeling, folding
and fork).  Explicit path lists are astronomically large for d=15 (n>=30) and
general r>=4 (n>=62); the generator guards against accidental huge
allocations by default (``max_path_elements`` can override this).

The implementation follows the Lean sources:

* ``QuarterProfileOrigins.lean`` / ``QuarterPhysicalIncidence.lean`` /
  ``QuarterSourceOrigins.lean``: the four shifted-profile cycles on
  ``G = Q_{8m}`` for d=7, their common cyclic position modulo 4 and oriented
  clocks.
* ``SquareLift.lean`` / ``HamiltonSquare.lean`` / ``Profile.lean`` /
  ``ProfileLift.lean``: Ringel squarings and singleton-phase profile tours.
* ``QuarterPatternGeometry.lean`` / ``AACTransition.lean`` /
  ``AACFineClock.lean``: the ``0011`` quarter turn pattern with the row-flip
  merge chain, the coarse transition orbit, and the fine Euler word.
* ``AACMarkIntervals.lean`` / ``AACFoldOrder.lean`` / ``AACFoldClock.lean`` /
  ``AACFoldEdgeLedger.lean``: marks as colour changes and the two folded
  output cycles per AAC.
* ``QuarterIsolatedPaths.lean`` / ``AACIsolatedOpening.lean`` /
  ``ForkTransfer.lean``: the isolated-turn fork that opens the two folded
  cycles into two simple paths of length ``M_d``.

For ``d = 15`` and general Mersenne ``r >= 4`` the full path lists are
astronomically large (minimum ``n = 30`` and ``n = 62`` respectively).  The
streaming generator implements the full assembly of those branches (including
the long turn word, Mersenne code/endpoint avoidance, H/J association,
noncrossing/Hall labeling, fold and fork), while the test suite verifies the
exact arithmetic/local components actually feasible at those scales (real
``G=Q_16`` factors for d=15, real lazy upper-lift endpoints and inverse
clocks for r=4,5,6, H/J layer factors, toy long-word traversals, etc.); see
``mersenne_notes.md`` for an honest account of what is and is not materialised
end-to-end.
"""
from __future__ import annotations

from array import array
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

from hamilton import hamilton_cycles
from nonmersenne import (
    _array_code,
    build_j_layers,
    color_regular_bipartite_chords,
    fold_cycle,
    normalized_h_factors,
    stack_noncrossing_matching,
)

__all__ = [
    "MersenneParams",
    "extract_mersenne_params",
    "iter_mersenne_paths",
    "mersenne_max_paths",
    "mersenne_parameters",
    "mersenne_code_layout",
    "mersenne_long_turn_word",
    "mersenne_long_disagreement_positions",
    "mersenne_unmarked_offsets",
    "mersenne_code",
    "d15_boundary_summary",
    "d15_local_g_layers",
    "MersenneRawClock",
    "MersenneFactor",
    "build_mersenne_fine",
]


# ---------------------------------------------------------------------------
# Small graph / cycle utilities
# ---------------------------------------------------------------------------

def _is_cube_edge(x: int, y: int) -> bool:
    d = x ^ y
    return d != 0 and (d & (d - 1)) == 0


def _parity(x: int) -> int:
    return x.bit_count() & 1


def _position_table(cycle: Sequence[int]) -> List[int]:
    pos = [0] * len(cycle)
    seen = [False] * len(cycle)
    for t, v in enumerate(cycle):
        if seen[v]:
            raise AssertionError(("cycle is not injective", t, v))
        seen[v] = True
        pos[v] = t
    return pos


def _square_choice(parent: Sequence[int], dim: int, choice: int) -> List[int]:
    """Ringel square tour of one Hamilton cycle on Q_dim.

    ``choice == 0`` is the column/plus tour ``I_+``; ``choice == 1`` is the
    row/minus tour ``I_-`` (HamiltonSquare.lean).  The first factor occupies
    the low ``dim`` bits and the second factor the high ``dim`` bits.
    """
    n = len(parent)
    if n != (1 << dim):
        raise ValueError(("parent cycle length does not match dimension", n, dim))
    out = [0] * (n * n)
    if choice == 0:
        for i in range(n):
            pv = parent[i]
            base = i * n
            # plusVertex(i,j) = (cycle i, cycle ((i-j) mod n))
            for k in range(n):
                out[base + k] = pv | (parent[(i - k) % n] << dim)
    else:
        # minusVertex(negate(i),j) = (cycle((j-i) mod n), cycle(-i mod n))
        for i in range(n):
            neg = (-i) % n
            high = parent[neg] << dim
            base = i * n
            for k in range(n):
                out[base + k] = parent[(neg + k) % n] | high
    return out


def _profile_cycle(
    source_cycle: Sequence[int], phase: int, epsilon: int, N: int
) -> Tuple[List[int], List[int]]:
    """Singleton-phase profile tour on G = (source cube)^2.

    ``source_cycle`` is a Hamilton cycle on a cube with N vertices; its square
    has N^2 vertices encoded as ``u1 + N*u2`` (CubeProduct.encode).  The profile
    selector is ``S = {phase}``; ``epsilon`` is the colour/twin bit, so the
    effective selector is ``S xor epsilon`` (Profile.lean / ProfileLift.lean).

    Returns ``(raw_cycle, raw_position)`` where ``raw_cycle[t]`` is the G
    vertex at profile clock position ``t`` and ``raw_position[g]`` its index.
    """
    if len(source_cycle) != N:
        raise ValueError("source cycle length mismatch")
    if not (0 <= phase < N):
        raise ValueError("phase out of range")
    col = [((h == phase) ^ bool(epsilon)) for h in range(N)]
    card = sum(1 for b in col if b)  # odd: 1 or N-1
    if card % 2 != 1:
        raise AssertionError("profile cardinality must be odd")
    prefix = [0] * (N + 1)
    for h in range(N):
        prefix[h + 1] = prefix[h] + (1 if col[h] else 0)
    total = N * N
    raw = [0] * total
    for t in range(total):
        a1, a2 = divmod(t, N)
        x = (a1 * card + prefix[a2]) % N
        y = (N - x + a2) % N
        raw[t] = source_cycle[x] + N * source_cycle[y]
    raw_pos = _position_table(raw)
    return raw, raw_pos


def _oriented_clock(
    raw_cycle: Sequence[int], raw_pos: Sequence[int], endpoint: int, epsilon: int
) -> Tuple[List[int], List[int]]:
    """Reorient a raw profile clock at the literal paired endpoint.

    Implements ``QuarterPhysicalIncidence.oriented``:
    ``start = index(endpoint, !epsilon, threshold 1)`` and then
    ``OrientedClock.clock raw start epsilon``.  For ``epsilon == 0`` the tour
    is reversed, for ``epsilon == 1`` it is kept forward; in both cases the
    literal endpoint sits at oriented position 1.
    """
    T = len(raw_cycle)
    if not epsilon:
        start = (endpoint + 1) % T
        cyc = [raw_cycle[(start - t) % T] for t in range(T)]
    else:
        start = (endpoint - 1) % T
        cyc = [raw_cycle[(start + t) % T] for t in range(T)]
    pos = _position_table(cyc)
    return cyc, pos


# ---------------------------------------------------------------------------
# Boundary d = 7 (r = 2)
# ---------------------------------------------------------------------------

def _turns_d7(K: int, B: int) -> List[List[int]]:
    """Quarter ``0011`` turn pattern with the common ``h*`` merge chain.

    ``QuarterPatternGeometry.quarter`` is ``anti(L=2, b=1) = 0011`` repeated
    modulo 4.  ``AACInduction.turnsAfter hK t (B-1)`` flips column 0 in every
    row j < B-1 (every row except the common last row h*).
    """
    if K % 4 != 0:
        raise ValueError(("K must be divisible by 4", K))
    base = [0, 0, 1, 1]
    turns = [[0] * B for _ in range(K)]
    for i in range(K):
        t = base[i % 4]
        for j in range(B):
            turns[i][j] = (1 - t) if (i == 0 and j < B - 1) else t
    return turns


_PAIR_TABLE = (
    # port order: 0=up, 1=right, 2=down, 3=left; indexed by [turn][port]
    (1, 0, 3, 2),  # turn 0: up->right, right->up, down->left, left->down
    (3, 2, 1, 0),  # turn 1: up->left, right->down, down->right, left->up
)


def _transition_orbit(K: int, B: int, turns: List[List[int]]) -> List[Tuple[int, int, int]]:
    """Literal coarse transition orbit (AACTransition / AACInduction.full_chain).

    Returns the cyclic state orbit containing ``(0,0,up)``; for the balanced
    merged turn pattern this has length ``2*K*B`` and its fine expansion has
    length ``K*B*3`` (A = 2), bijectively covering all fine edges.
    """
    def at_pair(state: Tuple[int, int, int]) -> Tuple[int, int, int]:
        i, j, p = state
        return (i, j, _PAIR_TABLE[turns[i][j]][p])

    def cross(state: Tuple[int, int, int]) -> Tuple[int, int, int]:
        i, j, p = state
        if p == 0:  # up
            return ((i + 1) % K, j, 2)
        if p == 1:  # right
            return (i, (j + 1) % B, 3)
        if p == 2:  # down
            return ((i - 1) % K, j, 0)
        return (i, (j - 1) % B, 1)  # left

    def step(state: Tuple[int, int, int]) -> Tuple[int, int, int]:
        return cross(at_pair(state))

    start = (0, 0, 0)
    order: Dict[Tuple[int, int, int], int] = {}
    seq: List[Tuple[int, int, int]] = []
    s = start
    while s not in order:
        order[s] = len(seq)
        seq.append(s)
        s = step(s)
    if s != start:
        raise AssertionError("transition orbit did not close at its start")
    if len(seq) != 2 * K * B:
        raise AssertionError(("unexpected coarse orbit length", len(seq), 2 * K * B))
    return seq


def _fine_word_d7(
    K: int, B: int, turns: List[List[int]], orbit: Sequence[Tuple[int, int, int]]
) -> Tuple[List[Tuple[int, int]], List[Tuple[str, int, int]]]:
    """Fine Euler vertices and labels of the constructed orbit (A = 2).

    Fine vertices are ``(x, j)`` with ``x in [0, 2K)`` the oriented G-cycle
    position and ``j in [0, B)`` the H row.  Fine labels are
    ``("h", x, j)`` (first-axis edge x -> x+1 in row j) or ``("v", i, j)``
    (second-axis edge from grid column i row j to row j+1).
    """
    fine_v: List[Tuple[int, int]] = []
    fine_l: List[Tuple[str, int, int]] = []
    xmax = 2 * K
    for s in orbit:
        i, j, p = s
        tp = _PAIR_TABLE[turns[i][j]][p]  # atPair port
        if tp == 0:  # up: grid i -> i+1, interior offsets k=0,1
            for k in (0, 1):
                fine_v.append((2 * i + k, j))
                fine_l.append(("h", 2 * i + k, j))
        elif tp == 2:  # down: grid i -> i-1, offsets k=0,1
            for k in (0, 1):
                fine_v.append(((2 * i - k) % xmax, j))
                fine_l.append(("h", (2 * i - 1 - k) % xmax, j))
        elif tp == 1:  # right: single second-axis edge
            fine_v.append((2 * i, j))
            fine_l.append(("v", i, j))
        else:  # left
            fine_v.append((2 * i, j))
            fine_l.append(("v", i, (j - 1) % B))
    expected = K * B * 3
    if len(fine_v) != expected:
        raise AssertionError(("unexpected fine word length", len(fine_v), expected))
    return fine_v, fine_l


def _fine_colors_d7(
    K: int, B: int, turns: List[List[int]], fine_l: Sequence[Tuple[str, int, int]]
) -> List[int]:
    """Literal interval colour of every fine edge (AACMarkIntervals.edgeColor)."""
    row_color = [j % 2 for j in range(B)]

    def start_color(i: int, j: int) -> int:
        return row_color[j] ^ turns[i][j]

    def end_color(i: int, j: int) -> int:
        return 1 ^ (row_color[j] ^ turns[(i + 1) % K][j])

    out: List[int] = []
    for lab in fine_l:
        if lab[0] == "h":
            x, j = lab[1], lab[2]
            i, d = divmod(x, 2)
            out.append(start_color(i, j) if d == 0 else end_color(i, j))
        else:
            _, j = lab[1], lab[2]
            out.append(row_color[j])
    return out


def _cyclic_flag(color: Sequence[int], n: int) -> int:
    E = len(color)
    return 1 if color[(n - 1) % E] != color[n] else 0


def _check_fine_collision_property(
    fine_v: Sequence[Tuple[int, int]], colors: Sequence[int],
    flags: Sequence[int], E: int
) -> None:
    """Verify the geometric hypotheses used by the AAC decomposition theorem.

    * every physical fine vertex repeated in the word must appear with
      different cyclic interval colours;
    * every marked occurrence is an internal vertex and is unique.
    """
    seen: Dict[Tuple[int, int], int] = {}
    for n, v in enumerate(fine_v):
        if v in seen:
            if colors[seen[v]] == colors[n]:
                raise AssertionError(("repeated base vertex with equal colour", v))
            if flags[n]:
                raise AssertionError(("repeated marked occurrence", v))
        else:
            seen[v] = n
        if flags[n]:
            x, _ = v
            if x % 2 == 0:
                raise AssertionError(("mark on a grid point", v))


def _stack_noncrossing_matching(parity_word: Sequence[int]) -> Tuple[List[int], int]:
    """Noncrossing perfect matching of a balanced binary cyclic word.

    Recursive adjacent-opposite cancellation (NoncrossingMatch).  Returns
    ``(partner, active_close)`` where ``partner[0]`` is the closing index of
    the active chord whose opening is position 0.
    """
    stack: List[int] = []
    partner = [-1] * len(parity_word)
    for j, b in enumerate(parity_word):
        if stack and parity_word[stack[-1]] != b:
            k = stack.pop()
            partner[k] = j
            partner[j] = k
        else:
            stack.append(j)
    if stack:
        raise AssertionError("mark parity word is not balanced")
    a = partner[0]
    # The active chord (0, a) must separate inside and outside completely.
    for j in range(1, a):
        if not (0 < partner[j] < a):
            raise AssertionError(("chord crosses the active chord", j))
    for j in range(a + 1, len(parity_word)):
        if not (a < partner[j] < len(parity_word)):
            raise AssertionError(("outside chord crosses the active chord", j))
    return partner, a


class _D7Layers:
    """All source, profile, oriented G and normalized H cycles for d = 7."""

    def __init__(self, m: int):
        self.m = m
        self.dim_base = 2 * m
        self.B0 = 1 << (2 * m)          # size of base Q_{2m}
        self.B = 1 << (4 * m)           # size of H = Q_{4m}
        self.Gsize = 1 << (8 * m)       # size of G = Q_{8m}
        self.Ns = 1 << (4 * m)          # source cycle length (on Q_{4m})
        if self.Ns * self.Ns != self.Gsize:
            raise AssertionError("profile square size mismatch")

        # m base Hamilton cycles D_t on Q_{2m}.
        self.base_cycles = hamilton_cycles(2 * m)
        if len(self.base_cycles) != m:
            raise AssertionError("unexpected base decomposition size")

        # H factors: hamilton_cycles(4m) gives 2m cycles on Q_{4m}, normalized
        # so that every cycle ends at the common physical vertex 0.
        hraw = hamilton_cycles(4 * m)
        if len(hraw) != 2 * m:
            raise AssertionError("unexpected H decomposition size")
        self.hcycles: List[List[int]] = []
        self.hpos: List[List[int]] = []
        for f in range(2 * m):
            pos = _position_table(hraw[f])
            start = (pos[0] + 1) % self.B
            cyc = [hraw[f][(start + t) % self.B] for t in range(self.B)]
            if cyc[-1] != 0:
                raise AssertionError("normalized H cycle must end at 0")
            self.hcycles.append(cyc)
            self.hpos.append(_position_table(cyc))

        # G factors keyed (t, a, eps): source branch a (0=column, 1=row at
        # the first squaring of E_t), profile twin eps.
        self.g: Dict[Tuple[int, int, int], Dict[str, object]] = {}
        for t in range(m):
            for a in (0, 1):
                src = _square_choice(self.base_cycles[t], 2 * m, a)
                if len(src) != self.Ns:
                    raise AssertionError("source cycle length mismatch")
                for eps in (0, 1):
                    raw, raw_pos = _profile_cycle(src, a, eps, self.Ns)
                    # Paired literal arc endpoints (QuarterProfileOrigins.arc):
                    # torus coords (0, a) and (1, a+1).
                    arc_start = src[0] + self.Ns * src[a]
                    arc_end = src[1] + self.Ns * src[(a + 1) % self.Ns]
                    endpoint = raw_pos[arc_end] if eps else raw_pos[arc_start]
                    if endpoint % 4 != (a + 2 * eps) % 4:
                        raise AssertionError("literal endpoint phase mismatch")
                    ocyc, opos = _oriented_clock(raw, raw_pos, endpoint, eps)
                    self.g[(t, a, eps)] = {
                        "raw": raw,
                        "raw_pos": raw_pos,
                        "endpoint": endpoint,
                        "cycle": ocyc,
                        "pos": opos,
                    }

        self._check_layers()

    def h_index(self, t: int, eps: int) -> int:
        # OriginFactors.association with r = 1, k = 1, h = 0.
        return 2 * t + eps

    def _check_layers(self) -> None:
        # G cycles partition E(Q_{8m}).
        edges = set()
        E_G = 8 * self.m * (1 << (8 * self.m - 1))
        for key, data in self.g.items():
            cyc = data["cycle"]
            for t in range(self.Gsize):
                x, y = cyc[t], cyc[(t + 1) % self.Gsize]
                e = (x, y) if x < y else (y, x)
                if e in edges:
                    raise AssertionError(("duplicate G edge", key, e))
                edges.add(e)
        if len(edges) != E_G:
            raise AssertionError(("G edge partition size", len(edges), E_G))

        # For each initial E_t and twin eps, the two source addresses a=0,1
        # (their oriented clocks) partition V(G) on their spacing-2 grids.
        for t in range(self.m):
            for eps in (0, 1):
                a0 = {v for v in range(self.Gsize) if self.g[(t, 0, eps)]["pos"][v] % 2 == 0}
                a1 = {v for v in range(self.Gsize) if self.g[(t, 1, eps)]["pos"][v] % 2 == 0}
                if len(a0) != self.Gsize // 2 or len(a1) != self.Gsize // 2:
                    raise AssertionError("anchor count mismatch")
                if not a0.isdisjoint(a1) or len(a0 | a1) != self.Gsize:
                    raise AssertionError("cross-source anchors do not partition G")

        # Mark classes (raw position mod 4 == code = a + 2*eps) partition V(G)
        # for every initial factor t (QuarterPhysicalIncidence.unique_quarter_owner).
        for t in range(self.m):
            classes = []
            for a in (0, 1):
                for eps in (0, 1):
                    code = a + 2 * eps
                    cls = {
                        v for v in range(self.Gsize)
                        if self.g[(t, a, eps)]["raw_pos"][v] % 4 == code
                    }
                    if len(cls) != self.Gsize // 4:
                        raise AssertionError("mark class size mismatch")
                    classes.append(cls)
            union = set().union(*classes)
            if len(union) != self.Gsize or sum(len(c) for c in classes) != self.Gsize:
                raise AssertionError("mark classes do not partition G")


def _build_d7_paths(n: int, d: int) -> List[List[int]]:
    m = n // (2 * d)
    # Only m=1 (n=14) is materialised end-to-end; for m>=2 the layer data
    # (_D7Layers) is still available and tested locally, but Q_{14m} has at
    # least 2^28 vertices and the full 2mP-path output is infeasible.
    if m != 1:
        # Delegate to the unified streaming construction.
        return [list(path) for path in iter_mersenne_paths(n, d, as_array=True)]
    layers = _D7Layers(m)
    K = layers.Gsize // 2      # coarse first-axis size, A = 2
    B = layers.B               # H cycle length

    turns = _turns_d7(K, B)
    orbit = _transition_orbit(K, B, turns)
    fine_v, fine_l = _fine_word_d7(K, B, turns, orbit)
    E = len(fine_v)
    colors = _fine_colors_d7(K, B, turns, fine_l)
    flags = [_cyclic_flag(colors, i) for i in range(E)]
    _check_fine_collision_property(fine_v, colors, flags, E)

    mark_pos_orig = [i for i in range(E) if flags[i]]
    q = len(mark_pos_orig)
    expected_q = (B * K) // 2  # b*C/P with b=1, C=2*K*B, P=4
    if q != expected_q:
        raise AssertionError(("mark count", q, expected_q))
    first = mark_pos_orig[0]
    mark_pos = [x - first for x in mark_pos_orig]
    # The AAC base word is rotated to start at its first chronological mark.
    base_fine = [fine_v[(first + p) % E] for p in range(E)]
    mark_pos_rot = mark_pos
    Erot = E

    # J = Q_{2m} Hamilton cycle (m=1: the literal 0,1,3,2 cycle).
    jcycle = [0, 1, 3, 2]
    jpos = [0, 1, 3, 2]  # inverse of jcycle
    # PairedLayers matchings on the 4-cycle J (r = 2, bipartition = parity).
    def matching_a(v: int) -> int:
        t, b = divmod(jpos[v], 2)
        return jcycle[2 * t + (1 - b)]

    def matching_b(v: int) -> int:
        t, b = divmod(jpos[v], 2)
        if b == 0:
            return jcycle[2 * ((t - 1) % 2) + 1]
        return jcycle[2 * ((t + 1) % 2)]

    def choose(v: int, bit: int) -> int:
        return matching_b(v) if bit else matching_a(v)

    L = 2 * (E + q)  # = M_7 = 14336 for m = 1

    def pack(g: int, h: int, j: int) -> int:
        return g | (h << (8 * m)) | (j << (8 * m + 4 * m))

    # Gap lengths between consecutive marks (including last gap to E).
    gap = [0] * q
    for j in range(q):
        nxt = mark_pos_rot[j + 1] if j + 1 < q else Erot
        gap[j] = nxt - mark_pos_rot[j]
        if gap[j] < 1:
            raise AssertionError("non-positive gap")
    if sum(gap) != Erot:
        raise AssertionError("gaps do not tile the word")

    paths: List[List[int]] = []

    for t0 in range(m):
        for a in (0, 1):
            for eps in (0, 1):
                Gcyc = layers.g[(t0, a, eps)]["cycle"]
                Hcyc = layers.hcycles[layers.h_index(t0, eps)]

                # Physical G x H base word for this AAC, rotated at mark 0.
                base_gh: List[Tuple[int, int]] = []
                for p in range(Erot):
                    x, jrow = base_fine[p]
                    base_gh.append((Gcyc[x], Hcyc[jrow]))

                mark_gh = [base_gh[pos] for pos in mark_pos_rot]
                # Balanced physical parity on G x H.
                mpar = [(_parity(g) + _parity(h)) & 1 for g, h in mark_gh]
                if sum(mpar) * 2 != q:
                    raise AssertionError("mark physical parity is not balanced")
                _partner, aclose = _stack_noncrossing_matching(mpar)
                selectors = [0] * q
                selectors[aclose] = 1

                # Two folded output cycles (AACFoldClock / AACFoldEdgeLedger).
                cycles: List[List[int]] = []
                for color in (0, 1):
                    arrival = [[0, 0] for _ in range(q)]
                    departure = [[0, 0] for _ in range(q)]
                    for turn in (0, 1):
                        cur = jcycle[2 * turn + color]
                        for j in range(q):
                            arrival[j][turn] = cur
                            cur = choose(cur, selectors[j] ^ color)
                            departure[j][turn] = cur
                    seq: List[int] = []
                    for turn in (0, 1):
                        for j in range(q):
                            g, h = base_gh[mark_pos_rot[j]]
                            seq.append(pack(g, h, arrival[j][turn]))
                            seq.append(pack(g, h, departure[j][turn]))
                            for k in range(1, gap[j]):
                                g2, h2 = base_gh[mark_pos_rot[j] + k]
                                seq.append(pack(g2, h2, departure[j][turn]))
                    if len(seq) != L:
                        raise AssertionError(("folded cycle length", len(seq), L))
                    if len(set(seq)) != L:
                        raise AssertionError("folded cycle is not simple")
                    for i in range(L):
                        if not _is_cube_edge(seq[i], seq[(i + 1) % L]):
                            raise AssertionError(("bad folded cycle edge", i))
                    cycles.append(seq)

                # Isolated-turn fork at oriented G positions 1--2--3, row 0,
                # J-coordinate 0 (QuarterPatternGeometry.zero_row_neighbors).
                ug, h0 = Gcyc[2], Hcyc[0]
                u = pack(ug, h0, 0)
                va = pack(Gcyc[1], h0, 0)
                vb = pack(Gcyc[3], h0, 0)
                pos_u = []
                for c in (0, 1):
                    locs = [i for i, v in enumerate(cycles[c]) if v == u]
                    if len(locs) != 1:
                        raise AssertionError(("fork anchor not unique in cycle", c))
                    pos_u.append(locs[0])
                neighbors = [
                    (cycles[c][(pos_u[c] - 1) % L], cycles[c][(pos_u[c] + 1) % L])
                    for c in (0, 1)
                ]
                ca = 0 if va in neighbors[0] else 1
                cb = 1 - ca
                if va not in neighbors[ca] or vb not in neighbors[cb]:
                    raise AssertionError("fork neighbour ownership mismatch")
                if vb in set(cycles[ca]) or va in set(cycles[cb]):
                    raise AssertionError("fork neighbours are not exclusive")

                def walk_away(cycle: List[int], idx: int, target: int) -> List[int]:
                    if cycle[(idx + 1) % L] == target:
                        direction = -1
                    elif cycle[(idx - 1) % L] == target:
                        direction = 1
                    else:
                        raise AssertionError("target is not adjacent to anchor")
                    return [cycle[(idx + direction * k) % L] for k in range(L)]

                walk_a = walk_away(cycles[ca], pos_u[ca], va)
                walk_b = walk_away(cycles[cb], pos_u[cb], vb)
                if walk_a[-1] != va or walk_b[-1] != vb:
                    raise AssertionError("fork walk did not end at exclusive neighbour")
                # ForkPair.vertices: external donated vertex first, then the
                # own cycle traversed backwards from the anchor.
                path_a = [vb] + walk_a
                path_b = [va] + walk_b
                for pth in (path_a, path_b):
                    if len(pth) != L + 1:
                        raise AssertionError("opened path length mismatch")
                    if len(set(pth)) != L + 1:
                        raise AssertionError("opened path is not simple")
                    for x, y in zip(pth, pth[1:]):
                        if not _is_cube_edge(x, y):
                            raise AssertionError("opened path has a non-edge")
                paths.append(path_a)
                paths.append(path_b)
    return paths


# ---------------------------------------------------------------------------
# Unified parameters and streaming construction (d=7, d=15, general r >= 4)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class MersenneParams:
    """Parameters of the uniform Mersenne branch (proof section 6)."""

    n: int
    d: int
    m: int
    r: int
    P: int
    L: int
    b: int
    k: int              # source depth: K = 2^k source cycles per base factor
    K: int              # = 2^k
    h: int              # number of upper square lifts
    Kaddr: int          # = k + h, address/code length minus fixed bits
    exceptional: bool   # bit 4 rule beta_1 & !beta_0 (m = 1)
    z: int
    branch: str
    # derived dimensions/sizes
    dim_source: int
    dim_profile: int
    dimG: int
    dimH: int
    dimJ: int
    dimY: int
    NG: int
    B: int
    NJ: int
    rJ: int
    Kcoarse: int
    E: int
    q: int
    path_length: int
    num_paths: int
    D: int


def _next_pow2_at_least(num: int, den: int) -> int:
    k = 1
    while k * den < num:
        k <<= 1
    return k


def extract_mersenne_params(n: int, d: int) -> MersenneParams:
    """Validate and extract parameters of the Mersenne branch.

    Handles the d=7 boundary (r=2, k=1, h=0), the d=15 boundary
    (r=3, k=2, h=0), and general Mersenne r>=4 with source depth chosen as in
    section 6 (K = 2^k, h = r-k-1 >= 1).
    """
    if not isinstance(n, int) or not isinstance(d, int):
        raise TypeError("n and d must be integers")
    if n < 2 or n % 2:
        raise ValueError(f"n must be even >= 2, got {n}")
    if d < 7 or d % 2 == 0:
        raise ValueError(f"d must be an odd integer >= 7, got {d}")
    if (d + 1) & d:
        raise ValueError(f"d={d} is not a Mersenne number 2^(r+1)-1")
    r = (d + 1).bit_length() - 2
    if r < 2:
        raise ValueError(f"d={d} is not in the Mersenne branch r>=2")
    if n % d:
        raise ValueError(f"d={d} must divide n={n}")
    m = n // (2 * d)
    if m < 1 or 2 * m * d != n:
        raise ValueError(f"expected n = 2*m*d, got n={n}, d={d}")
    P = 1 << r
    if d != 2 * P - 1:
        raise AssertionError("Mersenne parameter mismatch")
    L = P >> 1
    b = L - 1
    if d == 7:
        branch = "d7"
        k = 1
        K = 2
        h = 0
    elif d == 15:
        branch = "d15"
        k = 2
        K = 4
        h = 0
    else:
        branch = "general"
        if r < 4:
            raise AssertionError("general Mersenne branch requires r >= 4")
        K = max(4, _next_pow2_at_least(r + 2, 2 * m))
        k = K.bit_length() - 1
        h = r - k - 1
        if h < 1:
            raise AssertionError("general Mersenne branch requires h >= 1")
        if K > P // 4 or r + 2 > 2 * m * K:
            raise AssertionError("source depth inequalities failed")
    Kaddr = k + h
    if Kaddr + 3 != r + 2:
        raise AssertionError("code length mismatch")
    D = 4 * P
    if D != 1 << (r + 2):
        raise AssertionError("phase modulus mismatch")
    exceptional = (m == 1)
    e = 2 * m
    dim_source = e * (1 << k)
    dim_profile = 2 * dim_source
    dimG = dim_profile << h
    if dimG != 2 * m * P:
        raise AssertionError("dimension of G mismatch")
    dimH = 2 * m * L
    dimJ = 2 * m * b
    dimY = dimG + dimH
    NG = 1 << dimG
    B = 1 << dimH
    NJ = 1 << dimJ
    rJ = NJ // 2
    Kcoarse = NG // 2
    E = 3 * Kcoarse * B
    q = b * NG * B // P
    if q * P != b * NG * B:
        raise AssertionError("mark count integrality")
    path_length = rJ * (E + q)
    expected = d * (1 << (n - r - 1))
    if path_length != expected:
        raise AssertionError(("path length formula", path_length, expected))
    num_paths = 2 * m * P
    if num_paths * path_length != n * (1 << (n - 1)):
        raise AssertionError("global edge count mismatch")
    return MersenneParams(
        n=n, d=d, m=m, r=r, P=P, L=L, b=b, k=k, K=K, h=h, Kaddr=Kaddr,
        exceptional=exceptional, z=1, branch=branch,
        dim_source=dim_source, dim_profile=dim_profile, dimG=dimG, dimH=dimH,
        dimJ=dimJ, dimY=dimY, NG=NG, B=B, NJ=NJ, rJ=rJ, Kcoarse=Kcoarse,
        E=E, q=q, path_length=path_length, num_paths=num_paths, D=D,
    )


@dataclass
class MersenneFineData:
    params: MersenneParams
    xs: Sequence[int]
    js: Sequence[int]
    mark_pos: List[int]
    first: int
    mark_cut: List[int]
    gaps: List[int]
    turns0: bytearray


def _mersenne_turn_row(p: MersenneParams) -> bytearray:
    """Base turn word on the Kcoarse coarse columns.

    d=7: anti(L=2,b=1)=0011 repeated (QuarterPatternGeometry).
    d=15 and general: the long word 0^(P-1) 1^4 0 1^(P-4) repeated with
    period 2P (TurnPatterns.long).
    """
    Kc = p.Kcoarse
    if p.branch == "d7":
        base = [0, 0, 1, 1]
        period = 4
    else:
        P = p.P
        period = 2 * P
        base = [1 if (P - 1 <= i and i != P + 3) else 0 for i in range(period)]
    if Kc % period:
        raise AssertionError(("period does not divide coarse K", period, Kc))
    row = bytearray(Kc)
    for i in range(Kc):
        row[i] = base[i % period]
    return row


def build_mersenne_fine(p: MersenneParams) -> MersenneFineData:
    """Build the fine Euler word and mark positions for A=2 (section 6).

    The coarse transition is `AACTransition.transition` with turns
    `AACInduction.turnsAfter hK t (B-1)` (column 0 flipped in rows 0..B-2).
    The fine traversal follows `AACFineClock`; marks are the internal offset
    z=1 occurrences where a turn agrees with the next column.
    """
    K, A, B, z = p.Kcoarse, 2, p.B, p.z
    E = p.E
    q = p.q
    turns0 = _mersenne_turn_row(p)
    xs = array(_array_code(p.dimG), [0]) * E
    js = array(_array_code(max(1, p.dimH)), [0]) * E
    mark_pos: List[int] = []
    pos = 0
    Bm1 = B - 1
    i = j = port = 0
    target_steps = 2 * K * B
    seen_states = set()
    for _ in range(target_steps):
        state_i, state_j, port_in = i, j, port
        state_key = (state_i, state_j, port_in)
        if state_key in seen_states:
            raise AssertionError("coarse transition orbit repeated before 2KB steps")
        seen_states.add(state_key)
        t = turns0[state_i]
        if state_i == 0 and state_j < Bm1:
            t ^= 1
        qport = (port_in ^ 1) if t == 0 else (port_in ^ 3)
        if qport == 0:  # up, weight A=2
            base_x = A * state_i
            next_i = state_i + 1
            if next_i == K:
                next_i = 0
            t_next = turns0[next_i]
            if next_i == 0 and state_j < Bm1:
                t_next ^= 1
            agree = (t == t_next)
            for kk in range(A):
                xs[pos] = base_x + kk
                js[pos] = state_j
                if kk == z and agree:
                    mark_pos.append(pos)
                pos += 1
        elif qport == 2:  # down, weight A=2
            pred_i = state_i - 1 if state_i > 0 else K - 1
            t_pred = turns0[pred_i]
            if pred_i == 0 and state_j < Bm1:
                t_pred ^= 1
            agree = (t_pred == t)
            xs[pos] = A * state_i
            js[pos] = state_j
            pos += 1
            pred_base = A * pred_i
            for kk in range(1, A):
                d_off = A - kk
                xs[pos] = pred_base + d_off
                js[pos] = state_j
                if d_off == z and agree:
                    mark_pos.append(pos)
                pos += 1
        else:  # right or left, weight 1
            xs[pos] = A * state_i
            js[pos] = state_j
            pos += 1

        # advance transition
        if qport == 0:
            i = i + 1
            if i == K:
                i = 0
            port = 2
        elif qport == 1:
            j = j + 1
            if j == B:
                j = 0
            port = 3
        elif qport == 2:
            i = i - 1
            if i < 0:
                i = K - 1
            port = 0
        else:
            j = j - 1
            if j < 0:
                j = B - 1
            port = 1
    if (i, j, port) != (0, 0, 0):
        raise AssertionError("coarse transition orbit did not close in 2KB steps")
    if len(seen_states) != target_steps:
        raise AssertionError("coarse transition orbit is not a single 2KB cycle")
    if pos != E:
        raise AssertionError(("fine word length mismatch", pos, E))
    if len(mark_pos) != q:
        raise AssertionError(("mark count mismatch", len(mark_pos), q))
    if not mark_pos:
        raise AssertionError("no marks")
    first = mark_pos[0]
    mark_cut = [m0 - first for m0 in mark_pos]
    gaps = [
        (mark_cut[jj + 1] if jj + 1 < q else E) - mark_cut[jj]
        for jj in range(q)
    ]
    if sum(gaps) != E:
        raise AssertionError("gaps do not tile E")
    return MersenneFineData(
        params=p, xs=xs, js=js, mark_pos=mark_pos, first=first,
        mark_cut=mark_cut, gaps=gaps, turns0=turns0,
    )


class MersenneRawClock:
    """Raw clocks on G for one base Hamiltonian factor f of Q_{2m}.

    The raw clock is: k standard source squarings -> singleton-phase profile
    stage -> h upper square lifts.  For h=0 the profile stage uses the
    boundary selector phase (d=7: source branch; d=15: the source Mersenne
    code).  For h>=1 the selector is S={0}, and endpoint phases are imposed
    by the connector-avoidance construction of `PairedArcTower`.
    """

    def __init__(self, params: MersenneParams, f: int):
        self.p = params
        self.f = f
        base_cycles = hamilton_cycles(2 * params.m)
        if len(base_cycles) != params.m:
            raise AssertionError("base Hamilton factor count")
        self.base_cycle = list(base_cycles[f])
        n0 = len(self.base_cycle)
        if n0 != (1 << (2 * params.m)):
            raise AssertionError("base cycle length")
        self.base_pos = [0] * n0
        for idx, v in enumerate(self.base_cycle):
            self.base_pos[v] = idx
        self.Nsrc = 1 << params.dim_source
        self.M = self.Nsrc * self.Nsrc
        if self.M != (1 << params.dim_profile):
            raise AssertionError("profile clock length mismatch")
        self._source_cache: Dict[Tuple[int, ...], Tuple[List[int], List[int]]] = {}
        self._profile_cache: Dict[Tuple[Tuple[int, ...], int], Tuple[List[int], List[int]]] = {}
        self._endpoint_cache: Dict[Tuple[int, ...], Tuple[int, int]] = {}

    # -- source prefix squarings -------------------------------------------
    def source_arrays(self, bits: Tuple[int, ...]) -> Tuple[List[int], List[int]]:
        got = self._source_cache.get(bits)
        if got is not None:
            return got
        p = self.p
        if len(bits) != p.k:
            raise ValueError(("source bits length", len(bits), p.k))
        cur_cyc = self.base_cycle
        cur_pos = self.base_pos
        cur_dim = 2 * p.m
        for bit in bits:
            L = len(cur_cyc)
            new_cyc = [0] * (L * L)
            new_pos = [0] * (L * L)
            if bit == 0:
                for t in range(L * L):
                    ii, jj = divmod(t, L)
                    new_cyc[t] = cur_cyc[ii] | (
                        cur_cyc[(ii - jj) % L] << cur_dim
                    )
                for x in range(L * L):
                    p1 = cur_pos[x & (L - 1)]
                    p2 = cur_pos[x >> cur_dim]
                    new_pos[x] = L * p1 + ((p1 - p2) % L)
            else:
                for t in range(L * L):
                    ii, jj = divmod(t, L)
                    new_cyc[t] = cur_cyc[(jj - ii) % L] | (
                        cur_cyc[(-ii) % L] << cur_dim
                    )
                for x in range(L * L):
                    p1 = cur_pos[x & (L - 1)]
                    p2 = cur_pos[x >> cur_dim]
                    new_pos[x] = L * ((-p2) % L) + ((p1 - p2) % L)
            cur_cyc, cur_pos = new_cyc, new_pos
            cur_dim *= 2
        if len(cur_cyc) != self.Nsrc:
            raise AssertionError("source array length mismatch")
        self._source_cache[bits] = (cur_cyc, cur_pos)
        return cur_cyc, cur_pos

    def selector_phase(self, source_bits: Tuple[int, ...]) -> int:
        p = self.p
        if p.h == 0:
            if p.branch == "d7":
                return source_bits[0]
            # d=15 zero-upper boundary: literal source Mersenne code
            return mersenne_code(p.k, p.exceptional, False, list(source_bits))
        return 0

    def profile_arrays(
        self, source_bits: Tuple[int, ...], eps: int
    ) -> Tuple[List[int], List[int]]:
        key = (source_bits, eps)
        got = self._profile_cache.get(key)
        if got is not None:
            return got
        p = self.p
        phase = self.selector_phase(source_bits)
        N = self.Nsrc
        src_cyc, _ = self.source_arrays(source_bits)
        col = [((h == phase) ^ bool(eps)) for h in range(N)]
        card = sum(1 for b in col if b)
        if card % 2 != 1:
            raise AssertionError("profile selector cardinality")
        prefix = [0] * (N + 1)
        for h in range(N):
            prefix[h + 1] = prefix[h] + (1 if col[h] else 0)
        M = self.M
        cyc = [0] * M
        pos = [0] * M
        shift = p.dim_source
        for t in range(M):
            a1, a2 = divmod(t, N)
            x = (a1 * card + prefix[a2]) % N
            y = (a2 - x) % N
            Dv = src_cyc[x] | (src_cyc[y] << shift)
            cyc[t] = Dv
            pos[Dv] = t
        self._profile_cache[key] = (cyc, pos)
        return cyc, pos

    def profile_cycle(self, source_bits: Tuple[int, ...], eps: int, t: int) -> int:
        cyc, _ = self.profile_arrays(source_bits, eps)
        return cyc[t]

    def profile_pos(self, source_bits: Tuple[int, ...], eps: int, Dv: int) -> int:
        _, pos = self.profile_arrays(source_bits, eps)
        return pos[Dv]

    # -- upper lifts (lazy) -------------------------------------------------
    def _level_cycle(
        self, source_bits: Tuple[int, ...], eps: int,
        upper_prefix: Tuple[int, ...], level: int, t: int,
    ) -> int:
        if level == 0:
            return self.profile_cycle(source_bits, eps, t)
        dim_prev = self.p.dim_profile << (level - 1)
        Lprev = 1 << dim_prev
        ii, jj = divmod(t, Lprev)
        choice = upper_prefix[level - 1]
        child = lambda u: self._level_cycle(
            source_bits, eps, upper_prefix, level - 1, u
        )
        if choice == 0:
            c1 = child(ii)
            c2 = child((ii - jj) % Lprev)
        else:
            c1 = child((jj - ii) % Lprev)
            c2 = child((-ii) % Lprev)
        return c1 | (c2 << dim_prev)

    def _level_pos(
        self, source_bits: Tuple[int, ...], eps: int,
        upper_prefix: Tuple[int, ...], level: int, g: int,
    ) -> int:
        if level == 0:
            return self.profile_pos(source_bits, eps, g)
        dim_prev = self.p.dim_profile << (level - 1)
        Lprev = 1 << dim_prev
        mask = (1 << dim_prev) - 1
        v1 = g & mask
        v2 = g >> dim_prev
        p1 = self._level_pos(source_bits, eps, upper_prefix, level - 1, v1)
        p2 = self._level_pos(source_bits, eps, upper_prefix, level - 1, v2)
        if upper_prefix[level - 1] == 0:
            return Lprev * p1 + ((p1 - p2) % Lprev)
        return Lprev * ((-p2) % Lprev) + ((p1 - p2) % Lprev)

    def raw_cycle(
        self, source_bits: Tuple[int, ...], eps: int,
        upper: Tuple[int, ...], t: int,
    ) -> int:
        if len(upper) != self.p.h:
            raise ValueError("upper bit count")
        return self._level_cycle(source_bits, eps, upper, self.p.h, t)

    def raw_pos(
        self, g: int, source_bits: Tuple[int, ...], eps: int,
        upper: Tuple[int, ...],
    ) -> int:
        if len(upper) != self.p.h:
            raise ValueError("upper bit count")
        return self._level_pos(source_bits, eps, upper, self.p.h, g)

    # -- paired endpoint selection for h >= 1 ------------------------------
    def upper_endpoints(self, address: Tuple[int, ...]) -> Tuple[int, int]:
        """Return (false twin arc start endpoint, true twin arc end endpoint).

        Implements the repeated connector avoidance of `PairedArc.lift` /
        `PairedArcTower.paired_tower` on the profile-stage clocks.  The last
        upper lift prescribes phase `code_false`; earlier upper lifts use
        phase 0.
        """
        p = self.p
        if p.h < 1:
            raise ValueError("upper endpoints only exist for h >= 1")
        got = self._endpoint_cache.get(address)
        if got is not None:
            return got
        if len(address) != p.Kaddr:
            raise ValueError("address length")
        source_bits = tuple(address[: p.k])
        upper = tuple(address[p.k:])
        D = p.D
        code_false = mersenne_code(
            p.Kaddr, p.exceptional, False, list(address)
        )
        if code_false >= D:
            raise AssertionError("code exceeds phase modulus")
        cyc0, _ = self.profile_arrays(source_bits, 0)
        cyc1, _ = self.profile_arrays(source_bits, 1)
        pf = [cyc0[0], cyc0[1], cyc0[2]]
        pt = [cyc1[0], cyc1[1], cyc1[2]]
        dim_cur = p.dim_profile
        for step in range(p.h):
            choice = upper[step]
            c_des = 0 if step < p.h - 1 else code_false
            if choice == 0:
                target = (2 + c_des) % D
            else:
                target = (-c_des) % D
            Lcur = 1 << dim_cur
            prefix = tuple(upper[:step])
            chosen_w = None
            for cand in range(3):
                t = cand * D + target
                if t >= Lcur:
                    raise AssertionError("phase fiber has fewer than 3 candidates")
                w = self._level_cycle(source_bits, 0, prefix, step, t)
                if w not in pf and w not in pt:
                    chosen_w = w
                    break
            if chosen_w is None:
                raise AssertionError("no avoiding connector candidate")
            w = chosen_w
            if choice == 0:
                new_pf = [w | (pf[2 - kk] << dim_cur) for kk in range(3)]
                new_pt = [w | (pt[2 - kk] << dim_cur) for kk in range(3)]
            else:
                new_pf = [pf[kk] | (w << dim_cur) for kk in range(3)]
                new_pt = [pt[kk] | (w << dim_cur) for kk in range(3)]
            pf, pt = new_pf, new_pt
            dim_cur *= 2
        epf_v, ept_v = pf[0], pt[2]
        epf = self.raw_pos(epf_v, source_bits, 0, upper)
        ept = self.raw_pos(ept_v, source_bits, 1, upper)
        if epf % D != code_false % D:
            raise AssertionError("false endpoint phase mismatch")
        code_true = code_false + 2
        if ept % D != code_true % D:
            raise AssertionError("true endpoint phase mismatch")
        if dim_cur != p.dimG:
            raise AssertionError("final upper depth dimension mismatch")
        # Return raw clock positions of the arc start (false) and arc end
        # (true), matching the h=0 boundary convention.
        self._endpoint_cache[address] = (epf, ept)
        return epf, ept


class MersenneFactor:
    """One oriented G Hamiltonian factor and its paired profile arcs."""

    def __init__(
        self, params: MersenneParams, raw: MersenneRawClock,
        address: Tuple[int, ...], eps: int,
    ):
        self.p = params
        self.raw = raw
        self.address = tuple(address)
        self.eps = int(eps)
        if len(self.address) != params.Kaddr:
            raise ValueError("address length mismatch")
        self.source_bits = self.address[: params.k]
        self.upper_bits = self.address[params.k:]
        self.code_false = mersenne_code(
            params.Kaddr, params.exceptional, False, list(self.address)
        )
        self.code_true = self.code_false + 2
        self.code = self.code_true if self.eps else self.code_false
        if self.code >= params.D:
            raise AssertionError("factor code exceeds phase modulus")
        self._select_endpoint()
        self.NG = params.NG
        if self.eps:
            self.start = (self.endpoint - params.z) % self.NG
        else:
            self.start = (self.endpoint + params.z) % self.NG
        self._cycle: Optional[Sequence[int]] = None
        self._pos: Optional[Sequence[int]] = None

    def _select_endpoint(self) -> None:
        p = self.p
        if p.h == 0:
            src_cyc, _ = self.raw.source_arrays(self.source_bits)
            phase = self.raw.selector_phase(self.source_bits)
            Ns = self.raw.Nsrc
            dim_s = p.dim_source
            arc_start = src_cyc[0] | (src_cyc[phase] << dim_s)
            arc_end = src_cyc[1] | (src_cyc[(phase + 1) % Ns] << dim_s)
            start_pos = self.raw.raw_pos(
                arc_start, self.source_bits, self.eps, ()
            )
            end_pos = self.raw.raw_pos(
                arc_end, self.source_bits, self.eps, ()
            )
            ep = end_pos if self.eps else start_pos
        else:
            epf, ept = self.raw.upper_endpoints(self.address)
            ep = ept if self.eps else epf
        self.endpoint = ep
        if ep % p.D != self.code % p.D:
            raise AssertionError(
                ("factor endpoint phase mismatch", ep % p.D, self.code % p.D)
            )

    def raw_position(self, g: int) -> int:
        return self.raw.raw_pos(
            g, self.source_bits, self.eps, self.upper_bits
        )

    def oriented_position(self, g: int) -> int:
        r = self.raw_position(g)
        if self.eps:
            return (r - self.start) % self.NG
        return (self.start - r) % self.NG

    def oriented_cycle_at(self, t: int) -> int:
        if self.eps:
            r = (self.start + t) % self.NG
        else:
            r = (self.start - t) % self.NG
        return self.raw.raw_cycle(
            self.source_bits, self.eps, self.upper_bits, r
        )

    def cycle_array(self) -> Sequence[int]:
        if self._cycle is not None:
            return self._cycle
        p = self.p
        if p.NG > (1 << 24):
            raise MemoryError(
                f"G-cycle of length 2^{p.dimG} is too large to materialise; "
                "the full explicit path output has the same impractical size"
            )
        dtype = _array_code(p.dimG)
        arr = array(dtype, [0]) * p.NG
        rc = self.raw.raw_cycle
        sb, ub, eps, NG, start = (
            self.source_bits, self.upper_bits, self.eps, p.NG, self.start
        )
        if eps:
            for t in range(NG):
                arr[t] = rc(sb, eps, ub, (start + t) % NG)
        else:
            for t in range(NG):
                arr[t] = rc(sb, eps, ub, (start - t) % NG)
        self._cycle = arr
        return arr

    def position_array(self) -> Sequence[int]:
        if self._pos is not None:
            return self._pos
        cyc = self.cycle_array()
        p = self.p
        pos = array(_array_code(p.dimG), [0]) * p.NG
        for t, g in enumerate(cyc):
            pos[g] = t
        self._pos = pos
        return pos

    def oriented_position_fast(self, g: int) -> int:
        if self._pos is not None:
            return self._pos[g]
        return self.oriented_position(g)


def _fork_open_known(
    C: Sequence[int], D: Sequence[int], u: int,
    va: int, vb: int, dtype: str,
) -> Tuple[array, array]:
    """Open two folded cycles at u with the two known exclusive neighbors."""
    L = len(C)
    if len(D) != L:
        raise AssertionError("cycle length mismatch in fork")
    idxC = C.index(u)
    idxD = D.index(u)
    nbC = (C[(idxC - 1) % L], C[(idxC + 1) % L])
    nbD = (D[(idxD - 1) % L], D[(idxD + 1) % L])
    if va in nbC and vb in nbD:
        vC, extC = va, vb
        vD, extD = vb, va
    elif vb in nbC and va in nbD:
        vC, extC = vb, va
        vD, extD = va, vb
    else:
        raise AssertionError(
            ("fork neighbors not exclusive", nbC, nbD, va, vb)
        )

    def write_walk(cycle: Sequence[int], idx: int, target: int, external: int, out: array) -> None:
        if cycle[(idx + 1) % L] == target:
            direction = -1
        elif cycle[(idx - 1) % L] == target:
            direction = 1
        else:
            raise AssertionError("target not adjacent to anchor")
        out.append(external)
        pos = idx
        for _ in range(L):
            out.append(cycle[pos])
            pos = (pos + direction) % L
        if out[-1] != target:
            raise AssertionError("fork walk endpoint mismatch")

    path0 = array(dtype)
    write_walk(C, idxC, vC, extC, path0)
    path1 = array(dtype)
    write_walk(D, idxD, vD, extD, path1)
    return path0, path1


_DEFAULT_MAX_PATH_ELEMENTS = 1 << 27


def _iter_mersenne_paths_impl(
    p: MersenneParams,
    as_array: bool,
    max_path_elements: Optional[int],
) -> Iterator[Sequence[int]]:
    limit = _DEFAULT_MAX_PATH_ELEMENTS if max_path_elements is None else max_path_elements
    if p.path_length + 1 > limit:
        raise MemoryError(
            f"Mersenne path length {p.path_length} exceeds the explicit "
            f"element limit {limit}; the full Q_{p.n} output is astronomically "
            "large.  Pass a larger max_path_elements only if enough memory "
            "is actually available."
        )
    fine = build_mersenne_fine(p)
    mark_cut = fine.mark_cut
    gaps = fine.gaps
    mark_pos = fine.mark_pos
    xs = fine.xs
    js = fine.js
    dtypeG = _array_code(p.dimG)
    dtypeY = _array_code(p.dimY)
    dtypePath = _array_code(p.n)
    dimG = p.dimG
    dimY = p.dimY
    E = p.E
    q = p.q
    h_factors = normalized_h_factors(p.dimH)
    if len(h_factors) != p.m * p.L:
        raise AssertionError(("H factor count", len(h_factors), p.m * p.L))
    j_layers = build_j_layers(p)
    if len(j_layers) != p.m * p.b:
        raise AssertionError("J factor count")

    for f in range(p.m):
        raw = MersenneRawClock(p, f)
        factors: List[MersenneFactor] = []
        hcycles: List[Sequence[int]] = []
        mark_words: List[array] = []
        for addr_int in range(1 << p.Kaddr):
            address = tuple(
                (addr_int >> ii) & 1 for ii in range(p.Kaddr)
            )
            high = 0
            for ii in range(1, p.Kaddr):
                high |= address[ii] << (ii - 1)
            for eps in (0, 1):
                fac = MersenneFactor(p, raw, address, eps)
                factors.append(fac)
                hidx = (
                    (1 << p.Kaddr) * f
                    + (1 << (p.Kaddr - 1)) * eps
                    + high
                )
                if not (0 <= hidx < len(h_factors)):
                    raise AssertionError(("H association index", hidx))
                hcyc = h_factors[hidx]
                hcycles.append(hcyc)
                Gc = fac.cycle_array()
                mw = array(dtypeY, [0]) * q
                for jj, orig in enumerate(mark_pos):
                    mw[jj] = Gc[xs[orig]] | (hcyc[js[orig]] << dimG)
                mark_words.append(mw)

        Pword = len(factors)
        if Pword != p.P:
            raise AssertionError("factor count per base group")
        labels_per_word: List[List[int]] = []
        active_close_per_word: List[int] = []
        if p.b == 1:
            for wi in range(Pword):
                mw = mark_words[wi]
                par = [v.bit_count() & 1 for v in mw]
                _pairs, mate0 = stack_noncrossing_matching(par)
                labels_per_word.append([f] * q)
                active_close_per_word.append(mate0)
        else:
            word_pairs: List[List[Tuple[int, int, int]]] = []
            chords: List[Tuple[int, int]] = []
            for wi in range(Pword):
                mw = mark_words[wi]
                par = [v.bit_count() & 1 for v in mw]
                pairs, mate0 = stack_noncrossing_matching(par)
                active_close_per_word.append(mate0)
                wp = []
                for a_pos, b_pos in pairs:
                    eid = len(chords)
                    chords.append((mw[a_pos], mw[b_pos]))
                    wp.append((a_pos, b_pos, eid))
                word_pairs.append(wp)
            local_colors = color_regular_bipartite_chords(chords, p.b)
            for wi in range(Pword):
                lab = [-1] * q
                for a_pos, b_pos, eid in word_pairs[wi]:
                    col = f * p.b + local_colors[eid]
                    lab[a_pos] = col
                    lab[b_pos] = col
                if any(x < 0 for x in lab):
                    raise AssertionError("unfilled mark label")
                labels_per_word.append(lab)

        for wi in range(Pword):
            fac = factors[wi]
            hcyc = hcycles[wi]
            Gc = fac.cycle_array()
            baseY = array(dtypeY, [0]) * E
            first = fine.first
            for cut in range(E):
                orig = cut + first
                if orig >= E:
                    orig -= E
                baseY[cut] = Gc[xs[orig]] | (hcyc[js[orig]] << dimG)
            labels = labels_per_word[wi]
            active_close = active_close_per_word[wi]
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
            if p.branch == "d7":
                i0, row_idx = 1, 0
            else:
                i0, row_idx = p.P + 3, p.B - 1
            g_anchor = Gc[(2 * i0) % p.NG]
            h_anchor = hcyc[row_idx]
            u = g_anchor | (h_anchor << dimG)
            va = Gc[(2 * i0 - 1) % p.NG] | (h_anchor << dimG)
            vb = Gc[(2 * i0 + 1) % p.NG] | (h_anchor << dimG)
            paths = _fork_open_known(C, D, u, va, vb, dtypePath)
            for path in paths:
                if len(path) != p.path_length + 1:
                    raise AssertionError("opened path length mismatch")
                yield path if as_array else list(path)
        del factors, hcycles, mark_words, labels_per_word, active_close_per_word


def iter_mersenne_paths(
    n: int, d: int, as_array: bool = True, *,
    max_path_elements: Optional[int] = None,
) -> Iterator[Sequence[int]]:
    """Stream the maximal paths for a Mersenne odd part d.

    Handles d=7 for every m>=1 (n=14m), the d=15 boundary (n=30m), and the
    general Mersenne branch r>=4 (n=2*m*d).  One path at a time is yielded.
    For astronomically large parameters the generator raises `MemoryError`
    by default; raise `max_path_elements` only when the array genuinely fits
    in memory.
    """
    p = extract_mersenne_params(n, d)
    return _iter_mersenne_paths_impl(p, as_array, max_path_elements)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def mersenne_max_paths(n: int, d: int) -> List[List[int]]:
    """Maximal-length path decomposition of Q_n for Mersenne odd part d.

    Eager wrapper around `iter_mersenne_paths`: converts every streamed path
    to a Python list.  Valid for every Mersenne parameter (d=7 for any m,
    d=15 for any m, and general d=2^(r+1)-1 for r>=4), subject to the
    astronomical size of the explicit output for n>=28 (d=7 m>=2), n>=30
    (d=15) and n>=62 (general r>=4).
    """
    return [list(path) for path in iter_mersenne_paths(n, d, as_array=True)]


# ---------------------------------------------------------------------------
# Arithmetic / local components for d = 15 and general Mersenne r >= 4
# ---------------------------------------------------------------------------

def _next_power_of_two_at_least(q_num: int, q_den: int) -> int:
    """Smallest power of two K with K*q_den >= q_num (q_num, q_den > 0)."""
    if q_num <= 0 or q_den <= 0:
        raise ValueError("positive arguments required")
    k = 1
    while k * q_den < q_num:
        k <<= 1
    return k


def mersenne_parameters(r: int, m: int = 1) -> Dict[str, int]:
    """Parameters of the general Mersenne branch (section 6, r >= 4).

    Here ``d = 2^(r+1) - 1 = 2P - 1`` with ``P = 2^r``, ``L = P/2``,
    ``b = L - 1`` and ``n = 2*m*d``.  ``K`` is chosen as in the proof as the
    larger of 4 and the least power of two at least ``(r+2)/(2m)``; the
    formalisation's alternative maximal choice ``K = P/4`` also satisfies the
    same inequalities.  ``h = r - log2(K) - 1 >= 1`` upper lifts are used.
    """
    if r < 4:
        raise ValueError("general Mersenne branch requires r >= 4")
    if m < 1:
        raise ValueError("m must be positive")
    P = 1 << r
    L = P >> 1
    b = L - 1
    d = 2 * P - 1
    n = 2 * m * d
    K = max(4, _next_power_of_two_at_least(r + 2, 2 * m))
    k = K.bit_length() - 1
    if 1 << k != K:
        raise AssertionError("K must be a power of two")
    h = r - k - 1
    if h < 1:
        raise AssertionError("proof requires h >= 1")
    if not (K <= P // 4):
        raise AssertionError("proof requires K <= P/4")
    if not (r + 2 <= 2 * m * K):
        raise AssertionError("proof requires r+2 <= 2*m*K")
    D = 4 * P
    R = 1 << (2 * m * K)
    # Sizes in the third block and anchored host.
    dim_g = 2 * m * P
    dim_h = 2 * m * L
    dim_j = 2 * m * b
    C = 1 << (dim_g + dim_h)             # |V(G x H)|
    Tj = 1 << dim_j                      # |V(J)|
    q_mark = b * C // P
    if b * C % P:
        raise AssertionError("mark count not integral")
    E_host = C + C // 2                  # A = P/L = 2
    M_d = d * (1 << (n - r - 1))
    if Tj * (E_host + q_mark) // 2 != M_d:
        raise AssertionError("uniform folded length identity failed")
    return {
        "r": r, "m": m, "P": P, "L": L, "b": b, "d": d, "n": n,
        "K": K, "k": k, "h": h, "D": D, "R": R,
        "dim_g": dim_g, "dim_h": dim_h, "dim_j": dim_j,
        "C": C, "Tj": Tj, "q": q_mark, "E": E_host, "M_d": M_d,
    }


def mersenne_code_layout(r: int, m: int = 1) -> Dict[int, str]:
    """Code-bit layout of the general Mersenne branch (section 6).

    The full code has length ``K+3 = r+2`` (positions ``0..r+1``) for
    ``K = k+h`` where ``k`` is the source depth and ``h`` the upper depth.

    * bit 0: source branch ``beta_0``;
    * bit 1: profile twin ``epsilon``;
    * bits 2 and 3: fixed zero;
    * bit 4: source branch ``beta_1`` (for ``m >= 2``), replaced by
      ``beta_1 and not beta_0`` in the exceptional ``m = 1`` branch;
    * bits ``j+3`` for ``2 <= j < k``: source branches ``beta_j``;
    * bits ``k+3 .. K+2``: upper-lift configurations.
    """
    p = mersenne_parameters(r, m)
    k, h = p["k"], p["h"]
    K = k + h
    layout: Dict[int, str] = {
        0: "source:beta0",
        1: "profile:epsilon",
        2: "fixed:0",
        3: "fixed:0",
    }
    if m >= 2:
        layout[4] = "source:beta1"
    else:
        layout[4] = "source:beta1&!beta0"
    for j in range(2, k):
        layout[j + 3] = f"source:beta{j}"
    for u in range(h):
        layout[k + 3 + u] = f"upper:{u}"
    if sorted(layout) != list(range(K + 3)) or K + 3 != r + 2:
        raise AssertionError("code layout does not fill all r+2 positions")
    free = [i for i, role in layout.items() if not role.startswith("fixed")]
    if len(free) != r:
        raise AssertionError("expected exactly r free code positions")
    return layout


def mersenne_long_turn_word(P: int) -> List[int]:
    """Balanced period-2P long turn word ``0^(P-1) 1^4 0 1^(P-4)``.

    ``TurnPatterns.long``: returns a list of length ``2P`` with entries in
    ``{0,1}``.  Position ``n`` is 1 iff ``n >= P-1`` and ``n != P+3``.
    """
    if P < 8 or (P & (P - 1)):
        raise ValueError("P must be a power of two >= 8")
    return [1 if (P - 1 <= n and n != P + 3) else 0 for n in range(2 * P)]


def mersenne_long_disagreement_positions(P: int) -> List[int]:
    """The four disagreement starts of the long word (TurnPatterns.long_disagreement)."""
    return [P - 2, P + 2, P + 3, 2 * P - 1]


def _mersenne_bad(P: int, j: int) -> int:
    """MersenneOffsets.bad for j in 0..3."""
    return [P - 2, P + 2, P + 3, 2 * P - 1][j]


def _mersenne_delta(P: int, epsilon: bool, j: int) -> int:
    """MersenneOffsets.delta: reverse (eps=0) vs forward (eps=1) offset."""
    bad = _mersenne_bad(P, j)
    return 2 * bad if epsilon else 4 * P - 2 * bad


def mersenne_unmarked_offsets(P: int) -> List[int]:
    """Unmarked classes of a profile pair including the code shift ``+2*eps``.

    For the general Mersenne branch these are
    ``(delta(P, eps, j) + 2*eps) mod 4P`` for ``eps in {0,1}`` and four
    disagreement starts ``j``.  For the d=15 boundary (P=8) this yields
    ``{20,12,10,2,14,22,24,0}`` modulo 32, matching the exposition.
    """
    if P < 8 or (P & (P - 1)):
        raise ValueError("P must be a power of two >= 8")
    return [(_mersenne_delta(P, bool(eps), j) + 2 * eps) % (4 * P)
            for eps in (0, 1) for j in range(4)]


def mersenne_code(K: int, exceptional: bool, epsilon: bool,
                  address: Sequence[int]) -> int:
    """Literal Mersenne code bits (MersenneCode.codeBits).

    ``address`` has length K (bits a_0 .. a_{K-1}); the result has K+3 bits:
    bit 0 = a_0, bit 1 = epsilon, bits 2 and 3 are fixed zero, bit 4 is
    ``a_1 and not a_0`` when ``exceptional`` (the m=1 branch) and ``a_1``
    otherwise, and bit i+3 = a_i for i >= 2.
    """
    if len(address) != K or K < 1:
        raise ValueError("address length must be K >= 1")
    bits = [0] * (K + 3)
    bits[0] = int(address[0])
    bits[1] = int(epsilon)
    bits[2] = 0
    bits[3] = 0
    if K >= 2:
        a1 = int(address[1])
        bits[4] = (a1 & (1 - int(address[0]))) if exceptional else a1
    for i in range(2, K):
        bits[i + 3] = int(address[i])
    out = 0
    for i, bit in enumerate(bits):
        if bit:
            out |= 1 << i
    return out


def d15_local_g_layers() -> Dict[str, object]:
    """Construct and verify the local d=15 G-layer on ``G = Q_16``.

    For r=3, d=15, m=1: two standard HamiltonTower squarings of the base Q_2
    cycle give four source cycles on Q_8; each is squared with a shifted
    singleton profile ``S = {code}`` (and both twin colours) to give the eight
    G-factors on Q_16.  Source phases are the MersenneCode values
    ``0, 16, 1, 1`` (the last two equal in the exceptional m=1 branch), and
    the literal paired endpoints have the predicted codes modulo 32.

    This verifies a genuine local component of the Q_30 boundary without
    materialising the (astronomically large) full Q_30 paths.
    """
    base = [0, 1, 3, 2]
    N = 256                       # source cycle length on Q_8
    Gsize = N * N                 # Q_16 has 65536 vertices
    # HamiltonTower.square twice: source index s = 2*a0 + a1.
    sources: List[List[int]] = []
    for a0 in (0, 1):
        c1 = _square_choice(base, 2, a0)
        for a1 in (0, 1):
            sources.append(_square_choice(c1, 4, a1))
    if len(sources) != 4 or any(len(c) != N for c in sources):
        raise AssertionError("d=15 source cycle construction mismatch")

    summary: List[Dict[str, object]] = []
    edges = set()
    exceptional = True            # m = 1 branch: bit 4 = beta1 & !beta0
    for s in range(4):
        a0, a1 = s >> 1, s & 1
        phase = mersenne_code(2, exceptional, False, [a0, a1])
        for eps in (0, 1):
            raw, raw_pos = _profile_cycle(sources[s], phase, eps, N)
            arc_start = sources[s][0] + N * sources[s][phase]
            arc_end = sources[s][1] + N * sources[s][(phase + 1) % N]
            endpoint = raw_pos[arc_end] if eps else raw_pos[arc_start]
            code = mersenne_code(2, exceptional, bool(eps), [a0, a1])
            if endpoint % 32 != code % 32:
                raise AssertionError(("d=15 endpoint code mismatch", s, eps))
            cyc, pos = _oriented_clock(raw, raw_pos, endpoint, eps)
            if len(set(cyc)) != Gsize:
                raise AssertionError("d=15 profile cycle is not Hamiltonian")
            for t in range(Gsize):
                x, y = cyc[t], cyc[(t + 1) % Gsize]
                e = (x, y) if x < y else (y, x)
                if e in edges:
                    raise AssertionError(("duplicate d=15 G edge", s, eps, e))
                edges.add(e)
            anchors_par = {
                _parity(v) for v in range(Gsize) if pos[v] % 2 == 0
            }
            summary.append({
                "source": s, "a0": a0, "a1": a1, "eps": eps,
                "phase": phase, "code": code, "endpoint_mod32": endpoint % 32,
                "anchor_parities": sorted(anchors_par),
                "anchor_count": sum(1 for v in range(Gsize) if pos[v] % 2 == 0),
            })
    if len(edges) != 16 * (1 << 15):
        raise AssertionError("d=15 G edges do not partition E(Q_16)")
    # Proof claim: the two profiles in sources 0,1 have odd old
    # representatives, and those in sources 2,3 have even representatives.
    for row in summary:
        expected_par = 1 if row["source"] in (0, 1) else 0
        if row["anchor_parities"] != [expected_par] or row["anchor_count"] != Gsize // 2:
            raise AssertionError(("d=15 anchor parity mismatch", row))
    return {
        "P": 8, "d": 15, "m": 1,
        "G_dimension": 16, "G_vertices": Gsize,
        "G_edge_count": len(edges),
        "phases": [row["phase"] for row in summary],
        "factor_summaries": summary,
    }


def d15_boundary_summary() -> Dict[str, object]:
    """Verified local summary of the r=3, d=15 boundary (P=8).

    Full Q_30 output (16 paths of length ``15 * 2^26``) is not materialised.
    This summary exposes the exact local data checked in ``test_mersenne.py``:
    the period-16 long turn word, its four disagreement starts, and the two
    pairs of unmarked class sets whose union partitions the even residues
    modulo 32.
    """
    P = 8
    word = mersenne_long_turn_word(P)
    disagree = mersenne_long_disagreement_positions(P)
    U = mersenne_unmarked_offsets(P)
    even_res_32 = list(range(0, 32, 2))
    partition = sorted(set(U) | {((x + 16) % 32) for x in U})
    return {
        "P": P, "r": 3, "d": 15, "min_n": 30,
        "turn_word_period": 2 * P,
        "turn_word": word,
        "disagreement_starts": disagree,
        "U": U,
        "U_partition_mod32": partition,
        "even_residues_mod32": even_res_32,
        "full_output_materialised": False,
    }


if __name__ == "__main__":
    import sys
    import time

    from verifier import verify_paths

    if len(sys.argv) >= 3:
        n = int(sys.argv[1])
        d = int(sys.argv[2])
        t0 = time.perf_counter()
        paths = mersenne_max_paths(n, d)
        t1 = time.perf_counter()
        r = (d + 1).bit_length() - 2
        k = d * (1 << (n - r - 1))
        verify_paths(n, k, paths)
        t2 = time.perf_counter()
        print(
            f"VERIFIED Q_{n}, d={d}: {len(paths)} paths of length {k} "
            f"(build {t1 - t0:.2f}s, verify {t2 - t1:.2f}s)"
        )
    else:
        print("usage: python mersenne.py n d  (e.g. python mersenne.py 14 7)")
