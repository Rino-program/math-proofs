"""Uniform construction for two-binary-ones odd part d = 2^r + 1.

This module implements Section 3 of the proof exposition for
``two_bit_max_paths(n, d)``.  If ``n = 2*m*d`` and ``P = 2^r`` with
``d = P + 1`` (r >= 1), it builds an explicit edge decomposition of Q_n
into ``2*m*P`` simple paths, each of maximal length

    M_d = d * 2^(n - r - 1).

The construction follows the Lean development (TwoBitFrontier.lean,
SquareLift.lean, HamiltonSquare.lean, HamiltonTower.lean,
SourceAnchorGroups.lean, SubdividedWiggle.lean, ForkWiggle.lean):

1.  Start with an explicit Hamilton decomposition of Q_{2m} into m cycles
    E_0, ..., E_{m-1} (from ``hamilton.hamilton_cycles``).
2.  Apply r standard square lifts to every E_t.  Each lift replaces a
    cycle of length N on Q_D by the two Ringel square tours on Q_D x Q_D
    (length N^2), using the coordinate formulas
        I_+(i,j) = i*N + (i-j mod N),
        I_-(i,j) = (-j mod N)*N + (i-j mod N).
    After r lifts, each E_t has P=2^r descendants indexed by an r-bit
    address a (bit j is the tour choice at lift j).  The physical G cube
    is Q_{2mP}.
3.  At every physical vertex g of G and every base factor t, hierarchical
    decoding gives the unique address a whose factor has cyclic position
    congruent to a modulo P.  Those vertices are the representatives of
    that factor.  They are equally spaced P apart along the factor cycle,
    and across the P factors they partition V(G).
4.  For each pair ``(t, a)``, build the anchored product on G x Q_{2m}:
    all G-cycle edges at every H vertex, and the E_t edges at exactly the
    representatives of factor (t, a).  It is the rectangular torus
    C_{2a_half} x C_{2^(2m)} with its first axis uniformly subdivided P
    times.
5.  On that fine torus, use the explicit two-wiggle Hamilton-pair tours
    C (expandedCycle) and T (translatedExpandedCycle) of
    SubdividedWiggle.lean.  They share the representatives, partition all
    fine torus edges, and have exclusive interior neighbours at the anchor.
6.  Apply the fork exchange at that anchor (ForkWiggle.lean /
    ForkTransfer.lean): one edge is donated from each cycle to the other,
    opening the two cycles into two simple paths of length M_d.

All vertices of Q_n are integers 0 .. 2^n-1, where bit i is coordinate i.
In the product G x H, the G coordinates occupy the low dim(G)=2mP bits and
the H coordinates the high 2m bits.
"""
from __future__ import annotations

from typing import Iterator, List, Optional, Sequence

from hamilton import hamilton_cycles

__all__ = ["two_bit_max_paths", "iter_two_bit_paths"]

_DEFAULT_MAX_PATH_ELEMENTS = 1 << 27


def _square_cycle(parent: Sequence[int], dim: int, choice: int) -> List[int]:
    """Standard square lift of one Hamilton cycle on Q_dim.

    ``choice == 0`` is the column/plus tour I_+, ``choice == 1`` is the
    row/minus tour I_-.  The result is a Hamiltonian cycle of Q_{2*dim},
    encoded with the first factor in the low ``dim`` bits and the second
    factor in the high ``dim`` bits.
    """
    n = len(parent)
    if n != (1 << dim):
        raise ValueError(("parent cycle length does not match dimension", n, dim))
    shift = dim
    low = list(parent)
    out: List[int] = [0] * (n * n)
    if choice == 0:
        # I_+(i,j) = i*N + (i - j mod N), so at time i*N+k, j = i-k mod N.
        for i in range(n):
            pv = low[i]
            base = i * n
            # j runs i, i-1, ..., 0, n-1, ..., i+1
            for k in range(n):
                j = i - k
                if j < 0:
                    j += n
                out[base + k] = pv | (low[j] << shift)
    else:
        # I_-(i,j) = (-j mod N)*N + (i-j mod N).  Put c = -j mod N and
        # k = i-j mod N; then j = -c mod N and i = j+k mod N.
        for c in range(n):
            j = (-c) % n
            qv = low[j]
            high = qv << shift
            base = c * n
            for k in range(n):
                i = j + k
                if i >= n:
                    i -= n
                out[base + k] = low[i] | high
    return out


def _build_g_factors(base_cycle: Sequence[int], dim_base: int, r: int, P: int) -> List[List[int]]:
    """Apply r square lifts; return the P descendant cycles by address.

    Address bit j (0 <= j < r) records the choice at lift j, with 0 for the
    column tour and 1 for the row tour (the earliest choice is the lowest
    bit), matching iteratedClock / hierarchical decoding in the Lean files.
    """
    if P != (1 << r):
        raise ValueError(("P must equal 2^r", P, r))
    current: List[List[int]] = [list(base_cycle)]
    dim = dim_base
    for j in range(r):
        nxt: List[List[int]] = [None] * (1 << (j + 1))  # type: ignore[list-item]
        bit = 1 << j
        for addr, cyc in enumerate(current):
            nxt[addr] = _square_cycle(cyc, dim, 0)
            nxt[addr | bit] = _square_cycle(cyc, dim, 1)
        current = nxt
        dim *= 2
    return current


def _expanded_vertex(
    r_idx: int,
    j: int,
    k: int,
    a_half: int,
    B: int,
    P: int,
) -> tuple[int, int, int]:
    """expandedVertex from SubdividedWiggle.lean in (coarse x, row, offset).

    ``r_idx`` is in [0, a_half), ``j`` in [0, B), ``k`` in [0, P].
    """
    two_a = 2 * a_half
    if k == 0 or k == P:
        b = 0 if k == 0 else 1
        if j == B - 1:
            x = (2 * r_idx + b + 1) % two_a
        else:
            parity = b if (j % 2 == 0) else (1 - b)
            x = 2 * r_idx + parity
        return (x, j, 0)

    # Interior of a subdivided first-axis interval (1 <= k <= P-1).
    if j == B - 1:
        x = 2 * r_idx + 1
    else:
        x = 2 * r_idx
    reversed_row = (j != B - 1) and (j % 2 == 1)
    offset = (P - k) if reversed_row else k
    return (x, j, offset)


def _product_paths(
    rot: Sequence[int],
    h_cycle: Sequence[int],
    dim_g: int,
    dim_h: int,
    P: int,
) -> List[List[int]]:
    """Build the two fork-opened paths for one anchored product.

    ``rot`` is the factor's G cycle rotated so that its representatives
    occur at positions divisible by P.  Its length is L_G = 2*a_half*P.
    ``h_cycle`` is the paired base H Hamilton cycle of length B=2^(2m).
    Returns two paths, each with M_d+1 vertices, in Q_n integer labels.
    """
    L_G = len(rot)
    if L_G % (2 * P) != 0:
        raise ValueError(("bad G cycle length", L_G, P))
    a_half = L_G // (2 * P)
    B = len(h_cycle)
    two_a = 2 * a_half
    cycle_len = a_half * B * (P + 1)  # = M_d

    # Physical product vertex for a fine vertex (x, j, k).
    # The fine first-axis position is x*P+k along the rotated G cycle.
    def phys(x: int, j: int, k: int) -> int:
        g = rot[x * P + k]
        h = h_cycle[j]
        return g | (h << dim_g)

    # C = expandedCycle, T = translatedExpandedCycle (natural index order).
    C: List[int] = [0] * cycle_len
    T: List[int] = [0] * cycle_len
    group = B * (P + 1)
    for idx in range(cycle_len):
        r_idx = idx // group
        rem = idx % group
        j = rem // (P + 1)
        k = rem % (P + 1)
        x0, _, off = _expanded_vertex(r_idx, j, k, a_half, B, P)
        C[idx] = phys(x0, j, off)
        T[idx] = phys((x0 + 1) % two_a, j, off)

    # Anchor C[0] = T[anchor_index] = fine vertex (0,0,0).
    anchor_index = (a_half - 1) * group + P
    # If anything is inconsistent, fail loudly rather than emit bad paths.
    if T[anchor_index] != C[0]:
        raise AssertionError("fork anchor mismatch in subdivided torus")

    # ForkPair.vertices from ForkTransfer.lean:
    #   path false: [D(1), C(0), C(L-1), ..., C(1)]
    #   path true : [C(1), D(0), D(1), ..., D(L-1)]
    # where D(j) = T[anchor_index - j] (the reversed translated tour based
    # at the anchor).  Hence D(0..L-1) is T starting at anchor_index in
    # forward order, and D(1) = T[anchor_index-1].
    path_false: List[int] = [T[(anchor_index - 1) % cycle_len]]
    # r = 0,1,...,L-1 -> C[(-r) mod L] = C[0], C[L-1], ..., C[1]
    path_false.append(C[0])
    for idx in range(cycle_len - 1, 0, -1):
        path_false.append(C[idx])

    path_true: List[int] = [C[1]]
    for off in range(cycle_len):
        path_true.append(T[(anchor_index + off) % cycle_len])

    return [path_false, path_true]


def iter_two_bit_paths(
    n: int,
    d: int,
    *,
    max_path_elements: Optional[int] = None,
) -> Iterator[List[int]]:
    """Yield maximal-length paths of Q_n for odd part d = 2^r + 1.

    Paths are produced in pairs (one anchored product at a time) instead of
    collecting all maximal paths in memory.  Each individual path is still
    materialized, so a path-length guard is applied by default.
    """
    if not isinstance(n, int) or not isinstance(d, int):
        raise TypeError("n and d must be integers")
    if n < 2 or n % 2:
        raise ValueError(f"n must be even, got {n}")
    if d < 3 or d % 2 == 0:
        raise ValueError(f"d must be an odd integer >= 3, got {d}")
    r = d.bit_length() - 1
    P = 1 << r
    if d != P + 1:
        raise ValueError(f"d must have exactly two binary ones (2^r+1), got {d}")
    if n % d != 0:
        raise ValueError(f"d={d} must divide n={n}")
    m = n // (2 * d)
    if m < 1 or 2 * m * d != n:
        raise ValueError(f"expected n = 2*m*d, got n={n}, d={d}")

    M_d = d * (1 << (n - r - 1))
    limit = _DEFAULT_MAX_PATH_ELEMENTS if max_path_elements is None else max_path_elements
    if M_d + 1 > limit:
        raise MemoryError(
            f"two-bit path length {M_d} exceeds the explicit element limit {limit}; "
            "pass a larger max_path_elements only if enough memory is available."
        )

    dim_base = 2 * m
    dim_g = dim_base * P
    B = 1 << dim_base
    L_G = 1 << dim_g

    base_cycles = hamilton_cycles(dim_base)
    if len(base_cycles) != m or any(len(c) != B for c in base_cycles):
        raise ValueError("hamilton_cycles returned an unexpected decomposition")

    for t in range(m):
        base_cycle = base_cycles[t]
        g_cycles = _build_g_factors(base_cycle, dim_base, r, P)
        if len(g_cycles) != P or any(len(c) != L_G for c in g_cycles):
            raise AssertionError("square-lift cycle length mismatch")

        # Inverse cyclic position maps for the P factors over this base t.
        pos_maps: List[List[int]] = []
        for cyc in g_cycles:
            pos = [0] * L_G
            for p, v in enumerate(cyc):
                pos[v] = p
            pos_maps.append(pos)

        # Hierarchical representative decoding: at each physical G vertex
        # exactly one factor address a satisfies position_a(g) == a (mod P).
        owner = [-1] * L_G
        for g in range(L_G):
            found = -1
            for a in range(P):
                if pos_maps[a][g] % P == a:
                    if found != -1:
                        raise AssertionError(
                            ("multiple representative owners", t, g, found, a)
                        )
                    found = a
            if found < 0:
                raise AssertionError(("no representative owner", t, g))
            owner[g] = found
        # Position maps are no longer needed.
        del pos_maps

        # Build the P anchored products for this base factor t.
        # A factor with address a has representatives at original positions
        # == a (mod P); rotating its cycle by a makes them positions 0 mod P.
        for a in range(P):
            cyc = g_cycles[a]
            if a:
                rot = cyc[a:] + cyc[:a]
            else:
                rot = cyc
            # Optional structural check: all representatives of factor a are
            # at rotated positions divisible by P.
            reps = [p for p in range(0, L_G, P) if owner[rot[p]] == a]
            if len(reps) != L_G // P:
                raise AssertionError(("representative count mismatch", t, a))
            if owner[rot[0]] != a:
                raise AssertionError(("rotation start is not a representative", t, a))

            pair = _product_paths(rot, base_cycle, dim_g, dim_base, P)
            for path in pair:
                yield path

        del g_cycles
        del owner


def two_bit_max_paths(n: int, d: int) -> List[List[int]]:
    """Return all maximal-length paths as a list (eager convenience API)."""
    return list(iter_two_bit_paths(n, d))


if __name__ == "__main__":
    import sys
    import time

    from verifier import verify_paths

    if len(sys.argv) >= 3:
        n = int(sys.argv[1])
        d = int(sys.argv[2])
        t0 = time.perf_counter()
        paths = two_bit_max_paths(n, d)
        t1 = time.perf_counter()
        r = d.bit_length() - 1
        k = d * (1 << (n - r - 1))
        verify_paths(n, k, paths)
        t2 = time.perf_counter()
        print(
            f"VERIFIED Q_{n}, d={d}: {len(paths)} paths of length {k} "
            f"(build {t1 - t0:.2f}s, verify {t2 - t1:.2f}s)"
        )
    else:
        print("usage: python two_bit.py n d")
