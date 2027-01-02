"""Explicit Hamilton decomposition of the even-dimensional hypercube Q_n.

`hamilton_cycles(n)` returns n//2 Hamilton cycles whose undirected edges
partition E(Q_n).  Vertices are integers 0 .. 2^n - 1 (bit i = coordinate i).

The construction is the inductive C_4-product construction from the Lean
development (EvenHamilton.lean / HamiltonPartition.lean), with the
`Classical.choose` edge selection replaced by the explicit greedy selection
used in the proof of `select_disjoint_edges`.
"""
from __future__ import annotations

from typing import List, Tuple


def _row_of(bit: bool) -> int:
    """Row index of primary bit False/True: 1 or 2 (Q_2 labels)."""
    return 2 if bit else 1


def _build_next(cycles: List[List[int]], dim: int) -> List[List[int]]:
    """Lift a Hamilton decomposition of Q_dim to one of Q_{dim+2}."""
    N = 1 << dim  # number of old vertices
    f = len(cycles)
    if N < 4 or N != 1 << dim or 2 * f != dim:
        raise ValueError("invalid decomposition input")

    # ------------------------------------------------------------------
    # 1. Greedy selection of one edge per old cycle with pairwise distinct
    #    endpoints (the explicit version of select_disjoint_edges).
    # ------------------------------------------------------------------
    blocked: set[int] = set()
    sel_t = [0] * f
    sel_e0 = [0] * f
    sel_e1 = [0] * f
    for i, C in enumerate(cycles):
        found = -1
        for t in range(N):
            a = C[t]
            b = C[(t + 1) % N]
            if a not in blocked and b not in blocked:
                found = t
                break
        if found < 0:
            raise RuntimeError("greedy disjoint edge selection failed")
        t = found
        a = cycles[i][t]
        b = cycles[i][(t + 1) % N]
        sel_t[i] = t
        sel_e0[i] = a
        sel_e1[i] = b
        blocked.add(a)
        blocked.add(b)

    # ------------------------------------------------------------------
    # 2. Normalize cycle 0 so its selected edge is the closing edge
    #    (positions N-1 and 0).  C0rot is the new base cycle.
    # ------------------------------------------------------------------
    C0 = cycles[0]
    t0 = sel_t[0]
    C0rot = [C0[(t0 + 1 + j) % N] for j in range(N)]
    pos0 = {v: j for j, v in enumerate(C0rot)}

    # ------------------------------------------------------------------
    # 3. Normalized other cycles and the chord matching in C0 coordinates.
    #    Chords are indexed r = 0..k-1 and correspond to old cycle r+1.
    # ------------------------------------------------------------------
    k = f - 1
    lower = [0] * k
    upper = [0] * k
    # role[j]: 0 ordinary, 1 lower endpoint, 2 upper endpoint
    role = [0] * N
    owner = [-1] * N
    other_norm: List[List[int]] = []

    for i in range(1, f):
        C = cycles[i]
        t = sel_t[i]
        a = sel_e0[i]
        b = sel_e1[i]
        pa = pos0[a]
        pb = pos0[b]
        if pa < pb:
            # start at a (lower position), walk backwards so b is last
            L, U = pa, pb
            O = [C[(t - j) % N] for j in range(N)]
        else:
            # start at b (lower position), walk forwards so a is last
            L, U = pb, pa
            O = [C[(t + 1 + j) % N] for j in range(N)]
        if not (0 < L < U < N - 1):
            raise RuntimeError("selected endpoints overlap base selected edge")
        r = i - 1
        lower[r] = L
        upper[r] = U
        role[L] = 1
        role[U] = 2
        owner[L] = r
        owner[U] = r
        other_norm.append(O)

    # ------------------------------------------------------------------
    # 4. Descending scan state (HamiltonScan.state).
    # ------------------------------------------------------------------
    state = [False] * N
    state[N - 2] = False
    for j in range(N - 2, 0, -1):
        if role[j] == 2:  # upper: no toggle
            state[j - 1] = state[j]
        else:
            state[j - 1] = not state[j]

    # ------------------------------------------------------------------
    # 5. The scan word W as a list of (base index, row in {1,2,3}).
    # ------------------------------------------------------------------
    W: List[Tuple[int, int]] = [(N - 1, 1)]
    for j in range(N - 2, 0, -1):
        sj = state[j]
        rj = role[j]
        if rj == 2:  # upper
            W.append((j, _row_of(sj)))
        elif rj == 1:  # lower
            r = owner[j]
            U = upper[r]
            sU = state[U]
            if sj == sU:
                W.extend([
                    (j, _row_of(sj)), (j, 3),
                    (U, 3), (U, _row_of(not sU)),
                    (j, _row_of(not sj)),
                ])
            else:
                W.extend([
                    (j, _row_of(sj)), (U, _row_of(sj)),
                    (U, 3), (j, 3), (j, _row_of(not sj)),
                ])
        else:  # ordinary
            W.extend([
                (j, _row_of(sj)), (j, 3), (j, _row_of(not sj)),
            ])
    W.append((0, _row_of(state[0])))
    if len(W) != 3 * N - 4:
        raise RuntimeError("internal scan length error")

    # ------------------------------------------------------------------
    # 6. The two residual cycles R0 and R1 in base/row coordinates.
    # ------------------------------------------------------------------
    if state[0]:  # True
        R0 = ([(j, 0) for j in range(N)]
              + [(N - 1, 2), (N - 1, 3), (0, 3), (0, 1)]
              + W)
        R1 = ([(j, 3) for j in range(N)]
              + [(N - 1, 1), (N - 1, 0), (0, 0)]
              + [(j, 3 - row) for j, row in reversed(W)]
              + [(0, 2)])
    else:
        R0 = ([(j, 0) for j in range(N)]
              + W
              + [(0, 3), (N - 1, 3), (N - 1, 2), (0, 2)])
        R1 = ([(j, 3) for j in range(N)]
              + [(N - 1, 1), (0, 1), (0, 0), (N - 1, 0)]
              + [(j, 3 - row) for j, row in W])
    if len(R0) != 4 * N or len(R1) != 4 * N:
        raise RuntimeError("internal residual length error")

    def lift(pair: Tuple[int, int]) -> int:
        base, row = pair
        return C0rot[base] + (row << dim)

    new_cycles: List[List[int]] = [
        [lift(p) for p in R0],
        [lift(p) for p in R1],
    ]

    # ------------------------------------------------------------------
    # 7. One four-row cycle for each old cycle 1..f-1.
    #    K = P(row 0) + reverse P(oRow) + P(row 3) + reverse P(sRow).
    # ------------------------------------------------------------------
    for r in range(k):
        O = other_norm[r]
        s = state[upper[r]]
        sRow = 2 if s else 1
        oRow = 1 if s else 2
        rows_seq = (
            [(j, 0) for j in range(N)]
            + [(j, oRow) for j in range(N - 1, -1, -1)]
            + [(j, 3) for j in range(N)]
            + [(j, sRow) for j in range(N - 1, -1, -1)]
        )
        new_cycles.append([O[j] + (row << dim) for j, row in rows_seq])

    return new_cycles


_DEFAULT_MAX_CYCLE_ELEMENTS = 24_000_000


def hamilton_cycles(
    n: int,
    *,
    max_cycle_elements: int | None = None,
) -> List[List[int]]:
    """Return an explicit Hamilton decomposition of Q_n for even n >= 2.

    The result has n//2 cycles, each of length 2^n, with vertices in
    [0, 2^n).  Consecutive vertices (cyclically) differ in exactly one bit,
    and the undirected edges over all cycles partition E(Q_n).

    This is an eager recursive construction: it stores all n/2 cycles at once.
    By default it refuses inputs whose total stored vertex entries would exceed
    24 million (roughly Q_22 and above) instead of risking instant OOM.
    """
    if not isinstance(n, int) or n < 2 or n % 2:
        raise ValueError("n must be an even integer >= 2")
    limit = _DEFAULT_MAX_CYCLE_ELEMENTS if max_cycle_elements is None else max_cycle_elements
    total_elements = (n // 2) * (1 << n)
    if total_elements > limit:
        raise MemoryError(
            f"Hamilton decomposition of Q_{n} stores {total_elements} vertex entries "
            f"(limit {limit}); this eager implementation is not streaming. "
            "Pass a larger max_cycle_elements only if enough memory is available."
        )
    cycles: List[List[int]] = [[0, 1, 3, 2]]  # literal Q_2 cycle
    dim = 2
    while dim < n:
        cycles = _build_next(cycles, dim)
        dim += 2
    return cycles


if __name__ == "__main__":
    for c in hamilton_cycles(4):
        print(c)
