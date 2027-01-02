"""Verification and timing for hamilton.hamilton_cycles."""
from __future__ import annotations

import sys
import time
from typing import List

from hamilton import hamilton_cycles


def verify(n: int) -> float:
    V = 1 << n
    expected_cycles = n // 2
    expected_edges = n * (1 << (n - 1))

    t0 = time.perf_counter()
    cycles = hamilton_cycles(n)
    t_build = time.perf_counter() - t0

    assert isinstance(cycles, list), "result is not a list"
    assert len(cycles) == expected_cycles, (
        "cycle count", len(cycles), expected_cycles)

    used: set[int] = set()
    total_vertices = 0
    for ci, cycle in enumerate(cycles):
        N = len(cycle)
        assert N == V, ("cycle length", ci, N, V)
        total_vertices += N

        assert all(isinstance(v, int) and 0 <= v < V for v in cycle), (
            "vertex out of range", ci)
        assert len(set(cycle)) == V, ("vertices not distinct", ci)

        # Every cyclic consecutive pair must differ in exactly one bit.
        for i in range(V):
            a = cycle[i]
            b = cycle[(i + 1) % V]
            d = a ^ b
            assert d and (d & (d - 1)) == 0, (
                "not an edge", ci, i, a, b)
            e = a if a < b else b
            f = b if a < b else a
            key = (e << n) | f
            assert key not in used, ("duplicate edge", ci, i, e, f)
            used.add(key)

    assert total_vertices == expected_edges, (
        "total cycle edges", total_vertices, expected_edges)
    assert len(used) == expected_edges, (
        "covered edges", len(used), expected_edges)

    t_verify = time.perf_counter() - t0 - t_build
    print(f"n={n:2d}: OK  cycles={len(cycles):2d}  length={V:6d}  "
          f"edges={len(used):7d}  build={t_build:.4f}s  verify={t_verify:.4f}s")
    return t_build + t_verify


def main() -> None:
    dims = [2, 4, 6, 8, 10, 12]
    if len(sys.argv) > 1:
        dims = [int(x) for x in sys.argv[1:]]
    print("Verifying explicit Hamilton decompositions of Q_n")
    total = 0.0
    for n in dims:
        if n < 2 or n % 2:
            raise SystemExit(f"invalid n: {n}")
        total += verify(n)
    print(f"All {len(dims)} dimensions verified; total runtime {total:.4f}s")


if __name__ == "__main__":
    main()
