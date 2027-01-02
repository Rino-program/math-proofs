"""Generic validation and cutting helpers for hypercube path decompositions."""
from __future__ import annotations

from typing import Iterable, List, Sequence

Path = List[int]


def is_admissible(n: int, k: int) -> bool:
    if n < 2 or n % 2:
        return False
    if k < 1 or k >= (1 << n):
        return False
    return (n * (1 << (n - 1))) % k == 0


def verify_paths(n: int, k: int, paths: Sequence[Sequence[int]]) -> None:
    """Raise AssertionError unless paths partition E(Q_n) into P_k copies."""
    V = 1 << n
    if n < 2 or n % 2 or k < 1 or k >= V or (n * (1 << (n - 1))) % k:
        raise AssertionError(("inadmissible (n,k)", n, k))
    expected_edges = n * (1 << (n - 1))
    expected_paths = expected_edges // k
    assert len(paths) == expected_paths, (len(paths), expected_paths)
    used = set()
    for pi, path in enumerate(paths):
        assert len(path) == k + 1, ("length", pi, len(path), k)
        assert len(set(path)) == k + 1, ("not simple", pi)
        for v in path:
            assert isinstance(v, int) and 0 <= v < V, ("vertex", pi, v)
        for a, b in zip(path, path[1:]):
            d = a ^ b
            assert d and (d & (d - 1)) == 0, ("not an edge", pi, a, b)
            e = (a, b) if a < b else (b, a)
            assert e not in used, ("duplicate edge", pi, e)
            used.add(e)
    assert len(used) == expected_edges, (len(used), expected_edges)


def cut_max_paths(n: int, paths: Sequence[Sequence[int]], k: int) -> List[Path]:
    """Cut every path into consecutive k-edge pieces (paths may share endpoints)."""
    out: List[Path] = []
    for pi, path in enumerate(paths):
        L = len(path) - 1
        assert L % k == 0, ("max path not divisible by k", pi, L, k)
        for start in range(0, L, k):
            out.append(list(path[start:start + k + 1]))
    verify_paths(n, k, out)
    return out
