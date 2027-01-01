#!/usr/bin/env python3
"""Verify the decomposition of Q_6 into four paths of length 48."""
import json
import sys

with open("q6_p48.json", encoding="utf-8") as f:
    data = json.load(f)

n = data["n"]
k = data["k"]
paths = data["paths"]
V = 1 << n

assert (n, k) == (6, 48), (n, k)
assert len(paths) == 4

used = set()
for pi, path in enumerate(paths):
    assert len(path) == k + 1, (pi, len(path))
    assert len(set(path)) == len(path), ("not simple", pi)
    assert all(0 <= v < V for v in path)

    for a, b in zip(path, path[1:]):
        d = a ^ b
        assert d != 0 and (d & (d - 1)) == 0, ("not an edge of Q_6", pi, a, b)
        e = (min(a, b), max(a, b))
        assert e not in used, ("duplicate edge", pi, e)
        used.add(e)

all_edges = {
    (u, v)
    for u in range(V)
    for v in range(V)
    if u < v and ((u ^ v) & ((u ^ v) - 1)) == 0
}
assert used == all_edges, (len(used), len(all_edges))

print(f"VERIFIED: Q_{n} is decomposed into {len(paths)} edge-disjoint paths of length {k}.")
print(f"All {len(used)} edges of Q_{n} are covered exactly once.")
