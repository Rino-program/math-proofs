#!/usr/bin/env python3
"""Verify a decomposition of Q_12 into eight paths of length 3072.

Usage: python verify_q12_p3072.py [q12_p3072.json]
"""
import json
import sys

fn = sys.argv[1] if len(sys.argv) > 1 else "q12_p3072.json"
data = json.load(open(fn, encoding="utf-8"))
n = data["n"]
k = data["k"]
paths = data["paths"]
assert (n, k) == (12, 3072), (n, k)
assert len(paths) == 8, len(paths)
V = 1 << n
used = set()
for pi, path in enumerate(paths):
    assert len(path) == k + 1, (pi, len(path))
    assert len(set(path)) == len(path), ("not simple", pi)
    assert all(0 <= v < V for v in path)
    for a, b in zip(path, path[1:]):
        d = a ^ b
        assert d != 0 and (d & (d - 1)) == 0, ("not a cube edge", pi, a, b)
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
print(f"VERIFIED: Q_{n} decomposed into 8 edge-disjoint paths of length {k}; all {len(used)} edges covered exactly once.")
