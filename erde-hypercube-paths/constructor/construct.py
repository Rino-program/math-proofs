#!/usr/bin/env python3
"""Construct an explicit Erde path decomposition of Q_n.

Usage:
    python construct.py n k [--out FILE.json] [--no-verify]

The construction follows the uniform proof of Erde's even-hypercube path
decomposition conjecture:

1. Write k = d * 2^b with d odd.  For even n and admissible k, d | n and
   write n = 2*m*d.  Let r = floor(log2 d), P = 2^r, and
   M_d = d * 2^(n - r - 1).  Then k | M_d.
2. Construct a decomposition of Q_n into maximal-length P_{M_d} paths.
3. Cut every maximal path into consecutive P_k segments.

Maximal-length constructions used for odd parts:
    d = 1                 -> Hamilton decomposition of Q_n, split in half
    d = 2^r + 1           -> uniform two-bit construction (two_bit.py)
    d = 7, 15, 2^(r+1)-1  -> Mersenne construction (mersenne.py)
    other d >= 11         -> higher-weight construction (nonmersenne.py)

For n = 6, 10, 12, precomputed certificates are used for their odd parts
3, 5, 3; these are independent explicit certificates checked on load.

Large instances can be streamed directly to JSON with --out; paths are never
all held in memory at once when using the streaming generators.
"""
from __future__ import annotations

import argparse
import importlib
import json
import os
import sys
from pathlib import Path
from typing import Iterator, List, Sequence

from verifier import verify_paths, cut_max_paths

HERE = Path(__file__).resolve().parent
CERT_DIR = HERE / "certs"

# precomputed maximal-length certificates: (n, d) -> (filename, path length)
CERTS = {
    (6, 3): ("q6_p48.json", 48),
    (10, 5): ("q10_p640.json", 640),
    (12, 3): ("q12_p3072.json", 3072),
}


def odd_part(k: int) -> tuple[int, int]:
    b = 0
    while k % 2 == 0:
        k //= 2
        b += 1
    return k, b


def max_length(n: int, d: int) -> int:
    r = d.bit_length() - 1
    return d * (1 << (n - r - 1))


def validate_parameters(n: int, k: int) -> tuple[int, int, int]:
    if n < 2 or n % 2:
        raise ValueError(f"n must be an even integer >= 2, got {n}")
    V = 1 << n
    if k < 1 or k >= V:
        raise ValueError(f"k must satisfy 1 <= k < 2^n = {V}, got {k}")
    E = n * (1 << (n - 1))
    if E % k:
        raise ValueError(f"k={k} must divide n*2^(n-1) = {E}")
    d, _ = odd_part(k)
    if n % d:
        raise ValueError(f"odd part d={d} of k must divide n={n}")
    M = max_length(n, d)
    if M % k:
        raise AssertionError("internal: k must divide M_d")
    return d, M, E


def split_cycle_to_max_paths(cyc: Sequence[int]) -> list[list[int]]:
    L = len(cyc)
    assert L % 2 == 0
    h = L // 2
    return [list(cyc[: h + 1]), list(cyc[h:]) + [cyc[0]]]


def iter_max_paths_for_odd_part(n: int, d: int) -> Iterator[Sequence[int]]:
    """Yield paths of length M_d partitioning E(Q_n)."""
    if (n, d) in CERTS:
        fn, m = CERTS[(n, d)]
        data = json.loads((CERT_DIR / fn).read_text(encoding="utf-8"))
        paths = data["paths"]
        assert data["n"] == n and data["k"] == m
        verify_paths(n, m, paths)
        for p in paths:
            yield p
        return

    if d == 1:
        from hamilton import hamilton_cycles

        for cyc in hamilton_cycles(n):
            for p in split_cycle_to_max_paths(cyc):
                yield p
        return

    r = d.bit_length() - 1
    P = 1 << r
    if d == P + 1:
        from two_bit import iter_two_bit_paths

        yield from iter_two_bit_paths(n, d)
        return

    if d == (1 << (r + 1)) - 1:  # Mersenne d = 2^(r+1)-1, r>=2
        mers = importlib.import_module("mersenne")
        if hasattr(mers, "iter_mersenne_paths"):
            yield from mers.iter_mersenne_paths(n, d)
        else:
            for p in mers.mersenne_max_paths(n, d):
                yield p
        return

    nonmers = importlib.import_module("nonmersenne")
    if hasattr(nonmers, "iter_nonmersenne_paths"):
        yield from nonmers.iter_nonmersenne_paths(n, d)
    else:
        for p in nonmers.nonmersenne_max_paths(n, d):
            yield p


def iter_paths(n: int, k: int) -> Iterator[list[int]]:
    """Yield all P_k paths of the constructed decomposition lazily."""
    d, M, _ = validate_parameters(n, k)
    if M == k:
        for p in iter_max_paths_for_odd_part(n, d):
            yield list(p)
        return
    for p in iter_max_paths_for_odd_part(n, d):
        L = len(p) - 1
        assert L == M, (L, M)
        assert L % k == 0, (L, k)
        for start in range(0, L, k):
            yield list(p[start:start + k + 1])


def _edge_id(u: int, v: int, n: int) -> int:
    """Stable id in [0, n*2^n) for undirected cube edge {u,v}."""
    a, b = (u, v) if u < v else (v, u)
    d = (a ^ b).bit_length() - 1
    return a * n + d


class StreamingVerifier:
    """Validate a stream of P_k paths using a compact edge bitset."""

    def __init__(self, n: int, k: int):
        if n < 2 or n % 2 or k < 1 or k >= (1 << n) or (n * (1 << (n - 1))) % k:
            raise AssertionError(("inadmissible (n,k)", n, k))
        self.n = n
        self.k = k
        self.V = 1 << n
        self.expected_edges = n * (1 << (n - 1))
        self.expected_paths = self.expected_edges // k
        # Allocate lazily on the first path so a generator guard can reject
        # huge parameters before this bitset is allocated.
        self.bits = None
        self._bit_count = n * self.V
        self.count = 0
        self.edges = 0

    def _ensure_bits(self) -> None:
        if self.bits is None:
            self.bits = bytearray((self._bit_count + 7) // 8)

    def _mark(self, eid: int) -> bool:
        byte, bit = eid >> 3, eid & 7
        mask = 1 << bit
        if self.bits[byte] & mask:
            return False
        self.bits[byte] |= mask
        return True

    def feed(self, path: Sequence[int]) -> None:
        self._ensure_bits()
        k = self.k
        assert len(path) == k + 1, ("length", self.count, len(path), k)
        # Check distinct vertices. Using a set keeps memory O(k).
        assert len(set(path)) == k + 1, ("not simple", self.count)
        for v in path:
            assert isinstance(v, int) and 0 <= v < self.V, ("vertex", self.count, v)
        for a, b in zip(path, path[1:]):
            d = a ^ b
            assert d and (d & (d - 1)) == 0, ("not an edge", self.count, a, b)
            assert self._mark(_edge_id(a, b, self.n)), ("duplicate edge", self.count, a, b)
            self.edges += 1
        self.count += 1

    def finish(self) -> None:
        assert self.count == self.expected_paths, (self.count, self.expected_paths)
        assert self.edges == self.expected_edges, (self.edges, self.expected_edges)


def construct(n: int, k: int, do_verify: bool = True) -> list[list[int]]:
    """Eager convenience API; for large inputs use iter_paths / StreamingVerifier."""
    paths = list(iter_paths(n, k))
    if do_verify:
        verify_paths(n, k, paths)
    return paths


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n", type=int)
    ap.add_argument("k", type=int)
    ap.add_argument("--out", "-o", default=None)
    ap.add_argument("--no-verify", action="store_true")
    args = ap.parse_args(argv)

    validate_parameters(args.n, args.k)
    ver = None if args.no_verify else StreamingVerifier(args.n, args.k)

    if args.out:
        tmp = args.out + ".tmp"
        count = 0
        try:
            with open(tmp, "w", encoding="utf-8") as fh:
                fh.write('{"n":%d,"k":%d,"paths":[' % (args.n, args.k))
                first = True
                for p in iter_paths(args.n, args.k):
                    count += 1
                    if ver is not None:
                        ver.feed(p)
                    if not first:
                        fh.write(",")
                    first = False
                    json.dump(p, fh, separators=(",", ":"))
                fh.write("]}")
            if ver is not None:
                ver.finish()
            os.replace(tmp, args.out)
        except BaseException:
            if os.path.exists(tmp):
                os.remove(tmp)
            raise
        print(f"wrote {args.out} ({count} paths, length {args.k} each)")
    else:
        count = 0
        for p in iter_paths(args.n, args.k):
            if ver is not None:
                ver.feed(p)
            count += 1
        if ver is not None:
            ver.finish()
            print(f"VERIFIED: Q_{args.n} decomposed into {count} edge-disjoint paths of length {args.k}")
        else:
            print(f"GENERATED {count} paths of length {args.k} for Q_{args.n} (verification skipped)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
