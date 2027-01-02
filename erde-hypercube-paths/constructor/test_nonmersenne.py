"""Unit tests for nonmersenne.py building blocks and toy folded cycles.

Run:  python test_nonmersenne.py
      python test_nonmersenne.py --full     (adds the 46M-edge Q_22 check;
                                               takes a couple of minutes)
"""
from __future__ import annotations

import random
import time
from array import array
from types import SimpleNamespace
from typing import Dict, List, Sequence, Set, Tuple

import nonmersenne as nm


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def edge_key(a: int, b: int, n: int) -> int:
    """Canonical undirected cube-edge index in [0, n*2^(n-1))."""
    d = a ^ b
    assert d and (d & (d - 1)) == 0, ("not a cube edge", a, b)
    k = d.bit_length() - 1
    low = a if ((a >> k) & 1) == 0 else b
    # remove bit k from low to get a (n-1)-bit index
    lower = low & ((1 << k) - 1)
    upper = low >> (k + 1)
    rest = lower | (upper << k)
    return k * (1 << (n - 1)) + rest


def path_edges(path: Sequence[int], n: int) -> List[int]:
    return [edge_key(a, b, n) for a, b in zip(path, path[1:])]


def verify_path_shape(path: Sequence[int], n: int, length: int) -> None:
    assert len(path) == length + 1, ("path length", len(path), length)
    assert len(set(path)) == len(path), "path not simple"
    for v in path:
        assert 0 <= v < (1 << n), ("vertex range", v)
    for a, b in zip(path, path[1:]):
        d = a ^ b
        assert d and (d & (d - 1)) == 0, ("not cube edge", a, b)


def gray_cycle(dim: int) -> List[int]:
    """A cyclic binary-reflected Gray code Hamilton cycle of Q_dim (dim>=2)."""
    N = 1 << dim
    cyc = [i ^ (i >> 1) for i in range(N)]
    for i in range(N):
        a, b = cyc[i], cyc[(i + 1) % N]
        d = a ^ b
        assert d and (d & (d - 1)) == 0
    return cyc


# ---------------------------------------------------------------------------
# 1. Parameters and turn pattern
# ---------------------------------------------------------------------------

def test_parameters() -> None:
    p11 = nm.extract_params(22, 11)
    assert (p11.m, p11.P, p11.L, p11.b, p11.A) == (1, 8, 2, 1, 4)
    assert p11.dimG == 16 and p11.dimH == 4 and p11.dimJ == 2
    assert p11.path_length == 11 * (1 << 18)
    assert p11.num_paths == 16

    p13 = nm.extract_params(26, 13)
    assert (p13.m, p13.P, p13.L, p13.b, p13.A) == (1, 8, 4, 1, 2)
    assert p13.isolated

    p27 = nm.extract_params(54, 27)
    assert (p27.m, p27.P, p27.L, p27.b, p27.A) == (1, 16, 8, 3, 2)
    assert p27.isolated and p27.b == 3

    for bad_n, bad_d in [(14, 7), (30, 15), (22, 9), (22, 13)]:
        try:
            nm.extract_params(bad_n, bad_d)
        except ValueError:
            pass
        else:
            raise AssertionError(("should reject", bad_n, bad_d))
    print("test_parameters: OK")


def test_anti_pattern() -> None:
    for L, b in [(2, 1), (4, 1), (4, 3), (8, 1), (8, 3), (8, 5)]:
        period = 2 * L
        for i in range(2 * period):
            a = nm.anti_core(L, b, i % period)
            c = nm.anti_core(L, b, (i + 1) % period)
            assert (a == c) == (i % L < b), (L, b, i, a, c)
    print("test_anti_pattern: OK")


# ---------------------------------------------------------------------------
# 2. Coarse Euler orbit and small fine traversal
# ---------------------------------------------------------------------------

def toy_params(K: int, A: int, B: int, L: int, b: int, z: int,
               dimG: int = 5, dimH: int = 2) -> SimpleNamespace:
    period = 2 * L
    assert K % period == 0
    E = K * B * (A + 1)
    q = b * K * B // L
    return SimpleNamespace(
        K=K, A=A, B=B, L=L, b=b, z=z, E=E, q=q,
        dimG=dimG, dimH=dimH,
    )


def test_fine_small() -> None:
    toy = toy_params(K=16, A=2, B=4, L=4, b=1, z=1)
    fd = nm.build_fine_data(toy)
    assert len(fd.xs) == toy.E and len(fd.js) == toy.E
    assert len(fd.mark_pos) == toy.q
    assert fd.mark_pos == sorted(set(fd.mark_pos))
    assert fd.mark_cut[0] == 0 and all(x >= 0 for x in fd.mark_cut)
    assert sum(fd.gaps) == toy.E
    assert all(g > 0 for g in fd.gaps)
    # Coordinates within ranges.
    assert all(0 <= x < toy.K * toy.A for x in fd.xs)
    assert all(0 <= j < toy.B for j in fd.js)

    toy2 = toy_params(K=8, A=4, B=4, L=2, b=1, z=2)
    fd2 = nm.build_fine_data(toy2)
    assert len(fd2.xs) == toy2.E
    assert len(fd2.mark_pos) == toy2.q
    assert sum(fd2.gaps) == toy2.E
    print("test_fine_small: OK")


# ---------------------------------------------------------------------------
# 3. Stack matching and Hall coloring
# ---------------------------------------------------------------------------

def test_stack_matching() -> None:
    for _ in range(200):
        n_pairs = random.randint(2, 20)
        bits = [0] * n_pairs + [1] * n_pairs
        random.shuffle(bits)
        pairs, mate0 = nm.stack_noncrossing_matching(bits)
        assert len(pairs) == n_pairs
        used = set()
        for a, b in pairs:
            assert 0 <= a < b < len(bits)
            assert bits[a] != bits[b]
            used.add(a)
            used.add(b)
        assert len(used) == len(bits)
        # Noncrossing: no interleaving a<c<b<d.
        for i, (a, b) in enumerate(pairs):
            for c, d in pairs[i + 1:]:
                assert not (a < c < b < d), (pairs, (a, b), (c, d))
                assert not (c < a < d < b)
        # mate0 consistency
        assert any(a == 0 and b == mate0 for a, b in pairs)
    print("test_stack_matching: OK")


def test_hall_coloring() -> None:
    random.seed(12345)
    for b in (1, 2, 3, 4):
        # Physical vertices with physical parity (popcount mod 2) equal to 0/1.
        left_vertices = [0, 3, 5, 6, 9, 10]
        right_vertices = [1, 2, 4, 7, 8, 11]
        assert all(v.bit_count() % 2 == 0 for v in left_vertices)
        assert all(v.bit_count() % 2 == 1 for v in right_vertices)
        N = len(left_vertices)
        perms = []
        for _ in range(b):
            p = list(range(N))
            random.shuffle(p)
            perms.append(p)
        chords = []
        for p in perms:
            for l, r in enumerate(p):
                Yl = left_vertices[l]
                Yr = right_vertices[r]
                # randomly swap endpoint order to test normalization
                chords.append((Yl, Yr) if random.randrange(2) else (Yr, Yl))
        colors = nm.color_regular_bipartite_chords(chords, b)
        assert len(colors) == len(chords)
        # Verify properness: at each physical vertex every color once.
        inc: Dict[int, List[int]] = {}
        for (Y1, Y2), c in zip(chords, colors):
            assert 0 <= c < b
            inc.setdefault(Y1, []).append(c)
            inc.setdefault(Y2, []).append(c)
        for v, cs in inc.items():
            assert len(cs) == b and sorted(cs) == list(range(b)), (v, cs)
    print("test_hall_coloring: OK")


# ---------------------------------------------------------------------------
# 4. Toy fold + fork (both buffered A=4 and isolated A=2)
# ---------------------------------------------------------------------------

def _toy_fold_case(K: int, A: int, L: int, b: int, z: int, isolated: bool):
    toy = toy_params(K=K, A=A, B=4, L=L, b=b, z=z, dimG=5, dimH=2)
    fd = nm.build_fine_data(toy)
    dimG, dimH, dimJ = 5, 2, 2
    dimY = dimG + dimH
    n_toy = dimY + dimJ
    NG = K * A
    B = toy.B
    # G/H/J physical cubes
    Gcycle = gray_cycle(dimG)                  # length NG
    assert len(Gcycle) == NG
    Gpos = [0] * NG
    for i, v in enumerate(Gcycle):
        Gpos[v] = i
    Hcycle = nm.normalized_h_factors(dimH)[0]
    Jlayers = nm.build_j_layers(
        SimpleNamespace(dimJ=dimJ, m=1, b=1)
    )
    assert len(Jlayers) == 1
    layer = Jlayers[0]
    # base Y for every cut index
    baseY = array("I", [0]) * toy.E
    first = fd.first
    for cut in range(toy.E):
        orig = cut + first
        if orig >= toy.E:
            orig -= toy.E
        baseY[cut] = Gcycle[fd.xs[orig]] | (Hcycle[fd.js[orig]] << dimG)
    # Mark word, parities (physical parity), stack matching.
    markY = [baseY[t] for t in fd.mark_cut]
    par = [y.bit_count() & 1 for y in markY]
    pairs, mate0 = nm.stack_noncrossing_matching(par)
    labels = [0] * toy.q
    C = nm.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                      Jlayers, 0, layer.r, dimY, "I")
    D = nm.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                      Jlayers, 1, layer.r, dimY, "I")
    Lc = len(C)
    assert Lc == layer.r * (toy.E + toy.q)
    assert len(D) == Lc
    for name, X in [("C", C), ("D", D)]:
        assert len(set(X)) == Lc, (name, "not simple")
        for i in range(Lc):
            u, v = X[i], X[(i + 1) % Lc]
            d = u ^ v
            assert d and (d & (d - 1)) == 0, (name, i, "bad edge")
    # Edge coverage of the full local host.
    maskY = (1 << dimY) - 1
    maskG = (1 << dimG) - 1
    # Expected base host edges in Y (G-cycle edges at every H vertex and
    # H-cycle edges at G grid positions divisible by A), each at every J vertex.
    base_edges: Set[int] = set()
    for jv in range(layer.N):
        jtag = jv << dimY
        # G-cycle edges at every H physical vertex
        for hv in range(B):
            htag = hv << dimG
            for t in range(NG):
                g1 = Gcycle[t]
                g2 = Gcycle[(t + 1) % NG]
                Y1 = g1 | htag
                Y2 = g2 | htag
                u = Y1 | jtag
                v = Y2 | jtag
                base_edges.add(edge_key(u, v, n_toy))
        # H-cycle edges at grid reps (oriented G position % A == 0)
        for t in range(0, NG, A):
            gtag = Gcycle[t]
            for h_idx in range(B):
                h1 = Hcycle[h_idx]
                h2 = Hcycle[(h_idx + 1) % B]
                u = (gtag | (h1 << dimG)) | jtag
                v = (gtag | (h2 << dimG)) | jtag
                base_edges.add(edge_key(u, v, n_toy))
    # Marked J-cycle edges at each mark occurrence.
    mark_edges: Set[int] = set()
    for j in range(toy.q):
        ytag = markY[j]
        # labels all zero -> layer 0
        R = layer.R
        for q in range(layer.N):
            u = ytag | (R[q] << dimY)
            v = ytag | (R[(q + 1) % layer.N] << dimY)
            mark_edges.add(edge_key(u, v, n_toy))
    expected = base_edges | mark_edges
    assert len(expected) == 2 * Lc, (len(expected), 2 * Lc)
    out_edges: Set[int] = set()
    for X in (C, D):
        for i in range(Lc):
            out_edges.add(edge_key(X[i], X[(i + 1) % Lc], n_toy))
    assert len(out_edges) == 2 * Lc, ("output edge count", len(out_edges), 2 * Lc)
    assert out_edges == expected, "folded cycles do not cover the local host"
    # Fork opening
    if isolated:
        i0 = b + 1
        uY = Gcycle[A * i0] | (Hcycle[B - 1] << dimG)
        def internal_pred(v: int) -> bool:
            return Gpos[v & maskG] % A == 1
        paths = nm.fork_open_cycles(
            C, D, uY, maskY, "I", True, internal_pred
        )
    else:
        uY = baseY[fd.mark_cut[1]]
        paths = nm.fork_open_cycles(C, D, uY, maskY, "I", False, None)
    cycle_edges = set()
    for X in (C, D):
        for i in range(Lc):
            cycle_edges.add(edge_key(X[i], X[(i + 1) % Lc], n_toy))
    path_edge_list: List[int] = []
    for path in paths:
        verify_path_shape(path, n_toy, Lc)
        path_edge_list.extend(path_edges(path, n_toy))
    assert len(path_edge_list) == 2 * Lc
    assert set(path_edge_list) == cycle_edges
    assert len(set(path_edge_list)) == 2 * Lc, "fork paths share an edge"
    return toy


def test_fold_toy_multi_layer() -> None:
    """Toy fold using two J layers and chord-dependent labels."""
    toy = toy_params(K=8, A=4, B=4, L=2, b=1, z=2, dimG=5, dimH=2)
    fd = nm.build_fine_data(toy)
    dimG, dimH, dimJ = 5, 2, 4       # Q_4 has two Hamilton factors
    dimY = dimG + dimH
    n_toy = dimY + dimJ
    NG = toy.K * toy.A
    Gcycle = gray_cycle(dimG)
    Hcycle = nm.normalized_h_factors(dimH)[0]
    Jlayers = nm.build_j_layers(SimpleNamespace(dimJ=dimJ, m=1, b=2))
    assert len(Jlayers) == 2
    layer0 = Jlayers[0]
    baseY = array("I", [0]) * toy.E
    first = fd.first
    for cut in range(toy.E):
        orig = cut + first
        if orig >= toy.E:
            orig -= toy.E
        baseY[cut] = Gcycle[fd.xs[orig]] | (Hcycle[fd.js[orig]] << dimG)
    markY = [baseY[t] for t in fd.mark_cut]
    par = [y.bit_count() & 1 for y in markY]
    pairs, mate0 = nm.stack_noncrossing_matching(par)
    labels = [-1] * toy.q
    # Assign the active chord label 1 and color the other chords alternately.
    for idx, (u, v) in enumerate(pairs):
        col = 1 if u == 0 else (idx & 1)
        labels[u] = labels[v] = col
    assert labels[0] == 1 and labels[mate0] == 1
    assert all(x in (0, 1) for x in labels)
    C = nm.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                      Jlayers, 0, layer0.r, dimY, "I")
    D = nm.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                      Jlayers, 1, layer0.r, dimY, "I")
    Lc = len(C)
    assert Lc == layer0.r * (toy.E + toy.q)
    for name, X in [("C", C), ("D", D)]:
        assert len(set(X)) == Lc, (name, "not simple")
        for i in range(Lc):
            u, v = X[i], X[(i + 1) % Lc]
            d = u ^ v
            assert d and (d & (d - 1)) == 0, (name, i, "bad edge")
    maskY = (1 << dimY) - 1
    base_edges: Set[int] = set()
    for jv in range(layer0.N):
        jtag = jv << dimY
        for hv in range(toy.B):
            htag = hv << dimG
            for t in range(NG):
                u = (Gcycle[t] | htag) | jtag
                v = (Gcycle[(t + 1) % NG] | htag) | jtag
                base_edges.add(edge_key(u, v, n_toy))
        for t in range(0, NG, toy.A):
            gtag = Gcycle[t]
            for hi in range(toy.B):
                u = (gtag | (Hcycle[hi] << dimG)) | jtag
                v = (gtag | (Hcycle[(hi + 1) % toy.B] << dimG)) | jtag
                base_edges.add(edge_key(u, v, n_toy))
    mark_edges: Set[int] = set()
    for j in range(toy.q):
        layer = Jlayers[labels[j]]
        ytag = markY[j]
        R = layer.R
        for q in range(layer.N):
            u = ytag | (R[q] << dimY)
            v = ytag | (R[(q + 1) % layer.N] << dimY)
            mark_edges.add(edge_key(u, v, n_toy))
    expected = base_edges | mark_edges
    out_edges: Set[int] = set()
    for X in (C, D):
        for i in range(Lc):
            out_edges.add(edge_key(X[i], X[(i + 1) % Lc], n_toy))
    assert len(expected) == 2 * Lc, (len(expected), 2 * Lc)
    assert len(out_edges) == 2 * Lc
    assert out_edges == expected
    print("test_fold_toy_multi_layer: OK")


def test_hall_coloring_parallel() -> None:
    # Three parallel copies of each of six disjoint edges.
    chords = []
    left_vertices = [0, 3, 5, 6, 9, 10]
    right_vertices = [1, 2, 4, 7, 8, 11]
    for l in range(6):
        left = left_vertices[l]
        right = right_vertices[l]
        for _ in range(3):
            chords.append((left, right))
    colors = nm.color_regular_bipartite_chords(chords, 3)
    inc: Dict[int, List[int]] = {}
    for (Y1, Y2), c in zip(chords, colors):
        inc.setdefault(Y1, []).append(c)
        inc.setdefault(Y2, []).append(c)
    for v, cs in inc.items():
        assert sorted(cs) == [0, 1, 2], (v, cs)
    print("test_hall_coloring_parallel: OK")


def test_fold_toy() -> None:
    _toy_fold_case(K=8, A=4, L=2, b=1, z=2, isolated=False)
    _toy_fold_case(K=16, A=2, L=4, b=1, z=1, isolated=True)
    print("test_fold_toy (buffered + isolated): OK")


# ---------------------------------------------------------------------------
# 5. Actual d=11 building blocks: G factor partition and b=1 mark coverage
# ---------------------------------------------------------------------------

def test_d13_g_factors() -> None:
    """A=2 singleton-profile branch: G factor edge partition on Q_16."""
    p = nm.extract_params(26, 13)
    assert p.isolated
    raw = nm.RawGClock(p, 0)
    edges = set()
    for code in range(p.P):
        gf = nm.OrientedGFactor(p, raw, code)
        cyc = gf.cycle_array()
        assert len(cyc) == p.NG and len(set(cyc)) == p.NG
        for t in range(p.NG):
            u, v = cyc[t], cyc[(t + 1) % p.NG]
            d = u ^ v
            assert d and (d & (d - 1)) == 0
            ek = (u, v) if u < v else (v, u)
            assert ek not in edges
            edges.add(ek)
    assert len(edges) == p.dimG * (1 << (p.dimG - 1))
    # Grid representative counts: with L=4,A=2 each vertex is a grid point in
    # 2 factors of each fixed eps-group (2 high-bit groups per eps).
    for eps in (0, 1):
        cnt = [0] * p.NG
        for code in range(p.P):
            gf = nm.OrientedGFactor(p, raw, code)
            if gf.eps != eps:
                continue
            cyc = gf.cycle_array()
            for t in range(0, p.NG, p.A):
                cnt[cyc[t]] += 1
        assert set(cnt) == {2}
    print("test_d13_g_factors: OK")


def test_d11_blocks() -> None:
    p = nm.extract_params(22, 11)
    t0 = time.perf_counter()
    fine = nm.build_fine_data(p)
    assert len(fine.mark_pos) == p.q and sum(fine.gaps) == p.E
    # All 8 G factors over the single base factor partition E(Q_16).
    raw = nm.RawGClock(p, 0)
    Gfs = [nm.OrientedGFactor(p, raw, code) for code in range(p.P)]
    edge_set = set()
    total_edges = p.dimG * (1 << (p.dimG - 1))
    for code, gf in enumerate(Gfs):
        cyc = gf.cycle_array()
        assert len(cyc) == p.NG and len(set(cyc)) == p.NG
        for t in range(p.NG):
            a, b = cyc[t], cyc[(t + 1) % p.NG]
            d = a ^ b
            assert d and (d & (d - 1)) == 0
            ek = (a, b) if a < b else (b, a)
            assert ek not in edge_set, ("duplicate G edge", code, t)
            edge_set.add(ek)
    assert len(edge_set) == total_edges

    # H normalization and association; b=1 mark words cover every Y vertex once.
    h_factors = nm.normalized_h_factors(p.dimH)
    assert len(h_factors) == p.m * p.L
    seen: Set[int] = set()
    for code, gf in enumerate(Gfs):
        eps = gf.eps
        high = code >> (p.a + 1)
        hidx = p.L * 0 + (p.L // 2) * eps + high
        hcyc = h_factors[hidx]
        Gc = gf.cycle_array()
        par = []
        for j, orig in enumerate(fine.mark_pos):
            Y = Gc[fine.xs[orig]] | (hcyc[fine.js[orig]] << p.dimG)
            assert Y not in seen, ("duplicate mark Y", code, j)
            seen.add(Y)
            par.append(Y.bit_count() & 1)
        assert par.count(0) == par.count(1)
        nm.stack_noncrossing_matching(par)
    assert len(seen) == p.NG * p.B
    print(
        f"test_d11_blocks: OK ({time.perf_counter()-t0:.2f}s)"
    )


# ---------------------------------------------------------------------------
# 6. Optional full d=11 streaming edge-partition check (46M edges)
# ---------------------------------------------------------------------------

def full_verify_d11(limit_paths: int = 0) -> None:
    p = nm.extract_params(22, 11)
    total_edges = p.n * (1 << (p.n - 1))
    # Bitset over canonical edge ids: 46,137,344 bits ~ 5.8 MB.
    bits = bytearray((total_edges + 7) // 8)
    n_paths = 0
    n_edges = 0
    t0 = time.perf_counter()
    for path in nm.iter_nonmersenne_paths(22, 11, as_array=True):
        verify_path_shape(path, p.n, p.path_length)
        for a, b in zip(path, path[1:]):
            eid = edge_key(a, b, p.n)
            byte = eid >> 3
            mask = 1 << (eid & 7)
            if bits[byte] & mask:
                raise AssertionError(("duplicate edge", n_paths, a, b, eid))
            bits[byte] |= mask
            n_edges += 1
        n_paths += 1
        print(
            f"  path {n_paths}/{p.num_paths} checked "
            f"({time.perf_counter()-t0:.1f}s)"
        )
        if limit_paths and n_paths >= limit_paths:
            break
    if not limit_paths:
        assert n_paths == p.num_paths, (n_paths, p.num_paths)
        assert n_edges == total_edges, (n_edges, total_edges)
        assert all(b == 0xFF for b in bits), "missing edges"
        print(f"FULL d=11 verification OK: {n_paths} paths, {n_edges} edges")
    else:
        print(f"partial check OK: {n_paths} paths, {n_edges} distinct edges")


def main() -> None:
    import sys

    random.seed(2027)
    t0 = time.perf_counter()
    test_parameters()
    test_anti_pattern()
    test_fine_small()
    test_stack_matching()
    test_hall_coloring()
    test_hall_coloring_parallel()
    test_fold_toy()
    test_fold_toy_multi_layer()
    test_d11_blocks()
    test_d13_g_factors()
    print(f"all unit tests passed in {time.perf_counter()-t0:.2f}s")
    if "--full" in sys.argv:
        full_verify_d11()
    elif "--partial" in sys.argv:
        # Generate only the first factor's two paths (before full stream).
        full_verify_d11(limit_paths=2)


if __name__ == "__main__":
    main()
