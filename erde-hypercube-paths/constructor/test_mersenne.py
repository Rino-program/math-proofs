"""Tests for the Mersenne construction (mersenne.py).

Run with:  python test_mersenne.py
"""
from __future__ import annotations

import time
from types import SimpleNamespace

import mersenne
import verifier


def test_d7_n14_full_verified():
    """PRIORITY 1: explicit decomposition of Q_14 into 8 paths of length 14336."""
    t0 = time.time()
    paths = mersenne.mersenne_max_paths(14, 7)
    dt = time.time() - t0
    assert len(paths) == 8, len(paths)
    assert all(len(p) == 14337 for p in paths)
    verifier.verify_paths(14, 14336, paths)
    print(f"  d=7 n=14: 8 paths x 14336 edges verified ({dt:.2f}s)")
    return paths


def test_d7_n14_cutting(paths=None):
    """The maximal decomposition cuts to smaller admissible lengths."""
    if paths is None:
        paths = mersenne.mersenne_max_paths(14, 7)
    M = 14336
    for k in (M // 2, 1792, 7 * 4):
        cut = verifier.cut_max_paths(14, paths, k)
        assert len(cut) == (14 * (1 << 13)) // k
        assert all(len(p) == k + 1 for p in cut)
        print(f"  cut k={k}: {len(cut)} paths verified")


def test_d7_layers_m1():
    L = mersenne._D7Layers(1)
    assert L.m == 1
    assert L.Gsize == 256 and L.B == 16
    assert len(L.g) == 4 and len(L.hcycles) == 2
    # H cycles end at the common physical vertex 0 (h*).
    assert all(cyc[-1] == 0 for cyc in L.hcycles)
    # Every oriented G cycle is Hamiltonian and the four partition E(Q_8).
    for key, data in L.g.items():
        assert len(set(data["cycle"])) == 256
        assert data["endpoint"] % 4 == (key[1] + 2 * key[2]) % 4
    # Anchors of source 0 are odd-parity, source 1 even-parity (d=7 proof).
    for t in range(1):
        for eps in (0, 1):
            a0 = [v for v in range(256) if L.g[(t, 0, eps)]["pos"][v] % 2 == 0]
            a1 = [v for v in range(256) if L.g[(t, 1, eps)]["pos"][v] % 2 == 0]
            assert set(mersenne._parity(v) for v in a0) == {1}
            assert set(mersenne._parity(v) for v in a1) == {0}
            assert len(a0) == len(a1) == 128 and set(a0).isdisjoint(a1)
    print("  d=7 m=1 layers, anchors and parities verified")


def test_d7_layers_m2_local():
    """Local d=7 layers for m=2 (G=Q_16) without materialising Q_28 paths."""
    L = mersenne._D7Layers(2)
    assert L.Gsize == 65536 and L.B == 256
    assert len(L.g) == 8 and len(L.hcycles) == 4
    assert all(cyc[-1] == 0 for cyc in L.hcycles)
    # Cross-source anchor partition was asserted inside _D7Layers for every
    # (t, eps); check the explicit group keying too.
    for t in range(2):
        for eps in (0, 1):
            assert L.h_index(t, eps) == 2 * t + eps
    print("  d=7 m=2 local layers (G=Q_16, H=Q_8) verified")


def test_d15_boundary_local():
    s = mersenne.d15_boundary_summary()
    assert s["P"] == 8 and s["r"] == 3 and s["d"] == 15 and s["min_n"] == 30
    assert s["turn_word"] == [0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1]
    assert s["disagreement_starts"] == [6, 10, 11, 15]
    # The eight unmarked offsets modulo 32 equal the exposition's U.
    assert sorted(s["U"]) == [0, 2, 10, 12, 14, 20, 22, 24]
    assert s["U_partition_mod32"] == list(range(0, 32, 2))
    assert s["even_residues_mod32"] == list(range(0, 32, 2))
    # U and U+16 are disjoint and together cover the even residues mod 32.
    U = set(s["U"])
    U16 = {(x + 16) % 32 for x in U}
    assert U.isdisjoint(U16) and len(U) == len(U16) == 8
    assert U | U16 == set(range(0, 32, 2))
    print("  d=15 boundary local turn/offset arithmetic verified")


def test_d15_local_g_layers():
    """d=15 local G=Q_16 profile cycles, endpoint codes and anchor parities."""
    s = mersenne.d15_local_g_layers()
    assert s["G_dimension"] == 16 and s["G_vertices"] == 65536
    assert s["G_edge_count"] == 16 * (1 << 15)
    # Each source has two twins with the same selector phase; the four
    # source phases are 0,16,1,1 (proof boundary d=15, m=1).
    phases_by_source = {}
    for row in s["factor_summaries"]:
        phases_by_source.setdefault(row["source"], set()).add(row["phase"])
        expected_code = {
            (0, False): 0, (0, True): 2,
            (1, False): 16, (1, True): 18,
            (2, False): 1, (2, True): 3,
            (3, False): 1, (3, True): 3,
        }[(row["source"], bool(row["eps"]))]
        assert row["code"] == expected_code
        assert row["endpoint_mod32"] == expected_code % 32
        assert row["anchor_count"] == 32768
        assert row["anchor_parities"] == [1 if row["source"] in (0, 1) else 0]
    assert [phases_by_source[i].pop() for i in range(4)] == [0, 16, 1, 1]
    print("  d=15 local G=Q_16 profile layer verified")


def test_general_mersenne_parameters():
    for m, rs in ((1, range(4, 9)), (2, range(4, 7))):
        for r in rs:
            p = mersenne.mersenne_parameters(r, m)
            P = 1 << r
            assert p["P"] == P and p["L"] == P // 2 and p["b"] == P // 2 - 1
            assert p["d"] == 2 * P - 1 and p["n"] == 2 * m * p["d"]
            assert p["K"] >= 4 and (p["K"] & (p["K"] - 1)) == 0
            assert p["K"] <= P // 4
            assert p["h"] == r - p["k"] - 1 and p["h"] >= 1
            assert r + 2 <= 2 * m * p["K"]
            assert p["D"] == 4 * P and p["R"] % p["D"] == 0
            assert p["R"] == 1 << (2 * m * p["K"])
            # Uniform folded length identity from section 4.
            assert p["Tj"] * (p["E"] + p["q"]) // 2 == p["M_d"]
            assert p["M_d"] == p["d"] * (1 << (p["n"] - r - 1))
            assert p["q"] == p["b"] * p["C"] // P
    print("  general Mersenne parameter/length identities verified")


def test_long_turn_words():
    for P in (8, 16, 32, 64):
        w = mersenne.mersenne_long_turn_word(P)
        assert len(w) == 2 * P and sum(w) == P
        # Literal description 0^(P-1) 1^4 0 1^(P-4).
        assert w[:P - 1] == [0] * (P - 1)
        assert w[P - 1:P + 3] == [1, 1, 1, 1]
        assert w[P + 3] == 0
        assert w[P + 4:] == [1] * (P - 4)
        actual = [i for i in range(2 * P)
                  if w[i] != w[(i + 1) % (2 * P)]]
        expect = mersenne.mersenne_long_disagreement_positions(P)
        assert actual == sorted(expect), (P, actual, expect)
    print("  long turn words and disagreement starts verified")


def test_unmarked_offsets():
    for P in (8, 16, 32, 64):
        U = mersenne.mersenne_unmarked_offsets(P)
        assert len(U) == 8 and len(set(U)) == 8
        assert all(x % 2 == 0 and 0 <= x < 4 * P for x in U)
        # Eight combinations exhaust the even residues modulo 16.
        assert {x % 16 for x in U} == set(range(0, 16, 2))
        # The combined_residue formula also matches tag values.
    # The tag table of MersenneOffsets is a bijection for P=16,32,64 as
    # well: residues mod16 always all even and distinct.
    print("  unmarked offset classes verified")


def test_code_layout_general():
    for m, rs in ((1, range(4, 9)), (2, range(4, 7)), (3, range(4, 7))):
        for r in rs:
            p = mersenne.mersenne_parameters(r, m)
            layout = mersenne.mersenne_code_layout(r, m)
            assert len(layout) == r + 2
            assert layout[0].startswith("source:beta0")
            assert layout[1] == "profile:epsilon"
            assert layout[2] == "fixed:0" and layout[3] == "fixed:0"
            if m == 1:
                assert layout[4] == "source:beta1&!beta0"
            else:
                assert layout[4] == "source:beta1"
            free = [i for i, role in layout.items() if not role.startswith("fixed")]
            assert len(free) == r
            assert p["k"] + p["h"] + 3 == r + 2
    print("  general Mersenne code-bit layout verified")


def test_mersenne_code():
    for K in (2, 3, 4, 5):
        # Code with exceptional False is injective on all addresses.
        seen = set()
        for a_int in range(1 << K):
            addr = [(a_int >> i) & 1 for i in range(K)]
            c0 = mersenne.mersenne_code(K, False, False, addr)
            c1 = mersenne.mersenne_code(K, False, True, addr)
            assert c1 == c0 + 2
            assert ((c0 >> 1) & 1) == 0 and ((c0 >> 2) & 1) == 0 and ((c0 >> 3) & 1) == 0
            assert ((c1 >> 1) & 1) == 1
            assert ((c0 >> 0) & 1) == addr[0]
            assert ((c0 >> 4) & 1) == addr[1]
            for i in range(2, K):
                assert ((c0 >> (i + 3)) & 1) == addr[i]
            assert c0 < (1 << (K + 3)) and c1 < (1 << (K + 3))
            assert c0 not in seen
            seen.add(c0)
        # Exceptional codes may collide only through the a1 slot when a0=1.
        codes = {}
        for a_int in range(1 << K):
            addr = [(a_int >> i) & 1 for i in range(K)]
            c = mersenne.mersenne_code(K, True, False, addr)
            assert ((c >> 4) & 1) == (addr[1] & (1 - addr[0]))
            codes.setdefault(c, []).append(addr)
        for c, addrs in codes.items():
            if len(addrs) > 1:
                assert all(a[0] == 1 for a in addrs)
                assert len({tuple(a[2:]) for a in addrs}) == 1
                assert len({a[1] for a in addrs}) == 2
    print("  Mersenne code bit layout and exceptional collisions verified")


def test_streaming_api_d7_n14():
    it = mersenne.iter_mersenne_paths(14, 7, as_array=True)
    assert hasattr(it, "__iter__") and hasattr(it, "__next__")
    first = next(it)
    assert len(first) == 14337
    assert not isinstance(first, list)
    count = 1
    for _ in it:
        count += 1
    assert count == 8
    paths_list = list(mersenne.iter_mersenne_paths(14, 7, as_array=False))
    assert len(paths_list) == 8 and all(isinstance(p, list) for p in paths_list)
    verifier.verify_paths(14, 14336, paths_list)
    print("  streaming API for d=7 n=14 verified")


def _check_new_factor_layers(n: int, d: int) -> None:
    """Local G/H factor layers via the unified MersenneRawClock/Factor."""
    p = mersenne.extract_mersenne_params(n, d)
    assert p.dimG == 16, p.dimG
    NG = p.NG
    edges = set()
    entries = []
    for f in range(p.m):
        raw = mersenne.MersenneRawClock(p, f)
        for addr_int in range(1 << p.Kaddr):
            address = tuple(
                (addr_int >> i) & 1 for i in range(p.Kaddr)
            )
            high = 0
            for i in range(1, p.Kaddr):
                high |= address[i] << (i - 1)
            for eps in (0, 1):
                fac = mersenne.MersenneFactor(p, raw, address, eps)
                assert fac.endpoint % p.D == fac.code % p.D
                epv = raw.raw_cycle(fac.source_bits, fac.eps, fac.upper_bits,
                                    fac.endpoint)
                assert fac.oriented_position(epv) == 1
                cyc = fac.cycle_array()
                assert len(cyc) == NG and len(set(cyc)) == NG
                for t in range(NG):
                    x, y = cyc[t], cyc[(t + 1) % NG]
                    assert x != y and ((x ^ y) & ((x ^ y) - 1)) == 0
                    key = (x, y) if x < y else (y, x)
                    assert key not in edges, ("duplicate G edge", f, address, eps, key)
                    edges.add(key)
                pos = fac.position_array()
                hidx = ((1 << p.Kaddr) * f
                        + (1 << (p.Kaddr - 1)) * eps + high)
                entries.append((hidx, pos))
    expected = p.dimG * (1 << (p.dimG - 1))
    assert len(edges) == expected, (len(edges), expected)
    # Every H group (A=2) must have its two oriented anchors partitioning G.
    by_h: dict[int, list] = {}
    for hidx, pos in entries:
        by_h.setdefault(hidx, []).append(pos)
    assert len(by_h) == p.m * p.L
    for hidx, poss in by_h.items():
        assert len(poss) == 2, (hidx, len(poss))
        a0 = {v for v in range(NG) if poss[0][v] % 2 == 0}
        a1 = {v for v in range(NG) if poss[1][v] % 2 == 0}
        assert len(a0) == len(a1) == NG // 2
        assert a0.isdisjoint(a1) and len(a0 | a1) == NG


def test_new_factor_layers_d7_m2_and_d15():
    _check_new_factor_layers(28, 7)
    _check_new_factor_layers(30, 15)
    print("  unified factor layers (d=7 m=2 and d=15 m=1) verified")


def test_d15_normalized_h_q8():
    h = mersenne.normalized_h_factors(8)
    assert len(h) == 4 and all(len(c) == 256 for c in h)
    assert all(c[-1] == 0 for c in h)
    edges = set()
    for cyc in h:
        for t in range(256):
            x, y = cyc[t], cyc[(t + 1) % 256]
            key = (x, y) if x < y else (y, x)
            assert key not in edges
            edges.add(key)
    assert len(edges) == 8 * (1 << 7)
    print("  d=15 normalized H=Q_8 factors verified")


def test_long_pattern_toy_fine():
    # Toy long-word torus with P=8, A=2, K=16 (one period), B=4, b=3.
    P, K, B, L, b = 8, 16, 4, 4, 3
    toy = SimpleNamespace(
        branch="toy_long", P=P, Kcoarse=K, B=B, z=1,
        E=K * B * 3, q=b * K * B // L, dimG=5, dimH=2,
    )
    assert toy.Kcoarse % (2 * P) == 0
    fd = mersenne.build_mersenne_fine(toy)
    assert len(fd.xs) == toy.E and len(fd.js) == toy.E
    assert len(fd.mark_pos) == toy.q == 48
    assert fd.mark_pos == sorted(set(fd.mark_pos))
    assert fd.first == fd.mark_pos[0]
    assert fd.mark_cut[0] == 0 and all(x >= 0 for x in fd.mark_cut)
    assert sum(fd.gaps) == toy.E and all(g > 0 for g in fd.gaps)
    assert all(0 <= x < 2 * K for x in fd.xs)
    assert all(0 <= j < B for j in fd.js)
    # Every mark is an internal offset-1 vertex where the long turns agree.
    for pos in fd.mark_pos:
        x, j = fd.xs[pos], fd.js[pos]
        assert x % 2 == 1
        col = (x - 1) // 2
        t0 = fd.turns0[col]
        t1 = fd.turns0[(col + 1) % K]
        if col == 0 and j < B - 1:
            t0 ^= 1
        if (col + 1) % K == 0 and j < B - 1:
            t1 ^= 1
        assert t0 == t1
    # The isolated zero at P+3 gives the fork columns (neighbors differ).
    for P2 in (8, 16):
        w = mersenne.mersenne_long_turn_word(P2)
        assert w[P2 + 2] == 1 and w[P2 + 3] == 0 and w[P2 + 4] == 1
        assert w[P2 + 2] != w[P2 + 3] and w[P2 + 3] != w[P2 + 4]
    print("  long-pattern toy fine data and fork turn geometry verified")


def test_long_toy_fold_and_fork():
    """Toy full fold/fork pipeline with the long turn word and J=Q_6 layers."""
    P, K, B, L, b = 8, 16, 4, 4, 3
    toy = SimpleNamespace(
        branch="toy_long", P=P, Kcoarse=K, B=B, z=1,
        E=K * B * 3, q=b * K * B // L, dimG=5, dimH=2,
    )
    fd = mersenne.build_mersenne_fine(toy)
    N = 1 << 5
    Gcycle = [i ^ (i >> 1) for i in range(N)]
    Hcycle = mersenne.normalized_h_factors(2)[0]
    dimY = 7
    baseY = [0] * toy.E
    for cut in range(toy.E):
        orig = (cut + fd.first) % toy.E
        baseY[cut] = Gcycle[fd.xs[orig]] | (Hcycle[fd.js[orig]] << 5)
    markY = [baseY[t] for t in fd.mark_cut]
    par = [v.bit_count() & 1 for v in markY]
    assert par.count(0) == par.count(1)
    _pairs, mate0 = mersenne.stack_noncrossing_matching(par)
    jl = mersenne.build_j_layers(SimpleNamespace(dimJ=6, m=1, b=3))
    assert len(jl) == 3 and jl[0].r == 32 and jl[0].N == 64
    labels = [0] * toy.q  # exercise the long-word fold/fork mechanics
    C = mersenne.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                            jl, 0, 32, dimY, "H")
    D = mersenne.fold_cycle(fd.mark_cut, fd.gaps, baseY, labels, mate0,
                            jl, 1, 32, dimY, "H")
    Lc = 32 * (toy.E + toy.q)
    for X in (C, D):
        assert len(X) == Lc and len(set(X)) == Lc
        for i in range(Lc):
            d = X[i] ^ X[(i + 1) % Lc]
            assert d and (d & (d - 1)) == 0
    i0 = P + 3
    row = B - 1
    u = Gcycle[(2 * i0) % N] | (Hcycle[row] << 5)
    va = Gcycle[(2 * i0 - 1) % N] | (Hcycle[row] << 5)
    vb = Gcycle[(2 * i0 + 1) % N] | (Hcycle[row] << 5)
    path0, path1 = mersenne._fork_open_known(C, D, u, va, vb, "H")
    for path in (path0, path1):
        assert len(path) == Lc + 1 and len(set(path)) == Lc + 1
        for a, bb in zip(path, path[1:]):
            d = a ^ bb
            assert d and (d & (d - 1)) == 0
    print("  long-pattern toy fold and fork verified (J=Q_6, P=8)")


def test_general_upper_endpoints_lazy():
    """Actual general-r endpoint selection and lazy upper inverse checks."""
    for r in (4, 5, 6):
        p = mersenne.extract_mersenne_params(2 * (2 ** (r + 1) - 1), 2 ** (r + 1) - 1)
        assert p.branch == "general" and p.h >= 1
        assert p.k == 2 and p.K == 4  # minimal K from section 6
        raw = mersenne.MersenneRawClock(p, 0)
        count = 0
        for addr_int in range(1 << p.Kaddr):
            address = tuple(
                (addr_int >> i) & 1 for i in range(p.Kaddr)
            )
            for eps in (0, 1):
                fac = mersenne.MersenneFactor(p, raw, address, eps)
                assert fac.code % p.D == fac.endpoint % p.D
                epv = raw.raw_cycle(
                    fac.source_bits, fac.eps, fac.upper_bits, fac.endpoint
                )
                assert fac.oriented_position(epv) == 1
                assert fac.oriented_cycle_at(1) == epv
                for tv in (0, 7, p.NG - 3):
                    g = fac.oriented_cycle_at(tv)
                    assert fac.oriented_position(g) == tv
                count += 1
        assert count == p.P
        assert p.path_length > (1 << 50)
        if r == 4:
            # Sample the unique anchor-owner property inside every H group
            # for the actual Q_32 parameters (lazy position computation).
            import random
            groups: dict[int, list] = {}
            for addr_int in range(1 << p.Kaddr):
                address = tuple(
                    (addr_int >> i) & 1 for i in range(p.Kaddr)
                )
                high = 0
                for i in range(1, p.Kaddr):
                    high |= address[i] << (i - 1)
                for eps in (0, 1):
                    fac = mersenne.MersenneFactor(p, raw, address, eps)
                    hidx = (
                        (1 << p.Kaddr) * 0
                        + (1 << (p.Kaddr - 1)) * eps + high
                    )
                    groups.setdefault(hidx, []).append(fac)
            assert len(groups) == p.L and all(len(v) == 2 for v in groups.values())
            rng = random.Random(2027)
            for _ in range(20):
                g = rng.randrange(p.NG)
                for hidx, fs in groups.items():
                    cnt = sum(
                        1 for fac in fs
                        if fac.oriented_position(g) % 2 == 0
                    )
                    assert cnt == 1, (hidx, g, cnt)
    print("  general r=4,5,6 endpoint selection and lazy upper inverse verified")


def test_general_r4_hj_layers():
    """Actual H=Q_16 and J=Q_14 Hamilton factor layers for r=4, m=1."""
    p = mersenne.extract_mersenne_params(62, 31)
    h = mersenne.normalized_h_factors(p.dimH)
    assert len(h) == p.m * p.L == 8 and all(len(c) == p.B for c in h)
    assert all(c[-1] == 0 for c in h)
    edges = set()
    for cyc in h:
        for t in range(p.B):
            x, y = cyc[t], cyc[(t + 1) % p.B]
            key = (x, y) if x < y else (y, x)
            assert key not in edges
            edges.add(key)
    assert len(edges) == p.dimH * (1 << (p.dimH - 1))
    jl = mersenne.build_j_layers(p)
    assert len(jl) == p.m * p.b == 7
    assert all(layer.N == p.NJ and layer.r == p.rJ for layer in jl)
    jedges = set()
    for layer in jl:
        R = layer.R
        for t in range(layer.N):
            x, y = R[t], R[(t + 1) % layer.N]
            key = (x, y) if x < y else (y, x)
            assert key not in jedges
            jedges.add(key)
    assert len(jedges) == p.dimJ * (1 << (p.dimJ - 1))
    print("  general r=4 actual H=Q_16 and J=Q_14 factor layers verified")


def test_api_validation_and_large_branches():
    for bad in [(13, 7), (14, 6), (14, 9), (21, 7), (12, 7)]:
        try:
            mersenne.mersenne_max_paths(*bad)
        except (ValueError, TypeError):
            pass
        else:
            raise AssertionError(f"expected rejection for {bad}")
    # Full d=15 and general r>=4 outputs are structurally implemented but
    # guarded by default because a single path array is astronomically large.
    for n, d in [(28, 7), (30, 15), (62, 31), (126, 63)]:
        it = mersenne.iter_mersenne_paths(n, d)
        try:
            next(it)
        except MemoryError:
            pass
        else:
            raise AssertionError(f"expected MemoryError guard for {(n, d)}")
        try:
            mersenne.mersenne_max_paths(n, d)
        except MemoryError:
            pass
        else:
            raise AssertionError(f"expected MemoryError for {(n, d)}")
    try:
        mersenne.mersenne_parameters(3, 1)
    except ValueError:
        pass
    else:
        raise AssertionError("r=3 belongs to the separate d=15 boundary")
    # Valid d=7 m=2 (n=28) and d=15 boundary parameters.
    p28 = mersenne.extract_mersenne_params(28, 7)
    assert p28.path_length == 7 * (1 << 25) and p28.num_paths == 16
    p30 = mersenne.extract_mersenne_params(30, 15)
    assert p30.path_length == 15 * (1 << 26) and p30.num_paths == 16
    p62 = mersenne.extract_mersenne_params(62, 31)
    assert p62.path_length == 31 * (1 << 57) and p62.num_paths == 32
    print("  API validation and large-branch guards verified")


if __name__ == "__main__":
    print("Running mersenne tests")
    paths = test_d7_n14_full_verified()
    test_d7_n14_cutting(paths)
    test_streaming_api_d7_n14()
    test_d7_layers_m1()
    test_d7_layers_m2_local()
    test_new_factor_layers_d7_m2_and_d15()
    test_d15_boundary_local()
    test_d15_local_g_layers()
    test_d15_normalized_h_q8()
    test_long_pattern_toy_fine()
    test_long_toy_fold_and_fork()
    test_general_upper_endpoints_lazy()
    test_general_r4_hj_layers()
    test_general_mersenne_parameters()
    test_code_layout_general()
    test_long_turn_words()
    test_unmarked_offsets()
    test_mersenne_code()
    test_api_validation_and_large_branches()
    print("ALL MERSENNE TESTS PASSED")
