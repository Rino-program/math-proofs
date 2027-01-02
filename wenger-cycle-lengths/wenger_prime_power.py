"""Wenger graphs over small prime-power fields GF(4), GF(8), GF(9)."""
from itertools import product


def _gf2_poly(q_bits, mod_poly):
    """Field of size 2^q_bits with primitive/irreducible polynomial mod_poly (int)."""
    q = 1 << q_bits
    add = [[a ^ b for b in range(q)] for a in range(q)]
    mul = [[0] * q for _ in range(q)]
    inv = [0] * q
    for a in range(q):
        for b in range(q):
            res = 0
            aa, bb = a, b
            while bb:
                if bb & 1:
                    res ^= aa
                bb >>= 1
                aa <<= 1
                if aa & q:
                    aa ^= mod_poly
            mul[a][b] = res
    return q, add, mul


def gf4():
    # x^2 + x + 1 -> 0b111
    return _gf2_poly(2, 0b111)


def gf8():
    # x^3 + x + 1 -> 0b1011
    return _gf2_poly(3, 0b1011)


def gf9():
    q = 9
    add = [[0] * q for _ in range(q)]
    mul = [[0] * q for _ in range(q)]
    def unpack(x):
        return x % 3, x // 3
    def pack(a, b):
        return (a % 3) + 3 * (b % 3)
    for x in range(q):
        x0, x1 = unpack(x)
        for y in range(q):
            y0, y1 = unpack(y)
            add[x][y] = pack(x0 + y0, x1 + y1)
            # (x0+x1*al)(y0+y1*al), al^2 = -1 = 2 mod 3
            c0 = (x0 * y0 - x1 * y1) % 3
            c1 = (x0 * y1 + x1 * y0) % 3
            mul[x][y] = pack(c0, c1)
    return q, add, mul


FIELDS = {4: gf4(), 8: gf8(), 9: gf9()}


def wenger_field(n, q):
    """W_n(q) for q in {4,8,9} (or prime q if no field table then mod q)."""
    if q in FIELDS:
        _, add, mul = FIELDS[q]
    else:
        # assume prime
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    neg = [0] * q
    for a in range(q):
        for b in range(q):
            if add[a][b] == 0:
                neg[a] = b
                break
    kdim = n + 1
    verts = list(product(range(q), repeat=kdim))
    idx = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    adj = [[] for _ in range(2 * N)]
    for pi, p in enumerate(verts):
        for l1 in range(q):
            l = [0] * kdim
            l[0] = l1
            for j in range(1, kdim):
                l[j] = add[mul[p[0]][l[j - 1]]][neg[p[j]]]
            li = N + idx[tuple(l)]
            adj[pi].append(li)
            adj[li].append(pi)
    return adj, idx


def verify_cycle(adj, cyc):
    L = len(cyc)
    if L < 3 or len(set(cyc)) != L:
        return False
    S = [set(a) for a in adj]
    return all(cyc[(i + 1) % L] in S[cyc[i]] for i in range(L))
