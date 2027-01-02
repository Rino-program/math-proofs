"""Independent verifier for GF(4), GF(8), GF(9) Wenger cycle certificates."""
import json, sys
from itertools import product


def field_ops(q):
    if q == 4:
        # x^2+x+1=0 over F2
        add = [[a ^ b for b in range(4)] for a in range(4)]
        mul = [[0] * 4 for _ in range(4)]
        for a in range(4):
            for b in range(4):
                aa, bb, res = a, b, 0
                while bb:
                    if bb & 1: res ^= aa
                    bb >>= 1; aa <<= 1
                    if aa & 4: aa ^= 0b111
                mul[a][b] = res & 3
        return add, mul
    if q == 8:
        add = [[a ^ b for b in range(8)] for a in range(8)]
        mul = [[0] * 8 for _ in range(8)]
        for a in range(8):
            for b in range(8):
                aa, bb, res = a, b, 0
                while bb:
                    if bb & 1: res ^= aa
                    bb >>= 1; aa <<= 1
                    if aa & 8: aa ^= 0b1011
                mul[a][b] = res & 7
        return add, mul
    if q == 9:
        add = [[0] * 9 for _ in range(9)]
        mul = [[0] * 9 for _ in range(9)]
        for a in range(9):
            a0, a1 = a % 3, a // 3
            for b in range(9):
                b0, b1 = b % 3, b // 3
                add[a][b] = ((a0 + b0) % 3) + 3 * ((a1 + b1) % 3)
                mul[a][b] = ((a0 * b0 - a1 * b1) % 3) + 3 * ((a0 * b1 + a1 * b0) % 3)
        return add, mul
    raise ValueError(q)


def verifier(n, q, kmin, kmax, path):
    add, mul = field_ops(q)
    kdim = n + 1
    N = q ** kdim
    verts = list(product(range(q), repeat=kdim))
    pos = {v: i for i, v in enumerate(verts)}
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    recs = data["cycles"]
    ks = [r["k"] for r in recs]
    expected = [k for k in range(kmin, kmax + 1) if k != 5]
    if ks != expected:
        print("coverage mismatch", set(expected) - set(ks), set(ks) - set(expected))
        return 1
    bad = 0
    for rec in recs:
        k = rec["k"]; cyc = rec["cycle_vertices"]; L = 2 * k
        if len(cyc) != L or len(set(cyc)) != L or any(not (0 <= v < 2*N) for v in cyc):
            print("FAIL basic", k); bad += 1; continue
        ok = True
        for i in range(L):
            u, v = cyc[i], cyc[(i + 1) % L]
            tu = 'P' if u < N else 'L'
            tv = 'P' if v < N else 'L'
            if tu == tv:
                print("FAIL same side", k, i); ok = False; break
            xu = u if u < N else u - N
            xv = v if v < N else v - N
            # decode base-q lex
            def dec(x):
                t = []
                for _ in range(kdim):
                    t.append(x % q); x //= q
                return tuple(reversed(t))
            a, b = dec(xu), dec(xv)
            if tu == 'L':
                a, b = b, a
            p1 = a[0]
            good = True
            for j in range(1, kdim):
                # p_j + l_j = p1*l_{j-1}
                lhs = add[a[j]][b[j]]
                rhs = mul[p1][b[j - 1]]
                if lhs != rhs:
                    good = False; break
            if not good:
                print("FAIL non-edge", k, i, u, v); ok = False; break
        if ok:
            for v in cyc:
                if v < N:
                    # verify encoding consistency
                    x = v; t = []
                    for _ in range(kdim):
                        t.append(x % q); x //= q
                    t = tuple(reversed(t))
                    if pos[t] != v:
                        print("FAIL encoding", k, v); ok = False; break
        if not ok:
            bad += 1
    print(f"checked {len(recs)} cycles for W_{n}({q}) k={kmin}..{kmax}, k!=5")
    print("result:", "ALL OK" if bad == 0 else f"{bad} failures")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    n, q = int(sys.argv[1]), int(sys.argv[2])
    kmin = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    kmax = int(sys.argv[4]) if len(sys.argv) > 4 else q ** (n + 1)
    path = sys.argv[5] if len(sys.argv) > 5 else f"w{n}_{q}_cycles.json"
    sys.exit(verifier(n, q, kmin, kmax, path))
