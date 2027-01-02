"""Independent verifier for prime-field Wenger cycle certificates."""
import json, sys
from itertools import product


def decode(v, q, k, N):
    if v < N:
        kind = 'P'
        w = v
    else:
        kind = 'L'
        w = v - N
    tup = []
    for _ in range(k):
        tup.append(w % q)
        w //= q
    # our encoding is lexicographic base-q where first coordinate is most significant
    tup.reverse()
    return kind, tuple(tup)


def verify(n, q, krange, path):
    kdim = n + 1
    N = q ** kdim
    # build tuple->index map by product order
    verts = list(product(range(q), repeat=kdim))
    pos = {v: i for i, v in enumerate(verts)}
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    records = data["cycles"]
    ks = [r["k"] for r in records]
    expected = [k for k in range(krange[0], krange[1] + 1) if k != 5]
    if ks != expected:
        print("coverage mismatch", set(expected) - set(ks), set(ks) - set(expected))
        return 1
    bad = 0
    for rec in records:
        k = rec["k"]
        cyc = rec["cycle_vertices"]
        L = 2 * k
        if len(cyc) != L or len(set(cyc)) != L:
            print("FAIL length/distinct", k); bad += 1; continue
        if any(not (0 <= v < 2 * N) for v in cyc):
            print("FAIL vertex range", k); bad += 1; continue
        ok = True
        for i in range(L):
            u, v = cyc[i], cyc[(i + 1) % L]
            t1, a = decode(u, q, kdim, N)
            t2, b = decode(v, q, kdim, N)
            if t1 == t2:
                print("FAIL same side", k, i); ok = False; break
            if t1 == 'L':
                a, b = b, a
            p1 = a[0]
            good = True
            for j in range(1, kdim):
                if (a[j] + b[j] - p1 * b[j-1]) % q != 0:
                    good = False; break
            if not good:
                print("FAIL non-edge", k, i, u, v); ok = False; break
        # also check encoding matches lex order map
        if ok:
            for v in cyc:
                t1, a = decode(v, q, kdim, N)
                if t1 == 'P' and pos[a] != v:
                    print("FAIL encoding", k, v); ok = False; break
        if not ok:
            bad += 1
    print(f"checked {len(records)} cycles for W_{n}({q}) k={krange[0]}..{krange[1]}, k!=5")
    print("result:", "ALL OK" if bad == 0 else f"{bad} failures")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    n, q = int(sys.argv[1]), int(sys.argv[2])
    kmin = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    kmax = int(sys.argv[4]) if len(sys.argv) > 4 else q ** (n + 1)
    path = sys.argv[5] if len(sys.argv) > 5 else f"w{n}_{q}_cycles.json"
    sys.exit(verify(n, q, (kmin, kmax), path))
