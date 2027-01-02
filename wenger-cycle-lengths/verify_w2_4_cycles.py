"""Independent verification of explicit W_2(4) cycle certificates.

Rebuilds F_4 and the Wenger adjacency relation directly from the definition
without importing the generator module.
"""
import json, sys

# Independent F_4 implementation: elements as integers 0..3 = a + b*x, x^2 = x + 1.
def f4_add(a, b):
    return a ^ b

def f4_mul(a, b):
    # multiply a,b in basis {1,x}, x^2 = x + 1
    a0, a1 = a & 1, (a >> 1) & 1
    b0, b1 = b & 1, (b >> 1) & 1
    # (a0 + a1 x)(b0 + b1 x) = a0b0 + (a0b1+a1b0)x + a1b1 x^2
    c0 = (a0 & b0) ^ (a1 & b1)
    c1 = (a0 & b1) ^ (a1 & b0) ^ (a1 & b1)
    return c0 | (c1 << 1)

def to_abc(v):
    # vertex encoding: point index 0..63, line index 64..127; (l1,l2,l3) base-4 lex
    if v < 64:
        return ('P', (v // 16, (v // 4) % 4, v % 4))
    w = v - 64
    return ('L', (w // 16, (w // 4) % 4, w % 4))

def adjacent(v, w):
    tv, a = to_abc(v)
    tw, b = to_abc(w)
    if tv == tw:
        return False
    if tv == 'L':
        a, b = b, a
        tv, tw = tw, tv
    # now a = point (p1,p2,p3), b = line (l1,l2,l3)
    p1, p2, p3 = a
    l1, l2, l3 = b
    return (f4_add(p2, l2) == f4_mul(p1, l1)
            and f4_add(p3, l3) == f4_mul(p1, l2))

def verify_cycle(cyc, k):
    L = 2 * k
    if len(cyc) != L:
        return False, f"length {len(cyc)} != {L}"
    if len(set(cyc)) != L:
        return False, "repeated vertex"
    if any(not (0 <= v < 128) for v in cyc):
        return False, "vertex out of range"
    # bipartite alternation and edge checks
    for i in range(L):
        u, v = cyc[i], cyc[(i + 1) % L]
        if to_abc(u)[0] == to_abc(v)[0]:
            return False, f"same side at {i}"
        if not adjacent(u, v):
            return False, f"non-edge at {i}: {u}-{v}"
    # every point and line distinct automatically from vertex distinct
    return True, "ok"

def main(path="w2_4_cycles.json"):
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    cycles = data["cycles"]
    ks = [c["k"] for c in cycles]
    expected = [k for k in range(4, 65) if k != 5]
    if ks != expected:
        print("k coverage mismatch", set(expected) - set(ks), set(ks) - set(expected))
        return 1
    bad = 0
    for rec in cycles:
        ok, msg = verify_cycle(rec["cycle_vertices"], rec["k"])
        if not ok:
            print("FAIL", rec["k"], msg)
            bad += 1
    print(f"checked {len(cycles)} cycles for W_2(4): k=4..64, k!=5")
    for rec in cycles:
        if rec["k"] in (4, 37, 61, 62, 63, 64):
            print(f"  k={rec['k']} length={rec['cycle_length']}: OK")
    print("result:", "ALL OK" if bad == 0 else f"{bad} failures")
    return 0 if bad == 0 else 1

if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
