"""Independent verifier for perfect restricted s-bases in finite abelian 2-groups.

Group: --group o0,o1,... means Z_{o0} x Z_{o1} x ... (oi powers of two).
Elements are encoded by mixed-radix consecutive coordinates with coordinate 0
fastest: idx = x0 + o0*x1 + o0*o1*x2 + ...

Examples:
  python verify_group_basis.py --group 2,2,2,2,2,2,2,2 --s 4 --m 9 \
      --A 1,2,4,8,16,32,64,128,255

  python verify_group_basis.py --group 4,2,2,2,2,2,2 --s 4 --m 9 \
      --A 1,2,5,9,17,33,65,129,255

Or give coordinate tuples directly (one tuple per element; here mixed-radix
coordinates for the group 4,2,2,2,2,2,2, with element encoding as above):
  python verify_group_basis.py --group 4,2,2,2,2,2,2 --s 4 --m 9 \
      --tuples "1,0,0,0,0,0,0;2,0,0,0,0,0,0;1,1,0,0,0,0,0;1,0,1,0,0,0,0;1,0,0,1,0,0,0;1,0,0,0,1,0,0;1,0,0,0,0,1,0;1,0,0,0,0,0,1;3,1,1,1,1,1,1"
"""
import argparse
from itertools import combinations
from math import comb


def parse_group(s):
    orders = [int(x) for x in s.replace(" ", "").split(",") if x]
    for o in orders:
        assert o >= 1 and (o & (o - 1)) == 0, f"factor order {o} is not a power of two"
    return orders


def decode(idx, orders):
    coords = []
    for o in orders:
        coords.append(idx % o)
        idx //= o
    return tuple(coords)


def encode(coords, orders):
    idx = 0
    stride = 1
    for c, o in zip(coords, orders):
        idx += c * stride
        stride *= o
    return idx


def verify_group_basis(orders, s, m, A):
    n = 1
    for o in orders:
        n *= o
    expected = sum(comb(m, h) for h in range(s + 1))
    if expected != n:
        return False, f"size condition fails: sum C({m},h) h<=%d = {expected} != |G|={n}" % s
    if len(A) != m:
        return False, f"|A|={len(A)} != m={m}"
    if len(set(A)) != m:
        return False, "A has repeated elements"
    if any(a == tuple(0 for _ in orders) for a in A):
        return False, "0 in A collides with the empty subset sum"
    if any(len(a) != len(orders) for a in A):
        return False, "coordinate tuple length mismatch"
    for a in A:
        for c, o in zip(a, orders):
            if not (0 <= c < o):
                return False, f"coordinate {c} out of range 0..{o-1}"

    seen = {}
    for h in range(s + 1):
        for S in combinations(range(m), h):
            v = tuple(
                sum(A[i][j] for i in S) % orders[j] for j in range(len(orders))
            )
            if v in seen:
                return False, (f"collision at {v}: subsets {seen[v]} and {S} "
                               f"(sizes {len(seen[v])} and {h})")
            seen[v] = S
    if len(seen) != n:
        return False, f"only {len(seen)} distinct subset sums, expected {n}"
    return True, f"OK: {n} subsets of size <= {s} give all {n} group elements exactly once"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, help="comma-separated factor orders, e.g. 4,2,2")
    ap.add_argument("--s", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--A", help="comma-separated encoded element indices")
    g.add_argument("--tuples", help="semicolon-separated coordinate tuples")
    args = ap.parse_args()
    orders = parse_group(args.group)
    if args.A is not None:
        inds = [int(x) for x in args.A.replace(" ", "").split(",") if x != ""]
        A = [decode(i, orders) for i in inds]
    else:
        A = []
        for part in args.tuples.split(";"):
            if not part.strip():
                continue
            A.append(tuple(int(x) for x in part.replace(" ", "").split(",")))
    ok, msg = verify_group_basis(orders, args.s, args.m, A)
    print(("VERIFIED" if ok else "FAILED") + ": " + msg)
    if ok:
        print("A indices:", ",".join(str(encode(a, orders)) for a in A))
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
