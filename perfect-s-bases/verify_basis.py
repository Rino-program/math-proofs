"""Independent verifier for perfect restricted s-bases in cyclic groups Z_n.

Usage:
  python verify_basis.py --n 15 --s 3 --m 4 --A 1,2,4,8

Checks:
  * n == sum_{h=0}^s C(m,h),
  * A is a set of m distinct residues in {1,...,n-1} (0 cannot occur for s>=1),
  * all subset sums of at most s distinct elements of A are distinct modulo n,
  * hence there are n distinct sums and they cover Z_n.
"""
import argparse
from itertools import combinations
from math import comb


def verify_basis(n: int, s: int, m: int, A):
    A = list(A)
    expected = sum(comb(m, h) for h in range(s + 1))
    if expected != n:
        return False, f"size condition fails: sum C({m},h) h<=%d = {expected} != {n}" % s
    if len(A) != m:
        return False, f"|A|={len(A)} != m={m}"
    if len(set(A)) != m:
        return False, "A has repeated elements modulo n"
    if any(not (0 <= a < n) for a in A):
        return False, "A has an element outside 0..n-1"
    if any(a == 0 for a in A):
        return False, "0 in A collides with the empty subset sum"

    seen = {}
    for h in range(s + 1):
        for idx in combinations(range(m), h):
            v = sum(A[i] for i in idx) % n
            if v in seen:
                return False, (f"collision at residue {v}: subsets {seen[v]} and {idx} "
                               f"(sizes {len(seen[v])} and {h})")
            seen[v] = idx
    if len(seen) != n:
        return False, f"only {len(seen)} distinct subset sums, expected {n}"
    return True, f"OK: {n} subsets of size <= {s} give all {n} residues exactly once"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--s", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--A", type=str, required=True,
                    help="comma-separated residues, e.g. 1,2,4,8")
    args = ap.parse_args()
    A = [int(x) for x in args.A.replace(" ", "").split(",") if x != ""]
    ok, msg = verify_basis(args.n, args.s, args.m, A)
    print(("VERIFIED" if ok else "FAILED") + ": " + msg)
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
