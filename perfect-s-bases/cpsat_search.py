"""CP-SAT search for perfect restricted s-bases in cyclic groups Z_n.

Condition: |G| = sum_{h=0}^s C(m,h), and every subset of A of size <= s has a
distinct sum modulo n (equivalently, the n subset sums are all of Z_n).
We use the normalization 1 in A (valid because some element of A must be a unit
mod n, and multiplication by its inverse is an automorphism).
"""
import argparse, time, sys
from itertools import combinations
from math import gcd
from ortools.sat.python import cp_model


def search_cyclic(n, s, m, time_limit=60.0, workers=1, require_one=True, seed=0):
    # verify size condition
    total = sum(__import__("math").comb(m, h) for h in range(s + 1))
    if total != n:
        raise ValueError(f"sum C({m},h)={total} != n={n}")
    model = cp_model.CpModel()
    a = [model.NewIntVar(0, n - 1, f"a{i}") for i in range(m)]
    # strictly increasing
    for i in range(m - 1):
        model.Add(a[i] < a[i + 1])
    if require_one:
        model.Add(a[0] == 1)
    # no 0 automatically since a0>=1
    subsets = []
    for h in range(0, s + 1):
        for S in combinations(range(m), h):
            subsets.append(S)
    # sum variables modulo n
    b = []
    for idx, S in enumerate(subsets):
        if len(S) == 0:
            b.append(model.NewConstant(0))
        else:
            v = model.NewIntVar(0, n - 1, f"b{idx}")
            expr = sum(a[i] for i in S)
            model.AddModuloEquality(v, expr, n)
            b.append(v)
    model.AddAllDifferent(b)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    solver.parameters.random_seed = seed
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        A = sorted(solver.Value(x) for x in a)
        # independent check
        sums = {}
        ok = True
        for h in range(s + 1):
            for S in combinations(range(m), h):
                val = sum(A[i] for i in S) % n
                if val in sums:
                    ok = False; break
                sums[val] = S
            if not ok: break
        ok = ok and len(sums) == n
        return (A if ok else None), {"status": solver.StatusName(status), "time": dt, "verified": ok}
    return None, {"status": solver.StatusName(status), "time": dt}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--s", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--time", type=float, default=60.0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--no-one", action="store_true")
    args = ap.parse_args()
    A, info = search_cyclic(args.n, args.s, args.m, args.time, args.workers, not args.no_one)
    print("INFO", info)
    print("A", A)
