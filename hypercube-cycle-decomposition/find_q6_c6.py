"""Generate an explicit C6-decomposition of Q6 (light CP-SAT, 1 worker)."""
import json
import os
import sys
import time
from ortools.sat.python import cp_model

BASE = os.path.dirname(os.path.abspath(__file__))


def edges_q(n):
    edges = []
    eid = {}
    for v in range(1 << n):
        for d in range(n):
            w = v ^ (1 << d)
            if v < w:
                eid[(v, w)] = len(edges)
                edges.append((v, w))
    return edges, eid


def gen_c6(n):
    edges, eid = edges_q(n)
    adj = [[] for _ in range(1 << n)]
    for v in range(1 << n):
        for d in range(n):
            adj[v].append(v ^ (1 << d))
    cycs = {}
    # Every C6 lies in a 3-dimensional face: choose 3 directions, generate
    # direction sequence each used twice, or easier DFS by increasing vertex.
    for s in range(1 << n):
        def dfs(path, visited):
            v = path[-1]
            if len(path) == 6:
                if path[0] in adj[v]:
                    # edge mask canonical
                    em = 0
                    for i in range(6):
                        a, b = path[i], path[(i + 1) % 6]
                        if a > b:
                            a, b = b, a
                        em |= 1 << eid[(a, b)]
                    cycs[em] = path[:]
                return
            for w in adj[v]:
                if w > s and not (visited >> w) & 1:
                    dfs(path + [w], visited | (1 << w))
        dfs([s], 1 << s)
    return edges, list(cycs.items())


def main(tl=4.0):
    n = 6
    edges, cycs = gen_c6(n)
    print("edges", len(edges), "C6 cycles", len(cycs), flush=True)
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(len(cycs))]
    byedge = [[] for _ in edges]
    for i, (em, _) in enumerate(cycs):
        mm = em
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            byedge[e].append(i)
            mm -= b
    for e in range(len(edges)):
        model.AddExactlyOne(xs[i] for i in byedge[e])
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tl
    solver.parameters.num_search_workers = 1
    t0 = time.time()
    st = solver.Solve(model)
    dt = time.time() - t0
    print("status", solver.StatusName(st), "time", round(dt, 2), flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        out = []
        for i, chosen in enumerate(xs):
            if solver.Value(chosen):
                out.append(cycs[i][1])
        assert len(out) == 32
        json.dump({"n": n, "k": 6, "cycles": out},
                  open(os.path.join(BASE, "q6_C6_cycles.json"), "w"), indent=1)
        print("saved q6_C6_cycles.json", flush=True)
        return True
    return False


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 4.0)
