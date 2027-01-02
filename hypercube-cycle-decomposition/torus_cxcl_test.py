"""Small tests: can C_k □ C_l be decomposed into C_k when l | k?"""
import sys
import time
from ortools.sat.python import cp_model


def torus_edges(k, l):
    V = k * l
    def vid(i, j):
        return (i % k) * l + (j % l)
    edges = []
    eid = {}
    for i in range(k):
        for j in range(l):
            for di, dj in ((1, 0), (0, 1)):
                u = vid(i, j)
                v = vid(i + di, j + dj)
                e = (min(u, v), max(u, v))
                if e not in eid:
                    eid[e] = len(edges)
                    edges.append(e)
    return V, edges, eid


def gen_cycles(k, l, clen, limit=None):
    V, edges, eid = torus_edges(k, l)
    adj = [[] for _ in range(V)]
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    cycs = set()
    # DFS starting at minimal vertex of cycle
    def dfs(start, v, depth, visited, em):
        if depth == clen - 1:
            for w, e in adj[v]:
                if w == start:
                    cycs.add(em | (1 << e))
            return
        for w, e in adj[v]:
            if w >= start and not (visited >> w) & 1:
                dfs(start, w, depth + 1, visited | (1 << w), em | (1 << e))
    for s in range(V):
        dfs(s, s, 0, 1 << s, 0)
        if limit and len(cycs) > limit:
            break
    return V, edges, cycs


def test(k, l, tl=3.0):
    V, edges, cycs = gen_cycles(k, l, k)
    print(f"C_{k} x C_{l}: V={V} E={len(edges)} cycles={len(cycs)}", flush=True)
    cycs = list(cycs)
    if not cycs:
        return False
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(len(cycs))]
    by = [[] for _ in edges]
    for i, em in enumerate(cycs):
        mm = em
        while mm:
            b = mm & -mm
            by[b.bit_length() - 1].append(i)
            mm -= b
    for e in range(len(edges)):
        if not by[e]:
            print("edge with no cycle", e)
            return False
        model.AddExactlyOne(xs[i] for i in by[e])
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = tl
    sol.parameters.num_search_workers = 1
    t0 = time.time()
    st = sol.Solve(model)
    print(" status", sol.StatusName(st), "time", round(time.time() - t0, 2), flush=True)
    return st in (cp_model.OPTIMAL, cp_model.FEASIBLE)


if __name__ == "__main__":
    k = int(sys.argv[1]); l = int(sys.argv[2])
    test(k, l)
