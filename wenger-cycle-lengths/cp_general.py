"""CP-SAT AddCircuit cycle search on a bipartite graph with equal parts."""
import time
from ortools.sat.python import cp_model


def solve_cycle_graph(adj, part_size, target_len, time_limit=30.0, workers=1, seed=0):
    nV = len(adj)
    assert nV == 2 * part_size and target_len % 2 == 0 and target_len >= 4
    r = (nV - target_len) // 2
    if r < 0:
        return None, {"status": "bad target"}
    edges = [(u, v) for u in range(nV) for v in adj[u] if u < v]
    m = cp_model.CpModel()
    arcs = []
    lit = {}
    for u, v in edges:
        a = m.NewBoolVar(f"a_{u}_{v}")
        b = m.NewBoolVar(f"a_{v}_{u}")
        lit[(u, v)] = a
        lit[(v, u)] = b
        arcs.append((u, v, a))
        arcs.append((v, u, b))
    omit = [m.NewBoolVar(f"y_{v}") for v in range(nV)]
    for v, y in enumerate(omit):
        arcs.append((v, v, y))
    m.Add(sum(omit[:part_size]) == r)
    m.Add(sum(omit[part_size:]) == r)
    for u, v in edges:
        m.Add(lit[(u, v)] + lit[(v, u)] <= 1)
    m.AddCircuit(arcs)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    solver.parameters.random_seed = seed
    t0 = time.time()
    status = solver.Solve(m)
    dt = time.time() - t0
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        nxt = {}
        for u, v in edges:
            if solver.Value(lit[(u, v)]):
                nxt[u] = v
            elif solver.Value(lit[(v, u)]):
                nxt[v] = u
        used = [v for v in range(nV) if not solver.Value(omit[v])]
        if not used:
            return None, {"status": "no used", "time": dt}
        start = used[0]
        cyc = [start]
        cur = start
        while True:
            cur = nxt[cur]
            if cur == start:
                break
            cyc.append(cur)
            if len(cyc) > nV:
                return None, {"status": "walk err", "time": dt}
        ok = len(cyc) == target_len and all(cyc[(i+1) % len(cyc)] in adj[cyc[i]] for i in range(len(cyc))) and len(set(cyc)) == len(cyc)
        return (cyc if ok else None), {"status": solver.StatusName(status), "time": dt, "len": len(cyc), "ok": ok}
    return None, {"status": solver.StatusName(status), "time": dt}
