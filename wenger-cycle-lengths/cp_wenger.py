"""CP-SAT AddCircuit search for a (near-)Hamiltonian cycle in W_2(4)."""
import sys, time, argparse
from ortools.sat.python import cp_model
from wenger import wenger_W2_4, verify_cycle


def solve(target_len, time_limit=120.0, workers=1, fix_first_edge=False, seed=0):
    adj, idx = wenger_W2_4()
    nV = len(adj)
    r = (nV - target_len) // 2
    edges = [(u, v) for u in range(nV) for v in adj[u] if u < v]
    m = cp_model.CpModel()
    arcs = []
    arc_lits = {}  # (u,v) -> literal for directed arc u->v
    for u, v in edges:
        a = m.NewBoolVar(f"a_{u}_{v}")
        b = m.NewBoolVar(f"a_{v}_{u}")
        arc_lits[(u, v)] = a
        arc_lits[(v, u)] = b
        arcs.append((u, v, a))
        arcs.append((v, u, b))
    # self-loops = omitted vertices
    omit = {}
    for v in range(nV):
        y = m.NewBoolVar(f"y_{v}")
        omit[v] = y
        arcs.append((v, v, y))
    # exactly r omitted points, r omitted lines
    m.Add(sum(omit[v] for v in range(64)) == r)
    m.Add(sum(omit[v] for v in range(64, 128)) == r)
    # each undirected edge used in at most one direction
    for u, v in edges:
        m.Add(arc_lits[(u, v)] + arc_lits[(v, u)] <= 1)
    if fix_first_edge:
        # fix edge (0,128?) no, choose first edge from adjacency of 0
        u = 0; v = adj[0][0]
        if u < v:
            m.Add(arc_lits[(u, v)] == 1)
        else:
            m.Add(arc_lits[(v, u)] == 1)
    m.AddCircuit(arcs)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    solver.parameters.random_seed = seed
    solver.parameters.log_search_progress = False
    t0 = time.time()
    status = solver.Solve(m)
    dt = time.time() - t0
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        nxt = {}
        for u, v in edges:
            if solver.Value(arc_lits[(u, v)]):
                nxt[u] = v
            elif solver.Value(arc_lits[(v, u)]):
                nxt[v] = u
        # remaining non-omitted vertices should form one cycle; omitted have no nxt? self-loop chosen, and no edge selected
        used = [v for v in range(nV) if not solver.Value(omit[v])]
        # start any used
        start = used[0]
        cyc = [start]
        cur = start
        while True:
            cur = nxt[cur]
            if cur == start:
                break
            cyc.append(cur)
            if len(cyc) > nV:
                break
        ok = len(cyc) == target_len and verify_cycle(adj, cyc)
        return cyc if ok else None, dict(status=solver.StatusName(status), time=dt, cycle_len=len(cyc), ok=ok)
    return None, dict(status=solver.StatusName(status), time=dt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--len", type=int, default=126)
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--fix-edge", action="store_true")
    args = ap.parse_args()
    cyc, info = solve(args.len, args.time, args.workers, args.fix_edge, args.seed)
    print("INFO", info)
    if cyc:
        print("CYCLE", cyc)
