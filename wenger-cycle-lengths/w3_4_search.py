"""Fast search for intermediate-length cycles in W_3(4).

Key idea: start from a Hamiltonian cycle H and take a single chord e=(u,v)
not in H.  The chord plus either u-v arc of H is a simple cycle whose length
is determined by the H-distance between u and v.  A random Hamiltonian cycle
has ~512 chords, so its chord-distance spectrum should cover almost every
even length up to N+1-girth.  Two-chord shortcuts handle the remaining
near-Hamiltonian lengths.

Usage:
  python w3_4_search.py --mode coverage [--seed 0] [--time 10]
  python w3_4_search.py --mode target --k 145 [--seed 0] [--time 10]
  python w3_4_search.py --mode all --kmin 145 --kmax 255 [--time 60]
"""
import argparse
import time
from collections import defaultdict

from ortools.sat.python import cp_model

from wenger_prime_power import wenger_field, verify_cycle


def get_graph(n=3, q=4):
    return wenger_field(n, q)


def solve_hamiltonian(adj, time_limit=30.0, workers=1, seed=0,
                      forbidden_cycles=None, extra_constraints=None):
    """Find a Hamiltonian cycle with CP-SAT AddCircuit (spanning all vertices)."""
    nV = len(adj)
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
        m.Add(a + b <= 1)
    m.AddCircuit(arcs)
    if forbidden_cycles:
        for hedges in forbidden_cycles:
            # forbid reusing all edges of a previous Hamiltonian cycle
            m.Add(sum(lit[(u, v)] + lit[(v, u)] for (u, v) in hedges) <= nV - 1)
    if extra_constraints is not None:
        extra_constraints(m, lit, edges)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    solver.parameters.random_seed = seed
    t0 = time.time()
    status = solver.Solve(m)
    dt = time.time() - t0
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, {"status": solver.StatusName(status), "time": dt}
    nxt = {}
    for u, v in edges:
        if solver.Value(lit[(u, v)]):
            nxt[u] = v
        elif solver.Value(lit[(v, u)]):
            nxt[v] = u
    H = [0]
    cur = 0
    while True:
        cur = nxt[cur]
        if cur == 0:
            break
        H.append(cur)
        if len(H) > nV:
            return None, {"status": "walk error", "time": dt}
    if len(H) != nV or not verify_cycle(adj, H):
        return None, {"status": "invalid cycle", "time": dt, "len": len(H)}
    return H, {"status": solver.StatusName(status), "time": dt}


def cycle_edges(H):
    N = len(H)
    return [(min(H[i], H[(i + 1) % N]), max(H[i], H[(i + 1) % N]))
            for i in range(N)]


def single_chord_cycles(adj, H):
    """Return dict length -> (u,v,d) for every single-chord cycle.

    H is a Hamiltonian cycle.  d is the forward H-distance from u to v in
    {1,...,N-1}; the two cycles have lengths d+1 and N-d+1.
    """
    N = len(adj)
    pos = {v: i for i, v in enumerate(H)}
    hset = set(cycle_edges(H))
    res = {}
    for u in range(N):
        for v in adj[u]:
            if u >= v:
                continue
            if (u, v) in hset:
                continue
            d = (pos[v] - pos[u]) % N
            for L in (d + 1, N - d + 1):
                if L not in res:
                    res[L] = (u, v, d)
    return res


def build_single_chord_cycle(H, u, v, use_forward_from_u, N):
    """Build cycle vertices for chord (u,v)."""
    pos = {x: i for i, x in enumerate(H)}
    if use_forward_from_u:
        i = pos[u]
        d = (pos[v] - i) % N
        return [H[(i + t) % N] for t in range(d + 1)]
    else:
        i = pos[v]
        d = (pos[u] - i) % N
        return [H[(i + t) % N] for t in range(d + 1)]


def two_chord_cycles(adj, H, store_examples=True):
    """Enumerate cycles formed by exactly two non-H edges and two H arcs.

    Sort the four chord endpoints around H as p0<p1<p2<p3.  The gaps
    g0=p1-p0, g1=p2-p1, g2=p3-p2, g3=N-p3+p0 are the only H arcs whose
    interiors avoid the other endpoints.  A 2-chord cycle uses two opposite
    gaps, provided both gaps join endpoints of different chords.  Its length
    is (gap_a + gap_b) + 2.

    Returns dict L -> example (e1, e2) (the chord pairs; the actual cycle of
    length L must be reconstructed with build_two_chord_cycle(..., L)).
    """
    N = len(adj)
    pos = {v: i for i, v in enumerate(H)}
    hset = set(cycle_edges(H))
    chords = [(u, v) for u in range(N) for v in adj[u]
              if u < v and (u, v) not in hset]
    res = {}
    for i in range(len(chords)):
        e1 = chords[i]
        u1, v1 = e1
        for j in range(i + 1, len(chords)):
            e2 = chords[j]
            u2, v2 = e2
            if len({u1, v1, u2, v2}) < 4:
                continue
            pts = sorted([(pos[u1], e1), (pos[v1], e1),
                          (pos[u2], e2), (pos[v2], e2)])
            p = [x for x, _ in pts]
            e = [lab for _, lab in pts]
            gaps = [p[1] - p[0], p[2] - p[1], p[3] - p[2], N - p[3] + p[0]]
            # opposite gap pairs (0,2) and (1,3)
            for a, b in ((0, 2), (1, 3)):
                if e[a] != e[(a + 1) % 4] and e[b] != e[(b + 1) % 4]:
                    L = gaps[a] + gaps[b] + 2
                    if L not in res:
                        res[L] = (e1, e2)
    return res


def build_two_chord_cycle(adj, H, e1, e2, target_len=None):
    """Extract a simple cycle using chords e1,e2 and H arcs.
    If target_len is given, only return a cycle of that length."""
    N = len(adj)
    pos = {v: i for i, v in enumerate(H)}
    (u1, v1), (u2, v2) = e1, e2
    best = None
    for x, y in ((u1, v1), (v1, u1)):
        for z, w in ((u2, v2), (v2, u2)):
            for step1 in (1, -1):
                d1 = ((pos[z] - pos[y]) % N if step1 == 1
                      else (pos[y] - pos[z]) % N)
                path1 = [H[(pos[y] + step1 * t) % N] for t in range(d1 + 1)]
                set1 = set(path1)
                for step2 in (1, -1):
                    d2 = ((pos[x] - pos[w]) % N if step2 == 1
                          else (pos[w] - pos[x]) % N)
                    path2 = [H[(pos[w] + step2 * t) % N] for t in range(d2 + 1)]
                    if len(set(path2)) != len(path2):
                        continue
                    if set1 & set(path2):
                        continue
                    cyc = path1 + path2
                    if len(cyc) != len(set(cyc)):
                        continue
                    if target_len is not None and len(cyc) != target_len:
                        continue
                    if verify_cycle(adj, cyc):
                        if target_len is not None:
                            return cyc
                        if best is None or len(cyc) < len(best):
                            best = cyc
    return best


def coverage_report(adj, H):
    N = len(adj)
    one = single_chord_cycles(adj, H)
    two = two_chord_cycles(adj, H)
    print(f"N={N} H_len={len(H)} single lengths={len(one)} max={max(one)} "
          f"min={min(one)}", flush=True)
    print(f"two-chord lengths={len(two)} max={max(two)} min={min(two)}", flush=True)
    missing_one = [L for L in range(4, N + 1, 2) if L not in one]
    missing_both = [L for L in range(4, N + 1, 2) if L not in one and L not in two]
    print("missing after single (even L):", missing_one, flush=True)
    print("missing after single+two (even L):", missing_both, flush=True)
    return one, two


def cycle_lookup(adj, H):
    """Precompute single- and two-chord lookup tables for Hamiltonian cycle H."""
    one = single_chord_cycles(adj, H)
    two = two_chord_cycles(adj, H)
    return one, two


def extract_cycle(adj, H, L, one=None, two=None, N=None):
    """Return (cycle, method) for length L from H/chords, or (None, None)."""
    if N is None:
        N = len(adj)
    if L == N:
        if verify_cycle(adj, H):
            return list(H), "hamiltonian"
        return None, None
    if one is not None and L in one:
        u, v, d = one[L]
        # the cycle of length d+1 uses the forward u->v arc;
        # the other orientation gives the cycle of length N-d+1.
        use_forward = (L == d + 1)
        cyc = build_single_chord_cycle(H, u, v, use_forward, N)
        if len(cyc) == L and verify_cycle(adj, cyc):
            return cyc, "single-chord"
    if two is not None and L in two:
        e1, e2 = two[L]
        cyc = build_two_chord_cycle(adj, H, e1, e2, target_len=L)
        if cyc is not None and len(cyc) == L and verify_cycle(adj, cyc):
            return cyc, "two-chord"
    return None, None


def solve_targets(adj, targets, seed=0, ham_time=10.0, fallback_time=30.0,
                  extra_ham_tries=0, out_path=None, verbose=True,
                  meta=None):
    """Find cycles of lengths 2k for all k in targets.

    Strategy: one Hamiltonian cycle gives single- and two-chord shortcuts.
    Try extra Hamiltonian cycles if requested.  Remaining targets fall back
    to CP-SAT AddCircuit with omitted vertices.
    """
    from cp_general import solve_cycle_graph
    N = len(adj)
    tors = set(targets)
    results = {}
    methods = {}
    pending = set(tors)
    t_start = time.time()
    H, info = solve_hamiltonian(adj, time_limit=ham_time, seed=seed)
    if verbose:
        print("hamiltonian:", info, flush=True)
    if H is None:
        H_list = []
    else:
        H_list = [H]
    hi = 0
    while H is not None and pending:
        t0 = time.time()
        # Single-chord shortcuts are cheap; only build the two-chord table if needed.
        one = single_chord_cycles(adj, H)
        two = None
        resolved_total = 0
        for pass_name in ("single", "two"):
            if not pending:
                break
            if pass_name == "two":
                if two is None:
                    two = two_chord_cycles(adj, H)
            resolved = []
            for k in sorted(pending):
                L = 2 * k
                cyc, method = extract_cycle(adj, H, L, one, two, N)
                if cyc is not None:
                    results[k] = cyc
                    methods[k] = method
                    resolved.append(k)
            for k in resolved:
                pending.discard(k)
            resolved_total += len(resolved)
        if verbose:
            print(f"  H#{hi}: resolved {resolved_total} newly, pending {len(pending)}, "
                  f"chord-scan={time.time()-t0:.3f}s", flush=True)
        if not pending or hi >= extra_ham_tries:
            break
        # find another Hamiltonian cycle avoiding all edges of previous ones
        forbidden = [cycle_edges(h) for h in H_list]
        H, info = solve_hamiltonian(adj, time_limit=ham_time, seed=seed + hi + 1,
                                    forbidden_cycles=forbidden)
        if verbose:
            print(f"  hamiltonian#{hi+1}:", info, flush=True)
        if H is None:
            break
        H_list.append(H)
        hi += 1
    # fallback for remaining targets
    for k in sorted(pending):
        L = 2 * k
        t0 = time.time()
        cyc, info = solve_cycle_graph(adj, N // 2, L,
                                      time_limit=fallback_time, workers=1)
        dt = time.time() - t0
        if cyc is not None and verify_cycle(adj, cyc):
            results[k] = cyc
            methods[k] = "cp-sat"
            if verbose:
                print(f"  fallback k={k} solved in {dt:.3f}s", flush=True)
        else:
            methods[k] = f"FAILED {info}"
            if verbose:
                print(f"  fallback k={k} FAILED {info} ({dt:.3f}s)", flush=True)
        pending.discard(k)
    if verbose:
        missing = [k for k in sorted(tors) if k not in results]
        print(f"done: {len(results)}/{len(tors)} found, missing={missing}, "
              f"total={time.time()-t_start:.3f}s", flush=True)
    if out_path and results:
        import json
        m = meta or {}
        n_q = m.get("n_q")
        Npart = N // 2
        obj = {
            "graph": m.get("graph", f"Wenger graph W_3(4)"),
            "field": m.get("field", "GF(4)"),
            "definition": m.get(
                "definition",
                "points (p1..p4), lines [l1..l4] over GF(4); "
                "adjacent iff p_j+l_j=p_1 l_{j-1} for j=2..4"),
            "vertex_encoding": m.get(
                "vertex_encoding",
                f"lexicographic base-{4} index in 0..{Npart-1}; "
                f"line index offset {Npart}"),
            "created": "2027-01-02",
            "generator": "wenger-cycle-lengths/w3_4_search.py "
                         "(Hamiltonian cycle + chord shortcuts + CP-SAT fallback)",
            "range": f"k={min(tors)}..{max(tors)}" + (", k!=5" if 5 not in tors else ""),
            "methods": {str(k): methods[k] for k in sorted(results)},
            "cycles": [{"k": k, "cycle_length": 2 * k,
                        "cycle_vertices": results[k]}
                       for k in sorted(results)],
        }
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=1)
        if verbose:
            print("wrote", out_path, flush=True)
    return results, methods


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3)
    ap.add_argument("--q", type=int, default=4)
    ap.add_argument("--mode", choices=["coverage", "target", "targets", "all"],
                    default="coverage")
    ap.add_argument("--k", type=int, default=145)
    ap.add_argument("--ks", type=str, default="145,200,254,255")
    ap.add_argument("--kmin", type=int, default=145)
    ap.add_argument("--kmax", type=int, default=255)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--time", type=float, default=10.0)
    ap.add_argument("--extra-ham", type=int, default=0)
    ap.add_argument("--fallback-time", type=float, default=30.0)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    t0 = time.time()
    adj, _ = get_graph(args.n, args.q)
    N = len(adj)
    print(f"graph W_{args.n}({args.q}): V={N} E={sum(map(len, adj))//2} "
          f"build={time.time()-t0:.3f}s", flush=True)
    if args.mode == "coverage":
        H, info = solve_hamiltonian(adj, time_limit=args.time,
                                    seed=args.seed)
        print("hamiltonian:", info, flush=True)
        if H is None:
            return
        print(f"total elapsed={time.time()-t0:.3f}s", flush=True)
        coverage_report(adj, H)
        print(f"total elapsed={time.time()-t0:.3f}s", flush=True)
        return
    if args.mode == "target":
        targets = [args.k]
    elif args.mode == "targets":
        targets = [int(x) for x in args.ks.split(",") if x.strip()]
    else:
        targets = [k for k in range(args.kmin, args.kmax + 1) if k != 5]
    qpow = args.q ** (args.n + 1)
    meta = {
        "graph": f"Wenger graph W_{args.n}({args.q})",
        "field": f"GF({args.q})",
        "definition": f"points (p1..p{args.n+1}), lines [l1..l{args.n+1}] "
                      f"over GF({args.q}); adjacent iff p_j+l_j=p_1 l_{{j-1}} "
                      f"for j=2..{args.n+1}",
        "vertex_encoding": f"lexicographic base-{args.q} index in 0..{qpow-1}; "
                           f"line index offset {qpow}",
    }
    solve_targets(adj, targets, seed=args.seed, ham_time=args.time,
                  fallback_time=args.fallback_time,
                  extra_ham_tries=args.extra_ham, out_path=args.out, meta=meta)


if __name__ == "__main__":
    main()
