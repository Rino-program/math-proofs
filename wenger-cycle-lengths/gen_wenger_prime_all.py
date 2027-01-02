"""Generate explicit cycles for all k=4..q^{n+1}, k!=5 in W_n(q) (prime q)."""
import json, sys, time, argparse
from wenger_gf import wenger_prime, verify_cycle
from cp_general import solve_cycle_graph


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=None)
    ap.add_argument("--time-per-k", type=float, default=30.0)
    args = ap.parse_args()
    adj, idx = wenger_prime(args.n, args.q)
    N = len(adj) // 2
    kmax = args.kmax if args.kmax is not None else N
    records = []
    t0 = time.time()
    for k in range(args.kmin, kmax + 1):
        if k == 5:
            continue
        L = 2 * k
        cyc, info = solve_cycle_graph(adj, N, L, time_limit=args.time_per_k)
        if cyc is None:
            print(f"FAILED k={k} info={info}", flush=True)
            sys.exit(1)
        assert verify_cycle(adj, cyc)
        records.append({"k": k, "cycle_length": L, "cycle_vertices": cyc})
        print(f"k={k} len={L} time={info['time']:.3f}s total={time.time()-t0:.1f}s", flush=True)
    obj = {
        "graph": f"Wenger graph W_{args.n}({args.q})",
        "field": f"prime field F_{args.q}",
        "definition": "points (p1..p_{n+1}), lines [l1..l_{n+1}] over F_q; adjacent iff p_j+l_j=p_1 l_{j-1} for j=2..n+1",
        "vertex_encoding": f"lexicographic base-{args.q} index of tuple in 0..{N-1}; line index offset {N}",
        "created": "2027-01-02",
        "generator": "wenger-cycle-lengths/gen_wenger_prime_all.py (OR-Tools CP-SAT AddCircuit)",
        "range": f"k={args.kmin}..{kmax}, k!=5",
        "cycles": records,
    }
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1)
    print("wrote", len(records), "cycles to", args.out, "in", time.time() - t0)


if __name__ == "__main__":
    main()
