"""Generate explicit cycles of every conjectured length in W_2(4) via CP-SAT AddCircuit."""
import json, os, time
from cp_wenger import solve
from wenger import wenger_W2_4, verify_cycle

adj, idx = wenger_W2_4()
verts = list(idx.keys())

records = []
t0 = time.time()
for k in range(4, 65):
    if k == 5:
        continue
    L = 2 * k
    cyc, info = solve(L, time_limit=30.0, workers=1, seed=0)
    assert cyc is not None and verify_cycle(adj, cyc), (k, info)
    records.append({
        "k": k,
        "cycle_length": L,
        "cycle_vertices": cyc,
        "cycle_points": [[verts[v] for v in cyc if v < 64][i] for i in range(k)],
        "cycle_lines": [[verts[v - 64] for v in cyc if v >= 64][i] for i in range(k)],
        "note": "interleaved point/line vertex indices; point i = 0..63, line i = 64..127",
    })
    print(f"k={k} len={L} ok time={info['time']:.3f}s total={time.time()-t0:.1f}s", flush=True)

out = {
    "graph": "Wenger graph W_2(4)",
    "definition": "points (p1,p2,p3), lines [l1,l2,l3] over F4={0,1,w,w+1}, w^2=w+1; adjacent iff p2+l2=p1*l1 and p3+l3=p1*l2",
    "vertex_encoding": "point (a,b,c) with index 16*a+4*b+c in 0..63; line index 64 + 16*l1+4*l2+l3",
    "created": "2027-01-02",
    "generator": "wenger-cycle-lengths/gen_w2_4_all.py (OR-Tools CP-SAT AddCircuit)",
    "range": "k=4..64, k!=5 (cycles of length 2k)",
    "cycles": records,
}
out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w2_4_cycles.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1)
print("wrote", len(records), "cycles, total time", time.time() - t0)
