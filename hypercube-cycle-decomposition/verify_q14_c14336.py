"""Independent verifier for q14_C14336_cycles.json."""
import json
import os
import sys

BASE = os.path.dirname(os.path.abspath(__file__))


def main(path=None):
    if path is None:
        path = os.path.join(BASE, "q14_C14336_cycles.json")
    data = json.load(open(path))
    n, k = data["n"], data["k"]
    assert (n, k) == (14, 14336), (n, k)
    E = n * (1 << (n - 1))
    V = 1 << n
    seen = set()
    for idx, cyc in enumerate(data["cycles"]):
        assert len(cyc) == k, (idx, len(cyc))
        assert len(set(cyc)) == k, (idx, "repeated vertex")
        assert all(0 <= v < V for v in cyc)
        for i in range(k):
            a, b = cyc[i], cyc[(i + 1) % k]
            assert (a ^ b).bit_count() == 1, (idx, i, a, b)
            e = (a, b) if a < b else (b, a)
            assert e not in seen, (idx, "repeated edge", e)
            seen.add(e)
    assert len(seen) == E, (len(seen), E)
    print(f"VERIFIED: Q_{n} decomposed into {len(data['cycles'])} copies of C_{k}; "
          f"all {E} edges covered exactly once.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
