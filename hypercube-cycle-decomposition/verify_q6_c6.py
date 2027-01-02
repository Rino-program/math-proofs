"""Independent verifier for q6_C6_cycles.json."""
import json
import os


BASE = os.path.dirname(os.path.abspath(__file__))


def main(path=None):
    if path is None:
        path = os.path.join(BASE, "q6_C6_cycles.json")
    data = json.load(open(path))
    n, k = data["n"], data["k"]
    assert (n, k) == (6, 6)
    E = n * (1 << (n - 1))
    seen = set()
    for idx, cyc in enumerate(data["cycles"]):
        assert len(cyc) == k, (idx, len(cyc))
        assert len(set(cyc)) == k, (idx, "repeated vertex")
        for i in range(k):
            a, b = cyc[i], cyc[(i + 1) % k]
            assert 0 <= a < (1 << n) and 0 <= b < (1 << n)
            assert (a ^ b).bit_count() == 1, (idx, i, a, b)
            e = (min(a, b), max(a, b))
            assert e not in seen, (idx, "repeated edge", e)
            seen.add(e)
    assert len(seen) == E, (len(seen), E)
    print(f"VERIFIED: Q_{n} decomposed into {len(data['cycles'])} copies of C_{k}; "
          f"all {E} edges covered exactly once.")


if __name__ == "__main__":
    main()
