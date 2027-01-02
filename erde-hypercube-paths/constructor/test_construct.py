#!/usr/bin/env python3
"""Fast-ish integration test for construct.py.

Default: all admissible k for n=2,4,6,8,10,12, plus selected cuts for n=14..20.
Use --extended to include more n=18/20 cuts.
"""
import sys
import time

from construct import construct
from verifier import is_admissible

FAST = {
    14: [14336, 7168, 28, 8192],
    16: [32768],
    18: [196608, 147456, 131072, 65536, 24576, 73728],
    20: [81920, 655360],
}
EXTENDED = {
    18: [3, 9, 196608, 147456, 131072, 65536, 24576, 73728],
    20: [1, 5, 81920, 655360, 131072],
}


def main():
    extended = "--extended" in sys.argv[1:]
    t0 = time.time()
    for n in (2, 4, 6, 8, 10, 12):
        ks = [k for k in range(1, 1 << n) if is_admissible(n, k)]
        t = time.time()
        for k in ks:
            construct(n, k, do_verify=True)
        print(f"n={n}: all {len(ks)} admissible k verified ({time.time()-t:.2f}s)", flush=True)
    selected = EXTENDED if extended else FAST
    for n, ks in selected.items():
        t = time.time()
        for k in ks:
            construct(n, k, do_verify=True)
        print(f"n={n}: selected {ks} verified ({time.time()-t:.2f}s)", flush=True)
    print(f"ALL CONSTRUCT TESTS PASSED in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
