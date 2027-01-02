"""Extract the pre-fork folded cycles from the Erde constructor for (n,d)=(14,7).

For n=14, the Mersenne branch constructs pairs of cycles of length
M_7 = 7*2^(14-2-1) = 14336, then performs a fork exchange to turn each pair
into two paths.  We intercept the cycles just before the fork.
"""
import json
import os
import sys
import time
from array import array

BASE = os.path.dirname(os.path.abspath(__file__))
# Sibling dependency: ../erde-hypercube-paths/constructor (relative path).
CONSTRUCTOR = os.path.normpath(os.path.join(BASE, "..", "erde-hypercube-paths", "constructor"))
sys.path.insert(0, CONSTRUCTOR)
import mersenne  # noqa: E402

captured = []
orig_fork = mersenne._fork_open_known


def hook(C, D, u, va, vb, dtype):
    captured.append((list(C), list(D)))
    return orig_fork(C, D, u, va, vb, dtype)


def main():
    n, d = 14, 7
    t0 = time.time()
    mersenne._fork_open_known = hook
    # Consume the generator (paths are discarded after the hook captures C,D).
    cnt = 0
    for _path in mersenne.iter_mersenne_paths(n, d, as_array=True):
        cnt += 1
    dt = time.time() - t0
    print("paths yielded", cnt, "cycle pairs captured", len(captured),
          "time", round(dt, 2), flush=True)
    cycles = []
    for C, D in captured:
        cycles.append(C)
        cycles.append(D)
    assert len(cycles) == (n * (1 << (n - 1))) // 14336
    with open(os.path.join(BASE, "q14_C14336_cycles.json"), "w") as f:
        json.dump({"n": n, "k": 14336, "source": "pre-fork folded cycles of Erde constructor d=7",
                   "cycles": cycles}, f)
    print("saved q14_C14336_cycles.json", flush=True)


if __name__ == "__main__":
    main()
