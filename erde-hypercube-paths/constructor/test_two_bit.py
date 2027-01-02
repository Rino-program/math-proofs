"""Verification and timing for two_bit.two_bit_max_paths."""
from __future__ import annotations

import sys
import time

from two_bit import two_bit_max_paths
from verifier import verify_paths


REQUIRED_CASES = [(6, 3), (10, 5), (12, 3)]
EXTENDED_CASES = [(18, 3), (18, 9)]


def check_case(n: int, d: int, do_verify: bool = True) -> float:
    """Build and verify the maximal-length two-bit decomposition for (n, d)."""
    r = d.bit_length() - 1
    P = 1 << r
    assert d == P + 1, ("test case is not two-binary-ones", n, d)
    assert n % (2 * d) == 0
    m = n // (2 * d)
    k = d * (1 << (n - r - 1))
    expected_paths = 2 * m * P

    t0 = time.perf_counter()
    paths = two_bit_max_paths(n, d)
    t_build = time.perf_counter() - t0

    assert isinstance(paths, list), "result is not a list"
    assert len(paths) == expected_paths, (len(paths), expected_paths)
    assert all(isinstance(p, list) for p in paths)
    assert all(len(p) == k + 1 for p in paths)
    assert all(len(set(p)) == k + 1 for p in paths)

    if do_verify:
        verify_paths(n, k, paths)
    t_verify = time.perf_counter() - t0 - t_build
    print(
        f"n={n:2d}, d={d:2d} (m={m}, r={r}, P={P}): OK  "
        f"paths={len(paths):2d}  length={k:6d}  "
        f"build={t_build:.3f}s  verify={t_verify:.3f}s"
    )
    return t_build + t_verify


def test_invalid_inputs() -> None:
    bad = [(7, 3), (8, 3), (6, 5), (12, 6), (12, 9), (10, 7)]
    for n, d in bad:
        try:
            two_bit_max_paths(n, d)
        except (ValueError, TypeError):
            pass
        else:
            raise AssertionError(f"expected rejection for n={n}, d={d}")
    print("invalid-input checks: OK")


def main(argv: list[str]) -> int:
    cases = list(REQUIRED_CASES)
    if "--extended" in argv:
        cases += EXTENDED_CASES
        argv = [a for a in argv if a != "--extended"]
    if argv:
        cases = []
        it = iter(argv)
        for a, b in zip(it, it):
            cases.append((int(a), int(b)))

    test_invalid_inputs()
    total = 0.0
    for n, d in cases:
        total += check_case(n, d)
    print(f"All {len(cases)} two-bit cases verified; total runtime {total:.3f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
