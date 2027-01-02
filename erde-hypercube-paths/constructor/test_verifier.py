#!/usr/bin/env python3
"""Unit/negative tests for verifiers, streaming verifier, CLI, and guards."""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from construct import StreamingVerifier, construct, iter_paths
from verifier import cut_max_paths, verify_paths


def expect_assert(fn, label):
    try:
        fn()
    except AssertionError:
        return
    raise AssertionError(f"expected AssertionError for {label}")


def test_verify_paths_negative():
    paths = construct(4, 4, do_verify=False)
    verify_paths(4, 4, paths)

    bad = copy.deepcopy(paths)
    bad[1] = list(bad[0])
    expect_assert(lambda: verify_paths(4, 4, bad), "duplicate edge/path")

    bad = copy.deepcopy(paths)
    bad[0] = bad[0][:-1]
    expect_assert(lambda: verify_paths(4, 4, bad), "wrong path length")

    bad = copy.deepcopy(paths)
    bad[0][1] = bad[0][1] ^ 3  # flip two bits -> not a cube edge
    expect_assert(lambda: verify_paths(4, 4, bad), "non-edge")

    bad = copy.deepcopy(paths)
    bad[0][1] = bad[0][0]
    expect_assert(lambda: verify_paths(4, 4, bad), "non-simple")

    bad = copy.deepcopy(paths)
    bad[0][0] = 1 << 10
    expect_assert(lambda: verify_paths(4, 4, bad), "vertex out of range")

    expect_assert(lambda: verify_paths(4, 4, paths[:-1]), "too few paths")

    expect_assert(lambda: cut_max_paths(4, [[0, 1, 0]], 2),
                  "cut_max_paths invalid path")


def test_streaming_negative():
    paths = construct(4, 4, do_verify=False)

    sv = StreamingVerifier(4, 4)
    for p in paths:
        sv.feed(p)
    sv.finish()

    sv = StreamingVerifier(4, 4)
    sv.feed(paths[0])
    expect_assert(lambda: sv.feed(paths[0]), "stream duplicate edge")

    sv = StreamingVerifier(4, 4)
    bad = list(paths[0])
    bad.pop()
    expect_assert(lambda: sv.feed(bad), "stream wrong length")

    sv = StreamingVerifier(4, 4)
    bad = list(paths[0])
    bad[1] ^= 3
    expect_assert(lambda: sv.feed(bad), "stream non-edge")

    sv = StreamingVerifier(4, 4)
    bad = list(paths[0])
    bad[1] = bad[0]
    expect_assert(lambda: sv.feed(bad), "stream non-simple")

    sv = StreamingVerifier(4, 4)
    sv.feed(paths[0])
    expect_assert(sv.finish, "stream premature finish")


def test_cli_out_and_no_verify():
    here = Path(__file__).resolve().parent
    construct_py = str(here / "construct.py")

    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "q6_8.json")
        r = subprocess.run(
            [sys.executable, construct_py, "6", "8", "--out", out],
            capture_output=True, text=True, encoding="utf-8",
        )
        assert r.returncode == 0, r.stderr
        assert not os.path.exists(out + ".tmp")
        data = json.load(open(out, encoding="utf-8"))
        assert data["n"] == 6 and data["k"] == 8
        verify_paths(6, 8, data["paths"])

        out2 = os.path.join(d, "q6_8_nv.json")
        r = subprocess.run(
            [sys.executable, construct_py, "6", "8", "--out", out2, "--no-verify"],
            capture_output=True, text=True, encoding="utf-8",
        )
        assert r.returncode == 0, r.stderr
        data2 = json.load(open(out2, encoding="utf-8"))
        verify_paths(6, 8, data2["paths"])

    r = subprocess.run(
        [sys.executable, construct_py, "6", "7"],
        capture_output=True, text=True, encoding="utf-8",
    )
    assert r.returncode != 0


def test_large_guards():
    import hamilton
    import mersenne
    import nonmersenne
    import two_bit

    expect = lambda fn, label: _expect_memory(fn, label)
    expect(lambda: hamilton.hamilton_cycles(24), "hamilton Q24 guard")
    expect(lambda: next(two_bit.iter_two_bit_paths(30, 3)), "two_bit guard")
    expect(lambda: next(mersenne.iter_mersenne_paths(30, 15)), "mersenne guard")
    expect(lambda: next(nonmersenne.iter_nonmersenne_paths(54, 27)), "nonmersenne guard")


def _expect_memory(fn, label):
    try:
        fn()
    except MemoryError:
        return
    raise AssertionError(f"expected MemoryError for {label}")


def main():
    test_verify_paths_negative()
    print("test_verify_paths_negative: OK")
    test_streaming_negative()
    print("test_streaming_negative: OK")
    test_cli_out_and_no_verify()
    print("test_cli_out_and_no_verify: OK")
    test_large_guards()
    print("test_large_guards: OK")
    # Sanity: lazy iterator yields 8 paths for Q12/3072
    assert sum(1 for _ in iter_paths(12, 3072)) == 8
    print("streaming count sanity: OK")
    print("ALL VERIFIER/CLI TESTS PASSED")


if __name__ == "__main__":
    main()
