#!/usr/bin/env python3
"""Independent checks for extend_rgood output.

Usage:
  python verify_rgood.py selftest [--max-n 1000]
      Runs extend_rgood on r=2,3,4,5 and primes 5..59 up to --max-n and
      compares every row against a small independent Python computation of
      p_r(n) modulo M = product of those primes (Euler pentagonal recurrence).

  python verify_rgood.py check RESULTS.tsv
      Structural validation of a results file:
        * unique (r, m), m prime >= 5, -- values consistent
        * missing == 0  <=> first_missing == -1 and completion_N >= 0
        * completion_N satisfies 24 N == r (mod m), N >= ceil(r/24)
        * samples >= m - missing  (each sample can reveal at most one residue)
      Prints a summary and lists all non-good pairs found.
"""
import argparse
import subprocess
import sys
from pathlib import Path


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def pent_offsets(N: int):
    off = []
    k = 1
    while True:
        g1 = k * (3 * k - 1) // 2
        if g1 > N:
            break
        off.append(g1)
        g2 = k * (3 * k + 1) // 2
        if g2 <= N:
            off.append(g2)
        k += 1
    return off


def compute_pr_mod(N: int, max_r: int, M: int):
    """Return list a where a[t][n] = p_t(n) mod M for t=0..max_r (n=0..N)."""
    off = pent_offsets(N)
    cur = [0] * (N + 1)
    cur[0] = 1  # p_0
    levels = [cur]
    for _t in range(1, max_r + 1):
        nxt = [0] * (N + 1)
        lim = 0
        for n in range(N + 1):
            while lim < len(off) and off[lim] <= n:
                lim += 1
            acc = cur[n]
            for j in range(lim):
                if (j >> 1) & 1:
                    acc -= nxt[n - off[j]]
                else:
                    acc += nxt[n - off[j]]
            nxt[n] = acc % M
        cur = nxt
        levels.append(cur)
    return levels


def first_sampled_N(r: int, m: int) -> int:
    start = (r + 23) // 24
    inv24 = pow(24, -1, m)
    c0 = (r * inv24) % m
    first = c0
    if first < start:
        first += ((start - first + m - 1) // m) * m
    return first


def coverage_row(p_arr, r: int, m: int, N: int):
    first = first_sampled_N(r, m)
    if first > N:
        return 0, m, 0, -1
    seen = [False] * m
    missing = m
    completion = -1
    samples = 0
    seen_count = 0
    for n in range(first, N + 1, m):
        samples += 1
        v = p_arr[n] % m
        if not seen[v]:
            seen[v] = True
            seen_count += 1
            missing -= 1
            if missing == 0:
                completion = n
    if completion >= 0:
        samples_at_completion = (completion - first) // m + 1
        return samples_at_completion, 0, -1, completion
    first_missing = next((v for v in range(m) if not seen[v]), -1)
    return samples, missing, first_missing, completion


def find_exe(explicit=None) -> Path:
    if explicit:
        return Path(explicit)
    here = Path(__file__).resolve().parent
    for name in ("extend_rgood.exe", "extend_rgood"):
        p = here / name
        if p.exists():
            return p
    raise SystemExit("extend_rgood binary not found; compile extend_rgood.cpp or pass --exe")


def parse_results(text: str):
    rows = {}
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        raise ValueError("empty results")
    start = 0
    if lines[0].startswith("r\t") or lines[0].split()[0] == "r":
        start = 1
    for ln in lines[start:]:
        a = ln.split()
        if len(a) != 6:
            raise ValueError(f"expected 6 columns, got: {ln}")
        r, m, samples, missing, first_missing, completion = map(int, a)
        key = (r, m)
        if key in rows:
            raise ValueError(f"duplicate row {key}")
        rows[key] = (samples, missing, first_missing, completion)
    return rows


def cmd_selftest(args):
    exe = find_exe(args.exe)
    N = args.max_n
    primes = [p for p in range(5, 60) if is_prime(p)]
    rs = [2, 3, 4, 5]
    out = subprocess.check_output(
        [str(exe), "--r", "2,3,4,5", "--primes", ",".join(map(str, primes)),
         "--max-n", str(N), "--mod-bits", str(args.mod_bits), "--no-progress"],
        text=True)
    rows = parse_results(out)

    M = 1
    for p in primes:
        M *= p
    levels = compute_pr_mod(N, max(rs), M)
    mismatches = []
    for r in rs:
        for m in primes:
            exp = coverage_row(levels[r], r, m, N)
            got = rows.get((r, m))
            if got != exp:
                mismatches.append(((r, m), exp, got))
    if mismatches:
        print(f"SELFTEST FAILED: {len(mismatches)} mismatches")
        for x in mismatches[:10]:
            print(" ", x)
        return 1
    known_nongood = {(2, 5), (3, 11), (3, 17), (4, 7), (5, 11), (5, 23)}
    # At this small N not every good pair must be complete, but the known
    # non-good pairs must already show missing residues.
    for key in known_nongood:
        if rows[key][1] == 0:
            print(f"SELFTEST FAILED: known non-good {key} reported complete at N={N}")
            return 1
    print(f"SELFTEST OK: {len(rows)} rows match independent Python at N={N} "
          f"(mod product M={M}, bits={M.bit_length()})")
    return 0


def cmd_check(args):
    text = Path(args.file).read_text(encoding="utf-8")
    rows = parse_results(text)
    errors = []
    nongood = []
    for (r, m), (samples, missing, first_missing, completion) in sorted(rows.items()):
        if r < 1:
            errors.append(f"r<1 at ({r},{m})")
        if m < 5 or not is_prime(m) or m % 2 == 0 or m % 3 == 0:
            errors.append(f"m not prime >=5 at ({r},{m})")
        if missing < 0 or missing > m:
            errors.append(f"missing out of range at ({r},{m})")
        if samples < 0:
            errors.append(f"negative samples at ({r},{m})")
        if missing == 0:
            if first_missing != -1:
                errors.append(f"missing=0 but first_missing={first_missing} at ({r},{m})")
            if completion < 0:
                errors.append(f"missing=0 but completion_N<0 at ({r},{m})")
            else:
                start = (r + 23) // 24
                if completion < start or (24 * completion - r) % m != 0:
                    errors.append(f"bad completion_N={completion} at ({r},{m})")
            if samples < m:
                errors.append(f"samples={samples}<m at complete ({r},{m})")
        else:
            if completion != -1:
                errors.append(f"missing>0 but completion_N={completion} at ({r},{m})")
            if not (0 <= first_missing < m):
                errors.append(f"bad first_missing={first_missing} at ({r},{m})")
            if samples < m - missing:
                errors.append(f"samples={samples} < m-missing={m-missing} at ({r},{m})")
            nongood.append((r, m, samples, missing, first_missing))
    if errors:
        print(f"CHECK FAILED: {len(errors)} structural error(s)")
        for e in errors[:20]:
            print(" ", e)
        return 1
    complete = len(rows) - len(nongood)
    print(f"CHECK OK: {len(rows)} rows, {complete} complete, {len(nongood)} incomplete")
    if nongood:
        print("Incomplete rows (r, m, samples, missing, first_missing):")
        for x in nongood:
            print(" ", x)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    st = sub.add_parser("selftest", help="compare against independent Python computation")
    st.add_argument("--max-n", type=int, default=1000)
    st.add_argument("--exe", default=None)
    st.add_argument("--mod-bits", type=int, default=32, choices=(32, 64))
    ck = sub.add_parser("check", help="structurally validate a results TSV")
    ck.add_argument("file")
    args = ap.parse_args()
    if args.cmd == "selftest":
        return cmd_selftest(args)
    return cmd_check(args)


if __name__ == "__main__":
    sys.exit(main())
