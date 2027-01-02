"""Coverage analysis for the hypercube cycle decomposition conjecture (OPB m047-b).

Families included (direct):
  - Gibson-Offner: k = 2^i, 2 <= i <= n
  - known n-cycle decomposition (Ramras; quoted in Tapadia et al.): k = n
  - Tapadia-Waphare-Borse: k = n 2^m, 1 <= m, 2^m <= n
  - AOT Theorem 1: for each odd divisor y of n, write n = x*y*2^beta
  - AOT Proposition 13: k = n 2^m, 1 <= m <= n - i1 - j + 1
  - (optional, conditional) pre-fork folded cycles of the Erde path
    constructor: the observed pattern would give, for every odd divisor
    d >= 3 of n, C_{d*2^{n-ceil(log2 d)}}.  This general family is NOT
    independently verified except for n=14,d=7 (q14_C14336_cycles.json);
    --prefork reports conditional coverage assuming the pattern.
Then product closure: if Q_a and Q_b decompose into C_k, so does Q_{a+b}.
The explicit local Q6 C6 certificate (q6_C6_cycles.json) is included as a check;
k=6 is already covered by the k=n family.
"""
import sys


def odd_divisors(n):
    m = n
    while m % 2 == 0:
        m //= 2
    return [d for d in range(1, m + 1) if m % d == 0]


def admissible(n):
    M = n * (1 << (n - 1))
    res = []
    for y in odd_divisors(n):
        a = 1
        while True:
            k = y * (1 << a)
            if k > M or k > (1 << n):
                break
            if k >= 4:
                res.append(k)
            a += 1
    return sorted(set(res))


def aot_direct(n):
    cov = set()
    # Gibson-Offner powers of two
    for i in range(2, n + 1):
        cov.add(1 << i)
    # known n-cycle decomposition (Ramras; quoted in Tapadia et al.)
    cov.add(n)
    # Tapadia et al. Theorem 1.1: m >= 1
    m = 1
    while (1 << m) <= n:
        cov.add(n * (1 << m))
        m += 1
    beta = 0
    t = n
    while t % 2 == 0:
        beta += 1
        t //= 2
    # AOT Theorem 1
    for y in odd_divisors(n):
        x = n // (y * (1 << beta))
        i1 = y.bit_length() - 1
        j = y.bit_count()
        qmax = n - i1 - 2 * x * j
        for q in range(0, qmax + 1):
            cov.add(y * (1 << (n - i1 - j - q + 1)))
    # AOT Proposition 13
    i1 = n.bit_length() - 1
    j = n.bit_count()
    for m in range(1, n - i1 - j + 2):
        cov.add(n * (1 << m))
    return cov


def prefork_max_direct(n):
    """Pre-fork folded cycles: maximum admissible length for each odd d >= 3."""
    cov = set()
    for d in odd_divisors(n):
        if d >= 3:
            # ceil(log2 d) = bit_length(d) - (1 if d is power of two else 0)
            # Here d is odd; d>=3 is not a power of two, so ceil(log2 d)=bit_length(d).
            a = n - d.bit_length()
            cov.add(d * (1 << a))
    return cov


def martinez_direct(n):
    cov = set()
    for a in range(3, n + 1, 2):
        if n % (2 * a) != 0:
            continue
        d = a.bit_count()
        s = sum(i for i in range(a.bit_length()) if (a >> i) & 1)
        amax = n - (d - 1) - s
        for al in range(1, amax + 1):
            cov.add(a * (1 << al))
    return cov


def closure_add(base_by_n):
    """base_by_n: dict n -> set of covered k. Return dict k -> set of n closed under addition."""
    ks = set()
    for s in base_by_n.values():
        ks |= s
    known_by_k = {}
    for k in ks:
        ns = {n for n, s in base_by_n.items() if k in s}
        # closure under sums of even integers
        maxn = max(n for n in base_by_n)
        changed = True
        while changed:
            changed = False
            cur = list(ns)
            for a in cur:
                for b in cur:
                    if a + b <= maxn and (a + b) % 2 == 0 and (a + b) not in ns:
                        ns.add(a + b)
                        changed = True
        known_by_k[k] = ns
    return known_by_k


def report(maxn=30, include_martinez=False, q6_cycles=(), include_prefork=False):
    base = {}
    for n in range(2, maxn + 1, 2):
        s = aot_direct(n)
        if include_martinez:
            s |= martinez_direct(n)
        if include_prefork:
            s |= prefork_max_direct(n)
        for k in q6_cycles:
            if k <= (1 << n) and (n * (1 << (n - 1))) % k == 0 and n == 6:
                s.add(k)
        base[n] = s
    closed = closure_add(base)
    rows = []
    for n in range(2, maxn + 1, 2):
        adm = set(admissible(n))
        unc = sorted(k for k in adm if n not in closed.get(k, set()))
        rows.append((n, len(adm), unc))
    return rows


if __name__ == '__main__':
    maxn = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    mart = '--martinez' in sys.argv
    pref = '--prefork' in sys.argv
    q6 = (4, 6, 8, 12, 24, 48, 64)
    rows = report(maxn, include_martinez=mart, q6_cycles=q6,
                  include_prefork=pref)
    for n, na, unc in rows:
        print(f'n={n:2d} adm={na:3d} uncovered={len(unc):3d}', end='')
        if len(unc) <= 12:
            print('  ' + str(unc), end='')
        print()
    all_unc = [(n, unc) for n, _, unc in rows if unc]
    print('\nFirst uncovered pairs:')
    count = 0
    for n, unc in all_unc:
        for k in unc[:10]:
            print(f'  (n={n}, k={k})')
            count += 1
            if count >= 30:
                break
        if count >= 30:
            break
