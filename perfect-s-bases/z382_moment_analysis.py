#!/usr/bin/env python3
"""Formal-power-sum moment check for the Z_382 obstruction.

Context (see Z382_OBSTRUCTION.md):
  A perfect restricted 5-basis A of Z_382 (|A|=9) must have o=5 odd
  elements O and 4 even elements E.  The 191 even-parity restricted subset
  sums cover all even residues of Z_382, the 191 odd-parity sums cover all
  odd residues.  Reducing modulo p=191 gives, for each parity class C and
  each k >= 0,

      M_{k,C} := sum_{S in C, |S|<=5} (sum_{a in S} a)^k
                 == sum_{x in F_p} x^k  (mod p).

For 1 <= k <= p-2 the right-hand side is 0 mod p.

Write u_j = sum_{o in O} o^j, v_j = sum_{e in E} e^j in F_p.  M_{k,C} is a
symmetric polynomial of degree k in the 9 variables, hence a polynomial in
the power sums u_j, v_j (degree k < p, so all Newton denominators are
invertible).  Modulo u_1,...,u_{k-1},v_1,...,v_{k-1}, it is affine in
(u_k, v_k).  This script computes the two 2x2 coefficient matrices by an
independent formal generating-function method and checks that their
determinants are nonzero for k=1..4.

The formal generating function used:
  log prod_i (1 + sigma*y*exp(z*x_i))
    = sum_{m>=1} (-1)^(m-1) sigma^m/m * y^m
        * sum_{r>=0} (m*z)^r/r! * p_r(X),
where p_0(X)=|X| and p_r(X)=sum_i x_i^r.  With sigma=+1 for all elements
we get all subsets; with sigma=-1 on O and +1 on E we get the signed
(even minus odd parity) subset sums.  Truncating y^0..y^5 and z^0..z^k
gives M_{k,even}, M_{k,odd}.  The routine is first checked against brute
force on random actual subsets of F_p.
"""

from math import comb
from itertools import combinations
import random

P = 191


def modinv(a):
    a %= P
    return pow(a, P - 2, P)


def mul_series(A, B, K):
    C = [[0] * (K + 1) for _ in range(6)]
    for y1 in range(6):
        rowA = A[y1]
        if not any(rowA):
            continue
        for y2 in range(6 - y1):
            rowB = B[y2]
            if not any(rowB):
                continue
            row = C[y1 + y2]
            for z1, a in enumerate(rowA):
                if not a:
                    continue
                for z2 in range(K + 1 - z1):
                    b = rowB[z2]
                    if b:
                        row[z1 + z2] = (row[z1 + z2] + a * b) % P
    return C


def exp_series(L, K):
    G = [[0] * (K + 1) for _ in range(6)]
    G[0][0] = 1
    powL = [[0] * (K + 1) for _ in range(6)]
    powL[0][0] = 1
    fact = 1
    for n in range(1, 6):
        powL = mul_series(powL, L, K)
        fact = fact * n % P
        invf = modinv(fact)
        for y in range(6):
            for z in range(K + 1):
                G[y][z] = (G[y][z] + powL[y][z] * invf) % P
    return G


def log_group(ps, size, sign, K):
    L = [[0] * (K + 1) for _ in range(6)]
    fact = [1] * (K + 1)
    for r in range(1, K + 1):
        fact[r] = fact[r - 1] * r % P
    invfact = [modinv(f) for f in fact]
    for m in range(1, 6):
        coeff_m = pow(sign % P, m, P) * modinv(m) % P
        if (m - 1) % 2 == 1:
            coeff_m = (-coeff_m) % P
        for r in range(0, K + 1):
            pr = size % P if r == 0 else ps[r] % P
            val = pr * pow(m, r, P) % P * invfact[r] % P
            L[m][r] = (L[m][r] + coeff_m * val) % P
    return L


def truncated_sum(G, K):
    R = [0] * (K + 1)
    for y in range(6):
        for z in range(K + 1):
            R[z] = (R[z] + G[y][z]) % P
    return R


def moments_from_power_sums(u, v, K):
    """(even_moments[0..K], odd_moments[0..K]) modulo P."""
    ps_all = [(u[r] + v[r]) % P for r in range(K + 1)]
    R_all = truncated_sum(exp_series(log_group(ps_all, 9, +1, K), K), K)
    G_signed = mul_series(
        exp_series(log_group(u, 5, -1, K), K),
        exp_series(log_group(v, 4, +1, K), K),
        K,
    )
    R_signed = truncated_sum(G_signed, K)
    inv2 = modinv(2)
    even, odd = [], []
    fact = 1
    for k in range(K + 1):
        if k >= 1:
            fact = fact * k % P
        even.append((R_all[k] + R_signed[k]) * inv2 % P * fact % P)
        odd.append((R_all[k] - R_signed[k]) * inv2 % P * fact % P)
    return even, odd


def brute_moments(O, E, K):
    elems = [(1, x % P) for x in O] + [(0, x % P) for x in E]
    even = [0] * (K + 1)
    odd = [0] * (K + 1)
    n = len(elems)
    for r in range(min(5, n) + 1):
        for S in combinations(range(n), r):
            s = sum(elems[i][1] for i in S) % P
            nO = sum(elems[i][0] for i in S)
            target = even if nO % 2 == 0 else odd
            pw = 1
            for k in range(K + 1):
                target[k] = (target[k] + pw) % P
                pw = pw * s % P
    return even, odd


def coefficient_matrices(K=4):
    """Return matrices M_k such that (M_k)[row parity][col O/E] is the
    coefficient of u_k / v_k in M_{k,parity} modulo lower power sums."""
    mats = []
    for k in range(1, K + 1):
        # Set all lower power sums to 0; u_k=1,v_k=0 gives O column;
        # u_k=0,v_k=1 gives E column.
        uO = [0] * (k + 1); uO[0] = 5 % P; uO[k] = 1
        v0 = [0] * (k + 1); v0[0] = 4 % P
        meO, moO = moments_from_power_sums(uO, v0, k)
        u0 = [0] * (k + 1); u0[0] = 5 % P
        vE = [0] * (k + 1); vE[0] = 4 % P; vE[k] = 1
        meE, moE = moments_from_power_sums(u0, vE, k)
        mats.append({
            'k': k,
            'even': (meO[k], meE[k]),
            'odd': (moO[k], moE[k]),
            'det': (meO[k] * moE[k] - meE[k] * moO[k]) % P,
        })
    return mats


if __name__ == '__main__':
    # Self-test against brute force on a random set of 9 residues.
    random.seed(20270102)
    vals = random.sample(range(P), 9)
    O, E = vals[:5], vals[5:]
    Ktest = 4
    u = [5 % P] + [sum(pow(a, k, P) for a in O) % P for k in range(1, Ktest + 1)]
    v = [4 % P] + [sum(pow(a, k, P) for a in E) % P for k in range(1, Ktest + 1)]
    me, mo = moments_from_power_sums(u, v, Ktest)
    be, bo = brute_moments(O, E, Ktest)
    assert me == be and mo == bo, (me, be, mo, bo)
    print("formal power-sum moments match brute force: True")

    mats = coefficient_matrices(4)
    for item in mats:
        k = item['k']
        even = item['even']
        odd = item['odd']
        print(f"k={k}: even row (u_k,v_k)={even}, odd row={odd}, det={item['det']} mod {P}")
        assert item['det'] % P != 0
    print("all determinants nonzero mod 191: True")
