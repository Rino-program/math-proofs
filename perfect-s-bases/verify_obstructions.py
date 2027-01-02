"""Independent checks of cheap obstructions for undecided perfect restricted s-bases.

All computations use Python integers only and do not share code with cyclic_search.cpp
or mod_dist_check.cpp.
"""
from math import comb, gcd

def check_size(n, s, m):
    assert sum(comb(m, h) for h in range(s + 1)) == n, (n, s, m)

def linear_obstruction(n, s, m):
    T = sum(comb(m - 1, j) for j in range(s))
    R = n * (n - 1) // 2
    g = gcd(T, n)
    return T, g, R, (R % g != 0)

def odd_subset_count(m, s, o):
    # number of subsets of size <= s whose sum is odd, with o odd elements
    e = m - o
    tot = 0
    for h in range(s + 1):
        for i in range(max(0, h - e), min(h, o) + 1):
            if i & 1:
                tot += comb(o, i) * comb(e, h - i)
    return tot

def main():
    print("Linear congruence obstructions:")
    for n, s, m in [(386, 4, 10), (232, 3, 11)]:
        check_size(n, s, m)
        T, g, R, bad = linear_obstruction(n, s, m)
        print(f"  Z_{n} s={s} m={m}: T={T}, gcd(T,n)={g}, n(n-1)/2={R}, ratio={R//g}, divisible={R%g==0} => obstruction={bad}")
        assert bad
    print("Parity-count obstruction Z_466 s=6 m=9:")
    check_size(466, 6, 9)
    vals = {o: odd_subset_count(9, 6, o) for o in range(10)}
    print("  counts by odd-element number o:", vals, " target n/2=233")
    assert 233 not in vals.values()
    print("Quadratic moment mod 3 for Z_219 s=5 m=8:")
    check_size(219, 5, 8)
    # Sum over all subsets size<=5 of (sum A)^2 mod 3.
    # Each square term appears T=sum_{j=0}^{4} C(7,j)=99 times.
    # Each cross term a_i a_j appears 2*sum_{j=0}^{3} C(6,j)=2*42 times.
    T2 = sum(comb(7, j) for j in range(5))
    T11 = sum(comb(6, j) for j in range(4))
    # RHS: sum_{r=0}^{218} r^2 mod 3 = 73*(0+1+4) mod 3
    rhs = sum((r * r) % 3 for r in range(219)) % 3
    print(f"  coefficient of a_i^2 = {T2} mod3={T2%3}; coefficient of 2a_i a_j factor: cross mult = {T11} mod3={T11%3}")
    print(f"  LHS mod3 = 0; RHS = sum r^2 mod3 = {rhs}")
    assert T2 % 3 == 0 and T11 % 3 == 0 and rhs != 0
    print("All independent obstruction checks passed.")

if __name__ == "__main__":
    main()
