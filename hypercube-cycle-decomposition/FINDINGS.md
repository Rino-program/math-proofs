# Coverage and pre-fork cycle construction notes (2027-01-02)

## 1. Exact families used in the coverage calculation

For even `n`, admissible `k` means even, `4 <= k <= 2^n`, and `k | n*2^(n-1)`.
Equivalently `k = y*2^a` with `y` an odd divisor of `n` and `a >= 1`.

Direct families implemented in `coverage_analysis.py`:

1. **Gibson-Offner**: `k = 2^i`, `2 <= i <= n`.
2. **Known `n`-cycle decomposition** (Ramras; quoted in Tapadia et al.):
   `k = n` for every even `n`.  (Tapadia et al. Theorem 1.1 itself states
   `2^m n`, `m >= 1`, `2^m <= n`; the `m = 0` case `k = n` is prior knowledge.)
3. **Tapadia-Waphare-Borse**: `k = n*2^m`, `1 <= m`, `2^m <= n`.
4. **AOT Theorem 1**: for every odd divisor `y | n`, write
   `n = x*y*2^beta` with `x` odd and `beta = v_2(n) >= 1`, write
   `y = 2^i1 + ... + 2^ij` (`j = popcount(y)`, `i1 = floor(log2 y)`), and
   take `k = y*2^(n-i1-j-q+1)` for
   `0 <= q <= n - i1 - 2*x*j` (empty if the upper bound is negative).
5. **AOT Proposition 13**: `k = n*2^m` for
   `1 <= m <= n - floor(log2 n) - popcount(n) + 1`.
6. **Product closure**: if `Q_a` and `Q_b` both decompose into `C_k`, then
   `Q_{a+b} = Q_a □ Q_b` decomposes into `C_k`.  Proof: take every copy
   `C_i x {w}` in the first factor for every vertex `w` of `Q_b`, and every
   copy `{v} x D_j` in the second factor for every vertex `v` of `Q_a`;
   these are edge-disjoint and cover all edges of the Cartesian product.
   This closure was applied to all base lengths simultaneously.
7. Optional **Martinez-Perez, arXiv:2403.03885v1** (unrefereed preprint),
   Corollaries 4 and 7 as stated there: for odd `a >= 3`, write
   `a = 2^j1 + ... + 2^jd` (`jd = 0`), and put
   `alpha_max = N - (d-1) - sum(jt)` for `Q_N` with `2a | N`; then
   `C_{a*2^alpha}` is claimed for `1 <= alpha <= alpha_max`.

The calculation is in `coverage_analysis.py`; run
`python coverage_analysis.py 30` (standard families), adding `--prefork`
and/or `--martinez`.

## 2. Coverage before the new pre-fork result

With families 1-6 (in fact `k=6` is already covered by the `k=n` family
and product closure; the `Q_6 -> C_6` certificate is kept as an independent
check, not needed for coverage):
all admissible pairs are covered for even `n <= 12`, and also for
`n = 16, 20, 24`.  In particular:

- `n = 20, k = 10` is **covered**: `Q_10 -> C_10` (known `k = n` family)
  and product closure (`10 + 10 = 20`).  The candidate in the old README
  was therefore not a gap.
- `Q_6 -> C_6` was verified independently in `q6_C6_cycles.json`
  (`find_q6_c6.py`, 0.76 s; verifier `verify_q6_c6.py`).

The **smallest uncovered pairs** from families 1-6 are:

```
(n=14, k=14336)                         [= 7 * 2^11]
(n=18, k=96, 192, 384, 768, 1536, 3072) [= 3 * 2^5 ... 3 * 2^10]
(n=22, k=2883584)                       [= 11 * 2^18]
(n=26, k=54525952)                      [= 13 * 2^22]
(n=28, k=234881024)                     [= 7 * 2^25]
(n=30, k=96, 192, 384, 768, 1280, 1536, 2560, 3072, 5120, 6144,
        12288, 24576, 49152, 98304, 196608, 393216, 786432,
        503316480, 1006632960)
                                        [3*2^5..3*2^18, 5*2^8..5*2^10,
                                         15*2^25, 15*2^26]
```

## 3. New partial result: pre-fork cycle extraction (explicitly verified only for `(14,7)`)

### Pre-fork extraction fact

In Erde's path constructor, the fork operation takes a pair of simple
edge-disjoint cycles `C, D` of equal length `M` sharing a vertex `u`
(with exclusive neighbours `v` in `C` and `w` in `D`) and replaces them by
two paths through the swapped edges at `u`.  The cycle-pair-to-path step is
a program transformation in the constructor (`two_bit.py`, `mersenne.py`,
`nonmersenne.py`).

`extract_q14_prefork_cycles.py` hooks immediately before this fork operation
and saves the original cycles `C, D`.  A dumped pair gives a `C_M`
decomposition only if the dumped objects are simple cycles and their edges
partition `E(Q_n)`; this must be checked for each extracted instance.  We
checked it directly for `(n,d)=(14,7)` below.

We also record the observed formula for the lengths of these pre-fork cycles
in the constructor:

```
M_d = d * 2^(n - ceil(log2 d))   (d odd, d >= 3)
```

which equals the maximum admissible length with odd part `d`
(`ceil(log2 d) = d.bit_length()` for odd `d >= 3`; for `d = 1` the Hamilton
decomposition gives `2^n`).  **This general family is a pattern/conditional
generalization from the constructor, not an independently verified theorem
except for `(n,d)=(14,7)`.**  In particular, claims below for `(22,...)`,
`(26,...)`, `(28,...)`, `(30,...)`, and coverage calculations with
`--prefork` are conditional on this unverified generalization.

Compared with the published upper bounds:
- AOT Theorem 1 reaches exponent `n - floor(log2 d) - popcount(d) + 1`;
  it misses the top `popcount(d) - 2` admissible powers of two.
- The pre-fork pattern would hit `n - ceil(log2 d)` for every odd `d`.

### Explicit verified certificate for the first gap

`extract_q14_prefork_cycles.py` intercepts the two cycles before the fork
in the `(n,d) = (14,7)` Mersenne branch (runtime 0.26 s) and writes
`q14_C14336_cycles.json`: 8 cycles of length `14336 = 7*2^11` covering
`Q_14`.

`verify_q14_c14336.py` independently verifies:

```
VERIFIED: Q_14 decomposed into 8 copies of C_14336; all 114688 edges covered exactly once.
```

This resolves the former **smallest** open pair `(14,14336)` explicitly by
an independent certificate.  For the other top-exponent gaps
`(22,2883584)`, `(26,54525952)`, `(28,234881024)` and `(30,1006632960)`,
the same construction is expected to work by the pattern above, but these
were **not materialized or independently verified here** and should be
regarded as conditional consequences.

### Coverage after adding the pre-fork maximum-length pattern (conditional)

Treating the `M_d` family above as available (conditional on the unverified
generalized construction), all pairs are covered for even `n <= 28`
**except `n=18`** (the six cases listed below), and the first uncovered
pairs are:

```
(n=18, k=96, 192, 384, 768, 1536, 3072)
(n=30, k=96, 192, 384, 768, 1280, 1536, 2560, 3072, 5120, 6144,
        12288, 24576, 49152, 98304, 196608, 393216, 786432,
        503316480)
```

Without the conditional pre-fork family, additional uncovered top-exponent
pairs are `(22,2883584)`, `(26,54525952)`, `(28,234881024)` and
`(30,1006632960)` (see `coverage_analysis.py` without `--prefork`).

## 4. Effect of the Martinez-Perez preprint (unrefereed)

If one accepts Corollaries 4 and 7 of arXiv:2403.03885v1 as stated, then
the six `n=18` gaps and all listed `n=30` gaps except `15*2^25` are covered.
The only uncovered pair for even `n <= 40` in that combined calculation is

```
(n=30, k=503316480 = 15 * 2^25).
```

This is the second-largest admissible length for odd part `15` in `Q_30`.
No explicit verification of the Martinez construction was attempted.

## 5. Failed/speculative routes and obstructions

- **Cutting maximal cycles into shorter cycles** fails: a simple cycle has
  no chord edges of its own; cutting gives paths, not cycles.  No general
  way to re-close the segments using the remaining hypercube edges was
  found.
- **Simple product closure** cannot address the `n=18` gaps
  `k = 3*2^a` (`a >= 5`) or `(30,15*2^25)`: the smaller even dimensions whose
  odd part is divisible by `3` are `6` and `12` (not only `6`).  The only
  split of `18` using them is `6+12`, but `Q_6` has maximum cycle length
  `2^6 = 64 < 96 <= 3*2^a`, so `Q_6` cannot supply a `C_k` piece for
  `a >= 5`; hence the simple product closure via `Q_6 □ Q_12` fails.  For
  odd part `15`, no smaller even dimension has `15` dividing its edge count,
  since 30 is the first even multiple of 15.  This makes these gaps genuinely
  small-dimension problems.
- **Improving AOT Theorem 1 by one q-step** for `Q_14`: the inductive proof
  would require a `C_96` decomposition of `Q_6`, impossible because
  `96 > 2^6`; the obstruction is just the induction's factor size, and the
  pre-fork construction bypasses it.
- **Torus no-increase test (exploratory, not a certificate)**: an earlier
  exploratory run found a `C_8`-decomposition of `C_8 □ C_4` via CP-SAT
  (~0.2 s), and a `C_12 □ C_4` run returned UNKNOWN after a timeout in one
  ad-hoc version of the script.  `torus_cxcl_test.py` is a small companion
  script (CLI takes `k,l` with fixed `tl=3.0` and no enumeration limit); the
  exact earlier timeout settings/time were not recorded.  These tests are not
  used as proofs.  A general torus lemma could potentially transfer cycles
  between unequal factors, but no clean statement or splittability/matching
  count condition was established.
- No parity/direction/degree obstruction or counterexample was found for
  any remaining gap; all satisfy the necessary divisibility conditions.

## 6. Feasibility of further computation (given the current CPU load)

- `Q_14 -> C_14336`: already done, 0.26 s generation + fast verification.
- `Q_22 -> C_2883584`: same pre-fork extraction would produce 16 cycles and
  46,137,344 edges; feasible later by streaming/generation with a bitset
  (the analogous full `d=11` constructor check took about 4 minutes and
  used ~6 MB for edge bits; JSON materialization would be ~hundreds MB).
- `Q_18 -> C_96`: 24,576 cycles and 2,359,296 edges; direct SAT/CP-SAT is
  not feasible.  Either use the Martinez-Perez template or seek a
  quotient/group-symmetric construction / multi-fork splitting of the
  pre-fork `C_196608` cycles.
- `(30, 15*2^25)`: `Q_30` has 16,106,127,360 edges and 32 cycles; explicit
  enumeration is impossible.  A symbolic modification of the Mersenne
  `d=15` fold/fork construction (or a general product/torus theorem) is
  needed.

## Files written

- `hypercube-cycle-decomposition/coverage_analysis.py`
- `hypercube-cycle-decomposition/find_q6_c6.py`
- `hypercube-cycle-decomposition/verify_q6_c6.py`
- `hypercube-cycle-decomposition/q6_C6_cycles.json`
- `hypercube-cycle-decomposition/extract_q14_prefork_cycles.py`
- `hypercube-cycle-decomposition/verify_q14_c14336.py`
- `hypercube-cycle-decomposition/q14_C14336_cycles.json`
- `hypercube-cycle-decomposition/torus_cxcl_test.py`
- `hypercube-cycle-decomposition/FINDINGS.md`
