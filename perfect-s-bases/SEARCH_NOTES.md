# Perfect restricted s-bases in cyclic groups: exact search notes

> **Update (2027-01-02, later same day):** This file is a historical search note from before the searches/obstructions were completed.  Sections below such as "Remaining listed cyclic cases" and "Estimated feasibility (not run)" are **superseded historical snapshots**.  All listed cyclic cases were subsequently settled as NO basis: `Z_219`, `Z_247`, `Z_466`, `Z_382` (Q7) and `Z_386`, `Z_232`, `Z_176`, `Z_299` (Q11).  See `RESULT_CYCLIC.md` and `Z382_OBSTRUCTION.md` for final results and proofs.

## Definition and normalization

`A ⊆ Z_n`, `|A| = m`, is a perfect restricted `s`-basis iff the
`n = Σ_{h=0}^s C(m,h)` subset sums of size `≤ s` are all distinct mod `n`
(they then cover `Z_n`).

Every such `A` generates `Z_n`, so it contains a unit.  Multiplying by the
inverse of that unit is an automorphism of `Z_n`; therefore we may assume
`1 ∈ A`.  The search then generates the remaining elements in increasing
order.  `0` cannot be in `A` because `0` is already the empty sum.

## Implemented files

- `cyclic_search.cpp` — optimized C++17 backtracking search with bitsets,
  symmetry reduction, congruence pruning, residue quotas, and pair-graph
  clique pruning.  Compile:
  `g++ -O3 -std=c++17 cyclic_search.cpp -o cyclic_search.exe`.
- `verify_basis.py` — independent Python verifier for any claimed basis.
- `mod_dist_check.cpp` — independent finite check of the necessary local
  condition modulo a prime `p | n` (enumerates residue-count vectors).

## Search method

### Incremental subset sums

At depth `k`, the state stores bitsets `B_h` (`0 ≤ h ≤ s`) of sums of
`h`-element subsets of the chosen partial set, and their unions
`O = B_0 ∪ ... ∪ B_s`, `U = B_0 ∪ ... ∪ B_{s-1}`,
`V = B_0 ∪ ... ∪ B_{s-2}`.
Adding `x` is valid iff `x + U` is disjoint from `O`; equivalently
`rot_right(O, x)` has empty intersection with `U`.
On success the layers are updated in `s` cyclic bitset rotations.
Because every element is chosen in increasing order, only elements larger
than the last one are considered.

### Necessary constraints and pruning

1. **Linear sum congruence.**
   `T * Σ_{a∈A} a ≡ n(n-1)/2 (mod n)`,
   where `T = Σ_{j=0}^{s-1} C(m-1,j)`.
   If `gcd(T,n)` does not divide `n(n-1)/2`, there is no basis.
   Otherwise the final sum of `A` is fixed modulo `M = n / gcd(T,n)`.
   This is checked by interval feasibility at every node and forces the
   last element when `M` is large.

2. **Exact parity count (even `n`).**
   The number of odd subset sums equals `n/2`, and for a set with `o` odd
   elements it depends only on `o,m,s`.  If no `o` gives `n/2`, there is no
   basis; otherwise the allowed values of `o` are tracked and pruned
   dynamically.

3. **Exact singleton candidate list.**
   At a node the candidate list `L` contains *all* `x > last` such that
   adding `x` alone is valid.  Every element of any completion must lie in
   `L`, so `|L| ≥ remaining` is required, and children are built only from
   `L` (this is exact, not heuristic).

4. **Pair compatibility theorem / clique pruning.**
   Let `A_k` be a valid partial set, `x,y ∈ L` distinct, and `O,U,V` be as
   above.  Then `A_k ∪ {x,y}` is valid iff
   - `(x-y) mod n ∉ U-U` (the single-new translates `x+U` and `y+U`
     are disjoint), and
   - `(x+y) mod n ∉ O-V` (subsets containing both `x,y` avoid old sums).
   Proof: subsets containing both new elements are `{x,y} ∪ T` with
   `sum(T) ∈ V`; collisions with old subsets give the second condition.
   Collisions between `x+U` and `y+U` give the first.  Collisions with
   subsets containing exactly one of `x,y` are already excluded by
   `x,y ∈ L`.
   Thus the remaining `r` elements must form an `r`-clique in this graph.
   For `|L| ≤ 128` the graph is built explicitly and a bitset Tomita
   coloring clique test (`r`-clique existence) prunes the node; children
   are extracted directly from the adjacency rows \((O(1)\) per edge
   test using precomputed difference sets `D=U-U`, `F=O-V`)\).

5. **Residue quotas modulo a prime `p | n` (optional).**
   The local condition
   `Σ_{h=0}^s e_h(x^{a_i}) ≡ (n/p)(1+x+...+x^{p-1}) (mod p, x^p-1)`
   depends only on the counts `c_r = #{a∈A : a≡r mod p}`.
   `mod_dist_check.cpp` enumerates all count vectors.  Useful cases:
   - `Z_299, s=3, m=12, p=13`: only one count vector survives,
     `c_0=0`, `c_r=1` for `r=1..12`.
   - `Z_176, s=3, m=10, p=11`: only one vector survives,
     `c_0=0`, `c_r=1` for `r=1..10`.
   - `Z_299 p=23` was not run (548M compositions).
   The solver accepts `--quota-prime P --quota-counts c0,...,c_{P-1}` and
   enforces the quota both when filtering candidates and by checking that
   enough candidates remain in every residue class.

## Immediate obstructions found for listed cases

| case | obstruction |
|---|---|
| `Z_219, s=5, m=8` | linear gives `S≡0 mod 73`; mod 3 quadratic moment: `99Σa² + 42·2Σ_{i<j}a_i a_j ≡ Σr²` has LHS divisible by 3, RHS `Σ_{r=0}^{2} r² = 5 ≡ 2 (mod 3)`. Also `mod_dist_check 219 5 8 3` has 0/45 valid count vectors. |
| `Z_247, s=6, m=8` | `mod_dist_check 247 6 8 13` enumerates all 125,970 count vectors mod 13: none satisfy the local condition. |
| `Z_386, s=4, m=10` | `T=130`, `gcd(T,386)=2`, `n(n-1)/2` is odd: linear obstruction. (Exact parity count also has no solution.) |
| `Z_466, s=6, m=9` | exact parity count: for every `o=0..9`, the number of odd subset sums is in `{219,231,232,235,240}`, never `n/2=233`: parity obstruction. |
| `Z_232, s=3, m=11` | `T=56`, `gcd(56,232)=8`, `n(n-1)/2 ≡ 4 (mod 8)`: linear obstruction. |

Remaining listed cyclic cases: `Z_382`, `Z_299`, `Z_176`.

## Smoke tests actually run (under a few seconds total)

Compiled with `g++ -O3 -std=c++17`.

| n,s,m | result | time / nodes |
|---|---|---|
| 15,3,4 | `A = 1 2 4 8` (verified by `verify_basis.py`) | 0.0001 s, 3 nodes |
| 26,3,5 | no basis | 0.0001 s, 42 nodes |
| 4,2,2 | `A = 1 2` | 0.0001 s |
| 7,2,3 | `A = 1 2 4` | 0.0001 s |
| 11,2,4 | no basis | 0.0001 s |
| 63,5,6 | `A = 1 2 4 8 16 32` | 0.0001 s, 5 nodes |
| 64,3,7 | no basis | 0.0091 s, 4515 nodes |
| 386,4,10 | linear obstruction | 0.001 s, 0 nodes |
| 232,3,11 | linear obstruction | 0.0008 s, 0 nodes |
| 466,6,9 | parity obstruction | 0.0003 s, 0 nodes |

## Estimated feasibility of the remaining cases (not run)

The current CPU was shared with another computation, so no undecided target
search was started.

- **`Z_299, s=3, m=12`**: with the unique mod-13 quota, partial sets already
  use distinct nonzero residues mod 13; the remaining quota availability check
  prunes most depth-5 nodes before they are expanded.  Estimated feasible in
  minutes (roughly `10^6` depth-4 nodes, much fewer surviving depth-5 nodes
  than the ~`10^7–10^8` without the quota).  Command:
  `cyclic_search.exe --n 299 --s 3 --m 12 --quota-prime 13 --quota-counts 0,1,1,1,1,1,1,1,1,1,1,1,1`
- **`Z_176, s=3, m=10`**: unique mod-11 nonzero quota, plus automatic exact
  odd count `o ∈ {3,8}`.  Estimated seconds to a few minutes (~`10^5–10^6`
  depth-4 nodes).  Command:
  `cyclic_search.exe --n 176 --s 3 --m 10 --quota-prime 11 --quota-counts 0,1,1,1,1,1,1,1,1,1,1`
- **`Z_382, s=5, m=9`**: exact parity forces `o=5` (the solver tracks this;
  passing `--quota-prime 2 --quota-counts 4,5` additionally filters candidate
  counts).  This is still the hard case: about `6·10^6` valid depth-4 sets
  containing `1`, candidate lists of size ~40–60, and the pair graph is dense;
  most depth-4 nodes will spawn many valid depth-5 sets (hundreds of millions
  without a further structural cut).  The current implementation is expected
  to take many hours to days here; a further break (mod-191 structure,
  stronger higher-order constraints, or a dedicated SAT/exact-cover model)
  is recommended.
- **`Z_219, Z_247, Z_386, Z_466, Z_232`**: already excluded by the cheap
  arithmetic/parity/local checks above; no search is needed.
