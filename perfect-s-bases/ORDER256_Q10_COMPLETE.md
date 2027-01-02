# Q10 completed at order 256: the only groups are Z_2^8 and Z_4 x Z_2^6

Status date: 2027-01-02.  New result (computational proof, all finite checks
exhaustive): among the 22 abelian groups of order 256, the only ones admitting
a perfect restricted 4-basis of size 9 are the two known families

* `Z_2^8`, e.g. `{1,2,4,8,16,32,64,128,255}` (mixed-radix coordinates), and
* `Z_4 x Z_2^6`, e.g. `{1,2,5,9,17,33,65,129,255}`.

Thus the answer to Q10 for `s = 4` is **no other group**.  (The two bases are
still verified by the existing `verify_group_basis.py` and
`order256_obstructions.py`.)

## 1. Classification table (all 22 groups)

| partition | group | status | obstruction / certificate |
|---|---|---|---|
| 8 | `Z_256` | NO | quotient `Z_64` has no 9-multiset |
| 7+1 | `Z_128 x Z_2` | NO | quotient `Z_64` |
| 6+2 | `Z_64 x Z_4` | NO | quotient `Z_64` |
| 6+1+1 | `Z_64 x Z_2^2` | NO | quotient `Z_64` |
| 5+3 | `Z_32 x Z_8` | NO | quotient `Z_32 x Z_2` |
| 5+2+1 | `Z_32 x Z_4 x Z_2` | NO | quotient `Z_32 x Z_2` |
| 5+1+1+1 | `Z_32 x Z_2^3` | NO | quotient `Z_32 x Z_2` |
| 4+4 | `Z_16 x Z_16` | NO | quotient `Z_16 x Z_4` |
| 4+3+1 | `Z_16 x Z_8 x Z_2` | NO | quotient `Z_16 x Z_4` |
| 4+2+2 | `Z_16 x Z_4^2` | NO | quotient `Z_16 x Z_4` |
| 4+2+1+1 | `Z_16 x Z_4 x Z_2^2` | NO | quotient `Z_16 x Z_4` |
| 4+1^4 | `Z_16 x Z_2^4` | NO | quotient `Z_16 x Z_2^3` |
| 3+3+2 | `Z_8^2 x Z_4` | NO | quotient `Z_8 x Z_8` |
| 3+3+1+1 | `Z_8^2 x Z_2^2` | NO | quotient `Z_8 x Z_8` |
| 3+2+2+1 | `Z_8 x Z_4^2 x Z_2` | NO | quotient `Z_8 x Z_4 x Z_2^2` |
| 3+2+1^3 | `Z_8 x Z_4 x Z_2^3` | NO | quotient `Z_8 x Z_4 x Z_2^2` |
| 3+1^5 | `Z_8 x Z_2^5` | NO | Z_8 and Z_8 x Z_2 projection-mask obstruction (Section 4) |
| 2+2+2+2 | `Z_4^4` | NO | quotient `Z_4^3 x Z_2` |
| 2+2+2+1+1 | `Z_4^3 x Z_2^2` | NO | quotient `Z_4^3 x Z_2` |
| 2+2+1^4 | `Z_4^2 x Z_2^4` | NO | Z_4 projection-mask obstruction (Section 4) |
| 2+1^6 | `Z_4 x Z_2^6` | **YES** | known basis verified |
| 1^8 | `Z_2^8` | **YES** | known basis verified |

So all 20 previously undecided groups are now ruled out; no exhaustive
backtracking search of the original kind was needed for the last ones.

## 2. Quotient multiset relaxation

Let `A` be a perfect restricted 4-basis of size 9 in `G` (`|G| = 256`) and let
`pi: G -> H` be a surjective homomorphism.  Then the image multiset `pi(A)`
(9 elements with multiplicity) has the property that its restricted subset
sums of sizes `0,...,4` cover every element of `H` exactly `256/|H|` times.
This is immediate by pushing forward the bijection between restricted subsets
of `A` and elements of `G`.

The following 9-multiset nonexistence statements were proved by exhaustive
finite enumeration:

| `H` | target `256/|H|` | solutions |
|---|---:|---:|
| `Z_64` | 4 | 0 |
| `Z_32 x Z_2` | 4 | 0 |
| `Z_16 x Z_4` | 4 | 0 |
| `Z_8 x Z_8` | 4 | 0 |
| `Z_16 x Z_2^3` | 2 | 0 |
| `Z_8 x Z_4 x Z_2^2` | 2 | 0 |
| `Z_4^3 x Z_2` | 2 | 0 |

These exclude the 18 groups marked in the table above (quotient types listed
there are direct factor projections/quotients).

### Enumeration method and completeness

`order256_quotient_obstruction.cpp` performs:

1. Direct enumeration of all nondecreasing 9-tuples in the three order-16
   groups `Z_16`, `Z_8 x Z_2`, `Z_4 x Z_4`, checking the exact restricted
   coverage condition.  Unique valid multisets:
   `Z_16: 88`, `Z_8 x Z_2: 424`, `Z_4 x Z_4: 996`.
2. Exhaustive lifting along explicit index-2 quotient maps: for every solution
   in the quotient of order `2^k` and every one of the `2^9 = 512` choices of
   kernel lifts, form the sorted multiset in the group of order `2^{k+1}`,
   deduplicate, and test exact coverage.  Every solution at the larger group
   projects to an enumerated solution at the smaller group, so this is
   exhaustive.
3. Resulting intermediate solution counts:
   `Z_32: 64`, `Z_16 x Z_2: 416`, `Z_8 x Z_4: 1472`,
   `Z_16 x Z_2^2: 1024`, `Z_8 x Z_4 x Z_2: 4864`,
   `Z_4^2 x Z_2: 13104`, `Z_4^3: 16128`.
4. Final zero checks (number of distinct lifted multisets checked):
   `Z_64` (32768), `Z_32 x Z_2` (32768), `Z_16 x Z_4` (212992),
   `Z_8 x Z_8` (753664), `Z_16 x Z_2^3` (524288),
   `Z_8 x Z_4 x Z_2^2` (2490368), `Z_4^3 x Z_2` (8257536).

All assertions pass (`ALL QUOTIENT OBSTRUCTIONS VERIFIED`).

## 3. Preparation for the projection-mask obstruction

The two remaining groups have exponent/rank combinations not killed by any
quotient multiset relaxation:

* `G = Z_4^2 x Z_2^4`,
* `D = Z_8 x Z_2^5`.

For these we use simultaneously all surjective homomorphisms to `Z_4`, or to
`Z_8` and `Z_8 x Z_2`.  Write an element of `G` or `D` as `(x_i, y_i)`, where
`x_i` lies in the abelian `Z_4^2` / `Z_8` part and `y_i` in the elementary
abelian `Z_2^k` part, `i = 1,...,9`.

For fixed projected elements `x_1,...,x_9`, the masks
`w(b) = (b . y_i)_{i=1}^9` as `b` ranges over the dual of the `Z_2^k` factor
form a linear subspace `W <= F_2^9` of dimension `dim W <= k`.  Since `A`
generates `G`, its image in `G/2G` generates, which forces `dim W = k` and the
parity vector(s) of the `Z_4`/`Z_8` coordinates to be independent modulo `W`.
This is the key finite reduction: instead of 9 elements of a 256-element group
we enumerate subspaces of `F_2^9`.

For any allowed template `X` (a 9-multiset in the `Z_4^2` or `Z_8` quotient),
and any mask `w in F_2^9`, adding the `2`-part of a homomorphism amounts to
flipping a residue by `+2` (for `Z_4`) or `+4` (for `Z_8`) at the positions
where `w_i = 1`.  Thus we define the set `S(X)` of masks for which this flip
again gives an allowed template.  Every homomorphism must map to an allowed
template, so `W` must be a subspace of the intersection of these mask sets over
all relevant coefficient vectors.  Enumerating all subspaces of the prescribed
dimension is a tiny finite calculation (`F_2^9` has only a few thousand
relevant subspaces per template).

## 4. Eliminating `G = Z_4^2 x Z_2^4` and `D = Z_8 x Z_2^5`

`order256_projection_obstruction.cpp` generates the needed template sets
directly (`Z_4`: 14, `Z_8`: 41, `Z_4^2`: 996, `Z_8 x Z_2`: 424) and runs:

### `G = Z_4^2 x Z_2^4`

The projection to `Z_4^2` (kernel `Z_2^4`) must be one of the 996 templates
`X`.  The masks `W` from the `Z_2^4` coordinates must be a 4-dimensional
subspace of `S(X) = intersection` over the 12 surjective coefficient pairs
`(a0,a1) in Z_4^2` with at least one odd, of the masks for which
`a0 x0 + a1 x1 + 2 w` gives one of the 14 `Z_4` templates.  Additionally,
`p0`, `p1`, `p0+p1` (the two coordinate parity vectors) must avoid `W`, and
positions having the same `Z_4^2` projection must be separated by `W`
(distinct group elements).  Exhaustive search over all 996 templates finds
**no** valid 4-dimensional subspace.

### `D = Z_8 x Z_2^5`

The projection to `Z_8` must be one of the 41 templates `T`.  `S(T)` is the
set of masks `w` such that flipping `+4` at `w` gives a `Z_8` template.
The masks `W` from the `Z_2^5` coordinates must be a 5-dimensional subspace
of `S(T)` avoiding the parity vector `p` and separating equal positions.
Moreover for every surjective hom to `Z_8 x Z_2`, written
`(u x + 4 w(y), c (x mod 2) + w0(y))` with `u in {1,3,5,7}`, `c in {0,1}`,
`w, w0 in W`, the resulting 9-multiset in `Z_8 x Z_2` must be one of the 424
templates.  The verifier restricts to `w0 != 0`: this includes all
surjective homs to `Z_8 x Z_2` in the parametrization (`c=0,w0=0` has image
in `Z_8`, and `c=1,w0=0` satisfies `second = first mod 2`, so neither is
surjective onto `Z_8 x Z_2`).  Exhaustive search over all 41 templates finds
**no** valid 5-dimensional subspace.

Thus both remaining groups are impossible.

Observed output of the two verifiers (single process, a few seconds each after
compilation):

```
templates: Z4=14 Z8=41 Z4^2=996 Z8xZ2=424
G=Z4^2xZ2^4: checked 996 Z4^2 templates, no valid 4-dim mask subspace
D=Z8xZ2^5: checked 41 Z8 templates, no valid 5-dim mask subspace
ALL PROJECTION OBSTRUCTIONS VERIFIED
```

```
order16 unique multisets: Z16=88 Z8xZ2=424 Z4xZ4=996
...
NO-CHECK H=Z64: solutions=0 (checked 32768)
NO-CHECK H=Z32xZ2: solutions=0 (checked 32768)
NO-CHECK H=Z16xZ4: solutions=0 (checked 212992)
NO-CHECK H=Z8xZ8: solutions=0 (checked 753664)
NO-CHECK H=Z16xZ2^3: solutions=0 (checked 524288)
NO-CHECK H=Z8xZ4xZ2^2: solutions=0 (checked 2490368)
NO-CHECK H=Z4^3xZ2: solutions=0 (checked 8257536)
ALL QUOTIENT OBSTRUCTIONS VERIFIED
```

## 5. Reproduce

From `perfect-s-bases/`:

```powershell
g++ -O3 -std=c++17 order256_quotient_obstruction.cpp -o order256_quotient_obstruction.exe
.\order256_quotient_obstruction.exe

g++ -O3 -std=c++17 order256_projection_obstruction.cpp -o order256_projection_obstruction.exe
.\order256_projection_obstruction.exe

python order256_obstructions.py
python verify_group_basis.py --group 4,2,2,2,2,2,2 --s 4 --m 9 --A 1,2,5,9,17,33,65,129,255
python verify_group_basis.py --group 2,2,2,2,2,2,2,2 --s 4 --m 9 --A 1,2,4,8,16,32,64,128,255
```

## 6. Limits and relation to the paper

* The proof is a finite exhaustive computation; both verifier programs are
  self-contained and check every multisets' restricted subset sums directly.
  It has not been formalized in Lean.
* In particular this settles the `s = 4` instance of Q10 (order 256): no new
  positive groups beyond the two known families.
* General Q10 (all `s`, order `2^{2s}`) and Q7 remain open.  The quotient
  multiset and projection-mask obstructions are candidates for generalizing
  to higher `s` (orders `2^{2s}`), and for narrowing Q7 finite cases.
