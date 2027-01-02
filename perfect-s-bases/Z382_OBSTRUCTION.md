# Obstruction for Z_382, s=5, m=9 (Q7, arXiv:2211.13675)

Status date: 2027-01-02.  New result: **`Z_382` has no perfect restricted
5-basis of size 9**.  This settles the last undecided cyclic case in the
previously listed Q7 cases (`SEARCH_NOTES.md` / `RESULT_CYCLIC.md`).

## Claim

Let `n = 382 = 2 * 191`, `s = 5`, `m = 9`
(`sum_{h=0}^5 C(9,h) = 382`).  There is no subset `A ⊆ Z_382`, `|A| = 9`,
whose restricted subset sums of size `≤ 5` are all distinct modulo 382.

## Proof

### 1. Parity split

Exact parity count for `n` even: the number of odd restricted subset sums
must be `n/2 = 191`.  If `o` elements of `A` are odd, the odd subset sums
occur with sizes determined only by `o`; direct count gives:

| `o` | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| odd subset sums | 0 | 163 | 198 | 193 | 188 | **191** | 194 | 189 | 184 | 219 |

Thus necessarily `o = 5`: write `A = O ⊔ E` with `|O| = 5` odd elements and
`|E| = 4` even elements (as residues mod 382).

The parity of a restricted subset sum agrees with the parity of the number
of selected odd elements (`|S ∩ O| mod 2`).  Since all 382 restricted sums
are distinct and cover `Z_382`, the `191` subsets `S` with `|S ∩ O|` even
have the `191` even residues as their sums, and the `191` subsets with
`|S ∩ O|` odd have the `191` odd residues as their sums.

Now reduce modulo `p = 191`.  On even residues (respectively odd residues)
of `Z_382`, reduction mod 191 is a bijection onto `F_191 = F_p` because
multiplication by 2 is invertible mod `p`.  Therefore for each parity class
`C ∈ {0,1}` (where `C` records `|S ∩ O| mod 2`):

```
{ sum_{a in S} a mod p : S ⊆ A, |S| ≤ 5, parity(S) = C } = F_p
```

with every element occurring exactly once.

### 2. Moment equations modulo p

Consequently, for every `k ≥ 0` and each `C ∈ {0,1}`,

```
M_{k,C} := sum_{S in C, |S|<=5} (sum_{a in S} a)^k
        ≡ sum_{x in F_p} x^k  (mod p).
```

For `1 ≤ k ≤ p - 2` the right-hand side is `0 mod p` (including `k = 1,2,3,4`).

In `F_p`, put
`u_j = sum_{o in O} o^j`, `v_j = sum_{e in E} e^j`.
Since `M_{k,C}` is a symmetric homogeneous polynomial of degree `k` in the
9 elements, it is a polynomial in the power sums `u_j, v_j` (Newton
identities; all denominators up to `k!` are invertible mod `p` for `k ≤ 4`).
Modulo the ideal `(u_1,...,u_{k-1}, v_1,...,v_{k-1})`, only the linear terms
in `(u_k, v_k)` survive:

```
M_{k,0} ≡ A_{O,0}(k) u_k + A_{E,0}(k) v_k,
M_{k,1} ≡ A_{O,1}(k) u_k + A_{E,1}(k) v_k   (mod p).
```

By induction on `k = 1,2,3,4`, if the lower power sums vanish then the two
equations `M_{k,0} = M_{k,1} = 0` are a homogeneous 2×2 linear system in
`(u_k, v_k)`.

### 3. Coefficient matrices and invertibility

For a group type `G ∈ {O,E}` and parity class `C`, let
`N_{G,C}(r)` be the number of subsets `S` of `A` with `|S| ≤ 5`,
`parity(S) = C`, containing a fixed `r`-subset of `G`.
Direct counting gives:

| group/parity | `N(1)` | `N(2)` | `N(3)` | `N(4)` |
|---|---:|---:|---:|---:|
| `O`, even | 80 | 30 | 10 | 5 |
| `O`, odd  | 83 | 34 | 12 | 1 |
| `E`, even | 83 | 34 | 12 | 1 |
| `E`, odd  | 80 | 30 | 10 | 5 |

Expanding the monomial symmetric functions in power sums and discarding
terms involving lower power sums gives, for a group with support counts
`N(1),...,N(k)`:

```
k=1:  A = N(1)
k=2:  A = N(1) - N(2)
k=3:  A = N(1) - 3 N(2) + 2 N(3)
k=4:  A = N(1) - 7 N(2) + 12 N(3) - 6 N(4).
```

(The coefficients were verified independently by a formal generating-function
computation in `z382_moment_analysis.py`.)

Applying these formulas yields the coefficient matrices
`[[A_O^even, A_E^even], [A_O^odd, A_E^odd]]` modulo `p = 191`:

| `k` | even row `(u_k, v_k)` | odd row `(u_k, v_k)` | determinant mod 191 |
|---:|---|---|---:|
| 1 | `(80, 83)` | `(83, 80)` | 84 |
| 2 | `(50, 49)` | `(49, 50)` | 99 |
| 3 | `(10, 5)` | `(5, 10)` | 75 |
| 4 | `(151, 174)` | `(174, 151)` | 165 |

All determinants are nonzero modulo the prime 191.  Therefore, inductively:

```
u_1 = v_1 = u_2 = v_2 = u_3 = v_3 = u_4 = v_4 = 0  in F_191.
```

### 4. Contradiction from the four even elements

The four elements of `E` have power sums `v_1 = v_2 = v_3 = v_4 = 0` in
`F_191`.  Newton's identities (divisions by 1,2,3,4 are valid mod 191) give
that all elementary symmetric polynomials `e_1, e_2, e_3, e_4` of `E` vanish
in `F_191`.  Hence

```
prod_{e in E} (X - e) = X^4  in F_191[X],
```

so every element of `E` is `0 mod 191` (as an element of `F_191`).

Residues modulo 382 congruent to `0 mod 191` are only `0` and `191`.  Of
these, `0` is even and `191` is odd.  Since every element of `E` is even,
every element of `E` would have to be `0 mod 382`.  But `A` is a set of 9
distinct elements and `0 ∉ A` (the empty sum already represents 0).
Contradiction.  Hence no such basis exists.

## Independent verification scripts

- `verify_z382_obstruction.py` — self-contained combinatorial certificate:
  parity count, support counts `N`, coefficient matrices, nonzero
  determinants, and cross-check against the formal power-sum method.
- `z382_moment_analysis.py` — independent formal-power-series calculation
  from power sums, including a brute-force self-test on random actual sets.

Run (both are tiny, `< 0.1 s`):

```powershell
python verify_z382_obstruction.py
python z382_moment_analysis.py
```

Observed outputs match the tables above; all assertions pass.

## Relation to earlier notes and limitations

- Earlier `SEARCH_NOTES.md` only noted that parity forces `o=5` and that no
  cheap prime quota from small primes was found; it estimated a long search
  for `Z_382`.  The parity-split moment argument eliminates the case without
  search.
- This proves the negative answer for `Z_382` (Q7).  It does not settle Q7
  for other groups, Q10, or general infinite families; the same method may
  give a reusable parity-split moment test for other even-order groups.
- The obstruction uses only necessary conditions; no exhaustive search or
  SAT computation was run.
