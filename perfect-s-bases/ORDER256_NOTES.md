# Q10 at order 256 (s=4, m=9): historical search notes

> **Historical note.** The question at order 256 is fully settled in
> [`ORDER256_Q10_COMPLETE.md`](ORDER256_Q10_COMPLETE.md): only `Z_2^8` and
> `Z_4 x Z_2^6` admit a perfect restricted 4-basis of size 9, and the other
> 20 abelian groups are excluded by quotient-multiset and projection-mask
> obstructions.  The text below records the earlier preparatory search setup
> and cheap necessary conditions; statements from that stage such as
> "undecided" or "not run" are superseded by the complete proof.

## Setup

A perfect restricted 4-basis has size `m = 9` and
`sum_{h=0}^4 C(9,h) = 256`.  Abelian groups of order `2^8` correspond to
the 22 partitions of 8.

Known positive examples (verified independently by
`verify_group_basis.py`):

- `Z_2^8`: `A = [1,2,4,8,16,32,64,128,255]`.
- `Z_4 x Z_2^6`: `A = [1,2,5,9,17,33,65,129,255]`.

## Cheap necessary conditions (historical preparation)

1. **Linear sum congruence.**  Summing all restricted subset sums gives
   `T * sum(A) = sum(G)` with `T = sum_{j=0}^3 C(8,j) = 93`.  Since 93 is
   odd and `G` is a 2-group, multiplication by 93 is bijective; there is no
   linear obstruction (`sum(A)=0` for noncyclic groups, `sum(A)=128` for
   `Z_256`).
2. **Order-2 characters / parity.**  For every nontrivial `lambda: G -> Z_2`,
   the number of `a in A` with `lambda(a)=1` must make the number of odd
   restricted subset sums equal 128.  The allowed counts are automatic for
   `(m,s)=(9,4)`.
3. **Character cover and local quotient tests.**  All 22 groups admit an
   8-element character cover; small cyclic-quotient and quotient-group
   multiset tests do not exclude the remaining groups.

These cheap checks alone left all 20 groups other than the two known
examples undecided; the exclusion of those 20 groups is proved in
[`ORDER256_Q10_COMPLETE.md`](ORDER256_Q10_COMPLETE.md) using quotient
multiset obstructions (18 groups) and projection-mask obstructions (the
remaining two: `Z_4^2 x Z_2^4`, `Z_8 x Z_2^5`).

## Files

- `order256_obstructions.py`: enumerates the 22 groups, checks the cheap
  necessary conditions, verifies the two known bases, and finds character
  covers.
- `abelian_search.cpp`: general exact search code for finite abelian
  2-groups used during preparation (not used for the final obstruction
  proofs).
- `order256_quotient_obstruction.cpp`,
  `order256_projection_obstruction.cpp`: verifiers for the final complete
  classification.
