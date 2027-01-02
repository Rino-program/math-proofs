# Hamilton decomposition of `Q_n` (even `n >= 2`)

Implemented in `hamilton.py`, verified in `test_hamilton.py`.

## Construction

The construction is the inductive `C_4`-product construction used in the Lean
reference (`EvenHamilton.lean`, `HamiltonPartition.lean`,
`HamiltonNormalize.lean`, `HamiltonResidual.lean`, `HamiltonOtherCycles.lean`).
It is explicit and uniform in `n`; the only `Classical.choose` step in Lean,
selection of one edge per cycle with pairwise-disjoint endpoints, is replaced
by the direct greedy scan of `HamiltonData.select_disjoint_edges`.

Given a Hamilton decomposition of `Q_d` into `f = d/2` cycles of length
`N = 2^d`:

1. **Greedy edge selection.** In cycle order `0, 1, ..., f-1`, pick the first
   cycle edge whose two endpoints are unused by earlier picks. This succeeds
   because at most `4(f-1) < N` edge positions are blocked (the Lean room
   bound).
2. **Normalize relative to cycle 0.** Rotate cycle 0 so its selected edge is
   the closing edge (positions `N-1` and `0`). For every other cycle `i >= 1`,
   rotate/reverse it into a normalized cycle `O_i` starting and ending at the
   two selected endpoints, whose positions `L_i < U_i` in normalized cycle 0
   form a chord matching on the base indices `1..N-2`.
3. **Scan state and scan word `W`.** Compute the alternating descending scan
   state on `N-2, ..., 0` (an `upper` chord endpoint does not toggle the
   state; every other index toggles it). The scan word `W` lists the middle
   base indices `N-2, ..., 1` in blocks (ordinary, upper, lower/chord), plus
   endpoints `(N-1, row 1)` and `(0, final row)`, using rows `1,2,3` of `Q_2`.
4. **Two residual cycles `R0`, `R1`.** Combine row-type paths `P(N, 0)`,
   `P(N, 3)`, `W` (and its reflected/reversed copy `tau(W)` where
   `tau(j,r) = (j, 3-r)`) with a short boundary repair at base indices `0` and
   `N-1`; the cases depend on `state[0]`.
5. **One four-row cycle per old cycle `i >= 1`.** Use the normalized cycle
   `O_i` and the row order
   `P(0) + reverse P(oRow) + P(3) + reverse P(sRow)`,
   where `sRow` and `oRow` are the two rows `{1,2}` ordered according to
   `state[U_i]`.
6. **Lift.** Map each pair `(base index j, row r)` to the new integer vertex
   `v_j + (r << d)`, where `v_j` is the `j`-th vertex of the normalized base
   cycle (or of `O_i`). This appends two binary coordinates and yields
   `f+1 = (d+2)/2` Hamilton cycles of `Q_{d+2}`.

Base case `n=2` is the literal cycle `[0, 1, 3, 2]`.

## Verification

`python test_hamilton.py` checks for `n = 2, 4, 6, 8, 10, 12` (and accepts
extra dimensions on the command line):

- exactly `n/2` cycles, each of length `2^n`;
- every cycle visits all `2^n` vertices exactly once;
- every cyclic consecutive pair differs in exactly one bit;
- all `n * 2^(n-1)` undirected edges are covered exactly once (no duplicates).

Observed results:

```
n= 2: OK  cycles= 1  length=     4  edges=      4
n= 4: OK  cycles= 2  length=    16  edges=     32
n= 6: OK  cycles= 3  length=    64  edges=    192
n= 8: OK  cycles= 4  length=   256  edges=   1024
n=10: OK  cycles= 5  length=  1024  edges=   5120
n=12: OK  cycles= 6  length=  4096  edges=  24576
```

Also verified separately with the same test:
`n=14` (7 cycles, 114688 edges) and `n=16` (8 cycles, 524288 edges).
Total runtime for `n=2..12` is about 0.2 seconds.

No part of the uniform construction is missing.
