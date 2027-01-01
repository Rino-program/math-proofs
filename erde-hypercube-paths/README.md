# Erde's path decomposition conjecture for Q_6 and Q_10

## Result

Erde's conjecture states that if `n` is even, `k | n 2^{n-1}`, and `k < 2^n`, then the
`n`-dimensional hypercube `Q_n` has an edge decomposition into copies of the path `P_k`
(with `k` edges and `k+1` vertices).

This directory records explicit constructions proving the conjecture for:

- **`n=6`**: `Q_6` is decomposed into four copies of `P_48`.
- **`n=10`**: `Q_10` is decomposed into eight copies of `P_640`.

Together with known results (see below), these settle all admissible `k` for `n=6`
and `n=10`. The general conjecture for all even `n` remains open.

These results are self-verified, not peer-reviewed. No absolute priority is claimed.

## Files

- `q6_p48.json` — certificate: 4 paths of 49 vertices covering all 192 edges of `Q_6`.
- `q10_p640.json` — certificate: 8 paths of 641 vertices covering all 5120 edges of `Q_10`.
- `verify_q6.py` — verifies `q6_p48.json`.
- `verify_q10_p640.py` — verifies `q10_p640.json`.
- `article_ja.md` — Japanese explanatory article with the full proof flow and references.

### Verification

```bash
python verify_q6.py
# VERIFIED: Q_6 is decomposed into 4 edge-disjoint paths of length 48.
# All 192 edges of Q_6 are covered exactly once.

python verify_q10_p640.py q10_p640.json
# VERIFIED: Q_10 decomposed into 8 edge-disjoint paths of length 640; all 5120 edges covered exactly once.
```

SHA-256:

- `q6_p48.json`: `0E0D9B38F6F4E8506BE6BBEB123CDC0DFBF0C5EC9BCD9C6E64C8C7DBD03FA99A`
- `q10_p640.json`: `87D2470E6A124D258EDDB8E536A82FC5BF285B584D389D6F122FEC239D38F988`

## Why these two cases were the gaps

### n=6

`|E(Q_6)| = 6 * 2^5 = 192`, and admissible `k < 64` are

```
1,2,3,4,6,8,12,16,24,32,48
```

- `k=1,2,3,4,6,8`: covered by Axenovich–Offner–Tompkins (2021), Theorem 2
  (`k <= 2^6/6 = 10.66...`).
- `k=16,32`: split Hamilton cycles of `Q_6` (length 64) into equal paths.
- `k=12,24`: Axenovich–Offner–Tompkins, Theorem 1 gives decompositions into
  `C_24` and `C_48`; split each cycle in half.
- `k=48`: explicit decomposition into four `P_48` (`q6_p48.json`).
  This case is explicitly mentioned in the 2021 paper as a case not obtainable
  by halving their cycle decomposition.

### n=10

`|E(Q_10)| = 10 * 2^9 = 5120 = 2^10 * 5`, and admissible `k < 1024` are

```
1,2,4,5,8,10,16,20,32,40,64,80,128,160,256,320,512,640
```

- `k <= 80` (12 values): Axenovich–Offner–Tompkins, Theorem 2
  (`k <= 2^10/10 = 102.4`).
- `k=128,256,512`: split Hamilton cycles of `Q_10` (length 1024) into equal paths.
- `k=160,320`: Axenovich–Offner–Tompkins, Theorem 1 gives `C_320`/`C_640`;
  split each cycle in half.
- `k=640`: explicit decomposition into eight `P_640` (`q10_p640.json`).

For `k=640`, a pure-translation symmetry group of order 8 cannot work: the XOR
of all edge voltages is zero, forcing any lifted Euler circuit to close and
visit at most 640 vertices. The construction in `q10_p640.json` uses a
non-translation affine symmetry group `C_8` (coordinate permutation
`(0 1 2 3)(4 5 6 7)(8)(9)` plus translation `545`) and a SAT search with cycle cuts
on the quotient.

## References

- J. Erde. Decomposing the cube into paths. *Discrete Mathematics* 336 (2014), 41–45.
- M. Axenovich, D. Offner, C. Tompkins. Long path and cycle decompositions of even hypercubes.
  *European Journal of Combinatorics* 95 (2021), 103320. arXiv:1905.10114.
- B. Alspach, J. Bermond, D. Sotteau. Decomposition into cycles I: Hamilton decompositions.
  *Cycles and Rays*, Kluwer Academic (1990), 9–18.
- J. Aubert, B. Schneider. Décomposition de la somme cartésienne d'un cycle et de l'union de
  deux cycles hamiltoniens en cycles hamiltoniens. *Discrete Mathematics* 38(1) (1982), 7–16.
