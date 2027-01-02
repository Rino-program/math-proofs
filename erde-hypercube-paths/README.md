# Erde's path decomposition conjecture for Q_6, Q_10 and Q_12

## Result

Erde's conjecture states that if `n` is even, `k | n 2^{n-1}`, and `k < 2^n`, then the
`n`-dimensional hypercube `Q_n` has an edge decomposition into copies of the path `P_k`
(with `k` edges and `k+1` vertices).

This directory records explicit constructions proving the conjecture for:

- **`n=6`**: `Q_6` is decomposed into four copies of `P_48`.
- **`n=10`**: `Q_10` is decomposed into eight copies of `P_640`.
- **`n=12`**: `Q_12` is decomposed into eight copies of `P_3072`.

Together with known results (see below), these settle all admissible `k` for `n=6`,
`n=10` and `n=12`.

Note: a Lean 4 formalization claiming the full conjecture for all even `n` is
publicly available at [emzeay/erde-hypercube-paths](https://github.com/emzeay/erde-hypercube-paths)
(provisional research release, AI-assisted, not yet externally reviewed by
mathematicians). The results in this directory are independent explicit
certificates for the small cases `n=6`, `n=10` and `n=12`; no absolute priority is claimed.

These results are self-verified, not peer-reviewed.

Further explicit cases (`n=14` all admissible `k`, all `n=16` cases and selected
`n=18,20` cases, and a full streaming verification of `n=22, d=11`) and a general
constructor implementing all branches of the uniform proof are in
[`constructor/`](constructor/). See its README for the exact verified range and
memory guards.

## Files

- `q6_p48.json` — certificate: 4 paths of 49 vertices covering all 192 edges of `Q_6`.
- `q10_p640.json` — certificate: 8 paths of 641 vertices covering all 5120 edges of `Q_10`.
- `q12_p3072.json` — certificate: 8 paths of 3073 vertices covering all 24576 edges of `Q_12`.
- `verify_q6.py` — verifies `q6_p48.json`.
- `verify_q10_p640.py` — verifies `q10_p640.json`.
- `verify_q12_p3072.py` — verifies `q12_p3072.json`.
- `article_ja.md` — Japanese explanatory article with the full proof flow and references.

### Verification

```bash
python verify_q6.py
# VERIFIED: Q_6 is decomposed into 4 edge-disjoint paths of length 48.
# All 192 edges of Q_6 are covered exactly once.

python verify_q10_p640.py q10_p640.json
# VERIFIED: Q_10 decomposed into 8 edge-disjoint paths of length 640; all 5120 edges covered exactly once.

python verify_q12_p3072.py q12_p3072.json
# VERIFIED: Q_12 decomposed into 8 edge-disjoint paths of length 3072; all 24576 edges covered exactly once.
```

SHA-256:

- `q6_p48.json`: `2915522AE2CEFCBAFD370F7C710A3556BEB8D2FCACF69B140D8A52E48344F0B4`
- `q10_p640.json`: `5AFE4631AC594A3753AC259ECED254963B062F9C4DF6E23C202CCB1EAB2A9646`
- `q12_p3072.json`: `7796F3A5726CD05D85248600FC2639885BFF0645F33E55B4B16C61C588DDD0E1`

## Why these three cases were the gaps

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

### n=12

`|E(Q_12)| = 12 * 2^11 = 24576 = 3 * 2^13`, and admissible `k < 4096` are

```
1,2,3,4,6,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,3072
```

- `k <= 256` (16 values): Axenovich–Offner–Tompkins, Theorem 2
  (`k <= 2^12/12 = 341.33...`).
- `k=512,1024,2048`: split Hamilton cycles of `Q_12` (length 4096) into equal paths.
- `k=384,768,1536`: Axenovich–Offner–Tompkins, Theorem 1 gives
  `C_768`/`C_1536`/`C_3072`; split each cycle in half.
- `k=3072`: explicit decomposition into eight `P_3072` (`q12_p3072.json`).

The `k=3072` construction uses the analogous non-translation affine symmetry
group `C_8` with coordinate permutation
`(0 1 2 3)(4 5 6 7)(8)(9)(10)(11)` plus translation `545`. The quotient
`Q_12/H` has 512 vertices and 3072 edge orbits. The SAT search used CaDiCaL153
with 45,048 variables and 1,418,225 base clauses (all square cuts, endpoint
parity constraints, and 851 accumulated cycle cuts); adding all 1,802,240
6-cycle cuts and resuming found the fundamental path at iteration 3
(34.8 s solve time, 35.2 s wall). The certificate has 8 simple paths of 3073
vertices covering all 24576 edges.

## References

- J. Erde. Decomposing the cube into paths. *Discrete Mathematics* 336 (2014), 41–45.
- M. Axenovich, D. Offner, C. Tompkins. Long path and cycle decompositions of even hypercubes.
  *European Journal of Combinatorics* 95 (2021), 103320. arXiv:1905.10114.
- B. Alspach, J. Bermond, D. Sotteau. Decomposition into cycles I: Hamilton decompositions.
  *Cycles and Rays*, Kluwer Academic (1990), 9–18.
- J. Aubert, B. Schneider. Décomposition de la somme cartésienne d'un cycle et de l'union de
  deux cycles hamiltoniens en cycles hamiltoniens. *Discrete Mathematics* 38(1) (1982), 7–16.
