# math-proofs

This repository collects small mathematical results, explicit constructions, and computer-checkable proofs. Everything here is **self-verified by the authors and not peer-reviewed**; no priority or "first to prove" claim is made. See [REVIEW_GUIDE.md](REVIEW_GUIDE.md) for the global reviewing and reproducibility policy (in Japanese, with English technical terms).

## Directory overview

- [`erde-hypercube-paths/`](erde-hypercube-paths/) — Edge decompositions of even hypercubes into paths (Erde's conjecture) for `n=6,10,12`, plus a general constructor. Detailed README is in English/Japanese as provided in that directory.
- [`wenger-cycle-lengths/`](wenger-cycle-lengths/) — Full-range explicit cycle certificates for 14 small Wenger graphs `W_n(q)` (including the previously open `W_2(4)` cases `k=62,63`), independent verifiers, and partial `n=1` notes. See [`wenger-cycle-lengths/README.md`](wenger-cycle-lengths/README.md), [`RESULT_SMALL_GRAPHS.md`](wenger-cycle-lengths/RESULT_SMALL_GRAPHS.md), and `wenger-cycle-lengths/lean/`.
- [`hypercube-cycle-decomposition/`](hypercube-cycle-decomposition/) — Explicit `Q_6 -> C_6` and `Q_14 -> C_14336` edge decompositions with independent verifiers, plus coverage notes. See [`hypercube-cycle-decomposition/README.md`](hypercube-cycle-decomposition/README.md) and [`FINDINGS.md`](hypercube-cycle-decomposition/FINDINGS.md).
- [`perfect-s-bases/`](perfect-s-bases/) — Obstructions for cyclic cases of perfect restricted s-bases (`Z_219`, `Z_247`, `Z_466`, `Z_382`; and Q11 classification `Z_386`, `Z_232`, `Z_176`, `Z_299`) and a complete classification for Q10 at `s=4` (order 256). Some results are code-dependent; see the README for limits.
- [`rgood-primes/`](rgood-primes/) — Computation showing all primes `61..1000` are `r`-good for `r=2,3,4,5` (code-dependent; structural check only), with `fast_rgood.cpp` and run logs. See [`rgood-primes/README.md`](rgood-primes/README.md).

## How to review / reproduce

Each directory README lists claims, reproduction commands, expected outputs, and limitations. Start with [REVIEW_GUIDE.md](REVIEW_GUIDE.md). In short:

- Explicit certificates (Wenger cycles, hypercube decompositions) are verified from scratch by independent Python verifiers using only the definitions.
- Mathematical obstructions are written as short proofs with small verification scripts.
- Exhaustive-search and large-scale computation results depend on the correctness of the supplied source code and are clearly labeled as such.

Dependencies: Python 3 (standard library), a C++17 compiler for some verifiers, optional Lean 4 for `wenger-cycle-lengths/lean/`. Major verification works on 2 cores / 8 GB without a GPU.
