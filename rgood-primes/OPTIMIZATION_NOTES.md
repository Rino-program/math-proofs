# r-good computation: speedup investigation (2027-01-02)

Scope: speed up `p_r(n) mod M` in `extend_rgood.cpp` for
`E(q)^(-r) = prod(1-q^n)^(-r)`, `r = 2..5`, batches of primes `p <= 1000/2000`.
Only files in `rgood-primes/` were touched. This note is a historical snapshot from the optimization investigation: no long production run had been started at that point. Later runs (see `RUN_LOG.md`) used the fast implementation on primes up to 1000; binaries (`*.exe`) are build artifacts and are not included in this repository.

Environment checked:
- CPU: Intel Core i5-4210M (Haswell, 2 physical cores / 4 logical threads,
  2.6 GHz, AVX2 + FMA, 256 KB L2/core, 3 MB shared L3, no AVX-512).
- RAM: 8 GB; no GPU.
- Compiler: MinGW g++ 14.2.0, supports `-march=native` (AVX2/FMA enabled).
- No tuned NTT library is bundled; a temporary scalar radix-2 NTT microbenchmark
  was used only for an order-of-magnitude estimate.

## 0. Recommendation (short version)

Use the new cache-blocked + AVX2 sparse pentagonal implementation
`fast_rgood.cpp` / `fast_rgood.exe` (drop-in CLI/output compatible with
`extend_rgood.cpp`). Measured single-batch speedup is **2.6x at N=200k** and
**3.6x at N=300k** on one core; at the production scale `N ~ 1e7` expect
roughly **2.5-4x** overall (memory-bandwidth dependent).

For the full `--max-prime 1000 --r 2,3,4,5` run this projects the >74 min /
>6600 CPU-s run to roughly **20-35 min** on 2 threads (order-of-magnitude
estimate). Use `--growth 1.15` (instead of 1.25) to cut the final-chunk
overshoot by roughly 8-10% on top of that. Prefer `--mod-bits 32` for large N
(half the streaming bandwidth and memory; 64-bit has 1.67x fewer batches but
roughly compensates only at moderate N).

NTT/FFT Newton inversion is asymptotically better but, with the arbitrary
composite modulus requiring 3-5 NTT primes and CRT after every polynomial
product, is roughly **comparable to or slower than** the blocked SIMD recurrence
at `N <= 2e7` on this CPU (see Section 1). It only becomes clearly favorable
at much larger N (roughly `N >= 1e8`) or with a highly tuned NTT/FFT library.

---

## 1. Option A: NTT/FFT Newton inversion for `E(q)^(-r) mod M`

### Exact arbitrary-modulus convolution
`M` is a product of many primes (up to 32 bits or ~50 bits currently), so direct
NTT modulo `M` is unavailable. A convolution of length `L` with coefficients in
`[0, M)` has integer sum bounded by `L (M-1)^2`. To get exact coefficients mod
`M`, use `k` NTT-friendly primes `Q_i` with `prod Q_i > L (M-1)^2`, inverse NTT
under each `Q_i`, reconstruct the exact integer with CRT/Garner (`__int128`),
then reduce mod `M`.

- 32-bit batch (`M <= 2^32-1`, ~3-4 target primes near 1000):
  for NTT length up to `2^25`, bound `<= 2^25 * 2^64 = 2^89`, so **3 ~31-bit
  NTT primes** suffice (use primes near 2e9, not the usual ~1e9 trio whose
  product is slightly below 2^89 at the top end).
- 64-bit batch (current overflow bound is `M <= INT64_MAX/(Koff+16)`:
  ~1.8e15 at N=1e7, ~1.3e15 at N=2e7, i.e. ~50 bits): bound is
  `~L * 2^100`, needing **4 primes (tight) or 5 primes safely** for
  `L = 2^24..2^26`.
- Important: one cannot run the whole Newton iteration independently modulo
  each `Q_i`; that yields `E^-r mod Q_i`, not `mod M`. Every polynomial product
  must be reconstructed modulo `M` before the next product. So each multiply
  costs `k * 3` NTT transforms (`k` primes) plus an `O(L)` CRT pass.
- Per-target-prime NTT is also possible (`m <= 2000`, coefficient bound
  `L m^2`, only 2 NTT primes), but it is done separately for each of the 166
  target primes. Batching still wins (~3 primes per 3-4 targets vs 2 primes per
  target, a ~2x advantage in transform work), so this is not attractive.

### Operation count (32-bit batch, k=3 primes)
Let `P = next_pow2(N)`.
- Invert `E` with Newton/middle-product doubling to length `P`:
  two arbitrary-mod multiplications per doubling; summed over all sizes this is
  about `12 k = 36` transforms of length `P` equivalent (`P log P` weighting).
- Form `p_2..p_5` from `p_1`: 4 truncated products of length-`N` polynomials.
  Low `N` terms need linear convolution length `2P`. Reusing the transform of
  `p_1` (and squaring shortcuts) costs about `7 k = 21` transforms of length
  `2P`, i.e. another ~44 transforms of length `P` equivalents.
- Total: **~80-85 length-`P` transform equivalents** per batch (k=3);
  64-bit `k=4..5` gives ~110-140 equivalents.

### Microbenchmark / time and memory estimates
A naive scalar radix-2 NTT (bit-reversal, 64-bit modular multiply) measured
**~50-70 M butterflies/s** on this machine while the background run was still
active; an optimized radix-4/AVX2 NTT could plausibly reach **~100-200 M
butterflies/s**. One length-`P` transform has `(P/2) log2 P` butterflies.

Using ~85 length-`P` transform equivalents and 100-200 M butterflies/s:

| `N` | `P` | power-conv NTT len `2P` | butterflies/batch | NTT time/batch (est.) | peak memory/thread (32-bit batch) |
|---:|---:|---:|---:|---:|---:|
| 1e6 | 2^20 | 2^21 (8 MB/array) | ~0.89e9 | ~4.5-9 s (+CRT) | ~60-100 MB |
| 1e7 | 2^24 | 2^25 (134 MB/array) | ~17.1e9 | ~85-171 s (+CRT) | ~0.6-0.9 GB |
| 2e7 | 2^25 | 2^26 (268 MB/array) | ~35.6e9 | ~178-356 s (+CRT) | ~1.2-1.5 GB |

CRT adds `O(N)` work per product (roughly 100M Garner reconstructions per batch
at N~1e7; a few seconds, plus memory traffic). 64-bit batches multiply the
transform count by ~1.3-1.7x and double coefficient/CRT storage (at N=2e7 two
threads approach 2.5-3+ GB).

Compare with blocked sparse SIMD at N=1e7:
total terms/batch `~1.18 * 5 * 1.089 * N^1.5 = 2.03e11`; at a projected
1.5-1.8e9 term-adds/s/core this is ~113-135 s/batch, with much smaller memory
and no CRT. So NTT is **not clearly faster at N <= 2e7** unless one achieves a
very well optimized NTT (>200 M butterflies/s) and efficient CRT; at N=1e6 and
with naive NTT it is slower than the sparse SIMD kernel. It becomes the right
choice at `N >= 1e8` (or if a strong NTT/FFT library is introduced).

---

## 2. Option B: Cache-blocked + AVX2 sparse pentagonal recurrence (implemented)

### Why the original loop is slow
For each `n`, the recurrence reads `K(n) ~ 1.633 sqrt(n)` earlier coefficients
from different offsets. At `N=1e7`, `K ~ 5163`; the active cache-line working
set is `~5163 * 64 B = 330 KB`, larger than the 256 KB L2, and the loop has a
serial dependency per `n`. It achieves only ~0.5-0.8e9 term-adds/s/core and
degrades as N grows.

### Block formulation (`BLOCK = 1024`, `#define RG_BLOCK` can tune it)
Extend `[oldLen, newLen)` in blocks `[L, R)`, `R-L <= 1024`:
- Offsets `g < BLOCK` (only ~52 offsets at all N): applied sequentially inside
  the block; these are the only ones that can reference coefficients computed
  in the current block.
- Offsets `g >= BLOCK`: since `n - g <= R-1-BLOCK < L`, they reference only
  finalized earlier coefficients. For each such offset, add/subtract the
  contiguous source slice `c[L-g .. R-g)` into a block-local `int64_t acc[1024]`
  using AVX2: 8-wide unrolled loop, 4x `int64` lanes (`vpmovzxdq` + `vpaddq`/
  `vpsubq`; direct `vpaddq` for 64-bit coefficients). The accumulator (8 KB)
  and source window stay in L1.
- After large offsets, finish the block sequentially with the small offsets,
  one modulo reduction per coefficient, exactly as before.

This preserves the exact recurrence, adaptive chunk growth, early stopping and
CLI/TSV format. Scalar fallback is compiled when `__AVX2__` is absent.

### Measured results (after background job finished; one batch, 1 thread)
`--r 2,3,4,5 --primes 997,1009,1013` (one batch; both codes compute to max-n):

| N | mod-bits | extend_rgood (s) | fast_rgood (s) | speedup |
|---:|---:|---:|---:|---:|
| 200,000 | 32 | 0.89 | 0.34 | **2.62x** |
| 200,000 | 64 | 1.04 | 0.39 | **2.67x** |
| 300,000 | 32 | 2.14 | 0.59 | **3.63x** |

Speedup grows with N because the original loop degrades more with cache
pressure, while the blocked kernel streams contiguously. Term throughput of
`fast_rgood` is roughly flat at ~1.7-1.8e9 term-adds/s/core over N=200k-300k.
At N~1e7 the blocked kernel becomes partly DRAM-bandwidth-bound (32-bit
coefficients: ~688 GB logical streaming reads per 5-level batch), so a
conservative projection is **2.5-4x** overall; at N=2e7 likely similar or a
little better relative to the scalar code.

### 32-bit vs 64-bit, cache/bandwidth notes
- 32-bit coefficients are 4 B/term; 64-bit are 8 B/term (2x streaming traffic).
  Measured per-batch penalty at N=200k is only 1.15x (0.39/0.34), but grows
  with N as bandwidth dominates. 64-bit batches pack ~1.67x more primes
  (30 vs 50 batches for max-prime 1000), so total runtimes are close: at large
  N 32-bit is likely equal or slightly better and uses half the RAM; 64-bit is
  a reasonable alternative if bandwidth is not saturated.
- Batch modulus is already near the 32-bit limit (3-4 primes near 1000), so
  changing batch size further has little upside.
- `--growth 1.15` instead of 1.25 reduces final-chunk overshoot (average work
  multiplier ~1.08 instead of ~1.18), ~8-10% saving; extra chunk/partial-block
  overhead is negligible.
- Possible further micro-tuning (not required): larger `RG_BLOCK` (2048-8192)
  can improve source-window overlap for adjacent large offsets at large N, but
  the 8 B int64 accumulator exceeds L1; 1024 is the safe L1-resident choice.

---

## 3. Option C: Other recurrences / identities

- Euler transform recurrence
  `n p_r(n) = r * sum_{k=1}^n sigma_1(k) p_r(n-k)` is dense `O(N^2)` directly.
  Computing it with CDQ/NTT or as a formal power series `exp(r * log E)` has
  the same arbitrary-mod convolution/CRT issue as Section 1 and needs more FPS
  operations (log/exp) than one Newton inverse + four products; not better.
- Jacobi's sparse identity:
  `E(q)^3 = sum_{k>=0} (-1)^k (2k+1) q^{k(k+1)/2}`.
  This lets `p_3 = E^(-3)` be computed in one sparse pass instead of 3
  divisions (offsets ~`sqrt(2N)` with weights `2k+1`). It is a clear win **only
  if r=3 (or r=3,4,5 without r=2) is requested**: e.g. r=3 alone is ~3x fewer
  passes. When r=2,3,4,5 are all requested, `p_1,p_2,p_4,p_5` still force 4
  pentagonal passes plus one for p3 (same 5 passes), and the weighted pass is
  not faster than an unweighted pass. No analogous sparse identity was found
  for E^2, E^4, E^5.
- Computing p1..p5 interleaved in one pass or SIMD across levels was
  considered; it reduces loop/index overhead but not the total coefficient
  traffic or term count, so expected gain over blocked+X is small (<20%).

## 4. Option D: Per-prime / small-modulus vectorization

For a single target prime `m <= 2000`, coefficients fit in `uint16_t` and all
accumulations fit in `int32_t` (`K * m <= 7300*2000 ~ 1.5e7 << 2^31`), allowing
8-wide `int32` AVX2 lanes and 2 B/term source traffic instead of 4 B/term for
a 32-bit batch. That can speed up a **single-prime** computation by perhaps
1.5-2x. However, for max-prime 1000 it requires ~166 separate runs instead of
50 32-bit batches (~3.3x more work), while a 32-bit batch already amortizes 3-4
primes, so total runtime is worse (~1.5-2x slower). It is only useful for
targeted single-large-prime verification runs.

---

## 5. Files, build and verification

Created:
- `fast_rgood.cpp` — drop-in faster variant (same CLI/TSV).
- `fast_rgood.exe` — build artifact (not included in this repository); build with
  `g++ -O3 -std=c++17 -pthread -march=native fast_rgood.cpp -o fast_rgood.exe`.
  A scalar fallback compiles without `-march=native` / AVX2.

Smoke verification (all short):
- `python verify_rgood.py selftest --max-n 1000 --mod-bits 32 --exe fast_rgood.exe` -> OK
- `python verify_rgood.py selftest --max-n 1000 --mod-bits 64 --exe fast_rgood.exe` -> OK
- `python verify_rgood.py selftest --max-n 5000 --mod-bits 32/64 --exe fast_rgood.exe` -> OK
  (independent Python recurrence, 60 rows, M=69 bits)
- `python verify_rgood.py selftest --max-n 2000 --mod-bits 32 --exe fast_rgood.exe`
  and `--mod-bits 64` with a scalar-fallback build -> OK
- Exact TSV comparison against `extend_rgood.exe` for primes 5..59, r=2..5,
  N=30000: match for `--mod-bits 32 --growth 1.15` and
  `--mod-bits 64 --growth 1.4`.
- Tests exercise N > BLOCK=1024 and multiple chunk boundaries, both coefficient
  widths, and both large-offset block path and small-offset sequential path.

Limitations / untested:
- No full N=1e7 production run was executed (by instruction); large-N speedup
  and memory-bandwidth estimate are extrapolated from N=200k/300k measurements
  and the term-count model.
- `BLOCK` tuning at large N and a specialized 16-bit single-prime kernel were
  not implemented; NTT prototype was only a microbenchmark, not a full CRT
  polynomial-inversion implementation.
