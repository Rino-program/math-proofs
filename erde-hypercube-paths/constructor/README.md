# Erde path-decomposition constructor

A Python implementation of the uniform construction behind Erde's conjecture:

> For even `n` and `k | n·2^(n-1)` with `k < 2^n`, `Q_n` has an edge decomposition into copies of `P_k`.

The code constructs explicit vertex sequences, verifies every output path decomposition, and follows the proof exposition `proof-ai-generated.md` in [emzeay/erde-hypercube-paths](https://github.com/emzeay/erde-hypercube-paths).

## Usage

```bash
cd erde-hypercube-paths/constructor

# Construct and verify Q_12 into 8 paths of length 3072
python construct.py 12 3072

# Write JSON incrementally path-by-path
python construct.py 18 24576 --out q18_24576.json

# Optional lazy API
python -c "from construct import iter_paths; print(sum(1 for _ in iter_paths(18, 24576)))"
```

Inputs are checked strictly:

- `n` is even and `n >= 2`
- `1 <= k < 2^n`
- `k` divides `n·2^(n-1)`

The CLI outputs JSON with format `{"n": n, "k": k, "paths": [[...], ...]}`. JSON is written
incrementally, but individual paths (and some temporary arrays) still need memory proportional
to their lengths. In particular:

- `nonmersenne.py` and `mersenne.py` yield one path (or array of paths) at a time.
- `two_bit.py` yields one anchored-product pair at a time, but still materializes each pair.
- `hamilton.py` is an eager recursive construction: it stores all `n/2` cycles of `Q_n` at once.

## Reduction used by the constructor

Write `k = d·2^b` with `d` odd. For admissible `k`, `d` divides `n`; write
`n = 2·m·d`. Let `r = floor(log2 d)` and

```text
M_d = d · 2^(n - r - 1).
```

Then `k | M_d`. It therefore suffices to construct a maximal-length decomposition into
`P_{M_d}` paths and cut every path into consecutive `k`-edge segments.

The maximal-length construction dispatches by odd part `d`:

| Odd part `d` | Module | Construction |
|---|---|---|
| `d = 1` | `hamilton.py` | explicit Hamilton decomposition of `Q_n`, each cycle split in half |
| `d = 2^r + 1` | `two_bit.py` | iterated square lifts, representative decoding, anchored tori, two-wiggle cycles, fork exchange |
| `d = 2^(r+1)-1` (Mersenne) | `mersenne.py` | d=7, d=15 boundary, and general Mersenne construction (§6) |
| other odd `d >= 11` | `nonmersenne.py` | higher-weight assembly using AACs, marks, noncrossing matchings, Hall coloring, folding, fork opening (§4–§5) |

For `n = 6, 10, 12`, precomputed explicit certificates in `certs/` are used for the corresponding
odd parts (`(6,3)`, `(10,5)`, `(12,3)`).

## Verification status

All modules are genuine constructive algorithms (no SAT and no hardcoded lookup except the
`n = 6, 10, 12` certificates). End-to-end checks actually performed on this machine:

| Scope | Status |
|---|---|
| `n = 2,4,6,8,10,12`, all admissible `k` | verified (`n=6,10,12` certificates; `d=1` Hamilton; all 66 pairs) |
| `n = 14`, all 26 admissible `k` | verified (incl. `k=14336`, Mersenne `d=7`, 8 paths × 14336 edges) |
| `n = 16`, all 16 admissible `k` | verified in the independent review run (all are `d=1`) |
| `n = 18` | selected cases: `d=1` (`k=131072`, `65536`); `d=3` maximal `196608` and cut `24576`; `d=9` maximal `147456` and cut `73728` (not all 50 individually enumerated) |
| `n = 20` | selected cases: `d=5` maximal `k=655360` and cut `81920` (and `d=5` small cases; not all 38 individually enumerated) |
| `n = 22, d = 11` (non-Mersenne) | full streaming verification of all 46,137,344 edges: 16 paths × `M_11 = 2,883,584` |
| `n = 26, d = 13` (non-Mersenne isolated) | G-factor blocks and toy fold/fork verified; full 872M-edge output not materialised |
| `d = 15` boundary / `r >= 4` Mersenne | streaming assembly implemented; local blocks/arithmetic verified; full `Q_30`/`Q_62` outputs are far beyond feasible materialisation |
| general `b > 1` non-Mersenne | full assembly implemented and component-tested; smallest full parameter `d=27, n=54` is far beyond enumeration |

The statement "all admissible `n ≤ 20` are covered by the construction" is mathematically valid
via the maximal-length reduction, but the table distinguishes cases that were actually run.

### Memory guards

Default guards reject extreme cases before large allocations:

- `hamilton_cycles`: rejects total stored cycle entries above 24,000,000 (roughly `Q_22` and above).
- `two_bit`, `mersenne`, `nonmersenne`: per-path element guard `2^27` by default.
- CLI `StreamingVerifier`: its edge bitset is allocated lazily, after the generator has produced
  its first path.

Override via the corresponding API argument (`max_elements` / `max_path_elements` /
`max_cycle_elements`) only when enough memory is available; the CLI has no override flag.

## Tests

```bash
python test_hamilton.py       # Hamilton decomposition Q_2..Q_12 (and Q_14, Q_16 checks)
python test_two_bit.py        # n=6,10,12; --extended adds n=18 d=3,9
python test_mersenne.py       # d=7 n=14 full + boundary/general structure tests
python test_nonmersenne.py    # unit/toy/d=11 blocks; --full streams all Q_22 edges
python test_verifier.py       # negative verifier/CLI/streaming/guard tests
python test_construct.py      # all n<=12 admissible + selected n=14..20 cases (slow)
```

`test_nonmersenne.py --full` takes roughly 4–5 minutes and verifies every edge of `Q_22`.
`test_construct.py --extended` adds more `n=18,20` cuts.

## Files

- `verifier.py` — exact path decomposition verifier and cutting helper.
- `hamilton.py`, `two_bit.py`, `mersenne.py`, `nonmersenne.py` — constructions.
- `construct.py` — CLI with incremental JSON output and streaming bitset verifier.
- `test_*.py`, `*_notes.md` — test suites and construction notes.
- `certs/` — independent certificates for `n=6,10,12`.
