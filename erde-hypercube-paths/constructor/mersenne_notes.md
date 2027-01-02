# Mersenne odd-part construction — implementation notes

## Files

- `mersenne.py` — construction, streaming generator, reusable components,
  and arithmetic helpers.
- `test_mersenne.py` — runnable test suite (`python test_mersenne.py`).
- `mersenne_notes.md` — this document.

No SAT, search, hardcoded path data, or supplied output certificates are used.
Every emitted path is computed from the Section 6 construction and the linked
Lean definitions.

## Public API

- **`iter_mersenne_paths(n, d, as_array=True, *, max_path_elements=None)`**
  Streaming generator. Yields one path at a time as `array('I'/'Q')` when
  `as_array=True`, or as a Python list when `False`.
- **`mersenne_max_paths(n, d) -> list[list[int]]`**
  Eager wrapper: `[list(p) for p in iter_mersenne_paths(n, d)]`.
- **`extract_mersenne_params(n, d) -> MersenneParams`**
  Validates inputs and derives all branch parameters.
- Reusable building blocks:
  `MersenneRawClock`, `MersenneFactor`, `build_mersenne_fine`,
  `MersenneFineData`, `mersenne_parameters`, `mersenne_long_turn_word`,
  `mersenne_long_disagreement_positions`, `mersenne_unmarked_offsets`,
  `mersenne_code`, `mersenne_code_layout`, `d15_local_g_layers`,
  `d15_boundary_summary`.
- From `nonmersenne.py` (imported, not edited): `fold_cycle`,
  `normalized_h_factors`, `build_j_layers`, `stack_noncrossing_matching`,
  `color_regular_bipartite_chords`.

The streaming pipeline is uniform: it constructs the fine Euler word and
mark positions, all `P` oriented G factors per base factor with their paired
literal endpoints, the associated normalized H factors, the J layers, the
noncrossing/Hall label schedules, the two folded cycles per AAC, and the fork
opening, yielding two paths per AAC.

For `d=7` the pipeline works for every `m >= 1` (`n = 14m`). For `d=15` and
general Mersenne `r >= 4` the same pipeline implements the complete
construction; because a single path array for the smallest such parameters
(`n=30`: 1,006,632,960 elements; `n=62`: about `4.5e18` elements) is
astronomically large, the generator raises `MemoryError` by default when
`path_length + 1 > 2^27` (so `n=28`, `n=30`, `n=62`, ... are guarded; override
with `max_path_elements` only if the machine genuinely has several gigabytes
per path). There are no `NotImplementedError` cases left.

---

## 1. d = 7 boundary (all m >= 1), and n = 14 end-to-end verification

Parameters: `r=2, P=4, L=2, b=1, A=2, k=1` source depth (`K=2`), `h=0`,
`Kaddr=1`, `D=4P=16`, `z=1`.

- **Base/source.** `hamilton.hamilton_cycles(2m)` gives `m` base cycles on
  `Q_{2m}`; one Ringel square lift gives two source cycles per base factor
  (`choice 0 = column/plus`, `1 = row/minus`).
- **Shifted profile twins.** For source branch `a` (`0/1`) and profile twin
  `eps` (`0/1`), the selector is the singleton `S={a}` and the twin colour is
  `eps`; the profile square on the source cycle produces the `P=4` G factors
  per base factor on `G=Q_{8m}`.  The literal paired arc endpoints are the
  singleton profile vertices `(0,a)` and `(1,a+1)` in torus coordinates; the
  false-twin endpoint is the arc start, the true-twin endpoint the arc end.
  Raw endpoint positions satisfy `position % 4 == a + 2 eps` (indeed mod 16
  in the unified code) and the oriented clock (threshold `z=1`, reversed for
  `eps=0`, forward for `eps=1`) puts the literal endpoint at oriented index 1.
- **H factors.** `H=Q_{4m}`, `hamilton_cycles(4m)` normalized so each cycle
  ends at common physical `h*=0`; canonical association is
  `hidx = 2f + eps` (`SourceHostPartition.association`, `Kaddr=1`).  The two
  cross-source factors `a=0` and `a=1` in each `(f,eps)` group have spacing-2
  anchor sets partitioning `V(G)`.  Verified for `m=1` and `m=2`.
- **J factors.** `J=Q_{2m}`, `hamilton_cycles(2m)` with `m` cycles; group `f`
  uses J label `f` (`b=1`).
- **Turn word / AAC.** `QuarterPatternGeometry.quarter = anti(L=2,b=1)=0011`
  repeated on `K=2^{8m-1}` coarse columns, with column 0 flipped in every
  H row except `B-1` (`AACInduction.turnsAfter`).  `build_mersenne_fine`
  traces the coarse transition orbit and expanded fine word
  `E = 3*K*B = 3*2^{12m-1}`; marks are internal offset `z=1` vertices where
  adjacent turns agree; `q = K*B/2 = 2^{12m-2}`.
- **Mandatory n=14 check.** `mersenne_max_paths(14,7)` (now through
  `iter_mersenne_paths`) returns **8 paths of length 14,336**; run produced:
  `VERIFIED Q_14, d=7: 8 paths of length 14336` via `verifier.verify_paths`.
  Cuts at `k = 7168, 1792, 28` also verified.  `as_array=True` and
  `as_array=False` streaming both verified.
- **Arbitrary m.** The construction is uniform in `m`.  For `m=2` (`n=28`,
  `G=Q_16`, `H=Q_8`) the full local layer was verified with the unified
  classes: all 8 oriented G cycles partition `E(Q_16)` (524,288 edges), the
  canonical H association groups have their two anchor sets partitioning
  `V(G)`, and endpoint phases/oriented index 1 checks pass.  Full `n=28`
  paths are `16` paths of length `7*2^25 = 234,881,024`; that stream is not
  executed in tests (structural pipeline only).

---

## 2. d = 15 boundary (r=3, n=30m)

Parameters: `P=8, L=4, b=3, A=2, k=2` source depth (`K=4`), `h=0`,
`Kaddr=2`, `D=32`, `z=1`, `exceptional = (m==1)`,
`dimG=16m, dimH=8m, dimJ=6m`, `num_paths=2mP=16m`.

Implemented in the same unified streaming pipeline:

- **Source/profile.** Two HamiltonTower squarings of each base cycle give four
  source cycles; the zero-upper selector uses the source Mersenne code phase
  `MersenneCode.code(K=2, exceptional, False, source_bits)`, giving phases
  `0,16,1,1` for `m=1` and `0,16,1,17` for `m>=2`.  Profile twins (`eps=0/1`)
  with the shifted singleton profile and literal endpoint arcs at
  `(0,phase)->(1,phase+1)` give the `P=8` G factors on `G=Q_{16m}`; endpoint
  raw positions equal the Mersenne codes modulo `D=32`.
- **H factors and old groups.** `H=Q_{8m}`, `L=4` H factors per base factor,
  normalized to end at `h*=0`.  Canonical association from
  `SourceHostPartition.association`: `hidx = 4f + 2 eps + beta_1`
  (`highKey` keeps address bits after position 0).  Each group pairs the two
  factors `beta_0=0` and `beta_0=1` with the same `eps,beta_1`; their
  spacing-2 anchors partition `V(G)`.  The odd/even anchor parity split is
  sources 0,1 odd vs sources 2,3 even (verified for m=1; general m has the
  same parity structure from the code bit-0 pairing).
- **Turn word.** Long balanced word `0^(P-1) 1^4 0 1^(P-4)` with `P=8`
  (period 16), flipped column 0 in rows `0..B-2`; disagreement starts
  `{P-2,P+2,P+3,2P-1}={6,10,11,15}`.  The isolated zero at `P+3=11` in the
  unflipped last `h*` row supplies the fork at coarse column `i0=P+3`, row
  `B-1`, with exclusive internal neighbors at oriented G positions
  `2*i0 ± 1`.
- **J and Hall labeling.** `J=Q_{2mb}=Q_6` for m=1, `m*b=3` J Hamilton
  cycles; the `b=3`-regular chord multigraph across the 8 mark words per base
  factor is edge-colored by Hopcroft–Karp into 3 labels
  (`color_regular_bipartite_chords`), mapped to global J labels `f*b+color`.
- **Fold/fork.** `fold_cycle` uses `rJ=|V(J)|/2=32` (m=1) and yields two
  cycles of length `M_15 = 15*2^{30-4} = 1,006,632,960`; fork opening uses
  the known exclusive neighbor vertices.

### d=15 verification actually performed

- Parameter/length identities and `num_paths=16m`, `M_15=15*2^{30m-4}`.
- **Actual G layer (m=1):** all 8 `MersenneFactor` cycles on `G=Q_16`
  partition all 524,288 edges of `E(Q_16)`; endpoint phases mod 32 are
  `0,2,16,18,1,3,1,3`; oriented endpoints sit at index 1; every canonical
  `(f,eps,beta_1)` H group has two factors whose spacing-2 anchors partition
  all 65,536 vertices of G.
- **Actual H layer:** the 4 normalized `Q_8` H factors end at 0 and partition
  all 1024 edges of `E(Q_8)`.
- **Actual association:** `hidx=4f+2eps+beta_1` verified to produce 4 groups
  of size 2 with anchor partitions as above.
- **Long word / offsets:** period-16 word, disagreement starts
  `{6,10,11,15}`, unmarked classes
  `U={20,12,10,2,14,22,24,0}` mod 32; `U` and `U+16` partition the even
  residues mod 32.
- **Toy long-word block:** genuine `build_mersenne_fine` on a `P=8` toy torus
  (`K=16,B=4,E=192,q=48`) verifies orbit length, mark count, internal offset-1
  marks and turn agreement; a toy fold/fork with real `J=Q_6` (3 layers,
  `rJ=32`) gives two simple 7,680-edge cycles and two simple fork-opened
  paths whose fork uses `i0=P+3` and the last H row.

**Not verified end-to-end for d=15:** the complete 16-path Q_30 stream (each
path 1,006,632,960 edges; >16 billion path vertices).  `mersenne_max_paths`
and `iter_mersenne_paths` execute `d=15` construction code uniformly, but the
default element guard raises `MemoryError` before allocating such a path.
No 25M-entry fine array or 50M-mark Hall problem is materialized in tests.

---

## 3. General Mersenne r >= 4 (d = 2^(r+1)-1, n = 2md)

Parameters per Section 6: `P=2^r, L=P/2, b=L-1, A=2`, source depth `K=2^k`
chosen as `max(4, least power of two >= (r+2)/(2m))`, `h=r-k-1 >= 1`,
`Kaddr=k+h=r-1`, `D=4P=2^{r+2}`, `z=1`, `exceptional=(m==1)`,
`dimG=2mP`, `dimH=mP`, `dimJ=m(2b)=m(P-2)`, `dim_profile=4mK`.

Implemented structurally in the streaming pipeline:

- **Source cycles.** `k` standard squarings from each base `Q_{2m}` cycle;
  source address bits `beta_0..beta_{k-1}` with causal cyclic positions.
- **Profile twins.** Selector `S={0}` (constant, matching
  `MersenneUniformInput` / `SourceUniformInput.selector 1`) for both twins
  `eps=0/1`, on the square of each source cycle.
- **Upper lifts and endpoint avoidance.** The `h` upper square choices are
  implemented lazily (`MersenneRawClock._level_cycle/_level_pos`) so that
  positions/vertices of the huge final `G=Q_{2mP}` need not be materialized.
  `upper_endpoints` implements the repeated `PairedArcTower.paired_tower`
  connector avoidance: each lift finds a vertex `w` in the parent clock's
  prescribed phase fiber (among 3 candidates of phase `target mod D`) avoiding
  both current twin arcs, builds the new twin arcs by the plus/minus lift
  formulas, and the final lift prescribes the full Mersenne `code_false`
  phase.  Base profile arcs start at phases 0,1,2 and lower lifts use target
  phase 0, matching the Lean induction.
- **Mersenne codes and exceptional branch.** `mersenne_code(Kaddr,
  exceptional, eps, address)` implements `MersenneCode.codeBits`: bit 0 =
  `beta_0`, bit 1 = `eps`, bits 2,3 fixed 0, bit 4 = `beta_1` or
  `beta_1 & !beta_0` when `m==1`, bits `j+3` = source branch `beta_j` for
  `j>=2`, and remaining high positions hold the `h` upper configuration bits.
  `code_true = code_false + 2`.  For `m=1` numeric codes may collide through
  bit 4 when `beta_0=1`; factors are still indexed by distinct `(address,
  eps)` and physical clocks distinguish them.
- **H association.** `hidx = 2^{Kaddr} f + 2^{Kaddr-1} eps + high(address)`
  where `high` packs address bits `1..Kaddr-1` (`SourceHostPartition.
  association` with `r=1`).  Total `m*2^{Kaddr} = mL` H factors on
  `H=Q_{mP}`, normalized to end at `0`.
- **J layers / labels.** `m*b` Hamilton cycles of `J=Q_{2mb}`, group `f`
  using labels `f*b..f*b+b-1`; general `b>1` uses the noncrossing stack
  matching per word and Hopcroft–Karp regular bipartite chord coloring.
- **Turn word / AAC / fold / fork.** Long turn word of period `2P`; fine word
  and marks; two folded cycles; fork at coarse column `P+3` in the common
  unflipped `h*` row with internal neighbors `2*(P+3)±1`.

### General r>=4 verification actually performed

- Parameter inequalities for `(r=4..8, m=1)` and `(r=4..6, m=2)`: `K` power
  of two, `4<=K<=P/4`, `h>=1`, `r+2<=2mK`, `D|R`, and exact folded length
  identity `|V(J)|(E+q)/2 = d*2^(n-r-1)`.
- Code-bit layout for `r=4..8,m=1`, `r=4..6,m=2,3`: exactly `r` free
  positions among `r+2`; fixed zeros at bits 2,3; special bit 4 rule; code
  arithmetic, injectivity for `exceptional=False`, and exceptional
  collision structure.
- Long word balance and disagreement positions for `P=8,16,32,64`;
  unmarked offsets `U_P={delta(P,eps,j)+2eps mod 4P}` are 8 distinct even
  residues and exhaust all even residues mod 16.
- **Actual lazy general construction for r=4,5,6 (m=1):** using real profile
  arrays (`M=Nsrc^2=65536`) and the lazy `h=1,2,3` upper-lift recursion:
  - all `P=16,32,64` factors build with endpoint phases matching
    `code_false/code_true mod D` (`D=64,128,256`);
  - the literal endpoint vertex sits at oriented index 1;
  - `oriented_cycle_at` / `oriented_position` inverse checks pass at sample
    indices up to the `2^32`-vertex `Q_32` G space without materializing G;
  - for r=4, random sample vertices (20) confirm the unique anchor owner
    property in every one of the 8 H association groups;
  - actual r=4 H and J layers: the 8 normalized `H=Q_16` factors (length
    65,536) and 7 `J=Q_14` Hamilton layers (`N=16,384, rJ=8,192`) partition
    all edges of `E(Q_16)` and `E(Q_14)` respectively.
- **Toy long-word fold/fork** with real `P=8` long word, `b=3` labels and
  actual `J=Q_6` layers (see d=15 section) verifies the fold/fork mechanics
  shared by general `b>1`.

**Not verified end-to-end for general r>=4:** the actual Q_62 stream
(minimum `n=62`, `num_paths=32`, path length `31*2^57`) and actual full
`G=Q_32` cycle arrays (4 billion vertices) are far beyond explicit
enumeration; the complete assembly code is structurally implemented and the
feasible local layers/endpoint/lazy-clock components are tested as above.
For `r>=7` with `m=1` the chosen minimal `K` gives `k>=3`, and more generally
for `r>=7, m>=2` the profile-stage array has `2^(4mK)` entries (e.g. `r=7,m=2`
has `K=4, k=2, 4mK=32`), which is already too large to materialize; only
parameters/arithmetic/code layout are exercised there.

---

## 4. Summary of verification status

| Case | Status |
|---|---|
| d=7, n=14 (m=1), 8 paths × 14,336 edges | **Fully built through streaming API and verified by `verifier.verify_paths`** |
| d=7, n=14 cuts at k=7168,1792,28; `as_array` both modes | Verified |
| d=7 arbitrary m construction | Uniform streaming code implemented; full local G/H/anchor layers verified for m=2 (`Q_16`); full Q_28 output not materialized |
| d=15 boundary | Full streaming assembly implemented (long P=8 word, phases, H=Q_8 association, J=Q_6, Hall b=3, fold, fork); actual G=Q_16 factors, H=Q_8 factors, anchor groups, long toy fine/fold/fork verified; full Q_30 not materialized |
| General Mersenne r>=4 | Full uniform streaming assembly implemented (source depth K, profile twins, h lazy upper lifts, Mersenne code/exception, endpoint avoidance, H/J association, long word, Hall/fold/fork); params/layout/offset tests plus actual lazy endpoint & inverse-clock tests for r=4,5,6, r=4 actual H=Q_16/J=Q_14 layers and anchor-group sample verified; full Q_62 not materialized |
| Default huge-output behavior | `MemoryError` guard when a single path exceeds `2^27` elements; override with `max_path_elements` if sufficient memory exists |
