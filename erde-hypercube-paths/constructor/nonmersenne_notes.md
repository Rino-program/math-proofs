# nonmersenne.py — general higher-weight non-Mersenne branch (§4 + §5)

## Public API

- `nonmersenne.py`
  - `extract_params(n, d) -> NonMersenneParams`
  - `iter_nonmersenne_paths(n, d, as_array=True) -> Iterator[Sequence[int]]`
    — streaming generator, one path at a time (recommended for `n=22,d=11`).
  - `nonmersenne_max_paths(n, d) -> list[list[int]]`
    — required eager API; converts every streamed path to a Python list.
  - Reusable building blocks:
    `anti_core`, `build_fine_data`, `RawGClock`, `OrientedGFactor`,
    `normalized_h_factors`, `JLayerCycle`, `build_j_layers`,
    `stack_noncrossing_matching`, `color_regular_bipartite_chords`,
    `fold_cycle`, `fork_open_cycles`.
- `test_nonmersenne.py` — unit/toy/block tests; `--partial` checks the first
  two paths of `d=11`; `--full` verifies all 46,137,344 edges of `Q_22`.
- `nonmersenne_notes.md` (this file).

## What is implemented

The full non-Mersenne branch for
`d = P + L + b`, `P=2^R`, `L=2^s`, `A=P/L=2^a`, non-Mersenne condition
`A>=4` or `(A==2 and b<=L-3)`, and `n=2*m*d`.

### §5 source/profile construction on `G = Q_{2mP}`

- Base Hamilton decomposition of `Q_{2m}` from `hamilton.hamilton_cycles`.
- Source squarings: `k = R-2` (the Lean formalization's maximal depth
  `K=P/4`), using the exact plus/minus square-tour formulas from
  `SourceClock` / `TwoBitFrontier` (the same formulas as `two_bit.py`).
- Profile stage: `Nsrc = 2^(e*2^k)` torus, selector
  `S={0}` for `a=1` (A=2) and `S={0,...,A/2-1} ∪ {A}` for `a>=2`,
  with `colorSet` complement for profile twin `epsilon=1`
  (`RawGClock._profile_arrays`).
- One upper square lift (`h=1`), giving `P` raw factors per base factor.
- Code decoding: bit `a` is the profile twin bit, the other `R-1` address
  bits use sparse positions `p(i)=i` for `i<a`, `p(i)=i+1` for `i>=a`;
  the last address bit is the upper-square choice.
- Reciprocal paired profile endpoint selection (`PairedArcTower` /
  `PairedArc.paired_lift`): parent profile arcs of length `A` in both twins;
  the phase fiber target is computed from the **false** code
  `code_false = code - eps*A`; the first of the three candidates
  `P*q+target` avoiding both arcs is chosen as `w`; its exact positions in
  both parent twin clocks (`tw0` in false, `tw1` in true) give the literal
  final raw endpoints `epf`, `ept`.
  The oriented clock uses local threshold position `z=2` (A>=4) or `z=1`
  (A=2), reversing twin 0 and keeping twin 1 forward, exactly as in
  `SourceCodeOrigins.orientedSource`.
- H factors: Hamilton decomposition of `Q_{2mL}`, rotated so every factor
  ends at physical vertex `0` (`HamiltonCommonLast.normalize` with
  `last=0`). The canonical H assignment is
  `hidx = L*f + (L/2)*eps + (code >> (a+1))`
  (`SourceHostPartition.association`).
- J factors: Hamilton decomposition of `Q_{2mb}`; each factor is rotated so
  physical vertex `0` is index 0 (`CubeCycle.pairedCube`), and the paired
  layers use indices `2t+b`. Matching A swaps `q -> q^1`; matching B maps
  even `q -> q-1 mod NJ` and odd `q -> q+1 mod NJ`, matching
  `PairedLayers.matchingA/matchingB`.

### §4 AAC / marks / folds

- Coarse torus of `K = N_G/A` columns and `B = 2^{2mL}` rows; turn word is
  the repeated anti-L pattern with column 0 flipped in rows `0..B-2`
  (`AACInduction.turnsAfter hK t (B-1)`).
- Coarse Euler orbit from state `(0,0,up)` under the port transition
  (`AACTransition.transition`); explicit expanded fine vertex sequence
  (`AACFineClock`), length `E=K*B*(A+1)`.
- Marks are fine vertices at horizontal offset `z` where the post-flip turn
  agrees with the next column (`AACMarkIntervals.IsMark`). The original fine
  indices of marks determine the first-mark cut (`AACFirstMarkCut`), the cut
  mark positions and gap lengths used by `AACFoldOrder`.
- Mark words are obtained by evaluating each factor's oriented G clock and
  assigned H clock at the mark positions; physical parity is bitcount parity
  of the encoded `G×H` vertex.
- Noncrossing pairing: deterministic stack reduction of the balanced
  opposite-parity mark word (replaces the proof's `Classical.choose` forest;
  any noncrossing perfect matching with the first bracket as active is legal
  for `LayerPartition` / `LayerSchedule`). The active chord is the chord
  containing occurrence 0; its closing occurrence is the unique selector
  `true` entry.
- Labels: for each base factor `f` group of `P` words, the chord multigraph is
  `b`-regular bipartite on physical `G×H` vertices. It is edge-colored by
  repeated perfect matchings (Hopcroft–Karp) into local colors `0..b-1`,
  mapped to global J-cycle labels `f*b + local`. `b=1` is the trivial case.
- Numeric fold (`AACFoldClock` + `LayerPartition`): for each J half-index
  `t` and chronological mark `j`, emit the arrival vertex, then the gap
  departure vertices `k=0..gapLength_j-1`; arrival J values are obtained by
  applying the layer matching involutions of the previous marks, with
  selector `true` at the active chord's closing occurrence. Output colors 0
  and 1 are the two folded cycles.
- Fork opening:
  - Buffered A>=4: common vertex is `(mark 1, J=0)`; in each output cycle
    its unique non-J (base-block) neighbour is the exclusive neighbour.
  - Isolated A=2: common vertex is the grid vertex `(column b+1,
    last H row B-1, J=0)`; the exclusive neighbour in each cycle is the
    unique neighbour whose G oriented position is `1 mod A` (internal
    offset-1 vertex).
  - `ForkPair` path order: `path_false = [w] + C[0],C[L-1],...,C[1]`,
    `path_true = [v] + D[0],D[L-1],...,D[1]`.

## Verification performed

### Unit tests (`python test_nonmersenne.py`, ~7.5 s)

- Parameters for `d=11,13,27`; rejection of Mersenne `d=7,15` and badly
  dividing/non-three-one inputs.
- Anti-L agreement pattern equals `i mod L < b` for several `(L,b)`.
- Toy coarse orbit + fine traversal lengths, mark counts, gap partitions.
- Stack noncrossing matching on 200 random balanced words: opposite parity,
  perfect, noncrossing, `mate0` consistent.
- Hall coloring on random `b`-regular bipartite graphs `b=1..4`, plus a
  parallel-edge multigraph test; every vertex receives each color once.
- Toy folded cycles on a genuinely cube-embedded torus:
  - buffered `K=8,A=4,B=4,L=2,b=1,z=2` (G-cycle length 32 on `Q_5`,
    H/J `Q_2`): folded cycles simple, cube edges, edge-disjoint, and their
    union equals the complete local input host edge set; fork paths simple
    of length `L` and partition the two cycles' edges.
  - isolated `K=16,A=2,B=4,L=4,b=1,z=1`: same complete host and fork checks
    with the isolated grid anchor rule.
  - multi-layer toy with two `Q_4` J cycles and chord-dependent labels
    (active label 1): complete local host edge partition still holds.
- Actual `d=11` blocks: all eight G factors partition all 524,288 edges of
  `Q_16`; H normalization and association; the eight b=1 mark words are
  balanced and cover every one of the 1,048,576 `G×H` vertices exactly once.
- Actual `d=13` (A=2 singleton selector) blocks: all eight G factors
  partition `E(Q_16)`; grid representative counts per eps-group match the
  anchor-group prediction (`2` factors per vertex).

### Full streaming check for `(n,d)=(22,11)`

`python test_nonmersenne.py --full` builds every path through the streaming
generator and validates simplicity and cube adjacency, and records all
canonical edge ids in a 5.8 MB bitset. Result:

```
FULL d=11 verification OK: 16 paths, 46137344 edges
```

Each path has length `M_d = 11 · 2^18 = 2,883,584`; the 16 paths partition
every edge of `Q_22` exactly once. The run took about 4 minutes.

## Assumptions / choices

- `hamilton.hamilton_cycles(dim)` returns `dim/2` undirected Hamilton cycles
  of `Q_dim` (the repository's `hamilton.py`; not modified here).
- The source depth is the Lean formalization's `K=P/4` choice
  (`k=R-2`, `h=1`), which is valid for all non-Mersenne parameters with
  `R>=3`.
- For H factors the common last physical vertex is chosen as `0`, matching
  `SourceUniformInput.input`'s `last = 0`.
- The J Hamilton decomposition is indexed `0..mb-1` in the order returned by
  `hamilton_cycles(2mb)`; group `f` uses labels `f*b..f*b+b-1`.
- The chosen noncrossing matching (stack reduction) and Hall matching colors
  need not be identical to the proof's `Classical.choose` objects; all
  downstream theorems only require valid noncrossing pairings and a proper
  bipartite edge coloring.
- No SAT, search or hardcoded path data is used.

## Known limitations / not verified end-to-end

- `n=22,d=11` is fully verified via the streaming API. The eager
  `nonmersenne_max_paths(22,11)` would materialize 46M Python ints (~1.5+
  GB) and is intentionally left for callers with enough memory; use
  `iter_nonmersenne_paths`.
- The isolated boundary `d=13,n=26` has `E=25,165,824` and paths of length
  `54,525,952` (872M edges total). Its G-clock blocks and its fold/fork logic
  are tested at unit/toy scale and its G factors on `Q_16`, but no full
  `n=26` stream was run due to scale.
- The general `b>1` Hall-coloring assembly is implemented, and the coloring
  and multi-layer fold components are tested on small/random/toy instances.
  The smallest genuine `b>1` non-Mersenne parameter is `d=27` (e.g. `n=54;
  dimG=32`), which is far beyond explicit enumeration.
- Memory in `iter_nonmersenne_paths` is dominated by the compact fine arrays
  (`E` entries), G-cycle arrays (`2^{dimG}` per active factor), one group's
  mark words, and two current folded cycles. It is practical for `d=11`
  (~tens of MB) and not intended for the astronomically larger coefficients.
