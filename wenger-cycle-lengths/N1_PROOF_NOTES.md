# Wenger conjecture for n = 1: literature status, exact constructions, and gaps

Date of investigation: 2027-01-02.
Scope: only the case n = 1 of the Wang–Lazebnik–Thomason cycle-length
conjecture for Wenger graphs (arXiv:2612.38329).

## 0. Executive summary

- **No complete general proof for all prime powers q was found in the
  literature as of 2027-01-02.**  What is known in the literature is:
  - for **prime q >= 3**, Wang (2017) proves all half-lengths
    `3 <= k <= q^2` (so the whole n=1 conjecture, and even k=5);
  - for **all prime powers q >= 3**, Yang–Cai–Zhang–Sun (2026),
    Proposition 3.5, prove all half-lengths `4 <= k <= 2q+1`
    (including k=5);
  - for **all sufficiently large prime powers q** (fixed n=1), Yang
    et al. (2026), Theorem 1.2, prove the full range `4 <= k <= q^2`,
    `k != 5`, but the threshold Q(1) is not explicit;
  - the remaining case in the literature is therefore, in particular,
    composite prime powers `q = p^e`, `e >= 2`, for the range
    `2q+2 <= k <= q^2` below the (unspecified) asymptotic threshold.
- **k = 5 (10-cycles) DOES exist for W_1(q) for every q >= 3.**  We give
  an explicit construction below (also covered by Yang et al.,
  Proposition 3.5).  The exclusion `k != 5` in the uniform conjecture is
  redundant for n=1; we make no claim here about its precise origin for
  n >= 2.
- **New elementary partial construction:** for every prime power q >= 3
  and every `3 <= k <= q`, W_1(q) has a simple 2k-cycle (tangent-line
  construction in Lemma 2 below).  Together with the known `2q+1` range
  this does not improve the published range, but the proof is uniform
  and elementary.
- The general n=1 conjecture remains **open** in the literature; we did
  not complete a proof for all `q = p^e`, `e >= 2`.

Small computational checks used below are O(q^2) or O(q^3)-tiny and were
run only for q <= 11; no CP-SAT/SAT/long job was started.

---

## 1. Exact model of W_1(q) (important correction)

Let `F_q` be the field of order q.  Vertices of W_1(q) are two copies of
F_q^2:
- point-side `(a,b)`, which we interpret as the **nonvertical affine
  line** `L_{a,b}: y = a x - b` (equivalently `y = a x + c` with
  `c = -b`);
- line-side `[x,y]`, which we interpret as the **affine point**
  `(x,y)`.

Adjacency `(a,b) ~ [x,y]` iff `y = a x - b`, exactly the incidence
relation in AG(2,q).

Thus W_1(q) is the Levi (incidence) graph of **all points of AG(2,q)
and all q^2 nonvertical lines**; equivalently, it is the incidence graph
of AG(2,q) with one parallel class (the q vertical lines) deleted.  It
is **not** the full Levi graph of AG(2,q): the full affine plane has
`q^2+q` lines, while W_1(q) has only `q^2` line vertices, and its
point-side degree is q, not q+1.  Projectively, choose a line L and a
point P on L in PG(2,q); deleting all q+1 points on L and all q+1 lines
through P (including L) leaves the Levi graph of W_1(q): q^2 points,
q^2 lines, and degree q on both sides.  (Deleting only one point at
infinity and the q+1 lines through it is not the right description.)

Consequently:
- a simple cycle of length 2k in W_1(q) is equivalently a cyclic
  sequence of k distinct affine points `P_1,...,P_k` and k distinct
  nonvertical lines `L_1,...,L_k` with `P_i, P_{i+1} in L_i`
  (indices mod k);
- equivalently, a cyclic sequence of k distinct nonvertical lines
  `L_1,...,L_k` such that consecutive lines are nonparallel and their
  k consecutive intersection points are all distinct.

Two points with the same x-coordinate do **not** have a common neighbor
in W_1(q) (their connecting line is vertical and is absent), which is
the main source of obstructions in constructions.

---

## 2. Literature search (2027-01-02)

### 2.1 Searches performed

- arXiv API (`export.arxiv.org/api/query`):
  - `all:"Wenger graph"` and `all:"Wenger graphs"` (40 latest hits,
    sorted by date);
  - `all:"linearized Wenger graphs"`;
  - `all:pancyclic AND all:"projective plane"`;
  - `all:pancyclic AND all:"affine plane"`;
  - `all:"cycle spectrum" AND all:"incidence graph"`;
  - `all:Hamiltonian AND all:"incidence graph" AND all:plane`;
  - `all:"incidence graph" AND all:"affine plane" AND all:cycle`;
  - `all:"Levi graph" AND all:pancyclic`;
  - `all:"Harmonious sequence" AND all:group`.
  URLs, e.g.:
  `http://export.arxiv.org/api/query?search_query=all:%22Wenger%20graph%22&max_results=40&sortBy=submittedDate&sortOrder=descending`
  (returned 10 entries; the only 2026 item after 2612.38329 was
  unrelated).
- OpenAlex API title/abstract search:
  - `Wenger graph cycle`, `pancyclic incidence graph`,
    `pancyclic Levi graph`, `cycles incidence graph projective plane`,
    `Hamiltonian incidence graph affine plane`,
    `cycle lengths incidence graph finite plane`,
    `bipancyclic bipartite graph`, `transversal design incidence graph
    cycles`, `punctured affine plane incidence graph`, etc.
- Semantic Scholar / Crossref metadata queries for the papers below.
- direct arXiv/journal pages and PDF text extraction for
  arXiv:2612.38329v1, arXiv:1412.0179v1, arXiv:2408.16207v1,
  arXiv:1211.6146v1.

### 2.2 Key papers and exact statements

1. **F. Yang, H. Cai, C. Zhang, Q. Sun**, "On the cycle-length
   conjecture for Wenger graphs over sufficiently large finite fields",
   arXiv:2612.38329v1, submitted 2026-12-23.
   URL: https://arxiv.org/abs/2612.38329v1
   (PDF: https://arxiv.org/pdf/2612.38329v1).
   - Conjecture 1 (Wang–Lazebnik–Thomason): for q prime power, q >= 3,
     `1 <= n <= q-1`, cycles of every length 2k with
     `4 <= k <= q^{n+1}`, `k != 5`.
   - Theorem 1.1: for all `q = p^e >= 3`, `1 <= n <= q-1`, cycles for
     every `4 <= k <= (2q+1) q^{n-1}`, `k != 5`, and Hamiltonicity.
   - Theorem 1.2: for every fixed n >= 1 there exists Q(n) such that
     for every prime power q >= Q(n), the full range
     `4 <= k <= q^{n+1}`, `k != 5`, holds.
   - For n = 1, Theorem 1.1 gives `4 <= k <= 2q+1`.  The actual proof
     (Proposition 3.5) constructs cycles for **every**
     `4 <= k <= 2q+1`, including k=5, for all prime powers q >= 3.
   - Section 1 literature summary states:
     "Since the linearized Wenger graph L_1(q) is W_1(q), Wang [19]
     also proved, for p >= 3, that W_1(q) contains a 2k-cycle for every
     `3 <= k <= p^2`; in particular, W_1(p) is completely covered for
     every odd prime p."
     Here q = p^e and p is the characteristic prime.  Thus for q = p
     prime, p >= 3, Wang's result covers the entire range
     `3 <= k <= q^2`.
   - Concluding remarks: "The main remaining problem is to remove the
     sufficiently-large-field restriction."  No v2 as of 2027-01-02.
   - Their proof in the n=1 finite-field bridge (Lemma 4.2) reaches
     roughly the lower half of the range via switching/detours, and
     the top range is left to the spectral Hamiltonicity criterion
     (Lemma 4.6/Corollary 4.7), whose constants are not explicit.
2. **Y. Wang**, "On some cycles in linearized Wenger graphs",
   Discrete Math. 340 (2017), 2782–2788.
   DOI: https://doi.org/10.1016/j.disc.2017.08.013
   (bronze open access; publisher PDF was not retrieved by our
   automated fetch, but the result is quoted explicitly in
   arXiv:2612.38329v1).
   Result used: for p >= 3, W_1(q) (and L_m(q)) has a 2k-cycle for
   every `3 <= k <= p^2`; in particular W_1(p) is fully covered for
   every odd prime p.
3. **Y. Wang, F. Lazebnik, A. Thomason**, "On some cycles in Wenger
   graphs", Acta Math. Appl. Sin. Engl. Ser. 36 (2020), 492–502.
   DOI: https://doi.org/10.1007/s10255-020-0927-2
   (green open access record at Cambridge Apollo,
   https://doi.org/10.17863/cam.52337).  According to the summary in
   arXiv:2612.38329v1, they extended the range for n >= 2 to
   `4 <= k <= 4p+1`, `k != 5`, p >= 3, with further
   parameter-dependent ranges.
4. **X. Cao, M. Lu, D. Wan, L.-P. Wang, Q. Wang**, "Linearized Wenger
   graphs", arXiv:1412.0179v1, 2014 (Discrete Math. 338 (2015),
   1595–1602).
   URL: https://arxiv.org/abs/1412.0179v1
   Defines L_m(q); L_1(q) = W_1(q).  Its spectral computation gives
   the exact spectrum of W_1(q): singular values `q` (once), `sqrt(q)`
   (with multiplicity q^2-q), and 0 (multiplicity q-1); equivalently the
   bipartite adjacency spectrum is `±q`, `±sqrt(q)`, `0`.
5. **J. Peabody, O. Vega, J. White**, "Cycles, wheels, and gears in
   finite planes", arXiv:1211.6146v1, 2012.
   URL: https://arxiv.org/abs/1211.6146v1
   This concerns embeddings of abstract cycles/wheels/gears into the
   **point graph / geometric plane**, not cycle lengths in the Levi
   graph; it does not give the Wenger n=1 statement.
6. Searches for `"pancyclic incidence graph"`, `"pancyclic Levi graph"`,
   `"Hamiltonian incidence graph affine plane"` returned no theorem
   covering the cycle spectrum of the Levi graph of AG(2,q) minus a
   parallel class.  General bipancyclicity criteria found are degree/
   spectral conditions for arbitrary bipartite graphs (e.g. survey
   hits in OpenAlex) and do not apply directly to the q-regular graph
   W_1(q) on 2q^2 vertices, whose degree q is only about sqrt(|V|).
7. **Harmonious sequences** (used only in exploratory attempts, not in
   a completed proof):
   - R. Beals, J. A. Gallian, P. Headley, D. S. Jungreis,
     "Harmonious groups", J. Combin. Theory Ser. A 56 (1991),
     189–206, DOI: https://doi.org/10.1016/0097-3165(91)90034-E.
   - M. Javaheri, L. de Wolf, "Harmonious sequences in groups with a
     unique involution", arXiv:2408.16207v1 (2024),
     https://arxiv.org/abs/2408.16207; its introduction records:
     "All odd groups are harmonious. All abelian groups except the
     elementary 2-groups and groups with a unique involution are
     harmonious."
   In particular the additive group of F_q for odd q is harmonious,
   while the additive group of F_q for even q is an elementary
   2-group and is not.

### 2.3 Literature status conclusion

As of 2027-01-02, the n=1 case of the Wenger cycle-length conjecture is:
- **proved** for q prime (q >= 3) by Wang (2017);
- **proved for all q for half-lengths up to 2q+1** by Yang et al. (2026);
- **proved for all sufficiently large prime powers q** by Yang et al.
  (Theorem 1.2), with non-explicit threshold;
- **not proved in the literature for all composite prime powers
  q = p^e, e >= 2, in the middle-to-upper range**, and the authors of
  arXiv:2612.38329 explicitly list removal of the large-field
  restriction as the main remaining problem.
No later paper resolving this was found by arXiv/OpenAlex searches on
2027-01-02.

---

## 3. Exact elementary constructions

All lines below are nonvertical, so all vertices lie in W_1(q).

### Lemma 1 (10-cycles exist for all q >= 3)

Let q >= 4 be any prime power and choose `c in F_q \ {0, 1, -1}`
(such a c exists since q >= 4; in characteristic 2, `-1 = 1`, so only
0 and 1 are forbidden).  Consider the five lines
```
L1: y = 0
L2: y = x
L3: y = 1
L4: y = x + 1
L5: y = c x + c + 1.
```
Their consecutive intersection points are
```
P1 = L5 ∩ L1 = ( - (c+1)/c, 0 )
P2 = L1 ∩ L2 = ( 0, 0 )
P3 = L2 ∩ L3 = ( 1, 1 )
P4 = L3 ∩ L4 = ( 0, 1 )
P5 = L4 ∩ L5 = ( c/(1-c), 1/(1-c) ).
```
Proof of validity:
- The slopes are `0, 1, 0, 1, c`; cyclically consecutive slopes are
  distinct because c != 0,1.
- The lines are distinct: the two slope-0 lines have intercepts 0,1;
  the two slope-1 lines have intercepts 0,1; L5 has slope c distinct
  from 0,1.
- The points are distinct:
  P2 and P4 are distinct; P3=(1,1) differs from P1,P2,P4 by y or x;
  P5 has y = 1/(1-c) != 0 (c != 1), so P5 differs from P1,P2;
  P5 != P4 since x(P5)=0 would force c=0;
  P5 != P3 since y(P5)=1 would force c=0;
  P1 != P2 since x(P1)=0 would force c=-1.
Thus `P1-L1-P2-L2-P3-L3-P4-L4-P5-L5-P1` is a simple 10-cycle in W_1(q).

For q = 3, the following explicit five lines work:
```
L1: y = 0,   L2: y = x,   L3: y = 1,
L4: y = x + 2,   L5: y = 2x + 2
```
with consecutive intersection points
`(2,0), (0,0), (1,1), (2,1), (0,2)`, all distinct in F_3^2.

Hence **W_1(q) has a 10-cycle for every prime power q >= 3**.  This
also agrees with Proposition 3.5 of arXiv:2612.38329 (which covers
`4 <= k <= 2q+1`, including k=5).  The exclusion `k != 5` in the
conjecture is therefore unnecessary for n=1; we do not assert an origin
for the exclusion in the n >= 2 statement here.

### Lemma 2 (tangent-line cycles of every half-length 3 <= k <= q)

Let r satisfy `3 <= r <= q`, and let `m_1,...,m_r` be any r distinct
elements of F_q.  Define the r lines
```
L_i : y = m_i x + m_i^2       (i = 1,...,r).
```
Then these r lines form a simple 2r-cycle in W_1(q).

Proof.  The lines are distinct (distinct slopes).  For `a != b`, the
intersection of `L_a` and `L_b` is
```
L_a ∩ L_b = ( -(a+b), -ab )
```
(valid in every characteristic: in char 2, `-(a+b)=a+b`, and
`-ab=ab`).  Let `P_i = L_{i-1} ∩ L_i` with indices mod r.  If
`P_i = P_j`, then the two unordered pairs `{m_{i-1}, m_i}` and
`{m_{j-1}, m_j}` have the same sum and product, hence are equal
(they are the two roots of the same monic quadratic over F_q).
For r >= 3, the unordered pairs of consecutive entries of a cyclic
sequence of r distinct elements are the edges of a simple r-cycle and
are therefore all distinct.  Thus the points `P_i` are distinct, and
consecutive lines are nonparallel.  QED.

Corollary: for every prime power q >= 3, W_1(q) has simple 2k-cycles
for every `3 <= k <= q`.  (k=5 for q=5,7,... is also covered here; for
q=3,4 Lemma 1 supplies k=5 separately.)

### Lemma 3 (known published ranges, for reference)

- (Yang–Cai–Zhang–Sun, Proposition 3.5 / Theorem 1.1) For every prime
  power q >= 3, W_1(q) has a simple 2k-cycle for every
  `4 <= k <= 2q+1` (indeed their proof includes k=5).
- (Wang 2017) For p >= 3 and q = p^e, W_1(q) has a 2k-cycle for every
  `3 <= k <= p^2`; for q = p prime this is the full range
  `3 <= k <= q^2`.
- (Yang et al., Theorem 1.2) For every fixed n (in particular n=1),
  there is Q(n) such that for every prime power q >= Q(n), W_1(q) has
  a simple 2k-cycle for every `4 <= k <= q^2`, `k != 5`.
- (Existing certificates `RESULT_SMALL_GRAPHS.md`) All k in the
  conjectured range for the 14 local graphs
  W_2(4), W_2(5), W_1(7), W_1(8), W_1(9), W_1(11), W_3(4), W_1(13),
  W_2(7), W_2(8), W_1(17), W_3(5), W_2(9), W_1(19).
  - For n=1: local certificates cover W_1(7), W_1(8), W_1(9), W_1(11),
    W_1(13), W_1(17), W_1(19).  Of these W_1(8), W_1(9) are composite
    prime powers; the others have prime q.  W_1(4) is composite and was
    verified in the external nontheorems table (not in the local JSON
    certificates); W_1(5) has prime q and is covered by Wang (2017).
  - For n>=2: the local finite verifications W_2(4), W_2(5), W_2(7),
    W_2(8), W_2(9), W_3(4), W_3(5) cover lengths outside the range of
    Theorem 1.1 for the corresponding (n,q); these are n>=2
    verifications, not consequences of the prime-q n=1 theorem.

---

## 4. Attempts toward the general composite prime-power case (not complete)

The following are the main approaches tried; none yielded a proof for
all `q = p^e`, `e >= 2`, and the range up to q^2.

### 4.1 Ear insertion (cycle growth by 1)

If a simple 2k-cycle C has an edge `A-B` (line L) and an unused point
Q such that QA, QB are nonvertical, distinct, and both unused lines,
then replacing L by QA and QB gives a simple 2(k+1)-cycle ("ear").
This is the natural inductive way to grow from small cycles to q^2.
Obstructions:
- counting incidences gives a sufficient condition: an unused point
  lying on no used line exists when `q^2-k > k(q-2)`, i.e. roughly
  `k < q+2`.  This is sufficient, not necessary, and is far too small
  for the desired range;
- even when such points exist, consecutive ear insertions can get
  stuck.  A tiny greedy experiment for q=5 and q=7 (random choices,
  < 1 second, not a certificate) always stalled around 20-22 of 25 and
  41-46 of 49 half-length, respectively, showing that a naive ear
  lemma is false.
No proof of a structural ear-existence lemma for all k < q^2 was found.

### 4.2 Block/row constructions and the additive-exponent obstruction

One can try to make a cycle as a concatenation of q (or r) blocks of
lines
```
L_{m}^{(t)} : y = m x + m^2 + t
```
using a harmonious ordering of slopes and vertical translates t.
For q odd this gives nice base cycles and translates (and a harmonious
sequence exists for all odd q by Beals et al.), and for q prime it is
essentially the source of explicit Hamiltonicity.  For q = p^e with
e >= 2, the additive group (F_q,+) has exponent p < q; an arithmetic
progression of length q with nonzero step does not exist.  In
particular:
- q blocks with constant boundary slope require t_{i+1}-t_i = delta
  constant with q*delta = 0 and all t_i distinct, impossible for
  e >= 2 since q*delta = 0 in F_q holds automatically but the orbit of
  +delta has length p < q;
- with only two possible increments (row lengths q and q-1), the
  visited t-values lie in an F_p-subspace of dimension <= 2, so cannot
  be distinct for q >= p^3 (and similarly for near-Hamilton
  deficiencies < e).
These are genuine obstructions to simple row/block concatenations,
not just missing details.

### 4.3 Harmonious sequence / tangent translates

For odd q, a harmonious ordering `m_0,...,m_{q-1}` of F_q (all adjacent
cyclic sums distinct) makes the q lines `y = m_i x + m_i^2` a 2q-cycle
whose q intersection points have q distinct x-coordinates, and then
the q vertical translates partition points/lines into q disjoint
2q-cycles.  For even q, the additive group is an elementary 2-group
and is not harmonious (Beals et al.; Javaheri–de Wolf), though for
q >= 8 we found random q-line cycles with distinct x-coordinates easily
(not a proof for all even q).
The missing step is merging translates (or directly sequencing them)
while keeping all vertices distinct.  For the tangent family
`y = m x + m^2 + t`, incidence between point P_i^(t) and line
L_m^(s) is equivalent to
```
t - s = (m - m_{i-1})(m - m_i).
```
Simple 2-switches between vertical translates can fail systematically
for special slope orders; e.g. for q=5 with the natural order
0,1,2,3,4 we checked directly that no 2-switch of two component cycles
exists using this formula.  Other base curves/orders may work, but we
did not find a uniform construction covering the top range.

### 4.4 The Cayley-digraph quotient of Yang et al.

For n=1 Yang et al. contract a perfect matching M_0 of W_1(q); the
contracted digraph D is a Cayley digraph on a group G of order q^2
(abelian; for odd p isomorphic to (F_q^2,+)) with connection set of
size q-1.  For odd p, in additive coordinates a directed k-cycle of D
corresponds to a sequence `c_1,...,c_k in F_q^*` with
```
sum c_i = 0,        sum_{i<j} c_i c_j = 0
```
(equivalently sum c_i = sum c_i^2 = 0 for odd characteristic) and
distinct partial sums.  This is a very useful source of cycles, but it
cannot by itself prove the n=1 conjecture:
- for q=3 the conditions force k to be divisible by 3 (small check),
  whereas W_1(3) has cycles of all lengths 4..9 (e.g. k=4,5,7,8 are
  not represented by D-cycles using M_0);
- for q=7 there is no length-4 D-cycle with these equations (checked
  by complete small enumeration of 6^4 tuples), although W_1(7) has
  an 8-cycle (local certificate).
So cycles not alternating with a single perfect matching are needed.

### 4.5 Spectral and switching methods

The published proof of Yang et al. already reaches all k for
sufficiently large q (using Lemma 4.2 switching for the lower part and
the spectral criterion for the top range).  Reproducing this with an
explicit small threshold would require making the constants in
Lemma 4.2/4.6 explicit; the threshold is not given in the paper, and
the switching construction itself only reaches about half the range
with detours.  No finite list of remaining small q was extracted.

---

## 5. Remaining gap

In the literature, the general n=1 conjecture remains open in the
following combined range:
- q = p^e, e >= 2 (i.e. q is not prime), below any valid asymptotic
  threshold from Theorem 1.2;
- half-lengths `2q+2 <= k <= q^2` (with k=5 already explicitly
  constructed above, so the only excluded value is no longer an issue
  for n=1).
(Some small composite prime powers, e.g. q=4,8,9, are already covered
by finite verification as noted above.)

A complete proof would follow, for example, from either:
1. an explicit construction for every `k` in that middle/top range for
   all prime powers q, or
2. an explicit version of the switching + spectral argument with a
   threshold small enough that all smaller composite prime powers can be
   covered by finite certificates (locally W_1(8), W_1(9) are verified;
   W_1(4) is in the external nontheorems table; W_1(5) has prime q and is
   covered by Wang 2017).
No such proof was found or completed here.

## 6. Reproducibility / small checks

- All formulas in Lemmas 1 and 2 were checked for q = 4, 5, 7, 8, 9, 11
  using the field tables in `wenger_prime_power.py` for q=4,8,9 and
  modular arithmetic for prime q=5,7,11 (a single Python process, well
  under one second).
- No files other than this note were created or modified.
