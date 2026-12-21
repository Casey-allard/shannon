# Degree-4 clique-localizer / NPA reduced formulation (clean-room spec)

Worker `qd-p1-w01`, Pod 1 (`pod1_quantum_upper`), shared task `task-35`,
campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`.

This document reconstructs the degree-4 `2x2` clique-localizer upper-bound
model for `alpha*(C7 (strong) C7)` from the graph/operator definitions.  All
combinatorial and exact-rank numbers below are recomputed by
`scripts/build_reduction_spec.py` (stdlib only, no prior-campaign imports) and
saved in `outputs/reduction_spec.json`; `scripts/analyze_inequality_redundancy.py`
adds an LP-based literal redundancy split in
`outputs/inequality_redundancy.json`.

## 1. Graph, confusability, automorphism group

- `G = C7 (strong product) C7`, vertex set `V = Z_7 x Z_7` (49 vertices),
  index `7*x + y` for `(x,y)`.
- Two vertices `u,v` are **confusable** iff they are equal or adjacent:
  `u ~ v  <=>  max(norm7(v0-u0), norm7(v1-u1)) <= 1`,
  where `norm7(t) = min(t mod 7, (-t) mod 7) in {0,1,2,3}`.
  Each vertex has closed neighbourhood equal to a `3x3` grid (9 vertices, 8
  neighbours); `|E| = 196`.
- The maximal cliques are the 49 `2x2` squares
  `Q(x,y) = {(x,y),(x+1,y),(x,y+1),(x+1,y+1)}`.  Exhaustive check of all
  `C(49,4)` 4-subsets finds exactly these 49 cliques.
  Representative: `Q0 = {(0,0),(0,1),(1,0),(1,1)}`.

### Automorphism group

`Aut(G) = D7 wr S2 = (D7 x D7) : S2`, order `2 * 14^2 = 392`, realised as the
affine maps (all arithmetic mod 7)

```
t = (sw, s1, s2, c1, c2):
  sw=0: (x,y) -> (s1*x + c1, s2*y + c2)
  sw=1: (x,y) -> (s1*y + c1, s2*x + c2)
```

with `sw in {0,1}`, `s1,s2 in {+1,-1}`, `c1,c2 in Z7`.

Explicit generators used for permutation closure:

```
rot_x : (x,y) -> (x+1, y)       (0, 1, 1, 1, 0)
refl_x: (x,y) -> (-x,  y)       (0,-1, 1, 0, 0)
rot_y : (x,y) -> (x, y+1)       (0, 1, 1, 0, 1)
refl_y: (x,y) -> (x, -y)        (0, 1,-1, 0, 0)
swap  : (x,y) -> (y, x)         (1, 1, 1, 0, 0)
```

Checks performed in `build_reduction_spec.py`:

1. BFS closure of these 5 permutations on 49 vertices has exactly **392**
   elements and equals the set of all 392 affine maps above.
2. Every generator and every closure element preserves adjacency exactly.
3. Independent full-automorphism count: all 4-cliques are the 49 squares;
   fixing `Q0` pointwise, 1-WL colour refinement is discrete (pointwise
   stabilizer is trivial); testing the 24 permutations of the 4 vertices of
   `Q0` gives exactly 8 extendable permutations (`D4(Q0)`).  Hence
   `|Aut| = 49 * 8 = 392`, with no extra automorphisms.

### Orbits under Aut

| set | orbit count | orbit sizes (multiplicity) | stabilizer orders (multiplicity) |
|---|---:|---|---|
| vertices | 1 | 49 (1) | 8 (1) |
| unordered pairs (with repetition) | 10 | 49 (1), 98 (6), 196 (3) | 8 (1), 4 (6), 2 (3) |
| ordered pairs | 10 | 49 (1), 196 (6), 392 (3) | 8 (1), 2 (6), 1 (3) |
| maximal 4-cliques | 1 | 49 (1) | 8 (1) |

The representative orbits are indexed by the 10 sorted displacement classes

```
ORBITS = [(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
```

with displacement-orbit sizes `|O_d|` (number of ordered difference vectors)

```
[1, 4, 4, 4, 4, 8, 8, 4, 8, 4]      (sum = 49).
```

The closed-neighbourhood displacement classes are `CLOSED = {d0, d1, d4}`
corresponding to `(0,0), (0,1), (1,1)`: these are exactly the confusable
pairs (including equality).  `outputs/reduction_spec.json` lists every orbit
representative in coordinates and every stabilizer element as an affine
5-tuple.

The point stabilizer of `(0,0)` and the setwise stabilizer `D4(Q0)` of the
square `Q0` both have order 8 and act on `C^49` with the same D4 character
decomposition.  Character averages give the irrep multiplicities

```
             A1   A2   B1   B2   E
D4 on C^49:  10    3    6    6   12     (dimension check 10+3+6+6+2*12 = 49)
```

(D4 fixed-point counts: identity 49, central `r^2` 1, two quarter-turns 1,
four reflections 7.)  `D4(Q0)` on ordered vertex pairs has **325** orbits,
with size histogram `1^1, 4^48, 8^276` and stabilizer orders `1^276, 2^48,
8^1`; reps and sizes are in the JSON.

## 2. Protocol and moments

Let `m` be the number of messages (`m = 11` is the target case), and let
`sites = {(i,u) : i in [m], u in Z7^2}`, `M = 49 m` (= 539 at `m=11`).

An unrestricted entanglement-assisted protocol of local dimension `d`
consists of Hermitian PSD operators

```
H >= 0,  Tr H = 1,
A_i^u >= 0        (i in [m], u in Z7^2),
sum_{u in Z7^2} A_i^u = H     for every message i,
A_i^u A_j^v = 0   whenever i != j and u ~ v (u and v confusable).
```

Write `A_a = A_i^u` for a site `a=(i,u)`.  Since `Tr H = 1` and `H >= 0`,
`0 <= H <= I`.  Normalised trace: `tau(X) = Tr(X)/d`, so `tau(1) = 1`,
`tau(H) = 1/d`, `tau(H) <= 1`.  Moments are `tau(w)` for noncommutative
words `w` in the `A_a`, with traciality `tau(XY) = tau(YX)` and Hermiticity
`tau(w^*) = conj(tau(w))`.

### Degree-4 moment matrix

Let `W_2` be the set of words of degree `<= 2`:
`W_2 = {1} union {A_a} union {A_a A_b}` (ordered pairs of sites).
The full degree-4 NPA moment matrix is the PSD matrix indexed by `W_2`

```
M^(2)[w,w'] = tau(w^dagger w')        (entries have degree <= 4),
```

subject to the tracial/Hermiticity relations and the protocol zero-product
identities.  A degree-4 localizing matrix for a PSD degree-2 operator `P` is
the compression

```
L_P[w,w'] = tau(w^dagger P w'),       w,w' in W = span{1, A_a},
```

which is PSD (Gram matrix of `P^{1/2} w`) and is a principal submatrix of
`M^(2)` after restricting to the degree-2 words `P w`.  The **clique-localizer
model is the minimal lift** that imposes only the localizers generated by a
2x2 clique; it is weaker than (a subcone of) the full degree-4 NPA SDP.

## 3. Degree-3 baseline variables (392 real parameters at m=11)

The old degree-3 NPA-2 system is kept as a subsystem.  Its S_m x Aut invariant
real variables are:

1. **Level 1 (1 parameter):**
   `p = tau(A_a)` for any site `a` (S_m x Aut transitive).
2. **Level 2 (20 parameters, 10 + 10):** for each displacement class
   `d in ORBITS`, with ordered vertex pairs `(u,v)` in class `d`:
   ```
   a_d = tau(A_{(i,u)} A_{(i,v)})        (same message),
   b_d = tau(A_{(i,u)} A_{(j,v)})        (different messages i != j).
   ```
   For `d in CLOSED = {d0,d1,d4}` (confusable vertices), `b_d = 0` is imposed
   as an equality (zero-product rule, 3 rows).  By symmetry
   `S_a := sum_d |O_d| a_d = tau(A_a H)` and
   `S_b := sum_d |O_d| b_d = tau(A_a H)` coincide; the row `S_a = S_b` is
   included.
3. **Level 3 (371 real parameters):** third moments `tau(A_a A_b A_c)` modulo
   `S_m x Aut`, trace cyclic rotation and Hermiticity.  Let `VO = 325` be the
   number of Aut orbits on ordered vertex triples, `CY = 109` the number of
   Aut + cyclic-rotation orbits on ordered vertex triples.  Three message
   families:
   - `same` (all three messages equal): cyclic vertex orbits `CY = 109`,
     0 forced zero; 37 self-reverse orbits + 36 reversal pairs -> 109 real dims.
   - `two` (exactly two messages equal): rotate the singleton message to the
     last slot; ordered vertex orbits `VO = 325`; moment vanishes if the
     singleton vertex is confusable with either repeated vertex -> 117 zero
     orbits, 208 nonzero; 30 self-reverse + 89 reversal pairs -> 208 real dims.
   - `dist` (three distinct messages): cyclic vertex orbits `CY = 109`; moment
     vanishes if any two vertices are confusable -> 55 zero orbits, 54 nonzero;
     16 self-reverse + 19 reversal pairs -> 54 real dims.
   Total `109 + 208 + 54 = 371`; `1 + 20 + 371 = 392` real parameters.
   Conjugation `tau(A_a A_b A_c)^* = tau(A_c A_b A_a)` maps an orbit to its
   reversal; a self-reverse orbit carries 1 real coordinate and a reversed pair
   carries 2, so the real count equals the number of nonzero orbits.

## 4. Degree-4 `2x2` clique localizers

Fix a message `i` and a 2x2 clique `Q`.  Define the degree-1 clique operator

```
A_i(Q) = sum_{u in Q} A_i^u,        B_i(Q) = H - A_i(Q) >= 0.
```

Useful valid facts: `0 <= A_i(Q) <= H`; `B_i(Q) >= 0`; `A_i(Q) A_j(Q) = 0`
for `i != j` (every two vertices of a clique are confusable).  In contrast
`sum_i A_i(Q) <= H` is **false** for non-uniform `H`; `L_{R_Q}` with
`R_Q = H - sum_i A_i(Q)` is not valid and is not imposed.  `R_Q^2` is PSD and
its localizer would be valid.

The **master single-message clique localizer** is the 2x2 block matrix on
`W + W` (`dim W = 1 + M = 540`):

```
          [ L_{H^2}          L_{H A_i(Q)}     ]
K_i(Q) =  [                                   ]  >= 0,
          [ L_{A_i(Q) H}     L_{A_i(Q)^2}     ]
```

where `L_{UV}[w,w'] = tau(w^dagger U V w')`.  Equivalently
`K_i(Q) = L_{(c H + d A_i(Q))^2}` for all real `c,d`, i.e. it is the Gram
matrix of the vectors `{H w} union {A_i(Q) w}` and is PSD automatically for
every protocol.  Its principal/compressed blocks include `L_{H^2}`,
`L_{A_i(Q)^2}`, `L_{B_i(Q)^2} = [I,-I] K_i(Q) [I;-I]^T`, and the cross blocks.
The model imposes `K_i(Q) >= 0` for all messages `i` and all 49 squares `Q`;
`S_m x Aut` is transitive on pairs `(i,Q)`, so the full system has one orbit
of master blocks.

### New degree-4 moment variables

For the representative `(message 0, clique Q0)`, with sites
`b=(j,x)`, `c=(k,y)` ranging over all `M = 49 m` sites:

```
X[b,c] = tau(A_b H^2 A_c),
T[b,c] = tau(A_b H A_0(Q0) A_c),
E[b,c] = tau(A_b A_0(Q0)^2 A_c).
```

The other cross block is Hermitian conjugate:
`L_{A_0(Q0) H}[b,c] = conj(T[c,b])`.  `X` is real
(`X[c,b] = conj(X[b,c])` and reversal is in the same S_m x Aut orbit);
`E[b,c] = conj(E[c,b])`; `T` has no internal conj relation.  `K_0(Q0)` in
terms of these moments is exactly the 2x2 block matrix
`[[X, T], [T^*, E]]` (with `(T^*)_{b,c} = conj(T[c,b])`).

## 5. Constraints: equalities, inequalities, zero products

### 5.1 Equalities (as-built: 53 rows x 4957 columns, exact rank 27 over Q)

All 53 equality rows are supported only on the old 392 variables (333
nonzero support columns, max index 391); in particular every X/E/T variable
is free in the as-built equality system.

Construction from `sum_{u in V} A_i^u = H`:
For any fixed sites `a,b`, the sum over the vertex of a message index is
independent of which message is summed:

```
sum_{w in V} tau(A_{(r,w)} A_a A_b) = tau(H A_a A_b)      (independent of r).
```

Rows appended in the parameterization (complex rows are split into `:re` and
`:im` real rows):

- **same-message pair rows**: for each of the 10 displacement classes `d`,
  `sum_w tau(A_{(0,w)} A_{(0,u)} A_{(0,v)}) - sum_w tau(A_{(1,w)} A_{(0,u)} A_{(0,v)}) = 0`
  -> 10 complex rows (20 real rows, labels `same_msg_pair_d{0..9}:{re,im}`).
- **distinct-message pair rows**: for `d in {d2,d3,d5,d6,d7,d8,d9}` and
  summed message `r in {1,2}`,
  `sum_w tau(A_{(r,w)} A_{(0,u)} A_{(1,v)}) - sum_w tau(A_{(0,w)} A_{(0,u)} A_{(1,v)}) = 0`
  -> 14 complex rows (28 real rows, labels `dist_msg_pair_d{...}_i{1,2}:{re,im}`).
  For `d in {d0,d1,d4}` these identities are already implied by the
  closed-orbit zeros.
- **level-2 sum identity**: `S_a - S_b = 0`, i.e.
  `sum_d |O_d| (a_d - b_d) = 0` -> 1 real row (`S_a=S_b:re`; its `:im` half
  is a zero row).
- The 25 complex rows split into 50 real rows (`zero_rows = 18` because the
  real/imag halves of real/imaginary rows can be identically zero; there are
  `35` distinct nonzero rows, `36` distinct rows including the zero row).
- **closed-orbit zero products**: `b_{d0} = b_{d1} = b_{d4} = 0`
  (3 rows, `b_closed_d0`, `b_closed_d1`, `b_closed_d4`).

Count/rank: `50 + 3 = 53` rows; exact rank over Q is **27**
(`rank(sum rows) = 24`, `rank(closed b rows) = 3`); nullspace dimension
`4957 - 27 = 4930`.  Nonzero integer entries: **955**.  In the as-built
export the equality block is stored dense as `53 x 4957 = 262,721` entries
instead of 955.

### 5.2 Inequalities (44 rows, exact rank 21 over Q, 251 nonzero entries)

Each row is written `c . x + d >= 0` in the JSON (`rows`, `rhs`).  They only
involve the 21 coordinates `(p, a_0..a_9, b_0..b_9)`:

```
p >= 0
N p <= 1                       (N = 49; equivalently 49 p <= 1, from tau(H)<=1)
S_a <= p                       (S_a = sum_d |O_d| a_d)
a_0 <= S_a
for each d in 0..9:
    a_d <= S_a
    b_d <= S_a
    a_d >= 0
    b_d >= 0
```

Origins: `p >= 0` and `a_d,b_d >= 0` from positivity of `A_a` and of
`tau(A_a A_b)`; `N p <= 1` from `sum_i sum_u tau(A_i^u) = tau(H) = 1/d <= 1`;
`a_0 <= S_a` from `A_a^2 <= A_a H`; `a_d <= S_a` and `b_d <= S_a` from
`A_b <= H`; `S_a = S_b` is the level-2 equality above.  Note the row
`a_0 <= S_a` appears twice (the separate row and the `d=0` member of
`a_d <= S_a`), an exact literal duplicate.

`44` rows in the 21-dimensional coordinate span `(p,a,b)` have exact row rank
**21**, so the row-rank excess is `44 - 21 = 23`.  This is what the prior
report called "23 rank-redundant inequalities"; **it is not the number of
removable inequalities**.  The literal redundancy analysis
(`outputs/inequality_redundancy.json`, HiGHS LP over the equalities
`b_0=b_1=b_4=0`, `S_a=S_b`) classifies **25 rows as implied by the other
constraints and 19 rows as essential** (`Np<=1`, `S<=p`, all 10 `a_d>=0`,
and `b_d>=0` for `d in {2,3,5,6,7,8,9}`); the 19 essential rows alone imply
all 44.  This independently agrees with the w16 finding that the rank-21
observation does not mean 23 removable inequalities and that 19 are essential.
(The LP split is float64 with a wide gap; it is not an exact rational proof.)

### 5.3 Zero-product identities missing from the as-built equalities (552 scalar rows)

For `M[b,c] = tau(A_b W A_c)` with `W` one of `H^2`, `H A_0(Q0)`,
`A_0(Q0)^2`, if `msg(b) != msg(c)` and the vertices of `b,c` are confusable
then `A_c A_b = 0`, hence `M[b,c] = tau(W A_c A_b) = 0`.  Additionally the
`Q0`-specific zeros follow from `A_0(Q0) A_c = 0` when `msg(c) != 0` and
`vertex(c) in Q0` (and symmetrically on the left for `E`).

The `S_m x Aut` orbits on X-slots and the `H0 = S_{m-1} x D4(Q0)` orbits on
E/T-slots give (all independently enumerated over the 290,521 site pairs):

| variable | H0/other orbits | hard-coded zero orbits | additional zero orbits | nonzero as built | nonzero full | real params as built | real params full |
|---|---:|---:|---:|---:|---:|---:|---:|
| X | 20 (S_m x Aut) | 0 | 3 | 20 | 17 | 20 | 17 |
| E | 1625 (H0) | 162 | 177 | 1463 | 1286 | 1463 | 1286 |
| T | 1625 (H0) | 84 | 186 | 1541 | 1355 | 3082 | 2710 |

- X zero orbits: 3 (`msg` different and displacement class in CLOSED).
- T hard-coded zeros: `msg(c) != 0 and vertex(c) in Q0` (84 H0 orbits).
  T additional zeros: `msg(b) != msg(c)` and vertices confusable; 198 orbits
  satisfy this condition, of which 12 are already hard zeros, hence 186 new
  zero orbits = 372 real columns.
- E hard-coded zeros: `(msg(b) != 0 and vertex(b) in Q0)` or symmetric on
  `c` (162 H0 orbits).  E additional zeros: same confusable condition; 198
  orbits total, 21 already hard zeros, hence 177 new zero orbits = 177 real
  columns.
- Total missing scalar rows: `3 + 177 + 372 = 552`.  The old 53 equality rows
  are supported only on old columns `< 392`, while all 552 missing zero
  columns belong to X/E/T coordinates `>= 392`; therefore the 552 zero rows
  are **independent modulo the existing equalities**.  Augmented rank
  `27 + 552 = 579`, nullity `4957 - 579 = 4378`.  Eliminating those 552
  zero coordinates gives the tightened **4405-variable** space
  (`392 + 17 + 1286 + 2710`), with 27 equality rows and 4378 free variables.

## 6. Symmetry reduction and invariant subspace

The reduced coordinates are orbit sums of raw moment functionals.  The
number of orbits equals the dimension of the invariant subspace.

- Under **Aut alone** (message labels fixed, `m=11`):
  - sites/slots: `m = 11` orbits of size 49;
  - ordered site pairs: `m^2 * 10 = 1210` orbits (sizes 49, 196, 392 with
    multiplicities 121, 726, 363);
  - ordered site triples: `m^3 * VO = 11^3 * 325 = 432,575` orbits;
  - X, E, T ordered-site-pair index sets: 1210 orbits each.
- Under **S_m x Aut**:
  - level 1: 1 orbit;
  - level 2 and X: 20 orbits (10 displacement classes x same/different
    message);
  - ordered site triples before trace-cyclic/Hermiticity quotient:
    `5 * VO = 1625` orbits (5 message-equality patterns); after trace-cyclic
    rotation and conjugation pairing: 371 real third-moment parameters.
- Under **H0 = S_{m-1} x D4(Q0)** for E and T:
  - ordered site-pair orbits = 5 message categories x 325 D4(Q0) pair orbits
    = 1625 each (size histograms and every rep/stabilizer order are in the
    JSON); `|H0| = 10! * 8 = 29,030,400`.
  - E real parameters = 1463 as built (one per active orbit; a conjugate
    orbit pair shares 2 real coordinates, a self-conjugate orbit 1);
    T real parameters = 3082 = 2 * 1541 as built.

**As-built variable space (4,957 real coordinates):**

```
old degree-3:  392
X:              20
E:            1463
T:            3082
total:        4957 = 22 PSD blocks + linear constraints
```

**Fully zero-reduced space:** `392 + 17 + 1286 + 2710 = 4405`.

Because these 4,957 coordinates are already orbit-sum coordinates, Aut acts
trivially on `R^4957`: its Aut-invariant subspace is all of `R^4957`.  The
non-trivial invariant-subspace statement is on the raw functional space, where
the orbit counts above give the dimension.  Any further reduction must come
from equality elimination (27 pivots), the 552 zero identities, or the
remaining symmetry of the block decomposition, not from a separate Aut
quotient of the reduced coordinates.

## 7. Block structure of the reduced SDP

At `m=11`, `|H0| = 10!*8`, and `D4` irreps have multiplicities
`c_{A1}=10, c_{A2}=3, c_{B1}=6, c_{B2}=6, c_E=12` on `C^49`.

**Old degree-3 blocks** (stabilizer `D4(vertex 0) x S_{m-1}`):

| block | irrep | S_{m-1} sector | complex Hermitian size |
|---|---|---|---:|
| A1_triv | A1 | trivial | 1 + 2*c_A1 = 21 |
| A1_std | A1 | standard | 10 |
| A2_triv | A2 | trivial | 2*c_A2 = 6 |
| A2_std | A2 | standard | 3 |
| B1_triv | B1 | trivial | 2*c_B1 = 12 |
| B1_std | B1 | standard | 6 |
| B2_triv | B2 | trivial | 2*c_B2 = 12 |
| B2_std | B2 | standard | 6 |
| E_triv | E | trivial | 2*c_E = 24 |
| E_std | E | standard | 12 |
| M2_triv | moment | level-2 trivial | 50 (real symmetric) |
| M2_std | moment | level-2 standard | 49 (real symmetric) |

The extra `+1` in `A1_triv` is the constant word `1` in `W`.  The trivial
`S_{m-1}` sector has two copies of each D4 multiplicity space (message 0
component plus the symmetric sum of the other `m-1` messages); the standard
sector has one.

**K master blocks** (stabilizer `D4(Q0) x S_{m-1}`): the 2x2 outer block in
`(H, A_0(Q0))` doubles every old block size:

```
A1: triv 42, std 20
A2: triv 12, std 6
B1: triv 24, std 12
B2: triv 24, std 12
E : triv 48, std 24
```

**Realified CLARABEL PSD orders** (complex Hermitian `n ->` real symmetric
`2n`; the two real symmetric M2 blocks stay 50 and 49):

```
old: [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49]
K  : [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
22 blocks total.
```

Svec row count `sum d(d+1)/2 = 19,496`; adding 53 equality and 44 inequality
rows gives `A` of shape `19,593 x 4,957`.

Variable ordering used in the prior export (reproduced as offsets in JSON):
old 392 (`p`, `a_0..a_9`, `b_0..b_9`, 371 T3 real) | X 20 (offset 392) |
E 1,463 (offset 412) | T 3,082 (offset 1,875).

## 8. Precisely how the four prior blockers appear

1. **Explicit-zero bloat.**  Dense row vectors were handed to sparse
   constructors.  Equality block stored `53*4957 = 262,721` entries vs 955
   true nonzeros; inequality block stored `44*4957 = 218,108` vs 251 true.
   With the prior PSD coefficient nnz 268,671, stored total is 749,500 vs
   true 269,877; 479,623 explicit zeros.  Fix: assemble from nonzero support
   only (or drop zeros after construction), which is exact and lossless.
2. **552 missing exact zero rows.**  Counts and conditions in §5.3:
   `X 3 + E 177 + T 186 orbits (372 real columns) = 552`.  They are exact
   consequences of the protocol zero-product rule (plus Q0-specific
   hard-coded zeros already present); adding them is independent of the 27
   existing equalities and reduces `4930 -> 4378` free variables and
   `4957 -> 4405` variables after elimination.
3. **23 redundant inequalities.**  As §5.2: exact row rank 21 in a 21-column
   coordinate span gives rank excess 23, not 23 removable rows.  There is one
   literal duplicate; LP says 25 rows are implied and 19 are essential.  Use
   the 19 essential rows (or an exact rational redundancy certificate) rather
   than dropping 23 rows by rank count.  This agrees with and is superseded
   by the w16 finding.
4. **`max p` objective.**  The natural SDP objective is `max p = tau(A_a)`
   (~1/49 for a feasible m=10 point), a moment, not `alpha*`.  The relaxation
   is parameterised by `m`: a proof of `alpha* <= 10` requires showing the
   `m=11` feasible set is empty.  The correct formulation is a **direct
   feasibility problem** with zero objective.  Equivalently a Farkas dual
   certificate: with equality rows `A_eq x = 0`, inequalities
   `c_j . x + d_j >= 0`, and PSD blocks
   `B_k(x) = C_k + sum_i x_i F_{k,i} >= 0`, find `y in R^53`,
   `mu in R_+^44`, `Z_k >= 0` such that

   ```
   A_eq^T y + sum_j mu_j c_j + sum_k L_k^*(Z_k) = 0
   d^T mu + sum_k Tr(Z_k C_k) < 0
   ```

   (where `L_k^*(Z_k)_i = Tr(Z_k F_{k,i})`).  For any feasible `x` the left
   side of the nonnegative combination is `>= 0`, contradicting `< 0`.
   A valid proof must be a rational/exact PSD certificate (or interval
   checked), not a float64 dual or an SCS-only residual.  `11 - D` or a
   threshold on `p` is not an `alpha*` mapping.
5. **Gap Lemma strip inequality (separate analytic route, open).**  Recorded
   from prior `ROUPER_REPORT_R2.md` §4: `S_a = sum_b d(Q_{a,b}) = 7 - 2
   Tr V_{P_a}`, `D = sum_a S_a = 49 - 4m == 1 (mod 4)`.  The strip inequality
   `Tr V_{P_a} <= 3` (`S_a >= 1`, `d >= 4`) would give `D >= 9 => m <= 10`;
   it is proved only for commuting/diagonal protocols and partial
   projection/subspace cases, remains open in general for noncommuting
   protocols, and is **not** a linear constraint of the degree-4 SDP above.
   No proof or counterexample is claimed here.

## 9. Provenance, reproducibility, honest gaps

- `scripts/build_reduction_spec.py` writes `outputs/reduction_spec.json`
  (deterministic, stdlib only, ~11 s).  It includes all group elements,
  orbit reps/stabilizers, raw-index orbit counts, exact old parameterization
  data, the exact 53 equality rows (`rows_old_392`, `old_parameter_names`),
  the 44 inequality rows, all 1625 H0 orbit reps with zero flags, and block
  structure.
- `scripts/analyze_inequality_redundancy.py` writes
  `outputs/inequality_redundancy.json` and `.log` (HiGHS LP; float64).
- Prior-campaign cross-checks all match: 4,957 variables, 22 blocks,
  19,496 svec rows, A shape 19,593 x 4,957, 53 equality rows rank 27, 44
  inequality rows rank 21, 552 zeros, equality nnz 955, inequality nnz 251.
- Honest gaps: the PSD coefficient nnz 268,671 (hence stored/true total nnz
  749,500/269,877) is inherited from the prior export and was **not** rebuilt
  here; only the equality/inequality nnz and the explicit-zero arithmetic are
  independently exact here.  The inequality redundancy split is an LP
  classification, not an exact rational proof (apart from the exact duplicate).
  No CLARABEL solve, no Farkas certificate, no POVM construction, and no new
  `alpha*(C7^2)` bound are claimed by this worker; the deliverable is the
  clean-room reduction specification and the exact structural diagnostics.
