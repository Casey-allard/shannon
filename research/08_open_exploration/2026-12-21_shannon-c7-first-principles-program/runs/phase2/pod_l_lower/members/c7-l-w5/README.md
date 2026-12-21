# c7-l-w5 — Phase 2: the eight 49-vertex quotient graphs Q_H (all-n rate, structure, maps)

Worker `c7-l-w5`, Pod L, Phase 2. Read `PHASE1_SYNTHESIS.md` and phase-1
`tight_candidates` outputs. Wrote only under this member directory; no git,
installs, subagents; Python `CUDA_VISIBLE_DEVICES=""
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** The eight graphs `Q_H = Cay(Z7^2, S_H)` from phase 1,
`H=<(1,b,c)>`, `bc=±1`, `|S_H|=26`, degree 26, `α=4`,
`θ(Q_H)=θ(C7)^3/7=5.216754752740535`.

**Status.** No proof of `Θ(Q_H)=θ(Q_H)` and no refutation; finite lower and
upper bounds, full structural identification, homomorphism/quotient analysis.
No finite-only capacity claim.

## 1. Structural isomorphism — the 8 graphs are one isomorphism class

`scripts/q_structure.py`, `outputs/q_structure.json`:

- All eight connection sets are equivalent under `GL(2,7)` (explicit matrices
  in JSON; 7 maps from line `(1,2,3)` to the other seven plus a stabilizer of
  order 6). Hence the eight `Q_H` are **isomorphic** (via group automorphisms
  of `Z7^2`). Representative: `H=<(1,2,3)>`.
- Invariants of the representative: 49 vertices, 637 edges, degree 26,
  connected, vertex-transitive; spectrum (2-D DFT, exact to numerical
  precision) has 11 distinct values:

| eigenvalue | multiplicity |
|---:|---:|
| 26 | 1 |
| 10.34481428 | 2 |
| 2.74093881 | 6 |
| 1.80193774 | 6 |
| 0.44504187 | 6 |
| −0.82908481 | 2 |
| −1.24697960 | 6 |
| −1.51572947 | 2 |
| −2 | 6 |
| −2.33512560 | 6 |
| −6.40581321 | 6 |

  The three Galois triples are roots of `x³+6x²−9x−41`,
  `x³−x²−2x+1` (`2cos` odd multiples of `π/7`), and `x³−8x²−23x−13`.
- Not strongly regular / not edge-regular: common-neighbour counts for
  `d∈S` are `{6:2, 11:6, 14:6, 17:6, 18:6}` and for `d∉S` are
  `{10:6, 11:6, 12:2, 15:6, 19:2}`. Eleven distinct eigenvalues and diameter 2
  also rule out distance-regularity.
- Clique number `ω(Q)=8` (MILP optimal, explicit clique witness in
  `q_maps.json`); triangle count 3038. Greedy DSATUR coloring uses 15 colours,
  so `8 ≤ χ(Q) ≤ 15` (χ not determined).
- Not a partial difference set: `S−S` values on `S` are `{6,11,14,17,18}`,
  off `S` `{10,11,12,15,19}`. The 27-element set `T=S∪{0}` is the bijective
  image of the cube `{−1,0,1}³`; its difference distribution covers all 49
  group elements with counts `{8,10,11,12,13,15,16,19,20,27}` (not a difference
  set, not a subgroup tiling).
- Not a strong/categorical/cartesian product of two 7-vertex graphs: degree
  factorisations `26+1=27=3·9` (required degree 8 on 7 vertices impossible),
  `26=2·13` (13>6), and degree-sum `≤12<26`, respectively.
- `θ(complement Q)=49/θ(Q)=9.392812644` (vertex-transitive identity);
  Hoffman bound on α is `9.686066` (far from α=4).
- Line quotients of `Q_H` (homomorphic images by lines in `Z7^2`) all yield
  the full connection image `{0,...,6}` including 0 — no nontrivial loopless
  7-vertex quotient.
- `Aut(S)∩GL(2,7)` has order 6 (element orders `1,2,3,3,6,6`), so the normal
  Cayley GL-stabilizer is small.

## 2. Finite independent sets in powers of Q; all-n rate

`scripts/q_search.py`, `outputs/q_search.json`, `outputs/q2_witness.txt`,
`outputs/q3_witness.txt`:

- Exact `α(Q)=4` (HiGHS optimal; witness re-verified).
- `α(Q²) ≥ 20` — verified 20-vertex independent set in `Q^⊠2` found by bitset
  greedy + `(1→2)`-swap local search + ruin-and-recreate (fixed seed,
  deterministic; search log in `outputs/q_search.log`). Upper bound
  `α(Q²) ≤ θ(Q)² = 27.214530`. Rate lower bound `20^{1/2}=4.472135955`, vs
  `θ(Q)=5.216754753`.
- `α(Q³) ≥ 80` — verified product construction `A₂ × A₁` with `|A₂|=20`,
  `|A₁|=4`; rate lower bound `80^{1/3}=4.308869380`. Direct random greedy in
  `Q³` only reached 56 (`56^{1/3}=3.825862`).
- Coset-code lift: every independent set `I ⊆ Q^n` lifts to an
  `H^n`-invariant code `π^{-n}(I) ⊂ C7^{3n}` of size `7^n |I|`. Thus the
  above witnesses give verified codes: 980 words in `C7^6` (rate
  `980^{1/6}`) and 27,440 words in `C7^9` (rate `27440^{1/9}`), both below
  the certified `Θ(C7)` lower bound (not records).
- Rate target: `Θ(Q) ≤ Θ(C7)³/7` (coset weighted lift) and
  `Θ(Q) ≤ Θ(C7)²` (from the surjective hom `C7² ↠ Q`, §4). Conversely
  `Θ(C7) ≥ (7·Θ(Q))^{1/3}`. If `Θ(Q)=θ(Q)` then `Θ(C7)=θ`. To beat the
  certified lower checkpoint `B=3.2588407547461085` through Q one needs
  `Θ(Q) ≥ B³/7 ≈ 4.9438`; current finite lower bound is 4.4721.
- All-n constructions tried: products of maximum sets (`20·4=80` in Q³,
  rate recurrence `r_{n+1}=r_n`, base rate 4.4721 from `Q²`), greedy/heuristic
  sets in Q² and Q³, linear/coset code viewpoint (linear subgroups of
  `Z7^{2n}` avoiding `T^n` differences — none beat products at n≤2;
  dim-1 gives 7<20). No family with rate approaching `θ(Q)` was found.

## 3. Difference sets / partial difference sets / known-graph comparison

`scripts/q_structure.py` (`outputs/q_structure.json`):

- `S_H` is neither a difference set nor a partial difference set; `T=S∪{0}`
  is a 27-element bijective cube image whose difference multiset is nonuniform
  over all 49 elements (histogram above). No cyclic difference-set or
  partial-difference-set parameter match.
- Spectrum/parameters do not match the known 49-vertex families checked:
  Paley(49) has degree 24 and spectrum `{24:1, 3:24, −4:24}`; Latin-square /
  rook-type graphs have different degree/λ/μ; Shrikhande-like SRGs on 49
  vertices are strongly regular, whereas Q has 11 distinct eigenvalues and is
  not edge-regular. No standard strongly regular / distance-regular / Latin
  square / Paley identification was found.
- Cube-frame structure: `S_H` is the union of **21 distinct affine cube
  frames** `M(B2\{0})` (`M∈GL(2,7)`, `B2={−1,0,1}²`), each of size 8,
  intersection empty, union exactly `S_H`; 168 matrices `M` satisfy
  `M(B2\{0})⊆S_H`. This gives a concrete combinatorial description of Q as a
  normal Cayley graph on `Z7²` glued from 21 affine 3×3 frames.

## 4. Homomorphisms and quotient reductions

`scripts/q_maps.py`, `outputs/q_maps.json`:

- **Surjective hom from C7³:** the quotient projection
  `π:C7³ ↠ Q_H` is a surjective graph homomorphism (group quotient by
  `H`, kernel size 7, all 49 fibers have size 7; `π(B\{0})=S_H`). Hence
  `Θ(Q) ≤ Θ(C7)³`; the coset weighted lift strengthens this to
  `Θ(Q) ≤ Θ(C7)³/7` (equivalently `R_3(A)=(7Θ(Q))^{1/3}≤Θ(C7)`).
- **Surjective hom from C7² (new):** there are **168** matrices
  `M∈GL(2,7)` with `M(B2\{0})⊆S_H`; any such `M` defines a **bijective
  graph homomorphism** `C7² → Q_H` (surjective on all 49 vertices; edge set of
  C7² maps into Q's edges), i.e. `C7² ↠ Q_H` surjective. Consequently
  `Θ(Q) ≤ Θ(C7)²` and Q contains 21 spanning `C7²` subgraphs (one per distinct
  frame image). This is weaker numerically than `Θ(Q)≤Θ(C7)³/7` but gives a
  second exact homomorphism relation.
- **Obstructions out of Q:** `Q` has `ω=8`, so no homomorphism
  `Q→H` with `H` triangle-free (in particular no `Q→C5`, `Q→C7`, no
  `Q→C7^m` for `m≤2` since `ω(C7^m)=2^m<8`). A surjective `Q→C7^m` is
  impossible for every `m`: `m=1` by clique, `m≥2` because
  `α(C7^m)≥α(C7²)=10>4=α(Q)` and surjections pull back independent sets.
  No lower-bound transfer from odd-cycle targets, and no hom to a known
  triangle-free theta-tight graph.
- **Exact equality reductions found:** none beyond the conditional
  `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` (phase 1) and the rate inequalities above.
  Line quotients of Q are degenerate (all include 0), so no smaller quotient
  graph reduction.

## 5. Claim ledger

| # | Claim | Status |
|---|---|---|
| 1 | All 8 `Q_H` are GL(2,7)-isomorphic; one isomorphism class | computer-assisted exact (explicit matrices) |
| 2 | Spectrum, multiplicities, cubic minimal polynomials; not SRG/PDS/distance-regular | computed exact numerically |
| 3 | `ω=8` (MILP witness); `α=4` exact; `8≤χ≤15`; triangles 3038 | computer-assisted exact / greedy |
| 4 | `α(Q²)≥20` verified; `α(Q²)≤27.214530`; `α(Q³)≥80` verified | finite witnesses + theta upper |
| 5 | S is union of 21 cube frames; 168 GL maps; `C7²↠Q` surjective; `C7³↠Q` quotient | exact group computations |
| 6 | Hom out of Q to triangle-free/C7^m targets impossible; quotient reductions absent | proved elementary |
| 7 | `Θ(Q)≤Θ(C7)³/7` and `Θ(Q)≤Θ(C7)²`; `Θ(Q)=θ(Q)⇒Θ(C7)=θ` | proved conditional/inequalities |
| 8 | `Θ(Q)=θ(Q)` remains open; current finite rate lower 4.4721 < 4.9438 threshold < 5.2168 | open |

## 6. Files / reproduce

- `scripts/q_structure.py` → `outputs/q_structure.{json,log}`
- `scripts/q_search.py` → `outputs/q_search.{json,log}`, `outputs/q2_witness.txt`, `outputs/q3_witness.txt`
- `scripts/q_maps.py` → `outputs/q_maps.{json,log}`
- `README.md`, `submission.json`

Run from here with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
(`q_search.py` respects `Q2_BUDGET` seconds, default 8; the saved run used 8.)
