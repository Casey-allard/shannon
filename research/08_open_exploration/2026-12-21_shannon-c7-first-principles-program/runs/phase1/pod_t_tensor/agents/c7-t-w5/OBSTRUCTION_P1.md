# Phase-1 obstruction theory and audit (w5, `c7-t-w5`)

**Scope.** Pod T Phase 1, task-52: audit + lower-bound/obstruction theorems for the sparse
sound pattern-fitting C7 tensors on the escape locus and the three maximal 77-support families.
All proofs/checks below are exact (Fraction/integer/modular) unless explicitly labelled
`[numerical]`.  Files in this directory:

- `scripts/search_dominance.py`, `scripts/exact_dominance.py` + `outputs/dominance_points.json`,
  `outputs/exact_dominance_witness.json` — independent exact dominance point (77 family F567).
- `scripts/audit_phase1.py` + `outputs/audit_phase1.json`/`.log` — 77-family claims, lead
  dominance witness, w4 77 enumeration/hitting-set audit, w3 coordinate certificates, w4 rank-4
  P3 tensor.
- `scripts/lib_exact.py` — exact rank helpers.
- `CLAIM_LEDGER_P1.md` — Phase-1 claim ledger.

---

## 1. The three maximal 77-support sound families (independently verified)

With masks on pairs `(12,13,23)` encoded as bits `1={12}, 2={13}, 4={23}`, a triple is allowed
by a family `S` iff its closed-adjacency mask `r` contains at least one mask in `S`.

Independently recomputed (`audit_phase1.json:families_77`), for all three families
`{3,5,7}`, `{3,6,7}`, `{5,6,7}`:

- support size **77** = 49 clique triples (mask 7) + 28 non-clique triples (14 from each of the
  two P3 masks); mask distribution `{3:14,5:14,7:49}` etc.
- each is **graph-universal `⊠`-sound** by the exact Stage-34 Thm 34-T2.1 twin-partition
  criterion (checked all 4 non-diagonal partitions of `[3]`).
- **inclusion-maximal**: adding any of the four missing masks makes the criterion fail (all
  four addable set empty).
- all three are **mode-permutation isomorphic**; explicit permutations computed.
- each is `K3 ∪ (P3 mask m1) ∪ (P3 mask m2)` with the two P3 masks sharing the forced edge
  (`F357`: masks 3,5 share edge 12; `F367`: 3,6 share 13; `F567`: 5,6 share 23).
  (`P3`-star 63 = `{3,7}` etc. is maximal only among single-connected-pattern/AND-closed classes,
  as corrected by Pod V.)

This confirms the Pod V `c7-v-w3` correction.  Repair of the Phase-0 wording: S30-3C.1 is a
statement about the all-ones clique tensor / dense tensors satisfying its selected tuples, not
about every sparse clique-fitting tensor; Facts A/B hold for all sound families.

---

## 2. Generic dominance theorem: `Q(T) >= 4` on a Zariski-dense subset of every 77 family

**Setting.** Let `V_S` be the linear space of tensors `T` supported in a 77-family `S`
(`dim V_S = 77` over Q).  `D_4 = Σ_{i=1}^4 e_i^{⊗3} ∈ (Q^4)^{⊗3}`.  Define
`Φ(T,A,B,C) = (A⊗B⊗C)T` for `A,B,C ∈ Mat_{4×7}(Q)`.

> **Theorem P1-1 (dominance at a smooth point).**  For each 77 family `S` there exists a rational
> point `(T_0,A_0,B_0,C_0)` with `(A_0⊗B_0⊗C_0)T_0 = D_4`, all seven diagonal entries of `T_0`
> nonzero, and such that the **maps-only** derivative
> ```
> L_{(T_0,A_0,B_0,C_0)}^maps : Mat_{4×7}^3 -> (Q^4)^{⊗3},   (δA,δB,δC) ↦ (δA⊗B_0⊗C_0 + A_0⊗δB⊗C_0 + A_0⊗B_0⊗δC) T_0
> ```
> has rank `64` (= full target dimension).  Consequently the incidence variety
> `I = {(T,A,B,C) : (A⊗B⊗C)T = D_4}` projects dominantly onto `V_S`; the set
> `U_S = {T ∈ V_S(C) : ∃A,B,C∈Mat_{4×7}(C), (A⊗B⊗C)T = D_4}`
> contains a nonempty Euclidean-open and Zariski-open subset (the complement is contained in a
> proper Zariski-closed subset of `V_S`).  Equivalently, for **Zariski-generic** `T ∈ V_S(C)`,
> `D_4 <= T` and hence `Q(T) >= 4` (and `Q~(T) >= Q(T) >= 4`).  The `Q(T)<4` locus in `V_S` is
> contained in a proper Zariski-closed (hence measure-zero/“thin”) subset.

**Proof.**  The derivative with respect to `(A,B,C)` at a solution is `L^maps`.  If its rank is
64, the linear map `(T,A,B,C) ↦ (A⊗B⊗C)T - D_4` is a submersion at the point; the implicit
function theorem (over C, or formal/algebraic smoothness over Q) says that for every `T` near
`T_0` there are maps `A',B',C'` (near `A_0,B_0,C_0`) with `(A'⊗B'⊗C')T = D_4`.  The projection
from `I` to `V_S` is smooth of relative dimension 20 at the point, hence dominant; its image
contains a nonempty Zariski-open set.  `Q(T) >= 4` is exactly `D_4 <= T` (diagonal tensor
`D_4` is `Σ_{i=1}^4 e_i^{⊗3}`; note any diagonal tensor with 4 nonzero diagonal entries is
GL-equivalent to `D_4`, so a scaled version suffices; here `D_4` is obtained literally).  ∎

**Two independent exact witnesses (both verified to rank 64 on the maps-only block):**

| witness | family | rational `T` | maps | maps-only rank | exact equation |
|---|---|---|---|---|---|
| w5 own (`search_dominance.py` trial 91, `exact_dominance.py`) | F567 | integer `T_int`, LCM denominator `529247470752`, 64 nonzero entries, all 7 diagonals nonzero | `A,B,C` integer 4×7, entries in `{-2,..,2}` | 64 mod `p=1000003` and `p=1000033` → rank_Q 64 | `(A⊗B⊗C)T_int = den·D_4` exact over Q |
| lead (`agents/c7-pod-t/outputs/dominance_lift.json`) | F357 | rational `T_1`, LCM denominator `253562400`, 64 nonzero entries, all 7 diagonals nonzero | integer `A,B,C` from `dominance_fast.json` seed 6 trial 188 | 64 mod `p=1000003` and `p=1000033` → rank_Q 64 | `(A⊗B⊗C)T_1 = D_4` exact over Q |

Mode permutations carry a witness from one family to the other two: `(1,2,0)`, `(1,0,2)` send
F567 support to F357/F367 (verified); F357→F367/F567 by its explicit permutations.

**Important methodological remark.**  The dominance condition is the rank of the **maps-only**
derivative (64×84 block).  The combined Jacobian `[δT | δA,δB,δC]` can have rank 64 merely because
the `δT` block already has rank 64; that does **not** prove dominance over `T`-space.  The lead's
`dominance_fast.py` printed a combined rank; we checked independently that the lead's point
nevertheless has maps-only rank 64 at both primes (so it is a valid witness).  Our witness was
selected by requiring maps-only rank 64 directly.

**Caveats (must be quoted).**

1. **Sparse/singular points are not covered.**  At `T_cover` and at w4's sparse rank-4 P3 tensor
   `T_4` (with their explicit projection maps) the maps-only Jacobian rank is only **40/64**
   (lead's check and our recomputation); these are singular points of the incidence variety and
   lie outside the generic open set.  Escaping sparse tensors (e.g. P3 escape supports with
   `<=20` nonzero off-diagonal triples, 77-family escape supports with `<=34` nonzero off-diagonal
   triples) may lie in the closed `Q<4` complement; generic dominance does not prove
   `Q(T)>=4` on them.  Exact certificates are needed for sparse classes.
2. **Field.**  The theorem is over `C` (or an algebraically closed field of characteristic 0; the
   rational witness also gives an open Euclidean neighbourhood over R and a Zariski-open over Q
   for which the existence holds over C).  It is not a claim for small finite fields; over
   `F_2/F_3` the incidence variety may have fewer points (and monomial-degeneration certificates
   that hold over Q can fail there).
3. Dominance gives `Q(T)>=4` (and hence no spectral point `<4` on the generic locus), **not**
   `Q~(T)>=7/2`.  No `>=7/2` theorem is obtained here.

---

## 3. Audit of the 77-support monomial enumeration and hitting set

Source: `agents/c7-t-w4/outputs/enum77_F357.json`, `hitting77.json`, `enum77_degen.log`,
`sparse77_tensors.json`; independently recomputed in `audit_phase1.json:w4_77_enum_audit`.

- Reported raw enumeration: `90727` 4-matchings, `3346` orbit reps, `139` feasible orbit reps,
  `3864` feasible `D`, enumeration runtime ~120 s.  We did **not** repeat the 120 s orbit
  enumeration; we read the script (`enum77_degen.py`) and independently verified the resulting
  list and certificates:
  - `3864` distinct feasible `D`; all are 4-element subsets of the 77-support; all are 3-partite
    matchings (four distinct vertices in each mode); **0 structural defects**.
  - true-diagonal count histogram `{0:2688, 1:1064, 2:112, 3:0, 4:0}`.
  - all **139 representative weight certificates** checked exactly: weights give nonnegative
    exponents on all 77 support triples with unique zero set equal to `D`; 0 bad.
- Hyperedges `E_D = D \ {true diagonal triples}`: **3752** distinct nonempty hyperedges on the
  **70** off-diagonal triples of F357, sizes `{2:112, 3:952, 4:2688}` (no singleton hyperedge).
- Independent MILP (HiGHS, status 0) minimum hitting set on the 70 off-diagonal triples:
  **36**; witness `Z` of size 36 stored in `hitting77.json`; complement `O` has size **34** and
  contains no `E_D`.
- Therefore a 77-fitting tensor with at least `70 - 36 + 1 = 35` nonzero off-diagonal triples
  contains some `E_D` and admits the coordinate-weight monomial `⟨4⟩ <=_deg T`; every
  degeneration-monotone spectral point then gives `>=4`.  **77-family escape supports** have at
  least 36 zero off-diagonal triples, i.e. **at most 34 nonzero off-diagonal triples**
  (support size `<= 7+34 = 41`).  (P3: hyperedges 7952 on 56, minimum hitting set 36, escape
  `<=20` nonzero off-diagonal, support size `<=27`; the two 36's are coincidental.)
- w4's max-escape all-ones tensor `O34` (34 off-diagonal triples) has flattening ranks
  `(7,7,6)` in F357, `(7,6,7)` in F367, `(6,7,7)` in F567 (`sparse77_tensors.json`), all `>=4`;
  no `Q` bound established there.

Mode permutations embed the F357 escape-support analysis into F367/F567
(`F357->F367`: `[0,2,1]`, `F357->F567`: `[2,0,1]`, verified from supports).

---

## 4. Audit of w3 coordinate D4 certificates and w4 rank-4 P3 tensor

**w3 coordinate certificates.**  From `agents/c7-t-w3/outputs/p1_scan.json`, candidates with a
coordinate projection `W` (`|W|=4`) such that `T|_{W^3}` is diagonal with nonzero diagonal:

| candidate | `W` |
|---|---|
| `T_w4_rank4_P3` | `[0,2,4,6]` |
| `T_sparse_edge01` | `[0,2,3,4]` |
| `T_sparse_p3_extra14` | `[0,1,3,4]` |
| `T_sparse_random_P3_8` | `[0,2,3,5]` |
| `T_sparse_random_P3_12` | `[0,2,3,5]` |
| `T_sparse_random_77_S357_20` | `[0,2,3,5]` |
| `T_sparse_random_77_S367_20` | `[0,2,3,5]` |
| `T_cover` | `[0,2,4,6]` |

We reconstructed all 16 candidate tensors (definitions from `p1_scan.py`) and independently
checked the restriction condition exactly: **8/8 coordinate certificates are exact**
(`T|_{W^3}` diagonal, all four diagonal entries nonzero; row scaling by `T[w,w,w]` gives
`D_4`, or equivalently the diagonal tensor is GL-equivalent to `D_4`).  Hence
`Q(T) >= 4` exactly for these 8 candidates.  (The remaining candidates have only `[numerical]`
least-squares D4 residuals; no exact rational reconstruction succeeded in w3, so no lower
bound beyond Theorem A/Fact A is claimed for them.)

**w4 rank-4 P3 tensor `T_4`** (`T_4[a,a,r]=F[r,a]`, `F` the 7×7 block matrix in
`tensor_p3_rank4_Q4.json`): independently verified
- P3-fitting: true; 14 nonzero entries; diagonal entries all 1.
- Q-flattening ranks `[7,7,4]`.
- exact restriction `(A_4⊗B_4⊗C_4)T_4 = D_4` with `A_4=B_4` selecting columns `[0,2,4,6]`,
  `C_4` selecting rows `[0,2,4,6]` (integer 0/1 maps).  Hence `Q(T_4)>=4`.
- Mode-3 flattening rank is `4`, and `Q(T)<=R_S(T)` for every flattening cut, so
  `Q~(T_4) <= R_{12|3}(T_4) = 4`; combined with `Q~>=Q>=4`: **`Q(T_4)=Q~(T_4)=4` exactly**.
So a sparse P3 escape tensor with exact subrank and asymptotic subrank 4 is certified; it is not
a winner (`4>θ`).

**Additional new hand observation (size-7 escape orbits).**  For any tensor supported on the true
diagonals plus one of the four "two coordinates equal, third adjacent" orbits
`O ∈ {{(x,x,x+1)}, {(x,x,x-1)}, {(x,x+1,x)}, {(x,x-1,x)}}` (the four size-7 D7-circulant
escape supports), with all diagonal entries nonzero, one has `Q(T)>=4` over every field:
e.g. for `T=Σ_x e_x⊗e_x⊗w_x`, `w_x ∈ span{e_x,e_{x+1}}` with `e_x`-coefficient `≠0`, choose any
4 distinct vertices `v_i` and restrict modes 1,2 by the coordinate selectors `e_{v_i}^T`.  The
4×4 matrix with rows `w_{v_i}` on columns `v_j` is `diag(d_{v_i})` plus a shift along an acyclic
proper subset of the 7-cycle, hence triangular with nonzero diagonal, hence invertible; a left
inverse `C` gives `D_4 <= T`.  The other three orbits follow by swapping/reflection of modes.
(These four orbits are subsets of the clique support with 2-equal coordinates, so this covers a
special sparse clique-fitting class, not the general escape locus.)

---

## 5. What is now rigorous — lower bounds and updated missing lemma

**Rigorous lower bounds (new in Phase 1, w5):**

1. **Generic 77 support:** for each of the three maximal 77-support families, `Q(T)>=4` (hence
   `Q~(T)>=4`, hence every (M1)–(M3) `H` gives `H(T)>=4`) for all `T` in a nonempty Zariski-open
   subset of the 77-dimensional support space; complement (`Q<4` locus) is contained in a proper
   Zariski-closed subset.  `Q(T)>=4` here is strict separation from `<θ`; even `>=4` is stronger
   than the `>=3.5` target.
2. **Sparse exact `Q(T)>=4`:** `T_4` with `Q(T_4)=Q~(T_4)=4` exactly; the 8 w3 coordinate-certificate
   tensors; all tensors on diagonal + one size-7 orbit (hand proof over any field); plus the
   Phase-0 exact certificates (`T_cover = <4>`, `T_clique` over F2, `T_3?` P3 ones over F2).
3. **No `Q=3` witness** was found in any scan (exact or numerical).  No `Q~<θ` witness either.
4. **Phase-0 obstruction theorems remain in force** (see `../phase0/.../c7-t-w5/OBSTRUCTION.md`):
   Fact A/B, cut-rank/cut-integral `>=4`, Stage-34 `sr,sr~,ρ^θ,F_θ >=3.5`, `Q~=min_Δ φ`
   equivalence, `Q(T)=3` and `Q(T^{⊗k})<θ^k` necessary for any winner, direct-sum budget `r<=3`,
   `R~(T)>=4`.
5. **T_cover / T_clique caveats:** `T_cover` pinned at 4; S30-3C.1 applies to `T_clique` (all-ones)
   and dense tensors matching its selected tuples, not every sparse clique tensor (Pod V
   correction); sparse clique `T_4` etc. covered only by explicit certificates.

**Updated missing lemma (Phase-1 blocker).**

> **ML-P1.**  Exhibit a sound C7-fitting tensor `T` — necessarily on the sparse escape locus
> (`P3`: `<=20` nonzero off-diagonal allowed triples, support `<=27`; `77`: `<=34` nonzero
> off-diagonal, support `<=41`), and outside the generic `Q>=4` Zariski-open of the 77 families —
> with `Q~(T) < θ(C7)`, equivalently an explicit restriction-monotone multiplicative normalized
> `H` with `3 < H(T) < θ`; **or** prove `Q~(T) >= 4` for all sparse `P3`/77-fitting `T` (which
> would seal the entire tensor route at `>=4>θ`, stronger than `>=7/2` needed nowhere), **or**
> at least `Q(T)>=4` for all sparse escape supports.

Status: open.  The `Q<4` locus is known to be contained in a proper closed subset of the 77-family
space (and an unknown closed subset of the P3 space); no explicit point of the `Q<4` locus is
known; no proof `Q>=4` for all sparse points is known.  `Q~>=7/2` on any class is not proved
(generic `Q>=4` is the only new class lower bound).

**Strategic reading.**  The generic dominance theorem kills any hope of a generic 77-support
counterexample; a winning tensor must be a highly special sparse escape support (`<=34`
off-diagonal for 77, `<=20` for P3) with `Q(T)=3` (since integer `3<=Q(T)<θ<4`) and
`Q(T^{⊗k})<θ^k` for all `k`.  The monomial enumeration shows such supports must avoid all
coordinate-weight `D`-matchings (a hitting-set condition), and the exact sparse certificates
show several of the smallest escape supports actually have `Q=4` or `7`; the remaining
unclassified sparse supports are the only possible home of a winner.
