# c7-t-w1 — Phase 1: 77-support sound families, sparse tensor arithmetic-geometry obstruction, and generic `Q(T) >= 4` dominance

Worker: `c7-t-w1`, Pod T Phase 1 (lead `c7-pod-t`). All writes are confined to
`runs/phase1/pod_t_tensor/agents/c7-t-w1/`.
Status: **no corridor move; no `Q~ < theta` construction and no new evaluable sub-theta
spectral point.** New exact results: (i) construction/soundness verification of the three
maximal 77-support sound families; (ii) exact verification of two independent generic-`Q>=4`
dominance witnesses (lead `{3,5,7}`, w5 `{5,6,7}`) plus a third witness generated here, with
the resulting theorem and its precise caveats; (iii) arithmetic-geometry obstruction
extended to explicit sparse P3/77 tensors (all cut-based and known non-cut geometric
functionals are `>=4` or not evaluable).

Scripts: `scripts/lib_exact.py`, `scripts/verify_77.py`, `scripts/dominance_d4.py`,
`scripts/arithmetic_sparse.py` (runnable with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).
Outputs: `outputs/verify_77.{json,log}`, `outputs/dominance_d4.{json,log}`,
`outputs/arithmetic_sparse.{json,log}`.

---

## 1. The three maximal 77-support sound families (`verify_77.py`)

Modes `{0,1,2}`; pairs in bit order `(01,02,12)` with encoding `bit 1={01}`, `bit 2={02}`,
`bit 4={12}`. For a triple `t`, `pat(t) = {pairs (i,j) : t_i = t_j or t_i ~ t_j in C7}` is
its closed-adjacency mask. A support family `S ⊆ {0,…,7}` is **graph-universal
`⊠`-sound** iff (Stage-34 Thm 34-T2.1, exact twin-partition criterion) for every
non-diagonal partition `π` of `[3]`, `⋂_{A∈S_π} A` contains a cross-block edge of `π`, where
`S_π` are the masks in `S` twin-compatible with `π`. We enumerate every subset `S` of masks
with `K3=7 ∈ S` and test this criterion exactly (`verify_77.py`):

- **7 sound subsets containing `K3`**; **3 inclusion-maximal** ones:
  `{3,5,7}`, `{3,6,7}`, `{5,6,7}` (each = `K3` + two `P3` patterns).
- **Support sizes:** each has exactly **77 = 49 clique-supported + 28 non-clique** triples:
  pattern counts `7:49` (K3, includes the 7 true diagonals), `3:14`, `5:14` (or the analogous
  two `P3` masks). All 7 diagonal tuples are present. The `P3`-star family `{3,7}` (63
  triples) is not maximal; `{3,5,6,7}` is **not** sound (`3&5&6&7 = 0` on the singleton
  partition), confirming the Pod-V correction.
- **Mode-permutation isomorphisms** (verified by permuting the actual 77-triple support):
  `{3,5,7} → {3,6,7}` by swapping coordinates `1↔2` (`swap12`), `{3,5,7} → {5,6,7}` by
  swapping `0↔2` (`swap02`); the third pair is obtained by composition.
- The **all-ones 77 tensor** for each family has exact flattening ranks `(7,7,7)`.
- Calibration/audit: the twin-partition test is the same exact criterion used in Pod V
  `c7-v-w3`; our enumeration reproduces 7 sound subsets / 3 maximal families / 77 support.
  Explicit support lists are produced by `support77(fam)` in `verify_77.py`.

These families are the correct "77-support" class of `COMMON_BRIEF_P1.md`; they supersede the
clique-only (49) and P3-star-only (63) readings.

---

## 2. Arithmetic-tensor-geometry analysis on sparse P3 / 77 tensors (`arithmetic_sparse.py`)

### 2.1 Definitions carried over from Phase 0 (unchanged)
For a placement `x=(x_1,…,x_s)` in a Euclidean flat and a sound C7 tensor `T`:
```
D_I(q) = Σ_{j=1}^q ⊗_{x∈I} e_j,   Δ(I)=½ perimeter(conv I)=√(2π) E_g max_{x∈I} g·x,
I(T;x) = (√(2π)/2) E_g ∫_R log_2 r_T({j:g·x_j>t}) dt,      Φ_cut(T;x)=2^{I(T;x)/Δ(x)},
r_S(T) = rank of the S|S^c flattening,   φ_x(T)=2^{H(T;x)/Δ(x)} for a compatible system.
```
A spectral point is restriction-monotone, multiplicative, additive on direct sums with
`φ(⟨m⟩)=m`. Capacity implication: for every sound `T` and every `(M1)`-monotone,
`(M2)`-multiplicative/submultiplicative, `(M3)`-normalised `H`, `Theta(C7) <= H(T)`.

### 2.2 Exact floors (proofs unchanged, valid for every sparse class)
1. **Cut-rank floor.** Every nontrivial cut flattening rank of every sound `T` is `>=4`
   (restriction to an independent triple gives `⟨3⟩ ≤ T`; `r_S` is a spectral point and
   integer; `Theta(C7)>3`; Stage-34 `minrank_F(C7)=4`).
2. **Cut-integral floor (Theorem B).** `I` is restriction-monotone, log-additive under
   tensor product (so `Φ_cut` is multiplicative), normalised
   `I(D_I(q);x)=Δ(I) log_2 q`, fails additivity on direct sums (explicit Phase-0 example
   `I(D_{01}(3)⊕D_{12}(3))=4` vs `1.585+1.585`), and for every sound `T` and every placement
   `I(T;x) >= 2Δ(x)` bits, i.e. `Φ_cut(T;x) >= 4 > θ(C7)=3.3176672073940954`.
   (For every direction `g`, the integrand is `>= log_2 4` on `t∈(min u,max u)`, an interval
   of length `width_g(x)`; Gaussian average gives `2Δ(x)`.)
3. **Directional chains, two-point rank collapse, convex-envelope `U`.**
   - Directional chain `H_u=Σ gaps·log_2 r(prefix)` and any nonnegative normalised
     average of cut ranks: `>=4` on sound tensors.
   - At a two-cluster placement every compatible system gives `φ=r_S(T)∈Z_{>=4}`.
   - Movement/convexity envelope `U(T;x)` (SOCP below) satisfies `H(T;x)<=U(T;x)` for every
     compatible system and `U>=2Δ(x)`, so its bound is `>=4`; it fails (M2)
     (supermultiplicative), hence is not a capacity functional.
4. **Degeneration monotonicity.** Every spectral point is degeneration-monotone (Phase-0
   Prop. C: coefficient extraction + subadditivity in tensor powers). Hence every paper
   compatible system satisfies `φ_x(T) >= Q~(T) >= Theta(C7) > 3.2588407` on every sound
   `T`. Stage-34's `>=3.5` seal covers only named slice/partition/support/CVZ functionals;
   the cut-integral family is floored at `>=4` by the cut ranks; explicit monomial
   degenerations seal generic P3 (`>=21` nonzero off-diagonal triples) and generic 77
   tensors at `>=4` (see §3 for the stronger plain-subrank dominance on generic 77).

### 2.3 Explicit sparse tensors evaluated (`outputs/arithmetic_sparse.json`)
All are sound C7-fitting tensors (support patterns ⊂ a 77 family; diagonals nonzero).
`phi_cut` is the equilateral-placement Gaussian cut-integral value (binary64 piecewise
trigonometric evaluation of the exact integral; the `>=4` bound is analytic).
`phi_U` is the convex-envelope value at the same placement (SOCP, `CLARABEL` optimal).

| tensor | nnz | patterns | exact cut ranks | `phi_cut` | `phi_U` |
|---|---:|---|---|---:|---:|
| w4 sparse `Q=4` tensor `T4` (`T[a,a,r]=F[r][a]`) | 14 | {7} | (7,7,4) | 5.808786 | 7.482439 |
| circulant escape `rels=[[1,0]]` | 14 | {7} | (7,7,7) | 7.000000 | 9.458781 |
| circulant escape `rels=[[-1,0]]` | 14 | {7} | (7,7,7) | 7.000000 | 9.458781 |
| circulant escape `rels=[[0,1],[1,0]]` | 21 | {7} | (7,7,7) | 7.000000 | 9.458781 |
| lead minimal escape all-ones (20 off-diag triples) | 27 | {3,7} | (7,7,7) | 7.000000 | 9.458781 |
| `star_677_nonclique` (P3, deterministic) | 32 | {3,7} | (6,7,7) | 6.649400 | 8.900286 |
| all-ones 77 `{3,5,7}` / `{3,6,7}` / `{5,6,7}` | 77 | {3,5,7} etc. | (7,7,7) | 7.000000 | 9.458781 |

Observations:
- Every exact cut rank is `>=4`; every `phi_cut >= 4`; every `phi_U >= 4`.
- The w4 rank-4 `T4` is actually **clique-supported** (all its triples `(a,a,r)` with
  `r∈N[a]` have mask `7`), so it is a sparse clique tensor with `Q=Q~=4`, not a non-clique
  P3 tensor. The circulant escape supports likewise consist of clique-supported triples
  (relative differences in `{-1,0,1}`), so they are sparse clique tensors, not non-clique.
  Genuine non-clique sparse P3 support appears in the lead minimal tensor and
  `star_677_nonclique` (mask `3` triples `(u,u-1,u+1)`).
- `T_cover` is GL-equivalent to `⟨4⟩` (Phase 0, exact), so its spectral value is exactly 4
  for every spectral point (not `3.396`).
- A sparse 77 tensor with entries on both non-clique pattern orbits `3` and `5` can be
  obtained from any such example by applying the mode swaps; the arithmetic analysis is
  pattern-independent and applies to all sound tensors.

### 2.4 Non-cut geometric spectral points: audit
- **supremum `P` over compatible systems:** monotone, submultiplicative, normalised, so
  `2^{P/Δ}` is a valid capacity bound; but `P` is the *largest* value over systems, while
  capacity needs the *infimum* `min_φ φ(T)=Q~(T)`. `P` is not evaluable on fitting tensors
  by the paper's theorems (only on abelian codes / scored exterior powers, where all systems
  agree) and cannot certify a value below 4. Not a route.
- **Scored exterior powers (App. B):** pinned system-independent values, but no
  exterior-power tensor is known to dominate a sound 7-dim-leg tensor; order-3 GL
  equivalence is impossible (`binom(n,k)=7` only `(7,1),(7,6)`, and sums of three `{1,6}`
  never divisible by 7); the Thm B.1 dual diagnostics for candidate rank-1 sectors are
  12–65 (Phase 0, Monte-Carlo diagnostic), far above 4. No sub-θ certificate.
- **Entropy / CVZ identity-filter point `E_θ=2^{Σθ_i H(ρ_i)}`:** fails restriction
  monotonicity (explicit restriction increases entropy 0.865857 → 1.584963 bits); not a
  capacity functional.
- **Valuation / p-adic aspect:** field-extension invariance only; modular spectral points
  are a closed subset of ordinary spectral points; p-adic valuation is not a semiring
  homomorphism for the restriction preorder. No new evaluable value.
- **Ordinary compatible systems (non-cut):** they are genuine spectral points and
  degeneration-monotone, but the paper gives no evaluation theorem for P3/77 pattern
  tensors. The only universal lower bound is `φ_x(T) >= Q~(T) >= Θ(C7)`. On generic tensors
  in any 77-support space, `Q(T)>=4` (next section), so **every** spectral point (cut or
  non-cut) is `>=4` there. On special sparse tensors that fail the dominance open set, no
  below-θ value is constructed; the exact missing lemma remains
  ```
  ML1: explicit sound sparse T (e.g. P3 or 77-support) with Q~(T) < θ(C7),
       equivalently a restriction-monotone multiplicative normalised H with H(T)<θ;
  ML2: or a proof that Q~(T) >= θ(C7) (or >= 4) for all sound T.
  ```
- Calibration carried over from Phase 0 (`outputs/verify_core.json` of w1 Phase 0): `C5`
  clique cut value 5 ≥ √5; `K2` `⟨2⟩` gives 2 (Θ(K2)=1); edgeless `m` gives `m` exactly;
  `D_I(q)` normalisation verified for q=2,3,5,7; `G27` not a fitting-tensor calibration
  (graph-level Haemers `7<9` is a different object).

---

## 3. Generic `Q(T) >= 4` dominance for 77-support tensors (`dominance_d4.py`)

### 3.1 Theorem (generic plain-subrank dominance)
Let `S` be one of the three 77-support sound families and
`V_S = {T ∈ C^{7×7×7} : T_t = 0 for t ∉ S}`. Let `D4 = Σ_{i=0}^3 e_i⊗e_i⊗e_i ∈ C^{4×4×4}`.
Suppose there exist `T0 ∈ V_S` and linear maps `A,B,C : C^7 → C^4` with
```
(A⊗B⊗C) T0 = c D4,   c ≠ 0,
```
and suppose the derivative of `(A,B,C) ↦ (A⊗B⊗C)T0` at `(A,B,C)` is **surjective** onto
`C^{4×4×4}` (64×84 maps-only Jacobian of rank 64). Then there is a Euclidean open
neighbourhood `W` of `T0` in `V_S` such that every `T ∈ W` admits maps `A',B',C'` with
`(A'⊗B'⊗C')T = c' D4` (`c'≠0`), i.e. `D4 ≤ T` and `Q(T) >= 4`. Consequently the locus
`{T ∈ V_S : Q(T) ≥ 4}` contains a nonempty Euclidean open set, hence is Zariski-open dense
in `V_S`; **`Q(T) >= 4` for Zariski-generic `T` in every 77-support space**.

*Proof.* Define `Φ(T,A,B,C)=(A⊗B⊗C)T`. The maps-only derivative `L: (C^{4×7})^3 → C^{4×4×4}`
is surjective, so `Φ` is a submersion in the map variables at `(T0,A0,B0,C0)` and
`Φ(T0,A0,B0,C0)=cD4`. By the implicit function theorem (analytic/algebraic), for all `T`
near `T0` in `V_S` there are maps near `A0,B0,C0` with `Φ(T,A,B,C)=cD4`. The projection of
the incidence variety `{Φ=cD4}` to `V_S` therefore contains an open neighborhood of `T0`.
Since the incidence variety is algebraic/constructible, this image is Zariski dense and
contains a nonempty Zariski-open subset of the irreducible linear space `V_S`. (Over Q, the
witnesses below are rational points with rational maps; scaling one map gives `D4 ≤ T0` over
Q as well.) ∎

Mode permutations: `V_{357} → V_{367}` (swap modes 1↔2) and `V_{357} → V_{567}` (swap modes
0↔2) are linear isomorphisms mapping `D4` to `D4`; surjectivity of the maps-only derivative
is preserved. Hence the theorem holds for all three maximal 77 families.

### 3.2 Verified witnesses (`outputs/dominance_d4.json`)
Each witness has integer `A,B,C` (4×7), rational `T0` supported in the indicated 77 family
with all 7 true diagonal entries nonzero; `apply_maps` in `dominance_d4.py` recomputes the
64 entries `(A⊗B⊗C)T0` exactly over `Q` and checks equality with `c D4`; the maps-only
Jacobian is built exactly and its rank is computed modulo two large primes
(`1000003`, `1000033`); rank 64 mod either prime certifies rank 64 over `Q`.

| witness | family | nonzero `T0` entries | diag nonzero | `(A⊗B⊗C)T0 = cD4` exact | maps-only rank mod p1/p2 |
|---|---|---:|---|---|---:|
| lead `dominance_lift.json` | `{3,5,7}` | 64 | yes | yes (`c=1` after scaling, rational) | 64 / 64 |
| w5 `exact_dominance_witness.json` | `{5,6,7}` | 64 | yes | yes (`c=1`, integer/denominator) | 64 / 64 |
| own witness (seed 1, this script) | `{3,5,7}` | 74 | yes | yes (`c=1`, rational T int maps) | 64 / 64 |

Support patterns of the nonzero entries: lead `[3,5,7]`, w5 `[5,6,7]`, own `[3,5,7]` (all
within the claimed family; true diagonal tuples present). The own witness was generated
deterministically in `dominance_d4.py` (`make_own_witness`, seed 1): random integer maps
`A,B,C ∈ {-3,…,3}`, solve the linear system `(A⊗B⊗C)T=D4` over `Q` in the 77 support
coefficients with random free parameters, accept when all diagonal entries are nonzero and
maps-only rank is 64.

### 3.3 Caveats (must be quoted with the theorem)
- `T_cover` (clique-cover) and the w4 sparse `T4` are **singular** base points: maps-only
  Jacobian rank is 40/64 (reproduced in Phase 0/1), not submersions. The theorem therefore
  does **not** say every 77- or P3-support tensor has `Q>=4`; it proves a nonempty
  Zariski-open dense subset. (Independently, `T_cover` has value 4 and `T4` has `Q=4`
  exactly, but not via this submersion argument.)
- The generic 77 theorem does **not** directly cover the smaller P3 subspace `V_{P3} ⊂
  V_{77}`; a separate base point inside P3 would be needed (its maps-only derivative at the
  known P3 `T4` is again rank 40). Numerically, unconstrained least-squares searches for a
  `D4`-restriction on some random sparse P3 tensors stalled at residual `√3`; this is only a
  numerical diagnostic and is not used as a claim.
- The remaining escape for `Q~ < θ` is therefore special sparse P3/77 tensors (support
  avoiding the open dominated locus); for them no lower bound beyond `Q~(T) >= Θ(C7)` and
  the cut/geometric `>=4` floors is known, and no `<θ` construction exists.

---

## 4. Files / reproduction
- `scripts/verify_77.py` → `outputs/verify_77.json`: exact twin-partition enumeration,
  7 sound subsets, 3 maximal 77 families, counts, support lists, permutation isomorphisms,
  all-ones ranks.
- `scripts/dominance_d4.py` → `outputs/dominance_d4.json`: exact verification of lead and
  w5 witnesses plus own rational witness; equality over Q and mod-p rank 64; theorem
  statement and caveats.
- `scripts/arithmetic_sparse.py` → `outputs/arithmetic_sparse.json`: exact ranks, cut
  integrals, two-point collapse, convex-envelope `U`, calibration, obstruction summary on
  the explicit sparse tensors of §2.3.
- `scripts/lib_exact.py`: exact rational tensor / modular rank utilities (copied from
  Phase 0 w1).

Run:
```
cd scripts
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_77.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error dominance_d4.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error arithmetic_sparse.py
```
`README.md`, `submission.json` are in this directory.
