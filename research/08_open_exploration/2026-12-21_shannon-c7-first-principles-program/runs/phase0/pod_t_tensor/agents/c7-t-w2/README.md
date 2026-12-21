# c7-t-w2 — Classification of fitting tensors and exact rank invariants

**Scope:** original brief on clique-fitting tensors for `C7`, extended by
`ADDENDUM_T_FITTING.md` and the lead's late messages to sound pattern-fitting
tensors: `P3`-star (63 triples) and `P4`-path (189 quadruples), the adapted
monomial degeneration certificates, escape supports, and plain subrank `Q(T)`.

All rank computations are exact: integer Bareiss elimination over `Q` and
Gaussian elimination over `F_p` for `p = 2,3,5,7,11,13`. Floats appear **only**
in entropy diagnostics and in explicitly-labelled least-squares subrank probes
(not proofs). No writes outside this directory. Scripts:
`scripts/lib_exact.py`, `scripts/step1_named_d3.py`,
`scripts/explore_rank_loci.py`, `scripts/p3_explore.py`,
`scripts/final_w2.py`.

Captured results: `outputs/step1_named_d3.json`, `outputs/explore_rank_loci.json`,
`outputs/p3_explore.json`, `outputs/final_w2.json`.

---

## 1. Definitions and support sizes

* `C7`-fitting (`K3` clique support, order 3): `T(u1,u2,u3)=0` unless the set of
  coordinates is a clique (size 1 or 2); nonzero diagonal. Support
  `7 + 7(2^3-2) = 49`; after diagonal normalisation 42 free off-diagonal
  parameters.
* `P3`-star fitting (centre mode 1): `T(u1,u2,u3)=0` unless `u1 ≃ u2` and
  `u1 ≃ u3` (closed adjacency). Support `7·3^2 = 63` (49 clique + 14 extra
  non-clique triples `(u,u±1,u∓1)`); 56 free parameters after normalisation.
* `P4`-path fitting: `T(u1,u2,u3,u4)=0` unless `u1≃u2, u2≃u3, u3≃u4`.
  Support `7·3^3 = 189`.
* All `P3`/`P4` support counts were checked exactly by brute force.

**Fact B floor.** For every nontrivial cut of every sound family the flattening
rank is `≥4`: if a cut flattening rank were `≤3`, then for `T^{⊗2}` (fitting
`C7^{⊠2}`) its doubled cut flattening has rank `R^2 ≤9`; restricting rows and
columns to an independent 10-set of `C7^{⊠2}` (known `α(C7^{⊠2})=10`) gives a
nonzero 10×10 diagonal submatrix, forcing rank `≥10`, contradiction. Thus
patterns `(3,3,3)`, `(3,3,4)` etc. cannot occur over any field.

---

## 2. Clique-fitting order 3: exact named-tensor table

Flattening ranks below are identical over `Q` and `F_2,F_3,F_5,F_7,F_11,F_13`
unless stated. Entropy = `−tr ρ log2 ρ` for the diagonal-reduced flattening
density matrix, identity basis (diagnostic only).

| tensor (d=3) | mode ranks `(0|12, 1|02, 2|01)` | entropy bits (3 cuts) |
|---|---|---|
| `diag=<7>` | `(7,7,7)` | `2.807355, 2.807355, 2.807355` |
| `T_clique` (all-ones on 49 support) | `(7,7,7)` | `2.284284 ×3` |
| `T_edge_sum = Σ_edges (e_v+e_{v+1})^{⊗3}` | `(7,7,7)` | `2.284284 ×3` |
| `T_cover` (disjoint 4-clique cover `{0,1},{2,3},{4,5},{6}`) | `(4,4,4)` | `1.763856 ×3` |
| overlapping 4-clique cover `{0,1},{1,2},{3,4},{5,6}` | `(4,4,4)` over Q and all odd `F_p` (diag entry 2 at vertex 1; not fitting over `F_2`) | `1.812220 ×3` |
| `P3_allones` (63 ones) | `(7,7,7)` over Q; leaves drop to 6 mod 3 → `(7,6,6)` over `F_3` | `2.505831, 1.999371, 1.999371` |
| `P3_extras_only` (diag + 14 extras) | `(7,7,7)` all fields | `2.807355 ×3` |
| `T_clique + θ·(14 extras)`, `θ=1` | `(7,7,7)` Q; `(7,6,6)` mod3 | `2.505831, 1.999371, 1.999371` |
| `T_clique + θ·(14 extras)`, `θ=-1` | `(7,7,7)` all fields | `2.505831, 2.705621, 2.705621` |

### Tensor rank / Koszul / slice / subrank bounds (d=3)

* `T_cover`: tensor rank **exactly 4** (4-term clique decomposition; flattening
  lower bound 4); slice rank = partition rank **exactly 4** (≥4 by Fact B, ≤
  tensor rank). Koszul ranks `p=0..5 = (4,24,60,80,60,24)` over `F_2,F_3`,
  border-rank LB 4.
* Any 4-clique-supported rank-one sum (including the overlapping cover): tensor
  rank exactly 4 and slice/partition rank exactly 4.
* `T_edge_sum`: tensor rank **exactly 7** (flattening LB 7, explicit 7 rank-one
  terms `(e_v+e_{v+1})^{⊗3}`); slice rank in `[4,7]`.
* `T_clique`: explicit decomposition
  `T_clique = Σ_edges (e_v+e_{v+1})^{⊗3} − Σ_v e_v^{⊗3}` gives rank `≤14`;
  Koszul ranks `p=0..5 = (7,48,140,202,140,48)` over `F_2,F_3` (matching prior
  w18 and all tested primes there) give tensor/border-rank LB **11** over `Q`
  and all these fields. Certified: `11 ≤ rank ≤ 14`; slice/partition rank in
  `[4,7]` (`≤7` via the 7 first-coordinate slices).
* `diag=<7>`: rank exactly 7 (flattening LB 7; Koszul ranks `7·C(6,p)`).
* A rank-1 or `1⊗2`-decomposable `T=u⊗M` cannot be a fitting tensor with
  nonzero diagonal all vertices (proof: full-support `u` forces `M` diagonal,
  then a non-adjacent pair gives a forbidden nonzero entry). Thus every
  fitting tensor is genuinely 3-way in this strict sense.
* `Q(T)` asymptotic subrank: for every fitting tensor `Q~(T) ≥ Θ(C7) ≥
  3.2588407547461085` (diagonal restriction to independent sets). For
  `T_cover`, `Q~(T_cover) ≤ 4` (tensor rank 4), so `3.25884 ≤ Q~ ≤ 4`. For
  `T_clique`, Stage-30 `⟨4⟩ ≤_deg T_clique` gives `Q~ ≥ 4`, flattening gives
  `Q~ ≤ 7`.

### Order 4 clique-fitting (original brief)

Exact all-cut ranks, identical over Q and all tested primes:
`1|3` cuts are `(0|123,1|023,2|013,012|3)`, `2|2` cuts `(01|23,02|13,12|03)`.

| d=4 tensor | 1\|3 ranks | 2\|2 ranks |
|---|---|---|
| `T_clique` (all-ones 105) | `(7,7,7,7)` | `(14,14,14)` |
| `T_cover` | `(4,4,4,4)` | `(4,4,4)` |
| `T_diag` | `(7,7,7,7)` | `(7,7,7)` |
| `T_edge_sum` | `(7,7,7,7)` | `(14,14,14)` |

All seven cut ranks of `T_cover` equal 4, so the minimal tuple
`(4,4,4;4,4,4)` is attained (already by the clique cover). Over Q the
overlapping 4-clique cover likewise has `≤4` on every cut, hence exactly 4.

---

## 3. Low-rank loci / symmetric and circulant searches (d=3)

Exhaustive over the 14-parameter `S3`-symmetric clique-fitting family over
`F_2` (`2^14 = 16384`): flattening rank `(r,r,r)` distribution
`4: 7, 5: 126, 6: 1547, 7: 14704`. The **7** rank-4 symmetric tensors are
exactly the 7 disjoint clique covers (one per singleton vertex; one `D7` orbit).
So over `F_2` the only symmetric `(4,4,4)` tensors are the classical clique
covers. Random symmetric over `F_3,F_5,F_7` gave only rank 6 or 7.

Rotation-invariant clique-fitting (6 parameters) exhaustive `F_2,F_3,F_5`:
minimum rank tuples are `(6,6,7)`/`(6,7,6)`/`(7,6,6)` etc.; no rank ≤5 and no
`(4,4,4)`. Random full clique-fitting tensors over `F_p`: over `F_2` mostly
`(7,7,7)` with rare rank-6 modes; over `F_3,F_5,F_7` only `(7,7,7)`.

`P3`-star families:
* Rotation-invariant 9-orbit ansatz (diagonal + 8 offset values), exhaustive
  `F_2` (256) and `F_3` (6561): no rank ≤5; min observed `(6,6,7)` etc.
* Dihedral-invariant 5-orbit ansatz (diag + 4 pairs), exhaustive `F_2,F_3,F_5,F_7`:
  min over Q/char 0 style pattern `(6,...)`; characteristic-7 exhibits
  arithmetic rank-5 examples (mod-7 rank drops; not lifted/claimed over Q).
* 1500 random fully supported `P3` tensors per field: `F_3,F_5,F_7` all
  `(7,7,7)`; `F_2` still 1491/1500 `(7,7,7)`, a few rank-6 modes.
* `T_cover` is the only named `P3` tensor found with `(4,4,4)`.

No non-clique `P3`-fitting tensor of rank `<6` was found in these exact
searches; the generic type is `(7,7,7)`.

---

## 4. Adapted monomial degenerations and escape supports (lead/w4)

### 4.1 Verified lead certificate (`P3`, <4> ≤_deg)

`A=[2,3,6,4], B=[2,4,6,5], C=[1,2,0,5]`,
`α=(0,-60,60,0), β=(60,59,-60,-59), γ=(-60,1,0,59)`.
Independent exact check (`final_w2.py`, `outputs/final_w2.json`):
* diagonal tuples `[(2,2,1),(3,4,2),(6,6,0),(4,5,5)]` are all P3-allowed and
  all exponent sums are 0;
* among the 64 selected triples, the 6 non-diagonal P3-allowed ones (note:
  count is 6, not 8) all have exponent sum `≥ +1`, minimum `+1`;
* per-row minima over non-diagonal P3-allowed selected triples are
  `[61,1,1,118]` — matches the lead's numbers.

Consequence: every `P3`-fitting `T` nonzero on those four positions has
`⟨4⟩ ≤_deg T`, so every degeneration-monotone spectral point is `≥4`. A
fully-supported P3 tensor is sealed.

### 4.2 Feasible matchings hypergraph (from w4 file)

Loaded `agents/c7-t-w4/outputs/p3_degeneration_matchings.json`:
`8470` matchings `D` (hist over number of true diagonal tuples:
`0:5278, 1:2800, 2:378, 3:14`). Hyperedges `E_D=D\diag`, deduplicated:
`7952 = {size1:14, size2:322, size3:2338, size4:5278}`.
The 14 singleton hyperedges force 14 off-diagonal triples to be zero in any
escape support. Lead's hitting set `Z` (36 of 56 off-diagonals) independently
verifies to hit **all 7952** hyperedges; its complement `O` has 20 triples and
contains no `E_D`. Minimum hitting-set size `36` (lead/w4 MILP), so escape
supports need `≥36` off-diagonal zeros (`≤20` nonzero off-diagonals).
Random greedy collection found 391 distinct inclusion-maximal escape supports
with observed sizes all 20 (not an exhaustive orbit classification; this remains
open). Under the stabilizer of the centre-1 P3 support the natural symmetry is
`D7 × S2` (leaf swap); full `D7×S3` acts across the three centered variants.

### 4.3 Escape-support tensor invariants

For the lead maximum escape support `O` (20 off-diagonals + 7 diagonal):
* all-ones tensor on `diag+O` is P3-fitting;
* exact flattening ranks over `Q,F_2,F_3,F_5,F_7,F_11,F_13` are `(7,7,7)`;
* entropies (bits) `(2.473297, 2.309231, 2.177536)`;
* 60 random nonzero coefficient assignments on `O` over each `F_p`
  (`p=2,3,5,7`) gave `(7,7,7)` in all 240 cases.
Thus the sampled escape supports are generic full-rank; no small-rank candidate
was found. They remain the only supports not sealed by the monomial
degeneration; their `Q~` could only be bounded below by `Θ(C7)` unless an exact
plain-`<4>` restriction (see §5) is certified.

### 4.4 `P4` path order 4

Named P4-fitting tensor exact ranks over Q (and all primes unless noted):

| tensor | 1\|3 cuts `(0,1,2,3)` | 2\|2 cuts `(01|23,02|13,12|03)` |
|---|---|---|
| `P4_allones` (189) | `(7,7,7,7)` (mod 3: some cuts 6) | `(7,21,21)` |
| `P4_clique` (105) | `(7,7,7,7)` | `(14,14,14)` |
| `P4_cover` (thin 4-clique sum) | `(4,4,4,4)` | `(4,4,4)` |
| `P4_diag` | `(7,7,7,7)` | `(7,7,7)` |

Entropies (bits): `P4_allones` `(1.999371, 2.505831, 1.999371, 2.505831,
3.475698, 3.329882, 1.999371)` for cuts
`(0|123,1|023,01|23,2|013,02|13,12|03,012|3)`; `P4_clique` `1.696342` for the
thin `P4_cover` all seven cuts, `2.341272` / `2.719249` for `P4_clique`.
Adapted monomial degenerations: w4's `p4_lp_search.json` contains three
quadruples `D` with integer weights whose minimum over all 189 P4-allowed
quadruples is attained uniquely on the 4 tuples of `D`; our exact recheck
confirms all three (`n_minimizers=4`, `minimizers_equal_D=True`). So
fully-supported P4 tensors with those four entries nonzero are sealed `≥4`.
(No universal statement over all 189-support zero patterns is claimed here.)

---

## 5. Plain subrank `Q(T)` and `<4>` restriction

* Necessary: `<m> ≤ T` implies every cut flattening rank `≥m`; all fitting
  tensors have cut ranks `≥4`, so `m=4` is not obstructed by flattenings.
* **Exact/algebraic:** the lead's adapted monomial degeneration gives
  `⟨4⟩ ≤_deg T` for every P3-fitting `T` nonzero on the four certificate
  positions (e.g. all fully supported tensors), hence `Q~(T) ≥ 4` exactly for
  them. This uses the non-clique diagonal tuple `(3,4,2)`.
* **Plain Q(T) over R/C (numerical, not exact):** building `A,B,C ∈ R^{4×7}`
  and least-squares minimizing the 64 residuals `T(A_a,B_b,C_c)−δ_{abc}`
  converged to max residuals: `P3_allones 5.3e-15`,
  `P3_extras_only 3.5e-14`, `T_clique+extras(±1) ~3e-13`,
  `T_cover 6.7e-14`, `T_edge_sum ~1e-12`, random integer P3 tensors
  `~1e-12`, and the maximum escape-support all-ones tensor `3.5e-15`.
  Thus plain `<4> ≤ T` over R/C is strongly indicated for all tested
  P3-fitting tensors, including zero-pattern escape supports. No exact rational
  certificates were found; these residuals are **not** proofs. Consequently
  we found **no** tensor with `Q(T)=3`; the honest status is: generic/full
  P3 sealed at `Q~≥4` exactly via degeneration, plain `Q(T)≥4` strongly
  indicated numerically, exact algebraic proof of plain `Q≥4` for all
  P3-fitting/escape tensors remains open.
* Original universal monomial question: no pure monomial `<4>` degeneration
  using only the 7 true diagonal tuples exists. Discarding the 14 forced
  diagonal triples leaves 42 triples. For any two selected true diagonal
  tuples `(v_i,v_i,v_i),(v_j,v_j,v_j)` with `v_i≃v_j`, the two P3-allowed
  off-diagonal selected triples `(v_i,v_j,v_i)` and `(v_j,v_i,v_j)` force
  `β_j−β_i ≥1` and `β_i−β_j ≥1`, contradiction; hence the four vertices would
  have to be an independent set of `C7`, impossible (`α(C7)=3`). An LP search
  over all 840 ordered distinct 4-tuples confirmed infeasibility.

---

## 6. Honest limitations

* Full classification of the 42-dimensional clique-fitting space or the
  56-dimensional P3 space under `D7×S3×torus` was not completed; we provide
  exact invariant tables, exhaustive results on structured families, the
  hypergraph escape-support characterization, and explicit torus weight
  analysis conceptually (edge-block invariants `α_vβ_vγ_v`, `α'_vβ'_vγ'_v`).
* Tensor rank of `T_clique` is certified only in `[11,14]`; slice rank of
  non-rank-4 tensors is bounded `[4,7]`, not exact.
* Exact rational `<4>` restriction maps over Q were not constructed; plain
  subrank `≥4` is rigorously certified only through degeneration (border
  subrank), while direct restriction is numerical evidence.
* Escape-support orbit enumeration is partial (391 random maximal specimens,
  all size 20); no exhaustive orbit list.
* One relayed weight certificate from w4 does **not** verify as stated:
  `α=(0,-2,-4,-6,2,10,10), β=γ=(0,1,2,3,4,4,5)` has minimum `-2` on P3 and
  minimizers `{(1,0,0),(2,1,1),(3,2,2)}` (3 tuples; value at `(0,6,6)` is
  `10`, not a minimizer). The main lead certificate and all three P4
  certificates do verify exactly.
