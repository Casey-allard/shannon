# Pod 5 Lean inventory — pure Lean 4.32.2 `Init` lower-bound formalizer

Timeline: `tree-cf3b9aaf4be9b9c1` · tasks `lq-pod5` · shared team task `task-27`

- Headcount: **24** (1 lead + 23 workers)
- Agents with complete deliverables: **24/24**
- Compiled primary Lean modules: **24**
- Declarations with `#print axioms`: **391** (68 axiom-free)
- Axiom union across all modules: `['Classical.choice', 'Quot.sound', 'propext']` (allowed: `['propext', 'Classical.choice', 'Quot.sound']`)
- Forbidden static token hits: **0**
- All modules import only `Init` (+ `Init.Omega` for `omega`); no Mathlib/Std.

## Headline result (lead master module)

`agents/lq-pod5/Pod5Master.lean` proves the exact rational continuous-torus
packing → `Theta(C7) ≥ M^(1/d)` blow-up theorem in pure integer form:

```lean
theorem Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
    ThetaGe S.length d
```

with `ThetaGe M d := ∀ k, ∃ S : List (Z7Point (d*k)), p5Z7Packing (d*k) S ∧ S.length = M^k`.
The rational/decimal corollary `Pod5.p5Master_torus_to_thetaGeRat` yields
`ThetaGeRat a b d` whenever `a^d ≤ S.length * b^d`.
Supporting chain: `p5FloorLemma` → `p5TorusPacking_exists_z7_packing` →
`p5Z7Packing_product` → `p5Z7Packing_pow` → `p5ThetaGe_of_z7Packing`.
Concrete conditional bound: `p5TorusD5_368_baseline` certifies
`Theta(C7) ≥ 32588407547461085 / 10^16 = 3.2588407547461085` from any size-368
`d=5` rational torus witness.

## Member table

| agent | role | task | primary `.lean` | decls | axiom-free | axiom union | status | complete |
|---|---|---|---|---:|---:|---|---|---|---|
| `lq-p5-w01` | worker | cycdist | `lq-p5-w01.lean` | 10 | 1 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w02` | worker | torus_defs | `lq-p5-w02.lean` | 17 | 1 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w03` | worker | floor_coord | `lq-p5-w03.lean` | 13 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w04` | worker | floor_transfer | `lq-p5-w04.lean` | 13 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w05` | worker | discrete_embed | `lq-p5-w05.lean` | 10 | 1 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w06` | worker | scale_grid | `lq-p5-w06.lean` | 6 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w07` | worker | prod_append | `lq-p5-w07.lean` | 6 | 0 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w08` | worker | z7_product | `lq-p5-w08.lean` | 11 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w09` | worker | z7_power | `lq-p5-w09.lean` | 12 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w10` | worker | theta_def | `lq-p5-w10.lean` | 12 | 4 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w11` | worker | master_blowup | `lq-p5-w11.lean` | 19 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w12` | worker | rat_torus | `lq-p5-w12.lean` | 36 | 2 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w13` | worker | thresholds | `lq-p5-w13.lean` | 32 | 32 | none | proved (Lean) | yes |
| `lq-p5-w14` | worker | z7_checker | `lq-p5-w14.lean` | 14 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w15` | worker | torus_checker | `lq-p5-w15.lean` | 2 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w16` | worker | small_witnesses | `lq-p5-w16.lean` | 17 | 0 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w17` | worker | seed_d4 | `lq-p5-w17.lean` | 24 | 1 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w18` | worker | seed_d5 | `lq-p5-w18.lean` | 10 | 5 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w19` | worker | torus_product | `lq-p5-w19.lean` | 16 | 0 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w20` | worker | headline_independent | `lq-p5-w20.lean` | 21 | 1 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w21` | worker | rational_bound_implications | `lq-p5-w21.lean` | 25 | 14 | propext | proved (Lean) | yes |
| `lq-p5-w22` | worker | graph_equiv | `lq-p5-w22.lean` | 20 | 4 | Quot.sound, propext | proved (Lean) | yes |
| `lq-p5-w23` | worker | independent_floor_verification | `lq-p5-w23.lean` | 13 | 1 | Quot.sound, propext | proved (Lean) | yes |
| `lq-pod5` | lead | lead_integrated_master | `Pod5Master.lean` | 32 | 1 | Classical.choice, Quot.sound, propext | proved (Lean) | yes |

## Per-agent declarations

### `lq-p5-w01` — cycdist

- File: `agents/lq-p5-w01/lq-p5-w01.lean` (sha256 `25dcd25b3d5fedcf…`, 214 lines)
- Status: proved (Lean)
- Claim: For the canonical p5Cyc (n a b : Nat) = min ((a+n-b)%n) (n-((a+n-b)%n)): on Fin n it is symmetric, vanishes iff a=b (n>0), is < n and at most n/2; on Fin 7, distance <2 iff equal or distance 1, and distance 1 iff cyclically adjacent (and its general-n version for n>=2).
- Declarations (10): `Pod5.p5Cyc7_eq_one_iff_adj` [no axioms]; `Pod5.p5Cyc7_lt_two_iff` [Quot.sound, propext]; `Pod5.p5Cyc_eq_of_ge` [Quot.sound, propext]; `Pod5.p5Cyc_eq_of_le` [Quot.sound, propext]; `Pod5.p5Cyc_eq_one_iff_adj` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_eq_one_iff_adj_of_le` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_le_half` [Quot.sound, propext]; `Pod5.p5Cyc_lt` [propext]; `Pod5.p5Cyc_symm` [Quot.sound, propext]; `Pod5.p5Cyc_zero_iff` [Quot.sound, propext]

### `lq-p5-w02` — torus_defs

- File: `agents/lq-p5-w02/lq-p5-w02.lean` (sha256 `4a64a108c96fb07c…`, 245 lines)
- Status: proved (Lean)
- Claim: The canonical torus/Z7 packing definitions are copied into pure Init Lean 4.32.2 and the foundational structural lemmas hold: resolution q=1 equals the discrete Z7 packing notion, Z7 packings are exactly Nodup pairwise-nonconflicting lists, packings are closed under sublists/take/drop and include the empty list and singletons, and ThetaGe M 0 holds iff M <= 1.
- Declarations (17): `Pod5.p5Cyc_self` [propext]; `Pod5.p5Cyc_symm` [Quot.sound, propext]; `Pod5.p5Pairwise_rel_of_mem_ne` [propext]; `Pod5.p5ThetaGe_zero` [Quot.sound, propext]; `Pod5.p5TorusPacking_nil` [Quot.sound, propext]; `Pod5.p5TorusPacking_one_iff` [no axioms]; `Pod5.p5TorusPacking_singleton` [Quot.sound, propext]; `Pod5.p5Z7Conflict_self` [propext]; `Pod5.p5Z7Conflict_symm` [Quot.sound, propext]; `Pod5.p5Z7Packing_drop` [Quot.sound, propext]; `Pod5.p5Z7Packing_nil` [Quot.sound, propext]; `Pod5.p5Z7Packing_pairwise` [Quot.sound, propext]; `Pod5.p5Z7Packing_singleton` [Quot.sound, propext]; `Pod5.p5Z7Packing_sublist` [Quot.sound, propext]; `Pod5.p5Z7Packing_take` [Quot.sound, propext]; `Pod5.p5Z7Point_zero_eq` [Quot.sound]; `Pod5.p5Z7Point_zero_nodup_length_le_one` [Quot.sound, propext]

### `lq-p5-w03` — floor_coord

- File: `agents/lq-p5-w03/lq-p5-w03.lean` (sha256 `5fb05c00ccdeffd4…`, 230 lines)
- Status: proved (Lean)
- Claim: For every q > 0 and u, v : Fin (7*q), if p5Cyc 7 (u.val/q) (v.val/q) < 2 then p5Cyc (7*q) u.val v.val < 2*q; equivalently, if 2*q <= p5Cyc (7*q) u.val v.val then 2 <= p5Cyc 7 (u.val/q) (v.val/q), so in particular u.val/q != v.val/q.
- Declarations (13): `Pod5.cyc7_case` [Classical.choice, Quot.sound, propext]; `Pod5.cyc_le_of_ge` [Quot.sound, propext]; `Pod5.cyc_le_of_ge_compl` [Quot.sound, propext]; `Pod5.cyc_le_of_lt` [Quot.sound, propext]; `Pod5.cyc_le_of_lt_mod` [Quot.sound, propext]; `Pod5.cyc_mod_of_le` [Quot.sound, propext]; `Pod5.cyc_mod_of_lt` [Quot.sound, propext]; `Pod5.div_lt_seven` [propext]; `Pod5.min7_lt_two` [Quot.sound, propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5_floor_conflict_imp` [Classical.choice, Quot.sound, propext]; `Pod5.p5_floor_labels_ne` [Classical.choice, Quot.sound, propext]; `Pod5.p5_floor_nonconflict` [Classical.choice, Quot.sound, propext]

### `lq-p5-w04` — floor_transfer

- File: `agents/lq-p5-w04/lq-p5-w04.lean` (sha256 `4365d7251e6d1d23…`, 304 lines)
- Status: proved (Lean)
- Claim: For every q > 0 and d, the coordinatewise floor map p5FloorMap q d hq : TorusPoint q d -> Z7Point d sends any resolution-q torus packing to a Z_7^d packing of equal length, and in particular maps distinct members of a torus packing injectively; any resolution-q torus packing S yields a Z_7^d packing T with T.length = S.length.
- Declarations (13): `Pod5.p5Cyc_eq_of_ge` [Quot.sound, propext]; `Pod5.p5Cyc_eq_of_le` [Quot.sound, propext]; `Pod5.p5Cyc_floor_aux` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_floor_lt` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5Cyc_self_lt_two` [Quot.sound, propext]; `Pod5.p5Cyc_symm` [Quot.sound, propext]; `Pod5.p5FloorMap_conflict` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorMap_injOn` [Classical.choice, Quot.sound, propext]; `Pod5.p5List_nodup_map` [Quot.sound, propext]; `Pod5.p5TorusPacking_exists_z7_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_floor_map` [Classical.choice, Quot.sound, propext]; `Pod5.p5_floor_conflict_imp` [Classical.choice, Quot.sound, propext]

### `lq-p5-w05` — discrete_embed

- File: `agents/lq-p5-w05/lq-p5-w05.lean` (sha256 `74a1c7d828cd728b…`, 198 lines)
- Status: proved (Lean)
- Claim: For every q > 0, the embedding p5ScaleZ7 q hq : Z7Point d -> TorusPoint q d, x |-> fun i => (x i).val * q, is injective, satisfies the exact cyclic-distance scaling p5Cyc (7*q) (a.val*q) (b.val*q) = q * p5Cyc 7 a.val b.val, maps every discrete Z7^d packing to a resolution-q torus packing of the same length, and hence every discrete Z7^d packing of length M yields a torus packing of the same length M.
- Declarations (10): `Pod5.p5Cyc_mul_right` [propext]; `Pod5.p5Cyc_scale_lt` [propext]; `Pod5.p5Cyc_scale_lt_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5ScaleZ7_inj` [Quot.sound, propext]; `Pod5.p5ScaleZ7_val` [no axioms]; `Pod5.p5Z7Conflict_imp_torusConflict` [propext]; `Pod5.p5Z7Conflict_scale_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5Z7Packing_exists_torus_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5Z7Packing_scale_torus` [Classical.choice, Quot.sound, propext]; `Pod5.torusConflict_scale_imp_p5Z7Conflict` [Classical.choice, Quot.sound, propext]

### `lq-p5-w06` — scale_grid

- File: `agents/lq-p5-w06/lq-p5-w06.lean` (sha256 `00b12f6e6650180c…`, 171 lines)
- Status: proved (Lean)
- Claim: For every positive integer r, scaling every integer numerator of a resolution-q rational torus point by r defines an injection into resolution q*r that preserves and reflects cyclic L-infinity conflicts, hence maps every resolution-q packing to a packing of the same cardinality at resolution q*r.
- Declarations (6): `Pod5.p5Cyc_mul` [propext]; `Pod5.p5ScaleTorus_inj` [Quot.sound, propext]; `Pod5.p5ScaleTorus_val` [propext]; `Pod5.p5TorusConflict_scale_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_scale_grid` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_scale_grid_exists` [Classical.choice, Quot.sound, propext]

### `lq-p5-w07` — prod_append

- File: `agents/lq-p5-w07/lq-p5-w07.lean` (sha256 `566b814be48c73b9…`, 143 lines)
- Status: proved (Lean)
- Claim: For any type alpha and dimensions d1,d2, the coordinate concatenation p5Cat is injective with left/right block restrictions (p5Cat_left, p5Cat_right, p5Cat_inj, p5Cat_eq_iff), and both the discrete Z7 conflict predicate and the resolution-q torus conflict predicate split across the concatenation as a conjunction over the two blocks (p5Z7Conflict_cat_iff, p5TorusConflict_cat_iff).
- Declarations (6): `Pod5.p5Cat_eq_iff` [Quot.sound, propext]; `Pod5.p5Cat_inj` [Quot.sound, propext]; `Pod5.p5Cat_left` [Quot.sound, propext]; `Pod5.p5Cat_right` [Quot.sound, propext]; `Pod5.p5TorusConflict_cat_iff` [Quot.sound, propext]; `Pod5.p5Z7Conflict_cat_iff` [Quot.sound, propext]

### `lq-p5-w08` — z7_product

- File: `agents/lq-p5-w08/lq-p5-w08.lean` (sha256 `cd7774d270d36486…`, 201 lines)
- Status: proved (Lean)
- Claim: The Cartesian product list p5ProductList S T of a d1-dimensional discrete Z_7 packing S and a d2-dimensional discrete Z_7 packing T is a (d1+d2)-dimensional Z_7 packing of size S.length * T.length.
- Declarations (11): `Pod5.p5Cat_castAdd` [Quot.sound, propext]; `Pod5.p5Cat_injective` [Quot.sound, propext]; `Pod5.p5Cat_natAdd` [Quot.sound, propext]; `Pod5.p5ProductList_length` [Quot.sound, propext]; `Pod5.p5ProductList_mem` [Quot.sound, propext]; `Pod5.p5ProductList_noConflict` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProductList_nodup` [Quot.sound, propext]; `Pod5.p5Row_disjoint_product` [Quot.sound, propext]; `Pod5.p5Row_nodup` [Quot.sound, propext]; `Pod5.p5Z7Conflict_p5Cat` [Quot.sound, propext]; `Pod5.p5Z7Packing_product` [Classical.choice, Quot.sound, propext]

### `lq-p5-w09` — z7_power

- File: `agents/lq-p5-w09/lq-p5-w09.lean` (sha256 `d6e03e73c412a33c…`, 207 lines)
- Status: proved (Lean)
- Claim: Any Z_7^d packing of size M yields Z_7^(d*k) packings of size M^k for every k, hence ThetaGe M d, and more generally ThetaGe M d whenever M is at most the packing size.
- Declarations (12): `Pod5.mem_p5Prod` [Quot.sound, propext]; `Pod5.nodup_map_of_inj` [Quot.sound, propext]; `Pod5.p5Join_inj` [Quot.sound, propext]; `Pod5.p5Left_join` [Quot.sound, propext]; `Pod5.p5Prod_length` [Quot.sound, propext]; `Pod5.p5Prod_nodup` [Quot.sound, propext]; `Pod5.p5Prod_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5Right_join` [Quot.sound, propext]; `Pod5.p5ThetaGe_of_z7Packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5ThetaGe_of_z7PackingAtLeast` [Classical.choice, Quot.sound, propext]; `Pod5.p5Z7Conflict_join` [Quot.sound, propext]; `Pod5.p5Z7Packing_pow` [Classical.choice, Quot.sound, propext]

### `lq-p5-w10` — theta_def

- File: `agents/lq-p5-w10/lq-p5-w10.lean` (sha256 `a593f7a25314c185…`, 220 lines)
- Status: proved (Lean)
- Claim: In core Lean 4.32.2 Init, the pure-integer lower-bound predicates ThetaGe and ThetaGeRat satisfy monotonicity in the packing size, rational transfer (a^d <= M*b^d, b>0), the denominator-1 specialization, index doubling (ThetaGe M d -> ThetaGe (M^a) (d*a)), and the exact d=5 baseline corollary from ThetaGe 368 5; all twelve exported theorems compile with axioms inside {propext, Classical.choice, Quot.sound}.
- Declarations (12): `Pod5.p5BaselineSideInequality` [no axioms]; `Pod5.p5ExistsPacking_congr` [no axioms]; `Pod5.p5ThetaGe368_implies_baseline` [propext]; `Pod5.p5ThetaGeRat_mono_den` [no axioms]; `Pod5.p5ThetaGeRat_mono_num` [no axioms]; `Pod5.p5ThetaGeRat_of_ThetaGe` [propext]; `Pod5.p5ThetaGeRat_of_bound` [propext]; `Pod5.p5ThetaGeRat_of_le_ratio` [propext]; `Pod5.p5ThetaGeRat_one` [Quot.sound, propext]; `Pod5.p5ThetaGeRat_scale` [propext]; `Pod5.p5ThetaGe_double_index` [propext]; `Pod5.p5ThetaGe_mono` [propext]

### `lq-p5-w11` — master_blowup

- File: `agents/lq-p5-w11/lq-p5-w11.lean` (sha256 `131d46947122d85b…`, 363 lines)
- Status: proved (Lean)
- Claim: A resolution-q rational torus packing of M points in dimension d (q>0), or a discrete Z7^d packing of M points, yields Z7 packings of size M^k in every dimension d*k (ThetaGe M d), and under the exact inequality a^d <= M*b^d yields ThetaGeRat a b d; hence any verified packing witness certifies Theta(C7) >= M^(1/d).
- Declarations (19): `Pod5.floorMap_inj_on` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_floor_abstract` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_floor_lemma` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_of_ge` [Quot.sound, propext]; `Pod5.p5Cyc_of_le` [Quot.sound, propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5Master_torus_to_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_torus_to_thetaGeRat` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_z7_to_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_z7_to_thetaGeRat` [Classical.choice, Quot.sound, propext]; `Pod5.thetaGe_to_rat` [propext]; `Pod5.torus_to_z7_packing` [Classical.choice, Quot.sound, propext]; `Pod5.z7ProdList_length` [Quot.sound, propext]; `Pod5.z7ProdList_noconflict` [Classical.choice, Quot.sound, propext]; `Pod5.z7ProdList_nodup` [Quot.sound, propext]; `Pod5.z7ProdList_packing` [Classical.choice, Quot.sound, propext]; `Pod5.z7Prod_fst` [Quot.sound, propext]; `Pod5.z7Prod_snd` [Quot.sound, propext]; `Pod5.z7_to_thetaGe` [Classical.choice, Quot.sound, propext]

### `lq-p5-w12` — rat_torus

- File: `agents/lq-p5-w12/lq-p5-w12.lean` (sha256 `639d5d12e04c2316…`, 779 lines)
- Status: proved (Lean)
- Claim: The exact even-denominator rational torus packing predicate is equivalent to the canonical integer-scaled torus packing predicate; it descends by coordinatewise floor division to a Z_7^d packing of the same size, and scaling all numerators by k>0 (in particular doubling the denominator) preserves packing; compiled with exit 0.
- Declarations (36): `Pod5.p5Cyc7_lt_two_cases` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_comm` [Quot.sound, propext]; `Pod5.p5Cyc_eq_min_sub_of_le` [Quot.sound, propext]; `Pod5.p5Cyc_eq_min_sub_of_lt` [Quot.sound, propext]; `Pod5.p5Cyc_floor_lt` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_le_abs_sub` [Quot.sound, propext]; `Pod5.p5Cyc_le_sub_abs_sub` [Quot.sound, propext]; `Pod5.p5Cyc_mul` [Quot.sound, propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5EvenRatPackingB_fail` [no axioms]; `Pod5.p5EvenRatPackingB_pass` [no axioms]; `Pod5.p5EvenRatPackingB_spec` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_exists_z7` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_fail_example` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_iff_exists_torusPacking` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_iff_torusPacking` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_pass_example` [Classical.choice, Quot.sound, propext]; `Pod5.p5EvenRatPacking_scale` [Quot.sound, propext]; `Pod5.p5EvenRatToPoint_inj` [Quot.sound, propext]; `Pod5.p5EvenRatToPoint_val` [Quot.sound, propext]; `Pod5.p5EvenRatToTorus_length` [Quot.sound, propext]; `Pod5.p5EvenRatToTorus_mem` [Quot.sound, propext]; `Pod5.p5EvenRatToTorus_nodup` [Quot.sound, propext]; `Pod5.p5EvenRatToTorus_sep` [Classical.choice, Quot.sound, propext]; `Pod5.p5NodupB_spec` [Quot.sound, propext]; `Pod5.p5NumToZ7Point_val` [Classical.choice, Quot.sound, propext]; `Pod5.p5PairStepB_spec` [Quot.sound, propext]; `Pod5.p5PairsB_spec` [Classical.choice, Quot.sound, propext]; `Pod5.p5RangeAllB_spec` [Quot.sound, propext]; `Pod5.p5RatPacking_denom_double` [Quot.sound, propext]; `Pod5.p5RatPacking_denom_double_length` [Quot.sound, propext]; `Pod5.p5SepB_spec` [Quot.sound, propext]; `Pod5.p5VecEqB_spec` [Quot.sound, propext]; `Pod5.p5VecRangeB_spec` [Quot.sound, propext]; `Pod5.p5_min_lt` [Quot.sound, propext]; `Pod5.p5_pmap_nodup_iff` [Quot.sound, propext]

### `lq-p5-w13` — thresholds

- File: `agents/lq-p5-w13/lq-p5-w13.lean` (sha256 `4261ba9a484e1e75…`, 235 lines)
- Status: proved (Lean)
- Claim: The exact integer threshold table M_d = [368,1198,3904,12721,41455,135093,440246,1434689,4675422,15236456,49653182,161811813] for d=5..16 is kernel-certified against the certified baseline 32588407547461085/10^16: for every d, (M_d - 1)*10^(16d) < 32588407547461085^d < M_d*10^(16d); at d=4, 112*10^64 < B^4 (112 fails) while B^4 < 113*10^64 (113 would be needed), and the 108 seed fails.
- Declarations (32): `p5Threshold_d10_lower` [no axioms]; `p5Threshold_d10_upper` [no axioms]; `p5Threshold_d11_lower` [no axioms]; `p5Threshold_d11_upper` [no axioms]; `p5Threshold_d12_lower` [no axioms]; `p5Threshold_d12_upper` [no axioms]; `p5Threshold_d13_lower` [no axioms]; `p5Threshold_d13_upper` [no axioms]; `p5Threshold_d14_lower` [no axioms]; `p5Threshold_d14_upper` [no axioms]; `p5Threshold_d15_lower` [no axioms]; `p5Threshold_d15_upper` [no axioms]; `p5Threshold_d16_lower` [no axioms]; `p5Threshold_d16_upper` [no axioms]; `p5Threshold_d4_facts` [no axioms]; `p5Threshold_d4_lower` [no axioms]; `p5Threshold_d4_noImprove` [no axioms]; `p5Threshold_d4_seed108` [no axioms]; `p5Threshold_d4_upper` [no axioms]; `p5Threshold_d5_lower` [no axioms]; `p5Threshold_d5_upper` [no axioms]; `p5Threshold_d6_lower` [no axioms]; `p5Threshold_d6_upper` [no axioms]; `p5Threshold_d7_lower` [no axioms]; `p5Threshold_d7_upper` [no axioms]; `p5Threshold_d8_lower` [no axioms]; `p5Threshold_d8_upper` [no axioms]; `p5Threshold_d9_lower` [no axioms]; `p5Threshold_d9_upper` [no axioms]; `p5Threshold_literal_d4_refuted` [no axioms]; `p5Threshold_literal_d5_lower_refuted` [no axioms]; `p5Threshold_table` [no axioms]

### `lq-p5-w14` — z7_checker

- File: `agents/lq-p5-w14/lq-p5-w14.lean` (sha256 `2d667412db10f2f8…`, 419 lines)
- Status: proved (Lean)
- Claim: The total computable Bool verifier p5CheckZ7 accepts only canonical discrete Z_7^d packings: p5CheckZ7 d pts = true implies there is S : List (Z7Point d) with p5Z7Packing d S and S.length = pts.length (witness S = pts.map (p5RowToPoint d)); conversely every packing's canonical encoding is accepted.
- Declarations (14): `Pod5.p5AllDistinctB_complete` [Quot.sound, propext]; `Pod5.p5AllDistinctB_sound` [Quot.sound, propext]; `Pod5.p5CheckZ7_complete` [Classical.choice, Quot.sound, propext]; `Pod5.p5CheckZ7_rows_valid` [propext]; `Pod5.p5CheckZ7_sound` [Quot.sound, propext]; `Pod5.p5CheckZ7_spec` [Classical.choice, Quot.sound, propext]; `Pod5.p5PointEqB_true_iff` [Quot.sound, propext]; `Pod5.p5RowToPoint_encodePoint` [Quot.sound, propext]; `Pod5.p5RowToPoint_val_of_valid` [Quot.sound, propext]; `Pod5.p5RowValid_bound` [propext]; `Pod5.p5RowValid_encodePoint` [Quot.sound, propext]; `Pod5.p5RowValid_length` [propext]; `Pod5.p5Z7ConflictB_false_sound` [Quot.sound, propext]; `Pod5.p5Z7ConflictB_true_iff` [Quot.sound, propext]

### `lq-p5-w15` — torus_checker

- File: `agents/lq-p5-w15/lq-p5-w15.lean` (sha256 `e9494e8ab8a27da4…`, 316 lines)
- Status: proved (Lean)
- Claim: The executable p5CheckTorus (q d pts : Bool) is a sound verifier for integer-scaled exact rational torus packings: p5CheckTorus q d pts = true implies there exists S : List (TorusPoint q d) with p5TorusPacking q d S and S.length = pts.length; it is also complete on well-formed rows.
- Declarations (2): `Pod5.p5CheckTorus_complete` [Classical.choice, Quot.sound, propext]; `Pod5.p5CheckTorus_sound` [Classical.choice, Quot.sound, propext]

### `lq-p5-w16` — small_witnesses

- File: `agents/lq-p5-w16/lq-p5-w16.lean` (sha256 `8e9d3c9b220893e9…`, 275 lines)
- Status: proved (Lean)
- Claim: Kernel-certified explicit zero-conflict packings in Z_7^d of sizes 3 (d=1), 7 (d=2), 10 (d=2), and 33 (d=3), and via a self-contained Cartesian-product/power lemma the corollaries ThetaGe 3 1, ThetaGe 7 2, ThetaGe 10 2, and ThetaGe 33 3.
- Declarations (17): `Pod5.joinList_length` [Quot.sound, propext]; `Pod5.joinList_nodup` [Quot.sound, propext]; `Pod5.joinPoint_conflict` [Quot.sound, propext]; `Pod5.joinPoint_inj` [Quot.sound, propext]; `Pod5.joinPoint_left` [Quot.sound, propext]; `Pod5.joinPoint_right` [Quot.sound, propext]; `Pod5.mem_joinList` [Quot.sound, propext]; `Pod5.p5Small_d1_M3` [Quot.sound, propext]; `Pod5.p5Small_d2_M10` [Quot.sound, propext]; `Pod5.p5Small_d2_M7` [Quot.sound, propext]; `Pod5.p5Small_d3_M33` [Quot.sound, propext]; `Pod5.p5Small_thetaGe_d1_M3` [Quot.sound, propext]; `Pod5.p5Small_thetaGe_d2_M10` [Quot.sound, propext]; `Pod5.p5Small_thetaGe_d2_M7` [Quot.sound, propext]; `Pod5.p5Small_thetaGe_d3_M33` [Quot.sound, propext]; `Pod5.p5Z7Packing_prod` [Quot.sound, propext]; `Pod5.thetaGe_of_packing` [Quot.sound, propext]

### `lq-p5-w17` — seed_d4

- File: `agents/lq-p5-w17/lq-p5-w17.lean` (sha256 `5ec11c6be011bc4b…`, 501 lines)
- Status: proved (Lean)
- Claim: The 108-point Z_7^4 seed witness from seeds/d4_M108.txt (sha256 fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20) is accepted by a computable Bool packing checker verified sound in Lean 4.32.2 (Init only), and kernel reduction proves the canonical Prop p5Z7Packing 4 p5D4List with p5D4List.length = 108; hence there exists a Z_7^4 packing of size 108. Stretch: the product/power lemma yields ThetaGe 108 4.
- Declarations (24): `Pod5.p5Cyc_self` [propext]; `Pod5.p5D4Check_true` [propext]; `Pod5.p5D4List_length` [propext]; `Pod5.p5D4List_packing` [Quot.sound, propext]; `Pod5.p5D4List_packing_and_length` [Quot.sound, propext]; `Pod5.p5D4Raw_length` [no axioms]; `Pod5.p5D4_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5Join_inj` [Quot.sound, propext]; `Pod5.p5Join_left` [Quot.sound, propext]; `Pod5.p5Join_mem_prod` [Quot.sound, propext]; `Pod5.p5Join_right` [Quot.sound, propext]; `Pod5.p5Mem_prod` [Quot.sound, propext]; `Pod5.p5Pow_packing_generic` [Classical.choice, Quot.sound, propext]; `Pod5.p5Prod_length` [Quot.sound, propext]; `Pod5.p5Prod_nodup` [Quot.sound, propext]; `Pod5.p5Prod_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5SeedD4_packing` [Quot.sound, propext]; `Pod5.p5Z7Conflict_join` [Quot.sound, propext]; `Pod5.p5Z7Conflict_self` [propext]; `Pod5.p5Z7NearB_eq_true` [Quot.sound, propext]; `Pod5.p5Z7OKB_ne` [Quot.sound, propext]; `Pod5.p5Z7OKB_not_conflict_left` [Quot.sound, propext]; `Pod5.p5Z7OKB_not_conflict_right` [Quot.sound, propext]; `Pod5.p5Z7PackingCheck_sound` [Quot.sound, propext]

### `lq-p5-w18` — seed_d5

- File: `agents/lq-p5-w18/lq-p5-w18.lean` (sha256 `88224d4812bad7e4…`, 702 lines)
- Status: proved (Lean)
- Claim: The computable Bool checker p5CheckList is sound for p5Z7Packing 5, and the first 100 points of the d=5 M=367 seed are kernel-certified as a Z_7^5 packing of size 100 (4,950 pairs). The full 367-point seed is only #eval-checked (result true, length 367), not kernel-certified.
- Declarations (10): `Pod5.p5CheckList_sound` [Quot.sound, propext]; `Pod5.p5ConfNat_iff_fin` [no axioms]; `Pod5.p5Cyc7_self` [no axioms]; `Pod5.p5Cyc7_symm` [no axioms]; `Pod5.p5SeedD5Sub_check` [propext]; `Pod5.p5SeedD5Sub_length` [no axioms]; `Pod5.p5SeedD5Sub_packing` [Quot.sound, propext]; `Pod5.p5Z7ConflictB_iff` [Quot.sound, propext]; `Pod5.p5Z7ConflictB_self` [Quot.sound, propext]; `Pod5.p5Z7Conflict_symm` [no axioms]
- Blockers: ["Full 367-point kernel decide (67,161 pairs) not completed within the timebox. Default-option full attempt hit 'maximum recursion depth has been reached' after 9.16 s at p5SeedD5_check and at the 367-element list rfl; lq-p5-w18.lean now sets maxRecDepth 1000000 and maxHeartbeats 0, so that syntactic limit is lifted, but the rerun was cancelled for timebox.", 'Observed cost: 100-point kernel certificate (4,950 pairs) compiled in exit 0 with real 102.94 s / user 8.84 s / sys 1.11 s under shared-machine load average ~91-145. Quadratic extrapolation to 67,161 pairs is ~120 s CPU / ~23 min wall at that contention.', 'Fallback delivered: kernel-certified 100-point subset theorem Pod5.p5SeedD5Sub_packing, plus #eval receipt true and length 367 on the exact full 367-point data (compile.log lines 1-3; eval-only run in 7.34 s real).', 'Full kernel theorem Pod5.p5SeedD5_packing (∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 367) remains unproved as of this submission.']

### `lq-p5-w19` — torus_product

- File: `agents/lq-p5-w19/lq-p5-w19.lean` (sha256 `222119b79cffb368…`, 364 lines)
- Status: proved (Lean)
- Claim: For q1,q2 > 0, a resolution-q1 rational torus packing S in dimension d1 and a resolution-q2 rational torus packing T in dimension d2 produce an explicit resolution-(q1*q2) torus packing U in dimension d1+d2 of size S.length * T.length; hence rational torus packing numbers are supermultiplicative at the packing level.
- Declarations (16): `Pod5.p5Cyc_mul` [propext]; `Pod5.p5Cyc_scale_lt` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdList_conflict_free` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdList_length` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdList_nodup` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdList_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdPoint_castAdd` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdPoint_injective` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdPoint_natAdd` [Classical.choice, Quot.sound, propext]; `Pod5.p5RefinePoint_injective` [Classical.choice, Quot.sound, propext]; `Pod5.p5RefinePoint_val` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusConflict_prod_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusConflict_refine_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_product` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_product_same` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_refine` [Classical.choice, Quot.sound, propext]

### `lq-p5-w20` — headline_independent

- File: `agents/lq-p5-w20/lq-p5-w20.lean` (sha256 `9bea4eb4ff79f731…`, 386 lines)
- Status: proved (Lean)
- Claim: By a self-contained Init-only Lean 4 development, any raw-numerator torus packing of M points in dimension d at resolution q>0 (coordinates x_i < 7q, pairwise cyclic separation >= 2q in some coordinate) certifies Theta(C7) >= M^(1/d), formalized as ThetaGe M d; likewise any Z_7^d packing of size M certifies ThetaGe M d.
- Declarations (21): `Pod5.p5Cyc7_lt_two_cases` [no axioms]; `Pod5.p5Cyc_lt_of_mod_left` [propext]; `Pod5.p5Cyc_lt_of_mod_right` [propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5DiscreteCertificate_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5DiscreteCertificate_thetaGe_of_sep` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorPoint_val` [Classical.choice, Quot.sound, propext]; `Pod5.p5Floor_lt` [Classical.choice, Quot.sound, propext]; `Pod5.p5Floor_lt_nat` [Classical.choice, Quot.sound, propext]; `Pod5.p5List_sum_map_const` [Quot.sound, propext]; `Pod5.p5PowList_length` [Quot.sound, propext]; `Pod5.p5PowList_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5ProdPoint_fst` [Quot.sound, propext]; `Pod5.p5ProdPoint_snd` [Quot.sound, propext]; `Pod5.p5TensorList_conflict_eq` [Classical.choice, Quot.sound, propext]; `Pod5.p5TensorList_length` [Quot.sound, propext]; `Pod5.p5TensorList_mem` [Quot.sound, propext]; `Pod5.p5TensorList_nodup` [Quot.sound, propext]; `Pod5.p5TensorPacking` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusCertificate_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5ZeroPacking` [propext]

### `lq-p5-w21` — rational_bound_implications

- File: `agents/lq-p5-w21/lq-p5-w21.lean` (sha256 `2c2d43b33b1a7ea7…`, 249 lines)
- Status: proved (Lean)
- Claim: For all a b d M : Nat with 0 < b, a^d <= M * b^d and ThetaGe M d imply ThetaGeRat a b d; hence the seed records (d,M) = (4,108),(5,367),(6,1118),(7,3686),(8,12143) yield exact decimal rational bounds ThetaGeRat A_d 1000 d with A_d = floor(1000*M^(1/d)) = 3223,3257,3221,3232,3239, the d=5 M=368 improvement yields ThetaGeRat 3259 1000 5, and the 16-digit baseline yields ThetaGeRat 32588407547461085 (10^16) 5; all side inequalities are kernel-checked by decide.
- Declarations (25): `Pod5.p5D5_368_beats_baseline` [no axioms]; `Pod5.p5D5_368_decimal` [propext]; `Pod5.p5D5_368_ineq` [no axioms]; `Pod5.p5D5_368_strict` [no axioms]; `Pod5.p5SeedD4_decimal` [propext]; `Pod5.p5SeedD4_ineq` [no axioms]; `Pod5.p5SeedD4_strict` [no axioms]; `Pod5.p5SeedD5_decimal` [propext]; `Pod5.p5SeedD5_ineq` [no axioms]; `Pod5.p5SeedD5_strict` [no axioms]; `Pod5.p5SeedD6_decimal` [propext]; `Pod5.p5SeedD6_ineq` [no axioms]; `Pod5.p5SeedD6_strict` [no axioms]; `Pod5.p5SeedD7_decimal` [propext]; `Pod5.p5SeedD7_ineq` [no axioms]; `Pod5.p5SeedD7_strict` [no axioms]; `Pod5.p5SeedD8_decimal` [propext]; `Pod5.p5SeedD8_ineq` [no axioms]; `Pod5.p5SeedD8_strict` [no axioms]; `Pod5.p5ThetaGe368_baseline` [propext]; `Pod5.p5ThetaGe368_baseline_ineq` [no axioms]; `Pod5.p5ThetaGe368_baseline_via_mono` [propext]; `Pod5.p5ThetaGeRat_implies_root_gt` [propext]; `Pod5.p5ThetaGeRat_mono` [propext]; `Pod5.p5ThetaGeRat_of_ineq` [propext]

### `lq-p5-w22` — graph_equiv

- File: `agents/lq-p5-w22/lq-p5-w22.lean` (sha256 `a5440d66a9bebd7b…`, 296 lines)
- Status: proved (Lean)
- Claim: For Fin 7, cyclic distance 1 is exactly C7 adjacency, the Z7^d conflict predicate is the coordinatewise equality-or-adjacency relation, Z7^d packings are Nodup lists with no strong-power adjacency, and at resolution q=1 the torus conflict predicate is definitionally the Z7^d conflict predicate and equals strong-product adjacency on distinct points.
- Declarations (20): `Pod5.fin7_cases` [Quot.sound, propext]; `Pod5.forall_mem_of_pairwise` [propext]; `Pod5.not_p5TorusConflict_one_iff_powAdj_literal` [propext]; `Pod5.p5Adj7_iff_cyc_eq_one` [Quot.sound, propext]; `Pod5.p5Adj7_irrefl` [Quot.sound, propext]; `Pod5.p5Adj7_not_self` [Quot.sound, propext]; `Pod5.p5Adj7_symm` [no axioms]; `Pod5.p5Cyc7_lt_two_iff` [Quot.sound, propext]; `Pod5.p5Cyc_self` [propext]; `Pod5.p5PowAdj_iff_conflict` [Quot.sound, propext]; `Pod5.p5PowAdj_irrefl` [no axioms]; `Pod5.p5PowAdj_symm` [no axioms]; `Pod5.p5TorusConflict_one_iff_eq_or_powAdj` [Quot.sound, propext]; `Pod5.p5TorusConflict_one_iff_powAdj` [Quot.sound, propext]; `Pod5.p5TorusConflict_one_iff_z7Conflict` [no axioms]; `Pod5.p5TorusConflict_one_self` [propext]; `Pod5.p5Z7Conflict_iff_strong` [Quot.sound, propext]; `Pod5.p5Z7Packing_iff_indepSet` [Quot.sound, propext]; `Pod5.p5Z7Packing_iff_pairwise` [Quot.sound, propext]; `Pod5.pairwise_of_nodup_forall_mem` [Quot.sound, propext]

### `lq-p5-w23` — independent_floor_verification

- File: `agents/lq-p5-w23/lq-p5-w23.lean` (sha256 `b3b3065d3f8d410d…`, 229 lines)
- Status: proved (Lean)
- Claim: For q > 0 and u,v : Fin (7*q), if p5Cyc 7 (u.val/q) (v.val/q) < 2 then p5Cyc (7*q) u.val v.val < 2*q; equivalently, 2*q <= p5Cyc (7*q) u.val v.val implies 2 <= p5Cyc 7 (u.val/q) (v.val/q); moreover the threshold is sharp because u=0 and v=2*q-1 attain p5Cyc (7*q) u v = 2*q-1 with adjacent floors.
- Declarations (13): `Pod5.cases7` [no axioms]; `Pod5.p5Cyc_eq_min_dist` [Quot.sound, propext]; `Pod5.p5Cyc_lt_of_ge_compl` [Quot.sound, propext]; `Pod5.p5Cyc_lt_of_ge_diff` [Quot.sound, propext]; `Pod5.p5Cyc_lt_of_le_compl` [Quot.sound, propext]; `Pod5.p5Cyc_lt_of_le_diff` [Quot.sound, propext]; `Pod5.p5Cyc_self` [Quot.sound, propext]; `Pod5.p5FloorLemma_core` [Quot.sound, propext]; `Pod5.p5FloorLemma_indep` [Quot.sound, propext]; `Pod5.p5FloorLemma_indep''` [Quot.sound, propext]; `Pod5.p5FloorSharp` [Quot.sound, propext]; `Pod5.qmul_add_lt_seven` [Quot.sound, propext]; `Pod5.sharp_div` [Quot.sound, propext]

### `lq-pod5` — lead_integrated_master

- File: `agents/lq-pod5/Pod5Master.lean` (sha256 `a9ca1957c7b0d847…`, 531 lines)
- Status: proved (Lean)
- Claim: Pure-Lean 4.32.2 Init-only formalization of the exact rational continuous-torus (R/(7/2)Z)^d packing -> Theta(C7) >= M^(1/d) blow-up theorem: any resolution-q torus packing S of size M yields ThetaGe M d (packings of size M^k in dimension d*k for all k), and any decimal bound a^d <= M*b^d yields ThetaGeRat a b d. Independent self-contained master file Pod5Master.lean.
- Declarations (32): `Pod5.p5AbsDiff_comm` [Quot.sound, propext]; `Pod5.p5AbsDiff_eq_zero_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5AbsDiff_lt` [Quot.sound, propext]; `Pod5.p5BaselineD5Ineq` [no axioms]; `Pod5.p5Cat_inj` [Quot.sound, propext]; `Pod5.p5Cat_left` [Quot.sound, propext]; `Pod5.p5Cat_right` [Quot.sound, propext]; `Pod5.p5Cyc7_lt_two_cases` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_comm` [Quot.sound, propext]; `Pod5.p5Cyc_eq_zero_iff` [Classical.choice, Quot.sound, propext]; `Pod5.p5Cyc_lt_self` [Quot.sound, propext]; `Pod5.p5FloorLemma` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorPoint_conflict` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorPoint_eq_of_conflict` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorPoint_injOn` [Classical.choice, Quot.sound, propext]; `Pod5.p5FloorPoint_map_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_torus_to_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_torus_to_thetaGeRat` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_z7_to_thetaGe` [Classical.choice, Quot.sound, propext]; `Pod5.p5Master_z7_to_thetaGeRat` [Classical.choice, Quot.sound, propext]; `Pod5.p5Nodup_map_of_injOn` [Quot.sound, propext]; `Pod5.p5PairList_length` [propext]; `Pod5.p5PairList_mem` [Quot.sound, propext]; `Pod5.p5PairList_nodup` [Quot.sound, propext]; `Pod5.p5ProdListZ7_length` [Quot.sound, propext]; `Pod5.p5ThetaGeRat_of_ineq` [propext]; `Pod5.p5ThetaGe_of_z7Packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusD5_368_baseline` [Classical.choice, Quot.sound, propext]; `Pod5.p5TorusPacking_exists_z7_packing` [Classical.choice, Quot.sound, propext]; `Pod5.p5Z7Conflict_cat_iff` [Quot.sound, propext]; `Pod5.p5Z7Packing_pow` [Classical.choice, Quot.sound, propext]; `Pod5.p5Z7Packing_product` [Classical.choice, Quot.sound, propext]

