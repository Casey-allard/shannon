# Port of the Anthropic files to Mathlib d13f23b

Source: anthropics/formal-math, directory `vp-vnp/`, commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5
(Lean v4.33.1, Mathlib 0df444a). Target: Lean v4.34.1, Mathlib d13f23b723b8a846827a245b89c10fc7d3f11612
(the pins of openai/math `lean/`, commit 3344da5).

The 17 files of the import cone of `Nc.Flag.Cases` are copied at their original relative paths. 13 of them are
unchanged. The other 4 differ in 8 lines, listed below. Every change is a rename forced by Mathlib; none changes
a definition that the bridge statement depends on (`uv run statement_diff.py ...` checks that the protected
definitions `Ten`, `Loc`, `app`, `Restr`, `SumRestr`, `one`, `mul`, `push`, `unit`, `wire`, `Spec`, `Spec.e`,
`specCone`, `Prices`, `IsPrice`, `CaseOne` and the two files `Ov/Core/Tensor.lean`, `Nc/Flag/Cases.lean` are
unchanged). The Apache-2.0 headers of all files are kept.

Reason A: in Mathlib d13f23b, `MvPolynomial.coeff m p` no longer exists as a function of that name; the
coefficient is `AddMonoidAlgebra.coeff`, written `p.coeff m` (the arguments are in the other order; the lemma
names `coeff_sum`, `coeff_C_mul`, `coeff_monomial`, `coeff_mul_X'`, `coeff_sub` are unchanged).
Reason B: `Finset.prod_le_prod` (for ordered commutative semirings, with a nonnegativity hypothesis) is renamed
`Finset.prod_le_prod₀`; the name `Finset.prod_le_prod` now denotes the former `prod_le_prod'` for ordered monoids.

| File | Line | Original | New | Reason |
|---|---|---|---|---|
| Nc/PermCoeff.lean | 63 (statement of `coeff_ones_prod`) | `coeff (ones C) (∏ i, ∑ a, MvPolynomial.C (w i a) * ∏ j, (X (g i a j) : MvPolynomial C R)) =` | `(∏ i, ∑ a, MvPolynomial.C (w i a) * ∏ j, (X (g i a j) : MvPolynomial C R)).coeff (ones C) =` | A |
| Nc/PermCoeff.lean | 97 (statement of `permanent_eq_coeff`) | `M.permanent = coeff (ones C) (∏ i, ∑ j, MvPolynomial.C (M i j) * (X j : MvPolynomial C R)) := by` | `M.permanent = (∏ i, ∑ j, MvPolynomial.C (M i j) * (X j : MvPolynomial C R)).coeff (ones C) := by` | A |
| Nc/PermCoeff.lean | 122 (statement of `coeff_ones_of_mem`) | `... (h : p ∈ sqIdeal R C) : coeff (ones C) p = 0 := by` | `... (h : p ∈ sqIdeal R C) : p.coeff (ones C) = 0 := by` | A |
| Nc/PermCoeff.lean | 132 (statement of `coeff_ones_congr`) | `coeff (ones C) p = coeff (ones C) q := by` | `p.coeff (ones C) = q.coeff (ones C) := by` | A |
| Nc/PermGrid.lean | 161 (statement of `gridMatrix_permanent_aux`) | `(gridMatrix h σ ρ W).permanent = coeff (ones (N × Option Bool))` | `(gridMatrix h σ ρ W).permanent =` | A |
| Nc/PermGrid.lean | 162 (same statement) | `(∏ n, ∑ a, MvPolynomial.C (wt ρ W n a) * ∏ j, (X (slot σ ρ n a j) : MvPolynomial (N × Option Bool) R)) := by` | `(∏ n, ∑ a, MvPolynomial.C (wt ρ W n a) * ∏ j, (X (slot σ ρ n a j) : MvPolynomial (N × Option Bool) R)).coeff (ones (N × Option Bool)) := by` | A |
| Nc/Rate/Defs.lean | 28 (body of the definition `Approximates`) | `∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (coeff d p).coeff i = if i = 0 then coeff d f else 0` | `∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (p.coeff d).coeff i = if i = 0 then f.coeff d else 0` | A |
| Ov/Core/Wire.lean | 72 (proof of `Spec.push_le_move`) | `exact Finset.prod_le_prod (fun _ _ => F.nonneg _) fun j _ => F.wire_le _ _ _` | `exact Finset.prod_le_prod₀ (fun _ _ => F.nonneg _) fun j _ => F.wire_le _ _ _` | B |

Notes.
- Seven of the eight lines are in statements (six) or in a definition (one), not in proofs, because the old
  function `coeff m p` is gone; the new text denotes the same coefficient. None of these declarations is used by
  `CaseOne`, `IsPrice`, `Prices`, `specCone` or `Spec`; they are in the cone only because `Paper/Tensors.lean`
  imports `Nc/Rate/Defs.lean`. `Nc.Approximates` (circuits over Laurent series) is a definition of Anthropic's
  later sections and plays no role in the bridge.
- The new Mathlib deprecates `if_pos`, `if_neg`, `if_true`, `if_false`, `dif_pos`, `dif_neg` (64 warnings in the
  build). They are left as they are, since deprecated aliases still elaborate to the same lemmas.

# combined/: the whole cone of Explicit.Thresholds (2026-11-27)

`combined/` extends the port above from the 17 modules of the cone of `Nc.Flag.Cases` to the 320 modules of the
cone of `Explicit.Thresholds` (Nc 236, Paper 43, NS1 29, Ov 11, Explicit 1; 72,880 lines). The 303 further
modules were copied from `explicit_threshold/vp-vnp/` (the original at commit 11b6c7e plus the `Explicit` library)
and ported with the smallest edits. The eight lines of the table above stay as they are; with them, 17 of the 320
files differ from the originals, in 43 lines: 27 in proofs, 14 in theorem statements, 2 in definitions
(`Nc.Approximates`, line 28 of `Nc/Rate/Defs.lean`, from the table above, and `Nc.OrdGe`, line 121 of
`Nc/Rate/Truncate.lean`). No declaration is dropped, no `maxHeartbeats` or other option is set, and
`Explicit/Thresholds.lean` is byte-identical to the one in `explicit_threshold/`. The table below lists the 35
lines changed beyond the eight above. Kinds: proof (inside a proof, including `have` statements in a proof),
statement (a theorem statement), definition (a definition's text). The classification is recomputed by
`uv run port_diff.py ../explicit_threshold/vp-vnp --oai <openai lean/> --table porting_reasons.txt`
(`porting_reasons.txt` gives the reason codes).

Reasons used below (A and B as in the table above).
- A: the old function `MvPolynomial.coeff m p` does not exist in d13f23b (`AddMonoidAlgebra`, and with it
  `MvPolynomial`, is a structure with the field `coeff`); every call `coeff m p` is written `p.coeff m`. All 14
  statement changes and both definition changes are of this kind and nothing else.
- B: `Finset.prod_le_prod` (ordered semirings, with a nonnegativity hypothesis) is renamed `Finset.prod_le_prod₀`.
- C1: `MvPolynomial.coeff_add` is protected and deprecated in d13f23b; the unqualified name `coeff_add` now
  resolves to `AddMonoidAlgebra.coeff_add`, an equation of finitely supported functions. The old lemma is called
  by its qualified name.
- C2: `map_add` without its function argument now first matches a `Finsupp` application inside
  `Polynomial.coeff` (in d13f23b `p.coeff n` elaborates to the coercion of a finitely supported function) and
  fails on the instance search; the algebra map `line u` is given explicitly.
- C3: `MvPolynomial.coeff_zero` is deprecated and states `(0 : MvPolynomial σ R).coeff = 0` (an equation of
  finitely supported functions); the unqualified name is no longer visible. The coefficient of `0` is rewritten
  with `AddMonoidAlgebra.coeff_zero` and `Finsupp.zero_apply`.
- C4: `Finsupp.mapDomain_apply` for an injective map is renamed `Finsupp.mapDomain_apply_of_injective`; the name
  `mapDomain_apply` now denotes a different lemma.

| File | Line (declaration) | Original | New | Kind | Reason |
|---|---|---|---|---|---|
| Nc/Acc/ApproxMain.lean | 49 (NS1.ordGE_line_coeff) | `{r : MvPolynomial σ E[T;T⁻¹]} (hr : ∀ d, OrdGE 1 (MvPolynomial.coeff d r)) (i : ℕ) :` | `{r : MvPolynomial σ E[T;T⁻¹]} (hr : ∀ d, OrdGE 1 (r.coeff d)) (i : ℕ) :` | statement | A |
| Nc/Acc/ApproxMain.lean | 81 (NS1.ordGE_sum_coeff_sub) | `(hp : ∀ e (i : ℤ), i ≤ 0 → (MvPolynomial.coeff e p).coeff i = if i = 0 then MvPolynomial.coeff e f else 0)` | `(hp : ∀ e (i : ℤ), i ≤ 0 → (p.coeff e).coeff i = if i = 0 then f.coeff e else 0)` | statement | A |
| Nc/Acc/ApproxMain.lean | 87 (NS1.ordGE_sum_coeff_sub) | `have hdiff : ∀ e, OrdGE 1 (MvPolynomial.coeff e (p - MvPolynomial.map φ f)) := by` | `have hdiff : ∀ e, OrdGE 1 ((p - MvPolynomial.map φ f).coeff e) := by` | proof | A |
| Nc/CaseI/Multi.lean | 63 (Nc.CaseI.cf_add) | `cf S (P + Q) x = cf S P x + cf S Q x := coeff_add _ _ _` | `cf S (P + Q) x = cf S P x + cf S Q x := MvPolynomial.coeff_add _ _ _` | proof | C1 |
| Nc/End/ApproxThm.lean | 70 (Nc.Approximates.substitute_affine) | `rw [e, coeff_add, HahnSeries.coeff_add, hs d i (by omega), zero_add, coeff_map, hφ, HahnSeries.C_apply,` | `rw [e, MvPolynomial.coeff_add, HahnSeries.coeff_add, hs d i (by omega), zero_add, coeff_map, hφ, HahnSeries.C_apply,` | proof | C1 |
| Nc/End/Thm.lean | 110 (NS1.totalDegree_aeval_le) | `have h0 : (algebraMap K (MvPolynomial τ K) (coeff d p)).totalDegree = 0 := totalDegree_C _` | `have h0 : (algebraMap K (MvPolynomial τ K) (p.coeff d)).totalDegree = 0 := totalDegree_C _` | proof | A |
| Nc/Price/BorderFew.lean | 187 (Nc.Price.pow_le_few) | `· exact (Finset.prod_le_prod (fun _ _ => F.nonneg _) fun j _ => hM _).trans (by simp)` | `· exact (Finset.prod_le_prod₀ (fun _ _ => F.nonneg _) fun j _ => hM _).trans (by simp)` | proof | B |
| Nc/Rate/Circuit.lean | 37 (Nc.Approximates.aeval) | `have e1 : coeff d (MvPolynomial.aeval (fun q => MvPolynomial.map (HahnSeries.C : F →+* LaurentSeries F) (M q)) p) =` | `have e1 : (MvPolynomial.aeval (fun q => MvPolynomial.map (HahnSeries.C : F →+* LaurentSeries F) (M q)) p).coeff d =` | proof | A |
| Nc/Rate/Circuit.lean | 38 (Nc.Approximates.aeval) | `∑ b ∈ p.support, coeff b p * HahnSeries.C (coeff d (MvPolynomial.aeval M (monomial b (1 : F)))) := by` | `∑ b ∈ p.support, p.coeff b * HahnSeries.C ((MvPolynomial.aeval M (monomial b (1 : F))).coeff d) := by` | proof | A |
| Nc/Rate/Circuit.lean | 41 (Nc.Approximates.aeval) | `rw [← mul_one (coeff b p), ← C_mul_monomial, map_mul, aeval_C, MvPolynomial.algebraMap_eq, coeff_C_mul, mul_one]` | `rw [← mul_one (p.coeff b), ← C_mul_monomial, map_mul, aeval_C, MvPolynomial.algebraMap_eq, coeff_C_mul, mul_one]` | proof | A |
| Nc/Rate/Circuit.lean | 45 (Nc.Approximates.aeval) | `have e2 : coeff d (MvPolynomial.aeval M f) =` | `have e2 : (MvPolynomial.aeval M f).coeff d =` | proof | A |
| Nc/Rate/Circuit.lean | 46 (Nc.Approximates.aeval) | `∑ b ∈ p.support, coeff b f * coeff d (MvPolynomial.aeval M (monomial b (1 : F))) := by` | `∑ b ∈ p.support, f.coeff b * (MvPolynomial.aeval M (monomial b (1 : F))).coeff d := by` | proof | A |
| Nc/Rate/Circuit.lean | 48 (Nc.Approximates.aeval) | `rw [Finset.sum_subset hsub (fun b _ hb => by rw [notMem_support_iff.1 hb, monomial_zero, map_zero, coeff_zero])]` | `rw [Finset.sum_subset hsub (fun b _ hb => by rw [notMem_support_iff.1 hb, monomial_zero, map_zero, AddMonoidAlgebra.coeff_zero, Finsupp.zero_apply])]` | proof | C3 |
| Nc/Rate/Circuit.lean | 50 (Nc.Approximates.aeval) | `rw [← mul_one (coeff b f), ← C_mul_monomial, map_mul, aeval_C, MvPolynomial.algebraMap_eq, coeff_C_mul, mul_one]` | `rw [← mul_one (f.coeff b), ← C_mul_monomial, map_mul, aeval_C, MvPolynomial.algebraMap_eq, coeff_C_mul, mul_one]` | proof | A |
| Nc/Rate/Truncate.lean | 121 (Nc.OrdGe) | `∀ (d : X →₀ ℕ) (i : ℤ), i < n → (coeff d u).coeff i = 0` | `∀ (d : X →₀ ℕ) (i : ℤ), i < n → (u.coeff d).coeff i = 0` | definition | A |
| Nc/Rate/Truncate.lean | 129 (Nc.OrdGe.add) | `OrdGe n (u + v) := fun d i hi => by rw [coeff_add, HahnSeries.coeff_add, hu d i hi, hv d i hi, add_zero]` | `OrdGe n (u + v) := fun d i hi => by rw [MvPolynomial.coeff_add, HahnSeries.coeff_add, hu d i hi, hv d i hi, add_zero]` | proof | C1 |
| Nc/Rate/Truncate.lean | 243 (Nc.Approximates.exists_laurentPolynomial) | `∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (coeff d p).coeff i = if i = 0 then coeff d f else 0 := by` | `∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (p.coeff d).coeff i = if i = 0 then f.coeff d else 0 := by` | statement | A |
| Nc/Rate/Truncate.lean | 248 (Nc.Approximates.exists_laurentPolynomial) | `rw [← hp d i hi, ← coeff_laurentToSeries, ← coeff_map, e, coeff_add, HahnSeries.coeff_add, hr d i (by omega), add_zero]` | `rw [← hp d i hi, ← coeff_laurentToSeries, ← coeff_map, e, MvPolynomial.coeff_add, HahnSeries.coeff_add, hr d i (by omega), add_zero]` | proof | C1 |
| Nc/Rate/Truncate.lean | 252 (Nc.Approximates.of_laurentPolynomial) | `(hp : Computes p s) (h : ∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (coeff d p).coeff i = if i = 0 then coeff d f else 0) :` | `(hp : Computes p s) (h : ∀ (d : X →₀ ℕ) (i : ℤ), i ≤ 0 → (p.coeff d).coeff i = if i = 0 then f.coeff d else 0) :` | statement | A |
| Paper/Approximate.lean | 30 (Paper.def_approx) | `∀ d : X →₀ ℕ, (∀ i : ℤ, i < 0 → (coeff d p).coeff i = 0) ∧ (coeff d p).coeff 0 = coeff d f := by` | `∀ d : X →₀ ℕ, (∀ i : ℤ, i < 0 → (p.coeff d).coeff i = 0) ∧ (p.coeff d).coeff 0 = f.coeff d := by` | statement | A |
| Paper/Approximate.lean | 55 (Paper.coeff_toLaurent_natCast) | `exact Finsupp.mapDomain_apply Nat.castEmbedding.injective _ i` | `exact Finsupp.mapDomain_apply_of_injective Nat.castEmbedding.injective _ i` | proof | C4 |
| Paper/Approximate.lean | 223 (Paper.flat_rate_approximating) | `rw [show coeff (mono univ (tables fun a => x (π a) ⟨a, rfl⟩)) Q = cf univ Q (tables fun a => x (π a) ⟨a, rfl⟩) from rfl,` | `rw [show Q.coeff (mono univ (tables fun a => x (π a) ⟨a, rfl⟩)) = cf univ Q (tables fun a => x (π a) ⟨a, rfl⟩) from rfl,` | proof | A |
| Paper/Approximate.lean | 253 (Paper.approx_rate_closed) | `(∀ d, (∀ i : ℤ, i < 0 → (coeff d P).coeff i = 0) ∧ (coeff d P).coeff 0 = coeff d (G m)) →` | `(∀ d, (∀ i : ℤ, i < 0 → (P.coeff d).coeff i = 0) ∧ (P.coeff d).coeff 0 = (G m).coeff d) →` | statement | A |
| Paper/Approximate.lean | 280 (Paper.thm_approx) | `Computes P s → (∀ d, (∀ i : ℤ, i < 0 → (coeff d P).coeff i = 0) ∧ (coeff d P).coeff 0 = coeff d (genPerm K m)) →` | `Computes P s → (∀ d, (∀ i : ℤ, i < 0 → (P.coeff d).coeff i = 0) ∧ (P.coeff d).coeff 0 = (genPerm K m).coeff d) →` | proof | A |
| Paper/Crossing.lean | 37 (Paper.prop_crossing_cut) | `exact mul_le_mul (Finset.prod_le_prod (fun _ _ => F.nonneg _) fun a _ => F.wire_le _ _ _) (F.wire_le _ _ _)` | `exact mul_le_mul (Finset.prod_le_prod₀ (fun _ _ => F.nonneg _) fun a _ => F.wire_le _ _ _) (F.wire_le _ _ _)` | proof | B |
| Paper/Extension.lean | 38 (Paper.prop_extend_product) | `· exact Finset.prod_le_prod (fun l _ => Real.rpow_nonneg (φ.nonneg _) _) fun l _ =>` | `· exact Finset.prod_le_prod₀ (fun l _ => Real.rpow_nonneg (φ.nonneg _) _) fun l _ =>` | proof | B |
| Paper/Extension.lean | 80 (Paper.prop_extend_lower) | `_ ≤ extendProduct π θ φ (b k) := Finset.prod_le_prod (fun l _ => Real.rpow_nonneg h0.le _) fun l _ =>` | `_ ≤ extendProduct π θ φ (b k) := Finset.prod_le_prod₀ (fun l _ => Real.rpow_nonneg h0.le _) fun l _ =>` | proof | B |
| Paper/LowDegChains.lean | 85 (Paper.lem_lowdeg_chains) | `rw [e, map_add, Polynomial.coeff_add, Ha, Hb]` | `rw [e, map_add (line u), Polynomial.coeff_add, Ha, Hb]` | proof | C2 |
| Paper/States.lean | 70 (Paper.lem_count_sets) | `refine Finset.prod_le_prod (fun i _ => by positivity) fun i _ => ?_` | `refine Finset.prod_le_prod₀ (fun i _ => by positivity) fun i _ => ?_` | proof | B |
| Paper/Transfer.lean | 27 (Paper.lem_transfer) | `obtain ⟨A, hA, ⟨ψ⟩⟩ := exists_specialisation g ((Finset.range S).image fun k => coeff 0 (l k))` | `obtain ⟨A, hA, ⟨ψ⟩⟩ := exists_specialisation g ((Finset.range S).image fun k => (l k).coeff 0)` | proof | A |
| Paper/Transfer.lean | 44 (Paper.lem_transfer_approx) | `∀ d : X →₀ ℕ, (∀ i : ℤ, i < 0 → (coeff d P).coeff i = 0) ∧` | `∀ d : X →₀ ℕ, (∀ i : ℤ, i < 0 → (P.coeff d).coeff i = 0) ∧` | statement | A |
| Paper/Transfer.lean | 45 (Paper.lem_transfer_approx) | `(coeff d P).coeff 0 = coeff d (MvPolynomial.map (Int.castRingHom KK) q) := by` | `(P.coeff d).coeff 0 = (MvPolynomial.map (Int.castRingHom KK) q).coeff d := by` | statement | A |
| Paper/Transfer.lean | 47 (Paper.lem_transfer_approx) | `(coeff d P).coeff i = if i = 0 then coeff d (MvPolynomial.map (Int.castRingHom KK) q) else 0 by` | `(P.coeff d).coeff i = if i = 0 then (MvPolynomial.map (Int.castRingHom KK) q).coeff d else 0 by` | proof | A |
| Paper/Transfer.lean | 55 (Paper.lem_transfer_approx) | `((Finset.range s).biUnion fun k => (coeff 0 (l k)).coeff.support.image fun i => (coeff 0 (l k)).coeff i)` | `((Finset.range s).biUnion fun k => ((l k).coeff 0).coeff.support.image fun i => ((l k).coeff 0).coeff i)` | proof | A |
| Paper/Transfer.lean | 66 (Paper.lem_transfer_approx) | `have e1 : (coeff d (L k)).coeff i = if i = 0 then ((coeff d q : ℤ) : A) else 0 := by` | `have e1 : ((L k).coeff d).coeff i = if i = 0 then ((q.coeff d : ℤ) : A) else 0 := by` | proof | A |
