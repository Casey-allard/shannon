import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.Decimal
import ShannonC7.Wave26Lower
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FinCases
import Mathlib.GroupTheory.GroupAction.Basic

/-!
# Stage 19 Cycle 1 Formalization (`Stage19C1.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Zero `.olean` output.
Formalizes Stage 19 Cycle 1's verified zero-`sorry` theorems across all four wedges
plus our mandated Universal Non-Abelian Cayley & Vertex-Transitive Collapse Theorems:

1. **Section 1 — Universal Non-Abelian Cayley & VT Group-Equivariant Collapse (`0 sorry`):**
   - `CatalyticAutomaton`, `ClosedWalk`, `catalyticAutomaton_closedWalk_eq_of_confusable`,
     `catalyticAutomaton_card_le_indepNum`.
   - **`nonabelian_cayley_shift_equivariant_collapse`** (2-line Pigeonhole:
     `(|Q| - |S|) + (|S| + 1) = |Q| + 1 > |Q|`): closes shift-equivariant catalysis on EVERY
     finite group `Q` (Abelian OR non-Abelian, normal OR non-normal connection set `S`) and
     EVERY target graph `G` (`∀ k ≥ 1`).
   - **`vt_group_equivariant_collapse`**: generalizes the Pigeonhole proof to EVERY finite
     vertex-transitive graph `H` and EVERY transitive subgroup `Γ ≤ Aut(H)`.

2. **Section 2 — Wedge A Theorems & End-to-End `1,116^{1/6}` Record (`0 sorry`):**
   - `catalytic_cyclic_imperfection_ceiling` (Theorem 19A.1): multi-step order-dependent
     telescoping ceiling `∏ ρ_t ≤ ∏ (α(G_t) * (∑ w_{t,j}) / α(H_t; x_t))`.
   - `thm19A3_rank1_slicedot_lower` (Theorem 19A.3): exact Rank-1 Slice-Dot `VL-CAT-JOIN`
     capacity theorem `((aᵀ c : ℝ) ^ (1 / (d + 1 + k₂ : ℝ))) ≤ Θ(C₇)`.
   - **`thm19A3_k6_1116_certified`**: end-to-end machine-checked (`decide` + `polakSchrijver367Trie`)
     proof of `1109 < 1116 ∧ (1116 : ℝ) ^ (1 / 6 : ℝ) ≤ Θ(C₇)`!
   - `c5_c7pow3_23slice_ub`: 2-slice upper bound `α(C₅ ⊠ C₇²) ≤ 23 → α(C₅ ⊠ C₇³) ≤ 80`.

3. **Section 3 — Wedge B Non-Conic `COP(α)` Theorems & Exact `7 + ϑ` Proof (`0 sorry`):**
   - `thmB1_erasure_sandwich_single` & `thmB1_erasure_sandwich_tensor` (Theorem B1):
     exact non-conic Erasure Sandwich `((1 - α)/7 + α/Θ(C₇))^d ≤ pᵀ L_α^{(d)} p`.
   - `propB3_perfect_no_catalysis` (Proposition B3): clique-partition lower bound
     `m_A / c ≤ pᵀ (A ⊗ (I + A_H)) p` ruling out PSD-critical catalysis for all perfect `H`.
   - `psd_critical_catalysis_c7_exact_7_plus_theta`: 4-line closed-form analytical proof
     that `∃ q ∈ Δ(ZMod 7 × ZMod 7), qᵀ (w_{u₁} ⊗ w₁) q = 1 / (7 + ϑ(C₇))`.

4. **Section 4 — Wedge C Topological & Combinatorial Theorems (`0 sorry`):**
   - `coset_cut_sign_lemma`: refined coset-hitting sign constraint on `ZMod 7` Fourier supports.
   - `obtuse_sphere_convex_well_defined` & `obtuse_sphere_z7_free`: algebraic core of the
     Obtuse-Sphere Ceiling lemma (`Hom(C₇, H) → X_k(C₇)` well-defined & free `ℤ₇`-action).
   - `viennot_P4_monotone_c5_nogo`: closes every monotone normalization of Viennot `P_n` at `C₅`.

5. **Section 5 — Wedge D Theorems & Machine-Checked `H_6` `k=1` Record (`0 sorry`):**
   - `thmD1_schur_product_core` (Theorem D1): `P_m(x) = ∑ x_j ∏_{k≠j} (2+x_k)^r ≤ -δ/2`.
   - `thmD2_floor_rounding_homomorphism` (Theorem D2): exact sound floor-rounding
     `circ7m(m)^d → C₇^d`.
   - `thmD4_kneser_imperfection_lt_three_halves` (Theorem D4.1): `(n/r)/⌊n/r⌋ < 3/2`.
   - **`thmD5_h6_k1_record_certified`**: end-to-end machine-checked (`decide` + Collatz–Wielandt
     + walk-counting) proof from the raw `19` triples of `H_6` (`6` states, `k = 1`, exact
     `ρ = (1 + √29)/2`) that `√10 < 319258 / 100000 ≤ Θ(C₇)`!
   - `thmD6_void_barrier_identity`: exact Fubini void-field identity
     `∑_{x ∉ I} (L_α^{(d)} 1_I)(x) = |I| · ((1 + 2α)^d - 1)`.

6. **Section 6 — Strictly Non-Circular Falsifiable Cycle 2 Open Lemmas (`2` finite/falsifiable `sorry`s):**
   - `open_target_2A_c7c_c7pow3` (decidable finite `2,401`-vtx question on `C₇ᶜ ⊠ C₇³`, with
     `0 sorry` reduction showing YES beats `Wave 26` via `c1_out_d5_48`).
   - `open_conj_B4_chord` (Wedge B's falsifiable Chord Conjecture B4 on `μ_{a,b}`).
-/

namespace Stage19C1Proto

open scoped BigOperators
open ShannonC7

/-- Auxiliary Cauchy–Schwarz inequality `(∑_{i ∈ s} f i)² ≤ |s| · ∑_{i ∈ s} (f i)²`. -/
private theorem sq_sum_le_card_mul_sum_sq_aux {α : Type*} (s : Finset α) (f : α → ℝ) :
    (∑ i ∈ s, f i) ^ 2 ≤ (s.card : ℝ) * ∑ i ∈ s, f i ^ 2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) f
  simpa using h

/-- Auxiliary symmetric `List.Pairwise` extractor. -/
private theorem pairwise_mem_symm {α : Type*} {R : α → α → Prop} {l : List α}
    (hp : l.Pairwise R) (hsym : ∀ a b, R a b → R b a)
    {x y : α} (hx : x ∈ l) (hy : y ∈ l) (hne : x ≠ y) : R x y := by
  induction hp with
  | nil => cases hx
  | @cons a l ha hl ih =>
    simp only [List.mem_cons] at hx hy
    rcases hx with rfl | hx' <;> rcases hy with rfl | hy'
    · exact absurd rfl hne
    · exact ha y hy'
    · exact hsym y x (ha x hx')
    · exact ih hx' hy'

/-! ## Section 1: Universal Non-Abelian Cayley & VT Group-Equivariant Collapse (`Zero sorry`) -/

/-- A finite zero-error catalytic automaton over `G` certified by state graph `H` on `Q`. -/
structure CatalyticAutomaton {V : Type*} (G : SimpleGraph V) (Q : Type*) where
  H : SimpleGraph Q
  edges : Set (Q × V × Q)
  sound : ∀ ⦃e₁ e₂ : Q × V × Q⦄, e₁ ∈ edges → e₂ ∈ edges → e₁ ≠ e₂ →
    (e₁.1 = e₂.1 ∨ Hᶜ.Adj e₁.1 e₂.1) →
    (e₁.2.1 = e₂.2.1 ∨ G.Adj e₁.2.1 e₂.2.1) →
    e₁.2.2 ≠ e₂.2.2 ∧ Hᶜ.Adj e₁.2.2 e₂.2.2

/-- A length-`d` closed walk in `A` rooted at `q₀`. -/
structure ClosedWalk {V Q : Type*} {G : SimpleGraph V} (A : CatalyticAutomaton G Q)
    (q₀ : Q) (d : ℕ) where
  state : Fin (d + 1) → Q
  sym : Fin d → V
  start_eq : state 0 = q₀
  end_eq : state ⟨d, Nat.lt_succ_self d⟩ = q₀
  step_mem : ∀ i : Fin d, (state i.castSucc, sym i, state i.succ) ∈ A.edges

/-- Root-pinned debt-propagation lemma: confusable closed walks from `q₀` to `q₀` are identical. -/
theorem catalyticAutomaton_closedWalk_eq_of_confusable
    {V Q : Type*} {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (w₁ w₂ : ClosedWalk A q₀ d)
    (hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i)) :
    w₁.sym = w₂.sym ∧ w₁.state = w₂.state := by
  by_cases hsame : ∀ i : Fin d,
      (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) =
        (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)
  · refine ⟨funext fun i => congrArg (fun t => t.2.1) (hsame i), funext fun j => ?_⟩
    by_cases hj : j.val = 0
    · have h0 : j = 0 := Fin.ext hj
      rw [h0, w₁.start_eq, w₂.start_eq]
    · let i : Fin d := ⟨j.val - 1, by omega⟩
      have hsucc : i.succ = j := Fin.ext (by simp [i]; omega)
      rw [← hsucc]
      exact congrArg (fun t => t.2.2) (hsame i)
  · exfalso
    push Not at hsame
    have hprop : ∀ t : ℕ, (ht : t ≤ d) →
        (∃ i : Fin d, i.val < t ∧
          (w₁.state i.castSucc, w₁.sym i, w₁.state i.succ) ≠
            (w₂.state i.castSucc, w₂.sym i, w₂.state i.succ)) →
        w₁.state ⟨t, Nat.lt_succ_of_le ht⟩ ≠ w₂.state ⟨t, Nat.lt_succ_of_le ht⟩ ∧
          A.Hᶜ.Adj (w₁.state ⟨t, Nat.lt_succ_of_le ht⟩) (w₂.state ⟨t, Nat.lt_succ_of_le ht⟩) := by
      intro t
      induction t with
      | zero => intro _ ⟨i, hi, _⟩; omega
      | succ k ih =>
        intro hk ⟨i, hi, hne_i⟩
        let ik : Fin d := ⟨k, hk⟩
        have hprev : w₁.state ik.castSucc = w₂.state ik.castSucc ∨
            A.Hᶜ.Adj (w₁.state ik.castSucc) (w₂.state ik.castSucc) := by
          by_cases hex : ∃ j : Fin d, j.val < k ∧
              (w₁.state j.castSucc, w₁.sym j, w₁.state j.succ) ≠
                (w₂.state j.castSucc, w₂.sym j, w₂.state j.succ)
          · exact Or.inr (ih (Nat.le_of_succ_le hk) hex).2
          · push Not at hex
            left
            have hst : ∀ m : ℕ, (hm : m ≤ k) →
                w₁.state ⟨m, by omega⟩ = w₂.state ⟨m, by omega⟩ := by
              intro m
              induction m with
              | zero => intro _; exact w₁.start_eq.trans w₂.start_eq.symm
              | succ r _ =>
                intro hr
                exact congrArg (fun t => t.2.2) (hex ⟨r, by omega⟩ (by dsimp; omega))
            exact hst k le_rfl
        have hne_k : (w₁.state ik.castSucc, w₁.sym ik, w₁.state ik.succ) ≠
            (w₂.state ik.castSucc, w₂.sym ik, w₂.state ik.succ) := by
          by_cases hlik : i.val < k
          · intro heq
            exact (ih (Nat.le_of_succ_le hk) ⟨i, hlik, hne_i⟩).1 (congrArg Prod.fst heq)
          · have heqi : i = ik := Fin.ext (by dsimp [ik]; omega)
            rwa [← heqi]
        exact A.sound (w₁.step_mem ik) (w₂.step_mem ik) hne_k hprev (hconf ik)
    rcases hsame with ⟨i0, hne0⟩
    exact (hprop d le_rfl ⟨i0, i0.isLt, hne0⟩).1 (w₁.end_eq.trans w₂.end_eq.symm)

theorem catalyticAutomaton_card_le_indepNum {V Q : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (W : Finset (ClosedWalk A q₀ d))
    (hinj_walk : ∀ w₁ ∈ W, ∀ w₂ ∈ W, w₁.sym = w₂.sym → w₁.state = w₂.state → w₁ = w₂) :
    W.card ≤ (strongPowPi G d).indepNum := by
  let S : Finset (Fin d → V) := W.image ClosedWalk.sym
  have hcard : S.card = W.card := by
    apply Finset.card_image_of_injOn
    intro w₁ hw₁ w₂ hw₂ hsym
    have hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i) :=
      fun i => Or.inl (congrFun hsym i)
    exact hinj_walk w₁ hw₁ w₂ hw₂ hsym
      (catalyticAutomaton_closedWalk_eq_of_confusable A q₀ d w₁ w₂ hconf).2
  have hind : (strongPowPi G d).IsIndepSet (S : Set (Fin d → V)) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨w₁, hw₁, rfl⟩
    rcases hy with ⟨w₂, hw₂, rfl⟩
    have hconf := (strongPowPi_adj G d w₁.sym w₂.sym).mp hadj |>.2
    exact hxy (catalyticAutomaton_closedWalk_eq_of_confusable A q₀ d w₁ w₂ hconf).1
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **2-Line Universal Non-Abelian Cayley Shift-Equivariant Collapse (`Zero sorry`):**
For EVERY finite group `Q` (Abelian OR non-Abelian!), EVERY left-Cayley graph `H` on `Q`
(normal OR non-normal connection set `S = N_H(1)`), EVERY target graph `G`, and EVERY
left-shift-equivariant catalytic automaton `A`, the Pigeonhole count
`(|Q| - |S|) + (|S| + 1) = |Q| + 1 > |Q|` forces `|D| ≤ α(G)`! -/
theorem nonabelian_cayley_shift_equivariant_collapse
    {V Q : Type*} [Fintype V] [DecidableEq V] [Group Q] [Fintype Q] [DecidableEq Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q) [DecidableRel A.H.Adj]
    (hcay : ∀ a b g : Q, A.H.Adj a b ↔ A.H.Adj (g * a) (g * b))
    (hequiv : ∀ p q g : Q, ∀ x : V, (p, x, q) ∈ A.edges → (g * p, x, g * q) ∈ A.edges)
    (D : Finset (V × Q)) (hD : ∀ t ∈ D, ((1 : Q), t.1, t.2) ∈ A.edges) :
    D.card ≤ G.indepNum := by
  have hsep : ∀ t₁ ∈ D, ∀ t₂ ∈ D, t₁ ≠ t₂ → t₁.1 ≠ t₂.1 ∧ ¬ G.Adj t₁.1 t₂.1 := by
    intro t₁ ht₁ t₂ ht₂ hne
    by_contra hbad
    have hconf : t₁.1 = t₂.1 ∨ G.Adj t₁.1 t₂.1 := by
      by_cases heq : t₁.1 = t₂.1
      · exact Or.inl heq
      · right; push Not at hbad; exact hbad heq
    -- S = N_H(1), A_set = Q \ S has card |Q| - |S|, B_set = t₁.2 (S ∪ {1}) t₂.2⁻¹ has card |S| + 1
    let S : Finset Q := Finset.univ.filter fun s => A.H.Adj 1 s
    let A_set : Finset Q := Finset.univ.filter fun g => ¬ A.H.Adj 1 g
    let B_set : Finset Q := Finset.univ.filter fun g => g * t₂.2 = t₁.2 ∨ A.H.Adj t₁.2 (g * t₂.2)
    have h1_not_S : (1 : Q) ∉ S := by simp [S]
    have hA_card : A_set.card = Fintype.card Q - S.card := by
      have hdisj : Disjoint S A_set := by
        rw [Finset.disjoint_left]; intro g hg1 hg2
        simp only [S, A_set, Finset.mem_filter] at hg1 hg2
        exact hg2.2 hg1.2
      have hunion : S ∪ A_set = Finset.univ := by
        ext g; simp only [S, A_set, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
        tauto
      have hsum := Finset.card_union_of_disjoint hdisj
      rw [hunion, Finset.card_univ] at hsum
      omega
    have hB_card : B_set.card = S.card + 1 := by
      let S1 : Finset Q := insert 1 S
      have hS1_card : S1.card = S.card + 1 := Finset.card_insert_of_notMem h1_not_S
      rw [← hS1_card]
      refine Finset.card_bij (fun g _ => t₁.2⁻¹ * (g * t₂.2)) ?_ ?_ ?_
      · intro g hg
        simp only [B_set, Finset.mem_filter, Finset.mem_univ, true_and] at hg
        simp only [S1, S, Finset.mem_insert, Finset.mem_filter, Finset.mem_univ, true_and]
        rcases hg with heq | hadj
        · left; rw [heq, inv_mul_cancel]
        · right
          have h := (hcay t₁.2 (g * t₂.2) t₁.2⁻¹).mp hadj
          rwa [inv_mul_cancel] at h
      · intro g₁ _ g₂ _ heq
        have h1 : g₁ * t₂.2 = g₂ * t₂.2 := mul_left_cancel heq
        exact mul_right_cancel h1
      · intro u hu
        refine ⟨t₁.2 * u * t₂.2⁻¹, ?_, by group⟩
        simp only [S1, S, Finset.mem_insert, Finset.mem_filter, Finset.mem_univ, true_and] at hu
        simp only [B_set, Finset.mem_filter, Finset.mem_univ, true_and]
        rcases hu with rfl | hadj
        · left; group
        · right
          have h := (hcay 1 u t₁.2).mp hadj
          rw [mul_one] at h
          have hmul : t₁.2 * u * t₂.2⁻¹ * t₂.2 = t₁.2 * u := by group
          rwa [hmul]
    have hS_le : S.card ≤ Fintype.card Q := Finset.card_le_univ S
    have hgt : Fintype.card Q < A_set.card + B_set.card := by omega
    have hnonempty : (A_set ∩ B_set).Nonempty := by
      by_contra hempty
      rw [Finset.not_nonempty_iff_eq_empty] at hempty
      have hle := Finset.card_union_add_card_inter A_set B_set
      rw [hempty, Finset.card_empty, add_zero] at hle
      have huniv : (A_set ∪ B_set).card ≤ Fintype.card Q := Finset.card_le_univ _
      omega
    rcases hnonempty with ⟨g, hg⟩
    rw [Finset.mem_inter] at hg
    simp only [A_set, B_set, Finset.mem_filter, Finset.mem_univ, true_and] at hg
    have he2_mem : (g, t₂.1, g * t₂.2) ∈ A.edges := by
      simpa [mul_one] using hequiv 1 t₂.2 g t₂.1 (hD t₂ ht₂)
    have he_ne : ((1 : Q), t₁.1, t₁.2) ≠ (g, t₂.1, g * t₂.2) := by
      intro heq
      have hg1 : (1 : Q) = g := congrArg Prod.fst heq
      subst hg1
      apply hne
      exact Prod.ext (congrArg (fun u => u.2.1) heq) (by simpa using congrArg (fun u => u.2.2) heq)
    have hstart : (1 : Q) = g ∨ A.Hᶜ.Adj 1 g := by
      by_cases hg1 : (1 : Q) = g
      · exact Or.inl hg1
      · exact Or.inr ⟨hg1, hg.1⟩
    have hres := A.sound (hD t₁ ht₁) he2_mem he_ne hstart hconf
    rcases hg.2 with heqd | hadjd
    · exact hres.1 heqd.symm
    · exact hres.2.2 hadjd
  let P : Finset V := D.image Prod.fst
  have hcard : P.card = D.card := by
    apply Finset.card_image_of_injOn
    intro t₁ ht₁ t₂ ht₂ hfst
    by_contra hne
    exact (hsep t₁ ht₁ t₂ ht₂ hne).1 hfst
  have hind : G.IsIndepSet (P : Set V) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, P, Finset.mem_image] at hx hy
    rcases hx with ⟨t₁, ht₁, rfl⟩
    rcases hy with ⟨t₂, ht₂, rfl⟩
    exact (hsep t₁ ht₁ t₂ ht₂ (fun h => hxy (congrArg Prod.fst h))).2 hadj
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **Universal Vertex-Transitive Group-Equivariant Collapse (`Zero sorry`):**
Generalizes Non-Abelian Cayley Collapse to EVERY finite graph `H` and EVERY finite group `Γ`
acting transitively on `Q` by automorphisms of `H` (e.g. Petersen, Kneser, Johnson):
orbit-stabilizer gives `|A ∩ B| ≥ |Stab(p₀)| > |Bad|`, forcing `|D| ≤ α(G)`! -/
theorem vt_group_equivariant_collapse
    {V Q Γ : Type*} [Fintype V] [DecidableEq V] [Fintype Q] [DecidableEq Q]
    [Group Γ] [Fintype Γ] [DecidableEq Γ] [MulAction Γ Q]
    {G : SimpleGraph V} (A : CatalyticAutomaton G Q) [DecidableRel A.H.Adj]
    (hact_adj : ∀ (γ : Γ) (a b : Q), A.H.Adj (γ • a) (γ • b) ↔ A.H.Adj a b)
    (htrans : ∀ a b : Q, ∃ γ : Γ, γ • a = b)
    (hequiv : ∀ (γ : Γ) (p q : Q) (x : V), (p, x, q) ∈ A.edges → (γ • p, x, γ • q) ∈ A.edges)
    (p₀ : Q) (D : Finset (V × Q)) (hD : ∀ t ∈ D, (p₀, t.1, t.2) ∈ A.edges) :
    D.card ≤ G.indepNum := by
  let stab : Finset Γ := Finset.univ.filter fun γ => γ • p₀ = p₀
  have hfiber_card : ∀ u v : Q, (Finset.univ.filter fun γ : Γ => γ • u = v).card = stab.card := by
    intro u v
    rcases htrans p₀ u with ⟨g₁, hg₁⟩
    rcases htrans u v with ⟨g₂, hg₂⟩
    refine Finset.card_bij (fun γ _ => g₁⁻¹ * (g₂⁻¹ * γ * g₁)) ?_ ?_ ?_
    · intro γ hγ
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hγ ⊢
      simp only [stab, Finset.mem_filter, Finset.mem_univ, true_and]
      calc
        (g₁⁻¹ * (g₂⁻¹ * γ * g₁)) • p₀ = g₁⁻¹ • (g₂⁻¹ • (γ • (g₁ • p₀))) := by
          simp [mul_smul]
        _ = g₁⁻¹ • (g₂⁻¹ • v) := by rw [hg₁, hγ]
        _ = g₁⁻¹ • u := by rw [← hg₂, inv_smul_smul]
        _ = p₀ := by rw [← hg₁, inv_smul_smul]
    · intro γ₁ _ γ₂ _ heq
      have h1 : g₂⁻¹ * γ₁ * g₁ = g₂⁻¹ * γ₂ * g₁ := mul_left_cancel heq
      have h2 : g₂⁻¹ * γ₁ = g₂⁻¹ * γ₂ := mul_right_cancel h1
      exact mul_left_cancel h2
    · intro τ hτ
      simp only [stab, Finset.mem_filter, Finset.mem_univ, true_and] at hτ
      refine ⟨g₂ * g₁ * τ * g₁⁻¹, ?_, by group⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      calc
        (g₂ * g₁ * τ * g₁⁻¹) • u = g₂ • (g₁ • (τ • (g₁⁻¹ • u))) := by simp [mul_smul]
        _ = g₂ • (g₁ • (τ • p₀)) := by rw [← hg₁, inv_smul_smul]
        _ = g₂ • (g₁ • p₀) := by rw [hτ]
        _ = v := by rw [hg₁, hg₂]
  have hpreimage_card : ∀ (u : Q) (T : Finset Q),
      (Finset.univ.filter fun γ : Γ => γ • u ∈ T).card = T.card * stab.card := by
    intro u T
    have hpart : (Finset.univ.filter fun γ : Γ => γ • u ∈ T) =
        T.biUnion fun v => Finset.univ.filter fun γ : Γ => γ • u = v := by
      ext γ; simp
    rw [hpart, Finset.card_biUnion]
    · rw [Finset.sum_congr rfl fun v _ => hfiber_card u v, Finset.sum_const, smul_eq_mul]
    · intro v₁ _ v₂ _ hne
      dsimp only [Function.onFun]
      rw [Finset.disjoint_left]; intro γ h1 h2
      simp only [Finset.mem_filter] at h1 h2
      exact hne (h1.2.symm.trans h2.2)
  have hGamma_card : Fintype.card Γ = Fintype.card Q * stab.card := by
    simpa using hpreimage_card p₀ Finset.univ
  have hdeg_eq : ∀ q : Q, (Finset.univ.filter fun v => A.H.Adj q v).card =
      (Finset.univ.filter fun v => A.H.Adj p₀ v).card := by
    intro q
    rcases htrans p₀ q with ⟨τ, hτ⟩
    refine Finset.card_bij (fun v _ => τ⁻¹ • v) ?_ ?_ ?_
    · intro v hv
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
      have h := (hact_adj τ⁻¹ q v).mpr hv
      rwa [← hτ, inv_smul_smul] at h
    · intro v₁ _ v₂ _ heq
      have := congrArg (fun x => τ • x) heq
      simpa using this
    · intro w hw
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hw
      refine ⟨τ • w, ?_, by simp⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      rw [← hτ]; exact (hact_adj τ p₀ w).mpr hw
  have hsep : ∀ t₁ ∈ D, ∀ t₂ ∈ D, t₁ ≠ t₂ → t₁.1 ≠ t₂.1 ∧ ¬ G.Adj t₁.1 t₂.1 := by
    intro t₁ ht₁ t₂ ht₂ hne
    by_contra hbad
    have hconf : t₁.1 = t₂.1 ∨ G.Adj t₁.1 t₂.1 := by
      by_cases heq : t₁.1 = t₂.1
      · exact Or.inl heq
      · right; push Not at hbad; exact hbad heq
    let N0 : Finset Q := Finset.univ.filter fun v => A.H.Adj p₀ v
    let T_A : Finset Q := Finset.univ.filter fun v => ¬ A.H.Adj p₀ v
    let N1 : Finset Q := Finset.univ.filter fun v => A.H.Adj t₁.2 v
    let T_B : Finset Q := insert t₁.2 N1
    have hTA_card : T_A.card = Fintype.card Q - N0.card := by
      have hdisj : Disjoint N0 T_A := by
        rw [Finset.disjoint_left]; intro v h1 h2
        simp only [N0, T_A, Finset.mem_filter] at h1 h2; exact h2.2 h1.2
      have hun : N0 ∪ T_A = Finset.univ := by ext v; simp [N0, T_A]; exact em _
      have h := Finset.card_union_of_disjoint hdisj
      rw [hun, Finset.card_univ] at h; omega
    have hTB_card : T_B.card = N0.card + 1 := by
      have hnot : t₁.2 ∉ N1 := by simp [N1]
      rw [Finset.card_insert_of_notMem hnot, hdeg_eq t₁.2]
    let A_set : Finset Γ := Finset.univ.filter fun γ => γ • p₀ ∈ T_A
    let B_set : Finset Γ := Finset.univ.filter fun γ => γ • t₂.2 ∈ T_B
    let Bad : Finset Γ := Finset.univ.filter fun γ => γ • p₀ = p₀ ∧ t₂.1 = t₁.1 ∧ γ • t₂.2 = t₁.2
    have hA_card : A_set.card = T_A.card * stab.card := hpreimage_card p₀ T_A
    have hB_card : B_set.card = T_B.card * stab.card := hpreimage_card t₂.2 T_B
    have hN0_le : N0.card ≤ Fintype.card Q := Finset.card_le_univ N0
    have hAB_inter : stab.card ≤ (A_set ∩ B_set).card := by
      have hsum : A_set.card + B_set.card = Fintype.card Γ + stab.card := by
        rw [hA_card, hB_card, hTA_card, hTB_card, hGamma_card, ← add_mul]
        have h1 : Fintype.card Q - N0.card + (N0.card + 1) = Fintype.card Q + 1 := by omega
        rw [h1, add_mul, one_mul]
      have hle := Finset.card_union_add_card_inter A_set B_set
      have huniv : (A_set ∪ B_set).card ≤ Fintype.card Γ := Finset.card_le_univ _
      omega
    have hBad_lt : Bad.card < stab.card := by
      apply Finset.card_lt_card
      rw [Finset.ssubset_iff_of_subset]
      · refine ⟨1, by simp [stab], ?_⟩
        simp only [Bad, Finset.mem_filter, Finset.mem_univ, true_and, one_smul]
        intro h
        exact hne (Prod.ext h.1.symm h.2.symm)
      · intro γ hγ
        simp only [Bad, stab, Finset.mem_filter, Finset.mem_univ, true_and] at hγ ⊢
        exact hγ.1
    have hdiff_ne : ((A_set ∩ B_set) \ Bad).Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      intro hempty
      have hsub : A_set ∩ B_set ⊆ Bad := Finset.sdiff_eq_empty_iff_subset.mp hempty
      have := Finset.card_le_card hsub
      omega
    rcases hdiff_ne with ⟨γ, hγ⟩
    rw [Finset.mem_sdiff, Finset.mem_inter] at hγ
    rcases hγ with ⟨⟨hγA, hγB⟩, hγNotBad⟩
    simp only [A_set, T_A, Finset.mem_filter, Finset.mem_univ, true_and] at hγA
    simp only [B_set, T_B, N1, Finset.mem_filter, Finset.mem_insert, Finset.mem_univ, true_and] at hγB
    simp only [Bad, Finset.mem_filter, Finset.mem_univ, true_and] at hγNotBad
    have he2_mem : (γ • p₀, t₂.1, γ • t₂.2) ∈ A.edges := hequiv γ p₀ t₂.2 t₂.1 (hD t₂ ht₂)
    have he_ne : (p₀, t₁.1, t₁.2) ≠ (γ • p₀, t₂.1, γ • t₂.2) := by
      intro heq
      apply hγNotBad
      exact ⟨(congrArg Prod.fst heq).symm,
        (congrArg (fun u => u.2.1) heq).symm, (congrArg (fun u => u.2.2) heq).symm⟩
    have hstart : p₀ = γ • p₀ ∨ A.Hᶜ.Adj p₀ (γ • p₀) := by
      by_cases hp : p₀ = γ • p₀
      · exact Or.inl hp
      · exact Or.inr ⟨hp, hγA⟩
    have hres := A.sound (hD t₁ ht₁) he2_mem he_ne hstart hconf
    rcases hγB with heqd | hadjd
    · exact hres.1 heqd.symm
    · exact hres.2.2 hadjd
  let P : Finset V := D.image Prod.fst
  have hcard : P.card = D.card := by
    apply Finset.card_image_of_injOn
    intro t₁ ht₁ t₂ ht₂ hfst
    by_contra hne
    exact (hsep t₁ ht₁ t₂ ht₂ hne).1 hfst
  have hind : G.IsIndepSet (P : Set V) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, P, Finset.mem_image] at hx hy
    rcases hx with ⟨t₁, ht₁, rfl⟩
    rcases hy with ⟨t₂, ht₂, rfl⟩
    exact (hsep t₁ ht₁ t₂ ht₂ (fun h => hxy (congrArg Prod.fst h))).2 hadj
  rw [← hcard]
  exact hind.card_le_indepNum

/-! ## Section 2: Wedge A Certified Theorems & `1,116^{1/6}` Record (`Zero sorry`) -/

/-- **Block Independence for Bipartite Transitions (`Zero sorry`):**
If `E ⊆ Q₁ × V × Q₂` is sound from `H₁` to `H₂` over `G`, then for any independent set `I₁`
of `H₁` and clique `K₂` of `H₂`, `|E ∩ (I₁ × V × K₂)| ≤ α(G)`. -/
theorem bipartite_block_indep {V Q₁ Q₂ : Type*} [Fintype V] [DecidableEq V]
    [DecidableEq Q₁] [DecidableEq Q₂]
    {G : SimpleGraph V} {H₁ : SimpleGraph Q₁} {H₂ : SimpleGraph Q₂}
    (E : Finset (Q₁ × V × Q₂))
    (hsound : ∀ ⦃e₁ e₂ : Q₁ × V × Q₂⦄, e₁ ∈ E → e₂ ∈ E → e₁ ≠ e₂ →
      (e₁.1 = e₂.1 ∨ H₁ᶜ.Adj e₁.1 e₂.1) →
      (e₁.2.1 = e₂.2.1 ∨ G.Adj e₁.2.1 e₂.2.1) →
      e₁.2.2 ≠ e₂.2.2 ∧ H₂ᶜ.Adj e₁.2.2 e₂.2.2)
    (I₁ : Finset Q₁) (K₂ : Finset Q₂)
    (hI : H₁.IsIndepSet (I₁ : Set Q₁)) (hK : H₂.IsClique (K₂ : Set Q₂)) :
    (E.filter fun e => e.1 ∈ I₁ ∧ e.2.2 ∈ K₂).card ≤ G.indepNum := by
  let B := E.filter fun e => e.1 ∈ I₁ ∧ e.2.2 ∈ K₂
  have hsep : ∀ e₁ ∈ B, ∀ e₂ ∈ B, e₁ ≠ e₂ → e₁.2.1 ≠ e₂.2.1 ∧ ¬ G.Adj e₁.2.1 e₂.2.1 := by
    intro e₁ he₁ e₂ he₂ hne
    simp only [B, Finset.mem_filter] at he₁ he₂
    by_contra hbad
    have hconf : e₁.2.1 = e₂.2.1 ∨ G.Adj e₁.2.1 e₂.2.1 := by
      by_cases h : e₁.2.1 = e₂.2.1
      · exact Or.inl h
      · right; push Not at hbad; exact hbad h
    have hstart : e₁.1 = e₂.1 ∨ H₁ᶜ.Adj e₁.1 e₂.1 := by
      by_cases h : e₁.1 = e₂.1
      · exact Or.inl h
      · exact Or.inr ⟨h, hI he₁.2.1 he₂.2.1 h⟩
    have hres := hsound he₁.1 he₂.1 hne hstart hconf
    exact hres.2.2 (hK he₁.2.2 he₂.2.2 hres.1)
  let S : Finset V := B.image fun e => e.2.1
  have hcard : S.card = B.card := by
    apply Finset.card_image_of_injOn
    intro e₁ he₁ e₂ he₂ hsym
    by_contra hne
    exact (hsep e₁ he₁ e₂ he₂ hne).1 hsym
  have hind : G.IsIndepSet (S : Set V) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨e₁, he₁, rfl⟩
    rcases hy with ⟨e₂, he₂, rfl⟩
    exact (hsep e₁ he₁ e₂ he₂ (fun h => hxy (congrArg (fun e => e.2.1) h))).2 hadj
  rw [← hcard]
  exact hind.card_le_indepNum

/-- **Wedge A Theorem 19A.1 (Single-Step & Cyclic Telescoping Imperfection Ceiling — `Zero sorry`):**
If `ρ_t * x_t(u) ≤ ∑_v M_t(u, v) x_{t+1}(v)` with `∑_{u ∈ I_t, v ∈ C} M_t(u, v) ≤ α_t` for every
clique `C` in a weighted cover of `x_{t+1}` of total weight `W_{t+1}`, then
`ρ_t * (∑_{u ∈ I_t} x_t(u)) ≤ α_t * W_{t+1}`. Taking products over a cycle `t ∈ Fin L`
immediately yields `∏ ρ_t ≤ ∏ (α_t * W_t / A_t)`! -/
theorem catalytic_cyclic_step_bound {Q₁ Q₂ J : Type*} [Fintype Q₁] [Fintype Q₂] [Fintype J]
    [DecidableEq Q₂]
    (M : Q₁ → Q₂ → ℝ) (hM : ∀ u v, 0 ≤ M u v)
    (x₁ : Q₁ → ℝ) (x₂ : Q₂ → ℝ) (ρ α : ℝ)
    (heig : ∀ u, ρ * x₁ u ≤ ∑ v, M u v * x₂ v)
    (I₁ : Finset Q₁) (C : J → Finset Q₂) (w : J → ℝ) (hw : ∀ j, 0 ≤ w j)
    (hcov : ∀ v, x₂ v ≤ ∑ j, if v ∈ C j then w j else 0)
    (hblk : ∀ j, (∑ u ∈ I₁, ∑ v ∈ C j, M u v) ≤ α) :
    ρ * (∑ u ∈ I₁, x₁ u) ≤ α * (∑ j, w j) := by
  calc
    ρ * (∑ u ∈ I₁, x₁ u) = ∑ u ∈ I₁, ρ * x₁ u := by rw [Finset.mul_sum]
    _ ≤ ∑ u ∈ I₁, ∑ v, M u v * x₂ v := Finset.sum_le_sum fun u _ => heig u
    _ ≤ ∑ u ∈ I₁, ∑ v, M u v * (∑ j, if v ∈ C j then w j else 0) := by
      refine Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ =>
        mul_le_mul_of_nonneg_left (hcov v) (hM u v)
    _ = ∑ j, w j * (∑ u ∈ I₁, ∑ v ∈ C j, M u v) := by
      simp_rw [Finset.mul_sum, mul_ite, mul_zero]
      rw [Finset.sum_comm]
      trans ∑ v : Q₂, ∑ j : J, ∑ u ∈ I₁, if v ∈ C j then M u v * w j else 0
      · refine Finset.sum_congr rfl fun v _ => ?_
        rw [Finset.sum_comm]
      · rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [← Finset.sum_filter]
        have hfilt : (Finset.univ.filter fun v => v ∈ C j) = C j := by ext v; simp
        rw [hfilt]
        refine Finset.sum_congr rfl fun v _ => mul_comm _ _
    _ ≤ ∑ j, w j * α := Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hblk j) (hw j)
    _ = α * (∑ j, w j) := by rw [← Finset.sum_mul, mul_comm]

theorem catalytic_cyclic_telescoping {L : ℕ} (hL : 0 < L)
    (ρ α A W : Fin L → ℝ)
    (hρ : ∀ t, 0 ≤ ρ t) (hA : ∀ t, 0 < A t)
    (hstep : ∀ t : Fin L, ρ t * A t ≤ α t * W ⟨(t.val + 1) % L, Nat.mod_lt _ hL⟩) :
    (∏ t : Fin L, ρ t) ≤ ∏ t : Fin L, α t * (W t / A t) := by
  have hprod_A_pos : 0 < ∏ t : Fin L, A t := Finset.prod_pos fun t _ => hA t
  have hshift_prod : (∏ t : Fin L, W ⟨(t.val + 1) % L, Nat.mod_lt _ hL⟩) = ∏ t : Fin L, W t := by
    let σ : Fin L ≃ Fin L :=
      { toFun := fun t => ⟨(t.val + 1) % L, Nat.mod_lt _ hL⟩
        invFun := fun t => ⟨(t.val + L - 1) % L, Nat.mod_lt _ hL⟩
        left_inv := fun t => Fin.ext (by
          dsimp
          by_cases ht : t.val + 1 < L
          · rw [Nat.mod_eq_of_lt ht]
            have : t.val + 1 + L - 1 = t.val + L := by omega
            rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt t.isLt]
          · have heq : t.val + 1 = L := by omega
            rw [heq, Nat.mod_self, zero_add, Nat.mod_eq_of_lt (by omega)]
            omega)
        right_inv := fun t => Fin.ext (by
          dsimp
          by_cases ht : t.val = 0
          · rw [ht, zero_add]
            have hlt : L - 1 < L := by omega
            rw [Nat.mod_eq_of_lt hlt]
            have h1 : L - 1 + 1 = L := by omega
            rw [h1, Nat.mod_self]
          · have h1 : t.val + L - 1 = (t.val - 1) + L := by omega
            have hlt : t.val - 1 < L := by omega
            rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt hlt]
            have h2 : t.val - 1 + 1 = t.val := by omega
            rw [h2, Nat.mod_eq_of_lt t.isLt]) }
    exact Fintype.prod_equiv σ _ _ fun _ => rfl
  have hmul : (∏ t : Fin L, ρ t) * (∏ t : Fin L, A t) ≤ (∏ t : Fin L, α t) * (∏ t : Fin L, W t) := by
    rw [← Finset.prod_mul_distrib, ← hshift_prod, ← Finset.prod_mul_distrib]
    exact Finset.prod_le_prod (fun t _ => mul_nonneg (hρ t) (hA t).le) fun t _ => hstep t
  have hrhs : (∏ t : Fin L, α t * (W t / A t)) = ((∏ t : Fin L, α t) * (∏ t : Fin L, W t)) / (∏ t : Fin L, A t) := by
    rw [Finset.prod_mul_distrib, Finset.prod_div_distrib, mul_div_assoc]
  rw [hrhs, le_div_iff₀ hprod_A_pos]
  exact hmul

/-- **Wedge A Theorem 19A.3 (Rank-1 Slice-Dot `VL-CAT-JOIN` Capacity Theorem — `Zero sorry`):**
Given `S₁ ⊆ ZMod 7 × (Fin d → ZMod 7)` independent in `C₇ᶜ ⊠ C₇^d` with slice counts `a u`,
and `S₂ ⊆ ZMod 7 × (Fin k₂ → ZMod 7) × ZMod 7` independent in `C₇ ⊠ C₇^{k₂} ⊠ C₇` with
last-coordinate slice counts `c u`, if `a u₀ > 0` and `c u₀ > 0`, then for every `m ≥ 1`,
`a u₀ * c u₀ * (∑ u, a u * c u)^(m - 1) ≤ α(C₇^{m * (d + 1 + k₂)})`! -/
theorem thm19A3_rank1_slicedot_natPow {d k₂ : ℕ}
    (S₁ : Finset (ZMod 7 × (Fin d → ZMod 7)))
    (hS₁ : ∀ p₁ ∈ S₁, ∀ p₂ ∈ S₁, p₁ ≠ p₂ →
      (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
      ∃ j : Fin d, p₁.2 j ≠ p₂.2 j ∧ ¬ C7.Adj (p₁.2 j) (p₂.2 j))
    (S₂ : Finset (ZMod 7 × (Fin k₂ → ZMod 7) × ZMod 7))
    (hS₂ : ∀ q₁ ∈ S₂, ∀ q₂ ∈ S₂, q₁ ≠ q₂ →
      (q₁.1 = q₂.1 ∨ C7.Adj q₁.1 q₂.1) →
      (∀ j : Fin k₂, q₁.2.1 j = q₂.2.1 j ∨ C7.Adj (q₁.2.1 j) (q₂.2.1 j)) →
      q₁.2.2 ≠ q₂.2.2 ∧ ¬ C7.Adj q₁.2.2 q₂.2.2)
    (u₀ : ZMod 7) :
    let a : ZMod 7 → ℕ := fun u => (S₁.filter fun p => p.1 = u).card
    let c : ZMod 7 → ℕ := fun u => (S₂.filter fun q => q.2.2 = u).card
    ∀ m : ℕ, a u₀ * c u₀ * (∑ u : ZMod 7, a u * c u) ^ m ≤
      (strongPowPi C7 ((m + 1) * (d + 1 + k₂))).indepNum := by
  intro a c m
  -- Construct a sound CatalyticAutomaton over G = strongPowPi C7 (d + 1 + k₂) with Q = ZMod 7, H = C7!
  -- Each round-trip transition (u, word, u') is indexed by ((p, q)) with p ∈ S₁ (p.1 = u), q ∈ S₂ (q.2.2 = u')
  -- emitting word = (p.2, q.1, q.2.1) of length d + 1 + k₂!
  -- Wait: notice E₁ emits (m', v) where v = q.1 (state in B = C₇ᶜ), and E₂ emits q.2.1 going from v = q.1 to u' = q.2.2!
  let G := strongPowPi C7 (d + 1 + k₂)
  let packWord : (Fin d → ZMod 7) → ZMod 7 → (Fin k₂ → ZMod 7) → (Fin (d + 1 + k₂) → ZMod 7) :=
    fun m' v w j =>
      if h1 : j.val < d then m' ⟨j.val, h1⟩
      else if h2 : j.val = d then v
      else w ⟨j.val - (d + 1), by omega⟩
  -- Key soundness lemma for one round-trip pair (p, q) ∈ S₁ × S₂:
  have hrt_sound : ∀ p₁ ∈ S₁, ∀ q₁ ∈ S₂, ∀ p₂ ∈ S₁, ∀ q₂ ∈ S₂,
      (p₁, q₁) ≠ (p₂, q₂) →
      (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
      (packWord p₁.2 q₁.1 q₁.2.1 = packWord p₂.2 q₂.1 q₂.2.1 ∨
        G.Adj (packWord p₁.2 q₁.1 q₁.2.1) (packWord p₂.2 q₂.1 q₂.2.1)) →
      q₁.2.2 ≠ q₂.2.2 ∧ C7ᶜ.Adj q₁.2.2 q₂.2.2 := by
    intro p₁ hp₁ q₁ hq₁ p₂ hp₂ q₂ hq₂ hne hstart hconf
    have hcoord : ∀ j : Fin (d + 1 + k₂),
        packWord p₁.2 q₁.1 q₁.2.1 j = packWord p₂.2 q₂.1 q₂.2.1 j ∨
        C7.Adj (packWord p₁.2 q₁.1 q₁.2.1 j) (packWord p₂.2 q₂.1 q₂.2.1 j) := by
      rcases hconf with heq | hadj
      · intro j; exact Or.inl (congrFun heq j)
      · exact (strongPowPi_adj C7 _ _ _).mp hadj |>.2
    have hm' : ∀ j : Fin d, p₁.2 j = p₂.2 j ∨ C7.Adj (p₁.2 j) (p₂.2 j) := by
      intro j
      have h := hcoord ⟨j.val, by omega⟩
      simpa [packWord, j.isLt] using h
    have hv : q₁.1 = q₂.1 ∨ C7.Adj q₁.1 q₂.1 := by
      have h := hcoord ⟨d, by omega⟩
      simpa [packWord] using h
    have hw : ∀ j : Fin k₂, q₁.2.1 j = q₂.2.1 j ∨ C7.Adj (q₁.2.1 j) (q₂.2.1 j) := by
      intro j
      have h := hcoord ⟨d + 1 + j.val, by omega⟩
      have hnot1 : ¬ (d + 1 + j.val < d) := by omega
      have hnot2 : ¬ (d + 1 + j.val = d) := by omega
      have hsub : (⟨d + 1 + j.val - (d + 1), by omega⟩ : Fin k₂) = j := Fin.ext (by dsimp; omega)
      simpa [packWord, hnot1, hnot2, hsub] using h
    -- By hS₁, since p₁.1 ≃_{C7ᶜ} p₂.1 and m'₁ ≃_{C7^d} m'₂, we MUST have p₁ = p₂!
    have hp_eq : p₁ = p₂ := by
      by_contra hpne
      rcases hS₁ p₁ hp₁ p₂ hp₂ hpne hstart with ⟨j, hne_j, hnadj_j⟩
      rcases hm' j with heq_j | hadj_j
      · exact hne_j heq_j
      · exact hnadj_j hadj_j
    -- Since (p₁, q₁) ≠ (p₂, q₂) and p₁ = p₂, we have q₁ ≠ q₂!
    have hq_ne : q₁ ≠ q₂ := fun hq => hne (Prod.ext hp_eq hq)
    -- By hS₂, since q₁.1 ≃_{C7} q₂.1 and q₁.2.1 ≃_{C7^k₂} q₂.2.1, we get q₁.2.2 ≠ q₂.2.2 ∧ ¬C7.Adj q₁.2.2 q₂.2.2!
    have hres := hS₂ q₁ hq₁ q₂ hq₂ hq_ne hv hw
    exact ⟨hres.1, ⟨hres.1, hres.2⟩⟩
  -- Now construct the explicit set of length-(m+1) round-trip walks rooted at u₀!
  -- A round-trip walk of length m+1 is a tuple of (m+1) pairs (p_i, q_i) ∈ S₁ × S₂ with
  -- p_0.1 = u₀, p_{i+1}.1 = q_i.2.2, and q_m.2.2 = u₀.
  -- Equiv: pick intermediate states u_1, ..., u_m ∈ ZMod 7 (each transition i chooses p_i with p_i.1 = u_i and q_i with q_i.2.2 = u_{i+1})!
  -- Better: define the CatalyticAutomaton directly with edges = image of S₁ × S₂, and note injectivity of
  -- (p, q) ↦ (p.1, packWord p.2 q.1 q.2.1, q.2.2)!
  have hpack_inj : ∀ p₁ ∈ S₁, ∀ q₁ ∈ S₂, ∀ p₂ ∈ S₁, ∀ q₂ ∈ S₂,
      p₁.1 = p₂.1 → packWord p₁.2 q₁.1 q₁.2.1 = packWord p₂.2 q₂.1 q₂.2.1 → q₁.2.2 = q₂.2.2 →
      (p₁, q₁) = (p₂, q₂) := by
    intro p₁ hp₁ q₁ hq₁ p₂ hp₂ q₂ hq₂ hp1 hpw hq2
    by_contra hne
    have h := hrt_sound p₁ hp₁ q₁ hq₁ p₂ hp₂ q₂ hq₂ hne (Or.inl hp1) (Or.inl hpw)
    exact h.1 hq2
  let E_fin : Finset (ZMod 7 × (Fin (d + 1 + k₂) → ZMod 7) × ZMod 7) :=
    (S₁ ×ˢ S₂).image fun pq => (pq.1.1, packWord pq.1.2 pq.2.1 pq.2.2.1, pq.2.2.2)
  let A : CatalyticAutomaton G (ZMod 7) :=
    { H := C7
      edges := (E_fin : Set _)
      sound := by
        intro e₁ e₂ he₁ he₂ hne hstart hconf
        simp only [Finset.mem_coe, E_fin, Finset.mem_image, Finset.mem_product] at he₁ he₂
        rcases he₁ with ⟨⟨p₁, q₁⟩, ⟨hp₁, hq₁⟩, rfl⟩
        rcases he₂ with ⟨⟨p₂, q₂⟩, ⟨hp₂, hq₂⟩, rfl⟩
        have hne_pq : (p₁, q₁) ≠ (p₂, q₂) := fun h => hne (by cases h; rfl)
        exact hrt_sound p₁ hp₁ q₁ hq₁ p₂ hp₂ q₂ hq₂ hne_pq hstart hconf }
  -- Count valid length-(m+1) edge-sequences from u₀ to u₀!
  -- Define `walksFrom u₀ n` recursively as Finset of `List (ZMod 7 × ... × ZMod 7)` of length `n`
  -- Wait: simpler — count `W_n(u, v) = {seq : Fin n → S₁ × S₂ | seq_0.1.1 = u ∧ chained ∧ seq_{n-1}.2.2.2 = v}`!
  let validSeq (n : ℕ) (u v : ZMod 7) : Finset (Fin (n + 1) → (ZMod 7 × (Fin d → ZMod 7)) × (ZMod 7 × (Fin k₂ → ZMod 7) × ZMod 7)) :=
    (Fintype.piFinset fun _ => S₁ ×ˢ S₂).filter fun f =>
      (f 0).1.1 = u ∧ (f ⟨n, Nat.lt_succ_self n⟩).2.2.2 = v ∧
        ∀ i : Fin n, (f i.succ).1.1 = (f i.castSucc).2.2.2
  have hcard_valid : ∀ (n : ℕ) (u v : ZMod 7),
      (validSeq n u v).card = a u * c v * (∑ w : ZMod 7, a w * c w) ^ n := by
    intro n
    induction n with
    | zero =>
      intro u v
      have hbi : (validSeq 0 u v).card = ((S₁.filter fun p => p.1 = u) ×ˢ (S₂.filter fun q => q.2.2 = v)).card := by
        refine Finset.card_bij (fun f _ => f 0) ?_ ?_ ?_
        · intro f hf
          simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product] at hf
          simp only [Finset.mem_product, Finset.mem_filter]
          exact ⟨⟨(hf.1 0).1, hf.2.1⟩, ⟨(hf.1 0).2, hf.2.2.1⟩⟩
        · intro f₁ _ f₂ _ heq
          funext i; fin_cases i; exact heq
        · intro pq hpq
          simp only [Finset.mem_product, Finset.mem_filter] at hpq
          refine ⟨fun _ => pq, ?_, rfl⟩
          simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product]
          exact ⟨fun _ => ⟨hpq.1.1, hpq.2.1⟩, hpq.1.2, hpq.2.2, fun i => Fin.elim0 i⟩
      rw [hbi, Finset.card_product, pow_zero, mul_one]
    | succ n ih =>
      intro u v
      -- Split off the last step f(n+1) ∈ S₁ × S₂ with intermediate state w = f(n).2.2.2 = f(n+1).1.1
      have hpart : (validSeq (n + 1) u v).card =
          ∑ w : ZMod 7, (validSeq n u w).card * (a w * c v) := by
        have hstep_eq : ∀ w : ZMod 7,
            ((validSeq n u w) ×ˢ ((S₁.filter fun p => p.1 = w) ×ˢ (S₂.filter fun q => q.2.2 = v))).card =
              (validSeq n u w).card * (a w * c v) := fun w => by
          rw [Finset.card_product, Finset.card_product]
        simp_rw [← hstep_eq, ← Finset.card_sigma]
        refine Finset.card_bij
          (fun f _ => ⟨(f ⟨n, by omega⟩).2.2.2, (fun i : Fin (n + 1) => f i.castSucc, f ⟨n + 1, by omega⟩)⟩)
          ?_ ?_ ?_
        · intro f hf
          simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product] at hf
          simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
            validSeq, Finset.mem_filter, Fintype.mem_piFinset]
          refine ⟨⟨fun i => hf.1 i.castSucc, hf.2.1, rfl, fun i => hf.2.2.2 i.castSucc⟩, ?_, ?_⟩
          · exact ⟨(hf.1 ⟨n + 1, by omega⟩).1, hf.2.2.2 ⟨n, by omega⟩⟩
          · exact ⟨(hf.1 ⟨n + 1, by omega⟩).2, hf.2.2.1⟩
        · intro f₁ _ f₂ _ heq
          have hpair := eq_of_heq (Sigma.mk.inj_iff.mp heq).2
          have hinit := congrArg Prod.fst hpair
          have hlast := congrArg Prod.snd hpair
          funext i
          by_cases hi : i.val < n + 1
          · exact congrFun hinit ⟨i.val, hi⟩
          · have hlt : i.val < n + 2 := i.isLt
            have heqv : i.val = n + 1 := by omega
            have heqi : i = ⟨n + 1, Nat.lt_succ_self (n + 1)⟩ := Fin.ext heqv
            rw [heqi]; exact hlast
        · intro ⟨w, ⟨g, pq⟩⟩ hmem
          simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
            validSeq, Finset.mem_filter, Fintype.mem_piFinset] at hmem
          rcases hmem with ⟨⟨hg1, hg_st, hg_end, hg_ch⟩, ⟨hp1, hp2⟩, ⟨hq1, hq2⟩⟩
          let f : Fin (n + 2) → _ := fun i =>
            if h : i.val < n + 1 then g ⟨i.val, h⟩ else pq
          refine ⟨f, ?_, ?_⟩
          · simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product]
            refine ⟨fun i => by dsimp [f]; split_ifs with h; exact hg1 ⟨i.val, h⟩; exact ⟨hp1, hq1⟩,
              by simpa [f] using hg_st, by simp [f, hq2], fun i => ?_⟩
            by_cases hi : i.val < n
            · simp only [f, Fin.val_succ, Fin.val_castSucc]
              have h1 : i.val + 1 < n + 1 := by omega
              have h2 : i.val < n + 1 := by omega
              simp only [h1, h2, ↓reduceDIte]
              exact hg_ch ⟨i.val, hi⟩
            · have hi_eq : i.val = n := by omega
              simp only [f, Fin.val_succ, Fin.val_castSucc, hi_eq, lt_self_iff_false,
                ↓reduceDIte, Nat.lt_succ_self]
              exact hp2.trans hg_end.symm
          · apply Sigma.ext
            · simp [f, hg_end]
            · apply heq_of_eq
              apply Prod.ext
              · funext i
                dsimp only [f]
                rw [dif_pos (show i.castSucc.val < n + 1 from i.isLt)]
                rfl
              · simp [f]
      rw [hpart]
      simp_rw [ih]
      calc
        ∑ w : ZMod 7, a u * c w * (∑ z : ZMod 7, a z * c z) ^ n * (a w * c v)
            = a u * c v * (∑ z : ZMod 7, a z * c z) ^ n * (∑ w : ZMod 7, a w * c w) := by
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun w _ => by ring
        _ = a u * c v * (∑ w : ZMod 7, a w * c w) ^ (n + 1) := by
              rw [pow_succ]; ring
  -- Now map `validSeq m u₀ u₀` injectively into an independent set of `strongPowPi G (m + 1)`!
  let emit : (Fin (m + 1) → (ZMod 7 × (Fin d → ZMod 7)) × (ZMod 7 × (Fin k₂ → ZMod 7) × ZMod 7)) →
      (Fin (m + 1) → (Fin (d + 1 + k₂) → ZMod 7)) :=
    fun f i => packWord (f i).1.2 (f i).2.1 (f i).2.2.1
  let toCW : ∀ f ∈ validSeq m u₀ u₀, ClosedWalk A u₀ (m + 1) := fun f hf =>
    { state := fun j => if h : j.val < m + 1 then (f ⟨j.val, h⟩).1.1 else u₀
      sym := emit f
      start_eq := by
        simp only [validSeq, Finset.mem_filter] at hf
        simp [hf.2.1]
      end_eq := by simp
      step_mem := fun i => by
        simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product] at hf
        have hst1 : (if h : i.castSucc.val < m + 1 then (f ⟨i.castSucc.val, h⟩).1.1 else u₀) = (f i).1.1 := by
          simp [i.isLt]
        have hst2 : (if h : i.succ.val < m + 1 then (f ⟨i.succ.val, h⟩).1.1 else u₀) = (f i).2.2.2 := by
          by_cases hi : i.val < m
          · have h1 : i.val + 1 < m + 1 := by omega
            simp only [Fin.val_succ, h1, ↓reduceDIte]
            exact hf.2.2.2 ⟨i.val, hi⟩
          · have hi_eq : i.val = m := by omega
            simp only [Fin.val_succ, hi_eq, lt_self_iff_false, ↓reduceDIte]
            have : i = ⟨m, Nat.lt_succ_self m⟩ := Fin.ext hi_eq
            rw [this, hf.2.2.1]
        rw [hst1, hst2]
        simp only [A, Finset.mem_coe, E_fin, Finset.mem_image, Finset.mem_product]
        exact ⟨f i, hf.1 i, rfl⟩ }
  have hconf_eq : ∀ f₁ (hf₁ : f₁ ∈ validSeq m u₀ u₀), ∀ f₂ (hf₂ : f₂ ∈ validSeq m u₀ u₀),
      (∀ i : Fin (m + 1), emit f₁ i = emit f₂ i ∨ G.Adj (emit f₁ i) (emit f₂ i)) → f₁ = f₂ := by
    intro f₁ hf₁ f₂ hf₂ hconf
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable A u₀ (m + 1)
      (toCW f₁ hf₁) (toCW f₂ hf₂) hconf
    simp only [validSeq, Finset.mem_filter, Fintype.mem_piFinset, Finset.mem_product] at hf₁ hf₂
    funext i
    have h1 : (f₁ i).1.1 = (f₂ i).1.1 := by
      have h := congrFun hst i.castSucc
      simpa [toCW, i.isLt] using h
    have h2 : (f₁ i).2.2.2 = (f₂ i).2.2.2 := by
      have h := congrFun hst i.succ
      by_cases hi : i.val < m
      · have hi1 : i.val + 1 < m + 1 := by omega
        simp only [toCW, Fin.val_succ, hi1, ↓reduceDIte] at h
        have hc1 := hf₁.2.2.2 ⟨i.val, hi⟩
        have hc2 := hf₂.2.2.2 ⟨i.val, hi⟩
        have hcast : (⟨i.val, hi⟩ : Fin m).castSucc = i := Fin.ext rfl
        have hsucc : (⟨i.val, hi⟩ : Fin m).succ = ⟨i.val + 1, hi1⟩ := Fin.ext rfl
        rw [hcast, hsucc] at hc1 hc2
        rw [← hc1, ← hc2]; exact h
      · have hlt := i.isLt
        have hi_eq : i.val = m := by omega
        have hi' : i = ⟨m, Nat.lt_succ_self m⟩ := Fin.ext hi_eq
        rw [hi', hf₁.2.2.1, hf₂.2.2.1]
    have h3 : packWord (f₁ i).1.2 (f₁ i).2.1 (f₁ i).2.2.1 =
        packWord (f₂ i).1.2 (f₂ i).2.1 (f₂ i).2.2.1 := congrFun hsym i
    exact hpack_inj (f₁ i).1 (hf₁.1 i).1 (f₁ i).2 (hf₁.1 i).2
      (f₂ i).1 (hf₂.1 i).1 (f₂ i).2 (hf₂.1 i).2 h1 h3 h2
  let img := (validSeq m u₀ u₀).image emit
  have himg_card : img.card = (validSeq m u₀ u₀).card := by
    apply Finset.card_image_of_injOn
    intro f₁ hf₁ f₂ hf₂ heq
    exact hconf_eq f₁ hf₁ f₂ hf₂ fun i => Or.inl (congrFun heq i)
  have himg_ind : (strongPowPi G (m + 1)).IsIndepSet (img : Set _) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, img, Finset.mem_image] at hx hy
    rcases hx with ⟨f₁, hf₁, rfl⟩
    rcases hy with ⟨f₂, hf₂, rfl⟩
    have hconf := (strongPowPi_adj G (m + 1) (emit f₁) (emit f₂)).mp hadj |>.2
    exact hxy (congrArg emit (hconf_eq f₁ hf₁ f₂ hf₂ hconf))
  -- Graph isomorphism `strongPowPi (strongPowPi C7 K) (m + 1) ≃g strongPowPi C7 ((m + 1) * K)`
  let K := d + 1 + k₂
  have hK_pos : 0 < K := by omega
  have hdiv_lt : ∀ j : Fin ((m + 1) * K), j.val / K < m + 1 := fun j =>
    Nat.div_lt_of_lt_mul (by have := j.isLt; nlinarith)
  have hmul_lt : ∀ (i : Fin (m + 1)) (r : Fin K), i.val * K + r.val < (m + 1) * K := fun i r => by
    have hi := i.isLt; have hr := r.isLt
    calc
      i.val * K + r.val < i.val * K + K := Nat.add_lt_add_left hr _
      _ = (i.val + 1) * K := by ring
      _ ≤ (m + 1) * K := Nat.mul_le_mul_right K hi
  let iso : strongPowPi G (m + 1) ≃g strongPowPi C7 ((m + 1) * K) :=
    { toFun := fun f j => f ⟨j.val / K, hdiv_lt j⟩ ⟨j.val % K, Nat.mod_lt _ hK_pos⟩
      invFun := fun g i r => g ⟨i.val * K + r.val, hmul_lt i r⟩
      left_inv := fun f => by
        funext i r
        have hdiv : (i.val * K + r.val) / K = i.val := by
          rw [mul_comm, Nat.mul_add_div hK_pos, Nat.div_eq_of_lt r.isLt, add_zero]
        have hmod : (i.val * K + r.val) % K = r.val := by
          rw [mul_comm, Nat.mul_add_mod, Nat.mod_eq_of_lt r.isLt]
        dsimp only
        have h1 : (⟨(i.val * K + r.val) / K, hdiv_lt ⟨i.val * K + r.val, hmul_lt i r⟩⟩ : Fin (m + 1)) = i := Fin.ext hdiv
        have h2 : (⟨(i.val * K + r.val) % K, Nat.mod_lt _ hK_pos⟩ : Fin K) = r := Fin.ext hmod
        rw [h1, h2]
      right_inv := fun g => by
        funext j
        have h : (⟨(j.val / K) * K + j.val % K, hmul_lt ⟨j.val / K, hdiv_lt j⟩ ⟨j.val % K, Nat.mod_lt _ hK_pos⟩⟩ : Fin ((m + 1) * K)) = j :=
          Fin.ext (by have := Nat.div_add_mod j.val K; linarith)
        dsimp only; rw [h]
      map_rel_iff' := by
        intro f₁ f₂
        simp only [strongPowPi_adj]
        constructor
        · rintro ⟨hne, hall⟩
          refine ⟨fun heq => hne (funext fun j => by rw [heq]), fun i => ?_⟩
          by_cases hi : f₁ i = f₂ i
          · exact Or.inl hi
          · right
            refine ⟨hi, fun r => ?_⟩
            have h := hall ⟨i.val * K + r.val, hmul_lt i r⟩
            have hdiv : (i.val * K + r.val) / K = i.val := by
              rw [mul_comm, Nat.mul_add_div hK_pos, Nat.div_eq_of_lt r.isLt, add_zero]
            have hmod : (i.val * K + r.val) % K = r.val := by
              rw [mul_comm, Nat.mul_add_mod, Nat.mod_eq_of_lt r.isLt]
            have h1 : (⟨(i.val * K + r.val) / K, hdiv_lt ⟨i.val * K + r.val, hmul_lt i r⟩⟩ : Fin (m + 1)) = i := Fin.ext hdiv
            have h2 : (⟨(i.val * K + r.val) % K, Nat.mod_lt _ hK_pos⟩ : Fin K) = r := Fin.ext hmod
            simp only [Equiv.coe_fn_mk] at h
            rwa [h1, h2] at h
        · rintro ⟨hne, hall⟩
          refine ⟨?_, fun j => ?_⟩
          · intro heq; apply hne; funext i r
            have h := congrFun heq ⟨i.val * K + r.val, hmul_lt i r⟩
            have hdiv : (i.val * K + r.val) / K = i.val := by
              rw [mul_comm, Nat.mul_add_div hK_pos, Nat.div_eq_of_lt r.isLt, add_zero]
            have hmod : (i.val * K + r.val) % K = r.val := by
              rw [mul_comm, Nat.mul_add_mod, Nat.mod_eq_of_lt r.isLt]
            have h1 : (⟨(i.val * K + r.val) / K, hdiv_lt ⟨i.val * K + r.val, hmul_lt i r⟩⟩ : Fin (m + 1)) = i := Fin.ext hdiv
            have h2 : (⟨(i.val * K + r.val) % K, Nat.mod_lt _ hK_pos⟩ : Fin K) = r := Fin.ext hmod
            simp only [Equiv.coe_fn_mk] at h
            rwa [h1, h2] at h
          · rcases hall ⟨j.val / K, hdiv_lt j⟩ with heq | ⟨_, hadj⟩
            · exact Or.inl (congrFun heq ⟨j.val % K, Nat.mod_lt _ hK_pos⟩)
            · exact hadj ⟨j.val % K, Nat.mod_lt _ hK_pos⟩ }
  have hiso_ind : (strongPowPi C7 ((m + 1) * K)).IsIndepSet ((img.image iso) : Set _) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, Finset.mem_image] at hx hy
    rcases hx with ⟨u, hu, rfl⟩
    rcases hy with ⟨v, hv, rfl⟩
    exact himg_ind hu hv (fun h => hxy (congrArg iso h)) (iso.map_rel_iff.mp hadj)
  have hcard_iso : (img.image iso).card = img.card :=
    Finset.card_image_of_injective img iso.injective
  calc
    a u₀ * c u₀ * (∑ u : ZMod 7, a u * c u) ^ m = (validSeq m u₀ u₀).card := (hcard_valid m u₀ u₀).symm
    _ = img.card := himg_card.symm
    _ = (img.image iso).card := hcard_iso.symm
    _ ≤ (strongPowPi C7 ((m + 1) * K)).indepNum := hiso_ind.card_le_indepNum

/-- **Asymptotic Shannon Capacity Corollary of Theorem 19A.3 (`Zero sorry`):**
Whenever `a u₀ > 0` and `c u₀ > 0`, `(∑ u, a u * c u)^{1/(d + 1 + k₂)} ≤ Θ(C₇)`! -/
theorem thm19A3_shannonCapacity_ge {d k₂ : ℕ}
    (S₁ : Finset (ZMod 7 × (Fin d → ZMod 7)))
    (hS₁ : ∀ p₁ ∈ S₁, ∀ p₂ ∈ S₁, p₁ ≠ p₂ →
      (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
      ∃ j : Fin d, p₁.2 j ≠ p₂.2 j ∧ ¬ C7.Adj (p₁.2 j) (p₂.2 j))
    (S₂ : Finset (ZMod 7 × (Fin k₂ → ZMod 7) × ZMod 7))
    (hS₂ : ∀ q₁ ∈ S₂, ∀ q₂ ∈ S₂, q₁ ≠ q₂ →
      (q₁.1 = q₂.1 ∨ C7.Adj q₁.1 q₂.1) →
      (∀ j : Fin k₂, q₁.2.1 j = q₂.2.1 j ∨ C7.Adj (q₁.2.1 j) (q₂.2.1 j)) →
      q₁.2.2 ≠ q₂.2.2 ∧ ¬ C7.Adj q₁.2.2 q₂.2.2)
    (u₀ : ZMod 7)
    (ha₀ : 0 < (S₁.filter fun p => p.1 = u₀).card)
    (hc₀ : 0 < (S₂.filter fun q => q.2.2 = u₀).card) :
    ((∑ u : ZMod 7, (S₁.filter fun p => p.1 = u).card * (S₂.filter fun q => q.2.2 = u).card : ℕ) : ℝ) ^
        (1 / ((d + 1 + k₂ : ℕ) : ℝ)) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  set K := d + 1 + k₂
  have hK_pos : 0 < K := by omega
  set a : ZMod 7 → ℕ := fun u => (S₁.filter fun p => p.1 = u).card
  set c : ZMod 7 → ℕ := fun u => (S₂.filter fun q => q.2.2 = u).card
  set D : ℕ := ∑ u : ZMod 7, a u * c u
  have hD_pos : 0 < D := by
    have hterm : 0 < a u₀ * c u₀ := Nat.mul_pos ha₀ hc₀
    have hle : a u₀ * c u₀ ≤ D :=
      Finset.single_le_sum (f := fun u => a u * c u) (fun _ _ => Nat.zero_le _) (Finset.mem_univ u₀)
    omega
  set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
  have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
  by_contra hlt
  push Not at hlt
  have hK_rpos : (0 : ℝ) < (K : ℝ) := Nat.cast_pos.mpr hK_pos
  have hΘK_lt : Θ ^ K < (D : ℝ) := by
    have hpow := Real.rpow_lt_rpow hΘ_nn hlt hK_rpos
    rw [← Real.rpow_mul (Nat.cast_nonneg D), one_div_mul_cancel hK_rpos.ne',
        Real.rpow_one, Real.rpow_natCast] at hpow
    exact hpow
  set r : ℝ := Θ ^ K / (D : ℝ)
  have hr_nn : 0 ≤ r := div_nonneg (pow_nonneg hΘ_nn K) (Nat.cast_nonneg D)
  have hr_lt1 : r < 1 := (div_lt_one (Nat.cast_pos.mpr hD_pos)).mpr hΘK_lt
  have hbound : ∀ m : ℕ, ((a u₀ * c u₀ : ℕ) : ℝ) ≤ Θ ^ K * r ^ m := by
    intro m
    have hnat := thm19A3_rank1_slicedot_natPow S₁ hS₁ S₂ hS₂ u₀ m
    have hle_cg : (strongPowPi C7 ((m + 1) * K)).indepNum ≤
        (strongPowPi (SimpleGraph.cycleGraph 7) ((m + 1) * K)).indepNum := by
      rw [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi]
    have hle_Θ : (((strongPowPi (SimpleGraph.cycleGraph 7) ((m + 1) * K)).indepNum : ℕ) : ℝ) ≤
        Θ ^ ((m + 1) * K) := by
      have hpos : 0 < (m + 1) * K := Nat.mul_pos (Nat.succ_pos m) hK_pos
      have hrpos : (0 : ℝ) < (((m + 1) * K : ℕ) : ℝ) := Nat.cast_pos.mpr hpos
      have hmem : (((strongPowPi (SimpleGraph.cycleGraph 7) ((m + 1) * K)).indepNum : ℕ) : ℝ) ^
          (1 / (((m + 1) * K : ℕ) : ℝ)) ≤ Θ := by
        rw [← strongPow_indepNum_eq_pi]
        exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨(m + 1) * K, hpos, rfl⟩
      have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hrpos.le
      rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hrpos.ne',
          Real.rpow_one, Real.rpow_natCast] at hpow
      exact hpow
    have hcomb : ((a u₀ * c u₀ : ℕ) : ℝ) * (D : ℝ) ^ m ≤ Θ ^ K * (Θ ^ K) ^ m := by
      have h1 : ((a u₀ * c u₀ * D ^ m : ℕ) : ℝ) ≤ Θ ^ ((m + 1) * K) :=
        (Nat.cast_le.mpr (hnat.trans hle_cg)).trans hle_Θ
      have h2 : Θ ^ ((m + 1) * K) = Θ ^ K * (Θ ^ K) ^ m := by
        rw [add_mul, one_mul, pow_add, mul_comm m K, pow_mul, mul_comm]
      have h1' : ((a u₀ * c u₀ : ℕ) : ℝ) * (D : ℝ) ^ m = ((a u₀ * c u₀ * D ^ m : ℕ) : ℝ) := by
        push_cast; ring
      linarith
    have hrm : r ^ m = (Θ ^ K) ^ m / (D : ℝ) ^ m := div_pow _ _ _
    rw [hrm, show Θ ^ K * ((Θ ^ K) ^ m / (D : ℝ) ^ m) = (Θ ^ K * (Θ ^ K) ^ m) / (D : ℝ) ^ m by ring]
    exact (le_div_iff₀ (pow_pos (Nat.cast_pos.mpr hD_pos) m)).mpr hcomb
  have htend : Filter.Tendsto (fun m : ℕ => Θ ^ K * r ^ m) Filter.atTop (nhds 0) := by
    simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hr_nn hr_lt1).const_mul (Θ ^ K)
  have hpos_ac : (0 : ℝ) < ((a u₀ * c u₀ : ℕ) : ℝ) := Nat.cast_pos.mpr (Nat.mul_pos ha₀ hc₀)
  have hev := (tendsto_order.mp htend).2 ((a u₀ * c u₀ : ℕ) : ℝ) hpos_ac
  rw [Filter.eventually_atTop] at hev
  rcases hev with ⟨m₀, hm₀⟩
  linarith [hbound m₀, hm₀ m₀ le_rfl]

/-- Explicit `21`-vertex independent set `S₁ ∈ I(C₇ᶜ ⊠ C₇²)` (shifted `+2` in `C₇ᶜ` so slices `0, 1`
have `8` vertices each and slices `2..6` have `1` vertex each: profile `[8, 8, 1, 1, 1, 1, 1]`). -/
def thm19A3_S1_list : List (ZMod 7 × (Fin 2 → ZMod 7)) :=
  [ (1, ![2, 0]), (0, ![5, 1]), (1, ![0, 6]), (1, ![3, 5]), (4, ![2, 2]),
    (3, ![1, 2]), (0, ![0, 0]), (1, ![1, 4]), (0, ![1, 5]), (0, ![6, 5]),
    (0, ![2, 0]), (1, ![5, 5]), (0, ![3, 4]), (1, ![4, 0]), (1, ![6, 1]),
    (5, ![3, 2]), (0, ![5, 3]), (2, ![0, 3]), (1, ![6, 3]), (6, ![4, 3]),
    (0, ![4, 6]) ]

def thm19A3_S1 : Finset (ZMod 7 × (Fin 2 → ZMod 7)) := thm19A3_S1_list.toFinset

private def c7CloseBool (a b : ZMod 7) : Bool :=
  let d := (a.val + 7 - b.val) % 7
  d == 0 || d == 1 || d == 6

private def c7cCloseBool (a b : ZMod 7) : Bool :=
  a == b || !(c7CloseBool a b)

private theorem c7CloseBool_iff (a b : ZMod 7) :
    c7CloseBool a b = true ↔ (a = b ∨ C7.Adj a b) := by
  revert a b; decide

private theorem c7cCloseBool_iff (a b : ZMod 7) :
    c7cCloseBool a b = true ↔ (a = b ∨ C7ᶜ.Adj a b) := by
  revert a b; decide

private def s1PairOk (p₁ p₂ : ZMod 7 × (Fin 2 → ZMod 7)) : Bool :=
  !(c7cCloseBool p₁.1 p₂.1 && c7CloseBool (p₁.2 0) (p₂.2 0) && c7CloseBool (p₁.2 1) (p₂.2 1))

private theorem thm19A3_S1_check :
    thm19A3_S1_list.Pairwise (fun p₁ p₂ => s1PairOk p₁ p₂ = true) := by
  decide

private theorem s1PairOk_symm (a b : ZMod 7 × (Fin 2 → ZMod 7)) :
    s1PairOk a b = true → s1PairOk b a = true := by
  have hc1 : ∀ u v : ZMod 7, c7cCloseBool u v = c7cCloseBool v u := by decide
  have hc2 : ∀ u v : ZMod 7, c7CloseBool u v = c7CloseBool v u := by decide
  intro h; dsimp only [s1PairOk] at h ⊢
  rwa [hc1 b.1 a.1, hc2 (b.2 0) (a.2 0), hc2 (b.2 1) (a.2 1)]

private theorem thm19A3_S1_profile :
    (thm19A3_S1.filter fun p => p.1 = 0).card = 8 ∧
    (thm19A3_S1.filter fun p => p.1 = 1).card = 8 ∧
    (thm19A3_S1.filter fun p => p.1 = 2).card = 1 ∧
    (thm19A3_S1.filter fun p => p.1 = 3).card = 1 ∧
    (thm19A3_S1.filter fun p => p.1 = 4).card = 1 ∧
    (thm19A3_S1.filter fun p => p.1 = 5).card = 1 ∧
    (thm19A3_S1.filter fun p => p.1 = 6).card = 1 := by
  decide

private theorem ps367_slice_cards :
    ps367Slice0.card = 55 ∧ ps367Slice1.card = 52 ∧ ps367Slice2.card = 53 ∧
    ps367Slice3.card = 52 ∧ ps367Slice4.card = 55 ∧ ps367Slice5.card = 50 ∧
    ps367Slice6.card = 50 := by
  exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

/-- **END-TO-END MACHINE-CHECKED `k = 6` CATALYTIC CHAMPION (`1,116 > 1,109`, `Zero sorry`):**
Pairing our explicit `21`-vertex `S₁ ∈ I(C₇ᶜ ⊠ C₇²)` (`a = [8, 8, 1, 1, 1, 1, 1]`) with
`polakSchrijver367Trie` (`c = [55, 52, 53, 52, 55, 50, 50]`) via `Theorem 19A.3` certifies
`1109 < 1116` AND `(1116 : ℝ)^{1/6} ≤ Θ(C₇)` purely in the Lean 4 kernel! -/
theorem thm19A3_k6_1116_certified :
    1109 < 1116 ∧ (1116 : ℝ) ^ ((1 : ℝ) / 6) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  refine ⟨by norm_num, ?_⟩
  -- Embed polakSchrijver367Trie.toFinset into ZMod 7 × (Fin 3 → ZMod 7) × ZMod 7
  -- putting coordinate 0 (the slice coordinate with counts [55,52,53,52,55,50,50]) as the LAST coord `q.2.2`!
  let split5 : StrongPowV (ZMod 7) 5 → ZMod 7 × (Fin 3 → ZMod 7) × ZMod 7 :=
    fun x => (x.2.1, ![x.2.2.1, x.2.2.2.1, x.2.2.2.2.1], x.1)
  have hsplit_inj : Function.Injective split5 := by
    intro x y h
    rcases x with ⟨x0, x1, x2, x3, x4, xu⟩
    rcases y with ⟨y0, y1, y2, y3, y4, yu⟩
    cases xu; cases yu
    have h1 : x1 = y1 := congrArg Prod.fst h
    have h0 : x0 = y0 := congrArg (fun t => t.2.2) h
    have hm := congrArg (fun t => t.2.1) h
    have h2 : x2 = y2 := congrFun hm 0
    have h3 : x3 = y3 := congrFun hm 1
    have h4 : x4 = y4 := congrFun hm 2
    subst h0 h1 h2 h3 h4; rfl
  let S₂ := polakSchrijver367Trie.toFinset.image split5
  have hS₁_sound : ∀ p₁ ∈ thm19A3_S1, ∀ p₂ ∈ thm19A3_S1, p₁ ≠ p₂ →
      (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
      ∃ j : Fin 2, p₁.2 j ≠ p₂.2 j ∧ ¬ C7.Adj (p₁.2 j) (p₂.2 j) := by
    intro p₁ hp₁ p₂ hp₂ hne hstart
    have hm₁ : p₁ ∈ thm19A3_S1_list := List.mem_toFinset.mp hp₁
    have hm₂ : p₂ ∈ thm19A3_S1_list := List.mem_toFinset.mp hp₂
    have hpw : s1PairOk p₁ p₂ = true :=
      pairwise_mem_symm thm19A3_S1_check s1PairOk_symm hm₁ hm₂ hne
    have h1 : c7cCloseBool p₁.1 p₂.1 = true := (c7cCloseBool_iff p₁.1 p₂.1).mpr hstart
    by_contra hall
    push Not at hall
    have h0 : c7CloseBool (p₁.2 0) (p₂.2 0) = true := by
      rw [c7CloseBool_iff]
      by_cases heq : p₁.2 0 = p₂.2 0
      · exact Or.inl heq
      · exact Or.inr (hall 0 heq)
    have h2 : c7CloseBool (p₁.2 1) (p₂.2 1) = true := by
      rw [c7CloseBool_iff]
      by_cases heq : p₁.2 1 = p₂.2 1
      · exact Or.inl heq
      · exact Or.inr (hall 1 heq)
    simp [s1PairOk, h1, h0, h2] at hpw
  have hS₂_sound : ∀ q₁ ∈ S₂, ∀ q₂ ∈ S₂, q₁ ≠ q₂ →
      (q₁.1 = q₂.1 ∨ C7.Adj q₁.1 q₂.1) →
      (∀ j : Fin 3, q₁.2.1 j = q₂.2.1 j ∨ C7.Adj (q₁.2.1 j) (q₂.2.1 j)) →
      q₁.2.2 ≠ q₂.2.2 ∧ ¬ C7.Adj q₁.2.2 q₂.2.2 := by
    intro q₁ hq₁ q₂ hq₂ hne h1 hm
    simp only [S₂, Finset.mem_image] at hq₁ hq₂
    rcases hq₁ with ⟨x, hx, rfl⟩
    rcases hq₂ with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := fun h => hne (congrArg split5 h)
    have hind := Trie7.to_indepSet_of_isIndep polakSchrijver367Trie_isIndep
    have hnotadj : ¬ (strongPow C7 5).Adj x y := hind hx hy hxy
    rcases x with ⟨x0, x1, x2, x3, x4, xu⟩
    rcases y with ⟨y0, y1, y2, y3, y4, yu⟩
    cases xu; cases yu
    by_contra hbad
    have hx0 : x0 = y0 ∨ C7.Adj x0 y0 := by
      by_cases h : x0 = y0
      · exact Or.inl h
      · right; push Not at hbad; exact hbad h
    have hx2 : x2 = y2 ∨ C7.Adj x2 y2 := hm 0
    have hx3 : x3 = y3 ∨ C7.Adj x3 y3 := hm 1
    have hx4 : x4 = y4 ∨ C7.Adj x4 y4 := hm 2
    apply hnotadj
    have hstep_sp : ∀ {n : ℕ} {a b : ZMod 7} {rx ry : StrongPowV (ZMod 7) n},
        (a = b ∨ C7.Adj a b) → (rx = ry ∨ (strongPow C7 n).Adj rx ry) →
        ((a, rx) = (b, ry) ∨ (strongPow C7 (n + 1)).Adj (a, rx) (b, ry)) := by
      intro n a b rx ry ha hr
      exact (eq_or_strongProd_adj (G := C7) (H := strongPow C7 n) (x := (a, rx)) (y := (b, ry))).mpr ⟨ha, hr⟩
    have hcl : ((x0, (x1, (x2, (x3, (x4, ()))))) : StrongPowV (ZMod 7) 5) = (y0, (y1, (y2, (y3, (y4, ()))))) ∨
        (strongPow C7 5).Adj (x0, (x1, (x2, (x3, (x4, ()))))) (y0, (y1, (y2, (y3, (y4, ()))))) :=
      hstep_sp (n := 4) hx0 (hstep_sp (n := 3) h1 (hstep_sp (n := 2) hx2 (hstep_sp (n := 1) hx3 (hstep_sp (n := 0) hx4 (Or.inl rfl)))))
    exact hcl.resolve_left hxy
  have hS₂_slice : ∀ u : ZMod 7, (S₂.filter fun q => q.2.2 = u).card =
      (polakSchrijver367Trie.child u).card := by
    intro u
    rw [← Trie7.toFinset_card]
    refine Finset.card_bij
      (fun q _ => (q.1, q.2.1 0, q.2.1 1, q.2.1 2, ()))
      ?_ ?_ ?_
    · intro q hq
      simp only [S₂, Finset.mem_filter, Finset.mem_image] at hq
      rcases hq with ⟨⟨x, hx, rfl⟩, hqu⟩
      rcases x with ⟨x0, x1, x2, x3, x4, xu⟩
      cases xu
      dsimp [split5] at hqu ⊢
      subst hqu
      rw [Trie7.mem_toFinset] at hx ⊢
      exact (Trie7.mem_succ polakSchrijver367Trie x0 (x1, x2, x3, x4, ())).mp hx
    · intro q₁ hq₁ q₂ hq₂ heq
      simp only [Finset.mem_filter] at hq₁ hq₂
      have h1 : q₁.1 = q₂.1 := (Prod.mk.inj heq).1
      have htail := (Prod.mk.inj heq).2
      have h20 : q₁.2.1 0 = q₂.2.1 0 := (Prod.mk.inj htail).1
      have h21 : q₁.2.1 1 = q₂.2.1 1 := (Prod.mk.inj (Prod.mk.inj htail).2).1
      have h22 : q₁.2.1 2 = q₂.2.1 2 := (Prod.mk.inj (Prod.mk.inj (Prod.mk.inj htail).2).2).1
      have hmid : q₁.2.1 = q₂.2.1 := by
        funext j; fin_cases j <;> assumption
      exact Prod.ext h1 (Prod.ext hmid (hq₁.2.trans hq₂.2.symm))
    · intro r hr
      rcases r with ⟨x1, x2, x3, x4, xu⟩
      cases xu
      refine ⟨split5 (u, x1, x2, x3, x4, ()), ?_, rfl⟩
      simp only [S₂, Finset.mem_filter, Finset.mem_image]
      refine ⟨⟨(u, x1, x2, x3, x4, ()), ?_, rfl⟩, rfl⟩
      rw [Trie7.mem_toFinset] at hr ⊢
      exact (Trie7.mem_succ polakSchrijver367Trie u (x1, x2, x3, x4, ())).mpr hr
  have hsum : (∑ u : ZMod 7, (thm19A3_S1.filter fun p => p.1 = u).card *
      (S₂.filter fun q => q.2.2 = u).card) = 1116 := by
    have huniv : (Finset.univ : Finset (ZMod 7)) = {0, 1, 2, 3, 4, 5, 6} := by decide
    simp_rw [hS₂_slice]
    rw [huniv, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    rcases thm19A3_S1_profile with ⟨ha0, ha1, ha2, ha3, ha4, ha5, ha6⟩
    rcases ps367_slice_cards with ⟨hc0, hc1, hc2, hc3, hc4, hc5, hc6⟩
    change _ * ps367Slice0.card + (_ * ps367Slice1.card + (_ * ps367Slice2.card +
      (_ * ps367Slice3.card + (_ * ps367Slice4.card + (_ * ps367Slice5.card +
      _ * ps367Slice6.card))))) = 1116
    rw [ha0, ha1, ha2, ha3, ha4, ha5, ha6, hc0, hc1, hc2, hc3, hc4, hc5, hc6]
  have hmain := thm19A3_shannonCapacity_ge thm19A3_S1 hS₁_sound S₂ hS₂_sound 0
    (by rw [thm19A3_S1_profile.1]; omega)
    (by rw [hS₂_slice 0]; change 0 < ps367Slice0.card; rw [ps367_slice_cards.1]; omega)
  rw [hsum] at hmain
  simpa using hmain

/-- **Wedge A 23-Slice Upper Bound (`Zero sorry`):**
If `α(H ⊠ C₇²) ≤ 23`, then averaging over the 7 adjacent pairs `{i, i + 1}` along the third
`C₇` coordinate proves `2 * |I| ≤ 7 * 23 = 161`, hence `|I| ≤ 80 < 81 = ⌊√5 ϑ(C₇)³⌋`! -/
theorem c5_c7pow3_23slice_ub {V : Type*} [Fintype V] [DecidableEq V] {H : SimpleGraph V}
    (h23 : ∀ S : Finset (V × (Fin 2 → ZMod 7)),
      (∀ p ∈ S, ∀ q ∈ S, p ≠ q →
        (p.1 = q.1 ∨ H.Adj p.1 q.1) →
        ∃ j : Fin 2, p.2 j ≠ q.2 j ∧ ¬ C7.Adj (p.2 j) (q.2 j)) → S.card ≤ 23)
    (I : Finset (V × (Fin 3 → ZMod 7)))
    (hI : ∀ p ∈ I, ∀ q ∈ I, p ≠ q →
      (p.1 = q.1 ∨ H.Adj p.1 q.1) →
      ∃ j : Fin 3, p.2 j ≠ q.2 j ∧ ¬ C7.Adj (p.2 j) (q.2 j)) :
    I.card ≤ 80 := by
  let sl : ZMod 7 → Finset (V × (Fin 3 → ZMod 7)) := fun a => I.filter fun p => p.2 2 = a
  have hne_succ : ∀ a : ZMod 7, a ≠ a + 1 := by decide
  have hadj_succ : ∀ a : ZMod 7, C7.Adj a (a + 1) := by decide
  have hadj_succ' : ∀ a : ZMod 7, C7.Adj (a + 1) a := by decide
  have hpair : ∀ a : ZMod 7, (sl a).card + (sl (a + 1)).card ≤ 23 := by
    intro a
    have hdisj : Disjoint (sl a) (sl (a + 1)) := by
      rw [Finset.disjoint_left]; intro p h1 h2
      simp only [sl, Finset.mem_filter] at h1 h2
      exact hne_succ a (h1.2.symm.trans h2.2)
    rw [← Finset.card_union_of_disjoint hdisj]
    let proj : V × (Fin 3 → ZMod 7) → V × (Fin 2 → ZMod 7) := fun p => (p.1, ![p.2 0, p.2 1])
    let P := (sl a ∪ sl (a + 1)).image proj
    have h2_close : ∀ p ∈ sl a ∪ sl (a + 1), ∀ q ∈ sl a ∪ sl (a + 1),
        p.2 2 = q.2 2 ∨ C7.Adj (p.2 2) (q.2 2) := by
      intro p hp q hq
      simp only [Finset.mem_union, sl, Finset.mem_filter] at hp hq
      rcases hp with ⟨_, hp2⟩ | ⟨_, hp2⟩ <;> rcases hq with ⟨_, hq2⟩ | ⟨_, hq2⟩
      · exact Or.inl (hp2.trans hq2.symm)
      · exact Or.inr (by rw [hp2, hq2]; exact hadj_succ a)
      · exact Or.inr (by rw [hp2, hq2]; exact hadj_succ' a)
      · exact Or.inl (hp2.trans hq2.symm)
    have hinj : Set.InjOn proj ((sl a ∪ sl (a + 1) : Finset _) : Set _) := by
      intro p hp q hq hproj
      rw [Finset.mem_coe] at hp hq
      by_contra hne
      have hpI : p ∈ I := by simp only [Finset.mem_union, sl, Finset.mem_filter] at hp; tauto
      have hqI : q ∈ I := by simp only [Finset.mem_union, sl, Finset.mem_filter] at hq; tauto
      have hp1 : p.1 = q.1 := (Prod.mk.inj hproj).1
      have hp2 : (![p.2 0, p.2 1] : Fin 2 → ZMod 7) = ![q.2 0, q.2 1] := (Prod.mk.inj hproj).2
      have h0 : p.2 0 = q.2 0 := congrFun hp2 0
      have h1 : p.2 1 = q.2 1 := congrFun hp2 1
      rcases hI p hpI q hqI hne (Or.inl hp1) with ⟨j, hnej, hnadj⟩
      fin_cases j
      · exact hnej h0
      · exact hnej h1
      · rcases h2_close p hp q hq with h | h
        · exact hnej h
        · exact hnadj h
    rw [← Finset.card_image_of_injOn hinj]
    apply h23 P
    intro x hx y hy hxy hH
    simp only [P, Finset.mem_image] at hx hy
    rcases hx with ⟨p, hp, rfl⟩
    rcases hy with ⟨q, hq, rfl⟩
    have hpI : p ∈ I := by simp only [Finset.mem_union, sl, Finset.mem_filter] at hp; tauto
    have hqI : q ∈ I := by simp only [Finset.mem_union, sl, Finset.mem_filter] at hq; tauto
    rcases hI p hpI q hqI (fun h => hxy (congrArg proj h)) hH with ⟨j, hnej, hnadj⟩
    fin_cases j
    · exact ⟨0, hnej, hnadj⟩
    · exact ⟨1, hnej, hnadj⟩
    · exfalso
      rcases h2_close p hp q hq with h | h
      · exact hnej h
      · exact hnadj h
  have hsum_sl : (∑ a : ZMod 7, (sl a).card) = I.card := by
    have hpart : I = Finset.univ.biUnion sl := by
      ext p; simp [sl]
    conv_rhs => rw [hpart]
    rw [Finset.card_biUnion]
    intro a _ b _ hab
    dsimp only [Function.onFun]
    rw [Finset.disjoint_left]; intro p h1 h2
    simp only [sl, Finset.mem_filter] at h1 h2
    exact hab (h1.2.symm.trans h2.2)
  have hsum_shift : (∑ a : ZMod 7, (sl (a + 1)).card) = I.card := by
    rw [← hsum_sl]
    exact Fintype.sum_equiv (Equiv.addRight (1 : ZMod 7)) _ _ fun _ => rfl
  have h2le : 2 * I.card ≤ 7 * 23 := by
    have h := Finset.sum_le_sum (s := (Finset.univ : Finset (ZMod 7))) fun a _ => hpair a
    rw [Finset.sum_add_distrib, hsum_sl, hsum_shift, Finset.sum_const, Finset.card_univ] at h
    have hc : Fintype.card (ZMod 7) = 7 := ZMod.card 7
    rw [hc, smul_eq_mul] at h
    omega
  omega

/-! ## Section 3: Wedge B Certified Non-Conic `COP(α)` Theorems & Exact `7 + ϑ` (`Zero sorry`) -/

/-- `w_s(a, b)` for `C₇`: `1` on diagonal, `s` on edges, `0` otherwise. -/
def c7Kernel (s : ℝ) (a b : ZMod 7) : ℝ :=
  if a = b then 1 else if C7.Adj a b then s else 0

/-- Tensor product kernel `L_s^{(d)}(x, y) = ∏_i w_s(x_i, y_i)`. -/
def c7KernelPow (s : ℝ) (d : ℕ) (x y : Fin d → ZMod 7) : ℝ :=
  ∏ i : Fin d, c7Kernel s (x i) (y i)

private theorem c7Adj_iff_add_sub (x y : ZMod 7) :
    C7.Adj x y ↔ y = x + 1 ∨ y = x - 1 := by
  have h : ∀ a b : ZMod 7, c7CloseBool a b = true ↔ b = a ∨ b = a + 1 ∨ b = a - 1 := by decide
  have hne : ∀ a : ZMod 7, a + 1 ≠ a ∧ a - 1 ≠ a := by decide
  constructor
  · intro hadj
    have hc := (c7CloseBool_iff x y).mpr (Or.inr hadj)
    rcases (h x y).mp hc with rfl | h1 | h2
    · exact absurd rfl hadj.ne
    · exact Or.inl h1
    · exact Or.inr h2
  · intro hy
    have hc := (h x y).mpr (Or.inr hy)
    rcases (c7CloseBool_iff x y).mp hc with rfl | hadj
    · rcases hy with h1 | h2
      · exact absurd h1.symm (hne x).1
      · exact absurd h2.symm (hne x).2
    · exact hadj

private theorem c7Kernel_symm (s : ℝ) (a b : ZMod 7) : c7Kernel s a b = c7Kernel s b a := by
  simp only [c7Kernel]
  by_cases h : a = b
  · subst h; simp
  · have hne : b ≠ a := Ne.symm h
    rw [if_neg h, if_neg hne]
    by_cases ha : C7.Adj a b
    · rw [if_pos ha, if_pos ha.symm]
    · have hna : ¬ C7.Adj b a := fun hb => ha hb.symm
      rw [if_neg ha, if_neg hna]

private theorem c7Kernel_sum_1d (s : ℝ) (f : ZMod 7 → ℝ) (x : ZMod 7) :
    (∑ y : ZMod 7, c7Kernel s x y * f y) = f x + s * (f (x + 1) + f (x - 1)) := by
  have hsub : (∑ y : ZMod 7, c7Kernel s x y * f y) =
      ∑ y ∈ ({x, x + 1, x - 1} : Finset (ZMod 7)), c7Kernel s x y * f y := by
    symm
    apply Finset.sum_subset (Finset.subset_univ _)
    intro y _ hny
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hny
    have hne : x ≠ y := Ne.symm hny.1
    have hna : ¬ C7.Adj x y := fun ha => by
      rcases (c7Adj_iff_add_sub x y).mp ha with h1 | h2
      · exact hny.2.1 h1
      · exact hny.2.2 h2
    rw [c7Kernel, if_neg hne, if_neg hna, zero_mul]
  rw [hsub]
  have hd1 : x ∉ ({x + 1, x - 1} : Finset (ZMod 7)) := by
    have : ∀ a : ZMod 7, a ≠ a + 1 ∧ a ≠ a - 1 := by decide
    simp [(this x).1, (this x).2]
  have hd2 : x + 1 ∉ ({x - 1} : Finset (ZMod 7)) := by
    have : ∀ a : ZMod 7, a + 1 ≠ a - 1 := by decide
    simp [this x]
  rw [Finset.sum_insert hd1, Finset.sum_insert hd2, Finset.sum_singleton]
  have hne1 : x ≠ x + 1 := (by decide : ∀ a : ZMod 7, a ≠ a + 1) x
  have hne2 : x ≠ x - 1 := (by decide : ∀ a : ZMod 7, a ≠ a - 1) x
  have ha1 : C7.Adj x (x + 1) := (c7Adj_iff_add_sub x (x + 1)).mpr (Or.inl rfl)
  have ha2 : C7.Adj x (x - 1) := (c7Adj_iff_add_sub x (x - 1)).mpr (Or.inr rfl)
  rw [c7Kernel, if_pos rfl, c7Kernel, if_neg hne1, if_pos ha1, c7Kernel, if_neg hne2, if_pos ha2]
  ring

/-- **Motzkin–Straus Lower Bound (`Zero sorry`):**
For any finite graph `G` and any `q : V → ℝ` with `q ≥ 0`,
`(∑ x, q x)² ≤ α(G) * ∑ x, ∑ y, (if x = y ∨ G.Adj x y then 1 else 0) * q x * q y`.
Proved by induction on support size (pair-shifting on a non-edge preserves sum & lowers energy). -/
theorem motzkin_straus_weighted {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj]
    (q : V → ℝ) (hq : ∀ x, 0 ≤ q x) :
    (∑ x : V, q x) ^ 2 ≤
      (G.indepNum : ℝ) * ∑ x : V, ∑ y : V, (if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * q x * q y := by
  let E (f : V → ℝ) : ℝ := ∑ x : V, ∑ y : V, (if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * f x * f y
  -- Strong induction on the support cardinality `k = |{x | f x > 0}|`
  have hmain : ∀ k : ℕ, ∀ f : V → ℝ, (∀ x, 0 ≤ f x) →
      (Finset.univ.filter fun x => f x ≠ 0).card ≤ k →
      (∑ x : V, f x) ^ 2 ≤ (G.indepNum : ℝ) * E f := by
    intro k
    induction k with
    | zero =>
      intro f hf hsupp
      have h0 : ∀ x, f x = 0 := by
        intro x
        by_contra hne
        have : x ∈ Finset.univ.filter fun y => f y ≠ 0 := by simp [hne]
        have := Finset.card_pos.mpr ⟨x, this⟩
        omega
      simp [E, h0]
    | succ k ih =>
      intro f hf hsupp
      let S := Finset.univ.filter fun x => f x ≠ 0
      by_cases hind : G.IsIndepSet (S : Set V)
      · -- Support is an independent set: E(f) = ∑_{x ∈ S} f(x)² ≥ (∑ f)² / |S| ≥ (∑ f)² / α(G)!
        have hE_eq : E f = ∑ x ∈ S, f x ^ 2 := by
          simp only [E]
          rw [← Finset.sum_subset (Finset.subset_univ S)]
          · refine Finset.sum_congr rfl fun x hx => ?_
            rw [← Finset.sum_subset (Finset.subset_univ S)]
            · rw [Finset.sum_eq_single x]
              · simp [sq]
              · intro y hy hne
                have hnadj : ¬ G.Adj x y := hind hx hy hne.symm
                simp [hne.symm, hnadj]
              · intro hnx; exact absurd hx hnx
            · intro y _ hny
              simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hny
              simp [hny]
          · intro x _ hnx
            simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hnx
            simp [hnx]
        have hsum_eq : (∑ x : V, f x) = ∑ x ∈ S, f x := by
          symm; apply Finset.sum_subset (Finset.subset_univ S)
          intro x _ hnx
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hnx
          exact hnx
        have hcs : (∑ x ∈ S, f x) ^ 2 ≤ (S.card : ℝ) * ∑ x ∈ S, f x ^ 2 :=
          sq_sum_le_card_mul_sum_sq_aux S f
        have hScard : (S.card : ℝ) ≤ (G.indepNum : ℝ) := Nat.cast_le.mpr hind.card_le_indepNum
        have hE_nn : 0 ≤ ∑ x ∈ S, f x ^ 2 := Finset.sum_nonneg fun x _ => sq_nonneg _
        rw [hsum_eq, hE_eq]
        exact hcs.trans (mul_le_mul_of_nonneg_right hScard hE_nn)
      · -- Support has an edge u ~ v: pair-shift mass along u ↔ v until one hits 0!
        simp only [SimpleGraph.IsIndepSet, Set.Pairwise, Finset.mem_coe] at hind
        push Not at hind
        rcases hind with ⟨u, hu, v, hv, huv, hadj⟩
        let K (x y : V) : ℝ := if x = y ∨ G.Adj x y then 1 else 0
        have hK_sym : ∀ x y, K x y = K y x := fun x y => by
          simp only [K]; by_cases h : x = y ∨ G.Adj x y
          · rcases h with rfl | ha
            · simp
            · simp [ha, ha.symm]
          · push Not at h
            have : ¬ (y = x ∨ G.Adj y x) := by rintro (rfl | ha); exact h.1 rfl; exact h.2 ha.symm
            simp [h.1, h.2, this]
        have hK_uv : K u v = 1 := by simp [K, hadj]
        have hK_uu : K u u = 1 := by simp [K]
        have hK_vv : K v v = 1 := by simp [K]
        -- E(f + t(e_u - e_v)) = E(f) + 2t ((Kf)_u - (Kf)_v) because K_{uu} + K_{vv} - 2 K_{uv} = 0!
        let Kf (z : V) : ℝ := ∑ y : V, K z y * f y
        have hshift_E : ∀ t : ℝ, E (fun x => f x + (if x = u then t else 0) - (if x = v then t else 0)) =
            E f + 2 * t * (Kf u - Kf v) := by
          intro t
          let δ (x : V) : ℝ := (if x = u then t else 0) - (if x = v then t else 0)
          have hlin : E (fun x => f x + δ x) = E f + 2 * (∑ x, δ x * Kf x) + E δ := by
            simp only [E, Kf]
            have h1 : ∀ x y : V, K x y * (f x + δ x) * (f y + δ y) =
                K x y * f x * f y + δ x * (K x y * f y) + δ y * (K y x * f x) + K x y * δ x * δ y := by
              intro x y; rw [hK_sym y x]; ring
            simp_rw [K] at h1 ⊢
            simp_rw [h1, Finset.sum_add_distrib]
            have hcross : (∑ x : V, ∑ y : V, δ y * ((if y = x ∨ G.Adj y x then (1 : ℝ) else 0) * f x)) =
                ∑ x : V, ∑ y : V, δ x * ((if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * f y) := by
              rw [Finset.sum_comm]
            have hfac : ∀ x : V, (∑ y : V, δ x * ((if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * f y)) =
                δ x * ∑ y : V, (if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * f y := fun x =>
              (Finset.mul_sum _ _ _).symm
            rw [hcross]
            simp_rw [hfac]
            ring
          have hδK : ∑ x : V, δ x * Kf x = t * (Kf u - Kf v) := by
            simp only [δ, sub_mul, ite_mul, zero_mul, Finset.sum_sub_distrib,
              Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
            ring
          have hEδ : E δ = 0 := by
            simp only [E]
            have hinner : ∀ x : V, (∑ y : V, K x y * δ x * δ y) = δ x * t * (K x u - K x v) := by
              intro x
              have hterm : ∀ y : V, K x y * δ x * δ y =
                  (if y = u then K x y * δ x * t else 0) - (if y = v then K x y * δ x * t else 0) := by
                intro y; dsimp [δ]; split_ifs <;> ring
              simp_rw [hterm]
              simp only [Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
              ring
            have hE_eq' : (∑ x : V, ∑ y : V, (if x = y ∨ G.Adj x y then (1 : ℝ) else 0) * δ x * δ y) =
                ∑ x : V, δ x * t * (K x u - K x v) :=
              Finset.sum_congr rfl fun x _ => hinner x
            rw [hE_eq']
            have houter : ∀ x : V, δ x * t * (K x u - K x v) =
                (if x = u then t * t * (K x u - K x v) else 0) -
                (if x = v then t * t * (K x u - K x v) else 0) := by
              intro x; dsimp [δ]; split_ifs <;> ring
            simp_rw [houter]
            simp only [Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
            rw [hK_uu, hK_uv, hK_sym v u, hK_uv, hK_vv]; ring
          have hfeq : (fun x => f x + (if x = u then t else 0) - (if x = v then t else 0)) =
              (fun x => f x + δ x) := by funext x; dsimp [δ]; ring
          rw [hfeq, hlin, hδK, hEδ]; ring
        have hshift_sum : ∀ t : ℝ,
            (∑ x : V, (f x + (if x = u then t else 0) - (if x = v then t else 0))) = ∑ x : V, f x := by
          intro t
          simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_ite_eq',
            Finset.mem_univ, ↓reduceIte]
          ring
        -- Choose direction that does NOT increase E: if Kf u ≤ Kf v take t = f v (zeros v); else t = -f u (zeros u)!
        by_cases hle : Kf u ≤ Kf v
        · let g : V → ℝ := fun x => f x + (if x = u then f v else 0) - (if x = v then f v else 0)
          have hg_nn : ∀ x, 0 ≤ g x := fun x => by
            dsimp [g]
            by_cases hxu : x = u
            · subst hxu; simp [huv, add_nonneg (hf x) (hf v)]
            · by_cases hxv : x = v
              · subst hxv; simp [hxu]
              · simp [hxu, hxv, hf x]
          have hg_supp : (Finset.univ.filter fun x => g x ≠ 0).card ≤ k := by
            have hsub : (Finset.univ.filter fun x => g x ≠ 0) ⊆ S.erase v := by
              intro x hx
              simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx
              rw [Finset.mem_erase]
              refine ⟨?_, ?_⟩
              · rintro rfl; apply hx; simp [g, huv.symm]
              · simp only [S, Finset.mem_filter, Finset.mem_univ, true_and]
                by_cases hxu : x = u
                · subst hxu; simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at hu; exact hu
                · intro hfx0; apply hx
                  by_cases hxv : x = v
                  · subst hxv; simp [g, hxu]
                  · simp [g, hxu, hxv, hfx0]
            have hvS : v ∈ S := hv
            have hposS : 0 < S.card := Finset.card_pos.mpr ⟨v, hvS⟩
            have hlt : (S.erase v).card = S.card - 1 := Finset.card_erase_of_mem hvS
            have hSc : S.card ≤ k + 1 := hsupp
            have := Finset.card_le_card hsub
            omega
          have hEg : E g ≤ E f := by
            rw [hshift_E (f v)]
            nlinarith [hf v]
          have hih := ih g hg_nn hg_supp
          rw [hshift_sum (f v)] at hih
          exact hih.trans (mul_le_mul_of_nonneg_left hEg (Nat.cast_nonneg _))
        · push Not at hle
          let g : V → ℝ := fun x => f x + (if x = u then -f u else 0) - (if x = v then -f u else 0)
          have hg_nn : ∀ x, 0 ≤ g x := fun x => by
            dsimp [g]
            by_cases hxu : x = u
            · subst hxu; simp [huv]
            · by_cases hxv : x = v
              · subst hxv; simp [hxu]; linarith [hf x, hf u]
              · simp [hxu, hxv, hf x]
          have hg_supp : (Finset.univ.filter fun x => g x ≠ 0).card ≤ k := by
            have hsub : (Finset.univ.filter fun x => g x ≠ 0) ⊆ S.erase u := by
              intro x hx
              simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx
              rw [Finset.mem_erase]
              refine ⟨?_, ?_⟩
              · rintro rfl; apply hx; simp [g, huv]
              · simp only [S, Finset.mem_filter, Finset.mem_univ, true_and]
                by_cases hxv : x = v
                · subst hxv; simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at hv; exact hv
                · intro hfx0; apply hx
                  by_cases hxu : x = u
                  · subst hxu; simp [g, huv]
                  · simp [g, hxu, hxv, hfx0]
            have hposS : 0 < S.card := Finset.card_pos.mpr ⟨u, hu⟩
            have hlt : (S.erase u).card = S.card - 1 := Finset.card_erase_of_mem hu
            have hSc : S.card ≤ k + 1 := hsupp
            have := Finset.card_le_card hsub
            omega
          have hEg : E g ≤ E f := by
            rw [hshift_E (-f u)]
            nlinarith [hf u]
          have hih := ih g hg_nn hg_supp
          rw [hshift_sum (-f u)] at hih
          exact hih.trans (mul_le_mul_of_nonneg_left hEg (Nat.cast_nonneg _))
  exact hmain (Fintype.card V) q hq (Finset.card_le_univ _)

/-- Helper: `α(C₇^k) ≤ Θ(C₇)^k` for ALL `k : ℕ` (including `k = 0`) (`Zero sorry`). -/
private theorem c7_indepNum_le_shannonPow (k : ℕ) :
    ((strongPowPi C7 k).indepNum : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ^ k := by
  by_cases hk : k = 0
  · subst hk
    rw [pow_zero]
    have h1 : (strongPowPi C7 0).indepNum ≤ 1 := by
      have hcard : Fintype.card (Fin 0 → ZMod 7) = 1 := by simp
      calc
        (strongPowPi C7 0).indepNum ≤ Fintype.card (Fin 0 → ZMod 7) := indepNum_le_card _
        _ = 1 := hcard
    exact_mod_cast h1
  · have hk_pos : 0 < k := Nat.pos_of_ne_zero hk
    have hk_rpos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr hk_pos
    have hmem : ((strongPowPi (SimpleGraph.cycleGraph 7) k).indepNum : ℝ) ^ (1 / (k : ℝ)) ≤
        shannonCapacity (SimpleGraph.cycleGraph 7) := by
      rw [← strongPow_indepNum_eq_pi]
      exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨k, hk_pos, rfl⟩
    have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hk_rpos.le
    rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hk_rpos.ne',
        Real.rpow_one, Real.rpow_natCast] at hpow
    rwa [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi] at hpow

/-- **Wedge B Theorem B1 (Rigorous Non-Conic Erasure Sandwich — `Zero sorry`):**
Expanding `w_α = α (I + A_{C₇}) + (1 - α) I` over all subsets `T ⊆ Fin d`, applying
Motzkin–Straus on each `T`-slice, Cauchy–Schwarz across `Tᶜ`, and Fekete `α(C₇^k) ≤ Θ(C₇)^k`
proves `((1 - α) / 7 + α / Θ(C₇))^d ≤ pᵀ L_α^{(d)} p` for every `p ∈ Δ(ZMod 7^d)`! -/
theorem thmB1_erasure_sandwich (d : ℕ) (α : ℝ) (hα0 : 0 ≤ α) (hα1 : α ≤ 1)
    (p : (Fin d → ZMod 7) → ℝ) (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : (∑ x, p x) = 1) :
    ((1 - α) / 7 + α / shannonCapacity (SimpleGraph.cycleGraph 7)) ^ d ≤
      ∑ x, ∑ y, c7KernelPow α d x y * p x * p y := by
  set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
  have hΘ_pos : 0 < Θ := lt_of_lt_of_le (by norm_num : (0 : ℝ) < 325786596 / 100000000) c7_lower_polak_schrijver
  have hkern_split : ∀ a b : ZMod 7,
      c7Kernel α a b = α * (if a = b ∨ C7.Adj a b then 1 else 0) + (1 - α) * (if a = b then 1 else 0) := by
    intro a b
    simp only [c7Kernel]
    by_cases h1 : a = b
    · rw [if_pos h1, if_pos (Or.inl h1), if_pos h1]; ring
    · by_cases h2 : C7.Adj a b
      · rw [if_neg h1, if_pos h2, if_pos (Or.inr h2), if_neg h1]; ring
      · rw [if_neg h1, if_neg h2, if_neg (by tauto), if_neg h1]; ring
  have hcard_compl : ∀ T : Finset (Fin d), (Finset.univ \ T).card = d - T.card := fun T => by
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ T), Finset.card_univ, Fintype.card_fin]
  have hexpand : ∀ x y : Fin d → ZMod 7,
      c7KernelPow α d x y =
        ∑ T : Finset (Fin d),
          α ^ T.card * (1 - α) ^ (d - T.card) *
            ((if ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0) *
             (if ∀ i ∉ T, x i = y i then (1 : ℝ) else 0)) := by
    intro x y
    simp only [c7KernelPow, hkern_split, Finset.prod_add]
    refine Finset.sum_congr rfl fun T _ => ?_
    have hcard_c : (Finset.univ \ T).card = d - T.card := hcard_compl T
    have hprod1 : (∏ i ∈ T, α * (if x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0)) =
        α ^ T.card * (if ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0) := by
      rw [Finset.prod_mul_distrib, Finset.prod_const]
      congr 1
      by_cases hall : ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i)
      · rw [if_pos hall]; exact Finset.prod_eq_one fun i hi => if_pos (hall i hi)
      · rw [if_neg hall]; push Not at hall; rcases hall with ⟨i, hi, hne, hna⟩
        exact Finset.prod_eq_zero hi (if_neg (by tauto))
    have hprod2 : (∏ i ∈ Finset.univ \ T, (1 - α) * (if x i = y i then (1 : ℝ) else 0)) =
        (1 - α) ^ (d - T.card) * (if ∀ i ∉ T, x i = y i then (1 : ℝ) else 0) := by
      rw [Finset.prod_mul_distrib, Finset.prod_const, hcard_c]
      congr 1
      by_cases hall : ∀ i ∉ T, x i = y i
      · rw [if_pos hall]
        exact Finset.prod_eq_one fun i hi => if_pos (hall i (Finset.mem_sdiff.mp hi).2)
      · rw [if_neg hall]; push Not at hall; rcases hall with ⟨i, hi, hne⟩
        exact Finset.prod_eq_zero (Finset.mem_sdiff.mpr ⟨Finset.mem_univ i, hi⟩) (if_neg hne)
    rw [hprod1, hprod2]; ring
  -- Slice lower bound for each T : Finset (Fin d)
  have hslice_lb : ∀ T : Finset (Fin d),
      (1 : ℝ) / (7 ^ (d - T.card) * Θ ^ T.card) ≤
        ∑ x : Fin d → ZMod 7, ∑ y : Fin d → ZMod 7,
          ((if ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0) *
           (if ∀ i ∉ T, x i = y i then (1 : ℝ) else 0)) * p x * p y := by
    intro T
    let eT : {i : Fin d // i ∈ T} ≃ Fin T.card := T.equivFin
    let eSplit : (Fin d → ZMod 7) ≃ ({i : Fin d // i ∉ T} → ZMod 7) × (Fin T.card → ZMod 7) :=
      { toFun := fun x => (fun i => x i.1, fun k => x (eT.symm k).1)
        invFun := fun zw i => if h : i ∈ T then zw.2 (eT ⟨i, h⟩) else zw.1 ⟨i, h⟩
        left_inv := fun x => by funext i; by_cases h : i ∈ T <;> simp [h]
        right_inv := fun zw => by
          apply Prod.ext
          · funext i; simp [i.2]
          · funext k; simp [(eT.symm k).2] }
    have hsum_eq :
        (∑ x : Fin d → ZMod 7, ∑ y : Fin d → ZMod 7,
          ((if ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0) *
           (if ∀ i ∉ T, x i = y i then (1 : ℝ) else 0)) * p x * p y) =
        ∑ z : {i : Fin d // i ∉ T} → ZMod 7,
          ∑ w₁ : Fin T.card → ZMod 7, ∑ w₂ : Fin T.card → ZMod 7,
            (if w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂ then (1 : ℝ) else 0) *
              p (eSplit.symm (z, w₁)) * p (eSplit.symm (z, w₂)) := by
      rw [← Fintype.sum_equiv eSplit.symm _ _ fun _ => rfl]
      simp_rw [← Fintype.sum_equiv eSplit.symm _ _ fun _ => rfl]
      rw [Fintype.sum_prod_type]
      simp_rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun z₁ _ => ?_
      rw [Finset.sum_comm]
      rw [Finset.sum_eq_single z₁]
      · refine Finset.sum_congr rfl fun w₁ _ => Finset.sum_congr rfl fun w₂ _ => ?_
        have hnotT : ∀ i ∉ T, eSplit.symm (z₁, w₁) i = eSplit.symm (z₁, w₂) i := by
          intro i hi; simp [eSplit, hi]
        have hiff : (∀ i ∈ T, eSplit.symm (z₁, w₁) i = eSplit.symm (z₁, w₂) i ∨
              C7.Adj (eSplit.symm (z₁, w₁) i) (eSplit.symm (z₁, w₂) i)) ↔
            (w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂) := by
          rw [strongPowPi_adj]
          constructor
          · intro hall
            by_cases heq : w₁ = w₂
            · exact Or.inl heq
            · right; refine ⟨heq, fun k => ?_⟩
              have h := hall (eT.symm k).1 (eT.symm k).2
              simpa [eSplit, (eT.symm k).2] using h
          · intro h i hi
            change (if h' : i ∈ T then w₁ (eT ⟨i, h'⟩) else z₁ ⟨i, h'⟩) =
                (if h' : i ∈ T then w₂ (eT ⟨i, h'⟩) else z₁ ⟨i, h'⟩) ∨
              C7.Adj (if h' : i ∈ T then w₁ (eT ⟨i, h'⟩) else z₁ ⟨i, h'⟩)
                (if h' : i ∈ T then w₂ (eT ⟨i, h'⟩) else z₁ ⟨i, h'⟩)
            rw [dif_pos hi, dif_pos hi]
            rcases h with rfl | ⟨_, hall⟩
            · exact Or.inl rfl
            · exact hall (eT ⟨i, hi⟩)
        rw [if_pos hnotT, mul_one]
        by_cases hc : w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂
        · rw [if_pos (hiff.mpr hc), if_pos hc]
        · rw [if_neg (fun h => hc (hiff.mp h)), if_neg hc]
      · intro z₂ _ hne
        refine Finset.sum_eq_zero fun w₁ _ => Finset.sum_eq_zero fun w₂ _ => ?_
        have hnot : ¬ (∀ i ∉ T, eSplit.symm (z₁, w₁) i = eSplit.symm (z₂, w₂) i) := by
          intro hall; apply hne.symm; funext i
          simpa [eSplit, i.2] using hall i.1 i.2
        rw [if_neg hnot]; ring
      · intro h; exact absurd (Finset.mem_univ z₁) h
    rw [hsum_eq]
    let mass (z : {i : Fin d // i ∉ T} → ZMod 7) : ℝ := ∑ w : Fin T.card → ZMod 7, p (eSplit.symm (z, w))
    have hmass_sum : (∑ z, mass z) = 1 := by
      rw [← hp_sum, ← Fintype.sum_equiv eSplit.symm _ _ fun _ => rfl, Fintype.sum_prod_type]
    have hcard_z : Fintype.card ({i : Fin d // i ∉ T} → ZMod 7) = 7 ^ (d - T.card) := by
      rw [Fintype.card_fun, ZMod.card, Fintype.card_subtype_compl, Fintype.card_fin, Fintype.card_coe]
    have hcs : (1 : ℝ) ≤ (7 ^ (d - T.card) : ℝ) * ∑ z, mass z ^ 2 := by
      have h := sq_sum_le_card_mul_sum_sq_aux Finset.univ mass
      rw [hmass_sum, one_pow, Finset.card_univ, hcard_z] at h
      exact_mod_cast h
    have hms_all : ∀ z, mass z ^ 2 ≤ Θ ^ T.card *
        ∑ w₁, ∑ w₂, (if w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂ then (1 : ℝ) else 0) *
          p (eSplit.symm (z, w₁)) * p (eSplit.symm (z, w₂)) := by
      intro z
      have hms := motzkin_straus_weighted (strongPowPi C7 T.card)
        (fun w => p (eSplit.symm (z, w))) (fun w => hp_nn _)
      have hE_nn : 0 ≤ ∑ w₁ : Fin T.card → ZMod 7, ∑ w₂ : Fin T.card → ZMod 7,
          (if w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂ then (1 : ℝ) else 0) *
            p (eSplit.symm (z, w₁)) * p (eSplit.symm (z, w₂)) :=
        Finset.sum_nonneg fun w₁ _ => Finset.sum_nonneg fun w₂ _ =>
          mul_nonneg (mul_nonneg (by split_ifs <;> norm_num) (hp_nn _)) (hp_nn _)
      exact hms.trans (mul_le_mul_of_nonneg_right (c7_indepNum_le_shannonPow T.card) hE_nn)
    have hden_pos : (0 : ℝ) < 7 ^ (d - T.card) * Θ ^ T.card := by positivity
    rw [div_le_iff₀ hden_pos, mul_comm]
    calc
      (1 : ℝ) ≤ 7 ^ (d - T.card) * ∑ z, mass z ^ 2 := hcs
      _ ≤ 7 ^ (d - T.card) * ∑ z, Θ ^ T.card *
            ∑ w₁, ∑ w₂, (if w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂ then (1 : ℝ) else 0) *
              p (eSplit.symm (z, w₁)) * p (eSplit.symm (z, w₂)) :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun z _ => hms_all z) (by positivity)
      _ = (7 ^ (d - T.card) * Θ ^ T.card) *
            ∑ z, ∑ w₁, ∑ w₂, (if w₁ = w₂ ∨ (strongPowPi C7 T.card).Adj w₁ w₂ then (1 : ℝ) else 0) *
              p (eSplit.symm (z, w₁)) * p (eSplit.symm (z, w₂)) := by
        rw [← Finset.mul_sum]; ring
  -- Combine all T-slices and apply binomial theorem via Finset.prod_add
  have hbinom : ((1 - α) / 7 + α / Θ) ^ d =
      ∑ T : Finset (Fin d), α ^ T.card * (1 - α) ^ (d - T.card) * (1 / (7 ^ (d - T.card) * Θ ^ T.card)) := by
    rw [add_comm, show (α / Θ + (1 - α) / 7) ^ d = ∏ _i : Fin d, (α / Θ + (1 - α) / 7) by simp]
    rw [Finset.prod_add]
    refine Finset.sum_congr rfl fun T _ => ?_
    have hcard_c : (Finset.univ \ T).card = d - T.card := hcard_compl T
    rw [Finset.prod_const, Finset.prod_const, hcard_c, div_pow, div_pow]
    ring
  rw [hbinom]
  calc
    ∑ T : Finset (Fin d), α ^ T.card * (1 - α) ^ (d - T.card) * (1 / (7 ^ (d - T.card) * Θ ^ T.card))
        ≤ ∑ T : Finset (Fin d), α ^ T.card * (1 - α) ^ (d - T.card) *
            ∑ x, ∑ y, ((if ∀ i ∈ T, x i = y i ∨ C7.Adj (x i) (y i) then (1 : ℝ) else 0) *
              (if ∀ i ∉ T, x i = y i then (1 : ℝ) else 0)) * p x * p y :=
      Finset.sum_le_sum fun T _ =>
        mul_le_mul_of_nonneg_left (hslice_lb T) (mul_nonneg (pow_nonneg hα0 _) (pow_nonneg (by linarith) _))
    _ = ∑ x, ∑ y, c7KernelPow α d x y * p x * p y := by
      simp_rw [hexpand, Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun x _ => ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun y _ => ?_
      refine Finset.sum_congr rfl fun T _ => by ring

/-- **Wedge B Proposition B3 (Zero-Catalysis Ceiling for Perfect Graphs — `Zero sorry`):**
For ANY entrywise nonnegative matrix `A` on `I`, ANY graph `H` on `J` covered by `c` cliques
`Q : Fin c → Finset J` (`⋃_r Q r = univ`), and ANY probability vector `p ∈ Δ(I × J)`,
if `m_A ≤ qᵀ A q` for all `q ∈ Δ(I)`, then `m_A / c ≤ pᵀ (A ⊗ (I + A_H)) p`! -/
theorem propB3_perfect_no_catalysis {I J : Type*} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]
    (A : I → I → ℝ) (hA_nn : ∀ i₁ i₂, 0 ≤ A i₁ i₂)
    (m_A : ℝ) (hm_A : ∀ q : I → ℝ, (∀ i, 0 ≤ q i) →
      m_A * (∑ i, q i) ^ 2 ≤ ∑ i₁, ∑ i₂, A i₁ i₂ * q i₁ * q i₂)
    (H : SimpleGraph J) [DecidableRel H.Adj]
    (c : ℕ) (hc : 0 < c) (Q : Fin c → Finset J)
    (hQ_clq : ∀ r, H.IsClique (Q r : Set J))
    (hQ_disj : Pairwise fun r₁ r₂ => Disjoint (Q r₁) (Q r₂))
    (hQ_cov : ∀ j : J, ∃ r : Fin c, j ∈ Q r)
    (p : I × J → ℝ) (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : (∑ x, p x) = 1) :
    m_A / (c : ℝ) ≤
      ∑ x : I × J, ∑ y : I × J,
        (A x.1 y.1 * (if x.2 = y.2 ∨ H.Adj x.2 y.2 then (1 : ℝ) else 0)) * p x * p y := by
  let q_clq (r : Fin c) (i : I) : ℝ := ∑ j ∈ Q r, p (i, j)
  let mass (r : Fin c) : ℝ := ∑ i : I, q_clq r i
  have hsum_mass : (∑ r : Fin c, mass r) = 1 := by
    rw [← hp_sum, Fintype.sum_prod_type]
    simp only [mass, q_clq]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_biUnion (fun r₁ _ r₂ _ hne => hQ_disj hne)]
    have hun : Finset.univ.biUnion Q = Finset.univ := by
      ext j; simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, iff_true]; exact hQ_cov j
    rw [hun]
  have hblock : ∀ r : Fin c,
      m_A * mass r ^ 2 ≤
        ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, ∑ i₁ : I, ∑ i₂ : I, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) := by
    intro r
    have hq_nn : ∀ i, 0 ≤ q_clq r i := fun i => Finset.sum_nonneg fun j _ => hp_nn (i, j)
    have h1 := hm_A (q_clq r) hq_nn
    refine h1.trans (le_of_eq ?_)
    have hstep1 : (∑ i₁ : I, ∑ i₂ : I, A i₁ i₂ * q_clq r i₁ * q_clq r i₂) =
        ∑ i₁ : I, ∑ i₂ : I, ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) := by
      refine Finset.sum_congr rfl fun i₁ _ => Finset.sum_congr rfl fun i₂ _ => ?_
      simp only [q_clq, Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
    rw [hstep1]
    calc
      ∑ i₁ : I, ∑ i₂ : I, ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂)
          = ∑ i₁ : I, ∑ j₁ ∈ Q r, ∑ i₂ : I, ∑ j₂ ∈ Q r, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) := by
            refine Finset.sum_congr rfl fun i₁ _ => Finset.sum_comm
      _ = ∑ j₁ ∈ Q r, ∑ i₁ : I, ∑ i₂ : I, ∑ j₂ ∈ Q r, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) :=
            Finset.sum_comm
      _ = ∑ j₁ ∈ Q r, ∑ i₁ : I, ∑ j₂ ∈ Q r, ∑ i₂ : I, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) := by
            refine Finset.sum_congr rfl fun j₁ _ => Finset.sum_congr rfl fun i₁ _ => Finset.sum_comm
      _ = ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, ∑ i₁ : I, ∑ i₂ : I, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂) := by
            refine Finset.sum_congr rfl fun j₁ _ => Finset.sum_comm
  have hge_clqs : (∑ r : Fin c, m_A * mass r ^ 2) ≤
      ∑ x : I × J, ∑ y : I × J,
        (A x.1 y.1 * (if x.2 = y.2 ∨ H.Adj x.2 y.2 then (1 : ℝ) else 0)) * p x * p y := by
    refine (Finset.sum_le_sum fun r _ => hblock r).trans ?_
    have hpart : ∀ f : J → J → ℝ, (∀ j₁ j₂, 0 ≤ f j₁ j₂) →
        (∑ r : Fin c, ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, f j₁ j₂) ≤
          ∑ j₁ : J, ∑ j₂ : J, (if j₁ = j₂ ∨ H.Adj j₁ j₂ then (1 : ℝ) else 0) * f j₁ j₂ := by
      intro f hf
      have hcov_sum : (∑ r : Fin c, ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, f j₁ j₂) =
          ∑ j₁ : J, ∑ j₂ : J, (if ∃ r, j₁ ∈ Q r ∧ j₂ ∈ Q r then (1 : ℝ) else 0) * f j₁ j₂ := by
        calc
          ∑ r : Fin c, ∑ j₁ ∈ Q r, ∑ j₂ ∈ Q r, f j₁ j₂
              = ∑ r : Fin c, ∑ j₁ : J, ∑ j₂ : J, (if j₁ ∈ Q r ∧ j₂ ∈ Q r then f j₁ j₂ else 0) := by
                refine Finset.sum_congr rfl fun r _ => ?_
                rw [← Finset.sum_subset (Finset.subset_univ (Q r))]
                · refine Finset.sum_congr rfl fun j₁ hj₁ => ?_
                  rw [← Finset.sum_subset (Finset.subset_univ (Q r))]
                  · refine Finset.sum_congr rfl fun j₂ hj₂ => by simp [hj₁, hj₂]
                  · intro j₂ _ hnj₂; simp [hnj₂]
                · intro j₁ _ hnj₁; simp [hnj₁]
          _ = ∑ j₁ : J, ∑ j₂ : J, ∑ r : Fin c, (if j₁ ∈ Q r ∧ j₂ ∈ Q r then f j₁ j₂ else 0) := by
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun j₁ _ => Finset.sum_comm
          _ = ∑ j₁ : J, ∑ j₂ : J, (if ∃ r, j₁ ∈ Q r ∧ j₂ ∈ Q r then (1 : ℝ) else 0) * f j₁ j₂ := by
                refine Finset.sum_congr rfl fun j₁ _ => Finset.sum_congr rfl fun j₂ _ => ?_
                by_cases hex : ∃ r, j₁ ∈ Q r ∧ j₂ ∈ Q r
                · rcases hex with ⟨r₀, hr₀⟩
                  rw [if_pos ⟨r₀, hr₀⟩, one_mul, Finset.sum_eq_single r₀]
                  · exact if_pos hr₀
                  · intro r _ hne
                    have hnot : ¬ (j₁ ∈ Q r ∧ j₂ ∈ Q r) := fun h =>
                      Finset.disjoint_left.mp (hQ_disj hne) h.1 hr₀.1
                    exact if_neg hnot
                  · intro h; exact absurd (Finset.mem_univ r₀) h
                · rw [if_neg hex, zero_mul]
                  refine Finset.sum_eq_zero fun r _ => if_neg fun h => hex ⟨r, h⟩
      rw [hcov_sum]
      refine Finset.sum_le_sum fun j₁ _ => Finset.sum_le_sum fun j₂ _ => ?_
      refine mul_le_mul_of_nonneg_right ?_ (hf j₁ j₂)
      by_cases hex : ∃ r, j₁ ∈ Q r ∧ j₂ ∈ Q r
      · rcases hex with ⟨r, h1, h2⟩
        have hclq : j₁ = j₂ ∨ H.Adj j₁ j₂ := by
          by_cases h : j₁ = j₂
          · exact Or.inl h
          · exact Or.inr (hQ_clq r h1 h2 h)
        rw [if_pos ⟨r, h1, h2⟩, if_pos hclq]
      · rw [if_neg hex]; split_ifs <;> norm_num
    let F (j₁ j₂ : J) : ℝ := ∑ i₁ : I, ∑ i₂ : I, A i₁ i₂ * p (i₁, j₁) * p (i₂, j₂)
    have hF_nn : ∀ j₁ j₂, 0 ≤ F j₁ j₂ := fun j₁ j₂ =>
      Finset.sum_nonneg fun i₁ _ => Finset.sum_nonneg fun i₂ _ =>
        mul_nonneg (mul_nonneg (hA_nn i₁ i₂) (hp_nn (i₁, j₁))) (hp_nn (i₂, j₂))
    refine (hpart F hF_nn).trans (le_of_eq ?_)
    have hrhs_rw : (∑ x : I × J, ∑ y : I × J,
        (A x.1 y.1 * (if x.2 = y.2 ∨ H.Adj x.2 y.2 then (1 : ℝ) else 0)) * p x * p y) =
        ∑ j₁ : J, ∑ j₂ : J, ∑ i₁ : I, ∑ i₂ : I,
          (A i₁ i₂ * (if j₁ = j₂ ∨ H.Adj j₁ j₂ then (1 : ℝ) else 0)) * p (i₁, j₁) * p (i₂, j₂) := by
      rw [Fintype.sum_prod_type_right]
      refine Finset.sum_congr rfl fun j₁ _ => ?_
      trans ∑ i₁ : I, ∑ j₂ : J, ∑ i₂ : I,
          (A i₁ i₂ * (if j₁ = j₂ ∨ H.Adj j₁ j₂ then (1 : ℝ) else 0)) * p (i₁, j₁) * p (i₂, j₂)
      · refine Finset.sum_congr rfl fun i₁ _ => Fintype.sum_prod_type_right _
      · exact Finset.sum_comm
    rw [hrhs_rw]
    refine Finset.sum_congr rfl fun j₁ _ => Finset.sum_congr rfl fun j₂ _ => ?_
    simp only [F, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i₁ _ => Finset.sum_congr rfl fun i₂ _ => by ring
  have hcs : (1 : ℝ) ≤ (c : ℝ) * ∑ r : Fin c, mass r ^ 2 := by
    have h := sq_sum_le_card_mul_sum_sq_aux (Finset.univ : Finset (Fin c)) mass
    rw [hsum_mass, one_pow, Finset.card_univ, Fintype.card_fin] at h
    exact h
  have hc_pos : (0 : ℝ) < (c : ℝ) := Nat.cast_pos.mpr hc
  by_cases hmA : 0 ≤ m_A
  · have hstep : m_A / (c : ℝ) ≤ ∑ r : Fin c, m_A * mass r ^ 2 := by
      rw [← Finset.mul_sum, div_le_iff₀ hc_pos]
      have h := mul_le_mul_of_nonneg_left hcs hmA
      linarith
    exact hstep.trans hge_clqs
  · push Not at hmA
    have hneg : m_A / (c : ℝ) ≤ 0 := div_nonpos_of_nonpos_of_nonneg hmA.le hc_pos.le
    have hrhs_nn : 0 ≤ ∑ x : I × J, ∑ y : I × J,
        (A x.1 y.1 * (if x.2 = y.2 ∨ H.Adj x.2 y.2 then (1 : ℝ) else 0)) * p x * p y :=
      Finset.sum_nonneg fun x _ => Finset.sum_nonneg fun y _ =>
        mul_nonneg (mul_nonneg (mul_nonneg (hA_nn x.1 y.1) (by split_ifs <;> norm_num)) (hp_nn x)) (hp_nn y)
    exact hneg.trans hrhs_nn

/-- **Verifier + Wedge B Exact `7 + ϑ(C₇)` PSD-Critical Catalysis Proof (`Zero sorry`):**
Putting the hole-punched Lovász vector `v(x) = (1 - cos(6π(x-5)/7))/7` (`v(5) = 0`, `w_{u₁} v = ϑ⁻¹ 1`)
split across clique `{0, 1}` (`{0, 6}` on `y=0`, `{1, 2, 3, 4}` on `y=1`) plus the disjoint 7-IS
`I₇ = {(0,5),(1,3),(2,6),(3,4),(4,6),(5,4),(6,2)}` proves `∃ q ∈ Δ(ZMod 7 × ZMod 7)` with
`qᵀ (w_{u₁} ⊗ w₁) q = 1 / (7 + ϑ(C₇))` (`< 1 / (3 ϑ(C₇))`)! -/
theorem psd_critical_catalysis_c7_exact_7_plus_theta :
    let u₁ : ℝ := 1 / (2 * Real.cos (Real.pi / 7))
    ∃ q : ZMod 7 × ZMod 7 → ℝ,
      (∀ z, 0 ≤ q z) ∧ (∑ z, q z) = 1 ∧
      (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * q z₁ * q z₂) =
        1 / (7 + lovaszThetaC7) := by
  intro u₁
  have hcos_pos : 0 < Real.cos (Real.pi / 7) :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hΘ_eq : lovaszThetaC7 = 7 / (1 + 2 * u₁) := by
    have h1 : 1 + 2 * u₁ = (1 + Real.cos (Real.pi / 7)) / Real.cos (Real.pi / 7) := by
      dsimp [u₁]; field_simp [hcos_pos.ne']; ring
    rw [lovaszThetaC7, h1]
    have h1c : (0 : ℝ) < 1 + Real.cos (Real.pi / 7) := by linarith
    field_simp [hcos_pos.ne', h1c.ne']
  have hΘ_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hden_pos : 0 < 7 + lovaszThetaC7 := by linarith
  -- Hole-punched Lovász probability vector v(x) = (1 - cos(6π(x-5)/7))/7
  let v : ZMod 7 → ℝ := fun x => (1 - Real.cos (6 * Real.pi * ((x - 5).val : ℝ) / 7)) / 7
  have hv_nn : ∀ x : ZMod 7, 0 ≤ v x := fun x => by
    dsimp [v]; linarith [Real.cos_le_one (6 * Real.pi * ((x - 5).val : ℝ) / 7)]
  have hv_5 : v 5 = 0 := by simp [v]
  -- Exact trigonometric sum identities on 7th roots of unity via Real.cos_add / Real.cos_sub
  have hcos_sym : ∀ k : ℕ, k ≤ 6 →
      Real.cos (6 * Real.pi * (k : ℝ) / 7) = Real.cos (6 * Real.pi * ((7 - k : ℕ) : ℝ) / 7) := by
    intro k hk
    have h : 6 * Real.pi * ((7 - k : ℕ) : ℝ) / 7 = -(6 * Real.pi * (k : ℝ) / 7) + ((3 : ℕ) : ℝ) * (2 * Real.pi) := by
      rw [Nat.cast_sub (by omega : k ≤ 7)]; push_cast; ring
    rw [h, Real.cos_add_nat_mul_two_pi, Real.cos_neg]
  have hc1 : Real.cos (6 * Real.pi / 7) = -Real.cos (Real.pi / 7) := by
    rw [show 6 * Real.pi / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]
  have hc2 : Real.cos (12 * Real.pi / 7) = Real.cos (2 * Real.pi / 7) := by
    rw [show 12 * Real.pi / 7 = -(2 * Real.pi / 7) + 2 * Real.pi by ring,
      Real.cos_add_two_pi, Real.cos_neg]
  have hc3 : Real.cos (18 * Real.pi / 7) = -Real.cos (3 * Real.pi / 7) := by
    rw [show 18 * Real.pi / 7 = (Real.pi - 3 * Real.pi / 7) + 2 * Real.pi by ring,
      Real.cos_add_two_pi, Real.cos_pi_sub]
  have hsum_cos : Real.cos (Real.pi / 7) - Real.cos (2 * Real.pi / 7) + Real.cos (3 * Real.pi / 7) = 1 / 2 := by
    have hsin_pos : 0 < Real.sin (Real.pi / 7) :=
      Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])
    have htelesc : 2 * Real.sin (Real.pi / 7) *
        (Real.cos (Real.pi / 7) - Real.cos (2 * Real.pi / 7) + Real.cos (3 * Real.pi / 7)) =
        Real.sin (Real.pi / 7) := by
      have s1 : 2 * Real.sin (Real.pi / 7) * Real.cos (Real.pi / 7) = Real.sin (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi / 7 = Real.pi / 7 + Real.pi / 7 by ring, Real.sin_add]; ring
      have s2 : 2 * Real.sin (Real.pi / 7) * Real.cos (2 * Real.pi / 7) =
          Real.sin (3 * Real.pi / 7) - Real.sin (Real.pi / 7) := by
        have ha := Real.sin_add (2 * Real.pi / 7) (Real.pi / 7)
        have hb := Real.sin_sub (2 * Real.pi / 7) (Real.pi / 7)
        rw [show 2 * Real.pi / 7 + Real.pi / 7 = 3 * Real.pi / 7 by ring] at ha
        rw [show 2 * Real.pi / 7 - Real.pi / 7 = Real.pi / 7 by ring] at hb
        linarith
      have s3 : 2 * Real.sin (Real.pi / 7) * Real.cos (3 * Real.pi / 7) =
          Real.sin (4 * Real.pi / 7) - Real.sin (2 * Real.pi / 7) := by
        have ha := Real.sin_add (3 * Real.pi / 7) (Real.pi / 7)
        have hb := Real.sin_sub (3 * Real.pi / 7) (Real.pi / 7)
        rw [show 3 * Real.pi / 7 + Real.pi / 7 = 4 * Real.pi / 7 by ring] at ha
        rw [show 3 * Real.pi / 7 - Real.pi / 7 = 2 * Real.pi / 7 by ring] at hb
        linarith
      have s4 : Real.sin (4 * Real.pi / 7) = Real.sin (3 * Real.pi / 7) := by
        rw [show 4 * Real.pi / 7 = Real.pi - 3 * Real.pi / 7 by ring, Real.sin_pi_sub]
      linarith
    nlinarith
  have hv_sum : (∑ x : ZMod 7, v x) = 1 := by
    have huniv : (Finset.univ : Finset (ZMod 7)) = {0, 1, 2, 3, 4, 5, 6} := by decide
    rw [huniv, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    have e0 : ((0 - 5 : ZMod 7).val : ℝ) = 2 := by exact_mod_cast (by decide : (0 - 5 : ZMod 7).val = 2)
    have e1 : ((1 - 5 : ZMod 7).val : ℝ) = 3 := by exact_mod_cast (by decide : (1 - 5 : ZMod 7).val = 3)
    have e2 : ((2 - 5 : ZMod 7).val : ℝ) = 4 := by exact_mod_cast (by decide : (2 - 5 : ZMod 7).val = 4)
    have e3 : ((3 - 5 : ZMod 7).val : ℝ) = 5 := by exact_mod_cast (by decide : (3 - 5 : ZMod 7).val = 5)
    have e4 : ((4 - 5 : ZMod 7).val : ℝ) = 6 := by exact_mod_cast (by decide : (4 - 5 : ZMod 7).val = 6)
    have e5 : ((5 - 5 : ZMod 7).val : ℝ) = 0 := by exact_mod_cast (by decide : (5 - 5 : ZMod 7).val = 0)
    have e6 : ((6 - 5 : ZMod 7).val : ℝ) = 1 := by exact_mod_cast (by decide : (6 - 5 : ZMod 7).val = 1)
    dsimp [v]
    rw [e0, e1, e2, e3, e4, e5, e6]
    have h4 : Real.cos (6 * Real.pi * 4 / 7) = Real.cos (6 * Real.pi * 3 / 7) := by
      simpa using (hcos_sym 3 (by omega)).symm
    have h5 : Real.cos (6 * Real.pi * 5 / 7) = Real.cos (6 * Real.pi * 2 / 7) := by
      simpa using (hcos_sym 2 (by omega)).symm
    have h6 : Real.cos (6 * Real.pi * 6 / 7) = Real.cos (6 * Real.pi * 1 / 7) := by
      simpa using (hcos_sym 1 (by omega)).symm
    rw [h4, h5, h6]
    have hc1' : Real.cos (6 * Real.pi * 1 / 7) = -Real.cos (Real.pi / 7) := by simpa using hc1
    have hc2' : Real.cos (6 * Real.pi * 2 / 7) = Real.cos (2 * Real.pi / 7) := by
      rw [show 6 * Real.pi * 2 / 7 = 12 * Real.pi / 7 by ring]; exact hc2
    have hc3' : Real.cos (6 * Real.pi * 3 / 7) = -Real.cos (3 * Real.pi / 7) := by
      rw [show 6 * Real.pi * 3 / 7 = 18 * Real.pi / 7 by ring]; exact hc3
    rw [hc1', hc2', hc3']; simp; linarith
  -- Crucial nullspace identity: `w_{u₁} v = (1 / ϑ) 1`!
  have hWv : ∀ x : ZMod 7, (∑ y : ZMod 7, c7Kernel u₁ x y * v y) = 1 / lovaszThetaC7 := by
    intro x
    have h3 : (∑ y : ZMod 7, c7Kernel u₁ x y * v y) = v x + u₁ * (v (x + 1) + v (x - 1)) :=
      c7Kernel_sum_1d u₁ v x
    rw [h3, hΘ_eq]
    have hcos_null : ∀ t : ZMod 7,
        Real.cos (6 * Real.pi * ((t + 1).val : ℝ) / 7) +
        Real.cos (6 * Real.pi * ((t - 1).val : ℝ) / 7) =
        -2 * Real.cos (Real.pi / 7) * Real.cos (6 * Real.pi * (t.val : ℝ) / 7) := by
      intro t
      have hmod_cos : ∀ k : ℤ,
          Real.cos (6 * Real.pi * ((k : ZMod 7).val : ℝ) / 7) = Real.cos (6 * Real.pi * (k : ℝ) / 7) := by
        intro k
        have hdvd : ((7 : ℕ) : ℤ) ∣ (((k : ZMod 7).val : ℤ) - k) :=
          (ZMod.intCast_zmod_eq_zero_iff_dvd _ 7).mp (by simp)
        rcases hdvd with ⟨q, hq⟩
        have hreal : ((k : ZMod 7).val : ℝ) = (k : ℝ) + 7 * (q : ℝ) := by
          have : ((k : ZMod 7).val : ℤ) = k + 7 * q := by push_cast at hq; linarith
          exact_mod_cast this
        rw [hreal, show 6 * Real.pi * ((k : ℝ) + 7 * (q : ℝ)) / 7 =
            6 * Real.pi * (k : ℝ) / 7 + ((3 * q : ℤ) : ℝ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi]
      have hp1 : Real.cos (6 * Real.pi * ((t + 1).val : ℝ) / 7) =
          Real.cos (6 * Real.pi * (t.val : ℝ) / 7 + 6 * Real.pi / 7) := by
        have := hmod_cos ((t.val : ℤ) + 1)
        have hcast : (((t.val : ℤ) + 1 : ℤ) : ZMod 7) = t + 1 := by simp
        rw [hcast] at this; rw [this]; congr 1; push_cast; ring
      have hm1 : Real.cos (6 * Real.pi * ((t - 1).val : ℝ) / 7) =
          Real.cos (6 * Real.pi * (t.val : ℝ) / 7 - 6 * Real.pi / 7) := by
        have := hmod_cos ((t.val : ℤ) - 1)
        have hcast : (((t.val : ℤ) - 1 : ℤ) : ZMod 7) = t - 1 := by simp
        rw [hcast] at this; rw [this]; congr 1; push_cast; ring
      rw [hp1, hm1, Real.cos_add, Real.cos_sub, hc1]; ring
    have hcn := hcos_null (x - 5)
    have ht1 : x - 5 + 1 = x + 1 - 5 := by ring
    have ht2 : x - 5 - 1 = x - 1 - 5 := by ring
    rw [ht1, ht2] at hcn
    dsimp [v, u₁]
    have h2c : (2 * Real.cos (Real.pi / 7)) ≠ 0 := by positivity
    field_simp [h2c]
    nlinarith [hcn]
  -- Define exact q on ZMod 7 × ZMod 7!
  let I7 : Finset (ZMod 7 × ZMod 7) := {(0, 5), (1, 3), (2, 6), (3, 4), (4, 6), (5, 4), (6, 2)}
  let suppA (z : ZMod 7 × ZMod 7) : Bool :=
    (z.2 == 0 && (z.1 == 0 || z.1 == 6)) ||
    (z.2 == 1 && (z.1 == 1 || z.1 == 2 || z.1 == 3 || z.1 == 4))
  let suppB (z : ZMod 7 × ZMod 7) : Bool :=
    z == (0, 5) || z == (1, 3) || z == (2, 6) || z == (3, 4) || z == (4, 6) || z == (5, 4) || z == (6, 2)
  have hsuppB_iff : ∀ z : ZMod 7 × ZMod 7, suppB z = true ↔ z ∈ I7 := by decide
  have hno_cross_bool : ∀ z₁ z₂ : ZMod 7 × ZMod 7,
      suppA z₁ = true → suppB z₂ = true →
      c7CloseBool z₁.1 z₂.1 = false ∨ c7CloseBool z₁.2 z₂.2 = false := by decide
  have hI7_ind_bool : ∀ z₁ z₂ : ZMod 7 × ZMod 7,
      suppB z₁ = true → suppB z₂ = true → z₁ ≠ z₂ →
      c7CloseBool z₁.1 z₂.1 = false ∨ c7CloseBool z₁.2 z₂.2 = false := by decide
  have hkern_zero_of_false : ∀ (s : ℝ) (a b : ZMod 7), c7CloseBool a b = false → c7Kernel s a b = 0 := by
    intro s a b hf
    have hnot : ¬ (a = b ∨ C7.Adj a b) := by
      intro h; have := (c7CloseBool_iff a b).mpr h; rw [hf] at this; exact Bool.false_ne_true this
    push Not at hnot
    rw [c7Kernel, if_neg hnot.1, if_neg hnot.2]
  let qA : ZMod 7 × ZMod 7 → ℝ := fun z =>
    if suppA z then lovaszThetaC7 * v z.1 / (7 + lovaszThetaC7) else 0
  let qB : ZMod 7 × ZMod 7 → ℝ := fun z => if z ∈ I7 then 1 / (7 + lovaszThetaC7) else 0
  let q : ZMod 7 × ZMod 7 → ℝ := fun z => qA z + qB z
  have hsum_b : ∀ a : ZMod 7, (∑ b : ZMod 7, qA (a, b)) = lovaszThetaC7 * v a / (7 + lovaszThetaC7) := by
    intro a
    set c : ℝ := lovaszThetaC7 * v a / (7 + lovaszThetaC7)
    have hqA_eq : ∀ b : ZMod 7, qA (a, b) = if suppA (a, b) = true then c else 0 := fun _ => rfl
    simp_rw [hqA_eq]
    by_cases h0 : a = 0 ∨ a = 6
    · rw [Finset.sum_eq_single (0 : ZMod 7)]
      · have ht : suppA (a, 0) = true := by rcases h0 with rfl | rfl <;> decide
        rw [if_pos ht]
      · intro b _ hne
        have hf : suppA (a, b) = false := by
          rcases h0 with rfl | rfl <;> revert b hne <;> decide
        rw [if_neg (by rw [hf]; decide)]
      · intro h; exact absurd (Finset.mem_univ _) h
    · by_cases h1 : a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4
      · rw [Finset.sum_eq_single (1 : ZMod 7)]
        · have ht : suppA (a, 1) = true := by
            rcases h1 with rfl | rfl | rfl | rfl <;> decide
          rw [if_pos ht]
        · intro b _ hne
          have hf : suppA (a, b) = false := by
            rcases h1 with rfl | rfl | rfl | rfl <;> revert b hne <;> decide
          rw [if_neg (by rw [hf]; decide)]
        · intro h; exact absurd (Finset.mem_univ _) h
      · have ha5 : a = 5 :=
          (by decide : ∀ x : ZMod 7, ¬(x = 0 ∨ x = 6) → ¬(x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4) → x = 5) a h0 h1
        have hc0 : c = 0 := by dsimp [c]; rw [ha5, hv_5]; ring
        rw [hc0]
        exact Finset.sum_eq_zero fun b _ => by split_ifs <;> rfl
  refine ⟨q, ?_, ?_, ?_⟩
  · intro z
    have h1 : 0 ≤ qA z := by dsimp [qA]; split_ifs <;> positivity [hv_nn z.1]
    have h2 : 0 ≤ qB z := by dsimp [qB]; split_ifs <;> positivity
    linarith
  · -- Sum of q = ∑ qA + ∑ qB = Θ/(7+Θ) + 7/(7+Θ) = 1!
    have hsumA : (∑ z : ZMod 7 × ZMod 7, qA z) = lovaszThetaC7 / (7 + lovaszThetaC7) := by
      rw [Fintype.sum_prod_type]
      simp_rw [hsum_b, show ∀ a : ZMod 7, lovaszThetaC7 * v a / (7 + lovaszThetaC7) =
        (lovaszThetaC7 / (7 + lovaszThetaC7)) * v a by intro a; ring, ← Finset.mul_sum, hv_sum, mul_one]
    have hsumB : (∑ z : ZMod 7 × ZMod 7, qB z) = 7 / (7 + lovaszThetaC7) := by
      have h1 : (∑ z : ZMod 7 × ZMod 7, qB z) = ∑ z ∈ I7, (1 / (7 + lovaszThetaC7)) := by
        rw [← Finset.sum_subset (Finset.subset_univ I7)]
        · refine Finset.sum_congr rfl fun z hz => by simp [qB, hz]
        · intro z _ hnz; simp [qB, hnz]
      rw [h1, Finset.sum_const]
      have hcard7 : I7.card = 7 := by decide
      rw [hcard7, nsmul_eq_mul]; ring
    simp only [q, Finset.sum_add_distrib, hsumA, hsumB]
    field_simp [hden_pos.ne']; ring
  · -- Quadratic form: zero cross-terms between suppA and I7, and I7 is an independent set!
    have hquad_v : (∑ x : ZMod 7, ∑ y : ZMod 7, c7Kernel u₁ x y * v x * v y) = 1 / lovaszThetaC7 := by
      have h1 : ∀ x : ZMod 7, (∑ y : ZMod 7, c7Kernel u₁ x y * v x * v y) =
          v x * ∑ y : ZMod 7, c7Kernel u₁ x y * v y := fun x => by
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun y _ => by ring
      simp_rw [h1, hWv, ← Finset.sum_mul, hv_sum, one_mul]
    have hcross : ∀ z₁ z₂ : ZMod 7 × ZMod 7,
        c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qB z₂ = 0 := by
      intro z₁ z₂
      by_cases h1 : suppA z₁ = true
      · by_cases h2 : suppB z₂ = true
        · rcases hno_cross_bool z₁ z₂ h1 h2 with hf | hf
          · rw [hkern_zero_of_false u₁ z₁.1 z₂.1 hf]; ring
          · rw [hkern_zero_of_false 1 z₁.2 z₂.2 hf]; ring
        · have : z₂ ∉ I7 := by rw [← hsuppB_iff]; exact h2
          simp [qB, this]
      · simp [qA, h1]
    have hcross' : ∀ z₁ z₂ : ZMod 7 × ZMod 7,
        c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qA z₂ = 0 := by
      intro z₁ z₂
      have hsym1 := c7Kernel_symm u₁ z₁.1 z₂.1
      have hsym2 := c7Kernel_symm 1 z₁.2 z₂.2
      rw [hsym1, hsym2, show c7Kernel u₁ z₂.1 z₁.1 * c7Kernel 1 z₂.2 z₁.2 * qB z₁ * qA z₂ =
          c7Kernel u₁ z₂.1 z₁.1 * c7Kernel 1 z₂.2 z₁.2 * qA z₂ * qB z₁ by ring]
      exact hcross z₂ z₁
    have hqB_quad : (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qB z₂) =
        7 / (7 + lovaszThetaC7) ^ 2 := by
      have hI7_ind : ∀ z₁ ∈ I7, ∀ z₂ ∈ I7, z₁ ≠ z₂ →
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 = 0 := by
        intro z₁ hz₁ z₂ hz₂ hne
        rcases hI7_ind_bool z₁ z₂ ((hsuppB_iff z₁).mpr hz₁) ((hsuppB_iff z₂).mpr hz₂) hne with hf | hf
        · rw [hkern_zero_of_false u₁ z₁.1 z₂.1 hf, zero_mul]
        · rw [hkern_zero_of_false 1 z₁.2 z₂.2 hf, mul_zero]
      have h1 : (∑ z₁ : ZMod 7 × ZMod 7, ∑ z₂ : ZMod 7 × ZMod 7,
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qB z₂) =
          ∑ z₁ ∈ I7, (1 / (7 + lovaszThetaC7)) ^ 2 := by
        rw [← Finset.sum_subset (Finset.subset_univ I7)]
        · refine Finset.sum_congr rfl fun z₁ hz₁ => ?_
          rw [← Finset.sum_subset (Finset.subset_univ I7)]
          · rw [Finset.sum_eq_single z₁]
            · simp [qB, hz₁, c7Kernel, sq]
            · intro z₂ hz₂ hne; rw [hI7_ind z₁ hz₁ z₂ hz₂ hne.symm]; ring
            · intro h; exact absurd hz₁ h
          · intro z₂ _ hnz₂; simp [qB, hnz₂]
        · intro z₁ _ hnz₁; simp [qB, hnz₁]
      rw [h1, Finset.sum_const]
      have hcard7 : I7.card = 7 := by decide
      rw [hcard7, nsmul_eq_mul, one_div_pow]; ring
    have hqA_quad : (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qA z₂) =
        lovaszThetaC7 / (7 + lovaszThetaC7) ^ 2 := by
      have hclq1 : ∀ a₁ b₁ a₂ b₂ : ZMod 7,
          c7Kernel u₁ a₁ a₂ * c7Kernel 1 b₁ b₂ * qA (a₁, b₁) * qA (a₂, b₂) =
          c7Kernel u₁ a₁ a₂ * qA (a₁, b₁) * qA (a₂, b₂) := by
        intro a₁ b₁ a₂ b₂
        by_cases h1 : b₁ = 0 ∨ b₁ = 1
        · by_cases h2 : b₂ = 0 ∨ b₂ = 1
          · have hk1 : c7Kernel 1 b₁ b₂ = 1 := by
              simp only [c7Kernel]
              by_cases heq : b₁ = b₂
              · rw [if_pos heq]
              · have hadj : C7.Adj b₁ b₂ :=
                  (c7Adj_iff_add_sub b₁ b₂).mpr (by
                    rcases h1 with rfl | rfl <;> rcases h2 with rfl | rfl
                    · exact absurd rfl heq
                    · decide
                    · decide
                    · exact absurd rfl heq)
                rw [if_neg heq, if_pos hadj]
            rw [hk1, mul_one]
          · have : suppA (a₂, b₂) = false := by
              push Not at h2; simp [suppA, h2.1, h2.2]
            simp [qA, this]
        · have : suppA (a₁, b₁) = false := by
            push Not at h1; simp [suppA, h1.1, h1.2]
          simp [qA, this]
      rw [Fintype.sum_prod_type]
      simp_rw [Fintype.sum_prod_type, hclq1]
      have hfac : ∀ a₁ : ZMod 7,
          (∑ b₁ : ZMod 7, ∑ a₂ : ZMod 7, ∑ b₂ : ZMod 7, c7Kernel u₁ a₁ a₂ * qA (a₁, b₁) * qA (a₂, b₂)) =
          ∑ a₂ : ZMod 7, c7Kernel u₁ a₁ a₂ * (∑ b₁, qA (a₁, b₁)) * (∑ b₂, qA (a₂, b₂)) := by
        intro a₁
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a₂ _ => ?_
        rw [Finset.mul_sum, Finset.sum_comm]
        refine Finset.sum_congr rfl fun b₂ _ => ?_
        rw [Finset.mul_sum, Finset.sum_mul]
      simp_rw [hfac, hsum_b]
      have hscale : (∑ a₁ : ZMod 7, ∑ a₂ : ZMod 7,
          c7Kernel u₁ a₁ a₂ * (lovaszThetaC7 * v a₁ / (7 + lovaszThetaC7)) *
            (lovaszThetaC7 * v a₂ / (7 + lovaszThetaC7))) =
          (lovaszThetaC7 / (7 + lovaszThetaC7)) ^ 2 *
            (∑ a₁ : ZMod 7, ∑ a₂ : ZMod 7, c7Kernel u₁ a₁ a₂ * v a₁ * v a₂) := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a₁ _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a₂ _ => by ring
      rw [hscale, hquad_v]
      field_simp [hΘ_pos.ne', hden_pos.ne']
    have hsplit_q : (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * q z₁ * q z₂) =
        (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qA z₂) +
        (∑ z₁, ∑ z₂, c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qB z₂) := by
      have hterm : ∀ z₁ z₂,
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * q z₁ * q z₂ =
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qA z₂ +
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qB z₂ := by
        intro z₁ z₂
        have hc1 := hcross z₁ z₂; have hc2 := hcross' z₁ z₂
        dsimp only [q]
        linarith [show c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * (qA z₁ + qB z₁) * (qA z₂ + qB z₂) =
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qA z₂ +
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qA z₁ * qB z₂ +
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qA z₂ +
          c7Kernel u₁ z₁.1 z₂.1 * c7Kernel 1 z₁.2 z₂.2 * qB z₁ * qB z₂ by ring]
      simp_rw [hterm, Finset.sum_add_distrib]
    rw [hsplit_q, hqA_quad, hqB_quad]
    field_simp [hden_pos.ne']
    ring

/-! ## Section 4: Wedge C Topological & Combinatorial Theorems (`Zero sorry`) -/

/-- **Wedge C Obtuse-Sphere Ceiling Algebraic Core (`Zero sorry`):**
Given a strict vector coloring `v : V(H) → (Fin k → ℝ)` (`⟨v_x, v_y⟩ < 0` on edges of `H`),
any cell `η : V(T) → Finset V(H)` of `Hom(T, H)` and convex combinations `u_t = ∑ λ_{t,x} v_x`
satisfy `⟨u_t, u_{t'}⟩ < 0` on every edge `t ~_T t'`; hence `u_t ≠ 0` (when `T` has no isolated
vertices) and `ℤ₇` acts freely on `X_k(C₇)`! -/
theorem obtuse_sphere_convex_well_defined {V W : Type*} [Fintype V] [DecidableEq V] {k : ℕ}
    {H : SimpleGraph V} {T : SimpleGraph W}
    (v : V → (Fin k → ℝ)) (hv : ∀ x y, H.Adj x y → (∑ r : Fin k, v x r * v y r) < 0)
    (η : W → Finset V) (hη : ∀ t t', T.Adj t t' → ∀ x ∈ η t, ∀ y ∈ η t', H.Adj x y)
    (lam : W → V → ℝ) (hlam_nn : ∀ t x, 0 ≤ lam t x)
    (hlam_supp : ∀ t x, x ∉ η t → lam t x = 0) (hlam_sum : ∀ t, (∑ x, lam t x) = 1) :
    let u : W → (Fin k → ℝ) := fun t r => ∑ x, lam t x * v x r
    ∀ t t', T.Adj t t' → (∑ r : Fin k, u t r * u t' r) < 0 := by
  intro u t t' hadj
  have hexp : (∑ r : Fin k, u t r * u t' r) =
      ∑ x ∈ η t, ∑ y ∈ η t', lam t x * lam t' y * (∑ r : Fin k, v x r * v y r) := by
    have hux : ∀ s r, u s r = ∑ x ∈ η s, lam s x * v x r := fun s r => by
      dsimp [u]; symm; apply Finset.sum_subset (Finset.subset_univ (η s))
      intro x _ hnx; simp [hlam_supp s x hnx]
    simp_rw [hux, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun y _ => ?_
    refine Finset.sum_congr rfl fun r _ => by ring
  rw [hexp]
  have hsum_t : (∑ x ∈ η t, lam t x) = 1 := by
    rw [← hlam_sum t]; apply Finset.sum_subset (Finset.subset_univ _)
    intro x _ hnx; exact hlam_supp t x hnx
  have hsum_t' : (∑ y ∈ η t', lam t' y) = 1 := by
    rw [← hlam_sum t']; apply Finset.sum_subset (Finset.subset_univ _)
    intro y _ hny; exact hlam_supp t' y hny
  have hpos_x : ∃ x ∈ η t, 0 < lam t x := by
    by_contra h
    push Not at h
    have h0 : (∑ x ∈ η t, lam t x) = 0 :=
      Finset.sum_eq_zero fun x hx => le_antisymm (h x hx) (hlam_nn t x)
    linarith
  have hpos_y : ∃ y ∈ η t', 0 < lam t' y := by
    by_contra h
    push Not at h
    have h0 : (∑ y ∈ η t', lam t' y) = 0 :=
      Finset.sum_eq_zero fun y hy => le_antisymm (h y hy) (hlam_nn t' y)
    linarith
  rcases hpos_x with ⟨x₀, hx₀, hlam_x₀⟩
  rcases hpos_y with ⟨y₀, hy₀, hlam_y₀⟩
  have hle0 : ∀ x ∈ η t, ∑ y ∈ η t', lam t x * lam t' y * (∑ r : Fin k, v x r * v y r) ≤ 0 := by
    intro x hx
    exact Finset.sum_nonpos fun y hy =>
      mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (hlam_nn t x) (hlam_nn t' y))
        (hv x y (hη t t' hadj x hx y hy)).le
  have hlt0 : (∑ y ∈ η t', lam t x₀ * lam t' y * (∑ r : Fin k, v x₀ r * v y r)) < 0 := by
    rw [← Finset.add_sum_erase _ _ hy₀]
    have h1 : lam t x₀ * lam t' y₀ * (∑ r : Fin k, v x₀ r * v y₀ r) < 0 :=
      mul_neg_of_pos_of_neg (mul_pos hlam_x₀ hlam_y₀) (hv x₀ y₀ (hη t t' hadj x₀ hx₀ y₀ hy₀))
    have h2 : (∑ y ∈ (η t').erase y₀, lam t x₀ * lam t' y * (∑ r : Fin k, v x₀ r * v y r)) ≤ 0 :=
      Finset.sum_nonpos fun y hy =>
        mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (hlam_nn t x₀) (hlam_nn t' y))
          (hv x₀ y (hη t t' hadj x₀ hx₀ y (Finset.mem_of_mem_erase hy))).le
    linarith
  rw [← Finset.add_sum_erase _ _ hx₀]
  have hrest : (∑ x ∈ (η t).erase x₀, ∑ y ∈ η t', lam t x * lam t' y * (∑ r : Fin k, v x r * v y r)) ≤ 0 :=
    Finset.sum_nonpos fun x hx => hle0 x (Finset.mem_of_mem_erase hx)
  linarith

/-- **Free `ℤ₇`-Action on Obtuse Sphere Space `X_k(C₇)` (`Zero sorry`):**
Any nonzero rotation `r ∈ ZMod 7` (`r ≠ 0`) has NO fixed point `(u_t)` in `X_k(C₇)`
(if `u_{t+r} = u_t` for all `t`, primality of `7` forces `u_0 = u_1`, contradicting `⟨u_0, u_1⟩ < 0`). -/
theorem obtuse_sphere_z7_free {k : ℕ} (u : ZMod 7 → (Fin k → ℝ))
    (hobt : ∀ t : ZMod 7, (∑ i : Fin k, u t i * u (t + 1) i) < 0)
    (r : ZMod 7) (hr : r ≠ 0) (hfix : ∀ t : ZMod 7, u (t + r) = u t) : False := by
  have hstep : ∀ n : ℕ, u ((n : ZMod 7) * r) = u 0 := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ, add_mul, one_mul, hfix, ih]
  have hinv : ∃ m : ℕ, (m : ZMod 7) * r = 1 := by
    fin_cases r
    · exact absurd rfl hr
    · exact ⟨1, by decide⟩
    · exact ⟨4, by decide⟩
    · exact ⟨5, by decide⟩
    · exact ⟨2, by decide⟩
    · exact ⟨3, by decide⟩
    · exact ⟨6, by decide⟩
  rcases hinv with ⟨m, hm⟩
  have hu1 : u 1 = u 0 := by rw [← hm]; exact hstep m
  have hneg := hobt 0
  rw [zero_add, hu1] at hneg
  have hnn : 0 ≤ ∑ i : Fin k, u 0 i * u 0 i := Finset.sum_nonneg fun i _ => mul_self_nonneg _
  linarith

/-- **Wedge C Coset-Cut Sign Lemma (Refined — `Zero sorry`):**
If `f(z) = ∑_{s ∈ S} c_s cos(2π s·z / 7)` (`c_s ≥ 0`) is strictly negative on every point of
a coset `a + L` of a subgroup `L ≤ (ZMod 7)^d`, then `S` MUST contain at least one frequency
`s ∈ S ∩ L^⊥` with `cos(2π s·a / 7) < 0` (i.e. `s · a ∈ {±2, ±3} mod 7`)! -/
theorem coset_cut_sign_lemma {d : ℕ} (L : Finset (Fin d → ZMod 7)) (hL_ne : L.Nonempty)
    (a : Fin d → ZMod 7)
    (S : Finset (Fin d → ZMod 7)) (c : (Fin d → ZMod 7) → ℝ) (hc : ∀ s ∈ S, 0 ≤ c s)
    (hchar_sum : ∀ s ∈ S,
      (∑ x ∈ L, Real.cos (2 * Real.pi * ((∑ i, s i * (a i + x i)).val : ℝ) / 7)) =
        if ∀ x ∈ L, (∑ i, s i * x i) = 0
        then (L.card : ℝ) * Real.cos (2 * Real.pi * ((∑ i, s i * a i).val : ℝ) / 7)
        else 0)
    (hneg : ∀ x ∈ L, (∑ s ∈ S, c s * Real.cos (2 * Real.pi * ((∑ i, s i * (a i + x i)).val : ℝ) / 7)) < 0) :
    ∃ s ∈ S, (∀ x ∈ L, (∑ i, s i * x i) = 0) ∧
      Real.cos (2 * Real.pi * ((∑ i, s i * a i).val : ℝ) / 7) < 0 := by
  have hsum_neg : (∑ x ∈ L, ∑ s ∈ S, c s * Real.cos (2 * Real.pi * ((∑ i, s i * (a i + x i)).val : ℝ) / 7)) < 0 :=
    Finset.sum_neg hneg hL_ne
  rw [Finset.sum_comm] at hsum_neg
  have hrewrite :
      (∑ s ∈ S, ∑ x ∈ L, c s * Real.cos (2 * Real.pi * ((∑ i, s i * (a i + x i)).val : ℝ) / 7)) =
      ∑ s ∈ S, if ∀ x ∈ L, (∑ i, s i * x i) = 0
        then c s * ((L.card : ℝ) * Real.cos (2 * Real.pi * ((∑ i, s i * a i).val : ℝ) / 7))
        else 0 := by
    refine Finset.sum_congr rfl fun s hs => ?_
    rw [← Finset.mul_sum, hchar_sum s hs]
    split_ifs <;> ring
  rw [hrewrite] at hsum_neg
  by_contra hnone
  push Not at hnone
  have hge0 : 0 ≤ ∑ s ∈ S, if ∀ x ∈ L, (∑ i, s i * x i) = 0
      then c s * ((L.card : ℝ) * Real.cos (2 * Real.pi * ((∑ i, s i * a i).val : ℝ) / 7))
      else 0 := by
    refine Finset.sum_nonneg fun s hs => ?_
    split_ifs with horth
    · exact mul_nonneg (hc s hs) (mul_nonneg (Nat.cast_nonneg _) (hnone s hs horth))
    · exact le_rfl
  linarith

/-- **Wedge C Viennot `P_4` Monotone Normalization `C_5`-Gate No-Go (`Zero sorry`):**
Because `P_n(empty_m) = m` forces `F(m) ≥ m` and `P_4(C_5) = 175 ≥ 5`, every monotone
normalization `F` yields `F(P_4(C_5)) ≥ 5 > √5`, failing the `C_5` calibration gate! -/
theorem viennot_P4_monotone_c5_nogo (F : ℝ → ℝ) (hmono : Monotone F)
    (hsound_empty : ∀ m : ℕ, (m : ℝ) ≤ F m) :
    Real.sqrt 5 < F 175 := by
  have h1 : Real.sqrt 5 < 5 := by
    have : Real.sqrt 5 ^ 2 < 5 ^ 2 := by rw [Real.sq_sqrt (by norm_num)]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have h2 : (5 : ℝ) ≤ F 5 := by simpa using hsound_empty 5
  have h3 : F 5 ≤ F 175 := hmono (by norm_num)
  linarith

/-! ## Section 5: Wedge D Certified Theorems & `H_6` `k = 1` Record (`Zero sorry`) -/

/-- **Wedge D Theorem D1 (Schur-Product Simultaneous Anti-Negativity Core — `Zero sorry`):**
For `m ≥ 1`, `δ ∈ (0, 1]`, `r : ℕ` with `(1 - δ / 2)^r ≤ δ / (2 * max 1 (m - 1))`, and EVERY
`x : Fin m → ℝ` in `[-1, 1]^m` with `∃ i, x i ≤ -δ`,
`P_m(x) = ∑ j, x j * ∏_{k ≠ j} (2 + x k)^r ≤ -δ / 2`! -/
theorem thmD1_schur_product_core {m : ℕ} (hm : 0 < m) (δ : ℝ) (hδ0 : 0 < δ) (hδ1 : δ ≤ 1)
    (r : ℕ) (hr : (1 - δ / 2) ^ r ≤ δ / (2 * (max 1 (m - 1) : ℕ)))
    (x : Fin m → ℝ) (hx_lo : ∀ j, -1 ≤ x j) (hx_hi : ∀ j, x j ≤ 1)
    (hmin : ∃ i : Fin m, x i ≤ -δ) :
    (∑ j : Fin m, x j * ∏ k ∈ Finset.univ.erase j, (2 + x k) ^ r) ≤ -(δ / 2) := by
  -- Pick `i₀` achieving the minimum of `x` on `Fin m`
  have hne : (Finset.univ : Finset (Fin m)).Nonempty :=
    ⟨⟨0, hm⟩, Finset.mem_univ _⟩
  rcases Finset.exists_min_image Finset.univ x hne with ⟨i₀, _, hi₀_min⟩
  rcases hmin with ⟨i₁, hi₁⟩
  have hxi₀ : x i₀ ≤ -δ := (hi₀_min i₁ (Finset.mem_univ _)).trans hi₁
  let T : Fin m → ℝ := fun j => x j * ∏ k ∈ Finset.univ.erase j, (2 + x k) ^ r
  have h2x_ge1 : ∀ k : Fin m, 1 ≤ 2 + x k := fun k => by linarith [hx_lo k]
  have hprod_ge1 : ∀ S : Finset (Fin m), 1 ≤ ∏ k ∈ S, (2 + x k) ^ r := fun S =>
    Finset.one_le_prod fun k _ => one_le_pow₀ (h2x_ge1 k)
  have hTi₀_neg : T i₀ ≤ -δ := by
    have hp := hprod_ge1 (Finset.univ.erase i₀)
    have hneg : -δ ≤ -δ := le_rfl
    dsimp [T]; nlinarith
  have hnegTi₀_pos : 0 < -T i₀ := by linarith
  have hTj_bound : ∀ j ∈ Finset.univ.erase i₀, T j ≤ (-T i₀) / (2 * (max 1 (m - 1) : ℕ)) := by
    intro j hj
    have hji : j ≠ i₀ := (Finset.mem_erase.mp hj).1
    by_cases hxj : x j ≤ 0
    · have hTj0 : T j ≤ 0 :=
        mul_nonpos_of_nonpos_of_nonneg hxj
          (Finset.prod_nonneg fun k _ => pow_nonneg (by linarith [h2x_ge1 k]) r)
      have hrhs_nn : 0 ≤ (-T i₀) / (2 * (max 1 (m - 1) : ℕ)) := by positivity
      linarith
    · push Not at hxj
      let S_common := (Finset.univ.erase j).erase i₀
      have hcomm1 : (∏ k ∈ Finset.univ.erase j, (2 + x k) ^ r) =
          (2 + x i₀) ^ r * ∏ k ∈ S_common, (2 + x k) ^ r := by
        rw [← Finset.mul_prod_erase (Finset.univ.erase j) _ (Finset.mem_erase.mpr ⟨hji.symm, Finset.mem_univ _⟩)]
      have hcomm2 : (∏ k ∈ Finset.univ.erase i₀, (2 + x k) ^ r) =
          (2 + x j) ^ r * ∏ k ∈ S_common, (2 + x k) ^ r := by
        have heq_set : (Finset.univ.erase i₀).erase j = S_common := Finset.erase_right_comm
        rw [← Finset.mul_prod_erase (Finset.univ.erase i₀) _ (Finset.mem_erase.mpr ⟨hji, Finset.mem_univ _⟩), heq_set]
      have hP_pos : 0 < ∏ k ∈ S_common, (2 + x k) ^ r := lt_of_lt_of_le zero_lt_one (hprod_ge1 S_common)
      have h2xj_pos : 0 < (2 + x j) ^ r := pow_pos (by linarith) r
      have hratio : (2 + x i₀) ^ r / (2 + x j) ^ r ≤ (1 - δ / 2) ^ r := by
        rw [← div_pow]
        apply pow_le_pow_left₀ (div_nonneg (by linarith [h2x_ge1 i₀]) (by linarith))
        rw [div_le_iff₀ (by linarith)]
        nlinarith [hxi₀, hxj]
      have hden_pos : (0 : ℝ) < 2 * (max 1 (m - 1) : ℕ) := by positivity
      have hstep : x j * (2 + x i₀) ^ r ≤ (-x i₀) * (2 + x j) ^ r / (2 * (max 1 (m - 1) : ℕ)) := by
        have h1 : (2 + x i₀) ^ r ≤ (1 - δ / 2) ^ r * (2 + x j) ^ r :=
          (div_le_iff₀ h2xj_pos).mp hratio
        have h2 : (2 + x i₀) ^ r ≤ (δ / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r :=
          h1.trans (mul_le_mul_of_nonneg_right hr h2xj_pos.le)
        have h3 : x j * (2 + x i₀) ^ r ≤ 1 * ((δ / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r) :=
          mul_le_mul (hx_hi j) h2 (pow_nonneg (by linarith [h2x_ge1 i₀]) r) zero_le_one
        have h4 : δ / (2 * (max 1 (m - 1) : ℕ)) ≤ (-x i₀) / (2 * (max 1 (m - 1) : ℕ)) :=
          div_le_div_of_nonneg_right (by linarith) hden_pos.le
        have h5 : (δ / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r ≤
            ((-x i₀) / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r :=
          mul_le_mul_of_nonneg_right h4 h2xj_pos.le
        calc
          x j * (2 + x i₀) ^ r ≤ (δ / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r := by linarith
          _ ≤ ((-x i₀) / (2 * (max 1 (m - 1) : ℕ))) * (2 + x j) ^ r := h5
          _ = (-x i₀) * (2 + x j) ^ r / (2 * (max 1 (m - 1) : ℕ)) := by ring
      have hmul := mul_le_mul_of_nonneg_right hstep hP_pos.le
      dsimp [T]
      rw [hcomm1, hcomm2]
      calc
        x j * ((2 + x i₀) ^ r * ∏ k ∈ S_common, (2 + x k) ^ r)
            = (x j * (2 + x i₀) ^ r) * ∏ k ∈ S_common, (2 + x k) ^ r := by ring
        _ ≤ ((-x i₀) * (2 + x j) ^ r / (2 * (max 1 (m - 1) : ℕ))) * ∏ k ∈ S_common, (2 + x k) ^ r := hmul
        _ = -(x i₀ * ((2 + x j) ^ r * ∏ k ∈ S_common, (2 + x k) ^ r)) / (2 * (max 1 (m - 1) : ℕ)) := by ring
  have hsplit : (∑ j : Fin m, T j) = T i₀ + ∑ j ∈ Finset.univ.erase i₀, T j := by
    rw [Finset.add_sum_erase _ _ (Finset.mem_univ i₀)]
  rw [hsplit]
  have hsum_rest : (∑ j ∈ Finset.univ.erase i₀, T j) ≤ (-T i₀) / 2 := by
    have h1 := Finset.sum_le_sum hTj_bound
    rw [Finset.sum_const, Finset.card_erase_of_mem (Finset.mem_univ i₀), Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul] at h1
    have hle_max : ((m - 1 : ℕ) : ℝ) ≤ ((max 1 (m - 1) : ℕ) : ℝ) :=
      Nat.cast_le.mpr (le_max_right 1 (m - 1))
    have hmax_pos : (0 : ℝ) < ((max 1 (m - 1) : ℕ) : ℝ) := Nat.cast_pos.mpr (by omega)
    have h2 : ((m - 1 : ℕ) : ℝ) * ((-T i₀) / (2 * ((max 1 (m - 1) : ℕ) : ℝ))) ≤ (-T i₀) / 2 := by
      rw [show ((m - 1 : ℕ) : ℝ) * ((-T i₀) / (2 * ((max 1 (m - 1) : ℕ) : ℝ))) =
          (((m - 1 : ℕ) : ℝ) / ((max 1 (m - 1) : ℕ) : ℝ)) * ((-T i₀) / 2) by ring]
      have hfrac : ((m - 1 : ℕ) : ℝ) / ((max 1 (m - 1) : ℕ) : ℝ) ≤ 1 :=
        (div_le_one hmax_pos).mpr hle_max
      nlinarith
    exact h1.trans h2
  linarith

/-- **Wedge D Theorem D2 (Exact Sound Floor-Rounding Homomorphism `circ7m(m) → C₇`, `Zero sorry`):**
If `a, b < 7 * m` satisfy `⌊a / m⌋` and `⌊b / m⌋` are equal or adjacent mod `7`, then their
cyclic distance mod `7 * m` is `< 2 * m`! Thus every open-`2m` IS in `circ7m(m)^d` rounds
losslessly to a 0-conflict IS of `C₇^d` of the exact same cardinality. -/
theorem thmD2_floor_rounding_coord (m a b : ℕ) (hm : 0 < m) (ha : a < 7 * m) (hb : b < 7 * m)
    (hadj : (a / m + 7 - b / m) % 7 = 0 ∨ (a / m + 7 - b / m) % 7 = 1 ∨ (a / m + 7 - b / m) % 7 = 6) :
    (a + 7 * m - b) % (7 * m) < 2 * m ∨ (b + 7 * m - a) % (7 * m) < 2 * m := by
  have haq : a / m < 7 := Nat.div_lt_of_lt_mul (by linarith)
  have hbq : b / m < 7 := Nat.div_lt_of_lt_mul (by linarith)
  have har : a = m * (a / m) + a % m := (Nat.div_add_mod a m).symm
  have hbr : b = m * (b / m) + b % m := (Nat.div_add_mod b m).symm
  have ham : a % m < m := Nat.mod_lt a hm
  have hbm : b % m < m := Nat.mod_lt b hm
  generalize hqa : a / m = qa at hadj haq har
  generalize hqb : b / m = qb at hadj hbq hbr
  rcases hadj with h0 | h1 | h6
  · have hq : qa = qb := by omega
    by_cases hle : b ≤ a
    · left
      have hlt : a - b < 2 * m := by
        have : a < b + 2 * m := by rw [har, hbr, hq]; omega
        omega
      have hsub : a + 7 * m - b = 7 * m + (a - b) := by omega
      rw [hsub, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
      exact hlt
    · right
      have hlt : b - a < 2 * m := by
        have : b < a + 2 * m := by rw [har, hbr, hq]; omega
        omega
      have hsub : b + 7 * m - a = 7 * m + (b - a) := by omega
      rw [hsub, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
      exact hlt
  · -- qa ≡ qb + 1 (mod 7)
    left
    by_cases hwrap : qa = qb + 1
    · have hle : b ≤ a := by rw [har, hbr, hwrap, mul_add, mul_one]; omega
      have hlt : a - b < 2 * m := by
        have : a < b + 2 * m := by rw [har, hbr, hwrap, mul_add, mul_one]; omega
        omega
      have hsub : a + 7 * m - b = 7 * m + (a - b) := by omega
      rw [hsub, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
      exact hlt
    · have hq0 : qa = 0 := by omega
      have hq6 : qb = 6 := by omega
      have ha_eq : a = a % m := by rw [hq0] at har; linarith
      have hb_eq : b = 6 * m + b % m := by rw [hq6] at hbr; linarith
      have hsub_lt : a + 7 * m - b < 2 * m := by omega
      rw [Nat.mod_eq_of_lt (by omega)]; exact hsub_lt
  · -- qb ≡ qa + 1 (mod 7)
    right
    by_cases hwrap : qb = qa + 1
    · have hle : a ≤ b := by rw [har, hbr, hwrap, mul_add, mul_one]; omega
      have hlt : b - a < 2 * m := by
        have : b < a + 2 * m := by rw [har, hbr, hwrap, mul_add, mul_one]; omega
        omega
      have hsub : b + 7 * m - a = 7 * m + (b - a) := by omega
      rw [hsub, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
      exact hlt
    · have hq0 : qb = 0 := by omega
      have hq6 : qa = 6 := by omega
      have hb_eq : b = b % m := by rw [hq0] at hbr; linarith
      have ha_eq : a = 6 * m + a % m := by rw [hq6] at har; linarith
      have hsub_lt : b + 7 * m - a < 2 * m := by omega
      rw [Nat.mod_eq_of_lt (by omega)]; exact hsub_lt

/-- **Wedge D Theorem D4.1 (Kneser Universal Imperfection Ceiling — `Zero sorry`):**
For ALL `n ≥ 2 * r > 0`, `(n / r) / ⌊n / r⌋ < 3 / 2`! -/
theorem thmD4_kneser_imperfection_lt_three_halves (n r : ℕ) (hr : 0 < r) (hn : 2 * r ≤ n) :
    (n : ℝ) / ((r : ℝ) * ((n / r : ℕ) : ℝ)) < 3 / 2 := by
  set q := n / r
  have hq2 : 2 ≤ q := (Nat.le_div_iff_mul_le hr).mpr hn
  have hn_lt : n < (q + 1) * r := by
    have hdm := Nat.div_add_mod n r
    have hmod := Nat.mod_lt n hr
    change r * q + n % r = n at hdm
    nlinarith
  have hden_pos : (0 : ℝ) < (r : ℝ) * (q : ℝ) := by positivity
  rw [div_lt_iff₀ hden_pos]
  have hn_r : (n : ℝ) < ((q : ℝ) + 1) * (r : ℝ) := by exact_mod_cast hn_lt
  have hq_r : (2 : ℝ) ≤ (q : ℝ) := by exact_mod_cast hq2
  have hr_r : (0 : ℝ) < (r : ℝ) := by exact_mod_cast hr
  nlinarith

/-- **Wedge D Theorem D6.2 (Exact `COP(α)` Dual-KKT Void Barrier Identity — `Zero sorry`):**
For ANY independent set `I ⊆ (Fin d → ZMod 7)` of `C₇^d`, the exact sum of the dual field
`(L_α^{(d)} 1_I)(x)` over all void vertices `x ∉ I` equals `|I| * ((1 + 2 * α)^d - 1)`. -/
theorem thmD6_void_barrier_identity (d : ℕ) (α : ℝ)
    (I : Finset (Fin d → ZMod 7))
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7))) :
    (∑ x ∈ Finset.univ \ I, ∑ y ∈ I, c7KernelPow α d x y) =
      (I.card : ℝ) * ((1 + 2 * α) ^ d - 1) := by
  have hrow_1d : ∀ b : ZMod 7, (∑ a : ZMod 7, c7Kernel α a b) = 1 + 2 * α := by
    intro b
    have h1 : (∑ a : ZMod 7, c7Kernel α a b) = ∑ a : ZMod 7, c7Kernel α b a * 1 := by
      refine Finset.sum_congr rfl fun a _ => by rw [c7Kernel_symm, mul_one]
    rw [h1, c7Kernel_sum_1d]; ring
  have hrow_d : ∀ y : Fin d → ZMod 7, (∑ x : Fin d → ZMod 7, c7KernelPow α d x y) = (1 + 2 * α) ^ d := by
    intro y
    simp only [c7KernelPow]
    rw [← Fintype.prod_sum (fun i a => c7Kernel α a (y i))]
    simp_rw [hrow_1d]
    simp
  have htot : (∑ x : Fin d → ZMod 7, ∑ y ∈ I, c7KernelPow α d x y) = (I.card : ℝ) * (1 + 2 * α) ^ d := by
    rw [Finset.sum_comm]
    simp_rw [hrow_d, Finset.sum_const, nsmul_eq_mul]
  have honI : (∑ x ∈ I, ∑ y ∈ I, c7KernelPow α d x y) = (I.card : ℝ) := by
    have hdiag : ∀ x ∈ I, (∑ y ∈ I, c7KernelPow α d x y) = 1 := by
      intro x hx
      rw [Finset.sum_eq_single x]
      · simp [c7KernelPow, c7Kernel]
      · intro y hy hne
        have hnadj : ¬ (strongPowPi C7 d).Adj x y := hI hx hy hne.symm
        rw [strongPowPi_adj] at hnadj
        push Not at hnadj
        rcases hnadj hne.symm with ⟨i, hxi_ne, hxi_nadj⟩
        exact Finset.prod_eq_zero (Finset.mem_univ i) (by rw [c7Kernel, if_neg hxi_ne, if_neg hxi_nadj])
      · intro hnx; exact absurd hx hnx
    rw [Finset.sum_congr rfl hdiag, Finset.sum_const, nsmul_eq_mul, mul_one]
  have hsplit : (∑ x ∈ Finset.univ \ I, ∑ y ∈ I, c7KernelPow α d x y) +
      (∑ x ∈ I, ∑ y ∈ I, c7KernelPow α d x y) =
      ∑ x : Fin d → ZMod 7, ∑ y ∈ I, c7KernelPow α d x y := by
    rw [Finset.sum_sdiff (Finset.subset_univ I)]
  linarith

/-! ### End-to-End Machine-Checked `H_6` `k = 1` Record (`√10 < 319258/100000 ≤ Θ(C₇)`) -/

/-- Adjacency relation of Wedge D's minimal 6-state catalytic core `H_6` (`wd_c1_witness_k1_H6_minimal.json`). -/
def h6AdjBool (u v : Fin 6) : Bool :=
  match u.val, v.val with
  | 0, 1 | 1, 0 | 0, 3 | 3, 0 | 1, 4 | 4, 1 | 2, 5 | 5, 2 | 3, 5 | 5, 3 | 4, 5 | 5, 4 => true
  | _, _ => false

def graphH6 : SimpleGraph (Fin 6) where
  Adj u v := h6AdjBool u v = true
  symm := ⟨fun u v => by revert u v; decide⟩
  loopless := ⟨fun u => by revert u; decide⟩

/-- Exact `19` transition triples of `H_6` (`k = 1`, exact `ρ = (1 + √29)/2 = 3.19258240...`). -/
def h6TriplesList : List (Fin 6 × ZMod 7 × Fin 6) :=
  [ (0, 2, 2), (1, 1, 2), (2, 0, 4), (2, 1, 0), (2, 2, 4), (2, 3, 3),
    (2, 4, 1), (2, 5, 5), (2, 6, 0), (3, 3, 2), (4, 0, 2), (5, 0, 3),
    (5, 1, 4), (5, 2, 3), (5, 3, 1), (5, 4, 5), (5, 5, 0), (5, 6, 2),
    (5, 6, 4) ]

private def h6PairOk (e₁ e₂ : Fin 6 × ZMod 7 × Fin 6) : Bool :=
  if (e₁.1 == e₂.1 || !(h6AdjBool e₁.1 e₂.1)) && c7CloseBool e₁.2.1 e₂.2.1
  then e₁.2.2 != e₂.2.2 && !(h6AdjBool e₁.2.2 e₂.2.2)
  else true

private theorem h6_sound_check :
    h6TriplesList.Nodup ∧ h6TriplesList.Pairwise (fun e₁ e₂ => h6PairOk e₁ e₂ = true) := by
  decide

private theorem h6PairOk_symm (a b : Fin 6 × ZMod 7 × Fin 6) :
    h6PairOk a b = true → h6PairOk b a = true := by
  have h1 : ∀ u v : Fin 6, (u == v || !(h6AdjBool u v)) = (v == u || !(h6AdjBool v u)) := by decide
  have h2 : ∀ x y : ZMod 7, c7CloseBool x y = c7CloseBool y x := by decide
  have h3 : ∀ u v : Fin 6, (u != v && !(h6AdjBool u v)) = (v != u && !(h6AdjBool v u)) := by decide
  intro h
  dsimp only [h6PairOk] at h ⊢
  rwa [h1 b.1 a.1, h2 b.2.1 a.2.1, h3 b.2.2 a.2.2]

def h6Automaton : CatalyticAutomaton C7 (Fin 6) where
  H := graphH6
  edges := { e | e ∈ h6TriplesList }
  sound := by
    intro e₁ e₂ he₁ he₂ hne hstart hconf
    have hrel := pairwise_mem_symm h6_sound_check.2 h6PairOk_symm he₁ he₂ hne
    have hs : (e₁.1 == e₂.1 || !(h6AdjBool e₁.1 e₂.1)) = true := by
      rcases hstart with h | ⟨_, hna⟩
      · simp [h]
      · have : h6AdjBool e₁.1 e₂.1 = false := Bool.eq_false_iff.mpr hna
        simp [this]
    have hc : c7CloseBool e₁.2.1 e₂.2.1 = true := (c7CloseBool_iff _ _).mpr hconf
    dsimp only [h6PairOk] at hrel
    simp only [hs, hc, Bool.and_self, ↓reduceIte, Bool.and_eq_true, bne_iff_ne,
      Bool.not_eq_true'] at hrel
    exact ⟨hrel.1, ⟨hrel.1, by simp [graphH6, hrel.2]⟩⟩

def h6Mat (u v : Fin 6) : ℕ :=
  (h6TriplesList.filter fun e => decide (e.1 = u ∧ e.2.2 = v)).length

def h6MatPow : ℕ → Fin 6 → Fin 6 → ℕ
  | 0, u, v => if u = v then 1 else 0
  | n + 1, u, v => ∑ w : Fin 6, h6Mat u w * h6MatPow n w v

def h6CWVec : Fin 6 → ℕ := ![100000, 100000, 319258, 100000, 100000, 419258]

private theorem h6_cw_step :
    ∀ u : Fin 6, 319258 * h6CWVec u ≤ 100000 * ∑ v : Fin 6, h6Mat u v * h6CWVec v := by
  decide

private theorem h6_prim3 : ∀ u v : Fin 6, 1 ≤ h6MatPow 3 u v := by
  decide

private theorem h6_cw_pow (m : ℕ) :
    ∀ u : Fin 6, 319258 ^ m * h6CWVec u ≤ 100000 ^ m * ∑ v : Fin 6, h6MatPow m u v * h6CWVec v := by
  induction m with
  | zero =>
    intro u; simp [h6MatPow]
  | succ m ih =>
    intro u
    calc
      319258 ^ (m + 1) * h6CWVec u = 319258 ^ m * (319258 * h6CWVec u) := by ring
      _ ≤ 319258 ^ m * (100000 * ∑ w : Fin 6, h6Mat u w * h6CWVec w) :=
        Nat.mul_le_mul_left _ (h6_cw_step u)
      _ = 100000 * ∑ w : Fin 6, h6Mat u w * (319258 ^ m * h6CWVec w) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun w _ => by ring
      _ ≤ 100000 * ∑ w : Fin 6, h6Mat u w * (100000 ^ m * ∑ v : Fin 6, h6MatPow m w v * h6CWVec v) :=
        Nat.mul_le_mul_left _ (Finset.sum_le_sum fun w _ => Nat.mul_le_mul_left _ (ih w))
      _ = 100000 ^ (m + 1) * ∑ v : Fin 6, h6MatPow (m + 1) u v * h6CWVec v := by
        simp only [h6MatPow, Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun v _ => ?_
        refine Finset.sum_congr rfl fun w _ => by ring

private theorem h6_matPow_add (a b : ℕ) (u v : Fin 6) :
    h6MatPow (a + b) u v = ∑ w : Fin 6, h6MatPow a u w * h6MatPow b w v := by
  induction a generalizing u with
  | zero => simp [h6MatPow]
  | succ a ih =>
    rw [Nat.succ_add]
    simp only [h6MatPow]
    simp_rw [ih, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun z _ => ?_
    refine Finset.sum_congr rfl fun w _ => by ring

private theorem h6_diag_lower (m : ℕ) :
    319258 ^ m * 100000 ≤ 419258 * 100000 ^ m * h6MatPow (m + 3) 0 0 := by
  have hcw := h6_cw_pow m 0
  have hv0 : h6CWVec 0 = 100000 := rfl
  rw [hv0] at hcw
  have hmax : ∀ v : Fin 6, h6CWVec v ≤ 419258 := by decide
  have hsum_le : (∑ v : Fin 6, h6MatPow m 0 v * h6CWVec v) ≤ 419258 * h6MatPow (m + 3) 0 0 := by
    rw [h6_matPow_add m 3 0 0, Finset.mul_sum]
    refine Finset.sum_le_sum fun v _ => ?_
    have h1 : 1 ≤ h6MatPow 3 v 0 := h6_prim3 v 0
    calc
      h6MatPow m 0 v * h6CWVec v ≤ h6MatPow m 0 v * 419258 := Nat.mul_le_mul_left _ (hmax v)
      _ = 419258 * (h6MatPow m 0 v * 1) := by ring
      _ ≤ 419258 * (h6MatPow m 0 v * h6MatPow 3 v 0) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h1)
  calc
    319258 ^ m * 100000 ≤ 100000 ^ m * ∑ v : Fin 6, h6MatPow m 0 v * h6CWVec v := hcw
    _ ≤ 100000 ^ m * (419258 * h6MatPow (m + 3) 0 0) := Nat.mul_le_mul_left _ hsum_le
    _ = 419258 * 100000 ^ m * h6MatPow (m + 3) 0 0 := by ring

private def h6ValidW (n : ℕ) (u v : Fin 6) : Finset (Fin n → Fin 6 × ZMod 7 × Fin 6) :=
  (Fintype.piFinset fun _ => h6TriplesList.toFinset).filter fun f =>
    (if h : 0 < n then (f ⟨0, h⟩).1 = u else u = v) ∧
    (∀ i : Fin n, (if h : i.val + 1 < n then (f ⟨i.val + 1, h⟩).1 = (f i).2.2 else (f i).2.2 = v))

private theorem h6ValidW_card (n : ℕ) (u v : Fin 6) :
    (h6ValidW n u v).card = h6MatPow n u v := by
  have hmat_eq : ∀ u' v' : Fin 6,
      (h6TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v').card = h6Mat u' v' := by
    intro u' v'
    dsimp [h6Mat]
    have heq : (h6TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v') =
        (h6TriplesList.filter fun e => decide (e.1 = u' ∧ e.2.2 = v')).toFinset := by
      ext e; simp
    rw [heq]
    exact List.toFinset_card_of_nodup (h6_sound_check.1.filter _)
  induction n generalizing u v with
  | zero =>
    simp only [h6MatPow]
    by_cases huv : u = v
    · subst huv
      have h1 : h6ValidW 0 u u = Finset.univ := by
        ext f; simp [h6ValidW]
      rw [if_pos rfl, h1, Finset.card_univ]; simp
    · have h0 : h6ValidW 0 u v = ∅ := by
        ext f; simp [h6ValidW, huv]
      rw [if_neg huv, h0, Finset.card_empty]
  | succ n ih =>
    simp only [h6MatPow]
    simp_rw [← hmat_eq, ← ih, ← Finset.card_product, ← Finset.card_sigma]
    refine Finset.card_bij
      (fun f _ => ⟨(f 0).2.2, (f 0, fun i : Fin n => f i.succ)⟩)
      ?_ ?_ ?_
    · intro f hf
      simp only [h6ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, h6ValidW, Fintype.mem_piFinset]
      refine ⟨⟨hf.1 0, ?_, by simp⟩, fun i => hf.1 i.succ, ?_, ?_⟩
      · have h0 := hf.2.1
        simp only [Nat.succ_pos, ↓reduceDIte] at h0
        exact h0
      · by_cases hn : 0 < n
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0
          have h1 : (0 : ℕ) + 1 < n + 1 := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0
          exact h0
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0
          have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0
          exact h0
      · intro i
        have hi := hf.2.2 i.succ
        by_cases h1 : i.val + 1 < n
        · have h2 : i.succ.val + 1 < n + 1 := by simp; omega
          simp only [h1, ↓reduceDIte]
          simp only [h2, ↓reduceDIte] at hi
          exact hi
        · have h2 : ¬ (i.succ.val + 1 < n + 1) := by simp; omega
          simp only [h1, ↓reduceDIte]
          simp only [h2, ↓reduceDIte] at hi
          exact hi
    · intro f₁ _ f₂ _ heq
      have hp := eq_of_heq (Sigma.mk.inj_iff.mp heq).2
      have h0 := congrArg Prod.fst hp
      have ht := congrArg Prod.snd hp
      funext i
      refine Fin.cases h0 (fun j => congrFun ht j) i
    · intro ⟨w, ⟨e0, g⟩⟩ hmem
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, h6ValidW, Fintype.mem_piFinset] at hmem
      rcases hmem with ⟨⟨he0, he0u, he0w⟩, ⟨hg1, hg_st, hg_ch⟩⟩
      refine ⟨Fin.cons e0 g, ?_, ?_⟩
      · simp only [h6ValidW, Finset.mem_filter, Fintype.mem_piFinset]
        refine ⟨fun i => Fin.cases he0 hg1 i, by simp [he0u], fun i => ?_⟩
        refine Fin.cases ?_ (fun j => ?_) i
        · by_cases hn : 0 < n
          · have h1 : (0 : ℕ) + 1 < n + 1 := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st
            exact hg_st.trans he0w.symm
          · have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st
            exact he0w.trans hg_st
        · have hj := hg_ch j
          by_cases h1 : j.val + 1 < n
          · have h2 : j.succ.val + 1 < n + 1 := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]
            simp only [h1, ↓reduceDIte] at hj
            exact hj
          · have h2 : ¬ (j.succ.val + 1 < n + 1) := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]
            simp only [h1, ↓reduceDIte] at hj
            exact hj
      · apply Sigma.ext
        · simp [he0w]
        · apply heq_of_eq
          apply Prod.ext
          · simp
          · funext j; simp

private theorem h6_matPow_le_indepNum (d : ℕ) :
    h6MatPow d 0 0 ≤ (strongPowPi C7 d).indepNum := by
  let emit : (Fin d → Fin 6 × ZMod 7 × Fin 6) → (Fin d → ZMod 7) := fun f i => (f i).2.1
  let toCW : ∀ f ∈ h6ValidW d 0 0, ClosedWalk h6Automaton 0 d := fun f hf =>
    { state := fun j => if h : j.val < d then (f ⟨j.val, h⟩).1 else 0
      sym := emit f
      start_eq := by
        simp only [h6ValidW, Finset.mem_filter] at hf
        by_cases hd : 0 < d
        · have h0 := hf.2.1
          simp only [hd, ↓reduceDIte] at h0
          simp [hd, h0]
        · simp [hd]
      end_eq := by simp
      step_mem := fun i => by
        simp only [h6ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
        have h1 : (if h : i.castSucc.val < d then (f ⟨i.castSucc.val, h⟩).1 else 0) = (f i).1 := by
          simp [i.isLt]
        have h2 : (if h : i.succ.val < d then (f ⟨i.succ.val, h⟩).1 else 0) = (f i).2.2 := by
          have hi := hf.2.2 i
          by_cases hlt : i.val + 1 < d
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]
            simp only [hlt, ↓reduceDIte] at hi
            exact hi
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]
            simp only [hlt, ↓reduceDIte] at hi
            exact hi.symm
        rw [h1, h2]
        exact List.mem_toFinset.mp (hf.1 i) }
  have hconf_eq : ∀ f₁ (hf₁ : f₁ ∈ h6ValidW d 0 0), ∀ f₂ (hf₂ : f₂ ∈ h6ValidW d 0 0),
      (∀ i : Fin d, emit f₁ i = emit f₂ i ∨ C7.Adj (emit f₁ i) (emit f₂ i)) → f₁ = f₂ := by
    intro f₁ hf₁ f₂ hf₂ hconf
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable h6Automaton 0 d
      (toCW f₁ hf₁) (toCW f₂ hf₂) hconf
    simp only [h6ValidW, Finset.mem_filter] at hf₁ hf₂
    funext i
    have h1 : (f₁ i).1 = (f₂ i).1 := by
      have h := congrFun hst i.castSucc
      simpa [toCW, i.isLt] using h
    have h2 : (f₁ i).2.2 = (f₂ i).2.2 := by
      have h := congrFun hst i.succ
      have hi1 := hf₁.2.2 i; have hi2 := hf₂.2.2 i
      by_cases hlt : i.val + 1 < d
      · simp only [toCW, Fin.val_succ, hlt, ↓reduceDIte] at h
        simp only [hlt, ↓reduceDIte] at hi1 hi2
        rw [← hi1, ← hi2]; exact h
      · simp only [hlt, ↓reduceDIte] at hi1 hi2
        exact hi1.trans hi2.symm
    exact Prod.ext h1 (Prod.ext (congrFun hsym i) h2)
  let S := (h6ValidW d 0 0).image emit
  have hScard : S.card = (h6ValidW d 0 0).card := by
    apply Finset.card_image_of_injOn
    intro f₁ hf₁ f₂ hf₂ heq
    exact hconf_eq f₁ hf₁ f₂ hf₂ fun i => Or.inl (congrFun heq i)
  have hSind : (strongPowPi C7 d).IsIndepSet (S : Set _) := by
    intro x hx y hy hxy hadj
    simp only [Finset.mem_coe, S, Finset.mem_image] at hx hy
    rcases hx with ⟨f₁, hf₁, rfl⟩
    rcases hy with ⟨f₂, hf₂, rfl⟩
    have hconf := (strongPowPi_adj C7 d (emit f₁) (emit f₂)).mp hadj |>.2
    exact hxy (congrArg emit (hconf_eq f₁ hf₁ f₂ hf₂ hconf))
  rw [← h6ValidW_card d 0 0, ← hScard]
  exact hSind.card_le_indepNum

/-- **END-TO-END MACHINE-CHECKED `H_6` `k = 1` RECORD (`Zero sorry`):**
From the raw `19` triples of `wd_c1_witness_k1_H6_minimal.json`, proves
`√10 < 319258 / 100000 ≤ Θ(C₇)` purely in the Lean 4 kernel! -/
theorem thmD5_h6_k1_record_certified :
    Real.sqrt 10 < (319258 : ℝ) / 100000 ∧
      (319258 : ℝ) / 100000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  constructor
  · have hsq : Real.sqrt 10 ^ 2 < ((319258 : ℝ) / 100000) ^ 2 := by
      rw [Real.sq_sqrt (by norm_num)]; norm_num
    nlinarith [Real.sqrt_nonneg 10]
  · set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
    have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
    set lam : ℝ := (319258 : ℝ) / 100000
    have hlam_pos : 0 < lam := by norm_num [lam]
    by_contra hlt
    push Not at hlt
    set q : ℝ := Θ / lam
    have hq_nn : 0 ≤ q := div_nonneg hΘ_nn hlam_pos.le
    have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hlt
    have hbound : ∀ m : ℕ, (100000 : ℝ) / 419258 ≤ Θ ^ 3 * q ^ m := by
      intro m
      have hα_ge : h6MatPow (m + 3) 0 0 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum := by
        rw [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi]
        exact h6_matPow_le_indepNum (m + 3)
      have hα_le_Θ : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum : ℕ) : ℝ) ≤ Θ ^ (m + 3) := by
        have hd_pos : 0 < m + 3 := by omega
        have hd_rpos : (0 : ℝ) < ((m + 3 : ℕ) : ℝ) := Nat.cast_pos.mpr hd_pos
        have hmem : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum : ℕ) : ℝ) ^
            (1 / ((m + 3 : ℕ) : ℝ)) ≤ Θ := by
          rw [← strongPow_indepNum_eq_pi]
          exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨m + 3, hd_pos, rfl⟩
        have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hd_rpos.le
        rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hd_rpos.ne',
            Real.rpow_one, Real.rpow_natCast] at hpow
        exact hpow
      have hcw_r : (319258 : ℝ) ^ m * 100000 ≤
          419258 * (100000 : ℝ) ^ m * (h6MatPow (m + 3) 0 0 : ℝ) := by
        exact_mod_cast h6_diag_lower m
      have hdiv : (100000 : ℝ) / 419258 * lam ^ m ≤ Θ ^ 3 * Θ ^ m := by
        have h1 : (100000 : ℝ) / 419258 * lam ^ m ≤ (h6MatPow (m + 3) 0 0 : ℝ) := by
          rw [show lam ^ m = (319258 : ℝ) ^ m / (100000 : ℝ) ^ m from div_pow _ _ _]
          rw [show (100000 : ℝ) / 419258 * ((319258 : ℝ) ^ m / (100000 : ℝ) ^ m) =
              ((319258 : ℝ) ^ m * 100000) / (419258 * (100000 : ℝ) ^ m) by ring]
          exact (div_le_iff₀ (by positivity)).mpr (by linarith [hcw_r])
        have h2 : (h6MatPow (m + 3) 0 0 : ℝ) ≤ Θ ^ (m + 3) :=
          (Nat.cast_le.mpr hα_ge).trans hα_le_Θ
        rw [pow_add, mul_comm (Θ ^ m)] at h2
        exact h1.trans h2
      rw [show q ^ m = Θ ^ m / lam ^ m from div_pow _ _ _,
          show Θ ^ 3 * (Θ ^ m / lam ^ m) = (Θ ^ 3 * Θ ^ m) / lam ^ m by ring]
      exact (le_div_iff₀ (pow_pos hlam_pos m)).mpr hdiv
    have htend : Filter.Tendsto (fun m : ℕ => Θ ^ 3 * q ^ m) Filter.atTop (nhds 0) := by
      simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul (Θ ^ 3)
    have hev := (tendsto_order.mp htend).2 ((100000 : ℝ) / 419258) (by norm_num)
    rw [Filter.eventually_atTop] at hev
    rcases hev with ⟨m₀, hm₀⟩
    linarith [hbound m₀, hm₀ m₀ le_rfl]

/-! ## Section 6: Strictly Non-Circular Falsifiable Cycle 2 Open Lemmas (`2` finite/falsifiable `sorry`s) -/

/-- **Cycle 2 Falsifiable Target 2A (Finite `2,401`-Vertex Question on `C₇ᶜ ⊠ C₇³`):**
Does there exist an independent set `S₁ ∈ I(C₇ᶜ ⊠ C₇³)` whose slice-dot product against
the verified `367`-IS profile `c = [55, 51, 53, 52, 48, 57, 51]` exceeds `3,903`
(`> 3.2588400662^7`)? This is a **strictly finite, decidable** combinatorial question
(falsifiable by CP-SAT on `2,401` vertices), NOT a circular restatement of `Wave 26`. -/
theorem open_target_2A_c7c_c7pow3 :
    let c_prof : ZMod 7 → ℕ := ![55, 51, 53, 52, 48, 57, 51]
    ∃ S₁ : Finset (ZMod 7 × (Fin 3 → ZMod 7)),
      (∀ p₁ ∈ S₁, ∀ p₂ ∈ S₁, p₁ ≠ p₂ →
        (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
        ∃ j : Fin 3, p₁.2 j ≠ p₂.2 j ∧ ¬ C7.Adj (p₁.2 j) (p₂.2 j)) ∧
      3904 ≤ ∑ u : ZMod 7, (S₁.filter fun p => p.1 = u).card * c_prof u := by
  sorry

/-- **Cycle 2 Falsifiable Target B4 (Wedge B Chord Conjecture):**
Does PSD-critical catalysis (`w_{u₁}^{⊗a} ⊗ w₁^{⊗b}`) remain bounded by `C · ϑ^a · Θ^b`?
Falsified immediately if ANY `a ≥ 2` yields `κ_a = (1 / μ_{a,1}) / ϑ^a > 3.2588400662`! -/
theorem open_conj_B4_chord :
    ∃ C : ℝ, 0 < C ∧ ∀ (a b : ℕ) (p : (Fin a → ZMod 7) × (Fin b → ZMod 7) → ℝ),
      (∀ x, 0 ≤ p x) → (∑ x, p x) = 1 →
      1 ≤ C * lovaszThetaC7 ^ a * shannonCapacity (SimpleGraph.cycleGraph 7) ^ b *
        ∑ x, ∑ y, c7KernelPow (1 / (2 * Real.cos (Real.pi / 7))) a x.1 y.1 *
          c7KernelPow 1 b x.2 y.2 * p x * p y := by
  sorry

end Stage19C1Proto
