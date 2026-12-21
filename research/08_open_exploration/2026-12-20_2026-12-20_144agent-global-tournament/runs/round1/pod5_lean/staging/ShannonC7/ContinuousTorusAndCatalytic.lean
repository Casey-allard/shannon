import ShannonC7.ComplementDuality

/-!
# Continuous 7-Torus Equivalence, Rational-Grid Rigidity, and Exact Catalytic Capacities

This module formalizes two structural pillars from Milestone M15:

1. **Exact Continuous `7`-Torus Equivalence & Rational-Grid Rigidity (`circ7m`):**
   - Defines the rational-grid circulant conflict graph `circ7m m : SimpleGraph (Fin (7 * m))`
     where distinct `u, v` are adjacent iff `min (u - v).val (v - u).val ≤ 2 * m - 1`.
   - Constructs the induced embedding `cycle7EmbedCirc7m : cycleGraph 7 ↪g circ7m m` (`k ↦ k * m`)
     and the spanning-subgraph inclusion `C7 ⊠ (⊤ : SimpleGraph (Fin m)) →g circ7m m`.
   - Proves for every `m ≥ 1` and every `d : ℕ`:
     - `circ7m_pow_indepNum_eq`: `α((circ7m m)^⊠d) = α(C₇^⊠d)`.
     - `circ7m_shannonCapacity_eq`: `Θ(circ7m m) = Θ(C₇)`.
     - `circ7m_lovasz_upper`: `Θ(circ7m m) ≤ lovaszThetaC7` via `LovaszCert.ofSpanningSubgraph`.
   - Proves the **Continuous Real `7`-Torus Theorem** on `[0, 7)^d` with open-`2` periodic cube
     conflict (`∀ i, torus7Dist (x i) (y i) < 2`): any finite conflict-free set `S` satisfies
     `S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum`, and the bound is achieved
     (`continuous_torus7_exact_equivalence`).

2. **Exact Catalytic Capacity `Θ(C₇ ⊠ C₇ᶜ) = 7` & Verified Catalytic Separations:**
   - `c7_prod_compl_shannonCapacity_eq_seven`: `shannonCapacity (cycleGraph 7 ⊠ (cycleGraph 7)ᶜ) = 7`.
   - `alpha_c7_prod_compl_sq_eq_fourteen`:
     `(cycleGraph 7 ⊠ ((cycleGraph 7)ᶜ ⊠ (cycleGraph 7)ᶜ)).indepNum = 14`.
   - `alpha_c7_prod_c9_ge_thirteen`: `13 ≤ (cycleGraph 7 ⊠ cycleGraph 9).indepNum`.
   - `alpha_c7_pow3_prod_c5_ge_seventythree`:
     `73 ≤ ((strongPowPi (cycleGraph 7) 3) ⊠ cycleGraph 5).indepNum`.
-/

namespace ShannonC7

open scoped BigOperators

/-! ## 1. Rational-Grid Circulant `circ7m m` & Spanning-Subgraph Sandwich -/

/-- Cyclic `L₁`-distance on `Fin n`. -/
def finCyclicDist {n : ℕ} (a b : Fin n) : ℕ :=
  min (a - b).val (b - a).val

/-- Rational-grid conflict graph on `Fin (7 * m)`: distinct vertices are adjacent iff their
cyclic distance mod `7 * m` is at most `2 * m - 1`. -/
def circ7m (m : ℕ) : SimpleGraph (Fin (7 * m)) where
  Adj u v := u ≠ v ∧ finCyclicDist u v ≤ 2 * m - 1
  symm := ⟨by
    intro u v ⟨hne, hdist⟩
    refine ⟨hne.symm, ?_⟩
    simpa only [finCyclicDist, min_comm] using hdist⟩
  loopless := ⟨fun _ ⟨hne, _⟩ => hne rfl⟩

@[simp]
theorem circ7m_adj (m : ℕ) (u v : Fin (7 * m)) :
    (circ7m m).Adj u v ↔ u ≠ v ∧ finCyclicDist u v ≤ 2 * m - 1 :=
  Iff.rfl

instance instDecidableRelCirc7m (m : ℕ) : DecidableRel (circ7m m).Adj :=
  fun u v => inferInstanceAs (Decidable (u ≠ v ∧ finCyclicDist u v ≤ 2 * m - 1))

private lemma zmod7_sub_val_cases (a b : ZMod 7) :
    (b.val ≤ a.val → (a - b).val = a.val - b.val) ∧
      (a.val < b.val → (a - b).val = 7 + a.val - b.val) := by
  revert a b
  decide

private lemma zmod7_adj_iff_cyclicDist (a b : ZMod 7) :
    C7.Adj a b ↔ a ≠ b ∧ cyclicDist 7 a b ≤ 1 := by
  revert a b
  decide

private lemma zmod7_eq_or_adj_iff_cyclicDist (a b : ZMod 7) :
    (a = b ∨ C7.Adj a b) ↔ cyclicDist 7 a b ≤ 1 := by
  revert a b
  decide

private lemma fin_mul_m_sub_val (m : ℕ) (hm : 0 < m) (a b : ZMod 7) :
    let fa : Fin (7 * m) := ⟨a.val * m, Nat.mul_lt_mul_of_pos_right a.val_lt hm⟩
    let fb : Fin (7 * m) := ⟨b.val * m, Nat.mul_lt_mul_of_pos_right b.val_lt hm⟩
    (fa - fb).val = (a - b).val * m := by
  intro fa fb
  rcases zmod7_sub_val_cases a b with ⟨hle, hgt⟩
  by_cases hba : b.val ≤ a.val
  · have hsub_eq : (a - b).val = a.val - b.val := hle hba
    have hle_fin : fb ≤ fa := Nat.mul_le_mul_right m hba
    rw [Fin.coe_sub_iff_le.mpr hle_fin, hsub_eq, Nat.sub_mul]
  · have hab : a.val < b.val := Nat.lt_of_not_le hba
    have hsub_eq : (a - b).val = 7 + a.val - b.val := hgt hab
    have hlt_fin : fa < fb := Nat.mul_lt_mul_of_pos_right hab hm
    rw [Fin.coe_sub_iff_lt.mpr hlt_fin, hsub_eq, Nat.sub_mul, Nat.add_mul]

/-- Induced graph embedding `C7 ↪g circ7m m` given by `a ↦ a.val * m`. -/
def c7EmbedCirc7m (m : ℕ) (hm : 0 < m) : C7 ↪g circ7m m where
  toFun := fun a => ⟨a.val * m, Nat.mul_lt_mul_of_pos_right a.val_lt hm⟩
  inj' := by
    intro a b hab
    have hval : a.val * m = b.val * m := congrArg Fin.val hab
    exact ZMod.val_injective 7 (Nat.eq_of_mul_eq_mul_right hm hval)
  map_rel_iff' := by
    intro a b
    have hne_iff :
        (⟨a.val * m, Nat.mul_lt_mul_of_pos_right a.val_lt hm⟩ : Fin (7 * m)) ≠
          ⟨b.val * m, Nat.mul_lt_mul_of_pos_right b.val_lt hm⟩ ↔ a ≠ b := by
      constructor
      · intro h hab
        exact h (by subst hab; rfl)
      · intro h hab
        exact h (ZMod.val_injective 7 (Nat.eq_of_mul_eq_mul_right hm (congrArg Fin.val hab)))
    have hdist_eq :
        finCyclicDist
            (⟨a.val * m, Nat.mul_lt_mul_of_pos_right a.val_lt hm⟩ : Fin (7 * m))
            ⟨b.val * m, Nat.mul_lt_mul_of_pos_right b.val_lt hm⟩ =
          cyclicDist 7 a b * m := by
      simp only [finCyclicDist, cyclicDist, fin_mul_m_sub_val m hm]
      rcases le_total (a - b).val (b - a).val with h | h
      · have hm_le : (a - b).val * m ≤ (b - a).val * m := Nat.mul_le_mul_right m h
        rw [min_eq_left hm_le, min_eq_left h]
      · have hm_le : (b - a).val * m ≤ (a - b).val * m := Nat.mul_le_mul_right m h
        rw [min_eq_right hm_le, min_eq_right h]
    have hbound_iff : cyclicDist 7 a b * m ≤ 2 * m - 1 ↔ cyclicDist 7 a b ≤ 1 := by
      constructor
      · intro h
        by_contra hgt
        have h2 : 2 ≤ cyclicDist 7 a b := Nat.lt_of_not_le hgt
        have h2m : 2 * m ≤ cyclicDist 7 a b * m := Nat.mul_le_mul_right m h2
        omega
      · intro h
        calc cyclicDist 7 a b * m ≤ 1 * m := Nat.mul_le_mul_right m h
          _ = m := one_mul m
          _ ≤ 2 * m - 1 := by omega
    simp only [Function.Embedding.coeFn_mk, circ7m_adj, hne_iff, hdist_eq, hbound_iff]
    exact (zmod7_adj_iff_cyclicDist a b).symm

/-- Induced graph embedding `SimpleGraph.cycleGraph 7 ↪g circ7m m`. -/
def cycle7EmbedCirc7m (m : ℕ) (hm : 0 < m) : SimpleGraph.cycleGraph 7 ↪g circ7m m :=
  c7IsoCycleGraph.symm.toRelEmbedding.trans (c7EmbedCirc7m m hm)

/-- Canonical bijection `(ZMod 7 × Fin m) ≃ Fin (7 * m)` given by `(k, r) ↦ k.val * m + r.val`. -/
def c7ProdFinEquivFin (m : ℕ) (hm : 0 < m) : (ZMod 7 × Fin m) ≃ Fin (7 * m) where
  toFun := fun p => ⟨p.1.val * m + p.2.val, by
    have hk : p.1.val ≤ 6 := Nat.lt_succ_iff.mp p.1.val_lt
    nlinarith [p.2.isLt]⟩
  invFun := fun u =>
    (((u.val / m : ℕ) : ZMod 7), ⟨u.val % m, Nat.mod_lt u.val hm⟩)
  left_inv := by
    intro ⟨k, r⟩
    ext
    · simp only
      rw [Nat.add_comm (k.val * m) r.val, Nat.add_mul_div_right _ _ hm,
        Nat.div_eq_of_lt r.isLt, zero_add, ZMod.natCast_zmod_val]
    · simp only
      rw [Nat.mul_comm k.val m, Nat.mul_add_mod, Nat.mod_eq_of_lt r.isLt]
  right_inv := by
    intro u
    have hdiv_lt : u.val / m < 7 := Nat.div_lt_of_lt_mul (by linarith [u.isLt])
    have hcast : ((u.val / m : ℕ) : ZMod 7).val = u.val / m := ZMod.val_natCast_of_lt hdiv_lt
    ext
    simp only [hcast]
    rw [Nat.mul_comm (u.val / m) m, Nat.div_add_mod]

private lemma zmod7_sub_eq_one_cases (k₁ k₂ : ZMod 7) (h : (k₁ - k₂).val = 1) :
    (k₂.val < 6 ∧ k₁.val = k₂.val + 1) ∨ (k₂.val = 6 ∧ k₁.val = 0) := by
  revert k₁ k₂ h
  decide

private lemma c7ProdFin_sub_val_le_of_sub_le_one (m : ℕ) (hm : 0 < m)
    {k₁ k₂ : ZMod 7} {r₁ r₂ : Fin m}
    (hle : (k₁ = k₂ ∧ r₂.val ≤ r₁.val) ∨ (k₁ - k₂).val = 1) :
    (c7ProdFinEquivFin m hm (k₁, r₁) - c7ProdFinEquivFin m hm (k₂, r₂)).val ≤ 2 * m - 1 := by
  rcases hle with ⟨rfl, hr⟩ | hk1
  · have hle_fin : c7ProdFinEquivFin m hm (k₁, r₂) ≤ c7ProdFinEquivFin m hm (k₁, r₁) :=
      Nat.add_le_add_left hr _
    rw [Fin.coe_sub_iff_le.mpr hle_fin]
    change (k₁.val * m + r₁.val) - (k₁.val * m + r₂.val) ≤ 2 * m - 1
    have hr1 : r₁.val < m := r₁.isLt
    omega
  · rcases zmod7_sub_eq_one_cases k₁ k₂ hk1 with ⟨_, hk_eq⟩ | ⟨hk2, hk1_0⟩
    · have hle_fin : c7ProdFinEquivFin m hm (k₂, r₂) ≤ c7ProdFinEquivFin m hm (k₁, r₁) := by
        change k₂.val * m + r₂.val ≤ k₁.val * m + r₁.val
        rw [hk_eq, Nat.add_mul, one_mul]
        have hr2 : r₂.val < m := r₂.isLt
        omega
      rw [Fin.coe_sub_iff_le.mpr hle_fin]
      change k₁.val * m + r₁.val - (k₂.val * m + r₂.val) ≤ 2 * m - 1
      rw [hk_eq, Nat.add_mul, one_mul]
      have hr1 : r₁.val < m := r₁.isLt
      have hr2 : r₂.val < m := r₂.isLt
      omega
    · have hlt_fin : c7ProdFinEquivFin m hm (k₁, r₁) < c7ProdFinEquivFin m hm (k₂, r₂) := by
        change k₁.val * m + r₁.val < k₂.val * m + r₂.val
        rw [hk1_0, hk2, zero_mul, zero_add]
        have hr1 : r₁.val < m := r₁.isLt
        omega
      rw [Fin.coe_sub_iff_lt.mpr hlt_fin]
      change 7 * m + (k₁.val * m + r₁.val) - (k₂.val * m + r₂.val) ≤ 2 * m - 1
      rw [hk1_0, hk2, zero_mul, zero_add]
      have hr1 : r₁.val < m := r₁.isLt
      have hr2 : r₂.val < m := r₂.isLt
      omega

/-- Spanning-subgraph edge inclusion: `C₇ ⊠ K_m` embeds as a spanning subgraph of `circ7m m`
under `c7ProdFinEquivFin m hm`. -/
theorem c7ProdTop_adj_imp_circ7m (m : ℕ) (hm : 0 < m) (x y : ZMod 7 × Fin m)
    (hadj : (C7 ⊠ (⊤ : SimpleGraph (Fin m))).Adj x y) :
    (circ7m m).Adj (c7ProdFinEquivFin m hm x) (c7ProdFinEquivFin m hm y) := by
  rcases x with ⟨k₁, r₁⟩
  rcases y with ⟨k₂, r₂⟩
  rcases hadj with ⟨hne, hk_or, _⟩
  refine ⟨(c7ProdFinEquivFin m hm).injective.ne hne, ?_⟩
  have hdist1 : cyclicDist 7 k₁ k₂ ≤ 1 := (zmod7_eq_or_adj_iff_cyclicDist k₁ k₂).mp hk_or
  rcases min_le_iff.mp hdist1 with hk12 | hk21
  · by_cases heq : k₁ = k₂
    · rcases le_total r₂.val r₁.val with hr | hr
      · exact min_le_of_left_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inl ⟨heq, hr⟩))
      · exact min_le_of_right_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inl ⟨heq.symm, hr⟩))
    · have hk1 : (k₁ - k₂).val = 1 := by
        have hne0 : (k₁ - k₂).val ≠ 0 := fun h0 =>
          heq (sub_eq_zero.mp (ZMod.val_injective 7 (h0.trans ZMod.val_zero.symm)))
        omega
      exact min_le_of_left_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inr hk1))
  · by_cases heq : k₂ = k₁
    · rcases le_total r₁.val r₂.val with hr | hr
      · exact min_le_of_right_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inl ⟨heq, hr⟩))
      · exact min_le_of_left_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inl ⟨heq.symm, hr⟩))
    · have hk1 : (k₂ - k₁).val = 1 := by
        have hne0 : (k₂ - k₁).val ≠ 0 := fun h0 =>
          heq (sub_eq_zero.mp (ZMod.val_injective 7 (h0.trans ZMod.val_zero.symm)))
        omega
      exact min_le_of_right_le (c7ProdFin_sub_val_le_of_sub_le_one m hm (Or.inr hk1))

/-- Spanning-subgraph complement homomorphism `(circ7m m)ᶜ →g C7ᶜ`. -/
def circ7mComplHomC7 (m : ℕ) (hm : 0 < m) : (circ7m m)ᶜ →g C7ᶜ where
  toFun := fun u => ((c7ProdFinEquivFin m hm).symm u).1
  map_rel' := by
    intro u v ⟨hne, hnadj⟩
    let e := c7ProdFinEquivFin m hm
    let p := e.symm u
    let q := e.symm v
    have hpq_ne : p ≠ q := fun h => hne (e.symm.injective h)
    have hnadj_prod : ¬ (C7 ⊠ (⊤ : SimpleGraph (Fin m))).Adj p q := by
      intro hadj
      have hcirc := c7ProdTop_adj_imp_circ7m m hm p q hadj
      simp only [p, q, e, Equiv.apply_symm_apply] at hcirc
      exact hnadj hcirc
    have hk_ne : p.1 ≠ q.1 := by
      intro heq
      apply hnadj_prod
      refine ⟨hpq_ne, Or.inl heq, ?_⟩
      by_cases hr : p.2 = q.2
      · exact absurd (Prod.ext heq hr) hpq_ne
      · exact Or.inr hr
    refine ⟨hk_ne, fun hC7 => hnadj_prod ⟨hpq_ne, Or.inr hC7, ?_⟩⟩
    by_cases hr : p.2 = q.2
    · exact Or.inl hr
    · exact Or.inr hr

/-- Complement homomorphism induced by any graph embedding `G ↪g H`. -/
def embeddingComplHom {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ↪g H) : Gᶜ →g Hᶜ where
  toFun := e
  map_rel' := by
    intro a b ⟨hne, hnadj⟩
    exact ⟨e.injective.ne hne, fun hadj => hnadj (e.map_rel_iff.mp hadj)⟩

/-- Monotonicity of `α(G^⊠d)` under complement homomorphisms `Gᶜ →g Hᶜ` for ALL `d : ℕ`. -/
theorem strongPowPi_indepNum_le_of_complHom {V W : Type*} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (f : Gᶜ →g Hᶜ) (d : ℕ) :
    (strongPowPi G d).indepNum ≤ (strongPowPi H d).indepNum := by
  classical
  obtain ⟨S, hS_indep, hS_card⟩ := (strongPowPi G d).exists_isNIndepSet_indepNum
  let g : (Fin d → V) → (Fin d → W) := fun x i => f (x i)
  have hg_inj : Set.InjOn g (S : Set (Fin d → V)) := by
    intro x hx y hy hxy
    by_contra hne
    have hnot : ¬ (strongPowPi G d).Adj x y := fun hadj => hS_indep hx hy hne hadj
    rw [strongPowPi_adj] at hnot
    push Not at hnot
    obtain ⟨i, hi_ne, hi_nadj⟩ := hnot hne
    have hHcompl : Hᶜ.Adj (f (x i)) (f (y i)) := f.map_rel ⟨hi_ne, hi_nadj⟩
    exact hHcompl.1 (congr_fun hxy i)
  have hg_indep :
      (strongPowPi H d).IsIndepSet ((S.image g : Finset (Fin d → W)) : Set (Fin d → W)) := by
    intro a ha b hb hab hHadjs
    simp only [Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
    rcases ha with ⟨x, hx, rfl⟩
    rcases hb with ⟨y, hy, rfl⟩
    have hxy_ne : x ≠ y := fun h => hab (congrArg g h)
    have hnot : ¬ (strongPowPi G d).Adj x y := fun hadj => hS_indep hx hy hxy_ne hadj
    rw [strongPowPi_adj] at hnot
    obtain ⟨i, hi_ne, hi_nadj⟩ := by push Not at hnot; exact hnot hxy_ne
    have hHcompl : Hᶜ.Adj (f (x i)) (f (y i)) := f.map_rel ⟨hi_ne, hi_nadj⟩
    rcases hHadjs.2 i with heq | hadj
    · exact hHcompl.1 heq
    · exact hHcompl.2 hadj
  calc (strongPowPi G d).indepNum
      = S.card := hS_card.symm
    _ = (S.image g).card := (Finset.card_image_of_injOn hg_inj).symm
    _ ≤ (strongPowPi H d).indepNum := hg_indep.card_le_indepNum

/-- Exact rational-grid independence-number invariance: for every `m ≥ 1` and every `d`,
`α(G(7m, 2m-1)^⊠d) = α(C₇^⊠d)`. -/
theorem circ7m_pow_indepNum_eq (m d : ℕ) (hm : 0 < m) :
    (strongPowPi (circ7m m) d).indepNum =
      (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
  have hle :
      (strongPowPi (circ7m m) d).indepNum ≤
        (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
    rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
    exact strongPowPi_indepNum_le_of_complHom (circ7mComplHomC7 m hm) d
  have hge :
      (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum ≤
        (strongPowPi (circ7m m) d).indepNum :=
    strongPowPi_indepNum_le_of_complHom (embeddingComplHom (cycle7EmbedCirc7m m hm)) d
  exact le_antisymm hle hge

/-- Exact rational-grid Shannon capacity invariance: `Θ(circ7m m) = Θ(C₇)` for every `m ≥ 1`. -/
theorem circ7m_shannonCapacity_eq (m : ℕ) (hm : 0 < m) :
    shannonCapacity (circ7m m) = shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hset : shannonSet (circ7m m) = shannonSet (SimpleGraph.cycleGraph 7) := by
    rw [shannonSet_eq_pi, shannonSet_eq_pi]
    ext x
    simp only [Set.mem_setOf_eq, circ7m_pow_indepNum_eq m _ hm]
  rw [shannonCapacity, shannonCapacity, hset]

/-! ## 2. Lovász Upper-Bound Invariance via Spanning-Subgraph Certificate -/

/-- Transport a `LovaszCert` along a spanning-subgraph bijection `e : V ≃ W`
satisfying `∀ u v, G.Adj u v → H.Adj (e u) (e v)`. -/
def LovaszCert.ofSpanningSubgraph {V W : Type*} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} {β : ℝ}
    (cert : LovaszCert G β) (e : V ≃ W)
    (hspan : ∀ u v : V, G.Adj u v → H.Adj (e u) (e v)) :
    LovaszCert H β where
  W := Matrix.of fun i j => cert.W (e.symm i) (e.symm j)
  hβ := cert.hβ
  symm := Matrix.IsSymm.ext fun i j => by
    simp only [Matrix.of_apply, cert.symm.apply]
  diag_le_one := fun i => cert.diag_le_one (e.symm i)
  nonadj_zero := fun i j hij hnadj => by
    simp only [Matrix.of_apply]
    have hij' : e.symm i ≠ e.symm j := e.symm.injective.ne hij
    have hnadj' : ¬ G.Adj (e.symm i) (e.symm j) := by
      intro hG
      have hH := hspan _ _ hG
      simp only [Equiv.apply_symm_apply] at hH
      exact hnadj hH
    exact cert.nonadj_zero (e.symm i) (e.symm j) hij' hnadj'
  psd := by
    apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
    · exact Matrix.isHermitian_iff_isSymm.mpr
        (Matrix.IsSymm.ext fun i j => by
          simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul,
            cert.symm.apply])
    · intro x
      let y : V → ℝ := fun u => x (e u)
      have hquad :
          star x ⬝ᵥ
              (Matrix.of (fun i j => cert.W (e.symm i) (e.symm j)) -
                β • Matrix.of (fun _ _ : W => (1 : ℝ))).mulVec x =
            star y ⬝ᵥ (cert.W - β • Matrix.of (fun _ _ : V => (1 : ℝ))).mulVec y := by
        simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Matrix.sub_apply,
          Matrix.smul_apply, Matrix.of_apply, smul_eq_mul, mul_one, Finset.mul_sum]
        rw [← Equiv.sum_comp e]
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [← Equiv.sum_comp e]
        refine Finset.sum_congr rfl fun v _ => ?_
        simp only [y, Equiv.symm_apply_apply]
      rw [hquad]
      exact cert.psd.dotProduct_mulVec_nonneg y

/-- Trivial Lovász certificate for the complete graph `⊤ : SimpleGraph (Fin m)` with `β = 1`. -/
def topLovaszCert (m : ℕ) : LovaszCert (⊤ : SimpleGraph (Fin m)) 1 where
  W := Matrix.of fun _ _ => (1 : ℝ)
  hβ := zero_lt_one
  symm := Matrix.IsSymm.ext fun _ _ => rfl
  diag_le_one := fun _ => le_rfl
  nonadj_zero := fun i j hij hnadj => absurd hij hnadj
  psd := by
    have hzero :
        Matrix.of (fun _ _ : Fin m => (1 : ℝ)) -
          (1 : ℝ) • Matrix.of (fun _ _ : Fin m => (1 : ℝ)) = 0 := by
      ext _ _
      simp
    rw [hzero]
    exact Matrix.PosSemidef.zero

/-- Explicit Lovász certificate for `circ7m m` (`m ≥ 1`) achieving `lovaszThetaC7`. -/
noncomputable def circ7mLovaszCert (m : ℕ) (hm : 0 < m) :
    LovaszCert (circ7m m) lovaszThetaC7⁻¹ :=
  let cProd : LovaszCert (C7 ⊠ (⊤ : SimpleGraph (Fin m))) lovaszThetaC7⁻¹ :=
    ((c7LovaszCert.ofSpanningSubgraph c7IsoCycleGraph.symm.toEquiv fun _ _ huv =>
      c7IsoCycleGraph.symm.map_rel_iff.mpr huv).prod (topLovaszCert m)).withBeta (mul_one _)
  cProd.ofSpanningSubgraph (c7ProdFinEquivFin m hm) (c7ProdTop_adj_imp_circ7m m hm)

/-- Lovász upper-bound invariance on all rational grids `circ7m m`:
`Θ(circ7m m) ≤ lovaszThetaC7` for every `m ≥ 1`. -/
theorem circ7m_lovasz_upper (m : ℕ) (hm : 0 < m) :
    shannonCapacity (circ7m m) ≤ lovaszThetaC7 := by
  have h := shannonCapacity_le_of_cert (circ7mLovaszCert m hm)
  rwa [inv_inv] at h

/-! ## 3. Continuous Real `7`-Torus Open-`2` Cube Equivalence -/

/-- Periodic distance on the circle `ℝ / 7ℤ`. -/
noncomputable def torus7Dist (a b : ℝ) : ℝ :=
  min |a - b| (7 - |a - b|)

/-- Membership in the fundamental cube `[0, 7)^d`. -/
def InTorus7Cube {d : ℕ} (x : Fin d → ℝ) : Prop :=
  ∀ i : Fin d, 0 ≤ x i ∧ x i < 7

/-- Open unit-radius (`L_∞ < 2`) conflict on the continuous `7`-torus. -/
def Torus7Conflict {d : ℕ} (x y : Fin d → ℝ) : Prop :=
  ∀ i : Fin d, torus7Dist (x i) (y i) < 2

/-- Valid finite packing of open-`2` cubes in `[0, 7)^d`. -/
def Torus7Packing {d : ℕ} (S : Finset (Fin d → ℝ)) : Prop :=
  (∀ x ∈ S, InTorus7Cube x) ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Torus7Conflict x y

private lemma zmod7_nat_eq_or_adj_cases {k₁ k₂ : ℕ} (hk₁ : k₁ < 7) (hk₂ : k₂ < 7)
    (h : (k₁ : ZMod 7) = (k₂ : ZMod 7) ∨ C7.Adj (k₁ : ZMod 7) (k₂ : ZMod 7)) :
    k₁ = k₂ ∨ k₂ = k₁ + 1 ∨ k₁ = k₂ + 1 ∨ (k₁ = 6 ∧ k₂ = 0) ∨ (k₁ = 0 ∧ k₂ = 6) := by
  have hfin : ∀ a b : Fin 7,
      ((a.val : ZMod 7) = (b.val : ZMod 7) ∨ C7.Adj (a.val : ZMod 7) (b.val : ZMod 7)) →
        a.val = b.val ∨ b.val = a.val + 1 ∨ a.val = b.val + 1 ∨
          (a.val = 6 ∧ b.val = 0) ∨ (a.val = 0 ∧ b.val = 6) := by
    decide
  exact hfin ⟨k₁, hk₁⟩ ⟨k₂, hk₂⟩ h

private lemma torus7Dist_lt_two_of_floor_eq_or_adj {a b : ℝ}
    (ha0 : 0 ≤ a) (ha7 : a < 7) (hb0 : 0 ≤ b) (hb7 : b < 7)
    (h : (Nat.floor a : ZMod 7) = (Nat.floor b : ZMod 7) ∨
      C7.Adj (Nat.floor a : ZMod 7) (Nat.floor b : ZMod 7)) :
    torus7Dist a b < 2 := by
  let ka : ℕ := Nat.floor a
  let kb : ℕ := Nat.floor b
  have hka_lt7 : ka < 7 := Nat.floor_lt ha0 |>.mpr (by norm_num [ha7])
  have hkb_lt7 : kb < 7 := Nat.floor_lt hb0 |>.mpr (by norm_num [hb7])
  have hka_le : (ka : ℝ) ≤ a := Nat.floor_le ha0
  have hka_upper : a < (ka : ℝ) + 1 := Nat.lt_floor_add_one a
  have hkb_le : (kb : ℝ) ≤ b := Nat.floor_le hb0
  have hkb_upper : b < (kb : ℝ) + 1 := Nat.lt_floor_add_one b
  rcases zmod7_nat_eq_or_adj_cases hka_lt7 hkb_lt7 h with
      heq | heq | heq | ⟨ha6, hb0'⟩ | ⟨ha0', hb6⟩
  · have hcast : (ka : ℝ) = (kb : ℝ) := by exact_mod_cast heq
    have habs : |a - b| < 2 := abs_lt.mpr ⟨by linarith, by linarith⟩
    exact lt_of_le_of_lt (min_le_left _ _) habs
  · have hcast : (kb : ℝ) = (ka : ℝ) + 1 := by exact_mod_cast heq
    have habs : |a - b| < 2 := abs_lt.mpr ⟨by linarith, by linarith⟩
    exact lt_of_le_of_lt (min_le_left _ _) habs
  · have hcast : (ka : ℝ) = (kb : ℝ) + 1 := by exact_mod_cast heq
    have habs : |a - b| < 2 := abs_lt.mpr ⟨by linarith, by linarith⟩
    exact lt_of_le_of_lt (min_le_left _ _) habs
  · have hka6 : (ka : ℝ) = 6 := by exact_mod_cast ha6
    have hkb0 : (kb : ℝ) = 0 := by exact_mod_cast hb0'
    have hpos : 0 ≤ a - b := by linarith
    have hlt2 : 7 - |a - b| < 2 := by
      rw [abs_of_nonneg hpos]
      linarith
    exact lt_of_le_of_lt (min_le_right _ _) hlt2
  · have hka0 : (ka : ℝ) = 0 := by exact_mod_cast ha0'
    have hkb6 : (kb : ℝ) = 6 := by exact_mod_cast hb6
    have hneg : a - b ≤ 0 := by linarith
    have hlt2 : 7 - |a - b| < 2 := by
      rw [abs_of_nonpos hneg]
      linarith
    exact lt_of_le_of_lt (min_le_right _ _) hlt2

/-- **Continuous Real `7`-Torus Upper Bound:** every finite open-`2` cube packing `S ⊆ [0, 7)^d`
has cardinality at most `α(C₇^⊠d)` (proved via coordinatewise `Nat.floor`). -/
theorem continuous_torus7_packing_le_indepNum {d : ℕ}
    {S : Finset (Fin d → ℝ)} (hS : Torus7Packing S) :
    S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
  classical
  let f : (Fin d → ℝ) → (Fin d → ZMod 7) := fun x i => (Nat.floor (x i) : ZMod 7)
  have hnonadj_coord : ∀ x ∈ S, ∀ y ∈ S, x ≠ y →
      ∃ i : Fin d, f x i ≠ f y i ∧ ¬ C7.Adj (f x i) (f y i) := by
    intro x hx y hy hxy
    have hno : ¬ Torus7Conflict x y := hS.2 x hx y hy hxy
    simp only [Torus7Conflict, not_forall, not_lt] at hno
    obtain ⟨i, hi⟩ := hno
    refine ⟨i, ?_⟩
    by_contra hbad
    have hbad' : f x i = f y i ∨ C7.Adj (f x i) (f y i) := by
      by_cases heq : f x i = f y i
      · exact Or.inl heq
      · exact Or.inr (by_contra fun hn => hbad ⟨heq, hn⟩)
    have hlt := torus7Dist_lt_two_of_floor_eq_or_adj
      (hS.1 x hx i).1 (hS.1 x hx i).2 (hS.1 y hy i).1 (hS.1 y hy i).2 hbad'
    linarith
  have hf_inj : Set.InjOn f (S : Set (Fin d → ℝ)) := by
    intro x hx y hy hxy
    by_contra hne
    obtain ⟨i, hi_ne, _⟩ := hnonadj_coord x hx y hy hne
    exact hi_ne (congr_fun hxy i)
  have hf_indep :
      (strongPowPi C7 d).IsIndepSet
        ((S.image f : Finset (Fin d → ZMod 7)) : Set (Fin d → ZMod 7)) := by
    intro a ha b hb hab hadj
    simp only [Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
    rcases ha with ⟨x, hx, rfl⟩
    rcases hb with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := fun h => hab (congrArg f h)
    obtain ⟨i, hi_ne, hi_nadj⟩ := hnonadj_coord x hx y hy hxy
    rcases hadj.2 i with hfi | hfi
    · exact hi_ne hfi
    · exact hi_nadj hfi
  rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
  calc S.card
      = (S.image f).card := (Finset.card_image_of_injOn hf_inj).symm
    _ ≤ (strongPowPi C7 d).indepNum := hf_indep.card_le_indepNum

private lemma zmod7_nonadj_dist_bounds {a b : ZMod 7} (hne : a ≠ b) (hnadj : ¬ C7.Adj a b) :
    (2 ≤ ((a.val : ℤ) - (b.val : ℤ)) ∧ ((a.val : ℤ) - (b.val : ℤ)) ≤ 5) ∨
      (2 ≤ ((b.val : ℤ) - (a.val : ℤ)) ∧ ((b.val : ℤ) - (a.val : ℤ)) ≤ 5) := by
  revert a b hne hnadj
  decide

/-- **Continuous Real `7`-Torus Exact Equivalence:** for every `d : ℕ`, the maximum cardinality
of a finite open-`2` cube packing in `[0, 7)^d` equals `α(C₇^⊠d)` exactly. -/
theorem continuous_torus7_exact_equivalence (d : ℕ) :
    (∃ S : Finset (Fin d → ℝ),
        Torus7Packing S ∧ S.card = (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum) ∧
      (∀ S : Finset (Fin d → ℝ),
        Torus7Packing S → S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum) := by
  refine ⟨?_, fun _ hS => continuous_torus7_packing_le_indepNum hS⟩
  obtain ⟨T, hT_indep, hT_card⟩ := (strongPowPi C7 d).exists_isNIndepSet_indepNum
  let emb : (Fin d → ZMod 7) → (Fin d → ℝ) := fun u i => ((u i).val : ℝ)
  have hemb_inj : Function.Injective emb := by
    intro u v huv
    ext i
    have hval : ((u i).val : ℝ) = ((v i).val : ℝ) := congr_fun huv i
    have hnat : (u i).val = (v i).val := by exact_mod_cast hval
    exact ZMod.val_injective 7 (by rw [hnat])
  refine ⟨T.image emb, ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · intro x hx i
      simp only [Finset.mem_image] at hx
      rcases hx with ⟨u, _, rfl⟩
      refine ⟨Nat.cast_nonneg _, ?_⟩
      exact Nat.cast_lt.mpr (u i).val_lt
    · intro x hx y hy hxy
      simp only [Finset.mem_image] at hx hy
      rcases hx with ⟨u, hu, rfl⟩
      rcases hy with ⟨v, hv, rfl⟩
      have huv : u ≠ v := fun h => hxy (congrArg emb h)
      have hnot : ¬ (strongPowPi C7 d).Adj u v := fun hadj => hT_indep hu hv huv hadj
      rw [strongPowPi_adj] at hnot
      push Not at hnot
      obtain ⟨i, hi_ne, hi_nadj⟩ := hnot huv
      simp only [Torus7Conflict, not_forall, not_lt]
      refine ⟨i, ?_⟩
      rcases zmod7_nonadj_dist_bounds hi_ne hi_nadj with ⟨h2, h5⟩ | ⟨h2, h5⟩
      · have h2r : (2 : ℝ) ≤ emb u i - emb v i := by
          change (2 : ℝ) ≤ ((u i).val : ℝ) - ((v i).val : ℝ)
          exact_mod_cast h2
        have h5r : emb u i - emb v i ≤ 5 := by
          change ((u i).val : ℝ) - ((v i).val : ℝ) ≤ 5
          exact_mod_cast h5
        have habs : |emb u i - emb v i| = emb u i - emb v i := abs_of_nonneg (by linarith)
        rw [torus7Dist, habs]
        exact le_min h2r (by linarith)
      · have h2r : (2 : ℝ) ≤ emb v i - emb u i := by
          change (2 : ℝ) ≤ ((v i).val : ℝ) - ((u i).val : ℝ)
          exact_mod_cast h2
        have h5r : emb v i - emb u i ≤ 5 := by
          change ((v i).val : ℝ) - ((u i).val : ℝ) ≤ 5
          exact_mod_cast h5
        have habs : |emb u i - emb v i| = emb v i - emb u i := by
          rw [abs_sub_comm]
          exact abs_of_nonneg (by linarith)
        rw [torus7Dist, habs]
        exact le_min h2r (by linarith)
  · rw [Finset.card_image_of_injective T hemb_inj, hT_card,
      cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]

/-! ## 4. Exact Catalytic Capacity `Θ(C₇ ⊠ C₇ᶜ) = 7` & Verified Separations -/

private theorem inv_add_inv_eq_aux :
    ∀ c : ℝ, 0 < c → c / (1 + c) = (1 + c⁻¹)⁻¹ := by
  intro c hc
  field_simp [hc.ne']
  ring

/-- Explicit Lovász certificate for `C₇ᶜ` matching `lovaszThetaC7Compl⁻¹`. -/
noncomputable def c7ComplLovaszCert :
    LovaszCert (SimpleGraph.cycleGraph 7)ᶜ lovaszThetaC7Compl⁻¹ :=
  (oddCycleComplLovaszCert 3 (by norm_num)).withBeta (by
    have hc_pos : 0 < Real.cos (Real.pi / 7) := by
      have hpi : 0 < Real.pi := Real.pi_pos
      exact Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    unfold lovaszThetaC7Compl
    norm_num
    exact inv_add_inv_eq_aux _ hc_pos)

/-- Exact Shannon capacity of the catalytic product `C₇ ⊠ C₇ᶜ`: `Θ(C₇ ⊠ C₇ᶜ) = 7`. -/
theorem c7_prod_compl_shannonCapacity_eq_seven :
    shannonCapacity (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) = 7 := by
  have hge : (7 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) :=
    c7_prod_compl_shannonCapacity_ge_seven
  let certProd :
      LovaszCert (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) (7 : ℝ)⁻¹ :=
    (c7LovaszCert.prod c7ComplLovaszCert).withBeta (by
      rw [← mul_inv, lovaszThetaC7_mul_compl])
  have hle : shannonCapacity (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) ≤ 7 := by
    have h := shannonCapacity_le_of_cert certProd
    rwa [inv_inv] at h
  exact le_antisymm hle hge

private lemma lovaszThetaC7_gt_33_div_10 : (33 : ℝ) / 10 < lovaszThetaC7 := by
  have hfac :
      ((33 : ℝ) / 10 - lovaszThetaC7) *
        (((33 : ℝ) / 10) ^ 2 + ((33 : ℝ) / 10) * lovaszThetaC7 + lovaszThetaC7 ^ 2 +
          7 * ((33 : ℝ) / 10 + lovaszThetaC7) - 49) =
        ((33 : ℝ) / 10) ^ 3 + 7 * ((33 : ℝ) / 10) ^ 2 - 49 * ((33 : ℝ) / 10) + 49 := by
    linear_combination -lovaszThetaC7_cubic
  have hpos :
      0 < ((33 : ℝ) / 10) ^ 2 + ((33 : ℝ) / 10) * lovaszThetaC7 + lovaszThetaC7 ^ 2 +
        7 * ((33 : ℝ) / 10 + lovaszThetaC7) - 49 := by
    nlinarith [lovaszThetaC7_gt_three]
  have hneg :
      ((33 : ℝ) / 10) ^ 3 + 7 * ((33 : ℝ) / 10) ^ 2 - 49 * ((33 : ℝ) / 10) + 49 < 0 := by
    norm_num
  nlinarith [hfac, hpos, hneg]

/-- Exact independence number `α(C₇ ⊠ C₇ᶜ ⊠ C₇ᶜ) = 14` (via diagonal `7 * 2` lower bound and
Kronecker Lovász product upper bound `< 15`). -/
theorem alpha_c7_prod_compl_sq_eq_fourteen :
    (SimpleGraph.cycleGraph 7 ⊠
      ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum = 14 := by
  let certTriple := c7LovaszCert.prod (c7ComplLovaszCert.prod c7ComplLovaszCert)
  have hle_real :
      ((SimpleGraph.cycleGraph 7 ⊠
          ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum : ℝ) ≤
        (lovaszThetaC7⁻¹ * (lovaszThetaC7Compl⁻¹ * lovaszThetaC7Compl⁻¹))⁻¹ :=
    certTriple.indepNum_le
  have hval_lt :
      (lovaszThetaC7⁻¹ * (lovaszThetaC7Compl⁻¹ * lovaszThetaC7Compl⁻¹))⁻¹ < 15 := by
    have hinv :
        (lovaszThetaC7⁻¹ * (lovaszThetaC7Compl⁻¹ * lovaszThetaC7Compl⁻¹))⁻¹ =
          7 * lovaszThetaC7Compl := by
      simp only [mul_inv, inv_inv, ← mul_assoc, lovaszThetaC7_mul_compl]
    have hlt : 7 * lovaszThetaC7Compl < 15 := by
      have htheta_pos : 0 < lovaszThetaC7 := lt_trans (by norm_num) lovaszThetaC7_gt_three
      have hmul : 7 * lovaszThetaC7Compl = 49 / lovaszThetaC7 := by
        have hcomp : lovaszThetaC7Compl = 7 / lovaszThetaC7 :=
          eq_div_of_mul_eq htheta_pos.ne' (by rw [mul_comm]; exact lovaszThetaC7_mul_compl)
        rw [hcomp]
        ring
      rw [hmul, div_lt_iff₀ htheta_pos]
      linarith [lovaszThetaC7_gt_33_div_10]
    rwa [hinv]
  have hle14 :
      (SimpleGraph.cycleGraph 7 ⊠
        ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum ≤ 14 := by
    have hlt15 :
        ((SimpleGraph.cycleGraph 7 ⊠
          ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum : ℝ) < 15 :=
      lt_of_le_of_lt hle_real hval_lt
    have hlt_nat :
        (SimpleGraph.cycleGraph 7 ⊠
          ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum < 15 := by
      exact_mod_cast hlt15
    omega
  have hcompl_ge2 : 2 ≤ (SimpleGraph.cycleGraph 7)ᶜ.indepNum := by
    have hpw : ([(0 : Fin 7), (1 : Fin 7)] : List (Fin 7)).Pairwise
        (fun u v => ¬ (SimpleGraph.cycleGraph 7)ᶜ.Adj u v) := by
      decide
    exact length_le_indepNum_of_list (by decide : ([(0 : Fin 7), (1 : Fin 7)]).Nodup) hpw
  have hge14 :
      14 ≤ (SimpleGraph.cycleGraph 7 ⊠
        ((SimpleGraph.cycleGraph 7)ᶜ ⊠ (SimpleGraph.cycleGraph 7)ᶜ)).indepNum := by
    have hprod_ge :
        (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ).indepNum *
            (SimpleGraph.cycleGraph 7)ᶜ.indepNum ≤
          ((SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) ⊠
            (SimpleGraph.cycleGraph 7)ᶜ).indepNum :=
      indepNum_mul_le _ _
    rw [iso_indepNum_eq (strongProdAssoc _ _ _)] at hprod_ge
    have h72 : 14 ≤
        (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ).indepNum *
          (SimpleGraph.cycleGraph 7)ᶜ.indepNum :=
      Nat.mul_le_mul indepNum_c7_prod_compl_ge_seven hcompl_ge2
    exact h72.trans hprod_ge
  omega

private def c7ProdC9Witness13 : List (Fin 7 × Fin 9) :=
  [(0, 2), (1, 0), (2, 3), (2, 5), (2, 7), (3, 0), (4, 3),
   (4, 5), (4, 7), (5, 1), (6, 4), (6, 6), (6, 8)]

/-- Verified catalytic separation `α(C₇ ⊠ C₉) ≥ 13 > 3 * 4 = 12`. -/
theorem alpha_c7_prod_c9_ge_thirteen :
    13 ≤ (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 9).indepNum :=
  length_le_indepNum_of_list
    (by decide : c7ProdC9Witness13.Nodup)
    (by decide : c7ProdC9Witness13.Pairwise
      (fun u v => ¬ (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 9).Adj u v))

private abbrev VertC7Pow3C5 := ZMod 7 × ZMod 7 × ZMod 7 × Fin 5

private def adjC7Pow3C5Bool (u v : VertC7Pow3C5) : Bool :=
  (u != v) &&
    (u.1 == v.1 || u.1 - v.1 == 1 || v.1 - u.1 == 1) &&
    (u.2.1 == v.2.1 || u.2.1 - v.2.1 == 1 || v.2.1 - u.2.1 == 1) &&
    (u.2.2.1 == v.2.2.1 || u.2.2.1 - v.2.2.1 == 1 || v.2.2.1 - u.2.2.1 == 1) &&
    (u.2.2.2 == v.2.2.2 || (u.2.2.2 - v.2.2.2).val == 1 || (v.2.2.2 - u.2.2.2).val == 1)

private def toStrongProdC7Pow3C5 (u : VertC7Pow3C5) : StrongPowV (ZMod 7) 3 × Fin 5 :=
  ((u.1, u.2.1, u.2.2.1, PUnit.unit), u.2.2.2)

private lemma toStrongProdC7Pow3C5_inj : Function.Injective toStrongProdC7Pow3C5 := by
  rintro ⟨a₁, b₁, c₁, r₁⟩ ⟨a₂, b₂, c₂, r₂⟩ h
  simp only [toStrongProdC7Pow3C5, Prod.mk.injEq] at h
  rcases h with ⟨⟨rfl, rfl, rfl, _⟩, rfl⟩
  rfl

private lemma fin5_adj_iff (a b : Fin 5) :
    (SimpleGraph.cycleGraph 5).Adj a b ↔ (a - b).val = 1 ∨ (b - a).val = 1 := by
  revert a b
  decide

private lemma c7_bool_adj_of_eq_or_adj {a b : ZMod 7} (h : a = b ∨ C7.Adj a b) :
    (a == b || a - b == 1 || b - a == 1) = true := by
  rcases h with rfl | hC7
  · simp
  · rcases hC7 with h1 | h2
    · simp only [Bool.or_eq_true, beq_iff_eq]
      exact Or.inl (Or.inr h1)
    · simp only [Bool.or_eq_true, beq_iff_eq]
      exact Or.inr h2

private lemma fin5_bool_adj_of_eq_or_adj {a b : Fin 5}
    (h : a = b ∨ (SimpleGraph.cycleGraph 5).Adj a b) :
    (a == b || (a - b).val == 1 || (b - a).val == 1) = true := by
  rcases h with rfl | hC5
  · simp
  · rw [fin5_adj_iff] at hC5
    simp only [Bool.or_eq_true, beq_iff_eq]
    rcases hC5 with h1 | h2
    · exact Or.inl (Or.inr h1)
    · exact Or.inr h2

private lemma adjC7Pow3C5Bool_sound {u v : VertC7Pow3C5} (hfalse : adjC7Pow3C5Bool u v = false) :
    ¬ (strongPow C7 3 ⊠ SimpleGraph.cycleGraph 5).Adj
        (toStrongProdC7Pow3C5 u) (toStrongProdC7Pow3C5 v) := by
  intro hadj
  rcases u with ⟨a₁, b₁, c₁, r₁⟩
  rcases v with ⟨a₂, b₂, c₂, r₂⟩
  rcases hadj with ⟨hne, h3, h5⟩
  have hne_uv : (a₁, b₁, c₁, r₁) ≠ (a₂, b₂, c₂, r₂) := fun h => hne (congrArg toStrongProdC7Pow3C5 h)
  have hb_ne : ((a₁, b₁, c₁, r₁) != (a₂, b₂, c₂, r₂)) = true := bne_iff_ne.mpr hne_uv
  have hc1 : (a₁ == a₂ || a₁ - a₂ == 1 || a₂ - a₁ == 1) = true := by
    apply c7_bool_adj_of_eq_or_adj
    rcases h3 with heq | ⟨_, h1, _⟩
    · exact Or.inl (congrArg Prod.fst heq)
    · exact h1
  have hc2 : (b₁ == b₂ || b₁ - b₂ == 1 || b₂ - b₁ == 1) = true := by
    apply c7_bool_adj_of_eq_or_adj
    rcases h3 with heq | ⟨_, _, h2⟩
    · exact Or.inl (congrArg (fun x => x.2.1) heq)
    · rcases h2 with heq2 | ⟨_, hb, _⟩
      · exact Or.inl (congrArg Prod.fst heq2)
      · exact hb
  have hc3 : (c₁ == c₂ || c₁ - c₂ == 1 || c₂ - c₁ == 1) = true := by
    apply c7_bool_adj_of_eq_or_adj
    rcases h3 with heq | ⟨_, _, h2⟩
    · exact Or.inl (congrArg (fun x => x.2.2.1) heq)
    · rcases h2 with heq2 | ⟨_, _, h3'⟩
      · exact Or.inl (congrArg (fun x => x.2.1) heq2)
      · rcases h3' with heq3 | ⟨_, hc, _⟩
        · exact Or.inl (congrArg Prod.fst heq3)
        · exact hc
  have hc5 : (r₁ == r₂ || (r₁ - r₂).val == 1 || (r₂ - r₁).val == 1) = true :=
    fin5_bool_adj_of_eq_or_adj h5
  have htrue : adjC7Pow3C5Bool (a₁, b₁, c₁, r₁) (a₂, b₂, c₂, r₂) = true := by
    simp only [adjC7Pow3C5Bool, hb_ne, hc1, hc2, hc3, hc5, Bool.and_self]
  rw [htrue] at hfalse
  exact Bool.noConfusion hfalse

private def checkNodupVert : List VertC7Pow3C5 → Bool
  | [] => true
  | a :: tl => !(tl.elem a) && checkNodupVert tl

private lemma checkNodupVert_sound {l : List VertC7Pow3C5} (h : checkNodupVert l = true) :
    l.Nodup := by
  induction l with
  | nil => simp
  | cons a tl ih =>
    simp only [checkNodupVert, Bool.and_eq_true, Bool.not_eq_true'] at h
    rw [List.nodup_cons]
    refine ⟨?_, ih h.2⟩
    intro hmem
    have : tl.elem a = true := List.elem_eq_true_of_mem hmem
    rw [this] at h
    exact Bool.noConfusion h.1

private def checkPairwiseNoAdjBool : List VertC7Pow3C5 → Bool
  | [] => true
  | a :: tl => tl.all (fun b => !(adjC7Pow3C5Bool a b)) && checkPairwiseNoAdjBool tl

private lemma checkPairwiseNoAdjBool_sound {l : List VertC7Pow3C5}
    (h : checkPairwiseNoAdjBool l = true) :
    l.Pairwise (fun u v =>
      ¬ (strongPow C7 3 ⊠ SimpleGraph.cycleGraph 5).Adj
        (toStrongProdC7Pow3C5 u) (toStrongProdC7Pow3C5 v)) := by
  induction l with
  | nil => simp
  | cons a tl ih =>
    simp only [checkPairwiseNoAdjBool, Bool.and_eq_true, List.all_eq_true,
      Bool.not_eq_true'] at h
    rw [List.pairwise_cons]
    exact ⟨fun b hb => adjC7Pow3C5Bool_sound (h.1 b hb), ih h.2⟩

private def c7Pow3ProdC5Witness73 : List VertC7Pow3C5 :=
  [ (0, 0, 1, 3), (0, 1, 4, 3), (0, 1, 6, 4), (0, 3, 4, 2), (0, 3, 6, 3),
    (0, 4, 3, 4), (0, 5, 5, 4), (0, 6, 0, 0), (0, 6, 2, 1), (1, 0, 4, 0),
    (1, 1, 1, 0), (1, 1, 6, 1), (1, 2, 2, 2), (1, 2, 3, 0), (1, 3, 0, 1),
    (1, 3, 1, 4), (1, 3, 5, 0), (1, 4, 2, 1), (1, 5, 1, 3), (1, 5, 4, 1),
    (1, 5, 6, 2), (1, 6, 3, 3), (2, 0, 1, 3), (2, 0, 6, 3), (2, 1, 4, 2),
    (2, 2, 6, 3), (2, 3, 4, 2), (2, 4, 3, 4), (2, 5, 5, 4), (2, 6, 0, 0),
    (2, 6, 2, 1), (3, 0, 3, 4), (3, 0, 5, 0), (3, 1, 0, 0), (3, 1, 2, 1),
    (3, 2, 1, 3), (3, 2, 3, 4), (3, 2, 5, 0), (3, 3, 0, 0), (3, 4, 1, 3),
    (3, 4, 6, 2), (3, 5, 4, 2), (4, 0, 4, 2), (4, 1, 6, 2), (4, 2, 4, 2),
    (4, 3, 2, 1), (4, 4, 5, 4), (4, 5, 0, 0), (4, 5, 2, 1), (4, 5, 3, 4),
    (4, 6, 1, 3), (4, 6, 6, 2), (5, 0, 0, 0), (5, 0, 2, 1), (5, 1, 1, 3),
    (5, 1, 3, 4), (5, 1, 5, 4), (5, 2, 0, 0), (5, 3, 1, 3), (5, 3, 3, 4),
    (5, 3, 6, 2), (5, 4, 4, 2), (5, 6, 5, 4), (6, 1, 4, 1), (6, 1, 6, 2),
    (6, 2, 2, 1), (6, 3, 5, 0), (6, 4, 0, 0), (6, 4, 2, 1), (6, 5, 1, 3),
    (6, 6, 3, 4), (6, 6, 4, 1), (6, 6, 6, 2) ]

private theorem c7Pow3ProdC5Witness73_len : c7Pow3ProdC5Witness73.length = 73 := rfl
private theorem c7Pow3ProdC5Witness73_nodup_check :
    checkNodupVert c7Pow3ProdC5Witness73 = true := rfl
private theorem c7Pow3ProdC5Witness73_pw_check :
    checkPairwiseNoAdjBool c7Pow3ProdC5Witness73 = true := rfl

/-- Verified catalytic separation `α(C₇^⊠3 ⊠ C₅) ≥ 73 > 33 * 2 = 66` (and `> 7 * 10 = 70`). -/
theorem alpha_c7_pow3_prod_c5_ge_seventythree :
    73 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum := by
  have hiso :
      (strongPow C7 3 ⊠ SimpleGraph.cycleGraph 5) ≃g
        ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5) :=
    strongProdCongr
      ((strongPowCongr c7IsoCycleGraph 3).trans (strongPowEquivPi (SimpleGraph.cycleGraph 7) 3))
      (.refl)
  rw [← iso_indepNum_eq hiso]
  let mapped := c7Pow3ProdC5Witness73.map toStrongProdC7Pow3C5
  have hnodup : mapped.Nodup :=
    (checkNodupVert_sound c7Pow3ProdC5Witness73_nodup_check).map toStrongProdC7Pow3C5_inj
  have hpw : mapped.Pairwise
      (fun x y => ¬ (strongPow C7 3 ⊠ SimpleGraph.cycleGraph 5).Adj x y) :=
    (List.pairwise_map).mpr
      (checkPairwiseNoAdjBool_sound c7Pow3ProdC5Witness73_pw_check)
  have hle := length_le_indepNum_of_list hnodup hpw
  simpa [mapped, c7Pow3ProdC5Witness73_len] using hle

end ShannonC7
