/-
  Pure-kernel Lean 4 certification of the Wave 20 `d = 330` lower bound upgrading `J₃₀`
  via heterogeneous product `s2aProd R15_JJ_w2b R15_het_w2b` under non-uniform automorphisms
  `L = (T₄, T₄, T₃₂)`, `R = (T₅, T₅, T₃₂)` (`J30_out = 842,153,910,191,228` avoiding `R30L_w2b.P .N`),
  stacked with Wave 18 `J45_w18_out = 44,535,970,210,648,602,319,904`:
    `3258838605588745 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.Wave18Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Section 1: `T15_4432_pi_iso`, `T30_w20_pi_iso`, and `d15_JJ_4432` Distributions -/

def T15_4432_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=
  RelIso.trans (strongProdIsoAdd C7 10 5).symm
    (RelIso.trans (prodCongr T10_T4_pi_iso T32_pi_iso) (strongProdIsoAdd C7 10 5))

def T30_w20_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  RelIso.trans (strongProdIsoAdd C7 15 15).symm
    (RelIso.trans (prodCongr T15_4432_pi_iso T15_5532_pi_iso) (strongProdIsoAdd C7 15 15))

private theorem d5_T32_B5_hi_w20 : d5_T32_B5_val.v8 = 0 ∧ d5_T32_B5_val.v9 = 0 ∧ d5_T32_B5_val.v10 = 0 ∧ d5_T32_B5_val.v11 = 0 ∧
    d5_T32_B5_val.v12 = 0 ∧ d5_T32_B5_val.v13 = 0 ∧ d5_T32_B5_val.v14 = 0 ∧ d5_T32_B5_val.v15 = 0 := by decide
private theorem d5_T32_S5_hi_w20 : d5_T32_S5_val.v8 = 0 ∧ d5_T32_S5_val.v9 = 0 ∧ d5_T32_S5_val.v10 = 0 ∧ d5_T32_S5_val.v11 = 0 ∧
    d5_T32_S5_val.v12 = 0 ∧ d5_T32_S5_val.v13 = 0 ∧ d5_T32_S5_val.v14 = 0 ∧ d5_T32_S5_val.v15 = 0 := by decide
private theorem d5_T32_PH5_hi_w20 : d5_T32_PH5_val.v8 = 0 ∧ d5_T32_PH5_val.v9 = 0 ∧ d5_T32_PH5_val.v10 = 0 ∧ d5_T32_PH5_val.v11 = 0 ∧
    d5_T32_PH5_val.v12 = 0 ∧ d5_T32_PH5_val.v13 = 0 ∧ d5_T32_PH5_val.v14 = 0 ∧ d5_T32_PH5_val.v15 = 0 := by decide
private theorem d5_T32_PV5_hi_w20 : d5_T32_PV5_val.v8 = 0 ∧ d5_T32_PV5_val.v9 = 0 ∧ d5_T32_PV5_val.v10 = 0 ∧ d5_T32_PV5_val.v11 = 0 ∧
    d5_T32_PV5_val.v12 = 0 ∧ d5_T32_PV5_val.v13 = 0 ∧ d5_T32_PV5_val.v14 = 0 ∧ d5_T32_PV5_val.v15 = 0 := by decide
private theorem d5_T32_X05_hi_w20 : d5_T32_X05_val.v8 = 0 ∧ d5_T32_X05_val.v9 = 0 ∧ d5_T32_X05_val.v10 = 0 ∧ d5_T32_X05_val.v11 = 0 ∧
    d5_T32_X05_val.v12 = 0 ∧ d5_T32_X05_val.v13 = 0 ∧ d5_T32_X05_val.v14 = 0 ∧ d5_T32_X05_val.v15 = 0 := by decide
private theorem d5_T32_XH5_hi_w20 : d5_T32_XH5_val.v8 = 0 ∧ d5_T32_XH5_val.v9 = 0 ∧ d5_T32_XH5_val.v10 = 0 ∧ d5_T32_XH5_val.v11 = 0 ∧
    d5_T32_XH5_val.v12 = 0 ∧ d5_T32_XH5_val.v13 = 0 ∧ d5_T32_XH5_val.v14 = 0 ∧ d5_T32_XH5_val.v15 = 0 := by decide
private theorem d5_T32_XV5_hi_w20 : d5_T32_XV5_val.v8 = 0 ∧ d5_T32_XV5_val.v9 = 0 ∧ d5_T32_XV5_val.v10 = 0 ∧ d5_T32_XV5_val.v11 = 0 ∧
    d5_T32_XV5_val.v12 = 0 ∧ d5_T32_XV5_val.v13 = 0 ∧ d5_T32_XV5_val.v14 = 0 ∧ d5_T32_XV5_val.v15 = 0 := by decide
private theorem d5_T32_X15_hi_w20 : d5_T32_X15_val.v8 = 0 ∧ d5_T32_X15_val.v9 = 0 ∧ d5_T32_X15_val.v10 = 0 ∧ d5_T32_X15_val.v11 = 0 ∧
    d5_T32_X15_val.v12 = 0 ∧ d5_T32_X15_val.v13 = 0 ∧ d5_T32_X15_val.v14 = 0 ∧ d5_T32_X15_val.v15 = 0 := by decide

def d15_JJ_4432_B_val : Vec16 := ⟨0, 0, 0, 0, 0, 12075787, 0, 92, 0, 0, 34218054, 23690, 0, 17670, 161, 654985⟩
def d15_JJ_4432_O_val : Vec16 := ⟨0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 7728, 0, 1478296⟩
def d15_JJ_4432_H_val : Vec16 := ⟨0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 7728, 0, 1478296⟩
def d15_JJ_4432_V_val : Vec16 := ⟨0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 7728, 0, 1478296⟩
def d15_JJ_4432_N_val : Vec16 := ⟨0, 0, 0, 0, 0, 2564, 0, 0, 0, 0, 8754132, 0, 0, 0, 0, 26518562⟩
def d15_JJ_4432_A_val : Vec16 := ⟨0, 0, 0, 0, 0, 1518, 0, 0, 0, 0, 85292, 0, 0, 16, 0, 8093632⟩
def d15_JJ_4432_D_val : Vec16 := ⟨0, 0, 0, 0, 0, 1518, 0, 0, 0, 0, 424780, 0, 0, 12, 0, 5551717⟩
theorem d15_JJ_4432_B_val_eq : (lift15 d16_w2b_t4_R10A_B_val d5_T32_B5_val).add ((lift15 d16_w2b_t4_R10A_H_val d5_T32_XH5_val).add ((lift15 d16_w2b_t4_R10A_V_val d5_T32_XV5_val).add ((lift15 d16_w2b_t4_R10A_D_val d5_T32_PV5_val).add (lift15 d16_w2b_t4_R10A_A_val d5_T32_PH5_val)))) = d15_JJ_4432_B_val := by decide
theorem d15_JJ_4432_O_val_eq : (lift15 d16_w2b_t4_R10A_O_val d5_T32_X05_val).add (lift15 d16_w2b_t4_R10A_N_val d5_T32_S5_val) = d15_JJ_4432_O_val := by decide
theorem d15_JJ_4432_H_val_eq : (lift15 d16_w2b_t4_R10A_H_val d5_T32_X05_val).add (lift15 d16_w2b_t4_R10A_N_val d5_T32_PV5_val) = d15_JJ_4432_H_val := by decide
theorem d15_JJ_4432_V_val_eq : (lift15 d16_w2b_t4_R10A_V_val d5_T32_X05_val).add (lift15 d16_w2b_t4_R10A_N_val d5_T32_PH5_val) = d15_JJ_4432_V_val := by decide
theorem d15_JJ_4432_N_val_eq : (lift15 d16_w2b_t4_R10A_N_val d5_T32_X05_val).add (lift15 d16_w2b_t4_TJout_val d5_T32_X15_val) = d15_JJ_4432_N_val := by decide
theorem d15_JJ_4432_A_val_eq : (lift15 d16_w2b_t4_R10A_A_val d5_T32_X05_val).add (lift15 d16_w2b_t4_TJin_val d5_T32_XH5_val) = d15_JJ_4432_A_val := by decide
theorem d15_JJ_4432_D_val_eq : (lift15 d16_w2b_t4_R10A_D_val d5_T32_X05_val).add (lift15 d16_w2b_t4_TJin_val d5_T32_XV5_val) = d15_JJ_4432_D_val := by decide

private theorem map_toEquiv_eq_prodSet_w20 {dL dR : ℕ}
    (A : Finset (Fin dL → ZMod 7)) (B : Finset (Fin dR → ZMod 7)) :
    Finset.map (strongProdIsoAdd C7 dL dR).toEquiv.toEmbedding (A ×ˢ B) = prodSet A B := by
  rw [← prodSet_def]

private theorem R15_JJ_w2b_P_BOHV_eq_w20 :
    R15_JJ_w2b.P .B = prodSet (R10A.P .B) (baseR5.P .B) ∪ prodSet (R10A.P .H) (baseR5.P .D) ∪
        prodSet (R10A.P .V) (baseR5.P .A) ∪ prodSet (R10A.P .D) (baseR5.P .V) ∪
        prodSet (R10A.P .A) (baseR5.P .H) ∧
    R15_JJ_w2b.P .O = prodSet (R10A.P .O) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .O) ∧
    R15_JJ_w2b.P .H = prodSet (R10A.P .H) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .V) ∧
    R15_JJ_w2b.P .V = prodSet (R10A.P .V) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .H) := by
  rw [R15_JJ_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
    map_toEquiv_eq_prodSet_w20, inp10A_JJ_w2b_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T15_JJ_4432_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .B), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_B_val g := by
  have sL := R10A.hsep; have sR := baseR5.hsep
  have h12 := (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .D) (Or.inl (sL .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .A) (Or.inl (sL .B .V rfl)))
    (prodSet_sep (A₁ := R10A.P .H) (A₂ := R10A.P .V) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R10A.P .B) (A₂ := R10A.P .D) (Or.inr (sR .B .V rfl)))
    (prodSet_sep (A₁ := R10A.P .H) (A₂ := R10A.P .D) (Or.inr (sR .D .V rfl))))
    (prodSet_sep (B₁ := baseR5.P .A) (B₂ := baseR5.P .V) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R10A.P .B) (A₂ := R10A.P .A) (Or.inr (sR .B .H rfl)))
    (prodSet_sep (B₁ := baseR5.P .D) (B₂ := baseR5.P .H) (Or.inl (sL .H .A rfl))))
    (prodSet_sep (A₁ := R10A.P .V) (A₂ := R10A.P .A) (Or.inr (sR .A .H rfl))))
    (prodSet_sep (B₁ := baseR5.P .V) (B₂ := baseR5.P .H) (Or.inl (sL .D .A rfl)))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w20.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  simp only [T15_4432_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have m_B5 := piSet5_map_T32 t32B5_map_ok t32B5_card_eq
  have m_XH5 := piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq
  have m_XV5 := piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq
  have m_PV5 := piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq
  have m_PH5 := piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq
  rw [m_B5, m_XH5, m_XV5, m_PV5, m_PH5]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_B d5_T32_B5_val_eq d5_T32_B5_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_H d5_T32_XH5_val_eq d5_T32_XH5_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_V d5_T32_XV5_val_eq d5_T32_XV5_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_D d5_T32_PV5_val_eq d5_T32_PV5_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_A d5_T32_PH5_val_eq d5_T32_PH5_hi_w20 g,
      ← d15_JJ_4432_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_JJ_4432_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .O), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10A.hsep .O .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w20.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq; rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32S5_map_ok t32S5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_O d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T32_S5_val_eq d5_T32_S5_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_O_val_eq]

theorem sum_T15_JJ_4432_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .H), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10A.hsep .H .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w20.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq; rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_H d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T32_PV5_val_eq d5_T32_PV5_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_H_val_eq]

theorem sum_T15_JJ_4432_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .V), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10A.hsep .V .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w20.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq; rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_V d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T32_PH5_val_eq d5_T32_PH5_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_V_val_eq]

theorem sum_T15_JJ_4432_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .N), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_N_val g := by
  have hsep_jo : Sep (strongPowPi C7 10) J10w2b_out (R10A.P .N) := by
    rw [R10A_N_eq_R10_N]; exact J10w2b_out_sep_R10N
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl hsep_jo.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_JJ_w2b.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w20, inp10A_JJ_w2b_fields]
    rw [Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32X15_map_ok t32X15_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_out d5_T32_X15_val_eq d5_T32_X15_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_N_val_eq]

theorem sum_T15_JJ_4432_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .A), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_A_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hS : R15_JJ_w2b.P .A = prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w20, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_A d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_in d5_T32_XH5_val_eq d5_T32_XH5_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_A_val_eq]

theorem sum_T15_JJ_4432_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .D), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_4432_D_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hS : R15_JJ_w2b.P .D = prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w20, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_4432_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_D d5_T32_X05_val_eq d5_T32_X05_hi_w20 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_in d5_T32_XV5_val_eq d5_T32_XV5_hi_w20 g,
      ← vec16Eval_add, d15_JJ_4432_D_val_eq]

def d15JJ_4432Vec : Letter → Vec16
  | .B => d15_JJ_4432_B_val
  | .N => d15_JJ_4432_N_val
  | .A => d15_JJ_4432_A_val
  | .D => d15_JJ_4432_D_val
  | .O => d15_JJ_4432_O_val
  | .H => d15_JJ_4432_H_val
  | .V => d15_JJ_4432_V_val

theorem sum_T15_JJ_4432_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15JJ_4432Vec l) g := by
  cases l
  · exact sum_T15_JJ_4432_P_B g
  · exact sum_T15_JJ_4432_P_N g
  · exact sum_T15_JJ_4432_P_A g
  · exact sum_T15_JJ_4432_P_D g
  · exact sum_T15_JJ_4432_P_O g
  · exact sum_T15_JJ_4432_P_H g
  · exact sum_T15_JJ_4432_P_V g

/-! ### Section 2: `R30_w20`, `J30_w20`, `J30_w20_out` (`842,153,910,191,228`), and Sub-Blocks -/

@[irreducible] def R30_w20 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R15_JJ_w2b R15_het_w2b

theorem R30_w20_def : R30_w20 = s2aProd R15_JJ_w2b R15_het_w2b := by unfold R30_w20; rfl

theorem R30_w20_w :
    R30_w20.w .B = 2279024493546241 ∧ R30_w20.w .N = 1444806524461789 ∧
    R30_w20.w .A = 525046570217434 ∧ R30_w20.w .D = 473841852310826 ∧
    R30_w20.w .O = 176701951181856 ∧ R30_w20.w .H = 176701951181856 ∧ R30_w20.w .V = 176701951181856 := by
  have hw := w_s2aProd R15_JJ_w2b R15_het_w2b
  have hL := R15_JJ_w2b_w
  have hR := R15_het_w2b_w
  rw [hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R30_w20_def]; exact hw

private theorem R30_w20_P_BO_eq :
    R30_w20.P .B = prodSet (R15_JJ_w2b.P .B) (R15_het_w2b.P .B) ∪ prodSet (R15_JJ_w2b.P .H) (R15_het_w2b.P .D) ∪
        prodSet (R15_JJ_w2b.P .V) (R15_het_w2b.P .A) ∪ prodSet (R15_JJ_w2b.P .D) (R15_het_w2b.P .V) ∪
        prodSet (R15_JJ_w2b.P .A) (R15_het_w2b.P .H) ∧
    R30_w20.P .O = prodSet (R15_JJ_w2b.P .O) (R15_het_w2b.P .N) ∪ prodSet (R15_JJ_w2b.P .N) (R15_het_w2b.P .O) := by
  rw [R30_w20_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_w20]
  exact ⟨trivial, trivial⟩

@[irreducible] def J30_w20 : Finset (Fin 30 → ZMod 7) :=
  (R30_w20.P .B ∪ R30_w20.P .O).map T30_w20_pi_iso.toEquiv.toEmbedding

theorem J30_w20_indep : (strongPowPi C7 30).IsIndepSet (J30_w20 : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w20
  exact isIndepSet_map_iso T30_w20_pi_iso
    (isIndepSet_union_of_sep (R30_w20.hindep .B) (R30_w20.hindep .O) (R30_w20.hsep .B .O rfl))

theorem J30_w20_card : J30_w20.card = 2455726444728097 := by
  unfold J30_w20
  rw [Finset.card_map, Finset.card_union_of_disjoint (R30_w20.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R30_w20_w.1, R30_w20_w.2.2.2.2.1]

open Classical in
noncomputable def J30_w20_out : Finset (Fin 30 → ZMod 7) :=
  J30_w20.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J30_w20_in : Finset (Fin 30 → ZMod 7) :=
  J30_w20 \ J30_w20_out

open Classical in
theorem J30_w20_out_indep : (strongPowPi C7 30).IsIndepSet (J30_w20_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_w20_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_w20_in_indep : (strongPowPi C7 30).IsIndepSet (J30_w20_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w20_in
  exact isIndepSet_subset J30_w20_indep Finset.sdiff_subset

open Classical in
theorem J30_w20_out_sep_in : Sep (strongPowPi C7 30) J30_w20_out J30_w20_in := by
  unfold J30_w20_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_w20_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_w20_out_sep_R30LN : Sep (strongPowPi C7 30) J30_w20_out (R30L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private def j30_w20_out_0_val : Nat := 827984716505360
private theorem j30_w20_out_0_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_B_val d15_het_5532_B_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_0_val := by decide
private def j30_w20_out_1_val : Nat := 195175468896
private theorem j30_w20_out_1_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_H_val d15_het_5532_D_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_1_val := by decide
private def j30_w20_out_2_val : Nat := 195177506080
private theorem j30_w20_out_2_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_V_val d15_het_5532_A_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_2_val := by decide
private def j30_w20_out_3_val : Nat := 325459220604
private theorem j30_w20_out_3_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_D_val d15_het_5532_V_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_3_val := by decide
private def j30_w20_out_4_val : Nat := 65658220380
private theorem j30_w20_out_4_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_A_val d15_het_5532_H_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_4_val := by decide
private def j30_w20_out_5_val : Nat := 6687769494400
private theorem j30_w20_out_5_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_O_val d15_het_5532_N_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_5_val := by decide
private def j30_w20_out_6_val : Nat := 6699953775508
private theorem j30_w20_out_6_val_eq : vec16Eval (J10ppData.conv4 d15_JJ_4432_N_val d15_het_5532_O_val) (fun s => if s < 2 then 1 else 0) = j30_w20_out_6_val := by decide
private theorem j30_w20_out_sum_eq : j30_w20_out_0_val + j30_w20_out_1_val + j30_w20_out_2_val + j30_w20_out_3_val + j30_w20_out_4_val + j30_w20_out_5_val + j30_w20_out_6_val = 842153910191228 := rfl

theorem J30_w20_out_card : J30_w20_out.card = 842153910191228 := by
  classical
  rw [J30_w20_out, Finset.card_filter]
  unfold J30_w20
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R30_w20.hsep .B .O rfl).disjoint)]
  have sL := R15_JJ_w2b.hsep; have sR := R15_het_w2b.hsep
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .D) (Or.inl (sL .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .A) (Or.inl (sL .B .V rfl)))
    (prodSet_sep (A₁ := R15_JJ_w2b.P .H) (A₂ := R15_JJ_w2b.P .V) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_JJ_w2b.P .B) (A₂ := R15_JJ_w2b.P .D) (Or.inr (sR .B .V rfl)))
    (prodSet_sep (A₁ := R15_JJ_w2b.P .H) (A₂ := R15_JJ_w2b.P .D) (Or.inr (sR .D .V rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .A) (B₂ := R15_het_w2b.P .V) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_JJ_w2b.P .B) (A₂ := R15_JJ_w2b.P .A) (Or.inr (sR .B .H rfl)))
    (prodSet_sep (B₁ := R15_het_w2b.P .D) (B₂ := R15_het_w2b.P .H) (Or.inl (sL .H .A rfl))))
    (prodSet_sep (A₁ := R15_JJ_w2b.P .V) (A₂ := R15_JJ_w2b.P .A) (Or.inr (sR .A .H rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .V) (B₂ := R15_het_w2b.P .H) (Or.inl (sL .D .A rfl)))).disjoint
  have hO12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .O) (Or.inl (sL .O .N rfl))).disjoint
  rw [R30_w20_P_BO_eq.1, R30_w20_P_BO_eq.2]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr hO12)]
  have hlt : ∀ w : Fin 30 → ZMod 7,
      (¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w) ↔ sig30Pi_w2b w < 2 := by
    intro w; dsimp only [sig30Pi_w2b]; split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w then 1 else 0) =
      if sig30Pi_w2b w < 2 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  have pmap : ∀ (A B : Finset (Fin 15 → ZMod 7)),
      Finset.map T30_w20_pi_iso.toEquiv.toEmbedding (prodSet A B) =
        prodSet (Finset.map T15_4432_pi_iso.toRelEmbedding.toEmbedding A)
                (Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding B) := by
    intro A B; rw [T30_w20_pi_iso]; exact prodSet_map_iso T15_4432_pi_iso T15_5532_pi_iso A B
  simp_rw [pmap]
  rw [eval_conv4_prod_w2b (sum_T15_JJ_4432_P .B) (sum_T15_het_5532_P .B) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .H) (sum_T15_het_5532_P .D) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .V) (sum_T15_het_5532_P .A) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .D) (sum_T15_het_5532_P .V) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .A) (sum_T15_het_5532_P .H) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .O) (sum_T15_het_5532_P .N) (fun s => if s < 2 then 1 else 0),
      eval_conv4_prod_w2b (sum_T15_JJ_4432_P .N) (sum_T15_het_5532_P .O) (fun s => if s < 2 then 1 else 0)]
  dsimp only [d15JJ_4432Vec, d15het_5532Vec]
  rw [j30_w20_out_0_val_eq, j30_w20_out_1_val_eq, j30_w20_out_2_val_eq, j30_w20_out_3_val_eq,
      j30_w20_out_4_val_eq, j30_w20_out_5_val_eq, j30_w20_out_6_val_eq]
  exact j30_w20_out_sum_eq

theorem J30_w20_in_card : J30_w20_in.card = 1613572534536869 := by
  classical
  unfold J30_w20_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_w20_out]; exact Finset.filter_subset _ _),
      J30_w20_card, J30_w20_out_card]

open Classical in
@[irreducible] noncomputable def inp30_JJ_JJ_w20 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JJ_JJ_w2b
    sb30_JJ_JJ_w2b_OHV_eq.1 sb30_JJ_JJ_w2b_OHV_eq.2.1 sb30_JJ_JJ_w2b_OHV_eq.2.2
    J30_w20_out J30_w20_in J30_w20_out J30_w20_in
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN

theorem inp30_JJ_JJ_w20_fields :
    inp30_JJ_JJ_w20.J0_N = sb30_JJ_JJ_w2b.P .N ∧ inp30_JJ_JJ_w20.J0_A = sb30_JJ_JJ_w2b.P .A ∧
    inp30_JJ_JJ_w20.J0_D = sb30_JJ_JJ_w2b.P .D ∧ inp30_JJ_JJ_w20.JH_out = J30_w20_out ∧
    inp30_JJ_JJ_w20.JH_in = J30_w20_in ∧ inp30_JJ_JJ_w20.JV_out = J30_w20_out ∧
    inp30_JJ_JJ_w20.JV_in = J30_w20_in := by
  unfold inp30_JJ_JJ_w20; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B_w20 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w20
theorem R35_B_w20_def : R35_B_w20 = R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w20 := by unfold R35_B_w20; rfl
theorem R35_B_w20_w :
    R35_B_w20.w .B = 834016390090402087 ∧ R35_B_w20.w .N = 497327422963148772 ∧
    R35_B_w20.w .A = 220199815082914883 ∧ R35_B_w20.w .D = 180115377334134584 ∧
    R35_B_w20.w .O = 68549189274005032 ∧ R35_B_w20.w .H = 68549189274005032 ∧ R35_B_w20.w .V = 68549189274005032 := by
  have hw := w_hetGao R30L_w2b baseR5.sigma inp30_JJ_JJ_w20
  have h30 := R30L_w2b_w; have h5 := baseR5_w; have hsb := sb30_JJ_JJ_w2b_w
  have h5s : baseR5.sigma.w .B = 359 ∧ baseR5.sigma.w .N = 322 ∧ baseR5.sigma.w .A = 26 ∧
      baseR5.sigma.w .D = 19 ∧ baseR5.sigma.w .O = 8 ∧ baseR5.sigma.w .H = 8 ∧ baseR5.sigma.w .V = 8 :=
    ⟨h5.1, h5.2.1, h5.2.2.2.1, h5.2.2.1, h5.2.2.2.2.1, h5.2.2.2.2.2.2, h5.2.2.2.2.2.1⟩
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JJ_JJ_w20_fields
  have cN : inp30_JJ_JJ_w20.J0_N.card = 1426802785728396 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JJ_JJ_w20.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JJ_JJ_w20.J0_D.card = 429076060360795 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JJ_JJ_w20.JH_out.card = 842153910191228 := by rw [fHo]; exact J30_w20_out_card
  have cHi : inp30_JJ_JJ_w20.JH_in.card = 1613572534536869 := by rw [fHi]; exact J30_w20_in_card
  have cVo : inp30_JJ_JJ_w20.JV_out.card = 842153910191228 := by rw [fVo]; exact J30_w20_out_card
  have cVi : inp30_JJ_JJ_w20.JV_in.card = 1613572534536869 := by rw [fVi]; exact J30_w20_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h5s.1, h5s.2.1, h5s.2.2.1, h5s.2.2.2.1, h5s.2.2.2.2.1, h5s.2.2.2.2.2.1, h5s.2.2.2.2.2.2] at hw
  norm_num at hw; rw [R35_B_w20_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JX15_w20 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JX15_w2b
    sb30_JX_JX15_w2b_OHV_eq.1 sb30_JX_JX15_w2b_OHV_eq.2.1 sb30_JX_JX15_w2b_OHV_eq.2.2
    J30_w20_out J30_w20_in J30_w20_out J30_w20_in
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN

theorem inp30_JX_JX15_w20_fields :
    inp30_JX_JX15_w20.J0_N = sb30_JX_JX15_w2b.P .N ∧ inp30_JX_JX15_w20.J0_A = sb30_JX_JX15_w2b.P .A ∧
    inp30_JX_JX15_w20.J0_D = sb30_JX_JX15_w2b.P .D ∧ inp30_JX_JX15_w20.JH_out = J30_w20_out ∧
    inp30_JX_JX15_w20.JH_in = J30_w20_in ∧ inp30_JX_JX15_w20.JV_out = J30_w20_out ∧
    inp30_JX_JX15_w20.JV_in = J30_w20_in := by
  unfold inp30_JX_JX15_w20; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2_w20 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w20
theorem sb45_2_w20_def : sb45_2_w20 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w20 := by unfold sb45_2_w20; rfl
theorem sb45_2_w20_OHV_eq :
    sb45_2_w20.P .O = R45L_w2b.P .O ∧ sb45_2_w20.P .H = R45L_w2b.P .H ∧ sb45_2_w20.P .V = R45L_w2b.P .V := by
  rw [sb45_2_w20_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_2_w20_w :
    sb45_2_w20.w .B = 112077037888678605433895 ∧ sb45_2_w20.w .N = 62558140841815109458758 ∧
    sb45_2_w20.w .A = 33980861298227981037758 ∧ sb45_2_w20.w .D = 24443429058457018918539 ∧
    sb45_2_w20.w .O = 9870259844607552716232 ∧ sb45_2_w20.w .H = 9870259844607552716232 ∧ sb45_2_w20.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JX15_w20
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JX15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JX15_w20_fields
  have cN : inp30_JX_JX15_w20.J0_N.card = 1434964314265295 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JX15_w20.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JX15_w20.J0_D.card = 420499609556832 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JX15_w20.JH_out.card = 842153910191228 := by rw [fHo]; exact J30_w20_out_card
  have cHi : inp30_JX_JX15_w20.JH_in.card = 1613572534536869 := by rw [fHi]; exact J30_w20_in_card
  have cVo : inp30_JX_JX15_w20.JV_out.card = 842153910191228 := by rw [fVo]; exact J30_w20_out_card
  have cVi : inp30_JX_JX15_w20.JV_in.card = 1613572534536869 := by rw [fVi]; exact J30_w20_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_2_w20_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JJ15_w20 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JJ15_w2b
    sb30_JX_JJ15_w2b_OHV_eq.1 sb30_JX_JJ15_w2b_OHV_eq.2.1 sb30_JX_JJ15_w2b_OHV_eq.2.2
    J30_w20_out J30_w20_in J30_w20_out J30_w20_in
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN
    J30_w20_out_indep J30_w20_in_indep J30_w20_out_sep_in J30_w20_out_sep_R30LN

theorem inp30_JX_JJ15_w20_fields :
    inp30_JX_JJ15_w20.J0_N = sb30_JX_JJ15_w2b.P .N ∧ inp30_JX_JJ15_w20.J0_A = sb30_JX_JJ15_w2b.P .A ∧
    inp30_JX_JJ15_w20.J0_D = sb30_JX_JJ15_w2b.P .D ∧ inp30_JX_JJ15_w20.JH_out = J30_w20_out ∧
    inp30_JX_JJ15_w20.JH_in = J30_w20_in ∧ inp30_JX_JJ15_w20.JV_out = J30_w20_out ∧
    inp30_JX_JJ15_w20.JV_in = J30_w20_in := by
  unfold inp30_JX_JJ15_w20; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3_w20 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w20
theorem sb45_3_w20_def : sb45_3_w20 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w20 := by unfold sb45_3_w20; rfl
theorem sb45_3_w20_OHV_eq :
    sb45_3_w20.P .O = R45L_w2b.P .O ∧ sb45_3_w20.P .H = R45L_w2b.P .H ∧ sb45_3_w20.P .V = R45L_w2b.P .V := by
  rw [sb45_3_w20_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_3_w20_w :
    sb45_3_w20.w .B = 112077037888678605433895 ∧ sb45_3_w20.w .N = 62305340830615179235092 ∧
    sb45_3_w20.w .A = 33980861298227981037758 ∧ sb45_3_w20.w .D = 24709361766864533840013 ∧
    sb45_3_w20.w .O = 9870259844607552716232 ∧ sb45_3_w20.w .H = 9870259844607552716232 ∧ sb45_3_w20.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JJ15_w20
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JJ15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JJ15_w20_fields
  have cN : inp30_JX_JJ15_w20.J0_N.card = 1427803572351284 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JJ15_w20.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JJ15_w20.J0_D.card = 428032344553011 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JJ15_w20.JH_out.card = 842153910191228 := by rw [fHo]; exact J30_w20_out_card
  have cHi : inp30_JX_JJ15_w20.JH_in.card = 1613572534536869 := by rw [fHi]; exact J30_w20_in_card
  have cVo : inp30_JX_JJ15_w20.JV_out.card = 842153910191228 := by rw [fVo]; exact J30_w20_out_card
  have cVi : inp30_JX_JJ15_w20.JV_in.card = 1613572534536869 := by rw [fVi]; exact J30_w20_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_3_w20_def]; exact hw

/-! ### Section 3: `R70_B_w20`, `R60_B_w20`, `R165_w20`, `m330Card_w20`, and Main Bound -/

open Classical in
@[irreducible] noncomputable def inp45_2_w20 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w20
    sb45_2_w20_OHV_eq.1 sb45_2_w20_OHV_eq.2.1 sb45_2_w20_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_2_w20_fields :
    inp45_2_w20.J0_N = sb45_2_w20.P .N ∧ inp45_2_w20.J0_A = sb45_2_w20.P .A ∧
    inp45_2_w20.J0_D = sb45_2_w20.P .D ∧ inp45_2_w20.JH_out = J45_w18_out ∧
    inp45_2_w20.JH_in = J45_w18_in ∧ inp45_2_w20.JV_out = J45_w18_out ∧
    inp45_2_w20.JV_in = J45_w18_in := by
  unfold inp45_2_w20; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_w20 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).sigma
theorem R70_B_w20_def : R70_B_w20 = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).sigma := by unfold R70_B_w20; rfl
theorem R70_B_w20_w :
    R70_B_w20.w .B = 748903653516972476587500512449819553 ∧
    R70_B_w20.w .N = 370568375370997391348840700346641428 ∧
    R70_B_w20.w .A = 183745228400444038047521637478066947 ∧
    R70_B_w20.w .D = 253955231999259609041088798163217194 ∧
    R70_B_w20.w .O = 69624394143816646322149712093531648 ∧
    R70_B_w20.w .H = 69624394143816646322149712093531648 ∧
    R70_B_w20.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .N = 370568375370997391348840700346641428 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .A = 253955231999259609041088798163217194 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .D = 183745228400444038047521637478066947 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w20).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_w20
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w20_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_w20_fields
    have cN : inp45_2_w20.J0_N.card = 62558140841815109458758 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_w20.J0_A.card = 33980861298227981037758 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_w20.J0_D.card = 24443429058457018918539 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_w20.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_2_w20.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_2_w20.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_2_w20.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R70_B_w20_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp45_3_w20 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w20
    sb45_3_w20_OHV_eq.1 sb45_3_w20_OHV_eq.2.1 sb45_3_w20_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_3_w20_fields :
    inp45_3_w20.J0_N = sb45_3_w20.P .N ∧ inp45_3_w20.J0_A = sb45_3_w20.P .A ∧
    inp45_3_w20.J0_D = sb45_3_w20.P .D ∧ inp45_3_w20.JH_out = J45_w18_out ∧
    inp45_3_w20.JH_in = J45_w18_in ∧ inp45_3_w20.JV_out = J45_w18_out ∧
    inp45_3_w20.JV_in = J45_w18_in := by
  unfold inp45_3_w20; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_w20 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).sigma
theorem R60_B_w20_def : R60_B_w20 = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).sigma := by unfold R60_B_w20; rfl
theorem R60_B_w20_w :
    R60_B_w20.w .B = 5545626971717559029474668820641 ∧
    R60_B_w20.w .N = 2828398838765799822451438939176 ∧
    R60_B_w20.w .A = 1334574319891325061962388459063 ∧
    R60_B_w20.w .D = 1832187618951728672471346358850 ∧
    R60_B_w20.w .O = 511373705164411514168625235872 ∧
    R60_B_w20.w .H = 511373705164411514168625235872 ∧
    R60_B_w20.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .N = 2828398838765799822451438939176 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .A = 1832187618951728672471346358850 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .D = 1334574319891325061962388459063 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w20).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_w20
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w20_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_w20_fields
    have cN : inp45_3_w20.J0_N.card = 62305340830615179235092 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_w20.J0_A.card = 33980861298227981037758 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_w20.J0_D.card = 24709361766864533840013 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_w20.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_3_w20.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_3_w20.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_3_w20.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R60_B_w20_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_w20 {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_w20 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_w20 : (∑ i : Fin 3, e165_w20 i) = 165 := by decide

@[irreducible] noncomputable def R3_165_w20 : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w20 i))
  | ⟨0, _⟩ => R35_B_w20
  | ⟨1, _⟩ => R70_B_w20
  | ⟨2, _⟩ => R60_B_w20

@[irreducible] noncomputable def R165_w20 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w20 R3_165_w20 BPZTables.S3b).mapIso (strongPowPiCast_w20 sum_e165_w20)

theorem R165_w20_def :
    R165_w20 = (Realisation.multiSubst e165_w20 R3_165_w20 BPZTables.S3b).mapIso (strongPowPiCast_w20 sum_e165_w20) := by
  unfold R165_w20; rfl

theorem R165_w20_w :
    R165_w20.w .B = 4253906968420244335168789259883463265039507472049465876994037727817743893506953738095 ∧
    R165_w20.w .N = 889282213154503332185674614482662339604664057158145511278865137737515937500534532288 ∧
    R165_w20.w .A = 1711198059453149630683755236948104264081389991834858993633573240315967928618577942015 ∧
    R165_w20.w .D = 1821327184920836005256287347189549289237150644612767370510575422008935131695315883072 ∧
    R165_w20.w .O = 0 ∧
    R165_w20.w .H = 266467565931508132088828932728710470160674145144552384828337097058489395514285412096 ∧
    R165_w20.w .V = 266467565931508132088828932728710470160674145144552384828337097058489395514285412096 := by
  have hw35 := R35_B_w20_w; have hw70 := R70_B_w20_w; have hw60 := R60_B_w20_w
  have h0 : R3_165_w20 0 = R35_B_w20 := by unfold R3_165_w20; rfl
  have h1 : R3_165_w20 1 = R70_B_w20 := by unfold R3_165_w20; rfl
  have h2 : R3_165_w20 2 = R60_B_w20 := by unfold R3_165_w20; rfl
  have h35_fn : ∀ l, (R3_165_w20 0).w l = match l with
      | .B => 834016390090402087 | .N => 497327422963148772 | .A => 220199815082914883
      | .D => 180115377334134584 | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun l => by
    rw [h0]; cases l
    · exact hw35.1
    · exact hw35.2.1
    · exact hw35.2.2.1
    · exact hw35.2.2.2.1
    · exact hw35.2.2.2.2.1
    · exact hw35.2.2.2.2.2.1
    · exact hw35.2.2.2.2.2.2
  have h70_fn : ∀ l, (R3_165_w20 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370568375370997391348840700346641428 | .A => 183745228400444038047521637478066947
      | .D => 253955231999259609041088798163217194 | .O => 69624394143816646322149712093531648 | .H => 69624394143816646322149712093531648
      | .V => 69624394143816646322149712093531648 := fun l => by
    rw [h1]; cases l
    · exact hw70.1
    · exact hw70.2.1
    · exact hw70.2.2.1
    · exact hw70.2.2.2.1
    · exact hw70.2.2.2.2.1
    · exact hw70.2.2.2.2.2.1
    · exact hw70.2.2.2.2.2.2
  have h60_fn : ∀ l, (R3_165_w20 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828398838765799822451438939176 | .A => 1334574319891325061962388459063
      | .D => 1832187618951728672471346358850 | .O => 511373705164411514168625235872 | .H => 511373705164411514168625235872
      | .V => 511373705164411514168625235872 := fun l => by
    rw [h2]; cases l
    · exact hw60.1
    · exact hw60.2.1
    · exact hw60.2.2.1
    · exact hw60.2.2.2.1
    · exact hw60.2.2.2.2.1
    · exact hw60.2.2.2.2.2.1
    · exact hw60.2.2.2.2.2.2
  have hprod : ∀ a : Letter, R165_w20.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w20 0).w (x 0) * (R3_165_w20 1).w (x 1) * (R3_165_w20 2).w (x 2)).sum := by
    intro a
    rw [R165_w20_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w20 R3_165_w20 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w20 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w20 : (∑ i : Fin 2, e330_w20 i) = 330 := by decide

def m330Card_w20 : ℕ :=
  20452261036425127592819963495646071648451570249039266803147215119280329080782423957592434840663728095144478710050924169461384142853770149165235080273057798703034325845025

theorem m330Card_w20_le_pi : m330Card_w20 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w20 (fun _ => R165_w20) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w20.w (x i)).sum = m330Card_w20 := by
    have hr := R165_w20_w
    have hr_fn : ∀ l, R165_w20.w l = match l with
        | .B => 4253906968420244335168789259883463265039507472049465876994037727817743893506953738095
        | .N => 889282213154503332185674614482662339604664057158145511278865137737515937500534532288
        | .A => 1711198059453149630683755236948104264081389991834858993633573240315967928618577942015
        | .D => 1821327184920836005256287347189549289237150644612767370510575422008935131695315883072
        | .O => 0
        | .H => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
        | .V => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
        := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w20.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4253906968420244335168789259883463265039507472049465876994037727817743893506953738095
          | .N => 889282213154503332185674614482662339604664057158145511278865137737515937500534532288
          | .A => 1711198059453149630683755236948104264081389991834858993633573240315967928618577942015
          | .D => 1821327184920836005256287347189549289237150644612767370510575422008935131695315883072
          | .O => 0
          | .H => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
          | .V => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
          ) * (match x 1 with
          | .B => 4253906968420244335168789259883463265039507472049465876994037727817743893506953738095
          | .N => 889282213154503332185674614482662339604664057158145511278865137737515937500534532288
          | .A => 1711198059453149630683755236948104264081389991834858993633573240315967928618577942015
          | .D => 1821327184920836005256287347189549289237150644612767370510575422008935131695315883072
          | .O => 0
          | .H => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
          | .V => 266467565931508132088828932728710470160674145144552384828337097058489395514285412096
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w20]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w20 sum_e330_w20)))

theorem c7_lower_w20_card :
    m330Card_w20 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w20_le_pi

def c7_lower_num_w20 : ℕ := 3258838605588745
def c7_lower_den_w20 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w20_pow_le :
    c7_lower_num_w20 ^ 330 ≤ c7_lower_den_w20 ^ 330 * m330Card_w20 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w20 :
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w20 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w20_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w20_pow_le

theorem c7_lower_w20_gt_w18 :
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) := by
  norm_num [c7_lower_num_w18, c7_lower_den_w18, c7_lower_num_w20, c7_lower_den_w20]

set_option exponentiation.threshold 4096 in
theorem c7_lower_w20_sharp :
    c7_lower_den_w20 ^ 330 * m330Card_w20 < (c7_lower_num_w20 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
