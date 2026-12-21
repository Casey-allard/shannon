/-
  Pure-kernel Lean 4 certification of the Wave 5 `d = 330` lower bound upgrading `J₄₅`
  from `S2a(R30_w2b, R15_het_w2b).B ∪ .O` (`121,947,917,749,163,375,722,991` vertices) to
  the 21-word 3-letter independent code `C21List` on `(R15_JJ_w2b, R15_het_w2b.sigma, R15_JJ_w2b.sigma)`
  (`121,977,107,319,906,017,802,671` vertices, `44,530,273,667,449,530,095,796` clean vertices
  avoiding `R45L_w2b.P .N`):
    `3258838602444507 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.W2BLower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data

/-! ### Section 1: `sig10Pi_w2b` sums on `R10A` and `sig15Pi_w2b` sums on `R15_JJ_w2b` and `R15_het_w2b` -/

private theorem map_toEquiv_eq_prodSet_s3b {dL dR : ℕ}
    (A : Finset (Fin dL → ZMod 7)) (B : Finset (Fin dR → ZMod 7)) :
    Finset.map (strongProdIsoAdd C7 dL dR).toEquiv.toEmbedding (A ×ˢ B) = prodSet A B := by
  rw [← prodSet_def]

private theorem R10A_P_BOHV_eq_s3b :
    R10A.P .B = prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .V) (baseR5.P .D) ∪
        prodSet (baseR5.P .H) (baseR5.P .A) ∪ prodSet (baseR5.P .A) (baseR5.P .V) ∪
        prodSet (baseR5.P .D) (baseR5.P .H) ∧
    R10A.P .O = prodSet (baseR5.P .O) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .O) ∧
    R10A.P .H = prodSet (baseR5.P .V) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .V) ∧
    R10A.P .V = prodSet (baseR5.P .H) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .H) ∧
    R10A.P .A = prodSet (baseR5.P .D) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .D) ∧
    R10A.P .D = prodSet (baseR5.P .A) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .A) := by
  rw [R10A_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_s3b]
  refine ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem sum_T10A_w2b_P_B (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .B), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_R10A_B_val g := by
  have s5 := baseR5.hsep
  have h12 := (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .D) (Or.inl (s5 .B .V rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .A) (Or.inl (s5 .B .H rfl)))
    (prodSet_sep (A₁ := baseR5.P .V) (A₂ := baseR5.P .H) (Or.inr (s5 .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := baseR5.P .B) (A₂ := baseR5.P .A) (Or.inr (s5 .B .V rfl)))
    (prodSet_sep (A₁ := baseR5.P .V) (A₂ := baseR5.P .A) (Or.inr (s5 .D .V rfl))))
    (prodSet_sep (B₁ := baseR5.P .A) (B₂ := baseR5.P .V) (Or.inl (s5 .H .A rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := baseR5.P .B) (A₂ := baseR5.P .D) (Or.inr (s5 .B .H rfl)))
    (prodSet_sep (B₁ := baseR5.P .D) (B₂ := baseR5.P .H) (Or.inl (s5 .V .D rfl))))
    (prodSet_sep (A₁ := baseR5.P .H) (A₂ := baseR5.P .D) (Or.inr (s5 .A .H rfl))))
    (prodSet_sep (B₁ := baseR5.P .V) (B₂ := baseR5.P .H) (Or.inl (s5 .A .D rfl)))).disjoint
  rw [R10A_P_BOHV_eq_s3b.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.2.2.2, hb.2.2.2.1, hb.2.2.2.2.2.1, hb.2.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTB5_map_ok tTB5_card_eq,
      piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq,
      piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq,
      piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq,
      piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTB5_key_cov W2BJ10Data.tTB5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPV5_key_cov W2BJ10Data.tTXH5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPH5_key_cov W2BJ10Data.tTXV5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXV5_key_cov W2BJ10Data.tTPV5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXH5_key_cov W2BJ10Data.tTPH5_key_cov,
      h_tTB5_w2b_eq, h_tTPV5_w2b_eq, h_tTXH5_w2b_eq, h_tTPH5_w2b_eq, h_tTXV5_w2b_eq,
      ← d16_w2b_R10A_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T10A_w2b_P_O (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .O), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_TS_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (baseR5.hsep .O .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_s3b.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.1, hb.2.1]
  simp only [T10_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTS5_map_ok tTS5_card_eq, piSet5_map_T5 tTX05_map_ok tTX05_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTS5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTS5_key_cov,
      h_tTS5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_TS_val_eq]

theorem sum_T10A_w2b_P_H (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .H), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_R10A_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (baseR5.hsep .V .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_s3b.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.2, hb.2.1]
  simp only [T10_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq, piSet5_map_T5 tTX05_map_ok tTX05_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPV5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTPV5_key_cov,
      h_tTPV5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_R10A_H_val_eq]

theorem sum_T10A_w2b_P_V (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .V), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_R10A_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (baseR5.hsep .H .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_s3b.2.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.1, hb.2.1]
  simp only [T10_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq, piSet5_map_T5 tTX05_map_ok tTX05_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPH5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTPH5_key_cov,
      h_tTPH5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_R10A_V_val_eq]

theorem sum_T10A_w2b_P_N (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .N), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_TX0_val g := by
  rw [R10A_N_eq_R10_N]; exact sum_T10_w2b_P_N g

theorem sum_T10A_w2b_P_A (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .A), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_R10A_A_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .D) (Or.inl (baseR5.hsep .D .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_s3b.2.2.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.1, hb.2.1]
  simp only [T10_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq, piSet5_map_T5 tTX05_map_ok tTX05_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXH5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTXH5_key_cov,
      h_tTXH5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_R10A_A_val_eq]

theorem sum_T10A_w2b_P_D (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10A.P .D), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_R10A_D_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .A) (Or.inl (baseR5.hsep .A .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_s3b.2.2.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.1, hb.2.1]
  simp only [T10_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq, piSet5_map_T5 tTX05_map_ok tTX05_card_eq]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXV5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTXV5_key_cov,
      h_tTXV5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_R10A_D_val_eq]

private theorem d5_TB5_hi_s3b : d5_TB5_val.v8 = 0 ∧ d5_TB5_val.v9 = 0 ∧ d5_TB5_val.v10 = 0 ∧ d5_TB5_val.v11 = 0 ∧
    d5_TB5_val.v12 = 0 ∧ d5_TB5_val.v13 = 0 ∧ d5_TB5_val.v14 = 0 ∧ d5_TB5_val.v15 = 0 := by decide
private theorem d5_TS5_hi_s3b : d5_TS5_val.v8 = 0 ∧ d5_TS5_val.v9 = 0 ∧ d5_TS5_val.v10 = 0 ∧ d5_TS5_val.v11 = 0 ∧
    d5_TS5_val.v12 = 0 ∧ d5_TS5_val.v13 = 0 ∧ d5_TS5_val.v14 = 0 ∧ d5_TS5_val.v15 = 0 := by decide
private theorem d5_TPH5_hi_s3b : d5_TPH5_val.v8 = 0 ∧ d5_TPH5_val.v9 = 0 ∧ d5_TPH5_val.v10 = 0 ∧ d5_TPH5_val.v11 = 0 ∧
    d5_TPH5_val.v12 = 0 ∧ d5_TPH5_val.v13 = 0 ∧ d5_TPH5_val.v14 = 0 ∧ d5_TPH5_val.v15 = 0 := by decide
private theorem d5_TPV5_hi_s3b : d5_TPV5_val.v8 = 0 ∧ d5_TPV5_val.v9 = 0 ∧ d5_TPV5_val.v10 = 0 ∧ d5_TPV5_val.v11 = 0 ∧
    d5_TPV5_val.v12 = 0 ∧ d5_TPV5_val.v13 = 0 ∧ d5_TPV5_val.v14 = 0 ∧ d5_TPV5_val.v15 = 0 := by decide
private theorem d5_TX05_hi_s3b : d5_TX05_val.v8 = 0 ∧ d5_TX05_val.v9 = 0 ∧ d5_TX05_val.v10 = 0 ∧ d5_TX05_val.v11 = 0 ∧
    d5_TX05_val.v12 = 0 ∧ d5_TX05_val.v13 = 0 ∧ d5_TX05_val.v14 = 0 ∧ d5_TX05_val.v15 = 0 := by decide
private theorem d5_TXH5_hi_s3b : d5_TXH5_val.v8 = 0 ∧ d5_TXH5_val.v9 = 0 ∧ d5_TXH5_val.v10 = 0 ∧ d5_TXH5_val.v11 = 0 ∧
    d5_TXH5_val.v12 = 0 ∧ d5_TXH5_val.v13 = 0 ∧ d5_TXH5_val.v14 = 0 ∧ d5_TXH5_val.v15 = 0 := by decide
private theorem d5_TXV5_hi_s3b : d5_TXV5_val.v8 = 0 ∧ d5_TXV5_val.v9 = 0 ∧ d5_TXV5_val.v10 = 0 ∧ d5_TXV5_val.v11 = 0 ∧
    d5_TXV5_val.v12 = 0 ∧ d5_TXV5_val.v13 = 0 ∧ d5_TXV5_val.v14 = 0 ∧ d5_TXV5_val.v15 = 0 := by decide
private theorem d5_TX15_hi_s3b : d5_TX15_val.v8 = 0 ∧ d5_TX15_val.v9 = 0 ∧ d5_TX15_val.v10 = 0 ∧ d5_TX15_val.v11 = 0 ∧
    d5_TX15_val.v12 = 0 ∧ d5_TX15_val.v13 = 0 ∧ d5_TX15_val.v14 = 0 ∧ d5_TX15_val.v15 = 0 := by decide

private theorem R15_JJ_w2b_P_BOHV_eq_s3b :
    R15_JJ_w2b.P .B = prodSet (R10A.P .B) (baseR5.P .B) ∪ prodSet (R10A.P .H) (baseR5.P .D) ∪
        prodSet (R10A.P .V) (baseR5.P .A) ∪ prodSet (R10A.P .D) (baseR5.P .V) ∪
        prodSet (R10A.P .A) (baseR5.P .H) ∧
    R15_JJ_w2b.P .O = prodSet (R10A.P .O) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .O) ∧
    R15_JJ_w2b.P .H = prodSet (R10A.P .H) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .V) ∧
    R15_JJ_w2b.P .V = prodSet (R10A.P .V) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .H) := by
  rw [R15_JJ_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
    map_toEquiv_eq_prodSet_s3b, inp10A_JJ_w2b_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T15_JJ_w2b_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .B), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_B_val g := by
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
  rw [R15_JJ_w2b_P_BOHV_eq_s3b.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTB5_map_ok tTB5_card_eq,
      piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq,
      piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq,
      piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq,
      piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_B d5_TB5_val_eq d5_TB5_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_H d5_TXH5_val_eq d5_TXH5_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_V d5_TXV5_val_eq d5_TXV5_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_D d5_TPV5_val_eq d5_TPV5_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_A d5_TPH5_val_eq d5_TPH5_hi_s3b g,
      ← d15_JJ_w2b_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_JJ_w2b_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .O), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10A.hsep .O .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_s3b.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTS5_map_ok tTS5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_O d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_TS5_val_eq d5_TS5_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_O_val_eq]

theorem sum_T15_JJ_w2b_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .H), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10A.hsep .H .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_s3b.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_H d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_TPV5_val_eq d5_TPV5_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_H_val_eq]

theorem sum_T15_JJ_w2b_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .V), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10A.hsep .V .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_s3b.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_V d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_TPH5_val_eq d5_TPH5_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_V_val_eq]

private theorem J10w2b_out_sep_R10AN_s3b : Sep (strongPowPi C7 10) J10w2b_out (R10A.P .N) := by
  rw [R10A_N_eq_R10_N]; exact J10w2b_out_sep_R10N

theorem sum_T15_JJ_w2b_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .N), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_N_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl J10w2b_out_sep_R10AN_s3b.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_JJ_w2b.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_s3b, inp10A_JJ_w2b_fields]
    rw [Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTX15_map_ok tTX15_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_out d5_TX15_val_eq d5_TX15_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_N_val_eq]

theorem sum_T15_JJ_w2b_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .A), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_A_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hA : R15_JJ_w2b.P .A = prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_s3b, inp10A_JJ_w2b_fields]
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_A d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_TXH5_val_eq d5_TXH5_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_A_val_eq]

theorem sum_T15_JJ_w2b_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .D), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_w2b_D_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hD : R15_JJ_w2b.P .D = prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_s3b, inp10A_JJ_w2b_fields]
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_D d5_TX05_val_eq d5_TX05_hi_s3b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_TXV5_val_eq d5_TXV5_hi_s3b g,
      ← vec16Eval_add, d15_JJ_w2b_D_val_eq]

def d15JJVec : Letter → Vec16
  | .B => d15_JJ_w2b_B_val
  | .N => d15_JJ_w2b_N_val
  | .A => d15_JJ_w2b_A_val
  | .D => d15_JJ_w2b_D_val
  | .O => d15_JJ_w2b_O_val
  | .H => d15_JJ_w2b_H_val
  | .V => d15_JJ_w2b_V_val

def d15HetVec : Letter → Vec16
  | .B => d15_w2b_TB_val
  | .N => d15_w2b_TX0_val
  | .A => d15_w2b_TXV_val
  | .D => d15_w2b_TXH_val
  | .O => d15_w2b_TS_val
  | .H => d15_w2b_TPH_val
  | .V => d15_w2b_TPV_val

theorem sum_T15_JJ_w2b_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15JJVec l) g := by
  cases l
  · exact sum_T15_JJ_w2b_P_B g
  · exact sum_T15_JJ_w2b_P_N g
  · exact sum_T15_JJ_w2b_P_A g
  · exact sum_T15_JJ_w2b_P_D g
  · exact sum_T15_JJ_w2b_P_O g
  · exact sum_T15_JJ_w2b_P_H g
  · exact sum_T15_JJ_w2b_P_V g

theorem sum_T15_het_w2b_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15HetVec l) g := by
  cases l
  · exact sum_T15_w2b_P_B g
  · exact sum_T15_w2b_P_N g
  · exact sum_T15_w2b_P_A g
  · exact sum_T15_w2b_P_D g
  · exact sum_T15_w2b_P_O g
  · exact sum_T15_w2b_P_H g
  · exact sum_T15_w2b_P_V g

/-! ### Section 2: `C21List`, `J45_C21`, Independence, Cardinality, and `J45_C21_out_card` -/

def C21List : List (Letter × Letter × Letter) :=
  [(.B,.B,.B), (.B,.A,.V), (.B,.D,.H), (.N,.N,.H), (.N,.H,.N), (.N,.H,.A), (.N,.V,.D),
   (.A,.N,.V), (.A,.H,.A), (.A,.V,.N), (.A,.V,.D), (.D,.N,.H), (.D,.H,.B), (.H,.B,.A),
   (.H,.A,.N), (.H,.A,.D), (.H,.H,.V), (.V,.N,.N), (.V,.N,.D), (.V,.D,.N), (.V,.D,.D)]

def word3Sep (u v : Letter × Letter × Letter) : Bool :=
  Letter.sep u.1 v.1 || Letter.sep u.2.1 v.2.1 || Letter.sep u.2.2 v.2.2

def c21PairwiseSep : List (Letter × Letter × Letter) → Bool
  | [] => true
  | u :: rest => rest.all (fun v => word3Sep u v) && c21PairwiseSep rest

theorem C21List_sep_ok : c21PairwiseSep C21List = true := by decide

def block45_c21 (w : Letter × Letter × Letter) : Finset (Fin 45 → ZMod 7) :=
  prodSet (prodSet (R15_JJ_w2b.P w.1) (R15_het_w2b.sigma.P w.2.1)) (R15_JJ_w2b.sigma.P w.2.2)

theorem block45_c21_indep (w : Letter × Letter × Letter) :
    (strongPowPi C7 45).IsIndepSet (block45_c21 w : Set (Fin 45 → ZMod 7)) := by
  rw [block45_c21, prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 30 15)
    (isIndepSet_strongProd
      (by rw [prodSet_def]
          exact isIndepSet_map_iso (strongProdIsoAdd C7 15 15)
            (isIndepSet_strongProd (R15_JJ_w2b.hindep w.1) (R15_het_w2b.sigma.hindep w.2.1)))
      (R15_JJ_w2b.sigma.hindep w.2.2))

theorem block45_c21_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep (strongPowPi C7 45) (block45_c21 u) (block45_c21 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · refine prodSet_sep (dL := 30) (dR := 15) (Or.inl ?_)
    refine prodSet_sep (dL := 15) (dR := 15) ?_
    rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact Or.inl (R15_JJ_w2b.hsep u.1 v.1 h1)
    · exact Or.inr (R15_het_w2b.sigma.hsep u.2.1 v.2.1 h2)
  · exact prodSet_sep (dL := 30) (dR := 15) (Or.inr (R15_JJ_w2b.sigma.hsep u.2.2 v.2.2 h3))

theorem block45_c21_card (w : Letter × Letter × Letter) :
    (block45_c21 w).card = R15_JJ_w2b.w w.1 * R15_het_w2b.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2 := by
  rw [block45_c21, prodSet_card, prodSet_card]
  rfl

private theorem biUnion_c21_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (strongPowPi C7 45).IsIndepSet
      ((l.toFinset.biUnion block45_c21) : Set (Fin 45 → ZMod 7)) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block45_c21_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block45_c21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block45_c21).card =
      (l.map fun w => R15_JJ_w2b.w w.1 * R15_het_w2b.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21 u) (rest.toFinset.biUnion block45_c21) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block45_c21_card, ih hs.2, List.map_cons, List.sum_cons]

@[irreducible] def J45_C21_raw : Finset (Fin 45 → ZMod 7) :=
  C21List.toFinset.biUnion block45_c21

theorem J45_C21_raw_def : J45_C21_raw = C21List.toFinset.biUnion block45_c21 := by
  unfold J45_C21_raw; rfl

theorem J45_C21_raw_indep : (strongPowPi C7 45).IsIndepSet (J45_C21_raw : Set (Fin 45 → ZMod 7)) := by
  rw [J45_C21_raw_def]; exact biUnion_c21_indep C21List C21List_sep_ok

theorem J45_C21_raw_card : J45_C21_raw.card = 121977107319906017802671 := by
  rw [J45_C21_raw_def, biUnion_c21_card C21List C21List_sep_ok]
  have hjj := R15_JJ_w2b_w
  have hjjs := R15_JJ_w2b_sigma_w
  have hhet := R15_het_w2b_w
  have hjj_fn : ∀ l, R15_JJ_w2b.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 8180458 | .D => 5978027
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;> simp [hjj.1, hjj.2.1, hjj.2.2.1, hjj.2.2.2.1, hjj.2.2.2.2.1, hjj.2.2.2.2.2.1, hjj.2.2.2.2.2.2]
  have hjjs_fn : ∀ l, R15_JJ_w2b.sigma.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 5978027 | .D => 8180458
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;> simp [hjjs.1, hjjs.2.1, hjjs.2.2.1, hjjs.2.2.2.1, hjjs.2.2.2.2.1, hjjs.2.2.2.2.2.1, hjjs.2.2.2.2.2.2]
  have hhs_fn : ∀ l, R15_het_w2b.sigma.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 6703815 | .D => 7454670
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l
    rw [Realisation.w_sigma]
    cases l
    · exact hhet.1
    · exact hhet.2.1
    · exact hhet.2.2.2.1
    · exact hhet.2.2.1
    · exact hhet.2.2.2.2.1
    · exact hhet.2.2.2.2.2.2
    · exact hhet.2.2.2.2.2.1
  simp only [C21List, hjj_fn, hjjs_fn, hhs_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J45_C21 : Finset (Fin 45 → ZMod 7) :=
  J45_C21_raw.map T45_pp_iso.toEquiv.toEmbedding

theorem J45_C21_def : J45_C21 = J45_C21_raw.map T45_pp_iso.toEquiv.toEmbedding := by
  unfold J45_C21; rfl

theorem J45_C21_indep : (strongPowPi C7 45).IsIndepSet (J45_C21 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_C21_def]; exact isIndepSet_map_iso T45_pp_iso J45_C21_raw_indep

theorem J45_C21_card : J45_C21.card = 121977107319906017802671 := by
  rw [J45_C21_def, Finset.card_map, J45_C21_raw_card]

open Classical in
noncomputable def J45_C21_out : Finset (Fin 45 → ZMod 7) :=
  J45_C21.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J45_C21_in : Finset (Fin 45 → ZMod 7) :=
  J45_C21 \ J45_C21_out

open Classical in
theorem J45_C21_out_indep : (strongPowPi C7 45).IsIndepSet (J45_C21_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_C21_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_C21_in_indep : (strongPowPi C7 45).IsIndepSet (J45_C21_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_C21_in
  exact isIndepSet_subset J45_C21_indep Finset.sdiff_subset

open Classical in
theorem J45_C21_out_sep_in : Sep (strongPowPi C7 45) J45_C21_out J45_C21_in := by
  unfold J45_C21_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_C21_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_C21_out_sep_R45LN : Sep (strongPowPi C7 45) J45_C21_out (R45L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem avoid45_bit_eq_s3b (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    (((((if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 1 &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 1 &&& 1) |||
      (((if a1 then 2 else 0) + (if a0 then 1 else 0)) &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 1)) == 0) = true ↔
      ¬((a1 ∧ b1) ∨ (a0 ∧ b0)) := by
  by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [ha1, ha0, hb3, hb2, hb1, hb0]

open Classical in
private theorem eval_block45_avoid (w : Letter × Letter × Letter) :
    ∑ x ∈ Finset.map T45_pp_iso.toEquiv.toEmbedding (block45_c21 w),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      J10ppData.countAvoid45
        (J10ppData.conv4 (d15JJVec w.1) (d15HetVec (Letter.sigma w.2.1)))
        (d15JJVec (Letter.sigma w.2.2)) := by
  have hmap45 : Finset.map T45_pp_iso.toEquiv.toEmbedding (block45_c21 w) =
      prodSet (prodSet (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                       (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P (Letter.sigma w.2.1))))
              (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))) := by
    rw [block45_c21, T45_pp_iso, prodSet_map_iso T30_pi_iso T15_pi_iso]
    congr 1
    rw [T30_pi_iso, prodSet_map_iso T15_pi_iso T15_pi_iso]
    rfl
  rw [hmap45]
  have hA : ∀ h : ℕ → ℕ,
      ∑ z ∈ prodSet (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                    (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P (Letter.sigma w.2.1))),
        h (sig30Pi_w2b z) = vec16Eval (J10ppData.conv4 (d15JJVec w.1) (d15HetVec (Letter.sigma w.2.1))) h :=
    fun h => eval_conv4_prod_w2b (sum_T15_JJ_w2b_P w.1) (sum_T15_het_w2b_P (Letter.sigma w.2.1)) h
  have hB : ∀ h : ℕ → ℕ,
      ∑ x ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
        h (sig15Pi_w2b x) = vec16Eval (d15JJVec (Letter.sigma w.2.2)) h :=
    sum_T15_JJ_w2b_P (Letter.sigma w.2.2)
  rw [prodSet_def, Finset.sum_map, Finset.sum_product, countAvoid45_eq_pp]
  have hbit : ∀ (z : Fin 30 → ZMod 7) (x : Fin 15 → ZMod 7),
      (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) then 1 else 0) =
      if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0 := by
    intro z x
    have hn : inNbr (strongPowPi C7 45) (R45L_w2b.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) ↔
        (inNbr (strongPowPi C7 30) (R30L_w2b.P .N) z ∧
         inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) x) ∨
        (inNbr (strongPowPi C7 30) (R30L_w2b.P .A ∪ R30L_w2b.P .D) z ∧
         inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) x) := by
      rw [R45L_w2b_N_eq, inNbr_union, inNbr_prodSet (dL := 30) (dR := 15), inNbr_prodSet (dL := 30) (dR := 15)]
    rw [ite_congr (propext (not_congr hn)) (fun _ => rfl) (fun _ => rfl)]
    symm
    exact ite_congr (propext (avoid45_bit_eq_s3b _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
  refine (Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun x _ => hbit z x).trans ?_
  have hinner : ∀ z, ∑ x ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
      (if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0) =
      if sig30Pi_w2b z < 4 then vec16Eval (d15JJVec (Letter.sigma w.2.2)) (fun sR =>
        if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0 := by
    intro z
    rw [if_pos (sig30Pi_w2b_lt z)]
    exact hB fun sR =>
      if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun z _ => hinner z]
  exact hA fun u =>
    if u < 4 then vec16Eval (d15JJVec (Letter.sigma w.2.2)) (fun sR =>
      if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0

open Classical in
private theorem sum_biUnion_c21_avoid (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ x ∈ (l.toFinset.biUnion block45_c21).map T45_pp_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      (l.map fun w =>
        J10ppData.countAvoid45
          (J10ppData.conv4 (d15JJVec w.1) (d15HetVec (Letter.sigma w.2.1)))
          (d15JJVec (Letter.sigma w.2.2))).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21 u) (rest.toFinset.biUnion block45_c21) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        eval_block45_avoid u, ih hs.2, List.map_cons, List.sum_cons]

theorem J45_C21_out_card : J45_C21_out.card = 44530273667449530095796 := by
  classical
  rw [J45_C21_out, Finset.card_filter, J45_C21_def, J45_C21_raw_def]
  rw [sum_biUnion_c21_avoid C21List C21List_sep_ok]
  have hsig : ∀ l : Letter, Letter.sigma l = l.sigmaFun := fun _ => rfl
  simp only [C21List, List.map, List.sum_cons, List.sum_nil, hsig, Letter.sigmaFun, d15JJVec, d15HetVec]
  rw [c21_w2b_0_val_eq, c21_w2b_1_val_eq, c21_w2b_2_val_eq, c21_w2b_3_val_eq, c21_w2b_4_val_eq,
      c21_w2b_5_val_eq, c21_w2b_6_val_eq, c21_w2b_7_val_eq, c21_w2b_8_val_eq, c21_w2b_9_val_eq,
      c21_w2b_10_val_eq, c21_w2b_11_val_eq, c21_w2b_12_val_eq, c21_w2b_13_val_eq, c21_w2b_14_val_eq,
      c21_w2b_15_val_eq, c21_w2b_16_val_eq, c21_w2b_17_val_eq, c21_w2b_18_val_eq, c21_w2b_19_val_eq,
      c21_w2b_20_val_eq]
  simp only [Nat.add_zero, ← Nat.add_assoc]
  exact c21_w2b_exact_val_eq

theorem J45_C21_in_card : J45_C21_in.card = 77446833652456487706875 := by
  classical
  unfold J45_C21_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_C21_out]; exact Finset.filter_subset _ _),
      J45_C21_card, J45_C21_out_card]

/-! ### Section 3: Upgraded `R70_B_s3b`, `R60_B_s3b`, `R165_s3b`, `C2List_s3b` (`d = 330`), and Main Bound -/

open Classical in
@[irreducible] noncomputable def inp45_2_s3b : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w2b
    sb45_2_w2b_OHV_eq.1 sb45_2_w2b_OHV_eq.2.1 sb45_2_w2b_OHV_eq.2.2
    J45_C21_out J45_C21_in J45_C21_out J45_C21_in
    J45_C21_out_indep J45_C21_in_indep J45_C21_out_sep_in J45_C21_out_sep_R45LN
    J45_C21_out_indep J45_C21_in_indep J45_C21_out_sep_in J45_C21_out_sep_R45LN

theorem inp45_2_s3b_fields :
    inp45_2_s3b.J0_N = sb45_2_w2b.P .N ∧ inp45_2_s3b.J0_A = sb45_2_w2b.P .A ∧
    inp45_2_s3b.J0_D = sb45_2_w2b.P .D ∧ inp45_2_s3b.JH_out = J45_C21_out ∧
    inp45_2_s3b.JH_in = J45_C21_in ∧ inp45_2_s3b.JV_out = J45_C21_out ∧
    inp45_2_s3b.JV_in = J45_C21_in := by
  unfold inp45_2_s3b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_s3b : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).sigma

theorem R70_B_s3b_def : R70_B_s3b = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).sigma := by
  unfold R70_B_s3b; rfl

theorem R70_B_s3b_w :
    R70_B_s3b.w .B = 748903653516972476587500512449819553 ∧
    R70_B_s3b.w .N = 370553778451176047412529422707057888 ∧
    R70_B_s3b.w .A = 183751381212525548799760796543561455 ∧
    R70_B_s3b.w .D = 253963676106999442225160916737306226 ∧
    R70_B_s3b.w .O = 69624394143816646322149712093531648 ∧
    R70_B_s3b.w .H = 69624394143816646322149712093531648 ∧
    R70_B_s3b.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .N = 370553778451176047412529422707057888 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .A = 253963676106999442225160916737306226 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .D = 183751381212525548799760796543561455 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_s3b).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_s3b
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_s3b_fields
    have cN : inp45_2_s3b.J0_N.card = 62558131606626578450506 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_s3b.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_s3b.J0_D.card = 24443432946593789923695 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_s3b.JH_out.card = 44530273667449530095796 := by rw [fHo]; exact J45_C21_out_card
    have cHi : inp45_2_s3b.JH_in.card = 77446833652456487706875 := by rw [fHi]; exact J45_C21_in_card
    have cVo : inp45_2_s3b.JV_out.card = 44530273667449530095796 := by rw [fVo]; exact J45_C21_out_card
    have cVi : inp45_2_s3b.JV_in.card = 77446833652456487706875 := by rw [fVi]; exact J45_C21_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    norm_num at hw
    exact hw
  rw [R70_B_s3b_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp45_3_s3b : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w2b
    sb45_3_w2b_OHV_eq.1 sb45_3_w2b_OHV_eq.2.1 sb45_3_w2b_OHV_eq.2.2
    J45_C21_out J45_C21_in J45_C21_out J45_C21_in
    J45_C21_out_indep J45_C21_in_indep J45_C21_out_sep_in J45_C21_out_sep_R45LN
    J45_C21_out_indep J45_C21_in_indep J45_C21_out_sep_in J45_C21_out_sep_R45LN

theorem inp45_3_s3b_fields :
    inp45_3_s3b.J0_N = sb45_3_w2b.P .N ∧ inp45_3_s3b.J0_A = sb45_3_w2b.P .A ∧
    inp45_3_s3b.J0_D = sb45_3_w2b.P .D ∧ inp45_3_s3b.JH_out = J45_C21_out ∧
    inp45_3_s3b.JH_in = J45_C21_in ∧ inp45_3_s3b.JV_out = J45_C21_out ∧
    inp45_3_s3b.JV_in = J45_C21_in := by
  unfold inp45_3_s3b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_s3b : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).sigma

theorem R60_B_s3b_def : R60_B_s3b = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).sigma := by
  unfold R60_B_s3b; rfl

theorem R60_B_s3b_w :
    R60_B_s3b.w .B = 5545626971717559029474668820641 ∧
    R60_B_s3b.w .N = 2828317858570705796395399753780 ∧
    R60_B_s3b.w .A = 1334608511135403518586853364227 ∧
    R60_B_s3b.w .D = 1832234407902744241902920639082 ∧
    R60_B_s3b.w .O = 511373705164411514168625235872 ∧
    R60_B_s3b.w .H = 511373705164411514168625235872 ∧
    R60_B_s3b.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .N = 2828317858570705796395399753780 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .A = 1832234407902744241902920639082 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .D = 1334608511135403518586853364227 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_s3b).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_s3b
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_s3b_fields
    have cN : inp45_3_s3b.J0_N.card = 62305331595426648226840 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_s3b.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_s3b.J0_D.card = 24709365655001304845169 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_s3b.JH_out.card = 44530273667449530095796 := by rw [fHo]; exact J45_C21_out_card
    have cHi : inp45_3_s3b.JH_in.card = 77446833652456487706875 := by rw [fHi]; exact J45_C21_in_card
    have cVo : inp45_3_s3b.JV_out.card = 44530273667449530095796 := by rw [fVo]; exact J45_C21_out_card
    have cVi : inp45_3_s3b.JV_in.card = 77446833652456487706875 := by rw [fVi]; exact J45_C21_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    norm_num at hw
    exact hw
  rw [R60_B_s3b_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_s3b {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_s3b : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_s3b : (∑ i : Fin 3, e165_s3b i) = 165 := by decide

@[irreducible] noncomputable def R3_165_s3b : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_s3b i))
  | ⟨0, _⟩ => R35_B_w2b
  | ⟨1, _⟩ => R70_B_s3b
  | ⟨2, _⟩ => R60_B_s3b

@[irreducible] noncomputable def R165_s3b : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_s3b R3_165_s3b BPZTables.S3b).mapIso (strongPowPiCast_s3b sum_e165_s3b)

theorem R165_s3b_def :
    R165_s3b = (Realisation.multiSubst e165_s3b R3_165_s3b BPZTables.S3b).mapIso (strongPowPiCast_s3b sum_e165_s3b) := by
  unfold R165_s3b; rfl

theorem R165_s3b_w :
    R165_s3b.w .B = 4253918041255813186596057610424540387288955123638114761647500609620404100851801905775 ∧
    R165_s3b.w .N = 889247346156141986023436064567019338181655739706019715376437682617137428788744519872 ∧
    R165_s3b.w .A = 1711213274686914868203395671224463776215139362706529088058521894018132931918036955711 ∧
    R165_s3b.w .D = 1821347269007489762288886835548298402557868331425564162602079696672124871811482834816 ∧
    R165_s3b.w .O = 0 ∧
    R165_s3b.w .H = 266456151137935410042873047708438675627326817564809996845109118742904495223543266304 ∧
    R165_s3b.w .V = 266456151137935410042873047708438675627326817564809996845109118742904495223543266304 := by
  have hw35 := R35_B_w2b_w; have hw70 := R70_B_s3b_w; have hw60 := R60_B_s3b_w
  have h0 : R3_165_s3b 0 = R35_B_w2b := by unfold R3_165_s3b; rfl
  have h1 : R3_165_s3b 1 = R70_B_s3b := by unfold R3_165_s3b; rfl
  have h2 : R3_165_s3b 2 = R60_B_s3b := by unfold R3_165_s3b; rfl
  have h35_fn : ∀ l, (R3_165_s3b 0).w l = match l with
      | .B => 834016390090402087 | .N => 497327393549474232 | .A => 220199827502021911
      | .D => 180115394328702096 | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun l => by
    rw [h0]; cases l
    · exact hw35.1
    · exact hw35.2.1
    · exact hw35.2.2.1
    · exact hw35.2.2.2.1
    · exact hw35.2.2.2.2.1
    · exact hw35.2.2.2.2.2.1
    · exact hw35.2.2.2.2.2.2
  have h70_fn : ∀ l, (R3_165_s3b 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370553778451176047412529422707057888
      | .A => 183751381212525548799760796543561455 | .D => 253963676106999442225160916737306226
      | .O => 69624394143816646322149712093531648 | .H => 69624394143816646322149712093531648
      | .V => 69624394143816646322149712093531648 := fun l => by
    rw [h1]; cases l
    · exact hw70.1
    · exact hw70.2.1
    · exact hw70.2.2.1
    · exact hw70.2.2.2.1
    · exact hw70.2.2.2.2.1
    · exact hw70.2.2.2.2.2.1
    · exact hw70.2.2.2.2.2.2
  have h60_fn : ∀ l, (R3_165_s3b 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828317858570705796395399753780
      | .A => 1334608511135403518586853364227 | .D => 1832234407902744241902920639082
      | .O => 511373705164411514168625235872 | .H => 511373705164411514168625235872
      | .V => 511373705164411514168625235872 := fun l => by
    rw [h2]; cases l
    · exact hw60.1
    · exact hw60.2.1
    · exact hw60.2.2.1
    · exact hw60.2.2.2.1
    · exact hw60.2.2.2.2.1
    · exact hw60.2.2.2.2.2.1
    · exact hw60.2.2.2.2.2.2
  have hprod : ∀ a : Letter, R165_s3b.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_s3b 0).w (x 0) * (R3_165_s3b 1).w (x 1) * (R3_165_s3b 2).w (x 2)).sum := by
    intro a
    rw [R165_s3b_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_s3b R3_165_s3b BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

def C2List_s3b : List (Fin 2 → Letter) :=
  [![.B, .B], ![.N, .V], ![.A, .H], ![.D, .V], ![.H, .D], ![.V, .N], ![.V, .A]]

theorem C2_s3b_ok : codeListOK C2List_s3b = true := rfl

private def e330_s3b : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_s3b : (∑ i : Fin 2, e330_s3b i) = 330 := by decide

def m330Card_s3b : ℕ :=
  20452254524523559342439173620178510518724614445895007247463225578627024066144262663198052700172557591154347592689150871394231991577232506249534094518619247258687125341217

theorem m330Card_s3b_le_pi : m330Card_s3b ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_s3b (fun _ => R165_s3b) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_s3b.w (x i)).sum = m330Card_s3b := by
    have hr := R165_s3b_w
    have hr_fn : ∀ l, R165_s3b.w l = match l with
        | .B => 4253918041255813186596057610424540387288955123638114761647500609620404100851801905775
        | .N => 889247346156141986023436064567019338181655739706019715376437682617137428788744519872
        | .A => 1711213274686914868203395671224463776215139362706529088058521894018132931918036955711
        | .D => 1821347269007489762288886835548298402557868331425564162602079696672124871811482834816
        | .O => 0
        | .H => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304
        | .V => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_s3b.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4253918041255813186596057610424540387288955123638114761647500609620404100851801905775
          | .N => 889247346156141986023436064567019338181655739706019715376437682617137428788744519872
          | .A => 1711213274686914868203395671224463776215139362706529088058521894018132931918036955711
          | .D => 1821347269007489762288886835548298402557868331425564162602079696672124871811482834816
          | .O => 0
          | .H => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304
          | .V => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304) *
          (match x 1 with
          | .B => 4253918041255813186596057610424540387288955123638114761647500609620404100851801905775
          | .N => 889247346156141986023436064567019338181655739706019715376437682617137428788744519872
          | .A => 1711213274686914868203395671224463776215139362706529088058521894018132931918036955711
          | .D => 1821347269007489762288886835548298402557868331425564162602079696672124871811482834816
          | .O => 0
          | .H => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304
          | .V => 266456151137935410042873047708438675627326817564809996845109118742904495223543266304) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_s3b]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_s3b sum_e330_s3b)))

theorem c7_lower_s3b_card :
    m330Card_s3b ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_s3b_le_pi

def c7_lower_num_s3b : ℕ := 3258838602444507
def c7_lower_den_s3b : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_s3b_pow_le :
    c7_lower_num_s3b ^ 330 ≤ c7_lower_den_s3b ^ 330 * m330Card_s3b :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_s3b :
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_s3b ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_s3b_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_s3b_pow_le

theorem c7_lower_s3b_gt_w2b :
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) := by
  norm_num [c7_lower_num_w2b, c7_lower_den_w2b, c7_lower_num_s3b, c7_lower_den_s3b]

set_option exponentiation.threshold 4096 in
theorem c7_lower_s3b_sharp :
    c7_lower_den_s3b ^ 330 * m330Card_s3b < (c7_lower_num_s3b + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
