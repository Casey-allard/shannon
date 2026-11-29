import ShannonC7.TandonLower
import ShannonC7.ParityPeakDataLower
import ShannonC7.Decimal

/-!
# Parity-Peak World-Record Heterogeneous Lower Bound (`d = 660`, `C₅` Non-Uniform Automorphism)

This module certifies the pure-kernel Shannon capacity lower bound for `C₇` at `d = 660`:
`3258838060196637 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)` (`m660Card`, 339 digits),
surpassing both `TandonLower`'s `d = 620` bound (`3.258835618853760`) and the external bundle's
uniform `M_660` bound (`3.258838060196527809...`) via the non-uniform 5D automorphism
`T₄ × T₄ × T₅` on the first 15D block of `C₅` (`J45pp_out.card = 44503522727863088449703`).

All proofs use strictly `{propext, Classical.choice, Quot.sound}` with zero `sorry`,
zero `native_decide`, zero `partial`, and zero imports from `AlphaC7Quad.lean` or its dependencies.
-/

namespace ShannonC7

open SimpleGraph TandonData ParityPeakData

/-! ## Section 1: Non-Uniform `T₄` Graph Isomorphism & `T₁₅(T₄ × T₄ × T₅)` Signature Bridge -/

section NonUnifT4AndSig15

def T4_iso : strongPow C7 5 ≃g strongPow C7 5 where
  toFun := T4_fn
  invFun := T4_inv
  left_inv x := by
    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩
    simp [T4_fn, T4_inv]
  right_inv x := by
    rcases x with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
    simp [T4_fn, T4_inv]
  map_rel_iff' := by
    intro u v
    have hneq : T4_fn u ≠ T4_fn v ↔ u ≠ v := by
      constructor
      · intro h heq; exact h (congrArg T4_fn heq)
      · intro h heq; apply h
        have hi := congrArg T4_inv heq
        rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
        rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
        simpa [T4_fn, T4_inv] using hi
    have hclose : (T4_fn u = T4_fn v ∨ (strongPow C7 5).Adj (T4_fn u) (T4_fn v)) ↔
        (u = v ∨ (strongPow C7 5).Adj u v) := by
      rw [strongPow5_close_iff, strongPow5_close_iff]
      rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
      rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
      simp only [T4_fn, c7_close_sub_iff]
      tauto
    constructor
    · intro hadj
      rcases hclose.mp (Or.inr hadj) with heq | h'
      · exact absurd heq (hneq.mp hadj.ne)
      · exact h'
    · intro hadj
      rcases hclose.mpr (Or.inr hadj) with heq | h'
      · exact absurd heq (hneq.mpr hadj.ne)
      · exact h'

def T4_pi_iso : strongPowPi C7 5 ≃g strongPowPi C7 5 :=
  (strongPowEquivPi C7 5).symm.trans (T4_iso.trans (strongPowEquivPi C7 5))

def T10_T4_pi_iso : strongPowPi C7 10 ≃g strongPowPi C7 10 :=
  (strongProdIsoAdd C7 5 5).symm.trans ((prodCongr T4_pi_iso T4_pi_iso).trans (strongProdIsoAdd C7 5 5))

def T15_T4_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=
  (strongProdIsoAdd C7 10 5).symm.trans ((prodCongr T10_T4_pi_iso T5_pi_iso).trans (strongProdIsoAdd C7 10 5))

def T30_T4_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  (strongProdIsoAdd C7 15 15).symm.trans ((prodCongr T15_T4_pi_iso T15_pi_iso).trans (strongProdIsoAdd C7 15 15))

def T45_nonunif_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  (strongProdIsoAdd C7 30 15).symm.trans ((prodCongr T30_T4_pi_iso T15_pi_iso).trans (strongProdIsoAdd C7 30 15))

theorem piSet5_map_T4 {t tT : Trie7 5}
    (hmap : trieAll (fun w => tT.memBool (T4_fn w)) t = true)
    (hcard : tT.card = t.card) :
    (piSet5 t).map T4_pi_iso.toEquiv.toEmbedding = piSet5 tT := by
  have hsub : t.toFinset.map T4_iso.toEquiv.toEmbedding ⊆ tT.toFinset := by
    intro y hy
    rcases Finset.mem_map.mp hy with ⟨x, hx, rfl⟩
    exact Trie7.mem_toFinset_iff_memBool.mpr ((trieAll_eq_true _ t).mp hmap x hx)
  have heq : t.toFinset.map T4_iso.toEquiv.toEmbedding = tT.toFinset := by
    apply Finset.eq_of_subset_of_card_le hsub
    rw [Finset.card_map, Trie7.toFinset_card, Trie7.toFinset_card, hcard]
  rw [piSet5_def, piSet5_def, ← heq, Finset.map_map, Finset.map_map]
  ext y
  simp only [Finset.mem_map, Function.Embedding.trans_apply, Equiv.coe_toEmbedding, T4_pi_iso]
  rfl

private theorem piSet5_map_rectAt_T4_fin (hf : Fin 20) :
    (piSet5 (rectAt hf.val)).map T4_pi_iso.toEquiv.toEmbedding = piSet5 (t4TRectAt hf.val) := by
  fin_cases hf
  · exact piSet5_map_T4 t4TRect0_map_ok t4TRect0_card_eq
  · exact piSet5_map_T4 t4TRect1_map_ok t4TRect1_card_eq
  · exact piSet5_map_T4 t4TRect2_map_ok t4TRect2_card_eq
  · exact piSet5_map_T4 t4TRect3_map_ok t4TRect3_card_eq
  · exact piSet5_map_T4 t4TRect4_map_ok t4TRect4_card_eq
  · exact piSet5_map_T4 t4TRect5_map_ok t4TRect5_card_eq
  · exact piSet5_map_T4 t4TRect6_map_ok t4TRect6_card_eq
  · exact piSet5_map_T4 t4TRect7_map_ok t4TRect7_card_eq
  · exact piSet5_map_T4 t4TRect8_map_ok t4TRect8_card_eq
  · exact piSet5_map_T4 t4TRect9_map_ok t4TRect9_card_eq
  · exact piSet5_map_T4 t4TRect10_map_ok t4TRect10_card_eq
  · exact piSet5_map_T4 t4TRect11_map_ok t4TRect11_card_eq
  · exact piSet5_map_T4 t4TRect12_map_ok t4TRect12_card_eq
  · exact piSet5_map_T4 t4TRect13_map_ok t4TRect13_card_eq
  · exact piSet5_map_T4 t4TRect14_map_ok t4TRect14_card_eq
  · exact piSet5_map_T4 t4TRect15_map_ok t4TRect15_card_eq
  · exact piSet5_map_T4 t4TRect16_map_ok t4TRect16_card_eq
  · exact piSet5_map_T4 t4TRect17_map_ok t4TRect17_card_eq
  · exact piSet5_map_T4 t4TRect18_map_ok t4TRect18_card_eq
  · exact piSet5_map_T4 t4TRect19_map_ok t4TRect19_card_eq

theorem piSet5_map_rectAt_T4 (i : Nat) (hi : i < 20) :
    (piSet5 (rectAt i)).map T4_pi_iso.toEquiv.toEmbedding = piSet5 (t4TRectAt i) :=
  piSet5_map_rectAt_T4_fin ⟨i, hi⟩

def vec16OfRects_T4 : List (Nat × Nat) → Vec16
  | [] => {}
  | (a, b) :: rest => (dist10_16_hist (histOf (t4TRectAt a)) (histOf (t4TRectAt b))).add (vec16OfRects_T4 rest)

theorem sum_biUnion_rectPi10_map_T10_T4 : ∀ (l : List (Nat × Nat)),
    rectListPairwiseDisj l = true →
    (∀ p ∈ l, p.1 < 20 ∧ p.2 < 20) →
    ∀ (g : Nat → Nat),
    ∑ z ∈ (l.toFinset.biUnion (fun p => rectPi10 p.1 p.2)).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) =
      vec16Eval (vec16OfRects_T4 l) g
  | [], _, _, g => by simp [vec16OfRects_T4, vec16Eval_zero]
  | (a, b) :: rest, hdisj, hbd, g => by
    simp only [rectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hb_ab := hbd (a, b) (by simp)
    have hbd_rest : ∀ p ∈ rest, p.1 < 20 ∧ p.2 < 20 := fun p hp => hbd p (List.mem_cons_of_mem _ hp)
    have ih := sum_biUnion_rectPi10_map_T10_T4 rest hdisj.2 hbd_rest g
    have hdisj_head : Disjoint (rectPi10 a b) (rest.toFinset.biUnion (fun p => rectPi10 p.1 p.2)) := by
      rw [Finset.disjoint_biUnion_right]
      intro ⟨a', b'⟩ hm
      exact rectPi10_disjoint (hdisj.1 (a', b') (List.mem_toFinset.mp hm))
    have hdisj_map : Disjoint ((rectPi10 a b).map T10_T4_pi_iso.toEquiv.toEmbedding)
        ((rest.toFinset.biUnion (fun p => rectPi10 p.1 p.2)).map T10_T4_pi_iso.toEquiv.toEmbedding) := by
      rw [Finset.disjoint_map]; exact hdisj_head
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union, Finset.sum_union hdisj_map, ih]
    have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
        prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
      fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
    have hmap_head : (rectPi10 a b).map T10_T4_pi_iso.toEquiv.toEmbedding =
        prodSet (piSet5 (t4TRectAt a)) (piSet5 (t4TRectAt b)) := by
      rw [rectPi10, hm, piSet5_map_rectAt_T4 a hb_ab.1, piSet5_map_rectAt_T4 b hb_ab.2]
    rw [hmap_head, ← eval_dist10_16_hist_pi, vec16OfRects_T4, vec16Eval_add]

theorem vec16OfRects_T4_outRects_eq : vec16OfRects_T4 outRects = d16_T4_TJout_val := by
  simp only [vec16OfRects_T4, outRects, t4TRectAt]
  rw [h_t4TRect0_eq, h_t4TRect1_eq, h_t4TRect2_eq, h_t4TRect3_eq, h_t4TRect6_eq, h_t4TRect8_eq,
      h_t4TRect9_eq, h_t4TRect10_eq, h_t4TRect13_eq, h_t4TRect14_eq,
      h_t4TRect16_eq, h_t4TRect17_eq, h_t4TRect18_eq, h_t4TRect19_eq]
  rw [v4_out_0_eq, v4_out_1_eq, v4_out_2_eq, v4_out_3_eq, v4_out_4_eq, v4_out_5_eq, v4_out_6_eq, v4_out_7_eq,
      v4_out_8_eq, v4_out_9_eq, v4_out_10_eq, v4_out_11_eq, v4_out_12_eq, v4_out_13_eq, v4_out_14_eq, v4_out_15_eq]
  rw [vec16_add_zero]
  exact d16_T4_TJout_val_eq

theorem vec16OfRects_T4_inRects_eq : vec16OfRects_T4 inRects = d16_T4_TJin_val := by
  simp only [vec16OfRects_T4, inRects, t4TRectAt]
  rw [h_t4TRect0_eq, h_t4TRect1_eq, h_t4TRect2_eq, h_t4TRect3_eq, h_t4TRect4_eq, h_t4TRect5_eq,
      h_t4TRect6_eq, h_t4TRect7_eq, h_t4TRect8_eq, h_t4TRect9_eq, h_t4TRect10_eq, h_t4TRect11_eq,
      h_t4TRect12_eq, h_t4TRect13_eq, h_t4TRect14_eq, h_t4TRect15_eq]
  rw [v4_in_0_eq, v4_in_1_eq, v4_in_2_eq, v4_in_3_eq, v4_in_4_eq, v4_in_5_eq, v4_in_6_eq, v4_in_7_eq,
      v4_in_8_eq, v4_in_9_eq, v4_in_10_eq, v4_in_11_eq, v4_in_12_eq, v4_in_13_eq, v4_in_14_eq, v4_in_15_eq,
      v4_in_16_eq, v4_in_17_eq, v4_in_18_eq, v4_in_19_eq, v4_in_20_eq]
  rw [vec16_add_zero]
  exact d16_T4_TJin_val_eq

theorem sum_T10_T4_J10_out (g : Nat → Nat) :
    ∑ z ∈ J10_out.map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TJout_val g := by
  rw [J10_out, sum_biUnion_rectPi10_map_T10_T4 outRects outRects_disj outRects_bound g, vec16OfRects_T4_outRects_eq]

theorem sum_T10_T4_J10_in (g : Nat → Nat) :
    ∑ z ∈ J10_in.map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TJin_val g := by
  rw [J10_in, sum_biUnion_rectPi10_map_T10_T4 inRects inRects_disj inRects_bound g, vec16OfRects_T4_inRects_eq]

theorem sum_T10_T4_P_B (g : Nat → Nat) :
    ∑ z ∈ (R10.P .B).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TB_val g := by
  have sL := baseR5.hsep
  have sR := baseR5.hsep
  have h12 : Disjoint (prodSet (baseR5.P .B) (baseR5.P .B)) (prodSet (baseR5.P .H) (baseR5.P .D)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (sL .B .H rfl))).disjoint
  have h123 : Disjoint (prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D))
      (prodSet (baseR5.P .V) (baseR5.P .A)) :=
    (Sep.union_left (prodSet_sep (dL := 5) (dR := 5) (Or.inl (sL .B .V rfl)))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 : Disjoint ((prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D)) ∪
      prodSet (baseR5.P .V) (baseR5.P .A)) (prodSet (baseR5.P .D) (baseR5.P .V)) :=
    (Sep.union_left (Sep.union_left (prodSet_sep (dL := 5) (dR := 5) (Or.inr (sR .B .V rfl)))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inr (sR .D .V rfl))))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 : Disjoint (((prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D)) ∪
      prodSet (baseR5.P .V) (baseR5.P .A)) ∪ prodSet (baseR5.P .D) (baseR5.P .V))
      (prodSet (baseR5.P .A) (baseR5.P .H)) :=
    (Sep.union_left (Sep.union_left (Sep.union_left
      (prodSet_sep (dL := 5) (dR := 5) (Or.inr (sR .B .H rfl)))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inl (sL .H .A rfl))))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inr (sR .A .H rfl))))
      (prodSet_sep (dL := 5) (dR := 5) (Or.inl (sL .D .A rfl)))).disjoint
  have hB : R10.P .B = prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D) ∪
      prodSet (baseR5.P .V) (baseR5.P .A) ∪ prodSet (baseR5.P .D) (baseR5.P .V) ∪
      prodSet (baseR5.P .A) (baseR5.P .H) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hB]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12345)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h1234)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h123)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, hm, hm, hm, baseR5_P_eq.1, baseR5_P_eq.2.2.2.2.2.1, baseR5_P_eq.2.2.2.1,
      baseR5_P_eq.2.2.2.2.2.2, baseR5_P_eq.2.2.1]
  rw [piSet5_map_T4 t4B5_map_ok t4B5_card_eq,
      piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq,
      piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq,
      piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq,
      piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi,
      ← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi]
  rw [h_t4B5_eq, h_t4PH5_eq, h_t4XH5_eq, h_t4PV5_eq, h_t4XV5_eq]
  have hr : vec16Eval d16_T4_TB_val g =
      vec16Eval (dist10_16_hist h_t4B5 h_t4B5) g + vec16Eval (dist10_16_hist h_t4PH5 h_t4XH5) g +
      vec16Eval (dist10_16_hist h_t4PV5 h_t4XV5) g + vec16Eval (dist10_16_hist h_t4XH5 h_t4PV5) g +
      vec16Eval (dist10_16_hist h_t4XV5 h_t4PH5) g := by
    rw [← d16_T4_TB_val_eq]; simp only [vec16Eval_add]; omega
  rw [hr]

theorem sum_T10_T4_P_O (g : Nat → Nat) :
    ∑ z ∈ (R10.P .O).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TS_val g := by
  have h12 : Disjoint (prodSet (baseR5.P .O) (baseR5.P .N)) (prodSet (baseR5.P .N) (baseR5.P .O)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (baseR5.hsep .O .N rfl))).disjoint
  have hO : R10.P .O = prodSet (baseR5.P .O) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .O) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hO, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.2.2.2.1, baseR5_P_eq.2.1]
  rw [piSet5_map_T4 t4S5_map_ok t4S5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4S5_eq, h_t4X05_eq, ← vec16Eval_add, d16_T4_TS_val_eq]

theorem sum_T10_T4_P_H (g : Nat → Nat) :
    ∑ z ∈ (R10.P .H).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TPH_val g := by
  have h12 : Disjoint (prodSet (baseR5.P .H) (baseR5.P .N)) (prodSet (baseR5.P .N) (baseR5.P .V)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (baseR5.hsep .H .N rfl))).disjoint
  have hH : R10.P .H = prodSet (baseR5.P .H) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .V) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hH, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.2.2.2.2.1, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.2.2.2]
  rw [piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq,
      piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4PH5_eq, h_t4X05_eq, h_t4PV5_eq,
      ← vec16Eval_add, d16_T4_TPH_val_eq]

theorem sum_T10_T4_P_V (g : Nat → Nat) :
    ∑ z ∈ (R10.P .V).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TPV_val g := by
  have h12 : Disjoint (prodSet (baseR5.P .V) (baseR5.P .N)) (prodSet (baseR5.P .N) (baseR5.P .H)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (baseR5.hsep .V .N rfl))).disjoint
  have hV : R10.P .V = prodSet (baseR5.P .V) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .H) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hV, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.2.2.2.2.2, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.2.2.1]
  rw [piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq,
      piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4PV5_eq, h_t4X05_eq, h_t4PH5_eq,
      ← vec16Eval_add, d16_T4_TPV_val_eq]

theorem sum_T10_T4_P_N (g : Nat → Nat) :
    ∑ z ∈ (R10.P .N).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TX0_val g := by
  have hdisj : Disjoint (prodSet (piSet5 tX05) (piSet5 tX05)) (prodSet (piSet5 tX15) (piSet5 tX15)) := by
    apply prodSet_disjoint (dL := 5) (dR := 5); left
    rw [piSet5_X15_eq, Finset.disjoint_union_right]
    refine ⟨?_, ?_⟩
    · have := (baseR5.hsep .N .A rfl).disjoint; rw [baseR5_P_eq.2.1, baseR5_P_eq.2.2.1] at this; exact this
    · have := (baseR5.hsep .N .D rfl).disjoint; rw [baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1] at this; exact this
  rw [R10_N_eq_X0_10, X0_10, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact hdisj)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4X15_map_ok t4X15_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4X05_eq, h_t4X15_eq, ← vec16Eval_add, d16_T4_TX0_val_eq]

theorem sum_T10_T4_P_D (g : Nat → Nat) :
    ∑ z ∈ (R10.P .D).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TXH_val g := by
  have h12 : Disjoint (prodSet (baseR5.P .D) (baseR5.P .N)) (prodSet (baseR5.P .N) (baseR5.P .A)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (baseR5.hsep .D .N rfl))).disjoint
  have hD : R10.P .D = prodSet (baseR5.P .D) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .A) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hD, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.2.2.1, baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  rw [piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq,
      piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4XH5_eq, h_t4X05_eq, h_t4XV5_eq,
      ← vec16Eval_add, d16_T4_TXH_val_eq]

theorem sum_T10_T4_P_A (g : Nat → Nat) :
    ∑ z ∈ (R10.P .A).map T10_T4_pi_iso.toEquiv.toEmbedding, g (sig10Pi z) = vec16Eval d16_T4_TXV_val g := by
  have h12 : Disjoint (prodSet (baseR5.P .A) (baseR5.P .N)) (prodSet (baseR5.P .N) (baseR5.P .D)) :=
    (prodSet_sep (dL := 5) (dR := 5) (Or.inl (baseR5.hsep .A .N rfl))).disjoint
  have hA : R10.P .A = prodSet (baseR5.P .A) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .D) := by
    simp only [R10_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hA, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T10_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T4_pi_iso.toEquiv.toEmbedding) (B.map T4_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T4_pi_iso T4_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.2.1, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  rw [piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq,
      piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq]
  rw [← eval_dist10_16_hist_pi, ← eval_dist10_16_hist_pi, h_t4XV5_eq, h_t4X05_eq, h_t4XH5_eq,
      ← vec16Eval_add, d16_T4_TXV_val_eq]

theorem sum_T15_T4_P_B (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .B).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TB_val g := by
  have sL := R10.hsep
  have sR := baseR5.hsep
  have h12 : Disjoint (prodSet (R10.P .B) (baseR5.P .B)) (prodSet (R10.P .H) (baseR5.P .D)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inl (sL .B .H rfl))).disjoint
  have h123 : Disjoint (prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D))
      (prodSet (R10.P .V) (baseR5.P .A)) :=
    (Sep.union_left (prodSet_sep (dL := 10) (dR := 5) (Or.inl (sL .B .V rfl)))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 : Disjoint ((prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D)) ∪
      prodSet (R10.P .V) (baseR5.P .A)) (prodSet (R10.P .D) (baseR5.P .V)) :=
    (Sep.union_left (Sep.union_left (prodSet_sep (dL := 10) (dR := 5) (Or.inr (sR .B .V rfl)))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inr (sR .D .V rfl))))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 : Disjoint (((prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D)) ∪
      prodSet (R10.P .V) (baseR5.P .A)) ∪ prodSet (R10.P .D) (baseR5.P .V))
      (prodSet (R10.P .A) (baseR5.P .H)) :=
    (Sep.union_left (Sep.union_left (Sep.union_left
      (prodSet_sep (dL := 10) (dR := 5) (Or.inr (sR .B .H rfl)))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inl (sL .H .A rfl))))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inr (sR .A .H rfl))))
      (prodSet_sep (dL := 10) (dR := 5) (Or.inl (sL .D .A rfl)))).disjoint
  rw [R15_het_P_B_O_eq.1]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12345)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h1234)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h123)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, hm, hm, hm, baseR5_P_eq.1, baseR5_P_eq.2.2.2.1, baseR5_P_eq.2.2.1,
      baseR5_P_eq.2.2.2.2.2.2, baseR5_P_eq.2.2.2.2.2.1]
  rw [piSet5_map_T5 tTB5_map_ok tTB5_card_eq,
      piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq,
      piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq,
      piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq,
      piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_B d5_TB5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_H d5_TXH5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_V d5_TXV5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_D d5_TPV5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_A d5_TPH5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g]
  have hr : vec16Eval d15_T4_TB_val g =
      vec16Eval (lift15 d16_T4_TB_val d5_TB5_val) g + vec16Eval (lift15 d16_T4_TPH_val d5_TXH5_val) g +
      vec16Eval (lift15 d16_T4_TPV_val d5_TXV5_val) g + vec16Eval (lift15 d16_T4_TXH_val d5_TPV5_val) g +
      vec16Eval (lift15 d16_T4_TXV_val d5_TPH5_val) g := by
    rw [← d15_T4_TB_val_eq]; simp only [vec16Eval_add]; omega
  rw [hr]

theorem sum_T15_T4_P_O (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .O).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TS_val g := by
  have h12 : Disjoint (prodSet (R10.P .O) (baseR5.P .N)) (prodSet (R10.P .N) (baseR5.P .O)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inl (R10.hsep .O .N rfl))).disjoint
  rw [R15_het_P_B_O_eq.2, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.2.1]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTS5_map_ok tTS5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_O d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_N d5_TS5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TS_val_eq]

theorem sum_T15_T4_P_H (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .H).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TPH_val g := by
  have h12 : Disjoint (prodSet (R10.P .H) (baseR5.P .N)) (prodSet (R10.P .N) (baseR5.P .V)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inl (R10.hsep .H .N rfl))).disjoint
  have hH : R15_het.P .H = prodSet (R10.P .H) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .V) := by
    simp only [R15_het_def, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, prodSet_def]
  rw [hH, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.2.2.2]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_H d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_N d5_TPV5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TPH_val_eq]

theorem sum_T15_T4_P_V (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .V).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TPV_val g := by
  have h12 : Disjoint (prodSet (R10.P .V) (baseR5.P .N)) (prodSet (R10.P .N) (baseR5.P .H)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inl (R10.hsep .V .N rfl))).disjoint
  have hV : R15_het.P .V = prodSet (R10.P .V) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .H) := by
    simp only [R15_het_def, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, prodSet_def]
  rw [hV, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.2.2.1]
  rw [piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_V d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_P_N d5_TPH5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TPV_val_eq]

theorem sum_T15_T4_P_N (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .N).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TX0_val g := by
  have h12 : Disjoint (prodSet (R10.P .N) (baseR5.P .N)) (prodSet J10_out (piSet5 tX15)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inl J10_out_sep_R10N.symm)).disjoint
  have hN : R15_het.P .N = prodSet (R10.P .N) (baseR5.P .N) ∪ prodSet J10_out (piSet5 tX15) := by
    rw [R15_het_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union]
    simp only [← prodSet_def]
    have hf : inp10.J0_N = R10.P .N ∧ inp10.JH_out = J10_out ∧ inp10.JV_out = J10_out := by
      unfold inp10; exact ⟨rfl, rfl, rfl⟩
    rw [hf.1, hf.2.1, hf.2.2, baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, Finset.union_assoc,
        ← prodSet_union_right, Finset.union_comm (piSet5 tXH5), ← piSet5_X15_eq]
  rw [hN, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTX15_map_ok tTX15_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_N d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_J10_out d5_TX15_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TX0_val_eq]

theorem sum_T15_T4_P_D (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .D).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TXH_val g := by
  have h12 : Disjoint (prodSet (R10.P .D) (baseR5.P .N)) (prodSet J10_in (baseR5.P .A)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hD : R15_het.P .D = prodSet (R10.P .D) (baseR5.P .N) ∪ prodSet J10_in (baseR5.P .A) := by
    rw [R15_het_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, prodSet_def]
    have hf : inp10.J0_D = R10.P .D ∧ inp10.JV_in = J10_in := by unfold inp10; exact ⟨rfl, rfl⟩
    rw [hf.1, hf.2]
  rw [hD, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, baseR5_P_eq.2.2.1,
      piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_D d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_J10_in d5_TXV5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TXH_val_eq]

theorem sum_T15_T4_P_A (g : Nat → Nat) :
    ∑ w ∈ (R15_het.P .A).map T15_T4_pi_iso.toEquiv.toEmbedding, g (sig15Pi w) = vec16Eval d15_T4_TXV_val g := by
  have h12 : Disjoint (prodSet (R10.P .A) (baseR5.P .N)) (prodSet J10_in (baseR5.P .D)) :=
    (prodSet_sep (dL := 10) (dR := 5) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hA : R15_het.P .A = prodSet (R10.P .A) (baseR5.P .N) ∪ prodSet J10_in (baseR5.P .D) := by
    rw [R15_het_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, prodSet_def]
    have hf : inp10.J0_A = R10.P .A ∧ inp10.JH_in = J10_in := by unfold inp10; exact ⟨rfl, rfl⟩
    rw [hf.1, hf.2]
  rw [hA, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T15_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T10_T4_pi_iso.toEquiv.toEmbedding) (B.map T5_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T10_T4_pi_iso T5_pi_iso A B
  rw [hm, hm, baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1,
      piSet5_map_T5 tTX05_map_ok tTX05_card_eq, piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq]
  rw [eval_lift15_prod sum_T10_T4_P_A d5_TX05_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      eval_lift15_prod sum_T10_T4_J10_in d5_TXH5_val_eq ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩ g,
      ← vec16Eval_add, d15_T4_TXV_val_eq]

end NonUnifT4AndSig15

/-! ## Section 2: 30D Convolution Bridge, `C₅ = 44503522727863088449703`, and `J45pp_out` -/

section SigBridge30AndC5

open scoped Classical

theorem R30L_AD_eq :
    R30L.P .A ∪ R30L.P .D =
      prodSet (R15_AX.P .A ∪ R15_AX.P .D) (R15_Ahet.sigma.P .N) ∪
      prodSet (R15_AX.P .N) (R15_Ahet.sigma.P .A ∪ R15_Ahet.sigma.P .D) := by
  rw [R30L_def, (R10_P_map_prodSet R15_AX R15_Ahet.sigma).2.1,
      (R10_P_map_prodSet R15_AX R15_Ahet.sigma).2.2]
  have hu : (prodSet (R15_AX.P .A) (R15_Ahet.sigma.P .N) ∪ prodSet (R15_AX.P .N) (R15_Ahet.sigma.P .D)) ∪
      (prodSet (R15_AX.P .D) (R15_Ahet.sigma.P .N) ∪ prodSet (R15_AX.P .N) (R15_Ahet.sigma.P .A)) =
      (prodSet (R15_AX.P .A) (R15_Ahet.sigma.P .N) ∪ prodSet (R15_AX.P .D) (R15_Ahet.sigma.P .N)) ∪
      (prodSet (R15_AX.P .N) (R15_Ahet.sigma.P .A) ∪ prodSet (R15_AX.P .N) (R15_Ahet.sigma.P .D)) := by
    ext z; simp only [Finset.mem_union]; tauto
  rw [hu, ← prodSet_union_left, ← prodSet_union_right]

noncomputable def sig30Pi (w : Fin 30 → ZMod 7) : Nat :=
  (if inNbr (strongPowPi C7 30) (R30L.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 30) (R30L.P .A ∪ R30L.P .D) w then 1 else 0)

theorem sig30Pi_lt (w : Fin 30 → ZMod 7) : sig30Pi w < 4 := by
  dsimp only [sig30Pi]; split_ifs <;> omega

private theorem idx30Of4_bit_eq (a3 a2 a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a3] [Decidable a2] [Decidable a1] [Decidable a0]
    [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    idx30Of4
      ((((if a3 then 8 else 0) + (if a2 then 4 else 0) + (if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 2) &&& 3)
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 3) =
      (if (a3 ∧ b1) ∨ (a2 ∧ b0) then 2 else 0) + (if (a2 ∧ b1) ∨ (a3 ∧ b0) then 1 else 0) := by
  dsimp only [idx30Of4]
  by_cases a3 <;> by_cases a2 <;> by_cases a1 <;> by_cases a0 <;>
  by_cases b3 <;> by_cases b2 <;> by_cases b1 <;> by_cases b0 <;> simp [*]

theorem idx30Of4_eq_sig30Pi (z x : Fin 15 → ZMod 7) :
    idx30Of4 ((sig15Pi z >>> 2) &&& 3) (sig15Pi x &&& 3) =
      sig30Pi (strongProdIsoAdd C7 15 15 (z, x)) := by
  have hn : inNbr (strongPowPi C7 30) (R30L.P .N) (strongProdIsoAdd C7 15 15 (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧ inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧
        inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .A ∪ R15_Ahet.sigma.P .D) x) := by
    rw [R30L_N_eq, inNbr_union, inNbr_prodSet (dL := 15) (dR := 15), inNbr_prodSet (dL := 15) (dR := 15)]
  have had : inNbr (strongPowPi C7 30) (R30L.P .A ∪ R30L.P .D) (strongProdIsoAdd C7 15 15 (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧ inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧
        inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .A ∪ R15_Ahet.sigma.P .D) x) := by
    rw [R30L_AD_eq, inNbr_union, inNbr_prodSet (dL := 15) (dR := 15), inNbr_prodSet (dL := 15) (dR := 15)]
  dsimp only [sig30Pi]
  simp only [hn, had, sig15Pi]
  exact idx30Of4_bit_eq _ _ _ _ _ _ _ _

theorem idx30Of4_lt (u v : Nat) : idx30Of4 u v < 16 := by
  dsimp [idx30Of4]
  have hlt16 : ∀ x1 x0 : Nat, x1 ≤ 1 → x0 ≤ 1 → (x1 <<< 1) ||| x0 < 16 := by
    intro x1 x0 hx1 hx0
    rcases (by omega : x1 = 0 ∨ x1 = 1) with rfl | rfl <;>
    rcases (by omega : x0 = 0 ∨ x0 = 1) with rfl | rfl <;> decide
  have hor1 : ∀ p q : Nat, p ≤ 1 → q ≤ 1 → (p ||| q) ≤ 1 := by
    intro p q hp hq
    rcases (by omega : p = 0 ∨ p = 1) with rfl | rfl <;>
    rcases (by omega : q = 0 ∨ q = 1) with rfl | rfl <;> decide
  exact hlt16 _ _
    (hor1 _ _ (Nat.le_trans Nat.and_le_right Nat.and_le_right) (Nat.le_trans Nat.and_le_right Nat.and_le_right))
    (hor1 _ _ (Nat.le_trans Nat.and_le_right Nat.and_le_right) (Nat.le_trans Nat.and_le_right Nat.and_le_right))

theorem eval_proj15U (d : Vec16) (g : Nat → Nat) :
    vec16Eval (proj15U d) g = vec16Eval d (fun s => g ((s >>> 2) &&& 3)) := by
  have hproj : ∀ (l : List (Fin 16)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc s => Vec16.addAt acc ((s.val >>> 2) &&& 3) (Vec16.get d s.val)) acc) g =
      vec16Eval acc g + (l.map (fun s => Vec16.get d s.val * g ((s.val >>> 2) &&& 3))).sum := by
    intro l acc
    induction l generalizing acc with
    | nil => simp
    | cons s rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      rw [ih]
      have hlt : (s.val >>> 2) &&& 3 < 16 := Nat.lt_of_le_of_lt Nat.and_le_right (by decide)
      rw [vec16Eval_addAt acc ⟨(s.val >>> 2) &&& 3, hlt⟩ _ g]
      dsimp only; omega
  change vec16Eval ((List.finRange 16).foldl _ ({} : Vec16)) g = _
  rw [hproj, vec16Eval_zero, zero_add, vec16Eval_eq_sum]
  exact list_sum_finRange_eq_sum_range (fun s => Vec16.get d s * g ((s >>> 2) &&& 3))

theorem eval_proj15V (d : Vec16) (g : Nat → Nat) :
    vec16Eval (proj15V d) g = vec16Eval d (fun s => g (s &&& 3)) := by
  have hproj : ∀ (l : List (Fin 16)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc s => Vec16.addAt acc (s.val &&& 3) (Vec16.get d s.val)) acc) g =
      vec16Eval acc g + (l.map (fun s => Vec16.get d s.val * g (s.val &&& 3))).sum := by
    intro l acc
    induction l generalizing acc with
    | nil => simp
    | cons s rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      rw [ih]
      have hlt : s.val &&& 3 < 16 := Nat.lt_of_le_of_lt Nat.and_le_right (by decide)
      rw [vec16Eval_addAt acc ⟨s.val &&& 3, hlt⟩ _ g]
      dsimp only; omega
  change vec16Eval ((List.finRange 16).foldl _ ({} : Vec16)) g = _
  rw [hproj, vec16Eval_zero, zero_add, vec16Eval_eq_sum]
  exact list_sum_finRange_eq_sum_range (fun s => Vec16.get d s * g (s &&& 3))

theorem eval_conv4 (dL dR : Vec16) (g : Nat → Nat) :
    vec16Eval (conv4 dL dR) g =
      vec16Eval dL (fun sL => vec16Eval dR (fun sR => g (idx30Of4 ((sL >>> 2) &&& 3) (sR &&& 3)))) := by
  let L4 := proj15U dL
  let R4 := proj15V dR
  have hinner : ∀ (u : Fin 4) (l : List (Fin 4)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc2 v => Vec16.addAt acc2 (idx30Of4 u.val v.val) (Vec16.get L4 u.val * Vec16.get R4 v.val)) acc) g =
      vec16Eval acc g + (l.map (fun v => (Vec16.get L4 u.val * Vec16.get R4 v.val) * g (idx30Of4 u.val v.val))).sum := by
    intro u l acc
    induction l generalizing acc with
    | nil => simp
    | cons v rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      rw [ih, vec16Eval_addAt acc ⟨idx30Of4 u.val v.val, idx30Of4_lt u.val v.val⟩ _ g]
      dsimp only; omega
  have houter : ∀ (l : List (Fin 4)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc u => (List.finRange 4).foldl
        (fun acc2 v => Vec16.addAt acc2 (idx30Of4 u.val v.val) (Vec16.get L4 u.val * Vec16.get R4 v.val)) acc) acc) g =
      vec16Eval acc g + (l.map (fun u => Vec16.get L4 u.val * ∑ v : Fin 4, Vec16.get R4 v.val * g (idx30Of4 u.val v.val))).sum := by
    intro l acc
    induction l generalizing acc with
    | nil => simp
    | cons u rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      rw [ih]
      rw [hinner]
      have hsum4 : (List.map (fun v : Fin 4 => (Vec16.get L4 u.val * Vec16.get R4 v.val) * g (idx30Of4 u.val v.val)) (List.finRange 4)).sum =
          Vec16.get L4 u.val * ∑ v : Fin 4, Vec16.get R4 v.val * g (idx30Of4 u.val v.val) := by
        rw [list_sum_finRange_eq_univ, Finset.mul_sum]
        congr 1; ext v; ring
      rw [hsum4]; omega
  have hfin4_sum : ∀ (V : Vec16) (f : Nat → Nat),
      (∑ u : Fin 4, Vec16.get V u.val * f u.val) = vec16Eval V (fun k => if k < 4 then f k else 0) := by
    intro V f
    rw [Fin.sum_univ_four]
    simp [vec16Eval, Vec16.get]
  have hdef : conv4 dL dR = (List.finRange 4).foldl (fun acc u => (List.finRange 4).foldl
      (fun acc2 v => Vec16.addAt acc2 (idx30Of4 u.val v.val) (Vec16.get L4 u.val * Vec16.get R4 v.val)) acc) ({} : Vec16) := rfl
  rw [hdef, houter, vec16Eval_zero, zero_add, list_sum_finRange_eq_univ]
  rw [hfin4_sum L4 (fun u => ∑ v : Fin 4, Vec16.get R4 v.val * g (idx30Of4 u v.val))]
  dsimp only [L4]; rw [eval_proj15U]
  congr 1; ext sL
  have hltL : (sL >>> 2) &&& 3 < 4 := Nat.lt_of_le_of_lt Nat.and_le_right (by decide)
  rw [if_pos hltL, hfin4_sum R4 (fun v => g (idx30Of4 ((sL >>> 2) &&& 3) v))]
  dsimp only [R4]; rw [eval_proj15V]
  congr 1; ext sR
  have hltR : sR &&& 3 < 4 := Nat.lt_of_le_of_lt Nat.and_le_right (by decide)
  rw [if_pos hltR]

theorem eval_conv4_prod {A B : Finset (Fin 15 → ZMod 7)} {dA dB : Vec16}
    (hA : ∀ h, ∑ z ∈ A, h (sig15Pi z) = vec16Eval dA h)
    (hB : ∀ h, ∑ x ∈ B, h (sig15Pi x) = vec16Eval dB h)
    (g : Nat → Nat) :
    ∑ w ∈ prodSet A B, g (sig30Pi w) = vec16Eval (conv4 dA dB) g := by
  rw [eval_conv4, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
  have hinner : ∀ z, (∑ x ∈ B, g (sig30Pi (strongProdIsoAdd C7 15 15 (z, x)))) =
      vec16Eval dB (fun sR => g (idx30Of4 ((sig15Pi z >>> 2) &&& 3) (sR &&& 3))) := by
    intro z
    have hs : ∀ x, g (sig30Pi (strongProdIsoAdd C7 15 15 (z, x))) =
        g (idx30Of4 ((sig15Pi z >>> 2) &&& 3) (sig15Pi x &&& 3)) :=
      fun x => congrArg g (idx30Of4_eq_sig30Pi z x).symm
    simp_rw [hs]
    exact hB (fun sR => g (idx30Of4 ((sig15Pi z >>> 2) &&& 3) (sR &&& 3)))
  rw [Finset.sum_congr rfl (fun z _ => hinner z)]
  exact hA (fun sL => vec16Eval dB (fun sR => g (idx30Of4 ((sL >>> 2) &&& 3) (sR &&& 3))))

theorem sum_T30_T4_P_B (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .B).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TB_val g := by
  have sL := R15_het.hsep; have sR := R15_het.hsep
  have h12 : Disjoint (prodSet (R15_het.P .B) (R15_het.P .B)) (prodSet (R15_het.P .H) (R15_het.P .D)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (sL .B .H rfl))).disjoint
  have h123 : Disjoint (prodSet (R15_het.P .B) (R15_het.P .B) ∪ prodSet (R15_het.P .H) (R15_het.P .D))
      (prodSet (R15_het.P .V) (R15_het.P .A)) :=
    (Sep.union_left (prodSet_sep (dL := 15) (dR := 15) (Or.inl (sL .B .V rfl)))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 : Disjoint ((prodSet (R15_het.P .B) (R15_het.P .B) ∪ prodSet (R15_het.P .H) (R15_het.P .D)) ∪
      prodSet (R15_het.P .V) (R15_het.P .A)) (prodSet (R15_het.P .D) (R15_het.P .V)) :=
    (Sep.union_left (Sep.union_left (prodSet_sep (dL := 15) (dR := 15) (Or.inr (sR .B .V rfl)))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inr (sR .D .V rfl))))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 : Disjoint (((prodSet (R15_het.P .B) (R15_het.P .B) ∪ prodSet (R15_het.P .H) (R15_het.P .D)) ∪
      prodSet (R15_het.P .V) (R15_het.P .A)) ∪ prodSet (R15_het.P .D) (R15_het.P .V))
      (prodSet (R15_het.P .A) (R15_het.P .H)) :=
    (Sep.union_left (Sep.union_left (Sep.union_left
      (prodSet_sep (dL := 15) (dR := 15) (Or.inr (sR .B .H rfl)))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inl (sL .H .A rfl))))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inr (sR .A .H rfl))))
      (prodSet_sep (dL := 15) (dR := 15) (Or.inl (sL .D .A rfl)))).disjoint
  rw [R30pp_P_B_O_eq.1]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12345)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h1234)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h123)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm, hm, hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_B sum_T15_P_B g,
      eval_conv4_prod sum_T15_T4_P_H sum_T15_P_D g,
      eval_conv4_prod sum_T15_T4_P_V sum_T15_P_A g,
      eval_conv4_prod sum_T15_T4_P_D sum_T15_P_V g,
      eval_conv4_prod sum_T15_T4_P_A sum_T15_P_H g]
  have hr : vec16Eval d30_T4_TB_val g =
      vec16Eval (conv4 d15_T4_TB_val d15_TB_val) g + vec16Eval (conv4 d15_T4_TPH_val d15_TXH_val) g +
      vec16Eval (conv4 d15_T4_TPV_val d15_TXV_val) g + vec16Eval (conv4 d15_T4_TXH_val d15_TPV_val) g +
      vec16Eval (conv4 d15_T4_TXV_val d15_TPH_val) g := by
    rw [← d30_T4_TB_val_eq]; simp only [vec16Eval_add]; omega
  rw [hr]

theorem sum_T30_T4_P_O (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .O).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TS_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .O) (R15_het.P .N)) (prodSet (R15_het.P .N) (R15_het.P .O)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_het.hsep .O .N rfl))).disjoint
  rw [R30pp_P_B_O_eq.2, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_O sum_T15_P_N g,
      eval_conv4_prod sum_T15_T4_P_N sum_T15_P_O g,
      ← vec16Eval_add, d30_T4_TS_val_eq]

theorem sum_T30_T4_P_H (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .H).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TPH_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .H) (R15_het.P .N)) (prodSet (R15_het.P .N) (R15_het.P .V)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_het.hsep .H .N rfl))).disjoint
  have hH : R30pp.P .H = prodSet (R15_het.P .H) (R15_het.P .N) ∪ prodSet (R15_het.P .N) (R15_het.P .V) := by
    simp only [R30pp_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hH, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_H sum_T15_P_N g,
      eval_conv4_prod sum_T15_T4_P_N sum_T15_P_V g,
      ← vec16Eval_add, d30_T4_TPH_val_eq]

theorem sum_T30_T4_P_V (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .V).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TPV_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .V) (R15_het.P .N)) (prodSet (R15_het.P .N) (R15_het.P .H)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_het.hsep .V .N rfl))).disjoint
  have hV : R30pp.P .V = prodSet (R15_het.P .V) (R15_het.P .N) ∪ prodSet (R15_het.P .N) (R15_het.P .H) := by
    simp only [R30pp_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hV, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_V sum_T15_P_N g,
      eval_conv4_prod sum_T15_T4_P_N sum_T15_P_H g,
      ← vec16Eval_add, d30_T4_TPV_val_eq]

theorem sum_T30_T4_P_D (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .D).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TXH_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .D) (R15_het.P .N)) (prodSet (R15_het.P .N) (R15_het.P .A)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_het.hsep .D .N rfl))).disjoint
  have hD : R30pp.P .D = prodSet (R15_het.P .D) (R15_het.P .N) ∪ prodSet (R15_het.P .N) (R15_het.P .A) := by
    simp only [R30pp_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hD, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_D sum_T15_P_N g,
      eval_conv4_prod sum_T15_T4_P_N sum_T15_P_A g,
      ← vec16Eval_add, d30_T4_TXH_val_eq]

theorem sum_T30_T4_P_A (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .A).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TXV_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .A) (R15_het.P .N)) (prodSet (R15_het.P .N) (R15_het.P .D)) :=
    (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_het.hsep .A .N rfl))).disjoint
  have hA : R30pp.P .A = prodSet (R15_het.P .A) (R15_het.P .N) ∪ prodSet (R15_het.P .N) (R15_het.P .D) := by
    simp only [R30pp_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]
  rw [hA, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  rw [eval_conv4_prod sum_T15_T4_P_A sum_T15_P_N g,
      eval_conv4_prod sum_T15_T4_P_N sum_T15_P_D g,
      ← vec16Eval_add, d30_T4_TXV_val_eq]

theorem sum_T30_T4_P_N (g : Nat → Nat) :
    ∑ w ∈ (R30pp.P .N).map T30_T4_pi_iso.toEquiv.toEmbedding, g (sig30Pi w) = vec16Eval d30_T4_TX0_val g := by
  have h12 : Disjoint (prodSet (R15_het.P .N) (R15_het.P .N))
      (prodSet (R15_het.P .D ∪ R15_het.P .A) (R15_het.P .D ∪ R15_het.P .A)) :=
    (prodSet_sep (dL := 15) (dR := 15)
      (Or.inl (Sep.union_right (R15_het.hsep .N .D rfl) (R15_het.hsep .N .A rfl)))).disjoint
  have hN : R30pp.P .N = prodSet (R15_het.P .N) (R15_het.P .N) ∪
      prodSet (R15_het.P .D ∪ R15_het.P .A) (R15_het.P .D ∪ R15_het.P .A) := by
    rw [R30pp_def, (R10_P_map_prodSet R15_het R15_het).1, Finset.union_comm (R15_het.P .A)]
  rw [hN, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  have hm : ∀ A B, (prodSet A B).map T30_T4_pi_iso.toEquiv.toEmbedding =
      prodSet (A.map T15_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T15_T4_pi_iso T15_pi_iso A B
  rw [hm, hm]
  have hDA_T4 : ∀ h, ∑ w ∈ (R15_het.P .D ∪ R15_het.P .A).map T15_T4_pi_iso.toEquiv.toEmbedding, h (sig15Pi w) =
      vec16Eval (d15_T4_TXH_val.add d15_T4_TXV_val) h := by
    intro h
    rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact (R15_het.hsep .D .A rfl).disjoint),
        sum_T15_T4_P_D, sum_T15_T4_P_A, vec16Eval_add]
  have hDA_T5 : ∀ h, ∑ w ∈ (R15_het.P .D ∪ R15_het.P .A).map T15_pi_iso.toEquiv.toEmbedding, h (sig15Pi w) =
      vec16Eval (d15_TXH_val.add d15_TXV_val) h := by
    intro h
    rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact (R15_het.hsep .D .A rfl).disjoint),
        sum_T15_P_D, sum_T15_P_A, vec16Eval_add]
  rw [eval_conv4_prod sum_T15_T4_P_N sum_T15_P_N g,
      eval_conv4_prod hDA_T4 hDA_T5 g,
      ← vec16Eval_add, d30_T4_TX0_val_eq]

theorem countAvoid45_eq (d30L d15R : Vec16) :
    countAvoid45 d30L d15R =
      vec16Eval d30L (fun u => if u < 4 then vec16Eval d15R (fun sR =>
        if ((((u >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) ||| ((u &&& 1) &&& (sR &&& 1))) == 0 then 1 else 0) else 0) := by
  have hdef : countAvoid45 d30L d15R = ((List.finRange 4).foldl (fun acc u => (List.finRange 4).foldl (fun acc2 v =>
      if ((((u.val >>> 1) &&& 1) &&& ((v.val >>> 1) &&& 1)) ||| ((u.val &&& 1) &&& (v.val &&& 1))) == 0 then
        acc2 + Vec16.get d30L u.val * Vec16.get (proj15V d15R) v.val
      else acc2) acc) 0) := rfl
  have htb30 : Nat.testBit 3 0 = true := by decide
  have htb31 : Nat.testBit 3 1 = true := by decide
  have hbitsR : ∀ sR : Nat, ((sR &&& 3) >>> 1) &&& 1 = (sR >>> 1) &&& 1 ∧
      (sR &&& 3) &&& 1 = sR &&& 1 := by
    intro sR
    constructor
    · apply Nat.eq_of_testBit_eq; intro k
      simp only [Nat.testBit_and, Nat.testBit_shiftRight, nat_testBit_one]
      by_cases hk : k = 0 <;> simp [hk, htb31]
    · apply Nat.eq_of_testBit_eq; intro k
      simp only [Nat.testBit_and, nat_testBit_one]
      by_cases hk : k = 0 <;> simp [hk, htb30]
  rw [hdef, countAvoid30_aux d30L (proj15V d15R)]
  refine congrArg (vec16Eval d30L) (funext fun u => ?_)
  split_ifs with hu
  · rw [eval_proj15V]
    refine congrArg (vec16Eval d15R) (funext fun sR => ?_)
    have hltR : sR &&& 3 < 4 := Nat.lt_of_le_of_lt Nat.and_le_right (by decide)
    rw [if_pos hltR, (hbitsR sR).1, (hbitsR sR).2]
  · rfl

private theorem avoid45_bit_eq (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    (let u := (if a1 then 2 else 0) + (if a0 then 1 else 0)
     let xR := (if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)
     if (((((u >>> 1) &&& 1) &&& ((xR >>> 1) &&& 1)) ||| ((u &&& 1) &&& (xR &&& 1))) == 0)
     then 1 else 0) =
    if ¬ ((a1 ∧ b1) ∨ (a0 ∧ b0)) then 1 else 0 := by
  dsimp only
  by_cases a1 <;> by_cases a0 <;>
  by_cases b3 <;> by_cases b2 <;> by_cases b1 <;> by_cases b0 <;> simp [*]

@[irreducible] def R45L : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30L R15_Ahet.sigma

theorem R45L_def : R45L = s2aProd R30L R15_Ahet.sigma := by unfold R45L; rfl

theorem R45L_N_eq :
    R45L.P .N = prodSet (R30L.P .N) (R15_Ahet.sigma.P .N) ∪
      prodSet (R30L.P .A ∪ R30L.P .D) (R15_Ahet.sigma.P .A ∪ R15_Ahet.sigma.P .D) := by
  rw [R45L_def, (R10_P_map_prodSet R30L R15_Ahet.sigma).1]

theorem R45L_w :
    R45L.w .B = 112077037888678605433895 ∧ R45L.w .N = 65158787861628362733026 ∧
    R45L.w .A = 32187352499108081780050 ∧ R45L.w .D = 23441867130942937701051 ∧
    R45L.w .O = 9870259844607552716232 ∧ R45L.w .H = 9870259844607552716232 ∧
    R45L.w .V = 9870259844607552716232 := by
  rw [R45L_def]
  have hw := w_s2aProd R30L R15_Ahet.sigma
  rcases R30L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] def R45pp : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30pp R15_het

theorem R45pp_def : R45pp = s2aProd R30pp R15_het := by unfold R45pp; rfl

theorem R45pp_w :
    R45pp.w .B = 112096025294048612286119 ∧ R45pp.w .N = 65108669657512949402662 ∧
    R45pp.w .A = 27303739059733499920575 ∧ R45pp.w .D = 28388579262658256500170 ∧
    R45pp.w .O = 9851892455114763436872 ∧ R45pp.w .H = 9851892455114763436872 ∧
    R45pp.w .V = 9851892455114763436872 := by
  rw [R45pp_def]
  have hw := w_s2aProd R30pp R15_het
  rcases R30pp_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_het_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

theorem R45pp_P_B_O_eq :
    R45pp.P .B = prodSet (R30pp.P .B) (R15_het.P .B) ∪ prodSet (R30pp.P .H) (R15_het.P .D) ∪
      prodSet (R30pp.P .V) (R15_het.P .A) ∪ prodSet (R30pp.P .D) (R15_het.P .V) ∪
      prodSet (R30pp.P .A) (R15_het.P .H) ∧
    R45pp.P .O = prodSet (R30pp.P .O) (R15_het.P .N) ∪ prodSet (R30pp.P .N) (R15_het.P .O) := by
  constructor <;> simp only [R45pp_def, s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, prodSet_def]

@[irreducible] def J45pp : Finset (Fin 45 → ZMod 7) :=
  (R45pp.P .B ∪ R45pp.P .O).map T45_nonunif_iso.toEquiv.toEmbedding

theorem J45pp_def : J45pp = (R45pp.P .B ∪ R45pp.P .O).map T45_nonunif_iso.toEquiv.toEmbedding := by
  unfold J45pp; rfl

theorem J45pp_indep : (strongPowPi C7 45).IsIndepSet (J45pp : Set (Fin 45 → ZMod 7)) := by
  have hi : (strongPowPi C7 45).IsIndepSet ((R45pp.P .B ∪ R45pp.P .O : Finset (Fin 45 → ZMod 7)) : Set (Fin 45 → ZMod 7)) :=
    isIndepSet_union_of_sep (R45pp.hindep .B) (R45pp.hindep .O) (R45pp.hsep .B .O rfl)
  intro x hx y hy hne hadj
  rw [J45pp_def] at hx hy
  rcases Finset.mem_map.mp (Finset.mem_coe.mp hx) with ⟨x', hx', rfl⟩
  rcases Finset.mem_map.mp (Finset.mem_coe.mp hy) with ⟨y', hy', rfl⟩
  exact hi hx' hy' (fun h => hne (congrArg T45_nonunif_iso h)) ((T45_nonunif_iso.map_rel_iff).mp hadj)

theorem J45pp_card : J45pp.card = 121947917749163375722991 := by
  rw [J45pp_def, Finset.card_map, Finset.card_union_of_disjoint (R45pp.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R45pp_w.1, R45pp_w.2.2.2.2.1]

noncomputable def J45pp_out : Finset (Fin 45 → ZMod 7) :=
  J45pp.filter (fun w => ¬ inNbr (strongPowPi C7 45) (R45L.P .N) w)

noncomputable def J45pp_in : Finset (Fin 45 → ZMod 7) :=
  J45pp \ J45pp_out

theorem J45pp_out_indep : (strongPowPi C7 45).IsIndepSet (J45pp_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45pp_indep (Finset.filter_subset _ J45pp)

theorem J45pp_in_indep : (strongPowPi C7 45).IsIndepSet (J45pp_in : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45pp_indep Finset.sdiff_subset

theorem J45pp_out_sep_in : Sep (strongPowPi C7 45) J45pp_out J45pp_in :=
  fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45pp_indep (Finset.filter_subset _ J45pp hx)
    (Finset.mem_sdiff.mp hy).1 (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

theorem J45pp_out_sep_R45LN : Sep (strongPowPi C7 45) J45pp_out (R45L.P .N) := by
  rw [sep_iff_not_inNbr]
  intro w hw
  exact (Finset.mem_filter.mp hw).2

theorem J45pp_out_card : J45pp_out.card = 44503522727863088449703 := by
  rw [J45pp_out, Finset.card_filter]
  have sL := R30pp.hsep
  have sR := R15_het.hsep
  have h12 : Disjoint (prodSet (R30pp.P .B) (R15_het.P .B)) (prodSet (R30pp.P .H) (R15_het.P .D)) :=
    (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .B .H rfl))).disjoint
  have h123 : Disjoint (prodSet (R30pp.P .B) (R15_het.P .B) ∪ prodSet (R30pp.P .H) (R15_het.P .D))
      (prodSet (R30pp.P .V) (R15_het.P .A)) :=
    (Sep.union_left (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .B .V rfl)))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 : Disjoint ((prodSet (R30pp.P .B) (R15_het.P .B) ∪ prodSet (R30pp.P .H) (R15_het.P .D)) ∪
      prodSet (R30pp.P .V) (R15_het.P .A)) (prodSet (R30pp.P .D) (R15_het.P .V)) :=
    (Sep.union_left (Sep.union_left (prodSet_sep (dL := 30) (dR := 15) (Or.inr (sR .B .V rfl)))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inr (sR .D .V rfl))))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 : Disjoint (((prodSet (R30pp.P .B) (R15_het.P .B) ∪ prodSet (R30pp.P .H) (R15_het.P .D)) ∪
      prodSet (R30pp.P .V) (R15_het.P .A)) ∪ prodSet (R30pp.P .D) (R15_het.P .V))
      (prodSet (R30pp.P .A) (R15_het.P .H)) :=
    (Sep.union_left (Sep.union_left (Sep.union_left
      (prodSet_sep (dL := 30) (dR := 15) (Or.inr (sR .B .H rfl)))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .H .A rfl))))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inr (sR .A .H rfl))))
      (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .D .A rfl)))).disjoint
  have hO12 : Disjoint (prodSet (R30pp.P .O) (R15_het.P .N)) (prodSet (R30pp.P .N) (R15_het.P .O)) :=
    (prodSet_sep (dL := 30) (dR := 15) (Or.inl (sL .O .N rfl))).disjoint
  have hBO : Disjoint (R45pp.P .B) (R45pp.P .O) := (R45pp.hsep .B .O rfl).disjoint
  rw [J45pp_def, Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact hBO)]
  rw [R45pp_P_B_O_eq.1, R45pp_P_B_O_eq.2]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12345)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h1234)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h123)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact h12)]
  rw [Finset.map_union, Finset.sum_union (by rw [Finset.disjoint_map]; exact hO12)]
  have hm : ∀ A B, (prodSet A B).map T45_nonunif_iso.toEquiv.toEmbedding =
      prodSet (A.map T30_T4_pi_iso.toEquiv.toEmbedding) (B.map T15_pi_iso.toEquiv.toEmbedding) :=
    fun A B => prodSet_map_iso T30_T4_pi_iso T15_pi_iso A B
  rw [hm, hm, hm, hm, hm, hm, hm]
  let f45 : (Fin 45 → ZMod 7) → Nat := fun w => if ¬ inNbr (strongPowPi C7 45) (R45L.P .N) w then 1 else 0
  have hprod_sum : ∀ (A : Finset (Fin 30 → ZMod 7)) (B : Finset (Fin 15 → ZMod 7)) (dA dB : Vec16),
      (∀ h, ∑ z ∈ A, h (sig30Pi z) = vec16Eval dA h) →
      (∀ h, ∑ x ∈ B, h (sig15Pi x) = vec16Eval dB h) →
      (∑ w ∈ prodSet A B, f45 w) = countAvoid45 dA dB := by
    intro A B dA dB hA hB
    rw [countAvoid45_eq, prodSet_def, Finset.sum_map, Finset.sum_product]
    simp only [Equiv.toEmbedding_apply]
    have hin : ∀ z x, (f45 ((strongProdIsoAdd C7 30 15).toEquiv (z, x))) =
        (if (((((sig30Pi z >>> 1) &&& 1) &&& ((sig15Pi x >>> 1) &&& 1)) |||
              ((sig30Pi z &&& 1) &&& (sig15Pi x &&& 1))) == 0) then 1 else 0) := by
      intro z x
      dsimp only [f45]
      have hnb : inNbr (strongPowPi C7 45) (R45L.P .N) ((strongProdIsoAdd C7 30 15).toEquiv (z, x)) ↔
          (inNbr (strongPowPi C7 30) (R30L.P .N) z ∧ inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .N) x) ∨
          (inNbr (strongPowPi C7 30) (R30L.P .A ∪ R30L.P .D) z ∧
            inNbr (strongPowPi C7 15) (R15_Ahet.sigma.P .A ∪ R15_Ahet.sigma.P .D) x) := by
        rw [R45L_N_eq]
        change inNbr (strongPowPi C7 45) _ (strongProdIsoAdd C7 30 15 (z, x)) ↔ _
        rw [inNbr_union, inNbr_prodSet (dL := 30) (dR := 15), inNbr_prodSet (dL := 30) (dR := 15)]
      simp only [hnb, sig30Pi, sig15Pi]
      exact (avoid45_bit_eq _ _ _ _ _ _).symm
    rw [Finset.sum_congr rfl (fun z _ => Finset.sum_congr rfl (fun x _ => hin z x))]
    have hinner : ∀ z, (∑ x ∈ B, (if (((((sig30Pi z >>> 1) &&& 1) &&& ((sig15Pi x >>> 1) &&& 1)) |||
        ((sig30Pi z &&& 1) &&& (sig15Pi x &&& 1))) == 0) then 1 else 0)) =
        vec16Eval dB (fun sR => if (((((sig30Pi z >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) |||
        ((sig30Pi z &&& 1) &&& (sR &&& 1))) == 0) then 1 else 0) :=
      fun z => hB (fun sR => if (((((sig30Pi z >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) |||
        ((sig30Pi z &&& 1) &&& (sR &&& 1))) == 0) then 1 else 0)
    rw [Finset.sum_congr rfl (fun z _ => hinner z)]
    have houter : (∑ z ∈ A, vec16Eval dB (fun sR => if (((((sig30Pi z >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) |||
        ((sig30Pi z &&& 1) &&& (sR &&& 1))) == 0) then 1 else 0)) =
        ∑ z ∈ A, (if sig30Pi z < 4 then vec16Eval dB (fun sR => if (((((sig30Pi z >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) |||
        ((sig30Pi z &&& 1) &&& (sR &&& 1))) == 0) then 1 else 0) else 0) := by
      apply Finset.sum_congr rfl; intro z _; rw [if_pos (sig30Pi_lt z)]
    rw [houter]
    exact hA (fun u => if u < 4 then vec16Eval dB (fun sR => if (((((u >>> 1) &&& 1) &&& ((sR >>> 1) &&& 1)) |||
        ((u &&& 1) &&& (sR &&& 1))) == 0) then 1 else 0) else 0)
  change (∑ w ∈ prodSet ((R30pp.P .B).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .B).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
         (∑ w ∈ prodSet ((R30pp.P .H).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .D).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
         (∑ w ∈ prodSet ((R30pp.P .V).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .A).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
         (∑ w ∈ prodSet ((R30pp.P .D).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .V).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
         (∑ w ∈ prodSet ((R30pp.P .A).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .H).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
        ((∑ w ∈ prodSet ((R30pp.P .O).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .N).map T15_pi_iso.toEquiv.toEmbedding), f45 w) +
         (∑ w ∈ prodSet ((R30pp.P .N).map T30_T4_pi_iso.toEquiv.toEmbedding) ((R15_het.P .O).map T15_pi_iso.toEquiv.toEmbedding), f45 w)) =
         44503522727863088449703
  rw [hprod_sum _ _ d30_T4_TB_val d15_TB_val sum_T30_T4_P_B sum_T15_P_B,
      hprod_sum _ _ d30_T4_TPH_val d15_TXH_val sum_T30_T4_P_H sum_T15_P_D,
      hprod_sum _ _ d30_T4_TPV_val d15_TXV_val sum_T30_T4_P_V sum_T15_P_A,
      hprod_sum _ _ d30_T4_TXH_val d15_TPV_val sum_T30_T4_P_D sum_T15_P_V,
      hprod_sum _ _ d30_T4_TXV_val d15_TPH_val sum_T30_T4_P_A sum_T15_P_H,
      hprod_sum _ _ d30_T4_TS_val d15_TX0_val sum_T30_T4_P_O sum_T15_P_N,
      hprod_sum _ _ d30_T4_TX0_val d15_TS_val sum_T30_T4_P_N sum_T15_P_O]
  rw [c5_0_val_eq, c5_2_val_eq, c5_3_val_eq, c5_5_val_eq, c5_6_val_eq, c5_1_val_eq, c5_4_val_eq]
  rw [← c5_exact_val_eq]; omega

theorem J45pp_in_card : J45pp_in.card = 77444395021300287273288 := by
  rw [J45pp_in, Finset.card_sdiff_of_subset (by rw [J45pp_out]; exact Finset.filter_subset _ J45pp),
      J45pp_card, J45pp_out_card]

end SigBridge30AndC5

/-! ## Section 3: `R15_JJ` & `C₃ = 14045805` (`X15_out_sub` Avoiding `R15_AX.P .N`) -/

section C3AndR15JJ

open scoped Classical

@[irreducible] def inp10A_JJ : HetLeftInput R10A :=
  HetLeftInput.ofSiblingAndParts R10A R10A rfl rfl rfl
    J10_out J10_in J10_out J10_in
    J10_out_indep J10_in_indep J10_out_sep_in (R10A_N_eq_R10_N ▸ J10_out_sep_R10N)
    J10_out_indep J10_in_indep J10_out_sep_in (R10A_N_eq_R10_N ▸ J10_out_sep_R10N)

theorem inp10A_JJ_fields :
    inp10A_JJ.J0_N = R10A.P .N ∧ inp10A_JJ.J0_A = R10A.P .A ∧ inp10A_JJ.J0_D = R10A.P .D ∧
    inp10A_JJ.JH_out = J10_out ∧ inp10A_JJ.JH_in = J10_in ∧
    inp10A_JJ.JV_out = J10_out ∧ inp10A_JJ.JV_in = J10_in := by
  unfold inp10A_JJ; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R15_JJ : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10A.hetGao baseR5 inp10A_JJ

theorem R15_JJ_def : R15_JJ = R10A.hetGao baseR5 inp10A_JJ := by unfold R15_JJ; rfl

theorem R15_JJ_OHV_eq :
    R15_JJ.P .O = R15_AX.P .O ∧ R15_JJ.P .H = R15_AX.P .H ∧ R15_JJ.P .V = R15_AX.P .V := by
  rw [R15_JJ_def, R15_AX_def]; exact ⟨rfl, rfl, rfl⟩

theorem R15_JJ_w :
    R15_JJ.w .B = 46990439 ∧ R15_JJ.w .N = 35275258 ∧ R15_JJ.w .A = 8180458 ∧
    R15_JJ.w .D = 5978027 ∧ R15_JJ.w .O = 2504616 ∧ R15_JJ.w .H = 2504616 ∧ R15_JJ.w .V = 2504616 := by
  rw [R15_JJ_def]
  have hw := w_hetGao R10A baseR5 inp10A_JJ
  rcases inp10A_JJ_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have h10N : inp10A_JJ.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_JJ.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_JJ.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hHo : inp10A_JJ.JH_out.card = 27488 := by rw [fHo]; exact J10_out_card
  have hHi : inp10A_JJ.JH_in.card = 107265 := by rw [fHi]; exact J10_in_card
  have hVo : inp10A_JJ.JV_out.card = 27488 := by rw [fVo]; exact J10_out_card
  have hVi : inp10A_JJ.JV_in.card = 107265 := by rw [fVi]; exact J10_in_card
  rcases R10A_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases baseR5_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [h10N, h10A, h10D, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  exact hw

theorem R15_JJ_sigma_w :
    R15_JJ.sigma.w .B = 46990439 ∧ R15_JJ.sigma.w .N = 35275258 ∧
    R15_JJ.sigma.w .A = 5978027 ∧ R15_JJ.sigma.w .D = 8180458 ∧
    R15_JJ.sigma.w .O = 2504616 ∧ R15_JJ.sigma.w .H = 2504616 ∧ R15_JJ.sigma.w .V = 2504616 := by
  rcases R15_JJ_w with ⟨hB, hN, hA, hD, hO, hH, hV⟩
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> rw [Realisation.w_sigma]
  · exact hB
  · exact hN
  · exact hD
  · exact hA
  · exact hO
  · exact hV
  · exact hH

private theorem sig5Bool_lt (w : StrongPowV (ZMod 7) 5) : sig5Bool w < 4 := by
  dsimp [sig5Bool]; split_ifs <;> omega

private theorem d5_sig_rectAt_eq (i : Fin 20) :
    dist5_3Trie sig5Bool (rectAt i.val) = d5_sig_rectAt i.val := by
  fin_cases i
  · exact d5_sig_rect0_eq
  · exact d5_sig_rect1_eq
  · exact d5_sig_rect2_eq
  · exact d5_sig_rect3_eq
  · exact d5_sig_rect4_eq
  · exact d5_sig_rect5_eq
  · exact d5_sig_rect6_eq
  · exact d5_sig_rect7_eq
  · exact d5_sig_rect8_eq
  · exact d5_sig_rect9_eq
  · exact d5_sig_rect10_eq
  · exact d5_sig_rect11_eq
  · exact d5_sig_rect12_eq
  · exact d5_sig_rect13_eq
  · exact d5_sig_rect14_eq
  · exact d5_sig_rect15_eq
  · exact d5_sig_rect16_eq
  · exact d5_sig_rect17_eq
  · exact d5_sig_rect18_eq
  · exact d5_sig_rect19_eq

private theorem countInAvoidX1_pair_eq (a b : Nat) :
    countInAvoidX1_pair a b =
      vec16Eval (d5_sig_rectAt a) (fun sa => if sa < 4 then vec16Eval (d5_sig_rectAt b) (fun sb => if sb < 4 then
        (if ((((sa >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sa &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0)
        else 0) else 0) := by
  let da := d5_sig_rectAt a
  let db := d5_sig_rectAt b
  have hsum4 : ∀ (sa : Fin 4) (l : List (Fin 4)) (acc : Nat),
      l.foldl (fun acc2 sb =>
        let a0 := (sa.val >>> 1) &&& 1; let a1 := sa.val &&& 1
        let b0 := (sb.val >>> 1) &&& 1; let b1 := sb.val &&& 1
        if ((a0 &&& b1) ||| (a1 &&& b0)) == 0 then acc2 + Vec16.get da sa.val * Vec16.get db sb.val else acc2) acc =
      acc + Vec16.get da sa.val * (l.map (fun sb => Vec16.get db sb.val *
        (if ((((sa.val >>> 1) &&& 1) &&& (sb.val &&& 1)) ||| ((sa.val &&& 1) &&& ((sb.val >>> 1) &&& 1))) == 0 then 1 else 0))).sum := by
    intro sa l acc
    induction l generalizing acc with
    | nil => simp
    | cons sb rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      split_ifs <;> rw [ih] <;> ring
  have houter4 : ∀ (l : List (Fin 4)) (acc : Nat),
      l.foldl (fun acc sa => (List.finRange 4).foldl (fun acc2 sb =>
        let a0 := (sa.val >>> 1) &&& 1; let a1 := sa.val &&& 1
        let b0 := (sb.val >>> 1) &&& 1; let b1 := sb.val &&& 1
        if ((a0 &&& b1) ||| (a1 &&& b0)) == 0 then acc2 + Vec16.get da sa.val * Vec16.get db sb.val else acc2) acc) acc =
      acc + (l.map (fun sa => Vec16.get da sa.val * ∑ sb : Fin 4, Vec16.get db sb.val *
        (if ((((sa.val >>> 1) &&& 1) &&& (sb.val &&& 1)) ||| ((sa.val &&& 1) &&& ((sb.val >>> 1) &&& 1))) == 0 then 1 else 0))).sum := by
    intro l acc
    induction l generalizing acc with
    | nil => simp
    | cons sa rest ih =>
      dsimp only [List.foldl_cons, List.map_cons, List.sum_cons]
      rw [ih, hsum4, list_sum_finRange_eq_univ, Nat.add_assoc]
  have hfin4_sum : ∀ (V : Vec16) (f : Nat → Nat),
      (∑ u : Fin 4, Vec16.get V u.val * f u.val) = vec16Eval V (fun k => if k < 4 then f k else 0) := by
    intro V f
    rw [Fin.sum_univ_four]
    simp [vec16Eval, Vec16.get]
  have hdef : countInAvoidX1_pair a b = (List.finRange 4).foldl (fun acc sa => (List.finRange 4).foldl (fun acc2 sb =>
      let a0 := (sa.val >>> 1) &&& 1; let a1 := sa.val &&& 1
      let b0 := (sb.val >>> 1) &&& 1; let b1 := sb.val &&& 1
      if ((a0 &&& b1) ||| (a1 &&& b0)) == 0 then acc2 + Vec16.get da sa.val * Vec16.get db sb.val else acc2) acc) 0 := rfl
  rw [hdef, houter4, zero_add, list_sum_finRange_eq_univ]
  rw [hfin4_sum da (fun sa => ∑ sb : Fin 4, Vec16.get db sb.val *
    if ((((sa >>> 1) &&& 1) &&& (sb.val &&& 1)) ||| ((sa &&& 1) &&& ((sb.val >>> 1) &&& 1))) == 0 then 1 else 0)]
  congr 1; ext sa; split_ifs with hsa
  · exact hfin4_sum db (fun sb => if ((((sa >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sa &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0)
  · rfl

private theorem avoidX1_bit_eq (a0 a1 b0 b1 : Prop)
    [Decidable a0] [Decidable a1] [Decidable b0] [Decidable b1] :
    (if ¬ ((a0 ∧ b1) ∨ (a1 ∧ b0)) then 1 else 0) =
      (let sa := (if a0 then 2 else 0) + (if a1 then 1 else 0)
       let sb := (if b0 then 2 else 0) + (if b1 then 1 else 0)
       if ((((sa >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sa &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) := by
  dsimp only
  by_cases a0 <;> by_cases a1 <;> by_cases b0 <;> by_cases b1 <;> simp [*]

noncomputable def J10_in_notX1 : Finset (Fin 10 → ZMod 7) :=
  J10_in.filter (fun z => ¬ inNbr (strongPowPi C7 10) X1_10 z)

theorem J10_in_notX1_card : J10_in_notX1.card = 104761 := by
  rw [J10_in_notX1, Finset.card_filter, J10_in]
  have hrect : ∀ (a b : Nat), a < 20 → b < 20 →
      (∑ z ∈ rectPi10 a b, (if ¬ inNbr (strongPowPi C7 10) X1_10 z then 1 else 0)) =
        countInAvoidX1_pair a b := by
    intro a b ha hb
    rw [rectPi10, prodSet_def, Finset.sum_map, Finset.sum_product, piSet5_def, Finset.sum_map]
    simp only [Equiv.toEmbedding_apply]
    have hinner : ∀ u : StrongPowV (ZMod 7) 5,
        (∑ x ∈ (piSet5 (rectAt b)), (if ¬ inNbr (strongPowPi C7 10) X1_10
          ((strongProdIsoAdd C7 5 5).toEquiv (strongPowEquivPi C7 5 u, x)) then 1 else 0)) =
        vec16Eval (d5_sig_rectAt b) (fun sb => if sb < 4 then
          (if ((((sig5Bool u >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sig5Bool u &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) else 0) := by
      intro u
      rw [piSet5_def, Finset.sum_map]
      simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
      have hterm : ∀ v : StrongPowV (ZMod 7) 5,
          (if ¬ inNbr (strongPowPi C7 10) X1_10 ((strongProdIsoAdd C7 5 5).toEquiv (strongPowEquivPi C7 5 u, (strongPowEquivPi C7 5).toEquiv v)) then 1 else 0) =
          (if sig5Bool v < 4 then
            (if ((((sig5Bool u >>> 1) &&& 1) &&& (sig5Bool v &&& 1)) ||| ((sig5Bool u &&& 1) &&& ((sig5Bool v >>> 1) &&& 1))) == 0 then 1 else 0) else 0) := by
        intro v
        rw [if_pos (sig5Bool_lt v)]
        have hin : inNbr (strongPowPi C7 10) X1_10
            ((strongProdIsoAdd C7 5 5).toEquiv (strongPowEquivPi C7 5 u, (strongPowEquivPi C7 5).toEquiv v)) ↔
            (tX05.inClosedNbr u = true ∧ tX15.inClosedNbr v = true) ∨
            (tX15.inClosedNbr u = true ∧ tX05.inClosedNbr v = true) := by
          change inNbr (strongPowPi C7 10) X1_10
              (strongProdIsoAdd C7 5 5 (strongPowEquivPi C7 5 u, strongPowEquivPi C7 5 v)) ↔ _
          rw [X1_10, inNbr_union, inNbr_prodSet (dL := 5) (dR := 5), inNbr_prodSet (dL := 5) (dR := 5),
              inNbr_piSet5, inNbr_piSet5, inNbr_piSet5, inNbr_piSet5]
        simp only [hin, sig5Bool]
        exact avoidX1_bit_eq _ _ _ _
      simp only [RelIso.coe_fn_toEquiv] at hterm
      rw [Finset.sum_congr rfl (fun v _ => hterm v)]
      rw [← eval_dist5_3Trie sig5Bool (fun w => Nat.lt_trans (sig5Bool_lt w) (by decide)) (rectAt b)
          (fun sb => if sb < 4 then (if ((((sig5Bool u >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sig5Bool u &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) else 0),
          d5_sig_rectAt_eq ⟨b, hb⟩]
    simp only [RelIso.coe_fn_toEquiv] at hinner ⊢
    rw [Finset.sum_congr rfl (fun u _ => hinner u)]
    have houter : (∑ u ∈ (rectAt a).toFinset, vec16Eval (d5_sig_rectAt b) (fun sb => if sb < 4 then
        (if ((((sig5Bool u >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sig5Bool u &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) else 0)) =
        ∑ u ∈ (rectAt a).toFinset, (if sig5Bool u < 4 then vec16Eval (d5_sig_rectAt b) (fun sb => if sb < 4 then
        (if ((((sig5Bool u >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((sig5Bool u &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) else 0) else 0) := by
      apply Finset.sum_congr rfl; intro u _; rw [if_pos (sig5Bool_lt u)]
    rw [houter, ← eval_dist5_3Trie sig5Bool (fun w => Nat.lt_trans (sig5Bool_lt w) (by decide)) (rectAt a)
        (fun su => if su < 4 then vec16Eval (d5_sig_rectAt b) (fun sb => if sb < 4 then
          (if ((((su >>> 1) &&& 1) &&& (sb &&& 1)) ||| ((su &&& 1) &&& ((sb >>> 1) &&& 1))) == 0 then 1 else 0) else 0) else 0),
        d5_sig_rectAt_eq ⟨a, ha⟩, ← countInAvoidX1_pair_eq a b]
  have hlist : ∀ (l : List (Nat × Nat)), rectListPairwiseDisj l = true → (∀ p ∈ l, p.1 < 20 ∧ p.2 < 20) →
      (∑ z ∈ l.toFinset.biUnion (fun p => rectPi10 p.1 p.2), (if ¬ inNbr (strongPowPi C7 10) X1_10 z then 1 else 0)) =
        (l.map (fun p => countInAvoidX1_pair p.1 p.2)).sum := by
    intro l hdisj hbd
    induction l with
    | nil => simp
    | cons p rest ih =>
      rcases p with ⟨a, b⟩
      simp only [rectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
      have hba := hbd (a, b) (by simp)
      have hdisj_head : Disjoint (rectPi10 a b) (rest.toFinset.biUnion (fun p => rectPi10 p.1 p.2)) := by
        rw [Finset.disjoint_biUnion_right]
        intro ⟨a', b'⟩ hm
        exact rectPi10_disjoint (hdisj.1 (a', b') (List.mem_toFinset.mp hm))
      rw [List.toFinset_cons, Finset.biUnion_insert, Finset.sum_union hdisj_head,
          ih hdisj.2 (fun q hq => hbd q (List.mem_cons_of_mem _ hq)),
          hrect a b hba.1 hba.2, List.map_cons, List.sum_cons]
  rw [hlist inRects inRects_disj inRects_bound]
  exact inRects_avoid_X1_sum

@[irreducible] noncomputable def X15 : Finset (Fin 15 → ZMod 7) :=
  R15_JJ.P .N ∪ R15_JJ.P .A ∪ R15_JJ.P .D

theorem X15_def : X15 = R15_JJ.P .N ∪ R15_JJ.P .A ∪ R15_JJ.P .D := by unfold X15; rfl

theorem X15_indep : (strongPowPi C7 15).IsIndepSet (X15 : Set (Fin 15 → ZMod 7)) := by
  rw [X15_def]
  exact isIndepSet_union_of_sep
    (isIndepSet_union_of_sep (R15_JJ.hindep .N) (R15_JJ.hindep .A) (R15_JJ.hsep .N .A rfl))
    (R15_JJ.hindep .D)
    (Sep.union_left (R15_JJ.hsep .N .D rfl) (R15_JJ.hsep .A .D rfl))

theorem X15_card : X15.card = 49433743 := by
  rw [X15_def]
  have hNA : Disjoint (R15_JJ.P .N) (R15_JJ.P .A) := (R15_JJ.hsep .N .A rfl).disjoint
  have hNAD : Disjoint (R15_JJ.P .N ∪ R15_JJ.P .A) (R15_JJ.P .D) :=
    (Sep.union_left (R15_JJ.hsep .N .D rfl) (R15_JJ.hsep .A .D rfl)).disjoint
  rw [Finset.card_union_of_disjoint hNAD, Finset.card_union_of_disjoint hNA,
      ← Realisation.w, ← Realisation.w, ← Realisation.w,
      R15_JJ_w.2.1, R15_JJ_w.2.2.1, R15_JJ_w.2.2.2.1]

@[irreducible] noncomputable def X15_out_sub : Finset (Fin 15 → ZMod 7) :=
  prodSet X1_10 (piSet5 tX05) ∪ prodSet J10_in_notX1 (piSet5 tX15)

theorem X15_out_sub_def :
    X15_out_sub = prodSet X1_10 (piSet5 tX05) ∪ prodSet J10_in_notX1 (piSet5 tX15) := by
  unfold X15_out_sub; rfl

theorem X15_out_sub_sub : X15_out_sub ⊆ X15 := by
  rw [X15_out_sub_def, X15_def]
  have hAD_eq : R15_JJ.P .A ∪ R15_JJ.P .D =
      prodSet X1_10 (piSet5 tX05) ∪ prodSet J10_in (piSet5 tX15) := by
    rw [R15_JJ_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union]
    simp only [← prodSet_def]
    rcases inp10A_JJ_fields with ⟨_, fA, fD, _, fHi, _, fVi⟩
    rw [fA, fD, fHi, fVi, baseR5_P_eq.2.1, baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1]
    have hu : (prodSet (R10A.P .A) (piSet5 tX05) ∪ prodSet J10_in (piSet5 tXH5)) ∪
        (prodSet (R10A.P .D) (piSet5 tX05) ∪ prodSet J10_in (piSet5 tXV5)) =
        (prodSet (R10A.P .A) (piSet5 tX05) ∪ prodSet (R10A.P .D) (piSet5 tX05)) ∪
        (prodSet J10_in (piSet5 tXV5) ∪ prodSet J10_in (piSet5 tXH5)) := by
      ext w; simp only [Finset.mem_union]; tauto
    rw [hu, ← prodSet_union_left, ← prodSet_union_right, R10A_AD_eq, R10_AD_eq_X1_10, ← piSet5_X15_eq]
  intro w hw
  have hmem_AD : w ∈ R15_JJ.P .A ∪ R15_JJ.P .D := by
    rw [hAD_eq]
    rw [Finset.mem_union] at hw ⊢
    rcases hw with hw1 | hw2
    · exact Or.inl hw1
    · right
      rw [prodSet_def, Finset.mem_map] at hw2 ⊢
      rcases hw2 with ⟨⟨z, x⟩, hzx, rfl⟩
      rw [Finset.mem_product] at hzx
      exact ⟨(z, x), Finset.mem_product.mpr ⟨(Finset.mem_filter.mp hzx.1).1, hzx.2⟩, rfl⟩
  rw [Finset.mem_union] at hmem_AD
  rcases hmem_AD with hA | hD
  · exact Finset.mem_union_left _ (Finset.mem_union_right _ hA)
  · exact Finset.mem_union_right _ hD

theorem X15_out_sub_sep_R15_AX_N : Sep (strongPowPi C7 15) X15_out_sub (R15_AX.P .N) := by
  rw [X15_out_sub_def, R15_AX_N_eq]
  have hsep01 : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq]
    have h0V : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tXV5) := by
      rw [← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.1]; exact baseR5.hsep .N .A rfl
    have h0H : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tXH5) := by
      rw [← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.2.1]; exact baseR5.hsep .N .D rfl
    exact Sep.union_right h0V h0H
  have hsep10_10 : Sep (strongPowPi C7 10) X1_10 X0_10 := by
    rw [← R10_AD_eq_X1_10, ← R10_N_eq_X0_10]
    exact Sep.union_left (R10.hsep .A .N rfl) (R10.hsep .D .N rfl)
  have hsep_J_X1 : Sep (strongPowPi C7 10) J10_in_notX1 X1_10 := by
    rw [sep_iff_not_inNbr]
    intro z hz
    rw [J10_in_notX1, Finset.mem_filter] at hz
    exact hz.2
  refine Sep.union_left (Sep.union_right ?_ ?_) (Sep.union_right ?_ ?_)
  · exact prodSet_sep (dL := 10) (dR := 5) (Or.inl hsep10_10)
  · exact prodSet_sep (dL := 10) (dR := 5) (Or.inr hsep01)
  · exact prodSet_sep (dL := 10) (dR := 5) (Or.inr hsep01.symm)
  · exact prodSet_sep (dL := 10) (dR := 5) (Or.inl hsep_J_X1)

theorem X15_out_sub_card : X15_out_sub.card = 14045805 := by
  have h01 : Disjoint (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq, Finset.disjoint_union_right]
    refine ⟨?_, ?_⟩
    · rw [← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.1]; exact (baseR5.hsep .N .A rfl).disjoint
    · rw [← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.2.1]; exact (baseR5.hsep .N .D rfl).disjoint
  have hdisj : Disjoint (prodSet X1_10 (piSet5 tX05)) (prodSet J10_in_notX1 (piSet5 tX15)) :=
    prodSet_disjoint (dL := 10) (dR := 5) (Or.inr h01)
  have hX1_card : X1_10.card = 28980 := by
    rw [← R10_AD_eq_X1_10, Finset.card_union_of_disjoint (R10.hsep .A .D rfl).disjoint,
        ← Realisation.w, ← Realisation.w, R10_w.2.2.1, R10_w.2.2.2.1]
  rw [X15_out_sub_def, Finset.card_union_of_disjoint hdisj, prodSet_card, prodSet_card,
      hX1_card, piSet5_card, tX05_card, J10_in_notX1_card, piSet5_card, tX15_card]

end C3AndR15JJ

/-! ## Section 4: `M_{660}` Non-Uniform Parity-Peak DAG, `S3b`, `K4a`, and Main Theorems -/

section ParityPeakM660

open scoped Classical

@[irreducible] noncomputable def inp15_JJ_JJ : HetLeftInput R15_AX :=
  HetLeftInput.ofSiblingAndParts R15_AX R15_JJ
    R15_JJ_OHV_eq.1 R15_JJ_OHV_eq.2.1 R15_JJ_OHV_eq.2.2
    J15_out J15_in J15_out J15_in
    J15_out_indep J15_in_indep J15_out_sep_in J15_out_sep_R15N
    J15_out_indep J15_in_indep J15_out_sep_in J15_out_sep_R15N

theorem inp15_JJ_JJ_fields :
    inp15_JJ_JJ.J0_N = R15_JJ.P .N ∧ inp15_JJ_JJ.J0_A = R15_JJ.P .A ∧ inp15_JJ_JJ.J0_D = R15_JJ.P .D ∧
    inp15_JJ_JJ.JH_out = J15_out ∧ inp15_JJ_JJ.JH_in = J15_in ∧
    inp15_JJ_JJ.JV_out = J15_out ∧ inp15_JJ_JJ.JV_in = J15_in := by
  unfold inp15_JJ_JJ; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb30_JJ_JJ : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet.sigma inp15_JJ_JJ

theorem sb30_JJ_JJ_def : sb30_JJ_JJ = R15_AX.hetGao R15_Ahet.sigma inp15_JJ_JJ := by
  unfold sb30_JJ_JJ; rfl

theorem sb30_JJ_JJ_OHV_eq :
    sb30_JJ_JJ.P .O = R30L.P .O ∧ sb30_JJ_JJ.P .H = R30L.P .H ∧ sb30_JJ_JJ.P .V = R30L.P .V := by
  rw [sb30_JJ_JJ_def, R30L_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JJ_JJ_w :
    sb30_JJ_JJ.w .B = 2278775073866497 ∧ sb30_JJ_JJ.w .N = 1426756654801331 ∧
    sb30_JJ_JJ.w .A = 588656251987804 ∧ sb30_JJ_JJ.w .D = 429088201173778 ∧
    sb30_JJ_JJ.w .O = 176941111954464 ∧ sb30_JJ_JJ.w .H = 176941111954464 ∧
    sb30_JJ_JJ.w .V = 176941111954464 := by
  rw [sb30_JJ_JJ_def]
  have hw := w_hetGao R15_AX R15_Ahet.sigma inp15_JJ_JJ
  rcases inp15_JJ_JJ_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp15_JJ_JJ.J0_N.card = 35275258 := by rw [fN]; exact R15_JJ_w.2.1
  have hJA : inp15_JJ_JJ.J0_A.card = 8180458 := by rw [fA]; exact R15_JJ_w.2.2.1
  have hJD : inp15_JJ_JJ.J0_D.card = 5978027 := by rw [fD]; exact R15_JJ_w.2.2.2.1
  have hHo : inp15_JJ_JJ.JH_out.card = 12839823 := by rw [fHo]; exact J15_out_card
  have hHi : inp15_JJ_JJ.JH_in.card = 36655232 := by rw [fHi]; exact J15_in_card
  have hVo : inp15_JJ_JJ.JV_out.card = 12839823 := by rw [fVo]; exact J15_out_card
  have hVi : inp15_JJ_JJ.JV_in.card = 36655232 := by rw [fVi]; exact J15_in_card
  rcases R15_AX_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def inp15_JX_JX15 : HetLeftInput R15_AX :=
  HetLeftInput.ofJ R15_AX R15_Ahet
    R15_Ahet_OHV_eq.1 R15_Ahet_OHV_eq.2.1 R15_Ahet_OHV_eq.2.2
    J15 X15 J15_indep X15_indep J15_out X15_out_sub
    (by rw [J15_out]; exact Finset.filter_subset _ J15) X15_out_sub_sub
    J15_out_sep_R15N X15_out_sub_sep_R15_AX_N

theorem inp15_JX_JX15_fields :
    inp15_JX_JX15.J0_N = R15_Ahet.P .N ∧ inp15_JX_JX15.J0_A = R15_Ahet.P .A ∧ inp15_JX_JX15.J0_D = R15_Ahet.P .D ∧
    inp15_JX_JX15.JH_out = J15_out ∧ inp15_JX_JX15.JH_in = J15 \ J15_out ∧
    inp15_JX_JX15.JV_out = X15_out_sub ∧ inp15_JX_JX15.JV_in = X15 \ X15_out_sub := by
  unfold inp15_JX_JX15; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb30_JX_JX15 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet.sigma inp15_JX_JX15

theorem sb30_JX_JX15_def : sb30_JX_JX15 = R15_AX.hetGao R15_Ahet.sigma inp15_JX_JX15 := by
  unfold sb30_JX_JX15; rfl

theorem sb30_JX_JX15_OHV_eq :
    sb30_JX_JX15.P .O = R30L.P .O ∧ sb30_JX_JX15.P .H = R30L.P .H ∧ sb30_JX_JX15.P .V = R30L.P .V := by
  rw [sb30_JX_JX15_def, R30L_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JX15_w :
    sb30_JX_JX15.w .B = 2278775073866497 ∧ sb30_JX_JX15.w .N = 1434931180729885 ∧
    sb30_JX_JX15.w .A = 588656251987804 ∧ sb30_JX_JX15.w .D = 420506033896872 ∧
    sb30_JX_JX15.w .O = 176941111954464 ∧ sb30_JX_JX15.w .H = 176941111954464 ∧
    sb30_JX_JX15.w .V = 176941111954464 := by
  rw [sb30_JX_JX15_def]
  have hw := w_hetGao R15_AX R15_Ahet.sigma inp15_JX_JX15
  rcases inp15_JX_JX15_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp15_JX_JX15.J0_N.card = 35303606 := by rw [fN]; exact R15_Ahet_w.2.1
  have hJA : inp15_JX_JX15.J0_A.card = 8180458 := by rw [fA]; exact R15_Ahet_w.2.2.1
  have hJD : inp15_JX_JX15.J0_D.card = 5948463 := by rw [fD]; exact R15_Ahet_w.2.2.2.1
  have hHo : inp15_JX_JX15.JH_out.card = 12839823 := by rw [fHo]; exact J15_out_card
  have hHi : inp15_JX_JX15.JH_in.card = 36655232 := by
    rw [fHi, ← J15_in, J15_in_card]
  have hVo : inp15_JX_JX15.JV_out.card = 14045805 := by rw [fVo]; exact X15_out_sub_card
  have hVi : inp15_JX_JX15.JV_in.card = 35387938 := by
    rw [fVi, Finset.card_sdiff_of_subset X15_out_sub_sub, X15_card, X15_out_sub_card]
  rcases R15_AX_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def sb30_JX_JJ15 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet.sigma inp15_20

theorem sb30_JX_JJ15_def : sb30_JX_JJ15 = R15_AX.hetGao R15_Ahet.sigma inp15_20 := by
  unfold sb30_JX_JJ15; rfl

theorem sb30_JX_JJ15_OHV_eq :
    sb30_JX_JJ15.P .O = R30L.P .O ∧ sb30_JX_JJ15.P .H = R30L.P .H ∧ sb30_JX_JJ15.P .V = R30L.P .V := by
  rw [sb30_JX_JJ15_def, R30L_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JJ15_w :
    sb30_JX_JJ15.w .B = 2278775073866497 ∧ sb30_JX_JJ15.w .N = 1427757441424219 ∧
    sb30_JX_JJ15.w .A = 588656251987804 ∧ sb30_JX_JJ15.w .D = 428044485365994 ∧
    sb30_JX_JJ15.w .O = 176941111954464 ∧ sb30_JX_JJ15.w .H = 176941111954464 ∧
    sb30_JX_JJ15.w .V = 176941111954464 := by
  rw [sb30_JX_JJ15_def]
  have hw := w_hetGao R15_AX R15_Ahet.sigma inp15_20
  rcases inp15_20_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp15_20.J0_N.card = 35303606 := by rw [fN]; exact R15_Ahet_w.2.1
  have hJA : inp15_20.J0_A.card = 8180458 := by rw [fA]; exact R15_Ahet_w.2.2.1
  have hJD : inp15_20.J0_D.card = 5948463 := by rw [fD]; exact R15_Ahet_w.2.2.2.1
  have hHo : inp15_20.JH_out.card = 12839823 := by rw [fHo]; exact J15_out_card
  have hHi : inp15_20.JH_in.card = 36655232 := by rw [fHi]; exact J15_in_card
  have hVo : inp15_20.JV_out.card = 12839823 := by rw [fVo]; exact J15_out_card
  have hVi : inp15_20.JV_in.card = 36655232 := by rw [fVi]; exact J15_in_card
  rcases R15_AX_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def inp30_JJ_JJ : HetLeftInput R30L :=
  HetLeftInput.ofSiblingAndParts R30L sb30_JJ_JJ
    sb30_JJ_JJ_OHV_eq.1 sb30_JJ_JJ_OHV_eq.2.1 sb30_JJ_JJ_OHV_eq.2.2
    J30pp_out J30pp_in J30pp_out J30pp_in
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN

theorem inp30_JJ_JJ_fields :
    inp30_JJ_JJ.J0_N = sb30_JJ_JJ.P .N ∧ inp30_JJ_JJ.J0_A = sb30_JJ_JJ.P .A ∧ inp30_JJ_JJ.J0_D = sb30_JJ_JJ.P .D ∧
    inp30_JJ_JJ.JH_out = J30pp_out ∧ inp30_JJ_JJ.JH_in = J30pp_in ∧
    inp30_JJ_JJ.JV_out = J30pp_out ∧ inp30_JJ_JJ.JV_in = J30pp_in := by
  unfold inp30_JJ_JJ; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L.hetGao baseR5.sigma inp30_JJ_JJ

theorem R35_B_def : R35_B = R30L.hetGao baseR5.sigma inp30_JJ_JJ := by unfold R35_B; rfl

theorem R35_B_w :
    R35_B.w .B = 834016390090402087 ∧ R35_B.w .N = 497294845994483462 ∧
    R35_B.w .A = 220212674260559115 ∧ R35_B.w .D = 180129526521779774 ∧
    R35_B.w .O = 68549189274005032 ∧ R35_B.w .H = 68549189274005032 ∧
    R35_B.w .V = 68549189274005032 := by
  rw [R35_B_def]
  have hw := w_hetGao R30L baseR5.sigma inp30_JJ_JJ
  rcases inp30_JJ_JJ_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp30_JJ_JJ.J0_N.card = 1426756654801331 := by rw [fN]; exact sb30_JJ_JJ_w.2.1
  have hJA : inp30_JJ_JJ.J0_A.card = 588656251987804 := by rw [fA]; exact sb30_JJ_JJ_w.2.2.1
  have hJD : inp30_JJ_JJ.J0_D.card = 429088201173778 := by rw [fD]; exact sb30_JJ_JJ_w.2.2.2.1
  have hHo : inp30_JJ_JJ.JH_out.card = 841760069965664 := by rw [fHo]; exact J30pp_out_card
  have hHi : inp30_JJ_JJ.JH_in.card = 1613966374762433 := by rw [fHi]; exact J30pp_in_card
  have hVo : inp30_JJ_JJ.JV_out.card = 841760069965664 := by rw [fVo]; exact J30pp_out_card
  have hVi : inp30_JJ_JJ.JV_in.card = 1613966374762433 := by rw [fVi]; exact J30pp_in_card
  rcases baseR5_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  have sB : baseR5.sigma.w .B = 359 := by rw [Realisation.w_sigma]; exact rB
  have sN : baseR5.sigma.w .N = 322 := by rw [Realisation.w_sigma]; exact rN
  have sA : baseR5.sigma.w .A = 26 := by rw [Realisation.w_sigma]; exact rD
  have sD : baseR5.sigma.w .D = 19 := by rw [Realisation.w_sigma]; exact rA
  have sO : baseR5.sigma.w .O = 8 := by rw [Realisation.w_sigma]; exact rO
  have sH : baseR5.sigma.w .H = 8 := by rw [Realisation.w_sigma]; exact rV
  have sV : baseR5.sigma.w .V = 8 := by rw [Realisation.w_sigma]; exact rH
  rcases R30L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, sB, sN, sA, sD, sO, sH, sV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def G25_AX_10A : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  R15_AX.hetGao R10A.sigma inp15_20

theorem G25_AX_10A_def : G25_AX_10A = R15_AX.hetGao R10A.sigma inp15_20 := by
  unfold G25_AX_10A; rfl

theorem G25_AX_10A_sigma_w :
    G25_AX_10A.sigma.w .B = 6235175428199 ∧ G25_AX_10A.sigma.w .N = 4104006957194 ∧
    G25_AX_10A.sigma.w .A = 1077319494019 ∧ G25_AX_10A.sigma.w .D = 1478503239330 ∧
    G25_AX_10A.sigma.w .O = 446844487240 ∧ G25_AX_10A.sigma.w .H = 446844487240 ∧
    G25_AX_10A.sigma.w .V = 446844487240 := by
  have hw := w_hetGao R15_AX R10A.sigma inp15_20
  rcases inp15_20_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp15_20.J0_N.card = 35303606 := by rw [fN]; exact R15_Ahet_w.2.1
  have hJA : inp15_20.J0_A.card = 8180458 := by rw [fA]; exact R15_Ahet_w.2.2.1
  have hJD : inp15_20.J0_D.card = 5948463 := by rw [fD]; exact R15_Ahet_w.2.2.2.1
  have hHo : inp15_20.JH_out.card = 12839823 := by rw [fHo]; exact J15_out_card
  have hHi : inp15_20.JH_in.card = 36655232 := by rw [fHi]; exact J15_in_card
  have hVo : inp15_20.JV_out.card = 12839823 := by rw [fVo]; exact J15_out_card
  have hVi : inp15_20.JV_in.card = 36655232 := by rw [fVi]; exact J15_in_card
  rcases R10A_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  have sB : R10A.sigma.w .B = 129601 := by rw [Realisation.w_sigma]; exact rB
  have sN : R10A.sigma.w .N = 105709 := by rw [Realisation.w_sigma]; exact rN
  have sA : R10A.sigma.w .A = 12236 := by rw [Realisation.w_sigma]; exact rD
  have sD : R10A.sigma.w .D = 16744 := by rw [Realisation.w_sigma]; exact rA
  have sO : R10A.sigma.w .O = 5152 := by rw [Realisation.w_sigma]; exact rO
  have sH : R10A.sigma.w .H = 5152 := by rw [Realisation.w_sigma]; exact rV
  have sV : R10A.sigma.w .V = 5152 := by rw [Realisation.w_sigma]; exact rH
  rcases R15_AX_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, sB, sN, sA, sD, sO, sH, sV] at hw
  norm_num at hw
  rcases hw with ⟨wB, wN, wA, wD, wO, wH, wV⟩
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> rw [Realisation.w_sigma, G25_AX_10A_def]
  · exact wB
  · exact wN
  · exact wD
  · exact wA
  · exact wO
  · exact wV
  · exact wH

@[irreducible] noncomputable def inp30_JX_JX15 : HetLeftInput R30L :=
  HetLeftInput.ofSiblingAndParts R30L sb30_JX_JX15
    sb30_JX_JX15_OHV_eq.1 sb30_JX_JX15_OHV_eq.2.1 sb30_JX_JX15_OHV_eq.2.2
    J30pp_out J30pp_in J30pp_out J30pp_in
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN

theorem inp30_JX_JX15_fields :
    inp30_JX_JX15.J0_N = sb30_JX_JX15.P .N ∧ inp30_JX_JX15.J0_A = sb30_JX_JX15.P .A ∧
    inp30_JX_JX15.J0_D = sb30_JX_JX15.P .D ∧ inp30_JX_JX15.JH_out = J30pp_out ∧
    inp30_JX_JX15.JH_in = J30pp_in ∧ inp30_JX_JX15.JV_out = J30pp_out ∧
    inp30_JX_JX15.JV_in = J30pp_in := by
  unfold inp30_JX_JX15; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L.hetGao R15_Ahet.sigma inp30_JX_JX15

theorem sb45_2_def : sb45_2 = R30L.hetGao R15_Ahet.sigma inp30_JX_JX15 := by unfold sb45_2; rfl

theorem sb45_2_OHV_eq :
    sb45_2.P .O = R45L.P .O ∧ sb45_2.P .H = R45L.P .H ∧ sb45_2.P .V = R45L.P .V := by
  rw [sb45_2_def, R45L_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_2_w :
    sb45_2.w .B = 112077037888678605433895 ∧ sb45_2.w .N = 62551406571101991833854 ∧
    sb45_2.w .A = 33984672531770492355538 ∧ sb45_2.w .D = 24445998604836280210911 ∧
    sb45_2.w .O = 9870259844607552716232 ∧ sb45_2.w .H = 9870259844607552716232 ∧
    sb45_2.w .V = 9870259844607552716232 := by
  rw [sb45_2_def]
  have hw := w_hetGao R30L R15_Ahet.sigma inp30_JX_JX15
  rcases inp30_JX_JX15_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp30_JX_JX15.J0_N.card = 1434931180729885 := by rw [fN]; exact sb30_JX_JX15_w.2.1
  have hJA : inp30_JX_JX15.J0_A.card = 588656251987804 := by rw [fA]; exact sb30_JX_JX15_w.2.2.1
  have hJD : inp30_JX_JX15.J0_D.card = 420506033896872 := by rw [fD]; exact sb30_JX_JX15_w.2.2.2.1
  have hHo : inp30_JX_JX15.JH_out.card = 841760069965664 := by rw [fHo]; exact J30pp_out_card
  have hHi : inp30_JX_JX15.JH_in.card = 1613966374762433 := by rw [fHi]; exact J30pp_in_card
  have hVo : inp30_JX_JX15.JV_out.card = 841760069965664 := by rw [fVo]; exact J30pp_out_card
  have hVi : inp30_JX_JX15.JV_in.card = 1613966374762433 := by rw [fVi]; exact J30pp_in_card
  rcases R30L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def inp45_2 : HetLeftInput R45L :=
  HetLeftInput.ofSiblingAndParts R45L sb45_2
    sb45_2_OHV_eq.1 sb45_2_OHV_eq.2.1 sb45_2_OHV_eq.2.2
    J45pp_out J45pp_in J45pp_out J45pp_in
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN

theorem inp45_2_fields :
    inp45_2.J0_N = sb45_2.P .N ∧ inp45_2.J0_A = sb45_2.P .A ∧ inp45_2.J0_D = sb45_2.P .D ∧
    inp45_2.JH_out = J45pp_out ∧ inp45_2.JH_in = J45pp_in ∧
    inp45_2.JV_out = J45pp_out ∧ inp45_2.JV_in = J45pp_in := by
  unfold inp45_2; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L.hetGao G25_AX_10A.sigma inp45_2).sigma

theorem R70_B_def : R70_B = (R45L.hetGao G25_AX_10A.sigma inp45_2).sigma := by unfold R70_B; rfl

theorem R70_B_w :
    R70_B.w .B = 748904237324878412207057931629077313 ∧
    R70_B.w .N = 370454522852059445920852662905291023 ∧
    R70_B.w .A = 183758904808757699773636383003208206 ∧
    R70_B.w .D = 253975121415290529707822625974857412 ∧
    R70_B.w .O = 69623460222791227508893968036561248 ∧
    R70_B.w .H = 69623460222791227508893968036561248 ∧
    R70_B.w .V = 69623460222791227508893968036561248 := by
  have hw := w_hetGao R45L G25_AX_10A.sigma inp45_2
  rcases inp45_2_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp45_2.J0_N.card = 62551406571101991833854 := by rw [fN]; exact sb45_2_w.2.1
  have hJA : inp45_2.J0_A.card = 33984672531770492355538 := by rw [fA]; exact sb45_2_w.2.2.1
  have hJD : inp45_2.J0_D.card = 24445998604836280210911 := by rw [fD]; exact sb45_2_w.2.2.2.1
  have hHo : inp45_2.JH_out.card = 44503522727863088449703 := by rw [fHo]; exact J45pp_out_card
  have hHi : inp45_2.JH_in.card = 77444395021300287273288 := by rw [fHi]; exact J45pp_in_card
  have hVo : inp45_2.JV_out.card = 44503522727863088449703 := by rw [fVo]; exact J45pp_out_card
  have hVi : inp45_2.JV_in.card = 77444395021300287273288 := by rw [fVi]; exact J45pp_in_card
  rcases R45L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases G25_AX_10A_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  rcases hw with ⟨wB, wN, wA, wD, wO, wH, wV⟩
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> rw [R70_B_def, Realisation.w_sigma]
  · exact wB
  · exact wN
  · exact wD
  · exact wA
  · exact wO
  · exact wV
  · exact wH

@[irreducible] noncomputable def inp30_JX_JJ15 : HetLeftInput R30L :=
  HetLeftInput.ofSiblingAndParts R30L sb30_JX_JJ15
    sb30_JX_JJ15_OHV_eq.1 sb30_JX_JJ15_OHV_eq.2.1 sb30_JX_JJ15_OHV_eq.2.2
    J30pp_out J30pp_in J30pp_out J30pp_in
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN
    J30pp_out_indep J30pp_in_indep J30pp_out_sep_in J30pp_out_sep_R30LN

theorem inp30_JX_JJ15_fields :
    inp30_JX_JJ15.J0_N = sb30_JX_JJ15.P .N ∧ inp30_JX_JJ15.J0_A = sb30_JX_JJ15.P .A ∧
    inp30_JX_JJ15.J0_D = sb30_JX_JJ15.P .D ∧ inp30_JX_JJ15.JH_out = J30pp_out ∧
    inp30_JX_JJ15.JH_in = J30pp_in ∧ inp30_JX_JJ15.JV_out = J30pp_out ∧
    inp30_JX_JJ15.JV_in = J30pp_in := by
  unfold inp30_JX_JJ15; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L.hetGao R15_Ahet.sigma inp30_JX_JJ15

theorem sb45_3_def : sb45_3 = R30L.hetGao R15_Ahet.sigma inp30_JX_JJ15 := by unfold sb45_3; rfl

theorem sb45_3_OHV_eq :
    sb45_3.P .O = R45L.P .O ∧ sb45_3.P .H = R45L.P .H ∧ sb45_3.P .V = R45L.P .V := by
  rw [sb45_3_def, R45L_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_3_w :
    sb45_3.w .B = 112077037888678605433895 ∧ sb45_3.w .N = 62298147705108045802258 ∧
    sb45_3.w .A = 33984672531770492355538 ∧ sb45_3.w .D = 24712133125352284464843 ∧
    sb45_3.w .O = 9870259844607552716232 ∧ sb45_3.w .H = 9870259844607552716232 ∧
    sb45_3.w .V = 9870259844607552716232 := by
  rw [sb45_3_def]
  have hw := w_hetGao R30L R15_Ahet.sigma inp30_JX_JJ15
  rcases inp30_JX_JJ15_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp30_JX_JJ15.J0_N.card = 1427757441424219 := by rw [fN]; exact sb30_JX_JJ15_w.2.1
  have hJA : inp30_JX_JJ15.J0_A.card = 588656251987804 := by rw [fA]; exact sb30_JX_JJ15_w.2.2.1
  have hJD : inp30_JX_JJ15.J0_D.card = 428044485365994 := by rw [fD]; exact sb30_JX_JJ15_w.2.2.2.1
  have hHo : inp30_JX_JJ15.JH_out.card = 841760069965664 := by rw [fHo]; exact J30pp_out_card
  have hHi : inp30_JX_JJ15.JH_in.card = 1613966374762433 := by rw [fHi]; exact J30pp_in_card
  have hVo : inp30_JX_JJ15.JV_out.card = 841760069965664 := by rw [fVo]; exact J30pp_out_card
  have hVi : inp30_JX_JJ15.JV_in.card = 1613966374762433 := by rw [fVi]; exact J30pp_in_card
  rcases R30L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_Ahet_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  exact hw

@[irreducible] noncomputable def inp45_3 : HetLeftInput R45L :=
  HetLeftInput.ofSiblingAndParts R45L sb45_3
    sb45_3_OHV_eq.1 sb45_3_OHV_eq.2.1 sb45_3_OHV_eq.2.2
    J45pp_out J45pp_in J45pp_out J45pp_in
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN

theorem inp45_3_fields :
    inp45_3.J0_N = sb45_3.P .N ∧ inp45_3.J0_A = sb45_3.P .A ∧ inp45_3.J0_D = sb45_3.P .D ∧
    inp45_3.JH_out = J45pp_out ∧ inp45_3.JH_in = J45pp_in ∧
    inp45_3.JV_out = J45pp_out ∧ inp45_3.JV_in = J45pp_in := by
  unfold inp45_3; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L.hetGao R15_JJ.sigma inp45_3).sigma

theorem R60_B_def : R60_B = (R45L.hetGao R15_JJ.sigma inp45_3).sigma := by unfold R60_B; rfl

theorem R60_B_w :
    R60_B.w .B = 5545626971717559029474668820641 ∧
    R60_B.w .N = 2827685692209402853419261112519 ∧
    R60_B.w .A = 1334691556163146867814200797270 ∧
    R60_B.w .D = 1832348712410873420055697684708 ∧
    R60_B.w .O = 511373705164411514168625235872 ∧
    R60_B.w .H = 511373705164411514168625235872 ∧
    R60_B.w .V = 511373705164411514168625235872 := by
  have hw := w_hetGao R45L R15_JJ.sigma inp45_3
  rcases inp45_3_fields with ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩
  have hJN : inp45_3.J0_N.card = 62298147705108045802258 := by rw [fN]; exact sb45_3_w.2.1
  have hJA : inp45_3.J0_A.card = 33984672531770492355538 := by rw [fA]; exact sb45_3_w.2.2.1
  have hJD : inp45_3.J0_D.card = 24712133125352284464843 := by rw [fD]; exact sb45_3_w.2.2.2.1
  have hHo : inp45_3.JH_out.card = 44503522727863088449703 := by rw [fHo]; exact J45pp_out_card
  have hHi : inp45_3.JH_in.card = 77444395021300287273288 := by rw [fHi]; exact J45pp_in_card
  have hVo : inp45_3.JV_out.card = 44503522727863088449703 := by rw [fVo]; exact J45pp_out_card
  have hVi : inp45_3.JV_in.card = 77444395021300287273288 := by rw [fVi]; exact J45pp_in_card
  rcases R45L_w with ⟨lB, lN, lA, lD, lO, lH, lV⟩
  rcases R15_JJ_sigma_w with ⟨rB, rN, rA, rD, rO, rH, rV⟩
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi, lB, lN, lA, lD, lO, lH, lV, rB, rN, rA, rD, rO, rH, rV] at hw
  norm_num at hw
  rcases hw with ⟨wB, wN, wA, wD, wO, wH, wV⟩
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> rw [R60_B_def, Realisation.w_sigma]
  · exact wB
  · exact wN
  · exact wD
  · exact wA
  · exact wO
  · exact wV
  · exact wH

private def strongPowPiCast' {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ where
  toEquiv := Equiv.piCongrLeft (fun _ => V) (Fin.castOrderIso h).toEquiv
  map_rel_iff' := by subst h; intro a b; rfl

private def e165 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165 : (∑ i : Fin 3, e165 i) = 165 := by decide

@[irreducible] noncomputable def R3_165 : (i : Fin 3) → Realisation Letter Letter.sep (strongPowPi C7 (e165 i))
  | ⟨0, _⟩ => R35_B
  | ⟨1, _⟩ => R70_B
  | ⟨2, _⟩ => R60_B

private theorem vec3_0' (a b c : Letter) : ![a, b, c] 0 = a := rfl
private theorem vec3_1' (a b c : Letter) : ![a, b, c] 1 = b := rfl
private theorem vec3_2' (a b c : Letter) : ![a, b, c] 2 = c := rfl
private theorem vec4_0' (a b c d : Letter) : ![a, b, c, d] 0 = a := rfl
private theorem vec4_1' (a b c d : Letter) : ![a, b, c, d] 1 = b := rfl
private theorem vec4_2' (a b c d : Letter) : ![a, b, c, d] 2 = c := rfl
private theorem vec4_3' (a b c d : Letter) : ![a, b, c, d] 3 = d := rfl

@[irreducible] noncomputable def R165 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165 R3_165 BPZTables.S3b).mapIso (strongPowPiCast' sum_e165)

theorem R165_def :
    R165 = (Realisation.multiSubst e165 R3_165 BPZTables.S3b).mapIso (strongPowPiCast' sum_e165) := by
  unfold R165; rfl

theorem R165_w :
    R165.w .B = 4253907504590141647991021808119148903570622931052967299333587353282779145527863608327 ∧
    R165.w .N = 888939313555059751850036500899712370696708542269127636067701860928065167293905066358 ∧
    R165.w .A = 1711206271430388032556110967226250740008596710977074696991764370094825795341000320763 ∧
    R165.w .D = 1821322013939755885140123453640130185543824948863445391359212660562318439112668468734 ∧
    R165.w .O = 0 ∧
    R165.w .H = 266359802274633675648411941435841985271719924377368895559064724634325438948991909992 ∧
    R165.w .V = 266359802274633675648411941435841985271719924377368895559064724634325438948991909992 := by
  rcases R35_B_w with ⟨w0B, w0N, w0A, w0D, w0O, w0H, w0V⟩
  rcases R70_B_w with ⟨w1B, w1N, w1A, w1D, w1O, w1H, w1V⟩
  rcases R60_B_w with ⟨w2B, w2N, w2A, w2D, w2O, w2H, w2V⟩
  have rw_R3_0 : ∀ a, (R3_165 0).w a = match a with
      | .B => 834016390090402087 | .N => 497294845994483462
      | .A => 220212674260559115 | .D => 180129526521779774
      | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun a => by
    unfold R3_165; cases a
    · exact w0B
    · exact w0N
    · exact w0A
    · exact w0D
    · exact w0O
    · exact w0H
    · exact w0V
  have rw_R3_1 : ∀ a, (R3_165 1).w a = match a with
      | .B => 748904237324878412207057931629077313 | .N => 370454522852059445920852662905291023
      | .A => 183758904808757699773636383003208206 | .D => 253975121415290529707822625974857412
      | .O => 69623460222791227508893968036561248 | .H => 69623460222791227508893968036561248
      | .V => 69623460222791227508893968036561248 := fun a => by
    unfold R3_165; cases a
    · exact w1B
    · exact w1N
    · exact w1A
    · exact w1D
    · exact w1O
    · exact w1H
    · exact w1V
  have rw_R3_2 : ∀ a, (R3_165 2).w a = match a with
      | .B => 5545626971717559029474668820641 | .N => 2827685692209402853419261112519
      | .A => 1334691556163146867814200797270 | .D => 1832348712410873420055697684708
      | .O => 511373705164411514168625235872 | .H => 511373705164411514168625235872
      | .V => 511373705164411514168625235872 := fun a => by
    unfold R3_165; cases a
    · exact w2B
    · exact w2N
    · exact w2A
    · exact w2D
    · exact w2O
    · exact w2H
    · exact w2V
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .B]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .N]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .A]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .D]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .O]
    simp only [BPZTables.T3bList, List.map_nil, List.sum_nil]
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .H]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl
  · rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok .V]
    simp only [Fin.prod_univ_three, BPZTables.T3bList, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, vec3_0', vec3_1', vec3_2', rw_R3_0, rw_R3_1, rw_R3_2]
    rfl

private def e660 : Fin 4 → ℕ := fun _ => 165

private theorem sum_e660 : (∑ i : Fin 4, e660 i) = 660 := by decide

def m660Card : ℕ :=
  418248780793354607063764716308387111700890123307248233150791252015202280406574032881130304224683127112188665443779900225513591481079875037745216236986076801677913414165336360231924625967106101176314204836571721010519836217838192385775871540863247617219666136512332011852123774184897323375838480567294728424813708748250591051182032001272001

theorem m660Card_le_pi : m660Card ≤ (strongPowPi C7 660).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e660 (fun _ => R165) BPZTables.C4aList BPZTables.C4a_ok
  have hsum : (BPZTables.C4aList.map fun x => ∏ i : Fin 4, R165.w (x i)).sum = m660Card := by
    rcases R165_w with ⟨wB, wN, wA, wD, wO, wH, wV⟩
    have rw_R165 : ∀ a, R165.w a = match a with
        | .B => 4253907504590141647991021808119148903570622931052967299333587353282779145527863608327
        | .N => 888939313555059751850036500899712370696708542269127636067701860928065167293905066358
        | .A => 1711206271430388032556110967226250740008596710977074696991764370094825795341000320763
        | .D => 1821322013939755885140123453640130185543824948863445391359212660562318439112668468734
        | .O => 0
        | .H => 266359802274633675648411941435841985271719924377368895559064724634325438948991909992
        | .V => 266359802274633675648411941435841985271719924377368895559064724634325438948991909992 := fun a => by
      cases a; exacts [wB, wN, wA, wD, wO, wH, wV]
    simp only [Fin.prod_univ_four, BPZTables.C4aList, List.map_cons, List.map_nil, List.sum_cons,
        List.sum_nil, vec4_0', vec4_1', vec4_2', vec4_3', rw_R165]
    rfl
  exact le_trans (le_trans (le_of_eq hsum.symm) hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast' sum_e660)))

theorem c7_lower_parity_peak_card :
    m660Card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 660).indepNum := by
  have h1 := m660Card_le_pi
  have h2 : (strongPowPi C7 660).indepNum = (strongPowPi (SimpleGraph.cycleGraph 7) 660).indepNum := by
    rw [← strongPow_indepNum_eq_pi, iso_indepNum_eq (strongPowCongr c7IsoCycleGraph 660),
        strongPow_indepNum_eq_pi]
  omega

def c7_lower_num_parity_peak : ℕ := 3258838060196637
def c7_lower_den_parity_peak : ℕ := 1000000000000000

theorem c7_lower_parity_peak_pow_le :
    c7_lower_num_parity_peak ^ 660 ≤ c7_lower_den_parity_peak ^ 660 * m660Card := by
  set_option exponentiation.threshold 4096 in
  exact nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_parity_peak :
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m660Card ≤ (strongPow C7 660).indepNum := by
    rw [strongPow_indepNum_eq_pi]; exact m660Card_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (d := 660)
    (by decide) (by decide) hm c7_lower_parity_peak_pow_le

theorem c7_lower_parity_peak_gt_m1 :
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) := by
  unfold c7_lower_num_m1 c7_lower_den_m1 c7_lower_num_parity_peak c7_lower_den_parity_peak
  norm_num

theorem c7_lower_parity_peak_gt_bundle_m660 :
    (3258838060196527 : ℝ) / (1000000000000000 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) := by
  unfold c7_lower_num_parity_peak c7_lower_den_parity_peak
  norm_num

theorem c7_lower_parity_peak_sharp :
    c7_lower_den_parity_peak ^ 660 * m660Card < (c7_lower_num_parity_peak + 1) ^ 660 := by
  set_option exponentiation.threshold 4096 in
  exact Nat.le_of_ble_eq_true
    (rfl : Nat.ble (c7_lower_den_parity_peak ^ 660 * m660Card + 1) ((c7_lower_num_parity_peak + 1) ^ 660) = true)

end ParityPeakM660

end ShannonC7
