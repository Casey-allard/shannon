/-
  Pure-kernel Lean 4 certification of the Wave 21 (`d = 330`) asymptotic lower bound upgrading `J₃₀`
  via cross-block `C₂₁(R10A, R10.sigma, R10A.sigma)` aligned across `R30L_w2b`'s 6 5D blocks under
  automorphisms `[T₄, T₄, T₄, T₅, T₅, T₅]`, yielding `J₃₀_tot = 2,455,957,572,166,433` and
  `J₃₀_out = 842,167,111,246,522` avoiding `R30L_w2b.P .N` (`ZERO` new 5D/10D trie tables):
    `3258838752429883 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.Wave20Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Section 1: Cross-Block Isomorphism `crossBlock30_w21_iso` and Rectangle Mapping -/

def shuffle30_iso :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ (strongPowPi C7 5 ⊠ strongPowPi C7 5)) ≃g
      ((strongPowPi C7 10 ⊠ strongPowPi C7 5) ⊠ (strongPowPi C7 10 ⊠ strongPowPi C7 5)) where
  toFun p := ((p.1.1, p.2.1), (p.1.2, p.2.2))
  invFun q := ((q.1.1, q.2.1), (q.1.2, q.2.2))
  left_inv := by rintro ⟨⟨_, _⟩, ⟨_, _⟩⟩; rfl
  right_inv := by rintro ⟨⟨_, _⟩, ⟨_, _⟩⟩; rfl
  map_rel_iff' := by
    rintro ⟨⟨a1, a2⟩, ⟨a3, a4⟩⟩ ⟨⟨b1, b2⟩, ⟨b3, b4⟩⟩
    have hneq :
        (((a1, a3), (a2, a4)) : ((Fin 10 → ZMod 7) × (Fin 5 → ZMod 7)) ×
            ((Fin 10 → ZMod 7) × (Fin 5 → ZMod 7))) ≠
          ((b1, b3), (b2, b4)) ↔
        (((a1, a2), (a3, a4)) : ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) ×
            ((Fin 5 → ZMod 7) × (Fin 5 → ZMod 7))) ≠
          ((b1, b2), (b3, b4)) := by
      simp only [ne_eq, Prod.mk.injEq]
      tauto
    constructor
    · rintro ⟨hn, hL, hR⟩
      rcases eq_or_strongProd_adj.mp hL with ⟨h1, h3⟩
      rcases eq_or_strongProd_adj.mp hR with ⟨h2, h4⟩
      exact ⟨hneq.mp hn, eq_or_strongProd_adj.mpr ⟨h1, h2⟩, eq_or_strongProd_adj.mpr ⟨h3, h4⟩⟩
    · rintro ⟨hn, hL, hR⟩
      rcases eq_or_strongProd_adj.mp hL with ⟨h1, h2⟩
      rcases eq_or_strongProd_adj.mp hR with ⟨h3, h4⟩
      exact ⟨hneq.mpr hn, eq_or_strongProd_adj.mpr ⟨h1, h3⟩, eq_or_strongProd_adj.mpr ⟨h2, h4⟩⟩

def crossBlock30_w21_iso :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10) ≃g strongPowPi C7 30 :=
  RelIso.trans
    (prodCongr (prodCongr T10_T4_pi_iso T10_pi_iso)
      (RelIso.trans (strongProdIsoAdd C7 5 5).symm (prodCongr T4_pi_iso T5_pi_iso)))
    (RelIso.trans shuffle30_iso
      (RelIso.trans (prodCongr (strongProdIsoAdd C7 10 5) (strongProdIsoAdd C7 10 5))
        (strongProdIsoAdd C7 15 15)))

private theorem map_crossBlock30_w21_rect
    (A10 B10 : Finset (Fin 10 → ZMod 7)) (C5 D5 : Finset (Fin 5 → ZMod 7)) :
    ((A10 ×ˢ B10) ×ˢ prodSet C5 D5).map crossBlock30_w21_iso.toEquiv.toEmbedding =
      prodSet
        (prodSet (A10.map T10_T4_pi_iso.toRelEmbedding.toEmbedding)
                 (C5.map T4_pi_iso.toEquiv.toEmbedding))
        (prodSet (B10.map T10_pi_iso.toRelEmbedding.toEmbedding)
                 (D5.map T5_pi_iso.toEquiv.toEmbedding)) := by
  ext w
  simp only [prodSet_def, Finset.mem_map, Finset.mem_product, Equiv.toEmbedding_apply,
    RelIso.coe_fn_toEquiv]
  constructor
  · rintro ⟨⟨⟨a, b⟩, y⟩, ⟨⟨ha, hb⟩, ⟨⟨c, d⟩, ⟨hc, hd⟩, rfl⟩⟩, rfl⟩
    refine ⟨((strongProdIsoAdd C7 10 5) (T10_T4_pi_iso a, T4_pi_iso c),
             (strongProdIsoAdd C7 10 5) (T10_pi_iso b, T5_pi_iso d)),
      ⟨⟨(T10_T4_pi_iso a, T4_pi_iso c), ⟨⟨a, ha, rfl⟩, ⟨c, hc, rfl⟩⟩, rfl⟩,
       ⟨(T10_pi_iso b, T5_pi_iso d), ⟨⟨b, hb, rfl⟩, ⟨d, hd, rfl⟩⟩, rfl⟩⟩, ?_⟩
    dsimp only [crossBlock30_w21_iso, prodCongr, shuffle30_iso]
    simp only [RelIso.trans_apply, RelIso.coe_fn_mk]
    rfl
  · rintro ⟨⟨xL, xR⟩, ⟨⟨⟨a', c'⟩, ⟨⟨a, ha, rfl⟩, ⟨c, hc, rfl⟩⟩, rfl⟩,
                        ⟨⟨b', d'⟩, ⟨⟨b, hb, rfl⟩, ⟨d, hd, rfl⟩⟩, rfl⟩⟩, rfl⟩
    refine ⟨((a, b), (strongProdIsoAdd C7 5 5) (c, d)),
      ⟨⟨ha, hb⟩, ⟨(c, d), ⟨hc, hd⟩, rfl⟩⟩, ?_⟩
    dsimp only [crossBlock30_w21_iso, prodCongr, shuffle30_iso]
    simp only [RelIso.trans_apply, RelIso.coe_fn_mk]
    rfl

/-! ### Section 2: `J30_w21`, Independence, Total Cardinality, and Exact `J30_w21_out_card` -/

def block30_c21_w21 (w : Letter × Letter × Letter) :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  (R10A.P w.1 ×ˢ R10.sigma.P w.2.1) ×ˢ R10A.sigma.P w.2.2

theorem block30_c21_w21_indep (w : Letter × Letter × Letter) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (block30_c21_w21 w : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [block30_c21_w21]
  exact isIndepSet_strongProd
    (isIndepSet_strongProd (R10A.hindep w.1) (R10.sigma.hindep w.2.1))
    (R10A.sigma.hindep w.2.2)

theorem block30_c21_w21_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
      (block30_c21_w21 u) (block30_c21_w21 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · refine sep_prod_left ?_
    rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact sep_prod_left (R10A.hsep u.1 v.1 h1)
    · exact sep_prod_right (R10.sigma.hsep u.2.1 v.2.1 h2)
  · exact sep_prod_right (R10A.sigma.hsep u.2.2 v.2.2 h3)

theorem block30_c21_w21_card (w : Letter × Letter × Letter) :
    (block30_c21_w21 w).card = R10A.w w.1 * R10.sigma.w w.2.1 * R10A.sigma.w w.2.2 := by
  rw [block30_c21_w21, Finset.card_product, Finset.card_product]
  rfl

private theorem biUnion_c21_w21_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      ((l.toFinset.biUnion block30_c21_w21) :
        Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block30_c21_w21_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block30_c21_w21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_w21_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block30_c21_w21).card =
      (l.map fun w => R10A.w w.1 * R10.sigma.w w.2.1 * R10A.sigma.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w21 u) (rest.toFinset.biUnion block30_c21_w21) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block30_c21_w21_card, ih hs.2, List.map_cons, List.sum_cons]

@[irreducible] def J30_w21_raw :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  C21List.toFinset.biUnion block30_c21_w21

theorem J30_w21_raw_def : J30_w21_raw = C21List.toFinset.biUnion block30_c21_w21 := by
  unfold J30_w21_raw; rfl

theorem J30_w21_raw_indep :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (J30_w21_raw : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [J30_w21_raw_def]; exact biUnion_c21_w21_indep C21List C21List_sep_ok

theorem J30_w21_raw_card : J30_w21_raw.card = 2455957572166433 := by
  rw [J30_w21_raw_def, biUnion_c21_w21_card C21List C21List_sep_ok]
  have h10a := R10A_w
  have h10 := R10_w
  have h10a_fn : ∀ l, R10A.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 16744 | .D => 12236
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10a.1, h10a.2.1, h10a.2.2.1, h10a.2.2.2.1, h10a.2.2.2.2.1, h10a.2.2.2.2.2.1, h10a.2.2.2.2.2.2]
  have h10s_fn : ∀ l, R10.sigma.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 14490 | .D => 14490
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; rw [Realisation.w_sigma]; cases l
    · exact h10.1
    · exact h10.2.1
    · exact h10.2.2.2.1
    · exact h10.2.2.1
    · exact h10.2.2.2.2.1
    · exact h10.2.2.2.2.2.2
    · exact h10.2.2.2.2.2.1
  have h10as_fn : ∀ l, R10A.sigma.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 12236 | .D => 16744
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; rw [Realisation.w_sigma]; cases l
    · exact h10a.1
    · exact h10a.2.1
    · exact h10a.2.2.2.1
    · exact h10a.2.2.1
    · exact h10a.2.2.2.2.1
    · exact h10a.2.2.2.2.2.2
    · exact h10a.2.2.2.2.2.1
  simp only [C21List, h10a_fn, h10s_fn, h10as_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J30_w21 : Finset (Fin 30 → ZMod 7) :=
  J30_w21_raw.map crossBlock30_w21_iso.toEquiv.toEmbedding

theorem J30_w21_def : J30_w21 = J30_w21_raw.map crossBlock30_w21_iso.toEquiv.toEmbedding := by
  unfold J30_w21; rfl

theorem J30_w21_indep : (strongPowPi C7 30).IsIndepSet (J30_w21 : Set (Fin 30 → ZMod 7)) := by
  rw [J30_w21_def]; exact isIndepSet_map_iso crossBlock30_w21_iso J30_w21_raw_indep

theorem J30_w21_card : J30_w21.card = 2455957572166433 := by
  rw [J30_w21_def, Finset.card_map, J30_w21_raw_card]

open Classical in
noncomputable def J30_w21_out : Finset (Fin 30 → ZMod 7) :=
  J30_w21.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J30_w21_in : Finset (Fin 30 → ZMod 7) :=
  J30_w21 \ J30_w21_out

open Classical in
theorem J30_w21_out_indep : (strongPowPi C7 30).IsIndepSet (J30_w21_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_w21_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_w21_in_indep : (strongPowPi C7 30).IsIndepSet (J30_w21_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w21_in
  exact isIndepSet_subset J30_w21_indep Finset.sdiff_subset

open Classical in
theorem J30_w21_out_sep_in : Sep (strongPowPi C7 30) J30_w21_out J30_w21_in := by
  unfold J30_w21_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_w21_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_w21_out_sep_R30LN : Sep (strongPowPi C7 30) J30_w21_out (R30L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

/-! ### Rectangle `out`-Count Machinery for `J30_w21_out_card` -/

private def d16_t4_R10A : Letter → Vec16
  | .B => d16_w2b_t4_R10A_B_val
  | .O => d16_w2b_t4_R10A_O_val
  | .H => d16_w2b_t4_R10A_H_val
  | .V => d16_w2b_t4_R10A_V_val
  | .N => d16_w2b_t4_R10A_N_val
  | .A => d16_w2b_t4_R10A_A_val
  | .D => d16_w2b_t4_R10A_D_val

private theorem sum_T10A_T4_w2b_P (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P l), g (sig10Pi_w2b z) =
      vec16Eval (d16_t4_R10A l) g := by
  cases l
  · exact sum_T10A_T4_w2b_P_B g
  · exact sum_T10A_T4_w2b_P_N g
  · exact sum_T10A_T4_w2b_P_A g
  · exact sum_T10A_T4_w2b_P_D g
  · exact sum_T10A_T4_w2b_P_O g
  · exact sum_T10A_T4_w2b_P_H g
  · exact sum_T10A_T4_w2b_P_V g

private def d16_t5_R10s : Letter → Vec16
  | .B => d16_w2b_TB_val
  | .O => d16_w2b_TS_val
  | .H => d16_w2b_TPV_val
  | .V => d16_w2b_TPH_val
  | .N => d16_w2b_TX0_val
  | .A => d16_w2b_TXH_val
  | .D => d16_w2b_TXV_val

private theorem sum_T10s_T5_w2b_P (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.sigma.P l), g (sig10Pi_w2b z) =
      vec16Eval (d16_t5_R10s l) g := by
  cases l
  · exact sum_T10_w2b_P_B g
  · exact sum_T10_w2b_P_N g
  · exact sum_T10_w2b_P_D g
  · exact sum_T10_w2b_P_A g
  · exact sum_T10_w2b_P_O g
  · exact sum_T10_w2b_P_V g
  · exact sum_T10_w2b_P_H g

private theorem d5_T4_B5_hi_w21 : d5_T4_B5_val.v8 = 0 ∧ d5_T4_B5_val.v9 = 0 ∧ d5_T4_B5_val.v10 = 0 ∧ d5_T4_B5_val.v11 = 0 ∧
    d5_T4_B5_val.v12 = 0 ∧ d5_T4_B5_val.v13 = 0 ∧ d5_T4_B5_val.v14 = 0 ∧ d5_T4_B5_val.v15 = 0 := by decide
private theorem d5_T4_S5_hi_w21 : d5_T4_S5_val.v8 = 0 ∧ d5_T4_S5_val.v9 = 0 ∧ d5_T4_S5_val.v10 = 0 ∧ d5_T4_S5_val.v11 = 0 ∧
    d5_T4_S5_val.v12 = 0 ∧ d5_T4_S5_val.v13 = 0 ∧ d5_T4_S5_val.v14 = 0 ∧ d5_T4_S5_val.v15 = 0 := by decide
private theorem d5_T4_PH5_hi_w21 : d5_T4_PH5_val.v8 = 0 ∧ d5_T4_PH5_val.v9 = 0 ∧ d5_T4_PH5_val.v10 = 0 ∧ d5_T4_PH5_val.v11 = 0 ∧
    d5_T4_PH5_val.v12 = 0 ∧ d5_T4_PH5_val.v13 = 0 ∧ d5_T4_PH5_val.v14 = 0 ∧ d5_T4_PH5_val.v15 = 0 := by decide
private theorem d5_T4_PV5_hi_w21 : d5_T4_PV5_val.v8 = 0 ∧ d5_T4_PV5_val.v9 = 0 ∧ d5_T4_PV5_val.v10 = 0 ∧ d5_T4_PV5_val.v11 = 0 ∧
    d5_T4_PV5_val.v12 = 0 ∧ d5_T4_PV5_val.v13 = 0 ∧ d5_T4_PV5_val.v14 = 0 ∧ d5_T4_PV5_val.v15 = 0 := by decide
private theorem d5_T4_X05_hi_w21 : d5_T4_X05_val.v8 = 0 ∧ d5_T4_X05_val.v9 = 0 ∧ d5_T4_X05_val.v10 = 0 ∧ d5_T4_X05_val.v11 = 0 ∧
    d5_T4_X05_val.v12 = 0 ∧ d5_T4_X05_val.v13 = 0 ∧ d5_T4_X05_val.v14 = 0 ∧ d5_T4_X05_val.v15 = 0 := by decide
private theorem d5_T4_XH5_hi_w21 : d5_T4_XH5_val.v8 = 0 ∧ d5_T4_XH5_val.v9 = 0 ∧ d5_T4_XH5_val.v10 = 0 ∧ d5_T4_XH5_val.v11 = 0 ∧
    d5_T4_XH5_val.v12 = 0 ∧ d5_T4_XH5_val.v13 = 0 ∧ d5_T4_XH5_val.v14 = 0 ∧ d5_T4_XH5_val.v15 = 0 := by decide
private theorem d5_T4_XV5_hi_w21 : d5_T4_XV5_val.v8 = 0 ∧ d5_T4_XV5_val.v9 = 0 ∧ d5_T4_XV5_val.v10 = 0 ∧ d5_T4_XV5_val.v11 = 0 ∧
    d5_T4_XV5_val.v12 = 0 ∧ d5_T4_XV5_val.v13 = 0 ∧ d5_T4_XV5_val.v14 = 0 ∧ d5_T4_XV5_val.v15 = 0 := by decide
private theorem d5_T4_X15_hi_w21 : d5_T4_X15_val.v8 = 0 ∧ d5_T4_X15_val.v9 = 0 ∧ d5_T4_X15_val.v10 = 0 ∧ d5_T4_X15_val.v11 = 0 ∧
    d5_T4_X15_val.v12 = 0 ∧ d5_T4_X15_val.v13 = 0 ∧ d5_T4_X15_val.v14 = 0 ∧ d5_T4_X15_val.v15 = 0 := by decide

private theorem d5_TB5_hi_w21 : d5_TB5_val.v8 = 0 ∧ d5_TB5_val.v9 = 0 ∧ d5_TB5_val.v10 = 0 ∧ d5_TB5_val.v11 = 0 ∧
    d5_TB5_val.v12 = 0 ∧ d5_TB5_val.v13 = 0 ∧ d5_TB5_val.v14 = 0 ∧ d5_TB5_val.v15 = 0 := by decide
private theorem d5_TS5_hi_w21 : d5_TS5_val.v8 = 0 ∧ d5_TS5_val.v9 = 0 ∧ d5_TS5_val.v10 = 0 ∧ d5_TS5_val.v11 = 0 ∧
    d5_TS5_val.v12 = 0 ∧ d5_TS5_val.v13 = 0 ∧ d5_TS5_val.v14 = 0 ∧ d5_TS5_val.v15 = 0 := by decide
private theorem d5_TPH5_hi_w21 : d5_TPH5_val.v8 = 0 ∧ d5_TPH5_val.v9 = 0 ∧ d5_TPH5_val.v10 = 0 ∧ d5_TPH5_val.v11 = 0 ∧
    d5_TPH5_val.v12 = 0 ∧ d5_TPH5_val.v13 = 0 ∧ d5_TPH5_val.v14 = 0 ∧ d5_TPH5_val.v15 = 0 := by decide
private theorem d5_TPV5_hi_w21 : d5_TPV5_val.v8 = 0 ∧ d5_TPV5_val.v9 = 0 ∧ d5_TPV5_val.v10 = 0 ∧ d5_TPV5_val.v11 = 0 ∧
    d5_TPV5_val.v12 = 0 ∧ d5_TPV5_val.v13 = 0 ∧ d5_TPV5_val.v14 = 0 ∧ d5_TPV5_val.v15 = 0 := by decide
private theorem d5_TX05_hi_w21 : d5_TX05_val.v8 = 0 ∧ d5_TX05_val.v9 = 0 ∧ d5_TX05_val.v10 = 0 ∧ d5_TX05_val.v11 = 0 ∧
    d5_TX05_val.v12 = 0 ∧ d5_TX05_val.v13 = 0 ∧ d5_TX05_val.v14 = 0 ∧ d5_TX05_val.v15 = 0 := by decide
private theorem d5_TXH5_hi_w21 : d5_TXH5_val.v8 = 0 ∧ d5_TXH5_val.v9 = 0 ∧ d5_TXH5_val.v10 = 0 ∧ d5_TXH5_val.v11 = 0 ∧
    d5_TXH5_val.v12 = 0 ∧ d5_TXH5_val.v13 = 0 ∧ d5_TXH5_val.v14 = 0 ∧ d5_TXH5_val.v15 = 0 := by decide
private theorem d5_TXV5_hi_w21 : d5_TXV5_val.v8 = 0 ∧ d5_TXV5_val.v9 = 0 ∧ d5_TXV5_val.v10 = 0 ∧ d5_TXV5_val.v11 = 0 ∧
    d5_TXV5_val.v12 = 0 ∧ d5_TXV5_val.v13 = 0 ∧ d5_TXV5_val.v14 = 0 ∧ d5_TXV5_val.v15 = 0 := by decide
private theorem d5_TX15_hi_w21 : d5_TX15_val.v8 = 0 ∧ d5_TX15_val.v9 = 0 ∧ d5_TX15_val.v10 = 0 ∧ d5_TX15_val.v11 = 0 ∧
    d5_TX15_val.v12 = 0 ∧ d5_TX15_val.v13 = 0 ∧ d5_TX15_val.v14 = 0 ∧ d5_TX15_val.v15 = 0 := by decide

private theorem sum_rect30_w21_out (a b : Letter)
    {tC tC4 tD tD5 : Trie7 5} {dC dD : Vec16}
    (hC_map : trieAll (fun w => tC4.memBool (T4_fn w)) tC = true) (hC_card : tC4.card = tC.card)
    (hdC : dist5_3List tC4 = dC)
    (hC0 : dC.v8 = 0 ∧ dC.v9 = 0 ∧ dC.v10 = 0 ∧ dC.v11 = 0 ∧ dC.v12 = 0 ∧ dC.v13 = 0 ∧ dC.v14 = 0 ∧ dC.v15 = 0)
    (hD_map : trieAll (fun w => tD5.memBool (T5_fn w)) tD = true) (hD_card : tD5.card = tD.card)
    (hdD : dist5_3List tD5 = dD)
    (hD0 : dD.v8 = 0 ∧ dD.v9 = 0 ∧ dD.v10 = 0 ∧ dD.v11 = 0 ∧ dD.v12 = 0 ∧ dD.v13 = 0 ∧ dD.v14 = 0 ∧ dD.v15 = 0) :
    ∑ w ∈ ((R10A.P a ×ˢ R10.sigma.P b) ×ˢ prodSet (piSet5 tC) (piSet5 tD)).map
        crossBlock30_w21_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b w < 2 then 1 else 0) =
      vec16Eval (J10ppData.conv4 (lift15 (d16_t4_R10A a) dC) (lift15 (d16_t5_R10s b) dD))
        (fun s => if s < 2 then 1 else 0) := by
  rw [map_crossBlock30_w21_rect, piSet5_map_T4 hC_map hC_card, piSet5_map_T5 hD_map hD_card]
  exact eval_conv4_prod_w2b
    (eval_lift15_prod_w2b (sum_T10A_T4_w2b_P a) hdC hC0)
    (eval_lift15_prod_w2b (sum_T10s_T5_w2b_P b) hdD hD0)
    (fun s => if s < 2 then 1 else 0)

private def pair30_w21_out (dL dR dC dD : Vec16) : ℕ :=
  vec16Eval (J10ppData.conv4 (lift15 dL dC) (lift15 dR dD)) (fun s => if s < 2 then 1 else 0)

private def block30_w21_out_val (w : Letter × Letter × Letter) : ℕ :=
  let dL := d16_t4_R10A w.1
  let dR := d16_t5_R10s w.2.1
  match w.2.2 with
  | .B =>
      pair30_w21_out dL dR d5_T4_B5_val d5_TB5_val +
      pair30_w21_out dL dR d5_T4_PV5_val d5_TXH5_val +
      pair30_w21_out dL dR d5_T4_PH5_val d5_TXV5_val +
      pair30_w21_out dL dR d5_T4_XV5_val d5_TPV5_val +
      pair30_w21_out dL dR d5_T4_XH5_val d5_TPH5_val
  | .O =>
      pair30_w21_out dL dR d5_T4_S5_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X05_val d5_TS5_val
  | .H =>
      pair30_w21_out dL dR d5_T4_PH5_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X05_val d5_TPH5_val
  | .V =>
      pair30_w21_out dL dR d5_T4_PV5_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X05_val d5_TPV5_val
  | .N =>
      pair30_w21_out dL dR d5_T4_X05_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X15_val d5_TX15_val
  | .A =>
      pair30_w21_out dL dR d5_T4_XV5_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X05_val d5_TXV5_val
  | .D =>
      pair30_w21_out dL dR d5_T4_XH5_val d5_TX05_val +
      pair30_w21_out dL dR d5_T4_X05_val d5_TXH5_val

private theorem prod_left_union_disjoint_w21 {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G_L : SimpleGraph V} {G_R : SimpleGraph W}
    (L : Finset V) {A B : Finset W} (hsep : Sep G_R A B) :
    Disjoint (L ×ˢ A) (L ×ˢ B) :=
  (sep_prod_right (G₁ := G_L) (G₂ := G_R) (A₁ := L) (A₂ := L) hsep).disjoint

private theorem R10A_sigma_P_eq_w21 :
    R10A.sigma.P .B = prodSet (piSet5 tB5) (piSet5 tB5) ∪ prodSet (piSet5 tPV5) (piSet5 tXH5) ∪
        prodSet (piSet5 tPH5) (piSet5 tXV5) ∪ prodSet (piSet5 tXV5) (piSet5 tPV5) ∪
        prodSet (piSet5 tXH5) (piSet5 tPH5) ∧
    R10A.sigma.P .O = prodSet (piSet5 tS5) (piSet5 tX05) ∪ prodSet (piSet5 tX05) (piSet5 tS5) ∧
    R10A.sigma.P .H = prodSet (piSet5 tPH5) (piSet5 tX05) ∪ prodSet (piSet5 tX05) (piSet5 tPH5) ∧
    R10A.sigma.P .V = prodSet (piSet5 tPV5) (piSet5 tX05) ∪ prodSet (piSet5 tX05) (piSet5 tPV5) ∧
    R10A.sigma.P .N = prodSet (piSet5 tX05) (piSet5 tX05) ∪ prodSet (piSet5 tX15) (piSet5 tX15) ∧
    R10A.sigma.P .A = prodSet (piSet5 tXV5) (piSet5 tX05) ∪ prodSet (piSet5 tX05) (piSet5 tXV5) ∧
    R10A.sigma.P .D = prodSet (piSet5 tXH5) (piSet5 tX05) ∪ prodSet (piSet5 tX05) (piSet5 tXH5) := by
  have hb := baseR5_P_eq
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · change R10A.P .B = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.1, hb.2.2.2.2.2.2, hb.2.2.2.1, hb.2.2.2.2.2.1, hb.2.2.1]
  · change R10A.P .O = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.2.2.2.2.1, hb.2.1]
  · change R10A.P .V = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.2.2.2.2.2.1, hb.2.1]
  · change R10A.P .H = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.2.2.2.2.2.2, hb.2.1]
  · change R10A.P .N = _
    rw [R10A_N_eq_R10_N, R10_N_eq_X0_10, X0_10]
  · change R10A.P .D = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.2.2.1, hb.2.1]
  · change R10A.P .A = _
    rw [R10A_def]
    simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, ← prodSet_def,
      Realisation.sigma, Realisation.reindex, Letter.sigma, Equiv.coe_fn_mk, Letter.sigmaFun]
    rw [hb.2.2.2.1, hb.2.1]

private theorem sum_block30_w21_out (w : Letter × Letter × Letter) :
    ∑ x ∈ (block30_c21_w21 w).map crossBlock30_w21_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b x < 2 then 1 else 0) =
      block30_w21_out_val w := by
  rcases w with ⟨a, b, c⟩
  dsimp only [block30_c21_w21, block30_w21_out_val, pair30_w21_out]
  have hb := baseR5_P_eq
  have s5 := baseR5.hsep
  have hL_sep : ∀ {X₁ X₂ Y₁ Y₂ : Finset (Fin 5 → ZMod 7)},
      (Sep (strongPowPi C7 5) X₁ X₂ ∨ Sep (strongPowPi C7 5) Y₁ Y₂) →
      Sep (strongPowPi C7 10) (prodSet X₁ Y₁) (prodSet X₂ Y₂) := fun h => prodSet_sep h
  have h5_X0_X15 : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq, ← hb.2.1, ← hb.2.2.1, ← hb.2.2.2.1]
    exact Sep.union_right (s5 .N .A rfl) (s5 .N .D rfl)
  cases c
  · -- .B (5 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tB5) (X₂ := piSet5 tPV5) (Y₁ := piSet5 tB5) (Y₂ := piSet5 tXH5)
      (Or.inl (by rw [← hb.1, ← hb.2.2.2.2.2.2]; exact s5 .B .V rfl))
    have d123 := Sep.union_left
      (hL_sep (X₁ := piSet5 tB5) (X₂ := piSet5 tPH5) (Y₁ := piSet5 tB5) (Y₂ := piSet5 tXV5)
        (Or.inl (by rw [← hb.1, ← hb.2.2.2.2.2.1]; exact s5 .B .H rfl)))
      (hL_sep (X₁ := piSet5 tPV5) (X₂ := piSet5 tPH5) (Y₁ := piSet5 tXH5) (Y₂ := piSet5 tXV5)
        (Or.inr (by rw [← hb.2.2.2.1, ← hb.2.2.1]; exact s5 .D .A rfl)))
    have d1234 := Sep.union_left (Sep.union_left
      (hL_sep (X₁ := piSet5 tB5) (X₂ := piSet5 tXV5) (Y₁ := piSet5 tB5) (Y₂ := piSet5 tPV5)
        (Or.inr (by rw [← hb.1, ← hb.2.2.2.2.2.2]; exact s5 .B .V rfl)))
      (hL_sep (X₁ := piSet5 tPV5) (X₂ := piSet5 tXV5) (Y₁ := piSet5 tXH5) (Y₂ := piSet5 tPV5)
        (Or.inr (by rw [← hb.2.2.2.1, ← hb.2.2.2.2.2.2]; exact s5 .D .V rfl))))
      (hL_sep (X₁ := piSet5 tPH5) (X₂ := piSet5 tXV5) (Y₁ := piSet5 tXV5) (Y₂ := piSet5 tPV5)
        (Or.inl (by rw [← hb.2.2.2.2.2.1, ← hb.2.2.1]; exact s5 .H .A rfl)))
    have d12345 := Sep.union_left (Sep.union_left (Sep.union_left
      (hL_sep (X₁ := piSet5 tB5) (X₂ := piSet5 tXH5) (Y₁ := piSet5 tB5) (Y₂ := piSet5 tPH5)
        (Or.inr (by rw [← hb.1, ← hb.2.2.2.2.2.1]; exact s5 .B .H rfl)))
      (hL_sep (X₁ := piSet5 tPV5) (X₂ := piSet5 tXH5) (Y₁ := piSet5 tXH5) (Y₂ := piSet5 tPH5)
        (Or.inl (by rw [← hb.2.2.2.2.2.2, ← hb.2.2.2.1]; exact s5 .V .D rfl))))
      (hL_sep (X₁ := piSet5 tPH5) (X₂ := piSet5 tXH5) (Y₁ := piSet5 tXV5) (Y₂ := piSet5 tPH5)
        (Or.inr (by rw [← hb.2.2.1, ← hb.2.2.2.2.2.1]; exact s5 .A .H rfl))))
      (hL_sep (X₁ := piSet5 tXV5) (X₂ := piSet5 tXH5) (Y₁ := piSet5 tPV5) (Y₂ := piSet5 tPH5)
        (Or.inl (by rw [← hb.2.2.1, ← hb.2.2.2.1]; exact s5 .A .D rfl)))
    rw [R10A_sigma_P_eq_w21.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12345)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d1234)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d123)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4B5_map_ok t4B5_card_eq d5_T4_B5_val_eq d5_T4_B5_hi_w21 tTB5_map_ok tTB5_card_eq d5_TB5_val_eq d5_TB5_hi_w21,
        sum_rect30_w21_out a b t4PV5_map_ok t4PV5_card_eq d5_T4_PV5_val_eq d5_T4_PV5_hi_w21 tTXH5_map_ok tTXH5_card_eq d5_TXH5_val_eq d5_TXH5_hi_w21,
        sum_rect30_w21_out a b t4PH5_map_ok t4PH5_card_eq d5_T4_PH5_val_eq d5_T4_PH5_hi_w21 tTXV5_map_ok tTXV5_card_eq d5_TXV5_val_eq d5_TXV5_hi_w21,
        sum_rect30_w21_out a b t4XV5_map_ok t4XV5_card_eq d5_T4_XV5_val_eq d5_T4_XV5_hi_w21 tTPV5_map_ok tTPV5_card_eq d5_TPV5_val_eq d5_TPV5_hi_w21,
        sum_rect30_w21_out a b t4XH5_map_ok t4XH5_card_eq d5_T4_XH5_val_eq d5_T4_XH5_hi_w21 tTPH5_map_ok tTPH5_card_eq d5_TPH5_val_eq d5_TPH5_hi_w21]
  · -- .N (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tX05) (X₂ := piSet5 tX15) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tX15)
      (Or.inl h5_X0_X15)
    rw [R10A_sigma_P_eq_w21.2.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X15_map_ok t4X15_card_eq d5_T4_X15_val_eq d5_T4_X15_hi_w21 tTX15_map_ok tTX15_card_eq d5_TX15_val_eq d5_TX15_hi_w21]
  · -- .A (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tXV5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tXV5)
      (Or.inl (by rw [← hb.2.2.1, ← hb.2.1]; exact s5 .A .N rfl))
    rw [R10A_sigma_P_eq_w21.2.2.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4XV5_map_ok t4XV5_card_eq d5_T4_XV5_val_eq d5_T4_XV5_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTXV5_map_ok tTXV5_card_eq d5_TXV5_val_eq d5_TXV5_hi_w21]
  · -- .D (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tXH5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tXH5)
      (Or.inl (by rw [← hb.2.2.2.1, ← hb.2.1]; exact s5 .D .N rfl))
    rw [R10A_sigma_P_eq_w21.2.2.2.2.2.2, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4XH5_map_ok t4XH5_card_eq d5_T4_XH5_val_eq d5_T4_XH5_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTXH5_map_ok tTXH5_card_eq d5_TXH5_val_eq d5_TXH5_hi_w21]
  · -- .O (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tS5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tS5)
      (Or.inl (by rw [← hb.2.2.2.2.1, ← hb.2.1]; exact s5 .O .N rfl))
    rw [R10A_sigma_P_eq_w21.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4S5_map_ok t4S5_card_eq d5_T4_S5_val_eq d5_T4_S5_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTS5_map_ok tTS5_card_eq d5_TS5_val_eq d5_TS5_hi_w21]
  · -- .H (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tPH5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tPH5)
      (Or.inl (by rw [← hb.2.2.2.2.2.1, ← hb.2.1]; exact s5 .H .N rfl))
    rw [R10A_sigma_P_eq_w21.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4PH5_map_ok t4PH5_card_eq d5_T4_PH5_val_eq d5_T4_PH5_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTPH5_map_ok tTPH5_card_eq d5_TPH5_val_eq d5_TPH5_hi_w21]
  · -- .V (2 rectangles)
    have d12 := hL_sep (X₁ := piSet5 tPV5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tPV5)
      (Or.inl (by rw [← hb.2.2.2.2.2.2, ← hb.2.1]; exact s5 .V .N rfl))
    rw [R10A_sigma_P_eq_w21.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w21 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w21_out a b t4PV5_map_ok t4PV5_card_eq d5_T4_PV5_val_eq d5_T4_PV5_hi_w21 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w21,
        sum_rect30_w21_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w21 tTPV5_map_ok tTPV5_card_eq d5_TPV5_val_eq d5_TPV5_hi_w21]

private theorem biUnion_c21_w21_out_sum (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ w ∈ (l.toFinset.biUnion block30_c21_w21).map crossBlock30_w21_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b w < 2 then 1 else 0) =
      (l.map block30_w21_out_val).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w21 u) (rest.toFinset.biUnion block30_c21_w21) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w21_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        sum_block30_w21_out u, ih hs.2, List.map_cons, List.sum_cons]

private theorem c21_w21_0_eq : block30_w21_out_val (.B, .B, .B) = 826634130240208 := by decide
private theorem c21_w21_1_eq : block30_w21_out_val (.B, .A, .V) = 373922979570 := by decide
private theorem c21_w21_2_eq : block30_w21_out_val (.B, .D, .H) = 377198865936 := by decide
private theorem c21_w21_3_eq : block30_w21_out_val (.N, .N, .H) = 4466592189336 := by decide
private theorem c21_w21_4_eq : block30_w21_out_val (.N, .H, .N) = 4454969935488 := by decide
private theorem c21_w21_5_eq : block30_w21_out_val (.N, .H, .A) = 129707501184 := by decide
private theorem c21_w21_6_eq : block30_w21_out_val (.N, .V, .D) = 43235833728 := by decide
private theorem c21_w21_7_eq : block30_w21_out_val (.A, .N, .V) = 0 := by decide
private theorem c21_w21_8_eq : block30_w21_out_val (.A, .H, .A) = 0 := by decide
private theorem c21_w21_9_eq : block30_w21_out_val (.A, .V, .N) = 0 := by decide
private theorem c21_w21_10_eq : block30_w21_out_val (.A, .V, .D) = 0 := by decide
private theorem c21_w21_11_eq : block30_w21_out_val (.D, .N, .H) = 173394514464 := by decide
private theorem c21_w21_12_eq : block30_w21_out_val (.D, .H, .B) = 477113778624 := by decide
private theorem c21_w21_13_eq : block30_w21_out_val (.H, .B, .A) = 343038026016 := by decide
private theorem c21_w21_14_eq : block30_w21_out_val (.H, .A, .N) = 86471667456 := by decide
private theorem c21_w21_15_eq : block30_w21_out_val (.H, .A, .D) = 839214336 := by decide
private theorem c21_w21_16_eq : block30_w21_out_val (.H, .H, .V) = 20979849168 := by decide
private theorem c21_w21_17_eq : block30_w21_out_val (.V, .N, .N) = 4454969935488 := by decide
private theorem c21_w21_18_eq : block30_w21_out_val (.V, .N, .D) = 43235833728 := by decide
private theorem c21_w21_19_eq : block30_w21_out_val (.V, .D, .N) = 86471667456 := by decide
private theorem c21_w21_20_eq : block30_w21_out_val (.V, .D, .D) = 839214336 := by decide

theorem J30_w21_out_card : J30_w21_out.card = 842167111246522 := by
  classical
  rw [J30_w21_out, Finset.card_filter, J30_w21_def, J30_w21_raw_def]
  have hlt : ∀ w : Fin 30 → ZMod 7,
      (¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w) ↔ sig30Pi_w2b w < 2 := by
    intro w; dsimp only [sig30Pi_w2b]; split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w then 1 else 0) =
      if sig30Pi_w2b w < 2 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  rw [biUnion_c21_w21_out_sum C21List C21List_sep_ok]
  dsimp only [C21List, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [c21_w21_0_eq, c21_w21_1_eq, c21_w21_2_eq, c21_w21_3_eq, c21_w21_4_eq, c21_w21_5_eq,
      c21_w21_6_eq, c21_w21_7_eq, c21_w21_8_eq, c21_w21_9_eq, c21_w21_10_eq, c21_w21_11_eq,
      c21_w21_12_eq, c21_w21_13_eq, c21_w21_14_eq, c21_w21_15_eq, c21_w21_16_eq, c21_w21_17_eq,
      c21_w21_18_eq, c21_w21_19_eq, c21_w21_20_eq]
  rfl

theorem J30_w21_in_card : J30_w21_in.card = 1613790460919911 := by
  classical
  unfold J30_w21_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_w21_out]; exact Finset.filter_subset _ _),
      J30_w21_card, J30_w21_out_card]

/-! ### Section 3: `R35_B_w21`, `sb45_2_w21`, `sb45_3_w21`, `R70_B_w21`, `R60_B_w21`, `R165_w21`, `m330Card_w21`, and Main Bound -/

open Classical in
@[irreducible] noncomputable def inp30_JJ_JJ_w21 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JJ_JJ_w2b
    sb30_JJ_JJ_w2b_OHV_eq.1 sb30_JJ_JJ_w2b_OHV_eq.2.1 sb30_JJ_JJ_w2b_OHV_eq.2.2
    J30_w21_out J30_w21_in J30_w21_out J30_w21_in
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN

theorem inp30_JJ_JJ_w21_fields :
    inp30_JJ_JJ_w21.J0_N = sb30_JJ_JJ_w2b.P .N ∧ inp30_JJ_JJ_w21.J0_A = sb30_JJ_JJ_w2b.P .A ∧
    inp30_JJ_JJ_w21.J0_D = sb30_JJ_JJ_w2b.P .D ∧ inp30_JJ_JJ_w21.JH_out = J30_w21_out ∧
    inp30_JJ_JJ_w21.JH_in = J30_w21_in ∧ inp30_JJ_JJ_w21.JV_out = J30_w21_out ∧
    inp30_JJ_JJ_w21.JV_in = J30_w21_in := by
  unfold inp30_JJ_JJ_w21; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B_w21 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w21
theorem R35_B_w21_def : R35_B_w21 = R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w21 := by unfold R35_B_w21; rfl
theorem R35_B_w21_w :
    R35_B_w21.w .B = 834016390090402087 ∧ R35_B_w21.w .N = 497328017010637002 ∧
    R35_B_w21.w .A = 220203955684192681 ∧ R35_B_w21.w .D = 180121043420093676 ∧
    R35_B_w21.w .O = 68549189274005032 ∧ R35_B_w21.w .H = 68549189274005032 ∧ R35_B_w21.w .V = 68549189274005032 := by
  have hw := w_hetGao R30L_w2b baseR5.sigma inp30_JJ_JJ_w21
  have h30 := R30L_w2b_w; have h5 := baseR5_w; have hsb := sb30_JJ_JJ_w2b_w
  have h5s : baseR5.sigma.w .B = 359 ∧ baseR5.sigma.w .N = 322 ∧ baseR5.sigma.w .A = 26 ∧
      baseR5.sigma.w .D = 19 ∧ baseR5.sigma.w .O = 8 ∧ baseR5.sigma.w .H = 8 ∧ baseR5.sigma.w .V = 8 :=
    ⟨h5.1, h5.2.1, h5.2.2.2.1, h5.2.2.1, h5.2.2.2.2.1, h5.2.2.2.2.2.2, h5.2.2.2.2.2.1⟩
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JJ_JJ_w21_fields
  have cN : inp30_JJ_JJ_w21.J0_N.card = 1426802785728396 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JJ_JJ_w21.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JJ_JJ_w21.J0_D.card = 429076060360795 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JJ_JJ_w21.JH_out.card = 842167111246522 := by rw [fHo]; exact J30_w21_out_card
  have cHi : inp30_JJ_JJ_w21.JH_in.card = 1613790460919911 := by rw [fHi]; exact J30_w21_in_card
  have cVo : inp30_JJ_JJ_w21.JV_out.card = 842167111246522 := by rw [fVo]; exact J30_w21_out_card
  have cVi : inp30_JJ_JJ_w21.JV_in.card = 1613790460919911 := by rw [fVi]; exact J30_w21_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h5s.1, h5s.2.1, h5s.2.2.1, h5s.2.2.2.1, h5s.2.2.2.2.1, h5s.2.2.2.2.2.1, h5s.2.2.2.2.2.2] at hw
  norm_num at hw; rw [R35_B_w21_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JX15_w21 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JX15_w2b
    sb30_JX_JX15_w2b_OHV_eq.1 sb30_JX_JX15_w2b_OHV_eq.2.1 sb30_JX_JX15_w2b_OHV_eq.2.2
    J30_w21_out J30_w21_in J30_w21_out J30_w21_in
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN

theorem inp30_JX_JX15_w21_fields :
    inp30_JX_JX15_w21.J0_N = sb30_JX_JX15_w2b.P .N ∧ inp30_JX_JX15_w21.J0_A = sb30_JX_JX15_w2b.P .A ∧
    inp30_JX_JX15_w21.J0_D = sb30_JX_JX15_w2b.P .D ∧ inp30_JX_JX15_w21.JH_out = J30_w21_out ∧
    inp30_JX_JX15_w21.JH_in = J30_w21_in ∧ inp30_JX_JX15_w21.JV_out = J30_w21_out ∧
    inp30_JX_JX15_w21.JV_in = J30_w21_in := by
  unfold inp30_JX_JX15_w21; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2_w21 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w21
theorem sb45_2_w21_def : sb45_2_w21 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w21 := by unfold sb45_2_w21; rfl
theorem sb45_2_w21_OHV_eq :
    sb45_2_w21.P .O = R45L_w2b.P .O ∧ sb45_2_w21.P .H = R45L_w2b.P .H ∧ sb45_2_w21.P .V = R45L_w2b.P .V := by
  rw [sb45_2_w21_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_2_w21_w :
    sb45_2_w21.w .B = 112077037888678605433895 ∧ sb45_2_w21.w .N = 62558327358482475016532 ∧
    sb45_2_w21.w .A = 33982644035851548030994 ∧ sb45_2_w21.w .D = 24444725385483268082985 ∧
    sb45_2_w21.w .O = 9870259844607552716232 ∧ sb45_2_w21.w .H = 9870259844607552716232 ∧ sb45_2_w21.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JX15_w21
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JX15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JX15_w21_fields
  have cN : inp30_JX_JX15_w21.J0_N.card = 1434964314265295 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JX15_w21.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JX15_w21.J0_D.card = 420499609556832 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JX15_w21.JH_out.card = 842167111246522 := by rw [fHo]; exact J30_w21_out_card
  have cHi : inp30_JX_JX15_w21.JH_in.card = 1613790460919911 := by rw [fHi]; exact J30_w21_in_card
  have cVo : inp30_JX_JX15_w21.JV_out.card = 842167111246522 := by rw [fVo]; exact J30_w21_out_card
  have cVi : inp30_JX_JX15_w21.JV_in.card = 1613790460919911 := by rw [fVi]; exact J30_w21_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_2_w21_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JJ15_w21 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JJ15_w2b
    sb30_JX_JJ15_w2b_OHV_eq.1 sb30_JX_JJ15_w2b_OHV_eq.2.1 sb30_JX_JJ15_w2b_OHV_eq.2.2
    J30_w21_out J30_w21_in J30_w21_out J30_w21_in
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN
    J30_w21_out_indep J30_w21_in_indep J30_w21_out_sep_in J30_w21_out_sep_R30LN

theorem inp30_JX_JJ15_w21_fields :
    inp30_JX_JJ15_w21.J0_N = sb30_JX_JJ15_w2b.P .N ∧ inp30_JX_JJ15_w21.J0_A = sb30_JX_JJ15_w2b.P .A ∧
    inp30_JX_JJ15_w21.J0_D = sb30_JX_JJ15_w2b.P .D ∧ inp30_JX_JJ15_w21.JH_out = J30_w21_out ∧
    inp30_JX_JJ15_w21.JH_in = J30_w21_in ∧ inp30_JX_JJ15_w21.JV_out = J30_w21_out ∧
    inp30_JX_JJ15_w21.JV_in = J30_w21_in := by
  unfold inp30_JX_JJ15_w21; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3_w21 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w21
theorem sb45_3_w21_def : sb45_3_w21 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w21 := by unfold sb45_3_w21; rfl
theorem sb45_3_w21_OHV_eq :
    sb45_3_w21.P .O = R45L_w2b.P .O ∧ sb45_3_w21.P .H = R45L_w2b.P .H ∧ sb45_3_w21.P .V = R45L_w2b.P .V := by
  rw [sb45_3_w21_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_3_w21_w :
    sb45_3_w21.w .B = 112077037888678605433895 ∧ sb45_3_w21.w .N = 62305527347282544792866 ∧
    sb45_3_w21.w .A = 33982644035851548030994 ∧ sb45_3_w21.w .D = 24710658093890783004459 ∧
    sb45_3_w21.w .O = 9870259844607552716232 ∧ sb45_3_w21.w .H = 9870259844607552716232 ∧ sb45_3_w21.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JJ15_w21
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JJ15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JJ15_w21_fields
  have cN : inp30_JX_JJ15_w21.J0_N.card = 1427803572351284 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JJ15_w21.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JJ15_w21.J0_D.card = 428032344553011 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JJ15_w21.JH_out.card = 842167111246522 := by rw [fHo]; exact J30_w21_out_card
  have cHi : inp30_JX_JJ15_w21.JH_in.card = 1613790460919911 := by rw [fHi]; exact J30_w21_in_card
  have cVo : inp30_JX_JJ15_w21.JV_out.card = 842167111246522 := by rw [fVo]; exact J30_w21_out_card
  have cVi : inp30_JX_JJ15_w21.JV_in.card = 1613790460919911 := by rw [fVi]; exact J30_w21_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_3_w21_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp45_2_w21 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w21
    sb45_2_w21_OHV_eq.1 sb45_2_w21_OHV_eq.2.1 sb45_2_w21_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_2_w21_fields :
    inp45_2_w21.J0_N = sb45_2_w21.P .N ∧ inp45_2_w21.J0_A = sb45_2_w21.P .A ∧
    inp45_2_w21.J0_D = sb45_2_w21.P .D ∧ inp45_2_w21.JH_out = J45_w18_out ∧
    inp45_2_w21.JH_in = J45_w18_in ∧ inp45_2_w21.JV_out = J45_w18_out ∧
    inp45_2_w21.JV_in = J45_w18_in := by
  unfold inp45_2_w21; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_w21 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).sigma
theorem R70_B_w21_def : R70_B_w21 = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).sigma := by unfold R70_B_w21; rfl
theorem R70_B_w21_w :
    R70_B_w21.w .B = 748903653516972476587500512449819553 ∧
    R70_B_w21.w .N = 370569140854346043348169717607115384 ∧
    R70_B_w21.w .A = 183750548658236637553054615997977671 ∧
    R70_B_w21.w .D = 253962548535551678600205715995106178 ∧
    R70_B_w21.w .O = 69624394143816646322149712093531648 ∧
    R70_B_w21.w .H = 69624394143816646322149712093531648 ∧
    R70_B_w21.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .N = 370569140854346043348169717607115384 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .A = 253962548535551678600205715995106178 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .D = 183750548658236637553054615997977671 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w21).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_w21
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w21_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_w21_fields
    have cN : inp45_2_w21.J0_N.card = 62558327358482475016532 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_w21.J0_A.card = 33982644035851548030994 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_w21.J0_D.card = 24444725385483268082985 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_w21.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_2_w21.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_2_w21.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_2_w21.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R70_B_w21_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp45_3_w21 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w21
    sb45_3_w21_OHV_eq.1 sb45_3_w21_OHV_eq.2.1 sb45_3_w21_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_3_w21_fields :
    inp45_3_w21.J0_N = sb45_3_w21.P .N ∧ inp45_3_w21.J0_A = sb45_3_w21.P .A ∧
    inp45_3_w21.J0_D = sb45_3_w21.P .D ∧ inp45_3_w21.JH_out = J45_w18_out ∧
    inp45_3_w21.JH_in = J45_w18_in ∧ inp45_3_w21.JV_out = J45_w18_out ∧
    inp45_3_w21.JV_in = J45_w18_in := by
  unfold inp45_3_w21; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_w21 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).sigma
theorem R60_B_w21_def : R60_B_w21 = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).sigma := by unfold R60_B_w21; rfl
theorem R60_B_w21_w :
    R60_B_w21.w .B = 5545626971717559029474668820641 ∧
    R60_B_w21.w .N = 2828405418189362442682230694868 ∧
    R60_B_w21.w .A = 1334620048161628374010505536131 ∧
    R60_B_w21.w .D = 1832250505481346305038030513738 ∧
    R60_B_w21.w .O = 511373705164411514168625235872 ∧
    R60_B_w21.w .H = 511373705164411514168625235872 ∧
    R60_B_w21.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .N = 2828405418189362442682230694868 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .A = 1832250505481346305038030513738 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .D = 1334620048161628374010505536131 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w21).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_w21
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w21_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_w21_fields
    have cN : inp45_3_w21.J0_N.card = 62305527347282544792866 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_w21.J0_A.card = 33982644035851548030994 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_w21.J0_D.card = 24710658093890783004459 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_w21.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_3_w21.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_3_w21.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_3_w21.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R60_B_w21_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_w21 {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_w21 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_w21 : (∑ i : Fin 3, e165_w21 i) = 165 := by decide

@[irreducible] noncomputable def R3_165_w21 : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w21 i))
  | ⟨0, _⟩ => R35_B_w21
  | ⟨1, _⟩ => R70_B_w21
  | ⟨2, _⟩ => R60_B_w21

@[irreducible] noncomputable def R165_w21 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w21 R3_165_w21 BPZTables.S3b).mapIso (strongPowPiCast_w21 sum_e165_w21)

theorem R165_w21_def :
    R165_w21 = (Realisation.multiSubst e165_w21 R3_165_w21 BPZTables.S3b).mapIso (strongPowPiCast_w21 sum_e165_w21) := by
  unfold R165_w21; rfl

theorem R165_w21_w :
    R165_w21.w .B = 4253934057795256199267028827406095301761697046887008601841475753636499512994553244015 ∧
    R165_w21.w .N = 889297616515450539484511600046124919754019213947077492751834062047221750351354935552 ∧
    R165_w21.w .A = 1711243348878238172634830666867058140190746793010477901118696628021580164038336149855 ∧
    R165_w21.w .D = 1821388626061654331733697267810310522766656769341929026060153563745740666062105557984 ∧
    R165_w21.w .O = 0 ∧
    R165_w21.w .H = 266468533531512469288344818726265952200135140542417882623021214837139112949594502400 ∧
    R165_w21.w .V = 266468533531512469288344818726265952200135140542417882623021214837139112949594502400 := by
  have hw35 := R35_B_w21_w; have hw70 := R70_B_w21_w; have hw60 := R60_B_w21_w
  have h0 : R3_165_w21 0 = R35_B_w21 := by unfold R3_165_w21; rfl
  have h1 : R3_165_w21 1 = R70_B_w21 := by unfold R3_165_w21; rfl
  have h2 : R3_165_w21 2 = R60_B_w21 := by unfold R3_165_w21; rfl
  have h35_fn : ∀ l, (R3_165_w21 0).w l = match l with
      | .B => 834016390090402087 | .N => 497328017010637002 | .A => 220203955684192681
      | .D => 180121043420093676 | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun l => by
    rw [h0]; cases l
    · exact hw35.1
    · exact hw35.2.1
    · exact hw35.2.2.1
    · exact hw35.2.2.2.1
    · exact hw35.2.2.2.2.1
    · exact hw35.2.2.2.2.2.1
    · exact hw35.2.2.2.2.2.2
  have h70_fn : ∀ l, (R3_165_w21 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370569140854346043348169717607115384 | .A => 183750548658236637553054615997977671
      | .D => 253962548535551678600205715995106178 | .O => 69624394143816646322149712093531648 | .H => 69624394143816646322149712093531648
      | .V => 69624394143816646322149712093531648 := fun l => by
    rw [h1]; cases l
    · exact hw70.1
    · exact hw70.2.1
    · exact hw70.2.2.1
    · exact hw70.2.2.2.1
    · exact hw70.2.2.2.2.1
    · exact hw70.2.2.2.2.2.1
    · exact hw70.2.2.2.2.2.2
  have h60_fn : ∀ l, (R3_165_w21 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828405418189362442682230694868 | .A => 1334620048161628374010505536131
      | .D => 1832250505481346305038030513738 | .O => 511373705164411514168625235872 | .H => 511373705164411514168625235872
      | .V => 511373705164411514168625235872 := fun l => by
    rw [h2]; cases l
    · exact hw60.1
    · exact hw60.2.1
    · exact hw60.2.2.1
    · exact hw60.2.2.2.1
    · exact hw60.2.2.2.2.1
    · exact hw60.2.2.2.2.2.1
    · exact hw60.2.2.2.2.2.2
  have hprod : ∀ a : Letter, R165_w21.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w21 0).w (x 0) * (R3_165_w21 1).w (x 1) * (R3_165_w21 2).w (x 2)).sum := by
    intro a
    rw [R165_w21_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w21 R3_165_w21 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w21 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w21 : (∑ i : Fin 2, e330_w21 i) = 330 := by decide

def m330Card_w21 : ℕ :=
  20452565155299824733999027721394924533353976046360672731397954993385545178332559776812770000263120372150546933473436626363020142698987280057987912715581415658493920597025

theorem m330Card_w21_le_pi : m330Card_w21 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w21 (fun _ => R165_w21) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w21.w (x i)).sum = m330Card_w21 := by
    have hr := R165_w21_w
    have hr_fn : ∀ l, R165_w21.w l = match l with
        | .B => 4253934057795256199267028827406095301761697046887008601841475753636499512994553244015
        | .N => 889297616515450539484511600046124919754019213947077492751834062047221750351354935552
        | .A => 1711243348878238172634830666867058140190746793010477901118696628021580164038336149855
        | .D => 1821388626061654331733697267810310522766656769341929026060153563745740666062105557984
        | .O => 0
        | .H => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
        | .V => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
        := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w21.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4253934057795256199267028827406095301761697046887008601841475753636499512994553244015
          | .N => 889297616515450539484511600046124919754019213947077492751834062047221750351354935552
          | .A => 1711243348878238172634830666867058140190746793010477901118696628021580164038336149855
          | .D => 1821388626061654331733697267810310522766656769341929026060153563745740666062105557984
          | .O => 0
          | .H => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
          | .V => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
          ) * (match x 1 with
          | .B => 4253934057795256199267028827406095301761697046887008601841475753636499512994553244015
          | .N => 889297616515450539484511600046124919754019213947077492751834062047221750351354935552
          | .A => 1711243348878238172634830666867058140190746793010477901118696628021580164038336149855
          | .D => 1821388626061654331733697267810310522766656769341929026060153563745740666062105557984
          | .O => 0
          | .H => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
          | .V => 266468533531512469288344818726265952200135140542417882623021214837139112949594502400
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w21]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w21 sum_e330_w21)))

theorem c7_lower_w21_card :
    m330Card_w21 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w21_le_pi

def c7_lower_num_w21 : ℕ := 3258838752429883
def c7_lower_den_w21 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w21_pow_le :
    c7_lower_num_w21 ^ 330 ≤ c7_lower_den_w21 ^ 330 * m330Card_w21 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w21 :
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w21 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w21_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w21_pow_le

theorem c7_lower_w21_gt_w20 :
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) := by
  norm_num [c7_lower_num_w20, c7_lower_den_w20, c7_lower_num_w21, c7_lower_den_w21]

set_option exponentiation.threshold 4096 in
theorem c7_lower_w21_sharp :
    c7_lower_den_w21 ^ 330 * m330Card_w21 < (c7_lower_num_w21 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
