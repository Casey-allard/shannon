/-
  Pure-kernel Lean 4 certification of the Wave 23 (`d = 330`) asymptotic lower bound upgrading BOTH
  `J₃₀` (`C₂₁(R10A, R10A, R10A.sigma)` under `((T₄,T₄,T₄), (swap₁₀(T₅,T₅), T₅))`, lifting
  `J₃₀_out` by `+2,303,808,416` to `842,169,415,054,938`) AND `J₄₅`
  (`C₂₁(R15_JJ_w2b, R15_JJ_w2b.sigma, R15_JJ_w2b.sigma)` under `(T15_444, T15_5532_swap, T15_5532_swap)`,
  lifting `J₄₅_out` by `+283,624,524,497,426` to `44,539,736,433,323,312,868,774`),
  with `ZERO` new 5D/10D/15D trie tables:
    `3258838754551849 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.Wave22Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Section 1: `crossBlock30_w23_iso`, `J30_w23`, and Exact `J30_w23_out_card` -/

def crossBlock30_w23_iso :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10) ≃g strongPowPi C7 30 :=
  RelIso.trans
    (prodCongr (prodCongr T10_T4_pi_iso T10_swap_T5_pi_iso)
      (RelIso.trans (strongProdIsoAdd C7 5 5).symm (prodCongr T4_pi_iso T5_pi_iso)))
    (RelIso.trans shuffle30_iso
      (RelIso.trans (prodCongr (strongProdIsoAdd C7 10 5) (strongProdIsoAdd C7 10 5))
        (strongProdIsoAdd C7 15 15)))

private theorem map_crossBlock30_w23_rect
    (A10 B10 : Finset (Fin 10 → ZMod 7)) (C5 D5 : Finset (Fin 5 → ZMod 7)) :
    ((A10 ×ˢ B10) ×ˢ prodSet C5 D5).map crossBlock30_w23_iso.toEquiv.toEmbedding =
      prodSet
        (prodSet (A10.map T10_T4_pi_iso.toRelEmbedding.toEmbedding)
                 (C5.map T4_pi_iso.toEquiv.toEmbedding))
        (prodSet (B10.map T10_swap_T5_pi_iso.toRelEmbedding.toEmbedding)
                 (D5.map T5_pi_iso.toEquiv.toEmbedding)) := by
  ext w
  simp only [prodSet_def, Finset.mem_map, Finset.mem_product, Equiv.toEmbedding_apply,
    RelIso.coe_fn_toEquiv]
  constructor
  · rintro ⟨⟨⟨a, b⟩, y⟩, ⟨⟨ha, hb⟩, ⟨⟨c, d⟩, ⟨hc, hd⟩, rfl⟩⟩, rfl⟩
    refine ⟨((strongProdIsoAdd C7 10 5) (T10_T4_pi_iso a, T4_pi_iso c),
             (strongProdIsoAdd C7 10 5) (T10_swap_T5_pi_iso b, T5_pi_iso d)),
      ⟨⟨(T10_T4_pi_iso a, T4_pi_iso c), ⟨⟨a, ha, rfl⟩, ⟨c, hc, rfl⟩⟩, rfl⟩,
       ⟨(T10_swap_T5_pi_iso b, T5_pi_iso d), ⟨⟨b, hb, rfl⟩, ⟨d, hd, rfl⟩⟩, rfl⟩⟩, ?_⟩
    dsimp only [crossBlock30_w23_iso, prodCongr, shuffle30_iso]
    simp only [RelIso.trans_apply, RelIso.coe_fn_mk]
    rfl
  · rintro ⟨⟨xL, xR⟩, ⟨⟨⟨a', c'⟩, ⟨⟨a, ha, rfl⟩, ⟨c, hc, rfl⟩⟩, rfl⟩,
                        ⟨⟨b', d'⟩, ⟨⟨b, hb, rfl⟩, ⟨d, hd, rfl⟩⟩, rfl⟩⟩, rfl⟩
    refine ⟨((a, b), (strongProdIsoAdd C7 5 5) (c, d)),
      ⟨⟨ha, hb⟩, ⟨(c, d), ⟨hc, hd⟩, rfl⟩⟩, ?_⟩
    dsimp only [crossBlock30_w23_iso, prodCongr, shuffle30_iso]
    simp only [RelIso.trans_apply, RelIso.coe_fn_mk]
    rfl

def block30_c21_w23 (w : Letter × Letter × Letter) :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  (R10A.P w.1 ×ˢ R10A.P w.2.1) ×ˢ R10A.sigma.P w.2.2

theorem block30_c21_w23_indep (w : Letter × Letter × Letter) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (block30_c21_w23 w : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [block30_c21_w23]
  exact isIndepSet_strongProd
    (isIndepSet_strongProd (R10A.hindep w.1) (R10A.hindep w.2.1))
    (R10A.sigma.hindep w.2.2)

theorem block30_c21_w23_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
      (block30_c21_w23 u) (block30_c21_w23 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · refine sep_prod_left ?_
    rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact sep_prod_left (R10A.hsep u.1 v.1 h1)
    · exact sep_prod_right (R10A.hsep u.2.1 v.2.1 h2)
  · exact sep_prod_right (R10A.sigma.hsep u.2.2 v.2.2 h3)

theorem block30_c21_w23_card (w : Letter × Letter × Letter) :
    (block30_c21_w23 w).card = R10A.w w.1 * R10A.w w.2.1 * R10A.sigma.w w.2.2 := by
  rw [block30_c21_w23, Finset.card_product, Finset.card_product]
  rfl

private theorem biUnion_c21_w23_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      ((l.toFinset.biUnion block30_c21_w23) :
        Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block30_c21_w23_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block30_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_w23_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block30_c21_w23).card =
      (l.map fun w => R10A.w w.1 * R10A.w w.2.1 * R10A.sigma.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w23 u) (rest.toFinset.biUnion block30_c21_w23) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block30_c21_w23_card, ih hs.2, List.map_cons, List.sum_cons]

@[irreducible] def J30_w23_raw :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  C21List.toFinset.biUnion block30_c21_w23

theorem J30_w23_raw_def : J30_w23_raw = C21List.toFinset.biUnion block30_c21_w23 := by
  unfold J30_w23_raw; rfl

theorem J30_w23_raw_indep :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (J30_w23_raw : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [J30_w23_raw_def]; exact biUnion_c21_w23_indep C21List C21List_sep_ok

theorem J30_w23_raw_card : J30_w23_raw.card = 2455957572166433 := by
  rw [J30_w23_raw_def, biUnion_c21_w23_card C21List C21List_sep_ok]
  have h10a := R10A_w
  have h10a_fn : ∀ l, R10A.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 16744 | .D => 12236
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10a.1, h10a.2.1, h10a.2.2.1, h10a.2.2.2.1, h10a.2.2.2.2.1, h10a.2.2.2.2.2.1, h10a.2.2.2.2.2.2]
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
  simp only [C21List, h10a_fn, h10as_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J30_w23 : Finset (Fin 30 → ZMod 7) :=
  J30_w23_raw.map crossBlock30_w23_iso.toEquiv.toEmbedding

theorem J30_w23_def : J30_w23 = J30_w23_raw.map crossBlock30_w23_iso.toEquiv.toEmbedding := by
  unfold J30_w23; rfl

theorem J30_w23_indep : (strongPowPi C7 30).IsIndepSet (J30_w23 : Set (Fin 30 → ZMod 7)) := by
  rw [J30_w23_def]; exact isIndepSet_map_iso crossBlock30_w23_iso J30_w23_raw_indep

theorem J30_w23_card : J30_w23.card = 2455957572166433 := by
  rw [J30_w23_def, Finset.card_map, J30_w23_raw_card]

open Classical in
noncomputable def J30_w23_out : Finset (Fin 30 → ZMod 7) :=
  J30_w23.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J30_w23_in : Finset (Fin 30 → ZMod 7) :=
  J30_w23 \ J30_w23_out

open Classical in
theorem J30_w23_out_indep : (strongPowPi C7 30).IsIndepSet (J30_w23_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_w23_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_w23_in_indep : (strongPowPi C7 30).IsIndepSet (J30_w23_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w23_in
  exact isIndepSet_subset J30_w23_indep Finset.sdiff_subset

open Classical in
theorem J30_w23_out_sep_in : Sep (strongPowPi C7 30) J30_w23_out J30_w23_in := by
  unfold J30_w23_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_w23_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_w23_out_sep_R30LN : Sep (strongPowPi C7 30) J30_w23_out (R30L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private def d16_t4_R10A_w23 : Letter → Vec16
  | .B => d16_w2b_t4_R10A_B_val
  | .O => d16_w2b_t4_R10A_O_val
  | .H => d16_w2b_t4_R10A_H_val
  | .V => d16_w2b_t4_R10A_V_val
  | .N => d16_w2b_t4_R10A_N_val
  | .A => d16_w2b_t4_R10A_A_val
  | .D => d16_w2b_t4_R10A_D_val

private theorem sum_T10A_T4_w2b_P_w23 (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P l), g (sig10Pi_w2b z) =
      vec16Eval (d16_t4_R10A_w23 l) g := by
  cases l
  · exact sum_T10A_T4_w2b_P_B g
  · exact sum_T10A_T4_w2b_P_N g
  · exact sum_T10A_T4_w2b_P_A g
  · exact sum_T10A_T4_w2b_P_D g
  · exact sum_T10A_T4_w2b_P_O g
  · exact sum_T10A_T4_w2b_P_H g
  · exact sum_T10A_T4_w2b_P_V g

private def d16_t5_R10A_swap_w23 : Letter → Vec16
  | .B => d16_w2b_R10A_B_swap_val
  | .O => d16_w2b_TS_val
  | .H => d16_w2b_R10A_H_val
  | .V => d16_w2b_R10A_V_val
  | .N => d16_w2b_TX0_val
  | .A => d16_w2b_R10A_A_val
  | .D => d16_w2b_R10A_D_val

private theorem sum_T10A_swap_w2b_P_w23 (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_swap_T5_pi_iso.toRelEmbedding.toEmbedding (R10A.P l), g (sig10Pi_w2b z) =
      vec16Eval (d16_t5_R10A_swap_w23 l) g := by
  cases l
  · exact sum_T10A_swap_w2b_P_B g
  · exact sum_T10A_swap_w2b_P_N g
  · exact sum_T10A_swap_w2b_P_A g
  · exact sum_T10A_swap_w2b_P_D g
  · exact sum_T10A_swap_w2b_P_O g
  · exact sum_T10A_swap_w2b_P_H g
  · exact sum_T10A_swap_w2b_P_V g

private theorem d5_T4_B5_hi_w23 : d5_T4_B5_val.v8 = 0 ∧ d5_T4_B5_val.v9 = 0 ∧ d5_T4_B5_val.v10 = 0 ∧ d5_T4_B5_val.v11 = 0 ∧
    d5_T4_B5_val.v12 = 0 ∧ d5_T4_B5_val.v13 = 0 ∧ d5_T4_B5_val.v14 = 0 ∧ d5_T4_B5_val.v15 = 0 := by decide
private theorem d5_T4_S5_hi_w23 : d5_T4_S5_val.v8 = 0 ∧ d5_T4_S5_val.v9 = 0 ∧ d5_T4_S5_val.v10 = 0 ∧ d5_T4_S5_val.v11 = 0 ∧
    d5_T4_S5_val.v12 = 0 ∧ d5_T4_S5_val.v13 = 0 ∧ d5_T4_S5_val.v14 = 0 ∧ d5_T4_S5_val.v15 = 0 := by decide
private theorem d5_T4_PH5_hi_w23 : d5_T4_PH5_val.v8 = 0 ∧ d5_T4_PH5_val.v9 = 0 ∧ d5_T4_PH5_val.v10 = 0 ∧ d5_T4_PH5_val.v11 = 0 ∧
    d5_T4_PH5_val.v12 = 0 ∧ d5_T4_PH5_val.v13 = 0 ∧ d5_T4_PH5_val.v14 = 0 ∧ d5_T4_PH5_val.v15 = 0 := by decide
private theorem d5_T4_PV5_hi_w23 : d5_T4_PV5_val.v8 = 0 ∧ d5_T4_PV5_val.v9 = 0 ∧ d5_T4_PV5_val.v10 = 0 ∧ d5_T4_PV5_val.v11 = 0 ∧
    d5_T4_PV5_val.v12 = 0 ∧ d5_T4_PV5_val.v13 = 0 ∧ d5_T4_PV5_val.v14 = 0 ∧ d5_T4_PV5_val.v15 = 0 := by decide
private theorem d5_T4_X05_hi_w23 : d5_T4_X05_val.v8 = 0 ∧ d5_T4_X05_val.v9 = 0 ∧ d5_T4_X05_val.v10 = 0 ∧ d5_T4_X05_val.v11 = 0 ∧
    d5_T4_X05_val.v12 = 0 ∧ d5_T4_X05_val.v13 = 0 ∧ d5_T4_X05_val.v14 = 0 ∧ d5_T4_X05_val.v15 = 0 := by decide
private theorem d5_T4_XH5_hi_w23 : d5_T4_XH5_val.v8 = 0 ∧ d5_T4_XH5_val.v9 = 0 ∧ d5_T4_XH5_val.v10 = 0 ∧ d5_T4_XH5_val.v11 = 0 ∧
    d5_T4_XH5_val.v12 = 0 ∧ d5_T4_XH5_val.v13 = 0 ∧ d5_T4_XH5_val.v14 = 0 ∧ d5_T4_XH5_val.v15 = 0 := by decide
private theorem d5_T4_XV5_hi_w23 : d5_T4_XV5_val.v8 = 0 ∧ d5_T4_XV5_val.v9 = 0 ∧ d5_T4_XV5_val.v10 = 0 ∧ d5_T4_XV5_val.v11 = 0 ∧
    d5_T4_XV5_val.v12 = 0 ∧ d5_T4_XV5_val.v13 = 0 ∧ d5_T4_XV5_val.v14 = 0 ∧ d5_T4_XV5_val.v15 = 0 := by decide
private theorem d5_T4_X15_hi_w23 : d5_T4_X15_val.v8 = 0 ∧ d5_T4_X15_val.v9 = 0 ∧ d5_T4_X15_val.v10 = 0 ∧ d5_T4_X15_val.v11 = 0 ∧
    d5_T4_X15_val.v12 = 0 ∧ d5_T4_X15_val.v13 = 0 ∧ d5_T4_X15_val.v14 = 0 ∧ d5_T4_X15_val.v15 = 0 := by decide

private theorem d5_TB5_hi_w23 : d5_TB5_val.v8 = 0 ∧ d5_TB5_val.v9 = 0 ∧ d5_TB5_val.v10 = 0 ∧ d5_TB5_val.v11 = 0 ∧
    d5_TB5_val.v12 = 0 ∧ d5_TB5_val.v13 = 0 ∧ d5_TB5_val.v14 = 0 ∧ d5_TB5_val.v15 = 0 := by decide
private theorem d5_TS5_hi_w23 : d5_TS5_val.v8 = 0 ∧ d5_TS5_val.v9 = 0 ∧ d5_TS5_val.v10 = 0 ∧ d5_TS5_val.v11 = 0 ∧
    d5_TS5_val.v12 = 0 ∧ d5_TS5_val.v13 = 0 ∧ d5_TS5_val.v14 = 0 ∧ d5_TS5_val.v15 = 0 := by decide
private theorem d5_TPH5_hi_w23 : d5_TPH5_val.v8 = 0 ∧ d5_TPH5_val.v9 = 0 ∧ d5_TPH5_val.v10 = 0 ∧ d5_TPH5_val.v11 = 0 ∧
    d5_TPH5_val.v12 = 0 ∧ d5_TPH5_val.v13 = 0 ∧ d5_TPH5_val.v14 = 0 ∧ d5_TPH5_val.v15 = 0 := by decide
private theorem d5_TPV5_hi_w23 : d5_TPV5_val.v8 = 0 ∧ d5_TPV5_val.v9 = 0 ∧ d5_TPV5_val.v10 = 0 ∧ d5_TPV5_val.v11 = 0 ∧
    d5_TPV5_val.v12 = 0 ∧ d5_TPV5_val.v13 = 0 ∧ d5_TPV5_val.v14 = 0 ∧ d5_TPV5_val.v15 = 0 := by decide
private theorem d5_TX05_hi_w23 : d5_TX05_val.v8 = 0 ∧ d5_TX05_val.v9 = 0 ∧ d5_TX05_val.v10 = 0 ∧ d5_TX05_val.v11 = 0 ∧
    d5_TX05_val.v12 = 0 ∧ d5_TX05_val.v13 = 0 ∧ d5_TX05_val.v14 = 0 ∧ d5_TX05_val.v15 = 0 := by decide
private theorem d5_TXH5_hi_w23 : d5_TXH5_val.v8 = 0 ∧ d5_TXH5_val.v9 = 0 ∧ d5_TXH5_val.v10 = 0 ∧ d5_TXH5_val.v11 = 0 ∧
    d5_TXH5_val.v12 = 0 ∧ d5_TXH5_val.v13 = 0 ∧ d5_TXH5_val.v14 = 0 ∧ d5_TXH5_val.v15 = 0 := by decide
private theorem d5_TXV5_hi_w23 : d5_TXV5_val.v8 = 0 ∧ d5_TXV5_val.v9 = 0 ∧ d5_TXV5_val.v10 = 0 ∧ d5_TXV5_val.v11 = 0 ∧
    d5_TXV5_val.v12 = 0 ∧ d5_TXV5_val.v13 = 0 ∧ d5_TXV5_val.v14 = 0 ∧ d5_TXV5_val.v15 = 0 := by decide
private theorem d5_TX15_hi_w23 : d5_TX15_val.v8 = 0 ∧ d5_TX15_val.v9 = 0 ∧ d5_TX15_val.v10 = 0 ∧ d5_TX15_val.v11 = 0 ∧
    d5_TX15_val.v12 = 0 ∧ d5_TX15_val.v13 = 0 ∧ d5_TX15_val.v14 = 0 ∧ d5_TX15_val.v15 = 0 := by decide

private theorem sum_rect30_w23_out (a b : Letter)
    {tC tC4 tD tD5 : Trie7 5} {dC dD : Vec16}
    (hC_map : trieAll (fun w => tC4.memBool (T4_fn w)) tC = true) (hC_card : tC4.card = tC.card)
    (hdC : dist5_3List tC4 = dC)
    (hC0 : dC.v8 = 0 ∧ dC.v9 = 0 ∧ dC.v10 = 0 ∧ dC.v11 = 0 ∧ dC.v12 = 0 ∧ dC.v13 = 0 ∧ dC.v14 = 0 ∧ dC.v15 = 0)
    (hD_map : trieAll (fun w => tD5.memBool (T5_fn w)) tD = true) (hD_card : tD5.card = tD.card)
    (hdD : dist5_3List tD5 = dD)
    (hD0 : dD.v8 = 0 ∧ dD.v9 = 0 ∧ dD.v10 = 0 ∧ dD.v11 = 0 ∧ dD.v12 = 0 ∧ dD.v13 = 0 ∧ dD.v14 = 0 ∧ dD.v15 = 0) :
    ∑ w ∈ ((R10A.P a ×ˢ R10A.P b) ×ˢ prodSet (piSet5 tC) (piSet5 tD)).map
        crossBlock30_w23_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b w < 2 then 1 else 0) =
      vec16Eval (J10ppData.conv4 (lift15 (d16_t4_R10A_w23 a) dC) (lift15 (d16_t5_R10A_swap_w23 b) dD))
        (fun s => if s < 2 then 1 else 0) := by
  rw [map_crossBlock30_w23_rect, piSet5_map_T4 hC_map hC_card, piSet5_map_T5 hD_map hD_card]
  exact eval_conv4_prod_w2b
    (eval_lift15_prod_w2b (sum_T10A_T4_w2b_P_w23 a) hdC hC0)
    (eval_lift15_prod_w2b (sum_T10A_swap_w2b_P_w23 b) hdD hD0)
    (fun s => if s < 2 then 1 else 0)

private def pair30_w23_out (dL dR dC dD : Vec16) : ℕ :=
  vec16Eval (J10ppData.conv4 (lift15 dL dC) (lift15 dR dD)) (fun s => if s < 2 then 1 else 0)

private def block30_w23_out_val (w : Letter × Letter × Letter) : ℕ :=
  let dL := d16_t4_R10A_w23 w.1
  let dR := d16_t5_R10A_swap_w23 w.2.1
  match w.2.2 with
  | .B =>
      pair30_w23_out dL dR d5_T4_B5_val d5_TB5_val +
      pair30_w23_out dL dR d5_T4_PV5_val d5_TXH5_val +
      pair30_w23_out dL dR d5_T4_PH5_val d5_TXV5_val +
      pair30_w23_out dL dR d5_T4_XV5_val d5_TPV5_val +
      pair30_w23_out dL dR d5_T4_XH5_val d5_TPH5_val
  | .O =>
      pair30_w23_out dL dR d5_T4_S5_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X05_val d5_TS5_val
  | .H =>
      pair30_w23_out dL dR d5_T4_PH5_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X05_val d5_TPH5_val
  | .V =>
      pair30_w23_out dL dR d5_T4_PV5_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X05_val d5_TPV5_val
  | .N =>
      pair30_w23_out dL dR d5_T4_X05_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X15_val d5_TX15_val
  | .A =>
      pair30_w23_out dL dR d5_T4_XV5_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X05_val d5_TXV5_val
  | .D =>
      pair30_w23_out dL dR d5_T4_XH5_val d5_TX05_val +
      pair30_w23_out dL dR d5_T4_X05_val d5_TXH5_val

private theorem prod_left_union_disjoint_w23 {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G_L : SimpleGraph V} {G_R : SimpleGraph W}
    (L : Finset V) {A B : Finset W} (hsep : Sep G_R A B) :
    Disjoint (L ×ˢ A) (L ×ˢ B) :=
  (sep_prod_right (G₁ := G_L) (G₂ := G_R) (A₁ := L) (A₂ := L) hsep).disjoint

private theorem R10A_sigma_P_eq_w23 :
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

private theorem sum_block30_w23_out (w : Letter × Letter × Letter) :
    ∑ x ∈ (block30_c21_w23 w).map crossBlock30_w23_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b x < 2 then 1 else 0) =
      block30_w23_out_val w := by
  rcases w with ⟨a, b, c⟩
  dsimp only [block30_c21_w23, block30_w23_out_val, pair30_w23_out]
  have hb := baseR5_P_eq
  have s5 := baseR5.hsep
  have hL_sep : ∀ {X₁ X₂ Y₁ Y₂ : Finset (Fin 5 → ZMod 7)},
      (Sep (strongPowPi C7 5) X₁ X₂ ∨ Sep (strongPowPi C7 5) Y₁ Y₂) →
      Sep (strongPowPi C7 10) (prodSet X₁ Y₁) (prodSet X₂ Y₂) := fun h => prodSet_sep h
  have h5_X0_X15 : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq, ← hb.2.1, ← hb.2.2.1, ← hb.2.2.2.1]
    exact Sep.union_right (s5 .N .A rfl) (s5 .N .D rfl)
  cases c
  · have d12 := hL_sep (X₁ := piSet5 tB5) (X₂ := piSet5 tPV5) (Y₁ := piSet5 tB5) (Y₂ := piSet5 tXH5)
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
    rw [R10A_sigma_P_eq_w23.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12345)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d1234)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d123)),
      Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4B5_map_ok t4B5_card_eq d5_T4_B5_val_eq d5_T4_B5_hi_w23 tTB5_map_ok tTB5_card_eq d5_TB5_val_eq d5_TB5_hi_w23,
        sum_rect30_w23_out a b t4PV5_map_ok t4PV5_card_eq d5_T4_PV5_val_eq d5_T4_PV5_hi_w23 tTXH5_map_ok tTXH5_card_eq d5_TXH5_val_eq d5_TXH5_hi_w23,
        sum_rect30_w23_out a b t4PH5_map_ok t4PH5_card_eq d5_T4_PH5_val_eq d5_T4_PH5_hi_w23 tTXV5_map_ok tTXV5_card_eq d5_TXV5_val_eq d5_TXV5_hi_w23,
        sum_rect30_w23_out a b t4XV5_map_ok t4XV5_card_eq d5_T4_XV5_val_eq d5_T4_XV5_hi_w23 tTPV5_map_ok tTPV5_card_eq d5_TPV5_val_eq d5_TPV5_hi_w23,
        sum_rect30_w23_out a b t4XH5_map_ok t4XH5_card_eq d5_T4_XH5_val_eq d5_T4_XH5_hi_w23 tTPH5_map_ok tTPH5_card_eq d5_TPH5_val_eq d5_TPH5_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tX05) (X₂ := piSet5 tX15) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tX15)
      (Or.inl h5_X0_X15)
    rw [R10A_sigma_P_eq_w23.2.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X15_map_ok t4X15_card_eq d5_T4_X15_val_eq d5_T4_X15_hi_w23 tTX15_map_ok tTX15_card_eq d5_TX15_val_eq d5_TX15_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tXV5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tXV5)
      (Or.inl (by rw [← hb.2.2.1, ← hb.2.1]; exact s5 .A .N rfl))
    rw [R10A_sigma_P_eq_w23.2.2.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4XV5_map_ok t4XV5_card_eq d5_T4_XV5_val_eq d5_T4_XV5_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTXV5_map_ok tTXV5_card_eq d5_TXV5_val_eq d5_TXV5_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tXH5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tXH5)
      (Or.inl (by rw [← hb.2.2.2.1, ← hb.2.1]; exact s5 .D .N rfl))
    rw [R10A_sigma_P_eq_w23.2.2.2.2.2.2, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4XH5_map_ok t4XH5_card_eq d5_T4_XH5_val_eq d5_T4_XH5_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTXH5_map_ok tTXH5_card_eq d5_TXH5_val_eq d5_TXH5_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tS5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tS5)
      (Or.inl (by rw [← hb.2.2.2.2.1, ← hb.2.1]; exact s5 .O .N rfl))
    rw [R10A_sigma_P_eq_w23.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4S5_map_ok t4S5_card_eq d5_T4_S5_val_eq d5_T4_S5_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTS5_map_ok tTS5_card_eq d5_TS5_val_eq d5_TS5_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tPH5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tPH5)
      (Or.inl (by rw [← hb.2.2.2.2.2.1, ← hb.2.1]; exact s5 .H .N rfl))
    rw [R10A_sigma_P_eq_w23.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4PH5_map_ok t4PH5_card_eq d5_T4_PH5_val_eq d5_T4_PH5_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTPH5_map_ok tTPH5_card_eq d5_TPH5_val_eq d5_TPH5_hi_w23]
  · have d12 := hL_sep (X₁ := piSet5 tPV5) (X₂ := piSet5 tX05) (Y₁ := piSet5 tX05) (Y₂ := piSet5 tPV5)
      (Or.inl (by rw [← hb.2.2.2.2.2.2, ← hb.2.1]; exact s5 .V .N rfl))
    rw [R10A_sigma_P_eq_w23.2.2.2.1, Finset.product_union, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (prod_left_union_disjoint_w23 (G_L := strongPowPi C7 10 ⊠ strongPowPi C7 10) _ d12))]
    rw [sum_rect30_w23_out a b t4PV5_map_ok t4PV5_card_eq d5_T4_PV5_val_eq d5_T4_PV5_hi_w23 tTX05_map_ok tTX05_card_eq d5_TX05_val_eq d5_TX05_hi_w23,
        sum_rect30_w23_out a b t4X05_map_ok t4X05_card_eq d5_T4_X05_val_eq d5_T4_X05_hi_w23 tTPV5_map_ok tTPV5_card_eq d5_TPV5_val_eq d5_TPV5_hi_w23]

private theorem biUnion_c21_w23_out_sum (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ w ∈ (l.toFinset.biUnion block30_c21_w23).map crossBlock30_w23_iso.toEquiv.toEmbedding,
        (if sig30Pi_w2b w < 2 then 1 else 0) =
      (l.map block30_w23_out_val).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w23 u) (rest.toFinset.biUnion block30_c21_w23) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        sum_block30_w23_out u, ih hs.2, List.map_cons, List.sum_cons]

private theorem c21_w23_j30_0_eq : block30_w23_out_val (.B, .B, .B) = 826634130240208 := by decide
private theorem c21_w23_j30_1_eq : block30_w23_out_val (.B, .A, .V) = 438412977834 := by decide
private theorem c21_w23_j30_2_eq : block30_w23_out_val (.B, .D, .H) = 312708867672 := by decide
private theorem c21_w23_j30_3_eq : block30_w23_out_val (.N, .N, .H) = 4466592189336 := by decide
private theorem c21_w23_j30_4_eq : block30_w23_out_val (.N, .H, .N) = 4454969935488 := by decide
private theorem c21_w23_j30_5_eq : block30_w23_out_val (.N, .H, .A) = 129707501184 := by decide
private theorem c21_w23_j30_6_eq : block30_w23_out_val (.N, .V, .D) = 43235833728 := by decide
private theorem c21_w23_j30_7_eq : block30_w23_out_val (.A, .N, .V) = 0 := by decide
private theorem c21_w23_j30_8_eq : block30_w23_out_val (.A, .H, .A) = 0 := by decide
private theorem c21_w23_j30_9_eq : block30_w23_out_val (.A, .V, .N) = 0 := by decide
private theorem c21_w23_j30_10_eq : block30_w23_out_val (.A, .V, .D) = 0 := by decide
private theorem c21_w23_j30_11_eq : block30_w23_out_val (.D, .N, .H) = 173394514464 := by decide
private theorem c21_w23_j30_12_eq : block30_w23_out_val (.D, .H, .B) = 479324906816 := by decide
private theorem c21_w23_j30_13_eq : block30_w23_out_val (.H, .B, .A) = 343038026016 := by decide
private theorem c21_w23_j30_14_eq : block30_w23_out_val (.H, .A, .N) = 86471667456 := by decide
private theorem c21_w23_j30_15_eq : block30_w23_out_val (.H, .A, .D) = 839214336 := by decide
private theorem c21_w23_j30_16_eq : block30_w23_out_val (.H, .H, .V) = 21072529392 := by decide
private theorem c21_w23_j30_17_eq : block30_w23_out_val (.V, .N, .N) = 4454969935488 := by decide
private theorem c21_w23_j30_18_eq : block30_w23_out_val (.V, .N, .D) = 43235833728 := by decide
private theorem c21_w23_j30_19_eq : block30_w23_out_val (.V, .D, .N) = 86471667456 := by decide
private theorem c21_w23_j30_20_eq : block30_w23_out_val (.V, .D, .D) = 839214336 := by decide

theorem J30_w23_out_card : J30_w23_out.card = 842169415054938 := by
  classical
  rw [J30_w23_out, Finset.card_filter, J30_w23_def, J30_w23_raw_def]
  have hlt : ∀ w : Fin 30 → ZMod 7,
      (¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w) ↔ sig30Pi_w2b w < 2 := by
    intro w; dsimp only [sig30Pi_w2b]; split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w then 1 else 0) =
      if sig30Pi_w2b w < 2 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  rw [biUnion_c21_w23_out_sum C21List C21List_sep_ok]
  dsimp only [C21List, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [c21_w23_j30_0_eq, c21_w23_j30_1_eq, c21_w23_j30_2_eq, c21_w23_j30_3_eq, c21_w23_j30_4_eq,
      c21_w23_j30_5_eq, c21_w23_j30_6_eq, c21_w23_j30_7_eq, c21_w23_j30_8_eq, c21_w23_j30_9_eq,
      c21_w23_j30_10_eq, c21_w23_j30_11_eq, c21_w23_j30_12_eq, c21_w23_j30_13_eq, c21_w23_j30_14_eq,
      c21_w23_j30_15_eq, c21_w23_j30_16_eq, c21_w23_j30_17_eq, c21_w23_j30_18_eq, c21_w23_j30_19_eq,
      c21_w23_j30_20_eq]
  rfl

theorem J30_w23_in_card : J30_w23_in.card = 1613788157111495 := by
  classical
  unfold J30_w23_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_w23_out]; exact Finset.filter_subset _ _),
      J30_w23_card, J30_w23_out_card]

/-! ### Section 2: `T30_w23_pi_iso`, `T45_w23_pi_iso`, `J45_w23`, and Exact `J45_w23_out_card` -/

def T30_w23_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  RelIso.trans (strongProdIsoAdd C7 15 15).symm
    (RelIso.trans (prodCongr T15_444_pi_iso T15_5532_swap_pi_iso) (strongProdIsoAdd C7 15 15))

def T45_w23_pi_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  RelIso.trans (strongProdIsoAdd C7 30 15).symm
    (RelIso.trans (prodCongr T30_w23_pi_iso T15_5532_swap_pi_iso) (strongProdIsoAdd C7 30 15))

def block45_c21_w23 (w : Letter × Letter × Letter) : Finset (Fin 45 → ZMod 7) :=
  prodSet (prodSet (R15_JJ_w2b.P w.1) (R15_JJ_w2b.sigma.P w.2.1)) (R15_JJ_w2b.sigma.P w.2.2)

theorem block45_c21_w23_indep (w : Letter × Letter × Letter) :
    (strongPowPi C7 45).IsIndepSet (block45_c21_w23 w : Set (Fin 45 → ZMod 7)) := by
  rw [block45_c21_w23, prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 30 15)
    (isIndepSet_strongProd
      (by rw [prodSet_def]
          exact isIndepSet_map_iso (strongProdIsoAdd C7 15 15)
            (isIndepSet_strongProd (R15_JJ_w2b.hindep w.1) (R15_JJ_w2b.sigma.hindep w.2.1)))
      (R15_JJ_w2b.sigma.hindep w.2.2))

theorem block45_c21_w23_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep (strongPowPi C7 45) (block45_c21_w23 u) (block45_c21_w23 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · refine prodSet_sep (dL := 30) (dR := 15) (Or.inl ?_)
    refine prodSet_sep (dL := 15) (dR := 15) ?_
    rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact Or.inl (R15_JJ_w2b.hsep u.1 v.1 h1)
    · exact Or.inr (R15_JJ_w2b.sigma.hsep u.2.1 v.2.1 h2)
  · exact prodSet_sep (dL := 30) (dR := 15) (Or.inr (R15_JJ_w2b.sigma.hsep u.2.2 v.2.2 h3))

theorem block45_c21_w23_card (w : Letter × Letter × Letter) :
    (block45_c21_w23 w).card = R15_JJ_w2b.w w.1 * R15_JJ_w2b.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2 := by
  rw [block45_c21_w23, prodSet_card, prodSet_card]
  rfl

private theorem biUnion_c21_45_w23_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (strongPowPi C7 45).IsIndepSet
      ((l.toFinset.biUnion block45_c21_w23) : Set (Fin 45 → ZMod 7)) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block45_c21_w23_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block45_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_45_w23_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block45_c21_w23).card =
      (l.map fun w => R15_JJ_w2b.w w.1 * R15_JJ_w2b.sigma.w w.2.1 * R15_JJ_w2b.sigma.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21_w23 u) (rest.toFinset.biUnion block45_c21_w23) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block45_c21_w23_card, ih hs.2, List.map_cons, List.sum_cons]

@[irreducible] def J45_w23_raw : Finset (Fin 45 → ZMod 7) :=
  C21List.toFinset.biUnion block45_c21_w23

theorem J45_w23_raw_def : J45_w23_raw = C21List.toFinset.biUnion block45_c21_w23 := by
  unfold J45_w23_raw; rfl

theorem J45_w23_raw_indep : (strongPowPi C7 45).IsIndepSet (J45_w23_raw : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w23_raw_def]; exact biUnion_c21_45_w23_indep C21List C21List_sep_ok

theorem J45_w23_raw_card : J45_w23_raw.card = 121977107319906017802671 := by
  rw [J45_w23_raw_def, biUnion_c21_45_w23_card C21List C21List_sep_ok]
  have hjj := R15_JJ_w2b_w
  have hjjs := R15_JJ_w2b_sigma_w
  have hjj_fn : ∀ l, R15_JJ_w2b.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 8180458 | .D => 5978027
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;> simp [hjj.1, hjj.2.1, hjj.2.2.1, hjj.2.2.2.1, hjj.2.2.2.2.1, hjj.2.2.2.2.2.1, hjj.2.2.2.2.2.2]
  have hjjs_fn : ∀ l, R15_JJ_w2b.sigma.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 5978027 | .D => 8180458
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;> simp [hjjs.1, hjjs.2.1, hjjs.2.2.1, hjjs.2.2.2.1, hjjs.2.2.2.2.1, hjjs.2.2.2.2.2.1, hjjs.2.2.2.2.2.2]
  simp only [C21List, hjj_fn, hjjs_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J45_w23 : Finset (Fin 45 → ZMod 7) :=
  J45_w23_raw.map T45_w23_pi_iso.toEquiv.toEmbedding

theorem J45_w23_def : J45_w23 = J45_w23_raw.map T45_w23_pi_iso.toEquiv.toEmbedding := by
  unfold J45_w23; rfl

theorem J45_w23_indep : (strongPowPi C7 45).IsIndepSet (J45_w23 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w23_def]; exact isIndepSet_map_iso T45_w23_pi_iso J45_w23_raw_indep

theorem J45_w23_card : J45_w23.card = 121977107319906017802671 := by
  rw [J45_w23_def, Finset.card_map, J45_w23_raw_card]

open Classical in
noncomputable def J45_w23_out : Finset (Fin 45 → ZMod 7) :=
  J45_w23.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J45_w23_in : Finset (Fin 45 → ZMod 7) :=
  J45_w23 \ J45_w23_out

open Classical in
theorem J45_w23_out_indep : (strongPowPi C7 45).IsIndepSet (J45_w23_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_w23_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_w23_in_indep : (strongPowPi C7 45).IsIndepSet (J45_w23_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_w23_in; exact isIndepSet_subset J45_w23_indep Finset.sdiff_subset

open Classical in
theorem J45_w23_out_sep_in : Sep (strongPowPi C7 45) J45_w23_out J45_w23_in := by
  unfold J45_w23_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_w23_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_w23_out_sep_R45LN : Sep (strongPowPi C7 45) J45_w23_out (R45L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem avoid45_bit_eq_w23 (a1 a0 b3 b2 b1 b0 : Prop)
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
private theorem eval_block45_avoid_w23 (w : Letter × Letter × Letter) :
    ∑ x ∈ Finset.map T45_w23_pi_iso.toEquiv.toEmbedding (block45_c21_w23 w),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      J10ppData.countAvoid45
        (J10ppData.conv4 (d15JJ_444Vec w.1) (d15JJ_5532_swapVec (Letter.sigma w.2.1)))
        (d15JJ_5532_swapVec (Letter.sigma w.2.2)) := by
  have hmap45 : Finset.map T45_w23_pi_iso.toEquiv.toEmbedding (block45_c21_w23 w) =
      prodSet (prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                       (Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1))))
              (Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))) := by
    rw [block45_c21_w23, T45_w23_pi_iso, prodSet_map_iso T30_w23_pi_iso T15_5532_swap_pi_iso]
    congr 1
    rw [T30_w23_pi_iso, prodSet_map_iso T15_444_pi_iso T15_5532_swap_pi_iso]
    rfl
  rw [hmap45]
  have hA : ∀ h : ℕ → ℕ,
      ∑ z ∈ prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                    (Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1))),
        h (sig30Pi_w2b z) = vec16Eval (J10ppData.conv4 (d15JJ_444Vec w.1) (d15JJ_5532_swapVec (Letter.sigma w.2.1))) h :=
    fun h => eval_conv4_prod_w2b (sum_T15_JJ_444_P w.1) (sum_T15_JJ_5532_swap_P (Letter.sigma w.2.1)) h
  have hB : ∀ h : ℕ → ℕ,
      ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
        h (sig15Pi_w2b x) = vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) h :=
    sum_T15_JJ_5532_swap_P (Letter.sigma w.2.2)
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
    exact ite_congr (propext (avoid45_bit_eq_w23 _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
  refine (Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun x _ => hbit z x).trans ?_
  have hinner : ∀ z, ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
      (if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0) =
      if sig30Pi_w2b z < 4 then vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) (fun sR =>
        if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0 := by
    intro z
    rw [if_pos (sig30Pi_w2b_lt z)]
    exact hB fun sR =>
      if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun z _ => hinner z]
  exact hA fun u =>
    if u < 4 then vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) (fun sR =>
      if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0

open Classical in
private theorem sum_biUnion_c21_avoid_w23 (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ x ∈ (l.toFinset.biUnion block45_c21_w23).map T45_w23_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      (l.map fun w =>
        J10ppData.countAvoid45
          (J10ppData.conv4 (d15JJ_444Vec w.1) (d15JJ_5532_swapVec (Letter.sigma w.2.1)))
          (d15JJ_5532_swapVec (Letter.sigma w.2.2))).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21_w23 u) (rest.toFinset.biUnion block45_c21_w23) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_w23_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        eval_block45_avoid_w23 u, ih hs.2, List.map_cons, List.sum_cons]

private def c21_w23_j45_0_val : Nat := 44313748237465409411420
private def c21_w23_j45_1_val : Nat := 7494200541971073558
private def c21_w23_j45_2_val : Nat := 7494380151328834348
private def c21_w23_j45_3_val : Nat := 58653174153637613760
private def c21_w23_j45_4_val : Nat := 58653174153637613760
private def c21_w23_j45_5_val : Nat := 1711740818710563816
private def c21_w23_j45_6_val : Nat := 1711763130554218896
private def c21_w23_j45_7_val : Nat := 0
private def c21_w23_j45_8_val : Nat := 0
private def c21_w23_j45_9_val : Nat := 0
private def c21_w23_j45_10_val : Nat := 0
private def c21_w23_j45_11_val : Nat := 3423953146465812480
private def c21_w23_j45_12_val : Nat := 14992930254557442120
private def c21_w23_j45_13_val : Nat := 7484479497799804896
private def c21_w23_j45_14_val : Nat := 1708635660281391360
private def c21_w23_j45_15_val : Nat := 49867555075109952
private def c21_w23_j45_16_val : Nat := 596185865807031336
private def c21_w23_j45_17_val : Nat := 58546526755296307200
private def c21_w23_j45_18_val : Nat := 1708657977835829760
private def c21_w23_j45_19_val : Nat := 1708657977835829760
private def c21_w23_j45_20_val : Nat := 49868217108980352

private theorem c21_w23_j45_0_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_B_val d15_JJ_5532_swap_B_val) d15_JJ_5532_swap_B_val = c21_w23_j45_0_val := by decide
private theorem c21_w23_j45_1_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_B_val d15_JJ_5532_swap_D_val) d15_JJ_5532_H_val = c21_w23_j45_1_val := by decide
private theorem c21_w23_j45_2_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_B_val d15_JJ_5532_swap_A_val) d15_JJ_5532_V_val = c21_w23_j45_2_val := by decide
private theorem c21_w23_j45_3_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_N_val d15_JJ_5532_swap_N_val) d15_JJ_5532_V_val = c21_w23_j45_3_val := by decide
private theorem c21_w23_j45_4_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_N_val d15_JJ_5532_V_val) d15_JJ_5532_swap_N_val = c21_w23_j45_4_val := by decide
private theorem c21_w23_j45_5_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_N_val d15_JJ_5532_V_val) d15_JJ_5532_swap_D_val = c21_w23_j45_5_val := by decide
private theorem c21_w23_j45_6_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_N_val d15_JJ_5532_H_val) d15_JJ_5532_swap_A_val = c21_w23_j45_6_val := by decide
private theorem c21_w23_j45_7_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_A_val d15_JJ_5532_swap_N_val) d15_JJ_5532_H_val = c21_w23_j45_7_val := by decide
private theorem c21_w23_j45_8_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_A_val d15_JJ_5532_V_val) d15_JJ_5532_swap_D_val = c21_w23_j45_8_val := by decide
private theorem c21_w23_j45_9_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_A_val d15_JJ_5532_H_val) d15_JJ_5532_swap_N_val = c21_w23_j45_9_val := by decide
private theorem c21_w23_j45_10_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_A_val d15_JJ_5532_H_val) d15_JJ_5532_swap_A_val = c21_w23_j45_10_val := by decide
private theorem c21_w23_j45_11_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_D_val d15_JJ_5532_swap_N_val) d15_JJ_5532_V_val = c21_w23_j45_11_val := by decide
private theorem c21_w23_j45_12_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_D_val d15_JJ_5532_V_val) d15_JJ_5532_swap_B_val = c21_w23_j45_12_val := by decide
private theorem c21_w23_j45_13_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_H_val d15_JJ_5532_swap_B_val) d15_JJ_5532_swap_D_val = c21_w23_j45_13_val := by decide
private theorem c21_w23_j45_14_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_H_val d15_JJ_5532_swap_D_val) d15_JJ_5532_swap_N_val = c21_w23_j45_14_val := by decide
private theorem c21_w23_j45_15_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_H_val d15_JJ_5532_swap_D_val) d15_JJ_5532_swap_A_val = c21_w23_j45_15_val := by decide
private theorem c21_w23_j45_16_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_H_val d15_JJ_5532_V_val) d15_JJ_5532_H_val = c21_w23_j45_16_val := by decide
private theorem c21_w23_j45_17_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_V_val d15_JJ_5532_swap_N_val) d15_JJ_5532_swap_N_val = c21_w23_j45_17_val := by decide
private theorem c21_w23_j45_18_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_V_val d15_JJ_5532_swap_N_val) d15_JJ_5532_swap_A_val = c21_w23_j45_18_val := by decide
private theorem c21_w23_j45_19_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_V_val d15_JJ_5532_swap_A_val) d15_JJ_5532_swap_N_val = c21_w23_j45_19_val := by decide
private theorem c21_w23_j45_20_val_eq : J10ppData.countAvoid45 (J10ppData.conv4 d15_JJ_444_V_val d15_JJ_5532_swap_A_val) d15_JJ_5532_swap_A_val = c21_w23_j45_20_val := by decide

private theorem c21_w23_j45_exact_val_eq :
    c21_w23_j45_0_val + c21_w23_j45_1_val + c21_w23_j45_2_val + c21_w23_j45_3_val + c21_w23_j45_4_val +
    c21_w23_j45_5_val + c21_w23_j45_6_val + c21_w23_j45_7_val + c21_w23_j45_8_val + c21_w23_j45_9_val +
    c21_w23_j45_10_val + c21_w23_j45_11_val + c21_w23_j45_12_val + c21_w23_j45_13_val + c21_w23_j45_14_val +
    c21_w23_j45_15_val + c21_w23_j45_16_val + c21_w23_j45_17_val + c21_w23_j45_18_val + c21_w23_j45_19_val +
    c21_w23_j45_20_val = 44539736433323312868774 := rfl

theorem J45_w23_out_card : J45_w23_out.card = 44539736433323312868774 := by
  classical
  rw [J45_w23_out, Finset.card_filter, J45_w23_def, J45_w23_raw_def]
  rw [sum_biUnion_c21_avoid_w23 C21List C21List_sep_ok]
  have hsig : ∀ l : Letter, Letter.sigma l = l.sigmaFun := fun _ => rfl
  simp only [C21List, List.map, List.sum_cons, List.sum_nil, hsig, Letter.sigmaFun,
      d15JJ_444Vec, d15JJ_5532_swapVec]
  rw [c21_w23_j45_0_val_eq, c21_w23_j45_1_val_eq, c21_w23_j45_2_val_eq, c21_w23_j45_3_val_eq,
      c21_w23_j45_4_val_eq, c21_w23_j45_5_val_eq, c21_w23_j45_6_val_eq, c21_w23_j45_7_val_eq,
      c21_w23_j45_8_val_eq, c21_w23_j45_9_val_eq, c21_w23_j45_10_val_eq, c21_w23_j45_11_val_eq,
      c21_w23_j45_12_val_eq, c21_w23_j45_13_val_eq, c21_w23_j45_14_val_eq, c21_w23_j45_15_val_eq,
      c21_w23_j45_16_val_eq, c21_w23_j45_17_val_eq, c21_w23_j45_18_val_eq, c21_w23_j45_19_val_eq,
      c21_w23_j45_20_val_eq]
  simp only [Nat.add_zero, ← Nat.add_assoc]
  exact c21_w23_j45_exact_val_eq

theorem J45_w23_in_card : J45_w23_in.card = 77437370886582704933897 := by
  classical
  unfold J45_w23_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_w23_out]; exact Finset.filter_subset _ _),
      J45_w23_card, J45_w23_out_card]

/-! ### Section 3: Upgraded Tower `R35_B_w23`, `R70_B_w23`, `R60_B_w23`, `R165_w23`, `m330Card_w23`, and Main Bound -/

open Classical in
@[irreducible] noncomputable def inp30_JJ_JJ_w23 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JJ_JJ_w2b
    sb30_JJ_JJ_w2b_OHV_eq.1 sb30_JJ_JJ_w2b_OHV_eq.2.1 sb30_JJ_JJ_w2b_OHV_eq.2.2
    J30_w23_out J30_w23_in J30_w23_out J30_w23_in
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN

theorem inp30_JJ_JJ_w23_fields :
    inp30_JJ_JJ_w23.J0_N = sb30_JJ_JJ_w2b.P .N ∧ inp30_JJ_JJ_w23.J0_A = sb30_JJ_JJ_w2b.P .A ∧
    inp30_JJ_JJ_w23.J0_D = sb30_JJ_JJ_w2b.P .D ∧ inp30_JJ_JJ_w23.JH_out = J30_w23_out ∧
    inp30_JJ_JJ_w23.JH_in = J30_w23_in ∧ inp30_JJ_JJ_w23.JV_out = J30_w23_out ∧
    inp30_JJ_JJ_w23.JV_in = J30_w23_in := by
  unfold inp30_JJ_JJ_w23; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B_w23 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w23
theorem R35_B_w23_def : R35_B_w23 = R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w23 := by unfold R35_B_w23; rfl
theorem R35_B_w23_w :
    R35_B_w23.w .B = 834016390090402087 ∧ R35_B_w23.w .N = 497328120682015722 ∧
    R35_B_w23.w .A = 220203911911832777 ∧ R35_B_w23.w .D = 180120983521074860 ∧
    R35_B_w23.w .O = 68549189274005032 ∧ R35_B_w23.w .H = 68549189274005032 ∧
    R35_B_w23.w .V = 68549189274005032 := by
  have hw := w_hetGao R30L_w2b baseR5.sigma inp30_JJ_JJ_w23
  have h30 := R30L_w2b_w; have h5 := baseR5_w; have hsb := sb30_JJ_JJ_w2b_w
  have h5s : baseR5.sigma.w .B = 359 ∧ baseR5.sigma.w .N = 322 ∧ baseR5.sigma.w .A = 26 ∧
      baseR5.sigma.w .D = 19 ∧ baseR5.sigma.w .O = 8 ∧ baseR5.sigma.w .H = 8 ∧ baseR5.sigma.w .V = 8 :=
    ⟨h5.1, h5.2.1, h5.2.2.2.1, h5.2.2.1, h5.2.2.2.2.1, h5.2.2.2.2.2.2, h5.2.2.2.2.2.1⟩
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JJ_JJ_w23_fields
  have cN : inp30_JJ_JJ_w23.J0_N.card = 1426802785728396 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JJ_JJ_w23.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JJ_JJ_w23.J0_D.card = 429076060360795 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JJ_JJ_w23.JH_out.card = 842169415054938 := by rw [fHo]; exact J30_w23_out_card
  have cHi : inp30_JJ_JJ_w23.JH_in.card = 1613788157111495 := by rw [fHi]; exact J30_w23_in_card
  have cVo : inp30_JJ_JJ_w23.JV_out.card = 842169415054938 := by rw [fVo]; exact J30_w23_out_card
  have cVi : inp30_JJ_JJ_w23.JV_in.card = 1613788157111495 := by rw [fVi]; exact J30_w23_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h5s.1, h5s.2.1, h5s.2.2.1, h5s.2.2.2.1, h5s.2.2.2.2.1, h5s.2.2.2.2.2.1, h5s.2.2.2.2.2.2] at hw
  norm_num at hw; rw [R35_B_w23_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JX15_w23 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JX15_w2b
    sb30_JX_JX15_w2b_OHV_eq.1 sb30_JX_JX15_w2b_OHV_eq.2.1 sb30_JX_JX15_w2b_OHV_eq.2.2
    J30_w23_out J30_w23_in J30_w23_out J30_w23_in
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN

theorem inp30_JX_JX15_w23_fields :
    inp30_JX_JX15_w23.J0_N = sb30_JX_JX15_w2b.P .N ∧ inp30_JX_JX15_w23.J0_A = sb30_JX_JX15_w2b.P .A ∧
    inp30_JX_JX15_w23.J0_D = sb30_JX_JX15_w2b.P .D ∧ inp30_JX_JX15_w23.JH_out = J30_w23_out ∧
    inp30_JX_JX15_w23.JH_in = J30_w23_in ∧ inp30_JX_JX15_w23.JV_out = J30_w23_out ∧
    inp30_JX_JX15_w23.JV_in = J30_w23_in := by
  unfold inp30_JX_JX15_w23; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2_w23 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w23
theorem sb45_2_w23_def : sb45_2_w23 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w23 := by unfold sb45_2_w23; rfl
theorem sb45_2_w23_OHV_eq :
    sb45_2_w23.P .O = R45L_w2b.P .O ∧ sb45_2_w23.P .H = R45L_w2b.P .H ∧ sb45_2_w23.P .V = R45L_w2b.P .V := by
  rw [sb45_2_w23_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_2_w23_w :
    sb45_2_w23.w .B = 112077037888678605433895 ∧ sb45_2_w23.w .N = 62558359908809583815668 ∧
    sb45_2_w23.w .A = 33982625189643560896466 ∧ sb45_2_w23.w .D = 24444711681364146418377 ∧
    sb45_2_w23.w .O = 9870259844607552716232 ∧ sb45_2_w23.w .H = 9870259844607552716232 ∧
    sb45_2_w23.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JX15_w23
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JX15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JX15_w23_fields
  have cN : inp30_JX_JX15_w23.J0_N.card = 1434964314265295 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JX15_w23.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JX15_w23.J0_D.card = 420499609556832 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JX15_w23.JH_out.card = 842169415054938 := by rw [fHo]; exact J30_w23_out_card
  have cHi : inp30_JX_JX15_w23.JH_in.card = 1613788157111495 := by rw [fHi]; exact J30_w23_in_card
  have cVo : inp30_JX_JX15_w23.JV_out.card = 842169415054938 := by rw [fVo]; exact J30_w23_out_card
  have cVi : inp30_JX_JX15_w23.JV_in.card = 1613788157111495 := by rw [fVi]; exact J30_w23_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_2_w23_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp30_JX_JJ15_w23 : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JJ15_w2b
    sb30_JX_JJ15_w2b_OHV_eq.1 sb30_JX_JJ15_w2b_OHV_eq.2.1 sb30_JX_JJ15_w2b_OHV_eq.2.2
    J30_w23_out J30_w23_in J30_w23_out J30_w23_in
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN
    J30_w23_out_indep J30_w23_in_indep J30_w23_out_sep_in J30_w23_out_sep_R30LN

theorem inp30_JX_JJ15_w23_fields :
    inp30_JX_JJ15_w23.J0_N = sb30_JX_JJ15_w2b.P .N ∧ inp30_JX_JJ15_w23.J0_A = sb30_JX_JJ15_w2b.P .A ∧
    inp30_JX_JJ15_w23.J0_D = sb30_JX_JJ15_w2b.P .D ∧ inp30_JX_JJ15_w23.JH_out = J30_w23_out ∧
    inp30_JX_JJ15_w23.JH_in = J30_w23_in ∧ inp30_JX_JJ15_w23.JV_out = J30_w23_out ∧
    inp30_JX_JJ15_w23.JV_in = J30_w23_in := by
  unfold inp30_JX_JJ15_w23; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3_w23 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w23
theorem sb45_3_w23_def : sb45_3_w23 = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w23 := by unfold sb45_3_w23; rfl
theorem sb45_3_w23_OHV_eq :
    sb45_3_w23.P .O = R45L_w2b.P .O ∧ sb45_3_w23.P .H = R45L_w2b.P .H ∧ sb45_3_w23.P .V = R45L_w2b.P .V := by
  rw [sb45_3_w23_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩
theorem sb45_3_w23_w :
    sb45_3_w23.w .B = 112077037888678605433895 ∧ sb45_3_w23.w .N = 62305559897609653592002 ∧
    sb45_3_w23.w .A = 33982625189643560896466 ∧ sb45_3_w23.w .D = 24710644389771661339851 ∧
    sb45_3_w23.w .O = 9870259844607552716232 ∧ sb45_3_w23.w .H = 9870259844607552716232 ∧
    sb45_3_w23.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JJ15_w23
  have h30 := R30L_w2b_w; have h15 := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JJ15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JJ15_w23_fields
  have cN : inp30_JX_JJ15_w23.J0_N.card = 1427803572351284 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JJ15_w23.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JJ15_w23.J0_D.card = 428032344553011 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JJ15_w23.JH_out.card = 842169415054938 := by rw [fHo]; exact J30_w23_out_card
  have cHi : inp30_JX_JJ15_w23.JH_in.card = 1613788157111495 := by rw [fHi]; exact J30_w23_in_card
  have cVo : inp30_JX_JJ15_w23.JV_out.card = 842169415054938 := by rw [fVo]; exact J30_w23_out_card
  have cVi : inp30_JX_JJ15_w23.JV_in.card = 1613788157111495 := by rw [fVi]; exact J30_w23_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  norm_num at hw; rw [sb45_3_w23_def]; exact hw

open Classical in
@[irreducible] noncomputable def inp45_2_w23 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w23
    sb45_2_w23_OHV_eq.1 sb45_2_w23_OHV_eq.2.1 sb45_2_w23_OHV_eq.2.2
    J45_w23_out J45_w23_in J45_w23_out J45_w23_in
    J45_w23_out_indep J45_w23_in_indep J45_w23_out_sep_in J45_w23_out_sep_R45LN
    J45_w23_out_indep J45_w23_in_indep J45_w23_out_sep_in J45_w23_out_sep_R45LN

theorem inp45_2_w23_fields :
    inp45_2_w23.J0_N = sb45_2_w23.P .N ∧ inp45_2_w23.J0_A = sb45_2_w23.P .A ∧
    inp45_2_w23.J0_D = sb45_2_w23.P .D ∧ inp45_2_w23.JH_out = J45_w23_out ∧
    inp45_2_w23.JH_in = J45_w23_in ∧ inp45_2_w23.JV_out = J45_w23_out ∧
    inp45_2_w23.JV_in = J45_w23_in := by
  unfold inp45_2_w23; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_w23 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).sigma
theorem R70_B_w23_def : R70_B_w23 = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).sigma := by unfold R70_B_w23; rfl
theorem R70_B_w23_w :
    R70_B_w23.w .B = 748903653516972476587500512449819553 ∧
    R70_B_w23.w .N = 370578900018960521999069012893587998 ∧
    R70_B_w23.w .A = 183746435084089883154857416096947709 ∧
    R70_B_w23.w .D = 253956902945083954347503620609663526 ∧
    R70_B_w23.w .O = 69624394143816646322149712093531648 ∧
    R70_B_w23.w .H = 69624394143816646322149712093531648 ∧
    R70_B_w23.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .N = 370578900018960521999069012893587998 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .A = 253956902945083954347503620609663526 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .D = 183746435084089883154857416096947709 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w23).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_w23
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w23_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_w23_fields
    have cN : inp45_2_w23.J0_N.card = 62558359908809583815668 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_w23.J0_A.card = 33982625189643560896466 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_w23.J0_D.card = 24444711681364146418377 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_w23.JH_out.card = 44539736433323312868774 := by rw [fHo]; exact J45_w23_out_card
    have cHi : inp45_2_w23.JH_in.card = 77437370886582704933897 := by rw [fHi]; exact J45_w23_in_card
    have cVo : inp45_2_w23.JV_out.card = 44539736433323312868774 := by rw [fVo]; exact J45_w23_out_card
    have cVi : inp45_2_w23.JV_in.card = 77437370886582704933897 := by rw [fVi]; exact J45_w23_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R70_B_w23_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp45_3_w23 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w23
    sb45_3_w23_OHV_eq.1 sb45_3_w23_OHV_eq.2.1 sb45_3_w23_OHV_eq.2.2
    J45_w23_out J45_w23_in J45_w23_out J45_w23_in
    J45_w23_out_indep J45_w23_in_indep J45_w23_out_sep_in J45_w23_out_sep_R45LN
    J45_w23_out_indep J45_w23_in_indep J45_w23_out_sep_in J45_w23_out_sep_R45LN

theorem inp45_3_w23_fields :
    inp45_3_w23.J0_N = sb45_3_w23.P .N ∧ inp45_3_w23.J0_A = sb45_3_w23.P .A ∧
    inp45_3_w23.J0_D = sb45_3_w23.P .D ∧ inp45_3_w23.JH_out = J45_w23_out ∧
    inp45_3_w23.JH_in = J45_w23_in ∧ inp45_3_w23.JV_out = J45_w23_out ∧
    inp45_3_w23.JV_in = J45_w23_in := by
  unfold inp45_3_w23; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_w23 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).sigma
theorem R60_B_w23_def : R60_B_w23 = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).sigma := by unfold R60_B_w23; rfl
theorem R60_B_w23_w :
    R60_B_w23.w .B = 5545626971717559029474668820641 ∧
    R60_B_w23.w .N = 2828459890417795739151340933906 ∧
    R60_B_w23.w .A = 1334597050164453262679739187777 ∧
    R60_B_w23.w .D = 1832219031250088119899686623054 ∧
    R60_B_w23.w .O = 511373705164411514168625235872 ∧
    R60_B_w23.w .H = 511373705164411514168625235872 ∧
    R60_B_w23.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .N = 2828459890417795739151340933906 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .A = 1832219031250088119899686623054 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .D = 1334597050164453262679739187777 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w23).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_w23
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w23_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_w23_fields
    have cN : inp45_3_w23.J0_N.card = 62305559897609653592002 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_w23.J0_A.card = 33982625189643560896466 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_w23.J0_D.card = 24710644389771661339851 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_w23.JH_out.card = 44539736433323312868774 := by rw [fHo]; exact J45_w23_out_card
    have cHi : inp45_3_w23.JH_in.card = 77437370886582704933897 := by rw [fHi]; exact J45_w23_in_card
    have cVo : inp45_3_w23.JV_out.card = 44539736433323312868774 := by rw [fVo]; exact J45_w23_out_card
    have cVi : inp45_3_w23.JV_in.card = 77437370886582704933897 := by rw [fVi]; exact J45_w23_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R60_B_w23_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_w23 {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_w23 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_w23 : (∑ i : Fin 3, e165_w23 i) = 165 := by decide

@[irreducible] noncomputable def R3_165_w23 : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w23 i))
  | ⟨0, _⟩ => R35_B_w23
  | ⟨1, _⟩ => R70_B_w23
  | ⟨2, _⟩ => R60_B_w23

@[irreducible] noncomputable def R165_w23 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w23 R3_165_w23 BPZTables.S3b).mapIso (strongPowPiCast_w23 sum_e165_w23)

theorem R165_w23_def :
    R165_w23 = (Realisation.multiSubst e165_w23 R3_165_w23 BPZTables.S3b).mapIso (strongPowPiCast_w23 sum_e165_w23) := by
  unfold R165_w23; rfl

theorem R165_w23_w :
    R165_w23.w .B = 4253926605544555531810040412713533704058843858803413546124094448806072380217338397327 ∧
    R165_w23.w .N = 889321034355221959483107076990163601591972398863927335035558150407674843202184600088 ∧
    R165_w23.w .A = 1711233126426060621969543196390654673047196370018097639238426166018174370491098741879 ∧
    R165_w23.w .D = 1821375131399395495675133136636097181753326530916428731604176774395982367658849050416 ∧
    R165_w23.w .O = 0 ∧
    R165_w23.w .H = 266476217619501376767089662666955425347917575436879602908886402622712029042108382176 ∧
    R165_w23.w .V = 266476217619501376767089662666955425347917575436879602908886402622712029042108382176 := by
  have hw35 := R35_B_w23_w; have hw70 := R70_B_w23_w; have hw60 := R60_B_w23_w
  have h0 : R3_165_w23 0 = R35_B_w23 := by unfold R3_165_w23; rfl
  have h1 : R3_165_w23 1 = R70_B_w23 := by unfold R3_165_w23; rfl
  have h2 : R3_165_w23 2 = R60_B_w23 := by unfold R3_165_w23; rfl
  have h35_fn : ∀ l, (R3_165_w23 0).w l = match l with
      | .B => 834016390090402087 | .N => 497328120682015722 | .A => 220203911911832777
      | .D => 180120983521074860 | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun l => by
    rw [h0]; cases l
    · exact hw35.1
    · exact hw35.2.1
    · exact hw35.2.2.1
    · exact hw35.2.2.2.1
    · exact hw35.2.2.2.2.1
    · exact hw35.2.2.2.2.2.1
    · exact hw35.2.2.2.2.2.2
  have h70_fn : ∀ l, (R3_165_w23 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370578900018960521999069012893587998
      | .A => 183746435084089883154857416096947709 | .D => 253956902945083954347503620609663526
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
  have h60_fn : ∀ l, (R3_165_w23 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828459890417795739151340933906
      | .A => 1334597050164453262679739187777 | .D => 1832219031250088119899686623054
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
  have hprod : ∀ a : Letter, R165_w23.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w23 0).w (x 0) * (R3_165_w23 1).w (x 1) * (R3_165_w23 2).w (x 2)).sum := by
    intro a
    rw [R165_w23_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w23 R3_165_w23 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w23 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w23 : (∑ i : Fin 2, e330_w23 i) = 330 := by decide

def m330Card_w23 : ℕ :=
  20452569550082196672550846777092216086736332161035315833159923670577918543152037009838676810506443755985725809920042588446337610403229928386484302747405236908694031475745

theorem m330Card_w23_le_pi : m330Card_w23 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w23 (fun _ => R165_w23) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w23.w (x i)).sum = m330Card_w23 := by
    have hr := R165_w23_w
    have hr_fn : ∀ l, R165_w23.w l = match l with
        | .B => 4253926605544555531810040412713533704058843858803413546124094448806072380217338397327
        | .N => 889321034355221959483107076990163601591972398863927335035558150407674843202184600088
        | .A => 1711233126426060621969543196390654673047196370018097639238426166018174370491098741879
        | .D => 1821375131399395495675133136636097181753326530916428731604176774395982367658849050416
        | .O => 0
        | .H => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
        | .V => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
        := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w23.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4253926605544555531810040412713533704058843858803413546124094448806072380217338397327
          | .N => 889321034355221959483107076990163601591972398863927335035558150407674843202184600088
          | .A => 1711233126426060621969543196390654673047196370018097639238426166018174370491098741879
          | .D => 1821375131399395495675133136636097181753326530916428731604176774395982367658849050416
          | .O => 0
          | .H => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
          | .V => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
          ) * (match x 1 with
          | .B => 4253926605544555531810040412713533704058843858803413546124094448806072380217338397327
          | .N => 889321034355221959483107076990163601591972398863927335035558150407674843202184600088
          | .A => 1711233126426060621969543196390654673047196370018097639238426166018174370491098741879
          | .D => 1821375131399395495675133136636097181753326530916428731604176774395982367658849050416
          | .O => 0
          | .H => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
          | .V => 266476217619501376767089662666955425347917575436879602908886402622712029042108382176
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w23]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w23 sum_e330_w23)))

theorem c7_lower_w23_card :
    m330Card_w23 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w23_le_pi

def c7_lower_num_w23 : ℕ := 3258838754551849
def c7_lower_den_w23 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w23_pow_le :
    c7_lower_num_w23 ^ 330 ≤ c7_lower_den_w23 ^ 330 * m330Card_w23 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w23 :
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w23 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w23_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w23_pow_le

theorem c7_lower_w23_sharp :
    (3258838754551849 : ℝ) / 1000000000000000 ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  shannon_capacity_c7_lower_w23

theorem c7_lower_w23_gt_w22 :
    (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) <
      (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) := by
  norm_num [c7_lower_num_w22, c7_lower_den_w22, c7_lower_num_w23, c7_lower_den_w23]

set_option exponentiation.threshold 4096 in
theorem c7_lower_w23_tight :
    c7_lower_den_w23 ^ 330 * m330Card_w23 < (c7_lower_num_w23 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
