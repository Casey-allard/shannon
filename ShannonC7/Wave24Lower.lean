/-
  Pure-kernel Lean 4 certification of the Wave 24 (`d = 330`) asymptotic lower bound upgrading
  `R20L_w24 = s2aProd R10A R10A.sigma` (`J20_w24_out = 5,416,543,392` under `T4^4`) ->
  `R30L_w24 = s2aProd R20L_w24 R10A.sigma` (`J30_w24_out = 841,392,805,134,096` under `T4^6`) ->
  `R45L_w24 = s2aProd R30L_w24 R15_Ahet_w2b.sigma` (`J45_w24_out = 44,501,627,003,646,149,809,618`
  under `(T15_444, T15_444, T15_5532_swap)`) with ZERO new 5D/10D trie tables:
    `3258839177505738 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.Wave23Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Helper Bridges for `proj15U` and `T10_T4` `Vec16` Distributions -/

private theorem and3_idem_w24 (n : ℕ) : (((n >>> 2) &&& 3) &&& 3) = (n >>> 2) &&& 3 := by
  rw [Nat.and_assoc]
  have h : (3 &&& 3 : ℕ) = 3 := by decide
  rw [h]

private theorem shift2_and3_lt4_w24 (n : ℕ) : ((n >>> 2) &&& 3) < 4 := by
  have h : ((n >>> 2) &&& 3) < 2 ^ 2 := Nat.and_lt_two_pow _ (n := 2) (by decide)
  omega

private theorem idx30Of4_shift1_and1_w24 (u v : ℕ) :
    ((J10ppData.idx30Of4 u v >>> 1) &&& 1) =
      ((u >>> 1 &&& 1 &&& (v >>> 1 &&& 1)) ||| (u &&& 1 &&& (v &&& 1))) := by
  dsimp only [J10ppData.idx30Of4]
  set x := ((u >>> 1 &&& 1 &&& (v >>> 1 &&& 1)) ||| (u &&& 1 &&& (v &&& 1)))
  set y := ((u &&& 1 &&& (v >>> 1 &&& 1)) ||| (u >>> 1 &&& 1 &&& (v &&& 1)))
  have hx : x = 0 ∨ x = 1 := by
    have : x < 2 := Nat.or_lt_two_pow
      (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
      (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    omega
  have hy : y = 0 ∨ y = 1 := by
    have : y < 2 := Nat.or_lt_two_pow
      (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
      (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    omega
  rcases hx with hx | hx <;> rcases hy with hy | hy <;> simp [hx, hy]

private theorem avoid_bit_zero_iff_w24 {P : Prop} [Decidable P] (a b : ℕ)
    (hid : ((J10ppData.idx30Of4 a b >>> 1) &&& 1) = if P then 1 else 0) :
    ¬P ↔ (((a >>> 1 &&& 1 &&& (b >>> 1 &&& 1)) ||| (a &&& 1 &&& (b &&& 1))) == 0) = true := by
  rw [idx30Of4_shift1_and1_w24] at hid
  rw [hid, beq_iff_eq]
  by_cases hP : P <;> simp [hP]

private theorem eval_conv4_UU_w24 (dL dR : Vec16) (g : ℕ → ℕ) :
    vec16Eval (J10ppData.conv4 dL (J10ppData.proj15U dR)) g =
      vec16Eval dL fun sL => vec16Eval dR fun sR =>
        g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) ((sR >>> 2) &&& 3)) := by
  rw [eval_conv4_pp]
  refine congrArg (vec16Eval dL) ?_
  ext sL
  rw [eval_proj15U_pp]
  refine congrArg (vec16Eval dR) ?_
  ext sR
  rw [and3_idem_w24]

private theorem eval_countAvoid45_U_w24 (dL dR : Vec16) :
    J10ppData.countAvoid45 dL (J10ppData.proj15U dR) =
      vec16Eval dL fun u =>
        if u < 4 then
          vec16Eval dR fun sR =>
            if ((u >>> 1 &&& 1 &&& (((sR >>> 2) &&& 3) >>> 1 &&& 1) |||
                 u &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0
        else 0 := by
  rw [countAvoid45_eq_pp]
  refine congrArg (vec16Eval dL) ?_
  ext u
  split_ifs with hu
  · rw [eval_proj15U_pp]
  · rfl

private theorem eval_countAvoid45_UU_w24 (dL dR : Vec16) :
    J10ppData.countAvoid45 (J10ppData.proj15U dL) (J10ppData.proj15U dR) =
      vec16Eval dL fun sL =>
        vec16Eval dR fun sR =>
          if (((((sL >>> 2) &&& 3) >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
               ((sL >>> 2) &&& 3) &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0 := by
  rw [eval_countAvoid45_U_w24, eval_proj15U_pp]
  refine congrArg (vec16Eval dL) ?_
  ext sL
  rw [if_pos (shift2_and3_lt4_w24 sL)]

private def d16_t4_R10A_w24 : Letter → Vec16
  | .B => d16_w2b_t4_R10A_B_val
  | .O => d16_w2b_t4_R10A_O_val
  | .H => d16_w2b_t4_R10A_H_val
  | .V => d16_w2b_t4_R10A_V_val
  | .N => d16_w2b_t4_R10A_N_val
  | .A => d16_w2b_t4_R10A_A_val
  | .D => d16_w2b_t4_R10A_D_val

private theorem sum_T10A_T4_w2b_P_w24 (l : Letter) (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P l), g (sig10Pi_w2b z) =
      vec16Eval (d16_t4_R10A_w24 l) g := by
  cases l
  · exact sum_T10A_T4_w2b_P_B g
  · exact sum_T10A_T4_w2b_P_N g
  · exact sum_T10A_T4_w2b_P_A g
  · exact sum_T10A_T4_w2b_P_D g
  · exact sum_T10A_T4_w2b_P_O g
  · exact sum_T10A_T4_w2b_P_H g
  · exact sum_T10A_T4_w2b_P_V g

/-! ### Section 1: `R20L_w24`, `sb20_w24`, Exact `J20_w24_out_card`, and `G25_w24` -/

@[irreducible] def R20L_w24 : Realisation Letter Letter.sep (strongPowPi C7 20) :=
  s2aProd R10A R10A.sigma

theorem R20L_w24_def : R20L_w24 = s2aProd R10A R10A.sigma := by unfold R20L_w24; rfl

theorem R10A_sigma_w :
    R10A.sigma.w .B = 129601 ∧ R10A.sigma.w .N = 105709 ∧
    R10A.sigma.w .A = 12236 ∧ R10A.sigma.w .D = 16744 ∧
    R10A.sigma.w .O = 5152 ∧ R10A.sigma.w .H = 5152 ∧ R10A.sigma.w .V = 5152 := by
  have h := R10A_w
  exact ⟨h.1, h.2.1, h.2.2.2.1, h.2.2.1, h.2.2.2.2.1, h.2.2.2.2.2.2, h.2.2.2.2.2.1⟩

theorem R20L_w24_w :
    R20L_w24.w .B = 17095029121 ∧ R20L_w24.w .N = 12014233081 ∧
    R20L_w24.w .A = 3539982992 ∧ R20L_w24.w .D = 2586910648 ∧
    R20L_w24.w .O = 1089225536 ∧ R20L_w24.w .H = 1089225536 ∧ R20L_w24.w .V = 1089225536 := by
  have hw := w_s2aProd R10A R10A.sigma
  have h1 := R10A_w
  have h2 := R10A_sigma_w
  rw [h1.1, h1.2.1, h1.2.2.1, h1.2.2.2.1, h1.2.2.2.2.1, h1.2.2.2.2.2.1, h1.2.2.2.2.2.2,
      h2.1, h2.2.1, h2.2.2.1, h2.2.2.2.1, h2.2.2.2.2.1, h2.2.2.2.2.2.1, h2.2.2.2.2.2.2] at hw
  rw [R20L_w24_def]
  exact hw

private theorem R10A_N_eq_X0 : R10A.P .N = X0_10 := by
  rw [R10A_N_eq_R10_N, R10_N_eq_X0_10]

private theorem R10A_AD_eq_X1 : R10A.P .A ∪ R10A.P .D = X1_10 := by
  rw [R10A_AD_eq, R10_AD_eq_X1_10]

private theorem R10A_sigma_N_eq_X0 : R10A.sigma.P .N = X0_10 := R10A_N_eq_X0

private theorem R10A_sigma_AD_eq_X1 : R10A.sigma.P .A ∪ R10A.sigma.P .D = X1_10 := by
  change R10A.P .D ∪ R10A.P .A = X1_10
  rw [Finset.union_comm, R10A_AD_eq_X1]

theorem R20L_w24_N_eq :
    R20L_w24.P .N = prodSet X0_10 X0_10 ∪ prodSet X1_10 X1_10 := by
  rw [R20L_w24_def, (R10_P_map_prodSet R10A R10A.sigma).1, R10A_N_eq_X0, R10A_sigma_N_eq_X0,
      R10A_AD_eq_X1, R10A_sigma_AD_eq_X1]

theorem R20L_w24_AD_eq :
    R20L_w24.P .A ∪ R20L_w24.P .D = prodSet X1_10 X0_10 ∪ prodSet X0_10 X1_10 := by
  rw [R20L_w24_def, (R10_P_map_prodSet R10A R10A.sigma).2.1, (R10_P_map_prodSet R10A R10A.sigma).2.2,
      R10A_N_eq_X0, R10A_sigma_N_eq_X0]
  have h1 : prodSet (R10A.P .A) X0_10 ∪ prodSet X0_10 (R10A.sigma.P .D) ∪
      (prodSet (R10A.P .D) X0_10 ∪ prodSet X0_10 (R10A.sigma.P .A)) =
      (prodSet (R10A.P .A) X0_10 ∪ prodSet (R10A.P .D) X0_10) ∪
      (prodSet X0_10 (R10A.sigma.P .A) ∪ prodSet X0_10 (R10A.sigma.P .D)) := by
    ext z; simp only [Finset.mem_union]; tauto
  rw [h1, ← prodSet_union_left, ← prodSet_union_right, R10A_AD_eq_X1, R10A_sigma_AD_eq_X1]

@[irreducible] def sb20_w24 : Realisation Letter Letter.sep (strongPowPi C7 20) :=
  R10A.hetGao R10A.sigma inp10A_w2b

theorem sb20_w24_def : sb20_w24 = R10A.hetGao R10A.sigma inp10A_w2b := by
  unfold sb20_w24; rfl

theorem sb20_w24_w :
    sb20_w24.w .B = 17095029121 ∧ sb20_w24.w .N = 11989251033 ∧
    sb20_w24.w .A = 3566036656 ∧ sb20_w24.w .D = 2586910648 ∧
    sb20_w24.w .O = 1089225536 ∧ sb20_w24.w .H = 1089225536 ∧ sb20_w24.w .V = 1089225536 := by
  have hw := w_hetGao R10A R10A.sigma inp10A_w2b
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10A_w2b_fields
  have h10N : inp10A_w2b.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_w2b.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_w2b.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hHo : inp10A_w2b.JH_out.card = 27488 := by rw [fHo]; exact J10w2b_out_card
  have hHi : inp10A_w2b.JH_in.card = 107265 := by rw [fHi]; exact J10w2b_in_card
  have hJVo : inp10A_w2b.JV_out.card = 28980 := by
    rw [fVo, Finset.card_union_of_disjoint (R10A.hsep .A .D rfl).disjoint]
    change R10A.w .A + R10A.w .D = 28980
    rw [R10A_w.2.2.1, R10A_w.2.2.2.1]
  have hJVi : inp10A_w2b.JV_in.card = 105709 := by rw [fVi]; exact R10A_w.2.1
  rw [h10N, h10A, h10D, hHo, hHi, hJVo, hJVi,
      R10A_w.1, R10A_w.2.1, R10A_w.2.2.1, R10A_w.2.2.2.1, R10A_w.2.2.2.2.1, R10A_w.2.2.2.2.2.1, R10A_w.2.2.2.2.2.2,
      R10A_sigma_w.1, R10A_sigma_w.2.1, R10A_sigma_w.2.2.1, R10A_sigma_w.2.2.2.1,
      R10A_sigma_w.2.2.2.2.1, R10A_sigma_w.2.2.2.2.2.1, R10A_sigma_w.2.2.2.2.2.2] at hw
  rw [sb20_w24_def]
  exact hw

theorem sb20_w24_OHV_eq :
    sb20_w24.P .O = R20L_w24.P .O ∧ sb20_w24.P .H = R20L_w24.P .H ∧ sb20_w24.P .V = R20L_w24.P .V := by
  rw [sb20_w24_def, R20L_w24_def]
  simp [s2aProd, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, s2aFam]

open Classical in
noncomputable def sig20Pi_w24 (w : Fin 20 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 20) (R20L_w24.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 20) (R20L_w24.P .A ∪ R20L_w24.P .D) w then 1 else 0)

theorem sig20Pi_w24_lt (w : Fin 20 → ZMod 7) : sig20Pi_w24 w < 4 := by
  dsimp only [sig20Pi_w24]; split_ifs <;> omega

private theorem idx20Of4_bit_eq_w24 (a3 a2 a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a3] [Decidable a2] [Decidable a1] [Decidable a0]
    [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    J10ppData.idx30Of4
      ((((if a3 then 8 else 0) + (if a2 then 4 else 0) + (if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 2) &&& 3)
      ((((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 2) &&& 3) =
    (if (a3 ∧ b3) ∨ (a2 ∧ b2) then 2 else 0) + (if (a2 ∧ b3) ∨ (a3 ∧ b2) then 1 else 0) := by
  by_cases ha3 : a3 <;> by_cases ha2 : a2 <;> by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [J10ppData.idx30Of4, ha3, ha2, ha1, ha0, hb3, hb2, hb1, hb0]

theorem idx30Of4_eq_sig20Pi_w24 (z x : Fin 10 → ZMod 7) :
    J10ppData.idx30Of4 ((sig10Pi_w2b z >>> 2) &&& 3) ((sig10Pi_w2b x >>> 2) &&& 3) =
      sig20Pi_w24 ((strongProdIsoAdd C7 10 10) (z, x)) := by
  classical
  have hn : inNbr (strongPowPi C7 20) (R20L_w24.P .N) ((strongProdIsoAdd C7 10 10) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 10) X0_10 x) ∨
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 10) X1_10 x) := by
    rw [R20L_w24_N_eq, inNbr_union]
    change inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  have had : inNbr (strongPowPi C7 20) (R20L_w24.P .A ∪ R20L_w24.P .D)
        ((strongProdIsoAdd C7 10 10) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 10) X0_10 x) ∨
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 10) X1_10 x) := by
    rw [R20L_w24_AD_eq, inNbr_union]
    change inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  dsimp only [sig20Pi_w24, sig10Pi_w2b]
  rw [ite_congr (propext hn) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext had) (fun _ => rfl) (fun _ => rfl)]
  exact idx20Of4_bit_eq_w24 _ _ _ _ _ _ _ _

theorem eval_conv4_20_prod_w24 {A B : Finset (Fin 10 → ZMod 7)} {dA dB : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig10Pi_w2b z) = vec16Eval dA h)
    (hB : ∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig10Pi_w2b x) = vec16Eval dB h)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A B, g (sig20Pi_w24 w) = vec16Eval (J10ppData.conv4 dA (J10ppData.proj15U dB)) g := by
  rw [eval_conv4_UU_w24, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ B, g (sig20Pi_w24 ((strongProdIsoAdd C7 10 10).toEquiv (z, x))) =
      vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sig10Pi_w2b z >>> 2) &&& 3) ((sR >>> 2) &&& 3)) := by
    intro z
    have hs : ∀ x, g (sig20Pi_w24 ((strongProdIsoAdd C7 10 10).toEquiv (z, x))) =
        g (J10ppData.idx30Of4 ((sig10Pi_w2b z >>> 2) &&& 3) ((sig10Pi_w2b x >>> 2) &&& 3)) :=
      fun x => congrArg g (idx30Of4_eq_sig20Pi_w24 z x).symm
    simp_rw [hs]
    exact hB fun sR => g (J10ppData.idx30Of4 ((sig10Pi_w2b z >>> 2) &&& 3) ((sR >>> 2) &&& 3))
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact hA fun sL => vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) ((sR >>> 2) &&& 3))

def T20_w24_pi_iso :
    (strongPowPi C7 10 ⊠ strongPowPi C7 10) ≃g strongPowPi C7 20 :=
  RelIso.trans (prodCongr T10_T4_pi_iso T10_T4_pi_iso) (strongProdIsoAdd C7 10 10)

def block20_c2_w24 (w : Fin 2 → Letter) :
    Finset ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) :=
  R10A.P (w 0) ×ˢ R10A.sigma.P (w 1)

theorem block20_c2_w24_indep (w : Fin 2 → Letter) :
    (strongPowPi C7 10 ⊠ strongPowPi C7 10).IsIndepSet
      (block20_c2_w24 w : Set ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7))) := by
  rw [block20_c2_w24]
  exact isIndepSet_strongProd (R10A.hindep (w 0)) (R10A.sigma.hindep (w 1))

private theorem c2_s3b_pairwise_ok_w24 :
    ∀ u ∈ C2List_s3b, ∀ v ∈ C2List_s3b, u ≠ v →
      (Letter.sep (u 0) (v 0) || Letter.sep (u 1) (v 1)) = true := by
  decide

private theorem biUnion_c2_w24_indep :
    (strongPowPi C7 10 ⊠ strongPowPi C7 10).IsIndepSet
      ((C2List_s3b.toFinset.biUnion block20_c2_w24 : Finset _) :
        Set ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7))) := by
  have hc : ∀ l : List (Fin 2 → Letter),
      (∀ u ∈ l, ∀ v ∈ l, u ≠ v → (Letter.sep (u 0) (v 0) || Letter.sep (u 1) (v 1)) = true) →
      l.Nodup →
      (strongPowPi C7 10 ⊠ strongPowPi C7 10).IsIndepSet
        ((l.toFinset.biUnion block20_c2_w24 : Finset _) :
          Set ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7))) := by
    intro l hs hnd
    induction l with
    | nil => simp
    | cons u rest ih =>
      rw [List.nodup_cons] at hnd
      rw [List.toFinset_cons, Finset.biUnion_insert]
      refine isIndepSet_union_of_sep (block20_c2_w24_indep u)
        (ih (fun a ha b hb => hs a (by simp [ha]) b (by simp [hb])) hnd.2) ?_
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      have hv' := List.mem_toFinset.mp hv
      have hne : u ≠ v := fun h => hnd.1 (h ▸ hv')
      have hsep := hs u (by simp) v (by simp [hv']) hne
      rcases Bool.or_eq_true _ _ |>.mp hsep with h0 | h1
      · exact sep_prod_left (R10A.hsep (u 0) (v 0) h0) x hx y hyv
      · exact sep_prod_right (R10A.sigma.hsep (u 1) (v 1) h1) x hx y hyv
  have hnd : C2List_s3b.Nodup := by decide
  exact hc C2List_s3b c2_s3b_pairwise_ok_w24 hnd

private theorem biUnion_c2_w24_card :
    (C2List_s3b.toFinset.biUnion block20_c2_w24).card =
      (C2List_s3b.map fun w => R10A.w (w 0) * R10A.sigma.w (w 1)).sum := by
  have hc : ∀ l : List (Fin 2 → Letter),
      (∀ u ∈ l, ∀ v ∈ l, u ≠ v → (Letter.sep (u 0) (v 0) || Letter.sep (u 1) (v 1)) = true) →
      l.Nodup →
      (l.toFinset.biUnion block20_c2_w24).card =
        (l.map fun w => R10A.w (w 0) * R10A.sigma.w (w 1)).sum := by
    intro l hs hnd
    induction l with
    | nil => simp
    | cons u rest ih =>
      rw [List.nodup_cons] at hnd
      have hsep : Sep (strongPowPi C7 10 ⊠ strongPowPi C7 10)
          (block20_c2_w24 u) (rest.toFinset.biUnion block20_c2_w24) := by
        intro x hx y hy
        rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
        have hv' := List.mem_toFinset.mp hv
        have hne : u ≠ v := fun h => hnd.1 (h ▸ hv')
        have hsep := hs u (by simp) v (by simp [hv']) hne
        rcases Bool.or_eq_true _ _ |>.mp hsep with h0 | h1
        · exact sep_prod_left (R10A.hsep (u 0) (v 0) h0) x hx y hyv
        · exact sep_prod_right (R10A.sigma.hsep (u 1) (v 1) h1) x hx y hyv
      rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
          block20_c2_w24, Finset.card_product,
          ih (fun a ha b hb => hs a (by simp [ha]) b (by simp [hb])) hnd.2,
          List.map_cons, List.sum_cons]
      rfl
  have hnd : C2List_s3b.Nodup := by decide
  exact hc C2List_s3b c2_s3b_pairwise_ok_w24 hnd

@[irreducible] def J20_w24_raw : Finset ((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) :=
  C2List_s3b.toFinset.biUnion block20_c2_w24

theorem J20_w24_raw_def : J20_w24_raw = C2List_s3b.toFinset.biUnion block20_c2_w24 := by
  unfold J20_w24_raw; rfl

theorem J20_w24_raw_card : J20_w24_raw.card = 18184254657 := by
  rw [J20_w24_raw_def, biUnion_c2_w24_card]
  have h10a := R10A_w
  have h10as := R10A_sigma_w
  have h10a_fn : ∀ l, R10A.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 16744 | .D => 12236
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10a.1, h10a.2.1, h10a.2.2.1, h10a.2.2.2.1, h10a.2.2.2.2.1, h10a.2.2.2.2.2.1, h10a.2.2.2.2.2.2]
  have h10as_fn : ∀ l, R10A.sigma.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 12236 | .D => 16744
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10as.1, h10as.2.1, h10as.2.2.1, h10as.2.2.2.1, h10as.2.2.2.2.1, h10as.2.2.2.2.2.1, h10as.2.2.2.2.2.2]
  simp only [C2List_s3b, h10a_fn, h10as_fn, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
      List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J20_w24 : Finset (Fin 20 → ZMod 7) :=
  J20_w24_raw.map T20_w24_pi_iso.toEquiv.toEmbedding

theorem J20_w24_def : J20_w24 = J20_w24_raw.map T20_w24_pi_iso.toEquiv.toEmbedding := by
  unfold J20_w24; rfl

theorem J20_w24_indep : (strongPowPi C7 20).IsIndepSet (J20_w24 : Set (Fin 20 → ZMod 7)) := by
  rw [J20_w24_def, J20_w24_raw_def]; exact isIndepSet_map_iso T20_w24_pi_iso biUnion_c2_w24_indep

theorem J20_w24_card : J20_w24.card = 18184254657 := by
  rw [J20_w24_def, Finset.card_map, J20_w24_raw_card]

open Classical in
noncomputable def J20_w24_out : Finset (Fin 20 → ZMod 7) :=
  J20_w24.filter fun w => ¬inNbr (strongPowPi C7 20) (R20L_w24.P .N) w

open Classical in
@[irreducible] noncomputable def J20_w24_in : Finset (Fin 20 → ZMod 7) :=
  J20_w24 \ J20_w24_out

open Classical in
theorem J20_w24_out_indep : (strongPowPi C7 20).IsIndepSet (J20_w24_out : Set (Fin 20 → ZMod 7)) :=
  isIndepSet_subset J20_w24_indep (Finset.filter_subset _ _)

open Classical in
theorem J20_w24_in_indep : (strongPowPi C7 20).IsIndepSet (J20_w24_in : Set (Fin 20 → ZMod 7)) := by
  unfold J20_w24_in; exact isIndepSet_subset J20_w24_indep Finset.sdiff_subset

open Classical in
theorem J20_w24_out_sep_in : Sep (strongPowPi C7 20) J20_w24_out J20_w24_in := by
  unfold J20_w24_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J20_w24_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J20_w24_out_sep_R20LN : Sep (strongPowPi C7 20) J20_w24_out (R20L_w24.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem map_T20_w24_block (w : Fin 2 → Letter) :
    (block20_c2_w24 w).map T20_w24_pi_iso.toEquiv.toEmbedding =
      prodSet (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P (w 0)))
              (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P (w 1).sigma)) := by
  ext z
  simp only [block20_c2_w24, prodSet_def, Finset.mem_map, Finset.mem_product, Equiv.toEmbedding_apply,
    RelIso.coe_fn_toEquiv, Realisation.sigma]
  constructor
  · rintro ⟨⟨a, b⟩, ⟨ha, hb⟩, rfl⟩
    refine ⟨(T10_T4_pi_iso a, T10_T4_pi_iso b), ⟨⟨a, ha, rfl⟩, ⟨b, hb, rfl⟩⟩, ?_⟩
    rfl
  · rintro ⟨⟨a', b'⟩, ⟨⟨a, ha, rfl⟩, ⟨b, hb, rfl⟩⟩, rfl⟩
    exact ⟨(a, b), ⟨ha, hb⟩, rfl⟩

open Classical in
private theorem sum_block20_w24_out (w : Fin 2 → Letter) :
    ∑ z ∈ (block20_c2_w24 w).map T20_w24_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 20) (R20L_w24.P .N) z then 1 else 0) =
      J10ppData.countAvoid45
        (J10ppData.proj15U (d16_t4_R10A_w24 (w 0)))
        (J10ppData.proj15U (d16_t4_R10A_w24 (w 1).sigma)) := by
  rw [map_T20_w24_block, eval_countAvoid45_UU_w24, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Finset.sum_map, Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
  have hL : ∀ h : ℕ → ℕ, ∑ z ∈ R10A.P (w 0), h (sig10Pi_w2b (T10_T4_pi_iso z)) =
      vec16Eval (d16_t4_R10A_w24 (w 0)) h := fun h => by
    simpa [Finset.sum_map] using sum_T10A_T4_w2b_P_w24 (w 0) h
  have hR : ∀ h : ℕ → ℕ, ∑ z ∈ R10A.P (w 1).sigma, h (sig10Pi_w2b (T10_T4_pi_iso z)) =
      vec16Eval (d16_t4_R10A_w24 (w 1).sigma) h := fun h => by
    simpa [Finset.sum_map] using sum_T10A_T4_w2b_P_w24 (w 1).sigma h
  have h1 : ∀ a : Fin 10 → ZMod 7,
      ∑ b ∈ R10A.P (w 1).sigma,
        (if ¬inNbr (strongPowPi C7 20) (R20L_w24.P .N) ((strongProdIsoAdd C7 10 10) (T10_T4_pi_iso a, T10_T4_pi_iso b)) then 1 else 0) =
      vec16Eval (d16_t4_R10A_w24 (w 1).sigma) fun sR =>
        if (((((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
             ((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0 := by
    intro a
    have hs : ∀ b : Fin 10 → ZMod 7,
        (if ¬inNbr (strongPowPi C7 20) (R20L_w24.P .N) ((strongProdIsoAdd C7 10 10) (T10_T4_pi_iso a, T10_T4_pi_iso b)) then 1 else 0) =
        (if (((((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) >>> 1) &&& 1 &&& ((((sig10Pi_w2b (T10_T4_pi_iso b) >>> 2) &&& 3) >>> 1) &&& 1) |||
              ((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) &&& 1 &&& (((sig10Pi_w2b (T10_T4_pi_iso b) >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0) := by
      intro b
      have hid := congrArg (fun k => (k >>> 1 &&& 1)) (idx30Of4_eq_sig20Pi_w24 (T10_T4_pi_iso a) (T10_T4_pi_iso b))
      have hs20 : ((sig20Pi_w24 ((strongProdIsoAdd C7 10 10) (T10_T4_pi_iso a, T10_T4_pi_iso b)) >>> 1) &&& 1) =
          if inNbr (strongPowPi C7 20) (R20L_w24.P .N) ((strongProdIsoAdd C7 10 10) (T10_T4_pi_iso a, T10_T4_pi_iso b)) then 1 else 0 := by
        dsimp only [sig20Pi_w24]; split_ifs <;> decide
      rw [hs20] at hid
      exact ite_congr (propext (avoid_bit_zero_iff_w24 _ _ hid)) (fun _ => rfl) (fun _ => rfl)
    simp_rw [hs]
    exact hR fun sR =>
      if (((((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
           ((sig10Pi_w2b (T10_T4_pi_iso a) >>> 2) &&& 3) &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun a _ => h1 a]
  exact hL fun sL => vec16Eval (d16_t4_R10A_w24 (w 1).sigma) fun sR =>
    if (((((sL >>> 2) &&& 3) >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
         ((sL >>> 2) &&& 3) &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0

private theorem j20_w24_eval_sum :
    (C2List_s3b.map fun w =>
      J10ppData.countAvoid45
        (J10ppData.proj15U (d16_t4_R10A_w24 (w 0)))
        (J10ppData.proj15U (d16_t4_R10A_w24 (w 1).sigma))).sum = 5416543392 := by
  decide

open Classical in
theorem J20_w24_out_card : J20_w24_out.card = 5416543392 := by
  rw [J20_w24_out, Finset.card_filter, J20_w24_def, J20_w24_raw_def]
  have hc : ∀ l : List (Fin 2 → Letter),
      (∀ u ∈ l, ∀ v ∈ l, u ≠ v → (Letter.sep (u 0) (v 0) || Letter.sep (u 1) (v 1)) = true) →
      l.Nodup →
      ∑ z ∈ (l.toFinset.biUnion block20_c2_w24).map T20_w24_pi_iso.toEquiv.toEmbedding,
          (if ¬inNbr (strongPowPi C7 20) (R20L_w24.P .N) z then 1 else 0) =
        (l.map fun w =>
          J10ppData.countAvoid45
            (J10ppData.proj15U (d16_t4_R10A_w24 (w 0)))
            (J10ppData.proj15U (d16_t4_R10A_w24 (w 1).sigma))).sum := by
    intro l hs hnd
    induction l with
    | nil => simp
    | cons u rest ih =>
      rw [List.nodup_cons] at hnd
      have hsep : Sep (strongPowPi C7 10 ⊠ strongPowPi C7 10)
          (block20_c2_w24 u) (rest.toFinset.biUnion block20_c2_w24) := by
        intro x hx y hy
        rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
        have hv' := List.mem_toFinset.mp hv
        have hne : u ≠ v := fun h => hnd.1 (h ▸ hv')
        have hsep := hs u (by simp) v (by simp [hv']) hne
        rcases Bool.or_eq_true _ _ |>.mp hsep with h0 | h1
        · exact sep_prod_left (R10A.hsep (u 0) (v 0) h0) x hx y hyv
        · exact sep_prod_right (R10A.sigma.hsep (u 1) (v 1) h1) x hx y hyv
      rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
          Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
          sum_block20_w24_out u,
          ih (fun a ha b hb => hs a (by simp [ha]) b (by simp [hb])) hnd.2,
          List.map_cons, List.sum_cons]
  have hnd : C2List_s3b.Nodup := by decide
  rw [hc C2List_s3b c2_s3b_pairwise_ok_w24 hnd, j20_w24_eval_sum]

theorem J20_w24_in_card : J20_w24_in.card = 12767711265 := by
  classical
  unfold J20_w24_in
  rw [Finset.card_sdiff_of_subset (by rw [J20_w24_out]; exact Finset.filter_subset _ _),
      J20_w24_card, J20_w24_out_card]

open Classical in
@[irreducible] noncomputable def inp20_w24 : HetLeftInput R20L_w24 :=
  HetLeftInput.ofSiblingAndParts R20L_w24 sb20_w24
    sb20_w24_OHV_eq.1 sb20_w24_OHV_eq.2.1 sb20_w24_OHV_eq.2.2
    J20_w24_out J20_w24_in J20_w24_out J20_w24_in
    J20_w24_out_indep J20_w24_in_indep J20_w24_out_sep_in J20_w24_out_sep_R20LN
    J20_w24_out_indep J20_w24_in_indep J20_w24_out_sep_in J20_w24_out_sep_R20LN

open Classical in
theorem inp20_w24_fields :
    inp20_w24.J0_N = sb20_w24.P .N ∧ inp20_w24.J0_A = sb20_w24.P .A ∧ inp20_w24.J0_D = sb20_w24.P .D ∧
    inp20_w24.JH_out = J20_w24_out ∧ inp20_w24.JH_in = J20_w24_in ∧
    inp20_w24.JV_out = J20_w24_out ∧ inp20_w24.JV_in = J20_w24_in := by
  unfold inp20_w24; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def G25_w24 : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  (R20L_w24.hetGao baseR5 inp20_w24).sigma

open Classical in
theorem G25_w24_def : G25_w24 = (R20L_w24.hetGao baseR5 inp20_w24).sigma := by
  unfold G25_w24; rfl

open Classical in
theorem G25_w24_w :
    G25_w24.w .B = 6235145752679 ∧ G25_w24.w .N = 4104283285266 ∧
    G25_w24.w .A = 1075571742691 ∧ G25_w24.w .D = 1480224296122 ∧
    G25_w24.w .O = 446844487240 ∧ G25_w24.w .H = 446844487240 ∧ G25_w24.w .V = 446844487240 := by
  have hw := w_hetGao R20L_w24 baseR5 inp20_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp20_w24_fields
  have hJN : inp20_w24.J0_N.card = 11989251033 := by rw [fN]; exact sb20_w24_w.2.1
  have hJA : inp20_w24.J0_A.card = 3566036656 := by rw [fA]; exact sb20_w24_w.2.2.1
  have hJD : inp20_w24.J0_D.card = 2586910648 := by rw [fD]; exact sb20_w24_w.2.2.2.1
  have hHo : inp20_w24.JH_out.card = 5416543392 := by rw [fHo]; exact J20_w24_out_card
  have hHi : inp20_w24.JH_in.card = 12767711265 := by rw [fHi]; exact J20_w24_in_card
  have hVo : inp20_w24.JV_out.card = 5416543392 := by rw [fVo]; exact J20_w24_out_card
  have hVi : inp20_w24.JV_in.card = 12767711265 := by rw [fVi]; exact J20_w24_in_card
  have hL := R20L_w24_w
  have hR := baseR5_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [G25_w24_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

/-! ### Section 2: `R30L_w24`, `sb30_w24`, Exact `J30_w24_out_card`, and `R35_w24` -/

@[irreducible] def R30L_w24 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R20L_w24 R10A.sigma

theorem R30L_w24_def : R30L_w24 = s2aProd R20L_w24 R10A.sigma := by unfold R30L_w24; rfl

theorem R30L_w24_w :
    R30L_w24.w .B = 2278664381177281 ∧ R30L_w24.w .N = 1447569942446629 ∧
    R30L_w24.w .A = 575374380809592 ∧ R30L_w24.w .D = 420465893668548 ∧
    R30L_w24.w .O = 177038271018336 ∧ R30L_w24.w .H = 177038271018336 ∧ R30L_w24.w .V = 177038271018336 := by
  have hw := w_s2aProd R20L_w24 R10A.sigma
  have h1 := R20L_w24_w
  have h2 := R10A_sigma_w
  rw [h1.1, h1.2.1, h1.2.2.1, h1.2.2.2.1, h1.2.2.2.2.1, h1.2.2.2.2.2.1, h1.2.2.2.2.2.2,
      h2.1, h2.2.1, h2.2.2.1, h2.2.2.2.1, h2.2.2.2.2.1, h2.2.2.2.2.2.1, h2.2.2.2.2.2.2] at hw
  rw [R30L_w24_def]
  exact hw

theorem R30L_w24_N_eq :
    R30L_w24.P .N = prodSet (R20L_w24.P .N) X0_10 ∪ prodSet (R20L_w24.P .A ∪ R20L_w24.P .D) X1_10 := by
  rw [R30L_w24_def, (R10_P_map_prodSet R20L_w24 R10A.sigma).1, R10A_sigma_N_eq_X0, R10A_sigma_AD_eq_X1]

theorem R30L_w24_AD_eq :
    R30L_w24.P .A ∪ R30L_w24.P .D =
      prodSet (R20L_w24.P .A ∪ R20L_w24.P .D) X0_10 ∪ prodSet (R20L_w24.P .N) X1_10 := by
  rw [R30L_w24_def, (R10_P_map_prodSet R20L_w24 R10A.sigma).2.1, (R10_P_map_prodSet R20L_w24 R10A.sigma).2.2,
      R10A_sigma_N_eq_X0]
  have h1 : prodSet (R20L_w24.P .A) X0_10 ∪ prodSet (R20L_w24.P .N) (R10A.sigma.P .D) ∪
      (prodSet (R20L_w24.P .D) X0_10 ∪ prodSet (R20L_w24.P .N) (R10A.sigma.P .A)) =
      (prodSet (R20L_w24.P .A) X0_10 ∪ prodSet (R20L_w24.P .D) X0_10) ∪
      (prodSet (R20L_w24.P .N) (R10A.sigma.P .A) ∪ prodSet (R20L_w24.P .N) (R10A.sigma.P .D)) := by
    ext z; simp only [Finset.mem_union]; tauto
  rw [h1, ← prodSet_union_left, ← prodSet_union_right, R10A_sigma_AD_eq_X1]

open Classical in
@[irreducible] noncomputable def sb30_w24 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R20L_w24.hetGao R10A.sigma inp20_w24

open Classical in
theorem sb30_w24_def : sb30_w24 = R20L_w24.hetGao R10A.sigma inp20_w24 := by
  unfold sb30_w24; rfl

open Classical in
theorem sb30_w24_w :
    sb30_w24.w .B = 2278664381177281 ∧ sb30_w24.w .N = 1424343164947557 ∧
    sb30_w24.w .A = 590744726290264 ∧ sb30_w24.w .D = 429685452727972 ∧
    sb30_w24.w .O = 177038271018336 ∧ sb30_w24.w .H = 177038271018336 ∧ sb30_w24.w .V = 177038271018336 := by
  have hw := w_hetGao R20L_w24 R10A.sigma inp20_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp20_w24_fields
  have hJN : inp20_w24.J0_N.card = 11989251033 := by rw [fN]; exact sb20_w24_w.2.1
  have hJA : inp20_w24.J0_A.card = 3566036656 := by rw [fA]; exact sb20_w24_w.2.2.1
  have hJD : inp20_w24.J0_D.card = 2586910648 := by rw [fD]; exact sb20_w24_w.2.2.2.1
  have hHo : inp20_w24.JH_out.card = 5416543392 := by rw [fHo]; exact J20_w24_out_card
  have hHi : inp20_w24.JH_in.card = 12767711265 := by rw [fHi]; exact J20_w24_in_card
  have hVo : inp20_w24.JV_out.card = 5416543392 := by rw [fVo]; exact J20_w24_out_card
  have hVi : inp20_w24.JV_in.card = 12767711265 := by rw [fVi]; exact J20_w24_in_card
  have hL := R20L_w24_w
  have hR := R10A_sigma_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb30_w24_def]
  exact hw

open Classical in
theorem sb30_w24_OHV_eq :
    sb30_w24.P .O = R30L_w24.P .O ∧ sb30_w24.P .H = R30L_w24.P .H ∧ sb30_w24.P .V = R30L_w24.P .V := by
  rw [sb30_w24_def, R30L_w24_def]
  simp [s2aProd, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, s2aFam]

open Classical in
noncomputable def sig30Pi_w24 (w : Fin 30 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 30) (R30L_w24.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 30) (R30L_w24.P .A ∪ R30L_w24.P .D) w then 1 else 0)

theorem sig30Pi_w24_lt (w : Fin 30 → ZMod 7) : sig30Pi_w24 w < 4 := by
  dsimp only [sig30Pi_w24]; split_ifs <;> omega

private theorem idx30Of4_bit_eq_w24 (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    J10ppData.idx30Of4
      ((if a1 then 2 else 0) + (if a0 then 1 else 0))
      ((((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 2) &&& 3) =
    (if (a1 ∧ b3) ∨ (a0 ∧ b2) then 2 else 0) + (if (a0 ∧ b3) ∨ (a1 ∧ b2) then 1 else 0) := by
  by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [J10ppData.idx30Of4, ha1, ha0, hb3, hb2, hb1, hb0]

theorem idx30Of4_eq_sig30Pi_w24 (z : Fin 20 → ZMod 7) (x : Fin 10 → ZMod 7) :
    J10ppData.idx30Of4 (sig20Pi_w24 z) ((sig10Pi_w2b x >>> 2) &&& 3) =
      sig30Pi_w24 ((strongProdIsoAdd C7 20 10) (z, x)) := by
  classical
  have hn : inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, x)) ↔
      (inNbr (strongPowPi C7 20) (R20L_w24.P .N) z ∧ inNbr (strongPowPi C7 10) X0_10 x) ∨
      (inNbr (strongPowPi C7 20) (R20L_w24.P .A ∪ R20L_w24.P .D) z ∧ inNbr (strongPowPi C7 10) X1_10 x) := by
    rw [R30L_w24_N_eq, inNbr_union]
    change inNbr (strongPowPi C7 (20 + 10)) _ _ ∨ inNbr (strongPowPi C7 (20 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  have had : inNbr (strongPowPi C7 30) (R30L_w24.P .A ∪ R30L_w24.P .D)
        ((strongProdIsoAdd C7 20 10) (z, x)) ↔
      (inNbr (strongPowPi C7 20) (R20L_w24.P .A ∪ R20L_w24.P .D) z ∧ inNbr (strongPowPi C7 10) X0_10 x) ∨
      (inNbr (strongPowPi C7 20) (R20L_w24.P .N) z ∧ inNbr (strongPowPi C7 10) X1_10 x) := by
    rw [R30L_w24_AD_eq, inNbr_union]
    change inNbr (strongPowPi C7 (20 + 10)) _ _ ∨ inNbr (strongPowPi C7 (20 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  dsimp only [sig30Pi_w24, sig20Pi_w24, sig10Pi_w2b]
  rw [ite_congr (propext hn) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext had) (fun _ => rfl) (fun _ => rfl)]
  exact idx30Of4_bit_eq_w24 _ _ _ _ _ _

def T30_c21_w24_pi_iso :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10) ≃g strongPowPi C7 30 :=
  RelIso.trans (prodCongr T20_w24_pi_iso T10_T4_pi_iso) (strongProdIsoAdd C7 20 10)

def block30_c21_w24 (w : Letter × Letter × Letter) :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  (R10A.P w.1 ×ˢ R10A.P w.2.1) ×ˢ R10A.sigma.P w.2.2

theorem block30_c21_w24_indep (w : Letter × Letter × Letter) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (block30_c21_w24 w : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [block30_c21_w24]
  exact isIndepSet_strongProd (isIndepSet_strongProd (R10A.hindep w.1) (R10A.hindep w.2.1))
    (R10A.sigma.hindep w.2.2)

theorem block30_c21_w24_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
      (block30_c21_w24 u) (block30_c21_w24 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · refine sep_prod_left ?_
    rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact sep_prod_left (R10A.hsep u.1 v.1 h1)
    · exact sep_prod_right (R10A.hsep u.2.1 v.2.1 h2)
  · exact sep_prod_right (R10A.sigma.hsep u.2.2 v.2.2 h3)

private theorem biUnion_c21_w24_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      ((l.toFinset.biUnion block30_c21_w24) :
        Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block30_c21_w24_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block30_c21_w24_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_w24_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block30_c21_w24).card =
      (l.map fun w => R10A.w w.1 * R10A.w w.2.1 * R10A.sigma.w w.2.2).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w24 u) (rest.toFinset.biUnion block30_c21_w24) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w24_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block30_c21_w24, Finset.card_product, Finset.card_product, ih hs.2, List.map_cons, List.sum_cons]
    rfl

@[irreducible] def J30_w24_raw :
    Finset (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7)) :=
  C21List.toFinset.biUnion block30_c21_w24

theorem J30_w24_raw_def : J30_w24_raw = C21List.toFinset.biUnion block30_c21_w24 := by
  unfold J30_w24_raw; rfl

theorem J30_w24_raw_indep :
    ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10).IsIndepSet
      (J30_w24_raw : Set (((Fin 10 → ZMod 7) × (Fin 10 → ZMod 7)) × (Fin 10 → ZMod 7))) := by
  rw [J30_w24_raw_def]; exact biUnion_c21_w24_indep C21List C21List_sep_ok

theorem J30_w24_raw_card : J30_w24_raw.card = 2455957572166433 := by
  rw [J30_w24_raw_def, biUnion_c21_w24_card C21List C21List_sep_ok]
  have h10a := R10A_w
  have h10as := R10A_sigma_w
  have h10a_fn : ∀ l, R10A.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 16744 | .D => 12236
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10a.1, h10a.2.1, h10a.2.2.1, h10a.2.2.2.1, h10a.2.2.2.2.1, h10a.2.2.2.2.2.1, h10a.2.2.2.2.2.2]
  have h10as_fn : ∀ l, R10A.sigma.w l = match l with
      | .B => 129601 | .N => 105709 | .A => 12236 | .D => 16744
      | .O => 5152 | .H => 5152 | .V => 5152 := by
    intro l; cases l <;> simp [h10as.1, h10as.2.1, h10as.2.2.1, h10as.2.2.2.1, h10as.2.2.2.2.1, h10as.2.2.2.2.2.1, h10as.2.2.2.2.2.2]
  simp only [C21List, h10a_fn, h10as_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J30_w24 : Finset (Fin 30 → ZMod 7) :=
  J30_w24_raw.map T30_c21_w24_pi_iso.toEquiv.toEmbedding

theorem J30_w24_def : J30_w24 = J30_w24_raw.map T30_c21_w24_pi_iso.toEquiv.toEmbedding := by
  unfold J30_w24; rfl

theorem J30_w24_indep : (strongPowPi C7 30).IsIndepSet (J30_w24 : Set (Fin 30 → ZMod 7)) := by
  rw [J30_w24_def]; exact isIndepSet_map_iso T30_c21_w24_pi_iso J30_w24_raw_indep

theorem J30_w24_card : J30_w24.card = 2455957572166433 := by
  rw [J30_w24_def, Finset.card_map, J30_w24_raw_card]

open Classical in
noncomputable def J30_w24_out : Finset (Fin 30 → ZMod 7) :=
  J30_w24.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) w

open Classical in
@[irreducible] noncomputable def J30_w24_in : Finset (Fin 30 → ZMod 7) :=
  J30_w24 \ J30_w24_out

open Classical in
theorem J30_w24_out_indep : (strongPowPi C7 30).IsIndepSet (J30_w24_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_w24_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_w24_in_indep : (strongPowPi C7 30).IsIndepSet (J30_w24_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w24_in; exact isIndepSet_subset J30_w24_indep Finset.sdiff_subset

open Classical in
theorem J30_w24_out_sep_in : Sep (strongPowPi C7 30) J30_w24_out J30_w24_in := by
  unfold J30_w24_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_w24_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_w24_out_sep_R30LN : Sep (strongPowPi C7 30) J30_w24_out (R30L_w24.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem map_T30_c21_w24_block (w : Letter × Letter × Letter) :
    (block30_c21_w24 w).map T30_c21_w24_pi_iso.toEquiv.toEmbedding =
      prodSet (prodSet (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.1))
                       (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.1)))
              (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.2.sigma)) := by
  ext z
  simp only [block30_c21_w24, prodSet_def, Finset.mem_map, Finset.mem_product, Equiv.toEmbedding_apply,
    RelIso.coe_fn_toEquiv, Realisation.sigma]
  constructor
  · rintro ⟨⟨⟨a, b⟩, c⟩, ⟨⟨ha, hb⟩, hc⟩, rfl⟩
    refine ⟨((strongProdIsoAdd C7 10 10) (T10_T4_pi_iso a, T10_T4_pi_iso b), T10_T4_pi_iso c),
      ⟨⟨(T10_T4_pi_iso a, T10_T4_pi_iso b), ⟨⟨a, ha, rfl⟩, ⟨b, hb, rfl⟩⟩, rfl⟩, ⟨c, hc, rfl⟩⟩, ?_⟩
    rfl
  · rintro ⟨⟨ab', c'⟩, ⟨⟨⟨a', b'⟩, ⟨⟨a, ha, rfl⟩, ⟨b, hb, rfl⟩⟩, rfl⟩, ⟨c, hc, rfl⟩⟩, rfl⟩
    exact ⟨((a, b), c), ⟨⟨ha, hb⟩, hc⟩, rfl⟩

private def block30_w24_out_val (w : Letter × Letter × Letter) : ℕ :=
  J10ppData.countAvoid45
    (J10ppData.conv4 (d16_t4_R10A_w24 w.1) (J10ppData.proj15U (d16_t4_R10A_w24 w.2.1)))
    (J10ppData.proj15U (d16_t4_R10A_w24 w.2.2.sigma))

open Classical in
private theorem sum_block30_w24_out (w : Letter × Letter × Letter) :
    ∑ z ∈ (block30_c21_w24 w).map T30_c21_w24_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) z then 1 else 0) =
      block30_w24_out_val w := by
  rw [map_T30_c21_w24_block, block30_w24_out_val, eval_countAvoid45_U_w24]
  have h20 : ∀ h : ℕ → ℕ,
      ∑ z ∈ (prodSet (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.1))
                     (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.1)) : Finset (Fin 20 → ZMod 7)),
        h (sig20Pi_w24 z) =
      vec16Eval (J10ppData.conv4 (d16_t4_R10A_w24 w.1) (J10ppData.proj15U (d16_t4_R10A_w24 w.2.1))) h :=
    fun h => eval_conv4_20_prod_w24 (sum_T10A_T4_w2b_P_w24 w.1) (sum_T10A_T4_w2b_P_w24 w.2.1) h
  have hR : ∀ f : ℕ → ℕ, ∑ z ∈ R10A.P w.2.2.sigma, f (sig10Pi_w2b (T10_T4_pi_iso z)) =
      vec16Eval (d16_t4_R10A_w24 w.2.2.sigma) f := fun f => by
    simpa [Finset.sum_map] using sum_T10A_T4_w2b_P_w24 w.2.2.sigma f
  rw [prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
  change (∑ z ∈ (prodSet (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.1))
                         (Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.1)) : Finset (Fin 20 → ZMod 7)),
      ∑ x ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.2.sigma),
        (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, x)) then 1 else 0)) = _
  have h1 : ∀ z : Fin 20 → ZMod 7,
      ∑ x ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P w.2.2.sigma),
        (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, x)) then 1 else 0) =
      if sig20Pi_w24 z < 4 then
        vec16Eval (d16_t4_R10A_w24 w.2.2.sigma) fun sR =>
          if (((sig20Pi_w24 z >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
               sig20Pi_w24 z &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0
      else 0 := by
    intro z
    rw [if_pos (sig20Pi_w24_lt z), Finset.sum_map]
    have hs : ∀ x : Fin 10 → ZMod 7,
        (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, T10_T4_pi_iso.toRelEmbedding.toEmbedding x)) then 1 else 0) =
        (if (((sig20Pi_w24 z >>> 1) &&& 1 &&& ((((sig10Pi_w2b (T10_T4_pi_iso x) >>> 2) &&& 3) >>> 1) &&& 1) |||
              sig20Pi_w24 z &&& 1 &&& (((sig10Pi_w2b (T10_T4_pi_iso x) >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0) := by
      intro x
      change (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, T10_T4_pi_iso x)) then 1 else 0) = _
      have hid := congrArg (fun k => (k >>> 1 &&& 1)) (idx30Of4_eq_sig30Pi_w24 z (T10_T4_pi_iso x))
      have hs30 : ((sig30Pi_w24 ((strongProdIsoAdd C7 20 10) (z, T10_T4_pi_iso x)) >>> 1) &&& 1) =
          if inNbr (strongPowPi C7 30) (R30L_w24.P .N) ((strongProdIsoAdd C7 20 10) (z, T10_T4_pi_iso x)) then 1 else 0 := by
        dsimp only [sig30Pi_w24]; split_ifs <;> decide
      rw [hs30] at hid
      exact ite_congr (propext (avoid_bit_zero_iff_w24 _ _ hid)) (fun _ => rfl) (fun _ => rfl)
    simp_rw [hs]
    exact hR fun sR =>
      if (((sig20Pi_w24 z >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
           sig20Pi_w24 z &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact h20 fun u =>
    if u < 4 then
      vec16Eval (d16_t4_R10A_w24 w.2.2.sigma) fun sR =>
        if (((u >>> 1) &&& 1 &&& ((((sR >>> 2) &&& 3) >>> 1) &&& 1) |||
             u &&& 1 &&& (((sR >>> 2) &&& 3) &&& 1)) == 0) = true then 1 else 0
    else 0

open Classical in
private theorem biUnion_c21_w24_out_sum (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ w ∈ (l.toFinset.biUnion block30_c21_w24).map T30_c21_w24_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 30) (R30L_w24.P .N) w then 1 else 0) =
      (l.map block30_w24_out_val).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep ((strongPowPi C7 10 ⊠ strongPowPi C7 10) ⊠ strongPowPi C7 10)
        (block30_c21_w24 u) (rest.toFinset.biUnion block30_c21_w24) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block30_c21_w24_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        sum_block30_w24_out u, ih hs.2, List.map_cons, List.sum_cons]

private theorem j30_w24_eval_sum :
    (C21List.map block30_w24_out_val).sum = 841392805134096 := by
  decide

open Classical in
theorem J30_w24_out_card : J30_w24_out.card = 841392805134096 := by
  rw [J30_w24_out, Finset.card_filter, J30_w24_def, J30_w24_raw_def,
      biUnion_c21_w24_out_sum C21List C21List_sep_ok, j30_w24_eval_sum]

theorem J30_w24_in_card : J30_w24_in.card = 1614564767032337 := by
  classical
  unfold J30_w24_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_w24_out]; exact Finset.filter_subset _ _),
      J30_w24_card, J30_w24_out_card]

open Classical in
@[irreducible] noncomputable def inp30_w24 : HetLeftInput R30L_w24 :=
  HetLeftInput.ofSiblingAndParts R30L_w24 sb30_w24
    sb30_w24_OHV_eq.1 sb30_w24_OHV_eq.2.1 sb30_w24_OHV_eq.2.2
    J30_w24_out J30_w24_in J30_w24_out J30_w24_in
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30LN
    J30_w24_out_indep J30_w24_in_indep J30_w24_out_sep_in J30_w24_out_sep_R30LN

open Classical in
theorem inp30_w24_fields :
    inp30_w24.J0_N = sb30_w24.P .N ∧ inp30_w24.J0_A = sb30_w24.P .A ∧ inp30_w24.J0_D = sb30_w24.P .D ∧
    inp30_w24.JH_out = J30_w24_out ∧ inp30_w24.JH_in = J30_w24_in ∧
    inp30_w24.JV_out = J30_w24_out ∧ inp30_w24.JV_in = J30_w24_in := by
  unfold inp30_w24; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def R35_w24 : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_w24.hetGao baseR5 inp30_w24

open Classical in
theorem R35_w24_def : R35_w24 = R30L_w24.hetGao baseR5 inp30_w24 := by
  unfold R35_w24; rfl

open Classical in
theorem R35_w24_w :
    R35_w24.w .B = 833973957234294119 ∧ R35_w24.w .N = 496501175344147674 ∧
    R35_w24.w .A = 232198485808305770 ∧ R35_w24.w .D = 169035446352021387 ∧
    R35_w24.w .O = 68586882807477224 ∧ R35_w24.w .H = 68586882807477224 ∧ R35_w24.w .V = 68586882807477224 := by
  have hw := w_hetGao R30L_w24 baseR5 inp30_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_w24_fields
  have hJN : inp30_w24.J0_N.card = 1424343164947557 := by rw [fN]; exact sb30_w24_w.2.1
  have hJA : inp30_w24.J0_A.card = 590744726290264 := by rw [fA]; exact sb30_w24_w.2.2.1
  have hJD : inp30_w24.J0_D.card = 429685452727972 := by rw [fD]; exact sb30_w24_w.2.2.2.1
  have hHo : inp30_w24.JH_out.card = 841392805134096 := by rw [fHo]; exact J30_w24_out_card
  have hHi : inp30_w24.JH_in.card = 1614564767032337 := by rw [fHi]; exact J30_w24_in_card
  have hVo : inp30_w24.JV_out.card = 841392805134096 := by rw [fVo]; exact J30_w24_out_card
  have hVi : inp30_w24.JV_in.card = 1614564767032337 := by rw [fVi]; exact J30_w24_in_card
  have hL := R30L_w24_w
  have hR := baseR5_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R35_w24_def]
  exact hw

/-! ### Section 3: `R30L_w24` `15+15` Reassociation, `R45L_w24`, `sb45_w24`, and Exact `J45_w24_out_card` -/

@[irreducible] def R45L_w24 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30L_w24 R15_Ahet_w2b.sigma

theorem R45L_w24_def : R45L_w24 = s2aProd R30L_w24 R15_Ahet_w2b.sigma := by
  unfold R45L_w24; rfl

theorem R45L_w24_w :
    R45L_w24.w .B = 112070996835280771006055 ∧ R45L_w24.w .N = 65174587472298422531114 ∧
    R45L_w24.w .A = 32154575558842862764834 ∧ R45L_w24.w .D = 23454778489068215265315 ∧
    R45L_w24.w .O = 9875696205923459059080 ∧ R45L_w24.w .H = 9875696205923459059080 ∧
    R45L_w24.w .V = 9875696205923459059080 := by
  have hw := w_s2aProd R30L_w24 R15_Ahet_w2b.sigma
  have h1 := R30L_w24_w
  have h2 := R15_Ahet_w2b_sigma_w
  rw [h1.1, h1.2.1, h1.2.2.1, h1.2.2.2.1, h1.2.2.2.2.1, h1.2.2.2.2.2.1, h1.2.2.2.2.2.2,
      h2.1, h2.2.1, h2.2.2.1, h2.2.2.2.1, h2.2.2.2.2.1, h2.2.2.2.2.2.1, h2.2.2.2.2.2.2] at hw
  rw [R45L_w24_def]
  exact hw

theorem R45L_w24_N_eq :
    R45L_w24.P .N = prodSet (R30L_w24.P .N) (R15_Ahet_w2b.sigma.P .N) ∪
      prodSet (R30L_w24.P .A ∪ R30L_w24.P .D)
              (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) := by
  rw [R45L_w24_def]; exact (R10_P_map_prodSet R30L_w24 R15_Ahet_w2b.sigma).1

open Classical in
@[irreducible] noncomputable def sb45_w24 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w24.hetGao R15_Ahet_w2b.sigma inp30_w24

open Classical in
theorem sb45_w24_def : sb45_w24 = R30L_w24.hetGao R15_Ahet_w2b.sigma inp30_w24 := by
  unfold sb45_w24; rfl

open Classical in
theorem sb45_w24_w :
    sb45_w24.w .B = 112070996835280771006055 ∧ sb45_w24.w .N = 62172422377809599780958 ∧
    sb45_w24.w .A = 34063298328517139362330 ∧ sb45_w24.w .D = 24773624704835425115063 ∧
    sb45_w24.w .O = 9875696205923459059080 ∧ sb45_w24.w .H = 9875696205923459059080 ∧
    sb45_w24.w .V = 9875696205923459059080 := by
  have hw := w_hetGao R30L_w24 R15_Ahet_w2b.sigma inp30_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_w24_fields
  have hJN : inp30_w24.J0_N.card = 1424343164947557 := by rw [fN]; exact sb30_w24_w.2.1
  have hJA : inp30_w24.J0_A.card = 590744726290264 := by rw [fA]; exact sb30_w24_w.2.2.1
  have hJD : inp30_w24.J0_D.card = 429685452727972 := by rw [fD]; exact sb30_w24_w.2.2.2.1
  have hHo : inp30_w24.JH_out.card = 841392805134096 := by rw [fHo]; exact J30_w24_out_card
  have hHi : inp30_w24.JH_in.card = 1614564767032337 := by rw [fHi]; exact J30_w24_in_card
  have hVo : inp30_w24.JV_out.card = 841392805134096 := by rw [fVo]; exact J30_w24_out_card
  have hVi : inp30_w24.JV_in.card = 1614564767032337 := by rw [fVi]; exact J30_w24_in_card
  have hL := R30L_w24_w
  have hR := R15_Ahet_w2b_sigma_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [sb45_w24_def]
  exact hw

open Classical in
theorem sb45_w24_OHV_eq :
    sb45_w24.P .O = R45L_w24.P .O ∧ sb45_w24.P .H = R45L_w24.P .H ∧ sb45_w24.P .V = R45L_w24.P .V := by
  rw [sb45_w24_def, R45L_w24_def]
  simp [s2aProd, Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, s2aFam]

private theorem fin_append_val_w24 {m n : ℕ} (f : Fin m → ZMod 7) (g : Fin n → ZMod 7)
    (k : ℕ) (hk : k < m + n) :
    Fin.append f g ⟨k, hk⟩ = if h : k < m then f ⟨k, h⟩ else g ⟨k - m, by omega⟩ := by
  split_ifs with h
  · have hcast : (⟨k, hk⟩ : Fin (m + n)) = Fin.castAdd n ⟨k, h⟩ := Fin.ext rfl
    rw [hcast, Fin.append_left]
  · have hnat : (⟨k, hk⟩ : Fin (m + n)) = Fin.natAdd m ⟨k - m, by omega⟩ :=
      Fin.ext (by dsimp [Fin.natAdd]; omega)
    rw [hnat, Fin.append_right]

private theorem add30_assoc_w24 (a0 a1 a2 a3 a4 a5 : Fin 5 → ZMod 7) :
    (strongProdIsoAdd C7 15 15)
      ((strongProdIsoAdd C7 10 5) ((strongProdIsoAdd C7 5 5) (a0, a1), a2),
       (strongProdIsoAdd C7 10 5) ((strongProdIsoAdd C7 5 5) (a3, a4), a5)) =
    (strongProdIsoAdd C7 20 10)
      ((strongProdIsoAdd C7 10 10)
        ((strongProdIsoAdd C7 5 5) (a0, a1), (strongProdIsoAdd C7 5 5) (a2, a3)),
       (strongProdIsoAdd C7 5 5) (a4, a5)) := by
  ext ⟨k, hk⟩
  dsimp only [strongProdIsoAdd, RelIso.coe_fn_mk, Equiv.coe_fn_mk]
  simp only [fin_append_val_w24]
  split_ifs <;> first | omega | rfl

private theorem inNbr_X0_10_iff (a b : Fin 5 → ZMod 7) :
    inNbr (strongPowPi C7 10) X0_10 ((strongProdIsoAdd C7 5 5) (a, b)) ↔
      (inNbr (strongPowPi C7 5) (piSet5 tX05) a ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) b) ∨
      (inNbr (strongPowPi C7 5) (piSet5 tX15) a ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) b) := by
  rw [X0_10, inNbr_union]
  change inNbr (strongPowPi C7 (5 + 5)) _ _ ∨ inNbr (strongPowPi C7 (5 + 5)) _ _ ↔ _
  rw [inNbr_prodSet, inNbr_prodSet]

private theorem inNbr_X1_10_iff (a b : Fin 5 → ZMod 7) :
    inNbr (strongPowPi C7 10) X1_10 ((strongProdIsoAdd C7 5 5) (a, b)) ↔
      (inNbr (strongPowPi C7 5) (piSet5 tX05) a ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) b) ∨
      (inNbr (strongPowPi C7 5) (piSet5 tX15) a ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) b) := by
  rw [X1_10, inNbr_union]
  change inNbr (strongPowPi C7 (5 + 5)) _ _ ∨ inNbr (strongPowPi C7 (5 + 5)) _ _ ↔ _
  rw [inNbr_prodSet, inNbr_prodSet]

private theorem xor3_N_prop_w24 (a0 a1 b0 b1 c0 c1 : Prop) :
    (((a0 ∧ b0 ∨ a1 ∧ b1) ∧ c0) ∨ ((a0 ∧ b1 ∨ a1 ∧ b0) ∧ c1)) ↔
      ((a0 ∧ (b0 ∧ c0 ∨ b1 ∧ c1)) ∨ (a1 ∧ (b0 ∧ c1 ∨ b1 ∧ c0))) := by tauto

private theorem xor3_AD_prop_w24 (a0 a1 b0 b1 c0 c1 : Prop) :
    (((a0 ∧ b1 ∨ a1 ∧ b0) ∧ c0) ∨ ((a0 ∧ b0 ∨ a1 ∧ b1) ∧ c1)) ↔
      ((a1 ∧ (b0 ∧ c0 ∨ b1 ∧ c1)) ∨ (a0 ∧ (b0 ∧ c1 ∨ b1 ∧ c0))) := by tauto

private theorem xor_reassoc4_N_prop_w24 (A0 A1 B0 B1 C0 C1 D0 D1 : Prop) :
    (((A0 ∧ B0 ∨ A1 ∧ B1) ∧ (C0 ∧ D0 ∨ C1 ∧ D1)) ∨
     ((A1 ∧ B0 ∨ A0 ∧ B1) ∧ (C1 ∧ D0 ∨ C0 ∧ D1))) ↔
    ((((A0 ∧ (B0 ∧ C0 ∨ B1 ∧ C1) ∨ A1 ∧ (B0 ∧ C1 ∨ B1 ∧ C0)) ∧ D0) ∨
      ((A1 ∧ (B0 ∧ C0 ∨ B1 ∧ C1) ∨ A0 ∧ (B0 ∧ C1 ∨ B1 ∧ C0)) ∧ D1))) := by tauto

private theorem xor_reassoc4_AD_prop_w24 (A0 A1 B0 B1 C0 C1 D0 D1 : Prop) :
    (((A1 ∧ B0 ∨ A0 ∧ B1) ∧ (C0 ∧ D0 ∨ C1 ∧ D1)) ∨
     ((A0 ∧ B0 ∨ A1 ∧ B1) ∧ (C1 ∧ D0 ∨ C0 ∧ D1))) ↔
    ((((A1 ∧ (B0 ∧ C0 ∨ B1 ∧ C1) ∨ A0 ∧ (B0 ∧ C1 ∨ B1 ∧ C0)) ∧ D0) ∨
      ((A0 ∧ (B0 ∧ C0 ∨ B1 ∧ C1) ∨ A1 ∧ (B0 ∧ C1 ∨ B1 ∧ C0)) ∧ D1))) := by tauto

private theorem sig30Pi_w24_eq_idx30Of4 (z1 z2 : Fin 15 → ZMod 7) :
    J10ppData.idx30Of4 ((sig15Pi_w2b z1 >>> 2) &&& 3) ((sig15Pi_w2b z2 >>> 2) &&& 3) =
      sig30Pi_w24 ((strongProdIsoAdd C7 15 15) (z1, z2)) := by
  classical
  rcases (strongProdIsoAdd C7 10 5).surjective z1 with ⟨⟨u01, a2⟩, hz1⟩
  rcases (strongProdIsoAdd C7 5 5).surjective u01 with ⟨⟨a0, a1⟩, hu01⟩
  rcases (strongProdIsoAdd C7 10 5).surjective z2 with ⟨⟨u34, a5⟩, hz2⟩
  rcases (strongProdIsoAdd C7 5 5).surjective u34 with ⟨⟨a3, a4⟩, hu34⟩
  subst hz1; subst hu01; subst hz2; subst hu34
  rw [add30_assoc_w24 a0 a1 a2 a3 a4 a5]
  set u01 := (strongProdIsoAdd C7 5 5) (a0, a1)
  set u23 := (strongProdIsoAdd C7 5 5) (a2, a3)
  set u34 := (strongProdIsoAdd C7 5 5) (a3, a4)
  set u45 := (strongProdIsoAdd C7 5 5) (a4, a5)
  have hL0 : inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u01, a2)) ↔
      (inNbr (strongPowPi C7 10) X0_10 u01 ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) a2) ∨
      (inNbr (strongPowPi C7 10) X1_10 u01 ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) a2) := by
    rw [R15_AX_N_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5)]
  have hL1 : inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u01, a2)) ↔
      (inNbr (strongPowPi C7 10) X1_10 u01 ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) a2) ∨
      (inNbr (strongPowPi C7 10) X0_10 u01 ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) a2) := by
    rw [R15_AX_AD_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5)]
  have hR0 : inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u34, a5)) ↔
      (inNbr (strongPowPi C7 5) (piSet5 tX05) a3 ∧ inNbr (strongPowPi C7 10) X0_10 u45) ∨
      (inNbr (strongPowPi C7 5) (piSet5 tX15) a3 ∧ inNbr (strongPowPi C7 10) X1_10 u45) := by
    rw [R15_AX_N_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        inNbr_X0_10_iff a3 a4, inNbr_X1_10_iff a3 a4, inNbr_X0_10_iff a4 a5, inNbr_X1_10_iff a4 a5]
    exact xor3_N_prop_w24 _ _ _ _ _ _
  have hR1 : inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u34, a5)) ↔
      (inNbr (strongPowPi C7 5) (piSet5 tX15) a3 ∧ inNbr (strongPowPi C7 10) X0_10 u45) ∨
      (inNbr (strongPowPi C7 5) (piSet5 tX05) a3 ∧ inNbr (strongPowPi C7 10) X1_10 u45) := by
    rw [R15_AX_AD_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        inNbr_X0_10_iff a3 a4, inNbr_X1_10_iff a3 a4, inNbr_X0_10_iff a4 a5, inNbr_X1_10_iff a4 a5]
    exact xor3_AD_prop_w24 _ _ _ _ _ _
  have hN30 : inNbr (strongPowPi C7 30) (R30L_w24.P .N)
        ((strongProdIsoAdd C7 20 10) ((strongProdIsoAdd C7 10 10) (u01, u23), u45)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u01, a2)) ∧
       inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u34, a5))) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u01, a2)) ∧
       inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u34, a5))) := by
    rw [R30L_w24_N_eq, inNbr_union]
    change inNbr (strongPowPi C7 (20 + 10)) _ _ ∨ inNbr (strongPowPi C7 (20 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet, R20L_w24_N_eq, R20L_w24_AD_eq, inNbr_union, inNbr_union]
    change (inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _) ∧ _ ∨
        (inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _) ∧ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet, inNbr_prodSet, inNbr_prodSet,
        hL0, hL1, hR0, hR1, inNbr_X0_10_iff a2 a3, inNbr_X1_10_iff a2 a3]
    exact (xor_reassoc4_N_prop_w24 _ _ _ _ _ _ _ _).symm
  have hAD30 : inNbr (strongPowPi C7 30) (R30L_w24.P .A ∪ R30L_w24.P .D)
        ((strongProdIsoAdd C7 20 10) ((strongProdIsoAdd C7 10 10) (u01, u23), u45)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u01, a2)) ∧
       inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u34, a5))) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (u01, a2)) ∧
       inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (u34, a5))) := by
    rw [R30L_w24_AD_eq, inNbr_union]
    change inNbr (strongPowPi C7 (20 + 10)) _ _ ∨ inNbr (strongPowPi C7 (20 + 10)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet, R20L_w24_AD_eq, R20L_w24_N_eq, inNbr_union, inNbr_union]
    change (inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _) ∧ _ ∨
        (inNbr (strongPowPi C7 (10 + 10)) _ _ ∨ inNbr (strongPowPi C7 (10 + 10)) _ _) ∧ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet, inNbr_prodSet, inNbr_prodSet,
        hL0, hL1, hR0, hR1, inNbr_X0_10_iff a2 a3, inNbr_X1_10_iff a2 a3]
    exact (xor_reassoc4_AD_prop_w24 _ _ _ _ _ _ _ _).symm
  dsimp only [sig30Pi_w24, sig15Pi_w2b]
  rw [ite_congr (propext hN30) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hAD30) (fun _ => rfl) (fun _ => rfl)]
  exact idx20Of4_bit_eq_w24 _ _ _ _ _ _ _ _

private theorem eval_conv4_30_15x15_prod_w24 {A B : Finset (Fin 15 → ZMod 7)} {dA dB : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig15Pi_w2b z) = vec16Eval dA h)
    (hB : ∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig15Pi_w2b x) = vec16Eval dB h)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A B, g (sig30Pi_w24 w) = vec16Eval (J10ppData.conv4 dA (J10ppData.proj15U dB)) g := by
  rw [eval_conv4_UU_w24, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ B, g (sig30Pi_w24 ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
      vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) ((sR >>> 2) &&& 3)) := by
    intro z
    have hs : ∀ x, g (sig30Pi_w24 ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
        g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) ((sig15Pi_w2b x >>> 2) &&& 3)) :=
      fun x => congrArg g (sig30Pi_w24_eq_idx30Of4 z x).symm
    simp_rw [hs]
    exact hB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) ((sR >>> 2) &&& 3))
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact hA fun sL => vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) ((sR >>> 2) &&& 3))

def T30_w24_444_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  RelIso.trans (strongProdIsoAdd C7 15 15).symm
    (RelIso.trans (prodCongr T15_444_pi_iso T15_444_pi_iso) (strongProdIsoAdd C7 15 15))

def T45_w24_pi_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  RelIso.trans (strongProdIsoAdd C7 30 15).symm
    (RelIso.trans (prodCongr T30_w24_444_pi_iso T15_5532_swap_pi_iso) (strongProdIsoAdd C7 30 15))

@[irreducible] def J45_w24 : Finset (Fin 45 → ZMod 7) :=
  J45_w23_raw.map T45_w24_pi_iso.toEquiv.toEmbedding

theorem J45_w24_def : J45_w24 = J45_w23_raw.map T45_w24_pi_iso.toEquiv.toEmbedding := by
  unfold J45_w24; rfl

theorem J45_w24_indep : (strongPowPi C7 45).IsIndepSet (J45_w24 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w24_def]; exact isIndepSet_map_iso T45_w24_pi_iso J45_w23_raw_indep

theorem J45_w24_card : J45_w24.card = 121977107319906017802671 := by
  rw [J45_w24_def, Finset.card_map, J45_w23_raw_card]

open Classical in
noncomputable def J45_w24_out : Finset (Fin 45 → ZMod 7) :=
  J45_w24.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) w

open Classical in
@[irreducible] noncomputable def J45_w24_in : Finset (Fin 45 → ZMod 7) :=
  J45_w24 \ J45_w24_out

open Classical in
theorem J45_w24_out_indep : (strongPowPi C7 45).IsIndepSet (J45_w24_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_w24_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_w24_in_indep : (strongPowPi C7 45).IsIndepSet (J45_w24_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_w24_in; exact isIndepSet_subset J45_w24_indep Finset.sdiff_subset

open Classical in
theorem J45_w24_out_sep_in : Sep (strongPowPi C7 45) J45_w24_out J45_w24_in := by
  unfold J45_w24_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_w24_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_w24_out_sep_R45LN : Sep (strongPowPi C7 45) J45_w24_out (R45L_w24.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem avoid45_bit_eq_w24 (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    (((((if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 1 &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 1 &&& 1) |||
      (((if a1 then 2 else 0) + (if a0 then 1 else 0)) &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 1)) == 0) = true ↔
      ¬((a1 ∧ b1) ∨ (a0 ∧ b0)) := by
  by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [ha1, ha0, hb3, hb2, hb1, hb0]

private def block45_w24_out_val (w : Letter × Letter × Letter) : ℕ :=
  J10ppData.countAvoid45
    (J10ppData.conv4 (d15JJ_444Vec w.1) (J10ppData.proj15U (d15JJ_444Vec (Letter.sigma w.2.1))))
    (d15JJ_5532_swapVec (Letter.sigma w.2.2))

open Classical in
private theorem eval_block45_avoid_w24 (w : Letter × Letter × Letter) :
    ∑ x ∈ Finset.map T45_w24_pi_iso.toEquiv.toEmbedding (block45_c21_w23 w),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) x then 1 else 0) =
      block45_w24_out_val w := by
  have hmap45 : Finset.map T45_w24_pi_iso.toEquiv.toEmbedding (block45_c21_w23 w) =
      prodSet (prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                       (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1))))
              (Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))) := by
    have heq_map : ∀ (e : strongPowPi C7 15 ≃g strongPowPi C7 15) (A : Finset (Fin 15 → ZMod 7)),
        Finset.map e.toEquiv.toEmbedding A = Finset.map e.toRelEmbedding.toEmbedding A := by
      intro e A; ext x; simp
    rw [block45_c21_w23, T45_w24_pi_iso, prodSet_map_iso T30_w24_444_pi_iso T15_5532_swap_pi_iso,
        heq_map T15_5532_swap_pi_iso]
    congr 1
    rw [T30_w24_444_pi_iso, prodSet_map_iso T15_444_pi_iso T15_444_pi_iso,
        heq_map T15_444_pi_iso, heq_map T15_444_pi_iso]
    rfl
  rw [hmap45, block45_w24_out_val]
  have hA : ∀ h : ℕ → ℕ,
      ∑ z ∈ prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                    (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1))),
        h (sig30Pi_w24 z) =
      vec16Eval (J10ppData.conv4 (d15JJ_444Vec w.1) (J10ppData.proj15U (d15JJ_444Vec (Letter.sigma w.2.1)))) h :=
    fun h => eval_conv4_30_15x15_prod_w24
      (sum_T15_JJ_444_P w.1) (sum_T15_JJ_444_P (Letter.sigma w.2.1)) h
  have hB : ∀ h : ℕ → ℕ,
      ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
        h (sig15Pi_w2b x) = vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) h :=
    sum_T15_JJ_5532_swap_P (Letter.sigma w.2.2)
  rw [prodSet_def, Finset.sum_map, Finset.sum_product, countAvoid45_eq_pp]
  simp only [Equiv.toEmbedding_apply]
  have hbit : ∀ (z : Fin 30 → ZMod 7) (x : Fin 15 → ZMod 7),
      (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) then 1 else 0) =
      if ((sig30Pi_w24 z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
           sig30Pi_w24 z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0 := by
    intro z x
    have hn : inNbr (strongPowPi C7 45) (R45L_w24.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) ↔
        (inNbr (strongPowPi C7 30) (R30L_w24.P .N) z ∧
         inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) x) ∨
        (inNbr (strongPowPi C7 30) (R30L_w24.P .A ∪ R30L_w24.P .D) z ∧
         inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) x) := by
      rw [R45L_w24_N_eq, inNbr_union, inNbr_prodSet (dL := 30) (dR := 15), inNbr_prodSet (dL := 30) (dR := 15)]
    rw [ite_congr (propext (not_congr hn)) (fun _ => rfl) (fun _ => rfl)]
    symm
    exact ite_congr (propext (avoid45_bit_eq_w24 _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
  have hinner : ∀ z : Fin 30 → ZMod 7,
      ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) ((strongProdIsoAdd C7 30 15).toEquiv (z, x)) then 1 else 0) =
      if sig30Pi_w24 z < 4 then
        vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) fun sR =>
          if ((sig30Pi_w24 z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
               sig30Pi_w24 z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
      else 0 := by
    intro z
    rw [if_pos (sig30Pi_w24_lt z)]
    have hb : ∀ x, (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) ((strongProdIsoAdd C7 30 15).toEquiv (z, x)) then 1 else 0) =
        if ((sig30Pi_w24 z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
             sig30Pi_w24 z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0 := fun x => hbit z x
    simp_rw [hb]
    exact hB fun sR =>
      if ((sig30Pi_w24 z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) ||| sig30Pi_w24 z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun z _ => hinner z]
  symm
  rw [← hA fun u => if u < 4 then
    vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.2)) fun sR =>
      if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) ||| u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
    else 0]

open Classical in
private theorem sum_biUnion_c21_avoid_w24 (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ w ∈ (l.toFinset.biUnion block45_c21_w23).map T45_w24_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) w then 1 else 0) =
      (l.map block45_w24_out_val).sum := by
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
        eval_block45_avoid_w24 u, ih hs.2, List.map_cons, List.sum_cons]

private theorem c21_w24_j45_0_eq : block45_w24_out_val (.B, .B, .B) = 44275761260200960733710 := by decide
private theorem c21_w24_j45_1_eq : block45_w24_out_val (.B, .A, .V) = 14989121618187818532 := by decide
private theorem c21_w24_j45_2_eq : block45_w24_out_val (.B, .D, .H) = 0 := by decide
private theorem c21_w24_j45_3_eq : block45_w24_out_val (.N, .N, .H) = 58658000501408561568 := by decide
private theorem c21_w24_j45_4_eq : block45_w24_out_val (.N, .H, .N) = 58551339160508866560 := by decide
private theorem c21_w24_j45_5_eq : block45_w24_out_val (.N, .H, .A) = 1708774919107557888 := by decide
private theorem c21_w24_j45_6_eq : block45_w24_out_val (.N, .V, .D) = 1708797230917137408 := by decide
private theorem c21_w24_j45_7_eq : block45_w24_out_val (.A, .N, .V) = 0 := by decide
private theorem c21_w24_j45_8_eq : block45_w24_out_val (.A, .H, .A) = 0 := by decide
private theorem c21_w24_j45_9_eq : block45_w24_out_val (.A, .V, .N) = 0 := by decide
private theorem c21_w24_j45_10_eq : block45_w24_out_val (.A, .V, .D) = 0 := by decide
private theorem c21_w24_j45_11_eq : block45_w24_out_val (.D, .N, .H) = 3424232697914598864 := by decide
private theorem c21_w24_j45_12_eq : block45_w24_out_val (.D, .H, .B) = 14969669425848003264 := by decide
private theorem c21_w24_j45_13_eq : block45_w24_out_val (.H, .B, .A) = 7482572596898691696 := by decide
private theorem c21_w24_j45_14_eq : block45_w24_out_val (.H, .A, .N) = 3418019571075095040 := by decide
private theorem c21_w24_j45_15_eq : block45_w24_out_val (.H, .A, .D) = 99756613474808448 := by decide
private theorem c21_w24_j45_16_eq : block45_w24_out_val (.H, .H, .V) = 595322718421932672 := by decide
private theorem c21_w24_j45_17_eq : block45_w24_out_val (.V, .N, .N) = 58551339160508866560 := by decide
private theorem c21_w24_j45_18_eq : block45_w24_out_val (.V, .N, .D) = 1708797230917137408 := by decide
private theorem c21_w24_j45_19_eq : block45_w24_out_val (.V, .D, .N) = 0 := by decide
private theorem c21_w24_j45_20_eq : block45_w24_out_val (.V, .D, .D) = 0 := by decide

open Classical in
theorem J45_w24_out_card : J45_w24_out.card = 44501627003646149809618 := by
  rw [J45_w24_out, Finset.card_filter, J45_w24_def, J45_w23_raw_def,
      sum_biUnion_c21_avoid_w24 C21List C21List_sep_ok]
  dsimp only [C21List, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [c21_w24_j45_0_eq, c21_w24_j45_1_eq, c21_w24_j45_2_eq, c21_w24_j45_3_eq, c21_w24_j45_4_eq,
      c21_w24_j45_5_eq, c21_w24_j45_6_eq, c21_w24_j45_7_eq, c21_w24_j45_8_eq, c21_w24_j45_9_eq,
      c21_w24_j45_10_eq, c21_w24_j45_11_eq, c21_w24_j45_12_eq, c21_w24_j45_13_eq, c21_w24_j45_14_eq,
      c21_w24_j45_15_eq, c21_w24_j45_16_eq, c21_w24_j45_17_eq, c21_w24_j45_18_eq, c21_w24_j45_19_eq,
      c21_w24_j45_20_eq]
  rfl

theorem J45_w24_in_card : J45_w24_in.card = 77475480316259867993053 := by
  classical
  unfold J45_w24_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_w24_out]; exact Finset.filter_subset _ _),
      J45_w24_card, J45_w24_out_card]

open Classical in
@[irreducible] noncomputable def inp45_w24 : HetLeftInput R45L_w24 :=
  HetLeftInput.ofSiblingAndParts R45L_w24 sb45_w24
    sb45_w24_OHV_eq.1 sb45_w24_OHV_eq.2.1 sb45_w24_OHV_eq.2.2
    J45_w24_out J45_w24_in J45_w24_out J45_w24_in
    J45_w24_out_indep J45_w24_in_indep J45_w24_out_sep_in J45_w24_out_sep_R45LN
    J45_w24_out_indep J45_w24_in_indep J45_w24_out_sep_in J45_w24_out_sep_R45LN

open Classical in
theorem inp45_w24_fields :
    inp45_w24.J0_N = sb45_w24.P .N ∧ inp45_w24.J0_A = sb45_w24.P .A ∧ inp45_w24.J0_D = sb45_w24.P .D ∧
    inp45_w24.JH_out = J45_w24_out ∧ inp45_w24.JH_in = J45_w24_in ∧
    inp45_w24.JV_out = J45_w24_out ∧ inp45_w24.JV_in = J45_w24_in := by
  unfold inp45_w24; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

/-! ### Section 4: `R60_w24`, `R70_w24`, `R165_w24` (`S₃b`), `m330Card_w24`, and Main Bound -/

open Classical in
@[irreducible] noncomputable def R60_w24 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w24.hetGao R15_JJ_w2b.sigma inp45_w24).sigma

open Classical in
theorem R60_w24_def : R60_w24 = (R45L_w24.hetGao R15_JJ_w2b.sigma inp45_w24).sigma := by
  unfold R60_w24; rfl

open Classical in
theorem R60_w24_w :
    R60_w24.w .B = 5545370314951641176680654069729 ∧
    R60_w24.w .N = 2823223858268926064537266245894 ∧
    R60_w24.w .A = 1337046516226813498352433657685 ∧
    R60_w24.w .D = 1835376549626401415630860589414 ∧
    R60_w24.w .O = 511605046170089332407672864864 ∧
    R60_w24.w .H = 511605046170089332407672864864 ∧
    R60_w24.w .V = 511605046170089332407672864864 := by
  have hw := w_hetGao R45L_w24 R15_JJ_w2b.sigma inp45_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_w24_fields
  have hJN : inp45_w24.J0_N.card = 62172422377809599780958 := by rw [fN]; exact sb45_w24_w.2.1
  have hJA : inp45_w24.J0_A.card = 34063298328517139362330 := by rw [fA]; exact sb45_w24_w.2.2.1
  have hJD : inp45_w24.J0_D.card = 24773624704835425115063 := by rw [fD]; exact sb45_w24_w.2.2.2.1
  have hHo : inp45_w24.JH_out.card = 44501627003646149809618 := by rw [fHo]; exact J45_w24_out_card
  have hHi : inp45_w24.JH_in.card = 77475480316259867993053 := by rw [fHi]; exact J45_w24_in_card
  have hVo : inp45_w24.JV_out.card = 44501627003646149809618 := by rw [fVo]; exact J45_w24_out_card
  have hVi : inp45_w24.JV_in.card = 77475480316259867993053 := by rw [fVi]; exact J45_w24_in_card
  have hL := R45L_w24_w
  have hR := R15_JJ_w2b_sigma_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R60_w24_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def R70_w24 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w24.hetGao G25_w24 inp45_w24).sigma

open Classical in
theorem R70_w24_def : R70_w24 = (R45L_w24.hetGao G25_w24 inp45_w24).sigma := by
  unfold R70_w24; rfl

open Classical in
theorem R70_w24_w :
    R70_w24.w .B = 748867998454908743782209446347342145 ∧
    R70_w24.w .N = 368910315986394223637363392717468262 ∧
    R70_w24.w .A = 185008411171090772187622123594087381 ∧
    R70_w24.w .D = 254486514288611800327865650435270246 ∧
    R70_w24.w .O = 69655559988474222516516009863500640 ∧
    R70_w24.w .H = 69655559988474222516516009863500640 ∧
    R70_w24.w .V = 69655559988474222516516009863500640 := by
  have hw := w_hetGao R45L_w24 G25_w24 inp45_w24
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_w24_fields
  have hJN : inp45_w24.J0_N.card = 62172422377809599780958 := by rw [fN]; exact sb45_w24_w.2.1
  have hJA : inp45_w24.J0_A.card = 34063298328517139362330 := by rw [fA]; exact sb45_w24_w.2.2.1
  have hJD : inp45_w24.J0_D.card = 24773624704835425115063 := by rw [fD]; exact sb45_w24_w.2.2.2.1
  have hHo : inp45_w24.JH_out.card = 44501627003646149809618 := by rw [fHo]; exact J45_w24_out_card
  have hHi : inp45_w24.JH_in.card = 77475480316259867993053 := by rw [fHi]; exact J45_w24_in_card
  have hVo : inp45_w24.JV_out.card = 44501627003646149809618 := by rw [fVo]; exact J45_w24_out_card
  have hVi : inp45_w24.JV_in.card = 77475480316259867993053 := by rw [fVi]; exact J45_w24_in_card
  have hL := R45L_w24_w
  have hR := G25_w24_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R70_w24_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

private def strongPowPiCast_w24 {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi C7 d₁ ≃g strongPowPi C7 d₂ where
  toEquiv := Equiv.piCongrLeft' (fun _ => ZMod 7) (Fin.castOrderIso h).toEquiv
  map_rel_iff' := by
    intro x y
    simp only [strongPowPi_adj, ne_eq, Equiv.piCongrLeft'_apply]
    constructor
    · rintro ⟨hne, hadj⟩
      refine ⟨fun heq => hne (by subst heq; rfl), fun i => ?_⟩
      simpa [Fin.castOrderIso] using hadj ((Fin.castOrderIso h) i)
    · rintro ⟨hne, hadj⟩
      refine ⟨fun heq => hne ?_, fun j => ?_⟩
      · ext i
        simpa using congrFun heq ((Fin.castOrderIso h) i)
      · exact hadj ((Fin.castOrderIso h).symm j)

private def e165_w24 : Fin 3 → ℕ := ![35, 70, 60]

private theorem sum_e165_w24 : (∑ i : Fin 3, e165_w24 i) = 165 := by decide

open Classical in
private noncomputable def R3_165_w24 :
    ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w24 i))
  | ⟨0, _⟩ => R35_w24
  | ⟨1, _⟩ => R70_w24
  | ⟨2, _⟩ => R60_w24

open Classical in
@[irreducible] noncomputable def R165_w24 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w24 R3_165_w24 BPZTables.S3b).mapIso (strongPowPiCast_w24 sum_e165_w24)

open Classical in
theorem R165_w24_def :
    R165_w24 = (Realisation.multiSubst e165_w24 R3_165_w24 BPZTables.S3b).mapIso (strongPowPiCast_w24 sum_e165_w24) := by
  unfold R165_w24; rfl

open Classical in
theorem R165_w24_w :
    R165_w24.w .B = 4255276524416254609697986345920025785916930690972020941107949073970396916366475625167 ∧
    R165_w24.w .N = 885612457683209394665193361800103507076564712132755277872768877581520912701841066856 ∧
    R165_w24.w .A = 1764330473680960975463197849533252652666037896625502816515559413382759706531183971416 ∧
    R165_w24.w .D = 1772844953491569210604555288670020822096174703020570905048456821913837936711181825839 ∧
    R165_w24.w .O = 0 ∧
    R165_w24.w .H = 265224933473019519905032903713435217442453980844906120041936712784088908370476717984 ∧
    R165_w24.w .V = 265224933473019519905032903713435217442453980844906120041936712784088908370476717984 := by
  have hw35 := R35_w24_w
  have hw70 := R70_w24_w
  have hw60 := R60_w24_w
  have h35_fn : ∀ l, (R3_165_w24 0).w l = match l with
      | .B => 833973957234294119 | .N => 496501175344147674
      | .A => 232198485808305770 | .D => 169035446352021387
      | .O => 68586882807477224 | .H => 68586882807477224 | .V => 68586882807477224 := by
    intro l; change R35_w24.w l = _; cases l <;>
      simp [hw35.1, hw35.2.1, hw35.2.2.1, hw35.2.2.2.1, hw35.2.2.2.2.1, hw35.2.2.2.2.2.1, hw35.2.2.2.2.2.2]
  have h70_fn : ∀ l, (R3_165_w24 1).w l = match l with
      | .B => 748867998454908743782209446347342145 | .N => 368910315986394223637363392717468262
      | .A => 185008411171090772187622123594087381 | .D => 254486514288611800327865650435270246
      | .O => 69655559988474222516516009863500640 | .H => 69655559988474222516516009863500640
      | .V => 69655559988474222516516009863500640 := by
    intro l; change R70_w24.w l = _; cases l <;>
      simp [hw70.1, hw70.2.1, hw70.2.2.1, hw70.2.2.2.1, hw70.2.2.2.2.1, hw70.2.2.2.2.2.1, hw70.2.2.2.2.2.2]
  have h60_fn : ∀ l, (R3_165_w24 2).w l = match l with
      | .B => 5545370314951641176680654069729 | .N => 2823223858268926064537266245894
      | .A => 1337046516226813498352433657685 | .D => 1835376549626401415630860589414
      | .O => 511605046170089332407672864864 | .H => 511605046170089332407672864864
      | .V => 511605046170089332407672864864 := by
    intro l; change R60_w24.w l = _; cases l <;>
      simp [hw60.1, hw60.2.1, hw60.2.2.1, hw60.2.2.2.1, hw60.2.2.2.2.1, hw60.2.2.2.2.2.1, hw60.2.2.2.2.2.2]
  have hprod : ∀ a : Letter, R165_w24.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w24 0).w (x 0) * (R3_165_w24 1).w (x 1) * (R3_165_w24 2).w (x 2)).sum := by
    intro a
    rw [R165_w24_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w24 R3_165_w24 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w24 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w24 : (∑ i : Fin 2, e330_w24 i) = 330 := by decide

def m330Card_w24 : ℕ :=
  20453445544300360007285719374153145857003492931217006085883290868819231705519408019333146625267534565071742941315437960290454142764578162360976023126677221829159399522337

open Classical in
theorem m330Card_w24_le_pi : m330Card_w24 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w24 (fun _ => R165_w24) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w24.w (x i)).sum = m330Card_w24 := by
    have hr := R165_w24_w
    have hr_fn : ∀ l, R165_w24.w l = match l with
        | .B => 4255276524416254609697986345920025785916930690972020941107949073970396916366475625167
        | .N => 885612457683209394665193361800103507076564712132755277872768877581520912701841066856
        | .A => 1764330473680960975463197849533252652666037896625502816515559413382759706531183971416
        | .D => 1772844953491569210604555288670020822096174703020570905048456821913837936711181825839
        | .O => 0
        | .H => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984
        | .V => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w24.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4255276524416254609697986345920025785916930690972020941107949073970396916366475625167
          | .N => 885612457683209394665193361800103507076564712132755277872768877581520912701841066856
          | .A => 1764330473680960975463197849533252652666037896625502816515559413382759706531183971416
          | .D => 1772844953491569210604555288670020822096174703020570905048456821913837936711181825839
          | .O => 0
          | .H => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984
          | .V => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984
          ) * (match x 1 with
          | .B => 4255276524416254609697986345920025785916930690972020941107949073970396916366475625167
          | .N => 885612457683209394665193361800103507076564712132755277872768877581520912701841066856
          | .A => 1764330473680960975463197849533252652666037896625502816515559413382759706531183971416
          | .D => 1772844953491569210604555288670020822096174703020570905048456821913837936711181825839
          | .O => 0
          | .H => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984
          | .V => 265224933473019519905032903713435217442453980844906120041936712784088908370476717984
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w24]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w24 sum_e330_w24)))

theorem c7_lower_w24_card :
    m330Card_w24 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w24_le_pi

def c7_lower_num_w24 : ℕ := 3258839177505738
def c7_lower_den_w24 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w24_pow_le :
    c7_lower_num_w24 ^ 330 ≤ c7_lower_den_w24 ^ 330 * m330Card_w24 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w24 :
    (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w24 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w24_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w24_pow_le

set_option exponentiation.threshold 4096 in
theorem c7_lower_w24_sharp :
    c7_lower_den_w24 ^ 330 * m330Card_w24 < (c7_lower_num_w24 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

theorem c7_lower_w24_gt_w23 :
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) <
      (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) := by
  norm_num [c7_lower_num_w23, c7_lower_den_w23, c7_lower_num_w24, c7_lower_den_w24]

theorem c7_lower_w24_tight :
    (3258839177505738 : ℝ) / (1000000000000000 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) < (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) ∧
    c7_lower_den_w24 ^ 330 * m330Card_w24 < (c7_lower_num_w24 + 1) ^ 330 :=
  ⟨shannon_capacity_c7_lower_w24, c7_lower_w24_gt_w23, c7_lower_w24_sharp⟩

end ShannonC7
