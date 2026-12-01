/-
  Pure-kernel Lean 4 certification of the Wave 25 (`d = 330`) asymptotic lower bound upgrading
  `J45` over Wave 24 via cross-slot permutation `(w.1, w.2.2.sigma, w.2.1.sigma)` on `C21List`
  (`J45_w25_out = 44,507,301,201,847,525,884,338` under `(T15_444, T15_444, T15_5532_swap)`)
  against `R45L_w24`, with ZERO new trie tables and ZERO new `Vec16` tables:
    `3258839180620259 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.Wave24Lower

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Section 1: Cross-Slot Swapped `J45_w25_raw`, `J45_w25`, Independence & Cardinality -/

def block45_c21_w25 (w : Letter × Letter × Letter) : Finset (Fin 45 → ZMod 7) :=
  prodSet (prodSet (R15_JJ_w2b.P w.1) (R15_JJ_w2b.sigma.P w.2.2)) (R15_JJ_w2b.sigma.P w.2.1)

theorem block45_c21_w25_indep (w : Letter × Letter × Letter) :
    (strongPowPi C7 45).IsIndepSet (block45_c21_w25 w : Set (Fin 45 → ZMod 7)) := by
  rw [block45_c21_w25, prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 30 15)
    (isIndepSet_strongProd
      (by rw [prodSet_def]
          exact isIndepSet_map_iso (strongProdIsoAdd C7 15 15)
            (isIndepSet_strongProd (R15_JJ_w2b.hindep w.1) (R15_JJ_w2b.sigma.hindep w.2.2)))
      (R15_JJ_w2b.sigma.hindep w.2.1))

theorem block45_c21_w25_sep {u v : Letter × Letter × Letter} (h : word3Sep u v = true) :
    Sep (strongPowPi C7 45) (block45_c21_w25 u) (block45_c21_w25 v) := by
  dsimp only [word3Sep] at h
  rcases Bool.or_eq_true _ _ |>.mp h with h12 | h3
  · rcases Bool.or_eq_true _ _ |>.mp h12 with h1 | h2
    · exact prodSet_sep (dL := 30) (dR := 15)
        (Or.inl (prodSet_sep (dL := 15) (dR := 15) (Or.inl (R15_JJ_w2b.hsep u.1 v.1 h1))))
    · exact prodSet_sep (dL := 30) (dR := 15) (Or.inr (R15_JJ_w2b.sigma.hsep u.2.1 v.2.1 h2))
  · exact prodSet_sep (dL := 30) (dR := 15)
      (Or.inl (prodSet_sep (dL := 15) (dR := 15) (Or.inr (R15_JJ_w2b.sigma.hsep u.2.2 v.2.2 h3))))

theorem block45_c21_w25_card (w : Letter × Letter × Letter) :
    (block45_c21_w25 w).card = R15_JJ_w2b.w w.1 * R15_JJ_w2b.sigma.w w.2.2 * R15_JJ_w2b.sigma.w w.2.1 := by
  rw [block45_c21_w25, prodSet_card, prodSet_card]
  rfl

private theorem biUnion_c21_45_w25_indep (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (strongPowPi C7 45).IsIndepSet
      ((l.toFinset.biUnion block45_c21_w25) : Set (Fin 45 → ZMod 7)) := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep (block45_c21_w25_indep u) (ih hs.2) ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
    exact block45_c21_w25_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv

private theorem biUnion_c21_45_w25_card (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    (l.toFinset.biUnion block45_c21_w25).card =
      (l.map fun w => R15_JJ_w2b.w w.1 * R15_JJ_w2b.sigma.w w.2.2 * R15_JJ_w2b.sigma.w w.2.1).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21_w25 u) (rest.toFinset.biUnion block45_c21_w25) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_w25_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        block45_c21_w25_card, ih hs.2, List.map_cons, List.sum_cons]

@[irreducible] def J45_w25_raw : Finset (Fin 45 → ZMod 7) :=
  C21List.toFinset.biUnion block45_c21_w25

theorem J45_w25_raw_def : J45_w25_raw = C21List.toFinset.biUnion block45_c21_w25 := by
  unfold J45_w25_raw; rfl

theorem J45_w25_raw_indep : (strongPowPi C7 45).IsIndepSet (J45_w25_raw : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w25_raw_def]; exact biUnion_c21_45_w25_indep C21List C21List_sep_ok

theorem J45_w25_raw_card : J45_w25_raw.card = 121977107319906017802671 := by
  rw [J45_w25_raw_def, biUnion_c21_45_w25_card C21List C21List_sep_ok]
  have hjj := R15_JJ_w2b_w
  have hjjs := R15_JJ_w2b_sigma_w
  have hjj_fn : ∀ l, R15_JJ_w2b.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 8180458 | .D => 5978027
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;>
      simp [hjj.1, hjj.2.1, hjj.2.2.1, hjj.2.2.2.1, hjj.2.2.2.2.1, hjj.2.2.2.2.2.1, hjj.2.2.2.2.2.2]
  have hjjs_fn : ∀ l, R15_JJ_w2b.sigma.w l = match l with
      | .B => 46990439 | .N => 35275258 | .A => 5978027 | .D => 8180458
      | .O => 2504616 | .H => 2504616 | .V => 2504616 := by
    intro l; cases l <;>
      simp [hjjs.1, hjjs.2.1, hjjs.2.2.1, hjjs.2.2.2.1, hjjs.2.2.2.2.1, hjjs.2.2.2.2.2.1, hjjs.2.2.2.2.2.2]
  simp only [C21List, hjj_fn, hjjs_fn, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  norm_num

@[irreducible] def J45_w25 : Finset (Fin 45 → ZMod 7) :=
  J45_w25_raw.map T45_w24_pi_iso.toEquiv.toEmbedding

theorem J45_w25_def : J45_w25 = J45_w25_raw.map T45_w24_pi_iso.toEquiv.toEmbedding := by
  unfold J45_w25; rfl

theorem J45_w25_indep : (strongPowPi C7 45).IsIndepSet (J45_w25 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w25_def]; exact isIndepSet_map_iso T45_w24_pi_iso J45_w25_raw_indep

theorem J45_w25_card : J45_w25.card = 121977107319906017802671 := by
  rw [J45_w25_def, Finset.card_map, J45_w25_raw_card]

open Classical in
noncomputable def J45_w25_out : Finset (Fin 45 → ZMod 7) :=
  J45_w25.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) w

open Classical in
@[irreducible] noncomputable def J45_w25_in : Finset (Fin 45 → ZMod 7) :=
  J45_w25 \ J45_w25_out

open Classical in
theorem J45_w25_out_indep : (strongPowPi C7 45).IsIndepSet (J45_w25_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_w25_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_w25_in_indep : (strongPowPi C7 45).IsIndepSet (J45_w25_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_w25_in; exact isIndepSet_subset J45_w25_indep Finset.sdiff_subset

open Classical in
theorem J45_w25_out_sep_in : Sep (strongPowPi C7 45) J45_w25_out J45_w25_in := by
  unfold J45_w25_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_w25_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_w25_out_sep_R45LN : Sep (strongPowPi C7 45) J45_w25_out (R45L_w24.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

/-! ### Section 2: Exact `J45_w25_out_card` and `inp45_w25` -/

private def block45_w25_out_val (w : Letter × Letter × Letter) : ℕ :=
  J10ppData.countAvoid45
    (J10ppData.conv4 (d15JJ_444Vec w.1) (J10ppData.proj15U (d15JJ_444Vec (Letter.sigma w.2.2))))
    (d15JJ_5532_swapVec (Letter.sigma w.2.1))

open Classical in
private theorem eval_block45_avoid_w25 (w : Letter × Letter × Letter) :
    ∑ x ∈ Finset.map T45_w24_pi_iso.toEquiv.toEmbedding (block45_c21_w25 w),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) x then 1 else 0) =
      block45_w25_out_val w := by
  have hmap45 : Finset.map T45_w24_pi_iso.toEquiv.toEmbedding (block45_c21_w25 w) =
      prodSet (prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                       (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))))
              (Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1))) := by
    have heq_map : ∀ (e : strongPowPi C7 15 ≃g strongPowPi C7 15) (A : Finset (Fin 15 → ZMod 7)),
        Finset.map e.toEquiv.toEmbedding A = Finset.map e.toRelEmbedding.toEmbedding A := by
      intro e A; ext x; simp
    rw [block45_c21_w25, T45_w24_pi_iso, prodSet_map_iso T30_w24_444_pi_iso T15_5532_swap_pi_iso,
        heq_map T15_5532_swap_pi_iso]
    congr 1
    rw [T30_w24_444_pi_iso, prodSet_map_iso T15_444_pi_iso T15_444_pi_iso,
        heq_map T15_444_pi_iso, heq_map T15_444_pi_iso]
    rfl
  rw [hmap45, block45_w25_out_val]
  have hA : ∀ h : ℕ → ℕ,
      ∑ z ∈ prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                    (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))),
        h (sig30Pi_w24 z) =
      vec16Eval (J10ppData.conv4 (d15JJ_444Vec w.1) (J10ppData.proj15U (d15JJ_444Vec (Letter.sigma w.2.2)))) h :=
    fun h => eval_conv4_30_15x15_prod_w24
      (sum_T15_JJ_444_P w.1) (sum_T15_JJ_444_P (Letter.sigma w.2.2)) h
  have hB : ∀ h : ℕ → ℕ,
      ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1)),
        h (sig15Pi_w2b x) = vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.1)) h :=
    sum_T15_JJ_5532_swap_P (Letter.sigma w.2.1)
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
      ∑ x ∈ Finset.map T15_5532_swap_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.1)),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) ((strongProdIsoAdd C7 30 15).toEquiv (z, x)) then 1 else 0) =
      if sig30Pi_w24 z < 4 then
        vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.1)) fun sR =>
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
    vec16Eval (d15JJ_5532_swapVec (Letter.sigma w.2.1)) fun sR =>
      if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) ||| u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
    else 0]

open Classical in
private theorem sum_biUnion_c21_avoid_w25 (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ w ∈ (l.toFinset.biUnion block45_c21_w25).map T45_w24_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 45) (R45L_w24.P .N) w then 1 else 0) =
      (l.map block45_w25_out_val).sum := by
  induction l with
  | nil => simp
  | cons u rest ih =>
    simp only [c21PairwiseSep, Bool.and_eq_true, List.all_eq_true] at hs
    have hsep : Sep (strongPowPi C7 45) (block45_c21_w25 u) (rest.toFinset.biUnion block45_c21_w25) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨v, hv, hyv⟩
      exact block45_c21_w25_sep (hs.1 v (List.mem_toFinset.mp hv)) x hx y hyv
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        eval_block45_avoid_w25 u, ih hs.2, List.map_cons, List.sum_cons]

private theorem c21_w25_j45_0_eq : block45_w25_out_val (.B, .B, .B) = 44275761260200960733710 := by decide
private theorem c21_w25_j45_1_eq : block45_w25_out_val (.B, .A, .V) = 7482572596898691696 := by decide
private theorem c21_w25_j45_2_eq : block45_w25_out_val (.B, .D, .H) = 7482752045768020576 := by decide
private theorem c21_w25_j45_3_eq : block45_w25_out_val (.N, .N, .H) = 58551339160508866560 := by decide
private theorem c21_w25_j45_4_eq : block45_w25_out_val (.N, .H, .N) = 58658000501408561568 := by decide
private theorem c21_w25_j45_5_eq : block45_w25_out_val (.N, .H, .A) = 3424232697914598864 := by decide
private theorem c21_w25_j45_6_eq : block45_w25_out_val (.N, .V, .D) = 0 := by decide
private theorem c21_w25_j45_7_eq : block45_w25_out_val (.A, .N, .V) = 0 := by decide
private theorem c21_w25_j45_8_eq : block45_w25_out_val (.A, .H, .A) = 0 := by decide
private theorem c21_w25_j45_9_eq : block45_w25_out_val (.A, .V, .N) = 0 := by decide
private theorem c21_w25_j45_10_eq : block45_w25_out_val (.A, .V, .D) = 0 := by decide
private theorem c21_w25_j45_11_eq : block45_w25_out_val (.D, .N, .H) = 3418019571075095040 := by decide
private theorem c21_w25_j45_12_eq : block45_w25_out_val (.D, .H, .B) = 14989121618187818532 := by decide
private theorem c21_w25_j45_13_eq : block45_w25_out_val (.H, .B, .A) = 14969669425848003264 := by decide
private theorem c21_w25_j45_14_eq : block45_w25_out_val (.H, .A, .N) = 1708774919107557888 := by decide
private theorem c21_w25_j45_15_eq : block45_w25_out_val (.H, .A, .D) = 0 := by decide
private theorem c21_w25_j45_16_eq : block45_w25_out_val (.H, .H, .V) = 595322718421932672 := by decide
private theorem c21_w25_j45_17_eq : block45_w25_out_val (.V, .N, .N) = 58551339160508866560 := by decide
private theorem c21_w25_j45_18_eq : block45_w25_out_val (.V, .N, .D) = 0 := by decide
private theorem c21_w25_j45_19_eq : block45_w25_out_val (.V, .D, .N) = 1708797230917137408 := by decide
private theorem c21_w25_j45_20_eq : block45_w25_out_val (.V, .D, .D) = 0 := by decide

open Classical in
theorem J45_w25_out_card : J45_w25_out.card = 44507301201847525884338 := by
  rw [J45_w25_out, Finset.card_filter, J45_w25_def, J45_w25_raw_def,
      sum_biUnion_c21_avoid_w25 C21List C21List_sep_ok]
  dsimp only [C21List, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  rw [c21_w25_j45_0_eq, c21_w25_j45_1_eq, c21_w25_j45_2_eq, c21_w25_j45_3_eq, c21_w25_j45_4_eq,
      c21_w25_j45_5_eq, c21_w25_j45_6_eq, c21_w25_j45_7_eq, c21_w25_j45_8_eq, c21_w25_j45_9_eq,
      c21_w25_j45_10_eq, c21_w25_j45_11_eq, c21_w25_j45_12_eq, c21_w25_j45_13_eq, c21_w25_j45_14_eq,
      c21_w25_j45_15_eq, c21_w25_j45_16_eq, c21_w25_j45_17_eq, c21_w25_j45_18_eq, c21_w25_j45_19_eq,
      c21_w25_j45_20_eq]
  rfl

theorem J45_w25_in_card : J45_w25_in.card = 77469806118058491918333 := by
  classical
  unfold J45_w25_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_w25_out]; exact Finset.filter_subset _ _),
      J45_w25_card, J45_w25_out_card]

open Classical in
@[irreducible] noncomputable def inp45_w25 : HetLeftInput R45L_w24 :=
  HetLeftInput.ofSiblingAndParts R45L_w24 sb45_w24
    sb45_w24_OHV_eq.1 sb45_w24_OHV_eq.2.1 sb45_w24_OHV_eq.2.2
    J45_w25_out J45_w25_in J45_w25_out J45_w25_in
    J45_w25_out_indep J45_w25_in_indep J45_w25_out_sep_in J45_w25_out_sep_R45LN
    J45_w25_out_indep J45_w25_in_indep J45_w25_out_sep_in J45_w25_out_sep_R45LN

open Classical in
theorem inp45_w25_fields :
    inp45_w25.J0_N = sb45_w24.P .N ∧ inp45_w25.J0_A = sb45_w24.P .A ∧ inp45_w25.J0_D = sb45_w24.P .D ∧
    inp45_w25.JH_out = J45_w25_out ∧ inp45_w25.JH_in = J45_w25_in ∧
    inp45_w25.JV_out = J45_w25_out ∧ inp45_w25.JV_in = J45_w25_in := by
  unfold inp45_w25; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

/-! ### Section 3: `R60_w25`, `R70_w25`, `R165_w25` (`S₃b`), `m330Card_w25`, and Main Bound -/

open Classical in
@[irreducible] noncomputable def R60_w25 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w24.hetGao R15_JJ_w2b.sigma inp45_w25).sigma

open Classical in
theorem R60_w25_def : R60_w25 = (R45L_w24.hetGao R15_JJ_w2b.sigma inp45_w25).sigma := by
  unfold R60_w25; rfl

open Classical in
theorem R60_w25_w :
    R60_w25.w .B = 5545370314951641176680654069729 ∧
    R60_w25.w .N = 2823304196319047274670548245094 ∧
    R60_w25.w .A = 1337012595716762320740603480245 ∧
    R60_w25.w .D = 1835330132086331383109408767654 ∧
    R60_w25.w .O = 511605046170089332407672864864 ∧
    R60_w25.w .H = 511605046170089332407672864864 ∧
    R60_w25.w .V = 511605046170089332407672864864 := by
  have hw := w_hetGao R45L_w24 R15_JJ_w2b.sigma inp45_w25
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_w25_fields
  have hJN : inp45_w25.J0_N.card = 62172422377809599780958 := by rw [fN]; exact sb45_w24_w.2.1
  have hJA : inp45_w25.J0_A.card = 34063298328517139362330 := by rw [fA]; exact sb45_w24_w.2.2.1
  have hJD : inp45_w25.J0_D.card = 24773624704835425115063 := by rw [fD]; exact sb45_w24_w.2.2.2.1
  have hHo : inp45_w25.JH_out.card = 44507301201847525884338 := by rw [fHo]; exact J45_w25_out_card
  have hHi : inp45_w25.JH_in.card = 77469806118058491918333 := by rw [fHi]; exact J45_w25_in_card
  have hVo : inp45_w25.JV_out.card = 44507301201847525884338 := by rw [fVo]; exact J45_w25_out_card
  have hVi : inp45_w25.JV_in.card = 77469806118058491918333 := by rw [fVi]; exact J45_w25_in_card
  have hL := R45L_w24_w
  have hR := R15_JJ_w2b_sigma_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R60_w25_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def R70_w25 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w24.hetGao G25_w24 inp45_w25).sigma

open Classical in
theorem R70_w25_def : R70_w25 = (R45L_w24.hetGao G25_w24 inp45_w25).sigma := by
  unfold R70_w25; rfl

open Classical in
theorem R70_w25_w :
    R70_w25.w .B = 748867998454908743782209446347342145 ∧
    R70_w25.w .N = 368924818079680740458418479425575622 ∧
    R70_w25.w .A = 185002308163842943985181260164215861 ∧
    R70_w25.w .D = 254478115202573111709251427157034406 ∧
    R70_w25.w .O = 69655559988474222516516009863500640 ∧
    R70_w25.w .H = 69655559988474222516516009863500640 ∧
    R70_w25.w .V = 69655559988474222516516009863500640 := by
  have hw := w_hetGao R45L_w24 G25_w24 inp45_w25
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_w25_fields
  have hJN : inp45_w25.J0_N.card = 62172422377809599780958 := by rw [fN]; exact sb45_w24_w.2.1
  have hJA : inp45_w25.J0_A.card = 34063298328517139362330 := by rw [fA]; exact sb45_w24_w.2.2.1
  have hJD : inp45_w25.J0_D.card = 24773624704835425115063 := by rw [fD]; exact sb45_w24_w.2.2.2.1
  have hHo : inp45_w25.JH_out.card = 44507301201847525884338 := by rw [fHo]; exact J45_w25_out_card
  have hHi : inp45_w25.JH_in.card = 77469806118058491918333 := by rw [fHi]; exact J45_w25_in_card
  have hVo : inp45_w25.JV_out.card = 44507301201847525884338 := by rw [fVo]; exact J45_w25_out_card
  have hVi : inp45_w25.JV_in.card = 77469806118058491918333 := by rw [fVi]; exact J45_w25_in_card
  have hL := R45L_w24_w
  have hR := G25_w24_w
  rw [hJN, hJA, hJD, hHo, hHi, hVo, hVi,
      hL.1, hL.2.1, hL.2.2.1, hL.2.2.2.1, hL.2.2.2.2.1, hL.2.2.2.2.2.1, hL.2.2.2.2.2.2,
      hR.1, hR.2.1, hR.2.2.1, hR.2.2.2.1, hR.2.2.2.2.1, hR.2.2.2.2.2.1, hR.2.2.2.2.2.2] at hw
  rw [R70_w25_def]
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

private def strongPowPiCast_w25 {d₁ d₂ : ℕ} (h : d₁ = d₂) :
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

private def e165_w25 : Fin 3 → ℕ := ![35, 70, 60]

private theorem sum_e165_w25 : (∑ i : Fin 3, e165_w25 i) = 165 := by decide

open Classical in
private noncomputable def R3_165_w25 :
    ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w25 i))
  | ⟨0, _⟩ => R35_w24
  | ⟨1, _⟩ => R70_w25
  | ⟨2, _⟩ => R60_w25

open Classical in
@[irreducible] noncomputable def R165_w25 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w25 R3_165_w25 BPZTables.S3b).mapIso (strongPowPiCast_w25 sum_e165_w25)

open Classical in
theorem R165_w25_def :
    R165_w25 = (Realisation.multiSubst e165_w25 R3_165_w25 BPZTables.S3b).mapIso (strongPowPiCast_w25 sum_e165_w25) := by
  unfold R165_w25; rfl

open Classical in
theorem R165_w25_w :
    R165_w25.w .B = 4255265560462820705086671369270019006148139138368531922293942365994332106951407644367 ∧
    R165_w25.w .N = 885646908191062035599268056958891006735912014197289116700243338493432529594098383976 ∧
    R165_w25.w .A = 1764315412505958341712837280873208541993296367062866910056687710863450660963443966296 ∧
    R165_w25.w .D = 1772825144957185003566942290652281473892634174825836962797704912980505006424727720239 ∧
    R165_w25.w .O = 0 ∧
    R165_w25.w .H = 265236236557840661197046672703458482794628878492270427802225365581304321880844364704 ∧
    R165_w25.w .V = 265236236557840661197046672703458482794628878492270427802225365581304321880844364704 := by
  have hw35 := R35_w24_w
  have hw70 := R70_w25_w
  have hw60 := R60_w25_w
  have h35_fn : ∀ l, (R3_165_w25 0).w l = match l with
      | .B => 833973957234294119 | .N => 496501175344147674
      | .A => 232198485808305770 | .D => 169035446352021387
      | .O => 68586882807477224 | .H => 68586882807477224 | .V => 68586882807477224 := by
    intro l; change R35_w24.w l = _; cases l <;>
      simp [hw35.1, hw35.2.1, hw35.2.2.1, hw35.2.2.2.1, hw35.2.2.2.2.1, hw35.2.2.2.2.2.1, hw35.2.2.2.2.2.2]
  have h70_fn : ∀ l, (R3_165_w25 1).w l = match l with
      | .B => 748867998454908743782209446347342145 | .N => 368924818079680740458418479425575622
      | .A => 185002308163842943985181260164215861 | .D => 254478115202573111709251427157034406
      | .O => 69655559988474222516516009863500640 | .H => 69655559988474222516516009863500640
      | .V => 69655559988474222516516009863500640 := by
    intro l; change R70_w25.w l = _; cases l <;>
      simp [hw70.1, hw70.2.1, hw70.2.2.1, hw70.2.2.2.1, hw70.2.2.2.2.1, hw70.2.2.2.2.2.1, hw70.2.2.2.2.2.2]
  have h60_fn : ∀ l, (R3_165_w25 2).w l = match l with
      | .B => 5545370314951641176680654069729 | .N => 2823304196319047274670548245094
      | .A => 1337012595716762320740603480245 | .D => 1835330132086331383109408767654
      | .O => 511605046170089332407672864864 | .H => 511605046170089332407672864864
      | .V => 511605046170089332407672864864 := by
    intro l; change R60_w25.w l = _; cases l <;>
      simp [hw60.1, hw60.2.1, hw60.2.2.1, hw60.2.2.2.1, hw60.2.2.2.2.1, hw60.2.2.2.2.2.1, hw60.2.2.2.2.2.2]
  have hprod : ∀ a : Letter, R165_w25.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w25 0).w (x 0) * (R3_165_w25 1).w (x 1) * (R3_165_w25 2).w (x 2)).sum := by
    intro a
    rw [R165_w25_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w25 R3_165_w25 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w25 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w25 : (∑ i : Fin 2, e330_w25 i) = 330 := by decide

def m330Card_w25 : ℕ :=
  20453451995031586407774376481492374329826804009624900864840535548290368174601753935639488545823429816130177218533087041738629897743344961680103068530042136047994106118177

open Classical in
theorem m330Card_w25_le_pi : m330Card_w25 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w25 (fun _ => R165_w25) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w25.w (x i)).sum = m330Card_w25 := by
    have hr := R165_w25_w
    have hr_fn : ∀ l, R165_w25.w l = match l with
        | .B => 4255265560462820705086671369270019006148139138368531922293942365994332106951407644367
        | .N => 885646908191062035599268056958891006735912014197289116700243338493432529594098383976
        | .A => 1764315412505958341712837280873208541993296367062866910056687710863450660963443966296
        | .D => 1772825144957185003566942290652281473892634174825836962797704912980505006424727720239
        | .O => 0
        | .H => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704
        | .V => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w25.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4255265560462820705086671369270019006148139138368531922293942365994332106951407644367
          | .N => 885646908191062035599268056958891006735912014197289116700243338493432529594098383976
          | .A => 1764315412505958341712837280873208541993296367062866910056687710863450660963443966296
          | .D => 1772825144957185003566942290652281473892634174825836962797704912980505006424727720239
          | .O => 0
          | .H => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704
          | .V => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704
          ) * (match x 1 with
          | .B => 4255265560462820705086671369270019006148139138368531922293942365994332106951407644367
          | .N => 885646908191062035599268056958891006735912014197289116700243338493432529594098383976
          | .A => 1764315412505958341712837280873208541993296367062866910056687710863450660963443966296
          | .D => 1772825144957185003566942290652281473892634174825836962797704912980505006424727720239
          | .O => 0
          | .H => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704
          | .V => 265236236557840661197046672703458482794628878492270427802225365581304321880844364704
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w25]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w25 sum_e330_w25)))

theorem c7_lower_w25_card :
    m330Card_w25 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w25_le_pi

def c7_lower_num_w25 : ℕ := 3258839180620259
def c7_lower_den_w25 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w25_pow_le :
    c7_lower_num_w25 ^ 330 ≤ c7_lower_den_w25 ^ 330 * m330Card_w25 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w25 :
    (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w25 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w25_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w25_pow_le

set_option exponentiation.threshold 4096 in
theorem c7_lower_w25_sharp :
    c7_lower_den_w25 ^ 330 * m330Card_w25 < (c7_lower_num_w25 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

theorem c7_lower_w25_gt_w24 :
    (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) <
      (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) := by
  norm_num [c7_lower_num_w24, c7_lower_den_w24, c7_lower_num_w25, c7_lower_den_w25]

theorem c7_lower_w25_tight :
    (3258839180620259 : ℝ) / (1000000000000000 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) < (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) ∧
    c7_lower_den_w25 ^ 330 * m330Card_w25 < (c7_lower_num_w25 + 1) ^ 330 :=
  ⟨shannon_capacity_c7_lower_w25, c7_lower_w25_gt_w24, c7_lower_w25_sharp⟩

end ShannonC7
