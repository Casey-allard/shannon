/-
  Pure-kernel Lean 4 certification of the Wave 18 `d = 330` lower bound upgrading `J₄₅` (`C21List`)
  via non-uniform 15D automorphisms `U₀ = (T₄, T₄, T₄)`, `U₁ = (T₅, T₅, T₃₂)`, `U₂ = (T₅, T₅, T₃₂)`
  (`J45_out` raised to `44,535,970,210,648,602,319,904` clean vertices avoiding `R45L_w2b.P .N`):
    `3258838605574037 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.S3bJ45Lower
import ShannonC7.Wave18Data

namespace ShannonC7

open SimpleGraph TandonData W2BJ10Data ParityPeakData Wave18Data

/-! ### Section 1: `T₃₂` Automorphism, `piSet5_map_T4` / `piSet5_map_T32`, and `T4` `w2bRectAt` Bridge -/

private theorem zmod7_two_sub_adj_w18 (a b : ZMod 7) :
    ((2 - a : ZMod 7) = 2 - b ∨ C7.Adj (2 - a) (2 - b)) ↔ (a = b ∨ C7.Adj a b) := by
  revert a b; decide

def T32_iso : strongPow C7 5 ≃g strongPow C7 5 where
  toFun := T32_fn
  invFun := T32_inv
  left_inv x := by
    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩
    simp [T32_fn, T32_inv]
  right_inv x := by
    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩
    simp [T32_fn, T32_inv]
  map_rel_iff' {u v} := by
    have hneq : T32_fn u ≠ T32_fn v ↔ u ≠ v := by
      constructor
      · intro h heq; exact h (congrArg T32_fn heq)
      · intro h heq
        apply h
        have hi := congrArg T32_inv heq
        rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
        rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
        simpa [T32_fn, T32_inv] using hi
    have hclose : (T32_fn u = T32_fn v ∨
        (strongPow C7 5).Adj (T32_fn u) (T32_fn v)) ↔
        (u = v ∨ (strongPow C7 5).Adj u v) := by
      rw [strongPow5_close_iff, strongPow5_close_iff]
      rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
      rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
      dsimp only [T32_fn]
      rw [zmod7_two_sub_adj_w18 u3 v3, zmod7_two_sub_adj_w18 u0 v0]
      exact ⟨fun ⟨h4, h1, h3, h0, h2⟩ => ⟨h0, h1, h2, h3, h4⟩,
             fun ⟨h0, h1, h2, h3, h4⟩ => ⟨h4, h1, h3, h0, h2⟩⟩
    have hadj (x y : StrongPowV (ZMod 7) 5) :
        (strongPow C7 5).Adj x y ↔ (x = y ∨ (strongPow C7 5).Adj x y) ∧ x ≠ y :=
      ⟨fun h => ⟨Or.inr h, (strongPow C7 5).ne_of_adj h⟩, fun ⟨h1, h2⟩ => h1.resolve_left h2⟩
    change (strongPow C7 5).Adj (T32_fn u) (T32_fn v) ↔ (strongPow C7 5).Adj u v
    rw [hadj _ _, hadj u v, hclose, hneq]

def T32_pi_iso : strongPowPi C7 5 ≃g strongPowPi C7 5 :=
  RelIso.trans (strongPowEquivPi C7 5).symm (RelIso.trans T32_iso (strongPowEquivPi C7 5))

def T15_444_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=
  RelIso.trans (strongProdIsoAdd C7 10 5).symm
    (RelIso.trans (prodCongr T10_T4_pi_iso T4_pi_iso) (strongProdIsoAdd C7 10 5))

def T15_5532_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=
  RelIso.trans (strongProdIsoAdd C7 10 5).symm
    (RelIso.trans (prodCongr T10_pi_iso T32_pi_iso) (strongProdIsoAdd C7 10 5))

def T30_w18_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  RelIso.trans (strongProdIsoAdd C7 15 15).symm
    (RelIso.trans (prodCongr T15_444_pi_iso T15_5532_pi_iso) (strongProdIsoAdd C7 15 15))

def T45_w18_pi_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  RelIso.trans (strongProdIsoAdd C7 30 15).symm
    (RelIso.trans (prodCongr T30_w18_pi_iso T15_5532_pi_iso) (strongProdIsoAdd C7 30 15))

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

theorem piSet5_map_T32 {t tT : Trie7 5}
    (hmap : trieAll (fun w => tT.memBool (T32_fn w)) t = true)
    (hcard : tT.card = t.card) :
    (piSet5 t).map T32_pi_iso.toEquiv.toEmbedding = piSet5 tT := by
  have hsub : t.toFinset.map T32_iso.toEquiv.toEmbedding ⊆ tT.toFinset := by
    intro y hy
    rcases Finset.mem_map.mp hy with ⟨x, hx, rfl⟩
    exact Trie7.mem_toFinset_iff_memBool.mpr ((trieAll_eq_true _ t).mp hmap x hx)
  have heq : t.toFinset.map T32_iso.toEquiv.toEmbedding = tT.toFinset := by
    apply Finset.eq_of_subset_of_card_le hsub
    rw [Finset.card_map, Trie7.toFinset_card, Trie7.toFinset_card, hcard]
  rw [piSet5_def, piSet5_def, ← heq, Finset.map_map, Finset.map_map]
  ext y
  simp only [Finset.mem_map, Function.Embedding.trans_apply, Equiv.coe_toEmbedding, T32_pi_iso]
  rfl

private theorem t4w2bRect_spec_blk0 (r : ℕ) (hr : r < 16) (hi : 0 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (0 + r))) = piSet5 (t4w2bRectAt (0 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (0 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect0_map_ok t4w2bRect0_card_eq, t4w2bRect0_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect1_map_ok t4w2bRect1_card_eq, t4w2bRect1_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect2_map_ok t4w2bRect2_card_eq, t4w2bRect2_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect3_map_ok t4w2bRect3_card_eq, t4w2bRect3_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect4_map_ok t4w2bRect4_card_eq, t4w2bRect4_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect5_map_ok t4w2bRect5_card_eq, t4w2bRect5_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect6_map_ok t4w2bRect6_card_eq, t4w2bRect6_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect7_map_ok t4w2bRect7_card_eq, t4w2bRect7_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect8_map_ok t4w2bRect8_card_eq, t4w2bRect8_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect9_map_ok t4w2bRect9_card_eq, t4w2bRect9_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect10_map_ok t4w2bRect10_card_eq, t4w2bRect10_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect11_map_ok t4w2bRect11_card_eq, t4w2bRect11_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect12_map_ok t4w2bRect12_card_eq, t4w2bRect12_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect13_map_ok t4w2bRect13_card_eq, t4w2bRect13_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect14_map_ok t4w2bRect14_card_eq, t4w2bRect14_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect15_map_ok t4w2bRect15_card_eq, t4w2bRect15_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk1 (r : ℕ) (hr : r < 16) (hi : 16 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (16 + r))) = piSet5 (t4w2bRectAt (16 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (16 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect16_map_ok t4w2bRect16_card_eq, t4w2bRect16_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect17_map_ok t4w2bRect17_card_eq, t4w2bRect17_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect18_map_ok t4w2bRect18_card_eq, t4w2bRect18_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect19_map_ok t4w2bRect19_card_eq, t4w2bRect19_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect20_map_ok t4w2bRect20_card_eq, t4w2bRect20_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect21_map_ok t4w2bRect21_card_eq, t4w2bRect21_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect22_map_ok t4w2bRect22_card_eq, t4w2bRect22_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect23_map_ok t4w2bRect23_card_eq, t4w2bRect23_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect24_map_ok t4w2bRect24_card_eq, t4w2bRect24_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect25_map_ok t4w2bRect25_card_eq, t4w2bRect25_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect26_map_ok t4w2bRect26_card_eq, t4w2bRect26_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect27_map_ok t4w2bRect27_card_eq, t4w2bRect27_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect28_map_ok t4w2bRect28_card_eq, t4w2bRect28_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect29_map_ok t4w2bRect29_card_eq, t4w2bRect29_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect30_map_ok t4w2bRect30_card_eq, t4w2bRect30_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect31_map_ok t4w2bRect31_card_eq, t4w2bRect31_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk2 (r : ℕ) (hr : r < 16) (hi : 32 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (32 + r))) = piSet5 (t4w2bRectAt (32 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (32 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect32_map_ok t4w2bRect32_card_eq, t4w2bRect32_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect33_map_ok t4w2bRect33_card_eq, t4w2bRect33_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect34_map_ok t4w2bRect34_card_eq, t4w2bRect34_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect35_map_ok t4w2bRect35_card_eq, t4w2bRect35_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect36_map_ok t4w2bRect36_card_eq, t4w2bRect36_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect37_map_ok t4w2bRect37_card_eq, t4w2bRect37_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect38_map_ok t4w2bRect38_card_eq, t4w2bRect38_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect39_map_ok t4w2bRect39_card_eq, t4w2bRect39_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect40_map_ok t4w2bRect40_card_eq, t4w2bRect40_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect41_map_ok t4w2bRect41_card_eq, t4w2bRect41_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect42_map_ok t4w2bRect42_card_eq, t4w2bRect42_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect43_map_ok t4w2bRect43_card_eq, t4w2bRect43_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect44_map_ok t4w2bRect44_card_eq, t4w2bRect44_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect45_map_ok t4w2bRect45_card_eq, t4w2bRect45_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect46_map_ok t4w2bRect46_card_eq, t4w2bRect46_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect47_map_ok t4w2bRect47_card_eq, t4w2bRect47_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk3 (r : ℕ) (hr : r < 16) (hi : 48 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (48 + r))) = piSet5 (t4w2bRectAt (48 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (48 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect48_map_ok t4w2bRect48_card_eq, t4w2bRect48_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect49_map_ok t4w2bRect49_card_eq, t4w2bRect49_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect50_map_ok t4w2bRect50_card_eq, t4w2bRect50_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect51_map_ok t4w2bRect51_card_eq, t4w2bRect51_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect52_map_ok t4w2bRect52_card_eq, t4w2bRect52_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect53_map_ok t4w2bRect53_card_eq, t4w2bRect53_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect54_map_ok t4w2bRect54_card_eq, t4w2bRect54_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect55_map_ok t4w2bRect55_card_eq, t4w2bRect55_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect56_map_ok t4w2bRect56_card_eq, t4w2bRect56_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect57_map_ok t4w2bRect57_card_eq, t4w2bRect57_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect58_map_ok t4w2bRect58_card_eq, t4w2bRect58_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect59_map_ok t4w2bRect59_card_eq, t4w2bRect59_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect60_map_ok t4w2bRect60_card_eq, t4w2bRect60_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect61_map_ok t4w2bRect61_card_eq, t4w2bRect61_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect62_map_ok t4w2bRect62_card_eq, t4w2bRect62_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect63_map_ok t4w2bRect63_card_eq, t4w2bRect63_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk4 (r : ℕ) (hr : r < 16) (hi : 64 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (64 + r))) = piSet5 (t4w2bRectAt (64 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (64 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect64_map_ok t4w2bRect64_card_eq, t4w2bRect64_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect65_map_ok t4w2bRect65_card_eq, t4w2bRect65_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect66_map_ok t4w2bRect66_card_eq, t4w2bRect66_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect67_map_ok t4w2bRect67_card_eq, t4w2bRect67_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect68_map_ok t4w2bRect68_card_eq, t4w2bRect68_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect69_map_ok t4w2bRect69_card_eq, t4w2bRect69_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect70_map_ok t4w2bRect70_card_eq, t4w2bRect70_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect71_map_ok t4w2bRect71_card_eq, t4w2bRect71_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect72_map_ok t4w2bRect72_card_eq, t4w2bRect72_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect73_map_ok t4w2bRect73_card_eq, t4w2bRect73_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect74_map_ok t4w2bRect74_card_eq, t4w2bRect74_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect75_map_ok t4w2bRect75_card_eq, t4w2bRect75_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect76_map_ok t4w2bRect76_card_eq, t4w2bRect76_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect77_map_ok t4w2bRect77_card_eq, t4w2bRect77_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect78_map_ok t4w2bRect78_card_eq, t4w2bRect78_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect79_map_ok t4w2bRect79_card_eq, t4w2bRect79_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk5 (r : ℕ) (hr : r < 16) (hi : 80 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (80 + r))) = piSet5 (t4w2bRectAt (80 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (80 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect80_map_ok t4w2bRect80_card_eq, t4w2bRect80_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect81_map_ok t4w2bRect81_card_eq, t4w2bRect81_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect82_map_ok t4w2bRect82_card_eq, t4w2bRect82_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect83_map_ok t4w2bRect83_card_eq, t4w2bRect83_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect84_map_ok t4w2bRect84_card_eq, t4w2bRect84_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect85_map_ok t4w2bRect85_card_eq, t4w2bRect85_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect86_map_ok t4w2bRect86_card_eq, t4w2bRect86_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect87_map_ok t4w2bRect87_card_eq, t4w2bRect87_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect88_map_ok t4w2bRect88_card_eq, t4w2bRect88_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect89_map_ok t4w2bRect89_card_eq, t4w2bRect89_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect90_map_ok t4w2bRect90_card_eq, t4w2bRect90_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect91_map_ok t4w2bRect91_card_eq, t4w2bRect91_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect92_map_ok t4w2bRect92_card_eq, t4w2bRect92_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect93_map_ok t4w2bRect93_card_eq, t4w2bRect93_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect94_map_ok t4w2bRect94_card_eq, t4w2bRect94_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect95_map_ok t4w2bRect95_card_eq, t4w2bRect95_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk6 (r : ℕ) (hr : r < 16) (hi : 96 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (96 + r))) = piSet5 (t4w2bRectAt (96 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (96 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect96_map_ok t4w2bRect96_card_eq, t4w2bRect96_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect97_map_ok t4w2bRect97_card_eq, t4w2bRect97_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect98_map_ok t4w2bRect98_card_eq, t4w2bRect98_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect99_map_ok t4w2bRect99_card_eq, t4w2bRect99_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect100_map_ok t4w2bRect100_card_eq, t4w2bRect100_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect101_map_ok t4w2bRect101_card_eq, t4w2bRect101_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect102_map_ok t4w2bRect102_card_eq, t4w2bRect102_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect103_map_ok t4w2bRect103_card_eq, t4w2bRect103_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect104_map_ok t4w2bRect104_card_eq, t4w2bRect104_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect105_map_ok t4w2bRect105_card_eq, t4w2bRect105_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect106_map_ok t4w2bRect106_card_eq, t4w2bRect106_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect107_map_ok t4w2bRect107_card_eq, t4w2bRect107_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect108_map_ok t4w2bRect108_card_eq, t4w2bRect108_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect109_map_ok t4w2bRect109_card_eq, t4w2bRect109_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect110_map_ok t4w2bRect110_card_eq, t4w2bRect110_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect111_map_ok t4w2bRect111_card_eq, t4w2bRect111_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk7 (r : ℕ) (hr : r < 16) (hi : 112 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (112 + r))) = piSet5 (t4w2bRectAt (112 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (112 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect112_map_ok t4w2bRect112_card_eq, t4w2bRect112_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect113_map_ok t4w2bRect113_card_eq, t4w2bRect113_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect114_map_ok t4w2bRect114_card_eq, t4w2bRect114_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect115_map_ok t4w2bRect115_card_eq, t4w2bRect115_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect116_map_ok t4w2bRect116_card_eq, t4w2bRect116_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect117_map_ok t4w2bRect117_card_eq, t4w2bRect117_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect118_map_ok t4w2bRect118_card_eq, t4w2bRect118_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect119_map_ok t4w2bRect119_card_eq, t4w2bRect119_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect120_map_ok t4w2bRect120_card_eq, t4w2bRect120_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect121_map_ok t4w2bRect121_card_eq, t4w2bRect121_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect122_map_ok t4w2bRect122_card_eq, t4w2bRect122_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect123_map_ok t4w2bRect123_card_eq, t4w2bRect123_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect124_map_ok t4w2bRect124_card_eq, t4w2bRect124_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect125_map_ok t4w2bRect125_card_eq, t4w2bRect125_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect126_map_ok t4w2bRect126_card_eq, t4w2bRect126_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect127_map_ok t4w2bRect127_card_eq, t4w2bRect127_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk8 (r : ℕ) (hr : r < 16) (hi : 128 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (128 + r))) = piSet5 (t4w2bRectAt (128 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (128 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect128_map_ok t4w2bRect128_card_eq, t4w2bRect128_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect129_map_ok t4w2bRect129_card_eq, t4w2bRect129_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect130_map_ok t4w2bRect130_card_eq, t4w2bRect130_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect131_map_ok t4w2bRect131_card_eq, t4w2bRect131_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect132_map_ok t4w2bRect132_card_eq, t4w2bRect132_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect133_map_ok t4w2bRect133_card_eq, t4w2bRect133_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect134_map_ok t4w2bRect134_card_eq, t4w2bRect134_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect135_map_ok t4w2bRect135_card_eq, t4w2bRect135_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect136_map_ok t4w2bRect136_card_eq, t4w2bRect136_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect137_map_ok t4w2bRect137_card_eq, t4w2bRect137_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect138_map_ok t4w2bRect138_card_eq, t4w2bRect138_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect139_map_ok t4w2bRect139_card_eq, t4w2bRect139_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect140_map_ok t4w2bRect140_card_eq, t4w2bRect140_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect141_map_ok t4w2bRect141_card_eq, t4w2bRect141_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect142_map_ok t4w2bRect142_card_eq, t4w2bRect142_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect143_map_ok t4w2bRect143_card_eq, t4w2bRect143_key_cov⟩
  · omega

private theorem t4w2bRect_spec_blk9 (r : ℕ) (hr : r < 16) (hi : 144 + r < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (144 + r))) = piSet5 (t4w2bRectAt (144 + r)) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt (144 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect144_map_ok t4w2bRect144_card_eq, t4w2bRect144_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect145_map_ok t4w2bRect145_card_eq, t4w2bRect145_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect146_map_ok t4w2bRect146_card_eq, t4w2bRect146_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect147_map_ok t4w2bRect147_card_eq, t4w2bRect147_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect148_map_ok t4w2bRect148_card_eq, t4w2bRect148_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect149_map_ok t4w2bRect149_card_eq, t4w2bRect149_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect150_map_ok t4w2bRect150_card_eq, t4w2bRect150_key_cov⟩
  · simpa [w2bRectAt, t4w2bRectAt] using ⟨piSet5_map_T4 t4w2bRect151_map_ok t4w2bRect151_card_eq, t4w2bRect151_key_cov⟩
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega

private theorem t4w2bRect_spec (i : ℕ) (hi : i < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt i)) = piSet5 (t4w2bRectAt i) ∧
      trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt i) = true := by
  have hmod : i % 16 < 16 := Nat.mod_lt i (by omega)
  have heq : 16 * (i / 16) + i % 16 = i := by omega
  rw [← heq]
  have hq : i / 16 = 0 ∨ i / 16 = 1 ∨ i / 16 = 2 ∨ i / 16 = 3 ∨ i / 16 = 4 ∨
      i / 16 = 5 ∨ i / 16 = 6 ∨ i / 16 = 7 ∨ i / 16 = 8 ∨ i / 16 = 9 := by omega
  rcases hq with h | h | h | h | h | h | h | h | h | h <;> rw [h]
  · exact t4w2bRect_spec_blk0 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk1 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk2 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk3 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk4 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk5 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk6 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk7 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk8 (i % 16) hmod (by omega)
  · exact t4w2bRect_spec_blk9 (i % 16) hmod (by omega)

theorem piSet5_map_t4w2bRectAt (i : ℕ) (hi : i < 152) :
    Finset.map T4_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt i)) = piSet5 (t4w2bRectAt i) :=
  (t4w2bRect_spec i hi).1

theorem t4w2bRectAt_key_cov (i : ℕ) (hi : i < 152) :
    trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) (t4w2bRectAt i) = true :=
  (t4w2bRect_spec i hi).2

/-! ### Section 2: `histOf_w2b_t4` Bridge, `T₁₀^{T₄}` Sums, and `T₁₅` Factor Sums -/

theorem sum_trie_w2bKeyOf_eq_histEval_t4 (t : Trie7 5)
    (hcov : trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) t = true) (g : ℕ → ℕ) :
    ∑ w ∈ t.toFinset, g (w2bKeyOf w) = histEval (histOf_w2b_t4 t) g := by
  rw [histOf_w2b_t4, ← sum_trie_eq_histEval_sorted]
  refine Finset.sum_congr rfl fun w hw => ?_
  have hw0 := (trieAll_eq_true (fun w => T4_w2b_keyTrie.getVal w != 0) t).mp hcov w hw
  rw [T4_w2b_keyTrie_getVal_eq w hw0]

private theorem eval_dist10_16_row_w2b_t4_go (kA cA : ℕ) (hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
    vec16Eval (dist10_16_row_w2b.go cA ((kA % 4) >>> 1 &&& 1) ((kA % 4) &&& 1)
        (reqMask w2bOutRects (kA / 4)) (reqMask w2bInRects (kA / 4)) hB acc) g =
      vec16Eval acc g + (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_w2b kA kB)).sum := by
  induction hB generalizing acc with
  | nil => simp [dist10_16_row_w2b.go]
  | cons p rest ih =>
    rcases p with ⟨kB, cB⟩
    dsimp only [dist10_16_row_w2b.go]
    rw [ih]
    have hlt := idx10OfKeys_w2b_lt kA kB
    have heq : ((((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) >>> 1 &&& 1) |||
        ((kA % 4) &&& 1) &&& ((kB % 4) &&& 1)) <<< 3 |||
        ((((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) &&& 1) |||
        ((kA % 4) &&& 1) &&& ((kB % 4) >>> 1 &&& 1)) <<< 2) |||
        ((if (kB / 4 &&& reqMask w2bOutRects (kA / 4) != 0) = true then 1 else 0) <<< 1)) |||
        (if (kB / 4 &&& reqMask w2bInRects (kA / 4) != 0) = true then 1 else 0) = idx10OfKeys_w2b kA kB := rfl
    rw [heq, vec16Eval_addAt acc ⟨idx10OfKeys_w2b kA kB, hlt⟩ (cA * cB) g]
    simp [List.map_cons, List.sum_cons, Nat.add_assoc]

private theorem eval_dist10_16_hist_w2b_t4_go (hA hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
    vec16Eval (dist10_16_hist_w2b.go hB hA acc) g =
      vec16Eval acc g +
        (hA.map fun (kA, cA) => (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_w2b kA kB)).sum).sum := by
  induction hA generalizing acc with
  | nil => simp [dist10_16_hist_w2b.go]
  | cons p rest ih =>
    rcases p with ⟨kA, cA⟩
    dsimp only [dist10_16_hist_w2b.go]
    rw [ih, vec16Eval_add]
    have hrow : vec16Eval (dist10_16_row_w2b kA cA hB) g =
        (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_w2b kA kB)).sum := by
      dsimp only [dist10_16_row_w2b]
      rw [eval_dist10_16_row_w2b_t4_go, vec16Eval_zero, zero_add]
    rw [hrow, List.map_cons, List.sum_cons, Nat.add_assoc]

theorem eval_dist10_16_hist_w2b_t4_pi (tA tB : Trie7 5)
    (hA : trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) tA = true)
    (hB : trieAll (fun w => T4_w2b_keyTrie.getVal w != 0) tB = true)
    (g : ℕ → ℕ) :
    vec16Eval (dist10_16_hist_w2b (histOf_w2b_t4 tA) (histOf_w2b_t4 tB)) g =
      ∑ z ∈ prodSet (piSet5 tA) (piSet5 tB), g (sig10Pi_w2b z) := by
  rw [dist10_16_hist_w2b, eval_dist10_16_hist_w2b_t4_go, vec16Eval_zero, zero_add]
  have h1 : ∀ kA : ℕ × ℕ, (List.map (fun x => kA.2 * x.2 * g (idx10OfKeys_w2b kA.1 x.1)) (histOf_w2b_t4 tB)).sum =
      kA.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b kA.1 (w2bKeyOf v)) := by
    intro ⟨kA, cA⟩
    rw [sum_trie_w2bKeyOf_eq_histEval_t4 tB hB (fun kB => g (idx10OfKeys_w2b kA kB))]
    dsimp only [histEval]
    have hmul : List.map (fun x => cA * x.2 * g (idx10OfKeys_w2b kA x.1)) (histOf_w2b_t4 tB) =
        List.map (fun x => cA * (x.2 * g (idx10OfKeys_w2b kA x.1))) (histOf_w2b_t4 tB) :=
      List.map_congr_left fun x _ => by ring
    rw [hmul, List.sum_map_mul_left]
  have h2 : (List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_w2b x.1 y.1)) (histOf_w2b_t4 tB)).sum)
      (histOf_w2b_t4 tA)).sum =
      ∑ u ∈ tA.toFinset, ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b (w2bKeyOf u) (w2bKeyOf v)) := by
    have hm : List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_w2b x.1 y.1)) (histOf_w2b_t4 tB)).sum)
        (histOf_w2b_t4 tA) =
        List.map (fun x => x.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b x.1 (w2bKeyOf v))) (histOf_w2b_t4 tA) :=
      List.map_congr_left fun x _ => h1 x
    rw [hm]
    exact (sum_trie_w2bKeyOf_eq_histEval_t4 tA hA fun kA => ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b kA (w2bKeyOf v))).symm
  rw [h2, prodSet_def, Finset.sum_map, Finset.sum_product, piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun v _ => ?_
  exact congrArg g (idx10OfKeys_w2b_eq_sig10Pi_w2b u v)

def vec16OfRects_w2b_t4 : List (ℕ × ℕ) → Vec16
  | [] => {}
  | [(ia, ib)] => dist10_16_hist_w2b (histOf_w2b_t4 (t4w2bRectAt ia)) (histOf_w2b_t4 (t4w2bRectAt ib))
  | (ia, ib) :: rest =>
    (dist10_16_hist_w2b (histOf_w2b_t4 (t4w2bRectAt ia)) (histOf_w2b_t4 (t4w2bRectAt ib))).add (vec16OfRects_w2b_t4 rest)

private theorem vec16Eval_vec16OfRects_w2b_t4_cons (a b : ℕ) (rest : List (ℕ × ℕ)) (g : ℕ → ℕ) :
    vec16Eval (vec16OfRects_w2b_t4 ((a, b) :: rest)) g =
      vec16Eval (dist10_16_hist_w2b (histOf_w2b_t4 (t4w2bRectAt a)) (histOf_w2b_t4 (t4w2bRectAt b))) g +
        vec16Eval (vec16OfRects_w2b_t4 rest) g := by
  cases rest with
  | nil => simp [vec16OfRects_w2b_t4, vec16Eval_zero]
  | cons q rest' => simp [vec16OfRects_w2b_t4, vec16Eval_add]

theorem sum_biUnion_rectPi10_map_T10_T4_w2b : ∀ (l : List (ℕ × ℕ)),
    w2bRectListPairwiseDisj l = true →
    (∀ p ∈ l, p.1 < 152 ∧ p.2 < 152) →
    ∀ (g : ℕ → ℕ),
      ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (l.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2),
          g (sig10Pi_w2b z) =
        vec16Eval (vec16OfRects_w2b_t4 l) g
  | [], _, _, g => by simp [vec16OfRects_w2b_t4, vec16Eval_zero]
  | (a, b) :: rest, hdisj, hb, g => by
    simp only [w2bRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hba := hb (a, b) (by simp)
    have hsep : Sep (strongPowPi C7 10) (rectPi10_w2b a b)
        (rest.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
      exact rectPi10_w2b_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq
    have hmap : Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (rectPi10_w2b a b) =
        prodSet (piSet5 (t4w2bRectAt a)) (piSet5 (t4w2bRectAt b)) := by
      rw [rectPi10_w2b, T10_T4_pi_iso]
      change Finset.map _ (prodSet (piSet5 (w2bRectAt a)) (piSet5 (w2bRectAt b))) = _
      rw [prodSet_map_iso]
      congr 1
      · exact piSet5_map_t4w2bRectAt a hba.1
      · exact piSet5_map_t4w2bRectAt b hba.2
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        hmap, ← eval_dist10_16_hist_w2b_t4_pi _ _ (t4w2bRectAt_key_cov a hba.1) (t4w2bRectAt_key_cov b hba.2),
        sum_biUnion_rectPi10_map_T10_T4_w2b rest hdisj.2 (fun q hq => hb q (by simp [hq])) g,
        vec16Eval_vec16OfRects_w2b_t4_cons]

theorem vec16OfRects_w2b_t4_out_eq : vec16OfRects_w2b_t4 w2bOutRects = d16_w2b_t4_TJout_val := by
  dsimp [vec16OfRects_w2b_t4, w2bOutRects]
  rw [h_t4w2bRect0_def, h_t4w2bRect1_def, h_t4w2bRect2_def, h_t4w2bRect3_def, h_t4w2bRect4_def, h_t4w2bRect5_def, h_t4w2bRect6_def, h_t4w2bRect7_def, h_t4w2bRect8_def, h_t4w2bRect9_def, h_t4w2bRect10_def, h_t4w2bRect11_def, h_t4w2bRect12_def, h_t4w2bRect13_def, h_t4w2bRect14_def, h_t4w2bRect15_def, h_t4w2bRect16_def, h_t4w2bRect17_def, h_t4w2bRect18_def, h_t4w2bRect19_def, h_t4w2bRect20_def, h_t4w2bRect21_def, h_t4w2bRect22_def, h_t4w2bRect23_def, h_t4w2bRect24_def, h_t4w2bRect25_def, h_t4w2bRect26_def, h_t4w2bRect27_def, h_t4w2bRect28_def, h_t4w2bRect29_def, h_t4w2bRect30_def, h_t4w2bRect31_def, h_t4w2bRect32_def, h_t4w2bRect33_def, h_t4w2bRect34_def, h_t4w2bRect35_def, h_t4w2bRect0_eq, h_t4w2bRect1_eq, h_t4w2bRect2_eq, h_t4w2bRect3_eq, h_t4w2bRect4_eq, h_t4w2bRect5_eq, h_t4w2bRect6_eq, h_t4w2bRect7_eq, h_t4w2bRect8_eq, h_t4w2bRect9_eq, h_t4w2bRect10_eq, h_t4w2bRect11_eq, h_t4w2bRect12_eq, h_t4w2bRect13_eq, h_t4w2bRect14_eq, h_t4w2bRect15_eq, h_t4w2bRect16_eq, h_t4w2bRect17_eq, h_t4w2bRect18_eq, h_t4w2bRect19_eq, h_t4w2bRect20_eq, h_t4w2bRect21_eq, h_t4w2bRect22_eq, h_t4w2bRect23_eq, h_t4w2bRect24_eq, h_t4w2bRect25_eq, h_t4w2bRect26_eq, h_t4w2bRect27_eq, h_t4w2bRect28_eq, h_t4w2bRect29_eq, h_t4w2bRect30_eq, h_t4w2bRect31_eq, h_t4w2bRect32_eq, h_t4w2bRect33_eq, h_t4w2bRect34_eq, h_t4w2bRect35_eq, v_w2b_t4_out_0_eq, v_w2b_t4_out_1_eq, v_w2b_t4_out_2_eq, v_w2b_t4_out_3_eq, v_w2b_t4_out_4_eq, v_w2b_t4_out_5_eq, v_w2b_t4_out_6_eq, v_w2b_t4_out_7_eq, v_w2b_t4_out_8_eq, v_w2b_t4_out_9_eq, v_w2b_t4_out_10_eq, v_w2b_t4_out_11_eq, v_w2b_t4_out_12_eq, v_w2b_t4_out_13_eq, v_w2b_t4_out_14_eq, v_w2b_t4_out_15_eq, v_w2b_t4_out_16_eq, v_w2b_t4_out_17_eq, v_w2b_t4_out_18_eq, d16_w2b_t4_TJout_val_eq]

theorem vec16OfRects_w2b_t4_in_eq : vec16OfRects_w2b_t4 w2bInRects = d16_w2b_t4_TJin_val := by
  dsimp [vec16OfRects_w2b_t4, w2bInRects, w2bInNotX1Rects, w2bInX1Rects]
  rw [h_t4w2bRect1_def, h_t4w2bRect2_def, h_t4w2bRect3_def, h_t4w2bRect8_def, h_t4w2bRect11_def, h_t4w2bRect26_def, h_t4w2bRect27_def, h_t4w2bRect28_def, h_t4w2bRect29_def, h_t4w2bRect31_def, h_t4w2bRect32_def, h_t4w2bRect35_def, h_t4w2bRect36_def, h_t4w2bRect37_def, h_t4w2bRect38_def, h_t4w2bRect39_def, h_t4w2bRect40_def, h_t4w2bRect41_def, h_t4w2bRect42_def, h_t4w2bRect43_def, h_t4w2bRect44_def, h_t4w2bRect45_def, h_t4w2bRect46_def, h_t4w2bRect47_def, h_t4w2bRect48_def, h_t4w2bRect49_def, h_t4w2bRect50_def, h_t4w2bRect51_def, h_t4w2bRect52_def, h_t4w2bRect53_def, h_t4w2bRect54_def, h_t4w2bRect55_def, h_t4w2bRect56_def, h_t4w2bRect57_def, h_t4w2bRect58_def, h_t4w2bRect59_def, h_t4w2bRect60_def, h_t4w2bRect61_def, h_t4w2bRect62_def, h_t4w2bRect63_def, h_t4w2bRect64_def, h_t4w2bRect65_def, h_t4w2bRect66_def, h_t4w2bRect67_def, h_t4w2bRect68_def, h_t4w2bRect69_def, h_t4w2bRect70_def, h_t4w2bRect71_def, h_t4w2bRect72_def, h_t4w2bRect73_def, h_t4w2bRect74_def, h_t4w2bRect75_def, h_t4w2bRect76_def, h_t4w2bRect77_def, h_t4w2bRect78_def, h_t4w2bRect79_def, h_t4w2bRect80_def, h_t4w2bRect81_def, h_t4w2bRect82_def, h_t4w2bRect83_def, h_t4w2bRect84_def, h_t4w2bRect85_def, h_t4w2bRect86_def, h_t4w2bRect87_def, h_t4w2bRect88_def, h_t4w2bRect89_def, h_t4w2bRect90_def, h_t4w2bRect91_def, h_t4w2bRect92_def, h_t4w2bRect93_def, h_t4w2bRect94_def, h_t4w2bRect95_def, h_t4w2bRect96_def, h_t4w2bRect97_def, h_t4w2bRect98_def, h_t4w2bRect99_def, h_t4w2bRect100_def, h_t4w2bRect101_def, h_t4w2bRect102_def, h_t4w2bRect103_def, h_t4w2bRect104_def, h_t4w2bRect105_def, h_t4w2bRect106_def, h_t4w2bRect107_def, h_t4w2bRect108_def, h_t4w2bRect109_def, h_t4w2bRect110_def, h_t4w2bRect111_def, h_t4w2bRect112_def, h_t4w2bRect113_def, h_t4w2bRect114_def, h_t4w2bRect115_def, h_t4w2bRect116_def, h_t4w2bRect117_def, h_t4w2bRect118_def, h_t4w2bRect119_def, h_t4w2bRect120_def, h_t4w2bRect121_def, h_t4w2bRect122_def, h_t4w2bRect123_def, h_t4w2bRect124_def, h_t4w2bRect125_def, h_t4w2bRect126_def, h_t4w2bRect127_def, h_t4w2bRect128_def, h_t4w2bRect129_def, h_t4w2bRect130_def, h_t4w2bRect131_def, h_t4w2bRect132_def, h_t4w2bRect133_def, h_t4w2bRect134_def, h_t4w2bRect135_def, h_t4w2bRect136_def, h_t4w2bRect137_def, h_t4w2bRect138_def, h_t4w2bRect139_def, h_t4w2bRect140_def, h_t4w2bRect141_def, h_t4w2bRect142_def, h_t4w2bRect143_def, h_t4w2bRect144_def, h_t4w2bRect145_def, h_t4w2bRect146_def, h_t4w2bRect147_def, h_t4w2bRect148_def, h_t4w2bRect149_def, h_t4w2bRect150_def, h_t4w2bRect151_def, h_t4w2bRect1_eq, h_t4w2bRect2_eq, h_t4w2bRect3_eq, h_t4w2bRect8_eq, h_t4w2bRect11_eq, h_t4w2bRect26_eq, h_t4w2bRect27_eq, h_t4w2bRect28_eq, h_t4w2bRect29_eq, h_t4w2bRect31_eq, h_t4w2bRect32_eq, h_t4w2bRect35_eq, h_t4w2bRect36_eq, h_t4w2bRect37_eq, h_t4w2bRect38_eq, h_t4w2bRect39_eq, h_t4w2bRect40_eq, h_t4w2bRect41_eq, h_t4w2bRect42_eq, h_t4w2bRect43_eq, h_t4w2bRect44_eq, h_t4w2bRect45_eq, h_t4w2bRect46_eq, h_t4w2bRect47_eq, h_t4w2bRect48_eq, h_t4w2bRect49_eq, h_t4w2bRect50_eq, h_t4w2bRect51_eq, h_t4w2bRect52_eq, h_t4w2bRect53_eq, h_t4w2bRect54_eq, h_t4w2bRect55_eq, h_t4w2bRect56_eq, h_t4w2bRect57_eq, h_t4w2bRect58_eq, h_t4w2bRect59_eq, h_t4w2bRect60_eq, h_t4w2bRect61_eq, h_t4w2bRect62_eq, h_t4w2bRect63_eq, h_t4w2bRect64_eq, h_t4w2bRect65_eq, h_t4w2bRect66_eq, h_t4w2bRect67_eq, h_t4w2bRect68_eq, h_t4w2bRect69_eq, h_t4w2bRect70_eq, h_t4w2bRect71_eq, h_t4w2bRect72_eq, h_t4w2bRect73_eq, h_t4w2bRect74_eq, h_t4w2bRect75_eq, h_t4w2bRect76_eq, h_t4w2bRect77_eq, h_t4w2bRect78_eq, h_t4w2bRect79_eq, h_t4w2bRect80_eq, h_t4w2bRect81_eq, h_t4w2bRect82_eq, h_t4w2bRect83_eq, h_t4w2bRect84_eq, h_t4w2bRect85_eq, h_t4w2bRect86_eq, h_t4w2bRect87_eq, h_t4w2bRect88_eq, h_t4w2bRect89_eq, h_t4w2bRect90_eq, h_t4w2bRect91_eq, h_t4w2bRect92_eq, h_t4w2bRect93_eq, h_t4w2bRect94_eq, h_t4w2bRect95_eq, h_t4w2bRect96_eq, h_t4w2bRect97_eq, h_t4w2bRect98_eq, h_t4w2bRect99_eq, h_t4w2bRect100_eq, h_t4w2bRect101_eq, h_t4w2bRect102_eq, h_t4w2bRect103_eq, h_t4w2bRect104_eq, h_t4w2bRect105_eq, h_t4w2bRect106_eq, h_t4w2bRect107_eq, h_t4w2bRect108_eq, h_t4w2bRect109_eq, h_t4w2bRect110_eq, h_t4w2bRect111_eq, h_t4w2bRect112_eq, h_t4w2bRect113_eq, h_t4w2bRect114_eq, h_t4w2bRect115_eq, h_t4w2bRect116_eq, h_t4w2bRect117_eq, h_t4w2bRect118_eq, h_t4w2bRect119_eq, h_t4w2bRect120_eq, h_t4w2bRect121_eq, h_t4w2bRect122_eq, h_t4w2bRect123_eq, h_t4w2bRect124_eq, h_t4w2bRect125_eq, h_t4w2bRect126_eq, h_t4w2bRect127_eq, h_t4w2bRect128_eq, h_t4w2bRect129_eq, h_t4w2bRect130_eq, h_t4w2bRect131_eq, h_t4w2bRect132_eq, h_t4w2bRect133_eq, h_t4w2bRect134_eq, h_t4w2bRect135_eq, h_t4w2bRect136_eq, h_t4w2bRect137_eq, h_t4w2bRect138_eq, h_t4w2bRect139_eq, h_t4w2bRect140_eq, h_t4w2bRect141_eq, h_t4w2bRect142_eq, h_t4w2bRect143_eq, h_t4w2bRect144_eq, h_t4w2bRect145_eq, h_t4w2bRect146_eq, h_t4w2bRect147_eq, h_t4w2bRect148_eq, h_t4w2bRect149_eq, h_t4w2bRect150_eq, h_t4w2bRect151_eq, v_w2b_t4_in_0_eq, v_w2b_t4_in_1_eq, v_w2b_t4_in_2_eq, v_w2b_t4_in_3_eq, v_w2b_t4_in_4_eq, v_w2b_t4_in_5_eq, v_w2b_t4_in_6_eq, v_w2b_t4_in_7_eq, v_w2b_t4_in_8_eq, v_w2b_t4_in_9_eq, v_w2b_t4_in_10_eq, v_w2b_t4_in_11_eq, v_w2b_t4_in_12_eq, v_w2b_t4_in_13_eq, v_w2b_t4_in_14_eq, v_w2b_t4_in_15_eq, v_w2b_t4_in_16_eq, v_w2b_t4_in_17_eq, v_w2b_t4_in_18_eq, v_w2b_t4_in_19_eq, v_w2b_t4_in_20_eq, v_w2b_t4_in_21_eq, v_w2b_t4_in_22_eq, v_w2b_t4_in_23_eq, v_w2b_t4_in_24_eq, v_w2b_t4_in_25_eq, v_w2b_t4_in_26_eq, v_w2b_t4_in_27_eq, v_w2b_t4_in_28_eq, v_w2b_t4_in_29_eq, v_w2b_t4_in_30_eq, v_w2b_t4_in_31_eq, v_w2b_t4_in_32_eq, v_w2b_t4_in_33_eq, v_w2b_t4_in_34_eq, v_w2b_t4_in_35_eq, v_w2b_t4_in_36_eq, v_w2b_t4_in_37_eq, v_w2b_t4_in_38_eq, v_w2b_t4_in_39_eq, v_w2b_t4_in_40_eq, v_w2b_t4_in_41_eq, v_w2b_t4_in_42_eq, v_w2b_t4_in_43_eq, v_w2b_t4_in_44_eq, v_w2b_t4_in_45_eq, v_w2b_t4_in_46_eq, v_w2b_t4_in_47_eq, v_w2b_t4_in_48_eq, v_w2b_t4_in_49_eq, v_w2b_t4_in_50_eq, v_w2b_t4_in_51_eq, v_w2b_t4_in_52_eq, v_w2b_t4_in_53_eq, v_w2b_t4_in_54_eq, v_w2b_t4_in_55_eq, v_w2b_t4_in_56_eq, v_w2b_t4_in_57_eq, v_w2b_t4_in_58_eq, v_w2b_t4_in_59_eq, v_w2b_t4_in_60_eq, v_w2b_t4_in_61_eq, v_w2b_t4_in_62_eq, v_w2b_t4_in_63_eq, v_w2b_t4_in_64_eq, v_w2b_t4_in_65_eq, v_w2b_t4_in_66_eq, d16_w2b_t4_TJin_val_eq]

theorem sum_T10_T4_w2b_J10_out (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding J10w2b_out, g (sig10Pi_w2b z) = vec16Eval d16_w2b_t4_TJout_val g := by
  rw [J10w2b_out_def, sum_biUnion_rectPi10_map_T10_T4_w2b w2bOutRects w2bOutRects_disj w2bOutRects_bound g, vec16OfRects_w2b_t4_out_eq]

theorem sum_T10_T4_w2b_J10_in (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding J10w2b_in, g (sig10Pi_w2b z) = vec16Eval d16_w2b_t4_TJin_val g := by
  rw [J10w2b_in_def, sum_biUnion_rectPi10_map_T10_T4_w2b w2bInRects w2bInRects_disj w2bInRects_bound g, vec16OfRects_w2b_t4_in_eq]

private theorem map_toEquiv_eq_prodSet_w18 {dL dR : ℕ}
    (A : Finset (Fin dL → ZMod 7)) (B : Finset (Fin dR → ZMod 7)) :
    Finset.map (strongProdIsoAdd C7 dL dR).toEquiv.toEmbedding (A ×ˢ B) = prodSet A B := by
  rw [← prodSet_def]

private theorem R10A_P_BOHV_eq_w18 :
    R10A.P .B = prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .V) (baseR5.P .D) ∪
        prodSet (baseR5.P .H) (baseR5.P .A) ∪ prodSet (baseR5.P .A) (baseR5.P .V) ∪
        prodSet (baseR5.P .D) (baseR5.P .H) ∧
    R10A.P .O = prodSet (baseR5.P .O) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .O) ∧
    R10A.P .H = prodSet (baseR5.P .V) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .V) ∧
    R10A.P .V = prodSet (baseR5.P .H) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .H) ∧
    R10A.P .A = prodSet (baseR5.P .D) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .D) ∧
    R10A.P .D = prodSet (baseR5.P .A) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .A) := by
  rw [R10A_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_w18]
  refine ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem sum_T10A_T4_w2b_P_B (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .B), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_B_val g := by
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
  rw [R10A_P_BOHV_eq_w18.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.2.2.2, hb.2.2.2.1, hb.2.2.2.2.2.1, hb.2.2.1]
  simp only [T10_T4_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4B5_map_ok t4B5_card_eq,
      piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq,
      piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq,
      piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq,
      piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4B5_w2b_key_cov t4B5_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4PV5_w2b_key_cov t4XH5_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4PH5_w2b_key_cov t4XV5_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4XV5_w2b_key_cov t4PV5_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4XH5_w2b_key_cov t4PH5_w2b_key_cov,
      h_t4B5_w2b_eq, h_t4PV5_w2b_eq, h_t4XH5_w2b_eq, h_t4PH5_w2b_eq, h_t4XV5_w2b_eq,
      ← d16_w2b_t4_R10A_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T10A_T4_w2b_P_O (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .O), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (baseR5.hsep .O .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_w18.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.1, hb.2.1]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4S5_map_ok t4S5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4S5_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4S5_w2b_key_cov,
      h_t4S5_w2b_eq, h_t4X05_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_O_val_eq]

theorem sum_T10A_T4_w2b_P_H (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .H), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (baseR5.hsep .V .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_w18.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.2, hb.2.1]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4PV5_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4PV5_w2b_key_cov,
      h_t4PV5_w2b_eq, h_t4X05_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_H_val_eq]

theorem sum_T10A_T4_w2b_P_V (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .V), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (baseR5.hsep .H .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_w18.2.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.1, hb.2.1]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4PH5_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4PH5_w2b_key_cov,
      h_t4PH5_w2b_eq, h_t4X05_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_V_val_eq]

theorem sum_T10A_T4_w2b_P_A (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .A), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_A_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .D) (Or.inl (baseR5.hsep .D .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_w18.2.2.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.1, hb.2.1]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4XH5_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4XH5_w2b_key_cov,
      h_t4XH5_w2b_eq, h_t4X05_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_A_val_eq]

theorem sum_T10A_T4_w2b_P_D (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .D), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_D_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .A) (Or.inl (baseR5.hsep .A .N rfl))).disjoint
  rw [R10A_P_BOHV_eq_w18.2.2.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.1, hb.2.1]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq, piSet5_map_T4 t4X05_map_ok t4X05_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4XV5_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4XV5_w2b_key_cov,
      h_t4XV5_w2b_eq, h_t4X05_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_D_val_eq]

theorem sum_T10A_T4_w2b_P_N (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_T4_pi_iso.toRelEmbedding.toEmbedding (R10A.P .N), g (sig10Pi_w2b z) =
      vec16Eval d16_w2b_t4_R10A_N_val g := by
  have hsep5 : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq, ← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.1, ← baseR5_P_eq.2.2.2.1]
    exact Sep.union_right (baseR5.hsep .N .A rfl) (baseR5.hsep .N .D rfl)
  have h12 := (prodSet_sep (B₁ := piSet5 tX05) (B₂ := piSet5 tX15) (Or.inl hsep5)).disjoint
  rw [R10A_N_eq_R10_N, R10_N_eq_X0_10, X0_10]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T10_T4_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4X15_map_ok t4X15_card_eq]
  rw [← eval_dist10_16_hist_w2b_t4_pi _ _ t4X05_w2b_key_cov t4X05_w2b_key_cov,
      ← eval_dist10_16_hist_w2b_t4_pi _ _ t4X15_w2b_key_cov t4X15_w2b_key_cov,
      h_t4X05_w2b_eq, h_t4X15_w2b_eq, ← vec16Eval_add, d16_w2b_t4_R10A_N_val_eq]

private theorem d5_T4_B5_hi_w18 : d5_T4_B5_val.v8 = 0 ∧ d5_T4_B5_val.v9 = 0 ∧ d5_T4_B5_val.v10 = 0 ∧ d5_T4_B5_val.v11 = 0 ∧
    d5_T4_B5_val.v12 = 0 ∧ d5_T4_B5_val.v13 = 0 ∧ d5_T4_B5_val.v14 = 0 ∧ d5_T4_B5_val.v15 = 0 := by decide
private theorem d5_T32_B5_hi_w18 : d5_T32_B5_val.v8 = 0 ∧ d5_T32_B5_val.v9 = 0 ∧ d5_T32_B5_val.v10 = 0 ∧ d5_T32_B5_val.v11 = 0 ∧
    d5_T32_B5_val.v12 = 0 ∧ d5_T32_B5_val.v13 = 0 ∧ d5_T32_B5_val.v14 = 0 ∧ d5_T32_B5_val.v15 = 0 := by decide
private theorem d5_T4_S5_hi_w18 : d5_T4_S5_val.v8 = 0 ∧ d5_T4_S5_val.v9 = 0 ∧ d5_T4_S5_val.v10 = 0 ∧ d5_T4_S5_val.v11 = 0 ∧
    d5_T4_S5_val.v12 = 0 ∧ d5_T4_S5_val.v13 = 0 ∧ d5_T4_S5_val.v14 = 0 ∧ d5_T4_S5_val.v15 = 0 := by decide
private theorem d5_T32_S5_hi_w18 : d5_T32_S5_val.v8 = 0 ∧ d5_T32_S5_val.v9 = 0 ∧ d5_T32_S5_val.v10 = 0 ∧ d5_T32_S5_val.v11 = 0 ∧
    d5_T32_S5_val.v12 = 0 ∧ d5_T32_S5_val.v13 = 0 ∧ d5_T32_S5_val.v14 = 0 ∧ d5_T32_S5_val.v15 = 0 := by decide
private theorem d5_T4_PH5_hi_w18 : d5_T4_PH5_val.v8 = 0 ∧ d5_T4_PH5_val.v9 = 0 ∧ d5_T4_PH5_val.v10 = 0 ∧ d5_T4_PH5_val.v11 = 0 ∧
    d5_T4_PH5_val.v12 = 0 ∧ d5_T4_PH5_val.v13 = 0 ∧ d5_T4_PH5_val.v14 = 0 ∧ d5_T4_PH5_val.v15 = 0 := by decide
private theorem d5_T32_PH5_hi_w18 : d5_T32_PH5_val.v8 = 0 ∧ d5_T32_PH5_val.v9 = 0 ∧ d5_T32_PH5_val.v10 = 0 ∧ d5_T32_PH5_val.v11 = 0 ∧
    d5_T32_PH5_val.v12 = 0 ∧ d5_T32_PH5_val.v13 = 0 ∧ d5_T32_PH5_val.v14 = 0 ∧ d5_T32_PH5_val.v15 = 0 := by decide
private theorem d5_T4_PV5_hi_w18 : d5_T4_PV5_val.v8 = 0 ∧ d5_T4_PV5_val.v9 = 0 ∧ d5_T4_PV5_val.v10 = 0 ∧ d5_T4_PV5_val.v11 = 0 ∧
    d5_T4_PV5_val.v12 = 0 ∧ d5_T4_PV5_val.v13 = 0 ∧ d5_T4_PV5_val.v14 = 0 ∧ d5_T4_PV5_val.v15 = 0 := by decide
private theorem d5_T32_PV5_hi_w18 : d5_T32_PV5_val.v8 = 0 ∧ d5_T32_PV5_val.v9 = 0 ∧ d5_T32_PV5_val.v10 = 0 ∧ d5_T32_PV5_val.v11 = 0 ∧
    d5_T32_PV5_val.v12 = 0 ∧ d5_T32_PV5_val.v13 = 0 ∧ d5_T32_PV5_val.v14 = 0 ∧ d5_T32_PV5_val.v15 = 0 := by decide
private theorem d5_T4_X05_hi_w18 : d5_T4_X05_val.v8 = 0 ∧ d5_T4_X05_val.v9 = 0 ∧ d5_T4_X05_val.v10 = 0 ∧ d5_T4_X05_val.v11 = 0 ∧
    d5_T4_X05_val.v12 = 0 ∧ d5_T4_X05_val.v13 = 0 ∧ d5_T4_X05_val.v14 = 0 ∧ d5_T4_X05_val.v15 = 0 := by decide
private theorem d5_T32_X05_hi_w18 : d5_T32_X05_val.v8 = 0 ∧ d5_T32_X05_val.v9 = 0 ∧ d5_T32_X05_val.v10 = 0 ∧ d5_T32_X05_val.v11 = 0 ∧
    d5_T32_X05_val.v12 = 0 ∧ d5_T32_X05_val.v13 = 0 ∧ d5_T32_X05_val.v14 = 0 ∧ d5_T32_X05_val.v15 = 0 := by decide
private theorem d5_T4_XH5_hi_w18 : d5_T4_XH5_val.v8 = 0 ∧ d5_T4_XH5_val.v9 = 0 ∧ d5_T4_XH5_val.v10 = 0 ∧ d5_T4_XH5_val.v11 = 0 ∧
    d5_T4_XH5_val.v12 = 0 ∧ d5_T4_XH5_val.v13 = 0 ∧ d5_T4_XH5_val.v14 = 0 ∧ d5_T4_XH5_val.v15 = 0 := by decide
private theorem d5_T32_XH5_hi_w18 : d5_T32_XH5_val.v8 = 0 ∧ d5_T32_XH5_val.v9 = 0 ∧ d5_T32_XH5_val.v10 = 0 ∧ d5_T32_XH5_val.v11 = 0 ∧
    d5_T32_XH5_val.v12 = 0 ∧ d5_T32_XH5_val.v13 = 0 ∧ d5_T32_XH5_val.v14 = 0 ∧ d5_T32_XH5_val.v15 = 0 := by decide
private theorem d5_T4_XV5_hi_w18 : d5_T4_XV5_val.v8 = 0 ∧ d5_T4_XV5_val.v9 = 0 ∧ d5_T4_XV5_val.v10 = 0 ∧ d5_T4_XV5_val.v11 = 0 ∧
    d5_T4_XV5_val.v12 = 0 ∧ d5_T4_XV5_val.v13 = 0 ∧ d5_T4_XV5_val.v14 = 0 ∧ d5_T4_XV5_val.v15 = 0 := by decide
private theorem d5_T32_XV5_hi_w18 : d5_T32_XV5_val.v8 = 0 ∧ d5_T32_XV5_val.v9 = 0 ∧ d5_T32_XV5_val.v10 = 0 ∧ d5_T32_XV5_val.v11 = 0 ∧
    d5_T32_XV5_val.v12 = 0 ∧ d5_T32_XV5_val.v13 = 0 ∧ d5_T32_XV5_val.v14 = 0 ∧ d5_T32_XV5_val.v15 = 0 := by decide
private theorem d5_T4_X15_hi_w18 : d5_T4_X15_val.v8 = 0 ∧ d5_T4_X15_val.v9 = 0 ∧ d5_T4_X15_val.v10 = 0 ∧ d5_T4_X15_val.v11 = 0 ∧
    d5_T4_X15_val.v12 = 0 ∧ d5_T4_X15_val.v13 = 0 ∧ d5_T4_X15_val.v14 = 0 ∧ d5_T4_X15_val.v15 = 0 := by decide
private theorem d5_T32_X15_hi_w18 : d5_T32_X15_val.v8 = 0 ∧ d5_T32_X15_val.v9 = 0 ∧ d5_T32_X15_val.v10 = 0 ∧ d5_T32_X15_val.v11 = 0 ∧
    d5_T32_X15_val.v12 = 0 ∧ d5_T32_X15_val.v13 = 0 ∧ d5_T32_X15_val.v14 = 0 ∧ d5_T32_X15_val.v15 = 0 := by decide

private theorem R15_JJ_w2b_P_BOHV_eq_w18 :
    R15_JJ_w2b.P .B = prodSet (R10A.P .B) (baseR5.P .B) ∪ prodSet (R10A.P .H) (baseR5.P .D) ∪
        prodSet (R10A.P .V) (baseR5.P .A) ∪ prodSet (R10A.P .D) (baseR5.P .V) ∪
        prodSet (R10A.P .A) (baseR5.P .H) ∧
    R15_JJ_w2b.P .O = prodSet (R10A.P .O) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .O) ∧
    R15_JJ_w2b.P .H = prodSet (R10A.P .H) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .V) ∧
    R15_JJ_w2b.P .V = prodSet (R10A.P .V) (baseR5.P .N) ∪ prodSet (R10A.P .N) (baseR5.P .H) := by
  rw [R15_JJ_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
    map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

private theorem R15_het_w2b_P_BOHV_eq_w18 :
    R15_het_w2b.P .B = prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D) ∪
        prodSet (R10.P .V) (baseR5.P .A) ∪ prodSet (R10.P .D) (baseR5.P .V) ∪
        prodSet (R10.P .A) (baseR5.P .H) ∧
    R15_het_w2b.P .O = prodSet (R10.P .O) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .O) ∧
    R15_het_w2b.P .H = prodSet (R10.P .H) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .V) ∧
    R15_het_w2b.P .V = prodSet (R10.P .V) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .H) := by
  rw [R15_het_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
    map_toEquiv_eq_prodSet_w18, inp10_w2b_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T15_JJ_444_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .B), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_B_val g := by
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
  rw [R15_JJ_w2b_P_BOHV_eq_w18.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  simp only [T15_444_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have m_B5 := piSet5_map_T4 t4B5_map_ok t4B5_card_eq
  have m_XH5 := piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq
  have m_XV5 := piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq
  have m_PV5 := piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq
  have m_PH5 := piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq
  rw [m_B5, m_XH5, m_XV5, m_PV5, m_PH5]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_B d5_T4_B5_val_eq d5_T4_B5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_H d5_T4_XH5_val_eq d5_T4_XH5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_V d5_T4_XV5_val_eq d5_T4_XV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_D d5_T4_PV5_val_eq d5_T4_PV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_A d5_T4_PH5_val_eq d5_T4_PH5_hi_w18 g,
      ← d15_JJ_444_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_JJ_444_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .O), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10A.hsep .O .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4S5_map_ok t4S5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_O d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T4_S5_val_eq d5_T4_S5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_O_val_eq]

theorem sum_T15_JJ_444_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .H), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10A.hsep .H .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4PV5_map_ok t4PV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_H d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T4_PV5_val_eq d5_T4_PV5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_H_val_eq]

theorem sum_T15_JJ_444_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .V), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10A.hsep .V .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4PH5_map_ok t4PH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_V d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T4_PH5_val_eq d5_T4_PH5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_V_val_eq]

theorem sum_T15_JJ_444_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .N), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_N_val g := by
  have hsep_jo : Sep (strongPowPi C7 10) J10w2b_out (R10A.P .N) := by
    rw [R10A_N_eq_R10_N]; exact J10w2b_out_sep_R10N
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl hsep_jo.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_JJ_w2b.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
    rw [Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4X15_map_ok t4X15_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_N d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_out d5_T4_X15_val_eq d5_T4_X15_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_N_val_eq]

theorem sum_T15_JJ_444_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .A), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_A_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hS : R15_JJ_w2b.P .A = prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4XH5_map_ok t4XH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_A d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_in d5_T4_XH5_val_eq d5_T4_XH5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_A_val_eq]

theorem sum_T15_JJ_444_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .D), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_444_D_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hS : R15_JJ_w2b.P .D = prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_444_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T4 t4X05_map_ok t4X05_card_eq, piSet5_map_T4 t4XV5_map_ok t4XV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_T4_w2b_P_D d5_T4_X05_val_eq d5_T4_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_T4_w2b_J10_in d5_T4_XV5_val_eq d5_T4_XV5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_444_D_val_eq]

def d15JJ_444Vec : Letter → Vec16
  | .B => d15_JJ_444_B_val
  | .N => d15_JJ_444_N_val
  | .A => d15_JJ_444_A_val
  | .D => d15_JJ_444_D_val
  | .O => d15_JJ_444_O_val
  | .H => d15_JJ_444_H_val
  | .V => d15_JJ_444_V_val

theorem sum_T15_JJ_444_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15JJ_444Vec l) g := by
  cases l
  · exact sum_T15_JJ_444_P_B g
  · exact sum_T15_JJ_444_P_N g
  · exact sum_T15_JJ_444_P_A g
  · exact sum_T15_JJ_444_P_D g
  · exact sum_T15_JJ_444_P_O g
  · exact sum_T15_JJ_444_P_H g
  · exact sum_T15_JJ_444_P_V g

theorem sum_T15_het_5532_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .B), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_B_val g := by
  have sL := R10.hsep; have sR := baseR5.hsep
  have h12 := (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .D) (Or.inl (sL .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .A) (Or.inl (sL .B .V rfl)))
    (prodSet_sep (A₁ := R10.P .H) (A₂ := R10.P .V) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R10.P .B) (A₂ := R10.P .D) (Or.inr (sR .B .V rfl)))
    (prodSet_sep (A₁ := R10.P .H) (A₂ := R10.P .D) (Or.inr (sR .D .V rfl))))
    (prodSet_sep (B₁ := baseR5.P .A) (B₂ := baseR5.P .V) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R10.P .B) (A₂ := R10.P .A) (Or.inr (sR .B .H rfl)))
    (prodSet_sep (B₁ := baseR5.P .D) (B₂ := baseR5.P .H) (Or.inl (sL .H .A rfl))))
    (prodSet_sep (A₁ := R10.P .V) (A₂ := R10.P .A) (Or.inr (sR .A .H rfl))))
    (prodSet_sep (B₁ := baseR5.P .V) (B₂ := baseR5.P .H) (Or.inl (sL .D .A rfl)))).disjoint
  rw [R15_het_w2b_P_BOHV_eq_w18.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  simp only [T15_5532_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have m_B5 := piSet5_map_T32 t32B5_map_ok t32B5_card_eq
  have m_XH5 := piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq
  have m_XV5 := piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq
  have m_PV5 := piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq
  have m_PH5 := piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq
  rw [m_B5, m_XH5, m_XV5, m_PV5, m_PH5]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_B d5_T32_B5_val_eq d5_T32_B5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_H d5_T32_XH5_val_eq d5_T32_XH5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_V d5_T32_XV5_val_eq d5_T32_XV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_D d5_T32_PV5_val_eq d5_T32_PV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_A d5_T32_PH5_val_eq d5_T32_PH5_hi_w18 g,
      ← d15_het_5532_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_het_5532_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .O), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10.hsep .O .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq_w18.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32S5_map_ok t32S5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_O d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_T32_S5_val_eq d5_T32_S5_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_O_val_eq]

theorem sum_T15_het_5532_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .H), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10.hsep .H .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq_w18.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_H d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_T32_PV5_val_eq d5_T32_PV5_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_H_val_eq]

theorem sum_T15_het_5532_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .V), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10.hsep .V .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq_w18.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_V d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_T32_PH5_val_eq d5_T32_PH5_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_V_val_eq]

theorem sum_T15_het_5532_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .N), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_N_val g := by
  have hsep_jo : Sep (strongPowPi C7 10) J10w2b_out (R10.P .N) := by
    exact J10w2b_out_sep_R10N
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl hsep_jo.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_het_w2b.P .N = prodSet (R10.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10_w2b_fields]
    rw [Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32X15_map_ok t32X15_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_N d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_out d5_T32_X15_val_eq d5_T32_X15_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_N_val_eq]

theorem sum_T15_het_5532_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .A), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_A_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hS : R15_het_w2b.P .A = prodSet (R10.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_A d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_T32_XH5_val_eq d5_T32_XH5_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_A_val_eq]

theorem sum_T15_het_5532_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .D), g (sig15Pi_w2b w) =
      vec16Eval d15_het_5532_D_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hS : R15_het_w2b.P .D = prodSet (R10.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_D d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_T32_XV5_val_eq d5_T32_XV5_hi_w18 g,
      ← vec16Eval_add, d15_het_5532_D_val_eq]

def d15het_5532Vec : Letter → Vec16
  | .B => d15_het_5532_B_val
  | .N => d15_het_5532_N_val
  | .A => d15_het_5532_A_val
  | .D => d15_het_5532_D_val
  | .O => d15_het_5532_O_val
  | .H => d15_het_5532_H_val
  | .V => d15_het_5532_V_val

theorem sum_T15_het_5532_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15het_5532Vec l) g := by
  cases l
  · exact sum_T15_het_5532_P_B g
  · exact sum_T15_het_5532_P_N g
  · exact sum_T15_het_5532_P_A g
  · exact sum_T15_het_5532_P_D g
  · exact sum_T15_het_5532_P_O g
  · exact sum_T15_het_5532_P_H g
  · exact sum_T15_het_5532_P_V g

theorem sum_T15_JJ_5532_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .B), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_B_val g := by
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
  rw [R15_JJ_w2b_P_BOHV_eq_w18.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  simp only [T15_5532_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have m_B5 := piSet5_map_T32 t32B5_map_ok t32B5_card_eq
  have m_XH5 := piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq
  have m_XV5 := piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq
  have m_PV5 := piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq
  have m_PH5 := piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq
  rw [m_B5, m_XH5, m_XV5, m_PV5, m_PH5]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_B d5_T32_B5_val_eq d5_T32_B5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_H d5_T32_XH5_val_eq d5_T32_XH5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_V d5_T32_XV5_val_eq d5_T32_XV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_D d5_T32_PV5_val_eq d5_T32_PV5_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_A d5_T32_PH5_val_eq d5_T32_PH5_hi_w18 g,
      ← d15_JJ_5532_B_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_JJ_5532_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .O), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_O_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10A.hsep .O .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32S5_map_ok t32S5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_O d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_T32_S5_val_eq d5_T32_S5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_O_val_eq]

theorem sum_T15_JJ_5532_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .H), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_H_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10A.hsep .H .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PV5_map_ok t32PV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_H d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_T32_PV5_val_eq d5_T32_PV5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_H_val_eq]

theorem sum_T15_JJ_5532_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .V), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_V_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10A.hsep .V .N rfl))).disjoint
  rw [R15_JJ_w2b_P_BOHV_eq_w18.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32PH5_map_ok t32PH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_V d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_T32_PH5_val_eq d5_T32_PH5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_V_val_eq]

theorem sum_T15_JJ_5532_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .N), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_N_val g := by
  have hsep_jo : Sep (strongPowPi C7 10) J10w2b_out (R10A.P .N) := by
    rw [R10A_N_eq_R10_N]; exact J10w2b_out_sep_R10N
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl hsep_jo.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_JJ_w2b.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
    rw [Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32X15_map_ok t32X15_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_N d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_out d5_T32_X15_val_eq d5_T32_X15_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_N_val_eq]

theorem sum_T15_JJ_5532_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .A), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_A_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hS : R15_JJ_w2b.P .A = prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XH5_map_ok t32XH5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_A d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_T32_XH5_val_eq d5_T32_XH5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_A_val_eq]

theorem sum_T15_JJ_5532_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P .D), g (sig15Pi_w2b w) =
      vec16Eval d15_JJ_5532_D_val g := by
  have h12 := (prodSet_sep (A₁ := R10A.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hS : R15_JJ_w2b.P .D = prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_JJ_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union,
      map_toEquiv_eq_prodSet_w18, inp10A_JJ_w2b_fields]
  rw [hS, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_5532_pi_iso]; rw [prodSet_map_iso, prodSet_map_iso]
  rw [piSet5_map_T32 t32X05_map_ok t32X05_card_eq, piSet5_map_T32 t32XV5_map_ok t32XV5_card_eq]
  rw [eval_lift15_prod_w2b sum_T10A_w2b_P_D d5_T32_X05_val_eq d5_T32_X05_hi_w18 g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_T32_XV5_val_eq d5_T32_XV5_hi_w18 g,
      ← vec16Eval_add, d15_JJ_5532_D_val_eq]

def d15JJ_5532Vec : Letter → Vec16
  | .B => d15_JJ_5532_B_val
  | .N => d15_JJ_5532_N_val
  | .A => d15_JJ_5532_A_val
  | .D => d15_JJ_5532_D_val
  | .O => d15_JJ_5532_O_val
  | .H => d15_JJ_5532_H_val
  | .V => d15_JJ_5532_V_val

theorem sum_T15_JJ_5532_P (l : Letter) (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P l), g (sig15Pi_w2b w) =
      vec16Eval (d15JJ_5532Vec l) g := by
  cases l
  · exact sum_T15_JJ_5532_P_B g
  · exact sum_T15_JJ_5532_P_N g
  · exact sum_T15_JJ_5532_P_A g
  · exact sum_T15_JJ_5532_P_D g
  · exact sum_T15_JJ_5532_P_O g
  · exact sum_T15_JJ_5532_P_H g
  · exact sum_T15_JJ_5532_P_V g

/-! ### Section 3: `J45_w18`, Avoidance Counts, `R70_B_w18`, `R60_B_w18`, `R165_w18`, and Main Bound -/

@[irreducible] def J45_w18 : Finset (Fin 45 → ZMod 7) :=
  J45_C21_raw.map T45_w18_pi_iso.toEquiv.toEmbedding

theorem J45_w18_def : J45_w18 = J45_C21_raw.map T45_w18_pi_iso.toEquiv.toEmbedding := by
  unfold J45_w18; rfl

theorem J45_w18_indep : (strongPowPi C7 45).IsIndepSet (J45_w18 : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w18_def]; exact isIndepSet_map_iso T45_w18_pi_iso J45_C21_raw_indep

theorem J45_w18_card : J45_w18.card = 121977107319906017802671 := by
  rw [J45_w18_def, Finset.card_map, J45_C21_raw_card]

open Classical in
noncomputable def J45_w18_out : Finset (Fin 45 → ZMod 7) :=
  J45_w18.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J45_w18_in : Finset (Fin 45 → ZMod 7) :=
  J45_w18 \ J45_w18_out

open Classical in
theorem J45_w18_out_indep : (strongPowPi C7 45).IsIndepSet (J45_w18_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_w18_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_w18_in_indep : (strongPowPi C7 45).IsIndepSet (J45_w18_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_w18_in; exact isIndepSet_subset J45_w18_indep Finset.sdiff_subset

open Classical in
theorem J45_w18_out_sep_in : Sep (strongPowPi C7 45) J45_w18_out J45_w18_in := by
  unfold J45_w18_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_w18_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_w18_out_sep_R45LN : Sep (strongPowPi C7 45) J45_w18_out (R45L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

private theorem avoid45_bit_eq_w18 (a1 a0 b3 b2 b1 b0 : Prop)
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
private theorem eval_block45_avoid_w18 (w : Letter × Letter × Letter) :
    ∑ x ∈ Finset.map T45_w18_pi_iso.toEquiv.toEmbedding (block45_c21 w),
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      J10ppData.countAvoid45
        (J10ppData.conv4 (d15JJ_444Vec w.1) (d15het_5532Vec (Letter.sigma w.2.1)))
        (d15JJ_5532Vec (Letter.sigma w.2.2)) := by
  have hmap45 : Finset.map T45_w18_pi_iso.toEquiv.toEmbedding (block45_c21 w) =
      prodSet (prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                       (Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P (Letter.sigma w.2.1))))
              (Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2))) := by
    rw [block45_c21, T45_w18_pi_iso, prodSet_map_iso T30_w18_pi_iso T15_5532_pi_iso]
    congr 1
    rw [T30_w18_pi_iso, prodSet_map_iso T15_444_pi_iso T15_5532_pi_iso]
    rfl
  rw [hmap45]
  have hA : ∀ h : ℕ → ℕ,
      ∑ z ∈ prodSet (Finset.map T15_444_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P w.1))
                    (Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P (Letter.sigma w.2.1))),
        h (sig30Pi_w2b z) = vec16Eval (J10ppData.conv4 (d15JJ_444Vec w.1) (d15het_5532Vec (Letter.sigma w.2.1))) h :=
    fun h => eval_conv4_prod_w2b (sum_T15_JJ_444_P w.1) (sum_T15_het_5532_P (Letter.sigma w.2.1)) h
  have hB : ∀ h : ℕ → ℕ,
      ∑ x ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
        h (sig15Pi_w2b x) = vec16Eval (d15JJ_5532Vec (Letter.sigma w.2.2)) h :=
    sum_T15_JJ_5532_P (Letter.sigma w.2.2)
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
    exact ite_congr (propext (avoid45_bit_eq_w18 _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
  refine (Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun x _ => hbit z x).trans ?_
  have hinner : ∀ z, ∑ x ∈ Finset.map T15_5532_pi_iso.toRelEmbedding.toEmbedding (R15_JJ_w2b.P (Letter.sigma w.2.2)),
      (if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0) =
      if sig30Pi_w2b z < 4 then vec16Eval (d15JJ_5532Vec (Letter.sigma w.2.2)) (fun sR =>
        if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0 := by
    intro z
    rw [if_pos (sig30Pi_w2b_lt z)]
    exact hB fun sR =>
      if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
  rw [Finset.sum_congr rfl fun z _ => hinner z]
  exact hA fun u =>
    if u < 4 then vec16Eval (d15JJ_5532Vec (Letter.sigma w.2.2)) (fun sR =>
      if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
           u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0

open Classical in
private theorem sum_biUnion_c21_avoid_w18 (l : List (Letter × Letter × Letter))
    (hs : c21PairwiseSep l = true) :
    ∑ x ∈ (l.toFinset.biUnion block45_c21).map T45_w18_pi_iso.toEquiv.toEmbedding,
        (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) x then 1 else 0) =
      (l.map fun w =>
        J10ppData.countAvoid45
          (J10ppData.conv4 (d15JJ_444Vec w.1) (d15het_5532Vec (Letter.sigma w.2.1)))
          (d15JJ_5532Vec (Letter.sigma w.2.2))).sum := by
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
        eval_block45_avoid_w18 u, ih hs.2, List.map_cons, List.sum_cons]

theorem J45_w18_out_card : J45_w18_out.card = 44535970210648602319904 := by
  classical
  rw [J45_w18_out, Finset.card_filter, J45_w18_def, J45_C21_raw_def]
  rw [sum_biUnion_c21_avoid_w18 C21List C21List_sep_ok]
  have hsig : ∀ l : Letter, Letter.sigma l = l.sigmaFun := fun _ => rfl
  simp only [C21List, List.map, List.sum_cons, List.sum_nil, hsig, Letter.sigmaFun,
      d15JJ_444Vec, d15het_5532Vec, d15JJ_5532Vec]
  rw [c21_w18_0_val_eq, c21_w18_1_val_eq, c21_w18_2_val_eq, c21_w18_3_val_eq, c21_w18_4_val_eq, c21_w18_5_val_eq, c21_w18_6_val_eq, c21_w18_7_val_eq, c21_w18_8_val_eq, c21_w18_9_val_eq, c21_w18_10_val_eq, c21_w18_11_val_eq, c21_w18_12_val_eq, c21_w18_13_val_eq, c21_w18_14_val_eq, c21_w18_15_val_eq, c21_w18_16_val_eq, c21_w18_17_val_eq, c21_w18_18_val_eq, c21_w18_19_val_eq, c21_w18_20_val_eq]
  simp only [Nat.add_zero, ← Nat.add_assoc]
  exact c21_w18_exact_val_eq

theorem J45_w18_in_card : J45_w18_in.card = 77441137109257415482767 := by
  classical
  unfold J45_w18_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_w18_out]; exact Finset.filter_subset _ _),
      J45_w18_card, J45_w18_out_card]

open Classical in
@[irreducible] noncomputable def inp45_2_w18 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w2b
    sb45_2_w2b_OHV_eq.1 sb45_2_w2b_OHV_eq.2.1 sb45_2_w2b_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_2_w18_fields :
    inp45_2_w18.J0_N = sb45_2_w2b.P .N ∧ inp45_2_w18.J0_A = sb45_2_w2b.P .A ∧
    inp45_2_w18.J0_D = sb45_2_w2b.P .D ∧ inp45_2_w18.JH_out = J45_w18_out ∧
    inp45_2_w18.JH_in = J45_w18_in ∧ inp45_2_w18.JV_out = J45_w18_out ∧
    inp45_2_w18.JV_in = J45_w18_in := by
  unfold inp45_2_w18; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_w18 : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).sigma

theorem R70_B_w18_def : R70_B_w18 = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).sigma := by
  unfold R70_B_w18; rfl

theorem R70_B_w18_w :
    R70_B_w18.w .B = 748903653516972476587500512449819553 ∧
    R70_B_w18.w .N = 370568337468845578324490251420112140 ∧
    R70_B_w18.w .A = 183745244357752291109327754482532411 ∧
    R70_B_w18.w .D = 253955253944103169003633130085281018 ∧
    R70_B_w18.w .O = 69624394143816646322149712093531648 ∧
    R70_B_w18.w .H = 69624394143816646322149712093531648 ∧
    R70_B_w18.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .N = 370568337468845578324490251420112140 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .A = 253955253944103169003633130085281018 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .D = 183745244357752291109327754482532411 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w18).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_w18
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_w18_fields
    have cN : inp45_2_w18.J0_N.card = 62558131606626578450506 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_w18.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_w18.J0_D.card = 24443432946593789923695 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_w18.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_2_w18.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_2_w18.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_2_w18.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R70_B_w18_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

open Classical in
@[irreducible] noncomputable def inp45_3_w18 : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w2b
    sb45_3_w2b_OHV_eq.1 sb45_3_w2b_OHV_eq.2.1 sb45_3_w2b_OHV_eq.2.2
    J45_w18_out J45_w18_in J45_w18_out J45_w18_in
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN
    J45_w18_out_indep J45_w18_in_indep J45_w18_out_sep_in J45_w18_out_sep_R45LN

theorem inp45_3_w18_fields :
    inp45_3_w18.J0_N = sb45_3_w2b.P .N ∧ inp45_3_w18.J0_A = sb45_3_w2b.P .A ∧
    inp45_3_w18.J0_D = sb45_3_w2b.P .D ∧ inp45_3_w18.JH_out = J45_w18_out ∧
    inp45_3_w18.JH_in = J45_w18_in ∧ inp45_3_w18.JV_out = J45_w18_out ∧
    inp45_3_w18.JV_in = J45_w18_in := by
  unfold inp45_3_w18; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_w18 : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).sigma

theorem R60_B_w18_def : R60_B_w18 = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).sigma := by
  unfold R60_B_w18; rfl

theorem R60_B_w18_w :
    R60_B_w18.w .B = 5545626971717559029474668820641 ∧
    R60_B_w18.w .N = 2828398512992141712494349510160 ∧
    R60_B_w18.w .A = 1334574457046352798456185689311 ∧
    R60_B_w18.w .D = 1832187807570359045934638557618 ∧
    R60_B_w18.w .O = 511373705164411514168625235872 ∧
    R60_B_w18.w .H = 511373705164411514168625235872 ∧
    R60_B_w18.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .N = 2828398512992141712494349510160 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .A = 1832187807570359045934638557618 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .D = 1334574457046352798456185689311 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w18).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_w18
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_w18_fields
    have cN : inp45_3_w18.J0_N.card = 62305331595426648226840 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_w18.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_w18.J0_D.card = 24709365655001304845169 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_w18.JH_out.card = 44535970210648602319904 := by rw [fHo]; exact J45_w18_out_card
    have cHi : inp45_3_w18.JH_in.card = 77441137109257415482767 := by rw [fHi]; exact J45_w18_in_card
    have cVo : inp45_3_w18.JV_out.card = 44535970210648602319904 := by rw [fVo]; exact J45_w18_out_card
    have cVi : inp45_3_w18.JV_in.card = 77441137109257415482767 := by rw [fVi]; exact J45_w18_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    norm_num at hw; exact hw
  rw [R60_B_w18_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_w18 {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_w18 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_w18 : (∑ i : Fin 3, e165_w18 i) = 165 := by decide

@[irreducible] noncomputable def R3_165_w18 : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w18 i))
  | ⟨0, _⟩ => R35_B_w2b
  | ⟨1, _⟩ => R70_B_w18
  | ⟨2, _⟩ => R60_B_w18

@[irreducible] noncomputable def R165_w18 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w18 R3_165_w18 BPZTables.S3b).mapIso (strongPowPiCast_w18 sum_e165_w18)

theorem R165_w18_def :
    R165_w18 = (Realisation.multiSubst e165_w18 R3_165_w18 BPZTables.S3b).mapIso (strongPowPiCast_w18 sum_e165_w18) := by
  unfold R165_w18; rfl

theorem R165_w18_w :
    R165_w18.w .B = 4253907014337708796346922333002695886782708794373336730141779448412023434013330994287 ∧
    R165_w18.w .N = 889282085681299032551791674076113409208154497177424176381919292599188548771791664704 ∧
    R165_w18.w .A = 1711198116327450576870253904301299927578692675488688012218182979374975559690729246399 ∧
    R165_w18.w .D = 1821327260355193000118447004290101902893836194233575716900130385386246182773156370816 ∧
    R165_w18.w .O = 0 ∧
    R165_w18.w .H = 266467518021793943180770577150212823340781928900578250844770187892034899433695846912 ∧
    R165_w18.w .V = 266467518021793943180770577150212823340781928900578250844770187892034899433695846912 := by
  have hw35 := R35_B_w2b_w; have hw70 := R70_B_w18_w; have hw60 := R60_B_w18_w
  have h0 : R3_165_w18 0 = R35_B_w2b := by unfold R3_165_w18; rfl
  have h1 : R3_165_w18 1 = R70_B_w18 := by unfold R3_165_w18; rfl
  have h2 : R3_165_w18 2 = R60_B_w18 := by unfold R3_165_w18; rfl
  have h35_fn : ∀ l, (R3_165_w18 0).w l = match l with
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
  have h70_fn : ∀ l, (R3_165_w18 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370568337468845578324490251420112140
      | .A => 183745244357752291109327754482532411 | .D => 253955253944103169003633130085281018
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
  have h60_fn : ∀ l, (R3_165_w18 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828398512992141712494349510160
      | .A => 1334574457046352798456185689311 | .D => 1832187807570359045934638557618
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
  have hprod : ∀ a : Letter, R165_w18.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w18 0).w (x 0) * (R3_165_w18 1).w (x 1) * (R3_165_w18 2).w (x 2)).sum := by
    intro a
    rw [R165_w18_def, Realisation.w_mapIso, BPZTables.S3b,
        w_multiSubst_ofLists e165_w18 R3_165_w18 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn, BPZTables.T3bList,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; try norm_num)

private def e330_w18 : Fin 2 → ℕ := fun _ => 165

private theorem sum_e330_w18 : (∑ i : Fin 2, e330_w18 i) = 330 := by decide

def m330Card_w18 : ℕ :=
  20452261005964293471952918763491044949067912004064200569720225264555177367420044270781351147204543021623967927963626884332084531591545311931355287048640600430237805806625

theorem m330Card_w18_le_pi : m330Card_w18 ≤ (strongPowPi C7 330).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e330_w18 (fun _ => R165_w18) C2List_s3b C2_s3b_ok
  have hsum : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w18.w (x i)).sum = m330Card_w18 := by
    have hr := R165_w18_w
    have hr_fn : ∀ l, R165_w18.w l = match l with
        | .B => 4253907014337708796346922333002695886782708794373336730141779448412023434013330994287
        | .N => 889282085681299032551791674076113409208154497177424176381919292599188548771791664704
        | .A => 1711198116327450576870253904301299927578692675488688012218182979374975559690729246399
        | .D => 1821327260355193000118447004290101902893836194233575716900130385386246182773156370816
        | .O => 0
        | .H => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
        | .V => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
        := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (C2List_s3b.map fun x => ∏ i : Fin 2, R165_w18.w (x i)) =
        C2List_s3b.map fun x =>
          (match x 0 with
          | .B => 4253907014337708796346922333002695886782708794373336730141779448412023434013330994287
          | .N => 889282085681299032551791674076113409208154497177424176381919292599188548771791664704
          | .A => 1711198116327450576870253904301299927578692675488688012218182979374975559690729246399
          | .D => 1821327260355193000118447004290101902893836194233575716900130385386246182773156370816
          | .O => 0
          | .H => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
          | .V => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
          ) * (match x 1 with
          | .B => 4253907014337708796346922333002695886782708794373336730141779448412023434013330994287
          | .N => 889282085681299032551791674076113409208154497177424176381919292599188548771791664704
          | .A => 1711198116327450576870253904301299927578692675488688012218182979374975559690729246399
          | .D => 1821327260355193000118447004290101902893836194233575716900130385386246182773156370816
          | .O => 0
          | .H => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
          | .V => 266467518021793943180770577150212823340781928900578250844770187892034899433695846912
          ) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_two, hr_fn, hr_fn]
    rw [hprod]
    simp only [C2List_s3b, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue,
        List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    dsimp [m330Card_w18]
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w18 sum_e330_w18)))

theorem c7_lower_w18_card :
    m330Card_w18 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 330).indepNum :=
  m330Card_w18_le_pi

def c7_lower_num_w18 : ℕ := 3258838605574037
def c7_lower_den_w18 : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w18_pow_le :
    c7_lower_num_w18 ^ 330 ≤ c7_lower_den_w18 ^ 330 * m330Card_w18 :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w18 :
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m330Card_w18 ≤ (strongPow (SimpleGraph.cycleGraph 7) 330).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 330]; exact m330Card_w18_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w18_pow_le

theorem c7_lower_w18_gt_s3b :
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) := by
  norm_num [c7_lower_num_s3b, c7_lower_den_s3b, c7_lower_num_w18, c7_lower_den_w18]

set_option exponentiation.threshold 4096 in
theorem c7_lower_w18_sharp :
    c7_lower_den_w18 ^ 330 * m330Card_w18 < (c7_lower_num_w18 + 1) ^ 330 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
