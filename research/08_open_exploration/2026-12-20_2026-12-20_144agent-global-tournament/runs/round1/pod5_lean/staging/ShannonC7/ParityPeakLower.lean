/-
  Pure-kernel Lean 4 certification of the `d = 660` parity-peak lower bound
  via the `J₁₀^{++}` (`134,753` vertices, `90` pairwise-separated 5D×5D rectangles)
  witness and uniform `T₅` coordinate automorphism:
    `3258838085571675 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.TandonLower
import ShannonC7.ParityPeakDataLower
import ShannonC7.J10ppDataLower

namespace ShannonC7

open ShannonC7.TandonData
open ShannonC7.J10ppData

/-! ### Backwards-compatible T₄ coordinate isomorphism aliases -/

private theorem zmod7_two_sub_adj (a b : ZMod 7) :
    ((2 - a : ZMod 7) = 2 - b ∨ C7.Adj (2 - a) (2 - b)) ↔ (a = b ∨ C7.Adj a b) := by
  revert a b; decide

/-- Pure-kernel `T₄` automorphism on `strongPow C7 5` (preserved from `ParityPeakData`). -/
def T4_iso : strongPow C7 5 ≃g strongPow C7 5 where
  toFun := ParityPeakData.T4_fn
  invFun := ParityPeakData.T4_inv
  left_inv x := by
    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩
    simp [ParityPeakData.T4_fn, ParityPeakData.T4_inv]
  right_inv x := by
    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩
    simp [ParityPeakData.T4_fn, ParityPeakData.T4_inv]
  map_rel_iff' {u v} := by
    have hneq : ParityPeakData.T4_fn u ≠ ParityPeakData.T4_fn v ↔ u ≠ v := by
      constructor
      · intro h heq; exact h (congrArg ParityPeakData.T4_fn heq)
      · intro h heq
        apply h
        have hi := congrArg ParityPeakData.T4_inv heq
        rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
        rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
        simpa [ParityPeakData.T4_fn, ParityPeakData.T4_inv] using hi
    have hclose : (ParityPeakData.T4_fn u = ParityPeakData.T4_fn v ∨
        (strongPow C7 5).Adj (ParityPeakData.T4_fn u) (ParityPeakData.T4_fn v)) ↔
        (u = v ∨ (strongPow C7 5).Adj u v) := by
      rw [strongPow5_close_iff, strongPow5_close_iff]
      rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩
      rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩
      dsimp only [ParityPeakData.T4_fn]
      rw [zmod7_two_sub_adj u2 v2, zmod7_two_sub_adj u3 v3]
      exact ⟨fun ⟨h0, h2, h4, h1, h3⟩ => ⟨h0, h1, h2, h3, h4⟩,
             fun ⟨h0, h1, h2, h3, h4⟩ => ⟨h0, h2, h4, h1, h3⟩⟩
    have hadj (x y : StrongPowV (ZMod 7) 5) :
        (strongPow C7 5).Adj x y ↔ (x = y ∨ (strongPow C7 5).Adj x y) ∧ x ≠ y :=
      ⟨fun h => ⟨Or.inr h, (strongPow C7 5).ne_of_adj h⟩, fun ⟨h1, h2⟩ => h1.resolve_left h2⟩
    change (strongPow C7 5).Adj (ParityPeakData.T4_fn u) (ParityPeakData.T4_fn v) ↔ (strongPow C7 5).Adj u v
    rw [hadj _ _, hadj u v, hclose, hneq]

def T4_pi_iso : strongPowPi C7 5 ≃g strongPowPi C7 5 :=
  RelIso.trans (strongPowEquivPi C7 5).symm (RelIso.trans T4_iso (strongPowEquivPi C7 5))

def T10_T4_pi_iso : strongPowPi C7 10 ≃g strongPowPi C7 10 :=
  RelIso.trans (strongProdIsoAdd C7 5 5).symm
    (RelIso.trans (prodCongr T4_pi_iso T4_pi_iso) (strongProdIsoAdd C7 5 5))

def T15_T4_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=
  RelIso.trans (strongProdIsoAdd C7 10 5).symm
    (RelIso.trans (prodCongr T10_T4_pi_iso T5_pi_iso) (strongProdIsoAdd C7 10 5))

def T30_T4_pi_iso : strongPowPi C7 30 ≃g strongPowPi C7 30 :=
  RelIso.trans (strongProdIsoAdd C7 15 15).symm
    (RelIso.trans (prodCongr T15_T4_pi_iso T15_T4_pi_iso) (strongProdIsoAdd C7 15 15))

def T45_nonunif_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  RelIso.trans (strongProdIsoAdd C7 30 15).symm
    (RelIso.trans (prodCongr T30_T4_pi_iso T15_pi_iso) (strongProdIsoAdd C7 30 15))

/-- Uniform `T₅` automorphism on `strongPowPi C7 45` used for the `J₁₀^{++}` certificate. -/
def T45_pp_iso : strongPowPi C7 45 ≃g strongPowPi C7 45 :=
  RelIso.trans (strongProdIsoAdd C7 30 15).symm
    (RelIso.trans (prodCongr T30_pi_iso T15_pi_iso) (strongProdIsoAdd C7 30 15))

/-! ### Section 1: `J₁₀^{++}` (`134,753` vertices), `MTrie7` bridge, `dist10_16_hist_pp`, `sum_T10_pp`, `sum_T15_pp` -/

private theorem ppRect_spec_blk0 (r : ℕ) (hr : r < 16) (hi : 0 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (0 + r))) = piSet5 (t5ppRectAt (0 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (0 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect0_map_ok t5ppRect0_card_eq, t5ppRect0_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect1_map_ok t5ppRect1_card_eq, t5ppRect1_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect2_map_ok t5ppRect2_card_eq, t5ppRect2_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect3_map_ok t5ppRect3_card_eq, t5ppRect3_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect4_map_ok t5ppRect4_card_eq, t5ppRect4_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect5_map_ok t5ppRect5_card_eq, t5ppRect5_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect6_map_ok t5ppRect6_card_eq, t5ppRect6_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect7_map_ok t5ppRect7_card_eq, t5ppRect7_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect8_map_ok t5ppRect8_card_eq, t5ppRect8_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect9_map_ok t5ppRect9_card_eq, t5ppRect9_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect10_map_ok t5ppRect10_card_eq, t5ppRect10_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect11_map_ok t5ppRect11_card_eq, t5ppRect11_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect12_map_ok t5ppRect12_card_eq, t5ppRect12_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect13_map_ok t5ppRect13_card_eq, t5ppRect13_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect14_map_ok t5ppRect14_card_eq, t5ppRect14_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect15_map_ok t5ppRect15_card_eq, t5ppRect15_key_cov⟩
  · omega

private theorem ppRect_spec_blk1 (r : ℕ) (hr : r < 16) (hi : 16 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (16 + r))) = piSet5 (t5ppRectAt (16 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (16 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect16_map_ok t5ppRect16_card_eq, t5ppRect16_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect17_map_ok t5ppRect17_card_eq, t5ppRect17_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect18_map_ok t5ppRect18_card_eq, t5ppRect18_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect19_map_ok t5ppRect19_card_eq, t5ppRect19_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect20_map_ok t5ppRect20_card_eq, t5ppRect20_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect21_map_ok t5ppRect21_card_eq, t5ppRect21_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect22_map_ok t5ppRect22_card_eq, t5ppRect22_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect23_map_ok t5ppRect23_card_eq, t5ppRect23_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect24_map_ok t5ppRect24_card_eq, t5ppRect24_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect25_map_ok t5ppRect25_card_eq, t5ppRect25_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect26_map_ok t5ppRect26_card_eq, t5ppRect26_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect27_map_ok t5ppRect27_card_eq, t5ppRect27_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect28_map_ok t5ppRect28_card_eq, t5ppRect28_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect29_map_ok t5ppRect29_card_eq, t5ppRect29_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect30_map_ok t5ppRect30_card_eq, t5ppRect30_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect31_map_ok t5ppRect31_card_eq, t5ppRect31_key_cov⟩
  · omega

private theorem ppRect_spec_blk2 (r : ℕ) (hr : r < 16) (hi : 32 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (32 + r))) = piSet5 (t5ppRectAt (32 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (32 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect32_map_ok t5ppRect32_card_eq, t5ppRect32_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect33_map_ok t5ppRect33_card_eq, t5ppRect33_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect34_map_ok t5ppRect34_card_eq, t5ppRect34_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect35_map_ok t5ppRect35_card_eq, t5ppRect35_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect36_map_ok t5ppRect36_card_eq, t5ppRect36_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect37_map_ok t5ppRect37_card_eq, t5ppRect37_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect38_map_ok t5ppRect38_card_eq, t5ppRect38_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect39_map_ok t5ppRect39_card_eq, t5ppRect39_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect40_map_ok t5ppRect40_card_eq, t5ppRect40_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect41_map_ok t5ppRect41_card_eq, t5ppRect41_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect42_map_ok t5ppRect42_card_eq, t5ppRect42_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect43_map_ok t5ppRect43_card_eq, t5ppRect43_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect44_map_ok t5ppRect44_card_eq, t5ppRect44_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect45_map_ok t5ppRect45_card_eq, t5ppRect45_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect46_map_ok t5ppRect46_card_eq, t5ppRect46_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect47_map_ok t5ppRect47_card_eq, t5ppRect47_key_cov⟩
  · omega

private theorem ppRect_spec_blk3 (r : ℕ) (hr : r < 16) (hi : 48 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (48 + r))) = piSet5 (t5ppRectAt (48 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (48 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect48_map_ok t5ppRect48_card_eq, t5ppRect48_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect49_map_ok t5ppRect49_card_eq, t5ppRect49_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect50_map_ok t5ppRect50_card_eq, t5ppRect50_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect51_map_ok t5ppRect51_card_eq, t5ppRect51_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect52_map_ok t5ppRect52_card_eq, t5ppRect52_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect53_map_ok t5ppRect53_card_eq, t5ppRect53_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect54_map_ok t5ppRect54_card_eq, t5ppRect54_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect55_map_ok t5ppRect55_card_eq, t5ppRect55_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect56_map_ok t5ppRect56_card_eq, t5ppRect56_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect57_map_ok t5ppRect57_card_eq, t5ppRect57_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect58_map_ok t5ppRect58_card_eq, t5ppRect58_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect59_map_ok t5ppRect59_card_eq, t5ppRect59_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect60_map_ok t5ppRect60_card_eq, t5ppRect60_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect61_map_ok t5ppRect61_card_eq, t5ppRect61_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect62_map_ok t5ppRect62_card_eq, t5ppRect62_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect63_map_ok t5ppRect63_card_eq, t5ppRect63_key_cov⟩
  · omega

private theorem ppRect_spec_blk4 (r : ℕ) (hr : r < 16) (hi : 64 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (64 + r))) = piSet5 (t5ppRectAt (64 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (64 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect64_map_ok t5ppRect64_card_eq, t5ppRect64_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect65_map_ok t5ppRect65_card_eq, t5ppRect65_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect66_map_ok t5ppRect66_card_eq, t5ppRect66_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect67_map_ok t5ppRect67_card_eq, t5ppRect67_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect68_map_ok t5ppRect68_card_eq, t5ppRect68_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect69_map_ok t5ppRect69_card_eq, t5ppRect69_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect70_map_ok t5ppRect70_card_eq, t5ppRect70_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect71_map_ok t5ppRect71_card_eq, t5ppRect71_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect72_map_ok t5ppRect72_card_eq, t5ppRect72_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect73_map_ok t5ppRect73_card_eq, t5ppRect73_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect74_map_ok t5ppRect74_card_eq, t5ppRect74_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect75_map_ok t5ppRect75_card_eq, t5ppRect75_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect76_map_ok t5ppRect76_card_eq, t5ppRect76_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect77_map_ok t5ppRect77_card_eq, t5ppRect77_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect78_map_ok t5ppRect78_card_eq, t5ppRect78_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect79_map_ok t5ppRect79_card_eq, t5ppRect79_key_cov⟩
  · omega

private theorem ppRect_spec_blk5 (r : ℕ) (hr : r < 16) (hi : 80 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (80 + r))) = piSet5 (t5ppRectAt (80 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (80 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect80_map_ok t5ppRect80_card_eq, t5ppRect80_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect81_map_ok t5ppRect81_card_eq, t5ppRect81_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect82_map_ok t5ppRect82_card_eq, t5ppRect82_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect83_map_ok t5ppRect83_card_eq, t5ppRect83_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect84_map_ok t5ppRect84_card_eq, t5ppRect84_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect85_map_ok t5ppRect85_card_eq, t5ppRect85_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect86_map_ok t5ppRect86_card_eq, t5ppRect86_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect87_map_ok t5ppRect87_card_eq, t5ppRect87_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect88_map_ok t5ppRect88_card_eq, t5ppRect88_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect89_map_ok t5ppRect89_card_eq, t5ppRect89_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect90_map_ok t5ppRect90_card_eq, t5ppRect90_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect91_map_ok t5ppRect91_card_eq, t5ppRect91_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect92_map_ok t5ppRect92_card_eq, t5ppRect92_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect93_map_ok t5ppRect93_card_eq, t5ppRect93_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect94_map_ok t5ppRect94_card_eq, t5ppRect94_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect95_map_ok t5ppRect95_card_eq, t5ppRect95_key_cov⟩
  · omega

private theorem ppRect_spec_blk6 (r : ℕ) (hr : r < 16) (hi : 96 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (96 + r))) = piSet5 (t5ppRectAt (96 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (96 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect96_map_ok t5ppRect96_card_eq, t5ppRect96_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect97_map_ok t5ppRect97_card_eq, t5ppRect97_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect98_map_ok t5ppRect98_card_eq, t5ppRect98_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect99_map_ok t5ppRect99_card_eq, t5ppRect99_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect100_map_ok t5ppRect100_card_eq, t5ppRect100_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect101_map_ok t5ppRect101_card_eq, t5ppRect101_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect102_map_ok t5ppRect102_card_eq, t5ppRect102_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect103_map_ok t5ppRect103_card_eq, t5ppRect103_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect104_map_ok t5ppRect104_card_eq, t5ppRect104_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect105_map_ok t5ppRect105_card_eq, t5ppRect105_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect106_map_ok t5ppRect106_card_eq, t5ppRect106_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect107_map_ok t5ppRect107_card_eq, t5ppRect107_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect108_map_ok t5ppRect108_card_eq, t5ppRect108_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect109_map_ok t5ppRect109_card_eq, t5ppRect109_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect110_map_ok t5ppRect110_card_eq, t5ppRect110_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect111_map_ok t5ppRect111_card_eq, t5ppRect111_key_cov⟩
  · omega

private theorem ppRect_spec_blk7 (r : ℕ) (hr : r < 16) (hi : 112 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (112 + r))) = piSet5 (t5ppRectAt (112 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (112 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect112_map_ok t5ppRect112_card_eq, t5ppRect112_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect113_map_ok t5ppRect113_card_eq, t5ppRect113_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect114_map_ok t5ppRect114_card_eq, t5ppRect114_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect115_map_ok t5ppRect115_card_eq, t5ppRect115_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect116_map_ok t5ppRect116_card_eq, t5ppRect116_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect117_map_ok t5ppRect117_card_eq, t5ppRect117_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect118_map_ok t5ppRect118_card_eq, t5ppRect118_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect119_map_ok t5ppRect119_card_eq, t5ppRect119_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect120_map_ok t5ppRect120_card_eq, t5ppRect120_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect121_map_ok t5ppRect121_card_eq, t5ppRect121_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect122_map_ok t5ppRect122_card_eq, t5ppRect122_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect123_map_ok t5ppRect123_card_eq, t5ppRect123_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect124_map_ok t5ppRect124_card_eq, t5ppRect124_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect125_map_ok t5ppRect125_card_eq, t5ppRect125_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect126_map_ok t5ppRect126_card_eq, t5ppRect126_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect127_map_ok t5ppRect127_card_eq, t5ppRect127_key_cov⟩
  · omega

private theorem ppRect_spec_blk8 (r : ℕ) (hr : r < 16) (hi : 128 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (128 + r))) = piSet5 (t5ppRectAt (128 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (128 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect128_map_ok t5ppRect128_card_eq, t5ppRect128_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect129_map_ok t5ppRect129_card_eq, t5ppRect129_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect130_map_ok t5ppRect130_card_eq, t5ppRect130_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect131_map_ok t5ppRect131_card_eq, t5ppRect131_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect132_map_ok t5ppRect132_card_eq, t5ppRect132_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect133_map_ok t5ppRect133_card_eq, t5ppRect133_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect134_map_ok t5ppRect134_card_eq, t5ppRect134_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect135_map_ok t5ppRect135_card_eq, t5ppRect135_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect136_map_ok t5ppRect136_card_eq, t5ppRect136_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect137_map_ok t5ppRect137_card_eq, t5ppRect137_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect138_map_ok t5ppRect138_card_eq, t5ppRect138_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect139_map_ok t5ppRect139_card_eq, t5ppRect139_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect140_map_ok t5ppRect140_card_eq, t5ppRect140_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect141_map_ok t5ppRect141_card_eq, t5ppRect141_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect142_map_ok t5ppRect142_card_eq, t5ppRect142_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect143_map_ok t5ppRect143_card_eq, t5ppRect143_key_cov⟩
  · omega

private theorem ppRect_spec_blk9 (r : ℕ) (hr : r < 16) (hi : 144 + r < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt (144 + r))) = piSet5 (t5ppRectAt (144 + r)) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt (144 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect144_map_ok t5ppRect144_card_eq, t5ppRect144_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect145_map_ok t5ppRect145_card_eq, t5ppRect145_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect146_map_ok t5ppRect146_card_eq, t5ppRect146_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect147_map_ok t5ppRect147_card_eq, t5ppRect147_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect148_map_ok t5ppRect148_card_eq, t5ppRect148_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect149_map_ok t5ppRect149_card_eq, t5ppRect149_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect150_map_ok t5ppRect150_card_eq, t5ppRect150_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect151_map_ok t5ppRect151_card_eq, t5ppRect151_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect152_map_ok t5ppRect152_card_eq, t5ppRect152_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect153_map_ok t5ppRect153_card_eq, t5ppRect153_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect154_map_ok t5ppRect154_card_eq, t5ppRect154_key_cov⟩
  · simpa [ppRectAt, t5ppRectAt] using ⟨piSet5_map_T5 t5ppRect155_map_ok t5ppRect155_card_eq, t5ppRect155_key_cov⟩
  · omega
  · omega
  · omega
  · omega
  · omega

private theorem ppRect_spec (i : ℕ) (hi : i < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt i)) = piSet5 (t5ppRectAt i) ∧
      trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt i) = true := by
  have hmod : i % 16 < 16 := Nat.mod_lt i (by omega)
  have heq : 16 * (i / 16) + i % 16 = i := by omega
  rw [← heq]
  have hq : i / 16 = 0 ∨ i / 16 = 1 ∨ i / 16 = 2 ∨ i / 16 = 3 ∨ i / 16 = 4 ∨
      i / 16 = 5 ∨ i / 16 = 6 ∨ i / 16 = 7 ∨ i / 16 = 8 ∨ i / 16 = 9 := by omega
  rcases hq with h | h | h | h | h | h | h | h | h | h <;> rw [h]

  · exact ppRect_spec_blk0 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk1 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk2 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk3 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk4 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk5 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk6 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk7 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk8 (i % 16) hmod (by omega)
  · exact ppRect_spec_blk9 (i % 16) hmod (by omega)

theorem piSet5_map_ppRectAt (i : ℕ) (hi : i < 156) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (ppRectAt i)) = piSet5 (t5ppRectAt i) :=
  (ppRect_spec i hi).1

theorem t5ppRectAt_key_cov (i : ℕ) (hi : i < 156) :
    trieAll (fun w => T5_keyTrie.getVal w != 0) (t5ppRectAt i) = true :=
  (ppRect_spec i hi).2

private theorem piSet5_indep_of_isIndep {t : Trie7 5} (ht : t.isIndep = true) :
    (strongPowPi C7 5).IsIndepSet (piSet5 t : Set (Fin 5 → ZMod 7)) := by
  rw [piSet5_def]
  exact isIndepSet_map_iso (strongPowEquivPi C7 5) (Trie7.to_indepSet_of_isIndep ht)

/-- `5D × 5D` rectangle on `Fin 10 → ZMod 7` using `ppRectAt`. -/
def rectPi10_pp (ia ib : ℕ) : Finset (Fin 10 → ZMod 7) :=
  prodSet (piSet5 (ppRectAt ia)) (piSet5 (ppRectAt ib))

theorem rectPi10_pp_indep {ia ib : ℕ} (ha : ia < 156) (hb : ib < 156) :
    (strongPowPi C7 10).IsIndepSet (rectPi10_pp ia ib : Set (Fin 10 → ZMod 7)) := by
  rw [rectPi10_pp, prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 5 5)
    (isIndepSet_strongProd
      (piSet5_indep_of_isIndep (ppRectAt_indep ia ha))
      (piSet5_indep_of_isIndep (ppRectAt_indep ib hb)))

theorem rectPi10_pp_sep {a₁ b₁ a₂ b₂ : ℕ} (h : ppRectsDisj1 a₁ b₁ a₂ b₂ = true) :
    Sep (strongPowPi C7 10) (rectPi10_pp a₁ b₁) (rectPi10_pp a₂ b₂) := by
  rw [rectPi10_pp, rectPi10_pp]
  change Sep (strongPowPi C7 (5 + 5)) _ _
  refine prodSet_sep ?_
  rcases Bool.or_eq_true _ _ |>.mp h with ha | hb
  · left
    intro x hx y hy
    rw [piSet5_def] at hx hy
    rcases Finset.mem_map.mp hx with ⟨x', hx', rfl⟩
    rcases Finset.mem_map.mp hy with ⟨y', hy', rfl⟩
    intro hc
    apply sep_of_trieDisjoint ha x' hx' y' hy'
    rcases hc with heq | hadj
    · left; exact (strongPowEquivPi C7 5).injective heq
    · right; exact (strongPowEquivPi C7 5).map_rel_iff.mp hadj
  · right
    intro x hx y hy
    rw [piSet5_def] at hx hy
    rcases Finset.mem_map.mp hx with ⟨x', hx', rfl⟩
    rcases Finset.mem_map.mp hy with ⟨y', hy', rfl⟩
    intro hc
    apply sep_of_trieDisjoint hb x' hx' y' hy'
    rcases hc with heq | hadj
    · left; exact (strongPowEquivPi C7 5).injective heq
    · right; exact (strongPowEquivPi C7 5).map_rel_iff.mp hadj

theorem rectPi10_pp_card (ia ib : ℕ) :
    (rectPi10_pp ia ib).card = (ppRectAt ia).card * (ppRectAt ib).card := by
  rw [rectPi10_pp, prodSet_card, piSet5_card, piSet5_card]

theorem biUnion_rectPi10_pp_indep (l : List (ℕ × ℕ))
    (hdisj : ppRectListPairwiseDisj l = true)
    (hb : ∀ p ∈ l, p.1 < 156 ∧ p.2 < 156) :
    (strongPowPi C7 10).IsIndepSet
      ((l.toFinset.biUnion fun p => rectPi10_pp p.1 p.2) : Set (Fin 10 → ZMod 7)) := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    rcases p with ⟨a, b⟩
    simp only [ppRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hrest := ih hdisj.2 (fun q hq => hb q (by simp [hq]))
    have hba := hb (a, b) (by simp)
    have hhead := rectPi10_pp_indep hba.1 hba.2
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep hhead hrest ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
    exact rectPi10_pp_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq

theorem biUnion_rectPi10_pp_card (l : List (ℕ × ℕ))
    (hdisj : ppRectListPairwiseDisj l = true) :
    (l.toFinset.biUnion fun p => rectPi10_pp p.1 p.2).card =
      (l.map fun (a, b) => (ppRectAt a).card * (ppRectAt b).card).sum := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    rcases p with ⟨a, b⟩
    simp only [ppRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hsep : Sep (strongPowPi C7 10) (rectPi10_pp a b)
        (rest.toFinset.biUnion fun q => rectPi10_pp q.1 q.2) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
      exact rectPi10_pp_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        rectPi10_pp_card, ih hdisj.2, List.map_cons, List.sum_cons]

@[irreducible] def J10pp_out : Finset (Fin 10 → ZMod 7) :=
  ppOutRects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2

theorem J10pp_out_def : J10pp_out = ppOutRects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2 := by
  unfold J10pp_out; rfl

@[irreducible] def J10pp_in_notX1 : Finset (Fin 10 → ZMod 7) :=
  ppInNotX1Rects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2

theorem J10pp_in_notX1_def : J10pp_in_notX1 = ppInNotX1Rects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2 := by
  unfold J10pp_in_notX1; rfl

@[irreducible] def J10pp_in : Finset (Fin 10 → ZMod 7) :=
  ppInRects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2

theorem J10pp_in_def : J10pp_in = ppInRects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2 := by
  unfold J10pp_in; rfl

theorem J10pp_out_indep : (strongPowPi C7 10).IsIndepSet (J10pp_out : Set (Fin 10 → ZMod 7)) := by
  rw [J10pp_out_def]; exact biUnion_rectPi10_pp_indep ppOutRects ppOutRects_disj ppOutRects_bound

theorem J10pp_in_notX1_indep : (strongPowPi C7 10).IsIndepSet (J10pp_in_notX1 : Set (Fin 10 → ZMod 7)) := by
  rw [J10pp_in_notX1_def]; exact biUnion_rectPi10_pp_indep ppInNotX1Rects ppInNotX1Rects_disj ppInNotX1Rects_bound

theorem J10pp_in_indep : (strongPowPi C7 10).IsIndepSet (J10pp_in : Set (Fin 10 → ZMod 7)) := by
  rw [J10pp_in_def]; exact biUnion_rectPi10_pp_indep ppInRects ppInRects_disj ppInRects_bound

theorem J10pp_out_card : J10pp_out.card = 27488 := by
  rw [J10pp_out_def, biUnion_rectPi10_pp_card ppOutRects ppOutRects_disj]
  exact ppOutRects_card_sum

theorem J10pp_in_notX1_card : J10pp_in_notX1.card = 104781 := by
  rw [J10pp_in_notX1_def, biUnion_rectPi10_pp_card ppInNotX1Rects ppInNotX1Rects_disj]
  exact ppInNotX1Rects_card_sum

theorem J10pp_in_card : J10pp_in.card = 107265 := by
  rw [J10pp_in_def, biUnion_rectPi10_pp_card ppInRects ppInRects_disj]
  exact ppInRects_card_sum

theorem J10pp_in_notX1_sub : J10pp_in_notX1 ⊆ J10pp_in := by
  intro x hx
  rw [J10pp_in_notX1_def] at hx
  rw [J10pp_in_def]
  rcases Finset.mem_biUnion.mp hx with ⟨p, hp, hxp⟩
  refine Finset.mem_biUnion.mpr ⟨p, ?_, hxp⟩
  rw [ppInRects, List.mem_toFinset, List.mem_append]
  exact Or.inl (List.mem_toFinset.mp hp)

theorem J10pp_out_sep_in : Sep (strongPowPi C7 10) J10pp_out J10pp_in := by
  intro x hx y hy
  rw [J10pp_out_def] at hx
  rw [J10pp_in_def] at hy
  rcases Finset.mem_biUnion.mp hx with ⟨p, hp, hxp⟩
  rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
  have hp' := List.mem_toFinset.mp hp
  have hq' := List.mem_toFinset.mp hq
  exact rectPi10_pp_sep
    (List.all_eq_true.mp (List.all_eq_true.mp ppOutIn_cross_disj p hp') q hq') x hxp y hyq

private theorem rectPi10_pp_sep_prod {a b : ℕ} {A B : Trie7 5}
    (h : (!trieAny (fun w => A.inClosedNbr w) (ppRectAt a) ||
          !trieAny (fun w => B.inClosedNbr w) (ppRectAt b)) = true) :
    Sep (strongPowPi C7 10) (rectPi10_pp a b) (prodSet (piSet5 A) (piSet5 B)) := by
  rw [rectPi10_pp]
  change Sep (strongPowPi C7 (5 + 5)) _ _
  refine prodSet_sep ?_
  rcases Bool.or_eq_true _ _ |>.mp h with ha | hb
  · left
    intro x hx y hy
    rw [piSet5_def] at hx
    rcases Finset.mem_map.mp hx with ⟨u, hu, rfl⟩
    intro hc
    have hnb : inNbr (strongPowPi C7 5) (piSet5 A) ((strongPowEquivPi C7 5) u) :=
      ⟨y, hy, hc.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩
    have htr := (inNbr_piSet5 A u).mp hnb
    have hany : trieAny (fun w => A.inClosedNbr w) (ppRectAt a) = true :=
      (trieAny_eq_true A.inClosedNbr (ppRectAt a)).mpr ⟨u, hu, htr⟩
    simp [hany] at ha
  · right
    intro x hx y hy
    rw [piSet5_def] at hx
    rcases Finset.mem_map.mp hx with ⟨v, hv, rfl⟩
    intro hc
    have hnb : inNbr (strongPowPi C7 5) (piSet5 B) ((strongPowEquivPi C7 5) v) :=
      ⟨y, hy, hc.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩
    have htr := (inNbr_piSet5 B v).mp hnb
    have hany : trieAny (fun w => B.inClosedNbr w) (ppRectAt b) = true :=
      (trieAny_eq_true B.inClosedNbr (ppRectAt b)).mpr ⟨v, hv, htr⟩
    simp [hany] at hb

theorem J10pp_out_sep_R10N : Sep (strongPowPi C7 10) J10pp_out (R10.P .N) := by
  rw [R10_N_eq_X0_10, J10pp_out_def]
  intro z hz y hy
  rcases Finset.mem_biUnion.mp hz with ⟨⟨a, b⟩, hab, hzab⟩
  have hav := List.all_eq_true.mp ppOutRects_avoid_R10N (a, b) (List.mem_toFinset.mp hab)
  simp only [ppOutRectPairAvoids, Bool.and_eq_true] at hav
  have hy' : y ∈ prodSet (piSet5 tX05) (piSet5 tX05) ∪ prodSet (piSet5 tX15) (piSet5 tX15) := by
    simpa [X0_10] using hy
  rcases Finset.mem_union.mp hy' with hy0 | hy1
  · exact rectPi10_pp_sep_prod hav.1 z hzab y hy0
  · exact rectPi10_pp_sep_prod hav.2 z hzab y hy1

theorem J10pp_in_notX1_sep_X1 : Sep (strongPowPi C7 10) J10pp_in_notX1 X1_10 := by
  rw [J10pp_in_notX1_def]
  intro z hz y hy
  rcases Finset.mem_biUnion.mp hz with ⟨⟨a, b⟩, hab, hzab⟩
  have hav := List.all_eq_true.mp ppInNotX1Rects_avoid_X1 (a, b) (List.mem_toFinset.mp hab)
  simp only [ppInNotX1PairAvoids, Bool.and_eq_true] at hav
  have hy' : y ∈ prodSet (piSet5 tX05) (piSet5 tX15) ∪ prodSet (piSet5 tX15) (piSet5 tX05) := by
    simpa [X1_10] using hy
  rcases Finset.mem_union.mp hy' with hy0 | hy1
  · exact rectPi10_pp_sep_prod hav.1 z hzab y hy0
  · exact rectPi10_pp_sep_prod hav.2 z hzab y hy1

/-! ### `histOf_pp`, `MTrie7` bitmask equivalence, and `eval_dist10_16_hist_pp_pi` -/

theorem histEval_mergeSortedHistFuel (f : ℕ) :
    ∀ (xs ys : List (ℕ × ℕ)), xs.length + ys.length ≤ f → ∀ (g : ℕ → ℕ),
      histEval (mergeSortedHistFuel f xs ys) g = histEval xs g + histEval ys g := by
  induction f with
  | zero =>
    intro xs ys hlen g
    have hx : xs = [] := List.eq_nil_of_length_eq_zero (by omega)
    have hy : ys = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst hx; subst hy
    simp [mergeSortedHistFuel, histEval]
  | succ f ih =>
    intro xs ys hlen g
    cases xs with
    | nil => simp [mergeSortedHistFuel, histEval]
    | cons px tx =>
      cases ys with
      | nil => simp [mergeSortedHistFuel, histEval]
      | cons py ty =>
        rcases px with ⟨kx, cx⟩
        rcases py with ⟨ky, cy⟩
        dsimp only [mergeSortedHistFuel]
        split_ifs with h1 h2
        · have ih1 := ih tx ((ky, cy) :: ty) (by simp at hlen ⊢; omega) g
          simp only [histEval, List.map_cons, List.sum_cons] at ih1 ⊢
          omega
        · have ih2 := ih ((kx, cx) :: tx) ty (by simp at hlen ⊢; omega) g
          simp only [histEval, List.map_cons, List.sum_cons] at ih2 ⊢
          omega
        · have hkeq : ky = kx := by omega
          subst hkeq
          have ih3 := ih tx ty (by simp at hlen ⊢; omega) g
          simp only [histEval, List.map_cons, List.sum_cons] at ih3 ⊢
          rw [ih3]; ring

theorem histEval_mergeSortedHist (xs ys : List (ℕ × ℕ)) (g : ℕ → ℕ) :
    histEval (mergeSortedHist xs ys) g = histEval xs g + histEval ys g :=
  histEval_mergeSortedHistFuel (xs.length + ys.length) xs ys le_rfl g

theorem sum_trie_eq_histEval_sorted : ∀ {d : ℕ} (f : StrongPowV (ZMod 7) d → ℕ) (t : Trie7 d) (g : ℕ → ℕ),
    ∑ w ∈ t.toFinset, g (f w) = histEval (histTrieSorted f t) g
  | _, _, .empty, _ => by simp [Trie7.toFinset, histTrieSorted, histEval]
  | 0, f, .leaf, g => by
    rw [sum_punit]
    simp [histTrieSorted, histEval]
  | d + 1, f, .node c0 c1 c2 c3 c4 c5 c6, g => by
    rw [sum_trie_node]
    simp only [histTrieSorted]
    rw [histEval_mergeSortedHist, histEval_mergeSortedHist, histEval_mergeSortedHist,
        histEval_mergeSortedHist, histEval_mergeSortedHist, histEval_mergeSortedHist,
        ← sum_trie_eq_histEval_sorted (fun r => f (0, r)) c0 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (1, r)) c1 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (2, r)) c2 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (3, r)) c3 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (4, r)) c4 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (5, r)) c5 g,
        ← sum_trie_eq_histEval_sorted (fun r => f (6, r)) c6 g]
    ring

theorem sum_trie_ppKeyOf_eq_histEval (t : Trie7 5)
    (hcov : trieAll (fun w => T5_keyTrie.getVal w != 0) t = true) (g : ℕ → ℕ) :
    ∑ w ∈ t.toFinset, g (ppKeyOf w) = histEval (histOf_pp t) g := by
  rw [histOf_pp, ← sum_trie_eq_histEval_sorted]
  refine Finset.sum_congr rfl fun w hw => ?_
  have hw0 := (trieAll_eq_true (fun w => T5_keyTrie.getVal w != 0) t).mp hcov w hw
  rw [T5_keyTrie_getVal_eq w hw0]

theorem and_reqMask_ne_zero_iff (rects : List (ℕ × ℕ)) (hb : ∀ p ∈ rects, p.1 < 156 ∧ p.2 < 156)
    (u v : StrongPowV (ZMod 7) 5) :
    (ppMaskOf v &&& reqMask rects (ppMaskOf u) != 0) = true ↔
      ∃ p ∈ rects, (ppRectAt p.1).inClosedNbr u = true ∧ (ppRectAt p.2).inClosedNbr v = true := by
  rw [reqMask, bit_and_reqMask_foldl]
  have hzero : (ppMaskOf v &&& 0 != 0) = false := by simp
  rw [hzero, Bool.false_or, List.any_eq_true]
  constructor
  · rintro ⟨p, hp, hbm⟩
    simp only [Bool.and_eq_true, nat_shiftRight_and_one_eq_testBit] at hbm
    have hpb := hb p hp
    refine ⟨p, hp, ?_, ?_⟩
    · rw [← ppMTrie_testBit ⟨p.1, hpb.1⟩ u]; exact hbm.1
    · rw [← ppMTrie_testBit ⟨p.2, hpb.2⟩ v]; exact hbm.2
  · rintro ⟨p, hp, hu, hv⟩
    have hpb := hb p hp
    refine ⟨p, hp, ?_⟩
    simp only [Bool.and_eq_true, nat_shiftRight_and_one_eq_testBit]
    exact ⟨by rw [ppMaskOf, ppMTrie_testBit ⟨p.1, hpb.1⟩ u]; exact hu,
           by rw [ppMaskOf, ppMTrie_testBit ⟨p.2, hpb.2⟩ v]; exact hv⟩

def idx10OfKeys_pp (kA kB : ℕ) : ℕ :=
  let sA := kA % 4; let mA := kA / 4
  let a0 := (sA >>> 1) &&& 1; let a1 := sA &&& 1
  let ro := reqMask ppOutRects mA; let ri := reqMask ppInRects mA
  let sB := kB % 4; let mB := kB / 4
  let b0 := (sB >>> 1) &&& 1; let b1 := sB &&& 1
  let inX0 := (a0 &&& b0) ||| (a1 &&& b1)
  let inX1 := (a0 &&& b1) ||| (a1 &&& b0)
  let inJo := if (mB &&& ro) != 0 then 1 else 0
  let inJi := if (mB &&& ri) != 0 then 1 else 0
  (((inX0 <<< 3) ||| (inX1 <<< 2)) ||| (inJo <<< 1)) ||| inJi

theorem idx10OfKeys_pp_lt (kA kB : ℕ) : idx10OfKeys_pp kA kB < 16 := by
  dsimp only [idx10OfKeys_pp]
  let x0 := ((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) >>> 1 &&& 1) ||| ((kA % 4) &&& 1) &&& ((kB % 4) &&& 1)
  let x1 := ((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) &&& 1) ||| ((kA % 4) &&& 1) &&& ((kB % 4) >>> 1 &&& 1)
  let jo := if (kB / 4 &&& reqMask ppOutRects (kA / 4) != 0) = true then 1 else 0
  let ji := if (kB / 4 &&& reqMask ppInRects (kA / 4) != 0) = true then 1 else 0
  have hx0 : x0 < 2 := Nat.or_lt_two_pow
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
  have hx1 : x1 < 2 := Nat.or_lt_two_pow
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
  have hjo : jo < 2 := by dsimp only [jo]; split_ifs <;> decide
  have hji : ji < 2 ^ 4 := by dsimp only [ji]; split_ifs <;> decide
  have hx0s : (x0 <<< 3) < 2 ^ 4 := by rw [Nat.shiftLeft_eq]; norm_num at hx0 ⊢; omega
  have hx1s : (x1 <<< 2) < 2 ^ 4 := by rw [Nat.shiftLeft_eq]; norm_num at hx1 ⊢; omega
  have hjos : (jo <<< 1) < 2 ^ 4 := by rw [Nat.shiftLeft_eq]; norm_num at hjo ⊢; omega
  have h1 := Nat.or_lt_two_pow hx0s hx1s
  have h2 := Nat.or_lt_two_pow h1 hjos
  have h3 := Nat.or_lt_two_pow h2 hji
  norm_num at h3
  exact h3

open Classical in
/-- `4`-bit signature on `Fin 10 → ZMod 7` with `J₁₀^{++}` in bits `1,0`. -/
noncomputable def sig10Pi_pp (z : Fin 10 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 10) X0_10 z then 8 else 0) +
  (if inNbr (strongPowPi C7 10) X1_10 z then 4 else 0) +
  (if inNbr (strongPowPi C7 10) J10pp_out z then 2 else 0) +
  (if inNbr (strongPowPi C7 10) J10pp_in z then 1 else 0)

private theorem inNbr_biUnion_rectPi10_pp (rects : List (ℕ × ℕ)) (u v : StrongPowV (ZMod 7) 5) :
    inNbr (strongPowPi C7 10) (rects.toFinset.biUnion fun p => rectPi10_pp p.1 p.2)
      ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) ↔
      ∃ p ∈ rects, (ppRectAt p.1).inClosedNbr u = true ∧ (ppRectAt p.2).inClosedNbr v = true := by
  rw [inNbr_biUnion]
  constructor
  · rintro ⟨p, hp, hnb⟩
    have hp' := List.mem_toFinset.mp hp
    rw [rectPi10_pp] at hnb
    change inNbr (strongPowPi C7 (5 + 5)) _ _ at hnb
    rw [inNbr_prodSet, inNbr_piSet5, inNbr_piSet5] at hnb
    exact ⟨p, hp', hnb⟩
  · rintro ⟨p, hp, hu, hv⟩
    refine ⟨p, List.mem_toFinset.mpr hp, ?_⟩
    rw [rectPi10_pp]
    change inNbr (strongPowPi C7 (5 + 5)) _ _
    rw [inNbr_prodSet, inNbr_piSet5, inNbr_piSet5]
    exact ⟨hu, hv⟩

private theorem pack4_eq_bits (p3 p2 p1 p0 : Prop) [Decidable p3] [Decidable p2] [Decidable p1] [Decidable p0] :
    ((if p3 then 1 else 0) <<< 3) ||| ((if p2 then 1 else 0) <<< 2) |||
      ((if p1 then 1 else 0) <<< 1) ||| (if p0 then 1 else 0) =
    (if p3 then 8 else 0) + (if p2 then 4 else 0) + (if p1 then 2 else 0) + (if p0 then 1 else 0) := by
  by_cases h3 : p3 <;> by_cases h2 : p2 <;> by_cases h1 : p1 <;> by_cases h0 : p0 <;>
    simp [h3, h2, h1, h0]

theorem idx10OfKeys_pp_eq_sig10Pi_pp (u v : StrongPowV (ZMod 7) 5) :
    idx10OfKeys_pp (ppKeyOf u) (ppKeyOf v) =
      sig10Pi_pp ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
  classical
  dsimp only [idx10OfKeys_pp, sig10Pi_pp]
  rw [ppKeyOf_mod_four, ppKeyOf_mod_four, ppKeyOf_div_four, ppKeyOf_div_four]
  have hX0 : (((sig5Bool u >>> 1 &&& 1) &&& (sig5Bool v >>> 1 &&& 1)) |||
              ((sig5Bool u &&& 1) &&& (sig5Bool v &&& 1))) =
      if inNbr (strongPowPi C7 10) X0_10
          ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) then 1 else 0 := by
    have hx : inNbr (strongPowPi C7 10) X0_10
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) ↔
        ((tX05.inClosedNbr u = true ∧ tX05.inClosedNbr v = true) ∨
         (tX15.inClosedNbr u = true ∧ tX15.inClosedNbr v = true)) := by
      rw [X0_10, inNbr_union]
      change inNbr (strongPowPi C7 (5 + 5)) _ _ ∨ inNbr (strongPowPi C7 (5 + 5)) _ _ ↔ _
      simp_rw [inNbr_prodSet, inNbr_piSet5]
    rw [ite_congr (propext hx) (fun _ => rfl) (fun _ => rfl)]
    dsimp only [sig5Bool]
    by_cases hu0 : tX05.inClosedNbr u = true <;> by_cases hu1 : tX15.inClosedNbr u = true <;>
      by_cases hv0 : tX05.inClosedNbr v = true <;> by_cases hv1 : tX15.inClosedNbr v = true <;>
      simp [hu0, hu1, hv0, hv1]
  have hX1 : (((sig5Bool u >>> 1 &&& 1) &&& (sig5Bool v &&& 1)) |||
              ((sig5Bool u &&& 1) &&& (sig5Bool v >>> 1 &&& 1))) =
      if inNbr (strongPowPi C7 10) X1_10
          ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) then 1 else 0 := by
    have hx : inNbr (strongPowPi C7 10) X1_10
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) ↔
        ((tX05.inClosedNbr u = true ∧ tX15.inClosedNbr v = true) ∨
         (tX15.inClosedNbr u = true ∧ tX05.inClosedNbr v = true)) := by
      rw [X1_10, inNbr_union]
      change inNbr (strongPowPi C7 (5 + 5)) _ _ ∨ inNbr (strongPowPi C7 (5 + 5)) _ _ ↔ _
      simp_rw [inNbr_prodSet, inNbr_piSet5]
    rw [ite_congr (propext hx) (fun _ => rfl) (fun _ => rfl)]
    dsimp only [sig5Bool]
    by_cases hu0 : tX05.inClosedNbr u = true <;> by_cases hu1 : tX15.inClosedNbr u = true <;>
      by_cases hv0 : tX05.inClosedNbr v = true <;> by_cases hv1 : tX15.inClosedNbr v = true <;>
      simp [hu0, hu1, hv0, hv1]
  have hJo : (ppMaskOf v &&& reqMask ppOutRects (ppMaskOf u) != 0) = true ↔
      inNbr (strongPowPi C7 10) J10pp_out
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
    rw [and_reqMask_ne_zero_iff ppOutRects ppOutRects_bound u v, J10pp_out_def, inNbr_biUnion_rectPi10_pp]
  have hJi : (ppMaskOf v &&& reqMask ppInRects (ppMaskOf u) != 0) = true ↔
      inNbr (strongPowPi C7 10) J10pp_in
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
    rw [and_reqMask_ne_zero_iff ppInRects ppInRects_bound u v, J10pp_in_def, inNbr_biUnion_rectPi10_pp]
  rw [hX0, hX1, ite_congr (propext hJo) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hJi) (fun _ => rfl) (fun _ => rfl)]
  exact pack4_eq_bits _ _ _ _

private theorem eval_dist10_16_row_pp_go (kA cA : ℕ) (hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
    vec16Eval (dist10_16_row_pp.go cA ((kA % 4) >>> 1 &&& 1) ((kA % 4) &&& 1)
        (reqMask ppOutRects (kA / 4)) (reqMask ppInRects (kA / 4)) hB acc) g =
      vec16Eval acc g + (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_pp kA kB)).sum := by
  induction hB generalizing acc with
  | nil => simp [dist10_16_row_pp.go]
  | cons p rest ih =>
    rcases p with ⟨kB, cB⟩
    dsimp only [dist10_16_row_pp.go]
    rw [ih]
    have hlt := idx10OfKeys_pp_lt kA kB
    have heq : ((((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) >>> 1 &&& 1) |||
        ((kA % 4) &&& 1) &&& ((kB % 4) &&& 1)) <<< 3 |||
        ((((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) &&& 1) |||
        ((kA % 4) &&& 1) &&& ((kB % 4) >>> 1 &&& 1)) <<< 2) |||
        ((if (kB / 4 &&& reqMask ppOutRects (kA / 4) != 0) = true then 1 else 0) <<< 1)) |||
        (if (kB / 4 &&& reqMask ppInRects (kA / 4) != 0) = true then 1 else 0) = idx10OfKeys_pp kA kB := rfl
    rw [heq, vec16Eval_addAt acc ⟨idx10OfKeys_pp kA kB, hlt⟩ (cA * cB) g]
    simp [List.map_cons, List.sum_cons, Nat.add_assoc]

private theorem eval_dist10_16_hist_pp_go (hA hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
    vec16Eval (dist10_16_hist_pp.go hB hA acc) g =
      vec16Eval acc g +
        (hA.map fun (kA, cA) => (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_pp kA kB)).sum).sum := by
  induction hA generalizing acc with
  | nil => simp [dist10_16_hist_pp.go]
  | cons p rest ih =>
    rcases p with ⟨kA, cA⟩
    dsimp only [dist10_16_hist_pp.go]
    rw [ih, vec16Eval_add]
    have hrow : vec16Eval (dist10_16_row_pp kA cA hB) g =
        (hB.map fun (kB, cB) => cA * cB * g (idx10OfKeys_pp kA kB)).sum := by
      dsimp only [dist10_16_row_pp]
      rw [eval_dist10_16_row_pp_go, vec16Eval_zero, zero_add]
    rw [hrow, List.map_cons, List.sum_cons, Nat.add_assoc]

theorem eval_dist10_16_hist_pp_pi (tA tB : Trie7 5)
    (hA : trieAll (fun w => T5_keyTrie.getVal w != 0) tA = true)
    (hB : trieAll (fun w => T5_keyTrie.getVal w != 0) tB = true)
    (g : ℕ → ℕ) :
    vec16Eval (dist10_16_hist_pp (histOf_pp tA) (histOf_pp tB)) g =
      ∑ z ∈ prodSet (piSet5 tA) (piSet5 tB), g (sig10Pi_pp z) := by
  rw [dist10_16_hist_pp, eval_dist10_16_hist_pp_go, vec16Eval_zero, zero_add]
  have h1 : ∀ kA : ℕ × ℕ, (List.map (fun x => kA.2 * x.2 * g (idx10OfKeys_pp kA.1 x.1)) (histOf_pp tB)).sum =
      kA.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_pp kA.1 (ppKeyOf v)) := by
    intro ⟨kA, cA⟩
    rw [sum_trie_ppKeyOf_eq_histEval tB hB (fun kB => g (idx10OfKeys_pp kA kB))]
    dsimp only [histEval]
    have hmul : List.map (fun x => cA * x.2 * g (idx10OfKeys_pp kA x.1)) (histOf_pp tB) =
        List.map (fun x => cA * (x.2 * g (idx10OfKeys_pp kA x.1))) (histOf_pp tB) :=
      List.map_congr_left fun x _ => by ring
    rw [hmul, List.sum_map_mul_left]
  have h2 : (List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_pp x.1 y.1)) (histOf_pp tB)).sum)
      (histOf_pp tA)).sum =
      ∑ u ∈ tA.toFinset, ∑ v ∈ tB.toFinset, g (idx10OfKeys_pp (ppKeyOf u) (ppKeyOf v)) := by
    have hm : List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_pp x.1 y.1)) (histOf_pp tB)).sum)
        (histOf_pp tA) =
        List.map (fun x => x.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_pp x.1 (ppKeyOf v))) (histOf_pp tA) :=
      List.map_congr_left fun x _ => h1 x
    rw [hm]
    exact (sum_trie_ppKeyOf_eq_histEval tA hA fun kA => ∑ v ∈ tB.toFinset, g (idx10OfKeys_pp kA (ppKeyOf v))).symm
  rw [h2, prodSet_def, Finset.sum_map, Finset.sum_product, piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun v _ => ?_
  exact congrArg g (idx10OfKeys_pp_eq_sig10Pi_pp u v)

/-! ### `sum_T10_pp` for `J10pp_out`, `J10pp_in`, and `R10` letters -/

def vec16OfRects_pp : List (ℕ × ℕ) → Vec16
  | [] => {}
  | [(ia, ib)] => dist10_16_hist_pp (histOf_pp (t5ppRectAt ia)) (histOf_pp (t5ppRectAt ib))
  | (ia, ib) :: rest =>
    (dist10_16_hist_pp (histOf_pp (t5ppRectAt ia)) (histOf_pp (t5ppRectAt ib))).add (vec16OfRects_pp rest)

private theorem vec16Eval_vec16OfRects_pp_cons (a b : ℕ) (rest : List (ℕ × ℕ)) (g : ℕ → ℕ) :
    vec16Eval (vec16OfRects_pp ((a, b) :: rest)) g =
      vec16Eval (dist10_16_hist_pp (histOf_pp (t5ppRectAt a)) (histOf_pp (t5ppRectAt b))) g +
        vec16Eval (vec16OfRects_pp rest) g := by
  cases rest with
  | nil => simp [vec16OfRects_pp, vec16Eval_zero]
  | cons q rest' => simp [vec16OfRects_pp, vec16Eval_add]

theorem sum_biUnion_rectPi10_map_T10_pp : ∀ (l : List (ℕ × ℕ)),
    ppRectListPairwiseDisj l = true →
    (∀ p ∈ l, p.1 < 156 ∧ p.2 < 156) →
    ∀ (g : ℕ → ℕ),
      ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (l.toFinset.biUnion fun p => rectPi10_pp p.1 p.2),
          g (sig10Pi_pp z) =
        vec16Eval (vec16OfRects_pp l) g
  | [], _, _, g => by simp [vec16OfRects_pp, vec16Eval_zero]
  | (a, b) :: rest, hdisj, hb, g => by
    simp only [ppRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hba := hb (a, b) (by simp)
    have hsep : Sep (strongPowPi C7 10) (rectPi10_pp a b)
        (rest.toFinset.biUnion fun p => rectPi10_pp p.1 p.2) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
      exact rectPi10_pp_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq
    have hmap : Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (rectPi10_pp a b) =
        prodSet (piSet5 (t5ppRectAt a)) (piSet5 (t5ppRectAt b)) := by
      rw [rectPi10_pp, T10_pi_iso]
      change Finset.map _ (prodSet (piSet5 (ppRectAt a)) (piSet5 (ppRectAt b))) = _
      rw [prodSet_map_iso]
      congr 1
      · exact piSet5_map_ppRectAt a hba.1
      · exact piSet5_map_ppRectAt b hba.2
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        hmap, ← eval_dist10_16_hist_pp_pi _ _ (t5ppRectAt_key_cov a hba.1) (t5ppRectAt_key_cov b hba.2),
        sum_biUnion_rectPi10_map_T10_pp rest hdisj.2 (fun q hq => hb q (by simp [hq])) g,
        vec16Eval_vec16OfRects_pp_cons]

theorem vec16OfRects_pp_out_eq : vec16OfRects_pp ppOutRects = d16_pp_TJout_val := by

  dsimp [vec16OfRects_pp, ppOutRects]

  rw [h_t5ppRect0_def, h_t5ppRect1_def, h_t5ppRect2_def, h_t5ppRect3_def, h_t5ppRect4_def, h_t5ppRect5_def, h_t5ppRect6_def, h_t5ppRect7_def, h_t5ppRect8_def, h_t5ppRect9_def, h_t5ppRect10_def, h_t5ppRect11_def, h_t5ppRect12_def, h_t5ppRect13_def, h_t5ppRect14_def, h_t5ppRect15_def, h_t5ppRect16_def, h_t5ppRect17_def, h_t5ppRect18_def, h_t5ppRect19_def, h_t5ppRect20_def, h_t5ppRect21_def, h_t5ppRect22_def, h_t5ppRect23_def, h_t5ppRect24_def, h_t5ppRect25_def, h_t5ppRect26_def, h_t5ppRect27_def, h_t5ppRect28_def, h_t5ppRect29_def, h_t5ppRect30_def, h_t5ppRect31_def, h_t5ppRect32_def, h_t5ppRect33_def, h_t5ppRect34_def, h_t5ppRect35_def, h_t5ppRect0_eq, h_t5ppRect1_eq, h_t5ppRect2_eq, h_t5ppRect3_eq, h_t5ppRect4_eq, h_t5ppRect5_eq, h_t5ppRect6_eq, h_t5ppRect7_eq, h_t5ppRect8_eq, h_t5ppRect9_eq, h_t5ppRect10_eq, h_t5ppRect11_eq, h_t5ppRect12_eq, h_t5ppRect13_eq, h_t5ppRect14_eq, h_t5ppRect15_eq, h_t5ppRect16_eq, h_t5ppRect17_eq, h_t5ppRect18_eq, h_t5ppRect19_eq, h_t5ppRect20_eq, h_t5ppRect21_eq, h_t5ppRect22_eq, h_t5ppRect23_eq, h_t5ppRect24_eq, h_t5ppRect25_eq, h_t5ppRect26_eq, h_t5ppRect27_eq, h_t5ppRect28_eq, h_t5ppRect29_eq, h_t5ppRect30_eq, h_t5ppRect31_eq, h_t5ppRect32_eq, h_t5ppRect33_eq, h_t5ppRect34_eq, h_t5ppRect35_eq, v_pp_out_0_eq, v_pp_out_1_eq, v_pp_out_2_eq, v_pp_out_3_eq, v_pp_out_4_eq, v_pp_out_5_eq, v_pp_out_6_eq, v_pp_out_7_eq, v_pp_out_8_eq, v_pp_out_9_eq, v_pp_out_10_eq, v_pp_out_11_eq, v_pp_out_12_eq, v_pp_out_13_eq, v_pp_out_14_eq, v_pp_out_15_eq, v_pp_out_16_eq, v_pp_out_17_eq, v_pp_out_18_eq, d16_pp_TJout_val_eq]


theorem vec16OfRects_pp_in_eq : vec16OfRects_pp ppInRects = d16_pp_TJin_val := by

  dsimp [vec16OfRects_pp, ppInRects, ppInNotX1Rects, ppInX1Rects]

  rw [h_t5ppRect1_def, h_t5ppRect2_def, h_t5ppRect3_def, h_t5ppRect8_def, h_t5ppRect11_def, h_t5ppRect24_def, h_t5ppRect26_def, h_t5ppRect28_def, h_t5ppRect31_def, h_t5ppRect32_def, h_t5ppRect34_def, h_t5ppRect35_def, h_t5ppRect36_def, h_t5ppRect37_def, h_t5ppRect38_def, h_t5ppRect39_def, h_t5ppRect40_def, h_t5ppRect41_def, h_t5ppRect42_def, h_t5ppRect43_def, h_t5ppRect44_def, h_t5ppRect45_def, h_t5ppRect46_def, h_t5ppRect47_def, h_t5ppRect48_def, h_t5ppRect49_def, h_t5ppRect50_def, h_t5ppRect51_def, h_t5ppRect52_def, h_t5ppRect53_def, h_t5ppRect54_def, h_t5ppRect55_def, h_t5ppRect56_def, h_t5ppRect57_def, h_t5ppRect58_def, h_t5ppRect59_def, h_t5ppRect60_def, h_t5ppRect61_def, h_t5ppRect62_def, h_t5ppRect63_def, h_t5ppRect64_def, h_t5ppRect65_def, h_t5ppRect66_def, h_t5ppRect67_def, h_t5ppRect68_def, h_t5ppRect69_def, h_t5ppRect70_def, h_t5ppRect71_def, h_t5ppRect72_def, h_t5ppRect73_def, h_t5ppRect74_def, h_t5ppRect75_def, h_t5ppRect76_def, h_t5ppRect77_def, h_t5ppRect78_def, h_t5ppRect79_def, h_t5ppRect80_def, h_t5ppRect81_def, h_t5ppRect82_def, h_t5ppRect83_def, h_t5ppRect84_def, h_t5ppRect85_def, h_t5ppRect86_def, h_t5ppRect87_def, h_t5ppRect88_def, h_t5ppRect89_def, h_t5ppRect90_def, h_t5ppRect91_def, h_t5ppRect92_def, h_t5ppRect93_def, h_t5ppRect94_def, h_t5ppRect95_def, h_t5ppRect96_def, h_t5ppRect97_def, h_t5ppRect98_def, h_t5ppRect99_def, h_t5ppRect100_def, h_t5ppRect101_def, h_t5ppRect102_def, h_t5ppRect103_def, h_t5ppRect104_def, h_t5ppRect105_def, h_t5ppRect106_def, h_t5ppRect107_def, h_t5ppRect108_def, h_t5ppRect109_def, h_t5ppRect110_def, h_t5ppRect111_def, h_t5ppRect112_def, h_t5ppRect113_def, h_t5ppRect114_def, h_t5ppRect115_def, h_t5ppRect116_def, h_t5ppRect117_def, h_t5ppRect118_def, h_t5ppRect119_def, h_t5ppRect120_def, h_t5ppRect121_def, h_t5ppRect122_def, h_t5ppRect123_def, h_t5ppRect124_def, h_t5ppRect125_def, h_t5ppRect126_def, h_t5ppRect127_def, h_t5ppRect128_def, h_t5ppRect129_def, h_t5ppRect130_def, h_t5ppRect131_def, h_t5ppRect132_def, h_t5ppRect133_def, h_t5ppRect134_def, h_t5ppRect135_def, h_t5ppRect136_def, h_t5ppRect137_def, h_t5ppRect138_def, h_t5ppRect139_def, h_t5ppRect140_def, h_t5ppRect141_def, h_t5ppRect142_def, h_t5ppRect143_def, h_t5ppRect144_def, h_t5ppRect145_def, h_t5ppRect146_def, h_t5ppRect147_def, h_t5ppRect148_def, h_t5ppRect149_def, h_t5ppRect150_def, h_t5ppRect151_def, h_t5ppRect152_def, h_t5ppRect153_def, h_t5ppRect154_def, h_t5ppRect155_def, h_t5ppRect1_eq, h_t5ppRect2_eq, h_t5ppRect3_eq, h_t5ppRect8_eq, h_t5ppRect11_eq, h_t5ppRect24_eq, h_t5ppRect26_eq, h_t5ppRect28_eq, h_t5ppRect31_eq, h_t5ppRect32_eq, h_t5ppRect34_eq, h_t5ppRect35_eq, h_t5ppRect36_eq, h_t5ppRect37_eq, h_t5ppRect38_eq, h_t5ppRect39_eq, h_t5ppRect40_eq, h_t5ppRect41_eq, h_t5ppRect42_eq, h_t5ppRect43_eq, h_t5ppRect44_eq, h_t5ppRect45_eq, h_t5ppRect46_eq, h_t5ppRect47_eq, h_t5ppRect48_eq, h_t5ppRect49_eq, h_t5ppRect50_eq, h_t5ppRect51_eq, h_t5ppRect52_eq, h_t5ppRect53_eq, h_t5ppRect54_eq, h_t5ppRect55_eq, h_t5ppRect56_eq, h_t5ppRect57_eq, h_t5ppRect58_eq, h_t5ppRect59_eq, h_t5ppRect60_eq, h_t5ppRect61_eq, h_t5ppRect62_eq, h_t5ppRect63_eq, h_t5ppRect64_eq, h_t5ppRect65_eq, h_t5ppRect66_eq, h_t5ppRect67_eq, h_t5ppRect68_eq, h_t5ppRect69_eq, h_t5ppRect70_eq, h_t5ppRect71_eq, h_t5ppRect72_eq, h_t5ppRect73_eq, h_t5ppRect74_eq, h_t5ppRect75_eq, h_t5ppRect76_eq, h_t5ppRect77_eq, h_t5ppRect78_eq, h_t5ppRect79_eq, h_t5ppRect80_eq, h_t5ppRect81_eq, h_t5ppRect82_eq, h_t5ppRect83_eq, h_t5ppRect84_eq, h_t5ppRect85_eq, h_t5ppRect86_eq, h_t5ppRect87_eq, h_t5ppRect88_eq, h_t5ppRect89_eq, h_t5ppRect90_eq, h_t5ppRect91_eq, h_t5ppRect92_eq, h_t5ppRect93_eq, h_t5ppRect94_eq, h_t5ppRect95_eq, h_t5ppRect96_eq, h_t5ppRect97_eq, h_t5ppRect98_eq, h_t5ppRect99_eq, h_t5ppRect100_eq, h_t5ppRect101_eq, h_t5ppRect102_eq, h_t5ppRect103_eq, h_t5ppRect104_eq, h_t5ppRect105_eq, h_t5ppRect106_eq, h_t5ppRect107_eq, h_t5ppRect108_eq, h_t5ppRect109_eq, h_t5ppRect110_eq, h_t5ppRect111_eq, h_t5ppRect112_eq, h_t5ppRect113_eq, h_t5ppRect114_eq, h_t5ppRect115_eq, h_t5ppRect116_eq, h_t5ppRect117_eq, h_t5ppRect118_eq, h_t5ppRect119_eq, h_t5ppRect120_eq, h_t5ppRect121_eq, h_t5ppRect122_eq, h_t5ppRect123_eq, h_t5ppRect124_eq, h_t5ppRect125_eq, h_t5ppRect126_eq, h_t5ppRect127_eq, h_t5ppRect128_eq, h_t5ppRect129_eq, h_t5ppRect130_eq, h_t5ppRect131_eq, h_t5ppRect132_eq, h_t5ppRect133_eq, h_t5ppRect134_eq, h_t5ppRect135_eq, h_t5ppRect136_eq, h_t5ppRect137_eq, h_t5ppRect138_eq, h_t5ppRect139_eq, h_t5ppRect140_eq, h_t5ppRect141_eq, h_t5ppRect142_eq, h_t5ppRect143_eq, h_t5ppRect144_eq, h_t5ppRect145_eq, h_t5ppRect146_eq, h_t5ppRect147_eq, h_t5ppRect148_eq, h_t5ppRect149_eq, h_t5ppRect150_eq, h_t5ppRect151_eq, h_t5ppRect152_eq, h_t5ppRect153_eq, h_t5ppRect154_eq, h_t5ppRect155_eq, v_pp_in_0_eq, v_pp_in_1_eq, v_pp_in_2_eq, v_pp_in_3_eq, v_pp_in_4_eq, v_pp_in_5_eq, v_pp_in_6_eq, v_pp_in_7_eq, v_pp_in_8_eq, v_pp_in_9_eq, v_pp_in_10_eq, v_pp_in_11_eq, v_pp_in_12_eq, v_pp_in_13_eq, v_pp_in_14_eq, v_pp_in_15_eq, v_pp_in_16_eq, v_pp_in_17_eq, v_pp_in_18_eq, v_pp_in_19_eq, v_pp_in_20_eq, v_pp_in_21_eq, v_pp_in_22_eq, v_pp_in_23_eq, v_pp_in_24_eq, v_pp_in_25_eq, v_pp_in_26_eq, v_pp_in_27_eq, v_pp_in_28_eq, v_pp_in_29_eq, v_pp_in_30_eq, v_pp_in_31_eq, v_pp_in_32_eq, v_pp_in_33_eq, v_pp_in_34_eq, v_pp_in_35_eq, v_pp_in_36_eq, v_pp_in_37_eq, v_pp_in_38_eq, v_pp_in_39_eq, v_pp_in_40_eq, v_pp_in_41_eq, v_pp_in_42_eq, v_pp_in_43_eq, v_pp_in_44_eq, v_pp_in_45_eq, v_pp_in_46_eq, v_pp_in_47_eq, v_pp_in_48_eq, v_pp_in_49_eq, v_pp_in_50_eq, v_pp_in_51_eq, v_pp_in_52_eq, v_pp_in_53_eq, v_pp_in_54_eq, v_pp_in_55_eq, v_pp_in_56_eq, v_pp_in_57_eq, v_pp_in_58_eq, v_pp_in_59_eq, v_pp_in_60_eq, v_pp_in_61_eq, v_pp_in_62_eq, v_pp_in_63_eq, v_pp_in_64_eq, v_pp_in_65_eq, v_pp_in_66_eq, v_pp_in_67_eq, v_pp_in_68_eq, v_pp_in_69_eq, v_pp_in_70_eq, d16_pp_TJin_val_eq]


theorem sum_T10_pp_J10_out (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding J10pp_out, g (sig10Pi_pp z) = vec16Eval d16_pp_TJout_val g := by
  rw [J10pp_out_def, sum_biUnion_rectPi10_map_T10_pp ppOutRects ppOutRects_disj ppOutRects_bound g, vec16OfRects_pp_out_eq]

theorem sum_T10_pp_J10_in (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding J10pp_in, g (sig10Pi_pp z) = vec16Eval d16_pp_TJin_val g := by
  rw [J10pp_in_def, sum_biUnion_rectPi10_map_T10_pp ppInRects ppInRects_disj ppInRects_bound g, vec16OfRects_pp_in_eq]

private theorem map_toEquiv_eq_prodSet {dL dR : ℕ}
    (A : Finset (Fin dL → ZMod 7)) (B : Finset (Fin dR → ZMod 7)) :
    Finset.map (strongProdIsoAdd C7 dL dR).toEquiv.toEmbedding (A ×ˢ B) = prodSet A B := by
  rw [← prodSet_def]

private theorem R10_P_BOHV_eq :
    R10.P .B = prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D) ∪
        prodSet (baseR5.P .V) (baseR5.P .A) ∪ prodSet (baseR5.P .D) (baseR5.P .V) ∪
        prodSet (baseR5.P .A) (baseR5.P .H) ∧
    R10.P .O = prodSet (baseR5.P .O) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .O) ∧
    R10.P .H = prodSet (baseR5.P .H) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .V) ∧
    R10.P .V = prodSet (baseR5.P .V) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .H) := by
  rw [R10_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T10_pp_P_B (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .B), g (sig10Pi_pp z) = vec16Eval d16_pp_TB_val g := by
  have s5 := baseR5.hsep
  have h12 := (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .D) (Or.inl (s5 .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := baseR5.P .B) (B₂ := baseR5.P .A) (Or.inl (s5 .B .V rfl)))
    (prodSet_sep (A₁ := baseR5.P .H) (A₂ := baseR5.P .V) (Or.inr (s5 .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := baseR5.P .B) (A₂ := baseR5.P .D) (Or.inr (s5 .B .V rfl)))
    (prodSet_sep (A₁ := baseR5.P .H) (A₂ := baseR5.P .D) (Or.inr (s5 .D .V rfl))))
    (prodSet_sep (B₁ := baseR5.P .A) (B₂ := baseR5.P .V) (Or.inl (s5 .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := baseR5.P .B) (A₂ := baseR5.P .A) (Or.inr (s5 .B .H rfl)))
    (prodSet_sep (B₁ := baseR5.P .D) (B₂ := baseR5.P .H) (Or.inl (s5 .H .A rfl))))
    (prodSet_sep (A₁ := baseR5.P .V) (A₂ := baseR5.P .A) (Or.inr (s5 .A .H rfl))))
    (prodSet_sep (B₁ := baseR5.P .V) (B₂ := baseR5.P .H) (Or.inl (s5 .D .A rfl)))).disjoint
  rw [R10_P_BOHV_eq.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.2.2.1, hb.2.2.2.1, hb.2.2.2.2.2.2, hb.2.2.1]
  change _ = vec16Eval d16_pp_TB_val g
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have mTB : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tB5) = piSet5 tTB5 := piSet5_map_T5 tTB5_map_ok tTB5_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  rw [mTB, mTPH, mTPV, mTXH, mTXV]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTB5_key_cov tTB5_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTPH5_key_cov tTXH5_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTPV5_key_cov tTXV5_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTXH5_key_cov tTPV5_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTXV5_key_cov tTPH5_key_cov,
      h_tTB5_pp_eq, h_tTPH5_pp_eq, h_tTPV5_pp_eq, h_tTXH5_pp_eq, h_tTXV5_pp_eq,
      ← d16_pp_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T10_pp_P_O (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .O), g (sig10Pi_pp z) = vec16Eval d16_pp_TS_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (baseR5.hsep .O .N rfl))).disjoint
  rw [R10_P_BOHV_eq.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.1, hb.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTS : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tS5) = piSet5 tTS5 := piSet5_map_T5 tTS5_map_ok tTS5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTS, mTX0]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTS5_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTS5_key_cov,
      h_tTS5_pp_eq, h_tTX05_pp_eq, ← vec16Eval_add, d16_pp_TS_val_eq]

theorem sum_T10_pp_P_H (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .H), g (sig10Pi_pp z) = vec16Eval d16_pp_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (baseR5.hsep .H .N rfl))).disjoint
  rw [R10_P_BOHV_eq.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.1, hb.2.1, hb.2.2.2.2.2.2]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTPH, mTPV, mTX0]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTPH5_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTPV5_key_cov,
      h_tTPH5_pp_eq, h_tTX05_pp_eq, h_tTPV5_pp_eq, ← vec16Eval_add, d16_pp_TPH_val_eq]

theorem sum_T10_pp_P_V (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .V), g (sig10Pi_pp z) = vec16Eval d16_pp_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (baseR5.hsep .V .N rfl))).disjoint
  rw [R10_P_BOHV_eq.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.2, hb.2.1, hb.2.2.2.2.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTPV, mTPH, mTX0]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTPV5_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTPH5_key_cov,
      h_tTPV5_pp_eq, h_tTX05_pp_eq, h_tTPH5_pp_eq, ← vec16Eval_add, d16_pp_TPV_val_eq]

theorem sum_T10_pp_P_N (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .N), g (sig10Pi_pp z) = vec16Eval d16_pp_TX0_val g := by
  have hsep5 : Sep (strongPowPi C7 5) (piSet5 tX05) (piSet5 tX15) := by
    rw [piSet5_X15_eq, ← baseR5_P_eq.2.1, ← baseR5_P_eq.2.2.1, ← baseR5_P_eq.2.2.2.1]
    exact Sep.union_right (baseR5.hsep .N .A rfl) (baseR5.hsep .N .D rfl)
  have h12 := (prodSet_sep (B₁ := piSet5 tX05) (B₂ := piSet5 tX15) (Or.inl hsep5)).disjoint
  rw [R10_N_eq_X0_10, X0_10]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTX1 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX15) = piSet5 tTX15 := piSet5_map_T5 tTX15_map_ok tTX15_card_eq
  rw [mTX0, mTX1]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX15_key_cov tTX15_key_cov,
      h_tTX05_pp_eq, h_tTX15_pp_eq, ← vec16Eval_add, d16_pp_TX0_val_eq]

theorem sum_T10_pp_P_D (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .D), g (sig10Pi_pp z) = vec16Eval d16_pp_TXH_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .A) (Or.inl (baseR5.hsep .D .N rfl))).disjoint
  have hD : R10.P .D = prodSet (baseR5.P .D) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .A) := by
    rw [R10_def]; exact (R10_P_map_prodSet baseR5 baseR5).2.2
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.1, hb.2.1, hb.2.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  rw [mTXH, mTX0, mTXV]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTXH5_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTXV5_key_cov,
      h_tTXH5_pp_eq, h_tTX05_pp_eq, h_tTXV5_pp_eq, ← vec16Eval_add, d16_pp_TXH_val_eq]

theorem sum_T10_pp_P_A (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .A), g (sig10Pi_pp z) = vec16Eval d16_pp_TXV_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .D) (Or.inl (baseR5.hsep .A .N rfl))).disjoint
  have hA : R10.P .A = prodSet (baseR5.P .A) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .D) := by
    rw [R10_def]; exact (R10_P_map_prodSet baseR5 baseR5).2.1
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.1, hb.2.1, hb.2.2.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  rw [mTXV, mTX0, mTXH]
  rw [← eval_dist10_16_hist_pp_pi _ _ tTXV5_key_cov tTX05_key_cov,
      ← eval_dist10_16_hist_pp_pi _ _ tTX05_key_cov tTXH5_key_cov,
      h_tTXV5_pp_eq, h_tTX05_pp_eq, h_tTXH5_pp_eq, ← vec16Eval_add, d16_pp_TXV_val_eq]

/-! ### `R15_het_pp`, `R15_Ahet_pp`, `sig15Pi_pp`, `eval_lift15_prod_pp`, and `sum_T15_pp` -/

@[irreducible] def inp10_pp : HetLeftInput R10 :=
  HetLeftInput.ofSiblingAndParts R10 R10 rfl rfl rfl
    J10pp_out J10pp_in J10pp_out J10pp_in
    J10pp_out_indep J10pp_in_indep J10pp_out_sep_in J10pp_out_sep_R10N
    J10pp_out_indep J10pp_in_indep J10pp_out_sep_in J10pp_out_sep_R10N

theorem inp10_pp_fields :
    inp10_pp.J0_N = R10.P .N ∧ inp10_pp.J0_A = R10.P .A ∧ inp10_pp.J0_D = R10.P .D ∧
    inp10_pp.JH_out = J10pp_out ∧ inp10_pp.JH_in = J10pp_in ∧
    inp10_pp.JV_out = J10pp_out ∧ inp10_pp.JV_in = J10pp_in := by
  unfold inp10_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_het_pp : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10.hetGao baseR5 inp10_pp

theorem R15_het_pp_def : R15_het_pp = R10.hetGao baseR5 inp10_pp := by unfold R15_het_pp; rfl

theorem R15_het_pp_w :
    R15_het_pp.w .B = 46990439 ∧ R15_het_pp.w .N = 35275258 ∧
    R15_het_pp.w .A = 7454670 ∧ R15_het_pp.w .D = 6703815 ∧
    R15_het_pp.w .O = 2504616 ∧ R15_het_pp.w .H = 2504616 ∧ R15_het_pp.w .V = 2504616 := by
  have hw := w_hetGao R10 baseR5 inp10_pp
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10_pp_fields
  have h10N : inp10_pp.J0_N.card = 105709 := by rw [fN]; exact R10_w.2.1
  have h10A : inp10_pp.J0_A.card = 14490 := by rw [fA]; exact R10_w.2.2.1
  have h10D : inp10_pp.J0_D.card = 14490 := by rw [fD]; exact R10_w.2.2.2.1
  have hHo : inp10_pp.JH_out.card = 27488 := by rw [fHo]; exact J10pp_out_card
  have hHi : inp10_pp.JH_in.card = 107265 := by rw [fHi]; exact J10pp_in_card
  have hVo : inp10_pp.JV_out.card = 27488 := by rw [fVo]; exact J10pp_out_card
  have hVi : inp10_pp.JV_in.card = 107265 := by rw [fVi]; exact J10pp_in_card
  rw [h10N, h10A, h10D, hHo, hHi, hVo, hVi,
      R10_w.1, R10_w.2.1, R10_w.2.2.1, R10_w.2.2.2.1, R10_w.2.2.2.2.1, R10_w.2.2.2.2.2.1, R10_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_het_pp_def]
  exact hw

private theorem R10A_N_eq_X0_10 : R10A.P .N = X0_10 := by
  rw [R10A_N_eq_R10_N, R10_N_eq_X0_10]

private theorem R10A_AD_eq_X1_10 : R10A.P .A ∪ R10A.P .D = X1_10 := by
  rw [R10A_AD_eq, R10_AD_eq_X1_10]

private theorem R10A_AD_indep : (strongPowPi C7 10).IsIndepSet ((R10A.P .A ∪ R10A.P .D : Finset _) : Set _) :=
  isIndepSet_union_of_sep (R10A.hindep .A) (R10A.hindep .D) (R10A.hsep .A .D rfl)

private theorem R10A_AD_sep_N : Sep (strongPowPi C7 10) (R10A.P .A ∪ R10A.P .D) (R10A.P .N) :=
  Sep.union_left (R10A.hsep .A .N rfl) (R10A.hsep .D .N rfl)

private theorem J10pp_out_sep_R10AN : Sep (strongPowPi C7 10) J10pp_out (R10A.P .N) := by
  rw [R10A_N_eq_X0_10, ← R10_N_eq_X0_10]; exact J10pp_out_sep_R10N

@[irreducible] def inp10A_pp : HetLeftInput R10A :=
  HetLeftInput.ofSiblingAndParts R10A R10A rfl rfl rfl
    J10pp_out J10pp_in (R10A.P .A ∪ R10A.P .D) (R10A.P .N)
    J10pp_out_indep J10pp_in_indep J10pp_out_sep_in J10pp_out_sep_R10AN
    R10A_AD_indep (R10A.hindep .N) R10A_AD_sep_N R10A_AD_sep_N

theorem inp10A_pp_fields :
    inp10A_pp.J0_N = R10A.P .N ∧ inp10A_pp.J0_A = R10A.P .A ∧ inp10A_pp.J0_D = R10A.P .D ∧
    inp10A_pp.JH_out = J10pp_out ∧ inp10A_pp.JH_in = J10pp_in ∧
    inp10A_pp.JV_out = R10A.P .A ∪ R10A.P .D ∧ inp10A_pp.JV_in = R10A.P .N := by
  unfold inp10A_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_Ahet_pp : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10A.hetGao baseR5 inp10A_pp

theorem R15_Ahet_pp_def : R15_Ahet_pp = R10A.hetGao baseR5 inp10A_pp := by unfold R15_Ahet_pp; rfl

theorem R15_Ahet_pp_w :
    R15_Ahet_pp.w .B = 46990439 ∧ R15_Ahet_pp.w .N = 35303606 ∧
    R15_Ahet_pp.w .A = 8180458 ∧ R15_Ahet_pp.w .D = 5948463 ∧
    R15_Ahet_pp.w .O = 2504616 ∧ R15_Ahet_pp.w .H = 2504616 ∧ R15_Ahet_pp.w .V = 2504616 := by
  have hw := w_hetGao R10A baseR5 inp10A_pp
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10A_pp_fields
  have h10N : inp10A_pp.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_pp.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_pp.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hJo : inp10A_pp.JH_out.card = 27488 := by rw [fHo]; exact J10pp_out_card
  have hJi : inp10A_pp.JH_in.card = 107265 := by rw [fHi]; exact J10pp_in_card
  have hJVo : inp10A_pp.JV_out.card = 28980 := by
    rw [fVo, Finset.card_union_of_disjoint (R10A.hsep .A .D rfl).disjoint]
    change R10A.w .A + R10A.w .D = 28980
    rw [R10A_w.2.2.1, R10A_w.2.2.2.1]
  have hJVi : inp10A_pp.JV_in.card = 105709 := by rw [fVi]; exact R10A_w.2.1
  rw [h10N, h10A, h10D, hJo, hJi, hJVo, hJVi,
      R10A_w.1, R10A_w.2.1, R10A_w.2.2.1, R10A_w.2.2.2.1, R10A_w.2.2.2.2.1, R10A_w.2.2.2.2.2.1, R10A_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_Ahet_pp_def]
  exact hw

theorem R15_Ahet_pp_sigma_w :
    R15_Ahet_pp.sigma.w .B = 46990439 ∧ R15_Ahet_pp.sigma.w .N = 35303606 ∧
    R15_Ahet_pp.sigma.w .A = 5948463 ∧ R15_Ahet_pp.sigma.w .D = 8180458 ∧
    R15_Ahet_pp.sigma.w .O = 2504616 ∧ R15_Ahet_pp.sigma.w .H = 2504616 ∧ R15_Ahet_pp.sigma.w .V = 2504616 := by
  have hw := R15_Ahet_pp_w
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

private theorem R15_Ahet_pp_N_eq :
    R15_Ahet_pp.sigma.P .N = prodSet X0_10 (piSet5 tX05) ∪ prodSet J10pp_out (piSet5 tXH5) ∪
      prodSet X1_10 (piSet5 tXV5) := by
  change R15_Ahet_pp.P .N = _
  rw [R15_Ahet_pp_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
  have hb := baseR5_P_eq
  have ⟨fN, _, _, fHo, _, fVo, _⟩ := inp10A_pp_fields
  rw [fN, fHo, fVo, R10A_N_eq_X0_10, R10A_AD_eq_X1_10, hb.2.1, hb.2.2.2.1, hb.2.2.1]

private theorem R15_Ahet_pp_AD_eq :
    R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D =
      prodSet X1_10 (piSet5 tX05) ∪ prodSet J10pp_in (piSet5 tXH5) ∪ prodSet X0_10 (piSet5 tXV5) := by
  change R15_Ahet_pp.P .D ∪ R15_Ahet_pp.P .A = _
  rw [Finset.union_comm, R15_Ahet_pp_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
  have hb := baseR5_P_eq
  have ⟨_, fA, fD, _, fHi, _, fVi⟩ := inp10A_pp_fields
  rw [fA, fD, fHi, fVi, R10A_N_eq_X0_10, hb.2.1, hb.2.2.2.1, hb.2.2.1]
  rw [← Finset.union_assoc, Finset.union_right_comm (prodSet (R10A.P .A) (piSet5 tX05)) _ (prodSet (R10A.P .D) (piSet5 tX05)),
      ← prodSet_union_left, R10A_AD_eq_X1_10]

open Classical in
/-- `4`-bit signature on `Fin 15 → ZMod 7` with `R15_AX` in bits `3,2` and `R15_Ahet_pp.sigma` in bits `1,0`. -/
noncomputable def sig15Pi_pp (w : Fin 15 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 15) (R15_AX.P .N) w then 8 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) w then 4 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) w then 1 else 0)

private theorem idx15_bit_eq_pp (a3 a2 a1 a0 b2 b1 b0 : Prop)
    [Decidable a3] [Decidable a2] [Decidable a1] [Decidable a0]
    [Decidable b2] [Decidable b1] [Decidable b0] :
    idx15OfBits
      ((if a3 then 8 else 0) + (if a2 then 4 else 0) + (if a1 then 2 else 0) + (if a0 then 1 else 0))
      ((if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) =
      (if (a3 ∧ b2) ∨ (a2 ∧ (b0 ∨ b1)) then 8 else 0) +
      (if (a2 ∧ b2) ∨ (a3 ∧ (b0 ∨ b1)) then 4 else 0) +
      (if (a3 ∧ b2) ∨ (a1 ∧ b1) ∨ (a2 ∧ b0) then 2 else 0) +
      (if (a2 ∧ b2) ∨ (a0 ∧ b1) ∨ (a3 ∧ b0) then 1 else 0) := by
  dsimp only [idx15OfBits]
  by_cases a3 <;> by_cases a2 <;> by_cases a1 <;> by_cases a0 <;>
  by_cases b2 <;> by_cases b1 <;> by_cases b0 <;> simp [*]

theorem idx15OfBits_eq_sig15Pi_pp (z : Fin 10 → ZMod 7) (x : Fin 5 → ZMod 7) :
    idx15OfBits (sig10Pi_pp z) (sig5_3Pi x) = sig15Pi_pp ((strongProdIsoAdd C7 10 5) (z, x)) := by
  classical
  have hu0 : inNbr (strongPowPi C7 15) (R15_AX.P .N) ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) X1_10 z ∧
        (inNbr (strongPowPi C7 5) (piSet5 tXV5) x ∨ inNbr (strongPowPi C7 5) (piSet5 tXH5) x)) := by
    rw [R15_AX_N_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        piSet5_X15_eq, inNbr_union]
  have hu1 : inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) X0_10 z ∧
        (inNbr (strongPowPi C7 5) (piSet5 tXV5) x ∨ inNbr (strongPowPi C7 5) (piSet5 tXH5) x)) := by
    rw [R15_AX_AD_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        piSet5_X15_eq, inNbr_union]
  have hv0 : inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .N) ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) J10pp_out z ∧ inNbr (strongPowPi C7 5) (piSet5 tXH5) x) ∨
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tXV5) x) := by
    rw [R15_Ahet_pp_N_eq, inNbr_union, inNbr_union,
        inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        or_assoc]
  have hv1 : inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D)
        ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) J10pp_in z ∧ inNbr (strongPowPi C7 5) (piSet5 tXH5) x) ∨
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tXV5) x) := by
    rw [R15_Ahet_pp_AD_eq, inNbr_union, inNbr_union,
        inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        or_assoc]
  dsimp only [sig15Pi_pp]
  rw [ite_congr (propext hu0) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hu1) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hv0) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hv1) (fun _ => rfl) (fun _ => rfl)]
  dsimp only [sig10Pi_pp, sig5_3Pi]
  convert idx15_bit_eq_pp _ _ _ _ _ _ _

theorem eval_lift15_prod_pp {A : Finset (Fin 10 → ZMod 7)} {t5 : Trie7 5} {d16 d5t : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig10Pi_pp z) = vec16Eval d16 h)
    (hd5 : dist5_3List t5 = d5t)
    (h0 : d5t.v8 = 0 ∧ d5t.v9 = 0 ∧ d5t.v10 = 0 ∧ d5t.v11 = 0 ∧
          d5t.v12 = 0 ∧ d5t.v13 = 0 ∧ d5t.v14 = 0 ∧ d5t.v15 = 0)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A (piSet5 t5), g (sig15Pi_pp w) = vec16Eval (lift15 d16 d5t) g := by
  rw [prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ piSet5 t5, g (sig15Pi_pp ((strongProdIsoAdd C7 10 5).toEquiv (z, x))) =
      vec16Eval d5t fun s5 => g (idx15OfBits (sig10Pi_pp z) s5) := by
    intro z
    have hs : ∀ x, g (sig15Pi_pp ((strongProdIsoAdd C7 10 5).toEquiv (z, x))) =
        g (idx15OfBits (sig10Pi_pp z) (sig5_3Pi x)) := fun x => congrArg g (idx15OfBits_eq_sig15Pi_pp z x).symm
    simp_rw [hs]
    rw [← eval_dist5_3List_pi t5 (fun s5 => g (idx15OfBits (sig10Pi_pp z) s5)), hd5]
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact (hA (fun s10 => vec16Eval d5t fun s5 => g (idx15OfBits s10 s5))).trans
    (eval_lift15_vec16 d16 d5t h0 g).symm

private theorem d5_TB5_hi : d5_TB5_val.v8 = 0 ∧ d5_TB5_val.v9 = 0 ∧ d5_TB5_val.v10 = 0 ∧ d5_TB5_val.v11 = 0 ∧
    d5_TB5_val.v12 = 0 ∧ d5_TB5_val.v13 = 0 ∧ d5_TB5_val.v14 = 0 ∧ d5_TB5_val.v15 = 0 := by decide
private theorem d5_TS5_hi : d5_TS5_val.v8 = 0 ∧ d5_TS5_val.v9 = 0 ∧ d5_TS5_val.v10 = 0 ∧ d5_TS5_val.v11 = 0 ∧
    d5_TS5_val.v12 = 0 ∧ d5_TS5_val.v13 = 0 ∧ d5_TS5_val.v14 = 0 ∧ d5_TS5_val.v15 = 0 := by decide
private theorem d5_TPH5_hi : d5_TPH5_val.v8 = 0 ∧ d5_TPH5_val.v9 = 0 ∧ d5_TPH5_val.v10 = 0 ∧ d5_TPH5_val.v11 = 0 ∧
    d5_TPH5_val.v12 = 0 ∧ d5_TPH5_val.v13 = 0 ∧ d5_TPH5_val.v14 = 0 ∧ d5_TPH5_val.v15 = 0 := by decide
private theorem d5_TPV5_hi : d5_TPV5_val.v8 = 0 ∧ d5_TPV5_val.v9 = 0 ∧ d5_TPV5_val.v10 = 0 ∧ d5_TPV5_val.v11 = 0 ∧
    d5_TPV5_val.v12 = 0 ∧ d5_TPV5_val.v13 = 0 ∧ d5_TPV5_val.v14 = 0 ∧ d5_TPV5_val.v15 = 0 := by decide
private theorem d5_TX05_hi : d5_TX05_val.v8 = 0 ∧ d5_TX05_val.v9 = 0 ∧ d5_TX05_val.v10 = 0 ∧ d5_TX05_val.v11 = 0 ∧
    d5_TX05_val.v12 = 0 ∧ d5_TX05_val.v13 = 0 ∧ d5_TX05_val.v14 = 0 ∧ d5_TX05_val.v15 = 0 := by decide
private theorem d5_TXH5_hi : d5_TXH5_val.v8 = 0 ∧ d5_TXH5_val.v9 = 0 ∧ d5_TXH5_val.v10 = 0 ∧ d5_TXH5_val.v11 = 0 ∧
    d5_TXH5_val.v12 = 0 ∧ d5_TXH5_val.v13 = 0 ∧ d5_TXH5_val.v14 = 0 ∧ d5_TXH5_val.v15 = 0 := by decide
private theorem d5_TXV5_hi : d5_TXV5_val.v8 = 0 ∧ d5_TXV5_val.v9 = 0 ∧ d5_TXV5_val.v10 = 0 ∧ d5_TXV5_val.v11 = 0 ∧
    d5_TXV5_val.v12 = 0 ∧ d5_TXV5_val.v13 = 0 ∧ d5_TXV5_val.v14 = 0 ∧ d5_TXV5_val.v15 = 0 := by decide
private theorem d5_TX15_hi : d5_TX15_val.v8 = 0 ∧ d5_TX15_val.v9 = 0 ∧ d5_TX15_val.v10 = 0 ∧ d5_TX15_val.v11 = 0 ∧
    d5_TX15_val.v12 = 0 ∧ d5_TX15_val.v13 = 0 ∧ d5_TX15_val.v14 = 0 ∧ d5_TX15_val.v15 = 0 := by decide

private theorem R15_het_pp_P_BOHV_eq :
    R15_het_pp.P .B = prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D) ∪
        prodSet (R10.P .V) (baseR5.P .A) ∪ prodSet (R10.P .D) (baseR5.P .V) ∪
        prodSet (R10.P .A) (baseR5.P .H) ∧
    R15_het_pp.P .O = prodSet (R10.P .O) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .O) ∧
    R15_het_pp.P .H = prodSet (R10.P .H) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .V) ∧
    R15_het_pp.P .V = prodSet (R10.P .V) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .H) := by
  rw [R15_het_pp_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet, inp10_pp_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T15_pp_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .B), g (sig15Pi_pp w) = vec16Eval d15_pp_TB_val g := by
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
  rw [R15_het_pp_P_BOHV_eq.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  change _ = vec16Eval d15_pp_TB_val g
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have mTB : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tB5) = piSet5 tTB5 := piSet5_map_T5 tTB5_map_ok tTB5_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  rw [mTB, mTXH, mTXV, mTPV, mTPH]
  rw [eval_lift15_prod_pp sum_T10_pp_P_B d5_TB5_val_eq d5_TB5_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_H d5_TXH5_val_eq d5_TXH5_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_V d5_TXV5_val_eq d5_TXV5_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_D d5_TPV5_val_eq d5_TPV5_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_A d5_TPH5_val_eq d5_TPH5_hi g,
      ← d15_pp_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_pp_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .O), g (sig15Pi_pp w) = vec16Eval d15_pp_TS_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10.hsep .O .N rfl))).disjoint
  rw [R15_het_pp_P_BOHV_eq.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTS : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tS5) = piSet5 tTS5 := piSet5_map_T5 tTS5_map_ok tTS5_card_eq
  rw [mTX0, mTS]
  rw [eval_lift15_prod_pp sum_T10_pp_P_O d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_N d5_TS5_val_eq d5_TS5_hi g,
      ← vec16Eval_add, d15_pp_TS_val_eq]

theorem sum_T15_pp_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .H), g (sig15Pi_pp w) = vec16Eval d15_pp_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10.hsep .H .N rfl))).disjoint
  rw [R15_het_pp_P_BOHV_eq.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  rw [mTX0, mTPV]
  rw [eval_lift15_prod_pp sum_T10_pp_P_H d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_N d5_TPV5_val_eq d5_TPV5_hi g,
      ← vec16Eval_add, d15_pp_TPH_val_eq]

theorem sum_T15_pp_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .V), g (sig15Pi_pp w) = vec16Eval d15_pp_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10.hsep .V .N rfl))).disjoint
  rw [R15_het_pp_P_BOHV_eq.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  rw [mTX0, mTPH]
  rw [eval_lift15_prod_pp sum_T10_pp_P_V d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_P_N d5_TPH5_val_eq d5_TPH5_hi g,
      ← vec16Eval_add, d15_pp_TPV_val_eq]

theorem sum_T15_pp_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .N), g (sig15Pi_pp w) = vec16Eval d15_pp_TX0_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl J10pp_out_sep_R10N.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_het_pp.P .N = prodSet (R10.P .N) (baseR5.P .N) ∪ prodSet J10pp_out (piSet5 tX15) := by
    rw [R15_het_pp_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
    have ⟨fN, _, _, fHo, _, fVo, _⟩ := inp10_pp_fields
    rw [fN, fHo, fVo, Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTX1 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX15) = piSet5 tTX15 := piSet5_map_T5 tTX15_map_ok tTX15_card_eq
  rw [mTX0, mTX1]
  rw [eval_lift15_prod_pp sum_T10_pp_P_N d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_J10_out d5_TX15_val_eq d5_TX15_hi g,
      ← vec16Eval_add, d15_pp_TX0_val_eq]

theorem sum_T15_pp_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .D), g (sig15Pi_pp w) = vec16Eval d15_pp_TXH_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .D) (A₂ := J10pp_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hD : R15_het_pp.P .D = prodSet (R10.P .D) (baseR5.P .N) ∪ prodSet J10pp_in (baseR5.P .A) := by
    rw [R15_het_pp_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
    have ⟨_, _, fD, _, _, _, fVi⟩ := inp10_pp_fields
    rw [fD, fVi]
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  rw [mTX0, mTXV]
  rw [eval_lift15_prod_pp sum_T10_pp_P_D d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_J10_in d5_TXV5_val_eq d5_TXV5_hi g,
      ← vec16Eval_add, d15_pp_TXH_val_eq]

theorem sum_T15_pp_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .A), g (sig15Pi_pp w) = vec16Eval d15_pp_TXV_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .A) (A₂ := J10pp_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hA : R15_het_pp.P .A = prodSet (R10.P .A) (baseR5.P .N) ∪ prodSet J10pp_in (baseR5.P .D) := by
    rw [R15_het_pp_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
    have ⟨_, fA, _, _, fHi, _, _⟩ := inp10_pp_fields
    rw [fA, fHi]
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  rw [mTX0, mTXH]
  rw [eval_lift15_prod_pp sum_T10_pp_P_A d5_TX05_val_eq d5_TX05_hi g,
      eval_lift15_prod_pp sum_T10_pp_J10_in d5_TXH5_val_eq d5_TXH5_hi g,
      ← vec16Eval_add, d15_pp_TXV_val_eq]

/-! ### Section 2: `R30L_pp`, `R30_pp`, `R45L_pp`, `R45pp`, and `J45pp` (`44533418777857086691200` + `77414498971306289031791`) -/

@[irreducible] def R30L_pp : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R15_AX R15_Ahet_pp.sigma

theorem R30L_pp_def : R30L_pp = s2aProd R15_AX R15_Ahet_pp.sigma := by unfold R30L_pp; rfl

theorem R30L_pp_w :
    R30L_pp.w .B = 2278775073866497 ∧ R30L_pp.w .N = 1446768903083453 ∧
    R30L_pp.w .A = 576488425905496 ∧ R30L_pp.w .D = 420235140891852 ∧
    R30L_pp.w .O = 176941111954464 ∧ R30L_pp.w .H = 176941111954464 ∧ R30L_pp.w .V = 176941111954464 := by
  have hw := w_s2aProd R15_AX R15_Ahet_pp.sigma
  have h1 := R15_AX_w
  have h2 := R15_Ahet_pp_sigma_w
  rw [h1.1, h1.2.1, h1.2.2.1, h1.2.2.2.1, h1.2.2.2.2.1, h1.2.2.2.2.2.1, h1.2.2.2.2.2.2,
      h2.1, h2.2.1, h2.2.2.1, h2.2.2.2.1, h2.2.2.2.2.1, h2.2.2.2.2.2.1, h2.2.2.2.2.2.2] at hw
  rw [R30L_pp_def]
  exact hw

theorem R30L_pp_N_eq :
    R30L_pp.P .N = prodSet (R15_AX.P .N) (R15_Ahet_pp.sigma.P .N) ∪
      prodSet (R15_AX.P .A ∪ R15_AX.P .D) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) := by
  rw [R30L_pp_def]; exact (R10_P_map_prodSet R15_AX R15_Ahet_pp.sigma).1

theorem R30L_pp_AD_eq :
    R30L_pp.P .A ∪ R30L_pp.P .D =
      prodSet (R15_AX.P .A ∪ R15_AX.P .D) (R15_Ahet_pp.sigma.P .N) ∪
      prodSet (R15_AX.P .N) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) := by
  rw [R30L_pp_def, (R10_P_map_prodSet R15_AX R15_Ahet_pp.sigma).2.1,
      (R10_P_map_prodSet R15_AX R15_Ahet_pp.sigma).2.2]
  rw [prodSet_union_left, prodSet_union_right]
  ext x; simp [Finset.mem_union]; tauto

open Classical in
noncomputable def sig30Pi_pp (w : Fin 30 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 30) (R30L_pp.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 30) (R30L_pp.P .A ∪ R30L_pp.P .D) w then 1 else 0)

theorem sig30Pi_pp_lt (w : Fin 30 → ZMod 7) : sig30Pi_pp w < 4 := by
  dsimp only [sig30Pi_pp]; split_ifs <;> omega

private theorem idx30Of4_bit_eq (a3 a2 a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a3] [Decidable a2] [Decidable a1] [Decidable a0]
    [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    J10ppData.idx30Of4
      ((((if a3 then 8 else 0) + (if a2 then 4 else 0) + (if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 2) &&& 3)
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 3) =
    (if (a3 ∧ b1) ∨ (a2 ∧ b0) then 2 else 0) + (if (a2 ∧ b1) ∨ (a3 ∧ b0) then 1 else 0) := by
  by_cases ha3 : a3 <;> by_cases ha2 : a2 <;> by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [J10ppData.idx30Of4, ha3, ha2, ha1, ha0, hb3, hb2, hb1, hb0]

theorem idx30Of4_eq_sig30Pi_pp (z x : Fin 15 → ZMod 7) :
    J10ppData.idx30Of4 ((sig15Pi_pp z >>> 2) &&& 3) (sig15Pi_pp x &&& 3) =
      sig30Pi_pp ((strongProdIsoAdd C7 15 15) (z, x)) := by
  classical
  have hn : inNbr (strongPowPi C7 30) (R30L_pp.P .N) ((strongProdIsoAdd C7 15 15) (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) x) := by
    rw [R30L_pp_N_eq, inNbr_union]
    change inNbr (strongPowPi C7 (15 + 15)) _ _ ∨ inNbr (strongPowPi C7 (15 + 15)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  have had : inNbr (strongPowPi C7 30) (R30L_pp.P .A ∪ R30L_pp.P .D)
        ((strongProdIsoAdd C7 15 15) (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) x) := by
    rw [R30L_pp_AD_eq, inNbr_union]
    change inNbr (strongPowPi C7 (15 + 15)) _ _ ∨ inNbr (strongPowPi C7 (15 + 15)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  dsimp only [sig30Pi_pp, sig15Pi_pp]
  rw [ite_congr (propext hn) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext had) (fun _ => rfl) (fun _ => rfl)]
  exact idx30Of4_bit_eq _ _ _ _ _ _ _ _

theorem idx30Of4_lt_pp (u v : ℕ) : J10ppData.idx30Of4 u v < 16 := by
  dsimp only [J10ppData.idx30Of4]
  let b1 := ((u >>> 1 &&& 1) &&& (v >>> 1 &&& 1)) ||| ((u &&& 1) &&& (v &&& 1))
  let b0 := ((u &&& 1) &&& (v >>> 1 &&& 1)) ||| ((u >>> 1 &&& 1) &&& (v &&& 1))
  have hb1 : b1 < 2 ^ 1 := Nat.or_lt_two_pow
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
  have hb0 : b0 < 2 ^ 2 := Nat.lt_trans (Nat.or_lt_two_pow
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))
    (Nat.and_lt_two_pow _ (n := 1) (Nat.and_lt_two_pow _ (n := 1) (by decide)))) (by decide)
  have h1s : (b1 <<< 1) < 2 ^ 2 := by rw [Nat.shiftLeft_eq]; norm_num at hb1 ⊢; omega
  have hlt := Nat.or_lt_two_pow h1s hb0
  norm_num at hlt
  dsimp only [b1, b0] at hlt
  omega

theorem eval_proj15U_pp (d : Vec16) (g : ℕ → ℕ) :
    vec16Eval (J10ppData.proj15U d) g = vec16Eval d fun s => g ((s >>> 2) &&& 3) := by
  have hfold : ∀ (l : List (Fin 16)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc s => acc.addAt ((s.val >>> 2) &&& 3) (d.get s.val)) acc) g =
        vec16Eval acc g + (l.map fun s => d.get s.val * g ((s.val >>> 2) &&& 3)).sum := by
    intro l
    induction l with
    | nil => intro acc; simp
    | cons s rest ih =>
      intro acc
      rw [List.foldl_cons, ih]
      have hlt : ((s.val >>> 2) &&& 3) < 16 := by
        have : ((s.val >>> 2) &&& 3) < 2 ^ 2 := Nat.and_lt_two_pow _ (n := 2) (by decide)
        omega
      rw [vec16Eval_addAt acc ⟨(s.val >>> 2) &&& 3, hlt⟩ (d.get s.val) g]
      simp [List.map_cons, List.sum_cons, Nat.add_assoc]
  rw [J10ppData.proj15U, hfold, vec16Eval_zero, zero_add,
      list_sum_finRange_eq_sum_range (fun s => d.get s * g ((s >>> 2) &&& 3)), vec16Eval_eq_sum]

theorem eval_proj15V_pp (d : Vec16) (g : ℕ → ℕ) :
    vec16Eval (J10ppData.proj15V d) g = vec16Eval d fun s => g (s &&& 3) := by
  have hfold : ∀ (l : List (Fin 16)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc s => acc.addAt (s.val &&& 3) (d.get s.val)) acc) g =
        vec16Eval acc g + (l.map fun s => d.get s.val * g (s.val &&& 3)).sum := by
    intro l
    induction l with
    | nil => intro acc; simp
    | cons s rest ih =>
      intro acc
      rw [List.foldl_cons, ih]
      have hlt : (s.val &&& 3) < 16 := by
        have : (s.val &&& 3) < 2 ^ 2 := Nat.and_lt_two_pow _ (n := 2) (by decide)
        omega
      rw [vec16Eval_addAt acc ⟨s.val &&& 3, hlt⟩ (d.get s.val) g]
      simp [List.map_cons, List.sum_cons, Nat.add_assoc]
  rw [J10ppData.proj15V, hfold, vec16Eval_zero, zero_add,
      list_sum_finRange_eq_sum_range (fun s => d.get s * g (s &&& 3)), vec16Eval_eq_sum]

private theorem proj15U_hi_zero_pp (d : Vec16) :
    ∀ k : ℕ, 4 ≤ k → k < 16 → (J10ppData.proj15U d).get k = 0 := by
  intro k hk4 hk16
  have h1 : vec16Eval (J10ppData.proj15U d) (fun i => if i = k then 1 else 0) = (J10ppData.proj15U d).get k := by
    rw [vec16Eval_eq_sum]; simp [Finset.mem_range.mpr hk16]
  rw [← h1, eval_proj15U_pp, vec16Eval_eq_sum]
  refine Finset.sum_eq_zero fun s _ => ?_
  have hs4 : ((s >>> 2) &&& 3) < 4 := by
    have : ((s >>> 2) &&& 3) < 2 ^ 2 := Nat.and_lt_two_pow _ (n := 2) (by decide)
    omega
  simp [Nat.ne_of_lt (lt_of_lt_of_le hs4 hk4)]

private theorem proj15V_hi_zero_pp (d : Vec16) :
    ∀ k : ℕ, 4 ≤ k → k < 16 → (J10ppData.proj15V d).get k = 0 := by
  intro k hk4 hk16
  have h1 : vec16Eval (J10ppData.proj15V d) (fun i => if i = k then 1 else 0) = (J10ppData.proj15V d).get k := by
    rw [vec16Eval_eq_sum]; simp [Finset.mem_range.mpr hk16]
  rw [← h1, eval_proj15V_pp, vec16Eval_eq_sum]
  refine Finset.sum_eq_zero fun s _ => ?_
  have hs4 : (s &&& 3) < 4 := by
    have : (s &&& 3) < 2 ^ 2 := Nat.and_lt_two_pow _ (n := 2) (by decide)
    omega
  simp [Nat.ne_of_lt (lt_of_lt_of_le hs4 hk4)]

private theorem vec16Eval_eq_sum_range4 (x : Vec16)
    (hhi : ∀ k : ℕ, 4 ≤ k → k < 16 → x.get k = 0) (f : ℕ → ℕ) :
    (∑ i ∈ Finset.range 4, x.get i * f i) = vec16Eval x f := by
  rw [vec16Eval_eq_sum]
  have hsplit : Finset.range 16 = Finset.range 4 ∪ Finset.Ico 4 16 := by decide
  have hdisj : Disjoint (Finset.range 4) (Finset.Ico 4 16) := by decide
  rw [hsplit, Finset.sum_union hdisj]
  have hzero : ∑ i ∈ Finset.Ico 4 16, x.get i * f i = 0 :=
    Finset.sum_eq_zero fun k hk => by rw [Finset.mem_Ico] at hk; rw [hhi k hk.1 hk.2, zero_mul]
  rw [hzero, add_zero]

theorem eval_conv4_pp (dL dR : Vec16) (g : ℕ → ℕ) :
    vec16Eval (J10ppData.conv4 dL dR) g =
      vec16Eval dL fun sL => vec16Eval dR fun sR => g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) (sR &&& 3)) := by
  set L4 := J10ppData.proj15U dL
  set R4 := J10ppData.proj15V dR
  have hinner : ∀ (u : Fin 4) (l : List (Fin 4)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc2 v => acc2.addAt (J10ppData.idx30Of4 u.val v.val) (L4.get u.val * R4.get v.val)) acc) g =
        vec16Eval acc g + (l.map fun v => L4.get u.val * R4.get v.val * g (J10ppData.idx30Of4 u.val v.val)).sum := by
    intro u l
    induction l with
    | nil => intro acc; simp
    | cons v rest ih =>
      intro acc
      rw [List.foldl_cons, ih, vec16Eval_addAt acc ⟨J10ppData.idx30Of4 u.val v.val, idx30Of4_lt_pp _ _⟩ _ g]
      simp [List.map_cons, List.sum_cons, Nat.add_assoc]
  have houter : ∀ (l : List (Fin 4)) (acc : Vec16),
      vec16Eval (l.foldl (fun acc u => (List.finRange 4).foldl
          (fun acc2 v => acc2.addAt (J10ppData.idx30Of4 u.val v.val) (L4.get u.val * R4.get v.val)) acc) acc) g =
        vec16Eval acc g + (l.map fun u =>
          ((List.finRange 4).map fun v => L4.get u.val * R4.get v.val * g (J10ppData.idx30Of4 u.val v.val)).sum).sum := by
    intro l
    induction l with
    | nil => intro acc; simp
    | cons u rest ih =>
      intro acc
      rw [List.foldl_cons, ih, hinner]
      simp [List.map_cons, List.sum_cons, Nat.add_assoc]
  rw [J10ppData.conv4, houter, vec16Eval_zero, zero_add]
  have hR4 : ∀ u : ℕ, ((List.finRange 4).map fun v => L4.get u * R4.get v.val * g (J10ppData.idx30Of4 u v.val)).sum =
      L4.get u * vec16Eval R4 (fun v => g (J10ppData.idx30Of4 u v)) := by
    intro u
    rw [list_sum_finRange_eq_sum_range (fun v => L4.get u * R4.get v * g (J10ppData.idx30Of4 u v)),
        ← vec16Eval_eq_sum_range4 R4 (proj15V_hi_zero_pp dR) (fun v => g (J10ppData.idx30Of4 u v)), Finset.mul_sum]
    refine Finset.sum_congr rfl fun v _ => by ring
  rw [list_sum_finRange_eq_sum_range (fun u =>
        ((List.finRange 4).map fun v => L4.get u * R4.get v.val * g (J10ppData.idx30Of4 u v.val)).sum)]
  simp_rw [hR4]
  rw [vec16Eval_eq_sum_range4 L4 (proj15U_hi_zero_pp dL) (fun u => vec16Eval R4 fun v => g (J10ppData.idx30Of4 u v)),
      eval_proj15U_pp]
  refine congrArg (vec16Eval dL) ?_
  ext sL
  rw [eval_proj15V_pp]

theorem eval_conv4_prod_pp {A B : Finset (Fin 15 → ZMod 7)} {dA dB : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig15Pi_pp z) = vec16Eval dA h)
    (hB : ∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig15Pi_pp x) = vec16Eval dB h)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A B, g (sig30Pi_pp w) = vec16Eval (J10ppData.conv4 dA dB) g := by
  rw [eval_conv4_pp, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ B, g (sig30Pi_pp ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
      vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_pp z >>> 2) &&& 3) (sR &&& 3)) := by
    intro z
    have hs : ∀ x, g (sig30Pi_pp ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
        g (J10ppData.idx30Of4 ((sig15Pi_pp z >>> 2) &&& 3) (sig15Pi_pp x &&& 3)) :=
      fun x => congrArg g (idx30Of4_eq_sig30Pi_pp z x).symm
    simp_rw [hs]
    exact hB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_pp z >>> 2) &&& 3) (sR &&& 3))
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact hA fun sL => vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) (sR &&& 3))

@[irreducible] def R30_pp : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R15_het_pp R15_het_pp

theorem R30_pp_def : R30_pp = s2aProd R15_het_pp R15_het_pp := by unfold R30_pp; rfl

theorem R30_pp_w :
    R30_pp.w .B = 2279024493546241 ∧ R30_pp.w .N = 1444806524461789 ∧
    R30_pp.w .A = 499444211264130 ∧ R30_pp.w .D = 499444211264130 ∧
    R30_pp.w .O = 176701951181856 ∧ R30_pp.w .H = 176701951181856 ∧ R30_pp.w .V = 176701951181856 := by
  have hw := w_s2aProd R15_het_pp R15_het_pp
  have h15 := R15_het_pp_w
  rw [h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R30_pp_def]
  exact hw

private theorem R30_pp_P_BOHV_eq :
    R30_pp.P .B = prodSet (R15_het_pp.P .B) (R15_het_pp.P .B) ∪ prodSet (R15_het_pp.P .H) (R15_het_pp.P .D) ∪
        prodSet (R15_het_pp.P .V) (R15_het_pp.P .A) ∪ prodSet (R15_het_pp.P .D) (R15_het_pp.P .V) ∪
        prodSet (R15_het_pp.P .A) (R15_het_pp.P .H) ∧
    R30_pp.P .O = prodSet (R15_het_pp.P .O) (R15_het_pp.P .N) ∪ prodSet (R15_het_pp.P .N) (R15_het_pp.P .O) ∧
    R30_pp.P .H = prodSet (R15_het_pp.P .H) (R15_het_pp.P .N) ∪ prodSet (R15_het_pp.P .N) (R15_het_pp.P .V) ∧
    R30_pp.P .V = prodSet (R15_het_pp.P .V) (R15_het_pp.P .N) ∪ prodSet (R15_het_pp.P .N) (R15_het_pp.P .H) := by
  rw [R30_pp_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T30_pp_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .B), g (sig30Pi_pp w) = vec16Eval d30_pp_TB_val g := by
  have s15 := R15_het_pp.hsep
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .B) (B₂ := R15_het_pp.P .D) (Or.inl (s15 .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := R15_het_pp.P .B) (B₂ := R15_het_pp.P .A) (Or.inl (s15 .B .V rfl)))
    (prodSet_sep (A₁ := R15_het_pp.P .H) (A₂ := R15_het_pp.P .V) (Or.inr (s15 .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_het_pp.P .B) (A₂ := R15_het_pp.P .D) (Or.inr (s15 .B .V rfl)))
    (prodSet_sep (A₁ := R15_het_pp.P .H) (A₂ := R15_het_pp.P .D) (Or.inr (s15 .D .V rfl))))
    (prodSet_sep (B₁ := R15_het_pp.P .A) (B₂ := R15_het_pp.P .V) (Or.inl (s15 .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_het_pp.P .B) (A₂ := R15_het_pp.P .A) (Or.inr (s15 .B .H rfl)))
    (prodSet_sep (B₁ := R15_het_pp.P .D) (B₂ := R15_het_pp.P .H) (Or.inl (s15 .H .A rfl))))
    (prodSet_sep (A₁ := R15_het_pp.P .V) (A₂ := R15_het_pp.P .A) (Or.inr (s15 .A .H rfl))))
    (prodSet_sep (B₁ := R15_het_pp.P .V) (B₂ := R15_het_pp.P .H) (Or.inl (s15 .D .A rfl)))).disjoint
  rw [R30_pp_P_BOHV_eq.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  change _ = vec16Eval d30_pp_TB_val g
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  rw [eval_conv4_prod_pp sum_T15_pp_P_B sum_T15_pp_P_B g,
      eval_conv4_prod_pp sum_T15_pp_P_H sum_T15_pp_P_D g,
      eval_conv4_prod_pp sum_T15_pp_P_V sum_T15_pp_P_A g,
      eval_conv4_prod_pp sum_T15_pp_P_D sum_T15_pp_P_V g,
      eval_conv4_prod_pp sum_T15_pp_P_A sum_T15_pp_P_H g,
      ← d30_pp_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T30_pp_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .O), g (sig30Pi_pp w) = vec16Eval d30_pp_TS_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .O) (Or.inl (R15_het_pp.hsep .O .N rfl))).disjoint
  rw [R30_pp_P_BOHV_eq.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_pp sum_T15_pp_P_O sum_T15_pp_P_N g,
      eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_O g,
      ← vec16Eval_add, d30_pp_TS_val_eq]

theorem sum_T30_pp_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .H), g (sig30Pi_pp w) = vec16Eval d30_pp_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .V) (Or.inl (R15_het_pp.hsep .H .N rfl))).disjoint
  rw [R30_pp_P_BOHV_eq.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_pp sum_T15_pp_P_H sum_T15_pp_P_N g,
      eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_V g,
      ← vec16Eval_add, d30_pp_TPH_val_eq]

theorem sum_T30_pp_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .V), g (sig30Pi_pp w) = vec16Eval d30_pp_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .H) (Or.inl (R15_het_pp.hsep .V .N rfl))).disjoint
  rw [R30_pp_P_BOHV_eq.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_pp sum_T15_pp_P_V sum_T15_pp_P_N g,
      eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_H g,
      ← vec16Eval_add, d30_pp_TPV_val_eq]

theorem sum_T30_pp_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .D), g (sig30Pi_pp w) = vec16Eval d30_pp_TXH_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .A) (Or.inl (R15_het_pp.hsep .D .N rfl))).disjoint
  have hD : R30_pp.P .D = prodSet (R15_het_pp.P .D) (R15_het_pp.P .N) ∪ prodSet (R15_het_pp.P .N) (R15_het_pp.P .A) := by
    rw [R30_pp_def]; exact (R10_P_map_prodSet R15_het_pp R15_het_pp).2.2
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_pp sum_T15_pp_P_D sum_T15_pp_P_N g,
      eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_A g,
      ← vec16Eval_add, d30_pp_TXH_val_eq]

theorem sum_T30_pp_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .A), g (sig30Pi_pp w) = vec16Eval d30_pp_TXV_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .D) (Or.inl (R15_het_pp.hsep .A .N rfl))).disjoint
  have hA : R30_pp.P .A = prodSet (R15_het_pp.P .A) (R15_het_pp.P .N) ∪ prodSet (R15_het_pp.P .N) (R15_het_pp.P .D) := by
    rw [R30_pp_def]; exact (R10_P_map_prodSet R15_het_pp R15_het_pp).2.1
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_pp sum_T15_pp_P_A sum_T15_pp_P_N g,
      eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_D g,
      ← vec16Eval_add, d30_pp_TXV_val_eq]

theorem sum_T30_pp_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_pp.P .N), g (sig30Pi_pp w) = vec16Eval d30_pp_TX0_val g := by
  have hAD_sep_N : Sep (strongPowPi C7 15) (R15_het_pp.P .A ∪ R15_het_pp.P .D) (R15_het_pp.P .N) :=
    Sep.union_left (R15_het_pp.hsep .A .N rfl) (R15_het_pp.hsep .D .N rfl)
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .A ∪ R15_het_pp.P .D) (Or.inl hAD_sep_N.symm)).disjoint
  have hN : R30_pp.P .N = prodSet (R15_het_pp.P .N) (R15_het_pp.P .N) ∪
      prodSet (R15_het_pp.P .A ∪ R15_het_pp.P .D) (R15_het_pp.P .A ∪ R15_het_pp.P .D) := by
    rw [R30_pp_def]; exact (R10_P_map_prodSet R15_het_pp R15_het_pp).1
  have hsum_AD : ∀ h : ℕ → ℕ,
      ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_pp.P .A ∪ R15_het_pp.P .D), h (sig15Pi_pp w) =
        vec16Eval (d15_pp_TXH_val.add d15_pp_TXV_val) h := by
    intro h
    rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R15_het_pp.hsep .A .D rfl).disjoint),
        sum_T15_pp_P_A, sum_T15_pp_P_D, vec16Eval_add, Nat.add_comm]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  rw [eval_conv4_prod_pp sum_T15_pp_P_N sum_T15_pp_P_N g,
      eval_conv4_prod_pp hsum_AD hsum_AD g, ← vec16Eval_add, d30_pp_TX0_val_eq]

theorem countAvoid45_eq_pp (d30L d15R : Vec16) :
    J10ppData.countAvoid45 d30L d15R =
      vec16Eval d30L fun u =>
        if u < 4 then
          vec16Eval d15R fun sR =>
            if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) ||| u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
        else 0 := by
  set R4 := J10ppData.proj15V d15R
  have hinner : ∀ (u : Fin 4) (l : List (Fin 4)) (acc : ℕ),
      (l.foldl (fun acc2 v =>
        let u0 := (u.val >>> 1) &&& 1; let u1 := u.val &&& 1
        let v0 := (v.val >>> 1) &&& 1; let v1 := v.val &&& 1
        if ((u0 &&& v0) ||| (u1 &&& v1)) == 0 then acc2 + d30L.get u.val * R4.get v.val else acc2) acc) =
        acc + d30L.get u.val * (l.map fun v =>
          if (((u.val >>> 1 &&& 1 &&& (v.val >>> 1 &&& 1)) ||| (u.val &&& 1 &&& (v.val &&& 1))) == 0) = true
          then R4.get v.val else 0).sum := by
    intro u l
    induction l with
    | nil => intro acc; simp
    | cons v rest ih =>
      intro acc
      rw [List.foldl_cons, ih]
      dsimp only [List.map_cons, List.sum_cons]
      split_ifs <;> ring
  have houter : ∀ (l : List (Fin 4)) (acc : ℕ),
      (l.foldl (fun acc u => (List.finRange 4).foldl (fun acc2 v =>
        let u0 := (u.val >>> 1) &&& 1; let u1 := u.val &&& 1
        let v0 := (v.val >>> 1) &&& 1; let v1 := v.val &&& 1
        if ((u0 &&& v0) ||| (u1 &&& v1)) == 0 then acc2 + d30L.get u.val * R4.get v.val else acc2) acc) acc) =
        acc + (l.map fun u => d30L.get u.val * ((List.finRange 4).map fun v =>
          if (((u.val >>> 1 &&& 1 &&& (v.val >>> 1 &&& 1)) ||| (u.val &&& 1 &&& (v.val &&& 1))) == 0) = true
          then R4.get v.val else 0).sum).sum := by
    intro l
    induction l with
    | nil => intro acc; simp
    | cons u rest ih =>
      intro acc
      rw [List.foldl_cons, ih, hinner]
      simp [List.map_cons, List.sum_cons, Nat.add_assoc]
  rw [J10ppData.countAvoid45, houter, zero_add]
  have hmask : ∀ s : ℕ, (s &&& 3) >>> 1 &&& 1 = s >>> 1 &&& 1 ∧ (s &&& 3) &&& 1 = s &&& 1 := by
    intro s
    have h30 : (3 : ℕ).testBit 0 = true := by decide
    have h31 : (3 : ℕ).testBit 1 = true := by decide
    constructor <;> apply Nat.eq_of_testBit_eq <;> intro k <;>
      simp only [Nat.testBit_and, Nat.testBit_shiftRight, nat_testBit_one] <;>
      cases k with
      | zero => simp [h30, h31]
      | succ k' => simp
  have hR4 : ∀ u : ℕ, ((List.finRange 4).map fun v =>
      if (((u >>> 1 &&& 1 &&& (v.val >>> 1 &&& 1)) ||| (u &&& 1 &&& (v.val &&& 1))) == 0) = true
      then R4.get v.val else 0).sum =
      vec16Eval d15R fun sR =>
        if (((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1)) ||| (u &&& 1 &&& (sR &&& 1))) == 0) = true then 1 else 0 := by
    intro u
    have hrhs : vec16Eval d15R (fun sR =>
        if (((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1)) ||| (u &&& 1 &&& (sR &&& 1))) == 0) = true then 1 else 0) =
        vec16Eval R4 (fun v =>
          if (((u >>> 1 &&& 1 &&& (v >>> 1 &&& 1)) ||| (u &&& 1 &&& (v &&& 1))) == 0) = true then 1 else 0) := by
      rw [eval_proj15V_pp]
      refine congrArg (vec16Eval d15R) (funext fun sR => ?_)
      simp_rw [(hmask sR).1, (hmask sR).2]
    rw [hrhs, list_sum_finRange_eq_sum_range (fun v =>
          if (((u >>> 1 &&& 1 &&& (v >>> 1 &&& 1)) ||| (u &&& 1 &&& (v &&& 1))) == 0) = true then R4.get v else 0),
        ← vec16Eval_eq_sum_range4 R4 (proj15V_hi_zero_pp d15R)
          (fun v => if (((u >>> 1 &&& 1 &&& (v >>> 1 &&& 1)) ||| (u &&& 1 &&& (v &&& 1))) == 0) = true then 1 else 0)]
    refine Finset.sum_congr rfl fun v _ => ?_
    split_ifs <;> simp
  simp_rw [hR4]
  rw [list_sum_finRange_eq_sum_range (fun u => d30L.get u * vec16Eval d15R fun sR =>
        if (((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1)) ||| (u &&& 1 &&& (sR &&& 1))) == 0) = true then 1 else 0),
      vec16Eval_eq_sum]
  have hsplit : Finset.range 16 = Finset.range 4 ∪ Finset.Ico 4 16 := by decide
  have hdisj : Disjoint (Finset.range 4) (Finset.Ico 4 16) := by decide
  rw [hsplit, Finset.sum_union hdisj]
  have hzero : ∑ u ∈ Finset.Ico 4 16, d30L.get u *
      (if u < 4 then vec16Eval d15R fun sR =>
        if (((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1)) ||| (u &&& 1 &&& (sR &&& 1))) == 0) = true then 1 else 0 else 0) = 0 :=
    Finset.sum_eq_zero fun u hu => by rw [Finset.mem_Ico] at hu; simp [not_lt.mpr hu.1]
  rw [hzero, add_zero]
  refine Finset.sum_congr rfl fun u hu => ?_
  rw [Finset.mem_range] at hu
  rw [if_pos hu]

private theorem avoid45_bit_eq (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    (((((if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 1 &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 1 &&& 1) |||
      (((if a1 then 2 else 0) + (if a0 then 1 else 0)) &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 1)) == 0) = true ↔
      ¬((a1 ∧ b1) ∨ (a0 ∧ b0)) := by
  by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [ha1, ha0, hb3, hb2, hb1, hb0]

@[irreducible] def R45L_pp : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30L_pp R15_Ahet_pp.sigma

theorem R45L_pp_def : R45L_pp = s2aProd R30L_pp R15_Ahet_pp.sigma := by unfold R45L_pp; rfl

theorem R45L_pp_N_eq :
    R45L_pp.P .N = prodSet (R30L_pp.P .N) (R15_Ahet_pp.sigma.P .N) ∪
      prodSet (R30L_pp.P .A ∪ R30L_pp.P .D) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) := by
  rw [R45L_pp_def]; exact (R10_P_map_prodSet R30L_pp R15_Ahet_pp.sigma).1

theorem R45L_pp_w :
    R45L_pp.w .B = 112077037888678605433895 ∧ R45L_pp.w .N = 65158787861628362733026 ∧
    R45L_pp.w .A = 32187352499108081780050 ∧ R45L_pp.w .D = 23441867130942937701051 ∧
    R45L_pp.w .O = 9870259844607552716232 ∧ R45L_pp.w .H = 9870259844607552716232 ∧
    R45L_pp.w .V = 9870259844607552716232 := by
  have hw := w_s2aProd R30L_pp R15_Ahet_pp.sigma
  have h30 := R30L_pp_w
  have h15 := R15_Ahet_pp_sigma_w
  rw [h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R45L_pp_def]
  exact hw

@[irreducible] def R45pp : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30_pp R15_het_pp

theorem R45pp_def : R45pp = s2aProd R30_pp R15_het_pp := by unfold R45pp; rfl

theorem R45pp_w :
    R45pp.w .B = 112096025294048612286119 ∧ R45pp.w .N = 65108669657512949402662 ∧
    R45pp.w .A = 27303739059733499920575 ∧ R45pp.w .D = 28388579262658256500170 ∧
    R45pp.w .O = 9851892455114763436872 ∧ R45pp.w .H = 9851892455114763436872 ∧
    R45pp.w .V = 9851892455114763436872 := by
  have hw := w_s2aProd R30_pp R15_het_pp
  have h30 := R30_pp_w
  have h15 := R15_het_pp_w
  rw [h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R45pp_def]
  exact hw

private theorem R45pp_P_BO_eq :
    R45pp.P .B = prodSet (R30_pp.P .B) (R15_het_pp.P .B) ∪ prodSet (R30_pp.P .H) (R15_het_pp.P .D) ∪
        prodSet (R30_pp.P .V) (R15_het_pp.P .A) ∪ prodSet (R30_pp.P .D) (R15_het_pp.P .V) ∪
        prodSet (R30_pp.P .A) (R15_het_pp.P .H) ∧
    R45pp.P .O = prodSet (R30_pp.P .O) (R15_het_pp.P .N) ∪ prodSet (R30_pp.P .N) (R15_het_pp.P .O) := by
  rw [R45pp_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet]
  exact ⟨trivial, trivial⟩

@[irreducible] def J45pp : Finset (Fin 45 → ZMod 7) :=
  (R45pp.P .B ∪ R45pp.P .O).map T45_pp_iso.toEquiv.toEmbedding

theorem J45pp_def : J45pp = (R45pp.P .B ∪ R45pp.P .O).map T45_pp_iso.toEquiv.toEmbedding := by
  unfold J45pp; rfl

theorem J45pp_indep : (strongPowPi C7 45).IsIndepSet (J45pp : Set (Fin 45 → ZMod 7)) := by
  rw [J45pp_def]
  exact isIndepSet_map_iso T45_pp_iso
    (isIndepSet_union_of_sep (R45pp.hindep .B) (R45pp.hindep .O) (R45pp.hsep .B .O rfl))

theorem J45pp_card : J45pp.card = 121947917749163375722991 := by
  rw [J45pp_def, Finset.card_map, Finset.card_union_of_disjoint (R45pp.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R45pp_w.1, R45pp_w.2.2.2.2.1]

open Classical in
noncomputable def J45pp_out : Finset (Fin 45 → ZMod 7) :=
  J45pp.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_pp.P .N) w

open Classical in
@[irreducible] noncomputable def J45pp_in : Finset (Fin 45 → ZMod 7) :=
  J45pp \ J45pp_out

open Classical in
theorem J45pp_out_indep : (strongPowPi C7 45).IsIndepSet (J45pp_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45pp_indep (Finset.filter_subset _ _)

open Classical in
theorem J45pp_in_indep : (strongPowPi C7 45).IsIndepSet (J45pp_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45pp_in
  exact isIndepSet_subset J45pp_indep Finset.sdiff_subset

open Classical in
theorem J45pp_out_sep_in : Sep (strongPowPi C7 45) J45pp_out J45pp_in := by
  unfold J45pp_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45pp_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45pp_out_sep_R45LN : Sep (strongPowPi C7 45) J45pp_out (R45L_pp.P .N) := by
  rw [sep_iff_not_inNbr]
  intro w hw
  exact (Finset.mem_filter.mp hw).2

theorem J45pp_out_card : J45pp_out.card = 44533418777857086691200 := by
  classical
  rw [J45pp_out, Finset.card_filter, J45pp_def, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (R45pp.hsep .B .O rfl).disjoint)]
  have sL := R30_pp.hsep; have sR := R15_het_pp.hsep
  have h12 := (prodSet_sep (B₁ := R15_het_pp.P .B) (B₂ := R15_het_pp.P .D) (Or.inl (sL .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := R15_het_pp.P .B) (B₂ := R15_het_pp.P .A) (Or.inl (sL .B .V rfl)))
    (prodSet_sep (A₁ := R30_pp.P .H) (A₂ := R30_pp.P .V) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R30_pp.P .B) (A₂ := R30_pp.P .D) (Or.inr (sR .B .V rfl)))
    (prodSet_sep (A₁ := R30_pp.P .H) (A₂ := R30_pp.P .D) (Or.inr (sR .D .V rfl))))
    (prodSet_sep (B₁ := R15_het_pp.P .A) (B₂ := R15_het_pp.P .V) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R30_pp.P .B) (A₂ := R30_pp.P .A) (Or.inr (sR .B .H rfl)))
    (prodSet_sep (B₁ := R15_het_pp.P .D) (B₂ := R15_het_pp.P .H) (Or.inl (sL .H .A rfl))))
    (prodSet_sep (A₁ := R30_pp.P .V) (A₂ := R30_pp.P .A) (Or.inr (sR .A .H rfl))))
    (prodSet_sep (B₁ := R15_het_pp.P .V) (B₂ := R15_het_pp.P .H) (Or.inl (sL .D .A rfl)))).disjoint
  have hO12 := (prodSet_sep (B₁ := R15_het_pp.P .N) (B₂ := R15_het_pp.P .O) (Or.inl (sL .O .N rfl))).disjoint
  rw [R45pp_P_BO_eq.1, R45pp_P_BO_eq.2]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr hO12)]
  have pmap : ∀ (A : Finset (Fin 30 → ZMod 7)) (B : Finset (Fin 15 → ZMod 7)),
      Finset.map T45_pp_iso.toEquiv.toEmbedding (prodSet A B) =
        prodSet (Finset.map T30_pi_iso.toRelEmbedding.toEmbedding A)
                (Finset.map T15_pi_iso.toRelEmbedding.toEmbedding B) :=
    fun A B => prodSet_map_iso T30_pi_iso T15_pi_iso A B
  simp_rw [pmap]
  have hprod_sum : ∀ {A : Finset (Fin 30 → ZMod 7)} {B : Finset (Fin 15 → ZMod 7)}
      {dA dB : Vec16},
      (∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig30Pi_pp z) = vec16Eval dA h) →
      (∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig15Pi_pp x) = vec16Eval dB h) →
      ∑ w ∈ prodSet A B, (if ¬inNbr (strongPowPi C7 45) (R45L_pp.P .N) w then 1 else 0) =
        J10ppData.countAvoid45 dA dB := by
    intro A B dA dB hA hB
    rw [prodSet_def, Finset.sum_map, Finset.sum_product, countAvoid45_eq_pp]
    simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
    have hbit : ∀ (z : Fin 30 → ZMod 7) (x : Fin 15 → ZMod 7),
        (if ¬inNbr (strongPowPi C7 45) (R45L_pp.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) then 1 else 0) =
        if ((sig30Pi_pp z >>> 1 &&& 1 &&& (sig15Pi_pp x >>> 1 &&& 1) |||
             sig30Pi_pp z &&& 1 &&& (sig15Pi_pp x &&& 1)) == 0) = true then 1 else 0 := by
      intro z x
      have hn : inNbr (strongPowPi C7 45) (R45L_pp.P .N) ((strongProdIsoAdd C7 30 15) (z, x)) ↔
          (inNbr (strongPowPi C7 30) (R30L_pp.P .N) z ∧
           inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .N) x) ∨
          (inNbr (strongPowPi C7 30) (R30L_pp.P .A ∪ R30L_pp.P .D) z ∧
           inNbr (strongPowPi C7 15) (R15_Ahet_pp.sigma.P .A ∪ R15_Ahet_pp.sigma.P .D) x) := by
        rw [R45L_pp_N_eq, inNbr_union, inNbr_prodSet (dL := 30) (dR := 15), inNbr_prodSet (dL := 30) (dR := 15)]
      rw [ite_congr (propext (not_congr hn)) (fun _ => rfl) (fun _ => rfl)]
      symm
      exact ite_congr (propext (avoid45_bit_eq _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
    simp_rw [hbit]
    have hinner : ∀ z, ∑ x ∈ B, (if ((sig30Pi_pp z >>> 1 &&& 1 &&& (sig15Pi_pp x >>> 1 &&& 1) |||
        sig30Pi_pp z &&& 1 &&& (sig15Pi_pp x &&& 1)) == 0) = true then 1 else 0) =
        if sig30Pi_pp z < 4 then vec16Eval dB (fun sR =>
          if ((sig30Pi_pp z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
               sig30Pi_pp z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0 := by
      intro z
      rw [if_pos (sig30Pi_pp_lt z)]
      exact hB fun sR =>
        if ((sig30Pi_pp z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             sig30Pi_pp z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
    rw [Finset.sum_congr rfl fun z _ => hinner z]
    exact hA fun u =>
      if u < 4 then vec16Eval dB (fun sR =>
        if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0
  have h15B := sum_T15_pp_P_B; have h15O := sum_T15_pp_P_O; have h15H := sum_T15_pp_P_H
  have h15V := sum_T15_pp_P_V; have h15N := sum_T15_pp_P_N; have h15D := sum_T15_pp_P_D; have h15A := sum_T15_pp_P_A
  have h30B := sum_T30_pp_P_B; have h30O := sum_T30_pp_P_O; have h30H := sum_T30_pp_P_H
  have h30V := sum_T30_pp_P_V; have h30N := sum_T30_pp_P_N; have h30D := sum_T30_pp_P_D; have h30A := sum_T30_pp_P_A
  rw [hprod_sum h30B h15B, hprod_sum h30H h15D, hprod_sum h30V h15A, hprod_sum h30D h15V, hprod_sum h30A h15H,
      hprod_sum h30O h15N, hprod_sum h30N h15O]
  rw [c5_pp_0_val_eq, c5_pp_2_val_eq, c5_pp_3_val_eq, c5_pp_5_val_eq, c5_pp_6_val_eq, c5_pp_1_val_eq, c5_pp_4_val_eq]
  rw [← c5_pp_exact_val_eq]
  ac_rfl

theorem J45pp_in_card : J45pp_in.card = 77414498971306289031791 := by
  classical
  unfold J45pp_in
  rw [Finset.card_sdiff_of_subset (by rw [J45pp_out]; exact Finset.filter_subset _ _), J45pp_card, J45pp_out_card]

/-! ### Section 3: `J15_pp`, `J30_pp`, `R15_JJ`, `J10pp_in_notX1`, `X15`, and `X15_out_sub` (`14,046,705`) -/

@[irreducible] def J15_pp : Finset (Fin 15 → ZMod 7) :=
  (R15_het_pp.P .B ∪ R15_het_pp.P .O).map T15_pi_iso.toEquiv.toEmbedding

theorem J15_pp_indep : (strongPowPi C7 15).IsIndepSet (J15_pp : Set (Fin 15 → ZMod 7)) := by
  unfold J15_pp
  exact isIndepSet_map_iso T15_pi_iso
    (isIndepSet_union_of_sep (R15_het_pp.hindep .B) (R15_het_pp.hindep .O) (R15_het_pp.hsep .B .O rfl))

theorem J15_pp_card : J15_pp.card = 49495055 := by
  unfold J15_pp
  rw [Finset.card_map, Finset.card_union_of_disjoint (R15_het_pp.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R15_het_pp_w.1, R15_het_pp_w.2.2.2.2.1]

open Classical in
noncomputable def J15_pp_out : Finset (Fin 15 → ZMod 7) :=
  J15_pp.filter fun w => ¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w

open Classical in
@[irreducible] noncomputable def J15_pp_in : Finset (Fin 15 → ZMod 7) :=
  J15_pp \ J15_pp_out

open Classical in
theorem J15_pp_out_indep : (strongPowPi C7 15).IsIndepSet (J15_pp_out : Set (Fin 15 → ZMod 7)) :=
  isIndepSet_subset J15_pp_indep (Finset.filter_subset _ _)

open Classical in
theorem J15_pp_in_indep : (strongPowPi C7 15).IsIndepSet (J15_pp_in : Set (Fin 15 → ZMod 7)) := by
  unfold J15_pp_in
  exact isIndepSet_subset J15_pp_indep Finset.sdiff_subset

open Classical in
theorem J15_pp_out_sep_in : Sep (strongPowPi C7 15) J15_pp_out J15_pp_in := by
  unfold J15_pp_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J15_pp_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J15_pp_out_sep_R15N : Sep (strongPowPi C7 15) J15_pp_out (R15_AX.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

theorem J15_pp_out_card : J15_pp_out.card = 12839823 := by
  classical
  rw [J15_pp_out, Finset.card_filter]
  unfold J15_pp
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R15_het_pp.hsep .B .O rfl).disjoint)]
  have hlt : ∀ w : Fin 15 → ZMod 7,
      (¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w) ↔ sig15Pi_pp w < 8 := by
    intro w
    dsimp only [sig15Pi_pp]
    split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w then 1 else 0) =
      if sig15Pi_pp w < 8 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  have hmap : ∀ A : Finset (Fin 15 → ZMod 7),
      Finset.map T15_pi_iso.toEquiv.toEmbedding A = Finset.map T15_pi_iso.toRelEmbedding.toEmbedding A :=
    fun _ => rfl
  rw [hmap (R15_het_pp.P .B), hmap (R15_het_pp.P .O),
      sum_T15_pp_P_B (fun s => if s < 8 then 1 else 0),
      sum_T15_pp_P_O (fun s => if s < 8 then 1 else 0)]
  decide

theorem J15_pp_in_card : J15_pp_in.card = 36655232 := by
  classical
  unfold J15_pp_in
  rw [Finset.card_sdiff_of_subset (by rw [J15_pp_out]; exact Finset.filter_subset _ _), J15_pp_card, J15_pp_out_card]

@[irreducible] def J30_pp : Finset (Fin 30 → ZMod 7) :=
  (R30_pp.P .B ∪ R30_pp.P .O).map T30_pi_iso.toEquiv.toEmbedding

theorem J30_pp_indep : (strongPowPi C7 30).IsIndepSet (J30_pp : Set (Fin 30 → ZMod 7)) := by
  unfold J30_pp
  exact isIndepSet_map_iso T30_pi_iso
    (isIndepSet_union_of_sep (R30_pp.hindep .B) (R30_pp.hindep .O) (R30_pp.hsep .B .O rfl))

theorem J30_pp_card : J30_pp.card = 2455726444728097 := by
  unfold J30_pp
  rw [Finset.card_map, Finset.card_union_of_disjoint (R30_pp.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R30_pp_w.1, R30_pp_w.2.2.2.2.1]

open Classical in
noncomputable def J30_pp_out : Finset (Fin 30 → ZMod 7) :=
  J30_pp.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_pp.P .N) w

open Classical in
@[irreducible] noncomputable def J30_pp_in : Finset (Fin 30 → ZMod 7) :=
  J30_pp \ J30_pp_out

open Classical in
theorem J30_pp_out_indep : (strongPowPi C7 30).IsIndepSet (J30_pp_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_pp_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_pp_in_indep : (strongPowPi C7 30).IsIndepSet (J30_pp_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_pp_in
  exact isIndepSet_subset J30_pp_indep Finset.sdiff_subset

open Classical in
theorem J30_pp_out_sep_in : Sep (strongPowPi C7 30) J30_pp_out J30_pp_in := by
  unfold J30_pp_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_pp_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_pp_out_sep_R30LN : Sep (strongPowPi C7 30) J30_pp_out (R30L_pp.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

theorem J30_pp_out_card : J30_pp_out.card = 842152880291812 := by
  classical
  rw [J30_pp_out, Finset.card_filter]
  unfold J30_pp
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R30_pp.hsep .B .O rfl).disjoint)]
  have hlt : ∀ w : Fin 30 → ZMod 7,
      (¬inNbr (strongPowPi C7 30) (R30L_pp.P .N) w) ↔ sig30Pi_pp w < 2 := by
    intro w
    dsimp only [sig30Pi_pp]
    split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 30) (R30L_pp.P .N) w then 1 else 0) =
      if sig30Pi_pp w < 2 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  have hmap : ∀ A : Finset (Fin 30 → ZMod 7),
      Finset.map T30_pi_iso.toEquiv.toEmbedding A = Finset.map T30_pi_iso.toRelEmbedding.toEmbedding A :=
    fun _ => rfl
  rw [hmap (R30_pp.P .B), hmap (R30_pp.P .O),
      sum_T30_pp_P_B (fun s => if s < 2 then 1 else 0),
      sum_T30_pp_P_O (fun s => if s < 2 then 1 else 0)]
  decide

theorem J30_pp_in_card : J30_pp_in.card = 1613573564436285 := by
  classical
  unfold J30_pp_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_pp_out]; exact Finset.filter_subset _ _), J30_pp_card, J30_pp_out_card]

@[irreducible] def inp10A_JJ_pp : HetLeftInput R10A :=
  HetLeftInput.ofSiblingAndParts R10A R10A rfl rfl rfl
    J10pp_out J10pp_in J10pp_out J10pp_in
    J10pp_out_indep J10pp_in_indep J10pp_out_sep_in J10pp_out_sep_R10AN
    J10pp_out_indep J10pp_in_indep J10pp_out_sep_in J10pp_out_sep_R10AN

theorem inp10A_JJ_pp_fields :
    inp10A_JJ_pp.J0_N = R10A.P .N ∧ inp10A_JJ_pp.J0_A = R10A.P .A ∧ inp10A_JJ_pp.J0_D = R10A.P .D ∧
    inp10A_JJ_pp.JH_out = J10pp_out ∧ inp10A_JJ_pp.JH_in = J10pp_in ∧
    inp10A_JJ_pp.JV_out = J10pp_out ∧ inp10A_JJ_pp.JV_in = J10pp_in := by
  unfold inp10A_JJ_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_JJ : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10A.hetGao baseR5 inp10A_JJ_pp

theorem R15_JJ_def : R15_JJ = R10A.hetGao baseR5 inp10A_JJ_pp := by unfold R15_JJ; rfl

theorem R15_JJ_OHV_eq :
    R15_JJ.P .O = R15_AX.P .O ∧ R15_JJ.P .H = R15_AX.P .H ∧ R15_JJ.P .V = R15_AX.P .V := by
  rw [R15_JJ_def, R15_AX_def]; exact ⟨rfl, rfl, rfl⟩

theorem R15_JJ_w :
    R15_JJ.w .B = 46990439 ∧ R15_JJ.w .N = 35275258 ∧
    R15_JJ.w .A = 8180458 ∧ R15_JJ.w .D = 5978027 ∧
    R15_JJ.w .O = 2504616 ∧ R15_JJ.w .H = 2504616 ∧ R15_JJ.w .V = 2504616 := by
  have hw := w_hetGao R10A baseR5 inp10A_JJ_pp
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10A_JJ_pp_fields
  have h10N : inp10A_JJ_pp.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_JJ_pp.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_JJ_pp.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hHo : inp10A_JJ_pp.JH_out.card = 27488 := by rw [fHo]; exact J10pp_out_card
  have hHi : inp10A_JJ_pp.JH_in.card = 107265 := by rw [fHi]; exact J10pp_in_card
  have hVo : inp10A_JJ_pp.JV_out.card = 27488 := by rw [fVo]; exact J10pp_out_card
  have hVi : inp10A_JJ_pp.JV_in.card = 107265 := by rw [fVi]; exact J10pp_in_card
  rw [h10N, h10A, h10D, hHo, hHi, hVo, hVi,
      R10A_w.1, R10A_w.2.1, R10A_w.2.2.1, R10A_w.2.2.2.1, R10A_w.2.2.2.2.1, R10A_w.2.2.2.2.2.1, R10A_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_JJ_def]
  exact hw

theorem R15_JJ_sigma_w :
    R15_JJ.sigma.w .B = 46990439 ∧ R15_JJ.sigma.w .N = 35275258 ∧
    R15_JJ.sigma.w .A = 5978027 ∧ R15_JJ.sigma.w .D = 8180458 ∧
    R15_JJ.sigma.w .O = 2504616 ∧ R15_JJ.sigma.w .H = 2504616 ∧ R15_JJ.sigma.w .V = 2504616 := by
  have hw := R15_JJ_w
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

@[irreducible] def X15 : Finset (Fin 15 → ZMod 7) :=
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
  have dNA := (R15_JJ.hsep .N .A rfl).disjoint
  have dND := (Sep.union_left (R15_JJ.hsep .N .D rfl) (R15_JJ.hsep .A .D rfl)).disjoint
  rw [Finset.card_union_of_disjoint dND, Finset.card_union_of_disjoint dNA,
      ← Realisation.w, ← Realisation.w, ← Realisation.w,
      R15_JJ_w.2.1, R15_JJ_w.2.2.1, R15_JJ_w.2.2.2.1]

@[irreducible] def X15_out_sub : Finset (Fin 15 → ZMod 7) :=
  prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N) ∪
    prodSet J10pp_in_notX1 (baseR5.P .D ∪ baseR5.P .A)

theorem X15_out_sub_def :
    X15_out_sub = prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N) ∪
      prodSet J10pp_in_notX1 (baseR5.P .D ∪ baseR5.P .A) := by
  unfold X15_out_sub; rfl

theorem X15_out_sub_sub : X15_out_sub ⊆ X15 := by
  rw [X15_out_sub_def, X15_def, R15_JJ_def]
  intro w hw
  have hA : prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10pp_in (baseR5.P .D) ⊆
      (R10A.hetGao baseR5 inp10A_JJ_pp).P .A := by
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
    have hi := inp10A_JJ_pp_fields
    rw [hi.2.1, hi.2.2.2.2.1]
  have hD : prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10pp_in (baseR5.P .A) ⊆
      (R10A.hetGao baseR5 inp10A_JJ_pp).P .D := by
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet]
    have hi := inp10A_JJ_pp_fields
    rw [hi.2.2.1, hi.2.2.2.2.2.2]
  rw [prodSet_union_left, prodSet_union_right] at hw
  rcases Finset.mem_union.mp hw with hwL | hwR
  · rcases Finset.mem_union.mp hwL with hAN | hDN
    · exact Finset.mem_union.mpr (Or.inl (Finset.mem_union.mpr (Or.inr (hA (Finset.mem_union.mpr (Or.inl hAN))))))
    · exact Finset.mem_union.mpr (Or.inr (hD (Finset.mem_union.mpr (Or.inl hDN))))
  · rcases Finset.mem_union.mp hwR with hJD | hJA
    · have hJD' : w ∈ prodSet J10pp_in (baseR5.P .D) := by
        rw [prodSet_def] at hJD ⊢
        rcases Finset.mem_map.mp hJD with ⟨⟨u, v⟩, huv, rfl⟩
        rw [Finset.mem_product] at huv
        exact Finset.mem_map.mpr ⟨(u, v), Finset.mem_product.mpr ⟨J10pp_in_notX1_sub huv.1, huv.2⟩, rfl⟩
      exact Finset.mem_union.mpr (Or.inl (Finset.mem_union.mpr (Or.inr (hA (Finset.mem_union.mpr (Or.inr hJD'))))))
    · have hJA' : w ∈ prodSet J10pp_in (baseR5.P .A) := by
        rw [prodSet_def] at hJA ⊢
        rcases Finset.mem_map.mp hJA with ⟨⟨u, v⟩, huv, rfl⟩
        rw [Finset.mem_product] at huv
        exact Finset.mem_map.mpr ⟨(u, v), Finset.mem_product.mpr ⟨J10pp_in_notX1_sub huv.1, huv.2⟩, rfl⟩
      exact Finset.mem_union.mpr (Or.inr (hD (Finset.mem_union.mpr (Or.inr hJA'))))

theorem X15_out_sub_sep_R15_AX_N : Sep (strongPowPi C7 15) X15_out_sub (R15_AX.P .N) := by
  rw [X15_out_sub_def]
  have hDA5 : baseR5.P .D ∪ baseR5.P .A = piSet5 tX15 := by
    rw [Finset.union_comm, baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hR15N : R15_AX.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪
      prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .D ∪ baseR5.P .A) := by
    rw [R15_AX_N_eq, R10A_N_eq_X0_10, R10A_AD_eq_X1_10, baseR5_P_eq.2.1, hDA5]
  rw [hR15N]
  have sN5_DA : Sep (strongPowPi C7 5) (baseR5.P .N) (baseR5.P .D ∪ baseR5.P .A) :=
    Sep.union_right (baseR5.hsep .N .D rfl) (baseR5.hsep .N .A rfl)
  have sJ_AD : Sep (strongPowPi C7 10) J10pp_in_notX1 (R10A.P .A ∪ R10A.P .D) := by
    rw [R10A_AD_eq_X1_10]; exact J10pp_in_notX1_sep_X1
  exact Sep.union_left
    (Sep.union_right (prodSet_sep (dL := 10) (dR := 5) (Or.inl R10A_AD_sep_N)) (prodSet_sep (dL := 10) (dR := 5) (Or.inr sN5_DA)))
    (Sep.union_right (prodSet_sep (dL := 10) (dR := 5) (Or.inr sN5_DA.symm)) (prodSet_sep (dL := 10) (dR := 5) (Or.inl sJ_AD)))

theorem X15_out_sub_card : X15_out_sub.card = 14046705 := by
  rw [X15_out_sub_def]
  have hsep : Sep (strongPowPi C7 15)
      (prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N))
      (prodSet J10pp_in_notX1 (baseR5.P .D ∪ baseR5.P .A)) :=
    prodSet_sep (Or.inr (Sep.union_right (baseR5.hsep .N .D rfl) (baseR5.hsep .N .A rfl)))
  rw [Finset.card_union_of_disjoint hsep.disjoint, prodSet_card, prodSet_card,
      Finset.card_union_of_disjoint (R10A.hsep .A .D rfl).disjoint,
      Finset.card_union_of_disjoint (baseR5.hsep .D .A rfl).disjoint,
      ← Realisation.w, ← Realisation.w, ← Realisation.w, ← Realisation.w, ← Realisation.w,
      J10pp_in_notX1_card, R10A_w.2.2.1, R10A_w.2.2.2.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1]

/-! ### Section 4: Sub-blocks (`sb30_*`, `R35_B`, `G25_AX_10A`, `sb45_*`, `R70_B`, `R60_B`), `R165`, and `d = 660` capacity theorem -/

private theorem R15_Ahet_pp_OHV_eq :
    R15_Ahet_pp.P .O = R15_AX.P .O ∧ R15_Ahet_pp.P .H = R15_AX.P .H ∧ R15_Ahet_pp.P .V = R15_AX.P .V := by
  rw [R15_Ahet_pp_def, R15_AX_def]; exact ⟨rfl, rfl, rfl⟩

@[irreducible] noncomputable def inp15_20_pp : HetLeftInput R15_AX :=
  HetLeftInput.ofSiblingAndParts R15_AX R15_Ahet_pp
    R15_Ahet_pp_OHV_eq.1 R15_Ahet_pp_OHV_eq.2.1 R15_Ahet_pp_OHV_eq.2.2
    J15_pp_out J15_pp_in J15_pp_out J15_pp_in
    J15_pp_out_indep J15_pp_in_indep J15_pp_out_sep_in J15_pp_out_sep_R15N
    J15_pp_out_indep J15_pp_in_indep J15_pp_out_sep_in J15_pp_out_sep_R15N

theorem inp15_20_pp_fields :
    inp15_20_pp.J0_N = R15_Ahet_pp.P .N ∧ inp15_20_pp.J0_A = R15_Ahet_pp.P .A ∧
    inp15_20_pp.J0_D = R15_Ahet_pp.P .D ∧ inp15_20_pp.JH_out = J15_pp_out ∧
    inp15_20_pp.JH_in = J15_pp_in ∧ inp15_20_pp.JV_out = J15_pp_out ∧
    inp15_20_pp.JV_in = J15_pp_in := by
  unfold inp15_20_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def inp15_JJ_JJ_pp : HetLeftInput R15_AX :=
  HetLeftInput.ofSiblingAndParts R15_AX R15_JJ
    R15_JJ_OHV_eq.1 R15_JJ_OHV_eq.2.1 R15_JJ_OHV_eq.2.2
    J15_pp_out J15_pp_in J15_pp_out J15_pp_in
    J15_pp_out_indep J15_pp_in_indep J15_pp_out_sep_in J15_pp_out_sep_R15N
    J15_pp_out_indep J15_pp_in_indep J15_pp_out_sep_in J15_pp_out_sep_R15N

theorem inp15_JJ_JJ_pp_fields :
    inp15_JJ_JJ_pp.J0_N = R15_JJ.P .N ∧ inp15_JJ_JJ_pp.J0_A = R15_JJ.P .A ∧
    inp15_JJ_JJ_pp.J0_D = R15_JJ.P .D ∧ inp15_JJ_JJ_pp.JH_out = J15_pp_out ∧
    inp15_JJ_JJ_pp.JH_in = J15_pp_in ∧ inp15_JJ_JJ_pp.JV_out = J15_pp_out ∧
    inp15_JJ_JJ_pp.JV_in = J15_pp_in := by
  unfold inp15_JJ_JJ_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def inp15_JX_JX15_pp : HetLeftInput R15_AX :=
  HetLeftInput.ofJ R15_AX R15_Ahet_pp
    R15_Ahet_pp_OHV_eq.1 R15_Ahet_pp_OHV_eq.2.1 R15_Ahet_pp_OHV_eq.2.2
    J15_pp X15 J15_pp_indep X15_indep J15_pp_out X15_out_sub
    (Finset.filter_subset _ _) X15_out_sub_sub J15_pp_out_sep_R15N X15_out_sub_sep_R15_AX_N

theorem inp15_JX_JX15_pp_fields :
    inp15_JX_JX15_pp.J0_N = R15_Ahet_pp.P .N ∧ inp15_JX_JX15_pp.J0_A = R15_Ahet_pp.P .A ∧
    inp15_JX_JX15_pp.J0_D = R15_Ahet_pp.P .D ∧ inp15_JX_JX15_pp.JH_out = J15_pp_out ∧
    inp15_JX_JX15_pp.JH_in = J15_pp \ J15_pp_out ∧ inp15_JX_JX15_pp.JV_out = X15_out_sub ∧
    inp15_JX_JX15_pp.JV_in = X15 \ X15_out_sub := by
  unfold inp15_JX_JX15_pp HetLeftInput.ofJ HetLeftInput.ofSiblingAndParts
  exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb30_JJ_JJ : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_pp.sigma inp15_JJ_JJ_pp

theorem sb30_JJ_JJ_def : sb30_JJ_JJ = R15_AX.hetGao R15_Ahet_pp.sigma inp15_JJ_JJ_pp := by
  unfold sb30_JJ_JJ; rfl

theorem sb30_JJ_JJ_OHV_eq :
    sb30_JJ_JJ.P .O = R30L_pp.P .O ∧ sb30_JJ_JJ.P .H = R30L_pp.P .H ∧ sb30_JJ_JJ.P .V = R30L_pp.P .V := by
  rw [sb30_JJ_JJ_def, R30L_pp_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JJ_JJ_w :
    sb30_JJ_JJ.w .B = 2278775073866497 ∧ sb30_JJ_JJ.w .N = 1426756654801331 ∧
    sb30_JJ_JJ.w .A = 588656251987804 ∧ sb30_JJ_JJ.w .D = 429088201173778 ∧
    sb30_JJ_JJ.w .O = 176941111954464 ∧ sb30_JJ_JJ.w .H = 176941111954464 ∧
    sb30_JJ_JJ.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_pp.sigma inp15_JJ_JJ_pp
  have hax := R15_AX_w; have h15r := R15_Ahet_pp_sigma_w; have hjj := R15_JJ_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_JJ_JJ_pp_fields
  have cN : inp15_JJ_JJ_pp.J0_N.card = 35275258 := by rw [fN]; exact hjj.2.1
  have cA : inp15_JJ_JJ_pp.J0_A.card = 8180458 := by rw [fA]; exact hjj.2.2.1
  have cD : inp15_JJ_JJ_pp.J0_D.card = 5978027 := by rw [fD]; exact hjj.2.2.2.1
  have cHo : inp15_JJ_JJ_pp.JH_out.card = 12839823 := by rw [fHo]; exact J15_pp_out_card
  have cHi : inp15_JJ_JJ_pp.JH_in.card = 36655232 := by rw [fHi]; exact J15_pp_in_card
  have cVo : inp15_JJ_JJ_pp.JV_out.card = 12839823 := by rw [fVo]; exact J15_pp_out_card
  have cVi : inp15_JJ_JJ_pp.JV_in.card = 36655232 := by rw [fVi]; exact J15_pp_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JJ_JJ_def]
  exact hw

@[irreducible] noncomputable def sb30_JX_JX15 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_pp.sigma inp15_JX_JX15_pp

theorem sb30_JX_JX15_def : sb30_JX_JX15 = R15_AX.hetGao R15_Ahet_pp.sigma inp15_JX_JX15_pp := by
  unfold sb30_JX_JX15; rfl

theorem sb30_JX_JX15_OHV_eq :
    sb30_JX_JX15.P .O = R30L_pp.P .O ∧ sb30_JX_JX15.P .H = R30L_pp.P .H ∧ sb30_JX_JX15.P .V = R30L_pp.P .V := by
  rw [sb30_JX_JX15_def, R30L_pp_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JX15_w :
    sb30_JX_JX15.w .B = 2278775073866497 ∧ sb30_JX_JX15.w .N = 1434936534346585 ∧
    sb30_JX_JX15.w .A = 588656251987804 ∧ sb30_JX_JX15.w .D = 420500680280172 ∧
    sb30_JX_JX15.w .O = 176941111954464 ∧ sb30_JX_JX15.w .H = 176941111954464 ∧
    sb30_JX_JX15.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_pp.sigma inp15_JX_JX15_pp
  have hax := R15_AX_w; have h15r := R15_Ahet_pp_sigma_w; have hah := R15_Ahet_pp_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_JX_JX15_pp_fields
  have cN : inp15_JX_JX15_pp.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
  have cA : inp15_JX_JX15_pp.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
  have cD : inp15_JX_JX15_pp.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
  have cHo : inp15_JX_JX15_pp.JH_out.card = 12839823 := by rw [fHo]; exact J15_pp_out_card
  have cHi : inp15_JX_JX15_pp.JH_in.card = 36655232 := by
    classical
    rw [fHi, Finset.card_sdiff_of_subset (by rw [J15_pp_out]; exact Finset.filter_subset _ _), J15_pp_card, J15_pp_out_card]
  have cVo : inp15_JX_JX15_pp.JV_out.card = 14046705 := by rw [fVo]; exact X15_out_sub_card
  have cVi : inp15_JX_JX15_pp.JV_in.card = 35387038 := by
    rw [fVi, Finset.card_sdiff_of_subset X15_out_sub_sub, X15_card, X15_out_sub_card]
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JX_JX15_def]
  exact hw

@[irreducible] noncomputable def sb30_JX_JJ15 : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_pp.sigma inp15_20_pp

theorem sb30_JX_JJ15_def : sb30_JX_JJ15 = R15_AX.hetGao R15_Ahet_pp.sigma inp15_20_pp := by
  unfold sb30_JX_JJ15; rfl

theorem sb30_JX_JJ15_OHV_eq :
    sb30_JX_JJ15.P .O = R30L_pp.P .O ∧ sb30_JX_JJ15.P .H = R30L_pp.P .H ∧ sb30_JX_JJ15.P .V = R30L_pp.P .V := by
  rw [sb30_JX_JJ15_def, R30L_pp_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JJ15_w :
    sb30_JX_JJ15.w .B = 2278775073866497 ∧ sb30_JX_JJ15.w .N = 1427757441424219 ∧
    sb30_JX_JJ15.w .A = 588656251987804 ∧ sb30_JX_JJ15.w .D = 428044485365994 ∧
    sb30_JX_JJ15.w .O = 176941111954464 ∧ sb30_JX_JJ15.w .H = 176941111954464 ∧
    sb30_JX_JJ15.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_pp.sigma inp15_20_pp
  have hax := R15_AX_w; have h15r := R15_Ahet_pp_sigma_w; have hah := R15_Ahet_pp_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_20_pp_fields
  have cN : inp15_20_pp.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
  have cA : inp15_20_pp.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
  have cD : inp15_20_pp.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
  have cHo : inp15_20_pp.JH_out.card = 12839823 := by rw [fHo]; exact J15_pp_out_card
  have cHi : inp15_20_pp.JH_in.card = 36655232 := by rw [fHi]; exact J15_pp_in_card
  have cVo : inp15_20_pp.JV_out.card = 12839823 := by rw [fVo]; exact J15_pp_out_card
  have cVi : inp15_20_pp.JV_in.card = 36655232 := by rw [fVi]; exact J15_pp_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JX_JJ15_def]
  exact hw

@[irreducible] noncomputable def inp30_JJ_JJ_pp : HetLeftInput R30L_pp :=
  HetLeftInput.ofSiblingAndParts R30L_pp sb30_JJ_JJ
    sb30_JJ_JJ_OHV_eq.1 sb30_JJ_JJ_OHV_eq.2.1 sb30_JJ_JJ_OHV_eq.2.2
    J30_pp_out J30_pp_in J30_pp_out J30_pp_in
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN

theorem inp30_JJ_JJ_pp_fields :
    inp30_JJ_JJ_pp.J0_N = sb30_JJ_JJ.P .N ∧ inp30_JJ_JJ_pp.J0_A = sb30_JJ_JJ.P .A ∧
    inp30_JJ_JJ_pp.J0_D = sb30_JJ_JJ.P .D ∧ inp30_JJ_JJ_pp.JH_out = J30_pp_out ∧
    inp30_JJ_JJ_pp.JH_in = J30_pp_in ∧ inp30_JJ_JJ_pp.JV_out = J30_pp_out ∧
    inp30_JJ_JJ_pp.JV_in = J30_pp_in := by
  unfold inp30_JJ_JJ_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_pp.hetGao baseR5.sigma inp30_JJ_JJ_pp

theorem R35_B_def : R35_B = R30L_pp.hetGao baseR5.sigma inp30_JJ_JJ_pp := by unfold R35_B; rfl

theorem R35_B_w :
    R35_B.w .B = 834016390090402087 ∧ R35_B.w .N = 497312522459160122 ∧
    R35_B.w .A = 220205210864362303 ∧ R35_B.w .D = 180119313453299926 ∧
    R35_B.w .O = 68549189274005032 ∧ R35_B.w .H = 68549189274005032 ∧
    R35_B.w .V = 68549189274005032 := by
  have hw := w_hetGao R30L_pp baseR5.sigma inp30_JJ_JJ_pp
  have h30 := R30L_pp_w; have h5 := baseR5_w; have hsb := sb30_JJ_JJ_w
  have h5s : baseR5.sigma.w .B = 359 ∧ baseR5.sigma.w .N = 322 ∧ baseR5.sigma.w .A = 26 ∧
      baseR5.sigma.w .D = 19 ∧ baseR5.sigma.w .O = 8 ∧ baseR5.sigma.w .H = 8 ∧ baseR5.sigma.w .V = 8 :=
    ⟨h5.1, h5.2.1, h5.2.2.2.1, h5.2.2.1, h5.2.2.2.2.1, h5.2.2.2.2.2.2, h5.2.2.2.2.2.1⟩
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JJ_JJ_pp_fields
  have cN : inp30_JJ_JJ_pp.J0_N.card = 1426756654801331 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JJ_JJ_pp.J0_A.card = 588656251987804 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JJ_JJ_pp.J0_D.card = 429088201173778 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JJ_JJ_pp.JH_out.card = 842152880291812 := by rw [fHo]; exact J30_pp_out_card
  have cHi : inp30_JJ_JJ_pp.JH_in.card = 1613573564436285 := by rw [fHi]; exact J30_pp_in_card
  have cVo : inp30_JJ_JJ_pp.JV_out.card = 842152880291812 := by rw [fVo]; exact J30_pp_out_card
  have cVi : inp30_JJ_JJ_pp.JV_in.card = 1613573564436285 := by rw [fVi]; exact J30_pp_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h5s.1, h5s.2.1, h5s.2.2.1, h5s.2.2.2.1, h5s.2.2.2.2.1, h5s.2.2.2.2.2.1, h5s.2.2.2.2.2.2] at hw
  rw [R35_B_def]
  exact hw

@[irreducible] noncomputable def G25_AX_10A : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  R15_AX.hetGao R10A.sigma inp15_20_pp

theorem G25_AX_10A_def : G25_AX_10A = R15_AX.hetGao R10A.sigma inp15_20_pp := by
  unfold G25_AX_10A; rfl

theorem G25_AX_10A_sigma_w :
    G25_AX_10A.sigma.w .B = 6235175428199 ∧ G25_AX_10A.sigma.w .N = 4104006957194 ∧
    G25_AX_10A.sigma.w .A = 1077319494019 ∧ G25_AX_10A.sigma.w .D = 1478503239330 ∧
    G25_AX_10A.sigma.w .O = 446844487240 ∧ G25_AX_10A.sigma.w .H = 446844487240 ∧
    G25_AX_10A.sigma.w .V = 446844487240 := by
  have hraw : (R15_AX.hetGao R10A.sigma inp15_20_pp).w .B = 6235175428199 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .N = 4104006957194 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .A = 1478503239330 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .D = 1077319494019 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .O = 446844487240 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .H = 446844487240 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_pp).w .V = 446844487240 := by
    have hw := w_hetGao R15_AX R10A.sigma inp15_20_pp
    have hax := R15_AX_w; have h10 := R10A_w; have hah := R15_Ahet_pp_w
    have h10s : R10A.sigma.w .B = 129601 ∧ R10A.sigma.w .N = 105709 ∧ R10A.sigma.w .A = 12236 ∧
        R10A.sigma.w .D = 16744 ∧ R10A.sigma.w .O = 5152 ∧ R10A.sigma.w .H = 5152 ∧ R10A.sigma.w .V = 5152 :=
      ⟨h10.1, h10.2.1, h10.2.2.2.1, h10.2.2.1, h10.2.2.2.2.1, h10.2.2.2.2.2.2, h10.2.2.2.2.2.1⟩
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_20_pp_fields
    have cN : inp15_20_pp.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
    have cA : inp15_20_pp.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
    have cD : inp15_20_pp.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
    have cHo : inp15_20_pp.JH_out.card = 12839823 := by rw [fHo]; exact J15_pp_out_card
    have cHi : inp15_20_pp.JH_in.card = 36655232 := by rw [fHi]; exact J15_pp_in_card
    have cVo : inp15_20_pp.JV_out.card = 12839823 := by rw [fVo]; exact J15_pp_out_card
    have cVi : inp15_20_pp.JV_in.card = 36655232 := by rw [fVi]; exact J15_pp_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
        h10s.1, h10s.2.1, h10s.2.2.1, h10s.2.2.2.1, h10s.2.2.2.2.1, h10s.2.2.2.2.2.1, h10s.2.2.2.2.2.2] at hw
    exact hw
  rw [G25_AX_10A_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

@[irreducible] noncomputable def inp30_JX_JX15_pp : HetLeftInput R30L_pp :=
  HetLeftInput.ofSiblingAndParts R30L_pp sb30_JX_JX15
    sb30_JX_JX15_OHV_eq.1 sb30_JX_JX15_OHV_eq.2.1 sb30_JX_JX15_OHV_eq.2.2
    J30_pp_out J30_pp_in J30_pp_out J30_pp_in
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN

theorem inp30_JX_JX15_pp_fields :
    inp30_JX_JX15_pp.J0_N = sb30_JX_JX15.P .N ∧ inp30_JX_JX15_pp.J0_A = sb30_JX_JX15.P .A ∧
    inp30_JX_JX15_pp.J0_D = sb30_JX_JX15.P .D ∧ inp30_JX_JX15_pp.JH_out = J30_pp_out ∧
    inp30_JX_JX15_pp.JH_in = J30_pp_in ∧ inp30_JX_JX15_pp.JV_out = J30_pp_out ∧
    inp30_JX_JX15_pp.JV_in = J30_pp_in := by
  unfold inp30_JX_JX15_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_pp.hetGao R15_Ahet_pp.sigma inp30_JX_JX15_pp

theorem sb45_2_def : sb45_2 = R30L_pp.hetGao R15_Ahet_pp.sigma inp30_JX_JX15_pp := by
  unfold sb45_2; rfl

theorem sb45_2_OHV_eq :
    sb45_2.P .O = R45L_pp.P .O ∧ sb45_2.P .H = R45L_pp.P .H ∧ sb45_2.P .V = R45L_pp.P .V := by
  rw [sb45_2_def, R45L_pp_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_2_w :
    sb45_2.w .B = 112077037888678605433895 ∧ sb45_2.w .N = 62557145559142772980362 ∧
    sb45_2.w .A = 33981459163395472339754 ∧ sb45_2.w .D = 24443472985170519080187 ∧
    sb45_2.w .O = 9870259844607552716232 ∧ sb45_2.w .H = 9870259844607552716232 ∧
    sb45_2.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_pp R15_Ahet_pp.sigma inp30_JX_JX15_pp
  have h30 := R30L_pp_w; have h15r := R15_Ahet_pp_sigma_w; have hsb := sb30_JX_JX15_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JX15_pp_fields
  have cN : inp30_JX_JX15_pp.J0_N.card = 1434936534346585 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JX15_pp.J0_A.card = 588656251987804 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JX15_pp.J0_D.card = 420500680280172 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JX15_pp.JH_out.card = 842152880291812 := by rw [fHo]; exact J30_pp_out_card
  have cHi : inp30_JX_JX15_pp.JH_in.card = 1613573564436285 := by rw [fHi]; exact J30_pp_in_card
  have cVo : inp30_JX_JX15_pp.JV_out.card = 842152880291812 := by rw [fVo]; exact J30_pp_out_card
  have cVi : inp30_JX_JX15_pp.JV_in.card = 1613573564436285 := by rw [fVi]; exact J30_pp_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb45_2_def]
  exact hw

@[irreducible] noncomputable def inp45_2_pp : HetLeftInput R45L_pp :=
  HetLeftInput.ofSiblingAndParts R45L_pp sb45_2
    sb45_2_OHV_eq.1 sb45_2_OHV_eq.2.1 sb45_2_OHV_eq.2.2
    J45pp_out J45pp_in J45pp_out J45pp_in
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN

theorem inp45_2_pp_fields :
    inp45_2_pp.J0_N = sb45_2.P .N ∧ inp45_2_pp.J0_A = sb45_2.P .A ∧
    inp45_2_pp.J0_D = sb45_2.P .D ∧ inp45_2_pp.JH_out = J45pp_out ∧
    inp45_2_pp.JH_in = J45pp_in ∧ inp45_2_pp.JV_out = J45pp_out ∧
    inp45_2_pp.JV_in = J45pp_in := by
  unfold inp45_2_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).sigma

theorem R70_B_def : R70_B = (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).sigma := by
  unfold R70_B; rfl

theorem R70_B_w :
    R70_B.w .B = 748904237324878412207057931629077313 ∧
    R70_B.w .N = 370554484703118063850143804641453028 ∧
    R70_B.w .A = 183716332050625489194713419087873307 ∧
    R70_B.w .D = 253917732322364122357454448154030306 ∧
    R70_B.w .O = 69623460222791227508893968036561248 ∧
    R70_B.w .H = 69623460222791227508893968036561248 ∧
    R70_B.w .V = 69623460222791227508893968036561248 := by
  have hraw : (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .B = 748904237324878412207057931629077313 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .N = 370554484703118063850143804641453028 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .A = 253917732322364122357454448154030306 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .D = 183716332050625489194713419087873307 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .O = 69623460222791227508893968036561248 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .H = 69623460222791227508893968036561248 ∧
      (R45L_pp.hetGao G25_AX_10A.sigma inp45_2_pp).w .V = 69623460222791227508893968036561248 := by
    have hw := w_hetGao R45L_pp G25_AX_10A.sigma inp45_2_pp
    have h45 := R45L_pp_w; have h25 := G25_AX_10A_sigma_w; have hsb := sb45_2_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_pp_fields
    have cN : inp45_2_pp.J0_N.card = 62557145559142772980362 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_pp.J0_A.card = 33981459163395472339754 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_pp.J0_D.card = 24443472985170519080187 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_pp.JH_out.card = 44533418777857086691200 := by rw [fHo]; exact J45pp_out_card
    have cHi : inp45_2_pp.JH_in.card = 77414498971306289031791 := by rw [fHi]; exact J45pp_in_card
    have cVo : inp45_2_pp.JV_out.card = 44533418777857086691200 := by rw [fVo]; exact J45pp_out_card
    have cVi : inp45_2_pp.JV_in.card = 77414498971306289031791 := by rw [fVi]; exact J45pp_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    exact hw
  rw [R70_B_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

@[irreducible] noncomputable def inp30_JX_JJ15_pp : HetLeftInput R30L_pp :=
  HetLeftInput.ofSiblingAndParts R30L_pp sb30_JX_JJ15
    sb30_JX_JJ15_OHV_eq.1 sb30_JX_JJ15_OHV_eq.2.1 sb30_JX_JJ15_OHV_eq.2.2
    J30_pp_out J30_pp_in J30_pp_out J30_pp_in
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN
    J30_pp_out_indep J30_pp_in_indep J30_pp_out_sep_in J30_pp_out_sep_R30LN

theorem inp30_JX_JJ15_pp_fields :
    inp30_JX_JJ15_pp.J0_N = sb30_JX_JJ15.P .N ∧ inp30_JX_JJ15_pp.J0_A = sb30_JX_JJ15.P .A ∧
    inp30_JX_JJ15_pp.J0_D = sb30_JX_JJ15.P .D ∧ inp30_JX_JJ15_pp.JH_out = J30_pp_out ∧
    inp30_JX_JJ15_pp.JH_in = J30_pp_in ∧ inp30_JX_JJ15_pp.JV_out = J30_pp_out ∧
    inp30_JX_JJ15_pp.JV_in = J30_pp_in := by
  unfold inp30_JX_JJ15_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3 : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_pp.hetGao R15_Ahet_pp.sigma inp30_JX_JJ15_pp

theorem sb45_3_def : sb45_3 = R30L_pp.hetGao R15_Ahet_pp.sigma inp30_JX_JJ15_pp := by
  unfold sb45_3; rfl

theorem sb45_3_OHV_eq :
    sb45_3.P .O = R45L_pp.P .O ∧ sb45_3.P .H = R45L_pp.P .H ∧ sb45_3.P .V = R45L_pp.P .V := by
  rw [sb45_3_def, R45L_pp_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_3_w :
    sb45_3.w .B = 112077037888678605433895 ∧ sb45_3.w .N = 62303697691174175128566 ∧
    sb45_3.w .A = 33981459163395472339754 ∧ sb45_3.w .D = 24709796507661175154319 ∧
    sb45_3.w .O = 9870259844607552716232 ∧ sb45_3.w .H = 9870259844607552716232 ∧
    sb45_3.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_pp R15_Ahet_pp.sigma inp30_JX_JJ15_pp
  have h30 := R30L_pp_w; have h15r := R15_Ahet_pp_sigma_w; have hsb := sb30_JX_JJ15_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JJ15_pp_fields
  have cN : inp30_JX_JJ15_pp.J0_N.card = 1427757441424219 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JJ15_pp.J0_A.card = 588656251987804 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JJ15_pp.J0_D.card = 428044485365994 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JJ15_pp.JH_out.card = 842152880291812 := by rw [fHo]; exact J30_pp_out_card
  have cHi : inp30_JX_JJ15_pp.JH_in.card = 1613573564436285 := by rw [fHi]; exact J30_pp_in_card
  have cVo : inp30_JX_JJ15_pp.JV_out.card = 842152880291812 := by rw [fVo]; exact J30_pp_out_card
  have cVi : inp30_JX_JJ15_pp.JV_in.card = 1613573564436285 := by rw [fVi]; exact J30_pp_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb45_3_def]
  exact hw

@[irreducible] noncomputable def inp45_3_pp : HetLeftInput R45L_pp :=
  HetLeftInput.ofSiblingAndParts R45L_pp sb45_3
    sb45_3_OHV_eq.1 sb45_3_OHV_eq.2.1 sb45_3_OHV_eq.2.2
    J45pp_out J45pp_in J45pp_out J45pp_in
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN
    J45pp_out_indep J45pp_in_indep J45pp_out_sep_in J45pp_out_sep_R45LN

theorem inp45_3_pp_fields :
    inp45_3_pp.J0_N = sb45_3.P .N ∧ inp45_3_pp.J0_A = sb45_3.P .A ∧
    inp45_3_pp.J0_D = sb45_3.P .D ∧ inp45_3_pp.JH_out = J45pp_out ∧
    inp45_3_pp.JH_in = J45pp_in ∧ inp45_3_pp.JV_out = J45pp_out ∧
    inp45_3_pp.JV_in = J45pp_in := by
  unfold inp45_3_pp; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).sigma

theorem R60_B_def : R60_B = (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).sigma := by
  unfold R60_B; rfl

theorem R60_B_w :
    R60_B.w .B = 5545626971717559029474668820641 ∧
    R60_B.w .N = 2828304752175181244658403652028 ∧
    R60_B.w .A = 1334430411977188151253642995659 ∧
    R60_B.w .D = 1831990796631053745377112946810 ∧
    R60_B.w .O = 511373705164411514168625235872 ∧
    R60_B.w .H = 511373705164411514168625235872 ∧
    R60_B.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .B = 5545626971717559029474668820641 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .N = 2828304752175181244658403652028 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .A = 1831990796631053745377112946810 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .D = 1334430411977188151253642995659 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .O = 511373705164411514168625235872 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .H = 511373705164411514168625235872 ∧
      (R45L_pp.hetGao R15_JJ.sigma inp45_3_pp).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_pp R15_JJ.sigma inp45_3_pp
    have h45 := R45L_pp_w; have h15 := R15_JJ_sigma_w; have hsb := sb45_3_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_pp_fields
    have cN : inp45_3_pp.J0_N.card = 62303697691174175128566 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_pp.J0_A.card = 33981459163395472339754 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_pp.J0_D.card = 24709796507661175154319 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_pp.JH_out.card = 44533418777857086691200 := by rw [fHo]; exact J45pp_out_card
    have cHi : inp45_3_pp.JH_in.card = 77414498971306289031791 := by rw [fHi]; exact J45pp_in_card
    have cVo : inp45_3_pp.JV_out.card = 44533418777857086691200 := by rw [fVo]; exact J45pp_out_card
    have cVi : inp45_3_pp.JV_in.card = 77414498971306289031791 := by rw [fVi]; exact J45pp_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    exact hw
  rw [R60_B_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast' {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165 : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165 : (∑ i : Fin 3, e165 i) = 165 := by decide

@[irreducible] noncomputable def R3_165 : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165 i))
  | ⟨0, _⟩ => R35_B
  | ⟨1, _⟩ => R70_B
  | ⟨2, _⟩ => R60_B

@[irreducible] noncomputable def R165 : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165 R3_165 BPZTables.S3b).mapIso (strongPowPiCast' sum_e165)

theorem R165_def :
    R165 = (Realisation.multiSubst e165 R3_165 BPZTables.S3b).mapIso (strongPowPiCast' sum_e165) := by
  unfold R165; rfl

theorem R165_w :
    R165.w .B = 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479 ∧
    R165.w .N = 889199436653659152075696859303877258176072228220510971458190141601686125486161899040 ∧
    R165.w .A = 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293 ∧
    R165.w .D = 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050 ∧
    R165.w .O = 0 ∧
    R165.w .H = 266448588241407241721323639118720031559405175393821144096514038850342309612582755200 ∧
    R165.w .V = 266448588241407241721323639118720031559405175393821144096514038850342309612582755200 := by
  have hw35 := R35_B_w; have hw70 := R70_B_w; have hw60 := R60_B_w
  have h0 : R3_165 0 = R35_B := by unfold R3_165; rfl
  have h1 : R3_165 1 = R70_B := by unfold R3_165; rfl
  have h2 : R3_165 2 = R60_B := by unfold R3_165; rfl
  have h35_fn : ∀ l, (R3_165 0).w l = match l with
      | .B => 834016390090402087 | .N => 497312522459160122 | .A => 220205210864362303
      | .D => 180119313453299926 | .O => 68549189274005032 | .H => 68549189274005032
      | .V => 68549189274005032 := fun l => by
    rw [h0]; cases l
    · exact hw35.1
    · exact hw35.2.1
    · exact hw35.2.2.1
    · exact hw35.2.2.2.1
    · exact hw35.2.2.2.2.1
    · exact hw35.2.2.2.2.2.1
    · exact hw35.2.2.2.2.2.2
  have h70_fn : ∀ l, (R3_165 1).w l = match l with
      | .B => 748904237324878412207057931629077313 | .N => 370554484703118063850143804641453028
      | .A => 183716332050625489194713419087873307 | .D => 253917732322364122357454448154030306
      | .O => 69623460222791227508893968036561248 | .H => 69623460222791227508893968036561248
      | .V => 69623460222791227508893968036561248 := fun l => by
    rw [h1]; cases l
    · exact hw70.1
    · exact hw70.2.1
    · exact hw70.2.2.1
    · exact hw70.2.2.2.1
    · exact hw70.2.2.2.2.1
    · exact hw70.2.2.2.2.2.1
    · exact hw70.2.2.2.2.2.2
  have h60_fn : ∀ l, (R3_165 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828304752175181244658403652028
      | .A => 1334430411977188151253642995659 | .D => 1831990796631053745377112946810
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
  have hprod : ∀ a : Letter, R165.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165 0).w (x 0) * (R3_165 1).w (x 1) * (R3_165 2).w (x 2)).sum := by
    intro a
    rw [R165_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165 R3_165 BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn]; rfl)

private def e660 : Fin 4 → ℕ := fun _ => 165

private theorem sum_e660 : (∑ i : Fin 4, e660 i) = 660 := by decide

def m660Card : ℕ :=
  418250930225043296380810733892827360868539248097645435597227554341383347275569287646730366306787834140213676656053000845019945224114878578060297316728395638207211417466788933182368833542963725381419707527411149050704991460862109202433909237431846658284090279638386089588524047935016396370795434767421455316137345715617188791186238571170881

theorem m660Card_le_pi : m660Card ≤ (strongPowPi C7 660).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e660 (fun _ => R165) BPZTables.C4aList BPZTables.C4a_ok
  have hsum : (BPZTables.C4aList.map fun x => ∏ i : Fin 4, R165.w (x i)).sum = m660Card := by
    have hr := R165_w
    have hr_fn : ∀ l, R165.w l = match l with
        | .B => 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479
        | .N => 889199436653659152075696859303877258176072228220510971458190141601686125486161899040
        | .A => 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293
        | .D => 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050
        | .O => 0
        | .H => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200
        | .V => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (BPZTables.C4aList.map fun x => ∏ i : Fin 4, R165.w (x i)) =
        BPZTables.C4aList.map fun x =>
          (match x 0 with
          | .B => 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479
          | .N => 889199436653659152075696859303877258176072228220510971458190141601686125486161899040
          | .A => 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293
          | .D => 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050
          | .O => 0
          | .H => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200
          | .V => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200) *
          (match x 1 with
          | .B => 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479
          | .N => 889199436653659152075696859303877258176072228220510971458190141601686125486161899040
          | .A => 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293
          | .D => 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050
          | .O => 0
          | .H => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200
          | .V => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200) *
          (match x 2 with
          | .B => 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479
          | .N => 889199436653659152075696859303877258176072228220510971458190141601686125486161899040
          | .A => 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293
          | .D => 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050
          | .O => 0
          | .H => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200
          | .V => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200) *
          (match x 3 with
          | .B => 4253821721864623827848805031922400063742300249538162776360744898429715292177673546479
          | .N => 889199436653659152075696859303877258176072228220510971458190141601686125486161899040
          | .A => 1711091367814427961030834653720317346814212560223987206406716208346014980538457720293
          | .D => 1821171611500718127379896843562450891147663107797543378119625336202781598216139747050
          | .O => 0
          | .H => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200
          | .V => 266448588241407241721323639118720031559405175393821144096514038850342309612582755200) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_four, hr_fn, hr_fn, hr_fn, hr_fn]
    rw [hprod]
    rfl
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast' sum_e660)))

theorem c7_lower_parity_peak_card :
    m660Card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 660).indepNum :=
  m660Card_le_pi

def c7_lower_num_parity_peak : ℕ := 3258838085571675
def c7_lower_den_parity_peak : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_parity_peak_pow_le :
    c7_lower_num_parity_peak ^ 660 ≤ c7_lower_den_parity_peak ^ 660 * m660Card :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_parity_peak :
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m660Card ≤ (strongPow (SimpleGraph.cycleGraph 7) 660).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 660]; exact m660Card_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_parity_peak_pow_le

theorem c7_lower_parity_peak_gt_m1 :
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) := by
  norm_num [c7_lower_num_m1, c7_lower_den_m1, c7_lower_num_parity_peak, c7_lower_den_parity_peak]

theorem c7_lower_parity_peak_gt_bundle_m660 :
    (3258838060196527 : ℝ) / 1000000000000000 <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) := by
  norm_num [c7_lower_num_parity_peak, c7_lower_den_parity_peak]

set_option exponentiation.threshold 4096 in
theorem c7_lower_parity_peak_sharp :
    c7_lower_den_parity_peak ^ 660 * m660Card < (c7_lower_num_parity_peak + 1) ^ 660 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
