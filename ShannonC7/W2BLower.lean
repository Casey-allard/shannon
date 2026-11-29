/-
  Pure-kernel Lean 4 certification of the `d = 660` Wave 2 Track B (`W2-B`) lower bound
  combining the `J₁₀^{W2B}` (`134,753` vertices, `86` `st₁₀`-split pairwise-separated
  `5D × 5D` rectangles, uniform `T₅`) and `J₁₅^{W2B}` (`49,496,279` vertices, `339` `Γ₁₅³`
  blocks, clean count `12,843,088` under `(T₀, T₄, T₄)`) witnesses:
    `3258838151461088 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`.
-/
import ShannonC7.W2BJ10Data
import ShannonC7.W2BJ15Data

namespace ShannonC7

open ShannonC7.TandonData
open ShannonC7.J10ppData
open ShannonC7.W2BJ10Data
open ShannonC7.W2BJ15Data

/-! ### Section 1: `J₁₀^{W2B}` (`134,753` vertices), `MTrie7` bridge, `dist10_16_hist_w2b`, `sum_T10_w2b`, `sum_T15_w2b` -/

private theorem w2bRect_spec_blk0 (r : ℕ) (hr : r < 16) (hi : 0 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (0 + r))) = piSet5 (t5w2bRectAt (0 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (0 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect0_map_ok t5w2bRect0_card_eq, t5w2bRect0_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect1_map_ok t5w2bRect1_card_eq, t5w2bRect1_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect2_map_ok t5w2bRect2_card_eq, t5w2bRect2_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect3_map_ok t5w2bRect3_card_eq, t5w2bRect3_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect4_map_ok t5w2bRect4_card_eq, t5w2bRect4_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect5_map_ok t5w2bRect5_card_eq, t5w2bRect5_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect6_map_ok t5w2bRect6_card_eq, t5w2bRect6_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect7_map_ok t5w2bRect7_card_eq, t5w2bRect7_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect8_map_ok t5w2bRect8_card_eq, t5w2bRect8_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect9_map_ok t5w2bRect9_card_eq, t5w2bRect9_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect10_map_ok t5w2bRect10_card_eq, t5w2bRect10_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect11_map_ok t5w2bRect11_card_eq, t5w2bRect11_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect12_map_ok t5w2bRect12_card_eq, t5w2bRect12_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect13_map_ok t5w2bRect13_card_eq, t5w2bRect13_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect14_map_ok t5w2bRect14_card_eq, t5w2bRect14_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect15_map_ok t5w2bRect15_card_eq, t5w2bRect15_key_cov⟩
  · omega

private theorem w2bRect_spec_blk1 (r : ℕ) (hr : r < 16) (hi : 16 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (16 + r))) = piSet5 (t5w2bRectAt (16 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (16 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect16_map_ok t5w2bRect16_card_eq, t5w2bRect16_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect17_map_ok t5w2bRect17_card_eq, t5w2bRect17_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect18_map_ok t5w2bRect18_card_eq, t5w2bRect18_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect19_map_ok t5w2bRect19_card_eq, t5w2bRect19_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect20_map_ok t5w2bRect20_card_eq, t5w2bRect20_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect21_map_ok t5w2bRect21_card_eq, t5w2bRect21_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect22_map_ok t5w2bRect22_card_eq, t5w2bRect22_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect23_map_ok t5w2bRect23_card_eq, t5w2bRect23_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect24_map_ok t5w2bRect24_card_eq, t5w2bRect24_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect25_map_ok t5w2bRect25_card_eq, t5w2bRect25_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect26_map_ok t5w2bRect26_card_eq, t5w2bRect26_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect27_map_ok t5w2bRect27_card_eq, t5w2bRect27_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect28_map_ok t5w2bRect28_card_eq, t5w2bRect28_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect29_map_ok t5w2bRect29_card_eq, t5w2bRect29_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect30_map_ok t5w2bRect30_card_eq, t5w2bRect30_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect31_map_ok t5w2bRect31_card_eq, t5w2bRect31_key_cov⟩
  · omega

private theorem w2bRect_spec_blk2 (r : ℕ) (hr : r < 16) (hi : 32 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (32 + r))) = piSet5 (t5w2bRectAt (32 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (32 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect32_map_ok t5w2bRect32_card_eq, t5w2bRect32_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect33_map_ok t5w2bRect33_card_eq, t5w2bRect33_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect34_map_ok t5w2bRect34_card_eq, t5w2bRect34_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect35_map_ok t5w2bRect35_card_eq, t5w2bRect35_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect36_map_ok t5w2bRect36_card_eq, t5w2bRect36_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect37_map_ok t5w2bRect37_card_eq, t5w2bRect37_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect38_map_ok t5w2bRect38_card_eq, t5w2bRect38_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect39_map_ok t5w2bRect39_card_eq, t5w2bRect39_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect40_map_ok t5w2bRect40_card_eq, t5w2bRect40_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect41_map_ok t5w2bRect41_card_eq, t5w2bRect41_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect42_map_ok t5w2bRect42_card_eq, t5w2bRect42_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect43_map_ok t5w2bRect43_card_eq, t5w2bRect43_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect44_map_ok t5w2bRect44_card_eq, t5w2bRect44_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect45_map_ok t5w2bRect45_card_eq, t5w2bRect45_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect46_map_ok t5w2bRect46_card_eq, t5w2bRect46_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect47_map_ok t5w2bRect47_card_eq, t5w2bRect47_key_cov⟩
  · omega

private theorem w2bRect_spec_blk3 (r : ℕ) (hr : r < 16) (hi : 48 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (48 + r))) = piSet5 (t5w2bRectAt (48 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (48 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect48_map_ok t5w2bRect48_card_eq, t5w2bRect48_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect49_map_ok t5w2bRect49_card_eq, t5w2bRect49_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect50_map_ok t5w2bRect50_card_eq, t5w2bRect50_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect51_map_ok t5w2bRect51_card_eq, t5w2bRect51_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect52_map_ok t5w2bRect52_card_eq, t5w2bRect52_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect53_map_ok t5w2bRect53_card_eq, t5w2bRect53_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect54_map_ok t5w2bRect54_card_eq, t5w2bRect54_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect55_map_ok t5w2bRect55_card_eq, t5w2bRect55_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect56_map_ok t5w2bRect56_card_eq, t5w2bRect56_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect57_map_ok t5w2bRect57_card_eq, t5w2bRect57_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect58_map_ok t5w2bRect58_card_eq, t5w2bRect58_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect59_map_ok t5w2bRect59_card_eq, t5w2bRect59_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect60_map_ok t5w2bRect60_card_eq, t5w2bRect60_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect61_map_ok t5w2bRect61_card_eq, t5w2bRect61_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect62_map_ok t5w2bRect62_card_eq, t5w2bRect62_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect63_map_ok t5w2bRect63_card_eq, t5w2bRect63_key_cov⟩
  · omega

private theorem w2bRect_spec_blk4 (r : ℕ) (hr : r < 16) (hi : 64 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (64 + r))) = piSet5 (t5w2bRectAt (64 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (64 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect64_map_ok t5w2bRect64_card_eq, t5w2bRect64_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect65_map_ok t5w2bRect65_card_eq, t5w2bRect65_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect66_map_ok t5w2bRect66_card_eq, t5w2bRect66_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect67_map_ok t5w2bRect67_card_eq, t5w2bRect67_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect68_map_ok t5w2bRect68_card_eq, t5w2bRect68_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect69_map_ok t5w2bRect69_card_eq, t5w2bRect69_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect70_map_ok t5w2bRect70_card_eq, t5w2bRect70_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect71_map_ok t5w2bRect71_card_eq, t5w2bRect71_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect72_map_ok t5w2bRect72_card_eq, t5w2bRect72_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect73_map_ok t5w2bRect73_card_eq, t5w2bRect73_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect74_map_ok t5w2bRect74_card_eq, t5w2bRect74_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect75_map_ok t5w2bRect75_card_eq, t5w2bRect75_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect76_map_ok t5w2bRect76_card_eq, t5w2bRect76_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect77_map_ok t5w2bRect77_card_eq, t5w2bRect77_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect78_map_ok t5w2bRect78_card_eq, t5w2bRect78_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect79_map_ok t5w2bRect79_card_eq, t5w2bRect79_key_cov⟩
  · omega

private theorem w2bRect_spec_blk5 (r : ℕ) (hr : r < 16) (hi : 80 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (80 + r))) = piSet5 (t5w2bRectAt (80 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (80 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect80_map_ok t5w2bRect80_card_eq, t5w2bRect80_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect81_map_ok t5w2bRect81_card_eq, t5w2bRect81_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect82_map_ok t5w2bRect82_card_eq, t5w2bRect82_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect83_map_ok t5w2bRect83_card_eq, t5w2bRect83_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect84_map_ok t5w2bRect84_card_eq, t5w2bRect84_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect85_map_ok t5w2bRect85_card_eq, t5w2bRect85_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect86_map_ok t5w2bRect86_card_eq, t5w2bRect86_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect87_map_ok t5w2bRect87_card_eq, t5w2bRect87_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect88_map_ok t5w2bRect88_card_eq, t5w2bRect88_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect89_map_ok t5w2bRect89_card_eq, t5w2bRect89_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect90_map_ok t5w2bRect90_card_eq, t5w2bRect90_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect91_map_ok t5w2bRect91_card_eq, t5w2bRect91_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect92_map_ok t5w2bRect92_card_eq, t5w2bRect92_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect93_map_ok t5w2bRect93_card_eq, t5w2bRect93_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect94_map_ok t5w2bRect94_card_eq, t5w2bRect94_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect95_map_ok t5w2bRect95_card_eq, t5w2bRect95_key_cov⟩
  · omega

private theorem w2bRect_spec_blk6 (r : ℕ) (hr : r < 16) (hi : 96 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (96 + r))) = piSet5 (t5w2bRectAt (96 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (96 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect96_map_ok t5w2bRect96_card_eq, t5w2bRect96_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect97_map_ok t5w2bRect97_card_eq, t5w2bRect97_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect98_map_ok t5w2bRect98_card_eq, t5w2bRect98_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect99_map_ok t5w2bRect99_card_eq, t5w2bRect99_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect100_map_ok t5w2bRect100_card_eq, t5w2bRect100_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect101_map_ok t5w2bRect101_card_eq, t5w2bRect101_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect102_map_ok t5w2bRect102_card_eq, t5w2bRect102_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect103_map_ok t5w2bRect103_card_eq, t5w2bRect103_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect104_map_ok t5w2bRect104_card_eq, t5w2bRect104_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect105_map_ok t5w2bRect105_card_eq, t5w2bRect105_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect106_map_ok t5w2bRect106_card_eq, t5w2bRect106_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect107_map_ok t5w2bRect107_card_eq, t5w2bRect107_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect108_map_ok t5w2bRect108_card_eq, t5w2bRect108_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect109_map_ok t5w2bRect109_card_eq, t5w2bRect109_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect110_map_ok t5w2bRect110_card_eq, t5w2bRect110_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect111_map_ok t5w2bRect111_card_eq, t5w2bRect111_key_cov⟩
  · omega

private theorem w2bRect_spec_blk7 (r : ℕ) (hr : r < 16) (hi : 112 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (112 + r))) = piSet5 (t5w2bRectAt (112 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (112 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect112_map_ok t5w2bRect112_card_eq, t5w2bRect112_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect113_map_ok t5w2bRect113_card_eq, t5w2bRect113_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect114_map_ok t5w2bRect114_card_eq, t5w2bRect114_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect115_map_ok t5w2bRect115_card_eq, t5w2bRect115_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect116_map_ok t5w2bRect116_card_eq, t5w2bRect116_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect117_map_ok t5w2bRect117_card_eq, t5w2bRect117_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect118_map_ok t5w2bRect118_card_eq, t5w2bRect118_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect119_map_ok t5w2bRect119_card_eq, t5w2bRect119_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect120_map_ok t5w2bRect120_card_eq, t5w2bRect120_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect121_map_ok t5w2bRect121_card_eq, t5w2bRect121_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect122_map_ok t5w2bRect122_card_eq, t5w2bRect122_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect123_map_ok t5w2bRect123_card_eq, t5w2bRect123_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect124_map_ok t5w2bRect124_card_eq, t5w2bRect124_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect125_map_ok t5w2bRect125_card_eq, t5w2bRect125_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect126_map_ok t5w2bRect126_card_eq, t5w2bRect126_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect127_map_ok t5w2bRect127_card_eq, t5w2bRect127_key_cov⟩
  · omega

private theorem w2bRect_spec_blk8 (r : ℕ) (hr : r < 16) (hi : 128 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (128 + r))) = piSet5 (t5w2bRectAt (128 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (128 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect128_map_ok t5w2bRect128_card_eq, t5w2bRect128_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect129_map_ok t5w2bRect129_card_eq, t5w2bRect129_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect130_map_ok t5w2bRect130_card_eq, t5w2bRect130_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect131_map_ok t5w2bRect131_card_eq, t5w2bRect131_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect132_map_ok t5w2bRect132_card_eq, t5w2bRect132_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect133_map_ok t5w2bRect133_card_eq, t5w2bRect133_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect134_map_ok t5w2bRect134_card_eq, t5w2bRect134_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect135_map_ok t5w2bRect135_card_eq, t5w2bRect135_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect136_map_ok t5w2bRect136_card_eq, t5w2bRect136_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect137_map_ok t5w2bRect137_card_eq, t5w2bRect137_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect138_map_ok t5w2bRect138_card_eq, t5w2bRect138_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect139_map_ok t5w2bRect139_card_eq, t5w2bRect139_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect140_map_ok t5w2bRect140_card_eq, t5w2bRect140_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect141_map_ok t5w2bRect141_card_eq, t5w2bRect141_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect142_map_ok t5w2bRect142_card_eq, t5w2bRect142_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect143_map_ok t5w2bRect143_card_eq, t5w2bRect143_key_cov⟩
  · omega

private theorem w2bRect_spec_blk9 (r : ℕ) (hr : r < 16) (hi : 144 + r < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt (144 + r))) = piSet5 (t5w2bRectAt (144 + r)) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt (144 + r)) = true := by
  rcases r with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | r
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect144_map_ok t5w2bRect144_card_eq, t5w2bRect144_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect145_map_ok t5w2bRect145_card_eq, t5w2bRect145_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect146_map_ok t5w2bRect146_card_eq, t5w2bRect146_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect147_map_ok t5w2bRect147_card_eq, t5w2bRect147_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect148_map_ok t5w2bRect148_card_eq, t5w2bRect148_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect149_map_ok t5w2bRect149_card_eq, t5w2bRect149_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect150_map_ok t5w2bRect150_card_eq, t5w2bRect150_key_cov⟩
  · simpa [w2bRectAt, t5w2bRectAt] using ⟨piSet5_map_T5 t5w2bRect151_map_ok t5w2bRect151_card_eq, t5w2bRect151_key_cov⟩
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega
  · omega

private theorem w2bRect_spec (i : ℕ) (hi : i < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt i)) = piSet5 (t5w2bRectAt i) ∧
      trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt i) = true := by
  have hmod : i % 16 < 16 := Nat.mod_lt i (by omega)
  have heq : 16 * (i / 16) + i % 16 = i := by omega
  rw [← heq]
  have hq : i / 16 = 0 ∨ i / 16 = 1 ∨ i / 16 = 2 ∨ i / 16 = 3 ∨ i / 16 = 4 ∨
      i / 16 = 5 ∨ i / 16 = 6 ∨ i / 16 = 7 ∨ i / 16 = 8 ∨ i / 16 = 9 := by omega
  rcases hq with h | h | h | h | h | h | h | h | h | h <;> rw [h]
  · exact w2bRect_spec_blk0 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk1 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk2 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk3 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk4 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk5 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk6 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk7 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk8 (i % 16) hmod (by omega)
  · exact w2bRect_spec_blk9 (i % 16) hmod (by omega)

theorem piSet5_map_w2bRectAt (i : ℕ) (hi : i < 152) :
    Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 (w2bRectAt i)) = piSet5 (t5w2bRectAt i) :=
  (w2bRect_spec i hi).1

theorem t5w2bRectAt_key_cov (i : ℕ) (hi : i < 152) :
    trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) (t5w2bRectAt i) = true :=
  (w2bRect_spec i hi).2

private theorem piSet5_indep_of_isIndep_w2b {t : Trie7 5} (ht : t.isIndep = true) :
    (strongPowPi C7 5).IsIndepSet (piSet5 t : Set (Fin 5 → ZMod 7)) := by
  rw [piSet5_def]
  exact isIndepSet_map_iso (strongPowEquivPi C7 5) (Trie7.to_indepSet_of_isIndep ht)

/-- `5D × 5D` rectangle on `Fin 10 → ZMod 7` using `w2bRectAt`. -/
def rectPi10_w2b (ia ib : ℕ) : Finset (Fin 10 → ZMod 7) :=
  prodSet (piSet5 (w2bRectAt ia)) (piSet5 (w2bRectAt ib))

theorem rectPi10_w2b_indep {ia ib : ℕ} (ha : ia < 152) (hb : ib < 152) :
    (strongPowPi C7 10).IsIndepSet (rectPi10_w2b ia ib : Set (Fin 10 → ZMod 7)) := by
  rw [rectPi10_w2b, prodSet_def]
  exact isIndepSet_map_iso (strongProdIsoAdd C7 5 5)
    (isIndepSet_strongProd
      (piSet5_indep_of_isIndep_w2b (w2bRectAt_indep ia ha))
      (piSet5_indep_of_isIndep_w2b (w2bRectAt_indep ib hb)))

theorem rectPi10_w2b_sep {a₁ b₁ a₂ b₂ : ℕ} (h : w2bRectsDisj1 a₁ b₁ a₂ b₂ = true) :
    Sep (strongPowPi C7 10) (rectPi10_w2b a₁ b₁) (rectPi10_w2b a₂ b₂) := by
  rw [rectPi10_w2b, rectPi10_w2b]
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

theorem rectPi10_w2b_card (ia ib : ℕ) :
    (rectPi10_w2b ia ib).card = (w2bRectAt ia).card * (w2bRectAt ib).card := by
  rw [rectPi10_w2b, prodSet_card, piSet5_card, piSet5_card]

theorem biUnion_rectPi10_w2b_indep (l : List (ℕ × ℕ))
    (hdisj : w2bRectListPairwiseDisj l = true)
    (hb : ∀ p ∈ l, p.1 < 152 ∧ p.2 < 152) :
    (strongPowPi C7 10).IsIndepSet
      ((l.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2) : Set (Fin 10 → ZMod 7)) := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    rcases p with ⟨a, b⟩
    simp only [w2bRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hrest := ih hdisj.2 (fun q hq => hb q (by simp [hq]))
    have hba := hb (a, b) (by simp)
    have hhead := rectPi10_w2b_indep hba.1 hba.2
    rw [List.toFinset_cons, Finset.biUnion_insert]
    refine isIndepSet_union_of_sep hhead hrest ?_
    intro x hx y hy
    rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
    exact rectPi10_w2b_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq

theorem biUnion_rectPi10_w2b_card (l : List (ℕ × ℕ))
    (hdisj : w2bRectListPairwiseDisj l = true) :
    (l.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2).card =
      (l.map fun (a, b) => (w2bRectAt a).card * (w2bRectAt b).card).sum := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    rcases p with ⟨a, b⟩
    simp only [w2bRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hsep : Sep (strongPowPi C7 10) (rectPi10_w2b a b)
        (rest.toFinset.biUnion fun q => rectPi10_w2b q.1 q.2) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
      exact rectPi10_w2b_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,
        rectPi10_w2b_card, ih hdisj.2, List.map_cons, List.sum_cons]

@[irreducible] def J10w2b_out : Finset (Fin 10 → ZMod 7) :=
  w2bOutRects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2

theorem J10w2b_out_def : J10w2b_out = w2bOutRects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2 := by
  unfold J10w2b_out; rfl

@[irreducible] def J10w2b_in_notX1 : Finset (Fin 10 → ZMod 7) :=
  w2bInNotX1Rects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2

theorem J10w2b_in_notX1_def : J10w2b_in_notX1 = w2bInNotX1Rects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2 := by
  unfold J10w2b_in_notX1; rfl

@[irreducible] def J10w2b_in : Finset (Fin 10 → ZMod 7) :=
  w2bInRects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2

theorem J10w2b_in_def : J10w2b_in = w2bInRects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2 := by
  unfold J10w2b_in; rfl

theorem J10w2b_out_indep : (strongPowPi C7 10).IsIndepSet (J10w2b_out : Set (Fin 10 → ZMod 7)) := by
  rw [J10w2b_out_def]; exact biUnion_rectPi10_w2b_indep w2bOutRects w2bOutRects_disj w2bOutRects_bound

theorem J10w2b_in_notX1_indep : (strongPowPi C7 10).IsIndepSet (J10w2b_in_notX1 : Set (Fin 10 → ZMod 7)) := by
  rw [J10w2b_in_notX1_def]; exact biUnion_rectPi10_w2b_indep w2bInNotX1Rects w2bInNotX1Rects_disj w2bInNotX1Rects_bound

theorem J10w2b_in_indep : (strongPowPi C7 10).IsIndepSet (J10w2b_in : Set (Fin 10 → ZMod 7)) := by
  rw [J10w2b_in_def]; exact biUnion_rectPi10_w2b_indep w2bInRects w2bInRects_disj w2bInRects_bound

theorem J10w2b_out_card : J10w2b_out.card = 27488 := by
  rw [J10w2b_out_def, biUnion_rectPi10_w2b_card w2bOutRects w2bOutRects_disj]
  exact w2bOutRects_card_sum

theorem J10w2b_in_notX1_card : J10w2b_in_notX1.card = 104785 := by
  rw [J10w2b_in_notX1_def, biUnion_rectPi10_w2b_card w2bInNotX1Rects w2bInNotX1Rects_disj]
  exact w2bInNotX1Rects_card_sum

theorem J10w2b_in_card : J10w2b_in.card = 107265 := by
  rw [J10w2b_in_def, biUnion_rectPi10_w2b_card w2bInRects w2bInRects_disj]
  exact w2bInRects_card_sum

theorem J10w2b_in_notX1_sub : J10w2b_in_notX1 ⊆ J10w2b_in := by
  intro x hx
  rw [J10w2b_in_notX1_def] at hx
  rw [J10w2b_in_def]
  rcases Finset.mem_biUnion.mp hx with ⟨p, hp, hxp⟩
  refine Finset.mem_biUnion.mpr ⟨p, ?_, hxp⟩
  rw [w2bInRects, List.mem_toFinset, List.mem_append]
  exact Or.inl (List.mem_toFinset.mp hp)

theorem J10w2b_out_sep_in : Sep (strongPowPi C7 10) J10w2b_out J10w2b_in := by
  intro x hx y hy
  rw [J10w2b_out_def] at hx
  rw [J10w2b_in_def] at hy
  rcases Finset.mem_biUnion.mp hx with ⟨p, hp, hxp⟩
  rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
  have hp' := List.mem_toFinset.mp hp
  have hq' := List.mem_toFinset.mp hq
  exact rectPi10_w2b_sep
    (List.all_eq_true.mp (List.all_eq_true.mp w2bOutIn_cross_disj p hp') q hq') x hxp y hyq

private theorem rectPi10_w2b_sep_prod {a b : ℕ} {A B : Trie7 5}
    (h : (!trieAny (fun w => A.inClosedNbr w) (w2bRectAt a) ||
          !trieAny (fun w => B.inClosedNbr w) (w2bRectAt b)) = true) :
    Sep (strongPowPi C7 10) (rectPi10_w2b a b) (prodSet (piSet5 A) (piSet5 B)) := by
  rw [rectPi10_w2b]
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
    have hany : trieAny (fun w => A.inClosedNbr w) (w2bRectAt a) = true :=
      (trieAny_eq_true A.inClosedNbr (w2bRectAt a)).mpr ⟨u, hu, htr⟩
    simp [hany] at ha
  · right
    intro x hx y hy
    rw [piSet5_def] at hx
    rcases Finset.mem_map.mp hx with ⟨v, hv, rfl⟩
    intro hc
    have hnb : inNbr (strongPowPi C7 5) (piSet5 B) ((strongPowEquivPi C7 5) v) :=
      ⟨y, hy, hc.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩
    have htr := (inNbr_piSet5 B v).mp hnb
    have hany : trieAny (fun w => B.inClosedNbr w) (w2bRectAt b) = true :=
      (trieAny_eq_true B.inClosedNbr (w2bRectAt b)).mpr ⟨v, hv, htr⟩
    simp [hany] at hb

theorem J10w2b_out_sep_R10N : Sep (strongPowPi C7 10) J10w2b_out (R10.P .N) := by
  rw [R10_N_eq_X0_10, J10w2b_out_def]
  intro z hz y hy
  rcases Finset.mem_biUnion.mp hz with ⟨⟨a, b⟩, hab, hzab⟩
  have hav := List.all_eq_true.mp w2bOutRects_avoid_R10N (a, b) (List.mem_toFinset.mp hab)
  simp only [w2bOutRectPairAvoids, Bool.and_eq_true] at hav
  have hy' : y ∈ prodSet (piSet5 tX05) (piSet5 tX05) ∪ prodSet (piSet5 tX15) (piSet5 tX15) := by
    simpa [X0_10] using hy
  rcases Finset.mem_union.mp hy' with hy0 | hy1
  · exact rectPi10_w2b_sep_prod hav.1 z hzab y hy0
  · exact rectPi10_w2b_sep_prod hav.2 z hzab y hy1

theorem J10w2b_in_notX1_sep_X1 : Sep (strongPowPi C7 10) J10w2b_in_notX1 X1_10 := by
  rw [J10w2b_in_notX1_def]
  intro z hz y hy
  rcases Finset.mem_biUnion.mp hz with ⟨⟨a, b⟩, hab, hzab⟩
  have hav := List.all_eq_true.mp w2bInNotX1Rects_avoid_X1 (a, b) (List.mem_toFinset.mp hab)
  simp only [w2bInNotX1PairAvoids, Bool.and_eq_true] at hav
  have hy' : y ∈ prodSet (piSet5 tX05) (piSet5 tX15) ∪ prodSet (piSet5 tX15) (piSet5 tX05) := by
    simpa [X1_10] using hy
  rcases Finset.mem_union.mp hy' with hy0 | hy1
  · exact rectPi10_w2b_sep_prod hav.1 z hzab y hy0
  · exact rectPi10_w2b_sep_prod hav.2 z hzab y hy1

/-! ### `histOf_w2b`, `MTrie7` bitmask equivalence, and `eval_dist10_16_hist_w2b_pi` -/

theorem sum_trie_w2bKeyOf_eq_histEval (t : Trie7 5)
    (hcov : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) t = true) (g : ℕ → ℕ) :
    ∑ w ∈ t.toFinset, g (w2bKeyOf w) = histEval (histOf_w2b t) g := by
  rw [histOf_w2b, ← sum_trie_eq_histEval_sorted]
  refine Finset.sum_congr rfl fun w hw => ?_
  have hw0 := (trieAll_eq_true (fun w => T5_w2b_keyTrie.getVal w != 0) t).mp hcov w hw
  rw [T5_w2b_keyTrie_getVal_eq w hw0]

theorem and_reqMask_w2b_ne_zero_iff (rects : List (ℕ × ℕ)) (hb : ∀ p ∈ rects, p.1 < 152 ∧ p.2 < 152)
    (u v : StrongPowV (ZMod 7) 5) :
    (w2bMaskOf v &&& reqMask rects (w2bMaskOf u) != 0) = true ↔
      ∃ p ∈ rects, (w2bRectAt p.1).inClosedNbr u = true ∧ (w2bRectAt p.2).inClosedNbr v = true := by
  rw [reqMask, bit_and_reqMask_foldl]
  have hzero : (w2bMaskOf v &&& 0 != 0) = false := by simp
  rw [hzero, Bool.false_or, List.any_eq_true]
  constructor
  · rintro ⟨p, hp, hbm⟩
    simp only [Bool.and_eq_true, nat_shiftRight_and_one_eq_testBit] at hbm
    have hpb := hb p hp
    refine ⟨p, hp, ?_, ?_⟩
    · rw [← w2bMTrie_testBit ⟨p.1, hpb.1⟩ u]; exact hbm.1
    · rw [← w2bMTrie_testBit ⟨p.2, hpb.2⟩ v]; exact hbm.2
  · rintro ⟨p, hp, hu, hv⟩
    have hpb := hb p hp
    refine ⟨p, hp, ?_⟩
    simp only [Bool.and_eq_true, nat_shiftRight_and_one_eq_testBit]
    exact ⟨by rw [w2bMaskOf, w2bMTrie_testBit ⟨p.1, hpb.1⟩ u]; exact hu,
           by rw [w2bMaskOf, w2bMTrie_testBit ⟨p.2, hpb.2⟩ v]; exact hv⟩

def idx10OfKeys_w2b (kA kB : ℕ) : ℕ :=
  let sA := kA % 4; let mA := kA / 4
  let a0 := (sA >>> 1) &&& 1; let a1 := sA &&& 1
  let ro := reqMask w2bOutRects mA; let ri := reqMask w2bInRects mA
  let sB := kB % 4; let mB := kB / 4
  let b0 := (sB >>> 1) &&& 1; let b1 := sB &&& 1
  let inX0 := (a0 &&& b0) ||| (a1 &&& b1)
  let inX1 := (a0 &&& b1) ||| (a1 &&& b0)
  let inJo := if (mB &&& ro) != 0 then 1 else 0
  let inJi := if (mB &&& ri) != 0 then 1 else 0
  (((inX0 <<< 3) ||| (inX1 <<< 2)) ||| (inJo <<< 1)) ||| inJi

theorem idx10OfKeys_w2b_lt (kA kB : ℕ) : idx10OfKeys_w2b kA kB < 16 := by
  dsimp only [idx10OfKeys_w2b]
  let x0 := ((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) >>> 1 &&& 1) ||| ((kA % 4) &&& 1) &&& ((kB % 4) &&& 1)
  let x1 := ((kA % 4) >>> 1 &&& 1) &&& ((kB % 4) &&& 1) ||| ((kA % 4) &&& 1) &&& ((kB % 4) >>> 1 &&& 1)
  let jo := if (kB / 4 &&& reqMask w2bOutRects (kA / 4) != 0) = true then 1 else 0
  let ji := if (kB / 4 &&& reqMask w2bInRects (kA / 4) != 0) = true then 1 else 0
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
/-- `4`-bit signature on `Fin 10 → ZMod 7` with `J₁₀^{W2B}` in bits `1,0`. -/
noncomputable def sig10Pi_w2b (z : Fin 10 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 10) X0_10 z then 8 else 0) +
  (if inNbr (strongPowPi C7 10) X1_10 z then 4 else 0) +
  (if inNbr (strongPowPi C7 10) J10w2b_out z then 2 else 0) +
  (if inNbr (strongPowPi C7 10) J10w2b_in z then 1 else 0)

private theorem inNbr_biUnion_rectPi10_w2b (rects : List (ℕ × ℕ)) (u v : StrongPowV (ZMod 7) 5) :
    inNbr (strongPowPi C7 10) (rects.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2)
      ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) ↔
      ∃ p ∈ rects, (w2bRectAt p.1).inClosedNbr u = true ∧ (w2bRectAt p.2).inClosedNbr v = true := by
  rw [inNbr_biUnion]
  constructor
  · rintro ⟨p, hp, hnb⟩
    have hp' := List.mem_toFinset.mp hp
    rw [rectPi10_w2b] at hnb
    change inNbr (strongPowPi C7 (5 + 5)) _ _ at hnb
    rw [inNbr_prodSet, inNbr_piSet5, inNbr_piSet5] at hnb
    exact ⟨p, hp', hnb⟩
  · rintro ⟨p, hp, hu, hv⟩
    refine ⟨p, List.mem_toFinset.mpr hp, ?_⟩
    rw [rectPi10_w2b]
    change inNbr (strongPowPi C7 (5 + 5)) _ _
    rw [inNbr_prodSet, inNbr_piSet5, inNbr_piSet5]
    exact ⟨hu, hv⟩

private theorem pack4_eq_bits_w2b (p3 p2 p1 p0 : Prop) [Decidable p3] [Decidable p2] [Decidable p1] [Decidable p0] :
    ((if p3 then 1 else 0) <<< 3) ||| ((if p2 then 1 else 0) <<< 2) |||
      ((if p1 then 1 else 0) <<< 1) ||| (if p0 then 1 else 0) =
    (if p3 then 8 else 0) + (if p2 then 4 else 0) + (if p1 then 2 else 0) + (if p0 then 1 else 0) := by
  by_cases h3 : p3 <;> by_cases h2 : p2 <;> by_cases h1 : p1 <;> by_cases h0 : p0 <;>
    simp [h3, h2, h1, h0]

theorem idx10OfKeys_w2b_eq_sig10Pi_w2b (u v : StrongPowV (ZMod 7) 5) :
    idx10OfKeys_w2b (w2bKeyOf u) (w2bKeyOf v) =
      sig10Pi_w2b ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
  classical
  dsimp only [idx10OfKeys_w2b, sig10Pi_w2b]
  rw [w2bKeyOf_mod_four, w2bKeyOf_mod_four, w2bKeyOf_div_four, w2bKeyOf_div_four]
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
  have hJo : (w2bMaskOf v &&& reqMask w2bOutRects (w2bMaskOf u) != 0) = true ↔
      inNbr (strongPowPi C7 10) J10w2b_out
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
    rw [and_reqMask_w2b_ne_zero_iff w2bOutRects w2bOutRects_bound u v, J10w2b_out_def, inNbr_biUnion_rectPi10_w2b]
  have hJi : (w2bMaskOf v &&& reqMask w2bInRects (w2bMaskOf u) != 0) = true ↔
      inNbr (strongPowPi C7 10) J10w2b_in
        ((strongProdIsoAdd C7 5 5) ((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v)) := by
    rw [and_reqMask_w2b_ne_zero_iff w2bInRects w2bInRects_bound u v, J10w2b_in_def, inNbr_biUnion_rectPi10_w2b]
  rw [hX0, hX1, ite_congr (propext hJo) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hJi) (fun _ => rfl) (fun _ => rfl)]
  exact pack4_eq_bits_w2b _ _ _ _

private theorem eval_dist10_16_row_w2b_go (kA cA : ℕ) (hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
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

private theorem eval_dist10_16_hist_w2b_go (hA hB : List (ℕ × ℕ)) (acc : Vec16) (g : ℕ → ℕ) :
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
      rw [eval_dist10_16_row_w2b_go, vec16Eval_zero, zero_add]
    rw [hrow, List.map_cons, List.sum_cons, Nat.add_assoc]

theorem eval_dist10_16_hist_w2b_pi (tA tB : Trie7 5)
    (hA : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) tA = true)
    (hB : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) tB = true)
    (g : ℕ → ℕ) :
    vec16Eval (dist10_16_hist_w2b (histOf_w2b tA) (histOf_w2b tB)) g =
      ∑ z ∈ prodSet (piSet5 tA) (piSet5 tB), g (sig10Pi_w2b z) := by
  rw [dist10_16_hist_w2b, eval_dist10_16_hist_w2b_go, vec16Eval_zero, zero_add]
  have h1 : ∀ kA : ℕ × ℕ, (List.map (fun x => kA.2 * x.2 * g (idx10OfKeys_w2b kA.1 x.1)) (histOf_w2b tB)).sum =
      kA.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b kA.1 (w2bKeyOf v)) := by
    intro ⟨kA, cA⟩
    rw [sum_trie_w2bKeyOf_eq_histEval tB hB (fun kB => g (idx10OfKeys_w2b kA kB))]
    dsimp only [histEval]
    have hmul : List.map (fun x => cA * x.2 * g (idx10OfKeys_w2b kA x.1)) (histOf_w2b tB) =
        List.map (fun x => cA * (x.2 * g (idx10OfKeys_w2b kA x.1))) (histOf_w2b tB) :=
      List.map_congr_left fun x _ => by ring
    rw [hmul, List.sum_map_mul_left]
  have h2 : (List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_w2b x.1 y.1)) (histOf_w2b tB)).sum)
      (histOf_w2b tA)).sum =
      ∑ u ∈ tA.toFinset, ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b (w2bKeyOf u) (w2bKeyOf v)) := by
    have hm : List.map (fun x => (List.map (fun y => x.2 * y.2 * g (idx10OfKeys_w2b x.1 y.1)) (histOf_w2b tB)).sum)
        (histOf_w2b tA) =
        List.map (fun x => x.2 * ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b x.1 (w2bKeyOf v))) (histOf_w2b tA) :=
      List.map_congr_left fun x _ => h1 x
    rw [hm]
    exact (sum_trie_w2bKeyOf_eq_histEval tA hA fun kA => ∑ v ∈ tB.toFinset, g (idx10OfKeys_w2b kA (w2bKeyOf v))).symm
  rw [h2, prodSet_def, Finset.sum_map, Finset.sum_product, piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [piSet5_def, Finset.sum_map]
  refine Finset.sum_congr rfl fun v _ => ?_
  exact congrArg g (idx10OfKeys_w2b_eq_sig10Pi_w2b u v)

/-! ### `sum_T10_w2b` for `J10w2b_out`, `J10w2b_in`, and `R10` letters -/

def vec16OfRects_w2b : List (ℕ × ℕ) → Vec16
  | [] => {}
  | [(ia, ib)] => dist10_16_hist_w2b (histOf_w2b (t5w2bRectAt ia)) (histOf_w2b (t5w2bRectAt ib))
  | (ia, ib) :: rest =>
    (dist10_16_hist_w2b (histOf_w2b (t5w2bRectAt ia)) (histOf_w2b (t5w2bRectAt ib))).add (vec16OfRects_w2b rest)

private theorem vec16Eval_vec16OfRects_w2b_cons (a b : ℕ) (rest : List (ℕ × ℕ)) (g : ℕ → ℕ) :
    vec16Eval (vec16OfRects_w2b ((a, b) :: rest)) g =
      vec16Eval (dist10_16_hist_w2b (histOf_w2b (t5w2bRectAt a)) (histOf_w2b (t5w2bRectAt b))) g +
        vec16Eval (vec16OfRects_w2b rest) g := by
  cases rest with
  | nil => simp [vec16OfRects_w2b, vec16Eval_zero]
  | cons q rest' => simp [vec16OfRects_w2b, vec16Eval_add]

theorem sum_biUnion_rectPi10_map_T10_w2b : ∀ (l : List (ℕ × ℕ)),
    w2bRectListPairwiseDisj l = true →
    (∀ p ∈ l, p.1 < 152 ∧ p.2 < 152) →
    ∀ (g : ℕ → ℕ),
      ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (l.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2),
          g (sig10Pi_w2b z) =
        vec16Eval (vec16OfRects_w2b l) g
  | [], _, _, g => by simp [vec16OfRects_w2b, vec16Eval_zero]
  | (a, b) :: rest, hdisj, hb, g => by
    simp only [w2bRectListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj
    have hba := hb (a, b) (by simp)
    have hsep : Sep (strongPowPi C7 10) (rectPi10_w2b a b)
        (rest.toFinset.biUnion fun p => rectPi10_w2b p.1 p.2) := by
      intro x hx y hy
      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩
      exact rectPi10_w2b_sep (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq
    have hmap : Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (rectPi10_w2b a b) =
        prodSet (piSet5 (t5w2bRectAt a)) (piSet5 (t5w2bRectAt b)) := by
      rw [rectPi10_w2b, T10_pi_iso]
      change Finset.map _ (prodSet (piSet5 (w2bRectAt a)) (piSet5 (w2bRectAt b))) = _
      rw [prodSet_map_iso]
      congr 1
      · exact piSet5_map_w2bRectAt a hba.1
      · exact piSet5_map_w2bRectAt b hba.2
    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,
        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),
        hmap, ← eval_dist10_16_hist_w2b_pi _ _ (t5w2bRectAt_key_cov a hba.1) (t5w2bRectAt_key_cov b hba.2),
        sum_biUnion_rectPi10_map_T10_w2b rest hdisj.2 (fun q hq => hb q (by simp [hq])) g,
        vec16Eval_vec16OfRects_w2b_cons]

theorem vec16OfRects_w2b_out_eq : vec16OfRects_w2b w2bOutRects = d16_w2b_TJout_val := by
  dsimp [vec16OfRects_w2b, w2bOutRects]
  rw [h_t5w2bRect0_def, h_t5w2bRect1_def, h_t5w2bRect2_def, h_t5w2bRect3_def, h_t5w2bRect4_def, h_t5w2bRect5_def, h_t5w2bRect6_def, h_t5w2bRect7_def, h_t5w2bRect8_def, h_t5w2bRect9_def, h_t5w2bRect10_def, h_t5w2bRect11_def, h_t5w2bRect12_def, h_t5w2bRect13_def, h_t5w2bRect14_def, h_t5w2bRect15_def, h_t5w2bRect16_def, h_t5w2bRect17_def, h_t5w2bRect18_def, h_t5w2bRect19_def, h_t5w2bRect20_def, h_t5w2bRect21_def, h_t5w2bRect22_def, h_t5w2bRect23_def, h_t5w2bRect24_def, h_t5w2bRect25_def, h_t5w2bRect26_def, h_t5w2bRect27_def, h_t5w2bRect28_def, h_t5w2bRect29_def, h_t5w2bRect30_def, h_t5w2bRect31_def, h_t5w2bRect32_def, h_t5w2bRect33_def, h_t5w2bRect34_def, h_t5w2bRect35_def, h_t5w2bRect0_eq, h_t5w2bRect1_eq, h_t5w2bRect2_eq, h_t5w2bRect3_eq, h_t5w2bRect4_eq, h_t5w2bRect5_eq, h_t5w2bRect6_eq, h_t5w2bRect7_eq, h_t5w2bRect8_eq, h_t5w2bRect9_eq, h_t5w2bRect10_eq, h_t5w2bRect11_eq, h_t5w2bRect12_eq, h_t5w2bRect13_eq, h_t5w2bRect14_eq, h_t5w2bRect15_eq, h_t5w2bRect16_eq, h_t5w2bRect17_eq, h_t5w2bRect18_eq, h_t5w2bRect19_eq, h_t5w2bRect20_eq, h_t5w2bRect21_eq, h_t5w2bRect22_eq, h_t5w2bRect23_eq, h_t5w2bRect24_eq, h_t5w2bRect25_eq, h_t5w2bRect26_eq, h_t5w2bRect27_eq, h_t5w2bRect28_eq, h_t5w2bRect29_eq, h_t5w2bRect30_eq, h_t5w2bRect31_eq, h_t5w2bRect32_eq, h_t5w2bRect33_eq, h_t5w2bRect34_eq, h_t5w2bRect35_eq, v_w2b_out_0_eq, v_w2b_out_1_eq, v_w2b_out_2_eq, v_w2b_out_3_eq, v_w2b_out_4_eq, v_w2b_out_5_eq, v_w2b_out_6_eq, v_w2b_out_7_eq, v_w2b_out_8_eq, v_w2b_out_9_eq, v_w2b_out_10_eq, v_w2b_out_11_eq, v_w2b_out_12_eq, v_w2b_out_13_eq, v_w2b_out_14_eq, v_w2b_out_15_eq, v_w2b_out_16_eq, v_w2b_out_17_eq, v_w2b_out_18_eq, d16_w2b_TJout_val_eq]

theorem vec16OfRects_w2b_in_eq : vec16OfRects_w2b w2bInRects = d16_w2b_TJin_val := by
  dsimp [vec16OfRects_w2b, w2bInRects, w2bInNotX1Rects, w2bInX1Rects]
  rw [h_t5w2bRect1_def, h_t5w2bRect2_def, h_t5w2bRect3_def, h_t5w2bRect8_def, h_t5w2bRect11_def, h_t5w2bRect26_def, h_t5w2bRect27_def, h_t5w2bRect28_def, h_t5w2bRect29_def, h_t5w2bRect31_def, h_t5w2bRect32_def, h_t5w2bRect35_def, h_t5w2bRect36_def, h_t5w2bRect37_def, h_t5w2bRect38_def, h_t5w2bRect39_def, h_t5w2bRect40_def, h_t5w2bRect41_def, h_t5w2bRect42_def, h_t5w2bRect43_def, h_t5w2bRect44_def, h_t5w2bRect45_def, h_t5w2bRect46_def, h_t5w2bRect47_def, h_t5w2bRect48_def, h_t5w2bRect49_def, h_t5w2bRect50_def, h_t5w2bRect51_def, h_t5w2bRect52_def, h_t5w2bRect53_def, h_t5w2bRect54_def, h_t5w2bRect55_def, h_t5w2bRect56_def, h_t5w2bRect57_def, h_t5w2bRect58_def, h_t5w2bRect59_def, h_t5w2bRect60_def, h_t5w2bRect61_def, h_t5w2bRect62_def, h_t5w2bRect63_def, h_t5w2bRect64_def, h_t5w2bRect65_def, h_t5w2bRect66_def, h_t5w2bRect67_def, h_t5w2bRect68_def, h_t5w2bRect69_def, h_t5w2bRect70_def, h_t5w2bRect71_def, h_t5w2bRect72_def, h_t5w2bRect73_def, h_t5w2bRect74_def, h_t5w2bRect75_def, h_t5w2bRect76_def, h_t5w2bRect77_def, h_t5w2bRect78_def, h_t5w2bRect79_def, h_t5w2bRect80_def, h_t5w2bRect81_def, h_t5w2bRect82_def, h_t5w2bRect83_def, h_t5w2bRect84_def, h_t5w2bRect85_def, h_t5w2bRect86_def, h_t5w2bRect87_def, h_t5w2bRect88_def, h_t5w2bRect89_def, h_t5w2bRect90_def, h_t5w2bRect91_def, h_t5w2bRect92_def, h_t5w2bRect93_def, h_t5w2bRect94_def, h_t5w2bRect95_def, h_t5w2bRect96_def, h_t5w2bRect97_def, h_t5w2bRect98_def, h_t5w2bRect99_def, h_t5w2bRect100_def, h_t5w2bRect101_def, h_t5w2bRect102_def, h_t5w2bRect103_def, h_t5w2bRect104_def, h_t5w2bRect105_def, h_t5w2bRect106_def, h_t5w2bRect107_def, h_t5w2bRect108_def, h_t5w2bRect109_def, h_t5w2bRect110_def, h_t5w2bRect111_def, h_t5w2bRect112_def, h_t5w2bRect113_def, h_t5w2bRect114_def, h_t5w2bRect115_def, h_t5w2bRect116_def, h_t5w2bRect117_def, h_t5w2bRect118_def, h_t5w2bRect119_def, h_t5w2bRect120_def, h_t5w2bRect121_def, h_t5w2bRect122_def, h_t5w2bRect123_def, h_t5w2bRect124_def, h_t5w2bRect125_def, h_t5w2bRect126_def, h_t5w2bRect127_def, h_t5w2bRect128_def, h_t5w2bRect129_def, h_t5w2bRect130_def, h_t5w2bRect131_def, h_t5w2bRect132_def, h_t5w2bRect133_def, h_t5w2bRect134_def, h_t5w2bRect135_def, h_t5w2bRect136_def, h_t5w2bRect137_def, h_t5w2bRect138_def, h_t5w2bRect139_def, h_t5w2bRect140_def, h_t5w2bRect141_def, h_t5w2bRect142_def, h_t5w2bRect143_def, h_t5w2bRect144_def, h_t5w2bRect145_def, h_t5w2bRect146_def, h_t5w2bRect147_def, h_t5w2bRect148_def, h_t5w2bRect149_def, h_t5w2bRect150_def, h_t5w2bRect151_def, h_t5w2bRect1_eq, h_t5w2bRect2_eq, h_t5w2bRect3_eq, h_t5w2bRect8_eq, h_t5w2bRect11_eq, h_t5w2bRect26_eq, h_t5w2bRect27_eq, h_t5w2bRect28_eq, h_t5w2bRect29_eq, h_t5w2bRect31_eq, h_t5w2bRect32_eq, h_t5w2bRect35_eq, h_t5w2bRect36_eq, h_t5w2bRect37_eq, h_t5w2bRect38_eq, h_t5w2bRect39_eq, h_t5w2bRect40_eq, h_t5w2bRect41_eq, h_t5w2bRect42_eq, h_t5w2bRect43_eq, h_t5w2bRect44_eq, h_t5w2bRect45_eq, h_t5w2bRect46_eq, h_t5w2bRect47_eq, h_t5w2bRect48_eq, h_t5w2bRect49_eq, h_t5w2bRect50_eq, h_t5w2bRect51_eq, h_t5w2bRect52_eq, h_t5w2bRect53_eq, h_t5w2bRect54_eq, h_t5w2bRect55_eq, h_t5w2bRect56_eq, h_t5w2bRect57_eq, h_t5w2bRect58_eq, h_t5w2bRect59_eq, h_t5w2bRect60_eq, h_t5w2bRect61_eq, h_t5w2bRect62_eq, h_t5w2bRect63_eq, h_t5w2bRect64_eq, h_t5w2bRect65_eq, h_t5w2bRect66_eq, h_t5w2bRect67_eq, h_t5w2bRect68_eq, h_t5w2bRect69_eq, h_t5w2bRect70_eq, h_t5w2bRect71_eq, h_t5w2bRect72_eq, h_t5w2bRect73_eq, h_t5w2bRect74_eq, h_t5w2bRect75_eq, h_t5w2bRect76_eq, h_t5w2bRect77_eq, h_t5w2bRect78_eq, h_t5w2bRect79_eq, h_t5w2bRect80_eq, h_t5w2bRect81_eq, h_t5w2bRect82_eq, h_t5w2bRect83_eq, h_t5w2bRect84_eq, h_t5w2bRect85_eq, h_t5w2bRect86_eq, h_t5w2bRect87_eq, h_t5w2bRect88_eq, h_t5w2bRect89_eq, h_t5w2bRect90_eq, h_t5w2bRect91_eq, h_t5w2bRect92_eq, h_t5w2bRect93_eq, h_t5w2bRect94_eq, h_t5w2bRect95_eq, h_t5w2bRect96_eq, h_t5w2bRect97_eq, h_t5w2bRect98_eq, h_t5w2bRect99_eq, h_t5w2bRect100_eq, h_t5w2bRect101_eq, h_t5w2bRect102_eq, h_t5w2bRect103_eq, h_t5w2bRect104_eq, h_t5w2bRect105_eq, h_t5w2bRect106_eq, h_t5w2bRect107_eq, h_t5w2bRect108_eq, h_t5w2bRect109_eq, h_t5w2bRect110_eq, h_t5w2bRect111_eq, h_t5w2bRect112_eq, h_t5w2bRect113_eq, h_t5w2bRect114_eq, h_t5w2bRect115_eq, h_t5w2bRect116_eq, h_t5w2bRect117_eq, h_t5w2bRect118_eq, h_t5w2bRect119_eq, h_t5w2bRect120_eq, h_t5w2bRect121_eq, h_t5w2bRect122_eq, h_t5w2bRect123_eq, h_t5w2bRect124_eq, h_t5w2bRect125_eq, h_t5w2bRect126_eq, h_t5w2bRect127_eq, h_t5w2bRect128_eq, h_t5w2bRect129_eq, h_t5w2bRect130_eq, h_t5w2bRect131_eq, h_t5w2bRect132_eq, h_t5w2bRect133_eq, h_t5w2bRect134_eq, h_t5w2bRect135_eq, h_t5w2bRect136_eq, h_t5w2bRect137_eq, h_t5w2bRect138_eq, h_t5w2bRect139_eq, h_t5w2bRect140_eq, h_t5w2bRect141_eq, h_t5w2bRect142_eq, h_t5w2bRect143_eq, h_t5w2bRect144_eq, h_t5w2bRect145_eq, h_t5w2bRect146_eq, h_t5w2bRect147_eq, h_t5w2bRect148_eq, h_t5w2bRect149_eq, h_t5w2bRect150_eq, h_t5w2bRect151_eq, v_w2b_in_0_eq, v_w2b_in_1_eq, v_w2b_in_2_eq, v_w2b_in_3_eq, v_w2b_in_4_eq, v_w2b_in_5_eq, v_w2b_in_6_eq, v_w2b_in_7_eq, v_w2b_in_8_eq, v_w2b_in_9_eq, v_w2b_in_10_eq, v_w2b_in_11_eq, v_w2b_in_12_eq, v_w2b_in_13_eq, v_w2b_in_14_eq, v_w2b_in_15_eq, v_w2b_in_16_eq, v_w2b_in_17_eq, v_w2b_in_18_eq, v_w2b_in_19_eq, v_w2b_in_20_eq, v_w2b_in_21_eq, v_w2b_in_22_eq, v_w2b_in_23_eq, v_w2b_in_24_eq, v_w2b_in_25_eq, v_w2b_in_26_eq, v_w2b_in_27_eq, v_w2b_in_28_eq, v_w2b_in_29_eq, v_w2b_in_30_eq, v_w2b_in_31_eq, v_w2b_in_32_eq, v_w2b_in_33_eq, v_w2b_in_34_eq, v_w2b_in_35_eq, v_w2b_in_36_eq, v_w2b_in_37_eq, v_w2b_in_38_eq, v_w2b_in_39_eq, v_w2b_in_40_eq, v_w2b_in_41_eq, v_w2b_in_42_eq, v_w2b_in_43_eq, v_w2b_in_44_eq, v_w2b_in_45_eq, v_w2b_in_46_eq, v_w2b_in_47_eq, v_w2b_in_48_eq, v_w2b_in_49_eq, v_w2b_in_50_eq, v_w2b_in_51_eq, v_w2b_in_52_eq, v_w2b_in_53_eq, v_w2b_in_54_eq, v_w2b_in_55_eq, v_w2b_in_56_eq, v_w2b_in_57_eq, v_w2b_in_58_eq, v_w2b_in_59_eq, v_w2b_in_60_eq, v_w2b_in_61_eq, v_w2b_in_62_eq, v_w2b_in_63_eq, v_w2b_in_64_eq, v_w2b_in_65_eq, v_w2b_in_66_eq, d16_w2b_TJin_val_eq]

theorem sum_T10_w2b_J10_out (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding J10w2b_out, g (sig10Pi_w2b z) = vec16Eval d16_w2b_TJout_val g := by
  rw [J10w2b_out_def, sum_biUnion_rectPi10_map_T10_w2b w2bOutRects w2bOutRects_disj w2bOutRects_bound g, vec16OfRects_w2b_out_eq]

theorem sum_T10_w2b_J10_in (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding J10w2b_in, g (sig10Pi_w2b z) = vec16Eval d16_w2b_TJin_val g := by
  rw [J10w2b_in_def, sum_biUnion_rectPi10_map_T10_w2b w2bInRects w2bInRects_disj w2bInRects_bound g, vec16OfRects_w2b_in_eq]

private theorem map_toEquiv_eq_prodSet_w2b {dL dR : ℕ}
    (A : Finset (Fin dL → ZMod 7)) (B : Finset (Fin dR → ZMod 7)) :
    Finset.map (strongProdIsoAdd C7 dL dR).toEquiv.toEmbedding (A ×ˢ B) = prodSet A B := by
  rw [← prodSet_def]

private theorem R10_P_BOHV_eq_w2b :
    R10.P .B = prodSet (baseR5.P .B) (baseR5.P .B) ∪ prodSet (baseR5.P .H) (baseR5.P .D) ∪
        prodSet (baseR5.P .V) (baseR5.P .A) ∪ prodSet (baseR5.P .D) (baseR5.P .V) ∪
        prodSet (baseR5.P .A) (baseR5.P .H) ∧
    R10.P .O = prodSet (baseR5.P .O) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .O) ∧
    R10.P .H = prodSet (baseR5.P .H) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .V) ∧
    R10.P .V = prodSet (baseR5.P .V) (baseR5.P .N) ∪ prodSet (baseR5.P .N) (baseR5.P .H) := by
  rw [R10_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T10_w2b_P_B (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .B), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TB_val g := by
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
  rw [R10_P_BOHV_eq_w2b.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.2.2.1, hb.2.2.2.1, hb.2.2.2.2.2.2, hb.2.2.1]
  change _ = vec16Eval d16_w2b_TB_val g
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have mTB : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tB5) = piSet5 tTB5 := piSet5_map_T5 tTB5_map_ok tTB5_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  rw [mTB, mTPH, mTPV, mTXH, mTXV]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTB5_key_cov W2BJ10Data.tTB5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPH5_key_cov W2BJ10Data.tTXH5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPV5_key_cov W2BJ10Data.tTXV5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXH5_key_cov W2BJ10Data.tTPV5_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXV5_key_cov W2BJ10Data.tTPH5_key_cov,
      h_tTB5_w2b_eq, h_tTPH5_w2b_eq, h_tTPV5_w2b_eq, h_tTXH5_w2b_eq, h_tTXV5_w2b_eq,
      ← d16_w2b_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T10_w2b_P_O (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .O), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TS_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (baseR5.hsep .O .N rfl))).disjoint
  rw [R10_P_BOHV_eq_w2b.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.1, hb.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTS : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tS5) = piSet5 tTS5 := piSet5_map_T5 tTS5_map_ok tTS5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTS, mTX0]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTS5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTS5_key_cov,
      h_tTS5_w2b_eq, h_tTX05_w2b_eq, ← vec16Eval_add, d16_w2b_TS_val_eq]

theorem sum_T10_w2b_P_H (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .H), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (baseR5.hsep .H .N rfl))).disjoint
  rw [R10_P_BOHV_eq_w2b.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.1, hb.2.1, hb.2.2.2.2.2.2]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTPH, mTPV, mTX0]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPH5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTPV5_key_cov,
      h_tTPH5_w2b_eq, h_tTX05_w2b_eq, h_tTPV5_w2b_eq, ← vec16Eval_add, d16_w2b_TPH_val_eq]

theorem sum_T10_w2b_P_V (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .V), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (baseR5.hsep .V .N rfl))).disjoint
  rw [R10_P_BOHV_eq_w2b.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.2.2.2.2.2, hb.2.1, hb.2.2.2.2.2.1]
  simp only [T10_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  rw [mTPV, mTPH, mTX0]
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTPV5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTPH5_key_cov,
      h_tTPV5_w2b_eq, h_tTX05_w2b_eq, h_tTPH5_w2b_eq, ← vec16Eval_add, d16_w2b_TPV_val_eq]

theorem sum_T10_w2b_P_N (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .N), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TX0_val g := by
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
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX15_key_cov W2BJ10Data.tTX15_key_cov,
      h_tTX05_w2b_eq, h_tTX15_w2b_eq, ← vec16Eval_add, d16_w2b_TX0_val_eq]

theorem sum_T10_w2b_P_D (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .D), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TXH_val g := by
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
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXH5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTXV5_key_cov,
      h_tTXH5_w2b_eq, h_tTX05_w2b_eq, h_tTXV5_w2b_eq, ← vec16Eval_add, d16_w2b_TXH_val_eq]

theorem sum_T10_w2b_P_A (g : ℕ → ℕ) :
    ∑ z ∈ Finset.map T10_pi_iso.toRelEmbedding.toEmbedding (R10.P .A), g (sig10Pi_w2b z) = vec16Eval d16_w2b_TXV_val g := by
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
  rw [← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTXV5_key_cov W2BJ10Data.tTX05_key_cov,
      ← eval_dist10_16_hist_w2b_pi _ _ W2BJ10Data.tTX05_key_cov W2BJ10Data.tTXH5_key_cov,
      h_tTXV5_w2b_eq, h_tTX05_w2b_eq, h_tTXH5_w2b_eq, ← vec16Eval_add, d16_w2b_TXV_val_eq]

/-! ### `R15_het_w2b`, `R15_Ahet_w2b`, `sig15Pi_w2b`, `eval_lift15_prod_w2b`, and `sum_T15_w2b` -/

@[irreducible] def inp10_w2b : HetLeftInput R10 :=
  HetLeftInput.ofSiblingAndParts R10 R10 rfl rfl rfl
    J10w2b_out J10w2b_in J10w2b_out J10w2b_in
    J10w2b_out_indep J10w2b_in_indep J10w2b_out_sep_in J10w2b_out_sep_R10N
    J10w2b_out_indep J10w2b_in_indep J10w2b_out_sep_in J10w2b_out_sep_R10N

theorem inp10_w2b_fields :
    inp10_w2b.J0_N = R10.P .N ∧ inp10_w2b.J0_A = R10.P .A ∧ inp10_w2b.J0_D = R10.P .D ∧
    inp10_w2b.JH_out = J10w2b_out ∧ inp10_w2b.JH_in = J10w2b_in ∧
    inp10_w2b.JV_out = J10w2b_out ∧ inp10_w2b.JV_in = J10w2b_in := by
  unfold inp10_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_het_w2b : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10.hetGao baseR5 inp10_w2b

theorem R15_het_w2b_def : R15_het_w2b = R10.hetGao baseR5 inp10_w2b := by unfold R15_het_w2b; rfl

theorem R15_het_w2b_w :
    R15_het_w2b.w .B = 46990439 ∧ R15_het_w2b.w .N = 35275258 ∧
    R15_het_w2b.w .A = 7454670 ∧ R15_het_w2b.w .D = 6703815 ∧
    R15_het_w2b.w .O = 2504616 ∧ R15_het_w2b.w .H = 2504616 ∧ R15_het_w2b.w .V = 2504616 := by
  have hw := w_hetGao R10 baseR5 inp10_w2b
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10_w2b_fields
  have h10N : inp10_w2b.J0_N.card = 105709 := by rw [fN]; exact R10_w.2.1
  have h10A : inp10_w2b.J0_A.card = 14490 := by rw [fA]; exact R10_w.2.2.1
  have h10D : inp10_w2b.J0_D.card = 14490 := by rw [fD]; exact R10_w.2.2.2.1
  have hHo : inp10_w2b.JH_out.card = 27488 := by rw [fHo]; exact J10w2b_out_card
  have hHi : inp10_w2b.JH_in.card = 107265 := by rw [fHi]; exact J10w2b_in_card
  have hVo : inp10_w2b.JV_out.card = 27488 := by rw [fVo]; exact J10w2b_out_card
  have hVi : inp10_w2b.JV_in.card = 107265 := by rw [fVi]; exact J10w2b_in_card
  rw [h10N, h10A, h10D, hHo, hHi, hVo, hVi,
      R10_w.1, R10_w.2.1, R10_w.2.2.1, R10_w.2.2.2.1, R10_w.2.2.2.2.1, R10_w.2.2.2.2.2.1, R10_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_het_w2b_def]
  exact hw

private theorem R10A_N_eq_X0_10_w2b : R10A.P .N = X0_10 := by
  rw [R10A_N_eq_R10_N, R10_N_eq_X0_10]

private theorem R10A_AD_eq_X1_10_w2b : R10A.P .A ∪ R10A.P .D = X1_10 := by
  rw [R10A_AD_eq, R10_AD_eq_X1_10]

private theorem R10A_AD_indep_w2b : (strongPowPi C7 10).IsIndepSet ((R10A.P .A ∪ R10A.P .D : Finset _) : Set _) :=
  isIndepSet_union_of_sep (R10A.hindep .A) (R10A.hindep .D) (R10A.hsep .A .D rfl)

private theorem R10A_AD_sep_N_w2b : Sep (strongPowPi C7 10) (R10A.P .A ∪ R10A.P .D) (R10A.P .N) :=
  Sep.union_left (R10A.hsep .A .N rfl) (R10A.hsep .D .N rfl)

private theorem J10w2b_out_sep_R10AN : Sep (strongPowPi C7 10) J10w2b_out (R10A.P .N) := by
  rw [R10A_N_eq_X0_10_w2b, ← R10_N_eq_X0_10]; exact J10w2b_out_sep_R10N

@[irreducible] def inp10A_w2b : HetLeftInput R10A :=
  HetLeftInput.ofSiblingAndParts R10A R10A rfl rfl rfl
    J10w2b_out J10w2b_in (R10A.P .A ∪ R10A.P .D) (R10A.P .N)
    J10w2b_out_indep J10w2b_in_indep J10w2b_out_sep_in J10w2b_out_sep_R10AN
    R10A_AD_indep_w2b (R10A.hindep .N) R10A_AD_sep_N_w2b R10A_AD_sep_N_w2b

theorem inp10A_w2b_fields :
    inp10A_w2b.J0_N = R10A.P .N ∧ inp10A_w2b.J0_A = R10A.P .A ∧ inp10A_w2b.J0_D = R10A.P .D ∧
    inp10A_w2b.JH_out = J10w2b_out ∧ inp10A_w2b.JH_in = J10w2b_in ∧
    inp10A_w2b.JV_out = R10A.P .A ∪ R10A.P .D ∧ inp10A_w2b.JV_in = R10A.P .N := by
  unfold inp10A_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_Ahet_w2b : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10A.hetGao baseR5 inp10A_w2b

theorem R15_Ahet_w2b_def : R15_Ahet_w2b = R10A.hetGao baseR5 inp10A_w2b := by unfold R15_Ahet_w2b; rfl

theorem R15_Ahet_w2b_w :
    R15_Ahet_w2b.w .B = 46990439 ∧ R15_Ahet_w2b.w .N = 35303606 ∧
    R15_Ahet_w2b.w .A = 8180458 ∧ R15_Ahet_w2b.w .D = 5948463 ∧
    R15_Ahet_w2b.w .O = 2504616 ∧ R15_Ahet_w2b.w .H = 2504616 ∧ R15_Ahet_w2b.w .V = 2504616 := by
  have hw := w_hetGao R10A baseR5 inp10A_w2b
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10A_w2b_fields
  have h10N : inp10A_w2b.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_w2b.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_w2b.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hJo : inp10A_w2b.JH_out.card = 27488 := by rw [fHo]; exact J10w2b_out_card
  have hJi : inp10A_w2b.JH_in.card = 107265 := by rw [fHi]; exact J10w2b_in_card
  have hJVo : inp10A_w2b.JV_out.card = 28980 := by
    rw [fVo, Finset.card_union_of_disjoint (R10A.hsep .A .D rfl).disjoint]
    change R10A.w .A + R10A.w .D = 28980
    rw [R10A_w.2.2.1, R10A_w.2.2.2.1]
  have hJVi : inp10A_w2b.JV_in.card = 105709 := by rw [fVi]; exact R10A_w.2.1
  rw [h10N, h10A, h10D, hJo, hJi, hJVo, hJVi,
      R10A_w.1, R10A_w.2.1, R10A_w.2.2.1, R10A_w.2.2.2.1, R10A_w.2.2.2.2.1, R10A_w.2.2.2.2.2.1, R10A_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_Ahet_w2b_def]
  exact hw

theorem R15_Ahet_w2b_sigma_w :
    R15_Ahet_w2b.sigma.w .B = 46990439 ∧ R15_Ahet_w2b.sigma.w .N = 35303606 ∧
    R15_Ahet_w2b.sigma.w .A = 5948463 ∧ R15_Ahet_w2b.sigma.w .D = 8180458 ∧
    R15_Ahet_w2b.sigma.w .O = 2504616 ∧ R15_Ahet_w2b.sigma.w .H = 2504616 ∧ R15_Ahet_w2b.sigma.w .V = 2504616 := by
  have hw := R15_Ahet_w2b_w
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

private theorem R15_Ahet_w2b_N_eq :
    R15_Ahet_w2b.sigma.P .N = prodSet X0_10 (piSet5 tX05) ∪ prodSet J10w2b_out (piSet5 tXH5) ∪
      prodSet X1_10 (piSet5 tXV5) := by
  change R15_Ahet_w2b.P .N = _
  rw [R15_Ahet_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
  have hb := baseR5_P_eq
  have ⟨fN, _, _, fHo, _, fVo, _⟩ := inp10A_w2b_fields
  rw [fN, fHo, fVo, R10A_N_eq_X0_10_w2b, R10A_AD_eq_X1_10_w2b, hb.2.1, hb.2.2.2.1, hb.2.2.1]

private theorem R15_Ahet_w2b_AD_eq :
    R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D =
      prodSet X1_10 (piSet5 tX05) ∪ prodSet J10w2b_in (piSet5 tXH5) ∪ prodSet X0_10 (piSet5 tXV5) := by
  change R15_Ahet_w2b.P .D ∪ R15_Ahet_w2b.P .A = _
  rw [Finset.union_comm, R15_Ahet_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
  have hb := baseR5_P_eq
  have ⟨_, fA, fD, _, fHi, _, fVi⟩ := inp10A_w2b_fields
  rw [fA, fD, fHi, fVi, R10A_N_eq_X0_10_w2b, hb.2.1, hb.2.2.2.1, hb.2.2.1]
  rw [← Finset.union_assoc, Finset.union_right_comm (prodSet (R10A.P .A) (piSet5 tX05)) _ (prodSet (R10A.P .D) (piSet5 tX05)),
      ← prodSet_union_left, R10A_AD_eq_X1_10_w2b]

open Classical in
/-- `4`-bit signature on `Fin 15 → ZMod 7` with `R15_AX` in bits `3,2` and `R15_Ahet_w2b.sigma` in bits `1,0`. -/
noncomputable def sig15Pi_w2b (w : Fin 15 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 15) (R15_AX.P .N) w then 8 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) w then 4 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) w then 1 else 0)

private theorem idx15_bit_eq_w2b (a3 a2 a1 a0 b2 b1 b0 : Prop)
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

theorem idx15OfBits_eq_sig15Pi_w2b (z : Fin 10 → ZMod 7) (x : Fin 5 → ZMod 7) :
    idx15OfBits (sig10Pi_w2b z) (sig5_3Pi x) = sig15Pi_w2b ((strongProdIsoAdd C7 10 5) (z, x)) := by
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
  have hv0 : inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) J10w2b_out z ∧ inNbr (strongPowPi C7 5) (piSet5 tXH5) x) ∨
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tXV5) x) := by
    rw [R15_Ahet_w2b_N_eq, inNbr_union, inNbr_union,
        inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        or_assoc]
  have hv1 : inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D)
        ((strongProdIsoAdd C7 10 5) (z, x)) ↔
      (inNbr (strongPowPi C7 10) X1_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x) ∨
      (inNbr (strongPowPi C7 10) J10w2b_in z ∧ inNbr (strongPowPi C7 5) (piSet5 tXH5) x) ∨
      (inNbr (strongPowPi C7 10) X0_10 z ∧ inNbr (strongPowPi C7 5) (piSet5 tXV5) x) := by
    rw [R15_Ahet_w2b_AD_eq, inNbr_union, inNbr_union,
        inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),
        or_assoc]
  dsimp only [sig15Pi_w2b]
  rw [ite_congr (propext hu0) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hu1) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hv0) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext hv1) (fun _ => rfl) (fun _ => rfl)]
  dsimp only [sig10Pi_w2b, sig5_3Pi]
  convert idx15_bit_eq_w2b _ _ _ _ _ _ _

theorem eval_lift15_prod_w2b {A : Finset (Fin 10 → ZMod 7)} {t5 : Trie7 5} {d16 d5t : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig10Pi_w2b z) = vec16Eval d16 h)
    (hd5 : dist5_3List t5 = d5t)
    (h0 : d5t.v8 = 0 ∧ d5t.v9 = 0 ∧ d5t.v10 = 0 ∧ d5t.v11 = 0 ∧
          d5t.v12 = 0 ∧ d5t.v13 = 0 ∧ d5t.v14 = 0 ∧ d5t.v15 = 0)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A (piSet5 t5), g (sig15Pi_w2b w) = vec16Eval (lift15 d16 d5t) g := by
  rw [prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ piSet5 t5, g (sig15Pi_w2b ((strongProdIsoAdd C7 10 5).toEquiv (z, x))) =
      vec16Eval d5t fun s5 => g (idx15OfBits (sig10Pi_w2b z) s5) := by
    intro z
    have hs : ∀ x, g (sig15Pi_w2b ((strongProdIsoAdd C7 10 5).toEquiv (z, x))) =
        g (idx15OfBits (sig10Pi_w2b z) (sig5_3Pi x)) := fun x => congrArg g (idx15OfBits_eq_sig15Pi_w2b z x).symm
    simp_rw [hs]
    rw [← eval_dist5_3List_pi t5 (fun s5 => g (idx15OfBits (sig10Pi_w2b z) s5)), hd5]
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact (hA (fun s10 => vec16Eval d5t fun s5 => g (idx15OfBits s10 s5))).trans
    (eval_lift15_vec16 d16 d5t h0 g).symm

private theorem d5_TB5_hi_w2b : d5_TB5_val.v8 = 0 ∧ d5_TB5_val.v9 = 0 ∧ d5_TB5_val.v10 = 0 ∧ d5_TB5_val.v11 = 0 ∧
    d5_TB5_val.v12 = 0 ∧ d5_TB5_val.v13 = 0 ∧ d5_TB5_val.v14 = 0 ∧ d5_TB5_val.v15 = 0 := by decide
private theorem d5_TS5_hi_w2b : d5_TS5_val.v8 = 0 ∧ d5_TS5_val.v9 = 0 ∧ d5_TS5_val.v10 = 0 ∧ d5_TS5_val.v11 = 0 ∧
    d5_TS5_val.v12 = 0 ∧ d5_TS5_val.v13 = 0 ∧ d5_TS5_val.v14 = 0 ∧ d5_TS5_val.v15 = 0 := by decide
private theorem d5_TPH5_hi_w2b : d5_TPH5_val.v8 = 0 ∧ d5_TPH5_val.v9 = 0 ∧ d5_TPH5_val.v10 = 0 ∧ d5_TPH5_val.v11 = 0 ∧
    d5_TPH5_val.v12 = 0 ∧ d5_TPH5_val.v13 = 0 ∧ d5_TPH5_val.v14 = 0 ∧ d5_TPH5_val.v15 = 0 := by decide
private theorem d5_TPV5_hi_w2b : d5_TPV5_val.v8 = 0 ∧ d5_TPV5_val.v9 = 0 ∧ d5_TPV5_val.v10 = 0 ∧ d5_TPV5_val.v11 = 0 ∧
    d5_TPV5_val.v12 = 0 ∧ d5_TPV5_val.v13 = 0 ∧ d5_TPV5_val.v14 = 0 ∧ d5_TPV5_val.v15 = 0 := by decide
private theorem d5_TX05_hi_w2b : d5_TX05_val.v8 = 0 ∧ d5_TX05_val.v9 = 0 ∧ d5_TX05_val.v10 = 0 ∧ d5_TX05_val.v11 = 0 ∧
    d5_TX05_val.v12 = 0 ∧ d5_TX05_val.v13 = 0 ∧ d5_TX05_val.v14 = 0 ∧ d5_TX05_val.v15 = 0 := by decide
private theorem d5_TXH5_hi_w2b : d5_TXH5_val.v8 = 0 ∧ d5_TXH5_val.v9 = 0 ∧ d5_TXH5_val.v10 = 0 ∧ d5_TXH5_val.v11 = 0 ∧
    d5_TXH5_val.v12 = 0 ∧ d5_TXH5_val.v13 = 0 ∧ d5_TXH5_val.v14 = 0 ∧ d5_TXH5_val.v15 = 0 := by decide
private theorem d5_TXV5_hi_w2b : d5_TXV5_val.v8 = 0 ∧ d5_TXV5_val.v9 = 0 ∧ d5_TXV5_val.v10 = 0 ∧ d5_TXV5_val.v11 = 0 ∧
    d5_TXV5_val.v12 = 0 ∧ d5_TXV5_val.v13 = 0 ∧ d5_TXV5_val.v14 = 0 ∧ d5_TXV5_val.v15 = 0 := by decide
private theorem d5_TX15_hi_w2b : d5_TX15_val.v8 = 0 ∧ d5_TX15_val.v9 = 0 ∧ d5_TX15_val.v10 = 0 ∧ d5_TX15_val.v11 = 0 ∧
    d5_TX15_val.v12 = 0 ∧ d5_TX15_val.v13 = 0 ∧ d5_TX15_val.v14 = 0 ∧ d5_TX15_val.v15 = 0 := by decide

private theorem R15_het_w2b_P_BOHV_eq :
    R15_het_w2b.P .B = prodSet (R10.P .B) (baseR5.P .B) ∪ prodSet (R10.P .H) (baseR5.P .D) ∪
        prodSet (R10.P .V) (baseR5.P .A) ∪ prodSet (R10.P .D) (baseR5.P .V) ∪
        prodSet (R10.P .A) (baseR5.P .H) ∧
    R15_het_w2b.P .O = prodSet (R10.P .O) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .O) ∧
    R15_het_w2b.P .H = prodSet (R10.P .H) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .V) ∧
    R15_het_w2b.P .V = prodSet (R10.P .V) (baseR5.P .N) ∪ prodSet (R10.P .N) (baseR5.P .H) := by
  rw [R15_het_w2b_def]
  simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b, inp10_w2b_fields]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T15_w2b_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .B), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TB_val g := by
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
  rw [R15_het_w2b_P_BOHV_eq.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.1, hb.2.2.2.1, hb.2.2.1, hb.2.2.2.2.2.2, hb.2.2.2.2.2.1]
  change _ = vec16Eval d15_w2b_TB_val g
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  have mTB : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tB5) = piSet5 tTB5 := piSet5_map_T5 tTB5_map_ok tTB5_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  rw [mTB, mTXH, mTXV, mTPV, mTPH]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_B d5_TB5_val_eq d5_TB5_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_H d5_TXH5_val_eq d5_TXH5_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_V d5_TXV5_val_eq d5_TXV5_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_D d5_TPV5_val_eq d5_TPV5_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_A d5_TPH5_val_eq d5_TPH5_hi_w2b g,
      ← d15_w2b_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T15_w2b_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .O), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TS_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .O) (Or.inl (R10.hsep .O .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTS : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tS5) = piSet5 tTS5 := piSet5_map_T5 tTS5_map_ok tTS5_card_eq
  rw [mTX0, mTS]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_O d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_TS5_val_eq d5_TS5_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TS_val_eq]

theorem sum_T15_w2b_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .H), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .V) (Or.inl (R10.hsep .H .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.2]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTPV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPV5) = piSet5 tTPV5 := piSet5_map_T5 tTPV5_map_ok tTPV5_card_eq
  rw [mTX0, mTPV]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_H d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_TPV5_val_eq d5_TPV5_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TPH_val_eq]

theorem sum_T15_w2b_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .V), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := baseR5.P .H) (Or.inl (R10.hsep .V .N rfl))).disjoint
  rw [R15_het_w2b_P_BOHV_eq.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  have hb := baseR5_P_eq
  rw [hb.2.1, hb.2.2.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTPH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tPH5) = piSet5 tTPH5 := piSet5_map_T5 tTPH5_map_ok tTPH5_card_eq
  rw [mTX0, mTPH]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_V d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_P_N d5_TPH5_val_eq d5_TPH5_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TPV_val_eq]

theorem sum_T15_w2b_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .N), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TX0_val g := by
  have h12 := (prodSet_sep (B₁ := baseR5.P .N) (B₂ := piSet5 tX15) (Or.inl J10w2b_out_sep_R10N.symm)).disjoint
  have hAD5 : baseR5.P .A ∪ baseR5.P .D = piSet5 tX15 := by
    rw [baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hN : R15_het_w2b.P .N = prodSet (R10.P .N) (baseR5.P .N) ∪ prodSet J10w2b_out (piSet5 tX15) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
    have ⟨fN, _, _, fHo, _, fVo, _⟩ := inp10_w2b_fields
    rw [fN, fHo, fVo, Finset.union_assoc, ← prodSet_union_right, Finset.union_comm (baseR5.P .D), hAD5]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTX1 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX15) = piSet5 tTX15 := piSet5_map_T5 tTX15_map_ok tTX15_card_eq
  rw [mTX0, mTX1]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_N d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_out d5_TX15_val_eq d5_TX15_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TX0_val_eq]

theorem sum_T15_w2b_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .D), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TXH_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .D) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .A rfl))).disjoint
  have hD : R15_het_w2b.P .D = prodSet (R10.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
    have ⟨_, _, fD, _, _, _, fVi⟩ := inp10_w2b_fields
    rw [fD, fVi]
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXV : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXV5) = piSet5 tTXV5 := piSet5_map_T5 tTXV5_map_ok tTXV5_card_eq
  rw [mTX0, mTXV]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_D d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_TXV5_val_eq d5_TXV5_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TXH_val_eq]

theorem sum_T15_w2b_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .A), g (sig15Pi_w2b w) = vec16Eval d15_w2b_TXV_val g := by
  have h12 := (prodSet_sep (A₁ := R10.P .A) (A₂ := J10w2b_in) (Or.inr (baseR5.hsep .N .D rfl))).disjoint
  have hA : R15_het_w2b.P .A = prodSet (R10.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) := by
    rw [R15_het_w2b_def]
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
    have ⟨_, fA, _, _, fHi, _, _⟩ := inp10_w2b_fields
    rw [fA, fHi]
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12), baseR5_P_eq.2.1, baseR5_P_eq.2.2.2.1]
  simp only [T15_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  have mTX0 : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tX05) = piSet5 tTX05 := piSet5_map_T5 tTX05_map_ok tTX05_card_eq
  have mTXH : Finset.map T5_pi_iso.toRelEmbedding.toEmbedding (piSet5 tXH5) = piSet5 tTXH5 := piSet5_map_T5 tTXH5_map_ok tTXH5_card_eq
  rw [mTX0, mTXH]
  rw [eval_lift15_prod_w2b sum_T10_w2b_P_A d5_TX05_val_eq d5_TX05_hi_w2b g,
      eval_lift15_prod_w2b sum_T10_w2b_J10_in d5_TXH5_val_eq d5_TXH5_hi_w2b g,
      ← vec16Eval_add, d15_w2b_TXV_val_eq]

/-! ### Section 2: `R30L_w2b`, `R30_w2b`, `R45L_w2b`, `R45w2b`, `J30_w2b`, and `J45_w2b` -/

@[irreducible] def R30L_w2b : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R15_AX R15_Ahet_w2b.sigma

theorem R30L_w2b_def : R30L_w2b = s2aProd R15_AX R15_Ahet_w2b.sigma := by unfold R30L_w2b; rfl

theorem R30L_w2b_w :
    R30L_w2b.w .B = 2278775073866497 ∧ R30L_w2b.w .N = 1446768903083453 ∧
    R30L_w2b.w .A = 576488425905496 ∧ R30L_w2b.w .D = 420235140891852 ∧
    R30L_w2b.w .O = 176941111954464 ∧ R30L_w2b.w .H = 176941111954464 ∧ R30L_w2b.w .V = 176941111954464 := by
  have hw := w_s2aProd R15_AX R15_Ahet_w2b.sigma
  have h1 := R15_AX_w
  have h2 := R15_Ahet_w2b_sigma_w
  rw [h1.1, h1.2.1, h1.2.2.1, h1.2.2.2.1, h1.2.2.2.2.1, h1.2.2.2.2.2.1, h1.2.2.2.2.2.2,
      h2.1, h2.2.1, h2.2.2.1, h2.2.2.2.1, h2.2.2.2.2.1, h2.2.2.2.2.2.1, h2.2.2.2.2.2.2] at hw
  rw [R30L_w2b_def]
  exact hw

theorem R30L_w2b_N_eq :
    R30L_w2b.P .N = prodSet (R15_AX.P .N) (R15_Ahet_w2b.sigma.P .N) ∪
      prodSet (R15_AX.P .A ∪ R15_AX.P .D) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) := by
  rw [R30L_w2b_def]; exact (R10_P_map_prodSet R15_AX R15_Ahet_w2b.sigma).1

theorem R30L_w2b_AD_eq :
    R30L_w2b.P .A ∪ R30L_w2b.P .D =
      prodSet (R15_AX.P .A ∪ R15_AX.P .D) (R15_Ahet_w2b.sigma.P .N) ∪
      prodSet (R15_AX.P .N) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) := by
  rw [R30L_w2b_def, (R10_P_map_prodSet R15_AX R15_Ahet_w2b.sigma).2.1,
      (R10_P_map_prodSet R15_AX R15_Ahet_w2b.sigma).2.2]
  rw [prodSet_union_left, prodSet_union_right]
  ext x; simp [Finset.mem_union]; tauto

open Classical in
noncomputable def sig30Pi_w2b (w : Fin 30 → ZMod 7) : ℕ :=
  (if inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w then 2 else 0) +
  (if inNbr (strongPowPi C7 30) (R30L_w2b.P .A ∪ R30L_w2b.P .D) w then 1 else 0)

theorem sig30Pi_w2b_lt (w : Fin 30 → ZMod 7) : sig30Pi_w2b w < 4 := by
  dsimp only [sig30Pi_w2b]; split_ifs <;> omega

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

theorem idx30Of4_eq_sig30Pi_w2b (z x : Fin 15 → ZMod 7) :
    J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) (sig15Pi_w2b x &&& 3) =
      sig30Pi_w2b ((strongProdIsoAdd C7 15 15) (z, x)) := by
  classical
  have hn : inNbr (strongPowPi C7 30) (R30L_w2b.P .N) ((strongProdIsoAdd C7 15 15) (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) x) := by
    rw [R30L_w2b_N_eq, inNbr_union]
    change inNbr (strongPowPi C7 (15 + 15)) _ _ ∨ inNbr (strongPowPi C7 (15 + 15)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  have had : inNbr (strongPowPi C7 30) (R30L_w2b.P .A ∪ R30L_w2b.P .D)
        ((strongProdIsoAdd C7 15 15) (z, x)) ↔
      (inNbr (strongPowPi C7 15) (R15_AX.P .A ∪ R15_AX.P .D) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .N) x) ∨
      (inNbr (strongPowPi C7 15) (R15_AX.P .N) z ∧
       inNbr (strongPowPi C7 15) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) x) := by
    rw [R30L_w2b_AD_eq, inNbr_union]
    change inNbr (strongPowPi C7 (15 + 15)) _ _ ∨ inNbr (strongPowPi C7 (15 + 15)) _ _ ↔ _
    rw [inNbr_prodSet, inNbr_prodSet]
  dsimp only [sig30Pi_w2b, sig15Pi_w2b]
  rw [ite_congr (propext hn) (fun _ => rfl) (fun _ => rfl),
      ite_congr (propext had) (fun _ => rfl) (fun _ => rfl)]
  exact idx30Of4_bit_eq _ _ _ _ _ _ _ _

theorem eval_conv4_prod_w2b {A B : Finset (Fin 15 → ZMod 7)} {dA dB : Vec16}
    (hA : ∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig15Pi_w2b z) = vec16Eval dA h)
    (hB : ∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig15Pi_w2b x) = vec16Eval dB h)
    (g : ℕ → ℕ) :
    ∑ w ∈ prodSet A B, g (sig30Pi_w2b w) = vec16Eval (J10ppData.conv4 dA dB) g := by
  rw [eval_conv4_pp, prodSet_def, Finset.sum_map, Finset.sum_product]
  simp only [Equiv.toEmbedding_apply]
  have h1 : ∀ z, ∑ x ∈ B, g (sig30Pi_w2b ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
      vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) (sR &&& 3)) := by
    intro z
    have hs : ∀ x, g (sig30Pi_w2b ((strongProdIsoAdd C7 15 15).toEquiv (z, x))) =
        g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) (sig15Pi_w2b x &&& 3)) :=
      fun x => congrArg g (idx30Of4_eq_sig30Pi_w2b z x).symm
    simp_rw [hs]
    exact hB fun sR => g (J10ppData.idx30Of4 ((sig15Pi_w2b z >>> 2) &&& 3) (sR &&& 3))
  rw [Finset.sum_congr rfl fun z _ => h1 z]
  exact hA fun sL => vec16Eval dB fun sR => g (J10ppData.idx30Of4 ((sL >>> 2) &&& 3) (sR &&& 3))

@[irreducible] def R30_w2b : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  s2aProd R15_het_w2b R15_het_w2b

theorem R30_w2b_def : R30_w2b = s2aProd R15_het_w2b R15_het_w2b := by unfold R30_w2b; rfl

theorem R30_w2b_w :
    R30_w2b.w .B = 2279024493546241 ∧ R30_w2b.w .N = 1444806524461789 ∧
    R30_w2b.w .A = 499444211264130 ∧ R30_w2b.w .D = 499444211264130 ∧
    R30_w2b.w .O = 176701951181856 ∧ R30_w2b.w .H = 176701951181856 ∧ R30_w2b.w .V = 176701951181856 := by
  have hw := w_s2aProd R15_het_w2b R15_het_w2b
  have h15 := R15_het_w2b_w
  rw [h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R30_w2b_def]
  exact hw

private theorem R30_w2b_P_BOHV_eq :
    R30_w2b.P .B = prodSet (R15_het_w2b.P .B) (R15_het_w2b.P .B) ∪ prodSet (R15_het_w2b.P .H) (R15_het_w2b.P .D) ∪
        prodSet (R15_het_w2b.P .V) (R15_het_w2b.P .A) ∪ prodSet (R15_het_w2b.P .D) (R15_het_w2b.P .V) ∪
        prodSet (R15_het_w2b.P .A) (R15_het_w2b.P .H) ∧
    R30_w2b.P .O = prodSet (R15_het_w2b.P .O) (R15_het_w2b.P .N) ∪ prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .O) ∧
    R30_w2b.P .H = prodSet (R15_het_w2b.P .H) (R15_het_w2b.P .N) ∪ prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .V) ∧
    R30_w2b.P .V = prodSet (R15_het_w2b.P .V) (R15_het_w2b.P .N) ∪ prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .H) := by
  rw [R30_w2b_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
  exact ⟨trivial, trivial, trivial, trivial⟩

theorem sum_T30_w2b_P_B (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .B), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TB_val g := by
  have s15 := R15_het_w2b.hsep
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .D) (Or.inl (s15 .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .A) (Or.inl (s15 .B .V rfl)))
    (prodSet_sep (A₁ := R15_het_w2b.P .H) (A₂ := R15_het_w2b.P .V) (Or.inr (s15 .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_het_w2b.P .B) (A₂ := R15_het_w2b.P .D) (Or.inr (s15 .B .V rfl)))
    (prodSet_sep (A₁ := R15_het_w2b.P .H) (A₂ := R15_het_w2b.P .D) (Or.inr (s15 .D .V rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .A) (B₂ := R15_het_w2b.P .V) (Or.inl (s15 .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R15_het_w2b.P .B) (A₂ := R15_het_w2b.P .A) (Or.inr (s15 .B .H rfl)))
    (prodSet_sep (B₁ := R15_het_w2b.P .D) (B₂ := R15_het_w2b.P .H) (Or.inl (s15 .H .A rfl))))
    (prodSet_sep (A₁ := R15_het_w2b.P .V) (A₂ := R15_het_w2b.P .A) (Or.inr (s15 .A .H rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .V) (B₂ := R15_het_w2b.P .H) (Or.inl (s15 .D .A rfl)))).disjoint
  rw [R30_w2b_P_BOHV_eq.1]
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12345),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h1234),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h123),
      Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  change _ = vec16Eval d30_w2b_TB_val g
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso, prodSet_map_iso]
  rw [eval_conv4_prod_w2b sum_T15_w2b_P_B sum_T15_w2b_P_B g,
      eval_conv4_prod_w2b sum_T15_w2b_P_H sum_T15_w2b_P_D g,
      eval_conv4_prod_w2b sum_T15_w2b_P_V sum_T15_w2b_P_A g,
      eval_conv4_prod_w2b sum_T15_w2b_P_D sum_T15_w2b_P_V g,
      eval_conv4_prod_w2b sum_T15_w2b_P_A sum_T15_w2b_P_H g,
      ← d30_w2b_TB_val_eq]
  simp only [vec16Eval_add]; ring

theorem sum_T30_w2b_P_O (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .O), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TS_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .O) (Or.inl (R15_het_w2b.hsep .O .N rfl))).disjoint
  rw [R30_w2b_P_BOHV_eq.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_w2b sum_T15_w2b_P_O sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_O g,
      ← vec16Eval_add, d30_w2b_TS_val_eq]

theorem sum_T30_w2b_P_H (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .H), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TPH_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .V) (Or.inl (R15_het_w2b.hsep .H .N rfl))).disjoint
  rw [R30_w2b_P_BOHV_eq.2.2.1, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_w2b sum_T15_w2b_P_H sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_V g,
      ← vec16Eval_add, d30_w2b_TPH_val_eq]

theorem sum_T30_w2b_P_V (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .V), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TPV_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .H) (Or.inl (R15_het_w2b.hsep .V .N rfl))).disjoint
  rw [R30_w2b_P_BOHV_eq.2.2.2, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_w2b sum_T15_w2b_P_V sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_H g,
      ← vec16Eval_add, d30_w2b_TPV_val_eq]

theorem sum_T30_w2b_P_D (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .D), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TXH_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .A) (Or.inl (R15_het_w2b.hsep .D .N rfl))).disjoint
  have hD : R30_w2b.P .D = prodSet (R15_het_w2b.P .D) (R15_het_w2b.P .N) ∪ prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .A) := by
    rw [R30_w2b_def]; exact (R10_P_map_prodSet R15_het_w2b R15_het_w2b).2.2
  rw [hD, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_w2b sum_T15_w2b_P_D sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_A g,
      ← vec16Eval_add, d30_w2b_TXH_val_eq]

theorem sum_T30_w2b_P_A (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .A), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TXV_val g := by
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .D) (Or.inl (R15_het_w2b.hsep .A .N rfl))).disjoint
  have hA : R30_w2b.P .A = prodSet (R15_het_w2b.P .A) (R15_het_w2b.P .N) ∪ prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .D) := by
    rw [R30_w2b_def]; exact (R10_P_map_prodSet R15_het_w2b R15_het_w2b).2.1
  rw [hA, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso,
      eval_conv4_prod_w2b sum_T15_w2b_P_A sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_D g,
      ← vec16Eval_add, d30_w2b_TXV_val_eq]

theorem sum_T30_w2b_P_N (g : ℕ → ℕ) :
    ∑ w ∈ Finset.map T30_pi_iso.toRelEmbedding.toEmbedding (R30_w2b.P .N), g (sig30Pi_w2b w) = vec16Eval d30_w2b_TX0_val g := by
  have hAD_sep_N : Sep (strongPowPi C7 15) (R15_het_w2b.P .A ∪ R15_het_w2b.P .D) (R15_het_w2b.P .N) :=
    Sep.union_left (R15_het_w2b.hsep .A .N rfl) (R15_het_w2b.hsep .D .N rfl)
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .A ∪ R15_het_w2b.P .D) (Or.inl hAD_sep_N.symm)).disjoint
  have hN : R30_w2b.P .N = prodSet (R15_het_w2b.P .N) (R15_het_w2b.P .N) ∪
      prodSet (R15_het_w2b.P .A ∪ R15_het_w2b.P .D) (R15_het_w2b.P .A ∪ R15_het_w2b.P .D) := by
    rw [R30_w2b_def]; exact (R10_P_map_prodSet R15_het_w2b R15_het_w2b).1
  have hsum_AD : ∀ h : ℕ → ℕ,
      ∑ w ∈ Finset.map T15_pi_iso.toRelEmbedding.toEmbedding (R15_het_w2b.P .A ∪ R15_het_w2b.P .D), h (sig15Pi_w2b w) =
        vec16Eval (d15_w2b_TXH_val.add d15_w2b_TXV_val) h := by
    intro h
    rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R15_het_w2b.hsep .A .D rfl).disjoint),
        sum_T15_w2b_P_A, sum_T15_w2b_P_D, vec16Eval_add, Nat.add_comm]
  rw [hN, Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr h12)]
  simp only [T30_pi_iso]
  rw [prodSet_map_iso, prodSet_map_iso]
  rw [eval_conv4_prod_w2b sum_T15_w2b_P_N sum_T15_w2b_P_N g,
      eval_conv4_prod_w2b hsum_AD hsum_AD g, ← vec16Eval_add, d30_w2b_TX0_val_eq]

private theorem avoid45_bit_eq_w2b (a1 a0 b3 b2 b1 b0 : Prop)
    [Decidable a1] [Decidable a0] [Decidable b3] [Decidable b2] [Decidable b1] [Decidable b0] :
    (((((if a1 then 2 else 0) + (if a0 then 1 else 0)) >>> 1 &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) >>> 1 &&& 1) |||
      (((if a1 then 2 else 0) + (if a0 then 1 else 0)) &&& 1) &&&
      (((if b3 then 8 else 0) + (if b2 then 4 else 0) + (if b1 then 2 else 0) + (if b0 then 1 else 0)) &&& 1)) == 0) = true ↔
      ¬((a1 ∧ b1) ∨ (a0 ∧ b0)) := by
  by_cases ha1 : a1 <;> by_cases ha0 : a0 <;>
    by_cases hb3 : b3 <;> by_cases hb2 : b2 <;> by_cases hb1 : b1 <;> by_cases hb0 : b0 <;>
    simp [ha1, ha0, hb3, hb2, hb1, hb0]

@[irreducible] def R45L_w2b : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30L_w2b R15_Ahet_w2b.sigma

theorem R45L_w2b_def : R45L_w2b = s2aProd R30L_w2b R15_Ahet_w2b.sigma := by unfold R45L_w2b; rfl

theorem R45L_w2b_N_eq :
    R45L_w2b.P .N = prodSet (R30L_w2b.P .N) (R15_Ahet_w2b.sigma.P .N) ∪
      prodSet (R30L_w2b.P .A ∪ R30L_w2b.P .D) (R15_Ahet_w2b.sigma.P .A ∪ R15_Ahet_w2b.sigma.P .D) := by
  rw [R45L_w2b_def]; exact (R10_P_map_prodSet R30L_w2b R15_Ahet_w2b.sigma).1

theorem R45L_w2b_w :
    R45L_w2b.w .B = 112077037888678605433895 ∧ R45L_w2b.w .N = 65158787861628362733026 ∧
    R45L_w2b.w .A = 32187352499108081780050 ∧ R45L_w2b.w .D = 23441867130942937701051 ∧
    R45L_w2b.w .O = 9870259844607552716232 ∧ R45L_w2b.w .H = 9870259844607552716232 ∧
    R45L_w2b.w .V = 9870259844607552716232 := by
  have hw := w_s2aProd R30L_w2b R15_Ahet_w2b.sigma
  have h30 := R30L_w2b_w
  have h15 := R15_Ahet_w2b_sigma_w
  rw [h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R45L_w2b_def]
  exact hw

@[irreducible] def R45w2b : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  s2aProd R30_w2b R15_het_w2b

theorem R45w2b_def : R45w2b = s2aProd R30_w2b R15_het_w2b := by unfold R45w2b; rfl

theorem R45w2b_w :
    R45w2b.w .B = 112096025294048612286119 ∧ R45w2b.w .N = 65108669657512949402662 ∧
    R45w2b.w .A = 27303739059733499920575 ∧ R45w2b.w .D = 28388579262658256500170 ∧
    R45w2b.w .O = 9851892455114763436872 ∧ R45w2b.w .H = 9851892455114763436872 ∧
    R45w2b.w .V = 9851892455114763436872 := by
  have hw := w_s2aProd R30_w2b R15_het_w2b
  have h30 := R30_w2b_w
  have h15 := R15_het_w2b_w
  rw [h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
  rw [R45w2b_def]
  exact hw

private theorem R45w2b_P_BO_eq :
    R45w2b.P .B = prodSet (R30_w2b.P .B) (R15_het_w2b.P .B) ∪ prodSet (R30_w2b.P .H) (R15_het_w2b.P .D) ∪
        prodSet (R30_w2b.P .V) (R15_het_w2b.P .A) ∪ prodSet (R30_w2b.P .D) (R15_het_w2b.P .V) ∪
        prodSet (R30_w2b.P .A) (R15_het_w2b.P .H) ∧
    R45w2b.P .O = prodSet (R30_w2b.P .O) (R15_het_w2b.P .N) ∪ prodSet (R30_w2b.P .N) (R15_het_w2b.P .O) := by
  rw [R45w2b_def]
  simp only [s2aProd, Realisation.mapIso, s2aFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
  exact ⟨trivial, trivial⟩

@[irreducible] def J45_w2b : Finset (Fin 45 → ZMod 7) :=
  (R45w2b.P .B ∪ R45w2b.P .O).map T45_pp_iso.toEquiv.toEmbedding

theorem J45_w2b_def : J45_w2b = (R45w2b.P .B ∪ R45w2b.P .O).map T45_pp_iso.toEquiv.toEmbedding := by
  unfold J45_w2b; rfl

theorem J45_w2b_indep : (strongPowPi C7 45).IsIndepSet (J45_w2b : Set (Fin 45 → ZMod 7)) := by
  rw [J45_w2b_def]
  exact isIndepSet_map_iso T45_pp_iso
    (isIndepSet_union_of_sep (R45w2b.hindep .B) (R45w2b.hindep .O) (R45w2b.hsep .B .O rfl))

theorem J45_w2b_card : J45_w2b.card = 121947917749163375722991 := by
  rw [J45_w2b_def, Finset.card_map, Finset.card_union_of_disjoint (R45w2b.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R45w2b_w.1, R45w2b_w.2.2.2.2.1]

open Classical in
noncomputable def J45_w2b_out : Finset (Fin 45 → ZMod 7) :=
  J45_w2b.filter fun w => ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J45_w2b_in : Finset (Fin 45 → ZMod 7) :=
  J45_w2b \ J45_w2b_out

open Classical in
theorem J45_w2b_out_indep : (strongPowPi C7 45).IsIndepSet (J45_w2b_out : Set (Fin 45 → ZMod 7)) :=
  isIndepSet_subset J45_w2b_indep (Finset.filter_subset _ _)

open Classical in
theorem J45_w2b_in_indep : (strongPowPi C7 45).IsIndepSet (J45_w2b_in : Set (Fin 45 → ZMod 7)) := by
  unfold J45_w2b_in
  exact isIndepSet_subset J45_w2b_indep Finset.sdiff_subset

open Classical in
theorem J45_w2b_out_sep_in : Sep (strongPowPi C7 45) J45_w2b_out J45_w2b_in := by
  unfold J45_w2b_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J45_w2b_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J45_w2b_out_sep_R45LN : Sep (strongPowPi C7 45) J45_w2b_out (R45L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]
  intro w hw
  exact (Finset.mem_filter.mp hw).2

theorem J45_w2b_out_card : J45_w2b_out.card = 44533437908687626600716 := by
  classical
  rw [J45_w2b_out, Finset.card_filter, J45_w2b_def, Finset.map_union,
      Finset.sum_union ((Finset.disjoint_map _).mpr (R45w2b.hsep .B .O rfl).disjoint)]
  have sL := R30_w2b.hsep; have sR := R15_het_w2b.hsep
  have h12 := (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .D) (Or.inl (sL .B .H rfl))).disjoint
  have h123 := (Sep.union_left
    (prodSet_sep (B₁ := R15_het_w2b.P .B) (B₂ := R15_het_w2b.P .A) (Or.inl (sL .B .V rfl)))
    (prodSet_sep (A₁ := R30_w2b.P .H) (A₂ := R30_w2b.P .V) (Or.inr (sR .D .A rfl)))).disjoint
  have h1234 := (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R30_w2b.P .B) (A₂ := R30_w2b.P .D) (Or.inr (sR .B .V rfl)))
    (prodSet_sep (A₁ := R30_w2b.P .H) (A₂ := R30_w2b.P .D) (Or.inr (sR .D .V rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .A) (B₂ := R15_het_w2b.P .V) (Or.inl (sL .V .D rfl)))).disjoint
  have h12345 := (Sep.union_left (Sep.union_left (Sep.union_left
    (prodSet_sep (A₁ := R30_w2b.P .B) (A₂ := R30_w2b.P .A) (Or.inr (sR .B .H rfl)))
    (prodSet_sep (B₁ := R15_het_w2b.P .D) (B₂ := R15_het_w2b.P .H) (Or.inl (sL .H .A rfl))))
    (prodSet_sep (A₁ := R30_w2b.P .V) (A₂ := R30_w2b.P .A) (Or.inr (sR .A .H rfl))))
    (prodSet_sep (B₁ := R15_het_w2b.P .V) (B₂ := R15_het_w2b.P .H) (Or.inl (sL .D .A rfl)))).disjoint
  have hO12 := (prodSet_sep (B₁ := R15_het_w2b.P .N) (B₂ := R15_het_w2b.P .O) (Or.inl (sL .O .N rfl))).disjoint
  rw [R45w2b_P_BO_eq.1, R45w2b_P_BO_eq.2]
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
      (∀ h : ℕ → ℕ, ∑ z ∈ A, h (sig30Pi_w2b z) = vec16Eval dA h) →
      (∀ h : ℕ → ℕ, ∑ x ∈ B, h (sig15Pi_w2b x) = vec16Eval dB h) →
      ∑ w ∈ prodSet A B, (if ¬inNbr (strongPowPi C7 45) (R45L_w2b.P .N) w then 1 else 0) =
        J10ppData.countAvoid45 dA dB := by
    intro A B dA dB hA hB
    rw [prodSet_def, Finset.sum_map, Finset.sum_product, countAvoid45_eq_pp]
    simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]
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
      exact ite_congr (propext (avoid45_bit_eq_w2b _ _ _ _ _ _)) (fun _ => rfl) (fun _ => rfl)
    simp_rw [hbit]
    have hinner : ∀ z, ∑ x ∈ B, (if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sig15Pi_w2b x >>> 1 &&& 1) |||
        sig30Pi_w2b z &&& 1 &&& (sig15Pi_w2b x &&& 1)) == 0) = true then 1 else 0) =
        if sig30Pi_w2b z < 4 then vec16Eval dB (fun sR =>
          if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
               sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0 := by
      intro z
      rw [if_pos (sig30Pi_w2b_lt z)]
      exact hB fun sR =>
        if ((sig30Pi_w2b z >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             sig30Pi_w2b z &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0
    rw [Finset.sum_congr rfl fun z _ => hinner z]
    exact hA fun u =>
      if u < 4 then vec16Eval dB (fun sR =>
        if ((u >>> 1 &&& 1 &&& (sR >>> 1 &&& 1) |||
             u &&& 1 &&& (sR &&& 1)) == 0) = true then 1 else 0) else 0
  have h15B := sum_T15_w2b_P_B; have h15O := sum_T15_w2b_P_O; have h15H := sum_T15_w2b_P_H
  have h15V := sum_T15_w2b_P_V; have h15N := sum_T15_w2b_P_N; have h15D := sum_T15_w2b_P_D; have h15A := sum_T15_w2b_P_A
  have h30B := sum_T30_w2b_P_B; have h30O := sum_T30_w2b_P_O; have h30H := sum_T30_w2b_P_H
  have h30V := sum_T30_w2b_P_V; have h30N := sum_T30_w2b_P_N; have h30D := sum_T30_w2b_P_D; have h30A := sum_T30_w2b_P_A
  rw [hprod_sum h30B h15B, hprod_sum h30H h15D, hprod_sum h30V h15A, hprod_sum h30D h15V, hprod_sum h30A h15H,
      hprod_sum h30O h15N, hprod_sum h30N h15O]
  rw [c5_w2b_0_val_eq, c5_w2b_2_val_eq, c5_w2b_3_val_eq, c5_w2b_5_val_eq, c5_w2b_6_val_eq, c5_w2b_1_val_eq, c5_w2b_4_val_eq]
  rw [← c5_w2b_exact_val_eq]
  ac_rfl

theorem J45_w2b_in_card : J45_w2b_in.card = 77414479840475749122275 := by
  classical
  unfold J45_w2b_in
  rw [Finset.card_sdiff_of_subset (by rw [J45_w2b_out]; exact Finset.filter_subset _ _), J45_w2b_card, J45_w2b_out_card]

/-! ### Section 3: `J30_w2b`, `R15_JJ_w2b`, `X15_w2b`, and `X15_out_sub_w2b` (`14,046,885`) -/

@[irreducible] def J30_w2b : Finset (Fin 30 → ZMod 7) :=
  (R30_w2b.P .B ∪ R30_w2b.P .O).map T30_pi_iso.toEquiv.toEmbedding

theorem J30_w2b_indep : (strongPowPi C7 30).IsIndepSet (J30_w2b : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w2b
  exact isIndepSet_map_iso T30_pi_iso
    (isIndepSet_union_of_sep (R30_w2b.hindep .B) (R30_w2b.hindep .O) (R30_w2b.hsep .B .O rfl))

theorem J30_w2b_card : J30_w2b.card = 2455726444728097 := by
  unfold J30_w2b
  rw [Finset.card_map, Finset.card_union_of_disjoint (R30_w2b.hsep .B .O rfl).disjoint,
      ← Realisation.w, ← Realisation.w, R30_w2b_w.1, R30_w2b_w.2.2.2.2.1]

open Classical in
noncomputable def J30_w2b_out : Finset (Fin 30 → ZMod 7) :=
  J30_w2b.filter fun w => ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w

open Classical in
@[irreducible] noncomputable def J30_w2b_in : Finset (Fin 30 → ZMod 7) :=
  J30_w2b \ J30_w2b_out

open Classical in
theorem J30_w2b_out_indep : (strongPowPi C7 30).IsIndepSet (J30_w2b_out : Set (Fin 30 → ZMod 7)) :=
  isIndepSet_subset J30_w2b_indep (Finset.filter_subset _ _)

open Classical in
theorem J30_w2b_in_indep : (strongPowPi C7 30).IsIndepSet (J30_w2b_in : Set (Fin 30 → ZMod 7)) := by
  unfold J30_w2b_in
  exact isIndepSet_subset J30_w2b_indep Finset.sdiff_subset

open Classical in
theorem J30_w2b_out_sep_in : Sep (strongPowPi C7 30) J30_w2b_out J30_w2b_in := by
  unfold J30_w2b_in
  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J30_w2b_indep
    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1
    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc

open Classical in
theorem J30_w2b_out_sep_R30LN : Sep (strongPowPi C7 30) J30_w2b_out (R30L_w2b.P .N) := by
  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2

theorem J30_w2b_out_card : J30_w2b_out.card = 842153256554016 := by
  classical
  rw [J30_w2b_out, Finset.card_filter]
  unfold J30_w2b
  rw [Finset.map_union, Finset.sum_union ((Finset.disjoint_map _).mpr (R30_w2b.hsep .B .O rfl).disjoint)]
  have hlt : ∀ w : Fin 30 → ZMod 7,
      (¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w) ↔ sig30Pi_w2b w < 2 := by
    intro w
    dsimp only [sig30Pi_w2b]
    split_ifs with h <;> simp [h]
  have hsum : ∀ w, (if ¬inNbr (strongPowPi C7 30) (R30L_w2b.P .N) w then 1 else 0) =
      if sig30Pi_w2b w < 2 then 1 else 0 := fun w =>
    ite_congr (propext (hlt w)) (fun _ => rfl) (fun _ => rfl)
  simp_rw [hsum]
  have hmap : ∀ A : Finset (Fin 30 → ZMod 7),
      Finset.map T30_pi_iso.toEquiv.toEmbedding A = Finset.map T30_pi_iso.toRelEmbedding.toEmbedding A :=
    fun _ => rfl
  rw [hmap (R30_w2b.P .B), hmap (R30_w2b.P .O),
      sum_T30_w2b_P_B (fun s => if s < 2 then 1 else 0),
      sum_T30_w2b_P_O (fun s => if s < 2 then 1 else 0)]
  decide

theorem J30_w2b_in_card : J30_w2b_in.card = 1613573188174081 := by
  classical
  unfold J30_w2b_in
  rw [Finset.card_sdiff_of_subset (by rw [J30_w2b_out]; exact Finset.filter_subset _ _), J30_w2b_card, J30_w2b_out_card]

@[irreducible] def inp10A_JJ_w2b : HetLeftInput R10A :=
  HetLeftInput.ofSiblingAndParts R10A R10A rfl rfl rfl
    J10w2b_out J10w2b_in J10w2b_out J10w2b_in
    J10w2b_out_indep J10w2b_in_indep J10w2b_out_sep_in J10w2b_out_sep_R10AN
    J10w2b_out_indep J10w2b_in_indep J10w2b_out_sep_in J10w2b_out_sep_R10AN

theorem inp10A_JJ_w2b_fields :
    inp10A_JJ_w2b.J0_N = R10A.P .N ∧ inp10A_JJ_w2b.J0_A = R10A.P .A ∧ inp10A_JJ_w2b.J0_D = R10A.P .D ∧
    inp10A_JJ_w2b.JH_out = J10w2b_out ∧ inp10A_JJ_w2b.JH_in = J10w2b_in ∧
    inp10A_JJ_w2b.JV_out = J10w2b_out ∧ inp10A_JJ_w2b.JV_in = J10w2b_in := by
  unfold inp10A_JJ_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] def R15_JJ_w2b : Realisation Letter Letter.sep (strongPowPi C7 15) :=
  R10A.hetGao baseR5 inp10A_JJ_w2b

theorem R15_JJ_w2b_def : R15_JJ_w2b = R10A.hetGao baseR5 inp10A_JJ_w2b := by unfold R15_JJ_w2b; rfl

theorem R15_JJ_w2b_OHV_eq :
    R15_JJ_w2b.P .O = R15_AX.P .O ∧ R15_JJ_w2b.P .H = R15_AX.P .H ∧ R15_JJ_w2b.P .V = R15_AX.P .V := by
  rw [R15_JJ_w2b_def, R15_AX_def]; exact ⟨rfl, rfl, rfl⟩

theorem R15_JJ_w2b_w :
    R15_JJ_w2b.w .B = 46990439 ∧ R15_JJ_w2b.w .N = 35275258 ∧
    R15_JJ_w2b.w .A = 8180458 ∧ R15_JJ_w2b.w .D = 5978027 ∧
    R15_JJ_w2b.w .O = 2504616 ∧ R15_JJ_w2b.w .H = 2504616 ∧ R15_JJ_w2b.w .V = 2504616 := by
  have hw := w_hetGao R10A baseR5 inp10A_JJ_w2b
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp10A_JJ_w2b_fields
  have h10N : inp10A_JJ_w2b.J0_N.card = 105709 := by rw [fN]; exact R10A_w.2.1
  have h10A : inp10A_JJ_w2b.J0_A.card = 16744 := by rw [fA]; exact R10A_w.2.2.1
  have h10D : inp10A_JJ_w2b.J0_D.card = 12236 := by rw [fD]; exact R10A_w.2.2.2.1
  have hHo : inp10A_JJ_w2b.JH_out.card = 27488 := by rw [fHo]; exact J10w2b_out_card
  have hHi : inp10A_JJ_w2b.JH_in.card = 107265 := by rw [fHi]; exact J10w2b_in_card
  have hVo : inp10A_JJ_w2b.JV_out.card = 27488 := by rw [fVo]; exact J10w2b_out_card
  have hVi : inp10A_JJ_w2b.JV_in.card = 107265 := by rw [fVi]; exact J10w2b_in_card
  rw [h10N, h10A, h10D, hHo, hHi, hVo, hVi,
      R10A_w.1, R10A_w.2.1, R10A_w.2.2.1, R10A_w.2.2.2.1, R10A_w.2.2.2.2.1, R10A_w.2.2.2.2.2.1, R10A_w.2.2.2.2.2.2,
      baseR5_w.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1, baseR5_w.2.2.2.2.1, baseR5_w.2.2.2.2.2.1, baseR5_w.2.2.2.2.2.2] at hw
  rw [R15_JJ_w2b_def]
  exact hw

theorem R15_JJ_w2b_sigma_w :
    R15_JJ_w2b.sigma.w .B = 46990439 ∧ R15_JJ_w2b.sigma.w .N = 35275258 ∧
    R15_JJ_w2b.sigma.w .A = 5978027 ∧ R15_JJ_w2b.sigma.w .D = 8180458 ∧
    R15_JJ_w2b.sigma.w .O = 2504616 ∧ R15_JJ_w2b.sigma.w .H = 2504616 ∧ R15_JJ_w2b.sigma.w .V = 2504616 := by
  have hw := R15_JJ_w2b_w
  exact ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.1, hw.2.2.2.2.1, hw.2.2.2.2.2.2, hw.2.2.2.2.2.1⟩

@[irreducible] def X15_w2b : Finset (Fin 15 → ZMod 7) :=
  R15_JJ_w2b.P .N ∪ R15_JJ_w2b.P .A ∪ R15_JJ_w2b.P .D

theorem X15_w2b_def : X15_w2b = R15_JJ_w2b.P .N ∪ R15_JJ_w2b.P .A ∪ R15_JJ_w2b.P .D := by unfold X15_w2b; rfl

theorem X15_w2b_indep : (strongPowPi C7 15).IsIndepSet (X15_w2b : Set (Fin 15 → ZMod 7)) := by
  rw [X15_w2b_def]
  exact isIndepSet_union_of_sep
    (isIndepSet_union_of_sep (R15_JJ_w2b.hindep .N) (R15_JJ_w2b.hindep .A) (R15_JJ_w2b.hsep .N .A rfl))
    (R15_JJ_w2b.hindep .D)
    (Sep.union_left (R15_JJ_w2b.hsep .N .D rfl) (R15_JJ_w2b.hsep .A .D rfl))

theorem X15_w2b_card : X15_w2b.card = 49433743 := by
  rw [X15_w2b_def]
  have dNA := (R15_JJ_w2b.hsep .N .A rfl).disjoint
  have dND := (Sep.union_left (R15_JJ_w2b.hsep .N .D rfl) (R15_JJ_w2b.hsep .A .D rfl)).disjoint
  rw [Finset.card_union_of_disjoint dND, Finset.card_union_of_disjoint dNA,
      ← Realisation.w, ← Realisation.w, ← Realisation.w,
      R15_JJ_w2b_w.2.1, R15_JJ_w2b_w.2.2.1, R15_JJ_w2b_w.2.2.2.1]

@[irreducible] def X15_out_sub_w2b : Finset (Fin 15 → ZMod 7) :=
  prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N) ∪
    prodSet J10w2b_in_notX1 (baseR5.P .D ∪ baseR5.P .A)

theorem X15_out_sub_w2b_def :
    X15_out_sub_w2b = prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N) ∪
      prodSet J10w2b_in_notX1 (baseR5.P .D ∪ baseR5.P .A) := by
  unfold X15_out_sub_w2b; rfl

theorem X15_out_sub_w2b_sub : X15_out_sub_w2b ⊆ X15_w2b := by
  rw [X15_out_sub_w2b_def, X15_w2b_def, R15_JJ_w2b_def]
  intro w hw
  have hA : prodSet (R10A.P .A) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .D) ⊆
      (R10A.hetGao baseR5 inp10A_JJ_w2b).P .A := by
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
    have hi := inp10A_JJ_w2b_fields
    rw [hi.2.1, hi.2.2.2.2.1]
  have hD : prodSet (R10A.P .D) (baseR5.P .N) ∪ prodSet J10w2b_in (baseR5.P .A) ⊆
      (R10A.hetGao baseR5 inp10A_JJ_w2b).P .D := by
    simp only [Realisation.hetGao, Realisation.mapIso, Realisation.hetGao2, hetGaoFam, Finset.map_union, map_toEquiv_eq_prodSet_w2b]
    have hi := inp10A_JJ_w2b_fields
    rw [hi.2.2.1, hi.2.2.2.2.2.2]
  rw [prodSet_union_left, prodSet_union_right] at hw
  rcases Finset.mem_union.mp hw with hwL | hwR
  · rcases Finset.mem_union.mp hwL with hAN | hDN
    · exact Finset.mem_union.mpr (Or.inl (Finset.mem_union.mpr (Or.inr (hA (Finset.mem_union.mpr (Or.inl hAN))))))
    · exact Finset.mem_union.mpr (Or.inr (hD (Finset.mem_union.mpr (Or.inl hDN))))
  · rcases Finset.mem_union.mp hwR with hJD | hJA
    · have hJD' : w ∈ prodSet J10w2b_in (baseR5.P .D) := by
        rw [prodSet_def] at hJD ⊢
        rcases Finset.mem_map.mp hJD with ⟨⟨u, v⟩, huv, rfl⟩
        rw [Finset.mem_product] at huv
        exact Finset.mem_map.mpr ⟨(u, v), Finset.mem_product.mpr ⟨J10w2b_in_notX1_sub huv.1, huv.2⟩, rfl⟩
      exact Finset.mem_union.mpr (Or.inl (Finset.mem_union.mpr (Or.inr (hA (Finset.mem_union.mpr (Or.inr hJD'))))))
    · have hJA' : w ∈ prodSet J10w2b_in (baseR5.P .A) := by
        rw [prodSet_def] at hJA ⊢
        rcases Finset.mem_map.mp hJA with ⟨⟨u, v⟩, huv, rfl⟩
        rw [Finset.mem_product] at huv
        exact Finset.mem_map.mpr ⟨(u, v), Finset.mem_product.mpr ⟨J10w2b_in_notX1_sub huv.1, huv.2⟩, rfl⟩
      exact Finset.mem_union.mpr (Or.inr (hD (Finset.mem_union.mpr (Or.inr hJA'))))

theorem X15_out_sub_w2b_sep_R15_AX_N : Sep (strongPowPi C7 15) X15_out_sub_w2b (R15_AX.P .N) := by
  rw [X15_out_sub_w2b_def]
  have hDA5 : baseR5.P .D ∪ baseR5.P .A = piSet5 tX15 := by
    rw [Finset.union_comm, baseR5_P_eq.2.2.1, baseR5_P_eq.2.2.2.1, ← piSet5_X15_eq]
  have hR15N : R15_AX.P .N = prodSet (R10A.P .N) (baseR5.P .N) ∪
      prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .D ∪ baseR5.P .A) := by
    rw [R15_AX_N_eq, R10A_N_eq_X0_10_w2b, R10A_AD_eq_X1_10_w2b, baseR5_P_eq.2.1, hDA5]
  rw [hR15N]
  have sN5_DA : Sep (strongPowPi C7 5) (baseR5.P .N) (baseR5.P .D ∪ baseR5.P .A) :=
    Sep.union_right (baseR5.hsep .N .D rfl) (baseR5.hsep .N .A rfl)
  have sJ_AD : Sep (strongPowPi C7 10) J10w2b_in_notX1 (R10A.P .A ∪ R10A.P .D) := by
    rw [R10A_AD_eq_X1_10_w2b]; exact J10w2b_in_notX1_sep_X1
  exact Sep.union_left
    (Sep.union_right (prodSet_sep (dL := 10) (dR := 5) (Or.inl R10A_AD_sep_N_w2b)) (prodSet_sep (dL := 10) (dR := 5) (Or.inr sN5_DA)))
    (Sep.union_right (prodSet_sep (dL := 10) (dR := 5) (Or.inr sN5_DA.symm)) (prodSet_sep (dL := 10) (dR := 5) (Or.inl sJ_AD)))

theorem X15_out_sub_w2b_card : X15_out_sub_w2b.card = 14046885 := by
  rw [X15_out_sub_w2b_def]
  have hsep : Sep (strongPowPi C7 15)
      (prodSet (R10A.P .A ∪ R10A.P .D) (baseR5.P .N))
      (prodSet J10w2b_in_notX1 (baseR5.P .D ∪ baseR5.P .A)) :=
    prodSet_sep (Or.inr (Sep.union_right (baseR5.hsep .N .D rfl) (baseR5.hsep .N .A rfl)))
  rw [Finset.card_union_of_disjoint hsep.disjoint, prodSet_card, prodSet_card,
      Finset.card_union_of_disjoint (R10A.hsep .A .D rfl).disjoint,
      Finset.card_union_of_disjoint (baseR5.hsep .D .A rfl).disjoint,
      ← Realisation.w, ← Realisation.w, ← Realisation.w, ← Realisation.w, ← Realisation.w,
      J10w2b_in_notX1_card, R10A_w.2.2.1, R10A_w.2.2.2.1, baseR5_w.2.1, baseR5_w.2.2.1, baseR5_w.2.2.2.1]

/-! ### Section 4: Sub-blocks (`sb30_*_w2b`, `R35_B_w2b`, `G25_AX_10A_w2b`, `sb45_*_w2b`, `R70_B_w2b`, `R60_B_w2b`), `R165_w2b`, and `d = 660` capacity theorem -/

private theorem R15_Ahet_w2b_OHV_eq :
    R15_Ahet_w2b.P .O = R15_AX.P .O ∧ R15_Ahet_w2b.P .H = R15_AX.P .H ∧ R15_Ahet_w2b.P .V = R15_AX.P .V := by
  rw [R15_Ahet_w2b_def, R15_AX_def]; exact ⟨rfl, rfl, rfl⟩

@[irreducible] noncomputable def inp15_20_w2b : HetLeftInput R15_AX :=
  HetLeftInput.ofSiblingAndParts R15_AX R15_Ahet_w2b
    R15_Ahet_w2b_OHV_eq.1 R15_Ahet_w2b_OHV_eq.2.1 R15_Ahet_w2b_OHV_eq.2.2
    J15_w2b_out J15_w2b_in J15_w2b_out J15_w2b_in
    J15_w2b_out_indep J15_w2b_in_indep J15_w2b_out_sep_in J15_w2b_out_sep_R15N
    J15_w2b_out_indep J15_w2b_in_indep J15_w2b_out_sep_in J15_w2b_out_sep_R15N

theorem inp15_20_w2b_fields :
    inp15_20_w2b.J0_N = R15_Ahet_w2b.P .N ∧ inp15_20_w2b.J0_A = R15_Ahet_w2b.P .A ∧
    inp15_20_w2b.J0_D = R15_Ahet_w2b.P .D ∧ inp15_20_w2b.JH_out = J15_w2b_out ∧
    inp15_20_w2b.JH_in = J15_w2b_in ∧ inp15_20_w2b.JV_out = J15_w2b_out ∧
    inp15_20_w2b.JV_in = J15_w2b_in := by
  unfold inp15_20_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def inp15_JJ_JJ_w2b : HetLeftInput R15_AX :=
  HetLeftInput.ofSiblingAndParts R15_AX R15_JJ_w2b
    R15_JJ_w2b_OHV_eq.1 R15_JJ_w2b_OHV_eq.2.1 R15_JJ_w2b_OHV_eq.2.2
    J15_w2b_out J15_w2b_in J15_w2b_out J15_w2b_in
    J15_w2b_out_indep J15_w2b_in_indep J15_w2b_out_sep_in J15_w2b_out_sep_R15N
    J15_w2b_out_indep J15_w2b_in_indep J15_w2b_out_sep_in J15_w2b_out_sep_R15N

theorem inp15_JJ_JJ_w2b_fields :
    inp15_JJ_JJ_w2b.J0_N = R15_JJ_w2b.P .N ∧ inp15_JJ_JJ_w2b.J0_A = R15_JJ_w2b.P .A ∧
    inp15_JJ_JJ_w2b.J0_D = R15_JJ_w2b.P .D ∧ inp15_JJ_JJ_w2b.JH_out = J15_w2b_out ∧
    inp15_JJ_JJ_w2b.JH_in = J15_w2b_in ∧ inp15_JJ_JJ_w2b.JV_out = J15_w2b_out ∧
    inp15_JJ_JJ_w2b.JV_in = J15_w2b_in := by
  unfold inp15_JJ_JJ_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

open Classical in
@[irreducible] noncomputable def inp15_JX_JX15_w2b : HetLeftInput R15_AX :=
  HetLeftInput.ofJ R15_AX R15_Ahet_w2b
    R15_Ahet_w2b_OHV_eq.1 R15_Ahet_w2b_OHV_eq.2.1 R15_Ahet_w2b_OHV_eq.2.2
    J15_w2b X15_w2b J15_w2b_indep X15_w2b_indep J15_w2b_out X15_out_sub_w2b
    (Finset.filter_subset _ _) X15_out_sub_w2b_sub J15_w2b_out_sep_R15N X15_out_sub_w2b_sep_R15_AX_N

theorem inp15_JX_JX15_w2b_fields :
    inp15_JX_JX15_w2b.J0_N = R15_Ahet_w2b.P .N ∧ inp15_JX_JX15_w2b.J0_A = R15_Ahet_w2b.P .A ∧
    inp15_JX_JX15_w2b.J0_D = R15_Ahet_w2b.P .D ∧ inp15_JX_JX15_w2b.JH_out = J15_w2b_out ∧
    inp15_JX_JX15_w2b.JH_in = J15_w2b \ J15_w2b_out ∧ inp15_JX_JX15_w2b.JV_out = X15_out_sub_w2b ∧
    inp15_JX_JX15_w2b.JV_in = X15_w2b \ X15_out_sub_w2b := by
  unfold inp15_JX_JX15_w2b HetLeftInput.ofJ HetLeftInput.ofSiblingAndParts
  exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb30_JJ_JJ_w2b : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_w2b.sigma inp15_JJ_JJ_w2b

theorem sb30_JJ_JJ_w2b_def : sb30_JJ_JJ_w2b = R15_AX.hetGao R15_Ahet_w2b.sigma inp15_JJ_JJ_w2b := by
  unfold sb30_JJ_JJ_w2b; rfl

theorem sb30_JJ_JJ_w2b_OHV_eq :
    sb30_JJ_JJ_w2b.P .O = R30L_w2b.P .O ∧ sb30_JJ_JJ_w2b.P .H = R30L_w2b.P .H ∧ sb30_JJ_JJ_w2b.P .V = R30L_w2b.P .V := by
  rw [sb30_JJ_JJ_w2b_def, R30L_w2b_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JJ_JJ_w2b_w :
    sb30_JJ_JJ_w2b.w .B = 2278775073866497 ∧ sb30_JJ_JJ_w2b.w .N = 1426802785728396 ∧
    sb30_JJ_JJ_w2b.w .A = 588639555673026 ∧ sb30_JJ_JJ_w2b.w .D = 429076060360795 ∧
    sb30_JJ_JJ_w2b.w .O = 176941111954464 ∧ sb30_JJ_JJ_w2b.w .H = 176941111954464 ∧
    sb30_JJ_JJ_w2b.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_w2b.sigma inp15_JJ_JJ_w2b
  have hax := R15_AX_w; have h15r := R15_Ahet_w2b_sigma_w; have hjj := R15_JJ_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_JJ_JJ_w2b_fields
  have cN : inp15_JJ_JJ_w2b.J0_N.card = 35275258 := by rw [fN]; exact hjj.2.1
  have cA : inp15_JJ_JJ_w2b.J0_A.card = 8180458 := by rw [fA]; exact hjj.2.2.1
  have cD : inp15_JJ_JJ_w2b.J0_D.card = 5978027 := by rw [fD]; exact hjj.2.2.2.1
  have cHo : inp15_JJ_JJ_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
  have cHi : inp15_JJ_JJ_w2b.JH_in.card = 36653191 := by rw [fHi]; exact J15_w2b_in_card
  have cVo : inp15_JJ_JJ_w2b.JV_out.card = 12843088 := by rw [fVo]; exact J15_w2b_out_card
  have cVi : inp15_JJ_JJ_w2b.JV_in.card = 36653191 := by rw [fVi]; exact J15_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JJ_JJ_w2b_def]
  exact hw

@[irreducible] noncomputable def sb30_JX_JX15_w2b : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_w2b.sigma inp15_JX_JX15_w2b

theorem sb30_JX_JX15_w2b_def : sb30_JX_JX15_w2b = R15_AX.hetGao R15_Ahet_w2b.sigma inp15_JX_JX15_w2b := by
  unfold sb30_JX_JX15_w2b; rfl

theorem sb30_JX_JX15_w2b_OHV_eq :
    sb30_JX_JX15_w2b.P .O = R30L_w2b.P .O ∧ sb30_JX_JX15_w2b.P .H = R30L_w2b.P .H ∧ sb30_JX_JX15_w2b.P .V = R30L_w2b.P .V := by
  rw [sb30_JX_JX15_w2b_def, R30L_w2b_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JX15_w2b_w :
    sb30_JX_JX15_w2b.w .B = 2278775073866497 ∧ sb30_JX_JX15_w2b.w .N = 1434964314265295 ∧
    sb30_JX_JX15_w2b.w .A = 588639555673026 ∧ sb30_JX_JX15_w2b.w .D = 420499609556832 ∧
    sb30_JX_JX15_w2b.w .O = 176941111954464 ∧ sb30_JX_JX15_w2b.w .H = 176941111954464 ∧
    sb30_JX_JX15_w2b.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_w2b.sigma inp15_JX_JX15_w2b
  have hax := R15_AX_w; have h15r := R15_Ahet_w2b_sigma_w; have hah := R15_Ahet_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_JX_JX15_w2b_fields
  have cN : inp15_JX_JX15_w2b.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
  have cA : inp15_JX_JX15_w2b.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
  have cD : inp15_JX_JX15_w2b.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
  have cHo : inp15_JX_JX15_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
  have cHi : inp15_JX_JX15_w2b.JH_in.card = 36653191 := by
    classical
    rw [fHi, Finset.card_sdiff_of_subset (by rw [J15_w2b_out]; exact Finset.filter_subset _ _), J15_w2b_card, J15_w2b_out_card]
  have cVo : inp15_JX_JX15_w2b.JV_out.card = 14046885 := by rw [fVo]; exact X15_out_sub_w2b_card
  have cVi : inp15_JX_JX15_w2b.JV_in.card = 35386858 := by
    rw [fVi, Finset.card_sdiff_of_subset X15_out_sub_w2b_sub, X15_w2b_card, X15_out_sub_w2b_card]
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JX_JX15_w2b_def]
  exact hw

@[irreducible] noncomputable def sb30_JX_JJ15_w2b : Realisation Letter Letter.sep (strongPowPi C7 30) :=
  R15_AX.hetGao R15_Ahet_w2b.sigma inp15_20_w2b

theorem sb30_JX_JJ15_w2b_def : sb30_JX_JJ15_w2b = R15_AX.hetGao R15_Ahet_w2b.sigma inp15_20_w2b := by
  unfold sb30_JX_JJ15_w2b; rfl

theorem sb30_JX_JJ15_w2b_OHV_eq :
    sb30_JX_JJ15_w2b.P .O = R30L_w2b.P .O ∧ sb30_JX_JJ15_w2b.P .H = R30L_w2b.P .H ∧ sb30_JX_JJ15_w2b.P .V = R30L_w2b.P .V := by
  rw [sb30_JX_JJ15_w2b_def, R30L_w2b_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb30_JX_JJ15_w2b_w :
    sb30_JX_JJ15_w2b.w .B = 2278775073866497 ∧ sb30_JX_JJ15_w2b.w .N = 1427803572351284 ∧
    sb30_JX_JJ15_w2b.w .A = 588639555673026 ∧ sb30_JX_JJ15_w2b.w .D = 428032344553011 ∧
    sb30_JX_JJ15_w2b.w .O = 176941111954464 ∧ sb30_JX_JJ15_w2b.w .H = 176941111954464 ∧
    sb30_JX_JJ15_w2b.w .V = 176941111954464 := by
  have hw := w_hetGao R15_AX R15_Ahet_w2b.sigma inp15_20_w2b
  have hax := R15_AX_w; have h15r := R15_Ahet_w2b_sigma_w; have hah := R15_Ahet_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_20_w2b_fields
  have cN : inp15_20_w2b.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
  have cA : inp15_20_w2b.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
  have cD : inp15_20_w2b.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
  have cHo : inp15_20_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
  have cHi : inp15_20_w2b.JH_in.card = 36653191 := by rw [fHi]; exact J15_w2b_in_card
  have cVo : inp15_20_w2b.JV_out.card = 12843088 := by rw [fVo]; exact J15_w2b_out_card
  have cVi : inp15_20_w2b.JV_in.card = 36653191 := by rw [fVi]; exact J15_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb30_JX_JJ15_w2b_def]
  exact hw

@[irreducible] noncomputable def inp30_JJ_JJ_w2b : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JJ_JJ_w2b
    sb30_JJ_JJ_w2b_OHV_eq.1 sb30_JJ_JJ_w2b_OHV_eq.2.1 sb30_JJ_JJ_w2b_OHV_eq.2.2
    J30_w2b_out J30_w2b_in J30_w2b_out J30_w2b_in
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN

theorem inp30_JJ_JJ_w2b_fields :
    inp30_JJ_JJ_w2b.J0_N = sb30_JJ_JJ_w2b.P .N ∧ inp30_JJ_JJ_w2b.J0_A = sb30_JJ_JJ_w2b.P .A ∧
    inp30_JJ_JJ_w2b.J0_D = sb30_JJ_JJ_w2b.P .D ∧ inp30_JJ_JJ_w2b.JH_out = J30_w2b_out ∧
    inp30_JJ_JJ_w2b.JH_in = J30_w2b_in ∧ inp30_JJ_JJ_w2b.JV_out = J30_w2b_out ∧
    inp30_JJ_JJ_w2b.JV_in = J30_w2b_in := by
  unfold inp30_JJ_JJ_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R35_B_w2b : Realisation Letter Letter.sep (strongPowPi C7 35) :=
  R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w2b

theorem R35_B_w2b_def : R35_B_w2b = R30L_w2b.hetGao baseR5.sigma inp30_JJ_JJ_w2b := by unfold R35_B_w2b; rfl

theorem R35_B_w2b_w :
    R35_B_w2b.w .B = 834016390090402087 ∧ R35_B_w2b.w .N = 497327393549474232 ∧
    R35_B_w2b.w .A = 220199827502021911 ∧ R35_B_w2b.w .D = 180115394328702096 ∧
    R35_B_w2b.w .O = 68549189274005032 ∧ R35_B_w2b.w .H = 68549189274005032 ∧
    R35_B_w2b.w .V = 68549189274005032 := by
  have hw := w_hetGao R30L_w2b baseR5.sigma inp30_JJ_JJ_w2b
  have h30 := R30L_w2b_w; have h5 := baseR5_w; have hsb := sb30_JJ_JJ_w2b_w
  have h5s : baseR5.sigma.w .B = 359 ∧ baseR5.sigma.w .N = 322 ∧ baseR5.sigma.w .A = 26 ∧
      baseR5.sigma.w .D = 19 ∧ baseR5.sigma.w .O = 8 ∧ baseR5.sigma.w .H = 8 ∧ baseR5.sigma.w .V = 8 :=
    ⟨h5.1, h5.2.1, h5.2.2.2.1, h5.2.2.1, h5.2.2.2.2.1, h5.2.2.2.2.2.2, h5.2.2.2.2.2.1⟩
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JJ_JJ_w2b_fields
  have cN : inp30_JJ_JJ_w2b.J0_N.card = 1426802785728396 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JJ_JJ_w2b.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JJ_JJ_w2b.J0_D.card = 429076060360795 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JJ_JJ_w2b.JH_out.card = 842153256554016 := by rw [fHo]; exact J30_w2b_out_card
  have cHi : inp30_JJ_JJ_w2b.JH_in.card = 1613573188174081 := by rw [fHi]; exact J30_w2b_in_card
  have cVo : inp30_JJ_JJ_w2b.JV_out.card = 842153256554016 := by rw [fVo]; exact J30_w2b_out_card
  have cVi : inp30_JJ_JJ_w2b.JV_in.card = 1613573188174081 := by rw [fVi]; exact J30_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h5s.1, h5s.2.1, h5s.2.2.1, h5s.2.2.2.1, h5s.2.2.2.2.1, h5s.2.2.2.2.2.1, h5s.2.2.2.2.2.2] at hw
  rw [R35_B_w2b_def]
  exact hw

@[irreducible] noncomputable def G25_AX_10A_w2b : Realisation Letter Letter.sep (strongPowPi C7 25) :=
  R15_AX.hetGao R10A.sigma inp15_20_w2b

theorem G25_AX_10A_w2b_def : G25_AX_10A_w2b = R15_AX.hetGao R10A.sigma inp15_20_w2b := by
  unfold G25_AX_10A_w2b; rfl

theorem G25_AX_10A_w2b_sigma_w :
    G25_AX_10A_w2b.sigma.w .B = 6235175428199 ∧ G25_AX_10A_w2b.sigma.w .N = 4104101576894 ∧
    G25_AX_10A_w2b.sigma.w .A = 1077294520343 ∧ G25_AX_10A_w2b.sigma.w .D = 1478469064826 ∧
    G25_AX_10A_w2b.sigma.w .O = 446844487240 ∧ G25_AX_10A_w2b.sigma.w .H = 446844487240 ∧
    G25_AX_10A_w2b.sigma.w .V = 446844487240 := by
  have hraw : (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .B = 6235175428199 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .N = 4104101576894 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .A = 1478469064826 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .D = 1077294520343 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .O = 446844487240 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .H = 446844487240 ∧
      (R15_AX.hetGao R10A.sigma inp15_20_w2b).w .V = 446844487240 := by
    have hw := w_hetGao R15_AX R10A.sigma inp15_20_w2b
    have hax := R15_AX_w; have h10 := R10A_w; have hah := R15_Ahet_w2b_w
    have h10s : R10A.sigma.w .B = 129601 ∧ R10A.sigma.w .N = 105709 ∧ R10A.sigma.w .A = 12236 ∧
        R10A.sigma.w .D = 16744 ∧ R10A.sigma.w .O = 5152 ∧ R10A.sigma.w .H = 5152 ∧ R10A.sigma.w .V = 5152 :=
      ⟨h10.1, h10.2.1, h10.2.2.2.1, h10.2.2.1, h10.2.2.2.2.1, h10.2.2.2.2.2.2, h10.2.2.2.2.2.1⟩
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp15_20_w2b_fields
    have cN : inp15_20_w2b.J0_N.card = 35303606 := by rw [fN]; exact hah.2.1
    have cA : inp15_20_w2b.J0_A.card = 8180458 := by rw [fA]; exact hah.2.2.1
    have cD : inp15_20_w2b.J0_D.card = 5948463 := by rw [fD]; exact hah.2.2.2.1
    have cHo : inp15_20_w2b.JH_out.card = 12843088 := by rw [fHo]; exact J15_w2b_out_card
    have cHi : inp15_20_w2b.JH_in.card = 36653191 := by rw [fHi]; exact J15_w2b_in_card
    have cVo : inp15_20_w2b.JV_out.card = 12843088 := by rw [fVo]; exact J15_w2b_out_card
    have cVi : inp15_20_w2b.JV_in.card = 36653191 := by rw [fVi]; exact J15_w2b_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        hax.1, hax.2.1, hax.2.2.1, hax.2.2.2.1, hax.2.2.2.2.1, hax.2.2.2.2.2.1, hax.2.2.2.2.2.2,
        h10s.1, h10s.2.1, h10s.2.2.1, h10s.2.2.2.1, h10s.2.2.2.2.1, h10s.2.2.2.2.2.1, h10s.2.2.2.2.2.2] at hw
    exact hw
  rw [G25_AX_10A_w2b_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

@[irreducible] noncomputable def inp30_JX_JX15_w2b : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JX15_w2b
    sb30_JX_JX15_w2b_OHV_eq.1 sb30_JX_JX15_w2b_OHV_eq.2.1 sb30_JX_JX15_w2b_OHV_eq.2.2
    J30_w2b_out J30_w2b_in J30_w2b_out J30_w2b_in
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN

theorem inp30_JX_JX15_w2b_fields :
    inp30_JX_JX15_w2b.J0_N = sb30_JX_JX15_w2b.P .N ∧ inp30_JX_JX15_w2b.J0_A = sb30_JX_JX15_w2b.P .A ∧
    inp30_JX_JX15_w2b.J0_D = sb30_JX_JX15_w2b.P .D ∧ inp30_JX_JX15_w2b.JH_out = J30_w2b_out ∧
    inp30_JX_JX15_w2b.JH_in = J30_w2b_in ∧ inp30_JX_JX15_w2b.JV_out = J30_w2b_out ∧
    inp30_JX_JX15_w2b.JV_in = J30_w2b_in := by
  unfold inp30_JX_JX15_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_2_w2b : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w2b

theorem sb45_2_w2b_def : sb45_2_w2b = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JX15_w2b := by
  unfold sb45_2_w2b; rfl

theorem sb45_2_w2b_OHV_eq :
    sb45_2_w2b.P .O = R45L_w2b.P .O ∧ sb45_2_w2b.P .H = R45L_w2b.P .H ∧ sb45_2_w2b.P .V = R45L_w2b.P .V := by
  rw [sb45_2_w2b_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_2_w2b_w :
    sb45_2_w2b.w .B = 112077037888678605433895 ∧ sb45_2_w2b.w .N = 62558131606626578450506 ∧
    sb45_2_w2b.w .A = 33980866645279741040854 ∧ sb45_2_w2b.w .D = 24443432946593789923695 ∧
    sb45_2_w2b.w .O = 9870259844607552716232 ∧ sb45_2_w2b.w .H = 9870259844607552716232 ∧
    sb45_2_w2b.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JX15_w2b
  have h30 := R30L_w2b_w; have h15r := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JX15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JX15_w2b_fields
  have cN : inp30_JX_JX15_w2b.J0_N.card = 1434964314265295 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JX15_w2b.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JX15_w2b.J0_D.card = 420499609556832 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JX15_w2b.JH_out.card = 842153256554016 := by rw [fHo]; exact J30_w2b_out_card
  have cHi : inp30_JX_JX15_w2b.JH_in.card = 1613573188174081 := by rw [fHi]; exact J30_w2b_in_card
  have cVo : inp30_JX_JX15_w2b.JV_out.card = 842153256554016 := by rw [fVo]; exact J30_w2b_out_card
  have cVi : inp30_JX_JX15_w2b.JV_in.card = 1613573188174081 := by rw [fVi]; exact J30_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb45_2_w2b_def]
  exact hw

@[irreducible] noncomputable def inp45_2_w2b : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_2_w2b
    sb45_2_w2b_OHV_eq.1 sb45_2_w2b_OHV_eq.2.1 sb45_2_w2b_OHV_eq.2.2
    J45_w2b_out J45_w2b_in J45_w2b_out J45_w2b_in
    J45_w2b_out_indep J45_w2b_in_indep J45_w2b_out_sep_in J45_w2b_out_sep_R45LN
    J45_w2b_out_indep J45_w2b_in_indep J45_w2b_out_sep_in J45_w2b_out_sep_R45LN

theorem inp45_2_w2b_fields :
    inp45_2_w2b.J0_N = sb45_2_w2b.P .N ∧ inp45_2_w2b.J0_A = sb45_2_w2b.P .A ∧
    inp45_2_w2b.J0_D = sb45_2_w2b.P .D ∧ inp45_2_w2b.JH_out = J45_w2b_out ∧
    inp45_2_w2b.JH_in = J45_w2b_in ∧ inp45_2_w2b.JV_out = J45_w2b_out ∧
    inp45_2_w2b.JV_in = J45_w2b_in := by
  unfold inp45_2_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R70_B_w2b : Realisation Letter Letter.sep (strongPowPi C7 70) :=
  (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).sigma

theorem R70_B_w2b_def : R70_B_w2b = (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).sigma := by
  unfold R70_B_w2b; rfl

theorem R70_B_w2b_w :
    R70_B_w2b.w .B = 748903653516972476587500512449819553 ∧
    R70_B_w2b.w .N = 370561865503707064531288970354589368 ∧
    R70_B_w2b.w .A = 183716526628166491419509266817043655 ∧
    R70_B_w2b.w .D = 253915841996856723415262579852026626 ∧
    R70_B_w2b.w .O = 69624394143816646322149712093531648 ∧
    R70_B_w2b.w .H = 69624394143816646322149712093531648 ∧
    R70_B_w2b.w .V = 69624394143816646322149712093531648 := by
  have hraw : (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .B = 748903653516972476587500512449819553 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .N = 370561865503707064531288970354589368 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .A = 253915841996856723415262579852026626 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .D = 183716526628166491419509266817043655 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .O = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .H = 69624394143816646322149712093531648 ∧
      (R45L_w2b.hetGao G25_AX_10A_w2b.sigma inp45_2_w2b).w .V = 69624394143816646322149712093531648 := by
    have hw := w_hetGao R45L_w2b G25_AX_10A_w2b.sigma inp45_2_w2b
    have h45 := R45L_w2b_w; have h25 := G25_AX_10A_w2b_sigma_w; have hsb := sb45_2_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_2_w2b_fields
    have cN : inp45_2_w2b.J0_N.card = 62558131606626578450506 := by rw [fN]; exact hsb.2.1
    have cA : inp45_2_w2b.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_2_w2b.J0_D.card = 24443432946593789923695 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_2_w2b.JH_out.card = 44533437908687626600716 := by rw [fHo]; exact J45_w2b_out_card
    have cHi : inp45_2_w2b.JH_in.card = 77414479840475749122275 := by rw [fHi]; exact J45_w2b_in_card
    have cVo : inp45_2_w2b.JV_out.card = 44533437908687626600716 := by rw [fVo]; exact J45_w2b_out_card
    have cVi : inp45_2_w2b.JV_in.card = 77414479840475749122275 := by rw [fVi]; exact J45_w2b_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h25.1, h25.2.1, h25.2.2.1, h25.2.2.2.1, h25.2.2.2.2.1, h25.2.2.2.2.2.1, h25.2.2.2.2.2.2] at hw
    exact hw
  rw [R70_B_w2b_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

@[irreducible] noncomputable def inp30_JX_JJ15_w2b : HetLeftInput R30L_w2b :=
  HetLeftInput.ofSiblingAndParts R30L_w2b sb30_JX_JJ15_w2b
    sb30_JX_JJ15_w2b_OHV_eq.1 sb30_JX_JJ15_w2b_OHV_eq.2.1 sb30_JX_JJ15_w2b_OHV_eq.2.2
    J30_w2b_out J30_w2b_in J30_w2b_out J30_w2b_in
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN
    J30_w2b_out_indep J30_w2b_in_indep J30_w2b_out_sep_in J30_w2b_out_sep_R30LN

theorem inp30_JX_JJ15_w2b_fields :
    inp30_JX_JJ15_w2b.J0_N = sb30_JX_JJ15_w2b.P .N ∧ inp30_JX_JJ15_w2b.J0_A = sb30_JX_JJ15_w2b.P .A ∧
    inp30_JX_JJ15_w2b.J0_D = sb30_JX_JJ15_w2b.P .D ∧ inp30_JX_JJ15_w2b.JH_out = J30_w2b_out ∧
    inp30_JX_JJ15_w2b.JH_in = J30_w2b_in ∧ inp30_JX_JJ15_w2b.JV_out = J30_w2b_out ∧
    inp30_JX_JJ15_w2b.JV_in = J30_w2b_in := by
  unfold inp30_JX_JJ15_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def sb45_3_w2b : Realisation Letter Letter.sep (strongPowPi C7 45) :=
  R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w2b

theorem sb45_3_w2b_def : sb45_3_w2b = R30L_w2b.hetGao R15_Ahet_w2b.sigma inp30_JX_JJ15_w2b := by
  unfold sb45_3_w2b; rfl

theorem sb45_3_w2b_OHV_eq :
    sb45_3_w2b.P .O = R45L_w2b.P .O ∧ sb45_3_w2b.P .H = R45L_w2b.P .H ∧ sb45_3_w2b.P .V = R45L_w2b.P .V := by
  rw [sb45_3_w2b_def, R45L_w2b_def]; exact ⟨rfl, rfl, rfl⟩

theorem sb45_3_w2b_w :
    sb45_3_w2b.w .B = 112077037888678605433895 ∧ sb45_3_w2b.w .N = 62305331595426648226840 ∧
    sb45_3_w2b.w .A = 33980866645279741040854 ∧ sb45_3_w2b.w .D = 24709365655001304845169 ∧
    sb45_3_w2b.w .O = 9870259844607552716232 ∧ sb45_3_w2b.w .H = 9870259844607552716232 ∧
    sb45_3_w2b.w .V = 9870259844607552716232 := by
  have hw := w_hetGao R30L_w2b R15_Ahet_w2b.sigma inp30_JX_JJ15_w2b
  have h30 := R30L_w2b_w; have h15r := R15_Ahet_w2b_sigma_w; have hsb := sb30_JX_JJ15_w2b_w
  have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp30_JX_JJ15_w2b_fields
  have cN : inp30_JX_JJ15_w2b.J0_N.card = 1427803572351284 := by rw [fN]; exact hsb.2.1
  have cA : inp30_JX_JJ15_w2b.J0_A.card = 588639555673026 := by rw [fA]; exact hsb.2.2.1
  have cD : inp30_JX_JJ15_w2b.J0_D.card = 428032344553011 := by rw [fD]; exact hsb.2.2.2.1
  have cHo : inp30_JX_JJ15_w2b.JH_out.card = 842153256554016 := by rw [fHo]; exact J30_w2b_out_card
  have cHi : inp30_JX_JJ15_w2b.JH_in.card = 1613573188174081 := by rw [fHi]; exact J30_w2b_in_card
  have cVo : inp30_JX_JJ15_w2b.JV_out.card = 842153256554016 := by rw [fVo]; exact J30_w2b_out_card
  have cVi : inp30_JX_JJ15_w2b.JV_in.card = 1613573188174081 := by rw [fVi]; exact J30_w2b_in_card
  rw [cN, cA, cD, cHo, cHi, cVo, cVi,
      h30.1, h30.2.1, h30.2.2.1, h30.2.2.2.1, h30.2.2.2.2.1, h30.2.2.2.2.2.1, h30.2.2.2.2.2.2,
      h15r.1, h15r.2.1, h15r.2.2.1, h15r.2.2.2.1, h15r.2.2.2.2.1, h15r.2.2.2.2.2.1, h15r.2.2.2.2.2.2] at hw
  rw [sb45_3_w2b_def]
  exact hw

@[irreducible] noncomputable def inp45_3_w2b : HetLeftInput R45L_w2b :=
  HetLeftInput.ofSiblingAndParts R45L_w2b sb45_3_w2b
    sb45_3_w2b_OHV_eq.1 sb45_3_w2b_OHV_eq.2.1 sb45_3_w2b_OHV_eq.2.2
    J45_w2b_out J45_w2b_in J45_w2b_out J45_w2b_in
    J45_w2b_out_indep J45_w2b_in_indep J45_w2b_out_sep_in J45_w2b_out_sep_R45LN
    J45_w2b_out_indep J45_w2b_in_indep J45_w2b_out_sep_in J45_w2b_out_sep_R45LN

theorem inp45_3_w2b_fields :
    inp45_3_w2b.J0_N = sb45_3_w2b.P .N ∧ inp45_3_w2b.J0_A = sb45_3_w2b.P .A ∧
    inp45_3_w2b.J0_D = sb45_3_w2b.P .D ∧ inp45_3_w2b.JH_out = J45_w2b_out ∧
    inp45_3_w2b.JH_in = J45_w2b_in ∧ inp45_3_w2b.JV_out = J45_w2b_out ∧
    inp45_3_w2b.JV_in = J45_w2b_in := by
  unfold inp45_3_w2b; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

@[irreducible] noncomputable def R60_B_w2b : Realisation Letter Letter.sep (strongPowPi C7 60) :=
  (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).sigma

theorem R60_B_w2b_def : R60_B_w2b = (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).sigma := by
  unfold R60_B_w2b; rfl

theorem R60_B_w2b_w :
    R60_B_w2b.w .B = 5545626971717559029474668820641 ∧
    R60_B_w2b.w .N = 2828362659432811767188861999980 ∧
    R60_B_w2b.w .A = 1334415099173829739848172780027 ∧
    R60_B_w2b.w .D = 1831969738902695913102620892282 ∧
    R60_B_w2b.w .O = 511373705164411514168625235872 ∧
    R60_B_w2b.w .H = 511373705164411514168625235872 ∧
    R60_B_w2b.w .V = 511373705164411514168625235872 := by
  have hraw : (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .B = 5545626971717559029474668820641 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .N = 2828362659432811767188861999980 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .A = 1831969738902695913102620892282 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .D = 1334415099173829739848172780027 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .O = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .H = 511373705164411514168625235872 ∧
      (R45L_w2b.hetGao R15_JJ_w2b.sigma inp45_3_w2b).w .V = 511373705164411514168625235872 := by
    have hw := w_hetGao R45L_w2b R15_JJ_w2b.sigma inp45_3_w2b
    have h45 := R45L_w2b_w; have h15 := R15_JJ_w2b_sigma_w; have hsb := sb45_3_w2b_w
    have ⟨fN, fA, fD, fHo, fHi, fVo, fVi⟩ := inp45_3_w2b_fields
    have cN : inp45_3_w2b.J0_N.card = 62305331595426648226840 := by rw [fN]; exact hsb.2.1
    have cA : inp45_3_w2b.J0_A.card = 33980866645279741040854 := by rw [fA]; exact hsb.2.2.1
    have cD : inp45_3_w2b.J0_D.card = 24709365655001304845169 := by rw [fD]; exact hsb.2.2.2.1
    have cHo : inp45_3_w2b.JH_out.card = 44533437908687626600716 := by rw [fHo]; exact J45_w2b_out_card
    have cHi : inp45_3_w2b.JH_in.card = 77414479840475749122275 := by rw [fHi]; exact J45_w2b_in_card
    have cVo : inp45_3_w2b.JV_out.card = 44533437908687626600716 := by rw [fVo]; exact J45_w2b_out_card
    have cVi : inp45_3_w2b.JV_in.card = 77414479840475749122275 := by rw [fVi]; exact J45_w2b_in_card
    rw [cN, cA, cD, cHo, cHi, cVo, cVi,
        h45.1, h45.2.1, h45.2.2.1, h45.2.2.2.1, h45.2.2.2.2.1, h45.2.2.2.2.2.1, h45.2.2.2.2.2.2,
        h15.1, h15.2.1, h15.2.2.1, h15.2.2.2.1, h15.2.2.2.2.1, h15.2.2.2.2.2.1, h15.2.2.2.2.2.2] at hw
    exact hw
  rw [R60_B_w2b_def]
  exact ⟨hraw.1, hraw.2.1, hraw.2.2.2.1, hraw.2.2.1, hraw.2.2.2.2.1, hraw.2.2.2.2.2.2, hraw.2.2.2.2.2.1⟩

private def strongPowPiCast_w2b {V : Type*} {G : SimpleGraph V} {d₁ d₂ : ℕ} (h : d₁ = d₂) :
    strongPowPi G d₁ ≃g strongPowPi G d₂ :=
  { toFun := fun w i => w (Fin.cast h.symm i)
    invFun := fun w i => w (Fin.cast h i)
    left_inv := fun w => by subst h; rfl
    right_inv := fun w => by subst h; rfl
    map_rel_iff' := by subst h; intro u v; rfl }

private def e165_w2b : Fin 3 → ℕ
  | ⟨0, _⟩ => 35
  | ⟨1, _⟩ => 70
  | ⟨2, _⟩ => 60

private theorem sum_e165_w2b : (∑ i : Fin 3, e165_w2b i) = 165 := by decide

@[irreducible] noncomputable def R3_165_w2b : ∀ i : Fin 3, Realisation Letter Letter.sep (strongPowPi C7 (e165_w2b i))
  | ⟨0, _⟩ => R35_B_w2b
  | ⟨1, _⟩ => R70_B_w2b
  | ⟨2, _⟩ => R60_B_w2b

@[irreducible] noncomputable def R165_w2b : Realisation Letter Letter.sep (strongPowPi C7 165) :=
  (Realisation.multiSubst e165_w2b R3_165_w2b BPZTables.S3b).mapIso (strongPowPiCast_w2b sum_e165_w2b)

theorem R165_w2b_def :
    R165_w2b = (Realisation.multiSubst e165_w2b R3_165_w2b BPZTables.S3b).mapIso (strongPowPiCast_w2b sum_e165_w2b) := by
  unfold R165_w2b; rfl

theorem R165_w2b_w :
    R165_w2b.w .B = 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815 ∧
    R165_w2b.w .N = 889236760749967305693922767538108613126287269546447462108524821298478249518869337792 ∧
    R165_w2b.w .A = 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311 ∧
    R165_w2b.w .D = 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216 ∧
    R165_w2b.w .O = 0 ∧
    R165_w2b.w .H = 266462465045892127496187656358617176878917280382787879797584067536160504537521031424 ∧
    R165_w2b.w .V = 266462465045892127496187656358617176878917280382787879797584067536160504537521031424 := by
  have hw35 := R35_B_w2b_w; have hw70 := R70_B_w2b_w; have hw60 := R60_B_w2b_w
  have h0 : R3_165_w2b 0 = R35_B_w2b := by unfold R3_165_w2b; rfl
  have h1 : R3_165_w2b 1 = R70_B_w2b := by unfold R3_165_w2b; rfl
  have h2 : R3_165_w2b 2 = R60_B_w2b := by unfold R3_165_w2b; rfl
  have h35_fn : ∀ l, (R3_165_w2b 0).w l = match l with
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
  have h70_fn : ∀ l, (R3_165_w2b 1).w l = match l with
      | .B => 748903653516972476587500512449819553 | .N => 370561865503707064531288970354589368
      | .A => 183716526628166491419509266817043655 | .D => 253915841996856723415262579852026626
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
  have h60_fn : ∀ l, (R3_165_w2b 2).w l = match l with
      | .B => 5545626971717559029474668820641 | .N => 2828362659432811767188861999980
      | .A => 1334415099173829739848172780027 | .D => 1831969738902695913102620892282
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
  have hprod : ∀ a : Letter, R165_w2b.w a =
      ((BPZTables.T3bList a).map fun x =>
        (R3_165_w2b 0).w (x 0) * (R3_165_w2b 1).w (x 1) * (R3_165_w2b 2).w (x 2)).sum := by
    intro a
    rw [R165_w2b_def, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists e165_w2b R3_165_w2b BPZTables.T3bList BPZTables.T3b_ok]
    refine congrArg List.sum (List.map_congr_left fun x _ => ?_)
    rw [Fin.prod_univ_three]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [hprod]; simp only [h35_fn, h70_fn, h60_fn]; rfl)

private def e660_w2b : Fin 4 → ℕ := fun _ => 165

private theorem sum_e660_w2b : (∑ i : Fin 4, e660_w2b i) = 660 := by decide

def m660Card_w2b : ℕ :=
  418256511540897938679855645519825879362566186984551933895134801815206442275725003563611622601682069247295867919840971919918975924821920986896992304231641005862372715105765115335541503996302899394212663199764289399650772801818378863249488385760369502355264985094000899091569590481413357781091793742958228940173691868825809219668166531503169

theorem m660Card_w2b_le_pi : m660Card_w2b ≤ (strongPowPi C7 660).indepNum := by
  have hcode := le_indepNum_multiCode_ofList e660_w2b (fun _ => R165_w2b) BPZTables.C4aList BPZTables.C4a_ok
  have hsum : (BPZTables.C4aList.map fun x => ∏ i : Fin 4, R165_w2b.w (x i)).sum = m660Card_w2b := by
    have hr := R165_w2b_w
    have hr_fn : ∀ l, R165_w2b.w l = match l with
        | .B => 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815
        | .N => 889236760749967305693922767538108613126287269546447462108524821298478249518869337792
        | .A => 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311
        | .D => 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216
        | .O => 0
        | .H => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424
        | .V => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424 := by
      intro l; cases l <;> simp [hr.1, hr.2.1, hr.2.2.1, hr.2.2.2.1, hr.2.2.2.2.1, hr.2.2.2.2.2.1, hr.2.2.2.2.2.2]
    have hprod : (BPZTables.C4aList.map fun x => ∏ i : Fin 4, R165_w2b.w (x i)) =
        BPZTables.C4aList.map fun x =>
          (match x 0 with
          | .B => 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815
          | .N => 889236760749967305693922767538108613126287269546447462108524821298478249518869337792
          | .A => 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311
          | .D => 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216
          | .O => 0
          | .H => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424
          | .V => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424) *
          (match x 1 with
          | .B => 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815
          | .N => 889236760749967305693922767538108613126287269546447462108524821298478249518869337792
          | .A => 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311
          | .D => 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216
          | .O => 0
          | .H => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424
          | .V => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424) *
          (match x 2 with
          | .B => 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815
          | .N => 889236760749967305693922767538108613126287269546447462108524821298478249518869337792
          | .A => 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311
          | .D => 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216
          | .O => 0
          | .H => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424
          | .V => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424) *
          (match x 3 with
          | .B => 4253820506384882965108112326907871389349831442234944918186943955812710501852750760815
          | .N => 889236760749967305693922767538108613126287269546447462108524821298478249518869337792
          | .A => 1711089415186441392664499541595859687606162233607066297475480415788239528393442101311
          | .D => 1821181431129066907713356650152276259192611546223042507603409212758538170334847097216
          | .O => 0
          | .H => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424
          | .V => 266462465045892127496187656358617176878917280382787879797584067536160504537521031424) := by
      refine List.map_congr_left fun x _ => ?_
      rw [Fin.prod_univ_four, hr_fn, hr_fn, hr_fn, hr_fn]
    rw [hprod]
    rfl
  exact le_trans (le_trans hsum.ge hcode) (le_of_eq (iso_indepNum_eq (strongPowPiCast_w2b sum_e660_w2b)))

theorem c7_lower_w2b_card :
    m660Card_w2b ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 660).indepNum :=
  m660Card_w2b_le_pi

def c7_lower_num_w2b : ℕ := 3258838151461088
def c7_lower_den_w2b : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
theorem c7_lower_w2b_pow_le :
    c7_lower_num_w2b ^ 660 ≤ c7_lower_den_w2b ^ 660 * m660Card_w2b :=
  nat_pow_le_of_ble rfl

theorem shannon_capacity_c7_lower_w2b :
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hm : m660Card_w2b ≤ (strongPow (SimpleGraph.cycleGraph 7) 660).indepNum := by
    rw [strongPow_indepNum_eq_pi (SimpleGraph.cycleGraph 7) 660]; exact m660Card_w2b_le_pi
  exact le_shannonCapacity_cycleGraph7_of_nat_pow (by decide) (by decide) hm c7_lower_w2b_pow_le

theorem c7_lower_w2b_gt_parity_peak :
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) := by
  norm_num [c7_lower_num_parity_peak, c7_lower_den_parity_peak, c7_lower_num_w2b, c7_lower_den_w2b]

set_option exponentiation.threshold 4096 in
theorem c7_lower_w2b_sharp :
    c7_lower_den_w2b ^ 660 * m660Card_w2b < (c7_lower_num_w2b + 1) ^ 660 :=
  Nat.le_of_ble_eq_true rfl

end ShannonC7
