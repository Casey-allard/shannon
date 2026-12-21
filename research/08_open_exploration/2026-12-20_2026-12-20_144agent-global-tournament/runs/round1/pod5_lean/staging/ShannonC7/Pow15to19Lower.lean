import ShannonC7.Pow8Lower
import ShannonC7.W2BLower

/-!
# Finite-Power Lower Bounds (`d = 15..19`) and Catalytic Separation `α(C₇^⊠2 ⊠ C₅) ≥ 23`

Pure-kernel Lean 4 formalization of:
1. `alpha_c7_pow15_ge_49496279 : 49496279 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 15).indepNum`
   (directly from `W2BJ15Data.J15_w2b`).
2. `s15_p0`: 19-bucket asymmetric `SepFamily` in `strongPowPi C7 15` constructed via
   `G10A` (`gao19Rules`), `W2BLower.J10w2b_out`/`J10w2b_in`, `het19Rules`, and `sig19`.
3. `alpha_c7_pow16_ge_150928469`, `alpha_c7_pow17_ge_499837158`,
   `alpha_c7_pow18_ge_1638223423`, and `alpha_c7_pow19_ge_5352795852`
   via `SepFamily.blockUnion_card_le_indepNum`.
4. `alpha_c7_pow2_prod_c5_ge_23 : 23 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5).indepNum`.
-/

namespace ShannonC7

open ShannonC7.TandonData ShannonC7.W2BJ15Data

/-! ## 1. `SepFamily` Isomorphism & Reindexing Helpers -/

private def sepFamilyMapIso {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} {ι : Type*} {sep : ι → ι → Bool}
    (F : SepFamily G ι sep) (e : G ≃g H) : SepFamily H ι sep where
  sets i := (F.sets i).map e.toEquiv.toEmbedding
  indep i := isIndepSet_map_iso e (F.indep i)
  separated i j hsep x hx y hy := by
    simp only [Finset.mem_map, Equiv.coe_toEmbedding, RelIso.coe_fn_toEquiv] at hx hy
    rcases hx with ⟨a, ha, rfl⟩
    rcases hy with ⟨b, hb, rfl⟩
    intro hclose
    apply F.separated i j hsep a ha b hb
    rcases hclose with heq | hadj
    · exact Or.inl (e.injective heq)
    · exact Or.inr (e.map_adj_iff.mp hadj)

private theorem sepFamilyMapIso_card {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} {ι : Type*} {sep : ι → ι → Bool}
    (F : SepFamily G ι sep) (e : G ≃g H) (i : ι) :
    ((sepFamilyMapIso F e).sets i).card = (F.sets i).card :=
  Finset.card_map _

private def sepFamilyReindex {V : Type*} {G : SimpleGraph V}
    {ι κ : Type*} {sep : ι → ι → Bool} (F : SepFamily G ι sep)
    (f : κ → ι) (sep' : κ → κ → Bool)
    (hsep : ∀ i j : κ, sep' i j = true → sep (f i) (f j) = true) :
    SepFamily G κ sep' where
  sets k := F.sets (f k)
  indep k := F.indep (f k)
  separated i j hij := F.separated (f i) (f j) (hsep i j hij)

private theorem sepFamilyReindex_card {V : Type*} {G : SimpleGraph V}
    {ι κ : Type*} {sep : ι → ι → Bool} (F : SepFamily G ι sep)
    (f : κ → ι) (sep' : κ → κ → Bool)
    (hsep : ∀ i j : κ, sep' i j = true → sep (f i) (f j) = true) (k : κ) :
    ((sepFamilyReindex F f sep' hsep).sets k).card = (F.sets (f k)).card :=
  rfl

/-! ## 2. Fifteenth-Power Lower Bound (`α(C₇^⊠15) ≥ 49,496,279`) -/

/-- Pure-kernel certification of `α(C₇^⊠15) ≥ 49,496,279` via `W2BJ15Data.J15_w2b`. -/
theorem alpha_c7_pow15_ge_49496279 :
    49496279 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 15).indepNum := by
  have iso15 : strongPowPi C7 15 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 15 :=
    (strongPowEquivPi C7 15).symm.trans
      ((strongPowCongr c7IsoCycleGraph 15).trans (strongPowEquivPi (SimpleGraph.cycleGraph 7) 15))
  rw [← iso_indepNum_eq iso15, ← J15_w2b_card]
  exact J15_w2b_indep.card_le_indepNum

/-! ## 3. Asymmetric 19-Bucket `s15_p0` `SepFamily` in `C₇^⊠15` -/

private def sep_p0 (i j : Fin 19) : Bool :=
  match i.val, j with
  | 0, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 16 || j.val == 17 || j.val == 18
  | 1, j => j.val == 0 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 2, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 17 || j.val == 18
  | 3, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 4, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 5, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 6, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17
  | 7, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 8, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 9, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 10, j => j.val == 1 || j.val == 2 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 11, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 12, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 13, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 14, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 15, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17
  | 16, j => j.val == 0 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 17, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | _, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17

private def sig19_15 : Fin 19 → Fin 19
  | 0 => 0
  | 1 => 2
  | 2 => 1
  | 3 => 4
  | 4 => 3
  | 5 => 6
  | 6 => 5
  | 7 => 7
  | 8 => 9
  | 9 => 8
  | 10 => 11
  | 11 => 10
  | 12 => 14
  | 13 => 15
  | 14 => 12
  | 15 => 13
  | 16 => 16
  | 17 => 17
  | _ => 18

private def sep_p1 (i j : Fin 19) : Bool :=
  sep_p0 (sig19_15 i) (sig19_15 j)

private def g15_HA : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty))
private def g15_VA : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty .empty .empty) .empty .empty))
private def g15_HB : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) .empty .empty) .empty)
private def g15_VB : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty)) .empty .empty) (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty) .empty .empty .empty) .empty)
private def g15_HC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty))
private def g15_VC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty))
private def g15_X001 : Trie7 5 := (.node (.node (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty))) .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty)) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) .empty) .empty))
private def g15_X002 : Trie7 5 := (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty .empty .empty .empty)))
private def g15_X010 : Trie7 5 := (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty))) .empty .empty) .empty)
private def g15_X020 : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty (.node .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) .empty .empty) (.node .empty .empty .empty .empty (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) .empty) (.node .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) .empty .empty .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty) .empty .empty .empty .empty) .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty))
private def g15_X100 : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .leaf .empty .leaf) .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty) .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty) .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty))
private def g15_X101 : Trie7 5 := (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) .empty))
private def g15_X200 : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) .empty .empty .empty .empty .empty) .empty .empty))
private def g15_X202 : Trie7 5 := .empty

private def g5_19Tries15 : Fin 19 → Trie7 5
  | 0 => g5_B
  | 1 => g15_HA
  | 2 => g15_VA
  | 3 => g15_HB
  | 4 => g15_VB
  | 5 => g15_HC
  | 6 => g15_VC
  | 7 => g5_N
  | 8 => g15_X001
  | 9 => g15_X002
  | 10 => g15_X010
  | 11 => g15_X020
  | 12 => g15_X100
  | 13 => g15_X101
  | 14 => g15_X200
  | 15 => g15_X202
  | 16 => g15_HA
  | 17 => g15_VB
  | _ => g15_VC

private theorem g5_19Tries15_check : checkTrieFamily g5_19Tries15 sep_p0 = true := rfl

@[irreducible] private def g5_19SepP0 : SepFamily (strongPow C7 5) (Fin 19) sep_p0 :=
  sepFamilyOfTrie7 g5_19Tries15 sep_p0 g5_19Tries15_check

private theorem g5_19SepP0_card (i : Fin 19) :
    (g5_19SepP0.sets i).card = (g5_19Tries15 i).card := by
  unfold g5_19SepP0
  exact sepFamilyOfTrie7_card g5_19Tries15 sep_p0 g5_19Tries15_check i

@[irreducible] private def sg5_19SepP1 : SepFamily (strongPow C7 5) (Fin 19) sep_p1 :=
  sepFamilyReindex g5_19SepP0 sig19_15 sep_p1 (fun _ _ h => h)

private theorem sg5_19SepP1_card (i : Fin 19) :
    (sg5_19SepP1.sets i).card = (g5_19Tries15 (sig19_15 i)).card := by
  unfold sg5_19SepP1
  exact g5_19SepP0_card (sig19_15 i)

private def gao19Rules15 : Fin 19 → List (Fin 19 × Fin 19)
  | 0 => [(0, 0), (1, 8), (1, 10), (1, 12), (1, 13), (3, 8), (3, 10), (3, 12), (3, 13), (5, 8), (5, 10), (5, 12), (5, 13), (2, 9), (2, 11), (2, 14), (2, 15), (4, 9), (4, 11), (4, 14), (4, 15), (6, 9), (6, 11), (6, 14), (6, 15), (8, 2), (8, 4), (8, 6), (10, 2), (10, 4), (10, 6), (12, 2), (12, 4), (12, 6), (13, 2), (13, 4), (13, 6), (9, 1), (9, 3), (9, 5), (11, 1), (11, 3), (11, 5), (14, 1), (14, 3), (14, 5), (15, 1), (15, 3), (15, 5)]
  | 1 => [(1, 7), (7, 2)]
  | 2 => [(2, 7), (7, 1)]
  | 3 => [(3, 7), (7, 4)]
  | 4 => [(4, 7), (7, 3)]
  | 5 => [(5, 7), (7, 6)]
  | 6 => [(6, 7), (7, 5)]
  | 7 => [(7, 7), (8, 8), (8, 10), (8, 12), (8, 13), (8, 9), (8, 11), (8, 14), (8, 15), (10, 8), (10, 10), (10, 12), (10, 13), (10, 9), (10, 11), (10, 14), (10, 15), (12, 8), (12, 10), (12, 12), (12, 13), (12, 9), (12, 11), (12, 14), (12, 15), (13, 8), (13, 10), (13, 12), (13, 13), (13, 9), (13, 11), (13, 14), (13, 15), (9, 8), (9, 10), (9, 12), (9, 13), (9, 9), (9, 11), (9, 14), (9, 15), (11, 8), (11, 10), (11, 12), (11, 13), (11, 9), (11, 11), (11, 14), (11, 15), (14, 8), (14, 10), (14, 12), (14, 13), (14, 9), (14, 11), (14, 14), (14, 15), (15, 8), (15, 10), (15, 12), (15, 13), (15, 9), (15, 11), (15, 14), (15, 15)]
  | 8 => [(8, 7), (7, 9)]
  | 9 => [(9, 7), (7, 8)]
  | 10 => [(10, 7), (7, 11)]
  | 11 => [(11, 7), (7, 10)]
  | 12 => [(12, 7), (7, 14)]
  | 13 => [(13, 7), (7, 15)]
  | 14 => [(14, 7), (7, 12)]
  | 15 => [(15, 7), (7, 13)]
  | 16 => [(16, 7), (7, 16)]
  | 17 => [(17, 7), (7, 17)]
  | _ => [(18, 7), (7, 18)]

private theorem gao19Rules15_check :
    SepFamily.checkComposeRules sep_p1 sep_p0 sep_p1 gao19Rules15 = true := rfl

@[irreducible] private def g10aSepP1Prod : SepFamily (strongPow C7 5 ⊠ strongPow C7 5) (Fin 19) sep_p1 :=
  SepFamily.compose sg5_19SepP1 g5_19SepP0 gao19Rules15
    (SepFamily.checkComposeRules_indep gao19Rules15_check)
    (SepFamily.checkComposeRules_sep gao19Rules15_check)

private def iso5_5_pi10 : (strongPow C7 5 ⊠ strongPow C7 5) ≃g strongPowPi C7 10 :=
  (strongProdCongr (strongPowEquivPi C7 5) (strongPowEquivPi C7 5)).trans
    (strongPowPiAppendIso C7 5 5)

@[irreducible] private def g10aSepP1 : SepFamily (strongPowPi C7 10) (Fin 19) sep_p1 :=
  sepFamilyMapIso g10aSepP1Prod iso5_5_pi10

private theorem g10aSepP1_card (k : Fin 19) :
    (g10aSepP1.sets k).card =
      ((gao19Rules15 k).map (fun p => (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum := by
  unfold g10aSepP1 g10aSepP1Prod
  rw [sepFamilyMapIso_card, SepFamily.compose_card]
  simp only [sg5_19SepP1_card, g5_19SepP0_card]

-- Containment of `g10aSepP1.sets 7` inside `R10.P .N = X0_10` for `J10w2b_out_sep_R10N`
private theorem sub_g5N_tX05 : g5_N.isSubset tX05 = true := rfl
private theorem sub_X001_tX15 : g15_X001.isSubset tX15 = true := rfl
private theorem sub_X002_tX15 : g15_X002.isSubset tX15 = true := rfl
private theorem sub_X010_tX15 : g15_X010.isSubset tX15 = true := rfl
private theorem sub_X020_tX15 : g15_X020.isSubset tX15 = true := rfl
private theorem sub_X100_tX15 : g15_X100.isSubset tX15 = true := rfl
private theorem sub_X101_tX15 : g15_X101.isSubset tX15 = true := rfl
private theorem sub_X200_tX15 : g15_X200.isSubset tX15 = true := rfl
private theorem sub_X202_tX15 : g15_X202.isSubset tX15 = true := rfl

private theorem iso5_5_pi10_mem_prodSet {A B : Trie7 5}
    {u v : StrongPowV (ZMod 7) 5} (hu : u ∈ A.toFinset) (hv : v ∈ B.toFinset) :
    iso5_5_pi10 (u, v) ∈ prodSet (piSet5 A) (piSet5 B) := by
  rw [prodSet_def, Finset.mem_map]
  refine ⟨((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v), Finset.mem_product.mpr ⟨?_, ?_⟩, ?_⟩
  · rw [piSet5_def, Finset.mem_map]
    exact ⟨u, hu, rfl⟩
  · rw [piSet5_def, Finset.mem_map]
    exact ⟨v, hv, rfl⟩
  · rfl

private theorem x1_subset_tX15 (i : Fin 19) (hi : 8 ≤ i.val ∧ i.val ≤ 15) :
    (g5_19Tries15 i).toFinset ⊆ tX15.toFinset := by
  rcases i with ⟨v, hv⟩
  dsimp only at hi
  match v, hi with
  | 8, _ => exact Trie7.toFinset_subset_of_isSubset sub_X001_tX15
  | 9, _ => exact Trie7.toFinset_subset_of_isSubset sub_X002_tX15
  | 10, _ => exact Trie7.toFinset_subset_of_isSubset sub_X010_tX15
  | 11, _ => exact Trie7.toFinset_subset_of_isSubset sub_X020_tX15
  | 12, _ => exact Trie7.toFinset_subset_of_isSubset sub_X100_tX15
  | 13, _ => exact Trie7.toFinset_subset_of_isSubset sub_X101_tX15
  | 14, _ => exact Trie7.toFinset_subset_of_isSubset sub_X200_tX15
  | 15, _ => exact Trie7.toFinset_subset_of_isSubset sub_X202_tX15

private theorem g10aSepP1_7_sub_R10N : g10aSepP1.sets 7 ⊆ R10.P .N := by
  rw [R10_N_eq_X0_10, X0_10]
  intro w hw
  unfold g10aSepP1 sepFamilyMapIso g10aSepP1Prod SepFamily.compose at hw
  dsimp only at hw
  rw [Finset.mem_map] at hw
  rcases hw with ⟨⟨u, v⟩, huv, rfl⟩
  rw [SepFamily.mem_blockUnion] at huv
  rcases huv with ⟨⟨a, b⟩, hab, hmem⟩
  rw [Finset.mem_product] at hmem
  rcases hmem with ⟨hu, hv⟩
  have hu' : u ∈ (g5_19Tries15 (sig19_15 a)).toFinset := by
    unfold sg5_19SepP1 sepFamilyReindex g5_19SepP0 sepFamilyOfTrie7 at hu
    exact hu
  have hv' : v ∈ (g5_19Tries15 b).toFinset := by
    unfold g5_19SepP0 sepFamilyOfTrie7 at hv
    exact hv
  have hcheck : (gao19Rules15 7).all (fun p =>
      ((p.1 == 7 && p.2 == 7) ||
       ((8 ≤ p.1.val && p.1.val ≤ 15) && (8 ≤ p.2.val && p.2.val ≤ 15)))) = true := rfl
  have hp := List.all_eq_true.mp hcheck (a, b) hab
  simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hp
  rcases hp with ⟨rfl, rfl⟩ | ⟨⟨ha1, ha2⟩, ⟨hb1, hb2⟩⟩
  · refine Finset.mem_union.mpr (Or.inl (iso5_5_pi10_mem_prodSet ?_ ?_))
    · exact Trie7.toFinset_subset_of_isSubset sub_g5N_tX05 hu'
    · exact Trie7.toFinset_subset_of_isSubset sub_g5N_tX05 hv'
  · have hsig_all : (List.finRange 19).all (fun x =>
        !(8 ≤ x.val && x.val ≤ 15) ||
        (8 ≤ (sig19_15 x).val && (sig19_15 x).val ≤ 15)) = true := rfl
    have hsig_x := List.all_eq_true.mp hsig_all a (List.mem_finRange a)
    simp only [ha1, ha2, decide_true, Bool.and_self, Bool.not_true, Bool.false_or,
      Bool.and_eq_true, decide_eq_true_eq] at hsig_x
    refine Finset.mem_union.mpr (Or.inr (iso5_5_pi10_mem_prodSet ?_ ?_))
    · exact x1_subset_tX15 (sig19_15 a) hsig_x hu'
    · exact x1_subset_tX15 b ⟨hb1, hb2⟩ hv'

private theorem j10Out_sep_g10a7 :
    ∀ x ∈ J10w2b_out, ∀ y ∈ g10aSepP1.sets 7, ¬ (x = y ∨ (strongPowPi C7 10).Adj x y) :=
  fun x hx y hy => J10w2b_out_sep_R10N x hx y (g10aSepP1_7_sub_R10N hy)

private def proj19 (i : Fin 32) : Fin 19 :=
  if h1 : i.val < 19 then ⟨i.val, h1⟩
  else if h2 : i.val < 28 then ⟨i.val - 12, by omega⟩
  else 0

private def sep_het (i j : Fin 32) : Bool :=
  if i.val < 28 && j.val < 28 then sep_p1 (proj19 i) (proj19 j)
  else if ((i.val == 28 || i.val == 29) && (j.val == 7 || j.val == 19 || j.val == 30 || j.val == 31)) then true
  else if ((j.val == 28 || j.val == 29) && (i.val == 7 || i.val == 19 || i.val == 30 || i.val == 31)) then true
  else false

private def extLSets (i : Fin 32) : Finset (Fin 10 → ZMod 7) :=
  if h1 : i.val < 19 then g10aSepP1.sets ⟨i.val, h1⟩
  else if h2 : i.val < 28 then g10aSepP1.sets ⟨i.val - 12, by omega⟩
  else if i.val < 30 then J10w2b_out
  else J10w2b_in

private theorem extLSets_lt28 {i : Fin 32} (hi : i.val < 28) :
    extLSets i = g10aSepP1.sets (proj19 i) := by
  unfold extLSets proj19
  split_ifs with h1 <;> rfl

private theorem extLSets_eq_out {i : Fin 32} (hi : i.val = 28 ∨ i.val = 29) :
    extLSets i = J10w2b_out := by
  unfold extLSets
  rcases hi with h | h <;> simp [h]

private theorem extLSets_eq_in {i : Fin 32} (hi : i.val = 30 ∨ i.val = 31) :
    extLSets i = J10w2b_in := by
  unfold extLSets
  rcases hi with h | h <;> simp [h]

private theorem extLSets_eq_7 {i : Fin 32} (hi : i.val = 7 ∨ i.val = 19) :
    extLSets i = g10aSepP1.sets 7 := by
  rw [extLSets_lt28 (by omega)]
  rcases hi with h | h
  · have : proj19 i = 7 := Fin.ext (by simp [proj19, h])
    rw [this]
  · have : proj19 i = 7 := Fin.ext (by simp [proj19, h])
    rw [this]

private theorem not_close_symm {V : Type*} {G : SimpleGraph V} {x y : V}
    (h : ¬ (x = y ∨ G.Adj x y)) : ¬ (y = x ∨ G.Adj y x) :=
  fun hc => h (hc.imp Eq.symm SimpleGraph.Adj.symm)

@[irreducible] private def extLSep : SepFamily (strongPowPi C7 10) (Fin 32) sep_het where
  sets := extLSets
  indep i := by
    unfold extLSets
    split_ifs
    · exact g10aSepP1.indep _
    · exact g10aSepP1.indep _
    · exact J10w2b_out_indep
    · exact J10w2b_in_indep
  separated i j hsep x hx y hy := by
    unfold sep_het at hsep
    split_ifs at hsep with h28 hlr hrl
    · simp only [Bool.and_eq_true, decide_eq_true_eq] at h28
      rw [extLSets_lt28 h28.1] at hx
      rw [extLSets_lt28 h28.2] at hy
      exact g10aSepP1.separated (proj19 i) (proj19 j) hsep x hx y hy
    · simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hlr
      rw [extLSets_eq_out hlr.1] at hx
      rcases hlr.2 with ((h7 | h19) | h30) | h31
      · rw [extLSets_eq_7 (Or.inl h7)] at hy
        exact j10Out_sep_g10a7 x hx y hy
      · rw [extLSets_eq_7 (Or.inr h19)] at hy
        exact j10Out_sep_g10a7 x hx y hy
      · rw [extLSets_eq_in (Or.inl h30)] at hy
        exact J10w2b_out_sep_in x hx y hy
      · rw [extLSets_eq_in (Or.inr h31)] at hy
        exact J10w2b_out_sep_in x hx y hy
    · simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hrl
      rw [extLSets_eq_out hrl.1] at hy
      rcases hrl.2 with ((h7 | h19) | h30) | h31
      · rw [extLSets_eq_7 (Or.inl h7)] at hx
        exact not_close_symm (j10Out_sep_g10a7 y hy x hx)
      · rw [extLSets_eq_7 (Or.inr h19)] at hx
        exact not_close_symm (j10Out_sep_g10a7 y hy x hx)
      · rw [extLSets_eq_in (Or.inl h30)] at hx
        exact not_close_symm (J10w2b_out_sep_in y hy x hx)
      · rw [extLSets_eq_in (Or.inr h31)] at hx
        exact not_close_symm (J10w2b_out_sep_in y hy x hx)

private def extLCard : Fin 32 → ℕ := fun i =>
  if h1 : i.val < 19 then
    ((gao19Rules15 ⟨i.val, h1⟩).map (fun p =>
      (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum
  else if h2 : i.val < 28 then
    ((gao19Rules15 ⟨i.val - 12, by omega⟩).map (fun p =>
      (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum
  else if i.val < 30 then 27488
  else 107265

private theorem extLSep_card (i : Fin 32) : (extLSep.sets i).card = extLCard i := by
  unfold extLSep
  change (extLSets i).card = extLCard i
  unfold extLSets extLCard
  split_ifs
  · exact g10aSepP1_card _
  · exact g10aSepP1_card _
  · exact J10w2b_out_card
  · exact J10w2b_in_card

private def het19Rules15 : Fin 19 → List (Fin 32 × Fin 19)
  | 0 => [(0, 0), (1, 8), (1, 10), (1, 12), (1, 13), (3, 8), (3, 10), (3, 12), (3, 13), (5, 8), (5, 10), (5, 12), (5, 13), (2, 9), (2, 11), (2, 14), (2, 15), (4, 9), (4, 11), (4, 14), (4, 15), (6, 9), (6, 11), (6, 14), (6, 15), (8, 2), (8, 4), (8, 6), (10, 2), (10, 4), (10, 6), (12, 2), (12, 4), (12, 6), (13, 2), (13, 4), (13, 6), (9, 1), (9, 3), (9, 5), (11, 1), (11, 3), (11, 5), (14, 1), (14, 3), (14, 5), (15, 1), (15, 3), (15, 5)]
  | 1 => [(1, 7), (7, 2)]
  | 2 => [(2, 7), (7, 1)]
  | 3 => [(3, 7), (7, 4)]
  | 4 => [(4, 7), (7, 3)]
  | 5 => [(5, 7), (7, 6)]
  | 6 => [(6, 7), (7, 5)]
  | 7 => [(19, 7), (28, 8), (28, 10), (28, 12), (28, 13), (29, 9), (29, 11), (29, 14), (29, 15)]
  | 8 => [(20, 7), (31, 9)]
  | 9 => [(21, 7), (30, 8)]
  | 10 => [(22, 7), (31, 11)]
  | 11 => [(23, 7), (30, 10)]
  | 12 => [(24, 7), (31, 14)]
  | 13 => [(25, 7), (31, 15)]
  | 14 => [(26, 7), (30, 12)]
  | 15 => [(27, 7), (30, 13)]
  | 16 => [(16, 7), (7, 16)]
  | 17 => [(17, 7), (7, 17)]
  | _ => [(18, 7), (7, 18)]

private theorem het19Rules15_check :
    SepFamily.checkComposeRules sep_het sep_p0 sep_p1 het19Rules15 = true := rfl

@[irreducible] private def s15SepP1Prod : SepFamily (strongPowPi C7 10 ⊠ strongPow C7 5) (Fin 19) sep_p1 :=
  SepFamily.compose extLSep g5_19SepP0 het19Rules15
    (SepFamily.checkComposeRules_indep het19Rules15_check)
    (SepFamily.checkComposeRules_sep het19Rules15_check)

private def iso10_5_pi15 : (strongPowPi C7 10 ⊠ strongPow C7 5) ≃g strongPowPi C7 15 :=
  (strongProdCongr (RelIso.refl _) (strongPowEquivPi C7 5)).trans
    (strongPowPiAppendIso C7 10 5)

@[irreducible] private def s15SepP1 : SepFamily (strongPowPi C7 15) (Fin 19) sep_p1 :=
  sepFamilyMapIso s15SepP1Prod iso10_5_pi15

@[irreducible] private def s15SepP0 : SepFamily (strongPowPi C7 15) (Fin 19) sep_p0 :=
  sepFamilyReindex s15SepP1 sig19_15 sep_p0 (by
    intro i j hij
    change sep_p0 (sig19_15 (sig19_15 i)) (sig19_15 (sig19_15 j)) = true
    have hinv : ∀ x : Fin 19, sig19_15 (sig19_15 x) = x := by decide
    rw [hinv i, hinv j]
    exact hij)

private def s15Card : Fin 19 → ℕ
  | 0 => 46990439
  | 1 => 939231
  | 2 => 939231
  | 3 => 939231
  | 4 => 939231
  | 5 => 626154
  | 6 => 626154
  | 7 => 35275258
  | 8 => 2517064
  | 9 => 629266
  | 10 => 943899
  | 11 => 4404862
  | 12 => 4090229
  | 13 => 629266
  | 14 => 943899
  | 15 => 0
  | 16 => 939231
  | 17 => 939231
  | _ => 626154

private theorem s15Card_check :
    (List.finRange 19).all (fun k =>
      ((het19Rules15 (sig19_15 k)).map (fun p => extLCard p.1 * (g5_19Tries15 p.2).card)).sum ==
        s15Card k) = true := rfl

private theorem s15SepP0_card (k : Fin 19) : (s15SepP0.sets k).card = s15Card k := by
  unfold s15SepP0 sepFamilyReindex s15SepP1 s15SepP1Prod
  dsimp only
  rw [sepFamilyMapIso_card, SepFamily.compose_card]
  simp only [extLSep_card, g5_19SepP0_card]
  have h := List.all_eq_true.mp s15Card_check k (List.mem_finRange k)
  exact beq_iff_eq.mp h

/-! ## 4. Singleton `SepFamily` Helpers & Powers `d = 16..19` -/

private theorem strongPow_pi_add_cycleGraph7 (a b : ℕ) :
    (strongPowPi C7 a ⊠ strongPow C7 b).indepNum =
      (strongPowPi (SimpleGraph.cycleGraph 7) (a + b)).indepNum := by
  have iso1 : (strongPowPi C7 a ⊠ strongPow C7 b) ≃g strongPowPi C7 (a + b) :=
    (strongProdCongr (RelIso.refl _) (strongPowEquivPi C7 b)).trans
      (strongPowPiAppendIso C7 a b)
  have iso2 : strongPowPi C7 (a + b) ≃g strongPowPi (SimpleGraph.cycleGraph 7) (a + b) :=
    (strongPowEquivPi C7 (a + b)).symm.trans
      ((strongPowCongr c7IsoCycleGraph (a + b)).trans
        (strongPowEquivPi (SimpleGraph.cycleGraph 7) (a + b)))
  rw [iso_indepNum_eq iso1, iso_indepNum_eq iso2]

private def checkSingletons {V : Type*} (G : SimpleGraph V) [DecidableEq V] [DecidableRel G.Adj]
    {n : ℕ} (v : Fin n → V) (sep : Fin n → Fin n → Bool) : Bool :=
  (List.finRange n).all (fun i =>
    (List.finRange n).all (fun j => !(sep i j) || decide (¬ (v i = v j ∨ G.Adj (v i) (v j)))))

private def sepFamilyOfSingletons {V : Type*} (G : SimpleGraph V) [DecidableEq V] [DecidableRel G.Adj]
    {n : ℕ} (v : Fin n → V) (sep : Fin n → Fin n → Bool)
    (hcheck : checkSingletons G v sep = true) :
    SepFamily G (Fin n) sep where
  sets i := {v i}
  indep i := by simp
  separated i j hij x hx y hy := by
    simp only [Finset.mem_singleton] at hx hy
    subst hx; subst hy
    have h := List.all_eq_true.mp (List.all_eq_true.mp hcheck i (List.mem_finRange i)) j (List.mem_finRange j)
    simp only [hij, Bool.not_true, Bool.false_or, decide_eq_true_eq] at h
    exact h

private theorem sepFamilyOfSingletons_card {V : Type*} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] {n : ℕ} (v : Fin n → V) (sep : Fin n → Fin n → Bool)
    (hcheck : checkSingletons G v sep = true) (i : Fin n) :
    ((sepFamilyOfSingletons G v sep hcheck).sets i).card = 1 :=
  Finset.card_singleton _

private def sep1 (i j : Fin 7) : Bool :=
  match i.val, j with
  | 0, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5
  | 1, j => j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6
  | 2, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6
  | 3, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6
  | 4, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 6
  | 5, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3
  | _, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4

private def v1 (i : Fin 7) : StrongPowV (ZMod 7) 1 := ((i.val : ZMod 7), PUnit.unit)

private theorem v1_check : checkSingletons (strongPow C7 1) v1 sep1 = true := rfl

private def c7_1SepFamily : SepFamily (strongPow C7 1) (Fin 7) sep1 :=
  sepFamilyOfSingletons (strongPow C7 1) v1 sep1 v1_check

private theorem c7_1SepFamily_card (i : Fin 7) : (c7_1SepFamily.sets i).card = 1 :=
  sepFamilyOfSingletons_card _ _ _ v1_check i

private def chosenBlocks16 : List (Fin 19 × Fin 7) := [(0, 4), (0, 6), (2, 0), (3, 3), (5, 3), (7, 1), (8, 1), (9, 2), (10, 1), (11, 2), (12, 1), (13, 1), (14, 2), (16, 3), (16, 5), (17, 0), (17, 5), (18, 0), (18, 5)]

private theorem chosenBlocks16_pw :
    chosenBlocks16.Pairwise (fun p q => sep_p0 p.1 q.1 = true ∨ sep1 p.2 q.2 = true) :=
  SepFamily.checkBlocks_sound rfl

private theorem chosenBlocks16_sum :
    (chosenBlocks16.map (fun p => s15Card p.1 * 1)).sum = 150928469 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠16) ≥ 150,928,469`. -/
theorem alpha_c7_pow16_ge_150928469 :
    150928469 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 16).indepNum := by
  rw [show (16 : ℕ) = 15 + 1 from rfl, ← strongPow_pi_add_cycleGraph7 15 1]
  have h := SepFamily.blockUnion_card_le_indepNum s15SepP0 c7_1SepFamily
    chosenBlocks16 chosenBlocks16_pw
  simp only [s15SepP0_card, c7_1SepFamily_card] at h
  rwa [chosenBlocks16_sum] at h

private def sep2 (i j : Fin 49) : Bool :=
  match i.val, j with
  | 0, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47
  | 1, j => j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 2, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 46 || j.val == 47 || j.val == 48
  | 3, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 47 || j.val == 48
  | 4, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 48
  | 5, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45
  | 6, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46
  | 7, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 8, j => j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 9, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 10, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 11, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 12, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 13, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 14, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 15, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 16, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 17, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 18, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 19, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 20, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 21, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 22, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 23, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 24, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 25, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 26, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 27, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 28, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 29, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 30, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 31, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 32, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 33, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 34, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 35, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47
  | 36, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 37, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 46 || j.val == 47 || j.val == 48
  | 38, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 47 || j.val == 48
  | 39, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 48
  | 40, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45
  | 41, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46
  | 42, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 44 || j.val == 45 || j.val == 46 || j.val == 47
  | 43, j => j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 38 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 45 || j.val == 46 || j.val == 47 || j.val == 48
  | 44, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 39 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 46 || j.val == 47 || j.val == 48
  | 45, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 40 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 47 || j.val == 48
  | 46, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 41 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 48
  | 47, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 35 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 42 || j.val == 43 || j.val == 44 || j.val == 45
  | _, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18 || j.val == 19 || j.val == 20 || j.val == 21 || j.val == 22 || j.val == 23 || j.val == 24 || j.val == 25 || j.val == 26 || j.val == 27 || j.val == 28 || j.val == 29 || j.val == 30 || j.val == 31 || j.val == 32 || j.val == 33 || j.val == 34 || j.val == 36 || j.val == 37 || j.val == 38 || j.val == 39 || j.val == 43 || j.val == 44 || j.val == 45 || j.val == 46

private def v2 (i : Fin 49) : StrongPowV (ZMod 7) 2 :=
  (((i.val / 7 : ℕ) : ZMod 7), ((i.val % 7 : ℕ) : ZMod 7), PUnit.unit)

private theorem v2_check : checkSingletons (strongPow C7 2) v2 sep2 = true := rfl

private def c7_2SepFamily : SepFamily (strongPow C7 2) (Fin 49) sep2 :=
  sepFamilyOfSingletons (strongPow C7 2) v2 sep2 v2_check

private theorem c7_2SepFamily_card (i : Fin 49) : (c7_2SepFamily.sets i).card = 1 :=
  sepFamilyOfSingletons_card _ _ _ v2_check i

private def chosenBlocks17 : List (Fin 19 × Fin 49) := [(0, 4), (0, 18), (0, 23), (0, 28), (0, 33), (0, 38), (0, 43), (0, 48), (2, 3), (2, 17), (2, 22), (2, 27), (3, 0), (3, 12), (3, 35), (3, 47), (5, 0), (5, 12), (7, 7), (7, 9), (8, 9), (8, 14), (9, 8), (9, 13), (10, 9), (10, 14), (11, 8), (11, 13), (12, 9), (12, 14), (13, 9), (13, 14), (14, 8), (14, 13), (16, 0), (16, 12), (16, 32), (16, 35), (16, 37), (16, 47), (17, 3), (17, 17), (17, 22), (17, 27), (17, 32), (17, 37), (18, 3), (18, 17), (18, 22), (18, 27), (18, 32), (18, 35), (18, 37), (18, 47)]

private theorem chosenBlocks17_pw :
    chosenBlocks17.Pairwise (fun p q => sep_p0 p.1 q.1 = true ∨ sep2 p.2 q.2 = true) :=
  SepFamily.checkBlocks_sound rfl

private theorem chosenBlocks17_sum :
    (chosenBlocks17.map (fun p => s15Card p.1 * 1)).sum = 499837158 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠17) ≥ 499,837,158`. -/
theorem alpha_c7_pow17_ge_499837158 :
    499837158 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 17).indepNum := by
  rw [show (17 : ℕ) = 15 + 2 from rfl, ← strongPow_pi_add_cycleGraph7 15 2]
  have h := SepFamily.blockUnion_card_le_indepNum s15SepP0 c7_2SepFamily
    chosenBlocks17 chosenBlocks17_pw
  simp only [s15SepP0_card, c7_2SepFamily_card] at h
  rwa [chosenBlocks17_sum] at h

private def sep_g3 (i j : Fin 11) : Bool :=
  match i.val, j with
  | 0, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10
  | 1, j => j.val == 0 || j.val == 2 || j.val == 3 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10
  | 2, j => j.val == 0 || j.val == 1 || j.val == 3 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10
  | 3, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10
  | 4, j => j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10
  | 5, j => j.val == 0 || j.val == 2 || j.val == 4 || j.val == 6 || j.val == 8 || j.val == 10
  | 6, j => j.val == 0 || j.val == 1 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 9
  | 7, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 8 || j.val == 9
  | 8, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 10
  | 9, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 10
  | _, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 8 || j.val == 9
private def g3Rich_0 : Trie7 3 := (.node (.node .empty (.node .empty .empty .leaf .empty .leaf .empty .empty) .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .leaf .empty .empty .empty .empty)) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) (.node (.node .empty .empty .empty .leaf .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty) .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty)) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty))
private def g3Rich_1 : Trie7 3 := (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty))
private def g3Rich_2 : Trie7 3 := (.node .empty (.node .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty (.node .empty .empty .empty .empty .leaf .empty .empty)))
private def g3Rich_3 : Trie7 3 := (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty) .empty .empty)
private def g3Rich_4 : Trie7 3 := (.node (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .leaf)) (.node .empty (.node .empty .empty .empty .leaf .empty .empty .empty) (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty (.node .empty .empty .empty .empty .leaf .empty .empty)) (.node (.node .empty .leaf .empty .empty .empty .empty .leaf) .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .leaf .empty .empty)) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .leaf .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty)) (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .leaf .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty)))
private def g3Rich_5 : Trie7 3 := (.node .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty))
private def g3Rich_6 : Trie7 3 := (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) .empty)
private def g3Rich_7 : Trie7 3 := (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty)
private def g3Rich_8 : Trie7 3 := (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty))
private def g3Rich_9 : Trie7 3 := (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty))
private def g3Rich_10 : Trie7 3 := (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty)

private def g3RichTries : Fin 11 → Trie7 3
  | 0 => g3Rich_0
  | 1 => g3Rich_1
  | 2 => g3Rich_2
  | 3 => g3Rich_3
  | 4 => g3Rich_4
  | 5 => g3Rich_5
  | 6 => g3Rich_6
  | 7 => g3Rich_7
  | 8 => g3Rich_8
  | 9 => g3Rich_9
  | _ => g3Rich_10

private theorem g3RichTries_check : checkTrieFamily g3RichTries sep_g3 = true := rfl

private def g3RichSepFamily : SepFamily (strongPow C7 3) (Fin 11) sep_g3 :=
  sepFamilyOfTrie7 g3RichTries sep_g3 g3RichTries_check

private theorem g3RichSepFamily_card (i : Fin 11) :
    (g3RichSepFamily.sets i).card = (g3RichTries i).card :=
  sepFamilyOfTrie7_card g3RichTries sep_g3 g3RichTries_check i

private def chosenBlocks18 : List (Fin 19 × Fin 11) := [(0, 0), (0, 1), (0, 2), (0, 3), (2, 6), (3, 5), (5, 5), (7, 9), (7, 10), (8, 8), (8, 10), (9, 7), (9, 9), (10, 8), (10, 10), (11, 7), (11, 9), (12, 8), (12, 10), (13, 8), (13, 10), (14, 7), (14, 9), (16, 4), (16, 5), (17, 4), (17, 6), (18, 4), (18, 6)]

private theorem chosenBlocks18_pw :
    chosenBlocks18.Pairwise (fun p q => sep_p0 p.1 q.1 = true ∨ sep_g3 p.2 q.2 = true) :=
  SepFamily.checkBlocks_sound rfl

private theorem chosenBlocks18_sum :
    (chosenBlocks18.map (fun p => s15Card p.1 * (g3RichTries p.2).card)).sum = 1638223423 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠18) ≥ 1,638,223,423`. -/
theorem alpha_c7_pow18_ge_1638223423 :
    1638223423 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum := by
  rw [show (18 : ℕ) = 15 + 3 from rfl, ← strongPow_pi_add_cycleGraph7 15 3]
  have h := SepFamily.blockUnion_card_le_indepNum s15SepP0 g3RichSepFamily
    chosenBlocks18 chosenBlocks18_pw
  simp only [s15SepP0_card, g3RichSepFamily_card] at h
  rwa [chosenBlocks18_sum] at h

private def sep_g4 (i j : Fin 15) : Bool :=
  match i.val, j with
  | 0, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14
  | 1, j => j.val == 0 || j.val == 2 || j.val == 3 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14
  | 2, j => j.val == 0 || j.val == 1 || j.val == 3 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14
  | 3, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14
  | 4, j => j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14
  | 5, j => j.val == 0 || j.val == 2 || j.val == 4 || j.val == 6 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14
  | 6, j => j.val == 0 || j.val == 1 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 11 || j.val == 12
  | 7, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14
  | 8, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13
  | 9, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14
  | 10, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 13 || j.val == 14
  | 11, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 12 || j.val == 14
  | 12, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11
  | 13, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 14
  | _, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 13
private def g4Exh_0 : Trie7 4 := (.node (.node (.node .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) (.node .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty)) (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) (.node .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty))) (.node (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) (.node .leaf .empty .empty .empty .empty .empty .empty)) (.node .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty) (.node (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) (.node (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty)) (.node (.node .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) (.node (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty)) (.node (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty) (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) (.node .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty)) (.node (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty) (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty)) (.node (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty)) (.node (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty)) (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty)))
private def g4Exh_1 : Trie7 4 := (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty))) .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty) .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty .empty .empty)) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty))) .empty)
private def g4Exh_2 : Trie7 4 := (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .leaf .empty .empty) .empty) .empty .empty) .empty (.node .empty .empty (.node (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty) .empty)) (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty)) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty)) .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) .empty .empty .empty .empty))
private def g4Exh_3 : Trie7 4 := (.node .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty) .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty))) .empty)
private def g4Exh_4 : Trie7 4 := (.node (.node (.node .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty)) (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) (.node .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty)) (.node .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) (.node .leaf .empty .empty .empty .empty .empty .empty)) (.node .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty) (.node (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) (.node (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty)) (.node (.node (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) (.node (.node .empty .empty .empty .empty .leaf .empty .empty) .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty) .empty) (.node .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty)) (.node (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty) (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty))) (.node (.node (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty) (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty)) (.node (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) (.node .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty)) (.node .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty)) (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty)) (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) (.node .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty) (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty)))
private def g4Exh_5 : Trie7 4 := (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .leaf .empty .leaf .empty .empty .empty) .empty) .empty .empty .empty) .empty (.node (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty .empty .empty) .empty (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty)) .empty .empty .empty .empty .empty .empty))
private def g4Exh_6 : Trie7 4 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .leaf .empty .empty) .empty) .empty .empty .empty) .empty .empty (.node (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty .empty (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty) .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty)) .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty)) .empty) .empty)
private def g4Exh_7 : Trie7 4 := (.node .empty .empty .empty .empty (.node .empty (.node (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty) .empty .empty)
private def g4Exh_8 : Trie7 4 := (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty)) .empty .empty .empty .empty .empty))
private def g4Exh_9 : Trie7 4 := (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty .empty .empty)
private def g4Exh_10 : Trie7 4 := (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty)) .empty .empty) .empty)
private def g4Exh_11 : Trie7 4 := (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty) .empty .empty .empty .empty) .empty .empty .empty)
private def g4Exh_12 : Trie7 4 := (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty)) .empty .empty .empty) .empty)
private def g4Exh_13 : Trie7 4 := (.node .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty)) .empty .empty .empty .empty) .empty .empty)
private def g4Exh_14 : Trie7 4 := (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty)) .empty .empty .empty .empty))

private def g4ExhTries : Fin 15 → Trie7 4
  | 0 => g4Exh_0
  | 1 => g4Exh_1
  | 2 => g4Exh_2
  | 3 => g4Exh_3
  | 4 => g4Exh_4
  | 5 => g4Exh_5
  | 6 => g4Exh_6
  | 7 => g4Exh_7
  | 8 => g4Exh_8
  | 9 => g4Exh_9
  | 10 => g4Exh_10
  | 11 => g4Exh_11
  | 12 => g4Exh_12
  | 13 => g4Exh_13
  | _ => g4Exh_14

private theorem g4ExhTries_check : checkTrieFamily g4ExhTries sep_g4 = true := rfl

private def g4ExhSepFamily : SepFamily (strongPow C7 4) (Fin 15) sep_g4 :=
  sepFamilyOfTrie7 g4ExhTries sep_g4 g4ExhTries_check

private theorem g4ExhSepFamily_card (i : Fin 15) :
    (g4ExhSepFamily.sets i).card = (g4ExhTries i).card :=
  sepFamilyOfTrie7_card g4ExhTries sep_g4 g4ExhTries_check i

private def chosenBlocks19 : List (Fin 19 × Fin 15) := [(0, 0), (0, 1), (0, 2), (0, 3), (0, 10), (2, 6), (2, 12), (3, 5), (5, 4), (5, 5), (7, 7), (7, 9), (7, 14), (8, 9), (8, 13), (8, 14), (9, 7), (9, 8), (9, 11), (10, 9), (10, 13), (10, 14), (11, 7), (11, 8), (11, 11), (12, 9), (12, 13), (12, 14), (13, 9), (13, 13), (13, 14), (14, 7), (14, 8), (14, 11), (16, 4), (16, 5), (17, 4), (17, 6), (17, 12), (18, 6), (18, 12)]

private theorem chosenBlocks19_pw :
    chosenBlocks19.Pairwise (fun p q => sep_p0 p.1 q.1 = true ∨ sep_g4 p.2 q.2 = true) :=
  SepFamily.checkBlocks_sound rfl

private theorem chosenBlocks19_sum :
    (chosenBlocks19.map (fun p => s15Card p.1 * (g4ExhTries p.2).card)).sum = 5352795852 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠19) ≥ 5,352,795,852`. -/
theorem alpha_c7_pow19_ge_5352795852 :
    5352795852 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum := by
  rw [show (19 : ℕ) = 15 + 4 from rfl, ← strongPow_pi_add_cycleGraph7 15 4]
  have h := SepFamily.blockUnion_card_le_indepNum s15SepP0 g4ExhSepFamily
    chosenBlocks19 chosenBlocks19_pw
  simp only [s15SepP0_card, g4ExhSepFamily_card] at h
  rwa [chosenBlocks19_sum] at h

/-! ## 5. Catalytic Super-Multiplicative Separation `α(C₇^⊠2 ⊠ C₅) ≥ 23` -/

private def zmod7CloseB (a b : ZMod 7) : Bool :=
  let d := (a.val + 7 - b.val) % 7
  d == 0 || d == 1 || d == 6

private theorem zmod7CloseB_iff (a b : ZMod 7) :
    zmod7CloseB a b = true ↔ (a = b ∨ C7.Adj a b) := by
  revert a b; decide

private def fin5CloseB (a b : Fin 5) : Bool :=
  let d := (a.val + 5 - b.val) % 5
  d == 0 || d == 1 || d == 4

private theorem fin5CloseB_iff (a b : Fin 5) :
    fin5CloseB a b = true ↔ (a = b ∨ C5.Adj a b) := by
  revert a b; decide

private def catPairNotCloseB (x y : StrongPowV (ZMod 7) 2 × Fin 5) : Bool :=
  !(zmod7CloseB x.1.1 y.1.1 && zmod7CloseB x.1.2.1 y.1.2.1 && fin5CloseB x.2 y.2)

private theorem catPairNotClose_of_bool {x y : StrongPowV (ZMod 7) 2 × Fin 5}
    (h : catPairNotCloseB x y = true) :
    x ≠ y ∧ ¬ (strongPow C7 2 ⊠ C5).Adj x y := by
  have hnotclose : ¬ (x = y ∨ (strongPow C7 2 ⊠ C5).Adj x y) := by
    intro hc
    have hprod := eq_or_strongProd_adj.mp hc
    have hc12 : x.1 = y.1 ∨ (C7 ⊠ strongPow C7 1).Adj x.1 y.1 := hprod.1
    have h12 := eq_or_strongProd_adj.mp hc12
    have hc2 : x.1.2 = y.1.2 ∨ (C7 ⊠ strongPow C7 0).Adj x.1.2 y.1.2 := h12.2
    have h2 := (eq_or_strongProd_adj.mp hc2).1
    dsimp [catPairNotCloseB] at h
    rw [(zmod7CloseB_iff _ _).mpr h12.1, (zmod7CloseB_iff _ _).mpr h2,
      (fin5CloseB_iff _ _).mpr hprod.2] at h
    cases h
  exact ⟨fun heq => hnotclose (Or.inl heq), fun hadj => hnotclose (Or.inr hadj)⟩

private def catWitness23 : List (StrongPowV (ZMod 7) 2 × Fin 5) :=
  [((0, 0, PUnit.unit), 0), ((0, 2, PUnit.unit), 1), ((0, 4, PUnit.unit), 1), ((0, 6, PUnit.unit), 2), ((1, 1, PUnit.unit), 3), ((1, 3, PUnit.unit), 3), ((1, 5, PUnit.unit), 4), ((2, 1, PUnit.unit), 0), ((2, 3, PUnit.unit), 0), ((2, 5, PUnit.unit), 1), ((3, 0, PUnit.unit), 2), ((3, 2, PUnit.unit), 2), ((3, 4, PUnit.unit), 3), ((3, 6, PUnit.unit), 4), ((4, 2, PUnit.unit), 4), ((4, 4, PUnit.unit), 0), ((5, 0, PUnit.unit), 3), ((5, 1, PUnit.unit), 1), ((5, 3, PUnit.unit), 2), ((5, 5, PUnit.unit), 2), ((5, 6, PUnit.unit), 0), ((6, 2, PUnit.unit), 4), ((6, 4, PUnit.unit), 4)]

private def checkCatList : List (StrongPowV (ZMod 7) 2 × Fin 5) → Bool
  | [] => true
  | x :: xs => xs.all (fun y => catPairNotCloseB x y) && checkCatList xs

private theorem catList_indep : ∀ (l : List (StrongPowV (ZMod 7) 2 × Fin 5)),
    checkCatList l = true →
    (strongPow C7 2 ⊠ C5).IsIndepSet (l.toFinset : Set _) ∧ l.Nodup
  | [], _ => ⟨by simp, List.nodup_nil⟩
  | x :: xs, h => by
    simp only [checkCatList, Bool.and_eq_true, List.all_eq_true] at h
    have ih := catList_indep xs h.2
    have hxnot : ∀ y ∈ xs, x ≠ y ∧ ¬ (strongPow C7 2 ⊠ C5).Adj x y :=
      fun y hy => catPairNotClose_of_bool (h.1 y hy)
    refine ⟨?_, List.nodup_cons.mpr ⟨fun hx => (hxnot x hx).1 rfl, ih.2⟩⟩
    intro a ha b hb hab hadj
    simp only [Finset.mem_coe, List.mem_toFinset, List.mem_cons] at ha hb
    rcases ha with rfl | ha <;> rcases hb with rfl | hb
    · exact hab rfl
    · exact (hxnot b hb).2 hadj
    · exact (hxnot a ha).2 hadj.symm
    · exact ih.1 (Finset.mem_coe.mpr (List.mem_toFinset.mpr ha))
        (Finset.mem_coe.mpr (List.mem_toFinset.mpr hb)) hab hadj

private theorem catWitness23_check : checkCatList catWitness23 = true := rfl

private theorem catWitness23_len : catWitness23.length = 23 := rfl

/-- Pure-kernel certification of the catalytic separation `α(C₇^⊠2 ⊠ C₅) ≥ 23 > 10√5`. -/
theorem alpha_c7_pow2_prod_c5_ge_23 :
    23 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5).indepNum := by
  have iso2 : strongPow C7 2 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 2 :=
    (strongPowCongr c7IsoCycleGraph 2).trans (strongPowEquivPi (SimpleGraph.cycleGraph 7) 2)
  have iso : (strongPow C7 2 ⊠ C5) ≃g
      ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5) :=
    strongProdCongr iso2 (RelIso.refl _)
  rw [← iso_indepNum_eq iso]
  have ⟨hindep, hnodup⟩ := catList_indep catWitness23 catWitness23_check
  have hcard : catWitness23.toFinset.card = 23 := by
    rw [List.toFinset_card_of_nodup hnodup, catWitness23_len]
  rw [← hcard]
  exact hindep.card_le_indepNum

end ShannonC7
