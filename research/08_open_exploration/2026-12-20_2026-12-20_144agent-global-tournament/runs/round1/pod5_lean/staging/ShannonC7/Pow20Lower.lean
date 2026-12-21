import ShannonC7.Pow8Lower

/-!
# Tenth- and Twentieth-Power Lower Bounds (`α(C₇^⊠10) ≥ 134,753` and `α(C₇^⊠20) ≥ 18,184,254,657`)

Pure-kernel structural certification without flat tuple expansion:
1. 19-letter separation matrix `sep19` and 5D realization `g5_19SepFamily` (and `sg5_19SepFamily`).
2. `SepFamily.compose` using `gao19Rules` yielding `g10aSepFamily` on `C₇^⊠5 ⊠ C₇^⊠5`,
   with verified `G10A` cardinalities (`B + OA + OB + OC = 134,753`).
3. `alpha_c7_pow10_ge_134753` via `SepFamily.listUnion` on `[0, 16, 17, 18]`.
4. `alpha_c7_pow20_ge_18184254657` via `SepFamily.blockUnion` on 49 blocks of `g10aSepFamily × g10aSepFamily`.
-/

namespace ShannonC7

def sep19 (i j : Fin 19) : Bool :=
  match i.val, j with
  | 0, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 16 || j.val == 17 || j.val == 18
  | 1, j => j.val == 0 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 18
  | 2, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 18
  | 3, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 18
  | 4, j => j.val == 0 || j.val == 2 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 18
  | 5, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 6, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17
  | 7, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 8, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 9, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 10, j => j.val == 1 || j.val == 2 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 11, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 12, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 13, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 17
  | 14, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 15 || j.val == 17 || j.val == 18
  | 15, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 17
  | 16, j => j.val == 0 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 17 || j.val == 18
  | 17, j => j.val == 0 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | _, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 16 || j.val == 17

private def g19_HA : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty))
private def g19_VA : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty .empty .empty) .empty .empty))
private def g19_HB : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) .empty .empty) .empty)
private def g19_VB : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty)) .empty .empty) (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty) .empty .empty .empty) .empty)
private def g19_HC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty))
private def g19_VC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty))
private def g19_X001 : Trie7 5 := (.node (.node (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty))) .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty)) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) .empty) .empty))
private def g19_X002 : Trie7 5 := (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty .empty .empty .empty)))
private def g19_X010 : Trie7 5 := (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty))) .empty .empty) .empty)
private def g19_X020 : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty (.node .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) .empty .empty) (.node .empty .empty .empty .empty (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) .empty) (.node .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) .empty .empty .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty) .empty .empty .empty .empty) .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty))
private def g19_X100 : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .leaf .empty .leaf) .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty) .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty) .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty))
private def g19_X101 : Trie7 5 := (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) .empty))
private def g19_X200 : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) .empty .empty .empty .empty .empty) .empty .empty))
private def g19_X202 : Trie7 5 := .empty

private def g5_19Tries : Fin 19 → Trie7 5
  | 0 => g5_B
  | 1 => g19_HA
  | 2 => g19_VA
  | 3 => g19_HB
  | 4 => g19_VB
  | 5 => g19_HC
  | 6 => g19_VC
  | 7 => g5_N
  | 8 => g19_X001
  | 9 => g19_X002
  | 10 => g19_X010
  | 11 => g19_X020
  | 12 => g19_X100
  | 13 => g19_X101
  | 14 => g19_X200
  | 15 => g19_X202
  | 16 => g19_HA
  | 17 => g19_VB
  | _ => g19_VC

private def sig19 : Fin 19 → Fin 19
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

private def sg5_19Tries : Fin 19 → Trie7 5 := fun i => g5_19Tries (sig19 i)

private theorem g5_19Tries_check : checkTrieFamily g5_19Tries sep19 = true := rfl
private theorem sg5_19Tries_check : checkTrieFamily sg5_19Tries sep19 = true := rfl

private def g5_19SepFamily : SepFamily (strongPow C7 5) (Fin 19) sep19 :=
  sepFamilyOfTrie7 g5_19Tries sep19 g5_19Tries_check

private def sg5_19SepFamily : SepFamily (strongPow C7 5) (Fin 19) sep19 :=
  sepFamilyOfTrie7 sg5_19Tries sep19 sg5_19Tries_check

private theorem g5_19SepFamily_card (i : Fin 19) :
    (g5_19SepFamily.sets i).card = (g5_19Tries i).card :=
  sepFamilyOfTrie7_card g5_19Tries sep19 g5_19Tries_check i

private theorem sg5_19SepFamily_card (i : Fin 19) :
    (sg5_19SepFamily.sets i).card = (sg5_19Tries i).card :=
  sepFamilyOfTrie7_card sg5_19Tries sep19 sg5_19Tries_check i

private def gao19Rules : Fin 19 → List (Fin 19 × Fin 19)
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

private theorem gao19Rules_check :
    SepFamily.checkComposeRules sep19 sep19 sep19 gao19Rules = true := rfl

/-- Composed 10D 19-letter `SepFamily` `G10A` on `strongPow C7 5 ⊠ strongPow C7 5`. -/
def g10aSepFamily : SepFamily (strongPow C7 5 ⊠ strongPow C7 5) (Fin 19) sep19 :=
  SepFamily.compose sg5_19SepFamily g5_19SepFamily gao19Rules
    (SepFamily.checkComposeRules_indep gao19Rules_check)
    (SepFamily.checkComposeRules_sep gao19Rules_check)

private def g10aCard : Fin 19 → ℕ
  | 0 => 129601
  | 1 => 1932
  | 2 => 1932
  | 3 => 1932
  | 4 => 1932
  | 5 => 1288
  | 6 => 1288
  | 7 => 105709
  | 8 => 1288
  | 9 => 5152
  | 10 => 9016
  | 11 => 1932
  | 12 => 1932
  | 13 => 0
  | 14 => 8372
  | 15 => 1288
  | 16 => 1932
  | 17 => 1932
  | _ => 1288

private theorem g10aCard_check :
    (List.finRange 19).all (fun k =>
      ((gao19Rules k).map (fun p => (sg5_19Tries p.1).card * (g5_19Tries p.2).card)).sum ==
        g10aCard k) = true := rfl

theorem g10aSepFamily_card (k : Fin 19) :
    (g10aSepFamily.sets k).card = g10aCard k := by
  unfold g10aSepFamily
  rw [SepFamily.compose_card]
  simp only [sg5_19SepFamily_card, g5_19SepFamily_card]
  have h := List.all_eq_true.mp g10aCard_check k (List.mem_finRange k)
  exact beq_iff_eq.mp h

private def j10Idxs : List (Fin 19) := [0, 16, 17, 18]

private theorem j10Idxs_pw :
    j10Idxs.Pairwise (fun i j => sep19 i j = true) :=
  SepFamily.checkList_sound (sep := sep19) rfl

private theorem j10_sum : (j10Idxs.map g10aCard).sum = 134753 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠10) ≥ 134,753`. -/
theorem alpha_c7_pow10_ge_134753 :
    134753 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum := by
  rw [show (10 : ℕ) = 5 + 5 from rfl, ← strongPow_prod_indepNum_eq_cycleGraph7 5 5]
  have h := SepFamily.listUnion_card_le_indepNum g10aSepFamily j10Idxs j10Idxs_pw
  simp only [g10aSepFamily_card] at h
  rwa [j10_sum] at h

private def chosenBlocks20 : List (Fin 19 × Fin 19) := [(0, 0), (1, 8), (1, 10), (1, 12), (2, 7), (2, 9), (2, 11), (2, 14), (2, 15), (3, 8), (3, 10), (3, 12), (4, 7), (4, 9), (4, 11), (4, 14), (4, 15), (5, 7), (5, 8), (5, 10), (5, 12), (6, 9), (6, 11), (6, 14), (6, 15), (7, 2), (7, 4), (7, 5), (8, 2), (8, 4), (8, 6), (9, 1), (9, 3), (9, 5), (10, 2), (10, 4), (10, 6), (11, 1), (11, 3), (11, 5), (12, 2), (12, 4), (12, 6), (14, 1), (14, 3), (14, 5), (15, 1), (15, 3), (15, 5)]

private theorem chosenBlocks20_pw :
    chosenBlocks20.Pairwise (fun p q => sep19 p.1 q.1 = true ∨ sep19 p.2 q.2 = true) :=
  SepFamily.checkBlocks_sound rfl

private theorem chosenBlocks20_sum :
    (chosenBlocks20.map (fun p => g10aCard p.1 * g10aCard p.2)).sum = 18184254657 := rfl

/-- Pure-kernel structural certification of `α(C₇^⊠20) ≥ 18,184,254,657`. -/
theorem alpha_c7_pow20_ge_18184254657 :
    18184254657 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum := by
  have hprod : 18184254657 ≤
      ((strongPow C7 5 ⊠ strongPow C7 5) ⊠ (strongPow C7 5 ⊠ strongPow C7 5)).indepNum := by
    have h := SepFamily.blockUnion_card_le_indepNum g10aSepFamily g10aSepFamily
      chosenBlocks20 chosenBlocks20_pw
    simp only [g10aSepFamily_card] at h
    rwa [chosenBlocks20_sum] at h
  have iso10 : (strongPow C7 5 ⊠ strongPow C7 5) ≃g strongPowPi (SimpleGraph.cycleGraph 7) 10 :=
    (strongProdCongr (strongPowEquivPi C7 5) (strongPowEquivPi C7 5)).trans
      ((strongPowPiAppendIso C7 5 5).trans
        ((strongPowEquivPi C7 10).symm.trans
          ((strongPowCongr c7IsoCycleGraph 10).trans
            (strongPowEquivPi (SimpleGraph.cycleGraph 7) 10))))
  have iso20 : ((strongPow C7 5 ⊠ strongPow C7 5) ⊠ (strongPow C7 5 ⊠ strongPow C7 5)) ≃g
      strongPowPi (SimpleGraph.cycleGraph 7) 20 :=
    (strongProdCongr iso10 iso10).trans (strongPowPiAppendIso (SimpleGraph.cycleGraph 7) 10 10)
  rw [← iso_indepNum_eq iso20]
  exact hprod

end ShannonC7
