import Cycle4Factors.BookCounts
import FalsifaiC7.FastCheck

namespace Cycle5Books
open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.PhysicalParity
open FalsifaiC7.FactorMasks (evenBase oddBase)
open FalsifaiC7.BatchCheck FalsifaiC7.WordCheck FalsifaiC7.FastCheck
open Cycle4Factors
open scoped BigOperators
set_option maxRecDepth 1000000
set_option maxHeartbeats 2000000

abbrev newR := Cycle4Factors.Physical.transformedRealisation
abbrev oldR := FalsifaiC7.Mixed700.Physical.transformedRealisation
abbrev N (k : Nat) := paritySet evenBase oddBase k false

def readRow (k z : Nat) : Fin k → Fin 92 := decode 92 k (by decide) z

def good (k : Nat) (rs : List Nat) : Bool :=
  pairCheck (wordSep separation) (rs.map (readRow k))

def rawCode (k : Nat) (rs : List Nat) (h : good k rs = true) :
    ShannonBounds.Code (Fin 92) separation k :=
  codeOfRows separation sepIrrefl (rs.map (readRow k)) h

def pack (k : Nat) (rs : List Nat) (h : good k rs = true) :=
  codeSet newR (rawCode k rs h)

theorem memRaw {k : Nat} {rs : List Nat} {h : good k rs = true} {x : Fin k → Fin 92} :
    x ∈ (rawCode k rs h).C ↔ ∃ z ∈ rs, readRow k z = x := by
  change x ∈ ((rs.map (readRow k) : List _) : Multiset _) ↔ _
  rw [Multiset.mem_coe, List.mem_map]

private theorem rawSum (k : Nat) (rs : List Nat) (h : good k rs = true)
    (f : (Fin k → Fin 92) → Nat) :
    (∑ x ∈ (rawCode k rs h).C, f x) = (rs.map (fun z => f (readRow k z))).sum := by
  change (Multiset.map f ((rs.map (readRow k)) : Multiset _)).sum = _
  rw [Multiset.map_coe, Multiset.sum_coe, List.map_map]
  rfl

def weight (k z : Nat) := ∏ i, SideNumeric.sizes (readRow k z i)
def avoid (k z : Nat) := (SideNumeric.rowProfile k (readRow (k+1) z)).avoid

theorem packCounts (k : Nat) (rs : List Nat) (h : good (k+1) rs = true) :
    (pack (k+1) rs h).card = (rs.map (weight (k+1))).sum ∧
    (far (strongPower G5 (k+1)) (pack (k+1) rs h) (N (k+1))).card = (rs.map (avoid k)).sum := by
  constructor
  · rw [pack, card_codeSet]
    simp only [Realisation.w, newR, Physical.transformedRealisation, Physical.transformedSize]
    exact rawSum _ _ h _
  · rw [pack, Physical.codeFarCard]
    exact rawSum _ _ h _

def dropBits {m : Nat} : List (Fin m) → Nat
  | [] => 0
  | i :: tail => 2 ^ i.val ||| dropBits tail

theorem bitInDrop {m : Nat} (xs : List (Fin m)) (i : Fin m) :
    (dropBits xs).testBit i.val = true ↔ i ∈ xs := by
  induction xs with
  | nil => simp [dropBits]
  | cons x xs ih =>
    simp only [dropBits, Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq,
      ih, List.mem_cons, Fin.ext_iff]
    exact or_congr (Iff.intro Eq.symm Eq.symm) Iff.rfl

theorem separatesUnlessDropped {k m : Nat} (labels : Vector (Vector Nat 88) k)
    (x : Fin k → Fin 92) (y : Fin k → Fin 88) (i : Fin m)
    (h : ∀ c : Fin k, labels[c.val][(y c).val].testBit i.val = true)
    (drops : List (Fin m)) (hi : i ∉ drops)
    (hmask : (possible m labels x &&& dropBits drops) = possible m labels x) :
    ∃ c, separation (x c) ((y c).castAdd 4) = true := by
  classical
  by_contra hno
  have hc (c : Fin k) : separation (x c) ((y c).castAdd 4) = false := by
    cases he : separation (x c) ((y c).castAdd 4) with
    | false => rfl
    | true => exact (hno ⟨c,he⟩).elim
  have hit : (possible m labels x).testBit i.val = true := by
    unfold possible
    apply meet_bit_true
    · simp [i.isLt]
    · intro c _
      apply orBits_contains _ _ (y c) _ (List.mem_finRange _)
      simp only [hc c, Bool.false_eq_true, ↓reduceIte]
      exact h c
  have ht := congrArg (fun t : Nat => t.testBit i.val) hmask
  simpa [Nat.testBit_and,hit,(bitInDrop drops i).not.mpr hi] using ht

def oldSet {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (labels : Vector (Vector Nat 88) k)
    (hc : RangeOK FalsifaiC7.Mixed700.separation rows labels 0 m) :=
  codeSet oldR (codeOfRanges _ FalsifaiC7.Mixed700.sepIrrefl rows labels hc)

theorem memOldSet {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (labels : Vector (Vector Nat 88) k)
    (hc : RangeOK FalsifaiC7.Mixed700.separation rows labels 0 m) (v : Fin k → BaseC7.Code) :
    v ∈ oldSet rows labels hc ↔ ∃ i : Fin m, v ∈ wordSet oldR rows[i.val] := by
  constructor
  · intro h
    obtain ⟨y,hy,hv⟩ := Finset.mem_biUnion.mp h
    change y ∈ (rows.toList : Multiset _) at hy
    rw [Multiset.mem_coe] at hy
    obtain ⟨i, hi, he⟩ := List.mem_iff_getElem.mp hy
    have hi' : i < m := by simpa using hi
    have he' : rows[i]'hi' = y := by simpa using he
    exact ⟨⟨i,hi'⟩,he' ▸ hv⟩
  · rintro ⟨i,hv⟩
    apply Finset.mem_biUnion.mpr
    refine ⟨rows[i.val], ?_, hv⟩
    change rows[i.val] ∈ (rows.toList : Multiset _)
    rw [Multiset.mem_coe]
    exact List.mem_iff_getElem.mpr ⟨i.val,by simpa using i.isLt,by simp⟩

def dropped {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (xs : List (Fin m)) :=
  xs.toFinset.biUnion (fun i : Fin m => wordSet oldR rows[i.val])

theorem dropSubset {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (labels : Vector (Vector Nat 88) k)
    (hc : RangeOK FalsifaiC7.Mixed700.separation rows labels 0 m) (drops : List (Fin m)) :
    dropped rows drops ⊆ oldSet rows labels hc := by
  intro v hv
  obtain ⟨i,_,h⟩ := Finset.mem_biUnion.mp hv
  exact (memOldSet rows labels hc v).mpr ⟨i,h⟩

theorem sepKept {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (labels : Vector (Vector Nat 88) k)
    (hc : RangeOK FalsifaiC7.Mixed700.separation rows labels 0 m) (drops : List (Fin m))
    (rs : List Nat) (h : good k rs = true)
    (hm : ∀ z ∈ rs, possible m labels (readRow k z) &&& dropBits drops = possible m labels (readRow k z)) :
    Sep (strongPower G5 k) (pack k rs h) (oldSet rows labels hc \ dropped rows drops) := by
  intro a ha b hb
  obtain ⟨y,hy,hay⟩ := Finset.mem_biUnion.mp ha
  obtain ⟨z,hz,rfl⟩ := memRaw.mp hy
  obtain ⟨hbo,hbd⟩ := Finset.mem_sdiff.mp hb
  obtain ⟨i,hbi⟩ := (memOldSet rows labels hc b).mp hbo
  have hn : i ∉ drops := fun hi => hbd (Finset.mem_biUnion.mpr ⟨i, List.mem_toFinset.mpr hi, hbi⟩)
  have hs := separatesUnlessDropped labels (readRow k z) rows[i.val] i
    (hc i (Nat.zero_le i.val) i.isLt).1 drops hn (hm z hz)
  have hsep := sep_wordSet newR hs
  rw [oldWord] at hsep
  exact hsep a hay b hbi

end Cycle5Books
