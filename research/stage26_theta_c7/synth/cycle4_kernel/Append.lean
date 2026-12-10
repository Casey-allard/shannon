import Cycle4Factors.Rectangles
import FalsifaiC7.GadgetIntegration
import FalsifaiC7.BatchCheck

namespace Cycle4Factors
open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.PhysicalParity
open FalsifaiC7.FactorMasks (evenBase oddBase)
open FalsifaiC7.BatchCheck FalsifaiC7.FastCheck
set_option maxRecDepth 1000000
set_option maxHeartbeats 64000000

/-- Row indices possibly conflicting with an appended word in every slot. -/
def possible {k : Nat} (m : Nat) (labels : Vector (Vector Nat 88) k)
    (x : Fin k → Fin 92) : Nat :=
  meet (fun c : Fin k => orBits (fun b : Fin 88 =>
    if separation (x c) (b.castAdd 4) then 0 else labels[c.val][b.val])
    (List.finRange 88)) (2^m-1) (List.finRange k)

theorem separatesAt {k m : Nat} (labels : Vector (Vector Nat 88) k)
    (x : Fin k → Fin 92) (y : Fin k → Fin 88) (i : Fin m)
    (h : ∀ c : Fin k, labels[c.val][(y c).val].testBit i.val = true)
    (hempty : possible m labels x = 0) : ∃ c, separation (x c) ((y c).castAdd 4) = true := by
  classical
  by_contra hno
  have hc (c : Fin k) : separation (x c) ((y c).castAdd 4) = false := by
    cases he : separation (x c) ((y c).castAdd 4) with
    | false => rfl
    | true => exact (hno ⟨c, he⟩).elim
  have hit : (possible m labels x).testBit i.val = true := by
    unfold possible
    apply meet_bit_true
    · simp [i.isLt]
    · intro c _
      apply orBits_contains _ _ (y c) _ (List.mem_finRange _)
      simp only [hc c, Bool.false_eq_true, ↓reduceIte]
      exact h c
  simp [hempty] at hit

theorem oldWord {k : Nat} (y : Fin k → Fin 88) :
    wordSet Physical.transformedRealisation (fun c => (y c).castAdd 4) =
      wordSet FalsifaiC7.Mixed700.Physical.transformedRealisation y := by
  unfold wordSet
  congr 1
  funext c
  simp only [Physical.transformedRealisation, Physical.transformedFactorSet,
    FalsifaiC7.Mixed700.Physical.transformedRealisation, FalsifaiC7.Mixed700.Physical.transformedFactorSet,
    factorSet, classifyOld, family]

/-- Reuse verified label coverage of an existing side code to certify the new physical union. -/
theorem separatesFromBook {k m : Nat} (x : Fin k → Fin 92)
    (rows : Vector (Fin k → Fin 88) m) (labels : Vector (Vector Nat 88) k)
    (hc : RangeOK FalsifaiC7.Mixed700.separation rows labels 0 m)
    (hirr : ∀ a, FalsifaiC7.Mixed700.separation a a = false)
    (hempty : possible m labels x = 0) :
    Sep (strongPower G5 k) (wordSet Physical.transformedRealisation x)
      (codeSet FalsifaiC7.Mixed700.Physical.transformedRealisation
        (codeOfRanges FalsifaiC7.Mixed700.separation hirr rows labels hc)) := by
  intro a ha b hb
  obtain ⟨y,hy,hb⟩ := Finset.mem_biUnion.mp hb
  change y ∈ (rows.toList : Multiset (Fin k → Fin 88)) at hy
  rw [Multiset.mem_coe] at hy
  obtain ⟨i,hi,he⟩ := List.mem_iff_getElem.mp hy
  have hi' : i < m := by simpa using hi
  have he' : rows[i]'hi' = y := by simpa using he
  have hs := separatesAt labels x (rows[i]'hi') ⟨i,hi'⟩ (hc (⟨i,hi'⟩ : Fin m) (Nat.zero_le i) hi').1 hempty
  rw [he'] at hs
  have hword := sep_wordSet Physical.transformedRealisation hs
  rw [oldWord] at hword
  exact hword a ha b hb

variable {V : Type*} [DecidableEq V]
theorem cardUnion {G : SimpleGraph V} [DecidableRel G.Adj]
    {P Q : Finset V} (hs : Sep G P Q) : (P ∪ Q).card = P.card + Q.card := by
  apply Finset.card_union_of_disjoint
  exact Finset.disjoint_left.mpr (fun {v} hx hy => hs v hx v hy (Or.inl rfl))

theorem farUnionOfZero {G : SimpleGraph V} [DecidableRel G.Adj]
    (P Q N : Finset V) (hz : (far G P N).card = 0) : far G (P ∪ Q) N = far G Q N := by
  have he := Finset.card_eq_zero.mp hz
  change (P ∪ Q).filter _ = Q.filter _
  rw [Finset.filter_union]
  change far G P N ∪ far G Q N = far G Q N
  simp only [he, Finset.empty_union]

end Cycle4Factors
