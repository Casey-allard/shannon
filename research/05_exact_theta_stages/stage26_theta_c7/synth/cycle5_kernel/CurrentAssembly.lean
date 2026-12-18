import Cycle5Atoms.AllEdges
import Cycle5Atoms.All

namespace Cycle5Augmented
open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.PhysicalParity
open FalsifaiC7.FactorMasks (sigma sigma_injective sigma_conf evenBase oddBase)
open Cycle5Atoms

private abbrev Label := Fin 92 ⊕ Fin 18

def classify (i : Fin 110) : Label :=
  Fin.addCases (m := 92) (n := 18) (motive := fun _ => Label) Sum.inl Sum.inr i

def family : Label → Finset Code
  | .inl a => Cycle4Factors.factorSet a
  | .inr b => Cycle5Atoms.P b

def toOld (a : Fin 18) (b : Fin 92) : Bool :=
  (Cycle4Factors.classify b).elim (oldEdge a) (fourEdge a)

def separated : Label → Label → Bool
  | .inl a, .inl b => Cycle4Factors.separation a b
  | .inl a, .inr b => toOld b a
  | .inr a, .inl b => toOld a b
  | .inr a, .inr b => newEdge a b

def factorSet (i : Fin 110) := family (classify i)
def separation (i j : Fin 110) := separated (classify i) (classify j)

namespace SideNumeric
def sizes (i : Fin 110) := (classify i).elim Cycle4Factors.SideNumeric.sizes Cycle5Atoms.size
def histograms (i : Fin 110) := (classify i).elim Cycle4Factors.SideNumeric.histograms Cycle5Atoms.histogram

def rowProfile : (k : Nat) → (Fin (k+1) → Fin 110) → Counts
  | 0,x => histograms (x 0)
  | k+1,x => (rowProfile k (fun i => x (Fin.castAdd 1 i))).mul
      (histograms (x (Fin.natAdd (k+1) (0 : Fin 1))))
end SideNumeric

theorem allSizes (i : Fin 110) : (factorSet i).card = SideNumeric.sizes i := by
  unfold factorSet SideNumeric.sizes
  cases classify i with
  | inl a => exact Cycle4Factors.allSizes a
  | inr b => exact Cycle5Atoms.card b

theorem histMatches (i : Fin 110) (m : Mask) :
    profile ((factorSet i).image sigma) (graphMask G5 evenBase oddBase) m = (SideNumeric.histograms i).get m := by
  unfold factorSet SideNumeric.histograms
  cases classify i with
  | inl a => exact Cycle4Factors.histMatches a m
  | inr b => exact Cycle5Atoms.hist b m

theorem factorIndependent (i : Fin 110) : G5.IsIndepSet ↑(factorSet i) := by
  unfold factorSet
  cases classify i with
  | inl a => exact Cycle4Factors.factorIndependent a
  | inr b => exact Cycle5Atoms.independent b

private theorem toOldSound (a : Fin 18) (b : Fin 92) :
    toOld a b = true → Sep G5 (Cycle5Atoms.P a) (Cycle4Factors.factorSet b) := by
  unfold toOld Cycle4Factors.factorSet
  cases Cycle4Factors.classify b with
  | inl j => exact soundold a j
  | inr j => exact soundfour a j

theorem crossSound (i j : Fin 110) : separation i j = true → Sep G5 (factorSet i) (factorSet j) := by
  unfold factorSet separation
  cases classify i with
  | inl a =>
    cases classify j with
    | inl b => exact Cycle4Factors.crossSound a b
    | inr b => exact fun h => FalsifaiC7.Mixed700.sepReverse (toOldSound b a h)
  | inr a =>
    cases classify j with
    | inl b => exact toOldSound a b
    | inr b => exact soundnew a b

theorem sepIrrefl (i : Fin 110) : separation i i = false := by
  unfold separation
  cases classify i with
  | inl a => exact Cycle4Factors.sepIrrefl a
  | inr b => exact (by decide +kernel : ∀ x : Fin 18, newEdge x x = false) b

def realisation : Realisation (Fin 110) separation G5 where
  P := factorSet
  hindep := factorIndependent
  hsep := crossSound

@[simp] theorem classifyOld (i : Fin 92) : classify (i.castAdd 18) = .inl i := by simp [classify]
@[simp] theorem classifyExtra (i : Fin 18) : classify (i.natAdd 92) = .inr i := by simp [classify]
@[simp] theorem separationOld (i j : Fin 92) :
    separation (i.castAdd 18) (j.castAdd 18) = Cycle4Factors.separation i j := by simp [separation, separated]

#print axioms realisation
#print axioms allSizes
#print axioms histMatches
end Cycle5Augmented
