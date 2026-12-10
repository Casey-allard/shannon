import Cycle4Factors.Extra0
import Cycle4Factors.Extra1
import Cycle4Factors.Extra2
import Cycle4Factors.Extra3

namespace Cycle4Factors
open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.PhysicalParity
open FalsifaiC7.FactorMasks (sigma sigma_injective sigma_conf evenBase oddBase)

private abbrev Label := Fin 88 ⊕ Fin 4

def classify (i : Fin 92) : Label :=
  Fin.addCases (m := 88) (n := 4) (motive := fun _ => Label) Sum.inl Sum.inr i

def family : Label → Finset Code
  | .inl a => FalsifaiC7.Mixed700.factorSet a
  | .inr b => extraSet b

def separated : Label → Label → Bool
  | .inl a, .inl b => FalsifaiC7.Mixed700.separation a b
  | .inl a, .inr b => oldEdge b a
  | .inr a, .inl b => oldEdge a b
  | .inr a, .inr b => extraEdge a b

def factorSet (i : Fin 92) := family (classify i)
def separation (i j : Fin 92) := separated (classify i) (classify j)

namespace SideNumeric
def sizes (i : Fin 92) : Nat := (classify i).elim FalsifaiC7.Mixed700.SideNumeric.sizes extraSize
def histograms (i : Fin 92) : Counts := (classify i).elim FalsifaiC7.Mixed700.SideNumeric.histograms extraHist

def rowProfile : (k : Nat) → (Fin (k+1) → Fin 92) → Counts
  | 0,x => histograms (x 0)
  | k+1,x => (rowProfile k (fun i => x (Fin.castAdd 1 i))).mul
      (histograms (x (Fin.natAdd (k+1) (0 : Fin 1))))
end SideNumeric

private theorem extraIndependent (i : Fin 4) : G5.IsIndepSet ↑(extraSet i) := by
  fin_cases i
  · exact independent0
  · exact independent1
  · exact independent2
  · exact independent3

private theorem extraCrossOld (i : Fin 4) (j : Fin 88) (h : oldEdge i j = true) :
    Sep G5 (extraSet i) (FalsifaiC7.Mixed700.factorSet j) := by
  fin_cases i
  · exact oldEdges0 j h
  · exact oldEdges1 j h
  · exact oldEdges2 j h
  · exact oldEdges3 j h

private theorem extraCrossExtra (i j : Fin 4) (h : extraEdge i j = true) :
    Sep G5 (extraSet i) (extraSet j) := by
  fin_cases i
  · exact extraEdges0 j h
  · exact extraEdges1 j h
  · exact extraEdges2 j h
  · exact extraEdges3 j h

private theorem extraSizeExact (i : Fin 4) : (extraSet i).card = extraSize i := by
  fin_cases i
  · exact size0
  · exact size1
  · exact size2
  · exact size3

private theorem extraHistExact (i : Fin 4) (m : Mask) :
    profile ((extraSet i).image sigma) (graphMask G5 evenBase oddBase) m = (extraHist i).get m := by
  fin_cases i
  · exact hist0 m
  · exact hist1 m
  · exact hist2 m
  · exact hist3 m

theorem allSizes (i : Fin 92) : (factorSet i).card = SideNumeric.sizes i := by
  unfold factorSet SideNumeric.sizes
  cases classify i with
  | inl a => exact (FalsifaiC7.Mixed700.allSizes a).trans (FalsifaiC7.Mixed700.Physical.numericSizes a)
  | inr b => exact extraSizeExact b

theorem histMatches (i : Fin 92) (m : Mask) :
    profile ((factorSet i).image sigma) (graphMask G5 evenBase oddBase) m = (SideNumeric.histograms i).get m := by
  unfold factorSet SideNumeric.histograms
  cases classify i with
  | inl a =>
    exact (FalsifaiC7.Mixed700.histMatches a m).trans
      (congrArg (fun c : Counts => c.get m) (FalsifaiC7.Mixed700.Physical.numericHist a))
  | inr b => exact extraHistExact b m

theorem factorIndependent (i : Fin 92) : G5.IsIndepSet ↑(factorSet i) := by
  unfold factorSet
  cases classify i with
  | inl a => exact FalsifaiC7.Mixed700.factorIndependent a
  | inr b => exact extraIndependent b

theorem crossSound (i j : Fin 92) (h : separation i j = true) : Sep G5 (factorSet i) (factorSet j) := by
  unfold factorSet
  unfold separation at h
  revert h
  cases classify i with
  | inl a =>
    cases classify j with
    | inl b => exact FalsifaiC7.Mixed700.crossSound a b
    | inr b => exact fun h => FalsifaiC7.Mixed700.sepReverse (extraCrossOld b a h)
  | inr a =>
    cases classify j with
    | inl b => exact extraCrossOld a b
    | inr b => exact extraCrossExtra a b

theorem sepIrrefl (i : Fin 92) : separation i i = false := by
  unfold separation
  cases classify i with
  | inl a => exact FalsifaiC7.Mixed700.sepIrrefl a
  | inr b => exact (by decide +kernel : ∀ i : Fin 4, extraEdge i i = false) b

def realisation : Realisation (Fin 92) separation G5 where
  P := factorSet
  hindep := factorIndependent
  hsep := crossSound

@[simp] theorem classifyOld (i : Fin 88) : classify (i.castAdd 4) = .inl i := by simp [classify]
@[simp] theorem classifyExtra (i : Fin 4) : classify (i.natAdd 88) = .inr i := by simp [classify]
@[simp] theorem separationOld (i j : Fin 88) :
    separation (i.castAdd 4) (j.castAdd 4) = FalsifaiC7.Mixed700.separation i j := by simp [separation, separated]

#print axioms realisation
#print axioms allSizes
#print axioms histMatches
end Cycle4Factors
