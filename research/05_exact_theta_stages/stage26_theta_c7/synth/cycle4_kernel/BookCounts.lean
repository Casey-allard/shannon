import Cycle4Factors.Append

namespace Cycle4Factors
open ShannonBounds SimpleGraph FalsifaiC7.Parity
variable {V : Type*} [DecidableEq V]

theorem physicalCounts {G : SimpleGraph V} [DecidableRel G.Adj]
    (P Q N : Finset V) (a b q : Nat) (hs : Sep G P Q)
    (hp : P.card = a) (hq : Q.card = b)
    (hp0 : (far G P N).card = 0) (hqq : (far G Q N).card = q) :
    (P ∪ Q).card = a + b ∧ (far G (P ∪ Q) N).card = q :=
  ⟨(cardUnion hs).trans (congrArg₂ Nat.add hp hq),
   (congrArg Finset.card (farUnionOfZero P Q N hp0)).trans hqq⟩

end Cycle4Factors
