import Cycle5Books.Patch

namespace Cycle5Books
open ShannonBounds SimpleGraph ShannonBounds.BaseC7
open FalsifaiC7.Parity FalsifaiC7.BatchCheck FalsifaiC7.WordCheck
open Cycle4Factors

theorem droppedPack {k m : Nat} (rows : Vector (Fin k → Fin 88) m) (xs : List (Fin m))
    (rs : List Nat) (h : good k rs = true)
    (hr : xs.map (fun i : Fin m => (fun c : Fin k => ((rows[i.val]) c).castAdd 4))
         = rs.map (readRow k)) : dropped rows xs = pack k rs h := by
  ext v
  constructor
  · intro hv
    obtain ⟨i,hi,hv⟩ := Finset.mem_biUnion.mp hv
    apply Finset.mem_biUnion.mpr
    let w : Fin k → Fin 92 := fun c => ((rows[i.val]) c).castAdd 4
    refine ⟨w, memRaw.mpr ?_, (oldWord _).symm ▸ hv⟩
    apply List.mem_map.mp
    rw [← hr]
    exact List.mem_map.mpr ⟨i,List.mem_toFinset.mp hi,rfl⟩
  · intro hv
    obtain ⟨w,hw,hv⟩ := Finset.mem_biUnion.mp hv
    have hw' : w ∈ rs.map (readRow k) := List.mem_map.mpr (memRaw.mp hw)
    rw [← hr] at hw'
    obtain ⟨i,hi,rfl⟩ := List.mem_map.mp hw'
    rw [oldWord] at hv
    exact Finset.mem_biUnion.mpr ⟨i,List.mem_toFinset.mpr hi,hv⟩

variable {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V} [DecidableRel G.Adj]

theorem editCounts
    (O D A N₀ : Finset V) (oldJ oldQ delJ delQ addJ addQ : Nat)
    (hsub : D ⊆ O) (hsep : Sep G A (O \ D))
    (ho : O.card = oldJ) (hq : (far G O N₀).card = oldQ)
    (hd : D.card = delJ) (hf : (far G D N₀).card = delQ)
    (ha : A.card = addJ) (hg : (far G A N₀).card = addQ) :
    (A ∪ (O \ D)).card = addJ + (oldJ-delJ) ∧
    (far G (A ∪ (O \ D)) N₀).card = addQ + (oldQ-delQ) := by
  have hk : (O \ D).card = oldJ-delJ := by rw [Finset.card_sdiff_of_subset hsub,ho,hd]
  have hfar : far G (O \ D) N₀ = far G O N₀ \ far G D N₀ := by
    ext x
    cases he : hit G N₀ x <;> simp [far, he]
  have hsub' : far G D N₀ ⊆ far G O N₀ := fun x hx =>
    Finset.mem_filter.mpr ⟨hsub (Finset.mem_filter.mp hx).1,(Finset.mem_filter.mp hx).2⟩
  have hfk : (far G (O \ D) N₀).card = oldQ-delQ := by
    rw [hfar,Finset.card_sdiff_of_subset hsub',hq,hf]
  have hs : Sep G (far G A N₀) (far G (O \ D) N₀) := fun x hx y hy =>
    hsep x (Finset.mem_filter.mp hx).1 y (Finset.mem_filter.mp hy).1
  have hfa : far G (A ∪ (O \ D)) N₀ = far G A N₀ ∪ far G (O \ D) N₀ := Finset.filter_union _ _ _
  exact ⟨(cardUnion hsep).trans (congrArg₂ Nat.add ha hk),
    ((congrArg Finset.card hfa).trans (cardUnion hs)).trans (congrArg₂ Nat.add hg hfk)⟩

theorem editIndependent (O D A : Finset V) (ho : G.IsIndepSet ↑O) (ha : G.IsIndepSet ↑A)
   (hs : Sep G A (O \ D)) : G.IsIndepSet ↑(A ∪ (O \ D)) :=
  FalsifaiC7.Gadget.indepUnion ha
    (fun _ hx _ hy hn he => ho (Finset.mem_sdiff.mp hx).1 (Finset.mem_sdiff.mp hy).1 hn he) hs

end Cycle5Books
