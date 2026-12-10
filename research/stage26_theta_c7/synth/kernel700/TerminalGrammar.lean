import Geometry

namespace Mixed700.Grammar
open C7Audit

structure Profile (α : Type) where
  size : α → Nat
  sep : α → α → Bool

/-- Each token denotes a packed list of actual cycle words of the prescribed length.
A positive separation bit requires every cross pair of words to be far. -/
structure Physical (p : Profile α) (d : Nat) where
  words : α → List (Word d)
  count : ∀ a, (words a).length = p.size a
  packed : ∀ a, (words a).Pairwise Far
  apart : ∀ a b, p.sep a b = true → Cross (words a) (words b)

def Physical.system {p : Profile α} (h : Physical p d) : System α d :=
  ⟨h.words, p.size, p.sep, h.count, h.packed, h.apart⟩

def product (p : Profile α) (q : Profile β) : Profile (α × β) where
  size ab := p.size ab.1 * q.size ab.2
  sep ab cd := p.sep ab.1 cd.1 || q.sep ab.2 cd.2

def physicalProduct {p : Profile α} {q : Profile β} (h : Physical p d) (g : Physical q e) : Physical (product p q) (d+e) :=
  let s := boxes h.system g.system
  ⟨s.words, s.count, s.packed, s.apart⟩

def table (n : Nat) (sizes masks : Array Nat) : Profile Nat where
  size i := if i<n then (sizes[i]?).getD 0 else 0
  sep i j := ((masks[i]?).getD 0).testBit j

def RowsOK (p : Profile α) (rows : Array (List α)) (s : Profile Nat) : Prop :=
  (∀ i : Fin rows.size, (rows[i.val].map p.size).sum = s.size i) ∧
  (∀ i : Fin rows.size, rows[i.val].Pairwise (fun a b => p.sep a b = true)) ∧
  (∀ i j : Fin rows.size, s.sep i j = true →
    (rows[i.val].all (fun a => rows[j.val].all (p.sep a))) = true)

instance (p : Profile α) (rows : Array (List α)) (s : Profile Nat) : Decidable (RowsOK p rows s) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))

def collect (p : Profile α) (h : Physical p d) (rows : Array (List α))
    (sizes masks : Array Nat) (ok : RowsOK p rows (table rows.size sizes masks)) :
    Physical (table rows.size sizes masks) d := by
  let s := table rows.size sizes masks
  let rs (i : Nat) := if hi : i < rows.size then rows[i] else []
  have ct (i : Nat) : ((rs i).map p.size).sum = s.size i := by
    by_cases hi : i < rows.size
    · simpa only [rs, dif_pos hi] using ok.1 ⟨i,hi⟩
    · simp [rs, s, table, hi]
  have ir (i : Nat) : (rs i).Pairwise (fun a b => p.sep a b = true) := by
    by_cases hi : i < rows.size
    · simpa only [rs, dif_pos hi] using ok.2.1 ⟨i,hi⟩
    · simp [rs,hi]
  have cr (i j : Nat) (hs : s.sep i j = true) : ∀ a ∈ rs i, ∀ b ∈ rs j, p.sep a b = true := by
    by_cases hi : i < rows.size <;> by_cases hj : j < rows.size
    · have hx := ok.2.2 ⟨i,hi⟩ ⟨j,hj⟩ hs
      simpa only [rs,dif_pos hi,dif_pos hj,List.all_eq_true] using hx
    all_goals simp [rs,hi,hj]
  let sys := combine h.system rs s.size s.sep ct ir cr
  exact ⟨sys.words, sys.count, sys.packed, sys.apart⟩

end Mixed700.Grammar
