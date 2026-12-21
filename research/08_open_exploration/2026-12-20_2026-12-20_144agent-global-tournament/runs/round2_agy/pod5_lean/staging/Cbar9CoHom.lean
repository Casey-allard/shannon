/-!
# `Cbar9CoHom.lean` — Kernel-Verified Gate v8 Co-Homomorphisms & Complement Dualities

Pure standalone Lean 4.32.2 (`Init`-only). Zero external imports, zero Mathlib,
zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms.

Kernel-verifies the explicit co-homomorphisms and complement dualities backing
Gate v8 (`2026-12-20-v8`):

1. **Co-homomorphisms (explicit witnesses + general families + strictness):**
   - `K_2 ≤ Cbar_9` (via `[0, 1]`, matching `BaseV8.lean`; also edge embedding
     `[0, 2]`, universality over all maps `Fin 2 → Fin 9`, equivalence
     `K_2 ≡ K_1`, lower bound `Kbar_2 ≤ Cbar_9`, and strictness `¬ (Cbar_9 ≤ K_2)`).
   - `Cbar_9 ≤ Cbar_7` (via `[0, 1, 2, 3, 4, 5, 6, 0, 6]`, matching `BaseV8.lean`,
     general theorem `Cbar_{m+2} ≤ Cbar_m` for all `m ≥ 3`, `Cbar_7 ≤ C_5` via
     `[0, 2, 4, 1, 3, 0, 2]` and `Cbar_5 ≅ C_5`, plus general odd-cycle
     non-existence `¬ (C_m → C_n)` for odd `3 ≤ m < n`, yielding strictness
     `¬ (Cbar_7 ≤ Cbar_9)` and `¬ (Cbar_5 ≤ Cbar_7)`).
   - `C_7 ≤ C_9` (via `[0, 1, 2, 3, 4, 5, 6]`, matching `BaseV8.lean`, general
     theorem `C_m ≤ C_{m+2}` for all `m ≥ 3`, giving `C_5 ≤ C_7 ≤ C_9 ≤ C_11 ≤ C_13`,
     `Kbar_4 ≤ C_9` via `[0, 2, 4, 6]`, pure-`omega` `alpha(C_7) ≤ 3`, strictness
     `¬ (C_9 ≤ C_7)`, and `¬ (C_7 ≤ Kbar_3)`).
   - `C_7 ≤ Pet` (via `[0, 0, 2, 2, 8, 8, 9]`, explicitly factored as
     `C_7 ≤ Kbar_4 ≤ Pet` using `[0, 0, 1, 1, 2, 2, 3]` and `[0, 2, 8, 9]`;
     also a distinct 5-vertex-image witness `[0, 0, 2, 2, 8, 6, 9]`; `Kbar_2 ≤ Petbar`
     via `[0, 1]`; strictness `¬ (Pet ≤ C_7)`; and a complete pure-kernel proof
     that **no injective co-homomorphism `C_7 ≤ Pet` exists**, via the exact
     classification of all 3-element dominating sets of `Pet` as the 10 open
     neighborhoods `N(v)` whose complement minus `v` is an induced `C_6`).
   - Remaining Gate v8 co-homomorphisms (`P_3 ≤ Kbar_2`, `C_4 ≤ Kbar_2`,
     `P_6 ≤ Kbar_3`, `P_6 ≤ C_7`) so the entire Gate v8 monotonicity block is
     backed in one standalone module.

2. **Exact Complement Dualities (`G ⊠ Gᶜ` diagonal independent set):**
   - General `Kbar_n ≤ G ⊠ Gᶜ` (and `Kbar_n ≤ Gᶜ ⊠ G`) for any `G : SimpleGraph n`.
   - `C_9 * Cbar_9 ≥ 9` (`Kbar_9 ≤ C_9 ⊠ Cbar_9`).
   - `Pet * Petbar ≥ 10` (`Kbar_10 ≤ Pet ⊠ Petbar`).
   - `C_7 * Cbar_7 ≥ 7` (`Kbar_7 ≤ C_7 ⊠ Cbar_7`).
   - `C_5 * Cbar_5 ≥ 5` (`Kbar_5 ≤ C_5 ⊠ Cbar_5`).

3. **Abstract Ordered-Monoid Spectral Functional Consequences:**
   - Bundles the Gate v8 axioms (`valid_Kbar`, `mono_cohom`, `submult`) over any
     ordered commutative monoid `(R, le, mul, ofNat)` (so it applies directly to
     `ℝ`-valued functionals like `ϑ`, `Θ`, `χ̄_f`, `H_f^F` without Mathlib) and
     derives the exact Gate v8 inequalities in a single theorem
     `spectral_gate_v8_suite`.
-/

namespace Cbar9CoHom

/-! ## §1. Simple Graphs, Complements, Strong Products, and Co-Homomorphisms -/

structure SimpleGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  symm : ∀ u v, adj u v = adj v u
  irrefl : ∀ u, adj u u = false

/-- Complement graph `Gᶜ`: distinct and non-adjacent in `G`. -/
def compl {n : Nat} (G : SimpleGraph n) : SimpleGraph n where
  adj u v := (u != v) && !G.adj u v
  symm u v := by
    rw [G.symm u v]
    by_cases h : u = v
    · subst h; simp
    · have h1 : (u != v) = true := bne_iff_ne.mpr h
      have h2 : (v != u) = true := bne_iff_ne.mpr (Ne.symm h)
      simp [h1, h2]
  irrefl u := by simp

theorem compl_adj_iff {n : Nat} (G : SimpleGraph n) (u v : Fin n) :
    (compl G).adj u v = true ↔ u ≠ v ∧ G.adj u v = false := by
  simp [compl, bne_iff_ne]

theorem compl_compl {n : Nat} (G : SimpleGraph n) : compl (compl G) = G := by
  cases G with
  | mk adj symm irrefl =>
    simp only [compl]
    congr 1
    funext u v
    by_cases h : u = v
    · subst h
      simp [irrefl u]
    · have hne : (u != v) = true := bne_iff_ne.mpr h
      cases hval : adj u v <;> simp [hne]

/-- Non-edge relation: distinct and non-adjacent (adjacency in `Gᶜ`). -/
def nonEdge {n : Nat} (G : SimpleGraph n) (u v : Fin n) : Prop :=
  u ≠ v ∧ G.adj u v = false

theorem nonEdge_iff_compl_adj {n : Nat} (G : SimpleGraph n) (u v : Fin n) :
    nonEdge G u v ↔ (compl G).adj u v = true :=
  (compl_adj_iff G u v).symm

/-- Graph homomorphism `G → H`: maps edges to edges. -/
def IsGraphHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Prop :=
  ∀ u v : Fin m, G.adj u v = true → H.adj (f u) (f v) = true

/-- Graph homomorphism existence. -/
def GraphHomLE {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  ∃ f : Fin m → Fin n, IsGraphHom G H f

/-- Co-homomorphism `f : G ≤ H`: a graph homomorphism `Gᶜ → Hᶜ`. -/
def IsCoHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Prop :=
  ∀ u v : Fin m, nonEdge G u v → nonEdge H (f u) (f v)

/-- Co-homomorphism preorder `G ≤ H`. -/
def CoHomLE {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  ∃ f : Fin m → Fin n, IsCoHom G H f

/-- Co-homomorphism equivalence `G ≡ H`. -/
def CoHomEquiv {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  CoHomLE G H ∧ CoHomLE H G

/-- Graph isomorphism `G ≅ H`. -/
def GraphIso {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : Prop :=
  ∃ (f : Fin m → Fin n) (g : Fin n → Fin m),
    (∀ u, g (f u) = u) ∧ (∀ v, f (g v) = v) ∧
    (∀ u v, G.adj u v = H.adj (f u) (f v))

theorem isCoHom_iff_isGraphHom_compl {m n : Nat}
    (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) :
    IsCoHom G H f ↔ IsGraphHom (compl G) (compl H) f := by
  constructor
  · intro hf u v huv
    exact (nonEdge_iff_compl_adj H _ _).mp (hf u v ((nonEdge_iff_compl_adj G _ _).mpr huv))
  · intro hf u v huv
    exact (nonEdge_iff_compl_adj H _ _).mpr (hf u v ((nonEdge_iff_compl_adj G _ _).mp huv))

theorem isCoHom_compl_iff_isGraphHom {m n : Nat}
    (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) :
    IsCoHom (compl G) (compl H) f ↔ IsGraphHom G H f := by
  rw [isCoHom_iff_isGraphHom_compl, compl_compl, compl_compl]

theorem coHomLE_compl_iff_graphHomLE {m n : Nat}
    (G : SimpleGraph m) (H : SimpleGraph n) :
    CoHomLE (compl G) (compl H) ↔ GraphHomLE G H := by
  constructor
  · rintro ⟨f, hf⟩; exact ⟨f, (isCoHom_compl_iff_isGraphHom G H f).mp hf⟩
  · rintro ⟨f, hf⟩; exact ⟨f, (isCoHom_compl_iff_isGraphHom G H f).mpr hf⟩

theorem isCoHom_refl {n : Nat} (G : SimpleGraph n) : IsCoHom G G id :=
  fun _ _ h => h

theorem coHomLE_refl {n : Nat} (G : SimpleGraph n) : CoHomLE G G :=
  ⟨id, isCoHom_refl G⟩

theorem isCoHom_comp {k m n : Nat}
    {G : SimpleGraph k} {H : SimpleGraph m} {K : SimpleGraph n}
    {f : Fin k → Fin m} {g : Fin m → Fin n}
    (hf : IsCoHom G H f) (hg : IsCoHom H K g) :
    IsCoHom G K (fun u => g (f u)) :=
  fun u v huv => hg (f u) (f v) (hf u v huv)

theorem coHomLE_trans {k m n : Nat}
    {G : SimpleGraph k} {H : SimpleGraph m} {K : SimpleGraph n}
    (h1 : CoHomLE G H) (h2 : CoHomLE H K) : CoHomLE G K := by
  rcases h1 with ⟨f, hf⟩
  rcases h2 with ⟨g, hg⟩
  exact ⟨fun u => g (f u), isCoHom_comp hf hg⟩

theorem coHomLE_of_graphIso {m n : Nat}
    {G : SimpleGraph m} {H : SimpleGraph n} (h : GraphIso G H) : CoHomLE G H := by
  rcases h with ⟨f, g, hgf, _, hadj⟩
  refine ⟨f, fun u v ⟨hne, hna⟩ => ⟨?_, ?_⟩⟩
  · intro heq
    have := congrArg g heq
    rw [hgf, hgf] at this
    exact hne this
  · rw [← hadj u v]; exact hna

theorem graphIso_symm {m n : Nat}
    {G : SimpleGraph m} {H : SimpleGraph n} (h : GraphIso G H) : GraphIso H G := by
  rcases h with ⟨f, g, hgf, hfg, hadj⟩
  refine ⟨g, f, hfg, hgf, fun u v => ?_⟩
  have := hadj (g u) (g v)
  rw [hfg, hfg] at this
  exact this.symm

/-- Encoding/decoding `Fin (m * n) ≃ Fin m × Fin n` via Euclidean division. -/
def prodEncode {m n : Nat} (a : Fin m) (b : Fin n) : Fin (m * n) :=
  ⟨a.val * n + b.val, by
    have ha : a.val + 1 ≤ m := a.isLt
    have hb : b.val < n := b.isLt
    have hmul : (a.val + 1) * n ≤ m * n := Nat.mul_le_mul_right n ha
    rw [Nat.add_mul, Nat.one_mul] at hmul
    omega⟩

def prodFst {m n : Nat} (p : Fin (m * n)) : Fin m :=
  ⟨p.val / n, by
    have hn : 0 < n := Nat.pos_of_ne_zero (fun h => by subst h; simp at p; exact p.elim0)
    exact Nat.div_lt_of_lt_mul (Nat.lt_of_lt_of_eq p.isLt (Nat.mul_comm m n))⟩

def prodSnd {m n : Nat} (p : Fin (m * n)) : Fin n :=
  ⟨p.val % n, by
    have hn : 0 < n := Nat.pos_of_ne_zero (fun h => by subst h; simp at p; exact p.elim0)
    exact Nat.mod_lt p.val hn⟩

theorem prodFst_encode {m n : Nat} (a : Fin m) (b : Fin n) :
    prodFst (prodEncode a b) = a := by
  apply Fin.ext
  change (a.val * n + b.val) / n = a.val
  have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le b.val) b.isLt
  rw [Nat.mul_comm a.val n, Nat.mul_add_div hn, Nat.div_eq_of_lt b.isLt, Nat.add_zero]

theorem prodSnd_encode {m n : Nat} (a : Fin m) (b : Fin n) :
    prodSnd (prodEncode a b) = b := by
  apply Fin.ext
  change (a.val * n + b.val) % n = b.val
  rw [Nat.mul_comm a.val n, Nat.mul_add_mod, Nat.mod_eq_of_lt b.isLt]

theorem prodEncode_eta {m n : Nat} (p : Fin (m * n)) :
    prodEncode (prodFst p) (prodSnd p) = p := by
  apply Fin.ext
  change (p.val / n) * n + p.val % n = p.val
  rw [Nat.mul_comm, Nat.div_add_mod]

theorem prodEncode_inj {m n : Nat} {a1 a2 : Fin m} {b1 b2 : Fin n}
    (h : prodEncode a1 b1 = prodEncode a2 b2) : a1 = a2 ∧ b1 = b2 := by
  constructor
  · have := congrArg prodFst h
    rw [prodFst_encode, prodFst_encode] at this
    exact this
  · have := congrArg prodSnd h
    rw [prodSnd_encode, prodSnd_encode] at this
    exact this

/-- Strong product `G ⊠ H` on `Fin (m * n)`. -/
def strongProd {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : SimpleGraph (m * n) where
  adj p q :=
    let a1 := prodFst p; let b1 := prodSnd p
    let a2 := prodFst q; let b2 := prodSnd q
    (p != q) && ((a1 == a2) || G.adj a1 a2) && ((b1 == b2) || H.adj b1 b2)
  symm p q := by
    simp only [Bool.and_assoc]
    have hne : (p != q) = (q != p) := by
      by_cases h : p = q
      · subst h; simp
      · have h1 : (p != q) = true := bne_iff_ne.mpr h
        have h2 : (q != p) = true := bne_iff_ne.mpr (Ne.symm h)
        rw [h1, h2]
    have ha : ((prodFst p == prodFst q) || G.adj (prodFst p) (prodFst q)) =
              ((prodFst q == prodFst p) || G.adj (prodFst q) (prodFst p)) := by
      rw [G.symm (prodFst p) (prodFst q)]
      by_cases h : prodFst p = prodFst q
      · simp [h]
      · simp [beq_false_of_ne h, beq_false_of_ne (Ne.symm h)]
    have hb : ((prodSnd p == prodSnd q) || H.adj (prodSnd p) (prodSnd q)) =
              ((prodSnd q == prodSnd p) || H.adj (prodSnd q) (prodSnd p)) := by
      rw [H.symm (prodSnd p) (prodSnd q)]
      by_cases h : prodSnd p = prodSnd q
      · simp [h]
      · simp [beq_false_of_ne h, beq_false_of_ne (Ne.symm h)]
    rw [hne, ha, hb]
  irrefl p := by simp

infixl:70 " ⊠ " => strongProd

theorem strongProd_adj_encode {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n)
    (a1 a2 : Fin m) (b1 b2 : Fin n) :
    (G ⊠ H).adj (prodEncode a1 b1) (prodEncode a2 b2) = true ↔
      (a1 ≠ a2 ∨ b1 ≠ b2) ∧
      (a1 = a2 ∨ G.adj a1 a2 = true) ∧
      (b1 = b2 ∨ H.adj b1 b2 = true) := by
  simp only [strongProd, prodFst_encode, prodSnd_encode, Bool.and_eq_true, Bool.or_eq_true,
    bne_iff_ne, beq_iff_eq]
  constructor
  · rintro ⟨⟨hne, ha⟩, hb⟩
    refine ⟨?_, ha, hb⟩
    by_cases h1 : a1 = a2
    · right
      intro h2
      subst h1; subst h2
      exact hne rfl
    · left; exact h1
  · rintro ⟨hne, ha, hb⟩
    refine ⟨⟨?_, ha⟩, hb⟩
    intro heq
    have ⟨h1, h2⟩ := prodEncode_inj heq
    rcases hne with h | h <;> contradiction

theorem strongProd_comm_iso {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) :
    GraphIso (G ⊠ H) (H ⊠ G) := by
  let f : Fin (m * n) → Fin (n * m) := fun p => prodEncode (prodSnd p) (prodFst p)
  let g : Fin (n * m) → Fin (m * n) := fun q => prodEncode (prodSnd q) (prodFst q)
  refine ⟨f, g, ?_, ?_, ?_⟩
  · intro p; simp only [f, g, prodFst_encode, prodSnd_encode, prodEncode_eta]
  · intro q; simp only [f, g, prodFst_encode, prodSnd_encode, prodEncode_eta]
  · intro p q
    have h1 := strongProd_adj_encode G H (prodFst p) (prodFst q) (prodSnd p) (prodSnd q)
    have h2 := strongProd_adj_encode H G (prodSnd p) (prodSnd q) (prodFst p) (prodFst q)
    rw [prodEncode_eta, prodEncode_eta] at h1
    apply Bool.eq_iff_iff.mpr
    rw [h1, h2]
    constructor
    · rintro ⟨hn, ha, hb⟩; exact ⟨hn.symm, hb, ha⟩
    · rintro ⟨hn, hb, ha⟩; exact ⟨hn.symm, ha, hb⟩

/-- Decidable Boolean checker for `IsCoHom`. -/
def checkCoHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Bool :=
  (List.finRange m).all fun u =>
    (List.finRange m).all fun v =>
      if u != v && !G.adj u v then
        (f u != f v) && !H.adj (f u) (f v)
      else true

theorem isCoHom_of_checkCoHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n)
    (f : Fin m → Fin n) (h : checkCoHom G H f = true) : IsCoHom G H f := by
  intro u v ⟨hne, hna⟩
  have h1 := List.all_eq_true.mp h u (List.mem_finRange u)
  have h2 := List.all_eq_true.mp h1 v (List.mem_finRange v)
  have hcond : (u != v && !G.adj u v) = true := by
    simp [bne_iff_ne, hne, hna]
  rw [hcond] at h2
  simpa [nonEdge, bne_iff_ne] using h2

/-- Decidable Boolean checker for `IsGraphHom`. -/
def checkGraphHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Bool :=
  (List.finRange m).all fun u =>
    (List.finRange m).all fun v =>
      if G.adj u v then H.adj (f u) (f v) else true

theorem isGraphHom_of_checkGraphHom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n)
    (f : Fin m → Fin n) (h : checkGraphHom G H f = true) : IsGraphHom G H f := by
  intro u v huv
  have h1 := List.all_eq_true.mp h u (List.mem_finRange u)
  have h2 := List.all_eq_true.mp h1 v (List.mem_finRange v)
  rw [huv] at h2
  exact h2

/-- Helper to build `Fin m → Fin n` from an explicit list literal. -/
def finMap {m n : Nat} (xs : List (Fin n)) (h : xs.length = m) (i : Fin m) : Fin n :=
  xs.get (i.cast h.symm)

/-! ## §2. Standard Gate v8 Graphs -/

/-- Empty (edgeless) graph `Kbar_n`. -/
def Kbar (n : Nat) : SimpleGraph n where
  adj _ _ := false
  symm _ _ := rfl
  irrefl _ := rfl

/-- Complete graph `K_n`. -/
def K (n : Nat) : SimpleGraph n where
  adj u v := u != v
  symm u v := by
    by_cases h : u = v
    · subst h; simp
    · by_cases hv : v = u
      · subst hv; simp
      · have h1 : (u != v) = true := bne_iff_ne.mpr h
        have h2 : (v != u) = true := bne_iff_ne.mpr (Ne.symm h)
        rw [h1, h2]
  irrefl u := by simp

def K1 : SimpleGraph 1 := K 1
def K2 : SimpleGraph 2 := K 2

/-- Path graph `P_n`. -/
def pathGraph (n : Nat) : SimpleGraph n where
  adj u v := (u.val + 1 == v.val) || (v.val + 1 == u.val)
  symm u v := by rw [Bool.or_comm]
  irrefl u := by
    cases h : ((u.val + 1 == u.val) || (u.val + 1 == u.val))
    · rfl
    · simp at h

/-- Cycle graph `C_n` (for `n ≥ 3`, the standard undirected `n`-cycle). -/
def cycleGraph (n : Nat) : SimpleGraph n where
  adj u v := (u != v) && (((u.val + 1) % n == v.val) || ((v.val + 1) % n == u.val))
  symm u v := by
    have hne : (u != v) = (v != u) := by
      by_cases h : u = v
      · subst h; simp
      · by_cases hv : v = u
        · subst hv; simp
        · have h1 : (u != v) = true := bne_iff_ne.mpr h
          have h2 : (v != u) = true := bne_iff_ne.mpr (Ne.symm h)
          rw [h1, h2]
    rw [hne, Bool.or_comm]
  irrefl u := by simp

def P3 : SimpleGraph 3 := pathGraph 3
def C4 : SimpleGraph 4 := cycleGraph 4
def P6 : SimpleGraph 6 := pathGraph 6
def C5 : SimpleGraph 5 := cycleGraph 5
def C7 : SimpleGraph 7 := cycleGraph 7
def C9 : SimpleGraph 9 := cycleGraph 9
def C11 : SimpleGraph 11 := cycleGraph 11
def C13 : SimpleGraph 13 := cycleGraph 13

def C5bar : SimpleGraph 5 := compl C5
def C7bar : SimpleGraph 7 := compl C7
def C9bar : SimpleGraph 9 := compl C9

/-- Standard Petersen graph `Pet` on `Fin 10`:
outer 5-cycle `0-1-2-3-4-0`, inner star `5-7-9-6-8-5`, spokes `i-(i+5)`. -/
def petersenAdj (a b : Fin 10) : Bool :=
  let i := a.val
  let j := b.val
  if i == j then false
  else if i < 5 && j < 5 then
    ((i + 1) % 5 == j) || ((j + 1) % 5 == i)
  else if i >= 5 && j >= 5 then
    let i' := i - 5
    let j' := j - 5
    ((i' + 2) % 5 == j') || ((j' + 2) % 5 == i')
  else if i < 5 then i + 5 == j
  else j + 5 == i

private theorem petersenAdj_symm : ∀ a b : Fin 10, petersenAdj a b = petersenAdj b a := by
  decide

private theorem petersenAdj_irrefl : ∀ a : Fin 10, petersenAdj a a = false := by
  decide

def Pet : SimpleGraph 10 where
  adj := petersenAdj
  symm := petersenAdj_symm
  irrefl := petersenAdj_irrefl

def Petbar : SimpleGraph 10 := compl Pet

/-- `C_5` is self-complementary via the explicit isomorphism `i ↦ 2i mod 5`. -/
theorem C5bar_iso_C5 : GraphIso C5bar C5 := by
  refine ⟨finMap [0, 2, 4, 1, 3] rfl, finMap [0, 3, 1, 4, 2] rfl, ?_, ?_, ?_⟩
  · decide
  · decide
  · decide

theorem C5_coHom_C5bar : CoHomLE C5 C5bar :=
  coHomLE_of_graphIso (graphIso_symm C5bar_iso_C5)

theorem C5bar_coHom_C5 : CoHomLE C5bar C5 :=
  coHomLE_of_graphIso C5bar_iso_C5

/-! ## §3. Exact Co-Homomorphism `K_2 ≤ Cbar_9` (and `K_2 ≡ K_1`, Strictness) -/

/-- Because `K_2` has no non-edges, EVERY map `f : Fin 2 → Fin n` is a co-homomorphism `K_2 ≤ G`. -/
theorem K2_isCoHom_all {n : Nat} (G : SimpleGraph n) (f : Fin 2 → Fin n) :
    IsCoHom K2 G f := by
  intro u v ⟨hne, hna⟩
  exfalso
  have htrue : K2.adj u v = true := bne_iff_ne.mpr hne
  rw [htrue] at hna
  cases hna

/-- Explicit Gate v8 witness `K_2 ≤ Cbar_9` via `[0, 1]` (matching `BaseV8.lean`). -/
theorem K2_isCoHom_C9bar_01 : IsCoHom K2 C9bar (finMap [0, 1] rfl) :=
  isCoHom_of_checkCoHom K2 C9bar (finMap [0, 1] rfl) (by decide)

theorem K2_le_C9bar : CoHomLE K2 C9bar :=
  ⟨finMap [0, 1] rfl, K2_isCoHom_C9bar_01⟩

/-- Edge-preserving witness `K_2 ≤ Cbar_9` via `[0, 2]`: simultaneously a
co-homomorphism AND a graph homomorphism (since `0` and `2` are adjacent in `Cbar_9`). -/
theorem K2_edge_embed_C9bar_02 :
    IsCoHom K2 C9bar (finMap [0, 2] rfl) ∧ IsGraphHom K2 C9bar (finMap [0, 2] rfl) :=
  ⟨isCoHom_of_checkCoHom K2 C9bar (finMap [0, 2] rfl) (by decide),
   isGraphHom_of_checkGraphHom K2 C9bar (finMap [0, 2] rfl) (by decide)⟩

/-- Exact equivalence `K_2 ≡ K_1` (so every spectral point satisfies `φ(K_2) = φ(K_1) = 1`). -/
theorem K2_equiv_K1 : CoHomEquiv K2 K1 :=
  ⟨⟨fun _ => ⟨0, by omega⟩, K2_isCoHom_all K1 _⟩,
   ⟨fun _ => ⟨0, by omega⟩, fun u v ⟨hne, _⟩ => by
      exfalso; apply hne; apply Fin.ext; omega⟩⟩

theorem Kbar1_le_K2 : CoHomLE (Kbar 1) K2 :=
  ⟨fun _ => ⟨0, by omega⟩, fun u v ⟨hne, _⟩ => by
    exfalso; apply hne; apply Fin.ext; omega⟩

/-- Lower-bound witness `Kbar_2 ≤ Cbar_9` via `[0, 1]` (edge `0-1` of `C_9` is a non-edge of `Cbar_9`). -/
theorem Kbar2_isCoHom_C9bar : IsCoHom (Kbar 2) C9bar (finMap [0, 1] rfl) :=
  isCoHom_of_checkCoHom (Kbar 2) C9bar (finMap [0, 1] rfl) (by decide)

theorem Kbar2_le_C9bar : CoHomLE (Kbar 2) C9bar :=
  ⟨finMap [0, 1] rfl, Kbar2_isCoHom_C9bar⟩

/-- Strictness: `¬ (Cbar_9 ≤ K_2)` since `{0, 1}` is a 2-independent set in `Cbar_9` while `K_2`
has no distinct non-adjacent pair. -/
theorem not_C9bar_le_K2 : ¬ CoHomLE C9bar K2 := by
  rintro ⟨f, hf⟩
  have hne : (⟨0, by decide⟩ : Fin 9) ≠ ⟨1, by decide⟩ := by decide
  have hna : C9bar.adj ⟨0, by decide⟩ ⟨1, by decide⟩ = false := by decide
  have ⟨hfne, hfna⟩ := hf ⟨0, by decide⟩ ⟨1, by decide⟩ ⟨hne, hna⟩
  have htrue : K2.adj (f ⟨0, by decide⟩) (f ⟨1, by decide⟩) = true := bne_iff_ne.mpr hfne
  rw [htrue] at hfna
  cases hfna

/-! ## §4. Exact Co-Homomorphism `Cbar_9 ≤ Cbar_7` (General Step + Strictness) -/

/-- Explicit Gate v8 witness `Cbar_9 ≤ Cbar_7` via `[0, 1, 2, 3, 4, 5, 6, 0, 6]`
(matching `BaseV8.lean`). Equivalently, a graph homomorphism `C_9 → C_7`. -/
theorem C9bar_isCoHom_C7bar : IsCoHom C9bar C7bar (finMap [0, 1, 2, 3, 4, 5, 6, 0, 6] rfl) :=
  isCoHom_of_checkCoHom C9bar C7bar (finMap [0, 1, 2, 3, 4, 5, 6, 0, 6] rfl) (by decide)

theorem C9bar_le_C7bar : CoHomLE C9bar C7bar :=
  ⟨finMap [0, 1, 2, 3, 4, 5, 6, 0, 6] rfl, C9bar_isCoHom_C7bar⟩

theorem C9_isGraphHom_C7 : IsGraphHom C9 C7 (finMap [0, 1, 2, 3, 4, 5, 6, 0, 6] rfl) :=
  (isCoHom_compl_iff_isGraphHom C9 C7 _).mp C9bar_isCoHom_C7bar

/-- General cycle-folding map `C_{m+2} → C_m` (`m ≥ 3`): wraps around `C_m` and bounces `0 - (m-1) - 0`. -/
def cycleFoldMap (m : Nat) (hm : 3 ≤ m) (i : Fin (m + 2)) : Fin m :=
  if h : i.val < m then ⟨i.val, h⟩
  else if i.val = m then ⟨0, by omega⟩
  else ⟨m - 1, by omega⟩

private theorem cycleFoldMap_step (m : Nat) (hm : 3 ≤ m) (u v : Fin (m + 2))
    (hstep : (u.val + 1) % (m + 2) = v.val) :
    (cycleGraph m).adj (cycleFoldMap m hm u) (cycleFoldMap m hm v) = true := by
  have hmod : (u.val + 1) % (m + 2) = if u.val + 1 < m + 2 then u.val + 1 else 0 := by
    split
    · exact Nat.mod_eq_of_lt ‹_›
    · have : u.val + 1 = m + 2 := by omega
      rw [this, Nat.mod_self]
  rw [hmod] at hstep
  simp only [cycleGraph, cycleFoldMap, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq]
  by_cases hu : u.val < m
  · by_cases hu1 : u.val + 1 < m
    · have hv : v.val = u.val + 1 := by split at hstep <;> omega
      have hvm : v.val < m := by omega
      simp only [hu, hvm, ↓reduceDIte]
      refine ⟨fun heq => by have := congrArg Fin.val heq; simp at this; omega, Or.inl ?_⟩
      rw [Nat.mod_eq_of_lt (by omega : u.val + 1 < m)]; omega
    · have hum : u.val = m - 1 := by omega
      have hv : v.val = m := by split at hstep <;> omega
      simp only [hu, hv, Nat.lt_irrefl, ↓reduceDIte, ↓reduceIte]
      refine ⟨fun heq => by
          have := congrArg (Fin.val : Fin m → Nat) heq
          dsimp only at this
          omega, Or.inl ?_⟩
      have : u.val + 1 = m := by omega
      rw [this, Nat.mod_self]
  · by_cases hu_eq : u.val = m
    · have hv : v.val = m + 1 := by split at hstep <;> omega
      have hnvm : ¬ (m + 1 < m) := by omega
      have hvne : m + 1 ≠ m := by omega
      simp only [hu_eq, hv, Nat.lt_irrefl, hnvm, hvne, ↓reduceDIte, ↓reduceIte]
      refine ⟨fun heq => by have := congrArg Fin.val heq; simp at this; omega, Or.inr ?_⟩
      have : m - 1 + 1 = m := by omega
      rw [this, Nat.mod_self]
    · have hu_last : u.val = m + 1 := by omega
      have hv : v.val = 0 := by split at hstep <;> omega
      have hmpos : 0 < m := by omega
      simp only [hu, hu_eq, hv, hmpos, ↓reduceDIte, ↓reduceIte]
      refine ⟨fun heq => by have := congrArg Fin.val heq; simp at this; omega, Or.inl ?_⟩
      have : m - 1 + 1 = m := by omega
      rw [this, Nat.mod_self]

/-- General homomorphism `C_{m+2} → C_m` for every `m ≥ 3`. -/
theorem cycle_hom_step (m : Nat) (hm : 3 ≤ m) :
    IsGraphHom (cycleGraph (m + 2)) (cycleGraph m) (cycleFoldMap m hm) := by
  intro u v huv
  simp only [cycleGraph, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq] at huv
  rcases huv.2 with h1 | h2
  · exact cycleFoldMap_step m hm u v h1
  · rw [(cycleGraph m).symm]
    exact cycleFoldMap_step m hm v u h2

/-- General co-homomorphism `Cbar_{m+2} ≤ Cbar_m` for every `m ≥ 3`. -/
theorem cycleCompl_le_step (m : Nat) (hm : 3 ≤ m) :
    CoHomLE (compl (cycleGraph (m + 2))) (compl (cycleGraph m)) :=
  (coHomLE_compl_iff_graphHomLE (cycleGraph (m + 2)) (cycleGraph m)).mpr
    ⟨cycleFoldMap m hm, cycle_hom_step m hm⟩

theorem C7bar_le_C5bar : CoHomLE C7bar C5bar :=
  cycleCompl_le_step 5 (by omega)

/-- Explicit `Cbar_7 ≤ C_5` witness matching `BaseV8.lean` (`[0, 2, 4, 1, 3, 0, 2]`). -/
theorem C7bar_isCoHom_C5 : IsCoHom C7bar C5 (finMap [0, 2, 4, 1, 3, 0, 2] rfl) :=
  isCoHom_of_checkCoHom C7bar C5 (finMap [0, 2, 4, 1, 3, 0, 2] rfl) (by decide)

theorem C7bar_le_C5 : CoHomLE C7bar C5 :=
  ⟨finMap [0, 2, 4, 1, 3, 0, 2] rfl, C7bar_isCoHom_C5⟩

/-- Signed lift of a single step along `C_n`. -/
private def cycleStepSign (n : Nat) (a b : Fin n) : Int :=
  if (a.val + 1) % n = b.val then 1 else -1

private theorem cycleStepSign_spec {n : Nat} (_hn : 3 ≤ n) (a b : Fin n)
    (hadj : (cycleGraph n).adj a b = true) :
    (cycleStepSign n a b = 1 ∨ cycleStepSign n a b = -1) ∧
    (n : Int) ∣ ((a.val : Int) + cycleStepSign n a b - (b.val : Int)) := by
  simp only [cycleGraph, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq] at hadj
  unfold cycleStepSign
  by_cases h : (a.val + 1) % n = b.val
  · rw [if_pos h]
    refine ⟨Or.inl rfl, ?_⟩
    have ha := a.isLt
    have hb := b.isLt
    by_cases hlt : a.val + 1 < n
    · rw [Nat.mod_eq_of_lt hlt] at h
      refine ⟨0, by omega⟩
    · have : a.val + 1 = n := by omega
      rw [this, Nat.mod_self] at h
      refine ⟨1, by omega⟩
  · rw [if_neg h]
    have hrev : (b.val + 1) % n = a.val := hadj.2.resolve_left h
    refine ⟨Or.inr rfl, ?_⟩
    have ha := a.isLt
    have hb := b.isLt
    by_cases hlt : b.val + 1 < n
    · rw [Nat.mod_eq_of_lt hlt] at hrev
      refine ⟨0, by omega⟩
    · have : b.val + 1 = n := by omega
      rw [this, Nat.mod_self] at hrev
      refine ⟨-1, by omega⟩

private theorem cycleWalk_sum {m n : Nat} (hm : 3 ≤ m) (hn : 3 ≤ n)
    (f : Fin m → Fin n) (hf : IsGraphHom (cycleGraph m) (cycleGraph n) f) :
    ∀ k : Nat, ∃ s : Int,
      (n : Int) ∣ ((f ⟨0, by omega⟩).val + s - (f ⟨k % m, Nat.mod_lt k (by omega)⟩).val) ∧
      s.natAbs ≤ k ∧
      (s - (k : Int)) % 2 = 0
  | 0 => ⟨0, ⟨0, by simp⟩, by omega, by omega⟩
  | k + 1 => by
    rcases cycleWalk_sum hm hn f hf k with ⟨s, hdvd, habs, hpar⟩
    let u : Fin m := ⟨k % m, Nat.mod_lt k (by omega)⟩
    let v : Fin m := ⟨(k + 1) % m, Nat.mod_lt (k + 1) (by omega)⟩
    have hu_adj_v : (cycleGraph m).adj u v = true := by
      simp only [cycleGraph, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq]
      have hmod : (u.val + 1) % m = v.val := by
        change (k % m + 1) % m = (k + 1) % m
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      refine ⟨?_, Or.inl hmod⟩
      intro heq
      have hval : k % m = (k + 1) % m := congrArg Fin.val heq
      have : (k % m + 1) % m = k % m := by
        change (u.val + 1) % m = u.val
        rw [hmod]
        exact hval.symm
      by_cases hlt : k % m + 1 < m
      · rw [Nat.mod_eq_of_lt hlt] at this; omega
      · have hkm : k % m = m - 1 := by
          have := Nat.mod_lt k (by omega : 0 < m); omega
        rw [hkm, show m - 1 + 1 = m by omega, Nat.mod_self] at this
        omega
    have hstep := cycleStepSign_spec hn (f u) (f v) (hf u v hu_adj_v)
    let δ := cycleStepSign n (f u) (f v)
    refine ⟨s + δ, ?_, ?_, ?_⟩
    · rcases hdvd with ⟨q1, hq1⟩
      rcases hstep.2 with ⟨q2, hq2⟩
      exact ⟨q1 + q2, by rw [Int.mul_add]; dsimp only [u, v, δ] at hq2 ⊢; omega⟩
    · rcases hstep.1 with hδ | hδ <;> omega
    · rcases hstep.1 with hδ | hδ <;> omega

/-- General odd-cycle obstruction: for any odd `m` with `3 ≤ m < n`, there is NO
graph homomorphism `C_m → C_n` (equivalently, NO co-homomorphism `Cbar_m ≤ Cbar_n`). -/
theorem odd_cycle_no_hom_lt {m n : Nat} (hm : 3 ≤ m) (hodd : m % 2 = 1) (hlt : m < n) :
    ¬ GraphHomLE (cycleGraph m) (cycleGraph n) := by
  rintro ⟨f, hf⟩
  rcases cycleWalk_sum hm (by omega : 3 ≤ n) f hf m with ⟨s, hdvd, habs, hpar⟩
  have hmod : m % m = 0 := Nat.mod_self m
  have hdvd_s : (n : Int) ∣ s := by
    rcases hdvd with ⟨q, hq⟩
    have hf0 : (f ⟨m % m, Nat.mod_lt m (by omega)⟩).val = (f ⟨0, by omega⟩).val :=
      congrArg (fun x : Fin m => (f x).val) (Fin.ext hmod)
    exact ⟨q, by omega⟩
  have hs0 : s = 0 := by
    rcases hdvd_s with ⟨q, hq⟩
    by_cases hq0 : q = 0
    · rw [hq0, Int.mul_zero] at hq; exact hq
    · have : n ≤ s.natAbs := by
        rw [hq, Int.natAbs_mul]
        have hqn : 1 ≤ q.natAbs := by omega
        have := Nat.mul_le_mul_left n hqn
        simpa using this
      omega
  rw [hs0] at hpar
  omega

/-- Strict separation: `¬ (Cbar_7 ≤ Cbar_9)`. -/
theorem not_C7bar_le_C9bar : ¬ CoHomLE C7bar C9bar := by
  unfold C7bar C9bar
  rw [coHomLE_compl_iff_graphHomLE]
  exact odd_cycle_no_hom_lt (by omega) (by omega) (by omega)

/-- Strict separation: `¬ (Cbar_5 ≤ Cbar_7)`. -/
theorem not_C5bar_le_C7bar : ¬ CoHomLE C5bar C7bar := by
  unfold C5bar C7bar
  rw [coHomLE_compl_iff_graphHomLE]
  exact odd_cycle_no_hom_lt (by omega) (by omega) (by omega)

/-! ## §5. Exact Co-Homomorphism `C_7 ≤ C_9` (General Step + Strictness) -/

/-- Explicit Gate v8 witness `C_7 ≤ C_9` via `[0, 1, 2, 3, 4, 5, 6]` (matching `BaseV8.lean`). -/
theorem C7_isCoHom_C9 : IsCoHom C7 C9 (finMap [0, 1, 2, 3, 4, 5, 6] rfl) :=
  isCoHom_of_checkCoHom C7 C9 (finMap [0, 1, 2, 3, 4, 5, 6] rfl) (by decide)

theorem C7_le_C9 : CoHomLE C7 C9 :=
  ⟨finMap [0, 1, 2, 3, 4, 5, 6] rfl, C7_isCoHom_C9⟩

/-- General co-homomorphism `C_m ≤ C_{m+2}` for all `m ≥ 3` via inclusion `i ↦ i`. -/
theorem cycle_isCoHom_step (m : Nat) (_hm : 3 ≤ m) :
    IsCoHom (cycleGraph m) (cycleGraph (m + 2)) (fun i => ⟨i.val, by omega⟩) := by
  intro u v ⟨hne, hna⟩
  refine ⟨fun heq => hne (Fin.ext (congrArg (fun x : Fin (m + 2) => x.val) heq)), ?_⟩
  simp only [cycleGraph, Bool.and_eq_false_iff, Bool.or_eq_false_iff, bne_eq_false_iff_eq,
    beq_eq_false_iff_ne] at hna ⊢
  right
  have hu := u.isLt
  have hv := v.isLt
  have hna' := hna.resolve_left hne
  have h1 : (u.val + 1) % m ≠ v.val := by simpa [bne_iff_ne] using hna'.1
  have h2 : (v.val + 1) % m ≠ u.val := by simpa [bne_iff_ne] using hna'.2
  have h1' : (u.val + 1) % (m + 2) ≠ v.val := by
    rw [Nat.mod_eq_of_lt (by omega : u.val + 1 < m + 2)]
    intro heq
    apply h1
    rw [Nat.mod_eq_of_lt (by omega : u.val + 1 < m)]
    exact heq
  have h2' : (v.val + 1) % (m + 2) ≠ u.val := by
    rw [Nat.mod_eq_of_lt (by omega : v.val + 1 < m + 2)]
    intro heq
    apply h2
    rw [Nat.mod_eq_of_lt (by omega : v.val + 1 < m)]
    exact heq
  exact ⟨h1', h2'⟩

theorem cycle_le_step (m : Nat) (hm : 3 ≤ m) :
    CoHomLE (cycleGraph m) (cycleGraph (m + 2)) :=
  ⟨fun i => ⟨i.val, by omega⟩, cycle_isCoHom_step m hm⟩

theorem C5_le_C7 : CoHomLE C5 C7 := cycle_le_step 5 (by omega)
theorem C9_le_C11 : CoHomLE C9 C11 := cycle_le_step 9 (by omega)
theorem C11_le_C13 : CoHomLE C11 C13 := cycle_le_step 11 (by omega)
theorem C7_le_C13 : CoHomLE C7 C13 :=
  coHomLE_trans C7_le_C9 (coHomLE_trans C9_le_C11 C11_le_C13)

/-- `Kbar_4 ≤ C_9` via `{0, 2, 4, 6}` (certifying `α(C_9) ≥ 4`). -/
theorem Kbar4_isCoHom_C9 : IsCoHom (Kbar 4) C9 (finMap [0, 2, 4, 6] rfl) :=
  isCoHom_of_checkCoHom (Kbar 4) C9 (finMap [0, 2, 4, 6] rfl) (by decide)

theorem Kbar4_le_C9 : CoHomLE (Kbar 4) C9 :=
  ⟨finMap [0, 2, 4, 6] rfl, Kbar4_isCoHom_C9⟩

/-- Helper: in `C_7`, non-adjacency implies modular distance ≥ 2 (pure `omega`). -/
private theorem C7_nonadj_dist {u v : Fin 7} (hne : u ≠ v) (hna : C7.adj u v = false) :
    (u.val + 1) % 7 ≠ v.val ∧ (v.val + 1) % 7 ≠ u.val := by
  simp only [C7, cycleGraph, Bool.and_eq_false_iff, Bool.or_eq_false_iff] at hna
  have huv : (u != v) ≠ false := by simp [hne]
  have hor := hna.resolve_left huv
  constructor
  · intro h; have := beq_iff_eq.mpr h; rw [this] at hor; cases hor.1
  · intro h; have := beq_iff_eq.mpr h; rw [this] at hor; cases hor.2

/-- Pure-`omega` proof that `α(C_7) ≤ 3`: no `Kbar_4 ≤ C_7` exists. -/
private theorem C7_sorted_indep4_false {a b c d : Fin 7}
    (hab : a.val < b.val) (hbc : b.val < c.val) (hcd : c.val < d.val)
    (e01 : C7.adj a b = false) (e12 : C7.adj b c = false)
    (e23 : C7.adj c d = false) (e03 : C7.adj a d = false) : False := by
  have d01 := C7_nonadj_dist (fun h => by have := congrArg Fin.val h; omega) e01
  have d12 := C7_nonadj_dist (fun h => by have := congrArg Fin.val h; omega) e12
  have d23 := C7_nonadj_dist (fun h => by have := congrArg Fin.val h; omega) e23
  have d03 := C7_nonadj_dist (fun h => by have := congrArg Fin.val h; omega) e03
  have ha := a.isLt; have hb := b.isLt; have hc := c.isLt; have hd := d.isLt
  have h1 : a.val + 1 < b.val := by
    have := d01.1; rw [Nat.mod_eq_of_lt (by omega : a.val + 1 < 7)] at this; omega
  have h2 : b.val + 1 < c.val := by
    have := d12.1; rw [Nat.mod_eq_of_lt (by omega : b.val + 1 < 7)] at this; omega
  have h3 : c.val + 1 < d.val := by
    have := d23.1; rw [Nat.mod_eq_of_lt (by omega : c.val + 1 < 7)] at this; omega
  have ha0 : a.val = 0 := by omega
  have hd6 : d.val = 6 := by omega
  apply d03.2
  rw [hd6, ha0]

/-! ### Small `Init`-only List Helpers -/

private theorem length_erase_add_one_of_mem {α : Type} [BEq α] [LawfulBEq α]
    {x : α} {xs : List α} (h : x ∈ xs) : (xs.erase x).length + 1 = xs.length := by
  induction xs with
  | nil => cases h
  | cons y rest ih =>
    by_cases hy : y = x
    · subst hy
      simp [List.erase_cons_head]
    · have hmem : x ∈ rest := (List.mem_cons.mp h).resolve_left (Ne.symm hy)
      have hne : (y == x) = false := beq_false_of_ne hy
      simp only [List.erase_cons, hne, Bool.false_eq_true, ↓reduceIte, List.length_cons]
      have := ih hmem
      omega

private theorem nodup_length_le_of_subset {α : Type} [BEq α] [LawfulBEq α]
    (l1 l2 : List α) (hnd : l1.Nodup) (hsub : ∀ x ∈ l1, x ∈ l2) : l1.length ≤ l2.length := by
  induction l1 generalizing l2 with
  | nil => exact Nat.zero_le _
  | cons x rest ih =>
    rw [List.Nodup, List.pairwise_cons] at hnd
    have hx : x ∈ l2 := hsub x (by simp)
    have hsub' : ∀ y ∈ rest, y ∈ l2.erase x :=
      fun y hy => (List.mem_erase_of_ne (Ne.symm (hnd.1 y hy))).mpr (hsub y (by simp [hy]))
    have hih := ih (l2.erase x) hnd.2 hsub'
    have he := length_erase_add_one_of_mem hx
    simp only [List.length_cons]
    omega

theorem not_Kbar4_le_C7 : ¬ CoHomLE (Kbar 4) C7 := by
  rintro ⟨f, hf⟩
  have hna : ∀ i j : Fin 4, i ≠ j → f i ≠ f j ∧ C7.adj (f i) (f j) = false :=
    fun i j hij => hf i j ⟨hij, rfl⟩
  let xs : List (Fin 7) := (List.finRange 4).map f
  let inImg : Fin 7 → Bool := fun v => (List.finRange 4).any (fun i => f i == v)
  let picked : List (Fin 7) := (List.finRange 7).filter inImg
  have hfr4_nd : (List.finRange 4).Nodup := by decide
  have hfr7_nd : (List.finRange 7).Nodup := by decide
  have hnodup_xs : xs.Nodup :=
    List.Pairwise.map f (fun {a b} hab heq => (hna a b hab).1 heq) hfr4_nd
  have hmem_picked : ∀ v : Fin 7, v ∈ picked ↔ ∃ i : Fin 4, f i = v := by
    intro v
    simp only [picked, List.mem_filter, List.mem_finRange, true_and, inImg, List.any_eq_true, beq_iff_eq]
  have hpicked_len : picked.length = 4 := by
    have hsub1 : ∀ v ∈ picked, v ∈ xs := by
      intro v hv
      rcases (hmem_picked v).mp hv with ⟨i, rfl⟩
      exact List.mem_map.mpr ⟨i, List.mem_finRange i, rfl⟩
    have hsub2 : ∀ v ∈ xs, v ∈ picked := by
      intro v hv
      rcases List.mem_map.mp hv with ⟨i, _, rfl⟩
      exact (hmem_picked _).mpr ⟨i, rfl⟩
    have h1 := nodup_length_le_of_subset picked xs (List.Pairwise.filter _ hfr7_nd) hsub1
    have h2 := nodup_length_le_of_subset xs picked hnodup_xs hsub2
    have hxs_len : xs.length = 4 := by simp [xs]
    omega
  have hsorted : picked.Pairwise (fun u v => u.val < v.val) :=
    List.Pairwise.filter _ (by decide : (List.finRange 7).Pairwise (fun u v => u.val < v.val))
  have pair_na : ∀ u v : Fin 7, u ∈ picked → v ∈ picked → u ≠ v → C7.adj u v = false := by
    intro u v hu hv hne
    rcases (hmem_picked u).mp hu with ⟨i, rfl⟩
    rcases (hmem_picked v).mp hv with ⟨j, rfl⟩
    have hij : i ≠ j := fun h => hne (congrArg f h)
    exact (hna i j hij).2
  match hp : picked with
  | [a, b, c, d] =>
    rw [hp] at hsorted
    have hab : a.val < b.val := (List.pairwise_cons.mp hsorted).1 b (by simp)
    have hbc : b.val < c.val := (List.pairwise_cons.mp (List.pairwise_cons.mp hsorted).2).1 c (by simp)
    have hcd : c.val < d.val :=
      (List.pairwise_cons.mp (List.pairwise_cons.mp (List.pairwise_cons.mp hsorted).2).2).1 d (by simp)
    have ma : a ∈ picked := by rw [hp]; simp
    have mb : b ∈ picked := by rw [hp]; simp
    have mc : c ∈ picked := by rw [hp]; simp
    have md : d ∈ picked := by rw [hp]; simp
    exact C7_sorted_indep4_false hab hbc hcd
      (pair_na a b ma mb (fun h => by have := congrArg Fin.val h; omega))
      (pair_na b c mb mc (fun h => by have := congrArg Fin.val h; omega))
      (pair_na c d mc md (fun h => by have := congrArg Fin.val h; omega))
      (pair_na a d ma md (fun h => by have := congrArg Fin.val h; omega))
  | [] => simp [hp] at hpicked_len
  | [_] => simp [hp] at hpicked_len
  | [_, _] => simp [hp] at hpicked_len
  | [_, _, _] => simp [hp] at hpicked_len
  | _ :: _ :: _ :: _ :: _ :: _ => simp [hp] at hpicked_len

/-- Strict separation: `¬ (C_9 ≤ C_7)` (since `α(C_9) ≥ 4 > 3 ≥ α(C_7)`). -/
theorem not_C9_le_C7 : ¬ CoHomLE C9 C7 :=
  fun h => not_Kbar4_le_C7 (coHomLE_trans Kbar4_le_C9 h)

/-- Also `¬ (C_7 ≤ Kbar_3)` (since `ω(C_7) = 2`, every clique cover of size 3 covers at most `6 < 7` vertices). -/
theorem not_C7_le_Kbar3 : ¬ CoHomLE C7 (Kbar 3) := by
  rintro ⟨f, hf⟩
  have adj_of_eq : ∀ u v : Fin 7, u ≠ v → f u = f v → C7.adj u v = true := by
    intro u v hne heq
    cases hval : C7.adj u v
    · exfalso; exact (hf u v ⟨hne, hval⟩).1 heq
    · rfl
  have no_tri : ∀ u v w : Fin 7, u ≠ v → v ≠ w → u ≠ w →
      ¬ (f u = f v ∧ f v = f w) := by
    intro u v w huv hvw huw ⟨h1, h2⟩
    have e1 := adj_of_eq u v huv h1
    have e2 := adj_of_eq v w hvw h2
    have e3 := adj_of_eq u w huw (h1.trans h2)
    have ht : ∀ a b c : Fin 7, C7.adj a b = true → C7.adj b c = true → C7.adj a c = false := by
      intro a b c hab hbc
      simp only [C7, cycleGraph, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq] at hab hbc
      simp only [C7, cycleGraph, Bool.and_eq_false_iff, Bool.or_eq_false_iff, beq_eq_false_iff_ne]
      have ha' := a.isLt; have hb' := b.isLt; have hc' := c.isLt
      have hne1 : a.val ≠ b.val := fun h => hab.1 (Fin.ext h)
      have hne2 : b.val ≠ c.val := fun h => hbc.1 (Fin.ext h)
      right
      rcases hab.2 with h1 | h1 <;> rcases hbc.2 with h2 | h2 <;> constructor <;> omega
    rw [ht u v w e1 e2] at e3
    cases e3
  -- Classify all 7 vertices into the 3 fibers of `f`; pigeonhole gives a fiber of size ≥ 3.
  let c0 := (List.finRange 7).filter (fun u => f u == ⟨0, by omega⟩)
  let c1 := (List.finRange 7).filter (fun u => f u == ⟨1, by omega⟩)
  let c2 := (List.finRange 7).filter (fun u => f u == ⟨2, by omega⟩)
  have hsum : ∀ (xs : List (Fin 7)),
      (xs.filter (fun u => f u == ⟨0, by omega⟩)).length +
      (xs.filter (fun u => f u == ⟨1, by omega⟩)).length +
      (xs.filter (fun u => f u == ⟨2, by omega⟩)).length = xs.length := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x rest ih =>
      have hx := (f x).isLt
      simp only [List.filter_cons, List.length_cons]
      have hcases : f x = ⟨0, by omega⟩ ∨ f x = ⟨1, by omega⟩ ∨ f x = ⟨2, by omega⟩ := by
        have hx := (f x).isLt
        by_cases h0 : (f x).val = 0
        · left; exact Fin.ext h0
        · by_cases h1 : (f x).val = 1
          · right; left; exact Fin.ext h1
          · right; right; exact Fin.ext (by dsimp; omega)
      rcases hcases with h | h | h
      · rw [h]
        have h00 : ((⟨0, by omega⟩ : Fin 3) == ⟨0, by omega⟩) = true := rfl
        have h01 : ((⟨0, by omega⟩ : Fin 3) == ⟨1, by omega⟩) = false := rfl
        have h02 : ((⟨0, by omega⟩ : Fin 3) == ⟨2, by omega⟩) = false := rfl
        rw [h00, h01, h02]
        simp only [↓reduceIte, Bool.false_eq_true, List.length_cons]
        omega
      · rw [h]
        have h10 : ((⟨1, by omega⟩ : Fin 3) == ⟨0, by omega⟩) = false := rfl
        have h11 : ((⟨1, by omega⟩ : Fin 3) == ⟨1, by omega⟩) = true := rfl
        have h12 : ((⟨1, by omega⟩ : Fin 3) == ⟨2, by omega⟩) = false := rfl
        rw [h10, h11, h12]
        simp only [↓reduceIte, Bool.false_eq_true, List.length_cons]
        omega
      · rw [h]
        have h20 : ((⟨2, by omega⟩ : Fin 3) == ⟨0, by omega⟩) = false := rfl
        have h21 : ((⟨2, by omega⟩ : Fin 3) == ⟨1, by omega⟩) = false := rfl
        have h22 : ((⟨2, by omega⟩ : Fin 3) == ⟨2, by omega⟩) = true := rfl
        rw [h20, h21, h22]
        simp only [↓reduceIte, Bool.false_eq_true, List.length_cons]
        omega
  have hlen : c0.length + c1.length + c2.length = 7 := by
    have := hsum (List.finRange 7)
    simp only [List.length_finRange] at this
    exact this
  have nodup_finRange : (List.finRange 7).Nodup := by decide
  have contra_of_len : ∀ (t : Fin 3),
      ((List.finRange 7).filter (fun u => f u == t)).length ≥ 3 → False := by
    intro t hge
    let ys := (List.finRange 7).filter (fun u => f u == t)
    have hnd : ys.Nodup := List.Pairwise.filter _ nodup_finRange
    have hmem_eq : ∀ u ∈ ys, f u = t := fun u hu => beq_iff_eq.mp (List.mem_filter.mp hu).2
    match hy : ys with
    | [] => simp [ys, hy] at hge
    | [_] => simp [ys, hy] at hge
    | [_, _] => simp [ys, hy] at hge
    | a :: b :: c :: rest =>
      rw [List.Nodup, List.pairwise_cons] at hnd
      have ha_ne_b : a ≠ b := hnd.1 b (by simp)
      have ha_ne_c : a ≠ c := hnd.1 c (by simp)
      have hnd2 := List.pairwise_cons.mp hnd.2
      have hb_ne_c : b ≠ c := hnd2.1 c (by simp)
      have hfa : f a = t := hmem_eq a (by simp)
      have hfb : f b = t := hmem_eq b (by simp)
      have hfc : f c = t := hmem_eq c (by simp)
      exact no_tri a b c ha_ne_b hb_ne_c ha_ne_c ⟨hfa.trans hfb.symm, hfb.trans hfc.symm⟩
  by_cases h0 : c0.length ≥ 3
  · exact contra_of_len ⟨0, by omega⟩ h0
  · by_cases h1 : c1.length ≥ 3
    · exact contra_of_len ⟨1, by omega⟩ h1
    · have h2 : c2.length ≥ 3 := by omega
      exact contra_of_len ⟨2, by omega⟩ h2

/-! ## §6. Exact Co-Homomorphism `C_7 ≤ Pet` (+ Factorization, Strictness, Non-Injectivity) -/

/-- Clique cover of `C_7` into 4 cliques: `{0,1}, {2,3}, {4,5}, {6}` gives `C_7 ≤ Kbar_4`. -/
theorem C7_isCoHom_Kbar4 : IsCoHom C7 (Kbar 4) (finMap [0, 0, 1, 1, 2, 2, 3] rfl) :=
  isCoHom_of_checkCoHom C7 (Kbar 4) (finMap [0, 0, 1, 1, 2, 2, 3] rfl) (by decide)

theorem C7_le_Kbar4 : CoHomLE C7 (Kbar 4) :=
  ⟨finMap [0, 0, 1, 1, 2, 2, 3] rfl, C7_isCoHom_Kbar4⟩

/-- Exact independent set of size 4 in `Pet`: `{0, 2, 8, 9}` gives `Kbar_4 ≤ Pet` (matching `BaseV8.lean`). -/
theorem Kbar4_isCoHom_Pet : IsCoHom (Kbar 4) Pet (finMap [0, 2, 8, 9] rfl) :=
  isCoHom_of_checkCoHom (Kbar 4) Pet (finMap [0, 2, 8, 9] rfl) (by decide)

theorem Kbar4_le_Pet : CoHomLE (Kbar 4) Pet :=
  ⟨finMap [0, 2, 8, 9] rfl, Kbar4_isCoHom_Pet⟩

/-- Explicit Gate v8 witness `C_7 ≤ Pet` via `[0, 0, 2, 2, 8, 8, 9]`,
factored explicitly as `C_7 ≤ Kbar_4 ≤ Pet`. -/
theorem C7_isCoHom_Pet : IsCoHom C7 Pet (finMap [0, 0, 2, 2, 8, 8, 9] rfl) :=
  isCoHom_of_checkCoHom C7 Pet (finMap [0, 0, 2, 2, 8, 8, 9] rfl) (by decide)

theorem C7_le_Pet : CoHomLE C7 Pet :=
  coHomLE_trans C7_le_Kbar4 Kbar4_le_Pet

/-- Distinct 5-vertex-image co-homomorphism `C_7 ≤ Pet` via `[0, 0, 2, 2, 8, 6, 9]`
(maps the path `4-5-6` onto the induced `P_3` `8-6-9` of `Pet`). -/
theorem C7_isCoHom_Pet_5img : IsCoHom C7 Pet (finMap [0, 0, 2, 2, 8, 6, 9] rfl) :=
  isCoHom_of_checkCoHom C7 Pet (finMap [0, 0, 2, 2, 8, 6, 9] rfl) (by decide)

/-- Lower-bound witness `Kbar_2 ≤ Petbar` via `[0, 1]` (matching `BaseV8.lean`). -/
theorem Kbar2_isCoHom_Petbar : IsCoHom (Kbar 2) Petbar (finMap [0, 1] rfl) :=
  isCoHom_of_checkCoHom (Kbar 2) Petbar (finMap [0, 1] rfl) (by decide)

theorem Kbar2_le_Petbar : CoHomLE (Kbar 2) Petbar :=
  ⟨finMap [0, 1] rfl, Kbar2_isCoHom_Petbar⟩

/-- Strict separation: `¬ (Pet ≤ C_7)` (since `α(Pet) ≥ 4 > 3 ≥ α(C_7)`). -/
theorem not_Pet_le_C7 : ¬ CoHomLE Pet C7 :=
  fun h => not_Kbar4_le_C7 (coHomLE_trans Kbar4_le_Pet h)

/-- `Pet` is triangle-free (`ω(Pet) ≤ 2`), checked instantly via 10-bit `petMask`. -/
private def petMask (v : Fin 10) : Nat :=
  match v.val with
  | 0 => 50   -- {1,4,5}
  | 1 => 69   -- {0,2,6}
  | 2 => 138  -- {1,3,7}
  | 3 => 276  -- {2,4,8}
  | 4 => 521  -- {0,3,9}
  | 5 => 385  -- {0,7,8}
  | 6 => 770  -- {1,8,9}
  | 7 => 548  -- {2,5,9}
  | 8 => 104  -- {3,5,6}
  | _ => 208  -- {4,6,7}

private theorem petMask_spec : ∀ v w : Fin 10,
    Pet.adj v w = Nat.testBit (petMask v) w.val := by
  decide

private theorem Pet_disjoint_nbhd_of_adj :
    ∀ a b : Fin 10, Nat.testBit (petMask a) b.val = true → (petMask a &&& petMask b) == 0 := by
  decide

theorem Pet_triangle_free :
    ∀ a b c : Fin 10, Pet.adj a b = true → Pet.adj b c = true → Pet.adj a c = false := by
  intro a b c hab hbc
  rw [petMask_spec] at hab hbc ⊢
  have hzero : petMask a &&& petMask b = 0 := beq_iff_eq.mp (Pet_disjoint_nbhd_of_adj a b hab)
  have hbit := congrArg (fun x => Nat.testBit x c.val) hzero
  rw [Nat.testBit_and, Nat.zero_testBit] at hbit
  have hbc' : Nat.testBit (petMask b) c.val = true := hbc
  rw [hbc', Bool.and_true] at hbit
  exact hbit

/-! ### Pure-kernel proof that NO injective co-homomorphism `C_7 ≤ Pet` exists -/

/-- Exact 6-cycle in `Pet` avoiding the closed neighborhood `N[v]` of each vertex `v ∈ Fin 10`. -/
def petC6 (v : Fin 10) : Fin 6 → Fin 10 :=
  match v.val with
  | 0 => finMap [2, 3, 8, 6, 9, 7] rfl
  | 1 => finMap [3, 4, 9, 7, 5, 8] rfl
  | 2 => finMap [0, 4, 9, 6, 8, 5] rfl
  | 3 => finMap [0, 1, 6, 9, 7, 5] rfl
  | 4 => finMap [1, 2, 7, 5, 8, 6] rfl
  | 5 => finMap [1, 2, 3, 4, 9, 6] rfl
  | 6 => finMap [0, 4, 3, 2, 7, 5] rfl
  | 7 => finMap [0, 1, 6, 8, 3, 4] rfl
  | 8 => finMap [0, 1, 2, 7, 9, 4] rfl
  | _ => finMap [0, 1, 2, 3, 8, 5] rfl

private theorem petC6_spec : ∀ v : Fin 10,
    (∀ i : Fin 6, petC6 v i ≠ v) ∧
    (∀ i : Fin 6, Pet.adj v (petC6 v i) = false) ∧
    (∀ i j : Fin 6, i ≠ j → petC6 v i ≠ petC6 v j) ∧
    (∀ i : Fin 6, Pet.adj (petC6 v i) (petC6 v ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩) = true) := by
  decide

private def petDom3Check : Bool :=
  (List.finRange 10).all fun t0 =>
    (List.finRange 10).all fun t1 =>
      (List.finRange 10).all fun t2 =>
        if t0.val < t1.val && t1.val < t2.val then
          if (petMask t0 ||| petMask t1 ||| petMask t2 |||
              (1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val)) == 1023 then
            (List.finRange 10).any fun v =>
              petMask v == ((1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val))
          else true
        else true

private theorem petDom3Check_true : petDom3Check = true := by decide

private theorem Pet_dom3_mask_is_nbhd :
    ∀ t0 t1 t2 : Fin 10, t0.val < t1.val → t1.val < t2.val →
      ((petMask t0 ||| petMask t1 ||| petMask t2 |||
        (1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val)) == 1023) = true →
      (List.finRange 10).any (fun v =>
        petMask v == ((1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val))) = true := by
  intro t0 t1 t2 h01 h12 hmask
  have h1 := List.all_eq_true.mp petDom3Check_true t0 (List.mem_finRange t0)
  have h2 := List.all_eq_true.mp h1 t1 (List.mem_finRange t1)
  have h3 := List.all_eq_true.mp h2 t2 (List.mem_finRange t2)
  have hlt : (t0.val < t1.val && t1.val < t2.val) = true := by simp [h01, h12]
  rw [hlt] at h3
  simp only [↓reduceIte, hmask] at h3
  exact h3

/-- Every 3-element set `{t0, t1, t2}` (`t0 < t1 < t2`) that dominates `Fin 10 \ {t0, t1, t2}`
in `Pet` is an open neighborhood `N(v)` of some vertex `v ∈ Fin 10`. -/
private def isDom3 (t0 t1 t2 : Fin 10) : Bool :=
  (List.finRange 10).all fun w =>
    if w == t0 || w == t1 || w == t2 then true
    else Pet.adj w t0 || Pet.adj w t1 || Pet.adj w t2

private def isOpenNbhd (v t0 t1 t2 : Fin 10) : Bool :=
  (List.finRange 10).all fun w =>
    Pet.adj v w == (w == t0 || w == t1 || w == t2)

private theorem testBit_shiftLeft_one : ∀ a w : Fin 10,
    Nat.testBit (1 <<< a.val) w.val = (w == a) := by
  decide

private theorem testBit_triple_iff (t0 t1 t2 w : Fin 10) :
    Nat.testBit ((1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val)) w.val =
      (w == t0 || w == t1 || w == t2) := by
  simp only [Nat.testBit_or, testBit_shiftLeft_one]

private theorem Pet_dom3_is_open_nbhd :
    ∀ t0 t1 t2 : Fin 10, t0.val < t1.val → t1.val < t2.val →
      isDom3 t0 t1 t2 = true →
      (List.finRange 10).any (fun v => isOpenNbhd v t0 t1 t2) = true := by
  intro t0 t1 t2 h01 h12 hdom
  have hmask : ((petMask t0 ||| petMask t1 ||| petMask t2 |||
      (1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val)) == 1023) = true := by
    apply beq_iff_eq.mpr
    apply Nat.eq_of_testBit_eq
    intro i
    by_cases hi : i < 10
    · let w : Fin 10 := ⟨i, hi⟩
      have hw := List.all_eq_true.mp hdom w (List.mem_finRange w)
      have h1023 : Nat.testBit 1023 w.val = true := by
        have : ∀ k : Fin 10, Nat.testBit 1023 k.val = true := by decide
        exact this w
      change Nat.testBit (petMask t0 ||| petMask t1 ||| petMask t2 |||
          (1 <<< t0.val) ||| (1 <<< t1.val) ||| (1 <<< t2.val)) w.val = Nat.testBit 1023 w.val
      rw [h1023]
      simp only [Nat.testBit_or, testBit_shiftLeft_one]
      rw [← petMask_spec t0 w, ← petMask_spec t1 w, ← petMask_spec t2 w]
      rw [Pet.symm t0 w, Pet.symm t1 w, Pet.symm t2 w]
      by_cases h : w == t0 || w == t1 || w == t2
      · simp only [Bool.or_eq_true] at h
        rcases h with (h | h) | h <;> simp [h]
      · rw [if_neg h] at hw
        simp only [Bool.or_eq_true] at hw
        rcases hw with (hw | hw) | hw <;> simp [hw]
    · have hm_lt : ∀ v : Fin 10, petMask v < 2 ^ 10 := by decide
      have hb_lt : ∀ v : Fin 10, (1 <<< v.val) < 2 ^ 10 := by decide
      have hzero : ∀ x : Nat, x < 2 ^ 10 → Nat.testBit x i = false := by
        intro x hx
        exact Nat.testBit_lt_two_pow
          (Nat.lt_of_lt_of_le hx (Nat.pow_le_pow_right (by omega) (by omega)))
      have h1023 : Nat.testBit 1023 i = false := hzero 1023 (by decide)
      rw [h1023]
      simp only [Nat.testBit_or]
      simp [hzero _ (hm_lt t0), hzero _ (hm_lt t1), hzero _ (hm_lt t2),
            hzero _ (hb_lt t0), hzero _ (hb_lt t1), hzero _ (hb_lt t2)]
  rcases List.any_eq_true.mp (Pet_dom3_mask_is_nbhd t0 t1 t2 h01 h12 hmask) with ⟨v, _, hv⟩
  refine List.any_eq_true.mpr ⟨v, List.mem_finRange v, ?_⟩
  rw [isOpenNbhd, List.all_eq_true]
  intro w _
  have hveq := beq_iff_eq.mp hv
  rw [petMask_spec v w, hveq, testBit_triple_iff]
  simp

/-- Every vertex of `Pet` has exactly 3 neighbors; if all 3 lie in `range(f)`, we get
3 distinct neighbors of `u` in `C_7` — impossible! -/
private theorem C7_deg_le_two (u a b c : Fin 7)
    (ha : C7.adj u a = true) (hb : C7.adj u b = true) (hc : C7.adj u c = true) :
    a = b ∨ b = c ∨ a = c := by
  simp only [C7, cycleGraph, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne, beq_iff_eq] at ha hb hc
  have hu := u.isLt; have ha' := a.isLt; have hb' := b.isLt; have hc' := c.isLt
  rcases ha.2 with h1 | h1 <;> rcases hb.2 with h2 | h2 <;> rcases hc.2 with h3 | h3
  · left; exact Fin.ext (by omega)
  · left; exact Fin.ext (by omega)
  · right; right; exact Fin.ext (by omega)
  · right; left; exact Fin.ext (by omega)
  · right; left; exact Fin.ext (by omega)
  · right; right; exact Fin.ext (by omega)
  · left; exact Fin.ext (by omega)
  · left; exact Fin.ext (by omega)

private def petNbhd (w : Fin 10) : Fin 10 × Fin 10 × Fin 10 :=
  match w.val with
  | 0 => (1, 4, 5)
  | 1 => (0, 2, 6)
  | 2 => (1, 3, 7)
  | 3 => (2, 4, 8)
  | 4 => (0, 3, 9)
  | 5 => (0, 7, 8)
  | 6 => (1, 8, 9)
  | 7 => (2, 5, 9)
  | 8 => (3, 5, 6)
  | _ => (4, 6, 7)

private theorem Pet_has_3_neighbors_distinct : ∀ w : Fin 10,
    let (n1, n2, n3) := petNbhd w
    n1 ≠ n2 ∧ n2 ≠ n3 ∧ n1 ≠ n3 ∧
    Pet.adj w n1 = true ∧ Pet.adj w n2 = true ∧ Pet.adj w n3 = true := by
  decide

/-- Pure-`omega` proof that `C_7` contains NO simple 6-cycle. -/
private theorem C7_no_simple_6cycle (g : Fin 6 → Fin 7)
    (hinj : ∀ i j : Fin 6, i ≠ j → g i ≠ g j)
    (hadj : ∀ i : Fin 6, C7.adj (g i) (g ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩) = true) :
    False := by
  let s : Fin 6 → Int := fun i =>
    cycleStepSign 7 (g i) (g ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩)
  have hs_spec : ∀ i : Fin 6,
      (s i = 1 ∨ s i = -1) ∧
      (7 : Int) ∣ (((g i).val : Int) + s i - ((g ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩).val : Int)) :=
    fun i => cycleStepSign_spec (by omega) _ _ (hadj i)
  -- Consecutive steps cannot cancel because `g i ≠ g (i + 2 mod 6)`.
  have hs_eq : ∀ i : Fin 6, s i = s ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩ := by
    intro i
    let i1 : Fin 6 := ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩
    let i2 : Fin 6 := ⟨(i1.val + 1) % 6, Nat.mod_lt _ (by omega)⟩
    have h0 := (hs_spec i)
    have h1 := (hs_spec i1)
    have hne : (g i).val ≠ (g i2).val := by
      intro heq
      apply hinj i i2
      · intro hi
        have hval : i.val = ((i.val + 1) % 6 + 1) % 6 := congrArg Fin.val hi
        have := i.isLt
        omega
      · exact Fin.ext heq
    have hgi := (g i).isLt
    have hgi2 := (g i2).isLt
    have h0d : (7 : Int) ∣ (((g i).val : Int) + s i - ((g i1).val : Int)) := h0.2
    have h1d : (7 : Int) ∣ (((g i1).val : Int) + s i1 - ((g i2).val : Int)) := h1.2
    rcases h0d with ⟨q0, hq0⟩
    rcases h1d with ⟨q1, hq1⟩
    rcases h0.1 with h0v | h0v <;> rcases h1.1 with h1v | h1v
    · exact h0v.trans h1v.symm
    · exfalso; rw [h0v] at hq0; rw [h1v] at hq1; omega
    · exfalso; rw [h0v] at hq0; rw [h1v] at hq1; omega
    · exact h0v.trans h1v.symm
  have e01 := hs_eq ⟨0, by omega⟩
  have e12 := hs_eq ⟨1, by omega⟩
  have e23 := hs_eq ⟨2, by omega⟩
  have e34 := hs_eq ⟨3, by omega⟩
  have e45 := hs_eq ⟨4, by omega⟩
  have d0 : (7 : Int) ∣ (((g ⟨0, by omega⟩).val : Int) + s ⟨0, by omega⟩ - ((g ⟨1, by omega⟩).val : Int)) := (hs_spec ⟨0, by omega⟩).2
  have d1 : (7 : Int) ∣ (((g ⟨1, by omega⟩).val : Int) + s ⟨1, by omega⟩ - ((g ⟨2, by omega⟩).val : Int)) := (hs_spec ⟨1, by omega⟩).2
  have d2 : (7 : Int) ∣ (((g ⟨2, by omega⟩).val : Int) + s ⟨2, by omega⟩ - ((g ⟨3, by omega⟩).val : Int)) := (hs_spec ⟨2, by omega⟩).2
  have d3 : (7 : Int) ∣ (((g ⟨3, by omega⟩).val : Int) + s ⟨3, by omega⟩ - ((g ⟨4, by omega⟩).val : Int)) := (hs_spec ⟨3, by omega⟩).2
  have d4 : (7 : Int) ∣ (((g ⟨4, by omega⟩).val : Int) + s ⟨4, by omega⟩ - ((g ⟨5, by omega⟩).val : Int)) := (hs_spec ⟨4, by omega⟩).2
  have d5 : (7 : Int) ∣ (((g ⟨5, by omega⟩).val : Int) + s ⟨5, by omega⟩ - ((g ⟨(5 + 1) % 6, by omega⟩).val : Int)) := (hs_spec ⟨5, by omega⟩).2
  have h0s := (hs_spec ⟨0, by omega⟩).1
  change s ⟨0, by omega⟩ = s ⟨1, by omega⟩ at e01
  change s ⟨1, by omega⟩ = s ⟨2, by omega⟩ at e12
  change s ⟨2, by omega⟩ = s ⟨3, by omega⟩ at e23
  change s ⟨3, by omega⟩ = s ⟨4, by omega⟩ at e34
  change s ⟨4, by omega⟩ = s ⟨5, by omega⟩ at e45
  rcases d0 with ⟨q0, hq0⟩
  rcases d1 with ⟨q1, hq1⟩
  rcases d2 with ⟨q2, hq2⟩
  rcases d3 with ⟨q3, hq3⟩
  rcases d4 with ⟨q4, hq4⟩
  rcases d5 with ⟨q5, hq5⟩
  have h50 : (g ⟨(5 + 1) % 6, by omega⟩).val = (g ⟨0, by omega⟩).val := rfl
  rcases h0s with hpos | hneg <;>
    (try rw [← e45, ← e34, ← e23, ← e12, ← e01] at hq5) <;>
    (try rw [← e34, ← e23, ← e12, ← e01] at hq4) <;>
    (try rw [← e23, ← e12, ← e01] at hq3) <;>
    (try rw [← e12, ← e01] at hq2) <;>
    (try rw [← e01] at hq1) <;>
    omega

/-- Pure-kernel theorem: **NO injective co-homomorphism `C_7 ≤ Pet` exists.**
(Hence every co-homomorphism `C_7 ≤ Pet` collapses at least one edge of `C_7`!) -/
theorem not_exists_injective_C7_coHom_Pet :
    ¬ ∃ f : Fin 7 → Fin 10, (∀ u v : Fin 7, f u = f v → u = v) ∧ IsCoHom C7 Pet f := by
  rintro ⟨f, hinj, hco⟩
  -- Contrapositive of co-homomorphism on distinct vertices: Pet-edges pull back to C_7-edges.
  have edge_pullback : ∀ u v : Fin 7, Pet.adj (f u) (f v) = true → C7.adj u v = true := by
    intro u v hpet
    have hne : u ≠ v := by
      intro heq; subst heq; rw [Pet.irrefl] at hpet; cases hpet
    cases hc : C7.adj u v
    · exfalso
      have hna := (hco u v ⟨hne, hc⟩).2
      rw [hpet] at hna; cases hna
    · rfl
  let inRange : Fin 10 → Bool := fun w => (List.finRange 7).any (fun u => f u == w)
  have mem_range_iff : ∀ w : Fin 10, inRange w = true ↔ ∃ u : Fin 7, f u = w := by
    intro w
    simp only [inRange, List.any_eq_true, beq_iff_eq]
    constructor
    · rintro ⟨u, _, hu⟩; exact ⟨u, hu⟩
    · rintro ⟨u, hu⟩; exact ⟨u, List.mem_finRange u, hu⟩
  -- Count vertices inside and outside `range(f)`.
  let img := (List.finRange 7).map f
  let missing := (List.finRange 10).filter (fun w => !inRange w)
  have hfr7_nd : (List.finRange 7).Nodup := by decide
  have hfr10_nd : (List.finRange 10).Nodup := by decide
  have img_nodup : img.Nodup := by
    refine List.Pairwise.map f ?_ hfr7_nd
    intro a b hab heq
    exact hab (hinj a b heq)
  have img_len : img.length = 7 := by simp [img]
  have filter_in_eq : ((List.finRange 10).filter inRange).length = 7 := by
    have hsub1 : ∀ w, w ∈ (List.finRange 10).filter inRange → w ∈ img := by
      intro w hw
      rcases (mem_range_iff w).mp (List.mem_filter.mp hw).2 with ⟨u, rfl⟩
      exact List.mem_map.mpr ⟨u, List.mem_finRange u, rfl⟩
    have hsub2 : ∀ w, w ∈ img → w ∈ (List.finRange 10).filter inRange := by
      intro w hw
      rcases List.mem_map.mp hw with ⟨u, _, rfl⟩
      exact List.mem_filter.mpr ⟨List.mem_finRange _, (mem_range_iff _).mpr ⟨u, rfl⟩⟩
    have nd1 : ((List.finRange 10).filter inRange).Nodup :=
      List.Pairwise.filter _ hfr10_nd
    have hle1 := nodup_length_le_of_subset ((List.finRange 10).filter inRange) img nd1 hsub1
    have hle2 := nodup_length_le_of_subset img ((List.finRange 10).filter inRange) img_nodup hsub2
    omega
  have missing_len : missing.length = 3 := by
    have hpart : ∀ (xs : List (Fin 10)),
        (xs.filter inRange).length + (xs.filter (fun w => !inRange w)).length = xs.length := by
      intro xs
      induction xs with
      | nil => rfl
      | cons x rest ih =>
        cases h : inRange x <;> simp [h] <;> omega
    have htot := hpart (List.finRange 10)
    simp only [List.length_finRange] at htot
    change ((List.finRange 10).filter (fun w => !inRange w)).length = 3
    omega
  -- `missing` is strictly sorted (since `List.finRange 10` is strictly sorted).
  have missing_sorted : missing.Pairwise (fun a b => a.val < b.val) := by
    apply List.Pairwise.filter
    have hfr : (List.finRange 10).Pairwise (fun a b => a.val < b.val) := by decide
    exact hfr
  have not_in_range_of_mem : ∀ w ∈ missing, inRange w = false := by
    intro w hw
    have := (List.mem_filter.mp hw).2
    simpa using this
  have in_range_of_ne : ∀ w t0 t1 t2 : Fin 10,
      missing = [t0, t1, t2] → w ≠ t0 → w ≠ t1 → w ≠ t2 → inRange w = true := by
    intro w t0 t1 t2 hm h0 h1 h2
    cases hir : inRange w
    · exfalso
      have hmem : w ∈ missing := List.mem_filter.mpr ⟨List.mem_finRange w, by simp [hir]⟩
      rw [hm] at hmem
      simp only [List.mem_cons, List.not_mem_nil, or_false] at hmem
      rcases hmem with rfl | rfl | rfl <;> contradiction
    · rfl
  match hm : missing with
  | [] => simp [hm] at missing_len
  | [_] => simp [hm] at missing_len
  | [_, _] => simp [hm] at missing_len
  | [t0, t1, t2] =>
    rw [hm] at missing_sorted
    have hlt01 : t0.val < t1.val := (List.pairwise_cons.mp missing_sorted).1 t1 (by simp)
    have hlt12 : t1.val < t2.val := (List.pairwise_cons.mp (List.pairwise_cons.mp missing_sorted).2).1 t2 (by simp)
    -- Every `w ∈ range(f)` must have a neighbor in `{t0, t1, t2}` (else `w` has 3 neighbors in `range(f)`).
    have hdom : isDom3 t0 t1 t2 = true := by
      rw [isDom3, List.all_eq_true]
      intro w _
      by_cases hw : w == t0 || w == t1 || w == t2
      · simp [hw]
      · rw [if_neg hw]
        have hne0 : w ≠ t0 := by intro h; subst h; simp at hw
        have hne1 : w ≠ t1 := by intro h; subst h; simp at hw
        have hne2 : w ≠ t2 := by intro h; subst h; simp at hw
        rcases (mem_range_iff w).mp (in_range_of_ne w t0 t1 t2 hm hne0 hne1 hne2) with ⟨u, hu⟩
        let n1 := (petNbhd w).1
        let n2 := (petNbhd w).2.1
        let n3 := (petNbhd w).2.2
        have ⟨h12, h23, h13, a1, a2, a3⟩ := Pet_has_3_neighbors_distinct w
        cases hnone : (Pet.adj w t0 || Pet.adj w t1 || Pet.adj w t2)
        · exfalso
          simp only [Bool.or_eq_false_iff] at hnone
          have ht0 : Pet.adj w t0 = false := hnone.1.1
          have ht1 : Pet.adj w t1 = false := hnone.1.2
          have ht2 : Pet.adj w t2 = false := hnone.2
          have hn1 : inRange n1 = true := by
            apply in_range_of_ne n1 t0 t1 t2 hm
            · intro h; rw [← h] at ht0; change Pet.adj w n1 = true at a1; rw [a1] at ht0; cases ht0
            · intro h; rw [← h] at ht1; change Pet.adj w n1 = true at a1; rw [a1] at ht1; cases ht1
            · intro h; rw [← h] at ht2; change Pet.adj w n1 = true at a1; rw [a1] at ht2; cases ht2
          have hn2 : inRange n2 = true := by
            apply in_range_of_ne n2 t0 t1 t2 hm
            · intro h; rw [← h] at ht0; change Pet.adj w n2 = true at a2; rw [a2] at ht0; cases ht0
            · intro h; rw [← h] at ht1; change Pet.adj w n2 = true at a2; rw [a2] at ht1; cases ht1
            · intro h; rw [← h] at ht2; change Pet.adj w n2 = true at a2; rw [a2] at ht2; cases ht2
          have hn3 : inRange n3 = true := by
            apply in_range_of_ne n3 t0 t1 t2 hm
            · intro h; rw [← h] at ht0; change Pet.adj w n3 = true at a3; rw [a3] at ht0; cases ht0
            · intro h; rw [← h] at ht1; change Pet.adj w n3 = true at a3; rw [a3] at ht1; cases ht1
            · intro h; rw [← h] at ht2; change Pet.adj w n3 = true at a3; rw [a3] at ht2; cases ht2
          rcases (mem_range_iff n1).mp hn1 with ⟨v1, hv1⟩
          rcases (mem_range_iff n2).mp hn2 with ⟨v2, hv2⟩
          rcases (mem_range_iff n3).mp hn3 with ⟨v3, hv3⟩
          have c1 := edge_pullback u v1 (by rw [hu, hv1]; exact a1)
          have c2 := edge_pullback u v2 (by rw [hu, hv2]; exact a2)
          have c3 := edge_pullback u v3 (by rw [hu, hv3]; exact a3)
          rcases C7_deg_le_two u v1 v2 v3 c1 c2 c3 with heq | heq | heq
          · have hfeq := congrArg f heq; rw [hv1, hv2] at hfeq; exact h12 hfeq
          · have hfeq := congrArg f heq; rw [hv2, hv3] at hfeq; exact h23 hfeq
          · have hfeq := congrArg f heq; rw [hv1, hv3] at hfeq; exact h13 hfeq
        · rfl
    -- Therefore `{t0, t1, t2} = N(v)` for some `v ∈ Fin 10`.
    have hexv := List.any_eq_true.mp (Pet_dom3_is_open_nbhd t0 t1 t2 hlt01 hlt12 hdom)
    rcases hexv with ⟨v, _, hv⟩
    have hv_adj : ∀ w : Fin 10, Pet.adj v w = true ↔ (w = t0 ∨ w = t1 ∨ w = t2) := by
      intro w
      have hw := beq_iff_eq.mp (List.all_eq_true.mp hv w (List.mem_finRange w))
      rw [hw]
      simp [Bool.or_eq_true, beq_iff_eq, or_assoc]
    -- The 6-cycle `petC6 v` avoids `N[v]`, so all 6 vertices lie in `range(f)`.
    rcases petC6_spec v with ⟨_, hno_adj, hc6_inj, hc6_adj⟩
    have hc6_in : ∀ i : Fin 6, ∃ u : Fin 7, f u = petC6 v i := by
      intro i
      apply (mem_range_iff (petC6 v i)).mp
      apply in_range_of_ne (petC6 v i) t0 t1 t2 hm
      · intro h; have := (hv_adj (petC6 v i)).mpr (Or.inl h); rw [hno_adj i] at this; cases this
      · intro h; have := (hv_adj (petC6 v i)).mpr (Or.inr (Or.inl h)); rw [hno_adj i] at this; cases this
      · intro h; have := (hv_adj (petC6 v i)).mpr (Or.inr (Or.inr h)); rw [hno_adj i] at this; cases this
    -- Extract the preimages constructively via `List.find?` (zero `Classical.choice`!).
    let pre : Fin 6 → Fin 7 := fun i =>
      match (List.finRange 7).find? (fun u => f u == petC6 v i) with
      | some u => u
      | none => ⟨0, by omega⟩
    have pre_spec : ∀ i : Fin 6, f (pre i) = petC6 v i := by
      intro i
      rcases hc6_in i with ⟨u0, hu0⟩
      cases hfind : (List.finRange 7).find? (fun u => f u == petC6 v i) with
      | some u =>
        simp only [pre, hfind]
        exact beq_iff_eq.mp (List.find?_some (p := fun u => f u == petC6 v i) hfind)
      | none =>
        exfalso
        have hnone := List.find?_eq_none.mp hfind u0 (List.mem_finRange u0)
        simp [hu0] at hnone
    have pre_inj : ∀ i j : Fin 6, i ≠ j → pre i ≠ pre j := by
      intro i j hij heq
      apply hc6_inj i j hij
      rw [← pre_spec i, ← pre_spec j, heq]
    have pre_adj : ∀ i : Fin 6, C7.adj (pre i) (pre ⟨(i.val + 1) % 6, Nat.mod_lt _ (by omega)⟩) = true := by
      intro i
      apply edge_pullback
      rw [pre_spec, pre_spec]
      exact hc6_adj i
    exact C7_no_simple_6cycle pre pre_inj pre_adj
  | _ :: _ :: _ :: _ :: _ =>
    rw [hm] at missing_len
    simp only [List.length_cons] at missing_len
    omega

/-! ### Remaining Gate v8 Co-Homomorphisms (`P_3, C_4, P_6`) -/

theorem P3_le_Kbar2 : CoHomLE P3 (Kbar 2) :=
  ⟨finMap [0, 0, 1] rfl, isCoHom_of_checkCoHom P3 (Kbar 2) (finMap [0, 0, 1] rfl) (by decide)⟩

theorem C4_le_Kbar2 : CoHomLE C4 (Kbar 2) :=
  ⟨finMap [0, 0, 1, 1] rfl, isCoHom_of_checkCoHom C4 (Kbar 2) (finMap [0, 0, 1, 1] rfl) (by decide)⟩

theorem P6_le_Kbar3 : CoHomLE P6 (Kbar 3) :=
  ⟨finMap [0, 0, 1, 1, 2, 2] rfl, isCoHom_of_checkCoHom P6 (Kbar 3) (finMap [0, 0, 1, 1, 2, 2] rfl) (by decide)⟩

theorem Kbar3_le_P6 : CoHomLE (Kbar 3) P6 :=
  ⟨finMap [0, 2, 4] rfl, isCoHom_of_checkCoHom (Kbar 3) P6 (finMap [0, 2, 4] rfl) (by decide)⟩

theorem P6_le_C7 : CoHomLE P6 C7 :=
  ⟨finMap [0, 0, 2, 2, 4, 4] rfl, isCoHom_of_checkCoHom P6 C7 (finMap [0, 0, 2, 2, 4, 4] rfl) (by decide)⟩

theorem Kbar2_le_P3 : CoHomLE (Kbar 2) P3 :=
  ⟨finMap [0, 2] rfl, isCoHom_of_checkCoHom (Kbar 2) P3 (finMap [0, 2] rfl) (by decide)⟩

theorem Kbar2_le_C4 : CoHomLE (Kbar 2) C4 :=
  ⟨finMap [0, 2] rfl, isCoHom_of_checkCoHom (Kbar 2) C4 (finMap [0, 2] rfl) (by decide)⟩

/-! ## §7. Exact Complement Dualities (`C_9 * Cbar_9 ≥ 9`, `Pet * Petbar ≥ 10`) -/

/-- General diagonal independent set: for every `G : SimpleGraph n`, `v ↦ (v, v)`
is an explicit co-homomorphism `Kbar_n ≤ G ⊠ Gᶜ`. -/
theorem diag_isCoHom_self_prod_compl {n : Nat} (G : SimpleGraph n) :
    IsCoHom (Kbar n) (G ⊠ compl G) (fun v => prodEncode v v) := by
  intro u v ⟨hne, _⟩
  refine ⟨fun heq => hne (prodEncode_inj heq).1, ?_⟩
  cases h : (G ⊠ compl G).adj (prodEncode u u) (prodEncode v v)
  · rfl
  · exfalso
    rw [strongProd_adj_encode] at h
    rcases h with ⟨_, hg, hgc⟩
    have hga : G.adj u v = true := hg.resolve_left hne
    have hca : (compl G).adj u v = true := hgc.resolve_left hne
    rw [compl_adj_iff] at hca
    rw [hga] at hca
    cases hca.2

theorem Kbar_le_self_prod_compl {n : Nat} (G : SimpleGraph n) :
    CoHomLE (Kbar n) (G ⊠ compl G) :=
  ⟨fun v => prodEncode v v, diag_isCoHom_self_prod_compl G⟩

theorem Kbar_le_compl_prod_self {n : Nat} (G : SimpleGraph n) :
    CoHomLE (Kbar n) (compl G ⊠ G) :=
  coHomLE_trans (Kbar_le_self_prod_compl G)
    (coHomLE_of_graphIso (strongProd_comm_iso G (compl G)))

theorem Kbar9_le_C9_prod_C9bar : CoHomLE (Kbar 9) (C9 ⊠ C9bar) :=
  Kbar_le_self_prod_compl C9

theorem Kbar10_le_Pet_prod_Petbar : CoHomLE (Kbar 10) (Pet ⊠ Petbar) :=
  Kbar_le_self_prod_compl Pet

theorem Kbar7_le_C7_prod_C7bar : CoHomLE (Kbar 7) (C7 ⊠ C7bar) :=
  Kbar_le_self_prod_compl C7

theorem Kbar5_le_C5_prod_C5bar : CoHomLE (Kbar 5) (C5 ⊠ C5bar) :=
  Kbar_le_self_prod_compl C5

/-! ## §8. Abstract Ordered-Monoid Spectral Functional Theorems (Gate v8 Backing) -/

/-- Minimal axioms for a Gate v8 spectral/Shannon-type graph functional over any
ordered commutative monoid `R` (e.g., `ℝ` with standard order and multiplication). -/
structure SpectralFunctional where
  R : Type
  le : R → R → Prop
  mul : R → R → R
  ofNat : Nat → R
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  phi : ∀ {n : Nat}, SimpleGraph n → R
  valid_Kbar : ∀ n : Nat, le (ofNat n) (phi (Kbar n))
  mono_cohom : ∀ {m n : Nat} {G : SimpleGraph m} {H : SimpleGraph n},
    CoHomLE G H → le (phi G) (phi H)
  submult : ∀ {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n),
    le (phi (G ⊠ H)) (mul (phi G) (phi H))

theorem spectral_complement_duality (F : SpectralFunctional) {n : Nat} (G : SimpleGraph n) :
    F.le (F.ofNat n) (F.mul (F.phi G) (F.phi (compl G))) :=
  F.le_trans (F.valid_Kbar n)
    (F.le_trans (F.mono_cohom (Kbar_le_self_prod_compl G)) (F.submult G (compl G)))

theorem spectral_C9_mul_C9bar_ge_9 (F : SpectralFunctional) :
    F.le (F.ofNat 9) (F.mul (F.phi C9) (F.phi C9bar)) :=
  spectral_complement_duality F C9

theorem spectral_Pet_mul_Petbar_ge_10 (F : SpectralFunctional) :
    F.le (F.ofNat 10) (F.mul (F.phi Pet) (F.phi Petbar)) :=
  spectral_complement_duality F Pet

theorem spectral_C7_mul_C7bar_ge_7 (F : SpectralFunctional) :
    F.le (F.ofNat 7) (F.mul (F.phi C7) (F.phi C7bar)) :=
  spectral_complement_duality F C7

theorem spectral_C5_mul_C5bar_ge_5 (F : SpectralFunctional) :
    F.le (F.ofNat 5) (F.mul (F.phi C5) (F.phi C5bar)) :=
  spectral_complement_duality F C5

theorem spectral_C9_sq_le_sq (F : SpectralFunctional) :
    F.le (F.phi (C9 ⊠ C9)) (F.mul (F.phi C9) (F.phi C9)) :=
  F.submult C9 C9

/-- Complete Gate v8 monotonicity, lower-bound, and complement-duality bundle
derived purely from the kernel-verified co-homomorphisms in this module. -/
theorem spectral_gate_v8_suite (F : SpectralFunctional) :
    -- Lower bounds
    F.le (F.ofNat 1) (F.phi K2) ∧
    F.le (F.ofNat 2) (F.phi C9bar) ∧
    F.le (F.ofNat 2) (F.phi Petbar) ∧
    F.le (F.ofNat 3) (F.phi C7) ∧
    F.le (F.ofNat 4) (F.phi C9) ∧
    F.le (F.ofNat 4) (F.phi Pet) ∧
    -- Gate v8 monotonicities
    F.le (F.phi K2) (F.phi C9bar) ∧
    F.le (F.phi C9bar) (F.phi C7bar) ∧
    F.le (F.phi C7bar) (F.phi C5) ∧
    F.le (F.phi C5) (F.phi C7) ∧
    F.le (F.phi C7) (F.phi C9) ∧
    F.le (F.phi C7) (F.phi Pet) ∧
    F.le (F.phi P3) (F.phi (Kbar 2)) ∧
    F.le (F.phi C4) (F.phi (Kbar 2)) ∧
    F.le (F.phi P6) (F.phi (Kbar 3)) ∧
    F.le (F.phi P6) (F.phi C7) ∧
    -- Submultiplicativity & complement dualities
    F.le (F.phi (C9 ⊠ C9)) (F.mul (F.phi C9) (F.phi C9)) ∧
    F.le (F.ofNat 7) (F.mul (F.phi C7) (F.phi C7bar)) ∧
    F.le (F.ofNat 9) (F.mul (F.phi C9) (F.phi C9bar)) ∧
    F.le (F.ofNat 10) (F.mul (F.phi Pet) (F.phi Petbar)) :=
  ⟨F.le_trans (F.valid_Kbar 1) (F.mono_cohom Kbar1_le_K2),
   F.le_trans (F.valid_Kbar 2) (F.mono_cohom Kbar2_le_C9bar),
   F.le_trans (F.valid_Kbar 2) (F.mono_cohom ⟨finMap [0, 1] rfl, Kbar2_isCoHom_Petbar⟩),
   F.le_trans (F.valid_Kbar 3) (F.mono_cohom (coHomLE_trans Kbar3_le_P6 P6_le_C7)),
   F.le_trans (F.valid_Kbar 4) (F.mono_cohom Kbar4_le_C9),
   F.le_trans (F.valid_Kbar 4) (F.mono_cohom Kbar4_le_Pet),
   F.mono_cohom K2_le_C9bar,
   F.mono_cohom C9bar_le_C7bar,
   F.mono_cohom C7bar_le_C5,
   F.mono_cohom C5_le_C7,
   F.mono_cohom C7_le_C9,
   F.mono_cohom C7_le_Pet,
   F.mono_cohom P3_le_Kbar2,
   F.mono_cohom C4_le_Kbar2,
   F.mono_cohom P6_le_Kbar3,
   F.mono_cohom P6_le_C7,
   spectral_C9_sq_le_sq F,
   spectral_C7_mul_C7bar_ge_7 F,
   spectral_C9_mul_C9bar_ge_9 F,
   spectral_Pet_mul_Petbar_ge_10 F⟩

end Cbar9CoHom

#print axioms Cbar9CoHom.K2_isCoHom_all
#print axioms Cbar9CoHom.K2_le_C9bar
#print axioms Cbar9CoHom.K2_edge_embed_C9bar_02
#print axioms Cbar9CoHom.K2_equiv_K1
#print axioms Cbar9CoHom.Kbar2_le_C9bar
#print axioms Cbar9CoHom.not_C9bar_le_K2
#print axioms Cbar9CoHom.C9bar_le_C7bar
#print axioms Cbar9CoHom.C9_isGraphHom_C7
#print axioms Cbar9CoHom.cycleCompl_le_step
#print axioms Cbar9CoHom.C7bar_le_C5
#print axioms Cbar9CoHom.C5bar_iso_C5
#print axioms Cbar9CoHom.odd_cycle_no_hom_lt
#print axioms Cbar9CoHom.not_C7bar_le_C9bar
#print axioms Cbar9CoHom.not_C5bar_le_C7bar
#print axioms Cbar9CoHom.C7_le_C9
#print axioms Cbar9CoHom.cycle_le_step
#print axioms Cbar9CoHom.C7_le_C13
#print axioms Cbar9CoHom.Kbar4_le_C9
#print axioms Cbar9CoHom.not_Kbar4_le_C7
#print axioms Cbar9CoHom.not_C9_le_C7
#print axioms Cbar9CoHom.not_C7_le_Kbar3
#print axioms Cbar9CoHom.C7_le_Kbar4
#print axioms Cbar9CoHom.Kbar4_le_Pet
#print axioms Cbar9CoHom.C7_le_Pet
#print axioms Cbar9CoHom.C7_isCoHom_Pet_5img
#print axioms Cbar9CoHom.Kbar2_le_Petbar
#print axioms Cbar9CoHom.not_Pet_le_C7
#print axioms Cbar9CoHom.Pet_triangle_free
#print axioms Cbar9CoHom.not_exists_injective_C7_coHom_Pet
#print axioms Cbar9CoHom.Kbar_le_self_prod_compl
#print axioms Cbar9CoHom.Kbar_le_compl_prod_self
#print axioms Cbar9CoHom.Kbar9_le_C9_prod_C9bar
#print axioms Cbar9CoHom.Kbar10_le_Pet_prod_Petbar
#print axioms Cbar9CoHom.Kbar7_le_C7_prod_C7bar
#print axioms Cbar9CoHom.Kbar5_le_C5_prod_C5bar
#print axioms Cbar9CoHom.spectral_complement_duality
#print axioms Cbar9CoHom.spectral_C9_mul_C9bar_ge_9
#print axioms Cbar9CoHom.spectral_Pet_mul_Petbar_ge_10
#print axioms Cbar9CoHom.spectral_C7_mul_C7bar_ge_7
#print axioms Cbar9CoHom.spectral_C5_mul_C5bar_ge_5
#print axioms Cbar9CoHom.spectral_C9_sq_le_sq
#print axioms Cbar9CoHom.spectral_gate_v8_suite
