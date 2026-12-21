/-!
# DualSubspaceMul3 — Exact `×3 mod 7` Isomorphism for `B_0`-Avoiding Subspaces (`exp119`)

Standalone pure Lean 4.32.2 (`Init` only, zero external imports, zero `sorry`,
zero `native_decide`) formalization of the `exp119` coordinatewise `×3 mod 7`
bijection on `Fin 7` and its lift to `Z_7^d := Fin d → Fin 7`.

## Main Results

1. **Exact `Fin 7` bijections and forbidden-set maps (Sections 1–2):**
   - `mul3 x = 3 * x` and `mul5 x = 5 * x` are mutual inverses and `Fin 7`-linear
     automorphisms of `Fin 7`.
   - `mul3` bijectively maps `{0, 1, 6}` ↔ `{0, 3, 4}` and `{1, 6}` ↔ `{3, 4}`.
   - `mul2 x = 2 * x` and `mul4 x = 4 * x` are mutual inverses and bijectively
     map `{0, 1, 6}` ↔ `{0, 2, 5}` and `{1, 6}` ↔ `{2, 5}`.
   - The edge set `{2, 3, 4, 5}` of `Cbar_7` is the exact disjoint union
     `{2, 5} ⊔ {3, 4}`. Hence `Cay(Z_7, {3, 4})` is a strict spanning subgraph
     of `Cbar_7`, **not** equal to `Cbar_7` (`2 ∈ {2,3,4,5} \ {3,4}`, and
     `mul3 ({2,3,4,5}) = {1,2,5,6}`).

2. **Coordinatewise lift to `Z_7^d := Fin d → Fin 7` (Sections 3–5):**
   - `mul3Vec` and `mul5Vec` are mutually inverse `Fin 7`-linear automorphisms
     of `Vec d := Fin d → Fin 7`.
   - `mul3Vec` is an exact graph isomorphism
     `C_7^{⊠ d} ≃ Cay(Z_7, {3, 4})^{⊠ d}` for every `d : Nat`.
   - Lifting to sets, additive subgroups, and `Z_7`-linear subspaces yields an
     exact bijection between independent sets of `C_7^{⊠ d}` (sets avoiding
     `{0, 1, 6}^d \ {0}`) and `B_0`-avoiding sets (sets avoiding
     `B_0 = {0, 3, 4}^d \ {0}`, i.e. independent sets of `Cay(Z_7, {3, 4})^{⊠ d}`).
   - Every `Z_7`-linear subspace `H` is invariant under `mul3Vec` and `mul5Vec`,
     so `H` avoids `B_0` ↔ `H` avoids `{0, 1, 6}^d \ {0}` ↔ `H` avoids
     `{0, 2, 5}^d \ {0}`, and `dot (mul3Vec u) (mul5Vec v) = dot u v` preserves
     orthogonal complements `orthoComp H`.
   - Every independent set of `Cbar_7^{⊠ d}` is **automatically** `B_0`-avoiding
     (and maps via `mul5Vec` and `mul4Vec` to independent sets of `C_7^{⊠ d}`).

3. **Exact strictness vs. full `Cbar_7^{⊠ d}` and `exp119` witnesses (Section 6):**
   - The converse (`B_0`-avoiding ⇒ independent in full `Cbar_7^{⊠ d}`) is
     **false** already for subsets at `d = 1` (`S₁ = {0, 1, 2}`) and for
     `Z_7`-linear subspaces at `d = 2` (`H₂ = span((1, 2))`, edge `(0,0) ~ (2,4)`).
   - Exact 1D-subspace censuses proved completely (no missed lines):
     * `d = 1`: `1` line total; `0` avoid `B_0`, `0` avoid `{0,1,6}^1\{0}`, `0` indep in `Cbar_7`.
     * `d = 2`: `8` lines total; `4` avoid `B_0`, `4` avoid `{0,1,6}^2\{0}`, `0` indep in `Cbar_7^{⊠ 2}`.
     * `d = 3`: `57` lines total; `44` avoid `B_0`, `44` avoid `{0,1,6}^3\{0}`, `8` indep in `Cbar_7^{⊠ 3}`.
   - The `exp119` witness `H₃ = span((1, 2, 3)) ⊆ Z_7^3` is a `Z_7`-linear
     subspace independent in `Cbar_7^{⊠ 3}` (hence `B_0`-avoiding), and its
     orthogonal complement `K₃ = {u : u₀ + 2u₁ + 3u₂ = 0}` has exact size `49`.
-/

namespace DualSubspaceMul3

/-- Lightweight bijection record in pure Lean 4 (`Init` only). -/
structure Bijection (α : Type u) (β : Type v) where
  toFun : α → β
  invFun : β → α
  left_inv : ∀ x : α, invFun (toFun x) = x
  right_inv : ∀ y : β, toFun (invFun y) = y

/-- Standard `0`-free complement/subspace helper. -/
theorem Bijection.injective {α β : Type _} (e : Bijection α β) {x y : α}
    (h : e.toFun x = e.toFun y) : x = y := by
  have h1 := congrArg e.invFun h
  rw [e.left_inv, e.left_inv] at h1
  exact h1

theorem Bijection.surjective {α β : Type _} (e : Bijection α β) (y : β) :
    ∃ x : α, e.toFun x = y :=
  ⟨e.invFun y, e.right_inv y⟩

theorem Bijection.ne_iff {α β : Type _} (e : Bijection α β) {x y : α} :
    e.toFun x ≠ e.toFun y ↔ x ≠ y :=
  ⟨fun hne h => hne (congrArg e.toFun h), fun hne h => hne (e.injective h)⟩

/-! ## Section 1: Exact `Fin 7` arithmetic for `×3`, `×5`, `×2`, `×4` -/

def mul3 (x : Fin 7) : Fin 7 := 3 * x
def mul5 (x : Fin 7) : Fin 7 := 5 * x
def mul2 (x : Fin 7) : Fin 7 := 2 * x
def mul4 (x : Fin 7) : Fin 7 := 4 * x

theorem mul5_mul3 (x : Fin 7) : mul5 (mul3 x) = x := by
  revert x; decide

theorem mul3_mul5 (x : Fin 7) : mul3 (mul5 x) = x := by
  revert x; decide

theorem mul4_mul2 (x : Fin 7) : mul4 (mul2 x) = x := by
  revert x; decide

theorem mul2_mul4 (x : Fin 7) : mul2 (mul4 x) = x := by
  revert x; decide

def mul3Bij : Bijection (Fin 7) (Fin 7) where
  toFun := mul3
  invFun := mul5
  left_inv := mul5_mul3
  right_inv := mul3_mul5

def mul5Bij : Bijection (Fin 7) (Fin 7) where
  toFun := mul5
  invFun := mul3
  left_inv := mul3_mul5
  right_inv := mul5_mul3

def mul2Bij : Bijection (Fin 7) (Fin 7) where
  toFun := mul2
  invFun := mul4
  left_inv := mul4_mul2
  right_inv := mul2_mul4

theorem mul3_zero : mul3 0 = 0 := by decide
theorem mul5_zero : mul5 0 = 0 := by decide
theorem mul2_zero : mul2 0 = 0 := by decide
theorem mul4_zero : mul4 0 = 0 := by decide

theorem mul3_add (x y : Fin 7) : mul3 (x + y) = mul3 x + mul3 y := by
  revert x y; decide

theorem mul3_sub (x y : Fin 7) : mul3 (x - y) = mul3 x - mul3 y := by
  revert x y; decide

theorem mul3_neg (x : Fin 7) : mul3 (-x) = -mul3 x := by
  revert x; decide

theorem mul3_smul (c x : Fin 7) : mul3 (c * x) = c * mul3 x := by
  revert c x; decide

theorem mul5_add (x y : Fin 7) : mul5 (x + y) = mul5 x + mul5 y := by
  revert x y; decide

theorem mul5_sub (x y : Fin 7) : mul5 (x - y) = mul5 x - mul5 y := by
  revert x y; decide

theorem mul5_neg (x : Fin 7) : mul5 (-x) = -mul5 x := by
  revert x; decide

theorem mul5_smul (c x : Fin 7) : mul5 (c * x) = c * mul5 x := by
  revert c x; decide

theorem mul2_sub (x y : Fin 7) : mul2 (x - y) = mul2 x - mul2 y := by
  revert x y; decide

theorem mul4_sub (x y : Fin 7) : mul4 (x - y) = mul4 x - mul4 y := by
  revert x y; decide

theorem mul3_eq_zero_iff (x : Fin 7) : mul3 x = 0 ↔ x = 0 := by
  revert x; decide

theorem mul5_eq_zero_iff (x : Fin 7) : mul5 x = 0 ↔ x = 0 := by
  revert x; decide

theorem mul3_inv_values :
    mul3 0 = 0 ∧ mul3 1 = 3 ∧ mul3 2 = 6 ∧ mul3 3 = 2 ∧
    mul3 4 = 5 ∧ mul3 5 = 1 ∧ mul3 6 = 4 := by decide

theorem mul5_inv_values :
    mul5 0 = 0 ∧ mul5 1 = 5 ∧ mul5 2 = 3 ∧ mul5 3 = 1 ∧
    mul5 4 = 6 ∧ mul5 5 = 4 ∧ mul5 6 = 2 := by decide

/-! ## Section 2: Exact forbidden-set & edge-set bijections on `Fin 7` -/

/-- Closed neighborhood difference set `{0, 1, 6}` of `C_7`. -/
def isC7Closed (x : Fin 7) : Prop := x = 0 ∨ x = 1 ∨ x = 6

/-- Edge difference set `{1, 6}` of `C_7`. -/
def isC7Edge (x : Fin 7) : Prop := x = 1 ∨ x = 6

/-- `B_0`-avoiding coordinate set `{0, 3, 4}` (closed neighborhood of `Cay(Z_7, {3, 4})`). -/
def isB0Coord (x : Fin 7) : Prop := x = 0 ∨ x = 3 ∨ x = 4

/-- Step-3 edge differences `{3, 4}` (a 7-cycle spanning subgraph of `Cbar_7`). -/
def isStep3Edge (x : Fin 7) : Prop := x = 3 ∨ x = 4

/-- Closed neighborhood difference set `{0, 2, 5}` of `Cay(Z_7, {2, 5})`. -/
def isC25Closed (x : Fin 7) : Prop := x = 0 ∨ x = 2 ∨ x = 5

/-- Step-2 edge differences `{2, 5}` (the other 7-cycle spanning subgraph of `Cbar_7`). -/
def isStep2Edge (x : Fin 7) : Prop := x = 2 ∨ x = 5

/-- Full edge difference set `{2, 3, 4, 5}` of `Cbar_7`. -/
def isCbar7Edge (x : Fin 7) : Prop := x = 2 ∨ x = 3 ∨ x = 4 ∨ x = 5

/-- Full closed neighborhood difference set `{0, 2, 3, 4, 5}` of `Cbar_7`. -/
def isCbar7Closed (x : Fin 7) : Prop := x = 0 ∨ isCbar7Edge x

/-- Image of `isCbar7Closed` under `mul5` (`{0, 1, 3, 4, 6}`). -/
def isMul5Cbar7Closed (x : Fin 7) : Prop :=
  x = 0 ∨ x = 1 ∨ x = 3 ∨ x = 4 ∨ x = 6

/-- Image of `isCbar7Edge` under `mul3` (`{1, 2, 5, 6}`). -/
def isMul3Cbar7Edge (x : Fin 7) : Prop :=
  x = 1 ∨ x = 2 ∨ x = 5 ∨ x = 6

instance (x : Fin 7) : Decidable (isC7Closed x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isC7Edge x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isB0Coord x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isStep3Edge x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isC25Closed x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isStep2Edge x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isCbar7Edge x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isCbar7Closed x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isMul5Cbar7Closed x) := inferInstanceAs (Decidable (_ ∨ _))
instance (x : Fin 7) : Decidable (isMul3Cbar7Edge x) := inferInstanceAs (Decidable (_ ∨ _))

/-- Exact `Fin 7` theorem: `×3 mod 7` maps `{0, 1, 6}` onto `{0, 3, 4}`. -/
theorem mul3_mem_B0_iff (x : Fin 7) : isB0Coord (mul3 x) ↔ isC7Closed x := by
  revert x; decide

/-- Inverse direction: `×5 mod 7` maps `{0, 3, 4}` onto `{0, 1, 6}`. -/
theorem mul5_mem_C7Closed_iff (x : Fin 7) : isC7Closed (mul5 x) ↔ isB0Coord x := by
  revert x; decide

/-- Exact `Fin 7` theorem: `×3 mod 7` maps `C_7` edges `{1, 6}` onto `{3, 4}`. -/
theorem mul3_mem_step3Edge_iff (x : Fin 7) : isStep3Edge (mul3 x) ↔ isC7Edge x := by
  revert x; decide

/-- Inverse direction: `×5 mod 7` maps `{3, 4}` onto `{1, 6}`. -/
theorem mul5_mem_C7Edge_iff (x : Fin 7) : isC7Edge (mul5 x) ↔ isStep3Edge x := by
  revert x; decide

theorem mul3_image_C7Closed (y : Fin 7) :
    isB0Coord y ↔ ∃ x : Fin 7, isC7Closed x ∧ mul3 x = y := by
  constructor
  · intro hy
    exact ⟨mul5 y, (mul5_mem_C7Closed_iff y).mpr hy, mul3_mul5 y⟩
  · rintro ⟨x, hx, rfl⟩
    exact (mul3_mem_B0_iff x).mpr hx

theorem mul5_image_B0 (x : Fin 7) :
    isC7Closed x ↔ ∃ y : Fin 7, isB0Coord y ∧ mul5 y = x := by
  constructor
  · intro hx
    exact ⟨mul3 x, (mul3_mem_B0_iff x).mpr hx, mul5_mul3 x⟩
  · rintro ⟨y, hy, rfl⟩
    exact (mul5_mem_C7Closed_iff y).mpr hy

/-- Exact `Fin 7` theorem: `×2 mod 7` maps `{0, 1, 6}` onto `{0, 2, 5}`. -/
theorem mul2_mem_C25Closed_iff (x : Fin 7) : isC25Closed (mul2 x) ↔ isC7Closed x := by
  revert x; decide

theorem mul4_mem_C7Closed_iff (x : Fin 7) : isC7Closed (mul4 x) ↔ isC25Closed x := by
  revert x; decide

theorem mul2_mem_step2Edge_iff (x : Fin 7) : isStep2Edge (mul2 x) ↔ isC7Edge x := by
  revert x; decide

/-- `Cbar_7` edges `{2, 3, 4, 5}` decompose as the disjoint union `{2, 5} ⊔ {3, 4}`. -/
theorem cbar7Edge_iff_union (x : Fin 7) :
    isCbar7Edge x ↔ isStep2Edge x ∨ isStep3Edge x := by
  revert x; decide

theorem step2_step3_disjoint (x : Fin 7) : ¬ (isStep2Edge x ∧ isStep3Edge x) := by
  revert x; decide

theorem step3Edge_imp_cbar7Edge (x : Fin 7) : isStep3Edge x → isCbar7Edge x := by
  revert x; decide

theorem step2Edge_imp_cbar7Edge (x : Fin 7) : isStep2Edge x → isCbar7Edge x := by
  revert x; decide

theorem b0Coord_imp_cbar7Closed (x : Fin 7) : isB0Coord x → isCbar7Closed x := by
  revert x; decide

theorem c25Closed_imp_cbar7Closed (x : Fin 7) : isC25Closed x → isCbar7Closed x := by
  revert x; decide

/-- Exact complement duality on `Fin 7`: `Cbar_7` edges are precisely non-`C_7`-closed diffs. -/
theorem isCbar7Edge_iff_not_c7Closed (x : Fin 7) : isCbar7Edge x ↔ ¬ isC7Closed x := by
  revert x; decide

theorem isC7Edge_iff_not_cbar7Closed (x : Fin 7) : isC7Edge x ↔ ¬ isCbar7Closed x := by
  revert x; decide

/-- Exact image of `Cbar_7` under `×5` and `×3`. -/
theorem mul5_mem_mul5Cbar7Closed_iff (x : Fin 7) :
    isMul5Cbar7Closed (mul5 x) ↔ isCbar7Closed x := by
  revert x; decide

theorem mul3_mem_mul3Cbar7Edge_iff (x : Fin 7) :
    isMul3Cbar7Edge (mul3 x) ↔ isCbar7Edge x := by
  revert x; decide

/-- Exact distinction: `{0, 3, 4}` is a strict subset of `{0, 2, 3, 4, 5}`, and `mul3`
    does NOT map `{0, 1, 6}` to `{0, 2, 3, 4, 5}` (nor `{2, 3, 4, 5}` to `{3, 4}`). -/
theorem cbar7Edge_strict_superset_step3 :
    ∃ x : Fin 7, isCbar7Edge x ∧ ¬ isStep3Edge x :=
  ⟨2, by decide⟩

theorem mul3_c7Closed_ne_cbar7Closed :
    ¬ (∀ x : Fin 7, isCbar7Closed (mul3 x) ↔ isC7Closed x) := by
  decide

theorem mul3_cbar7Edge_ne_step3Edge :
    ¬ (∀ x : Fin 7, isStep3Edge (mul3 x) ↔ isCbar7Edge x) := by
  decide

/-! ## Section 3: Coordinatewise lift to `Vec d := Fin d → Fin 7` -/

abbrev Vec (d : Nat) := Fin d → Fin 7

def vecZero (d : Nat) : Vec d := fun _ => 0
def vecAdd {d : Nat} (u v : Vec d) : Vec d := fun i => u i + v i
def vecSub {d : Nat} (u v : Vec d) : Vec d := fun i => u i - v i
def vecNeg {d : Nat} (u : Vec d) : Vec d := fun i => -u i
def vecSmul {d : Nat} (c : Fin 7) (u : Vec d) : Vec d := fun i => c * u i

def mul3Vec {d : Nat} (u : Vec d) : Vec d := fun i => mul3 (u i)
def mul5Vec {d : Nat} (u : Vec d) : Vec d := fun i => mul5 (u i)
def mul2Vec {d : Nat} (u : Vec d) : Vec d := fun i => mul2 (u i)
def mul4Vec {d : Nat} (u : Vec d) : Vec d := fun i => mul4 (u i)

theorem mul5Vec_mul3Vec {d : Nat} (u : Vec d) : mul5Vec (mul3Vec u) = u := by
  funext i; exact mul5_mul3 (u i)

theorem mul3Vec_mul5Vec {d : Nat} (u : Vec d) : mul3Vec (mul5Vec u) = u := by
  funext i; exact mul3_mul5 (u i)

theorem mul4Vec_mul2Vec {d : Nat} (u : Vec d) : mul4Vec (mul2Vec u) = u := by
  funext i; exact mul4_mul2 (u i)

theorem mul2Vec_mul4Vec {d : Nat} (u : Vec d) : mul2Vec (mul4Vec u) = u := by
  funext i; exact mul2_mul4 (u i)

def mul3VecBij (d : Nat) : Bijection (Vec d) (Vec d) where
  toFun := mul3Vec
  invFun := mul5Vec
  left_inv := mul5Vec_mul3Vec
  right_inv := mul3Vec_mul5Vec

def mul5VecBij (d : Nat) : Bijection (Vec d) (Vec d) where
  toFun := mul5Vec
  invFun := mul3Vec
  left_inv := mul3Vec_mul5Vec
  right_inv := mul5Vec_mul3Vec

def mul2VecBij (d : Nat) : Bijection (Vec d) (Vec d) where
  toFun := mul2Vec
  invFun := mul4Vec
  left_inv := mul4Vec_mul2Vec
  right_inv := mul2Vec_mul4Vec

theorem mul3Vec_zero (d : Nat) : mul3Vec (vecZero d) = vecZero d := by
  funext i; exact mul3_zero

theorem mul5Vec_zero (d : Nat) : mul5Vec (vecZero d) = vecZero d := by
  funext i; exact mul5_zero

theorem mul3Vec_add {d : Nat} (u v : Vec d) :
    mul3Vec (vecAdd u v) = vecAdd (mul3Vec u) (mul3Vec v) := by
  funext i; exact mul3_add (u i) (v i)

theorem mul3Vec_sub {d : Nat} (u v : Vec d) :
    mul3Vec (vecSub u v) = vecSub (mul3Vec u) (mul3Vec v) := by
  funext i; exact mul3_sub (u i) (v i)

theorem mul3Vec_neg {d : Nat} (u : Vec d) :
    mul3Vec (vecNeg u) = vecNeg (mul3Vec u) := by
  funext i; exact mul3_neg (u i)

theorem mul3Vec_smul {d : Nat} (c : Fin 7) (u : Vec d) :
    mul3Vec (vecSmul c u) = vecSmul c (mul3Vec u) := by
  funext i; exact mul3_smul c (u i)

theorem mul5Vec_add {d : Nat} (u v : Vec d) :
    mul5Vec (vecAdd u v) = vecAdd (mul5Vec u) (mul5Vec v) := by
  funext i; exact mul5_add (u i) (v i)

theorem mul5Vec_sub {d : Nat} (u v : Vec d) :
    mul5Vec (vecSub u v) = vecSub (mul5Vec u) (mul5Vec v) := by
  funext i; exact mul5_sub (u i) (v i)

theorem mul5Vec_neg {d : Nat} (u : Vec d) :
    mul5Vec (vecNeg u) = vecNeg (mul5Vec u) := by
  funext i; exact mul5_neg (u i)

theorem mul5Vec_smul {d : Nat} (c : Fin 7) (u : Vec d) :
    mul5Vec (vecSmul c u) = vecSmul c (mul5Vec u) := by
  funext i; exact mul5_smul c (u i)

theorem mul2Vec_sub {d : Nat} (u v : Vec d) :
    mul2Vec (vecSub u v) = vecSub (mul2Vec u) (mul2Vec v) := by
  funext i; exact mul2_sub (u i) (v i)

theorem mul4Vec_sub {d : Nat} (u v : Vec d) :
    mul4Vec (vecSub u v) = vecSub (mul4Vec u) (mul4Vec v) := by
  funext i; exact mul4_sub (u i) (v i)

theorem mul3Vec_ne_zero_iff {d : Nat} (u : Vec d) :
    mul3Vec u ≠ vecZero d ↔ u ≠ vecZero d := by
  have h := (mul3VecBij d).ne_iff (x := u) (y := vecZero d)
  simpa [mul3VecBij, mul3Vec_zero] using h

theorem mul5Vec_ne_zero_iff {d : Nat} (u : Vec d) :
    mul5Vec u ≠ vecZero d ↔ u ≠ vecZero d := by
  have h := (mul5VecBij d).ne_iff (x := u) (y := vecZero d)
  simpa [mul5VecBij, mul5Vec_zero] using h

theorem mul2Vec_ne_zero_iff {d : Nat} (u : Vec d) :
    mul2Vec u ≠ vecZero d ↔ u ≠ vecZero d := by
  have h := (mul2VecBij d).ne_iff (x := u) (y := vecZero d)
  have hz : mul2Vec (vecZero d) = vecZero d := by funext i; exact mul2_zero
  simpa [mul2VecBij, hz] using h

theorem mul4Vec_ne_zero_iff {d : Nat} (u : Vec d) :
    mul4Vec u ≠ vecZero d ↔ u ≠ vecZero d := by
  constructor
  · intro hne hz
    apply hne
    rw [hz]; funext i; exact mul4_zero
  · intro hne hz
    apply hne
    have := congrArg mul2Vec hz
    rw [mul2Vec_mul4Vec] at this
    have h0 : mul2Vec (vecZero d) = vecZero d := by funext i; exact mul2_zero
    rwa [h0] at this

/-! ### Dot product and orthogonality over `Fin 7` -/

/-- Recursive sum of `f : Fin d → Fin 7`. -/
def finSum : {d : Nat} → (Fin d → Fin 7) → Fin 7
  | 0, _ => 0
  | _ + 1, f => f 0 + finSum (fun i => f i.succ)

theorem finSum_zero : {d : Nat} → finSum (fun _ : Fin d => (0 : Fin 7)) = 0
  | 0 => rfl
  | _ + 1 => by simp [finSum, finSum_zero]

theorem finSum_add : {d : Nat} → (f g : Fin d → Fin 7) →
    finSum (fun i => f i + g i) = finSum f + finSum g
  | 0, _, _ => by simp [finSum]
  | _ + 1, f, g => by
    simp only [finSum, finSum_add]
    have h : ∀ a b c e : Fin 7, (a + b) + (c + e) = (a + c) + (b + e) := by decide
    exact h _ _ _ _

theorem finSum_neg : {d : Nat} → (f : Fin d → Fin 7) →
    finSum (fun i => -f i) = -finSum f
  | 0, _ => by change (0 : Fin 7) = -0; decide
  | _ + 1, f => by
    simp only [finSum, finSum_neg]
    have h : ∀ a b : Fin 7, -a + -b = -(a + b) := by decide
    exact h _ _

theorem finSum_smul : {d : Nat} → (c : Fin 7) → (f : Fin d → Fin 7) →
    finSum (fun i => c * f i) = c * finSum f
  | 0, c, _ => by change (0 : Fin 7) = c * 0; revert c; decide
  | _ + 1, c, f => by
    simp only [finSum, finSum_smul]
    have h : ∀ a b x : Fin 7, x * a + x * b = x * (a + b) := by decide
    exact h _ _ c

/-- Standard `Z_7`-bilinear inner product on `Vec d`. -/
def dot {d : Nat} (u v : Vec d) : Fin 7 := finSum (fun i => u i * v i)

theorem dot_zero_left {d : Nat} (v : Vec d) : dot (vecZero d) v = 0 := by
  unfold dot vecZero
  have : (fun i : Fin d => (0 : Fin 7) * v i) = (fun _ => 0) := by
    funext i
    have h : ∀ x : Fin 7, (0 : Fin 7) * x = 0 := by decide
    exact h (v i)
  rw [this, finSum_zero]

theorem dot_zero_right {d : Nat} (u : Vec d) : dot u (vecZero d) = 0 := by
  unfold dot vecZero
  have : (fun i : Fin d => u i * (0 : Fin 7)) = (fun _ => 0) := by
    funext i
    have h : ∀ x : Fin 7, x * (0 : Fin 7) = 0 := by decide
    exact h (u i)
  rw [this, finSum_zero]

theorem dot_add_left {d : Nat} (u₁ u₂ v : Vec d) :
    dot (vecAdd u₁ u₂) v = dot u₁ v + dot u₂ v := by
  unfold dot vecAdd
  have : (fun i : Fin d => (u₁ i + u₂ i) * v i) = (fun i => u₁ i * v i + u₂ i * v i) := by
    funext i
    have h : ∀ a b c : Fin 7, (a + b) * c = a * c + b * c := by decide
    exact h _ _ _
  rw [this, finSum_add]

theorem dot_add_right {d : Nat} (u v₁ v₂ : Vec d) :
    dot u (vecAdd v₁ v₂) = dot u v₁ + dot u v₂ := by
  unfold dot vecAdd
  have : (fun i : Fin d => u i * (v₁ i + v₂ i)) = (fun i => u i * v₁ i + u i * v₂ i) := by
    funext i
    have h : ∀ a b c : Fin 7, a * (b + c) = a * b + a * c := by decide
    exact h _ _ _
  rw [this, finSum_add]

theorem dot_neg_left {d : Nat} (u v : Vec d) : dot (vecNeg u) v = -dot u v := by
  unfold dot vecNeg
  have : (fun i : Fin d => (-u i) * v i) = (fun i => -(u i * v i)) := by
    funext i
    have h : ∀ a b : Fin 7, (-a) * b = -(a * b) := by decide
    exact h _ _
  rw [this, finSum_neg]

theorem dot_neg_right {d : Nat} (u v : Vec d) : dot u (vecNeg v) = -dot u v := by
  unfold dot vecNeg
  have : (fun i : Fin d => u i * (-v i)) = (fun i => -(u i * v i)) := by
    funext i
    have h : ∀ a b : Fin 7, a * (-b) = -(a * b) := by decide
    exact h _ _
  rw [this, finSum_neg]

theorem dot_smul_left {d : Nat} (c : Fin 7) (u v : Vec d) :
    dot (vecSmul c u) v = c * dot u v := by
  unfold dot vecSmul
  have : (fun i : Fin d => (c * u i) * v i) = (fun i => c * (u i * v i)) := by
    funext i
    have h : ∀ x a b : Fin 7, (x * a) * b = x * (a * b) := by decide
    exact h _ _ _
  rw [this, finSum_smul]

theorem dot_smul_right {d : Nat} (c : Fin 7) (u v : Vec d) :
    dot u (vecSmul c v) = c * dot u v := by
  unfold dot vecSmul
  have : (fun i : Fin d => u i * (c * v i)) = (fun i => c * (u i * v i)) := by
    funext i
    have h : ∀ x a b : Fin 7, a * (x * b) = x * (a * b) := by decide
    exact h _ _ _
  rw [this, finSum_smul]

theorem dot_mul3_mul5 {d : Nat} (u v : Vec d) :
    dot (mul3Vec u) (mul5Vec v) = dot u v := by
  unfold dot mul3Vec mul5Vec mul3 mul5
  congr 1; funext i
  have h : ∀ a b : Fin 7, (3 * a) * (5 * b) = a * b := by decide
  exact h (u i) (v i)

theorem dot_mul3_left {d : Nat} (u v : Vec d) :
    dot (mul3Vec u) v = mul3 (dot u v) := by
  exact dot_smul_left 3 u v

theorem dot_mul3_right {d : Nat} (u v : Vec d) :
    dot u (mul3Vec v) = mul3 (dot u v) := by
  exact dot_smul_right 3 u v

theorem dot_mul3_left_eq_zero_iff {d : Nat} (u v : Vec d) :
    dot (mul3Vec u) v = 0 ↔ dot u v = 0 := by
  rw [dot_mul3_left, mul3_eq_zero_iff]

theorem dot_mul3_right_eq_zero_iff {d : Nat} (u v : Vec d) :
    dot u (mul3Vec v) = 0 ↔ dot u v = 0 := by
  rw [dot_mul3_right, mul3_eq_zero_iff]

theorem dot_mul5_right_eq_zero_iff {d : Nat} (u v : Vec d) :
    dot u (mul5Vec v) = 0 ↔ dot u v = 0 := by
  rw [show mul5Vec v = vecSmul 5 v from rfl, dot_smul_right]
  exact mul5_eq_zero_iff (dot u v)

/-! ## Section 4: Strong-product graphs on `Vec d` and exact isomorphisms -/

/-- Strong product `G^{⊠ d}` of a graph relation `adj` on `Fin 7`. -/
def StrongPow (adj : Fin 7 → Fin 7 → Prop) {d : Nat} (u v : Vec d) : Prop :=
  u ≠ v ∧ ∀ i : Fin d, u i = v i ∨ adj (u i) (v i)

def AdjC7 (x y : Fin 7) : Prop := isC7Edge (x - y)
def AdjStep3 (x y : Fin 7) : Prop := isStep3Edge (x - y)
def AdjStep2 (x y : Fin 7) : Prop := isStep2Edge (x - y)
def AdjCbar7 (x y : Fin 7) : Prop := isCbar7Edge (x - y)

theorem sub_eq_zero_iff (x y : Fin 7) : x - y = 0 ↔ x = y := by
  revert x y; decide

theorem vecSub_eq_zero_iff {d : Nat} (u v : Vec d) : vecSub u v = vecZero d ↔ u = v := by
  constructor
  · intro h; funext i
    exact (sub_eq_zero_iff (u i) (v i)).mp (congrFun h i)
  · intro h; subst h; funext i
    exact (sub_eq_zero_iff (u i) (u i)).mpr rfl

/-- Forbidden nonzero difference sets in `Z_7^d`. -/
def InC7Diff {d : Nat} (w : Vec d) : Prop := w ≠ vecZero d ∧ ∀ i : Fin d, isC7Closed (w i)
def InB0 {d : Nat} (w : Vec d) : Prop := w ≠ vecZero d ∧ ∀ i : Fin d, isB0Coord (w i)
def InC25Diff {d : Nat} (w : Vec d) : Prop := w ≠ vecZero d ∧ ∀ i : Fin d, isC25Closed (w i)
def InCbar7Diff {d : Nat} (w : Vec d) : Prop := w ≠ vecZero d ∧ ∀ i : Fin d, isCbar7Closed (w i)

def AdjC7Pow {d : Nat} (u v : Vec d) : Prop := InC7Diff (vecSub u v)
def AdjStep3Pow {d : Nat} (u v : Vec d) : Prop := InB0 (vecSub u v)
def AdjStep2Pow {d : Nat} (u v : Vec d) : Prop := InC25Diff (vecSub u v)
def AdjCbar7Pow {d : Nat} (u v : Vec d) : Prop := InCbar7Diff (vecSub u v)

/-- Equivalence of difference-set form and standard strong-product definition. -/
theorem adjC7Pow_iff_strongPow {d : Nat} (u v : Vec d) :
    AdjC7Pow u v ↔ StrongPow AdjC7 u v := by
  unfold AdjC7Pow InC7Diff StrongPow AdjC7 isC7Closed isC7Edge vecSub
  constructor
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mpr h), fun i => ?_⟩
    rcases hall i with h0 | h1 | h6
    · left; exact (sub_eq_zero_iff (u i) (v i)).mp h0
    · right; left; exact h1
    · right; right; exact h6
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mp h), fun i => ?_⟩
    rcases hall i with heq | h1 | h6
    · left; exact (sub_eq_zero_iff (u i) (v i)).mpr heq
    · right; left; exact h1
    · right; right; exact h6

theorem adjStep3Pow_iff_strongPow {d : Nat} (u v : Vec d) :
    AdjStep3Pow u v ↔ StrongPow AdjStep3 u v := by
  unfold AdjStep3Pow InB0 StrongPow AdjStep3 isB0Coord isStep3Edge vecSub
  constructor
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mpr h), fun i => ?_⟩
    rcases hall i with h0 | h3 | h4
    · left; exact (sub_eq_zero_iff (u i) (v i)).mp h0
    · right; left; exact h3
    · right; right; exact h4
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mp h), fun i => ?_⟩
    rcases hall i with heq | h3 | h4
    · left; exact (sub_eq_zero_iff (u i) (v i)).mpr heq
    · right; left; exact h3
    · right; right; exact h4

theorem adjCbar7Pow_iff_strongPow {d : Nat} (u v : Vec d) :
    AdjCbar7Pow u v ↔ StrongPow AdjCbar7 u v := by
  unfold AdjCbar7Pow InCbar7Diff StrongPow AdjCbar7 isCbar7Closed vecSub
  constructor
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mpr h), fun i => ?_⟩
    rcases hall i with h0 | he
    · left; exact (sub_eq_zero_iff (u i) (v i)).mp h0
    · right; exact he
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ((vecSub_eq_zero_iff u v).mp h), fun i => ?_⟩
    rcases hall i with heq | he
    · left; exact (sub_eq_zero_iff (u i) (v i)).mpr heq
    · right; exact he

/-- Coordinatewise `×3 mod 7` maps `{0, 1, 6}^d \ {0}` bijectively onto `B_0 = {0, 3, 4}^d \ {0}`. -/
theorem mul3Vec_inB0_iff {d : Nat} (w : Vec d) :
    InB0 (mul3Vec w) ↔ InC7Diff w := by
  unfold InB0 InC7Diff
  constructor
  · rintro ⟨hne, hall⟩
    exact ⟨(mul3Vec_ne_zero_iff w).mp hne, fun i => (mul3_mem_B0_iff (w i)).mp (hall i)⟩
  · rintro ⟨hne, hall⟩
    exact ⟨(mul3Vec_ne_zero_iff w).mpr hne, fun i => (mul3_mem_B0_iff (w i)).mpr (hall i)⟩

theorem mul5Vec_inC7Diff_iff {d : Nat} (w : Vec d) :
    InC7Diff (mul5Vec w) ↔ InB0 w := by
  unfold InB0 InC7Diff
  constructor
  · rintro ⟨hne, hall⟩
    exact ⟨(mul5Vec_ne_zero_iff w).mp hne, fun i => (mul5_mem_C7Closed_iff (w i)).mp (hall i)⟩
  · rintro ⟨hne, hall⟩
    exact ⟨(mul5Vec_ne_zero_iff w).mpr hne, fun i => (mul5_mem_C7Closed_iff (w i)).mpr (hall i)⟩

theorem mul2Vec_inC25Diff_iff {d : Nat} (w : Vec d) :
    InC25Diff (mul2Vec w) ↔ InC7Diff w := by
  unfold InC25Diff InC7Diff
  constructor
  · rintro ⟨hne, hall⟩
    exact ⟨(mul2Vec_ne_zero_iff w).mp hne, fun i => (mul2_mem_C25Closed_iff (w i)).mp (hall i)⟩
  · rintro ⟨hne, hall⟩
    exact ⟨(mul2Vec_ne_zero_iff w).mpr hne, fun i => (mul2_mem_C25Closed_iff (w i)).mpr (hall i)⟩

theorem mul4Vec_inC7Diff_iff {d : Nat} (w : Vec d) :
    InC7Diff (mul4Vec w) ↔ InC25Diff w := by
  unfold InC25Diff InC7Diff
  constructor
  · rintro ⟨hne, hall⟩
    exact ⟨(mul4Vec_ne_zero_iff w).mp hne, fun i => (mul4_mem_C7Closed_iff (w i)).mp (hall i)⟩
  · rintro ⟨hne, hall⟩
    exact ⟨(mul4Vec_ne_zero_iff w).mpr hne, fun i => (mul4_mem_C7Closed_iff (w i)).mpr (hall i)⟩

/-- Exact graph isomorphism `C_7^{⊠ d} ≃ Cay(Z_7, {3, 4})^{⊠ d}` via `mul3Vec` / `mul5Vec`. -/
theorem mul3Vec_adjStep3Pow_iff {d : Nat} (u v : Vec d) :
    AdjStep3Pow (mul3Vec u) (mul3Vec v) ↔ AdjC7Pow u v := by
  unfold AdjStep3Pow AdjC7Pow
  rw [← mul3Vec_sub, mul3Vec_inB0_iff]

theorem mul5Vec_adjC7Pow_iff {d : Nat} (u v : Vec d) :
    AdjC7Pow (mul5Vec u) (mul5Vec v) ↔ AdjStep3Pow u v := by
  unfold AdjStep3Pow AdjC7Pow
  rw [← mul5Vec_sub, mul5Vec_inC7Diff_iff]

/-- Exact graph isomorphism `C_7^{⊠ d} ≃ Cay(Z_7, {2, 5})^{⊠ d}` via `mul2Vec` / `mul4Vec`. -/
theorem mul2Vec_adjStep2Pow_iff {d : Nat} (u v : Vec d) :
    AdjStep2Pow (mul2Vec u) (mul2Vec v) ↔ AdjC7Pow u v := by
  unfold AdjStep2Pow AdjC7Pow
  rw [← mul2Vec_sub, mul2Vec_inC25Diff_iff]

theorem mul4Vec_adjC7Pow_iff {d : Nat} (u v : Vec d) :
    AdjC7Pow (mul4Vec u) (mul4Vec v) ↔ AdjStep2Pow u v := by
  unfold AdjStep2Pow AdjC7Pow
  rw [← mul4Vec_sub, mul4Vec_inC7Diff_iff]

/-- Spanning-subgraph inclusions into `Cbar_7^{⊠ d}`. -/
theorem inB0_imp_inCbar7Diff {d : Nat} (w : Vec d) : InB0 w → InCbar7Diff w := by
  rintro ⟨hne, hall⟩
  exact ⟨hne, fun i => b0Coord_imp_cbar7Closed (w i) (hall i)⟩

theorem inC25Diff_imp_inCbar7Diff {d : Nat} (w : Vec d) : InC25Diff w → InCbar7Diff w := by
  rintro ⟨hne, hall⟩
  exact ⟨hne, fun i => c25Closed_imp_cbar7Closed (w i) (hall i)⟩

theorem adjStep3Pow_imp_adjCbar7Pow {d : Nat} (u v : Vec d) :
    AdjStep3Pow u v → AdjCbar7Pow u v :=
  inB0_imp_inCbar7Diff (vecSub u v)

theorem adjStep2Pow_imp_adjCbar7Pow {d : Nat} (u v : Vec d) :
    AdjStep2Pow u v → AdjCbar7Pow u v :=
  inC25Diff_imp_inCbar7Diff (vecSub u v)

/-! ## Section 5: Independent sets, additive subgroups, and `Z_7`-linear subspaces -/

def IsIndep {α : Type} (adj : α → α → Prop) (S : α → Prop) : Prop :=
  ∀ u v : α, S u → S v → ¬ adj u v

def Avoids {d : Nat} (F : Vec d → Prop) (S : Vec d → Prop) : Prop :=
  ∀ u : Vec d, S u → ¬ F u

def imgSet {α β : Type} (f : α → β) (S : α → Prop) : β → Prop :=
  fun y => ∃ x : α, S x ∧ f x = y

def IsAddSubgroup {d : Nat} (H : Vec d → Prop) : Prop :=
  H (vecZero d) ∧
  (∀ u v : Vec d, H u → H v → H (vecAdd u v)) ∧
  (∀ u : Vec d, H u → H (vecNeg u))

def IsZ7Subspace {d : Nat} (H : Vec d → Prop) : Prop :=
  IsAddSubgroup H ∧ ∀ c : Fin 7, ∀ u : Vec d, H u → H (vecSmul c u)

def orthoComp {d : Nat} (H : Vec d → Prop) : Vec d → Prop :=
  fun χ => ∀ u : Vec d, H u → dot χ u = 0

/-- Mutual-inverse action of `imgSet mul3Vec` and `imgSet mul5Vec` on subsets. -/
theorem imgSet_mul5_mul3 {d : Nat} (S : Vec d → Prop) (u : Vec d) :
    imgSet mul5Vec (imgSet mul3Vec S) u ↔ S u := by
  constructor
  · rintro ⟨y, ⟨x, hx, rfl⟩, rfl⟩
    rwa [mul5Vec_mul3Vec]
  · intro hu
    exact ⟨mul3Vec u, ⟨u, hu, rfl⟩, mul5Vec_mul3Vec u⟩

theorem imgSet_mul3_mul5 {d : Nat} (S : Vec d → Prop) (u : Vec d) :
    imgSet mul3Vec (imgSet mul5Vec S) u ↔ S u := by
  constructor
  · rintro ⟨y, ⟨x, hx, rfl⟩, rfl⟩
    rwa [mul3Vec_mul5Vec]
  · intro hu
    exact ⟨mul5Vec u, ⟨u, hu, rfl⟩, mul3Vec_mul5Vec u⟩

/-- Independent-set bijection: `S` indep in `C_7^{⊠ d}` ↔ `mul3Vec '' S` indep in `Cay(Z_7, {3,4})^{⊠ d}`. -/
theorem isIndep_C7Pow_iff_image_mul3 {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjC7Pow S ↔ IsIndep AdjStep3Pow (imgSet mul3Vec S) := by
  constructor
  · intro hI u' v' hu' hv' hadj
    rcases hu' with ⟨u, hu, rfl⟩
    rcases hv' with ⟨v, hv, rfl⟩
    exact hI u v hu hv ((mul3Vec_adjStep3Pow_iff u v).mp hadj)
  · intro hI u v hu hv hadj
    exact hI (mul3Vec u) (mul3Vec v) ⟨u, hu, rfl⟩ ⟨v, hv, rfl⟩
      ((mul3Vec_adjStep3Pow_iff u v).mpr hadj)

theorem isIndep_step3Pow_iff_image_mul5 {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjStep3Pow S ↔ IsIndep AdjC7Pow (imgSet mul5Vec S) := by
  constructor
  · intro hI u' v' hu' hv' hadj
    rcases hu' with ⟨u, hu, rfl⟩
    rcases hv' with ⟨v, hv, rfl⟩
    exact hI u v hu hv ((mul5Vec_adjC7Pow_iff u v).mp hadj)
  · intro hI u v hu hv hadj
    exact hI (mul5Vec u) (mul5Vec v) ⟨u, hu, rfl⟩ ⟨v, hv, rfl⟩
      ((mul5Vec_adjC7Pow_iff u v).mpr hadj)

/-- Every independent set of `Cbar_7^{⊠ d}` is `B_0`-avoiding (step-3 independent)
    and maps via `mul5Vec` and `mul4Vec` to independent sets of `C_7^{⊠ d}`. -/
theorem isIndep_Cbar7Pow_imp_step3Pow {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjCbar7Pow S → IsIndep AdjStep3Pow S :=
  fun hI u v hu hv hadj => hI u v hu hv (adjStep3Pow_imp_adjCbar7Pow u v hadj)

theorem isIndep_Cbar7Pow_imp_step2Pow {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjCbar7Pow S → IsIndep AdjStep2Pow S :=
  fun hI u v hu hv hadj => hI u v hu hv (adjStep2Pow_imp_adjCbar7Pow u v hadj)

theorem isIndep_Cbar7Pow_imp_mul5_C7Pow {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjCbar7Pow S → IsIndep AdjC7Pow (imgSet mul5Vec S) :=
  fun hI => (isIndep_step3Pow_iff_image_mul5 S).mp (isIndep_Cbar7Pow_imp_step3Pow S hI)

theorem isIndep_Cbar7Pow_imp_mul4_C7Pow {d : Nat} (S : Vec d → Prop) :
    IsIndep AdjCbar7Pow S → IsIndep AdjC7Pow (imgSet mul4Vec S) := by
  intro hI u' v' hu' hv' hadj
  rcases hu' with ⟨u, hu, rfl⟩
  rcases hv' with ⟨v, hv, rfl⟩
  have h2 : AdjStep2Pow u v := (mul4Vec_adjC7Pow_iff u v).mp hadj
  exact hI u v hu hv (adjStep2Pow_imp_adjCbar7Pow u v h2)

/-- Avoidance bijection for arbitrary sets. -/
theorem avoids_C7Diff_iff_image_mul3 {d : Nat} (S : Vec d → Prop) :
    Avoids InC7Diff S ↔ Avoids InB0 (imgSet mul3Vec S) := by
  constructor
  · intro hA y hy hB0
    rcases hy with ⟨x, hx, rfl⟩
    exact hA x hx ((mul3Vec_inB0_iff x).mp hB0)
  · intro hA x hx hC7
    exact hA (mul3Vec x) ⟨x, hx, rfl⟩ ((mul3Vec_inB0_iff x).mpr hC7)

theorem avoids_B0_iff_image_mul5 {d : Nat} (S : Vec d → Prop) :
    Avoids InB0 S ↔ Avoids InC7Diff (imgSet mul5Vec S) := by
  constructor
  · intro hA x hx hC7
    rcases hx with ⟨y, hy, rfl⟩
    exact hA y hy ((mul5Vec_inC7Diff_iff y).mp hC7)
  · intro hA y hy hB0
    exact hA (mul5Vec y) ⟨y, hy, rfl⟩ ((mul5Vec_inC7Diff_iff y).mpr hB0)

/-- For an additive subgroup `H`, independence equals forbidding the difference set. -/
theorem IsAddSubgroup.sub_mem {d : Nat} {H : Vec d → Prop} (hH : IsAddSubgroup H)
    {u v : Vec d} (hu : H u) (hv : H v) : H (vecSub u v) := by
  have : vecSub u v = vecAdd u (vecNeg v) := by
    funext i
    have h : ∀ a b : Fin 7, a - b = a + -b := by decide
    exact h _ _
  rw [this]
  exact hH.2.1 u (vecNeg v) hu (hH.2.2 v hv)

theorem isIndep_iff_avoids_of_addSubgroup {d : Nat} {F : Vec d → Prop} {H : Vec d → Prop}
    (hH : IsAddSubgroup H) :
    IsIndep (fun u v => F (vecSub u v)) H ↔ Avoids F H := by
  constructor
  · intro hI w hw hF
    have hsub : vecSub w (vecZero d) = w := by
      funext i
      have h : ∀ a : Fin 7, a - 0 = a := by decide
      exact h _
    exact hI w (vecZero d) hw hH.1 (by dsimp only; rwa [hsub])
  · intro hA u v hu hv hF
    exact hA (vecSub u v) (hH.sub_mem hu hv) hF

/-- `mul3Vec` and `mul5Vec` preserve additive subgroups and `Z_7`-linear subspaces. -/
theorem imgSet_mul3_addSubgroup {d : Nat} {H : Vec d → Prop} (hH : IsAddSubgroup H) :
    IsAddSubgroup (imgSet mul3Vec H) := by
  refine ⟨⟨vecZero d, hH.1, mul3Vec_zero d⟩, ?_, ?_⟩
  · rintro _ _ ⟨u, hu, rfl⟩ ⟨v, hv, rfl⟩
    exact ⟨vecAdd u v, hH.2.1 u v hu hv, mul3Vec_add u v⟩
  · rintro _ ⟨u, hu, rfl⟩
    exact ⟨vecNeg u, hH.2.2 u hu, mul3Vec_neg u⟩

theorem imgSet_mul5_addSubgroup {d : Nat} {H : Vec d → Prop} (hH : IsAddSubgroup H) :
    IsAddSubgroup (imgSet mul5Vec H) := by
  refine ⟨⟨vecZero d, hH.1, mul5Vec_zero d⟩, ?_, ?_⟩
  · rintro _ _ ⟨u, hu, rfl⟩ ⟨v, hv, rfl⟩
    exact ⟨vecAdd u v, hH.2.1 u v hu hv, mul5Vec_add u v⟩
  · rintro _ ⟨u, hu, rfl⟩
    exact ⟨vecNeg u, hH.2.2 u hu, mul5Vec_neg u⟩

theorem imgSet_mul3_z7Subspace {d : Nat} {H : Vec d → Prop} (hH : IsZ7Subspace H) :
    IsZ7Subspace (imgSet mul3Vec H) := by
  refine ⟨imgSet_mul3_addSubgroup hH.1, ?_⟩
  rintro c _ ⟨u, hu, rfl⟩
  exact ⟨vecSmul c u, hH.2 c u hu, mul3Vec_smul c u⟩

theorem imgSet_mul5_z7Subspace {d : Nat} {H : Vec d → Prop} (hH : IsZ7Subspace H) :
    IsZ7Subspace (imgSet mul5Vec H) := by
  refine ⟨imgSet_mul5_addSubgroup hH.1, ?_⟩
  rintro c _ ⟨u, hu, rfl⟩
  exact ⟨vecSmul c u, hH.2 c u hu, mul5Vec_smul c u⟩

/-- Any `Z_7`-linear subspace is setwise invariant under `mul3Vec` and `mul5Vec`. -/
theorem imgSet_mul3_eq_self_of_z7Subspace {d : Nat} {H : Vec d → Prop}
    (hH : IsZ7Subspace H) (u : Vec d) :
    imgSet mul3Vec H u ↔ H u := by
  constructor
  · rintro ⟨x, hx, rfl⟩
    exact hH.2 3 x hx
  · intro hu
    exact ⟨mul5Vec u, hH.2 5 u hu, mul3Vec_mul5Vec u⟩

theorem imgSet_mul5_eq_self_of_z7Subspace {d : Nat} {H : Vec d → Prop}
    (hH : IsZ7Subspace H) (u : Vec d) :
    imgSet mul5Vec H u ↔ H u := by
  constructor
  · rintro ⟨x, hx, rfl⟩
    exact hH.2 5 x hx
  · intro hu
    exact ⟨mul3Vec u, hH.2 3 u hu, mul5Vec_mul3Vec u⟩

/-- For any `Z_7`-linear subspace `H`, avoiding `B_0`, avoiding `{0,1,6}^d\{0}`, and
    avoiding `{0,2,5}^d\{0}` are ALL equivalent (and equal to graph independence in
    `Cay(Z_7,{3,4})^{⊠ d}`, `C_7^{⊠ d}`, and `Cay(Z_7,{2,5})^{⊠ d}`). -/
theorem z7Subspace_avoids_B0_iff_C7Diff {d : Nat} {H : Vec d → Prop}
    (hH : IsZ7Subspace H) :
    Avoids InB0 H ↔ Avoids InC7Diff H := by
  rw [avoids_C7Diff_iff_image_mul3 H]
  constructor
  · intro h y hy; exact h y ((imgSet_mul3_eq_self_of_z7Subspace hH y).mp hy)
  · intro h y hy; exact h y ((imgSet_mul3_eq_self_of_z7Subspace hH y).mpr hy)

theorem z7Subspace_indep_step3_iff_C7 {d : Nat} {H : Vec d → Prop}
    (hH : IsZ7Subspace H) :
    IsIndep AdjStep3Pow H ↔ IsIndep AdjC7Pow H := by
  unfold AdjStep3Pow AdjC7Pow
  rw [isIndep_iff_avoids_of_addSubgroup (F := InB0) hH.1,
      isIndep_iff_avoids_of_addSubgroup (F := InC7Diff) hH.1]
  exact z7Subspace_avoids_B0_iff_C7Diff hH

theorem z7Subspace_avoids_B0_iff_C25Diff {d : Nat} {H : Vec d → Prop}
    (hH : IsZ7Subspace H) :
    Avoids InB0 H ↔ Avoids InC25Diff H := by
  rw [z7Subspace_avoids_B0_iff_C7Diff hH]
  constructor
  · intro h w hw h25
    exact h (mul4Vec w) (hH.2 4 w hw) ((mul4Vec_inC7Diff_iff w).mpr h25)
  · intro h w hw h7
    exact h (mul2Vec w) (hH.2 2 w hw) ((mul2Vec_inC25Diff_iff w).mpr h7)

/-- Orthogonal complement of any set is a `Z_7`-linear subspace, preserved by `mul3Vec`/`mul5Vec`. -/
theorem orthoComp_isZ7Subspace {d : Nat} (H : Vec d → Prop) :
    IsZ7Subspace (orthoComp H) := by
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · intro u _; exact dot_zero_left u
  · intro χ₁ χ₂ h1 h2 u hu
    rw [dot_add_left, h1 u hu, h2 u hu]; decide
  · intro χ h u hu
    rw [dot_neg_left, h u hu]; decide
  · intro c χ h u hu
    rw [dot_smul_left, h u hu]
    have hz : ∀ x : Fin 7, x * 0 = 0 := by decide
    exact hz c

theorem orthoComp_imgSet_mul3_iff {d : Nat} (H : Vec d → Prop) (χ : Vec d) :
    orthoComp (imgSet mul3Vec H) χ ↔ orthoComp H χ := by
  constructor
  · intro h u hu
    exact (dot_mul3_right_eq_zero_iff χ u).mp (h (mul3Vec u) ⟨u, hu, rfl⟩)
  · rintro h _ ⟨u, hu, rfl⟩
    exact (dot_mul3_right_eq_zero_iff χ u).mpr (h u hu)

theorem orthoComp_invariant_mul5 {d : Nat} (H : Vec d → Prop) (χ : Vec d) :
    imgSet mul5Vec (orthoComp H) χ ↔ orthoComp H χ :=
  imgSet_mul5_eq_self_of_z7Subspace (orthoComp_isZ7Subspace H) χ

/-- Main packaged theorem: `mul3Vec` and `mul5Vec` give a bijection between
    `B_0`-avoiding dual `Z_7`-subspaces and `C_7^{⊠ d}`-independent subspaces,
    preserving orthogonality (`orthoComp`) and subspace structure. -/
theorem dualSubspace_mul3_isomorphism {d : Nat} (H : Vec d → Prop) (hH : IsZ7Subspace H) :
    (IsZ7Subspace (imgSet mul5Vec H)) ∧
    (IsZ7Subspace (orthoComp H)) ∧
    (∀ χ, orthoComp (imgSet mul3Vec H) χ ↔ orthoComp H χ) ∧
    (Avoids InB0 (orthoComp H) ↔ IsIndep AdjC7Pow (imgSet mul5Vec (orthoComp H))) ∧
    (Avoids InB0 H ↔ IsIndep AdjC7Pow (imgSet mul5Vec H)) := by
  have hO := orthoComp_isZ7Subspace H
  refine ⟨imgSet_mul5_z7Subspace hH, hO, orthoComp_imgSet_mul3_iff H, ?_, ?_⟩
  · rw [← isIndep_iff_avoids_of_addSubgroup (F := InB0) hO.1]
    exact isIndep_step3Pow_iff_image_mul5 (orthoComp H)
  · rw [← isIndep_iff_avoids_of_addSubgroup (F := InB0) hH.1]
    exact isIndep_step3Pow_iff_image_mul5 H

/-! ## Section 6: Exact witnesses, strictness vs `Cbar_7^{⊠ d}`, and `d = 1, 2, 3` censuses -/

/-- Decidable `1D` subspace `span(v) = {c * v : c ∈ Fin 7}`. -/
def lineSpan {d : Nat} (v : Vec d) : Vec d → Prop :=
  fun u => ∃ c : Fin 7, u = vecSmul c v

theorem lineSpan_isZ7Subspace {d : Nat} (v : Vec d) : IsZ7Subspace (lineSpan v) := by
  refine ⟨⟨⟨0, ?_⟩, ?_, ?_⟩, ?_⟩
  · funext i
    have h : ∀ x : Fin 7, (0 : Fin 7) = 0 * x := by decide
    exact h (v i)
  · rintro _ _ ⟨c₁, rfl⟩ ⟨c₂, rfl⟩
    refine ⟨c₁ + c₂, ?_⟩; funext i
    have h : ∀ a b x : Fin 7, a * x + b * x = (a + b) * x := by decide
    exact h _ _ _
  · rintro _ ⟨c, rfl⟩
    refine ⟨-c, ?_⟩; funext i
    have h : ∀ a x : Fin 7, -(a * x) = (-a) * x := by decide
    exact h _ _
  · rintro a _ ⟨c, rfl⟩
    refine ⟨a * c, ?_⟩; funext i
    have h : ∀ a b x : Fin 7, a * (b * x) = (a * b) * x := by decide
    exact h _ _ _

/-- Computable Boolean checkers for 1D subspaces `span(v)`. -/
def allCoords (d : Nat) (p : Fin 7 → Bool) (v : Vec d) : Bool :=
  match d with
  | 0 => true
  | d' + 1 => p (v 0) && allCoords d' p (fun i => v i.succ)

def isZeroB : {d : Nat} → Vec d → Bool
  | 0, _ => true
  | _ + 1, v => (v 0 == 0) && isZeroB (fun i => v i.succ)

def inB0B (d : Nat) (v : Vec d) : Bool :=
  !(isZeroB v) && allCoords d (fun x => x == 0 || x == 3 || x == 4) v

def inC7B (d : Nat) (v : Vec d) : Bool :=
  !(isZeroB v) && allCoords d (fun x => x == 0 || x == 1 || x == 6) v

def inCbar7B (d : Nat) (v : Vec d) : Bool :=
  !(isZeroB v) && allCoords d (fun x => x == 0 || x == 2 || x == 3 || x == 4 || x == 5) v

def lineAvoidsB (d : Nat) (forb : Vec d → Bool) (v : Vec d) : Bool :=
  (List.finRange 7).all (fun c => !(forb (vecSmul c v)))

theorem isZeroB_eq_true_iff : {d : Nat} → (v : Vec d) → isZeroB v = true ↔ v = vecZero d
  | 0, v => by
    constructor
    · intro _; funext i; exact Fin.elim0 i
    · intro _; rfl
  | d' + 1, v => by
    simp only [isZeroB, Bool.and_eq_true, beq_iff_eq]
    constructor
    · rintro ⟨h0, htail⟩
      funext i
      cases i using Fin.cases with
      | zero => exact h0
      | succ j => exact congrFun ((isZeroB_eq_true_iff (fun k => v k.succ)).mp htail) j
    · intro hv
      refine ⟨congrFun hv 0, (isZeroB_eq_true_iff (fun k => v k.succ)).mpr ?_⟩
      funext j; exact congrFun hv j.succ

theorem allCoords_eq_true_iff {p : Fin 7 → Bool} {P : Fin 7 → Prop}
    (hp : ∀ x, p x = true ↔ P x) :
    {d : Nat} → (v : Vec d) → allCoords d p v = true ↔ ∀ i : Fin d, P (v i)
  | 0, _ => by
    simp only [allCoords, true_iff]
    intro i; exact Fin.elim0 i
  | d' + 1, v => by
    simp only [allCoords, Bool.and_eq_true, hp]
    constructor
    · rintro ⟨h0, htail⟩ i
      cases i using Fin.cases with
      | zero => exact h0
      | succ j => exact (allCoords_eq_true_iff hp (fun k => v k.succ)).mp htail j
    · intro hall
      exact ⟨hall 0, (allCoords_eq_true_iff hp (fun k => v k.succ)).mpr (fun j => hall j.succ)⟩

theorem inB0B_iff {d : Nat} (v : Vec d) : inB0B d v = true ↔ InB0 v := by
  unfold inB0B InB0
  simp only [Bool.and_eq_true, Bool.not_eq_true']
  have hp : ∀ x : Fin 7, (x == 0 || x == 3 || x == 4) = true ↔ isB0Coord x := by decide
  constructor
  · rintro ⟨h0, ha⟩
    refine ⟨fun hz => ?_, (allCoords_eq_true_iff hp v).mp ha⟩
    have ht := (isZeroB_eq_true_iff v).mpr hz
    rw [h0] at ht; cases ht
  · rintro ⟨h0, ha⟩
    refine ⟨?_, (allCoords_eq_true_iff hp v).mpr ha⟩
    cases hb : isZeroB v
    · rfl
    · exact False.elim (h0 ((isZeroB_eq_true_iff v).mp hb))

theorem inC7B_iff {d : Nat} (v : Vec d) : inC7B d v = true ↔ InC7Diff v := by
  unfold inC7B InC7Diff
  simp only [Bool.and_eq_true, Bool.not_eq_true']
  have hp : ∀ x : Fin 7, (x == 0 || x == 1 || x == 6) = true ↔ isC7Closed x := by decide
  constructor
  · rintro ⟨h0, ha⟩
    refine ⟨fun hz => ?_, (allCoords_eq_true_iff hp v).mp ha⟩
    have ht := (isZeroB_eq_true_iff v).mpr hz
    rw [h0] at ht; cases ht
  · rintro ⟨h0, ha⟩
    refine ⟨?_, (allCoords_eq_true_iff hp v).mpr ha⟩
    cases hb : isZeroB v
    · rfl
    · exact False.elim (h0 ((isZeroB_eq_true_iff v).mp hb))

theorem inCbar7B_iff {d : Nat} (v : Vec d) : inCbar7B d v = true ↔ InCbar7Diff v := by
  unfold inCbar7B InCbar7Diff
  simp only [Bool.and_eq_true, Bool.not_eq_true']
  have hp : ∀ x : Fin 7, (x == 0 || x == 2 || x == 3 || x == 4 || x == 5) = true ↔ isCbar7Closed x := by
    decide
  constructor
  · rintro ⟨h0, ha⟩
    refine ⟨fun hz => ?_, (allCoords_eq_true_iff hp v).mp ha⟩
    have ht := (isZeroB_eq_true_iff v).mpr hz
    rw [h0] at ht; cases ht
  · rintro ⟨h0, ha⟩
    refine ⟨?_, (allCoords_eq_true_iff hp v).mpr ha⟩
    cases hb : isZeroB v
    · rfl
    · exact False.elim (h0 ((isZeroB_eq_true_iff v).mp hb))

theorem lineAvoidsB_iff {d : Nat} {forb : Vec d → Bool} {F : Vec d → Prop}
    (hf : ∀ u, forb u = true ↔ F u) (v : Vec d) :
    lineAvoidsB d forb v = true ↔ Avoids F (lineSpan v) := by
  unfold lineAvoidsB Avoids lineSpan
  rw [List.all_eq_true]
  constructor
  · intro hall u ⟨c, hc⟩ hF
    subst hc
    have hmem : c ∈ List.finRange 7 := List.mem_finRange c
    have hn := hall c hmem
    rw [Bool.not_eq_true'] at hn
    have ht := (hf (vecSmul c v)).mpr hF
    rw [hn] at ht; cases ht
  · intro hA c _
    rw [Bool.not_eq_true']
    cases hb : forb (vecSmul c v)
    · rfl
    · exact False.elim (hA (vecSmul c v) ⟨c, rfl⟩ ((hf _).mp hb))

/-- **d = 1 counterexample:** `S₁ = {0, 1, 2}` has size 3, is `B_0`-avoiding
    (independent in `Cay(Z_7, {3, 4})`), yet contains the `Cbar_7` edge `(0, 2)`. -/
def witnessD1Set : Vec 1 → Prop := fun u => u 0 = 0 ∨ u 0 = 1 ∨ u 0 = 2

theorem witnessD1_indep_step3 : IsIndep AdjStep3Pow witnessD1Set := by
  intro u v hu hv hadj
  have hdiff : isStep3Edge (u 0 - v 0) := by
    rcases hadj.2 0 with h0 | h3 | h4
    · exact False.elim (hadj.1 (by
        funext i
        have hi : i = 0 := Subsingleton.elim i 0
        rw [hi]; exact h0))
    · left; exact h3
    · right; exact h4
  have hcheck : ∀ a b : Fin 7,
      (a = 0 ∨ a = 1 ∨ a = 2) → (b = 0 ∨ b = 1 ∨ b = 2) → ¬ isStep3Edge (a - b) := by
    decide
  exact hcheck (u 0) (v 0) hu hv hdiff

theorem witnessD1_not_indep_cbar7 : ¬ IsIndep AdjCbar7Pow witnessD1Set := by
  intro hI
  let u : Vec 1 := fun _ => 2
  let v : Vec 1 := fun _ => 0
  have hu : witnessD1Set u := by right; right; rfl
  have hv : witnessD1Set v := by left; rfl
  have hadj : AdjCbar7Pow u v := by
    refine ⟨?_, ?_⟩
    · intro hz
      have := congrFun hz 0
      exact (by decide : (2 : Fin 7) - 0 ≠ 0) this
    · intro i
      have hi : i = 0 := Subsingleton.elim i 0
      rw [hi]; exact (by decide : isCbar7Closed ((2 : Fin 7) - 0))
  exact hI u v hu hv hadj

/-- Helper constructors for `Vec 2` and `Vec 3`. -/
def vec2 (a b : Fin 7) : Vec 2
  | ⟨0, _⟩ => a
  | ⟨1, _⟩ => b

def vec3 (a b c : Fin 7) : Vec 3
  | ⟨0, _⟩ => a
  | ⟨1, _⟩ => b
  | ⟨2, _⟩ => c

/-- **d = 2 Z_7-linear subspace counterexample:** `H₂ = span((1, 2)) ⊆ Z_7^2`
    avoids `B_0 = {0, 3, 4}^2 \ {0}` (and `{0, 1, 6}^2 \ {0}`), is independent in
    both `C_7^{⊠ 2}` and `Cay(Z_7, {3, 4})^{⊠ 2}`, yet is NOT independent in
    the full complement `Cbar_7^{⊠ 2}` because `(2, 4) = 2 • (1, 2) ∈ H₂`! -/
def genD2 : Vec 2 := vec2 1 2
def subspaceD2 : Vec 2 → Prop := lineSpan genD2

theorem subspaceD2_isZ7Subspace : IsZ7Subspace subspaceD2 := lineSpan_isZ7Subspace genD2

theorem subspaceD2_avoids_B0 : Avoids InB0 subspaceD2 :=
  (lineAvoidsB_iff inB0B_iff genD2).mp (by decide)

theorem subspaceD2_indep_step3 : IsIndep AdjStep3Pow subspaceD2 :=
  (isIndep_iff_avoids_of_addSubgroup (F := InB0) subspaceD2_isZ7Subspace.1).mpr subspaceD2_avoids_B0

theorem subspaceD2_indep_C7 : IsIndep AdjC7Pow subspaceD2 :=
  (z7Subspace_indep_step3_iff_C7 subspaceD2_isZ7Subspace).mp subspaceD2_indep_step3

theorem subspaceD2_not_indep_cbar7 : ¬ IsIndep AdjCbar7Pow subspaceD2 := by
  intro hI
  have h0 : subspaceD2 (vecZero 2) := subspaceD2_isZ7Subspace.1.1
  have h2 : subspaceD2 (vecSmul 2 genD2) := ⟨2, rfl⟩
  have hadj : AdjCbar7Pow (vecSmul 2 genD2) (vecZero 2) := by
    have hsub : vecSub (vecSmul 2 genD2) (vecZero 2) = vecSmul 2 genD2 := by
      funext i
      have h : ∀ x : Fin 7, x - 0 = x := by decide
      exact h _
    unfold AdjCbar7Pow
    rw [hsub]
    exact (inCbar7B_iff (vecSmul 2 genD2)).mp (by decide)
  exact hI (vecSmul 2 genD2) (vecZero 2) h2 h0 hadj

/-- **d = 3 `exp119` witness:** `H₃ = span((1, 2, 3)) ⊆ Z_7^3` IS independent in
    the full complement `Cbar_7^{⊠ 3}` (and hence avoids `B_0`), and its orthogonal
    complement `K₃ = H₃^⊥ = {u : u₀ + 2u₁ + 3u₂ = 0}` has exact cardinality `49`
    (so `ϑ(C_7)^3 / 49 ≈ 0.745251`, matching `exp119`'s `Φ_3 = 0.7453`). -/
def genD3 : Vec 3 := vec3 1 2 3
def subspaceD3 : Vec 3 → Prop := lineSpan genD3

theorem subspaceD3_isZ7Subspace : IsZ7Subspace subspaceD3 := lineSpan_isZ7Subspace genD3

theorem subspaceD3_avoids_Cbar7 : Avoids InCbar7Diff subspaceD3 :=
  (lineAvoidsB_iff inCbar7B_iff genD3).mp (by decide)

theorem subspaceD3_indep_Cbar7 : IsIndep AdjCbar7Pow subspaceD3 :=
  (isIndep_iff_avoids_of_addSubgroup (F := InCbar7Diff) subspaceD3_isZ7Subspace.1).mpr
    subspaceD3_avoids_Cbar7

theorem subspaceD3_indep_step3 : IsIndep AdjStep3Pow subspaceD3 :=
  isIndep_Cbar7Pow_imp_step3Pow subspaceD3 subspaceD3_indep_Cbar7

theorem subspaceD3_indep_C7 : IsIndep AdjC7Pow subspaceD3 :=
  (z7Subspace_indep_step3_iff_C7 subspaceD3_isZ7Subspace).mp subspaceD3_indep_step3

/-- Explicit enumeration of `K₃ = {u ∈ Z_7^3 : u₀ + 2u₁ + 3u₂ = 0}` via free `(u₁, u₂)`. -/
def orthoCountD3 : Nat :=
  ((List.finRange 7).flatMap fun a =>
    (List.finRange 7).flatMap fun b =>
      (List.finRange 7).filter fun c => (a + 2 * b + 3 * c) == 0).length

theorem orthoCountD3_eq_49 : orthoCountD3 = 49 := by decide

theorem orthoComp_subspaceD3_iff (u : Vec 3) :
    orthoComp subspaceD3 u ↔ u 0 + 2 * u 1 + 3 * u 2 = 0 := by
  have hdot : dot u genD3 = u 0 + 2 * u 1 + 3 * u 2 := by
    unfold dot genD3 vec3 finSum
    have h : ∀ x y z : Fin 7, x * 1 + (y * 2 + (z * 3 + 0)) = x + 2 * y + 3 * z := by decide
    exact h (u 0) (u 1) (u 2)
  constructor
  · intro h
    have h1 := h genD3 ⟨1, by
      funext i
      have hz : ∀ x : Fin 7, x = 1 * x := by decide
      exact hz (genD3 i)⟩
    rwa [hdot] at h1
  · rintro hz _ ⟨c, rfl⟩
    rw [dot_smul_right, hdot, hz]
    have h0 : ∀ x : Fin 7, x * 0 = 0 := by decide
    exact h0 c

/-- Explicit bijection `Fin 7 × Fin 7 ≃ {u : Vec 3 // orthoComp subspaceD3 u}`,
    certifying `|K₃| = 49` directly on the subtype (not only via list length). -/
def orthoCompD3Bij : Bijection (Fin 7 × Fin 7) {u : Vec 3 // orthoComp subspaceD3 u} where
  toFun p :=
    ⟨vec3 (-(2 * p.1 + 3 * p.2)) p.1 p.2, (orthoComp_subspaceD3_iff _).mpr (by
      have h : ∀ b c : Fin 7, -(2 * b + 3 * c) + 2 * b + 3 * c = 0 := by decide
      exact h p.1 p.2)⟩
  invFun u := (u.val 1, u.val 2)
  left_inv _ := rfl
  right_inv u := by
    apply Subtype.ext
    have h0 : u.val 0 + 2 * u.val 1 + 3 * u.val 2 = 0 := (orthoComp_subspaceD3_iff u.val).mp u.property
    have hsol : ∀ a b c : Fin 7, a + 2 * b + 3 * c = 0 → -(2 * b + 3 * c) = a := by decide
    funext i
    match i with
    | ⟨0, _⟩ => exact hsol (u.val 0) (u.val 1) (u.val 2) h0
    | ⟨1, _⟩ => rfl
    | ⟨2, _⟩ => rfl

/-- Normalized projective generators of ALL 1D subspaces in `Z_7^1`, `Z_7^2`, `Z_7^3`
    (first nonzero coordinate equal to `1`). -/
def projLinesD1 : List (Vec 1) := [fun _ => 1]

def projLinesD2 : List (Vec 2) :=
  vec2 0 1 :: (List.finRange 7).map (fun b => vec2 1 b)

def projLinesD3 : List (Vec 3) :=
  vec3 0 0 1 ::
  ((List.finRange 7).map (fun c => vec3 0 1 c)) ++
  ((List.finRange 7).flatMap (fun b => (List.finRange 7).map (fun c => vec3 1 b c)))

theorem projLinesD1_length : projLinesD1.length = 1 := by decide
theorem projLinesD2_length : projLinesD2.length = 8 := by decide
theorem projLinesD3_length : projLinesD3.length = 57 := by decide

/-- Completeness: every nonzero vector in `Z_7^2` lies in `lineSpan g` for some `g ∈ projLinesD2`. -/
theorem projLinesD2_complete (u : Vec 2) (hne : u ≠ vecZero 2) :
    ∃ g ∈ projLinesD2, lineSpan g u := by
  by_cases h0 : u 0 = 0
  · have h1 : u 1 ≠ 0 := by
      intro hz; apply hne; funext i
      cases i using Fin.cases with
      | zero => exact h0
      | succ j =>
        have hj : j = 0 := Subsingleton.elim j 0
        rw [hj]; exact hz
    refine ⟨vec2 0 1, by simp [projLinesD2], u 1, ?_⟩
    funext i
    cases i using Fin.cases with
    | zero =>
      simp only [vecSmul, vec2, h0]
      exact (by decide : ∀ x : Fin 7, 0 = x * 0) (u 1)
    | succ j =>
      have hj : j = 0 := Subsingleton.elim j 0
      rw [hj]; simp only [vecSmul, vec2]
      exact (by decide : ∀ x : Fin 7, x = x * 1) (u 1)
  · have hinv : ∃ inv : Fin 7, inv * u 0 = 1 :=
      (by decide : ∀ x : Fin 7, x ≠ 0 → ∃ y : Fin 7, y * x = 1) (u 0) h0
    rcases hinv with ⟨inv, hinv⟩
    refine ⟨vec2 1 (inv * u 1), ?_, u 0, ?_⟩
    · simp only [projLinesD2, List.mem_cons, List.mem_map, List.mem_finRange, true_and]
      right; exact ⟨inv * u 1, rfl⟩
    · funext i
      cases i using Fin.cases with
      | zero =>
        simp only [vecSmul, vec2]
        exact (by decide : ∀ x : Fin 7, x = x * 1) (u 0)
      | succ j =>
        have hj : j = 0 := Subsingleton.elim j 0
        rw [hj]
        change u 1 = u 0 * (inv * u 1)
        have hassoc : u 0 * (inv * u 1) = (inv * u 0) * u 1 :=
          (by decide : ∀ a b c : Fin 7, a * (b * c) = (b * a) * c) _ _ _
        rw [hassoc, hinv]
        exact (by decide : ∀ x : Fin 7, x = 1 * x) (u 1)

/-- Completeness: every nonzero vector in `Z_7^3` lies in `lineSpan g` for some `g ∈ projLinesD3`. -/
theorem projLinesD3_complete (u : Vec 3) (hne : u ≠ vecZero 3) :
    ∃ g ∈ projLinesD3, lineSpan g u := by
  by_cases h0 : u 0 = 0
  · by_cases h1 : u 1 = 0
    · have h2 : u 2 ≠ 0 := by
        intro hz; apply hne; funext i
        match i with
        | ⟨0, _⟩ => exact h0
        | ⟨1, _⟩ => exact h1
        | ⟨2, _⟩ => exact hz
      refine ⟨vec3 0 0 1, by simp [projLinesD3], u 2, ?_⟩
      funext i
      match i with
      | ⟨0, _⟩ => simp [vecSmul, vec3, h0]; exact (by decide : ∀ x : Fin 7, 0 = x * 0) _
      | ⟨1, _⟩ => simp [vecSmul, vec3, h1]; exact (by decide : ∀ x : Fin 7, 0 = x * 0) _
      | ⟨2, _⟩ => simp [vecSmul, vec3]; exact (by decide : ∀ x : Fin 7, x = x * 1) _
    · have hinv : ∃ inv : Fin 7, inv * u 1 = 1 :=
        (by decide : ∀ x : Fin 7, x ≠ 0 → ∃ y : Fin 7, y * x = 1) (u 1) h1
      rcases hinv with ⟨inv, hinv⟩
      refine ⟨vec3 0 1 (inv * u 2), ?_, u 1, ?_⟩
      · unfold projLinesD3
        apply List.mem_append_left
        apply List.mem_cons_of_mem
        rw [List.mem_map]
        exact ⟨inv * u 2, List.mem_finRange _, rfl⟩
      · funext i
        match i with
        | ⟨0, _⟩ => simp [vecSmul, vec3, h0]; exact (by decide : ∀ x : Fin 7, 0 = x * 0) _
        | ⟨1, _⟩ => simp [vecSmul, vec3]; exact (by decide : ∀ x : Fin 7, x = x * 1) _
        | ⟨2, _⟩ =>
          change u 2 = u 1 * (inv * u 2)
          have hassoc : u 1 * (inv * u 2) = (inv * u 1) * u 2 :=
            (by decide : ∀ a b c : Fin 7, a * (b * c) = (b * a) * c) _ _ _
          rw [hassoc, hinv]
          exact (by decide : ∀ x : Fin 7, x = 1 * x) _
  · have hinv : ∃ inv : Fin 7, inv * u 0 = 1 :=
      (by decide : ∀ x : Fin 7, x ≠ 0 → ∃ y : Fin 7, y * x = 1) (u 0) h0
    rcases hinv with ⟨inv, hinv⟩
    refine ⟨vec3 1 (inv * u 1) (inv * u 2), ?_, u 0, ?_⟩
    · unfold projLinesD3
      apply List.mem_append_right
      rw [List.mem_flatMap]
      refine ⟨inv * u 1, List.mem_finRange _, ?_⟩
      rw [List.mem_map]
      exact ⟨inv * u 2, List.mem_finRange _, rfl⟩
    · funext i
      match i with
      | ⟨0, _⟩ => simp [vecSmul, vec3]; exact (by decide : ∀ x : Fin 7, x = x * 1) _
      | ⟨1, _⟩ =>
        change u 1 = u 0 * (inv * u 1)
        have hassoc : u 0 * (inv * u 1) = (inv * u 0) * u 1 :=
          (by decide : ∀ a b c : Fin 7, a * (b * c) = (b * a) * c) _ _ _
        rw [hassoc, hinv]
        exact (by decide : ∀ x : Fin 7, x = 1 * x) _
      | ⟨2, _⟩ =>
        change u 2 = u 0 * (inv * u 2)
        have hassoc : u 0 * (inv * u 2) = (inv * u 0) * u 2 :=
          (by decide : ∀ a b c : Fin 7, a * (b * c) = (b * a) * c) _ _ _
        rw [hassoc, hinv]
        exact (by decide : ∀ x : Fin 7, x = 1 * x) _

/-- Exact 1D-subspace census counts for `d = 1, 2, 3`. -/
theorem census_D1_counts :
    (projLinesD1.filter (lineAvoidsB 1 (inB0B 1))).length = 0 ∧
    (projLinesD1.filter (lineAvoidsB 1 (inC7B 1))).length = 0 ∧
    (projLinesD1.filter (lineAvoidsB 1 (inCbar7B 1))).length = 0 := by decide

theorem census_D2_counts :
    (projLinesD2.filter (lineAvoidsB 2 (inB0B 2))).length = 4 ∧
    (projLinesD2.filter (lineAvoidsB 2 (inC7B 2))).length = 4 ∧
    (projLinesD2.filter (lineAvoidsB 2 (inCbar7B 2))).length = 0 := by decide

theorem census_D3_counts :
    (projLinesD3.filter (lineAvoidsB 3 (inB0B 3))).length = 44 ∧
    (projLinesD3.filter (lineAvoidsB 3 (inC7B 3))).length = 44 ∧
    (projLinesD3.filter (lineAvoidsB 3 (inCbar7B 3))).length = 8 := by decide

/-- No 1D subspace of `Z_7^2` is independent in `Cbar_7^{⊠ 2}`. -/
theorem no_line_indep_cbar7_D2 (g : Vec 2) (hg : g ∈ projLinesD2) :
    ¬ IsIndep AdjCbar7Pow (lineSpan g) := by
  intro hI
  have hA := (isIndep_iff_avoids_of_addSubgroup (F := InCbar7Diff) (lineSpan_isZ7Subspace g).1).mp hI
  have hb := (lineAvoidsB_iff inCbar7B_iff g).mpr hA
  have hall : projLinesD2.all (fun v => !(lineAvoidsB 2 (inCbar7B 2) v)) = true := by decide
  rw [List.all_eq_true] at hall
  have hn := hall g hg
  rw [hb] at hn; cases hn

end DualSubspaceMul3
