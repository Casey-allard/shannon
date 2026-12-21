/-
  Pod 5 · worker qd-p5-w21 · task "povm_gram_checker"

  Self-contained pure-Lean-4.32.2 (Init only) formalization of an exact
  rational POVM / Gram certificate checker and its soundness semantics.

  Real rational data:  B : Mat d N is the factor with columns w_i, and
  G : Mat N N is accepted when G = B^T B, all conflict-edge Gram entries
  are zero, and the rank-one effects w_i w_i^T sum to the identity.

  Complex rational data: Cpx = Rat x Rat with conjugation; B : CMat d N,
  G accepted when G = B^H B = (conj(B k i) * B k j), conflict-edge entries
  vanish, and the effects w_i w_i^H sum to the identity.

  Theorems below prove that acceptance implies a valid rank-one POVM code,
  and separately prove the Gram orthogonality implication
  (zero vector inner product => zero trace of the product of effects).
-/

import Init

namespace Pod5

/-! ## 1. Exact rational summation over `Fin n` -/

/-- Left-to-right sum of a `Fin n`-indexed rational family. -/
def rsum : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => f 0 + rsum n (fun i => f i.succ)

@[simp] theorem rsum_zero (n : Nat) : rsum n (fun _ => (0 : Rat)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [rsum, ih, Rat.add_zero]

theorem rsum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    rsum n f = rsum n g := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [rsum, h 0, ih (fun i => h i.succ)]

theorem rsum_add {n : Nat} (f g : Fin n → Rat) :
    rsum n (fun i => f i + g i) = rsum n f + rsum n g := by
  induction n with
  | zero => simp [rsum, Rat.add_zero]
  | succ n ih =>
    simp only [rsum, ih]
    grind

theorem rsum_mul_right {n : Nat} (f : Fin n → Rat) (a : Rat) :
    rsum n (fun i => f i * a) = rsum n f * a := by
  induction n with
  | zero => simp [rsum]
  | succ n ih =>
    simp only [rsum, ih, Rat.add_mul]

theorem rsum_mul_left {n : Nat} (f : Fin n → Rat) (a : Rat) :
    rsum n (fun i => a * f i) = a * rsum n f := by
  induction n with
  | zero => simp [rsum]
  | succ n ih =>
    simp only [rsum, ih, Rat.mul_add]

/-! ## 2. Real rational matrices, effects, and Gram factorizations -/

abbrev Mat (r c : Nat) := Fin r → Fin c → Rat

def outer {d : Nat} (u v : Fin d → Rat) : Mat d d :=
  fun r c => u r * v c

/-- Rank-one effect `w w^T`. -/
def effect {d : Nat} (w : Fin d → Rat) : Mat d d := outer w w

def dot {d : Nat} (u v : Fin d → Rat) : Rat :=
  rsum d (fun k => u k * v k)

def matMul {r k c : Nat} (A : Mat r k) (B : Mat k c) : Mat r c :=
  fun i j => rsum k (fun t => A i t * B t j)

def matTrace {d : Nat} (A : Mat d d) : Rat :=
  rsum d (fun i => A i i)

def matId (d : Nat) : Mat d d :=
  fun i j => if i = j then (1 : Rat) else 0

/-- Exact Gram matrix `B^T B` of an integer-dimensional factor
`B : Fin d → Fin N → Rat`; its `i`-th column is the weight vector `w_i`. -/
def gramB {d N : Nat} (B : Mat d N) : Mat N N :=
  fun i j => rsum d (fun k => B k i * B k j)

def col {d N : Nat} (B : Mat d N) (i : Fin N) : Fin d → Rat :=
  fun k => B k i

def effectB {d N : Nat} (B : Mat d N) (i : Fin N) : Mat d d :=
  effect (col B i)

/-! ### Real Gram orthogonality -/

theorem dot_comm {d : Nat} (u v : Fin d → Rat) : dot u v = dot v u := by
  unfold dot
  exact rsum_congr (fun i => Rat.mul_comm (u i) (v i))

/-- Algebraic trace identity: `Tr((u u^T)(v v^T)) = (u·v)(v·u)`. -/
theorem trace_mul_outer_eq_dot_mul {d : Nat} (u v : Fin d → Rat) :
    matTrace (matMul (outer u u) (outer v v)) = dot u v * dot v u := by
  unfold matTrace matMul outer dot
  calc
    rsum d (fun i => rsum d (fun k => (u i * u k) * (v k * v i)))
        = rsum d (fun i => rsum d (fun k => (u i * v i) * (u k * v k))) := by
          apply rsum_congr
          intro i
          apply rsum_congr
          intro k
          grind
    _ = rsum d (fun i => (u i * v i) * rsum d (fun k => u k * v k)) := by
          apply rsum_congr
          intro i
          exact rsum_mul_left (fun k => u k * v k) (u i * v i)
    _ = rsum d (fun i => u i * v i) * rsum d (fun k => u k * v k) := by
          exact rsum_mul_right (fun i => u i * v i) (rsum d (fun k => u k * v k))
    _ = rsum d (fun i => u i * v i) * rsum d (fun k => v k * u k) := by
          apply congrArg (fun z => rsum d (fun i => u i * v i) * z)
          apply rsum_congr
          intro k
          exact Rat.mul_comm (u k) (v k)

/-- Gram orthogonality implication over `Rat`: if `u · v = 0`, then the
rank-one effects `u u^T` and `v v^T` have zero Hilbert–Schmidt inner product. -/
theorem trace_effect_orthogonal {d : Nat} (u v : Fin d → Rat) (h : dot u v = 0) :
    matTrace (matMul (effect u) (effect v)) = 0 := by
  unfold effect
  rw [trace_mul_outer_eq_dot_mul, h]
  exact Rat.zero_mul _

/-! ## 3. Complex-rational scalar arithmetic (`Rat × Rat`) -/

/-- Complex rationals represented by real and imaginary rational parts. -/
structure Cpx where
  re : Rat
  im : Rat
deriving DecidableEq, Repr

instance : Add Cpx := ⟨fun a b => ⟨a.re + b.re, a.im + b.im⟩⟩
instance : Mul Cpx := ⟨fun a b =>
  ⟨a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re⟩⟩
instance : Neg Cpx := ⟨fun a => ⟨-a.re, -a.im⟩⟩
instance : Zero Cpx := ⟨⟨0, 0⟩⟩
instance : One Cpx := ⟨⟨1, 0⟩⟩

@[simp] theorem Cpx.add_re (a b : Cpx) : (a + b).re = a.re + b.re := rfl
@[simp] theorem Cpx.add_im (a b : Cpx) : (a + b).im = a.im + b.im := rfl
@[simp] theorem Cpx.mul_re (a b : Cpx) :
    (a * b).re = a.re * b.re - a.im * b.im := rfl
@[simp] theorem Cpx.mul_im (a b : Cpx) :
    (a * b).im = a.re * b.im + a.im * b.re := rfl
@[simp] theorem Cpx.zero_re : (0 : Cpx).re = 0 := rfl
@[simp] theorem Cpx.zero_im : (0 : Cpx).im = 0 := rfl
@[simp] theorem Cpx.one_re : (1 : Cpx).re = 1 := rfl
@[simp] theorem Cpx.one_im : (1 : Cpx).im = 0 := rfl

theorem Cpx.ext' {a b : Cpx} (hr : a.re = b.re) (hi : a.im = b.im) : a = b := by
  cases a
  cases b
  simp_all

theorem Cpx.add_comm (a b : Cpx) : a + b = b + a := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.add_assoc (a b c : Cpx) : a + b + c = a + (b + c) := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.add_four (a b c d : Cpx) :
    (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Cpx.add_assoc, ← Cpx.add_assoc b c d, Cpx.add_comm b c,
      Cpx.add_assoc c b d, ← Cpx.add_assoc a c (b + d)]

theorem Cpx.add_zero (a : Cpx) : a + 0 = a := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.mul_comm (a b : Cpx) : a * b = b * a := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.mul_assoc (a b c : Cpx) : a * b * c = a * (b * c) := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.mul_zero (a : Cpx) : a * 0 = 0 := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.zero_mul (a : Cpx) : 0 * a = 0 := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.mul_add (a b c : Cpx) : a * (b + c) = a * b + a * c := by
  apply Cpx.ext' <;> simp <;> grind

theorem Cpx.add_mul (a b c : Cpx) : (a + b) * c = a * c + b * c := by
  apply Cpx.ext' <;> simp <;> grind

/-- Complex conjugation on rational pairs. -/
def Cconj (a : Cpx) : Cpx := ⟨a.re, -a.im⟩

@[simp] theorem Cconj_re (a : Cpx) : (Cconj a).re = a.re := rfl
@[simp] theorem Cconj_im (a : Cpx) : (Cconj a).im = -a.im := rfl

/-! ### Complex summation and finite matrices -/

def csum : (n : Nat) → (Fin n → Cpx) → Cpx
  | 0, _ => 0
  | n + 1, f => f 0 + csum n (fun i => f i.succ)

@[simp] theorem csum_zero (n : Nat) : csum n (fun _ => (0 : Cpx)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [csum, ih, Cpx.add_zero]

theorem csum_congr {n : Nat} {f g : Fin n → Cpx} (h : ∀ i, f i = g i) :
    csum n f = csum n g := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [csum, h 0, ih (fun i => h i.succ)]

theorem csum_add {n : Nat} (f g : Fin n → Cpx) :
    csum n (fun i => f i + g i) = csum n f + csum n g := by
  induction n with
  | zero => simp [csum, Cpx.add_zero]
  | succ n ih =>
    simp only [csum, ih]
    exact Cpx.add_four (f 0) (g 0)
      (csum n (fun i => f i.succ)) (csum n (fun i => g i.succ))

theorem csum_mul_right {n : Nat} (f : Fin n → Cpx) (a : Cpx) :
    csum n (fun i => f i * a) = csum n f * a := by
  induction n with
  | zero => simp [csum, Cpx.zero_mul]
  | succ n ih =>
    simp only [csum, ih, Cpx.add_mul]

theorem csum_mul_left {n : Nat} (f : Fin n → Cpx) (a : Cpx) :
    csum n (fun i => a * f i) = a * csum n f := by
  induction n with
  | zero => simp [csum, Cpx.mul_zero]
  | succ n ih =>
    simp only [csum, ih, Cpx.mul_add]

abbrev CMat (r c : Nat) := Fin r → Fin c → Cpx

/-- Hermitian inner product `u† v`. -/
def cdot {d : Nat} (u v : Fin d → Cpx) : Cpx :=
  csum d (fun k => Cconj (u k) * v k)

/-- Complex outer product `u v†`. -/
def couter {d : Nat} (u v : Fin d → Cpx) : CMat d d :=
  fun r c => u r * Cconj (v c)

/-- Rank-one Hermitian effect `w w†`. -/
def ceffect {d : Nat} (w : Fin d → Cpx) : CMat d d := couter w w

def cmatMul {r k c : Nat} (A : CMat r k) (B : CMat k c) : CMat r c :=
  fun i j => csum k (fun t => A i t * B t j)

def ctrace {d : Nat} (A : CMat d d) : Cpx := csum d (fun i => A i i)

/-- Gram matrix `B† B` of a complex-rational factor `B : CMat d N`. -/
def cgramB {d N : Nat} (B : CMat d N) : CMat N N :=
  fun i j => cdot (fun k => B k i) (fun k => B k j)

def ccol {d N : Nat} (B : CMat d N) (i : Fin N) : Fin d → Cpx :=
  fun k => B k i

def ceffectB {d N : Nat} (B : CMat d N) (i : Fin N) : CMat d d :=
  ceffect (ccol B i)

/-! ### Complex Gram orthogonality -/

theorem Cpx.four_swap (a b c d : Cpx) :
    (a * b) * (c * d) = (a * d) * (b * c) := by
  apply Cpx.ext' <;> simp <;> grind

/-- Algebraic trace identity over complex rationals:
`Tr((u u†)(v v†)) = (v†u)(u†v)`. -/
theorem ctrace_ceffect_mul {d : Nat} (u v : Fin d → Cpx) :
    ctrace (cmatMul (ceffect u) (ceffect v)) = cdot v u * cdot u v := by
  unfold ctrace cmatMul ceffect couter cdot
  calc
    csum d (fun i => csum d (fun k => (u i * Cconj (u k)) * (v k * Cconj (v i))))
        = csum d (fun i => csum d (fun k =>
            (u i * Cconj (v i)) * (Cconj (u k) * v k))) := by
          apply csum_congr
          intro i
          apply csum_congr
          intro k
          exact Cpx.four_swap (u i) (Cconj (u k)) (v k) (Cconj (v i))
    _ = csum d (fun i => (u i * Cconj (v i)) *
            csum d (fun k => Cconj (u k) * v k)) := by
          apply csum_congr
          intro i
          exact csum_mul_left (fun k => Cconj (u k) * v k)
            (u i * Cconj (v i))
    _ = csum d (fun i => u i * Cconj (v i)) *
          csum d (fun k => Cconj (u k) * v k) := by
          exact csum_mul_right (fun i => u i * Cconj (v i))
            (csum d (fun k => Cconj (u k) * v k))
    _ = csum d (fun i => Cconj (v i) * u i) *
          csum d (fun k => Cconj (u k) * v k) := by
          apply congrArg (fun z => z * csum d (fun k => Cconj (u k) * v k))
          apply csum_congr
          intro i
          exact Cpx.mul_comm (u i) (Cconj (v i))

/-- Gram orthogonality implication over complex rational pairs: if
`u†v = 0`, then `Tr((u u†)(v v†)) = 0`. -/
theorem ctrace_ceffect_mul_zero {d : Nat} (u v : Fin d → Cpx)
    (h : cdot u v = 0) :
    ctrace (cmatMul (ceffect u) (ceffect v)) = 0 := by
  rw [ctrace_ceffect_mul, h]
  exact Cpx.mul_zero (cdot v u)

/-! ## 4. `C7 ⊠ C7` conflict edges and finite message/site layouts -/

/-- Adjacency in the 7-cycle on `Fin 7` (computable Boolean form). -/
def adj7B (a b : Fin 7) : Bool :=
  decide (((a.val + 1) % 7 = b.val) ∨ ((b.val + 1) % 7 = a.val))

/-- Adjacency in the strong product `C7 ⊠ C7`:
distinct vertices that agree or are `C7`-adjacent in both coordinates. -/
def adj7x2B (u v : Fin 7 × Fin 7) : Bool :=
  (!decide (u = v)) &&
  ((decide (u.1 = v.1) || adj7B u.1 v.1) &&
   (decide (u.2 = v.2) || adj7B u.2 v.2))

/-- A finite sent-receive layout: `N` indexed effects, each carrying a
message label in `Fin m` and a site in the 49 vertices of `C7 ⊠ C7`. -/
structure Layout (m N : Nat) where
  msg : Fin N → Fin m
  site : Fin N → Fin 7 × Fin 7

/-- Conflict edge: distinct messages and adjacent sites in `C7 ⊠ C7`. -/
def conflictB {m N : Nat} (L : Layout m N) (i j : Fin N) : Bool :=
  (!decide (L.msg i = L.msg j)) && adj7x2B (L.site i) (L.site j)

/-- Universal Boolean quantification over `Fin n` (computable). -/
def allFin : (n : Nat) → (Fin n → Bool) → Bool
  | 0, _ => true
  | n + 1, p => p 0 && allFin n (fun i => p i.succ)

theorem allFin_sound {n : Nat} {p : Fin n → Bool} (h : allFin n p = true) :
    ∀ i : Fin n, p i = true := by
  induction n with
  | zero => intro i; exact Fin.elim0 i
  | succ n ih =>
    intro i
    rw [allFin] at h
    rw [Bool.and_eq_true] at h
    cases i using Fin.cases with
    | zero => exact h.1
    | succ j => exact ih h.2 j

/-! ## 5. Exact real-rational POVM/Gram checker and soundness -/

/-- The exact Boolean checker. It accepts rational data `(B, G)` when
(1) `G = B^T B` entrywise, (2) every conflict-edge entry `G i j` is zero,
(3) the entries of `Σ_i w_i w_i^T` equal the identity matrix. -/
def checkReal (m N d : Nat) (L : Layout m N) (B : Mat d N) (G : Mat N N) : Bool :=
  (allFin N (fun i => allFin N (fun j => decide (G i j = gramB B i j)))) &&
  (allFin N (fun i => allFin N (fun j =>
      if conflictB L i j then decide (G i j = 0) else true))) &&
  (allFin d (fun r => allFin d (fun c =>
      decide (rsum N (fun i => effectB B i r c) =
        (if r = c then (1 : Rat) else 0)))))

theorem checkReal_gram {m N d : Nat} {L : Layout m N} {B : Mat d N} {G : Mat N N}
    (h : checkReal m N d L B G = true) : G = gramB B := by
  simp only [checkReal, Bool.and_eq_true] at h
  rcases h with ⟨⟨hG, _⟩, _⟩
  funext i j
  exact of_decide_eq_true (allFin_sound (allFin_sound hG i) j)

theorem checkReal_conflict_zero {m N d : Nat} {L : Layout m N} {B : Mat d N}
    {G : Mat N N} (h : checkReal m N d L B G = true) {i j : Fin N}
    (hc : conflictB L i j = true) : G i j = 0 := by
  simp only [checkReal, Bool.and_eq_true] at h
  rcases h with ⟨⟨_, hO⟩, _⟩
  have hval := allFin_sound (allFin_sound hO i) j
  rw [hc] at hval
  exact of_decide_eq_true hval

theorem checkReal_complete {m N d : Nat} {L : Layout m N} {B : Mat d N}
    {G : Mat N N} (h : checkReal m N d L B G = true) (r c : Fin d) :
    rsum N (fun i => effectB B i r c) = (if r = c then (1 : Rat) else 0) := by
  simp only [checkReal, Bool.and_eq_true] at h
  rcases h with ⟨_, hC⟩
  exact of_decide_eq_true (allFin_sound (allFin_sound hC r) c)

/-- Semantic validity of a real rank-one POVM code on a layout. -/
def IsValidRealPOVM (m N d : Nat) (L : Layout m N)
    (E : Fin N → Mat d d) : Prop :=
  (∀ i : Fin N, ∃ w : Fin d → Rat, E i = outer w w) ∧
  (∀ r c : Fin d, rsum N (fun i => E i r c) =
      (if r = c then (1 : Rat) else 0)) ∧
  (∀ i j : Fin N, conflictB L i j = true →
      matTrace (matMul (E i) (E j)) = 0)

/-- Soundness of the exact rational checker: accepted data yield a valid
rank-one POVM code with effects `w_i w_i^T` where `w_i` is column `i` of `B`. -/
theorem checkReal_sound {m N d : Nat} {L : Layout m N} {B : Mat d N} {G : Mat N N}
    (h : checkReal m N d L B G = true) :
    IsValidRealPOVM m N d L (effectB B) := by
  refine ⟨?_, ?_, ?_⟩
  · intro i
    exact ⟨col B i, rfl⟩
  · intro r c
    exact checkReal_complete h r c
  · intro i j hc
    have hG := checkReal_conflict_zero h hc
    have hEq := congrFun (congrFun (checkReal_gram h) i) j
    have hdot : dot (col B i) (col B j) = 0 := by
      have hgram : gramB B i j = 0 := by
        rw [← hEq, hG]
      simpa [gramB, dot, col] using hgram
    exact trace_effect_orthogonal (col B i) (col B j) hdot

/-- Direct checker corollary: zero conflict Gram entry implies zero
Hilbert–Schmidt inner product of the corresponding effects. -/
theorem checkReal_conflict_trace_zero {m N d : Nat} {L : Layout m N}
    {B : Mat d N} {G : Mat N N} (h : checkReal m N d L B G = true)
    {i j : Fin N} (hc : conflictB L i j = true) :
    matTrace (matMul (effectB B i) (effectB B j)) = 0 := by
  exact checkReal_sound h |>.2.2 i j hc

/-! ## 6. Exact complex-rational POVM/Gram checker and soundness -/

/-- The complex-rational checker: `G = B† B`, conflict-edge Gram entries
vanish, and the rank-one Hermitian effects `w_i w_i†` sum to the identity. -/
def checkComplex (m N d : Nat) (L : Layout m N) (B : CMat d N) (G : CMat N N) : Bool :=
  (allFin N (fun i => allFin N (fun j => decide (G i j = cgramB B i j)))) &&
  (allFin N (fun i => allFin N (fun j =>
      if conflictB L i j then decide (G i j = (0 : Cpx)) else true))) &&
  (allFin d (fun r => allFin d (fun c =>
      decide (csum N (fun i => ceffectB B i r c) =
        (if r = c then (1 : Cpx) else 0)))))

theorem checkComplex_gram {m N d : Nat} {L : Layout m N} {B : CMat d N}
    {G : CMat N N} (h : checkComplex m N d L B G = true) : G = cgramB B := by
  simp only [checkComplex, Bool.and_eq_true] at h
  rcases h with ⟨⟨hG, _⟩, _⟩
  funext i j
  exact of_decide_eq_true (allFin_sound (allFin_sound hG i) j)

theorem checkComplex_conflict_zero {m N d : Nat} {L : Layout m N} {B : CMat d N}
    {G : CMat N N} (h : checkComplex m N d L B G = true) {i j : Fin N}
    (hc : conflictB L i j = true) : G i j = (0 : Cpx) := by
  simp only [checkComplex, Bool.and_eq_true] at h
  rcases h with ⟨⟨_, hO⟩, _⟩
  have hval := allFin_sound (allFin_sound hO i) j
  rw [hc] at hval
  exact of_decide_eq_true hval

theorem checkComplex_complete {m N d : Nat} {L : Layout m N} {B : CMat d N}
    {G : CMat N N} (h : checkComplex m N d L B G = true) (r c : Fin d) :
    csum N (fun i => ceffectB B i r c) = (if r = c then (1 : Cpx) else 0) := by
  simp only [checkComplex, Bool.and_eq_true] at h
  rcases h with ⟨_, hC⟩
  exact of_decide_eq_true (allFin_sound (allFin_sound hC r) c)

/-- Semantic validity of a complex rank-one POVM code on a layout. -/
def IsValidComplexPOVM (m N d : Nat) (L : Layout m N)
    (E : Fin N → CMat d d) : Prop :=
  (∀ i : Fin N, ∃ w : Fin d → Cpx, E i = ceffect w) ∧
  (∀ r c : Fin d, csum N (fun i => E i r c) =
      (if r = c then (1 : Cpx) else 0)) ∧
  (∀ i j : Fin N, conflictB L i j = true →
      ctrace (cmatMul (E i) (E j)) = 0)

/-- Soundness of the complex-rational checker: accepted Hermitian
factor/Gram data yield a valid rank-one POVM code. -/
theorem checkComplex_sound {m N d : Nat} {L : Layout m N} {B : CMat d N}
    {G : CMat N N} (h : checkComplex m N d L B G = true) :
    IsValidComplexPOVM m N d L (ceffectB B) := by
  refine ⟨?_, ?_, ?_⟩
  · intro i
    exact ⟨ccol B i, rfl⟩
  · intro r c
    exact checkComplex_complete h r c
  · intro i j hc
    have hG := checkComplex_conflict_zero h hc
    have hEq := congrFun (congrFun (checkComplex_gram h) i) j
    have hdot : cdot (ccol B i) (ccol B j) = 0 := by
      have hgram : cgramB B i j = 0 := by
        rw [← hEq, hG]
      simpa [cgramB, cdot, ccol] using hgram
    exact ctrace_ceffect_mul_zero (ccol B i) (ccol B j) hdot

/-- Direct complex checker corollary: zero conflict Gram entry implies zero
Hilbert–Schmidt inner product of the corresponding effects. -/
theorem checkComplex_conflict_trace_zero {m N d : Nat} {L : Layout m N}
    {B : CMat d N} {G : CMat N N} (h : checkComplex m N d L B G = true)
    {i j : Fin N} (hc : conflictB L i j = true) :
    ctrace (cmatMul (ceffectB B i) (ceffectB B j)) = 0 := by
  exact checkComplex_sound h |>.2.2 i j hc

/-! ## 7. Concrete rational toy example

Two messages, two sites per message, local dimension 4, with the four
effects the rank-one projectors onto the standard basis. The layout has
sites `(0,0)` and `(1,0)` in `C7 ⊠ C7` (adjacent in the first coordinate).
Indices `0,1` carry message 0 and indices `2,3` carry message 1.
The matrix `B` and the Gram matrix `G = B^T B` are both the 4×4 identity.
-/

def toyLayout : Layout 2 4 :=
  { msg := fun i => if i.val < 2 then (0 : Fin 2) else 1
    site := fun i =>
      if i.val % 2 = 0 then ((0 : Fin 7), (0 : Fin 7)) else (1, 0) }

def toyB : Mat 4 4 := fun k i => if k = i then 1 else 0

def toyG : Mat 4 4 := fun i j => if i = j then 1 else 0

/-- The concrete rational toy passes the exact real checker. -/
theorem toy_check : checkReal 2 4 4 toyLayout toyB toyG = true := by
  simp [checkReal, allFin, gramB, effectB, effect, outer, col, rsum,
    toyLayout, toyB, toyG, conflictB, adj7x2B, adj7B,
    Rat.mul_one, Rat.mul_zero, Rat.add_zero, Rat.zero_add]

/-- The toy's checker acceptance instantiates the soundness theorem and
gives an actual valid rank-one POVM code. -/
theorem toy_code :
    IsValidRealPOVM 2 4 4 toyLayout (effectB toyB) :=
  checkReal_sound toy_check

/-- `decide`-checked conflict combinatorics of the toy layout:
cross-message sites `(0,0)` and `(1,0)` are adjacent (`true`), while the
same-site cross-message pair is not an adjacency edge (`false`). -/
theorem toy_conflict_true : conflictB toyLayout 0 3 = true := by decide
theorem toy_conflict_false : conflictB toyLayout 0 2 = false := by decide

end Pod5

/-! ## 8. Kernel axiom receipts -/

#print axioms Pod5.rsum_zero
#print axioms Pod5.rsum_congr
#print axioms Pod5.rsum_add
#print axioms Pod5.rsum_mul_right
#print axioms Pod5.rsum_mul_left
#print axioms Pod5.dot_comm
#print axioms Pod5.trace_mul_outer_eq_dot_mul
#print axioms Pod5.trace_effect_orthogonal
#print axioms Pod5.Cpx.add_re
#print axioms Pod5.Cpx.add_im
#print axioms Pod5.Cpx.mul_re
#print axioms Pod5.Cpx.mul_im
#print axioms Pod5.Cpx.zero_re
#print axioms Pod5.Cpx.zero_im
#print axioms Pod5.Cpx.one_re
#print axioms Pod5.Cpx.one_im
#print axioms Pod5.Cpx.ext'
#print axioms Pod5.Cpx.add_comm
#print axioms Pod5.Cpx.add_assoc
#print axioms Pod5.Cpx.add_four
#print axioms Pod5.Cpx.add_zero
#print axioms Pod5.Cpx.mul_comm
#print axioms Pod5.Cpx.mul_assoc
#print axioms Pod5.Cpx.mul_zero
#print axioms Pod5.Cpx.zero_mul
#print axioms Pod5.Cpx.mul_add
#print axioms Pod5.Cpx.add_mul
#print axioms Pod5.Cconj_re
#print axioms Pod5.Cconj_im
#print axioms Pod5.csum_zero
#print axioms Pod5.csum_congr
#print axioms Pod5.csum_add
#print axioms Pod5.csum_mul_right
#print axioms Pod5.csum_mul_left
#print axioms Pod5.Cpx.four_swap
#print axioms Pod5.ctrace_ceffect_mul
#print axioms Pod5.ctrace_ceffect_mul_zero
#print axioms Pod5.allFin_sound
#print axioms Pod5.checkReal_gram
#print axioms Pod5.checkReal_conflict_zero
#print axioms Pod5.checkReal_complete
#print axioms Pod5.checkReal_sound
#print axioms Pod5.checkReal_conflict_trace_zero
#print axioms Pod5.checkComplex_gram
#print axioms Pod5.checkComplex_conflict_zero
#print axioms Pod5.checkComplex_complete
#print axioms Pod5.checkComplex_sound
#print axioms Pod5.checkComplex_conflict_trace_zero
#print axioms Pod5.toy_check
#print axioms Pod5.toy_code
#print axioms Pod5.toy_conflict_true
#print axioms Pod5.toy_conflict_false
