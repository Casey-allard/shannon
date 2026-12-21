import Init

set_option linter.unusedVariables false
set_option linter.unusedSectionVars false

namespace Pod5

/-! ## Finite sums over `Fin n` -/

/-- Finite sum of `f : Fin n → K`, defined by recursion on `n`. -/
def fsum {K : Type} [Add K] [Zero K] : (n : Nat) → (Fin n → K) → K
  | 0, _ => 0
  | n + 1, f => f ⟨0, Nat.zero_lt_succ n⟩ + fsum n (fun i => f i.succ)

@[simp] theorem fsum_zero {K : Type} [Add K] [Zero K] (f : Fin 0 → K) :
    fsum 0 f = 0 := rfl

@[simp] theorem fsum_succ {K : Type} [Add K] [Zero K] {n : Nat}
    (f : Fin (n + 1) → K) :
    fsum (n + 1) f = f ⟨0, Nat.zero_lt_succ n⟩ + fsum n (fun i => f i.succ) := rfl

section OrderedField

variable {K : Type} [Lean.Grind.Field K] [LE K] [LT K]
  [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]

theorem fsum_congr {n : Nat} {f g : Fin n → K} (h : ∀ i, f i = g i) :
    fsum n f = fsum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [fsum_succ]
    rw [h ⟨0, Nat.zero_lt_succ n⟩, ih (fun i => h i.succ)]

theorem fsum_add {n : Nat} (f g : Fin n → K) :
    fsum n (fun i => f i + g i) = fsum n f + fsum n g := by
  induction n with
  | zero =>
    show (0 : K) = 0 + 0
    grind
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    grind

theorem fsum_const_zero (n : Nat) : fsum n (fun _ : Fin n => (0 : K)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    exact Lean.Grind.AddCommMonoid.add_zero 0

theorem fsum_neg {n : Nat} (f : Fin n → K) :
    fsum n (fun i => - f i) = - fsum n f := by
  induction n with
  | zero =>
    show (0 : K) = - 0
    grind
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    grind

theorem fsum_sub {n : Nat} (f g : Fin n → K) :
    fsum n (fun i => f i - g i) = fsum n f - fsum n g := by
  induction n with
  | zero =>
    show (0 : K) = 0 - 0
    grind
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    grind

theorem fsum_mul_left {n : Nat} (c : K) (f : Fin n → K) :
    fsum n (fun i => c * f i) = c * fsum n f := by
  induction n with
  | zero =>
    show (0 : K) = c * 0
    grind
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    grind

theorem fsum_mul_right {n : Nat} (f : Fin n → K) (c : K) :
    fsum n (fun i => f i * c) = fsum n f * c := by
  induction n with
  | zero =>
    show (0 : K) = 0 * c
    grind
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih]
    grind

theorem fsum_swap {n k : Nat} (g : Fin n → Fin k → K) :
    fsum n (fun i => fsum k (fun j => g i j)) =
      fsum k (fun j => fsum n (fun i => g i j)) := by
  induction n with
  | zero =>
    exact (fsum_const_zero k).symm
  | succ n ih =>
    simp only [fsum_succ]
    rw [ih (fun i j => g i.succ j), ← fsum_add]

theorem fsum_nonneg {n : Nat} {f : Fin n → K} (h : ∀ i, 0 ≤ f i) :
    0 ≤ fsum n f := by
  induction n with
  | zero => exact Std.IsPreorder.le_refl 0
  | succ n ih =>
    simp only [fsum_succ]
    have h0 : 0 ≤ f ⟨0, Nat.zero_lt_succ n⟩ := h _
    have hr : 0 ≤ fsum n (fun i => f i.succ) := ih (fun i => h i.succ)
    have hh := Lean.Grind.OrderedAdd.add_le_add h0 hr
    rw [Lean.Grind.AddCommMonoid.zero_add] at hh
    exact hh

/-! ## Matrices, quadratic forms, trace pairing, PSD predicates -/

/-- Square `n × n` matrices over `K`, as functions on `Fin n × Fin n`. -/
abbrev Mat (K : Type) (n : Nat) := Fin n → Fin n → K

/-- Affine moment-matrix family `M(x) = M0 + Σ_t x_t M_t`. -/
def affineMat {K : Type} [Add K] [Zero K] [Mul K] {n m : Nat}
    (M0 : Mat K n) (Mi : Fin m → Mat K n) (x : Fin m → K) : Mat K n :=
  fun i j => M0 i j + fsum m (fun t => x t * Mi t i j)

/-- Quadratic form `vᵀ M v`. -/
def qform {K : Type} [Add K] [Zero K] [Mul K] {n : Nat}
    (M : Mat K n) (v : Fin n → K) : K :=
  fsum n (fun i => fsum n (fun j => v i * M i j * v j))

/-- Trace pairing `⟨Y, M⟩ = Σ_{i,j} Y_{ij} M_{ij}`.  For symmetric `Y`
(Gram matrices are symmetric) this is `trace(Y M)`. -/
def tracePair {K : Type} [Add K] [Zero K] [Mul K] {n : Nat}
    (Y M : Mat K n) : K :=
  fsum n (fun i => fsum n (fun j => Y i j * M i j))

/-- Matrix product `(A B)_{ij} = Σ_k A_{ik} B_{kj}`. -/
def matMul {K : Type} [Add K] [Zero K] [Mul K] {n : Nat}
    (A B : Mat K n) : Mat K n :=
  fun i j => fsum n (fun k => A i k * B k j)

/-- Matrix trace `tr A = Σ_i A_{ii}`. -/
def matTrace {K : Type} [Add K] [Zero K] {n : Nat} (A : Mat K n) : K :=
  fsum n (fun i => A i i)

/-- Semantic PSD predicate for moment matrices: every quadratic form is
nonnegative. -/
def IsPSD {K : Type} [Add K] [Zero K] [Mul K] [LE K] {n : Nat}
    (M : Mat K n) : Prop :=
  ∀ v : Fin n → K, 0 ≤ qform M v

/-- Certificate-friendly PSD predicate for dual matrices: an explicit Gram
factorization `Y = Bᵀ B`. -/
def IsGramPSD {K : Type} [Add K] [Zero K] [Mul K] {n : Nat}
    (Y : Mat K n) : Prop :=
  ∃ (r : Nat) (B : Fin r → Fin n → K),
    ∀ i j : Fin n, Y i j = fsum r (fun l => B l i * B l j)

section OrderedFieldContraction

variable {K : Type} [Lean.Grind.Field K] [LE K] [LT K]
  [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]

/-- Gram-factor contraction: if `Y = Bᵀ B` and `M` is PSD (quadratic forms
nonnegative), then `⟨Y, M⟩ = Σ_l (B_l)ᵀ M (B_l) ≥ 0`. -/
theorem gram_psd_contraction {n r : Nat} (B : Fin r → Fin n → K) (M : Mat K n)
    (hM : IsPSD M) :
    0 ≤ tracePair (fun i j => fsum r (fun l => B l i * B l j)) M := by
  have hstep1 :
      tracePair (fun i j => fsum r (fun l => B l i * B l j)) M
        = fsum n (fun i => fsum n (fun j =>
            fsum r (fun l => (B l i * B l j) * M i j))) := by
    unfold tracePair
    apply fsum_congr; intro i
    apply fsum_congr; intro j
    exact (fsum_mul_right (fun l => B l i * B l j) (M i j)).symm
  have hstep2 :
      fsum n (fun i => fsum n (fun j => fsum r (fun l => (B l i * B l j) * M i j)))
        = fsum n (fun i => fsum r (fun l => fsum n (fun j => (B l i * B l j) * M i j))) := by
    apply fsum_congr; intro i
    exact fsum_swap (g := fun j l => (B l i * B l j) * M i j)
  have hstep3 :
      fsum n (fun i => fsum r (fun l => fsum n (fun j => (B l i * B l j) * M i j)))
        = fsum r (fun l => fsum n (fun i => fsum n (fun j => (B l i * B l j) * M i j))) := by
    exact fsum_swap (g := fun i l => fsum n (fun j => (B l i * B l j) * M i j))
  have hstep4 : ∀ l : Fin r,
      fsum n (fun i => fsum n (fun j => (B l i * B l j) * M i j)) = qform M (B l) := by
    intro l
    unfold qform
    apply fsum_congr; intro i
    apply fsum_congr; intro j
    grind
  rw [hstep1, hstep2, hstep3, fsum_congr (fun l => hstep4 l)]
  exact fsum_nonneg (fun l => hM (B l))

/-- Contraction for an arbitrary Gram-PSD dual matrix `Y`. -/
theorem psd_contraction {n : Nat} {Y M : Mat K n}
    (hY : IsGramPSD Y) (hM : IsPSD M) : 0 ≤ tracePair Y M := by
  rcases hY with ⟨r, B, hB⟩
  have h : tracePair Y M = tracePair (fun i j => fsum r (fun l => B l i * B l j)) M := by
    unfold tracePair
    apply fsum_congr; intro i
    apply fsum_congr; intro j
    rw [hB i j]
  rw [h]
  exact gram_psd_contraction B M hM

/-- Gram matrices are symmetric. -/
theorem IsGramPSD.symm {n : Nat} {Y : Mat K n} (hY : IsGramPSD Y) :
    ∀ i j : Fin n, Y i j = Y j i := by
  rcases hY with ⟨r, B, hB⟩
  intro i j
  rw [hB i j, hB j i]
  apply fsum_congr; intro l
  grind

/-- The pairing `tracePair Y M = Σ_{i,j} Y_{ij} M_{ij}` coincides with the
ordinary matrix trace `tr(Y M)` whenever `Y` is symmetric. -/
theorem tracePair_eq_trace_mul {n : Nat} {Y M : Mat K n}
    (hYsym : ∀ i j : Fin n, Y i j = Y j i) :
    tracePair Y M = matTrace (matMul Y M) := by
  unfold tracePair matTrace matMul
  rw [fsum_swap (g := fun i j => Y i j * M j i)]
  apply fsum_congr; intro i
  apply fsum_congr; intro j
  rw [hYsym j i]

/-- For a Gram-PSD `Y`, `tracePair Y M` is `tr(Y M)`. -/
theorem tracePair_eq_trace_mul_of_gram {n : Nat} {Y M : Mat K n}
    (hY : IsGramPSD Y) :
    tracePair Y M = matTrace (matMul Y M) :=
  tracePair_eq_trace_mul (IsGramPSD.symm hY)

/-- `affine_psd_contraction`: for any PSD moment matrix `M(x) = M0 + Σ x_t M_t`
and any Gram-PSD dual matrix `Y`, the trace pairing is nonnegative. -/
theorem affine_psd_contraction {n m : Nat}
    (M0 : Mat K n) (Mi : Fin m → Mat K n) (x : Fin m → K)
    (Y : Mat K n) (hY : IsGramPSD Y)
    (hM : IsPSD (affineMat M0 Mi x)) :
    0 ≤ tracePair Y (affineMat M0 Mi x) :=
  psd_contraction hY hM

/-- Affine expansion of the trace pairing:
`⟨Y, M(x)⟩ = ⟨Y, M0⟩ + Σ_t x_t ⟨Y, M_t⟩`. -/
theorem tracePair_affine {n m : Nat} (Y : Mat K n)
    (M0 : Mat K n) (Mi : Fin m → Mat K n) (x : Fin m → K) :
    tracePair Y (affineMat M0 Mi x)
      = tracePair Y M0 + fsum m (fun t => x t * tracePair Y (Mi t)) := by
  have hrow : ∀ i : Fin n,
      fsum n (fun j => Y i j * affineMat M0 Mi x i j)
        = fsum n (fun j => Y i j * M0 i j)
          + fsum m (fun t => x t * fsum n (fun j => Y i j * Mi t i j)) := by
    intro i
    have hpt : ∀ j : Fin n,
        Y i j * affineMat M0 Mi x i j
          = Y i j * M0 i j + fsum m (fun t => x t * (Y i j * Mi t i j)) := by
      intro j
      unfold affineMat
      have hdist : Y i j * (M0 i j + fsum m (fun t => x t * Mi t i j))
          = Y i j * M0 i j + Y i j * fsum m (fun t => x t * Mi t i j) := by
        grind
      rw [hdist]
      congr 1
      rw [← fsum_mul_left]
      apply fsum_congr; intro t
      grind
    rw [fsum_congr (fun j => hpt j), fsum_add]
    congr 1
    rw [fsum_swap (g := fun j t => x t * (Y i j * Mi t i j))]
    apply fsum_congr; intro t
    rw [fsum_mul_left]
  unfold tracePair
  rw [fsum_congr (fun i => hrow i), fsum_add]
  congr 1
  rw [fsum_swap (g := fun i t => x t * fsum n (fun j => Y i j * Mi t i j))]
  apply fsum_congr; intro t
  rw [fsum_mul_left]

end OrderedFieldContraction

/-! ## Primal SDP feasibility system and Farkas infeasibility -/

/-- A (rational / ordered-field) affine SDP feasibility system.

* `M0`, `Mi` encode the affine moment matrix `M(x) = M0 + Σ_t x_t M_t`;
* `A`, `b` encode the linear equality constraints `Σ_t A_{r,t} x_t = b_r`
  (including the normalization row `c · x = 1` when present). -/
structure SdpPrimal (K : Type) [Add K] [Zero K] [Mul K] (n m k : Nat) where
  M0 : Mat K n
  Mi : Fin m → Mat K n
  A : Fin k → Fin m → K
  b : Fin k → K

section OrderedFieldFarkas

variable {K : Type} [Lean.Grind.Field K] [LE K] [LT K]
  [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]

/-- Feasibility of `x` for a primal system: the affine moment matrix is PSD
(quadratic forms nonnegative) and all equality constraints hold. -/
def SdpPrimal.Feasible {n m k : Nat} (P : SdpPrimal K n m k) (x : Fin m → K) : Prop :=
  IsPSD (affineMat P.M0 P.Mi x) ∧
    ∀ r : Fin k, fsum m (fun t => P.A r t * x t) = P.b r

/-- `-a < 0` whenever `0 < a` in an ordered field. -/
theorem neg_lt_zero_of_pos {a : K} (h : 0 < a) : -a < 0 := by
  have hh := Lean.Grind.OrderedAdd.add_lt_left h (-a)
  rw [Lean.Grind.AddCommMonoid.zero_add, Lean.Grind.AddCommGroup.add_neg_cancel] at hh
  exact hh

/-- Multiplier identity: replacing `b` by `A x` on the equality rows turns the
multiplier pairing into the pairing with `Aᵀ λ` against `x`. -/
theorem lam_dot_rhs {m k : Nat} (A : Fin k → Fin m → K) (b : Fin k → K)
    (lam : Fin k → K) (x : Fin m → K)
    (hx : ∀ r : Fin k, fsum m (fun t => A r t * x t) = b r) :
    fsum k (fun r => lam r * b r)
      = fsum m (fun t => x t * fsum k (fun r => A r t * lam r)) := by
  calc
    fsum k (fun r => lam r * b r)
        = fsum k (fun r => lam r * fsum m (fun t => A r t * x t)) := by
          apply fsum_congr; intro r; rw [hx r]
    _ = fsum k (fun r => fsum m (fun t => lam r * (A r t * x t))) := by
          apply fsum_congr; intro r
          rw [← fsum_mul_left]
    _ = fsum m (fun t => fsum k (fun r => lam r * (A r t * x t))) := by
          exact fsum_swap (g := fun r t => lam r * (A r t * x t))
    _ = fsum m (fun t => fsum k (fun r => x t * (A r t * lam r))) := by
          apply fsum_congr; intro t
          apply fsum_congr; intro r
          grind
    _ = fsum m (fun t => x t * fsum k (fun r => A r t * lam r)) := by
          apply fsum_congr; intro t
          rw [fsum_mul_left]

/-- Linear Farkas identity: if `λ` annihilates the columns of `A`, then on
every solution of `A x = b` the multiplier pairing `λᵀ b` vanishes. -/
theorem lambda_dot_eq_zero {m k : Nat} (A : Fin k → Fin m → K) (b : Fin k → K)
    (lam : Fin k → K) (x : Fin m → K)
    (hx : ∀ r : Fin k, fsum m (fun t => A r t * x t) = b r)
    (hcomb : ∀ t : Fin m, fsum k (fun r => lam r * A r t) = 0) :
    fsum k (fun r => lam r * b r) = 0 := by
  rw [lam_dot_rhs A b lam x hx]
  have hcomb' : ∀ t : Fin m, fsum k (fun r => A r t * lam r) = 0 := by
    intro t
    rw [← hcomb t]
    apply fsum_congr; intro r
    grind
  have hc : (fun t : Fin m => x t * fsum k (fun r => A r t * lam r))
      = (fun _ : Fin m => (0 : K)) := by
    funext t
    rw [hcomb' t, Lean.Grind.Semiring.mul_zero]
  rw [hc, fsum_const_zero]

/-- Linear Farkas elimination: if a linear combination `λ` of the equality
constraints annihilates every variable column and produces `λᵀ b = -δ` with
`δ > 0`, then `A x = b` has no solution. -/
theorem linear_farkas_elimination {m k : Nat}
    (A : Fin k → Fin m → K) (b : Fin k → K) (lam : Fin k → K) (δ : K)
    (hδ : 0 < δ)
    (hcomb : ∀ t : Fin m, fsum k (fun r => lam r * A r t) = 0)
    (hneg : fsum k (fun r => lam r * b r) = -δ) :
    ¬ ∃ x : Fin m → K, ∀ r : Fin k, fsum m (fun t => A r t * x t) = b r := by
  rintro ⟨x, hx⟩
  have h0 := lambda_dot_eq_zero A b lam x hx hcomb
  rw [hneg] at h0
  have hlt := neg_lt_zero_of_pos hδ
  rw [h0] at hlt
  exact Lean.Grind.Preorder.lt_irrefl 0 hlt

/-- Scalar Farkas identity: whenever the dual certificate cancels the
variable coefficients (`⟨Y, M_t⟩ + (Aᵀ λ)_t = 0`) and `x` is feasible, the
contraction `⟨Y, M(x)⟩` equals the dual constant `⟨Y, M0⟩ - λᵀ b`. -/
theorem farkas_scalar_identity {n m k : Nat} (P : SdpPrimal K n m k)
    (Y : Mat K n) (lam : Fin k → K) (x : Fin m → K)
    (hcancel : ∀ t : Fin m,
      tracePair Y (P.Mi t) + fsum k (fun r => P.A r t * lam r) = 0)
    (hx : P.Feasible x) :
    tracePair Y (affineMat P.M0 P.Mi x)
      = tracePair Y P.M0 - fsum k (fun r => lam r * P.b r) := by
  have hsum : fsum m (fun t => x t * tracePair Y (P.Mi t))
      = - fsum k (fun r => lam r * P.b r) := by
    have hstep : ∀ t : Fin m,
        x t * tracePair Y (P.Mi t)
          = - (x t * fsum k (fun r => P.A r t * lam r)) := by
      intro t
      have ht : tracePair Y (P.Mi t) = - fsum k (fun r => P.A r t * lam r) := by
        grind
      rw [ht]
      grind
    rw [fsum_congr (fun t => hstep t), fsum_neg]
    rw [← lam_dot_rhs P.A P.b lam x hx.2]
  rw [tracePair_affine, hsum]
  grind

/-- `sdp_infeasible_of_farkas`: existence of a rational (ordered-field) Gram-PSD
matrix `Y` and multipliers `λ` satisfying the dual cancellation equations
`⟨Y, M_t⟩ + (Aᵀ λ)_t = 0` with strictly negative dual constant
`⟨Y, M0⟩ - λᵀ b < 0` proves that the primal SDP system has no feasible `x`. -/
theorem sdp_infeasible_of_farkas {n m k : Nat} (P : SdpPrimal K n m k)
    (Y : Mat K n) (hY : IsGramPSD Y) (lam : Fin k → K)
    (hcancel : ∀ t : Fin m,
      tracePair Y (P.Mi t) + fsum k (fun r => P.A r t * lam r) = 0)
    (hneg : tracePair Y P.M0 - fsum k (fun r => lam r * P.b r) < 0) :
    ¬ ∃ x : Fin m → K, P.Feasible x := by
  rintro ⟨x, hx⟩
  have hcontra : 0 ≤ tracePair Y (affineMat P.M0 P.Mi x) :=
    psd_contraction hY hx.1
  rw [farkas_scalar_identity P Y lam x hcancel hx] at hcontra
  exact (Lean.Grind.Preorder.not_ge_of_lt hneg) hcontra

/-- `δ`-form of the Farkas theorem: the dual constant is explicitly `-δ` with
`δ > 0`, giving the `0 ≤ -δ < 0` contradiction. -/
theorem sdp_infeasible_of_farkas_delta {n m k : Nat} (P : SdpPrimal K n m k)
    (Y : Mat K n) (hY : IsGramPSD Y) (lam : Fin k → K) (δ : K)
    (hδ : 0 < δ)
    (hcancel : ∀ t : Fin m,
      tracePair Y (P.Mi t) + fsum k (fun r => P.A r t * lam r) = 0)
    (hconst : tracePair Y P.M0 - fsum k (fun r => lam r * P.b r) = -δ) :
    ¬ ∃ x : Fin m → K, P.Feasible x := by
  apply sdp_infeasible_of_farkas P Y hY lam hcancel
  rw [hconst]
  exact neg_lt_zero_of_pos hδ

/-- The normalization `c · x = 1` is simply a row of `A x = b`; this lemma
extracts it from feasibility. -/
theorem feasible_normalization {n m k : Nat} (P : SdpPrimal K n m k)
    (c : Fin m → K) (r0 : Fin k)
    (hrow : ∀ t : Fin m, P.A r0 t = c t) (hval : P.b r0 = 1)
    {x : Fin m → K} (hx : P.Feasible x) :
    fsum m (fun t => c t * x t) = 1 := by
  have h := hx.2 r0
  rw [← hval]
  rw [← h]
  apply fsum_congr; intro t
  rw [hrow t]

end OrderedFieldFarkas

/-! ## End-to-end 2 × 2 rational toy SDP infeasibility -/

namespace Toy

/-- Gram row `b = (1, -1)`; the Gram matrix is `Y = [[1, -1], [-1, 1]]`. -/
def toyB : Fin 1 → Fin 2 → Rat := fun _ i => if i.val = 0 then 1 else -1

/-- Dual PSD matrix `Y = Bᵀ B` (defined as its Gram factorization). -/
def toyY : Mat Rat 2 := fun i j => fsum 1 (fun l => toyB l i * toyB l j)

/-- `M0 = I₂`. -/
def toyM0 : Mat Rat 2 := fun i j => if i = j then 1 else 0

/-- `M1 = [[0, 1], [1, 0]]`, so `M(x) = [[1, x], [x, 1]]`. -/
def toyM1 : Mat Rat 2 := fun i j => if i = j then 0 else 1

/-- One equality row `x = 2` (viewed as `1 · x = 2`). -/
def toyA : Fin 1 → Fin 1 → Rat := fun _ _ => 1
def toyb : Fin 1 → Rat := fun _ => 2

/-- Dual multiplier `λ = 2`. -/
def toylam : Fin 1 → Rat := fun _ => 2

/-- The toy primal system: `M(x) = [[1, x], [x, 1]] ⪰ 0` with `x = 2`. -/
def toyPrimal : SdpPrimal Rat 2 1 1 where
  M0 := toyM0
  Mi := fun _ => toyM1
  A := toyA
  b := toyb

/-- `Y = Bᵀ B` is Gram PSD by construction (`rfl`). -/
theorem toyY_gram : IsGramPSD toyY :=
  ⟨1, toyB, fun i j => rfl⟩

/-- Dual cancellation for the toy: `⟨Y, M1⟩ + (Aᵀ λ)₀ = -2 + 2 = 0`. -/
theorem toy_cancel : ∀ t : Fin 1,
    tracePair toyY (toyPrimal.Mi t)
      + fsum 1 (fun r => toyPrimal.A r t * toylam r) = 0 := by
  intro t
  unfold tracePair toyPrimal toyM1 toyA toylam toyY toyB
  simp only [fsum_succ, fsum_zero]
  grind

/-- Dual constant for the toy: `⟨Y, M0⟩ - λᵀ b = 2 - 4 = -2 < 0`. -/
theorem toy_neg :
    tracePair toyY toyPrimal.M0
      - fsum 1 (fun r => toylam r * toyPrimal.b r) < 0 := by
  unfold tracePair toyY toyB toyPrimal toyM0 toyb toylam
  simp only [fsum_succ, fsum_zero]
  simp
  grind

/-- The exact dual constant, as an equality checked in the kernel. -/
theorem toy_const :
    tracePair toyY toyPrimal.M0
      - fsum 1 (fun r => toylam r * toyPrimal.b r) = -2 := by
  unfold tracePair toyY toyB toyPrimal toyM0 toyb toylam
  simp only [fsum_succ, fsum_zero]
  simp
  grind

/-- End-to-end: the toy primal system `M(x) = [[1, x], [x, 1]] ⪰ 0`,
`x = 2` is infeasible, by `sdp_infeasible_of_farkas`. -/
theorem toy_infeasible :
    ¬ ∃ x : Fin 1 → Rat, toyPrimal.Feasible x :=
  sdp_infeasible_of_farkas toyPrimal toyY toyY_gram toylam toy_cancel toy_neg

/-- The same toy infeasibility via the explicit `δ = 2` form. -/
theorem toy_infeasible_delta :
    ¬ ∃ x : Fin 1 → Rat, toyPrimal.Feasible x :=
  sdp_infeasible_of_farkas_delta toyPrimal toyY toyY_gram toylam 2
    (by decide) toy_cancel toy_const

end Toy

end OrderedField

/-! ## Round 2: `rational_farkas` system form (verify_rational_farkas.py semantics) -/

section OrderedFieldRationalFarkas

variable {K : Type} [Lean.Grind.Field K] [LE K] [LT K]
  [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]

/-- A `rational_farkas` feasibility system in the exact shape of
`checks/verify_rational_farkas.py` (manifest field `system`):

* `n b` is the size of PSD block `b` (`b : Fin B`);
* `C b k` is the symmetric coefficient matrix of block `b` in equation `k`;
* `F v k` is the coefficient of free variable `v` in equation `k`;
* `rhs k` is the right-hand side of equation `k`.

The equations are
`Σ_b <C b k, X b> + Σ_v F v k * z v = rhs k` (`k : Fin L`), where
`<C, X> = Σ_{i,j} C_{i,j} X_{i,j}` is `tracePair C X`. -/
structure RFSystem (K : Type) [Add K] [Zero K] [Mul K] (B V L : Nat) where
  n : Fin B → Nat
  C : (b : Fin B) → Fin L → Mat K (n b)
  F : Fin V → Fin L → K
  rhs : Fin L → K

/-- The PSD slack blocks selected by a certificate vector `y : Fin L → K`:
`S_b(y) = Σ_k y_k C_{b,k}` (verifier condition (i)). -/
def RFSystem.slack {B V L : Nat} (P : RFSystem K B V L) (y : Fin L → K)
    (b : Fin B) : Mat K (P.n b) :=
  fun i j => fsum L (fun k => y k * P.C b k i j)

/-- The three exact Farkas-certificate conditions of
`verify_rational_farkas.py` (`certificate.kind = infeasibility_farkas`):

(i)   `S_b(y) = Σ_k y_k C_{b,k}` is PSD for every block `b`;
(ii)  `Σ_k y_k F_{v,k} = 0` for every free variable `v`;
(iii) `Σ_k y_k rhs_k < 0`. -/
def RFSystem.FarkasCert {B V L : Nat} (P : RFSystem K B V L) (y : Fin L → K) : Prop :=
  (∀ b : Fin B, IsGramPSD (P.slack y b)) ∧
  (∀ v : Fin V, fsum L (fun k => y k * P.F v k) = 0) ∧
  fsum L (fun k => y k * P.rhs k) < 0

/-- Feasibility of a `rational_farkas` system: PSD blocks `X b` and free
values `z v` satisfy every equation exactly (matching
`certificate.kind = feasibility_primal` in `verify_rational_farkas.py`). -/
def RFSystem.Feasible {B V L : Nat} (P : RFSystem K B V L)
    (X : (b : Fin B) → Mat K (P.n b)) (z : Fin V → K) : Prop :=
  (∀ b : Fin B, IsPSD (X b)) ∧
  ∀ k : Fin L,
    fsum B (fun b => tracePair (P.C b k) (X b))
      + fsum V (fun v => P.F v k * z v) = P.rhs k

/-- Expansion of the slack-block pairing: `<S_b(y), X_b> = Σ_k y_k <C_{b,k}, X_b>`. -/
theorem tracePair_slack_eq {B V L : Nat} (P : RFSystem K B V L) (y : Fin L → K)
    (X : (b : Fin B) → Mat K (P.n b)) (b : Fin B) :
    tracePair (P.slack y b) (X b)
      = fsum L (fun k => y k * tracePair (P.C b k) (X b)) := by
  unfold tracePair RFSystem.slack
  have h1 : ∀ i j : Fin (P.n b),
      (fsum L (fun k => y k * P.C b k i j)) * X b i j
        = fsum L (fun k => (y k * P.C b k i j) * X b i j) := by
    intro i j
    exact (fsum_mul_right (fun k => y k * P.C b k i j) (X b i j)).symm
  rw [fsum_congr (fun i => fsum_congr (fun j => h1 i j))]
  rw [fsum_congr (fun i => fsum_swap (g := fun j k => (y k * P.C b k i j) * X b i j))]
  rw [fsum_swap (g := fun i k => fsum (P.n b) (fun j => (y k * P.C b k i j) * X b i j))]
  apply fsum_congr; intro k
  have h2 : ∀ i : Fin (P.n b),
      fsum (P.n b) (fun j => (y k * P.C b k i j) * X b i j)
        = y k * fsum (P.n b) (fun j => P.C b k i j * X b i j) := by
    intro i
    have h2i : (fun j : Fin (P.n b) => (y k * P.C b k i j) * X b i j)
        = (fun j : Fin (P.n b) => y k * (P.C b k i j * X b i j)) := by
      funext j
      grind
    rw [h2i, fsum_mul_left]
  rw [fsum_congr (fun i => h2 i), fsum_mul_left]

/-- Farkas summation identity: for a feasible point `(X, z)` of `P` and a
certificate vector `y` satisfying the free-variable stationarity (ii),
`Σ_b <S_b(y), X_b> = Σ_k y_k rhs_k`. -/
theorem farkas_sum_identity {B V L : Nat} (P : RFSystem K B V L)
    (X : (b : Fin B) → Mat K (P.n b)) (z : Fin V → K) (y : Fin L → K)
    (hX : ∀ k : Fin L,
      fsum B (fun b => tracePair (P.C b k) (X b))
        + fsum V (fun v => P.F v k * z v) = P.rhs k)
    (hF : ∀ v : Fin V, fsum L (fun k => y k * P.F v k) = 0) :
    fsum B (fun b => tracePair (P.slack y b) (X b))
      = fsum L (fun k => y k * P.rhs k) := by
  rw [fsum_congr (fun b => tracePair_slack_eq P y X b)]
  rw [fsum_swap (g := fun b k => y k * tracePair (P.C b k) (X b))]
  have hfac : ∀ k : Fin L,
      fsum B (fun b => y k * tracePair (P.C b k) (X b))
        = y k * fsum B (fun b => tracePair (P.C b k) (X b)) := by
    intro k
    rw [fsum_mul_left]
  rw [fsum_congr (fun k => hfac k)]
  have hA : ∀ k : Fin L,
      fsum B (fun b => tracePair (P.C b k) (X b))
        = P.rhs k - fsum V (fun v => P.F v k * z v) := by
    intro k
    have hk := hX k
    grind
  have hzero : ∀ v : Fin V, fsum L (fun k => y k * (P.F v k * z v)) = 0 := by
    intro v
    have hfun : (fun k : Fin L => y k * (P.F v k * z v))
        = (fun k : Fin L => (y k * P.F v k) * z v) := by
      funext k
      grind
    rw [hfun, fsum_mul_right, hF v, Lean.Grind.Semiring.zero_mul]
  have hz : fsum L (fun k => y k * fsum V (fun v => P.F v k * z v)) = 0 := by
    have h1 : ∀ k : Fin L,
        y k * fsum V (fun v => P.F v k * z v)
          = fsum V (fun v => y k * (P.F v k * z v)) := by
      intro k
      rw [fsum_mul_left]
    rw [fsum_congr (fun k => h1 k)]
    rw [fsum_swap (g := fun k v => y k * (P.F v k * z v))]
    rw [fsum_congr (fun v => hzero v), fsum_const_zero]
  rw [fsum_congr (fun k => by rw [hA k])]
  have hsub : ∀ k : Fin L,
      y k * (P.rhs k - fsum V (fun v => P.F v k * z v))
        = y k * P.rhs k - y k * fsum V (fun v => P.F v k * z v) := by
    intro k
    grind
  rw [fsum_congr (fun k => hsub k), fsum_sub, hz]
  grind

/-- `rational_farkas_infeasible`: native `infeasibility_farkas` semantics of
`verify_rational_farkas.py`.  If `y` is a Farkas certificate for `P`
(Gram-PSD slack blocks `S_b(y)`, free-variable stationarity, and strictly
negative dual objective `Σ_k y_k rhs_k < 0`), then `P` has no feasible
PSD-block/free-variable point. -/
theorem rational_farkas_infeasible {B V L : Nat} (P : RFSystem K B V L)
    (y : Fin L → K) (hy : P.FarkasCert y) :
    ¬ ∃ (X : (b : Fin B) → Mat K (P.n b)) (z : Fin V → K), P.Feasible X z := by
  rintro ⟨X, z, hXpsd, hXeq⟩
  have hnonneg : 0 ≤ fsum B (fun b => tracePair (P.slack y b) (X b)) :=
    fsum_nonneg (fun b => psd_contraction (hy.1 b) (hXpsd b))
  have hid := farkas_sum_identity P X z y hXeq hy.2.1
  rw [hid] at hnonneg
  exact (Lean.Grind.Preorder.not_ge_of_lt hy.2.2) hnonneg

/-- Equivalence form: a feasible point and a Farkas certificate cannot coexist. -/
theorem not_feasible_and_farkas {B V L : Nat} (P : RFSystem K B V L)
    (y : Fin L → K) (hy : P.FarkasCert y)
    (X : (b : Fin B) → Mat K (P.n b)) (z : Fin V → K) :
    ¬ P.Feasible X z := by
  intro h
  exact rational_farkas_infeasible P y hy ⟨X, z, h⟩

end OrderedFieldRationalFarkas

end Pod5

/-! ## Axiom audit -/

#print axioms Pod5.IsGramPSD.symm
#print axioms Pod5.Toy.toyY_gram
#print axioms Pod5.Toy.toy_cancel
#print axioms Pod5.Toy.toy_const
#print axioms Pod5.Toy.toy_infeasible
#print axioms Pod5.Toy.toy_infeasible_delta
#print axioms Pod5.Toy.toy_neg
#print axioms Pod5.affine_psd_contraction
#print axioms Pod5.farkas_scalar_identity
#print axioms Pod5.feasible_normalization
#print axioms Pod5.fsum_add
#print axioms Pod5.fsum_congr
#print axioms Pod5.fsum_const_zero
#print axioms Pod5.fsum_mul_left
#print axioms Pod5.fsum_mul_right
#print axioms Pod5.fsum_neg
#print axioms Pod5.fsum_nonneg
#print axioms Pod5.fsum_sub
#print axioms Pod5.fsum_succ
#print axioms Pod5.fsum_swap
#print axioms Pod5.fsum_zero
#print axioms Pod5.gram_psd_contraction
#print axioms Pod5.lam_dot_rhs
#print axioms Pod5.lambda_dot_eq_zero
#print axioms Pod5.linear_farkas_elimination
#print axioms Pod5.neg_lt_zero_of_pos
#print axioms Pod5.psd_contraction
#print axioms Pod5.sdp_infeasible_of_farkas
#print axioms Pod5.sdp_infeasible_of_farkas_delta
#print axioms Pod5.tracePair_affine
#print axioms Pod5.tracePair_eq_trace_mul
#print axioms Pod5.tracePair_eq_trace_mul_of_gram
#print axioms Pod5.RFSystem.slack
#print axioms Pod5.RFSystem.FarkasCert
#print axioms Pod5.RFSystem.Feasible
#print axioms Pod5.tracePair_slack_eq
#print axioms Pod5.farkas_sum_identity
#print axioms Pod5.rational_farkas_infeasible
#print axioms Pod5.not_feasible_and_farkas
