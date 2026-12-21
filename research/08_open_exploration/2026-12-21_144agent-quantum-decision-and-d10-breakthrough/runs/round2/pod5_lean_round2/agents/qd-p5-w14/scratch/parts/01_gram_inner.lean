
/-! ## Round 2: Gram PSD certificates and Frobenius inner products -/

/-- Rational Gram factorization certificate:
`S i j = Σ_t w t * V t i * V t j` with `w t ≥ 0`. -/
structure GramCert (n r : Nat) (S : RMat n) where
  w : Fin r → Rat
  V : Fin r → Fin n → Rat
  w_nonneg : ∀ t, 0 ≤ w t
  factor : ∀ i j, S i j = rsum r (fun t => w t * V t i * V t j)

/-- Convert an `LDL` certificate into a `GramCert` (the columns of `L` are
the Gram vectors and `D` are the weights). -/
def LDL.toGram {n : Nat} {A : RMat n} (h : LDL A) : GramCert n n A where
  w := h.D
  V := fun t i => h.L i t
  w_nonneg := h.dnonneg
  factor := fun i j => by
    rw [h.factor i j]
    apply rsum_congr
    intro t
    grind [Rat.mul_comm, Rat.mul_assoc]

/-- Quadratic-form identity for a Gram certificate. -/
theorem qform_gram {n r : Nat} {S : RMat n} (h : GramCert n r S) (x : RVec n) :
    qform S x = rsum r (fun t => h.w t *
      ((rsum n (fun i => h.V t i * x i)) * (rsum n (fun j => h.V t j * x j)))) := by
  have hA : qform S x
      = rsum n (fun i => x i * rsum n (fun j => (rsum r (fun t => h.w t * h.V t i * h.V t j)) * x j)) := by
    unfold qform
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    rw [h.factor i j]
  have h1 : rsum n (fun i => x i * rsum n (fun j => (rsum r (fun t => h.w t * h.V t i * h.V t j)) * x j))
      = rsum n (fun i => x i * rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    exact (rsum_mul_right (fun t => h.w t * h.V t i * h.V t j) (x j)).symm
  have h2 : rsum n (fun i => x i * rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => x i * rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    exact rsum_comm (n := n) (m := r) (fun j t => (h.w t * h.V t i * h.V t j) * x j)
  have h3 : rsum n (fun i => x i * rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => rsum r (fun t => x i * rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    exact (rsum_mul_left (x i) (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))).symm
  have h4 : rsum n (fun i => rsum r (fun t => x i * rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => rsum r (fun t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro t
    exact (rsum_mul_left (x i) (fun j => (h.w t * h.V t i * h.V t j) * x j)).symm
  have h5 : rsum n (fun i => rsum r (fun t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j))))
      = rsum r (fun t => rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))) := by
    exact rsum_comm (n := n) (m := r)
      (fun i t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))
  have h6 : rsum r (fun t => rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j))))
      = rsum r (fun t => h.w t *
          ((rsum n (fun i => h.V t i * x i)) * (rsum n (fun j => h.V t j * x j)))) := by
    apply rsum_congr; intro t
    have hcongr : rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))
        = rsum n (fun i => rsum n (fun j => x i * ((h.V t i * h.w t * h.V t j) * x j))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hcongr]
    exact rsum_rank1 (h.w t) x (h.V t)
  rw [hA, h1, h2, h3, h4, h5, h6]

/-- A rational Gram certificate makes the matrix PSD over `Rat`. -/
theorem psd_of_gram {n r : Nat} {S : RMat n} (h : GramCert n r S) : PSD S := by
  refine ⟨?_, ?_⟩
  · intro i j
    rw [h.factor i j, h.factor j i]
    apply rsum_congr; intro t
    grind [Rat.mul_comm, Rat.mul_assoc]
  · intro x
    rw [qform_gram h x]
    apply rsum_nonneg; intro t
    exact Rat.mul_nonneg (h.w_nonneg t) (rat_sq_nonneg (rsum n (fun j => h.V t j * x j)))

/-- Frobenius inner product of two rational matrices:
`<A, X> = Σ_i Σ_j A i j * X i j`. -/
def innerMat {n : Nat} (A X : RMat n) : Rat :=
  rsum n (fun i => rsum n (fun j => A i j * X i j))

/-- Weighted sum of coefficient matrices `Σ_k y k * C k`. -/
def weightedMat {n L : Nat} (y : Fin L → Rat) (C : Fin L → RMat n) : RMat n :=
  fun i j => rsum L (fun k => y k * C k i j)

/-- Linearity of the Frobenius inner product in a weighted sum:
`<Σ_k y_k C_k, X> = Σ_k y_k <C_k, X>`. -/
theorem innerMat_weighted {n L : Nat} (y : Fin L → Rat)
    (C : Fin L → RMat n) (X : RMat n) :
    innerMat (weightedMat y C) X = rsum L (fun k => y k * innerMat (C k) X) := by
  have e1 : innerMat (weightedMat y C) X
      = rsum n (fun i => rsum n (fun j => rsum L (fun k => (y k * C k i j) * X i j))) := by
    unfold innerMat weightedMat
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    exact (rsum_mul_right (fun k => y k * C k i j) (X i j)).symm
  have e2 : rsum n (fun i => rsum n (fun j => rsum L (fun k => (y k * C k i j) * X i j)))
      = rsum n (fun i => rsum L (fun k => rsum n (fun j => (y k * C k i j) * X i j))) := by
    apply rsum_congr; intro i
    exact rsum_comm (n := n) (m := L) (fun j k => (y k * C k i j) * X i j)
  have e3 : rsum n (fun i => rsum L (fun k => rsum n (fun j => (y k * C k i j) * X i j)))
      = rsum L (fun k => rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j))) := by
    exact rsum_comm (n := n) (m := L)
      (fun i k => rsum n (fun j => (y k * C k i j) * X i j))
  have e4 : rsum L (fun k => rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j)))
      = rsum L (fun k => y k * innerMat (C k) X) := by
    apply rsum_congr; intro k
    have hcongr : rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j))
        = rsum n (fun i => rsum n (fun j => y k * (C k i j * X i j))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hcongr]
    have h1 : rsum n (fun i => rsum n (fun j => y k * (C k i j * X i j)))
        = rsum n (fun i => y k * rsum n (fun j => C k i j * X i j)) := by
      apply rsum_congr; intro i
      exact rsum_mul_left (y k) (fun j => C k i j * X i j)
    rw [h1, rsum_mul_left (y k) (fun i => rsum n (fun j => C k i j * X i j))]
    rfl
  rw [e1, e2, e3, e4]

/-- Inner product of a Gram-factored matrix with a PSD matrix:
`<S, X> = Σ_t w_t * qform X (V t)`. -/
theorem inner_gram {n r : Nat} {S X : RMat n} (h : GramCert n r S) :
    innerMat S X = rsum r (fun t => h.w t * qform X (h.V t)) := by
  have e1 : innerMat S X
      = rsum n (fun i => rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * X i j))) := by
    unfold innerMat
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    rw [h.factor i j]
    exact (rsum_mul_right (fun t => h.w t * h.V t i * h.V t j) (X i j)).symm
  have e2 : rsum n (fun i => rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum n (fun i => rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))) := by
    apply rsum_congr; intro i
    exact rsum_comm (n := n) (m := r) (fun j t => (h.w t * h.V t i * h.V t j) * X i j)
  have e3 : rsum n (fun i => rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum r (fun t => rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))) := by
    exact rsum_comm (n := n) (m := r)
      (fun i t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))
  have e4 : rsum r (fun t => rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum r (fun t => h.w t * qform X (h.V t)) := by
    apply rsum_congr; intro t
    have q1 : qform X (h.V t)
        = rsum n (fun i => rsum n (fun j => h.V t i * (X i j * h.V t j))) := by
      unfold qform
      apply rsum_congr; intro i
      exact (rsum_mul_left (h.V t i) (fun j => X i j * h.V t j)).symm
    rw [q1]
    have hterm : rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))
        = rsum n (fun i => rsum n (fun j => h.w t * (h.V t i * (X i j * h.V t j)))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hterm]
    have hpull : rsum n (fun i => rsum n (fun j => h.w t * (h.V t i * (X i j * h.V t j))))
        = rsum n (fun i => h.w t * rsum n (fun j => h.V t i * (X i j * h.V t j))) := by
      apply rsum_congr; intro i
      exact rsum_mul_left (h.w t) (fun j => h.V t i * (X i j * h.V t j))
    rw [hpull, rsum_mul_left (h.w t) (fun i => rsum n (fun j => h.V t i * (X i j * h.V t j)))]
  rw [e1, e2, e3, e4]

/-- `<S, X> ≥ 0` when `S` has a nonnegative Gram certificate and `X` is PSD. -/
theorem innerMat_nonneg_of_gram {n r : Nat} {S X : RMat n}
    (h : GramCert n r S) (hX : PSD X) : 0 ≤ innerMat S X := by
  rw [inner_gram h]
  apply rsum_nonneg; intro t
  exact Rat.mul_nonneg (h.w_nonneg t) (hX.2 (h.V t))
