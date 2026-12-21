
/-! ## Round 2: exact rational Farkas contradiction -/

/-- Weighted-sum identity underlying Farkas infeasibility:
`Σ_b <Σ_k y_k C_{b,k}, X_b> = Σ_k y_k Σ_b <C_{b,k}, X_b>`. -/
theorem farkas_sum_identity {n B L : Nat} (y : Fin L → Rat)
    (C : Fin B → Fin L → RMat n) (X : Fin B → RMat n) :
    rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum L (fun k => y k * rsum B (fun b => innerMat (C b k) (X b))) := by
  have e1 : rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum B (fun b => rsum L (fun k => y k * innerMat (C b k) (X b))) := by
    apply rsum_congr; intro b
    exact innerMat_weighted y (C b) (X b)
  rw [e1]
  rw [rsum_comm (n := B) (m := L) (fun b k => y k * innerMat (C b k) (X b))]
  apply rsum_congr; intro k
  exact rsum_mul_left (y k) (fun b => innerMat (C b k) (X b))

/-- **Rational Farkas contradiction.**

Let `C b k` be the coefficient matrices of `B` PSD blocks in `L` equations,
`F v k` the coefficients of `V` free variables, `rhs k` the right-hand side.
Suppose:

* `y` is a multiplier vector with nonnegative `y`-combination of blocks:
  for every block `b`, `S_b := Σ_k y_k C_{b,k}` has a rational Gram
  certificate `GramCert N (W b) S_b` (nonnegative weights, exact equality);
* stationarity: `Σ_k y_k F_{v,k} = 0` for every free variable `v`;
* feasibility: `(X, z)` satisfies
  `Σ_b <C_{b,k}, X_b> + Σ_v F_{v,k} z_v = rhs_k` for every equation `k`,
  with every block `X_b` PSD over `Rat`;
* negative objective: `Σ_k y_k rhs_k < 0`.

Then `(X, z)` cannot exist; we derive `False` (equivalently, the system is
infeasible over `Rat`). -/
theorem farkas_contradiction
    {B L V N : Nat}
    (C : Fin B → Fin L → RMat N)
    (F : Fin V → Fin L → Rat)
    (rhs : Fin L → Rat)
    (y : Fin L → Rat)
    (z : Fin V → Rat)
    (X : Fin B → RMat N)
    (hX : ∀ b, PSD (X b))
    (W : Fin B → Nat)
    (gram : ∀ b, GramCert N (W b) (weightedMat y (C b)))
    (hstat : ∀ v, rsum L (fun k => y k * F v k) = 0)
    (hfeas : ∀ k, rsum B (fun b => innerMat (C b k) (X b)) + rsum V (fun v => F v k * z v) = rhs k)
    (hneg : rsum L (fun k => y k * rhs k) < 0) : False := by
  let A : Fin L → Rat := fun k => rsum B (fun b => innerMat (C b k) (X b))
  let Z : Fin L → Rat := fun k => rsum V (fun v => F v k * z v)
  have hT0 : 0 ≤ rsum B (fun b => innerMat (weightedMat y (C b)) (X b)) := by
    apply rsum_nonneg; intro b
    exact innerMat_nonneg_of_gram (gram b) (hX b)
  have hT : rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum L (fun k => y k * A k) := by
    rw [farkas_sum_identity y C X]
  have hAZ : rsum L (fun k => y k * A k) + rsum L (fun k => y k * Z k)
      = rsum L (fun k => y k * rhs k) := by
    rw [← rsum_add]
    apply rsum_congr; intro k
    have hk : A k + Z k = rhs k := hfeas k
    rw [← hk, Rat.mul_add]
  have hZ0 : rsum L (fun k => y k * Z k) = 0 := by
    have ez1 : rsum L (fun k => y k * Z k)
        = rsum L (fun k => rsum V (fun v => y k * (F v k * z v))) := by
      apply rsum_congr; intro k
      unfold Z
      exact (rsum_mul_left (y k) (fun v => F v k * z v)).symm
    rw [ez1]
    rw [rsum_comm (n := L) (m := V) (fun k v => y k * (F v k * z v))]
    have e2 : ∀ v, rsum L (fun k => y k * (F v k * z v)) = 0 := by
      intro v
      have ec : rsum L (fun k => y k * (F v k * z v))
          = rsum L (fun k => (y k * F v k) * z v) := by
        apply rsum_congr; intro k
        grind [Rat.mul_comm, Rat.mul_assoc]
      rw [ec, rsum_mul_right (fun k => y k * F v k) (z v), hstat v, Rat.zero_mul]
    have e3 : rsum V (fun v => rsum L (fun k => y k * (F v k * z v)))
        = rsum V (fun _ => (0 : Rat)) := by
      apply rsum_congr; intro v
      exact e2 v
    rw [e3, rsum_zero]
  have hnonneg : 0 ≤ rsum L (fun k => y k * rhs k) := by
    have hEq : rsum L (fun k => y k * rhs k)
        = rsum B (fun b => innerMat (weightedMat y (C b)) (X b)) := by
      rw [hT, ← hAZ, hZ0, Rat.add_zero]
    rw [hEq]
    exact hT0
  exact (Rat.not_le.mpr hneg) hnonneg

/-- Contrapositive packaging: a rational Farkas certificate rules out every
feasible rational primal point `(X, z)`. -/
theorem farkas_infeasible
    {B L V N : Nat}
    (C : Fin B → Fin L → RMat N)
    (F : Fin V → Fin L → Rat)
    (rhs : Fin L → Rat)
    (y : Fin L → Rat)
    (W : Fin B → Nat)
    (gram : ∀ b, GramCert N (W b) (weightedMat y (C b)))
    (hstat : ∀ v, rsum L (fun k => y k * F v k) = 0)
    (hneg : rsum L (fun k => y k * rhs k) < 0) :
    ¬ ∃ (X : Fin B → RMat N) (z : Fin V → Rat),
        (∀ b, PSD (X b)) ∧
        (∀ k, rsum B (fun b => innerMat (C b k) (X b)) + rsum V (fun v => F v k * z v) = rhs k) := by
  intro h
  obtain ⟨X, z, hX, hfeas⟩ := h
  exact farkas_contradiction C F rhs y z X hX W gram hstat hfeas hneg
