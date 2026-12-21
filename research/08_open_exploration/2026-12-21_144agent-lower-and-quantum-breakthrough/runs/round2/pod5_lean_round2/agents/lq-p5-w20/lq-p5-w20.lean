import Init
import Init.Omega

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  have h : a + n - a = n := by omega
  rw [h, Nat.mod_self]
  exact Nat.zero_min _

theorem p5Cyc_lt_of_mod_left {N a b t K : Nat}
    (hm : (a + N - b) % N = t) (ht : t < K) : p5Cyc N a b < K := by
  unfold p5Cyc
  rw [hm]
  exact Nat.lt_of_le_of_lt (Nat.min_le_left t (N - t)) ht

theorem p5Cyc_lt_of_mod_right {N a b t K : Nat}
    (hm : (a + N - b) % N = t) (ht : N - t < K) : p5Cyc N a b < K := by
  unfold p5Cyc
  rw [hm]
  exact Nat.lt_of_le_of_lt (Nat.min_le_right t (N - t)) ht

theorem p5Cyc7_lt_two_cases (a b : Fin 7) (h : p5Cyc 7 a.val b.val < 2) :
    a.val = b.val ∨ a.val = b.val + 1 ∨ b.val = a.val + 1 ∨
      (a.val = 0 ∧ b.val = 6) ∨ (b.val = 0 ∧ a.val = 6) := by
  revert h
  revert a b
  exact of_decide_eq_true rfl

private theorem mod_eq_add_mul {N t k : Nat} (ht : t < N) :
    (t + N * k) % N = t := by
  rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt ht]

private theorem mod_eq_of_lt {N t : Nat} (ht : t < N) : t % N = t := Nat.mod_eq_of_lt ht

theorem p5Floor_lt_nat (q : Nat) (hq : 0 < q) (u v : Nat)
    (hu : u < 7 * q) (hv : v < 7 * q)
    (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q := by
  let a := u / q
  let b := v / q
  let r := u % q
  let s := v % q
  have hu' : q * a + r = u := Nat.div_add_mod u q
  have hv' : q * b + s = v := Nat.div_add_mod v q
  have hr : r < q := Nat.mod_lt u hq
  have hs : s < q := Nat.mod_lt v hq
  have ha : a < 7 := by
    have h1 : u < q * 7 := by rw [Nat.mul_comm q 7]; exact hu
    exact Nat.div_lt_of_lt_mul h1
  have hb : b < 7 := by
    have h1 : v < q * 7 := by rw [Nat.mul_comm q 7]; exact hv
    exact Nat.div_lt_of_lt_mul h1
  have hcases := p5Cyc7_lt_two_cases ⟨a, ha⟩ ⟨b, hb⟩ h
  -- helper: rewrite u and v
  rcases hcases with hab | hab | hab | ⟨hab1, hab2⟩ | ⟨hab1, hab2⟩
  · -- a = b
    simp at hab
    rw [← hab] at hv'
    by_cases hrs : s ≤ r
    · have hmod : (u + 7 * q - v) % (7 * q) = r - s := by
        have heq : u + 7*q - v = (r - s) + 7*q*1 := by omega
        rw [heq, mod_eq_add_mul]
        omega
      exact p5Cyc_lt_of_mod_left hmod (by omega)
    · have hmod : (u + 7 * q - v) % (7 * q) = 7*q - (s - r) := by
        have heq : u + 7*q - v = 7*q - (s - r) := by omega
        rw [heq, mod_eq_of_lt]
        omega
      exact p5Cyc_lt_of_mod_right (K := 2*q) hmod (by omega)
  · -- a = b + 1
    simp at hab
    rw [hab, Nat.mul_succ] at hu'
    by_cases hrs : s ≤ r
    · have heq : u + 7*q - v = (q + r - s) + 7*q*1 := by omega
      have hmod : (u + 7*q - v) % (7*q) = q + r - s := by
        rw [heq, mod_eq_add_mul]
        omega
      exact p5Cyc_lt_of_mod_left (K := 2*q) hmod (by omega)
    · have heq : u + 7*q - v = (q + r - s) + 7*q*1 := by omega
      have hmod : (u + 7*q - v) % (7*q) = q + r - s := by
        rw [heq, mod_eq_add_mul]
        omega
      exact p5Cyc_lt_of_mod_left (K := 2*q) hmod (by omega)
  · -- b = a + 1
    simp at hab
    rw [hab, Nat.mul_succ] at hv'
    by_cases hrs : s ≤ r
    · have heq : u + 7*q - v = 7*q - (q - (r - s)) := by omega
      have hmod : (u + 7*q - v) % (7*q) = 7*q - (q - (r - s)) := by
        rw [heq, mod_eq_of_lt]
        omega
      exact p5Cyc_lt_of_mod_right (K := 2*q) hmod (by omega)
    · have heq : u + 7*q - v = 7*q - (q + (s - r)) := by omega
      have hmod : (u + 7*q - v) % (7*q) = 7*q - (q + (s - r)) := by
        rw [heq, mod_eq_of_lt]
        omega
      exact p5Cyc_lt_of_mod_right (K := 2*q) hmod (by omega)
  · -- a = 0, b = 6
    simp at hab1 hab2
    rw [hab1, Nat.mul_zero, Nat.zero_add] at hu'
    rw [hab2, Nat.mul_comm q 6] at hv'
    by_cases hrs : s ≤ r
    · have heq : u + 7*q - v = (q + r - s) := by omega
      have hmod : (u + 7*q - v) % (7*q) = q + r - s := by
        rw [heq, mod_eq_of_lt]
        omega
      exact p5Cyc_lt_of_mod_left (K := 2*q) hmod (by omega)
    · have heq : u + 7*q - v = (q + r - s) := by omega
      have hmod : (u + 7*q - v) % (7*q) = q + r - s := by
        rw [heq, mod_eq_of_lt]
        omega
      exact p5Cyc_lt_of_mod_left (K := 2*q) hmod (by omega)
  · -- b = 0, a = 6
    simp at hab1 hab2
    rw [hab1, Nat.mul_zero, Nat.zero_add] at hv'
    rw [hab2, Nat.mul_comm q 6] at hu'
    by_cases hrs : s ≤ r
    · have heq : u + 7*q - v = (6*q + r - s) + 7*q*1 := by omega
      have hmod : (u + 7*q - v) % (7*q) = 6*q + r - s := by
        rw [heq, mod_eq_add_mul]
        omega
      exact p5Cyc_lt_of_mod_right (K := 2*q) hmod (by omega)
    · have heq : u + 7*q - v = (6*q + r - s) + 7*q*1 := by omega
      have hmod : (u + 7*q - v) % (7*q) = 6*q + r - s := by
        rw [heq, mod_eq_add_mul]
        omega
      exact p5Cyc_lt_of_mod_right (K := 2*q) hmod (by omega)

theorem p5Floor_lt (q : Nat) (hq : 0 < q) (u v : Fin (7 * q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7 * q) u.val v.val < 2 * q :=
  p5Floor_lt_nat q hq u.val v.val u.isLt v.isLt h

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Two `Z_7^d` points are confusable if every coordinate is equal or adjacent in `C_7`. -/
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

/-- A packing is a nodup list with no distinct confusable pair. -/
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Theta(C_7) >= M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Append two discrete points across a dimension sum. -/
def p5ProdPoint {m n : Nat} (x : Z7Point m) (y : Z7Point n) : Z7Point (m + n) :=
  Fin.addCases (motive := fun _ => Fin 7) x y

theorem p5ProdPoint_fst {m n : Nat} {x x' : Z7Point m} {y y' : Z7Point n}
    (h : p5ProdPoint x y = p5ProdPoint x' y') : x = x' := by
  funext i
  have hi := congrFun h (Fin.castAdd n i)
  simpa [p5ProdPoint] using hi

theorem p5ProdPoint_snd {m n : Nat} {x x' : Z7Point m} {y y' : Z7Point n}
    (h : p5ProdPoint x y = p5ProdPoint x' y') : y = y' := by
  funext j
  have hj := congrFun h (Fin.natAdd m j)
  simpa [p5ProdPoint] using hj

/-- Cartesian product of two discrete packing lists. -/
def p5TensorList {m n : Nat} (S : List (Z7Point m)) (T : List (Z7Point n)) :
    List (Z7Point (m + n)) :=
  S.flatMap (fun x => T.map (fun y => p5ProdPoint x y))

theorem p5List_sum_map_const {α : Type} (l : List α) (c : Nat) :
    (l.map (fun _ => c)).sum = l.length * c := by
  induction l with
  | nil => simp
  | cons a t ih =>
      simp [List.sum_cons, ih, Nat.add_mul]
      omega

theorem p5TensorList_length {m n : Nat} (S : List (Z7Point m)) (T : List (Z7Point n)) :
    (p5TensorList S T).length = S.length * T.length := by
  unfold p5TensorList
  rw [List.length_flatMap]
  have hmap :
      (List.map (fun x : Z7Point m => (T.map (fun y => p5ProdPoint x y)).length) S)
        = List.map (fun _ : Z7Point m => T.length) S := by
    apply List.map_congr_left
    intro x hx
    rw [List.length_map]
  rw [hmap, p5List_sum_map_const]

theorem p5TensorList_mem {m n : Nat} {S : List (Z7Point m)} {T : List (Z7Point n)}
    {z : Z7Point (m + n)} :
    z ∈ p5TensorList S T ↔
      ∃ x, x ∈ S ∧ ∃ y, y ∈ T ∧ z = p5ProdPoint x y := by
  unfold p5TensorList
  rw [List.mem_flatMap]
  constructor
  · rintro ⟨x, hx, hz⟩
    rw [List.mem_map] at hz
    rcases hz with ⟨y, hy, rfl⟩
    exact ⟨x, hx, y, hy, rfl⟩
  · rintro ⟨x, hx, y, hy, rfl⟩
    exact ⟨x, hx, by rw [List.mem_map]; exact ⟨y, hy, rfl⟩⟩

theorem p5TensorList_nodup {m n : Nat} {S : List (Z7Point m)} {T : List (Z7Point n)}
    (hS : S.Nodup) (hT : T.Nodup) : (p5TensorList S T).Nodup := by
  unfold p5TensorList
  unfold List.Nodup
  rw [List.pairwise_flatMap]
  constructor
  · intro x hx
    rw [List.pairwise_map]
    refine List.Pairwise.imp ?_ (by simpa [List.Nodup] using hT)
    intro y y' hyy' heq
    exact hyy' (p5ProdPoint_snd heq)
  · refine List.Pairwise.imp ?_ (by simpa [List.Nodup] using hS)
    intro x x' hxx' z hz z' hz' heq
    rw [List.mem_map] at hz hz'
    rcases hz with ⟨y, hy, rfl⟩
    rcases hz' with ⟨y', hy', rfl⟩
    exact hxx' (p5ProdPoint_fst heq)

theorem p5TensorList_conflict_eq {m n : Nat} {S : List (Z7Point m)} {T : List (Z7Point n)}
    (hS : p5Z7Packing m S) (hT : p5Z7Packing n T)
    {z z' : Z7Point (m + n)} (hz : z ∈ p5TensorList S T) (hz' : z' ∈ p5TensorList S T)
    (hc : p5Z7Conflict (m + n) z z') : z = z' := by
  rw [p5TensorList_mem] at hz hz'
  rcases hz with ⟨x, hxS, y, hyT, rfl⟩
  rcases hz' with ⟨x', hxS', y', hyT', rfl⟩
  have hcx : p5Z7Conflict m x x' := fun i => by
    have hi := hc (Fin.castAdd n i)
    simpa [p5ProdPoint] using hi
  have hcy : p5Z7Conflict n y y' := fun j => by
    have hj := hc (Fin.natAdd m j)
    simpa [p5ProdPoint] using hj
  have hxeq : x = x' := by
    by_cases hxx : x = x'
    · exact hxx
    · exact False.elim (hS.2 x hxS x' hxS' hxx hcx)
  have hyeq : y = y' := by
    by_cases hyy : y = y'
    · exact hyy
    · exact False.elim (hT.2 y hyT y' hyT' hyy hcy)
  rw [hxeq, hyeq]

theorem p5TensorPacking {m n : Nat} {S : List (Z7Point m)} {T : List (Z7Point n)}
    (hS : p5Z7Packing m S) (hT : p5Z7Packing n T) :
    p5Z7Packing (m + n) (p5TensorList S T) := by
  refine ⟨p5TensorList_nodup hS.1 hT.1, ?_⟩
  intro z hz z' hz' hzz' hc
  exact hzz' (p5TensorList_conflict_eq hS hT hz hz' hc)

/-- The unique point of `Z_7^0`. -/
def p5ZeroZ7Point : Z7Point 0 := fun i => Fin.elim0 i

theorem p5ZeroPacking : p5Z7Packing 0 [p5ZeroZ7Point] := by
  constructor
  · simp
  · intro x hx y hy hxy
    simp at hx hy
    subst hx
    subst hy
    exact False.elim (hxy rfl)

/-- `k`-fold Cartesian power of a discrete packing. -/
def p5PowList {d : Nat} (S0 : List (Z7Point d)) : (k : Nat) → List (Z7Point (d * k))
  | 0 => [p5ZeroZ7Point]
  | k + 1 => p5TensorList (p5PowList S0 k) S0

theorem p5PowList_length {d : Nat} (S0 : List (Z7Point d)) :
    ∀ k : Nat, (p5PowList S0 k).length = S0.length ^ k
  | 0 => by simp [p5PowList]
  | k + 1 => by
      change (p5TensorList (p5PowList S0 k) S0).length = S0.length ^ (k + 1)
      rw [p5TensorList_length, p5PowList_length S0 k, Nat.pow_succ]

theorem p5PowList_packing {d : Nat} {S0 : List (Z7Point d)} (h : p5Z7Packing d S0) :
    ∀ k : Nat, p5Z7Packing (d * k) (p5PowList S0 k)
  | 0 => p5ZeroPacking
  | k + 1 => p5TensorPacking (p5PowList_packing h k) h

/-- Discrete certificate: a `Z_7^d` packing of size `M` certifies `Theta(C_7) >= M^(1/d)`. -/
theorem p5DiscreteCertificate_thetaGe (d : Nat) (pts : List (Z7Point d))
    (hp : p5Z7Packing d pts) : ThetaGe pts.length d := by
  intro k
  exact ⟨p5PowList pts k, p5PowList_packing hp k, p5PowList_length pts k⟩

/-- Discrete certificate with explicit nodup and coordinatewise separation hypotheses. -/
theorem p5DiscreteCertificate_thetaGe_of_sep (d : Nat) (pts : List (Z7Point d))
    (hnodup : pts.Nodup)
    (hsep : ∀ x ∈ pts, ∀ y ∈ pts, x ≠ y → ∃ i : Fin d, 2 ≤ p5Cyc 7 (x i).val (y i).val) :
    ThetaGe pts.length d := by
  refine p5DiscreteCertificate_thetaGe d pts ⟨hnodup, ?_⟩
  intro x hx y hy hxy hc
  rcases hsep x hx y hy hxy with ⟨i, hi⟩
  have hlt := hc i
  omega

/-- Total floor point: coordinate `x i / q` when it is below 7, with a dummy value otherwise. -/
def p5FloorPoint (q d : Nat) (x : Fin d → Nat) : Z7Point d :=
  fun i => if h : x i / q < 7 then ⟨x i / q, h⟩ else ⟨0, by omega⟩

theorem p5FloorPoint_val {q d : Nat} (_hq : 0 < q) {x : Fin d → Nat}
    (hx : ∀ i, x i < 7 * q) (i : Fin d) :
    (p5FloorPoint q d x i).val = x i / q := by
  have hlt : x i / q < 7 := by
    have h1 : x i < q * 7 := by rw [Nat.mul_comm q 7]; exact hx i
    exact Nat.div_lt_of_lt_mul h1
  simp [p5FloorPoint, hlt]

/-- Torus certificate in raw numerator presentation: `pts` are numerators over the
common denominator `2q`; coordinate range `< 7q` and cyclic separation `>= 2q` in
some coordinate yield `Theta(C_7) >= pts.length^(1/d)`. -/
theorem p5TorusCertificate_thetaGe (q d : Nat) (hq : 0 < q)
    (pts : List (Fin d → Nat))
    (hrange : ∀ x ∈ pts, ∀ i, x i < 7 * q) (hnodup : pts.Nodup)
    (hsep : ∀ x ∈ pts, ∀ y ∈ pts, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)) :
    ThetaGe pts.length d := by
  have hmap_nodup : (pts.map (fun x => p5FloorPoint q d x)).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    refine List.Pairwise.imp_of_mem (fun {x y} hx hy hxy => ?_)
      (by simpa [List.Nodup] using hnodup)
    intro heq
    rcases hsep x hx y hy hxy with ⟨i, hi⟩
    have hxi := p5FloorPoint_val hq (hrange x hx) i
    have hyi := p5FloorPoint_val hq (hrange y hy) i
    have hEqVal : (p5FloorPoint q d x i).val = (p5FloorPoint q d y i).val := by
      have := congrArg (fun p : Z7Point d => (p i).val) heq
      simpa using this
    rw [hxi, hyi] at hEqVal
    have hcyc7 : p5Cyc 7 (x i / q) (y i / q) < 2 := by
      rw [hEqVal, p5Cyc_self]
      omega
    have hlt := p5Floor_lt_nat q hq (x i) (y i) (hrange x hx i) (hrange y hy i) hcyc7
    omega
  have hmap_pack : p5Z7Packing d (pts.map (fun x => p5FloorPoint q d x)) := by
    refine ⟨hmap_nodup, ?_⟩
    intro A hA B hB hAB hconf
    rw [List.mem_map] at hA hB
    rcases hA with ⟨x, hx, rfl⟩
    rcases hB with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := by
      intro hxy
      exact hAB (by rw [hxy])
    rcases hsep x hx y hy hxy with ⟨i, hi⟩
    have hxi := p5FloorPoint_val hq (hrange x hx) i
    have hyi := p5FloorPoint_val hq (hrange y hy) i
    have hconfi := hconf i
    rw [hxi, hyi] at hconfi
    have hlt := p5Floor_lt_nat q hq (x i) (y i) (hrange x hx i) (hrange y hy i) hconfi
    omega
  have hth := p5DiscreteCertificate_thetaGe d (pts.map (fun x => p5FloorPoint q d x)) hmap_pack
  rw [List.length_map] at hth
  exact hth

end Pod5

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Cyc_lt_of_mod_left
#print axioms Pod5.p5Cyc_lt_of_mod_right
#print axioms Pod5.p5Cyc7_lt_two_cases
#print axioms Pod5.p5Floor_lt_nat
#print axioms Pod5.p5Floor_lt
#print axioms Pod5.p5ProdPoint_fst
#print axioms Pod5.p5ProdPoint_snd
#print axioms Pod5.p5List_sum_map_const
#print axioms Pod5.p5TensorList_length
#print axioms Pod5.p5TensorList_mem
#print axioms Pod5.p5TensorList_nodup
#print axioms Pod5.p5TensorList_conflict_eq
#print axioms Pod5.p5TensorPacking
#print axioms Pod5.p5ZeroPacking
#print axioms Pod5.p5PowList_length
#print axioms Pod5.p5PowList_packing
#print axioms Pod5.p5DiscreteCertificate_thetaGe
#print axioms Pod5.p5DiscreteCertificate_thetaGe_of_sep
#print axioms Pod5.p5FloorPoint_val
#print axioms Pod5.p5TorusCertificate_thetaGe
