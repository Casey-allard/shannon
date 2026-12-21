import Init
import Init.Omega

/-!
# `lq-p5-w19.lean` — Torus packing supermultiplicativity

Pod 5 (pure Lean 4.32.2, `Init` only), worker `lq-p5-w19`.

We formalize the exact rational continuous-torus packing notation of
`WORKER_BRIEF.md` §3 and prove that rational torus packings are
supermultiplicative at the packing level:

  * `p5Cyc_mul` — grid-refinement (coordinate-scaling) identity for the cyclic
    distance on `Z/n`;
  * `p5TorusConflict_prod_iff` — conflict splitting for the Cartesian product
    point `(x, y) ↦ (q2 • x, q1 • y)` in resolution `q1 * q2` and dimension
    `d1 + d2`;
  * `p5ProdList_packing` — the product list of two packings is a packing;
  * `p5ProdList_length` — its length is `S.length * T.length`;
  * `p5TorusPacking_product` — the main existence statement;
  * `p5TorusPacking_product_same` — the equal-resolution specialization.

Kernel-checked with `Init` only.
-/

namespace Pod5

/-! ## Canonical definitions (WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## 1. Grid-refinement lemma (coordinate scaling) -/

/-- **Grid-refinement identity.** Scaling both numerators and the modulus by
the same factor `m` multiplies the cyclic distance by `m`. -/
theorem p5Cyc_mul (n m a b : Nat) :
    p5Cyc (n * m) (a * m) (b * m) = m * p5Cyc n a b := by
  unfold p5Cyc
  dsimp only
  have hsub : a * m + n * m - b * m = (a + n - b) * m := by
    rw [← Nat.add_mul, Nat.sub_mul]
  rw [hsub]
  rw [Nat.mul_mod_mul_right m (a + n - b) n]
  rw [← Nat.sub_mul n ((a + n - b) % n) m]
  rw [Nat.mul_min_mul_right ((a + n - b) % n) (n - (a + n - b) % n) m]
  exact Nat.mul_comm _ _

/-- Strict cyclic-distance form of the scaling identity. -/
theorem p5Cyc_scale_lt (base m a b k : Nat)
    (h : p5Cyc (base * m) (a * m) (b * m) < k * m) :
    p5Cyc base a b < k := by
  rw [p5Cyc_mul base m a b] at h
  rw [Nat.mul_comm k m] at h
  exact Nat.lt_of_mul_lt_mul_left h

/-- Refine a resolution-`q` torus point to resolution `q * m` by multiplying
every integer coordinate by `m`. -/
def p5RefinePoint {q m d : Nat} (hm : 0 < m) (x : TorusPoint q d) :
    TorusPoint (q * m) d :=
  fun i => ⟨(x i).val * m, by
    have hx := (x i).isLt
    have h : (x i).val * m < (7 * q) * m := (Nat.mul_lt_mul_right hm).2 hx
    rwa [Nat.mul_assoc] at h⟩

@[simp] theorem p5RefinePoint_val {q m d : Nat} (hm : 0 < m)
    (x : TorusPoint q d) (i : Fin d) :
    (p5RefinePoint hm x i).val = (x i).val * m := rfl

theorem p5RefinePoint_injective {q m d : Nat} (hm : 0 < m) :
    ∀ x y : TorusPoint q d, p5RefinePoint hm x = p5RefinePoint hm y → x = y := by
  intro x y h
  funext i
  apply Fin.ext
  have hv : (p5RefinePoint hm x i).val = (p5RefinePoint hm y i).val :=
    congrArg (fun f => (f i).val) h
  simp only [p5RefinePoint_val] at hv
  exact Nat.mul_right_cancel hm hv

/-- Refining both points preserves conflicts exactly. -/
theorem p5TorusConflict_refine_iff {q m d : Nat} (hm : 0 < m)
    (x y : TorusPoint q d) :
    p5TorusConflict (q * m) d (p5RefinePoint hm x) (p5RefinePoint hm y) ↔
      p5TorusConflict q d x y := by
  constructor
  · intro h i
    have hc := h i
    simp only [p5RefinePoint_val] at hc
    rw [← Nat.mul_assoc 7 q m] at hc
    rw [p5Cyc_mul (7 * q) m (x i).val (y i).val] at hc
    have hb : 2 * (q * m) = m * (2 * q) := by
      rw [← Nat.mul_assoc 2 q m, Nat.mul_comm (2 * q) m]
    rw [hb] at hc
    exact (Nat.mul_lt_mul_left hm).1 hc
  · intro h i
    have hc := h i
    have hmul : m * p5Cyc (7 * q) (x i).val (y i).val < m * (2 * q) :=
      (Nat.mul_lt_mul_left hm).2 hc
    rw [← p5Cyc_mul (7 * q) m (x i).val (y i).val] at hmul
    have hb : 2 * (q * m) = m * (2 * q) := by
      rw [← Nat.mul_assoc 2 q m, Nat.mul_comm (2 * q) m]
    rw [hb]
    simp only [p5RefinePoint_val]
    rw [← Nat.mul_assoc 7 q m]
    exact hmul

/-- Grid refinement preserves torus packings (same cardinality). -/
theorem p5TorusPacking_refine {q m d : Nat} (hm : 0 < m)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
    p5TorusPacking (q * m) d (S.map (p5RefinePoint hm)) := by
  constructor
  · have hSp : S.Pairwise (fun a b => a ≠ b) := hS.1
    rw [List.nodup_iff_pairwise_ne, List.pairwise_map]
    exact hSp.imp (fun {a b} hab heq => hab (p5RefinePoint_injective hm a b heq))
  · intro x hx y hy hxy hconf
    rw [List.mem_map] at hx hy
    obtain ⟨a, ha, rfl⟩ := hx
    obtain ⟨b, hb, rfl⟩ := hy
    rw [p5TorusConflict_refine_iff hm] at hconf
    exact hS.2 a ha b hb (fun hab => hxy (by rw [hab])) hconf

/-! ## 2. Cartesian concatenation and conflict splitting -/

/-- Cartesian product of torus points: the first block is refined by `q2`, the
second block by `q1`, giving a point at resolution `q1 * q2` in dimension
`d1 + d2`. -/
def p5ProdPoint {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) :
    TorusPoint (q1 * q2) (d1 + d2) :=
  fun i =>
    Fin.addCases
      (fun i1 => ⟨(x i1).val * q2, by
        have hx := (x i1).isLt
        have h : (x i1).val * q2 < (7 * q1) * q2 := (Nat.mul_lt_mul_right hq2).2 hx
        rwa [Nat.mul_assoc] at h⟩)
      (fun i2 => ⟨(y i2).val * q1, by
        have hy := (y i2).isLt
        have h : (y i2).val * q1 < (7 * q2) * q1 := (Nat.mul_lt_mul_right hq1).2 hy
        rw [Nat.mul_assoc, Nat.mul_comm q2 q1] at h
        exact h⟩)
      i

@[simp] theorem p5ProdPoint_castAdd {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) (i : Fin d1) :
    (p5ProdPoint hq1 hq2 x y (Fin.castAdd d2 i)).val = (x i).val * q2 := by
  simp [p5ProdPoint]

@[simp] theorem p5ProdPoint_natAdd {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) (j : Fin d2) :
    (p5ProdPoint hq1 hq2 x y (Fin.natAdd d1 j)).val = (y j).val * q1 := by
  simp [p5ProdPoint]

/-- **Injection.** The product point determines both factors. -/
theorem p5ProdPoint_injective {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x x' : TorusPoint q1 d1) (y y' : TorusPoint q2 d2)
    (h : p5ProdPoint hq1 hq2 x y = p5ProdPoint hq1 hq2 x' y') :
    x = x' ∧ y = y' := by
  constructor
  · funext i1
    apply Fin.ext
    have hv : (p5ProdPoint hq1 hq2 x y (Fin.castAdd d2 i1)).val =
        (p5ProdPoint hq1 hq2 x' y' (Fin.castAdd d2 i1)).val :=
      congrArg (fun f => (f (Fin.castAdd d2 i1)).val) h
    simp only [p5ProdPoint_castAdd] at hv
    exact Nat.mul_right_cancel hq2 hv
  · funext i2
    apply Fin.ext
    have hv : (p5ProdPoint hq1 hq2 x y (Fin.natAdd d1 i2)).val =
        (p5ProdPoint hq1 hq2 x' y' (Fin.natAdd d1 i2)).val :=
      congrArg (fun f => (f (Fin.natAdd d1 i2)).val) h
    simp only [p5ProdPoint_natAdd] at hv
    exact Nat.mul_right_cancel hq1 hv

/-- **Conflict splitting.** A conflict at the product resolution occurs exactly
when both factor conflicts occur at their own resolutions. -/
theorem p5TorusConflict_prod_iff {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x x' : TorusPoint q1 d1) (y y' : TorusPoint q2 d2) :
    p5TorusConflict (q1 * q2) (d1 + d2)
        (p5ProdPoint hq1 hq2 x y) (p5ProdPoint hq1 hq2 x' y') ↔
      p5TorusConflict q1 d1 x x' ∧ p5TorusConflict q2 d2 y y' := by
  constructor
  · intro h
    constructor
    · intro i
      have hc := h (Fin.castAdd d2 i)
      simp only [p5ProdPoint_castAdd] at hc
      rw [← Nat.mul_assoc 7 q1 q2, ← Nat.mul_assoc 2 q1 q2] at hc
      exact p5Cyc_scale_lt (7 * q1) q2 (x i).val (x' i).val (2 * q1) hc
    · intro j
      have hc := h (Fin.natAdd d1 j)
      simp only [p5ProdPoint_natAdd] at hc
      rw [Nat.mul_comm q1 q2] at hc
      rw [← Nat.mul_assoc 7 q2 q1, ← Nat.mul_assoc 2 q2 q1] at hc
      exact p5Cyc_scale_lt (7 * q2) q1 (y j).val (y' j).val (2 * q2) hc
  · intro h i
    refine Fin.addCases (motive := fun i =>
      p5Cyc (7 * (q1 * q2)) ((p5ProdPoint hq1 hq2 x y i).val)
        ((p5ProdPoint hq1 hq2 x' y' i).val) < 2 * (q1 * q2)) ?_ ?_ i
    · intro i1
      simp only [p5ProdPoint_castAdd]
      have hm : q2 * p5Cyc (7 * q1) (x i1).val (x' i1).val < q2 * (2 * q1) :=
        (Nat.mul_lt_mul_left hq2).2 (h.1 i1)
      rw [← p5Cyc_mul (7 * q1) q2 (x i1).val (x' i1).val] at hm
      have hq : q2 * (2 * q1) = 2 * (q1 * q2) := by
        rw [Nat.mul_comm q2 (2 * q1), Nat.mul_assoc 2 q1 q2]
      rw [hq] at hm
      rw [Nat.mul_assoc 7 q1 q2] at hm
      exact hm
    · intro j
      simp only [p5ProdPoint_natAdd]
      have hm : q1 * p5Cyc (7 * q2) (y j).val (y' j).val < q1 * (2 * q2) :=
        (Nat.mul_lt_mul_left hq1).2 (h.2 j)
      rw [← p5Cyc_mul (7 * q2) q1 (y j).val (y' j).val] at hm
      have hq : q1 * (2 * q2) = 2 * (q1 * q2) := by
        rw [Nat.mul_comm q1 (2 * q2), Nat.mul_assoc 2 q2 q1, Nat.mul_comm q2 q1]
      rw [hq] at hm
      rw [Nat.mul_assoc 7 q2 q1, Nat.mul_comm q2 q1] at hm
      exact hm

/-- The concatenated Cartesian product list `U = S ⋈ T`. -/
def p5ProdList {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (S : List (TorusPoint q1 d1)) (T : List (TorusPoint q2 d2)) :
    List (TorusPoint (q1 * q2) (d1 + d2)) :=
  S.flatMap (fun x => T.map (fun y => p5ProdPoint hq1 hq2 x y))

/-- The product list of two packings is nodup. -/
theorem p5ProdList_nodup {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    {S : List (TorusPoint q1 d1)} {T : List (TorusPoint q2 d2)}
    (hS : p5TorusPacking q1 d1 S) (hT : p5TorusPacking q2 d2 T) :
    (p5ProdList hq1 hq2 S T).Nodup := by
  unfold p5ProdList
  rw [List.nodup_iff_pairwise_ne, List.pairwise_flatMap]
  constructor
  · intro x hx
    rw [List.pairwise_map]
    have hTp : T.Pairwise (fun a b => a ≠ b) := hT.1
    exact hTp.imp (fun {a b} hab heq => hab (p5ProdPoint_injective hq1 hq2 x x a b heq).2)
  · have hSp : S.Pairwise (fun a b => a ≠ b) := hS.1
    refine hSp.imp ?_
    intro x x' hxx u hu v hv huv
    rw [List.mem_map] at hu hv
    obtain ⟨y, hy, rfl⟩ := hu
    obtain ⟨y', hy', rfl⟩ := hv
    exact hxx (p5ProdPoint_injective hq1 hq2 x x' y y' huv).1

/-- The product list is conflict-free. -/
theorem p5ProdList_conflict_free {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    {S : List (TorusPoint q1 d1)} {T : List (TorusPoint q2 d2)}
    (hS : p5TorusPacking q1 d1 S) (hT : p5TorusPacking q2 d2 T) :
    ∀ u ∈ p5ProdList hq1 hq2 S T, ∀ v ∈ p5ProdList hq1 hq2 S T,
      u ≠ v → ¬ p5TorusConflict (q1 * q2) (d1 + d2) u v := by
  intro u hu v hv huv hconf
  unfold p5ProdList at hu hv
  rw [List.mem_flatMap] at hu hv
  obtain ⟨x, hxS, hu⟩ := hu
  obtain ⟨x', hxS', hv⟩ := hv
  rw [List.mem_map] at hu hv
  obtain ⟨y, hyT, rfl⟩ := hu
  obtain ⟨y', hyT', rfl⟩ := hv
  obtain ⟨hcx, hcy⟩ := (p5TorusConflict_prod_iff hq1 hq2 x x' y y').1 hconf
  by_cases hxx : x = x'
  · subst hxx
    by_cases hyy : y = y'
    · subst hyy
      exact huv rfl
    · exact hT.2 y hyT y' hyT' hyy hcy
  · exact hS.2 x hxS x' hxS' hxx hcx

/-- **Cartesian concatenation preserves packings.** -/
theorem p5ProdList_packing {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    {S : List (TorusPoint q1 d1)} {T : List (TorusPoint q2 d2)}
    (hS : p5TorusPacking q1 d1 S) (hT : p5TorusPacking q2 d2 T) :
    p5TorusPacking (q1 * q2) (d1 + d2) (p5ProdList hq1 hq2 S T) :=
  ⟨p5ProdList_nodup hq1 hq2 hS hT,
   p5ProdList_conflict_free hq1 hq2 hS hT⟩

/-- The product list has the product cardinality. -/
theorem p5ProdList_length {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (S : List (TorusPoint q1 d1)) (T : List (TorusPoint q2 d2)) :
    (p5ProdList hq1 hq2 S T).length = S.length * T.length := by
  unfold p5ProdList
  rw [List.length_flatMap]
  have hmap :
      List.map (fun x => (List.map (fun y => p5ProdPoint hq1 hq2 x y) T).length) S =
        List.map (fun _ => T.length) S := by
    apply List.map_congr_left
    intro x _
    simp
  rw [hmap, List.map_const', List.sum_replicate_nat]

/-! ## 3. Main theorem: supermultiplicativity of torus packing numbers -/

/-- **Torus packing supermultiplicativity (packing level).** A resolution-`q1`
packing of size `|S|` in dimension `d1` and a resolution-`q2` packing of size
`|T|` in dimension `d2` concatenate to a resolution-`q1*q2` packing of size
`|S| * |T|` in dimension `d1 + d2`. -/
theorem p5TorusPacking_product {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    {S : List (TorusPoint q1 d1)} {T : List (TorusPoint q2 d2)}
    (hS : p5TorusPacking q1 d1 S) (hT : p5TorusPacking q2 d2 T) :
    ∃ U : List (TorusPoint (q1 * q2) (d1 + d2)),
      p5TorusPacking (q1 * q2) (d1 + d2) U ∧ U.length = S.length * T.length :=
  ⟨p5ProdList hq1 hq2 S T,
   p5ProdList_packing hq1 hq2 hS hT,
   p5ProdList_length hq1 hq2 S T⟩

/-- Equal-resolution specialization: `q1 = q2 = q` gives resolution `q * q`. -/
theorem p5TorusPacking_product_same {q d1 d2 : Nat} (hq : 0 < q)
    {S : List (TorusPoint q d1)} {T : List (TorusPoint q d2)}
    (hS : p5TorusPacking q d1 S) (hT : p5TorusPacking q d2 T) :
    ∃ U : List (TorusPoint (q * q) (d1 + d2)),
      p5TorusPacking (q * q) (d1 + d2) U ∧ U.length = S.length * T.length :=
  p5TorusPacking_product (q1 := q) (q2 := q) hq hq hS hT

/-! ## 4. Axiom audit -/

#print axioms p5Cyc_mul
#print axioms p5Cyc_scale_lt
#print axioms p5RefinePoint_val
#print axioms p5RefinePoint_injective
#print axioms p5TorusConflict_refine_iff
#print axioms p5TorusPacking_refine
#print axioms p5ProdPoint_castAdd
#print axioms p5ProdPoint_natAdd
#print axioms p5ProdPoint_injective
#print axioms p5TorusConflict_prod_iff
#print axioms p5ProdList_nodup
#print axioms p5ProdList_conflict_free
#print axioms p5ProdList_packing
#print axioms p5ProdList_length
#print axioms p5TorusPacking_product
#print axioms p5TorusPacking_product_same

end Pod5
