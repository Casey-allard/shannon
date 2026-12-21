import Init
import Init.Omega

namespace Pod5

/-! ## Canonical vocabulary (from WORKER_BRIEF §3) -/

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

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

/-! ## Cyclic-distance small lemmas -/

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  change min ((a + n - a) % n) (n - ((a + n - a) % n)) = 0
  have h : a + n - a = n := by omega
  rw [h, Nat.mod_self]
  simp

theorem p5Cyc_of_le {n a b : Nat} (hb : b < n) (h : a ≤ b) :
    p5Cyc n a b = min (b - a) (n - (b - a)) := by
  change min ((a + n - b) % n) (n - ((a + n - b) % n)) =
    min (b - a) (n - (b - a))
  have hsub : a + n - b = n - (b - a) := by omega
  rw [hsub]
  by_cases heq : a = b
  · have h0 : b - a = 0 := by omega
    rw [h0]
    simp
  · have hlt2 : n - (b - a) < n := by omega
    rw [Nat.mod_eq_of_lt hlt2]
    have h2 : n - (n - (b - a)) = b - a := by omega
    rw [h2, Nat.min_comm]

theorem p5Cyc_of_ge {n a b : Nat} (ha : a < n) (h : b ≤ a) :
    p5Cyc n a b = min (a - b) (n - (a - b)) := by
  change min ((a + n - b) % n) (n - ((a + n - b) % n)) =
    min (a - b) (n - (a - b))
  have hEq : a + n - b = (a - b) + n := by omega
  rw [hEq, Nat.add_mod_right]
  have hlt : a - b < n := by omega
  rw [Nat.mod_eq_of_lt hlt]

/-! ## The floor lemma: resolution-`q` packing maps to a `Z_7^d` packing -/

theorem p5Cyc_floor_abstract {q a b r s U V : Nat} (hq : 0 < q)
    (ha : a < 7) (hb : b < 7) (hr : r < q) (hs : s < q)
    (hU : U = a * q + r) (hV : V = b * q + s)
    (hU7 : U < 7 * q) (hV7 : V < 7 * q)
    (h : p5Cyc 7 a b < 2) :
    p5Cyc (7 * q) U V < 2 * q := by
  by_cases hab : a ≤ b
  · rw [p5Cyc_of_le hb hab] at h
    have hdisj : (a = b) ∨ (a + 1 = b) ∨ (a = 0 ∧ b = 6) := by omega
    rcases hdisj with h1 | h2 | h3
    · subst h1
      by_cases huv : U ≤ V
      · rw [p5Cyc_of_le hV7 huv]
        omega
      · rw [p5Cyc_of_ge hU7 (by omega)]
        omega
    · subst h2
      rw [Nat.add_mul, Nat.one_mul] at hV
      have hlt : U < V := by omega
      rw [p5Cyc_of_le hV7 (by omega)]
      omega
    · rcases h3 with ⟨h3a, h3b⟩
      subst h3a
      subst h3b
      have hlt : U < V := by omega
      rw [p5Cyc_of_le hV7 (by omega)]
      omega
  · have hba : b ≤ a := by omega
    rw [p5Cyc_of_ge ha hba] at h
    have hdisj : (b = a) ∨ (b + 1 = a) ∨ (a = 6 ∧ b = 0) := by omega
    rcases hdisj with h1 | h2 | h3
    · subst h1
      by_cases huv : U ≤ V
      · rw [p5Cyc_of_le hV7 huv]
        omega
      · rw [p5Cyc_of_ge hU7 (by omega)]
        omega
    · subst h2
      rw [Nat.add_mul, Nat.one_mul] at hU
      have hlt : V < U := by omega
      rw [p5Cyc_of_ge hU7 (by omega)]
      omega
    · rcases h3 with ⟨h3a, h3b⟩
      subst h3a
      subst h3b
      have hlt : V < U := by omega
      rw [p5Cyc_of_ge hU7 (by omega)]
      omega

theorem p5Cyc_floor_lemma {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7 * q) u.val v.val < 2 * q := by
  have hu : u.val = (u.val / q) * q + u.val % q := by
    have hdm := Nat.div_add_mod u.val q
    rw [Nat.mul_comm q (u.val / q)] at hdm
    exact hdm.symm
  have hv : v.val = (v.val / q) * q + v.val % q := by
    have hdm := Nat.div_add_mod v.val q
    rw [Nat.mul_comm q (v.val / q)] at hdm
    exact hdm.symm
  have hr : u.val % q < q := Nat.mod_lt _ hq
  have hs : v.val % q < q := Nat.mod_lt _ hq
  have ha7 : u.val / q < 7 := by
    apply Nat.div_lt_of_lt_mul
    rw [Nat.mul_comm q 7]
    exact u.isLt
  have hb7 : v.val / q < 7 := by
    apply Nat.div_lt_of_lt_mul
    rw [Nat.mul_comm q 7]
    exact v.isLt
  exact p5Cyc_floor_abstract hq ha7 hb7 hr hs hu hv u.isLt v.isLt h

/-! ## The floor map from resolution-`q` torus points to `Z_7^d` -/

def floorMap (q d : Nat) (x : TorusPoint q d) : Z7Point d :=
  fun i => ⟨(x i).val / q, by
    apply Nat.div_lt_of_lt_mul
    rw [Nat.mul_comm q 7]
    exact (x i).isLt⟩

theorem floorMap_inj_on {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) :
    ∀ x ∈ S, ∀ y ∈ S, x ≠ y → floorMap q d x ≠ floorMap q d y := by
  intro x hx y hy hne heq
  have hconf : p5TorusConflict q d x y := by
    intro i
    have hval : (x i).val / q = (y i).val / q := by
      have h := congrArg (fun z : Z7Point d => (z i).val) heq
      exact h
    apply p5Cyc_floor_lemma hq (x i) (y i)
    rw [hval, p5Cyc_self]
    omega
  exact (hS.2 x hx y hy hne) hconf

theorem torus_to_z7_packing {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) :
    p5Z7Packing d (S.map (floorMap q d)) ∧
      (S.map (floorMap q d)).length = S.length := by
  constructor
  · constructor
    · rw [List.nodup_iff_pairwise_ne, List.pairwise_map]
      exact hS.1.imp_of_mem
        (fun {a b} ha hb hne => floorMap_inj_on hq hS a ha b hb hne)
    · intro u hu v hv hne hconf
      rw [List.mem_map] at hu hv
      obtain ⟨a, haS, rfl⟩ := hu
      obtain ⟨b, hbS, rfl⟩ := hv
      have hab : a ≠ b := by
        intro h
        apply hne
        rw [h]
      have hconf' : ∀ i : Fin d,
          p5Cyc 7 ((a i).val / q) ((b i).val / q) < 2 := by
        intro i
        have hi := hconf i
        simpa [floorMap] using hi
      exact (hS.2 a haS b hbS hab)
        (fun i => p5Cyc_floor_lemma hq (a i) (b i) (hconf' i))
  · exact List.length_map (floorMap q d)

/-! ## Cartesian-product packing (`Z_7^(d+e)` from `Z_7^d × Z_7^e`) -/

def z7Prod {d e : Nat} (x : Z7Point d) (y : Z7Point e) : Z7Point (d + e) :=
  Fin.addCases (fun i => x i) (fun j => y j)

theorem z7Prod_fst {d e : Nat} (x : Z7Point d) (y : Z7Point e) (i : Fin d) :
    z7Prod x y (Fin.castAdd e i) = x i := by
  unfold z7Prod
  exact Fin.addCases_left i

theorem z7Prod_snd {d e : Nat} (x : Z7Point d) (y : Z7Point e) (j : Fin e) :
    z7Prod x y (Fin.natAdd d j) = y j := by
  unfold z7Prod
  exact Fin.addCases_right j

def z7ProdList {d e : Nat} (S : List (Z7Point d)) (T : List (Z7Point e)) :
    List (Z7Point (d + e)) :=
  S.flatMap (fun x => T.map (fun y => z7Prod x y))

theorem z7ProdList_length {d e : Nat} (S : List (Z7Point d)) (T : List (Z7Point e)) :
    (z7ProdList S T).length = S.length * T.length := by
  unfold z7ProdList
  induction S with
  | nil => simp
  | cons x xs ih =>
      rw [List.flatMap_cons, List.length_append, List.length_map, ih]
      simp only [List.length_cons]
      rw [Nat.add_mul, Nat.one_mul]
      omega

theorem z7ProdList_nodup {d e : Nat} {S : List (Z7Point d)}
    {T : List (Z7Point e)} (hS : S.Nodup) (hT : T.Nodup) :
    (z7ProdList S T).Nodup := by
  unfold z7ProdList
  rw [List.nodup_iff_pairwise_ne, List.pairwise_flatMap]
  constructor
  · intro x hx
    rw [List.nodup_iff_pairwise_ne] at hT
    rw [List.pairwise_map]
    exact hT.imp (fun {y1 y2} hne heq => by
      apply hne
      funext j
      have h := congrArg (fun z : Z7Point (d + e) => z (Fin.natAdd d j)) heq
      simpa [z7Prod_snd] using h)
  · rw [List.nodup_iff_pairwise_ne] at hS
    exact hS.imp (fun {a1 a2} hne u hu v hv heq => by
      rw [List.mem_map] at hu hv
      obtain ⟨y1, hy1, rfl⟩ := hu
      obtain ⟨y2, hy2, rfl⟩ := hv
      apply hne
      funext i
      have h := congrArg (fun z : Z7Point (d + e) => z (Fin.castAdd e i)) heq
      simpa [z7Prod_fst] using h)

theorem z7ProdList_noconflict {d e : Nat} {S : List (Z7Point d)}
    {T : List (Z7Point e)} (hS : p5Z7Packing d S) (hT : p5Z7Packing e T) :
    ∀ u ∈ z7ProdList S T, ∀ v ∈ z7ProdList S T, u ≠ v →
      ¬ p5Z7Conflict (d + e) u v := by
  intro u hu v hv hne hconf
  unfold z7ProdList at hu hv
  rw [List.mem_flatMap] at hu hv
  obtain ⟨x1, hx1, hu1⟩ := hu
  obtain ⟨x2, hx2, hv1⟩ := hv
  rw [List.mem_map] at hu1 hv1
  obtain ⟨y1, hy1, rfl⟩ := hu1
  obtain ⟨y2, hy2, rfl⟩ := hv1
  by_cases hx : x1 = x2
  · subst hx
    have hyne : y1 ≠ y2 := by
      intro hy
      apply hne
      rw [hy]
    exact (hT.2 y1 hy1 y2 hy2 hyne) (fun j => by
      have hj := hconf (Fin.natAdd d j)
      simpa [z7Prod_snd] using hj)
  · exact (hS.2 x1 hx1 x2 hx2 hx) (fun i => by
      have hi := hconf (Fin.castAdd e i)
      simpa [z7Prod_fst] using hi)

theorem z7ProdList_packing {d e : Nat} {S : List (Z7Point d)}
    {T : List (Z7Point e)} (hS : p5Z7Packing d S) (hT : p5Z7Packing e T) :
    p5Z7Packing (d + e) (z7ProdList S T) :=
  ⟨z7ProdList_nodup hS.1 hT.1, z7ProdList_noconflict hS hT⟩

/-! ## From one packing to all tensor powers: `ThetaGe` -/

theorem z7_to_thetaGe {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
    ThetaGe S.length d := by
  intro k
  induction k with
  | zero =>
      refine ⟨[fun i => Fin.elim0 i], ?_, ?_⟩
      · constructor
        · simp
        · intro x hx y hy hne
          rw [List.mem_singleton] at hx hy
          exact absurd (hx.trans hy.symm) hne
      · simp
  | succ k ih =>
      obtain ⟨T, hTp, hTlen⟩ := ih
      have hdim : d * (k + 1) = d * k + d := by
        rw [Nat.mul_add, Nat.mul_one]
      rw [hdim]
      refine ⟨z7ProdList T S, z7ProdList_packing hTp hS, ?_⟩
      rw [z7ProdList_length, hTlen, Nat.pow_succ]

/-! ## Rational / decimal form `ThetaGeRat` -/

theorem thetaGe_to_rat {M d a b : Nat} (h : ThetaGe M d)
    (hineq : a ^ d ≤ M * b ^ d) : ThetaGeRat a b d := by
  intro k
  obtain ⟨S, hp, hlen⟩ := h k
  refine ⟨S, hp, ?_⟩
  rw [hlen]
  have hpow : (a ^ d) ^ k ≤ (M * b ^ d) ^ k :=
    Nat.pow_le_pow_left hineq k
  rw [← Nat.pow_mul a d k, Nat.mul_pow, ← Nat.pow_mul b d k] at hpow
  rw [Nat.mul_comm (M ^ k) (b ^ (d * k))] at hpow
  exact hpow

/-! ## Headline master theorems -/

theorem p5Master_z7_to_thetaGe {d : Nat} {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) : ThetaGe S.length d :=
  z7_to_thetaGe hS

theorem p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
    ThetaGe S.length d := by
  obtain ⟨hp, hlen⟩ := torus_to_z7_packing hq hS
  have h := z7_to_thetaGe hp
  rwa [hlen] at h

theorem p5Master_z7_to_thetaGeRat {d a b : Nat} (hb : 0 < b)
    {S : List (Z7Point d)} (hS : p5Z7Packing d S)
    (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d := by
  have _ : 0 < b := hb
  exact thetaGe_to_rat (z7_to_thetaGe hS) hineq

theorem p5Master_torus_to_thetaGeRat {q d a b : Nat} (hq : 0 < q) (hb : 0 < b)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S)
    (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d := by
  obtain ⟨hp, hlen⟩ := torus_to_z7_packing hq hS
  exact p5Master_z7_to_thetaGeRat hb hp (by rw [hlen]; exact hineq)

end Pod5

/-! ## Axiom audit -/

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Cyc_of_le
#print axioms Pod5.p5Cyc_of_ge
#print axioms Pod5.p5Cyc_floor_abstract
#print axioms Pod5.p5Cyc_floor_lemma
#print axioms Pod5.floorMap_inj_on
#print axioms Pod5.torus_to_z7_packing
#print axioms Pod5.z7Prod_fst
#print axioms Pod5.z7Prod_snd
#print axioms Pod5.z7ProdList_length
#print axioms Pod5.z7ProdList_nodup
#print axioms Pod5.z7ProdList_noconflict
#print axioms Pod5.z7ProdList_packing
#print axioms Pod5.z7_to_thetaGe
#print axioms Pod5.thetaGe_to_rat
#print axioms Pod5.p5Master_z7_to_thetaGe
#print axioms Pod5.p5Master_torus_to_thetaGe
#print axioms Pod5.p5Master_z7_to_thetaGeRat
#print axioms Pod5.p5Master_torus_to_thetaGeRat
