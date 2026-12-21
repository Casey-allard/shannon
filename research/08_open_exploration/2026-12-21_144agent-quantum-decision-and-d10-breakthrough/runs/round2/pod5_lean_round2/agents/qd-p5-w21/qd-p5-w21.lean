import Init
namespace Pod5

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
  | succ n ih => simp only [rsum, ih]; grind

theorem rsum_mul_right {n : Nat} (f : Fin n → Rat) (a : Rat) :
    rsum n (fun i => f i * a) = rsum n f * a := by
  induction n with
  | zero => simp [rsum]
  | succ n ih => simp only [rsum, ih, Rat.add_mul]

theorem rsum_mul_left {n : Nat} (f : Fin n → Rat) (a : Rat) :
    rsum n (fun i => a * f i) = a * rsum n f := by
  induction n with
  | zero => simp [rsum]
  | succ n ih => simp only [rsum, ih, Rat.mul_add]

theorem rsum_comm {n m : Nat} (h : Fin n → Fin m → Rat) :
    rsum n (fun i => rsum m (fun j => h i j)) =
    rsum m (fun j => rsum n (fun i => h i j)) := by
  induction n with
  | zero => simp only [rsum]; rw [rsum_zero]
  | succ n ih => simp only [rsum]; rw [ih (fun i j => h i.succ j)]; rw [← rsum_add]

theorem fin7_cases (a : Fin 7) :
    a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨
    a.val = 4 ∨ a.val = 5 ∨ a.val = 6 := by omega

theorem fin7_eq_cases (a : Fin 7) :
    a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 ∨ a = 5 ∨ a = 6 := by
  have h := fin7_cases a
  rcases h with h | h | h | h | h | h | h
  · left; exact Fin.ext h
  · right; left; exact Fin.ext h
  · right; right; left; exact Fin.ext h
  · right; right; right; left; exact Fin.ext h
  · right; right; right; right; left; exact Fin.ext h
  · right; right; right; right; right; left; exact Fin.ext h
  · right; right; right; right; right; right; exact Fin.ext h

def csub7 (i j : Fin 7) : Fin 7 :=
  ⟨(i.val + 7 - j.val) % 7, Nat.mod_lt _ (by decide)⟩

def kmulVec (a b : Fin 7 → Rat) : Fin 7 → Rat :=
  fun i => rsum 7 (fun j => a j * b (csub7 i j))
@[simp] theorem csub7_0_0 : csub7 0 0 = 0 := by decide
@[simp] theorem csub7_0_1 : csub7 0 1 = 6 := by decide
@[simp] theorem csub7_0_2 : csub7 0 2 = 5 := by decide
@[simp] theorem csub7_0_3 : csub7 0 3 = 4 := by decide
@[simp] theorem csub7_0_4 : csub7 0 4 = 3 := by decide
@[simp] theorem csub7_0_5 : csub7 0 5 = 2 := by decide
@[simp] theorem csub7_0_6 : csub7 0 6 = 1 := by decide
@[simp] theorem csub7_1_0 : csub7 1 0 = 1 := by decide
@[simp] theorem csub7_1_1 : csub7 1 1 = 0 := by decide
@[simp] theorem csub7_1_2 : csub7 1 2 = 6 := by decide
@[simp] theorem csub7_1_3 : csub7 1 3 = 5 := by decide
@[simp] theorem csub7_1_4 : csub7 1 4 = 4 := by decide
@[simp] theorem csub7_1_5 : csub7 1 5 = 3 := by decide
@[simp] theorem csub7_1_6 : csub7 1 6 = 2 := by decide
@[simp] theorem csub7_2_0 : csub7 2 0 = 2 := by decide
@[simp] theorem csub7_2_1 : csub7 2 1 = 1 := by decide
@[simp] theorem csub7_2_2 : csub7 2 2 = 0 := by decide
@[simp] theorem csub7_2_3 : csub7 2 3 = 6 := by decide
@[simp] theorem csub7_2_4 : csub7 2 4 = 5 := by decide
@[simp] theorem csub7_2_5 : csub7 2 5 = 4 := by decide
@[simp] theorem csub7_2_6 : csub7 2 6 = 3 := by decide
@[simp] theorem csub7_3_0 : csub7 3 0 = 3 := by decide
@[simp] theorem csub7_3_1 : csub7 3 1 = 2 := by decide
@[simp] theorem csub7_3_2 : csub7 3 2 = 1 := by decide
@[simp] theorem csub7_3_3 : csub7 3 3 = 0 := by decide
@[simp] theorem csub7_3_4 : csub7 3 4 = 6 := by decide
@[simp] theorem csub7_3_5 : csub7 3 5 = 5 := by decide
@[simp] theorem csub7_3_6 : csub7 3 6 = 4 := by decide
@[simp] theorem csub7_4_0 : csub7 4 0 = 4 := by decide
@[simp] theorem csub7_4_1 : csub7 4 1 = 3 := by decide
@[simp] theorem csub7_4_2 : csub7 4 2 = 2 := by decide
@[simp] theorem csub7_4_3 : csub7 4 3 = 1 := by decide
@[simp] theorem csub7_4_4 : csub7 4 4 = 0 := by decide
@[simp] theorem csub7_4_5 : csub7 4 5 = 6 := by decide
@[simp] theorem csub7_4_6 : csub7 4 6 = 5 := by decide
@[simp] theorem csub7_5_0 : csub7 5 0 = 5 := by decide
@[simp] theorem csub7_5_1 : csub7 5 1 = 4 := by decide
@[simp] theorem csub7_5_2 : csub7 5 2 = 3 := by decide
@[simp] theorem csub7_5_3 : csub7 5 3 = 2 := by decide
@[simp] theorem csub7_5_4 : csub7 5 4 = 1 := by decide
@[simp] theorem csub7_5_5 : csub7 5 5 = 0 := by decide
@[simp] theorem csub7_5_6 : csub7 5 6 = 6 := by decide
@[simp] theorem csub7_6_0 : csub7 6 0 = 6 := by decide
@[simp] theorem csub7_6_1 : csub7 6 1 = 5 := by decide
@[simp] theorem csub7_6_2 : csub7 6 2 = 4 := by decide
@[simp] theorem csub7_6_3 : csub7 6 3 = 3 := by decide
@[simp] theorem csub7_6_4 : csub7 6 4 = 2 := by decide
@[simp] theorem csub7_6_5 : csub7 6 5 = 1 := by decide
@[simp] theorem csub7_6_6 : csub7 6 6 = 0 := by decide

theorem rsum_cshift (f : Fin 7 → Rat) (i : Fin 7) :
    rsum 7 (fun j => f (csub7 i j)) = rsum 7 f := by
  rcases fin7_eq_cases i with h | h | h | h | h | h | h <;>
    rw [h] <;> simp [rsum] <;> grind [Rat.add_comm, Rat.add_assoc]

theorem rsum_cshift_left (f : Fin 7 → Rat) (j : Fin 7) :
    rsum 7 (fun i => f (csub7 i j)) = rsum 7 f := by
  rcases fin7_eq_cases j with h | h | h | h | h | h | h <;>
    rw [h] <;> simp [rsum] <;> grind [Rat.add_comm, Rat.add_assoc]

theorem csub7_invol (i j : Fin 7) : csub7 i (csub7 i j) = j := by
  apply Fin.ext
  unfold csub7
  simp
  omega


def cadd7 (i j : Fin 7) : Fin 7 :=
  ⟨(i.val + j.val) % 7, Nat.mod_lt _ (by decide)⟩
@[simp] theorem cadd7_0_0 : cadd7 0 0 = 0 := by decide
@[simp] theorem cadd7_0_1 : cadd7 0 1 = 1 := by decide
@[simp] theorem cadd7_0_2 : cadd7 0 2 = 2 := by decide
@[simp] theorem cadd7_0_3 : cadd7 0 3 = 3 := by decide
@[simp] theorem cadd7_0_4 : cadd7 0 4 = 4 := by decide
@[simp] theorem cadd7_0_5 : cadd7 0 5 = 5 := by decide
@[simp] theorem cadd7_0_6 : cadd7 0 6 = 6 := by decide
@[simp] theorem cadd7_1_0 : cadd7 1 0 = 1 := by decide
@[simp] theorem cadd7_1_1 : cadd7 1 1 = 2 := by decide
@[simp] theorem cadd7_1_2 : cadd7 1 2 = 3 := by decide
@[simp] theorem cadd7_1_3 : cadd7 1 3 = 4 := by decide
@[simp] theorem cadd7_1_4 : cadd7 1 4 = 5 := by decide
@[simp] theorem cadd7_1_5 : cadd7 1 5 = 6 := by decide
@[simp] theorem cadd7_1_6 : cadd7 1 6 = 0 := by decide
@[simp] theorem cadd7_2_0 : cadd7 2 0 = 2 := by decide
@[simp] theorem cadd7_2_1 : cadd7 2 1 = 3 := by decide
@[simp] theorem cadd7_2_2 : cadd7 2 2 = 4 := by decide
@[simp] theorem cadd7_2_3 : cadd7 2 3 = 5 := by decide
@[simp] theorem cadd7_2_4 : cadd7 2 4 = 6 := by decide
@[simp] theorem cadd7_2_5 : cadd7 2 5 = 0 := by decide
@[simp] theorem cadd7_2_6 : cadd7 2 6 = 1 := by decide
@[simp] theorem cadd7_3_0 : cadd7 3 0 = 3 := by decide
@[simp] theorem cadd7_3_1 : cadd7 3 1 = 4 := by decide
@[simp] theorem cadd7_3_2 : cadd7 3 2 = 5 := by decide
@[simp] theorem cadd7_3_3 : cadd7 3 3 = 6 := by decide
@[simp] theorem cadd7_3_4 : cadd7 3 4 = 0 := by decide
@[simp] theorem cadd7_3_5 : cadd7 3 5 = 1 := by decide
@[simp] theorem cadd7_3_6 : cadd7 3 6 = 2 := by decide
@[simp] theorem cadd7_4_0 : cadd7 4 0 = 4 := by decide
@[simp] theorem cadd7_4_1 : cadd7 4 1 = 5 := by decide
@[simp] theorem cadd7_4_2 : cadd7 4 2 = 6 := by decide
@[simp] theorem cadd7_4_3 : cadd7 4 3 = 0 := by decide
@[simp] theorem cadd7_4_4 : cadd7 4 4 = 1 := by decide
@[simp] theorem cadd7_4_5 : cadd7 4 5 = 2 := by decide
@[simp] theorem cadd7_4_6 : cadd7 4 6 = 3 := by decide
@[simp] theorem cadd7_5_0 : cadd7 5 0 = 5 := by decide
@[simp] theorem cadd7_5_1 : cadd7 5 1 = 6 := by decide
@[simp] theorem cadd7_5_2 : cadd7 5 2 = 0 := by decide
@[simp] theorem cadd7_5_3 : cadd7 5 3 = 1 := by decide
@[simp] theorem cadd7_5_4 : cadd7 5 4 = 2 := by decide
@[simp] theorem cadd7_5_5 : cadd7 5 5 = 3 := by decide
@[simp] theorem cadd7_5_6 : cadd7 5 6 = 4 := by decide
@[simp] theorem cadd7_6_0 : cadd7 6 0 = 6 := by decide
@[simp] theorem cadd7_6_1 : cadd7 6 1 = 0 := by decide
@[simp] theorem cadd7_6_2 : cadd7 6 2 = 1 := by decide
@[simp] theorem cadd7_6_3 : cadd7 6 3 = 2 := by decide
@[simp] theorem cadd7_6_4 : cadd7 6 4 = 3 := by decide
@[simp] theorem cadd7_6_5 : cadd7 6 5 = 4 := by decide
@[simp] theorem cadd7_6_6 : cadd7 6 6 = 5 := by decide

theorem rsum_cshift_add (f : Fin 7 → Rat) (k : Fin 7) :
    rsum 7 (fun l => f (cadd7 l k)) = rsum 7 f := by
  rcases fin7_eq_cases k with h | h | h | h | h | h | h <;>
    rw [h] <;> simp [rsum] <;> grind [Rat.add_comm, Rat.add_assoc]

theorem csub7_cadd7_cancel (i j : Fin 7) : csub7 (cadd7 i j) j = i := by
  apply Fin.ext
  unfold csub7 cadd7
  simp
  omega

theorem csub7_cadd7_assoc (i l k : Fin 7) :
    csub7 i (cadd7 l k) = csub7 (csub7 i k) l := by
  apply Fin.ext
  unfold csub7 cadd7
  simp
  omega

theorem csub7_sub_sub (i j k : Fin 7) :
    csub7 (csub7 i k) (csub7 j k) = csub7 i j := by
  apply Fin.ext
  unfold csub7
  simp
  omega

def vadd (a b : Fin 7 → Rat) : Fin 7 → Rat := fun i => a i + b i

theorem kmulVec_add_right (a b c : Fin 7 → Rat) :
    kmulVec a (vadd b c) = vadd (kmulVec a b) (kmulVec a c) := by
  funext i
  unfold kmulVec vadd
  rw [← rsum_add]
  apply rsum_congr
  intro j
  rw [Rat.mul_add]

theorem kmulVec_add_left (a b c : Fin 7 → Rat) :
    kmulVec (vadd a b) c = vadd (kmulVec a c) (kmulVec b c) := by
  funext i
  unfold kmulVec vadd
  rw [← rsum_add]
  apply rsum_congr
  intro j
  rw [Rat.add_mul]

theorem kmulVec_assoc (a b c : Fin 7 → Rat) :
    kmulVec (kmulVec a b) c = kmulVec a (kmulVec b c) := by
  funext i
  unfold kmulVec
  calc
    rsum 7 (fun j => rsum 7 (fun k => a k * b (csub7 j k)) * c (csub7 i j))
        = rsum 7 (fun j => rsum 7 (fun k => (a k * b (csub7 j k)) * c (csub7 i j))) := by
          apply rsum_congr; intro j
          rw [← rsum_mul_right]
    _ = rsum 7 (fun k => rsum 7 (fun j => (a k * b (csub7 j k)) * c (csub7 i j))) := rsum_comm _
    _ = rsum 7 (fun k => a k * rsum 7 (fun j => b (csub7 j k) * c (csub7 i j))) := by
          apply rsum_congr; intro k
          rw [← rsum_mul_left]
          apply rsum_congr; intro j
          rw [Rat.mul_assoc]
    _ = rsum 7 (fun k => a k * rsum 7 (fun l => b l * c (csub7 (csub7 i k) l))) := by
          apply rsum_congr; intro k
          have h := rsum_cshift_left (fun l => b l * c (csub7 (csub7 i k) l)) k
          rw [← h]
          apply congrArg (fun z => a k * z)
          apply rsum_congr; intro j
          rw [csub7_sub_sub]



theorem kmulVec_comm (a b : Fin 7 → Rat) : kmulVec a b = kmulVec b a := by
  funext i
  unfold kmulVec
  calc
    rsum 7 (fun j => a j * b (csub7 i j))
        = rsum 7 (fun k => a (csub7 i k) * b k) := by
          rw [← rsum_cshift (fun k => a (csub7 i k) * b k) i]
          apply rsum_congr; intro j
          rw [csub7_invol]
    _ = rsum 7 (fun k => b k * a (csub7 i k)) := by
          apply rsum_congr; intro k
          exact Rat.mul_comm (a (csub7 i k)) (b k)

theorem rsum_kmulVec (a b : Fin 7 → Rat) :
    rsum 7 (kmulVec a b) = rsum 7 a * rsum 7 b := by
  unfold kmulVec
  calc
    rsum 7 (fun i => rsum 7 (fun j => a j * b (csub7 i j)))
        = rsum 7 (fun j => rsum 7 (fun i => a j * b (csub7 i j))) := rsum_comm _
    _ = rsum 7 (fun j => a j * rsum 7 (fun i => b (csub7 i j))) := by
          apply rsum_congr; intro j
          exact rsum_mul_left (fun i => b (csub7 i j)) (a j)
    _ = rsum 7 (fun j => a j * rsum 7 b) := by
          apply rsum_congr; intro j
          rw [rsum_cshift_left]
    _ = rsum 7 a * rsum 7 b := by
          exact rsum_mul_right (fun j => a j) (rsum 7 b)

def qinv7 : Rat := (7 : Rat)⁻¹

theorem qinv7_spec : qinv7 * 7 = 1 := by
  unfold qinv7
  exact Rat.inv_mul_cancel 7 (by decide)

def vone : Fin 7 → Rat := fun i => if i = 0 then 6 * qinv7 else -qinv7

theorem rsum_vone : rsum 7 vone = 0 := by
  simp [rsum, vone]
  grind [qinv7_spec]

theorem kmulVec_vone (a : Fin 7 → Rat) (ha : rsum 7 a = 0) :
    kmulVec vone a = a := by
  have ha' : a 0 + (a 1 + (a 2 + (a 3 + (a 4 + (a 5 + (a 6 + 0)))))) = 0 := by
    simpa [rsum] using ha
  funext i
  rcases fin7_eq_cases i with h | h | h | h | h | h | h <;>
    rw [h] <;>
    simp [kmulVec, rsum, vone, csub7_0_0, csub7_1_0, csub7_2_0, csub7_3_0,
      csub7_4_0, csub7_5_0, csub7_6_0] <;>
    grind [qinv7_spec]

def kconjVec (a : Fin 7 → Rat) : Fin 7 → Rat := fun i => a (csub7 0 i)

theorem rsum_kconjVec (a : Fin 7 → Rat) :
    rsum 7 (kconjVec a) = rsum 7 a := by
  simp [kconjVec, rsum]
  grind [Rat.add_comm, Rat.add_assoc]

theorem kconjVec_add (a b : Fin 7 → Rat) :
    kconjVec (vadd a b) = vadd (kconjVec a) (kconjVec b) := by
  funext i; rfl

theorem kconjVec_invol (a : Fin 7 → Rat) : kconjVec (kconjVec a) = a := by
  funext i
  unfold kconjVec
  rw [show csub7 0 (csub7 0 i) = i from by
    apply Fin.ext; unfold csub7; simp; omega]

theorem rsum_neg (f : Fin 7 → Rat) :
    rsum 7 (fun l => f (csub7 0 l)) = rsum 7 f := by
  simp [rsum]
  grind [Rat.add_comm, Rat.add_assoc]

theorem csub7_neg_neg (i l : Fin 7) :
    csub7 (csub7 0 i) (csub7 0 l) = csub7 0 (csub7 i l) := by
  apply Fin.ext; unfold csub7; simp; omega

theorem kconjVec_mul (a b : Fin 7 → Rat) :
    kconjVec (kmulVec a b) = kmulVec (kconjVec a) (kconjVec b) := by
  funext i
  unfold kconjVec kmulVec
  calc
    rsum 7 (fun j => a j * b (csub7 (csub7 0 i) j))
        = rsum 7 (fun l => a (csub7 0 l) * b (csub7 (csub7 0 i) (csub7 0 l))) := by
          -- reindex j = -l via shift
          have h := rsum_neg (fun l => a (csub7 0 l) *
            b (csub7 (csub7 0 i) (csub7 0 l)))
          rw [← h]
          apply rsum_congr; intro l
          simp [csub7_invol]
    _ = rsum 7 (fun l => a (csub7 0 l) * b (csub7 0 (csub7 i l))) := by
          apply rsum_congr; intro l
          rw [csub7_neg_neg]


/-! ## 2. The rational cyclotomic ring `Q(zeta7)` via sum-zero 7-vectors -/

def K7 := {a : Fin 7 → Rat // rsum 7 a = 0}

def Kadd (a b : K7) : K7 :=
  ⟨vadd a.1 b.1, by
    have h : rsum 7 (vadd a.1 b.1) = rsum 7 a.1 + rsum 7 b.1 := by
      unfold vadd
      exact rsum_add _ _
    rw [h, a.2, b.2]
    exact Rat.add_zero 0⟩

def Kzero : K7 := ⟨fun _ => 0, by rw [rsum_zero]⟩


end Pod5

/-! ## 6. Kernel axiom receipts -/
#print axioms Pod5.rsum_zero
#print axioms Pod5.rsum_congr
#print axioms Pod5.rsum_add
#print axioms Pod5.rsum_mul_right
#print axioms Pod5.rsum_mul_left
#print axioms Pod5.rsum_comm
#print axioms Pod5.fin7_cases
#print axioms Pod5.fin7_eq_cases
#print axioms Pod5.csub7_0_0
#print axioms Pod5.csub7_0_1
#print axioms Pod5.csub7_0_2
#print axioms Pod5.csub7_0_3
#print axioms Pod5.csub7_0_4
#print axioms Pod5.csub7_0_5
#print axioms Pod5.csub7_0_6
#print axioms Pod5.csub7_1_0
#print axioms Pod5.csub7_1_1
#print axioms Pod5.csub7_1_2
#print axioms Pod5.csub7_1_3
#print axioms Pod5.csub7_1_4
#print axioms Pod5.csub7_1_5
#print axioms Pod5.csub7_1_6
#print axioms Pod5.csub7_2_0
#print axioms Pod5.csub7_2_1
#print axioms Pod5.csub7_2_2
#print axioms Pod5.csub7_2_3
#print axioms Pod5.csub7_2_4
#print axioms Pod5.csub7_2_5
#print axioms Pod5.csub7_2_6
#print axioms Pod5.csub7_3_0
#print axioms Pod5.csub7_3_1
#print axioms Pod5.csub7_3_2
#print axioms Pod5.csub7_3_3
#print axioms Pod5.csub7_3_4
#print axioms Pod5.csub7_3_5
#print axioms Pod5.csub7_3_6
#print axioms Pod5.csub7_4_0
#print axioms Pod5.csub7_4_1
#print axioms Pod5.csub7_4_2
#print axioms Pod5.csub7_4_3
#print axioms Pod5.csub7_4_4
#print axioms Pod5.csub7_4_5
#print axioms Pod5.csub7_4_6
#print axioms Pod5.csub7_5_0
#print axioms Pod5.csub7_5_1
#print axioms Pod5.csub7_5_2
#print axioms Pod5.csub7_5_3
#print axioms Pod5.csub7_5_4
#print axioms Pod5.csub7_5_5
#print axioms Pod5.csub7_5_6
#print axioms Pod5.csub7_6_0
#print axioms Pod5.csub7_6_1
#print axioms Pod5.csub7_6_2
#print axioms Pod5.csub7_6_3
#print axioms Pod5.csub7_6_4
#print axioms Pod5.csub7_6_5
#print axioms Pod5.csub7_6_6
#print axioms Pod5.rsum_cshift
#print axioms Pod5.rsum_cshift_left
#print axioms Pod5.csub7_invol
#print axioms Pod5.cadd7_0_0
#print axioms Pod5.cadd7_0_1
#print axioms Pod5.cadd7_0_2
#print axioms Pod5.cadd7_0_3
#print axioms Pod5.cadd7_0_4
#print axioms Pod5.cadd7_0_5
#print axioms Pod5.cadd7_0_6
#print axioms Pod5.cadd7_1_0
#print axioms Pod5.cadd7_1_1
#print axioms Pod5.cadd7_1_2
#print axioms Pod5.cadd7_1_3
#print axioms Pod5.cadd7_1_4
#print axioms Pod5.cadd7_1_5
#print axioms Pod5.cadd7_1_6
#print axioms Pod5.cadd7_2_0
#print axioms Pod5.cadd7_2_1
#print axioms Pod5.cadd7_2_2
#print axioms Pod5.cadd7_2_3
#print axioms Pod5.cadd7_2_4
#print axioms Pod5.cadd7_2_5
#print axioms Pod5.cadd7_2_6
#print axioms Pod5.cadd7_3_0
#print axioms Pod5.cadd7_3_1
#print axioms Pod5.cadd7_3_2
#print axioms Pod5.cadd7_3_3
#print axioms Pod5.cadd7_3_4
#print axioms Pod5.cadd7_3_5
#print axioms Pod5.cadd7_3_6
#print axioms Pod5.cadd7_4_0
#print axioms Pod5.cadd7_4_1
#print axioms Pod5.cadd7_4_2
#print axioms Pod5.cadd7_4_3
#print axioms Pod5.cadd7_4_4
#print axioms Pod5.cadd7_4_5
#print axioms Pod5.cadd7_4_6
#print axioms Pod5.cadd7_5_0
#print axioms Pod5.cadd7_5_1
#print axioms Pod5.cadd7_5_2
#print axioms Pod5.cadd7_5_3
#print axioms Pod5.cadd7_5_4
#print axioms Pod5.cadd7_5_5
#print axioms Pod5.cadd7_5_6
#print axioms Pod5.cadd7_6_0
#print axioms Pod5.cadd7_6_1
#print axioms Pod5.cadd7_6_2
#print axioms Pod5.cadd7_6_3
#print axioms Pod5.cadd7_6_4
#print axioms Pod5.cadd7_6_5
#print axioms Pod5.cadd7_6_6
#print axioms Pod5.rsum_cshift_add
#print axioms Pod5.csub7_cadd7_cancel
#print axioms Pod5.csub7_cadd7_assoc
#print axioms Pod5.csub7_sub_sub
#print axioms Pod5.kmulVec_add_right
#print axioms Pod5.kmulVec_add_left
#print axioms Pod5.kmulVec_assoc
#print axioms Pod5.kmulVec_comm
#print axioms Pod5.rsum_kmulVec
#print axioms Pod5.qinv7_spec
#print axioms Pod5.rsum_vone
#print axioms Pod5.kmulVec_vone
#print axioms Pod5.rsum_kconjVec
#print axioms Pod5.kconjVec_add
#print axioms Pod5.kconjVec_invol
#print axioms Pod5.rsum_neg
#print axioms Pod5.csub7_neg_neg
#print axioms Pod5.kconjVec_mul
