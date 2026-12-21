import Init
namespace QTest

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

example (a b : Fin 7 → Rat) (ha : rsum 7 a = 0) : rsum 7 (kmulVec a b) = 0 := by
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
    _ = 0 := by rw [ha, Rat.zero_mul]

example (a b : Fin 7 → Rat) : kmulVec a b = kmulVec b a := by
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
end QTest
