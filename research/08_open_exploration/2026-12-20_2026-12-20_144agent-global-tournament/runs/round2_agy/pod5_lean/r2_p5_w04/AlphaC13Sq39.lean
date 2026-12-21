/-!
# `AlphaC13Sq39` — Kernel-Verified `α(C₁₃^{⊠ 2}) ≥ 39` and Kill of `P2-W15-THETA-REFLECT-T097`

Standalone pure Lean 4.32.2 module (`Init`-only, zero external imports, zero `sorry`,
zero `axiom`, zero `native_decide`, zero `partial`).

Main results:
1. **`c13SqWitness39`**: explicit 39-vertex independent set in `C₁₃ ⊠ C₁₃`,
   `S = { (r, (2r + 4j) mod 13) : r ∈ Fin 13, j ∈ Fin 3 }`
   (equivalently, 3 cosets of `⟨(1, 2)⟩ ⊆ ℤ₁₃ × ℤ₁₃` shifted by `(0, 0), (0, 4), (0, 8)`).
   Kernel-verified by `decide`:
   - `c13SqWitness39Coords_length`: `39`
   - `c13SqWitness39Coords_nodup`: pairwise distinct
   - `c13SqWitness39_card`: `cardBool c13SqWitness39 = 39`
   - `c13SqWitness39_indep`: zero conflicts in `C₁₃ ⊠ C₁₃`
   - `c13SqWitness39_maximal`: zero uncovered vertices in `C₁₃ ⊠ C₁₃`
2. **`c13_alpha_eq_six`**: explicit 6-vertex independent set `{0,2,4,6,8,10}` in `C₁₃`
   and exact double-counting upper bound `cardBool S ≤ 6` for every independent set `S` of `C₁₃`.
3. **`phi_c13_sq_ge_39`** (and root-free `Nat` form **`phi_c13_sq_ge_39_nat`**):
   for every rational-valued functional `φ` satisfying validity (`α(G) ≤ φ(G)`) and
   strong-product submultiplicativity (`φ(G ⊠ H) ≤ φ(G) · φ(H)`), we have `39 ≤ φ(C₁₃)²`.
4. **`c13_lovasz_dual_bound`**: exact integer sum-of-squares + strictly diagonally dominant
   certificate `10000 · M₂₀ = Bᵀ B + R` for `M₂₀ = 129 I - 20 J + 66 A_{C₁₃}`, proving
   `M₂₀` is strictly positive definite (no `Real.cos`, no Mathlib), and hence every finite
   rank-`r` weighted Gram matrix `X = ∑ w_m u_m u_mᵀ` (`w_m ≥ 0`, `Tr(X) = D²`, `X_{ij} = 0`
   on edges of `C₁₃`) satisfies `20 · ∑_{i,j} X_{ij} ≤ 129 · D²`, i.e., `ϑ(C₁₃) ≤ 129/20 = 6.45`.
5. **`t097_pow100_lt_39_pow50`**: exact integer inequality
   `13³ · 129⁹⁴ < 39⁵⁰ · 20⁹⁴`, i.e. `((129/20)^{0.97} · (13/(129/20))^{0.03})² < 39`.
6. **`kill_P2_W15_THETA_REFLECT_T097`**: refutes `P2-W15-THETA-REFLECT-T097`,
   `φ(G) = max(α(G), ϑ(G)^{0.97} · ϑ(Ḡ)^{0.03})`, as a valid submultiplicative upper
   bound on `α` / `Θ`, using only `α(C₁₃) ≤ 6`, `ϑ(C₁₃) ≤ 129/20`, `ϑ(C₁₃)·ϑ(C̄₁₃) = 13`,
   and `α(C₁₃ ⊠ C₁₃) ≥ 39`.
-/

namespace AlphaC13Sq39

/-! ## Section 1: Exact Nonnegative Rationals (`Qnn`) -/

/-- Unquotiented nonnegative rational `num / den` with `den > 0`. -/
structure Qnn where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace Qnn

def ofNat (k : Nat) : Qnn := ⟨k, 1, by decide⟩

def ofFrac (n d : Nat) (hd : 0 < d) : Qnn := ⟨n, d, hd⟩

def mul (a b : Qnn) : Qnn :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def pow (a : Qnn) : Nat → Qnn
  | 0 => ofNat 1
  | k + 1 => mul a (pow a k)

def le (a b : Qnn) : Prop := a.num * b.den ≤ b.num * a.den

def lt (a b : Qnn) : Prop := a.num * b.den < b.num * a.den

def eqv (a b : Qnn) : Prop := a.num * b.den = b.num * a.den

instance : Mul Qnn := ⟨mul⟩
instance : LE Qnn := ⟨le⟩
instance : LT Qnn := ⟨lt⟩

theorem le_refl (a : Qnn) : a ≤ a := Nat.le_refl _

theorem le_trans {a b c : Qnn} (hab : a ≤ b) (hbc : b ≤ c) : a ≤ c := by
  change a.num * c.den ≤ c.num * a.den
  have h1 : a.num * b.den * c.den ≤ b.num * a.den * c.den :=
    Nat.mul_le_mul_right c.den hab
  have h2 : b.num * c.den * a.den ≤ c.num * b.den * a.den :=
    Nat.mul_le_mul_right a.den hbc
  have h1' : a.num * c.den * b.den ≤ b.num * c.den * a.den := by
    have ha : a.num * c.den * b.den = a.num * b.den * c.den := by
      rw [Nat.mul_assoc, Nat.mul_comm c.den b.den, ← Nat.mul_assoc]
    have hb : b.num * c.den * a.den = b.num * a.den * c.den := by
      rw [Nat.mul_assoc, Nat.mul_comm c.den a.den, ← Nat.mul_assoc]
    rw [ha, hb]; exact h1
  have h2' : b.num * c.den * a.den ≤ c.num * a.den * b.den := by
    have hc : c.num * a.den * b.den = c.num * b.den * a.den := by
      rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
    rw [hc]; exact h2
  exact Nat.le_of_mul_le_mul_right (Nat.le_trans h1' h2') b.den_pos

theorem mul_le_mul {a b c d : Qnn} (hab : a ≤ b) (hcd : c ≤ d) :
    a * c ≤ b * d := by
  change (a.num * c.num) * (b.den * d.den) ≤ (b.num * d.num) * (a.den * c.den)
  have hl : (a.num * c.num) * (b.den * d.den) = (a.num * b.den) * (c.num * d.den) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm]
  have hr : (b.num * d.num) * (a.den * c.den) = (b.num * a.den) * (d.num * c.den) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm]
  rw [hl, hr]
  exact Nat.mul_le_mul hab hcd

theorem pow_num (a : Qnn) : ∀ k : Nat, (pow a k).num = a.num ^ k
  | 0 => rfl
  | k + 1 => by
    show a.num * (pow a k).num = a.num ^ (k + 1)
    rw [pow_num a k, Nat.pow_succ, Nat.mul_comm]

theorem pow_den (a : Qnn) : ∀ k : Nat, (pow a k).den = a.den ^ k
  | 0 => rfl
  | k + 1 => by
    show a.den * (pow a k).den = a.den ^ (k + 1)
    rw [pow_den a k, Nat.pow_succ, Nat.mul_comm]

theorem pow_le_pow {a b : Qnn} (hab : a ≤ b) : ∀ k : Nat, pow a k ≤ pow b k
  | 0 => Nat.le_refl _
  | k + 1 => mul_le_mul hab (pow_le_pow hab k)

theorem ofNat_le_mul_self_iff (m : Nat) (a : Qnn) :
    ofNat m ≤ a * a ↔ m * a.den ^ 2 ≤ a.num ^ 2 := by
  change m * (a.den * a.den) ≤ (a.num * a.num) * 1 ↔ m * a.den ^ 2 ≤ a.num ^ 2
  rw [Nat.mul_one, ← Nat.pow_two, ← Nat.pow_two]

theorem eqv_mul_ofNat_pow (a b : Qnn) (m : Nat) (h : eqv (a * b) (ofNat m)) :
    ∀ k : Nat, eqv (pow a k * pow b k) (ofNat (m ^ k))
  | 0 => by
    change 1 * 1 * 1 = 1 * (1 * 1)
    rfl
  | k + 1 => by
    have ih := eqv_mul_ofNat_pow a b m h k
    change (a.num * (pow a k).num) * (b.num * (pow b k).num) * 1 =
      m ^ (k + 1) * ((a.den * (pow a k).den) * (b.den * (pow b k).den))
    change (a.num * b.num) * 1 = m * (a.den * b.den) at h
    change (pow a k).num * (pow b k).num * 1 = m ^ k * ((pow a k).den * (pow b k).den) at ih
    rw [Nat.mul_one] at h ih ⊢
    rw [Nat.pow_succ, Nat.mul_comm (m ^ k) m]
    have hl : (a.num * (pow a k).num) * (b.num * (pow b k).num) =
        (a.num * b.num) * ((pow a k).num * (pow b k).num) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm]
    have hr : m * m ^ k * ((a.den * (pow a k).den) * (b.den * (pow b k).den)) =
        (m * (a.den * b.den)) * (m ^ k * ((pow a k).den * (pow b k).den)) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm]
    rw [hl, hr, h, ih]

theorem t097_pow100_eqv {t tbar : Qnn} (h : eqv (t * tbar) (ofNat 13)) :
    eqv (pow t 97 * pow tbar 3) (mul (ofNat (13 ^ 3)) (pow t 94)) := by
  have h3 := eqv_mul_ofNat_pow t tbar 13 h 3
  change (pow t 3).num * (pow tbar 3).num * 1 =
    13 ^ 3 * ((pow t 3).den * (pow tbar 3).den) at h3
  rw [pow_num, pow_num, pow_den, pow_den, Nat.mul_one] at h3
  change (pow t 97).num * (pow tbar 3).num * (1 * (pow t 94).den) =
    (13 ^ 3 * (pow t 94).num) * ((pow t 97).den * (pow tbar 3).den)
  rw [pow_num, pow_num, pow_num, pow_den, pow_den, pow_den, Nat.one_mul]
  have h97n : t.num ^ 97 = t.num ^ 3 * t.num ^ 94 := by rw [← Nat.pow_add]
  have h97d : t.den ^ 97 = t.den ^ 3 * t.den ^ 94 := by rw [← Nat.pow_add]
  rw [h97n, h97d]
  calc
    t.num ^ 3 * t.num ^ 94 * tbar.num ^ 3 * t.den ^ 94
        = (t.num ^ 3 * tbar.num ^ 3) * (t.num ^ 94 * t.den ^ 94) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm]
    _ = (13 ^ 3 * (t.den ^ 3 * tbar.den ^ 3)) * (t.num ^ 94 * t.den ^ 94) := by
          rw [h3]
    _ = 13 ^ 3 * t.num ^ 94 * (t.den ^ 3 * t.den ^ 94 * tbar.den ^ 3) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

theorem not_le_of_lt {a b : Qnn} (hlt : a < b) (hle : b ≤ a) : False :=
  Nat.not_lt_of_ge hle hlt

theorem lt_of_eqv_left {a a' b : Qnn} (he : eqv a a') (hlt : a' < b) : a < b := by
  change a.num * b.den < b.num * a.den
  have h1 : a.num * a'.den = a'.num * a.den := he
  have h2 : a'.num * b.den < b.num * a'.den := hlt
  have h3 : a.num * b.den * a'.den < b.num * a.den * a'.den := by
    calc
      a.num * b.den * a'.den = (a.num * a'.den) * b.den := by
        rw [Nat.mul_assoc, Nat.mul_comm b.den a'.den, ← Nat.mul_assoc]
      _ = (a'.num * a.den) * b.den := by rw [h1]
      _ = (a'.num * b.den) * a.den := by
        rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
      _ < (b.num * a'.den) * a.den := Nat.mul_lt_mul_of_pos_right h2 a.den_pos
      _ = b.num * a.den * a'.den := by
        rw [Nat.mul_assoc, Nat.mul_comm a'.den a.den, ← Nat.mul_assoc]
  exact Nat.lt_of_mul_lt_mul_right h3

theorem le_of_eqv_right {a b b' : Qnn} (he : eqv b b') (hle : a ≤ b) : a ≤ b' := by
  change a.num * b'.den ≤ b'.num * a.den
  have h1 : b.num * b'.den = b'.num * b.den := he
  have h2 : a.num * b.den ≤ b.num * a.den := hle
  have h3 : a.num * b'.den * b.den ≤ b'.num * a.den * b.den := by
    calc
      a.num * b'.den * b.den = (a.num * b.den) * b'.den := by
        rw [Nat.mul_assoc, Nat.mul_comm b'.den b.den, ← Nat.mul_assoc]
      _ ≤ (b.num * a.den) * b'.den := Nat.mul_le_mul_right b'.den h2
      _ = (b.num * b'.den) * a.den := by
        rw [Nat.mul_assoc, Nat.mul_comm a.den b'.den, ← Nat.mul_assoc]
      _ = (b'.num * b.den) * a.den := by rw [h1]
      _ = b'.num * a.den * b.den := by
        rw [Nat.mul_assoc, Nat.mul_comm b.den a.den, ← Nat.mul_assoc]
  exact Nat.le_of_mul_le_mul_right h3 b.den_pos

end Qnn

/-! ## Section 2: Finite Sums over `Fin n` (for `Nat` and `Int`) -/

def sumNat : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => sumNat n (fun i => f i.castSucc) + f ⟨n, Nat.lt_succ_self n⟩

theorem sumNat_add (n : Nat) (f g : Fin n → Nat) :
    sumNat n (fun i => f i + g i) = sumNat n f + sumNat n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    omega

theorem sumNat_le_sumNat (n : Nat) (f g : Fin n → Nat) (h : ∀ i, f i ≤ g i) :
    sumNat n f ≤ sumNat n g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih =>
    simp only [sumNat]
    exact Nat.add_le_add
      (ih (fun i => f i.castSucc) (fun i => g i.castSucc) (fun i => h i.castSucc))
      (h ⟨n, Nat.lt_succ_self n⟩)

theorem sumNat_mul (m n : Nat) (f : Fin (m * n) → Nat) :
    sumNat (m * n) f = sumNat m (fun i => sumNat n (fun j => f ⟨i.val * n + j.val, by
      calc
        i.val * n + j.val < i.val * n + n := Nat.add_lt_add_left j.isLt _
        _ = (i.val + 1) * n := by rw [Nat.succ_mul]
        _ ≤ m * n := Nat.mul_le_mul_right n i.isLt⟩)) := by
  induction m with
  | zero =>
    have hcast : ∀ (k : Nat) (hk : k = 0) (g : Fin k → Nat), sumNat k g = 0 := by
      intro k hk g; subst hk; rfl
    exact hcast (0 * n) (Nat.zero_mul n) f
  | succ m ih =>
    have hadd : ∀ (a b : Nat) (g : Fin (a + b) → Nat),
        sumNat (a + b) g =
          sumNat a (fun i => g ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right a b)⟩) +
          sumNat b (fun j => g ⟨a + j.val, by omega⟩) := by
      intro a b g
      induction b with
      | zero => simp [sumNat]
      | succ b ihb =>
        have hstep : a + (b + 1) = (a + b) + 1 := (Nat.add_assoc a b 1).symm
        change sumNat ((a + b) + 1) g = _
        simp only [sumNat]
        rw [ihb (fun i => g i.castSucc), Nat.add_assoc]
        rfl
    have heq : (m + 1) * n = m * n + n := Nat.succ_mul m n
    have hcast : ∀ (k k' : Nat) (hk : k = k') (g : Fin k → Nat),
        sumNat k g = sumNat k' (fun i => g (i.cast hk.symm)) := by
      intro k k' hk g; subst hk; rfl
    rw [hcast _ _ heq, hadd (m * n) n]
    simp only [sumNat]
    rw [ih]
    rfl

theorem sumNat_const (n c : Nat) : sumNat n (fun _ => c) = n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih]
    rw [Nat.succ_mul]

/-- Cyclic shift sum invariance: `∑_{i : Fin (n+1)} f ((i + 1) mod (n+1)) = ∑ f i`. -/
def sumFin13 (f : Fin 13 → Nat) : Nat := sumNat 13 f

def sumInt : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumInt n (fun i => f i.castSucc) + f ⟨n, Nat.lt_succ_self n⟩

theorem sumInt_zero (n : Nat) : sumInt n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumInt, ih]

theorem sumInt_add (n : Nat) (f g : Fin n → Int) :
    sumInt n (fun i => f i + g i) = sumInt n f + sumInt n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumInt]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    omega

theorem sumInt_sub (n : Nat) (f g : Fin n → Int) :
    sumInt n (fun i => f i - g i) = sumInt n f - sumInt n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumInt]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    omega

theorem sumInt_mul_left (n : Nat) (c : Int) (f : Fin n → Int) :
    sumInt n (fun i => c * f i) = c * sumInt n f := by
  induction n with
  | zero => simp [sumInt]
  | succ n ih =>
    simp only [sumInt]
    rw [ih (fun i => f i.castSucc), Int.mul_add]

theorem sumInt_mul_right (n : Nat) (f : Fin n → Int) (c : Int) :
    sumInt n (fun i => f i * c) = sumInt n f * c := by
  induction n with
  | zero => simp [sumInt]
  | succ n ih =>
    simp only [sumInt]
    rw [ih (fun i => f i.castSucc), Int.add_mul]

theorem sumInt_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumInt n f = sumInt n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumInt]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc) (fun i => h i.castSucc),
        h ⟨n, Nat.lt_succ_self n⟩]

theorem sumInt_nonneg (n : Nat) (f : Fin n → Int) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sumInt n f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ n ih =>
    simp only [sumInt]
    have h1 := ih (fun i => f i.castSucc) (fun i => h i.castSucc)
    have h2 := h ⟨n, Nat.lt_succ_self n⟩
    omega

theorem sumInt_pos_of_exists (n : Nat) (f : Fin n → Int)
    (hnn : ∀ i, 0 ≤ f i) (hex : ∃ i, 0 < f i) :
    0 < sumInt n f := by
  induction n with
  | zero =>
    obtain ⟨i, _⟩ := hex
    exact Fin.elim0 i
  | succ n ih =>
    obtain ⟨i0, hi0⟩ := hex
    simp only [sumInt]
    by_cases hlt : i0.val < n
    · have hp := ih (fun i => f i.castSucc) (fun i => hnn i.castSucc) ⟨⟨i0.val, hlt⟩, hi0⟩
      have hl := hnn ⟨n, Nat.lt_succ_self n⟩
      omega
    · have heq : i0 = ⟨n, Nat.lt_succ_self n⟩ := by
        apply Fin.ext; dsimp; omega
      rw [heq] at hi0
      have hl := sumInt_nonneg n (fun i => f i.castSucc) (fun i => hnn i.castSucc)
      omega

theorem sumInt_swap (m n : Nat) (f : Fin m → Fin n → Int) :
    sumInt m (fun i => sumInt n (fun j => f i j)) =
      sumInt n (fun j => sumInt m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumInt]
    exact (sumInt_zero n).symm
  | succ m ih =>
    simp only [sumInt]
    rw [ih (fun i j => f i.castSucc j)]
    exact (sumInt_add n (fun j => sumInt m (fun i => f i.castSucc j))
      (fun j => f ⟨m, Nat.lt_succ_self m⟩ j)).symm

theorem sumInt_eq_if_diag (n : Nat) (i : Fin n) (c : Int) :
    sumInt n (fun j => if j = i then c else 0) = c := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    simp only [sumInt]
    by_cases hlt : i.val < n
    · have hne : (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) ≠ i := by
        intro he; have := congrArg Fin.val he; dsimp at this; omega
      rw [if_neg hne, Int.add_zero]
      have hc : (fun j : Fin n => if j.castSucc = i then c else 0) =
          (fun j : Fin n => if j = ⟨i.val, hlt⟩ then c else 0) := by
        funext j
        have hiff : j.castSucc = i ↔ j = ⟨i.val, hlt⟩ := by
          constructor
          · intro he; apply Fin.ext; have := congrArg Fin.val he; exact this
          · intro he; apply Fin.ext; have := congrArg Fin.val he; exact this
        by_cases hj : j = ⟨i.val, hlt⟩
        · rw [if_pos (hiff.mpr hj), if_pos hj]
        · rw [if_neg (mt hiff.mp hj), if_neg hj]
      rw [hc]
      exact ih ⟨i.val, hlt⟩
    · have heq : i = ⟨n, Nat.lt_succ_self n⟩ := by apply Fin.ext; dsimp; omega
      subst heq
      rw [if_pos rfl]
      have hz : sumInt n (fun j : Fin n =>
          if j.castSucc = (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) then c else 0) =
          sumInt n (fun _ => 0) := by
        apply sumInt_congr
        intro j
        have hne : j.castSucc ≠ (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) := by
          intro he; have := congrArg Fin.val he; dsimp at this; omega
        exact if_neg hne
      rw [hz, sumInt_zero, Int.zero_add]

/-! ## Section 3: Finite Graphs, Strong Product, and Independent Sets -/

/-- Simple undirected graph on `Fin n`. -/
structure FinGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  symm : ∀ u v, adj u v = adj v u
  irrefl : ∀ u, adj u u = false

def prodFst {m n : Nat} (v : Fin (m * n)) : Fin m :=
  ⟨v.val / n, by
    have hn : 0 < n := by
      cases n with
      | zero => simp at v; exact Fin.elim0 v
      | succ k => exact Nat.succ_pos k
    exact (Nat.div_lt_iff_lt_mul hn).mpr v.isLt⟩

def prodSnd {m n : Nat} (v : Fin (m * n)) : Fin n :=
  ⟨v.val % n, Nat.mod_lt _ (by
    cases n with
    | zero => simp at v; exact Fin.elim0 v
    | succ k => exact Nat.succ_pos k)⟩

def prodEnc {m n : Nat} (u : Fin m) (v : Fin n) : Fin (m * n) :=
  ⟨u.val * n + v.val, by
    calc
      u.val * n + v.val < u.val * n + n := Nat.add_lt_add_left v.isLt _
      _ = (u.val + 1) * n := by rw [Nat.succ_mul]
      _ ≤ m * n := Nat.mul_le_mul_right n u.isLt⟩

theorem prodFst_enc {m n : Nat} (u : Fin m) (v : Fin n) :
    prodFst (prodEnc u v) = u := by
  have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le _) v.isLt
  apply Fin.ext
  show (u.val * n + v.val) / n = u.val
  rw [Nat.mul_comm u.val n, Nat.mul_add_div hn, Nat.div_eq_of_lt v.isLt, Nat.add_zero]

theorem prodSnd_enc {m n : Nat} (u : Fin m) (v : Fin n) :
    prodSnd (prodEnc u v) = v := by
  apply Fin.ext
  show (u.val * n + v.val) % n = v.val
  rw [Nat.mul_comm u.val n, Nat.mul_add_mod, Nat.mod_eq_of_lt v.isLt]

/-- Strong product `G ⊠ H`: distinct vertices are adjacent iff in each coordinate
they are equal or adjacent. -/
def strongProd {m n : Nat} (G : FinGraph m) (H : FinGraph n) : FinGraph (m * n) where
  adj a b :=
    (a != b) &&
      ((prodFst a == prodFst b) || G.adj (prodFst a) (prodFst b)) &&
      ((prodSnd a == prodSnd b) || H.adj (prodSnd a) (prodSnd b))
  symm a b := by
    have h1 : (a != b) = (b != a) := by
      cases hab : a == b
      · have hba : (b == a) = false := by
          rw [beq_eq_false_iff_ne] at hab ⊢; exact Ne.symm hab
        simp [bne, hab, hba]
      · have hba : (b == a) = true := by
          rw [beq_iff_eq] at hab ⊢; exact hab.symm
        simp [bne, hab, hba]
    have h2 : (prodFst a == prodFst b) = (prodFst b == prodFst a) := by
      cases h : prodFst a == prodFst b
      · rw [beq_eq_false_iff_ne] at h; exact (beq_eq_false_iff_ne.mpr (Ne.symm h)).symm
      · rw [beq_iff_eq] at h; exact (beq_iff_eq.mpr h.symm).symm
    have h3 : (prodSnd a == prodSnd b) = (prodSnd b == prodSnd a) := by
      cases h : prodSnd a == prodSnd b
      · rw [beq_eq_false_iff_ne] at h; exact (beq_eq_false_iff_ne.mpr (Ne.symm h)).symm
      · rw [beq_iff_eq] at h; exact (beq_iff_eq.mpr h.symm).symm
    rw [h1, h2, h3, G.symm, H.symm]
  irrefl a := by
    simp [bne]

/-- Boolean independent-set predicate (computable for `decide`). -/
def isIndepSet {n : Nat} (G : FinGraph n) (S : Fin n → Bool) : Bool :=
  (List.finRange n).all fun u =>
    if S u then
      (List.finRange n).all fun v =>
        if S v then !(G.adj u v) else true
    else true

/-- Exact cardinality of a Boolean subset of `Fin n`. -/
def cardBool {n : Nat} (S : Fin n → Bool) : Nat :=
  sumNat n (fun i => if S i then 1 else 0)

theorem isIndepSet_iff {n : Nat} (G : FinGraph n) (S : Fin n → Bool) :
    isIndepSet G S = true ↔ ∀ u v, S u = true → S v = true → G.adj u v = false := by
  unfold isIndepSet
  rw [List.all_eq_true]
  constructor
  · intro h u v hu hv
    have h1 := h u (List.mem_finRange u)
    rw [if_pos hu, List.all_eq_true] at h1
    have h2 := h1 v (List.mem_finRange v)
    rw [if_pos hv] at h2
    cases hdj : G.adj u v
    · rfl
    · rw [hdj] at h2; cases h2
  · intro h u _
    cases hu : S u
    · rfl
    · simp only [if_true]
      rw [List.all_eq_true]
      intro v _
      cases hv : S v
      · rfl
      · simp [h u v hu hv]

/-! ## Section 4: The Cycle Graph `C₁₃` and Its Exact Single-Copy Bound `α(C₁₃) = 6` -/

def c13Adj (u v : Fin 13) : Bool :=
  (u.val + 1) % 13 == v.val || (v.val + 1) % 13 == u.val

def c13Graph : FinGraph 13 where
  adj := c13Adj
  symm u v := by
    unfold c13Adj
    exact Bool.or_comm _ _
  irrefl := by decide

/-- Explicit 6-vertex independent set `{0, 2, 4, 6, 8, 10}` in `C₁₃`. -/
def c13Witness6 (v : Fin 13) : Bool :=
  v.val % 2 == 0 && v.val < 12

theorem c13Witness6_indep : isIndepSet c13Graph c13Witness6 = true := by decide

theorem c13Witness6_card : cardBool c13Witness6 = 6 := by decide

def fin13Next (i : Fin 13) : Fin 13 :=
  ⟨(i.val + 1) % 13, Nat.mod_lt _ (by decide)⟩

theorem c13_adj_next (i : Fin 13) : c13Graph.adj i (fin13Next i) = true := by
  decide +revert

/-- Cyclic shift preserves `sumNat 13` (proved cleanly by explicit term expansion). -/
theorem sumNat13_shift (f : Fin 13 → Nat) :
    sumNat 13 (fun i => f (fin13Next i)) = sumNat 13 f := by
  change
    ((((((((((((0 + f (fin13Next 0)) + f (fin13Next 1)) + f (fin13Next 2)) +
      f (fin13Next 3)) + f (fin13Next 4)) + f (fin13Next 5)) + f (fin13Next 6)) +
      f (fin13Next 7)) + f (fin13Next 8)) + f (fin13Next 9)) + f (fin13Next 10)) +
      f (fin13Next 11)) + f (fin13Next 12) =
    ((((((((((((0 + f 0) + f 1) + f 2) + f 3) + f 4) + f 5) + f 6) +
      f 7) + f 8) + f 9) + f 10) + f 11) + f 12
  have h0 : fin13Next 0 = 1 := rfl
  have h1 : fin13Next 1 = 2 := rfl
  have h2 : fin13Next 2 = 3 := rfl
  have h3 : fin13Next 3 = 4 := rfl
  have h4 : fin13Next 4 = 5 := rfl
  have h5 : fin13Next 5 = 6 := rfl
  have h6 : fin13Next 6 = 7 := rfl
  have h7 : fin13Next 7 = 8 := rfl
  have h8 : fin13Next 8 = 9 := rfl
  have h9 : fin13Next 9 = 10 := rfl
  have h10 : fin13Next 10 = 11 := rfl
  have h11 : fin13Next 11 = 12 := rfl
  have h12 : fin13Next 12 = 0 := rfl
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12]
  omega

/-- Exact upper bound: every independent set of `C₁₃` has cardinality at most `6`. -/
theorem c13_alpha_le_six (S : Fin 13 → Bool) (hS : isIndepSet c13Graph S = true) :
    cardBool S ≤ 6 := by
  have hind := (isIndepSet_iff c13Graph S).mp hS
  have hstep : ∀ i : Fin 13,
      (if S i then 1 else 0) + (if S (fin13Next i) then 1 else 0) ≤ 1 := by
    intro i
    cases hi : S i
    · cases hni : S (fin13Next i) <;> decide
    · cases hni : S (fin13Next i)
      · decide
      · exfalso
        have hfalse := hind i (fin13Next i) hi hni
        have htrue := c13_adj_next i
        rw [htrue] at hfalse
        cases hfalse
  have hsum_le :
      sumNat 13 (fun i => (if S i then 1 else 0) + (if S (fin13Next i) then 1 else 0)) ≤
        sumNat 13 (fun _ => 1) :=
    sumNat_le_sumNat 13 _ _ hstep
  rw [sumNat_add, sumNat13_shift (fun i => if S i then 1 else 0), sumNat_const] at hsum_le
  unfold cardBool
  omega

/-! ## Section 5: Explicit 39-Vertex Zero-Conflict Independent Set in `C₁₃ ⊠ C₁₃` -/

/-- Strong product `C₁₃ ⊠ C₁₃` on `Fin (13 * 13)` (169 vertices). -/
def c13Sq : FinGraph (13 * 13) := strongProd c13Graph c13Graph

/-- Pair-level adjacency test in `C₁₃ ⊠ C₁₃`. -/
def c13SqAdjPair (a b : Fin 13 × Fin 13) : Bool :=
  (a != b) &&
    ((a.1 == b.1) || c13Adj a.1 b.1) &&
    ((a.2 == b.2) || c13Adj a.2 b.2)

/-- Explicit list of all 39 vertices `(r, (2r + 4j) mod 13)` for `r ∈ Fin 13, j ∈ Fin 3`,
sorted lexicographically. -/
def c13SqWitness39Coords : List (Fin 13 × Fin 13) :=
  [ (0, 0), (0, 4), (0, 8), (1, 2), (1, 6), (1, 10),
    (2, 4), (2, 8), (2, 12), (3, 1), (3, 6), (3, 10),
    (4, 3), (4, 8), (4, 12), (5, 1), (5, 5), (5, 10),
    (6, 3), (6, 7), (6, 12), (7, 1), (7, 5), (7, 9),
    (8, 3), (8, 7), (8, 11), (9, 0), (9, 5), (9, 9),
    (10, 2), (10, 7), (10, 11), (11, 0), (11, 4), (11, 9),
    (12, 2), (12, 6), (12, 11) ]

/-- Algebraic indicator: `(y - 2x) mod 13 ∈ {0, 4, 8}`. -/
def c13SqWitness39Pair (p : Fin 13 × Fin 13) : Bool :=
  let d := (p.2.val + 13 - (2 * p.1.val) % 13) % 13
  d == 0 || d == 4 || d == 8

/-- Indicator function on `Fin (13 * 13)`. -/
def c13SqWitness39 (v : Fin (13 * 13)) : Bool :=
  c13SqWitness39Pair (prodFst v, prodSnd v)

/-- Kernel verification that the explicit 39-element list has exact length 39. -/
theorem c13SqWitness39Coords_length : c13SqWitness39Coords.length = 39 := by decide

/-- Kernel verification that all 39 listed vertices are pairwise distinct. -/
theorem c13SqWitness39Coords_nodup : c13SqWitness39Coords.Nodup := by decide

/-- Kernel verification that the algebraic indicator matches the explicit 39-element list
on all `13 × 13 = 169` vertices. -/
theorem c13SqWitness39Pair_eq_coords :
    ∀ x y : Fin 13, c13SqWitness39Pair (x, y) = c13SqWitness39Coords.contains (x, y) := by
  decide

/-- Kernel verification of exact zero conflicts across all `39 × 39 = 1,521` pairs in the
explicit 39-vertex witness. -/
def c13SqWitness39CoordsZeroConflict : Bool :=
  c13SqWitness39Coords.all fun u =>
    c13SqWitness39Coords.all fun v =>
      !(c13SqAdjPair u v)

theorem c13SqWitness39Coords_zero_conflict : c13SqWitness39CoordsZeroConflict = true := by
  decide

theorem c13SqWitness39Coords_indep :
    ∀ u v, u ∈ c13SqWitness39Coords → v ∈ c13SqWitness39Coords → c13SqAdjPair u v = false := by
  intro u v hu hv
  have h := c13SqWitness39Coords_zero_conflict
  unfold c13SqWitness39CoordsZeroConflict at h
  rw [List.all_eq_true] at h
  have h1 := h u hu
  rw [List.all_eq_true] at h1
  have h2 := h1 v hv
  cases hadj : c13SqAdjPair u v
  · rfl
  · rw [hadj] at h2; cases h2

theorem c13Sq_adj_eq_pair (a b : Fin (13 * 13)) :
    c13Sq.adj a b = c13SqAdjPair (prodFst a, prodSnd a) (prodFst b, prodSnd b) := by
  unfold c13Sq strongProd c13SqAdjPair c13Graph
  dsimp
  have hne : (a != b) = ((prodFst a, prodSnd a) != (prodFst b, prodSnd b)) := by
    cases hab : a == b
    · have hneq : (prodFst a, prodSnd a) ≠ (prodFst b, prodSnd b) := by
        intro he
        have h1 : prodFst a = prodFst b := congrArg Prod.fst he
        have h2 : prodSnd a = prodSnd b := congrArg Prod.snd he
        have hf : a.val / 13 = b.val / 13 := congrArg Fin.val h1
        have hs : a.val % 13 = b.val % 13 := congrArg Fin.val h2
        have hv : a.val = b.val := by
          have ha := Nat.div_add_mod a.val 13
          have hb := Nat.div_add_mod b.val 13
          rw [hf, hs] at ha
          omega
        exact (beq_eq_false_iff_ne.mp hab) (Fin.ext hv)
      simp [bne, hab, beq_eq_false_iff_ne.mpr hneq]
    · have heq : a = b := beq_iff_eq.mp hab
      subst heq
      simp [bne]
  rw [hne]

/-- Main witness theorem 1: `c13SqWitness39` is a zero-conflict independent set in
`C₁₃ ⊠ C₁₃`. -/
theorem c13SqWitness39_indep : isIndepSet c13Sq c13SqWitness39 = true := by
  rw [isIndepSet_iff]
  intro a b ha hb
  rw [c13Sq_adj_eq_pair]
  unfold c13SqWitness39 at ha hb
  rw [c13SqWitness39Pair_eq_coords, List.contains_eq_mem, decide_eq_true_eq] at ha hb
  exact c13SqWitness39Coords_indep _ _ ha hb

/-- Main witness theorem 2: `c13SqWitness39` has exact cardinality `39`. -/
def c13SqWitness39PairCard : Nat :=
  sumNat 13 (fun x => sumNat 13 (fun y => if c13SqWitness39Pair (x, y) then 1 else 0))

theorem c13SqWitness39PairCard_eq : c13SqWitness39PairCard = 39 := by decide

theorem c13SqWitness39_card : cardBool c13SqWitness39 = 39 := by
  unfold cardBool
  rw [sumNat_mul 13 13]
  have hpt : (fun i : Fin 13 => sumNat 13 (fun j : Fin 13 =>
      if c13SqWitness39 ⟨i.val * 13 + j.val, by
        calc
          i.val * 13 + j.val < i.val * 13 + 13 := Nat.add_lt_add_left j.isLt _
          _ = (i.val + 1) * 13 := by rw [Nat.succ_mul]
          _ ≤ 13 * 13 := Nat.mul_le_mul_right 13 i.isLt⟩ then 1 else 0)) =
      (fun i : Fin 13 => sumNat 13 (fun j : Fin 13 =>
      if c13SqWitness39Pair (i, j) then 1 else 0)) := by
    funext i
    congr 1; funext j
    have henc : (⟨i.val * 13 + j.val, _⟩ : Fin (13 * 13)) = prodEnc i j := rfl
    unfold c13SqWitness39
    rw [henc, prodFst_enc, prodSnd_enc]
  rw [hpt]
  exact c13SqWitness39PairCard_eq

/-- Bonus kernel verification: `c13SqWitness39` is maximal (0 uncovered vertices in
`C₁₃ ⊠ C₁₃`). -/
def c13SqWitness39MaximalCheck : Bool :=
  (List.finRange 13).all fun x =>
    (List.finRange 13).all fun y =>
      c13SqWitness39Pair (x, y) ||
        c13SqWitness39Coords.any (fun u => c13SqAdjPair u (x, y))

theorem c13SqWitness39_maximal_pair : c13SqWitness39MaximalCheck = true := by decide

theorem c13SqWitness39_maximal :
    ∀ v : Fin (13 * 13),
      c13SqWitness39 v = true ∨
        ∃ u : Fin (13 * 13), c13SqWitness39 u = true ∧ c13Sq.adj u v = true := by
  intro v
  have h := c13SqWitness39_maximal_pair
  unfold c13SqWitness39MaximalCheck at h
  rw [List.all_eq_true] at h
  have h1 := h (prodFst v) (List.mem_finRange _)
  rw [List.all_eq_true] at h1
  have h2 := h1 (prodSnd v) (List.mem_finRange _)
  rw [Bool.or_eq_true] at h2
  rcases h2 with hmem | hcov
  · exact Or.inl hmem
  · right
    rw [List.any_eq_true] at hcov
    obtain ⟨u, hu_mem, hu_adj⟩ := hcov
    refine ⟨prodEnc u.1 u.2, ?_, ?_⟩
    · unfold c13SqWitness39
      rw [prodFst_enc, prodSnd_enc, c13SqWitness39Pair_eq_coords, List.contains_eq_mem,
        decide_eq_true_eq]
      exact hu_mem
    · rw [c13Sq_adj_eq_pair, prodFst_enc, prodSnd_enc]
      exact hu_adj

/-- Combined witness theorem: `α(C₁₃ ⊠ C₁₃) ≥ 39`. -/
theorem c13Sq_alpha_ge_39 :
    ∃ S : Fin (13 * 13) → Bool, isIndepSet c13Sq S = true ∧ cardBool S = 39 :=
  ⟨c13SqWitness39, c13SqWitness39_indep, c13SqWitness39_card⟩

/-! ## Section 6: Deduction `φ(C₁₃)² ≥ 39` for Every Valid Submultiplicative Functional -/

/-- A rational-valued graph functional satisfying `α(G) ≤ φ(G)` and strong-product
submultiplicativity `φ(G ⊠ H) ≤ φ(G) · φ(H)`. -/
structure ValidSubmultPhi where
  val : ∀ {n : Nat}, FinGraph n → Qnn
  alpha_le : ∀ {n : Nat} (G : FinGraph n) (S : Fin n → Bool),
    isIndepSet G S = true → Qnn.ofNat (cardBool S) ≤ val G
  submult : ∀ {m n : Nat} (G : FinGraph m) (H : FinGraph n),
    val (strongProd G H) ≤ val G * val H

/-- Headline bound: `39 ≤ φ(C₁₃)²` in `Qnn`. -/
theorem phi_c13_sq_ge_39 (φ : ValidSubmultPhi) :
    Qnn.ofNat 39 ≤ φ.val c13Graph * φ.val c13Graph := by
  have h1 : Qnn.ofNat 39 ≤ φ.val c13Sq := by
    have := φ.alpha_le c13Sq c13SqWitness39 c13SqWitness39_indep
    rwa [c13SqWitness39_card] at this
  exact Qnn.le_trans h1 (φ.submult c13Graph c13Graph)

/-- Root-free `Nat` corollary: `39 · q.den² ≤ q.num²`. -/
theorem phi_c13_sq_ge_39_nat (φ : ValidSubmultPhi) :
    39 * (φ.val c13Graph).den ^ 2 ≤ (φ.val c13Graph).num ^ 2 :=
  (Qnn.ofNat_le_mul_self_iff 39 (φ.val c13Graph)).mp (phi_c13_sq_ge_39 φ)

/-- Upper-cut form (covers possibly irrational values such as `ϑ(C₁₃)` or `φ_T097(C₁₃)`):
any rational upper bound `q` on `φ(C₁₃)` must satisfy `39 ≤ q²`. -/
theorem upper_bound_c13_sq_ge_39 (φ : ValidSubmultPhi) (q : Qnn) (hq : φ.val c13Graph ≤ q) :
    Qnn.ofNat 39 ≤ q * q :=
  Qnn.le_trans (phi_c13_sq_ge_39 φ) (Qnn.mul_le_mul hq hq)

/-! ## Section 7: Kernel-Verified Exact Lovász Dual Certificate `ϑ(C₁₃) ≤ 129/20`

We certify that the dual matrix
`M = (129/20) I - J + (33/10) A_{C₁₃}`
is strictly positive definite without invoking `Real.cos` or Mathlib.
Clearing the denominator `20`,
`M₂₀ = 129 I - 20 J + 66 A_{C₁₃}`
has integer entries `109` (diagonal), `46` (edges of `C₁₃`), `-20` (non-edges).
With scale `100² = 10000`, we exhibit exact `13 × 13` integer matrices `B_cert` and `R_cert`
and kernel-check by `decide`:
1. `10000 · M₂₀ = B_certᵀ B_cert + R_cert`,
2. `R_cert` is symmetric, and
3. `R_cert` is strictly diagonally dominant (`min margin = 4036 > 0`).

Since `xᵀ B_certᵀ B_cert x = ‖B_cert x‖² ≥ 0` and every symmetric diagonally dominant
matrix satisfies `xᵀ R_cert x ≥ 0` (strictly `> 0` for `x ≠ 0`), it follows that `M₂₀`
is strictly positive definite, and hence every scaled rational Lovász primal matrix
`X = ∑_{m : Fin r} w_m u_m u_mᵀ` (`w_m ≥ 0`, `Tr(X) = D²`, `X_{ij} = 0` on edges of `C₁₃`)
obeys `20 · ∑_{i,j} X_{ij} ≤ 129 · D²`.
-/

/-- Exact integer dual matrix `M₂₀ = 129 I - 20 J + 66 A_{C₁₃}`. -/
def M20 (i j : Fin 13) : Int :=
  if i == j then 109 else if c13Adj i j then 46 else -20

def B_cert_data : Array (Array Int) := #[
  #[ 1040,   442,  -192,  -192,  -192,  -192,  -192,  -192,  -192,  -192,  -192,  -192,   442],
  #[    0,   942,   579,  -122,  -122,  -122,  -122,  -122,  -122,  -122,  -122,  -122,  -420],
  #[    0,     0,   843,   586,  -197,  -197,  -197,  -197,  -197,  -197,  -197,  -197,   152],
  #[    0,     0,     0,   829,   632,  -164,  -164,  -164,  -164,  -164,  -164,  -164,  -308],
  #[    0,     0,     0,     0,   769,   615,  -243,  -243,  -243,  -243,  -243,  -243,    76],
  #[    0,     0,     0,     0,     0,   765,   642,  -220,  -220,  -220,  -220,  -220,  -305],
  #[    0,     0,     0,     0,     0,     0,   702,   605,  -336,  -336,  -336,  -336,    39],
  #[    0,     0,     0,     0,     0,     0,     0,   701,   625,  -317,  -317,  -317,  -370],
  #[    0,     0,     0,     0,     0,     0,     0,     0,   595,   538,  -571,  -571,    15],
  #[    0,     0,     0,     0,     0,     0,     0,     0,     0,   595,   553,  -557,  -585],
  #[    0,     0,     0,     0,     0,     0,     0,     0,     0,     0,   108,    27,   -75],
  #[    0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     0,    78,    63],
  #[    0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     0,     0,    46]
]

def R_cert_data : Array (Array Int) := #[
  #[ 8400,   320,  -320,  -320,  -320,  -320,  -320,  -320,  -320,  -320,  -320,  -320,   320],
  #[  320,  7272,  -554,  -212,  -212,  -212,  -212,  -212,  -212,  -212,  -212,  -212,   276],
  #[ -320,  -554,  7246,  -224,  -155,  -155,  -155,  -155,  -155,  -155,  -155,  -155,   -92],
  #[ -320,  -212,  -224,  7615,  -234,  -350,  -350,  -350,  -350,  -350,  -350,  -350,  -116],
  #[ -320,  -212,  -155,  -234,  8658,   156,   -42,   -42,   -42,   -42,   -42,   -42,  -220],
  #[ -320,  -212,  -155,  -350,   156,  9097,   862,   292,   292,   292,   292,   292,  -359],
  #[ -320,  -212,  -155,  -350,   -42,   862,  8530,    28,   610,   610,   610,   610,   -44],
  #[ -320,  -212,  -155,  -350,   -42,   292,    28,  7672,   253,   595,   595,   595,   199],
  #[ -320,  -212,  -155,  -350,   -42,   292,   610,   253,  7552,   217,    72,    72,  -147],
  #[ -320,  -212,  -155,  -350,   -42,   292,   610,   595,   217,  8244,  -124,   326,   243],
  #[ -320,  -212,  -155,  -350,   -42,   292,   610,   595,    72,  -124,  8199,   777,   408],
  #[ -320,  -212,  -155,  -350,   -42,   292,   610,   595,    72,   326,   777,  8610,    69],
  #[  320,   276,   -92,  -116,  -220,  -359,   -44,   199,  -147,   243,   408,    69,  8886]
]

def B_cert (k i : Fin 13) : Int :=
  (B_cert_data.getD k.val #[]).getD i.val 0

def R_cert (i j : Fin 13) : Int :=
  (R_cert_data.getD i.val #[]).getD j.val 0

def absInt (a : Int) : Int := if 0 ≤ a then a else -a

def quadForm {n : Nat} (A : Fin n → Fin n → Int) (x : Fin n → Int) : Int :=
  sumInt n (fun i => sumInt n (fun j => A i j * x i * x j))

def btbEntry (i j : Fin 13) : Int :=
  sumInt 13 (fun k => B_cert k i * B_cert k j)

def offDiagAbsSum (R : Fin 13 → Fin 13 → Int) (i : Fin 13) : Int :=
  sumInt 13 (fun j => if j == i then 0 else absInt (R i j))

def certDecompCheck : Bool :=
  (List.finRange 13).all fun i =>
    (List.finRange 13).all fun j =>
      10000 * M20 i j == btbEntry i j + R_cert i j

def RCertSymmCheck : Bool :=
  (List.finRange 13).all fun i =>
    (List.finRange 13).all fun j =>
      R_cert i j == R_cert j i

def RCertStrictDDCheck : Bool :=
  (List.finRange 13).all fun i =>
    offDiagAbsSum R_cert i < R_cert i i

theorem cert_decomp : ∀ i j : Fin 13, 10000 * M20 i j = btbEntry i j + R_cert i j := by
  have h : certDecompCheck = true := by decide
  intro i j
  unfold certDecompCheck at h
  rw [List.all_eq_true] at h
  have h1 := h i (List.mem_finRange i)
  rw [List.all_eq_true] at h1
  exact beq_iff_eq.mp (h1 j (List.mem_finRange j))

theorem R_cert_symm : ∀ i j : Fin 13, R_cert i j = R_cert j i := by
  have h : RCertSymmCheck = true := by decide
  intro i j
  unfold RCertSymmCheck at h
  rw [List.all_eq_true] at h
  have h1 := h i (List.mem_finRange i)
  rw [List.all_eq_true] at h1
  exact beq_iff_eq.mp (h1 j (List.mem_finRange j))

theorem R_cert_strict_dd : ∀ i : Fin 13, offDiagAbsSum R_cert i < R_cert i i := by
  have h : RCertStrictDDCheck = true := by decide
  intro i
  unfold RCertStrictDDCheck at h
  rw [List.all_eq_true] at h
  exact decide_eq_true_eq.mp (h i (List.mem_finRange i))

theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases ha : 0 ≤ a
  · exact Int.mul_nonneg ha ha
  · have hna : 0 ≤ -a := by omega
    have hnn := Int.mul_nonneg hna hna
    have heq : (-a) * (-a) = a * a := by rw [Int.neg_mul_neg]
    rwa [heq] at hnn

theorem int_abs_pair_nonneg (r a b : Int) :
    0 ≤ absInt r * (a * a + b * b) + 2 * r * a * b := by
  unfold absInt
  by_cases hr : 0 ≤ r
  · rw [if_pos hr]
    have hid : r * (a * a + b * b) + 2 * r * a * b = r * ((a + b) * (a + b)) := by
      have hcomm : r * (b * a) = r * (a * b) := by rw [Int.mul_comm b a]
      have hass : 2 * r * a * b = 2 * (r * (a * b)) := by
        simp only [Int.mul_assoc]
      simp only [Int.mul_add, Int.add_mul]
      rw [hcomm, hass]
      omega
    rw [hid]
    exact Int.mul_nonneg hr (int_sq_nonneg (a + b))
  · rw [if_neg hr]
    have hnr : 0 ≤ -r := by omega
    have hid : -r * (a * a + b * b) + 2 * r * a * b = (-r) * ((a - b) * (a - b)) := by
      have hcomm : r * (b * a) = r * (a * b) := by rw [Int.mul_comm b a]
      have hass : 2 * r * a * b = 2 * (r * (a * b)) := by
        simp only [Int.mul_assoc]
      simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.neg_mul, Int.mul_neg,
        Int.neg_neg]
      rw [hcomm, hass]
      omega
    rw [hid]
    exact Int.mul_nonneg hnr (int_sq_nonneg (a - b))

/-- Exact identity for any symmetric `13 × 13` integer matrix `R`:
`2 · xᵀ R x = 2 · ∑_i (R_ii - ∑_{j≠i} |R_ij|) x_i² + ∑_{i,j} [|R_ij|(x_i² + x_j²) + 2 R_ij x_i x_j]`. -/
theorem two_quadForm_symm_decomp (R : Fin 13 → Fin 13 → Int)
    (hsym : ∀ i j, R i j = R j i) (x : Fin 13 → Int) :
    2 * quadForm R x =
      sumInt 13 (fun i => 2 * (R i i - offDiagAbsSum R i) * (x i * x i)) +
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x i * x i + x j * x j) + 2 * R i j * x i * x j)) := by
  have hsq_swap :
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x j * x j))) =
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x i * x i))) := by
    rw [sumInt_swap]
    apply sumInt_congr; intro i
    apply sumInt_congr; intro j
    have hbeq : (i == j) = (j == i) := by
      cases hij : i == j
      · exact (beq_eq_false_iff_ne.mpr (Ne.symm (beq_eq_false_iff_ne.mp hij))).symm
      · exact (beq_iff_eq.mpr (beq_iff_eq.mp hij).symm).symm
    rw [hbeq, hsym j i]
  have hsplit_pair :
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x i * x i + x j * x j) + 2 * R i j * x i * x j)) =
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x i * x i))) +
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else absInt (R i j) * (x j * x j))) +
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else 2 * R i j * x i * x j)) := by
    have h1 : ∀ i j : Fin 13,
        (if j == i then (0 : Int)
          else absInt (R i j) * (x i * x i + x j * x j) + 2 * R i j * x i * x j) =
        ((if j == i then (0 : Int) else absInt (R i j) * (x i * x i)) +
         (if j == i then (0 : Int) else absInt (R i j) * (x j * x j))) +
         (if j == i then (0 : Int) else 2 * R i j * x i * x j) := by
      intro i j
      by_cases h : j == i
      · simp [h]
      · simp only [if_neg h, Int.mul_add]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (h1 i))]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_add 13 _ _)]
    rw [sumInt_add 13]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_add 13 _ _)]
    rw [sumInt_add 13]
  have hdiag_split : ∀ i j : Fin 13,
      2 * (R i j * x i * x j) =
      (if j == i then 2 * R i i * (x i * x i) else 0) +
      (if j == i then 0 else 2 * R i j * x i * x j) := by
    intro i j
    by_cases h : j == i
    · have heq : j = i := beq_iff_eq.mp h
      subst heq
      simp only [beq_self_eq_true, if_true, Int.add_zero]
      simp only [Int.mul_assoc]
    · simp only [if_neg h, Int.zero_add, Int.mul_assoc]
  have hlhs : 2 * quadForm R x =
      sumInt 13 (fun i => 2 * R i i * (x i * x i)) +
      sumInt 13 (fun i => sumInt 13 (fun j =>
        if j == i then 0 else 2 * R i j * x i * x j)) := by
    unfold quadForm
    rw [← sumInt_mul_left]
    rw [sumInt_congr 13 _ _ (fun i => (sumInt_mul_left 13 2 _).symm)]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (hdiag_split i))]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_add 13 _ _)]
    rw [sumInt_add 13]
    congr 1
    apply sumInt_congr; intro i
    have hEq : (fun j : Fin 13 => if j == i then 2 * R i i * (x i * x i) else 0) =
        (fun j : Fin 13 => if j = i then 2 * R i i * (x i * x i) else 0) := by
      funext j
      by_cases h : j = i
      · simp [h]
      · simp [h, beq_eq_false_iff_ne.mpr h]
    rw [hEq]
    exact sumInt_eq_if_diag 13 i _
  have hmargin :
      sumInt 13 (fun i => 2 * (R i i - offDiagAbsSum R i) * (x i * x i)) +
      (sumInt 13 (fun i => sumInt 13 (fun j =>
          if j == i then 0 else absInt (R i j) * (x i * x i))) +
       sumInt 13 (fun i => sumInt 13 (fun j =>
          if j == i then 0 else absInt (R i j) * (x i * x i)))) =
      sumInt 13 (fun i => 2 * R i i * (x i * x i)) := by
    have hrow : ∀ i : Fin 13,
        sumInt 13 (fun j => if j == i then 0 else absInt (R i j) * (x i * x i)) =
        offDiagAbsSum R i * (x i * x i) := by
      intro i
      unfold offDiagAbsSum
      rw [← sumInt_mul_right]
      apply sumInt_congr; intro j
      by_cases h : j == i <;> simp [h]
    rw [sumInt_congr 13 _ _ hrow]
    rw [← sumInt_add 13, ← sumInt_add 13]
    apply sumInt_congr; intro i
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul,
      Int.mul_assoc]
    omega
  rw [hsplit_pair, hsq_swap, hlhs]
  omega

theorem R_cert_psd (x : Fin 13 → Int) : 0 ≤ quadForm R_cert x := by
  have h := two_quadForm_symm_decomp R_cert R_cert_symm x
  have h1 : 0 ≤ sumInt 13 (fun i => 2 * (R_cert i i - offDiagAbsSum R_cert i) * (x i * x i)) := by
    apply sumInt_nonneg; intro i
    have hm := R_cert_strict_dd i
    have h2m : 0 ≤ 2 * (R_cert i i - offDiagAbsSum R_cert i) := by omega
    exact Int.mul_nonneg h2m (int_sq_nonneg (x i))
  have h2 : 0 ≤ sumInt 13 (fun i => sumInt 13 (fun j =>
      if j == i then 0
      else absInt (R_cert i j) * (x i * x i + x j * x j) + 2 * R_cert i j * x i * x j)) := by
    apply sumInt_nonneg; intro i
    apply sumInt_nonneg; intro j
    by_cases hji : j == i
    · rw [if_pos hji]; exact Int.le_refl 0
    · rw [if_neg hji]; exact int_abs_pair_nonneg (R_cert i j) (x i) (x j)
  omega

theorem R_cert_pd (x : Fin 13 → Int) (i0 : Fin 13) (hx : x i0 ≠ 0) :
    0 < quadForm R_cert x := by
  have h := two_quadForm_symm_decomp R_cert R_cert_symm x
  have h1 : 0 < sumInt 13 (fun i => 2 * (R_cert i i - offDiagAbsSum R_cert i) * (x i * x i)) := by
    apply sumInt_pos_of_exists
    · intro i
      have hm := R_cert_strict_dd i
      have h2m : 0 ≤ 2 * (R_cert i i - offDiagAbsSum R_cert i) := by omega
      exact Int.mul_nonneg h2m (int_sq_nonneg (x i))
    · refine ⟨i0, ?_⟩
      have hm := R_cert_strict_dd i0
      have h2m : 0 < 2 * (R_cert i0 i0 - offDiagAbsSum R_cert i0) := by omega
      have hsq : 0 < x i0 * x i0 := by
        have hnn := int_sq_nonneg (x i0)
        have hne : x i0 * x i0 ≠ 0 := by
          intro hz
          rcases Int.mul_eq_zero.mp hz with h0 | h0 <;> exact hx h0
        omega
      exact Int.mul_pos h2m hsq
  have h2 : 0 ≤ sumInt 13 (fun i => sumInt 13 (fun j =>
      if j == i then 0
      else absInt (R_cert i j) * (x i * x i + x j * x j) + 2 * R_cert i j * x i * x j)) := by
    apply sumInt_nonneg; intro i
    apply sumInt_nonneg; intro j
    by_cases hji : j == i
    · rw [if_pos hji]; exact Int.le_refl 0
    · rw [if_neg hji]; exact int_abs_pair_nonneg (R_cert i j) (x i) (x j)
  omega

theorem quadForm_btb_eq_sos (x : Fin 13 → Int) :
    quadForm btbEntry x =
      sumInt 13 (fun k =>
        let s := sumInt 13 (fun i => B_cert k i * x i)
        s * s) := by
  unfold quadForm btbEntry
  have hinner : ∀ i : Fin 13,
      sumInt 13 (fun j => sumInt 13 (fun k => B_cert k i * B_cert k j) * x i * x j) =
      sumInt 13 (fun k => (B_cert k i * x i) * sumInt 13 (fun j => B_cert k j * x j)) := by
    intro i
    have hstep : ∀ j : Fin 13,
        sumInt 13 (fun k => B_cert k i * B_cert k j) * x i * x j =
        sumInt 13 (fun k => (B_cert k i * x i) * (B_cert k j * x j)) := by
      intro j
      rw [← sumInt_mul_right, ← sumInt_mul_right]
      apply sumInt_congr; intro k
      simp only [Int.mul_assoc, Int.mul_left_comm]
    rw [sumInt_congr 13 _ _ hstep]
    rw [sumInt_swap]
    apply sumInt_congr; intro k
    rw [← sumInt_mul_left]
  rw [sumInt_congr 13 _ _ hinner, sumInt_swap]
  apply sumInt_congr; intro k
  rw [← sumInt_mul_right]

/-- Kernel-certified positive semidefiniteness of `M₂₀ = 129 I - 20 J + 66 A_{C₁₃}`. -/
theorem M20_psd (x : Fin 13 → Int) : 0 ≤ quadForm M20 x := by
  have hscale : 10000 * quadForm M20 x = quadForm btbEntry x + quadForm R_cert x := by
    unfold quadForm
    rw [← sumInt_mul_left]
    rw [sumInt_congr 13 _ _ (fun i => (sumInt_mul_left 13 10000 _).symm)]
    have hpt : ∀ i j : Fin 13,
        10000 * (M20 i j * x i * x j) =
        btbEntry i j * x i * x j + R_cert i j * x i * x j := by
      intro i j
      have hd := cert_decomp i j
      calc
        10000 * (M20 i j * x i * x j)
            = (10000 * M20 i j) * x i * x j := by simp only [Int.mul_assoc]
        _ = (btbEntry i j + R_cert i j) * x i * x j := by rw [hd]
        _ = btbEntry i j * x i * x j + R_cert i j * x i * x j := by
            simp only [Int.add_mul]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (hpt i))]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_add 13 _ _)]
    rw [sumInt_add 13]
  have hsos : 0 ≤ quadForm btbEntry x := by
    rw [quadForm_btb_eq_sos]
    exact sumInt_nonneg 13 _ (fun k => int_sq_nonneg _)
  have hR := R_cert_psd x
  omega

/-- Kernel-certified strict positive definiteness of `M₂₀ = 129 I - 20 J + 66 A_{C₁₃}`. -/
theorem M20_pd (x : Fin 13 → Int) (i0 : Fin 13) (hx : x i0 ≠ 0) : 0 < quadForm M20 x := by
  have hscale : 10000 * quadForm M20 x = quadForm btbEntry x + quadForm R_cert x := by
    unfold quadForm
    rw [← sumInt_mul_left]
    rw [sumInt_congr 13 _ _ (fun i => (sumInt_mul_left 13 10000 _).symm)]
    have hpt : ∀ i j : Fin 13,
        10000 * (M20 i j * x i * x j) =
        btbEntry i j * x i * x j + R_cert i j * x i * x j := by
      intro i j
      have hd := cert_decomp i j
      calc
        10000 * (M20 i j * x i * x j)
            = (10000 * M20 i j) * x i * x j := by simp only [Int.mul_assoc]
        _ = (btbEntry i j + R_cert i j) * x i * x j := by rw [hd]
        _ = btbEntry i j * x i * x j + R_cert i j * x i * x j := by
            simp only [Int.add_mul]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (hpt i))]
    rw [sumInt_congr 13 _ _ (fun i => sumInt_add 13 _ _)]
    rw [sumInt_add 13]
  have hsos : 0 ≤ quadForm btbEntry x := by
    rw [quadForm_btb_eq_sos]
    exact sumInt_nonneg 13 _ (fun k => int_sq_nonneg _)
  have hR := R_cert_pd x i0 hx
  omega

/-- Exact dual bound on `ϑ(C₁₃)`: for every finite rank-`r` weighted PSD matrix
`X_{ij} = ∑_{m : Fin r} w_m u_m(i) u_m(j)` (`w_m ≥ 0`) with `X_{ij} = 0` on edges of `C₁₃`,
we have `20 · ∑_{i,j} X_{ij} ≤ 129 · Tr(X)`.
In particular, when `Tr(X) = 1` (at any common integer scale `D > 0`), `∑_{i,j} X_{ij} ≤ 129/20`. -/
theorem c13_lovasz_dual_bound (r : Nat) (w : Fin r → Int) (hw : ∀ m, 0 ≤ w m)
    (u : Fin r → Fin 13 → Int)
    (hedge : ∀ i j : Fin 13, c13Adj i j = true →
      sumInt r (fun m => w m * u m i * u m j) = 0) :
    20 * sumInt 13 (fun i => sumInt 13 (fun j => sumInt r (fun m => w m * u m i * u m j))) ≤
      129 * sumInt 13 (fun i => sumInt r (fun m => w m * u m i * u m i)) := by
  let X : Fin 13 → Fin 13 → Int := fun i j => sumInt r (fun m => w m * u m i * u m j)
  have hpair_nonneg : 0 ≤ sumInt 13 (fun i => sumInt 13 (fun j => M20 i j * X i j)) := by
    have hswap :
        sumInt 13 (fun i => sumInt 13 (fun j => M20 i j * X i j)) =
        sumInt r (fun m => w m * quadForm M20 (u m)) := by
      have h1 : ∀ i j : Fin 13,
          M20 i j * X i j = sumInt r (fun m => w m * (M20 i j * u m i * u m j)) := by
        intro i j
        dsimp only [X]
        rw [← sumInt_mul_left]
        apply sumInt_congr; intro m
        simp only [Int.mul_assoc, Int.mul_left_comm]
      rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (h1 i))]
      rw [sumInt_congr 13 _ _ (fun i => sumInt_swap 13 r _)]
      rw [sumInt_swap 13 r]
      apply sumInt_congr; intro m
      unfold quadForm
      rw [← sumInt_mul_left]
      apply sumInt_congr; intro i
      rw [← sumInt_mul_left]
    rw [hswap]
    exact sumInt_nonneg r _ (fun m => Int.mul_nonneg (hw m) (M20_psd (u m)))
  have hexpand : ∀ i j : Fin 13,
      M20 i j * X i j = (if j = i then 129 * X i i else 0) - 20 * X i j := by
    intro i j
    unfold M20
    by_cases hji : j = i
    · subst hji
      simp only [beq_self_eq_true, if_true]
      omega
    · have hij : (i == j) = false := beq_eq_false_iff_ne.mpr (Ne.symm hji)
      rw [if_neg (by simp [hij]), if_neg hji]
      cases hadj : c13Adj i j
      · simp only [Bool.false_eq_true, if_false]; omega
      · simp only [if_true]
        have hx0 : X i j = 0 := hedge i j hadj
        rw [hx0]; omega
  rw [sumInt_congr 13 _ _ (fun i => sumInt_congr 13 _ _ (hexpand i))] at hpair_nonneg
  rw [sumInt_congr 13 _ _ (fun i => sumInt_sub 13 _ _)] at hpair_nonneg
  rw [sumInt_sub 13] at hpair_nonneg
  have hdiag :
      sumInt 13 (fun i => sumInt 13 (fun j => if j = i then 129 * X i i else 0)) =
      129 * sumInt 13 (fun i => X i i) := by
    rw [sumInt_congr 13 _ _ (fun i => sumInt_eq_if_diag 13 i (129 * X i i))]
    exact sumInt_mul_left 13 129 (fun i => X i i)
  have hsumJ :
      sumInt 13 (fun i => sumInt 13 (fun j => 20 * X i j)) =
      20 * sumInt 13 (fun i => sumInt 13 (fun j => X i j)) := by
    rw [sumInt_congr 13 _ _ (fun i => sumInt_mul_left 13 20 (fun j => X i j))]
    exact sumInt_mul_left 13 20 _
  rw [hdiag, hsumJ] at hpair_nonneg
  dsimp only [X] at hpair_nonneg
  omega

/-- Convenience rational upper bound constant `129 / 20 = 6.45` on `ϑ(C₁₃)`. -/
def thetaC13Upper : Qnn := Qnn.ofFrac 129 20 (by decide)

/-! ## Section 8: Exact Kill of `P2-W15-THETA-REFLECT-T097`

`P2-W15-THETA-REFLECT-T097` defines
  `φ_T097(G) = max(α(G), ϑ(G)^{97/100} · ϑ(Ḡ)^{3/100})`.

On `C₁₃`:
- `α(C₁₃) = 6`, so `6² = 36 < 39`.
- `ϑ(C₁₃) · ϑ(C̄₁₃) = 13` (vertex-transitivity), so
  `φ_refl(C₁₃)^{100} = ϑ(C₁₃)^{97} · ϑ(C̄₁₃)^{3} = 13³ · ϑ(C₁₃)^{94}`.
- By Section 7, `ϑ(C₁₃) ≤ 129/20 = 6.45`.
- Exact arithmetic gives `13³ · 129⁹⁴ < 39⁵⁰ · 20⁹⁴`, i.e.,
  `13³ · (129/20)⁹⁴ < 39⁵⁰`.
- Raising `39 ≤ φ(C₁₃)²` to the 50th power forces `39⁵⁰ ≤ φ(C₁₃)^{100}`, contradiction!
-/

/-- Helper: exact `Nat` exponentiation inequality `13³ · 129⁹⁴ < 39⁵⁰ · 20⁹⁴`
(verified in the Lean 4 kernel). -/
theorem t097_pow100_lt_39_pow50 : 13 ^ 3 * 129 ^ 94 < 39 ^ 50 * 20 ^ 94 := by decide

/-- `Qnn` form: `13³ · (129/20)⁹⁴ < 39⁵⁰`. -/
theorem t097_qnn_lt_39_pow50 :
    Qnn.mul (Qnn.ofNat (13 ^ 3)) (Qnn.pow thetaC13Upper 94) < Qnn.ofNat (39 ^ 50) := by
  change 13 ^ 3 * (Qnn.pow thetaC13Upper 94).num * 1 <
    39 ^ 50 * (1 * (Qnn.pow thetaC13Upper 94).den)
  rw [Qnn.pow_num, Qnn.pow_den, Nat.mul_one, Nat.one_mul]
  exact t097_pow100_lt_39_pow50

/-- Exact kill theorem for `P2-W15-THETA-REFLECT-T097`:
No valid submultiplicative functional `φ` can satisfy `φ(C₁₃) ≤ max(α(C₁₃), ϑ(C₁₃)^{97/100}·ϑ(C̄₁₃)^{3/100})`
when `ϑ(C₁₃) ≤ 129/20` and `ϑ(C₁₃)·ϑ(C̄₁₃) = 13`. -/
theorem kill_P2_W15_THETA_REFLECT_T097
    (φ : ValidSubmultPhi)
    (t tbar : Qnn)
    (ht_le : t ≤ thetaC13Upper)
    (hvt : Qnn.eqv (t * tbar) (Qnn.ofNat 13))
    (hcase :
      (∃ S : Fin 13 → Bool, isIndepSet c13Graph S = true ∧ φ.val c13Graph ≤ Qnn.ofNat (cardBool S))
      ∨ Qnn.pow (φ.val c13Graph) 100 ≤ Qnn.pow t 97 * Qnn.pow tbar 3) :
    False := by
  have h39 : Qnn.ofNat 39 ≤ φ.val c13Graph * φ.val c13Graph := phi_c13_sq_ge_39 φ
  rcases hcase with ⟨S, hS_indep, hle_alpha⟩ | hle_refl
  · have h6 : cardBool S ≤ 6 := c13_alpha_le_six S hS_indep
    have hle6 : φ.val c13Graph ≤ Qnn.ofNat 6 :=
      Qnn.le_trans hle_alpha (by change cardBool S * 1 ≤ 6 * 1; omega)
    have hsq : Qnn.ofNat 39 ≤ Qnn.ofNat 6 * Qnn.ofNat 6 :=
      Qnn.le_trans h39 (Qnn.mul_le_mul hle6 hle6)
    change 39 * (1 * 1) ≤ (6 * 6) * 1 at hsq
    omega
  · have hpow50 : Qnn.pow (Qnn.ofNat 39) 50 ≤ Qnn.pow (φ.val c13Graph * φ.val c13Graph) 50 :=
      Qnn.pow_le_pow h39 50
    have h39_50_le_phi100 : Qnn.ofNat (39 ^ 50) ≤ Qnn.pow (φ.val c13Graph) 100 := by
      change 39 ^ 50 * (Qnn.pow (φ.val c13Graph) 100).den ≤
        (Qnn.pow (φ.val c13Graph) 100).num * 1
      change (Qnn.pow (Qnn.ofNat 39) 50).num * (Qnn.pow (φ.val c13Graph * φ.val c13Graph) 50).den ≤
        (Qnn.pow (φ.val c13Graph * φ.val c13Graph) 50).num * (Qnn.pow (Qnn.ofNat 39) 50).den at hpow50
      rw [Qnn.pow_num, Qnn.pow_den, Qnn.pow_num, Qnn.pow_den] at hpow50
      rw [Qnn.pow_num, Qnn.pow_den]
      have hdn : (φ.val c13Graph).den * (φ.val c13Graph).den = (φ.val c13Graph).den ^ 2 :=
        (Nat.pow_two _).symm
      have hnn : (φ.val c13Graph).num * (φ.val c13Graph).num = (φ.val c13Graph).num ^ 2 :=
        (Nat.pow_two _).symm
      change 39 ^ 50 * ((φ.val c13Graph).den * (φ.val c13Graph).den) ^ 50 ≤
        ((φ.val c13Graph).num * (φ.val c13Graph).num) ^ 50 * 1 ^ 50 at hpow50
      rw [hdn, hnn, ← Nat.pow_mul, ← Nat.pow_mul] at hpow50
      simpa using hpow50
    have h39_le_refl : Qnn.ofNat (39 ^ 50) ≤ Qnn.pow t 97 * Qnn.pow tbar 3 :=
      Qnn.le_trans h39_50_le_phi100 hle_refl
    have h39_le_13_t94 :
        Qnn.ofNat (39 ^ 50) ≤ Qnn.mul (Qnn.ofNat (13 ^ 3)) (Qnn.pow t 94) :=
      Qnn.le_of_eqv_right (Qnn.t097_pow100_eqv hvt) h39_le_refl
    have hmono :
        Qnn.mul (Qnn.ofNat (13 ^ 3)) (Qnn.pow t 94) ≤
        Qnn.mul (Qnn.ofNat (13 ^ 3)) (Qnn.pow thetaC13Upper 94) :=
      Qnn.mul_le_mul (Qnn.le_refl _) (Qnn.pow_le_pow ht_le 94)
    have hcontra :
        Qnn.ofNat (39 ^ 50) ≤ Qnn.mul (Qnn.ofNat (13 ^ 3)) (Qnn.pow thetaC13Upper 94) :=
      Qnn.le_trans h39_le_13_t94 hmono
    exact Qnn.not_le_of_lt t097_qnn_lt_39_pow50 hcontra

/-! ## Section 9: Axiom Audits -/

#print axioms c13SqWitness39Coords_length
#print axioms c13SqWitness39Coords_nodup
#print axioms c13SqWitness39_indep
#print axioms c13SqWitness39_card
#print axioms c13SqWitness39_maximal
#print axioms c13Sq_alpha_ge_39
#print axioms c13_alpha_le_six
#print axioms phi_c13_sq_ge_39
#print axioms phi_c13_sq_ge_39_nat
#print axioms M20_psd
#print axioms M20_pd
#print axioms c13_lovasz_dual_bound
#print axioms t097_pow100_lt_39_pow50
#print axioms kill_P2_W15_THETA_REFLECT_T097

end AlphaC13Sq39
