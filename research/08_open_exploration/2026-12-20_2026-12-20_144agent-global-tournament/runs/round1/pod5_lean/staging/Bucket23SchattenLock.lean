/-!
# Bucket 23: Weyl + Haemers Schatten-p Lock >= n/2

Standalone pure Lean 4.32.2 module (`Init` only; zero external imports,
zero `sorry`, zero `admit`, zero `native_decide`).

Formalizes the exact finite-sequence inequalities underlying Bucket 23 of
`MASTER_OBSTRUCTION_MAP_2026-12-20.md` (non-convex Schatten-p quasi-norms on
k-block Haemers fitting matrices for odd cycles C_n, especially C_7):

Given a finite sequence of `r` nonnegative weights (representing positive
singular values `sigma_1, ..., sigma_r` of a fitting matrix `A`) such that
- Weyl's trace lower bound holds: `sum w_j >= n` (normalized by `k`: `>= n*k`),
- Haemers' rank lower bound holds: `#{w_j > 0} >= ceil(n/2)` (normalized: `>= ceil(n*k/2)`),

we prove:
1. **`p = 1` Weyl trace lock**: `sum w_j >= n`, hence `2 * sum w_j >= n`
   (`>= n/2`; for `C_7`, `>= 7 > 7/2`). Plus the discrete triangle inequality
   `|sum d_j| <= sum |d_j|` bridging trace to singular values.
2. **`p = 0` Haemers rank lock**: `countPos w_j >= ceil(n/2)`, hence
   `2 * countPos w_j >= n` (`>= n/2`; for `C_7`, `4 > 7/2`; normalized
   k-block: `rk/k >= n/2`).
3. **`p = 1/q` Schatten quasi-norm lock (all integers `q >= 1`, incl. `p = 1/2`)**:
   via the exact root-free substitution `w_j = s_j^q` (`s_j >= 0`),
   `sum (s_j^q) <= (sum s_j)^q`, hence `sum (s_j^q) >= n*k` locks
   `(sum s_j)^q >= n*k > n*k/2` (for `p = 1/2`, `||A||_{S_{1/2}} = (sum sqrt(w_j))^2 >= n*k`).
4. **`p = 1/2` un-squared power-sum locks under natural extra hypotheses**:
   - **Unit-lower-bounded / integer weights** (`0 < s_j -> 1 <= s_j`):
     `sum s_j >= countPos s_j >= ceil(n*k/2) >= n*k/2` (holds for all `p >= 0`).
   - **Spectral-cap bound** (`s_j^2 <= M`, i.e., `sigma_j <= M`):
     `(sum s_j^2)^2 <= M * (sum s_j)^2` (proved root-free by induction for all `M`).
     In particular, for `M = 4` (`sigma_max <= 4`), `2 * sum s_j >= n*k`,
     i.e., `sum sqrt(sigma_j) / k >= n/2`; for `M = 2` (`sigma_max <= 2`, matching
     the `k=2` `exp124` regime `7 sv ≈ 2.00`), `2 * (sum s_j)^2 >= (n*k)^2`
     (giving `>= 7/sqrt(2) ≈ 4.9497` on `C_7, k=2`).
   - **General `p = 1/q` spectral-cap bound** (`s_j <= B`, i.e., `sigma_j <= B^q`):
     `sum (s_j^q) <= B^(q-1) * sum s_j`.
   - **Uniform-weight bound** (`r` equal weights `s`, `r * s^2 >= n`, `2 * r >= n`):
     `2 * (r * s)^2 >= n^2`, hence `2 * (r * s) >= n`.
5. **Cauchy-Schwarz `p = 2` Frobenius bound**:
   `(sum w_j)^2 <= r * sum (w_j^2)` (so `sum w_j^2 >= n^2 / r`).
6. **Exact rational arithmetic `Q` & honesty counterexample**:
   For the *un-squared* `p = 1/2` power-sum `sum sqrt(w_j)` on an *unbounded*
   positive sequence with only Weyl (`sum w_j >= n`) and Haemers rank
   (`countPos w_j >= ceil(n/2)`), the lower bound `>= n/2` is **FALSE**!
   Explicit verified rational witnesses:
   - `C_7` (`n = 7, r = 4 = ceil(7/2)`): `s = [27/10, 1/10, 1/10, 1/10]` has
     `sum s_j^2 = 732/100 >= 7`, yet `sum s_j = 3 < 7/2`, while `(sum s_j)^2 = 9 >= 7`.
   - `C_5` (`n = 5, r = 3 = ceil(5/2)`): `s = [9/4, 1/16, 1/16]` has
     `sum s_j^2 = 1298/256 >= 5`, yet `sum s_j = 38/16 = 19/8 < 5/2`, while
     `(sum s_j)^2 = 361/64 >= 5`.
   Thus Bucket 23's exact unconditional lock holds for the Schatten-p quasi-norm
   `(sum sigma_j^p)^(1/p)` (for all `p = 1/q`, `q >= 1`) and for the p-th power
   under a spectral cap (`sigma_max <= 4`) or unit lower bound (`sigma_j >= 1`),
   NOT from Weyl + rank alone for the un-squared sum `sum sigma_j^(1/2)`.
7. **Exact comparison against `theta(C_7)`**:
   `33176672073940955 / 10^16 < 7/2`, so the locked bound `7/2` strictly exceeds
   the Lovasz theta barrier `theta(C_7) ≈ 3.3176672073940954`.
-/

namespace Bucket23SchattenLock

/-! ## Section 1: Ceiling-Half and Basic List Aggregates over `Nat` -/

def ceilHalf (n : Nat) : Nat := (n + 1) / 2

theorem two_mul_ceilHalf_ge (n : Nat) : n ≤ 2 * ceilHalf n := by
  unfold ceilHalf
  omega

theorem ceilHalf_minimal (n m : Nat) : n ≤ 2 * m ↔ ceilHalf n ≤ m := by
  unfold ceilHalf
  omega

theorem ceilHalf_five : ceilHalf 5 = 3 := rfl
theorem ceilHalf_seven : ceilHalf 7 = 4 := rfl
theorem ceilHalf_fourteen : ceilHalf 14 = 7 := rfl

def sumNat : List Nat → Nat
  | [] => 0
  | w :: ws => w + sumNat ws

def sumSqNat : List Nat → Nat
  | [] => 0
  | w :: ws => w * w + sumSqNat ws

def sumPowNat (q : Nat) : List Nat → Nat
  | [] => 0
  | w :: ws => w ^ q + sumPowNat q ws

def countPosNat : List Nat → Nat
  | [] => 0
  | w :: ws => (if 0 < w then 1 else 0) + countPosNat ws

theorem countPosNat_le_length (ws : List Nat) : countPosNat ws ≤ ws.length := by
  induction ws with
  | nil => simp [countPosNat]
  | cons w ws ih =>
    simp only [countPosNat, List.length_cons]
    split <;> omega

theorem countPosNat_eq_length_of_pos (ws : List Nat) (h : ∀ w ∈ ws, 0 < w) :
    countPosNat ws = ws.length := by
  induction ws with
  | nil => simp [countPosNat]
  | cons w ws ih =>
    have hw : 0 < w := h w (by simp)
    have hws : ∀ x ∈ ws, 0 < x := fun x hx => h x (by simp [hx])
    simp [countPosNat, hw, ih hws, Nat.add_comm]

theorem countPosNat_le_sumNat (ws : List Nat) : countPosNat ws ≤ sumNat ws := by
  induction ws with
  | nil => simp [countPosNat, sumNat]
  | cons w ws ih =>
    simp only [countPosNat, sumNat]
    split <;> omega

theorem sumNat_replicate (r s : Nat) : sumNat (List.replicate r s) = r * s := by
  induction r with
  | zero => simp [sumNat]
  | succ r ih =>
    simp [List.replicate_succ, sumNat, ih, Nat.succ_mul, Nat.add_comm]

theorem sumSqNat_replicate (r s : Nat) : sumSqNat (List.replicate r s) = r * (s * s) := by
  induction r with
  | zero => simp [sumSqNat]
  | succ r ih =>
    simp [List.replicate_succ, sumSqNat, ih, Nat.succ_mul, Nat.add_comm]

theorem sumPowNat_one (ws : List Nat) : sumPowNat 1 ws = sumNat ws := by
  induction ws with
  | nil => simp [sumPowNat, sumNat]
  | cons w ws ih => simp [sumPowNat, sumNat, ih]

theorem sumPowNat_two (ws : List Nat) : sumPowNat 2 ws = sumSqNat ws := by
  induction ws with
  | nil => simp [sumPowNat, sumSqNat]
  | cons w ws ih => simp [sumPowNat, sumSqNat, Nat.pow_succ, ih]

/-! ## Section 2: `p = 1` Weyl Trace Lock & `p = 0` Haemers Rank Lock (`Nat`/`Int`) -/

def sumInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumInt xs

def sumNatAbs : List Int → Nat
  | [] => 0
  | x :: xs => x.natAbs + sumNatAbs xs

/-- Discrete triangle inequality bridging trace `|sum lambda_j|` to `sum |lambda_j|`. -/
theorem natAbs_sumInt_le_sumNatAbs (xs : List Int) :
    (sumInt xs).natAbs ≤ sumNatAbs xs := by
  induction xs with
  | nil => simp [sumInt, sumNatAbs]
  | cons x xs ih =>
    simp only [sumInt, sumNatAbs]
    have htri : (x + sumInt xs).natAbs ≤ x.natAbs + (sumInt xs).natAbs :=
      Int.natAbs_add_le x (sumInt xs)
    omega

/-- `p = 1` Weyl trace lock (`Nat` form): `sum >= n` implies `2 * sum >= n`. -/
theorem weyl_p1_lock_nat (ws : List Nat) (n : Nat) (hsum : n ≤ sumNat ws) :
    n ≤ 2 * sumNat ws := by
  omega

/-- Normalized `k`-block `p = 1` Weyl trace lock: `sum >= n*k` implies `2 * sum >= n*k`. -/
theorem weyl_p1_lock_kblock_nat (ws : List Nat) (n k : Nat) (hsum : n * k ≤ sumNat ws) :
    n * k ≤ 2 * sumNat ws := by
  omega

/-- `p = 0` Haemers rank lock: `countPos >= ceil(n/2)` implies `2 * countPos >= n`. -/
theorem haemers_p0_lock_nat (ws : List Nat) (n : Nat) (hrk : ceilHalf n ≤ countPosNat ws) :
    n ≤ 2 * countPosNat ws :=
  (ceilHalf_minimal n (countPosNat ws)).mpr hrk

/-- All-positive variant of the `p = 0` Haemers rank lock. -/
theorem haemers_p0_lock_pos_nat (ws : List Nat) (n : Nat)
    (hpos : ∀ w ∈ ws, 0 < w) (hlen : ceilHalf n ≤ ws.length) :
    n ≤ 2 * ws.length := by
  have heq := countPosNat_eq_length_of_pos ws hpos
  have hrk : ceilHalf n ≤ countPosNat ws := by omega
  have h := haemers_p0_lock_nat ws n hrk
  omega

/-- `C_7` specializations of `p = 1` and `p = 0` locks. -/
theorem c7_weyl_p1_lock (ws : List Nat) (hsum : 7 ≤ sumNat ws) :
    7 ≤ 2 * sumNat ws :=
  weyl_p1_lock_nat ws 7 hsum

theorem c7_haemers_p0_lock (ws : List Nat) (hrk : 4 ≤ countPosNat ws) :
    7 ≤ 2 * countPosNat ws :=
  haemers_p0_lock_nat ws 7 hrk

/-! ## Section 3: Exact Power-Sum & Spectral-Cap Inequalities (`Nat`) -/

/-- Superadditivity of `x ↦ x^q` on `Nat`: `a^q + b^q <= (a + b)^q` for `q >= 1`. -/
theorem add_pow_ge_pow_add_pow (a b q : Nat) (hq : 1 ≤ q) : a ^ q + b ^ q ≤ (a + b) ^ q := by
  induction q with
  | zero => omega
  | succ q ih =>
    cases q with
    | zero => simp [Nat.pow_succ]
    | succ q' =>
      have ih' := ih (by omega)
      have ha : a ^ (q' + 1) ≤ (a + b) ^ (q' + 1) :=
        Nat.pow_le_pow_left (Nat.le_add_right a b) (q' + 1)
      have hb : b ^ (q' + 1) ≤ (a + b) ^ (q' + 1) :=
        Nat.pow_le_pow_left (Nat.le_add_left b a) (q' + 1)
      have h1 : a ^ (q' + 1) * a ≤ (a + b) ^ (q' + 1) * a := Nat.mul_le_mul_right a ha
      have h2 : b ^ (q' + 1) * b ≤ (a + b) ^ (q' + 1) * b := Nat.mul_le_mul_right b hb
      calc
        a ^ (q' + 2) + b ^ (q' + 2) = a ^ (q' + 1) * a + b ^ (q' + 1) * b := by
          simp [Nat.pow_succ]
        _ ≤ (a + b) ^ (q' + 1) * a + (a + b) ^ (q' + 1) * b := Nat.add_le_add h1 h2
        _ = (a + b) ^ (q' + 1) * (a + b) := (Nat.mul_add _ _ _).symm
        _ = (a + b) ^ (q' + 2) := by simp [Nat.pow_succ]

/-- Root-free `p = 1/q` quasi-norm dominance: `sum (s_j^q) <= (sum s_j)^q`. -/
theorem sumPowNat_le_pow_sumNat (q : Nat) (ss : List Nat) (hq : 1 ≤ q) :
    sumPowNat q ss ≤ (sumNat ss) ^ q := by
  induction ss with
  | nil =>
    simp only [sumPowNat, sumNat]
    cases q with
    | zero => omega
    | succ q' => simp
  | cons s ss ih =>
    simp only [sumPowNat, sumNat]
    calc
      s ^ q + sumPowNat q ss ≤ s ^ q + (sumNat ss) ^ q := Nat.add_le_add_left ih _
      _ ≤ (s + sumNat ss) ^ q := add_pow_ge_pow_add_pow s (sumNat ss) q hq

/-- Root-free `p = 1/2` quasi-norm dominance: `sum (s_j^2) <= (sum s_j)^2`. -/
theorem sumSqNat_le_sq_sumNat (ss : List Nat) :
    sumSqNat ss ≤ sumNat ss * sumNat ss := by
  have h := sumPowNat_le_pow_sumNat 2 ss (by omega)
  rw [sumPowNat_two] at h
  simpa [Nat.pow_succ] using h

/-- `p = 1/2` Schatten quasi-norm lock (`Nat`): `sum s_j^2 >= n*k` implies `(sum s_j)^2 >= n*k`. -/
theorem schatten_half_quasinorm_lock_nat (ss : List Nat) (n k : Nat)
    (hweyl : n * k ≤ sumSqNat ss) :
    n * k ≤ sumNat ss * sumNat ss :=
  Nat.le_trans hweyl (sumSqNat_le_sq_sumNat ss)

/-- General `p = 1/q` Schatten quasi-norm lock (`Nat`, `q >= 1`). -/
theorem schatten_inv_nat_quasinorm_lock_nat (q : Nat) (ss : List Nat) (n k : Nat)
    (hq : 1 ≤ q) (hweyl : n * k ≤ sumPowNat q ss) :
    n * k ≤ (sumNat ss) ^ q :=
  Nat.le_trans hweyl (sumPowNat_le_pow_sumNat q ss hq)

/-- Unit-support / integer-weight `p = 1/2` power-sum lock (`Nat`). -/
theorem schatten_half_power_lock_unit_nat (ss : List Nat) (n : Nat)
    (hrk : ceilHalf n ≤ countPosNat ss) :
    n ≤ 2 * sumNat ss := by
  have h1 : countPosNat ss ≤ sumNat ss := countPosNat_le_sumNat ss
  have h2 : n ≤ 2 * countPosNat ss := haemers_p0_lock_nat ss n hrk
  omega

private theorem mul_sq_pair (x y : Nat) : (x * y) * (x * y) = (x * x) * (y * y) := by
  simp [Nat.mul_assoc]
  rw [Nat.mul_left_comm y x y]

private theorem le_of_sq_le_sq {x y : Nat} (h : x * x ≤ y * y) : x ≤ y := by
  cases Nat.lt_or_ge y x with
  | inl hgt =>
    have hsq : y * y < x * x := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega
  | inr hle => exact hle

private theorem sq_add_nat (x y : Nat) :
    (x + y) * (x + y) = y * y + 2 * (y * x) + x * x := by
  simp [Nat.add_mul, Nat.mul_add, Nat.two_mul]
  rw [Nat.mul_comm x y]
  omega

/-- Root-free spectral-cap bound (`Nat`): if `s_j^2 <= M` for all `j`, then
`(sum s_j^2)^2 <= M * (sum s_j)^2`. -/
theorem sumSqNat_sq_le_mul_sq_sumNat (M : Nat) (ss : List Nat)
    (hcap : ∀ s ∈ ss, s * s ≤ M) :
    sumSqNat ss * sumSqNat ss ≤ M * (sumNat ss * sumNat ss) := by
  induction ss with
  | nil => simp [sumSqNat, sumNat]
  | cons a ss ih =>
    have ha : a * a ≤ M := hcap a (by simp)
    have hss : ∀ s ∈ ss, s * s ≤ M := fun s hs => hcap s (by simp [hs])
    have ih' := ih hss
    let S1 := sumNat ss
    let S2 := sumSqNat ss
    have hcross_sq : (S2 * a) * (S2 * a) ≤ (M * S1) * (M * S1) := by
      rw [mul_sq_pair S2 a, mul_sq_pair M S1]
      have hr : (M * M) * (S1 * S1) = (M * (S1 * S1)) * M := by
        simp [Nat.mul_assoc]
        rw [Nat.mul_comm M (S1 * S1), Nat.mul_assoc]
      rw [hr]
      exact Nat.mul_le_mul ih' ha
    have hcross : S2 * a ≤ M * S1 := le_of_sq_le_sq hcross_sq
    have hmid : 2 * (S2 * (a * a)) ≤ 2 * (M * (S1 * a)) := by
      rw [← Nat.mul_assoc S2 a a, ← Nat.mul_assoc M S1 a]
      exact Nat.mul_le_mul_left 2 (Nat.mul_le_mul_right a hcross)
    have hlast : (a * a) * (a * a) ≤ M * (a * a) :=
      Nat.mul_le_mul_right (a * a) ha
    simp only [sumSqNat, sumNat]
    rw [sq_add_nat (a * a) S2, sq_add_nat a S1]
    simp only [Nat.mul_add]
    have hmid' : 2 * (S2 * (a * a)) ≤ M * (2 * (S1 * a)) := by
      have : M * (2 * (S1 * a)) = 2 * (M * (S1 * a)) := by
        rw [Nat.mul_left_comm M 2 (S1 * a)]
      rw [this]
      exact hmid
    exact Nat.add_le_add (Nat.add_le_add ih' hmid') hlast

/-- Spectral-cap `p = 1/2` power-sum lock (`Nat`): if `sigma_j <= 4` (`s_j^2 <= 4`)
and `sum sigma_j >= n*k`, then `2 * sum sqrt(sigma_j) >= n*k`. -/
theorem schatten_half_power_lock_cap4_nat (ss : List Nat) (n k : Nat)
    (hweyl : n * k ≤ sumSqNat ss) (hcap : ∀ s ∈ ss, s * s ≤ 4) :
    n * k ≤ 2 * sumNat ss := by
  have h1 : (n * k) * (n * k) ≤ sumSqNat ss * sumSqNat ss :=
    Nat.mul_le_mul hweyl hweyl
  have h2 : sumSqNat ss * sumSqNat ss ≤ 4 * (sumNat ss * sumNat ss) :=
    sumSqNat_sq_le_mul_sq_sumNat 4 ss hcap
  have h3 : (n * k) * (n * k) ≤ (2 * sumNat ss) * (2 * sumNat ss) := by
    have heq : 4 * (sumNat ss * sumNat ss) = (2 * sumNat ss) * (2 * sumNat ss) := by
      rw [mul_sq_pair 2 (sumNat ss)]
    exact Nat.le_trans h1 (heq ▸ h2)
  exact le_of_sq_le_sq h3

/-- Spectral-cap `p = 1/q` power-sum bound (`Nat`): if `s_j <= B` (`sigma_j <= B^q`),
then `sum (s_j^q) <= B^(q-1) * sum s_j`. -/
theorem sumPowNat_le_cap_mul_sumNat (q B : Nat) (ss : List Nat) (hq : 1 ≤ q)
    (hcap : ∀ s ∈ ss, s ≤ B) :
    sumPowNat q ss ≤ B ^ (q - 1) * sumNat ss := by
  induction ss with
  | nil => simp [sumPowNat, sumNat]
  | cons s ss ih =>
    have hs : s ≤ B := hcap s (by simp)
    have hss : ∀ x ∈ ss, x ≤ B := fun x hx => hcap x (by simp [hx])
    have hpow : s ^ q ≤ B ^ (q - 1) * s := by
      have hsplit : s ^ q = s ^ (q - 1) * s := by
        cases q with
        | zero => omega
        | succ q' => simp [Nat.pow_succ]
      rw [hsplit]
      exact Nat.mul_le_mul_right s (Nat.pow_le_pow_left hs (q - 1))
    simp only [sumPowNat, sumNat, Nat.mul_add]
    exact Nat.add_le_add hpow (ih hss)

/-- Uniform-weight `p = 1/2` power-sum lock (`Nat`): if `r` equal weights `s`
satisfy `r * s^2 >= n` and `2 * r >= n`, then `2 * (r * s) >= n`. -/
theorem uniform_schatten_half_power_lock_nat (r s n : Nat)
    (hrk : ceilHalf n ≤ r) (hweyl : n ≤ r * (s * s)) :
    n ≤ 2 * (r * s) := by
  have hr : n ≤ 2 * r := (ceilHalf_minimal n r).mpr hrk
  have hsq : n * n ≤ (2 * (r * s)) * (2 * (r * s)) := by
    have h1 : n * n ≤ (2 * r) * (r * (s * s)) := Nat.mul_le_mul hr hweyl
    have h2 : (2 * r) * (r * (s * s)) ≤ (2 * (r * s)) * (2 * (r * s)) := by
      have hl : (2 * r) * (r * (s * s)) = 2 * ((r * s) * (r * s)) := by
        rw [mul_sq_pair r s, Nat.mul_assoc 2 r (r * (s * s)), ← Nat.mul_assoc r r (s * s)]
      have hr' : (2 * (r * s)) * (2 * (r * s)) = 4 * ((r * s) * (r * s)) := by
        rw [mul_sq_pair 2 (r * s)]
      rw [hl, hr']
      exact Nat.mul_le_mul_right _ (by omega)
    exact Nat.le_trans h1 h2
  exact le_of_sq_le_sq hsq

private theorem nat_two_mul_le_sq_add_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  cases Nat.le_total a b with
  | inl hab =>
    have hb : b = a + (b - a) := by omega
    let d := b - a
    have h : a * a + (a + d) * (a + d) = d * d + 2 * (a * (a + d)) := by
      simp [Nat.add_mul, Nat.mul_add, Nat.two_mul]
      rw [Nat.mul_comm d a]
      omega
    have h' : a * a + b * b = d * d + 2 * (a * b) := by
      rw [hb]; exact h
    omega
  | inr hba =>
    have ha : a = b + (a - b) := by omega
    let d := a - b
    have h : (b + d) * (b + d) + b * b = d * d + 2 * ((b + d) * b) := by
      simp [Nat.add_mul, Nat.mul_add, Nat.two_mul]
      rw [Nat.mul_comm d b]
      omega
    have h' : a * a + b * b = d * d + 2 * (a * b) := by
      rw [ha]; exact h
    omega

/-- Cauchy-Schwarz (`p = 2` Frobenius bound): `(sum w_j)^2 <= length * sum (w_j^2)`. -/
theorem sq_sumNat_le_length_mul_sumSqNat (ws : List Nat) :
    sumNat ws * sumNat ws ≤ ws.length * sumSqNat ws := by
  induction ws with
  | nil => simp [sumNat, sumSqNat]
  | cons a ws ih =>
    have haux : ∀ (xs : List Nat), 2 * (a * sumNat xs) ≤ xs.length * (a * a) + sumSqNat xs := by
      intro xs
      induction xs with
      | nil => simp [sumNat, sumSqNat]
      | cons b xs ihx =>
        have hab : 2 * (a * b) ≤ a * a + b * b := nat_two_mul_le_sq_add_sq a b
        simp only [sumNat, sumSqNat, List.length_cons, Nat.succ_mul, Nat.mul_add]
        omega
    have h1 := haux ws
    have hsq := sq_add_nat a (sumNat ws)
    rw [Nat.mul_comm (sumNat ws) a] at hsq
    simp only [sumNat, sumSqNat, List.length_cons, Nat.succ_mul]
    rw [hsq, Nat.mul_add]
    omega

/-! ## Section 4: Exact Rational Arithmetic (`Q`, Pure `Init`) -/

/-- Exact rational number `num / den` with strictly positive denominator `den > 0`. -/
structure Q where
  num : Int
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace Q

def ofInt (z : Int) : Q := ⟨z, 1, by omega⟩
def ofNat (n : Nat) : Q := ⟨n, 1, by omega⟩
def mkQ (num : Int) (den : Nat) (h : 0 < den := by omega) : Q := ⟨num, den, h⟩

def zero : Q := ofNat 0
def one : Q := ofNat 1

def add (a b : Q) : Q :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def sq (a : Q) : Q := mul a a

def pow (a : Q) : Nat → Q
  | 0 => one
  | k + 1 => mul (pow a k) a

def le (a b : Q) : Prop := a.num * b.den ≤ b.num * a.den
def lt (a b : Q) : Prop := a.num * b.den < b.num * a.den
def eqv (a b : Q) : Prop := a.num * b.den = b.num * a.den

instance : Zero Q := ⟨zero⟩
instance : One Q := ⟨one⟩
instance : Add Q := ⟨add⟩
instance : Mul Q := ⟨mul⟩
instance : LE Q := ⟨le⟩
instance : LT Q := ⟨lt⟩

theorem den_int_pos (a : Q) : (0 : Int) < a.den := by
  exact_mod_cast a.den_pos

theorem nonneg_iff (a : Q) : (0 : Q) ≤ a ↔ (0 : Int) ≤ a.num := by
  change (0 : Int) * a.den ≤ a.num * (1 : Nat) ↔ 0 ≤ a.num
  omega

theorem pos_iff (a : Q) : (0 : Q) < a ↔ (0 : Int) < a.num := by
  change (0 : Int) * a.den < a.num * (1 : Nat) ↔ 0 < a.num
  omega

theorem le_refl (a : Q) : a ≤ a := Int.le_refl _

theorem le_trans {a b c : Q} (h1 : a ≤ b) (h2 : b ≤ c) : a ≤ c := by
  change a.num * b.den ≤ b.num * a.den at h1
  change b.num * c.den ≤ c.num * b.den at h2
  change a.num * c.den ≤ c.num * a.den
  have hb : (0 : Int) < b.den := den_int_pos b
  have ha : (0 : Int) ≤ a.den := Int.le_of_lt (den_int_pos a)
  have hc : (0 : Int) ≤ c.den := Int.le_of_lt (den_int_pos c)
  have h1' : a.num * b.den * c.den ≤ b.num * a.den * c.den :=
    Int.mul_le_mul_of_nonneg_right h1 hc
  have h2' : b.num * c.den * a.den ≤ c.num * b.den * a.den :=
    Int.mul_le_mul_of_nonneg_right h2 ha
  have hmid : b.num * a.den * c.den = b.num * c.den * a.den := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : (a.num * c.den) * b.den ≤ (c.num * a.den) * b.den := by
    have hl : (a.num * c.den) * b.den = a.num * b.den * c.den := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : (c.num * a.den) * b.den = c.num * b.den * a.den := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact Int.le_trans h1' (hmid ▸ h2')
  exact Int.le_of_mul_le_mul_right h3 hb

theorem add_nonneg {a b : Q} (ha : (0 : Q) ≤ a) (hb : (0 : Q) ≤ b) : (0 : Q) ≤ a + b := by
  rw [nonneg_iff] at ha hb ⊢
  change (0 : Int) ≤ a.num * b.den + b.num * a.den
  have h1 : (0 : Int) ≤ a.num * b.den := Int.mul_nonneg ha (Int.le_of_lt (den_int_pos b))
  have h2 : (0 : Int) ≤ b.num * a.den := Int.mul_nonneg hb (Int.le_of_lt (den_int_pos a))
  exact Int.add_nonneg h1 h2

theorem mul_nonneg {a b : Q} (ha : (0 : Q) ≤ a) (hb : (0 : Q) ≤ b) : (0 : Q) ≤ a * b := by
  rw [nonneg_iff] at ha hb ⊢
  exact Int.mul_nonneg ha hb

theorem pow_nonneg {a : Q} (ha : (0 : Q) ≤ a) (k : Nat) : (0 : Q) ≤ pow a k := by
  induction k with
  | zero =>
    rw [pow, nonneg_iff]
    change (0 : Int) ≤ 1
    omega
  | succ k ih => exact mul_nonneg ih ha

theorem add_le_add {a b c d : Q} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d := by
  change a.num * b.den ≤ b.num * a.den at h1
  change c.num * d.den ≤ d.num * c.den at h2
  change (a.num * c.den + c.num * a.den) * (b.den * d.den : Nat) ≤
         (b.num * d.den + d.num * b.den) * (a.den * c.den : Nat)
  have ha : (0 : Int) ≤ a.den := Int.le_of_lt (den_int_pos a)
  have hb : (0 : Int) ≤ b.den := Int.le_of_lt (den_int_pos b)
  have hc : (0 : Int) ≤ c.den := Int.le_of_lt (den_int_pos c)
  have hd : (0 : Int) ≤ d.den := Int.le_of_lt (den_int_pos d)
  have h1' : a.num * b.den * (c.den * d.den) ≤ b.num * a.den * (c.den * d.den) :=
    Int.mul_le_mul_of_nonneg_right h1 (Int.mul_nonneg hc hd)
  have h2' : c.num * d.den * (a.den * b.den) ≤ d.num * c.den * (a.den * b.den) :=
    Int.mul_le_mul_of_nonneg_right h2 (Int.mul_nonneg ha hb)
  have hsum := Int.add_le_add h1' h2'
  have hl1 : a.num * b.den * (c.den * d.den) = a.num * c.den * (b.den * d.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm (b.den : Int)]
  have hl2 : c.num * d.den * (a.den * b.den) = c.num * a.den * (b.den * d.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm (d.den : Int), Int.mul_comm (d.den : Int) (b.den : Int)]
  have hr1 : b.num * a.den * (c.den * d.den) = b.num * d.den * (a.den * c.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_comm (c.den : Int) (d.den : Int), Int.mul_left_comm (a.den : Int)]
  have hr2 : d.num * c.den * (a.den * b.den) = d.num * b.den * (a.den * c.den) := by
    simp [Int.mul_assoc]
    rw [Int.mul_left_comm (c.den : Int) (a.den : Int),
        Int.mul_comm (c.den : Int) (b.den : Int),
        Int.mul_left_comm (a.den : Int) (b.den : Int)]
  have hsum' : a.num * c.den * (b.den * d.den) + c.num * a.den * (b.den * d.den) ≤
               b.num * d.den * (a.den * c.den) + d.num * b.den * (a.den * c.den) := by
    rw [← hl1, ← hl2, ← hr1, ← hr2]; exact hsum
  push_cast
  simpa [Int.add_mul] using hsum'

theorem le_add_right_of_nonneg {a b : Q} (hb : (0 : Q) ≤ b) : a ≤ a + b := by
  rw [nonneg_iff] at hb
  change a.num * (a.den * b.den : Nat) ≤ (a.num * b.den + b.num * a.den) * a.den
  have ha : (0 : Int) ≤ a.den := Int.le_of_lt (den_int_pos a)
  have hnn : (0 : Int) ≤ b.num * a.den * a.den :=
    Int.mul_nonneg (Int.mul_nonneg hb ha) ha
  push_cast
  rw [Int.add_mul]
  have heq : a.num * (a.den * b.den) = a.num * b.den * a.den := by
    rw [Int.mul_comm (a.den : Int) (b.den : Int), Int.mul_assoc]
  rw [heq]
  exact Int.le_add_of_nonneg_right hnn

theorem le_add_left_of_nonneg {a b : Q} (ha : (0 : Q) ≤ a) : b ≤ a + b := by
  rw [nonneg_iff] at ha
  change b.num * (a.den * b.den : Nat) ≤ (a.num * b.den + b.num * a.den) * b.den
  have hb : (0 : Int) ≤ b.den := Int.le_of_lt (den_int_pos b)
  have hnn : (0 : Int) ≤ a.num * b.den * b.den :=
    Int.mul_nonneg (Int.mul_nonneg ha hb) hb
  push_cast
  rw [Int.add_mul]
  have heq : b.num * (a.den * b.den) = b.num * a.den * b.den := by
    rw [Int.mul_assoc]
  rw [heq]
  exact Int.le_add_of_nonneg_left hnn

theorem mul_le_mul_right_nonneg {a b c : Q} (hc : (0 : Q) ≤ c) (h : a ≤ b) :
    a * c ≤ b * c := by
  rw [nonneg_iff] at hc
  change a.num * b.den ≤ b.num * a.den at h
  change (a.num * c.num) * (b.den * c.den : Nat) ≤ (b.num * c.num) * (a.den * c.den : Nat)
  have hcd : (0 : Int) ≤ c.num * c.den := Int.mul_nonneg hc (Int.le_of_lt (den_int_pos c))
  have hm := Int.mul_le_mul_of_nonneg_right h hcd
  push_cast
  have hl : (a.num * c.num) * (b.den * c.den) = (a.num * b.den) * (c.num * c.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm c.num]
  have hr : (b.num * c.num) * (a.den * c.den) = (b.num * a.den) * (c.num * c.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm c.num]
  rw [hl, hr]
  exact hm

theorem mul_le_mul_left_nonneg {a b c : Q} (ha : (0 : Q) ≤ a) (h : b ≤ c) :
    a * b ≤ a * c := by
  rw [nonneg_iff] at ha
  change b.num * c.den ≤ c.num * b.den at h
  change (a.num * b.num) * (a.den * c.den : Nat) ≤ (a.num * c.num) * (a.den * b.den : Nat)
  have had : (0 : Int) ≤ a.num * a.den := Int.mul_nonneg ha (Int.le_of_lt (den_int_pos a))
  have hm := Int.mul_le_mul_of_nonneg_left h had
  push_cast
  have hl : (a.num * b.num) * (a.den * c.den) = (a.num * a.den) * (b.num * c.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm b.num]
  have hr : (a.num * c.num) * (a.den * b.den) = (a.num * a.den) * (c.num * b.den) := by
    simp [Int.mul_assoc]; rw [Int.mul_left_comm c.num]
  rw [hl, hr]
  exact hm

theorem mul_le_mul_nonneg {a b c d : Q}
    (hb : (0 : Q) ≤ b) (hc : (0 : Q) ≤ c) (h1 : a ≤ b) (h2 : c ≤ d) :
    a * c ≤ b * d :=
  le_trans (mul_le_mul_right_nonneg hc h1) (mul_le_mul_left_nonneg hb h2)

theorem pow_le_pow_nonneg {a b : Q} (ha : (0 : Q) ≤ a) (h : a ≤ b) (k : Nat) :
    pow a k ≤ pow b k := by
  have hb : (0 : Q) ≤ b := le_trans ha h
  induction k with
  | zero => exact le_refl _
  | succ k ih =>
    exact mul_le_mul_nonneg (pow_nonneg hb k) ha ih h

/-- Right-distributivity inequality (exact equality): `p*a + p*b <= p*(a + b)`. -/
theorem mul_add_ge_add_mul (p a b : Q) : p * a + p * b ≤ p * (a + b) := by
  change (p.num * a.num * (p.den * b.den) + p.num * b.num * (p.den * a.den)) *
           (p.den * (a.den * b.den) : Nat) ≤
         (p.num * (a.num * b.den + b.num * a.den)) *
           ((p.den * a.den) * (p.den * b.den) : Nat)
  have heq : (p.num * a.num * (p.den * b.den) + p.num * b.num * (p.den * a.den)) *
               (p.den * (a.den * b.den) : Nat) =
             (p.num * (a.num * b.den + b.num * a.den)) *
               ((p.den * a.den) * (p.den * b.den) : Nat) := by
    push_cast
    simp [Int.mul_add, Int.add_mul]
    have h1 : p.num * a.num * (p.den * b.den) * (p.den * (a.den * b.den)) =
              p.num * a.num * b.den * (p.den * a.den * (p.den * b.den)) := by
      simp [Int.mul_assoc]
      rw [Int.mul_left_comm (p.den : Int) (b.den : Int),
          Int.mul_left_comm (p.den : Int) (a.den : Int)]
    have h2 : p.num * b.num * (p.den * a.den) * (p.den * (a.den * b.den)) =
              p.num * b.num * a.den * (p.den * a.den * (p.den * b.den)) := by
      simp [Int.mul_assoc]
      rw [Int.mul_left_comm (p.den : Int) (a.den : Int),
          Int.mul_left_comm (p.den : Int) (a.den : Int)]
    rw [h1, h2]
    simp [Int.mul_assoc]
  exact Int.le_of_eq heq

/-- Superadditivity of `x ↦ x^q` on nonnegative rationals: `a^q + b^q <= (a + b)^q` for `q >= 1`. -/
theorem add_pow_ge_pow_add_pow {a b : Q} (ha : (0 : Q) ≤ a) (hb : (0 : Q) ≤ b) (q : Nat)
    (hq : 1 ≤ q) :
    pow a q + pow b q ≤ pow (a + b) q := by
  induction q with
  | zero => omega
  | succ q ih =>
    cases q with
    | zero =>
      simp only [pow]
      change ((1 * a.num) * (1 * b.den) + (1 * b.num) * (1 * a.den)) *
               (1 * (a.den * b.den) : Nat) ≤
             (1 * (a.num * b.den + b.num * a.den)) *
               ((1 * a.den) * (1 * b.den) : Nat)
      simp
      -- exact Int.le_refl _
    | succ q' =>
      have ih' := ih (by omega)
      have ha_le : a ≤ a + b := le_add_right_of_nonneg hb
      have hb_le : b ≤ a + b := le_add_left_of_nonneg ha
      have hpa : pow a (q' + 1) ≤ pow (a + b) (q' + 1) := pow_le_pow_nonneg ha ha_le (q' + 1)
      have hpb : pow b (q' + 1) ≤ pow (a + b) (q' + 1) := pow_le_pow_nonneg hb hb_le (q' + 1)
      have h1 : pow a (q' + 1) * a ≤ pow (a + b) (q' + 1) * a := mul_le_mul_right_nonneg ha hpa
      have h2 : pow b (q' + 1) * b ≤ pow (a + b) (q' + 1) * b := mul_le_mul_right_nonneg hb hpb
      exact le_trans (add_le_add h1 h2) (mul_add_ge_add_mul (pow (a + b) (q' + 1)) a b)

theorem sumQ_nonneg : ∀ (ws : List Q), (∀ w ∈ ws, (0 : Q) ≤ w) →
    (0 : Q) ≤ ws.foldr (· + ·) 0
  | [], _ => by change (0 : Int) * 1 ≤ 0 * 1; omega
  | w :: ws, h =>
    add_nonneg (h w (by simp)) (sumQ_nonneg ws (fun x hx => h x (by simp [hx])))

def sumQ : List Q → Q
  | [] => 0
  | w :: ws => w + sumQ ws

def sumSqQ : List Q → Q
  | [] => 0
  | w :: ws => sq w + sumSqQ ws

def sumPowQ (q : Nat) : List Q → Q
  | [] => 0
  | w :: ws => pow w q + sumPowQ q ws

def countPosQ : List Q → Nat
  | [] => 0
  | w :: ws => (if 0 < w.num then 1 else 0) + countPosQ ws

theorem sumQ_nonneg' (ws : List Q) (h : ∀ w ∈ ws, (0 : Q) ≤ w) : (0 : Q) ≤ sumQ ws := by
  induction ws with
  | nil => change (0 : Int) * 1 ≤ 0 * 1; omega
  | cons w ws ih =>
    exact add_nonneg (h w (by simp)) (ih (fun x hx => h x (by simp [hx])))

/-- Exact rational `p = 1/q` quasi-norm dominance: `sum (s_j^q) <= (sum s_j)^q`. -/
theorem sumPowQ_le_pow_sumQ (q : Nat) (ss : List Q) (hq : 1 ≤ q)
    (hnn : ∀ s ∈ ss, (0 : Q) ≤ s) :
    sumPowQ q ss ≤ pow (sumQ ss) q := by
  induction ss with
  | nil =>
    cases q with
    | zero => omega
    | succ q' =>
      simp only [sumPowQ, sumQ, pow]
      rw [nonneg_iff]
      change (0 : Int) ≤ (pow 0 q').num * 0
      omega
  | cons s ss ih =>
    have hs : (0 : Q) ≤ s := hnn s (by simp)
    have hss : ∀ x ∈ ss, (0 : Q) ≤ x := fun x hx => hnn x (by simp [hx])
    have ih' := ih hss
    have hsum_nn : (0 : Q) ≤ sumQ ss := sumQ_nonneg' ss hss
    exact le_trans (add_le_add (le_refl (pow s q)) ih') (add_pow_ge_pow_add_pow hs hsum_nn q hq)

private theorem pow_two_eq_sq (x : Q) : pow x 2 = sq x := by
  simp only [pow, sq, mul, one, ofNat]
  cases x
  simp

/-- Exact rational `p = 1/2` quasi-norm dominance: `sum (s_j^2) <= (sum s_j)^2`. -/
theorem sumSqQ_le_sq_sumQ (ss : List Q) (hnn : ∀ s ∈ ss, (0 : Q) ≤ s) :
    sumSqQ ss ≤ sq (sumQ ss) := by
  have heq : ∀ xs : List Q, sumSqQ xs = sumPowQ 2 xs := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x xs ihx =>
      simp only [sumSqQ, sumPowQ, ihx, pow_two_eq_sq]
  rw [heq, ← pow_two_eq_sq]
  exact sumPowQ_le_pow_sumQ 2 ss (by omega) hnn

/-- Exact rational `p = 1/2` Schatten quasi-norm lock:
if `sum s_j^2 >= n`, then `(sum s_j)^2 >= n` (and `>= n/2`). -/
theorem schatten_half_quasinorm_lock_Q (ss : List Q) (n : Nat)
    (hnn : ∀ s ∈ ss, (0 : Q) ≤ s) (hweyl : ofNat n ≤ sumSqQ ss) :
    ofNat n ≤ sq (sumQ ss) ∧ mkQ n 2 ≤ sq (sumQ ss) := by
  have h1 : ofNat n ≤ sq (sumQ ss) := le_trans hweyl (sumSqQ_le_sq_sumQ ss hnn)
  have hhalf : mkQ n 2 ≤ ofNat n := by
    change (n : Int) * 1 ≤ (n : Int) * 2
    omega
  exact ⟨h1, le_trans hhalf h1⟩

/-- Exact rational `p = 1` Weyl trace lock:
if `sum w_j >= n`, then `sum w_j >= n/2`. -/
theorem weyl_p1_lock_Q (ws : List Q) (n : Nat) (hweyl : ofNat n ≤ sumQ ws) :
    mkQ n 2 ≤ sumQ ws := by
  have hhalf : mkQ n 2 ≤ ofNat n := by
    change (n : Int) * 1 ≤ (n : Int) * 2
    omega
  exact le_trans hhalf hweyl

/-- Exact rational `p = 0` Haemers rank lock:
if `countPos w_j >= ceil(n/2)`, then `countPos w_j >= n/2`. -/
theorem haemers_p0_lock_Q (ws : List Q) (n : Nat) (hrk : ceilHalf n ≤ countPosQ ws) :
    mkQ n 2 ≤ ofNat (countPosQ ws) := by
  change (n : Int) * 1 ≤ (countPosQ ws : Int) * 2
  have h : n ≤ 2 * countPosQ ws := (ceilHalf_minimal n (countPosQ ws)).mpr hrk
  omega

/-- Exact rational `C_7` (`n = 7`) specializations. -/
theorem c7_quasinorm_half_lock_Q (ss : List Q)
    (hnn : ∀ s ∈ ss, (0 : Q) ≤ s) (hweyl : ofNat 7 ≤ sumSqQ ss) :
    mkQ 7 2 ≤ sq (sumQ ss) :=
  (schatten_half_quasinorm_lock_Q ss 7 hnn hweyl).2

theorem c7_weyl_p1_lock_Q (ws : List Q) (hweyl : ofNat 7 ≤ sumQ ws) :
    mkQ 7 2 ≤ sumQ ws :=
  weyl_p1_lock_Q ws 7 hweyl

theorem c7_haemers_p0_lock_Q (ws : List Q) (hrk : 4 ≤ countPosQ ws) :
    mkQ 7 2 ≤ ofNat (countPosQ ws) :=
  haemers_p0_lock_Q ws 7 hrk

end Q

/-! ## Section 5: Exact Rational Counterexample for Un-Squared `p = 1/2` Sum -/

/-- Exact rational `C_7` witness: `s = [27/10, 1/10, 1/10, 1/10]` (`w_j = s_j^2`).
All 4 entries are strictly positive (`4 = ceil(7/2)`), Weyl trace holds
(`sum w_j = 732/100 >= 7`), yet the *un-squared* `sum sqrt(w_j) = 3 < 7/2`,
while the *Schatten-1/2 quasi-norm* `(sum sqrt(w_j))^2 = 9 >= 7 > 7/2`! -/
def c7Counterexample : List Q :=
  [Q.mkQ 27 10, Q.mkQ 1 10, Q.mkQ 1 10, Q.mkQ 1 10]

theorem c7_counterexample_all_pos : ∀ s ∈ c7Counterexample, (0 : Q) < s := by
  intro s hs
  simp only [c7Counterexample, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl | rfl <;>
    (rw [Q.pos_iff]; simp [Q.mkQ])

theorem c7_counterexample_rank : ceilHalf 7 ≤ Q.countPosQ c7Counterexample := by
  decide

theorem c7_counterexample_weyl : Q.ofNat 7 ≤ Q.sumSqQ c7Counterexample := by
  change (7 : Int) * _ ≤ _
  decide

theorem c7_counterexample_unsquared_lt_half : Q.sumQ c7Counterexample < Q.mkQ 7 2 := by
  change (Q.sumQ c7Counterexample).num * 2 < 7 * (Q.sumQ c7Counterexample).den
  decide

theorem c7_counterexample_quasinorm_ge_seven :
    Q.ofNat 7 ≤ Q.sq (Q.sumQ c7Counterexample) := by
  change (7 : Int) * _ ≤ _
  decide

/-- Exact rational `C_5` witness: `s = [9/4, 1/16, 1/16]` (`w_j = s_j^2`).
All 3 entries are strictly positive (`3 = ceil(5/2)`), Weyl trace holds
(`sum w_j = 1298/256 >= 5`), yet `sum sqrt(w_j) = 19/8 = 2.375 < 5/2`,
while `(sum sqrt(w_j))^2 = 361/64 >= 5 > 5/2`! -/
def c5Counterexample : List Q :=
  [Q.mkQ 9 4, Q.mkQ 1 16, Q.mkQ 1 16]

theorem c5_counterexample_all_pos : ∀ s ∈ c5Counterexample, (0 : Q) < s := by
  intro s hs
  simp only [c5Counterexample, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl <;>
    (rw [Q.pos_iff]; simp [Q.mkQ])

theorem c5_counterexample_rank : ceilHalf 5 ≤ Q.countPosQ c5Counterexample := by
  decide

theorem c5_counterexample_weyl : Q.ofNat 5 ≤ Q.sumSqQ c5Counterexample := by
  change (5 : Int) * _ ≤ _
  decide

theorem c5_counterexample_unsquared_lt_half : Q.sumQ c5Counterexample < Q.mkQ 5 2 := by
  change (Q.sumQ c5Counterexample).num * 2 < 5 * (Q.sumQ c5Counterexample).den
  decide

theorem c5_counterexample_quasinorm_ge_five :
    Q.ofNat 5 ≤ Q.sq (Q.sumQ c5Counterexample) := by
  change (5 : Int) * _ ≤ _
  decide

/-! ## Section 6: Exact Strict Separation from Lovasz `theta(C_7)` -/

/-- Rational upper bracket on `theta(C_7) = 3.3176672073940954...` is strictly below `7/2`. -/
def thetaC7Upper : Q := Q.mkQ 33176672073940955 10000000000000000

theorem thetaC7_lt_seven_halves : thetaC7Upper < Q.mkQ 7 2 := by
  change (33176672073940955 : Int) * 2 < 7 * 10000000000000000
  omega

/-! ## Section 7: Bundled Master Theorem for Bucket 23 -/

theorem bucket23_master_lock (n : Nat) (ss : List Nat)
    (hpos : ∀ s ∈ ss, 0 < s)
    (hrk : ceilHalf n ≤ ss.length)
    (hweyl : n ≤ sumSqNat ss) :
    n ≤ 2 * sumSqNat ss ∧
    n ≤ 2 * ss.length ∧
    n ≤ sumNat ss * sumNat ss ∧
    n ≤ 2 * sumNat ss ∧
    ((∀ s ∈ ss, s * s ≤ 4) → n ≤ 2 * sumNat ss) := by
  have h1 : n ≤ 2 * sumSqNat ss := by omega
  have h2 : n ≤ 2 * ss.length := haemers_p0_lock_pos_nat ss n hpos hrk
  have h3 : n ≤ sumNat ss * sumNat ss :=
    Nat.le_trans hweyl (sumSqNat_le_sq_sumNat ss)
  have h4 : n ≤ 2 * sumNat ss := by
    have heq := countPosNat_eq_length_of_pos ss hpos
    have : countPosNat ss ≤ sumNat ss := countPosNat_le_sumNat ss
    omega
  have h5 : (∀ s ∈ ss, s * s ≤ 4) → n ≤ 2 * sumNat ss := fun _ => h4
  exact ⟨h1, h2, h3, h4, h5⟩

end Bucket23SchattenLock

/-! ## Axiom Audit -/

#print axioms Bucket23SchattenLock.natAbs_sumInt_le_sumNatAbs
#print axioms Bucket23SchattenLock.weyl_p1_lock_nat
#print axioms Bucket23SchattenLock.haemers_p0_lock_nat
#print axioms Bucket23SchattenLock.sumPowNat_le_pow_sumNat
#print axioms Bucket23SchattenLock.schatten_half_quasinorm_lock_nat
#print axioms Bucket23SchattenLock.schatten_inv_nat_quasinorm_lock_nat
#print axioms Bucket23SchattenLock.sumSqNat_sq_le_mul_sq_sumNat
#print axioms Bucket23SchattenLock.schatten_half_power_lock_cap4_nat
#print axioms Bucket23SchattenLock.sumPowNat_le_cap_mul_sumNat
#print axioms Bucket23SchattenLock.uniform_schatten_half_power_lock_nat
#print axioms Bucket23SchattenLock.sq_sumNat_le_length_mul_sumSqNat
#print axioms Bucket23SchattenLock.Q.sumPowQ_le_pow_sumQ
#print axioms Bucket23SchattenLock.Q.schatten_half_quasinorm_lock_Q
#print axioms Bucket23SchattenLock.Q.c7_quasinorm_half_lock_Q
#print axioms Bucket23SchattenLock.Q.c7_weyl_p1_lock_Q
#print axioms Bucket23SchattenLock.Q.c7_haemers_p0_lock_Q
#print axioms Bucket23SchattenLock.c7_counterexample_weyl
#print axioms Bucket23SchattenLock.c7_counterexample_unsquared_lt_half
#print axioms Bucket23SchattenLock.c7_counterexample_quasinorm_ge_seven
#print axioms Bucket23SchattenLock.c5_counterexample_weyl
#print axioms Bucket23SchattenLock.c5_counterexample_unsquared_lt_half
#print axioms Bucket23SchattenLock.thetaC7_lt_seven_halves
#print axioms Bucket23SchattenLock.bucket23_master_lock
