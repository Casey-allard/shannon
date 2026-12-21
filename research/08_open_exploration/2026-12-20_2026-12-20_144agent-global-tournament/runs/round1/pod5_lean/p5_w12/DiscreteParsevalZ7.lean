/-!
# DiscreteParsevalZ7: Exact Character Orthogonality, Parseval, and B_0-Avoidance on Z_7^d

Standalone pure Lean 4.32.2 module (zero external imports, `Init` only, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms).

## Mathematical Contents

1. **Cyclotomic Ring `Z7Ring ≅ Z[ζ_7] = Z[z] / (1 + z + z² + z³ + z⁴ + z⁵ + z⁶)`**
   - Represented in the exact `Z`-basis `{1, ζ, ζ², ζ³, ζ⁴, ζ⁵}`.
   - Full commutative ring axioms with involution `conj : ζ^k ↦ ζ^{-k}`.
   - `embed : Int → Z7Ring` ring homomorphism and `absSq z := z * conj z`.
   - Exact `Z`-linear independence of `{1, ζ, ζ², ζ³, ζ⁴, ζ⁵}` is definitional.

2. **Exact Character Homomorphism & Orthogonality on `Z_7 = Fin 7`**
   - `w : Fin 7 → Z7Ring`, `w k = ζ^k`.
   - `w_zero`, `w_add`, `w_neg`, `w_sub`, `w_mul_conj`, `w_mul_nat`.
   - `char_orthog_1d : ∀ k : Fin 7, sum7 (fun x => w (k * x)) = if k = 0 then embed 7 else 0`.
   - `char_orthog_pair_1d` and `dual_orthog_1d`.

3. **1D DFT, Inversion, Plancherel, Parseval, Convolution, and Balance Equivalence**
   - `dft7_inv`, `plancherel_1d`, `parseval_1d`, `parseval_1d_int`, `dft7_conv`.
   - `dft7Int_eq_zero_iff_balanced`: for `m : Fin 7 → Int` and `k ≠ 0`,
     `dft7Int m k = 0 ↔ ∀ r s : Fin 7, m r = m s`.
   - `galois_closure_1d`: for `m : Fin 7 → Int` and `k, l ≠ 0`,
     `dft7Int m k = 0 → dft7Int m l = 0` (Galois transitivity on `Z_7^*`).

4. **General d-Dimensional `Z_7^d` Theory (`Vec d := Fin d → Fin 7`)**
   - `sumVec d` defined recursively on `d` (no `Fintype` / Mathlib needed).
   - `char_orthog_nd`, `dual_orthog_nd`, `dftVec_inv`, `plancherel_nd`,
     `parseval_nd`, `parseval_nd_int`.
   - `wiener_khinchin_nd` and `wiener_khinchin_nd_int`.
   - `dftVecInt_eq_dft7_marginal` and exact hyperplane/coset balance equivalence:
     `dftVecInt_zero_iff_balanced : ∀ d f χ, dftVecInt d f χ = 0 ↔ ∀ r s, marginal d f χ r = marginal d f χ s`.
   - `seven_mul_marginal_eq_total_of_dft_zero` and `seven_dvd_total_of_dft_zero`.
   - `galois_closure_dftVecInt_zero`: vanishing of `f̂(χ)` forces vanishing of `f̂(k • χ)`
     for all `k ≠ 0` in `Z_7` (for integer-valued, hence also rational-valued, functions).

5. **Exact `B_0`-Avoidance Identities on `Z_7^d`**
   - `B_0^d := {χ : Fin d → Fin 7 | ∀ i, χ i ≠ 3 ∧ χ i ≠ 4} = {0, ±1, ±2}^d`.
   - `avoidsB0_iff_all_B0_marginals_balanced`.
   - `avoidsB0_coord_slice_balanced` and `seven_mul_coordSlice_eq_total`.
   - `avoidsB0_implies_galois_closure_zero`.
   - `avoidsB0_d1_const`: every `Z`-valued `B_0`-avoiding function on `Z_7^1` is constant.
   - `avoidsB0_d2_const`: every `Z`-valued `B_0`-avoiding function on `Z_7^2` is constant
     (all 48 of 48 nonzero modes are killed by `Z_7^* · B_0^2`, e.g. `2·(1,3)=(2,6)∈B_0^2`).
   - `d3_galois_survives_iff_eight_lines`: on `Z_7^3`, exactly 8 projective lines
     (signed permutations of `(1,2,3)`, 48 of 342 nonzero modes) survive `Z_7^* · B_0^3`.
   - `parseval_avoidsB0` and `parseval_avoidsB0_ind`: exact DC + `A_0^d` Parseval split.
   - `times3_bijects_cbar7_nbr_to_B0` and `b0_avoiding_diff_is_cbar7_nonadj`:
     the exact `×3 (mod 7)` (inverse `×5`) identification between `B_0`-avoiding dual
     subspaces and independent sets of `C̄_7^{⊠ d}`.

6. **Kernel-Checked Finite Witnesses (by `decide` / `rfl`, zero `native_decide`)**
   - Exact mode counts at `d = 1, 2, 3` (`|B_0^d| = 5, 25, 125`; `|A_0^d| = 2, 24, 218`).
   - Concrete `d = 3` hyperplane indicator `{u : u_0 + 2u_1 + 3u_2 = 0}`
     verified to satisfy `avoidsB0 3`, exact coset marginal `7` on all 124 `B_0^3 \ {0}`
     modes, and exact Parseval `2401 + 14406 = 16807` in `Z[ζ_7]`.
-/

namespace DiscreteParsevalZ7

/-! ## Section 0: Elementary `Fin 7` Ring Lemmas (all pure-kernel `decide`) -/

theorem fin7_cases (a : Fin 7) :
    a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 ∨ a = 5 ∨ a = 6 := by
  decide +revert

theorem fin7_add_comm : ∀ a b : Fin 7, a + b = b + a := by decide
theorem fin7_add_assoc : ∀ a b c : Fin 7, a + b + c = a + (b + c) := by decide
theorem fin7_add_zero : ∀ a : Fin 7, a + 0 = a := by decide
theorem fin7_zero_add : ∀ a : Fin 7, 0 + a = a := by decide
theorem fin7_add_neg : ∀ a : Fin 7, a + (-a) = 0 := by decide
theorem fin7_neg_add : ∀ a : Fin 7, (-a) + a = 0 := by decide
theorem fin7_sub_eq_add_neg : ∀ a b : Fin 7, a - b = a + (-b) := by decide
theorem fin7_neg_add_distrib : ∀ a b : Fin 7, -(a + b) = (-a) + (-b) := by decide
theorem fin7_mul_comm : ∀ a b : Fin 7, a * b = b * a := by decide
theorem fin7_mul_assoc : ∀ a b c : Fin 7, a * b * c = a * (b * c) := by decide
theorem fin7_one_mul : ∀ a : Fin 7, 1 * a = a := by decide
theorem fin7_zero_mul : ∀ a : Fin 7, 0 * a = 0 := by decide
theorem fin7_mul_zero : ∀ a : Fin 7, a * 0 = 0 := by decide
theorem fin7_mul_add : ∀ a b c : Fin 7, a * (b + c) = a * b + a * c := by decide
theorem fin7_add_mul : ∀ a b c : Fin 7, (a + b) * c = a * c + b * c := by decide
theorem fin7_mul_sub : ∀ a b c : Fin 7, a * (b - c) = a * b - a * c := by decide
theorem fin7_sub_add_cancel : ∀ a b : Fin 7, (a - b) + b = a := by decide
theorem fin7_add_sub_cancel : ∀ a b : Fin 7, (a + b) - b = a := by decide
theorem fin7_sub_eq_zero_iff : ∀ a b : Fin 7, a - b = 0 ↔ a = b := by decide
theorem fin7_mul_eq_zero_cancel : ∀ a b : Fin 7, a ≠ 0 → a * b = 0 → b = 0 := by decide
theorem fin7_exists_inv : ∀ a : Fin 7, a ≠ 0 → ∃ b : Fin 7, b ≠ 0 ∧ b * a = 1 := by decide
theorem fin7_ofNat_succ (n : Nat) :
    Fin.ofNat 7 (n + 1) = (1 : Fin 7) + Fin.ofNat 7 n := by
  apply Fin.ext
  change (n + 1) % 7 = (1 + n % 7) % 7
  omega

/-! ## Section 1: The Cyclotomic Ring `Z7Ring ≅ Z[ζ_7]` -/

/-- Elements of `Z[ζ_7] ≅ Z[z]/(1 + z + z² + z³ + z⁴ + z⁵ + z⁶)` in the `Z`-basis
`{1, ζ, ζ², ζ³, ζ⁴, ζ⁵}`. -/
structure Z7Ring where
  c0 : Int
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int
  c5 : Int
deriving DecidableEq, Repr

namespace Z7Ring

@[ext]
theorem ext {x y : Z7Ring}
    (h0 : x.c0 = y.c0) (h1 : x.c1 = y.c1) (h2 : x.c2 = y.c2)
    (h3 : x.c3 = y.c3) (h4 : x.c4 = y.c4) (h5 : x.c5 = y.c5) : x = y := by
  cases x; cases y
  simp_all

def zero : Z7Ring := ⟨0, 0, 0, 0, 0, 0⟩
def one : Z7Ring := ⟨1, 0, 0, 0, 0, 0⟩
def embed (n : Int) : Z7Ring := ⟨n, 0, 0, 0, 0, 0⟩

def add (x y : Z7Ring) : Z7Ring :=
  ⟨x.c0 + y.c0, x.c1 + y.c1, x.c2 + y.c2, x.c3 + y.c3, x.c4 + y.c4, x.c5 + y.c5⟩

def neg (x : Z7Ring) : Z7Ring :=
  ⟨-x.c0, -x.c1, -x.c2, -x.c3, -x.c4, -x.c5⟩

def sub (x y : Z7Ring) : Z7Ring :=
  ⟨x.c0 - y.c0, x.c1 - y.c1, x.c2 - y.c2, x.c3 - y.c3, x.c4 - y.c4, x.c5 - y.c5⟩

def smul (n : Int) (x : Z7Ring) : Z7Ring :=
  ⟨n * x.c0, n * x.c1, n * x.c2, n * x.c3, n * x.c4, n * x.c5⟩

/-- Multiplication modulo `ζ^7 = 1` followed by `ζ^6 = -(1 + ζ + ζ² + ζ³ + ζ⁴ + ζ⁵)`. -/
def mul (x y : Z7Ring) : Z7Ring :=
  let t0 := x.c0 * y.c0
  let t1 := x.c0 * y.c1 + x.c1 * y.c0
  let t2 := x.c0 * y.c2 + x.c1 * y.c1 + x.c2 * y.c0
  let t3 := x.c0 * y.c3 + x.c1 * y.c2 + x.c2 * y.c1 + x.c3 * y.c0
  let t4 := x.c0 * y.c4 + x.c1 * y.c3 + x.c2 * y.c2 + x.c3 * y.c1 + x.c4 * y.c0
  let t5 := x.c0 * y.c5 + x.c1 * y.c4 + x.c2 * y.c3 + x.c3 * y.c2 + x.c4 * y.c1 + x.c5 * y.c0
  let t6 := x.c1 * y.c5 + x.c2 * y.c4 + x.c3 * y.c3 + x.c4 * y.c2 + x.c5 * y.c1
  let t7 := x.c2 * y.c5 + x.c3 * y.c4 + x.c4 * y.c3 + x.c5 * y.c2
  let t8 := x.c3 * y.c5 + x.c4 * y.c4 + x.c5 * y.c3
  let t9 := x.c4 * y.c5 + x.c5 * y.c4
  let t10 := x.c5 * y.c5
  ⟨t0 + t7 - t6,
   t1 + t8 - t6,
   t2 + t9 - t6,
   t3 + t10 - t6,
   t4 - t6,
   t5 - t6⟩

/-- Complex conjugation automorphism `ζ^k ↦ ζ^{-k} = ζ^{7-k}`. -/
def conj (x : Z7Ring) : Z7Ring :=
  ⟨x.c0 - x.c1, -x.c1, x.c5 - x.c1, x.c4 - x.c1, x.c3 - x.c1, x.c2 - x.c1⟩

instance : Zero Z7Ring := ⟨zero⟩
instance : One Z7Ring := ⟨one⟩
instance : Add Z7Ring := ⟨add⟩
instance : Neg Z7Ring := ⟨neg⟩
instance : Sub Z7Ring := ⟨sub⟩
instance : Mul Z7Ring := ⟨mul⟩

/-- Squared modulus `|z|² = z · conj z` in `Z[ζ_7]`. -/
def absSq (x : Z7Ring) : Z7Ring := x * conj x

/-- Standard basis power helper for Galois action `σ_k : ζ^j ↦ ζ^{k*j}` (`k ≠ 0`). -/
def zetaPow : Fin 7 → Z7Ring
  | ⟨0, _⟩ => ⟨1, 0, 0, 0, 0, 0⟩
  | ⟨1, _⟩ => ⟨0, 1, 0, 0, 0, 0⟩
  | ⟨2, _⟩ => ⟨0, 0, 1, 0, 0, 0⟩
  | ⟨3, _⟩ => ⟨0, 0, 0, 1, 0, 0⟩
  | ⟨4, _⟩ => ⟨0, 0, 0, 0, 1, 0⟩
  | ⟨5, _⟩ => ⟨0, 0, 0, 0, 0, 1⟩
  | ⟨6, _⟩ => ⟨-1, -1, -1, -1, -1, -1⟩

/-- Galois automorphism `σ_k : ζ ↦ ζ^k` for `k ∈ Z_7^*` (`k ≠ 0`). -/
def galois (k : Fin 7) (x : Z7Ring) : Z7Ring :=
  smul x.c0 (zetaPow (k * 0)) +
    (smul x.c1 (zetaPow (k * 1)) +
      (smul x.c2 (zetaPow (k * 2)) +
        (smul x.c3 (zetaPow (k * 3)) +
          (smul x.c4 (zetaPow (k * 4)) +
            smul x.c5 (zetaPow (k * 5))))))

theorem zero_def : (0 : Z7Ring) = ⟨0, 0, 0, 0, 0, 0⟩ := rfl
theorem one_def : (1 : Z7Ring) = ⟨1, 0, 0, 0, 0, 0⟩ := rfl
theorem add_def (x y : Z7Ring) :
    x + y = ⟨x.c0 + y.c0, x.c1 + y.c1, x.c2 + y.c2, x.c3 + y.c3, x.c4 + y.c4, x.c5 + y.c5⟩ := rfl
theorem neg_def (x : Z7Ring) :
    -x = ⟨-x.c0, -x.c1, -x.c2, -x.c3, -x.c4, -x.c5⟩ := rfl
theorem sub_def (x y : Z7Ring) :
    x - y = ⟨x.c0 - y.c0, x.c1 - y.c1, x.c2 - y.c2, x.c3 - y.c3, x.c4 - y.c4, x.c5 - y.c5⟩ := rfl
theorem mul_def (x y : Z7Ring) : x * y = mul x y := rfl

@[simp] theorem zero_add (x : Z7Ring) : 0 + x = x := by
  ext <;> simp [add_def, zero_def]
@[simp] theorem add_zero (x : Z7Ring) : x + 0 = x := by
  ext <;> simp [add_def, zero_def]
theorem add_comm (x y : Z7Ring) : x + y = y + x := by
  ext <;> simp [add_def] <;> omega
theorem add_assoc (x y z : Z7Ring) : x + y + z = x + (y + z) := by
  ext <;> simp [add_def] <;> omega
@[simp] theorem neg_add_cancel (x : Z7Ring) : -x + x = 0 := by
  ext <;> simp [add_def, neg_def, zero_def] <;> omega
@[simp] theorem add_neg_cancel (x : Z7Ring) : x + -x = 0 := by
  ext <;> simp [add_def, neg_def, zero_def] <;> omega
theorem sub_eq_add_neg (x y : Z7Ring) : x - y = x + -y := by
  ext <;> simp [sub_def, add_def, neg_def] <;> omega
@[simp] theorem sub_self (x : Z7Ring) : x - x = 0 := by
  ext <;> simp [sub_def, zero_def]
@[simp] theorem neg_zero : -(0 : Z7Ring) = 0 := by
  ext <;> simp [neg_def, zero_def]
theorem neg_add (x y : Z7Ring) : -(x + y) = -x + -y := by
  ext <;> simp [neg_def, add_def] <;> omega
@[simp] theorem neg_neg (x : Z7Ring) : -(-x) = x := by
  ext <;> simp [neg_def]

@[simp] theorem zero_mul (x : Z7Ring) : 0 * x = 0 := by
  ext <;> simp [mul_def, mul, zero_def]
@[simp] theorem mul_zero (x : Z7Ring) : x * 0 = 0 := by
  ext <;> simp [mul_def, mul, zero_def]
@[simp] theorem one_mul (x : Z7Ring) : 1 * x = x := by
  ext <;> simp [mul_def, mul, one_def]
@[simp] theorem mul_one (x : Z7Ring) : x * 1 = x := by
  ext <;> simp [mul_def, mul, one_def]

theorem mul_comm (x y : Z7Ring) : x * y = y * x := by
  ext <;> simp only [mul_def, mul] <;> simp only [Int.mul_comm] <;> omega

theorem add_mul (x y z : Z7Ring) : (x + y) * z = x * z + y * z := by
  ext <;> simp only [mul_def, mul, add_def, Int.add_mul] <;> omega

theorem mul_add (x y z : Z7Ring) : x * (y + z) = x * y + x * z := by
  rw [mul_comm, add_mul, mul_comm x y, mul_comm x z]

theorem neg_mul (x y : Z7Ring) : (-x) * y = -(x * y) := by
  ext <;> simp only [mul_def, mul, neg_def, Int.neg_mul] <;> omega

theorem mul_neg (x y : Z7Ring) : x * (-y) = -(x * y) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem sub_mul (x y z : Z7Ring) : (x - y) * z = x * z - y * z := by
  rw [sub_eq_add_neg, add_mul, neg_mul, ← sub_eq_add_neg]

theorem mul_sub (x y z : Z7Ring) : x * (y - z) = x * y - x * z := by
  rw [sub_eq_add_neg, mul_add, mul_neg, ← sub_eq_add_neg]

theorem smul_zero (n : Int) : smul n 0 = 0 := by
  ext <;> simp [smul, zero_def]
theorem zero_smul (x : Z7Ring) : smul 0 x = 0 := by
  ext <;> simp [smul, zero_def]
theorem one_smul (x : Z7Ring) : smul 1 x = x := by
  ext <;> simp [smul]
theorem smul_add (n : Int) (x y : Z7Ring) : smul n (x + y) = smul n x + smul n y := by
  ext <;> simp only [smul, add_def, Int.mul_add]
theorem add_smul (m n : Int) (x : Z7Ring) : smul (m + n) x = smul m x + smul n x := by
  ext <;> simp only [smul, add_def, Int.add_mul]
theorem smul_mul_left (n : Int) (x y : Z7Ring) : smul n x * y = smul n (x * y) := by
  ext <;> simp only [mul_def, mul, smul, Int.mul_add, Int.mul_sub, Int.mul_assoc]
theorem smul_mul_right (n : Int) (x y : Z7Ring) : x * smul n y = smul n (x * y) := by
  rw [mul_comm, smul_mul_left, mul_comm]

theorem embed_zero : embed 0 = 0 := rfl
theorem embed_one : embed 1 = 1 := rfl
theorem embed_add (m n : Int) : embed (m + n) = embed m + embed n := by
  ext <;> simp [embed, add_def]
theorem embed_neg (n : Int) : embed (-n) = -embed n := by
  ext <;> simp [embed, neg_def]
theorem embed_sub (m n : Int) : embed (m - n) = embed m - embed n := by
  ext <;> simp [embed, sub_def]
theorem embed_mul (m n : Int) : embed (m * n) = embed m * embed n := by
  ext <;> simp [embed, mul_def, mul]
theorem embed_mul_eq_smul (n : Int) (x : Z7Ring) : embed n * x = smul n x := by
  ext <;> simp [embed, mul_def, mul, smul]

/-- Standard `Z`-basis elements `e_0 = 1, e_1 = ζ, ..., e_5 = ζ^5`. -/
def basis : Fin 6 → Z7Ring
  | ⟨0, _⟩ => ⟨1, 0, 0, 0, 0, 0⟩
  | ⟨1, _⟩ => ⟨0, 1, 0, 0, 0, 0⟩
  | ⟨2, _⟩ => ⟨0, 0, 1, 0, 0, 0⟩
  | ⟨3, _⟩ => ⟨0, 0, 0, 1, 0, 0⟩
  | ⟨4, _⟩ => ⟨0, 0, 0, 0, 1, 0⟩
  | ⟨5, _⟩ => ⟨0, 0, 0, 0, 0, 1⟩

theorem decomp (x : Z7Ring) :
    x = smul x.c0 (basis 0) + (smul x.c1 (basis 1) + (smul x.c2 (basis 2) +
        (smul x.c3 (basis 3) + (smul x.c4 (basis 4) + smul x.c5 (basis 5))))) := by
  ext <;> simp [smul, basis, add_def]

/-- Pure-kernel check of associativity on all `6^3 = 216` basis triples. -/
theorem basis_mul_assoc : ∀ i j k : Fin 6,
    (basis i * basis j) * basis k = basis i * (basis j * basis k) := by
  decide

private theorem mul_assoc_basis_left_mid (i j : Fin 6) (z : Z7Ring) :
    (basis i * basis j) * z = basis i * (basis j * z) := by
  conv => lhs; rw [decomp z]
  conv => rhs; rw [decomp z]
  simp only [mul_add, smul_mul_right, basis_mul_assoc]

private theorem mul_assoc_basis_left (i : Fin 6) (y z : Z7Ring) :
    (basis i * y) * z = basis i * (y * z) := by
  conv => lhs; rw [decomp y]
  conv => rhs; rw [decomp y]
  simp only [mul_add, add_mul, smul_mul_right, smul_mul_left, mul_assoc_basis_left_mid]

theorem mul_assoc (x y z : Z7Ring) : (x * y) * z = x * (y * z) := by
  conv => lhs; rw [decomp x]
  conv => rhs; rw [decomp x]
  simp only [add_mul, smul_mul_left, mul_assoc_basis_left]

@[simp] theorem conj_zero : conj 0 = 0 := by
  ext <;> simp [conj, zero_def]
@[simp] theorem conj_one : conj 1 = 1 := by
  ext <;> simp [conj, one_def]
theorem conj_embed (n : Int) : conj (embed n) = embed n := by
  ext <;> simp [conj, embed]
theorem conj_add (x y : Z7Ring) : conj (x + y) = conj x + conj y := by
  ext <;> simp [conj, add_def] <;> omega
theorem conj_neg (x : Z7Ring) : conj (-x) = -conj x := by
  ext <;> simp [conj, neg_def] <;> omega
theorem conj_sub (x y : Z7Ring) : conj (x - y) = conj x - conj y := by
  ext <;> simp [conj, sub_def] <;> omega
theorem conj_smul (n : Int) (x : Z7Ring) : conj (smul n x) = smul n (conj x) := by
  ext <;> simp only [conj, smul, Int.mul_sub, Int.mul_neg]
@[simp] theorem conj_conj (x : Z7Ring) : conj (conj x) = x := by
  ext <;> simp [conj] <;> omega

/-- Pure-kernel check of multiplicativity of conjugation on all `6^2 = 36` basis pairs. -/
theorem basis_conj_mul : ∀ i j : Fin 6,
    conj (basis i * basis j) = conj (basis i) * conj (basis j) := by
  decide

private theorem conj_mul_basis_left (i : Fin 6) (y : Z7Ring) :
    conj (basis i * y) = conj (basis i) * conj y := by
  conv => lhs; rw [decomp y]
  conv => rhs; rw [decomp y]
  simp only [mul_add, smul_mul_right, conj_add, conj_smul, basis_conj_mul]

theorem conj_mul (x y : Z7Ring) : conj (x * y) = conj x * conj y := by
  conv => lhs; rw [decomp x]
  conv => rhs; rw [decomp x]
  simp only [add_mul, smul_mul_left, conj_add, conj_smul, conj_mul_basis_left]

theorem absSq_embed (n : Int) : absSq (embed n) = embed (n * n) := by
  rw [absSq, conj_embed, ← embed_mul]

theorem absSq_conj_fixed (x : Z7Ring) : conj (absSq x) = absSq x := by
  rw [absSq, conj_mul, conj_conj, mul_comm]

theorem absSq_mul (x y : Z7Ring) : absSq (x * y) = absSq x * absSq y := by
  calc absSq (x * y)
      = (x * y) * (conj x * conj y) := by rw [absSq, conj_mul]
    _ = x * (y * (conj x * conj y)) := by rw [mul_assoc]
    _ = x * (conj x * (y * conj y)) := by
          congr 1
          rw [← mul_assoc, mul_comm y (conj x), mul_assoc]
    _ = (x * conj x) * (y * conj y) := by rw [← mul_assoc]

theorem galois_zero_eq_zero (k : Fin 7) : galois k 0 = 0 := by
  ext <;> simp [galois, zero_def, smul, add_def]

theorem galois_eq_zero_iff (k : Fin 7) (hk : k ≠ 0) (x : Z7Ring) :
    galois k x = 0 ↔ x = 0 := by
  constructor
  · intro h
    rcases fin7_cases k with rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · exact absurd rfl hk
    all_goals
      have h0 := congrArg Z7Ring.c0 h
      have h1 := congrArg Z7Ring.c1 h
      have h2 := congrArg Z7Ring.c2 h
      have h3 := congrArg Z7Ring.c3 h
      have h4 := congrArg Z7Ring.c4 h
      have h5 := congrArg Z7Ring.c5 h
      simp [galois, zetaPow, add_def, smul, zero_def] at h0 h1 h2 h3 h4 h5
      ext <;> simp [zero_def] <;> omega
  · intro h
    rw [h, galois_zero_eq_zero]

end Z7Ring

open Z7Ring

/-! ## Section 2: Finite Sums and Characters on `Z_7 = Fin 7` -/

/-- Exact sum over `Z_7` in `Z7Ring`. -/
def sum7 (f : Fin 7 → Z7Ring) : Z7Ring :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6

/-- Exact sum over `Z_7` in `Int`. -/
def sum7Int (f : Fin 7 → Int) : Int :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6

theorem embed_sum7Int (f : Fin 7 → Int) :
    embed (sum7Int f) = sum7 (fun x => embed (f x)) := by
  simp only [sum7Int, sum7, embed_add]

theorem sum7_zero : sum7 (fun _ => (0 : Z7Ring)) = 0 := by
  simp [sum7]

theorem sum7_add (f g : Fin 7 → Z7Ring) :
    sum7 (fun x => f x + g x) = sum7 f + sum7 g := by
  ext <;> simp [sum7, add_def] <;> omega

theorem sum7_mul_left (c : Z7Ring) (f : Fin 7 → Z7Ring) :
    sum7 (fun x => c * f x) = c * sum7 f := by
  simp only [sum7, Z7Ring.mul_add]

theorem sum7_mul_right (f : Fin 7 → Z7Ring) (c : Z7Ring) :
    sum7 (fun x => f x * c) = sum7 f * c := by
  simp only [sum7, Z7Ring.add_mul]

theorem sum7_conj (f : Fin 7 → Z7Ring) :
    conj (sum7 f) = sum7 (fun x => conj (f x)) := by
  simp only [sum7, conj_add]

theorem sum7_comm (F : Fin 7 → Fin 7 → Z7Ring) :
    sum7 (fun x => sum7 (fun y => F x y)) = sum7 (fun y => sum7 (fun x => F x y)) := by
  ext <;> simp [sum7, add_def] <;> omega

theorem sum7_congr {f g : Fin 7 → Z7Ring} (h : ∀ x, f x = g x) :
    sum7 f = sum7 g := by
  simp only [sum7, h]

theorem sum7_eq_single (a : Fin 7) (f : Fin 7 → Z7Ring)
    (h : ∀ x : Fin 7, x ≠ a → f x = 0) :
    sum7 f = f a := by
  rcases fin7_cases a with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · simp [sum7, h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 1 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 6 (by decide)]
  · simp [sum7, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide)]

/-- Primitive 7th-root character `w(k) = ζ_7^k ∈ Z[ζ_7]`. -/
def w (k : Fin 7) : Z7Ring := zetaPow k

theorem w_zero : w 0 = 1 := rfl
theorem w_add : ∀ a b : Fin 7, w (a + b) = w a * w b := by decide
theorem w_neg : ∀ a : Fin 7, w (-a) = conj (w a) := by decide
theorem w_sub (a b : Fin 7) : w (a - b) = w a * conj (w b) := by
  rw [fin7_sub_eq_add_neg, w_add, w_neg]
theorem w_mul_conj : ∀ a : Fin 7, w a * conj (w a) = 1 := by decide
theorem conj_w_mul : ∀ a : Fin 7, conj (w a) * w a = 1 := by decide

/-- For every nonzero `k ∈ Z_7^*`, `σ_k(w(a)) = w(k * a)`. -/
theorem galois_w : ∀ k a : Fin 7, k ≠ 0 → galois k (w a) = w (k * a) := by decide

/-- Power law `w (n • x) = (w x) ^ n` for natural exponents. -/
def zpowNat (x : Z7Ring) : Nat → Z7Ring
  | 0 => 1
  | n + 1 => x * zpowNat x n

theorem w_mul_nat (x : Fin 7) : ∀ n : Nat, w (Fin.ofNat 7 n * x) = zpowNat (w x) n
  | 0 => by
      change w (0 * x) = 1
      rw [fin7_zero_mul, w_zero]
  | n + 1 => by
      rw [fin7_ofNat_succ n, fin7_add_mul, fin7_one_mul, w_add, w_mul_nat x n, zpowNat]

/-- **Cyclotomic sum identity**: `1 + ζ + ζ² + ζ³ + ζ⁴ + ζ⁵ + ζ⁶ = 0`. -/
theorem cyclotomic_sum_zero :
    w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 = 0 := by decide

/-- **Exact 1D character orthogonality on `Z_7`:**
`∑_{x ∈ Z_7} w^{kx} = 7` if `k = 0`, else `0`. -/
theorem char_orthog_1d : ∀ k : Fin 7,
    sum7 (fun x => w (k * x)) = if k = 0 then embed 7 else 0 := by
  decide

theorem sum_w_eq_zero_of_ne_zero {k : Fin 7} (hk : k ≠ 0) :
    sum7 (fun x => w (k * x)) = 0 := by
  rw [char_orthog_1d k, if_neg hk]

theorem sum_w_eq_seven_of_zero :
    sum7 (fun x => w (0 * x)) = embed 7 := by
  rw [char_orthog_1d 0, if_pos rfl]

/-- **Pairwise 1D character orthogonality**:
`∑_{x ∈ Z_7} w^{ax} · conj(w^{bx}) = 7 · δ_{a,b}`. -/
theorem char_orthog_pair_1d : ∀ a b : Fin 7,
    sum7 (fun x => w (a * x) * conj (w (b * x))) = if a = b then embed 7 else 0 := by
  decide

/-- **Dual 1D character orthogonality**:
`∑_{k ∈ Z_7} w^{kx} · conj(w^{ky}) = 7 · δ_{x,y}`. -/
theorem dual_orthog_1d : ∀ x y : Fin 7,
    sum7 (fun k => w (k * x) * conj (w (k * y))) = if x = y then embed 7 else 0 := by
  decide

/-! ## Section 3: 1D Discrete Fourier Transform, Parseval & Balance Equivalence -/

/-- Unnormalized 1D DFT over `Z[ζ_7]`: `f̂(k) = ∑_{x ∈ Z_7} f(x) · w^{-kx}`. -/
def dft7 (f : Fin 7 → Z7Ring) (k : Fin 7) : Z7Ring :=
  sum7 (fun x => f x * conj (w (k * x)))

/-- Unnormalized 1D DFT of an integer-valued function `m : Z_7 → Z`. -/
def dft7Int (m : Fin 7 → Int) (k : Fin 7) : Z7Ring :=
  dft7 (fun x => embed (m x)) k

/-- Cyclic convolution on `Z_7`. -/
def conv7 (f g : Fin 7 → Z7Ring) (z : Fin 7) : Z7Ring :=
  sum7 (fun x => f x * g (z - x))

theorem dft7_inv (f : Fin 7 → Z7Ring) (y : Fin 7) :
    sum7 (fun k => dft7 f k * w (k * y)) = embed 7 * f y := by
  calc sum7 (fun k => dft7 f k * w (k * y))
      = sum7 (fun k => sum7 (fun x => f x * (conj (w (k * x)) * w (k * y)))) := by
          apply sum7_congr; intro k
          change (sum7 fun x => f x * conj (w (k * x))) * w (k * y) = _
          rw [← sum7_mul_right]
          apply sum7_congr; intro x
          rw [Z7Ring.mul_assoc]
    _ = sum7 (fun x => sum7 (fun k => f x * (conj (w (k * x)) * w (k * y)))) :=
          sum7_comm _
    _ = sum7 (fun x => f x * sum7 (fun k => w (k * y) * conj (w (k * x)))) := by
          apply sum7_congr; intro x
          rw [sum7_mul_left]
          congr 1; apply sum7_congr; intro k
          rw [Z7Ring.mul_comm]
    _ = sum7 (fun x => f x * (if y = x then embed 7 else 0)) := by
          apply sum7_congr; intro x; rw [dual_orthog_1d]
    _ = f y * embed 7 := by
          rw [sum7_eq_single y]
          · simp
          · intro x hx
            simp [show y ≠ x from fun h => hx h.symm]
    _ = embed 7 * f y := Z7Ring.mul_comm _ _

/-- **Exact 1D Plancherel Identity** over `Z[ζ_7]`. -/
theorem plancherel_1d (f g : Fin 7 → Z7Ring) :
    sum7 (fun k => dft7 f k * conj (dft7 g k)) =
      embed 7 * sum7 (fun x => f x * conj (g x)) := by
  calc sum7 (fun k => dft7 f k * conj (dft7 g k))
      = sum7 (fun k => sum7 (fun x => f x * conj (w (k * x))) *
                       sum7 (fun y => conj (g y) * w (k * y))) := by
          apply sum7_congr; intro k
          congr 1
          simp only [dft7, sum7_conj, conj_mul, conj_conj]
    _ = sum7 (fun k => sum7 (fun x => sum7 (fun y =>
          (f x * conj (g y)) * (w (k * y) * conj (w (k * x)))))) := by
          apply sum7_congr; intro k
          rw [← sum7_mul_right]
          apply sum7_congr; intro x
          rw [← sum7_mul_left]
          apply sum7_congr; intro y
          calc (f x * conj (w (k * x))) * (conj (g y) * w (k * y))
              = f x * (conj (w (k * x)) * (conj (g y) * w (k * y))) := by rw [Z7Ring.mul_assoc]
            _ = f x * (conj (g y) * (w (k * y) * conj (w (k * x)))) := by
                  congr 1
                  rw [← Z7Ring.mul_assoc, Z7Ring.mul_comm (conj (w (k * x))) (conj (g y)),
                      Z7Ring.mul_assoc, Z7Ring.mul_comm (conj (w (k * x))) (w (k * y))]
            _ = (f x * conj (g y)) * (w (k * y) * conj (w (k * x))) := by rw [← Z7Ring.mul_assoc]
    _ = sum7 (fun x => sum7 (fun y =>
          (f x * conj (g y)) * sum7 (fun k => w (k * y) * conj (w (k * x))))) := by
          rw [sum7_comm]
          apply sum7_congr; intro x
          rw [sum7_comm]
          apply sum7_congr; intro y
          rw [sum7_mul_left]
    _ = sum7 (fun x => sum7 (fun y =>
          (f x * conj (g y)) * (if y = x then embed 7 else 0))) := by
          apply sum7_congr; intro x; apply sum7_congr; intro y
          rw [dual_orthog_1d]
    _ = sum7 (fun x => (f x * conj (g x)) * embed 7) := by
          apply sum7_congr; intro x
          rw [sum7_eq_single x]
          · simp
          · intro y hy; simp [hy]
    _ = embed 7 * sum7 (fun x => f x * conj (g x)) := by
          rw [sum7_mul_right, Z7Ring.mul_comm]

/-- **Exact 1D Parseval Identity** over `Z[ζ_7]`. -/
theorem parseval_1d (f : Fin 7 → Z7Ring) :
    sum7 (fun k => absSq (dft7 f k)) = embed 7 * sum7 (fun x => absSq (f x)) :=
  plancherel_1d f f

/-- **Exact 1D Parseval Identity for integer-valued functions** `m : Z_7 → Z`. -/
theorem parseval_1d_int (m : Fin 7 → Int) :
    sum7 (fun k => absSq (dft7Int m k)) = embed (7 * sum7Int (fun x => m x * m x)) := by
  calc sum7 (fun k => absSq (dft7Int m k))
      = embed 7 * sum7 (fun x => absSq (embed (m x))) := parseval_1d (fun x => embed (m x))
    _ = embed 7 * sum7 (fun x => embed (m x * m x)) := by
          congr 1; apply sum7_congr; intro x; rw [absSq_embed]
    _ = embed 7 * embed (sum7Int (fun x => m x * m x)) := by rw [← embed_sum7Int]
    _ = embed (7 * sum7Int (fun x => m x * m x)) := by rw [← embed_mul]

/-- Shift reindexing on `Fin 7`: `∑_{z} F(z) = ∑_{z} F(z + x)`. -/
private theorem sum7_shift (x : Fin 7) (F : Fin 7 → Z7Ring) :
    sum7 F = sum7 (fun z => F (z + x)) := by
  rcases fin7_cases x with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (ext <;> simp [sum7, add_def] <;> omega)

/-- **Exact 1D Convolution Theorem**: `DFT(f * g)(k) = DFT(f)(k) · DFT(g)(k)`. -/
theorem dft7_conv (f g : Fin 7 → Z7Ring) (k : Fin 7) :
    dft7 (conv7 f g) k = dft7 f k * dft7 g k := by
  calc dft7 (conv7 f g) k
      = sum7 (fun z => sum7 (fun x => (f x * g (z - x)) * conj (w (k * z)))) := by
          apply sum7_congr; intro z; simp only [conv7, ← sum7_mul_right]
    _ = sum7 (fun x => sum7 (fun z => (f x * g (z - x)) * conj (w (k * z)))) :=
          sum7_comm _
    _ = sum7 (fun x => sum7 (fun y => (f x * g y) * conj (w (k * (y + x))))) := by
          apply sum7_congr; intro x
          rw [sum7_shift x]
          apply sum7_congr; intro y
          rw [fin7_add_sub_cancel]
    _ = sum7 (fun x => (f x * conj (w (k * x))) * sum7 (fun y => g y * conj (w (k * y)))) := by
          apply sum7_congr; intro x
          rw [← sum7_mul_left]
          apply sum7_congr; intro y
          rw [fin7_mul_add, w_add, conj_mul]
          calc (f x * g y) * (conj (w (k * y)) * conj (w (k * x)))
              = f x * (g y * (conj (w (k * y)) * conj (w (k * x)))) := by rw [Z7Ring.mul_assoc]
            _ = f x * (conj (w (k * x)) * (g y * conj (w (k * y)))) := by
                  congr 1
                  rw [Z7Ring.mul_comm (conj (w (k * y))) (conj (w (k * x))),
                      ← Z7Ring.mul_assoc,
                      Z7Ring.mul_comm (g y) (conj (w (k * x))),
                      Z7Ring.mul_assoc]
            _ = (f x * conj (w (k * x))) * (g y * conj (w (k * y))) := by rw [← Z7Ring.mul_assoc]
    _ = dft7 f k * dft7 g k := by
          rw [sum7_mul_right]; rfl

/-- Exact `Z`-basis expansion of `dft7Int m 1`:
`∑_{r=0}^6 m(r) ζ^{-r} = ∑_{j=0}^5 (m(-j) - m(1)) ζ^j`. -/
theorem dft7Int_one_coords (m : Fin 7 → Int) :
    dft7Int m 1 =
      ⟨m 0 - m 1, m 6 - m 1, m 5 - m 1, m 4 - m 1, m 3 - m 1, m 2 - m 1⟩ := by
  ext <;> simp [dft7Int, dft7, sum7, embed, w, zetaPow, conj, mul_def, mul, add_def] <;> omega

/-- **Exact Balance Equivalence at `k = 1`**:
Because `{1, ζ, ζ², ζ³, ζ⁴, ζ⁵}` is a `Z`-basis of `Z[ζ_7]`, `dft7Int m 1 = 0` iff all
seven entries of `m` are equal. -/
theorem dft7Int_one_eq_zero_iff_balanced (m : Fin 7 → Int) :
    dft7Int m 1 = 0 ↔ ∀ r s : Fin 7, m r = m s := by
  rw [dft7Int_one_coords]
  constructor
  · intro h r s
    have h0 := congrArg Z7Ring.c0 h
    have h1 := congrArg Z7Ring.c1 h
    have h2 := congrArg Z7Ring.c2 h
    have h3 := congrArg Z7Ring.c3 h
    have h4 := congrArg Z7Ring.c4 h
    have h5 := congrArg Z7Ring.c5 h
    simp [zero_def] at h0 h1 h2 h3 h4 h5
    have eq_m1 : ∀ t : Fin 7, m t = m 1 := by
      intro t
      rcases fin7_cases t with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    rw [eq_m1 r, eq_m1 s]
  · intro h
    ext <;> simp [zero_def, h _ 1]

/-- **Galois action on `dft7Int`**: for `k ≠ 0`, `σ_k(m̂(1)) = m̂(k)`. -/
theorem galois_dft7Int_one (m : Fin 7 → Int) {k : Fin 7} (hk : k ≠ 0) :
    galois k (dft7Int m 1) = dft7Int m k := by
  rcases fin7_cases k with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact absurd rfl hk
  all_goals
    ext <;> simp [galois, zetaPow, dft7Int, dft7, sum7, embed, w, conj, mul_def, mul, add_def, smul] <;> omega

/-- **Exact Balance Equivalence for ALL nonzero `k ∈ Z_7`:**
`dft7Int m k = 0 ↔ ∀ r s : Fin 7, m r = m s`. -/
theorem dft7Int_eq_zero_iff_balanced (m : Fin 7 → Int) {k : Fin 7} (hk : k ≠ 0) :
    dft7Int m k = 0 ↔ ∀ r s : Fin 7, m r = m s := by
  rw [← galois_dft7Int_one m hk, galois_eq_zero_iff k hk, dft7Int_one_eq_zero_iff_balanced]

/-- **1D Galois Closure Lemma**: for integer-valued `m`, vanishing of a single nonzero
Fourier coefficient forces vanishing of all six nonzero coefficients. -/
theorem galois_closure_1d (m : Fin 7 → Int) {k l : Fin 7} (hk : k ≠ 0) (hl : l ≠ 0)
    (h : dft7Int m k = 0) : dft7Int m l = 0 := by
  rw [dft7Int_eq_zero_iff_balanced m hl]
  exact (dft7Int_eq_zero_iff_balanced m hk).mp h

theorem sum7Int_eq_seven_mul_of_balanced {m : Fin 7 → Int}
    (h : ∀ r s : Fin 7, m r = m s) (r : Fin 7) :
    7 * m r = sum7Int m := by
  simp only [sum7Int, h 0 r, h 1 r, h 2 r, h 3 r, h 4 r, h 5 r, h 6 r]
  omega

/-- Zero-frequency evaluation: `dft7Int m 0 = embed (sum7Int m)`. -/
theorem dft7Int_zero (m : Fin 7 → Int) :
    dft7Int m 0 = embed (sum7Int m) := by
  ext <;> simp [dft7Int, dft7, sum7, sum7Int, embed, w, zetaPow, conj, mul_def, mul, add_def]

/-! ## Section 4: General `d`-Dimensional `Z_7^d` Fourier Theory -/

/-- Vectors in `Z_7^d`. -/
abbrev Vec (d : Nat) := Fin d → Fin 7

/-- Prepend a coordinate `a : Fin 7` to a vector `u : Vec d` (`Init`-only replacement for `Fin.cons`). -/
def vcons {d : Nat} (a : Fin 7) (u : Vec d) : Vec (d + 1) :=
  fun i => if h : i.val = 0 then a else u ⟨i.val - 1, by omega⟩

@[simp] theorem vcons_zero {d : Nat} (a : Fin 7) (u : Vec d) : vcons a u 0 = a := rfl
@[simp] theorem vcons_succ {d : Nat} (a : Fin 7) (u : Vec d) (j : Fin d) :
    vcons a u j.succ = u j := by
  simp [vcons]

theorem vcons_eta {d : Nat} (u : Vec (d + 1)) :
    vcons (u 0) (fun i => u i.succ) = u := by
  funext i
  cases i using Fin.cases with
  | zero => rfl
  | succ j => simp [vcons]

/-- Explicit decidable equality on `Vec d = Fin d → Fin 7` (avoids `Classical.choice`). -/
def vecEqBool : (d : Nat) → Vec d → Vec d → Bool
  | 0, _, _ => true
  | d + 1, u, v => (u 0 == v 0) && vecEqBool d (fun i => u i.succ) (fun i => v i.succ)

theorem vecEqBool_eq_true_iff : ∀ (d : Nat) (u v : Vec d), vecEqBool d u v = true ↔ u = v
  | 0, _, _ => by
      simp [vecEqBool]
      exact funext (fun i => i.elim0)
  | d + 1, u, v => by
      simp only [vecEqBool, Bool.and_eq_true, beq_iff_eq, vecEqBool_eq_true_iff d]
      constructor
      · intro ⟨h0, ht⟩
        funext i
        cases i using Fin.cases with
        | zero => exact h0
        | succ j => exact congrFun ht j
      · intro h
        exact ⟨congrFun h 0, funext (fun j => congrFun h j.succ)⟩

instance instDecidableEqVec (d : Nat) : DecidableEq (Vec d) := fun u v =>
  match h : vecEqBool d u v with
  | true => isTrue ((vecEqBool_eq_true_iff d u v).mp h)
  | false => isFalse (fun heq => by
      have ht := (vecEqBool_eq_true_iff d u v).mpr heq
      rw [h] at ht; cases ht)

/-- Dot product on `Z_7^d`. -/
def dot : (d : Nat) → Vec d → Vec d → Fin 7
  | 0, _, _ => 0
  | d + 1, χ, u => χ 0 * u 0 + dot d (fun i => χ i.succ) (fun i => u i.succ)

/-- Scalar multiplication on `Z_7^d`. -/
def scaleVec (d : Nat) (k : Fin 7) (v : Vec d) : Vec d := fun i => k * v i

/-- Vector addition on `Z_7^d`. -/
def addVec (d : Nat) (u v : Vec d) : Vec d := fun i => u i + v i

/-- Vector subtraction on `Z_7^d`. -/
def subVec (d : Nat) (u v : Vec d) : Vec d := fun i => u i - v i

/-- Zero vector in `Z_7^d`. -/
def zeroVec (d : Nat) : Vec d := fun _ => 0

/-- Standard basis vector `e_j ∈ Z_7^d`. -/
def stdBasis (d : Nat) (j : Fin d) : Vec d := fun i => if i = j then 1 else 0

theorem dot_zero_right (d : Nat) (χ : Vec d) : dot d χ (zeroVec d) = 0 := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [dot, zeroVec, fin7_mul_zero, fin7_zero_add]
      exact ih _

theorem dot_zero_left (d : Nat) (u : Vec d) : dot d (zeroVec d) u = 0 := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [dot, zeroVec, fin7_zero_mul, fin7_zero_add]
      exact ih _

theorem dot_add_right (d : Nat) (χ u v : Vec d) :
    dot d χ (addVec d u v) = dot d χ u + dot d χ v := by
  induction d with
  | zero => simp [dot]
  | succ d ih =>
      change χ 0 * (u 0 + v 0) + dot d (fun i => χ i.succ) (addVec d (fun i => u i.succ) (fun i => v i.succ)) =
        (χ 0 * u 0 + dot d (fun i => χ i.succ) (fun i => u i.succ)) +
        (χ 0 * v 0 + dot d (fun i => χ i.succ) (fun i => v i.succ))
      rw [ih, fin7_mul_add, fin7_add_assoc, fin7_add_assoc]
      congr 1
      rw [← fin7_add_assoc, fin7_add_comm (χ 0 * v 0), fin7_add_assoc]

theorem dot_scale_left (d : Nat) (k : Fin 7) (χ u : Vec d) :
    dot d (scaleVec d k χ) u = k * dot d χ u := by
  induction d with
  | zero => simp [dot, fin7_mul_zero]
  | succ d ih =>
      change (k * χ 0) * u 0 + dot d (scaleVec d k (fun i => χ i.succ)) (fun i => u i.succ) =
        k * (χ 0 * u 0 + dot d (fun i => χ i.succ) (fun i => u i.succ))
      rw [ih, fin7_mul_add, fin7_mul_assoc]

theorem dot_sub_right_eq_dot_subVec (d : Nat) (χ u v : Vec d) :
    dot d χ u - dot d χ v = dot d (subVec d u v) χ := by
  induction d with
  | zero => simp [dot]
  | succ d ih =>
      change (χ 0 * u 0 + dot d (fun i => χ i.succ) (fun i => u i.succ)) -
             (χ 0 * v 0 + dot d (fun i => χ i.succ) (fun i => v i.succ)) =
             (u 0 - v 0) * χ 0 + dot d (subVec d (fun i => u i.succ) (fun i => v i.succ)) (fun i => χ i.succ)
      rw [← ih, fin7_sub_eq_add_neg, fin7_neg_add_distrib]
      have hreorder :
          χ 0 * u 0 + dot d (fun i => χ i.succ) (fun i => u i.succ) +
            (-(χ 0 * v 0) + -dot d (fun i => χ i.succ) (fun i => v i.succ)) =
          (χ 0 * u 0 - χ 0 * v 0) +
            (dot d (fun i => χ i.succ) (fun i => u i.succ) -
              dot d (fun i => χ i.succ) (fun i => v i.succ)) := by
        rw [fin7_sub_eq_add_neg, fin7_sub_eq_add_neg, fin7_add_assoc, fin7_add_assoc]
        congr 1
        rw [← fin7_add_assoc, fin7_add_comm (dot d (fun i => χ i.succ) (fun i => u i.succ)),
            fin7_add_assoc]
      rw [hreorder, ← fin7_mul_sub, fin7_mul_comm]

theorem dot_sub_right (d : Nat) (χ u v : Vec d) :
    dot d χ (subVec d u v) = dot d χ u - dot d χ v := by
  have h1 : addVec d (subVec d u v) v = u := by
    funext i; exact fin7_sub_add_cancel (u i) (v i)
  have h2 := dot_add_right d χ (subVec d u v) v
  rw [h1] at h2
  rw [h2, fin7_add_sub_cancel]

theorem dot_stdBasis (d : Nat) (j : Fin d) (u : Vec d) :
    dot d (stdBasis d j) u = u j := by
  induction d with
  | zero => exact j.elim0
  | succ d ih =>
      cases j using Fin.cases with
      | zero =>
          change (if (0 : Fin (d + 1)) = 0 then (1 : Fin 7) else 0) * u 0 +
            dot d (fun i : Fin d => if i.succ = (0 : Fin (d + 1)) then (1 : Fin 7) else 0)
                  (fun i => u i.succ) = u 0
          have htail :
              (fun i : Fin d => if i.succ = (0 : Fin (d + 1)) then (1 : Fin 7) else 0) =
                zeroVec d := by
            funext i; simp [zeroVec, Fin.succ_ne_zero]
          rw [if_pos rfl, fin7_one_mul, htail, dot_zero_left, fin7_add_zero]
      | succ j' =>
          change (if (0 : Fin (d + 1)) = j'.succ then (1 : Fin 7) else 0) * u 0 +
            dot d (fun i : Fin d => if i.succ = j'.succ then (1 : Fin 7) else 0)
                  (fun i => u i.succ) = u j'.succ
          have hne : (0 : Fin (d + 1)) ≠ j'.succ := fun h => Fin.succ_ne_zero j' h.symm
          have htail :
              (fun i : Fin d => if i.succ = j'.succ then (1 : Fin 7) else 0) =
                stdBasis d j' := by
            funext i; simp [stdBasis, Fin.succ_inj]
          rw [if_neg hne, fin7_zero_mul, fin7_zero_add, htail, ih]

/-- Recursive finite sum over `Z_7^d` in `Z7Ring`. -/
def sumVec : (d : Nat) → (Vec d → Z7Ring) → Z7Ring
  | 0, f => f (fun i => i.elim0)
  | d + 1, f => sum7 (fun a => sumVec d (fun u => f (vcons a u)))

/-- Recursive finite sum over `Z_7^d` in `Int`. -/
def sumVecInt : (d : Nat) → (Vec d → Int) → Int
  | 0, f => f (fun i => i.elim0)
  | d + 1, f => sum7Int (fun a => sumVecInt d (fun u => f (vcons a u)))

/-- `7^d` as an integer. -/
def pow7Int : Nat → Int
  | 0 => 1
  | d + 1 => 7 * pow7Int d

theorem embed_sumVecInt (d : Nat) (f : Vec d → Int) :
    embed (sumVecInt d f) = sumVec d (fun u => embed (f u)) := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVecInt, sumVec, embed_sum7Int]
      apply sum7_congr; intro a; exact ih _

theorem sumVec_congr (d : Nat) {f g : Vec d → Z7Ring} (h : ∀ u, f u = g u) :
    sumVec d f = sumVec d g := by
  induction d with
  | zero => exact h _
  | succ d ih =>
      simp only [sumVec]
      apply sum7_congr; intro a; apply ih; intro u; exact h _

theorem sumVec_zero (d : Nat) : sumVec d (fun _ => (0 : Z7Ring)) = 0 := by
  induction d with
  | zero => rfl
  | succ d ih => simp only [sumVec, ih, sum7_zero]

theorem sumVec_add (d : Nat) (f g : Vec d → Z7Ring) :
    sumVec d (fun u => f u + g u) = sumVec d f + sumVec d g := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec, ih]
      exact sum7_add _ _

theorem sumVec_mul_left (d : Nat) (c : Z7Ring) (f : Vec d → Z7Ring) :
    sumVec d (fun u => c * f u) = c * sumVec d f := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec, ih]
      exact sum7_mul_left c _

theorem sumVec_mul_right (d : Nat) (f : Vec d → Z7Ring) (c : Z7Ring) :
    sumVec d (fun u => f u * c) = sumVec d f * c := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec, ih]
      exact sum7_mul_right _ c

theorem sumVec_conj (d : Nat) (f : Vec d → Z7Ring) :
    conj (sumVec d f) = sumVec d (fun u => conj (f u)) := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec, sum7_conj]
      apply sum7_congr; intro a; exact ih _

theorem sumVec_comm_sum7 (d : Nat) (F : Vec d → Fin 7 → Z7Ring) :
    sumVec d (fun u => sum7 (fun r => F u r)) = sum7 (fun r => sumVec d (fun u => F u r)) := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec]
      calc sum7 (fun a => sumVec d (fun u => sum7 (fun r => F (vcons a u) r)))
          = sum7 (fun a => sum7 (fun r => sumVec d (fun u => F (vcons a u) r))) := by
              apply sum7_congr; intro a; exact ih _
        _ = sum7 (fun r => sum7 (fun a => sumVec d (fun u => F (vcons a u) r))) :=
              sum7_comm _

theorem sumVec_comm (d : Nat) (F : Vec d → Vec d → Z7Ring) :
    sumVec d (fun u => sumVec d (fun v => F u v)) =
      sumVec d (fun v => sumVec d (fun u => F u v)) := by
  induction d with
  | zero => rfl
  | succ d ih =>
      simp only [sumVec]
      calc sum7 (fun a => sumVec d (fun u => sum7 (fun b => sumVec d (fun v => F (vcons a u) (vcons b v)))))
          = sum7 (fun a => sum7 (fun b => sumVec d (fun u => sumVec d (fun v => F (vcons a u) (vcons b v))))) := by
              apply sum7_congr; intro a; exact sumVec_comm_sum7 d _
        _ = sum7 (fun b => sum7 (fun a => sumVec d (fun u => sumVec d (fun v => F (vcons a u) (vcons b v))))) :=
              sum7_comm _
        _ = sum7 (fun b => sum7 (fun a => sumVec d (fun v => sumVec d (fun u => F (vcons a u) (vcons b v))))) := by
              apply sum7_congr; intro b; apply sum7_congr; intro a; exact ih _
        _ = sum7 (fun b => sumVec d (fun v => sum7 (fun a => sumVec d (fun u => F (vcons a u) (vcons b v))))) := by
              apply sum7_congr; intro b; exact (sumVec_comm_sum7 d _).symm

theorem sumVec_eq_single (d : Nat) (a : Vec d) (f : Vec d → Z7Ring)
    (h : ∀ u : Vec d, u ≠ a → f u = 0) :
    sumVec d f = f a := by
  induction d with
  | zero =>
      have ha : a = fun i => i.elim0 := funext (fun i => i.elim0)
      rw [sumVec, ha]
  | succ d ih =>
      simp only [sumVec]
      rw [sum7_eq_single (a 0)]
      · rw [ih (fun i => a i.succ)]
        · rw [vcons_eta]
        · intro u hu
          apply h; intro heq; apply hu
          funext i; simpa using congrFun heq i.succ
      · intro b hb
        calc sumVec d (fun u => f (vcons b u))
            = sumVec d (fun _ => 0) := sumVec_congr d (fun u => h _ (fun heq => hb (by simpa using congrFun heq 0)))
          _ = 0 := sumVec_zero d

/-- Shift reindexing on `Z_7^d`: `∑_u F(u) = ∑_u F(u + t)`. -/
theorem sumVec_shift (d : Nat) (t : Vec d) (F : Vec d → Z7Ring) :
    sumVec d F = sumVec d (fun u => F (addVec d u t)) := by
  induction d with
  | zero =>
      simp only [sumVec]
      congr 1; funext i; exact i.elim0
  | succ d ih =>
      simp only [sumVec]
      rw [sum7_shift (t 0)]
      apply sum7_congr; intro a
      rw [ih (fun i => t i.succ)]
      apply sumVec_congr; intro u
      congr 1; funext i; cases i using Fin.cases with
      | zero => rfl
      | succ j => simp [addVec, vcons]

/-- **Exact `d`-dimensional character orthogonality on `Z_7^d`:**
`∑_{u ∈ Z_7^d} w^{χ·u} = 7^d` if `χ = 0`, else `0`. -/
theorem char_orthog_nd (d : Nat) (χ : Vec d) :
    sumVec d (fun u => w (dot d χ u)) =
      if χ = zeroVec d then embed (pow7Int d) else 0 := by
  induction d with
  | zero =>
      have hz : χ = zeroVec 0 := funext (fun i => i.elim0)
      rw [if_pos hz]; rfl
  | succ d ih =>
      simp only [sumVec]
      have hfactor :
          sum7 (fun a => sumVec d (fun u => w (dot (d + 1) χ (vcons a u)))) =
          sum7 (fun a => w (χ 0 * a)) * sumVec d (fun u => w (dot d (fun i => χ i.succ) u)) := by
        rw [← sum7_mul_right]
        apply sum7_congr; intro a
        rw [← sumVec_mul_left]
        apply sumVec_congr; intro u
        simp only [dot, vcons_zero, vcons_succ, w_add]
      rw [hfactor, char_orthog_1d (χ 0), ih (fun i => χ i.succ)]
      by_cases h0 : χ 0 = 0
      · by_cases ht : (fun i : Fin d => χ i.succ) = zeroVec d
        · have hall : χ = zeroVec (d + 1) := by
            funext i; cases i using Fin.cases with
            | zero => exact h0
            | succ j => exact congrFun ht j
          rw [if_pos h0, if_pos ht, if_pos hall, ← embed_mul]; rfl
        · have hne : χ ≠ zeroVec (d + 1) := by
            intro hall; apply ht; funext j; exact congrFun hall j.succ
          rw [if_pos h0, if_neg ht, if_neg hne, mul_zero]
      · have hne : χ ≠ zeroVec (d + 1) := by
          intro hall; apply h0; exact congrFun hall 0
        rw [if_neg h0, if_neg hne, zero_mul]

/-- Dual orthogonality on `Z_7^d`:
`∑_{χ ∈ Z_7^d} w^{χ·u} · conj(w^{χ·v}) = 7^d · δ_{u,v}`. -/
theorem dual_orthog_nd (d : Nat) (u v : Vec d) :
    sumVec d (fun χ => w (dot d χ u) * conj (w (dot d χ v))) =
      if u = v then embed (pow7Int d) else 0 := by
  have heq :
      (fun χ => w (dot d χ u) * conj (w (dot d χ v))) =
      (fun χ => w (dot d (subVec d u v) χ)) := by
    funext χ
    rw [← w_sub, dot_sub_right_eq_dot_subVec]
  rw [heq, char_orthog_nd]
  have hiff : subVec d u v = zeroVec d ↔ u = v := by
    constructor
    · intro h; funext i
      exact (fin7_sub_eq_zero_iff (u i) (v i)).mp (congrFun h i)
    · intro h; funext i
      exact (fin7_sub_eq_zero_iff (u i) (v i)).mpr (congrFun h i)
  by_cases huv : u = v
  · rw [if_pos (hiff.mpr huv), if_pos huv]
  · rw [if_neg (fun h => huv (hiff.mp h)), if_neg huv]

/-- Unnormalized `d`-dimensional DFT over `Z[ζ_7]`:
`f̂(χ) = ∑_{u ∈ Z_7^d} f(u) · w^{-χ·u}`. -/
def dftVec (d : Nat) (f : Vec d → Z7Ring) (χ : Vec d) : Z7Ring :=
  sumVec d (fun u => f u * conj (w (dot d χ u)))

/-- Unnormalized `d`-dimensional DFT of an integer-valued function `f : Z_7^d → Z`. -/
def dftVecInt (d : Nat) (f : Vec d → Int) (χ : Vec d) : Z7Ring :=
  dftVec d (fun u => embed (f u)) χ

/-- **Exact `d`-dimensional Fourier Inversion on `Z_7^d`.** -/
theorem dftVec_inv (d : Nat) (f : Vec d → Z7Ring) (v : Vec d) :
    sumVec d (fun χ => dftVec d f χ * w (dot d χ v)) = embed (pow7Int d) * f v := by
  calc sumVec d (fun χ => dftVec d f χ * w (dot d χ v))
      = sumVec d (fun χ => sumVec d (fun u => f u * (w (dot d χ v) * conj (w (dot d χ u))))) := by
          apply sumVec_congr; intro χ
          change (sumVec d fun u => f u * conj (w (dot d χ u))) * w (dot d χ v) = _
          rw [← sumVec_mul_right]
          apply sumVec_congr; intro u
          rw [Z7Ring.mul_assoc, Z7Ring.mul_comm (conj (w (dot d χ u)))]
    _ = sumVec d (fun u => f u * sumVec d (fun χ => w (dot d χ v) * conj (w (dot d χ u)))) := by
          rw [sumVec_comm]
          apply sumVec_congr; intro u; rw [sumVec_mul_left]
    _ = sumVec d (fun u => f u * (if v = u then embed (pow7Int d) else 0)) := by
          apply sumVec_congr; intro u; rw [dual_orthog_nd]
    _ = f v * embed (pow7Int d) := by
          rw [sumVec_eq_single d v]
          · simp
          · intro u hu; simp [show v ≠ u from fun h => hu h.symm]
    _ = embed (pow7Int d) * f v := Z7Ring.mul_comm _ _

/-- **Exact `d`-dimensional Plancherel Identity on `Z_7^d`.** -/
theorem plancherel_nd (d : Nat) (f g : Vec d → Z7Ring) :
    sumVec d (fun χ => dftVec d f χ * conj (dftVec d g χ)) =
      embed (pow7Int d) * sumVec d (fun u => f u * conj (g u)) := by
  calc sumVec d (fun χ => dftVec d f χ * conj (dftVec d g χ))
      = sumVec d (fun χ => sumVec d (fun u => sumVec d (fun v =>
          (f u * conj (g v)) * (w (dot d χ v) * conj (w (dot d χ u)))))) := by
          apply sumVec_congr; intro χ
          have hconj : conj (dftVec d g χ) = sumVec d (fun v => conj (g v) * w (dot d χ v)) := by
            simp only [dftVec, sumVec_conj, conj_mul, conj_conj]
          rw [hconj]
          change (sumVec d fun u => f u * conj (w (dot d χ u))) *
                 (sumVec d fun v => conj (g v) * w (dot d χ v)) = _
          rw [← sumVec_mul_right]
          apply sumVec_congr; intro u
          rw [← sumVec_mul_left]
          apply sumVec_congr; intro v
          calc (f u * conj (w (dot d χ u))) * (conj (g v) * w (dot d χ v))
              = f u * (conj (w (dot d χ u)) * (conj (g v) * w (dot d χ v))) := by rw [Z7Ring.mul_assoc]
            _ = f u * (conj (g v) * (w (dot d χ v) * conj (w (dot d χ u)))) := by
                  congr 1
                  rw [← Z7Ring.mul_assoc, Z7Ring.mul_comm (conj (w (dot d χ u))) (conj (g v)),
                      Z7Ring.mul_assoc, Z7Ring.mul_comm (conj (w (dot d χ u))) (w (dot d χ v))]
            _ = (f u * conj (g v)) * (w (dot d χ v) * conj (w (dot d χ u))) := by rw [← Z7Ring.mul_assoc]
    _ = sumVec d (fun u => sumVec d (fun v =>
          (f u * conj (g v)) * sumVec d (fun χ => w (dot d χ v) * conj (w (dot d χ u))))) := by
          rw [sumVec_comm]
          apply sumVec_congr; intro u
          rw [sumVec_comm]
          apply sumVec_congr; intro v
          rw [sumVec_mul_left]
    _ = sumVec d (fun u => sumVec d (fun v =>
          (f u * conj (g v)) * (if v = u then embed (pow7Int d) else 0))) := by
          apply sumVec_congr; intro u; apply sumVec_congr; intro v
          rw [dual_orthog_nd]
    _ = sumVec d (fun u => (f u * conj (g u)) * embed (pow7Int d)) := by
          apply sumVec_congr; intro u
          rw [sumVec_eq_single d u]
          · simp
          · intro v hv; simp [hv]
    _ = embed (pow7Int d) * sumVec d (fun u => f u * conj (g u)) := by
          rw [sumVec_mul_right, Z7Ring.mul_comm]

/-- **Exact `d`-dimensional Parseval Identity over `Z[ζ_7]`.** -/
theorem parseval_nd (d : Nat) (f : Vec d → Z7Ring) :
    sumVec d (fun χ => absSq (dftVec d f χ)) =
      embed (pow7Int d) * sumVec d (fun u => absSq (f u)) :=
  plancherel_nd d f f

/-- **Exact `d`-dimensional Parseval Identity for integer-valued functions `f : Z_7^d → Z`.** -/
theorem parseval_nd_int (d : Nat) (f : Vec d → Int) :
    sumVec d (fun χ => absSq (dftVecInt d f χ)) =
      embed (pow7Int d * sumVecInt d (fun u => f u * f u)) := by
  calc sumVec d (fun χ => absSq (dftVecInt d f χ))
      = embed (pow7Int d) * sumVec d (fun u => absSq (embed (f u))) :=
          parseval_nd d (fun u => embed (f u))
    _ = embed (pow7Int d) * sumVec d (fun u => embed (f u * f u)) := by
          congr 1; apply sumVec_congr; intro u; rw [absSq_embed]
    _ = embed (pow7Int d) * embed (sumVecInt d (fun u => f u * f u)) := by
          rw [← embed_sumVecInt]
    _ = embed (pow7Int d * sumVecInt d (fun u => f u * f u)) := by
          rw [← embed_mul]

/-- Shift property of the `d`-dimensional DFT. -/
theorem dftVec_shift (d : Nat) (f : Vec d → Z7Ring) (t χ : Vec d) :
    dftVec d (fun u => f (addVec d u t)) χ = dftVec d f χ * w (dot d χ t) := by
  calc dftVec d (fun u => f (addVec d u t)) χ
      = sumVec d (fun u => f (addVec d u t) * conj (w (dot d χ u))) := rfl
    _ = sumVec d (fun u => (f (addVec d u t) * conj (w (dot d χ (addVec d u t)))) * w (dot d χ t)) := by
          apply sumVec_congr; intro u
          rw [dot_add_right, w_add, conj_mul, Z7Ring.mul_assoc, Z7Ring.mul_assoc,
              conj_w_mul, mul_one]
    _ = sumVec d (fun v => (f v * conj (w (dot d χ v))) * w (dot d χ t)) :=
          (sumVec_shift d t (fun v => (f v * conj (w (dot d χ v))) * w (dot d χ t))).symm
    _ = dftVec d f χ * w (dot d χ t) := sumVec_mul_right d _ _

/-- **Exact `d`-dimensional Wiener–Khinchin Identity over `Z[ζ_7]`:**
`∑_{χ ∈ Z_7^d} |f̂(χ)|² · w^{χ·t} = 7^d · ∑_{u ∈ Z_7^d} f(u + t) · conj(f(u))`. -/
theorem wiener_khinchin_nd (d : Nat) (f : Vec d → Z7Ring) (t : Vec d) :
    sumVec d (fun χ => absSq (dftVec d f χ) * w (dot d χ t)) =
      embed (pow7Int d) * sumVec d (fun u => f (addVec d u t) * conj (f u)) := by
  let g : Vec d → Z7Ring := fun u => f (addVec d u t)
  calc sumVec d (fun χ => absSq (dftVec d f χ) * w (dot d χ t))
      = sumVec d (fun χ => dftVec d g χ * conj (dftVec d f χ)) := by
          apply sumVec_congr; intro χ
          rw [dftVec_shift d f t χ,
              Z7Ring.mul_comm (dftVec d f χ) (w (dot d χ t)),
              Z7Ring.mul_assoc, Z7Ring.mul_comm (w (dot d χ t))]
          rfl
    _ = embed (pow7Int d) * sumVec d (fun u => g u * conj (f u)) := plancherel_nd d g f

/-- **Exact `d`-dimensional Wiener–Khinchin Identity for integer-valued functions `f : Z_7^d → Z`:**
`∑_{χ ∈ Z_7^d} |f̂(χ)|² · w^{χ·t} = 7^d · ∑_{u ∈ Z_7^d} f(u) · f(u + t)`. -/
theorem wiener_khinchin_nd_int (d : Nat) (f : Vec d → Int) (t : Vec d) :
    sumVec d (fun χ => absSq (dftVecInt d f χ) * w (dot d χ t)) =
      embed (pow7Int d * sumVecInt d (fun u => f u * f (addVec d u t))) := by
  rw [show (fun χ => absSq (dftVecInt d f χ) * w (dot d χ t)) =
           (fun χ => absSq (dftVec d (fun u => embed (f u)) χ) * w (dot d χ t)) from rfl,
      wiener_khinchin_nd]
  calc embed (pow7Int d) * sumVec d (fun u => embed (f (addVec d u t)) * conj (embed (f u)))
      = embed (pow7Int d) * sumVec d (fun u => embed (f u * f (addVec d u t))) := by
          congr 1; apply sumVec_congr; intro u
          rw [conj_embed, ← embed_mul, Int.mul_comm]
    _ = embed (pow7Int d) * embed (sumVecInt d (fun u => f u * f (addVec d u t))) := by
          rw [← embed_sumVecInt]
    _ = embed (pow7Int d * sumVecInt d (fun u => f u * f (addVec d u t))) := by
          rw [← embed_mul]

/-- Hyperplane/coset marginal of `f : Z_7^d → Z` along frequency `χ ∈ Z_7^d`. -/
def marginal (d : Nat) (f : Vec d → Int) (χ : Vec d) (r : Fin 7) : Int :=
  sumVecInt d (fun u => if dot d χ u = r then f u else 0)

/-- Single-coordinate slice sum `∑_{u : u_j = r} f(u)`. -/
def coordSlice (d : Nat) (f : Vec d → Int) (j : Fin d) (r : Fin 7) : Int :=
  marginal d f (stdBasis d j) r

theorem coordSlice_eq_sum_filter (d : Nat) (f : Vec d → Int) (j : Fin d) (r : Fin 7) :
    coordSlice d f j r = sumVecInt d (fun u => if u j = r then f u else 0) := by
  simp only [coordSlice, marginal, dot_stdBasis]

theorem marginal_sum (d : Nat) (f : Vec d → Int) (χ : Vec d) :
    sum7Int (marginal d f χ) = sumVecInt d f := by
  have h := congrArg Z7Ring.c0 (by
    calc embed (sum7Int (marginal d f χ))
        = sum7 (fun r => sumVec d (fun u => embed (if dot d χ u = r then f u else 0))) := by
            rw [embed_sum7Int]; apply sum7_congr; intro r; rw [marginal, embed_sumVecInt]
      _ = sumVec d (fun u => sum7 (fun r => embed (if dot d χ u = r then f u else 0))) :=
            (sumVec_comm_sum7 d _).symm
      _ = sumVec d (fun u => embed (f u)) := by
            apply sumVec_congr; intro u
            rw [sum7_eq_single (dot d χ u)]
            · simp
            · intro r hr; simp [show dot d χ u ≠ r from fun h => hr h.symm, embed_zero]
      _ = embed (sumVecInt d f) := (embed_sumVecInt d f).symm :
    embed (sum7Int (marginal d f χ)) = embed (sumVecInt d f))
  simpa [embed] using h

/-- **Exact Marginal Factorization**: `f̂(χ) = dft7Int (marginal d f χ) 1`. -/
theorem dftVecInt_eq_dft7_marginal (d : Nat) (f : Vec d → Int) (χ : Vec d) :
    dftVecInt d f χ = dft7Int (marginal d f χ) 1 := by
  calc dftVecInt d f χ
      = sumVec d (fun u => embed (f u) * conj (w (dot d χ u))) := rfl
    _ = sumVec d (fun u => sum7 (fun r =>
          embed (if dot d χ u = r then f u else 0) * conj (w r))) := by
          apply sumVec_congr; intro u
          rw [sum7_eq_single (dot d χ u)]
          · simp
          · intro r hr
            simp [show dot d χ u ≠ r from fun h => hr h.symm, embed_zero]
    _ = sum7 (fun r => sumVec d (fun u =>
          embed (if dot d χ u = r then f u else 0) * conj (w r))) :=
          sumVec_comm_sum7 d _
    _ = sum7 (fun r => embed (marginal d f χ r) * conj (w r)) := by
          apply sum7_congr; intro r
          rw [sumVec_mul_right, ← embed_sumVecInt]; rfl
    _ = dft7Int (marginal d f χ) 1 := by
          unfold dft7Int dft7
          apply sum7_congr; intro r; rw [fin7_one_mul]

/-- **Exact `d`-Dimensional Coset/Hyperplane Balance Equivalence:**
For any integer-valued `f : Z_7^d → Z` and any frequency `χ ∈ Z_7^d`,
`f̂(χ) = 0` iff all 7 hyperplane marginals `m_χ(r) = ∑_{χ·u = r} f(u)` are equal. -/
theorem dftVecInt_zero_iff_balanced (d : Nat) (f : Vec d → Int) (χ : Vec d) :
    dftVecInt d f χ = 0 ↔ ∀ r s : Fin 7, marginal d f χ r = marginal d f χ s := by
  rw [dftVecInt_eq_dft7_marginal, dft7Int_one_eq_zero_iff_balanced]

/-- If `f̂(χ) = 0`, every hyperplane marginal equals `(1/7) · ∑_u f(u)`. -/
theorem seven_mul_marginal_eq_total_of_dft_zero (d : Nat) (f : Vec d → Int) (χ : Vec d)
    (h : dftVecInt d f χ = 0) (r : Fin 7) :
    7 * marginal d f χ r = sumVecInt d f := by
  rw [← marginal_sum d f χ]
  exact sum7Int_eq_seven_mul_of_balanced ((dftVecInt_zero_iff_balanced d f χ).mp h) r

/-- If `f̂(χ) = 0` for any `χ ∈ Z_7^d`, then `7 ∣ ∑_u f(u)`. -/
theorem seven_dvd_total_of_dft_zero (d : Nat) (f : Vec d → Int) (χ : Vec d)
    (h : dftVecInt d f χ = 0) :
    (7 : Int) ∣ sumVecInt d f :=
  ⟨marginal d f χ 0, (seven_mul_marginal_eq_total_of_dft_zero d f χ h 0).symm⟩

/-- **Scaling-Marginal Identity**: `f̂(k • χ) = dft7Int (marginal d f χ) k`. -/
theorem dftVecInt_scale_eq_dft7 (d : Nat) (f : Vec d → Int) (χ : Vec d) (k : Fin 7) :
    dftVecInt d f (scaleVec d k χ) = dft7Int (marginal d f χ) k := by
  calc dftVecInt d f (scaleVec d k χ)
      = sumVec d (fun u => embed (f u) * conj (w (k * dot d χ u))) := by
          apply sumVec_congr; intro u; rw [dot_scale_left]
    _ = sumVec d (fun u => sum7 (fun r =>
          embed (if dot d χ u = r then f u else 0) * conj (w (k * r)))) := by
          apply sumVec_congr; intro u
          rw [sum7_eq_single (dot d χ u)]
          · simp
          · intro r hr
            simp [show dot d χ u ≠ r from fun h => hr h.symm, embed_zero]
    _ = sum7 (fun r => sumVec d (fun u =>
          embed (if dot d χ u = r then f u else 0) * conj (w (k * r)))) :=
          sumVec_comm_sum7 d _
    _ = sum7 (fun r => embed (marginal d f χ r) * conj (w (k * r))) := by
          apply sum7_congr; intro r
          rw [sumVec_mul_right, ← embed_sumVecInt]; rfl

/-- **`d`-Dimensional Galois Closure Theorem**: for any integer-valued `f : Z_7^d → Z`,
vanishing of `f̂(χ)` automatically kills the entire cyclic line `{k • χ : k ∈ Z_7^*}`. -/
theorem galois_closure_dftVecInt_zero (d : Nat) (f : Vec d → Int) (χ : Vec d)
    {k : Fin 7} (hk : k ≠ 0) (h : dftVecInt d f χ = 0) :
    dftVecInt d f (scaleVec d k χ) = 0 := by
  rw [dftVecInt_scale_eq_dft7, dft7Int_eq_zero_iff_balanced _ hk]
  exact (dftVecInt_zero_iff_balanced d f χ).mp h

/-- Zero-frequency evaluation in `d` dimensions. -/
theorem dftVecInt_zero (d : Nat) (f : Vec d → Int) :
    dftVecInt d f (zeroVec d) = embed (sumVecInt d f) := by
  rw [dftVecInt_eq_dft7_marginal]
  have hm : marginal d f (zeroVec d) = fun r => if r = 0 then sumVecInt d f else 0 := by
    funext r
    simp only [marginal, dot_zero_left]
    by_cases hr : r = 0
    · rw [if_pos hr]; subst hr; simp
    · rw [if_neg hr]
      have h0 := congrArg Z7Ring.c0 (by
        calc embed (sumVecInt d (fun u => if (0 : Fin 7) = r then f u else 0))
            = sumVec d (fun _ => 0) := by
                rw [embed_sumVecInt]; apply sumVec_congr; intro u
                simp [show (0 : Fin 7) ≠ r from fun h => hr h.symm, embed_zero]
          _ = 0 := sumVec_zero d :
        embed (sumVecInt d (fun u => if (0 : Fin 7) = r then f u else 0)) = 0)
      simpa [embed, zero_def] using h0
  rw [hm, dft7Int, dft7, sum7_eq_single 0]
  · simp [fin7_one_mul, w_zero]
  · intro r hr; simp [hr, embed_zero]

/-! ## Section 5: `B_0`-Avoidance on `Z_7^d` and Exact Balance Consequences -/

/-- `B_0^1 = {0, 1, 2, 5, 6} = {0, ±1, ±2} ⊂ Z_7`. -/
def inB0Coord (c : Fin 7) : Bool := c != 3 && c != 4

/-- `B_0^d = {0, ±1, ±2}^d ⊂ Z_7^d`. -/
def inB0 (d : Nat) (χ : Vec d) : Prop := ∀ i : Fin d, inB0Coord (χ i) = true

/-- Decidable test for `χ ∈ B_0^d`. -/
def inB0Bool : (d : Nat) → Vec d → Bool
  | 0, _ => true
  | d + 1, χ => inB0Coord (χ 0) && inB0Bool d (fun i => χ i.succ)

theorem inB0Bool_eq_true_iff (d : Nat) (χ : Vec d) :
    inB0Bool d χ = true ↔ inB0 d χ := by
  induction d with
  | zero =>
      simp [inB0Bool, inB0]
  | succ d ih =>
      simp only [inB0Bool, Bool.and_eq_true, ih]
      constructor
      · intro ⟨h0, ht⟩ i
        cases i using Fin.cases with
        | zero => exact h0
        | succ j => exact ht j
      · intro h
        exact ⟨h 0, fun j => h j.succ⟩

/-- The `B_0`-avoidance condition on the dual torus: `f̂(χ) = 0` for all `χ ∈ B_0^d \ {0}`. -/
def avoidsB0 (d : Nat) (f : Vec d → Int) : Prop :=
  ∀ χ : Vec d, inB0 d χ → χ ≠ zeroVec d → dftVecInt d f χ = 0

/-- **Exact Characterization of `B_0`-Avoidance via Coset Marginals.** -/
theorem avoidsB0_iff_all_B0_marginals_balanced (d : Nat) (f : Vec d → Int) :
    avoidsB0 d f ↔
      ∀ χ : Vec d, inB0 d χ → χ ≠ zeroVec d →
        ∀ r s : Fin 7, marginal d f χ r = marginal d f χ s := by
  constructor
  · intro h χ hB hne
    exact (dftVecInt_zero_iff_balanced d f χ).mp (h χ hB hne)
  · intro h χ hB hne
    exact (dftVecInt_zero_iff_balanced d f χ).mpr (h χ hB hne)

theorem stdBasis_inB0 (d : Nat) (j : Fin d) : inB0 d (stdBasis d j) := by
  intro i
  simp only [stdBasis]
  by_cases hij : i = j
  · simp [hij, inB0Coord]
  · simp [hij, inB0Coord]

theorem stdBasis_ne_zero (d : Nat) (j : Fin d) : stdBasis d j ≠ zeroVec d := by
  intro h
  have := congrFun h j
  simp [stdBasis, zeroVec] at this

/-- **Every 1D coordinate slice is balanced under `B_0 = 0`.** -/
theorem avoidsB0_coord_slice_balanced (d : Nat) (f : Vec d → Int) (h : avoidsB0 d f)
    (j : Fin d) (r s : Fin 7) :
    coordSlice d f j r = coordSlice d f j s :=
  (dftVecInt_zero_iff_balanced d f (stdBasis d j)).mp
    (h (stdBasis d j) (stdBasis_inB0 d j) (stdBasis_ne_zero d j)) r s

/-- Every 1D coordinate slice has mass exact `(1/7) · ∑_u f(u)`. -/
theorem seven_mul_coordSlice_eq_total (d : Nat) (f : Vec d → Int) (h : avoidsB0 d f)
    (j : Fin d) (r : Fin 7) :
    7 * coordSlice d f j r = sumVecInt d f :=
  seven_mul_marginal_eq_total_of_dft_zero d f (stdBasis d j)
    (h (stdBasis d j) (stdBasis_inB0 d j) (stdBasis_ne_zero d j)) r

/-- For `d ≥ 1`, `B_0`-avoidance of any integer-valued function forces `7 ∣ ∑_u f(u)`. -/
theorem seven_dvd_total_of_avoidsB0 (d : Nat) (hd : 0 < d) (f : Vec d → Int)
    (h : avoidsB0 d f) : (7 : Int) ∣ sumVecInt d f := by
  let j : Fin d := ⟨0, hd⟩
  exact ⟨coordSlice d f j 0, (seven_mul_coordSlice_eq_total d f h j 0).symm⟩

/-- **Galois-Amplified `B_0`-Avoidance**: any nonzero mode `χ` whose cyclic line
`Z_7^* · χ` meets `B_0^d` automatically vanishes for integer-valued (or rational) `f`. -/
theorem avoidsB0_implies_galois_closure_zero (d : Nat) (f : Vec d → Int) (h : avoidsB0 d f)
    (χ : Vec d) (hgal : ∃ k : Fin 7, k ≠ 0 ∧ inB0 d (scaleVec d k χ))
    (hne : χ ≠ zeroVec d) :
    dftVecInt d f χ = 0 := by
  rcases hgal with ⟨k, hk, hB⟩
  have hscale_ne : scaleVec d k χ ≠ zeroVec d := by
    intro hs
    apply hne
    funext i
    exact fin7_mul_eq_zero_cancel k (χ i) hk (congrFun hs i)
  have hzero : dftVecInt d f (scaleVec d k χ) = 0 := h _ hB hscale_ne
  rcases fin7_exists_inv k hk with ⟨k', hk', hkk⟩
  have := galois_closure_dftVecInt_zero d f (scaleVec d k χ) hk' hzero
  have heq : scaleVec d k' (scaleVec d k χ) = χ := by
    funext i; simp only [scaleVec, ← fin7_mul_assoc, hkk, fin7_one_mul]
  rwa [heq] at this

private theorem pow7Int_pos : ∀ d : Nat, 0 < pow7Int d
  | 0 => by decide
  | d + 1 => Int.mul_pos (by decide) (pow7Int_pos d)

/-- **Constant-Function Rigidity from Vanishing Nonzero Spectrum:**
For any integer-valued `f : Z_7^d → Z`, if `f̂(χ) = 0` for all `χ ≠ 0`, then `f` is constant. -/
theorem const_of_all_nonzero_dft_zero (d : Nat) (f : Vec d → Int)
    (h : ∀ χ : Vec d, χ ≠ zeroVec d → dftVecInt d f χ = 0) (u v : Vec d) :
    f u = f v := by
  have eval_pt : ∀ x : Vec d, pow7Int d * f x = sumVecInt d f := by
    intro x
    have hinv := dftVec_inv d (fun y => embed (f y)) x
    have hsum :
        sumVec d (fun χ => dftVecInt d f χ * w (dot d χ x)) = embed (sumVecInt d f) := by
      rw [sumVec_eq_single d (zeroVec d)]
      · simp [dftVecInt_zero, dot_zero_left, w_zero]
      · intro χ hχ
        change dftVecInt d f χ * w (dot d χ x) = 0
        rw [h χ hχ, zero_mul]
    have h2 : embed (pow7Int d * f x) = embed (sumVecInt d f) := by
      rw [embed_mul, ← hinv]
      exact hsum
    simpa [embed] using congrArg Z7Ring.c0 h2
  have heq : pow7Int d * f u = pow7Int d * f v := by rw [eval_pt u, eval_pt v]
  exact Int.eq_of_mul_eq_mul_left (Int.ne_of_gt (pow7Int_pos d)) heq

/-- **`d = 1` Galois Coverage**: `Z_7^* · (B_0^1 \ {0}) = Z_7^1 \ {0}` (all 6 of 6 nonzero modes). -/
theorem d1_galois_closure_all :
    ∀ a : Fin 7, a ≠ 0 → ∃ k : Fin 7, k ≠ 0 ∧ inB0Coord (k * a) = true := by
  decide

/-- **`d = 1` Rigidity Theorem**: every integer-valued `B_0`-avoiding function on `Z_7^1`
is constant. -/
theorem avoidsB0_d1_const (f : Vec 1 → Int) (h : avoidsB0 1 f) (u v : Vec 1) :
    f u = f v := by
  apply const_of_all_nonzero_dft_zero 1 f _ u v
  intro χ hne
  apply avoidsB0_implies_galois_closure_zero 1 f h χ _ hne
  have ha : χ 0 ≠ 0 := by
    intro h0; apply hne; funext i
    have hi : i = 0 := Subsingleton.elim _ _
    subst hi; exact h0
  rcases d1_galois_closure_all (χ 0) ha with ⟨k, hk, hB0⟩
  exact ⟨k, hk, fun i => by
    have hi : i = 0 := Subsingleton.elim _ _
    subst hi; exact hB0⟩

/-- **`d = 2` Galois Coverage**: `Z_7^* · (B_0^2 \ {0}) = Z_7^2 \ {0}`!
Even though `(1, 3)` and `(1, 4)` lie outside `B_0^2`, scaling by `2` gives
`2·(1, 3) = (2, 6) ∈ B_0^2` and `2·(1, 4) = (2, 1) ∈ B_0^2`, so ALL 48 nonzero modes
are killed for integer/rational-valued functions! -/
theorem d2_galois_closure_all :
    ∀ a b : Fin 7, (a ≠ 0 ∨ b ≠ 0) →
      ∃ k : Fin 7, k ≠ 0 ∧ inB0Coord (k * a) = true ∧ inB0Coord (k * b) = true := by
  decide

/-- **`d = 2` Rigidity Theorem**: every integer-valued (hence every rational-valued)
`B_0`-avoiding function on `Z_7^2` is constant! -/
theorem avoidsB0_d2_const (f : Vec 2 → Int) (h : avoidsB0 2 f) (u v : Vec 2) :
    f u = f v := by
  apply const_of_all_nonzero_dft_zero 2 f _ u v
  intro χ hne
  apply avoidsB0_implies_galois_closure_zero 2 f h χ _ hne
  have hnab : χ 0 ≠ 0 ∨ χ 1 ≠ 0 := by
    by_cases h0 : χ 0 = 0
    · right
      intro h1; apply hne; funext i
      cases i using Fin.cases with
      | zero => exact h0
      | succ j =>
          have hj : j = 0 := Subsingleton.elim _ _
          subst hj; exact h1
    · left; exact h0
  rcases d2_galois_closure_all (χ 0) (χ 1) hnab with ⟨k, hk, hB0, hB1⟩
  refine ⟨k, hk, fun i => ?_⟩
  cases i using Fin.cases with
  | zero => exact hB0
  | succ j =>
      have hj : j = 0 := Subsingleton.elim _ _
      subst hj; exact hB1

/-- **Exact `B_0`-Avoiding Parseval Split**:
`M² + ∑_{χ ∉ B_0^d} |f̂(χ)|² = 7^d · ∑_{u ∈ Z_7^d} f(u)²`. -/
theorem parseval_avoidsB0 (d : Nat) (f : Vec d → Int) (h : avoidsB0 d f) :
    embed (sumVecInt d f * sumVecInt d f) +
      sumVec d (fun χ => if inB0Bool d χ then 0 else absSq (dftVecInt d f χ)) =
    embed (pow7Int d * sumVecInt d (fun u => f u * f u)) := by
  have hsplit :
      sumVec d (fun χ => absSq (dftVecInt d f χ)) =
      sumVec d (fun χ => if χ = zeroVec d then absSq (dftVecInt d f χ) else 0) +
      sumVec d (fun χ => if inB0Bool d χ then 0 else absSq (dftVecInt d f χ)) := by
    rw [← sumVec_add]
    apply sumVec_congr; intro χ
    by_cases hz : χ = zeroVec d
    · have hB : inB0Bool d χ = true := (inB0Bool_eq_true_iff d χ).mpr (by
        intro i; simp [hz, zeroVec, inB0Coord])
      rw [if_pos hz, if_pos hB, add_zero]
    · by_cases hB : inB0Bool d χ = true
      · have hzero := h χ ((inB0Bool_eq_true_iff d χ).mp hB) hz
        simp [hz, hB, hzero, absSq]
      · simp [hz, hB]
  rw [← parseval_nd_int d f, hsplit]
  congr 1
  rw [sumVec_eq_single d (zeroVec d)]
  · simp [dftVecInt_zero, absSq_embed]
  · intro χ hχ; simp [hχ]

/-- **Exact `B_0`-Avoiding Parseval Identity for `{0,1}`-Indicators** (`f(u) ∈ {0, 1}`):
`M² + ∑_{χ ∉ B_0^d} |f̂(χ)|² = 7^d · M`, where `M = ∑_u f(u)`. -/
theorem parseval_avoidsB0_ind (d : Nat) (f : Vec d → Int)
    (hind : ∀ u : Vec d, f u = 0 ∨ f u = 1) (h : avoidsB0 d f) :
    embed (sumVecInt d f * sumVecInt d f) +
      sumVec d (fun χ => if inB0Bool d χ then 0 else absSq (dftVecInt d f χ)) =
    embed (pow7Int d * sumVecInt d f) := by
  have hsq : (fun u : Vec d => f u * f u) = f := by
    funext u; rcases hind u with hu | hu <;> simp [hu]
  have hp := parseval_avoidsB0 d f h
  rw [hsq] at hp
  exact hp

/-- **Exact `×3 (mod 7)` Identification with `C̄_7` Closed Neighborhood**:
`3 * x ∈ B_0^1 ↔ x ∈ {0, 2, 3, 4, 5}` (equivalently `x ≠ 1 ∧ x ≠ 6`, i.e., `x` is
NOT an edge of `C_7`). -/
def inCbar7ClosedNbrCoord (x : Fin 7) : Bool := x != 1 && x != 6

theorem times3_bijects_cbar7_nbr_to_B0 :
    ∀ x : Fin 7, inB0Coord (3 * x) = inCbar7ClosedNbrCoord x := by
  decide

theorem times5_inverse_of_times3 : ∀ x : Fin 7, 3 * (5 * x) = x := by decide

/-- Strong-product adjacency in `C̄_7^{⊠ d}` (closed neighborhood minus diagonal). -/
def adjCbar7 (d : Nat) (u v : Vec d) : Prop :=
  u ≠ v ∧ ∀ i : Fin d, inCbar7ClosedNbrCoord (u i - v i) = true

/-- **Exact Duality Theorem**: if `h₁, h₂ ∈ Z_7^d` satisfy `h₁ - h₂ ∉ B_0^d`, then
`5·h₁` and `5·h₂` are non-adjacent in `C̄_7^{⊠ d}`! -/
theorem b0_avoiding_diff_is_cbar7_nonadj (d : Nat) (h₁ h₂ : Vec d)
    (hnot : ¬ inB0 d (subVec d h₁ h₂)) :
    ¬ adjCbar7 d (scaleVec d 5 h₁) (scaleVec d 5 h₂) := by
  intro ⟨_, hadj⟩
  apply hnot
  intro i
  have hi := hadj i
  have hmul : subVec d h₁ h₂ i = 3 * (scaleVec d 5 h₁ i - scaleVec d 5 h₂ i) := by
    simp only [subVec, scaleVec, ← fin7_mul_sub, times5_inverse_of_times3]
  rw [hmul, times3_bijects_cbar7_nbr_to_B0]
  exact hi

/-! ## Section 6: Kernel-Checked Concrete Examples & Mode Counts (`decide`/`rfl`) -/

/-- Exact `B_0` / `A_0` counts at `d = 1`: `|B_0^1| = 5`, `|A_0^1| = 2`. -/
theorem count_B0_d1 :
    sum7Int (fun c => if inB0Coord c then 1 else 0) = 5 := by decide

theorem count_A0_d1 :
    sum7Int (fun c => if inB0Coord c then 0 else 1) = 2 := by decide

/-- Exact `d = 2` mode counts: `|B_0^2| = 25`, `|A_0^2| = 24`. -/
theorem count_B0_d2 :
    sumVecInt 2 (fun χ => if inB0Bool 2 χ then 1 else 0) = 25 := by decide

theorem count_A0_d2 :
    sumVecInt 2 (fun χ => if inB0Bool 2 χ then 0 else 1) = 24 := by decide

/-- Exact `d = 3` mode counts: `|B_0^3| = 125`, `|A_0^3| = 218`. -/
theorem count_B0_d3 :
    sumVecInt 3 (fun χ => if inB0Bool 3 χ then 1 else 0) = 125 := by decide

theorem count_A0_d3 :
    sumVecInt 3 (fun χ => if inB0Bool 3 χ then 0 else 1) = 218 := by decide

/-- Helper: does `χ` lie in one of the 8 `B_0^3`-avoiding dual lines (signed permutations of `(1,2,3)`)? -/
def inSurvivingLinesD3 (a b c : Fin 7) : Bool :=
  (b == 2 * a && c == 3 * a) || (b == 2 * a && c == 4 * a) ||
  (b == 3 * a && c == 2 * a) || (b == 3 * a && c == 5 * a) ||
  (b == 4 * a && c == 2 * a) || (b == 4 * a && c == 5 * a) ||
  (b == 5 * a && c == 3 * a) || (b == 5 * a && c == 4 * a)

/-- Exact Galois classification of `Z_7^3 \ {0}` under `B_0^3`:
a nonzero vector `(a, b, c)` misses `Z_7^* · B_0^3` iff it lies on one of the 8 projective
lines spanned by signed permutations of `(1, 2, 3)` (48 surviving modes, 294 killed!). -/
theorem d3_galois_survives_iff_eight_lines :
    ∀ a b c : Fin 7,
      (∀ k : Fin 7, k ≠ 0 → !(inB0Coord (k * a) && inB0Coord (k * b) && inB0Coord (k * c)) = true) ↔
        (a ≠ 0 ∧ inSurvivingLinesD3 a b c = true) := by
  decide

/-- Explicit `d = 3` hyperplane indicator `{u ∈ Z_7^3 : u_0 + 2u_1 + 3u_2 = 0}`:
the FIRST dimension (`d = 3`) admitting a nonconstant integer-valued `B_0`-avoiding function! -/
def plane123Ind (u : Vec 3) : Int :=
  if u 0 + 2 * u 1 + 3 * u 2 = 0 then 1 else 0

theorem plane123Ind_is_ind (u : Vec 3) : plane123Ind u = 0 ∨ plane123Ind u = 1 := by
  simp only [plane123Ind]; split <;> simp

theorem plane123Ind_size : sumVecInt 3 plane123Ind = 49 := by decide

/-- Helper: counting solutions to `α*u₁ + β*u₂ = r` in `Z_7^2` when `(α, β) ≠ (0, 0)`. -/
private theorem linear_form_fiber_eq_7 :
    ∀ α β r : Fin 7, (α != 0 || β != 0) = true →
      sum7Int (fun u1 => sum7Int (fun u2 => if α * u1 + β * u2 = r then 1 else 0)) = 7 := by
  decide

private theorem sum7Int_eq_single (a : Fin 7) (f : Fin 7 → Int)
    (h : ∀ x : Fin 7, x ≠ a → f x = 0) :
    sum7Int f = f a := by
  rcases fin7_cases a with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · simp [sum7Int, h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 1 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 4 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 5 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 6 (by decide)]
  · simp [sum7Int, h 0 (by decide), h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide), h 5 (by decide)]

private theorem plane123_row_eq (a b c r u1 u2 : Fin 7) :
    sum7Int (fun u0 =>
      if a * u0 + (b * u1 + c * u2) = r
      then (if u0 + 2 * u1 + 3 * u2 = 0 then (1 : Int) else 0)
      else 0) =
    if (b - 2 * a) * u1 + (c - 3 * a) * u2 = r then 1 else 0 := by
  let u0Star : Fin 7 := -(2 * u1 + 3 * u2)
  rw [sum7Int_eq_single u0Star]
  · have hzero : u0Star + 2 * u1 + 3 * u2 = 0 := by
      have : ∀ x y : Fin 7, -(2 * x + 3 * y) + 2 * x + 3 * y = 0 := by decide
      exact this u1 u2
    have hdot : a * u0Star + (b * u1 + c * u2) = (b - 2 * a) * u1 + (c - 3 * a) * u2 := by
      have : ∀ a' b' c' x y : Fin 7,
          a' * (-(2 * x + 3 * y)) + (b' * x + c' * y) =
            (b' - 2 * a') * x + (c' - 3 * a') * y := by decide
      exact this a b c u1 u2
    rw [if_pos hzero, hdot]
  · intro u0 hne
    have hnz : u0 + 2 * u1 + 3 * u2 ≠ 0 := by
      intro hz; apply hne
      have : ∀ x y z : Fin 7, z + 2 * x + 3 * y = 0 → z = -(2 * x + 3 * y) := by decide
      exact this u1 u2 u0 hz
    simp [hnz]

/-- Reduction of `marginal 3 plane123Ind χ r` to the 2D linear form `(χ 1 - 2*χ 0)*u₁ + (χ 2 - 3*χ 0)*u₂ = r`. -/
private theorem plane123_marginal_eq (a b c r : Fin 7) :
    marginal 3 plane123Ind (vcons a (vcons b (vcons c (fun i => i.elim0)))) r =
      sum7Int (fun u1 => sum7Int (fun u2 =>
        if (b - 2 * a) * u1 + (c - 3 * a) * u2 = r then 1 else 0)) := by
  change sum7Int (fun u0 => sum7Int (fun u1 => sum7Int (fun u2 =>
      if a * u0 + (b * u1 + (c * u2 + 0)) = r
      then (if u0 + 2 * u1 + 3 * u2 = 0 then (1 : Int) else 0)
      else 0))) = _
  simp only [fin7_add_zero]
  have swap : ∀ F : Fin 7 → Fin 7 → Fin 7 → Int,
      sum7Int (fun x => sum7Int (fun y => sum7Int (fun z => F x y z))) =
      sum7Int (fun y => sum7Int (fun z => sum7Int (fun x => F x y z))) := by
    intro F; simp only [sum7Int]; omega
  rw [swap]
  congr 1; funext u1
  congr 1; funext u2
  exact plane123_row_eq a b c r u1 u2

/-- Any nonzero `χ ∈ B_0^3` is NOT a scalar multiple of `(1, 2, 3)`. -/
private theorem B0_d3_not_mult_123 :
    ∀ a b c : Fin 7,
      inB0Coord a = true → inB0Coord b = true → inB0Coord c = true →
      (a != 0 || b != 0 || c != 0) = true →
      ((b - 2 * a) != 0 || (c - 3 * a) != 0) = true := by
  decide

private theorem vec3_eta (χ : Vec 3) :
    χ = vcons (χ 0) (vcons (χ 1) (vcons (χ 2) (fun i => i.elim0))) := by
  funext i
  cases i using Fin.cases with
  | zero => rfl
  | succ j =>
      cases j using Fin.cases with
      | zero => rfl
      | succ k =>
          have hk : k = 0 := Subsingleton.elim _ _
          subst hk; rfl

/-- **Pure-kernel theorem: `plane123Ind` avoids `B_0^3 \ {0}` identically!** -/
theorem plane123Ind_avoidsB0 : avoidsB0 3 plane123Ind := by
  intro χ hB hne
  have hne_b : (χ 0 != 0 || χ 1 != 0 || χ 2 != 0) = true := by
    by_cases h0 : χ 0 = 0
    · by_cases h1 : χ 1 = 0
      · by_cases h2 : χ 2 = 0
        · exfalso; apply hne; funext i
          cases i using Fin.cases with
          | zero => exact h0
          | succ j =>
              cases j using Fin.cases with
              | zero => exact h1
              | succ k =>
                  have hk : k = 0 := Subsingleton.elim _ _
                  subst hk; exact h2
        · simp [h2]
      · simp [h1]
    · simp [h0]
  have hαβ := B0_d3_not_mult_123 (χ 0) (χ 1) (χ 2) (hB 0) (hB 1) (hB 2) hne_b
  rw [dftVecInt_zero_iff_balanced]
  intro r s
  rw [vec3_eta χ, plane123_marginal_eq, plane123_marginal_eq,
      linear_form_fiber_eq_7 _ _ r hαβ, linear_form_fiber_eq_7 _ _ s hαβ]

/-- Every `χ ∈ B_0^3 \ {0}` hyperplane marginal of `plane123Ind` equals `7` exactly. -/
theorem plane123Ind_B0_marginals_eq_seven (χ : Vec 3) (hB : inB0 3 χ) (hne : χ ≠ zeroVec 3)
    (r : Fin 7) :
    marginal 3 plane123Ind χ r = 7 := by
  have h := seven_mul_marginal_eq_total_of_dft_zero 3 plane123Ind χ
    (plane123Ind_avoidsB0 χ hB hne) r
  rw [plane123Ind_size] at h
  omega

/-- Exact Parseval check on `plane123Ind`: `49² + ∑_{χ ∈ A_0^3} |f̂(χ)|² = 343 · 49 = 16807`,
so `∑_{χ ∈ A_0^3} |f̂(χ)|² = 14406` identically in `Z[ζ_7]`. -/
theorem plane123Ind_parseval_exact :
    sumVec 3 (fun χ => if inB0Bool 3 χ then 0 else absSq (dftVecInt 3 plane123Ind χ)) =
      embed 14406 := by
  have hp := parseval_avoidsB0_ind 3 plane123Ind plane123Ind_is_ind plane123Ind_avoidsB0
  rw [plane123Ind_size] at hp
  have h2401 : embed ((49 : Int) * 49) = embed 2401 := rfl
  have h16807 : embed (pow7Int 3 * (49 : Int)) = embed 16807 := rfl
  rw [h2401, h16807] at hp
  calc sumVec 3 (fun χ => if inB0Bool 3 χ then 0 else absSq (dftVecInt 3 plane123Ind χ))
      = (-embed 2401 + embed 2401) +
          sumVec 3 (fun χ => if inB0Bool 3 χ then 0 else absSq (dftVecInt 3 plane123Ind χ)) := by
          rw [neg_add_cancel, zero_add]
    _ = -embed 2401 + (embed 2401 +
          sumVec 3 (fun χ => if inB0Bool 3 χ then 0 else absSq (dftVecInt 3 plane123Ind χ))) := by
          rw [add_assoc]
    _ = -embed 2401 + embed 16807 := by rw [hp]
    _ = embed 14406 := by decide

end DiscreteParsevalZ7

/-! ## Axiom Audit -/
#print axioms DiscreteParsevalZ7.Z7Ring.mul_assoc
#print axioms DiscreteParsevalZ7.Z7Ring.conj_mul
#print axioms DiscreteParsevalZ7.char_orthog_1d
#print axioms DiscreteParsevalZ7.char_orthog_pair_1d
#print axioms DiscreteParsevalZ7.dual_orthog_1d
#print axioms DiscreteParsevalZ7.dft7_inv
#print axioms DiscreteParsevalZ7.plancherel_1d
#print axioms DiscreteParsevalZ7.parseval_1d
#print axioms DiscreteParsevalZ7.parseval_1d_int
#print axioms DiscreteParsevalZ7.dft7_conv
#print axioms DiscreteParsevalZ7.dft7Int_eq_zero_iff_balanced
#print axioms DiscreteParsevalZ7.galois_closure_1d
#print axioms DiscreteParsevalZ7.char_orthog_nd
#print axioms DiscreteParsevalZ7.dual_orthog_nd
#print axioms DiscreteParsevalZ7.dftVec_inv
#print axioms DiscreteParsevalZ7.plancherel_nd
#print axioms DiscreteParsevalZ7.parseval_nd
#print axioms DiscreteParsevalZ7.parseval_nd_int
#print axioms DiscreteParsevalZ7.wiener_khinchin_nd
#print axioms DiscreteParsevalZ7.wiener_khinchin_nd_int
#print axioms DiscreteParsevalZ7.dftVecInt_zero_iff_balanced
#print axioms DiscreteParsevalZ7.seven_mul_marginal_eq_total_of_dft_zero
#print axioms DiscreteParsevalZ7.seven_dvd_total_of_dft_zero
#print axioms DiscreteParsevalZ7.galois_closure_dftVecInt_zero
#print axioms DiscreteParsevalZ7.const_of_all_nonzero_dft_zero
#print axioms DiscreteParsevalZ7.avoidsB0_iff_all_B0_marginals_balanced
#print axioms DiscreteParsevalZ7.avoidsB0_coord_slice_balanced
#print axioms DiscreteParsevalZ7.seven_mul_coordSlice_eq_total
#print axioms DiscreteParsevalZ7.seven_dvd_total_of_avoidsB0
#print axioms DiscreteParsevalZ7.avoidsB0_implies_galois_closure_zero
#print axioms DiscreteParsevalZ7.avoidsB0_d1_const
#print axioms DiscreteParsevalZ7.avoidsB0_d2_const
#print axioms DiscreteParsevalZ7.d3_galois_survives_iff_eight_lines
#print axioms DiscreteParsevalZ7.parseval_avoidsB0
#print axioms DiscreteParsevalZ7.parseval_avoidsB0_ind
#print axioms DiscreteParsevalZ7.times3_bijects_cbar7_nbr_to_B0
#print axioms DiscreteParsevalZ7.b0_avoiding_diff_is_cbar7_nonadj
#print axioms DiscreteParsevalZ7.plane123Ind_avoidsB0
#print axioms DiscreteParsevalZ7.plane123Ind_B0_marginals_eq_seven
#print axioms DiscreteParsevalZ7.plane123Ind_parseval_exact
