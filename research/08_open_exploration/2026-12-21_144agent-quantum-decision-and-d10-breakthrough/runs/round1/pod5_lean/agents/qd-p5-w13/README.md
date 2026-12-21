# qd-p5-w13 — exact rational matrix algebra core (Lean 4.32.2, `Init` only)

Worker `qd-p5-w13` of Pod 5 (Round 1), rational-Farkas-verifier track.
Timeline parent: `qd-pod5`; plan owner session-3b6fb96d-2f6f-4999-950e-e571dcf31be5;
tree `tree-a7e8c2de89848c9d`.

| Field | Value |
| :--- | :--- |
| Agent dir | `runs/round1/pod5_lean/agents/qd-p5-w13/` |
| Primary module | `qd-p5-w13.lean` (standalone, `import Init` + `import Init.Omega`) |
| Namespace | `Pod5` |
| Status | proved (Lean) — algebra core only, **not** an m=11 Farkas certificate |
| Lean | 4.32.2 (`/opt/homebrew/bin/lean`, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`) |
| Compile | exit 0, no errors, no warnings (128 `#print axioms` lines) |
| Exported declarations | 128 theorems/lemmas, each `#print axioms`-audited; 29 defs/abbrevs |
| Axiom union | `{propext, Classical.choice, Quot.sound}` — subset of allowed set |
| Static scan | 0 forbidden tokens, 0 `#eval`, 0 `sorry`/`admit`/`axiom`; imports Init-only |
| Strict verifier v1.1.0 | `ok: true`, `accepted_as_certificate: 1`, 539 checks, 0 failures (`--rerun-lean`) |

## 1. What this delivers

An exact rational matrix/vector algebra over Lean core's `Rat`, with all basic
laws needed by a rational PSD/Cholesky Farkas verifier:

- finite sums `p5Rsum n f = ∑_{i : Fin n} f i` with linearity, Fubini and
  delta-index laws;
- vectors (`p5Vec n = Fin n → Rat`) with zero/add/scalar/neg/sub, dot product
  `p5Dot` with full bilinearity and `p5Dot x x ≥ 0`;
- matrices (`p5Mat m n = Fin m → Fin n → Rat`) with zero, addition, scalar
  multiplication, negation, subtraction, identity `p5MOne`, transpose;
- matrix multiplication `p5MMul`, matrix–vector multiplication `p5MulVec`,
  row/column extraction `p5Row`/`p5Col`;
- bilinear form `p5Bilin A x y = xᵀ A y` and quadratic form
  `p5QuadForm A x = xᵀ A x`;
- sum of entries `p5SumEntries`, all-ones vector `p5Ones`, trace `p5Trace`;
- symmetry predicate `p5IsSymm`, diagonal matrices `p5Diag`, weighted Gram
  (LDLᵀ) forms `Lᵀ D L`;
- two concrete kernel-computation sanity theorems (`p5Sanity_quadForm`,
  `p5Sanity_gram_num`) proved by `decide`.

Key requested identities (exact names):

| Requested law | Theorem |
| :--- | :--- |
| transpose involutive | `p5Transpose_involutive` |
| matrix mul associativity | `p5MMul_assoc` |
| matrix mul distributivity | `p5MAdd_mul`, `p5MMul_add`, `p5MSmul_mul`, `p5MMul_smul` |
| transpose of product | `p5Transpose_mul` |
| `xᵀ Aᵀ y = yᵀ A x` | `p5Bilin_transpose` |
| bilinear form linearity | `p5Bilin_add_left`, `p5Bilin_add_right`, `p5Bilin_smul_left`, `p5Bilin_smul_right`, `p5Bilin_add_mat_left`, `p5Bilin_smul_mat_left` |
| `(A+B)` quadratic form additivity | `p5QuadForm_add_mat` |
| Gram / sum of squares | `p5QuadForm_gram`, `p5QuadForm_gram_nonneg` |
| weighted Gram / LDLᵀ PSD | `p5QuadForm_ldl`, `p5QuadForm_ldl_expand`, `p5QuadForm_ldl_nonneg`, `p5IsSymm_ldl` |

## 2. Exact `Rat` facts in Lean 4.32.2 (important for w14–w23)

- `import Init` provides `Rat`, literals/numerals, `Add`/`Mul`/`Neg`/`Sub`/
  `Inv`/`Div`, `DecidableEq`, decidable `<`/`≤`, and the `Rat.*` lemma library
  (`Init.Data.Rat.Lemmas`). All of these work without Mathlib/Std.
- **`Rat.mul`, `Rat.inv`, `Rat.sub`, `Rat.ofScientific` are `@[irreducible]`**,
  and `Rat.add` reduces only through `Nat.gcd`/`dite`. Consequently plain
  `decide` does **not** reduce `(2 : Rat) * 3 = 6` or `(1/2 + 1/3 : Rat) = 5/6`,
  and `rfl` fails on them too. Kernel computation works by first rewriting with
  the `*_def'` lemmas, then `decide`:
  - for integers: `simp only [Rat.mul_def', Rat.add_def']` then `decide`;
  - with fractions/division: additionally use `Rat.div_def`, `Rat.inv_def`
    (and `Rat.sub_def'` when subtraction appears), then `decide`.
  Probed working in 4.32.2, e.g.
  `example : (1/2 : Rat) * (2/3 : Rat) = 1/3 := by simp only [Rat.div_def, Rat.mul_def', Rat.inv_def]; decide`.
  `p5Sanity_quadForm` and `p5Sanity_gram_num` demonstrate this on matrix code:
  ```lean
  theorem p5Sanity_quadForm :
      p5QuadForm (p5Mat2 1 2 3 4) (p5Vec2 1 1) = 10 := by
    simp only [p5QuadForm, p5Dot, p5MulVec, p5Rsum, p5Mat2, p5Vec2,
      Rat.mul_def', Rat.add_def']
    decide
  ```
- `Init` has **no `ring` tactic**. Build rational equalities from
  `Rat.add_assoc`, `Rat.add_comm`, `Rat.add_left_comm`, `Rat.mul_assoc`,
  `Rat.mul_comm`, `Rat.mul_add`, `Rat.add_mul`, `Rat.neg_mul`, `Rat.mul_neg`,
  `Rat.neg_add`, `Rat.add_neg_cancel`, `Rat.neg_add_cancel`, `Rat.sub_eq_add_neg`,
  `Rat.neg_neg`, `Rat.mul_one`, `Rat.one_mul`, `Rat.mul_zero`, `Rat.zero_mul`,
  `Rat.mul_nonneg`, `Rat.add_nonneg`, `Rat.neg_le_neg`, `Rat.natCast_add`.
- Missing from core `Rat` and supplied here:
  `p5Rat_mul_left_comm : a * (b * c) = b * (a * c)`,
  `p5Rat_mul_rotate : a * (b * c) = c * (b * a)`,
  `p5Rat_mul_self_nonneg : 0 ≤ a * a`.
- `Rat.add_left_comm` exists in core; `Rat.mul_left_comm` does **not**.
  `simp only [Rat.add_assoc, Rat.add_left_comm, Rat.add_comm]` closes
  addition-only AC goals. For multiplication use the two helpers above
  (or rewrite `Rat.mul_assoc`/`Rat.mul_comm` manually).
- Matrix equality is proved by `funext i j`; the definitions are plain
  functions so `rfl` closes definitional equalities (e.g. `p5MMul_entry`,
  `p5Row_transpose`, `p5MulVec_eq_dot_row`, `p5Trace_transpose`).

## 3. Exact API (all names in `namespace Pod5`)

### 3.1 Definitions and abbreviations

```lean
-- finite sum over Fin n, recursive on n splitting off Fin.last
def p5Rsum : (n : Nat) → (Fin n → Rat) → Rat
--   p5Rsum 0 _ = 0
--   p5Rsum (n+1) f = p5Rsum n (fun i => f i.castSucc) + f (Fin.last n)

-- vectors and (vector) algebra
abbrev p5Vec (n : Nat) := Fin n → Rat
def p5VZero (n : Nat) : p5Vec n
def p5VAdd {n : Nat} (x y : p5Vec n) : p5Vec n
def p5VSmul {n : Nat} (c : Rat) (x : p5Vec n) : p5Vec n
def p5VNeg {n : Nat} (x : p5Vec n) : p5Vec n
def p5VSub {n : Nat} (x y : p5Vec n) : p5Vec n
def p5Dot {n : Nat} (x y : p5Vec n) : Rat          -- ∑ i, x i * y i

-- matrices and basic algebra
abbrev p5Mat (m n : Nat) := Fin m → Fin n → Rat
def p5MZero (m n : Nat) : p5Mat m n
def p5MAdd {m n : Nat} (A B : p5Mat m n) : p5Mat m n
def p5MSmul {m n : Nat} (c : Rat) (A : p5Mat m n) : p5Mat m n
def p5MNeg {m n : Nat} (A : p5Mat m n) : p5Mat m n
def p5MSub {m n : Nat} (A B : p5Mat m n) : p5Mat m n
def p5MOne (n : Nat) : p5Mat n n                    -- fun i j => if i = j then 1 else 0
def p5Transpose {m n : Nat} (A : p5Mat m n) : p5Mat n m  -- fun j i => A i j

-- multiplication
def p5MMul {m n k : Nat} (A : p5Mat m n) (B : p5Mat n k) : p5Mat m k
--   (p5MMul A B) i l = p5Rsum n (fun j => A i j * B j l)
def p5MulVec {m n : Nat} (A : p5Mat m n) (x : p5Vec n) : p5Vec m
--   p5MulVec A x i = p5Rsum n (fun j => A i j * x j)

-- rows / columns
def p5Row {m n : Nat} (A : p5Mat m n) (i : Fin m) : p5Vec n   -- fun j => A i j
def p5Col {m n : Nat} (A : p5Mat m n) (j : Fin n) : p5Vec m   -- fun i => A i j

-- forms
def p5Bilin {m n : Nat} (A : p5Mat m n) (x : p5Vec m) (y : p5Vec n) : Rat
--   p5Bilin A x y = p5Dot x (p5MulVec A y)
def p5QuadForm {n : Nat} (A : p5Mat n n) (x : p5Vec n) : Rat
--   p5QuadForm A x = p5Dot x (p5MulVec A x)

-- symmetry, diagonals
def p5IsSymm {n : Nat} (A : p5Mat n n) : Prop      -- p5Transpose A = A
def p5Diag {n : Nat} (d : p5Vec n) : p5Mat n n     -- fun i j => if i = j then d i else 0

-- all-ones vector, sum of entries, trace
def p5Ones (n : Nat) : p5Vec n
def p5SumEntries {m n : Nat} (A : p5Mat m n) : Rat  -- ∑ i, ∑ j, A i j
def p5Trace {n : Nat} (A : p5Mat n n) : Rat         -- ∑ i, A i i

-- concrete 2x2 / 2-vector constructors used by sanity checks
def p5Mat2 (a b c d : Rat) : p5Mat 2 2
def p5Vec2 (a b : Rat) : p5Vec 2
```

### 3.2 Finite-sum lemmas (`p5Rsum`)

```lean
theorem p5Rsum_zero (n : Nat) : p5Rsum n (fun _ => 0) = 0
theorem p5Rsum_congr {n} {f g : Fin n → Rat} (h : ∀ i, f i = g i) : p5Rsum n f = p5Rsum n g
theorem p5Rsum_add {n} (f g : Fin n → Rat) : p5Rsum n (fun i => f i + g i) = p5Rsum n f + p5Rsum n g
theorem p5Rsum_neg {n} (f : Fin n → Rat) : p5Rsum n (fun i => - f i) = - p5Rsum n f
theorem p5Rsum_sub {n} (f g : Fin n → Rat) : p5Rsum n (fun i => f i - g i) = p5Rsum n f - p5Rsum n g
theorem p5Rsum_mul_left {n} (c : Rat) (f : Fin n → Rat) : p5Rsum n (fun i => c * f i) = c * p5Rsum n f
theorem p5Rsum_mul_right {n} (f : Fin n → Rat) (c : Rat) : p5Rsum n (fun i => f i * c) = p5Rsum n f * c
theorem p5Rsum_swap (m n : Nat) (f : Fin m → Fin n → Rat) :
    p5Rsum m (fun i => p5Rsum n (f i)) = p5Rsum n (fun j => p5Rsum m (fun i => f i j))
theorem p5Rsum_ite_eq (n : Nat) (i : Fin n) (x : Rat) :
    p5Rsum n (fun j => if j = i then x else 0) = x
theorem p5Rsum_ite_apply {n} (i : Fin n) (f : Fin n → Rat) :
    p5Rsum n (fun j => if j = i then f j else 0) = f i
theorem p5Rsum_one (n : Nat) : p5Rsum n (fun _ => (1 : Rat)) = (n : Rat)
theorem p5Rsum_nonneg {n} {f : Fin n → Rat} (h : ∀ i, 0 ≤ f i) : 0 ≤ p5Rsum n f
theorem p5Rat_mul_self_nonneg (a : Rat) : 0 ≤ a * a
```

### 3.3 Vector algebra

```lean
theorem p5VAdd_comm {n} (x y : p5Vec n) : p5VAdd x y = p5VAdd y x
theorem p5VAdd_assoc {n} (x y z : p5Vec n) : p5VAdd (p5VAdd x y) z = p5VAdd x (p5VAdd y z)
theorem p5VZero_add {n} (x : p5Vec n) : p5VAdd (p5VZero n) x = x
theorem p5VAdd_zero {n} (x : p5Vec n) : p5VAdd x (p5VZero n) = x
theorem p5VNeg_add_cancel {n} (x : p5Vec n) : p5VAdd (p5VNeg x) x = p5VZero n
theorem p5VAdd_neg_cancel {n} (x : p5Vec n) : p5VAdd x (p5VNeg x) = p5VZero n
theorem p5VSub_eq_add_neg {n} (x y : p5Vec n) : p5VSub x y = p5VAdd x (p5VNeg y)
theorem p5VSmul_add {n} (c : Rat) (x y : p5Vec n) :
    p5VSmul c (p5VAdd x y) = p5VAdd (p5VSmul c x) (p5VSmul c y)
theorem p5VAdd_smul {n} (c d : Rat) (x : p5Vec n) :
    p5VSmul (c + d) x = p5VAdd (p5VSmul c x) (p5VSmul d x)
theorem p5VSmul_smul {n} (c d : Rat) (x : p5Vec n) :
    p5VSmul c (p5VSmul d x) = p5VSmul (c * d) x
theorem p5VSmul_one {n} (x : p5Vec n) : p5VSmul 1 x = x
theorem p5VSmul_zero {n} (c : Rat) : p5VSmul c (p5VZero n) = p5VZero n
theorem p5VNeg_eq_smul {n} (x : p5Vec n) : p5VNeg x = p5VSmul (-1) x
```

### 3.4 Dot product

```lean
theorem p5Dot_comm {n} (x y : p5Vec n) : p5Dot x y = p5Dot y x
theorem p5Dot_add_left {n} (x x' y : p5Vec n) :
    p5Dot (p5VAdd x x') y = p5Dot x y + p5Dot x' y
theorem p5Dot_add_right {n} (x y y' : p5Vec n) :
    p5Dot x (p5VAdd y y') = p5Dot x y + p5Dot x y'
theorem p5Dot_smul_left {n} (c : Rat) (x y : p5Vec n) :
    p5Dot (p5VSmul c x) y = c * p5Dot x y
theorem p5Dot_smul_right {n} (c : Rat) (x y : p5Vec n) :
    p5Dot x (p5VSmul c y) = c * p5Dot x y
theorem p5Dot_zero_left {n} (y : p5Vec n) : p5Dot (p5VZero n) y = 0
theorem p5Dot_zero_right {n} (x : p5Vec n) : p5Dot x (p5VZero n) = 0
theorem p5Dot_neg_left {n} (x y : p5Vec n) : p5Dot (p5VNeg x) y = - p5Dot x y
theorem p5Dot_neg_right {n} (x y : p5Vec n) : p5Dot x (p5VNeg y) = - p5Dot x y
theorem p5Dot_self_nonneg {n} (x : p5Vec n) : 0 ≤ p5Dot x x
```

### 3.5 Matrix addition, scalar multiplication, zero, identity

```lean
theorem p5MAdd_comm {m n} (A B : p5Mat m n) : p5MAdd A B = p5MAdd B A
theorem p5MAdd_assoc {m n} (A B C : p5Mat m n) :
    p5MAdd (p5MAdd A B) C = p5MAdd A (p5MAdd B C)
theorem p5MZero_add {m n} (A : p5Mat m n) : p5MAdd (p5MZero m n) A = A
theorem p5MAdd_zero {m n} (A : p5Mat m n) : p5MAdd A (p5MZero m n) = A
theorem p5MNeg_add_cancel {m n} (A : p5Mat m n) : p5MAdd (p5MNeg A) A = p5MZero m n
theorem p5MAdd_neg_cancel {m n} (A : p5Mat m n) : p5MAdd A (p5MNeg A) = p5MZero m n
theorem p5MSub_eq_add_neg {m n} (A B : p5Mat m n) : p5MSub A B = p5MAdd A (p5MNeg B)
theorem p5MSmul_add {m n} (c : Rat) (A B : p5Mat m n) :
    p5MSmul c (p5MAdd A B) = p5MAdd (p5MSmul c A) (p5MSmul c B)
theorem p5MAdd_smul {m n} (c d : Rat) (A : p5Mat m n) :
    p5MSmul (c + d) A = p5MAdd (p5MSmul c A) (p5MSmul d A)
theorem p5MSmul_smul {m n} (c d : Rat) (A : p5Mat m n) :
    p5MSmul c (p5MSmul d A) = p5MSmul (c * d) A
theorem p5MSmul_one {m n} (A : p5Mat m n) : p5MSmul 1 A = A
theorem p5MSmul_zero {m n} (c : Rat) : p5MSmul c (p5MZero m n) = p5MZero m n
theorem p5MSmul_neg {m n} (c : Rat) (A : p5Mat m n) :
    p5MSmul c (p5MNeg A) = p5MNeg (p5MSmul c A)
theorem p5MNeg_eq_smul {m n} (A : p5Mat m n) : p5MNeg A = p5MSmul (-1) A
```

### 3.6 Transpose

```lean
theorem p5Transpose_involutive {m n} (A : p5Mat m n) : p5Transpose (p5Transpose A) = A
theorem p5Transpose_add {m n} (A B : p5Mat m n) :
    p5Transpose (p5MAdd A B) = p5MAdd (p5Transpose A) (p5Transpose B)
theorem p5Transpose_smul {m n} (c : Rat) (A : p5Mat m n) :
    p5Transpose (p5MSmul c A) = p5MSmul c (p5Transpose A)
theorem p5Transpose_neg {m n} (A : p5Mat m n) :
    p5Transpose (p5MNeg A) = p5MNeg (p5Transpose A)
theorem p5Transpose_zero (m n : Nat) : p5Transpose (p5MZero m n) = p5MZero n m
theorem p5Transpose_one (n : Nat) : p5Transpose (p5MOne n) = p5MOne n
```

### 3.7 Matrix multiplication and matrix–vector multiplication

```lean
theorem p5Rat_mul_rotate (a b c : Rat) : a * (b * c) = c * (b * a)
theorem p5MMul_assoc {m n k l} (A : p5Mat m n) (B : p5Mat n k) (C : p5Mat k l) :
    p5MMul (p5MMul A B) C = p5MMul A (p5MMul B C)
theorem p5MAdd_mul {m n k} (A B : p5Mat m n) (C : p5Mat n k) :
    p5MMul (p5MAdd A B) C = p5MAdd (p5MMul A C) (p5MMul B C)
theorem p5MMul_add {m n k} (A : p5Mat m n) (B C : p5Mat n k) :
    p5MMul A (p5MAdd B C) = p5MAdd (p5MMul A B) (p5MMul A C)
theorem p5MSmul_mul {m n k} (c : Rat) (A : p5Mat m n) (B : p5Mat n k) :
    p5MMul (p5MSmul c A) B = p5MSmul c (p5MMul A B)
theorem p5MMul_smul {m n k} (A : p5Mat m n) (c : Rat) (B : p5Mat n k) :
    p5MMul A (p5MSmul c B) = p5MSmul c (p5MMul A B)
theorem p5Transpose_mul {m n k} (A : p5Mat m n) (B : p5Mat n k) :
    p5Transpose (p5MMul A B) = p5MMul (p5Transpose B) (p5Transpose A)
theorem p5MMul_zero_left {m n k} (B : p5Mat n k) :
    p5MMul (p5MZero m n) B = p5MZero m k
theorem p5MMul_zero_right {m n k} (A : p5Mat m n) :
    p5MMul A (p5MZero n k) = p5MZero m k
theorem p5MMul_one_left {m n} (A : p5Mat m n) : p5MMul (p5MOne m) A = A
theorem p5MMul_one_right {m n} (A : p5Mat m n) : p5MMul A (p5MOne n) = A

theorem p5MulVec_add {m n} (A : p5Mat m n) (x y : p5Vec n) :
    p5MulVec A (p5VAdd x y) = p5VAdd (p5MulVec A x) (p5MulVec A y)
theorem p5MulVec_smul {m n} (A : p5Mat m n) (c : Rat) (x : p5Vec n) :
    p5MulVec A (p5VSmul c x) = p5VSmul c (p5MulVec A x)
theorem p5MulVec_zero {m n} (A : p5Mat m n) : p5MulVec A (p5VZero n) = p5VZero m
theorem p5MulVec_zero_mat {m n} (x : p5Vec n) :
    p5MulVec (p5MZero m n) x = p5VZero m
theorem p5MulVec_add_mat {m n} (A B : p5Mat m n) (x : p5Vec n) :
    p5MulVec (p5MAdd A B) x = p5VAdd (p5MulVec A x) (p5MulVec B x)
theorem p5MulVec_smul_mat {m n} (c : Rat) (A : p5Mat m n) (x : p5Vec n) :
    p5MulVec (p5MSmul c A) x = p5VSmul c (p5MulVec A x)
theorem p5MulVec_one {n} (x : p5Vec n) : p5MulVec (p5MOne n) x = x
theorem p5MulVec_mul {m n k} (A : p5Mat m n) (B : p5Mat n k) (x : p5Vec k) :
    p5MulVec (p5MMul A B) x = p5MulVec A (p5MulVec B x)
```

### 3.8 Rows and columns

```lean
theorem p5Row_transpose {m n} (A : p5Mat m n) (j : Fin n) :
    p5Row (p5Transpose A) j = p5Col A j            -- rfl
theorem p5Col_transpose {m n} (A : p5Mat m n) (i : Fin m) :
    p5Col (p5Transpose A) i = p5Row A i            -- rfl
theorem p5Row_add {m n} (A B : p5Mat m n) (i : Fin m) :
    p5Row (p5MAdd A B) i = p5VAdd (p5Row A i) (p5Row B i)
theorem p5Col_add {m n} (A B : p5Mat m n) (j : Fin n) :
    p5Col (p5MAdd A B) j = p5VAdd (p5Col A j) (p5Col B j)
theorem p5Row_smul {m n} (c : Rat) (A : p5Mat m n) (i : Fin m) :
    p5Row (p5MSmul c A) i = p5VSmul c (p5Row A i)
theorem p5Col_smul {m n} (c : Rat) (A : p5Mat m n) (j : Fin n) :
    p5Col (p5MSmul c A) j = p5VSmul c (p5Col A j)
theorem p5MulVec_eq_dot_row {m n} (A : p5Mat m n) (x : p5Vec n) (i : Fin m) :
    p5MulVec A x i = p5Dot (p5Row A i) x      -- rfl
theorem p5MulVec_transpose_eq_dot_col {m n} (A : p5Mat m n) (x : p5Vec m) (j : Fin n) :
    p5MulVec (p5Transpose A) x j = p5Dot x (p5Col A j)
theorem p5MMul_entry {m n k} (A : p5Mat m n) (B : p5Mat n k) (i : Fin m) (l : Fin k) :
    p5MMul A B i l = p5Dot (p5Row A i) (p5Col B l)   -- rfl
```

### 3.9 Bilinear and quadratic forms

```lean
theorem p5Bilin_zero_left {m n} (A : p5Mat m n) (y : p5Vec n) :
    p5Bilin A (p5VZero m) y = 0
theorem p5Bilin_zero_right {m n} (A : p5Mat m n) (x : p5Vec m) :
    p5Bilin A x (p5VZero n) = 0
theorem p5Bilin_add_left {m n} (A : p5Mat m n) (x x' : p5Vec m) (y : p5Vec n) :
    p5Bilin A (p5VAdd x x') y = p5Bilin A x y + p5Bilin A x' y
theorem p5Bilin_add_right {m n} (A : p5Mat m n) (x : p5Vec m) (y y' : p5Vec n) :
    p5Bilin A x (p5VAdd y y') = p5Bilin A x y + p5Bilin A x y'
theorem p5Bilin_smul_left {m n} (A : p5Mat m n) (c : Rat) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin A (p5VSmul c x) y = c * p5Bilin A x y
theorem p5Bilin_smul_right {m n} (A : p5Mat m n) (c : Rat) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin A x (p5VSmul c y) = c * p5Bilin A x y
theorem p5Bilin_add_mat_left {m n} (A B : p5Mat m n) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin (p5MAdd A B) x y = p5Bilin A x y + p5Bilin B x y
theorem p5Bilin_smul_mat_left {m n} (c : Rat) (A : p5Mat m n) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin (p5MSmul c A) x y = c * p5Bilin A x y
theorem p5Bilin_transpose {m n} (A : p5Mat m n) (x : p5Vec n) (y : p5Vec m) :
    p5Bilin (p5Transpose A) x y = p5Bilin A y x

theorem p5QuadForm_add_mat {n} (A B : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MAdd A B) x = p5QuadForm A x + p5QuadForm B x
theorem p5QuadForm_smul_mat {n} (c : Rat) (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MSmul c A) x = c * p5QuadForm A x
theorem p5QuadForm_zero_mat {n} (x : p5Vec n) :
    p5QuadForm (p5MZero n n) x = 0
theorem p5QuadForm_neg_mat {n} (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MNeg A) x = - p5QuadForm A x
theorem p5QuadForm_sub_mat {n} (A B : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MSub A B) x = p5QuadForm A x - p5QuadForm B x
theorem p5QuadForm_transpose {n} (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5Transpose A) x = p5QuadForm A x

-- Gram / sum-of-squares
theorem p5QuadForm_gram {m n} (B : p5Mat m n) (x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose B) B) x
      = p5Rsum m (fun i => p5MulVec B x i * p5MulVec B x i)
theorem p5QuadForm_gram_nonneg {m n} (B : p5Mat m n) (x : p5Vec n) :
    0 ≤ p5QuadForm (p5MMul (p5Transpose B) B) x
```

### 3.10 Diagonal matrices, weighted Gram (LDLᵀ), symmetry

```lean
theorem p5Rat_mul_left_comm (a b c : Rat) : a * (b * c) = b * (a * c)
theorem p5Diag_symm {n} (d : p5Vec n) : p5IsSymm (p5Diag d)
theorem p5MulVec_diag {n} (d x : p5Vec n) (i : Fin n) :
    p5MulVec (p5Diag d) x i = d i * x i
theorem p5QuadForm_diag {n} (d x : p5Vec n) :
    p5QuadForm (p5Diag d) x = p5Rsum n (fun i => d i * (x i * x i))
theorem p5QuadForm_diag_nonneg {n} (d x : p5Vec n) (hd : ∀ i, 0 ≤ d i) :
    0 ≤ p5QuadForm (p5Diag d) x
theorem p5QuadForm_ldl {n} (L : p5Mat n n) (d x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x
      = p5QuadForm (p5Diag d) (p5MulVec L x)
theorem p5QuadForm_ldl_expand {n} (L : p5Mat n n) (d x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x
      = p5Rsum n (fun i => d i * (p5MulVec L x i * p5MulVec L x i))
theorem p5QuadForm_ldl_nonneg {n} (L : p5Mat n n) (d x : p5Vec n)
    (hd : ∀ i, 0 ≤ d i) :
    0 ≤ p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x
theorem p5IsSymm_ldl {n} (L : p5Mat n n) (d : p5Vec n) :
    p5IsSymm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L))
theorem p5IsSymm_iff {n} (A : p5Mat n n) : p5IsSymm A ↔ ∀ i j, A i j = A j i
```

### 3.11 Sum of entries and trace

```lean
theorem p5SumEntries_zero (m n : Nat) : p5SumEntries (p5MZero m n) = 0
theorem p5SumEntries_add {m n} (A B : p5Mat m n) :
    p5SumEntries (p5MAdd A B) = p5SumEntries A + p5SumEntries B
theorem p5SumEntries_smul {m n} (c : Rat) (A : p5Mat m n) :
    p5SumEntries (p5MSmul c A) = c * p5SumEntries A
theorem p5SumEntries_neg {m n} (A : p5Mat m n) :
    p5SumEntries (p5MNeg A) = - p5SumEntries A
theorem p5SumEntries_transpose {m n} (A : p5Mat m n) :
    p5SumEntries (p5Transpose A) = p5SumEntries A
theorem p5SumEntries_eq_sum_cols {m n} (A : p5Mat m n) :
    p5SumEntries A = p5Rsum n (fun j => p5Rsum m (fun i => A i j))
theorem p5SumEntries_eq_dot_ones {m n} (A : p5Mat m n) :
    p5SumEntries A = p5Dot (p5Ones m) (p5MulVec A (p5Ones n))

theorem p5Trace_transpose {n} (A : p5Mat n n) : p5Trace (p5Transpose A) = p5Trace A
theorem p5Trace_add {n} (A B : p5Mat n n) : p5Trace (p5MAdd A B) = p5Trace A + p5Trace B
theorem p5Trace_smul {n} (c : Rat) (A : p5Mat n n) : p5Trace (p5MSmul c A) = c * p5Trace A
theorem p5Trace_neg {n} (A : p5Mat n n) : p5Trace (p5MNeg A) = - p5Trace A
theorem p5Trace_zero (n : Nat) : p5Trace (p5MZero n n) = 0
theorem p5Trace_one (n : Nat) : p5Trace (p5MOne n) = (n : Rat)
theorem p5Trace_mul_comm {m n} (A : p5Mat m n) (B : p5Mat n m) :
    p5Trace (p5MMul A B) = p5Trace (p5MMul B A)
theorem p5Trace_gram {m n} (B : p5Mat m n) :
    p5Trace (p5MMul (p5Transpose B) B)
      = p5Rsum m (fun i => p5Rsum n (fun j => B i j * B i j))
```

### 3.12 Concrete kernel-computation sanity theorems

```lean
theorem p5Sanity_quadForm :
    p5QuadForm (p5Mat2 1 2 3 4) (p5Vec2 1 1) = 10
theorem p5Sanity_gram_num :
    p5QuadForm (p5MMul (p5Transpose (p5Mat2 1 2 3 4)) (p5Mat2 1 2 3 4))
        (p5Vec2 1 1) = 58
```

Both are closed by unfolding the effective definitions and
`simp only [Rat.mul_def', Rat.add_def']` followed by `decide` (kernel
reduction, no `#eval`, no `native_decide`). This confirms the whole
`p5Rsum → p5MulVec → p5MMul → p5QuadForm` stack computes inside the kernel.

## 4. How w14–w23 should use this core

**Import rule.** Manifest-listed Lean files may only `import Init` /
`Init.<Module>`, so a later module cannot `import qd-p5-w13`. Copy the
definitions and the lemmas you need verbatim from `qd-p5-w13.lean` into your
own standalone module (keep the `Pod5` namespace or rename consistently), then
`#print axioms` your own exported statements. Every lemma here is axiom-clean
within the allowed set.

**PSD via Gram factorization `Y = Bᵀ B`.**
`p5QuadForm_gram` gives `xᵀ Y x = ∑ᵢ (B x)ᵢ²` and `p5QuadForm_gram_nonneg`
gives `0 ≤ xᵀ Y x` for all rational (indeed all) `x`. A rational Cholesky
factor `Y = Bᵀ B` therefore immediately certifies PSD; no floating point or
eigenvalue argument is needed.

**PSD via rational LDLᵀ `Y = Lᵀ D L` (no square roots).**
With `D = p5Diag d` and `∀ i, 0 ≤ d i`,
- `p5QuadForm_ldl_expand` expands `xᵀ Y x = ∑ᵢ dᵢ (L x)ᵢ²`,
- `p5QuadForm_ldl_nonneg` proves `0 ≤ xᵀ Y x`,
- `p5IsSymm_ldl` proves `Y` is symmetric (needed to match the dual matrix
  side of the Farkas certificate),
- `p5QuadForm_ldl` is the congruence step `xᵀ (Lᵀ D L) x = (Lx)ᵀ D (Lx)`.
This is the natural certificate shape when `D` has rational diagonal entries
that are nonnegative but not rational squares.

**Farkas linear-combination identities.** Use `p5QuadForm_add_mat`,
`p5QuadForm_sub_mat`, `p5QuadForm_smul_mat`, `p5QuadForm_neg_mat`,
`p5Bilin_add_mat_left`, `p5Bilin_smul_mat_left`, `p5Bilin_transpose` to push a
rational combination of blocks through `xᵀ (·) x` and to rewrite `xᵀ Aᵀ y` as
`yᵀ A x`. `p5SumEntries_eq_dot_ones`, `p5Trace_gram`, `p5Trace_mul_comm`,
`p5MMul_entry`, `p5MulVec_eq_dot_row` support block expansions and trace/diagonal
extractions of a dual certificate.

**Kernel-evaluation recipe for concrete rational matrices.** For a concrete
identity `p5MMul A B = C` (or `p5QuadForm ... = q`), do `funext i j` if the
goal is a matrix equality, then
`simp only [p5MMul, p5Rsum, ..., Rat.mul_def', Rat.add_def']` (add
`Rat.div_def, Rat.inv_def, Rat.sub_def'` for non-integer rationals) and
`decide`. For fixed small dimensions, split indices if needed. Do not use
`#eval` in manifest-listed files.

## 5. Manifest note (strict v1.1.0 schema)

`lean_manifest.json` is `manifest_kind: "lean_module"`, `claim_id:
"pod5r1-qd-p5-w13"`, `lean.version: "4.32.2"`, `lean.exit_code: 0`,
`lean.log_path: "compile.log"`, `lean.command: ["/opt/homebrew/bin/lean",
"qd-p5-w13.lean"]`, `axioms` mapping all 128 exported names to their parsed
sorted axiom lists.

The `files` list has **two entries, both referencing `qd-p5-w13.lean` with the
same sha256 `998bef64…38d0`**, with disjoint declaration slices of 90 and 38
names whose union is all 128 exported declarations. Reason: the strict
verifier's `_baseline_init_check` replays one `#print axioms name` per
declaration under `import Init` alone and expects an "Unknown constant"
diagnostic for each; Lean stops emitting diagnostics after 100 errors, so a
single >100-declaration entry is truncated and falsely flagged
`baseline_unexpected`. Splitting the declaration list across two file entries
keeps each replay below the diagnostic cap; `--rerun-lean` replays both slices
against the same source and sha256. Both slices pass all checks.

## 6. Verification evidence and reproduction

Captured files in this directory:

| File | sha256 |
| :--- | :--- |
| `qd-p5-w13.lean` | `998bef6482ac3244977e245033660fbe0648b74f9eedfd4694a9b3e9972838d0` |
| `compile.log` | `f232f3c9f04b914ba33a810c7aa7326642b3dc46741e9af1956fad5609ef6d68` |
| `axioms.log` | `f232f3c9f04b914ba33a810c7aa7326642b3dc46741e9af1956fad5609ef6d68` |
| `lean_manifest.json` | `9a5f9dc31da47fb4ffe0cd44f8d0eaa54a107e47c3ce5a913af64147c72ff55b` |
| `exit_code.txt` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |

- `exit_code.txt` = `0`.
- `compile.log` = exact Lean stdout/stderr of
  `/opt/homebrew/bin/lean qd-p5-w13.lean`: 128 `#print axioms` lines, no
  warnings/errors. `axioms.log` is a byte-identical copy of `compile.log`.
- Axiom distribution across the 128 declarations: 120 use
  `[Classical.choice, Quot.sound, propext]`, 3 use `[Quot.sound, propext]`,
  3 use `[Quot.sound]`, 2 use none (`p5Col_transpose`, `p5Row_transpose`).
  Union = `{propext, Classical.choice, Quot.sound}`; no `sorryAx`, no
  `Lean.ofReduceBool`, no `trustCompiler`.
- Static scan (`verify_lower_and_quantum.lean_static_scan`): 0 hits; imports
  only `Init`, `Init.Omega`.
- Strict verifier v1.1.0 command (run from campaign root):
  ```bash
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round1/pod5_lean/agents/qd-p5-w13/lean_manifest.json \
    --rerun-lean \
    --json-out runs/round1/pod5_lean/agents/qd-p5-w13/verifier_result.json
  ```
  Result: `ok: true`, `status: "verified"`, `accepted: true`, summary
  `{"checked": 1, "passed": 1, "failed": 0, "accepted_as_certificate": 1}`,
  certificate checks: 539 total, 0 failed. Full output captured in
  `verifier_result.json` and `verifier_stdout.txt`.
- Rebuild manifest after any source edit: from this directory run
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_manifest.py`
  (imports `checks/verify_lower_and_quantum.py` read-only and uses its
  fail-closed `parse_print_axioms_report` and
  `lean_declarations_and_imports`).

## 7. Files

Deliverables: `qd-p5-w13.lean`, `compile.log`, `axioms.log`, `exit_code.txt`,
`lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`,
`build_manifest.py`, `README.md`, `submission.json`.
Non-proof exploration files live in `scratch/` (early `Rat`/`Fin` probes and
the pre-`#print` working copy `scratch/core.lean`); they are not referenced by
the manifest and are not part of the certified proof set.

## 8. Scope and blockers

- **Status:** proved (Lean) algebra core. This module does **not** contain or
  claim a rational Farkas/PSD certificate for the m=11 quantum problem; it is
  the reusable exact rational matrix-algebra foundation for that verifier
  (w14–w23 / Round 2).
- **Blockers:** none for this assignment. Compile exit 0, all exported
  declarations pass `#print axioms` with allowed axioms, strict v1.1.0
  verifier accepts the manifest.
- **Hard-rule compliance:** no `#eval`, no `native_decide`, no `sorry`/`admit`/
  custom `axiom`, no `unsafe`/`partial`/metaprogramming tokens, no git
  commands, no package installs; wrote only under this agent directory.
