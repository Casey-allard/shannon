# qd-p5-w22 — rational Schur-complement and block-PSD library

**Pod:** `pod5_lean` (Pod 5, rational Farkas/PSD verifier track)
**Agent directory (repo-relative):**
`research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod5_lean/agents/qd-p5-w22/`
**Primary file:** `qd-p5-w22.lean` (standalone, Lean 4.32.2, `import Init` + `import Init.Omega` only)
**Status:** proved and kernel-checked; strict v1.1.0 verifier accepted with `ok: true`.
**Axiom union:** `{Classical.choice, Quot.sound, propext}` (all allowed; `transpose_transpose` uses none).
**Blockers:** none.

## Compile and verification evidence

- Toolchain: `/opt/homebrew/bin/lean` — Lean 4.32.2, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`.
- Compile command (run in this directory):
  `/opt/homebrew/bin/lean qd-p5-w22.lean > compile.log 2>&1`
- Exit code: `0` (`exit_code.txt`). `compile.log` contains exactly the 90
  `#print axioms` lines (no errors/warnings); `axioms.log` is the verbatim copy
  of that kernel audit.
- Strict verifier command:
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error <campaign>/checks/verify_lower_and_quantum.py --manifest lean_manifest.json --rerun-lean --json-out verifier_result.json`
- Strict result: `ok: true`, `summary = {checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`,
  `380/380` checks pass, 90 declarations statically extracted and replayed
  under the pinned Lean binary. Full receipt: `verifier_result.json`; driver
  stdout/stderr: `verifier_stdout.txt` / `verifier_stderr.txt` (empty).
- File SHA-256: `qd-p5-w22.lean` = `95c1cf9ddfc4b0936d254ee815aef6178c20f94e19dd0d8506386eecf002c45e`;
  `lean_manifest.json` = `777397e5c83ab10188f95b256d62b7a1b835112938819dc39823c074d0265d99`.

## Formal model

All objects are functions on `Fin`; there is no Mathlib, `Std`, or imported
matrix library. Finite sums are defined via `List.finRange`.

```lean
abbrev RVec (n : Nat) := Fin n → Rat
abbrev RMat (n m : Nat) := Fin n → Fin m → Rat
def fsum {n : Nat} (f : Fin n → Rat) : Rat := ((List.finRange n).map f).sum
def dot {n : Nat} (x y : RVec n) : Rat := fsum (fun i => x i * y i)
def matVec {n m : Nat} (A : RMat n m) (x : RVec m) : RVec n :=
  fun i => fsum (fun j => A i j * x j)
def matMul {n k m : Nat} (A : RMat n k) (B : RMat k m) : RMat n m :=
  fun i j => fsum (fun t => A i t * B t j)
def transpose {n m : Nat} (A : RMat n m) : RMat m n := fun j i => A i j
def ident (n : Nat) : RMat n n := fun i j => if i = j then 1 else 0
def diag {n : Nat} (d : Fin n → Rat) : RMat n n :=
  fun i j => if i = j then d i else 0
def quad {n : Nat} (A : RMat n n) (x : RVec n) : Rat := dot x (matVec A x)
def blockVec ...   -- concatenation via Fin.addCases
def blockMat ...   -- [[A, B], [B^T, D]] via Fin.addCases
def schur {n m} (Ainv : RMat n n) (B : RMat n m) (D : RMat m m) : RMat m m :=
  msub D (matMul (matMul (transpose B) Ainv) B)
def IsPSD {n} (A : RMat n n) : Prop := ∀ x : RVec n, 0 ≤ quad A x
def IsPD {n} (A : RMat n n) : Prop :=
  ∀ x : RVec n, x ≠ vzero n → 0 < quad A x
```

The block matrix is the actual flattened `(n+m) × (n+m)` rational matrix. The
flat-versus-four-block identity is proved explicitly as `Pod5.quad_block_expand`.

## Main exported results (all among the 90 audited declarations)

### 1. Block completion of squares and Schur complement

```lean
theorem Pod5.block_completion {n m : Nat}
    (A Ainv : RMat n n) (B : RMat n m) (D : RMat m m)
    (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (x : RVec n) (y : RVec m) :
    quad (blockMat A B D) (blockVec x y) =
      quad A (vadd x (matVec Ainv (matVec B y))) +
        quad (schur Ainv B D) y

theorem Pod5.quad_block_expand {n m : Nat}
    (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (x : RVec n) (y : RVec m) :
    quad (blockMat A B D) (blockVec x y) =
      quad A x + dot x (matVec B y) +
        dot y (matVec (transpose B) x) + quad D y
```

Only symmetry of `A` and a supplied right inverse `A Ainv = I` are needed for
the identity; `Ainv` is the explicit inverse matrix supplied by an LDL factor or
by a certificate. `schur Ainv B D = D - Bᵀ Ainv B`.

### 2. Forward PSD transfer

```lean
theorem Pod5.block_psd_of_schur {n m : Nat}
    (A Ainv : RMat n n) (B : RMat n m) (D : RMat m m)
    (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hA : IsPSD A) (hS : IsPSD (schur Ainv B D)) :
    IsPSD (blockMat A B D)

theorem Pod5.block_psd_of_pd_and_schur {n m : Nat}
    (A Ainv : RMat n n) (B : RMat n m) (D : RMat m m)
    (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hA : IsPD A) (hS : IsPSD (schur Ainv B D)) :
    IsPSD (blockMat A B D)
```

### 3. Converse PSD transfer

```lean
theorem Pod5.schur_psd_of_block_psd {n m : Nat}
    (A Ainv : RMat n n) (B : RMat n m) (D : RMat m m)
    (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hBlock : IsPSD (blockMat A B D)) :
    IsPSD (schur Ainv B D)
```

This is stronger than the requested PD converse: it needs only symmetry and an
explicit right inverse. The proof substitutes `x = -A⁻¹ B y`; the completed
square term is exactly zero and the remaining term is `yᵀ S y`.

### 4. LDL factor form: explicit inverse and factor completion

```lean
def ldlMat {n} (L : RMat n n) (d : Fin n → Rat) : RMat n n :=
  matMul (matMul L (diag d)) (transpose L)

def ldlInv {n} (Linv : RMat n n) (d : Fin n → Rat) : RMat n n :=
  matMul (matMul (transpose Linv) (diag (fun i => (d i)⁻¹))) Linv

theorem Pod5.ldl_inverse {n : Nat} (L Linv : RMat n n) (d : Fin n → Rat)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, d i ≠ 0) :
    matMul (ldlMat L d) (ldlInv Linv d) = ident n ∧
      matMul (ldlInv Linv d) (ldlMat L d) = ident n

theorem Pod5.quad_ldl {n : Nat} (L : RMat n n) (d : Fin n → Rat)
    (x : RVec n) :
    quad (matMul (matMul L (diag d)) (transpose L)) x =
      fsum (fun k : Fin n =>
        d k * (matVec (transpose L) x k) * (matVec (transpose L) x k))

theorem Pod5.ldl_block_completion {n m : Nat}
    (L Linv : RMat n n) (d : Fin n → Rat) (B : RMat n m) (D : RMat m m)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, d i ≠ 0) (x : RVec n) (y : RVec m) :
    quad (blockMat (ldlMat L d) B D) (blockVec x y) =
      fsum (fun k : Fin n =>
        d k * (matVec (transpose L) x k +
            (d k)⁻¹ * matVec Linv (matVec B y) k) *
          (matVec (transpose L) x k +
            (d k)⁻¹ * matVec Linv (matVec B y) k)) +
      quad (schur (ldlInv Linv d) B D) y

theorem Pod5.ldl_psd ...
theorem Pod5.ldl_block_psd {n m : Nat}
    (L Linv : RMat n n) (d : Fin n → Rat) (B : RMat n m) (D : RMat m m)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, 0 < d i) (hS : IsPSD (schur (ldlInv Linv d) B D)) :
    IsPSD (blockMat (ldlMat L d) B D)
```

Here `ldlInv Linv d = Linvᵀ diag(d⁻¹) Linv` is the explicit formula for
`(L diag(d) Lᵀ)⁻¹`. `ldl_block_completion` is the requested inverse-free
completion in factor coordinates: with `u = Linv (B y)` the square is
`Lᵀ x + D⁻¹ L⁻¹ B y = Lᵀ (x + A⁻¹ B y)`. `ldl_psd` proves nonnegative pivots
imply PSD directly from the sum of pivot-weighted squares.

### 5. Exact 2×2 criterion

`mat2 a b c` is `[[a,b],[b,c]]`; `quad2 a b c x y` is its quadratic form at
`(x,y)` and

```lean
theorem Pod5.quad2_eq (a b c x y : Rat) :
    quad2 a b c x y = a * x * x + b * x * y + b * y * x + c * y * y
```

The full correct rational PSD criterion is proved:

```lean
theorem Pod5.psd2_iff (a b c : Rat) :
    IsPSD (mat2 a b c) ↔
      0 ≤ a ∧ 0 ≤ c ∧ 0 ≤ a * c - b * b
```

and, in the piecewise form requested by the assignment with the missing `a = 0`
case restored:

```lean
theorem Pod5.psd2_iff_piecewise (a b c : Rat) :
    IsPSD (mat2 a b c) ↔
      0 ≤ a ∧ (a = 0 → b = 0 ∧ 0 ≤ c) ∧
        (0 < a → 0 ≤ a * c - b * b)
```

### Important correction to the literal 2×2 task wording

The literal statement
`PSD ↔ a ≥ 0 ∧ (a > 0 → a*c - b*b ≥ 0)` omits the case `a = 0`. It is **false**:
for `[[0,1],[1,0]]` the form is `2xy`, which is `-2 < 0` at `(x,y)=(1,-1)`,
while `a ≥ 0` and the implication `a > 0 → ...` hold vacuously. This is
formalized as:

```lean
theorem Pod5.not_psd2_literal :
    ¬ (∀ a b c : Rat, IsPSD (mat2 a b c) ↔
      0 ≤ a ∧ (0 < a → 0 ≤ a * c - b * b))
```

The repaired theorems above are the exact content proved; necessity is via
squares (`a * q(-b,a) = a*(a*c-b*b)` and the `a=0` test vector
`(-(c+1), 2*b)`), and sufficiency uses
`a * q(x,y) = (a*x+b*y)^2 + (a*c-b*b)*y^2`.

### 6. Concrete rational examples decided by `rfl`

```lean
def psd2DiagonalCert (a b c : Rat) : Bool :=
  decide (b = 0) && decide ((0 : Rat) ≤ a) && decide ((0 : Rat) ≤ c)

theorem Pod5.psd2DiagonalCert_203 : psd2DiagonalCert 2 0 3 = true := by rfl
theorem Pod5.example_psd2_203 : IsPSD (mat2 2 0 3) :=
  psd2_of_diagonalCert psd2DiagonalCert_203
theorem Pod5.example_psd2_211 : IsPSD (mat2 2 1 1)
```

The diagonal certificate for `[[2,0],[0,3]]` is evaluated by the kernel using
`rfl`; `psd2_of_diagonalCert` proves the Boolean checker sound and
`example_psd2_203` inherits the proof. The non-diagonal example
`[[2,1],[1,1]]` has determinant `1` and is proved through `psd2_iff`.

## Axiom audit

Every theorem is exported with `#print axioms` (90 declarations, see
`compile.log` / `lean_manifest.json`). The maximum dependency set is
`[propext, Classical.choice, Quot.sound]`; `transpose_transpose` depends on no
axioms. No `sorryAx`, `Lean.ofReduceBool`, or any disallowed constant occurs.
The source uses zero `#eval`, zero `native_decide`, and no oracle evaluation.

## Files

- `qd-p5-w22.lean` — standalone final module (1213 lines, 90 exported theorems).
- `compile.log` — fresh Lean compile output incl. all `#print axioms`.
- `axioms.log` — byte-identical kernel audit copy.
- `exit_code.txt` — `0`.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest, 90 declarations.
- `verifier_result.json` / `verifier_stdout.txt` / `verifier_stderr.txt` —
  strict pinned verifier receipt (380/380 checks pass).
- `README.md`, `submission.json` — report and machine-readable summary.
