# qd-p5-w17 — exact rational symmetric PSD checker with kernel-proved soundness

**Round 1, Pod 5 (Lean 4.32.2 certification), rational Farkas verifier track.**
Status: **proved (Lean)**, compiled and independently replayed by the pinned
`checks/verify_lower_and_quantum.py` v1.1.0.

## Deliverables

| File | Purpose |
|---|---|
| `qd-p5-w17.lean` | standalone Lean 4.32.2 module (`import Init`, `import Init.Omega` only) |
| `compile.log` | full `/opt/homebrew/bin/lean qd-p5-w17.lean` output including 68 `#print axioms` lines |
| `axioms.log` | axiom report (same 68 lines as `compile.log`) |
| `exit_code.txt` | `0` |
| `time.log` | wall-clock compile timing (`real 1.56 s`) |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest for all 68 declarations |
| `make_manifest.py` | regenerates the manifest and re-runs the static checks |
| `verifier_result.json`, `verifier_stdout.txt` | pinned verifier report with `--rerun-lean` (292/292 checks passed, accepted) |
| `submission.json` | machine-readable summary |

## What is formalized

All matrices are `Fin n → Fin n → Rat`; all arithmetic is exact rational
arithmetic in core `Init` (no Mathlib, no floats, no `native_decide`).

```lean
def p5QForm {n : Nat} (A : Fin n → Fin n → Rat) (x : Fin n → Rat) : Rat :=
  p5Sum n (fun i => x i * p5Sum n (fun j => A i j * x j))

def p5PSD {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ x : Fin n → Rat, 0 ≤ p5QForm A x

def p5Symm {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ i j : Fin n, A i j = A j i
```

### The executable checker

`p5PsdCheck : (n : Nat) → (Fin n → Fin n → Rat) → Bool` is defined by
structural recursion on the matrix size `n` (total by construction; Lean
accepts the recursion without any termination measure):

```lean
def p5PsdCheck : (n : Nat) → (Fin n → Fin n → Rat) → Bool
  | 0, _ => true
  | n + 1, A =>
      p5SymmCheck A &&
        (if A 0 0 > 0 then
           p5PsdCheck n (p5Schur A)
         else if A 0 0 = 0 then
           p5RowZero A && p5PsdCheck n (p5Rest A)
         else false)
```

with the Schur complement and trailing submatrix

```lean
def p5Schur A i j := A i.succ j.succ - A i.succ 0 * A 0 j.succ / A 0 0
def p5Rest  A i j := A i.succ j.succ
```

This is fixed-order diagonal `LDL^T` elimination (the prescribed rational
pivot procedure): at each stage the leading diagonal entry `a = A 0 0` is
the pivot. If `a > 0` the checker eliminates it via the Schur complement; if
`a = 0` it first certifies the **entire pivot row is zero** and then drops
it; if `a < 0` it rejects. Symmetry is checked at every recursive call.
Changing the pivot index is unnecessary for PSD testing: a PSD symmetric
matrix has nonnegative diagonal, and a zero diagonal forces a zero row, so
leading-index pivoting is the standard complete `LDL^T` procedure (full
completeness on singular PSD matrices is discussed under limitations).

### Main soundness theorem

```lean
theorem p5PsdCheck_sound : (n : Nat) → (A : Fin n → Fin n → Rat) →
    p5PsdCheck n A = true → p5Symm A ∧ p5PSD A
```

with corollaries

```lean
theorem p5PsdCheck_psd  {n} {A} (h : p5PsdCheck n A = true) : p5PSD A
theorem p5PsdCheck_symm {n} {A} (h : p5PsdCheck n A = true) : p5Symm A
```

The proof is by induction on `n`. The two inductive one-step lemmas are
exported separately:

```lean
theorem p5Schur_step {n} (A) (hsym : p5Symm A) (hpos : 0 < A 0 0)
    (hS : p5PSD (p5Schur A)) : p5PSD A

theorem p5Zero_step {n} (A) (hsym : p5Symm A) (ha : A 0 0 = 0)
    (hrow : ∀ j, A 0 j = 0) (hR : p5PSD (p5Rest A)) : p5PSD A
```

### The exact Schur-complement identity

The core algebraic input is the rational identity (for `a = A 0 0 ≠ 0`,
`L = Σ_j A 0 (j+1) * x (j+1)`, `y = x ∘ succ`):

```
x^T A x  =  a * (x 0 + (1/a) * L)^2  +  y^T (p5Schur A) y
```

formalized as

```lean
theorem p5QForm_schur_decomp {n} (A) (hsym : p5Symm A)
    (ha : A 0 0 ≠ 0) (x : Fin (n + 1) → Rat) :
    p5QForm A x =
      A 0 0 * (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) *
          (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ))
      + p5QForm (p5Schur A) (fun i => x i.succ)
```

Supporting identities:

* `p5QForm_succ` / `p5QForm_succ_symm` — split `x^T A x` at coordinate `0`
  into the pivot block, symmetric cross terms and the trailing block.
* `p5QForm_schur` — `y^T S y = Σ_i y_i (Σ_j A_{i+1,j+1} y_j) - (1/a) L^2`,
  using symmetry and the sum-product/Fubini lemmas.
* `p5QForm_zero_decomp` — when `A 0 0 = 0` and row `0` vanishes,
  `x^T A x = y^T (p5Rest A) y`.
* Finite-sum infrastructure over `Fin n`: `p5Sum` (structural recursion),
  `p5Sum_add/sub/mul_left/mul_right/nonneg`, `p5Sum_mul_sum` (product of
  sums), `p5Sum_comm` (Fubini), `p5Sum_const_zero`, `p5Sum_div_right`.
* Boolean universal quantifier `p5All` with `p5All_spec`, used for
  `p5SymmCheck` and `p5RowZero`.

### Total / well-founded

`p5PsdCheck` is a structurally recursive function on `n`; its unfolding
equation holds definitionally:

```lean
theorem p5PsdCheck_succ (n) (A) : p5PsdCheck (n+1) A = ... := rfl
theorem p5PsdCheck_total (n) (A) :
    p5PsdCheck n A = true ∨ p5PsdCheck n A = false
```

No `termination_by`, well-founded recursion, `partial`, or `unsafe` is
used.

### Completeness on the positive-definite subclass (bonus)

```lean
def p5PD {n} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ x : Fin n → Rat, (∃ i, x i ≠ 0) → 0 < p5QForm A x

theorem p5PsdCheck_complete_pd : (n : Nat) → (A : Fin n → Fin n → Rat) →
    p5Symm A → p5PD A → p5PsdCheck n A = true
```

This is proved via `p5Schur_pd` (the Schur complement of a positive
definite symmetric matrix is positive definite, using the decomposition
with `x 0 = -(1/a) L` to cancel the square) and `p5Schur_symm`.

## Concrete rational examples (kernel `decide +kernel`)

The dependent structural recursion is reduced by the kernel with
`decide +kernel` (pure kernel reduction; it produces only the allowed
axioms, never `native_decide`).

| Matrix | `p5PsdCheck` | Theorem(s) |
|---|---|---|
| `[[2,1],[1,2]]` | `true` | `p5Ex1_check`, `p5Ex1_psd` |
| `[[1,1],[1,1]]` (rank one, singular) | `true` | `p5ExRank1_check`, `p5ExRank1_psd` |
| `[[4,2,0],[2,3,1],[0,1,2]]` | `true` | `p5Ex3_check`, `p5Ex3_psd` |
| `[[1/2,1/3],[1/3,1/4]]` | `true` | `p5ExRat_check`, `p5ExRat_psd` |
| `[[1,2],[2,1]]` | `false` | `p5ExNeg_reject`, `p5ExNeg_not_psd` |
| `[[0,1],[1,0]]` | `false` | `p5ExZeroDiagBad_reject`, `p5ExZeroDiagBad_not_psd` |
| `[[-1]]` | `false` | `p5ExNeg1_reject` |

For the two rejected 2×2 matrices the development also proves genuine
non-PSD-ness: `p5ExNeg_not_psd` and `p5ExZeroDiagBad_not_psd` exhibit
`x = (1,-1)` with `x^T A x = -2 < 0` (also by kernel `decide`), so rejection
is not a false negative on these examples.

## Axioms and checks

* All 68 declarations are exported with `#print axioms` at the end of
  `qd-p5-w17.lean`.
* Axiom union: `{propext, Classical.choice, Quot.sound}` — a subset of the
  allowed set. No `sorry`/`admit`/custom axiom, no `#eval`,
  no `native_decide`, no `unsafe`/`partial`/`extern`.
* Imports: exactly `Init` and `Init.Omega`.
* Static scan: zero forbidden tokens.
* Pinned verifier (`checks/verify_lower_and_quantum.py` v1.1.0,
  `--rerun-lean`): **292/292 checks passed, accepted_as_certificate = 1,
  status = verified**; it independently re-executed Lean and re-parsed all
  `#print axioms` lines against the manifest.
* Lean compile: `/opt/homebrew/bin/lean qd-p5-w17.lean`, exit code `0`,
  real `1.56 s`, no warnings.
* `qd-p5-w17.lean` sha256:
  `a9a6d2b65538dcd3be88f65a942caa3fad405d163ab5089dc3cd59db47debd4a`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod5_lean/agents/qd-p5-w17
/opt/homebrew/bin/lean qd-p5-w17.lean            # 0, prints 68 axiom lines
PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B make_manifest.py
cd ../../../../..
PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w17/lean_manifest.json \
  --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w17/verifier_result.json
```

## How this supports Pod 1 / Pod 2 certificates

Given an exact rational dual matrix `Y` (or a block-diagonal PSD Gram
matrix) from a rational Farkas / SDP certificate, instantiate
`p5PsdCheck n Y = true` by kernel reduction and use

```lean
theorem p5PsdCheck_psd {n} {A} (h : p5PsdCheck n A = true) : p5PSD A
```

to obtain `∀ x, 0 ≤ x^T Y x` inside the Lean kernel. The matrix is pure
`Rat` data; no numerical eigenvalue or floating-point residual is trusted.

## Limits / honest status

* Soundness is proved for **all** symmetric rational matrices accepted by
  the checker. Completeness is proved for positive-definite matrices; the
  full converse for singular PSD matrices (PSD + zero leading diagonal ⇒
  zero leading row) is the standard remaining lemma and is not formalized
  here. The executable algorithm is nevertheless the standard complete
  fixed-order `LDL^T` test; on the concrete singular PSD example
  `[[1,1],[1,1]]` it is kernel-verified to accept by dropping the
  certified zero row.
* `decide +kernel` is used instead of plain `decide` for the concrete
  examples because the dependent structural recursion
  (`Nat.brecOn`) needs full kernel reduction; this is still kernel
  reduction, not compilation/native evaluation.
* No upper-bound mechanism or bucket was touched; this is verifier
  infrastructure only.
