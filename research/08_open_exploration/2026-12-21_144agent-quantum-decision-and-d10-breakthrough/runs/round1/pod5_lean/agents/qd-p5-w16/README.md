# qd-p5-w16 — exact rational Farkas infeasibility in pure Lean 4.32.2

## Status

- **Round 1, Pod 5 (Lean 4.32.2 certification).**
- Standalone module: `qd-p5-w16.lean` — imports only `Init` and `Init.Omega`.
- Fresh compile: `/opt/homebrew/bin/lean qd-p5-w16.lean`, exit code `0`
  (`compile.log`, `exit_code.txt`).
- Strict verifier `v1.1.0` with `--manifest lean_manifest.json --rerun-lean`:
  **accepted / verified**, `216` checks passed, `0` failed
  (`verifier_result.json`, `verifier_stdout.log`, `verifier_stderr.log`).
- All 49 exported theorems have kernel `#print axioms` output in `axioms.log`
  / `compile.log`; every axiom list is a subset of
  `{propext, Classical.choice, Quot.sound}`.
- Static scan clean: zero forbidden tokens; no `#eval`, no `native_decide`,
  no placeholder proofs, no custom axioms, and no non-`Init` imports.

## What is formalized

Everything is self-contained over Lean's exact `Rat`, `Fin` and explicit
finite sums `sumFin` (recursion on the index size; no Mathlib).

### Core rational algebra

- `Pod5.sumFin`, `sumFin_congr`, `sumFin_zero`, `sumFin_add`, `sumFin_neg`,
  `sumFin_sub`, `sumFin_mul_left`, `sumFin_mul_right`, `sumFin_comm`,
  `sumFin_comm3`, `sumFin_nonneg`.
- `Pod5.sum_nonneg_contradiction`:

```lean
theorem sum_nonneg_contradiction {n : Nat} (f : Fin n → Rat)
    (h : ∀ i, 0 ≤ f i) (hsum : sumFin n f < 0) : False
```

- Rational order helpers: `sub_nonneg_of_le`, `mul_sub_rat`, `rat_sub_zero`,
  `rat_mul_four`, `rat_mul_swap_right`, `rat_mul_self_nonneg`.

### Matrices and Farkas lemmas

`RatMatrix m n := Fin m → Fin n → Rat`, with `mulVec` (`x ↦ A x`),
`transposeMulVec` (`y ↦ yᵀ A`), `dot`, and the bilinear identity
`dot_mulVec : dot y (mulVec A x) = dot (transposeMulVec A y) x`.

1. **Equality form** (`no_sol_of_farkas_eq`, literally quantified as assigned):

```lean
theorem no_sol_of_farkas_eq {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hx : ∀ x : Fin n → Rat, mulVec A x = b)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) : False
```

   Sign convention: `hyA` is `yᵀ A = 0` and `hyb` is `yᵀ b < 0`.
   The meaningful infeasibility statement is also exported:

```lean
theorem no_sol_of_farkas_eq_exists {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) :
    ¬ ∃ x : Fin n → Rat, mulVec A x = b
```

   plus the witness form `false_of_farkas_eq_witness` taking a single candidate
   solution `x0` with `mulVec A x0 = b`.

2. **Inequality forms** — the sign conventions are made explicit:

   - `no_sol_of_farkas_le` has the exact requested literal signature
     `(∀ x, ∀ i, (A x) i ≤ b i) → (∀ i, 0 ≤ y i) → (∀ j, 0 ≤ (yᵀ A) j) →
     yᵀ b < 0 → False`.
   - `no_sol_of_farkas_le_eq` / `no_sol_of_farkas_le_eq_exists`: for
     `A x ≤ b` with `y ≥ 0`, the standard dual equality is `yᵀ A = 0`
     (no sign condition on `x` is needed).
   - `no_sol_of_farkas_le_nonneg` / `no_sol_of_farkas_le_nonneg_exists`:
     cone-dual form with `x ≥ 0`, `A x ≤ b`, `y ≥ 0`, `yᵀ A ≥ 0`,
     `yᵀ b < 0` — contradiction.

   The hypothesis `x ≥ 0` is essential for the cone-dual `yᵀ A ≥ 0` form.
   The module proves the concrete counterexample
   `naive_cone_form_counterexample`: with `A = [[1]]`, `b = [-1]`, `y = [1]`,
   the vector `x = [-2]` satisfies `A x ≤ b`, `y ≥ 0`, `yᵀ A ≥ 0` and
   `yᵀ b = -1 < 0`.

### Combined linear + PSD Farkas form

- `quadForm M v = vᵀ M v`, `gram B = Bᵀ B` for a rational factor
  `B : Fin k → Fin r → Rat`, `pair B M = ∑ t, (B t)ᵀ M (B t)`, and
  `quadTrace Y M = ∑ i, ∑ j, Y i j * M i j`.
- `quadForm_gram`: `quadForm (gram B) v` equals the explicit sum of squares
  `∑ t, (∑ i, v i * B t i)^2`.
- `quadForm_gram_nonneg`: `0 ≤ quadForm (gram B) v`, so a rational Gram matrix
  is PSD by a kernel-checked sum-of-squares identity.
- `pair_eq_quadTrace_gram`: `pair B M = quadTrace (gram B) M`.
- `no_sol_of_farkas_sdp`: for a primal seeking `x` with
  `Aeq x = beq`, `Ale x ≤ ble`, and `∀ v, 0 ≤ quadForm (M x) v` (moment matrix
  PSD), a rational dual `(y, z, B)` with `z ≥ 0` and a global identity

```lean
pair B (M x) +
  sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) +
  sumFin mLe (fun i => z i * (ble i - mulVec Ale x i)) = c
```

  for all `x`, where `c < 0`, proves that no feasible `x` exists. The proof
  sums the nonnegative quadratic/inequality terms using
  `sum_nonneg_contradiction`.

### Explicit rational examples (kernel reduction)

- `example_eq_inconsistent`: the rational system
  `x₁/2 + x₂/2 = 1/2`, `x₁/3 + x₂/3 = 0` has no solution; dual
  `y = (-2, 3)`, `yᵀ A = 0`, `yᵀ b = -1 < 0`. The numeric checks
  (`AeqEx_mulTranspose`, `beqEx_dot_neg`) are closed by `decide`/kernel
  reduction after unfolding `Rat.add_def` and `Rat.mul_def`.
- `example_le_inconsistent`: `x ≥ 0` and `x ≤ -1` is inconsistent; dual
  `y = 1`, `yᵀ A = 1 ≥ 0`, `yᵀ b = -1 < 0`.
- `example_sdp_inconsistent`: scalar `x = -1` with moment matrix
  `M(x) = [[x]] ⪰ 0` is inconsistent; dual `Y = [[1]] = Bᵀ B` with
  `B = [[1]]`, `y = -1`, and identity `x - (x + 1) = -1 < 0`.
- `naive_cone_form_counterexample`: sign-convention witness described above.
- `q a b` denotes the rational `a / (b + 1)` via `Rat.normalize`, with
  `q_one` and `q_neg_one` closed by `decide`.

## Axioms

`axioms.log` contains 49 `#print axioms` lines. Every theorem depends only on
a subset of `{propext, Classical.choice, Quot.sound}`. In particular
`Pod5.fin2_cases` and `Pod5.zSdpEx_nonneg` use only `[propext, Quot.sound]`;
the other exported theorems use at most
`[propext, Classical.choice, Quot.sound]`. No `sorryAx` appears.

## Files

- `qd-p5-w16.lean` — standalone Lean module (sha256 in `lean_manifest.json`)
- `compile.log` — fresh compile output including all `#print axioms` lines
- `axioms.log` — the 49 `#print axioms` lines
- `exit_code.txt` — Lean compile exit code (`0`)
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `verifier_result.json`, `verifier_stdout.log`, `verifier_stderr.log` —
  strict verifier run with `--rerun-lean`
- `README.md`, `submission.json`

## Round-2 integration note

No Pod-1 or Pod-2 certificate was read or needed for this Round-1 formalization.
For a concrete Round-2 rational certificate, instantiate `Aeq`, `beq`, `Ale`,
`ble`, the affine moment map `M`, and the rational Gram factor `B` of the
dual matrix `Y = Bᵀ B`; the only proof obligations left are the rational
positivity of `z`, the global identity (checked linearly in the variables `x`
or by exact coefficient comparison), and `c < 0`. The kernel then provides
`no_sol_of_farkas_sdp` without any float or solver trust.

## Blockers

None.
