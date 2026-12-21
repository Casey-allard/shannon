# `qd-p5-w14` — exact rational PSD via LDL^T / Cholesky (Lean 4.32.2, Init-only)

**Agent:** `qd-p5-w14` (Pod 5, Round 1, 2026-12-21 quantum-decision campaign)
**Deliverable:** `qd-p5-w14.lean` — standalone Lean 4.32.2 module (`import Init`, `import Init.Omega` only).
**Status:** proved (Lean kernel); strict v1.1.0 `lean_manifest.json` verified with `--rerun-lean`: **200/200 checks passed, static scan clean, 45/45 declarations accepted, axioms ⊆ {propext, Classical.choice, Quot.sound}, zero `sorry`/`admit`/custom axioms, zero `#eval`, zero `native_decide`.**

## What is proved

The module defines, over `Rat` and with **no Mathlib and no `Finset`** (finite sums are `List` sums over `List.finRange n`):

- `RMat n := Fin n → Fin n → Rat`, `RVec n := Fin n → Rat`;
- `IsSymm A := ∀ i j, A i j = A j i`;
- `qform A x := Σ_i x i * (Σ_j A i j * x j)` (i.e. `x^T A x`);
- `PSD A := IsSymm A ∧ ∀ x, 0 ≤ qform A x` (exact PSD predicate over `Rat`);
- `DiagNonneg d := ∀ i, 0 ≤ d i`;
- `structure LDL A` bundling `L : RMat n`, `D : RVec n`,
  - `lower : ∀ i j, i < j → L i j = 0`,
  - `dnonneg : DiagNonneg D`,
  - `factor : ∀ i j, A i j = Σ_k L i k * D k * L j k` (i.e. `A = L · diag(D) · L^T`);
- `structure UnitLDL A extends LDL A` adding `unit : ∀ i, L i i = 1`.

### Main theorem (`psd_of_ldl`)

```lean
theorem psd_of_ldl {n : Nat} {A : RMat n} (h : LDL A) : PSD A
```

If `A = L D L^T` with rational lower-triangular `L` and diagonal `D ≥ 0`, then `A` is symmetric and `x^T A x ≥ 0` for every rational vector `x`. The proof goes through the exact algebraic identity (`qform_ldl`):

```lean
qform A x = rsum n (fun k => h.D k *
    ((rsum n (fun i => h.L i k * x i)) * (rsum n (fun j => h.L j k * x j))))
```

i.e. `x^T A x = Σ_k D_k (L^T x)_k^2`; each summand is `D k * (y k * y k)` and is nonnegative by `Rat.mul_nonneg`, `DiagNonneg`, and `rat_sq_nonneg` (`0 ≤ a * a` proved from `Rat.nonneg_total` and `Rat.mul_nonneg`). Triangularity of `L` is part of the certificate structure (it is not needed for this PSD implication, but is verified for the bundled certificates).

`psd_of_unitLDL` is the unit-diagonal variant (`UnitLDL A → PSD A`).

### PSD closure basics

| Theorem | Statement |
|---|---|
| `psd_zero` | `PSD (fun _ _ : Fin n => 0)` — zero matrix is PSD |
| `psd_diag` | `DiagNonneg d → PSD (fun i j => if i = j then d i else 0)` — nonnegative diagonal is PSD |
| `psd_add` | `PSD A → PSD B → PSD (fun i j => A i j + B i j)` — PSD closed under addition |
| `psd_congruence` | `PSD A → PSD (congrMat A B)` where `(B^T A B) i j = Σ_k Σ_l B k i * (A k l * B l j)` |

Auxiliary identities: `qform_add`, `qform_diag`, `qform_congruence` (`x^T (B^T A B) x = (B x)^T A (B x)`), `isSymm_congrMat`, `rsum_mul_rsum`, and the finite-sum algebra `lsum_*`/`rsum_*` (linearity, nonnegativity, `rsum_comm` for double sums, singleton evaluation `rsum_eq_single`).

### Concrete rational Cholesky examples (kernel `decide`/`rfl`)

Because `Rat.mul`/`Rat.add` are `@[irreducible]` in Lean 4.32.2 `Init`, the concrete arithmetic checks rewrite with `Rat.mul_def'` / `Rat.add_def'` and are then closed by kernel `decide` after reducing the `List.finRange` sums by `rsum2` / `rsum3`.

1. **2×2 example**
   `A = [[4, 2], [2, 5]]`, `L = [[1, 0], [1/2, 1]]`, `D = diag(4, 4)`.
   - `exA2_ldl_factor : ∀ i j : Fin 2, exA2 i j = rsum 2 (fun k => exL2 i k * exD2 k * exL2 j k)` — checked by kernel `decide`.
   - `exLDL2 : LDL exA2` bundles the checked lower/lower-diagonal/nonnegative/factor fields.
   - `exA2_psd : PSD exA2 := psd_of_ldl exLDL2`.
2. **3×3 example**
   `A = [[4, 2, 1], [2, 5, 2], [1, 2, 6]]`, `L = [[1, 0, 0], [1/2, 1, 0], [1/4, 3/8, 1]]`, `D = diag(4, 4, 83/16)`.
   - `exA3_ldl_factor` — checked entrywise by kernel `decide` (9 index pairs).
   - `exLDL3 : LDL exA3`, `exA3_psd : PSD exA3`.
   - `exUnitLDL3 : UnitLDL exA3`, `exA3_unit_psd : PSD exA3` (unit diagonal `L i i = 1` checked by `decide`).

## Verification evidence

- `compile.log` — complete kernel output of `/opt/homebrew/bin/lean qd-p5-w14.lean` (exit 0) containing the 45 `#print axioms` lines.
- `exit_code.txt` — `0`.
- `axioms.log` — copy of the `#print axioms` audit (same as `compile.log` here).
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest: sha256 of the `.lean` source, all 45 theorem declarations, Lean 4.32.2 exit 0, command `/opt/homebrew/bin/lean qd-p5-w14.lean`, per-declaration axiom map.
- `verifier_result.json` / `verifier_stdout.txt` — output of
  ```bash
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round1/pod5_lean/agents/qd-p5-w14/lean_manifest.json \
    --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w14/verifier_result.json
  ```
  Result: `ok: true`, `status: verified`, `accepted: true`, 200 checks, 0 failed. Static scan: `file[0].static_no_forbidden_tokens = none`, imports `["Init", "Init.Omega"]`, replay with pinned Lean 4.32.2 verified all 45 declarations against the captured axioms.

### Axiom audit summary

All 45 declarations depend only on subsets of `{propext, Classical.choice, Quot.sound}`:
`nodup_finRange`, `fin2_cases`, `fin3_cases` use `{propext}` (resp. subset), and the remaining 42 theorems use the full allowed set `{propext, Classical.choice, Quot.sound}`. No disallowed axioms occur.

## Scope, falsifier and honest limits

- This is a **generic exact rational PSD verifier layer**: given an explicit rational `LDL` certificate (rational `L`, rational `D ≥ 0`, entrywise equality `A = L D L^T`, lower-triangular `L`), the Lean kernel certifies `PSD A` over `Rat` and the closure results.
- It does **not** claim any new bound on `alpha*(C7⊠2)` or `Theta(C7)`, and it does not itself compute an LDL factorization or close Pod 1's SDP. A Pod-1/Pod-2 rational Farkas dual or Gram matrix must still be supplied as rational `L,D` (or blockwise LDL) and connected to the reduced system by the rational certificate pipeline. Cyclotomic POVM Gram entries are not rational and are outside this module's scope (they would need an algebraic-number encoding).
- Falsifier for `psd_of_ldl`: a rational `A`, rational lower-triangular `L`, rational `D` with `∀ i, 0 ≤ D i` and `A i j = Σ_k L i k D k L j k` for all `i,j`, together with a rational vector `x` with `qform A x < 0`. None exists because the theorem is kernel-checked. Falsifier for the concrete examples: an index pair `i,j` where the stated factorization entry equality fails; all are closed by `decide`.

## Files

| File | Purpose |
|---|---|
| `qd-p5-w14.lean` | standalone Init-only Lean 4.32.2 proof module (45 exported theorems + `#print axioms`) |
| `compile.log` | kernel compile output with `#print axioms` |
| `axioms.log` | axiom audit capture |
| `exit_code.txt` | compile exit code (`0`) |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest |
| `verifier_result.json`, `verifier_stdout.txt` | independent verifier output (`--rerun-lean`) |
| `README.md`, `submission.json` | documentation / structured submission |
