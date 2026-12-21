# qd-p5-w15 — exact rational Gram / sum-of-squares PSD certificate library

**Agent:** `qd-p5-w15` (Pod 5, pure Lean 4.32.2 certification, rational Farkas verifier track)
**Round:** 1
**Directory:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod5_lean/agents/qd-p5-w15/`
**Primary module:** `qd-p5-w15.lean` (standalone, `import Init` only)

## Deliverables

| file | role |
| :--- | :--- |
| `qd-p5-w15.lean` | standalone Lean 4.32.2 module (83 declarations, `Init` only) |
| `compile.log` | captured `lean qd-p5-w15.lean` output incl. all 83 `#print axioms` lines |
| `axioms.log` | identical copy of the kernel axiom capture |
| `exit_code.txt` | `EXIT=0` |
| `time.log` | compile timing (`real 0m3.852s`) |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest (source sha256, declaration list, per-declaration axioms) |
| `verifier_result.json` / `verifier.log` | pinned `checks/verify_lower_and_quantum.py` v1.1.0 run with `--rerun-lean` (ok/accepted/verified) |
| `README.md`, `submission.json` | documentation / machine-readable submission |

Compile command (from this directory):
`/opt/homebrew/bin/lean qd-p5-w15.lean` → exit code 0 (Lean 4.32.2,
commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`). No `#eval`, no
`native_decide`, no `sorry`/`admit`, no declared axioms, no Mathlib/Std.
The only import is `Init`.

## Mathematical content

Everything is in namespace `Pod5W15`, over `Rat`, with self-contained matrix
definitions on `Fin`-indexed functions. No `Finset`/Mathlib is used: finite
sums are defined by recursion on the index size.

### Matrices and forms

* `matVec A x : Fin m → Rat`, `(A x)_i = Σ_j A_{i j} x_j`.
* `bilin A x y = Σ_i Σ_j x_i A_{i j} y_j`.
* `qform A x = bilin A x x = xᵀ A x`.
* `transpose A`, `matMul A B`, `gram B = Bᵀ B`, `gramRight C = C Cᵀ`,
  `rankOne v = v vᵀ`, `rankOneSum V = Σ_k v_k v_kᵀ`, `cong B A = Bᵀ A B`.
* `IsSymm A := ∀ i j, A i j = A j i`.
* `IsPSD A := ∀ x : Fin n → Rat, 0 ≤ qform A x` (rational quadratic
  nonnegativity, exactly the PSD semidefinite-programming condition on
  rational vectors; no real numbers, eigenvalues, limits or analysis).
* `IsLowerTriangular L`, `IsCholeskyFactor L A` (`L` lower triangular and
  `A = L Lᵀ`), `IsGram B A := A = gram B`,
  `IsSumOfSquares A := ∃ m B, A = gram B`,
  `IsRankOneSum V A := A = rankOneSum V`.

### Main theorems (all kernel-checked)

* **Exact rational Gram / sum-of-squares PSD certificate**
  * `gram_qform` : `qform (gram B) x = Σ_k (matVec B x k) * (matVec B x k)`,
    i.e. exactly
    `xᵀ (Bᵀ B) x = Σ_k (Σ_i B_{k i} x_i)^2` for every rational `B`
    (`B : Fin m → Fin n → Rat`) and `x : Fin n → Rat`.
  * `gram_psd` : `IsPSD (gram B)` — the value is a sum of rational squares,
    hence `≥ 0` for every rational `x`.
  * `factor_psd` / `factor_symm` : if `A = gram B` then `IsPSD A` and
    `IsSymm A`.
  * `rankOneSum_qform` : `qform (rankOneSum V) x = Σ_k (V_kᵀ x)^2`.
  * `rankOne_qform` : `qform (rankOne v) x = (vᵀ x)^2`.
  * `rankOne_psd`, `rankOneSum_psd`, `rankOneSum_term_nonneg`,
    `rankOne_symm`, `rankOneSum_symm`.
  * `sumOfSquares_psd`, `sumOfSquares_symm` : the existential
    sum-of-squares / Gram factorization predicates imply PSD and symmetry.
  * `gramRight_psd`, `gramRight_symm_and_psd` : `C Cᵀ` is PSD and symmetric.
* **Sum-of-squares nonnegativity**
  * `term_sq_nonneg : 0 ≤ a * a` for all `a : Rat` (proof by total order,
    splitting on `0 ≤ a`, using `Rat.mul_nonneg`, `Rat.neg_le_neg`,
    `Rat.neg_mul`, `Rat.mul_neg`, `Rat.neg_neg`).
  * `fsum_nonneg` : pointwise nonnegative finite sum is nonnegative.
  * `fsum_sq_nonneg` : `0 ≤ Σ_i g_i * g_i`.
* **Bilinearity of the quadratic form**
  * `bilin_add_left`, `bilin_add_right` (additivity in each argument);
  * `bilin_smul_left`, `bilin_smul_right` (homogeneity in each argument);
  * `bilin_zero_left`, `bilin_zero_right`;
  * `bilin_symm_of_symm` : a symmetric matrix has a symmetric bilinear form;
  * `qform_zero`, `qform_smul` (`xᵀ A (c x) = c(c(xᵀ A x))`),
    `qform_add` (`(x+y)ᵀ A (x+y) = xᵀAx + yᵀAy + B(x,y) + B(y,x)`).
* **Rational congruence**
  * `cong_qform` : `qform (cong B A) x = qform A (matVec B x)`, i.e.
    `xᵀ (Bᵀ A B) x = (B x)ᵀ A (B x)` for rectangular rational `B`.
  * `cong_psd` : `IsPSD A → IsPSD (cong B A)` — congruence preserves PSD.
  * `cong_symm` : `IsSymm A → IsSymm (cong B A)`.
* **Exact rational Cholesky equivalence helper**
  * `cholesky_eq_gram` : `IsCholeskyFactor L A → A = gram (transpose L)`.
  * `cholesky_symm` : `IsCholeskyFactor L A → IsSymm A`.
  * `cholesky_psd` : `IsCholeskyFactor L A → IsPSD A`.
  * `cholesky_symm_and_psd` : both conclusions together.
  * `gram_factor_symm_and_psd` : `IsSymm (gram B) ∧ IsPSD (gram B)`.
  * Note: this is the forward (certification) direction: a supplied rational
    factor `A = L Lᵀ` or `A = Bᵀ B` yields symmetry and PSD. It does **not**
    claim that every rational PSD matrix admits a rational Cholesky factor
    (over `Q` this can fail, e.g. `[[1,0],[0,2]]` has no rational Gram factor);
    the module is a verifier of exact rational factor witnesses.
* **Finite-sum infrastructure** (needed because `Init` lacks `Finset`):
  `fsum`, `fsum_zero`, `fsum_succ`, `fsum_congr`, `fsum_const_zero`,
  `fsum_add`, `fsum_mul_left`, `fsum_mul_right`, `fsum_neg`, `fsum_one`,
  `fsum_nonneg`, `fsum_sq_nonneg`, `fsum_comm` (Fubini for two sums),
  `fsum_mul_fsum` (product of sums = double sum), `fsum_mul_fsum_left`,
  `fsum_comm4` (exchange of four nested sums used for congruence).

### Concrete rational sanity checks checked by kernel `decide`

`exB = [[1/2, 1/2], [1, 0]]`, `exX = (1,1)`, `exV = (1/2, 1)`,
`exL = [[1/2, 0], [1/2, 1/2]]`:

* `example_gram_entries` : `gram exB = [[5/4, 1/4], [1/4, 1/4]]`.
* `example_gram_qform` : `qform (gram exB) exX = 2`.
* `example_sum_of_squares_value` :
  `Σ_k (Σ_i B_{k i} x_i)^2 = 2` for the same data (Gram identity evaluated).
* `example_rankOne_qform` : `qform (rankOne exV) exX = 9/4 = ((1/2)·1 + 1·1)^2`.
* `example_cholesky_entries` : `L Lᵀ = [[1/4, 1/4], [1/4, 1/2]]`.
* `example_cholesky_qform` : `qform (gram (transpose exL)) exX = 5/4`.

Each is proved by `unfold` of the definitions, `simp only [fsum,
Rat.add_def', Rat.mul_def']` (to expose the computable `mkRat` form because
`Rat.add`/`Rat.mul` are irreducible in core), and then kernel `decide` on
concrete `Nat`/`Int` arithmetic. No `native_decide` is used.

## Proof technique notes (no Mathlib)

* Finite sums are represented by `fsum`, a structural recursion on `n` over
  `Fin n → Rat`; all linear identities are proved by induction using
  `fsum_succ`, `fsum_zero`, `Rat.add_assoc`, `Rat.add_comm`.
* `ring` is not available with `import Init`, so all algebra is done with
  explicit `Rat.*` lemmas. Additive associativity/commutativity is handled by
  `ac_rfl`; because the core `Init` environment lacks multiplicative
  `Std.Associative`/`Std.Commutative` instances for `Rat`, multiplication AC
  is handled by the derived lemma `rat_mul_left_comm` plus
  `simp only [Rat.mul_comm, rat_mul_left_comm]`.
* `gram_qform` expands `Bᵀ B`, distributes `x_i`/`x_j` out of the inner
  sums (`fsum_mul_left`, `fsum_mul_right`), exchanges sums
  (`fsum_comm` twice), and recognizes each column summand as
  `(Σ_i B_{k i} x_i)²` via `fsum_mul_fsum`.
* `cong_qform` expands the double sum in the definition of `cong`, pulls the
  outer `x_i`, `x_j` inside, applies `fsum_comm4` to reorder
  `i,j,u,v → u,v,i,j`, and rewrites the remaining double sum as a product
  of two column sums via `fsum_mul_fsum`.

## Axioms and strict verification

* `compile.log` has exactly 83 `#print axioms` lines, one per declaration in
  `lean_manifest.json`; compilation output contains zero errors/warnings.
* Axiom union over all 83 declarations:
  `{propext, Classical.choice, Quot.sound}`, a subset of the allowed set.
  * 79 declarations use all three;
  * `IsLowerTriangular` and `exX` use `{propext, Quot.sound}`;
  * `IsSymm` and `transpose` use no axioms.
  * No `sorryAx`, no `Lean.ofReduceBool`, no custom axioms.
* Static scan via `checks/verify_lower_and_quantum.py` v1.1.0:
  `imports == ['Init']`, zero forbidden tokens, zero `#eval`/`native_decide`.
* `verify_lower_and_quantum.py --manifest lean_manifest.json --rerun-lean`
  returned `ok: true`, `accepted_as_certificate: 1`, `failed: 0`,
  `status: verified` (see `verifier_result.json`). This independently replays
  the source with pinned Lean 4.32.2 and re-parses every `#print axioms`
  result.

## Role in the rational Farkas certificate pipeline

Pod 1 / Pod 2 / Pod 6 can supply an exact rational dual matrix `Y` together
with one of the following rational witnesses, and obtain a kernel-checked
`IsPSD` statement over `Q` for every rational test vector:

1. a Gram factor `Y = Bᵀ B` (`gram_psd`, `factor_psd`), or a rank-one sum
   `Y = Σ_k v_k v_kᵀ` (`rankOneSum_psd`);
2. a lower-triangular Cholesky factor `Y = L Lᵀ` (`cholesky_psd`), which in
   addition yields symmetry (`cholesky_symm`);
3. a symmetry-reduced PSD block `A` together with a rational reconstruction
   matrix `B`, using `cong_psd` to certify the full-size Gram/congruence
   matrix `Bᵀ A B`.

The module proves the PSD/Gram algebra and symmetry implications only. It
does not itself check linear equalities between a Farkas dual and a
primal/objective system, nor does it construct a rational factor from a
floating-point SDP solution; those exact reconstruction and
identity-reconciliation steps remain with Pod 1/Pod 6's exact rational
Farkas verifier (as required by `CERTIFICATE_FORMAT.md`). No numerical or
float-only claim is made here.

## Falsifier / honesty

The file is a pure Lean proof development; falsifying a theorem would require
a Lean kernel soundness bug. The only scope caveat is the distinction above:
the theorems certify a supplied rational Gram/Cholesky/rank-one witness and
its congruence; they do not assert that every rational PSD matrix has a
rational factor, nor do they replace the exact linear-identity part of the
full Farkas certificate. No claim about `alpha*(C7⊠2)`, `Theta(C7)`, or any
bucket closure is made by this module.
