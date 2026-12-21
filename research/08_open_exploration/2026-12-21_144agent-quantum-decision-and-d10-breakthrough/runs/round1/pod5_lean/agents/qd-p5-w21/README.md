# qd-p5-w21 — exact rational POVM/Gram checker and soundness (Round 1)

Pod 5 (Lean 4.32.2 certification), worker `qd-p5-w21`.
Task: formalize in plain `Init` an exact rational POVM/Gram certificate
checker and its soundness semantics for rank-one effects on `C7 ⊠ C7`,
including the Gram orthogonality implication and a concrete rational toy.

## Status

**proved (Lean)**. `qd-p5-w21.lean` compiles standalone with
`/opt/homebrew/bin/lean qd-p5-w21.lean` (Lean 4.32.2, only `import Init`),
**exit code 0**, no errors/warnings (~6 s). All **52** exported theorems have
kernel `#print axioms` receipts in `compile.log` / `axioms.log`; the axiom
union is `{propext, Classical.choice, Quot.sound}`, a subset of the allowed
set. Zero `#eval`, zero `native_decide`, zero `sorry`/`admit`/custom
declarations, zero forbidden static tokens, no imports outside `Init`.

Strict v1.1.0 `lean_manifest.json` (52 declarations, 52 axiom mappings) was
validated with
`checks/verify_lower_and_quantum.py --manifest lean_manifest.json --rerun-lean --json-out verifier_result.json`:
**ok: true**, status `verified`, **228/228 checks passed**, 52/52 declarations
kernel-replayed with matching axioms, 0 failed checks. Source sha256
`5704026edf7d3e7135d0ec39d53fd4d2309f8c26679b23f88ee2590e546ee702`.

## Exact rational model

### Real rationals

* `Mat r c := Fin r → Fin c → Rat`; `Layout m N` assigns each of `N`
  indexed effects a message label in `Fin m` and a site in the 49 vertices
  `Fin 7 × Fin 7` of `C7 ⊠ C7`.
* `adj7B`, `adj7x2B`, and `conflictB L i j` are computable Booleans:
  `conflictB` is true exactly when messages differ (`i,j` carry distinct
  message labels) and the two sites are adjacent in the strong product
  (distinct vertices, equal or `C7`-adjacent in both coordinates).
* `outer u v r c = u r * v c`; `effect w = outer w w` is the rank-one
  effect `w w^T`; `effectB B i` is the effect from column `i` of the factor
  `B : Fin d → Fin N → Rat`.
* `gramB B i j = Σ_k B k i * B k j`, i.e. the exact rational Gram matrix
  `G = B^T B`. `matMul`, `matTrace`, `dot` are defined by exact finite
  rational sums (`rsum`).
* `checkReal m N d L B G` is the exact Boolean checker. It accepts iff
  1. **PSD factorization:** `G i j = gramB B i j` for every `i,j`
     (`G = B^T B`, explicit Gram/PSD factorization over `Rat`);
  2. **orthogonality:** if `conflictB L i j = true`, then `G i j = 0`;
  3. **completeness:** for every `r,c : Fin d`,
     `Σ_i (effectB B i) r c = if r = c then 1 else 0`, i.e. the rank-one
     effects sum entrywise to the identity matrix.
* `IsValidRealPOVM m N d L E` is the semantic validity predicate: every
  `E i` has an explicit rank-one factorization `outer w w`, the effects sum
  entrywise to the identity, and for every conflict edge
  `Tr((E i)(E j)) = 0`.

### Complex rationals (pairs of reals)

* `Cpx` has fields `re im : Rat` with componentwise addition, rational
  complex multiplication, zero/one, and conjugation `Cconj`.
* `cdot u v = Σ_k conj(u k) * v k` is the Hermitian inner product `u†v`;
  `couter u v = u v†`; `ceffect w = w w†`; `cgramB B i j = cdot (col i) (col j)`
  is the exact Hermitian Gram matrix `B†B`; `ctrace`/`cmatMul`/`csum` are
  exact finite sums.
* `checkComplex m N d L B G` checks `G = cgramB B`, conflict-edge entries
  `G i j = 0`, and completeness of the Hermitian effects
  `Σ_i ceffectB B i = I` entrywise.
* `IsValidComplexPOVM ... E` requires explicit `w w†` factorizations,
  identity completeness, and zero effect-product trace on every conflict.

## Checker soundness theorems

Real rational layer:

* `Pod5.checkReal_gram` — acceptance gives `G = gramB B` (`G = B^T B`).
* `Pod5.checkReal_conflict_zero` — acceptance gives `G i j = 0` on every
  conflict edge.
* `Pod5.checkReal_complete` — acceptance gives entrywise completeness of
  `effectB B` to the identity.
* `Pod5.checkReal_sound` — **main soundness**: if `checkReal` accepts
  `(B,G)` then `IsValidRealPOVM m N d L (effectB B)`. Thus the operators
  `w_i w_i^T` (columns of `B`) form a valid rank-one POVM code with zero
  error on all `C7 ⊠ C7` conflict edges.
* `Pod5.checkReal_conflict_trace_zero` — direct corollary: every
  conflict-edge pair of effects has zero trace of the product.

Complex rational layer:

* `Pod5.checkComplex_gram`, `Pod5.checkComplex_conflict_zero`,
  `Pod5.checkComplex_complete`.
* `Pod5.checkComplex_sound` — **main complex soundness**: acceptance gives
  `IsValidComplexPOVM m N d L (ceffectB B)` for Hermitian rank-one effects
  `w_i w_i†`.
* `Pod5.checkComplex_conflict_trace_zero` — direct conflict-edge trace-zero
  corollary.

Helper extraction lemma `Pod5.allFin_sound` turns the computable `allFin`
Boolean conjunction into the corresponding universal statement.

## Gram orthogonality implications

* Real: `Pod5.trace_mul_outer_eq_dot_mul` proves the algebraic identity
  `Tr((u u^T)(v v^T)) = (u·v)(v·u)`; `Pod5.trace_effect_orthogonal` then
  proves `dot u v = 0 → Tr((effect u)(effect v)) = 0`.
* Complex: `Pod5.ctrace_ceffect_mul` proves
  `Tr((u u†)(v v†)) = (v†u)(u†v)`; `Pod5.ctrace_ceffect_mul_zero` proves
  `cdot u v = 0 → Tr((ceffect u)(ceffect v)) = 0`.
* `Pod5.dot_comm` is the real symmetry `u·v = v·u`.

These are the exact algebraic links used in `checkReal_sound` and
`checkComplex_sound` to pass from a zero Gram entry to the zero-effect-trace
zero-error condition.

## Concrete rational toy example

`toyLayout : Layout 2 4` has two messages (`0,1`), two sites per message
(`(0,0)` and `(1,0)` in `C7 ⊠ C7`, adjacent in the first coordinate), and
local dimension `4`. `toyB` is the 4×4 identity (the four effects are the
standard-basis rank-one projectors), and `toyG` is the 4×4 identity
(`G = B^T B = I_4`).

* `Pod5.toy_check : checkReal 2 4 4 toyLayout toyB toyG = true` is a
  kernel-checked closed rational computation: the accepted checker is
  reduced with `simp` using only closed `Rat` arithmetic identities
  (`mul_one`, `mul_zero`, `add_zero`, `zero_add`) and finite `Fin`/`Bool`
  reduction; no oracle or compiler evaluation is used.
* `Pod5.toy_code : IsValidRealPOVM 2 4 4 toyLayout (effectB toyB)` is the
  instantiation `checkReal_sound toy_check`, giving an actual valid
  rank-one POVM code.
* `Pod5.toy_conflict_true : conflictB toyLayout 0 3 = true` and
  `Pod5.toy_conflict_false : conflictB toyLayout 0 2 = false` are checked
  by `decide`, confirming the `C7 ⊠ C7` conflict pattern of the toy.

## Evidence and files

| file | content |
|---|---|
| `qd-p5-w21.lean` | primary self-contained Lean module (definitions, theorems, `#print axioms`) |
| `compile.log` | exact compiler output containing all 52 `#print axioms` receipts |
| `axioms.log` | same 52 axiom receipt lines |
| `exit_code.txt` | `0` |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest (52 declarations + axiom mapping) |
| `verifier.log` | full v1.1.0 verifier output including Lean replay |
| `verifier_result.json` | machine-readable verifier report (`ok: true`, 228/228 checks) |
| `submission.json` | machine-readable submission with theorem statements and axioms |
| `README.md` | this document |

## Scope and falsifier

This module formalizes the exact rational checker semantics and its
soundness; it does **not** claim that any numerical m=11 POVM rationalizes
or that a C7 ⊠ C7 code of size 11 exists. The toy is a real rational
2-message × 2-site projector control, not an m=11 code. A counterexample
would require a Lean kernel bug or a mismatch between the stated checker
conditions and the POVM semantics; all acceptance conditions are exact
rational equalities with no floating point.

## Blockers

None. The task deliverable is complete and verified.
