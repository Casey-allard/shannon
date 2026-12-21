# qd-p5-w20 — exact `Q(zeta_7)` arithmetic core (Lean 4.32.2)

**Pod 5, Round 1 — cyclotomic POVM / exact algebraic lift track for Pod 2.**
Standalone `Init` / `Init.Omega` module `qd-p5-w20.lean` providing exact,
computable arithmetic in `Q(zeta_7) = Q[x] / (Phi_7)`,
`Phi_7 = 1 + x + ... + x^6`, with kernel-checked ring laws, conjugation,
real-subfield and positivity results, and a degree <= 12 reduction layer.
Documented API below is ready for the POVM verifier worker w21 / Pod 2.

## Headline results

* `Pod5.QC7` holds the canonical six rational coefficients `c0..c5` of
  `c0 + c1*zeta + ... + c5*zeta^5` (unique remainder of degree <= 5 mod `Phi_7`).
* Exact operations: `add`, `neg`, `sub`, `mul`, `pow`, `scale` (rational scalar),
  `ofRat`, `ofInt`, `conj`, `norm`, plus `zero`, `one`, `zeta`.
* All ring laws are proved: `add_comm`, `add_assoc`, `add_zero`, `zero_add`,
  `neg_add_cancel`, `add_neg_cancel`, `mul_comm`, `mul_assoc`, `one_mul`,
  `mul_one`, `mul_zero`, `zero_mul`, `mul_add`, `add_mul`, `neg_mul`,
  `mul_neg`, `sub_eq`, scalar laws `scale_add/neg/sub/scale/one/zero`,
  `ofRat_add/neg/mul/one/zero`, `scale_eq_mul_ofRat`, `scale_add_scale`.
* Conjugation `zeta |-> zeta^{-1} = zeta^6` is a ring involution:
  `conj_add`, `conj_mul`, `conj_neg`, `conj_sub`, `conj_scale`, `conj_ofRat`,
  `conj_zero`, `conj_one`, `conj_conj`, `conj_pow`.
* Real subfield: `Real a := conj a = a`, with
  `real_iff : Real a <-> a.c1 = 0 ∧ a.c2 = a.c5 ∧ a.c3 = a.c4`,
  `real_ofRat`, `real_add`, `real_neg`, `real_scale`, `real_mul`,
  `real_conj_iff`, `real_mul_conj : Real (mul a (conj a))`.
* Hermitian norm / positivity: `norm a = a * conj(a)`;
  `sqrtNeg7 = 1 + 2*zeta + 2*zeta^2 + 2*zeta^4` with `sqrtNeg7^2 = -7`;
  `rePart`, `imPart` are real, `a = rePart a + imPart a * sqrtNeg7`, and
  `norm a = (rePart a)^2 + 7*(imPart a)^2 = (rePart a)^2 + (2 imPart a)^2
  + (imPart a)^2 + (imPart a)^2 + (imPart a)^2`.
  `SqSum r` = `r` is a list sum of squares of real elements;
  `norm_sqSum : SqSum (norm a)`, `sqSum_add`, `sqSum_real`, `sqSum_of_real_sq`.
* Degree <= 12 canonical reduction mod `Phi_7`: `Raw7`, `Raw13`, `lift`,
  `ofRaw`, `polyMul7`, `reduce13`,
  `reduce13_polyMul7_lift : reduce13 (polyMul7 (lift a) (lift b)) = mul a b`,
  `ofRaw_lift`, and the concrete `reduce13_check` (`zeta * zeta^6 -> 1`).
* Kernel `decide` identities: `zeta_pow7 : pow zeta 7 = one`,
  `phi7_eq_zero : phi7 = zero` (`phi7 = 1 + zeta + ... + zeta^6`),
  `conj_zeta : conj zeta = pow zeta 6`, `zeta_pow8`, `zeta_mul_zeta6`,
  `sqrtNeg7_sq : sqrtNeg7 * sqrtNeg7 = ofRat (-7)`,
  `conj_sqrtNeg7 : conj sqrtNeg7 = neg sqrtNeg7`, `ofRat_one`, `ofRat_zero`.

## Representation and reduction

`structure QC7` has fields `c0 c1 c2 c3 c4 c5 : Rat`.  Multiplication uses the
ordinary degree <= 10 convolution `d0..d10` of two degree <= 5 polynomials
and the reduction (from `zeta^6 = -(1 + zeta + ... + zeta^5)` and
`zeta^7 = 1`):

```
r0 = d0 + d7 - d6      r1 = d1 + d8 - d6      r2 = d2 + d9 - d6
r3 = d3 + d10 - d6     r4 = d4 - d6            r5 = d5 - d6
```

For a raw coefficient vector `p : Raw13` of a polynomial of degree <= 12
(`p0..p12`), `reduce13 p` is the canonical remainder

```
c_j = p_j + p_{j+7} - p_6      (j = 0..5)
```

which encodes `zeta^7 = 1` (`p_{j+7} -> p_j`) and
`zeta^6 = -(1 + zeta + ... + zeta^5)`.  `polyMul7 a b : Raw13` is the
ordinary product of two degree <= 6 raw polynomials `a b : Raw7`; lifting
`QC7` elements into `Raw7` (pad `p6 = 0`) and reducing gives multiplication:
`reduce13_polyMul7_lift`.

## API for w21 / Pod 2 POVM verifier

All names below live in namespace `Pod5.QC7` (full name `Pod5.QC7.<name>`).
The module also installs `Add`, `Neg`, `Sub`, `Mul`, `Zero`, `One`,
`SMul Rat QC7` instances after the proofs so `a + b`, `a * b`, `q • a` work,
and `QC7` derives `DecidableEq`.

| Concept | API |
|---|---|
| Type | `QC7` (`c0..c5 : Rat`) |
| Constants | `zero`, `one`, `zeta`, `ofRat q`, `ofInt n`, `phi7` |
| Arithmetic | `add`, `neg`, `sub`, `mul`, `pow`, `scale q a` |
| Equality / ext | `ext` (6 coefficient equalities), `DecidableEq` |
| Conjugation | `conj`, `Real a := conj a = a`, `norm a := mul a (conj a)` |
| Real/imag | `rePart`, `imPart`, `sqrtNeg7`, `decomp`, `norm_decomp`, `norm_eq_list` |
| Positivity | `SqSum`, `sqSum_add`, `sqSum_real`, `sqSum_of_real_sq`, `norm_sqSum` |
| Raw reduction | `Raw7`, `Raw13`, `lift`, `ofRaw`, `polyMul7`, `reduce13` |

Usage sketch for a cyclotomic POVM certificate:

* encode exact entries of vectors/effects as `QC7` (`ofRat`, `zeta`, `scale`,
  `mul`, `add`, `conj`); Hermitian adjoint uses `conj` on entries;
* identities between closed rational expressions can be checked in the kernel
  by `decide` with the `Rat` operations unfolded (the same local mechanism as
  the `KernelChecks` section); for parametric identities rewrite with the
  proved ring/conjugation laws and finish with `apply ext <;> simp only [...]
  <;> grind` or coordinate-wise `decide`;
* for positivity, use `SqSum`: `norm_sqSum` supplies the rank-one Hermitian
  square, `sqSum_add` combines sums of squares, and `sqSum_real` gives reality.
  This is an algebraic sum-of-squares certificate (valid in every real
  embedding of the maximal real subfield); no analytic `R` is formalized in
  `Init` and none is needed for the algebraic certificate;
* for certificates given as degree <= 12 polynomial products, use `lift`,
  `polyMul7`, `reduce13` and `reduce13_polyMul7_lift`.

## Conjugation/realness note (important correction)

The assignment text says `conj(z)*z` "lies in the rational subfield (real)".
Mathematically it lies in the **maximal real subfield**
`Q(zeta_7)^+ = Q(zeta + zeta^{-1})` (degree 3 over `Q`), not in `Q`:
`Real (mul z (conj z))` holds, and `real_iff` gives the exact three linear
conditions `c1 = 0`, `c2 = c5`, `c3 = c4` for the 3-dimensional real subspace.
The rational subfield `Q` appears as `ofRat q = (q,0,0,0,0,0)`, which is real
(`real_ofRat`).  This module proves the mathematically correct statement.

## Positivity statement actually formalized

`SqSum r` means `r` is a finite sum of squares of `Real` elements:
`∃ l : List QC7, (∀ x ∈ l, Real x) ∧ r = listSum (l.map (fun x => mul x x))`.
`norm_sqSum : ∀ a : QC7, SqSum (norm a)` with the explicit five-square
decomposition `[rePart a, scale 2 (imPart a), imPart a, imPart a, imPart a]`
(from `norm a = rePart^2 + 7 imPart^2` and `7 = 2^2 + 1^2 + 1^2 + 1^2`).
Since each of the three real embeddings of `Q(zeta_7)^+` is an ordering, a
sum of squares is nonnegative in every real embedding.  We did not construct
an ordered/real-closed field or a concrete `R`-embedding in `Init`; the
sum-of-squares form is the formal positivity certificate.

## Kernel `decide` mechanism

The core `Rat.add`, `Rat.mul`, `Rat.sub`, `Rat.neg` are `@[irreducible]`, so
plain kernel reduction cannot evaluate them.  Inside the `KernelChecks`
section only, the module sets
`set_option allowUnsafeReducibility true` and
`attribute [local reducible] Rat.add Rat.mul Rat.sub Rat.neg`.
This lets the kernel unfold the exact rational operations so that the closed
identities above are proved literally by `decide`.  It adds no axioms, no
`native_decide`, no compiled evaluation and no trust; the verifier's
`--rerun-lean` (`lean --json --trust=0`) replay passes.  `Phi_7`, `zeta^7 = 1`,
etc. are exact kernel computations over `Rat` (normalized fractions).

## Evidence

* Compile (Lean 4.32.2, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`):
  `/opt/homebrew/bin/lean qd-p5-w20.lean > compile.log 2>&1; echo $? > exit_code.txt`
  -> exit code **0**, 99 `#print axioms` lines, no errors/warnings.
* `axioms.log` = the 99 `#print axioms` lines from `compile.log`.
* Union of axioms over all 99 public declarations:
  `{propext, Classical.choice, Quot.sound}`; every declaration's axiom set is
  a subset of the allowed set.  (`Pod5.QC7`, `Pod5.QC7.ext`, `Pod5.QC7.neg`
  depend on no axioms.)  Exact per-declaration lists are in
  `lean_manifest.json` / `axioms.log` / `verifier_result.json`.
* Static scan: imports are only `Init`, `Init.Omega`; no `#eval`, no
  `native_decide`, no `sorry`/`admit`, no `axiom` declaration, no forbidden
  tokens (verified by the v1.1.0 static scanner).
* Strict v1.1.0 verifier with independent pinned-Lean replay:
  ```
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round1/pod5_lean/agents/qd-p5-w20/lean_manifest.json \
    --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w20/verifier_result.json
  ```
  -> exit 0; `ok: true`, `accepted_as_certificate: 1`, 416/416 checks passed,
  `status: verified` (see `verifier_result.json`, `verifier.log`).
* `lean_manifest.json` is the strict v1.1.0 `lean_module` manifest:
  `claim_id: pod5r1-qd-p5-w20`, 99 declarations, `lean.command =
  ["/opt/homebrew/bin/lean","qd-p5-w20.lean"]`, `lean.log_path = compile.log`.
* 14 internal proof helpers (`neg_neg`, `scale_neg_left`, `sum_diff_sq`,
  `mul_mul_mul_comm`, `conj_decomp`, `mul_sqrtNeg7_sq_scale`, `norm_decomp_of`,
  `mul_scale2_sq`, `scale4_split`, `scale7_split`, `scale7_eq`, `real_listSum`,
  `listSum_append`, `norm_eq_list`) are `private` (internal to the module and
  not exported); the 99 public API declarations are all in the manifest and
  all carry `#print axioms` output.  Keeping the public manifest list at <= 99
  also stays under Lean's 100-error reporting cap exercised by the verifier's
  baseline-`Init` check.

## Files

`qd-p5-w20.lean`, `compile.log`, `exit_code.txt`, `axioms.log`,
`lean_manifest.json`, `verifier_result.json`, `verifier.log`, `README.md`,
`submission.json`.

## Blockers / honest limitations

* Positivity is formalized as an explicit sum-of-squares certificate in the
  real subfield, not as an analytic inequality in a constructed `R` (Init has
  no real numbers/ordered field).  This is sufficient for algebraic POVM
  positivity (`z * conj z` is a sum of 5 real squares).
* `conj(z)*z` is in the real subfield `Q(zeta_7)^+`, not `Q` (corrected and
  proved exactly via `real_iff`).
* No claim about `alpha*(C7^2)` or the POVM code itself is made here; this
  module is only the exact cyclotomic arithmetic/ring/positivity core.
