# qd-p2-w17 — Exact cyclotomic Q(zeta7) arithmetic and lifting/verification pipeline

**Agent:** `qd-p2-w17` · **Pod:** `pod2_quantum_lower`
**Assignment:** Exact cyclotomic Q(zeta7) arithmetic and lifting/verification pipeline
**Write root:** `runs/round1/pod2_quantum_lower/agents/qd-p2-w17/`
**Status:** computer-assisted (exact arithmetic + lifting pipeline); **no m=11 code, no residual <1e-12 claim, no accepted m=11 certificate**.

## 0. Headline

1. **Exact Q(zeta7) arithmetic engine implemented in pure Python** (`Fraction` only, no sympy):
   add/sub/mul/inverse via extended Euclid modulo `Phi7 = z^6+...+1`, independent
   norm inverse, Frobenius automorphisms `sigma_k: z -> z^k`, conjugation, trace,
   norm, realness, real subfield `Q(t)` (`t = z+z^-1 = 2cos(2pi/7)`, minimal
   polynomial `t^3+t^2-2t-1`), exact sign oracle by rational interval bisection,
   and exact Hermitian PSD via `LDL^H` elimination over `Q(zeta7)`.
   All selftests (`outputs/selftest_report.json`) pass: field laws/Frobenius/
   trace/norm/inverse, real-subfield round trip + sign oracle, exact PSD vs numpy
   + negative/singular/non-Hermitian controls.
2. **Exact d=7 Weyl operators over `Z[zeta7]` verified Boolean-exact**
   (`outputs/covariant_exact_report.json`, `exact_weyl_matrix_audit`):
   `Z, X` unitary; `ZX = z XZ`; all 49 `D_{a,b}` unitary; `D_{0,0}=I`;
   `D_{a,b}D_{c,d}=z^{-cb}D_{a+c,b+d}` on all 2401 pairs (monomial action;
   dense sample too); `D_{a,b}^m = z^{-ab m(m-1)/2}D_{ma,mb}` and `D^7=I`
   all 49; `Tr(D_{a,b}^H D_{c,d}) = 7 delta` on all 2401 pairs (dense sample
   cross-check). **All Weyl audit Boolean flags are True.**
3. **56 exact stabilizer/character projectors**: for the 8 lines `H=<(a,b)>`
   and `j=0..6`, `P_{a,b;j}=(1/7) sum_{m=0}^6 z^{-jm} D_{a,b}^m`.
   All 56 are Hermitian, idempotent, trace one, exact PSD rank one; within each
   line orthonormal and sum to `I_7`; across different lines
   `Tr(P Q)=1/7` exactly. (`exact_stabilizer_projector_audit.all_ok = true`.)
4. **Candidate exact Weyl-covariant families tested with exact Boolean verifier**
   (13 tests: **6 exact PASS, 7 exact FAIL**):
   - PASS: full Weyl-orbit `m=1` stabilizer code (`r=7`, `rho=I_7/7`);
     translated line-support `m=1,2,3` (rows separated by cyclic distance 2,
     `H=<(1,0)>`, `r=7`, `rho=T_H(P)` rank 2); line-support diagonal `m=1`;
     classical independent-set control `m=10, r=2`.
   - FAIL: full Weyl-orbit `m=7` (one stabilizer basis), `m=8` (one per line),
     `m=11` mixed stabilizers, `m=11` generic exact rank-one vectors — all fail
     cross-message zero products at confusable pairs (rank obstruction at a
     fixed site: 11 rank-one effects cannot be pairwise orthogonal in C^7);
     adjacent-row line-support `m=2`; diagonal-line `m=2`; intentional bad
     `m=11` independent-set control.
   - **No tested exact family gives m=11.** `summary.any_exact_m11_pass = false`.
5. **Numerical-to-algebraic lifting/readiness pipeline** (`scripts/lift_z7.py`):
   independent numeric residual audit (hermiticity, PSD min eig, trace,
   completeness, cross products over all 441 ordered confusable pairs), entry
   reconstruction over `Q(zeta7)` by:
   (a) `Fraction.limit_denominator` rational reconstruction,
   (b) exhaustive common-denominator search over real subfield `Q(t)` with
   exact least-squares rounding of the constant coefficient,
   (c) pure-Python LLL integer-relation lift for general K entries,
   then exact verification via `verify_ensemble_exact`, readiness report, and
   `povm_code` manifest packager (`arrays.npz`, `manifest.json`,
   `exact_certificate.json`) invoking the shared verifier.
   - Synthetic exact cyclotomic control `m=3, r=2` over `Q(zeta7)` with genuine
     zeta off-diagonals `beta^{7x+y}=(1/14)[[1,z^{-x}],[z^x,1]]`,
     `rho=I_2/2`, rows `y in {0,2,4}`: exact report PASS; clean float64 lift
     reconstructs 592/592 entries with entry residual max 0.0, `EXACT_VERIFIED`,
     and lifted exact arrays equal original exact arrays.
   - Same control with deterministic `1e-10` noise: max entry residual
     `1.677e-10`, lift still exactly recovers original (`EXACT_VERIFIED`, equal).
     With `1e-3` noise: exact screen fails as expected (max residual 0.5011;
     status `LIFT_RECONSTRUCTED_EXACT_SCREEN_FAILED`).
   - Prior rational `m=10, r=2` control: clean float64 lift 1964/1964 entries,
     max entry residual 0.0, `EXACT_VERIFIED`, equals original exact.
   - Packaged cyclotomic control via `povm_code` schema: shared verifier exit 0,
     `ok=true`, `status=checked_noncertificate`, `accepted=false`, zero failed
     checks (rho min eig 0.5, effects min eig ~-2.8e-17, completeness
     Frobenius max `1.57e-16`, orthogonality 0.0; `povm_control` only, not m=11).
   - Readiness probe on prior best numeric `gns_r36` (read-only input, m=11,
     r=36): numeric `residual_metric = 8.600605425766605e-06` (sum residual
     `1.04e-16`, cross-product Fro max `8.6006e-6`, min eig rho
     `2.09e-18`, min eig beta `-6.41e-19`), **fails the <1e-12 gate**.
     12 largest entries LLL-reconstructed with sample max residual
     `6.80e-9` (median `1.49e-10`) — these are only approximate algebraic fits,
     NOT exact certificates; full lift not attempted because numeric gate
     failed. `ready_for_m11_claim = false`.
6. **Honesty:** `Q(zeta7)` is dense in C over Q, so a small entry residual alone
   is not proof; only `exact_pass` from exact Fraction verification counts.
   Controls are `povm_control` only. `alpha*(C7⊠²) in {10,11}` is unchanged.

## 1. Scripts

| script | purpose |
|---|---|
| `scripts/zeta7.py` | exact Q(zeta7) field arithmetic, xgcd inverse, norm inverse, Frobenius/sigma, trace, norm, real subfield, sign oracle, exact PSD (`LDL^H`), matrix helpers. |
| `scripts/weyl7.py` | exact d=7 clock/shift/Weyl operators, multiplication/power/trace identities, 56 stabilizer/character projectors and exact audits. |
| `scripts/exact_povm.py` | exact Boolean POVM ensemble verifier (`rho`, `beta_i^u` over K; Hermitian, trace 1, exact PSD, completeness, zero products at 441 ordered confusable pairs), exact<->float conversion, prior rational JSON loader. |
| `scripts/covariant_exact.py` | constructs and exactly tests full Weyl-orbit, translated line-support and independent-set families; writes `outputs/covariant_exact_report.json`. |
| `scripts/lift_z7.py` | numeric residual audit, rational/real-subfield/LLL Q(zeta7) entry reconstruction, ensemble lift, readiness probe CLI, `povm_code` manifest packager + shared verifier call. |
| `scripts/run_selftests_and_lift.py` | deterministic selftests + synthetic exact lift demos + shared-verifier control packaging + prior-candidate readiness probe. |

## 2. Outputs

- `outputs/covariant_exact_report.json` — exact Weyl audit, stabilizer projector
  audit, 13 exact covariant family tests, summary.
- `outputs/selftest_report.json` — arithmetic/PSD/Weyl/stabilizer selftests.
- `outputs/lift_selftests.json` — clean/noisy lift demos, equality checks,
  shared-verifier package result.
- `outputs/readiness_prior_gns_r36.json` — readiness probe on prior `gns_r36`.
- `outputs/povm_code_manifest_template.json` — shared-verifier manifest template.
- `outputs/controls/zeta_m3_r2_control/` — `arrays.npz`, `manifest.json`,
  `exact_certificate.json`, `package_report.json`, `shared_verify.json`.
- `logs/covariant_exact.log`, `logs/selftests_and_lift.log`.

## 3. Reproduction

```bash
cd runs/round1/pod2_quantum_lower/agents/qd-p2-w17
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/covariant_exact.py outputs
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/run_selftests_and_lift.py
# readiness probe on any candidate .npz:
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/lift_z7.py \
  --npz ../../../round2/.../candidate.npz --out-json readiness.json
```

## 4. Limits / falsifiers

- No m=11 code was constructed; no exact lift of any m=11 numeric near-candidate
  is claimed. A valid m=11 ensemble whose exact lift passes
  `verify_ensemble_exact` AND whose float residual is <1e-12 would supersede
  this no-m=11 report; then `pack_povm_manifest(..., claim_type="povm_m11_code")`
  produces the `povm_code` manifest for the shared verifier.
- The exact Boolean reports are deterministic; a failing exact check is
  witnessed by a nonzero product / non-PSD pivot / failed completeness entry in
  the JSON reports.
