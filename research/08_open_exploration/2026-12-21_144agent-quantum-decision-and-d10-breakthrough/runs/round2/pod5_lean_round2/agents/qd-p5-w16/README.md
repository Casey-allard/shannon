# qd-p5-w16 — Round 2: exact `rational_farkas` certificate semantics in Lean 4.32.2

## Status

- Round 2, Pod 5 (Lean 4.32.2 certification), task-45 priority A.
- Read the corrected Pod-1 VQ interface (`runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md`)
  and the exact `checks/verify_rational_farkas.py --schema`. The withdrawn pre-fix
  VQ sign-bug export is **not** used or certified anywhere here.
- `qd-p5-w16.lean`: standalone, imports only `Init` and `Init.Omega`; fresh compile
  `/opt/homebrew/bin/lean qd-p5-w16.lean` exit `0` (`compile.log`, `exit_code.txt`).
- Strict Lean verifier v1.1.0 with `--manifest lean_manifest.json --rerun-lean`:
  **accepted / verified**, `164/164` checks passed, `36` declarations (`verifier_result.json`).
- All `36` exported theorems are in `axioms.log`; every axiom subset is contained in
  `{propext, Classical.choice, Quot.sound}`; no `sorryAx`; static forbidden-token scan clean.
- A concrete Python `rational_farkas` fixture matching Lean Fixture B passes
  `checks/verify_rational_farkas.py`: `ok: true`, accepted as exclusion certificate,
  `21/21` checks (`fixture_rational_farkas.json`, `fixture_verifier_result.json`).

## What is formalized

The module formalizes exactly the algebraic semantics of a `rational_farkas`
`infeasibility_farkas` certificate for the verifier's primal system:

- `B` rational symmetric PSD blocks `X_b` of sizes `n b`, and `V` free variables `z_v`;
- for `k = 0..L-1`:
  `sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k`,
  where `<C, X> = sum_i sum_j C_{i,j} X_{i,j}` (`Pod5.matInner`);
- certificate `y : Fin L -> Rat` with
  - `S_b := sum_k y_k C_{b,k}` PSD for every block, represented by exact rational
    weights/vectors `S_b = sum_t w_{b,t} v_{b,t} v_{b,t}^T` (`w >= 0`) or by an
    exact rational `L diag(D) L^T` factorization with `D >= 0`,
  - `sum_k y_k F_{v,k} = 0` for every free variable `v`,
  - `sum_k y_k rhs_k < 0`.

Main exported theorems (all in namespace `Pod5`):

- `no_feasible_of_rational_farkas`: general `B` blocks, `L` equations, `V` free
  variables; weights/vectors PSD factors for `S_b`; concludes
  `¬ ∃ X z, (∀ b u, 0 ≤ quadForm (X b) u) ∧ equations`.
- `no_feasible_of_rational_farkas_ldl`: the same conclusion using the verifier's
  `L diag(D) L^T` factor form for each `S_b`.
- `farkas_sum_identity`: multiplying the equations by `y` and summing yields
  `y.rhs = sum_b <S_b, X_b> + sum_v (sum_k y_k F_{v,k}) z_v`.
- `matInner_weightedOuter`: `<sum_t w_t v_t v_t^T, X> = sum_t w_t (v_t^T X v_t)`.
- `matInner_weightedOuter_nonneg`: if `w >= 0` and `X` is PSD then the pairing is `>= 0`.
- `ldlMatrix_eq_weightedOuter`: an `L diag(D) L^T` factor is a weighted sum of
  rank-one terms with weights `D` and vectors the columns of `L`.
- `sum_nonneg_contradiction`, `sumFin_nonneg`, `matInner_sum_left`,
  `matInner_scale_left`, `matInner_outer_eq_quadForm`, etc.

Soundness proof: expand `y.rhs` via `farkas_sum_identity`; use stationarity to kill
the free-variable sum; rewrite each `<S_b, X_b>` as a nonnegative weighted sum of
quadratic forms of the PSD `X_b`; conclude `0 <= y.rhs`, contradicting `y.rhs < 0`.

## Kernel-checked concrete fixtures

- `fixture_two_blocks_no_feasible`: two scalar PSD blocks `X_0, X_1`, one free
  variable `z`; equations `2 X_0 + z = -2`, `3 X_1 - z = 1`; certificate
  `y = (1,1)` with `S_0 = 2`, `S_1 = 3`, stationarity `1 - 1 = 0`, `y.rhs = -1 < 0`.
- `fixture_block_no_feasible`: one 2×2 PSD block, one free variable; equations
  `<diag(2,0), X> + z = -2`, `<diag(0,3), X> - z = 1`; certificate `y=(1,1)`,
  `S = diag(2,3) = 2 e_0 e_0^T + 3 e_1 e_1^T`.
- `fixture_block_no_feasible_ldl`: the same 2×2 fixture using `S = I diag(2,3) Iᵀ`
  through `no_feasible_of_rational_farkas_ldl`.
- Arithmetic and factorization checks are closed by kernel reduction (`decide` /
  `decide +revert` after `Rat.add_def`, `Rat.mul_def`, `sumFin` unfolding).
- `fixture_rational_farkas.json` is the Python `rational_farkas` manifest for the
  2×2 fixture; `verify_rational_farkas.py` accepts it as an exclusion certificate.

## Files

- `qd-p5-w16.lean` — standalone Lean module (sha256 in `lean_manifest.json`)
- `compile.log`, `axioms.log`, `exit_code.txt`
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `verifier_result.json`, `verifier_stdout.log`, `verifier_stderr.log`
- `fixture_rational_farkas.json`, `fixture_system.json`,
  `fixture_verifier_result.json`, `fixture_verifier_stdout.log`,
  `fixture_verifier_stderr.log`
- `README.md`, `submission.json`

## Blockers

None. No Pod-1 VQ certificate was asserted; the module is semantics-ready for any
corrected `rational_farkas` manifest.
