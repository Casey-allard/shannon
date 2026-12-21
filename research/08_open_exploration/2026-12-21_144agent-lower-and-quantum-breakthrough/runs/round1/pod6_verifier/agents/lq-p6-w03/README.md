# lq-p6-w03 — CLARABEL-only degree-4 NPA manifest schema + independent residual/dual-eigenvalue verifier prototype

Pod 6 · Round 1 · 2026-12-21 lower-bound / quantum campaign.
Scope: **only** this directory
(`runs/round1/pod6_verifier/agents/lq-p6-w03/`). No other pod files were read
or written, no git commands were run, no packages installed, no GPU.

## Deliverables

| file | role |
|---|---|
| [`NPA_DEGREE4_MANIFEST_SCHEMA.md`](NPA_DEGREE4_MANIFEST_SCHEMA.md) | Precise machine-readable manifest format for Pod-4 degree-4 NPA artifacts; standard form, all required fields, array layout, **exact acceptance inequalities**, certificate-direction rules, limits of what is certified |
| [`npa_degree4_manifest.schema.json`](npa_degree4_manifest.schema.json) | JSON Schema (draft-07) mirror of the doc for tooling |
| [`verify_npa_manifest.py`](verify_npa_manifest.py) | Independent verifier prototype: stdlib + numpy only (no CVXPY/SCS/Clarabel import). Rebuilds every primal block from stored affine coefficients, recomputes objectives, equality/stationarity residuals, duality gap, primal/dual eigenvalues, cross-checks the whole producer receipt, enforces CLARABEL-only + degree 4 + basis/block declarations + claim direction + the claim inequality with a conservative error budget |
| [`make_fixtures.py`](make_fixtures.py) | Generates 29 synthetic fixtures, including a genuine small moment/localizer SDP solved by **CLARABEL via CVXPY** and intentionally bad mutations |
| [`tests.py`](tests.py) | Deterministic self-tests: expected verdict + required reason codes for all 29 fixtures, plus clean-subprocess CLI exit-code checks; writes `results/test_results.json` |
| `fixtures/<name>/{manifest.json,problem_data.npz,solution_data.npz}` | 29 fixtures (3 passing, 26 failing) |
| `results/` | Captured evidence: `toy_clarabel_solve.json`, `test_results.json`, `report_good_*.json`, `report_bad_*.json` |
| [`submission.json`](submission.json) | Evidence-contract record |

## Reproduction commands

All Python is run with the mandated interpreter and environment:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w03
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

# 1. regenerate the toy CLARABEL solve + all fixtures (real CLARABEL, ~1 s)
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_fixtures.py

# 2. run all 29 fixture expectations + CLI checks (writes results/test_results.json)
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error tests.py

# 3. single-manifest CLI (exit 0 = pass, 1 = fail, 2 = usage/unreadable)
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_npa_manifest.py \
    fixtures/toy_good_relaxation_upper/manifest.json \
    --json-out results/report_good_relaxation_upper.json
```

## Evidence (captured runs)

**Toy SDP** (`results/toy_clarabel_solve.json`): `solver_name = CLARABEL`,
`status = optimal`, 9 iterations, value `1.00000000002`; primal point
`x = [1.0000000000166, -1.0000000000332, -0.9999966717785, 2.4363748720480]`;
primal eigenvalues `λ(M) = [-1.2e-11, 0.78724, 3.64913]`,
`λ(L) = [0.48701, 2.94936]`; dual eigenvalues
`λ(Y_M) = [1.38e-11, 8.43e-11, 1.99999]`,
`λ(Y_L) = [1.89e-11, 9.37e-11]`.

**Verifier on good fixtures** (`results/report_good_*.json`):
`PASS`, `u = 1.0000002044`, `L = 0.9999997957`, `err_budget = 2.04e-7`,
`P = 1.0000000000166`, `D = 1.0000000000428`, `||E x - d||∞ = 4.4e-16`,
`||r||∞ = 6.7e-11`, primal block min eig `-1.2e-11`, dual block min eig
`+1.4e-11`, `duality_gap_rel = 2.6e-11`, receipt mismatch list empty.

**Test suite** (`results/test_results.json`): `fixtures 29/29 pass; CLI 6/6
pass; all_pass=True`, exit code 0.

Key negative evidence:

| fixture | exit | reason codes (headline) |
|---|---:|---|
| `bad_solver_scs` (`solver.name="SCS"`) | 1 | `solver_scs_only_rejected`, `solver_not_clarabel` |
| `bad_solver_mixed_name` (`"CLARABEL+SCS"`) | 1 | `solver_scs_only_rejected`, `solver_not_clarabel` |
| `bad_degree3` | 1 | `degree_invalid` |
| `bad_missing_localizer` / `bad_missing_moment_basis` / `bad_missing_moment_block` | 1 | `localizer_basis_missing` / `moment_basis_missing` / `block_role_missing` |
| `bad_nonpsd_dual` (`λ_min(Y_M) ≈ -1e-4`) | 1 | `dual_psd_violation`, `duality_gap_violation` |
| `bad_nonpsd_primal` (`λ_min(L(x)) < 0`) | 1 | `primal_psd_violation` |
| `bad_inconsistent_equalities` | 1 | `primal_equality_violation` (+ gap/psd) |
| `bad_stationarity` (`z` perturbed) | 1 | `dual_stationarity_violation`, `duality_gap_violation`, `claim_not_certified` |
| `bad_objective_tamper` / `bad_receipt_eig_tamper` / `bad_dual_receipt_tamper` / `bad_margin_tamper` / `bad_bound_tamper` | 1 | `receipt_mismatch` |
| `bad_certificate_direction` (upper claim, primal cert) | 1 | `certificate_direction_mismatch` |
| `bad_model_direction` (`relaxation_upper` + lower claim) | 1 | `claim_direction_inconsistent_with_model` |
| `bad_relation_direction` (upper + `>=`) | 1 | `direction_relation_mismatch` |
| `bad_claim_unmet` / `bad_required_margin` | 1 | `claim_not_certified` |
| `bad_hash_mismatch` / `bad_unsafe_path` / `bad_missing_array` / `bad_nonfinite` | 1 | `hash_mismatch` / `unsafe_path` / `array_missing` / `nonfinite_value` |
| `bad_asymmetric_dual` / `bad_solver_status` | 1 | `asymmetric_dual_block` / `solver_status_invalid` |

## Exact acceptance rules (summary; full text in the schema doc)

Fixed constants (`verify_npa_manifest.DEFAULT_TOLERANCES`): `eps_psd = 1e-8`,
`eps_eq = 1e-8`, `eps_stat = 1e-8`, `eps_gap_rel = 1e-7`,
`eps_receipt = 1e-7`.

For `A_i(x) = A0_i + Σ_j x_j A_ij` (symmetrised), `P = c0 + cᵀx`,
`D = c0 + Σ_i ⟨A0_i,Y_i⟩ + dᵀz`, `r = c + Σ_i A_i^*(Y_i) − Eᵀz`,
`e = Ex − d`, `s_stat = max(1, ‖c‖∞, ‖Σ A_i^*(Y_i)‖∞, ‖Eᵀz‖∞)`,
`s_eq = max(1, ‖d‖∞)`, `s_obj = max(1, |P|, |D|)`, pass requires:

1. `λ_min(A_i(x)) ≥ -eps_psd` for every primal block;
2. `λ_min(Y_i) ≥ -eps_psd` for every dual block;
3. `‖e‖∞ ≤ eps_eq · s_eq`;
4. `‖r‖∞ ≤ eps_stat · s_stat`;
5. `|P − D| ≤ eps_gap_rel · s_obj`;
6. every reported receipt value matches recomputation within
   `eps_receipt · max(1, |v_rec|, |v_rep|)`;
7. `solver.name == "CLARABEL"`, `npa_degree == 4`, explicit moment +
   localizer bases/blocks, hashes, claim/relation/direction consistency;
8. error budget
   `err = eps_psd(1 + Σ Tr Y_i) + eps_stat s_stat (1 + ‖x‖₁) + eps_eq s_eq (1 + ‖z‖₁) + eps_gap_rel s_obj`
   and `U = D + err` (upper) / `L = P − err` (lower); the claim must satisfy
   `U + required_margin ≤ value` (upper `<=`), `<` (upper `<`),
   `L − required_margin ≥ value` (lower `>=`), `>` (lower `>`).

**Certificate direction:** for `model.bound_type = "relaxation_upper"` (Pod-4
NPA, `quantity ≤ SDP_opt`) only an `upper` claim is allowed and it requires
`certificate.direction = "dual"` (dual feasible point ⇒ `SDP_opt ≤ D`); a
primal point (⇒ `SDP_opt ≥ P`) is a lower bound on the SDP value and does not
certify a lower bound on `alpha*`. For `sdp_optimum`, upper→dual,
lower→primal; for `restriction_lower` (`SDP_opt ≤ quantity`) only lower/primal.

## Integration notes for the lead (`checks/verify_lower_and_quantum.py`)

`verify_npa_manifest.py` was written to be lifted/copied unchanged into
`checks/` (it has no dependency on this directory or on CVXPY):

```python
import verify_npa_manifest as V
report = V.verify_manifest_file(path_to_manifest_json)   # returns dict, never raises on bad input
ok = report["ok"]; codes = [r["code"] for r in report["reasons"]]
```

* Public API: `verify_manifest_file(manifest_path, tol=None)`,
  `validate_structure(manifest)`, `evaluate_arrays(...)`,
  `reported_sections_from_computed(computed, claim)`,
  `DEFAULT_TOLERANCES`, `SCHEMA_VERSION`, `DIRECTION_MAP`.
* CLI `verify_npa_manifest.py MANIFEST [--json-out OUT]` → exit 0 pass /
  1 fail / 2 unreadable.
* Discovery suggestion: any manifest with
  `"kind": "npa_sdp_certificate"` / `"schema_version": "npa-degree4-manifest/1.0"`
  under Pod-4 upper directories should be passed through
  `verify_manifest_file`; all fixtures here cover the self-test bad cases
  required by the campaign brief (SCS-only, non-PSD dual/primal, inconsistent
  residual, wrong direction, tampered receipt, wrong degree, missing
  localizer/basis).
* Producers can fill the reported sections consistently with
  `V.reported_sections_from_computed(V.evaluate_arrays(...), claim)`.
* **Boundary of certification:** the verifier certifies the SDP certificate
  arithmetic and claim implication; it does **not** verify the mathematical
  reduction `alpha*(C7⊠²) ≤ SDP_opt` (word-to-moment correspondence, `2x2`
  clique localizers, normalization). That remains a separate human/proof audit
  item at sync (recorded in `claim.model_reduction`).

## Limitations / blockers

* Numerical (float64) tolerances with an explicit conservative error budget;
  no exact rational/interval dual certificate — honest status `numerical`.
* Dense `Acoef` arrays assumed (fine for the toy and for `npa2_sdp.py`-scale
  symmetry-reduced SDPs; a sparse/compressed storage extension is not
  implemented in this prototype).
* The `provenance`/`solver.name` fields are declarations; independence comes
  from recomputing the certificate from the hashed arrays. A mislabelled SCS
  artifact would still have to pass every numeric threshold, which its
  residual/PSD floors typically violate.
* No Pod-4 artifacts were read (Round-1 isolation); no claim about
  `alpha*(C7⊠²)` is made here. This work proposes no upper-bound bucket and
  avoids all closed Buckets 1–37 (it is verification infrastructure only).
