# Audit of prior w11 rejected `npa_degree4` manifest

- Manifest: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w11/outputs/rejected_npa_degree4_w02_X_m11.json`
- Claim id: `w02-modeX-m11-maxp-default-REJECTED-receipt`
- Shared verifier v1.1.0: **ok=False**, **accepted=False**, status `rejected`
- Failed 4 of 26 checks: `solver.status_decisive`, `objectives.primal_dual_agreement`, `residuals.bounded`, `psd.min_eigenvalues_bounded`

## Failed checks and exact reasons

### `solver.status_decisive`

CLARABEL terminated with status 'NumericalError' (12 iterations, 76 s) on the mode-X m=11 run. The shared verifier accepts only status in {optimal, optimal_inaccurate, solved}; 'NumericalError' is not a decisive solve. The raw CLARABEL primal point is therefore not a solution of the SDP.

### `objectives.primal_dual_agreement`

primal=-2.806664070012618e-05, dual=-0.015168027118196419; |primal-dual|=0.015139960477496292 exceeds 1e-6*max(1,|p|,|d|)=1e-06. Both numbers are also p=tau(A_a)-scale values (~1/49 at m=10), NOT an alpha*(C7^2) bound.

### `residuals.bounded`

The manifest reports residuals beyond the 1e-6 tolerance: dual_stationarity_linf=0.40750685825062366, primal_inequality_max_violation=1.3794359743115778e-05, primal_psd_violation_abs_min_eig=35.369409179721806. Only primal_equality_max_abs=3.5537574598613484e-08 is within tolerance. A dual vector with stationarity residual 0.41 is not dual feasible.

### `psd.min_eigenvalues_bounded`

psd_min_eigenvalues.primal_min_block=-35.369409179721806 < -1e-7: the reported primal PSD blocks are massively non-PSD (min eigenvalue -35.37). The dual block envelope (+0.00311) alone does not make the point a certificate.

## Deeper semantic findings (not enforced by the shared verifier)

- **dual_receipt uses a scalar eigenvalue list, not hash-bound matrices** — dual_receipt.eigenvalues is a list of 22 scalar minimum eigenvalues of the dual blocks. The shared verifier accepts such a list, but it carries no matrix data/hashes and no stationarity check, so it cannot establish PSD of any dual slack matrix by itself.
- **threshold/margin bookkeeping is not an alpha* bound** — margin = threshold(11.0) - dual(-0.015168027118196419) = 11.015168027118197 >= 1e-6 passes arithmetically, but the objective is maximize p=tau(A_a) (p~1/49 at m=10), not alpha*. A genuine exclusion needs an exact dual certificate with D <= 0 (or Farkas infeasibility for m=11), not 11 - D > 0.
- **no claimed_bound and no exact / rational certificate attached** — The manifest has no claimed_bound <= 10 and no rational Farkas package. Pod 6's exact rational_farkas verifier is the only route to an exact exclusion; this float-only manifest cannot be one.
- **primal is not feasible (PSD violation 35.37), so no strong duality** — CLARABEL NumericalError trajectory; dual stationarity residual 0.41. The saved point is not feasible, not dual feasible, and not optimal.
- **relaxation level / model caveat** — mode X = old degree-3 blocks + L_{H^2} only (412 vars); it is a relaxation of the fuller K master lift (4,957 vars, 22 blocks), not the tightest model. Even a valid mode-X exclusion would need the model to be an outer relaxation of true protocols (it is), but this point is not one.
- **honesty of the artifact itself** — claim_id contains 'REJECTED-receipt' and note says it is not a claim; the prior author did NOT overclaim. The rejection is the correct, honest outcome; 0 valid certificates exist in the prior Round-2 upper outputs.

## Bottom line

REJECTED, correctly. Four shared-verifier checks fail (solver.status_decisive, objectives.primal_dual_agreement, residuals.bounded, psd.min_eigenvalues_bounded) and the artifact is not and does not claim to be an exclusion certificate. No accepted npa_degree4 manifest exists in the prior Round-2 upper outputs.
