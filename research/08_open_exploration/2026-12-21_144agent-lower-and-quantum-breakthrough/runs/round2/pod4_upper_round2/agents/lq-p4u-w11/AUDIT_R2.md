# Round-2 receipt red-team audit — seat 11 (`lq-p4u-w11`)

**Task:** R2-5 (shared `task-32`), Pod 4 Upper, tree `tree-cf3b9aaf4be9b9c1`.
**Final refresh:** 2026-12-20 23:25 EST. **Write scope:** only
`runs/round2/pod4_upper_round2/agents/lq-p4u-w11/`; Round-1 read-only.
**Environment:** locked interpreter
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
(Python 3.15.0, numpy 2.5.4, cvxpy 1.9.4, clarabel 0.11.1, scs 3.4.0).

## Verdict

**No valid degree-4 CLARABEL certificate was obtained in Round 2 by cutoff.
`alpha*(C7⊠²) ≤ 10` is NOT proved; `alpha*(C7⊠²) ∈ {10,11}` remains open. No
SCS results were used by any R2 solver run.** The full 4,957-variable K-lift
`maxp` CLARABEL runs timed out after one iteration (w06) or were still running
(w05, lead), and every saved mode-X/mode-E point has huge negative primal PSD
block eigenvalues. A complete `npa_degree4` manifest was nevertheless built
from the best saved CLARABEL point (w02 mode-X m=11, `maxp_default`) and
submitted to Pod 6's shared verifier; it is **REJECTED** (`accepted: false`,
`ok: false`), exactly as an honest failure audit should record.

## 1. Independent recomputation of saved CLARABEL data (w02 mode-X m=11)

`scripts/recheck_w02.py` rebuilt w02's mode-X m=11 SDP data in memory using
w02's read-only scripts (412 variables, 22 realified PSD blocks, 53 equality
rows, 44 inequality rows, 154,666 coefficients nnz) and recomputed everything
from the saved `x/z/s` vectors in `run_X_m11_arrays.npz`.

**Hashes:** all `x`, `z`, `s` SHA-256 digests match the JSON digests and all
shapes/l2 norms match (`array_hashes[*].matches_json: true`).

| run | CLARABEL status | p | eq res | ineq viol | primal min block eig | dual min block eig | dual stationarity ∞ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `maxp_default` | NumericalError | 2.8066640700126185e−5 | 3.5537574598613484e−8 | 1.3794359743115778e−5 | **−35.369409179721806** | +0.0031119567401487343 | 0.40750685825062366 |
| `maxp_tight_none` | NumericalError | 9.74955057732936e−6 | 1.3810357429178003e−12 | 9.145406312810249e−6 | **−26.239674833667696** | +5.899913879098728e−6 | 0.7660138942813502 |
| `phase1_colnorm_blockscale` | AlmostSolved | 2.9784323017303083e−9 | 3.776769871531867e−15 | 3.06168238074353e−10 | **−0.17612392301110066** | +8.472697053563234e−12 | 5.216236060645585e−6 |

All 22 primal block minimum eigenvalues, all 22 dual block minimum
eigenvalues, primal residuals and dual objective/stationarity reproduce w02's
`run_X_m11.json` values (see `outputs/w02_X_m11_independent_recheck.json`).
Raw CLARABEL objectives: `maxp_default` primal −2.806664070012618e−5, dual
−0.015168027118196419; `maxp_tight_none` primal −9.74955057732936e−6, dual
−6.526623162983288e−5; `phase1` primal 2.6977109550003953e−10, dual
−1.195940646233548e−12.

**Verdict on these three points: not feasible, not dual-feasible, not a
certificate.** The best objective margin to 11 is meaningless because the
points violate primal PSD by 35.4 (or 0.176), inequality constraints by
>1e−6, and dual stationarity by >5e−6 to 0.77. `AlmostSolved` in CLARABEL is
not infeasibility and the primal point is far from PSD.

Other w02 mode-E m=11 saved data (`run_E_m11.json`, 1,855 variables): both
runs `NumericalError`; `maxp_default`: p=2.1262854023088956e−6, primal min
eig **−0.1775866839354402**, ineq violation 2.3839e−6, dual min eig
+3.9866e−5, stationary 0.03694; `maxp_tight_none`: p=4.5535247847806677e−7,
primal min eig **−0.043906198856165715**, ineq violation 3.2342e−6, dual min
eig +3.2565e−6, stationarity 0.13208. No certificate.

w02 mode-X m=10 positive-control attempt: `maxp_default` NumericalError
primal min eig −59.36; `maxp_tight_none` AlmostSolved but primal min eig
−173.30. The mode-X relaxation is numerically unusable at this scale in this
environment (not a certificate either way).

## 2. Full 4,957-variable K-lift CLARABEL outputs

Exact exported structure (w06 `outputs/structure_checks.json`,
`outputs/sdp_export/m10,m11/SHA256.json`; read-only): 4,957 variables; 22 PSD
blocks with realified dimensions `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`
(total svec rows 19,496); 53 equality rows (rank 27), 44 inequality rows
(rank 21); conic A shape `[19593,4957]`, nnz 749,500; exported files carry
SHA-256 manifest. This is a genuine exact model export, but **no solution**.

- **w06 direct CLARABEL, m=10** (`direct_m10_maxp.json`, 577.15 s wall, status
  **MaxTime**, 1 iteration): obj_val_primal **−0.017532219051615734**,
  obj_val_dual **−0.5158269342834967**, p=0.017532219051615734,
  r_prim=0.475591559565622, r_dual=7.8603408389217595,
  primal eq max 1.5021e−14, primal ineq violation 0.0016520333422305952,
  min primal PSD eig **−1.9461965029046802**, min dual PSD eig
  **−15.63126773059396**, dual stationarity ∞ **203.70671211498038**.
- **w06 direct CLARABEL, m=11** (`direct_m11_maxp.json`, 589.23 s wall, status
  **MaxTime**, 1 iteration): obj_val_primal **−0.016892194851244376**,
  obj_val_dual **−0.5113152647603648**, p=0.016892194851244376,
  r_prim=0.475345447309066, r_dual=7.90722055625765,
  primal eq max 5.3249e−14, primal ineq violation 0.0023711975446639682,
  min primal PSD eig **−1.954159857746391**, min dual PSD eig
  **−16.515589017933916**, dual stationarity ∞ **203.52746237579788**.
  Both runs saved x/z arrays and block hashes, for future diagnostics; neither
  point is anywhere near feasible and neither yields a dual bound.
- **w05 primary solver**: m=10 K model built in 187.2 s (4957 vars, 22 blocks,
  block svec counts, 53 eq / 44 ineq; `outputs/build_m10.json`); the
  `m10_maxp_colnorm_blockscaled` CLARABEL solve was still running with no
  captured solution at cutoff. No m=11 solve output was saved.
- **lead K m=11**: build log shows 4957 vars/22 blocks; solver process still
  running with no captured result at cutoff.
- w03 independently echoed the shared-verifier rejection of our w11 rejected
  manifest (`outputs/pod6_on_w11_rejected_manifest.json`, read-only).

## 3. Complete `npa_degree4` manifest built from the best saved point — REJECTED

`scripts/build_rejected_manifest.py` built
`outputs/rejected_npa_degree4_w02_X_m11.json` (complete schema: manifest_kind
`npa_degree4`, claim_id `w02-modeX-m11-maxp-default-REJECTED-receipt`,
claim_type `upper`, level 4, definition, solver name `CLARABEL` with status
`NumericalError`, objectives primal/dual/gap, non-empty residuals,
`psd_min_eigenvalues`, `dual_receipt` with threshold 11.0, margin
11.015168027118196, claimed_dual_objective −0.015168027118196419,
claimed_min_eigenvalue +0.0031119567401487343 and the 22 recomputed dual block
minimum eigenvalues). It is sourced from w02 saved vectors with array SHA-256
digests and our independent recheck; it is explicitly **not a claim of an
exclusion**, only a rejection fixture.

Pod 6 `checks/verify_lower_and_quantum.py --manifest
outputs/rejected_npa_degree4_w02_X_m11.json` (return code 1):
`ok: false`, `accepted: false`, `status: "rejected"`. Failed checks:

```
solver.status_decisive
objectives.primal_dual_agreement
residuals.bounded
psd.min_eigenvalues_bounded
```

Raw shared-verifier output saved to
`outputs/pod6_verifier_on_rejected_w02_manifest.json`. No accepted
`npa_degree4` manifest exists in the upper half.

## 4. Solver discipline / overclaims / blockers

- **No SCS-only claims in R2.** w02 runs use the direct CLARABEL API only
  (`solver: "CLARABEL"`); w05/w06/lead use direct CLARABEL only. The only SCS
  mention in the tree is in the read-only Round-1/w03 baseline audit cache,
  not in a R2 certificate.
- **No overclaim found.** All saved statuses are `NumericalError`,
  `AlmostSolved` (with infeasible primal), or `MaxTime`; no worker claimed
  `alpha* ≤ 10`.
- **No dual/eigenvalue certificate** was produced: w02 dual block envelopes
  are positive but stationarity is 5e−6–0.77 and primal is strongly infeasible;
  w06 dual min PSD eig is −15.6/−16.5 and stationarity 203; w05 produced no
  point.
- **Blocking issues:** the full K lift at 4,957 vars / 19,593 rows needs
  substantially more iterations/time and/or a better-conditioned scaled or
  sector-reduced formulation; CLARABEL stalls at iteration 1 on the full K
  model, while mode X/E are numerically unstable (primal block min eig
  −26 to −59). An exact/interval dual rounding route needs a dual-feasible
  point first; none exists. The strip/Gap Lemma remains unproved.
- **Reproducibility assets:** w06 exported the exact sparse SDP matrices and
  SHA-256 manifest for m=10/m=11; w02 saved full x/z/s arrays with hashes for
  modes X m=10/m=11 and E m=11; w05 saved build metadata for m=10. These are
  sufficient for independent receipt checking once a solver actually returns
  an optimal/feasible point.

## 5. Artifacts in this agent dir

| Artifact | Content |
| :--- | :--- |
| `receipt_checker.py` | copied/adapted Round-1 checker (sdp_receipt_v1 + `npa_degree4` evaluator + audit/monitor) |
| `selftest_receipt_checker.py` | 7/7 PASS under locked env (`outputs/selftest_run.txt`) |
| `scripts/monitor_r2.py` | read-only R2/Round-1 file monitor (`outputs/monitor_r2.json/log`) |
| `scripts/recheck_w02.py` | independent rebuild/re-evaluation of w02 mode-X m=11 saved arrays (`outputs/w02_X_m11_independent_recheck.json/log`) |
| `scripts/build_rejected_manifest.py` | builds rejected manifest and runs Pod 6 verifier (`outputs/rejected_npa_degree4_w02_X_m11.json`, `outputs/pod6_verifier_on_rejected_w02_manifest.json`) |
| `AUDIT_R2.md`, `README.md`, `submission.json` | audit report, reproduction instructions, evidence contract |
