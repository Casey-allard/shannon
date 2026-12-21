# Round-2 independent red-team audit of the V_Q-strengthened model (`qd-p1-w16`)

- **Generated:** 2026-12-21T12:05:24.873367-05:00 by `qd-p1-w16`; tree `tree-a7e8c2de89848c9d`, shared task `task-41`, pod `runs/round2/pod1_quantum_upper_vq`
- **Scope:** `runs/round2/pod1_quantum_upper_vq/model/` corrected export (VQ tail = −R), Round-2 scripts/receipts, conventions/hashes, hygiene. Corrected export only; pre-erratum runs recorded/withdrawn.
- **Bottom line:** corrected VQ model export is structurally valid and hash-consistent; K_V is a valid Gram localizer and is violated at the Round-1 SCS candidate by −0.0426223 as expected. **No alpha*(C7⊠²)≤10 certificate exists**; honest open.

## 0. Pass/fail

| Audit item | Status | Evidence |
|---|---|---|
| Hash manifest (21 declared files) | **PASS** | bad 0; missing 0; manifest sha ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a (announced ab7f1a54…); interface sha ef401409c9ff2e78b9196b0ca7da5238b1480d7d77b16cfbb201b6714d29cb81. Extra later files in model/ not in this manifest: 20 (w03 VQ_exact_rational_*, VQM3_*). |
| 32 blocks dims/labels/coeffs; 33048=19496+13552 rows | **PASS** | dims/labels match prior 22 + VQ 10; old rows == prior A_psd exactly; VQ rows == −VQ_blocks_rowmajor exactly (corrected sign A=−R); b_psd nonzero [3444]=1; b_ineq prior; q=−e_p. |
| row-major vs col-major svec permutation | **PASS** | stored perm equals independently computed blockwise row→column upper-triangle order; full & reduced colmajor == rowmajor[perm] exactly. |
| 749 equality rank and T (4208) | **PASS** | E793 = 53 old (−w06 A_eq) + 552 single-entry zero rows at the 552 reference zero columns + 188 sum-rule rows; rank mod two primes = 749; E749=E793[keep]; T (4957×4208) equals Round-1 w04 exact parameterization; E793@T=0 exact (float & integer den-8); rank(T)=4208=4957−749; free rows identity. |
| 44 inequalities rank 21 | **PASS** | equal prior A_ineq; rank 21 mod two primes; b_ineq only row 1=1 (44-row set not minimal; 25 rows redundant modulo equalities per Round-1 audit — keeping them sound). |
| Explicit-zero bloat | **PASS** | total explicit zeros across all model sparse arrays = 0 (stored nnz == true nnz everywhere). |
| K_V Gram validity / independent rebuild | **PASS** | explicit d=2 self-adjoint operator Gram test PSD (min eig ≥ −1e-10); explicit valid Hales m=10 protocol K_V 982×982 PSD; independent full 1080×1080 rebuild matches exported 10-block spectra on SCS candidate (max diff 8.6e-9, float32) and random x (rel diff <1e-6). |
| Adversarial Round-1 SCS candidate | **PASS** | full K_V min eig -0.0426222974773; exported VQ min -0.0426222975257; matches interface −0.042622297525739636; violated as expected. |
| Receipts/claims/erratum | **PASS_HONEST_NEGATIVE** | 7 manifests (0 accepted-upper; toy/selftest + 1 diagnostic rational_farkas); 15 solver receipts all SCS diagnostics or CLARABEL NumericalError; 0 valid-receipt stale pre-erratum refs; 0 overclaims. |
| Hygiene/protected/kill-list | **PASS** | 0 __pycache__, 0 .pyc, 0 ELF/Mach-O/PE binaries; 0 substantive kill-list hits (only scan-tool regex definitions); no protected-path files newer than Round-2 interface T0. |

## 1. Erratum (corrected export only)
- Initial export (~11:11 ET) stacked VQ rows as +R (enforced K_V⪯0, wrong sign). Fixed (~11:23 ET): `Apsd_vq = -(stack R)`, VQ rows == −VQ_blocks_rowmajor exactly (sparse diff nnz 0), slack `b − Ax = +svec(K_V(x))`; at Round-1 SCS candidate VQ union min eig = −0.0426222975257 (violated as expected, K_V is a valid constraint cutting the pseudo-moment).
- Pre-erratum hashes (full rowmajor d31132f7…, full colmajor e856cdd3…, red rowmajor df0cd59a…, red colmajor ff7e1246…) are withdrawn; pre-erratum receipts are quarantined under `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`; Round-1 `scs_vq_probe` p=1.70e-4 is withdrawn and not used. Mentions of old hashes in `ROUND2_REPORT.json`/`submission.json`/assemble script are documentation of the erratum; 0 occur in valid receipts.
- Corrections verified: full rowmajor sha `51caee1a03049087…b199b2ad`; full colmajor `cd68fa434fcf1784…90db8db9`; red rowmajor `3d1a3a2d6ae8e74f…5a9f8457`; red colmajor `5fcc30dcbfdb02d1…b7c1724`; manifest sha `ab7f1a54…`.

## 2. Structure and conventions
- Sparse stats: 
  - `VQ_full_Apsd_rowmajor.npz`: [33048, 4957] float64, stored 3463538, explicit zeros 0, true 3463538.
  - `VQ_full_Apsd_colmajor.npz`: [33048, 4957] float64, stored 3463538, explicit zeros 0, true 3463538.
  - `VQ_red4208_Apsd_rowmajor.npz`: [33048, 4208] float64, stored 6811320, explicit zeros 0, true 6811320.
  - `VQ_red4208_Apsd_colmajor.npz`: [33048, 4208] float64, stored 6811320, explicit zeros 0, true 6811320.
  - `VQ_full_Aeq749.npz`: [749, 4957] int64, stored 12864, explicit zeros 0, true 12864.
  - `VQ_full_Aeq793_all.npz`: [793, 4957] int64, stored 16548, explicit zeros 0, true 16548.
  - `VQ_full_Aineq44.npz`: [44, 4957] float64, stored 251, explicit zeros 0, true 251.
  - `VQ_red4208_Aineq44.npz`: [44, 4208] float64, stored 202, explicit zeros 0, true 202.
  - `VQ_T_4208_float.npz`: [4957, 4208] float64, stored 18745, explicit zeros 0, true 18745.
- Blocks: 32, dims [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]; row counts sum 33048 = old 19496 + VQ 13552; VQ dims equal prior K master dims; labels 32 unique=True.
- b_psd nonzero [3444] (=1); b_ineq nonzero [1] (=1); q nonzero [0] = −1 (max-p objective; exclusion requires direct homogeneous-cone Farkas / verified certificate).
- Perm: length 33048, valid permutation True, equals independently computed expected True, blockwise True, full diff {'nnz_diff': 0, 'max_abs': 0.0}, reduced diff {'nnz_diff': 0, 'max_abs': 0.0}.
- Equality detail: rows 53..605 single-entry True, columns equal Round-1 reference zero columns True; first 53 = −prior A_eq diff {'nnz_diff': 0, 'max_abs': 0.0}; E749−E793[keep] diff {'nnz_diff': 0, 'max_abs': 0.0}; ranks mod p: E793 749/749, E749 749; sum-rule rows 188 nnz range [18,335].
- T: {'shape': [4957, 4208], 'nnz': 18745, 'data_zeros': 0, 'rank_mod_p_1000003': 4208, 'E793_T_nnz': 0, 'E793_T_maxabs': 0.0, 'E793_T_exact_zero': True, 'matches_round1_w04_exact_parameterization': {'nnz_diff': 0, 'max_abs': 0.0}, 'free_cols': 4208, 'pivot_cols': 749, 'free_rows_identity': True, 'E793_integer_den8_product_exact_zero': True}
- Reduced identities: {'red_rowmajor_equals_full_T': {'nnz_diff': 0, 'max_abs': 0.0}, 'red_colmajor_equals_fullcol_T': {'nnz_diff': 0, 'max_abs': 0.0}, 'red_ineq_equals_full_ineq_T': {'nnz_diff': 0, 'max_abs': 0.0}, 'qred_equals_TT_q_maxabs': 0.0, 'qred_nnz': 1, 'qred_nonzero': [0], 'qred_values': [-1.0], 'red_bpsd_equals_full': True, 'red_bineq_equals_full': True}

## 3. K_V validity and adversarial tests
- Independent rebuild: full 1080x1080 K_V(x) rebuilt from prior w06 orbit data + interface message-counting formulas for T_V/E_V; compared spectrum with exported 10 VQ blocks (+copies) on SCS candidate and 2 random x.
  - round1_scs_candidate: full 1080×1080 Hermiticity 0.0e+00; min eig -0.0426222974773, max eig 2.67374; exported-block spectrum max abs diff 8.634e-09 (rel 3.23e-09).
  - random_trial_1: full 1080×1080 Hermiticity 0.0e+00; min eig -6450.62885535, max eig 6059.06; exported-block spectrum max abs diff 4.673e-05 (rel 7.24e-09).
  - random_trial_2: full 1080×1080 Hermiticity 0.0e+00; min eig -8677.65983184, max eig 8079.99; exported-block spectrum max abs diff 5.003e-05 (rel 5.77e-09).
- SCS candidate test: {"p": 0.020405447160986193, "full_KV_min_eig": -0.042622297477293514, "exported_vq_min_eig": -0.042622297525739775, "expected_violation_about_minus_0.04262": true, "interface_claim_min_eig": -0.042622297525739636, "match_with_interface": true, "blocks_with_negative_min_eig": ["VQ:A1_triv", "VQ:A2_triv", "VQ:B1_triv", "VQ:B2_triv", "VQ:E_triv"], "verdict": "VIOLATED as expected: K_V(x_SCS) is NOT PSD (min eig ~ -0.04262), so the SCS pseudo-moment of the old K-lift is cut off by the valid K_V constraint."}
- Test A (self-adjoint operator Gram, d=2, completeness): min eig -2.452e-16, hermiticity 0.0e+00, equals moment formula diff 4.6e-18, PSD pass True.
- Test B (explicit valid Hales m=10 classical protocol): independent set ok True, completeness False, cross-orthogonality True; K_V dim 1964, min eig 0.000e+00, PSD pass True; caveat: m=10 protocol; the exported model is m=11. No explicit valid m=11 protocol is known (its existence would prove alpha*(C7xC7)>=11, the open question); hence exported m=11 blocks cannot be protocol-tested at m=11 without a new quantum construction.
- Test C (exported blocks at x=0): all PSD True. No explicit valid m=11 protocol exists (would prove α*≥11, the open problem).

## 4. Receipts, manifests, stale references, honesty
- Manifests (7): ['agents/qd-p1-w10/outputs/vq_exact_package/rational_farkas_manifest.json [rational_farkas/diagnostic]', 'agents/qd-p1-w13/outputs/pod6_toy_fixture/toy_formB_manifest.json [rational_farkas/feasibility_certificate]', 'agents/qd-p1-w13/outputs/pod6_toy_fixture/toy_formA_manifest.json [rational_farkas/exclusion_certificate]', 'agents/qd-p1-w06/outputs/selftest_vq_like/bad_yeq.manifest.json [rational_farkas/feasibility_certificate]', 'agents/qd-p1-w06/outputs/selftest_vq_like/primal_toy.manifest.json [rational_farkas/exclusion_certificate]', 'agents/qd-p1-w06/outputs/selftest_vq_like/dual_toy.manifest.json [rational_farkas/feasibility_certificate]', 'agents/qd-p1-w06/outputs/selftest_vq_like/bad_psd.manifest.json [rational_farkas/feasibility_certificate]']
- Accepted-upper manifests: 0; certificate-eligible receipts: none (all solver receipts are SCS diagnostics or CLARABEL NumericalError).
- Receipts list in `outputs/audit.json → receipts_and_hygiene.receipts`. Corrected-model SCS diagnostics include `scs_corrF1.json` p≈0.0204074 min PSD eig −6.72e-5; `maxp_red_long_receipt.json` p≈0.0204065 min eig −6.24e-5; homog probe p=1.0 min eig −5.7e-3 — all inaccurate/non-certificates.
- No overclaim of α*≤10 found (negation-aware scan; 0 hits). alpha*(C7⊠²) ∈ {10,11} remains open; no certificate.

## 5. Hygiene / protected / kill-list
- round2 pod tree: 412 files, 97.3 MB. __pycache__ 0; .pyc 0; binary magic 0; archives 0.
- protected-path newer-than-interface counts: {'ShannonC7': 0, 'papers': 0, 'RESULTS.md': 0, 'research/02_discovery_stages': 0, 'research/05_exact_theta_stages': 0, 'old_tournament_2026-12-20': 0, 'prior_campaign_2026-12-21': 0, 'round1_pod1_dir': 0}.
- kill-list substantive hits 0; scan-tool regex definition hits 4.

## 6. Reproduce
```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w16
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_vq_round2.py
```
_All numeric claims computed from on-disk artifacts; solver diagnostics quoted and labelled diagnostic only._
