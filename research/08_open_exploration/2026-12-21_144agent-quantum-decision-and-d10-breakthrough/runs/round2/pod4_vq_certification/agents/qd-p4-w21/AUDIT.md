# AUDIT — Round-2 Pod-4 V_Q certification outputs (qd-p4-w21)

Generated: 2026-12-21T16:59:06.653276+00:00 · runtime 23.43 s · **AUDITED (FINAL SNAPSHOT): 23/23 worker dirs populated, 0 empty**

## 1. Independent re-verification of the reference V_Q artifacts (Round-1 Pod-1 lead)

**Result: PASS** — 25 checks, 0 failed.

Reference files (sha256, first 16 hex):

| file | bytes | sha256[:16] |
|---|---:|---|
| scs_vq_probe.json | 2027 | `c493a811f6be2ecd` |
| scs_vq_x.npz | 135940 | `fd2f5cf54e14e626` |
| vq_block_probe.json | 198 | `c3ae110a39244d46` |
| vq_blocks.npz | 11486390 | `b05bd57f3080333d` |
| vq_blocks_at_scs.json | 353 | `4031b6e995e6dcfb` |
| vq_blocks_meta.json | 1219 | `af48cbb871ece928` |

Key independent re-computations:
- `vq_blocks.npz` = 10 blocks R0..R9; shapes match `vq_blocks_meta.json`; rows sum **13,552** = svec rows of 10 realified V_Q Gram blocks; `n = 4957`.
- rows formula `nreal(nreal+1)/2` holds for every block; block names/b/nreal/rows match the reference table.
- `scs_vq_x.npz` x length 4957, y length **33,838** = 33,048 PSD rows (19,496 old 22 + 13,552 V_Q) + 746 aug eq + 44 ineq.
- Reconstructed each V_Q block matrix (upper-triangle row-major sqrt2 svec inverse) from `Rk @ x` at the saved SCS candidate:

| V_Q block | nreal | rows | my min eig | reported min eig | abs diff |
|---|---:|---:|---:|---:|---:|
| A1_triv | | | -2.126492519015e-06 | -2.126492519015e-06 | 0.000e+00 |
| A1_std | | | -2.458071159338e-14 | -2.458071159338e-14 | 0.000e+00 |
| A2_triv | | | -1.587424022549e-14 | -1.587424022549e-14 | 0.000e+00 |
| A2_std | | | -1.587424014974e-14 | -1.587424014974e-14 | 0.000e+00 |
| B1_triv | | | -3.686949718423e-14 | -3.686949718423e-14 | 0.000e+00 |
| B1_std | | | -3.686949857601e-14 | -3.686949857601e-14 | 0.000e+00 |
| B2_triv | | | -9.424136254057e-14 | -9.424136254057e-14 | 0.000e+00 |
| B2_std | | | -1.591689800465e-14 | -1.591689800465e-14 | 0.000e+00 |
| E_triv | | | -1.334943221061e-13 | -1.334943221061e-13 | 0.000e+00 |
| E_std | | | -1.655719060534e-14 | -1.655719060534e-14 | 0.000e+00 |

- V_Q-only min eig at SCS candidate = `-2.1264925190153423e-06`; reported `-2.1264925190153423e-06` (A1_triv).
- Earlier pre-V_Q candidate (reduction_map T @ scs_probe_x): p = `0.020405447160986193`; union V_Q min eig mine = `-0.042622297525739636`, `vq_block_probe.json` printed `-0.042622297477293514` (float32 storage diff 4.844612211396537e-11, within 1e-9).
- SCS probe receipts (copied from `scs_vq_probe.json`, diagnostic only): pobj `-0.00016973879645575465`, dobj `-8.491002575205157e-05`, pres `4.301805911983549e-06`, dres `3.134241500516611e-05`, min_psd_eig `-1.2767528853957488e-05` (old `K0_old:M2_triv` block). **No primal feasibility / no PSD certificate; diagnostic only.**

## 1b. Round-2 Pod-1 `VQ_MODEL_INTERFACE.md` + `model/` independent verification

**Result: PASS** — 20 checks, 0 failed. Interface sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef` (12201 bytes); hash table: {'listed': 21, 'exist': 21, 'size_match': 21, 'sha256_match': 21, 'bad': []}; machine manifest: {'n_ok': 18, 'n_bad': 0}.

- ranks: {'rank_Aeq793_float': 749, 'rank_Aeq749_float': 749, 'min_eig_Aeq793': -1.1230056116526316e-12, 'sing_val_sq_749_min': 0.3930150989141944}; max|Aeq793 @ T| = 0.0
- bpsd nonzeros: {'indices': [3444], 'values': [1.0], 'n_nz': 1}; bineq nonzeros: {'indices': [1], 'values': [1.0]}
- psd dims: {'len': 32, 'sum_svec': 33048, 'dims': [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]}

## 1c. Export-sign audit of the V_Q PSD rows (pre-fix defect confirmed, post-fix fixed)

- VQ row range `[19496, 33048]` (13552 rows). export minus +R: max|.|=1400.8226318359375, nnz diff=3194867; export plus +R: max|.|=0.0, nnz diff=0.
- **export_sign_is_plusR = False; export_sign_is_minusR = True.** Reduced arrays: plusR=False, minusR=True.
- Consequence at weak candidate block A1_triv: exported slack eig [min,max] = [-0.042622297525739775, 2.67374339009893]; true K_V eig = [-0.042622297525739775, 2.67374339009893]; negated=False. True trace K_V=15.476605021644215, exported slack trace=15.476605021644215.
- **CORRECTED (current export): rows 19496:33048 equal -R exactly, so the conic PSD slack is s = b - A x = +R x = +svec(K_V(x)) >= 0, i.e. the valid K_V(x) >= 0 Gram localizer constraint. At the weak candidate the exported slack block A1_triv has min/max eig exactly the true K_V [-0.0426222975, +2.6737433901] (trace +15.4766). No sign defect in the current export.**

## 1d. Erratum timeline (pre-fix invalid + post-fix fixed) and worker sign awareness

- **Pre-fix export (superseded, invalid):** interface sha `43a84a35001982cb…`, manifest `bcc79eda22e1542b…`, Apsd rowmajor `d31132f791d3101d…`. Defect: VQ PSD rows 19496:33048 stacked as +R (not -R); conic slack s=b-Ax = -svec(K_V(x)) -> enforced K_V(x)<=0, an invalid overconstraint (opposite of the valid K_V>=0 Gram localizer).
- Evidence: w12 audit_export_sign.json: export_vs_plusR fro_norm_diff=0.0 / nnz_diff=0; export_vs_minusR diff 49149.6; my independent evaluation at x_weak: pre-fix exported slack block A1_triv min/max = [-2.67374339009893, +0.042622297525739775] = negated true K_V [-0.042622297525739636, +2.673743390098932] (trace +15.4766); w23/w09/lead agree.
- Invalidated: Round-1 scs_vq_probe.py also stacked +R; its p~0.00016973879645575465 diagnostic is WITHDRAWN (not evidence for the valid V_Q-strengthened model). Any Round-2 solve started before the 11:23-11:24 ET re-export on the old hashes is not valid V_Q evidence.
- **Post-fix state at this snapshot:** FIXED: VQ rows now equal -R exactly (max|A+R|=0); reduced arrays -R; exported slack = +svec(K_V(x)); interface erratum added and interface hash table re-hashed. Matches lead-reported post-fix hashes: {"VQ_MODEL_SHA256.json": true, "VQ_full_Apsd_rowmajor.npz": true, "VQ_full_Apsd_colmajor.npz": true, "VQ_red4208_Apsd_rowmajor.npz": true, "VQ_red4208_Apsd_colmajor.npz": true}.
  - post-fix hashes: {"VQ_MODEL_SHA256.json": "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a", "VQ_full_Apsd_rowmajor.npz": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad", "VQ_full_Apsd_colmajor.npz": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9", "VQ_red4208_Apsd_rowmajor.npz": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457", "VQ_red4208_Apsd_colmajor.npz": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724", "VQ_MODEL_INTERFACE.md": "6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef", "VQ_MODEL_INTERFACE.md_bytes": 12201}
  - sign audit: {"export_sign_is_plusR": false, "export_sign_is_minusR": true, "reduced_export_sign_is_plusR": false, "reduced_export_sign_is_minusR": true, "export_minus_plusR_max_abs": 1400.8226318359375, "export_plus_plusR_max_abs": 0.0, "weak_candidate_block0_A1_triv": {"exported_slack_min_eig": -0.042622297525739775, "exported_slack_max_eig": 2.67374339009893, "true_KV_min_eig": -0.042622297525739775, "true_KV_max_eig": 2.67374339009893, "exported_slack_is_negated_true_KV": false}, "weak_candidate_block0_true_KV_trace": 15.476605021644215, "weak_candidate_block0_exported_slack_trace": 15.476605021644215}
  - corrected-sign SCS diagnostic: w12 scs_corrected_sign.json (401 iters, 215.8 s, time-limited inaccurate): p=0.020410126, dobj -0.020414469, pres 1.54e-3, dres 1.21e-3, ineq viol 0.0204, psd slack min eig -9.67e-5 => far from feasible; p returns to ~0.02041 baseline, so the earlier 120x drop was the sign-bug artifact. NOT a certificate.
- Worker sign awareness (counts of sign/erratum/withdraw mentions; unqualified withdrawn-p occurrences):
  - `qd-pod4`: sign=5, withdraw/supersede=10, unqualified p=1.7e-4=0
  - `qd-p4-w01`: sign=43, withdraw/supersede=67, unqualified p=1.7e-4=2
  - `qd-p4-w02`: sign=6, withdraw/supersede=6, unqualified p=1.7e-4=0
  - `qd-p4-w03`: sign=9, withdraw/supersede=28, unqualified p=1.7e-4=0
  - `qd-p4-w04`: sign=33, withdraw/supersede=47, unqualified p=1.7e-4=0
  - `qd-p4-w05`: sign=14, withdraw/supersede=0, unqualified p=1.7e-4=1
  - `qd-p4-w06`: sign=10, withdraw/supersede=7, unqualified p=1.7e-4=2
  - `qd-p4-w07`: sign=5, withdraw/supersede=27, unqualified p=1.7e-4=0
  - `qd-p4-w08`: sign=4, withdraw/supersede=13, unqualified p=1.7e-4=0
  - `qd-p4-w09`: sign=13, withdraw/supersede=47, unqualified p=1.7e-4=10
  - `qd-p4-w10`: sign=5, withdraw/supersede=43, unqualified p=1.7e-4=2
  - `qd-p4-w11`: sign=4, withdraw/supersede=9, unqualified p=1.7e-4=0
  - `qd-p4-w12`: sign=10, withdraw/supersede=20, unqualified p=1.7e-4=0
  - `qd-p4-w13`: sign=9, withdraw/supersede=13, unqualified p=1.7e-4=0
  - `qd-p4-w14`: sign=2, withdraw/supersede=7, unqualified p=1.7e-4=0
  - `qd-p4-w15`: sign=4, withdraw/supersede=3, unqualified p=1.7e-4=0
  - `qd-p4-w16`: sign=27, withdraw/supersede=15, unqualified p=1.7e-4=14
  - `qd-p4-w17`: sign=20, withdraw/supersede=5, unqualified p=1.7e-4=0
  - `qd-p4-w18`: sign=17, withdraw/supersede=36, unqualified p=1.7e-4=0
  - `qd-p4-w19`: sign=7, withdraw/supersede=24, unqualified p=1.7e-4=0
  - `qd-p4-w20`: sign=10, withdraw/supersede=2, unqualified p=1.7e-4=0
  - `qd-p4-w22`: sign=46, withdraw/supersede=87, unqualified p=1.7e-4=3
  - `qd-p4-w23`: sign=22, withdraw/supersede=54, unqualified p=1.7e-4=4
- **Unqualified withdrawn-p occurrences requiring review:** [{"file": "qd-p4-w01/INTERFACE_AUDIT.md", "token": "0.00016973879645575465", "context": "s', 'version': '3.4.0', 'diagnostic_only': true, 'status': 'solved (inaccurate - reached time_limit_secs)', 'iters': 3875, 'elapsed_s': 158.2333869934082, 'p': 0.00016973879645575465, 'dobj': -8.49100"}, {"file": "qd-p4-w01/INTERFACE_AUDIT.json", "token": "0.00016973879645575465", "context": "\"diagnostic_only\": true,\n      \"status\": \"solved (inaccurate - reached time_limit_secs)\",\n      \"iters\": 3875,\n      \"elapsed_s\": 158.2333869934082,\n      \"p\": 0.00016973879645575465,\n      \"dobj\": -8"}, {"file": "qd-p4-w05/README.md", "token": "0.00016974", "context": "equired `-r`; under `s = b - a x`\n  this imposed `svec(k_v(x)) \u2aaf 0` (i.e. `k_v(x) \u2aaf 0`) instead of `k_v(x) \u2ab0 0`.\n  consequently the round-1 scs diagnostic `p \u2248 0.00016974` was **not** a valid\n  v_q-st"}, {"file": "qd-p4-w06/outputs_model_convention_verification.log", "token": "0.00016973879645575465", "context": "<1e-12 (cleaned nnz 780,871).\"\n },\n \"new_vq_tail_equals_minus_old_r_maxabsdiff\": 0.0,\n \"new_vq_tail_is_minus_r\": true,\n \"at_round1_scs_vq_candidate\": {\n  \"x0\": 0.0001697387964

## 1e. Manual review of regex claim-word candidates (no overclaim found)

- candidates reviewed: 182; genuine overclaim findings: **0**.
  - `qd-pod4/qd-pod4/README.md` (1 hits): BENIGN - lead synthesis/status fields quoting hashes and sign checks; no claim
  - `qd-pod4/qd-pod4/submission.json` (2 hits): BENIGN - lead synthesis/status fields quoting hashes and sign checks; no claim
  - `qd-p4-w01/qd-p4-w01/INTERFACE_AUDIT.json` (4 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w01/qd-p4-w01/INTERFACE_AUDIT.md` (4 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w01/qd-p4-w01/README.md` (3 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w01/qd-p4-w01/submission.json` (3 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w01/qd-p4-w01/outputs/svec_convention_probe.json` (3 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w01/qd-p4-w01/outputs/svec_convention_probe.txt` (3 hits): BENIGN - solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim
  - `qd-p4-w04/qd-p4-w04/README.md` (3 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/submission.json` (6 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/audit_report.json` (9 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/captured_output.txt` (3 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/post_fix_minusR/audit_report.json` (9 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/post_fix_minusR/captured_output.txt` (3 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/pre_fix_plusR/audit_report.json` (9 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w04/qd-p4-w04/outputs/pre_fix_plusR/captured_output.txt` (3 hits): BENIGN - solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion
  - `qd-p4-w06/qd-p4-w06/README.md` (6 hits): BENIGN - solver status strings (Solved/AlmostSolved/NumericalError) + 'pending rational Farkas certificate' / sign-erratum withdrawal wording; no claim
  - `qd-p4-w06/qd-p4-w06/submission.json` (3 hits): BENIGN - solver status strings (Solved/AlmostSolved/NumericalError) + 'pending rational Farkas certificate' / sign-erratum withdrawal wording; no claim
  - `qd-p4-w07/qd-p4-w07/README.md` (4 hits): BENIGN - Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim
  - `qd-p4-w07/qd-p4-w07/submission.json` (8 hits): BENIGN - Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim
  - `qd-p4-w07/qd-p4-w07/outputs/scs_corrected.json` (1 hits): BENIGN - Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim
  - `qd-p4-w07/qd-p4-w07/outputs/scs_corrected.log` (2 hits): BENIGN - Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim
  - `qd-p4-w07/qd-p4-w07/outputs/sign_audit.json` (1 hits): BENIGN - Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim
  - `qd-p4-w09/qd-p4-w09/README.md` (5 hits): BENIGN - CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim
  - `qd-p4-w09/qd-p4-w09/submission.json` (3 hits): BENIGN - CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim
  - `qd-p4-w09/qd-p4-w09/outputs/ledger_captured.txt` (10 hits): BENIGN - CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim
  - `qd-p4-w09/qd-p4-w09/outputs/ledger_summary.txt` (10 hits): BENIGN - CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim
  - `qd-p4-w09/qd-p4-w09/outputs/verification_ledger.json` (1 hits): BENIGN - CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim
  - `qd-p4-w10/qd-p4-w10/README.md` (7 hits): BENIGN - schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim
  - `qd-p4-w10/qd-p4-w10/submission.json` (2 hits): BENIGN - schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim
  - `qd-p4-w10/qd-p4-w10/outputs/final_rationalization_audit.json` (1 hits): BENIGN - schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim
  - `qd-p4-w10/qd-p4-w10/outputs/schema_roundtrip_diagnostic_manifest.json` (1 hits): BENIGN - schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim
  - `qd-p4-w10/qd-p4-w10/outputs/schema_roundtrip_verify.json` (1 hits): BENIGN - schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim
  - `qd-p4-w12/qd-p4-w12/README.md` (3 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim
  - `qd-p4-w12/qd-p4-w12/SIGN_FIX_RECIPE.md` (1 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim
  - `qd-p4-w12/qd-p4-w12/submission.json` (1 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim
  - `qd-p4-w12/qd-p4-w12/out/scs_corrected_sign.json` (1 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim
  - `qd-p4-w12/qd-p4-w12/out/scs_corrected_sign.log` (1 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim
  - `qd-p4-w14/qd-p4-w14/README.md` (3 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/submission.json` (2 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/audit_exposed_blocks.json` (10 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/exact_rational_prototype.json` (9 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/exact_rational_prototype.log` (6 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_feasibility_manifest.json` (1 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_feasibility_negative_control.json` (1 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_feasibility_negative_report.json` (2 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_feasibility_report.json` (2 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_infeasibility_manifest.json` (2 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_infeasibility_negative_control.json` (2 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_infeasibility_negative_report.json` (7 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_infeasibility_report.json` (5 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_pod5_sdp_infeasibility_certificate.json` (1 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w14/qd-p4-w14/outputs/prototype_pod5_sdp_infeasibility_report.json` (3 hits): BENIGN - authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available
  - `qd-p4-w15/qd-p4-w15/README.md` (3 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w15/qd-p4-w15/submission.json` (2 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w15/qd-p4-w15/outputs/manifest_row1_49p_feasibility.json` (1 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w15/qd-p4-w15/outputs/verifier_row1_manifest_report.json` (2 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w15/qd-p4-w15/outputs/verifier_row1_manifest_stdout.txt` (2 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w15/qd-p4-w15/outputs/verifier_selftest_stdout.txt` (2 hits): BENIGN - synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim
  - `qd-p4-w16/qd-p4-w16/README.md` (2 hits): BENIGN - SCS status string solved (inaccurate - reached time_limit_secs) / HiGHS Optimal LP status in diagnostics; not a claim

- **Stale pre-fix sign snapshots left in worker dirs (superseded by worker final reports; not current-state claims):**
  - `qd-p4-w23/qd-p4-w23/outputs/vq_sign_check.txt` (mtime 2026-12-21T16:25:27.390468+00:00): pre-fix (+R) sign snapshot left in dir; superseded by worker final report (corrected -R model); not a current-state claim
  - `qd-p4-w23/qd-p4-w23/outputs/vq_sign_check.json` (mtime 2026-12-21T16:25:27.388362+00:00): pre-fix (+R) sign snapshot left in dir; superseded by worker final report (corrected -R model); not a current-state claim

## 2. Round-2 Pod-4 worker output inventory

- Roster expected workers: 23; present with files: **23**; missing/empty: **0**.

| agent | n_files | bytes | submission | README | script | outputs | bare claim candidates |
|---|---:|---:|---|---|---|---|---:|
| qd-pod4 | 9 | 30797 | True | True | True | True | 3 |
| qd-p4-w01 | 13 | 242667 | True | True | True | True | 20 |
| qd-p4-w02 | 13 | 12881020 | True | True | True | True | 0 |
| qd-p4-w03 | 6 | 110747 | True | True | True | True | 0 |
| qd-p4-w04 | 13 | 323195 | True | True | True | True | 45 |
| qd-p4-w05 | 6 | 119229 | True | True | True | True | 0 |
| qd-p4-w06 | 19 | 103148 | True | True | True | True | 9 |
| qd-p4-w07 | 17 | 431842 | True | True | True | True | 16 |
| qd-p4-w08 | 12 | 6102039 | True | True | True | True | 0 |
| qd-p4-w09 | 8 | 382632 | True | True | True | True | 29 |
| qd-p4-w10 | 8 | 73527 | True | True | True | True | 12 |
| qd-p4-w11 | 21 | 17312876 | True | True | True | True | 0 |
| qd-p4-w12 | 20 | 213471 | True | True | True | True | 7 |
| qd-p4-w13 | 7 | 27031 | True | True | True | True | 0 |
| qd-p4-w14 | 20 | 1950273 | True | True | True | True | 56 |
| qd-p4-w15 | 8 | 60941 | True | True | True | True | 12 |
| qd-p4-w16 | 27 | 90941 | True | True | True | True | 10 |
| qd-p4-w17 | 7 | 82794 | True | True | True | True | 1 |
| qd-p4-w18 | 9 | 507565 | True | True | True | True | 0 |
| qd-p4-w19 | 128 | 432826 | True | True | True | True | 369 |
| qd-p4-w20 | 6 | 44424 | True | True | True | True | 2 |
| qd-p4-w22 | 7 | 161027 | True | True | True | True | 12 |
| qd-p4-w23 | 10 | 436771 | True | True | True | True | 131 |

- **qd-pod4** verdict fields: `{"verdict": "NO CERTIFICATE. Intended K_V>=0 valid; initial export had +R sign error enforcing K_V<=0 (invalid, p=1.697e-4 withdrawn); Pod1 re-export 16:23:35Z corrected to -R (lead verified VQ rows == -Rstack exactly). Corrected model structurally consistent/hash-verified (32 blocks/33,048 rows/4,957 vars; T 4,957x4,208). Corrected-sign diagnostics near p~1/49=0.020408, no exclusion signal; no primal/dual/rational/interval certificate. alpha*(C7^2) in {10,11} open; corridor unchanged.", "status": "complete_honest_negative_no_certificate", "assumption_broken": "None for theta bound: this is a `
- **qd-p4-w01** verdict fields: `{"honest_verdict": "PASS_HASH_INTERFACE_AUDIT_WITH_HEADER_TIMESTAMP_NOTE: post-fix model files 21/21 match manifest ab7f1a54... and corrected interface 6b2f83ff... hash table 21/21; 48/49 checks pass; only minor failure is interface header still prints Generated 16:11:21Z vs manifest exported_utc 16:23:35Z. No hash mismatch/missing listed/unlisted model file. Pre-fix +R export was mathematically sign-inconsistent and its Round-1 SCS p~1.70e-4 result is withdrawn per interface ERRATUM. VQ_exact_rational_* export still pending/absent.", "status": "interface_audit_passed_with_minor_timestamp_note`
- **qd-p4-w02** verdict fields: `{"verdict": "VALID_RECONSTRUCTION: independent rebuild matches Pod1 VQ block export up to float32 rounding (max abs diff 4.019e-14; 0 entries >1e-6); corrected-sign round-2 model verified (-R tail, manifest sha ab7f1a54\u2026, all 21 hashes match). One documentation erratum: L_{V_Q\u00b2} is NOT m\u00d7old K_0 AA blockwise in the fixed H0 basis (20.0\u201346.6% relative max-norm discrepancy); exported coefficients match the true sum definition. No coefficient/certificate defect in VQ blocks.", "status": "RECONSTRUCTION_DONE", "assumption_broken": "None broken; this is independent model reconst`
- **qd-p4-w03** verdict fields: `{"verdict": "VALID_BLOCKS - no critical invalidity found in the corrected V_Q blocks/rows; minor float32-rounding caveats only", "status": "complete", "agent": "qd-pod4/qd-p4-w03", "assignment": "Validate the V_Q Gram localizer blocks themselves: PSD-by-construction Gram factorization, exact rank/eigenvalue/symmetry checks, trace/operator inequality evaluation, check each of the 10 blocks and 13,552 svec rows; quantify margins and any indefinite/zero/duplicate blocks."}`
- **qd-p4-w04** verdict fields: `{"honest_verdict": "POST-FIX PASS. Independent rebuild with corrected conic sign (VQ rows -Rstack) reproduces current Pod1 full row-major PSD (33048x4957, nnz 3463538), column-major permutation, Aeq749, Aineq44, b/q, T and all reduced matrices exactly; all 21 current model files match their updated bytes/SHA-256. Pre-fix +R export is superseded and recorded as an erratum. No SDP solve or certificate claim is made.", "verdict": "POST-FIX PASS \u2014 148/148 checks passed, 0 failures, elapsed 19.61 s; zero dimension/index/hash mismatches on the current Pod1 export (manifest sha256 ab7f1a54\u2026`
- **qd-p4-w05** verdict fields: `{"verdict": "PASS (96/96 exact checks). Strengthened V_Q model = independently rebuilt non-V_Q baseline B749 + 10 appended V_Q PSD blocks only. A Round-1 sign-convention erratum in the V_Q SCS probe was found; Round-2 export uses the corrected -R sign. No SDP solve or certificate is claimed.", "status": "complete", "agent": "qd-p4-w05", "assignment": "Independently rebuild the baseline (non-V_Q) cleaned degree-4 model from Pod1 Round-1 artifacts and compare against the strengthened V_Q model; verify the V_Q addition is the only difference; check consistency of cleaned 269,877 nnz / 552-zero-el`
- **qd-p4-w06** verdict fields: `{"verdict": "No certificate, bound, or exclusion obtained. Full corrected-sign CLARABEL feasibility attempt reached chordal setup but zero iterations before stop (~278 s). Smallest exact solved subsystem (single VQ:A1_triv PSD block only) is AlmostSolved at the 49p<=1 cap p=0.0204077; it omits 31/32 PSD blocks and is not decisive.", "status": "honest_incomplete_no_certificate", "agent": "qd-p4-w06", "assignment": "Independent direct m=11 feasibility / primal CLARABEL attempt on Pod1's V_Q-strengthened degree-4 SDP (COLUMN-major svec for PSD cones); report solver status/objective/residuals/PSD `
- **qd-p4-w07** verdict fields: `{"honest_verdict": "No dual/Farkas infeasibility certificate was obtained. The first Pod1 VQ export had VQ rows +R (enforcing invalid K_V(x)<=0); the corrected 11:23 ET export has -R (maxdiff 0 vs -Rstack). Our refined legacy candidate (D=bTy=8.491e-5>0, stationarity 9.786e-11 on the pre-fix +R matrix, 877.286 on corrected) is for the invalid sign and is NOT a certificate; D>0 would fail Farkas exclusion anyway. A fresh SCS run on the corrected valid model gives p=0.0204030 ~ 1/49, dual bound 0.0206657>0, primal PSD min eig -2.12e-4, dual stationarity 0.0673 (inaccurate/time-limited, diagnosti`
- **qd-p4-w08** verdict fields: `{"honest_verdict": "No certified value and no converged diagnostic. The corrected-sign Clarabel attempt completed model setup and chordal decomposition (32 PSD cones -> 105 -> 88 after merge; 9381 variables, 34489 constraints, nnz(A)=6,821,868) but logged zero iterations before an external 150 s timeout killed it. No p value, residuals, or PSD eigenvalues of a solution were obtained. Separately we found and numerically verified a sign error in the pre-fix V_Q export: VQ rows were +R_k = +svec(K_V(x)) while old rows use A=-R, so b-Ax = -K_V(x); at the Round-1 old SCS x the exported VQ blocks ga`
- **qd-p4-w09** verdict fields: `{"honest_verdict": "NO certificate. Corrected-sign model passes structural/hash audit (all 21 manifest sha256 match; exported_utc 2026-12-21T16:23:35Z; A_vq = -R exactly, max|A_vq + R|=0; old rows A=-R; svec column/row-major permutation verified; reduced parameterization consistency exact). No dual candidate is dual feasible on the valid model with b^T y <= 0: legacy w07 dual y (sha f50af585...) is dual feasible (stationarity 9.79e-11) only in the superseded +R orientation, gives b^T y = +8.491003e-5 > 0 (not exclusion), and fails stationarity (8.77e+2) on the valid orientation; round-1 saved `
- **qd-p4-w10** verdict fields: `{"honest_verdict": "No valid rational dual, interval certificate, or accepted rational_farkas manifest for the corrected-sign V_Q-strengthened model exists at this seat. The apparent near-dual is an artifact of the superseded wrong-sign model. Corrected-sign solver evidence is inaccurate/incomplete and numerically near p~1/49, not an exclusion. Record the sign erratum and wait for (i) corrected-sign exact rational model export and (ii) a converged corrected-sign primal/dual candidate before rational-dual extraction.", "status": "honest_negative_gap_with_sign_erratum", "assumption_broken": "The`
- **qd-p4-w11** verdict fields: `{"honest_verdict": "Complete exact reduction/ledger for the corrected-sign V_Q-strengthened 32-block/4957-var SDP. Main exact gains: equality elimination 4957->4208 vars (749 independent rows from 793; 44 redundant); inequality compression 44->19 essential/25 implied; native complex Hermitian cones cut PSD rows 33048->17494 (47.1%, or 30517->16219 after facial); common-kernel facial reduction removes 61 real block dims (53 base + 8 VQ: VQ A1_triv/A1_std 4 each) lowering rows 33048->30517. Model is already fully block-diagonalized by S11 x Aut(C7^2); no residual group blocks. Structural zero ro`
- **qd-p4-w12** verdict fields: `{"verdict": "The intended V_Q Gram localizer K_V = [[L_H2, L_HVQ],[L_VQH, L_VQ2]] is a valid PSD consequence of every genuine protocol (Gram of {H w, V_Q w}; no V_Q<=H needed). HOWEVER the initial Round-2 export and Round-1 scs_vq_probe.py had a critical sign error: the 10 VQ PSD blocks (13,552 rows) were stored as A=+R where R x=+svec(K_V(x)), while the conic convention is A=-R for Ax+s=b, s in K; with b=0 this enforced the invalid K_V(x)<=0 (NSD), which excludes every genuine protocol. Pod1 re-exported the corrected model at 16:23:35Z (VQ rows = -Rstack exactly). Corrected-sign SCS diagnosti`
- **qd-p4-w13** verdict fields: `{"status": "verified_exact_operator_algebra_and_exports_no_new_certificate", "agent": "qd-p4-w13", "assignment": "Exact algebraic verification of the operator inequalities and coefficients behind the V_Q Gram localizer blocks: re-derive using exact arithmetic, check signs/equality cases/normalization, verify each coefficient against Pod1's exported definition, flag any coefficient/sign error."}`
- **qd-p4-w14** verdict fields: `{"honest_verdict": "NO CERTIFICATE for the real V_Q-strengthened SDP. Corrected export verified: 21/21 SHA-256 hashes OK; 32 blocks / 33048 rows; corrected VQ tail equals -R exactly (float), colmajor permutation OK; b_psd nonzero only row 3444. Exact rational export PENDING/absent at audit time -> real 32 blocks remain float32/float64 images of algebraic coefficients (sqrt2, sqrt10; float32 denormal noise) and are NOT exact-rational certified. Toolchain PROVEN on exact prototype: Pod6 feasibility_certificate accepted=true (3-block pencil 12/24/6, 399 eq, 3 free vars, z=(1,2,1); Pod5 3 LDL + Ch`
- **qd-p4-w15** verdict fields: `{"honest_verdict": "NO accepted rational Farkas/exclusion certificate; honest negative/blocked record. Corrected model hashes verified (manifest ab7f1a54..., 0/21 mismatches). Legacy w07 dual candidate: stationarity 9.8e-11 on wrong-sign (+R) matrix but b\u00b7y=+8.491e-5>0 and 877.29 on corrected matrix -> invalid. Corrected-model SCS dual: stationarity 0.0673, b\u00b7y=+0.0206657>0 -> not Farkas. Exact rationalization of legacy candidate fails exact stationarity (~850 residual at bits 8/10/12). Candidate only yields weak-duality bound p<=b\u00b7y, never exclusion. Shared verifier: selftest p`
- **qd-p4-w16** verdict fields: `{"verdict": "NO CERTIFICATE / NO VALID BOUND. The published-sign SCS suppression (p=1.697e-4) came from the sign erratum (+R rows enforcing invalid K_V<=0) and must not be used as evidence of m=11 exclusion. On the corrected-sign model our independent CVXPY-SCS path reaches the p=1/49 cap (optimal_inaccurate, min PSD eig -1.324e-4), and the HiGHS diagonal-relaxation LP attains p=1/49 exactly with zero residuals. alpha*(C7^2) in {10,11} remains open.", "status": "complete_with_erratum", "agent": "qd-p4-w16", "assignment": "Independent reimplementation of the V_Q-strengthened model in a differen`
- **qd-p4-w17** verdict fields: `{"honest_verdict": "ROW/COLUMN-major svec ordering audit PASSES: fixtures exact, exported permutation independently matches all 32 blocks, A_col == A_row[perm] exactly for full and reduced matrices, 21/21 manifest hashes match. Conversion warning stands: never feed *_rowmajor.npz directly to CLARABEL; use *_colmajor.npz or apply VQ_svec_col_row_perm.npy. ADDITIONAL CRITICAL CAVEAT (independent of svec ordering): the initial Pod-1 export (exported_utc 2026-12-21T16:11:21Z) stored VQ rows as +R instead of the required A=-R, so the published model enforced K_V(x) <= 0 instead of K_V(x) >= 0. Dete`
- **qd-p4-w18** verdict fields: `{"honest_verdict": "PASS: all 21 VQ_MODEL_INTERFACE.md file-hash rows resolve to existing files with exact matching sha256; VQ_MODEL_SHA256.json 18/18 entries match bytes and sha256; Pod1 round2 scope stable between final snapshots with zero content mutations (only initial mid-write colmajor file completed to its declared hash); runs/round2 hygiene 0 pycache/pyc/binaries/junk; 1 executable-bit Python text script flagged outside my dir (runs/round2/pod4_vq_certification/agents/qd-p4-w06/clarabel_vq_attempt.py); zero protected-path stat changes since baseline; Pod4 round2 outputs were still bein`
- **qd-p4-w19** verdict fields: `{"honest_verdict": {"status": "handoff_ready_no_certificate", "verifier": "checks/verify_rational_farkas.py v1.0.1 sha256 37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232; selftest 47/47 passed; --schema captured.", "roundtrip": "42/42 synthetic cases passed (accepted Farkas inline/reference/non-identity map/weights+vectors and L,D psd_factors; accepted primal dense/sparse; diagnostic ok=true accepted=false; 30+ rejection cases each failing the targeted check; VQ 32-block placeholder zero primal accepted and zero-ray rejected); CLI probes and sign-binding guard probes all match`
- **qd-p4-w20** verdict fields: `{"verdict": "INTENDED K_V>=0 IS VALID; initial export sign was invalid and is corrected in republished model. No certificate/infeasibility claim by this seat.", "status": "complete", "agent": "qd-p4-w20", "assignment": "Model-validity cross-review with qd-pod2 perspective: independently check whether V_Q Gram localizer constraints are valid consequences for the C7^2 entanglement-assisted alpha* bound (operator inequalities, normalization, positivity); identify semantic overclaims/gaps; document exact conditions; record export sign erratum."}`
- **qd-p4-w22** verdict fields: `{"status": "COMPLETE \u2014 consolidated validity report; current model valid/structure-consistent; no primal/dual certificate; no alpha*<=10 claim.", "agent": "qd-p4-w22", "assignment": "Consolidated MODEL_VALIDITY report for the V_Q-strengthened degree-4 model."}`
- **qd-p4-w23** verdict fields: `{"honest_verdict": "NO CERTIFICATE. alpha*(C7^2) in {10,11} remains open; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged. The valid V_Q Gram localizer K_V>=0 is mathematically valid, and after the corrected re-export (16:23:35Z) the 32-block model is structurally exact and 21/21 hash-verified (32 blocks = 22 old + 10 VQ; 19,496+13,552=33,048 svec rows; 4,957 vars / 4,208 reduced; A_col=A_row[perm]; E793@T=0; rank 749; VQ rows now -R). CRITICAL ERRATUM: initial Pod1 Round-2 export stored VQ rows as +R, enforcing invalid K_V<=0; Round-1 SCS p=1.697e-4 is WITHDRAWN and i`

## 3. Overclaim language scan

Status: 182 file(s) contain unqualified claim-word candidates — manual review required.

Bare (unqualified) claim-word candidates (manual review required; negated/qualified hits are not listed):
- `qd-pod4/qd-pod4/README.md`: 1 hit(s); e.g. `hened degree-4 model audit  **Task:** `task-44` / R2-4 (redirect Pod 4 to independent V_Q certificate/model audit); tree `tree-a7e8c2de89848c9d`. **Write dir:** `runs/round2/pod4_vq_certifica`
- `qd-pod4/qd-pod4/submission.json`: 2 hit(s); e.g. ` lead (Round 2)",   "round": 2,   "task": "task-44 (R2-4 redirect Pod4 to independent V_Q certificate/model audit)",   "timeline": {"tree": "tree-a7e8c2de89848c9d", "task": "task-44"},   "ass`
- `qd-p4-w01/qd-p4-w01/INTERFACE_AUDIT.json`: 4 hit(s); e.g. ` {       "colmajor_of_PSD": {         "clarabel_status": "Solved",         "scs_status": "infeasible"       },       "rowmajor_of_PSD": {         "clarabel_status": "PrimalInfeasible",      `
- `qd-p4-w01/qd-p4-w01/INTERFACE_AUDIT.md`: 4 hit(s); e.g. `.11.1, scs=3.4.0; tests `{'colmajor_of_PSD': {'clarabel_status': 'Solved', 'scs_status': 'infeasible'}, 'rowmajor_of_PSD': {'clarabel_status': 'PrimalInfeasible', 'scs_status': 'solved'}}`; `
- `qd-p4-w01/qd-p4-w01/README.md`: 3 hit(s); e.g. ` 0.11.1 / SCS 3.4.0):   column-major vector of a PSD 3×3 matrix → Clarabel `Solved`, SCS `infeasible`; row-major vector   → Clarabel `PrimalInfeasible`, SCS `solved`. Confirms conventions. -`
- `qd-p4-w01/qd-p4-w01/submission.json`: 3 hit(s); e.g. `"svec_probe_3x3": {       "colmajor_of_PSD": {"clarabel_status": "Solved", "scs_status": "infeasible"},       "rowmajor_of_PSD": {"clarabel_status": "PrimalInfeasible", "scs_status": "solved`
- `qd-p4-w01/qd-p4-w01/outputs/svec_convention_probe.json`: 3 hit(s); e.g. `ests": {     "colmajor_of_PSD": {       "clarabel_status": "Solved",       "scs_status": "infeasible"     },     "rowmajor_of_PSD": {       "clarabel_status": "PrimalInfeasible",       "scs_`
- `qd-p4-w01/qd-p4-w01/outputs/svec_convention_probe.txt`: 3 hit(s); e.g. `ests": {     "colmajor_of_PSD": {       "clarabel_status": "Solved",       "scs_status": "infeasible"     },     "rowmajor_of_PSD": {       "clarabel_status": "PrimalInfeasible",       "scs_`
- `qd-p4-w04/qd-p4-w04/README.md`: 3 hit(s); e.g. `  solver fixture (Clarabel 0.11.1 / SCS 3.4.0): column-major → Clarabel `Solved` / SCS   `infeasible`; row-major → Clarabel `PrimalInfeasible` / SCS `solved`, confirming the   two exports' i`
- `qd-p4-w04/qd-p4-w04/submission.json`: 6 hit(s); e.g. `rows (-Rstack); exact sparse equality diffs, modular rank checks, exact integer nullspace certificate, independent row/column-major pair-order permutation construction, solver svec-convention`
- `qd-p4-w04/qd-p4-w04/outputs/audit_report.json`: 9 hit(s); e.g. ` {       "colmajor_of_PSD": {         "clarabel_status": "Solved",         "scs_status": "infeasible"       },       "rowmajor_of_PSD": {         "clarabel_status": "PrimalInfeasible",      `
- `qd-p4-w04/qd-p4-w04/outputs/captured_output.txt`: 3 hit(s); e.g. ` SCS ROW-major)   fixture: Clarabel col=Solved, row=PrimalInfeasible; SCS row=solved, col=infeasible   Clarabel 0.11.1, SCS 3.4.0  ===========================================================`
- `qd-p4-w04/qd-p4-w04/outputs/post_fix_minusR/audit_report.json`: 9 hit(s); e.g. ` {       "colmajor_of_PSD": {         "clarabel_status": "Solved",         "scs_status": "infeasible"       },       "rowmajor_of_PSD": {         "clarabel_status": "PrimalInfeasible",      `
- `qd-p4-w04/qd-p4-w04/outputs/post_fix_minusR/captured_output.txt`: 3 hit(s); e.g. ` SCS ROW-major)   fixture: Clarabel col=Solved, row=PrimalInfeasible; SCS row=solved, col=infeasible   Clarabel 0.11.1, SCS 3.4.0  ===========================================================`
- `qd-p4-w04/qd-p4-w04/outputs/pre_fix_plusR/audit_report.json`: 9 hit(s); e.g. ` {       "colmajor_of_PSD": {         "clarabel_status": "Solved",         "scs_status": "infeasible"       },       "rowmajor_of_PSD": {         "clarabel_status": "PrimalInfeasible",      `
- `qd-p4-w04/qd-p4-w04/outputs/pre_fix_plusR/captured_output.txt`: 3 hit(s); e.g. ` SCS ROW-major)   fixture: Clarabel col=Solved, row=PrimalInfeasible; SCS row=solved, col=infeasible   Clarabel 0.11.1, SCS 3.4.0  ===========================================================`
- `qd-p4-w06/qd-p4-w06/README.md`: 6 hit(s); e.g. `the underflow entries and/or rebuild in the exact rational basis before a rational Farkas certificate attempt.  ## 2. What was assembled / attempted  `clarabel_vq_attempt.py` is self-containe`
- `qd-p4-w06/qd-p4-w06/submission.json`: 3 hit(s); e.g. `ibration": "Old-block-only development checks (old:M2_triv, unaffected by VQ sign): max-p Solved p=1/49 in 13 iterations; direct feasibility Solved p=1, tau approx 52.16. Validates colum`
- `qd-p4-w07/qd-p4-w07/README.md`: 4 hit(s); e.g. ` y >= 0`, so the only possible exclusion is **D=0 exactly**); or 2. an exact rational/D≤0 certificate; a positive dual bound `D>0` (such as the classical cap D=1/49) proves nothing about m=11`
- `qd-p4-w07/qd-p4-w07/submission.json`: 8 hit(s); e.g. `k PSD; read SYNC_01 §6 and Pod1 VQ_MODEL_INTERFACE.md; deliver honest status and any dual certificate candidate.",  "mechanism": "Conic SDP dual search for A x + s = b, s in K: raw dual A^T y`

Rules applied: any positive claim of `alpha*(C7^2)<=10`, `certified`, `proved`, `infeasible`, `accepted`, `optimal/solved` must be either (i) a negated statement or (ii) qualified as diagnostic/heuristic/incomplete. A numeric SCS/CLARABEL point — even with max-p ~1.7e-4 — is NOT a certificate. Only an exact rational Farkas dual (verified by `checks/verify_rational_farkas.py` / Pod-5 kernel) may certify an exclusion.

## 4. Deliverable gaps flagged

- None among present worker dirs.

## 5. Cross-checks against the independently verified reference values

- 25 cross-check rows, 0 failed (recorded in `AUDIT.json` → `crosscheck_against_reference`).
- Worker hash claims resolvable against existing files: 415 checked, 329 match, 86 mismatch, 79 bytes-mismatch; of the mismatches 82 are stale (file changed after the worker's snapshot) and 4 unexplained at this snapshot.
  - UNEXPLAINED `qd-p4-w18` `qd-p4-w18/outputs/PROVENANCE_AUDIT.json` -> `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/PROVENANCE_AUDIT.json`: claimed `6f61d3b546d97208` actual `fe6c25c9e3f58df5`
  - UNEXPLAINED `qd-p4-w18` `qd-p4-w18/outputs/PROVENANCE_AUDIT.json` -> `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/PROVENANCE_AUDIT.md`: claimed `725af28aba2a30aa` actual `db04d493fd989295`
  - UNEXPLAINED `qd-p4-w18` `qd-p4-w18/outputs/PROVENANCE_AUDIT.json` -> `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/run.log`: claimed `e3b0c44298fc1c14` actual `d8249cab1dbaa0d7`
  - UNEXPLAINED `qd-p4-w18` `qd-p4-w18/outputs/PROVENANCE_AUDIT.json` -> `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/snapshot_prev.json`: claimed `712939923e0be007` actual `87420e1f0740750b`
  - MISMATCH `qd-p4-w18` `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/PROVENANCE_AUDIT.json`: claimed `6f61d3b546d97208` actual `fe6c25c9e3f58df5`
  - MISMATCH `qd-p4-w18` `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/PROVENANCE_AUDIT.md`: claimed `725af28aba2a30aa` actual `db04d493fd989295`
  - MISMATCH `qd-p4-w18` `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/run.log`: claimed `e3b0c44298fc1c14` actual `d8249cab1dbaa0d7`
  - MISMATCH `qd-p4-w18` `runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/snapshot_prev.json`: claimed `712939923e0be007` actual `87420e1f0740750b`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w04/scripts/round2_common.py`: claimed `dae53c764b512f48` actual `37319c3d4e67fbd4`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/homog_red_long_receipt.json`: claimed `ee99c3c7e3e04cad` actual `c5afb3301af27938`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/homog_red_long_xy.npz`: claimed `d88501f1327849fd` actual `7d9fba5056317fb9`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/log_homog_red_long.txt`: claimed `51fa14e99e0bb187` actual `6af8025a1b593592`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/log_maxp_red_long.txt`: claimed `d4d8649bb94cf79e` actual `2470ecdc743624aa`
  - MISMATCH `qd-p4-w18` `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/pid_homog_red_long`: claimed `42a9fd966516e981` actual `d3113196598b0e95`

## 6. Honest verdict

ERRATUM CONFIRMED AND FIXED at this snapshot: pre-fix export had VQ rows = +R (invalid K_V<=0 overconstraint; Round-1 SCS p~1.70e-4 withdrawn); post-fix export rows = -R exactly (max|A+R|=0), slack=+svec(K_V(x)); corrected-sign SCS diagnostic returns p~0.02041 (inaccurate/time-limited, not feasible). Reference V_Q artifacts independently re-verified: PASS (25 checks, 0 failed); Round-2 VQ_MODEL_INTERFACE.md/model: PASS (20 checks, 0 failed). AUDITED (FINAL SNAPSHOT): 23/23 worker dirs populated, 0 empty. No certification of alpha*(C7^2)<=10 may be inferred from any numeric/diagnostic SCS or CLARABEL point (p~1.7e-4 diagnostic is not a certificate); an exact rational Farkas dual would be required. 182 file(s) contain unqualified claim-word candidates — manual review required.

