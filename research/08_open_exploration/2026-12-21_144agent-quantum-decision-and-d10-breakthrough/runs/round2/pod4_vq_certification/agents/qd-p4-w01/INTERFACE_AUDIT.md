# INTERFACE_AUDIT — Pod1 Round-2 V_Q-strengthened degree-4 model

**Auditor:** `qd-pod4/qd-p4-w01` (Pod 4 V_Q certification)  
**Audit snapshot (UTC):** `2026-12-21T16:34:54Z`  
**Verdict:** **PASS_HASH_INTERFACE_AUDIT_WITH_HEADER_TIMESTAMP_NOTE**  
**Snapshot inventory digest (sha256):** `a4221d23182648aabaca81460f2d5b5fe096e22005cba66fd07f794db86105fd`  
**Total files enumerated in Pod1 Round-2 tree:** 93  
**Manifest hash verification:** 21/21 listed files match sha256+bytes; mismatches=0; interface table rows=21, mismatches=0  
**Checks:** 48/49 passed

## 1. Scope and method

Read-only inspection of `runs/round2/pod1_quantum_upper_vq/**` (interface, `model/`, exporter script, and every Pod1 worker artifact present at snapshot) plus the read-only Round-1/prior provenance inputs. No other Pod's Round-2 outputs were read. Only this worker directory was written.

- Interface document: `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` bytes=12201 sha256=`6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`
  - generated header timestamp: `2026-12-21T16:11:21Z`
- Hash manifest: `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json` bytes=3865 sha256=`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` exported_utc=`2026-12-21T16:23:35Z`
- Verification scripts: `scripts/audit_interface.py`, `scripts/svec_convention_probe.py`, `scripts/build_audit_md.py`; raw log `outputs/audit_run.log`; JSON slices `outputs/artifact_inventory.json`, `outputs/hash_verification.json`, `outputs/checks.json`, `outputs/svec_convention_probe.json`.

## 2. Hash verdict and flags

All 21 files listed in `model/VQ_MODEL_SHA256.json` (`files` 18 + `extra_files` 3) exist with matching byte sizes and exact on-disk SHA-256; the 21-row hash table in `VQ_MODEL_INTERFACE.md` matches both the files and the manifest; all model-directory files except the manifest itself are listed. **No hash mismatch, no missing listed file, no unlisted model file.**

Flags / ambiguities:
- **[minor] interface_header_generated_timestamp_stale:** VQ_MODEL_INTERFACE.md header still says Generated 2026-12-21T16:11:21Z while current manifest/export is 2026-12-21T16:23:35Z. Corrected hashes and explicit ERRATUM are present; only the header timestamp (and §5 withdrawn bullet wording) lag.
- **[minor] withdrawn_round1_scs_sentence_still_in_section5:** Interface ERRATUM says Round-1 +R SCS p~1.70e-4 result is WITHDRAWN and NOT evidence, but §5 bullet still calls it 'strong numerical evidence' without an inline withdrawal marker. Treat §5 first bullet as withdrawn per erratum; any pre-11:24 ET Round-2 runs on old export must be discarded/re-run.
- **[info] pending_exact_rational_export:** Interface §6 promises a future VQ_exact_rational_* export built in the exact integer/rational isotypic basis; no such file exists in Pod1 Round-2 tree at audit snapshot.
- **[info] unhashed_narrative_and_script:** VQ_MODEL_INTERFACE.md, agents/qd-pod1/scripts/export_vq_model.py and model/VQ_MODEL_SHA256.json itself are not hash-listed inside VQ_MODEL_SHA256.json (manifest covers model data only); their sha256 values are recorded in this audit inventory.
- **[info] vq_blocks_raw_sign_vs_apsd_conic_sign:** VQ_blocks_rowmajor.npz stores raw +R (R x = svec(B(x))) and is unchanged from Round 1 (hash b05bd57f...); exported PSD matrices VQ_full_Apsd_rowmajor/colmajor and reduced ones store A_row = -R including the 10 VQ blocks (as required by conic form A x + s = b). Do not feed VQ_blocks_rowmajor.npz directly as an A matrix without the sign flip.
- **[info] float_images_not_exact_rationals:** All exported coefficient arrays are float64/float32 images (blocks float32, matrices float64) of exact algebraic coefficients; exact rational Farkas certification must not treat these floats as exact. Exact integer N (denominators {1,2,4,8}) is in Round-1 qd-p1-w04 pivot_parameterization_full_4208.npz.
- **[info] narrative_numeric_claim_not_rerun:** Interface §3 full-space direct 1080x1080 K_V min-eig -0.042622297525739636 equals round1 qd-pod1 vq_blocks_at_scs.json union_min_eig; vq_block_probe.json older lead probe recorded -0.042622297477293514 (difference ~4.84e-11). Diagnostic only; not re-run in this interface audit.

### 2.1 Pre-fix / post-fix revision erratum history

- **Pre-fix snapshot:** First audit snapshot (49/49 checks) passed against this pre-fix export: old manifest+files and old interface table matched. HOWEVER the first export was mathematically sign-inconsistent: VQ rows were stacked as +R in Apsd while conic form A x + s = b requires A=-R, so it enforced -K_V(x)>=0 (invalid). This was caught by other Pod4 tracking and fixed by Pod1.
  - pre-fix manifest sha256 `bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691` bytes 3723; pre-fix interface sha256 `43a84a35001982cb35e8496ddc349d9d76aaf5b84f5ef03a011e0aa891935f63` bytes 11004; pre-fix exporter sha256 `931a3dbdbbc344fc...`.
- **Post-fix snapshot:** exported_utc=2026-12-21T16:23:35Z, manifest sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` bytes 3865, interface sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef` bytes 12201, exporter sha256 `c412e2870755d1f79e93bb265e28668aabfde30b1e4a1beef26c47ac901137ef`.
  - change: export_vq_model.py now sets Apsd_vq = -(stack R); the 13,552 VQ rows in the four VQ-containing Apsd matrices equal -Rstack; VQ_blocks_rowmajor.npz remains raw +R (unchanged hash b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315). Manifest VQ_MODEL_SHA256.json regenerated at 16:23:35Z.
- **Changed model files (old → new):**
  - `VQ_full_Apsd_rowmajor.npz`: 11227318B `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` → 11227253B `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`
  - `VQ_full_Apsd_colmajor.npz`: 11058145B `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503` → 11058030B `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`
  - `VQ_red4208_Apsd_rowmajor.npz`: 17016014B `df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02` → 17016233B `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`
  - `VQ_red4208_Apsd_colmajor.npz`: 16967246B `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` → 16967298B `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`
- **Unchanged model files:** ['VQ_blocks_rowmajor.npz', 'VQ_blocks_meta.json', 'VQ_psd_labels.json', 'VQ_psd_dims.npy', 'VQ_svec_col_row_perm.npy', 'VQ_T_4208_float.npz', 'VQ_full_Aeq749.npz', 'VQ_full_Aeq793_all.npz', 'VQ_full_Aineq44.npz', 'VQ_full_bpsd.npy', 'VQ_full_bineq.npy', 'VQ_full_q.npy', 'VQ_red4208_Aineq44.npz', 'VQ_red4208_q.npy', 'VQ_red4208_bpsd.npy', 'VQ_red4208_bineq.npy', 'VQ_eq749_row_indices.npy']
- **Status at audit snapshot:** `{'interface_erratum_present': True, 'interface_hash_table_corrected': True, 'interface_generated_header_still_old': True, 'round1_scs_vq_probe_withdrawn_in_erratum': True, 'note': "Interface erratum explicitly withdraws the Round-1 +R SCS p~1.70e-4 diagnostic and lists corrected hashes; the header 'Generated:' timestamp was not refreshed and §5 first bullet still contains the withdrawn diagnostic sentence without inline withdrawal marker (contradiction mitigated only by the erratum block at top)."}`

## 3. Model schema (verified from files)

- Variables: **4957** = old degree-3 392 (p=1, a_d=10, b_d=10, real T3=371) + X 20 + E 1463 + T 3082. Order: `{'old_degree3': '0..391 (392)', 'X': '392..411 (20)', 'E': '412..1874 (1463)', 'T': '1875..4956 (3082)'}`.
- PSD blocks: **32** = 22 prior old+K blocks + 10 `VQ:*` blocks. Dims: `[42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]`.
- PSD svec rows: **33048** = old/K 19496 + VQ 13552. Per-block rows: `[903, 210, 78, 21, 300, 78, 300, 78, 1176, 300, 1275, 1225, 3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176, 3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176]`.
- Sparse shapes/nnz: `{'VQ_full_Apsd_rowmajor': [33048, 4957], 'VQ_full_Apsd_colmajor': [33048, 4957], 'VQ_red4208_Apsd_rowmajor': [33048, 4208], 'VQ_red4208_Apsd_colmajor': [33048, 4208], 'VQ_full_Aineq44': [44, 4957], 'VQ_red4208_Aineq44': [44, 4208], 'VQ_full_Aeq749': [749, 4957], 'VQ_full_Aeq793_all': [793, 4957], 'VQ_T_4208_float': [4957, 4208]}`; nnz `{'Apsd_rowmajor': 3463538, 'Apsd_colmajor': 3463538, 'Apsd_red_rowmajor': 6811320, 'Apsd_red_colmajor': 6811320, 'Aineq44': 251, 'Aineq44_red': 202, 'Aeq749': 12864, 'Aeq793': 16548, 'T': 18745}`.
- `b_psd`: nonzero only at row **[3444]** value [1.0] = first row of block 10 `old:M2_triv` (offset 3444).
- `b_ineq`: nonzero only at row **[1]** value [1.0]; row 1 is `49 p <= 1`, nonzeros `{'0': 49.0}`.
- `q_full = [[0, -1.0]]` = `-e_p`; q reduced nonzero count 1; `qred = T^T qfull` exact.
- Equality ranks (mod primes [1000003, 998244353, 1000000007]): Aeq793 [749, 749, 749], Aeq749 [749, 749, 749], Aineq44 [21, 21, 21]. `Aeq749` is rows of `Aeq793` selected by `VQ_eq749_row_indices.npy`; rank 749 over three primes ⇒ exact rank_Q 749 (selected 749 rows gives ≤749).
- Reduced parameterization: T is 4957×4208 float64 sparse (nnz 18745), equals Round-1 w04 `N_num/N_den` with denominators [1, 2, 4, 8]; `Aeq793 @ N_int == 0` exactly; `Aeq793 @ T == 0` to float roundoff 0.0; reduced files = full @ T.

## 4. Extracted definitions / operator inequalities / coefficients

### 4.1 Protocol (unchanged CLMW degree-4)

- Graph: G = C7 strong-product C7 on Z7 x Z7; |V|=49; u ~= v iff max(norm7(u0-v0), norm7(u1-v1)) <= 1 (includes equality/confusability); m=11, N=49, M sites=539, Q0=[[0, 0], [0, 1], [1, 0], [1, 1]].
- Constraints: ['H >= 0', 'Tr H = 1', 'A_i^u >= 0 for i=0..m-1, u in Z7^2', 'sum_u A_i^u = H for all i', 'A_i^u A_j^v = 0 for i != j and u ~= v'].
- Normalization: tau(X)=Tr(X)/d, tau(1)=1, p=tau(A_i^u)=1/(49d) for genuine protocols.

### 4.2 Prior K_i localizers

- `K_i(Q0) = [[L_(H^2), L_(H B_i)],[L_(B_i H), L_(B_i^2)]] >= 0`, `B_i(Q0)=sum_(u in Q0) A_i^u`.
- sum_i K_i(Q0) = [[m L_{H^2}, L_{H V_Q}], [L_{V_Q H}, sum_i L_{B_i^2}]]; B_i B_j=0 (i!=j).

### 4.3 New valid V_Q Gram localizer (omitted from prior K-lift)

- `B_i(Q0) = sum_(u in Q0) A_i^u`, **`V_Q = sum_(i=0)^(m-1) B_i(Q0)`**.
- Basis `W = W = span{1} union {A_{j,x}} (dim 540 at m=11)`; Gram matrix `L_{XY}[w,w'] := tau(w^dagger X Y w') (Gram matrix in <U,V>=tau(U^dagger V))`.
- Validity: For any self-adjoint X,Y, L_{XY} is a Gram matrix hence PSD; H and V_Q are self-adjoint, so K_V >= 0.
- **Operator inequality:** `K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] >= 0; equivalently L_{(cH+dV_Q)^2} >= 0 for all real c,d.`
- Not implied by K_i: Summing the ten K_i blocks gives multiplier m on L_{H^2} and Schur complement L_{V_Q^2} >= (1/m) L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}; K_V >= 0 gives the m-times stronger L_{V_Q^2} >= L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}. B_i B_j=0 for i!=j because all vertices of Q0 are mutually confusable.
- Other localizers: ['L_{V_Q^2} is bottom-right principal block of K_V', 'L_{(H-V_Q)^2} = [I,-I] K_V [I; -I]^T is compression of K_V; adds nothing once K_V imposed', 'L_{V_Q^2} is m times old block AA; L_{H^2} is top-left of every K_i and K_V']; symmetry: V_Q invariant under S_m and D4(Q0); K_V commutes with H0 = S_{m-1} x D4(Q0); restricted to D4-adapted H0-isotypic basis Q used for K_i, block-diagonalizes into 10 doubled realified blocks with same dimensions as K master blocks.
- Coefficient build (exact algebra, prior orbit data):
  - `HH`: L_{H^2}: identical to K blocks HH (old 392 + X 20)
  - `HA_old`: tau(H V_Q)=m*cHA; tau(H V_Q A_{j,v}) = cHA1_rel[0,v]+(m-1)cHA1_rel[1,v] (independent of message j); tau(A_{j,v} H V_Q) = cAH1_rel[0,v]+(m-1)cAH1_rel[1,v]
  - `HA_new`: T_V[s,t] = sum_i tau(A_s H B_i(Q0) A_t)
  - `AA_old`: tau(V_Q^2)=m*cA2; tau(V_Q^2 A_{j,v}) = cAA1_rel[0,v]+(m-1)cAA1_rel[1,v]
  - `AA_new`: E_V[s,t] = sum_i tau(A_s B_i(Q0)^2 A_t)
  - `message_categories`: {'0': 'both center', '1': '(center,other)', '2': '(other,center)', '3': '(other,other same msg)', '4': '(other,other diff msg)'}
  - `message_counting`: if msg(s)==msg(t): value = val[0,vp]+(m-1)*val[3,vp]; else value = val[1,vp]+val[2,vp]+(m-2)*val[4,vp]
  - `projection`: Same_vp = sum_{msg(s)=msg(t), vp} outer(Q_s,Q_t); Diff_vp = sum_{msg(s)!=msg(t), vp} outer(Q_s,Q_t); Q^dagger T_V Q = sum_vp (val0+(m-1)val3) tensor Same_vp + (val1+val2+(m-2)val4) tensor Diff_vp; same for E

### 4.4 svec conventions (CRITICAL) and independent solver probe

- **scaling:** upper-triangle, off-diagonal entries multiplied by sqrt(2); diagonal entries unscaled; complex Hermitian blocks realified [[Re,-Im],[Im,Re]] giving nreal=2*nc real coordinates
- **rowmajor:** i outer, j>=i; SCS 3.4 PSD cone expects this order
- **colmajor:** j outer, i<=j (outer column index j, inner row i<=j); CLARABEL PSDTriangleConeT expects this order
- **permutation:** colmajor_row[k] = rowmajor_row[perm[k]]; VQ_svec_col_row_perm.npy shape (33048,) int64; blockwise upper-triangle permutation
- **sign_and_conic_form:** A x + s = b, s in K; PSD rows store A = -R where R x = svec(B(x)); b_psd is constant part; nonneg rows A_ineq x + s = b_ineq
- **psd_row_counts:** row count per realified block of dimension d is d(d+1)/2

- Independent probe (`scripts/svec_convention_probe.py`): versions clarabel=0.11.1, scs=3.4.0; tests `{'colmajor_of_PSD': {'clarabel_status': 'Solved', 'scs_status': 'infeasible'}, 'rowmajor_of_PSD': {'clarabel_status': 'PrimalInfeasible', 'scs_status': 'solved'}}`; verified=True. Conclusion: CLARABEL PSDTriangleConeT accepts column-major upper-triangle sqrt2 svec; SCS 3.4 accepts row-major upper-triangle sqrt2 svec.

### 4.5 Equalities, inequalities, objective, reduced parameterization

- **Aeq793_all:** 793 valid augmented rows = 53 old + 552 zero-variable + 188 sum-rule rows; int64 sparse
- **Aeq749:** 749 independent rows selected from Aeq793_all by VQ_eq749_row_indices.npy; rank 749 over Q (verified mod primes)
- **Aineq44:** 44 inequality rows, rank 21; row index 1 is 49p <= 1 (b_ineq[1]=1); b_ineq nonzero only at row 1
- **b_psd:** nonzero only at row 3444 = 1.0, first row of old:M2_triv block (offset computed from dims)
- **objective_q:** q_full = -e_p (index 0 = -1.0); q_red = T^T q_full

- **primal:** x in R^4957 (or z in R^4208): Aeq749 x = 0, Aineq44 x >= b_ineq, and 32 PSD blocks B_k(x) >= 0 (22 prior + 10 V_Q)
- **objective:** max p = x[0] (cap 49p <= 1); p=1/(49d)
- **exclusion_condition:** exclusion of m=11 iff homogeneous cone C_VQ intersect {p=1} = empty
- **farkas_certificate:** dual PSD blocks Y_k >= 0, lambda >= 0 for inequalities, y_eq free, with A^T y = 0 (or dual bound D <= 0 for max-p) and strict negative pairing b^T y < 0
- **current_status:** SCS diagnostic only; no exact/rational Farkas certificate yet (Round-1 SCS time-limited, not converged)

## 5. Complete file inventory at snapshot

| relpath under `runs/round2/pod1_quantum_upper_vq/` | bytes | sha256 | role |
|---|---:|---|---|
| `VQ_MODEL_INTERFACE.md` | 12201 | `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef` | interface_document |
| `agents/qd-p1-w04/outputs/zero_expansion_scan.json` | 2943 | `529642f965fe55486c3e6bda603afa9ac8045af1dec972f87f4aef236f7e1b74` | pod1_worker_artifact |
| `agents/qd-p1-w04/scripts/explore_zero_expansions.py` | 3862 | `dbedabbbfde0eb6081be1e4fdf75b172220facba31e46c5a71558ec0a807a144` | pod1_worker_artifact |
| `agents/qd-p1-w04/scripts/round2_common.py` | 2907 | `dae53c764b512f48dacf49eee609fd4a99233f0a41682bbdc890153423006d37` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/homog_red_long_receipt_BADZERO.json` | 4089 | `ee99c3c7e3e04cad0e1c89fe0b3667252de8481e1f29af14a7c5e9c3aaaab82f` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/homog_red_long_xy_BADZERO.npz` | 1437 | `d88501f1327849fd3a48539c3e9e0a95cd7c24e1d33819449969e3681371f8b4` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/log_homog_red_long.txt` | 1028 | `21f9f186e9e29194fdf74e0e3ca1c239def86263171dd143a69d92a6b60920b3` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/log_homog_red_long_BADZERO.txt` | 2481 | `51fa14e99e0bb18719f108535fbce7b4ada7854aa8c3689af0cba96cdc7051c7` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/log_maxp_red_long.txt` | 1409 | `49535775b95ffa7456b619c35fd103d8a0830c1363af5cdc1c03aaa4981b28c0` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/pid_homog_red_long` | 6 | `d3113196598b0e95fd699e9f11a45f26c76030d19e0caa6030b218ed83ba6d2c` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/pid_maxp_red_long` | 6 | `eb7944d364e4e6af49f7e9af41a53f319ae40b7379acba937cad71018676ebe4` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/smoke_maxp_receipt.json` | 5740 | `df9b5f552d847995986edf6f6c8ec592b18413d659aa3e68759d7a7a6deb0f06` | pod1_worker_artifact |
| `agents/qd-p1-w07/outputs/smoke_maxp_xy.npz` | 239544 | `c3bc4693dfe1b3e4d91d8af47c5e78bb340380d81f39228a6f4a76309f819ad1` | pod1_worker_artifact |
| `agents/qd-p1-w07/scripts/run_scs_vq.py` | 13478 | `87b65030b6650c6a992320a230b42e76ae9b77632de8ea39314f367027f7638d` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/bench_full_maxp_nochordal.json` | 4124 | `7bd86b5415df64a6c08161e38dfec31aa78b15db93da0369854b00fec6f127bb` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/bench_full_maxp_nochordal_arrays.npz` | 6328 | `7687fa4fa9c8d7bcc03b29c67f12e863fee13416c0419d0db1d0c492e7898155` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/logs/bench_full_fixedp1_49.log` | 2703 | `0360bac1212b4d50525215b0cb8673fb0f26c0833646ec6ecfced0cbc4ce5434` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/logs/bench_full_maxp.log` | 2905 | `7d3932d81cda5870b6c58a52ed90bf9004d4800d71351c7d38e07d7d2c371e65` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/logs/bench_full_maxp_nochordal.log` | 3610 | `8af0b8b79dfd8547b951707a3421d475c7c550e9f4cb65a2cd64a767b4a6781a` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/logs/conditioning_vq.log` | 2267 | `d69523ec5c5a2cfd71f72d1690093e5b0d5bcdcadcccbe3f5f77fed23b73095f` | pod1_worker_artifact |
| `agents/qd-p1-w08/outputs/vq_conditioning.json` | 16868 | `8094f8833914a80198c76dd9f386dd2fc50dfdfe7f6209f7d37d79c58ed29353` | pod1_worker_artifact |
| `agents/qd-p1-w08/scripts/conditioning_vq.py` | 11016 | `c2452140f82107ae34f2cae650bd35414cf64550fea1b0ce16ef7f4649ad80ce` | pod1_worker_artifact |
| `agents/qd-p1-w08/scripts/run_clarabel_vq.py` | 14237 | `cca783ec41ef1a981a71bee2350be69de76fbdf28192c3c379678901c08fb4ee` | pod1_worker_artifact |
| `agents/qd-p1-w09/scripts/certify_dual.py` | 94466 | `c08216f605a68aa63dbc363cb2c46d7724dd5b4da7f96832b75f75827dd08f77` | pod1_worker_artifact |
| `agents/qd-p1-w11/outputs/rebuild_check.json` | 23456 | `b4d15c3dc0e25cb8c1120770717d495869ed3cb62e89f73058dbb25b4f8e9aa7` | pod1_worker_artifact |
| `agents/qd-p1-w11/scripts/audit_vq_model.py` | 29762 | `9041290e8b99e16d8c25b8e50f569bcda2fd0cf2c047d995371c42ec3a43de00` | pod1_worker_artifact |
| `agents/qd-p1-w13/outputs/vq_model_semantics_check.json` | 1955 | `b4b34b273bd4f453f89af67c87d911ab65cc1194055480274d5b3d035f035c5e` | pod1_worker_artifact |
| `agents/qd-p1-w13/scripts/check_vq_model_semantics.py` | 6374 | `a7a67b6f0856aca69645008739dc87c80a8c89c2d22871316d5b100f3aed8739` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/common_kernel_vq.json` | 16594 | `6bd79e74bc09be6130e574a87bba2000e8ff27572bd130b33c60fe641f998340` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/common_kernel_vq.npz` | 13901 | `e812c1fa5151aadc703a91d7f60291d3ecae3b52643c7655e28488cd1e1b962a` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/dual_lp.json` | 984 | `8fd151cd262e50e0fb6e38895ba8e5e6a7b0c3f915269e146a6c6c83764accf1` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/dual_lp_block_scalar_x.npy` | 6728 | `8718dc39554879139c5c03ae0cbd71159d0f5a1bc2787c313732a159f82a83c2` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/dual_lp_diagonal_x.npy` | 16224 | `a8b082945594ba35a18a73fcd099ebec4cc5d85359612f98b8660cb0d26f960c` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/facial_vq.log` | 2633 | `02d135d0607f3ccdaa0a85a8435674ef47e0375f0ba803756f4d496caa19742f` | pod1_worker_artifact |
| `agents/qd-p1-w14/outputs/rank_checks.json` | 1888 | `a1f828209bdc6c0b2dd2783aa087e7f5b7bfd26d12ed7506b1c459069bf08fe7` | pod1_worker_artifact |
| `agents/qd-p1-w14/scripts/01_rank_checks.py` | 6834 | `efd851c09268fc3d4de19c327e42ac3d53f201d52e3dade61d9b66fa31e0e480` | pod1_worker_artifact |
| `agents/qd-p1-w14/scripts/02_dual_lp.py` | 4471 | `59fa8989efdbfe8e5bdd5771779f35033101db9f8318495d07a8a19b72d9671b` | pod1_worker_artifact |
| `agents/qd-p1-w14/scripts/03_facial_vq.py` | 12633 | `ab2086d703938eeb9d1ad882fc312af2171b6780d8eef78eaf8c514e476586f9` | pod1_worker_artifact |
| `agents/qd-p1-w15/scripts/exact_psd.py` | 96261 | `9d7f45e5f083e8d76c7af118fe0f917be3cfa0990f4046731af1d5ffe0f7bfaf` | pod1_worker_artifact |
| `agents/qd-p1-w17/outputs/scs_vq_smoke.json` | 3266 | `75bcf4b31bb16715b62c6b14af0476178eeaff54fa90fd3c19395a1016840253` | pod1_worker_artifact |
| `agents/qd-p1-w17/outputs/scs_vq_smoke_x.npz` | 18459 | `fc2ad1e6b8eb1ee990262a1c8c38295374d56cfaedacfbb2f882dc839e0e9be7` | pod1_worker_artifact |
| `agents/qd-p1-w17/outputs/scs_vq_smoke_y.npz` | 107398 | `01b0582e10ec9701ebea71008c5b81ce9f5578a2f63c73f8f604a3e781ab1a26` | pod1_worker_artifact |
| `agents/qd-p1-w17/outputs/vq_model_verification.json` | 2707 | `c8eccfd26070a35c8615379e1d65ba7f8fe1e4ceabf40073bfa43d6d127314ab` | pod1_worker_artifact |
| `agents/qd-p1-w17/scripts/run_scs_vq.py` | 16052 | `a2b69c81cd629ee6def0eafa20a623785ad6544f2856e316d34cc78cdf97258e` | pod1_worker_artifact |
| `agents/qd-p1-w17/scripts/verify_vq_model.py` | 4353 | `0e45ca51ebe1fc89c38f58b5d6f01091f10735c80fab85842dc31ed14c3d3c72` | pod1_worker_artifact |
| `agents/qd-p1-w17/scripts/w17vq.py` | 5947 | `8dac71a4962ef8bc8001e629c7e8874e993655238c7e383d1fc7ca4ab17eeb71` | pod1_worker_artifact |
| `agents/qd-p1-w19/outputs/d4_sum13_real_construction.json` | 2500 | `03773fba3ca8b9399b063f56c5e49e471a4374dc0e578058b0c3abd3259bdcb0` | pod1_worker_artifact |
| `agents/qd-p1-w19/outputs/d4_sum14_real.json` | 1457 | `62df81b32e27e6bbd14484383f85701a0b6ea66941525e6251488d6d4969bd2d` | pod1_worker_artifact |
| `agents/qd-p1-w19/outputs/exact_d4_sum13.json` | 1132 | `e735efbd911d313504ecb5051288b1c1b89dc7bf7819b3a61ddd82f8e2324c8a` | pod1_worker_artifact |
| `agents/qd-p1-w19/outputs/exact_d4_sum14.json` | 1141 | `67fd8cb4ff3f8fce71ee748e7841d38a7cdd78d5ac3c2cecd3daf2a0bc783ea3` | pod1_worker_artifact |
| `agents/qd-p1-w19/outputs/local_mutations_d4.json` | 674 | `3dfc71c62b4b85ad4b804cbc43693f2d09a462ab42b7cd77a014da6cf75104e0` | pod1_worker_artifact |
| `agents/qd-p1-w19/scripts/analyze_H4.py` | 3130 | `40f17ac991d5798a730b79c48173ea9d6bac153aa6303468482dfcc0cad238f6` | pod1_worker_artifact |
| `agents/qd-p1-w19/scripts/exact_d4.py` | 2443 | `491014de7bc4224e58a67690078f8e5f70a1fbda32282a1924e9f280e98ad1b7` | pod1_worker_artifact |
| `agents/qd-p1-w19/scripts/exact_d4_sum14.py` | 2154 | `6ec7b900b9bb553ee66bbac5da48fb967f9d89deab5ce0ba7f0d9f7815e9eb7b` | pod1_worker_artifact |
| `agents/qd-p1-w19/scripts/local_mutate_d4.py` | 2174 | `cd46be738134ce3190fe5ebcd510114aa552c29f5d859891d2eb0eb765fb2183` | pod1_worker_artifact |
| `agents/qd-p1-w19/scripts/vecopt.py` | 5404 | `9bc3abdc81ad231d1f0e01deb5cac4428b6d4d00761fa7d04e46b063d106da5c` | pod1_worker_artifact |
| `agents/qd-p1-w21/outputs/seed_analysis.json` | 3249 | `202d7e692d1dbf839f2d2a59c5530793dfb637961d9256a57883ac5c891dd99b` | pod1_worker_artifact |
| `agents/qd-p1-w21/scripts/psd_lib.py` | 5687 | `64e56409dd1a014ae21c9f83fc191c7bd5e84bfa81100f9faa17daf0f1569e87` | pod1_worker_artifact |
| `agents/qd-p1-w21/scripts/seed_analysis.py` | 8028 | `b2daa71a252415550ee911108735262eb88c6f9cca49d67334337a5c48ef55a3` | pod1_worker_artifact |
| `agents/qd-p1-w22/outputs/check_w19_and_strip_sdp.json` | 1459 | `2696b0522dbfc24ff04152e74f2a15fef6d5edd32a589131c7ebb7ad5cc13549` | pod1_worker_artifact |
| `agents/qd-p1-w22/scripts/check_w19_and_strip_sdp.py` | 2902 | `0c184ea4bb44a6599bb3c2c316ba55743df70191aa1ab755616964d25e456fc7` | pod1_worker_artifact |
| `agents/qd-p1-w23/outputs/audit_vq_model.log` | 1978 | `46bb2d107cef0b1e7613d6e2eea5964f088a4e84456f4d376f0e7e438a0fa9c2` | pod1_worker_artifact |
| `agents/qd-p1-w23/scripts/audit_vq_model.py` | 30562 | `d47072d3d04e0f2e6f58698a15a582912dbcce8a2a207112c87ca76c34b0d56d` | pod1_worker_artifact |
| `agents/qd-pod1/outputs/scs_corrF1.log` | 1248 | `0600bd478e44f946ba38eeed95ea4ca7f7842a050732897b737824fad2fbe3ae` | pod1_worker_artifact |
| `agents/qd-pod1/outputs/scs_long1.json` | 2292 | `adf009e1848c274648f12eca4a300599935bc24fb11449edd1efa274f88e964c` | pod1_worker_artifact |
| `agents/qd-pod1/outputs/scs_long1.log` | 2254 | `5e26e5b42f14eb6d0d66b89dd7fb4f4943634fa6d9d25c617d4e4c19fb698e62` | pod1_worker_artifact |
| `agents/qd-pod1/outputs/scs_long1_xy.npz` | 173914 | `9f92bc6ff4eda5e16cbd92ee87404a54d38e0a6f982f4489367e977b01880830` | pod1_worker_artifact |
| `agents/qd-pod1/outputs/scs_longF1.log` | 1455 | `624b673bb83620084a0e394213a438bfc49f5ea228c6918ec61975f5c355b1fd` | pod1_worker_artifact |
| `agents/qd-pod1/scripts/export_vq_model.py` | 9512 | `c412e2870755d1f79e93bb265e28668aabfde30b1e4a1beef26c47ac901137ef` | exporter_script |
| `agents/qd-pod1/scripts/run_long_scs.py` | 2790 | `b6f1f41c3acf827159c132245334019c877151be8134870b2014335798dc41bc` | pod1_worker_artifact |
| `agents/qd-pod1/scripts/run_long_scs_full.py` | 2885 | `6648cbf99a16e479852f143432a8e9f44b9eb900f919086c406f58ae6c1c76e4` | pod1_worker_artifact |
| `model/VQ_MODEL_SHA256.json` | 3865 | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` | hash_manifest |
| `model/VQ_T_4208_float.npz` | 32807 | `a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212` | model_artifact |
| `model/VQ_blocks_meta.json` | 1219 | `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1` | model_artifact |
| `model/VQ_blocks_rowmajor.npz` | 11486390 | `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` | model_artifact |
| `model/VQ_eq749_row_indices.npy` | 6120 | `797dd668ceffd8eec7cf4f4e16ada71e0cb1a4a4d610cf70b032fb833efb0bad` | model_artifact |
| `model/VQ_full_Aeq749.npz` | 23849 | `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e` | model_artifact |
| `model/VQ_full_Aeq793_all.npz` | 26406 | `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e` | model_artifact |
| `model/VQ_full_Aineq44.npz` | 1242 | `0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791` | model_artifact |
| `model/VQ_full_Apsd_colmajor.npz` | 11058030 | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` | model_artifact |
| `model/VQ_full_Apsd_rowmajor.npz` | 11227253 | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` | model_artifact |
| `model/VQ_full_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` | model_artifact |
| `model/VQ_full_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` | model_artifact |
| `model/VQ_full_q.npy` | 39784 | `a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5` | model_artifact |
| `model/VQ_psd_dims.npy` | 384 | `b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909` | model_artifact |
| `model/VQ_psd_labels.json` | 1051 | `03dde296b9b2ba64b785251f280018a22fd648eb5b19fd409609614c161bdcd1` | model_artifact |
| `model/VQ_red4208_Aineq44.npz` | 1246 | `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c` | model_artifact |
| `model/VQ_red4208_Apsd_colmajor.npz` | 16967298 | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` | model_artifact |
| `model/VQ_red4208_Apsd_rowmajor.npz` | 17016233 | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` | model_artifact |
| `model/VQ_red4208_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` | model_artifact |
| `model/VQ_red4208_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` | model_artifact |
| `model/VQ_red4208_q.npy` | 33792 | `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735` | model_artifact |
| `model/VQ_svec_col_row_perm.npy` | 264512 | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` | model_artifact |

## 6. Verification checks (all executed by `scripts/audit_interface.py`)

- PASS — `manifest_all_listed_files_exist_hash_and_bytes_match` — listed=21 mismatches=0 missing=[]
- PASS — `model_dir_files_all_listed_except_manifest_itself` — unlisted=[]
- PASS — `interface_md_hash_table_matches_files_and_manifest` — md_rows=21 manifest_entries=21 mismatches=[]
- FAIL — `interface_generated_timestamp_matches_manifest_exported_utc` — interface=2026-12-21T16:11:21Z manifest=2026-12-21T16:23:35Z
- PASS — `labels_dims_match_psd_dims_npy`
- PASS — `manifest_psd_dims_match`
- PASS — `blocks_total_32_old22_vq10`
- PASS — `psd_rows_total_33048_old19496_vq13552`
- PASS — `vq_dims_match_blocks_meta`
- PASS — `vq_block_rows_match_meta`
- PASS — `vq_total_rows_13552`
- PASS — `array_shapes_and_nnz_match_manifest` — shapes/nnz as expected
- PASS — `all_sparse_matrices_finite`
- PASS — `bpsd_only_row_3444_value1` — rows=[3444] offset_block10=3444 label10=old:M2_triv
- PASS — `bineq_only_row1_value1`
- PASS — `q_full_is_minus_e_p`
- PASS — `bpsd_and_bineq_identical_full_vs_reduced`
- PASS — `Aineq_row1_is_49p_cap` — row1={0: 49.0} rhs=1.0
- PASS — `perm_is_permutation_of_0_to_33047`
- PASS — `perm_matches_blockwise_rowmajor_to_colmajor_formula`
- PASS — `Apsd_colmajor_equals_Apsd_rowmajor_permuted_rows` — diff_nnz=0 maxabs=0
- PASS — `VQ_blocks_rowmajor_stack_equals_NEGATIVE_last_13552_rows_of_Apsd_rowmajor_Asign` — (-R vs Apsd VQ rows) diff_nnz=0; (+R vs Apsd VQ rows) diff_nnz=3194867; VQ rows stored as A=-R per sign convention
- PASS — `VQ_blocks_rowmajor_file_R_shapes_match_meta`
- PASS — `VQ_blocks_float32_dtype_matches_round1`
- PASS — `T_float_equals_round1_Nnum_over_Nden` — diff_nnz=0
- PASS — `T_denominators_subset_1_2_4_8`
- PASS — `Aeq793_times_exact_integer_N_is_zero` — nnz=0
- PASS — `Aeq793_times_T_float_zero_within_float_roundoff` — maxabs=0.000e+00
- PASS — `Aeq749_times_exact_integer_N_is_zero` — nnz=0
- PASS — `Aeq793_all_equals_round1_E_aug_full_793`
- PASS — `eq749_row_indices_unique_in_range`
- PASS — `Aeq749_equals_E793_selected_rows`
- PASS — `full_Aineq44_equals_prior_w06_ineq_block`
- PASS — `Aeq793_rank_749_over_multiple_primes` — primes=[1000003, 998244353, 1000000007] ranks=[749, 749, 749]
- PASS — `Aeq749_rank_749_over_multiple_primes` — primes=[1000003, 998244353, 1000000007] ranks=[749, 749, 749]
- PASS — `Aineq44_rank_21_over_multiple_primes` — primes=[1000003, 998244353, 1000000007] ranks=[21, 21, 21]
- PASS — `VQ_red4208_Apsd_rowmajor_equals_full_Apsd_rowmajor_times_T` — diff_nnz=0 maxabs=0.000e+00
- PASS — `VQ_red4208_Apsd_colmajor_equals_reduced_rowmajor_permuted_rows` — diff_nnz=0
- PASS — `VQ_red4208_Aineq44_equals_full_Aineq44_times_T` — diff_nnz=0
- PASS — `VQ_red4208_q_equals_T_transpose_qfull`
- PASS — `round2_VQ_blocks_equal_round1_lead_vq_blocks_elementwise`
- PASS — `old22_dims_match_prior_w06_block_metadata`
- PASS — `first_19496_Apsd_rows_equal_prior_w06_A_psd_block` — diff_nnz=0
- PASS — `Aineq44_equals_prior_w06_ineq_rows`
- PASS — `qfull_equals_prior_q`
- PASS — `bpsd_first19496_equals_prior_bpsd`
- PASS — `bineq_equals_prior_bineq`
- PASS — `round1_scs_vq_probe_is_marked_diagnostic_only`
- PASS — `independent_svec_probe_confirms_clarabel_colmajor_scs_rowmajor` — probe_file=svec_convention_probe.json exists=True

## 7. Provenance inputs (read-only) and versions

- `prior_w06:A.npz`: exists=True bytes=672603 sha256=`1b78d5337aaf1aeb76bd2de7edf20e35ccedffc8ae0c357d4856ab1a3b929bde`
- `prior_w06:b.npy`: exists=True bytes=156872 sha256=`61d1f075ee40fa11b41c8aeca4fdd37e064fc028b6a8254833c579d87260111c`
- `prior_w06:q.npy`: exists=True bytes=39784 sha256=`a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5`
- `prior_w06:block_metadata.json`: exists=True bytes=7110 sha256=`eeb30dea3729eec7a6ebd741a6cd28194bef0591d0d1d719e0bbe98157349a89`
- `round1:vq_blocks.npz`: exists=True bytes=11486390 sha256=`b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`
- `round1:vq_blocks_meta.json`: exists=True bytes=1219 sha256=`af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1`
- `round1:vq_blocks_at_scs.json`: exists=True bytes=353 sha256=`4031b6e995e6dcfbe83226952caf525edf838e3d7a4caa4fa5eaaa5d7fa6c49f`
- `round1:scs_vq_probe.json`: exists=True bytes=2027 sha256=`c493a811f6be2ecd4aa38f93c01d870736ea20605d8b3a2ee7fcc34eec5161c9`
- `round1:E_aug_full_793.npz`: exists=True bytes=19745 sha256=`f779e5bf62e524be33cfc9ea619fa5a4cf00147df8fe26b081748c10dacee13c`
- `round1:pivot_parameterization_full_4208.npz`: exists=True bytes=39041 sha256=`8e34568f28f6e10b131a4b4d51f8a4df14b1fe256d44a15d3b455d736b29ab3a`
- `round1:Ared.npz`: exists=True bytes=544713 sha256=`598119a6ee2099d81da67c115337ecc3ca46e410d87d5f6cdf12caf4db07da5f`
- `round1:Aord_clean.npz`: exists=True bytes=543465 sha256=`4088d05a06c29cc31db4a5227a31540e74a7077e2d11702bc49db96661f784e5`

- Runtime versions at audit: `{'python': '3.15.0', 'numpy': '2.5.4', 'scipy': '1.18.1', 'scs': '3.4.0', 'clarabel': '0.11.1', 'cvxpy': '1.9.4'}`
- Round-1 SCS diagnostic (NOT a certificate): `{'scs_vq_probe.json': {'solver': 'SCS', 'version': '3.4.0', 'diagnostic_only': True, 'status': 'solved (inaccurate - reached time_limit_secs)', 'iters': 3875, 'elapsed_s': 158.2333869934082, 'p': 0.00016973879645575465, 'dobj': -8.491002575205157e-05, 'aug_eq_max': 4.964807400579717e-08, 'ineq_viol': 1.6244348823765635e-08, 'min_psd_eig': -1.2767528853957488e-05}, 'vq_blocks_at_scs.json': {'p': 0.020405447160986193, 'union_min_eig': -0.042622297525739636}, 'vq_block_probe.json': {'p': 0.020405447160986193, 'K0_min_eig': -1.6185921796222306e-17, 'KV_min_eig': -0.042622297477293514}}`

## 8. Snapshot caveat

Pod1 Round-2 tree may grow during Round 2; this audit is a snapshot at audit_utc of every file present then, with full sha256 inventory.

