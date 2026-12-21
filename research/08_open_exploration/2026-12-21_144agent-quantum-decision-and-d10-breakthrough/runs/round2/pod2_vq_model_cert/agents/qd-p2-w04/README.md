# qd-p2-w04 — Independent svec / sign / scaling / hash audit of the V_Q blocks and exported model

**Agent:** `qd-p2-w04` · **Pod:** `pod2_vq_model_cert` · **Round 2 / task-42**
**Assignment:** independent audit of `vq_blocks.npz` (R0..R9) and the exported V_Q-strengthened model: shapes/dtypes, float32 precision, row-major √2-realified svec convention, reconstruction/Hermiticity at random x and SCS x, `A_row = -R` sign convention, hashes and 13,552-row consistency.

## Verdict

- **The R0..R9 blocks themselves are correct.** They are the row-major upper-triangle √2-scaled realified svec rows `R_k x = svec(B_k(x))` of the 10 `K_V` reduced blocks. No transpose, row-ordering, √2-scaling, or harmful conjugation error was found in `vq_blocks.npz` / `VQ_blocks_rowmajor.npz`.
- **CRITICAL SIGN ERRATUM in the initial export (fixed by Pod 1 at 11:22/11:23):** the first published `VQ_full_Apsd_rowmajor.npz` (sha256 `d31132…`) and derived colmajor/reduced files had VQ tail rows `19496..33047` equal to **`+R_k`** with `b=0`, while declaring `A=-R`. In conic form `Ax+s=b`, `b=0`, that gives slack `s = -A x = -R x = -svec(K_V(x))`; `s ∈ PSD` then imposed **`K_V(x) ⪯ 0`** instead of `K_V(x) ⪰ 0`. Old first-row receipt: `A[19496] == +R0[0]` (not `-R0[0]`). This is a real critical sign bug in the old export, not in R0..R9.
- **Corrected export now verified:** VQ tail rows = `-R_k` exactly (support and values), first row `A[19496] == -R0[0]` (max diff 0.0; vs `+R0[0]` diff 784.0), max abs diff over all VQ rows to `-R` is 0.0 (to `+R` is 1400.82). Old rows `0..19495` equal the prior export `A[:19496]` with 0.0 diff (268,671 nnz). Colmajor and reduced row/col files inherit the corrected sign and are exact.
- **Current corrected file hashes (verified on disk and against `VQ_MODEL_SHA256.json`):**
  - `VQ_full_Apsd_rowmajor.npz`: `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` (11,227,253 bytes)
  - `VQ_full_Apsd_colmajor.npz`: `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` (11,058,030 bytes)
  - `VQ_red4208_Apsd_rowmajor.npz`: `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` (17,016,233 bytes)
  - `VQ_red4208_Apsd_colmajor.npz`: `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` (16,967,298 bytes)
  - current `VQ_MODEL_SHA256.json`: `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; all 21 declared model files match actual sha256/bytes (no missing); `exported_utc = 2026-12-21T16:23:35Z` and `sign_convention` contains the erratum statement. Note: 12 `VQ_exact_rational_*` auxiliary files were added later (11:51–11:55) and are not in that manifest snapshot; they are advisory extras, not hash mismatches of the declared model (`checks.hashes.declared_mismatches = []`).
- **Superseded buggy export hashes recorded** (old manifest snapshot before 11:23 overwrite; old files no longer on disk): full rowmajor `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` (11,227,318 B), full colmajor `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503` (11,058,145 B), reduced rowmajor `df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02` (17,016,014 B), reduced colmajor `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` (16,967,246 B). Old export code evidence: the initial `export_vq_model.py` vstacked `vrows` without negation; corrected script uses `Apsd_vq = (-sp.vstack(vrows)).tocsr()`.

## R0..R9 block structure and precision

`vq_blocks.npz` (Round 1, `b05bd57f…`) and `VQ_blocks_rowmajor.npz` (Round 2, `b05bd57f…`) are **byte-identical**; meta files are identical (`af48cbb8…`). Keys exactly `R0..R9`; all `float32`, finite; each shape `(rows_k, 4957)`; `rows_k = nreal_k(nreal_k+1)/2`, `nreal_k = 4 b_k` (complex block size `2b_k`, realified dim `4b_k`).

| k | block | b | nreal | rows | copies |
|---:|---|---:|---:|---:|---:|
| 0 | A1_triv | 21 | 84 | 3570 | 1 |
| 1 | A1_std | 10 | 40 | 820 | 9 |
| 2 | A2_triv | 6 | 24 | 300 | 1 |
| 3 | A2_std | 3 | 12 | 78 | 9 |
| 4 | B1_triv | 12 | 48 | 1176 | 1 |
| 5 | B1_std | 6 | 24 | 300 | 9 |
| 6 | B2_triv | 12 | 48 | 1176 | 1 |
| 7 | B2_std | 6 | 24 | 300 | 9 |
| 8 | E_triv | 24 | 96 | 4656 | 2 |
| 9 | E_std | 12 | 48 | 1176 | 18 |

Total rows **13,552**, columns **4957**, full complex dimension `Σ copies·(nreal/2) = 1080` (matches `K_V` 1080×1080). Entry maxima range `20.0` (R3) to `700.41` (R0); float32 matvec vs float64 accumulation differences ~`1e-4` absolute on entries up to 700 (relative ~`2e-7`). The 22 old PSD blocks account for 19,496 rows; 10 VQ blocks add 13,552 → 33,048 total, matching `VQ_psd_dims.npy`, `VQ_psd_labels.json`, and manifest counts (`old_k_psd_rows=19496`, `vq_psd_rows=13552`, `psd_rows_total=33048`).

## svec ordering / √2 / conjugation audit (R0..R9 are correct `+R`)

Decoder used: real symmetric `M` of dim `d=nreal`, fill `M[i,j]=M[j,i]=v[r]/√2` for off-diagonal and `v[r]` for diagonal in order `i` outer, `j=i..d-1`, where `v = R_k x`. For a Hermitian complex block `C=A+iB`, realification is `M=[[A,-B],[B,A]]`; checks were `A` symmetric, `D=A`, `B` skew, `M` symmetric, `C` Hermitian (`C=A+iB`).

- **Random x** (fixed seed 20261221, `x~N(0,1)`, 4957-dim): max absolute realification/Hermiticity error `4.55e-13` (relative to `max|M|`: `1.92e-16`); all 10 blocks decoded; eigenvalues of realified `M` equal duplicated complex eigenvalues.
- **Round-1 SCS x** (`scs_probe_x.npz` via `reduction_map.npz` T, p=`0.0204054471609862`): max realification/Hermiticity error `5.55e-17` (rel `7.39e-17`).
- **Round-1 SCS-VQ x** (`scs_vq_x.npz`): max error `7.27e-26` (rel `6.82e-17`).
- **Union of decoded realified blocks at SCS x** (no multiplicities, dim 448): min eig = `-0.0426222975257396`, **identical to 0.0** diff vs `vq_blocks_at_scs.json`; first 10 union eigenvalues match reported to 0.0 diff.
- **Independent full-space 1080×1080 `K_V(x)`**, built directly from moment definitions (prior w06 orbit/layout/functions; not using R blocks): at SCS x `K_V` Hermiticity error 0; min eig `-0.0426222974772935` = `vq_block_probe.json` exactly; `K_0` min eig `-1.6185921796222306e-17` = reported exactly. Multiset of 1080 full `K_V` eigenvalues vs decoded reduced blocks repeated by copies: **max abs diff `8.634e-9`**, RMS `9.03e-10`. At random x: full-vs-decoded multiset max diff `4.69e-5` on eigenvalues of magnitude ~`7.4e3` (relative ~`6e-9`, consistent with float32 rounding). At `scs_vq_x`: full min eig `-2.1265e-6`, max `5.7728e-6`, full-vs-decoded max diff `7.32e-14`.
- **Alternative conventions at SCS x** (spectral max abs mismatch vs full `K_V`): rowmajor √2 **correct** `8.63e-9`; colmajor √2 `1.115`; rowmajor no √2 `0.850`; rowmajor 2×√2 `0.586`; rowmajor lower-triangle `1.115`. Thus row ordering and √2 scaling are decisively identified; a colmajor/transpose-order or missing/extra √2 reading is excluded.
- **Conjugation note:** flipping the imaginary-part sign of the realified upper-right block maps `C` to `C̄=C^T`, which for Hermitian `C` is PSD-equivalent and has the same spectrum; it is not a harmful error. The stored rows match the prior w06 convention (`-Im` in upper-right) and the direct full-space construction. No transpose/conjugation/√2 error exists in R0..R9.

## Export consistency and corrected sign receipts

- All VQ rows `Arow[19496:33048]`: support equal to `R` for all 10 blocks, `max_abs(A - (-R)) = 0.0`, `max_abs(A - (+R)) = 1400.82`; `A[19496]` has 10 nnz equal to `-R0[0]`. Old rows 0..19495 equal prior export `A.npz[:19496]` exactly (0.0 diff, 268,671 nnz) and are consistent with `A=-R`: decoded old slack `b_psd - A_old x` at SCS x has min eig `-5.306e-5` across 22 old blocks (small SCS numerical negativity), whereas `+R` would give `b - svec(B)` and fail PSD by construction.
- `b_psd`: VQ tail all zero; only nonzero index `3444` = `1.0`. `b_ineq`: only index `1` = `1.0`. `q`: only index `0` = `-1.0`.
- Colmajor: `VQ_svec_col_row_perm.npy` is a blockwise column-major upper-triangle permutation (outer j, inner i≤j) of row-major rows, global permutation of `0..33047`; `VQ_full_Apsd_colmajor == VQ_full_Apsd_rowmajor[perm]` with diff nnz 0 and max abs diff 0.0 (sign is the same corrected `A=-R`, only row order differs).
- Reduced: `VQ_red4208_Apsd_rowmajor == Apsd_rowmajor @ T`, `VQ_red4208_Apsd_colmajor == Apsd_colmajor @ T`, `VQ_red4208_Aineq44 == Aineq @ T`, `qred == T^T q` — all diff 0.0; `T` shape (4957,4208), nnz 18,745; `Aeq793 @ T` nnz 0 (max abs 0); `Aeq749` equals `Aeq793[eq749_row_indices]`, 749 unique rows; `Aeq749` nnz 12,864 matches manifest (Aeq793 nnz 16,548); `Aineq` nnz 251; all manifest nnz counts match (`Apsd_row/col 3,463,538`, reduced 6,811,320 each, `Apsd_old 268,671`, `Apsd_vq 3,194,867`).
- Corrected sign-receipt raw-array hashes are in `outputs/vq_block_audit.json` (`checks.exported_model.sign_receipts`) and `outputs/corrected_sign_receipt.json`. Primary receipts: `max_abs(A_vq - (-R)) = 0.0`, `max_abs(A_vq - (+R)) = 1400.82`, `A[19496] == -R0[0]` with max diff 0.0, `current_VQ_tail_equals_minus_R = true`, plus per-block float64 `+R` raw-array sha256 receipts and current/negated sparse-tail data hashes. File hashes: `VQ_full_Apsd_rowmajor.npz = 51caee1a…`, `VQ_full_Apsd_colmajor.npz = cd68fa43…`, `VQ_red4208_Apsd_rowmajor.npz = 3d1a3a2d…`, `VQ_red4208_Apsd_colmajor.npz = 5fcc30dc…`.
- Fix specified (already applied in corrected export): negate VQ tail rows `19496:33048` in `VQ_full_Apsd_rowmajor.npz` and `VQ_red4208_Apsd_rowmajor.npz`; for colmajor negate the colmajor VQ rows (equivalently `Acol_corr = Arow_corr[perm]`); `b_psd` VQ rows stay 0. This yields slack `s=R x=svec(K_V(x))≽0`.

## Acceptance semantics

- **Accepted structurally (not a certificate):** `vq_blocks.npz` / `VQ_blocks_rowmajor.npz` as `+R` blocks with row-major √2-realified svec (`R x = svec(K_V block(x))`); and the *corrected* export files at hashes `51caee1a…`, `cd68fa43…`, `3d1a3a2d…`, `5fcc30dc…` (VQ tail `A=-R`, b=0).
- **Rejected / superseded:** the initial export at hashes `d31132…` (rowmajor), `e856cd…` (colmajor), `df0cd5…` (reduced rowmajor), `ff7e12…` (reduced colmajor), because its VQ tail was `+R` and imposed the opposite cone inequality. Any solver output/manifest tied to those old hashes must not be accepted as a VQ-strengthened solve; re-run against the corrected hashes.
- **Not certified here:** no exact rational Farkas/PSD certificate and no m=11 infeasibility/feasibility proof is claimed by this audit; SCS numbers (`scs_probe_x`, `scs_vq_x`) are diagnostics only.

## Files / reproduction

- `scripts/audit_vq.py` — full independent audit (hashes, structures, decoding, full-space K_V build, alternatives, export/reduced/permutation/equality checks); runtime ~65 s.
- `scripts/make_sign_receipt.py` — extracts focused corrected-sign receipt.
- `outputs/vq_block_audit.json` — complete machine-readable audit (all per-block values, errors, receipts).
- `outputs/corrected_sign_receipt.json` — focused sign/hash/order receipt.
- `outputs/logs/audit_vq.stdout` and `outputs/logs/audit_vq.log` — captured logs.

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_vq.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_sign_receipt.py
```

## Notes / limits

- The superseded buggy files were overwritten by Pod 1 at 11:23; their hashes/bytes above are from the initial published manifest snapshot and the sign defect is documented from the initial export logic and independent confirmation. The corrected on-disk export was fully re-audited here.
- `t_rel` (the off-diagonal moment matrix used in `HA`) is not itself Hermitian at arbitrary x (at SCS x max non-Hermiticity 0.00506); this is expected because `HA` is an off-diagonal block of `K_V`, and `K_V` is assembled with `HA^H` in the lower-left; full `K_V` Hermiticity error is 0.0 and its eigenvalue multiset matches the 10 reduced blocks. `e_rel` is Hermitian to 0.0.
- This is an independent numerical/structural audit, not an exact rational certificate; no m=11 feasibility or α* claim is made. All writes confined to `runs/round2/pod2_vq_model_cert/agents/qd-p2-w04/`.
