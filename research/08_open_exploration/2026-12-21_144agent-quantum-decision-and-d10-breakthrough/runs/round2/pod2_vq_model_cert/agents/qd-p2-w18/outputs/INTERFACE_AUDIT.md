# INTERFACE_AUDIT — canonical audit of Pod1 V_Q-strengthened SDP model

**Auditor:** `qd-p2-w18` (Pod 2, Round 2, `task-42`, tree `tree-a7e8c2de89848c9d`)  
**Audited object:** `runs/round2/pod1_quantum_upper_vq/model/` + `VQ_MODEL_INTERFACE.md`  
**Audit snapshot (UTC):** `2026-12-21T16:45:04Z` (snapshot stable; elapsed `7.68` s)  
**Verdict:** **ALL_CRITICAL_CHECKS_PASS = true** on the corrected export (see §1 erratum). All 21 declared model artifacts match their SHA-256/byte declarations in both `VQ_MODEL_SHA256.json` and the updated interface markdown; shapes, nnz counts, block offsets, svec col/row permutation, signs, T exactness, ranks, and full↔reduced identities were independently verified. No unresolved hash/shape/sign defect found. Documentation/staleness caveats are listed in §9.

## 1. CRITICAL erratum: first export sign bug (resolved in current snapshot)

The first export (`exported_utc 2026-12-21T16:11:21Z`, observed ~11:11–11:19 ET) stacked the 10 VQ blocks as `+R` in `Apsd` while the declared conic convention is `A x + s = b`, `s ∈ K`, with `A = -R`, `R x = svec(B(x))`. With `+R` the VQ slack would be `b - A x = -R x = -svec(K_V(x))`, enforcing `K_V(x) ⪯ 0` (invalid). The current corrected export (`exported_utc 2026-12-21T16:23:35Z`) stores `-R` on all 13,552 VQ rows in all four VQ-containing Apsd files.

Superseded (invalid) vs current hashes:

| file | superseded sha256 (first export) | current sha256 (corrected) |
|---|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503` | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | `df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02` | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |

Direct sign verification on current files:

- `Apsd_rowmajor[19496:] == -vstack(R0..R9)` exactly: **True** (diff nnz 0, maxabs 0.0); equals `+R` is **False**.
- Round-1 `scs_probe` x: slack `b - A_stored x` reproduces reported 22 old block min-eigs, max abs diff `1.207e-18`.
- Round-1 `scs_vq_x` x: slack reproduces all reported 32 block min-eigs, max abs diff `1.271e-21`; VQ tail slack equals `+R x` with maxabs `8.470e-22` (so `slack = +svec(K_V(x))`).
- **Consequence:** the Round-1 `scs_vq_probe.py` stacked `+R` and solved the invalid `K_V ⪯ 0` model; its `p ≈ 1.6974e-4` diagnostic is **WITHDRAWN** and is NOT evidence for the valid strengthened model. Any run started before 11:24 ET 2026-12-21 on the old export must be discarded and re-run against the corrected hashes.

## 2. Canonical definitions (for Pod4 / Pod5)

- Graph `G = C7 ⊠²` on `Z7 × Z7` (49 vertices; `u ~ v` iff cyclic L∞ distance ≤ 1). `m = 11` messages; sites `(i,u)`; word space `W = span{1} ∪ {A_{j,x}}`, dim `1+49m = 540`.
- CLMW protocol: `H ⪰ 0`, `Tr H = 1`, `A_i^u ⪰ 0`, `Σ_u A_i^u = H` for every i, `A_i^u A_j^v = 0` for `i≠j`, `u~v`. `τ(X)=Tr(X)/d`, `τ(1)=1`, `p=τ(A_i^u)=1/(49d)`.
- Clique `Q0 = {(0,0),(0,1),(1,0),(1,1)}`; `B_i(Q0)=Σ_{u∈Q0} A_i^u`; `V_Q = Σ_i B_i(Q0)`; `R_Q = H - V_Q`.
- Valid V_Q Gram localizer (the new constraint):
  `K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]] ⪰ 0`, where `L_{XY}[w,w']=τ(w† X Y w')` is the Gram matrix of `{Xw}` vs `{Yw}`. `K_V(x)` is a `2×540 = 1080` Hermitian PSD block; it is valid for every protocol and is not implied by the ten `K_i(Q0)` blocks. **Do not impose `R_Q ⪰ 0` / `L_{R_Q} ⪰ 0`** (invalid for non-uniform H); only `Tr V_Q ≤ Tr H` is valid.
- Reduced 10-block decomposition: `K_V` commutes with `H0 = S_{m-1} × D4(Q0)`; in the same D4-adapted `H0`-isotypic basis as the `clique_K` blocks it block-diagonalizes into 10 doubled realified blocks `VQ:A1_triv, A1_std, A2_triv, A2_std, B1_triv, B1_std, B2_triv, B2_std, E_triv, E_std`.

### 2.1 Variables (4,957) and PSD blocks (32)

Variable order: `old 0..391` (392), `X 392..411` (20), `E 412..1874` (1463), `T 1875..4956` (3082); total 4957. `q_full = -e_0` (index 0 = p).

PSD blocks: 22 prior (`old:*` 12 + `clique_K:*` 10) followed by 10 `VQ:*`; total svec rows **33,048 = 19,496 old + 13,552 VQ**. Each block dimension below is the real symmetric realified dimension `nreal`; svec rows per block = `nreal(nreal+1)/2`. Full table of offsets:

| block idx | label | nreal | row_start | row_count | row_end_excl |
|---:|---|---:|---:|---:|---:|
| 0 | `old:A1_triv` | 42 | 0 | 903 | 903 |
| 1 | `old:A1_std` | 20 | 903 | 210 | 1113 |
| 2 | `old:A2_triv` | 12 | 1113 | 78 | 1191 |
| 3 | `old:A2_std` | 6 | 1191 | 21 | 1212 |
| 4 | `old:B1_triv` | 24 | 1212 | 300 | 1512 |
| 5 | `old:B1_std` | 12 | 1512 | 78 | 1590 |
| 6 | `old:B2_triv` | 24 | 1590 | 300 | 1890 |
| 7 | `old:B2_std` | 12 | 1890 | 78 | 1968 |
| 8 | `old:E_triv` | 48 | 1968 | 1176 | 3144 |
| 9 | `old:E_std` | 24 | 3144 | 300 | 3444 |
| 10 | `old:M2_triv` | 50 | 3444 | 1275 | 4719 |
| 11 | `old:M2_std` | 49 | 4719 | 1225 | 5944 |
| 12 | `clique_K:A1_triv` | 84 | 5944 | 3570 | 9514 |
| 13 | `clique_K:A1_std` | 40 | 9514 | 820 | 10334 |
| 14 | `clique_K:A2_triv` | 24 | 10334 | 300 | 10634 |
| 15 | `clique_K:A2_std` | 12 | 10634 | 78 | 10712 |
| 16 | `clique_K:B1_triv` | 48 | 10712 | 1176 | 11888 |
| 17 | `clique_K:B1_std` | 24 | 11888 | 300 | 12188 |
| 18 | `clique_K:B2_triv` | 48 | 12188 | 1176 | 13364 |
| 19 | `clique_K:B2_std` | 24 | 13364 | 300 | 13664 |
| 20 | `clique_K:E_triv` | 96 | 13664 | 4656 | 18320 |
| 21 | `clique_K:E_std` | 48 | 18320 | 1176 | 19496 |
| 22 | `VQ:A1_triv` | 84 | 19496 | 3570 | 23066 |
| 23 | `VQ:A1_std` | 40 | 23066 | 820 | 23886 |
| 24 | `VQ:A2_triv` | 24 | 23886 | 300 | 24186 |
| 25 | `VQ:A2_std` | 12 | 24186 | 78 | 24264 |
| 26 | `VQ:B1_triv` | 48 | 24264 | 1176 | 25440 |
| 27 | `VQ:B1_std` | 24 | 25440 | 300 | 25740 |
| 28 | `VQ:B2_triv` | 48 | 25740 | 1176 | 26916 |
| 29 | `VQ:B2_std` | 24 | 26916 | 300 | 27216 |
| 30 | `VQ:E_triv` | 96 | 27216 | 4656 | 31872 |
| 31 | `VQ:E_std` | 48 | 31872 | 1176 | 33048 |

### 2.2 VQ block metadata (`VQ_blocks_meta.json`) and undocumented `b`

`b` is the half-dimension of the doubled complex block: each VQ block is a `(2b)×(2b)` complex Hermitian block, realified to `nreal = 4b` real symmetric dimensions, with `rows = nreal(nreal+1)/2`. Verified for all 10 blocks (`all nreal=4b`: true).

| k | name | b | nreal=4b | rows | global row_start | global row_end_excl |
|---:|---|---:|---:|---:|---:|---:|
| 0 | `VQ:A1_triv` | 21 | 84 | 3570 | 19496 | 23066 |
| 1 | `VQ:A1_std` | 10 | 40 | 820 | 23066 | 23886 |
| 2 | `VQ:A2_triv` | 6 | 24 | 300 | 23886 | 24186 |
| 3 | `VQ:A2_std` | 3 | 12 | 78 | 24186 | 24264 |
| 4 | `VQ:B1_triv` | 12 | 48 | 1176 | 24264 | 25440 |
| 5 | `VQ:B1_std` | 6 | 24 | 300 | 25440 | 25740 |
| 6 | `VQ:B2_triv` | 12 | 48 | 1176 | 25740 | 26916 |
| 7 | `VQ:B2_std` | 6 | 24 | 300 | 26916 | 27216 |
| 8 | `VQ:E_triv` | 24 | 96 | 4656 | 27216 | 31872 |
| 9 | `VQ:E_std` | 12 | 48 | 1176 | 31872 | 33048 |

## 3. svec conventions (verified exactly)

- **Realification:** for a complex Hermitian block `K` of size `nc×nc` (`nc=2b`), form the real symmetric `2nc×2nc` matrix `[[Re K, -Im K],[Im K, Re K]]`. Here `nreal = 2nc = 4b`.
- **Row-major svec (`*_rowmajor.npz`, SCS 3.4 PSD cone):** upper triangle of the realified matrix in order `i` outer, `j≥i` inner; off-diagonal entries scaled by `√2`. Index for `i≤j` in a block of real dimension `d`: `r(i,j) = i*d - i*(i-1)/2 + (j-i)`.
- **Column-major svec (`*_colmajor.npz`, CLARABEL `PSDTriangleConeT`):** same upper triangle reordered `j` outer, `i≤j` inner; index `c(i,j) = j*(j+1)/2 + i`. This is a row-order permutation, not a different matrix storage format; all sparse files are stored CSR.
- **Permutation file `VQ_svec_col_row_perm.npy`:** `colmajor_row[k] = rowmajor_row[perm[k]]`, with `perm[c(i,j)] = r(i,j)` blockwise. Verified: `perm` is a permutation of `0..33047`, matches the explicit formula for all 33,048 rows (**True**), is blockwise, and `A_col == A_row[perm]` exactly (diff nnz 0).
- **Sign convention (conic form `A x + s = b`, `s ∈ K`):** PSD rows store `A = -R` where `R x = svec(B(x))` is the non-constant part and `b_psd` is the constant part. Thus slack `b - A x = b + R x = svec(B(x)) ⪰ 0`. Nonneg rows: `A_ineq x + s = b_ineq`, `s ≥ 0` (i.e. `A_ineq x ≤ b_ineq`). Verified on the corrected export: VQ slack = `+svec(K_V(x))`; old block slack at round-1 probes reproduces reported min-eigs to `~1e-18`.

## 4. File hashes (audited snapshot)

Interface md snapshot: `VQ_MODEL_INTERFACE.md`, 12201 bytes, sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef` (mtime 2026-12-21T16:29:28Z).  
Manifest: `VQ_MODEL_SHA256.json`, sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, exported_utc `2026-12-21T16:23:35Z`. The manifest does not hash itself nor the md file; both are recorded here.

| file | bytes | sha256 | JSON match | md match |
|---|---:|---|---|---|
| `VQ_T_4208_float.npz` | 32807 | `a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212` | True | True |
| `VQ_blocks_meta.json` | 1219 | `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1` | True | True |
| `VQ_blocks_rowmajor.npz` | 11486390 | `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` | True | True |
| `VQ_eq749_row_indices.npy` | 6120 | `797dd668ceffd8eec7cf4f4e16ada71e0cb1a4a4d610cf70b032fb833efb0bad` | True | True |
| `VQ_full_Aeq749.npz` | 23849 | `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e` | True | True |
| `VQ_full_Aeq793_all.npz` | 26406 | `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e` | True | True |
| `VQ_full_Aineq44.npz` | 1242 | `0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791` | True | True |
| `VQ_full_Apsd_colmajor.npz` | 11058030 | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` | True | True |
| `VQ_full_Apsd_rowmajor.npz` | 11227253 | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` | True | True |
| `VQ_full_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` | True | True |
| `VQ_full_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` | True | True |
| `VQ_full_q.npy` | 39784 | `a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5` | True | True |
| `VQ_psd_dims.npy` | 384 | `b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909` | True | True |
| `VQ_psd_labels.json` | 1051 | `03dde296b9b2ba64b785251f280018a22fd648eb5b19fd409609614c161bdcd1` | True | True |
| `VQ_red4208_Aineq44.npz` | 1246 | `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c` | True | True |
| `VQ_red4208_Apsd_colmajor.npz` | 16967298 | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` | True | True |
| `VQ_red4208_Apsd_rowmajor.npz` | 17016233 | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` | True | True |
| `VQ_red4208_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` | True | True |
| `VQ_red4208_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` | True | True |
| `VQ_red4208_q.npy` | 33792 | `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735` | True | True |
| `VQ_svec_col_row_perm.npy` | 264512 | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` | True | True |

Model files on disk: 22 (21 data files + self-unhashed manifest). All declared JSON and md hashes/bytes match.

## 5. Equalities, inequalities, right-hand sides

- `VQ_full_Aeq793_all.npz`: shape [793, 4957], dtype int64, nnz 16548, rank **749** (mod p=1000003 and p=998244353); 18 zero rows; row-nnz histogram shows 555 unit rows and higher-support sum-rule rows.
- `VQ_full_Aeq749.npz`: shape [749, 4957], int64, nnz 12864, rank **749**; equals `E793[VQ_eq749_row_indices]` exactly (selection length 749, unique, min 0, max 784, 44 excluded rows of 793).
- `VQ_full_Aineq44.npz`: shape [44, 4957], float64, nnz 251, rank **21** (both primes); nonzeros only in columns 0..20 (old degree-3 variables only). Row 1 is `49·p ≤ 1`: `[49.0]` at col `[0]`, `b_ineq[1]=1.0` → verified `True`.
- `VQ_full_bpsd.npy`: length 33,048, single nonzero at row **3444** = 1.0. Row 3444 is the top-left svec entry of block index 10 `old:M2_triv` (its row_start is 3444). All 13,552 VQ b entries are 0.
- `VQ_full_bineq.npy`: length 44, single nonzero at row 1 = 1.0. `VQ_full_q.npy`: length 4,957, `q[0] = -1.0` (max-p objective `p=x[0]`; conic solvers minimize `q^T x`).

## 6. Reduced parameterization T (4,208 variables)

- `VQ_T_4208_float.npz`: CSR shape [4957, 4208], float64, nnz 18745. Exactly equals round-1 w04 `pivot_parameterization_full_4208.npz` matrix `N_num/N_den` (same coordinates, max abs data diff 0.0); denominators unique [1, 2, 4, 8]; all entries are exact multiples of 1/8, `8T` integer range [-192, 384].
- `E793 @ (8T) = 0` exactly in int64: nnz **0** (same for E749); `E793 @ T` float64 maxabs 0.0.
- `T[free_cols, :] = I_4208` exactly (submatrix nnz 4208, diagonal all 1): rank(T)=4208, so columns of T span the nullspace of E793/E749 (4957 − rank 749 = 4208). `check=True`.

Reduced arrays (all verified to equal full arrays right-multiplied by T; exact zero differences):

| object | shape | dtype | nnz | identity |
|---|---:|---|---:|---|
| `ared_row` | [33048, 4208] | float64 | 6811320 | finite=True |
| `ared_col` | [33048, 4208] | float64 | 6811320 | finite=True |
| `Aineq_red` | [44, 4208] | float64 | 202 | finite=True |

- `VQ_red4208_Apsd_rowmajor == VQ_full_Apsd_rowmajor @ T` (diff nnz 0, maxabs 0); `VQ_red4208_Apsd_colmajor == VQ_full_Apsd_colmajor @ T` (diff 0) and equals `red_rowmajor[perm]` (diff 0).
- `VQ_red4208_Aineq44 == Aineq44 @ T` (diff 0); `VQ_red4208_q == T^T q_full` (maxabs 0.0), nonzeros {'idx': [0], 'vals': [-1.0]} (i.e. `q_red = -e_0` too).
- `VQ_red4208_bpsd.npy` and `VQ_red4208_bineq.npy` are byte-identical to their full counterparts (same SHA-256), as expected (`b` unaffected by `x=Nz`).

## 7. Provenance checks (all true)

- VQ_blocks_rowmajor_equals_round1_vq_blocks: **True**
- VQ_blocks_meta_equals_round1_meta: **True**
- Aeq793_equals_w04_E_aug_full_793: **True**
- w04_A_eq_aug_full_793_is_negative_of_E_aug: **True**
- Aineq44_equals_w04_clean_A_ineq: **True**
- q_full_equals_w04_q: **True**
- b_ineq_equals_w04_b_ineq: **True**
- w04_reduced_b_psd_equals_model_bpsd_first_old_rows: **True**
- w04_reduced_b_ineq_equals_model_bineq: **True**
- old22_reduced_rows_match_w04_reduced_system: **True**
- old22_equals_prior_w06_export_A_first19496_rows: **True**
- old22_bpsd_equals_prior_w06_b: **True**
- q_equals_prior_w06_q: **True**
- Note: round-1 w04 has `E_aug_full_793.npz` (matches model E793 exactly) and `A_eq_aug_full_793.npz` (its negation). Use `E_aug_full_793.npz` as the exact provenance reference; the `A_eq` vs `E_aug` naming is a sign trap.

## 8. Gate summary

- `all_hashes_match_json`: **True**
- `all_hashes_match_md`: **True**
- `hashes_ok`: **True**
- `shapes_ok`: **True**
- `counts_nnz_ok`: **True**
- `structural_svec_sign_metadata_ok`: **True**
- `reduced_equalities_ok`: **True**
- `eq_ineq_ranks_ok`: **True**
- `T_exactness_ok`: **True**
- `scs_probe_sign_validation_ok`: **True**
- `snapshot_stable_during_audit`: **True**
- `ALL_CRITICAL_CHECKS_PASS`: **True**

## 9. Ambiguities / undocumented conventions / caveats

### A1_RESOLVED_SIGN_ERRATUM (critical_but_resolved_in_current_export)
First export (16:11:21Z, hashes rowmajor d31132f7..., colmajor e856cdd3..., red colmajor ff7e1246..., red rowmajor df0cd59a...) stacked the 10 VQ blocks as +R in Apsd. With conic convention A x + s = b, s=b-Ax=-K_V(x) would have enforced K_V<=0 (invalid). Current export (16:23:35Z) stores -R on all 13,552 VQ rows; verified A_vq_tail == -R exactly (maxabs 0) and slack b-Ax == +R x == +svec(K_V(x)). Round-1 scs_vq_probe (p=1.697e-4) used +R and is WITHDRAWN; do not use it as evidence.
- Resolution: use current corrected hashes only; all VQ-containing files changed

### A2_STALE_MD_TEXT (documentation)
VQ_MODEL_INTERFACE.md header still says Generated: 2026-12-21T16:11:21Z and section 5 still narrates the withdrawn p=0.00016974 SCS run as 'strong numerical evidence'; the top ERRATUM and JSON exported_utc=2026-12-21T16:23:35Z + sign_convention are authoritative. Treat sec.5 as stale/withdrawn.
- Resolution: follow erratum + VQ_MODEL_SHA256.json
- md revisions observed: dd87685c6f9af63855b84d53d87566a10553b04d90278597e0649ea94ac1b63e (12062 B, ~11:26 ET); 6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef (12201 B, 11:29:28 ET, audited snapshot)

### A3_SELF_UNHASHED_FILES (informational)
VQ_MODEL_SHA256.json does not hash itself; neither it nor VQ_MODEL_INTERFACE.md is in the model hash table. Audit snapshot records both: md sha256=6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef, json sha256=ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a.

### A4_BLOCK_DIMENSION_CONVENTION (convention_documentation_gap)
VQ_blocks_meta.json field b is not defined in the md text: each VQ isotypic block is a 2b x 2b complex Hermitian block (doubled K_V block), realified to nreal=4b real symmetric dimensions, with rows=nreal(nreal+1)/2. Verified nreal=4b and rows=nreal(nreal+1)/2 for all 10 blocks.
- Resolution: use nreal/dims for svec sizes; b only as complex block half-dimension

### A5_SVEC_REALIFICATION_ORDER (convention_to_implement_exactly)
Row-major svec = upper triangle (i outer, j>=i) of the 2nc x 2nc real symmetric realification [[Re K, -Im K],[Im K, Re K]], off-diagonal scaled by sqrt(2); nreal=2*(2b)=4b. Column-major = same rows reordered outer j, inner i<=j. Verified perm formula exactly on all 33,048 rows and blockwise.

### A6_REDUCED_SIGNS_B_AND_Q (informational)
Reduced Apsd files equal full Apsd @ T (both row-major and col-major); Aineq_red=Aineq@T; qred=T^T qfull (q=-e_0 full; qred has single nonzero). bpsd/bineq are unchanged by reduction (identical file hashes to full). T is exact rational with denominators in {1,2,4,8}; 8T integer satisfies E793@(8T)=0 exactly; free-column submatrix T[free_cols,:]=I_4208.

### A7_PRECISION_PROVENANCE (informational)
VQ_blocks_rowmajor.npz is float32 (identical sha256 to round-1 vq_blocks.npz); VQ_full_Apsd_* and reduced are float64. Exact algebraic coefficients carry sqrt(2)/sqrt(10) factors; this model is a float64/float32 image, NOT an exact rational certificate. For exact rational certificates use the planned VQ_exact_rational_* / round1 w03 integer basis (not in this export).

Additional minor documentation gaps found by this audit:

- `VQ_MODEL_INTERFACE.md` header still says `Generated: 2026-12-21T16:11:21Z` while `VQ_MODEL_SHA256.json` has `exported_utc: 2026-12-21T16:23:35Z`; §5 still describes the withdrawn `p≈1.6974e-4` SCS run as evidence. The top ERRATUM and JSON are authoritative.
- The equality-row source decomposition claimed in the md (`53 old + 552 zero-variable + 188 sum rules = 793`) is not exported as row labels in the npz; the matrix, rank 749 and row selection are verified, but the 3-way source label breakdown is producer metadata only.
- `VQ_blocks_meta.json` field `b` and the `nreal=4b` realification relation are not explained in the md table; formula recorded in §2.2 above.
- `VQ_blocks_rowmajor.npz` (and `R0..R9`) are float32; `VQ_full_Apsd_*`/reduced are float64. This export is a float image, not an exact rational certificate; for exact Farkas manifests use the planned `VQ_exact_rational_*` / round-1 w03 integer basis (not part of this model directory).

## 10. Reproduce this audit

From this agent directory (`runs/round2/pod2_vq_model_cert/agents/qd-p2-w18/`):

```
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/audit_interface.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/render_audit_md.py
```

Machine-readable detail (every check, per-file audit, all block eigenvalues, row-nnz histograms, etc.): `outputs/INTERFACE_AUDIT.json`.
