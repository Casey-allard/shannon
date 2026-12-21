# qd-p4-w17 — Round 2 (task-44): COLUMN-major vs ROW-major `svec` convention audit

**Agent:** `qd-p4-w17` · **Pod:** `pod4_vq_certification` · **Round:** 2 (task-44)
**Assignment:** exact `svec` convention audit with explicit small PSD fixtures; verify
Pod-1 VQ exports and assembly agree; produce mapping/roundtrip ledger + discrepancy warning.
**Verdict (snapshot 2026-12-21T16:23:35Z corrected re-export):** **PASS on svec ordering (one conversion warning) + VQ SIGN ERRATUM recorded
and verified fixed.** Pod-1 Round-2 exports are internally consistent in row ordering;
the Row-major VQ export MUST be permuted (or the `*_colmajor.npz` file used) before feeding
CLARABEL. Separately, the initial export (16:11:21Z) stored VQ rows with the wrong sign
(`+R`, enforcing `K_V <= 0`); the corrected re-export (16:23:35Z) uses `-R` and is verified
here. No unresolved convention or sign defect remains in the corrected export after
applying `VQ_svec_col_row_perm.npy`.

## 1. Conventions (interface §4, sha256 `6b2f83ff…470ef`, 11,004 bytes)

| name | upper-triangle order | off-diagonal | solver |
|---|---|---|---|
| **row-major** | `i` outer, `j >= i` | `* sqrt(2)` | SCS 3.4 PSD cone |
| **column-major** | `j` outer, `i <= j` | `* sqrt(2)` | CLARABEL `PSDTriangleConeT` (also Pod-1 w10) |

`VQ_MODEL_INTERFACE.md` is present and its §4 statements agree with the runtime audit.
Row-major and column-major coincide for `dim <= 2`; they differ for `dim >= 3`.

## 2. Exact fixture ledger (`Q(sqrt(2))` pairs of `Fraction`s; no floats)

Six symmetric fixtures; all exact `smat(svec(M)) = M` round-trips pass in the matching
convention, and `svec_col = svec_row[perm]` holds exactly for every fixture (including a
non-PSD control and a 4×4 Gram PSD).

| fixture | dim | PSD certificate | row-major svec | column-major svec |
|---|---:|---|---|---|
| `F1 [[4]]` | 1 | leading minor 4>0 | `[4]` | `[4]` |
| `F2 [[2,1],[1,2]]` | 2 | leading minors 2,3 | `[2, √2, 2]` | `[2, √2, 2]` (identical at d=2) |
| `F3 [[4,1,2],[1,5,3],[2,3,6]]` | 3 | leading minors 4,19,70 | `[4, √2, 2√2, 5, 3√2, 6]` | `[4, √2, 5, 2√2, 3√2, 6]` |
| `F4 vvᵀ, v=(1,2,-1)` | 3 | exact rank-1 Gram | `[1, 2√2, -√2, 4, -2√2, 1]` | `[1, 2√2, 4, -√2, -2√2, 1]` |
| `F5 BᵀB` (integer B) | 4 | exact `BᵀB` equality | 10 entries, see ledger | permuted, see ledger |
| `N1 [[1,2],[2,1]]` | 2 | non-PSD: `x=(1,-1)`, `xᵀMx=-2` | `[1, 2√2, 1]` | same at d=2 |

**Wrong-order witness (discrepancy):** for `d=3`, row-major slot 2 (entry `(0,2)*√2`) and
slot 3 (diagonal `(1,1)`) are misread by the opposite-order inverse. Feeding `F3`'s
row-major vector into the column-major inverse gives a *different* matrix
`[[4,1,5√2/2],[1,2√2,3],[5√2/2,3,6]]`; feeding `F4`'s row-major vector into the
column-major inverse gives `[[1,2,2√2],[2,-√2,-2],[2√2,-2,1]]`, which is **not PSD**
(exact leading 2×2 minor `-4-√2 < 0`). A 2×2-only test suite cannot detect this.

## 3. Pod-1 Round-2 export audit (`model/`, all 21 manifest hashes match)

* 32 PSD blocks, `dims = [42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48, 84,40,24,12,48,24,48,24,96,48]`
  (first 22 prior = 12 `old:*` + 10 `clique_K:*`, last 10 `VQ:*`), total svec rows **33,048** (`19,496 + 13,552`).
* `VQ_full_Apsd_rowmajor.npz`: 33,048×4,957, nnz 3,463,538.
  `VQ_full_Apsd_colmajor.npz`: same shape/nnz.
* `VQ_red4208_Apsd_rowmajor.npz` / `_colmajor.npz`: 33,048×4,208, nnz 6,811,320.
* `VQ_svec_col_row_perm.npy` equals my independent blockwise `perm[col_pos] = row_pos`
  for all 32 dims (`perm_equals_independent_row_to_col = True`, bijection True).
  **32,868 of 33,048 rows move** (180 fixed), so the mismatch is massive if ignored.
* `colmajor == rowmajor[perm, :]` **exactly** (bitwise sparse difference `.nnz == 0`) for
  both the full and the reduced-4208 matrices. `colmajor != rowmajor` as stored.
* Last 13,552 rows of the full row-major array equal `VQ_blocks_rowmajor.npz` stacked
  exactly (so the VQ block export is row-major as its metadata states).
* The Pod-1 Round-2 exporter itself exports both arrays and the explicit permutation
  (`export_vq_model.py`), so the interface is internally consistent.

### 3.1 VQ sign erratum (separate from row/column ordering) — CRITICAL CAVEAT

**Initial published export (`exported_utc = 2026-12-21T16:11:21Z`):** VQ rows were stored
as `+R` where `R x = svec(K_V(x))`, whereas the conic-form convention requires `A = -R`
for PSD rows (interface §4; prior w06 export already stores old rows as `-R`). With
`A x + s = b` and zero constant on the VQ rows, the slack becomes
`s = b - A x = -R x = -svec(K_V(x))`, so the initial model enforced **`K_V(x) <= 0`**
(the opposite of the intended `K_V(x) >= 0`). This defect is **independent of svec row
ordering** and affected both row-major and column-major, both full and reduced-4208 arrays.
It was detected by Pod-4 `w12/w08/lead`; `qd-pod1` was notified and fixed the exporter
(`Apsd_vq = -sp.vstack(vrows)`).

**Verification of corrected re-export (`exported_utc = 2026-12-21T16:23:35Z`):**
our audit re-ran on the corrected files. The last 13,552 rows of
`VQ_full_Apsd_rowmajor.npz` equal **minus** `VQ_blocks_rowmajor.npz` stacked exactly
(`tail + stacked` has nnz 0; `tail - stacked` is nonzero), i.e. the VQ rows are now `-R`.
The row/column permutation identity `A_col == A_row[perm]` is still exact for full and
reduced matrices (independently re-derived perm), all 21 manifest SHA-256 hashes match
the new manifest, and `VQ_svec_col_row_perm.npy` sha256 is unchanged
`e7d0261e…24cdd`. The raw `VQ_blocks_rowmajor.npz` remains the un-negated `R` coefficient
matrix (metadata: `A_row = -R`); it is not by itself an `Ax+s=b` row block.

**Action for users:** discard the `16:11:21Z` export and re-take the corrected `16:23:35Z`
files. The permutation/ordering findings in this report were valid for both versions;
the sign error was a separate, orthogonal defect and is now resolved in the corrected
export.

### 3.2 Verified audit snapshot (corrected re-export, all sha256 recomputed on disk)

`VQ_MODEL_INTERFACE.md` was updated with the erratum (now 12,201 bytes, sha256
`6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`). Our ledger
re-run on the corrected files records the following exact snapshot hashes (matching the
lead's `51caee1a…` / `cd68fa43…` / `3d1a3a2d…` / `5fcc30dc…` / `ab7f1a54…` values):

| file | corrected sha256 |
|---|---|
| `VQ_MODEL_SHA256.json` | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` |
| `VQ_full_Apsd_rowmajor.npz` | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |
| `VQ_svec_col_row_perm.npy` | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` (unchanged) |
| `VQ_blocks_rowmajor.npz` (raw +R coefficient) | `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` (unchanged) |

Superseded invalid initial hashes (16:11:21Z, VQ rows `+R`): full rowmajor
`d31132f7…0e3c91`, full colmajor `e856cdd3…d9503`, red4208 rowmajor `df0cd59a…26dd02`,
red4208 colmajor `ff7e1246…c69bb`. The updated interface §erratum also records that
Round-1 `scs_vq_probe.py` stacked `+R` and solved the invalid `K_V ⪯ 0` model; its
`p≈1.70e-4` result is withdrawn. The ledger carries the full hash history in
`hash_history`.

## 4. Round-1 source audit (origin of the warning)

* `runs/round1/pod1_quantum_upper/agents/qd-p1-w10/scripts/build_pod1_manifest.py::svec_index`
  was AST-extracted and executed: it matches **column-major** for `d=1,2,3,6,84`
  (CLARABEL path).
* `runs/round1/pod1_quantum_upper/agents/qd-p1-w17/scripts/w17lib.py::{svec_to_mat,mat_to_svec}`
  was AST-extracted and executed: it matches **row-major** with `sqrt(2)` scaling; feeding
  a column-major vector into `w17lib.svec_to_mat` does **not** return the original matrix.
* `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks_meta.json` declares
  `order = "rows = row-major sqrt2 realified svec; A_row = -R for SCS/Clarabel-form Ax+s=b"`.
  The row-major row order and `sqrt(2)` scaling match w17lib, but the label's mention of
  "Clarabel-form" is misleading: CLARABEL PSDTriangleConeT expects column-major.

### Discrepancy warnings

1. **W1 (important):** do not feed `VQ_blocks_rowmajor.npz`, `VQ_full_Apsd_rowmajor.npz`
   or `VQ_red4208_Apsd_rowmajor.npz` directly to CLARABEL. Use the `*_colmajor.npz`
   files or apply `VQ_svec_col_row_perm.npy`: `A_col = A_row[perm, :]`. (For SCS 3.4 the
   row-major files are the right ones.)
2. **W2:** `dim <= 2` rows coincide between conventions; validate with `d >= 3` fixtures.
3. **W3:** never mix primal/dual vectors across solver conventions without the same
   permutation; the two arrays are the same model in two row orders (verified exactly).
4. **W4:** interface was present at audit time (sha256 above); its §4 convention
   statements agree with runtime verification. Snapshot hashes are recorded in the ledger.
5. **W5 (scope):** for complex Hermitian blocks, `svec` is taken on the realified
   `2·nc × 2·nc` real symmetric matrix (`[[Re,-Im],[Im,Re]]`, `nreal=2·nc`). This audit
   verifies the outer row/col order and `sqrt(2)` scaling for all 32 blocks; it does not
   re-derive the internal realification interleaving from the complex `K_V` operator.
   Arrays are float32/float64 images (interface §6 exactness caveat applies); the
   permutation identity is exact bitwise on the stored arrays.

## 5. Files

* [`scripts/svec_convention_audit.py`](scripts/svec_convention_audit.py) — deterministic exact
  audit runner (9.4 s including the sign check; `python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`).
  The ledger records both the ordering audit and the VQ sign erratum (`W6_VQ_SIGN_ERRATUM`,
  `vq_rows_sign_is_minus_R_in_current_export = True`, `exported_utc`).
* [`outputs/svec_audit_ledger.json`](outputs/svec_audit_ledger.json) — full machine-readable
  ledger: exact fixtures, mapping rule, dimension permutation table, source audit, export
  audit, interface snapshot, warnings, verdict.
* [`outputs/svec_audit_summary.md`](outputs/svec_audit_summary.md),
  [`outputs/svec_audit_stdout.txt`](outputs/svec_audit_stdout.txt),
  [`outputs/svec_audit_stderr.txt`](outputs/svec_audit_stderr.txt) (empty).
* [`submission.json`](submission.json).

## 6. Bottom line for Pod-1/Pod-4 users

* The Round-2 export is **consistent**: applying the exported `perm` reproduces the
  column-major file from the row-major file exactly for both full and reduced matrices,
  and the permutation is independently re-derived from the block dims.
* The only discrepancy is the historical Round-1 row-major vs CLARABEL column-major issue:
  resolved in Round 2 by shipping both arrays plus `VQ_svec_col_row_perm.npy`
  (sha256 `e7d0261e…24cdd`, confirmed by the 21/21 manifest hash check).
* **Use `*_colmajor.npz` for CLARABEL, `*_rowmajor.npz` for SCS.** No row-order error
  remains if this rule is followed; otherwise the PSD constraint is silently altered
  (32,868/33,048 rows move; F4-style PSD fixtures can become non-PSD).
* **Use only the corrected `16:23:35Z` re-export** (VQ rows `-R`), not the initial
  `16:11:21Z` export (VQ rows `+R`, which enforces `K_V <= 0`). The sign defect is
  independent of row ordering and is verified fixed in the current files.
