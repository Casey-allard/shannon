# qd-p4-w05 — Round 2 baseline rebuild and V_Q difference ledger (task-44)

**Status: complete — independent rebuild and difference audit PASS (96/96 checks).**
No SDP solve or certificate is claimed. The strengthened V_Q model differs from the
independently rebuilt non-V_Q baseline **only** by appending the 10 valid V_Q PSD
blocks (13,552 svec rows). A sign-convention erratum in the Round-1 V_Q SCS probe
was found and the Round-2 export was verified to have corrected it.

## Inputs read (read-only)

- `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` and `model/` (corrected-sign
  re-export; `VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`).
- Round-1 Pod1 artifacts: `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/`
  (`Aord_clean.npz`, `Ared.npz`, `reduction_map.npz`, `A_aug_rows.npz`, `vq_blocks.npz`,
  `vq_blocks_meta.json`, `q.npy`) and `agents/qd-p1-w04/outputs/` (`clean_A*.npz`,
  `E_aug_core_778.npz`, `E_aug_full_793.npz`, `sumrule_rows_*.npz`,
  `pivot_parameterization_full_4208.npz`, `reduced_system_full_4208.npz`).
- Prior-campaign raw m=11 export (read-only):
  `2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`.
- `SYNC_01.md` §6.

## Deliverables

- `verify_vq_difference.py` — self-contained runnable verifier (96 checks; ~14 s).
- `verification_report.json` — full machine-readable audit (inputs, ranks, checks).
- `difference_ledger.json` — field-by-field baseline vs strengthened ledger.
- `captured_output.txt` — stdout from the exact pinned run (`-B -W error`, exit 0).

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w05
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error verify_vq_difference.py
```

## 1. Cleaned degree-4 model audit (independent rebuild from raw w06 export)

Raw `A.npz`: shape **19,593 × 4,957**, stored nnz **749,500**, explicit zeros
**479,623**, true nnz **269,877**. Row blocks: 22 PSD blocks = 19,496 svec rows;
53 equality rows; 44 inequality rows. Independent row reorder to
`[eq53; ineq44; PSD19496]` + `eliminate_zeros()` exactly reproduces
`qd-pod1/Aord_clean.npz` and `qd-p1-w04/clean_A.npz` (row-order permutation).

| block | rows | stored nnz | explicit zeros | true nnz |
|---|---:|---:|---:|---:|
| PSD (22 blocks) | 19,496 | 268,671 | 0 | **268,671** |
| equalities (old) | 53 | 262,721 | 261,766 | **955** |
| inequalities | 44 | 218,108 | 217,857 | **251** |
| total | 19,593 | 749,500 | 479,623 | **269,877** |

PSD block dims (22): `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`;
each block satisfies `rows = d(d+1)/2`; sum = 19,496. RHS: `b_psd` has one nonzero
(row 3444 = 1), `b_ineq` one nonzero (row 1 = 1), `b_eq = 0`, `q` = `-e_p` (one
nonzero at index 0 = -1).

## 2. "552-zero-elimination" consistency (important terminology check)

- `Aord_clean` has **0 actual all-zero columns**. The 552 variables are **not**
  zero columns of the as-built matrix `A`; they are **forced to zero by 552 valid
  unit equality rows** `e_c^T x = 0` that were missing from the raw lift and are
  present in `E_aug_full_793` / `Aeq793` / `Aeq749`.
- Breakdown of the 552 forced-zero variables: **X = 3, E = 177, T = 372**
  (old = 0), matching `reduction_map.npz` `zero_cols` exactly (columns
  392,393,396; 177 E columns; 372 T columns).
- `E_aug_full_793` contains 555 unit rows total: the 552 new zero-variable rows
  plus 3 old closed-orbit rows at columns `[11, 12, 15]` (`b0=b1=b4=0`). All 552
  claimed zero variables are present as unit rows; no mismatches.
- Exact ranks over Q (sparse `Fraction` RREF, cross-checked modulo 1,000,000,007):

| system | rows | exact rank_Q | nullity / free vars |
|---|---:|---:|---:|
| old 53 equalities | 53 | **27** | 4,930 |
| old 53 + 552 unit zero rows | 605 | **579** | **4,378** |
| `E_aug_core_778` (+173 core sum-rule candidates) | 778 | **746** | **4,211** |
| `E_aug_full_793` (+15 cross sum-rule candidates) | 793 | **749** | **4,208** |
| `A_aug_rows.npz` (Round-1 746-row basis) | 746 | **746** | — |
| `VQ_full_Aeq749.npz` (Round-2 749-row basis) | 749 | **749** | — |

- Row-space checks: `old53 ⊂ Aeq793` (stacked rank 749); `A_aug746 ⊂ Aeq793`
  (stacked rank 749); going from the 746-basis to the 749-basis adds **3**
  independent cross sum-rule rows.
- `Aeq749` is exactly `Aeq793[VQ_eq749_row_indices]` (749 selected rows),
  nnz 12,864; `Aeq793` nnz 16,548 and equals `w04 E_aug_full_793` exactly.

## 3. 44 inequality rows and rank claims

- `Aineq44` = cleaned `Aord_clean[53:97]`; shape 44 × 4,957; **nnz 251**; rank over
  Q **21**; augmented `[Aineq | -b_ineq]` rank **22**; unique nonzero of `b_ineq`
  at index 1 = 1.
- Only **one exact duplicate pair**: rows **(3,4)** (identical coefficients and
  rhs). The coefficient-rank deficiency `44−21 = 23` is therefore **not** "23
  removable rows"; the retracted w04/SYNC_01 wording is the consistent one:
  19 essential rows / 25 implied modulo equalities, only pair (3,4) removable as
  an exact duplicate.
- After equality elimination (`Aineq44 @ T_4208`), rows **7, 11, 23** become
  identically zero (`b0,b1,b4 ≥ 0` forced by closed orbits) and the reduced
  matrix has **202 nnz**, matching w04's `reduced_system_full_4208` exactly.
- All 44 rows are retained; none silently dropped.

## 4. Baseline B749 vs strengthened S749: the difference ledger

The independently rebuilt baseline is the non-V_Q cleaned degree-4 K-lift in
the Round-2 interface's **749-equality** basis, full 4,957 variables.

| component | baseline B749 (non-V_Q) | strengthened S749 (+V_Q) | difference |
|---|---:|---:|---:|
| variables | 4,957 | 4,957 | **0** |
| equality rows `Aeq749` | 749 (12,864 nnz) | 749 (12,864 nnz) | 0, identical |
| inequality rows `Aineq44` | 44 (251 nnz) | 44 (251 nnz) | 0, identical |
| PSD blocks | 22 | **32** | **+10** |
| PSD svec rows | 19,496 | **33,048** | **+13,552** |
| PSD coefficient nnz | 268,671 | **3,463,538** | **+3,194,867** |
| total constraint rows | 20,289 | **33,841** | **+13,552** |
| total constraint nnz | 281,786 | **3,476,653** | **+3,194,867** |
| `b_psd` | 1 nz (row 3444=1) | same + 13,552 trailing zeros | rhs unchanged on old rows |
| `b_ineq` | 1 nz (row 1=1) | identical | 0 |
| `q` | `-e_0` | identical | 0 |
| cone `z, l` | 749, 44 | 749, 44 | 0 |
| cone `s` dims | 22 prior dims | 22 prior + 10 V_Q dims `[84,40,24,12,48,24,48,24,96,48]` | **+10 PSD blocks** |

All shared pieces were compared sparse-exactly:
`Aeq749`, `Aineq44`, `Apsd[0:19496]`, `b_psd[0:19496]`, `b_ineq`, `q` have
**0 differing entries**. The added `Apsd[19496:33048]` equals the stacked 10
V_Q blocks (13,552 × 4,957, nnz 3,194,867) exactly. Column count stays 4,957;
no variable, equality, inequality, objective or prior-PSD change.

Per-block V_Q rows and dims (all `rows = d(d+1)/2`, finite, float32 raw blocks):
`A1_triv` 84/3570, `A1_std` 40/820, `A2_triv` 24/300, `A2_std` 12/78,
`B1_triv` 48/1176, `B1_std` 24/300, `B2_triv` 48/1176, `B2_std` 24/300,
`E_triv` 96/4656, `E_std` 48/1176. Total **13,552**.

### 4.1 Sign-convention erratum (relevant, corrected in Round-2 model)

- Round-1 `qd-pod1/outputs/vq_blocks.npz` stores the raw svec maps
  `R x = svec(K_V(x))` (helper returns `+R`), while the prior/exported PSD
  convention in conic form `A x + s = b, s ∈ K` is **`A = -R`** (slack
  `b - A x = +svec(B(x)) ∈ PSD`).
- Round-1 `scs_vq_probe.py` stacked `V[f"R{k}"]` **directly** with prior `Apsd`
  rows, i.e. used `+R` where the convention required `-R`; under `s = b - A x`
  this imposed `svec(K_V(x)) ⪯ 0` (i.e. `K_V(x) ⪯ 0`) instead of `K_V(x) ⪰ 0`.
  Consequently the Round-1 SCS diagnostic `p ≈ 0.00016974` was **not** a valid
  V_Q-strengthened-model solve and must not be cited as one (it was already
  diagnostic only).
- The Round-2 export corrects this: `Apsd_vq = -vstack(vrows)` (comment in
  `export_vq_model.py` records the erratum). Our check confirms
  `VQ_full_Apsd_rowmajor[19496:] == -vstack(R0..R9)` exactly (**0 differing
  nnz**) and is **not** equal to `+vstack(R0..R9)` (all 3,194,867 nnz differ).
- The 10 raw `VQ_blocks_rowmajor.npz` arrays are **byte-array identical** to
  Round-1 `vq_blocks.npz`; only the assembly sign changed in Round 2.
- Pod1 re-exported the corrected model at 11:23 UTC; `VQ_MODEL_SHA256.json` is
  sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`.
  All 21 files in the model manifest match their current on-disk sha256 and byte
  sizes. (The interface prose hash table may still show the pre-erratum hashes
  until Pod1 updates it; the manifest/model files are current and consistent.)

## 5. Reduced 4,208-variable model consistency

- `VQ_T_4208_float.npz`: sparse `T` shape **(4,957 × 4,208)**, nnz **18,745**;
  exactly equals the Round-1 w04 rational nullspace `N` (denominators
  `{1,2,4,8}`, float64 division exact in binary). Common-denominator-8 integer
  `Nint` satisfies `E793 @ Nint == 0` with **0 residual nnz** over int64 (also
  `Aeq749 @ Nint == 0`); `pivot_cols` 749 + `free_cols` 4,208 partition all 4,957
  columns.
- `VQ_red4208_Apsd_rowmajor.npz` (33,048 × 4,208, nnz 6,811,320) equals
  `VQ_full_Apsd_rowmajor @ T` with **max abs diff 0.0**;
  `VQ_red4208_Aineq44` (nnz 202) equals `Aineq44 @ T` (0.0);
  `qred` equals `T^T q` (0.0); `bpsd`/`bineq` unchanged.
- Row-major → column-major permutation `VQ_svec_col_row_perm.npy` is a valid
  permutation of 33,048 rows; `colmajor[k] = rowmajor[perm[k]]` verified
  sparse-exactly for both full and reduced PSD matrices.
- Cross-check against w04 `reduced_system_full_4208.npz`: first 19,496 rows of
  `VQ_red4208_Apsd` exactly equal w04 `A_psd` (19,496 × 4,208, nnz 867,404);
  `VQ_red4208_Aineq44` equals w04 `A_ineq`; `qred` equals w04 `q`; `bpsd` prefix
  equals w04 `b_psd`.

## 6. Round-1 746-basis SCS probe reconciliation

- Round-1 lead `A_aug_rows.npz` is a 746-row independent basis of
  `E_aug_core_778` (exact rank 746: 27 old + 552 zero + 167 sum-rule rows; **no**
  cross rules). Round-2 `Aeq749` is rank 749 and includes **+3 independent cross
  sum-rule rows** (from the 15 cross candidates), giving 4,208 free variables.
- `A_aug_rows` row space ⊆ `Aeq793` row space (stacked exact rank 749). Both
  bases include all 552 zero-variable unit rows.
- The 10 raw V_Q blocks are identical between Round-1 probe and Round-2 export.
  Thus relative to the Round-1 probe there are two changes: (i) equality basis
  746 → 749 (+3 cross sum rules), and (ii) V_Q assembly sign corrected (+R → −R).
  Relative to the Round-2 interface's baseline B749, the **only** difference is
  the appended 10 V_Q PSD blocks.

## 7. Verdict

**PASS — the V_Q addition is the only difference.** The strengthened model is
exactly baseline B749 + 10 V_Q Gram localizer PSD blocks (13,552 svec rows,
3,194,867 nnz, appended 13,552 zero PSD rhs entries), with sign `-R` matching
the conic convention. All cleaned-model counts (269,877 nnz, 552 forced-zero
variables, 44 inequality rows, rank claims 27/579/746/749, 21/22) are consistent
and independently reproduced. No room for hidden modifications was found
(96/96 checks).

## Honest limitations

- The V_Q block **numerical coefficients** are taken from Pod1's Round-1
  `vq_blocks.npz` (raw R blocks) / Round-2 `VQ_blocks_rowmajor.npz`; this audit
  verifies their byte-array equality, shapes, dimension formulas, finiteness and
  exact stack/sign placement, not a from-scratch re-derivation of the underlying
  orbit formulas for `K_V`.
- PSD/PSD coefficients are float64/float32 images of exact algebraic numbers
  (the interface documents the exact-rational isotypic basis as a separate
  later export); equality checks here are exact on the stored float arrays and
  exact over Q for the integer equality/inequality rows and the rational
  nullspace.
- No SDP solve, dual certificate, or alpha* bound is claimed by this seat.
- The interface prose hash table may lag the corrected-sign re-export; the
  model files + `VQ_MODEL_SHA256.json` were current and all 21 hashes matched at
  audit time.
