# qd-p4-w04 — Full V_Q-strengthened SDP assembly audit (Round 2, task-44) — POST-FIX RE-CHECK

**Agent:** `qd-pod4/qd-p4-w04` · **Round:** 2 · **Task:** `task-44`
**Write scope:** only `runs/round2/pod4_vq_certification/agents/qd-p4-w04/`.
**Inputs read:** `SYNC_01.md` §6; `VQ_MODEL_INTERFACE.md` (updated erratum + §4);
Pod1 round-2 model (current corrected export); read-only Round-1/prior sources
(w06 K-lift export, w04 E793/T, qd-pod1 V_Q blocks). No Pod1 code was imported.

## VERDICT: **POST-FIX PASS — 148/148 checks, 0 mismatches**

The current Pod1 export is the **corrected-sign model re-exported 2026-12-21T16:23:35Z**
(manifest sha256 `ab7f1a54…7b8a`), with all 13,552 V_Q rows stored as **−Rstack**
(conic convention `A x + s = b, s∈PSD` requires `A = −R` for every PSD block).
Our independent rebuild with `[Apsd_old, −Rstack]` matches the current Pod1 export
exactly, and all 21 current model files match the updated manifest/interface hashes.
Result: **148/148 checks passed, 0 failures, elapsed 19.61 s, exit 0.** `mismatch_flag: false`.

### Sign erratum record (both exports preserved)

| export | manifest sha256 (file bytes) | VQ row sign | status |
|---|---|---|---|
| pre-fix 16:11:21Z | `bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691` | `+Rstack` (wrong) | **SUPERSEDED**; our old 129/129 audit matched the +R export structurally, but `+R` enforces `-K_V(x)⪰0` (invalid). Preserved under `outputs/pre_fix_plusR/`. |
| post-fix 16:23:35Z | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` | `−Rstack` (correct) | **PASS** on all 148 checks; current main outputs. |

Pre-fix file hashes (superseded): row-major `d31132f7…e3c91`, column-major `e856cdd3…d9503`,
red row-major `df0cd59a…1dd02`, red column-major `ff7e1246…c69bb`.
Post-fix file hashes (current): row-major `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`,
column-major `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`,
red row-major `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`,
red column-major `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`.

Content-hash cross-check (sha256 over shape/dtype/indptr/indices/data): reconstructing
`+R` gives row-major `c0e1572c…`, colmajor `2c28d731…`, red row `fc0beb66…`, red col
`ce4334bc…` — exactly the saved pre-fix Pod1 content hashes; reconstructing `−R` gives
row-major `b39d9edd…`, colmajor `578c40b5…`, red row `06423884…`, red col `c8fe1d14…` —
exactly the current Pod1 content hashes. Sign relation `VQ_rows = −Rstack` is checked
sparsely (diff nnz 0) and `VQ_rows = +Rstack` is preserved only as the pre-fix erratum.
(Consequence noted in the updated Pod1 interface: the Round-1 `scs_vq_probe.py` `p≈1.70e‑4`
number was also on `+R`/invalid `K_V⪯0` and is withdrawn; not used here.)

## 1. Exact dimension table (unchanged; current export matches)

| object | shape | nnz | notes |
|---|---:|---:|---|
| variables | 4,957 | — | old 392 + X 20 + E 1,463 + T 3,082; offsets [0,392,412,1875] |
| prior 22-block K-lift PSD rows | 19,496 × 4,957 | 268,671 | 12 old + 10 K master blocks |
| V_Q rows (10 blocks) | 13,552 × 4,957 | 3,194,867 | dims [84,40,24,12,48,24,48,24,96,48]; **−Rstack** |
| **full PSD row-major** | **33,048 × 4,957** | **3,463,538** | 19,496 + 13,552 rows; exact match to rebuild |
| full PSD column-major | 33,048 × 4,957 | 3,463,538 | exact `rowmajor[perm]`, blockwise |
| A_eq all valid rows | 793 × 4,957 | 16,548 | 53 old + 552 zero-variable + 188 sum-rule |
| A_eq independent selection | 749 × 4,957 | 12,864 | exact rank over Q = **749** |
| A_ineq | 44 × 4,957 | 251 | rank 21; augmented with rhs rank 22; rows 3,4 duplicate |
| b_psd | 33,048 | nonzero row 3444 = 1.0 | `old:M2_triv` row_start 3444 |
| b_ineq | 44 | nonzero row 1 = 1.0 | `49p<=1` |
| q | 4,957 | nonzero −1.0 at index 0 | `q = −e_p` |
| T | 4,957 × 4,208 | 18,745 | `T=T_int/8`; free block `8I` ⇒ full column rank 4,208 |
| reduced PSD row-major | 33,048 × 4,208 | 6,811,320 | `Apsd_row @ T` exact |
| reduced PSD column-major | 33,048 × 4,208 | 6,811,320 | `Apsd_col @ T` exact |
| reduced A_ineq | 44 × 4,208 | 202 | exact |
| reduced q | 4,208 | nonzero −1 at 0 | `T^T q` exact |
| **full canonical** (eq749+ineq44+PSD32) | **33,841 × 4,957** | **3,476,653** | 749+44+33,048 rows |
| full model with all 793 eq rows | 33,885 × 4,957 | 3,480,337 | 793+44+33,048 rows |
| reduced exported (PSD32+ineq44) | 33,092 × 4,208 | 6,811,522 | 749 equalities eliminated |

PSD block dims (32): prior 22 `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`
+ V_Q 10 `[84,40,24,12,48,24,48,24,96,48]`. Full per-block table (row_start/end,
row-major/col-major nnz, permutation cycle histogram) is in `outputs/audit_report.json`.

## 2. Exact current hashes (21/21 files matched)

Both `VQ_MODEL_SHA256.json` (`ab7f1a54…`) and the §4 table of `VQ_MODEL_INTERFACE.md` were
parsed and compared to disk: **21/21 current files matched bytes+sha256**, no unlisted/missing.
Selected current hashes (full table in `outputs/audit_report.json` / `outputs/audit_hashes.json`):

| file | bytes | sha256 |
|---|---:|---|
| `VQ_full_Apsd_rowmajor.npz` | 11,227,253 | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | 11,058,030 | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | 17,016,233 | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | 16,967,298 | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |
| `VQ_full_Aeq749.npz` | 23,849 | `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e` |
| `VQ_full_Aeq793_all.npz` | 26,406 | `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e` |
| `VQ_full_Aineq44.npz` | 1,242 | `0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791` |
| `VQ_svec_col_row_perm.npy` | 264,512 | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` |
| `VQ_T_4208_float.npz` | 32,807 | `a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212` |
| `VQ_red4208_Aineq44.npz` | 1,246 | `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c` |
| `VQ_full_bpsd.npy` | 264,512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` |
| `VQ_full_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` |
| `VQ_full_q.npy` | 39,784 | `a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5` |

All unchanged meta/auxiliary hashes also matched (21 files total).
`VQ_blocks_rowmajor.npz` remains byte-identical to the Round-1 source `vq_blocks.npz`.

## 3. Independent rebuild findings (post-fix)

- **PSD assembly.** `Apsd_old` reloaded from prior w06 export (true nnz 268,671);
  `Apsd_vq_pos = stack(R_k)` from Round-1 VQ source (nnz 3,194,867, float32→float64);
  corrected conic rows: `Apsd_vq = −Apsd_vq_pos` (checked `Apsd_vq == −Rstack` exactly).
  Independent `vstack([Apsd_old, Apsd_vq])` (33,048×4,957, nnz 3,463,538) differs from
  current Pod1 `VQ_full_Apsd_rowmajor.npz` by **diff_nnz=0, max_abs_diff=0.0**.
- **Column-major svec.** Independent pair-order permutation (33,048 entries, blockwise)
  equals Pod1 `VQ_svec_col_row_perm.npy` exactly; current Pod1 `VQ_full_Apsd_colmajor.npz`
  equals `VQ_full_Apsd_rowmajor.npz[perm]` exactly (`diff_nnz=0`); a symmetric unique-entry
  fixture verifies row-major→column-major mapping for every block dim. Independent
  solver fixture (Clarabel 0.11.1 / SCS 3.4.0): column-major → Clarabel `Solved` / SCS
  `infeasible`; row-major → Clarabel `PrimalInfeasible` / SCS `solved`, confirming the
  two exports' intended solver conventions.
- **Equality rows.** `VQ_full_Aeq793_all.npz` equals Round-1 w04 `E_aug_full_793.npz`
  elementwise (793×4,957, nnz 16,548, int); composition 53 old (`b_closed`/`sum_row`) +
  552 zero-variable (3 X +177 E+372 T) + 188 new sum-rule rows (56 E+116 T+1 X+15 cross).
  Rank over F_p is 749 for p=1,000,003 and 998,244,353; Pod1's 749 selected rows equal
  the greedy independent basis, span all 793 rows, and `E793 @ T_int == 0` exactly
  (sparse product nnz **0**; `T_int` full column rank 4,208 via free block `8I`).
  Therefore exact rank_Q(E793)=749. `T_float = T_int/8` matches Pod1 exactly.
- **Inequalities / b / q.** `VQ_full_Aineq44.npz` equals prior w06 ineq rows (44×4,957,
  nnz 251), ranks 21 (both primes), augmented rank 22; rows 3,4 identical coeff+rhs.
  `b_ineq` single nonzero index 1=1.0; `b_psd` equals prior b_psd + 13,552 zeros, single
  nonzero row 3444=1.0 (row 3444 is `old:M2_triv` row_start); `q=−e_0`. All exact.
- **Reduced model.** `Apsd_row@T`, `Apsd_col@T`, `Aineq@T`, `T^T q` reproduce all reduced
  exports exactly (red row/col nnz 6,811,320 each; red ineq nnz 202; qred −1 at 0), and
  `red_col = red_row[perm]` exactly; reduced bpsd/bineq equal full.

## 4. Evidence files

All paths relative to this worker directory:

- `audit_vq_assembly.py` — standalone runnable audit (stdlib + numpy/scipy + clarabel/scs; no Pod1 code imported; includes pre-fix/post-fix sign-erratum verification).
- `outputs/audit_report.json`, `outputs/audit_hashes.json` — **current post-fix PASS** full report (148 checks, sign_erratum_record, dimension/block/hash tables).
- `outputs/captured_output.txt` — captured stdout/stderr of current post-fix passing run (exit 0, 148/148).
- `outputs/post_fix_minusR/` — snapshot of post-fix report/hashes/captured output.
- `outputs/pre_fix_plusR/` — preserved pre-fix (`+R`) audit snapshot + `NOTE.md` explaining it is superseded/invalid as a model (129/129 structural match to the old +R export).
- `README.md`, `submission.json`.

Reproduce from this directory:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_vq_assembly.py
```

## 5. Scope / limitations

- Assembly-level audit: independently rebuilds the assembled matrices from read-only
  source arrays and verifies dimensions, row/column indexing, ranks, sparsity, sign,
  reduced-model products, and hashes. Operator-level coefficient re-derivation of the
  22 K / 10 V_Q blocks is outside this seat (other Round-2 operator/validity seats and
  Round-1 w11); VQ block arrays copied into export were verified exactly equal to
  Round-1 source arrays and all structural invariants hold.
- No SDP solve, feasibility conclusion, or Farkas certificate claim is made here.
- Pre-fix `+R` artifacts are provenance only; any Round-2 solver run started before the
  11:24 ET corrected export must be discarded/re-run (as stated in the updated interface).
