# qd-p1-w03 — Round-2 exact rational/integer V_Q-strengthened 32-block model

**Status: EXACT-RATIONAL EXPORT COMPLETE (structural model + hashes); no SDP solve / no certificate.**

Tree `tree-a7e8c2de89848c9d`, task `task-41`, Pod 1 Round-2.
Write dir: `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w03/`.
Final shared copies (lead-requested): `runs/round2/pod1_quantum_upper_vq/model/VQ_exact_rational_*`.

## What is complete
- **32 exact PSD block coefficient tensors** in the Round-1 rational/integer
  isotypic basis: 22 prior (old 10 degree-3 localizer + 2 M2 + 10 K_i master)
  + 10 new V_Q Gram blocks, all in the lead's 32-block order/labels
  (`VQ_psd_labels.json`). All entries are **Gaussian integers** (`int64 re/im`),
  each coefficient matrix exactly Hermitian; complex dims
  `[21,10,6,3,12,6,12,6,24,12,50,49,42,20,12,6,24,12,24,12,48,24,42,20,12,6,24,12,24,12,48,24]`,
  realified dims match the lead 32-list (`sum svec rows = 33,048`).
- **Full-4957 export** (`VQ_exact_rational_blocks_full4957.npz`, sparse
  concatenated triples `blk,param,row,col,re,im`, 197,027 nnz). Zero coefficients
  on the 552 zero-constrained columns + 3 closed-b columns; complement verified
  equal to Round-1 `X/E/T_zero_cols` + closed-b.
- **Reduced-4208 export** (`VQ_exact_rational_blocks_reduced4208.npz`, 913,440
  nnz, integer numerators, common denominator 8):
  `8·B_k(T_float z) = 8·S0_k + Σ_q z_q C_red_int[q]`, with
  `T_float = T_int8 / 8`. Exact identity
  `C_full(T_int8 z) = C_red_int z` verified with **max abs error 0** on random z.
- **Constants**: only `old:M2_triv` (block index 10) has `S0[0,0] = 1` (real);
  all other blocks homogeneous. Exported in `VQ_exact_rational_constants.npz`.
- **Exact equalities**: `E793` (793×4957 int64, 16,548 nnz), `E749` = independent
  749 rows selected by `row_indices749.npy`; independent modular rank check
  (two primes 1,000,003 and 998,244,353) reproduces the same 749-row basis;
  `E793@T_int8 = 0` and `E749@T_int8 = 0` exactly (nnz 0).
- **Exact rational parameterization T**: `T_int8` (4957×4208 int64, 18,745 nnz)
  with `pivot_cols(749)`, `free_cols(4208)`, original `N_row/N_col/N_num/N_den`;
  `T_float` from lead equals `T_int8/8` exactly (max diff 0.0).
- **Exact inequalities 44**: `Aineq44` (44×4957 int64, lead/w06 conic sign),
  `bineq` row1=1, row1 has +49 at col0 (`49p<=1`); reduced numerator
  `Aineq44@T_int8` (common denom 8). Objective normalization exported:
  full `p=x[0]`, reduced `p = (c_red_num·z)/8` with `c_red_num = T_int8 row0`
  (`c_full=e_0`, `q=-c`).
- **Basis-change/congruence map to w06 float export**:
  `VQ_exact_rational_congruence_maps.npz` keys `C_0..C_31`:
  `R_rat = C_k^T R_float C_k` (complex Hermitian blocks; realified congruence
  `blockdiag(C_k,C_k)`; real M2 blocks `C^T R C`). Note: this congruence map is
  float64 only for binding/validation to the w06 orthonormal basis (which
  contains √2/√10/eigenbasis factors); **the rational model itself uses the
  exact blocks + S0 directly, no floats needed**. Congruence verified on random
  `z` via `x=T_float z`: max relative error **5.44e-8** (lead VQ rows are
  float32, old rows float64; exact-model vs float discrepancy is only rounding).
- **Hashes**: `outputs/VQ_exact_rational_SHA256.json` (also copied to model/).
  Standalone `scripts/verify_vq_exact.py` → **PASS** (hash check, E@T=0 exact,
  full↔reduced exact identity, constants), log in `outputs/verify_vq_exact.log`.

## Key SHA-256 (files in model/ and agents/qd-p1-w03/outputs/)
- blocks_full4957: `5b6cbf804e8e2ecdab1f952fd3c84bc13ed99d9f758aa5d9f6f971587449b10a`
- blocks_reduced4208: `087c25402a8a085c3a85d24a20c9c07145b87fb460cef39282dde0be3a329905`
- T: `d0d43ea8b726dac80376c1e1def95721ba209493d14339f7c8a5bcd8fe9bd281`
- E749: `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e`
- E793: `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e`
- Aineq44: `f17922ae0d2d849453bfeb3320fca79d4963319f65ae474e626d54f34c07333d`
- Aineq44_reduced_num: `4e34c0f2b1ec266cfee87d478373786182f48b3705579fc9db1f349ae30151c0`
- constants: `aee60a360168495c1cbb3da051edb387623b1c4a1f42e589fdf30680f8e047e4`
- congruence_maps: `a831f48bbbec3c1fb8895e66166d7364f17e632c259333d0f0e1b2f44ae8962d`
- ineq_rhs_obj: `58a07a56c922f325948cf2762c4918551ee90f409b1d96f955f9dd188a5eca8b`
- meta: `7e256541d1527bd91dd95b63535edebe65fc0799db6dd6bee6eab3a4e3aa4366`

## File keys for adapter
`VQ_exact_rational_blocks_full4957.npz`: `blk(int16),param(0..4956 int16),row,col,re,im(int64)`.
`VQ_exact_rational_blocks_reduced4208.npz`: same with `param 0..4207`.
`VQ_exact_rational_constants.npz`: `blk,row,col,re,im` (single entry block10 (0,0)=1).
`VQ_exact_rational_T.npz`: `pivot_cols,free_cols,T_indices,T_indptr,T_data,shape,common_den,N_row,N_col,N_num,N_den`.
`VQ_exact_rational_E793.npz` / `..._E749.npz`: scipy CSR int64; row indices `.npy`.
`VQ_exact_rational_Aineq44.npz`: CSR int64; `..._reduced4208_num.npz`: CSR int64 numerators (denom 8).
`VQ_exact_rational_ineq_rhs_obj.npz`: `bineq,q_full,q_red_num,c_full,c_red_num,common_den`.
`VQ_exact_rational_congruence_maps.npz`: `C_0..C_31` float64.
Metadata: `VQ_exact_rational_meta.json` (labels, dims, conventions, verification, all hashes).

## Scripts
- `scripts/build_vq_exact.py` — full builder (reconstructs the 22 prior blocks
  with Round-1 exact builders, builds 10 exact VQ blocks, embeds full/reduced,
  congruence maps, hashes).
- `scripts/finalize_exports.py` — adds constants/labels, recomputes congruence, updates hashes.
- `scripts/verify_vq_exact.py` — fast standalone PASS/FAIL verification.

## Honest pending / limitations
- **No exact rational Farkas certificate and no SDP certificate**; this seat only
  supplies the exact rational model for Pod 6/Pod 5/w06/w10.
- The exact V_Q blocks were verified against the corrected lead float export via
  the congruence map on random `x=T_float z` (rel ≤5.5e-8 due to float32 VQ
  rows) and their construction follows the same rational isotypic formulas;
  no independent 1080×1080 exact-moment PSD equivalence run at m=11 was performed
  here (Round-1 small-m full-vs-reduced compression passed exactly; direct full
  K_V exactness at m=11 is a remaining audit item if desired).
- `elapsed_s` in meta is null because the build-time variable was shadowed; see
  `outputs/build_vq_exact.log` for wall-time (build + reduced export ≈ several
  minutes under shared CPU).
- Round-1 `reduced_model.npz` sparse block COO omitted the parameter index;
  Round-2 builder therefore reconstructs the 22 prior blocks from the Round-1
  exact builders rather than reading that npz. (Round-1 JSON structural receipt
  unaffected.)
