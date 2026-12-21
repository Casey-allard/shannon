# qd-p1-w11 — Round-2 independent structural audit of the corrected VQ model export

**Verdict: PASS on all model-data checks (43/44 checks true; the single false check is a
packaging/reporting issue: `VQ_MODEL_SHA256.json` has 18 entries and omits 3 metadata/block
files that are present with correct hashes in `VQ_MODEL_INTERFACE.md`). Status:
`PASS_WITH_FLAGGED_DISCREPANCIES`.**

- Agent `qd-p1-w11`, Pod 1 Round 2, `tree-a7e8c2de89848c9d`, `task-41`.
- Writes only under `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w11/`.
- Files: `scripts/audit_vq_model.py`, `outputs/rebuild_check.json`, `README.md`,
  `submission.json`. Runtime ~9.5–13.5 s. No `__pycache__`/`.pyc`, CPU only
  (`CUDA_VISIBLE_DEVICES=""`, Python 3.15 `-B -W error`, BLAS/OMP threads 1).
- Reproduce:

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/audit_vq_model.py
```

## 1. Verified structure (all model data checks PASS)

| item | verified |
| :--- | :--- |
| variables | 4,957 |
| PSD blocks | **32 realified**, labels order exactly `old:*` (10) + `old:M2_*` (2) + `clique_K:*` (10) + `VQ:*` (10) |
| dims | **[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]** |
| svec rows | **33,048** = 19,496 old/prior + **13,552 VQ**; per-VQ rows `[3570,820,300,78,1176,300,1176,300,4656,1176]` |
| full Apsd | rowmajor `33048×4957`, stored nnz = true nnz = **3,463,538**; old 22 rows 268,671 + VQ 10 rows **3,194,867**; **0 explicit zeros** |
| full colmajor | `33048×4957`, stored = true = 3,463,538, 0 explicit zeros |
| reduced Apsd | rowmajor/colmajor `33048×4208`, stored = true = **6,811,320**, 0 explicit zeros |
| A_eq749 | `749×4957`, true nnz **12,864** (= stored, no explicit zeros); exactly the selected rows `E793[idx749]`; **rank 749 modulo two primes** (1,000,000,007 and 1,000,000,009) ⇒ exact rank over Q = 749 (555 distinct unit pivots + 194 independent residual rows) |
| A_eq793_all | `793×4957`, true nnz 16,548, 18 zero rows, rank **749** mod both primes |
| A_ineq44 | `44×4957`, true nnz **251**, 21 nonzero columns, rank **21** mod both primes ⇒ exact Q-rank 21 (23 redundant rows) |
| b, q | b_psd nonzero only row 3444 = 1 (old:M2_triv top-left constant; row start 3444); b_ineq only row 1 =1 (`49p<=1`); full q = −e_p at index0; reduced copies match |
| col-major perm | independently derived blockwise from the 32 dims (row-major i-outer to col-major j-outer) equals `VQ_svec_col_row_perm.npy` exactly; `cm == rm[perm]` for full and reduced matrices with 0 nnz difference |
| T_4208 | shape 4957×4208, true nnz 18,745; dyadic values with common denominator 8 (exact); **E793_all @ T == 0 exactly in all entries** and **E749 @ T == 0** (0 nonzero entries); q_red == Tᵀ q exact; reduced Aineq == Aineq @ T exact; sampled reduced Apsd rows == full @ T exact; bpsd/bineq reduction exact |
| old 22 rows | equal prior w06 m=11 PSD rows **bitwise exactly** (0 diff) |
| VQ labels/order | independent mathematical check: each VQ block's HH = L_{H²} coefficient matrix matches its paired `clique_K` block HH after inverting realified svec layout; max re diff ≤2.32e-5 (float32 rounding of VQ R), max im diff 0.0; Hermiticity errors 0. This rules out any VQ block swap/mis-ordering (including B1/B2). |

## 2. Corrected sign erratum — explicitly verified (resolved)

The audit confirms the **corrected 2026-12-21 ~11:23 ET export** is in place:

- `VQ_blocks_rowmajor.npz` stores the positive coefficient maps `R_k` (float32):
  `svec(K_V(x)) = Rstack x`.
- Full `VQ_full_Apsd_rowmajor.npz` VQ tail (rows 19496..33047) equals **`-Rstack` bitwise exactly**
  for all 10 blocks / 13,552 rows (`full_tail + Rstack = 0.0`); max difference to `+Rstack` is 1400.82,
  so the old `+R` sign is definitively gone.
- Since `b_psd` on the VQ tail is all zero, the conic slack is
  `s = b - A x = -A_tail x = +Rstack x = +svec(K_V(x))`.
  Explicitly at a random x: `max|s_tail - (+Rstack x)| = 0.0` and
  `max|A_tail - (-Rstack_dense)| = 0.0`. The corrected sign enforces `K_V(x) >= 0`
  (not `K_V(x) <= 0`).
- Corrected hashes all match actual on-disk bytes:
  full rowmajor `51caee1a03049087...`, full colmajor `cd68fa434fcf1784...`,
  red4208 rowmajor `3d1a3a2d6ae8e74f...`, red4208 colmajor `5fcc30dcbfdb02d1...`,
  manifest `ab7f1a54f797dcd9...`, interface `6b2f83ff697a5f9e...`.

## 3. Flagged discrepancies / cautions (none invalidates the SDP)

**D1 — manifest incomplete (packaging/reporting only).**
`model/VQ_MODEL_SHA256.json` lists **18** files and omits
`VQ_blocks_meta.json`, `VQ_blocks_rowmajor.npz`, `VQ_psd_labels.json`.
All 18 listed entries match actual bytes and SHA-256; the interface table lists all
**21** data files and all 21 listed bytes/SHA-256 also match actual on-disk files.
Recommend regenerating the manifest with all 21 entries. No data integrity issue.

**D2 — VQ block precision caveat (documented; not a sign/label error).**
`VQ_blocks_rowmajor.npz` stores `R_k` in float32; the full Apsd VQ tail is the exact
float64 negative of those float32 values, while the prior 22 blocks are float64.
Consequently the VQ-HH vs prior-K-HH structural check matches to at most `2.32e-5`
absolute (`4.27e-8` relative to max HH entry) and `0.0` imaginary difference —
pure float32 quantization. This is consistent with the interface §6 caveat that
these are float32/float64 images; use the separate exact-rational export for exact
rational Farkas certification.

**D3 — earlier sign erratum resolved.** See §2; current export has correct `A=-R` VQ tail
and slack `+svec(K_V)`.

## 4. Scope / honest status

This is an independent structural audit of the exported VQ model; it does **not**
produce a primal feasible point, dual Farkas certificate, or resolve
`alpha*(C7⊠2) in {10,11}`. No certificate is claimed.
