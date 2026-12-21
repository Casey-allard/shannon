# qd-p2-w15 — independent VQ reduced-vs-full spectrum verification (Round 2, task-42)

**Agent:** `qd-p2-w15` (direct worker, Pod 2 — `pod2_vq_model_cert`)
**Assignment:** independently verify that the 10 reduced VQ blocks reproduce the
full 1080×1080 `K_V` at random symmetric/ Hermitian moment parameter points.
**Verdict:** **PASS — no critical mismatch found.** The 10 exported blocks,
reconstructed from the canonical `VQ_blocks_rowmajor.npz` rows with the correct
isotypic copy multiplicities, reproduce the full 1080×1080 `K_V(x)` spectrum on
all 29 tested parameter points to float32 coefficient precision (worst relative
spectral discrepancy `3.21e-8` over all points, `1.15e-8` over the 13 main
model points). No missing, duplicated, or mis-scaled block was detected.

This is an implementation/reduction verification only. It makes no claim about
feasibility or infeasibility of the VQ-strengthened SDP, and no claim about
`alpha*(C7⊠2)`.

---

## 1. Inputs and hash checks (corrected export, 16:23:35Z manifest)

Used the updated `model/VQ_MODEL_SHA256.json` (not the stale interface table):

| file | independently computed sha256 | matches manifest |
|---|---|---|
| `VQ_blocks_rowmajor.npz` | `b05bd57f…40dd315` | yes |
| `VQ_blocks_meta.json` | `af48cbb8…06fa1` | yes |
| `VQ_psd_labels.json` | `03dde296…bdcd1` | yes |
| `VQ_full_Apsd_rowmajor.npz` | `51caee1a…99b2ad` | yes |
| `VQ_full_Apsd_colmajor.npz` | `cd68fa43…db8db9` | yes |
| `VQ_red4208_Apsd_rowmajor.npz` | `3d1a3a2d…9f8457` | yes |
| `VQ_red4208_Apsd_colmajor.npz` | `5fcc30dc…c1724` | yes |

The canonical `VQ_blocks_rowmajor.npz` is byte-identical to the Round-1
`agents/qd-pod1/outputs/vq_blocks.npz` (sha256 `b05bd57f…40dd315`).

**Corrected VQ sign check** (`scripts/verify_vq_sign.py`,
`outputs/vq_sign_check.json`):
`VQ_full_Apsd_rowmajor.npz` has shape `(33048, 4957)`, nnz 3,463,538; its
13,552 VQ rows (after the 19,496 old rows) equal `-R_k` stacked in the 10 block
orders **exactly** (`max_abs(A_VQ - (-Rstack)) = 0.0`; versus `+Rstack`
`1400.82`). `b_psd` is zero on all VQ rows (only nonzero at row 3444, the old
`M2_triv` constant = 1). This confirms the corrected `A=-R` convention
described in the updated manifest/erratum.

---

## 2. What was independently constructed

`K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]` is 1080×1080 complex
Hermitian on the word space `W = span{1} ∪ {A_{j,x}}` (dim 540 at m=11).
For each parameter point `x ∈ R^4957` we built the full matrix in two
independent ways:

* **Route A (direct full-space moments):** from the model's orbit/Hermiticity
  parametrization — old degree-3 functionals, `X` 49×49 orbit matrix, `E`/`T`
  539×539 orbit matrices, and the `V_Q` message-category count formulas.
* **Route B (permutation construction):** prior w06 `full_K_matrices` gives the
  representative `K_0(Q0)` full 1080×1080 matrix; the other `K_i` are obtained
  by permuting message labels on both 540-word-space hemispheres and are summed
  using `V_Q^2 = Σ_i B_i(Q0)^2` and `V_Q = Σ_i B_i(Q0)`.

Route A and Route B agree at every tested point to
`max abs diff = 1.42e-13`; the full matrix Hermiticity error is `0.0` at all
points.

### Reduced blocks and copy multiplicities

Ten master complex blocks (from `VQ_blocks_rowmajor.npz` `R0..R9`, float32):

| k | name | `b` | complex master dim (2b) | realified dim (4b) | svec rows | H0 copies |
|---:|---|---:|---:|---:|---:|---:|
| 0 | A1_triv | 21 | 42 | 84 | 3570 | 1 |
| 1 | A1_std | 10 | 20 | 40 | 820 | 9 |
| 2 | A2_triv | 6 | 12 | 24 | 300 | 1 |
| 3 | A2_std | 3 | 6 | 12 | 78 | 9 |
| 4 | B1_triv | 12 | 24 | 48 | 1176 | 1 |
| 5 | B1_std | 6 | 12 | 24 | 300 | 9 |
| 6 | B2_triv | 12 | 24 | 48 | 1176 | 1 |
| 7 | B2_std | 6 | 12 | 24 | 300 | 9 |
| 8 | E_triv | 24 | 48 | 96 | 4656 | 2 |
| 9 | E_std | 12 | 24 | 48 | 1176 | 18 |

Sum master dim = 224; weighted by H0 copies `[1,9,1,9,1,9,1,9,2,18]` gives
**1080** = full `K_V` dimension. Sum realified dim = 448; weighted by copies
gives 2160 = 2×1080 (each realified Hermitian block duplicates its spectrum).

For a given `x`, `v = R_k x` is the row-major upper-triangle √2 realified svec.
We reassembled the real symmetric matrix from `v`, verified the realification
structure `[[Re,-Im],[Im,Re]]` (max consistency errors `4.0e-11` and `0.0`),
recovered the complex master block, and used its `2b` eigenvalues repeated
`copies` times. The `10`-block weighted union has exactly 1080 eigenvalues and
was compared with `eigvalsh(0.5(K_V+K_V^T))`.

---

## 3. Tested parameter points and discrepancies

`scripts/verify_reduced_full.py`; full per-point results in
`outputs/reduced_full_spectrum_check.json` (29 points):

* `scs_probe_round1`: Round-1 SCS candidate via old `reduction_map.npz`
  (`T @ scs_probe_x["x"]`), norm 0.343.
* `scs_vq_full_x`: full `scs_vq_x.npz` x (4957).
* `zero_x`.
* 5 Gaussian random full-parameter points (`x ~ N(0,I_4957)`).
* scaled random points `1e-3*x`, `1e2*x`, and a Rademacher `±1` point.
* 3 equality-consistent points `x = T_4208 z` with `z ~ N(0,I_4208)` from the
  canonical `VQ_T_4208_float.npz` CSR map.
* 15 unit basis vectors covering parameter-block boundaries
  (old 0..391, X 392..411, E 412..1874, T 1875..4956).

Main aggregate (13 random/model points; all 29 also in parentheses):

| metric | main 13 points | all 29 points |
|---|---:|---:|
| worst absolute spectral discrepancy | `2.95823e-03` | `2.95823e-03` |
| worst relative spectral discrepancy | `1.14519e-08` | `3.20785e-08` |
| worst doubled-spectrum absolute discrepancy | `2.95823e-03` | `2.95823e-03` |
| direct-vs-permuted full K_V max abs diff | `1.42e-13` (6 tested) | — |
| full K_V Hermiticity error | `0.0` | `0.0` |
| master block Hermiticity error | `7.28e-12` | `7.28e-12` |
| realified block pair eigenvalue error | `6.40e-10` | `6.40e-10` |
| realification structure errors | `4.00e-11` / `0.0` | `4.00e-11` / `0.0` |

The worst absolute error `2.96e-3` occurs for the deliberately large point
`1e2 * Gaussian` (max |eigenvalue| ≈ `4.0e5`, relative error `7.20e-9`); it is
the expected float32 coefficient-rounding error of `R0..R9` (stored float32)
multiplied by a large `x`. Typical Gaussian points (`||x||≈70`) have absolute
errors `4.7e-5 .. 1.8e-4` with relative errors `6.3e-9 .. 1.06e-8`. At the
Round-1 SCS point the full/union min eigenvalues are
`-0.042622297477293514` and `-0.04262229752573979` (difference `4.8e-11`);
the direct full value matches the published alt value
`-0.042622297477293514` exactly, and the union value matches the published
`-0.042622297525739636` to `1.5e-13`. No spectrum mismatch beyond float32
rounding was found.

---

## 4. What this proves and does not prove

* **Proves (numerically, up to float32 row rounding):** the 10 reduced blocks
  and their copy multiplicities exactly account for the full 1080×1080 `K_V`
  spectrum at the tested points; no block is missing, duplicated, or scaled
  wrongly; the corrected `VQ_full_Apsd_rowmajor.npz` VQ tail carries `-R`.
* **Does not prove:** that `K_V ⪰ 0` is feasible or infeasible, that the VQ
  model is numerically solved, any `alpha*` bound, or any exact rational
  certificate. This is a reduction/implementation validation only. All numbers
  are float64/float32 numerical receipts.

## 5. Files

Scripts: `scripts/verify_reduced_full.py`, `scripts/verify_vq_sign.py`,
`scripts/make_summary.py`.
Outputs: `outputs/reduced_full_spectrum_check.json`,
`outputs/vq_sign_check.json`, `outputs/summary.json`,
`outputs/logs_verify_reduced_full.log`, `outputs/logs_verify_vq_sign.log`.

Reproduce (from this agent directory):

```bash
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_reduced_full.py
CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_vq_sign.py
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_summary.py
```
