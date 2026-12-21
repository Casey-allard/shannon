# VQ_MODEL_INTERFACE — V_Q-strengthened degree-4 clique-localizer SDP for alpha*(C7⊠2)<=10

**Owner:** `qd-pod1` (Round-2 task-41). **Scope:** `runs/round2/pod1_quantum_upper_vq/`. **Generated:** 2026-12-21T16:11:21Z.
**Status:** model exported and hashed; SCS diagnostics only so far; NO certificate yet. Independent rebuild/audit welcome (qd-pod2, qd-pod4, qd-pod6).

> **ERRATUM (Round 2, 2026-12-21):** the first export dated ~11:11 ET stacked the 10 VQ blocks as `+R` in `Apsd` instead of `-R`; given the conic convention `A x + s = b`, that enforced `-K_V(x)⪰0` (invalid). Found independently by qd-pod4/qd-pod2 and confirmed. **Fixed**: all four VQ-containing Apsd exports now store `-R` for the 13,552 VQ rows (verified: slack `b-Ax` equals `+svec(K_V(x))` exactly; sign of VQ tail = −R0, maxdiff 0). Hashes in the table below are the corrected ones; the earlier hashes (rowmajor d31132f7…, colmajor e856cdd3…, red4208_colmajor ff7e1246…) are superseded and invalid. The Round-1 `scs_vq_probe.py` also stacked `+R` and therefore solved the invalid `K_V⪯0` model; its `p≈1.70e-4` result is **WITHDRAWN** and is NOT evidence for the valid strengthened model. Any Round-2 run started before 11:24 ET on the old export must be discarded and re-run on the corrected hashes below. If your loader uses `A=+R` with slack `b+Ax`, you must instead flip the VQ rows or adapt consistently — do not mix conventions.

## 1. Protocol and prior model (unchanged)

Graph `G=C7⊠2` on `Z7×Z7` (49 vertices; u~=v iff cyclic L∞ distance ≤1). CLMW protocol: `H>=0`, `Tr H=1`, `A_i^u>=0` for messages `i=0..m-1` (m=11) and vertices `u∈Z7²`; `Σ_u A_i^u=H` for all i; `A_i^u A_j^v=0` for `i≠j` and `u~=v`. `τ(X)=Tr(X)/d`, `τ(1)=1`, `p=τ(A_i^u)=1/(49d)` for genuine protocols.

Degree-4 clique-localizer K-lift (prior w06 `clique_localizers.py`, 4,957 variables): old degree-3 392 (`p`, 10 `a_d`, 10 `b_d`, 371 real T3) + X 20 + E 1,463 + T 3,082; 22 realified PSD blocks `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]` (12 old + 10 K master blocks), 19,496 svec rows; 53 equality rows (exact rank 27) + 44 inequality rows (rank 21).

## 2. NEW valid constraint: the V_Q Gram localizer `K_V`

For a 2×2 clique `Q0={(0,0),(0,1),(1,0),(1,1)}`, define `B_i(Q0)=Σ_{u∈Q0} A_i^u` (i=0..m-1) and `V_Q := Σ_{i=0}^{m-1} B_i(Q0)`.

For any self-adjoint operators X,Y and basis `W=span{1}∪{A_{j,x}}` (dim 540 at m=11), `L_{XY}[w,w'] := τ(w† X Y w')` is the Gram matrix of the vectors `{X w}` vs `{Y w}` in the Hilbert–Schmidt inner product `⟨U,V⟩=τ(U† V)`. Hence

```
K_V = [[ L_{H²},     L_{H V_Q} ],
       [ L_{V_Q H}, L_{V_Q²}  ]]  ⪰ 0
```

is a valid PSD constraint for EVERY protocol (H and V_Q=Σ_i B_i(Q0) are self-adjoint). Equivalently `L_{(cH+dV_Q)²}⪰0` for all real c,d. This block was omitted from the prior K-lift.

**Not implied by the ten K_i blocks.** `K_i(Q0)=[[L_{H²},L_{H B_i}],[L_{B_i H},L_{B_i²}]]⪰0`; summing over i gives `[[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]]⪰0` because `B_i B_j=0` (i≠j; all vertices of Q0 are mutually confusable), `V_Q²=Σ_i B_i²`. Its Schur complement only gives `L_{V_Q²} ⪰ (1/m) L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`, whereas `K_V⪰0` gives the m-times stronger `L_{V_Q²} ⪰ L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`.

**Other valid localizers.** `L_{V_Q²}` is the bottom-right principal block of `K_V`; `L_{(H−V_Q)²} = [I,−I] K_V [I;−I]^T`; both are compressions of `K_V` and add nothing once `K_V` is imposed. (Correction (qd-p1-w01 audit): `L_{V_Q²}=Σ_i L_{B_i²}` is NOT `m×` the representative K_0 AA block at the H0-block coefficient level (the message sum is over S_m-conjugates); only `HH=L_{H²}` is identical to the K blocks' HH. `L_{H²}` is top-left of every `K_i` and `K_V`.)

## 3. Symmetry reduction and the 10 exported blocks

`V_Q` is invariant under `S_m` (all messages) and `D4(Q0)`; `K_V(x)` commutes with `H0 = S_{m-1} × D4(Q0)`. Restricted to the same D4-adapted `H0`-isotypic basis `Q` used for the K_i blocks (see `clique_localizers.build_group_bases`), `K_V` block-diagonalizes into 10 doubled realified blocks with the SAME dimensions as the K master blocks:

| k | block | realified svec dim `nreal` | svec rows |
|---:|---|---:|---:|
| 0 | `VQ:A1_triv` | 84 | 3570 |
| 1 | `VQ:A1_std` | 40 | 820 |
| 2 | `VQ:A2_triv` | 24 | 300 |
| 3 | `VQ:A2_std` | 12 | 78 |
| 4 | `VQ:B1_triv` | 48 | 1176 |
| 5 | `VQ:B1_std` | 24 | 300 |
| 6 | `VQ:B2_triv` | 48 | 1176 |
| 7 | `VQ:B2_std` | 24 | 300 |
| 8 | `VQ:E_triv` | 96 | 4656 |
| 9 | `VQ:E_std` | 48 | 1176 |

Total V_Q rows **13,552**. Coefficient build (exact algebra, prior orbit data; see `agents/qd-pod1/scripts/` in Round 1 and this Round-2 directory):

- `HH = L_{H²}`: identical to the K blocks' HH (old 392 + X 20).
- `HA = L_{H V_Q}`: old part uses `τ(H V_Q)=m·cHA`, `τ(H V_Q A_{j,v}) = cHA1_rel[0,v]+(m-1)cHA1_rel[1,v]` (independent of message j), `τ(A_{j,v} H V_Q) = cAH1_rel[0,v]+(m-1)cAH1_rel[1,v]`; new part is the `T`-moment matrix `T_V[s,t]=Σ_i τ(A_s H B_i(Q0) A_t)`.
- `AA = L_{V_Q²}`: old part uses `τ(V_Q²)=m·cA2`, `τ(V_Q² A_{j,v}) = cAA1_rel[0,v]+(m-1)cAA1_rel[1,v]`; new part is `E_V[s,t]=Σ_i τ(A_s B_i(Q0)² A_t)`.
- Message counting for `T_V,E_V` (site pair s,t; `vp=(vpair[vert(s),vert(t)])`): if `msg(s)=msg(t)`: value `val[0,vp]+(m-1)val[3,vp]`; else `val[1,vp]+val[2,vp]+(m-2)val[4,vp]` (orbit categories 0=both center, 1=(center,other), 2=(other,center), 3=(other,other same msg), 4=(other,other diff msg)). After projection with `Same_vp=Σ_{msg(s)=msg(t),vp} outer(Q_s,Q_t)`, `Diff_vp=Σ_{msg(s)≠msg(t),vp} outer(Q_s,Q_t)`: `Q†T_VQ = Σ_vp (val0+(m-1)val3)⊗Same_vp + (val1+val2+(m-2)val4)⊗Diff_vp` (same formula for E).
- Full-space validation at the Round-1 SCS candidate: at the Round-1 unstrengthened SCS candidate `scs_probe_x` (p=0.02040545): direct float64 1080×1080 `K_V(x)` min eig = **−0.04262229747729385** (prior probe −0.042622297477293514, float64); the float32-exported reduced blocks give **−0.042622297525739636** (difference 4.8e−11 from float32 storage); `K_0(x)` min eig −1.62e−17. (At the Round-2 corrected VQ-model SCS point `scs_corrF1_xy` (p=0.02040740) the K_V min eig is positive, +5.1e−5…+4.9e−4 across blocks; K_0 PSD.) `K_V` block must be PSD for any protocol; at a genuine symmetric feasible point its min eig must be ≥0.

## 4. Files and SHA-256 (all under `model/`; hashes of exact on-disk bytes)

| file | bytes | sha256 |
|---|---:|---|
| `VQ_T_4208_float.npz` | 32807 | `a808274ebb0a3fb9c5af622eeb919292a76b65076b11990887ddcf470365e212` |
| `VQ_eq749_row_indices.npy` | 6120 | `797dd668ceffd8eec7cf4f4e16ada71e0cb1a4a4d610cf70b032fb833efb0bad` |
| `VQ_full_Aeq749.npz` | 23849 | `c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e` |
| `VQ_full_Aeq793_all.npz` | 26406 | `38f4c0afc4a87c81080e7996ac15e3071c8186aceb1698bdb32d61ff7aa10e2e` |
| `VQ_full_Aineq44.npz` | 1242 | `0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791` |
| `VQ_full_Apsd_colmajor.npz` | 11058030 | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_full_Apsd_rowmajor.npz` | 11227253 | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` |
| `VQ_full_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` |
| `VQ_full_q.npy` | 39784 | `a696f2b15e07d3b4eb2cbe3d557eeafc85f93e037ec621e8be4d9ba6f0d5d6b5` |
| `VQ_psd_dims.npy` | 384 | `b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909` |
| `VQ_red4208_Aineq44.npz` | 1246 | `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c` |
| `VQ_red4208_Apsd_colmajor.npz` | 16967298 | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |
| `VQ_red4208_Apsd_rowmajor.npz` | 17016233 | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_bineq.npy` | 480 | `f28f106a0165a094830cd53b8680e6bfdce019ab616706630a8dcc2a6c0331c8` |
| `VQ_red4208_bpsd.npy` | 264512 | `d7220e3d997a9a68a0b6ebfba1922d1fa823977d46556a82d2fbe8fbface4bd0` |
| `VQ_red4208_q.npy` | 33792 | `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735` |
| `VQ_svec_col_row_perm.npy` | 264512 | `e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd` |
| `VQ_blocks_meta.json` | 1219 | `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1` |
| `VQ_blocks_rowmajor.npz` | 11486390 | `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315` |
| `VQ_psd_labels.json` | 1051 | `03dde296b9b2ba64b785251f280018a22fd648eb5b19fd409609614c161bdcd1` |

Manifest note: `model/VQ_MODEL_SHA256.json` stores 18 keys under `files` and 3 under `extra_files` (total 21 = all rows of the table above); both sets are hash-verified. Model summary: variables **4957** (`old 0..391`, `X 392..411`, `E 412..1874`, `T 1875..4956`); PSD blocks **32** = 22 prior (`old:*` + `clique_K:*`) followed by 10 `VQ:*`; total PSD svec rows **33,048** (19,496 + 13,552); `VQ_full_Apsd_rowmajor.npz` 33,048×4957 (nnz 3463538); `VQ_full_Apsd_colmajor.npz` same rows permuted to COLUMN-major; `VQ_full_Aeq749.npz` 749×4957 independent rows selected from 793 valid augmented rows (53 old + 552 zero-variable + 188 sum rules; exact rank 749); `VQ_full_Aeq793_all.npz` all 793; `VQ_full_Aineq44.npz` 44×4957; `b_psd` nonzero only at row 3444 (=1, `old:M2_triv` top-left constant); `b_ineq` nonzero only at row 1 (=1, `49p<=1`); `q=-e_p` (index 0).

### svec conventions (CRITICAL)

- `*_rowmajor.npz`: upper-triangle, off-diagonal scaled by √2, realified for complex Hermitian blocks (`[[Re,-Im],[Im,Re]]`, dim 2·nc; prior w06 rows). **SCS 3.4 PSD cone expects this order.**
- `*_colmajor.npz`: same rows reordered per PSD block to COLUMN-major upper triangle (outer j, inner i≤j). **CLARABEL `PSDTriangleConeT` expects this order** (w12 verified on 3×3). Mapping `VQ_svec_col_row_perm.npy`: colmajor_row[k] = rowmajor_row[perm[k]]; perm is blockwise.
- Sign convention in conic form `A x + s = b, s∈K`: PSD rows store `A = -R` where `R x = svec(B(x))` (prior w06 export convention); `b_psd` = constant part. Nonneg rows `A_ineq x + s = b_ineq`.

### Reduced parameterization (equalities eliminated exactly)

`VQ_T_4208_float.npz`: sparse 4957×4208 float64 T from Round-1 w04 exact rational pivot parameterization `x = N z` (N integer with common denominator 8; `Aeq793 @ N == 0` exactly, verified). `VQ_red4208_*` = full rows right-multiplied by T (`Apsd@T`, `Aineq@T`, `qred=T^T q`); variables z (4208). Column-major reduced matrix is CLARABEL-ready; row-major reduced matrix is SCS-ready.

## 5. Current solve status (honest; SCS = diagnostic only)

- **Corrected-sign solve (the only valid SCS evidence):** full 4,957-var + 749-eq corrected model, SCS 3.4.0, eps 1e-7, time limit 900 s: status `solved (inaccurate - reached time_limit_secs)`, 2,001 iterations / 944.2 s, **primal p = 0.02040740**, dual bound on p = **+0.02040739**, eq residual 1.54e-8, ineq violation 5.29e-9, min PSD eig −6.72e-5. Trajectory: −p stays ≈0.0204 from iter 250 through 2,001 (no drop to 0). w07 reduced 4,208 model: p=0.02040652, dual bound +0.02040605 (3,551 iters / 1,852 s); homogeneous C_VQ ∩ {p=1}: not infeasible, bᵀy = +9.75e-7 (no Farkas witness). w12 reduced 4,208: p=0.02040713 and VQ blocks satisfied to ~5e-10. Pod2 independent: p=0.02040828. w17: p=0.001 solved feasible (min eig −2.65e-7); Farkas margin SDP t≈−5.17e-7.
- **Conclusion:** the corrected valid V_Q-strengthened model is numerically FEASIBLE at m=11 near the d=1 cap **p=1/49**; **it does NOT exclude m=11**, and no Farkas dual bound D≤0 exists for it. (The Round-1 `scs_vq_probe.py` value p≈1.70e−4 was produced by the sign error (`+R`, enforcing K_V⪯0) and is **WITHDRAWN**; see erratum.)
- **CLARABEL** (w08, correct COLUMN-major): full model 33.6 s setup, 58 s/iteration, `NumericalError` at iter 1 (x=0; dual stationarity 7.5e5) — not practical; no dual candidate.
- **No certificate exists yet:** no exact/rational Farkas dual Y≥0; SCS numbers are NOT certificates.

## 6. Exactness caveat and rational-certificate path

The exported coefficient arrays are float64/float32 images of exact algebraic coefficients (the w06 D4/S_m-adapted basis introduces factors √2 and √(m−1)=√10). For an exact rational `verify_rational_farkas.py` manifest, Round 2 also builds the VQ-strengthened blocks in the Round-1 w03 integer/rational isotypic basis (round1 `agents/qd-p1-w03/outputs/reduced_model.npz`, Gaussian-integer blocks; congruence preserves PSD) so all 32 block coefficient matrices are exact rational/integer. **Status: COMPLETE (qd-p1-w03).** Files: `model/VQ_exact_rational_*` (13 files) with manifest `model/VQ_exact_rational_SHA256.json` sha256 `784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a`. Contents: 32 PSD blocks in the Round-1 rational/integer isotypic basis (Gaussian-integer Hermitian coefficients; full 4957-var export 197,027 nnz; reduced 4208-var numerators common denom 8, 913,440 nnz), exact constants (only `old:M2_triv` (0,0)=1), `T_int8` 4957×4208 (den 8), `E793`/`E749` int64 with `E@Tint8=0`, `Aineq44` int64, `ineq_rhs_obj.npz` (bineq, q_full=-e0, q_red, c), congruence maps `C_0..C_31` to the float basis (validation only), `meta.json`. Validation script PASS (`agents/qd-p1-w03/scripts/verify_vq_exact.py`). This exact rational system is the one to bind into Pod-6 `rational_farkas` / Pod-5 kernel certification.

## 7. Intended strengthened SDP

Feasibility/Farkas model in variables x∈R^4957 (or z∈R^4208 after exact equalities): `Aeq749 x = 0`, `Aineq44 x ≥ b_ineq`, and 32 PSD blocks `B_k(x) ⪰ 0` (22 prior + 10 V_Q). Objective for numerical exploration: max p = x[0] (cap 49p≤1; p=1/(49d)). Exclusion of m=11 ⇔ homogeneous cone `C_VQ ∩ {p=1} = ∅`; exact Farkas certificate: dual PSD blocks `Y_k⪰0`, λ≥0 for inequalities, y_eq free, with `A^T y = 0` (or dual bound D≤0 for max-p) and strict negative pairing `b^T y < 0`.

_Interface generated by `agents/qd-pod1/scripts/export_vq_model.py`; see `model/VQ_MODEL_SHA256.json` for machine-readable hashes._

## 8. Addendum — stronger valid M3 channel-Gram localizer (built, probed, NOT solved)

The full channel Gram `G=Gram{H w, B_0 w, …, B_{m-1} w}` is valid for every protocol (same Gram argument; cross blocks `L_{B_i B_j}=0` for i≠j because `B_i B_j=0`). It implies both the `K_i` and `K_V`. We built one symmetry-reduced compression: `M3=Gram{H w, B_0(Q0) w, V_Q w}=[[HH,HA,HA_V],[HA*,AA,AA],[HA_V*,AA,AA_V]]` in the same H0 basis Q (10 blocks, realified dims `[126,60,36,18,72,36,72,36,144,72]`, **30,324 svec rows**, 3,489,193 nonzeros). Every M3 svec row is a scalar multiple of one existing `clique_K` or `VQ` svec row (so it is exactly linear in the existing 4,957 variables; no new moments). Files and hashes: `model/VQM3_MODEL_SHA256.json` (`VQM3_full_A_M3_rowmajor.npz`, `VQM3_M3_dims.npy`, `VQM3_M3_meta.json`, `VQM3_psd_dims.npy`, `VQM3_psd_labels.json`, `VQM3_validation_at_corrF1.json`).

**Probe (diagnostic only):** at the corrected-sign VQ SCS point `scs_corrF1_xy.npz` the K blocks and V_Q blocks are PSD (K_0 min ≈ −1e−14…0; K_V min ≈ +5e−5…+4.9e−4), but M3 has negative eigenvalues in 8/10 blocks: A2_triv −1.01e−4, A2_std −6.8e−7, B1_triv −2.48e−4, B1_std −3.5e−6, B2_triv −2.04e−4, B2_std −1.1e−6, E_triv −2.27e−4, E_std −4.2e−6 (A1 blocks ≈ −5e−10/3e−10, numerical). So M3 is a genuinely stronger valid constraint violated at the VQ-model feasible point. **No SCS/CLARABEL solve of the M3-augmented model was run before Round-2 wrap-up**; this is the primary Round-3 lead. Additionally w04 found 7 further valid equality rows (cyclicity of full-message/Q0-clique aggregate moments), raising the equality rank 749→756 and nullity 4,208→4,201 (files under `agents/qd-p1-w04/outputs/`; not yet merged into the canonical model).

**Files unchanged:** all corrected VQ model hashes in §4 remain valid; this addendum only adds new files and fixes two documentation statements.
