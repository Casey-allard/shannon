# qd-p2-w06 — Independent evaluation of the V_Q Gram localizer K_V on the Round-1 SCS points

**Agent:** `qd-p2-w06` · **Pod:** `pod2_vq_model_cert` · **Task:** task-42 (Round-2 reassignment)
**Assignment:** Independent evaluation of `K_V` on round-1 SCS candidates `scs_probe_x.npz` (without V_Q) and `scs_vq_x.npz` (after adding V_Q): reconstruct `x_full`, compute the full-space K_V spectrum/min eig/min eigenvector/negative-block breakdown, compare `K_0`, original-model residuals, confirm/refute the reported `-0.042622` violation, and quantify remaining violations at `scs_vq_x`. No subagents; all writes confined to this directory.

## Verdict (short)

- **CONFIRMED, no material disagreement with the reported numbers.** At `scs_probe_x` the independently rebuilt full 1080×1080 `K_V` has **min eig = `-0.04262229747729354`** (Pod1 reported `-0.042622297477293514`, diff `2.8e-17`; union of the 10 reduced VQ blocks `-0.04262229752573979`, reported `-0.042622297525739636`). `K_0` is PSD to roundoff (`min eig -1.2179e-17`; reported `-1.6186e-17`). **The reported `K_V` violation is real** (valid PSD constraint violated at a point that was feasible for the old K-lift).
- At `scs_vq_x`: full `K_V` spectrum is **`[-2.126492592242528e-06, +5.772807172321945e-06]`** (min eig `-2.1265e-6`, max `+5.7728e-6`), matching the expected wrong-sign-enforced range `[-2.13e-6, +5.77e-6]`. With the **correct sign** `C_V` still violates `K_V` by `2.1265e-6`; it also violates `old:M2_triv` by `-1.2767528853957488e-05`, `old:M2_std` by `-1.9074e-7`, `clique_K:A1_triv` by `-3.9502e-8`, and all-32-block min PSD eig is `-1.2767528853957488e-05` (matching `scs_vq_probe.json` exactly). Old-53/new-749 equalities residual `4.964807400579717e-08`, inequality violation `1.6244348823765635e-08` (both match reported).
- p values independently reproduced: **`scs_probe_x`: p = `0.020405447160986193`**; **`scs_vq_x`: p = `0.00016973879645575465`** (~1.6974e-4). Objective `-q·x = p` exact.
- **Sign correction / export status:** the initial 11:11 export had the 10 VQ-block rows with `A=+R` and `b=0`, so the conic slack `b-Ax = -R x = -svec(K_V)` imposed `K_V ⪯ 0` (wrong sign). Pod1 corrected the export at **`exported_utc = 2026-12-21T16:23:35Z`**; on-disk `VQ_MODEL_SHA256.json` now matches the corrected files (`VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`, 11,227,253 bytes). Our per-block sign test against round-1 `vq_blocks.npz` on all 10 VQ blocks gives `max|A x + R x| <= 3.5e-17` and `max|A x - R x|` 0.1..2.54, i.e. **all 10 VQ blocks now satisfy `A=-R` (slack `= +K_V`), CORRECT**. The old hashes in `VQ_MODEL_INTERFACE.md` (`e856…`/`d311…`) are stale; use `VQ_MODEL_SHA256.json`.
- **Round-1 `scs_vq_x` was produced by the wrong-sign model**: `scs_vq_probe.py` stacked `+R_k` rows into `A x + s = b` (`b=0`), hence enforced `-K_V ⪰ 0`. Its reported `VQ_*` block values were `R_k x = K_V` itself, which is why `VQ:A1_triv` showed `-2.126e-6` while the solver was actually penalizing the positive eigenvalues (max `+5.7728e-6`, so slack `-K_V` has min eig `-5.7728e-6`). Any future solve must use the corrected `A=-R` rows (or equivalently stack `-R_k`).

## Independent method

Script: `scripts/eval_vq.py` (one standalone runnable script, outputs under `outputs/`).

1. **Points.** `scs_probe_x.npz` stores reduced `x` (4378). Reconstructed `x_full = T @ x_red` with `T` from `reduction_map.npz` (4957×4378), giving `x_full[0] = 0.020405447160986193`; both `x_full` hashes are recorded in `results.json`. `scs_vq_x.npz` stores full `x` (4957), `x[0] = 0.00016973879645575465`.
2. **First-principles full-space matrices.** Using the word space `W = span{1} ∪ {A_{j,x}}` (D = 540) and the prior w06 orbit/layout/old-moment helpers only for definitions/coefficients, we independently assembled the **complex Hermitian 1080×1080**:
   - `K_0 = [[L_H2, L_{H A_0(Q0)}], [L_{A_0(Q0) H}, L_{A_0(Q0)^2}]]`, with `L_H2`, `L_{H B}`, `L_{B H}`, `L_{B^2}` entries from the same old scalar/per-site functionals and T/E orbit values.
   - `K_V = [[L_H2, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]`, `V_Q = Σ_i B_i(Q0)`, `B_i(Q0)=Σ_{u∈Q0} A_i^u`:
     `L_{H V_Q}[1,1]=m·cHA`, `L_{H V_Q}[A_{j,v},1]=cHA1_rel[0,v]+(m-1)cHA1_rel[1,v]`, `L_{H V_Q}[1,A_{j,v}]=cAH1_rel[0,v]+(m-1)cAH1_rel[1,v]`, `L_{V_Q^2}[1,1]=m·cA2`, `L_{V_Q^2}[A_{j,v},1]=cAA1_rel[0,v]+(m-1)cAA1_rel[1,v]`; site-pair blocks use `T_V[s,t]=Σ_i τ(A_s H B_i(Q0) A_t)` (resp. `E_V`) with the message-counting rule `val[0,vp]+(m-1) val[3,vp]` if `msg(s)=msg(t)`, else `val[1,vp]+val[2,vp]+(m-2) val[4,vp]`.
   - Note `L_{H V_Q}` is **not Hermitian** by itself (HAV Hermiticity deviation 5.06e-3 at probe); `K_V` pairs it with `L_{V_Q H} = L_{H V_Q}^†` (lower-left block), so the assembled 1080×1080 `K_V` is exactly Hermitian (`hermiticity_err = 0.0` at both points). The reported `KV herm` check on `HAV` is not an error.
3. **Cross-validation against independent canonical blocks.**
   - Round-1 published `vq_blocks.npz` `R_k` (`R_k x = svec(K_V block k(x))`, float32, row-major √2 realified svec) were evaluated at both points, reconstructed to complex Hermitian blocks, repeated by the known multiplicities `dimrho×1` (triv) or `dimrho×(m-2)` (std), and sorted. Full 1080-eigenvalue spectrum vs canonical union: **max abs diff `8.63e-9` at probe** (expected float32 roundoff in `R_k`) and **`7.32e-14` at `scs_vq_x`**; dimensions both 1080. `K_0` vs the 10 canonical `clique_K` blocks: max diff `8.94e-15` (probe) / `8.47e-22` (vq).
   - Old 22 PSD blocks were reconstructed from the prior w06 m11 export (`A` stores `-R`, `b` constant; `svec = b_psd - A_psd x`), reproducing all reported `block_min_eigs` (e.g. `old:M2_triv -1.2767528853957488e-5`, `old:A1_triv -4.1359492131695945e-5` at probe).
   - Corrected new-model export: all 32 PSD blocks were also loaded from `VQ_full_Apsd_rowmajor.npz` and sign-checked blockwise; VQ tail `A=-R` confirmed (see above). The odd/even sign is separately recorded in `results.json -> inputs.new_model.files`.

## Results

### 1. `scs_probe_x` (round-1 point without V_Q)

| quantity | value |
|---|---:|
| p (= x[0]) | **0.020405447160986193** |
| `K_0` full 1080×1080 min eig | `-1.217864620504799e-17` (roundoff; reported `-1.6186e-17`) |
| `K_V` full 1080×1080 min eig | **`-0.04262229747729354`** |
| reported `vq_block_probe.json` K_V min eig | `-0.042622297477293514` (diff `2.8e-17`) |
| canonical 10 VQ blocks union min eig | `-0.04262229752573979` (reported `-0.042622297525739636`, diff `1.5e-16`) |
| `K_V` max eig | `2.6737433987330452` |
| `K_V` negative eig count (`< -1e-8` / `< -1e-6` / `< 0`) | `14 / 14 / 14` |
| `K_V` sum of negative eigenvalues | `-0.08129808738408474` |
| min-eigvec residual `||K_V v - λ v||` | `1.95e-15` |
| min-eigvec H-part / V-part squared norm | `0.4535268 / 0.5464732` |
| Rayleigh H-block / V-block / cross term | `+0.0493692 / +0.0454076 / -0.1373992` |
| `K_V` HH vs `K_0` HH max diff | `0.0` |
| `L_H2` min eig / `L_{V_Q²}` min eig | `+0.00624961 / +0.00258935` |

**Violating blocks (full-space multiplicity included):** only the five trivial-sector VQ blocks are negative:

| VQ block | copies | min eig | # neg `< -1e-6` | full-space neg count |
|---|---:|---:|---:|---:|
| `VQ:A1_triv` | 1 | **-0.0426222975** | 3 | 3 |
| `VQ:A2_triv` | 1 | -0.0092400435 | 2 | 2 |
| `VQ:B1_triv` | 1 | -0.0008944200 | 1 | 1 |
| `VQ:B2_triv` | 1 | -0.0009780975 | 2 | 2 |
| `VQ:E_triv` | 2 | -0.0011953473 | 3 | 6 |
| `VQ:A1_std`, `A2_std`, `B1_std`, `B2_std`, `E_std` | 9/9/9/9/18 | `+0.0074142`, `+0.0028070`, `+0.0065302`, `+0.0018954`, `+0.0041639` | 0 | 0 |
| total | | | | **14** |

**Original-model residuals** (its own clean old K-lift: 53 old equalities, 44 inequalities, 22 old PSD blocks): equality max `7.37e-18`; inequality max violation `0.0`; old 22-block min PSD eig `-5.305954199673002e-05` (`old:E_triv`; also `old:A1_triv -4.1359e-5`, `old:A2_triv -1.4344e-5`, `old:B1_triv -2.6980e-5`, `old:B2_triv -4.0642e-5`); `clique_K` 10-block min `-1.41e-18`; VQ 10-block min `-0.04262229752573979`; all-32-block min `-0.04262229752573979`. This is the old SCS point: no V_Q, `K_0` essentially PSD, `K_V` strongly violated. (For completeness: this point predates the tightened augmented equalities; its residual against round-1 `A_aug_rows` 746 is `0.1484`, and against the new canonical `Aeq749`/`Aeq793_all` it is `4.2718` — it is not a point of the tightened affine hull, only of the old 53-equality model.)

### 2. `scs_vq_x` (round-1 point after adding V_Q)

| quantity | value |
|---|---:|
| p (= x[0]) | **0.00016973879645575465** (~1.6974e-4) |
| `K_0` full min eig | `-3.950183209702414e-08` (matches reported `clique_K:A1_triv -3.950183209702418e-08`) |
| `K_V` full min eig | **`-2.126492592242528e-06`** |
| `K_V` full max eig | **`+5.772807172321945e-06`** (range `[-2.126e-6, +5.773e-6]`) |
| `K_V` negative eig counts (`< -1e-8` / `< -1e-6`) | `1 / 1` (next eig `-1.3349e-13`) |
| `K_V` sum of negative eigs | `-2.126497991730838e-06` |
| min-eigvec residual | `1.47e-20` |
| min-eigvec H-part / V-part squared norm | `0.2491372 / 0.7508628` |
| Rayleigh H / V / cross | `+9.4792e-7 / -1.1900e-7 / -2.9554e-6` |
| old-model Aeq53 max abs / new Aeq749 / Aeq793_all max abs | `4.964807400579717e-08` / `4.964807400579717e-08` / `4.964807400579717e-08` |
| old-model Aineq44 max violation / min slack | `1.6244348823765635e-08` / `-1.6244348823765635e-08` |
| round-1 `A_aug_rows` (746) max abs | `4.964807400579717e-08` |
| all-32 PSD block min eig | **`-1.2767528853957488e-05`** (`old:M2_triv`; reported same) |
| `old:M2_std` min / `clique_K:A1_triv` min / `VQ:A1_triv` min | `-1.907403218160144e-07` / `-3.9501832097024174e-08` / `-2.1264925190153423e-06` |
| `x_l2` | `0.00016973879949771945` |

**Residual picture after adding V_Q.** Even with the intended `K_V` constraint, `scs_vq_x` is still infeasible on:
- `old:M2_triv`: `-1.27675e-5` (1 eig `<-1e-6`; 25 eigs `<-1e-8`; 37 `<-0` to roundoff)
- `VQ:A1_triv`: `-2.12649e-6` (1 eig; the only negative VQ block beyond roundoff)
- `old:M2_std`: `-1.9074e-7` (1 eig `<-1e-8`)
- `clique_K:A1_triv`: `-3.9502e-8` (1 eig `<-1e-8`)
- equality/inequality residuals ~ `4.96e-8` / `1.62e-8`; all other VQ blocks are within `~1.3e-13` of zero (min eig `-1.33e-13`, max `+1.60e-13`).
This is consistent with an unconverged SCS run (tolerance ~1e-5) that was *also* enforcing `-K_V ⪰ 0` due to the wrong sign: `-K_V` has min eig `-max eig(K_V) = -5.7728e-6`. The correct constraint `K_V ⪰ 0` is violated by only `2.1265e-6` — 4 orders smaller than at the probe point — but still violated. **No feasible point; this is a diagnostic SCS point, not a certificate.**

## Comparison with reported values

| reported | reported value | our independent value | agreement |
|---|---:|---:|---|
| `vq_block_probe.json` K_V min eig at `scs_probe_x` | `-0.042622297477293514` | `-0.04262229747729354` | diff `2.8e-17` |
| `vq_blocks_at_scs.json` union min eig | `-0.042622297525739636` | `-0.04262229752573979` | diff `1.5e-16` |
| `vq_block_probe.json` K_0 min eig | `-1.6185921796222306e-17` | `-1.217864620504799e-17` | both numerical zero (4e-18) |
| p at `scs_probe_x` | `0.020405447160986193` | `0.020405447160986193` | exact |
| p at `scs_vq_x` | `0.00016973879645575465` | `0.00016973879645575465` | exact |
| `scs_vq_probe.json` `min_psd_eig` | `-1.2767528853957488e-05` | `-1.2767528853957488e-05` | exact |
| `scs_vq_probe.json` `aug_eq_max` | `4.964807400579717e-08` | `4.964807400579717e-08` | exact |
| `scs_vq_probe.json` `ineq_viol` | `1.6244348823765635e-08` | `1.6244348823765635e-08` | exact |
| `scs_vq_probe.json` `VQ_A1_triv` min eig | `-2.1264925190153423e-06` | `-2.1264925190153423e-06` | exact |
| `scs_vq_probe.json` `K0_clique_K:A1_triv` | `-3.950183209702418e-08` | `-3.9501832097024174e-08` | last-digit roundoff |

**Sign/export caveat:** the published `VQ_MODEL_INTERFACE.md` was generated at 16:11Z and its hash table refers to an earlier export; the corrected export's manifest is `exported_utc = 2026-12-21T16:23:35Z` and its on-disk hashes match all entries in `VQ_MODEL_SHA256.json` for the corrected `VQ_full_Apsd_rowmajor.npz` (`51caee1a…b199b2ad`). Our `results.json -> inputs.new_model.files` records on-disk vs declared hashes, and `results.json -> inputs.new_model.vq_row_sign_check` records the blockwise `A=-R` check. **Use the corrected export (`A=-R` for VQ blocks); the old sign inversion would impose `K_V ⪯ 0`.**

## Files

- `scripts/eval_vq.py` — standalone independent evaluation script (built full 1080×1080 K_0/K_V, canonical block reconstruction, sign check, residuals, saves arrays). Run: `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/eval_vq.py` (≈124 s).
- `outputs/results.json` — complete numeric results (all 32 block min/max/negative counts, full spectra samples, residuals, sign-check, reported-vs-ours comparison, input SHA-256s). sha256 `a4e78928f2446d5609c297574ee3b2e4d168d21fee136398b0040d2f4dea1327`.
- `outputs/full_spectra_scs_probe_x.npz` — `KV` and `K0` (1080×1080 complex Hermitian), `eigvals_KV`, `eigvec_min_KV`, `eigvals_K0`, `eigvec_min_K0`, `x_full`, `p`. sha256 `9c083f7a801696e577f543635f495503f1c00549f7cbf95e81fed2c0f39e65ce`.
- `outputs/full_spectra_scs_vq_x.npz` — same for `scs_vq_x`. sha256 `0f99594e0b81ebd05356ecc9d410ad2c01ea97c7594937b821a0cca879015446`.
- `outputs/canonical_blocks_scs_probe_x.npz`, `outputs/canonical_blocks_scs_vq_x.npz` — the 32 reconstructed canonical block matrices at each point (22 old + 10 VQ). hashes `68f098da…` / `fd19f049…`.
- `logs/eval_vq.log` — captured run log (sha256 `3b2f493d…`).

## Honesty

These are numerical diagnostics of SCS points only. `K_V` is a valid PSD constraint; its violation at `scs_probe_x` is real and confirms the omitted localizer matters. The strengthened model is **not** certified feasible or infeasible here; no Farkas/rational certificate or exact `Q(zeta7)` claim is made. `scs_vq_x` is not a protocol/code and violates `K_V` and other blocks as quantified above.
