# qd-p2-w12 — Round-2 dual/Farkas-side analysis of the V_Q-strengthened model

**Agent:** `qd-p2-w12`  **Pod:** `pod2_vq_model_cert` (task-42)  
**Assignment:** Independent dual/Farkas-side analysis of the strengthened model; inspect Pod1 `scs_vq_probe` / SCS variables and round-2 files; verify dual objective/bound sign; test whether a dual certificate could exclude m=11 or whether the V_Q model may still be feasible; test how added K_V blocks affect the dual; bounded independent reduced SCS diagnostic.  
**Status:** diagnostic only — **no Farkas/dual certificate, no m=11 exclusion, no alpha\* claim**. All SCS numbers are inaccurate diagnostics.

## Bottom line

1. **Sign audit (critical).** The round-1 `scs_vq_probe.py` stacked the raw `R_k` blocks as positive rows (`A_vq = +R`) with `b=0`. Its slack is `-R x = -svec(K_V(x))`, so it imposed the **invalid** constraint `K_V(x) ⪯ 0`. Its reported `p=1.6974e-4`, `dobj=-8.4910e-5` therefore belong to an invalid wrong-sign model and must not be cited for the valid strengthened model.
2. **The corrected round-2 export is valid-sign.** All 18 model file hashes in `VQ_MODEL_SHA256.json` match on disk; the corrected `VQ_full_Apsd_rowmajor.npz` (sha256 `51caee1a...b199b2ad`) has **`A_vq = -R` exactly** (maxabs/Fro difference from `-Rstack` = `0.0`), so its VQ slack is `b - A_vq x = +R x = svec(K_V(x)) ⪰ 0` as required. Row-major/column-major permutation, reduced `T` parameterisation, and old-export rows all agree exactly (`0.0` differences). Do **not** negate this tail again.
3. **No valid-model exclusion is numerically supported.** On the valid sign-corrected model the lead SCS receipt gives `p=0.020408282 ≈ 1/49` (cap `0.020408163`), with `pobj=-0.020408282`, `dobj=-0.020414018`; our independent recomputation from the saved `x` reproduces `Aeq749 x maxabs=1.65e-7`, ineq violation `5.83e-6`, min PSD eig `-1.1839e-4` (`old:E_triv`), and VQ blocks near PSD (`K_V` min eig `-1.06e-6`, max eig `2.4775`). The VQ slack at that point is nearly all positive/PSD. This is strong numerical evidence the valid strengthened model is **feasible near the p=1/49 cap**, not infeasible.
4. **Dual bound signs.** In SCS form `min c^T x`, `Ax+s=b`, `c=-e_p`; `pobj=-p`, `dobj=-b^T y`. With dual `y∈K^*`, `A^T y=e_p`, `D:=b^T y` is an **upper bound** on `p` (`p≤D`). Exclusion requires exact **`D=0`**; `D<0` is impossible because `x=0` is primal feasible with `p=0`. For the corrected model `D=-dobj=+0.020414` (above cap by `5.85e-6`; dual residual `1.07e-3`, not dual-feasible). Even if it were feasible, `D≈1/49>0` is vacuous: the primal inequality `49p≤1` already gives `p≤1/49`. No dual certificate with `D=0` is in evidence.
5. **How K_V blocks affect the dual.** In the saved (wrong-sign, invalid) round-1 SCS dual `y`: cone feasibility holds to `8.7e-16`, and the VQ dual blocks are nonzero and PSD (`||y_vq||=0.5184`, 6.1% of PSD dual norm; largest block VQ:A1_triv max eig 0.3666). Their gradient contribution `A_vq^T y_vq` has norm `938.05` vs total `||A^T y||=1.00003`; dropping the VQ dual rows raises the stationarity residual from `3.19e-5` to `938.05` (maxabs `438.6`). Thus the added blocks are essential for dual stationarity. They have `b_vq=0`, so `D=b^T y` comes entirely from the old dual variable `y_psd[3444]` (`old:M2_triv` top-left) = `8.4910e-5` (`y_ineq row1=0`). Without VQ the round-1 dual bound is `D=+0.0204072`, so wrong-sign VQ lowered D by ~240×. This mechanism is not valid evidence for the corrected model.
6. **Independent bounded reduced SCS diagnostic.** On the corrected 4208-variable reduced model, a coarse 25 s/300-iter SCS limit returned at iteration 97: `p=0.0202799` (99.4% of cap), `dobj=-0.0201638` (`D=+0.020164`), `pres=6.28e-3`, `dres=0.127`, actual primal PSD slack min eig `-2.20e-3`, ineq violation `7.82e-4`. Crude but consistent with `p` staying near the cap and `D≈1/49>0`; it does not provide a dual bound or certificate.

## Key numeric details

### Round-1 wrong-sign probe (saved `scs_vq_x.npz`: x,y)
- `p=0.000169738796452`, `pobj=c^T x=-p`, `D=b^T y=8.491002575e-5`, `dobj=-D=-8.491002575e-5` (matches `scs_vq_probe.json`).
- Dual residual `||A^T y+c||_2=3.1914e-5` (maxabs `3.1342e-5`); `y_ineq min=-7.1e-21`, `y_psd min eig=-8.74e-16` (cone-feasible to tolerance).
- Saved `y` fits the wrong-sign (`+R`) model with residual `3.19e-5`, but the valid-sign (`-R`) model with residual `1.876e3` — decisive evidence of the sign error.
- Primal residuals: `A_aug x max=4.96e-8`, ineq violation `1.62e-8`, min PSD eig `-1.277e-5`.
- Exact identity: `p = D - x·r_d - y·s` (residual `2.4e-19`): `p=1.6974e-4`, `D=8.4910e-5`, `x·r_d=5.32e-9`, `y·s=-8.4834e-5` (negative because primal slack is not in the cone).
- `K_V(x_probe)` eigenvalues: min `-2.126e-6`, max `+5.773e-6` (≈0, slight positive max within tolerance). `K_V` at the no-VQ candidate `xold`: min `-0.02399`, max `2.670` — valid `K_V⪰0` genuinely cuts that candidate.

### Corrected model (valid sign) at lead corrected SCS `x`
- `Aeq749 x max=1.6475e-7`, ineq violation `5.8277e-6`, old PSD min eig `-1.18394e-4` (max `1.3436`), VQ PSD min eig `-1.0555e-6` (max `2.4775`). JSON receipt matches exactly.
- `p=0.020408282198`, `p/q` cap ratio `1.00000583`; `pobj-dobj = +5.736e-6` (nonnegative, consistent).
- `D=-dobj=+0.020414018`, `D-cap=+5.855e-6`.

## Files

- `scripts/analyze_probe_dual.py` — model hash/consistency audit + round-1 wrong-sign SCS x,y dual/slack/identity analysis → `outputs/dual_probe_analysis.json`, `logs/analyze_probe_dual.log`.
- `scripts/analyze_corrected.py` — corrected model + lead corrected x receipt audit, K_V evaluations → `outputs/corrected_model_analysis.json`, `logs/analyze_corrected.log`.
- `scripts/scs_reduced_corrected.py` — independent bounded reduced 4208-var SCS diagnostic → `outputs/scs_reduced_corrected.json`, `outputs/scs_reduced_corrected_arrays.npz`, `logs/scs_reduced_corrected.log`.

## Honesty / limitations

- All SCS runs are inaccurate (time/iteration limited, positive primal residual and PSD min eigenvalues negative); no numerical object here is a certificate.
- Feasibility of the relaxation at `p>0` does not imply an m=11 protocol; no m=11 POVM/POVM code is constructed.
- Failure to find `D=0` numerically is not a proof that no exact dual certificate exists; however the valid-model primal near-feasibility at `p≈1/49` makes a Farkas exclusion very unlikely for this relaxation.
- The only valid exclusion would need a verified dual `(y,λ,Y_k⪰0)` with `A^T y=e_p` and exact `D=b^T y=0` (equivalently normalized homogeneous Farkas `C∩{p=1}=∅`). None exists.
- `alpha*(C7⊠²) in {10,11}` remains open; this analysis does not move any bound.
