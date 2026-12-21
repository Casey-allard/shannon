# `r2_p3_w08` — $d=4$ $H_0$-Reduced 3-Point Terwilliger SDP on $C_7^{\boxtimes 4}$ vs. $P_4(3.30)$ LP Wall

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Closest closed buckets:** Buckets 25, 26, 27  
**Headline:** The full $H_0 = B_4 = \mathbb{Z}_2^4 \rtimes S_4$ symmetry-reduced 3-point Terwilliger SDP on $C_7^{\boxtimes 4}$ (`3,161` variables, `38` Schur-Weyl PSD blocks up to `60×60`, `15,136` linear box/nonneg/3-pt RLT cuts) achieves **$\vartheta_3(C_7^{\boxtimes 4}) \ge 119.53667986$ (`3.306552 / dim`)**, with raw dual `119.53667901` (`rel_duality_gap = 7.17e-9`) and conservative residual-adjusted dual upper bound `119.55573583`. Because **$119.53667986 > 3.30^4 = 118.59210000$** (margin **`+0.94457986`**), the convex combination $\tilde{\mu} = \lambda \mu^* + (1-\lambda)\delta_0$ ($\lambda = 0.9920979915$) attains **$\Phi_4(3.30) = 1.000000$** across all 38 PSD blocks, all 15,136 RLT cuts, all 34 `V × C` cuts, all 35 `C × C` cuts, all edge zeros, and the Lovász quadratic constraint — **failing to break the $d=4, \rho=3.30$ Bucket 25/26 LP wall (`1.000000`)**.

---

## 1. Exact Classification (Proved / Exact / Numerical / Killed)

- **Proved (written 5-line reduction):** For any feasible 3-point Terwilliger pseudo-moment $\mu^*$ achieving $\vartheta_3(C_7^{\boxtimes d}) \ge \rho^d$, the convex combination $\tilde{\mu} = \lambda \mu^* + (1-\lambda)\delta_0$ with $\lambda = \rho^d / \vartheta_3 \in (0, 1]$ preserves $M^+ \succeq 0$ ($\lambda M^+(\mu^*)$), $M^- \succeq 0$ ($\lambda M^-(\mu^*) + (1-\lambda)e_0 e_0^T$), all linear box/RLT/`V × C`/`C × C` inequalities, all edge zeros, Booleanity $X_{vv} = x_v$ (so $\Phi_d(\rho) = 1$), $\tilde{\mathbb{E}}[\sum x_v] = \rho^d$, and the Lovász quadratic inequality $\tilde{\mathbb{E}}[x^T K_{\mathrm{Lov}}^{\otimes d} x] = \rho^d$.
  - *Honest caveat:* $\tilde{\mu}$ has $\tilde{\mathbb{E}}[(\sum x_v)^2]/N = 5.904252 > 5.857595 = (3.30^4)^2/N$ (`Var(sum x) > 0`). We did **not** separately solve the deterministic-sum (`Var(sum x) = 0`) $d=4$ SDP at $\rho = 3.30$ (though on $C_7^{\boxtimes 2}$, adding deterministic-sum equalities `1^T X 1 = sigma^2` and `sum_w T_{0,u,w} = sigma X_{0,u}` stayed `Solved` feasible in `CLARABEL` at $\rho = 3.20$, $\sigma = 10.24 < 10.259283$; note also that $3.30^4 = 118.5921$ is non-integer).
- **Exact algebraic reduction (`terwilliger_bd.py`):**
  - Exact Young's orthogonal form primitive idempotents $E_{\lambda, 11}$ for $S_n$ ($n \le 4$) give the exact $B_d = \mathbb{Z}_2^d \rtimes S_d$ isotypic block-diagonalization on both $V = \mathbb{Z}_q^d$ ($M^-$) and $\{0\} \cup S_0$ ($M^+$).
  - At $C_7^{\boxtimes 4}$ (`N = 2,401`, `|H_0| = 384`): `31` 2-point orbits in $\{0\} \cup S_0$, `3,130` distinct pairwise non-adjacent 3-point orbits under $H_0 \times S_3$ (`nZ = 3,161`); `19` $M^+$ blocks (max `58×58`, `svec = 9,545`), `19` $M^-$ blocks (max `60×60`, `svec = 10,491`), total `svec = 20,036`, `psd_nnz = 474,438` (`99.25%` sparse).
  - Independently verified on the staged zero-conflict `d=4, M=108` independent set (`research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json`): `1,224,936 = 108·107·106` ordered triples, `min_psd_eig_38_blocks = -7.777e-16`, `min_rlt_slack = 0.000e+00`.
- **Direct `CLARABEL` certified runs (`faer`, 8 threads, `script.py`):**

| Graph | `n_vars` | Blocks (max) | $\vartheta_3$ primal | $\vartheta_3$ dual UB | Per dim | Ratio $\vartheta_3/\vartheta^d$ | Status | `min_dual_eig` | `max_eq_res` | `gap` |
|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|
| $C_5^1$ | 2 | 4 (2) | `2.00000000` | `2.00000000` | `2.000000` | `0.894427` | `Solved` | `2.66e-10` | `2.47e-09` | `7.29e-10` |
| $C_5^2$ | 9 | 10 (6) | `5.00000000` | `5.00000000` | `2.236068` | `1.000000` | `Solved` | `5.73e-11` | `1.13e-09` | `6.00e-10` |
| $C_7^1$ | 4 | 4 (4) | `3.00000000` | `3.00000000` | `3.000000` | `0.904250` | `Solved` | `1.02e-10` | `3.40e-09` | `1.86e-09` |
| $C_7^2$ | 43 | 10 (12) | `10.25928283` | `10.25928283` | `3.203012` | `0.932076` | `Solved` | `2.33e-11` | `1.16e-09` | `9.12e-10` |
| $C_7^3$ | 423 | 20 (30) | `35.12730702` | `35.12730709` | `3.275028` | `0.961936` | `Solved` | `2.90e-10` | `1.64e-07` | `6.26e-08` |

*(Note: on $C_7^{\boxtimes 3}$ our exact `box + 3-pt RLT` optimum is `35.12730702`, slightly tighter than the `35.127881` figure quoted in Bucket 27.)*

- **Numerical ($d=4$ full 38-block solve via cross-checked `NT-IPM-BLAS3`, NOT direct `CLARABEL`):**
  - *Solver disclosure:* Direct `CLARABEL` (`faer`, 8 threads) exceeded a brisk budget on the full 38-block $C_7^{\boxtimes 4}$ SDP (`~90s/iter` due to sparse KKT fill-in on `60×60` / `svec = 1,830` dense Hessian blocks). We solved the full 38-block $C_7^{\boxtimes 4}$ SDP with a custom Mehrotra Nesterov–Todd primal-dual IPM (`nt_ipm_sdp.py`, Apple Accelerate `C_psd.T @ C_psd` + dense `3161×3161` Cholesky), cross-checked against `CLARABEL` on $C_5^{1,2}$ and $C_7^{1,2,3}$ (`diff = 8.1e-7` on $C_7^3$, `<= 1.4e-9` on $C_5^1, C_5^2, C_7^1, C_7^2$).
  - **Runtime & residuals (80 iters, `1,375.41s`, `status = MaxIterations` due to dual-residual stall near `mu ~ 4.5e-16`):**
    - Primal $\vartheta_3(C_7^{\boxtimes 4}) = 119.53667986$ (`3.306552 / dim`), `min_primal_psd_eig = -3.789e-16` (independently recomputed on `c7_4_x_star.npy`), `min_lin_rlt_slack = -2.875e-18`, `max_primal_res = 3.41e-13` (`rel_primal_res = 4.90e-14`).
    - Raw dual `119.53667901` (`rel_duality_gap = 7.17e-9`, `min_dual_psd_eig = -3.33e-13`, `min_dual_lin = +4.45e-16`, `max_dual_res = 6.28e-3`, `rel_dual_res = 7.97e-6`).
    - Conservative residual-adjusted dual upper bound (using $0 \le x_t \le x_0 \le \vartheta^4/N$): **`119.55573583`**.
  - **Saved primal point `c7_4_x_star.npy` & convex mix `z_330` independent checks (`script.py`):**
    - `2^4`-clique `V × C` (`34` rows): `x*` min slacks `+2.825e-3, +1.819e-1`; `z_330` min slacks `+2.803e-3, +1.884e-1`.
    - `2^4`-clique `C × C` (`35` distinct rows): `x*` min slack `+8.668e-3`; `z_330` min slack `+1.650e-2`.
    - Full 2401-pt Fourier check on `x*`: `min(X_hat) = +9.698e-6 >= 0`, `E[x^T K_Lov^4 x] = 119.53667986 = N*x[0]` (`diff = 0.0`), `E[(sum x)^2] = 14289.021047` vs `theta3^2 = 14289.017833` (`Var(sum x) = +0.0032`).
    - Lovász `B_0 \ {0}` quadratic check on `z_330`: `1.581349 << 6,016.894768` (RHS of $P_4(3.30)$).
- **Killed / Negative result:** At $d=4$, $\vartheta_3(C_7^{\boxtimes 4})$ climbs past $\rho = 3.30$ (`3.306552 > 3.30`), so the 3-point Terwilliger SDP does **not** certify $\Phi_4(3.30) < 1$ (leaving the Bucket 25/26 LP wall `1.000000` unbroken under the convex-mix / Booleanity equivalence).

## 2. Scaling Across $d = 1, 2, 3, 4$

| $d$ | $\vartheta_3(C_7^{\boxtimes d})$ | $\vartheta_3^{1/d}$ | $\vartheta(C_7)^d$ | Ratio $\vartheta_3/\vartheta^d$ | $(1-(3/7)^d)\vartheta^d$ LB | $(1 - \vartheta_3/\vartheta^d)/(3/7)^d$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | `3.00000000` | `3.000000` | `3.31766721` | `0.904250` | `1.895810` | `0.2234` |
| 2 | `10.25928283` | `3.203012` | `11.00691570` | `0.932076` | `8.985237` | `0.3698` |
| 3 | `35.12730702` | `3.275028` | `36.51728446` | `0.961936` | `33.642745` | `0.4835` |
| **4** | **`119.53667986`** | **`3.306552`** | **`121.15219321`** | **`0.986665`** | **`117.065010`** | **`0.3953`** |

*(Notice the normalized deficit $(1 - \vartheta_3/\vartheta^d)/(3/7)^d$ peaks at $d=3$ (`0.4835`) and drops to `0.3953` at $d=4$.)*

## 3. Files & Reproduction

- [`terwilliger_bd.py`](terwilliger_bd.py): Exact Young's orthogonal form $B_d$ Schur-Weyl reduction + direct `CLARABEL` solver with dual-eig/residual receipts.
- [`nt_ipm_sdp.py`](nt_ipm_sdp.py): Cross-checked Nesterov–Todd Mehrotra predictor-corrector BLAS3 IPM solver.
- [`c7_4_x_star.npy`](c7_4_x_star.npy): Saved optimal `3,161`-dim primal vector for $C_7^{\boxtimes 4}$.
- [`script.py`](script.py): Re-runs direct `CLARABEL` calibration (`C_5^{1,2}, C_7^{1,2,3}`), `C_7^2` deterministic-sum test, `d=4, M=108` witness check, and full independent verification of `c7_4_x_star.npy`, writing [`output.json`](output.json).

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
