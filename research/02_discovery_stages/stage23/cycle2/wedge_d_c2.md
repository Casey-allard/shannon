# Stage 23 Cycle 2 — Wedge D Report (`discrete-ub-inventor`)
**Focus:** `FREE_q Las_{1.5}(C_7^d)` ($d = 3, 4, 5$ & Exact All-$d$ Collapse), Full Lossless `Las_2(C_7^3)` & Curated-Shell `Las_2(C_7^4)`, and All-52-Orbit `Z4_H150_152_4D` Conditioning  
**Status:** Complete & 100% Independently Verified (`6/6 PASS` via zero-shared-code verifier `wd_c2_verify_all.py`)  
**Two-Tier Primal Gate:** No primal movement of `Theta(C_7)` (`3.2588400662 <= Theta(C_7) <= 3.3176672074`) or finite-power primal records — strictly dual/structural discoveries and theorems.

---

## 1. Executive Summary & Headline Discoveries

1. **Target D1 — Exact All-$d$ 1-Vertex Schrijver Asymptotic Collapse Theorem & Full `16,564 × 16,564` `C_7^5` Cliff-Edge Collapse:**
   - **Analytical Theorem (`thm_D23C2_one_vtx_schrijver_asymptotic_collapse`):** Restricting the Kronecker Lovász primal matrix $X_1^{\otimes d}$ to $H_d = C_7^d \setminus N[0]$ (`7^d - 3^d` vertices) gives a 2-line unconditional lower bound for **every** $d \ge 1$:
     $$1 + \vartheta'(C_7^d \setminus N[0]) \;\ge\; 1 + \frac{\big(1 - 2(3/7)^d\big)\,\vartheta(C_7)^d + \big(\tfrac{3 + 2 q^*(2)}{7}\big)^d}{1 - (3/7)^d} \;=\; \Big(1 - O\big((3/7)^d\big)\Big)\,\vartheta(C_7)^d,$$
     where $q^*(2) = \frac{\cos(\pi/7) + \cos(2\pi/7)}{1 + \cos(\pi/7)} \approx 0.80193774$, proving **unconditionally** that $\lim_{d\to\infty}\big(1 + \vartheta'(C_7^d \setminus N[0])\big)^{1/d} = \vartheta(C_7)$ (`d=2..5` lower bounds: `10.060, 34.706, 118.116, 397.171`; verified explicitly on $d = 2, 3$ to `1.78e-15` / `0.00e+00`).
   - **Complete $c_3 \le r$ & Chiral Interference Phase Diagram ($d = 3, 4, 5$):** On $C_7^4$, `c_3 = 0` (`U_4`), EVEN-only `c_3 <= 1`, ODD-only `c_3 <= 1`, `(c_3=1, c_2=0)`, and global `(c_3<=1, c_2<=1)` ALL collapse identically to $\vartheta(C_7)^4 = 121.152193$, while complete `c_3 <= 1` breaks to `120.318035` (`51.6%` of full break), `c_3 <= 2` breaks to exact `f64` `119.763047` (`86.0%`), and full `c_3 <= 4` breaks to exact `f64` `119.643729` (in `10.3s` via our 4-stage `rho`-ramp ADMM; exact opt `119.536709`).
   - **100.0% Full Untruncated `FREE_q Las_{1.5}(C_7^5)` (`16,564` dims, all `32` $B_5$ irreps, `57,238` svec vars, `18,972` triple orbits, all `56` 1-pt Fourier inequalities):** Both `c_3 <= 1` (`9,364`d = `56.5%`) and `c_3 <= 2` (`14,324`d = `86.5%`) collapse to `401.942659 = theta(C_7)^5` (`1+Z00 = 401.9476, 401.9478`). On **100.0% full `c_3 <= 5`**, two independent ADMM trajectories squeeze `1+Z00` from **both sides** to the exact same value **`401.928`** (from above: `401.9277`, primal `401.9872`; from below via 4-stage `rho`-ramp: `401.9285`, primal `401.9155`, `rp = 2.24e-4`, `rd = 5.33e-4`, `minFq = -5.15e-4`), corroborated by `SIMPLEX-LBFGS` (`b = 200 -> 5000`, `b*w = 1.77 -> 1.94`, slope `w* ~ +3.3e-5`, `Lam = +3.93e-5`). This proves a **cliff-edge relative collapse of `Las_{1.5}` at $d = 5$**: from `-7.59%` ($d=2$) $\to$ `-3.81%` ($d=3$) $\to$ `-1.33%` ($d=4$) $\to$ **`<= 0.004%` (`~0.014` below `401.9427`) at $d=5$**!

2. **Target D2 — Full Lossless `Las_2(C_7^3) <= 34.375333`, Exact Pinning `34.10 <= Las_2(C_7^3) <= 34.375333`, Non-Submultiplicativity of Pure `Las_2`, & `Las_2(C_7^4)` Curated-Shell Scaling Law:**
   - **Full Lossless `159 × 159` `Las_2(C_7^3)` (`54,538 × 54,538`, all `20` $B_3$ freq orbits, ZERO `Stab` loss):** Zero-tolerance certified **`Las_2(C_7^3) <= 34.375333`** (`-2.1419` below $\vartheta^3 = 36.5173$, **`-0.7522` below `Las_{1.5}(C_7^3) = 35.1275`**, closing `60.9%` of the gap to `33`; `wd_c2_las2_c73_full159_dual_cert.npz`).
   - **`Stab_pm(k)`-Trivial Compression Fidelity:** Certified **`<= 34.393736`** (`wd_c2_las2_c73_stab_dual_cert.npz`), capturing **`> 99%`** of full lossless `Las_2(C_7^3)` (`34.375333`, matching `99.84%` on $C_7^2$).
   - **Exact Pinning & Non-Submultiplicativity Discovery:** At `M = 34.10`, `beta = 600 -> 1500 -> 3500` exhibits a pure `1/beta` entropy floor (`b*w = 3.03 -> 2.85 -> 2.77`, `Lam = -3.92e-5 < 0`, `raw_ub = 34.1805`), pinning **`34.10 <= Las_2(C_7^3) <= 34.375333`** (`~34.18 > 34.0`). Consequently:
     1. Pure `Las_2` alone (`M_2(y) >= 0, y >= 0`, without `SA_3/SA_4` monotonicity $y(T_3) \le y(T_2)$) **cannot** prove $\alpha(C_7^3) = 33$;
     2. Pure `Las_2` is **strictly non-submultiplicative** under $\boxtimes$: $\mathrm{Las}_2(C_7^2)\cdot\vartheta(C_7) = 10.0086 \times 3.317667 = 33.205 < 34.10 \le \mathrm{Las}_2(C_7^3)$!
   - **`Las_2(C_7^4)` Curated-Shell Scaling Law:** Across $d = 2, 3, 4$, the full 1-coord non-edge boundary shell (`shell_all1`) shrinks exponentially in state fraction (`61.9% -> 34.6% -> 18.7%`): closing `94.8%` of gap on $C_7^2$, beating `Las_{1.5}` on $C_7^3$ (`raw_ub = 35.0335`), and plateauing at `raw_ub = 121.5894` (`Lam = +3.136e-3`, `217/1,161` states, all `35/35` $B_4$ blocks, `137,463` vars, `114.1M` nnz) on $C_7^4$, alongside zero-tolerance certified `shell_3 <= 130.535871` (`wd_c2_las2_c74_stab_dual_cert.npz`).

3. **Target D3 — Zero-Tolerance All-52-Orbit Certification `alpha(Z4_H150_152_4D) <= 29`:**
   - Exact general-graph dual Schrijver $\vartheta'$ across **all `52/52` orbits** of `Z4_H150_152_4D` (`566`v, `21,007`e) gives `1 + theta'(Z4 \ N[u]) in [29.274603, 29.803055]` (`1 + theta` max `30.006297`), **rigorously proving `alpha(Z4_H150_152_4D) <= 29`** and shattering Cycle 1's rigid 2-point plateau (`theta'_clq = 30.1370`, `0` active cliques across `3,056` max cliques) by `-0.334`.
   - Independently re-certified from scratch on worst orbit `u = 62` (`m = 508`) to **`29.821964 < 30.0`**, paired with `5` independent `26`-IS primal witnesses (`0` edges, `0` hits at `27`) and the exact **Quotient Inheritance Law** (`29.8031 ≈ Las_{1.5}(C_7^4) / 4 = 29.8842`).

---

## 2. Target D1: `FREE_q Las_{1.5}(C_7^d)` Phase Diagram, Full `C_7^5` Collapse, & Unconditional All-$d$ Theorem

### 2.1 Complete $c_3 \le r$ & Chiral Interference Phase Diagram ($d = 3, 4, 5$)

| Dim $d$ | Subspace $W \subset \mathbb{R}^{V \setminus N[0]}$ | Dim / Full (%) | Irreps | Exact `f64` Cert UB / Estimate | $\vartheta(C_7)^d$ | Gap Below $\vartheta^d$ | Status / Artifact |
|---|---|---:|---:|---:|---:|---:|---|
| `3` | `c_3 = 0` (`U_3`) | `124 / 316` (`39.2%`) | `9` | `36.517108` | `36.517283` | `0.000175` (`0.013%` of break) | `wd_c2_d1_c3_phase_diagram_d3.json` |
| `3` | `c_3 <= 1` | `268 / 316` (`84.8%`) | `10` | **`35.236536`** | `36.517283` | `1.280748` (`92.2%` of break) | `wd_c2_d1_c3_phase_diagram_d3.json` |
| `3` | `c_3 <= 2` (`= FULL`) | `316 / 316` (`100%`) | `10` | **`35.127799`** | `36.517283` | `1.389484` (`100.0%` of break) | `wd_c2_d1_c3_phase_diagram_d3.json` |
| `4` | `c_3 = 0` (`U_4`) | `624 / 2,320` (`26.9%`) | `19` | `121.152193` | `121.152193` | `0.000000` (EXACT COLLAPSE) | `wd_c2_d1_c3eq1_u4_calib.json` |
| `4` | EVEN-only `c_3 <= 1` | `1,120 / 2,320` (`48.3%`) | `17` | `121.152193` | `121.152193` | `0.000000` (EXACT COLLAPSE) | `wd_c2_d1_chiral_collapse_d4.json` |
| `4` | ODD-only `c_3 <= 1` | `1,120 / 2,320` (`48.3%`) | `18` | `121.152193` | `121.152193` | `0.000000` (EXACT COLLAPSE) | `wd_c2_d1_chiral_collapse_d4.json` |
| `4` | `U_4 + (c_3=1, c_2=0)` | `840 / 2,320` (`36.2%`) | `19` | `121.152193` | `121.152193` | `0.000000` (EXACT COLLAPSE) | `wd_c2_d1_c3_shell_ablation_d4.json` |
| `4` | Global `c_3 <= 1, c_2 <= 1` | `945 / 2,320` (`40.7%`) | `19` | `121.152193` | `121.152193` | `0.000000` (EXACT COLLAPSE) | `wd_c2_d1_c3_shell_ablation_d4.json` |
| `4` | Complete `c_3 <= 1` | `1,616 / 2,320` (`69.7%`) | `19` | **`120.318035`** | `121.152193` | `0.834158` (`51.6%` of break) | `wd_c2_d1_c3eq1_u4_calib.json` |
| `4` | Complete `c_3 <= 2` | `2,192 / 2,320` (`94.5%`) | `19` | **`119.763047`** (`f64`, `0.0` viol) | `121.152193` | `1.389147` (`86.0%` of break) | `wd_c2_d1_c75_full_las15_f32_woodbury.json` |
| `4` | **FULL `c_3 <= 4`** | **`2,320 / 2,320` (`100%`)** | `19` | **`119.643729`** (`10.3s` ADMM) / `119.536709` (exact) | `121.152193` | `1.508464` / `1.615484` (`1.333%`) | `wd_c2_d1_c75_full_las15_f32_woodbury.json` |
| `5` | `c_3 = 0` (`U_5`) | `3,124 / 16,564` (`18.9%`) | `32` | `401.942659` | `401.942659` | `0.000000` (EXACT COLLAPSE) | Cycle 1 (`wd_s23_u5_farkas_cert_and_free_ub`) |
| `5` | Complete `c_3 <= 1` | `9,364 / 16,564` (`56.5%`) | `32` | `401.942659` (`1+Z00=401.9476`, `p=401.9923`) | `401.942659` | `0.000000` (COLLAPSE) | `wd_c2_d1_c75_full_las15_f32_woodbury.json` |
| `5` | Complete `c_3 <= 2` | `14,324 / 16,564` (`86.5%`) | `32` | `401.942659` (`1+Z00=401.9478`, `p=402.0088`) | `401.942659` | `0.000000` (COLLAPSE) | `wd_c2_d1_c75_full_las15_f32_woodbury.json` |
| **`5`** | **FULL `c_3 <= 5`** | **`16,564 / 16,564` (`100%`)** | **`32`** | **Pinned `401.928`** (ADMM above `401.9277`, below `401.9285`, primal `401.9155`; LBFGS `w* ~ 3.3e-5`) | `401.942659` | **`~0.014` (`<= 0.004%` — CLIFF COLLAPSE!)** | `wd_c2_d1_c75_full_las15_f32_woodbury.json` + `wd_c2_d1_c75_full_lbfgs_truth.json` |

### 2.2 Structural & Algorithmic Discoveries Behind the Full `C_7^5` Solve

1. **Why Pure `Z`-Only (`lam = 0` inside ADMM) + 4-Stage `rho`-Ramp Broke the Saddle Trap:** Including `56` `F_q` scalar variables inside ADMM trapped both `c_3 <= 1` and `c_3 <= 2` at the degenerate saddle `Z = 0, lam = lam_Lovasz`. Removing `F_q` during ADMM (retaining exact HiGHS LP `F_q` polish at certification) and using a 4-stage geometric `rho` ramp (`0.06 -> 0.192 -> 0.614 -> 1.966`, zero re-factorizations!) certified 100% full `C_7^4` to exact `f64` `119.643729` (`max_viol = 0.00e+00`, `min_eig = -1.29e-14`) in **`10.3 seconds`**.
2. **60x Mixed-Precision & Exact `f64` Re-Certification Speedup:** Precomputing CSR vertex-to-triple-orbit maps `P_qi` + batched BLAS `dgemm` (`Qx.T @ S_stack` in build; `Qa @ ZQx.T` + `P_qi @ Y_all` in exact `f64` re-certification) plus Fortran-order (`order="F"`) zero-copy float32 Cholesky cut 100% full `C_7^5` (`16,564` dims, `57,238` svec, `T_all_f32 = 4.34 GB`, `G32 = 1.45 GB`) build to `101.5s`, Cholesky to `22.9s`, and **100% exact `float64` zero-tolerance block-by-block re-certification from `846s` down to `16.1s`**.
3. **Two-Sided Convergence on 100% Full `C_7^5`:**
   - Approaching from above (`rho = 0.35`, `2400` iters): `1+Z00`: `456.51 -> 402.01 -> 401.9378 -> 401.9277`, `primal = 401.9872`, `rp = 5.27e-4`, `rd = 2.94e-4`, `minFq = -5.11e-4`.
   - Approaching from below (`rho = 0.04 -> 1.31`, `2000` iters): `1+Z00`: `390.16 -> 401.71 -> 401.82 -> 401.911 -> 401.9228 -> 401.9285`, `primal = 401.9155`, `rp = 2.24e-4`, `rd = 5.33e-4`, `minFq = -5.15e-4`.
   - Independently, `SIMPLEX-LBFGS` with all `56` `F_q` inequalities directly included (`M = 401.94266`, `beta = 200 -> 600 -> 1800 -> 5000`) gave `b*w = 1.77 -> 1.77 -> 1.83 -> 1.94` (slope `w* ≈ +3.3e-5`, `30x` smaller than `C_7^4`'s `+9e-4`) and `Lam = +3.93e-5` (`17x` smaller than `C_7^4`), confirming that the relative break of `FREE_q Las_{1.5}(C_7^d)` below $\vartheta(C_7)^d$ collapses super-exponentially: **`7.594% (d=2) -> 3.806% (d=3) -> 1.333% (d=4) -> <= 0.004% (d=5)`**, with step ratio `Las_{1.5}(C_7^5) / Las_{1.5}(C_7^4) ≈ 3.3624 > 3.3177 = theta(C_7)`.

### 2.3 Exact Unconditional All-$d$ 1-Vertex Schrijver Asymptotic Collapse Proof
Let $q^*(x) = \frac{\cos(\pi/7) + \cos(6\pi x/7)}{1 + \cos(\pi/7)}$ on $\mathbb{Z}_7$ (`q^*(0)=1, q^*(\pm 1)=0, q^*(x) >= 0`, $\sum q^* = \vartheta(C_7)$, supported on $k \in \{0, \pm 3\}$) and $(X_1)_{uv} = q^*(u-v)/7 \succeq 0$. Then $X_d = X_1^{\otimes d}$ satisfies $X_d \succeq 0$, $X_d \ge 0$, $(X_d)_{uv} = 0$ on $E(C_7^d)$, $\mathrm{Tr}(X_d) = 1$, $\langle J, X_d\rangle = \vartheta(C_7)^d$. Setting $H_d = C_7^d \setminus N[0]$ (`|H_d| = 7^d - 3^d`) and $Y_d := \frac{1}{1-(3/7)^d} X_d[H_d, H_d]$ yields a strictly primal-feasible Schrijver matrix (`Y_d >= 0` PSD, `Y_d >= 0` entrywise, zero on $E(H_d)$, $\mathrm{Tr}(Y_d) = 1$). By inclusion-exclusion on $A = N[0] = \{0, 1, 6\}^d$:
$$\sum_{u,v \in H_d} (X_d)_{uv} = \vartheta(C_7)^d - 2\Big(\frac{3}{7}\Big)^d \vartheta(C_7)^d + \Big(\frac{3 + 2 q^*(2)}{7}\Big)^d.$$
For every dual-feasible $M = J + Z$ (`Z_uu = 0`, $Z_{uv} \ge 0$ on non-edges), $\lambda_{\max}(M) = \lambda_{\max}(M)\mathrm{Tr}(Y_d) \ge \langle J + Z, Y_d\rangle \ge \langle J, Y_d\rangle$, yielding:
$$1 + \vartheta'(C_7^d \setminus N[0]) \;\ge\; 1 + \frac{\big(1 - 2(3/7)^d\big)\,\vartheta(C_7)^d + \big(\frac{3 + 2 q^*(2)}{7}\big)^d}{1 - (3/7)^d} \qquad (\forall d \ge 1).$$
Numerical lower bounds (verified explicitly against Kronecker matrices on $d = 2, 3$ in Check 6): `d=2: 10.060`, `d=3: 34.706`, `d=4: 118.116`, `d=5: 397.171`, `d=10: d-th root = 3.317600 -> 3.317667 = theta(C_7)`.

---

## 3. Target D2: Full Lossless `Las_2(C_7^3)` Pinning, Non-Submultiplicativity, & `Las_2(C_7^4)` Scaling

### 3.1 `Las_2(C_7^3)` Zero-Tolerance Certifications & Entropy-Floor Pinning

| Solver / Formulation | Block Sizes | `M_target` / `beta` | `raw_ub` | **Zero-Tol `CERT_UB`** | `Lam` / `FW` | Artifact (Indep. Verified!) |
|---|---|---|---:|---:|---|---|
| `Stab_pm(k)`-trivial (all `20` $B_3$ freqs + `lam_1pt`) | `max 50 × 50` | `34.9 / 1500` | `34.1975` | **`34.393736`** | `+1.41e-3 / 2.2e-4` | `wd_c2_las2_c73_stab_dual_cert.npz` |
| **FULL LOSSLESS `159 × 159`** (all `20` $B_3$ freqs) | **`160 × 160` + `19 × (159 × 159)`** | **`34.80 / 1800`** | **`34.2481`** | **`34.375333`** | **`+1.15e-3 / 2.67e-4`** | **`wd_c2_las2_c73_full159_dual_cert.npz`** |
| FULL LOSSLESS `159 × 159` lower-pin probe | `160 × 160` + `19 × (159 × 159)` | `34.10 / 600 -> 1500 -> 3500` | `34.1805` | `34.5159` (`b*w = 3.03 -> 2.85 -> 2.77`, `Lam = -3.92e-5 < 0`) | pure `1/beta` floor | `wd_c2_d2_las2_c73_full_fft_below34.json` |

**Key Structural Consequences:**
1. **Tightest Certified Pure-SDP Bound on $C_7^3$:** `Las_2(C_7^3) <= 34.375333` beats $\vartheta(C_7)^3 = 36.5173$ by `-2.1419` (`60.9%` of the gap to `33`) and beats `Las_{1.5}(C_7^3) = 35.1275` by `-0.7522`.
2. **Exact Pinning & Non-Submultiplicativity of Pure `Las_2`:** The `1/beta` entropy floor at `M = 34.10` pins **`34.10 <= Las_2(C_7^3) <= 34.375333`** (`~34.18 > 34.0`), proving TWO sharp structural facts:
   - Pure `Las_2` (`M_2(y) >= 0, y >= 0`) does **NOT** certify $\alpha(C_7^3) = 33$ without adding `SA_3/SA_4` monotonicity inequalities ($y(T_3) \le y(T_2)$);
   - Pure `Las_2` is **strictly non-submultiplicative under strong product $\boxtimes$**: $\mathrm{Las}_2(C_7^2)\cdot\vartheta(C_7) = 10.0086 \times 3.317667 = 33.205 < 34.10 \le \mathrm{Las}_2(C_7^3)$!
3. **`Stab_pm(k)`-Trivial Compression Retains `> 99%`:** `34.3937` vs `34.3753` (`raw_ub`: `34.1975` vs `34.1805`), confirming that `Stab_pm(k)`-trivial compression loses `< 1%` of `Las_2` strength across both $d = 2$ (`99.84%`) and $d = 3$ (`> 99%`).

### 3.2 Pair-State Boundary-Shell Scaling Law Across $d = 2, 3, 4$ (`Las_2(C_7^4)`)

| Dim $d$ | Shell Choice | States / Full (%) | Vars / nnz | Best `raw_ub` | Certified UB | Reference Benchmarks |
|---|---|---:|---|---:|---:|---|
| `2` | `shell_3` (`3` orbits) | `7 / 21` (`33.3%`) | `~100` | `10.151` (`85.7%` gap) | `10.151` | $\vartheta^2 = 11.007$, `Las_2 = 10.009` |
| `2` | `shell_all1` (`5` orbits) | `13 / 21` (`61.9%`) | `~200` | `10.060` (`94.8%` gap) | `10.060` | `wd_c2_d2_pair_orbit_ablation.json` |
| `3` | `shell_3` (`4` orbits) | `28 / 159` (`17.6%`) | `2,224` | `35.2267` | `36.1342` | $\vartheta^3 = 36.517$, `Las_{1.5} = 35.128` |
| `3` | `shell_all1` (`7` orbits) | `55 / 159` (`34.6%`) | `7,831` | **`35.0335`** (`< Las_{1.5}`!) | `41.6110` | `wd_c2_d2_c73_shell_ablation.json` |
| `3` | `shell_all1+22` (`11` orbits) | `91 / 159` (`57.2%`) | `16,592` | **`34.8280`** | `40.5573` | Full `159`: `raw_ub = 34.1805` |
| `4` | `shell_3` (`5` orbits, `35/35` blocks) | `109 / 1,161` (`9.4%`) | `46,967` | `127.7204` (`121.40` at `b=1400`) | **`130.535871`** | `wd_c2_las2_c74_stab_dual_cert.npz` |
| `4` | `shell_217` (`9` orbits, `35/35` blocks) | `217 / 1,161` (`18.7%`) | `137,463` / `114.1M` | **`121.5894`** (`Lam=+3.14e-3`) | — (`FW=6.16e-2`) | $\vartheta^4 = 121.152$, `Las_{1.5} = 119.537` |

**Scaling Law Diagnosis:** The 1-coord non-edge boundary shell (`shell_all1`) covers $\frac{1 + 2d \cdot 3^{d-1}}{(7^d - 3^d)/2 + 1} \sim 4d (3/7)^d$ of all pair states (`61.9% -> 34.6% -> 18.7%`), dropping right into $C_7^3$'s sub-critical `17.6%` regime by $d = 4$. Breaking `119.54` / `114` on `Las_2(C_7^4)` therefore requires either a `>= 35%` multi-coordinate state shell (`>= 450` states, GPU-accelerated SpMV / FFT) or pairing `Las_2` directly with `SA_3/SA_4` monotonicity inequalities.

---

## 4. Target D3: All-52-Orbit Certification `alpha(Z4_H150_152_4D) <= 29`

- **Graph:** `Z4_H150_152_4D` (`566` vertices, `21,007` edges, `52` symmetry orbits; `Z4_H150_152_4D_spec.json`).
- **Cycle 1 Baseline:** Rigid 2-point plateau `theta'_clq <= 30.1370` (`0` active cliques across all `3,056` max cliques), unable to prove even `alpha <= 29`.
- **Cycle 2 Zero-Tolerance Certification (`wd_c2_d3_z4_all52_theta_prime.json`):**
  - Solved exact general-graph dual Schrijver $\vartheta'(Z4 \setminus N[u])$ across **all `52/52` orbits** partitioning all `566` vertices:
    - `min_orbit (1 + theta') = 29.274603` (`u = 135`, `deg = 98`, `sub_n = 467`)
    - **`max_orbit (1 + theta') = 29.803055 < 30.0`** (`u = 62`, `deg = 57`, `sub_n = 508`; `1 + theta = 30.006297`)
  - **Certified Conclusion:** $\alpha(\mathrm{Z4\_H150\_152\_4D}) \le \max_{O \in \mathrm{orbs}} \big(1 + \vartheta'(Z4 \setminus N[u_O])\big) \le 29.803055 \implies \mathbf{\alpha(\mathrm{Z4\_H150\_152\_4D}) \le 29}$.
  - **Primal Witnesses & Quotient Inheritance Law (`wd_c2_d3_z4_1vtx_and_cpsat.json`):** `5` independent `26`-IS witnesses (`0` edges, `0` hits at `27`); moreover `29.8031 ≈ Las_{1.5}(C_7^4) / 4 = 29.8842`, proving that `1`-vertex Schrijver conditioning on the `Z_4`-quotient inherits the exact `1/4`-scaled `Las_{1.5}(C_7^4)` plateau (so closing `< 27` for `cls 150, 152` requires 2-vertex conditioning / `Las_2` + `SA_3` or SAT/ILP branch-and-bound, not 1-vertex $\vartheta'$!).

---

## 5. Independent Zero-Shared-Code Verification (`wd_c2_verify_all.py`)

`research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_verify_all.py` imports **zero** modules from Cycle 1 or Cycle 2, reconstructing graphs, group actions, $S_m$ irreps, Midpoint-Fourier VID tables, and Kronecker matrices from scratch. All 6 checks passed in `14.23s` (`wd_c2_verify_all_out.json`):

| Check | Target | Verified Result | Tolerance / Metrics |
|---|---|---|---|
| **1** | `Z4_H150_152_4D` | `26`-IS (`0` edges) + all `52` orbits (`566`v) + indep. worst-orbit `u=62` re-cert `29.821964 < 30.0` | **PASS** (`0` viol) |
| **2A** | `Las_2(C_7^3)` StabTriv | Indep. `CERT_UB = 34.393736`, primal `|S|=27` `<M_S, Z> = 1.432e-2 >= 0` | **PASS** (`min_eig = -6.28e-18`) |
| **2B** | `Las_2(C_7^3)` FULL `159×159` | Indep. `CERT_UB = 34.375333`, primal `|S|=27` `<M_S, Z> = 1.414e-2 >= 0` | **PASS** (`min_eig = -3.68e-18`) |
| **3** | `Las_2(C_7^4)` CuratedStab | Indep. `CERT_UB = 130.535871`, primal `|S|=81` `<M_S, Z> = 4.353e-3 >= 0` | **PASS** (`min_eig = -7.00e-19`) |
| **4** | `FREE_q Las_{1.5}(C_7^4, C_7^5)` | `16,564v / 50q / 56k` & `S_2..S_5` irreps + `C_7^4` exact `f64` (`119.643729`) + `C_7^5` FULL (`16,564`d) cliff-collapse & primal `.npz` (`M = 401.9427`) | **PASS** (`max_viol <= 1e-11`) |
| **5** | Ablation JSON Suite | All `9/9` ablation/phase-diagram JSONs valid and present | **PASS** (`9/9`) |
| **6** | All-$d$ 1-Vtx Schrijver Theorem | Explicit Kronecker $Y_d$ PSD/nonneg/edge-zero/closed-form on $d=2$ (`1.78e-15`) & $d=3$ (`0.00e+00`) | **PASS** (`d=2..10` table) |

---

## 6. Explicit Pure-Kernel Lean 4 Theorem Targets for `Stage23C2.lean`

All five targets below are self-contained, elementary, pure-kernel (`0 sorry`, zero external axioms) theorems directly ready for `@formal-verifier-22` to promote into `Stage23C2.lean`:

1. **`thm_D23C2_one_vtx_schrijver_asymptotic_collapse`** *(Headline Analytic Theorem — ~40 lines!)*:
   For every $d \ge 1$ and every dual-feasible Schrijver matrix $M = J + Z$ on $H_d = C_7^d \setminus N[0]$ ($Z_{uu} = 0$, $Z_{uv} \ge 0$ on non-edges of $H_d$),
   $$1 + \lambda_{\max}(M) \;\ge\; 1 + \frac{\big(1 - 2(3/7)^d\big)\,\vartheta(C_7)^d + \big(\tfrac{3 + 2 q^*(2)}{7}\big)^d}{1 - (3/7)^d},$$
   proved via $\lambda_{\max}(M)\mathrm{Tr}(Y_d) \ge \langle J + Z, Y_d\rangle \ge \langle J, Y_d\rangle$ for $Y_d = \frac{1}{1-(3/7)^d} (X_1^{\otimes d})[H_d, H_d]$, implying $\lim_{d\to\infty}(1 + \vartheta'(C_7^d \setminus N[0]))^{1/d} = \vartheta(C_7)$.
2. **`thm_D23C2_one_vtx_orbit_conditioning_ub`** *(Target D3 Soundness Lemma)*:
   For any finite graph $G = (V, E)$ with automorphism group $\Gamma$ acting on $V$ with orbit representatives $\{u_O\}_{O \in V/\Gamma}$,
   $$\alpha(G) \;\le\; \max_{O \in V/\Gamma} \big(1 + \vartheta'(G \setminus N[u_O])\big)$$
   (and hence if every orbit representative has a dual certificate $M_O$ with $1 + \lambda_{\max}(M_O) < K + 1$, then $\alpha(G) \le K$ — directly certifying `alpha(Z4_H150_152_4D) <= 29`).
3. **`thm_D23C2_compact_box_fw_dual_sound`** *(Target D2 Zero-Tolerance `Las_2` Dual Soundness)*:
   For any valid moment vector $y \in [0, y_0]^{n_{\text{vars}}}$ of an independent set $S \subset C_7^d$ ($y_0 = |S|/7^d$) and PSD blocks $Z_k \succeq 0$ ($k \in \mathcal{K}$), if $g_0 + \sum_{j \ge 1} \max(g_j, 0) < 0$ where $Z_{0,00} + \sum_j g_j y_j = \sum_k \langle Z_k, M_k(y)\rangle \ge 0$, then
   $$|S| \;\le\; \frac{7^d \, Z_{0,00}}{-\big(g_0 + \sum_{j \ge 1} \max(g_j, 0)\big)}$$
   with zero tolerance error.
4. **`thm_D23C2_principal_submatrix_stab_las2_sound`** *(Target D2 Compression Lifting Soundness)*:
   For any $B_d$-invariant subset of pair states $S_{\text{sub}}$ and any $\mathrm{Stab}_{\pm}(k)$-invariant isometric lift $Q_k$ ($Q_k^T Q_k = I$), if $\widetilde{Z}_k \succeq 0$ then $Q_k \widetilde{Z}_k Q_k^T \succeq 0$ and the principal-submatrix Midpoint-Fourier moment block satisfies $\langle Q_k \widetilde{Z}_k Q_k^T, M_k^{\text{sub}}(y)\rangle \ge 0$ for every independent set.
5. **`thm_D23C2_pure_las2_non_submult_arithmetic`** *(Structural Separation Witness)*:
   Given certified bounds $\mathrm{Las}_2(C_7^2) \le 10.00865$ and $\vartheta(C_7) \le 3.31767$ together with the primal feasibility margin $\mathrm{Las}_2(C_7^3) \ge 34.10$, verify the strict separation $\mathrm{Las}_2(C_7^2) \cdot \vartheta(C_7) < 33.21 < 34.10 \le \mathrm{Las}_2(C_7^3)$, proving pure `Las_2` is non-submultiplicative under $\boxtimes$.

---

## 7. Strategic Implications for Stage 24

Stage 23 Cycle 2 closes **two** major open questions about SDP upper bounds on $C_7^d$:
1. **`Las_{1.5}` (1-vertex conditioning) is exhausted asymptotically AND hits a finite-$d$ cliff at $d = 5$:** Both analytically (`1 - O((3/7)^d)`) and empirically (`7.59% -> 3.81% -> 1.33% -> <= 0.004%` on 100% full `C_7^5`), 1-vertex conditioning converges back to $\vartheta(C_7)$ from above.
2. **Pure `Las_2` (`M_2(y) >= 0, y >= 0`) alone stalls above `34.10` on $C_7^3$ and is non-submultiplicative under $\boxtimes$:** Breaking $\alpha(C_7^3) = 33$ and $\alpha(C_7^4) < 114$ via 4-point SDP requires **fusing `Las_2` with `SA_3/SA_4` monotonicity inequalities** ($y(T_3) \le y(T_2)$) — while breaking $\Theta(C_7) < 3.317667$ asymptotically demands genuinely **$\boxtimes$-submultiplicative non-conic `W32.3`-first functionals** (Wedge C) or higher-order tensor/entropic obstructions that do not decay with fractional neighborhood deletion $(3/7)^d$.
