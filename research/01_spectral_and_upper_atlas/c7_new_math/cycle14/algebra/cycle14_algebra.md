# Cycle 14 Algebra Report — Target A Lead: Boolean Convolution Origin of the Bimodal `w = 4, 5` Spike, `K_{\mathcal{P}_{\ge 1}}` Couplings, & Lee-Scheme `O(1/n)` Audit

**Verification script:** [`verify_cycle14_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/algebra/verify_cycle14_algebra.py) (`49.63s`, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Machine-readable results:** [`cycle14_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/algebra/cycle14_algebra_results.json)  
**Cross-checks:** `max_err = 1.22e-15` against [`probe_bimodal_wc2_and_pge1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/coder/probe_bimodal_wc2_and_pge1_results.json); gate harness `FULL_PASS (1.92s)` via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Plan & Charter:** [`CYCLE14_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/CYCLE14_PLAN.md), [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)

---

## 1. Executive Summary & `Rule #1` Audit

In Cycle 14 Target A, we determine the exact algebraic and Fourier-analytic mechanism behind the **bimodal `w = 4, 5` spectral spike** vs **`w = 1, 2` desert** discovered in Cycle 13, test quadratic operator bounds coupling $M_I(\beta) = \langle u_I, K_\beta u_I \rangle$, $K_{\mathcal{P}_{\ge 1}}$, $K_{\sigma}$, and $W_{c,3}/n$, and audit every surviving inequality under **`Rule #1`**, **`Chebyshev O(1/n)`**, and the mandatory **`C5^4_lin25` & `C5^6_lin125`** controls:

1. **Theorem A14.1 (Orthogonal-Array `t=2` Origin of the `w=1,2` Desert):** Near-optimal $C_7^n$ witnesses flatten 1D and 2D coordinate slices toward exact uniformity (`C7_p4(108)`: 1D `[15, 16]`, $L^2 = 0.245$ vs `15.43`; 2D `[1, 4]`, $L^2 = 0.496$ vs `2.20`; `C7_p5(367)`: 1D `[50, 55]`, $L^2 = 3.445$ vs `52.43`; 2D `[5, 10]`, $L^2 = 0.715$ vs `7.49`), crushing $w = 1, 2$ energy where $\Lambda$ is largest (`w12_desert`: `0.09148 -> 0.03103 -> 0.00910 -> 0.00445`, vs `0.16652` on `PROD_C7_sq^2`).
2. **Theorem A14.2 (Boolean Convolution & Phase-Locked Generation of `h_P(w=4,5)`):** Via the exact Boolean identity $(1 - 2c_{\mathrm{DC}}) f_{\neq 0} = \widehat{h_{\mathcal{N}}^2} + 2\widehat{h_{\mathcal{P}} h_{\mathcal{N}}} + \widehat{h_{\mathcal{P}}^2}$ (`recon_err <= 1.85e-13`), **`99%+` of $\mathcal{P}$ mass at `w=4,5` is generated directly by $\widehat{h_{\mathcal{N}}^2} + 2\widehat{h_{\mathcal{P}} h_{\mathcal{N}}}$**, dominated on `C7_p5` by `(4,4)`, `(4,5)`, `(5,5)` weight pairings of $h_{\mathcal{N}}$. Relative to Hermitian phase-randomized $|f_{\mathcal{N}}|$ controls (`5` seeds), the true `h_N` phases are **destructively locked at $\mathcal{P}(w=1)$ (`0.287x`)** and **constructively phase-locked at $\mathcal{P}(w=5)$ (`14.88x`), $\mathcal{N}(w=4)$ (`25.36x`), and $\mathcal{N}(w=5)$ (`17.94x`)**.
3. **Theorem A14.3 (`M_I(\beta)` Weight Damping, `C5^{2m}` `c_0 >= 1` Forcing, & Intensive `W_{c,3}/n` Pencils):** At $\beta = 0.5$, `M_I(0.5) - wh[0]` drops monotonically (`0.02720 -> 0.01817 -> 0.01202 -> 0.00635`) as OA balance pushes $\mathcal{P}$ into high weights ($0.5^4, 0.5^5$), with $\mathcal{P}_{\ge 1}$ supplying `92.4%` (`0.00587 / 0.00635`) on `C7_p5`. On `C5^4_lin25` and `C5^6_lin125`, `u^T K_{P>=1} u == 0`, `W_{c,3} == 0`, and `u^T K_{0.5} u == 1.0`, forcing $c_0 \ge 1$ in any `G1`-sound fixed pencil $K_{0.5} \preceq c_0 I + \alpha (W_{c,3}/n) + \gamma K_{\mathcal{P}_{\ge 1}}$. An unnormalized fixed $\alpha = -0.08654$ breaks `PROD_C7_sq^k` at `k = 23` (`n = 46`), while intensive `W_{c,3}/n` pencils (`int_I_Wc3n_KPge1`: `c0=1.00004, al=-0.71924, ga=2.54715`) hit an $O(1)$ floor (`~0.85` as $n \to \infty$) and even fail slightly out-of-sample on `C7_p5` (`min_eig = -0.001307`).
4. **Theorem A14.4 (Lee-Scheme LP Barrier under Bimodal + OA + `P>=1` + `Wc3/n` Constraints):** Adding `p(w=1,2) <= 0.005`, `||h_{P>=1}||^2/N >= 0.025`, `k_3/n >= 0.20`, and `w >= n-1` tail `>= 0.80` to the exact $\mathbb{Z}_7^n$ Lee-scheme LP (`n = 3..8`) leaves `wh0` unchanged at `0.95942 -> 0.96944 -> 0.97130 -> 0.97305 -> 0.97068` (`rate_ub -> 3.317667` as $O(1/n)$). **Linear 1-pair Delsarte/Lee constraints are blind to Boolean phase locking (`h_N^2` $\to$ `P(w=4,5)` vs `w=1,2`); `G4` remains `OPEN` (`3.317667`) under `Rule #1`.**

---

## 2. Orthogonal-Array (`t = 2`) Origin of the `w = 1, 2` Desert & `(c_0, c_1, c_2, c_3)` Profile

Why does `p_I(w)` vanish at `w = 1, 2` on optimal $C_7^n$ packings (`0.00445` on `C7_p5`), unlike product witnesses (`0.16652` on `PROD_C7_sq^2`)? Because `p_I(w)` is weighted by $\Lambda(c_0, c_1, c_2, 0) = \lambda_0^{c_0} \lambda_1^{c_1} \lambda_2^{c_2}$ where $(\lambda_0, \lambda_1, \lambda_2) = (2.109916, 1.692021, 0.753020)$. Low-weight $\mathcal{P}$ characters ($w = 1, 2$) measure **1D and 2D coordinate-slice deviations** and carry huge $\Lambda$ (`14.92..33.53` at $n=5$). Maximizing $|I|$ forces near-exact strength-2 orthogonal array balance:

| Witness | 1D Slice Range (Unif, $L^2$ Dev) | 2D Slice Range (Unif, $L^2$ Dev) | `w12_desert` | `w45_spike` |
| :--- | :--- | :--- | :--- | :--- |
| `C5^4_lin25(25)` | `[5, 5]` (`5.00`, `0.000`) | `[0, 5]` (`1.00`, `0.667`) | `0.00000` | `0.00000` |
| `C5^6_lin125(125)` | `[25, 25]` (`25.00`, `0.000`) | `[5, 5]` (`5.00`, `0.000`) | `0.00000` | `0.00000` |
| `C7_sq(10)` | `[1, 2]` (`1.43`, `0.245`) | `[0, 1]` (`0.20`, `0.162`) | `0.09148` | `0.00000` |
| `PROD_C7_sq^2(100)` | `[10, 20]` (`14.29`, `24.490`) | `[0, 10]` (`2.04`, `6.121`) | `0.16652` | `0.00550` |
| `C7_cube(33)` | `[4, 6]` (`4.71`, `0.299`) | `[0, 2]` (`0.67`, `0.424`) | `0.03103` | `0.00000` |
| `C7_p4(108)` | **`[15, 16]` (`15.43`, `0.245`)** | `[1, 4]` (`2.20`, `0.496`) | `0.00910` | `0.04412` |
| `C7_p5(367)` | `[50, 55]` (`52.43`, `3.445`) | **`[5, 10]` (`7.49`, `0.715`)** | **`0.00445`** | **`0.07007`** |

(`w12_desert` and `w45_spike` values from [`probe_bimodal_wc2_and_pge1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/coder/probe_bimodal_wc2_and_pge1_results.json); 1D/2D slice stats from [`cycle14_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle14/algebra/cycle14_algebra_results.json)).

On `C7_p5(367)`, top `|f|^2/(7^n N)` tuple concentration occurs inside `w = 4, 5` with `c_3 >= 1` (`(1,2,1,1): 0.115778`, `(1,3,0,1): 0.102975`, `(1,1,2,1): 0.096821`, `(0,2,1,2): 0.076109`, `(0,2,2,1): 0.073466`, `(0,1,2,2): 0.067956`), while in $\mathcal{P}$ (`c_3 = 0`), `w = 5` dominates via `(0,2,3,0): |f|^2=0.009528, p_I=0.011648`, `(0,1,4,0): |f|^2=0.014452, p_I=0.007862`, and `(0,0,5,0): |f|^2=0.013436, p_I=0.003253`.

---

## 3. Exact Boolean Convolution `f * f = 7^n f` & Phase Locking (`Theorem A14.2`)

Writing $1_I = h_{\mathrm{DC}} + h_{\mathcal{P}} + h_{\mathcal{N}}$ with $c_{\mathrm{DC}} = |I|/7^n$, the idempotency $1_I^2 = 1_I$ yields the exact Fourier-space decomposition on all non-zero frequencies:
$$(1 - 2c_{\mathrm{DC}}) f_{\neq 0} = \widehat{h_{\mathcal{N}}^2} + 2\widehat{h_{\mathcal{P}} h_{\mathcal{N}}} + \widehat{h_{\mathcal{P}}^2}$$
(`recon_err = 7.16e-15` on `C7_cube`, `3.18e-14` on `C7_p4`, `1.85e-13` on `C7_p5`). Projecting onto $f_{\mathcal{P}}(w)$ and comparing `||Pi_w(h_N^2)||^2` to `5` Hermitian phase-randomized `|f_N|` controls (`rand_NN_P_mean`, preserving exact magnitudes `|f_N(k)|` at every frequency $k \in \mathcal{N}$):

| Witness & `w` | `|f_P(w)|^2` | `Re<f_P, NN>` | `Re<f_P, 2PN>` | `Re<f_P, PP>` | True `|NN_P|^2` vs Rand (`ratio_P`) | True `|NN_N|^2` vs Rand (`ratio_N`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `C7_p4 w=1` | `0.000029` | `+0.000029` | `-0.000004` | `+0.000001` | `0.000041` (`0.040x`) | `0.000138` (`0.803x`) |
| `C7_p4 w=2` | `0.001703` | `+0.001452` | `+0.000120` | `-0.000022` | `0.001384` (`0.796x`) | `0.016806` (`5.814x`) |
| `C7_p4 w=3` | `0.018264` | `+0.015427` | `+0.001334` | `-0.000139` | `0.013445` (`2.315x`) | `0.229459` (`11.151x`) |
| `C7_p4 w=4` | `0.047976` | `+0.039452` | `+0.004239` | `-0.000032` | `0.032914` (`6.228x`) | `0.295909` (`9.355x`) |
| **`C7_p5 w=1`** | `0.000073` | `+0.000066` | `-0.000002` | `+0.000006` | `0.000060` (**`0.287x`**) | `0.000051` (`1.661x`) |
| **`C7_p5 w=2`** | `0.000255` | `+0.000233` | `+0.000023` | `-0.000012` | `0.000229` (**`0.739x`**) | `0.001608` (`5.032x`) |
| `C7_p5 w=3` | `0.001820` | `+0.001600` | `+0.000183` | `-0.000043` | `0.001449` (`1.733x`) | `0.036948` (`12.448x`) |
| **`C7_p5 w=4`** | `0.015948` | `+0.013694` | `+0.001614` | `-0.000058` | `0.011843` (**`5.204x`**) | `0.350549` (**`25.360x`**) |
| **`C7_p5 w=5`** | `0.040089` | `+0.034976` | `+0.003375` | `-0.000012` | `0.030598` (**`14.876x`**) | `0.266678` (**`17.938x`**) |

Decomposing $h_{\mathcal{N}} = \sum_{v=1}^5 h_{\mathcal{N}, v}$ on `C7_p5`, `NN_ip` into `P(w=4)` (`0.013694`) comes from `(4,5)=0.006570`, `(4,4)=0.003593`, `(5,5)=0.002144`, `(3,4)=0.000919`, `(3,5)=0.000387`, and into `P(w=5)` (`0.034976`) from `(4,5)=0.016082`, `(4,4)=0.010599`, `(5,5)=0.004974`, `(3,5)=0.001794`, `(3,4)=0.001458`. Thus **the bimodal `w = 4, 5` spike in $\mathcal{P}$ is not a generic combinatorial artifact of $|f_{\mathcal{N}}|$ alone — it is driven by coherent phase alignment in $(h_{\mathcal{N}, 4}, h_{\mathcal{N}, 5})$ that simultaneously cancels $\mathcal{P}(w=1)$ (`0.287x`) and amplifies $\mathcal{P}(w=5)$ (`14.88x`)**.

---

## 4. `M_I(\beta)`, `K_{\mathcal{P}_{\ge 1}}`, `C5^{2m}` Controls, & Intensive PSD Pencils (`Theorem A14.3`)

1. **`M_I(0.5)` Weight Damping & `K_{P>=1}` Concentration:** At $\beta = 0.5$, $M_I(0.5) = \hat{w}[0] + \sum_{w \ge 1} p_I(w) 0.5^w$:
   - `C7_sq`: `M_I(0.5) = 0.93572 = 0.90852 (DC) + 0.02720 (P)` (`85.0%` in $\mathcal{P}_{\ge 1}$: `0.02312`)
   - `C7_cube`: `M_I(0.5) = 0.92185 = 0.90368 (DC) + 0.01817 (P)` (`80.1%` in $\mathcal{P}_{\ge 1}$: `0.01455`)
   - `C7_p4`: `M_I(0.5) = 0.90346 = 0.89144 (DC) + 0.01202 (P)` (`85.8%` in $\mathcal{P}_{\ge 1}$: `0.01031`)
   - `C7_p5`: `M_I(0.5) = 0.91941 = 0.91307 (DC) + 0.00635 (P)` (**`92.4%` in $\mathcal{P}_{\ge 1}$: `0.00587`**)
   Vertex-space $K_{\mathcal{P}_{\ge 1}}$ collapses from `[0.03632, 0.74460]` (`C7_sq`) to `[0.02557, 0.26220]` (`C7_p5`) while $\cos(u_I, K_{\mathcal{P}_{\ge 1}} u_I)$ rises from `0.7317` (`C7_sq`) to `0.8809` (`C7_p5`), vs **`u^T K_{P>=1} u = 0.00000`, `cos = 0.0000`** on both `C5^4_lin25` and `C5^6_lin125`.

2. **Joint PSD Pencils $K_{0.5} \preceq c_0 I + \alpha (W_{c,3}/n) + \gamma K_{\mathcal{P}_{\ge 1}} + \eta K_{\sigma}$:**
   - **Mandatory `C5^{2m}` Constraint (`c_0 >= 1`):** On `C5^4_lin25` and `C5^6_lin125`, $W_{c,3} = 0$, $u_I^T K_{\mathcal{P}_{\ge 1}} u_I = 0$, $u_I^T K_{0.5} u_I = 1.0$, and $u_I^T K_\sigma u_I = (5/9)^m \to 0$ (`0.30864 -> 0.17147`). Hence any `G1`-sound fixed linear pencil in `(I, W_{c,3}/n, K_{P>=1}, K_sig)` requires $c_0 + \eta (5/9)^m \ge 1 \implies c_0 \ge 1$ as $m \to \infty$ (agreeing with `@inventor-packing` Thm P14-1).
   - **Unnormalized Pencil Failure:** Testing the unnormalized Cycle 14 coder fit `(c0=0.99355, alpha=-0.08654, gamma=0.0376)` on `PROD_C7_sq^k` breaks the upper bound analytically at **`k = 23` (`n = 46`)** because $k \cdot 0.39483$ grows extensively while $K_{0.5} \succeq 0$.
   - **Intensive `W_{c,3}/n` Pencils (Trained on `N <= 125`, Checked Out-of-Sample on `C7_p5`):**
     - `int_I_Wc3n_Ks` (`c0=0.97993, al=-0.52818, ga_P=0, et_S=0.11703`): `C5^6=1.00000`, `C7_p5=0.92047` (`min_eig=+0.000658`), $O(1)$ floor $\ge 0.9799 - 0.5282 \cdot 0.21 \approx 0.869$.
     - `int_I_Wc3n_KPge1` (`c0=1.00004, al=-0.71924, ga_P=2.54715, et_S=0`): `C5^6=1.00004`, `C7_p5=0.91965` (slightly invalid out-of-sample, **`min_eig=-0.001307`**), $O(1)$ floor $\approx 0.85$.
     - `int_I_Wc3n_KPge1_Ks` (`c0=0.97500, al=-0.94942, ga_P=2.84500, et_S=0.14591`): `C5^6=1.00001`, `C7_p5=0.91762` (invalid out-of-sample, **`min_eig=-0.003888`**).
     - `per_graph_C7p5_KPge1` (`c0=0.79855, al=0.69275, ga_P=-0.84989`): hits `C7_p5=0.91951` only by failing `C5^6` (`0.79855 < 1.0`, `min_eig=-0.201454`).

---

## 5. Exact Lee-Scheme LP with Bimodal + OA `t=2` + `P>=1` + `Wc3/n` Constraints (`Theorem A14.4`)

Using the exact $\mathbb{Z}_7^n$ Lee-scheme Krawtchouk relation $a_d = (K W)_d$ (`d_2 = d_3 = 0, d_1 \ge 1 \implies a_d = 0`), adding `p(w=1,2) <= 0.005`, `||h_{P>=1}||^2/N >= 0.025`, `k_3/n >= 0.20`, and `|f|^2(w >= n-1)/(7^n N) >= 0.80` yields:

| $n$ | `no_OA` `wh0` (`rate_ub`) | `OA_t2` `wh0` (`rate_ub`) | `OA_t2 + tail>=0.80` `wh0` (`rate_ub`) |
| :--- | :--- | :--- | :--- |
| `3` | `0.97009` (`3.28425`) | `0.95011` (`3.26155`) | `0.95011` (`3.26155`) |
| `4` | `0.95942` (`3.28348`) | `0.95942` (`3.28348`) | `0.95942` (`3.28348`) |
| `5` | `0.96944` (`3.29714`) | `0.96944` (`3.29714`) | `0.96944` (`3.29714`) |
| `6` | `0.97130` (`3.30161`) | `0.97130` (`3.30161`) | `0.97130` (`3.30161`) |
| `7` | `0.97305` (`3.30475`) | `0.97305` (`3.30475`) | `0.97305` (`3.30475`) |
| `8` | `0.97068` (`3.30535`) | `0.97068` (`3.30535`) | `0.97068` (`3.30535`) |

Even jointly, these 1-pair linear spectral constraints cannot detect phase locking and leave `wh[0] ~ 0.97` (`rate_ub -> 3.317667` as $O(1/n)$).

---

## 6. Charter Gate Scorecard & Mandatory Controls

| Candidate / Check | `G1` ($C_5 \ge \sqrt{5}$, $C_5^4, C_5^6$) | `G2` ($\overline{C_7}$ lock) | `G3` ($\boxtimes$-submult) | `G4` ($< 3.317667$) | Harness |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `Cycle14_TargetA_BimodalConvolution_Baseline` | **`True`** (`2.236068`; `C5^{4,6} wh0=1.0`) | **`True`** (`7.000000`) | **`True`** | **`False`** (`3.317667`, `Rule #1`) | `FULL_PASS (1.92s)` |

---

## 7. Cycle 15 Concrete Mathematical Mutations & Cross-Pollination Bridges

1. **Mutation M14-A1 (3-Point Bilinear Boolean Convolution Inequality in $\mathbb{Z}_7^n$):** Replace 1-pair Lee LP constraints with a **cubic/3-point Fourier moment constraint** coupling $f_k f_\ell \overline{f_{k+\ell}} = 7^n \cdots$ between the $\mathcal{N}(w \approx n)$ phase-locked core (`ratio_N = 17.9..25.4x`) and the $\mathcal{P}(w=1,2)$ vs $\mathcal{P}(w \ge n-1)$ output (`0.287x` vs `14.88x`), testing whether forcing $1_I^2 = 1_I$ in a degree-3/4 Razborov flag-algebra or Z_7^n 3-point SDP breaks the `0.97` Lee LP plateau for $n=3..6$ while remaining exact (`=1.0`) on `C5^{2m}`.
2. **Mutation M14-A2 (Joint `K_0.5` + `K_{P<1}` + `C5^{2m}`-Calibrated Non-Linear Envelope):** Since `lmax(K_{P<1})` collapses `5.56x` (`0.3008 -> 0.0541` on `C7_p5`) while vanishing on `C5^6_lin125`, test non-linear Schur-complement / geometric-mean invariants between $M_I(\beta)$ and slice projections (bridged to `@inventor-sift` Thm S14.2 and `@inventor-packing` Thm P14-2 `O_ball`) where `C5^{2m}` no longer forces a flat `c_0 >= 1` additive bottleneck.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` (`cycle14_packing.md`):** Theorem A14.2 explains why `PROD_C7_sq^k` escapes `w=1,2` cancellation (`0.16652`) while `C7_p5` phase-locks `(h_{N,4}, h_{N,5})` onto `O_ball`-uniform clusters, complementing `Thm P14-1` (`c_0 >= 1` on `C5^{2m}`).
   - **To `@inventor-sift` (`cycle14_sift.md`):** Our OA `t=2` 1D/2D slice-balance L2 table (`[15,16]`, `[5,10]`) gives the exact Fourier cause of `w12_desert` and `cross_slice_c3 = 1/n` (`Thm S14.1–S14.2`).
   - **To `@inventor-banach` & `@lab-coder`:** The verified `(1 - 2c_DC) f_P = NN_P + 2PN_P + PP_P` decomposition and `5`-seed Hermitian phase-randomized null control provide an exact benchmark for testing Cycle 15 3-point Fourier/Schatten inequalities.
