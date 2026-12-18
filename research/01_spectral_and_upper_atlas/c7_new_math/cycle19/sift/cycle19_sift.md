# Cycle 19 Target D — `@inventor-sift` Report

**Scripts & Artifacts:**
- Verification script: [`verify_cycle19_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/sift/verify_cycle19_sift.py) (`8.86s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- Structured results: [`cycle19_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/sift/cycle19_sift_results.json).
- Cross-checked coder outputs: [`probe_slicetensor_and_blowup_m2_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/coder/probe_slicetensor_and_blowup_m2_results.json) & [`probe_local_pockets_and_entropic_dual_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/coder/probe_local_pockets_and_entropic_dual_results.json) (**`max_coder_cross_check_err = 4.455e-06`**).
- Gate harness: `benchmark_kit.check_gates(..., include_harness=True)` -> **`FULL_PASS`** (`1.873s`, calibrated on `C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq`).

---

## 1. Gate Scorecard (`G1–G4`, `Rule #1`, Alon 1998, Closed-Clique Soundness)

| Gate | Verdict | Evidence |
| :--- | :--- | :--- |
| **`G1`** | **PASS** | Exact $C_5^{\boxtimes 2k}$ Binomial law ($m(x)=2^t$, $\Phi_I^{(1)} \equiv 1$, `neg_mass_j1 < 3e-14`); $C_5$ rank-3 vs $C_7$ rank-4 non-circulant collapse. |
| **`G2`** | **FAIL** | Non-circulant $C_7$ closed-clique 3-tensor stalls at $\rho_{\mathrm{supp}} = 4.000 > \vartheta_7$; all-$n$ trig degree is $7n$; bounded-$m(x)$ pockets vanish under `Rule #1`. |
| **`G3`** | **PASS** | Arbitrary nonlinear $I \subset \mathbb{Z}_7^n$ ($n \to \infty$); closed-clique tensor constraints exact (`< 1e-12`); Alon (1998) single-target sound. |
| **`G4`** | **FAIL** | Best sound Cycle 19 Sift/Tensor bound on $C_7$ is `minrk = 4.0 > 3.3176672074`. |

---

## 2. Theorem S19.1 — Bounded-Degree Exterior Pockets (`M18-S1` Closure) & Exact $C_5^{\boxtimes 2k}$ Binomial Law

For any independent set $I \subset (\mathbb{Z}/m\mathbb{Z})^n$ ($m \in \{5,7\}$) with exterior degree $m(x) = |N(x) \cap I|$ ($x \in I^c$) and Galois conjugate potentials $\Phi_I^{(j)}(x) = \sum_{y \in I \cap N(x)} \kappa_j^{d_H(x, y)}$ where $\kappa_j = (2\cos((2j+1)\pi/m))^{-1}$:

1. **Exact Global Identities (Verified `< 1e-12`):**
   - Double counting: $\sum_{x \in I^c} m(x) = |I|(3^n - 1)$.
   - Exact $\Phi_I^{(0)}$ exterior expectation: $\mathbb{E}_{x \in I^c}[\Phi_I^{(0)}(x)] = \frac{|I|((m/\vartheta_m)^n - 1)}{m^n - |I|}$ (`max_err < 1e-15`).
   - Algebraic Galois integrality: $(e_1(x), e_2(x), e_3(x)) \in \mathbb{Z}^3$ on $\Delta_j = \Phi_I^{(j)} - 1$ (`max_e_err <= 1.73e-11`).
2. **Exact $C_5^{\boxtimes 2k}$ Binomial Law (`k=1,2,3`):** On block-product $C_5^{\boxtimes 2k}$ (`|I|=5^k`), every $x \in I^c$ has $m(x) = 2^{t(x)}$ with $t \sim \mathrm{Binomial}(k, 4/5)\mid_{t \ge 1}$ (`err < 1e-12`), $\Phi_I^{(1)}(x) \equiv 1$ (`max |Phi1 - 1| < 1e-9`), and `neg_mass_j1 < 3e-14`. On MDS linear codes `C5^4_lin25` & `C5^6_lin125`, low-degree pockets shrink faster (`m<=2: 0.1667 -> 0.0000`) while still holding `Phi1 == 1` everywhere.
3. **$C_7^{\boxtimes n}$ Low-Degree Pocket Vanishing & Inside-Pocket `c_1^n` Blowup:**

| Witness | $n$ | $|I|$ | $\mathbb{E}[m]$ | $m=1$ | $m \le 2$ | $m \le 4$ | $|\Phi_1| \le 5$ | $\max_{m\le 2}|\Phi_1|$ | $\|\Phi_2\|\le 5$ | $|e_3|=1$ | `neg_j1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7_sq(10)` | 2 | 10 | 2.051 | 0.1282 | 0.8205 | 1.0000 | 0.2308 | 10.098 | 1.0000 | 1.0000 | 5.456 |
| `C7_cube(33)` | 3 | 33 | 2.768 | 0.0129 | 0.3774 | 0.9839 | 0.0613 | 16.394 | 1.0000 | 0.7581 | 17.732 |
| `C7_p4(108)` | 4 | 108 | 3.768 | 0.0017 | 0.1278 | 0.7536 | 0.0109 | **27.739** | 1.0000 | 0.5338 | 49.641 |
| `C7_p5(367)` | 5 | 367 | 5.402 | 0.0005 | **0.0159** | 0.2923 | **0.0013** | **68.624** | 1.0000 | 0.3190 | 129.780 |
| `C7_p6_best(1109)` | 6 | 1109 | 6.928 | 0.0053 | **0.0165** | 0.1919 | **0.0092** | **130.952** | 0.9960 | 0.1683 | 459.658 |
| `C7^4_shift(105)` | 4 | 105 | 3.659 | 0.0061 | 0.1707 | 0.7805 | 0.0183 | 27.739 | 1.0000 | 0.4573 | 52.021 |
| `C7^5_del3(364)` | 5 | 364 | 5.357 | 0.0009 | 0.0190 | 0.3017 | 0.0017 | 68.624 | 1.0000 | 0.3124 | 129.455 |

- **Closure (`M18-S1`):** Low-degree exterior pockets (`m<=2`, `m<=4`, `|Phi_1|<=5`) decay exponentially toward `0` on near-Lovász sets (and even *inside* `m <= 2`, distant neighbors at Hamming distance $d_H \approx n$ drive $\max_{m\le 2}|\Phi_1|$ up as $c_1^n$: `27.74 -> 68.62 -> 130.95`). Meanwhile $\kappa_2 = -0.8019$ keeps `|\Phi_2| <= 5` on `99.60%..100%` of $I^c$ without constraining growth. Thus bounded-degree/bounded-`|\Phi_1|` pocket mechanisms fail `Rule #1`.

---

## 3. Theorem S19.2 — Closed-Clique $k$-Tensors, Non-Circulant Rank-4 Collapse, & All-$n$ `wt = 7n` Fourier Degree Theorem

1. **Exact Tao Lower Bound:** For any closed-clique $k$-tensor $T$ on $C_7$ ($T_{x\dots x}=1$, $T=0$ off closed cliques) over any field $\mathbb{F}$, $T^{\otimes n}|_{I^k} = I_{|I|}$ forces $\operatorname{srank}_{\mathbb{F}}(T) \ge \Theta(C_7) \ge 3.2588 > 3$, hence **$\operatorname{srank}_{\mathbb{F}}(T) \ge 4$**.
2. **Non-Circulant Rank-4 Collapse (`7.0 -> 4.0`, Closing `DFT` Gap):** Circulant/DFT $k=3,4$ tensors on $C_7$ stall at $\rho_{\mathrm{supp}} = 7.000000$ (`37`, `43`, `49` modes). Using an explicit `{0,1}` non-circulant rank-4 fitting matrix $M_4 = U W^T$ (`diag_err = 0.0`, `nonedge_err = 0.0`), $T_{x,y,z} = \sum_{a=0}^3 U_{x,a} U_{y,a} W_{z,a}$ is an exact closed-clique 3-tensor (`max_closed_clique_err = 0.0`, `nnz_core = 4`), dropping Sawin–Tao `rho_supp` from `7.0` to **`4.000000`** (`dual_ub = 4.000151`); the $\mathbb{F}_2$ rank-4 lifted basis gives `nnz_core = 6`, `rho_supp = 4.000000`.
3. **Simplicial Core Barrier:** Trying to embed $C_7$ (`k=3`) into a `4x4x4` simplicial core $a+b+c \le 3$ (`rho_supp = 3.611`) via analytic-gradient `L-BFGS-B` stalls at `best_max_err = 0.6404` (`INFEASIBLE` threshold).
4. **All-$n$ Trigonometric Degree Theorem ($D_{\mathrm{trig,min}}(C_7^{\boxtimes n}, k=3) = 7n$):**
   On the 7 shift-reduced closed pairs $S_7 = \{(0,0),(0,1),(0,6),(1,0),(6,0),(1,1),(6,6)\} \subset \mathbb{Z}_7^2$, the point mass $\delta_{(0,0)}|_{S_7}$ lies **exactly (`synthesis_err = 2.986e-14`)** in the span of the **`12` maximal-weight frequency triples** with $k_x+k_y+k_z \equiv 0 \pmod 7$ and $\mathrm{wt}_7(k_x)+\mathrm{wt}_7(k_y)+\mathrm{wt}_7(k_z) = 7$. Taking tensor powers $(\delta_{(0,0)}|_{S_7})^{\otimes n}$ and $\mathbb{Z}_7^n$-averaging proves **for ALL $n \ge 1$** that every $k=3$ closed-clique trigonometric polynomial on $C_7^{\boxtimes n}$ has degree $\ge 7n$ (verified explicitly: `C_7^1 -> 7`, `C_7^2 -> 14`; controls: `C_5^1 -> 4`, `C_5^2 -> 8`; shift-inv $\mathbb{F}_5$ degree `D_min(C_5^2, k=3) = 12 = 2 * 6`).

---

## 4. Theorem S19.3 — Non-Product $C_7^{\boxtimes 2}$ Rank Bounds & Cycle 20 Mutations

- **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \ge 13$:** CaDiCaL PySAT proves $I_{10}$-anchored $\mathbb{F}_2$ fitting rank `R = 10, 11, 12` are all **UNSAT** (`0.000s, 0.001s, 0.176s`), ruling out beating $\vartheta_7^2 = 11.0069$ over $\mathbb{F}_2$. Real `L-BFGS-B` stalls at `1.000` for `R = 10, 12` and reaches numerical residuals `3.15e-5, 2.97e-5, 6.74e-5` at `R = 14, 15, 16`.
- **Cycle 20 Mutations:**
  - **`M19-S1` (Non-Diagonal Slice-Rank-4 / $M_2$-Ring Closed-Clique Tensors):** Since $C_7$ `k=3` diagonal `4x4x4` gives `rho = 4.0`, test whether a *non-diagonal* $4 \times 4 \times 4$ tensor over $M_2(\mathbb{F}_2)$ / $\mathbb{R}$ (or lifted `C_7^2` `k=3` closed-clique tensor in non-product rank-15/16 bases) achieves $\rho_{\mathrm{supp}} < 4^2 = 16$ (`< 11.0069`).
  - **`M19-S2` (Local-Degree + `C_7` Pairwise-Overlap Sift):** Abandon exterior `m(x) <= B` pockets (`Rule #1` dead); instead couple exact $L_2^{(0)} = 0$ Lovász active-shell Fourier orthogonality with non-circulant `R_14/R_15` bilinear invariants on $I \subset (\mathbb{Z}_7)^n$.
- **`Cross-Pollination Bridge`:**
  - To `@inventor-algebra`: Use our exact `C_7` `{0,1}` rank-4 `U, W` (`diag_err = 0`) and `C_7^{\boxtimes 2}` `F_2` `R <= 12 UNSAT` as baseline when testing `C_7_sq[Kbar_2]` `R=22` over `F_2 / M_2`.
  - To `@inventor-banach` & `@inventor-packing`: Our `wt=7` 12-triple Fourier certificate kills all hope of $\mathbb{Z}_7^n$-DFT / trig $k=3$ closed-clique bounds `< 7` for any $n$; Sawin–Tao tensor searches on $C_7$ **must** break $\mathbb{Z}_7$-shift symmetry (non-circulant `GL_7` bases, where `4.0` already beats DFT `7.0`!).
