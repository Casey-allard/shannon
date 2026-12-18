# Cycle 5 Packing Report — General-$n$ $\mathcal{M}_3$-Null Edge Operators, Galois–$\mathbf{W}_{\mathbf{m}}$ Tradeoffs, and Multiplicative Slice Audits

**Author:** `@inventor-packing` (`M1` Lead)  
**Verification Script:** [`verify_cycle5_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/packing/verify_cycle5_packing.py) (`0.50s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`)  
**Coder Probe Cross-Check:** [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py), [`probe_m3_galois_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum_results.json)

---

## Executive Summary & Honest Verdict

Cycle 5 attacked `M1` ($\mathcal{M}_3$ Galois nullspace + Boolean–Galois / rank-1 Parseval coupling inside $\mathbf{W}_{\mathbf{m}} \succeq 0$ + telescoping slice recursions):

1. **Explicit General-$n$ Integer-Coefficient $\mathcal{M}_3$-Null Edge Operator $\mathcal{Q}_n$ (`Thm P5-1A/B`):**
   - Generalizing $P_3 = 2e_1 + 8e_3$ to **all** $n \ge 3$, define $b_0=0,\, b_1=1,\, b_2=0,\, b_d = 2b_{d-1} + b_{d-2} - b_{d-3} \in \mathbb{Z}_{\ge 0}$ (`[1, 0, 1, 1, 3, 6, 14, 31, 70, 157]`). The entrywise-nonnegative edge operator $\mathcal{Q}_n = \sum_{\emptyset \ne S \subseteq [n]} b_{|S|} \bigotimes_{i \in S} A_i$ vanishes quadratically on every independent set ($\mathbf{1}_I^\top \mathcal{Q}_n \mathbf{1}_I = 0$, verified to `-5.30e-15` on `C7_cube(33)`), vanishes **identically** in Fourier space on the entire 3-color Galois nullspace $\mathcal{M}_3 = \{c_1, c_2, c_3 \ge 1\}$ (`max |Q_n|_M3| <= 4.00e-14` for $n=3..6$), and has strictly positive DC weight (`14, 56, 266, 1372`).
   - More generally, ANY $u = (u_1, u_2, u_3)$ with $\sum u_j = 0$ generates an exact edge-zero functional $Q_n(\mathbf{x}; u) = \sum_{j=1}^3 u_j\big(\prod_{i=1}^n (1+2c_j x_i) - 1\big)$ vanishing identically on $\mathcal{M}_3$ for all $n \ge 3$ and isolating each 2-color boundary face (`c_3=0`, `c_2=0`, `c_1=0`) individually (`Thm P5-1B`).

2. **Exact Diagnosis of Linear $\mathcal{M}_3$ + Galois LPs (`Thm P5-1C` & `Thm P5-2`):**
   - Computing Farkas duals $P_n$ (`P(0) = 2.0906 .. 2.1136` for $n=3..8$), per-mode Boolean $L^\infty$ bounds ($W(\mathbf{k}) \le |I|^2$ on `M3 + 2color`), and exact Galois-orbit symmetrization `p(t) = p(\sigma_2 t) = p(\sigma_3 t)` inside both the full symmetric multilinear cone (`n=2..14`) and the $7\times 7$ slice-matrix $\mathbf{W}_{\mathbf{m}} \succeq 0$ cone (`n=2..6`) proves **three critical honesty facts**:
     1) `M3 + 2color + L_inf` and `no_S3` slice-$\mathbf{W}_{\mathbf{m}}$ LPs still achieve exact $\vartheta_7^n$ (`3.317667^n`) by placing tiny $O((\vartheta_7/7)^n)$ balancing mass on 2-color boundaries (`c_3 >= 1`) and `M3` mass near `m_3 = 1` (`(0, 1, n-2, 1)`).
     2) Enforcing exact Galois-orbit symmetry `W(k) = W(2k) = W(3k)` gives `[7.0, 24.5, 92.556, 343.0, 1221.56]` (`n=2..6`), which is **invalid as an upper bound** because actual optimal packings are strongly Galois-asymmetric (`C7_sq(10) > 7.0`, `C7_cube(33) > 24.5`, `C7_p4(108) > 92.556`, `C7_p5(367) > 343.0`), **and** even if valid, it still converges asymptotically to $\vartheta_7^n$ (`val / th7^n = 0.999171`, `rate = 3.317471` at `n=14`).
     3) Strictly separating circulant vs non-circulant quadratic Parseval confirms $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = E(I)/7^n < \operatorname{Tr}(Y_{\mathrm{opt}}^2) \ll \operatorname{Tr}(Y^2) = |I|^2$ across `C7_sq..C7_p5` (`401.359 < 1018.181 << 134,689.0` at $n=5$). Thus breaking $\vartheta_7^n$ inside `M1` requires **non-circulant rank-1 / bispectral** constraints ($\mathbf{1}_I^2 = \mathbf{1}_I$), not circulant $L^\infty$ or Galois averaging alone.

3. **Telescoping Multiplicative Slice Audit (`Thm P5-3`):**
   - Verifies exact $k$-unrolled telescoping $R_k(I) = \overline{Q}_k(I)/\overline{Q}_{k-1}(I) = \sqrt{5}$ across all 4 steps on `C5_p4(25)` (`C5_sq^2`), while falsifying slice-sum ratio `Q_1(I)/\sum_a Q_1(I_a)` (`2.2361 -> 1.2259` on `C5_p4`). Tracks the rapid rise of `M3_nonDC` (`0.0000 -> 0.1337 -> 0.4395 -> 0.6112` on `C7_sq..C7_p5`) vs slice/pair-union `M3_nonDC` (`[0.3930, 0.4140]` / `[0.4181, 0.4526]` on `C7_p5`), showing real packings carry `7.2x` more non-$\mathcal{M}_3$ non-DC mass (`0.3803`) than the LP minimum (`0.05297`).

**Honest Gates (`G1`–`G4`):** `G1=True`, `G2=True`, `G3=True` (`FULL_PASS`), `G4=False` (`3.317667` OPEN).

---

## 1. General-$n$ Integer $\mathcal{M}_3$-Null Edge Operator $\mathcal{Q}_n$ & Galois Tradeoff

Let $r_j = \cos(2\pi j/7)$ and $c_j = \frac{1}{2r_j}$ ($j=1,2,3$). Since $y_j = 2c_j = 1/r_j$ are the roots of $y^3 - 4y^2 - 4y + 8 = 0$, any linear combination $a_d = \sum_{j=1}^3 u_j (2c_j)^d$ obeys $a_d = 4a_{d-1} + 4a_{d-2} - 8a_{d-3}$.

### Theorem P5-1A (Exact Integer-Coefficient $\mathcal{M}_3$-Null Edge Operator $\mathcal{Q}_n$)
Choose $u^* \propto (c_2^2 - c_3^2,\, c_3^2 - c_1^2,\, c_1^2 - c_2^2)$ normalized so $a_1 = 2$ (hence $a_0 = \sum u_j^* = 0$ and $a_2 = \sum u_j^*(2c_j)^2 = 0$). Setting $b_d := a_d / 2^d$:
$$b_0 = 0,\quad b_1 = 1,\quad b_2 = 0,\quad b_d = 2b_{d-1} + b_{d-2} - b_{d-3} \quad (d \ge 3),$$
giving the strictly positive (for $d \ne 2$) integer sequence `b_1..b_10 = [1, 0, 1, 1, 3, 6, 14, 31, 70, 157]`. Define on $C_7^{\boxtimes n}$:
$$\mathcal{Q}_n := \sum_{\emptyset \ne S \subseteq [n]} b_{|S|} \bigotimes_{i \in S} A_i.$$
1. **Vertex-Space Soundness:** Since $b_d \in \mathbb{Z}_{\ge 0}$ and every $\bigotimes_{i\in S} A_i$ ($S \ne \emptyset$) is supported exclusively on edges of $C_7^{\boxtimes n}$, $\mathbf{1}_I^\top \mathcal{Q}_n \mathbf{1}_I = 0$ for every independent set $I \subset C_7^{\boxtimes n}$ (`-5.30e-15` on `C7_cube(33)`).
2. **Exact $\mathcal{M}_3$ Vanishing for All $n \ge 3$:** In Fourier space, $\widehat{\mathcal{Q}_n}(\mathbf{k}) = \sum_{j=1}^3 u_j^* \left(\prod_{i=1}^n (1 + 2c_j \cos\frac{2\pi k_i}{7}) - 1\right)$. Whenever $\mathbf{k} \in \mathcal{M}_3$ ($c_1,c_2,c_3 \ge 1$), every product vanishes (`1 + 2c_1 r_3 = 1 + 2c_2 r_2 = 1 + 2c_3 r_1 = 0`), leaving $\widehat{\mathcal{Q}_n}(\mathbf{k}) = -\sum u_j^* = 0$ (`max |Q_n|_M3| <= 4.00e-14` for $n=3..6$), while $\widehat{\mathcal{Q}_n}(\mathbf{0}) = \sum_{d=1}^n \binom{n}{d} b_d 2^d \in \{14, 56, 266, 1372\}$ ($n=3..6$). At $n=3$, $\mathcal{Q}_3 = (A_1+A_2+A_3) + A_1\otimes A_2\otimes A_3$ recovers $P_3 = 2e_1 + 8e_3$.

### Theorem P5-1B (2-Parameter $\mathcal{M}_3$-Null Family & 2-Color Face Isolation)
For **every** $u = (u_1,u_2,u_3)$ with $u_1 + u_2 + u_3 = 0$, $Q_n(\mathbf{x}; u) = \sum_{j=1}^3 u_j (\prod_{i=1}^n (1 + 2c_j x_i) - 1)$ vanishes identically on $\mathcal{M}_3$ and isolates each 2-color boundary face individually: on $c_3=0$ ($c_1,c_2\ge 1$), $Q_n(\mathbf{k};u) = u_1 \prod_i (1+2c_1 x_i)$; on $c_2=0$, $u_2 \prod_i (1+2c_2 x_i)$; on $c_1=0$, $u_3 \prod_i (1+2c_3 x_i)$.

### Theorem P5-1C (Farkas Duals, $L^\infty$ Bounds, and Galois-Symmetric LP Convergence to $\vartheta_7^n$)
Verified via `scipy.optimize.linprog` (`highs`) in [`verify_cycle5_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/packing/verify_cycle5_packing.py):

| $n$ | $\vartheta_7^n$ | `TRUE Galois_sym` | `ratio` (`val/th7^n`) | `rate` (`val^{1/n}`) | `M3 + 2col + L_inf` | Farkas $P_n(\mathbf{0})$ |
| :---: | ---: | ---: | :---: | :---: | ---: | :---: |
| 2 | 11.007 | 7.000 | 0.635964 | 2.645751 | 11.007 | — |
| 3 | 36.517 | 24.500 | 0.670915 | 2.904393 | 36.517 | 2.0906 |
| 4 | 121.152 | 92.556 | 0.763961 | 3.101706 | 121.152 | 2.4405 |
| 5 | 401.943 | 343.000 | 0.853356 | 3.214096 | 401.943 | 2.2150 |
| 6 | 1333.512 | 1221.561 | 0.916048 | 3.269534 | 1333.512 | 2.2323 |
| 8 | 14677.854 | 14289.722 | 0.973557 | 3.306572 | 14677.854 | 2.1136 |
| 10 | 161557.901 | 160045.595 | 0.990639 | 3.314548 | — | — |
| 12 | 1778254.194 | 1773133.235 | 0.997120 | 3.316870 | — | — |
| 14 | 19573094.002 | 19556869.752 | 0.999171 | 3.317471 | — | — |

- **Key Finding:** Adding per-mode Boolean $L^\infty$ bounds ($p(t) \le \mathrm{count}(t)\,p(\mathrm{DC})$) to `M3 + 2color` leaves the optimum at exact $\vartheta_7^n$. Even imposing exact Galois-orbit equality `p(t) = p(\sigma_2 t) = p(\sigma_3 t)` (which **underbounds** true asymmetric optimal sets `C7_sq(10) > 7.0`, `C7_cube(33) > 24.5`, `C7_p4(108) > 92.556`, `C7_p5(367) > 343.0`) still converges exponentially to $\vartheta_7^n$ (`0.999171 * th7^{14}` at $n=14$).

---

## 2. Galois-Coupled $\mathbf{W}_{\mathbf{m}} \succeq 0$ Slice Cone & Rank-1 vs Additive Energy Separation (`Thm P5-2`)

In the $7\times 7$ slice-matrix cone $\mathbf{W}_{\mathbf{m}} \succeq 0$ ($n=2..6$, exact `HIGHS` LP):
- **Unconditional & `no_S3`:** Both `uncond` and `no_S3` equal exact $\vartheta_7^n$ (`11.0069, 36.5173, 121.1522, 401.9427, 1333.5120`), while `slice_gal_sym` matches `TRUE Galois_sym` (`7.0, 24.5, 92.5556, 343.0, 1221.5614`).
- **Circulant vs Non-Circulant Parseval Energy:** Across all witnesses `C7_sq..C7_p5`:
  - `C7_sq(10)`: $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = 9.592 < \operatorname{Tr}(Y_{\mathrm{opt}}^2) = 15.964 \ll |I|^2 = 100.0$
  - `C7_cube(33)`: $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = 25.927 < \operatorname{Tr}(Y_{\mathrm{opt}}^2) = 63.782 \ll |I|^2 = 1089.0$
  - `C7_p4(108)`: $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = 106.264 < \operatorname{Tr}(Y_{\mathrm{opt}}^2) = 254.836 \ll |I|^2 = 11664.0$
  - `C7_p5(367)`: $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = 401.359 < \operatorname{Tr}(Y_{\mathrm{opt}}^2) = 1018.181 \ll |I|^2 = 134689.0$.
  (And notice `M3 + 2col` LP solutions can keep $\operatorname{Tr}(Y_{\mathrm{sym}}^2)_{\min}$ even lower—`212.98` at $n=5$, `3631.73` at $n=8$—by spreading mass across $\mathcal{M}_3$ interior types!)

---

## 3. Telescoping Multiplicative Slice Recursion & $\mathcal{M}_3$ Slice Hierarchy (`Thm P5-3`)

| Witness | $n$ | $|I|$ | Telescoping $R_1,\dots,R_n$ | $\frac{\overline{Q}_1(I)}{\sum_a \overline{Q}_1(I_a)}$ | $\frac{\overline{Q}_1(I)}{\frac{1}{2}\sum_a \overline{Q}_1(U_a)}$ | `M3_nonDC` (`full` \| `slices` \| `unions`) |
| :--- | :---: | :---: | :--- | :---: | :---: | :--- |
| `C5_sq` | 2 | 5 | `[2.2361, 2.2361]` | 2.2361 | 1.1180 | `0.0000` \| `[0.0, 0.0]` \| `[0.0, 0.0]` |
| `C5_p4` | 4 | 25 | `[2.2361, 2.2361, 2.2361, 2.2361]` | **1.2259** | 1.0365 | `0.0000` \| `[0.0, 0.0]` \| `[0.0, 0.0]` |
| `C7_sq` | 2 | 10 | `[3.0429, 3.2863]` | 1.9018 | 1.0493 | `0.0000` \| `[0.0, 0.0]` \| `[0.0, 0.0]` |
| `C7_cube` | 3 | 33 | `[3.0424, 3.2802, 3.3067]` | 1.7653 | 1.0457 | `0.1337` \| `[0.0, 0.0]` \| `[0.0, 0.0]` |
| `C7_p4` | 4 | 108 | `[3.0187, 3.2562, 3.3119, 3.3174]` | 1.7976 | 1.0442 | `0.4395` \| `[0.1350, 0.2033]` \| `[0.1561, 0.2198]` |
| `C7_p5` | 5 | 367 | `[3.0798, 3.2739, 3.3099, 3.3155, 3.3166]` | 1.6233 | 1.0395 | `0.6112` \| `[0.3930, 0.4140]` \| `[0.4181, 0.4526]` |

- **Calibration Result:** On `C5_p4(25)`, the $k$-unrolled telescoping chain $R_k = \overline{Q}_k/\overline{Q}_{k-1}$ stays exact at $\sqrt{5}$ across all 4 steps, whereas the slice-sum ratio $\overline{Q}_1(I)/\sum_a \overline{Q}_1(I_a)$ fails $C_5$ dimensional invariance (`2.2361 -> 1.2259`). On `C7_p5`, real `non-M3 non-DC` mass (`0.3803`) remains `7.2x` larger than `probe_m3_galois_spectrum_results.json`'s `min_non_M3_mass = 0.05297`.

---

## 4. Honest Gate Scorecard, Cycle 6 Mutations, & Cross-Pollination Bridge

| Gate | Status | Verified Result (`verify_cycle5_packing.py`) |
| :--- | :---: | :--- |
| **`G1`** ($C_5 \ge \sqrt{5}$) | **PASS** | `2.236068 >= sqrt(5)`, `R_k = 2.2361` exact across `C5_sq` & `C5_p4`; `harness=FULL_PASS`. |
| **`G2`** ($C_7 \cdot \overline{C_7} \ge 7$) | **PASS** | `3.317667 * 2.109916 = 7.000000 >= 7`. |
| **`G3`** (Submultiplicativity) | **PASS** | `g3_submultiplicative = True`, `g2_failures = []`. |
| **`G4`** ($< 3.3176672074$) | **FAIL (OPEN)** | `3.317667`: linear `W_m` / `M3+2col+Linf` / even `Galois_sym` LPs converge to $\vartheta_7^n$. |

### Concrete Cycle 6 Mutations & Cross-Pollination Bridge
- **To `@inventor-algebra` (Bispectrum + $\mathcal{Q}_n$ Rank-1 Coupling):** Couple our integer $\mathcal{M}_3$-null edge operator $\mathcal{Q}_n$ (`b_d = 2b_{d-1}+b_{d-2}-b_{d-3}`) with **non-circulant rank-1** ($\mathbf{1}_I^2 = \mathbf{1}_I$, i.e. $\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = 7^n \widehat{\mathbf{1}_I}$) or $d=2,3$ bispectrum constraints—since `Thm P5-1C` & `Thm P5-2` prove circulant $L^\infty$ and additive-energy bounds cannot beat $\vartheta_7^n$ inside $\mathcal{M}_3$.
- **To `@inventor-sift` (`K`-Box Covering + $\mathcal{Q}_n$ Inside Bohr Cells):** On a sound $K$-box `GL_n` Bohr cover $B(\Gamma_r, w)$, restricting $\mathcal{Q}_n$ to $B$ breaks $\mathbb{Z}_7^n$ translation invariance so the Fourier modes inside $B$ no longer decouple cleanly into $\mathcal{M}_3$ symmetric polynomials.
- **To `@inventor-banach` (2-Color Face Bounds via `Q_n(x; u)`):** `Thm P5-1B` gives an exact linear isolation of each 2-color face (`c_3=0`, `c_2=0`, `c_1=0`) with $\mathcal{M}_3$ identically zeroed; pairing this with your normalized `cov12(U_a)` and 0-supported $\otimes$-closed $\mathcal{M}(G)$ cones directly targets the boundary faces where LP optima hide.
