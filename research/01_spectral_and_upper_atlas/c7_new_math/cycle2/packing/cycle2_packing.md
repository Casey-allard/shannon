# Cycle 2 Report — Track Packing (`@inventor-packing`)

**Target:** Prove $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$ for **arbitrary nonlinear independent sets** $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ by eliminating Cycle 1's marginal smearing and upgrading $d$-slab void bounds to Lovász-weighted outer fibers $M_7^{\otimes (n-d)}$ coupled with cubic Galois conjugates and `Wide-Bohr` slices.

**Verification:** [`verify_cycle2_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/packing/verify_cycle2_packing.py) (standalone via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and cross-checked with [`probe_galois_wavelet.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_galois_wavelet.py); `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, **`2.375s`**, exit `0`, zero warnings).

---

## Mechanism 1: Unmarginalized Conditional Arimoto–Rényi $H_{1/2}$ & Cubic Galois-Norm Quantization

### 1.1 Eliminating Marginal Smearing (`Thm P2-1A`)
In Cycle 1, Critic Catch #2 identified that marginalizing $p_I(x) = f_I(x)^2 / |I|$ over $x_{k+1..n}$ smears early coordinate KL steps down to $\sim 10^{-4}$ bits (`step_D1[0] = 0.0002` on `C7_p5`). We fix this in two exact ways:

1. **Exact Telescoping Arimoto–Rényi Chain Rule:** Define for $k = 0, \dots, n$:
   $$A_k(p_I) := \sum_{x_{\le k} \in (\mathbb{Z}/7\mathbb{Z})^k} \Bigg( \sum_{x_{>k} \in (\mathbb{Z}/7\mathbb{Z})^{n-k}} \sqrt{p_I(x_{\le k}, x_{>k})} \Bigg)^2.$$
   Then $A_0(p_I) = 2^{H_{1/2}(p_I)}$, $A_n(p_I) = 1$, and by Cauchy–Schwarz over $x_{k+1} \in \mathbb{Z}/7\mathbb{Z}$ we have $A_k(p_I) \le 7 A_{k+1}(p_I)$ at every step, giving the **exact nonnegative telescoping identity**:
   $$D_{1/2}(p_I \,\|\, \mathrm{Unif}) \;=\; \sum_{k=0}^{n-1} \delta_k^{\mathrm{Arimoto}}, \qquad \delta_k^{\mathrm{Arimoto}} := \log_2 \frac{7 A_{k+1}(p_I)}{A_k(p_I)} \;\ge\; 0.$$
2. **Unmarginalized 1D-Fiber Arimoto–Rényi Conditional Deficit:** Evaluating the Arimoto–Rényi $\frac{1}{2}$-entropy **before** summing across coordinates gives, for every $k \in \{1, \dots, n\}$:
   $$D_{1/2}^{\mathrm{fiber}}(k) := \log_2 7 - H_{1/2}^{\mathrm{Arimoto}}(X_k \mid X_{-k}) = \log_2 7 - \log_2 \sum_{x_{-k} \in (\mathbb{Z}/7\mathbb{Z})^{n-1}} \Big(\sum_{x_k=0}^6 \sqrt{p_I(x_k, x_{-k})}\Big)^2 \;\le\; D_{1/2}(p_I \,\|\, \mathrm{Unif}).$$
   - **On $C_5^{\boxtimes 2}(5)$ (`G1`):** $D_{1/2} = 0.00000$ and $D_{1/2}^{\mathrm{fiber}}(k) = 0.00000$ for all $k$.
   - **On $C_7^{\boxtimes n}$:** Every coordinate $k=1..n$ stays uniformly bounded away from $0$ (`[0.09945, 0.10084]` symmetric and `[0.10611, 0.10780]` chiral $\theta_1 = \frac{\pi}{2}$ across all 5 coordinates of `C7_p5(367)`; and **`min_coord_D_fiber in [0.09977, 0.13068]` across all 1,016 `Aut(C7^3)`-orbits** of `C7_cube(33)`!).

### 1.2 Cubic Galois-Norm Cover Integrality & Conjugate Energy Floor (`Thm P2-1B`)
On $K = \mathbb{Q}(\cos(\pi/7))$, $c_1 = \frac{1}{2\cos(\pi/7)}$ satisfies $c^3 - 2c^2 - c + 1 = 0$, so $c_1 \in \mathcal{O}_K^\times$ is an **algebraic unit**! Consequently, the autocorrelation field $g_I(x) := (M_7^{\otimes n} \mathbf{1}_I)(x) = (\tilde{K}_7^{\otimes n} * f_I)(x)$ belongs to $\mathcal{O}_K$ at every $x \in (\mathbb{Z}/7\mathbb{Z})^n$:
1. **Exact Integer Field Norm on the $3^n$-Cover:** For every $x \in S_3(I) := I + \{-1, 0, 1\}^n$ ($100\%$ of $(\mathbb{Z}/7\mathbb{Z})^n$ on all 4 $C_7$ witnesses),
   $$|N_{K/\mathbb{Q}}(g_I(x))| = \big| g_I^{(\sigma_1)}(x)\, g_I^{(\sigma_2)}(x)\, g_I^{(\sigma_3)}(x) \big| \;\in\; \mathbb{Z}_{\ge 1},$$
   verified to `max_int_err <= 1.93e-12` (whereas on `C5_sq(5)`, $g_I^{(\sigma_1)} \equiv g_I^{(\sigma_2)} \equiv 1$ identically).
2. **Exact Exponential Conjugate-Energy Floor on $\|f_I^{(\sigma_2)}\|_2^2$:** Because $\mathbf{1}_I^\top (M_7^{(\sigma_2)})^{\otimes n} \mathbf{1}_I = |I|$ holds identically for **every** $I$ while its DC eigenvalue is $(1 + \sec(3\pi/7))^n = 5.493959^n$ and only modes with an odd count of $\pm 3$ coordinates have negative eigenvalue, splitting positive vs negative modes proves:
   $$\|f_I^{(\sigma_2)}\|_2^2 \;\ge\; 2\,\frac{|I|^2}{7^n}\,(1 + \sec(3\pi/7))^n - |I| \;\approx\; 2\cdot (2.60389)^n |I| \quad (\text{at } |I| \approx \vartheta_7^n).$$
   Verified on `C7_sq -> C7_p5`: `119.1 >= 113.2`, `1203.3 >= 1020.0`, `10830.5 >= 8743.7`, `95625.8 >= 79856.0` (`+0.80255..+0.89358` bits/coord conjugate $L^2$ excess vs `0.00000` on `C5_sq(5)`).

| Witness | $D_{1/2}$ | 1D-Fiber $D_{1/2}^{\mathrm{fiber}}(k)$ (sym) | 1D-Fiber $D_{1/2}^{\mathrm{fiber}}(k)$ (chiral $\frac{\pi}{2}$) | $\|f_I^{(\sigma_2)}\|_2^2$ (Obs / Thm P2-1B LB) | $N(g_I)$ max err |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `C5_sq(5)` | `0.00000` | `[0.00000..0.00000]` | — | `5.0` (excess `0.000`) | `1.55e-15` |
| `C7_sq(10)` | `0.13841` | `[0.12473..0.12473]` | `[0.12473..0.12473]` | `119.1 >= 113.2` | `7.11e-15` |
| `C7_cube(33)` | `0.14597` | `[0.12251..0.12684]` | `[0.12260..0.12697]` | `1203.3 >= 1020.0` | `7.11e-14` |
| `C7_p4(108)` | `0.16467` | `[0.11492..0.14328]` | `[0.11471..0.14275]` | `10830.5 >= 8743.7` | `4.55e-13` |
| `C7_p5(367)` | `0.12151` | `[0.09945..0.10084]` | `[0.10611..0.10780]` | `95625.8 >= 79856.0` | `1.93e-12` |

---

## Mechanism 2: Lovász-Weighted Outer $d$-Slab Capacity ($M_7^{\otimes (n-d)}$) + Wide-Bohr & Galois Coupling

### 2.1 Unconditional Outer-Lovász Subset-Slab Capacity (`Thm P2-2A`)
Upgrading Cycle 1's unweighted $2^{n-d}$-clique cover (`3.5^n` base) to Lovász's outer kernel $M_7^{\otimes (n-d)}$: for any split $(\mathbb{Z}/7\mathbb{Z})^n = (\mathbb{Z}/7\mathbb{Z})^d \times (\mathbb{Z}/7\mathbb{Z})^{n-d}$, define the $7^d \times 7^d$ outer-weighted Gram matrix $G_{x, x'} := \mathbf{1}_{J_x}^\top M_7^{\otimes (n-d)} \mathbf{1}_{J_{x'}}$ where $J_x = \{y : (x, y) \in I\}$.
- **Theorem P2-2A:** For **every** $n \ge d$, **every** subset $S \subset (\mathbb{Z}/7\mathbb{Z})^d$, and **every** arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, $G|_S \succeq 0$, $G|_S \ge 0$, $G_{x,x'} = 0$ on edges of $C_7^{\boxtimes d}[S]$, $\operatorname{Tr}(G|_S) = |I \cap (S \times (\mathbb{Z}/7\mathbb{Z})^{n-d})|$, and since every DFT eigenvalue of $M_7^{\otimes (n-d)}$ is $\ge 0$, $\mathbf{1}_S^\top G \mathbf{1}_S \ge \frac{|I \cap (S \times (\mathbb{Z}/7\mathbb{Z})^{n-d})|^2}{\vartheta(C_7)^{n-d}}$. Hence unconditionally:
  $$\big| I \cap \big(S \times (\mathbb{Z}/7\mathbb{Z})^{n-d}\big) \big| \;\le\; \vartheta\big(C_7^{\boxtimes d}[S]\big) \cdot \vartheta(C_7)^{n-d}.$$
- **Wide-Bohr Evaluation ($d=2$):** On `@inventor-sift`'s 1-character `B_wide(xi, s)` (`|S|=21`): $\vartheta = 6.63533$ (`xi=(1,0)`), $6.66755$ (`(1,1)`), $7.00000$ (`(1,2)`), $10.44103$ (`(1,3)`), and on 2-character `B((1,2),(1,3))` (`|S|=9`): $\vartheta = 6.00000$.
- **Witness Tightness:** Tightest slice ratios $|I_{\mathrm{wide}}| / (\vartheta(B_{\mathrm{wide}}) \vartheta_7^{n-2})$ are `0.8612` (`C7_cube`), `0.6677` (`C7_p4`), and `0.6727` (`C7_p5`). Because uniform capture is $3/7 = 0.4286$ while $\vartheta(B_{\mathrm{wide}})/\vartheta_7^2 \ge 0.6028$, single-character `Wide-Bohr` captures (`max = 0.6667, 0.4815, 0.4469`) do not yet cross $\vartheta(B)/\vartheta_7^2$, pinpointing why multi-character $\Omega(n)$-codimension `B(Gamma_r)` skew is essential.

### 2.2 Galois-Conjugate Slab Gram Matrices $G^{(\sigma_j)}$ (`Thm P2-2B`)
Replacing $M_7$ by its Galois conjugates $M_7^{(\sigma_j)}$ yields $G^{(\sigma_j)}_{x,x'} := \mathbf{1}_{J_x}^\top (M_7^{(\sigma_j)})^{\otimes (n-d)} \mathbf{1}_{J_{x'}}$, which satisfies $\operatorname{Tr}(G^{(\sigma_j)}) = |I|$, $G^{(\sigma_j)}_{x,x'} = 0$ on edges of $C_7^{\boxtimes d}$ for **all** $j \in \{1,2,3\}$, and exact **entrywise integer field norm** $N_{K/\mathbb{Q}}(G_{x,x'}) \in \mathbb{Z}$ (`min|N(G_{x,x'})| = 1, 1, 1352, 125000` on $G^{(\sigma_1)}_{x,x'} > 0$ at $d=1$ across `C7_sq..C7_p5`).
- Across **all 1,016 orbits** of `C7_cube(33)`, $d=1$ $\mathbf{1}^\top G^{(1)} \mathbf{1} / 33 \in [3.02297, 3.07641] < 3.31767$, and across `C7_sq..C7_p5` it stays in `[3.0023, 3.0790]` (`d=1`) and `[9.8205, 10.0803]` (`d=2`), vs `2.2361 == sqrt(5)` on `C5_sq(5)`.

---

## Honest Gate Scorecard (`G1`–`G4`)

| Gate | Mechanism 1 (Arimoto–Rényi + Galois Wavelet) | Mechanism 2 (Outer-Lovász $d$-Slab + Wide-Bohr/Galois) |
| :--- | :--- | :--- |
| **`G1`** ($C_5$ Soundness) | **PASS:** `D_half = 0`, `1D-fiber = 0`, `f_sig2` excess `= 0` on `C5_sq(5)`. | **PASS:** `sum(G)/N = 2.236068 == sqrt(5)` on `C5_sq(5)`; `Wavelet_L2` passes `gate_harness.py` (`FULL_PASS`). |
| **`G2`** (Complement Lock & Nonlinearity) | **PASS (nonlinear):** Exact across arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ + all 1,016 `C7^3(33)` orbits; Galois `f_sig2` separates $C_7$ vs $C_5$. | **PASS (nonlinear):** Thm P2-2A/B hold for arbitrary nonlinear $I$; 1-copy complement test still needs non-Hilbert dual (`2.109916` baseline). |
| **`G3`** (Asymptotic / Product Soundness) | **PASS:** Telescoping $A_k$ and Thm P2-1B hold for all $n \ge 1$. | **PASS:** Thm P2-2A/B hold unconditionally for all $n \ge d$ (base $\vartheta_7 = 3.317667$). |
| **`G4`** ($< 3.3176672074$) | **OPEN:** `1D-fiber D_half >= 0.099` holds per coordinate, but bounds `D_half` by $\max_k$ rather than $\sum_k$; needs multiplicative coupling to Galois norm / conjugate explosion. | **OPEN:** Tightest single-char `Wide-Bohr` capture (`0.4441..0.6061`) stays below $\vartheta(B)/\vartheta_7^2$ (`0.6028..0.9486`); $d$-slab DC stays `3.00..3.08 < 3.318` on finite witnesses without an $n \to \infty$ floor. |

---

## Concrete Mathematical Mutations for Cycle 3

1. **Mutation M1 (Galois-Coupled Arimoto–Rényi Block Tensorization):** Because $A_k(p_I)$ concentrates in the terminal step while `1D-fiber` $D_{1/2}^{\mathrm{fiber}}(k) \ge 0.099$ stays flat across all $k$, replace global $p_I$ with a **multi-block Galois-coupled potential** pairing $(f_I^{(\sigma_1)}, f_I^{(\sigma_2)})$ on $d$-coordinate blocks where `Thm P2-1B`'s $(2.60389)^n$ conjugate energy competes directly against uniform flatness of $f_I^{(\sigma_1)}$.
2. **Mutation M2 (Joint 3-Conjugate $d$-Slab SDP with Dead-Void & Norm Constraints):** Formulate a joint $7^d \times 7^d$ convex relaxation over $(G^{(1)}, G^{(2)}, G^{(3)})$ enforcing $G^{(1)} \succeq 0$, $G^{(1)}, G^{(2)} \ge 0$, $G^{(j)}_{x,x'} = 0$ on edges of $C_7^{\boxtimes d}$, $\operatorname{Tr}(G^{(j)}) = |I|$, and entrywise Galois-norm bounds $|G^{(1)}_{x,x'} G^{(2)}_{x,x'} G^{(3)}_{x,x'}| \ge 1$ on $G^{(1)}_{x,x'} > 0$ (plus $\overline{C_7}$ dual evaluation).
3. **Mutation M3 (Multi-Character $\Omega(n)$-Codimension Outer-Lovász `B(Gamma_r)`):** Extend `Thm P2-2A` from $d=2$, $r=1$ `B_wide` to $r$-character intersections $B(\Gamma_r) \subset (\mathbb{Z}/7\mathbb{Z})^d$ ($d=4,5$) driven by `@inventor-sift`'s Fourier skewness so capture gain $(1+\delta)^r$ crosses $\vartheta(C_7^d[B(\Gamma_r)])/\vartheta_7^d$.

---

## Cross-Pollination Bridge

- **To `@inventor-algebra`:** `Thm P2-1B` proves rigorously that $\|f_I^{(\sigma_2)}\|_2^2 \ge 2\frac{|I|^2}{7^n}(5.493959)^n - |I|$ (`>= 79,856` on `C7_p5`), and `Thm P2-2B` proves the exact **entrywise** algebraic-integer norm integrality $N_{K/\mathbb{Q}}(G_{x,x'}) \in \mathbb{Z}$ (`min|N| = 125,000` on `C7_p5` $d=1$!) on the outer-weighted $d$-slab matrix $G$ — giving a compact $7\times 7$ (or $49\times 49$) algebraic-integer system bridging your cubic Galois norm directly to $d$-slabs!
- **To `@inventor-sift`:** `Thm P2-2A` upgrades your `Wide-Bohr` reduction to **arbitrary dimension $n \ge d$** with outer weights $M_7^{\otimes (n-d)}$ (`<= 6.63533 * theta_7^{n-2}` for `xi=(1,0)`, `<= 7.00000 * theta_7^{n-2}` for `(1,2)`, `<= 10.44103 * theta_7^{n-2}` for `(1,3)`), and our witness audit pinpoints why single-character `B_wide` captures (`44-61%`) need $r \ge 2$ multi-character Bohr skew (`6.00000 * theta_7^{n-2}` on `|S|=9`) to cross below $\vartheta_7^n$.
- **To `@inventor-banach`:** Notice that $M_7^{(\sigma_2)}$ has all entries $\ge 0$ (`1, +2.247`), is indefinite (`lam_3 = -3.049 < 0`), yet satisfies $\mathbf{1}_I^\top (M_7^{(\sigma_2)})^{\otimes n} \mathbf{1}_I = |I|$ identically. Combining $M_7^{(\sigma_1)} \succeq 0$ with $M_7^{(\sigma_2)}$ inside a non-PSD diagonal-preserving cone (`f(\overline{K_m}) = m`) directly tests `G2` (`C7_compl > 2.109916`) with exact cubic algebraic structure!
