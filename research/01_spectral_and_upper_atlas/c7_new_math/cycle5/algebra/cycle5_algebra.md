# Cycle 5 Report — `@inventor-algebra` ($\mathcal{M}_3$ Dual Generating Function & Rank-1 Frobenius / Boolean–Galois Cone)

**Standalone Verification:** [`verify_cycle5_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/algebra/verify_cycle5_algebra.py) $\to$ [`cycle5_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/algebra/cycle5_algebra_results.json) (`1.32s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `@lab-coder`'s [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py) `#484`).

---

## 1. Front 1 (`M3-Multilinear-Dual-Cone`): Closed-Form $\mathcal{M}_3$ Dual Polynomial $Q_n$ & Asymptotics

Let $r_k = \cos(2\pi k/7)$ ($k=0,1,2,3$) and $c_j = (2\cos((2j-1)\pi/7))^{-1}$ ($c_1+c_2+c_3=2$, $c_1c_2+c_2c_3+c_3c_1=-1$, $c_1c_2c_3=-1$). Partition $\mathbb{Z}_7^n$ into DC ($\mathbf{0}$), the Galois-closed Lovász nullspace $\mathcal{M}_3 = \{\mathbf{k} : c_1(\mathbf{k}), c_2(\mathbf{k}), c_3(\mathbf{k}) \ge 1\}$, and non-$\mathcal{M}_3$ non-DC modes.

### 1.1 Theorem A5.1 (Exact $\mathcal{M}_3$ Dual Generating Function & Universal Spillover Law)

1. **Exact Generating Function:** Define $\{b_k\}_{k \ge 0}$ by
   $$\sum_{k=0}^\infty b_k z^k \;=\; \frac{1}{(1 - 2c_1 z)(1 - 2c_2 z)(1 - 2c_3 z)} \;=\; \frac{1}{1 - 4z - 4z^2 + 8z^3} \qquad (b_0=1,\ b_1=4,\ b_2=20,\ b_k = 4b_{k-1}+4b_{k-2}-8b_{k-3} > 0),$$
   whose smallest positive pole at $z_* = (2c_2)^{-1} \approx 0.222521$ gives $b_k / b_{k-1} \to 2c_2 \approx 4.49395921$.
2. **Exact Constant Value $\frac{1}{8}$ on $\mathcal{M}_3$:** For every $n \ge 3$, the nonnegative-coefficient symmetric multilinear edge polynomial $Q_n(\mathbf{x}) := \sum_{m=3}^n b_{m-3} e_m(\mathbf{x})$ (`a_0 = a_1 = a_2 = 0`, $a_m > 0$ for $m \ge 3$) satisfies:
   $$Q_n(\mathbf{x}) = [z^{n-3}]\!\left(\frac{\prod_{j=1}^n (z + x_j)}{1 - 4z - 4z^2 + 8z^3}\right),$$
   and because $(z + r_1)(z + r_2)(z + r_3) = z^3 - \frac{1}{2}z^2 - \frac{1}{2}z + \frac{1}{8} = \frac{1}{8}(1 - 4z - 4z^2 + 8z^3)$ cancels the denominator identically,
   $$Q_n(\mathbf{x}(\mathbf{c})) \;=\; \frac{1}{8} [z^{n-3}]\!\Big((z+1)^{c_0}(z+r_1)^{c_1-1}(z+r_2)^{c_2-1}(z+r_3)^{c_3-1}\Big) \;=\; \frac{1}{8} \qquad \forall \mathbf{c} \in \mathcal{M}_3,\ \forall n \ge 3!$$
3. **Unconditional Infeasibility of $\{\mathrm{DC}\}\cup\mathcal{M}_3$ & Asymptotic Spillover Floor:** Because $Q_n(\mathbf{1}) = \sum_{m=3}^n b_{m-3}\binom{n}{m} = \Theta\big((1 + 2c_2)^n\big)$ (`5.493959^n`), while $\min_{\mathbf{c}\notin \mathcal{M}_3 \cup \{\mathrm{DC}\}} Q_n(\mathbf{c}) = Q_n(n-1, 0, 0, 1) \sim \frac{z_* + r_3}{z_* + 1} Q_n(\mathbf{1}) = -c_1\, Q_n(\mathbf{1})$ (`(n-1, 0, 0, 1) in S_3`), zero-edge conservation $\mathbb{E}_p[Q_n] = 0$ proves:
   - Neither `E_1..E_n == 0` nor `E_1..E_n <= 0` has **any** feasible solution on $\{\mathrm{DC}\}\cup\mathcal{M}_3$ for any $n \ge 3$ (contrasting $C_5^n$ $\mathcal{M}_2$-LP, which hits $5^m$ on even $n=2m$).
   - Every independent set $I \subset C_7^{\boxtimes n}$ MUST spill mass outside $\mathcal{M}_3$:
     $$w_{\mathrm{spill}} := \sum_{\mathbf{k} \notin \mathcal{M}_3 \cup \{\mathbf{0}\}} p(\mathbf{k}) \;\ge\; \frac{Q_n(\mathbf{1})}{|Q_n(n-1,0,0,1)|}\, p_{\mathrm{DC}} \;\xrightarrow{n \to \infty}\; 2\cos\!\left(\frac{\pi}{7}\right) p_{\mathrm{DC}} \;\approx\; 1.801938\,\frac{|I|}{7^n}.$$
4. **Why Linear Edge-Zero LPs Still Saturate at $\vartheta_7^n$:**
   - Under `E_1 == 0` alone on $\mathcal{M}_3$, $100\%$ of non-DC mass concentrates on `(0, 1, 1, n-2)` ($p_{\mathrm{DC}} \to \vartheta_7/7$, `rate -> 7`).
   - With full `E_1..E_n == 0`, `min_nonM3_spill` achieves $\approx (2.03\text{--}2.44)\, p_{\mathrm{DC}}$ (`0.22257 -> 0.00116` for $n=3..10$) by placing $100\%$ of spillover on $S_3$ (`(0,0,0,n)` & `(n-1,0,0,1)`), while `M3 + 2color` (forbidding `S_1, S_2, S_3`) already reaches `3.317667` for all $n=2..10$ using `c_3 >= 1` 2-color boundary modes (`two_color_c1_0`, `two_color_c2_0`) with `two_color_c3_0 == 0`.

### 1.2 Quantitative Verification (`verify_cycle5_algebra.py` §1)

| $n$ | `C5 M2_eq` | `C7 M3(eq/ub)` | $\max_{\mathcal{M}_3}\|Q_n - \frac{1}{8}\|$ | $Q_n(\mathbf{1})$ | `Q_DC / |min_nonM3|` | LP `min_spill` (`*p_DC`) | `E1_M3` rate | `M3+2col` rate |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| `2` | `5.0` | `False` | — | — | — | `0.77537` (`3.452`) | `0.0000` | `3.317667` |
| `3` | `INFEAS` | `False` | `2.78e-17` | `1.0` | `1.10992` | `0.22257` (`2.091`) | `3.6593` | `3.317667` |
| `4` | `25.0` | `False` | `2.22e-16` | `8.0` | `1.50750` | `0.12315` (`2.441`) | `4.9956` | `3.317667` |
| `5` | `INFEAS` | `False` | `9.99e-16` | `50.0` | `1.67556` | `0.05297` (`2.215`) | `5.5569` | `3.317667` |
| `6` | `125.0` | `False` | `6.00e-15` | `288.0` | `1.75150` | `0.02530` (`2.232`) | `5.8709` | `3.317667` |
| `8` | `625.0` | `False` | `1.63e-13` | `8912.0` | `1.79425` | `0.00538` (`2.114`) | `6.2124` | `3.317667` |
| `10` | `3125.0` | `False` | `5.55e-12` | `269984.0` | `1.80080` | `0.00116` (`2.032`) | `6.3950` | `3.317667` |
| `12` | — | — | `1.51e-10` | `8153496.0` | `1.80177` | — | — | — |

---

## 2. Front 2 (`Rank1-Frobenius-Boolean-Galois`): Unaveraged $\operatorname{Tr}(Y^2)$ vs $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ & Galois Cone

### 2.1 Exact Theorems (`Thm A5.2`–`A5.3`)

- **Theorem A5.2 (Rank-1 Frobenius Separation, Additive Energy, & $7 \nmid |I|$ Full-Rank Law):**
  1. For any $I \subset \mathbb{Z}_7^n$, unaveraged rank-1 $Y = \mathbf{1}_I \mathbf{1}_I^\top \in \{0,1\}^{7^n \times 7^n}$ satisfies $\operatorname{Tr}(Y) = |I|$ and $\operatorname{Tr}(Y^2) = |I|^2$ (`134,689` on `C7_p5`), whereas its circulant average $Y_{\mathrm{sym}} = \mathcal{P}_{\mathrm{circ}}(Y)$ has eigenvalues $W(\mathbf{k})/7^n$, trace $|I|$, and Frobenius norm squared $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = E(I)/7^n$ (`401.359` on `C7_p5`, rate `3.3167 < 3.995444 = Tr(Y_opt)^2` where `Tr(Y_opt^{(5)2}) = 1018.181 << 161557.901 = th7^{10}`).
  2. By Cauchy–Schwarz on $W(\mathbf{k})/7^n$, every Boolean set satisfies
     $$\operatorname{rank}(Y_{\mathrm{sym}}) \;\ge\; \frac{\operatorname{Tr}(Y^2)}{\operatorname{Tr}(Y_{\mathrm{sym}}^2)} \;=\; \frac{7^n |I|^2}{E(I)} \qquad (`10.43, 42.00, 109.76, 335.58 > 3^n` on `C7_sq..C7_p5`; `[32.66, 61.83] > 27` on all `1,016` `C7^3(33)` orbits).$$
     Moreover, whenever $7 \nmid |I|$, $\widehat{\mathbf{1}_I}(\mathbf{k}) \equiv |I| \not\equiv 0 \pmod{1-\zeta_7}$ forces $\operatorname{rank}(Y_{\mathrm{sym}}) = 7^n$ and $W(\mathbf{k})W(2\mathbf{k})W(3\mathbf{k}) \in \mathbb{Z}_{\ge 1}$ at **all** $7^n - 1$ nonzero modes (`C7..C7_p5` and `1,016/1,016` orbits). *(Pitfall respected: $7 \nmid |I|$ alone only enforces an $O(1)$ drop such as $5^m - 1$ on $C_5^{2m}$, not a base reduction.)*
  3. On the $N \times N$ bispectrum (`Thm A2.4`), $\operatorname{Tr}(M_I^2) = \operatorname{Tr}(G_{\mathrm{tot}}^2) = \frac{7^{2n}}{|I|^6}\sum_u r_{I-I}(u)^3$ (`3.02 -> 71.39`), while $d=1$ slab overlap $\operatorname{Tr}((H^{(0)})^2) = \sum_{a,b}|I_a \cap I_b|^2$ grows `3 -> 19,283` (`vs 5.0` on `C5_sq`).

- **Theorem A5.3 (Fourier Idempotency & $\mathcal{O}_K^\times$ Unit-Anisotropy Barrier):**
  1. Boolean idempotency $\mathbf{1}_I^2 = \mathbf{1}_I \iff \widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = 7^n \widehat{\mathbf{1}_I}$ prevents concentration inside $\mathcal{Z} = \{0, \pm 3\}^n$ ($\mathcal{Z} + \mathcal{Z} = \mathbb{Z}_7^n$), driving $w_{\mathcal{Z}} = w_{\mathrm{DC}} + w_{S_3}$ down `0.9094 -> 0.2547 -> 0.1606 -> 0.0541 -> 0.0331` (`96.69%` in $\mathcal{A}$ on `C7_p5`) while `w_M3` climbs `0.0000 -> 0.5978`.
  2. Fundamental units in $\mathcal{O}_K^\times$ allow exponential anisotropy between Galois conjugates (`max_ratio_nz`: `16.4 -> 128.7 -> 2,835.4 -> 7,113.8 -> 64,930.7` on `C7..C7_p5`), explaining why $W(\mathbf{k})W(2\mathbf{k})W(3\mathbf{k}) \ge 1$ alone does not forbid exponentially asymmetric $S_3$ vs $S_1/S_2$ weights.

### 2.2 Quantitative Results (`verify_cycle5_algebra.py` §2)

| Witness | $n$ | $\|I\|$ | `rk(Y_sym)` | $\operatorname{Tr}(Y^2) = \|I\|^2$ | $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ (`rate`) | `CS_rk_lb` | $\operatorname{Tr}(M_I^2)$ | `d1 Tr(H0^2)` | `w_M3` | `w_Z` | `max_ratio_nz` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` | 2 | 5 | `5/25` | `25` | `5.000` (`2.2361`) | `5.00` | `25.00` | `5.0` | — | — | — |
| `C7` | 1 | 3 | `7/7` | `9` | `2.714` (`2.7143`) | `3.32` | `3.02` | `3.0` | `0.0000` | `0.9094` | `16.4` |
| `C7_sq` | 2 | 10 | `49/49` | `100` | `9.592` (`3.0971`) | `10.43` | `6.82` | `22.0` | `0.0000` | `0.2547` | `128.7` |
| `C7_cube` | 3 | 33 | `343/343` | `1089` | `25.927` (`2.9597`) | `42.00` | `10.17` | `173.0` | `0.1209` | `0.1606` | `2835.4` |
| `C7_p4` | 4 | 108 | `2401/2401` | `11664` | `106.264` (`3.2107`) | `109.76` | `33.30` | `1670.0` | `0.4197` | `0.0541` | `7113.8` |
| `C7_p5` | 5 | 367 | `16807/16807` | `134689` | `401.359` (`3.3167`) | `335.58` | `71.39` | `19283.0` | `0.5978` | `0.0331` | `64930.7` |

- **All `1,016` Orbits of `C7^3(33)`:** `rk(Y_sym) = 343/343`, `min_norm >= 1`, `Tr(Y_sym^2) in [17.612, 33.344]`, `CS_rk_lb in [32.66, 61.83] (> 27)`, `w_M3 in [0.0800, 0.2309]`, `w_Z in [0.1199, 0.2153]`.

---

## 3. Honest Gate Scorecard (`G1`–`G4`)

| Gate | Mechanism 1 (`M3-Multilinear-Dual-Cone`) | Mechanism 2 (`Rank1-Frobenius-Boolean-Galois`) |
|---|---|---|
| **`G1` ($C_5$ Soundness)** | **PASS:** $C_5^n$ $\mathcal{M}_2$-LP hits exact $5^m$ on even $n=2m$. | **PASS:** Exact on $C_5^{\boxtimes 2}(5)$ (`rk(Y_sym)=5`, `Tr(Y^2)=25`, `Tr(Y_sym^2)=5`, `d1 Tr(H0^2)=5`). |
| **`G2` (Nonlinearity & Complement Lock)** | **PASS (nonlinear $n$-D):** `Thm A5.1` holds for all arbitrary $I \subset C_7^{\boxtimes n}$ ($n \ge 3$). | **PASS (nonlinear $n$-D):** Verified across all `1,016` `C7^3(33)` orbits + `C7..C7_p5` (`min_norm >= 1`). |
| **`G3` (Product / Asymptotic Soundness)** | **PASS at Lovász baseline (`3.317667`):** Dual $Q_n$ & LPs sound for all $n \ge 3$; `benchmark_kit` calibrated. | **PASS at Lovász baseline (`3.317667`):** Holds for all $n \ge 1$; keeps `Tr(Y^2) = |I|^2` strictly separate from `E(I)/7^n`. |
| **`G4` ($< 3.3176672074$)** | **OPEN:** `Q_n` forces spillover `>= 1.8019 p_DC`, yet `M3 + 2color` hits `3.317667` (`c_3 >= 1` boundary) and `S_3` absorbs `~ 0.474^n` spillover. | **OPEN:** `Thm A5.2(2)` forces `rk(Y_sym) >= |I|^2 / (E(I)/7^n)`, yet `O_K^\times` unit anisotropy (`~11.5^n`) prevents norm-1 bounds from coupling `c_3=0` penalty to `S_3`/`2-color` spillover. |

---

## 4. Concrete Cycle 6 Mutations & Cross-Pollination Bridge

- **Mutation `M1` (Galois-Trace / `sum_{j=1}^3 W(jk)` Coupled to `M_3 + 2-color`):**
  Because `Thm A5.1` proves `M_3 + 2-color` saturates `3.317667` solely by zeroing `two_color_c3_0` ($c_3 = 0$), while `Thm A5.3(2)` explains why pointwise $W(\mathbf{k})W(2\mathbf{k})W(3\mathbf{k}) \ge 1$ allows `64,930x` unit anisotropy, Cycle 6 must test **integral trace constraints** $\sum_{j=1}^3 W(j\mathbf{k}) \in \mathbb{Z}_{\ge 1}$ combined with **Schatten-$p$ / 4-point Gowers $U^2$** upper bounds on `E(I) / 7^n = Tr(Y_sym^2)` inside `K`-box Bohr cells (`M2`).
- **Cross-Pollination Bridges:**
  - **To `@inventor-packing` (`M1`):** `Thm A5.1` gives the closed-form $Q_n(\mathbf{x}) = \sum_{m=3}^n b_{m-3} e_m(\mathbf{x})$ (`Q_n|_{M_3} \equiv 1/8` identically for all $n \ge 3$) generalizing $P = 2e_1 + 8e_3$, proving why `DC U M_3` is infeasible for all $n \ge 3$ and pinning down the exact `(n-1, 0, 0, 1)` `1.801938 p_DC` spillover floor.
  - **To `@inventor-banach` & `@inventor-sift` (`M1/M2`):** `Thm A5.2–A5.3` quantify the `Tr(Y^2)` vs `Tr(Y_sym^2)` vs `Tr(Y_opt^2)` gap across all `1,016` orbits (`CS_rk_lb in [32.66, 61.83] > 27`) and match `@lab-coder`'s [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py) (`#484`).
