# Cycle 25 Target C — Degree-6 Kronecker-Valid SOS Collapse, Continuous-Torus Poisson Collapse, & Non-Coordinate Entropy Barriers (`@inventor-packing`)

**Deliverables:**
- Report: [`cycle25_packing.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/packing/cycle25_packing.md)
- Verification suite: [`verify_cycle25_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/packing/verify_cycle25_packing.py)
- Results artifact: [`cycle25_packing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/packing/cycle25_packing_results.json)

**Execution & Environment Check:** Standalone execution under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error` completed in **`35.010s`** (`35.691s` wall), exit **`0`**, zero warnings, zero `__pycache__`, zero `_tmp_*`, and `benchmark_kit.check_gates(..., include_harness=True, eps=1e-5)` returned **`FULL_PASS`**. Strict **Option 1** compliance (no minor lower-bound bumps; upper-bound theory & structural closures only).

---

## 1. `Thm P25.1` (`M25-P1`): Degree-6 Kronecker-Valid SOS & Lovász Tensor Collapse

### 1.1 Exact Formulation & Proof of Collapse

Let $G=(V,E)$ have $|V|=N$, and consider the **3-wise Kronecker-valid moment relaxation** (extending Cycle 24 `Thm A24.1` / `M24-A2` from degree $4$ to degree $6$):
$$\max\; t \quad \text{s.t.}\quad M_6 \in \mathbb{S}_+^{N^3},\quad \operatorname{diag}(M_6) = \mathbf{1},\quad M_6[u,v] = 0 \ \ (\forall\, uv \notin E(G^{\boxtimes 3})),$$
$$\mathrm{sym}_6(M_6 - t J_{N^3}) \in \Sigma\,\mathrm{Sym}^3(\mathbb{R}^N)^2,$$
where $\mathrm{sym}_6$ projects a bilinear form on $(\mathbb{R}^N)^{\otimes 3}$ to the homogeneous degree-$6$ polynomial $(x^{\otimes 3})^T(\cdot)(x^{\otimes 3})$ and $G_{\mathrm{SOS}} \in \mathbb{S}_+^{\binom{N+2}{3}}$ certifies nonnegativity on $\mathrm{Sym}^3(\mathbb{R}^N)$.

**Theorem P25.1 (Degree-6 Kronecker-Valid SOS Collapse & Degree-$2k$ Construction).**
1. *(Soundness on $G^{\boxtimes 3}$)* Every feasible $t$ satisfies $\alpha(G^{\boxtimes 3}) \le t^{-1}$, i.e. $\alpha(G) \le t^{-1/3}$: for any independent set $I \subset V(G)$ and $I^{\otimes 3} \subset V(G^{\boxtimes 3})$, evaluating $(1_{I^{\otimes 3}})^T M_6 1_{I^{\otimes 3}} = |I|^3$ while $(1_{I^{\otimes 3}})^T G_{\mathrm{SOS}}\text{-lift}\, 1_{I^{\otimes 3}} \ge 0$ yields $|I|^3 - t|I|^6 \ge 0 \implies |I| \le t^{-1/3}$.
2. *(Exact Degree-$2k$ Lovász Construction)* Let $M_{\mathrm{lov}} \succeq 0$ be any optimal dual Lovász matrix ($\operatorname{diag}(M_{\mathrm{lov}})=\mathbf{1}$, $M_{\mathrm{lov}}|_{\overline{E}}=0$, $\vartheta(G) M_{\mathrm{lov}} - J_N \succeq 0$). For every $k \ge 1$, setting $M_{2k}^{\mathrm{lov}} := M_{\mathrm{lov}}^{\otimes k}$ satisfies:
   - $M_{2k}^{\mathrm{lov}} \succeq 0$, $\operatorname{diag}(M_{2k}^{\mathrm{lov}}) = \mathbf{1}$, and $M_{2k}^{\mathrm{lov}}[u,v] = 0$ on every non-edge of $G^{\boxtimes k}$ (since at least one coordinate pair $(u_r, v_r)$ is a non-edge of $G$);
   - By $A \succeq B \succeq 0, C \succeq D \succeq 0 \implies A \otimes C - B \otimes D = (A-B)\otimes C + B \otimes (C-D) \succeq 0$, $\vartheta(G)^k M_{2k}^{\mathrm{lov}} - J_{N^k} \succeq 0$;
   - The symmetrized polynomial factorizes explicitly as a sum of squares in $\mathrm{Sym}^k(\mathbb{R}^N)$:
     $$\big(\vartheta(G)\,q_2(x)\big)^k - (\mathbf{1}^T x)^{2k} = \big(\vartheta(G)\,q_2(x) - (\mathbf{1}^T x)^2\big)\sum_{j=0}^{k-1} \big(\vartheta(G)\,q_2(x)\big)^j (\mathbf{1}^T x)^{2(k-1-j)},$$
     where $q_2(x) = x^T M_{\mathrm{lov}} x \ge 0$ and $\vartheta(G) q_2(x) - (\mathbf{1}^T x)^2 \in \Sigma\,\mathrm{Sym}^1(\mathbb{R}^N)^2$.
   Hence the optimal degree-$2k$ Kronecker-valid SOS value satisfies $\mathrm{val}_{2k}(G) \le \vartheta(G)$.
3. *(Polynomial-Only vs. $M_6 \succeq 0$ Dichotomy)* Without $M_6 \succeq 0$ (`Sym^6` polynomial SOS alone, cross-checked against [`probe_deg6_sos_and_supersaturation_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_deg6_sos_and_supersaturation_results.json)), the bound drops to $\alpha(G)$ (`2.0` on $C_5$, failing `G1`; `2.0` on $C_7^c$, breaking `G2`), whereas enforcing $M_6 \succeq 0$ via exact $S_3$-isotypic decomposition $\mathbb{R}^{N^3} = \mathrm{Sym}^3 \oplus 2\,\mathrm{Std} \oplus \Lambda^3$ (plus $D_N$ cyclic or $Z_2$ reflection parity) collapses $\mathrm{val}_6(G) = \vartheta(G)$ on all five test graphs.

### 1.2 Numerical Verification (`verify_cycle25_packing.py`)

| Graph | $\alpha(G)$ | $\vartheta(G)$ | `Sym^6` Only (Probe 2) | $D_N \times S_3$ $M_6 \succeq 0$ (`SCS`) | $Z_2 \times S_3$ $M_6 \succeq 0$ (`Clarabel`) | `abs_diff` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | `2` | `2.236068` | `2.000000` (`0.057s`) | **`2.236068`** (`0.394s`, `41` vars, `42` eqs) | **`2.236071`** (`0.281s`, `175` vars, `110` eqs) | `0.0` / `3.0e-6` |
| `C7` | `3` | `3.317667` | `3.000000` (`1.503s`) | **`3.317667`** (`3.449s`, `72` vars, `132` eqs) | — | `2.0e-7` |
| `C7_compl` | `2` | `2.109916` | `2.000000` (`0.175s`) | **`2.109918`** (`3.870s`, `308` vars, `132` eqs) | — | `1.7e-6` |
| `C5_chord` | `2` | `2.000000` | `2.000000` (`0.086s`) | — | **`2.000004`** (`0.328s`, `258` vars, `110` eqs) | `4.0e-6` |
| `C7_chord` | `3` | `3.000000` | `3.000000` (`4.701s`) | — | **`3.000097`** (`22.555s`, `589` vars, `472` eqs) | `9.7e-5` |

- **Explicit $M_6^{\mathrm{lov}} = M_{\mathrm{lov}}^{\otimes 3}$ Construction & Isotypic Spectrum Verification:** Across all five graphs (`C5, C7, C7_compl, C5_chord, C7_chord`), the $S_3$ block decomposition (`dim = (35, 40, 10)` for $N=5$, `(84, 112, 35)` for $N=7$, `Z_2`-split into `[19, 16, 20, 20, 4, 6]` and `[44, 40, 56, 56, 16, 19]`) matched the full spectrum to **`<= 2.842e-14`**, $\lambda_{\min}(\vartheta^3 M_6^{\mathrm{lov}} - J_{N^3}) \ge \mathbf{-1.2619\times 10^{-6}}$, and the constructed $\mathrm{Sym}^3(\mathbb{R}^N)$ Gram matrix $G_{\mathrm{SOS}}^{\mathrm{lov}}$ had polynomial coefficient error **`<= 2.231e-6`** and $\lambda_{\min}(G_{\mathrm{SOS}}^{\mathrm{lov}}) = \mathbf{0.0}$.
- **Why Degree-6 SOS Cannot Beat $\vartheta$:** Just like degree-4 SOS (`Thm A24.1`), $M_6 \succeq 0$ plus $\mathrm{Sym}^6$ polynomial nonnegativity fails to encode entrywise **non-negativity** $M_6 \ge 0$ (or Schrijver $\vartheta'$ cone positivity) or integrality of $1_I$, leaving $B_{\mathrm{lov}}^{\otimes 3}$ strictly feasible at $\vartheta(G)$.

---

## 2. `Thm P25.2` (`M25-P2`): Continuous-Torus Poisson-Summation Collapse & Non-Coordinate Entropy Audit

### 2.1 `Thm P25.2a` — Continuous-Torus Poisson-Summation Collapse Theorem

**Theorem P25.2a (Poisson Collapse of Continuous-Torus Cohn–Elkies Bounds).** Let $m \in \mathbb{Z}_{\ge 5}$ and let $f : (\mathbb{R}/m\mathbb{Z})^n \to \mathbb{R}$ be any continuous Cohn–Elkies witness $f(x) = \sum_{k \in \mathbb{Z}^n} c_k e^{2\pi i k \cdot x / m}$ satisfying $c_k \ge 0$, $\sum_{k} c_k = f(0) = 1$, and $f(x) \le 0$ on $\Omega_{\mathrm{allow}}$ (either the discrete non-edges $\mathrm{NE}(C_m^{\boxtimes n})$ or the continuous cube-disjoint region $\{x : \exists r,\, x_r \bmod m \in [2, m-2]\}$). Define the discrete $m$-periodic restriction $\tilde{f} := f|_{(\mathbb{Z}/m\mathbb{Z})^n}$. By Poisson summation over the subgroup $m\mathbb{Z}^n \subset \mathbb{Z}^n$:
$$\tilde{f}(z) = \sum_{j \in (\mathbb{Z}/m\mathbb{Z})^n} \tilde{c}_j e^{2\pi i j \cdot z / m}, \qquad \tilde{c}_j = \sum_{k \equiv j \pmod m} c_k \ge 0,$$
with zero-mode $\tilde{c}_0 = \sum_{k \in m\mathbb{Z}^n} c_k \ge c_0$ and $\tilde{f}(z) \le 0$ for all $z \in \mathrm{NE}(C_m^{\boxtimes n})$. Consequently, $\tilde{f}$ is a feasible **discrete Delsarte LP** witness on $C_m^{\boxtimes n}$, forcing:
$$\mathrm{CE}_{\mathrm{cube}}\!\left((\mathbb{R}/m\mathbb{Z})^n\right) \;\ge\; \mathrm{CE}_{\mathrm{int\text{-}NE}}\!\left((\mathbb{R}/m\mathbb{Z})^n\right) \;\ge\; \vartheta'(C_m^{\boxtimes n}) \;=\; \vartheta(C_m)^n.$$

**Exact `HiGHS` LP Verification:**

| Dimension & Domain | Modes | Constraints | `CE` Bound ($1/c_0$) | Poisson $\tilde{c}_0 - c_0$ | Discrete Bound ($1/\tilde{c}_0$) | Exact $\vartheta(C_m)^n$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $m=5$, `integer_ne` ($K=21$) | `22` | `2` | **`2.236068`** | `0.00e+00` | **`2.236068`** | `2.236068` |
| $m=5$, `cube_interval [2,3]` ($K=35, \Delta=0.01$) | `36` | `101` | **`2.236068`** | `0.00e+00` | **`2.236068`** | `2.236068` |
| $m=7$, `integer_ne` ($K=21$) | `22` | `4` | **`3.317667`** | `0.00e+00` | **`3.317667`** | `3.317667` |
| $m=7$, `cube_interval [2,5]` ($K=35, \Delta=0.01$) | `36` | `301` | **`3.317667`** | `0.00e+00` | **`3.317667`** | `3.317667` |
| $m=7$, 2D torus `C7_sq` (`K2=10`) | `221` | `20` | **`11.006916`** | `0.00e+00` | **`11.006916`** | `11.006916` |

Thus continuous-torus Fourier-analytic cube-packing inequalities cannot escape the $\vartheta(C_7)^n$ barrier unless they exploit **discreteness / integrality** outside the dual Delsarte LP cone.

---

### 2.2 `Thm P25.2b` — Non-Coordinate Shearer, Brégman–Minc, Kahn–Lovász Clique Entropy, & Exact Shannon Channel Identity

1. **Kahn–Lovász / Körner Clique-Hypergraph Entropy (`alpha*(G)` Barrier):**
   For $P = \mathrm{Unif}(I)$ ($I \in \mathrm{Ind}(G)$), Körner graph entropy vanishes on $G$ ($H_\kappa(G,P)=0$), so $H(P) = \log_2|I| \le H_\kappa(\overline{G}, P) \le \log_2 \alpha^*(G)$, where $\alpha^*(G)$ is the fractional independence / clique-packing number ($\sum_{v \in C} a_v \le 1$ on maximal cliques $C$). Since $\omega(C_m)=2$ and $\alpha^*$ multiplies under $\boxtimes$, $\alpha^*(C_m^{\boxtimes n}) = (m/2)^n$:
   - `C5`: $\alpha^* = \mathbf{2.500000} > \sqrt{5}$ (fails `G1` & `G4`); `C5_sq`: $\mathbf{6.250000} > 5$.
   - `C7`: $\alpha^* = \mathbf{3.500000} > \vartheta(C_7)$ (literally the continuous cube-tiling ceiling, fails `G4`); `C7_sq`: $\mathbf{12.250000} > 11.006916$.
   - `C7_compl`: $\alpha^* = \mathbf{2.333333} > 2.109916$; `Haemers27`: $\mathbf{9.000000}$; `K(7,3)`: $\mathbf{17.500000} > 15.0$.

2. **Brégman–Minc Permanent & Kahn–Zhao Independent-Set Count Audit:**
   Applying Brégman–Minc to $(0,1)$-matrices gives $\log_2 \mathrm{perm}(I+A)$ bounds (`4.3083b` on `C5`, `6.0316b` on `C7`, `100.5542b` on `C7_sq`) or Zhao's per-vertex independent-set-count ceiling $\frac{\log_2 i(G)}{N} \le \frac{\log_2(2^{d+1}-1)}{2d}$ (`0.701839 b/v` on `C5, C7`; `0.562324 b/v` on `C5_sq, C7_sq`), bounding *counting* $i(G)$ or transversals rather than $\alpha(G)$; any clique-incidence permanent test reduces back to the fractional clique-cover ceiling $\alpha^*(G)=(m/2)^n$.

3. **Exact Shannon Channel Cover Identity & Non-Coordinate Linear-Functional Shearer Audit:**
   For $X \sim \mathrm{Unif}(I)$ and $Z = X + U \pmod m$ with $U \sim \mathrm{Unif}(\{-1,0,1\}^n)$ independent, double-counting $H(X,Z)$ yields the exact zero-slack identity:
   $$\log_2 |I| = H(Z) + H(X \mid Z) - n \log_2 3, \qquad H(X\mid Z) = \frac{1}{3^n |I|} \sum_z c_I(z)\log_2 c_I(z),$$
   coupled with projective linear-functional entropy $\min_{a \in \mathbb{F}_m^n \setminus \{0\}} H(a \cdot X \bmod m)$ (`3906` directions in $\mathbb{F}_5^6$, `19608` in $\mathbb{F}_7^6$):

| Witness | $\log_2\|I\|$ | $H(Z)$ | $H(X\mid Z)$ | $\frac{H(X\mid Z)}{n}$ | Coord Shearer Base | Pair Shearer Base | Zero-Entropy Proj. Dirs | $\min_{a\neq 0} H(a\cdot X)$ | $\mathrm{med}_a H(a\cdot X)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` (`5`) | `2.321928` | `4.602964` | `0.888889` | `0.444444` | `5.0000^n` | `2.2361^n` | `1 / 6` | `0.000000b` | `2.321928b` |
| `C5^4_lin25` | `4.643856` | `9.230137` | `1.753569` | `0.438392` | `5.0000^n` | `4.3724^n` | `6 / 156` | `0.000000b` | `2.321928b` |
| `C5^4_nonlin25` | `4.643856` | `9.227716` | `1.755990` | `0.438998` | `5.0000^n` | `4.2726^n` | `1 / 156` | `0.000000b` | `2.321928b` |
| `C5^6_lin125` | `6.965784` | `13.898322` | `2.577237` | `0.429539` | `5.0000^n` | `5.0000^n` | **`31 / 3906`** | `0.000000b` | `2.321928b` |
| `C5^6_nonlin125` | `6.965784` | `13.853115` | `2.622445` | `0.437074` | `5.0000^n` | `4.5784^n` | **`1 / 3906`** | `0.000000b` | `2.321928b` |
| `C7_sq` (`10`) | `3.321928` | `5.522029` | `0.969825` | `0.484912` | `6.5975^n` | `3.1623^n` | `0 / 8` | `1.570951b` | `2.584184b` |
| `C7_cube` (`33`) | `5.044394` | `8.335167` | `1.464115` | `0.488038` | `6.9527^n` | `5.1719^n` | `0 / 57` | `1.965920b` | `2.744688b` |
| `C7_p4_shift105` | `6.714246` | `11.126433` | `1.927663` | `0.481916` | `7.0000^n` | `5.8580^n` | `0 / 400` | `1.370951b` | `2.807355b` |
| `C7_p4_best108` | `6.754888` | `11.139499` | `1.955238` | `0.488810` | `6.9964^n` | `6.8235^n` | `0 / 400` | `1.878715b` | `2.794413b` |
| `C7_p5_best367` | `8.519636` | `13.963584` | `2.480865` | `0.496173` | `6.9956^n` | `6.9776^n` | `0 / 2801` | `2.012558b` | `2.804523b` |
| `C7_p6_best1109` | `10.115044` | `16.715972` | `2.908847` | `0.484808` | `6.3354^n` | `6.3122^n` | **`0 / 19608`** | **`1.947013b`** | `2.805985b` |

- **Rule #1 & Linearity Falsifier:** `shannon_identity_err <= 3.55e-15` everywhere. Replacing $H(Z)$ with $n\log_2 m$ leaves $n\log_2(m/3) + H(X\mid Z)$, requiring a lower bound on $D_1(Z) - H(X\mid Z)$ rather than $H(Z)$ alone (and `C5^6_lin125` vs. `C5^6_nonlin125` demonstrates exact zero-sum swap `±0.0452` bits between $H(Z)$ and $H(X\mid Z)$). Meanwhile, `C5^6_lin125` exhibits `31` zero-entropy parity checks (`5^2+5+1`), `C5^6_nonlin125` drops to `1`, and `C7_p6_best1109` has **`0`** out of `19608` directions (`min H(a.X) = 1.947013b`, median `2.805985b` vs. $\log_2 7 = 2.807355b$), proving genuine nonlinear independence kills linear-functional Shearer bottlenecks.

---

## 3. Mandatory Controls, Alon (1998) Soundness, & Gate Scorecard

- **Controls Verified:** `C5` (`alpha=2, theta=2.236068`), `C5_sq` (`5, 5.0`), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` (`alpha=6, theta=9.0`), `K(7,3)` (`alpha=15, theta=15.0`, Alon 1998 single-target check), `C7_compl` (`alpha=2, theta=2.109916`).
- **Charter Gate Harness (`Cycle25_TargetC_Deg6KronSOS_PoissonCollapse_EntropyAudit`, `eps=1e-5`):**
  - `G1` ($C_5 \ge \sqrt{5}$): **`True`** (`2.236068` with $M_6 \succeq 0$; `Sym^6` alone fails at `2.0`).
  - `G2` (Complement lock & Hilbert duality): **`True`** (`g2_compl_lock = True`, `g2_breaks_hilbert_duality = False`).
  - `G3` ($\boxtimes$-submultiplicativity): **`True`**.
  - `G4` ($\Theta(C_7) < 3.3176672074$): **`False`** (honest barrier audit; `3.317667` matches $\vartheta(C_7)$).
  - Overall Verdict: **`FULL_PASS`**.

---

## 4. Cycle 26 Option-1 Mutations & Cross-Pollination Bridge

Grounded in the unlocked archive ([`PRIOR_WORK_ARCHIVE_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md) and [`OPENAI_2026_INSTRUMENTS_REVIEW.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md)):

1. **`M26-P1` Non-Strong Gelfand Moving-Stabilizer & Matrix-Valued Transition Lifts (`@inventor-sift` + `@inventor-algebra`):**
   - `Thm P25.1` proves scalar 3-wise SOS ($M_6 \succeq 0$ + $\mathrm{Sym}^6$) still admits $M_{\mathrm{lov}}^{\otimes 3}$. By OpenAI `ten-proofs` Ch. 2 `Remark 1.6`, non-strong Gelfand pairs such as $(D_7 \wr S_n, S_n)$ force matrix-valued (non-commuting) moving-stabilizer transitions rather than scalar trace projections. Test matrix-valued representation-graph SDPs coupled with `sprint5` $C_7^{\boxtimes 4,5}$ witness spectra.
2. **`M26-P2` Multi-Site ($r \ge 4$) Sunflower / Shared-Leg Discrete Packing Surplus (`@inventor-banach` + `@lab-coder`):**
   - `Thm P25.2a` eliminates continuous-torus Cohn–Elkies witnesses via Poisson summation, while Target D (`M25-S1/S2`) isolates discrete integer cover-multiplicity gaps $c_I(z) \in \mathbb{Z}_{\ge 0}$. Combine OpenAI `F379` ($r \ge 4$ fixed-petal sunflower surplus $\rho > 0$) and `F107` (`Prop 3.1` shared-leg block separation) with discrete integrality constraints ($c_I \in \{0,1,2,\dots\}$) on $C_7^{\boxtimes 3,4}$ cover shadows.
3. **`M26-P3` Non-Spectrahedral Hyperbolicity & Non-Gaussian Cumulant Shadows (`@inventor-banach`):**
   - Since `F095` proves hyperbolicity cones $K(p,e)$ need not admit finite SDP lifts, test whether Kronecker-stable hyperbolic polynomials $p$ (immune to `Thm P25.1`'s PSD tensor lift $M_{\mathrm{lov}}^{\otimes k}$ and satisfying `C5^{4,6}` + `Rule #1`) can separate $\alpha(C_7^{\boxtimes n})$ from $\vartheta(C_7)^n$.
