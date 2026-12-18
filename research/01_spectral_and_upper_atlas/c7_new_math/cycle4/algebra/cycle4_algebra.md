# Cycle 4 Report — `@inventor-algebra` (7-Slice Multi-Block $\mathbf{W}_{\mathbf{m}}$ + $S_{\mathcal{A}\mathcal{A}}$ Transition & Lorentzian Audit)

**Standalone Verification:** [`verify_cycle4_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/algebra/verify_cycle4_algebra.py) $\to$ [`cycle4_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/algebra/cycle4_algebra_results.json) (`1.48s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py), and [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py) `#473`).

---

## 1. Mechanism 1 (`7-Slice-MultiBlock-SAA`): Recursive 7-Slice Transition, Multi-Block $\mathbf{W}_{\mathbf{m}} \succeq 0$, & `Thm A2.4` $S_{\mathcal{A}\mathcal{A}}$

Decompose an arbitrary independent set $I = \bigsqcup_{a \in \mathbb{Z}/m\mathbb{Z}} \{a\} \times I_a \subset (\mathbb{Z}/m\mathbb{Z})^n$ ($m \in \{5, 7\}$) with adjacent independent pair-unions $U_a := I_a \sqcup I_{a+1} \subset (\mathbb{Z}/m\mathbb{Z})^{n-1}$.

### 1.1 Exact Theorems (`Thm A4.1`–`A4.2`)

- **Theorem A4.1 (Exact Parseval Pair-Union Spectral Law & Slice Shell-Polynomial Recursion):**
  1. For any symmetric $(n-1)$-D spectral operator $K^{(n-1)} = \sum_{\xi} \kappa(\xi)\Pi_\xi$, summing across all $m$ adjacent pair-unions $U_a$ gives:
     $$\sum_{a=0}^{m-1} \mathbf{1}_{U_a}^\top K^{(n-1)}\mathbf{1}_{U_a} \;=\; \frac{1}{m}\sum_{\omega_1=0}^{m-1} 4\cos^2\!\left(\frac{\pi \omega_1}{m}\right) \sum_{\xi \in (\mathbb{Z}/m\mathbb{Z})^{n-1}} \kappa(\xi)\,\frac{|\widehat{\mathbf{1}_I}(\omega_1, \xi)|^2}{m^{n-1}}.$$
     On $C_7$, Lovász's primal coordinate frequency $\omega_1 = \pm 3$ is damped by $4\cos^2(3\pi/7) = 0.198062$ vs $4.000000$ at DC ($\omega_1 = 0$), a `20.2x` primal-shell suppression.
  2. Pointwise at every $(a, y) \in \mathbb{Z}/m\mathbb{Z} \times (\mathbb{Z}/m\mathbb{Z})^{n-1}$, $P_{(a, y)}^{(I)}(t) = P_y^{(I_a)}(t) + t\big(P_y^{(I_{a-1})}(t) + P_y^{(I_{a+1})}(t)\big)$, yielding the exact second-moment slice transition
     $$\mathbb{E}_x\big[P_x^{(I)}(c_1)^2\big] = \frac{1}{m}\operatorname{Tr}\!\big(M_{c_1}^2\, G^{(2)}\big), \qquad \sum_{a=0}^{m-1}\mathbb{E}_y\big[P_y^{(U_a)}(c_1)^2\big] = \operatorname{Tr}\!\big((2I_m + A_{C_m}) G^{(2)}\big),$$
     where $G^{(2)}_{a,b} = \frac{1}{m^{n-1}} \mathbf{1}_{I_a}^\top (M_{c_1}^2)^{\otimes(n-1)}\mathbf{1}_{I_b}$ lies inside `Thm A3.3`'s Fourier-Type Tensor Cone ($\mathbf{W}_{\mathbf{m}} \succeq 0$).
  3. **Size-Only 7-Slice Transition Obstruction:** Because $\sum_{a=0}^{m-1} |U_a| = 2|I|$, every balanced independent set (including `C5_sq` and `C7_sq..C7_p5`) has $|I| / \mathrm{avg}_a|U_a| = \frac{m}{2}$ (`2.5 > sqrt(5)` on $C_5$, `3.5 > theta_7` on $C_7$). Hence no pure slice-size recursion on $(|I_a|, |U_a|)$ can achieve contraction `< 3.317667` (or `<= sqrt(5)` on $C_5$) without non-adjacent slice correlations $G^{(t)}_{a, b}$.

- **Theorem A4.2 (Multi-Block $d=2$ $\mathbf{W}_{\mathbf{m}} \succeq 0$ SDP & `Thm A2.4` $S_{\mathcal{A}\mathcal{A}}$ Transition Audit):**
  1. Across `C7_sq..C7_p5`, `Thm A2.4`'s forced Schur complement rank $\operatorname{rank}(S_{\mathcal{A}\mathcal{A}}) = |I| - 3^n$ (`1 -> 124`) propagates into the adjacent pair-unions $U_a$ (`rk_S(U_a)` reaching `3..4` on `C7_p4` and `19..26` on `C7_p5` with `Tr(S_AA(U_a))/Tr(M) in [0.1342, 0.2131]`), while $G_{\mathrm{tot}}$'s bottom $|I| - 3^n$ eigenvalue sum grows `0.0432 -> 2.6428` (`0.88% -> 5.77%` of `Tr(G_tot)`).
  2. Solving the $\mathbb{Z}_7^2$-reduced $d=2$ (`49x49`) Fourier-Cone $\mathbf{W}_{\mathbf{m}} \succeq 0$ SDP with Rank-1 DC Anchor and $\alpha(C_7^{\boxtimes 2} \setminus N[0]) = 9$ packing proves strict infeasibility at $m_{\mathrm{out}} = 1$ ($n=3$) for $|I| = \vartheta_7^3$, yet returns to `11.006916 = theta_7^2` at $m_{\mathrm{out}} = 2, 3$ ($n=4, 5$).
  3. **Extensive Additive-Sum Trap Clarified:** Even proving $\mathrm{avg}_r 2(\lambda_1(r) + \lambda_2(r)) \ge 0.05$ (so the coordinate sum $\sum_{r=1}^n 2(\lambda_1(r)+\lambda_2(r)) \ge 0.05\,n$ is genuinely $\Omega(n)$) inside `Thm P3-1B` yields only $|I| \le 0.9623\,\vartheta_7^n$ (`3.2860 -> 3.2958` at $n=4..6$ in `cycle3_algebra_results.json`), because averaging a per-coordinate linear subtraction leaves the base `3.317667` unchanged. Moreover, the fake $w_{\mathcal{S}_1^*} = 0$ solution at $n \ge 4$ already places `~83%` of $L^2$ weight in $\mathcal{Z}_{\mathrm{mix}} \subset \mathcal{A}$, satisfying `Tr(S_AA) <= Tr(M_AA)` (`2.64 <= 16.41` at $n=4$).

### 1.2 Quantitative Results (`verify_cycle4_algebra.py` §1)

| Witness | $n$ | $\|I\|$ | $\|U_a\|$ range | $N/\mathrm{avg}\|U_a\|$ | `E2_err` | `U_err` | Full `rk_S` | `G_tot` bottom sum (`frac Tr`) | Unions `rk_S` | Unions `Tr(S)/Tr(M)` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| `C5_sq` | 2 | 5 | `[2, 2]` | `2.500` | `6.7e-16` | `0.0e+00` | `0` | `0.0000` (`0.0000`) | `[0..0]` | `[0.0000, 0.0000]` |
| `C7_sq` | 2 | 10 | `[2, 3]` | `3.500` | `4.4e-16` | `2.7e-15` | `1` | `0.0432` (`0.0088`) | `[0..0]` | `[0.0000, 0.0000]` |
| `C7_cube` | 3 | 33 | `[9, 10]` | `3.500` | `5.6e-16` | `3.6e-15` | `6` | `0.4739` (`0.0456`) | `[0,0,1,0,1,1,0]` | `[0.0000, 0.1133]` |
| `C7_p4` | 4 | 108 | `[30, 31]` | `3.500` | `7.8e-16` | `3.6e-15` | `27` | `0.8972` (`0.0404`) | `[4,4,4,3,4,4,4]` | `[0.0550, 0.1088]` |
| `C7_p5` | 5 | 367 | `[100, 107]` | `3.500` | `1.0e-15` | `3.6e-15` | `124` | `2.6428` (`0.0577`) | `[26,24,24,26,24,19,24]` | `[0.1342, 0.2131]` |

- **All `1,016` Orbits of `C7^3(33)`:** `max_U_law_err = 1.8e-15`, `max|U_a| = 10`, `G_tot_bottom_6 in [0.2005, 0.8504]`.
- **$d=2$ (`49x49`) Multi-Block SDP:** `m_out=1 (n=3)` free `= 10.549581`, Rank-1 at $\vartheta_7^3$ **infeasible**; `m_out=2 (n=4)` `= 11.006916`; `m_out=3 (n=5)` `= 11.006916`.

---

## 2. Mechanism 2 (`Lorentzian-HardCore-Capacity`): Non-Lorentzian Obstruction & Hard-Core Thresholds

Bridging directly to `@lab-coder`'s [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py) (`#473`):

### 2.1 Exact Theorems (`Thm A4.3`–`A4.4`)

- **Theorem A4.3 (Non-Lorentzian Obstruction for $\widetilde{P}_G^{(d)}$):**
  The homogenized multivariate independence polynomial $\widetilde{P}_G^{(d)}(x_0, x_1, \dots, x_n) = \sum_{I \in \mathcal{I}(G)} x_0^{d - |I|} \prod_{i \in I} x_i$ ($d = \alpha(G)$) is **never** Lorentzian under any positive vertex rescaling $x_i \mapsto w_i x_i$ ($w_i > 0$) whenever $G$ contains an induced $P_3$ (i.e., is not a disjoint union of cliques):
  1. **$M$-Convexity Failure:** On $C_5$, $I_1 = \{0, 2\}$ ($e_1 = (0,1,0,1,0,0)$) and $I_2 = \{1, 3\}$ ($e_2 = (0,0,1,0,1,0)$) have $e_1[1] > e_2[1]$, yet dropping $v_0$ leaves $\{2\}$, which is adjacent in $C_5$ to both $v_1$ and $v_3$ (`A[2,1] = A[2,3] = 1`), violating the symmetric exchange property.
  2. **Spectral Inertia Obstruction:** The $(d-2)$-th $x_0$-derivative Hessian $H_0 = \begin{pmatrix} d(d-1) & (d-1)\mathbf{1}^\top \\ (d-1)\mathbf{1} & A(\overline{G}) \end{pmatrix}$ satisfies $H_0|_{\mathbf{1}^\perp} = -I - A(G)|_{\mathbf{1}^\perp}$, so $n_+(H_0) \ge \#\{\lambda_k(A(G)) < -1\}$ (`n_+ = 3` on $C_5, C_7, \overline{C_7}$ and `n_+ = 13` on $C_5^{\boxtimes 2}$, vs `0, 0, 1` on $K_2, K_3, \overline{K_3}$). Positive diagonal rescaling preserves inertia by Sylvester's theorem.
  3. **Circulant Skew Hyperbolic Obstruction:** Adding any nonzero skew circulant $S_{\mathrm{skew}}$ to $G_u(C_7)$ introduces imaginary eigenvalues (`max|Im| = 0.097493` at $\varepsilon = 0.05$), while upper-triangular matrices in $\mathcal{M}(G)$ have spectrum $\{1\}^n$ blind to $G$.

- **Theorem A4.4 (Hard-Core Capacity `G3`/`G1`/`G4` Mutually Exclusive Window):**
  Although univariate $I_G(t)$ is real-rooted and ultra-log-concave on `C5, C7, C7_compl, C5_sq`, and `C7_sq` (`1,796,859` sets), the calibrated hard-core capacity $F_{\mathrm{HC}}(G; \lambda) := \frac{\log I_G(\lambda)}{\log(1 + \lambda)} \ge \alpha(G)$ (`F_HC(overline{K_m}) = m` exact) **cannot** simultaneously pass `G3` and `G4`:
  - `G3` fails on $C_5^{\boxtimes 2}$ at $\lambda_{\mathrm{crit}}(C_5^{\boxtimes 2}) = 57.91138650$ (where $F_{\mathrm{HC}}(C_7) = 3.473203 > 3.317667$) and on $C_7^{\boxtimes 2}$ at $\lambda_{\mathrm{crit}}(C_7^{\boxtimes 2}) = 169.34168486$ (where $F_{\mathrm{HC}}(C_7) = 3.377597 > 3.317667$).
  - As $\lambda \to \infty$, $F_{\mathrm{HC}}(G; \lambda) \to \alpha(G)$ violates `G1` ($C_5: 2 < \sqrt{5}$; already `2.23281 < sqrt(5)` at $\lambda = 1000$).

### 2.2 Quantitative Results (`verify_cycle4_algebra.py` §2)

| $\lambda$ | `F_HC(C5)` | `F_HC(C5_sq)` vs `C5^2` | `G1` | `G3 (C5_sq)` | `F_HC(C7)` | `F_HC(C7_sq)` vs `C7^2` | `G3 (C7_sq)` | `F_HC(C7_compl)` | `G4` |
|---:|---:|---:|:---:|:---:|---:|---:|:---:|---:|:---:|
| `1.0` | `3.45943` | `10.46250 <= 11.96767` | PASS | PASS | `4.85798` | `20.77705 <= 23.59998` | PASS | `3.90689` | FAIL |
| `50.0` | `2.40432` | `5.75797 <= 5.78075` | PASS | PASS | `3.48988` | `11.96335 <= 12.17924` | PASS | `2.48989` | FAIL |
| `57.9114` | `2.39067` | `5.71529 == 5.71529` | PASS | BOUNDARY | `3.47320` | `11.87621 <= 12.06314` | PASS | `2.47321` | FAIL |
| `100.0` | `2.34658` | `5.58740 > 5.50644` | PASS | **FAIL** | `3.41948` | `11.60569 <= 11.69286` | PASS | `2.41949` | FAIL |
| `169.3417` | `2.31211` | `5.49964 > 5.34585` | PASS | **FAIL** | `3.37760` | `11.40816 == 11.40816` | BOUNDARY | `2.37760` | FAIL |
| `1000.0` | `2.23281` | `5.34066 > 4.98545` | **FAIL** | **FAIL** | `3.28151` | `11.00704 > 10.76833` | **FAIL** | `2.28151` | PASS |

---

## 3. Honest Gate Scorecard (`G1`–`G4`)

| Gate | Mechanism 1 (`7-Slice-MultiBlock-SAA`) | Mechanism 2 (`Lorentzian-HardCore-Capacity`) |
|---|---|---|
| **`G1` ($C_5$ Soundness)** | **PASS:** Exact on $C_5^{\boxtimes 2}(5)$ (`rk_S=0`, `G_tot_bot=0`, `E_g1_sq=1.0`, `N/avg|U|=2.5`). | **PASS ($\lambda \le 57.91$)** / **FAIL ($\lambda = 1000$)** (`2.23281 < sqrt(5)`). |
| **`G2` (Nonlinearity & Complement Lock)** | **PASS (nonlinear $n$-D):** `Thm A4.1–A4.2` verified across all `1,016` `C7^3(33)` orbits + `C7^2..C7^5` (`rk_S(U_a)` up to `26`). | **PASS ($\lambda \le 57.91$):** `F_HC(C7_compl; 50) = 2.48989 > 2.109916`, `C7*C7_compl = 8.6894 >= 7`. |
| **`G3` (Product / Asymptotic Soundness)** | **PASS at Lovász baseline (`3.317667`):** `d=2` Rank-1 $\mathbf{W}_{\mathbf{m}}$ SDP infeasible at $n=3$ (`th7^3`), tight at $n=4, 5$. | **FAIL for `G4`-capable $\lambda$:** Breaks `G3` on `C5_sq` above $\lambda = 57.9114$ (`F_HC(C7) = 3.4732`) and on `C7_sq` above $\lambda = 169.3417$. |
| **`G4` ($< 3.3176672074$)** | **OPEN:** `Thm A4.1(3)` rules out size-only $(|I_a|, |U_a|)$ contraction (`3.5 > 3.3177`), and additive `Thm P3-1B` sums yield only `0.9623 * th7^n`. | **NO-GO (for $\widetilde{P}_G^{(d)}$ Lorentzian & `F_HC`):** Mutually exclusive `G3` vs `G4` window (`3.4732 > 3.3177`). |

---

## 4. Concrete Cycle 5 Mutations & Cross-Pollination Bridge

- **Mutation `M1` (Multiplicative Tensorization Over $k$-Coordinate Blocks Rather Than Additive `sum_r`):**
  Since `Thm A4.2(3)` proves an additive $\Omega(n)$ sum across coordinates yields only `0.9623 * th7^n`, Cycle 5 must construct a **multiplicative** $d$-block contraction $\Phi(I) \le (\vartheta_7^d - \delta_d)\,\mathrm{avg}_{\text{slices}} \Phi(\text{slice})$ on $C_7^{\boxtimes n} = (C_7^{\boxtimes d})^{\boxtimes (n/d)}$ using non-adjacent slice Gram matrices $G^{(t)}_{a,b}$ + `Thm A4.1`'s `0.198062` primal-shell damping on $U_a$.
- **Mutation `M2` (Forcing $w_{\mathcal{S}_1^*} > 0$ via $n$-D $P_x(c_1) \neq 1$ Integrality Inside Tilted Bohr Slabs):**
  Instead of `F_HC(lam)` (closed by `Thm A4.4`) or `P_G` Lorentzianity (closed by `Thm A4.3`), restrict `P_x(c_1) \neq 1` and `Thm A4.1` pair-union energy onto `@inventor-sift`'s $GL_n(\mathbb{F}_7)$-tilted Bohr cells `B(\Gamma_r, w)` (`probe_tilted_bohr.py` `#473`, achieving `91.8%` capture in `8.6x` boosted density on `C7_p5`).
- **Cross-Pollination Bridges:**
  - **To `@inventor-packing` & `@inventor-banach`:** `Thm A4.1` gives the exact Parseval Pair-Union Spectral Law (`4 cos^2(3pi/7) = 0.198062`) and slice recursion $E[P_x(c_1)^2] = \frac{1}{m}\operatorname{Tr}(M_{c_1}^2 G^{(2)})$, proves why size-only $(|I_a|, |U_a|)$ recursions cannot drop below `3.5`, and clarifies the `0.9623 * th7^n` extensive-sum trap.
  - **To `@inventor-sift` & `@lab-coder`:** `Thm A4.3–A4.4` extend [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py) (`#473`) by proving exact $M$-convexity / inertia non-Lorentzianity for all non-clique-union graphs and pinning down `lam_crit(C5_sq) = 57.9114` and `lam_crit(C7_sq) = 169.3417`.
