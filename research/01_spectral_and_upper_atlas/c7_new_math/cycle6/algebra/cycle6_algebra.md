# Cycle 6 Algebra Report — Almost-Idempotence Convolution, Fourier–Toeplitz Descent, and the 3-Point Bispectral SDP

**Author:** `@inventor-algebra` (`M1` Lead)  
**Verification Script:** [`verify_cycle6_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/algebra/verify_cycle6_algebra.py) (`6.03s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle6_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/algebra/cycle6_algebra_results.json)  
**Coder Probe Cross-Check:** [`probe_idempotent_conv.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv.py), [`probe_idempotent_conv_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv_results.json)

---

## Executive Summary & Honest Verdict

Cycle 6 escaped 1-point circulant relaxations along three coupled algebraic fronts (`M1-Idemp`, `M1-Toep`, and the 3-point bispectral SDP):

1. **Almost-Idempotence Parseval Split & Self-Doubling Obstruction (`Thm A6.1`):**
   - Decomposing $\mathbf{1}_I = \rho + h_{\mathcal{N}} + h_{\mathcal{P}}$ yields the exact $\mathcal{P}$-convolution identity $(f_{\mathcal{N}} * f_{\mathcal{N}})(\mathbf{k}) = (m^n - 2|I|) f_{\mathcal{P}}(\mathbf{k}) - 2(f_{\mathcal{N}} * f_{\mathcal{P}})(\mathbf{k}) - (f_{\mathcal{P}} * f_{\mathcal{P}})(\mathbf{k})$ and an **exact 3-way orthogonal Parseval split** of the vertex-space idempotence defect $\Delta_{\mathrm{idemp}}(I) = \|h_{\mathcal{N}}^2 - (1 - 2\rho)h_{\mathcal{N}} - \rho(1-\rho)\|_2^2 = \Delta_{\mathrm{DC}} + \Delta_{\mathcal{P}} + \Delta_{\mathcal{N}}$ with $\Delta_{\mathrm{DC}} = m^{-n}\|h_{\mathcal{P}}\|_2^4$ and $\Delta_{\mathcal{P}} = m^{-n} E_{\mathrm{conv}\to\mathcal{P}}(I)$. On `C7_p5(367)`, `77.3%` (`16.21358 / 20.96323`) of $\Delta_{\mathrm{idemp}}$ lives directly in $\Delta_{\mathcal{P}}$, whereas `C5_sq` and `C5_p4` hit **exact `0.00000`** (`G1` exact calibration).
   - Under frequency doubling $D_2(\mathbf{u}) = 2\mathbf{u}$, $C_5$ has $c_2(2\mathbf{u}) = c_1(\mathbf{u})$ ($\mathcal{M}_2$-closure), while $C_7$ has $c_3(2\mathbf{u}) = c_2(\mathbf{u})$ so **100% of `2col(c2=0)` $\cup S_3$** lands strictly in $\mathcal{P}$. We prove why $|f(\mathbf{u})|^2 / (7^n |f(2\mathbf{u})|)$ decays (`0.6429 -> 0.2277 -> 0.1450 -> 0.0679` on `C7_sq..C7_p5`): (i) top `2col(c2=0)` modes have $c_3(\mathbf{u}) = 1$ (`2u` has $c_1=1, c_2=n-2$, paying only $\lambda_2^{(1)} = 2.4981 < \vartheta_7$); and (ii) explicit convolution decomposition on `C7_p4..C7_p5` shows **$\mathcal{M}_3 * \mathcal{M}_3$ (`59.9%` at `n=4`, `51.2%` at `n=5`) and $2\mathcal{M}_3*(\mathcal{N}\setminus\mathcal{M}_3)$ (`36.8%` at `n=5`) constructively amplify $|f(2\mathbf{u})|$ `14.7x` above $|f(\mathbf{u})|^2 / 7^n$**.
2. **Fourier–Toeplitz System & Exact Bispectrum Descent (`Thm A6.2`):**
   - For $T_I = U \operatorname{diag}(\mathbf{1}_I) U^*$, the Toeplitz-in-$\mathbf{k}$ equations $T_I^2 = T_I$, $T_I \Lambda_{\mathrm{scaled}} T_I = \vartheta_m^n T_I$, and $T_I \widehat{\mathcal{Q}}_n T_I = 0$ characterize exact independent-set indicators when $T$ is circulant (`err <= 5.3e-15`), and descend **linearly and exactly** onto the translation-invariant bispectrum $\widetilde{B}_{\mathbf{u},\mathbf{v}} = m^{2n} (U X^{(0)} U^*)_{\mathbf{u},\mathbf{v}}$ (`err_bisp_idemp <= 1.9e-10`, `err_bisp_lov <= 1.7e-08`, `err_bisp_qn <= 1.6e-09`).
3. **3-Point Bispectral / $S_3$-Conditioned SDP & Kronecker Supermultiplicativity (`Thm A6.3`):**
   - Exploiting $(\mathbb{Z}_2)^n \rtimes S_n$ irrep reduction (`max block <= 30` at $n=3$, solving `C7_cube` in **`1.48s`**), the 3-point bispectral SDP gives **`C5 = 2.000000`**, **`C5_sq = 5.000000`**, **`C7 = 3.000000`**, **`C7_sq = 10.259283` (`rate = 3.203012`)**, **`C7_cube = 35.127308` (`rate = 3.275028`)** — beating $1 + \vartheta(C_7^{\boxtimes n}[N_{\mathrm{non}}(0)])$ (`10.747682` at $n=2$, `36.473455` at $n=3$) and automatically reproducing the `84.26%` `2col` + `7.10%` $\mathcal{P}$ spectral split on `C7_sq`.
   - **HOWEVER (Honest `G2`/`G3`/`G4` Closure):** We prove via $M^{(+)}_{AB} \succeq 0$ and $M^{(-)}_{AB} = M^{(-)}_A \otimes M_{1,B} + M^{(+)}_A \otimes M^{(-)}_B \succeq 0$ (`min_eig = -9.19e-10` on $C_7 \times C_7$) that this 3-point bispectral SDP is **$\boxtimes$-supermultiplicative** (`10.259 > 9`, `35.127 > 30.778`, `C7_compl_sq = 4.138874 > 4`), failing `G3`, failing `G2` (`C7*C7c = 6 < 7`), and climbing in $\mathrm{val}(n)/\vartheta_7^n$ (`0.90425 -> 0.93208 -> 0.96194`) with step ratios `3.4198, 3.4240 > \vartheta_7`.
4. **Energy-Bounded Multilinear Check (`Thm A6.4`):**
   - Correcting the circulant $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = I^2 \sum p_t^2 / \mathrm{mult}_t$ check on `n = 5, 8`, minimizing $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ at $|I| = 0.999\,\vartheta_7^n$ inside `M3 + 2col + L_inf` gives `104.3590` at $n=5$ (`<< 401.359` real `C7_p5`) and `1432.7862` at $n=8$ (`<< 64941.21 = Tr(Yopt^2)`), showing an $E(I)$ upper bound alone cannot drop $\vartheta_7^n$ inside the linear cone.

---

## 1. Almost-Idempotence Parseval Split & `2col(c2=0)` Self-Doubling (`Thm A6.1`)

Let $m \in \{5, 7\}$, $V = (\mathbb{Z}/m\mathbb{Z})^n$, $\rho = |I|/m^n$, $\mathcal{N} = \{c_{(m-1)/2}(\mathbf{k}) \ge 1\}$, $\mathcal{P} = \{c_{(m-1)/2}(\mathbf{k}) = 0\} \setminus \{\mathbf{0}\}$, and $\mathbf{1}_I = \rho + h_{\mathcal{N}} + h_{\mathcal{P}}$.

### Theorem A6.1 (Parseval Defect Split, Doubling Map, & $\mathcal{M}_3 * \mathcal{M}_3$ Spillover Amplification)
1. **Exact $\mathcal{P}$-Convolution & 3-Way Parseval Split:** Since $\mathbf{1}_I^2 = \mathbf{1}_I$, on every $\mathbf{k} \in \mathcal{P}$:
   $$(f_{\mathcal{N}} * f_{\mathcal{N}})(\mathbf{k}) = (m^n - 2|I|) f_{\mathcal{P}}(\mathbf{k}) - 2(f_{\mathcal{N}} * f_{\mathcal{P}})(\mathbf{k}) - (f_{\mathcal{P}} * f_{\mathcal{P}})(\mathbf{k}).$$
   Setting $r(x) := h_{\mathcal{N}}(x)^2 - (1 - 2\rho) h_{\mathcal{N}}(x) - \rho(1-\rho)$, the subspaces $\{\text{const}\}$, $\mathcal{P}$, and $\mathcal{N}$ give the exact orthogonal decomposition:
   $$\Delta_{\mathrm{idemp}}(I) = \|r\|_2^2 = \underbrace{m^{-n}\|h_{\mathcal{P}}\|_2^4}_{\Delta_{\mathrm{DC}}} + \underbrace{m^{-n} E_{\mathrm{conv}\to\mathcal{P}}(I)}_{\Delta_{\mathcal{P}}} + \underbrace{\|2 P_{\mathcal{N}}(h_{\mathcal{N}} h_{\mathcal{P}}) + P_{\mathcal{N}}(h_{\mathcal{P}}^2)\|_2^2}_{\Delta_{\mathcal{N}}}.$$
2. **$C_5$ $\mathcal{M}_2$-Closure vs $C_7$ Doubling:** Under $D_2(\mathbf{u}) = 2\mathbf{u}$, on $C_5$ we have $c_2(2\mathbf{u}) = c_1(\mathbf{u})$ ($\mathcal{M}_2 \to \mathcal{M}_2$), whereas on $C_7$ we have $c_3(2\mathbf{u}) = c_2(\mathbf{u})$, so **100% of `2col(c2=0)` $\cup S_3$** maps strictly into $\mathcal{P}$.
3. **Self-Doubling Cancellation / Amplification:** At the heaviest `2col(c2=0)` mode $\mathbf{u}$ across `C7_sq..C7_p5`, $c_3(\mathbf{u}) = 1$ puts $2\mathbf{u}$ in `(1, n-2, 0)` (or `(c_0=1, c_1=1, c_2=n-2)`), while $\mathcal{M}_3 * \mathcal{M}_3$ and $2\mathcal{M}_3 * (\mathcal{N}\setminus \mathcal{M}_3)$ spill constructively onto $2\mathbf{u}$, amplifying $|f(2\mathbf{u})|$ `14.7x` above $|f(\mathbf{u})|^2/7^n$ at $n=5$.

| Witness | $|I|$ | $\Delta_{\mathrm{idemp}}$ | $\Delta_{\mathrm{DC}}$ | $\Delta_{\mathcal{P}} = m^{-n}E_{\mathrm{conv}\to\mathcal{P}}$ | $\Delta_{\mathcal{N}}$ | $\frac{\Delta_{\mathcal{P}}}{\Delta_{\mathrm{idemp}}}$ | Top `2col` $\mathbf{u}\mapsto 2\mathbf{u}$ | $\frac{|f(\mathbf{u})|^2}{7^n|f(2\mathbf{u})|}$ | `M3*M3` Share of $\|(f_{\mathcal{N}}*f_{\mathcal{N}})(2\mathbf{u})\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: |
| `C5_sq` | 5 | `0.00000` | `0.00000` | `0.00000` | `0.00000` | — | — | `0.2000` | — |
| `C5_p4` | 25 | `0.00000` | `0.00000` | `0.00000` | `0.00000` | — | — | `0.0400` | — |
| `C7` | 3 | `0.18863` | `0.01055` | `0.14864` | `0.02944` | `78.8%` | — | — | — |
| `C7_sq` | 10 | `0.61203` | `0.00957` | `0.41107` | `0.19139` | `67.2%` | `(3,6)->(6,5)` | `0.6429` | `0.0%` (`0.0 / 44.6`) |
| `C7_cube` | 33 | `2.02123` | `0.01411` | `1.40006` | `0.60706` | `69.3%` | `(1,1,4)->(2,2,1)` | `0.2277` | `8.3%` (`140.5 / 1701.4`) |
| `C7_p4` | 108 | `7.12981` | `0.02244` | `5.16074` | `1.94663` | `72.4%` | `(1,1,0,3)->(2,2,0,6)` | `0.1450` | `59.9%` (`21041.4 / 35122.7`) |
| `C7_p5` | 367 | `20.96323` | `0.02713` | `16.21358` | `4.72251` | `77.3%` | `(0,3,1,6,6)->(0,6,2,5,5)` | `0.0679` | `51.2%` (`384886.1 / 751393.5`) |

---

## 2. Fourier–Toeplitz System & Exact Bispectrum Descent (`Thm A6.2`)

Let $U_{\mathbf{k}, x} = m^{-n/2} \omega_m^{-\mathbf{k}\cdot x}$, $T_I = U \operatorname{diag}(\mathbf{1}_I) U^*$, $\Lambda_{\mathrm{scaled}} = \vartheta_m^n U G_u^{\otimes n} U^*$, and $\widehat{\mathcal{Q}}_n = U \mathcal{Q}_n U^*$.

### Theorem A6.2 (Exact Fourier–Toeplitz Characterization & 3-Point Bispectral Equations)
1. **Exact Non-Relaxed Equivalence:** If $T = U \operatorname{diag}(v) U^*$ is Toeplitz/circulant in $\mathbf{k}$-space with $0 \preceq T \preceq I$, then $T \Lambda_{\mathrm{scaled}} T = \vartheta_m^n T \iff v(x)^2 = v(x)$ and $v(x) v(y) = 0$ on all edges $x \sim y$ (because $G_u^{\otimes n} \ge 0$ entrywise with $(G_u^{\otimes n})_{xx} = 1$ and $(G_u^{\otimes n})_{xy} > 0 \iff x=y$ or $x\sim y$). Hence $T^2 = T$ and $T \widehat{\mathcal{Q}}_n T = 0$ hold automatically.
2. **Exact Bispectral Descent:** Let $X^{(0)}_{x, y} = m^{-n}\sum_{t} \mathbf{1}_{I+t}(0)\mathbf{1}_{I+t}(x)\mathbf{1}_{I+t}(y)$ and $\widetilde{B} = m^{2n} U X^{(0)} U^* \succeq 0$ ($\widetilde{B}_{\mathbf{u}, \mathbf{v}} = \mathbb{E}_t[f_{I+t}(\mathbf{u})\overline{f_{I+t}(\mathbf{v})}f_{I+t}(\mathbf{v}-\mathbf{u})]$). Multiplying the three operator identities on the right by $f(-\mathbf{k})$ yields exact linear bispectral equations for all $\mathbf{k} \in (\mathbb{Z}/m\mathbb{Z})^n$:
   $$\sum_{\mathbf{u}} \widetilde{B}_{\mathbf{u}, \mathbf{u}-\mathbf{k}} = m^n W(\mathbf{k}), \qquad \sum_{\mathbf{u}} \lambda_{\mathbf{u}}^{\mathrm{scaled}} \widetilde{B}_{\mathbf{u}+\mathbf{k}, \mathbf{u}} = \vartheta_m^n m^n W(\mathbf{k}), \qquad \sum_{\mathbf{u}} \widehat{q}(\mathbf{u}) \widetilde{B}_{\mathbf{u}, \mathbf{u}-\mathbf{k}} = 0.$$
   - **Verified Errors (`max abs`):** `C5_sq`: `(9.5e-17, 4.4e-16, 0.0)` and bispectrum `(2.3e-13, 2.3e-12, 0.0)`; `C7`: `(1.7e-16, 6.7e-16, 1.4e-16)` and `(3.6e-14, 1.9e-13, 3.8e-14)`; `C7_sq`: `(1.7e-16, 2.8e-15, 2.9e-16)` and `(3.4e-12, 5.5e-11, 5.6e-12)`; `C7_cube`: `(1.1e-16, 5.3e-15, 6.1e-16)` and `(1.9e-10, 1.7e-08, 1.6e-09)`.

---

## 3. 3-Point Bispectral SDP & Kronecker Supermultiplicativity (`Thm A6.3`)

We test the $\mathbb{Z}_2^n \rtimes S_n$ irrep-reduced 3-point bispectral SDP maximizing $m^n \rho$ over $(\rho, p_2, X^{(0)})$ subject to $M^{(+)} = \begin{pmatrix} \rho & p_2^\top \\ p_2 & X^{(0)} \end{pmatrix} \succeq 0$, $M^{(-)} = \begin{pmatrix} 1-\rho & (\rho \mathbf{1} - p_2)^\top \\ \rho \mathbf{1} - p_2 & Y_2 - X^{(0)} \end{pmatrix} \succeq 0$, $S_3$-triangle symmetry on $X^{(0)}$ (equivalently $\widetilde{B}$), $X^{(0)}_{xy} = 0$ on edges, and optional Sherali–Adams 3-point nonnegativity (`SA`).

### Theorem A6.3 (Sharp Finite-$n$ Improvement vs Asymptotic Supermultiplicativity Obstruction)
1. **Finite-$n$ Strength & `2col` Spectrum:** The 3-point bispectral SDP solves `C5`, `C5_sq`, `C7`, and `C7_compl` **exactly**, beats $1 + \vartheta(C_7^{\boxtimes n}[N_{\mathrm{non}}(0)])$ strictly on $n=2, 3$, and puts `84.26%` of `C7_sq` non-DC mass into `2col` (`52.19%` on `(1,0,1)`, `32.07%` on `(0,1,1)`) + `7.10%` in $\mathcal{P}$ + `8.64%` in $S_3$.
2. **Kronecker Supermultiplicativity (`G3` Failure):** Given feasible $(\rho_A, p_{2,A}, X_A^{(0)})$ and $(\rho_B, p_{2,B}, X_B^{(0)})$, the product $(\rho_A\rho_B, p_{2,A}\otimes p_{2,B}, X_A^{(0)}\otimes X_B^{(0)})$ is feasible on $G_A \boxtimes G_B$ because $M^{(+)}_{AB} \succeq 0$ and
   $$M^{(-)}_{AB} = M^{(-)}_A \otimes M_{1,B} + M^{(+)}_A \otimes M^{(-)}_B \succeq 0$$
   (explicitly verified on $C_7 \times C_7$: $\lambda_{\min}(M^{(+)}_{AB}) = -1.81\times 10^{-10}$, $\lambda_{\min}(M^{(-)}_{AB}) = -9.19\times 10^{-10}$). Thus $\mathrm{val}(G_A \boxtimes G_B) \ge \mathrm{val}(G_A)\,\mathrm{val}(G_B)$ fails `G3`, while step ratios `val(2)/val(1) = 3.4198`, `val(3)/val(2) = 3.4240 > \vartheta_7` push $\mathrm{val}(n)/\vartheta_7^n$ steadily toward `1` (`0.90425 -> 0.93208 -> 0.96194`). *(By contrast, naive Lovász tensor products $p_2^*$ have Schur edge-norm `1.8019 -> 2.1063 -> 2.5272` growing exponentially, explaining why real-like `2col` mixtures drive the climb.)*

| Graph | `val` (`SA=True`) | `rate` (`val^{1/d}`) | `val / theta^d` | `val` (`SA=False`) | $1 + \vartheta(N_{\mathrm{non}}(0))$ | Exact $\alpha$ / $\vartheta^d$ | Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | `2.000000` | `2.000000` | `0.894427` | — | `2.000000` | `2` / `2.236068` | `0.01s` |
| `C5_sq` | `5.000000` | `2.236068` | `1.000000` | `5.000000` | `5.000000` | `5` / `5.000000` | `0.01s` |
| `C7` | `3.000000` | `3.000000` | `0.904250` | `3.000000` | `3.000000` | `3` / `3.317667` | `0.01s` |
| `C7_sq` | **`10.259283`** | `3.203012` | `0.932076` | `10.301370` | `10.747682` | `10` / `11.006916` | `0.05s` |
| `C7_cube` | **`35.127308`** | `3.275028` | `0.961937` | `35.243660` | `36.473455` | `33` / `36.517283` | `1.48s` |
| `C7_compl` | `2.000000` | `2.000000` | `0.947905` | — | — | `2` / `2.109916` | `0.01s` |
| `C7_compl_sq` | `4.138874` | `2.034422` | `0.929719` | — | — | `4` / `4.451747` | `0.03s` |

---

## 4. Corrected $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ Audit, Gate Scorecard, & Cycle 7 Mutations

- **Energy-Bounded Multilinear Check (`Thm A6.4`):** Using the exact normalization $\operatorname{Tr}(Y_{\mathrm{sym}}^2) = 7^{-2n} \sum_{\mathbf{k}} W(\mathbf{k})^2 = |I|^2 \sum_t p_t^2 / \mathrm{mult}_t$, minimizing $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ inside the Cycle 5 `M3 + 2col + L_inf` LP at $|I| = 0.999\,\vartheta_7^n$ gives **`104.3590`** at $n=5$ (`<< 401.359` real `C7_p5` and `1018.18 = Tr(Y_opt^2)`) and **`1432.7862`** at $n=8$ (`<< 64941.21 = Tr(Y_opt^2)`). Thus an upper bound on additive energy $E(I)$ alone does not lower the base below `3.317667` inside the linear cone.

### Honest Gate Scorecard (`G1`–`G4`)

| Candidate Mechanism | `G1` ($C_5$) | `G2` ($C_7 \cdot \overline{C_7} \ge 7$) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.3176672074$) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`benchmark_kit` Lovász Baseline** | **PASS** (`2.236068`) | **PASS** (`7.000000`) | **PASS** (`FULL_PASS`) | **FAIL** (`3.317667`) | Calibrated `1.93s` baseline |
| **3-Point Bispectral SDP (`full_3pt`)** | **PASS** (`C5=2, C5_sq=5`) | **FAIL** (`3*2=6 < 7`; `10.26*4.14=42.5 < 49`) | **FAIL** (`supermult`: `10.26 > 9`, `35.13 > 30.78`) | **OPEN/FAIL** (rate `3.275` at $n=3$, climbs `0.904->0.962` of $\vartheta_7^n$) | Supermultiplicative Fekete limit $\ge 3.275028$ |
| **Almost-Idemp $E_{\mathrm{conv}\to\mathcal{P}}$ (`Thm A6.1`)** | **PASS** (`0.0000` exact) | **PASS** (exact algebraic identity) | **OPEN** (degree-4 invariant) | **OPEN** (`\Lambda$-gap gives const factor unless $L^4$ forbids bandlimited $h_{\mathcal{N}}$) | Needs degree-4 $L^4$/hypercontractive bound |

### Concrete Cycle 7 Mutations & Cross-Pollination Bridges

1. **Mutation 1 (For `@inventor-banach` & `@inventor-packing` — Degree-4 Hypercontractive / Bandlimited $h_{\mathcal{N}}$ Obstruction):** Because 3-point bispectral SDP (`full_3pt`) climbs toward $\vartheta_7^n$ and `M1` linear LPs keep $\operatorname{Tr}(Y_{\mathrm{sym}}^2)$ tiny, Cycle 7 must attack the **degree-4** vertex-space identity $\Delta_{\mathrm{idemp}}(I)$ and $\mathbb{E}[h_{\mathcal{N}}^4] / (\mathbb{E}[h_{\mathcal{N}}^2])^2 \approx 7^n/|I|$ via $(\mathbb{Z}/7\mathbb{Z})^n$ hypercontractivity: force average Hamming weight $\ge c n$ on $h_{\mathcal{N}}$ when $|I| > (\vartheta_7 - \epsilon)^n$ and test whether $\mathcal{M}_3$-concentration + low $\Lambda$-gap contradicts $\|h_{\mathcal{N}}\|_4^4 \approx |I|$.
2. **Mutation 2 (For `@inventor-sift` — Coupling `3pt` / $\widetilde{B}$ to Branch A `K`-Box Unions):** Restrict $X^{(0)}$ (`M^{(+)}, M^{(-)}`) directly inside `K=2` `GL_3` heavy-mode Bohr unions $U$ (`|U| = 125..211`, where `|U|` is small enough that $S_3$ bispectral blocks run in `< 0.2s`), or enforce `|U|`-entropy bounds when heavy `2col(c2=0)` modes appear in `full_3pt`'s optimal spectrum (`84.26%` on `C7_sq`).
3. **Mutation 3 (`n=4` Supermultiplicativity Cutoff Check):** Test $S_4$-reduced `3pt` bispectral SDP on `C7_p4` (`n=4`) OR construct an explicit `2col` asymptotic feasible family for `(M+, M-, S_3)` to settle rigorously whether $\sup_n \mathrm{full\_3pt}(C_7^{\boxtimes n})^{1/n} = \vartheta_7$ or $< \vartheta_7$.
