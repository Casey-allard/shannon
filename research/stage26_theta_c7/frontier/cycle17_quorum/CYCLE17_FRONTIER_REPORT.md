# Stage 26 Cycle 17 — Frontier Track (`17-B1`, `17-B2`, `17-B3`) Certified Report

- **Author:** `frontier-inventor`
- **Directory:** `/home/callard/shannon/research/stage26_theta_c7/frontier/cycle17_quorum/`
- **Certified Lean 4 Corridor (`ShannonC7/Main.lean`, READ-ONLY):**
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} < 3.317667207395$$
- **Compliance & Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=6`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B -W error`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`, `Vast.ai = NO-GO`, **`k17_1_compute_spent = 0`**, **`k17_2_compute_spent = 0`**, ZERO compute on bare 1-point `U-B2b`.
- **Verification Status:**
  - `cycle17_frontier_cert.py` $\to$ `cycle17_frontier_cert_out.json`: **`[PASS]` in `0.70s`**, `0` warnings (`mpmath.iv(55)`).
  - `verify_cycle17_frontier.py`: **`[ALL_PASS 4/4]` in `0.174s`**, **ZERO shared code, ZERO LP solver, ZERO CVXPY, ZERO `np.fft`, ZERO trig calls** (70-digit cubic $t^3 - 2t^2 - t + 1 = 0$ enclosures `pad = 1e-47`, 65-digit zero-LP 84-orbit $k=6$ PSD primal verification, pure-spatial `G1-PT` / `EF53` / `K17-1` / `w_{3AP}` replay, explicit $P_3^{\boxtimes 2m}$ subcube-disjointness check).

---

## Executive Summary & Mandatory Asymptotic Litmus Tests

| Section | Theorem | Asymptotic Litmus Test (Why No Finite-$d$ or Linear-Only Stall) | Certified Result |
| :--- | :--- | :--- | :--- |
| **Sec 1 (`17-B1`, $\le 25\%$)** | **`Thm F17-K17-1-K17-2-MirrorAtom-Seal`** | Permanently seals non-tensor-stable $Y_2$ moment bounds (`K17-1`), bounded `F9-Qw` Mirror Atoms, and circulant 3-tensor CVZ functionals (`K17-2`) while closing `#270`'s exact `F10-Galois-Act` crossover (`k=6`), forcing all future nonlinear $\Theta(C_7)$ attacks onto **tensor-stable** invariants. | `k=6` (`84` orbits) **first** crosses `0.77967138`: `iv(50)` primal-certified **`rho_6 <= 0.77776180`** (`min w_hat > 1.64e-4`); `K17-1` & `K17-2` sealed (`0` wasted compute). |
| **Sec 2 (`17-B2`, $\ge 50\%$)** | **`Thm F17-NL-Fiber-Fq3-HoleIntersection` & `Thm F17-HypercubePacking-Galois3AP`** | Lifts `17-A`'s exact $F_{q_3}(M)$ sumset–energy and hole-set $Z(M)$ architecture directly to **arbitrary unrestricted nonlinear $C \subseteq C_7^{\boxtimes n}$** via 100% tensor-multiplicative Fiber-Parseval $F_{q_3}^{\mathrm{fib}}(C; a, b)$ + $3^b - 1$ neighboring hole intersections, plus disjoint hypercube packing $A(C) = C + \{0,1\}^n$ with three exact $\mathbb{Q}(\cos(2\pi/7))$ Galois 3-AP identities. | Exact equality $F_{q_3}^{\mathrm{fib}}(\mathrm{EF53}; 4, 1) = F_{q_3}(M_2^T) = 1.47126962$ (`err = 2.2e-16`), `100.0%` hole-fill on `EF53`, **`94.2%`** on nonlinear `AdvY2_QuietNL_d5_M325`, vs **`205.1%` pigeonhole overflow** on greedy-smoothed `TOL_Filt_d5_M400`! |
| **Sec 3 (`17-B3`, $\le 25\%$)** | **`Thm F17-YLov-Galois-Subcube-Beta-Seal`** | Proves a closed-form algebraic period-2 $\beta$-expansion ($1 \equiv t_1 + \sum_{j \ge 1} t_1^{2j}$) giving an explicit $P_3^{\boxtimes 2m}$ subcube-disjoint independent set $S_x^{(2m)}$ with $P_x(1/2) < 5/6 < 1$ and $1 - P_x(t_1) = t_1^{2m}/A_2$, permanently sealing 1-point Subcube-Kraft / Width-4 `N_4` extensions of Cycle 1 `U-B2b`, alongside the exact tensor-stable `G1-PT`-immune $C_5$-vs-$C_7$ $\Phi_{\mathrm{Lov}}(C)$ dichotomy. | `n = 40`: `|S_x| = 21`, `P(1/2) = 0.833333 < 5/6`, `1 - P(t_1) = 2.6231e-11 = t_1^{40}/A_2`, `P(A_2)^{1/40} = 2.2594 < 2.6039 = mu_3`; `C5^4_G1PT` hits exact `Phi_Lov = 1.000000000000`. |

---

## Section 1 (`17-B1`): `Thm F17-K17-1-K17-2-MirrorAtom-Seal`

### 1.1 Exact Two-Sided Resolution of `K17-1`, `Thm F9-Qw`, and the Bounded Mirror Atom
1. **`K17-1` Tensor-Power Blowup (Arbitrary Codes $C$):** For ANY finite independent set $C_0 \subseteq C_7^{\boxtimes n_0}$ of ANY rate $R_0 \in (3.305206, \vartheta(C_7))$, $X = Y_2(C_0)/\mu_2(C_0) \ge 0$ is non-constant ($X|_{C_0} = 1/\mu_2 < 1$), so strictly $r_2 := \mathbb{E}[X^2] > 1$ and by strict Hölder $r_6 := \mathbb{E}[X^6] > r_2^3$. Raising $C = C_0^{\boxtimes k}$ preserves exact rate $R_0$ and $D_{\mathrm{act}}/n$, yet unconditionally forces:
   $$m_2(C_0^{\boxtimes k}) = r_2^k - 1 > 1^n \gg 0.77967138^n, \qquad \frac{m_6(C_0^{\boxtimes k})}{15\,m_2(C_0^{\boxtimes k})^3} \sim \frac{1}{15}\left(\frac{r_6}{r_2^3}\right)^k \to +\infty.$$
   Moreover, even on a Lovász-quiet (`D_act = 0`, `HAS3`-only) code, the PSD Parseval ceiling is $m_2 \le q_3 (7/\vartheta(C_7))^n = 0.30797853 \cdot 2.10991626^n$.

| Witness (`d = 5`) | $r_2 = \mathbb{E}[X^2]$ | $r_6 / r_2^3$ | $m_2(C^{\boxtimes 10})$ | Asymp. $m_6 / (15 m_2^3)$ at $k=10$ |
| :--- | :---: | :---: | :---: | :---: |
| `EF53_d5_M343` | `1.16770` | `3.07498` | `3.71` | `5.04e+03` |
| `AdvY2_QuietNL_d5_M325` | `1.18350` | `3.27522` | `4.39` | `9.47e+03` |
| `TOL_Rand_d5_M400` | `1.26603` | `5.65019` | `9.58` | `2.21e+06` |
| `TOL_Filt_d5_M400` | `1.25365` | `6.19702` | `8.59` | `5.57e+06` |

2. **`Thm F9-Qw` Rescue vs. Bounded Mirror-Atom Obstruction:** Cycle 9's `Thm F9-Qw` Part 2 (prefix-tree independent random-shift martingale) *does* construct rate-$(\Theta(C_7) - o(1))$ independent sets with $0 \le Y_2(y) \le e^{o(n)}$ (escaping raw $C_0^{\boxtimes k}$ blowup). However, a bounded Mirror-Atom law $Y_2 \in [0, 2]$ placing atoms $p_0 = (\vartheta(C_7)/7)^n = 0.47395246^n$ at $0$ (crater) and $2$ (mirror) and $\mathcal{N}(1, b_{\mathrm{WN}}(A_2)^n)$ elsewhere satisfies `max Y_2 = 2` AND exact white-noise variance $m_2 \sim b_{\mathrm{WN}}(A_2)^n = 0.77576934^n < 0.77967138^n$, while forcing $m_6 \ge 2 \cdot 0.47395246^n$ (`m_6 / (15 m_2^3) >= 1.01516573^n`). Thus **NO 1-point marginal or `max Y_2 <= e^{o(n)}` bound can close $R_6^* = 3.30520638$** without directly upper-bounding the 6-wave connected cumulant $\kappa_6(Y_2) < 0.47395246^n$.

### 1.2 Exact `Thm F10-Galois-Act` Block Ladder (`k = 1..6`) — First Crossover at `k = 6`!
Answering `#270` Audit Finding B, we compressed the $S_k \ltimes \{\pm 1\}^k$-symmetric PSD subcritical kernel LP on $\mathbb{Z}_7^k$ to its $\binom{k+3}{3}$ orbits and solved `k = 1..6`, then verified an interior 8-digit rational witness at `k = 6` (`84` orbits) in **zero-LP 50/65-digit interval arithmetic**:

| Block $k$ | Orbits $\binom{k+3}{3}$ | Exact Per-Weight $\rho_k$ | Strictly $< (\vartheta(C_7)/7)^{1/3} = 0.77967138$? |
| :---: | :---: | :---: | :---: |
| `1` | `4` | `0.81029845` | `False` |
| `2` | `10` | `0.80162053` | `False` |
| `3` | `20` | `0.78914253` | `False` |
| `4` | `35` | `0.78525334` | `False` |
| `5` | `56` | `0.78102308` | `False` |
| **`6`** | **`84`** | **`0.77774372` (`iv(50)` certified `<= 0.77776180`)** | **`True` (FIRST CROSSOVER! `min w_hat >= 1.641e-4 > 0`)** |

*Limit ($k \to \infty$):* $b_{\mathrm{WN}}(A_2) = 0.77576934$. Thus `k = 6` kills extensive-weight `mix1` variance above `0.77967138^n` on `Thm F9-Qw`-quiet codes (isolating variance escape to `o(n)`-weight / pure-`{0,±3}` sectors, while Mirror Atoms remain the decisive obstruction to 1-point $p=6$ crater bounds).

### 1.3 `K17-2` Circulant 3-Tensor CVZ Quantum Functional Seal
On clique-supported $C_q$ 3-tensors $T \in \mathbb{C}^{q \times q \times q}$ ($q \in \{5, 7\}$), symmetric circulant tensors $T_\alpha$ are supported on $\xi_1 + \xi_2 + \xi_3 \equiv 0 \pmod q$ in the $\mathbb{Z}_q$-Fourier basis, where positive diagonal Sinkhorn balancing attains uniform marginals $\rho_i = \frac{1}{q} I_q \implies F_{(1/3,1/3,1/3)}(T_\alpha) = q$ (`5.000000` on $C_5$, `7.000000` on $C_7$), while $T_0(a,b,c) = \delta_{a=b} k_{\mathrm{Lov}}(a-c)$ stalls at mode-3 flattening rank $q - 2$ (`3` on $C_5$, `5` on $C_7$). Permanently sealed under `W32.3`.

---

## Section 2 (`17-B2`): Tensor-Stable Nonlinear Lift of `17-A` & Disjoint Hypercube Packing Galois 3-AP

### 2.1 `Thm F17-NL-Fiber-Fq3-HoleIntersection` (Direct Unrestricted Nonlinear Lift of `17-A`!)
**Theorem.** Let $C \subseteq C_7^{\boxtimes (a + b)}$ ($n = a + b$) be **ANY unrestricted nonlinear independent set**, with fibers $C_z := \{u \in \mathbb{Z}_7^a : (u, z) \in C\}$ ($z \in \mathbb{Z}_7^b$) and fiber hole sets $Z(C; z) := \mathbb{Z}_7^a \setminus (C_z + B_1^{(a)})$ of density $\rho(z) := |Z(C; z)| / 7^a$. Define the **Fiber-Averaged Nonlinear $q_3$-Energy Functional**:
$$F_{q_3}^{\mathrm{fib}}(C; a, b) \;:=\; \frac{\sum_{z \in \mathbb{Z}_7^b} E(C_z, B_1^{(a)})}{\frac{3^{2a}}{7^a}\sum_{z \in \mathbb{Z}_7^b} |C_z|^2}.$$
Then:
1. *(Exact Fiber-Parseval Identity)* With $P_C(\xi) = |\widehat{\mathbf{1}_C}(\xi)|^2 / |C|^2$ and $q_3(r) = \big(\frac{1 + 2\cos(2\pi r/7)}{3}\big)^2$:
   $$F_{q_3}^{\mathrm{fib}}(C; a, b) \;\equiv\; \frac{\sum_{\xi_1 \in \mathbb{Z}_7^a,\; \xi_2 \in \mathbb{Z}_7^b} P_C(\xi_1, \xi_2)\prod_{j=1}^a q_3(\xi_{1,j})}{\sum_{\xi_2 \in \mathbb{Z}_7^b} P_C(0, \xi_2)} \;\ge\; 1.$$
2. *(Exact Reduction to `17-A` `#272`)* On EVERY 3-block linear code $C \subseteq \mathbb{F}_7^{2d + m_3}$ with $a = 2d, b = m_3$ (whose $z$-fibers are translates of $C_M = \{(x, M x)\}$ with dual $\{(-M^T u, u)\}$), the denominator equals $1$ and $F_{q_3}^{\mathrm{fib}}(C; 2d, m_3) \equiv F_{q_3}(M^T)$ identically (resolving 4-col vs. 5-col normalization exact to `2.22e-16` on `EF[5,3]_7` drop-0: `1.471269623533 == F_{q_3}(M_2^T)`!).
3. *(100% Exact Tensor-Multiplicativity — `K17-1`-Immune!)* For every $C_1 \subseteq C_7^{\boxtimes (a_1+b_1)}$ and $C_2 \subseteq C_7^{\boxtimes (a_2+b_2)}$:
   $$F_{q_3}^{\mathrm{fib}}(C_1 \boxtimes C_2;\; a_1+a_2,\; b_1+b_2) \;=\; F_{q_3}^{\mathrm{fib}}(C_1; a_1, b_1) \cdot F_{q_3}^{\mathrm{fib}}(C_2; a_2, b_2)$$
   (verified bit-exact `0.0` error on `C7_opt_d2 (a=1,b=1) -> C7_opt_d2sq (a=2,b=2)`: `1.750000 -> 3.062500 = 1.75^2`!).
4. *(Weighted Harmonic-Mean Fiber-Hole Ceiling & Multi-Neighbor Hole-Intersection Rigidity)* With fiber weights $w_z = |C_z|^2 / \sum |C_{z'}|^2$, Cauchy–Schwarz gives $\mathbb{E}_w[(1 - \rho(z))^{-1}] \le F_{q_3}^{\mathrm{fib}}(C; a, b)$, AND independence of $C$ forces EVERY fiber simultaneously inside ALL $3^b - 1$ neighboring hole sets:
   $$C_z \;\subseteq\; \bigcap_{e \in B_1^{(b)} \setminus \{0\}} Z(C; z + e) \qquad \forall\, z \in \mathbb{Z}_7^b.$$

**Crucial Anti-Smoothing Discovery (`TOL_Filt` Fails Harder Than `TOL_Rand`!):**

| Code ($a = n-1, b = 1$) | Indep? | $F_{q_3}^{\mathrm{fib}}$ range | Avg Hole $\rho$ range | Multi-Neighbor Fill $|C_z|/|\bigcap Z|$ | $C_z \subseteq \bigcap Z$? |
| :--- | :-: | :---: | :---: | :---: | :-: |
| `C7_opt_d3_M33` | `True` | `[1.6044, 1.6626]` | `[0.3120, 0.3294]` | `[0.508, 0.550]` | **`True` (all 3)** |
| `AdvY2_MinM10_d4_M96` | `True` | `[1.5384, 1.6574]` | `[0.2378, 0.2890]` | `[0.301, 0.382]` | **`True` (all 4)** |
| `EF53_d5_M343` (linear) | `True` | `[1.1725, 1.4713]` | `[0.0408, 0.1633]` | `[0.333, 1.000]` (**drop-0 & drop-4: `100.0%`!**) | **`True` (all 5)** |
| `AdvY2_QuietNL_d5_M325` (NL) | `True` | `[1.2027, 1.5010]` | `[0.0590, 0.1815]` | `[0.277, 0.942]` (**`94.2%` peak fill!**) | **`True` (all 5)** |
| `AdvY2_QuietNL_d5_M305` (NL) | `True` | `[1.2397, 1.5340]` | `[0.0808, 0.2022]` | `[0.227, 0.866]` | **`True` (all 5)** |
| `TOL_Rand_d5_M400` | `False` | `[1.4730, 1.5173]` | `[0.1338, 0.1486]` | **`[1.208, 1.351]` (`>1` overflow!)** | **`False` (0/5)** |
| **`TOL_Filt_d5_M400`** | `False` | **`[1.3566, 1.3932]`** | **`[0.0989, 0.1123]`** | **`[1.444, 2.051]` (`2.05x` OVERFLOW!)** | **`False` (0/5)** |

**Why This Matters Asymptotically:** Greedy Lovász smoothing (`TOL_Filt`, which defeated Cycle 14's stability channels) *reduces* $F_{q_3}^{\mathrm{fib}}$ (`1.50 -> 1.36`) and shrinks typical hole density $\rho(z)$ (`0.14 -> 0.10`), which *amplifies* the multi-neighbor hole-intersection pigeonhole overflow from `1.35x` to **`2.05x`**! At rate $R \to \vartheta(C_7)$, $b = m_3 \approx 0.2327 n > 0$ (absent on $C_5^{\boxtimes 2m}$ where $R_\vartheta(C_5) = 1/2 \implies m_3 = 0$!), forcing $3^{0.2327 n} = 1.2913^n$ adjacent fibers to collude so their hole intersections do not collapse below $|C_z|$.

### 2.2 `Thm F17-HypercubePacking-Galois3AP` (Disjoint Packing $A(C) = C + \{0,1\}^n$ & Three $\mathbb{Q}(\cos(2\pi/7))$ Identities)
1. **Exact Equivalence & Packing Margin:** $C \subseteq C_7^{\boxtimes n}$ is an independent set $\iff A(C) = C + \{0,1\}^n$ is a 100% disjoint sumset (`|A(C)| = 2^n |C|`), giving packing density $(2\vartheta(C_7)/7)^n = 0.94790492^n$ vs. $C_5^{\boxtimes 2m}$'s $(2\sqrt{5}/5)^n = 0.89442719^n$ (**`1.05978991^n` excess**, `iv(50)` certified).
2. **Three Exact $\mathbb{Q}(\cos(2\pi/7))$ Algebraic Identities (`err < 1e-48` in `iv(50)`):** The 1D Galois-doubling 3-AP Fourier multiplier $8 g_A(\xi) := (1 + \omega^{-\xi})^2(1 + \omega^{2\xi}) = 2 + 4\cos\frac{2\pi\xi}{7} + 2\cos\frac{4\pi\xi}{7}$ is **purely real** and hits the exact three Stage 26 constants:
   $$8 g_A(0) = 8, \qquad 8 g_A(\pm 1) \equiv +\frac{A_2}{t_1} = +4.04891734, \qquad 8 g_A(\pm 2) \equiv -\tilde{k}_{A_2}(\pm 1) = -0.69202147, \qquad 8 g_A(\pm 3) \equiv -t_* = -0.35689587,$$
   with sum $8 + 2(A_2/t_1 - \tilde{k}_{A_2}(\pm 1) - t_*) \equiv 14$.
3. **Exact Spatial 3-AP Support:** Because $\{0, 1\} \subset \mathbb{Z}_7$ is 3-AP-free, $T_3(A(C)) = \sum_{c_1,c_2,c_3 \in C} \prod_{j=1}^n w_{\mathrm{3AP}}(c_{1,j}+c_{3,j}-2c_{2,j})$ with exact weights $w_{\mathrm{3AP}}(0, \pm 1, \pm 2, \pm 3) = (2, 2, 1, \mathbf{0})$ (forbidding $\pm 3$), and $T_{3,A}^{\mathrm{norm}}(C)^{1/n} = (7^n T_3(A(C))/|A(C)|^3)^{1/n}$ is 100% tensor-invariant.

**Full 11-Code Tensor-Invariant Replay Table (`I_5 == I_5^2`, `C7_d2 == C7_d2^2` exact to `< 1e-12`):**

| Code | $q, n$ | $R = M^{1/n}$ | $\Phi_{q_3}(C)$ | $\Phi_{\mathrm{Lov}}(C)$ | $\vartheta_q/R$ ceil | $\mathcal{E}(C)^{1/n}$ | $T_{3,A}^{\mathrm{norm}}(C)^{1/n}$ | $A$ disjoint? |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C5_I5_d2_M5` | `5, 2` | `2.2361` | `1.02439` | **`1.000000`** | `1.0000` | `2.23607` | `0.96825` | `True` |
| `C5_I5sq_d4_M25` | `5, 4` | `2.2361` | `1.02439` | **`1.000000`** | `1.0000` | `2.23607` | `0.96825` | `True` |
| **`C5_G1PT_d4_M25`** (`G1-PT`) | `5, 4` | `2.2361` | `1.01939` | **`1.000000`** | `1.0000` | `1.86892` | `0.98220` | `True` |
| `C7_opt_d2_M10` | `7, 2` | `3.1623` | `1.06075` | `1.021687` | `1.0491` | `1.51756` | `0.99765` | `True` |
| `C7_opt_d2sq_M100` | `7, 4` | `3.1623` | `1.06075` | `1.021687` | `1.0491` | `1.51756` | `0.99765` | `True` |
| `C7_opt_d3_M33` | `7, 3` | `3.2075` | `1.03726` | `1.009994` | `1.0343` | `1.35350` | `0.99887` | `True` |
| `EF53_d5_M343` | `7, 5` | `3.2141` | `1.01387` | `1.001128` | `1.0322` | `2.17791` | `0.99494` | `True` |
| `AdvY2_MinM10_d4_M96` | `7, 4` | `3.1302` | `1.03023` | `1.014402` | `1.0599` | `1.40750` | `0.99898` | `True` |
| `AdvY2_QuietNL_d5_M325` | `7, 5` | `3.1796` | `1.01549` | `1.004099` | `1.0434` | `2.17792` | `0.99495` | `True` |
| `AdvY2_QuietNL_d5_M305` | `7, 5` | `3.1395` | `1.01682` | `1.007130` | `1.0568` | `2.17799` | `0.99495` | `True` |
| `TOL_Rand_d5_M400` | `7, 5` | `3.3145` | `1.03088` | `1.046112` | `1.0010` | `1.03735` | `1.00009` | **`False`** |
| `TOL_Filt_d5_M400` | `7, 5` | `3.3145` | `1.01858` | `1.022201` | `1.0010` | `1.03797` | `1.00002` | **`False`** |

---

## Section 3 (`17-B3`): `Thm F17-YLov-Galois-Subcube-Beta-Seal`

### 3.1 Exact Unconditional Tensor-Stable $\Phi_{\mathrm{Lov}}(C)$ Ceiling & $C_5$-vs-$C_7$ Dichotomy
Because $0 \le \widetilde{k_{\mathrm{Lov}}}(\xi) \le 1$ everywhere on $\mathbb{Z}_7^n$, Parseval yields the **100% tensor-stable** upper bound (completely immune to `K17-1`!):
$$1 \;\le\; \Phi_{\mathrm{Lov}}(C) := \left(\mathbb{E}\!\left[\left(\frac{Y_{\mathrm{Lov}}}{\mu_{\mathrm{Lov}}}\right)^2\right]\right)^{1/n} \;\le\; \frac{\vartheta(C_7)}{R} \;\xrightarrow{R \to \vartheta(C_7)}\; 1.$$
On **ALL** optimal $C_5^{\boxtimes 2m}$ codes — **including non-product `C5_G1PT_d4_M25` (`G1-PT`)!** — $\Phi_{\mathrm{Lov}}(C) \equiv 1.000000$ identically because $t_{\mathrm{Lov}}(C_5) = \phi^{-1}$ admits $t + t^2 = 1$. On $C_7^{\boxtimes n}$, $t_1 = \frac{1}{2\cos(\pi/7)}$ solves $t^3 - 2t^2 - t + 1 = 0$ with third Galois conjugate $t_3 = +A_2 = 2.24697960 > t_1 > 0$, so any non-negative polynomial $P_x(t) = \sum_{k=1}^n c_k(x) t^k$ satisfies $P_x(t_3) \ge (A_2/t_1) P_x(t_1) = 4.04891734 \cdot P_x(t_1)$, forcing $Y_{\mathrm{Lov}}(x) \not\equiv 1$ at every finite $n$.

### 3.2 Closed-Form Period-2 Subcube-Kraft Beta-Expansion Seal (Extending Cycle 1 `U-B2b`!)
**Theorem.** From $t_1^3 - 2t_1^2 - t_1 + 1 = 0$, the exact period-2 algebraic identity holds in $\mathbb{Q}(\cos(\pi/7))$:
$$1 \;\equiv\; t_1 + \sum_{j=1}^{\infty} t_1^{2j} \;=\; t_1 + \frac{t_1^2}{1 - t_1^2}, \qquad \frac{t_1^2}{1 - t_1^2} \;\equiv\; 1 - t_1 \;\equiv\; \frac{1}{A_2} = 0.4450418679\dots$$
For every $m \ge 1$ ($n = 2m$), define the explicit $(m+1)$-vector set $S_x^{(2m)} \subset \{-1, 0, +1\}^{2m}$:
$$v_0 = (+1, 0, \dots, 0), \qquad v_1 = (-1, +1, 0, \dots, 0), \qquad v_j = (\underbrace{-1,\dots,-1}_{2j-2},\; +1, +1,\; 0,\dots,0)\;\;(2 \le j \le m).$$
Then EVERY pair $v_i \neq v_j$ has opposite signs $\{-1, +1\}$ in some coordinate (so $S_x^{(2m)}$ is a **100% valid $P_3^{\boxtimes 2m}$ independent set / pairwise-disjoint subcube packing**!), AND satisfies simultaneously:
1. **Strict Subcube-Kraft & Width-4 `N_4`:** $P_x(1/2) = \frac{5}{6} - \frac{1}{3\cdot 4^m} < \frac{5}{6} < 1$, and $|S_x^{(2m)}| = m + 1 \ll (32/17)^{2m}$.
2. **Exponentially Tight Lovász Flatness:** $0 < 1 - P_x(t_1) = \frac{t_1^{2m}}{A_2} = 0.44504187 \cdot 0.55495813^{2m}$ (`(1 - P_x(t_1))^2 = 0.1981 \cdot 0.307979^{2m} \ll 0.765887^{2m}` white noise!).
3. **Sub-Mean Galois Conjugate:** $P_x(A_2)^{1/(2m)} \to A_2 = 2.24697960 < 2.60387547 = \mu_3$.

| $n = 2m$ | $|S_x^{(2m)}|$ | $P_x(1/2)$ | Exact $1 - P_x(t_1) = t_1^n / A_2$ | $P_x(A_2)^{1/n}$ vs $\mu_3 = 2.6039$ |
| :-: | :-: | :-: | :---: | :-: |
| `4` | `3` | `0.81250000` | `4.22125656e-02` | `2.3929` |
| `10` | `6` | `0.83300781` | `1.23311354e-03` | `2.2972` |
| `20` | `11` | `0.83333302` | `3.41668754e-06` | `2.2719` |
| `40` | `21` | `0.83333333` | `2.62306866e-11` | `2.2594` |

**Honest Seal Verdict:** No 1-point local neighborhood constraint — even combining Galois norm (`U-B2b`), exact $P_3^{\boxtimes n}$ Subcube-Kraft disjointness $P_x(1/2) \le 1$, and Width-4 `N_4` — can force an exponential lower bound on $\Phi_{\mathrm{Lov}}(C) - 1$. Escaping this barrier strictly requires **multi-vertex coupling** across adjacent centers $x \sim x'$, which is precisely what Section 2's nonlinear multi-neighbor hole-intersection $C_z \subseteq \bigcap_{e \in B_1^{(b)}\setminus\{0\}} Z(C; z + e)$ captures!

---

## Cycle 18 Nonlinear Handoff (Zero-Drift Priority)
1. **Nonlinear Multi-Neighbor Hole-Intersection Dichotomy (Lifting `17-A` $\to$ Unrestricted $\Theta(C_7)$):** For $C \subseteq C_7^{\boxtimes (a + b)}$ with $b = m_3 \approx 0.2327 n$, prove an unconditional dichotomy uniting `Thm F17-NL-Fiber-Fq3-HoleIntersection` with `17-A`'s $k$-step cubing:
   - *Pseudorandom / Low-$F_{q_3}^{\mathrm{fib}}$ branch:* Quantify when small fiber hole density $\rho(z) \le 1 - 1/F_{q_3}^{\mathrm{fib}}$ forces $\mathbb{E}_z\big|\bigcap_{e \in B_1^{(b)}\setminus\{0\}} Z(C; z+e)\big| < \mathbb{E}_z|C_z|$ unless adjacent fibers exhibit macroscopic pairwise/3-AP correlation (explaining `TOL_Filt`'s `205.1%` overflow!).
   - *High-$F_{q_3}^{\mathrm{fib}}$ / High-$\mathcal{E}(C)$ branch:* Invoke BSG + $\mathbb{F}_7$-PFR to extract low-codimension coset/block structure feeding directly into `17-A`'s linear block seals!
2. **Global Multi-Vertex Coupling of $Y_{\mathrm{Lov}}$ & Disjoint Packing $A(C)$:** Exploit the exact `1.05978991^n` packing-density excess of $A(C) = C + \{0,1\}^n$ and the purely real $\mathbb{Q}(\cos(2\pi/7))$ 3-AP multiplier $(8, +A_2/t_1, -\tilde{k}_{A_2}(\pm 1), -t_*)$ on multi-vertex shift correlations rather than 1-point marginals.
