# Cycle 17 Target D Report (`@inventor-sift`)

**Deliverables & Verification:**
- Verification script: [`verify_cycle17_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/sift/verify_cycle17_sift.py)
- Verified results JSON: [`cycle17_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/sift/cycle17_sift_results.json)
- Coder cross-check (`#616`): [`probe_linf_peak_and_galois_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_linf_peak_and_galois_results.json)
- Standalone run (`1T / 2 GiB prlimit / -B -u -W error`): **`10.01s`**, exit **`0`**, zero warnings, zero `__pycache__`, `max_coder_cross_check_err = 4.87e-07`.
- Gate check (Alon-1998 single-target + `Rule #1` + [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) $\to$ `gate_harness.py`): `[Cycle17_TargetD_3nGalois_Baseline] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.89s)`.

---

## Theorem S17.1 — $3^n$-Galois-Conjugate Umbrella Algebra in $\mathbb{Q}(\cos(2\pi/7))$, Rank-$2^n$ Linear LP Collapse, & `F172` Odd-Active Lower Bound

### 1.1 Exact Cubic Field Algebra & Rank-1 Matrix Collapse
In $K = \mathbb{Q}(\cos(2\pi/7)) = \mathbb{Q}(\zeta_7)^+$, the three Galois conjugates $c_j = \frac{1}{2\cos((2j+1)\pi/7)}$ (`[0.55495813, 2.24697960, -0.80193774]`), $\lambda_j(0) = 1 + 2c_j = 7/\vartheta_7^{(j)}$ (`[2.10991626, 5.49395921, -0.60387547]`), and $\vartheta_7^{(j)}$ (`[3.31766721, 1.27412668, -11.59179389]`) satisfy exact irreducible cubics:
- $c^3 - 2c^2 - c + 1 = 0$ (`c_minpoly_err = 1.78e-15`; $c_0 c_1 c_2 = -1 \implies c_j \in \mathcal{O}_K^\times$ fundamental units; integer trace recurrence $T_d = \sum c_j^d$: `[3, 2, 6, 11, 26, 57, 129, 289]`, `err = 2.84e-13`).
- $\lambda^3 - 7\lambda^2 + 7\lambda + 7 = 0$ (`lam_minpoly_err = 3.55e-14`), matching `@inventor-packing`'s `#617` $\vartheta(\overline{C_7})$ cubic.
- $\vartheta^3 + 7\vartheta^2 - 49\vartheta + 49 = 0$ (`theta_minpoly_err = 2.27e-13`, $\sum_{j=0}^2 1/\vartheta_7^{(j)} = 1$).
- Because $M_{\mathrm{umb}}^{(j)} = I_7 + c_j A_7$ cancels frequency $k=3, 2, 1$ for $j=0, 1, 2$ respectively, their product collapses to rank $1$:
  $$M_{\mathrm{umb}}^{(0)} M_{\mathrm{umb}}^{(1)} M_{\mathrm{umb}}^{(2)} = -J_7 \qquad (\text{err} = 6.66\times 10^{-16}).$$

### 1.2 Rank-$2^n$ Linear LP Collapse (`Rule #1`) & `F172` ($F \otimes_{\mathbb{Q}} F$) Quadratic Exterior Gram
- **Linear $3^n$-Kernel Collapse:** For every $n$, all $3^n$ kernels $K_j = \bigotimes_{t=1}^n (I_7 + c_{j_t} A_7)$ lie in the $2^n$-dimensional algebra $\operatorname{span}\{I_7, A_7\}^{\otimes n}$ (`matrix_rank = 2, 4, 8` for $n=1,2,3$ vs $3, 9, 27$). Solving the full $3^n$-constraint Fourier LP over $W(\xi) \ge 0$ matches the single $j=(0,\dots,0)$ Lovász LP identically (`3.31766721, 11.00691570, 36.51728327`) because Lovász's primal spectrum $W_{\mathrm{Lov}}^{\otimes n}$ already satisfies all $3^n$ Galois identities simultaneously.
- **`F172` Quadratic Gram & Odd-`{3,4}` Cancellation Lower Bound:** Taking the exterior Gram matrix $\mathcal{G}^{\mathrm{out}}_{j,j'}(I) = \langle K_j \mathbf{1}_I, K_{j'} \mathbf{1}_I \rangle - |I| = \sum_{x \notin I} \Phi_I^{(j)}(x) \Phi_I^{(j')}(x) \succeq 0$ introduces $A_7^2 = 2I_7 + A_7^{(2)}$ (distance-2 non-edges), reaching rank `2` on `C7_sq(10)` (`[258.79, 2.81, 0.00]`) and full rank `3` on `C7_cube..C7_p6_best` (`[1.134e7, 307.64, 27.54]` on `C7_p6_best`; total $3^n$ trace `/ |I|`: `390 -> 6906 -> 113192 -> 1.773e6 -> 3.673e7`). In the $j=(1,\dots,1)$ sector (`lam_1(0) = 5.493959`, `lam_1(3) = -3.048917`, `lam_1(2) = 0`), every negative Fourier term must carry an **odd** count of $\{3,4\}$ coordinates inside $\{0,1,3,4,6\}^n$, forcing:
  $$\sum_{\substack{\xi \in \{0,1,3,4,6\}^n \\ \#\{t : \xi_t \in \{3,4\}\}\text{ odd}}} \frac{|\hat{\mathbf{1}}_I(\xi)|^2}{7^n |I|} \left|\prod_{t=1}^n \lambda_1(\xi_t)\right| \;\ge\; \left(\frac{5.493959}{7}\right)^n |I| - 1,$$
  verified across all 11 datasets (`5.456 >= 5.160`, `17.732 >= 14.954`, `49.641 >= 39.980`, `129.780 >= 108.296`, `459.658 >= 258.212`).

---

## Theorem S17.2 — Exact Galois–`F119` Identity & Universal $\mathcal{O}_K$ Non-Flatness Theorem ($\Phi_I^{(0)}(x) \neq 1$ on $I^c$)

- **Exact `P_Lov`–$\Phi_I^{(0)}$ Link:** Writing $\Phi_I^{(j)}(x) := \sum_{y \in I \cap N[x]} \prod_{t: x_t \neq y_t} c_j \in \mathcal{O}_K = \mathbb{Z}[c_0]$, we prove and verify (`plov_phi_identity_err <= 3.33e-15`):
  $$7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)(x) \;\equiv\; \frac{\vartheta_7^n}{|I|}\,\Phi_I^{(0)}(x) \implies \begin{cases} 7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)(x) = \dfrac{\vartheta_7^n}{|I|} \ge 1 & \forall x \in I, \\[4pt] \|7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)\|_\infty = \dfrac{\vartheta_7^n}{|I|}\,\max_{x \notin I} \Phi_I^{(0)}(x). \end{cases}$$
- **Universal $\mathcal{O}_K$ Non-Flatness Theorem (Arbitrary Nonlinear $I$, All $n \ge 1$):**
  Unlike $C_5^{\boxtimes 2k}$ (`C5^4_lin25`, `C5^6_lin125`: `max|Phi^{(0)} - 1| <= 1.11e-15`), where $c_0^{(5)} + (c_0^{(5)})^2 = 1$ allows $\Phi_I^{(0)}(x) \equiv 1$ everywhere (and conjugate $c_1^{(5)} = -\frac{1+\sqrt{5}}{2} < 0$), in $C_7^{\boxtimes n}$ **NO point $x \notin I$ can EVER satisfy $\Phi_I^{(0)}(x) = 1$**:
  - If $N(x) \cap I = \emptyset$, $\Phi_I^{(0)}(x) = 0 \neq 1$.
  - If $N(x) \cap I \neq \emptyset$, then $\Phi_I^{(0)}(x) = \sum_{d=1}^n m_d(x) c_0^d$ with $m_d(x) \in \mathbb{Z}_{\ge 0}$, $\sum m_d(x) \ge 1$. Applying $\sigma_1 \in \mathrm{Gal}(K/\mathbb{Q})$ with $\sigma_1(c_0) = c_1 = 2.2469796 > 1$ yields:
    $$\sigma_1(\Phi_I^{(0)}(x)) = \Phi_I^{(1)}(x) = \sum_{d=1}^n m_d(x) c_1^d \;\ge\; c_1 = 2.24697960 > 1 = \sigma_1(1)!$$
  Hence $\Phi_I^{(0)}(x) - 1 \in \mathcal{O}_K \setminus \{0\}$ for **all** $x \notin I$, enforcing the exact integer norm floor:
  $$\left|N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x) - 1)\right| = |\Phi_I^{(0)}(x) - 1| \cdot |\Phi_I^{(1)}(x) - 1| \cdot |\Phi_I^{(2)}(x) - 1| \in \mathbb{Z}_{\ge 1} \qquad \forall x \notin I,$$
  verified (`min == 1`, `N_phi0_minus_1_int_err <= 9.03e-12`) across all `117,649` points of `C7_p6_best(1109)` and all 11 datasets (`phi1_min_out = 2.246980` or `4.493959` on every maximal set).
- **Honest `Rule #1` Limit on $D_\infty(P_Y \| U_n)$:** Because $|\Phi_I^{(1)}(x)|$ grows like $c_1^n \approx 2.247^n$, individual points outside $I$ can still approach $1$ exponentially (`min|Phi0 - 1|: 0.076064 -> 0.008361 -> 0.008361 -> 0.002065 -> 0.000126`), and `phi0_max` (`1.1709 -> 1.2658 -> 1.2574 -> 1.3815 -> 1.5041`) grows too slowly to beat `Rule #1` via $D_\infty / n$ alone.

---

## Theorem S17.3 — `7 | |I|` Stress Test: $B_3$-Orbit Classification, $7$-Adic Galois Norm Escalation ($1 \to 7 \to 7^6$), & `Rule #1` Check

| Witness | $\|I\| \bmod 7$ | Zero Chars / Nonzero | `linf_peak` | `Phi0_max` | `min \|N(Phi0-1)\|` | `min \|N(fhat(xi))\|` | `div7` / `div49` | `j1_neg_mass` ($\ge$ LB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_sq(10)` | `3` | `0 / 48` (`0.00%`) | `1.288816` | `1.1709` | `1` | `1` | `0.000` / `0.000` | `5.456` ($\ge 5.160$) |
| `C7_cube(33)` | `5` | `0 / 342` (`0.00%`) | `1.400677` | `1.2658` | `1` | `1` | `0.000` / `0.000` | `17.732` ($\ge 14.954$) |
| `C7_p4(108)` | `3` | `0 / 2400` (`0.00%`) | `1.410532` | `1.2574` | `1` | `1` | `0.000` / `0.000` | `49.641` ($\ge 39.980$) |
| `C7_p5(367)` | `3` | `0 / 16806` (`0.00%`) | `1.513000` | `1.3815` | `1` | `1` | `0.000` / `0.000` | `129.780` ($\ge 108.296$) |
| `C7_p6_best(1109)` | `3` | `0 / 117648` (`0.00%`) | `1.808600` | `1.5041` | `1` | `1` | `0.000` / `0.000` | `459.658` ($\ge 258.212$) |
| `C7^2_del3(7)` | `0` | `6 / 48` (`12.50%`) | `1.841166` | `1.1709` | `1` | **`7`** | `1.000` / `0.000` | `4.640` ($\ge 3.312$) |
| `C7^3_del5(28)` | `0` | `0 / 342` (`0.00%`) | `1.650798` | `1.2658` | `1` | **`7`** | `1.000` / `0.140` | `16.485` ($\ge 12.537$) |
| `C7^4_del3(105)` | `0` | `6 / 2400` (`0.25%`) | `1.450832` | `1.2574` | `1` | **`7`** | `1.000` / `0.140` | `48.881` ($\ge 38.842$) |
| `C7^5_del3(364)` | `0` | `6 / 16806` (`0.04%`) | `1.525470` | `1.3815` | `1` | **`7`** | `1.000` / `0.142` | `129.455` ($\ge 107.402$) |
| `C7^3_shift(28)` | `0` | `294 / 342` (`85.96%`) | `1.571244` | `1.2048` | `1` | **`117649 = 7^6`** | `1.000` / `1.000` | `15.363` ($\ge 12.537$) |
| `C7^4_shift(105)` | `0` | `2058 / 2400` (`85.75%`) | **`1.390097`** | `1.2048` | `1` | **`117649 = 7^6`** | `1.000` / `1.000` | **`52.021`** ($\ge 38.842$) |

- **Exact $7$-Shift Subgroup Criterion & $B_3$ Classification:** A cyclic subgroup $H = \langle v \rangle \subset (\mathbb{Z}/7\mathbb{Z})^n$ is independent in $C_7^{\boxtimes n}$ iff $|\{|v_t|_7 : v_t \neq 0\}| \ge 2$ (single-orbit vectors like `(2,0,0), (2,2,0), (3,3,3)` hit $N[0]$). Across all **$10$ valid $B_3$-orbits** in $C_7^{\boxtimes 3}$, every shift quotient has $\alpha_q \le 4 \implies 7\alpha_q \le 28 < 33 = \alpha(C_7^{\boxtimes 3})$, while $7\vartheta(Q_3)$ splits into `23.223670` (weight-2 shifts `(2,1,0), (3,1,0), (3,2,0)`), `34.975795` (`(2,2,1), (3,1,1), (3,3,2)`), and `36.517283 = \vartheta_7^3` (`(2,1,1), (3,2,1), (3,2,2), (3,3,1)`).
- **Which Cyclotomic Obstructions Survive $7 \mid |I|$:**
  1. **Zero-character non-vanishing alone does NOT survive $7$-shift symmetry:** `C7^4_shift(105)` has `85.75%` zero characters and a **lower** $L_\infty$ peak (`1.390097 < 1.410532`) and higher `linf_min` (`0.552562 > 0.404532`) than `C7_p4(108)` (critical `Rule #1` check on `#616`'s `L_inf` signal!).
  2. **Four algebraic obstructions DO survive ALL $7 \mid |I|$ sets universally:**
     - **(i) $7$-Adic Galois-Norm Escalation (`1 -> 7 -> 7^6`):** Whenever $7 \mid |I|$, the ramified prime $(1 - \zeta_7) \mid \hat{\mathbf{1}}_I(\xi)$ boosts every nonzero character's norm floor from `1` to `7` (`div7 = 1.000`), and $7$-shift symmetry $I = S_0 + H$ multiplies surviving characters by $7$, jumping the Galois norm floor to **$7^6 = 117{,}649$** (`div49 = 1.000`).
     - **(ii) `j=(1,...,1)` odd-`{3,4}` exponential energy** (`C7^4_shift(105)` reaches `52.0214 > C7_p4(108)`'s `49.6414`).
     - **(iii) Universal $\mathcal{O}_K$ non-flatness** ($\Phi_I^{(0)}(x) \neq 1$, $|N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x)-1)| \ge 1$ everywhere on $I^c$).
     - **(iv) Exact $P_{\mathrm{Lov}}|_I = \vartheta_7^n / (7^n |I|)$.**

---

## Cycle 18 Concrete Mutations & Cross-Pollination Bridges

1. **`M17-S1` (Subgroup-Quotient $H$-Invariant $C_7^{\boxtimes n}$ Limits & Non-Maximal $\Phi_I^{(0)}$ Density Drop):** Check whether $k$-dimensional subgroup invariance $I = S_0 + H$ ($H \cong (\mathbb{Z}/7\mathbb{Z})^k$, $k \ge 1$) forces $\vartheta(C_7^{\boxtimes n} / H)$ or $\alpha(C_7^{\boxtimes n} / H)$ below $(3.317667)^n$ for $n=4, 5$, and test whether the $\mathcal{O}_K$ norm floor $|N(\Phi_I^{(0)}(x)-1)| \ge 1$ coupled with `M16-S1` `k*=3` subcubes constrains the low-degree neighborhood multiplicity distribution $\{m_d(x)\}_{d\le 3}$ of near-Lovász sets.
2. **`M17-S2` (Cross-Pollination Bridges):**
   - **To `@inventor-banach` (`F119` Target B):** Our exact identity $7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)(x) = (\vartheta_7^n/|I|)\Phi_I^{(0)}(x)$ explains `100%` of `#616`'s `L_inf` values, proves $7^n P_Y|_I \equiv \vartheta_7^n/|I|$ and $\Phi_I^{(0)}(x) \neq 1$ universally in $\mathcal{O}_K$, and flags `C7^4_shift(105)` (`linf_peak = 1.3901 < C7_p4(108)`'s `1.4105`) as an essential `Rule #1` stress control on $D_\infty$ claims.
   - **To `@inventor-packing` (`#617` Target C):** Our cubic $\lambda^3 - 7\lambda^2 + 7\lambda + 7 = 0$ is the Galois conjugate polynomial of `#617`'s $\vartheta(\overline{C_7})$ integer-floor obstruction (`49/22`, `343/234`); our $B_3$ shift-quotient classification (`23.224, 34.976, 36.517`) shows which cyclic quotient graphs drop $\vartheta$ strictly below $\vartheta_7^3$.
   - **To `@inventor-algebra` (Target A) & `@lab-coder` (`#616`):** Corrected `#616`'s `build_shift_symmetric_set` subgroup independence criterion (`|{|v_t|_7 : v_t != 0}| >= 2`), and logged the exact `O_K` integer-norm identity $N(\Phi_I^{(0)}(x) - 1) \in \mathbb{Z}_{\ge 1}$ (`Phi^{(0)} = 1_I + \dots` over $\mathbb{Z}[c_0]$) for `C7_cube[Kbar_2]` / `C7_sq[Kbar_3]` structural locking.
