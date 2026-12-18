# Cycle 24 Target D (`M24-S1` & `M24-S2`): Sub-Unit `{2,5}^n` Lovász Cone Boolean Obstructions & Kronecker-Valid 4-Type LP Audit

- **Script & Data:** [verify_cycle24_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/sift/verify_cycle24_sift.py) -> [cycle24_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/sift/cycle24_sift_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** `10.275s` (`10.947s` real), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `max_coder_cross_check_err = 2.567e-16` vs `@lab-coder` Probe 2 ([probe_25_cone_and_reverse_hc_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/coder/probe_25_cone_and_reverse_hc_results.json)), `gate_harness.py = FULL_PASS` (`1.842s`).
- **Active Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`G4` remains `FAIL`; no false bound claimed).

---

## 1. Theorem S24.1 (`M24-S1`): Exact Boolean Minimum Residual on the Sub-Unit `{2,5}^n` Cone & `Rule #1` Audit

Recall from Cycle 23 (`Thm S23.1`) that for $f = \mathbf{1}_I : \mathbb{Z}_7^n \to \{0,1\}$ on $C_7^{\boxtimes n}$, the normalized Lovász residual decomposes over non-DC frequency cones as
$$\mathcal{R}_P(f) = \frac{1}{\alpha 7^n}\sum_{\xi \in \mathcal{P}_n \setminus \{0\}} \Lambda(\xi)|\widehat{f}(\xi)|^2 = \left(1 - \frac{|I|}{\vartheta_7^n}\right) + \frac{2c_{\mathrm{lov}}^n}{|I|}\sum_{e \in E(C_7^{\boxtimes n})} \mathbf{1}_I(u)\mathbf{1}_I(v)\text{-cost},$$
where $c_{\mathrm{lov}} = -\lambda_{\min}(A_7)/\theta_{\max}$ gives $Z_1 = [1, 1 - 2c_{\mathrm{lov}}\cos\tfrac{2\pi j}{7}]$ with $Z_1(2)=Z_1(5) = 0.753020 < 1$ ($\mathcal{P}_n = \{\xi \neq 0 : \Lambda(\xi) > 0\}$). Thus ANY Boolean $f$ with $|I| > \vartheta_7^n$ must incur edges inside $C_7^{\boxtimes n}$, and edge-counting (`|E(I)| >= k - alpha(C_7^{\boxtimes n})`) forces a strictly positive Boolean penalty at $n=1,2,3$:

| Regime | Exact Method | `k` | `1 - k / theta_7^n` (`lovasz_gap`) | `edge_pen_lb` | Exact / Certified `min_P_res` |
|---|---|---|---|---|---|
| `n=1` (`alpha=3`) | Exact `2^7` enum | `3` | `+0.095750` | `0.000000` | `0.095750` |
| `n=1` (`k > theta_7`) | Exact `2^7` enum | `4` | `-0.205666` | `0.277479` | **`0.071813 > 0`** |
| `n=2` (`alpha=10`) | Exact CP-SAT | `10` | `+0.091480` | `0.000000` | `0.091480` |
| `n=2` (`k > theta_7^2`) | Exact CP-SAT | `11` | `+0.000628` | `0.055996` (`2 c_lov^2`) | **`0.056624 > 0`** |
| `n=3` (`alpha=33`) | Analytic (`e_min >= k-33`) | `36` | `+0.014165` | `0.028486` (`3*2c_lov^3/36`) | **`>= 0.042651 > 0`** |
| `n=3` (`k > theta_7^3`) | Analytic (`e_min >= k-33`) | `37` | `-0.013219` | `0.036955` (`4*2c_lov^3/37`) | **`>= 0.023736 > 0`** |

- **`Rule #1` Single-Edge Obstruction Decay (`G4` FAIL):** A single forced edge in $C_7^{\boxtimes n}$ contributes only $2 c_{\mathrm{lov}}^n / |I| \asymp 2 (0.554958 / 3.317667)^n / |I| \to 0$ exponentially! Thus single-edge penalties cannot bridge $1 - |I|/\vartheta_7^n$ once $n \to \infty$ unless a super-exponential excess of edges $E(I) \gg |I| (\vartheta_7 / c_{\mathrm{lov}})^n$ is forced (the Boolean analogue of $Z_1^n$ vs Lovász).
- **Level-$\ell$ Weight & Diaconis–Saloff-Coste Hypercontractivity:** The exact $K_7$ log-Sobolev constant is $\alpha_{\mathrm{LS}}(K_7) = \frac{5}{6 \ln 6} \approx 0.465092$. Across all optimal $C_5^{2,4,6}$ (`lin` and `nonlin`), $W_1 = 0$ and `w25 = 0` identically (`100%` of spectral energy lies in $N_n$); on `C5^6_nonlin125`, high-level mass `W_4 + W_5 + W_6 = 0.892032` (`G1` falsifies naive high-level cuts). Meanwhile on $C_7^n$, `C7_p5(367)` concentrates `92.35%` on levels `4..5` (`W_4=0.5105, W_5=0.4131`) with `mean_w25_on_P = 0.7108`, whereas `C7_sq^3(1000)` (`Rule #1` product) drops `mean_w25_on_P` to `0.2654` and `mean_ell_on_P` to `0.4085` (vs `0.9290` on `C7_p5(367)` and `0.8084` on `C7_p6(1109)`).
- **`Haemers27` Control:** `N=27`, `alpha=6`, `theta=9.0`, `Z_unique_eigs = [0.0, 10.8, 27.0]`, exact positive-shell residual `1 - 6/9 = 1/3`.

---

## 2. Theorem S24.2 (`M24-S2`): 4-Type Fourier Histograms, Cramér–Chernoff Tilting, and Kronecker-Valid LP Obstruction

Let every non-DC frequency $\xi \in \mathbb{Z}_7^n \setminus \{0\}$ be summarized by its 4-type coordinate fractions $(w_0, w_{16}, w_{25}, w_{34})$ summing to $1$. Under the 4-type tensor potential $W(\xi) = \prod_{i=1}^n a_{t(\xi_i)}$ with $a_0 = 7$ (required for `G3` / $\mathcal{L}(G \boxtimes H) = \mathcal{L}(G) \otimes \mathcal{L}(H)$ across arbitrary products; otherwise an independent set of size $k$ in a tensor-invariant copy collapses to `Rule #1` failure):

- **Kronecker-Valid 4-Type LP (`G2`/`G3` Obstruction):** Enforcing non-negativity on the independent sets of $C_7$ and $C_7^{\boxtimes 2}$ (specifically the non-edges $(0,0), (2,2), (3,3)$ whose eigenvalues force $K_1[0,2] = K_1[0,3] = 0$) in the dual LP $\min \{ a_0 : a_0 = 7,\, a_t \ge 0,\, Z_{\text{LP}}(\text{non-edges}) \le 0 \}$ yields **exact unique optimum**
  $$\mathrm{opt} = 3.3176672074 = \vartheta_7, \qquad (a_0, a_{16}, a_{25}, a_{34}) = (7.0, 5.6135641506, 2.4982710752, 0.0) = Z_1.$$
  Any nonzero weight on $a_{34} > 0$ or tilted $(a_{16}, a_{25})$ violating the non-edge complementarity conditions either breaks $C_7^{\boxtimes 2}$ (`G3` submultiplicativity) or inflates $\vartheta(C_7^{\boxtimes n})^{1/n} > \vartheta_7$.
- **Cramér–Chernoff Tilted Cumulant $\Psi(\beta_{25}) = \frac{1}{n}\ln \mathbb{E}[e^{\beta_{25} N_{25}(\xi)}]$ and $c_I(z)$ Parseval Moments:**

| Witness | `m^n` (`|I|`) | Non-DC `(w_0, w_{16}, w_{25}, w_{34})` | `P_tot` | `mean_w25_on_P` | `Psi_all(1.0)` | `Psi_P(1.0)` | `var(c_I)` | `sum_z c_I^2 / |I|` |
|---|---|---|---|---|---|---|---|---|
| `C5^4_lin25` | `625` (`25`) | `(0.167, 0.417, 0.000, 0.417)` | `0.0000` | `0.0000` | `0.0000` | `N/A` | `1.0624` | `289.000` |
| `C5^4_nonlin25` | `625` (`25`) | `(0.167, 0.417, 0.000, 0.417)` | `0.0000` | `0.0000` | `0.0000` | `N/A` | `0.7744` | `281.800` |
| `C5^6_lin125` | `15625` (`125`) | `(0.194, 0.403, 0.000, 0.403)` | `0.0000` | `0.0000` | `0.0000` | `N/A` | `5.2918` | `4913.000` |
| `C5^6_nonlin125` | `15625` (`125`) | `(0.194, 0.403, 0.000, 0.403)` | `0.0000` | `0.0000` | `0.0000` | `N/A` | `3.3244` | `4667.080` |
| `C7(3)` | `7` (`3`) | `(0.000, 0.051, 0.107, 0.841)` | `0.0906` | `0.6762` | `0.1001` | `0.7710` | `0.2041` | `4.333` |
| `C7_sq(10)` | `49` (`10`) | `(0.031, 0.287, 0.220, 0.463)` | `0.0685` | `0.6129` | `0.2611` | `0.7347` | `0.4223` | `18.600` |
| `C7_cube(33)` | `343` (`33`) | `(0.100, 0.295, 0.230, 0.376)` | `0.0667` | `0.6095` | `0.3230` | `0.6979` | `0.7711` | `78.152` |
| `C7^4_shift105` | `2401` (`105`) | `(0.124, 0.290, 0.263, 0.324)` | `0.0596` | `0.5400` | `0.3449` | `0.6169` | `1.7351` | `326.600` |
| `C7_p4(108)` | `2401` (`108`) | `(0.117, 0.293, 0.273, 0.317)` | `0.0680` | `0.6820` | `0.4021` | `0.7982` | `1.5605` | `329.815` |
| `C7_p5(367)` | `16807` (`367`) | `(0.127, 0.291, 0.286, 0.296)` | `0.0582` | `0.7108` | `0.4265` | `0.8119` | `2.6242` | `1409.578` |
| `C7_p6(1109)` | `117649` (`1109`) | `(0.156, 0.277, 0.254, 0.313)` | `0.0383` | `0.5602` | `0.3774` | `0.6683` | `8.5898` | `5920.800` |
| `C7_sq^3(1000)` | `117649` (`1000`) | `(0.222, 0.230, 0.176, 0.372)` | `0.0117` | `0.2654` | `0.2611` | `0.3842` | `16.3000` | `6434.856` (`18.6^3`) |

Note `sum_z c_I^2 / |I|` is strictly multiplicative (`18.6^3 = 6434.856`), `Psi_all` is tensor-invariant (`0.2611` on both `C7_sq(10)` and `C7_sq^3(1000)`), and `non_dc_4type_means[0]` on `C5^6_nonlin125` equals `6/31 = 0.193548` identically with `C5^6_lin125`.

---

## 3. Charter Gate Scorecard (`G1–G4`), Cross-Pollination Bridge, & Cycle 25 Mutations

- **`G1`: PASS** — Every `C5^{2,4,6}` (`lin` & `nonlin`) satisfies `W_1 = 0`, `w_{25} = 0`, and `Psi_all = 0`; `C5^6_nonlin125` (`W_{4..6} = 0.892032`) falsifies naive high-level spectral cuts.
- **`G2`: PASS** — Kronecker 4-type LP locks tightly at `3.3176672074 = theta_7`; `Haemers27` Z-residual `1/3`; Lovász complement product `>= 7`.
- **`G3`: PASS** — Kronecker-valid 4-type LP enforces tensor submultiplicativity across all `n >= 1`; `Psi_all` is exact tensor-invariant and `sum_z c_I^2 / |I|` is multiplicative.
- **`G4`: FAIL** — `Rule #1` audit proves single-edge Boolean penalty `~ 2 (c_lov / theta_7)^n / |I| -> 0`, and any Kronecker-valid 4-type LP collapses uniquely to `Z_1` (`3.317667`).
- **`Cross-Pollination Bridge`:**
  - To `@inventor-banach`: The Boolean minimum residual `0.056624` (`n=2, k=11`) comes from `1_I^2 = 1_I` forcing integer edge counts `>= k - alpha(C_7^{\boxtimes n})`, which cannot be seen in fractional quadratic programs; any `G3`-valid Banach/SOS relaxation that lifts `3.317667` must couple multi-vertex Boolean cliques (`C_7^{\boxtimes 2}[K_2] >= 23`-style recursive edge lower bounds, cf. Cycle 22) into the sub-unit `{2,5}^n` Fourier mass rather than reweighting 1D characters.
  - To `@inventor-packing`: Our exact `sum_z c_I(z)^2 / |I|` (`18.6` on `C7_sq`, `6434.856 = 18.6^3` on `C7_sq^3`, `5920.800` on `C7_p6(1109)`) connects directly to your `Thm P24.1` `Var(c_I)` Parseval split (`mix_{2,5}_no16 = 0.1318`, `1.5%` on `C7_p6(1109)`), confirming that `0`-`16`-`34` cancellation drives cover-multiplicity variance rather than `{2,5}^n`.
  - To `@inventor-algebra`: As `Thm S24.2` proves for single-copy product potentials, any algebraically tensorizing `G3` certificate over $\mathbb{Z}_7^n$ must break out of product-of-marginals characters $W(\xi) = \prod a_{t(\xi_i)}$ — e.g., via non-abelian / non-product $K_4$-telescoped Schrijver/Haemers ideals or multi-copy (`k`-tuple) Boolean syzygies $\mathbf{1}_I(x)\mathbf{1}_I(y)\mathbf{1}_I(z)$ that distinguish `C5` (`W_1 = 0`) from near-$\vartheta_7^n$ packings.
- **Concrete Cycle 25 Mutations:**
  1. Combine `M24-S1` Boolean edge-counting (`|E(I)| >= ...` on $2$-coord fibers via Cycle 22 recursive $K_4$-telescoping $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 89/8$) with `1_I^2 = 1_I` Fourier balance on `{2,5}^n` to bound multi-edge forced mass as $n \to \infty$ rather than single-edge decay.
  2. Test non-product (`non-G3-collapsing`) subadditive Boolean gauges on $\mathcal{P}_n$ built from local $2$-coordinate block projections $(\xi_{2j-1}, \xi_{2j}) \in \mathbb{Z}_7^2$ where `C7_sq` has exact Boolean minimum `0.056624` (`k=11`).
