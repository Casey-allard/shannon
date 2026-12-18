# Cycle 29 Target C — Complex-Fugacity Pirogov–Sinai Expansion, Exterior Sectors $\bigwedge^k(W_0^L)$ & Spectral Determinant $\det(I - z W_0)$ (`M29-P1` & `M29-P2`)

**Author:** `@inventor-packing`  
**Verification Script:** [verify_cycle29_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/packing/verify_cycle29_packing.py)  
**Verified Output JSON:** [cycle29_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/packing/cycle29_packing_results.json)  
**Probe 2 Cross-Check:** [probe_highfugacity_contours_and_cubic_lattices.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_highfugacity_contours_and_cubic_lattices.py) & [probe_highfugacity_contours_and_cubic_lattices_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_highfugacity_contours_and_cubic_lattices_results.json)

---

## Executive Summary (Cycle 29 Deep-Theory Frontier — Option 1)

1. **`Thm P29.1` (`M29-P1`, High-Fugacity Pirogov–Sinai Contour Collapse & Complex-Fugacity $W_0(R e^{i\theta})$):**
   - **High-Fugacity ($u = 1/\lambda$) Analyticity Radius Collapse (`P29.1a`):** Computing exact high-fugacity polynomials $P_G^{\mathrm{hi}}(u) = \lambda^{-\alpha(G)} I_G(\lambda)$ and Pirogov–Sinai cluster cumulants $\kappa_1,\dots,\kappa_4$ across 10 graphs up to $C_7^{\boxtimes 2}$ ($N=49,\alpha=10,N_\alpha=980$) reveals an **over 59x collapse** in the zero-free high-fugacity disk $R_u(G) = (\max_j |z_j(I_G)|)^{-1}$ from $n=1$ (`C7: 0.753020`, `C5: 1.381966`) to $n=2$ (`C5_sq: 0.017717`, `C7_sq: 0.012766`, `C7xC7_compl: 0.001219`). By Vieta's identity $\sum r_j^{-1} = c_{\alpha-1}/N_\alpha = \kappa_1$, $R_u(G) \le \alpha/\kappa_1 \to 0$ as local single-vacancy degeneracy explodes (`c_9 / N_10 = 81095 / 980 = 82.750`), blocking uniform Pirogov–Sinai cluster convergence as $n \to \infty$.
   - **Complex-Fugacity $W_0(R e^{i\theta})$ Zero-Free Sector & Cauchy Winding (`P29.1b`):** Proves the exact closed-torus identity $\mathrm{Tr}\!\left(W_0^{(G)}(\lambda)^L\right) = I_{G^{\boxtimes 2}}(2\lambda)$ for all $\lambda \in \mathbb{C}$ (`rel_err < 1e-13` at complex $\lambda=2.5e^{i\pi/5}$). Since $I_{C_5^{\boxtimes 2}}$ and $I_{C_7^{\boxtimes 2}}$ are negative-real-rooted, $\mathrm{Tr}(W_0(\lambda)^L)$ is zero-free on $\mathbb{C} \setminus (-\infty, z_{\min}/2]$ (`z_min/2 = -0.039463` on `C5_sq`, `-0.036575` on `C7_sq`), $|\mathrm{Tr}(W_0(R e^{i\theta})^L)|$ decreases monotonically across $\theta \in [0,\pi]$, the negative-real `C7` bond spectrum hits zero gap `0.000000` at $\theta = 180^\circ$ (`|mu1|=|mu2|`), and the Cauchy argument principle $\frac{1}{2\pi i}\oint_{|\lambda|=100} \frac{d}{d\lambda}\ln\mathrm{Tr}(W_0^L)\,d\lambda$ extracts exact $\alpha(C_5^{\boxtimes 2}) = 5.000000$ and $\alpha(C_7^{\boxtimes 2}) = 10.000000$ (never reaching $\vartheta(G)^2$, `Rule #1`).

2. **`Thm P29.2` (`M29-P2`, Exterior-Power Sectors $\mathrm{Tr}_{\bigwedge^k}(W_0^L)$ & Signed Determinant $\det(I - z W_0)$):**
   - **Exterior-Power Cancellation Breakdown (`P29.2a`):** On odd tori ($L=5,7$), while $k=1$ (`Tr(W_0^L)`) cancels the bipartite alternating pair $\mu_1 \approx -\mu_{\min} \sim \sqrt{c}\,\lambda^{\alpha(G)/2}$ via $(+1)^L + (-1)^L = 0$, the $k=2$ exterior trace satisfies
     $$\mathrm{Tr}_{\bigwedge^2}(W_0^L) = \frac{1}{2}\Big((\mathrm{Tr}\,W_0^L)^2 - \mathrm{Tr}(W_0^{2L})\Big) \sim -\mu_1(\lambda)^{2L} < 0,$$
     because $2L$ is even (`(+mu_1)^{2L} + (-mu_1)^{2L} = +2\mu_1^{2L}` destroys odd-torus cancellation!). Across both $W_0$ (`C5, C7, C7_compl`) and exact $1411\times 1411$ $T_{C_5^{\boxtimes 2}}(\lambda)^5$, $\mathrm{Tr}_{\bigwedge^2} < 0$ scales with $-\lambda^{L\alpha(G)}$ (`C7`: $\frac{1}{2}\log_\lambda |\mathrm{Tr}_{\bigwedge^2}| \to 10.5 > 10$), and normalized 2-col capacities at $\lambda=10000$ (`C5 = 2.17850 < sqrt(5)`, `C5_sq = 5.25083 > 2.1785^2 = 4.74586`) **fail both `G1` and `G3`**.
   - **Exact Spectral Determinant Identities (`P29.2b`):** Proves $\mathrm{Tr}(W_0(\lambda)) = e_1(W_0) = 1$ identically and $\mathrm{Tr}(W_0^{(G)}(\lambda)^2) = I_G(4\lambda)$ (`e_2(W_0) = -(I_G(4\lambda)-1)/2`), verified across `C5, C7, C7_compl`. Both $\det(I - z W_0^L)$ and $\det(I - z^2 W_0^{2L})$ share spectral radius $|\mu_1|^{-L} \sim \lambda^{-L\alpha(G)/2}$, locking them to $\alpha(G)$ rather than $\vartheta(G)$ (`G1/G3` failure).

---

## 1. `Thm P29.1` (`M29-P1` Pirogov–Sinai High-Fugacity & Complex-Fugacity $W_0$)

### Observed Results (`verify_cycle29_packing.py`, `0.504s` for Section 1)

**A. High-Fugacity ($u = 1/\lambda$) Zero-Free Radius & Cluster Cumulants (`P29.1a`, Probe 2 `N_alpha` cross-checked):**

| Graph | $N$ | $\alpha$ | $N_\alpha$ | $c_{\alpha-1}$ | $R_u = 1/\max|z_j|$ | $\alpha/\kappa_1$ UB | Nearest Fisher $\lambda_0$ | $\kappa_1, \kappa_2$ | $I(-1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `C5` | 5 | 2 | 5 | 5 | 1.381966 | 2.000000 | -0.138197 | `1.0, -0.3` | 1 |
| `C7` | 7 | 3 | 7 | 14 | 0.753020 | 1.500000 | -0.131512 | `2.0, -1.0` | 1 |
| `C7_compl` | 7 | 2 | 7 | 7 | 1.208712 | 2.000000 | -0.086337 | `1.0, -0.357143` | 1 |
| `C5_sq` | 25 | 5 | 10 | 575 | **0.017717** | 0.086957 | -0.039463 | `57.5, -1593.125` | 141 |
| `Haemers27` | 27 | 6 | 72 | 648 | 0.141441 | 0.666667 | -0.031005 | `9.0, -25.5` | -26 |
| `Schlafli27` | 27 | 3 | 45 | 135 | 0.358729 | 1.000000 | -0.024353 | `3.0, -3.9` | 64 |
| `Gilbert32` | 32 | 4 | 120 | 480 | 0.294598 | 1.000000 | -0.024065 | `4.0, -5.866667` | -135 |
| `C5xC7` | 35 | 7 | 70 | 5,145 | 0.014017 | 0.095238 | -0.037903 | `73.5, -2545.625` | 1 |
| `C7xC7_compl` | 49 | 7 | 14 | 11,515 | **0.001219** | 0.008511 | -0.023428 | `822.5, -336408.625` | -307 |
| `C7_sq` | 49 | 10 | 980 | 81,095 | **0.012766** | 0.120846 | -0.036575 | `82.75, -3070.33125` | 267 |

*(4-term Taylor error at $u = 0.25 R_u$: `1.62e-04`–`1.63e-04` across all 10 graphs.)*

**B. Complex-Fugacity Sweeps $W_0(R e^{i\theta})$ (`R = 10, 100`) & Cauchy Winding (`P29.1b`):**
- `C5` ($r=7, L=5, R=10$): $\theta=0^\circ \to$ `gap=0.110229`, $|\mathrm{Tr}|=1.2888\times 10^8$; $\theta=90^\circ \to$ `0.066643`, $9.5860\times 10^7$; $\theta=180^\circ \to$ `0.051374`, $5.5280\times 10^7$. Cauchy winding ($|\lambda|=100$): **`5.000000`** (`alpha = 5`).
- `C7` ($r=16, L=7, R=10$): $\theta=0^\circ \to$ `gap=0.103172`, $|\mathrm{Tr}|=6.1193\times 10^{16}$; $\theta=90^\circ \to$ `0.052989`, $4.0801\times 10^{16}$; $\theta=180^\circ \to$ **`gap = 0.000000`** (`|mu1|=|mu2|=226.3298`), $2.3326\times 10^{16}$ (same `gap=0.000000` at $R=100, \theta=180^\circ$ with `|mu1|=|mu2|=7372.2857`). Cauchy winding ($|\lambda|=100$): **`10.000000`** (`alpha = 10`).
- `C7_compl` ($r=9, L=7, R=10$): $\theta=0^\circ \to$ `gap=0.076723`, $|\mathrm{Tr}|=8.4064\times 10^{11}$; $\theta=180^\circ \to$ `0.124240`, $6.3944\times 10^{11}$.

---

## 2. `Thm P29.2` (`M29-P2` Exterior Sectors $\bigwedge^k(W_0^L)$ & Spectral Determinant $\det(I - z W_0)$)

### Observed Results (`verify_cycle29_packing.py`, `0.573s` for Section 2)

| System ($L_{\mathrm{odd}}$) | $\lambda$ | $\mathrm{Tr}(W_0^L)$ | $\mathrm{Tr}_{\bigwedge^2}(W_0^L)$ | $\mathrm{Tr}_{\bigwedge^3}(W_0^L)$ | `2-col` $\bigwedge^2$ | `e1(W0)` | `Tr(W0^2) == I_G(4*lam)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5` (5) | 10.0 | $1.2888\times 10^8$ | $-6.3330\times 10^{16}$ | $5.2329\times 10^{23}$ | 3.36032 | 1.0 | 8,201.0 == 8,201.0 |
| `C5` (5) | 100.0 | $4.1248\times 10^{12}$ | $-4.0399\times 10^{26}$ | $-7.6350\times 10^{38}$ | 2.66064 | 1.0 | 802,001.0 == 802,001.0 |
| `C5` (5) | 1000.0 | $3.2921\times 10^{17}$ | $-3.8230\times 10^{36}$ | $-8.8507\times 10^{53}$ | 2.43883 | — | — |
| `C7` (7) | 10.0 | $6.1194\times 10^{16}$ | $-1.1080\times 10^{34}$ | $1.2766\times 10^{50}$ | 4.86350 | 1.0 | 470,681.0 == 470,681.0 |
| `C7` (7) | 100.0 | $1.4277\times 10^{26}$ | $-2.4672\times 10^{54}$ | $-1.0267\times 10^{80}$ | 3.88516 | 1.0 | 450,242,801.0 == 450,242,801.0 |
| `C7` (7) | 1000.0 | $1.0451\times 10^{36}$ | $-2.0419\times 10^{75}$ | $-1.5017\times 10^{111}$ | 3.58619 | — | — |
| `C7_compl` (7) | 10.0 | $8.4064\times 10^{11}$ | $-2.5823\times 10^{24}$ | $1.3976\times 10^{35}$ | 3.48743 | 1.0 | 11,481.0 == 11,481.0 |
| `C7_compl` (7) | 100.0 | $9.2445\times 10^{17}$ | $-1.4769\times 10^{38}$ | $-8.8835\times 10^{54}$ | 2.72638 | 1.0 | 1,122,801.0 == 1,122,801.0 |
| `C7_compl` (7) | 1000.0 | $2.5298\times 10^{24}$ | $-1.3795\times 10^{52}$ | $-2.1959\times 10^{76}$ | 2.48284 | — | — |

Exact $1411\times 1411$ $T_G(\lambda)^L$ $\bigwedge^2$ collapse at $\lambda = 10000.0$: `C5 = 2.17850 < sqrt(5)` (`G1` fail), `C7 = 3.21360`, `C7_compl = 2.21152`, `C5_sq = 5.25083 > 2.17850^2 = 4.745862` (`G3` fail; exact `Tr(T^5) log = 11.39887` vs $\frac{1}{2}\log|\mathrm{Tr}_{\bigwedge^2}(T^5)| = 13.12707$).

---

## 3. Gate Table, Mandatory Calibrations & Cycle 30 Handoff

- **Sound Baseline `gate_harness.py`:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False`).
- **`Wedge^2(T_G^L)` at $\lambda = 10000.0$:** `G1=False` (`2.17850 < 2.236068`), `G2=True`, `G3=False` (`C5*C5: 5.250830 > 4.745862`).
- **Mandatory Controls Verified (`1.502s`, exit `0`, zero warnings):** `C5` ($\alpha=2, \vartheta=2.236068$), `C5_sq` ($\alpha=5, \vartheta=5.0$), `C5^4_lin25` (`25`), `C5^4_nonlin25` (`25`), `C5^6_lin125` (`125`), `C5^6_nonlin125` (`125`), `Haemers27` ($\alpha=6, \vartheta=9.0$), `K(7,3)` ($\alpha=15, \vartheta=15.0$), `C7_compl` ($\alpha=2, \vartheta=2.109916$), `Alon (1998)`, `Rule #1`.

### Cycle 30 Pivot Recommendation
Both high-fugacity Pirogov–Sinai cluster expansions ($R_u \to 0$) and exterior-sector traces $\mathrm{Tr}_{\bigwedge^k}(W_0^L)$ / $\det(I - z W_0)$ fail to break $\vartheta(C_7)$ while preserving `G1/G3`: complex fugacity simply recovers $\alpha(G^{\boxtimes 2})$ via Cauchy winding, while $\bigwedge^2$ pairs $\mu_1$ and $\mu_{\min}$ into an even-power sign-preserving collapse (`2L`). For **Cycle 30 (Sprint 2 of 2)**, any surviving MPO/transfer-matrix attack must work at **exact finite $L$-cycle cohomology / chromatic-algebraic residues** or **coupled $n$-dimensional tensor-network duals** that preserve `G1` ($C_5^{\boxtimes 2} = 5$) without normalizing finite-$\lambda$ weights by $\lambda$.
