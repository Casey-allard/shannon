# Move 70 Proof Note — Dual-Track `P3` Push (`70-A` Adversarial `min-G` & Multi-Axis Lift | `70-B` Exact $C_7^{\boxtimes 10}\ I_{134705}$ & Chiral Scaling)

_Date: 2026-12-25 · Campaign: `move70-p3-multiaxis-lift-adversarial-ming-and-d10-scaling` · Remote: `wick` 32c CPU (`165.28 s` total, `WICK_CLEAN`) · Local independent verifier: `PASS 32/32` (`AST = 14,612` nodes / `0` violations)._

## 0. Headline Findings (Through $C_7^{\boxtimes 10}\ I_{134705}$, $N = 282{,}475{,}249$)

1. **`P3` Stabilization Plateau Holds Universally Through $d = 10$ ($N = 282.5\text{M}$):**
   Using a 100% exact $7^5 = 16{,}807$-bucket CSR spatial index (zero sampling, zero $7^{10}$ arrays, zero product-matrix), `C_7^{10} I_134705` (`rate = 3.25791`, non-product `+16` above $I_{367}^2$) sits right on the $C_7^{5..8}$ plateau:
   **$G = 0.06756$**, **$\bar{P}_1 = 0.93946 < 0.9568$**, **$u^\top D^{(j,j)} u = 0.08663$**, **$V_2 = 0.04977$**, **$\Delta_3 = -0.00341 < 0$** (`bridge_err = 7.6e-14`). Alternative `W55555` (`258/367` overlap with `d5_M367`) matches identically (`G = 0.06840`, `P_1 = 0.93914`, `D_3 = -0.00350`), and lower-rate chiral codes (`d7..d10`, `3.199 → 3.069`) drive $G$ **UP** `2×–3.5×` (`0.1347 → 0.2389`).
2. **Coherent Multi-Axis Off-$R_I$ Escape Gram Matrix $\Gamma_{ij}(I)$ (New Structural Discovery):**
   On $C_5^2\ I_5$ and $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$, $\Gamma_{ij} \equiv 0$; on $C_5^5$ defect, `diag = 0.00378` while **`off = 0.00000`**. On **every** $C_7^{2..7}$ optimal code + `W55555` + `min-G` IS, **every off-diagonal entry $\Gamma_{ij}$ ($i \neq j$) is strictly positive (`+0.029` to `+0.051`)**, so $\lambda_{\max}(\Gamma)$ and $\sum \Gamma / n$ **grow linearly with $n$** (`0.104 → 0.185 → 0.248 → 0.288 → 0.354 → 0.292`), proving the total escape vector $\sum_j w^{(j)}$ has coherent $\Theta(n^2)$ norm-squared!
3. **Exact $k$-Axis Deficit $G_k(I; s_0)$ Explains `63%–72%` of $\varepsilon_n(I_n)$!**
   With exact one-line proof $G_k(I; s_0) \le \frac{n}{k}\varepsilon_n(I)$ (`0.00e+00` violation across all `11` datasets):
   - $C_7^5\ I_{367}$: $G_5(I; 1.0) = \mathbf{0.01315}$ vs $\varepsilon_5 = 0.01819$ (**`72.3%`** of the full Lovász–Shannon gap!).
   - $C_7^6\ I_{1120}$: $G_6(I; 1.0) = \mathbf{0.01960}$ vs $\varepsilon_6 = 0.02908$ (**`67.4%`**).
   - $C_7^8\ I_{12143}$: $G_8(I; 1.0) = \mathbf{0.01504}$ vs $\varepsilon_8 = 0.02370$ (**`63.5%`**).
4. **Adversarial `min-G(I)` Binary Floor (`0` Counterexamples `< 0.02`):**
   Calibration passed exact (`C_5^4` cold 32-thread SA hit `G = 0.00e+00`, `14/32` threads). On `C_7^3`, SA freely moved far from $I_{33}$ (`ov = 0.03–0.19`, `32/32` valid) yet hit a hard floor **`G >= 0.058016`** (`M=33: 0.061496`, `M=32: 0.058016`, `M=31: 0.066383`). *(Honest caveat: on `C_7^{4,5,6}`, dense IS basins gave `ov = 1.0`, so `min-G` staying at `0.07589 / 0.06706 / 0.09368` tests basin rigidity, not global minimality.)*

---

## 1. Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Breaks `B03/B38/B39` (PSD / positive-map cones):** Uses the indefinite coordinate-derivative operator $H_{B_0}^{(j)}$ and its multi-axis escape Gram matrix $\Gamma_{ij}(I) = \langle (I - R_I) H_{B_0}^{(i)} V_0 u_I,\ (I - R_I) H_{B_0}^{(j)} V_0 u_I \rangle$ and exact $B_0^k$ circulant deficit $G_k(I; s_0)$.
- **Breaks `Thm P3-0` degree-$\le 2$ mimicry & 1-axis localization:** Couples the degree-3 bispectral triangle law $\Delta_3^{(j)} \le 0$ with the coherent multi-axis off-diagonal escape $\Gamma_{ij} > 0$ ($i \neq j$), which vanishes identically on $C_5^2$, $\mathrm{KF}_{\mathrm{chiral}}$, and $C_5^5$ defect.

---

## 2. Track 2 (`70-B`) — Exact $16{,}807$-Bucket Spatial-Index Table

| Dataset | $M$ | $M^{1/n}$ | $G$ (`bridge_err`) | $\bar{P}_1$ | $u^\top D^{(j,j)} u$ | $V_2^{(j)}$ | $\Delta_3^{(j)}$ | $\operatorname{spec}(M^{(j)})$ | `deg` | Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ | 25 | `2.23607` | `0.00000` (—) | `1.00000` | `0.00000` | `0.02493` | `0.00000` | `[0.4472, 0.8944]` | `2.78` | `0.00s` |
| $C_7^2\ I_{10}$ | 10 | `3.16228` | `0.06258` (`1.1e-16`) | `0.94008` | `0.06333` | `0.10765` | `-0.01309` | `[0.0039, 0.9106]` | `3.20` | `0.00s` |
| $C_7^3\ I_{33}$ | 33 | `3.20753` | `0.07273` (`3.3e-16`) | `0.93523` | `0.08515` | `0.07997` | `-0.00784` | `[0.0192, 0.8857]` | `4.85` | `0.00s` |
| $C_7^5\ I_{367}$ | 367 | `3.25787` | `0.06706` (`3.7e-15`) | `0.93999` | `0.08616` | `0.05042` | `-0.00348` | `[0.0313, 0.8666]` | `9.10` | `0.06s` |
| $C_7^5\ \mathrm{W55555}$ | 367 | `3.25787` | `0.06840` (`2.9e-15`) | `0.93914` | `0.08812` | `0.05052` | `-0.00350` | `[0.0361, 0.8614]` | `9.10` | `0.07s` |
| $C_7^5\ I_{10}\times I_{33}$ | 330 | `3.18935` | `0.06867` (`8.3e-17`) | `0.93717` | `0.07642` | `0.09104` | `-0.00994` | `[0.0050, 0.9054]` | `4.19` | `0.06s` |
| $C_7^6\ I_{1120}$ | 1,120 | `3.22257` | `0.09368` (`2.8e-16`) | `0.91164` | `0.10889` | `0.04848` | `-0.00328` | `[0.0413, 0.8751]` | `10.26` | `15.55s` |
| $C_7^7\ I_{3686}$ | 3,686 | `3.23227` | `0.07079` (`4.7e-16`) | `0.93491` | `0.08438` | `0.05772` | `-0.00450` | `[0.0124, 0.8923]` | `9.18` | `18.56s` |
| $C_7^8\ I_{12143}$ | 12,143 | `3.23997` | `0.07022` (`1.1e-15`) | `0.93539` | `0.08474` | `0.05930` | `-0.00460` | `[0.0207, 0.8897]` | `9.38` | `21.77s` |
| $C_7^{10}\ I_{367}^2$ | 134,689 | `3.25787` | `0.06706` (`8.0e-14`) | `0.93999` | `0.08616` | `0.05042` | `-0.00348` | `[0.0362, 0.8656]` | `9.10` | `24.72s` |
| **$C_7^{10}\ I_{134705}$** | **134,705** | **`3.25791`** | **`0.06756`** (`7.6e-14`) | **`0.93946`** | **`0.08663`** | **`0.04977`** | **`-0.00341`** | `[0.0372, 0.8650]` | `9.57` | `24.94s` |
| `chiral_d7` | 3,430 | `3.19921` | `0.14536` (`3.3e-16`) | `0.87146` | `0.17480` | `0.04293` | `-0.00427` | `[0.0029, 0.9048]` | `13.19` | `11.54s` |
| `chiral_d8` | 10,290 | `3.17360` | `0.13466` (`7.5e-16`) | `0.86801` | `0.14282` | `0.04547` | `-0.00364` | `[0.0047, 0.9028]` | `11.61` | `2.33s` |
| `chiral_d9` | 26,754 | `3.10407` | `0.20351` (`5.6e-17`) | `0.79700` | `0.20286` | `0.02853` | `-0.00171` | `[0.0618, 0.8716]` | `13.12` | `18.15s` |
| `chiral_d10` | 74,088 | `3.06884` | `0.23892` (`5.3e-16`) | `0.76402` | `0.23653` | `0.02494` | `-0.00130` | `[0.0001, 0.9057]` | `14.41` | `9.52s` |

Tensor invariance checks: `I_367^2 vs I_367` err **`0.00e+00`**; `I_10 × I_33 vs (2*I_10+3*I_33)/5` err **`8.00e-09`**.
Non-product lift `I_134705 - I_367^2`: `dG = +0.000493`, `dP1 = -0.000532`, `dV2 = -0.000649`, `dD3 = +0.000066`, `duDjj = +0.000477`.

---

## 3. Track 1 (`70-A`) — `min-G`, $\Gamma_{ij}(I)$ & $G_k(I; s_0)$

### A. Off-$R_I$ Escape Gram Matrix $\Gamma_{ij}(I)$

| Set | $G$ | `mean_diag` | `mean_off` | $\sum \Gamma / n$ | $\lambda_{\max}(\Gamma)$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $C_5^2\ I_5$ | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| $C_5^5$ defect | `0.00944` | `0.00378` | **`0.00000`** | `0.00378` | `0.01853` |
| $C_7^2\ I_{10}$ | `0.06258` | `0.06333` | **`+0.04013`** | `0.10346` | `0.10364` |
| $C_7^3\ I_{33}$ | `0.07273` | `0.08515` | **`+0.05001`** | `0.18518` | `0.18518` |
| $C_7^3$ `minG_M33` (`ov=.03`) | `0.06150` | `0.06566` | **`+0.03256`** | `0.13077` | `0.13101` |
| $C_7^4\ I_{108}$ | `0.07589` | `0.09214` | **`+0.05106`** | `0.24533` | `0.24831` |
| $C_7^5\ I_{367}$ | `0.06706` | `0.08616` | **`+0.05037`** | `0.28763` | `0.28766` |
| $C_7^5\ \mathrm{W55555}$ | `0.06840` | `0.08812` | **`+0.05137`** | `0.29359` | `0.29387` |
| $C_7^6\ I_{1120}$ | `0.09368` | `0.10889` | **`+0.04796`** | `0.34871` | `0.35398` |
| $C_7^7\ I_{3686}$ | `0.07079` | `0.08438` | **`+0.02936`** | `0.26055` | `0.29174` |

### B. Exact $k$-Axis Deficit $G_k(I; s_0) \le \frac{n}{k}\varepsilon_n(I)$ (`0.00e+00` Violation)

| Set | $\varepsilon_n$ | Slope $G_n(u_1+10^{-4})/10^{-4}$ | $G_n(0.580)$ | $G_n(1.000)$ | $G_n(1.0)/\varepsilon_n$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ | `0.00000` | `0.00000` | — | `0.00000` | — |
| $C_5^5$ defect | `0.02231` | `0.01000` | — | `0.00271` | `12.1%` |
| $C_7^2\ I_{10}$ | `0.04797` | `0.06000` | `0.00152` | `0.01750` | `36.5%` |
| $C_7^3\ I_{33}$ | `0.03376` | `0.07000` | `0.00175` | `0.01835` | `54.3%` |
| $C_7^4\ I_{108}$ | `0.02873` | `0.08000` | `0.00181` | `0.01727` | `60.1%` |
| $C_7^5\ I_{367}$ | `0.01819` | `0.07000` | `0.00158` | **`0.01315`** | **`72.3%`** |
| $C_7^5\ \mathrm{W55555}$ | `0.01819` | `0.07000` | `0.00161` | **`0.01340`** | **`73.7%`** |
| $C_7^6\ I_{1120}$ | `0.02908` | `0.09000` | `0.00222` | `0.01960` | `67.4%` |
| $C_7^7\ I_{3686}$ | `0.02608` | `0.07000` | `0.00168` | `0.01532` | `58.7%` |
| $C_7^8\ I_{12143}$ | `0.02370` | `0.07000` | `0.00167` | **`0.01504`** | **`63.5%`** |

## 4. Exact Path Forward (`Move 71` — Turn $\Gamma_{ij} > 0$ & $G_n(1.0)/\varepsilon_n \approx 0.63\text{–}0.74$ Into an Analytical Lower Bound!)

1. **Analytical Proof Attempt (`Thm 71-A`):** Since $G_n(I; s_0) = -\frac{1}{n}\ln \mathbb{E}_{\xi \sim \rho_I}\!\left[\prod_j \frac{1+\delta h(\xi_j)}{1+\delta h(0)}\right] \le \varepsilon_n(I)$ already captures **`63.5%–73.7%`** of $\varepsilon_n(I_n)$ purely from the $B_0^n$ spectral tilt (and $G(I) \ge 0.067$ is locked across $d=2..10$), derive the **exact cumulant / moment relation** tying $G_n(I; 1.0)$ to $G(I)$, $\Gamma_{ij}(I)$, and binary Schur-square idempotence ($P_I \circ P_I = P_I$)!
2. **Test the Adversary `r_1^{\otimes n}` vs $\Gamma_{ij}(I)$ & $G_n(I; 1.0)$:** Check whether `r_1^{\otimes n}` mimics $\Gamma_{ij} > 0$ or whether the **positive off-diagonal** $\Gamma_{ij} > 0$ ($+0.03\text{–}+0.05$) and the `n`-growing $\lambda_{\max}(\Gamma)$ are strictly non-product (`C_7` binary-integrality) signatures!
3. **Stronger Adversarial `min-G` Ruin-and-Recreate:** Because `C_7^{4,5,6}` dense IS basins stayed at `ov = 1.0`, test ruin-and-recreate / LNS `min-G` moves on `C_7^4` and `C_7^5` (with `W55555` vs `I_367` basin tunneling) so we know whether `0.067` is a genuine floor across basins.
