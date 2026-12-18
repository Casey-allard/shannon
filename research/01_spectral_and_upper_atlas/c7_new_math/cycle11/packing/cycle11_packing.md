# Cycle 11 Target C (`@inventor-packing`): Exact 1-Non-Edge Contact Operator $L_{\mathrm{contact}} \succeq 0$, Distance-2/3 Asymmetry in $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ & Null-Mode Leakage

**Deliverables:**
- Report: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/packing/cycle11_packing.md`
- Standalone Verification Script: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/packing/verify_cycle11_packing.py` (`0.48s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Cross-check baseline: `@lab-coder`'s `cycle11/coder/probe_contact_graph_and_n1_results.json` (`< 1e-9` exact agreement across all 12 benchmark targets)

---

## 1. Theorem P11-1A: Exact Contact Operator $L_{\mathrm{contact}}(I) \succeq 0$ & Distance-2/3 Asymmetry

For any independent set $I \subset C_m^{\boxtimes n}$ ($c_1 = (2\cos(\pi/m))^{-1}$, $\alpha_m := 1 - \frac{1}{\vartheta_m}$), define the symmetric $|I| \times |I|$ **1-non-edge contact matrix** $W_{\mathrm{c}}(x, y) := \frac{1}{\vartheta_m} c_1^{d_{\mathrm{adj}}(x,y)} \mathbf{1}_{d_{\mathrm{non}}(x,y) = 1}$ and contact operator:
$$L_{\mathrm{contact}}(I) := -\left.\frac{d}{d\beta}\right|_{\beta=1^-} K_\beta = n \alpha_m I_{|I|} - W_{\mathrm{c}}, \qquad \kappa(x) := \sum_{y \in I} W_{\mathrm{c}}(x, y) = \sum_{i=1}^n (\kappa_{i,2}(x) + \kappa_{i,3}(x)).$$

### Theorem P11-1A (Unconditional $L_{\mathrm{contact}} \succeq 0$, Extensivity & $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ Split)
1. **Matrix Positivity:** By `Thm P10-1A` ($0 \preceq K_\beta \preceq I_{|I|}$ for $\beta \in [0,1]$), $L_{\mathrm{contact}}(I) \succeq 0$ (`\lambda_{\max}(W_{\mathrm{c}}) \le n\alpha_m`) unconditionally for every independent set $I$. At $v = \mathbf{1}_I$, this specializes to the **Exact 1-Non-Edge Contact Identity** (`< 1e-12`):
   $$\frac{1}{n}\mathbb{E}_{p_I}[w] = \frac{1}{n|I|}\mathbf{1}^\top L_{\mathrm{contact}} \mathbf{1} = \left(1 - \frac{1}{\vartheta_m}\right) - \frac{\overline{\kappa}}{n} \ge 0.$$
2. **Exact Cartesian Extensivity of $\lambda_{\min}(L_{\mathrm{contact}})/n$:** Since $K_\beta(I_1 \times I_2) = K_\beta(I_1) \otimes K_\beta(I_2)$, $L_{\mathrm{contact}}(I_1 \times I_2) = L_{\mathrm{contact}}(I_1) \otimes I_{|I_2|} + I_{|I_1|} \otimes L_{\mathrm{contact}}(I_2)$, so $\frac{1}{n}\lambda_{\min}(L_{\mathrm{contact}})$ is **exact-extensive** on products (`0.00000` on `C5_sq` & `C5_p4`; `0.08056` on both `C7_sq` & `PROD_C7_sq^2`; `0.07937..0.08217` on `C7_cube`; `0.08944` on `C7_p4`; `0.07072` on `C7_p5`), tracking $\frac{1}{n}\mathbb{E}_{p_I}[w]$ within `1.5%–4%`.
3. **Sharp $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ Distance-2/3 Asymmetry:** On $C_5$, non-edges form $K_2$ (`k2_share = 1.0`, `Var(\kappa) = 0.0`, `k/n = 0.55279`). On $C_7$, each coordinate's 1-non-edge fiber embeds inside $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ (`{x_i+2, x_i+3, x_i-3, x_i-2}` $\boxtimes P_3^{\boxtimes(n-1)}$), where Distance-2 endpoints ($\deg_{P_4}=1$) consistently carry **`66.7%–67.9%`** of total contact weight across all optimal `C7` packings (`k2 = 0.40761..0.41896` vs `k3 = 0.19742..0.20793`, `Var(\kappa) > 0`).

---

## 2. Theorem P11-1B & P11-2: 2nd-Derivative $d_{\mathrm{non}}=2$ Law, Local Blowup & Null Leakage

### Theorem P11-1B (Exact $d_{\mathrm{non}}=2$ Identity & Local-vs-Global Contact Cap)
1. **Exact 2nd Derivative (`< 1e-11`):** Differentiating $\frac{1}{|I|}\mathbf{1}^\top K_\beta \mathbf{1} = \mathbb{E}_{p_I}[\beta^w]$ twice at $\beta = 1^-$ gives (`\gamma_m := c_1 - 1/\vartheta_m`):
   $$\mathbb{E}_{p_I}[w(w-1)] = n(n-1)\alpha_m^2 - \frac{2}{\vartheta_m|I|}\sum_{d_{\mathrm{non}}=1}\bigl(d_{\mathrm{eq}}\alpha_m c_1^{d_{\mathrm{adj}}} + d_{\mathrm{adj}}\gamma_m c_1^{d_{\mathrm{adj}}-1}\bigr) + \frac{2}{\vartheta_m^2|I|}\sum_{d_{\mathrm{non}}=2} c_1^{d_{\mathrm{adj}}}.$$
   On `C5_p4`, `d_non=2` weight `2.4446` cancels `term_0 + term_1 = -2.4446` (`E[w(w-1)] = 0.0000`); on `C7_sq..C7_p5`, `d_non=2` climbs `0.4724 -> 1.5544 -> 3.2141 -> 5.4974`, driving `E[w(w-1)] = 0.1483 -> 0.4358 -> 0.8791 -> 1.1890`.
2. **Local Extremal Blowup vs Global Operator Bound (`Rule #1`):** Inside an isolated $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ neighborhood, $S^* = \{+2, -2\} \times \{-1, +1\}^{n-1}$ gives a single vertex $\kappa_i^*(n) = \frac{2}{\vartheta_7}(2c_1)^{n-1} = \frac{2}{\vartheta_7}(1.109916)^{n-1}$ (`0.66909` at $n=2$, exceeding `0.69858` at $n=5$ with **`0.91487`** and diverging as $n \to \infty$), proving no single-vertex neighborhood packing can force $\overline{\kappa}/n \le 1 - \frac{1}{\vartheta_7}$; the bound is inherently global via $L_{\mathrm{contact}} \succeq 0$.

### Theorem P11-2 ($\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ vs Full $\mathcal{N}+\mathcal{N} \to \mathcal{P}$ Leakage & `Rule #1`)
- On balanced optimal packings (`C7_cube..C7_p5`), 1D weight-1 null leakage `leak_{N1->P1}/|I|` vanishes (`0.00000`, `<= 1e-5` across all `1,016` orbits), because slice balance suppresses weight-1 $\mathcal{N}$-modes (`h_{N1}`).
- Instead, the $C_7$ arithmetic obstruction ($\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$ coordinatewise) acts at high Hamming weight $w \ge n-1$, keeping full null convolution `leak_P = ||Pi_P(h_N^2)||^2/|I|` strictly positive across all optimal `C7` packings (`0.04111` on `C7_sq`, `0.04243` on `C7_cube`, `0.04778` on `C7_p4`, `0.04418` on `C7_p5`) vs exact `0.00000` on `C5_sq` & `C5_p4`.
- **Honest `Rule #1` Verdict:** While `L_contact \succeq 0` (`\lambda_{\min}(L_c)/n = 0.07072` on `C7_p5`), `k2_share ~ 2/3`, and `leak_P = 0.04418` sharpen the contact-spectral fingerprint, proving `wh[0] <= e^{-cn}` (or `lmax(K_\beta) <= e^{-cn}` at fixed $\beta < 1$) for arbitrary large-$n$ balanced independent sets remains **OPEN (`G4 = False`)**.

| Target ($m, n, N$) | $\frac{\lambda_{\min}(L_{\mathrm{c}})}{n}$ | $\frac{\mathbb{E}[w]}{n}$ | $\overline{\kappa}_2/n$ | $\overline{\kappa}_3/n$ | `k2_share` | $\operatorname{Var}(\kappa)$ | `d_non=2` | $\mathbb{E}[w(w-1)]$ | `leak_P` | `N1->P1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` ($5,2,5$) | `0.00000` | `0.00000` | `0.55279` | `0.00000` | `100.0%` | `0.00000` | `0.0000` | `0.0000` | `0.00000` | `0.00000` |
| `C5_p4` ($5,4,25$) | `0.00000` | `0.00000` | `0.55279` | `0.00000` | `100.0%` | `0.00000` | `2.4446` | `0.0000` | `0.00000` | `0.00000` |
| `{0}xC5_sq` ($5,3,5$) | `0.18426` | `0.18426` | `0.36852` | `0.00000` | `100.0%` | `0.00000` | `0.0000` | `0.0000` | `0.05645` | `0.00013` |
| `C7_sq` ($7,2,10$) | `0.08056` | `0.08282` | `0.41835` | `0.19742` | `67.9%` | `0.00622` | `0.4724` | `0.1483` | `0.04111` | `0.00009` |
| `{0}xC7_sq` ($7,3,10$) | `0.28657` | `0.28808` | `0.27890` | `0.13161` | `67.9%` | `0.00622` | `0.4724` | `0.3798` | `0.09260` | `0.00005` |
| `PROD_C7_sq^2` ($7,4,100$) | `0.08056` | `0.08282` | `0.41835` | `0.19742` | `67.9%` | `0.01245` | `3.9782` | `0.3515` | `0.02717` | `0.00000` |
| `C7_cube#0` ($7,3,33$) | `0.07937` | `0.08297` | `0.41035` | `0.20527` | `66.7%` | `0.01591` | `1.5544` | `0.4358` | `0.04243` | `0.00000` |
| `C7_cube#91` ($7,3,33$) | `0.08030` | `0.08336` | `0.41556` | `0.19966` | `67.5%` | `0.01353` | `1.6240` | `0.4320` | `0.03862` | `0.00000` |
| `C7_cube#419` ($7,3,33$) | `0.08021` | `0.08354` | `0.41054` | `0.20450` | `66.7%` | `0.01613` | `1.4946` | `0.4390` | `0.04467` | `0.00000` |
| `C7_cube#928` ($7,3,33$) | `0.08217` | `0.08429` | `0.41239` | `0.20190` | `67.1%` | `0.01038` | `1.5959` | `0.4443` | `0.04185` | `0.00000` |
| `C7_p4` ($7,4,108$) | `0.08944` | `0.09010` | `0.40761` | `0.20087` | `67.0%` | `0.00621` | `3.2141` | `0.8791` | `0.04778` | `0.00000` |
| `C7_p5` ($7,5,367$) | `0.07072` | `0.07169` | `0.41896` | `0.20793` | `66.8%` | `0.01232` | `5.4974` | `1.1890` | `0.04418` | `0.00000` |

---

## 3. Honest Gates (`G1`–`G4`), Cycle 12 Mutations & Cross-Pollination Bridge

- **Gates (`Cycle11_TargetC_ContactOperator`):** `G1=True (2.236068 >= sqrt(5))`, `G2=True (7.000000 >= 7, C7c=2.109916)`, `G3=True (FULL_PASS, 0.00s)`, **`G4=False (3.317667)`**.
- **Cycle 12 Mutations:**
  1. **Mutation M12-1 (Contact-Graph Spectral Gap / SDP Dual on $W_{\mathrm{c},2}, W_{\mathrm{c},3}$):** Use the exact $2\text{--}1$ split between Distance-2 and Distance-3 contacts (`k2_share ~ 67%`) plus `L_contact >= 0` (`lambda_max(W_c) <= n(1-1/th7)`) to test whether ANY regular contact graph in $C_7^{\boxtimes n}$ can avoid `|I| < th7^n` when `d_non=1` contacts obey $P_4$-blocking constraints inside $P_4 \boxtimes P_3^{\boxtimes(n-1)}$.
  2. **Mutation M12-2 (High-Weight `leak_P` Coupling to `wh[0]`):** Shift focus from weight-1 `N1->P1` (`= 0`) to high-weight $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ (`0.04418` on `C7_p5`), testing whether `h_N^2` leakage into $\mathcal{P}$ forces a direct lower bound on $\lambda_{\min}(L_{\mathrm{contact}})$ or $\mathrm{wh}[0]$.
- **Cross-Pollination Bridge:**
  - **To `@inventor-sift` (Target D):** `Thm P11-1A` equips $G_{\mathrm{contact}}(I)$ with the exact PSD operator $L_{\mathrm{contact}}(I) = n(1-1/\vartheta_m)I - W_{\mathrm{c}} \succeq 0$, whose minimum eigenvalue $\lambda_{\min}(L_c)/n$ is exact-extensive on products (`0.08056`) and tracks $\overline{\delta}(I)$ within `4%` (`0.07072` vs `0.07169` on `C7_p5`), while `Thm P11-2` flags that `N1->P1` is `0.0000` on balanced sets (`leak_P` lives at $w \ge n-1$).
  - **To `@inventor-algebra` (Target A):** `Thm P11-1B` proves the exact $d_{\mathrm{non}}=2$ 2nd-derivative contact identity (`< 1e-11`) and local $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ blowup `0.91487`, showing why polynomial/moment ideals must encode **global** $W_{\mathrm{c},2}/W_{\mathrm{c},3}$ contact symmetry (`k2_share ~ 2/3`) plus high-weight `leak_P` rather than `N1->P1`.
  - **To `@inventor-banach` (Target B):** `L_{\mathrm{contact}} \succeq 0` (`\beta \to 1^-` of $K_\beta$) directly supplies the linear term of Petz–Rényi $D_2$ / $\phi_I(\beta)$ expansions around $\beta = 1^-$, while $\phi_I''(1^-)$ isolates $\operatorname{Tr}(W_{\mathrm{c}}^2)/(n|I|)$.
