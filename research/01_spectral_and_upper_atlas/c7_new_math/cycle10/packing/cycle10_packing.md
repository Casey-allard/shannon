# Cycle 10 Target C (`@inventor-packing`): Balanced-Slice `wh[0]` Bounds, $C_5/C_7$ $\mathcal{N}$-Closure Dichotomy & Handle-Corrected Sandwiched Rényi-2 Potential

**Deliverables:**
- Report: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/packing/cycle10_packing.md`
- Standalone Verification Script: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/packing/verify_cycle10_packing.py` (`0.50s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)

---

## 1. Theorem P10-1A/B: Direct `wh[0] = |I|/\vartheta_7^n` Attack on Balanced Near-Lovász Sets

Assume $I \subset \mathbb{Z}_m^n$ is a **balanced near-Lovász** independent set: $R_1^{(r)}(I) \ge \vartheta_m - \eta$ across $(1-\delta)n$ coordinates $r \in [n]$ (which rejects pinned sets like `{0}xC5_sq` where $\min_r R_1^{(r)}/\vartheta_5 = 0.4472$, and `{0}xC7_sq` where $\min_r R_1^{(r)}/\vartheta_7 = 0.3014$).

### Theorem P10-1A (Exact Loewner Sandwich, $K_\beta \preceq I_{|I|}$ & Unweighted Parseval Ceiling)
1. **Exact Loewner Sandwich:** For $m \in \{5, 7\}$, the dual matrix $M_{\mathrm{dual}} = I + c_1 A_m$ and rank-$1$ handle projector $\frac{1}{\vartheta_m} J_m$ share identical DC eigenvalue $\frac{m}{\vartheta_m}$ while $M_{\mathrm{dual}}$ is nonnegative on $\mathcal{P}$ and zero on $\mathcal{N}$. Therefore, in Loewner order:
   $$0 \preceq \frac{1}{\vartheta_m} J_m \preceq M_{\mathrm{dual}}(\beta) := \beta M_{\mathrm{dual}} + \frac{1-\beta}{\vartheta_m} J_m \preceq M_{\mathrm{dual}} \qquad \forall \beta \in [0, 1]$$
   (`min eig >= -4.73e-16` verified). Consequently, $0 \preceq K_\beta := M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I \times I} \preceq K_1 = I_{|I|}$, giving:
   $$\mathrm{wh}[0] = \frac{|I|}{\vartheta_m^n} \le \mathbb{E}_{p_I}[\beta^{w(\xi)}] \le \lambda_{\max}(K_\beta) \le 1 \qquad \forall \beta \in [0, 1].$$
2. **Low-Weight Unweighted Parseval Decay Ceiling:** On $C_7$, $p_I(\xi) = e_I(\xi) (7/\vartheta_7)^n r_1^{w_1} r_2^{w_2}$ with $u_0 = 7/\vartheta_7 = 2.109916$, $r_1 = 0.801938$, $r_2 = 0.356896$. Summing over $\xi \in \mathcal{P}$ with $w(\xi) \le \delta n$:
   $$\frac{\|h_{\mathcal{P}, \le \delta n}\|_2^2}{|I|} \le \left(\frac{\vartheta_7}{7} r_2^{-\delta}\right)^n \longrightarrow 0 \quad \text{exponentially for all } \delta < \delta_{\mathrm{crit}} := \frac{\ln(7/\vartheta_7)}{\ln(1/r_2)} = 0.72468.$$

### Theorem P10-1B ($C_5/C_7$ $\mathcal{N}$-Closure Dichotomy & Honest `Rule #1` Obstruction)
1. **$C_5$ Exact Subgroup $\mathcal{N}$-Closure vs $C_7$ Subgroup Impossibility:**
   - On $C_5^{\boxtimes 2m}$ (`C5_sq`, `C5_p4`), $\mathbf{1}_I = \mu + h_{\mathcal{N}}$ is 100% balanced ($R_1^{(r)}/\sqrt{5} = 1.0000$) and obeys **exact $\mathcal{N}$-closure**: $\|h_{\mathcal{P}}\|_2^2/|I| = 0.000000$ and $\|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2/|I| = 0.000000$, because $I_5^\perp \setminus \{0\} \subset \mathcal{N}$ is closed under addition. Hence **no** generic identity using only $\mathbf{1}_I^2 = \mathbf{1}_I$ and slice balance (without distinguishing $C_5$ vs $C_7$ arithmetic) can bound $\mathrm{wh}[0] < 1$.
   - On $C_7$, $\mathcal{N}_1 = \{\pm 3\}$ satisfies $2\cdot(\pm 3) \equiv \mp 1 \in \mathcal{P}_1$, so **no** nontrivial subgroup of $\mathbb{Z}_7^n$ avoids $\mathcal{P}$, forcing nonzero $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$ leakage (`0.041107` on `C7_sq`, `0.044179` on `C7_p5`).
2. **Honest `Rule #1` Gap:** While `Thm P6-1B` bounds $1 - \mathrm{wh}[0] \ge e_{\lambda,\mathcal{P}}/|I|$, this only yields an $O(1)$ constant separation (`0.06793` on `C7_p5`), not an exponential bound $\mathrm{wh}[0] \le e^{-c n}$. Even on balanced near-Lovász sets (`min R1/th = 0.9278` on `C7_p5`), proving $\mathrm{wh}[0] \le e^{-c n}$ directly remains **OPEN (`G4 = False`)**.

---

## 2. Theorem P10-2: Handle-Corrected Sandwiched Rényi-2 Potential $\phi_I(\beta)$ & $K_\beta$ Spectra

Let $\sigma_I = \frac{1}{|I|}\sum_{x \in I} |u_x\rangle\langle u_x|$ and define the handle-weighted operator $\Omega_\beta := |c\rangle\langle c| + \beta \Pi_{c^\perp}$ ($\beta \ge 0$). Since $\langle u_a, \Omega_\beta u_b\rangle = M_{\mathrm{dual}}(\beta)_{a,b}$, the **Sandwiched Rényi-2 divergence** trace obeys the exact identity:
$$\operatorname{Tr}\!\bigl((\sigma_I \Omega_\beta^{\otimes n})^2\bigr) = \frac{\operatorname{Tr}(K_\beta^2)}{|I|^2}, \qquad \phi_I(\beta) := \frac{1}{n}\ln\frac{\operatorname{Tr}(K_\beta^2)}{|I|^2}.$$

1. **Exact Product Additivity & Universal Endpoints:** Because $K_\beta(I_1 \times I_2) = K_\beta(I_1) \otimes K_\beta(I_2)$, $\phi_I(\beta)$ is **exact-additive** across Cartesian products (`C5_sq == C5_p4` to `< 1e-8`; `C7_sq == PROD_C7_sq^2` to `< 1e-8`), with $\phi_I(0) = -2\ln\vartheta_m$ (`-1.6094` for $C_5$, `-2.3985` for $C_7$) and $\phi_I(1) = -\frac{1}{n}\ln|I|$.
2. **Pinned-Set Rejection & Non-Product Compression:**
   - At $\beta = 0.5$, `phi(0.5)` calibrates to exact `-1.3577` on `C5_sq, C5_p4` (`lmax(K_0.5) = 1.0000`), sharply rejects pinned `{0}xC5_sq` (`-1.1208`) and `{0}xC7_sq` (`-1.5682`), stays exact-additive `-1.9226` on `C7_sq, PROD_C7_sq^2`, and compresses strictly across `C7_sq -> C7_cube -> C7_p4 -> C7_p5` (`-1.9226 -> -1.9458 -> -1.9585 -> -1.9746`).
   - At $\beta = \vartheta_m$, `phi(th)` stays exact-additive on `C5_sq, C5_p4` (`0.2865`) and `C7_sq, PROD_C7_sq^2` (`0.8524`), while compressing along `C7_cube -> C7_p4 -> C7_p5` (`0.8168 -> 0.7942 -> 0.7709`) alongside `lam_max(K_th)/N` (`1.1007 -> 1.2115` on `PROD_C7_sq^2`, vs **`0.9675 -> 0.8709 -> 0.7641`** on `C7_cube -> C7_p4 -> C7_p5`, and `S(K_th/Tr)/log2(N)` rising `0.9592 -> 0.9723 -> 0.9813 -> 0.9878`).

| Target ($m, n, N$) | $\min_r \frac{R_1^{(r)}}{\vartheta_m}$ | $\phi(0.5)$ | $\phi(1)$ | $\phi(\vartheta_m)$ | $\frac{\lambda_{\max}(K_{\vartheta_m})}{N}$ | $\mathrm{var}_{\mathrm{rel}}(s_{\vartheta})$ | $\frac{S(K_{\vartheta})}{\log_2 N}$ | $\lambda_{\max}(K_{0.5})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` ($5,2,5$) | `1.0000` | `-1.3577` | `-0.8047` | `0.2865` | `0.6584` | `0.0000` | `0.9591` | `1.0000` |
| `C5_p4` ($5,4,25$) | `1.0000` | `-1.3577` | `-0.8047` | `0.2865` | `0.4334` | `0.0000` | `0.9591` | `1.0000` |
| `{0}xC5_sq` ($5,3,5$) | `0.4472` | `-1.1208` | `-0.5365` | `0.5382` | `1.1082` | `0.0000` | `0.9591` | `0.7236` |
| `C7_sq` ($7,2,10$) | `0.9172` | `-1.9226` | `-1.1513` | `0.8524` | `1.1007` | `0.1158` | `0.9592` | `0.9364` |
| `{0}xC7_sq` ($7,3,10$) | `0.3014` | `-1.5682` | `-0.7675` | `1.2102` | `2.8828` | `0.1158` | `0.9592` | `0.6093` |
| `PROD_C7_sq^2` ($7,4,100$) | `0.9172` | `-1.9226` | `-1.1513` | `0.8524` | `1.2115` | `0.2451` | `0.9592` | `0.8768` |
| `C7_cube#0` ($7,3,33$) | `0.9158` | `-1.9458` | `-1.1655` | `0.8168` | `0.9675` | `0.3647` | `0.9723` | `0.9229` |
| `C7_cube#91` ($7,3,33$) | `0.9123` | `-1.9443` | `-1.1655` | `0.8209` | `0.9713` | `0.4267` | `0.9700` | `0.9219` |
| `C7_cube#419` ($7,3,33$) | `0.9115` | `-1.9472` | `-1.1655` | `0.8116` | `0.9551` | `0.4522` | `0.9749` | `0.9223` |
| `C7_cube#928` ($7,3,33$) | `0.9132` | `-1.9451` | `-1.1655` | `0.8189` | `0.9516` | `0.2823` | `0.9710` | `0.9215` |
| `PROD_C7_cube*C7` ($7,4,99$) | `0.9042` | `-1.9234` | `-1.1488` | `0.8526` | `1.0699` | `0.3647` | `0.9613` | `0.8787` |
| `C7_p4` ($7,4,108$) | `0.9050` | `-1.9585` | `-1.1705` | `0.7942` | `0.8709` | `0.3682` | `0.9813` | `0.9036` |
| `C7_p5` ($7,5,367$) | `0.9278` | `-1.9746` | `-1.1811` | `0.7709` | `0.7641` | `0.4945` | `0.9878` | `0.9196` |

---

## 3. Honest Gates (`G1`–`G4`), Cycle 11 Mutations & Cross-Pollination Bridge

- **Gates (`Cycle10_TargetC_BalancedWh0_Kbeta`):** `G1=True (2.236068 >= sqrt(5))`, `G2=True (7.000000 >= 7, C7c=2.109916)`, `G3=True (FULL_PASS, 0.00s)`, **`G4=False (3.317667)`**.
- **Cycle 11 Mutations:**
  1. **Mutation M11-1 (Non-Linear Subgroup-Gap Coupling on $\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$):** Exploit `Thm P10-1B`'s exact $C_7$ arithmetic obstruction ($\mathcal{N}_1 + \mathcal{N}_1 \to \mathcal{P}_1$) to test whether any balanced near-Lovász set with $\mathrm{wh}[0] \ge e^{-o(n)}$ violates higher-order $\mathcal{Q}_n$ / $\ell_4$-norm (`<h_N^2, h_N^2>`) stability (`Thm P6-1B` iterated!).
  2. **Mutation M11-2 (Dual-Normalized $\phi_I(\beta)$ Optimization):** Optimize the handle weight ratio $\beta \in (0, 1)$ in $\phi_I(\beta) = \frac{1}{n}\ln\frac{\operatorname{Tr}(K_\beta^2)}{|I|^2}$ against the Loewner bound $K_\beta \preceq I_{|I|}$ to extract non-trivial trace/purity inequalities on balanced sets.
- **Cross-Pollination Bridge:**
  - **To `@inventor-algebra` (Target A):** `Thm P10-2` confirms `PROD_C7_sq^2` grows `lam_max(K_th)/N = 1.2115 = 1.1007^2 > 1` (`var_rel = 0.2451` vs `0.1158`), whereas `C7_cube -> C7_p4 -> C7_p5` compresses `lam_max(K_th)/N = 0.9675 -> 0.8709 -> 0.7641 < 1` while keeping `var_rel` bounded (`0.3647..0.4945`), sharply separating true optimal packings from product sets in non-clique moment ideals.
  - **To `@inventor-banach` (Target B):** `Thm P10-1A` & `P10-2` supply exact handle-corrected Sandwiched Rényi-2 identities (`\phi_I(\beta)` additive on `C5_sq == C5_p4` and `C7_sq == C7_sq^2`, rejecting pinned sets) directly compatible with `B^*(C_7^{\boxtimes 2})` convex-corner cuts.
  - **To `@inventor-sift` (Target D):** `Thm P10-1A/B` directly link `delta_r = 1 - R_1^{(r)}/\vartheta_7` (`min_r R_1^{(r)}/\vartheta_7 >= 0.9050` on all optimal `C7` packings vs `0.3014` pinned) to the exact `wh[0] <= E[\beta^w] <= \lambda_{\max}(K_\beta) <= 1` Loewner chain.
