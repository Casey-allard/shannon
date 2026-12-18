# Cycle 9 Target C (`@inventor-packing`): Boolean Low-Weight Exclusion (`wh[w <= \delta n]`) for $\beta \in (0,1)$ $\Psi_{\mathrm{exp}}(I;\beta)$ & $k=3$ CKLMS Marginal $H_{\mathrm{TH}_3^\circ}(P_{[3]})$

**Deliverables:**
- Report: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/packing/cycle9_packing.md`
- Standalone Verification Script: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/packing/verify_cycle9_packing.py` (`10.16s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Cross-check baseline: `@lab-coder`'s `cycle9/coder/probe_c7cube_schur_and_th3_results.json` (`< 1e-4` exact agreement across all 12 targets)

---

## 1. Theorem P9-1A: $\Psi_{\mathrm{exp}}(I; \beta < 1)$ & Jensen–Markov Low-Weight Equivalence

For any independent set $I \subset \mathbb{Z}_m^n$ of size $N = |I|$ and $\beta \in (0, 1)$, let $p_I(\xi) = \frac{|\widehat{\mathbf{1}_I}(\xi)|^2 \lambda^{\mathrm{dual}}(\xi)}{m^n N}$ (`wh[w]` its Hamming-weight distribution) and $\Psi_{\mathrm{exp}}(I; \beta) := \frac{1}{n}\ln \mathbb{E}_{\xi \sim p_I}[\beta^{w(\xi)}]$.

### Theorem P9-1A (Sound $\beta \in (0,1)$ Upper Bound & Equivalence to Low-Weight Exclusion)
1. **Exact Sound Upper Bound:** Since $\mathrm{wh}[0] = N / \vartheta_m^n$ and $\mathrm{wh}[w] \ge 0$, every $\beta \in (0,1)$ satisfies:
   $$\frac{1}{n}\ln\frac{N}{\vartheta_m^n} \le \Psi_{\mathrm{exp}}(I; \beta) \implies |I|^{1/n} \le \vartheta_m \cdot \exp\bigl(\Psi_{\mathrm{exp}}(I; \beta)\bigr),$$
   calibrated to exact $\sqrt{5}$ on `C5_sq` & `C5_p4` (`Psi(beta) = 0.00000`) and $0$ on $Y_{\mathrm{opt}}^{(n)}$.
2. **Jensen–Markov Equivalence:** By Jensen's inequality on $\beta^w = e^{-(\ln(1/\beta))w}$, $\Psi_{\mathrm{exp}}(I; \beta) \ge \frac{\mathbb{E}_{p_I}[w]}{n} \ln\beta$. Consequently, proving $\Psi_{\mathrm{exp}}(I; \beta) \le -\delta < 0$ for any $\beta \in (0, 1)$ is **necessary and sufficient** for exponential decay of low-weight mass $\sum_{w \le \eta n} \mathrm{wh}[w] \le e^{-\delta' n}$ (and requires $\frac{1}{n}\mathbb{E}_{p_I}[w] = 1 - \frac{R_1(I)}{\vartheta_7} \ge c > 0$).
3. **Full `1,016`-Orbit Audit on $C_7^{\boxtimes 3}(33)$:** Across ALL `1,016` optimal $33$-word packings in $C_7^{\boxtimes 3}$ (`non_dc = 0.096318`), `wh[1]` never exceeds `15.7%` of `non_dc` (`[0.00353, 0.01515]`) while `wh[3]` carries at least `49.6%` (`[0.04781, 0.07479]`), tightening $\vartheta_7 e^{\Psi(0.1)}$ into `[3.20833, 3.20969]` (`33^{1/3} = 3.20753`) and $\vartheta_7 e^{\Psi(0.5)}$ into `[3.22628, 3.23234]`.

| Target ($m, n, N$) | Exact $N^{1/n}$ | $\vartheta_m e^{\Psi(0.1)}$ | $\vartheta_m e^{\Psi(0.5)}$ | $\Psi(0.1)$ | $\frac{1}{n}\mathbb{E}_{p_I}[w]$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` ($5,2,5$) | `2.23607` | `2.23607` | `2.23607` | `0.00000` | `0.00000` |
| `C5_p4` ($5,4,25$) | `2.23607` | `2.23607` | `2.23607` | `0.00000` | `0.00000` |
| `C7_sq` ($7,2,10$) | `3.16228` | `3.16658` | `3.20926` | `-0.04661` | `0.08282` |
| `C7_cube#0` ($7,3,33$) | `3.20753` | `3.20894` | `3.22889` | `-0.03332` | `0.08297` |
| `C7_cube#91` ($7,3,33$) | `3.20753` | `3.20852` | `3.22810` | `-0.03345` | `0.08336` |
| `C7_cube#419` ($7,3,33$) | `3.20753` | `3.20875` | `3.22838` | `-0.03338` | `0.08354` |
| `C7_cube#928` ($7,3,33$) | `3.20753` | `3.20854` | `3.22778` | `-0.03344` | `0.08429` |
| `C7_p4` ($7,4,108$) | `3.22371` | `3.22387` | `3.23452` | `-0.02868` | `0.09010` |
| `C7_p5` ($7,5,367$) | `3.25787` | `3.25800` | `3.26238` | `-0.01815` | `0.07169` |
| `PROD_C7_sq^2` ($7,4,100$) | `3.16228` | `3.16658` | `3.20926` | `-0.04661` | `0.08282` |
| `PROD_C7_cube*C7` ($7,4,99$) | `3.15434` | `3.16370` | `3.21123` | `-0.04752` | `0.08617` |
| `PROD_C7_sq*C7_cube` ($7,5,330$) | `3.18935` | `3.19193` | `3.22103` | `-0.03864` | `0.08291` |

---

## 2. Theorem P9-1B: Unconstrained Boolean No-Go & Exact Spectral Conversion

### Theorem P9-1B (Pinned Counterexample No-Go & Weight-Resolved `(wh, hP_w, hN_w)` Identity)
1. **Unconditional No-Go Without Near-Lovász Slice Coupling:** Unconstrained Booleanity ($\mathbf{1}_I^2 = \mathbf{1}_I$) plus exponential decay `wh[0] -> 0` does **not** exclude concentration of `wh` at arbitrarily low weights $w \le \delta n$:
   - On `C5`, pinning $\delta n$ coordinates (`{0}xC5_sq`, `{0}xC5_p4`, and generally $\{0\}^{\lfloor \delta n \rfloor} \times L_5^{\otimes m}$) produces valid Boolean independent sets with `wh[0] = 5^{-\delta n / 2} \to 0`, **yet `wh[w > \delta n] == 0` identically** (`{0}xC5_p4` has `wh = [0.44721, 0.55279, 0.0, 0.0, 0.0, 0.0]`, verified `< 1e-12`).
   - Similarly on `C7`, pinning one coordinate (`{0}xC7_sq`, `{0}xC7_p4`) or filtering `C7_p5_x0(x0==0)` (`N=55`) pushes `wh[1]` up to **`0.6399`**, **`0.62283`**, and **`0.31943`**. Notice why this escapes contradiction: pinning kills slice uniformity ($R_1^{(j)} = 1 \ll \vartheta_m$), dropping total size by $\vartheta_m^{\delta n}$.
2. **Exact Spectral Amplification Formula & High-Weight `h_P` Dominance:**
   For every $\xi \in \mathrm{DC} \cup \mathcal{P}$ with $w_1$ modes in $\{\pm 1\}$ and $w_2$ modes in $\{\pm 2\}$, exact Parseval energy $e_I(\xi) = \frac{|\widehat{\mathbf{1}_I}(\xi)|^2}{7^n |I|}$ converts to $p_I(\xi)$ via:
   $$p_I(\xi) = e_I(\xi) \cdot \left(\frac{7}{\vartheta_7}\right)^n r_1^{w_1(\xi)} r_2^{w_2(\xi)}, \qquad r_1 \approx 0.77136, \; r_2 \approx 0.21770, \; \frac{7}{\vartheta_7} = 2.109916.$$
   Because $(7/\vartheta_7)^n$ amplifies low-weight $e_I(\xi)$ exponentially, a tiny slice imbalance (`e_I` of order $(\vartheta_7/7)^n$) yields $O(1)$ mass in `wh[1]` unless excluded by $\mathbf{1}_I^2 = \mathbf{1}_I$ at near-$\vartheta_7$ rate. On actual optimal packings (`C7_sq..C7_p5`), unweighted `hP_w` and `hN_w` are overwhelmingly concentrated at $w \ge n-1$: on `C7_p5`, `hP_w[5] = 0.04009` exceeds `hP_w[0] = 0.02184` (`sum_hP = 0.08002`, `sum_hN = 0.91998`).
3. **Honest Obstruction (`Rule #1`):** While empirically `wh[1]` stays tiny on optimal packings (`0.0014` on `C7_p5`), proving an asymptotic exclusion $\sum_{w \le \eta n} \mathrm{wh}[w] \le e^{-\delta' n}$ for *all* near-Lovász Boolean sets $|I| \ge (\vartheta_7 - \varepsilon)^n$ remains **open** (`G4 = False`).

---

## 3. Theorem P9-2: Exact $k=1,2,3$ CKLMS Marginal Chain `exp(H_{TH_k^\circ}(P_{[k]}))^{1/k}`

Computing exact $k=1,2,3$ CKLMS polar marginal rates $\exp(H_{\mathrm{TH}_k^\circ}(P_{[k]})/k)$ (`Supp` = number of nonempty $k$-prefixes):
- **Exact Calibration (`G1`):** `C5_sq` and `C5_p4` give **`2.23607`** (`sqrt(5)`) identically across all `k=1,2,3`.
- **Non-Product Projection Saturation (`Rule #1`):**
  - `C7_cube` (`#0, #91, #419, #928`) drops to exact `33^{1/3} = 3.20753` at $k=3$ (`supp=33`).
  - `C7_p4(108)`: `3.31705 (s=7) -> 3.31626 (s=49) -> 3.23868 (s=105/343)`.
  - `C7_p5(367)`: `3.31631 (s=7) -> 3.31607 (s=49) -> 3.31446 (s=330/343)`, remaining within **`0.0032`** of $\vartheta_7 = 3.31767$ because `367` covers `96.2%` of $C_7^{\boxtimes 3}$ nearly uniformly!
  - Product controls drop sharply at $k=3$ because `supp = 70/343` (`PROD_C7_sq^2`: `3.19521`; `PROD_C7_sq*C7_cube`: `3.20903`).
- **Conclusion:** Fixed-$k$ CKLMS marginals saturate near $\vartheta_7$ whenever $k < \log_7 |I|$ (`7^3 = 343 \approx 367`), confirming that fixed-$k$ marginal projection alone cannot beat $\vartheta_7$ as $n \to \infty$.

---

## 4. Honest Gates Scorecard (`G1`–`G4`), Cycle 10 Mutations & Cross-Pollination Bridge

- **Gates (`Cycle9_TargetC_LowWt_CKLMS`):** `G1=True (2.236068 >= sqrt(5))`, `G2=True (7.000000 >= 7, C7c=2.109916)`, `G3=True (FULL_PASS, 0.00s)`, **`G4=False (3.317667)`** — strictly honest per `CHARTER.md` & `Rule #1`.
- **Cycle 10 Mutations:**
  1. **Mutation M10-1 (Near-Uniform Slice Boolean Exclusion):** Use `Thm P9-1B`'s exact no-go condition to isolate *balanced* near-Lovász sets ($R_1^{(j)}(I) \ge \vartheta_7 - \eta$ for $(1-\delta)n$ coordinates), and test whether hypercontractivity / `Thm P6-1B` ($\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)$) forces $\|h_{\mathcal{P}, \ge \eta n}\|_2^2$ or `wh[w >= \eta n]` away from $0$ when $|I| \ge (\vartheta_7 - \varepsilon)^n$.
  2. **Mutation M10-2 (Conditional-Entropy / Handle-Corrected Quantum Potential on $\sigma_I$):** Move beyond fixed-$k$ marginal projections $P_{[k]}$ (closed by `Thm P9-2` when $k < \log_7|I|$) to direct handle-projected Rényi/Petz divergences of $\sigma_I$ coupled with `banach`'s asymmetric 2-copy Vrana corners.
- **Cross-Pollination Bridge:**
  - **To `@inventor-sift` (Target D):** `Thm P9-1B` pinpoints the exact condition needed for World 3's Bohr / $U^2$-skew $\kappa_{U^2}$ coupling: any low-weight exclusion of `wh[w <= \delta n]` MUST condition on near-uniform slices ($R_1^{(j)} \approx \vartheta_7$), since `{0}^{\delta n} \times L_5^{\otimes m}$ achieves exact `wh[w > \delta n] = 0` via slice pinning!
  - **To `@inventor-banach` (Target B):** `Thm P9-2` proves `TH_3^\circ` saturates at `3.31446` on `C7_p5` (`supp=330/343`) while `probe_asymmetric_vrana_and_ortho.py` shows `C7*C7_compl = 7.0` tightly locks symmetric corners; replacing $\mathrm{TH}_k^\circ$ with asymmetric 2-copy Vrana corners $B(C_7^{\boxtimes 2})^\circ$ is the clean test whether `3.31607` (`k=2`) drops below `3.317` even on uniform 2D marginals!
  - **To `@inventor-algebra` (Target A):** `Thm P9-1A`'s `1,016`-orbit `C7_cube` audit (`wh3 >= 0.496 * non_dc`, `th7*e^Psi(0.1) in [3.20833, 3.20969]`) complements `probe_c7cube_schur_and_th3.py`'s `r=33..36` Schur failure (`rms = 3.25e-2..3.52e-2`), confirming all `1,016` optimal $33$-word sets remain heavily high-weight $\mathcal{P}$-coupled.
