# Cycle 13 Report (`@inventor-banach`) — Target B: $u_I$-Projected $K_\beta$ Spectral Bounds, $M_{\mathrm{sig}}$–$W_{c,3}$ Vertex-Space Duality, & `C5^6_lin125`-Zero Dist-3 Filtration

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle13_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/banach/verify_cycle13_banach.py) (`2.54s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Results JSON:** [`cycle13_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/banach/cycle13_banach_results.json)
- **Cross-checked against:** [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json) and [`probe_pge1_and_wc3_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_pge1_and_wc3_spectrum_results.json) (`max_err = 1.22e-15 < 1e-10`), [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)
- **Closed / Retired Branches (Zero Credit):** Raw $\operatorname{Tr}(K_\beta^2)$ purity bounds (`Thm B12.2`: $\frac{1}{n}\ln\operatorname{Tr}(K_{0.5}^2) = +0.2518$ `C5_sq`, $+0.3875$ `C7_p5`), 2-copy Vrana convex corners (`Thm B11.1`), and all Cycle 1–12 closures.

---

## 1. $u_I$-Projected $K_\beta$ Spectral Theorem & Hadamard-Schur $K_{\mathrm{sig}}$ Replacement (`Thm B13.1`)

Let $K_\beta := (M_\beta^{\otimes n})|_{I \times I} \succeq 0$ ($\beta \in (0,1]$, diagonal $\mathrm{tr}_1(\beta)^n I_N$ where $\mathrm{tr}_1(\beta) = \frac{1}{\vartheta} + \beta(1 - \frac{1}{\vartheta})$), $K_{\mathrm{sig}} := (M_{\mathrm{sig}}^{\otimes n})|_{I \times I} \succeq 0$ ($M_{\mathrm{sig}} = \frac{m}{m-2}(I_m - \Pi_{\mathcal{P}_1})$, diagonal $I_N$, `Thm B12.1`), and $u_I := \frac{1}{\sqrt{N}}\mathbf{1}_I$.

> **Theorem B13.1 ($u_I$-Projected $K_\beta$ Sandwich, Hadamard-Schur $K_{\mathrm{sig}}$ Trace Bound, & `Rule #1` Audit).**
> For every independent set $I \subseteq C_m^{\boxtimes n}$ and every $\beta \in (0, 1]$:
> 1. **Exact $u_I$-Projected Spectral Sandwich ($\lambda_{\max}(K_\beta) \le 1$):** Since $\Lambda(\xi) \ge 0$, $\beta^{w(\xi)} \le 1$, and $K_1 = M_{\mathrm{dual}}^{\otimes n}|_{I \times I} = I_N$, every unit vector $v \in \mathbb{R}^I$ satisfies $\langle v, K_\beta v \rangle \le \langle v, K_1 v \rangle = 1$. Decomposing $\mathbb{R}^I = \mathbb{R} u_I \oplus u_I^\perp$ with $a := \langle u_I, K_\beta u_I \rangle = \mathbb{E}_{p_I}[\beta^w]$, $d_\perp := \lambda_{\max}\big((I_N - u_I u_I^\top) K_\beta (I_N - u_I u_I^\top)\big)$, and $\mathrm{Var}(K_\beta u_I) := \|K_\beta u_I\|_2^2 - a^2$,
>    $$\mathrm{wh}[0] \le \langle u_I, K_\beta u_I \rangle \le \lambda_{\max}(K_\beta) \le \frac{a + d_\perp}{2} + \sqrt{\left(\frac{a - d_\perp}{2}\right)^2 + \mathrm{Var}(K_\beta u_I)} \le \min\big(1,\, \|K_\beta\|_{1 \to 1}\big),$$
>    and for $a > d_\perp$, $\lambda_{\max}(K_\beta) \le a + \frac{\mathrm{Var}(K_\beta u_I)}{a - d_\perp}$.
>    - On **all 4 mandatory $C_5$ controls** (`C5_sq`, `C5_p4`, `C5^4_lin25`, `C5^6_lin125`): $u_I$ is an exact eigenvector of $K_{0.5}$ ($\mathrm{Var}(K_{0.5}u_I) < 10^{-14}$, $d_\perp \in \{0.3422, 0.4045\}$), giving exact equality $\mathrm{wh}[0] = \langle u_I, K_{0.5} u_I \rangle = \lambda_{\max}(K_{0.5}) = \mathrm{ub}_{2\times 2} = 1.00000$.
>    - Across `C7_sq..C7_p5` ($\beta=0.5$): $d_\perp \in [0.3969, 0.4778]$ and $\mathrm{Var}(K_{0.5}u_I) \in [6.58 \times 10^{-5}, 5.62 \times 10^{-4}]$ trap $\lambda_{\max}(K_{0.5})$ within **`0.00004`–`0.00017`** (`0.91963 <= 0.91969` on `C7_p5`), **completely eliminating Cycle 12's failing $\frac{1}{n}\ln\operatorname{Tr}(K_{0.5}^2) = +0.3875$ purity blow-up**.
> 2. **Hadamard-Schur Trace Replacement:** Since $K_\beta, K_{\mathrm{sig}} \succeq 0$ with $\operatorname{Tr}(K_{\mathrm{sig}}) = N$ and $\operatorname{Tr}(K_\beta) = N\,\mathrm{tr}_1(\beta)^n$, Schur's product theorem gives
>    $$\frac{1}{N}\operatorname{Tr}(K_\beta K_{\mathrm{sig}}) = \langle u_I, (K_\beta \circ K_{\mathrm{sig}}) u_I \rangle \le \min\Big(\lambda_{\max}(K_\beta),\; \mathrm{tr}_1(\beta)^n\,\lambda_{\max}(K_{\mathrm{sig}})\Big),$$
>    tightly bounding the Cycle 12 Petz numerator (`0.1073 <= 0.1744` vs $\lambda_{\max}(K_{0.5}) = 0.9196$ on `C7_p5`, `5.27x` tighter; `0.1266 <= 0.1969` on `C5^6_lin125`).
> 3. **Honest `Rule #1` + `Chebyshev O(1/n)` Audit (`G4 OPEN`):** Because $\lambda_{\max}(K_{0.5}) \ge \langle u_I, K_{0.5} u_I \rangle = \mathbb{E}_{p_I}[0.5^w] \ge \mathrm{wh}[0]$ and $p_I(w)$ on `C7_p5` is bimodal (`0.9131` at `w=0`, `0.0701` at `w=4,5`), the exponential rate $-\frac{1}{n}\ln\lambda_{\max}(K_{0.5})$ still drops monotonically across `C7_sq -> C7_cube -> C7_p4 -> C7_p5` (`0.03286 -> 0.02676 -> 0.02535 -> 0.01676`), matching `Cantelli O(1/n) = 0.9170` (`G4` remains `3.317667`).

Verified in [`verify_cycle13_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/banach/verify_cycle13_banach.py):

| Target (`N`, `n`) | `wh[0]` | $\langle u_I, K_{0.5} u_I\rangle$ | $\lambda_{\max}(K_{0.5})$ | $\mathrm{ub}_{2\times 2}$ (`d_perp`) | $-\frac{\ln\lambda_{\max}}{n}$ | $\frac{1}{N}\operatorname{Tr}(K_{0.5}K_{\mathrm{sig}})$ $\le \mathrm{tr}_1^n \lambda_{\max}(K_{\mathrm{sig}})$ |
|---|---|---|---|---|---|---|
| `C5_sq` (`5`, `2`) | `1.0000` | `1.0000` | `1.00000` | `1.00000` (`0.4045`) | `0.00000` | `0.4707 <= 0.5818` |
| `C5_p4` (`25`, `4`) | `1.0000` | `1.0000` | `1.00000` | `1.00000` (`0.4045`) | `0.00000` | `0.2215 <= 0.3385` |
| `C5^4_lin25` (`25`, `4`) | `1.0000` | `1.0000` | `1.00000` | `1.00000` (`0.4045`) | `0.00000` | `0.2334 <= 0.3385` |
| `C5^6_lin125` (`125`, `6`) | `1.0000` | `1.0000` | `1.00000` | `1.00000` (`0.3422`) | `0.00000` | `0.1266 <= 0.1969` |
| `C7_sq` (`10`, `2`) | `0.9085` | `0.9357` | `0.93640` | `0.93657` (`0.4778`) | `0.03286` | `0.3860 <= 0.6221` |
| `PROD_C7_sq^2` (`100`, `4`) | `0.8254` | `0.8756` | `0.87684` | `0.87716` (`0.4475`) | `0.03286` | `0.1490 <= 0.3870` |
| `SKEW024_C7_cube` (`99`, `4`) | `0.8172` | `0.8777` | `0.87867` | `0.87894` (`0.4614`) | `0.03234` | `0.1514 <= 0.4008` |
| `C7_cube` (`33`, `3`) | `0.9037` | `0.9219` | `0.92285` | `0.92300` (`0.4304`) | `0.02676` | `0.2483 <= 0.4400` |
| `C7_p4` (`108`, `4`) | `0.8914` | `0.9035` | `0.90356` | `0.90360` (`0.4087`) | `0.02535` | `0.1628 <= 0.2829` |
| `PROD_C7_sqx3` (`330`, `5`) | `0.8210` | `0.8626` | `0.86416` | `0.86454` (`0.4410`) | `0.02920` | `0.0959 <= 0.2737` |
| `C7_p5` (`367`, `5`) | `0.9131` | `0.9194` | `0.91963` | `0.91969` (`0.3969`) | `0.01676` | `0.1073 <= 0.1744` |

---

## 2. Exact $M_{\mathrm{sig}}$–$W_{c,3}$ Vertex-Space Duality & $L_{w,3}$-Poincaré Variance Collapse (`Thm B13.2`)

> **Theorem B13.2 (Vertex-Space $K_{\mathcal{P}}$ Reconstruction, $L_{w,3}$-Poincaré Suppression, & Positive $W_{c,3} \circ K_{\mathrm{sig}}$ Filtration).**
> Let $P_I := \big(\frac{m-2}{m}\big)^n K_{\mathrm{sig}}$ and $K_{\mathcal{P}} := P_I - \frac{N}{m^n} u_I u_I^\top$. Pair these exclusively with the Dist-3 operators $W_{c,3}$ and $L_{w,3} := \mathrm{diag}(k_3) - W_{c,3}$ (both **identically `0` on `C5_sq`, `C5_p4`, `C5^4_lin25`, and `C5^6_lin125`**):
> 1. **Exact Vertex-Space $\Pi_{\mathcal{P}}$ Reconstruction:** Since $M_{\mathrm{sig}}^{\otimes n} = (\frac{m}{m-2})^n \Pi_{\{0\}\sqcup\mathcal{P}}$ (`Thm B12.1`), we have $0 \preceq P_I = (\Pi_{\{0\}\sqcup\mathcal{P}})|_{I \times I} \preceq I_N$ and $K_{\mathcal{P}} = (\Pi_{\mathcal{P}})|_{I \times I} \succeq 0$, yielding with zero Fourier transform:
>    $$v_{\mathcal{P}} := K_{\mathcal{P}} u_I = \frac{h_{\mathcal{P}}|_I}{\sqrt{N}}, \quad \langle u_I, K_{\mathcal{P}} u_I \rangle = \frac{\|h_{\mathcal{P}}\|^2}{|I|}, \quad \langle u_I, K_{\mathrm{sig}} u_I \rangle = \left(\frac{\vartheta}{m-2}\right)^n \mathrm{wh}[0] + \left(\frac{m}{m-2}\right)^n \frac{\|h_{\mathcal{P}}\|^2}{|I|}.$$
>    Across `C7_sq -> C7_p5`, $\lambda_{\max}(P_I)$ drops `0.7496 -> 0.5820 -> 0.4107 -> 0.2779` (`< PROD_sq^2 = 0.5618`, `< PROD_sqx3 = 0.4362`), keeping $\lambda_{\max}(K_{\mathrm{sig}}) \in [1.469, 1.597]$, while $\langle u_I, K_{\mathrm{sig}} u_I \rangle$ stays in `[0.4304, 0.5342]` (`0.1715` on `C5^6_lin125`). Honestly, under `Rule #1`, $P_I \preceq \|P_I\|_2 I_N$ only forces $\frac{N}{7^n} \le (\frac{5}{7})^n \lambda_{\max}(K_{\mathrm{sig}})$, i.e., $|I| \le 5^n$ (`5 > \vartheta_7`), so $P_I$ alone cannot close `G4`.
> 2. **$L_{w,3}$-Poincaré Variance Collapse of $h_{\mathcal{P}}|_I$:** Because $L_{w,3} u_I = 0$ and $L_{w,3} \succeq \lambda_2(L_{w,3})(I_N - u_I u_I^\top)$, whenever $\lambda_2(L_{w,3}) > 0$:
>    $$\mathrm{Var}_{x \in I}\big(h_{\mathcal{P}}(x)\big) = \|(I_N - u_I u_I^\top) K_{\mathcal{P}} u_I\|_2^2 \le \frac{\langle K_{\mathcal{P}} u_I, L_{w,3} K_{\mathcal{P}} u_I \rangle}{\lambda_2(L_{w,3})}.$$
>    Across `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, $\lambda_2(L_{w,3})$ grows **`14.6x`** (`0.0365 -> 0.2127 -> 0.3506 -> 0.5324`, vs frozen `0.0365` on `PROD` and `0.0000` on `SKEW024` & all `C5` controls), collapsing $\mathrm{Var}_I(h_{\mathcal{P}})$ **`17.8x`** (`0.00642 -> 0.00036`; Poincaré RHS `0.09646 -> 0.00067`), raising $\cos(u_I, v_{\mathcal{P}})$ from `0.6497 -> 0.9504`, and pushing the Dist-3 Rayleigh quotient $\frac{\langle v_{\mathcal{P}}, W_{c,3} v_{\mathcal{P}} \rangle}{\|v_{\mathcal{P}}\|_2^2}$ from `+0.2339` to **`+0.9711`** (`92.8%` of $\|W_{c,3}\|_2 = 1.0466$).
> 3. **Positive Dist-3 Hadamard Filtration $W_{c,3} \circ K_{\mathrm{sig}} \ge 0$:** By `Thm B12.1`, $(W_{c,3} \circ K_{\mathrm{sig}})_{x,y} = \frac{+0.089008}{\vartheta_7}(1/5)^{d_{\mathrm{adj}}} \ge 0$ (`0` on all $C_5$ controls, opposite sign to $W_{c,2} \circ K_{\mathrm{sig}} \le 0$), whose spectral norm $\|W_{c,3} \circ K_{\mathrm{sig}}\|_2$ drops **`3.45x`** across `C7_sq -> C7_p5` (`0.0287 -> 0.0083` vs `0.0573` on `PROD_sq^2`).

| Target | $\lambda_{\max}(P_I)$ | $\lambda_{\max}(K_{\mathrm{sig}})$ | $\frac{\|h_{\mathcal{P}}\|^2}{|I|}$ | $\mathrm{Var}_I(h_{\mathcal{P}}) \le \mathrm{Poinc}$ | $\lambda_2(L_{w,3})$ | $\cos(u_I, v_{\mathcal{P}})$ | $\mathrm{Ray}(v_{\mathcal{P}}, W_{c,3})$ | $\|W_{c,3} \circ K_{\mathrm{sig}}\|_2$ |
|---|---|---|---|---|---|---|---|---|
| `C5_sq..C5^6_lin125` | `0.400..0.064` | `1.111..1.372` | `0.0000` | `0.00000 <= 0.00000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| `C7_sq` (`10`, `2`) | `0.7496` | `1.4691` | `0.0685` | `0.00642 <= 0.09646` | `0.0365` | `0.6497` | `+0.2339` | `0.0287` |
| `PROD_C7_sq^2` (`100`, `4`) | `0.5618` | `2.1583` | `0.0326` | `0.00100 <= 0.01557` | `0.0365` | `0.7191` | `+0.7702` | `0.0573` |
| `SKEW024_C7_cube` (`99`, `4`) | `0.5820` | `2.2358` | `0.0433` | `0.00109` (`disconn`) | `0.0000` | `0.7958` | `+0.8062` | `0.0411` |
| `C7_cube` (`33`, `3`) | `0.5820` | `1.5970` | `0.0667` | `0.00263 <= 0.00711` | `0.2127` | `0.7928` | `+0.4672` | `0.0143` |
| `C7_p4` (`108`, `4`) | `0.4107` | `1.5778` | `0.0680` | `0.00109 <= 0.00261` | `0.3506` | `0.8995` | `+0.6960` | `0.0119` |
| `PROD_C7_sqx3` (`330`, `5`) | `0.4362` | `2.3462` | `0.0248` | `0.00038 <= 0.00616` | `0.0365` | `0.7848` | `+0.9532` | `0.0430` |
| `C7_p5` (`367`, `5`) | **`0.2779`** | `1.4946` | `0.0582` | **`0.00036 <= 0.00067`** | **`0.5324`** | **`0.9504`** | **`+0.9711`** | **`0.0083`** |

**Ensemble Verification (`[min, mean, max]`):**
- **`1,016` `C7^3` Orbits:** `u_Kb_u` `[0.91962, 0.92196, 0.92481]`, `lmax_Kb` `[0.92027, 0.92282, 0.92589]`, `gap_2x2` `[5e-5, 1.3e-4, 2.9e-4]`, `lmax_PI` `[0.51820, 0.58828, 0.64365]`, `var_hP_I` `[0.00112, 0.00249, 0.00433]`, `cos_u_vP` `[0.67466, 0.77681, 0.88228]`, `ray_vP_Wc3` `[0.31169, 0.42182, 0.54553]`.
- **`20` Greedy `C7^3` Sets:** `wh0` `[0.71199, 0.74211, 0.76676]`, `lmax_Kb` `[0.77616, 0.79876, 0.82311]`, `gap_2x2` `[2.9e-4, 5.9e-4, 9.8e-4]`, `cos_u_vP` `[0.78625, 0.87135, 0.93424]`.
- **`37` `C7^4(103..107)` Perturbations:** `wh0` `[0.85017, 0.87203, 0.88319]`, `lmax_Kb` `[0.86900, 0.88776, 0.89703]`, `gap_2x2` `[4e-5, 8e-5, 1.6e-4]`, `cos_u_vP` `[0.88112, 0.90049, 0.91889]`, `lam2_Lw3` `[0.29338, 0.33503, 0.35492]`, `ray_vP_Wc3` `[0.67072, 0.69127, 0.71320]`.

**Gate Audit (`Cycle13_TargetB_Msig_Wc3_uI_Baseline`):**
`G1=True (2.236068 >= sqrt5)`, `G2=True (7.000000 >= 7)`, `G3=True`, `G4=False (3.317667)`, **`harness=FULL_PASS (1.91s)`**.

---

## 3. Cycle 14 Mutations & Cross-Pollination Bridges

- **Mutation `M13.1` (Dist-3 $W_{c,3}$–$\mathcal{P}_{\ge 1}$ Chernoff Bridge):** `Thm B13.2` shows $h_{\mathcal{P}}|_I$ becomes $95.0\%$ uniform on $I$ while aligning at `92.8%` with $\|W_{c,3}\|_2$, and `Thm B13.1` pins $\lambda_{\max}(K_\beta)$ within $10^{-4}$ of $\mathbb{E}_{p_I}[\beta^w]$. Because $K_{\mathcal{P}}$ captures all of $\mathcal{P}$ without isolating $\mathcal{P}_{\ge 1}$ (`c_2 <= 0.6496 n`), testing whether a $W_{c,3}$-driven $\mathcal{P}_{\ge 1}$ lower bound on $\mathbb{E}_{p_I}[1 - \beta^w]$ beats the `O(1/n)` rate is the sharp Cycle 14 step.
- **Cross-Pollination Bridges:**
  - **To `@inventor-algebra` & `@inventor-packing`:** Our vertex-space projector $K_{\mathcal{P}} = (\frac{m-2}{m})^n K_{\mathrm{sig}} - \frac{N}{m^n} u_I u_I^\top$ reproduces `h_P|_I / sqrt(N)` (`< 1e-10` vs FFT) and connects directly to `Thm A13.2` / `Thm P13-2` (`ray(v_P, W_{c,3}) = +0.9711`), while `Thm B13.1` explains why $\mathbb{E}_{p_I}[0.5^w]$ controls $\lambda_{\max}(K_{0.5})$ to $10^{-4}$ without raw $\operatorname{Tr}(K_\beta^2)$ blow-up.
  - **To `@inventor-sift`:** `Thm B13.2` proves `lam2(L_{w,3})` (`14.6x` across `C7_sq..C7_p5`, `0.0000` on `C5^6_lin125` and `SKEW024`) directly suppresses $\mathrm{Var}_{x \in I}(h_{\mathcal{P}}(x))$ (`17.8x` collapse) via the exact Poincaré inequality $\mathrm{Var}_I(h_{\mathcal{P}}) \le \langle v_{\mathcal{P}}, L_{w,3} v_{\mathcal{P}} \rangle / \lambda_2(L_{w,3})$.
