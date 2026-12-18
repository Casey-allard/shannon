# Cycle 13 Target C Report (`@inventor-packing`): Dist-3 $W_{\mathrm{c},3}$ Sector, $\mathcal{P}_{\ge 1}$ Split, Chernoff MGF & `Chebyshev O(1/n)` Trap

**Deliverables:** [`verify_cycle13_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/packing/verify_cycle13_packing.py) (`0.92s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`; cross-checked at `max_err = 9.99e-16` across all `11` benchmarks against [`probe_pge1_and_wc3_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_pge1_and_wc3_spectrum_results.json) and [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json)), bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `gate_harness.py`.

---

## 1. Mandatory `C5^4_lin25` & `C5^6_lin125` Controls (`Thm S12.3` Filter)

Because $C_5$ has diameter $2$ (`A_3 \equiv 0`), every `C5` packing has exact zero Dist-3 sector (`W_{c,3} \equiv 0`, `deg3/n = 0`, `k3/n = 0`, `n_comp_c3 = N`, `lam2_Lc3 = 0`) and exact subgroup spectral flatness (`hP_{>=1}, hP_{<1}, leak_{P>=1}, E[w]/n < 1e-28`, `wh[0] = E_{p_I}[0.25^w] = 1.0000`) on **`C5_sq(5)`**, **`C5_p4(25)`**, **`C5^4_lin25(25)`**, and **`C5^6_lin125(125)`** — cleanly separating the $C_7$ Dist-3 mechanism from every `C_5` expander control.

---

## 2. Theorem P13-1: Dist-3 $W_{\mathrm{c},3}$ 4-Band Fourier Law & $G_{c,3}$ Expander Lock

1. **Exact Operator & 4-Band Fourier Identity (`atol < 1e-12 / 1e-11`):**
   With $W_{\mathrm{c},3} = \frac{1}{\vartheta_7}\sum_{i=1}^n (A_3^{(i)} \otimes M_{\mathrm{dual}}^{\otimes([n]\setminus\{i\})})|_{I\times I}$ and $\mathcal{P} = \mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ split at $\Lambda(\xi) = 1$ ($\delta_{12}^* = 0.649620$),
   $$\frac{k_3}{n} = \frac{2}{7} p_I(0) + \sum_{\xi \in \mathcal{P}_{\ge 1}} p_I(\xi)\bar{w}_3(\xi) + \sum_{\xi \in \mathcal{P}_{< 1}} p_I(\xi)\bar{w}_3(\xi) + \underbrace{\frac{\lambda_{A_3}(\pm 3)}{\vartheta_7}}_{-\,0.1341430} S_{\mathcal{N}(c_1)}(I),$$
   where $\bar{w}_3$ weights classes $(0, \pm 1, \pm 2)$ by $(+2/7,\, -0.320997,\, +0.499137)$. Uniquely in $W_{\mathrm{c},3}$, the $k=\pm 2$ weight $+0.499137 > 2/7$ is positive while $c_{\mathrm{null}}=1$ is **negative** (`-0.1341430`), driving negative per-vertex $(k_2, k_3)$ correlation (`-0.878` `C7_sq`, `[-0.8269, -0.5855, -0.2343]` across `1,016` `C7_cube` orbits, `-0.374` `C7_p5`).
2. **Connected $G_{c,3}$ Expander Growth vs Product Freezing:**
   Across `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, $G_{c,3}$ remains a **single connected expander** (`n_comp_c3 = 1` on `C7_sq..C7_p5` and `1,013/1,016` `C7^3` orbits), with `deg3/n` climbing `1.100 -> 1.758 -> 2.435 -> 3.786` (`3.44x`), `lam2_Lc3` exploding `0.207 -> 2.077 -> 4.398 -> 10.094` (`48.8x`), and `lam2_Lw3` rising `0.0365 -> 0.2127 -> 0.3506 -> 0.5324` (`14.6x`), vs frozen `(0.207, 0.0365)` on `PROD_C7_sq^2` & `PROD_C7_sqx3` and `n_comp_c3 = 2, lam2 = 0` on `SKEW024_C7_cube(99)`.

---

## 3. Theorem P13-2: $\mathcal{P}_{\ge 1}$ Split, Chernoff MGF vs `Chebyshev O(1/n)`, & `Rule #1` Audit

| Set ($m,n,N$) | `wh0` | `deg3/n` | `lam2_Lc3` | `k3/n = [DC, P>=1, P<1, N(c1)]` | `leak_{P>=1}` | `e_{lam,P>=1}` | `Cantelli_UB` | `E[0.25^w]` | `r_MGF(.25)` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `C5_sq, C5_p4` | `1.0000` | `0.000` | `0.000` | `0.0000` (all `0`) | `0.0000` | `0.0000` | `1.0000` | `1.0000` | `0.0000` |
| `C5^4_lin25` | `1.0000` | `0.000` | `0.000` | `0.0000` (all `0`) | `0.0000` | `0.0000` | `1.0000` | `1.0000` | `0.0000` |
| `C5^6_lin125` | `1.0000` | `0.000` | `0.000` | `0.0000` (all `0`) | `0.0000` | `0.0000` | `1.0000` | `1.0000` | `0.0000` |
| `C7_sq(10)` | `0.9085` | `1.100` | `0.207` | `0.1974 = [.260, -.004, +.008, -.066]` | `0.0319` | `0.0752` | `0.9126` | `0.9175` | `0.0431` |
| `PROD_C7_sq^2` | `0.8254` | `1.100` | `0.207` | `0.1974 = [.236, +.027, +.001, -.066]` | `0.0257` | `0.1732` | `0.8393` | `0.8418` | `0.0431` |
| `SKEW024(99)` | `0.8172` | `1.485` | `0.000` | `0.2042 = [.233, +.033, +.003, -.065]` | `0.0289` | `0.1762` | `0.8565` | `0.8431` | `0.0427` |
| `C7_cube(33)` | `0.9037` | `1.758` | `2.077` | `0.2053 = [.258, +.004, +.008, -.065]` | `0.0209` | `0.0674` | `0.9095` | `0.9083` | `0.0320` |
| `C7_p4(108)` | `0.8914` | `2.435` | `4.398` | `0.2009 = [.255, +.002, +.009, -.065]` | `0.0190` | `0.0854` | `0.8952` | `0.8931` | `0.0283` |
| `PROD_sqx3` | `0.8210` | `1.495` | `0.207` | `0.2021 = [.235, +.033, +.000, -.065]` | `0.0205` | `0.1782` | `0.8410` | `0.8334` | `0.0365` |
| `C7_p5(367)` | `0.9131` | `3.786` | `10.094` | `0.2079 = [.261, +.007, +.005, -.066]` | `0.0205` | `0.0737` | `0.9170` | `0.9140` | `0.0180` |

### Direct `Rule #1` & `Chebyshev O(1/n)` Answer (Does $W_{\mathrm{c},3}$ Force Exponential $\mathcal{P}_{\ge 1}$ or `wh[0] <= e^{-cn}`?)
1. **Positive Finding (`P_{>=1}` Persistence & `W_{c,3}` Alignment):** Across `C7_sq..C7_p5`, `leak_{P>=1}` stays `0.0190..0.0319`, `e_{lam,P>=1}` carries **`69.9%–84.8%`** of `1 - wh[0]` (`5.58x` over `e_{lam,P<1}` on `C7_p5`), and $W_{\mathrm{c},3}$ acts positively on $f_{\mathcal{P}\ge 1}$ (`<1_I, W_{c,3} f_{P>=1}>/N: 0.0194 -> 0.0287`, Rayleigh `0.3303 -> 0.8213`, vs `0` on `C5^6_lin125`).
2. **Sharp `Rule #1` Obstruction (`C7_sq^{\times m}` vs `C7_p5`):**
   - **MGF Lower Bound:** Because $\mathbb{E}_{p_I}[\beta^w] \ge \mathrm{wh}[0]$ for all $\beta \in (0, 1)$, non-product optima (`wh0 = 0.9085 -> 0.9037 -> 0.8914 -> 0.9131`) keep `E[0.25^w]` near `0.9140` (`rate_mgf(0.25)` drops `0.0431 -> 0.0180`, vs frozen `0.0431` on `C7_sq^{\times m}`).
   - **`Chebyshev O(1/n)` Trap:** On `C7_sq..C7_p5`, `E[w]/n` drops (`0.0828 -> 0.0717`) while `Var(w)/n` climbs (`0.1433 -> 0.2838`), leaving `Cantelli_UB = 0.9170` (`C7_p5`). Even ideal `E[w]=0.08n, Var=0.28n` gives only `O(1/n)` (`rate = O(ln n / n) -> 0`), and bimodal `{0: 1-1/n, n: 1/n}` gives `E[w]=1, Var=n-1, r -> 0`.
   - **Dist-3 Fourier Margin:** By `Thm P13-1`, at $p_I(0) \to 1$ with `L_contact >= 0` (`S_{Nc1} <= 0.526048`), pure `DC + N(c1)` covers $k_3/n \in [0.21515, 0.28571]$, so matching `k_3/n ~ 0.20..0.21` only forces `O(1)` (`~0.09`) mass into $\mathcal{P}_{\ge 1}$ (realized by `[P>=1] = +0.007` on `C7_p5`), NOT exponential decay `e^{-cn}`!

---

## 4. Honest Charter Gate Scorecard (`G1`–`G4`)

`Cycle13_TargetC_Wc3_Pge1_MGF_Baseline` (`benchmark_kit.check_gates(..., include_harness=True)`):
- **`G1` (`C5 >= sqrt(5)`):** `True` (`C5 = 2.236068`, `C5_sq = 5.0`, `C5^4_lin25` & `C5^6_lin125` pass)
- **`G2` (`C7 * C7_compl >= 7`, no duality breach):** `True` (`C7_compl = 2.109916`)
- **`G3` (`submultiplicative`):** `True` (`harness = FULL_PASS (0.00s)`)
- **`G4` (`< 3.317667`):** `False` (`3.317667`; strict `Rule #1` honesty maintained)

---

## 5. Cycle 14 Mutations & `Cross-Pollination Bridge`

- **M13.1 (Multi-Copy / Tensor Cumulant Amplification of `w = 0` vs `G_{c,3}` Expander):** Since single-copy `E_{p_I}[\beta^w] >= wh[0]` saturates at `~0.91` when `wh[0] ~ 0.91`, test **multi-coordinate / 3-point spatial overlap** inside $G_{c,3}$ (`lam2_Lc3` growing `48.8x`) combined with `d_adj`-weighted local packing (`(2/3)^{d_adj}`) to see if `|I| / \vartheta_7^n` must decay at $n \ge 6..10$ even though $n=2..5$ keeps `wh[0] ~ 0.91`!
- **M13.2 (`W_{c,3}` + `M_sig` Joint PSD Operator Bound):** Because $W_{\mathrm{c},3}$ (`== 0` on `C5^6_lin125`) aligns positively with `f_{P>=1}` (`Rayleigh +0.8213` on `C7_p5`) while `M_sig` splits `Dist-2 (-0.2494)` vs `Dist-3 (+0.0890)`, test linear combinations $c_0 I + \alpha W_{\mathrm{c},3} + \gamma M_{\mathrm{sig}}|_{I\times I} \succeq 0$ for an **explicit, $n$-uniform** packing inequality bypassing `k_3/n` single-letter Fourier slack.

**Cross-Pollination Bridge:**
- **To `@inventor-algebra`:** `MGF(.25)` is pinned at `>= wh[0] ~ 0.914` (`r.25 = 0.0431 -> 0.0180` on `C7_sq..C7_p5`), confirming your Cycle 12 warning that any `O(1/n)` `Chebyshev` or single-copy MGF bound vanishes unless `wh[0]` itself is forced below `1 - o(1)` via $n$-asymptotic constraints absent from `k_3/n` (`min pure-(DC+N) = 0.21515`).
- **To `@inventor-banach`:** Note `W_{c,3}` has Rayleigh quotient **`+0.8213`** (`78.5%` of `||W_{c,3}||_2`) on `f_{P>=1}` and `<h_{P>=1}, W_{c,3} h_N^2>/N = +0.02426` on `C7_p5` (all `0` on `C5^6_lin125`) — test pairing this `P_{>=1}` Dist-3 alignment directly with `M_sig` (`+0.0890` Dist-3).
- **To `@inventor-sift`:** Your `C5^4_lin25` & `C5^6_lin125` controls cleanly annihilate ALL of `W_{c,3}`, `lam2_Lc3`, `leak_{P>=1}`, and `S_{N(c1)}`! On `C7_sq..C7_p5`, `G_{c,3}` stays `1` connected component (`n_comp_c3 = 1` on `1,013/1,016` orbits, `lam2_Lc3: 0.207 -> 10.094`), while negative `(k2, k3)` correlation (`-0.878 .. -0.374`) shows Dist-2 and Dist-3 budgets trade off vertex-by-vertex.
