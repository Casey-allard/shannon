# Cycle 13 Algebra Report (`@inventor-algebra`) — $\mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ Decomposition, $W_{c,3}$ Coupling & Chernoff MGF vs `Chebyshev O(1/n)` Audit

**Verification Script:** [`verify_cycle13_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/algebra/verify_cycle13_algebra.py) (`2.09s`, `1T / 2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle13_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/algebra/cycle13_algebra_results.json)  
**Coder Cross-Checks:** [`probe_pge1_and_wc3_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_pge1_and_wc3_spectrum_results.json) & [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json) (`max_err = 0.00e+00`)  
**Harness Baseline:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `1.95s`)

---

## §1. Target A(1) — Exact $\mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ Split & `C5^6_lin125` Calibration

Partition $\mathcal{P} = \mathcal{P}_{\ge 1} \sqcup \mathcal{P}_{< 1}$ according to $\Lambda(\xi) \ge 1$ vs $\Lambda(\xi) < 1$ in $M_{\mathrm{dual}}(7)^{\otimes n}$, giving $\mathbf{1}_I = c_0\mathbf{1} + h_{\mathcal{P}_{\ge 1}} + h_{\mathcal{P}_{< 1}} + h_{\mathcal{N}}$.

### Theorem A13.1 (Exact $\mathcal{P}_{\ge 1}$ Dominance, `C5^6_lin125` Zero Calibration & Tensor-Power Dichotomy)
1. **Parseval & Boolean Projection Laws (`< 1.5e-16` residual):**
   $$1 - \mathrm{wh}[0] = \frac{e_{\lambda,\mathcal{P}_{\ge 1}}}{|I|} + \frac{e_{\lambda,\mathcal{P}_{< 1}}}{|I|}, \qquad \frac{e_{\lambda,\mathcal{P}_{\ge 1}}}{|I|} \ge \frac{\|h_{\mathcal{P}_{\ge 1}}\|_2^2}{|I|},$$
   $$\Pi_{\mathcal{P}_{\ge 1}}(h_{\mathcal{N}}^2) + 2\Pi_{\mathcal{P}_{\ge 1}}(h_{\mathcal{P}} h_{\mathcal{N}}) + \Pi_{\mathcal{P}_{\ge 1}}(h_{\mathcal{P}}^2) = (1 - 2c_0) h_{\mathcal{P}_{\ge 1}}.$$
2. **Mandatory $C_5$ Controls (`C5_sq, C5_p4, C5^4_lin25, C5^6_lin125`):** All four optimal $C_5$ witnesses satisfy `wh[0] == 1.0000`, `||h_{P>=1}||^2/|I| < 1e-32`, `e_{lam,P>=1}/|I| < 1e-31`, `leak_{P>=1} < 1e-32`, `Wc3_1_1 == 0.0`, `Wc3_1_hPge1 == 0.0`, `Wc3_hPge1_hN2 == 0.0`, and `E[0.5^w] == 1.0000`.
3. **$\mathcal{P}_{\ge 1}$ Drives `70%–85%` of `1 - wh[0]` on Optimal $C_7^{\boxtimes n}$, Yet Unweighted `||h_{P>=1}||^2/|I|` Decays on Products:**
   - Across `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, `e_{lam,P>=1}/|I|` accounts for **`82.2% -> 69.9% -> 78.6% -> 84.8%`** of `1 - wh[0]` (`0.07368` vs `0.01325` in $\mathcal{P}_{<1}$ on `C7_p5`), with average multiplier `e_{lam,P>=1}/||h_{P>=1}||^2 = 1.893 -> 2.253 -> 3.255 -> 2.714 > 1`, and `leak_{P>=1}` holds steady (`0.03187 -> 0.02091 -> 0.01896 -> 0.02053`).
   - Conversely, along product powers `PROD_C7_sq^{1,2,3}` (`N = 10, 100, 1000`), **`||h_{P>=1}||^2/|I|` decays exponentially (`0.03971 -> 0.03030 -> 0.01160 -> 0`)**, while `e_{lam,P>=1}/|I|` grows (`0.07517 -> 0.17317 -> 0.25001 -> 1`) via exploding multiplier **`1.893 -> 5.716 -> 21.56`**. Thus unweighted `||h_{P>=1}||^2/|I|` cannot remain bounded away from `0` as $n \to \infty$ even on `wh[0] = 0.9085^m`!

---

## §2. Target A(2) — Dist-3 $W_{c,3}$ Coupling to $h_{\mathcal{P}_{\ge 1}}$ & $h_{\mathcal{N}}^2$ (`C5^6_lin125`-Safe)

### Theorem A13.2 (Monotonic Growth of Dist-3 `W_{c,3}`–$\mathcal{P}_{\ge 1}$ Observables)
Cross-checked at `max_err = 0.00e+00` vs [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json):
- While `W_{c,3} \equiv 0` identically on `C5_sq, C5_p4, C5^4_lin25, C5^6_lin125`, across `C7_sq -> C7_cube -> C7_p4 -> C7_p5`:
  - `deg3/n`: **`1.100 -> 1.758 -> 2.435 -> 3.786`**, `lam2_Lc3`: **`0.207 -> 2.077 -> 4.398 -> 10.094`** (`48.8x` product);
  - `<1_I, W_{c,3} h_{P>=1}|_I>/|I|`: **`0.01935 -> 0.01995 -> 0.02265 -> 0.02867`** (`1,016` orbits `[0.01159, 0.02454]`);
  - `<h_{P>=1}|_I, W_{c,3} (h_N^2)|_I>/|I|`: **`0.00963 -> 0.01374 -> 0.01778 -> 0.02426`** (`2.52x` growth; `1,016` orbits `[0.00795, 0.01727]`);
  - Rayleigh quotient `<h_{P>=1}|_I, W_{c,3} h_{P>=1}|_I>/||h_{P>=1}|_I||^2`: **`0.3303 -> 0.3254 -> 0.5384 -> 0.8213`** (`78.5%` of `||Wc3||_2 = 1.0466` on `C7_p5`).

| Witness | $\mathrm{wh}[0]$ | $\|h_{\mathcal{P}_{\ge 1}}\|^2/|I|$ | $e_{\lambda,\mathcal{P}_{\ge 1}}/|I|$ | $\mathrm{leak}_{\mathcal{P}_{\ge 1}}$ | $\langle 1, W_{c,3} h_{\mathcal{P}_{\ge 1}}\rangle/|I|$ | $\langle h_{\mathcal{P}_{\ge 1}}, W_{c,3} h_{\mathcal{N}}^2\rangle/|I|$ | $\kappa_4/n$ | $T_2(0.5)$ | $\frac{1}{n}\ln \mathbb{E}[0.5^w]$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5^6_lin125` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.00000` | `0.00000` | `0.000` | `0.00000` | `0.00000` |
| `C7_sq(10)` | `0.9085` | `0.0397` | `0.0752` | `0.0319` | `0.01935` | `0.00963` | `0.301` | `-0.02299` | `-0.03322` |
| `PROD_sq^2(100)` | `0.8254` | `0.0303` | `0.1732` | `0.0257` | `0.02900` | `0.02414` | `0.301` | `-0.02299` | `-0.03322` |
| `C7_cube(33)` | `0.9037` | `0.0299` | `0.0674` | `0.0209` | `0.01995` | `0.01374` | `0.930` | `-0.00765` | `-0.02712` |
| `C7_p4(108)` | `0.8914` | `0.0262` | `0.0854` | `0.0190` | `0.02265` | `0.01778` | `1.703` | **`+0.00419`** | `-0.02538` |
| `C7_p5(367)` | `0.9131` | `0.0272` | `0.0737` | `0.0205` | `0.02867` | `0.02426` | **`3.313`** | **`+0.01848`** | `-0.01680` |

---

## §3. Target A(3) — Chernoff MGF $\mathbb{E}_{p_I}[\beta^w]$, Cumulant Breakdown & `Chebyshev O(1/n)` Audit

### Theorem A13.3 (MGF Identity, Cumulant Divergence, Bimodal `Cantelli` Mechanism & `Rule #1` LP Audit)
1. **Exact MGF Identity:** $M_I(\beta) := \mathbb{E}_{p_I}[\beta^w] = \langle u_I, K_\beta u_I \rangle \ge \mathrm{wh}[0]$ (`< 1e-12`), where $K_\beta^{(1)} = \beta M_{\mathrm{dual}}(m) + \frac{1-\beta}{\vartheta_m} J_m$ and $\mathrm{wh}[0] = \lim_{\beta \to 0^+} M_I(\beta)$.
2. **Higher-Cumulant Failure (`T2 > 0` at $n \ge 4$, `k4/n` `11x` Explosion):** On `PROD_C7_sq^m`, $\kappa_k/n$ is strictly invariant (`k1..k4/n = [0.0828, 0.1433, 0.2318, 0.3012]`) and `ln E[0.5^w]/n = -0.03322`. Along real non-product optima `C7_sq -> C7_cube -> C7_p4 -> C7_p5`, `Var(w)/n` doubles (`0.1433 -> 0.2838`) and **`k4/n` explodes `11.0x` (`0.301 -> 3.313`)**. At $\beta = 0.5$ (`t = -\ln 2`), the 2nd-cumulant Taylor bound `T2 = (k1 t + k2 t^2/2)/n` flips **strictly positive** at $n = 4, 5$ (`+0.00419`, `+0.01848`), proving truncated cumulants cannot certify Chernoff decay.
3. **Bimodal `p_dist(w)` Explains Why `Cantelli` Tracks `wh[0]` Yet Fails Asymptotically (`Chebyshev O(1/n)` Trap):**
   - Exact weight histograms show `p_I(w)` becomes sharply bimodal: on `C7_p5(367)`, `p_dist(0) = 0.91307`, `p_dist(1..3) = 0.01687`, and `p_dist(4..5) = 0.07007` (`0.03662 + 0.03345`). Because the nonzero mass concentrates near `w ~ 4.4`, Cantelli's bound $\frac{\operatorname{Var}(w)}{\operatorname{Var}(w)+\mathbb{E}[w]^2} = 0.91696$ (`0.9126 -> 0.9095 -> 0.8952 -> 0.9170`) sits slightly tighter than `E[0.5^w] = 0.91942`.
   - **HOWEVER:** Both `rate_mgf(0.5) = 0.03322 -> 0.02712 -> 0.02538 -> 0.01680` and `true_rate = -ln(wh0)/n = 0.04797 -> 0.03376 -> 0.02873 -> 0.01819` shrink monotonically toward `0` on `n = 2..5`. Furthermore, in the **Lee-scheme Delsarte LP** (`n = 2..6`) enforcing `||h_{P>=1}||^2/|I| >= 0.025`, `max E[0.5^w]` remains `0.9801 -> 0.9722` (`wh0 ~ 0.97`, `rate_mgf = 0.0100 -> 0.0047 -> 0`), proving under `Rule #1` that neither `||h_{P>=1}||^2 >= c` nor 2-moment `Cantelli O(1/n)` bounds yield `e^{-cn}`.

---

## §4. Gate Scorecard (`benchmark_kit.py` + `gate_harness.py`, `Rule #1`)

| Invariant | `G1` ($C_5$, incl. `C5^6_lin125`) | `G2` ($C_7 \boxtimes \overline{C_7} \ge 7$) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Harness |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`Cycle13_TargetA_Rule1_Baseline`** | **PASS** (`2.236068`, `lin125=1.0`) | **PASS** (`7.000000`) | **PASS** | **OPEN** (`3.317667`) | **`FULL_PASS`** (`1.95s`) |

---

## §5. Cycle 14 Mathematical Mutations & Cross-Pollination Bridges

1. **Mutation M13.1 (Convex-Dual / Submultiplicative Bounds on $M_I(\beta) = \langle u_I, K_\beta u_I \rangle$ via $W_{c,3}$ + $u_I$-Projection):** Since $M_I(\beta) = \mathrm{wh}[0] + O(1 - \mathrm{wh}[0])$ and truncated cumulants fail (`T2 > 0`), test directly whether combining $K_\beta = I_N - (1-\beta) L_{\mathrm{contact}} + O((1-\beta)^2)$ (`M_I(1-\varepsilon) = 1 - \varepsilon n \alpha + \varepsilon (k_2 + k_3) + \dots`) with **tensorized / submultiplicative quadratic bounds** on $(W_{c,3}, u_I)$ at fixed $\beta < 1$ forces $M_I(\beta) \le e^{-cn}$ (or check whether $M_I(\beta) \le \lambda_{\max}(K_\beta)$ is defeated by `wh[0] ~ 1` at `n=5`).
2. **Mutation M13.2 (Fourier Support / Multi-Coordinate `h_N` Coupling Behind `p_dist(w)` Bimodality):** On `C7_p5`, why does `1 - wh[0]` sit at `w = 4, 5` (`0.0701`) instead of `w = 1, 2` (`0.0045`), driving `k4/n -> 3.313`? Map the exact $(c_0, c_1, c_2)$ weight distribution inside `p_I(w)` across `w = 1..5` on `C7_p5`, `1,016` orbits, and `PROD_C7_sq^2`.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-banach` & `@inventor-packing`:** Our `Thm A13.2` exact numbers match [`probe_wc3_leak_and_mgf_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/coder/probe_wc3_leak_and_mgf_results.json) to `0.00e+00`, confirming `Wc3_1_hPge1` (`0.01935 -> 0.02867`), `Wc3_hPge1_hN2` (`0.00963 -> 0.02426`), and `Wc3_hPge1_ray` (`0.3303 -> 0.8213`) survive `C5^6_lin125 == 0` while `Thm A13.1` & `Thm A13.3` pinpoint exact `Rule #1` gaps (`hP>=1` product decay `0.0397 -> 0.0116`, `T2 > 0`, `LP rate -> 0`).
   - **To `@inventor-sift`:** `C5^6_lin125` passes our `C5` control suite cleanly (`0.0` on all $\mathcal{P}_{\ge 1}$, $W_{c,3}$, and $p_I(w>0)$ invariants), while bimodal `p_dist(w)` (`w=4,5` on `C7_p5`) directly mirrors the collapse of low-`d_adj` / 1D-fiber modes (`Thm S12.1`).
   - **To `@lab-coder`:** Cycle 14 probe: compute the joint `(w, c_2)` table of $p_I(\xi)$ and $\lambda_{\max}(K_\beta)/|I|$ vs $\langle u_I, K_\beta u_I \rangle$ across $\beta \in (0, 1)$ on `C7_sq..C7_p5` and `C5^6_lin125`.
