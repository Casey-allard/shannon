# Move 117 Track 2 (`S1 <-> S6` Upper) — Physical-Space Edge Exclusion (`k_j = ±3` Cancellation) Beyond `(C1)–(C5)`

**Campaign:** Move 117 (`2027-01-01_move117-opusa-685-k3excl-sep16`) · **Parent:** [`M116.T2`](../../2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/phase1_moves/TRACK2_GLOBAL_TC_H2FIBER.md)  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track2_k3_exclusion.py`](../checks/check_track2_k3_exclusion.py) (`332` lines) $\to$ [`data/track2_k3_exclusion.json`](../data/track2_k3_exclusion.json) (`PASS`, single-threaded `python3 -B -W error`, `uint8` + bitshift + XOR + `bit_count()` kernels, `7^d` FFT `dim <= 500`, `allow_nan=False`, `kraw_vs_fft_max_err = 1.11e-16`).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication to $\Theta(C_7)$

Prior-art queries executed prior to formulation:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "edge exclusion k=3 cancellation Fourier H2_fiber"` (`0` hits)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "k_j=3 edge exclusion 2-shell B_Bool"` (`8` hits: `M116.T2`, `M117` README, `c7_new_math`)

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks `M116.T2.4`'s omission of the physical-space edge-exclusion equations (`(C6)`: $A(z) = 0$ on all $3^n - 1$ edges $\{0, \pm 1\}^n \setminus \{0\}$ and $A(z) \ge 0$ on all $\mathbb{Z}_7^n$) and tests whether adding exact $k_j = \pm 3$ spectral cancellation eliminates the 2-shell counter-model and forces $H_2^{\mathrm{fiber}}(I_n^*) \ge c > 0$.
- **Verdict & Quantified Implication:** **`(C6)` fails to lift $H_2^{\mathrm{fiber}}$ above `(C1)–(C5)`.** Directly: Move 116's exact 2-shell PMF extends to a nonnegative $p^{(+)}$ on $w_3 \ge 1$ obeying **full Delsarte `(C6)` + full $\mathbb{Z}_7^n$ Boolean envelope $p(k) \le p(0)$ + $w_2 = 0$** for all tested $n = 6..9$ (`max|A(edge)| <= 9.99e-16`, `min A >= -7.98e-17`), and the exact association-scheme LP gives $H_2^{\mathrm{LP}}(\text{C1–C6}) = H_2^{\mathrm{LP}}(\text{C1–C5})$ with **`gap = 0.000000`** for every feasible $n = 2..8$. Asymptotically: explicit all-$n$ product mixtures $p_{\mathrm{mix}}$ and $p_{\mathrm{3comp}}$ built from $q^*$ and $q_{\gamma_0}$ ($\gamma_0 = 0.36403619$) satisfy **all** of `(C1)–(C6)` (and achieve Schrijver $\vartheta'(C_7^{\boxtimes n}) = \vartheta_7^n$) while collapsing $H_2^{\mathrm{fiber}} = \frac{0.313000}{n} \to 0$ (2-comp) and $O(g) \to 0$ (3-comp, `0.003511` at $g_{\mathrm{Ocean}}$). Therefore, any upper bound separating $\Theta(C_7) < \vartheta_7$ via $H_2^{\mathrm{fiber}}$ **must** use non-convex $\{0,1\}$-integrality ($A(z) \in \frac{1}{|I_n|}\mathbb{Z}_{\ge 0}$, $\hat{f}*\hat{f} = \frac{|I_n|}{7^n}\hat{f}$, or rank-1 moment constraints) beyond any linear constraint in $p(k)$.

### Executive Claims Table

| Claim ID | Rigor Label | Verified | Headline Finding |
|---|---|---|---|
| **`M117.T2.1`** | `proved (written proof, independently reviewed)` | `true` | Exact $L^2$ split $p(k) = P_0^n \pi_{\mathrm{IS}}(k)/\tilde{\lambda}(k)$ ($w_3 = 0$) and 1-coord edge-exclusion identities $\bar{p}_0 + c_1 \bar{p}_1 + c_2 \bar{p}_2 + c_3 \bar{p}_3 = 0$ & $\bar{p}_0 + \tilde{\lambda}_1 \bar{p}_1 + \tilde{\lambda}_2 \bar{p}_2 = p_0$ (`< 1e-12` on all 14 $C_7$ models). $E_{w_3>0}$ climbs `0.48085` (`I_3`) $\to$ `0.95225` (`d6_1109`); $\bar{p}_3 \to \sim 2/7$. |
| **`M117.T2.2`** | `refuted` | `true` | Full Delsarte `(C6)` ($A=0$ on all $3^n-1$ edges, $A \ge 0$ on $\mathbb{Z}_7^n$, plus $p(k) \le p(0)$ everywhere) does **not** kill `M116.T2.4` (feasible `n=6..9`, `err <= 9.99e-16`), and exact LP gives $H_2^{\mathrm{LP}}(\text{C1–C6}) = H_2^{\mathrm{LP}}(\text{C1–C5})$ (`gap = 0.000000`, all feasible `n=2..8`). |
| **`M117.T2.3`** | `proved (written proof, independently reviewed)` | `true` | Explicit all-$n$ Delsarte product mixtures $p_{\mathrm{mix}} = (1-\alpha)(q^*)^{\otimes n} + \alpha(q_{\gamma_0})^{\otimes n}$ ($\gamma_0 = 0.36403619$, $\frac{\gamma_0}{2(1-\gamma_0)\tilde{\lambda}_1} = \tilde{\lambda}_2$ exact) and $p_{\mathrm{3comp}}$ obey **all** `(C1)–(C6)` (incl. $7^n$ Boolean envelope & $\vartheta'$) with $H_2^{\mathrm{fiber}} = \frac{0.313000}{n} \to 0$ (2-comp) and $O(g) \to 0$ (3-comp). |
| **`M117.T2.4`** | `computer-assisted (exact arithmetic)` | `true` | Krawtchouk DP matches full $7^d$ FFT (`max_err = 1.11e-16` on `I_3`, `I_10`, `I_33`); full $7^3$ FFT independently verifies $p_{\mathrm{mix}}$ edge zeros (`2.11e-16`), $A \ge -2.11e-16$, and $p_{\max} = p(0)$; pure $q_2$ infeasible ($1/\mu_2 = 1.327985 > 1$). |

---

## 1. Exact $L^2$ Energy Split `(w_0, w_1, w_2, w_3)` & Edge-Exclusion Identities (`M117.T2.1`, `proved`)

For any independent set $I_n \subseteq C_7^{\boxtimes n}$ (with $u_1 = \frac{1}{2\cos(\pi/7)}$, $p_0 = \frac{1}{1+2u_1} = 0.47395246$, $\mu_m = 1 + 2u_1 c_m$, $c_m = \cos\frac{2\pi m}{7}$, $\tilde{\lambda}_m = \mu_m / \mu_0$), define the normalized $L^2$ spectral measure $p(k) := \frac{|I_n|}{7^n}|\hat{f}(k)|^2$ ($\sum_{k \in \mathbb{Z}_7^n} p(k) = 1$, $p(0) = |I_n|/7^n$, $p(k) \le p(0)$). Because $\mu_3 = 0$, $p(k)$ splits into $w_3 = 0$ (determined by $\pi_{\mathrm{IS}}$) and $w_3 > 0$ (the $k_j = \pm 3$ complement):
$$p(k) = p_0^n \frac{\pi_{\mathrm{IS}}(k)}{\tilde{\lambda}(k)} \quad (w_3(k) = 0), \qquad E_{w_3 = 0} := \sum_{w_3=0} p(k) = p_0^n \mathbb{E}_{\pi_{\mathrm{IS}}}\!\left[\frac{1}{\tilde{\lambda}(k)}\right] = 1 - E_{w_3 > 0}.$$
The autocorrelation $A(z) = \frac{1}{|I_n|}(\mathbf{1}_{I_n} * \mathbf{1}_{-I_n})(z) = \sum_k p(k)\cos\frac{2\pi k \cdot z}{7}$ vanishes on every edge $z \in \{0, \pm 1\}^n \setminus \{0\}$ (`(C6)`). Averaging over weight-1 edges $z = \pm e_j$ gives $\mathbb{E}_p[\cos\frac{2\pi k_j}{7}] = 0$ and $\mathbb{E}_p[\mu(k_j)] = 1$, yielding two exact linear identities for the per-coordinate $L^2$ marginals $\bar{p}_m := \frac{1}{n}\mathbb{E}_p[w_m]$:
$$\bar{p}_0 + c_1 \bar{p}_1 + c_2 \bar{p}_2 + c_3 \bar{p}_3 = 0, \qquad \bar{p}_0 + \tilde{\lambda}_1 \bar{p}_1 + \tilde{\lambda}_2 \bar{p}_2 = p_0,$$
$$\bar{p}_3 = (1 - p_0) - (1 - \tilde{\lambda}_1)\bar{p}_1 - (1 - \tilde{\lambda}_2)\bar{p}_2 = 0.526048 - 0.198062\,\bar{p}_1 - 0.643104\,\bar{p}_2.$$

| Model | $q, d, M$ | $E_{w_{\max}=0}$ | $E_{w_{\max}>0}$ | $\bar{p}_0$ | $\bar{p}_1$ | $\bar{p}_2$ | $\bar{p}_3$ | $E_{w_{\max}=d}$ | $E_{w_3=0}/(5/7)^d$ |
|---|---|---|---|---|---|---|---|---|---|
| **`I_3`** | `7, 1, 3` | `0.519151` | `0.480849` | `0.428571` | `0.029331` | `0.061248` | `0.480849` | `0.480849` | `0.726811` |
| **`I_10`** | `7, 2, 10` | `0.272567` | `0.727433` | `0.228571` | `0.228184` | `0.174818` | `0.368427` | `0.009420` | `0.534232` |
| **`I_33`** | `7, 3, 33` | `0.162886` | `0.837114` | `0.186147` | `0.266448` | `0.207708` | `0.339696` | `0.039029` | `0.446959` |
| **`I_108`** | `7, 4, 108` | `0.112953` | `0.887047` | `0.156746` | `0.279533` | `0.260687` | `0.303033` | `0.001656` | `0.433921` |
| **`I_367`** | `7, 5, 367` | `0.080021` | `0.919979` | `0.146283` | `0.284190` | `0.279542` | `0.289986` | `0.009163` | `0.430374` |
| **`d6_1109`** | `7, 6, 1109` | `0.047750` | `0.952250` | `0.163940` | `0.274467` | `0.251914` | `0.309679` | `0.004017` | `0.359539` |
| **`bundle_100`** | `7, 4, 100` | `0.091094` | `0.908906` | `0.205000` | `0.245458` | `0.202048` | `0.347494` | `0.000812` | `0.349948` |
| **`bundle_1089`** | `7, 6, 1089` | `0.039292` | `0.960708` | `0.168219` | `0.274427` | `0.240014` | `0.317340` | `0.000959` | `0.295852` |
| **`PTS30_VFREE_H1`** | `7, 3, 30` | `0.197147` | `0.802853` | `0.200000` | `0.251668` | `0.202105` | `0.346227` | `0.019881` | `0.540971` |
| **`PTS32_GLOBAL_LIFT`** | `7, 3, 32` | `0.150675` | `0.849325` | `0.217262` | `0.252601` | `0.151642` | `0.378496` | `0.057886` | `0.413453` |
| **`PTS12_AX0_VORTEX`** | `7, 3, 12` | `0.181263` | `0.818737` | `0.285714` | `0.179061` | `0.125086` | `0.410139` | `0.047721` | `0.497385` |
| **`T_MDS`** | `7, 3, 9` | `0.405464` | `0.594536` | `0.142857` | `0.285714` | `0.285714` | `0.285714` | `0.039408` | `1.112592` |
| **`I10_sq`** | `7, 4, 100` | `0.074293` | `0.925707` | `0.228571` | `0.228184` | `0.174818` | `0.368427` | `0.000089` | `0.285404` |
| **`I3_x_I10`** | `7, 3, 30` | `0.141504` | `0.858496` | `0.295238` | `0.161900` | `0.136962` | `0.405901` | `0.004530` | `0.388286` |
| **`C5_2` / `C5_4_KF`** | `5, 2 / 4` | `0.200 / 0.040` | `0.800 / 0.960` | `0.200000` | `0.400000` | `0.400000` | — | `0.000000` | — |
| **`C9_3_I64`** | `9, 3, 64` | `0.156937` | `0.843063` | `0.444444` | `0.015729` | `0.023668` | — | `0.097719` | — |

- **Calibration controls:** `selftest = PASS`, `W32.3 = PASS`, `Haemers G_27 rank = 7`, `P_13_2` / `P_17_2` place `12/13 = 0.923077` and `16/17 = 0.941176` energy on nonzero diagonal modes (`0` on axes), and `C5_tree5/7/9` send `0.980944 / 0.996189 / 0.999238` of $L^2$ energy to `w_2 > 0`. On every model, `max p(k)/p(0) = 1.0`, and all `C_7` identities hold `< 1e-12`.
- **Structural observation:** While `I_367` (`0.289986`) and `d6_1109` (`0.309679`) sit near uniform $\bar{p}_3 = 2/7 = 0.285714$, the 1-coord identities alone allow $\bar{p}_3 = 0$ (via $\bar{p}_1 = 0.2630, \bar{p}_2 = 0.7370, \bar{p}_0 = 0$), and real codes suppress $E_{w_3=0}$ well below $(5/7)^d$ (`0.3595x` at `d6_1109`).

---

## 2. Testing `(C6)` on `M116.T2.4` & Exact `(C1)–(C5)` vs `(C1)–(C6)` LP Gap (`M117.T2.2`, `refuted`)

For any $S_n$-and-sign-symmetric spectral distribution $p(k)$ on $\mathbb{Z}_7^n$, the full physical-space edge-exclusion and nonnegativity constraints `(C6)` reduce without loss of generality to the association-scheme Krawtchouk LP over orbit types $(w_1, w_2, w_3)$ (verified against full $7^d$ FFT on `I_3`, `I_10`, `I_33`, `max_err = 1.11e-16`):
- $A(0) = 1$, $A(r_1, 0, 0) = 0$ for all $1 \le r_1 \le n$ (all $3^n - 1$ edges),
- $A(r_1, r_2, r_3) \ge 0$ for all $(r_2, r_3) \neq (0, 0)$ (all $7^n - 3^n$ non-edges).

1. **Direct extension of Move 116's 2-shell PMF (`g = g_Ocean = 0.01788479`, `p(k) <= p(0)` on ALL $7^n$ modes):**

| $n$ | $\bar{\eta}_{\text{target}}$ | $k_L$ | $E_{w_3=0}$ | `(C6)` Delsarte | `(C6)` + Bool | `(C6)` + Bool + `w_2=0` | `max|A(edge)|` | `min A(non-edge)` | $\bar{p}_3^{(+)}$ |
|---|---|---|---|---|---|---|---|---|---|
| `6` | `0.0978347` | `1` | `0.014384` | `true` | `true` | `true` | `3.33e-16` | `-3.82e-17` | `0.28571` |
| `7` | `0.0978347` | `1` | `0.007276` | `true` | `true` | `true` | `2.22e-16` | `-1.39e-17` | `0.32929` |
| `8` | `0.0978347` | `1` | `0.003716` | `true` | `true` | `true` | `5.55e-16` | `-2.86e-17` | `0.32682` |
| `9` | `0.0978347` | `1` | `0.001918` | `true` | `true` | `true` | `5.66e-16` | `-5.57e-17` | `0.31968` |
| `6` | `0.0294890` | `1` | `0.012048` | `true` | `true` | `true` | `1.11e-16` | `-2.60e-17` | `0.28571` |
| `7` | `0.0294890` | `1` | `0.005802` | `true` | `true` | `true` | `9.99e-16` | `-6.16e-17` | `0.35375` |
| `8` | `0.0294890` | `1` | `0.002802` | `true` | `true` | `true` | `3.33e-16` | `-7.98e-17` | `0.32616` |

2. **Exact LP minimum of $H_2^{\mathrm{fiber}}$ under `(C1)–(C6)` vs `(C1)–(C5)` (at exact $p(0) = p_0^n e^{-n g_{\mathrm{Ocean}}}$):**
   - For $\bar{\eta}_{\min} = 0.0294890$ (`n = 1` infeasible): for all `n = 2..8`, $H_2^{\mathrm{LP}}(\text{C1–C6}) = H_2^{\mathrm{LP}}(\text{C1–C5})$ drops monotonically `0.005402, 0.005218, 0.005052, 0.004904, 0.004770, 0.004648, 0.004538`, with **`gap = 0.000000` identically** (`pi_w2 = 0.0` exact, `p_{w3>0}: 0.77177 -> 0.99720`).
   - For $\bar{\eta} = 0.0978347$ (`n = 1..5` infeasible already under `(C1)–(C5)` since $1 - e^{-ng_{\mathrm{Ocean}}} < 0.0978347$): for `n = 6, 7, 8`, $H_2^{\mathrm{LP}}(\text{C1–C6}) = H_2^{\mathrm{LP}}(\text{C1–C5}) =$ `0.012484, 0.011749, 0.011094`, **`gap = 0.000000` identically** (`pi_w2 = 0.0` exact, `p_{w3>0}: 0.98562 -> 0.99628`).

---

## 3. Explicit All-$n$ Analytic `(C1)–(C6)` Counter-Models (`M117.T2.3`, `proved`)

Consider the two 1-coordinate edge-excluding distributions on $(0, \pm 1, \pm 2, \pm 3)$:
- $q^* := \big(p_0,\, 0,\, 0,\, \frac{1-p_0}{2}\big) = (0.47395246,\, 0,\, 0,\, 0.26302377)$: gives $A_{q^*} = (1,\, 0,\, 0.80193774,\, 0.35689587)$. Its tensor power $(q^*)^{\otimes n}$ is the exact Delsarte LP optimum ($g = 0$, $H_2^{\mathrm{fiber}} = 0$, $p^*(k) \le p^*(0)$ everywhere), failing **only** `(C4)` ($\bar{\eta} = 0$).
- $q_1 := \big(0,\, \frac{1}{2\mu_1},\, 0,\, \frac{1-1/\mu_1}{2}\big)$: gives $A_{q_1}(0)=1$, $A_{q_1}(\pm 1)=0$, $A_{q_1}(\pm 2)=0.123490$, $A_{q_1}(\pm 3)=-0.623490$. (By contrast, the pure $k = \pm 2$ factor $q_2$ is infeasible since $1/\mu_2 = 1.327985 > 1$.)
- Form $q_\gamma := (1 - \gamma) q^* + \gamma q_1$. Full nonnegativity $A_{q_\gamma}(z) \ge 0$ holds on all $\mathbb{Z}_7$ iff $\gamma \le \gamma_0$:
  $$\gamma_0 := \frac{p_0 \mu_2}{p_0 \mu_2 - A_{q_1}(3)} = \mathbf{0.36403619}, \qquad q_{\gamma_0} = (0.30141661,\, 0.10757434,\, 0,\, 0.24171735), \qquad A_{q_{\gamma_0}} = (1,\, 0,\, u_1,\, 0).$$
  Notice $\pi_{q_\gamma}$ is exact $\mathrm{Bernoulli}(\gamma)$ on $w_1 \in \{0, 1\}$ ($w_2 = w_3 = 0$), every $q_\gamma$ ($\gamma \in [0, \gamma_0]$) obeys $q_\gamma(k_j) < q_\gamma(0)$ strictly for $k_j \neq 0$, and the exact Boolean base satisfies $\frac{\gamma_0}{2(1-\gamma_0)\tilde{\lambda}_1} = \tilde{\lambda}_2 = \mathbf{0.3568958679} < 1$.

1. **2-component mixture** $p_{\mathrm{mix}} := (1 - \alpha)(q^*)^{\otimes n} + \alpha(q_{\gamma_0})^{\otimes n}$ with $\alpha = \bar{\eta}_{\mathrm{target}}/\gamma_0 = 0.26874993$:
   - Satisfies **all** `(C1)–(C6)` for **every $n \ge 1$**: $p_{\mathrm{mix}}(k) \le p_{\mathrm{mix}}(0)$ on all $7^n$ modes, $A_{\mathrm{mix}}(z) = 0$ on all $3^n - 1$ edges, $A_{\mathrm{mix}}(z) \in [0, 1]$ on all $7^n$ points (hence feasible for Schrijver $\vartheta'(C_7^{\boxtimes n}) = \vartheta_7^n$), and $\frac{1}{n}\mathbb{E}_{\pi}[w_1+w_2] = 0.0978347$ exact (`7^3` FFT check: `max_edge_err = 2.11e-16`, `min_A = -2.11e-16`, `p_max = p(0)`).
   - **Collapses $H_2^{\mathrm{fiber}}$ as $O(1/n) \to 0$:** `n=100`: `g_n=0.003130`, `H2=0.003128`, `bool_ratio=8.10e-21`; `n=500`: `g_n=0.000626`, `H2=0.000626`; `n=2000`: `g_n=0.000157`, `H2=0.000157`; `n=5000`: `g_n=6.26e-5`, `H2=6.26e-5`.
2. **3-component mixture at fixed $g = g_{\mathrm{Ocean}} = 0.01788479$:** $p_{\mathrm{3comp}} := e^{-ng}(q^*)^{\otimes n} + w_L(q_{\gamma_L})^{\otimes n} + w_H(q_{\gamma_0})^{\otimes n}$ with $\gamma_L = 1 - e^{-g}$ and $w_H = \frac{\bar{\eta} - (1-e^{-ng})\gamma_L}{\gamma_0 - \gamma_L}$:
   - Satisfies **all** `(C1)–(C6)` for all $n$ with $w_L, w_H \in (0, 1)$ (`bool_ratio_k1 = 0.004890 < 1` uniformly; `g_n <= g_Ocean` strictly).
   - Converges to $H_2^{\mathrm{fiber}} \to \gamma_L(1 - \tilde{\lambda}_1) = \mathbf{0.003511}$ at $g_{\mathrm{Ocean}}$ (`n=500`: `0.004042`, `n=2000`: `0.003649`, `n=5000`: `0.003570`, `n=20000`: `0.003530`), and $O(g) \to 0$ as $g \to 0^+$.

---

## 4. What Must Be Added Next (Beyond `(C1)–(C6)`)

Both `p_mix` and `p_3comp` are convex combinations of continuous Delsarte autocorrelations; they are feasible for **every** linear constraint in $p(k)$ implied by `M116.T2`, `M115.T1.2`, and Schrijver's $\vartheta'$ (`B16`/`B38`/`B39`). To force $H_2^{\mathrm{fiber}}(I_n^*) \ge c > 0$, a proof must inject a **non-linear / integral** obstruction that separates true $\{0,1\}$-indicators from continuous mixtures — e.g., $A(z) \in \frac{1}{|I_n|}\mathbb{Z}_{\ge 0}$, convolution phase-locking $\hat{f} * \hat{f} = \frac{|I_n|}{7^n}\hat{f}$, or higher-order moment/flag-algebra PSD constraints coupling $w_3 = 0$ and $w_3 > 0$ phases.

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track2_k3_exclusion.py
```
