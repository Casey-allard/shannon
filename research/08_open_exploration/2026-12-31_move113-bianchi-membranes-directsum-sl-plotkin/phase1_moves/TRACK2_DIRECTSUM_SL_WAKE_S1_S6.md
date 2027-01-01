# Move 113 Track 2 (`S1 <-> S6` Upper) — Direct-Sum Coordinate Stochastic Localization $\Phi(x) \in (\mathbb{R}^{d_G})^{\oplus n}$ & Lovász-Anchored Discrete $u_1$-Wake Localization

**Campaign:** Move 113 (`2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin`) · **Track 2 (`S1 <-> S6` Upper):** Direct-Sum Gaussian I-MMSE / Eldan Stochastic Localization & Lovász-Anchored Discrete $u_1$-Wake / Polchinski Coordinate Localization.  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= 3.3176672073940954` (`vartheta(C_7)`, `proved (Lean)`). Lean 4 lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Baseline Commit:** `37d5b3be8ada7072bc632b28751b10f4e14fda31`  
**Standalone Verifier:** [`checks/check_track2_directsum_sl_wake.py`](../checks/check_track2_directsum_sl_wake.py) $\to$ [`data/track2_directsum_sl_wake.json`](../data/track2_directsum_sl_wake.json) (`PASS` under single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, sparse/FFT/block-factored checks for `C_9^{\boxtimes 3}`, `I_{108}`, `I_{367}`, `d6_1109`, `I_{10}^{\boxtimes 2}`, `C5_tree7`, `C5_tree9`, `C5_4_KF`, zero `sympy`/`ortools`/`multiprocessing`).  
**Cross-Family `agy` Council:** 2 adversarial/constructive review rounds (`gemini-4-neon-low` $\times$ `claude-opus-5-5-low`, after `gemini-4-neon-medium` and `claude-opus-5-5-high/medium` hit `240s` CLI print timeouts) in isolated `mktemp -d` directories removed immediately after reading (zero raw transcripts in Git). All Round 2 scope, notation, and label-splitting catches were resolved before finalizing.

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication to $\Theta(C_7)$

### 0.1 Prior-Art Queries (`atlas_query.py` & `archive_search.py`)
Ran:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "stochastic localization Eldan I-MMSE Polchinski cumulant direct-sum wake"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "stochastic localization Eldan SL-1 Polchinski I-MMSE"` and `"u_1 wake C_5 P_13 P_17 C_9"`

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks **`Stage 37` `Theorem SL-1`** (which embedded $I_n \hookrightarrow (\mathbb{R}^{d_G})^{\otimes n}$ so every independent set maps isometrically to an orthonormal basis $\{e_1, \dots, e_M\}$ with zero graph geometry beyond $|I_n|$) by replacing the tensor product with the **direct-sum coordinate embedding** $\Phi(x) = (u_{x_1}, \dots, u_{x_n}) \in (\mathbb{R}^{d_G})^{\oplus n} = \mathbb{R}^{n d_G}$ and anchoring the localization flow at the product Lovász / $u_1$-wake channel $K_{u_1}^{\otimes n}$.

### 0.2 Exact Implication to $\Theta(C_7)$ (With Quantifiers)
- **Sufficient Direct-Sum & Discrete Fiber Condition:** Let $Y = X + N \sim q_{u_1}$ ($X \sim \mathrm{Unif}(I_n)$, $N \sim K_{u_1}^{\otimes n}$) and $Y_{\mathrm{Lov}} \sim \mathrm{Unif}(V(C_7)^n)$, with $P_t = \mathrm{Law}(t\Phi(Y) + B_t)$ and $Q_t = \mathrm{Law}(t\Phi(Y_{\mathrm{Lov}}) + B_t)$. If along cardinality-optimal $\{0,1\}$ independent sets $I_n^* \subseteq C_7^{\boxtimes n}$ there exist $0 \le t_1 < t_2 \le \infty$ and $c > 0$ independent of $n$ such that
  $$\liminf_{n \to \infty} \left[ \frac{1}{2n}\int_{t_1}^{t_2} \mathbb{E}_{P_t}\!\left[\|m_t^P(Z_t) - m_t^Q(Z_t)\|_2^2\right] dt - \frac{1}{n}\mathbb{E}_{Y \sim q_{u_1}}[\ln\psi_{u_1}(Y)] \right] \ge c > 0,$$
  then $\Theta(C_7) \le \vartheta_7 e^{-c} < \vartheta_7$. The untruncated sum $V_{\mathrm{wake}} + \Delta_{\mathrm{dec}} = \ln\vartheta_7 - \frac{1}{n}\ln|I_n|$ is exact-equivalent to $\Theta(C_7) < \vartheta_7$, whereas the truncated Fisher + fiber-KL form is **sufficient** (not proved equivalent, since Fisher mass could migrate in $t$ as $n \to \infty$).
- **Structural Resolution of Gaussian vs. Discrete Localization:** We prove rigorously why unanchored $X$-space 3rd-cumulant bounds fail in both directions, why $Y$-space relative Fisher captures $V_{\mathrm{wake}}$ identically (`0` on tight codes, pointwise $\ge 0$) yet leaves `92.9%` of `I_{367}`'s gap and `f_sharp`/`g_unip4` untouched, and why $\Delta_{\mathrm{dec}}$ cannot be extracted pointwise in $t$ or from continuous Gaussian 3rd cumulants (`I_3` has $\mathcal{T}_3(X \mid Y) \equiv 0$; `C5_2` and `C5_4_KF` MMSE curves cross), isolating **discrete fiber-KL** $-\frac{1}{n}\mathbb{E}_{q_{u_1}}[\ln\psi_{u_1}(Y)]$ as the mandatory anchor for $\Delta_{\mathrm{dec}}$.

### 0.3 Executive Verdict Table

| Claim ID | Rigor Label | Headline Finding |
|---|---|---|
| **`M113.T2.1`** | **`proved (written proof, independently reviewed)`** | **Direct-Sum Lovász Embeddings & Fourier-Channel Separation:** Edge-orthogonal $u_a \in \mathbb{R}^{d_G}$ ($d_{C_q}=3, d_{P_{13}}=7, d_{P_{17}}=9$) satisfies $u_a^\top e_1 = \sqrt{\vartheta_G/|V|}$ ($1/\sqrt{\vartheta_G}$ on $C_5, P_{13}, P_{17}$; $1/\sqrt{\vartheta(\overline{C_q})}$ on $C_7, C_9$). On $C_q$, centering removes mode $0$ while $K_{u_1}$ annihilates modes $\pm\frac{q-1}{2}$, forcing $\mathrm{off}_{C_0}(Y_{u_1}) \equiv 0$ identically for *every* code $I_n \subseteq V(C_q)^n$, whereas $d_{C_7}=5$ umbrella $v_a$ preserves active modes $\{\pm 1, \pm 2\}$ ($\mathrm{off}_{C_0}=0.003129$ on `I_10`). |
| **`M113.T2.2`** | **`proved (written proof, independently reviewed)`** | **Direct-Sum Gaussian I-MMSE, Eldan SDE, & Subspace-Repaired Loewner Riccati ODE:** $\ln|I_n| = \frac{1}{2}\int_0^\infty \mathbb{E}[\operatorname{Tr} C_t]\,dt$, $dC_t = \mathcal{T}_3(\mu_t)[dW_t] - C_t^2\,dt$, $V_0' = \sum_k (\mathcal{T}_3(\mu_0)[e_k])^2$, $M_0'' = 2C_0^3 - V_0'$. Mandatory rank deficiency ($\operatorname{rank} C_0 \le \min(n(d_G-1), |I_n|-1)$) is repaired on invariant $W = \operatorname{im}(C_0)$ via $(M_t^+)' = P_W + M_t^+ V_t M_t^+$ and $\ln|I_n| = \frac{1}{2}\ln\det_W(P_W + T C_0) - D_V(T) + R(T)$ with explicit exponential tail $R(T) \to 0$. |
| **`M113.T2.3`** | **`refuted`** | **Refutation of Unanchored $X$-SL & $t=0$ Third-Cumulant Bounds:** Tight codes `C5_2`, `C5_4_KF`, `P13_2`, `P17_2` (gap $= 0$) have $C_0 = C_{\mathrm{unif}}^{\oplus n}$ ($\mathrm{off}_{C_0}=0$) yet strictly larger $\|\mathcal{T}_3(0)\|_F^2/n$ (`0.0760–0.1267`) and $\int_0^\infty \operatorname{Tr}(V_t)/n\,dt$ (`0.3146–0.6141`) than `I_367` (`0.001226` and `0.213463`), while empirically $\|\mathcal{T}_3(0)\|_F^2/n$ decays `0.0557 -> 0.0322 -> 0.0072 -> 0.0012` along `I_10..I_367` ($t=0$ isotropy). |
| **`M113.T2.4`** | **`proved (written proof, independently reviewed)`** | **Lovász-Anchored $Y$-Space De Bruijn / Relative Fisher Identity:** $V_{\mathrm{wake}}(I_n) = \frac{1}{n}D_{\mathrm{KL}}(P_{Y_{u_1}}\|P_{Y_{\mathrm{Lov}}}) = \frac{1}{2n}\int_0^\infty \mathbb{E}_{P_t}[\|m_t^P - m_t^Q\|_2^2]\,dt \ge 0$ pointwise for all $t \ge 0$ (integrable since $D_{\mathrm{KL}} \le n\ln|V|$), vanishing identically $\forall t \ge 0$ iff $q_{u_1} \equiv \mathrm{Unif}$, tensor-invariant on $I_{10}^{\boxtimes L}$, and truncatable to any $[t_1, t_2]$. |
| **`M113.T2.5`** | **`proved (written proof, independently reviewed)`** | **Conditional $X \mid Y$ SL, Polchinski Chain Rule Equivalence, & Discrete Fiber-KL Anchor:** $\Delta_{\mathrm{dec}}(I_n) = c_G - \frac{1}{2n}\int_0^\infty \mathbb{E}[\operatorname{Tr} C_t(X\mid Y)]\,dt = c_G - \frac{1}{n}\sum_{k=1}^n H(X_k \mid Y, X_{<k}) = -\frac{1}{n}\mathbb{E}_{q_{u_1}}[\ln\psi_{u_1}(Y)] \ge 0$ (with $\psi_{u_1} = K_{u_1}^{\otimes n}\mathbf{1}_{I_n} > 0$ a.s.), vanishing identically on tight codes and tensor-invariant on $I_{10}^{\boxtimes L}$. |
| **`M113.T2.6`** | **`refuted`** | **Refutation of Pointwise $e(t) \ge 0$, `(H_iso)`, & Gaussian-Cumulant Bounds for $\Delta_{\mathrm{dec}}$:** On `I_3`, every posterior $P(X\mid Y=y)$ is a point mass or $(1/2,1/2)$ pair, forcing $\mathbb{E}[\|\mathcal{T}_3(X\mid Y)\|_F^2] = 0$ identically while $\Delta_{\mathrm{dec}} = 0.066684 > 0$ (vs `C5_2` `0.026694`, $\Delta_{\mathrm{dec}}=0$). Furthermore `C5_2` and `C5_4_KF` MMSE curves cross (`0.2656 < 0.3152` at $t=0$; `0.0378 > 0.0326` at $t=4$) before integrating to $c_5 = 0.266007$, and Polchinski steps cancel asymmetrically on `C5_2` (`0.532015` vs `0.0`). |
| **`M113.T2.7`** | **`conjecture`** | **Open `S1 <-> S6` Bridge:** Uniform all-$n$ lower bound on truncated $Y$-Fisher + discrete fiber-KL equivocation on optimal $\{0,1\}$ codes $I_n \subseteq C_7^{\boxtimes n}$ is sufficient for $\Theta(C_7) < \vartheta_7$ (untruncated sum equivalent to $\Theta(C_7) < \vartheta_7$). |

---

## 1. Part 1 — Direct-Sum Lovász Embeddings, I-MMSE, & Subspace-Repaired Eldan SL

### 1.1 Embeddings & Fourier-Channel Separation (`M113.T2.1`)
For any vertex-transitive graph $G$ with primal Lovász matrix $X_{\mathrm{LS}}(G)$ ($X_{\mathrm{LS}} \succeq 0$, $(X_{\mathrm{LS}})_{ab}=0$ on edges $a\sim b$, $\operatorname{Tr}(X_{\mathrm{LS}})=1$, $\mathbf{1}^\top X_{\mathrm{LS}}\mathbf{1} = \vartheta_G$), the Gram matrix $G_{\mathrm{primal}} := |V| X_{\mathrm{LS}}$ factors as $u_a^\top u_b$ with $u_a \in \mathbb{R}^{d_G}$:
- **Odd cycles $C_q$ ($d_{C_q} = 3$):** $u_a = \big(\cos\theta,\, \sin\theta\cos\frac{2\pi m a}{q},\, \sin\theta\sin\frac{2\pi m a}{q}\big)$ with $m = \frac{q-1}{2}$ and $\cos^2\theta = \frac{1}{1+2u_1(C_q)} = \frac{\vartheta(C_q)}{q} = \frac{1}{\vartheta(\overline{C_q})}$. Because $G_{\mathrm{primal}}$ is orthogonal on **edges** of $C_q$, $u_a^\top e_1 = \sqrt{\vartheta(C_q)/q}$ (`0.688442` on $C_7$, whereas the dual non-edge-orthogonal umbrella $v_a \in \mathbb{R}^{q-2}$ from $I + u_1(C_q)A_{C_q}$ has $d_{C_7}=5$ and $v_a^\top e_1 = 1/\sqrt{\vartheta(C_7)} = 0.549014$).
- **Paley graphs $P_p$ ($d_{P_{13}} = 7, d_{P_{17}} = 9$):** $G_{\mathrm{primal}} = I + u_1(P_p)\overline{A}_{P_p}$ has rank $\frac{p+1}{2}$ (`7` for $P_{13}$, `9` for $P_{17}$); since $P_p$ is self-complementary, $\frac{\vartheta(P_p)}{p} = \frac{1}{\sqrt{p}} = \frac{1}{\vartheta(P_p)}$, so $u_a^\top e_1 = p^{-1/4}$.
- **Channel Annihilation Proof (`C_q`, $d=3$ vs. $d=5$):** Under $Y = X + N$ ($N \sim K_{u_1}^{\otimes n}$), $K_{u_1}$ fixes Fourier mode $0$ (eigenvalue $1$) and **annihilates** modes $\pm\frac{q-1}{2}$ (eigenvalue $1 + 2u_1\cos(\pi(q-1)/q) = 0$). Since the non-constant coordinates of $u_a$ live purely in Fourier modes $\pm\frac{q-1}{2}$, $\mathbb{E}[u_{Y_i} \mid X] = \mathbb{E}[u_a] = e_1\cos\theta$ is constant independent of $X$. Centering removes mode $0$, forcing $\operatorname{Cov}(u_{Y_i}, u_{Y_j}) = 0$ ($\mathrm{off}_{C_0}(Y_{u_1}) \equiv 0$) for **every** code $I_n \subseteq V(C_q)^n$ (confirmed: `0.0` on `C5_2`, `I_3`, `I_10`, vs `0.003129` on `I_10` under $d=5$ $v_a$ whose modes $\{\pm 1, \pm 2\}$ survive $K_{u_1}$).

### 1.2 Exact I-MMSE, Eldan Covariance SDE, & Subspace-Repaired Loewner Riccati ODE (`M113.T2.2`)
For $\Phi(x) = (u_{x_1}, \dots, u_{x_n}) \in \mathbb{R}^{n d_G}$ ($\|\Phi(x)\|_2^2 = n$, injective since $u_a$ are distinct) and $Y_t = t\Phi(X) + B_t$ ($X \sim \mathrm{Unif}(I_n)$):
1. **I-MMSE & Exponential Tail:** $\ln |I_n| = \frac{1}{2}\int_0^\infty \mathbb{E}[\operatorname{Tr} C_t]\,dt$, where $\mathbb{E}[\operatorname{Tr} C_t] \le n|I_n|e^{-t\delta_{\min}^2/8}$ ($\delta_{\min}^2 = \min_{x \neq y}\|\Phi(x)-\Phi(y)\|_2^2$).
2. **Eldan SDE & $t \to 0$ Taylor Law:** $dC_t = \mathcal{T}_3(\mu_t)[dW_t] - C_t^2\,dt$, $M_t := \mathbb{E}[C_t]$, $V_t := \mathbb{E}[C_t^2] - M_t^2 \succeq 0$, $M_t' = -M_t^2 - V_t$. By Itô's rule on $C_t^2$, $V_0 = 0$, $V_0' = \sum_{k=1}^{n d_G}(\mathcal{T}_3(\mu_0)[e_k])^2 \succeq 0$, $\operatorname{Tr}(V_0') = \|\mathcal{T}_3(\mu_0)\|_F^2$, and $M_0'' = 2C_0^3 - V_0'$.
3. **Subspace-Repaired Loewner ODE & Gaussian-Deficit Identity:** Because $u_a^\top e_1$ is constant, $\ker(C_0)$ has dimension $\ge n$ and $\operatorname{rank}(C_0) \le \min(n(d_G - 1), |I_n| - 1)$ (`2` on `I_3`). Since $\mu_t \ll \mu_0$ with $\operatorname{supp}(\mu_t) = \operatorname{supp}(\mu_0)$ a.s. for all $t \ge 0$, the subspace $W := \operatorname{im}(C_0) = \operatorname{span}\{\Phi(x) - \mathbb{E}[\Phi(X)] : x \in I_n\}$ is **invariant** ($\operatorname{im}(C_t) = \operatorname{im}(M_t) = W$ a.s.), and $M_t|_W \succ 0$ obeys the Moore–Penrose ODE:
   $$(M_t^+)' = P_W + M_t^+ V_t M_t^+ \succeq P_W \implies M_t = \left(C_0^+ + t P_W + \int_0^t M_s^+ V_s M_s^+\,ds\right)^+ \preceq (C_0^+ + t P_W)^+.$$
   Setting $A_s := C_0^+ + s P_W$ and $B_s := \int_0^s M_r^+ V_r M_r^+\,dr \succeq 0$ gives for every $T > 0$ the exact identity:
   $$\ln |I_n| = \frac{1}{2}\ln\det_W(P_W + T C_0) - D_V(T) + R(T), \qquad D_V(T) := \frac{1}{2}\int_0^T \operatorname{Tr}\!\big(A_s^+ - (A_s + B_s)^+\big)\,ds \ge 0,$$
   with explicit exponential tail $R(T) := \frac{1}{2}\int_T^\infty \mathbb{E}[\operatorname{Tr} C_t]\,dt \le \frac{4n|I_n|}{\delta_{\min}^2}e^{-T\delta_{\min}^2/8} \to 0$.
   - **Verified (`2D` Gauss–Hermite on `I_3`):** `immse_gh = 1.09885323` vs `ln 3 = 1.09861229`; at $t=0.01$, $\|V_t - tV_0'\|_F/t^2 = 0.001784$, $\|M_t - (C_0+tM_0'+\frac{t^2}{2}M_0'')\|_F/t^3 = 0.002644$; at $T=10$, Loewner ODE rel err `2.94e-5`, $D_V(10) = 0.041974$, Gaussian-deficit identity err `7.61e-5`.

### 1.3 Direct-Sum SL Benchmarks & Refutation of Unanchored $X$-SL (`M113.T2.3`)

| Benchmark | $M$ | $n$ | $d_G$ | $\mathrm{rk}(C_0)$ | $\operatorname{Tr}(C_0)/n$ | $\mathrm{off}_{C_0}$ | $\|\mathcal{T}_3(0)\|_F^2/n$ | $\ln M$ | I-MMSE (MC) | $\int_0^\infty \operatorname{Tr}(V_t)/n\,dt$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_2` | `5` | `2` | `3` | `4` | `0.552786` | `0.0` | **`0.126687`** | `1.609438` | `1.602788` | **`0.317280`** |
| `C5_4_KF` | `25` | `4` | `3` | `8` | `0.552786` | `0.0` | **`0.076012`** | `3.218876` | `3.255565` | **`0.314616`** |
| `P13_2` | `13` | `2` | `7` | `12` | `0.722650` | `0.0` | **`0.115312`** | `2.564949` | `2.543903` | **`0.535290`** |
| `P17_2` | `17` | `2` | `9` | `16` | `0.757464` | `0.0` | **`0.101859`** | `2.833213` | `2.856216` | **`0.614130`** |
| `C9_3_I64` | `64` | `3` | `3` | `6` | `0.248401` | `0.0` | `0.001990` | `4.158883` | `4.117792` | `0.074866` |
| `C9_3_psi1` | `4` | `3` | `3` | `3` | `0.405154` | `0.181483` | `0.163182` | `1.386294` | `1.334994` | `0.194443` |
| `T_MDS` | `9` | `3` | `3` | `6` | `0.230940` | `0.0` | `0.003434` | `2.197225` | `2.187625` | `0.103270` |
| `C7_1_I3` | `3` | `1` | `3` | `2` | `0.230940` | `0.0` | `0.001145` | `1.098612` | `1.078712` | `0.073508` |
| `C7_2_I10` | `10` | `2` | `3` | `4` | `0.499488` | `0.007644` | `0.055747` | `2.302585` | `2.342217` | `0.267061` |
| `I10_sq` | `100` | `4` | `3` | `8` | `0.499488` | `0.015288` | **`0.055747`** | `4.605170` | `4.636030` | **`0.247737`** |
| `C7_3_I33` | `33` | `3` | `3` | `6` | `0.524139` | `0.033129` | `0.032232` | `3.496508` | `3.451551` | `0.239554` |
| `C7_4_I108` | `108` | `4` | `3` | `8` | `0.525820` | `0.008593` | `0.007219` | `4.682131` | `4.690184` | `0.225936` |
| `C7_5_I367` | `367` | `5` | `3` | `10` | `0.525895` | `0.000862` | **`0.001226`** | `5.905362` | `5.848559` | **`0.213463`** |

**Refutation (`M113.T2.3`):** Tight codes `C5_2`, `C5_4_KF`, `P13_2`, `P17_2` have zero capacity gap and exact $C_0 = C_{\mathrm{unif}}^{\oplus n}$, yet **strictly larger** $\|\mathcal{T}_3(0)\|_F^2/n$ (`0.0760–0.1267`) and $\int \operatorname{Tr}(V_t)/n\,dt$ (`0.3146–0.6141`) than `I_367` (`0.001226`, `0.213463`), while empirically $\|\mathcal{T}_3(0)\|_F^2/n$ decays `0.0557 -> 0.0322 -> 0.0072 -> 0.0012` along `I_10..I_367` ($t=0$ Fourier flattening). Thus unanchored $X$-SL 3rd-cumulants fail in both directions.

---

## 2. Part 2 — Lovász-Anchored Discrete $u_1$-Wake & Polchinski Coordinate Localization

### 2.1 $Y$-Space De Bruijn / Relative Fisher Information Identity (`M113.T2.4`)
Anchor the $u_1$-wake channel output $Y = X + N \sim q_{u_1}$ ($N \sim K_{u_1}^{\otimes n}$) against $Y_{\mathrm{Lov}} \sim \mathrm{Unif}(V(G)^n)$ under Direct-Sum Gaussian noise $Z_t = t\Phi(Y) + B_t$ ($P_t = \mathrm{Law}(Z_t)$, $Q_t = \mathrm{Law}(t\Phi(Y_{\mathrm{Lov}}) + B_t)$). Applying De Bruijn's identity in variance $\tau = 1/t$ with Tweedie's score $\nabla\ln p_\tau = t(m_t^P - \tilde{z})$ gives:
$$V_{\mathrm{wake}}(I_n) = \frac{1}{n}D_{\mathrm{KL}}(P_{Y_{u_1}} \| P_{Y_{\mathrm{Lov}}}) = \frac{1}{2n}\int_0^\infty \mathbb{E}_{P_t}\!\left[\big\|m_t^P(Z_t) - m_t^Q(Z_t)\big\|_2^2\right]\,dt \ge 0.$$
- **Proved Properties:** (i) Integrable since $D_{\mathrm{KL}}(P_{Y_{u_1}} \| P_{Y_{\mathrm{Lov}}}) \le n\ln|V| < \infty$; (ii) **pointwise nonnegative** $\forall t \ge 0$ (repairing the non-sign-definite $M_t^{-1}$ comparison); (iii) vanishes identically $\forall t \ge 0$ **iff** $q_{u_1} \equiv \mathrm{Unif}$ (all tight codes `C5_2`, `C5_4_KF`, `P13_2`, `P17_2`); (iv) exact tensor-invariant on $I_{10}^{\boxtimes L}$; (v) truncatable to any $[t_1, t_2] \subset [0,\infty)$.
- **Empirical Measurements & Limitations:**
  - `C5_2` (`U5`): `V_wake = 0.0`, `fisher_int = 0.0`.
  - `I_3`: `V_wake = 0.033965`, `fisher_int = 0.034176` (`U7`) / `0.037165` (`V7`); `I_10`: `V_wake = 0.012064`, `fisher_int = 0.011698` (`U7`) / `0.011928` (`V7`).
  - `f_sharp` (`n=2..4`): `V_wake` decays `0.000367 -> 0.000057 -> 0.000010` (`< 2e-5`); `g_unip4`: `max|psi - 1| = 0.0` (`V_wake = 0`); `I_367`: $V_{\mathrm{wake}} = 0.001288$ (`7.1%` of gap `0.018190`); `T_MDS`: `V_wake = 0.198088`, `Delta_dec = 0.268766`.

### 2.2 Conditional $X \mid Y$ SL, Polchinski Chain Rule, Crossing Refutation, & Discrete Fiber-KL (`M113.T2.5` & `M113.T2.6`)
1. **Integral Equivalence & Discrete Fiber-KL Anchor (`M113.T2.5`, `proved`):**
   $$\Delta_{\mathrm{dec}}(I_n) = c_G - \frac{1}{2n}\int_0^\infty \mathbb{E}\big[\operatorname{Tr} C_t(X \mid Y)\big]\,dt = c_G - \frac{1}{n}\sum_{k=1}^n H(X_k \mid Y, X_{<k}) = -\frac{1}{n}\mathbb{E}_{Y \sim q_{u_1}}\!\left[\ln\psi_{u_1}(Y)\right] \ge 0,$$
   with unnormalized $\psi_{u_1} = K_{u_1}^{\otimes n}\mathbf{1}_{I_n}$ ($\psi_{u_1}(Y) > 0$ $q_{u_1}$-a.s., and $K_{u_1}^2 \preceq (1 + d_{\mathrm{wake}}u_1)K_{u_1}$ guaranteeing $\Delta_{\mathrm{dec}} \ge 0$). Vanishes identically (`0.0`) on `C5_2`, `C5_4_KF`, `P13_2`, `P17_2`; exact tensor-invariant on `I10` vs `I10_sq` (`V_wake = 0.012064, Delta_dec = 0.035906`); carries `92.9%` (`0.016901`) of `I_367`'s gap (`0.026016` on `d6_1109`).
2. **Exact Refutations (`M113.T2.6`, `refuted`):**
   - *No Gaussian 3rd-Cumulant Bound for $\Delta_{\mathrm{dec}}$:* On `I_3 = {0,2,4}`, $Y \in \{0,2,4,5,6\}$ give 1-pt posteriors and $Y \in \{1,3\}$ give balanced $(1/2,1/2)$ pairs, so $\mathbb{E}[\|\mathcal{T}_3(X \mid Y)\|_F^2] = 0.0$ identically while $\Delta_{\mathrm{dec}} = 0.066684 > 0$, whereas `C5_2` has $\mathbb{E}[\|\mathcal{T}_3(X \mid Y)\|_F^2]/n = 0.026694 > 0$ with $\Delta_{\mathrm{dec}} = 0.0$.
   - *MMSE Curve Crossing (Refutes pointwise $e(t) \ge 0$ & `(H_iso)`):* Evaluating $\frac{1}{n}\mathbb{E}[\operatorname{Tr} C_t(X \mid Y)]$ at $t \in [0, 0.25, 0.5, 1, 2, 4, 8, 16]$ gives `[0.2656, 0.2252, 0.1959, 0.1500, 0.0916, 0.0378, 0.0066, 0.0003]` on `C5_2` vs `[0.3152, 0.2623, 0.2210, 0.1590, 0.0892, 0.0326, 0.0053, 0.0003]` on `C5_4_KF`. The curves genuinely cross between $t=1$ and $t=2$ while both integrate to $c_5 = 0.266007$.
   - *Polchinski Asymmetric Cancellation:* On `C5_2`, $H(X_1 \mid Y) = 0.532015 > c_5 = 0.266007 > H(X_2 \mid Y, X_1) = 0.0$ (mean `0.266007`), vs `I_10` `[0.474802, 0.072926]` and `I_33` `[0.582747, 0.181555, 0.077345]`.

---

## 3. Full §5.1 A3 Calibration Gauntlet (`PASS` — `check_track2_directsum_sl_wake.py`)

| Control | Reference | Track 2 Verified Result | Status |
|---|---|---|---|
| `selftest`, `K_1..K_6_bar` | `calibration_suite.py` | `selftest = PASS`; `K_m_bar = 1.0..6.0` | **PASS** |
| `P_6`, `H_8`, `W32.3`, `G_27` | `vt=3, <=3.301694`, `rk=7, vt=9` | `P_6=3.0`, `H_8=3.30169438`, `W32.3` (`3.28->2.134146`), `G_27 rk=7, vt=9.0` | **PASS** |
| `C_5^2`, `C_5^4_KF`, `C5_tree5/7/9`, `d=20` | `M=5, 25, 50, 250, 1250`, `mu>1` | `C5_2, C5_4_KF`: `gap=V_wake=Delta_dec=0.0`; trees `O(1/d): 0.0149->0.0106->0.0083`; `d20 mu=3.3286` | **PASS (exact)** |
| Paley `P_13^2`, `P_17^2` | $\alpha=3$, $\vartheta=\sqrt{p}$ | `alpha(P_13)=alpha(P_17)=3`; `V_wake = Delta_dec = 0.0`, `max|psi-1|=0.0` | **PASS (exact)** |
| `C_9^{\boxtimes 3}` (`729v`) | Sparse `I_64` + 4-pt `psi=1` | `I_64`: `V_wake=0.0289, Delta_dec=0.0573`; 4-pt `psi^(9)(0)=1.0` | **PASS (exact)** |
| `C_7^{1..6}` (`I_3..I_367, d6_1109`) | Lean 4 `0`-conflict sets | All `0`-conflict verified; `I_367`: `V_wake=0.001288` (`7.1%`) + `Delta_dec=0.016901` (`92.9%`) | **PASS (exact)** |

---

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin/checks/check_track2_directsum_sl_wake.py
```
