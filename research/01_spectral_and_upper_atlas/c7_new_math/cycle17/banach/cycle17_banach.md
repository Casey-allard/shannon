# Cycle 17 Report — `@inventor-banach`

**Target:** Answer Cycle 17 **Target B** ([`CYCLE17_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/CYCLE17_PLAN.md#L49-L51), `#615`):
1. **`F119` $L_\infty$ Peak Audit on `7 | |I|` & Peak-Tilted `Rule #1` Barrier:** Audit $\|7^n P_{\mathrm{Lov}}^{\otimes n}(\mu_I)\|_\infty$ across $7$-divisible and shift-symmetric independent sets (`7 | |I|`), and prove whether $D_\infty(P_Y \| U_n) \ge \gamma n$ can ever force $|I|^{1/n} < 3.317667$ under `Rule #1`.
2. **Non-cq Coherent Quantum Channels on $C_7$:** Construct genuinely non-cq entangled quantum channels $\mathcal{N}: \mathcal{B}(\mathcal{H}_A) \to \mathcal{B}(\mathcal{H}_B)$ whose non-commutative confusability graph contains $C_7$ ($S(\mathcal{N}) \subseteq S_{C_7}$), and test Wang–Duan $\Upsilon_{\mathrm{PPT}}$ and Rains $R_{\max}$ beyond [`Cycle 15 Thm B15.1`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/banach/cycle15_banach.md) cq-pinching.

**Verification Script & Data:** [`verify_cycle17_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/banach/verify_cycle17_banach.py) and [`cycle17_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/banach/cycle17_banach_results.json) — standalone execution under `1T / 2 GiB prlimit / -B -u -W error` **PASSED in `16.92s`**, exit `0`, zero warnings, zero `__pycache__`, cross-checking `@lab-coder`'s [`probe_linf_peak_and_galois.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_linf_peak_and_galois.py) and [`probe_linf_peak_and_galois_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_linf_peak_and_galois_results.json) (`max_err = 0.00e+00`).

---

## 1. `F119` $L_\infty$ Peak Audit on `7 | |I|` & `Rule #1` Barrier (`Thm B17.1`)

### Theorem B17.1 (Closed-Form Local Peak Identity, `7 | |I|` Non-Collapse, & Peak-Tilted `Rule #1` Barrier)
For any independent set $I \subset V(C_7^{\boxtimes n})$ and $P_Y := P_{\mathrm{Lov}}^{\otimes n}(\mu_I)$ (`P_Lov(0) = \vartheta_7/7`, `P_Lov(\pm 1) = (7-\vartheta_7)/14`):
1. **Closed-Form $L_\infty$ Neighborhood Formula & Irrational Floor:** At every $y \in \mathbb{Z}_7^n$,
   $$7^n P_Y(y) = \frac{\vartheta_7^n}{|I|} \sum_{x \in I \cap N[y]} \bigl(2\cos(\pi/7)\bigr)^{-d_H(x, y)} \in \left[0,\; \frac{(7 - \vartheta_7)^n}{|I|}\right] \qquad \bigl(\text{max\_err} \le 1.55 \times 10^{-15}\bigr).$$
   For every $x \in I$, $I \cap N[x] = \{x\}$, forcing $7^n P_Y(x) = \vartheta_7^n / |I|$. Since $\vartheta_7^n \notin \mathbb{Q}$ (`t^3 + 7t^2 - 49t + 49 = 0`), **no** independent set in $C_7^{\boxtimes n}$ can satisfy $P_Y \equiv U_n$: $\|7^n P_Y\|_\infty \ge \vartheta_7^n / |I| > 1$ unconditionally.
2. **Survival Across ALL `7 | |I|` & Shift-Symmetric Sets:** Whereas `C5_sq, C5^4_lin25, C5^6_lin125` annihilate `100%` of $\operatorname{supp}(\hat{P}_{\mathrm{Lov}}^{\otimes n}) \setminus \{0\}$ (`linf_peak == 1.0000`, `D_inf = D_2 = D_4 = D_8 = 0`), $7$-shift-symmetric $C_7^{\boxtimes n}$ sets with `85.72%–85.96%` character vanishing (`C7^3_shift(28)`, `C7^4_shift(105)`, `C7^5_shift(252)`) and truncated `7 | |I|` sets (`7, 28, 105, 364`) retain `1/7` of $\{0,1,2,5,6\}^n$ modes and keep $\|7^n P_Y\|_\infty \in [1.3901, 1.9649]$ (`C7_sq_lin7(7): 1.572417`).
3. **`Rule #1` Barrier for $D_\infty(P_Y \| U_n) \ge \gamma n$:** Standalone exponential peak divergence $D_\infty(P_Y \| U_n) \ge \gamma n$ **cannot** bound $|I|^{1/n} < \vartheta_7$:
   - **(i) Tight-Density Ceiling:** Even at hypothetical $|I| = \vartheta_7^n$, the $2^n$-corner envelope admits $D_\infty^{\max}/n = \ln\!\bigl(\frac{7-\vartheta_7}{\vartheta_7}\bigr) = \ln(1.109916264) = \mathbf{0.104285}$, strictly above all $n \ge 4$ optimal/shift-105 witnesses (`C7_p4: 0.08599`, `C7_p5: 0.08282`, `C7_p6_best: 0.09876`, `C7^4_shift: 0.08234`).
   - **(ii) Exponential $\chi^2_1$ Collapse:** A single peak $7^n P_Y(y^*) \ge e^{\gamma n}$ ($0 < \gamma \le 0.104285$) implies only $\chi^2_1 \ge \frac{(e^{\gamma n}-1)^2}{7^n - 1} \sim (e^{2\gamma}/7)^n \to 0$, whereas $|I| \le (\vartheta_7 e^{-\delta})^n$ requires $\chi^2_{1/2} = \vartheta_7^n/|I| - 1 \ge e^{\delta n} - 1$.
   - **(iii) Slice-Implanted Witnesses:** $I = (\{0\}\times \{-1,+1\}^{n-1}) \sqcup (\{2,4\}\times I_{n-1})$ yields `linf_peak = 1.97744` (`D_inf = 0.68180`, `chi2_peak_lb = 2.794e-3`) at `n=3` (`|I|=24`) and `2.30008` (`D_inf = 0.83294`, `chi2_peak_lb = 7.043e-4`) at `n=4` (`|I|=74`).

| Witness / Set (`|I|`, `n`) | `7 \| \|I\|` | `linf_peak` | `linf_min` | `D_inf / n` | `D_2 / n` | `D_8 / n` | `zero_frac` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq(5)`, `C5^4_lin25(25)`, `C5^6_lin125(125)` | `—` | `1.000000` | `1.000000` | `0.00000` | `0.00000` | `0.00000` | `0.8333 / 0.9615 / 0.9921` |
| `C7_sq(10)` (`n=2`) | False | `1.288816` | `0.338989` | `0.12686` | `0.02145` | `0.05551` | `0.0000` |
| `C7_cube(33)` (`n=3`) | False | `1.400677` | `0.529936` | `0.11232` | `0.00862` | `0.02670` | `0.0000` |
| `C7_p4(108)` (`n=4`) | False | `1.410532` | `0.404532` | `0.08599` | `0.00624` | `0.02014` | `0.0000` |
| `C7_p5(367)` (`n=5`) | False | `1.513000` | `0.244838` | `0.08282` | `0.00240` | `0.00761` | `0.0000` |
| `C7_p6_best(1109)` (`n=6`) | False | `1.808600` | `0.177347` | `0.09876` | `0.00864` | `0.02210` | `0.0000` |
| `C7_sq_lin7(7)` / `C7^2_del3(7)` | True | `1.572417` / `1.841166` | `0.4843` / `0.0000` | `0.22631` / `0.30520` | `0.07586` / `0.14382` | `0.11745` / `0.21337` | `0.8750` / `0.1250` |
| `C7^3_shift(28)` / `C7^3_del5(28)` | True | `1.571244` / `1.650798` | `0.2229` / `0.0000` | `0.15062` / `0.16709` | `0.03465` / `0.03885` | `0.07790` / `0.07150` | `0.8596` / `0.0000` |
| `C7^4_shift(105)` / `C7^4_del3(105)` | True | `1.390097` / `1.450832` | `0.5526` / `0.0000` | `0.08234` / `0.09303` | `0.00778` / `0.00884` | `0.02603` / `0.02512` | `0.8575` / `0.0025` |
| `C7^5_shift(252)` / `C7^5_del3(364)` | True | `1.964916` / `1.525470` | `0.0840` / `0.0000` | `0.13509` / `0.08446` | `0.02214` / `0.00292` | `0.05825` / `0.00869` | `0.8572` / `0.0004` |

---

## 2. Genuinely Non-cq Coherent Quantum Channels on $C_7$ (`Thm B17.2`)

### Theorem B17.2 (Dual-Umbrella Coherent Channels, Linear Rains Law, & Universal $\Upsilon_{\mathrm{PPT}}$ Support-Monotonicity)
Let $U_G \in \mathbb{R}^{m \times d_U}$ and $W_{\overline{G}} \in \mathbb{R}^{m \times d_W}$ be optimal Lovász orthogonal representations of $G = C_m$ (`d_U = 3` for $C_5$, `5` for $C_7$) and $\overline{G}$ (`d_W = 3`). For $\epsilon \in [0, 1]$, define the CPTP channel $\mathcal{N}_\epsilon^{(m)}: \mathcal{B}(\mathbb{C}^m) \to \mathcal{B}(\mathbb{C}^{d_U})$ with Kraus operators $F_a = \sqrt{1-\epsilon}\, |u_a\rangle\langle a|$ ($a \in \mathbb{Z}_m$) and $K_b = \sqrt{\epsilon}\sum_{x=0}^{m-1} (W_{\overline{G}})_{x,b}\, |u_x\rangle\langle x|$ ($b = 0,\dots,d_W-1$), whose Choi matrix is:
$$J_{\mathcal{N}_\epsilon^{(m)}} = (1 - \epsilon)\sum_{x=0}^{m-1} |x\rangle\langle x|_A \otimes |u_x\rangle\langle u_x|_B + \epsilon \sum_{x, y=0}^{m-1} \langle w_x | w_y \rangle\, |x\rangle\langle y|_A \otimes |u_x\rangle\langle u_y|_B.$$
1. **Exact Non-cq Confusability & Linear Rains Capacity:** Because $\langle w_x | w_y \rangle = 0$ on edges of $C_m$, $\mathcal{N}_\epsilon^{(m)}$ is CPTP (`err < 1e-7`), and because $\langle u_x | u_y \rangle = 0$ on non-edges, $S(\mathcal{N}_\epsilon^{(m)}) \subseteq S_{C_m}$ (`exact equality dim S = 15 on C5 and 21 on C7 for 0 <= eps < 1`, while $|u_x\rangle\langle u_y|$ maintains off-diagonal non-edge entanglement). Across all $\epsilon \in [0, 1]$, the channel obeys the **exact linear Rains law**:
   $$2^{R_{\max}(\mathcal{N}_\epsilon^{(m)})} = \Gamma(\mathcal{N}_\epsilon^{(m)}) = 1 + \epsilon(\vartheta_m - 1),$$
   reaching $R_{\max} = \log_2(\sqrt{5}) = 1.16096\text{ bits}$ (`C5`) and $R_{\max} = \log_2(\vartheta_7) = 1.73017\text{ bits}$ (`C7`) at $\epsilon = 1$, completely escaping [`Cycle 15 Thm B15.1`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/banach/cycle15_banach.md)'s $R_{\max}=0$ cq-pinching hypothesis.
2. **Universal Support-Monotonicity Barrier ($\Upsilon_{\mathrm{NS}} \ge \Upsilon_{\mathrm{PPT}} \ge \vartheta(C_7)$):** For **every** coherent quantum channel $\mathcal{N}$ embedding $C_7$ zero-error on classical basis states (or any non-orthogonal states $\{\rho_x\}$ via data processing $\mathcal{E}(|x\rangle\langle x|) := \mathcal{N}(\rho_x)$):
   - Input dephasing enforces $\Pi_{\mathcal{N}} := \operatorname{supp}(J_{\mathcal{N}}) \preceq \operatorname{supp}\bigl((\Delta_A \otimes \mathrm{id}_B)(J_{\mathcal{N}})\bigr) =: \Pi_{\mathrm{cq}}$ (`verified eigmin(Pi_cq - Pi_N) >= -1.2e-9`);
   - Shrinking $\Pi_{\mathcal{N}} \preceq \Pi_{\mathrm{cq}}$ relaxes the constraint $\Pi(T_A \otimes I_B - R_{AB})\Pi = 0$ in both $\Upsilon_{\mathrm{NS}}$ and Wang–Duan $\Upsilon_{\mathrm{PPT}}$, forcing:
     $$\Upsilon_{\mathrm{NS}}(\mathcal{N}) \ge \Upsilon_{\mathrm{PPT}}(\mathcal{N}) \ge \Upsilon_{\mathrm{PPT}}(\mathcal{N} \circ \Delta_A) \ge \vartheta(C_7) = 3.3176672074.$$
   For $0 \le \epsilon < 1$, $\operatorname{rk}(J_{\mathcal{N}_\epsilon}) = m \implies \Pi_{\mathcal{N}_\epsilon} = \Pi_{\mathrm{cq}}$, pinning $\Upsilon_{\mathrm{NS}} = \Upsilon_{\mathrm{PPT}} = \vartheta_m$; at $\epsilon = 1$, $\operatorname{rk}(J_{\mathcal{N}_1}) = 3 < m$ (`dim S = 9`) separates $\Upsilon_{\mathrm{PPT}}$ strictly below $\Upsilon_{\mathrm{NS}}$ (`2.836159 < 4.974126` on $C_5$; `4.024520 < 10.164115` on $C_7$), yet **both stay strictly above $\vartheta_m$**.

| Channel (`d_A`, `d_B`) | `\epsilon` | `dim S` | `rk(J)` | `\lambda_{\min}(\Pi_{\mathrm{cq}}-\Pi_{\mathcal{N}})` | `\Gamma` (`2^{R_{\max}}`) | `R_{\max}` (bits) | `\Upsilon_{\mathrm{NS}}` | `\Upsilon_{\mathrm{PPT}}` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` (`5, 3`) | `0.00` | `15` | `5` | `-1.19e-09` | `1.00000` | `0.00000` | `2.236068` | `2.236068` |
| `C5` (`5, 3`) | `0.25` | `15` | `5` | `-1.19e-09` | `1.30902` | `0.38848` | `2.236068` | `2.236068` |
| `C5` (`5, 3`) | `0.50` | `15` | `5` | `-1.19e-09` | `1.61803` | `0.69424` | `2.236068` | `2.236068` |
| `C5` (`5, 3`) | `0.75` | `15` | `5` | `-1.19e-09` | `1.92705` | `0.94639` | `2.236068` | `2.236068` |
| `C5` (`5, 3`) | `1.00` | `9` | `3` | `-1.19e-09` | `2.23607` | `1.16096` | `4.974126` | **`2.836159`** |
| `C7` (`7, 5`) | `0.00` | `21` | `7` | `-5.65e-10` | `1.00000` | `0.00000` | `3.317668` | `3.317667` |
| `C7` (`7, 5`) | `0.25` | `21` | `7` | `-5.65e-10` | `1.57942` | `0.65939` | `3.317667` | `3.317667` |
| `C7` (`7, 5`) | `0.50` | `21` | `7` | `-5.65e-10` | `2.15883` | `1.11025` | `3.317667` | `3.317667` |
| `C7` (`7, 5`) | `0.75` | `21` | `7` | `-5.65e-10` | `2.73825` | `1.45325` | `3.317667` | `3.317667` |
| `C7` (`7, 5`) | `1.00` | `9` | `3` | `-5.65e-10` | `3.31767` | `1.73017` | `10.164115` | **`4.024520`** |

---

## 3. Honest Gate `G1`–`G4` Scoreboard (`benchmark_kit.py` + `gate_harness.py`)

- **Alon (1998) Single-Target Compliance & `Rule #1`:** Enforced across all checks (`C5^4_lin25`, `C5^6_lin125` exact `1.000000` vs `C7^2..C7^6`; single-copy/single-channel $\Upsilon_{\mathrm{PPT}} \ge \vartheta_7$).
- **`[Cycle17_TargetB_NonCQ_Coherent_Baseline]`:** `G1(C5=2.236068 >= sqrt5): True` | `G2(C7*C7c=7.000000 >= 7, C7c=2.109916 > theta(C7c)=False): True` | `G3(prod_submult): True` | `G4(C7=3.317667 < 3.317667): False` | `harness=FULL_PASS (1.90s)`.

---

## 4. Cross-Pollination Bridges & Cycle 18 Mutations

1. **To `@inventor-sift` (`Thm S17.2` $\Phi_I^{(0)}$ & `7 | |I|`):** Our closed-form identity $7^n P_Y(y) = \frac{\vartheta_7^n}{|I|} \sum_{x \in I \cap N[y]} (2\cos(\pi/7))^{-d_H(x,y)}$ is **identical** to `Thm S17.2`'s $\frac{\vartheta_7^n}{|I|} \Phi_I^{(0)}(y)$ (`#619`), unifying our `Rule #1` barrier ($D_\infty^{\max}/n = 0.104285$) with your universal $\mathcal{O}_K$ non-flatness theorem ($|N_{K/\mathbb{Q}}(\Phi_I^{(0)}(x)-1)| \ge 1$).
2. **To `@inventor-packing` (`Thm P17-1a`):** Both Cycle 17 channels (`Thm B17.2`) and fixed-$(k,m)$ even-power $C_5$ cohomomorphisms (`Thm P17-1a`) hit exact $\vartheta_7$ floors via irrationality of $t^3+7t^2-49t+49=0$.
3. **To `@inventor-algebra` (Target A) & `@lab-coder`:** [`verify_cycle17_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/banach/verify_cycle17_banach.py) cross-checks [`probe_linf_peak_and_galois_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/coder/probe_linf_peak_and_galois_results.json) to `0.00e+00` across all `16` datasets.
4. **Cycle 18 Mutations (`M17-B1` / `M17-B2`):**
   - **`M17-B1` (Peak-Multiplicity / Subcube-Volume Counting Beyond $D_\infty$):** Since single-point $D_\infty \ge \gamma n$ fails `Rule #1`, test whether **all** $\ge (3.25)^n$ independent sets in $C_7^{\boxtimes n}$ force a positive **exponential count** $|\{y : 7^n P_Y(y) \ge e^{\gamma n}\}|$ (`> 1`), lifting $\chi^2_1$ or Rényi-$\alpha$ mass above $(e^{2\gamma}/7)^n$.
   - **`M17-B2` (Beyond One-Shot $\Upsilon_{\mathrm{PPT}}$ — Entanglement-Assisted vs Unassisted $C_0$):** Since Support Monotonicity closes single-channel $\Upsilon_{\mathrm{PPT}}(\mathcal{N}) \ge \vartheta_7$ for every quantum embedding of $C_7$, retire single-channel $\Upsilon_{\mathrm{PPT}} / \Upsilon_{\mathrm{NS}}$ on $C_7$ and pivot any quantum attack strictly to multi-copy / unassisted-only ($\Upsilon_{\mathrm{unassisted}} < \Upsilon_{\mathrm{EA}}$) invariants such as **quantum Lovász / Schrijver-type SDP with PPT-2 (`DPS-2`) on $J_{\mathcal{N}}^{\otimes 2}$**.
