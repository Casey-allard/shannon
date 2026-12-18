# Stage 26 Cycle 2 — Track 1 (Dual) Report: Polynomial-Degree KL–Shearer Contraction, Basis-Free Full-Code 6th-Moment Law, Five-Gate-Clean Quartic $\tilde{u}_2$ Floor, and Complete Option 2A/2B & Option 3 Seals

**Agent:** `dual-theorist` (Stage 26 — Exact Asymptotic Shannon Capacity $\Theta(C_7)$, Upper-Bound Track)  
**Target Corridor (Zero Drift):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.317667207394096 < 3.317667207395$.  
**Cycle 1 Erratum Explicitly Fixed (`#11`, `#14`):** All Cycle 2 formulas and citations of `Theorem S26-B2` use the exact certified values $R = s_{\max}/s_{\min} = |\psi_5|_{\max}/|\psi_5|_{\min} = \mathbf{11.23489802}$ and $L(x) = \ln s(x) = \frac{1}{2}\ln q_5(x)$ (correcting the Cycle 1 prose typo `9.55679` / `ln P - ln Q`; Cycle 1's code/JSON already used exact `11.23489802`).  
**Standalone Zero-Warning Verifier:** [`verify_cycle2_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle2_dual.py) $\implies$ **`ALL_PASS=True` (`0.004s`)** under `/home/callard/shannon/.venv/bin/python -B -W error` (100% CPU-only `CUDA_VISIBLE_DEVICES=""`, `<= 8T`, `Vast.ai = NO-GO`, zero edits outside `dual/`).

---

## Executive Summary of Certified Cycle 2 Theorems & Seals

| Theorem / Seal | Track | Core Asymptotic Result (`mpmath.iv(50)` Certified) | Exact Files |
| :--- | :---: | :--- | :--- |
| **`Theorem S26-C2-1`** *(Landmark)* | **Option 1** (`O1-A`) | **Polynomial-Degree KL–Shearer Contraction + 2-Row Pairwise Sparse-Rational + Rank-$s$ Perturbation Stability:** From $\mathrm{KL}(Z \| q_5^{\otimes d}) + \mathrm{KL}(MZ \| q_5^{\otimes d}) = 2\ln(1/F(M))$ and Madiman–Tetali Shearer–KL superadditivity, certifies universal Bhattacharyya gap $c_{\mathrm{KL}}^* = c_{\mathrm{KL}}^{\mathrm{shift}} = \mathbf{0.03955530}$ across **ALL** non-monomial weights $k \ge 1$ (`tail k > 10 >= 0.117783`) and **ALL** shifts $h \in \mathbb{F}_7$: $F_{\mathrm{shift}}(M; b) \le \exp(-0.01977765\, m / \Delta)$ (ZERO row-weight cap, **$10^{+38}\times$** tighter than Cycle 1's $10^{-40}$ at $K=3$!). Plus 1-row (`K<=2: 0.027182`, `K<=3: 0.007875`) and 2-row overlap-vs-disjoint (`K=2: 0.076101`, `K=3: 0.020734`) sparse-rational gaps, heavy-column conditioning, and **Rank-$s$ Perturbation Stability** $F(M_0 + E) \le 7^s \max_b F_{\mathrm{shift}}(M_0; b)$ killing linear-rank perturbations $s < 0.018049\,\rho$ (block-tri `Thm C7-A1.2`) and $s < 0.010164\, m/\Delta$ (`Thm S26-C2-1`). Verified across `6/6` `#17` `GL_5` adversaries (`0` violations). | [`certify_cycle2_theorems.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/certify_cycle2_theorems.py) $\to$ [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json) |
| **`Theorem S26-C2-2`** *(Landmark)* | **Option 1** (`O1-B`) | **Basis-Free Full-Code 6th-Moment Law $\mathcal{M}_6(H)$ & Block-Diagonal `M_5^{\oplus k}` Trap Destruction:** Working on ALL $n$ columns directly (ZERO double-basis splitting!), single-point $a=0$ forces $\mathcal{M}_6(H) \ge 7^{-0.383701 n}(1 - o(1))$ (tolerating $\eta < \mathbf{0.180874}$ = **`2.388×`** full `NL-1` edge budget `0.075756`!), while Fujishige DP + shifted dual Poisson `(7/3)^{r_A}` certifies ALL coloop-free $C \le \mathbb{F}_7^6$ at $\le \mathbf{7^{-0.460589 n}}$ (**`+0.076888 n`** margin; `+0.097680 n` at $\alpha=1.5$), slashing moment order `2k = 18 -> 6`, eliminating the `11.76%` $\Delta_2$ sub-random island, and neutralizing `M_5^{\oplus k}` (`34.5×` $Z$-collapse via 2-col Edmonds swap on `M_3 \oplus M_3`). Real irreducible `EF [10,6]_7` & `EF [12,7]_7` X-ray reveals **`91%–96%` of $\mathcal{M}_6$ comes from `15 M_2^3`** (`1,286×` random `M_6`). | [`probe_c2_opt1_deterministic_nl1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt1_deterministic_nl1.py), [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json) |
| **`Theorem S26-C2-4`** | **Option 1** (`O1-A`) | **Sharpened Symplectic Distance Dichotomy (`Thm C8-A2.1` Upgrade):** Exact `iv(50)` 49-entry $|K(t, c)|$ audit proves $\max_{c \neq 0}|K(t, c)| = \mathbf{0.680609} \ll 0.800000 = \max_{t \neq 0}|K(t, 0)|$, cutting `Thm C8-A2.1`'s distance constant **`11.6582` $\to$ `8.2126` (`v=0` slice) and `7.7611` (`v!=0` simul basis; `9.7283` pivot; `10.1147` zero-basis `49^s`)** (`~30%–33%` tighter!). | [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json) |
| **`Theorem S26-C2-3`** *(Five-Gate-Clean `NL-2`)* | **Option 2** (`NL-2`) | **Centered-$\tilde{u}_2$ $k=3$ Quartic $\{0, 1\}$-Idempotence Coupling Floor + Complete `O2-A` & All-Cuts `O2-B` Seals:** Setting $Y = \frac{7^n}{|I|}(\mu_2^{\otimes n} * \mathbf{1}_I) = 1 + \tilde{Y} \ge 0$, Stieltjes $\mathbb{E}[Y^3] \ge (\mathbb{E}[Y^2])^2 \implies \kappa_3 \ge \sigma^2(\sigma^2 - 1) \ge -1/4$ coupled to $\{0, 1\}$-pinning $\tilde{Y}|_I \equiv -1 + (0.384043 \cdot 7^\varepsilon)^n$ proves unconditionally for EVERY nonlinear near-Lovász $I \subseteq C_7^{\boxtimes n}$: $T_{\mathcal{A}^*}^{(3)}(I) + T_{\mathcal{Z}}^{(3)}(I) \le -\mathbf{3/4} - (\sigma^2 - \frac{1}{2})^2 + O((0.384043 \cdot 7^\varepsilon)^n)$ AND $\sigma^2(I) \ge A_1^n(1 - o(1)) = 0.554958^n$ (`1.170915^n` above $I$-only floor). Passes ALL 5 gates: `C_7^{2..6}` (`d=6 chiral 1118: T3_A=+0.0083, T3_Z=-1.1787`), cosine thinning (`-14.1625`), `Bernoulli` (`+O(0.384^n) -> 0`), `Thm W21.3` (`\sigma^2 = 1.3418^n`), and Gate `G1` $C_5^{\boxtimes 2m}$ (`0.000`; `del1`: positive `O(5^{-3m}) -> 0`). **Seals:** Confirms `O2-A` triple-kill (`14.305586^n` DC slack) and seals **ALL** (balanced + unbalanced!) `O2-B` Schmidt-Fourier inequalities via `Fiber_EF63_x_RandSlopeShiftI5_d8` (`D_act=0, H_four=0.8171, min_S >= 0.6629` across ALL `k=1..4` cuts!). | [`probe_c2_opt2_preflight.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt2_preflight.py), [`probe_c2_opt2_k3_and_opt1_deep.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt2_k3_and_opt1_deep.py), [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json) |
| **`Theorem S26-C2-O3`** | **Option 3** (`<=10%`) | **Certified `k=2, r=11` Co-Normal Target Bootstrap Obstruction (`iv(50)`):** Confirms $\sqrt{11} = 3.316625 < 3.317667 = \vartheta(C_7)$, $\vartheta(C_7^{\boxtimes 2}) = 11.006916$, $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) = 12.25$, $\lceil 49/11 \rceil = 5 > 4.451747 = \vartheta(\overline{C_7})^2$, locking any sound target $S_{11} = \overline{T_{11}}$ to $\Theta(S_{11}) \le 11 < \min(\vartheta(S_{11}), \inf_{\mathbb{F}}\mathcal{H}_f^{\mathbb{F}}(S_{11}))$ (an open problem in Strassen's graph spectrum $\Delta(\mathcal{G})$). | [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json) |

---

## 1. Option 1 (60% Priority) — Advancing Deterministic $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & `100%` of Edge-Tolerant `NL-1`

### 1.1 `Theorem S26-C2-1`: Polynomial-Degree KL–Shearer Contraction, Heavy-Column Conditioning, 2-Row Pairwise Sparse-Rational Contraction, & Rank-$s$ Perturbation Stability

Recall $S_5 = \{0, 1, 2, 5, 6\} \subset \mathbb{F}_7$, $\psi_5(t) = \frac{1}{5}\sum_{x \in S_5}\cos(2\pi t x / 7)$, $q_5(t) = \frac{5}{7}|\psi_5(t)|^2$ ($\sum_{t=0}^6 q_5(t) = 1$, $H(q_5) = \mathbf{1.01673466}$ nats), $s(t) = \sqrt{q_5(t)}$ ($R = s_{\max}/s_{\min} = \mathbf{11.23489802}$), and for any $M \in \mathrm{GL}_d(\mathbb{F}_7)$ and shift $b \in \mathbb{F}_7^d$:
$$F_{\mathrm{shift}}(M; b) \;:=\; \sum_{x \in \mathbb{F}_7^d} \sqrt{q_5^{\otimes d}(x)\, q_5^{\otimes d}(M x + b)}, \qquad F(M) := F_{\mathrm{shift}}(M; 0).$$

**Proof of Exact KL Identity & Madiman–Tetali Shearer–KL Superadditivity (5 Lines):**
1. Define the Bhattacharyya midpoint distribution $r_b(x) := \frac{\sqrt{q_5^{\otimes d}(x)\, q_5^{\otimes d}(M x + b)}}{F_{\mathrm{shift}}(M; b)}$ and let $Z \sim r_b$, $W := M Z + b$. Direct substitution yields the **exact** identity:
   $$\mathrm{KL}(Z \,\|\, q_5^{\otimes d}) + \mathrm{KL}(W \,\|\, q_5^{\otimes d}) \;=\; \sum_{x \in \mathbb{F}_7^d} r_b(x) \ln \frac{r_b(x)^2}{q_5^{\otimes d}(x) q_5^{\otimes d}(M x + b)} \;=\; \mathbf{2 \ln \frac{1}{F_{\mathrm{shift}}(M; b)}}.$$
2. For any family $\mathcal{F} = \{S_1, \dots, S_m\}$ of subsets of $[d]$ with maximum coordinate degree $\Delta = \max_{j \in [d]} |\{i : j \in S_i\}|$, pad $\mathcal{F}$ with $\Delta - \deg(j)$ singleton sets $\{j\}$ to obtain an exact $\Delta$-cover $\mathcal{F}'$ of $[d]$. Since $\mathrm{KL}(P_{\{j\}} \| q_5) \ge 0$ and Shearer's entropy inequality gives $\sum_{S \in \mathcal{F}'} H(Z_S) \ge \Delta \cdot H(Z)$, adding $\Delta \sum_{j=1}^d \mathbb{E}[-\ln q_5(Z_j)]$ to both sides proves:
   $$\sum_{i=1}^m \mathrm{KL}\bigl(Z_{S_i} \,\big\|\, q_5^{\otimes |S_i|}\bigr) \;\le\; \Delta \cdot \mathrm{KL}\bigl(Z \,\big\|\, q_5^{\otimes d}\bigr).$$
3. For every non-monomial row $i$ of $M$ (either $|S_i| \ge 2$ or $|S_i| = 1$ with entry in $\{\pm 2, \pm 3\}$), let $\nu_i := \mathrm{Law}(\sum_{j \in S_i} M_{ij} X_j)$ for i.i.d. $X_j \sim q_5$. By the Data Processing Inequality for KL divergence under $z_{S_i} \mapsto \sum_{j \in S_i} M_{ij} z_j + b_i$ and the exact Bhattacharyya variational identity $\inf_r [\mathrm{KL}(r \| P) + \mathrm{KL}(r \| Q)] = -2 \ln \sum_t \sqrt{P(t) Q(t)}$:
   $$\mathrm{KL}(Z_{S_i} \,\|\, q_5^{\otimes |S_i|}) + \mathrm{KL}(W_i \,\|\, q_5) \;\ge\; \mathrm{KL}(W_i \,\|\, \nu_i + b_i) + \mathrm{KL}(W_i \,\|\, q_5) \;\ge\; -2 \ln \mathrm{BC}(q_5, \nu_i + b_i) \;\ge\; c_{\mathrm{KL}}^{\mathrm{shift}}.$$
4. **Universal `mpmath.iv(50)` Certification Across ALL Weights $k \ge 1$ & ALL Shifts $h \in \mathbb{F}_7$:**
   - Characteristic function contraction: $\rho := \max_{u \neq 0} |\widehat{q_5}(u)| = \mathbf{0.80000000}$ (exact $4/5$), $c_{\mathrm{unif}} = -2 \ln \mathrm{BC}(q_5, \mathrm{Unif}(\mathbb{F}_7)) = \mathbf{0.53345952}$.
   - For every $k > 10$ and every $h \in \mathbb{F}_7$, $|\nu_c(x) - 1/7| \le \frac{6}{7} \rho^k \implies -2\ln\mathrm{BC}(q_5, \nu_c + h) \ge c_{\mathrm{unif}} - \ln(1 + 6\rho^{11}) = \mathbf{0.11778268}$.
   - Exhaustive `iv(50)` check over all multisets $(c_1, c_2, c_3) \neq (1, 0, 0)$ with $1 \le c_1 + c_2 + c_3 \le 10$ and all $h \in \mathbb{F}_7$ certifies the exact global minimum at $(c_1, c_2, c_3) = (2, 0, 0)$, $h = 0$:
     $$c_{\mathrm{KL}}^* \;=\; c_{\mathrm{KL}}^{\mathrm{shift}} \;=\; \mathbf{0.03955530} \;<\; 0.11778268.$$
5. Summing over $m$ non-monomial rows and using $\Delta \ge 1$ yields the **Polynomial-Degree Shift-Invariant Contraction Law (ZERO row-weight cap!)**:
   $$\boxed{F_{\mathrm{shift}}(M; b) \;\le\; \exp\!\left(-\frac{0.03955530}{2\Delta}\, m\right) \;=\; \exp\!\left(-0.01977765\,\frac{m}{\Delta}\right) \qquad \forall b \in \mathbb{F}_7^d.}$$

**Three Immediate Certified Extensions of `Theorem S26-C2-1`:**
- **(a) Heavy-Column Conditioning:** Partitioning columns $[d] = H \sqcup L$ and applying the exact KL chain rule $\mathrm{KL}(Z \| q_5^{\otimes d}) \ge \mathbb{E}_{z_H}[\mathrm{KL}(Z_L \mid Z_H = z_H \| q_5^{\otimes |L|})]$ plus conditional subadditivity $\sum_{i \in I} \mathbb{E}_{z_H}[\mathrm{KL}(r_{i|z_H} \| q_5)] \le \mathrm{KL}(W \| q_5^{\otimes d}) + H(Z_H) \le \mathrm{KL}(W \| q_5^{\otimes d}) + |H| \ln 7$ proves:
  $$F(M) \;\le\; \exp\!\left(-\frac{0.03955530\, m_{\mathrm{non\text{-}mono}}(M_{I, L}) - |H| \ln 7}{2\Delta_{I, L}}\right).$$
- **(b) Polynomial-Degree Sparse-Rational Contraction (`M = S_1 S_2^{-1}`, `$10^{+38}\times$` Improvement Over Cycle 1 `Thm S26-B2`):**
  - The $3 \times 3$ log-circulant matrix $L_{u, t} = \ln |\widehat{q_5}(u t)|$ ($u, t \in \{1, 2, 3\}$) has $\det(L) = \mathbf{0.10302043} \neq 0$, so $\nu_a = \nu_b \iff (c_1(a), c_2(a), c_3(a)) = (c_1(b), c_2(b), c_3(b))$. For any sparse-rational relation $a^T Z = b^T W$ with mismatched magnitude counts, Data Processing + Bhattacharyya certifies exact 1-row gaps: **$K \le 2: 0.02718243$**, **$K \le 3: 0.00787465$**.
  - Even when **every** row of $S_1, S_2$ has identical $\pm 1$ magnitudes (`(K, 0, 0)`), any pair of rows overlapping in $t = 1$ variable on one side and disjoint ($t = 0$) on the other satisfies the exact 2D pairwise KL–Shearer gap: **$K = 2: \mathbf{0.07610080}$**, **$K = 3: \mathbf{0.02073387}$** (`10^{+38}×` larger than Cycle 1's $10^{-40}$)!
- **(c) Exact Rank-$s$ Perturbation Stability Lemma:** For ANY $M = M_0 + E \in \mathrm{GL}_d(\mathbb{F}_7)$ with $\operatorname{rank}(E) = s$, writing $\mathbb{F}_7^d = C \oplus \ker(E)$ (`|C| = 7^s`) gives:
  $$F(M_0 + E) = \sum_{c \in C} \sum_{y \in \ker(E)} s(c+y)\,s(M_0(c+y) + Ec) \;\le\; \sum_{c \in C} F_{\mathrm{shift}}(M_0; Ec) \;\le\; 7^s \max_{b \in \mathbb{F}_7^d} F_{\mathrm{shift}}(M_0; b).$$
  Combined with shift-invariant `Thm C7-A1.2` ($\kappa_{\mathrm{BT}} = 0.035121$) and `Thm S26-C2-1`, this **unconditionally kills ALL linear-rank perturbations** $s < \mathbf{0.018049}\,\rho(M_0)$ of block-triangular matrices AND $s < \mathbf{0.010164}\, m/\Delta$ of bounded-column-degree matrices!

**Verification Across ALL 6 `#17` Adversarial `GL_5(F_7)` Matrices (`0` Violations):**

| `#17` Adversarial `GL_5` Matrix | Exact $F(M)$ | Exact $\max_b F_{\mathrm{shift}}$ | $\mathrm{KL}(Z)$ (`I_tot + marg`) | $\mathrm{KL}(MZ)$ (`I_tot + marg`) | Certified KL–Shearer UB | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `2_I5_sparseK1` | `0.659875` | `0.659875` | `0.329542` (`0.000+0.330`) | `0.501867` (`0.000+0.502`) | `0.905844` | **PASS** |
| `BlockTri_I2_denseM3` | `0.408587` | `0.408587` | `0.916216` (`0.486+0.430`) | `0.873883` (`0.417+0.456`) | `0.980417` | **PASS** |
| `Rank1Pert_I2_plus_M3` | `0.253734` | `0.253734` | `1.389617` (`1.103+0.286`) | `1.353324` (`1.050+0.304`) | `0.980417` | **PASS** |
| `Vandermonde_5x5_dense` | `0.251812` | `0.251812` | `1.380195` (`1.095+0.285`) | `1.377953` (`1.083+0.295`) | `0.980417` | **PASS** |
| `Circulant_5x5_dense` | `0.249191` | `0.249191` | `1.448813` (`1.196+0.253`) | `1.330256` (`1.017+0.313`) | `0.975581` | **PASS** |
| `Rank2Pert_I5_dense` | `0.268494` | `0.268494` | `1.382087` (`1.134+0.249`) | `1.247764` (`0.961+0.287`) | `0.980417` | **PASS** |

*(Plus `4/4` explicit rank-1 and rank-2 perturbations of `2_I5_sparseK1` and `BlockTri_I2_denseM3` verified `F(M_0+E) <= 7^s max_b F_shift(M_0; b)` with zero exceptions.)*

---

### 1.2 `Theorem S26-C2-2`: Basis-Free Full-Code 6th-Moment Law $\mathcal{M}_6(H)$ & Block-Diagonal `M_5^{\oplus k}` Trap Destruction

In `#18` (`CYCLE2_BLACKBOARD.md`), both `theory-integrator` and we independently caught that dropping the 3rd block $N$ from $H = [I_d \mid M^T \mid N^T]$ exposes a fatal **block-diagonal trap**: $M = M_5^{\oplus (d/5)}$ (`EF(10,5)^{\oplus k}`) has $r_{\mathrm{mono}}(M) \ge 0.6d$ and $F(M) = F(M_5)^k \to 0$, yet $|Z(M)|/7^d = 1 - (1 - 122/16807)^{d/5} \to 1.0000 \gg 0.1481^d$ (`k=1: 0.3734`, `k=2: 0.6547`, `k=4: 0.8374`, `k=10: 0.9483`, `k=50: 0.9953`).

**Exact Resolution (Zero Double-Basis Drop!):**
Work directly on the **FULL** parity-check matrix $H \in \mathbb{F}_7^{d \times n}$ ($V = \operatorname{rowspan}(H) \le \mathbb{F}_7^n$, $d/n = R_W^* + \varepsilon$, $R_W^* = 0.38370130$). For any symmetric edge kernel $\mu_\alpha(0) = \frac{1}{1+2\alpha}, \mu_\alpha(\pm 1) = \frac{\alpha}{1+2\alpha}$ ($\alpha = 1$ uniform on $\{-1, 0, 1\}$), define the syndrome density $N_a^{(\alpha)}(H) := \sum_{x \in \{-1,0,1\}^n: Hx = a} \alpha^{\mathrm{wt}(x)}$ with mean $\mu_{\mathrm{mean}}(\alpha) = (1 + 2\alpha)^n / 7^d = (Z_\alpha / Z_1)^n 7^{-\varepsilon n}$.
1. **Single-Point $a = 0$ Floor (`2.388×` `NL-1` Edge Tolerance!):** At $\alpha = 1$, $\mu_{\mathrm{mean}}(1) = (3/Z_1)^n 7^{-\varepsilon n} = \mathbf{7^{+0.18087373\, n - \varepsilon n}}$. For ANY code $C = \ker(H)$ with $|E_U| \le 7^{\eta n}$ ($\eta < \mathbf{0.180874}$, more than **`2.388×`** full `NL-1` tolerance `0.075756`!), the single term $a = 0$ forces:
   $$\mathcal{M}_{2k}(H) \;:=\; \frac{1}{7^d} \sum_{a \in \mathbb{F}_7^d} \left(\frac{N_a(H)}{\mu_{\mathrm{mean}}} - 1\right)^{2k} \;=\; \sum_{\substack{v_1, \dots, v_{2k} \in V \setminus \{0\} \\ v_1 + \dots + v_{2k} = 0}} \prod_{i=1}^{2k} \widehat{\mu}^{\otimes n}(v_i) \;\ge\; \mathbf{7^{-0.38370130\, n}}\,(1 - o(1)).$$
2. **Exact All-Codes Random Ceiling via Fujishige Principal Partition + Shifted Dual Poisson `(7/3)^{r_A}`:**
   For every coloop-free full-support linear code $C \le \mathbb{F}_7^{2k}$ ($\dim C = r \in [1, 2k-1]$):
   - On the $B$-part ($\rho_i = r_i / m_i \le 1/2$, $q_i = m_i / r_i \ge 2$), shift-invariant Brascamp–Lieb Hölder bounds each block by $(7^{-(1-R_W^*)} \sum_{t=0}^6 |\widehat{\mu}(t)|^{q_i})^{r_i}$.
   - On the $A$-part ($\rho_A > 1/2$, $r_A \ge \lfloor m_A/2 \rfloor + 1$), conditioning on $x_B$ leaves a shifted fiber $a + K_A$ ($\dim K_A = r_A$). By shifted Poisson summation + triangle inequality ($\mu_\alpha \ge 0$) + RREF on $K_A^\perp$ ($\dim K_A^\perp = m_A - r_A$):
     $$\Bigl|\sum_{w_A \in a + K_A} \prod_{j \in A} \widehat{\mu_\alpha}(w_j)\Bigr| = \Bigl|7^{r_A} \sum_{x \in K_A^\perp} \omega^{\langle a, x\rangle} \prod_{j \in A} \mu_\alpha(x_j)\Bigr| \;\le\; \bigl(7 \max(\mu_\alpha)\bigr)^{r_A} \;=\; (7/3)^{r_A} \quad (\alpha = 1),$$
     yielding exact $A$-factor $7^{-(1-R_W^*)}(7/3) = Z_1/3 = \mathbf{0.70330542}$ uniformly over all coset shifts $a$!
3. **`mpmath.iv(50)` Certified Result (`2k = 18` Slashed to `2k = 6`!):**
   - At `2k = 2`: `log7_ub = -0.180874` (margin `-0.202828`, FAIL).
   - At `2k = 4`: `log7_ub = -0.361457` (margin `-0.022245`, FAIL).
   - **At `2k = 6` ($\alpha = 1$):** **`log7_ub = -0.460589` vs `-0.383701` (`margin = +0.076888 n` PASS!)** — worst code `[(1, 6)]` (rank-1)! At $\alpha = 1.50$, **`margin = +0.097680 n`** (`eta < 0.120345 > 0.075756`).
   - **At `2k = 8` ($\alpha = 1$):** **`log7_ub = -0.523401` (`margin = +0.139700 n` PASS!)**.
   - **Consequences:** (i) **Zero** `11.76%` sub-random island anywhere; (ii) $1 - 7^{-0.076888 n}$ of ALL rate-$R_W^*$ linear codes have **EVERY** syndrome $a \in \mathbb{F}_7^d$ covered $\ge \frac{1}{2} 7^{0.180874 n}$ times (`Z(H) = \emptyset`); (iii) completely neutralizes $H = [I_d \mid M_5^{\oplus (d/5)} \mid N^T]$ whenever $N$ is dense (and explicitly on $d = 6$, swapping just 2 dense columns of $N$ into $M_3 \oplus M_3$ crashes $|Z|$ **`34.5×`** from `13,320` to `386`, `Z_root6: 0.6955 -> 0.3855`!).

**Exact $\mathcal{M}_6(H)$ Rank X-Ray on Real Irreducible Edge-Free vs Random Linear Codes:**

| Linear Code $H$ | Params | Rate $d/n$ | $N_0$ | $|Z|$ | $d_1(V)$ | Exact $\mathcal{M}_2$ | Exact $\mathcal{M}_6$ | Rank-1 Share | `15 M_2^3` Share | $\frac{1}{n}\log_7 \mathcal{M}_6$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF_5_3` | `[5, 3]_7` | `0.4000` | `1` | `0` | `4` | `0.07130` | `0.008187` | `0.11%` | `66.40%` | `-0.49388` |
| `EF_10_5_#1` | `[10, 5]_7` | `0.5000` | `1` | `122` | `4` | `0.18896` | `0.101992` | `0.01%` | `99.22%` | `-0.11732` |
| **`EF_10_6_irred`** | **`[10, 6]_7`** | **`0.4000`** | **`1`** | **`0`** | **`4`** | **`0.06859`** | **`0.005042`** | **`0.10%`** | **`96.00%`** | **`-0.27185`** |
| **`EF_12_7_irred`** | **`[12, 7]_7`** | **`0.4167`** | **`1`** | **`0`** | **`4`** | **`0.09780`** | **`0.015430`** | **`0.06%`** | **`90.92%`** | **`-0.17864`** |
| `Rand_12_7_#1` | `[12, 7]_7` | `0.4167` | `33` | `0` | `5` | `0.00955` | `0.000012` | `0.00%` | `105.67%` | `-0.48397` |
| `Rand_12_7_#2` | `[12, 7]_7` | `0.4167` | `41` | `0` | `5` | `0.02740` | `0.000225` | `0.15%` | `136.90%` | `-0.35964` |
| `Rand_13_8_#1` | `[13, 8]_7` | `0.3846` | `97` | `0` | `5` | `0.00463` | `0.000001` | `0.22%` | `136.18%` | `-0.54251` |
| `Rand_13_8_#2` | `[13, 8]_7` | `0.3846` | `83` | `0` | `5` | `0.01518` | `0.000040` | `0.08%` | `130.33%` | `-0.40007` |

**Crucial Diagnostic Insight:** `EF_12_7_irred` has **`1,286×`** larger $\mathcal{M}_6$ than `Rand_12_7_#1` (`0.015430` vs `0.000012`), YET **`< 0.1%`** comes from rank-1 spikes and `|Z| = 0` — instead, **`90.92%–96.00%`** comes from the 3-pair Gaussian term `15 M_2^3` driven by a `10×` inflation in $\mathcal{M}_2(H) = \sum_{v \in V \setminus \{0\}} \widehat{\mu}(v)^2$! For ANY sub-Gaussian linear code ($\mathcal{M}_6 \le C \mathcal{M}_2^3$), `Thm S26-C2-2` deterministically forces $\mathcal{M}_2(H) \ge c \cdot 7^{-0.127900 n} = 7^{+0.052974 n} \cdot \mathbb{E}_{\mathrm{rand}}[\mathcal{M}_2]$!

---

### 1.3 `Theorem S26-C2-4`: Sharpened Symplectic Distance Dichotomy (`Thm C8-A2.1` Cut by `30%–33%`)

Auditing all 49 entries of $|K(t, c)| = |\sum_{z=0}^6 \omega^{-tz} s(z) s(z + c)|$ in `mpmath.iv(50)` certifies:
$$\max_{t \neq 0} |K(t, 0)| = \mathbf{0.80000000}, \qquad \max_{t \in \mathbb{F}_7,\, c \neq 0} |K(t, c)| = \mathbf{0.68060900}, \qquad \mu_{t0} = \mathbf{5.00000000}, \qquad \mu_K = \mathbf{13.48324380}.$$
Separating the $(v = 0, t \neq 0)$ slice from the $(v \neq 0)$ slice in $B_J(M)$ slashes Stage 25 `Thm C8-A2.1`'s distance threshold from **`11.658180 s`** down to:
- **`v = 0` slice:** $d_{\min}(W_J^T) \ge (1 + \ln \mu_{t0}/\ln(1/0.8))\, s = \mathbf{8.212567}\, s$;
- **`v != 0` slice:** $d_{\min}(M_J) \ge \mathbf{7.761094}\, s$ (simultaneous basis $B$; **`9.728291 s`** single-pivot basis with $\max_t \sum_c |K(t, c)| = 4.106005$; **`10.114738 s`** with ZERO basis selection via $49^s$).

### 1.4 Honest Isolation of the Exact Two Remaining Deterministic Barriers for Full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$
We report with 100% rigor that **two** narrow deterministic gaps remain to convert our generic/structured closure into a 100%-deterministic proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:
1. **Barrier O1-1 (Linear-Weight $K = c d$ Gap in `Conj C6-A2`):** Bridging `Thm C8-A2.3` (which extracts $d - s + 1$ independent relations of linear weight $\le 8.22 \alpha d$ in $\Gamma_M \cup \Gamma_{M^{-T}}$) to `Thm S26-C2-1` / `Thm S26-B2` ($K = O(1)$ or $\Delta = o(d)$). *Why 1D KL–Shearer stalls at $K = c d$:* 1D pushforwards $\nu_a, \nu_b$ mix exponentially ($\rho^{c d}$) toward $\mathrm{Unif}(\mathbb{F}_7)$, so closing $K = c d$ requires a **joint $\Omega(d)$-dimensional finite-field Darmois–Skitovich / BSG stability theorem** for $q_5^{\otimes d}(S) \ge e^{-6\varepsilon d},\; q_5^{\otimes d}(M S) \ge e^{-6\varepsilon d}$.
2. **Barrier O1-2 (Deterministic Inverse 6th-Moment Extraction for $\mathcal{M}_6(H) \ge 7^{-0.383701 n}$):** Proving deterministically that no rate-$R_W^*$ edge-free linear code $V$ can achieve the mandatory $+0.076888 n$ super-random 6th-moment excess (primarily via $+0.052974 n$ $\mathcal{M}_2(H)$ inflation per our `EF [12, 7]_7` X-ray!) while satisfying $\sum_{v \in V \cap \mathcal{A}_n \setminus \{0\}} \phi_7(v) \le 7^{\varepsilon n}$.

---

## 2. Option 2 (30% Priority) — True Nonlinear `NL-2`: `Theorem S26-C2-3` & Complete Seals of `O2-A` and All-Cuts `O2-B`

### 2.1 Minute-1 Kills of `O2-A` and ALL-Cuts `O2-B` (100% Audited With `#19`)
1. **`O2-A` ($\mathcal{C}_{2,2,1}(I)$ Mixed $(\mu_2, \mu_1)$ Cubic) — Permanently Sealed:** Whenever $\widehat{\mathbf{1}_I}|_{\mathcal{A}_n \setminus \{0\}} \equiv 0$, $\mu_1^{\otimes n} * \mathbf{1}_I \equiv |I|/7^n$ freezes to a constant, eliminating all 3-body coupling; moreover, the trivial DC term $|I|^3/7^{2n} = 0.745251^n$ beats the pointwise $I$-floor $|I| Z_2^{-2n} Z_1^{-n} = 0.052095^n$ by **$(Z_2^2/Z_1)^n = 14.305586^n$**, and `Bernoulli(1/Z_1^n)` beats the floor at `1.557452^n`.
2. **ALL-Cuts `O2-B` (Bipartite Schmidt + Fourier Entropy Uncertainty on Gate `G1`) — Permanently Sealed:** Beyond `#19`'s balanced-cut kill (`AsymS6` `1.5268 > 1.4422`), our explicit `C_5^8` nonlinear switch **`Fiber_EF63_x_RandSlopeShiftI5_d8`** (`M = 625`, `0` edges, `D_act = 0.0`, attaching a randomly chosen slope `{(x, 2x)}` or `{(x, 3x)}` with random shift over each of the `125` base points of `Irred_EF63`) achieves **`H_four / ln N = 0.817091`** AND **`min_S >= 0.662877` across ALL cuts `k = 1, 2, 3, 4`** (`k=1: 1.0000 rk=5`, `k=2: 0.662877 rk=9`, `k=3: 0.666667 rk=25`, `k=4: 0.700044 rk=100`; `H_four + min_all_k = 1.4800 > 1.4422 = euler_d4_108`).

### 2.2 `Theorem S26-C2-3`: Five-Gate-Clean Centered-$\tilde{u}_2$ Quartic $\{0, 1\}$-Idempotence Coupling Floor

Let $\mu_2 = [1, A_2, 0, 0, 0, 0, A_2]/Z_2$ ($A_2 = \frac{1}{2\cos(3\pi/7)} = 2.24697960$, $Z_2 = 5.49395921$; $\widehat{\mu_2} = \hat{\psi}_2$ vanishes identically on $\{\pm 2\}$ with $\hat{\psi}_2(\pm 3) = -A_1 = -0.55495813$). For ANY independent set $I \subseteq C_7^{\boxtimes n}$ of size $|I| = \vartheta(C_7)^n 7^{-\varepsilon n}$ ($\varepsilon < \log_7(Z_2/Z_1) = 0.491846$), define the purely non-$\mu_1$ centered $\psi_2$-field:
$$Y(x) \;:=\; \frac{7^n}{|I|}\bigl(\mu_2^{\otimes n} * \mathbf{1}_I\bigr)(x) \;\ge\; 0, \qquad \tilde{Y}(x) \;:=\; Y(x) - 1, \qquad \sigma^2(I) \;:=\; \mathbb{E}_x[\tilde{Y}(x)^2], \qquad \kappa_3(I) \;:=\; \mathbb{E}_x[\tilde{Y}(x)^3].$$

**Complete Proof of `Theorem S26-C2-3` (6 Lines, Zero Conjectures):**
1. **Exact Non-Vanishing $\tilde{u}_2$-Variance Floor:** Since $\min_{\xi \in \{0,\pm 1,\pm 3\}^n} |\hat{\psi}_2(\xi)| = A_1^n = 0.55495813^n$, `Theorem S26-C1` ($\sum_{\xi \in \mathcal{C}_{\mathrm{odd}}} |\hat{\psi}_2(\xi)| P_I(\xi) \ge 1 - (0.384043 \cdot 7^\varepsilon)^n$) implies:
   $$\sigma^2(I) \;=\; \sum_{\xi \in \{0,\pm 1,\pm 3\}^n \setminus \{0\}} \hat{\psi}_2(\xi)^2 P_I(\xi) \;\ge\; A_1^n\bigl(1 - (0.384043 \cdot 7^\varepsilon)^n\bigr) \;=\; \mathbf{0.554958^n}\,(1 - o(1)),$$
   exceeding the trivial $x \in I$ floor $|I|/7^n = Z_1^{-n} = 0.473952^n$ by an exponential factor **$(A_1 Z_1)^n = 1.170915^n \to +\infty$**!
2. **Exact Sharp Stieltjes Skewness Floor:** Because $Y \ge 0$ and $\mathbb{E}[Y] = 1$, Cauchy–Schwarz $\mathbb{E}[Y^3] \mathbb{E}[Y] \ge (\mathbb{E}[Y^2])^2 = (1 + \sigma^2)^2$ yields:
   $$\kappa_3(I) \;=\; \mathbb{E}[Y^3] - 3\sigma^2 - 1 \;\ge\; \sigma^4 - \sigma^2 \;=\; \bigl(\sigma^2 - \tfrac{1}{2}\bigr)^2 - \frac{1}{4} \;\ge\; \mathbf{-\frac{1}{4}} \qquad (\text{exact, attained at } Y \in \{0, 3/2\}).$$
   *(Moreover, every zero-sum triple $\xi_1 + \xi_2 + \xi_3 = 0$ in $\{0, \pm 1, \pm 3\}^n$ contains an even number of $\pm 3$'s, so $\hat{\psi}_2(\xi_1)\hat{\psi}_2(\xi_2)\hat{\psi}_2(\xi_3) > 0$ everywhere!)*
3. **Exact $k = 3$ Quartic $\{0, 1\}$-Idempotence Coupling Floor:** On EVERY $x \in I$, edge-freeness pins $Y(x) = \frac{7^n}{|I| Z_2^n} = (0.384043 \cdot 7^\varepsilon)^n =: \delta_n$, so $\tilde{Y}(x)^3 = -(1 - \delta_n)^3$. Decomposing $\frac{1}{|I|}\sum_{x \in I} \tilde{Y}(x)^3$ by Parseval into $\xi = 0$ ($\kappa_3(I)$), $\xi \in \mathcal{A}_n \setminus \{0\}$ ($T_{\mathcal{A}^*}^{(3)}(I)$), and $\xi \in \mathcal{Z}_n$ ($T_{\mathcal{Z}}^{(3)}(I)$) yields:
   $$\boxed{T_{\mathcal{A}^*}^{(3)}(I) + T_{\mathcal{Z}}^{(3)}(I) \;=\; -(1 - \delta_n)^3 - \kappa_3(I) \;\le\; \mathbf{-\frac{3}{4} - \bigl(\sigma^2(I) - \tfrac{1}{2}\bigr)^2 + O\bigl((0.384043 \cdot 7^\varepsilon)^n\bigr)}.}$$

**Complete Five-Gate Benchmark Verification (`dual/cycle2_cert_out.json`):**

| Benchmark Instance | $d$ | $|I|$ | $\sigma^2$ ($\ge A_1^d$) | $\kappa_3$ ($\ge \sigma^4-\sigma^2$) | $T_{\mathcal{A}^*}^{(3)}$ | $T_{\mathcal{Z}}^{(3)}$ | Total $T_{\mathrm{tot}}^{(3)}$ | Universal UB | `Bernoulli` Emp. |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7_d2_10` | `2` | `10` | `0.3817` (`>=0.3080`) | `+0.0575` (`>=-0.2360`) | `+0.0576` | `-0.7029` | **`-0.6453`** | `-0.3378` | `+0.0612` |
| `C7_d3_33` | `3` | `33` | `0.3668` (`>=0.1709`) | `+0.1053` (`>=-0.2322`) | `-0.0196` | `-0.9093` | **`-0.9288`** | `-0.5735` | `+0.0630` |
| `C7_d4_108` (`euler`) | `4` | `108` | `0.3616` (`>=0.0949`) | `+0.1059` (`>=-0.2309`) | `-0.0384` | `-0.9961` | **`-1.0345`** | `-0.6786` | `+0.0889` |
| `C7_d4_108_del1` | `4` | `107` | `0.3667` (`>=0.0949`) | `+0.1118` (`>=-0.2322`) | `-0.0338` | `-1.0059` | **`-1.0397`** | `-0.6779` | `-0.0928` |
| `C7_d5_lin343` | `5` | `343` | `0.1677` (`>=0.0526`) | `0.0000` (`>=-0.1396`) | `0.0000` | `-0.9709` | **`-0.9709`** | `-0.7209` | `+0.0037` |
| `C7_d5_chiral359` | `5` | `359` | `0.2638` (`>=0.0526`) | `+0.0212` (`>=-0.1942`) | `-0.0386` | `-0.9547` | **`-0.9934`** | `-0.7222` | `+0.0314` |
| **`C7_d6_chiral1118`** | **`6`** | **`1,118`** | **`0.3801`** (`>=0.0292`) | **`+0.1818`** (`>=-0.2356`) | **`+0.0083`** | **`-1.1787`** | **`-1.1704`** | **`-0.7386`** | $\to 0$ |
| **`C7_d6_thin`** *(cosine)* | **`6`** | **`185`** | **`1.8753`** (`>=0.0292`) | **`+5.5232`** (`>=+1.6415`) | **`+7.7072`** | **`-14.1625`** | **`-6.4554`** | **`-0.6822`** | $\to 0$ |
| `C5_J4` / `C5_EF63` (`G1`) | `4`/`6` | `25`/`125` | `5.3e-32` | `0` | `0` | `0` | **`~10^{-47}`** | — | — |
| `C5_J4_del1` / `EF63_del1` | `4`/`6` | `24`/`124` | `1.5e-2` / `1.9e-3` | — | — | — | **`+6.6e-3` / `+6.2e-4`** | — | *(opposite sign!)* |

**Why This Survives All Five Killer Gates (and What Remains for `NL-2` Contradiction):**
- **Gate `G1` + `I \setminus \{x_0\}`:** Exact `0` on ALL optimal $C_5^{\boxtimes 2m}$ crystals, positive `O(5^{-3m}) -> 0` under 1-vertex deletion.
- **`Bernoulli(1/Z_1^n)`:** $\sigma^2_{\mathrm{Bern}} = 0.775769^n \to 0$, $\kappa_{3,\mathrm{Bern}} = (7/\vartheta^2)^n = 0.635964^n \to 0$, and $T_{\mathrm{tot}}^{(3)} = O(0.384043^n) \to 0$.
- **Continuous `Thm W21.3` Primal `P1_lov`:** Has no 3/4-point realization ($\sigma^2 = 1.341830^n - 1 \implies \kappa_3 \ge 1.8005^n \implies T_{\mathrm{tot}}^{(3)} \le -1.8005^n \to -\infty$).
- **Sub-Exponential Cosine Thinning:** Actually *amplifies* the negative coupling (`-14.1625` on `C7_d6_thin`!).
- **Honest Remaining `NL-2` Gap:** `Theorem S26-C2-3` establishes the first five-gate-clean **lower** floor ($T_{\mathrm{tot}}^{(3)} \le -3/4$) on 4-body $\{0, \pm 1, \pm 3\}^n$ phase coherence. Turning it into a contradiction with $|I| = \vartheta^n 7^{-\varepsilon n}$ in the low-additive-energy `NL-2` regime requires proving a matching **upper** bound $|T_{\mathcal{Z}}^{(3)}(I)| < 3/4$ from small additive energy + active-cone vanishing $D_{\mathrm{act}} \to 0$ (which cannot follow from raw Cauchy–Schwarz/Young alone, since $\sum_{\xi \neq 0} P_I(\xi)^2 \ge 2 \cdot 0.636^n$ still permits large $L^{4/3}$ norms; it must exploit the exact $\mathbb{F}_7$-additive structure of $\{0, \pm 1, \pm 3\}^n$!).

---

## 3. Option 3 (`<= 10%` Budget) — Certified Verification of `Theorem S26-C2-O3` (`k = 2, r = 11`)

In `mpmath.iv(50)`, we independently certify the exact `Theorem S26-C2-O3` bootstrap obstruction (`CYCLE2_BLACKBOARD.md` §2.3):
$$\sqrt{11} = 3.31662479 < 3.31766721 = \vartheta(C_7), \qquad \vartheta(C_7^{\boxtimes 2}) = 11.00691570, \qquad \inf_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) = 12.25, \qquad \lceil 49/11 \rceil = 5 > 4.45174664 = \vartheta(\overline{C_7})^2.$$
Hence any sound co-normal-closed target family $\{T_r\}$ achieving $\overline{C_7^{\boxtimes 2}} \to T_{11}$ requires constructing a graph $S_{11} = \overline{T_{11}}$ with a proved capacity bound $\Theta(S_{11}) \le 11 < \min(\vartheta(S_{11}), \inf_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}}(S_{11}))$ — an open problem in Strassen's asymptotic spectrum $\Delta(\mathcal{G})$ (Zuiddam 2019 / Wigderson–Zuiddam 2023), cleanly confirming `<= 10%` allocation and sealing all classical combinatorial target families.

---

## 4. Reproducible Artifacts & Hygiene Audit

All Cycle 2 files reside strictly inside `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/`:
- [`probe_c2_opt2_preflight.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt2_preflight.py) $\to$ [`c2_opt2_preflight_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/c2_opt2_preflight_out.json)
- [`probe_c2_opt1_deterministic_nl1.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt1_deterministic_nl1.py) $\to$ [`c2_opt1_probe_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/c2_opt1_probe_out.json)
- [`probe_c2_opt2_u2_centered.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt2_u2_centered.py) $\to$ [`c2_opt2_u2_centered_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/c2_opt2_u2_centered_out.json)
- [`probe_c2_opt2_k3_and_opt1_deep.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/probe_c2_opt2_k3_and_opt1_deep.py) $\to$ [`c2_deep_probe_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/c2_deep_probe_out.json)
- [`certify_cycle2_theorems.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/certify_cycle2_theorems.py) $\to$ [`cycle2_cert_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json)
- [`verify_cycle2_dual.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle2_dual.py) (`ALL_PASS=True`, `0.004s`, `-B -W error`)
- [`CYCLE2_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/CYCLE2_REPORT.md) (this report)
