# Move 111 Track 2 (`S1 <-> S6`) — Split-Wake (`V_wake + Delta_dec`), Paper 2 `J_s^box` Signed Perturbations, Baire Persistence Audit, & Exterior-KKT `s`-Tilting on `(u_1, s_2]`

**Campaign:** Move 111 (`2026-12-31_move111-constructive-repair-hn-tunneling`) · **Track 2 (`S1 <-> S6`):** Paper 2 Box-Constrained $J_s^{\mathrm{box}}(n)$ Sandwich & Signed Perturbations, Paper 1 `regular.tex` Baire Persistence Audit on $\mathbb{Z}_7^{\mathbb{N}}$, Split-Wake Block/Box-Fiber Decoupling, & Exterior-KKT $s$-Tilting for $L^*(s)$.  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= 3.3176672073940954` (`vartheta(C_7)`, `proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d=700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Baseline Commit:** `06ac76462b21a1e65c8bc2abcf6b9774dedc042f`  
**Standalone Verifier:** [`checks/check_track2_split_wake_jsbox.py`](../checks/check_track2_split_wake_jsbox.py) $\to$ [`data/track2_split_wake_jsbox.json`](../data/track2_split_wake_jsbox.json) (`PASS` under single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, sparse/FFT/block-factored checks for `C_9^{\boxtimes 3}`, `I_{108}`, `I_{367}`, `C5_tree7`, `C5_tree9`, `C5_4_KF`).  
**Cross-Family `agy` Debate Council:** 2 full rounds (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`) in an isolated `mktemp -d` directory removed after completion (zero raw transcripts in Git), spanning all 5 mathematical lenses.

---

## 0. Prior-Art Lookup, Broken Closed Assumptions, & Executive Verdict

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **Paper 2 $J_s^{\mathrm{box}}(n)$ & Signed Box-Feasible Perturbations:** Breaks `Move 86` (`Box-Psi_n(delta)` random-set collapse) and `Move 110` (`T2A-RG-REFUTED` Empirical Compression & `T2B-NAIVE-SPLASH-KILLED` linear $L^2$/Walsh splash) by enforcing box constraints $f \in [0, 1]^V$ and signed perturbations $v = -a\mathbf{1}_{I_n} + b\mathbf{1}_{V\setminus I_n}$ around $\{0,1\}$ sets, yet is reclassified and blocked via **Theorem 0** ($-J_s^{\mathrm{box}}(n) = 1/m_n(s)$) and three primal obstructions (`Support-Expansion`, `W_s`-Domination No-Go beating `Bucket 35`/`f_sharp`, and $O(u_1^n)$ Galois decay).
- **Baire Persistence Lift on $\mathbb{Z}_7^{\mathbb{N}}$:** Breaks `Bucket 40` (finite-dimensional continuous-torus $SO(2)$ rotation rigidity) by attempting to lift Paper 1 `regular.tex` minimal regular closed covers and Baire category directly to shift-invariant packings on $\mathbb{Z}_7^{\mathbb{N}}$, yet fails at four proved points (`empty interior`, `mu-nullity`, `Kakutani singularity 0.6479 < 1`, and `E_infty non-closedness`).
- **Repair A (Edge-Box Conditioned Fibers $M_B(U_{B^c})$ in Line 2):** Breaks `Bucket 19` (`2^d`-cube hole-counting $(2\vartheta_7/7)^d \to 0$) and `Move 109` (`f_sharp`/`g_ext` 2-point invariance) by keeping conditional fibers $M_B(U_{B^c}) \in \mathcal{I}(C_7^{\boxtimes b})$ non-singleton at finite $n$ (cutting `I_367` net leakage `3.3x`: `0.2885 -> 0.0872`), yet fails asymptotically via the **Clique-vs.-Neighborhood Diameter Dichotomy**.
- **Repair B ($S_n$-Symmetrized Local-View + Exterior-KKT $s$-Tilting on $(u_1, s_2]$):** Breaks `Move 110` (`T2A-TV-TAUTOLOGY`, `T2A-RG-REFUTED`, and `Bucket 45` $u_1$-face hitting-plane relaxation) by coupling Support-PSD $(K_s^{\otimes n})_{S\times S} \succeq 0$ and Exterior KKT $g_s^* \ge 1$ into $\mathrm{sgap}_n(s) + E_{\mathrm{ext}}(p^*) = \Phi_s(p^*) + D_{\mathrm{cov}}(p^*)$ and the spectral self-edge floor $\mathrm{sgap}_n(s) \ge D_{\mathrm{cov}}(p^*) + \frac{1}{n}\ln R_s(p^*)$ (eliminating `f_sharp`).

### 0.2 Honest Executive Verdict

| ID | Rigor Label | Headline Finding |
|---|---|---|
| **`M111.T2.1`** | **`proved (written proof, independently reviewed)`** | **Theorem 0 & Primal $J_s^{\mathrm{box}}$ Obstructions:** Every KKT point $p^*$ of $m_n(s)$ has $f^* = p^*/m_n(s) \in [0, 1]^V$ automatically, so $-J_s^{\mathrm{box}}(n) = 1/m_n(s)$ identically for all graphs, $n \ge 1$, $s \ge 0$, with $\Delta_n(s) = \mathbb{E}_{p^*}[-\ln f^*]$. Exact 2-direction formula explains scalar collapse (`s_crit(I_367) = 0.574323`; `C5_2` spurious uniform gain inside $I_{\mathrm{sep}}$) and decaying hole ratios (`1.0451 -> 1.0398 -> 1.0132`). Three primal obstructions block $-J_s^{\mathrm{box}}(n) \ge e^{cn}|I_n|$. |
| **`M111.T2.2`** | **`computer-assisted (exact arithmetic)`** | **$C_7^3$ $s=29/50$ Exact Rational Witness & Controls:** Exact `Fraction` evaluation on a `79`-point KKT support yields $m_3(0.58) \le 0.028122564857 \implies 1/m_3(0.58) \ge 35.5586343235$, strictly refuting Move 110's local minimum `35.5509` (`|supp|=78`), with $\lambda_{\min}(K_S) = 0.017271 > 0$, `max_line_run = 4` (no 5/6-runs), and `f_max = 1.0` at all `4` isolated vertices. Circulant DNN LP collapses to $\vartheta_7^d$ (`3.3177, 11.0069, 36.5173`). Paley $P_{13}^2, P_{17}^2$ satisfy $g_s^* = s + \frac{p-1}{4}s^2 > 1$ identically; $C_9^{\boxtimes 3}$ (`729v`) satisfies $\psi^{(9)}(0) = 1$. |
| **`M111.T2.3`** | **`refuted`** | **Direct $\mathbb{Z}_7^{\mathbb{N}}$ Baire Lift & Fixed-$b$ Point-Fiber Closure:** Lifting `regular.tex` fails via empty interior, $\mu$-nullity, Kakutani singularity (1D Hellinger affinity `0.647891 < 1`), and non-closed $E_\infty$. Fixed-$b$ point-fiber closure in Line 2 fails via exponential singleton collapse $7^b(\vartheta_7/7)^n \to 0$ (`97.6%` singletons on `I_367` at $b=1$) and exact cancellation on `C5_4_KF` ($\mathrm{leak}(2) = \frac{4}{5}c_5 = 0.212806$). |
| **`M111.T2.4`** | **`proved (written proof, independently reviewed)`** | **Repair A (Edge-Box Conditioned Fibers $M_B(U_{B^c})$):** Exact DTC equality (`n Delta_dec = sum L E[Delta(F_j)] - DTC(.|Y)`) is strictly tighter than Opus's Shearer-slack $L_B$, and Han monotonicity holds across all benchmarks. Edge-box fibers keep $M_B(U_{B^c}) \in \mathcal{I}(C_7^{\boxtimes b})$ non-singleton (`E_w|M| = 2.647` on `I_367`) and cut net leakage `3.3x` (`0.2885 -> 0.0872`), yet fail asymptotically via the **Clique-vs.-Neighborhood Diameter Dichotomy** (`I_5^{\otimes m}` `0.074426` cancellation + $(2\vartheta_7/7)^n \to 0$ dilution for $\mathrm{diam} \le 1$; breaks IS for $\mathrm{diam} \ge 2$). |
| **`M111.T2.5`** | **`proved (written proof, independently reviewed)`** | **Repair B (Exterior-KKT $s$-Tilting & Self-Edge Floor on $(u_1, s_2]$):** At every KKT point $p_n^*$, $\Delta_{\mathrm{dec}}(p_n^*)$ cancels identically to yield $\mathrm{sgap}_n(s) + E_{\mathrm{ext}}(p_n^*) = \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*)$, while $K_{u_1}^{\otimes n} \preceq p_0^{-n}I$ yields $\mathrm{sgap}_n(s) \ge D_{\mathrm{cov}}(p_n^*) + \frac{1}{n}\ln R_s(p_n^*)$ (killing `f_sharp`). Non-IS KKT minimizers on $(u_1, 1]$ can have $\Delta_{\mathrm{dec}}(p_n^*) < 0$ (explicit $n=1$ witness `-0.319847` at $s=0.58$), while $s > 1$ forces $S$ to be an exact IS. Algebraic separation is $\sigma_2(u_1(C_7)) = s_2 = 2.246980 > 1$ vs negative Galois conjugates on $C_5, P_{13}, P_{17}$. |
| **`M111.T2.6`** | **`conjecture`** | **Surviving Open Lemma (`Uniform Exterior-Excess Deficit` / Copositivity `Open Lemma T2`):** Existence of $s \in (u_1(C_7), s_2]$ and uniform $\varepsilon(s) > 0$ forcing $E_{\mathrm{ext}}(p_n^*) \le \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*) - \varepsilon(s)$ for all $n \ge 1$ (equivalently $m_n(s) \ge \vartheta_7^{-n} e^{\varepsilon n}$, i.e. $L^*(s) < \vartheta_7$), which implies $\Theta(C_7) \le L^*(s) < \vartheta_7$. |

---

## 1. Audit-Verified 5-Line End-to-End Skeleton (`Track 2: S1 <-> S6`)

1. **`[proved (written proof, independently reviewed)]` (Box-Simplex & Spectral Trade-Off):**
   For every $n \ge 1$ and $s > u_1(C_7)$, $-J_s^{\mathrm{box}}(n) = 1/m_n(s)$ identically (`Theorem 0`), every local KKT point $p_n^*$ of $m_n(s)$ satisfies Support-PSD $(K_s^{\otimes n})_{S \times S} \succeq 0$ (forbidding $P_6 \to P_2$ runs across $(u_1, 1]$; forcing $S$ to be an exact IS for $s > 1$) and Exterior KKT $g_s^* \ge 1$, and every $I \in \mathcal{I}(C_7^{\boxtimes n})$ obeys the exact trade-off $\mathrm{gap}(I) = J\mathrm{gain}_s(I) + \mathrm{sgap}_n(s) \ge \mathrm{sgap}_n(s)$.
2. **`[proved]` (Exact Fiber Decompositions) / `[refuted]` (Fixed-$b$ Standalone Closure):**
   Point-fiber conditioning yields the exact order-free DTC identity $n\Delta_{\mathrm{dec}}(n) = \sum_{j=1}^m [L\,\mathbb{E}[\Delta_{\mathrm{dec}}^{(L)}(F_j(X_{j^c}))] - I(X_j; X_{>j} \mid Y, X_{<j})]$ (`tighter` than Opus's Shearer-slack $L_B$ by $\mathrm{TC}(\cdot \mid Y) \ge 0$), and edge-box conditioning yields $n\Delta_{\mathrm{dec}}(n) = \mathrm{TC}(\cdot \mid Y) + \sum_{j=1}^m [L\,\mathbb{E}[\Delta_{\mathrm{dec}}^{(L)}(M_j(U_{j^c}))] - \mathrm{leak}_j^{\mathrm{box}}]$. However, fixed-$b$ point-fiber closure is **refuted** by $7^b(\vartheta_7/7)^n \to 0$ singleton collapse and `C5_4_KF` ($\mathrm{leak}(2) = \frac{4}{5}c_5 = 0.212806$), and edge-box closure hits the `I_5^{\otimes m}` cancellation (`0.074426`) and $(2\vartheta_7/7)^n \to 0$ dilution.
3. **`[proved (written proof, independently reviewed)]` (Exact $s$-Tilting & Self-Edge Floor):**
   At every KKT minimizer $p_n^*$ of $m_n(s)$ ($s > u_1(C_7)$), $\Delta_{\mathrm{dec}}(p_n^*)$ cancels out to give $\mathrm{sgap}_n(s) + E_{\mathrm{ext}}(p_n^*) = \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*)$ while spectral PSD of $K_{u_1}^{\otimes n}$ forces $\mathrm{sgap}_n(s) \ge D_{\mathrm{cov}}(p_n^*) + \frac{1}{n}\ln R_s(p_n^*) \ge D_{\mathrm{cov}}(p_n^*) + \frac{\ln(s/u_1)}{n}\mathbb{E}_{\tilde{\mu}_{u_1}}[d_H(X,X')]$, eliminating smooth/non-IS `f_sharp` extremals with $\Omega(1)$ internal edge weight.
4. **`[conjecture]` (Surviving Open Lemma — Uniform Exterior-Excess Deficit / Copositivity `Open Lemma T2`):**
   Establish $\exists s \in (u_1(C_7), s_2],\; \varepsilon(s) > 0$ independent of $n$ such that $E_{\mathrm{ext}}(p_n^*) \le \Phi_s(p_n^*) + D_{\mathrm{cov}}(p_n^*) - \varepsilon(s)$ (equivalently $m_n(s) \ge \vartheta_7^{-n} e^{\varepsilon(s) n}$ via copositivity / multi-point $C_7^{\boxtimes n}$ geometry beyond single-point Galois non-integrality $\sigma_2(u_1) = s_2 > 1$, whose 1-vertex beta-expansion error decays as $O(u_1^n)$).
5. **`[proved]` (Conditional Closure: Line 4 $\implies \Theta(C_7) < \vartheta_7$):**
   Line 4 forces $\mathrm{sgap}_\infty(s) \ge \varepsilon(s) > 0$, hence $\Theta(C_7) \le L^*(s) \le \vartheta_7 e^{-\varepsilon(s)} < \vartheta_7$.

---

## 2. Paper 2 `J_s^box(n)`, Theorem 0, & Signed Perturbation Audit

### 2.1 Theorem 0: Exact Box–Simplex Equivalence (`proved`)
For any graph $G$ with $K_s = I + s A_G \ge 0$ entrywise ($s \ge 0$) and unit diagonal, any KKT point $p^*$ of $m_n(s) = \min_{p\in\Delta} p^\top K_s^{\otimes n} p$ satisfies $p^*(x) \le (K_s^{\otimes n} p^*)(x) = m_n(s)$ on $S = \mathrm{supp}(p^*)$, so $f^* := p^*/m_n(s) \in [0, 1]^V$ **automatically**. Consequently the upper box constraint $f \le 1$ is globally inactive at optimality, giving $-J_s^{\mathrm{box}}(n) = 1/m_n(s) \in [\alpha(C_7^{\boxtimes n}), \vartheta_7^n]$ identically for all $n \ge 1, s \ge u_1$, and $\Delta_n(s) = H(p^*) + \ln m_n(s) = \mathbb{E}_{p^*}[-\ln f^*]$.
- **Move 110 Correction (`computer-assisted (exact arithmetic)`):** On $C_7^3$ at $s = 29/50 = 0.58$, initializing L-BFGS-B from $\mathbf{1}_{I_{33}} + 0.05\,\mathbf{1}_{H_{0.58}}$ locates a `79`-vertex KKT support (`max_line_run = 4`, `min_eig(K_S) = 0.017271 > 0`, `4` isolated vertices where $f^* = 1$). Exact `Fraction` evaluation yields $m_3(29/50) \le 0.028122564857 \implies 1/m_3(0.58) \ge 35.5586343235$, strictly refuting Move 110's local minimum `35.5509` (`|supp|=78`). At $s=0.60$, `neg_J = 34.912964` (`|supp|=68`) also improves Move 110's `34.86328`.

### 2.2 Closed-Form 2-Direction Perturbations & Three Primal Obstructions (`proved`)
For any $H \subseteq V \setminus I_n$, restricting $J_s$ to $\mathrm{span}\{\mathbf{1}_{I_n}, \mathbf{1}_H\}$ with $P_H = \langle \mathbf{1}_{I_n}, K_s^{\otimes n}\mathbf{1}_H\rangle$, $E_H = \langle \mathbf{1}_H, K_s^{\otimes n}\mathbf{1}_H\rangle$, $D_H = |H| - P_H$ gives the exact interior gain $-J_{\mathrm{span}} = |I_n|(1 + D_H^2/(|I_n| E_H - P_H^2))$.
- **Scalar Collapse ($H = V \setminus I_n$):** The exact threshold is $s_{\mathrm{crit}}(I_n) = \frac{7|I_n|^{-1/n} - 1}{2}$ (`0.574323` on `I_367`). Below $s_{\mathrm{crit}}$ ($s=0.56$), $-J_{\mathrm{span}} = (7/2.12)^5 = 392.4740$ (uniform collapse); above $s_{\mathrm{crit}}$ ($s=0.58, 0.60, 0.65$), $\delta J \equiv 0$ identically. On $C_5^2$ inside $I_{\mathrm{sep}}$ ($s = 0.58 < u_1(C_5)$), $K_s(C_5) \succ 0$ causes spurious uniform gain `(5/2.16)^2 = 5.358368 > 5`, whereas for $s = 0.65 > u_1(C_5)$, `C5_2` and `C5_4_KF` have `0` holes and $\delta J = 0$.
- **Hole-Targeted Decay ($H = \{\psi_s < 1\} \setminus I_n$):** At $s = 0.58$, $\mathbb{E}_{\mathrm{Unif}}[\psi_s] = |I_n|/\rho_7(s)^n$ crosses $1$ between `I_108` (`0.979`) and `I_367` (`1.027`), pushing holes into a sparse lower tail with high self-energy $E_H$ and driving `-J/M` down `1.04513 (I_33) -> 1.03981 (I_108) -> 1.01325 (I_367)`.
- **Three Primal Obstructions to $-J_s^{\mathrm{box}}(n) \ge e^{cn}|I_n|$:** (O1) Support-expansion / Cauchy–Schwarz $-J_s(f) \le 2|\mathrm{supp}(f)|$ and $\le (L+1)\alpha$ for $(L+1)$-layer supports; (O2) **Translation-Invariant $W_s$-Domination No-Go (`proved`):** convolving $K_s^{\otimes n}$ with the Lovász–Schrijver autocorrelation $r_{\mathrm{LS}}(a) = \frac{1}{7}(1 + 2u_1\cos\frac{6\pi a}{7})$ gives $w_s(a) = \vartheta_7^{-1} + \frac{2(s-u_1)}{7}(1-\cos\frac{6\pi a}{7}) \ge \vartheta_7^{-1}$ entrywise for all $s \ge u_1$ (and circulant DNN LP collapses to $\vartheta_7^d$ exactly: `3.3177, 11.0069, 36.5173`); (O3) Trade-off $\mathrm{gap}(I) = J\mathrm{gain}_s(I) + \mathrm{sgap}_n(s)$ bounds any gain by $\mathrm{gap}(I) - \mathrm{sgap}_n(s)$, while single-point Galois $|\psi - 1| \ge \frac{1}{4}(u_1/4)^n$ loses by $24.6^n$.

---

## 3. Baire Persistence Audit on $\mathbb{Z}_7^{\mathbb{N}}$, Repair A, & Repair B

### 3.1 Four Exact Obstructions to Lifting Paper 1 (`regular.tex`) to $\mathbb{Z}_7^{\mathbb{N}}$ (`refuted`)
1. **Empty Interior (`F1`):** Because the strong-product edge relation closes onto the diagonal in product topology, every independent set $K \subset \mathbb{Z}_7^{\mathbb{N}}$ with the Baire property is meager ($\mathrm{int}(K) = \emptyset \implies \overline{\mathrm{int}(K)} = \emptyset$).
2. **$\mu$-Nullity & Zero Density (`F2`):** $|I_n|/7^n \le 0.474^n \to 0$ and $\langle \mathbf{1}_A, T_{u_1}\mathbf{1}_A\rangle = 0 \implies \mu(A) = 0$.
3. **Kakutani Singularity & Non-Compactness (`F3`):** Normalized wake noise $\nu_1$ has support $\{-1,0,1\}$ with 1D Hellinger affinity $\frac{1 + 2\sqrt{u_1}}{\sqrt{7(1+2u_1)}} = 0.647891 < 1$, so $(\bar{K}_{u_1}^{\otimes \mathbb{N}})^m \perp \mu$ for every finite $m$ (no $L^1$ smoothing), and infinite eigenvalue multiplicity prevents weak-* closure of $f S f = 0$.
4. **Non-Closedness of $E_\infty$ (`F4`):** $E_\infty$ has Haar measure $0$, so Portmanteau fails to preserve independence under weak-* limits.

### 3.2 Repair A (Edge-Box Fibers) vs. Point-Fibers (`check_track2_split_wake_jsbox.py`)
Verified exact DTC identity, Han monotonicity $E_{\mathrm{fib}}(1) \ge E_{\mathrm{fib}}(2) \ge \Delta_{\mathrm{dec}}$, and Repair A box-fiber identity across all benchmarks:
- `C5_2`: `Delta_dec = 0.0`, `b=1` `E_fib = 0.266007 = leak_pt` (`Opus = 0.532015`, Shearer slack `0.266007`); `E_box = 0.074426 = leak_box_net`.
- `C5_4_KF`: `Delta_dec = 0.0`, `b=2` `E_fib = 0.212806 = 4/5 * c_5 = leak_pt`, `E_box = 0.060203 = leak_box_net`.
- `C5_tree5 -> tree7 -> tree9`: Split-Wake `gap = 0.022314 -> 0.015939 -> 0.012397` ($O(1/d) \to 0$); `C5_tree5 b=1` `leak_pt = 4/5 * c_5 = 0.212806`.
- `I_10 -> I_33 -> I_108 -> I_367` (`b=1`): `E_fib_pt` climbs `0.2186 -> 0.2545 -> 0.2920 -> 0.3054` (`97.6%` singletons); Repair A keeps `E_w|M| = 2.647` on `I_367` (`8.633` at `b=2`) and cuts `leak_net` `3.3x` (`0.2885 -> 0.0872` at `b=1`; `0.2698 -> 0.0582` at `b=2`). Yet any memoryless conditioning channel obeys the **Clique-vs.-Neighborhood Diameter Dichotomy** (`diam <= 1` leaves `0.074426` on $I_5^{\otimes m}$ and $(2\vartheta_7/7)^n$ dilution; `diam >= 2` yields `{0,2,3}` non-IS on $I_5$).

### 3.3 Repair B (`s`-Tilting Budget & Spectral Floor on $(u_1, s_2]$)
Exact $s$-tilting identity $\mathrm{sgap}_n(s) + E_{\mathrm{ext}}(p^*) = \Phi_s(p^*) + D_{\mathrm{cov}}(p^*)$ and spectral floor $\mathrm{sgap}_n(s) \ge D_{\mathrm{cov}}(p^*) + \frac{1}{n}\ln R_s(p^*)$ hold to `<= 4.44e-16` across $d=1,2,3$ and $s \in [0.56, 1.05]$:
- `d=1, s=0.58`: `neg_J = 3.283693`, `sgap = 0.010293`, `Phi_s = 0.023322`, `D_cov = 0.000077`, `E_ext = 0.013105`, `lnRs_d = 0.010074` (`97.9%` of `sgap`), **`Delta_dec(p_1^*) = -0.319847 < 0`**.
- `d=2, s=0.58`: `neg_J = 10.838301`, `sgap = 0.007719`, `Phi_s = 0.023334`, `E_ext = 0.015709`, `lnRs_d = 0.007104`. (`s=1.05`: `neg_J = 10.0`, `supp = 10` exact IS, `Delta_dec = 0.035906`.)
- `d=3, s=0.58`: `neg_J = 35.558634`, `sgap = 0.008868`, `Phi_s = 0.023361`, `D_cov = 0.000133`, `E_ext = 0.014627`, `lnRs_d = 0.007719`. (`s=1.05`: `neg_J = 33.0`, `supp = 33` exact IS, `Delta_dec = 0.029221`.)
- **Algebraic Separation & Surviving Single-Point Gap:** $C_5^{2m}, C_5^4\text{\_KF}, P_{13}^2, P_{17}^2$ satisfy Support-PSD, Exterior KKT ($g_s^* = s + \frac{q-1}{4}s^2 > 1$), and $s$-tilting with $\mathrm{sgap} = 0$ via negative Galois conjugates, whereas $C_7$ has $\sigma_2(u_1) = s_2 = 2.246980 > 1$. However, single-point beta-expansion $\sum_{k=1}^n c_k u_1^k \ge 1$ achieves excess `0.03385 (n=3), 0.01043 (n=5)` $< u_1^n$, proving multi-point $C_7^{\boxtimes n}$ geometry is mandatory for `Open Lemma T2`.

---

## 4. Full Calibration Gauntlet (`PASS` — `check_track2_split_wake_jsbox.py`)

| Control | Reference | Track 2 Verified Result | Status |
|---|---|---|---|
| `K_1, K_m_bar, C_5, W32.3` | `calibration_suite.py` | `selftest = PASS`; `W32.3` strict `3.28 -> 2.134146` in `(2.109916, sqrt(5)]` | **PASS** |
| `C_5^2`, `C_5^4_KF` | `M=5, 25`; $\Theta=\sqrt{5}$ | `s=0.58` spurious uniform `5.358368`; `s=0.65` exact `-J=5,25`, `holes=0`, `sgap=0`; `C5_4_KF b=2` `leak=0.8*c_5` | **PASS (exact)** |
| `C5_tree5/7/9` + `d=20` tree | `50v, 250v, 1250v` sparse | Block-factored Split-Wake `0.0223 -> 0.0159 -> 0.0124`; `d=20 mu = 3.3286 > 1` | **PASS (exact)** |
| Paley `P_13^2`, `P_17^2` | $\alpha=3$, $\Theta=\vartheta=\sqrt{p}$ | Exact `g_s* = s + 3s^2 = 1.5892` (`156` ext) and `s + 4s^2 = 1.9256` (`272` ext) at `s=0.58`; `-J=13, 17` | **PASS (exact)** |
| `G_27`, `P_6`, `H_8` | `rk=7`, `vt=9, 3, 3.301694` | `G_27`: `-J(0.2)=9, -J(0.58)=6.3291 < 7, -J(1)=6`; `P_6=3.0, H_8=3.0` at `s=1` | **PASS** |
| `C_9^{\boxtimes 3}` (`729v`) | Sparse 4-pt IS witness | Zero-conflict IS verified; `psi^{(9)}(0) = 1.000000000000`; Split-Wake `0.777105 + 0.233289 = 1.010394` | **PASS (exact)** |
| `C_7^{1..5}` (`I_3..I_367`) | Lean 4 `0`-conflict sets | Exact `s_crit`, hole ratios, `C_7^3 s=29/50` CA `1/m_3 >= 35.5586343235`, DNN `vt_7^d`, `s`-tilting `<= 4.44e-16` | **PASS (exact)** |

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/checks/check_track2_split_wake_jsbox.py
```
