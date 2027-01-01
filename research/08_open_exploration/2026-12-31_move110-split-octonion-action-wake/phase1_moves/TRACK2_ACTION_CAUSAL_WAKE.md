# Move 110 Track 2 (`S1 <-> S6`) — Axis-Preserving Split-Lagrangian Action ($T - V$) & Disconnected-Splash Causal-Wake Dynamics on `L*`

**Campaign:** Move 110 (`2026-12-31_move110-split-octonion-action-wake`) · **Track 2 (`S1 <-> S6`):** Axis-Preserving Split-Lagrangian Action & Virial ($T - V$) Along `S1` Flow $s \in [u_1, 1]$, Codewords-as-Functions $F_x$, & Disconnected-Splash Causal-Wake Lift $C_7 \hookrightarrow C_8$ vs. $C_5 \hookrightarrow C_6$.
**Corridor (UNCHANGED):** $3.258858884021 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Baseline Commit:** `d16425dde618712af3f6388b72d2a04a9b607520`
**Standalone Verifier:** [`checks/check_track2_action_wake.py`](../checks/check_track2_action_wake.py) $\to$ [`data/track2_action_wake.json`](../data/track2_action_wake.json) (`PASS` under single-threaded `python3 -B -W error`, `N <= 500` dense `float64` cap, sparse/block-factored checks for `C5_tree7`/`C5_tree9`, zero `sympy`/`ortools`/`multiprocessing`).
**Cross-Family Constructive Duels:** 2 rounds of inline read-only cross-family duels (`gemini-4-neon-high` $\times$ `claude-opus-5-5-high`) in isolated `mktemp -d` directories (zero raw transcripts in Git).

---

## 0. Prior-Art Lookup, Closed Assumptions Broken, & Executive Verdict

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`Stage 29` (`00_GRAND_HISTORY_POSTMORTEM.md`, `DEAD_ENDS_REGISTRY.md`):** Bare Gromov symplectic width/shearing $c_G(\widetilde{\mathrm{TH}} \times \widetilde{\mathrm{TH}}^\circ) \equiv 4$ collapses because linear symplectic transformations mix coordinate axes (`[0,1]^2 -> [0, eps] x [0, 1/eps]`) and destroy the coordinate-wise $L_\infty$ unit-cube product foliation of $C_7^{\boxtimes n}$.
- **`Stage 27` Barrier `B11` (`harmonic_proposals.md` Thm H2.2):** The radius-2 ball $P_5 = \{-2,-1,0,1,2\}$ embeds isometrically into bipartite $C_6$ (omitting state `3`), forcing $Q_{P_5}^{w_*}(a_*) \equiv 1$; any single-ball / $P_5^{\boxtimes n}$ local operator cannot separate $C_7$ from $C_6$.
- **`Move 104–106` & `Move 108` (`TRACKB_ACTUAL_SET_CONTRADICTION.md`):** Static 2-point correlations (`3pt`, `4pt`) collapse to $\vartheta_7$; Move 108 proved the exact all-$n$ $C_7$ Conservation Law $\vartheta_7\eta + \sum_{r\ge 2}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.09783468$ (vanishing identically on $C_5^{2m}$ and `C_5` `RADIUS` trees).
- **`Move 109` Track 1 (`TRACK1_CONSERVATION_REALIZABILITY.md`):** Refuted `(1-t)g* + t \delta_0` for all $t \in [0,1)$, built $S_{\mathrm{3col}}$ counter-models `g_ext` and Opus `f♯` (which refute any functional linear in $A_I$), and reduced $\Theta(C_7) < \vartheta_7$ to open lemma **`L*`** via the `S6 -> S1` Binomial Bridge and KKT Markov kernel $Q_X$.
- **Zero Prior Hits:** Formalizing codewords $x \in I_n$ as **generator operators / functions** $F_x$ under the prime-to-composite lift $C_7 \hookrightarrow C_8$ ($\mathbb{Z}_7^n \hookrightarrow \mathbb{Z}_8^n$, state `7` empty) with disconnected splash $S_8(I_n) := (I_n + \{0,1\}^n) \cap (\mathbb{Z}_8^n \setminus \{0..6\}^n)$ and testing $T - V$ causal-wake dynamics against `g_ext`/`f♯`, `C_5 \hookrightarrow C_6`, `C_5^4` KF, `C_5` `RADIUS` trees, `G_27`, and Paley `P_13, P_17` had zero prior hits.

### 0.2 Honest Executive Verdict

| ID / Theorem | Rigor Status | Headline Finding |
|---|---|---|
| **`T2A-KKT-PSD` (`S1` KKT Support PSD & Support-Run Exclusion)** | **`proved (written proof, independently reviewed)`** | On every local minimizer $p_n(s)$ with support $S$, $(K_s^{\otimes n})_{S\times S} \succeq 0$ (even though $K_s^{\otimes n}$ is indefinite on $\mathbb{Z}_7^n$ for $s > u_1$), $\sigma(Q) \subset [0,1]$, $T_{\mathrm{Dir}}(p;s) = (1-\cos\frac{2\pi}{7})\mu(s)$, and $S$ forbids $m$-runs on any coordinate line once $s > \frac{1}{2\cos(\pi/(m+1))}$ (no 6-run for $s > u_1$; no 5-run for $s > 1/\sqrt{3}$). |
| **`T2A-TV-TAUTOLOGY` (2-Point $T - V$, Virial, & Le Chatelier)** | **`refuted`** | Gibbs variational identity $\ln m_n(s) = -\beta n\mu(s) - \mathbb{E}_p[D_{\mathrm{KL}}(Q_X \| p)]$ ($\beta = \ln(1/s)$), Le Chatelier $\Phi_n''(\beta) = \frac{1}{n}\mathrm{Var}(d_H) - \frac{2}{n}\langle \dot{\ell}, Q\dot{\ell}\rangle_p$, and $u_1$-Virial $\mu_p(u_1^+) = T_0 - V_1(p)$ depend purely on pair statistics (and $m_n(e^{-\beta})$ is neither convex nor concave), giving `0` against Opus `f♯`. |
| **`T2A-RG-REFUTED` (Robust Gap `RG` & `PSD-RG_s`)** | **`refuted`** | Although `RG(eps_0, c)` ($\mathbf{p}^\top K_{u_1}^{\otimes n}\mathbf{p} \le \vartheta_7^{-n} e^{\varepsilon_0 n} \implies H(p) \ge n(\ln\vartheta_7 + c)$) implies `L*` on $[u_1, s_2]$, the **Empirical Compression Lemma** unconditionally refutes `RG(eps_0, c)` for every $\varepsilon_0 > 0, c > 0$ (random $M = \lceil n\vartheta_7^n\rceil$ uniform points achieve $(1+1/n)\vartheta_7^{-n}$ and $H \le n\ln\vartheta_7 + \ln n + 1$), and refutes `PSD-RG_s` whenever $\varepsilon_0 > \ln(\vartheta_7 \Lambda(s))$ (vacuous below). |
| **`T2A-A3-CODES` (Linear 3-Class Codes $A_3(n)$)** | **`computer-assisted (exact arithmetic)`** | Exhaustive search proves **$A_3(6) = 2$** and **$A_3(8) = 2 < 3$** (ruling out $343$ codewords allowed by Lovász in $(\overline{C_7})^{\boxtimes 8}$), while GV rate is $1-\log_7 5 \approx 0.17291$, nonlinear $\{0,3\}^n$ gives $\log_7 2 \approx 0.35621$, and asymptotic $\rho_3 = \log_7\Theta_{\mathrm{lin}}(\overline{C_7}) < 1-\log_7\vartheta_7 = 0.38370132$ remains **`conjecture`** (`open`). |
| **`T2B-NAIVE-SPLASH-KILLED` (Forward/Symmetric $C_7 \hookrightarrow C_8$ Splash)** | **`refuted`** | Forward splash $\|S_8(I_n)\| = 2^n\|I_n\| - \sum_{x\in I_n} 2^{n-b(x)}$ has zero folded re-absorption collision ($=0$ identically) and grows exponentially on $C_5 \hookrightarrow C_6$; all quadratic $L^2$/Walsh wake energies fail `C_5 -> C_6` AND are linear in $A_I$ (`f♯` + `B11`); Wake No-Go forces $s \le u_1$; Schur complement of state `7` in $W_s^{(8)}$ rotation-averages to $(1-2s^2/7)K_{s'}$ with $s' = (6s-s^2)/(7-2s^2)$, proving symmetric $C_8$ wake is just reparametrized $C_7$ flow (`s_* = 0.639949 -> u_1`). |
| **`T2B-SPLIT-WAKE-GALOIS` (Constructive Split-Wake Conservation + Galois Non-Tiling)** | **`proved (written proof, independently reviewed)`** + **`computer-assisted (exact arithmetic)`** | Exact all-$n$ identity $\ln\vartheta_k - \frac{1}{n}\ln\|I_n\| = V_{\mathrm{wake}} + \Delta_{\mathrm{dec}}$ ($V_{\mathrm{wake}} = \ln k - \frac{1}{n}H(Y)$, $\Delta_{\mathrm{dec}} = c_k - \frac{1}{n}H(X\mid Y)$ on the $u_1$-wake channel) vanishes identically (`0.0`) on $C_5^{2m}$, $C_5^4$ KF, Paley $P_{13}^2$, $P_{17}^2$, and $O(1/d)$ on `C5_tree5/7/9`. All-$n$ Galois Non-Tiling proves $\psi^{(7)}(z) \neq 1$ for every $z \notin I_n$ on $C_7$ (while $C_9^{\boxtimes 3}$ refutes `"all odd k >= 7"`), with exact norm bound $\ge \frac{1}{4}(u_1/4)^n \approx 0.25 \cdot 7.208^{-n}$. |
| **`T2-OPEN-LSTAR-EQUIVOCATION` (`Delta_dec >= c > 0` / `L*(s)`)** | **`conjecture`** | Proving a uniform rate-level gap $\liminf (\Delta_{\mathrm{dec}} + V_{\mathrm{wake}}) \ge c > 0$ (channel equivocation deficit, carrying `92.9%` on `I_367`) or `L*(s)` via 1st-order exterior KKT covering $(K_s^{\otimes n} p)(z) \ge m_n(s)$ remains **open** and exact-equivalent to $\Theta(C_7) < \vartheta(C_7)$. |

---

## 1. Mandatory 5-Line End-to-End All-$n$ Proof Skeletons

### Skeleton (2a) — Axis-Preserving Split-Lagrangian `S1` Flow (`lines 1–4 PROVED, line 5 OPEN`)
1. **`[PROVED all n]`** Because $K_s^{\otimes n} = (I+sA_{C_7})^{\otimes n}$ preserves the $(\mathrm{Dih}_7)^n \rtimes S_n$ coordinate foliation (avoiding Stage 29 shearing), Motzkin–Straus and Danskin give $\ln\vartheta_7 - \frac{1}{n}\ln\alpha(C_7^{\boxtimes n}) = \int_{u_1}^1 \frac{\mu_n(s)}{s}\,ds$, where $\mu_n(s) = \frac{s}{n}\partial_s \ln m_n(s) = \frac{1}{n}\mathbb{E}[d_H(X,Y)]$ under the KKT Markov kernel $Q_x(y) = s^{d_H(x,y)}p(y)/m_n(s)$ on $S = \mathrm{supp}(p_n(s))$.
2. **`[PROVED all n]`** KKT optimality forces $(K_s^{\otimes n})_{S\times S} \succeq 0$, $\sigma(Q) \subset [0,1]$, $T_{\mathrm{Dir}} = (1-\cos\frac{2\pi}{7})\mu_n(s)$, and the sharp KL–Legendre entropy bound $\Delta_n^{\mathrm{ent}}(p_n(s); s) = \frac{1}{n}(H(p_n)+\ln m_n(s)) \le h_2(\mu_n(s)) + \mu_n(s)\ln(2s)$ (with failure $\Delta_n^{\mathrm{ent}} \to 0$ equivalent to $\varepsilon$-soft-code minimizers: $H - H_2 = o(n)$ and $\mathrm{off}_s(p)/\|p\|_2^2 \le e^{o(n)}$).
3. **`[PROVED all n]`** If $\Delta_n^{\mathrm{ent}}(p_n(s); s) \ge c > 0$ a.e. on $[s_1, s_2] \subset [u_1, 1]$ (`L*`), then inverting $h_2(\mu_c) + \mu_c\ln(2s_2) = c - o(1)$ forces $\mu_n(s) \ge \mu_c > 0$ on $[s_1, s_2]$.
4. **`[PROVED conditional on L*]`** Integrating $\frac{\mu_n(s)}{s}$ across $[s_1, s_2]$ yields $m_n(1) \ge m_n(s_2) \ge \vartheta_7^{-n}(s_2/s_1)^{n\mu_c}$, hence $\Theta(C_7) \le \vartheta_7 (s_1/s_2)^{\mu_c} < \vartheta_7$.
5. **`[OPEN STEP]`** Derive $\Delta_n^{\mathrm{ent}}(p_n(s); s) \ge c > 0$ on $[s_1, s_2]$ (or $\int_{u_1}^1 \frac{\mu_n(s)}{s}\,ds \ge c > 0$) using **exact 1st-order exterior KKT covering** $(K_s^{\otimes n} p)(z) \ge m_n(s)$ for $z \notin S$ — because all 2-point $T-V$ identities are blocked by `f♯` and all energy-only / support-PSD `RG` inequalities are refuted by Empirical Compression. *(Calibration Gate: vanishes identically on $C_5^{2m}$, `C_5^4` KF, and Paley $P_{13}, P_{17}$ where $m_n(s) = \vartheta^{-n}$ for all $s \ge u_1$.)*

### Skeleton (2b) — Re-Absorbed Split-Wake Equivocation & Galois Non-Tiling (`lines 1–3, 5 PROVED, line 4 OPEN`)
1. **`[PROVED all n]`** Embedding $I_n \subset \{0..6\}^n \subset \mathbb{Z}_8^n$ makes forward cubes $x + \{0,1\}^n$ disjoint and folded re-absorption collision identically `0`, while naive $L^2$/Walsh splash energies fail `C_5 -> C_6` and reduce to `f♯`/`B11` + reparametrized $C_7$ flow $s'(s) = \frac{6s-s^2}{7-2s^2}$. Replacing $L^2$ splash by the nonlinear $u_1$-wake channel $Y = X + N \pmod 7$ ($X \sim \mathrm{Unif}(I_n)$, $P(N_i=0) = \frac{1}{1+2u_1}, P(N_i=\pm 1) = \frac{u_1}{1+2u_1}$) yields the exact all-$n$ conservation law:
   $$G_n := \ln\vartheta_7 - \frac{1}{n}\ln|I_n| = \underbrace{\big(\ln 7 - \tfrac{1}{n}H(Y)\big)}_{V_{\mathrm{wake}}(I_n) \ge 0} + \underbrace{\big(c_7 - \tfrac{1}{n}H(X\mid Y)\big)}_{\Delta_{\mathrm{dec}}(I_n) \ge 0}, \qquad c_7 = \frac{2u_1}{1+2u_1}\ln\frac{1}{u_1} = 0.309770.$$
2. **`[PROVED all n]`** For $C_7$ ($k=7$), every exterior point $z \in \mathbb{Z}_7^n \setminus I_n$ satisfies $\psi^{(7)}(z) = \sum_{d\ge 1} c_d(z) u_1^d \neq 1$ (since the positive Pisot conjugate $x_3 = \frac{1}{2\cos(3\pi/7)} = 2.246980 > 1$ forces $Q_z(x_3) \ge x_3 > 1$), separating every actual $\{0,1\}$ $I_n$ from `f♯` (`Var=0`), with pointwise norm lower bound $|\psi^{(7)}(z) - 1| \ge \frac{1}{4}(u_1/4)^n \approx 0.25 \cdot 7.208^{-n}$.
3. **`[PROVED all n]`** Conversely, on $C_5^{2m}$, `C_5^4` KF, and Paley $P_{13}^2, P_{17}^2$, $u_1 + \frac{q-1}{4}u_1^2 = 1$ (negative Galois conjugate) gives $\psi \equiv 1$ identically, so $V_{\mathrm{wake}} \equiv 0$ and $\Delta_{\mathrm{dec}} \equiv 0$ (and $O(1/d) \to 0$ on odd `C_5` `RADIUS` trees).
4. **`[OPEN STEP]`** Upgrade pointwise non-tiling to a rate-level equivocation deficit $\liminf_{n\to\infty}(V_{\mathrm{wake}}(I_n^*) + \Delta_{\mathrm{dec}}(I_n^*)) \ge c > 0$ (specifically $\Delta_{\mathrm{dec}} = c_7 - \frac{1}{n}H(X\mid Y) \ge c > 0$, equivalent to $\mathrm{Var}_z((K_{u_1}^{1/2})^{\otimes n}\mathbf{1}_{I_n}/\bar{\Psi}) \ge e^{cn} - 1$).
5. **`[PROVED conditional on Step 4]`** Since $\Theta(C_7) = \vartheta_7 \exp(-\lim G_n)$, Step 4 immediately forces $\Theta(C_7) \le \vartheta_7 e^{-c} < \vartheta_7$.

---

## 2. Target (2a): Axis-Preserving Split-Lagrangian Action, KKT Positivity, & `RG` Refutation

### 2.1 Exact KKT Spectral Positivity, Support-Run Exclusion, & `S1` Flow (`proved (written proof, independently reviewed)`)
Let $K_s = I + s A_{C_7}$ ($s \in [u_1, 1]$) and let $p = p_n(s) \in \arg\min_{p\in\Delta(\mathbb{Z}_7^n)} p^\top K_s^{\otimes n} p$ with support $S = \mathrm{supp}(p)$ and value $m_n(s)$.
1. **KKT Support PSD (`T2A-KKT-PSD`):** First-order KKT gives $(K_s^{\otimes n} p)_x = m_n(s)$ on $S$ and $\ge m_n(s)$ off $S$. Second-order KKT gives $v^\top (K_s^{\otimes n})_{S\times S} v \ge 0$ on $\mathbf{1}_S^\top v = 0$. Writing any $w \in \mathbb{R}^S$ as $w = c\, p|_S + v$ ($c = \mathbf{1}_S^\top w$, $\mathbf{1}_S^\top v = 0$), the cross term $2c m_n(s)(\mathbf{1}_S^\top v)$ vanishes, leaving $w^\top (K_s^{\otimes n})_{S\times S} w = c^2 m_n(s) + v^\top (K_s^{\otimes n})_{S\times S} v \ge 0$. Thus $(K_s^{\otimes n})_{S\times S} \succeq 0$ on $L^2(S,p)$ even though $K_s^{\otimes n}$ is indefinite on $\mathbb{Z}_7^n$ for $s > u_1$.
2. **Markov Kernel Spectrum & Dirichlet Kinetic Energy:** $Q_x(y) := \mathbf{1}_{d_\infty(x,y)\le 1} s^{d_H(x,y)} p(y)/m_n(s)$ is self-adjoint and PSD on $L^2(S,p)$ with $\sigma(Q) \subset [0,1]$, forcing $0 \le \mathcal{E}_Q(f,f) \le \mathrm{Var}_p(f)$ and exact character kinetic energy $T_{\mathrm{Dir}}(p;s) := \frac{1}{n}\sum_{j=1}^n \mathcal{E}_Q(\omega_7^{x_j}, \omega_7^{x_j}) = (1-\cos\frac{2\pi}{7})\mu_n(s)$ (verified to `<= 2.78e-17` on $C_7^{1,2,3}$).
3. **Support-Run Exclusion (`proved all n`):** Any consecutive run of $m$ support points along a coordinate line gives principal block $I + s A_{P_m}$ with $\lambda_{\min} = 1 - 2s\cos(\frac{\pi}{m+1})$, so $(K_s^{\otimes n})_{S\times S} \succeq 0$ forbids $m$-runs whenever $s > \frac{1}{2\cos(\pi/(m+1))}$: no 6-run for $s > u_1$, no 5-run for $s > 1/\sqrt{3} = 0.57735$, no 4-run for $s > 1/\phi = 0.61803$ (verified: $C_7^2$ `max_line_run = 3` at $s=0.58, 0.60$, `2` at $s\ge 0.65$; $C_7^3$ `max_line_run = 4` at $s=0.58, 0.60$). However, this acts per coordinate line (`<= 5 * 7^{n-1}`), yielding no exponential rate bound.
4. **Verified `C_7^1..3` Flow & $N\le 500$ KKT Checks:**
   - $C_7^1$ matches exact piecewise analytical law: $m_1(s) = \frac{1+s-s^2}{5-s-s^2}$ on $[u_1, 1/\phi]$ (`|supp|=5`) and $\frac{1+s}{4+2s}$ on $[1/\phi, 1]$ (`|supp|=4`).
   - $C_7^2$ (`N=49`) at $s=0.58$: $m_2^{-1/2} = 3.292157$, $\Delta_2^{\mathrm{ent}} = 0.197340$, $\mu_2 = 0.164687$, `|supp|=20`, $\lambda_{\min}(K_S) = 0.10974$.
   - $C_7^3$ (`N=343`) at $s=0.58$: $m_3^{-1/3} = 3.288140$, $\Delta_3^{\mathrm{ent}} = 0.194653$, $\mu_3 = 0.182196$, `|supp|=78`, $\lambda_{\min}(K_S) = 0.02085$, `kkt_stat_err = 1.56e-16`, `gibbs_err = 1.33e-15`. (Notice $n\Phi_n$ is subadditive, so finite-$n$ variations do not directly bound the limit.)
   - $C_5^2$ (`N=25`) for $s \in [u_1(C_5), 1]$: exact $m_2(s) = 1/5$, $\Delta_2^{\mathrm{ent}} = 0$, $\mu_2 = 0$, `|supp|=5`.

### 2.2 Refutation of 2-Point $T - V$ & Empirical Compression Refutation of `RG` (`refuted`)
1. **Gibbs / Le Chatelier Tautology (`T2A-TV-TAUTOLOGY`):** For $\beta = \ln(1/s)$, $\ln m_n(s) = -\beta n \mu_n(s) - \mathbb{E}_p[D_{\mathrm{KL}}(Q_X \| p)]$ is the Gibbs variational principle, and $\Phi_n''(\beta) = \frac{1}{n}\mathrm{Var}(d_H) - \frac{2}{n}\langle \dot{\ell}, Q\dot{\ell}\rangle_p$ on smooth branches has negative recoil ($-V_{\mathrm{recoil}}$); moreover $m_n(e^{-\beta})$ has a concave kink at $\beta_1 = -\ln u_1$, so it is neither convex nor concave. Every pair-statistic $T - V$ evaluates to `0` on `f♯`.
2. **Empirical Compression Refutation of `RG(eps_0, c)` and `PSD-RG_s` (`T2A-RG-REFUTED`):**
   - **Lemma (`proved all n`):** For i.i.d. $X_1,\dots,X_M \sim p_0$ with $Q = p_0^\top K_s^{\otimes n} p_0$, $\hat{p}_M = \frac{1}{M}\sum \delta_{X_i}$ satisfies $\mathbb{E}[\hat{p}_M^\top K_s^{\otimes n} \hat{p}_M] = \frac{1}{M} + (1 - \frac{1}{M})Q$.
   - Taking $p_0 = \mathrm{Unif}(\mathbb{Z}_7^n)$, $s = u_1$, $M = \lceil n\vartheta_7^n\rceil$ gives $\hat{p}_M^\top K_{u_1}^{\otimes n}\hat{p}_M \le (1 + \frac{1}{n})\vartheta_7^{-n}$ while $H(\hat{p}_M) \le n\ln\vartheta_7 + \ln n + 1$, refuting `RG(eps_0, c)` for **every** $\varepsilon_0 > 0, c > 0$! (Verified numerically on $C_7^3$ with $M=147$: random empirical sample hits $1.1654\,\vartheta_7^{-3}$ and $H = 4.7381$.)
   - Applying the same lemma to $p_0 = p_n(s)$ (where $(K_s^{\otimes n})_{S\times S} \succeq 0$ by `T2A-KKT-PSD`, inherited by every principal submatrix $\hat{S} \subseteq S$) refutes `PSD-RG_s(eps_0, c)` for every $\varepsilon_0 > \ln(\vartheta_7 \Lambda(s))$ (and makes it vacuous below). Thus energy-level / support-PSD hypotheses alone can NEVER force $L^*(s)$: **1st-order exterior KKT covering $(K_s^{\otimes n} p)(z) \ge m_n(s)$ ($z \notin S$) is mandatory**.
3. **Linear 3-Class Codes $A_3(n)$ (`T2A-A3-CODES`) & 3-Point Schrijver on `f♯`:**
   - $C \le \mathbb{F}_7^n$ avoids $\{0,\pm 1,\pm 2\}^n \setminus \{0\}$ iff $C$ is a linear IS in $(\overline{C_7})^{\boxtimes n}$, so $7^{\rho_3} = \Theta_{\mathrm{lin}}(\overline{C_7}) \le \vartheta(\overline{C_7}) = 7/\vartheta_7 \implies \rho_3 \le 1-\log_7\vartheta_7 = 0.38370132$. Exhaustive search proves $A_3(6) = 2$ and **$A_3(8) = 2 < 3$** (`343` excluded), while GV gives $1-\log_7 5 = 0.17291$ and nonlinear $\{0,3\}^n$ gives $\log_7 2 = 0.35621$. Asymptotic $\rho_3 < 0.38370132$ remains open (and decoupled from $\Theta(C_7)$ since $C_7 \not\cong \overline{C_7}$).
   - At $n=2$ (`N=49`), non-symmetrized `f♯` is 3-point Schrijver infeasible, whereas $S_2$-symmetrized `f♯` IS 3-point Schrijver feasible (`sum = 9.4983 <= 10.260782`, consistent with Move 106's `3pt` collapse).

---

## 3. Target (2b): Codewords-as-Functions $F_x$, $C_7 \hookrightarrow C_8$ vs. $C_5 \hookrightarrow C_6$, & Split-Wake Conservation

### 3.1 Exact Refutation of Naive Splash & Symmetric $C_8$ Wake (`T2B-NAIVE-SPLASH-KILLED`, `refuted`)
1. **Forward Wake $\Omega_+(x) = x + \{0,1\}^n$:** Disjointness holds in both $\mathbb{Z}_{k+1}^n$ and $\mathbb{Z}_k^n$, so folded re-absorption collision is identically `0`; $|S_{k+1}(I_n)| = \sum_{x\in I_n}(2^n - 2^{n-b(x)})$ averages to $2^n|I_n|(1 - (1-\frac{1}{2k})^n)$ and is huge on $C_5 \hookrightarrow C_6$ (`C5_4_KF`: `144`, `C5_tree9`: `368,608`).
2. **Wake No-Go Lemma (`proved all n`):** Any $w: \mathbb{Z}_7 \to \mathbb{C}$ with $\mathrm{supp}(w \star \tilde{w}) \subseteq \{-1,0,1\}$ forces $s \le u_1$ (and $w \ge 0 \implies s \le 1/2$), never reaching $s > u_1$ where `L*` lives.
3. **Schur Complement Reparametrization (`proved all n`):** Eliminating state `7` in $W_s^{(8)}$ gives $S_s = I + s A_{P_7} - s^2(e_0+e_6)(e_0+e_6)^\top$, whose cyclic rotation average is $\bar{S}_s = (1 - \frac{2s^2}{7}) K_{s'}$ with $s'(s) = \frac{6s - s^2}{7 - 2s^2}$ (`s_* = 0.639949 -> u_1`; twin $C_5 \hookrightarrow C_6$ gives $s' = \frac{4s-s^2}{5-2s^2}$, `s_* = 0.740207 -> u_1(C_5)`). Every quadratic wake/splash/re-absorption/Walsh energy ($K_{\mathrm{Walsh}}(d) = (-1)^d(1-2d/k)$) fails `C_5 -> C_6` (`C5_2`: `E_splash = 2.84095, Delta_reabs = 4.42956`) AND is linear in $A_I$ (`f♯` + `B11`).

### 3.2 Constructive Adaptation: Split-Wake Conservation Law & Galois Non-Tiling (`T2B-SPLIT-WAKE-GALOIS`, `proved`)
1. **Exact Split-Wake Capacity Conservation Law (KL-Channel & Variance Forms):** Passing $X \sim \mathrm{Unif}(I_n)$ through the $u_1$-wake channel $Y = X + N \pmod k$ gives $\nu(z) = \psi^{(k)}(z)/(k^n\rho_n)$ ($\psi^{(k)} = W_{u_1}^{(k)\otimes n}\mathbf{1}_{I_n}$, $\rho_n = |I_n|/\vartheta_k^n$):
   $$\ln\vartheta_k - \frac{1}{n}\ln|I_n| = \underbrace{\big(\ln k - \tfrac{1}{n}H(Y)\big)}_{V_{\mathrm{wake}}(I_n) \ge 0} + \underbrace{\big(c_k - \tfrac{1}{n}H(X\mid Y)\big)}_{\Delta_{\mathrm{dec}}(I_n) \ge 0} = \frac{1}{n}\ln(1+\mathrm{Var}(\psi^{(k)})) + \frac{1}{n}\ln\frac{1+\mathrm{Var}(\psi_S)}{1+\mathrm{Var}(\psi^{(k)})},$$
   where $\Delta_{\mathrm{dec}} = -\frac{1}{n}\mathbb{E}_{Z\sim\nu}[\ln\psi^{(k)}(Z)] \ge 0$ (since $K_{u_1}^2 \preceq (1+2u_1)K_{u_1}$).
2. **All-$n$ Galois Non-Tiling for $C_7$ & Calibration (`P_13, P_17, C_9^3`):**
   - On **$C_7$**: For every $z \notin I_n$, $\psi^{(7)}(z) = \sum_{d\ge 1} c_d(z) u_1^d \neq 1$ because $x_3 = \frac{1}{2\cos(3\pi/7)} = 2.246980 > 1$ forces $Q_z(x_3) \ge x_3 > 1$, with exact norm bound $|\psi^{(7)}(z) - 1| \ge \frac{1}{4}(u_1/4)^n \approx 0.25 \cdot 7.208^{-n}$.
   - **Refutation of `"all odd k >= 7"`:** On $C_9^{\boxtimes 3}$, $u_9 = \frac{1}{2\cos(\pi/9)}$ obeys $u_9^3 + 3u_9^2 = 1$, and $I = \{(1,1,0),(8,0,1),(0,8,8),(8,1,8)\}$ gives $\psi^{(9)}(0) = 1.000000000000$!
   - **Paley & $C_5$ Exact Calibration:** On $C_5^{2m}$, `C_5^4` KF, and Paley $P_{13}^2, P_{17}^2$ ($\alpha(P_{13}) = \alpha(P_{17}) = 3$, catching Opus's $\alpha(P_{17})=4$ slip), $u + \frac{q-1}{4}u^2 = 1$ with negative conjugate gives $\psi \equiv 1$ identically ($V_{\mathrm{wake}} = \Delta_{\mathrm{dec}} = 0$).
3. **Three-Fold Obstruction to Upgrading $V_{\mathrm{wake}}$ to Rate Level (`proved all n`):**
   (i) Positive Pisot conjugate $x_3 = 2.24698$ forces exponential $\mathbb{E}[Q_z(x_3)] \sim 2.6039^n$; (ii) $\frac{1}{n}\ln(1 + \mathrm{Var}(\psi_S))$ requires exponential variance $\ge e^{cn}-1$; (iii) eigenvalues $(\mu_1/\mu_0)^{k_1}(\mu_2/\mu_0)^{k_2} = (0.80194)^{k_1}(0.35690)^{k_2}$ exponentially damp $V_{\mathrm{wake}}$ relative to $\Delta_{\mathrm{dec}}$ (explaining why $\Delta_{\mathrm{dec}}$ carries `92.9%` of the gap on `I_367`).

---

## 4. Full Calibration Gauntlet (`PASS` — `check_track2_action_wake.py`)

| Control | Reference | Track 2 Verified Result | Status |
|---|---|---|---|
| `C_5^2`, `C_5^4` KF | $M=5, 25$; $\Theta(C_5)=\sqrt{5}$ | `V_wake = 0.0`, `Delta_dec = 0.0`; `C_5^2` flow `Delta_ent=0, mu=0, 1/m=sqrt(5)` $\forall s \ge u_1$ | **PASS (exact)** |
| `C_5` `RADIUS` trees (`d=5,7,9,20`) | `50v, 250v, 1250v` (`N>500` sparse), `d=20 mu>1` | Block-factored `V_wake + Delta_dec = 0.0223 -> 0.0159 -> 0.0124 -> 0` ($O(1/d)$); `d20 mu = 3.3286 > 1` | **PASS (exact)** |
| `C_5 -> C_6` vs. `C_7 -> C_8` | Twin lift calibration | Naive `E_splash` & `Delta_E_reabs` > 0 on `C5_2..tree9`; `Schur s_star = 0.639949 (C7), 0.740207 (C5)` | **PASS (exact)** |
| Paley `P_13`, `P_17` | $\Theta = \vartheta = \sqrt{p}$, $\alpha = 3$ | `alpha(P_13)=alpha(P_17)=3`; `P_13^2, P_17^2`: `max|psi-1| <= 1.11e-16`, `V_wake = Delta_dec = 0` | **PASS (exact)** |
| `G_27` | $\Theta \le 7 < 9 = \vartheta$, rank `7` | `rk=7`; flow `1/m(0.3)=7.6923`, `1/m(1.0)=6.0000`; `MIS6` `V_wake=0.1000, Delta_dec=0.3054` | **PASS** |
| `P_6 = H_8_bar = 3`, `H_8`, `W32.3` | `vt(P_6)=3`, `vt(H_8)<=3.301694`, `W32.3` | `vt(P_6)=3.0, 1/m(1)=3.0`; `vt(H_8)=3.30169438, 1/m(1)=3.0`; `W32.3` strict `3.28 -> 2.134146` | **PASS** |
| `C_7^{1..5}` (`I_3..I_367`) | Lean 4 `0`-conflict sets | `Delta_dec_KL: 0.06668 -> 0.01690` (`92.9%` of `I_367` gap `0.01819`); `min|psi-1|_ext >= 0.00206 > 0` | **PASS (exact)** |
| `C_7^{2,3}` `S1` flow & `RG`/`A_3` | `N = 49, 343 <= 500` | `C_7^3 s=0.58`: `m^(-1/3)=3.28814`, `Delta_ent=0.19465`, `mu=0.18220`, `kkt<=1.56e-16`; `A_3(6)=2, A_3(8)=2` | **PASS** |

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2026-12-31_move110-split-octonion-action-wake/checks/check_track2_action_wake.py
```
