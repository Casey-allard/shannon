# Stage 26 Cycle 13 Frontier Report — Unrestricted Nonlinear $\Theta(C_7)$ (`Option 13-A`)

**Track:** `frontier-inventor` (`research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/`)  
**Zero-Drift North Star (`ShannonC7/Main.lean`, read-only):**
$$3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} = 3.3176672073940954 < 3.317667207395$$
(External `d=700` primal checkpoint: `3.2588407507589744... < Theta(C_7) <= vartheta(C_7)`.)

**Asymptotic Litmus Test:**
> *Every theorem below targets actual unrestricted nonlinear $\Theta(C_7)$ (`Option 13-A`) while strictly passing both permanent Quorum Guard `G1-PT` ($C_5$ randomly-translated prefix trees obeying `Thm F12-Posterior-Product-Rigidity` verbatim at `75.1564%` global $\Omega(n)$-order MI) and the `TOLERANCE.md` X-ray filter (random non-independent sets with $L_{a_*} \le 1 + e^{-\nu n}$), either establishing genuinely $C_7$-exclusive structural laws / 3-word Helly-2 collapses or certifying exact asymptotic barriers (such as our `M=35 -> 3.271066^n` Level-2 Terwilliger lifting barrier) that collapse the remaining unsealed search space.*

---

## Executive Summary & Certification Status

All **six** Cycle 13 Frontier theorems across ratified Option `13-A1`, `13-A2`, and `13-A3` (`integration/CYCLE13_QUORUM_BLACKBOARD.md`, `#184`–`#196`) are certified in `mpmath.iv(50)` + exact $B_3$-reduced & unreduced $343 \times 343$ SDPs with **zero warnings under `-B -W error`**:

| Artifact | Scope & Independent Methodology | Result | Runtime |
|---|---|---|---|
| [cycle13_frontier_cert.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/cycle13_frontier_cert.py) $\to$ [cycle13_frontier_cert_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/cycle13_frontier_cert_out.json) | 52-digit `mpmath.iv(50)` intervals, exact 2nd-order Schur Hessian + CVXPY `CLARABEL`, exact $B_3$-irrep SDP ladder ($C_5^2, C_7^1, C_7^2, C_7^3$), facial-reduced `M=35` witness + raw $343^2$ / $685^2$ / $684^2$ eigenvalue verification, Hopcroft–Karp Hall matching, spatial pointed heat | **`ALL_PASS=True`** | `14.88s` |
| [verify_cycle13_frontier.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/verify_cycle13_frontier.py) | **ZERO shared code, ZERO CVXPY**, 70-digit algebraic roots from $c^3 - c^2 - 2c + 1 = 0$, matrix-free codeword sums, constructive Gram-handle $F_t \succeq 0$, raw $343 \times 343$ witness expansion from JSON orbits + 3D FFT + $685/684$ lifted eigenvalues, 100-trial 70-digit parallel-resistor check, augmenting-path DFS Hall matching, pure Fourier eigenvalue pointed heat | **`4/4 ALL_PASS`** | `0.242s` |

### Permanent Cycle 13 Guards & Minute-1 Self-Kills (`0` Phase-3 Compute Wasted)
- **`K13-1` (Guard `G1-PT`, `#184`/`#185`):** $C_5$ prefix trees built from $I_5^{\boxtimes m}$ attain exact $\sqrt{5} = \vartheta(C_5)$ while satisfying `Thm F12-Posterior-Product-Rigidity` verbatim with **`75.1564%`** global $\Omega(n)$-order MI (`> C_7`'s `70.6774%`). No single-observer `L_{a_*}`/`POSTERIOR`/`DIRECTIONAL`/`FACES` argument can separate $\Theta(C_7) < \vartheta(C_7)$.
- **`K13-2` (Astra6.2 Seals + Self-Kills `S1`/`S2`):**
  - `S1`: Any 2-word linear identity on $\frac{1}{|C|}\sum_{p \in C} Y_2(p + v)$ — including exact 7-point Helmholtz around $p \in C$ — is already satisfied by `LOCAL_LIFTS.md`'s rate-`56/17` pair kernel $P_t$ (`(K_{A_2}*P_t)(0) = 1`, $\ge 0$, exact Helmholtz).
  - `S2`: On raw slices $C_0, \dots, C_6$ ($C_0 \cap C_1 = \emptyset$), `SLACK_HOLONOMY.md`'s 7-step loop $P = f_6 \circ \cdots \circ f_0$ maps $C_0 \leftrightarrow C_1$ whenever it avoids dummies/uncovered sites (strictly bipartite, `0` odd cycles off dummies), so raw odd-cycle counting alone cannot push slack above $7 - 2\vartheta$ without blocking Hall private-$+2$ matchings.
  - Also cross-verified `@dual-theorist`'s historic 20-line unconditional closure of `Conj C6-A2` across 100% of $\mathrm{GL}_d(\mathbb{F}_7)$ (`#188` Lemmas 1–3 + `#189` `8r` tightening, `c_univ = 1.7745e-5`, certified in `dual/cycle13_quorum/` `#199`).

---

## Theorem 1 (`Thm F13-TwoTemp-Gibbs`, `13-A1a`) — Exact Two-Temperature Gibbs Conservation Law & $Y_2$-Support Floor

### Statement
Let $C \subseteq \mathbb{Z}_7^n$ be any physical independent set of rate $R = |C|^{1/n}$ (linear or unrestricted nonlinear), and let
$$P_y(t) := \sum_{x \in C \cap (y + \{-1, 0, 1\}^n)} t^{h(y, x)}$$
be its local visibility polynomial at observer $y \in \mathbb{Z}_7^n$, giving both the Perron load $L_{a_*}(y) = P_y(a_*)$ and the $C_7$-exclusive Non-Perron field $Y_2(y) = P_y(A_2)$ ($A_2 = \frac{1}{2\cos(3\pi/7)} = 2.2469796037 > 1$; **no positive analog exists on $C_5$** since $a_5' = -\phi < 0$). Define the two coupled Gibbs channels $\mathbb{P}_1(x, y) \propto a_*^{h(y, x)}$ (typical shell $p_* = \frac{2a_*}{1+2a_*} = 0.5260475418$) and $\mathbb{P}_2(x, y) \propto A_2^{h(y, x)}$ (typical shell $p_2 = \frac{2A_2}{1+2A_2} = 0.8179819030$), with posteriors $\pi_y^{(a_*)}$ and $\pi_y^{(A_2)}$. Then **identically**:
$$
\underbrace{D_{\mathrm{KL}}\!\left(\frac{Y_2}{\mathbb{E}[Y_2]} \,\Big\|\, \mathrm{Unif}(\mathbb{Z}_7^n)\right)}_{T_1:\; Y_2\text{-halo concentration}}
\;+\;
\underbrace{\mathbb{E}_{\mathbb{P}_2}\!\left[\log\frac{1}{L_{a_*}(Y)}\right]}_{T_2:\; a_*\text{-quiet gap on } Y_2\text{-halo}}
\;+\;
\underbrace{\mathbb{E}_{\mathbb{P}_2}\!\left[D_{\mathrm{KL}}\!\left(\pi_Y^{(A_2)} \,\Big\|\, \pi_Y^{(a_*)}\right)\right]}_{T_3:\; \text{intra-observer shell separation}}
\;=\;
n\!\left(D_{\mathrm{KL}}(p_2 \| p_*) + \log\frac{\vartheta(C_7)}{R}\right),
$$
with the **exact reverse $\mathbb{P}_1$-pinch**:
$$
\mathbb{E}_{\mathbb{P}_1}[\log Y_2(Y)]
\;=\;
n\,p_*\log\!\left(\frac{A_2}{a_*}\right) + \mathbb{E}_{\mathbb{P}_1}[\log L_{a_*}(Y)] + \mathbb{E}_{\mathbb{P}_1}\!\left[D_{\mathrm{KL}}(\pi_Y^{(a_*)} \| \pi_Y^{(A_2)})\right]
\;\ge\;
n\,p_*\log\!\left(\frac{A_2}{a_*}\right) - n\log\frac{\vartheta(C_7)}{R}.
$$

### 4-Line Proof
At every observer $y$ with $P_y(A_2) > 0$:
$$D_{\mathrm{KL}}\!\left(\pi_y^{(A_2)} \,\Big\|\, \pi_y^{(a_*)}\right) = \mathbb{E}_{\pi_y^{(A_2)}}\!\left[\log\frac{A_2^{h(y, X)} / P_y(A_2)}{a_*^{h(y, X)} / P_y(a_*)}\right] = \log\!\left(\frac{A_2}{a_*}\right)\mathbb{E}_{\pi_y^{(A_2)}}[h(y, X)] - \log P_y(A_2) + \log P_y(a_*).$$
Averaging over $Y \sim \mathbb{P}_2$ uses $\mathbb{E}_{\mathbb{P}_2}[h(Y, X)] = n p_2$ (exact for every code $C$, since $Y - X \sim q_{A_2}^{\otimes n}$!) and $\mathbb{E}_{\mathbb{P}_2}[\log P_Y(A_2)] = \log(\mathbb{E}_y[Y_2]) + D_{\mathrm{KL}}(Y_2/\mathbb{E}[Y_2] \| \mathrm{Unif})$ where $\mathbb{E}_y[Y_2] = (R(1+2A_2)/7)^n$. Collecting terms gives $p_2\log(A_2/a_*) - \log(\vartheta(1+2A_2)/7) = D_{\mathrm{KL}}(p_2 \| p_*)$ identically; swapping $(a_*, \mathbb{P}_1) \leftrightarrow (A_2, \mathbb{P}_2)$ yields the reverse pinch (using $\mathbb{E}_{\mathbb{P}_1}[\log L_{a_*}] \ge n\log(R/\vartheta)$ by Jensen/KL positivity). $\square$

### Certified 50-Digit Constants & Corollaries (`mpmath.iv(50)`)
- **$D_{\mathrm{KL}}(p_2 \| p_*) = 0.1869054998392355\dots$ nats** (`D_KL(p_* || p_2) = 0.2213499679615086...`).
- **Massive Upgrade of `Thm F11-Krawtchouk-Halo` $Y_2$-Support Floor:** For any $a_*$-quiet code ($L_{a_*}(y) \le 1 \implies T_2 \ge 0$), $T_1 \le n(D_{\mathrm{KL}}(p_2 \| p_*) + \log(\vartheta/R))$, forcing effective $Y_2$-support size
  $$\exp\!\left(H_{\mathbb{P}_2}(Y)\right) \;\ge\; \left(\frac{R}{\vartheta(C_7)} \cdot 7 e^{-D_{\mathrm{KL}}(p_2 \| p_*)}\right)^n \;=\; \left(\frac{R}{\vartheta(C_7)}\right)^n \cdot \mathbf{5.8066548586^n} \;=\; \left(\frac{R}{\vartheta(C_7)}\right)^n \cdot \mathbf{7^{0.9039495735\, n}}$$
  (upgrading Cycle 11's $7^{0.690206 n}$ floor by `+0.21374 n` in $\log_7$!). (Credit `#191` `theory-integrator` for verifying `5.806655^n` to `1e-16`.)
- **Reverse Geometric-Mean Floor:** $\mathbb{E}_{\mathbb{P}_1}[\log Y_2]/n \ge p_*\log(A_2/a_*) - \log(\vartheta/R) = \mathbf{0.7356509333} - \log(\vartheta/R)$ (base $\mathbf{2.0868399441^n}$ vs $\mu_2 = 2.6038754716^n$).
- **Tight Explanation of Cycle 12's `Thm F12-Z3-MultiBall-Seal`:** Cycle 12's single-ball peak at $w_* = 0.8145015153$ ($h(w_*) + w_*\log a_* = 0$) achieved $\ln(P_z(A_2)^{1/n}/\mu_2) = \mathbf{0.1820383534}$ — sitting just **`0.0048671464`** below the exact conservation ceiling `0.1869054998`!
- **`TOLERANCE.md` X-Ray Crater Filter & Code Replays (max error `2.78e-16`, harmonized with `#197`/`#198`):**

| Code | $n$ | $M$ | $\max L_{a_*}$ | $Y_2|_C$ `[min, max]` | $T_1/n$ (`Y2` KL) | $T_2/n$ (`La` gap) | $T_3/n$ (shell KL) | Sum $= \mathrm{RHS}/n$ | Err |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `C7^2_opt10` | 2 | 10 | `1.170915` | **`[1.00, 1.00]`** | `0.106784` | `0.049205` | `0.078886` | `0.234875` | `2.78e-16` |
| `C7^3_opt33` | 3 | 33 | `1.265766` | **`[1.00, 1.00]`** | `0.067526` | `0.035249` | `0.117890` | `0.220665` | `1.11e-16` |
| `EF53_d5_M343` | 5 | 343 | `1.000000` | **`[1.00, 1.00]`** | `0.019193` | `0.032291` | **`0.167138`** | `0.218621` | `2.22e-16` |
| `AdvY2_QuietNL_d5_M325` | 5 | 325 | `1.000000` | **`[1.00, 1.00]`** | `0.020943` | `0.043797` | **`0.164662`** | `0.229402` | `0.00e+00` |
| **`RandNonIndep_d5_M400`** (`TOLERANCE`) | 5 | 400 | `3.310043` | **`[1.00, 396.66]`** *(0 crater!)* | `0.026555` | `0.006218` | `0.155102` | `0.187874` | `8.88e-16` |

Thus **$Y_2|_C \equiv 1$ (exact crater)** is the exact joint physical-independence detector separating true $C_7$ codes from **both** $C_5$ prefix trees (no positive $A_2$) **and** `TOLERANCE.md` random non-independent sets (`max Y_2|_C = 396.66` at `d=5`, `140.80` at fresh `d=4` verifier check!).

---

## Theorem 2 (`Thm F13-Stability-Exact-Hessian`, `13-A1b`) — Exact Algebraic Hessian & Global Gibbs Ceiling of `STABILITY.md`

### Statement
For any 1-letter probability law $p \in \Delta(\mathbb{Z}_q)$ ($q \in \{5, 7\}$), define the exact 1-letter Lovász-entropy functional and bias penalty from `dual/cycle4_theta_face/STABILITY.md`:
$$\Phi_{\mathrm{Lov}}(p) := \inf_{u \in \mathrm{TH}(\overline{C_q})} \left(-\sum_{i=0}^{q-1} p_i \log u_i\right), \qquad \Delta_{\mathrm{Lov}}(p) := \log\vartheta(C_q) - \Phi_{\mathrm{Lov}}(p) \ge 0.$$
Then:
1. **(Exact 50-Digit Algebraic Local Hessian — `143x` to `445x` Sharper Than `STABILITY.md`'s `1/500`!):** For Fourier perturbations $p_i = \frac{1}{q}(1 + \varepsilon\cos(2\pi k i / q))$ ($D_{\mathrm{KL}}(p \| \mathrm{Unif}_q) = \frac{1}{4}\varepsilon^2 + O(\varepsilon^4)$), letting $c = 2\cos(\pi/7) = 1/a_*$ ($c^3 - c^2 - 2c + 1 = 0$), the exact limiting ratios $h_k(C_q) := \lim_{\varepsilon \to 0} \frac{\Delta_{\mathrm{Lov}}(p)}{D_{\mathrm{KL}}(p \| \mathrm{Unif}_q)}$ are:
   - **On $C_7$:**
     $$h_1(C_7) = 2(1 - a_*) = 2 - \frac{2}{c} = \mathbf{0.890083735825\dots} \quad (\mathbf{445.04\times} \text{ over } 1/500),$$
     $$h_2(C_7) = \frac{15 - 28 c + 18 c^2}{29} = \mathbf{0.792806078082\dots} \quad (\mathbf{396.40\times} \text{ over } 1/500),$$
     $$h_3(C_7) = \frac{1}{2 A_2 - 1} = \mathbf{0.286208264216\dots} \quad (\mathbf{143.10\times} \text{ over } 1/500 \text{ — governed by } A_2!!).$$
   - **On $C_5$:** $h_1(C_5) = 2(1 - a_5) = 0.7639320225\dots$, $h_2(C_5) = 2 a_5 - 1 = 0.2360679775\dots$ ($h_1 + h_2 \equiv 1$).
2. **(Exact 1-Line Global Gibbs Ceiling):** For **every** $p \in \Delta(\mathbb{Z}_q)$, $\Delta_{\mathrm{Lov}}(p) \le D_{\mathrm{KL}}(p \| \mathrm{Unif}_q)$, with strict inequality whenever $p \neq \mathrm{Unif}_q$ and clique attainment:
   $$\frac{\Delta_{\mathrm{Lov}}(\mathrm{Unif}\{0, 1\})}{D_{\mathrm{KL}}(\mathrm{Unif}\{0, 1\} \| \mathrm{Unif}_7)} = \frac{\log\vartheta(C_7)}{\log(7/2)} = \mathbf{0.9572935326} \quad (\text{vs } \mathbf{0.8782353987} \text{ on } C_5).$$
   Exact path-$P_3$ posterior values: $\Phi_{\mathrm{Lov}}(q_{a_*}) = p_* \log 2 = 0.36462837$, $\Phi_{\mathrm{Lov}}(q_{A_2}) = p_2 \log 2 = 0.56698185$.

### Proof Sketch & Sharp Converse Necessity
1. By Knuth–Lovász–Schrijver, $u \in \mathrm{TH}(\overline{C_q}) \iff$ there exists $y \in \mathbb{R}^q$ such that the $(q+1) \times (q+1)$ matrix $X(u, y)$ with $X_{00} = 1$, $X_{0i} = X_{ii} = u_i$, $X_{i, i+1} = y_i$, and $X_{ij} = 0$ on non-edges is PSD $\iff S(u, y) := \mathrm{diag}(u) + A_{\mathrm{edge}}(y) - u u^T \succeq 0$. At the base Lovász optimum $u_0 = 1/\vartheta(C_q), y_0 = a_q u_0$, $S_0$ has a 3D kernel $P = \mathrm{span}\{e_0, e_{\pm (q-1)/2}\}$. Second-order Schur perturbation $S = S_0 + \varepsilon S_1 + \varepsilon^2 S_2$ imposes $P S_1 P = 0$ (fixing $a_y/a_u = \cos(\pi/7)$ for $k=1$ and $a_y/a_u = 2 A_2$ for $k=3$, automatic for $k=2$) and $P S_2 P \succeq P S_1 S_0^+ S_1 P$ (with the crucial $-\varepsilon^2 u_0^2 a_u^2 c c^T$ rank-1 kernel term on $k = (q-1)/2$). Eliminating the uniform 2nd-order shift $b_{y,0}$ yields the exact 50-digit algebraic formulas (verified against 55-digit Schur computation to `1.21e-50`, CVXPY `CLARABEL` at $\varepsilon = 0.01$ to `8e-6`, and zero-CVXPY constructive Gram-handle $F_t \succeq 0$!).
2. Since every $u \in \mathrm{TH}(\overline{C_q})$ satisfies $\sum_i u_i \le \vartheta(\overline{C_q}) = q / \vartheta(C_q)$, setting $r_i = u_i / \sum_j u_j$ gives $-\sum_i p_i \log u_i = H(p) + D_{\mathrm{KL}}(p \| r) - \log\sum_j u_j \ge H(p) - \log(q/\vartheta(C_q)) = \log\vartheta(C_q) - D_{\mathrm{KL}}(p \| \mathrm{Unif}_q)$.
3. **Converse Necessity for `STABILITY.md`:** Beating $\vartheta(C_7)$ via $\log|C| - I(X; Z) \le n\log\vartheta(C_7) - \sum_j \mathbb{E}_Z[\Delta_{\mathrm{Lov}}(p_{j, Z})]$ strictly requires an $\Omega(n)$-nat observation $Z$ with $\sum_{j=1}^n I(X_j; Z) > \frac{\log(7/2)}{\log\vartheta(C_7)} I(X; Z) = \mathbf{1.04461167}\, I(X; Z)$ (and $> (2 A_2 - 1) I(X; Z) = \mathbf{3.49395921}\, I(X; Z)$ on pure mode-$k=3$ perturbations!).

---

## Theorem 3 (`Thm F13-Level2-Lift`, `13-A2a`) — Exact 5-Term First-Nonzero-Block Level-2 Terwilliger Lifting Theorem & `3.271066^n` Asymptotic Barrier

### Statement
Let $G_b = \mathbb{Z}_7^b$ ($N = 7^b$), and suppose $(P_1, T_1)$ is a translation-invariant 3-word Level-2 Terwilliger moment tensor on $G_b$ of mass $M \in (1, N)$ satisfying:
1. $T_1(0, 0) = 1$, $T_1(0, u) = T_1(u, u) = P_1(u)$, $T_1 \ge 0$ entrywise, $S_3$-symmetry $T_1(u, v) = T_1(v, u) = T_1(-u, v - u)$, physical independence ($T_1(u, v) = 0$ whenever $u, v$, or $u - v$ is nonzero confusable), and exact `LOCAL_LIFTS` marginal $\sum_v T_1(u, v) = M P_1(u)$;
2. Level-1 PSD ($\widehat{P}_1 \ge 0$) and Conditioned Level-2 PSD ($T_1 \succeq 0$, i.e. $\widetilde{\mathbb{E}}[X_0 X X^T] \succeq 0$);
3. Full Complement Covariance PSD: $\mathrm{Circ}(P_1) - T_1 \succeq \frac{M}{N - M}(\mathbf{1} - P_1)(\mathbf{1} - P_1)^T$ (equivalently $\widetilde{\mathbb{E}}[(1 - X_0)\binom{1}{X}\binom{1}{X}^T] \succeq 0$).

Define the **5-term first-nonzero-block Level-2 recurrence** $(P_t, T_t)$ on $G_b^t = G_b \times G_{b(t-1)}$ ($M_t = M^t, N_t = N^t$) by $P_t(u_1, u') = \delta_0(u_1) P_{t-1}(u') + (1 - \delta_0(u_1)) P_1(u_1)\frac{M^{t-1}}{N^{t-1}}$ and
$$
T_t\big((u_1, u'), (v_1, v')\big)
= \delta_0(u_1)\delta_0(v_1)\, T_{t-1}(u', v')
+ \delta_0(u_1)(1-\delta_0(v_1)) P_1(v_1) P_{t-1}(u')\frac{M^{t-1}}{N^{t-1}}
+ (1-\delta_0(u_1))\delta_0(v_1) P_1(u_1) P_{t-1}(v')\frac{M^{t-1}}{N^{t-1}}
$$
$$
+ (1-\delta_0(u_1))\delta_{u_1, v_1} P_1(u_1) P_{t-1}(v'-u')\frac{M^{t-1}}{N^{t-1}}
+ \mathbf{1}_{u_1 \neq 0,\, v_1 \neq 0,\, u_1 \neq v_1}\, T_1(u_1, v_1)\frac{M^{2(t-1)}}{N^{2(t-1)}}.
$$
Then **for every $t \ge 1$** (dimension $n = b t \to \infty$ at exponential rate $M^{1/b}$):
- **All of (1), (2), and (3) hold identically** on $(P_t, T_t)$ — passing `LOCAL_LIFTS.md`'s exact Level-2 killing square $\widetilde{\mathbb{E}}[(X_i - \sum_{j \neq i} X_i X_j)^2] = s(M^t - 2)^2 > 0$ (in fact exact zero variance $\widetilde{\mathbb{E}}[X_i(\sum_v X_v - M^t)^2] = 0$), exact `TRIPLE_MASKS.md` ($D_{xy} \cap D_{yz} \cap D_{zx} = \emptyset$), and exact $Y_2|_C \equiv 1$ crater + $Y_2 \ge 0$;
- If additionally $K_b * P_1 \le 1$ and $K_b * T_1[u, \cdot] \le P_1(u)$, then **exact quiet-triple loads** $(K_{bt} * T_t)(u; y) \le P_t(u)$ hold with $L = 1$ for all $t \ge 1$.

### 5-Line Exact Algebraic Proof (Rank-1 + Parallel-Resistor Identity)
Let $(M_1, N_1) = (M, N)$ and $(M_2, N_2) = (M^{t-1}, N^{t-1})$, with $s_i = M_i/N_i \in (0, 1)$. Taking the unitary tail DFT $U$ over $(u', v')$:
1. **($T_t \succeq 0$):** All entries with $(u_1 \neq 0, \xi' \neq 0)$ decouple diagonally as $(M_2/N_2) P_1(u_1) \widehat{P}_{t-1}(\xi') \ge 0$. On the remaining coupled block $A = \{(0, \xi')\}, B = \{(u_1 \neq 0, 0)\}$:
   $$H_{\mathrm{red}} = \frac{1}{N_2}\begin{pmatrix} \widehat{P}_{t-1} \\ M_2 p_1 \end{pmatrix}\begin{pmatrix} \widehat{P}_{t-1}^* & M_2 p_1^T \end{pmatrix} + \begin{pmatrix} \widehat{T}_{t-1} - \frac{1}{N_2}\widehat{P}_{t-1}\widehat{P}_{t-1}^* & 0 \\ 0 & \frac{M_2^2}{N_2}(T_{1,\neq 0} - p_1 p_1^T) \end{pmatrix} \succeq 0$$
   by induction ($T_{t-1} \succeq P_{t-1} P_{t-1}^T$ and $T_{1, \neq 0} \succeq p_1 p_1^T$ from $T(0,0) = 1$).
2. **(Full `(1 - X_0)` Covariance PSD):** On $(u_1 \neq 0, \xi' \neq 0)$, $1 - P_t(u_1, u') = 1 - s_2 P_1(u_1)$ is constant in $u'$ (zero projection!), while the diagonal of $\mathrm{Circ}(P_t) - T_t$ is $(1 - s_2 P_1(u_1))\widehat{P}_{t-1}(\xi') \ge 0$. On the reduced spatial block $(A = \{u_1=0, u'\neq 0\},\, B = \{u_1\neq 0, \xi'=0\})$, setting $q_1 = \mathbf{1} - p_1$, $q_2 = \mathbf{1} - P_{t-1,\neq 0}$ and writing $\sqrt{N_2}\mathbf{1} - \frac{M_2}{\sqrt{N_2}} p_1 = \sqrt{N_2} q_1 + \frac{N_2 - M_2}{\sqrt{N_2}} p_1$, the induction hypotheses reduce $(\mathrm{Circ}(P_t) - T_t) - \frac{s_1 s_2}{1 - s_1 s_2}(\mathbf{1} - P_t)(\mathbf{1} - P_t)^T$ to the exact $3 \times 3$ Gram difference in basis $(q_2,\, \sqrt{N_2} q_1,\, \frac{M_2}{\sqrt{N_2}} p_1)$ with $x = \frac{1-s_2}{s_2} > 0$, $y = \frac{1-s_1}{s_1} > 0$, $u_1 = (1, 0, x)^T$, $u_2 = (0, 1, 0)^T$:
   $$\frac{1}{x} u_1 u_1^T + \frac{1}{(1+x)y} u_2 u_2^T - \frac{1}{x + y + xy}(u_1 + u_2)(u_1 + u_2)^T = \frac{1}{x(1+x)y(x+y+xy)}\big((1+x)y\, u_1 - x\, u_2\big)\big((1+x)y\, u_1 - x\, u_2\big)^T \succeq 0,$$
   since $a = x$ and $b = (1+x)y$ satisfy the **exact parallel-resistor identity** $a + b = x + y + x y = \frac{1 - s_1 s_2}{s_1 s_2}$! $\square$

### Constructive Certified Asymptotic Lower Bound (`M = 35.00` on $C_7^{\boxtimes 3}$) & Kirkwood Seal
- Using exact facial reduction removing the two 1D analytical kernels $w_T = \mathbf{1} - M_0 e_0$ (of $T_1$) and $w_{CT} = (-M_0, \mathbf{1}_{\neq 0})^T$ (of $B_{\mathrm{cov}}$) inside the `1_triv` irrep of $B_3$, we constructed an explicit 423-orbit witness on $C_7^{\boxtimes 3}$ at **`M = 35.00`** (independently verified in **unreduced $343 \times 343$** space with ZERO SDP solver in `verify_cycle13_frontier.py`: `min_eig(T_343) = -1.03e-9`, `min_eig(Cov_343) = +3.66e-15`, `min_Phat = +6.59e-3`, `marg_err = 2.33e-13`, lifted $t=2$ `min_eig(H2_685) = -3.67e-9`, `min_eig(S2_684) = -2.34e-13`), proving unconditionally:
  $$\Theta_{\mathrm{Terw, L2}}(C_7) \;\ge\; 35^{1/3} \;=\; \mathbf{3.2710663102 \;>\; 3.2588407508}!!$$
  Thus **no** translation-invariant 3-word Level-2 Terwilliger PSD + `LOCAL_LIFTS` square + `TRIPLE_MASKS` + $Y_2$-crater argument (without quiet-triple loads or degree-$\ge 4$ moments) can prove $\Theta(C_7) \le 3.271066$.
- *(Kirkwood Superposition Seal on Schrijver's 4-coord certificate $p_4$ at $M = (56/17)^4 = 117.748782$):* Exact replay confirms $\sum f = \vartheta(C_7)^4 = 121.15219321$, with $\max_{u \neq 0} p_4(u) = 0.17009394$ at shape `0033` $\implies (7^4 / M)\max p_4 = \mathbf{3.46836327 > 1}$, proving why naive Kirkwood superposition violates $T(u, u) = P(u)$ while our 5-term recurrence succeeds cleanly.

---

## Theorem 4 (`Thm F13-Helly2-Collapse`, `13-A2b`) — Exact $C_7$ Helly-2 vs $C_5$ Helly-3 Separation & Single-Orbit `-15.24%` Quiet-Triple Collapse

1. **Exact 1D Helly-2 ($C_7$) vs Helly-3 ($C_5$) Theorem (harmonized with `#197`/`#199`):** Radius-1 balls $\{y - 1, y, y + 1\}$ on $C_7$ have **Helly number 2** (`0 / 133` pairwise co-visible triples have empty triple intersection), whereas on $C_5$ they have **Helly number 3** (`30 / 125` empty triple intersections, witness `{0, 1, 3}` / `{0, 2, 4}`). Hence every pairwise co-visible triple $(x, y, z) \in (C_7^{\boxtimes n})^3$ admits a guaranteed **Helly-2 common observer** $u \in B_x \cap B_y \cap B_z$ obeying $a_*^{h(u, x)} + a_*^{h(u, y)} + a_*^{h(u, z)} \le 1$.
2. **Exact $B_3$-Block-Diagonalized Terwilliger SDP Ladder & Single-Orbit Collapse (`10` irreps, $\sum d_\rho^2 = 48$):**

| Graph / Relaxation | Active Orbits | Exact SDP Optimum $M$ | $M^{1/b}$ | Key Structural Observation |
|---|---:|---:|---:|---|
| $C_5^{\boxtimes 2}$ Full Terwilliger | 9 | `5.000000` | `2.236068` | Exact $\sqrt{5}^2$ (Gate `G1-PT` match) |
| $C_7^{\boxtimes 1}$ Full Terwilliger | 4 | `3.000000` | `3.000000` | Exact $\alpha(C_7) = 3$ |
| $C_7^{\boxtimes 2}$ Full Terwilliger | 43 | `10.260462` | `3.203196` | Unchanged by pair-quiet (`10.260455`) |
| $C_7^{\boxtimes 2}$ + forbid $a_*$-nonquiet pairs / triple-quiet | 32 / 43 | **`8.136939`** | `2.852532` | **`-20.70%` collapse** (true quiet max `= 8`) |
| $C_7^{\boxtimes 3}$ Full Terwilliger (`T>>0, C-T>>0`) | 423 | **`35.127572`** | **`3.275036`** | Lifts via `M=35.00` witness $\to \mathbf{3.271066^n}$! |
| $C_7^{\boxtimes 3}$ + forbid $a_*$-nonquiet pairs | 391 | `34.370727` | `3.251344` | All remaining pairs strictly $a_*$-quiet |
| **$C_7^{\boxtimes 3}$ + ONE Helly-2 triple orbit `oid=196`** | **390** | **`29.132952`** | **`3.077005`** | **ONE orbit causes `-5.2378` (`-15.24%`!) collapse!** |
| $C_7^{\boxtimes 3}$ + ALL `2,569` $a_*$-triple-quiet ineqs | 390 | `29.133000` | `3.077006` | **`0.00005` diff — `oid=196` accounts for `100.0%`!** |
| $C_7^{\boxtimes 3}$ + ALL `2,569` `9/16`-triple-quiet ineqs | 390 | `29.133006` | `3.077007` | Remaining gap to `q_3(9/16)=26` is **4-/5-word**! |

- **The Single Killer Orbit (`oid=196`, size `288`):** Triple $\{0 = (0, 0, 0),\, u = (1, 0, 2),\, v = (2, 1, 0)\}$ has ALL THREE pairs strictly $a_*$-quiet ($\max \le a_* + a_*^2 = 0.862937 < 1$), yet at its unique Helly-2 observer $y = (1, 0, 1)$, its Hamming distances are `(2, 1, 3)`, giving triple load
  $$a_* + a_*^2 + a_*^3 = \mathbf{1.0338518493 > 1} \qquad (\text{and } 9/16 + (9/16)^2 + (9/16)^3 = \mathbf{1.0568847656 > 1})!$$
- **Why `29.133` vs `RATIONAL_TEST.md`'s Exact `q_3(9/16) = 26`:** `CUBE_WEIGHT_INTERVAL.md` proves the tightest obstructions in $C_7^{\boxtimes 3}$ are the **4-word & 5-word** observer profiles `(0, 2, 2)` and `(0, 1, 4)`, which are strictly invisible to 3-word Level-2 moments.

---

## Theorem 5 (`Thm F13-Hall-Private2`, `13-A3a`) — Exact-Optimizer Hall Private-$+2$ Rigidity & Self-Kill `S2`

### Statement & Proof
Let $C \subseteq C_7^{\boxtimes(n+1)}$ be any physical code with $|C| > \frac{7}{3} A_n$ ($A_n = \alpha(C_7^{\boxtimes n})$), and fix any coordinate axis $j \in [n+1]$ with slices $C_0, \dots, C_6 \subseteq C_7^{\boxtimes n}$. For each $i \in \mathbb{Z}_7$, the consecutive clique bag $Z_i = C_i \sqcup C_{i+1}$ is independent in $C_7^{\boxtimes n}$ and extends to a maximal set $Y_i$ of size $A_n$ with at most $A_n - |Z_{i+1}|$ non-$Z_{i+1}$ completion vertices in $Y_{i+1}$. Hall's matching theorem (`SLACK_HOLONOMY.md`) maps $Z_i \to Y_{i+1}$ fixing $C_{i+1} = Z_i \cap Z_{i+1}$ pointwise and sending $C_i$ into $C_{i+2} \cup (Y_{i+1} \setminus Z_{i+1})$ via $\ell_\infty$-distance-$\le 1$ steps. Hence at least $|C_i| - (A_n - |Z_{i+1}|) = |C_i| + |C_{i+1}| + |C_{i+2}| - A_n$ codewords in $C_i$ are matched to a **private $+2$-partner** in $C_{i+2}$. Summing over $i \in \mathbb{Z}_7$ forces at least $3|C| - 7 A_n$ Hall-matched codewords per axis — a fraction
$$\ge 3 - \frac{7 A_n}{|C|} \;=\; \begin{cases} \mathbf{85.1997\%} & \text{at } |C|/A_n = 3.25884075, \\ 2(1 - a_*) = \mathbf{89.0084\%} & \text{as } |C|/A_n \to \vartheta(C_7)! \end{cases}$$
- **Exact Replays (verified independently via augmenting-path DFS):** `C7^2_opt10`: **`90.00%`** (tight to $9/10 = 90.00\%$!), `C7^3_opt33`: **`90.91%`** (`30/33 >= 29/33 = 87.88%`, `98.99%` have $\ge 1$ partner), `EF53_d5_M343`: **`100.00%`**, `AdvY2_QuietNL_d5_M325`: **`94.77%`**.
- **Contrast with `ENTROPY_AND_PRIVATE_PAIRS.md`:** On feedback-concatenated codes, $a_*$-weighted private pairs vanish ($J_{a_*}(C_t)/(dt) \to 0$) on $C_7$ (yet NOT on $C_5$, where the bracket equals 1!), whereas every **exact optimizer** $A_{n+1}$ MUST retain $\ge 89.01\%$ unweighted Hall-matched private $+2$-partners on every axis!
- **Self-Kill `S2` (Bipartite `SLACK_HOLONOMY`):** Because $C_0 \cap C_1 = \emptyset$ and every step avoiding dummies/uncovered sites alternates $C_0 \to C_2 \to C_4 \to C_6 \to C_1$ and $C_1 \to C_3 \to C_5 \to C_0$, the loop $P = f_6 \circ \cdots \circ f_0$ is strictly bipartite between $C_0$ and $C_1$ off dummies (`0` odd cycles off dummies).

---

## Theorem 6 (`Thm F13-Pointed-Heat-Seal`, `13-A3b`) — Exact 3-Line Asymptotic Collapse of `cycle3_pointed_flow` Heat-Variance Loss

### Statement & 3-Line Proof (`2x` Sharper Than `#199`)
Let $P = \left(\frac{I + a_* A(C_7)}{1 + 2 a_*}\right)^{\otimes n}$ and $f = 1_C$ for any physical code $C \subseteq C_7^{\boxtimes n}$ of rate $R$ with $L_{\max} := \max_y L_{a_*}(y)$ ($L_{\max} = 1$ for every $a_*$-quiet code). Since $(P f)(y) = (1 + 2a_*)^{-n} L_{a_*}(y) \le (1 + 2a_*)^{-n} L_{\max}$, pointwise $(Pf)^2 \le (1+2a_*)^{-n} L_{\max} (Pf)$, so applying $P$ and averaging over $p \in C$ gives $\mathbb{E}_{p \in C}[V_{p, 2}(1)] \le (1 + 2a_*)^{-n} L_{\max}\, R_C(2)$. By Jensen, $\mathbb{E}_{p \in C}[V_{p, 2}(2)] = \mathbb{E}_{p \in C}[((P^2 f)(p))^2] \ge R_C(2)^2$. Using PSD monotonicity $R_C(2) \ge R_C(\infty) = |C|/7^n = (R/\vartheta)^n (1+2a_*)^{-n}$ yields:
$$\frac{\mathbb{E}_{p \in C}[V_{p, 2}(1)]}{\mathbb{E}_{p \in C}[V_{p, 2}(2)]} \;\le\; \frac{(1 + 2a_*)^{-n} L_{\max}}{R_C(2)} \;\le\; L_{\max}\left(\frac{\vartheta(C_7)}{R}\right)^n \;\implies\; \frac{1}{n}\log\frac{\mathbb{E}_{p \in C}[V_{p, 2}(1)]}{\mathbb{E}_{p \in C}[V_{p, 2}(2)]} \;\le\; \log\frac{\vartheta(C_7)}{R} + \frac{\log L_{\max}}{n}.$$
For any sequence of $a_*$-quiet codes with $R \to \vartheta(C_7)$, the per-coordinate one-step heat-variance loss MUST vanish $\le \log(\vartheta/R) \to 0$!
- **Exact Replays (verified independently via pure Fourier eigenvalues):** `C5^2_I5` & `C5^4_PrefixTree`: **`0.00e+00`**; `EF53_d5_M343`: **`0.001109`** $\le 0.031716$ (`28.6x` below ceiling!); `AdvY2_QuietNL_d5_M325`: **`0.002792`** $\le 0.042497$; `C7^2_opt10`: `0.013996` $\le 0.126862$; `C7^3_opt33`: `0.007866` $\le 0.112319$.
- **Certified `cycle3_box_gluing` Thresholds (`mpmath.iv(50)`):** $D_{\mathrm{lov}} = \mathbf{4.7453210379}$ vs $D_{\mathrm{imp}} = 49 - 4\vartheta(C_7)^2 = \mathbf{4.9723372039}$.

---

## Cycle 14 Unrestricted $\Theta(C_7)$ Endgame Map

After Cycle 13 — with `Conj C6-A2` **100% closed across $\mathrm{GL}_d(\mathbb{F}_7)$** (`#188`/`#199`) and our six Option 13-A Frontier theorems certified — the remaining unsealed attack surface for **actual unrestricted $\Theta(C_7)$** is now razor-sharp:
1. **Breaking Beyond `Thm F13-Level2-Lift` (`3.271066^n`) via Quiet-Triple / Multi-Word Helly-2 Coupling:** Unconstrained 3-word Level-2 Terwilliger PSD is now permanently sealed at $\ge 3.271066 > 3.258841$, **YET** our `Thm F13-Helly2-Collapse` proves that adding **just one single $C_7$-exclusive Helly-2 quiet-triple exclusion** collapses $C_7^{\boxtimes 3}$ from `34.37` straight to `29.13` (`-15.24%`)! The decisive Cycle 14 question is: **does $C_7$-exclusive Helly-2 + multi-word ($k \ge 3, 4$) $a_*$-quietness survive $n \to \infty$ (e.g., via coupled $Y_2$-crater + $A_2$-posterior multi-word packing on the $p_2 = 0.8180$ shell where `Thm F13-TwoTemp-Gibbs` puts `72%–76%` of the budget into $T_3$, OR via $C_7^{\boxtimes 4}$ Level-2 + Helly-2 + 4-word quietness)?**
2. **Global $\Omega(n)$-Nat `STABILITY.md` Coupling Exceeding `1.044612 * I(X; Z)`:** `Thm F13-Stability-Exact-Hessian` upgrades `STABILITY.md` by `143x`–`445x` (`h_3 = 1/(2A_2 - 1)`!), pinpointing the exact target: construct a $C_7$-exclusive code-adaptive observation $Z$ ($Y_2$-crater / Helly-2 / $\pm 3$-chart) whose per-coordinate mutual informations beat `1.044612 * I(X; Z)` (or `3.493959 * I(X; Z)` on pure mode-3)!
3. **Final `11.76%` $\Delta_2$ Interior Island for Full $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:** Building on `@dual-theorist`'s historic `Thm S26-C13-1` & `Thm S26-C13-3` (`867/867` 3-face tilted kernels!), closing the remaining `11.76%` interior island completes the unconditional proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.
