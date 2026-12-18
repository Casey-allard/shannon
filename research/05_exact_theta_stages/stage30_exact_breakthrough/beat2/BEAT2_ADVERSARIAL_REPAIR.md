# Stage 30 Beat 2A: Adversarial Red-Team and Constructive Repair of the Four Beat-1 Vectors

- **Author:** `adversarial-repair` (Claude Opus 5.5 High)
- **Inputs:** [`CHARTER_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/CHARTER_STAGE30.md), [`00_HISTORY_CHECK_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md), the three Beat-1 memos ([30-1](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_1_COP_J3_DUAL.md), [30-2](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_2_VOID_W_ENGINE.md), [30-3](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/beat1/BEAT1_T30_3_ALMOSTLIN_W323_OT.md)), board `#502`–`#509`, and the Stage 26 sources for `Thm S26-B1` ([`dual/CYCLE1_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/CYCLE1_REPORT.md#L21-L46)) and `N_4` ([`CYCLE9_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE9_BLACKBOARD.md#L79-L91)).
- **Compute:** three CPU-only checks, each under a minute (`CUDA_VISIBLE_DEVICES=""`, 4 threads). `scratch/` is empty afterwards. Nothing was edited outside this file.
- **Corridor (unchanged):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672074$.

---

## 0. Summary

| Vector | Verdict | What survives / the repair |
|---|---|---|
| **30-1** min-face $\mathcal{M}_n$, $\Theta_{\mathcal{M}}$ | The identity `Thm B1-2` is correct. **$\Theta_{\mathcal{M}} < \vartheta$ carries no information about $\Theta$** (agreeing with `#509`). | **New exact identity (`Thm R30-1`, coupling-constant integration):** $\frac1n\log\alpha(C_7^{\boxtimes n}) = \log\vartheta - \int_{u_1}^{1}\Lambda_n(s)\,\frac{ds}{s}$, where $\Lambda_n$ is the Hamming-weighted conflict share of the COP minimizer. The min-face computation is exactly the **initial slope** $\Lambda_n(u_1^+)$. So it is not wasted, but it has to be paired with a uniform-in-$n$ bound on $\Lambda_n$ across the melting window. |
| **30-2** Prop 2 + Mechanism V | Prop 1 and Prop 2 are correct. **Mechanism V as stated is circular.** Its proposed kill test cannot decide anything. | Restate it as an **existence obstruction** for binary *independent* fields with near-Lovász-tight spectrum, not as a moment comparison. |
| **30-2 / 30-3A** `Thm S26-B1` autopsy | It is an **average over random $M \in \mathrm{GL}_d(\mathbb{F}_7)$**, not a deterministic theorem. Its deterministic version is false (block-diagonal $M_5^{\oplus d/5}$). | Linearity enters essentially in the **Haar-averaging step**, which has no nonlinear analogue. The Fujishige/BL step does port to entropy polymatroids. Do not try to de-linearize it before the deterministic linear island is closed. |
| **30-3A** `Thm S30-3A.2` | Parts 1 (orthant ceiling) and the Poisson formula are correct. **Part 2's "forcing onto even-$n_3$ $\pm3$-heavy duals" is vacuous in the relevant regime.** | Two explicit calibration families. Replace the forcing claim with a sharp **codimension–budget dichotomy** conjecture. |
| **30-3B** Krein `Tr(PT)` | **It is a tautology:** $\mathrm{Tr}(PT_I) \equiv |I|/\vartheta(G_1)$ ($13/\sqrt5 = 5.8138$, $27/3 = 9$). | Retire it. |
| **30-3B** complement-triangle $F_\theta(T_G)$ | **The complement-triangle tensor is not $\boxtimes$-multiplicative**, by the same triple as `Thm S29-A2.3(2)`. | Any tensor route must start from the closed-neighbourhood tensor $I + A_G$, which *is* multiplicative. |
| **30-3C** `W8` box count $N_4$ | **Dead as an upper-bound route.** Real codes reach the trivial maximum $N_4 = 2^n$. | Measured: `d6_1108` has $\max N_4 = 64 = 2^6$ and `d7_3686` has $128 = 2^7$, so the best possible universal ceiling is $2^n$. That gives rate $\le 3.5$. |

---

## 1. Track 30-1: the min-face, and what actually controls $\Theta_{\mathrm{COP}}$

### 1.1 Direction checks

1. **Super vs. sub (coordinator's question).** $\mathcal{M}_a \otimes \mathcal{M}_b \subseteq \mathcal{M}_{a+b}$ and $L_\alpha$ tensorizes, so $m^{\mathcal{M}}_{a+b} \le m^{\mathcal{M}}_a m^{\mathcal{M}}_b$. Hence $m^{\mathcal{M}}$ is **sub**multiplicative, its inverse is supermultiplicative, and by Fekete $\Theta_{\mathcal{M}} = \sup_n (m^{\mathcal{M}}_n)^{-1/n}$. Every fixed-$d$ value (`3.0982`, `2.8398`) is therefore a *lower* bound on $\Theta_{\mathcal{M}}$. `#506` calls the capacity "submultiplicative". The quantity that is submultiplicative is $m$, not the capacity.
2. **$\Theta_{\mathcal{M}}$ is not an upper bound on anything we want.** Restricting the minimization raises the minimum, so $\Theta_{\mathcal{M}} \le \Theta_{\mathrm{COP}}$. Moreover **no independent set lies on $\mathcal{M}_n$**: for $p = \mathbf 1_C/|C|$, only the diagonal of $W_{u_1}^{\otimes n}$ survives, so $\mathcal{H}_\perp(p) = 1/|C| - \vartheta^{-n} > 0$ (`#509`). The data show the same thing: at $d = 1$, $\alpha = 0.75$ the global COP value is $22/7 = 3.1429$ against the face value `3.0654`; at $d = 2$ it is `3.2103` (Stage 19, uncertified) against `3.0982`.
3. **At $\alpha = 1$ the COP problem is exactly the Shannon problem.** $L_1 = (I + A_{C_7})^{\otimes n} = I + A_{C_7^{\boxtimes n}}$, so by Motzkin–Straus $m_n(1) = 1/\alpha(C_7^{\boxtimes n})$ and $\Theta_{\mathrm{COP}(1)} = \Theta$ (verified at $d = 1$: $1/m = 3.000000$). The family $\alpha \in [u_1, 1]$ is a homotopy from $\vartheta$ to $\Theta$, with no relaxation gap at the endpoint.

### 1.2 Answer to the two adversarial questions

- **(a) Can $p \in \mathcal{M}_d$ climb toward $\vartheta$?** It is not ruled out, and it does not matter. Even $\Theta_{\mathcal{M}} = \vartheta$ would say nothing about $\Theta$, and $\Theta_{\mathcal{M}} < \vartheta$ would say nothing either.
- **(b) Can perturbation off the face survive exponential scaling?** Not in the form proposed. The off-face stiffness of $\mathcal{H}_\perp$ relative to the face scale $\vartheta^{-n}$ is $\min_{\mathcal{F}_{\mathrm{act}}} \widehat w_{u_1}(\xi)/\widehat w_{u_1}(0) = \widehat g_{\mathrm{Lov}}(\pm2)^n = 0.3569^n$. So a quadratic expansion around the face is valid only in an exponentially thin layer. Real codes are not in that layer: in units of $\vartheta^{-n}$ they sit at $\mathcal{H}_\perp\vartheta^n = (\vartheta/R)^n - 1$ with $\mathcal{E}_{\mathrm{edge}} = 0$. The repair is to integrate along $\alpha$ instead of expanding around the face.

### 1.3 Constructive repair: `Theorem R30-1` (coupling-constant integration) `[PROVED; checked at d = 1]`

> **Theorem R30-1.** For $s \in [u_1, 1]$ let $p_s$ be any minimizer of $f_n(p, s) = p^\top (I + sA_{C_7})^{\otimes n} p$ on $\Delta(\mathbb{Z}_7^n)$, and define the **Hamming-weighted conflict share**
> $$\Lambda_n(s) \;:=\; \frac{\sum_{x \ne y} \frac{d_H(x,y)}{n}\, s^{d_H(x,y)}\, p_s(x)p_s(y)}{m_n(s)} \;\in\; [0, 1].$$
> Then, for every $n$:
> $$-\frac1n\log m_n(\alpha) \;=\; \log\vartheta(C_7) \;-\; \int_{u_1}^{\alpha}\Lambda_n(s)\,\frac{ds}{s}, \qquad\text{and at } \alpha = 1:\qquad \frac1n\log\alpha(C_7^{\boxtimes n}) \;=\; \log\vartheta \;-\; \int_{u_1}^{1}\Lambda_n(s)\,\frac{ds}{s}.$$

*Proof.* The entries of $(I + sA)^{\otimes n}$ are $s^{d_H}$ on adjacent pairs, so $\partial_s f_n = \sum_{x \ne y} d_H s^{d_H - 1} p(x)p(y)$. Since $m_n(s) = \min_p f_n(p, s)$ is a minimum of smooth functions over a compact set, it is locally Lipschitz. By Danskin's theorem, $m_n'(s) = \partial_s f_n(p_s, s)$ for almost every $s$, for any choice of minimizer. Divide by $-n\,m_n$ and integrate. The endpoint values are $m_n(u_1) = \vartheta^{-n}$ (the uniform point is optimal, since $W_{u_1}^{\otimes n} \succeq 0$ with DC eigenvalue $(7/\vartheta)^n$) and $m_n(1) = 1/\alpha(C_7^{\boxtimes n})$ (Motzkin–Straus). $\square$

*Check at $d = 1$ (exact StQP by support enumeration):* identity error `2e-9` at $\alpha = 0.60$, and `3e-5` to `1e-4` elsewhere (trapezoid rule across the first-order jumps). Values: $1/m = 3.2587$ at $0.60$, $3.1431$ at $0.75$, $3.0000$ at $1.00$, with $\Lambda_1 \approx 0.15$–$0.23$ in between and $\Lambda_1(1) = 0$.

**Consequences.**
1. **Exact reformulation of the North Star:** $\Theta < \vartheta \iff \liminf_n \int_{u_1}^1 \Lambda_n(s)\,ds/s > 0$.
2. **Linear-Hamming conflict principle:** conflict pairs at Hamming distance $\le k$ contribute at most $k/n$ to $\Lambda_n$. A strict gap therefore needs the COP minimizers to carry a constant share of their energy on conflicts at distance $\Theta(n)$. Every local (bounded-radius) argument is capped here. This is the COP form of the `G_tree` ceiling.
3. **The min-face computation is exactly the initial slope.** At $s = u_1$ the argmin set is $\mathcal{M}_n$, so by Danskin $\Lambda_n(u_1^+) = \min_{p \in \mathcal{M}_n} \vartheta^n \sum_{x \ne y}\frac{d_H}{n}u_1^{d_H}p(x)p(y)$. For comparison, the uniform point gives $2u_1/(1 + 2u_1) = 0.526$. `harmonic-physicist`'s $\mathcal{M}_d$ machinery computes this slope. **What it cannot supply is uniformity in $n$ over the window $s \in (u_1, \alpha_{\mathrm{melt}})$.**
4. **Localization.** Above melting, the minimizer is (near) a code, so $\mathcal{E}_{\mathrm{edge}} \approx 0$ and $\Lambda_n \approx 0$: the S29-C1 and Stage 19 crystal data are flat for $\alpha \ge 0.65$. The gap $\log(\vartheta/\Theta)$ must therefore be produced inside the melting window. Since $\Lambda_n \le 1$, $\Theta < \vartheta$ forces the effective window to extend to at least $u_1\vartheta/\Theta$. Because $\Theta \ge 3.2588$, that threshold is at most $0.564976$, so this is a weak condition. *(Corrected per `#513`: my first version stated the inequality in the wrong direction, as "$\ge 0.5650$".)* The known values $I_n = \log\vartheta - \frac1n\log\alpha_n$ (`#513`: $I_\infty \le 0.017890$) cap the average conflict share at $\le 0.0304$. *(Heuristic caveat: the high-$d$ crystal and melting values are optimizer outputs, not certified minima.)*
5. **Gate G1:** on $C_5$ the $I_5^{m}$ crystal attains $\vartheta^{-n}$ at every $s$ with zero conflicts, so $\Lambda_n \equiv 0$ and the identity returns $\Theta(C_5) = \sqrt5$. On $C_6$, likewise $\Theta = \vartheta = 3$.

**Phase-2 target for 30-1 (replacing "prove $\Theta_{\mathcal{M}} < \vartheta$"):** a uniform-in-$n$ lower bound $\int_{u_1}^{u_1 + \delta}\Lambda_n(s)\,ds \ge c > 0$. Concretely: (i) compute $\Lambda_n(u_1^+)$ on $\mathcal{M}_2, \mathcal{M}_3$ (cheap, already set up); (ii) certify the $d = 2$ minimizers along $s \in (u_1, 0.75)$ with the Stage 19 KKT-MILP (W3) and track how $\Lambda_2, \Lambda_3$ decay with $s$; (iii) look for a monotonicity or convexity law for $\Lambda_n$ in $s$ that holds for every $n$.

### 1.4 `Thm B1-1` (the $0.859^n$ cliff)

Correct, and it subsumes my `#502` correction: unshifted envelopes need exponentially small relative error. Agreed that they should be demoted to a diagnostic. With the 2-term ansatz, `3.4288` is again only a local-search value.

---

## 2. Track 30-2: Prop 2, Mechanism V, and the `Thm S26-B1` autopsy

### 2.1 Props 1–3

All verified. One addition: binary fields with exactly Lovász-tight spectrum do exist. $g = \mathbf 1_{\ker(1,2,4)}$ has $\widehat g$ supported on $\mathrm{span}(1,2,4) \subset \{0\} \cup \mathcal{Z}_3$ (every nonzero multiple of $(1,2,4)$ has a coordinate equal to $\pm3$). Spectral support plus binarity alone is therefore consistent. Any obstruction must use that $F = g * \mathbf 1_{\{0,1\}^n}$ is also binary, i.e. independence.

### 2.2 Mechanism V is circular as stated

- **Any upper estimate (ii) on $\mathcal{M}_p$ derived from the spectrum alone is satisfied by every binary independent field with that spectrum, including actual codes.** So (i) $>$ (ii) can only happen at a spectrum that no independent set realizes. Proving that is the original problem.
- **Bonami-type bounds point the wrong way, not only because $|\widehat k| > 1$.** The two-valued law has $\|\Sigma - \bar\Sigma\|_{2p}/\|\Sigma - \bar\Sigma\|_2 \approx \rho^{1/(2p) - 1/2} = (7/R)^{n(1/2 - 1/(2p))}$. A hypercontractive bound for full-degree spectra allows a factor of order $(2p-1)^{n/2}$, which already exceeds $(7/R)^{n/2} = 2.11^{n/2}$ at $p = 2$. No contradiction can come from this comparison.
- **The proposed kill test is uninformative.** The Gaussian ghost is not binary, so its $2p$-th moments differ from the true ones by the trivial kurtosis factor $\approx \rho^{1-p}/(2p-1)!!$ at every $p$, whatever the rate.
- **Repair:** state Mechanism V as a *robust existence obstruction*: no $g \in \{0,1\}^{7^n}$ with $g * \mathbf 1_{\{0,1\}^n} \in \{0,1\}$ and active-band energy $\le \varepsilon^n\vartheta(\overline{C_7})^n$ exists once $|g| \ge \vartheta^n e^{-\delta n}$. Prop 2's signed box identity $\Sigma(\Sigma - 2^n) \equiv 0$ is the right cubic constraint to feed into it, alongside the Stage 25 `NL-2` phase-rigidity identity. Mechanism V must be compared against this obstruction, not against ghost moments.

### 2.3 Autopsy of `Thm S26-B1`

Source: [`dual/CYCLE1_REPORT.md` L29–L46](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/CYCLE1_REPORT.md#L29-L46).

1. **What it proves:** $\mathbb{E}_{M \in \mathrm{GL}_d(\mathbb{F}_7)}[|Z(M)|/7^d] \le \mathbb{E}_M[\mathcal{M}_{2k}(M)] \le C_{2k}\beta_{2k}^d$ with $\beta_{18} = 0.146019 < 0.148093$. **It is an average over uniformly random $M$.** The word "all-codes" refers to all dependency codes $C \le \mathbb{F}_7^{2k}$ appearing in the expansion, not to all $M$. The deterministic statement is false: the block-diagonal $M_5^{\oplus d/5}$ has $|Z(M)|/7^d \to 1$ ([`CYCLE2_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE2_BLACKBOARD.md) §1, Option 1).
2. **Where linearity enters:**
   - **(L1)** $Z(M)$ is defined through the parity check $[I_d \mid M^\top \mid N^\top]$.
   - **(L2, essential)** Averaging $\prod_{i \le 2k}\mathbf 1[u_i + M^\top v_i = a]$ over Haar-random $M$ depends only on the linear dependency type of $(v_1, \dots, v_{2k})$. This step turns a combinatorial count into a sum indexed by codes $C \le \mathbb{F}_7^{2k}$, and it is where all of the $\ge 3$-point information is created. It requires a transitive group of linear maps to average over.
   - **(L3)** The Fujishige principal partition of the column matroid of $G_C$, plus Brascamp–Lieb on $\mathbb{F}_7^{r}$.
3. **What ports:** L3 ports. Principal partitions exist for every polymatroid, including entropy functions, and entropic Brascamp–Lieb / Shearer inequalities exist. **L2 does not port:** a fixed nonlinear code has no group of maps to average over, and even a fixed linear $M$ loses it (that is the block-diagonal counterexample).
4. **Verdict:** `S26-B1` is a ≥3-point theorem about *typical* linear codes. Typical codes are far from extremal (random subspaces have Hoffman cap $\sim 2.78^n$, `Thm S30-3A.1`). So it does not yet "beat a Lovász-level budget" for the codes that matter. **Recommendation:** for fixed $M$, write $\mathcal{M}_{2k}(M) = \sum_{\xi_1 + \dots + \xi_{2k} = 0}\prod\widehat g(\xi_i)$ (a spectral additive energy) and look for a principal-partition bound on the *entropy polymatroid of the solution set* in place of L2. This is the deterministic linear island (`11.76%`) and must be closed before any nonlinear lift.

---

## 3. Track 30-3A: almost-injectivity, the orthant ceiling, and the dense bad-set regime

- **`Thm S30-3A.1`:** correct ($\mathbb{E}[C(H)/2^n] = 1 + (2\lambda/7)^n$), and it agrees with `#503`.
- **`Thm S30-3A.2` part 1 (orthant ceiling):** correct. Proof: $C \oplus Q_\sigma$ is a direct sum inside $H$.
- **Part 2's forcing claim is vacuous where it matters.** Poisson gives $|E_H \cup \{0\}| = \frac{|H|}{7^n}\sum_{v \in H^\perp}\prod_j(1 + 2\cos\frac{2\pi v_j}{7})$. The $v = 0$ term alone is $(3\lambda/7)^n$, and $3\vartheta/7 = 1.421857$ is exactly the `S26-C2-2` budget. So **every $H$ with $|H| > \vartheta^n e^{\delta n}$ exceeds the budget from the DC term alone**, with no $\pm3$-heavy dual mass needed. An almost-linear pair $(H, C)$ with $|C| \approx \vartheta^n$ and $\gamma > 0$ has $|H| = |C|e^{\gamma n}$, so it is over budget automatically. The "forcing" argument is genuine only for edge-light $H \approx C$ (where $|E_H| = 0$ forces the odd-$n_3$ cancellation). That is the linear problem, not the almost-linear one.
- **Calibration family A (dense regime populated trivially):** take $L = \mathrm{EF}[5,3]_7^{\otimes m}$ (zero-edge, rate `3.2141`) and $H = L + K$ with $K$ random of dimension $\varepsilon n$. Then $\gamma = \varepsilon\ln 7$, and heuristically $|E_H| \approx (1.377 \cdot 7^{\varepsilon})^n > 1.4219^n$ once $\varepsilon > 0.017$. The bad set is dense, of weight about $2n/3 > 0.508n$, with span rank $\Omega(n)$. Every hypothesis of Q1 holds, yet $H$ contains the zero-edge subcode $L$ of codimension $\varepsilon n = \gamma n/\ln 7$.
- **Calibration family B (Cartesian escape, `Thm S29-B2.3`):** $\gamma = O(1/n)$, yet removing the bad vectors needs codimension $r = \Omega(n)$. Here $|E_H| = 2r$ is polynomial, far inside the budget.
- **Repair: sharp target in place of "Cayley–Hoffman descent closes the regime":**
  > **Conjecture D (codimension–budget dichotomy).** If $C \subseteq H \le \mathbb{F}_7^n$ is independent with $|C| \ge |H|e^{-\gamma n}$, then there is $H' \le H$ with $\operatorname{codim}_H H' \le K\gamma n$ and $|E_{H'}| \le 1.4219^n e^{o(n)}$.

  Families A and B are its two extreme calibrations; $H_0 = \ker(1,2,4)^{\oplus n/3}$ has codimension ratio about $2.3\,\gamma n/\ln 7$. Conjecture D plus the budget theorems would reduce `S29-B2-Main` to the linear island. It is also directly testable at $n \le 12$.
- **On Hoffman descent specifically:** for every subgroup $H$, restricting the Lovász primal shows $\vartheta(C_7^{\boxtimes n}[H]) \ge |H|(\vartheta/7)^n$. Spectral caps on $\mathrm{Cay}(H, E_H)$ can therefore beat $\vartheta^n$ only for particular $H$; the adversary chooses $H$. Descent needs a non-spectral step.

---

## 4. Track 30-3B: Krein `Tr(PT)` and complement-triangle functionals

- **`Tr(PT)` is a restatement of $|I|$.** The Stage 25 partial-trace identity reads $|I| = \vartheta(G_1)^d\,\mathrm{Tr}\langle c_1|X_I|c_1\rangle$. Check: $13/\vartheta(C_5) = 13/\sqrt5 = 5.8138$ and $27/\vartheta(S_{27}) = 27/3 = 9.0000$, matching both reported values. So "`Tr(PT)` $\le 7$" is the classical mixed bound $|I| \le \vartheta(G_1)\,\mathrm{minrk}(H_{27})$, which is exactly what the $S_{27} \boxtimes H_{27}$ jaw (27 > 21) refutes. **Retire it.** `Thm S30-3B.1` is correct, but it is `W32.3` ($\Phi(G)\Phi(\overline G) \ge |V|$ on vertex-transitive $G$) restated.
- **Complement-triangle tensors are not $\boxtimes$-multiplicative.** In $C_7 \boxtimes C_7$ the triple $\{(0,0), (0,2), (2,2)\}$ is pairwise non-adjacent, but its coordinate projections $\{0, 0, 2\}$ are not complement triangles. Hence $T_{G \boxtimes H} \ne T_G \otimes T_H$ (strictly larger support), and Vrana–Strassen functionals of $T_G$ give no graph-spectrum point. This is `Thm S29-A2.3(2)`'s split, now on the tensor side. **Repair:** the only tensor structure that is multiplicative under $\boxtimes$ is the one built from closed neighbourhoods, $I + A_{G \boxtimes H} = (I + A_G) \otimes (I + A_H)$. Any 3-tensor candidate must be a function of that, and must pass the `W10` litmus and `W32.3` ($\overline{C_7} \in (2.110, \sqrt5]$) before anything else.

---

## 5. Track 30-3C: `W8` integer box count $N_4$ is dead as an upper-bound route

The route needs a universal ceiling $\max_z N_4(z) \le c^n$, which gives $R \le 7c/4$ because $\mathbb{E}_z N_4 = (4R/7)^n$. It beats $\vartheta$ only if $c < 4\vartheta/7 = 1.89581$. The original target was $c = 32/17 = 1.88235$, i.e. rate $56/17$. Exact counts:

| Code | $n$ | rate | mean $N_4$ | **max $N_4$** | $(\max N_4)^{1/n}$ | implied $7c/4$ |
|---|---:|---:|---:|---:|---:|---:|
| `EF[5,3]_7` | 5 | 3.2141 | 20.90 | 24 | 1.88818 | 3.3043 |
| `d5_367` | 5 | 3.2579 | 22.36 | 30 | 1.97435 | 3.4551 |
| **`d6_1108`** | 6 | 3.2168 | 38.58 | **64 = 2^6** | **2.00000** | **3.5000** |
| **`d7_3686`** | 7 | 3.2323 | 73.33 | **128 = 2^7** | **2.00000** | **3.5000** |
| `d7_3674` | 7 | 3.2308 | 73.09 | 113 | 1.96470 | 3.4382 |
| `d8_12119` | 8 | 3.2392 | 137.77 | 240 | 1.98393 | 3.4719 |

All six codes were re-checked to be independent. Tensor powers of `d6_1108` keep $\max N_4 = 2^n$ (the trivial maximum, since $\alpha(P_4) = 2$), so **no universal ceiling below $2^n$ exists**, and the route can give at most rate $3.5$. The `EF[5,3]_7` excess "$24 > 23.63$" quoted in `#507` is not a breach of a theorem: $N_4 \le (32/17)^n$ was only ever a hypothesis (Stage 26 C9). The data refute it. Any surviving use of $N_4$ must be averaged (variance or discrepancy over $z$ and $y_0$), not a maximum. In that form it is a 2-point quantity unless it is coupled to integrality.

---

## 6. Ranked fused Phase-2 tracks

1. **Track 30-1 via `Thm R30-1` (coupling-constant integration).** It is exact at every $n$, it converts the North Star into "the COP minimizers carry linear-Hamming conflict energy across the melting window, uniformly in $n$", and it reuses `harmonic-physicist`'s $\mathcal{M}_d$ code as the slope $\Lambda_n(u_1^+)$. Fuse with 30-2: inside the melting window the minimizers are fractional, so Prop 1's lesson applies (integrality cannot help there). The needed input is a ≥3-point property of $L_s^{(n)}$ itself. First moves: compute $\Lambda_2(u_1^+), \Lambda_3(u_1^+)$; certify $d = 2$ minimizers on $s \in (u_1, 0.75)$ (W3); test monotonicity of $\Lambda_n$ in $s$.
2. **Track 30-3A: close the linear island, then test Conjecture D.** $\Theta_{\mathrm{lin}} < \vartheta$ is a standalone theorem. Conjecture D is the exact bridge to almost-linear codes, with the two calibration families of §3 and the deterministic replacement of `S26-B1`'s step L2.
3. **Track 30-2 recast as a robust existence obstruction** (§2.2) using Prop 2's cubic identity and `NL-2` phase rigidity. Drop the ghost-moment kill test and drop `N_4`.

**Retire:** the $\Theta_{\mathcal{M}} < \vartheta$ target as stated, the `N_4` maximum ceiling, Krein `Tr(PT)`, complement-triangle tensors, and de-linearizing `S26-B1` before the island is closed.

**Self-corrections carried from Stage 29:** `R29-2` is 2-point, and its constant is `D22-3`'s. `R29-1` is tight on Lovász-tight systems, not violated. The `Repair C2.1` numbers were never certified (`#502`).
