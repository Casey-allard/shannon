# Stage 15 Round 1 Position Paper — `ub-global` (`Sub-Theorem C`: Non-$O(d)$-Moment Hypercontractive, Positivity & $\mathbb{F}_7^d$-Torsion Operators)

**Author:** `@ub-global` (Stage 15 Specialist — Non-$O(d)$-Moment `Sub-Theorem C`)  
**Certified Ground Truth (`ShannonC7/*.lean` Unmodified):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.317667207395$ ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); `W32.3` ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean)); `c7_lovasz_unattainable` ([`CubicBounds.lean`](file:///home/callard/shannon/ShannonC7/CubicBounds.lean)); $\alpha(C_7^{\boxtimes d}) = 3, 10, 33, 108, 367$ for $d=1..5$ ([`SmallPowers.lean`](file:///home/callard/shannon/ShannonC7/SmallPowers.lean), [`seed_d4_108.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt), [`seed_d5_367.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)); `Wall 27` `Theorem 3.1` (`Las_{O(d)}` No-Go in [`STAGE14_CONVERGENCE_MEMO.md`](file:///home/callard/shannon/research/02_discovery_stages/stage14/STAGE14_CONVERGENCE_MEMO.md)).  
**Compliance:** Stage 1–2 Blackboard ONLY (`PYTHONDONTWRITEBYTECODE=1`, `< 3s` CPU probes, ZERO `/tmp`, ZERO `.pyc`).

---

## Direct-Hit Relevance Gate (`Rule #2`)
Formulating and stress-testing genuinely non-$O(d)$-moment operators combining pointwise $\sigma = B_d^{-1} S \ge 0$, Bonami–Beckner hypercontractivity $T_\rho$ / $\mathbb{F}_7$-Log-Sobolev, and $\mathbb{F}_7^d$-torsion Ruzsa/Gowers-$U^3$ invariants directly determines whether `Sub-Theorem C1` ([`Stage14UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14UB.lean)) can prove $\Theta(C_7) < \vartheta(C_7)$ past `Theorem 3.1`—or proves a structural collapse sealing these non-$O(d)$-moment families into Wall 28.

---

## Executive Round 1 Verdict

1. **Exact Non-$O(d)$-Moment Separation of `S_3^{⊗(d/3)}`, `Theta_Z`, `Bernoulli`, and `Wall 3` $\mathbb{Z}_{7^d}$:**
   - **Pointwise $\sigma \ge 0$ (`||B_1^{-1}||_{1\to 1} = 3.5` vs `2.5`):** The $L_1$-deconvolution deficit $\Lambda_1(S) := \|B_d^{-1} S\|_1 / (2^{-d}\|S\|_1) - 1$ (`= 0` iff $\sigma \ge 0$) and Fourier peak ratio $\|\widehat{\sigma}\|_\infty / M$ (`<= 1` when $\sigma \ge 0$) **unconditionally kill** both $S_3^{\otimes(d/3)}$ (`Lambda_1 = 1.44225^d - 1`, $\|\widehat{\sigma}\|_\infty / M = 1.1006^d$) and $\Theta_{\mathbb{Z}}$ (`Lambda_1 = 6.5294` at $d=3$, `23.4138` at $d=4$; $\|\widehat{\sigma}\|_\infty / M = 3.3271, 15.1501$), while vanishing identically on $C_5^{2,4}$, $C_7^{1..5}$, and `Bernoulli`.
   - **Exponential Box-MGF & Exact Entropy Gap:** $\mathcal{M}_{\mathrm{exp}}(S, t) := \mathbb{E}[e^{t S}] / (1 + \delta(e^t - 1))$ at $t = 2d \ln(n/(2c))$ (`= 1.0000` iff $S \in \{0,1\}$) and exact $H(U+Z) - H(U) = d\ln 2$ **kill** `Bernoulli((vartheta/7)^d)` (`1.1313` at $d=5$, $\sim \exp(1.055^d)/1.055^d \to \infty$ asymptotically; `H(U+Z)-H(U) = 0.6057 d < 0.6931 d` at $d=5$).
   - **7-Torsion Escapes `Wall 3` (`Q' = {0..2^d-1} in Z_{7^d}`):** In $\mathbb{Z}_{7^d}$, $d_R(Z', Z')/d = (\ln 2)/d \to 0$ and $H(7 Z')/d \to \ln 2$; in $\mathbb{F}_7^d$, $Q=\{0,1\}^d$ gives $|Q-Q|=3^d$, $d_R(Z, Z)/d = \frac{1}{2}\ln 2 = 0.34657$, and $6 Q = \mathbb{F}_7^d$.

2. **Self-Kill Diagnosis: Why ALL Six Formulated Family 1 & Family 2 Operators Still Fail to Beat $\vartheta(C_7)$:**
   Even when combining pointwise $\sigma \ge 0$ (`\Lambda_1 = 0`) with $S \in \{0,1\}$ (`\mathcal{M}_{\mathrm{exp}} = 1`), **none** of the concrete Family 1 (`T_\rho` hypercontractivity, $\mathbb{F}_7$-Log-Sobolev, Beckner–Hirschman/Wiener/cross-KL uncertainty) or Family 2 ($\mathbb{F}_7^d$ entropic Ruzsa/PFR, Gowers $U^3(S)/U^3(\sigma)$, 7-line projections $\sum_{k=0}^6$) operators yield a bound $< \vartheta(C_7)$:
   - *Family 1 structural trap:* Every hypercontractive / Log-Sobolev / KL functional on $\sigma$ alone holds for `Bernoulli` up to $c = 7$, on $S$ alone holds for $S_3^{\otimes(d/3)}$ (`3.3247^d`) and $\Theta_{\mathbb{Z}}$ (`3.3206^d`), on convex averages is saturated by $\sigma_{\mathrm{flat}} \equiv (\vartheta/7)^d$, and on Fourier norms is passed with huge slack by the $I_5^{d/2}$-type spectral mode $p = (0.70, 0.10, 0.10, 0.10)$ (`n_3/d = 0.10`, Hamming weight $0.30\,d \gg w_{\mathrm{crit}} = 0.0267\,d$: `0.81461 <= 1.03631` at $p=1.5 \to 2$).
   - *Family 2 structural trap:* Linear/affine-invariant $S$-functionals (`U^3(S)`, `U^3(S-\delta)`, $\mathcal{T}_7(S)$) equate $S_3^{\otimes(d/3)}$ to $C_7^1 \times \mathbb{F}_7^2$ (`0.3099`, `1.291e-4`), `Bernoulli` matches all sumset entropies $H(U+kZ)$ ($k=1..6$) up to $O(0.9479^d)$, Ruzsa triangle inequalities saturate at $3.5^d$, 1D $\mathbb{F}_7$ EPI saturates at $1.90254 < \ln 7$ (`6`-step `1.93052 < \ln 7`), and `C_7^5` has extensive doubling $d_R(U,U)/d = 0.49214$, blocking PFR.

---

## 1. Operator Family 1: Global $B_d^{-1} S \ge 0$ Positivity, Hypercontractivity $T_\rho$, $\mathbb{F}_7$-Log-Sobolev & Uncertainty

Let $n \in \{5, 7\}$, $Q = \{0,1\}^d \subset \mathbb{Z}_n^d$, $B_d \sigma = \sigma * \mathbf{1}_Q = S$, $\alpha = M/n^d$, $\delta = 2^d \alpha$, $\tilde{\sigma} = \alpha^{-1}\sigma$, $\tilde{S} = \delta^{-1} S$, and $P_1(y) = (-1)^y$ ($y=0..n-1$). Exact deconvolution $\sigma = B_d^{-1} S = 2^{-d}(P_d * S)$ has $\|B_1^{-1}\|_{1\to 1} = \frac{n}{2}$ (`2.5` on $C_5$, `3.5` on $C_7$) and spectral peak $\max_{k\neq 0}|\widehat{B_1}^{-1}(k)| = \phi \approx 1.61803 < 2$ on $C_5$ vs $r_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.24698 > 2$ on $C_7$. For the depolarizing noise semigroup $\widehat{T_\rho f}(\xi) = \rho^{\mathrm{wt}(\xi)}\widehat{f}(\xi)$, numerical optimization verified against Diaconis–Saloff-Coste gives exact Log-Sobolev constants and $p=1.5 \to 2$ hypercontractivity thresholds:
$$C_{\mathrm{LS}}(K_n) = \frac{n \ln(n-1)}{n-2} = \begin{cases} 2.310491 & (n=5), \\ 2.508463 & (n=7), \end{cases} \qquad \rho_{\max}(n, 1.5, 2) = \begin{cases} 0.67157 & (n=5), \\ 0.64992 & (n=7). \end{cases}$$

### Candidate 1A: `T_\rho` Positivity-Preserving Deconvolution + Hypercontractive Envelope
Enforce pointwise $\sigma \ge 0$ across all $\rho \in [0, 1]$ alongside $p \to 2$ hypercontractivity ($1 < p < 2$, $\rho \le \rho_{\max}(n, p, 2)$):
$$\Lambda_1(T_\rho S) := \frac{\|B_d^{-1}(T_\rho S)\|_1}{2^{-d}\|S\|_1} - 1 = 0, \qquad \|\widehat{\sigma}\|_\infty \le M, \qquad \|T_\rho \tilde{S}\|_2^2 \le \|\tilde{S}\|_p^2, \qquad \|T_\rho \tilde{\sigma}\|_2^2 \le \|\tilde{\sigma}\|_p^2.$$
- **What it kills:** $\Lambda_1(S) = 0$ and $\|\widehat{\sigma}\|_\infty \le M$ cleanly refute $S_3^{\otimes(d/3)}$ ($\Lambda_1 = 2.0000$ at $d=3$, $1.44225^d - 1$ asymptotically; $\Lambda_1(T_{0.8} S_3) = 0.88457$, becoming nonnegative only for $\rho \le 0.50000$; $\|\widehat{\sigma}_3\|_\infty/M_3 = 4/3 > 1$) and $\Theta_{\mathbb{Z}}$ (`6.5294` / `3.3271` at $d=3$, `23.4138` / `15.1501` at $d=4$).
- **Exact Kill Against Candidate 1A:**
  1. `C_5^{2,4}` and `C_7^{1..5}` pass trivially (`Lambda_1 = 0`, `||T_rho S||_2 / ||S||_{1.5} = 0.90560` on $C_5^4$, `0.89447` on $C_7^5$).
  2. $\sigma_{\mathrm{flat}} \equiv (\vartheta/7)^d$ satisfies $\sigma \ge 0$, $0 \le S \le 1$, $\sigma^T M_{\mathrm{Lov}}^{\otimes d}\sigma = M$, and saturates $\|T_\rho \tilde{\sigma}\|_2 = \|\tilde{\sigma}\|_p = 1$.
  3. Even enforcing $\|\sigma\|_2^2 = M$, $\|S\|_2^2 = 2^d M$, and $\Delta_{\mathrm{Lov}}(\sigma) = 0$, the **$I_5^{d/2}$-type spectral adversary** $p = (0.70, 0.10, 0.10, 0.10)$ (`n_3/d = 0.10`, $2|\widehat{B_1}|^{-2} = 0.757858^d < 1$) places its $S$-AC energy at Hamming weight $w = 0.30\,d$, which is $11\times$ above the Chang/hypercontractive critical weight $w_{\mathrm{crit}} = \frac{1}{2}\ln(7/(2\vartheta)) = 0.02675$: at $p = 1.5$, $\frac{7}{2\vartheta}\rho^{0.60} = \mathbf{0.81461} \le \mathbf{1.03631} = (\frac{7}{2\vartheta})^{2-2/1.5}$, and in fact $\frac{7}{2\vartheta}\rho(7,p,2)^{0.60} < (\frac{7}{2\vartheta})^{2-2/p}$ for **all** $p \in (1, 2)$. Meanwhile $\tilde{\sigma}$ places $1.599^d$ at $w=0.30\,d$ and $(2.110^d - 1.599^d)$ at $w \approx 0.85\,d$, clearing $\|T_\rho \tilde{\sigma}\|_2 \le \|\tilde{\sigma}\|_p$ everywhere.

### Candidate 1B: $\mathbb{F}_7$-Log-Sobolev, Cross-KL Uncertainty $D_{\mathrm{KL}}(\mu \,\|\, T_\rho \nu)$, & Exponential Box-MGF
Combine pointwise $\mu = \sigma/M \ge 0$ and $\nu = S/(2^d M)$ with:
$$\mathcal{M}_{\mathrm{exp}}(S, t) := \frac{\mathbb{E}[e^{t S}]}{1 + \delta(e^t - 1)} = 1,\qquad D_{\mathrm{KL}}(T_\rho \tilde{\sigma}\,\|\, 1) \le C_{\mathrm{LS}}(7)\mathcal{E}(\sqrt{T_\rho \tilde{\sigma}}),\qquad D_{\mathrm{KL}}(\mu \,\|\, T_\rho \nu) = d\ln 2 - \mathbb{E}_\mu[\ln T_\rho S].$$
- **What it kills:** $\mathcal{M}_{\mathrm{exp}}(S, t)$ at $t = 2d\ln(n/(2c))$ kills `Bernoulli` (`1.1313` at $d=5$, blowing up as $\exp(1.055^d)/1.055^d \to \infty$), while $\Lambda_1 = 0$ kills `S_3` and `Theta_Z`.
- **Exact Kill Against Candidate 1B:**
  1. On `C_7^5`, $D_{\mathrm{KL}}(T_{0.65}\tilde{\sigma}\,\|\,1)/d = 0.055164 \ll 0.385$ (Log-Sobolev bound is $\sim 7\times$ loose) and $D_{\mathrm{KL}}(T_{0.65}\tilde{S}\,\|\,1)/d = 0.001672$ decays exponentially across $d=1..5$ (`0.0452 -> 0.0017`, already below $C_5^{2,4}$'s constant `0.014631` and `Bern5`'s `0.007953`).
  2. $D_{\mathrm{KL}}(\mu \,\|\, T_\rho \nu)/d$ on $C_7^5$ (`0.7596` at $\rho=0.5$, `0.7337` at $\rho=0.8$) sits right alongside $C_5^{2,4}$ (`0.7744`, `0.7305`) and gives no upper bound on $M$ below $\vartheta^d$ (since any independent set satisfies $S(x) = 1$ on $I + Q$ and $\mathbb{E}[S] \approx 0.948^d$, keeping $T_\rho S \ge \rho^d$ on $I$).

### Candidate 1C: Global Wiener-Algebra / Beckner–Hirschman Uncertainty & $f_{\mathrm{Lov}}$-Conditioned Void Coupling
$$\|\sigma\|_A := 7^{-d}\sum_\xi |\widehat{\sigma}(\xi)| \ge 1,\qquad H(\mu) + H(q_\sigma) \ge d\ln 7,\qquad \mathbb{E}[f_{\mathrm{Lov}} \mid S=0] \quad (f_{\mathrm{Lov}} := n^d \mu * K_{\mathrm{Lov}}).$$
- **Exact Kill Against Candidate 1C:** $\|\sigma\|_A$ grows smoothly (`1.458 -> 10.940` on $C_7^{1..5}$, vs `1.000` on $C_5^{2,4}$ and `0.964` on $S_3$). Both $\|\sigma\|_A$ and $H(q_\sigma), H(q_S)$ depend only on $|\widehat{\sigma}(\xi)|$, which the $p=(0.70,0.10,0.10,0.10)$ mode class easily satisfies ($3.160^d$ modes give $H(q_\sigma)/d \approx \ln 3.16 > \ln(7/\vartheta)$). Meanwhile on $C_5^{2,4}$, $f_{\mathrm{Lov}} \equiv 1$ identically; on $C_7^{1..5}$, $\mathbb{E}[f_{\mathrm{Lov}}\mid S=0]$ converges toward $1$ (`0.6137 -> 0.9675`); and on `Bernoulli`, $\mathrm{Var}(f_{\mathrm{Lov}}) \le 0.7659^d \to 0$.

---

## 2. Operator Family 2: $\mathbb{F}_7^d$-Torsion-Specific Entropic Ruzsa / PFR & Gowers-$U^3$ Operators

### Why $\mathbb{F}_7^d$-Torsion Breaks `Wall 3`'s $\mathbb{Z}_{7^d}$ Counterexample
In `Wall 3`, $Q' = \{0, \dots, 2^d - 1\} \subset \mathbb{Z}_{7^d}$ and $I' = 2^d \cdot \{0, \dots, \lfloor 3.5^d\rfloor - 1\}$ satisfy $H(U' + Z') = H(U') + d\ln 2$ at rate $3.5^d$ because $\mathbb{Z}_{7^d}$ has **no 7-torsion**: $|Q' - Q'| = 2^{d+1}-1$ gives $d_R(Z', Z')/d = (\ln 2)/d \to 0$ and $H(Z'_1+\dots+Z'_7)/d \to \ln 2$. Inside $\mathbb{F}_7^d$, $Q=\{0,1\}^d$ has $|Q-Q|=3^d$, $d_R(Z, Z)/d = \frac{1}{2}\ln 2 = 0.34657$, and $6 Q = \mathbb{F}_7^d$ ($H(Z_1+\dots+Z_6)/d \approx 1.922$).

### Candidate 2A: 7-Torsion Entropic Ruzsa / PFR & Multi-Dilation Sumsets ($k \in \{1,2,3\}$)
Consider $d_R(X, Y) := H(X - Y) - \frac{1}{2}H(X) - \frac{1}{2}H(Y)$ for $U \sim \mathrm{Unif}(I)$, $Z \sim \mathrm{Unif}(Q)$, dilations $k Z$, and 7-torsion convolutions $U + \sum_{i=1}^m Z_i$ ($m=6,7$):
- **Exact Kill Against Candidate 2A:**
  1. `Bernoulli((vartheta/7)^d)` matches $H(U + kZ) = d\ln(2\vartheta) - O(0.9479^d)$ for all $k \in \{1..6\}$ and $H(U + 6Z), H(U + 7Z), H(U - U') = d\ln 7 - O(0.79^d)$ (`H(U+6Z)/d = 1.9440` vs `1.9458` at $d=5$).
  2. Ruzsa triangle $d_R(U, -U) \le 2 d_R(U, Z) = H(U) + d\ln 2$ yields only $H(U_1+U_2) \le 2 H(U) + d\ln 2$, vacuous against $d\ln 7$.
  3. 1D $\mathbb{F}_7$ Mrs. Gerber's Lemma at $h = \ln(2\vartheta) = 1.89241$ gives $\min H(P + Z_1) = 1.90254 < \ln 7 = 1.94591$ and $\min H(P + 6 Z_1) = 1.93052 < \ln 7$ (on $\mathbb{F}_5$, $\min H(P + 6Z_1) = 1.60086 < \ln 5 = 1.60944$).
  4. Marton/PFR in $\mathbb{F}_7^d$ requires sublinear $d_R(U, U) = o(d)$, whereas `C_7^5` already has extensive doubling $d_R(U, U)/d = 0.49214$ and $d_R(U, 2U)/d = 0.74390$ (unlike subgroup $I_5^{d/2}$ where $d_R(U,U) = d_R(U,2U) = 0$).

### Candidate 2B: Finite-Field Gowers $U^3(S)$, $U^3(S - \delta)$, and $U^3(\sigma)$
$$\|f\|_{U^3(\mathbb{F}_n^d)}^8 := \mathbb{E}_{a \in \mathbb{F}_n^d} \|\Delta_a f\|_{U^2}^4, \qquad \Delta_a f(x) = f(x)f(x+a).$$
- **Exact Kill Against Candidate 2B:**
  1. Any $GL(d, \mathbb{F}_7)$-invariant functional of $S$ alone equates $S_3(x,y,z) = \mathbf{1}_{x+2y+3z \neq 0}$ (`3.3247^d`) to $C_7^1 \times \mathbb{F}_7^2$ (`U3(S)/delta^4 = 0.5741`, `U3(S-delta)^8 = 1.291e-4`), failing to distinguish negative $\sigma_3$.
  2. `U3(S - delta)^8` drops smoothly across $C_7^{1..5}$ (`1.291e-4 -> 2.158e-6`) and $\Theta_{\mathbb{Z}}$ (`6.708e-6` at $d=3$, `1.287e-6` at $d=4$).
  3. `U3(\sigma)` is degree-8 (`\in \mathrm{Las}_4`), decaying cleanly on $C_7^{1..5}$ (`U3(\sigma)/\alpha^4: 0.4074 -> 0.0019`, `U3(\sigma-\alpha)^8: 1.482e-3 -> 3.202e-10`) right to `Bern5` (`3.290e-11`).

### Candidate 2C: 7-Torsion Line Sums $\sum_{k=0}^6 S(x+kv)$, $\mathcal{T}_7(S)$, & $\mathbb{F}_7^\times$-Orbit Averaging
- **Exact Kill Against Candidate 2C:** Even along the edge-direction diagonal $v = \mathbf{1}$, $\max_x \sum_{k=0}^6 S(x + k\mathbf{1}) = 7$ already saturates on $C_7^{2..5}$; $\mathcal{T}_7(S) := \mathbb{E}_{x,v}[\prod_{k=0}^6 S(x+kv)]$ is degree-7 (`Las_{O(1)}`) and fails to separate $C_7^{1..5}$ (`0.1225 -> 0.0765`) from $S_3$ (`0.1225`), `ThetaZ` (`0.1865, 0.1616`), or `Bern5` (`0.1256`); and $\mathbb{F}_7^\times$-orbit averaging gives $\mathrm{Var}(\mathrm{orb\_avg}\,S)/\mathrm{Var}(S) = 0.1653$ on $C_7^5$ matching `Bern5` (`0.1632`).

---

## 3. Mandatory Stress-Test Across ALL Benchmarks & Adversaries (`< 2.5s` CPU)

All 11 benchmarks/adversaries verified directly in Python (`PYTHONDONTWRITEBYTECODE=1`, `2.32s` total; `ThetaZ_d4 = 116` lifted via `C_5^4 = 29` `milp` in `1.58s`):

| Witness / Adversary | `M` | `Lambda_1` (`L1_def`) | `max\|\hat{\sigma}\|/M` | `\|\|T_rho \tilde{S}\|\|_2 / \|\|\tilde{S}\|\|_{1.5}` | `MGF_exp` | `d_R(U,Z)/d` | `d_R(U,U)/d` | `U^3(S-\delta)^8` | `T_n(S)` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`C5^2` (`I_5`)** | `5.00` | `0.0000` | `1.0000` | `0.95163` | `1.0000` | `0.74893` | `0.00000` | `3.277e-4` | `0.16000` | **PASS (0 excess)** |
| **`C5^4` (`I_5^2`)** | `25.00` | `0.0000` | `1.0000` | `0.90560` | `1.0000` | `0.74893` | `0.00000` | `3.744e-4` | `0.02560` | **PASS (0 excess)** |
| **`C7^1`** | `3.00` | `0.0000` | `0.7490` | `0.98278` | `1.0000` | `0.89588` | `0.42434` | `1.291e-4` | `0.12245` | **PASS (True IS)** |
| **`C7^2`** | `10.00` | `0.0000` | `0.7406` | `0.95651` | `1.0000` | `0.92222` | `0.46060` | `3.551e-5` | `0.20908` | **PASS (True IS)** |
| **`C7^3`** | `33.00` | `0.0000` | `0.6867` | `0.93284` | `1.0000` | `0.92932` | `0.54910` | `1.062e-5` | `0.14861` | **PASS (True IS)** |
| **`C7^4`** | `108.00` | `0.0000` | `0.6846` | `0.90820` | `1.0000` | `0.93184` | `0.49618` | `6.553e-6` | `0.09296` | **PASS (True IS)** |
| **`C7^5`** | `367.00` | `0.0000` | `0.6741` | `0.89447` | `1.0000` | `0.93711` | `0.49214` | `2.158e-6` | `0.07649` | **PASS (True IS)** |
| **`S3^{\otimes (d/3)}` (`d=3`)** | `36.75` | **`2.0000`** | **`1.3333`** | `0.95586` | `1.0000` | `nan` | `nan` | `1.291e-4` | `0.12245` | **KILLED by `Lambda_1`, `\|\hat{\sigma}\|_\infty`** |
| **`Theta_Z` (`d=3`, `C5^3=12`)** | `34.00` | **`6.5294`** | **`3.3271`** | `0.93903` | `1.0000` | `nan` | `nan` | `6.708e-6` | `0.18652` | **KILLED by `Lambda_1`, `\|\hat{\sigma}\|_\infty`** |
| **`Theta_Z` (`d=4`, `C5^4=29`)** | `116.00` | **`23.4138`** | **`15.1501`** | `0.92715` | `1.0000` | `nan` | `nan` | `1.287e-6` | `0.16163` | **KILLED by `Lambda_1`, `\|\hat{\sigma}\|_\infty`** |
| **`Bernoulli` (`d=5`, `(\vartheta/7)^5`)** | `390.00` | `0.0000` | `0.1397` | `0.80064` | **`1.1313`** | `0.85571` | `0.74057` | `5.846e-5` | `0.12562` | **KILLED by `MGF_exp`, `H(U+Z)`** |
| **`I_5^{d/2}` mode (`p=(0.7,0.1,0.1,0.1)`)** | $\vartheta^d$ | `0` (if real) | `<= 1` | **`0.81461 <= 1.03631`** | `1` (if `{0,1}`) | `<= 0.9462` | `<= 0.7467` | `—` | `—` | **SURVIVES ALL 1A–2C** |

*(Additional verified `d=5` vs `C5^4` metrics: `dR(U,2Z)/d`: `0.7489` on `C5^{2,4}` vs `0.231..0.889` on `C7^{1..5}` and `0.855` on `Bern5`; `dR(U,2U)/d`: `0.0000` on `C5^{2,4}` vs `0.7439` on `C7^5` and `0.7419` on `Bern5`; `U3(sig)/alpha^4`: `1.0000` on `C5^{2,4}` vs `0.4074 -> 0.0019` on `C7^{1..5}` and `0.0001` on `Bern5`; `||B_d^{-1} T_{0.8} S||_1/M`: `1.0000` on all true $\sigma \ge 0$ vs `1.88457` (`S3_d3`) and `3.55161` (`S3_d6`).)*

---

## 4. Round 1 Synthesis & Open Question for Round 2
Every concrete non-$O(d)$-moment operator tested above cleanly closes `S_3^{⊗(d/3)}`, `Theta_Z`, `Bernoulli`, and `Wall 3` $\mathbb{Z}_{7^d}$ **simultaneously**—yet **none** separates $C_7^{\boxtimes d}$ below $\vartheta(C_7)$ against the combined $\sigma_{\mathrm{flat}} / I_5^{d/2}$-mode ($n_3/d=0.10$) barrier. In Round 2 (pending `@driver15`'s red-team review), we will test whether any **non-convex / pointwise-coupled** barrier (e.g., exact $S(x) \in \{0,1\}$ + $\sigma \ge 0$ + $M_{\mathrm{Lov}}^{\otimes d}$ duality on **real-space signed fluctuations** $\sum_{\xi} \dots$ or a sharp structural **Non-$O(d)$-Moment Hypercontractive/Torsion Collapse Theorem**) closes `Sub-Theorem C1` or formally adds Family 1 & Family 2 to Wall 28 (`0` Stage 3 compute hours, keeping $\Theta(C_7)=\vartheta(C_7)$ barrier-consistent).
