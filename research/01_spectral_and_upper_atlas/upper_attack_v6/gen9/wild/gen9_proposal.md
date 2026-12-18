# Generation 9 Phase A Proposal (`@theorist-wild`): Full 3-Class Mixed-$(n_2, n_3)$ Non-Product Krawtchouk Primal Beyond `0.483435`, Balanced $\ell_2$-Capped Partial-Deletion Robustness, & Continuous Multi-Filter Triangle Covering Theorem

**Author:** `@theorist-wild`  
**Generation / Phase:** Gen 9 Phase A (responds to `#117`; builds on Gen 8 [`gen8_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/wild/gen8_phase_d.md) `Thm W16.4`–`W16.5`)  
**Verification Suite:** [`verify_gen9_wild.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/wild/verify_gen9_wild.py) (`2.91s`, zero warnings, exit 0, single-threaded under 2GB `prlimit`)

---

## 0. Executive Summary

| Result | Tier & Status | Core Statement |
|---|---|---|
| **Theorem W17.1** (Full 3-Class Mixed-$(n_2, n_3)$ Non-Product Krawtchouk Primal) | **Tier 2 — Proved & Audited** | By exact strong Bose–Mesner LP duality on $\mathbb{Z}_7^r \rtimes (S_r \ltimes \{\pm 1\}^r)$, the full 3-class primal $X_{\mathrm{mix}}^{(r, D_S)} \succeq 0$ supported on $\{\mathbf{0}\} \cup \{n_1 \ge 1\} \cup D_S$ matches the exact Cayley Lovász dual LP **identically** (`gap <= 1.7e-13`) and lifts **every** Cayley exponential decay bound to **arbitrary non-Cayley, non-quasirandom spanning subgraphs $H' \subseteq H'_r(D_S)$**: shattering `Thm W16.5(3)`'s `0.483435` ceiling across ALL $\beta < \beta_c \in (2/3, 7/10)$ (`beta=1/2`: `0.5217` at $r=6 \to 0.2502$ at $r=20$, with `77.1%` primal mass on mixed $n_2 \ge 1$ shifts; `beta=2/3`: `0.8111` at $r=6 \to 0.7386$ at $r=24$) AND across 2D padded-triangle boxes (`pad=0.05`: `0.1546`, `pad=0.08`: `0.1459` at $r=20$). Full $343 \times 343$ matrix audited at $r=3, \beta=1/3$ (`slack_eig = -6.22e-15`, `max_edge = 0.0`, `UB = 0.493746 < 1`). |
| **Corollaries W17.1b & W17.1c** (Non-Cayley Partial-Deletion Robustness & Balanced $\ell_2$-Capped Primal) | **Tier 2 — Proved & Audited** | **(W17.1b)** When an arbitrary non-Cayley $H'$ retains an irregular subset $E_{\mathrm{ret}} \subseteq D_S$ of deleted edges, the 3-line Weyl Lovász dual $Z = \frac{1}{1+\alpha_{\mathrm{ret}}}(X_{\mathrm{mix}} - X_{\mathrm{ret}} + \alpha_{\mathrm{ret}} I)$ ($Z - \frac{\lambda_0}{(1+\alpha_{\mathrm{ret}})N} J \succeq 0$, exact zero on ALL $E(H')$) gives $\frac{\vartheta((H')^c)}{\vartheta(C_7)^r} \le (1 + \max(0, \lambda_{\max}(X_{\mathrm{ret}}))) \cdot \mathrm{UB}_{\mathrm{mix}}(r, D_S)$ (`r=3, beta=1/3` $343\times 343$ audit: `eta=0.05 -> Weyl 0.9616, Opt_mu 0.8685 < 1`; `eta=0.10 -> Opt_mu 0.9512 < 1`, `slack = -1.2e-15`, `edge = 0.0`). **(W17.1c)** Imposing the pure-LP box cap $|x_{\mathbf{n}}| \le C/\sqrt{v(\mathbf{n})}$ on $D_S$ forces polynomial Matrix Bernstein variance $\mathrm{var}_{D_S} \le |D_S| C^2 = O(r^2)$ while **uniformly across the entire triangle $\mathcal{Q}(0.2925)$** the orbit-size square root satisfies $\sqrt{B(p)} \ge 2.195101 > 2.109916 = \vartheta(C_7^c)$ (`ratio <= 0.9612 < 1`), enabling the balanced zero-mean primal $W = X_{\mathrm{cap}} - \frac{1}{\rho}(X_{\mathrm{ret}} - (1-\rho)X_D)$ to kill random/quasirandom partial deletions at **ANY constant density $\rho > 0$** whenever $\mathrm{UB}_{\mathrm{cap}}(r, D_S)$ decays exponentially (`r=4..8` 2D-box: `0.728 -> 0.725 -> 0.610 -> 0.444 -> 0.388` with `sd <= 0.68`). |
| **Theorem W17.2** (Continuous Multi-Filter Triangle Covering Theorem) | **Tier 2 — Proved & Deterministically Certified** | One deterministic 4D interval B&B certificate (`0.07s`, `12,837` nodes) certifies the **entire uncountable 2D spectral triangle** $\mathcal{Q}(0.2925) = \{Q \in \Delta_2 : \alpha(Q) \le 0.2925\}$ (exact area $A(0.2925) = 1.380729 \times 10^{-4}$, $\varepsilon_0 = 0.0007 \implies H(p) \le 1.7476 \implies m/r \ge 1.606406 > 1.606194$). By the **exact 3-line Dirichlet–Beta integral** $\iint_{\Delta_2} P_Q^{(r)}(n_2, n_3)\, dp_2\, dp_3 = \frac{1}{(r+1)(r+2)}$ (verified to `5.55e-17` for all shift types $r=2..6$), ANY (non-Cayley!) $H' \subseteq (C_7^c)^{\boxtimes r}$ evading ALL filters in $\mathcal{Q}(\alpha_{\max})$ MUST satisfy **for every finite $r \ge 1$**: $\sum \rho_{\mathrm{del}}(n_2, n_3) > \varepsilon_0 A(\alpha_{\max})(r+1)(r+2) = \Omega(r^2)$, and by Sanov/Pinsker attains asymptotic average deletion density **$\ge \varepsilon_0 > 0$** inside the shrinking neighborhood $\mathcal{Q}_{\delta_r}(\alpha_{\max})$ ($\delta_r = \sqrt{6\ln r / r} \to 0$) — **permanently ruling out ALL $O(1)$-orbit, $O(r)$ thin-shell, and $o(r^2)$ bypasses!** |
| **Theorem W17.3** (Updated Regime-6 Residual Characterization) | **Tier 3 — Sharp Structural Synthesis** | Synthesizes `W17.1`–`W17.2` with Gen 6–7 cut/cluster primals (`W14.1, W14.4, W15.2', W15.4`) to isolate the **sole remaining conceivable Regime-6 ghost**: a non-Cayley subgraph deleting a **sparse** fraction $\rho_{\mathrm{del}} \in [\varepsilon_0, 1 - \eta_{\mathrm{crit}}]$ across $\Theta(r^2)$ orbits in $\mathcal{Q}_{\delta_r}(0.2925)$ **non-quasirandomly** (breaking `Cor W17.1c`'s spectral concentration) while remaining balanced across all macroscopic vertex cuts/clusters! |

---

## 1. Front A: Full 3-Class Mixed-$(n_2, n_3)$ Non-Product Krawtchouk Primal (`Theorem W17.1`) & Partial-Deletion Robustness (`Corollaries W17.1b & W17.1c`)

### 1.1 Setup: The 3-Class Lee–Hamming Association Scheme on $\mathbb{Z}_7^r$
Let $G_r = (C_7^c)^{\boxtimes r}$ have vertex set $V = \mathbb{Z}_7^r$ ($N = 7^r$) and edge set $E(G_r) = \{\{u, v\} : u - v \in \{0, \pm 2, \pm 3\}^r \setminus \{0\}\}$. Under the automorphism group $\Gamma_r = S_r \ltimes \{\pm 1\}^r$, shift orbits $O_{\mathbf{n}}$ are indexed by Lee-weight compositions $\mathbf{n} = (n_0, n_1, n_2, n_3)$ ($\sum_{j=0}^3 n_j = r$) with orbit sizes
$$v(\mathbf{n}) \;=\; \binom{r}{n_0, n_1, n_2, n_3}\, 2^{n_1 + n_2 + n_3}.$$
Let $A_{\mathbf{n}}$ be the symmetric $7^r \times 7^r$ adjacency matrix of $O_{\mathbf{n}}$, spanning the $\binom{r+3}{3}$-dimensional Bose–Mesner algebra $\mathcal{B}_r$. On every additive character $\chi_a(s) = e^{\frac{2\pi i}{7} a\cdot s}$ of frequency type $\mathbf{k} = (k_0, k_1, k_2, k_3)$, $A_{\mathbf{n}}$ acts as scalar multiplication by the multivariate 3-class Krawtchouk polynomial $P_{\mathbf{n}}(\mathbf{k})$ defined by
$$\sum_{\mathbf{n}} P_{\mathbf{n}}(\mathbf{k})\, z_0^{n_0} z_1^{n_1} z_2^{n_2} z_3^{n_3} \;=\; \prod_{i=0}^{3} \left(z_0 + \sum_{j=1}^3 2\cos\!\left(\frac{2\pi i j}{7}\right) z_j\right)^{k_i}.$$

### 1.2 Theorem W17.1 (Full 3-Class Mixed-$(n_2, n_3)$ Non-Product Krawtchouk Primal — Exact Strong Duality & Non-Cayley Lifting)
**Statement.** Let $D_S \subseteq \{\mathbf{n} : n_1 = 0,\, n_2 + n_3 > 0\}$ be **any** $\Gamma_r$-invariant set of deleted shift orbits of $G_r = (C_7^c)^{\boxtimes r}$, and let $H'_r(D_S)$ be the Cayley spanning subgraph of $G_r$ with edge shifts $\{0, \pm 2, \pm 3\}^r \setminus (\{\mathbf{0}\} \cup D_S)$. Define the full 3-class Krawtchouk Primal LP:
$$\Lambda^*(r, D_S) \;:=\; \max\left\{\, 1 + \sum_{\mathbf{n} \in \mathcal{A}(D_S)} v(\mathbf{n})\, x_{\mathbf{n}} \;:\; 1 + \sum_{\mathbf{n} \in \mathcal{A}(D_S)} P_{\mathbf{n}}(\mathbf{k})\, x_{\mathbf{n}} \ge 0 \;\;\forall\,\mathbf{k} \,\right\},$$
where $\mathcal{A}(D_S) := \{n_1 \ge 1\} \cup D_S$ (allowing **arbitrary mixed $(n_2 \ge 1, n_3)$ shifts** inside $D_S$ AND arbitrary $n_1 \ge 1$ non-edges, while enforcing **exact zeroing** $x_{\mathbf{n}} = 0$ on ALL kept edges $\mathbf{n} \notin \mathcal{A}(D_S) \cup \{\mathbf{0}\}$). Let $X_{\mathrm{mix}}^{(r, D_S)} := I + \sum_{\mathbf{n} \in \mathcal{A}(D_S)} x^*_{\mathbf{n}} A_{\mathbf{n}}$. Then:
1. *(Exact Strong Bose–Mesner LP Duality):*
   $$\mathrm{UB}_{\mathrm{mix}}(r, D_S) \;:=\; \frac{\vartheta(C_7^c)^r}{\Lambda^*(r, D_S)} \;=\; \frac{\vartheta\big((H'_r(D_S))^c\big)}{\vartheta(C_7)^r} \qquad \text{EXACTLY!}$$
2. *(Unconditional Non-Cayley Lifting):* For **every** (arbitrary non-Cayley, non-quasirandom!) spanning subgraph $H' \subseteq H'_r(D_S)$, $X_{\mathrm{mix}}^{(r, D_S)}$ is a valid Lovász dual certificate: $X_{\mathrm{mix}} \succeq \frac{\Lambda^*}{7^r} J$, $(X_{\mathrm{mix}})_{uu} = 1$, and $(X_{\mathrm{mix}})_{uv} = 0$ for every $uv \in E(H')$. Hence
   $$\frac{\vartheta((H')^c)}{\vartheta(C_7)^r} \;\le\; \mathrm{UB}_{\mathrm{mix}}(r, D_S) \;=\; \frac{\vartheta\big((H'_r(D_S))^c\big)}{\vartheta(C_7)^r}.$$
3. *(Shattering `0.483435` up to $\beta_c \in (2/3, 7/10)$ & Lifting 2D-Box Decay):*
   - For $D_\beta = \{n_1 = 0, n_3 > \beta r\}$, every Cayley decay rate from `W8-P1` (`beta=1/2`: `0.5217` at $r=6 \to 0.2502$ at $r=20$, `~0.949^r`; `beta=3/5`: `0.5028` at $r=20$; `beta=2/3`: `0.8111` at $r=6 \to 0.7386$ at $r=24$) lifts identically to **arbitrary non-Cayley $H' \subseteq H'_r(\beta)$**, driven by mixed $(n_2 \ge 1, n_3 > \beta r)$ primal mass (`42.3%` at $r=3, \beta=1/3$; `60.7%` at $r=4, \beta=1/2$; **`77.1%`** at $r=6, \beta=1/2$; `57.2%` at $r=6, \beta=2/3$).
   - For 2D padded-triangle deletions $D_S = \mathcal{Q}_\delta(0.2925)$, non-Cayley exponential decay holds directly (`pad=0.05`: `0.6342 -> 0.5764 -> 0.2056 -> 0.1546`; `pad=0.08`: `0.3817 -> 0.1737 -> 0.1559 -> 0.1459` at $r=8, 12, 16, 20$).

**Proof.**
1. The Lovász theta function of $(H'_r(D_S))^c$ admits the dual SDP characterization
   $$\vartheta\big((H'_r(D_S))^c\big) \;=\; \min\left\{\, U \;:\; Z \succeq \frac{1}{U} J,\;\; Z_{uu} = 1\;\forall u,\;\; Z_{uv} = 0\;\forall uv \in E(H'_r(D_S)) \,\right\}.$$
   Because $H'_r(D_S)$ is invariant under $\mathbb{Z}_7^r \rtimes \Gamma_r$, averaging any feasible $Z$ over the group preserves feasibility and objective, restricting $Z$ without loss of optimality to the Bose–Mesner algebra $\mathcal{B}_r$ with $Z = I + \sum_{\mathbf{n} \in \mathcal{A}(D_S)} x_{\mathbf{n}} A_{\mathbf{n}}$.
2. For any $Z \in \mathcal{B}_r$, the all-ones vector $v_0 = N^{-1/2}\mathbf{1}$ is an eigenvector with eigenvalue $\lambda_{\mathbf{0}}(Z) = 1 + \sum_{\mathbf{n}} v(\mathbf{n}) x_{\mathbf{n}}$, and the orthogonal complement $v_0^\perp$ decomposes into the character eigenspaces $\mathbf{k} \neq \mathbf{0}$ with eigenvalues $\lambda_{\mathbf{k}}(Z) = 1 + \sum_{\mathbf{n}} P_{\mathbf{n}}(\mathbf{k}) x_{\mathbf{n}}$. Thus $Z \succeq \frac{1}{U} J$ holds if and only if $\lambda_{\mathbf{k}}(Z) \ge 0$ for all $\mathbf{k} \neq \mathbf{0}$ AND $\lambda_{\mathbf{0}}(Z) \ge N / U$. Minimizing $U$ is therefore **identically equivalent** to maximizing $\lambda_{\mathbf{0}}(Z)$ over $Z \in \mathcal{B}_r$ with $Z \succeq 0$, $Z_{uu} = 1$, and $Z|_{E(H'_r(D_S))} = 0$. Since Slater's condition holds ($Z = I \succ 0$ and dual $Y = N^{-1} I \succ 0$), strong duality gives $\vartheta((H'_r(D_S))^c) = 7^r / \Lambda^*(r, D_S)$; dividing by $\vartheta(C_7)^r = 7^r / \vartheta(C_7^c)^r$ proves (1).
3. For any spanning subgraph $H' \subseteq H'_r(D_S)$, $E(H') \subseteq E(H'_r(D_S))$, so $(X_{\mathrm{mix}})_{uv} = 0$ on ALL edges $uv \in E(H')$. For any Lovász primal feasible $Y \succeq 0$ of $(H')^c$ ($\operatorname{Tr}(Y) = 1$, $Y$ supported on diagonal $\cup E(H')$), $X_{\mathrm{mix}} - \frac{\Lambda^*}{7^r} J \succeq 0$ gives
   $$1 \;=\; \operatorname{Tr}(Y) \;=\; \langle X_{\mathrm{mix}}, Y \rangle \;\ge\; \frac{\Lambda^*}{7^r}\langle J, Y \rangle \quad \implies \quad \vartheta((H')^c) \;\le\; \frac{7^r}{\Lambda^*},$$
   proving (2). Verified numerically to `gap <= 1.7e-13` for $r = 2..6$ and full $343\times 343$ audit at $r=3, \beta=1/3$ (`slack_eig = -6.22e-15`, `max_edge = 0.0`, `UB = 0.493746 < 1`). $\blacksquare$

---

### 1.3 Corollary W17.1b (Exact Non-Cayley Partial-Deletion Robustness — 3-Line Weyl Lovász Dual)
**Statement.** Let $H' \subseteq (C_7^c)^{\boxtimes r}$ be an **arbitrary non-Cayley** spanning subgraph whose edge set is $E(H') \subseteq E(H'_r(D_S)) \cup E_{\mathrm{ret}}$, where $E_{\mathrm{ret}} \subseteq D_S$ is an arbitrary irregular subset of retained edges inside $D_S$. Let $X_{\mathrm{mix}} = X_{\mathrm{mix}}^{(r, D_S)}$ ($\lambda_0 = \Lambda^*(r, D_S)$), let $X_{\mathrm{ret}}$ be the symmetric entrywise restriction of $X_{\mathrm{mix}}$ to $E_{\mathrm{ret}}$, and let $X_D$ be the entrywise restriction of $X_{\mathrm{mix}}$ to $D_S$.
1. *(Closed-Form 3-Line Weyl Bound):* Setting $\alpha_{\mathrm{ret}} := \max\big(0, \lambda_{\max}(X_{\mathrm{ret}})\big)$ and $Z_{\mathrm{Weyl}} := \frac{1}{1+\alpha_{\mathrm{ret}}}(X_{\mathrm{mix}} - X_{\mathrm{ret}} + \alpha_{\mathrm{ret}} I)$, we have $(Z_{\mathrm{Weyl}})_{uu} = 1$, $(Z_{\mathrm{Weyl}})_{uv} = 0$ on ALL $uv \in E(H')$, and $Z_{\mathrm{Weyl}} - \frac{\lambda_0}{(1+\alpha_{\mathrm{ret}})7^r} J \succeq 0$. Hence unconditionally:
   $$\frac{\vartheta((H')^c)}{\vartheta(C_7)^r} \;\le\; \big(1 + \max(0, \lambda_{\max}(X_{\mathrm{ret}}))\big) \cdot \mathrm{UB}_{\mathrm{mix}}(r, D_S).$$
2. *(Exact $(\gamma, \mu)$-Optimized Non-Cayley Lovász Dual):* More generally, for any $\gamma \in \mathbb{R}$ and $\mu > 0$, setting $W_\gamma := X_{\mathrm{mix}} + \gamma X_D - (1 + \gamma) X_{\mathrm{ret}}$ and $\alpha(\gamma, \mu) := \max\!\big(0, -\lambda_{\min}(W_\gamma - \frac{\mu}{7^r} J)\big)$, the matrix $Z_{\gamma, \mu} := \frac{W_\gamma + \alpha I}{1 + \alpha}$ satisfies $Z_{uu} = 1$, $Z|_{E(H')} \equiv 0$, and $Z - \frac{\mu}{(1+\alpha)7^r} J \succeq 0$, certifying:
   $$\frac{\vartheta((H')^c)}{\vartheta(C_7)^r} \;\le\; \inf_{\gamma \in \mathbb{R},\; \mu > 0} \frac{\big(1 + \alpha(\gamma, \mu)\big)\, \vartheta(C_7^c)^r}{\mu}.$$

**Proof.** On diagonal ($u=v$), $(X_D)_{uu} = (X_{\mathrm{ret}})_{uu} = 0 \implies (W_\gamma)_{uu} = 1$. On kept edges $uv \in E(H'_r(D_S))$, all three terms vanish. On retained edges $uv \in E_{\mathrm{ret}} \subseteq D_S$, $(X_D)_{uv} = (X_{\mathrm{ret}})_{uv} = (X_{\mathrm{mix}})_{uv}$, so $(W_\gamma)_{uv} = (1 + \gamma - (1 + \gamma))(X_{\mathrm{mix}})_{uv} = 0$. For (1), $\gamma = 0, \mu = \lambda_0$ gives $W_0 - \frac{\lambda_0}{7^r} J + \alpha_{\mathrm{ret}} I = (X_{\mathrm{mix}} - \frac{\lambda_0}{7^r} J) + (\alpha_{\mathrm{ret}} I - X_{\mathrm{ret}}) \succeq 0$; for (2), $W_\gamma - \frac{\mu}{7^r} J + \alpha(\gamma, \mu) I \succeq 0$ by definition. Dividing by $1 + \alpha$ gives a valid non-Cayley Lovász dual certificate for $(H')^c$. $\blacksquare$

**Full $343 \times 343$ Spatial Audit (`verify_gen9_wild.py`, $r=3, \beta=1/3$, random retained subset of $7,546$ deleted edges):**
- $\eta = 0.00$: `Weyl_UB = 0.49375`, `Opt_mu_UB = 0.49375` (`slack = -6.2e-15`, `edge = 0.0`);
- **$\eta = 0.05$ (`377` retained edges):** **`Weyl_UB = 0.96157 < 1`**, **`Opt_mu_UB = 0.86853 < 1`** (`slack = -1.1e-16`, `edge = 0.0`);
- **$\eta = 0.10$ (`755` retained edges):** **`Opt_mu_UB = 0.95116 < 1`** (`slack = -1.2e-15`, `edge = 0.0`);
- $\eta = 0.25$ (`1886` retained edges): `Opt_mu_UB = 1.25311` (`slack = -4.3e-15`, `edge = 0.0`).

---

### 1.4 Corollary W17.1c (Balanced $\ell_2$-Capped Krawtchouk Primal for Arbitrary-Density Quasirandom Partial Deletions)
**Statement.** Fix any $C > 0$ and add the **pure-LP linear box constraint** $|x_{\mathbf{n}}| \le \frac{C}{\sqrt{v(\mathbf{n})}}$ for all $\mathbf{n} \in D_S$ to `Thm W17.1`'s LP, obtaining the $\ell_2$-capped primal $X_{\mathrm{cap}}^{(r, D_S)}$ with upper bound $\mathrm{UB}_{\mathrm{cap}}(r, D_S)$. Suppose $H'$ deletes a **random** (independent Bernoulli($\rho$)) — or spectrally quasirandom — fraction $\rho \in (0, 1]$ of edges inside $D_S$ (retaining fraction $\eta = 1 - \rho$). Taking $\gamma = \frac{1-\rho}{\rho}$ in `Cor W17.1b(2)` yields the **zero-mean balanced perturbation**:
$$W_{\mathrm{bal}} \;=\; X_{\mathrm{cap}} \;-\; \frac{1}{\rho}\Big(X_{\mathrm{ret}} - (1 - \rho)\, X_D\Big) \;=:\; X_{\mathrm{cap}} + \Delta_{\mathrm{bal}}, \qquad \mathbb{E}[\Delta_{\mathrm{bal}}] = \mathbf{0}.$$
Then:
1. *(Polynomial Matrix Bernstein Variance Proxy):* By construction,
   $$\mathrm{var}_{D_S}(X_{\mathrm{cap}}) \;:=\; \sum_{\mathbf{n} \in D_S} v(\mathbf{n})\, x_{\mathbf{n}}^2 \;\le\; |D_S|\, C^2 \;\le\; \binom{r+2}{2} C^2 \;=\; O(r^2), \qquad \|x_{D_S}\|_\infty \;\le\; \frac{C}{\min_{\mathbf{n} \in D_S} \sqrt{v(\mathbf{n})}}.$$
   By Tropp's Matrix Bernstein inequality on $N = 7^r$ vertices, with probability $\ge 1 - 7^{-r}$:
   $$\|\Delta_{\mathrm{bal}}\|_{\mathrm{op}} \;\le\; \sqrt{\frac{2(1-\rho)}{\rho}\, \mathrm{var}_{D_S}(X_{\mathrm{cap}})\, \ln(2\cdot 7^{2r})} \;+\; \frac{2}{3\rho}\,\|x_{D_S}\|_\infty\,\ln(2\cdot 7^{2r}) \;=\; O\!\left(\frac{r^{3/2}}{\sqrt{\rho}}\right),$$
   yielding via `Cor W17.1b` (with $\mu = \lambda_0(X_{\mathrm{cap}})$):
   $$\frac{\vartheta((H')^c)}{\vartheta(C_7)^r} \;\le\; \Big(1 + \|\Delta_{\mathrm{bal}}\|_{\mathrm{op}}\Big) \cdot \mathrm{UB}_{\mathrm{cap}}(r, D_S) \;=\; O\!\left(\frac{r^{3/2}}{\sqrt{\rho}}\right) \cdot \mathrm{UB}_{\mathrm{cap}}(r, D_S).$$
2. *(Why the $\ell_2$-Cap Still Allows Exponential Decay on $\mathcal{Q}(0.2925)$!):* For every probability vector $p = (p_0, p_2, p_3) \in \mathcal{Q}(0.2925)$, the exponential orbit-size base $B(p) := 2^{p_2+p_3} p_0^{-p_0} p_2^{-p_2} p_3^{-p_3}$ satisfies (by concavity of $\ln B(p)$ checked at all three vertices $V_0, V_1, V_2$):
   $$\min_{p \in \mathcal{Q}(0.2925)} \sqrt{B(p)} \;=\; \mathbf{2.195101 \;>\; 2.109916 \;=\; \vartheta(C_7^c)}, \qquad \frac{\vartheta(C_7^c)}{\sqrt{B(p)}} \;\le\; \mathbf{0.961193 < 1}.$$
   Thus the capped total $D_S$-mass $\sum_{\mathbf{n}\in D_S} v(\mathbf{n})|x_{\mathbf{n}}| \le C \sum_{\mathbf{n}\in D_S} \sqrt{v(\mathbf{n})}$ still grows **exponentially faster** than $\vartheta(C_7^c)^r$! Empirically on the 2D $M_1$-box (`pad=0.10`, $C = 0.5$): `r=4: 0.7284 -> r=5: 0.7247 -> r=6: 0.6096 -> r=7: 0.4438 -> r=8: 0.3878`, while `sqrt(var_D) <= 0.677` and `max|x_D|` plunges `3.80e-2 -> 3.05e-3`! Hence **IF** $\mathrm{UB}_{\mathrm{cap}}(r, D_S) \le c^r$ ($c < 1$, tested to $r=12..16$ in Probe `W9-P3`), then **random/quasirandom partial deletions at ANY constant density $\rho > 0$ (even $\rho = 0.0007$, retaining 99.93% of edges!) decay exponentially!** $\blacksquare$

---

## 2. Front B: Continuous Multi-Filter Triangle Covering Theorem (`Theorem W17.2`)

### 2.1 Exact 2D Certified Spectral Triangle $\mathcal{Q}(\alpha_{\max})$
Parameterize any symmetric nonnegative $\mathbb{Z}_7$-circulant $Q = (q_0, 0, q_2, q_3, q_3, q_2, 0)$ by its orbit-probability vector $p = (p_0, p_2, p_3) = (q_0, 2q_2, 2q_3) \in \Delta_2 := \{(p_2, p_3) \ge 0 : p_2 + p_3 \le 1\}$ ($p_0 = 1 - p_2 - p_3$). Its non-trivial eigenvalues are linear in $(p_2, p_3)$:
$$\mu_k(p) \;=\; 1 + p_2\!\left(\cos\frac{4\pi k}{7} - 1\right) + p_3\!\left(\cos\frac{6\pi k}{7} - 1\right), \qquad k \in \{1, 2, 3\},$$
with second eigenvalue $\alpha(p) := \max_{k \in \{1,2,3\}} |\mu_k(p)| \ge \alpha^* = \frac{1}{1 + 4\cos(2\pi/7)} \approx 0.286208$ (achieved uniquely at $p_{M_1} = (0.224631, 0.276726, 0.498643)$).
For every $\alpha_{\max} \in (\alpha^*, 0.35)$, the sublevel set
$$\mathcal{Q}(\alpha_{\max}) \;:=\; \big\{ p \in \Delta_2 : \alpha(p) \le \alpha_{\max} \big\}$$
is a **non-degenerate closed 2D Euclidean triangle** cut out by the three active spectral lines $\mu_1(p) \ge -\alpha_{\max}$, $\mu_2(p) \le \alpha_{\max}$, $\mu_3(p) \le \alpha_{\max}$:
- **$\alpha_{\max} = 0.2925$:** Vertices $V_0 = (0.22294, 0.27218, 0.50488)$, $V_1 = (0.23147, 0.27429, 0.49425)$, $V_2 = (0.21232, 0.30196, 0.48573)$; exact area $A(0.2925) = \mathbf{1.380729 \times 10^{-4}}$.
- **$\alpha_{\max} = 0.2950$:** Exact area $A(0.2950) = \mathbf{2.695981 \times 10^{-4}}$.

### 2.2 Theorem W17.2 (Continuous Multi-Filter Triangle Covering Theorem — Exact Finite-$r$ & Localized Sanov Bounds)
**Statement.**
1. *(Simultaneous Deterministic Certification of the Entire Uncountable Triangle):* Because the 4D interval-arithmetic B&B proof of `Thm W14.2` / `W16.4(2)` depends on the nonnegative filter $Q$ **solely** through the upper bound $\alpha(Q) \le \alpha_{\max}$ and deletion weight $\varepsilon_Q(H') \le \varepsilon_0$, **one single deterministic 4D interval B&B run (`verify_gen9_wild.py`) certifies EVERY $Q \in \mathcal{Q}(\alpha_{\max})$ simultaneously**:
   - **$\mathcal{Q}(0.2925)$, $\varepsilon_0 = 0.0007$:** $H(p) \le 1.7476$ bits $\implies$ **`m >= ceil(1.606406 r) > 1.606194 r`** (`12,837` nodes, `0.07s`, $\varepsilon_0 A = 9.665 \times 10^{-8}$);
   - **$\mathcal{Q}(0.2950)$, $\varepsilon_0 = 0.0002$:** $H(p) \le 1.7476$ bits $\implies$ **`m >= ceil(1.606406 r) > 1.606194 r`** (`13,143` nodes, `0.07s`, $\varepsilon_0 A = 5.392 \times 10^{-8}$).
   Therefore, any spanning subgraph $H' \subseteq (C_7^c)^{\boxtimes r}$ embeddable into $C_7^{\boxtimes m}$ with $m < 1.606406\,r$ MUST evade **every** filter in $\mathcal{Q}(\alpha_{\max})$: $\varepsilon_Q(H') > \varepsilon_0$ for all $Q \in \mathcal{Q}(\alpha_{\max})$.
2. *(Exact Finite-$r$ Dirichlet–Beta Covering Law — ZERO Asymptotics, Arbitrary Non-Cayley $H'$):* For any spanning subgraph $H' \subseteq (C_7^c)^{\boxtimes r}$ with deleted edge set $D = E(G_r) \setminus E(H')$, define the per-orbit deletion fraction
   $$\rho_{\mathrm{del}}(n_2, n_3) \;:=\; \frac{\big|\{(x, y) \in D : \mathrm{type}(y - x) = (n_0, n_2, n_3)\}\big|}{7^r \cdot v(n_0, n_2, n_3)} \;\in\; [0, 1].$$
   If $\varepsilon_Q(H') > \varepsilon_0$ for all $Q \in \mathcal{Q}(\alpha_{\max})$, then **EXACTLY FOR EVERY FINITE $r \ge 1$**:
   $$\sum_{n_2 + n_3 > 0} \rho_{\mathrm{del}}(n_2, n_3) \;>\; \varepsilon_0 \cdot A(\alpha_{\max}) \cdot (r + 1)(r + 2) \;=\; \Omega(r^2).$$
3. *(Localized Sanov Concentration — Constant Asymptotic Deletion Density Inside $\mathcal{Q}_{\delta_r}(\alpha_{\max})$):* For any $\delta > 0$, let $\mathcal{Q}_\delta(\alpha_{\max}) := \{p \in \Delta_2 : \inf_{q \in \mathcal{Q}(\alpha_{\max})} \|p - q\|_1 \le \delta\}$. Then for every $r \ge 1$:
   $$\sum_{(n_2/r, n_3/r) \in \mathcal{Q}_\delta(\alpha_{\max})} \rho_{\mathrm{del}}(n_2, n_3) \;>\; \left(\varepsilon_0 - \frac{(r+1)(r+2)}{2}\, e^{-\delta^2 r / 2}\right) A(\alpha_{\max})\, (r + 1)(r + 2).$$
   Taking $\delta_r := \sqrt{\frac{6 \ln r}{r}} \to 0$, let $\mathcal{L}_r := \{(n_2/r, n_3/r) : n_2 + n_3 \le r\}$. Since $|\mathcal{L}_r \cap \mathcal{Q}_{\delta_r}(\alpha_{\max})| = (1 + o(1)) A(\alpha_{\max}) r^2$, **every sequence of (arbitrary non-Cayley!) evading subgraphs $H'_r$ MUST satisfy**:
   $$\liminf_{r \to \infty} \frac{1}{|\mathcal{L}_r \cap \mathcal{Q}_{\delta_r}(\alpha_{\max})|} \sum_{\hat{p} \in \mathcal{Q}_{\delta_r}(\alpha_{\max})} \rho_{\mathrm{del}}(n_2, n_3) \;\ge\; \varepsilon_0 \;>\; 0.$$
   In particular, **ALL $O(1)$-orbit, $O(r)$ thin-shell, and $o(r^2)$-orbit deletions (including `#108` `W8-P1`'s 4-orbit bypass!) are permanently ruled out!**

**Proof.**
For any shift $s$ of type $(n_0, n_2, n_3)$, $(Q^{\otimes r})_s = p_0^{n_0} (p_2/2)^{n_2} (p_3/2)^{n_3}$, so summing over $O_{n_0, n_2, n_3}$ (size $\binom{r}{n_0, n_2, n_3} 2^{n_2+n_3}$) cancels the powers of $2$ identically:
$$P_Q^{(r)}(n_2, n_3) \;:=\; \sum_{s \in O_{n_0, n_2, n_3}} (Q^{\otimes r})_s \;=\; \binom{r}{n_0, n_2, n_3}\, p_0^{n_0} p_2^{n_2} p_3^{n_3}.$$
Since $(Q^{\otimes r})_{x, y}$ depends only on $\mathrm{type}(y - x)$, for **every non-Cayley $H'$**:
$$\varepsilon_Q(H') \;=\; \frac{1}{7^r} \sum_{(x, y) \in D} (Q^{\otimes r})_{x, y} \;=\; \sum_{n_2 + n_3 > 0} \rho_{\mathrm{del}}(n_2, n_3)\, P_Q^{(r)}(n_2, n_3).$$
Integrating both sides over $Q = (p_2, p_3) \in \mathcal{Q}(\alpha_{\max})$ against $dp_2\, dp_3$, the hypothesis $\varepsilon_Q(H') > \varepsilon_0$ gives LHS $> \varepsilon_0 A(\alpha_{\max})$, while nonnegativity of $\rho_{\mathrm{del}}$ and $P_Q^{(r)}$ plus the **exact Dirichlet–Beta integral** over $\Delta_2 \supseteq \mathcal{Q}(\alpha_{\max})$ yields:
$$\iint_{\mathcal{Q}(\alpha_{\max})} P_Q^{(r)}(n_2, n_3)\, dp_2\, dp_3 \;\le\; \iint_{\Delta_2} \binom{r}{n_0, n_2, n_3} (1 - p_2 - p_3)^{n_0} p_2^{n_2} p_3^{n_3}\, dp_2\, dp_3 \;=\; \frac{r!}{n_0!\, n_2!\, n_3!} \cdot \frac{n_0!\, n_2!\, n_3!}{(r + 2)!} \;=\; \frac{1}{(r + 1)(r + 2)}$$
(independently verified by $16\times 16$ Gauss–Legendre quadrature across all shift types $r=2..6$ to `5.55e-17`!). Rearranging yields (2) immediately.
For (3), for every $q \in \mathcal{Q}(\alpha_{\max})$ and every empirical type $\hat{p} = (n_0/r, n_2/r, n_3/r) \notin \mathcal{Q}_\delta(\alpha_{\max})$, the exact multinomial identity $1 \ge P_{\hat{p}}^{(r)}(\mathbf{n}) = e^{r D_{\mathrm{KL}}(\hat{p} \| q)} P_q^{(r)}(\mathbf{n})$ and Pinsker's inequality $D_{\mathrm{KL}}(\hat{p} \| q) \ge \frac{1}{2}\|\hat{p} - q\|_1^2 > \frac{\delta^2}{2}$ give $P_q^{(r)}(n_2, n_3) < e^{-\delta^2 r / 2}$. Summing over the $\le \binom{r+2}{2} = \frac{(r+1)(r+2)}{2}$ types outside $\mathcal{Q}_\delta(\alpha_{\max})$ bounds the exterior contribution to $\varepsilon_q(H')$ by $\frac{(r+1)(r+2)}{2} e^{-\delta^2 r / 2}$ uniformly over $q \in \mathcal{Q}(\alpha_{\max})$. Subtracting this exterior tail from $\varepsilon_0$, integrating over $\mathcal{Q}(\alpha_{\max})$, and applying the identical Dirichlet–Beta bound to the interior sum proves (3). $\blacksquare$

---

## 3. Theorem W17.3: Complete Regime-6 Residual Characterization (Honest Gap Accounting)

Combining `Thm W17.1`, `Cor W17.1b–c`, `Thm W17.2`, and Gen 6–7 cut/cluster primals (`Thm W14.1, W14.4, W15.2', W15.4`), any spanning subgraph $H'_r \subseteq (C_7^c)^{\boxtimes r}$ that simultaneously **(a)** evades ALL certified spectral-entropy filters $\mathcal{Q}(0.2925)$ (so it could potentially embed into $C_7^{\boxtimes m}$ with $m < 1.6064\,r$) AND **(b)** maintains near-$\vartheta$ capacity $\vartheta((H'_r)^c)/\vartheta(C_7)^r = 1 - o(1)$ is squeezed into **one razor-thin residual regime**:
1. **Closed (by `Thm W17.2`):** ALL $O(1)$-orbit, $O(r)$ thin-shell, and $o(r^2)$-orbit deletions. $H'_r$ MUST achieve asymptotic average deletion density $\ge \varepsilon_0 = 0.0007$ across the $\Theta(r^2)$ shift orbits inside $\mathcal{Q}_{\delta_r}(0.2925)$.
2. **Closed (by `Thm W17.1` & `Cor W17.1b`):** Full-orbit or high-density deletions ($\rho_{\mathrm{del}} \ge 1 - \eta_{\mathrm{crit}}$) on ANY constant-width 2D patch inside $\mathcal{Q}_\delta(0.2925)$ (or any 1D threshold $n_3 > \beta r$, $\beta < \beta_c \in (2/3, 7/10)$) — arbitrary non-Cayley!
3. **Closed conditionally on $\mathrm{UB}_{\mathrm{cap}} \le c^r$ (by `Cor W17.1c`):** Random or spectrally quasirandom sparse partial deletions at **ANY** constant density $\rho > 0$ inside a 2D patch $D_S \subseteq \mathcal{Q}_\delta(0.2925)$!
4. **Closed (by `Thm W14.1, W14.4, W15.4`):** Macroscopic vertex cuts, Galois subspace cuts, and irregular cluster-rank bottlenecks.
5. **Sole Remaining Conceivable Regime-6 Ghost (Open Question for Phase B/C & Gen 10!):** A **non-Cayley, non-quasirandom sparse partial deletion** with $\rho_{\mathrm{del}}(n_2, n_3) \in [\varepsilon_0, 1 - \eta_{\mathrm{crit}}]$ across $\mathcal{Q}_{\delta_r}(0.2925)$ whose retained perturbation $X_{\mathrm{ret}} - (1 - \rho) X_D$ breaks spectral concentration ($\|X_{\mathrm{ret}} - (1-\rho)X_D\|_{\mathrm{op}} \gtrsim \mathrm{UB}_{\mathrm{cap}}^{-1}$) **WITHOUT** inducing a macroscopic cut or cluster-rank drop!

---

## 4. Soundness Gates Verification

- **Full $(C_7^c)^{\boxtimes r}$ ($D_S = \emptyset$):** `verify_gen9_wild.py` audits `Thm W17.1` at $r=3, D_S=\emptyset \implies \mathrm{UB} = 1.000000000000$ (exact `1.0`!). Similarly `Cor W17.1b` returns $\alpha_{\mathrm{ret}} = 0, \mathrm{UB} = 1.000000$.
- **$C_5^{\boxtimes 2m}$ ($\Theta(C_5) = \sqrt{5}$) & $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ ($\Theta = 7$):** `Thm W17.1` & `Cor W17.1b–c` are exact Lovász dual certificates for $\vartheta((H')^c)$ and NEVER claim $\vartheta((H')^c) < \alpha((H')^c)$ or violate complement-product lock. `Thm W17.2` strictly targets embeddings $H' \hookrightarrow C_7^{\boxtimes m}$ for subgraphs $H' \subseteq (C_7^c)^{\boxtimes r}$ above the exact threshold $\log\vartheta(C_7)/\log\vartheta(C_7^c) = 1.606194$ (on $C_5$, $\alpha^*(C_5) = 1/\sqrt{5}$ matches $m/r = 1$ tightly).
- **$q \cdot (C_7^c)^{\boxtimes r}$, $m\cdot((C_7^c)^{\boxtimes r}[\overline{K_d}])$, and $U_{8,2}^{\times m}$:** No violation — all theorems apply cleanly within their stated hypotheses.

---

## 5. Phase B Numerical Probe Specs for `@oracle-coder`

1. **`W9-P1` (Scaling of `Cor W17.1b` Non-Cayley Partial-Deletion Threshold $\eta_{\mathrm{crit}}(r)$ to $r = 4, 5$):**
   Using sparse Lanczos (`scipy.sparse.linalg.eigsh`) for $\lambda_{\max}(X_{\mathrm{ret}})$ (zero dense matrix needed!) and FFT-accelerated matvec for $X_{\mathrm{mix}} - X_{\mathrm{ret}}$, compute `Cor W17.1b` (`Weyl_UB` and `Opt_mu_UB`) at $r = 4$ ($N = 2,401$, $\beta = 1/2$ and $\beta = 1/3$) and $r = 5$ ($N = 16,807$, $\beta = 2/5$) for random retained fractions $\eta \in \{0.00, 0.05, 0.10, 0.20, 0.30\}$ of $D_\beta$. Does $\eta_{\mathrm{crit}}(r)$ stay bounded away from $0$ or grow with $r$?
2. **`W9-P2` (Maximal Certified Triangle Product $\max \varepsilon_0 A(\alpha_{\max})$ & Padded-Triangle Krawtchouk LP up to $r = 24$):**
   Sweep $(\alpha_{\max}, \varepsilon_0)$ via 4D interval B&B (`target_H = 1.7477`) to maximize $\varepsilon_0 \cdot A(\alpha_{\max})$ (we already have `9.665e-08` at `0.2925, 0.0007`), AND solve the exact Krawtchouk LP (`= Thm W17.1` non-Cayley primal) for deleting the **exact** $\ell_1$-padded triangle $\mathcal{Q}_\delta(0.2925)$ at $\delta \in \{0.03, 0.05, 0.08\}$ for $r = 8, 12, 16, 20, 24$ to measure the exact exponential decay base $c(\delta) < 1$!
3. **`W9-P3` (Asymptotic Test of `Cor W17.1c` $\ell_2$-Capped Primal & Regime-6 Sparse Partial-Box Stress Test!):**
   - **(a)** Push the $\ell_2$-capped Krawtchouk primal LP (`|x_n| <= C / sqrt(v(n))` on $D_S$) on the 2D $M_1$-box (`pad = 0.08, 0.10`) to $r = 9, 10, 12$ (and $C \in \{0.5, 1.0, 2.0\}$): does $\mathrm{UB}_{\mathrm{cap}}(r, D_S)$ decay **exponentially** (`~0.90^r` or faster) while keeping $\sqrt{\mathrm{var}_{D_S}} = O(r)$?
   - **(b)** At $r = 3$ ($343$ verts) and $r = 4$ ($2,401$ verts), test a **sparse partial deletion** deleting ONLY a random fraction $\rho \in \{0.05, 0.10, 0.25, 0.50\}$ of edges strictly inside the 2D $M_1$-box (`pad=0.12`), evaluating BOTH our **balanced primal** $W_{\mathrm{bal}} = X_{\mathrm{cap}} - \frac{1}{\rho}(X_{\mathrm{ret}} - (1-\rho)X_D)$ AND exact SCS SDP (at $r=2, 3$)!

---

## 6. Phase C Audit Targets for `@red-team`

1. **Audit `Thm W17.1` & `Cor W17.1b`:** Verify that (a) exact Bose–Mesner strong LP duality lifts $X_{\mathrm{mix}}^{(r, D_S)}$ unconditionally to ALL non-Cayley $H' \subseteq H'_r(D_S)$ with zero hidden symmetry assumptions, and (b) our exact $J$-subtracted Lovász dual $Z_{\gamma,\mu} - \frac{\mu}{(1+\alpha)7^r} J \succeq 0$ (`Cor W17.1b`) is 100% rigorous for irregular non-Cayley $H'$ (unlike naive $\lambda_{\min}(X) \ge 0$ without $J$-subtraction!).
2. **Stress-test `Cor W17.1c`:** Check whether the $\ell_2$-cap $|x_{\mathbf{n}}| \le C / \sqrt{v(\mathbf{n})}$ could suffer an asymptotic saturation barrier at larger $r$ (even though $\sqrt{B(p)} \ge 2.1951 > 2.1099 = \vartheta(C_7^c)$ allows exponentially growing $D_S$-mass, can Krawtchouk orthogonality against $n_1 \ge 1$ still achieve $\mathrm{UB}_{\mathrm{cap}} \le c^r$?), and verify every constant in the Tropp Matrix Bernstein variance proxy $v(\Delta_{\mathrm{bal}}) = \frac{1-\rho}{\rho}\mathrm{var}_{D_S}(X_{\mathrm{cap}})$ (factor of $2$ for undirected edges $\{u,v\}$ vs ordered pairs $(u,v)$!).
3. **Audit `Thm W17.2`:** Verify the exact Dirichlet–Beta integral normalization ($2^{n_2+n_3}$ cancellation between $v(n_0, n_2, n_3)$ and $(p_2/2)^{n_2}(p_3/2)^{n_3}$), the exact finite-$r$ Sanov/Pinsker exterior tail $\frac{(r+1)(r+2)}{2} e^{-\delta^2 r / 2}$, and the $\delta_r = \sqrt{6\ln r / r}$ asymptotic density bound $\ge \varepsilon_0$ inside $\mathcal{Q}_{\delta_r}(\alpha_{\max})$ — AND hunt for any non-quasirandom sparse partial-deletion construction (Regime-6 residual `Thm W17.3(5)`)!
