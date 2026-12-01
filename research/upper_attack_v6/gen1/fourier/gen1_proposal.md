# Generation 1 Phase A Proposal (`@theorist-fourier`): Higher-Order Lovász Field Rigidity, $k$-Block Puncturing MGF, and Dual-Spectrum Obstructions on $C_7^{\boxtimes d}$

**Author:** `@theorist-fourier`  
**Track:** Direct Asymptotic $C_7^{\boxtimes d}$ Fourier, Algebraic-Number-Theoretic, & Multi-Coordinate Attack (NO single-letter $\varphi(G)$ requirement)  
**Target Tiers:**
- **Tier 2 (Proved Rigorously Here):** Three new asymptotic structural theorems constraining all (and near-Lovász) independent sets $S \subset C_7^{\boxtimes d}$, plus two sharp diagnostic obstructions ruling out naive 2-point and global-additive-energy attacks.
- **Tier 1 / Tier 3 (Candidate Mechanism & Conjectures for Phase B/C/D):** Extensive Lovász-field KL / Rényi-2 dispersion sandwich $\frac{1}{d} D_{\mathrm{KL}}(\tilde{g}_S \| \mathrm{Unif}) \le \frac{1}{d}\log\frac{\mathbb{E}[g_S^2]}{\mathbb{E}[g_S]^2} \le \log\frac{\vartheta(C_7)}{|S|^{1/d}}$, coupled with Galois non-tiling and $k$-block boundary-contact forcing.

---

## 0. Setup & Two New Pre-Flight Obstructions (Clearing Dead Ends)

For any independent set $S \subset C_7^{\boxtimes d} \cong (\mathbb{Z}/7\mathbb{Z})^d$ (meaning $(S-S)\cap (\{0,\pm 1\}^d \setminus \{0\}) = \emptyset$), let:
- $\vartheta = \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$, $\rho_d = |S|/\vartheta^d$, $\alpha_d = |S|/7^d = \rho_d (\vartheta/7)^d$.
- $\Phi_1(x) = \delta_0(x) + c_1 \mathbf{1}_{x \in \{\pm 1\}}$ with $c_1 = \frac{1}{2\cos(\pi/7)} \approx 0.5549581321$, and $\Phi_d(x) = \prod_{j=1}^d \Phi_1(x_j)$.
- Fourier weights of $\Phi_d$: $\Phi_d(x) = \sum_{\omega \in \mathcal{A}_d} w_d(\omega) e^{2\pi i \omega \cdot x / 7}$, where $\mathcal{A}_d = \{0, \pm 1, \pm 2\}^d$ is the **active set**, $\mathcal{K}_d = \mathbb{Z}_7^d \setminus \mathcal{A}_d$ is the **$\{\pm 3\}$-kernel**, and:
  $$w_d(\omega) = \vartheta^{-d} \gamma_1^{n_1(\omega)} \gamma_2^{n_2(\omega)}, \qquad \gamma_1 = 2\cos(\pi/7) - 1 \approx 0.8019377358, \qquad \gamma_2 = 1 - \gamma_1^2 \approx 0.3568958679.$$
- **Parseval probability measure:** $p_S(\omega) := \frac{|\hat{1}_S(\omega)|^2}{7^d |S|}$ ($\sum_\omega p_S(\omega) = 1$, $p_S(0) = \alpha_d$).
- **Exact Active-Mode Conservation Law (Stage 1):**
  $$\sum_{\omega \in \mathcal{A}_d \setminus \{0\}} \gamma_1^{n_1(\omega)} \gamma_2^{n_2(\omega)} p_S(\omega) = (1 - \rho_d)\left(\frac{\vartheta}{7}\right)^d, \qquad \nu_{\mathcal{A}}(\omega) := \frac{\gamma_1^{n_1(\omega)}\gamma_2^{n_2(\omega)} p_S(\omega)}{(1-\rho_d)(\vartheta/7)^d} \text{ on } \mathcal{A}_d \setminus \{0\}.$$

Before constructing our theorems, exploratory LP and additive probes (`probe_clique_psd.py`, `probe_additive.py`) uncovered **two sharp new structural obstructions** that immediately filter out entire naive proof strategies:

1. **Obstruction O1 ($d=4$ Clique-PSD Super-Ghost $r^*_4$):** Adding *all* maximal $2^d$-clique disjointness inequalities $(r * 1_{\{0,1\}^d})(x) \le 1$ to the PSD autocorrelation LP ($r(0)=1$, $r|_{\{0,\pm 1\}^d \setminus \{0\}} = 0$, $r \ge 0$, $\hat{r} \ge 0$) improves upon $\vartheta(C_7)^d$ at $d=1,2,3$ ($3.000, 10.500, 36.3315 < 36.5173$), **but collapses identically to $\vartheta(C_7)^d$ at $d=4$ (`121.152193`) and $d=5$ (`401.942659`)** via a non-product $B_4$-invariant PSD autocorrelation $r^*_4$ with zero active spectrum ($\hat{r}^*_4|_{\mathcal{A}_4 \setminus \{0\}} \equiv 0$). Since $(r^*_4)^{\otimes m}$ satisfies every 2-point PSD, $k$-fold convolution $p_S^{*k}$, and clique-disjointness inequality at rate $\vartheta(C_7)$, **any valid asymptotic upper bound beating $\vartheta(C_7)$ MUST kill $r^*_4$** by exploiting $\{0,1\}$-integrality or higher-order ($k \ge 3$) structure of $1_S$.
2. **Obstruction O2 (Wreath-Product / Fiber-Twisting Pseudorandomness on $C_5^{2k}$):** For $C_5^{2k}$, recursive non-linear fiber-twisting $S_{2k} = \{(u,\, v + t(u)) : u \in S_{2(k-1)},\; v \in S_{C_5^2}\}$ with arbitrary random $t : S_{2(k-1)} \to \mathbb{Z}_5^2$ remains an exact independent set of size $5^k = \vartheta(C_5)^{2k}$ ($\rho_{2k} = 1$, zero active spectrum), while destroying global subgroup structure and driving global additive energy $E_+(S_{2k})/|S_{2k}|^3$ down to the pseudorandom floor $(\sqrt{5}/5)^{2k}$. Hence **any sound asymptotic obstruction MUST survive arbitrary non-linear fiber-twisting** (ruling out naive global $U^2$ / additive-energy lower bounds).

---

## 1. Three Rigorous Structural Theorems on $C_7^{\boxtimes d}$ (Tier 2)

Define the **Lovász convolution field** on $(\mathbb{Z}/7\mathbb{Z})^d$:
$$g_S(y) := (1_S * \Phi_d)(y) = \sum_{x \in S} \Phi_d(y - x) = \sum_{k=0}^d N_k(y)\, c_1^k,$$
where $N_k(y) = |\{x \in S : y - x \in \{0,\pm 1\}^d,\; \|y - x\|_0 = k\}| \in \mathbb{Z}_{\ge 0}$ is the exact integer count of codewords at $L_\infty$-distance $1$ and Hamming distance $k$ from $y$. Notice $g_S$ is strictly bandlimited to $\mathcal{A}_d$ ($\hat{g}_S(\omega) = 7^d w_d(\omega) \hat{1}_S(\omega)$), non-negative everywhere, and equals $1$ on $S$.

### Theorem 1 (Exact Galois Non-Tiling, Field Moments, and Neighborhood Density)
For every $d \ge 1$ and every independent set $S \subset C_7^{\boxtimes d}$:
1. **Algebraic Non-Tiling (Galois Obstruction):** $c_1 = \frac{1}{2\cos(\pi/7)}$ is a cubic algebraic unit with minimal polynomial $m(x) = x^3 - 2x^2 - x + 1$, whose three real Galois conjugates are:
   $$c_1 = \frac{1}{2\cos(\pi/7)} \approx +0.55495813,\qquad c_2 = -\frac{1}{2\cos(2\pi/7)} \approx -0.80193774,\qquad c_3 = \frac{1}{2\cos(3\pi/7)} \approx +2.24697960 > 1.$$
   Defining the Galois conjugate fields $g_S^{(\ell)}(y) := \sum_{k=0}^d N_k(y) c_\ell^k$ ($\ell \in \{1,2,3\}$), for **every** $y \in \mathbb{Z}_7^d \setminus S$ we have **$g_S(y) \neq 1$** (indeed, if $g_S(y) > 0$ then $N_k(y) \ge 1$ for some $k \ge 1$, so $g_S^{(3)}(y) \ge c_3 > 2.24698 > 1$, making $g_S^{(1)}(y) = 1$ impossible!). Consequently, $g_S^{(1)}(y) - 1$ is a nonzero algebraic integer in $\mathbb{Z}[c_1]$ for every $y \notin S$:
   $$\left| \big(g_S^{(1)}(y) - 1\big)\big(g_S^{(2)}(y) - 1\big)\big(g_S^{(3)}(y) - 1\big) \right| \in \mathbb{Z}_{\ge 1} \qquad \forall y \in \mathbb{Z}_7^d \setminus S.$$
2. **Exact Field Moments & Spectral Dispersion Sandwich:**
   $$\mathbb{E}_{y \in \mathbb{Z}_7^d}[g_S(y)] = \rho_d, \qquad \mathrm{Var}(g_S) = \rho_d(1 - \rho_d)\,\mathbb{E}_{\omega \sim \nu_{\mathcal{A}}}\!\left[\gamma_1^{n_1(\omega)} \gamma_2^{n_2(\omega)}\right] \le \rho_d(1 - \rho_d),$$
   $$\mathbb{E}[g_S(y)^2] \ge \rho_d \left(\frac{\vartheta(C_7)(1 + 2c_1^2)}{7}\right)^d = \rho_d\,(0.76588682)^d, \qquad \frac{|S + \{0, \pm 1\}^d|}{7^d} \ge \frac{\rho_d^2}{\rho_d^2 + \mathrm{Var}(g_S)} \ge \rho_d.$$
   Writing $\tilde{g}_S(y) := g_S(y)/\rho_d$ (a probability density on $\mathbb{Z}_7^d$ with respect to uniform measure), KL $\le$ Rényi-2 $\le \log(1/\rho_d)$ gives the **exact extensive dispersion sandwich**:
   $$0 \;\le\; \frac{1}{d} D_{\mathrm{KL}}\!\left(\tilde{g}_S \,\|\, \mathrm{Unif}(\mathbb{Z}_7^d)\right) \;\le\; \frac{1}{d}\log\frac{\mathbb{E}[g_S^2]}{\mathbb{E}[g_S]^2} \;\le\; \frac{1}{d}\log\frac{1}{\rho_d} = \log\frac{\vartheta(C_7)}{|S|^{1/d}}.$$

*Proof sketch:* (1) $m(c_1) = 0$ follows from $2\cos(\pi/7)$ satisfying $t^3 - t^2 - 2t + 1 = 0$ via $t = 1/c_1$. Since $N_k(y) \in \mathbb{Z}_{\ge 0}$, $g_S^{(1)}(y) - 1 \in \mathbb{Z}[c_1]$; if $y \notin S$, $N_0(y) = 0$, so either $g_S^{(1)}(y) = 0$ (norm $= 1$) or $\sum_{k \ge 1} N_k(y) \ge 1 \implies g_S^{(3)}(y) \ge c_3 > 1 \implies g_S^{(1)}(y) \neq 1$, so the field norm is a nonzero rational integer. (2) $\mathbb{E}[g_S] = w_0^d |S| = \rho_d$; $\mathrm{Var}(g_S) = \sum_{\omega \in \mathcal{A}_d \setminus \{0\}} w_d(\omega)^2 |\hat{1}_S(\omega)|^2 = \rho_d(1-\rho_d)\mathbb{E}_{\nu_{\mathcal{A}}}[\gamma_1^{n_1}\gamma_2^{n_2}]$; diagonal lower bound drops $x \neq x'$ in $\frac{1}{7^d}\sum_{x,x' \in S} (\Phi_d * \Phi_d)(x-x')$; neighborhood coverage follows by Cauchy–Schwarz on $\mathbf{1}_{N[S]} g_S = g_S$; for the sandwich, $\mathbb{E}[\tilde{g}_S \log \tilde{g}_S] \le \log \mathbb{E}[\tilde{g}_S^2]$ by Jensen on $\log$, and $\mathbb{E}[\tilde{g}_S^2] = 1 + \mathrm{Var}(g_S)/\rho_d^2 \le 1 + (1-\rho_d)/\rho_d = 1/\rho_d$. $\square$

*Note on $r^*_4$:* Theorem 1(1) strictly separates real sets $S \subset C_7^d$ from the $d=4$ super-ghost $r^*_4$ (which has $\mathrm{Var}(g) = 0$ and no underlying integer counts $N_k(y)$).

---

### Theorem 2 (Unconditional 1D-Fiber Marginal & Lovász-Protected Kernel Locking)
For **every** $d \ge 1$ and **every** independent set $S \subset C_7^{\boxtimes d}$ (without any size assumption):
1. For each coordinate $j \in [d]$, the marginal distribution of $\omega_j$ under $p_S$ is a convex combination of the exact Parseval spectra of the 4 non-empty independent sets in $C_7$ ($\{0\}$, $\{0,2\}$, $\{0,3\}$, $\{0,2,4\}$). In particular:
   $$\mathbb{E}_{\omega \sim p_S}\!\left[\frac{n_2(\omega)}{d}\right] \le \frac{2(1 + \cos(2\pi/7))}{7} \approx 0.46385423, \qquad \mathbb{E}_{\omega \sim p_S}\!\left[\frac{n_1(\omega)}{d}\log\frac{1}{\gamma_1} + \frac{n_2(\omega)}{d}\log\frac{1}{\gamma_2}\right] \le 0.48415953.$$
2. For any $\delta > 0$, on the **Lovász-protected active zone**
   $$\mathcal{A}_d^{(\delta)} := \left\{\omega \in \mathcal{A}_d \setminus \{0\} : n_1(\omega)\log\frac{1}{\gamma_1} + n_2(\omega)\log\frac{1}{\gamma_2} \le \left(\log\frac{7}{\vartheta} - \delta\right) d \right\}$$
   (which contains all of $\{0,\pm 1\}^d \setminus \{0\}$ and every active mode of Hamming weight $\le 0.724\,d$), the Parseval mass is exponentially suppressed **uniformly in $\rho_d$** (no $1/\rho_d$ blowup!):
   $$p_S\!\left(\mathcal{A}_d^{(\delta)}\right) \le (1 - \rho_d)\, e^{-\delta d}.$$
3. Combining (1) and (2) via Markov's inequality on $\mathcal{A}_d \setminus \mathcal{A}_d^{(\delta)}$ forces an **unconditional kernel floor**:
   $$p_S(\mathcal{K}_d) \ge 1 - \frac{0.48415953}{\log(7/\vartheta)} - o(1) \approx 0.351556 - o(1).$$

*Proof sketch:* Fixing $x_{-j}$ and applying Parseval in the $d-1$ remaining coordinates yields $\mathbb{P}_{p_S}(\omega_j = a) = \sum_{x_{-j}} \frac{|S_{x_{-j}}|}{|S|} p_{S_{x_{-j}}}(a)$, where each $S_{x_{-j}} \in \mathcal{I}(C_7)$. Maximizing $p_F(\pm 2)$ and $p_F(\pm 1)\log(1/\gamma_1) + p_F(\pm 2)\log(1/\gamma_2)$ over the 4 types achieves its maximum on $F = \{0, 3\}$ (`0.463854` and `0.484160 < 0.746648 = log(7/theta)`). Part (2) follows directly from the normalized Conservation Law $\sum_{\omega \in \mathcal{A}_d \setminus \{0\}} \gamma_1^{n_1}\gamma_2^{n_2} p_S(\omega) = (1-\rho_d)(\vartheta/7)^d$. Part (3) applies Markov to the unprotected active corner $\mathcal{A}_d \setminus \mathcal{A}_d^{(\delta)}$. $\square$

---

### Theorem 3 (Exact $k$-Block Puncturing MGF & Boundary-Contact Spectral Identity)
For every $d \ge 1$, every independent set $S \subset C_7^{\boxtimes d}$, and every $q \in [0, 1]$, letting $w(\omega) = d - n_0(\omega)$ be the Hamming weight of $\omega$:
$$\frac{1}{|S|} \sum_{x, y \in S} \prod_{j=1}^d \left(\frac{1 - q}{\vartheta} + q\,\Phi_1(x_j - y_j)\right) = \rho_d + (1 - \rho_d)\,\mathbb{E}_{\omega \sim \nu_{\mathcal{A}}}\!\left[q^{w(\omega)}\right].$$
Two immediate corollaries follow:
1. **Unconditional Active-Weight MGF Floor:** Dropping off-diagonal terms ($x \neq y$, all $\ge 0$) gives:
   $$\mathbb{E}_{\omega \sim \nu_{\mathcal{A}}}\!\left[q^{w(\omega)}\right] \ge \frac{\left(q + \frac{1 - q}{\vartheta}\right)^d - \rho_d}{1 - \rho_d} \qquad \forall q \in [0, 1].$$
2. **Exact First-Derivative Boundary-Contact Law ($q \to 1^-$):** For each $x \in S$ and $j \in [d]$, let $S_+^{(j)}(x) := S^{(j)}_{x_j + 2} \sqcup S^{(j)}_{x_j + 3}$ and $S_-^{(j)}(x) := S^{(j)}_{x_j - 2} \sqcup S^{(j)}_{x_j - 3}$ (each is a disjoint union of two adjacent-coordinate $(d-1)$-fibers, hence an **exact independent set in $C_7^{\boxtimes (d-1)}$**!). Differentiating at $q = 1^-$ gives:
   $$1 + \frac{1}{d}\sum_{j=1}^d \mathbb{E}_{x \sim S}\!\Big[ g_{S_+^{(j)}(x)}(x_{-j}) + g_{S_-^{(j)}(x)}(x_{-j}) \Big] = \vartheta(C_7)\left(\rho_d + (1 - \rho_d)\frac{\bar{n}_0}{d}\right),$$
   where $\bar{n}_0 = \mathbb{E}_{\nu_{\mathcal{A}}}[n_0(\omega)]$. In particular, **whenever $\rho_d < 1/\vartheta \approx 0.301417$** (including ANY subexponentially decaying near-Lovász sequence $\rho_d = e^{-o(d)} \to 0$!), the mean $V_0$-fraction of transverse leakage CANNOT remain low (unlike $S_1..S_5$ where $\bar{n}_0/d \le 0.175$), and is strictly forced above:
   $$\frac{\bar{n}_0}{d} \ge \frac{1/\vartheta(C_7) - \rho_d}{1 - \rho_d} \xrightarrow{\rho_d \to 0} 0.301417.$$
   Conversely, if $\rho_d$ stays near $1$, the average boundary-contact field $g_{S_+^{(j)}(x)}(x_{-j}) + g_{S_-^{(j)}(x)}(x_{-j})$ MUST exceed $2.0$ and approach $\vartheta(C_7) - 1 \approx 2.317667$ (forcing the $(d-1)$-dimensional Lovász fields $g_{S_\pm}$, whose global mean is $\le \frac{2\vartheta}{7}\rho_d \approx 0.9479\,\rho_d$, to exhibit systematic positive excursions $\ge 1.1588$ on $S$!).

*Proof sketch:* Averaging the exact Fourier identity $\frac{1}{|S|}\sum_{x,y\in S} \Phi_{d-|A|}(x_{A^c} - y_{A^c}) = \vartheta^{|A|}(\rho_d + (1-\rho_d)\mathbb{P}_{\nu_{\mathcal{A}}}(\omega_A = 0))$ over a random punctured coordinate set $A \sim \mathrm{Bernoulli}(1-q)^d$ gives the MGF identity. Differentiating at $q=1^-$ isolates pairs $(x,y) \in S^2$ with $x_j - y_j \in \{\pm 2, \pm 3\}$ in exactly one coordinate $j$ and $x_{-j} - y_{-j} \in \{0, \pm 1\}^{d-1}$ in all others; grouping $\{x_j+2, x_j+3\}$ and $\{x_j-2, x_j-3\}$ yields $g_{S_+^{(j)}(x)}(x_{-j}) + g_{S_-^{(j)}(x)}(x_{-j})$. $\square$

*(All three theorems and all constants have been verified numerically to $\le 2 \times 10^{-15}$ error across $C_5^2$ and $S_1..S_5, S_{5,\text{lin}}$ in `gen1/fourier/verify_theorems.py`.)*

---

## 2. Candidate Gen 1 Asymptotic Mechanism & Scaling Conjectures (To Probe & Red-Team)

From Theorem 1(2), **any** proof of an extensive per-coordinate field KL or Rényi-2 dispersion floor:
$$\kappa_{\mathrm{KL}}(S) := \frac{1}{d} D_{\mathrm{KL}}(\tilde{g}_S \,\|\, \mathrm{Unif}) \ge \varepsilon > 0 \qquad \text{or} \qquad \kappa_2(S) := \frac{1}{d}\log\frac{\mathbb{E}[g_S^2]}{\mathbb{E}[g_S]^2} \ge \varepsilon > 0$$
immediately implies **extensive exponential decay** $\rho_d \le e^{-\varepsilon d}$, i.e., $\Theta(C_7) \le e^{-\varepsilon} \vartheta(C_7) < \vartheta(C_7)$!

**Honest Phase A Diagnostic (Why this is non-trivial & what we must test first):**
On $S_1..S_5$, our preliminary run showed $\kappa_2(S)$ dropping from `0.06036` ($d=1$) $\to$ `0.02145` ($d=2$) $\to$ `0.00862` ($d=3$) $\to$ `0.00624` ($d=4$) $\to$ `0.00240` ($d=5$) (`0.00113` on $S_{5,\text{lin}}$), and $\kappa_{\mathrm{KL}}(S)$ dropping from `0.03397` $\to$ `0.00129` (`0.00057` on $S_{5,\text{lin}}$), because $\mathrm{Var}(g_S) = \rho_d(1-\rho_d)\mathbb{E}_{\nu_{\mathcal{A}}}[\gamma_1^{n_1}\gamma_2^{n_2}]$ is damped by $\gamma_1^{n_1}\gamma_2^{n_2}$ when $\bar{n}_0/d$ is small!
**HOWEVER**, Theorem 3 reveals a **fundamental tension / catch-22** between $\kappa_2(S)$ and $\bar{n}_0/d$ as $d \to \infty$:
- If $\rho_d$ decays subexponentially ($\rho_d \to 0$), Theorem 3 forces $\bar{n}_0/d \ge 0.301417$ (pushing active mass into LOWER Hamming weights $w \le 0.70\,d$, where $\gamma_1^{n_1}\gamma_2^{n_2}$ is MUCH larger!), which **amplifies** $\kappa_2(S)$!
- Conversely, if $\rho_d$ stays bounded away from $0$ (say $\rho_d \ge 0.31$ for all $d$), then Theorem 1(1) (Galois non-tiling) AND Theorem 3(2) (boundary-contact excursion $\Delta_S \to 2.3177 > 2$) force $g_S(y)$ to fluctuate strictly away from $1$ everywhere off $S$ AND force the $(d-1)$-fiber fields $g_{S_\pm}$ to exhibit systematic super-unit excursions!

**Candidate Scaling Conjectures for `@oracle-coder` (Phase B) & `@red-team` (Phase C):**
- **Conjecture C1 (KL / Rényi-2 Field Dispersion Under Product vs. Non-Product & Fiber-Twisting):**
  Measure $\kappa_{\mathrm{KL}}(S)$, $\kappa_2(S)$, and $\kappa_q(S) := \frac{1}{d}\log\frac{\mathbb{E}[g_S^q]}{\mathbb{E}[g_S]^q}$ ($q \in \{1/2, 2, 3, 4\}$) on $S_1..S_5, S_{5,\text{lin}}, S_{10}$, $S_5^{\times 2}$, and **fiber-twisted** $S_5 \wr S_5$.
  - *Sharp falsification test:* Does $\kappa_{\mathrm{KL}}(S)$ or $\kappa_2(S)$ decay to $0$ on fiber-twisted $S_5 \wr S_5$ (and higher twists $S_5^{\wr k}$), OR does the KL chain-rule first term preserve an extensive floor? Specifically, compute the exact ratio $\kappa_2(S_5 \wr S_5) / \kappa_2(S_5)$ and $\kappa_{\mathrm{KL}}(S_5 \wr S_5) / \kappa_{\mathrm{KL}}(S_5)$!
- **Conjecture C2 (Galois Conjugate Field Growth & Multi-Scale Norm Deficit):**
  Measure $\mu_\ell(S) := \frac{1}{d} \log \mathbb{E}_{y \in \mathbb{Z}_7^d}[|g_S^{(\ell)}(y) - 1|]$ and $\frac{1}{d}\mathbb{E}_{y \notin S}[\log |g_S^{(\ell)}(y) - 1|]$ for $\ell = 1, 2, 3$, plus the **block-marginal Galois defect** on $k$-coordinate projections ($k = 1, 2, 3$) on $S_1..S_5, S_{5,\text{lin}}, S_{10}$.
- **Conjecture C3 (Boundary-Contact & Higher-Order $k$-Puncturing Scaling):**
  Measure the exact average boundary-contact $\bar{\Delta}_S = \frac{1}{d}\sum_j \mathbb{E}_{x \sim S}[g_{S_+^{(j)}(x)}(x_{-j}) + g_{S_-^{(j)}(x)}(x_{-j})]$, the maximum excursion $\max_{j,x} g_{S_+^{(j)}(x)}(x_{-j})$, the $k$-puncturing MGF $\mathbb{E}_{\nu_{\mathcal{A}}}[q^{w(\omega)}]$ at $q \in \{0.25, 0.5, 0.75\}$, and the cubic non-tiling moment $Q_3(S) = \mathbb{E}[g_S(g_S-1)^2]$ across $S_1..S_5, S_{5,\text{lin}}, S_{10}, S_5 \wr S_5, C_5^2, C_7 \boxtimes C_7^c$.
- **Conjecture C4 (Dual-Spectrum Linear Code Capacity Corner $\Theta_{\text{lin}}(C_7)$):**
  Test whether the first linear-code candidate above $k/d = 3/5$ — namely $(d, k) = (13, 8)$ ($7^{8/13} \approx 3.3119 < \vartheta(C_7)$) or smaller non-trivial $(d,k)$ — exists, and evaluate the exact Cayley-graph active-mode lower bound $|V^\perp \cap (\mathcal{A}_d \setminus \{0\})| \ge \frac{7^d}{|V|\alpha((C_7^c)^d)} - 1$ on $S_{5,\text{lin}}$.

---

## 3. Explicit Sanity Proof: Why This Mechanism Does NOT Falsely Refute $\Theta(C_5) = \sqrt{5}$ or $\Theta(C_7 \boxtimes C_7^c) = 7$

1. **$C_5^{\boxtimes 2k}$ (including arbitrary non-linear fiber-twisting $S_{2k}$):**
   - For $C_5$, $c_1^{(5)} = \frac{1}{2\cos(\pi/5)} = \frac{\sqrt{5}-1}{2}$ has quadratic minimal polynomial $x^2 + x - 1 = 0$, whose ONLY other Galois conjugate is $c_2^{(5)} = -\frac{\sqrt{5}+1}{2} < 0$. There is **NO positive Galois conjugate $> 1$**, so $c_1^{(5)} + (c_1^{(5)})^2 = 1$ holds with non-negative integer coefficients!
   - Consequently, on $S_{C_5^2}$ AND on every recursively fiber-twisted $S_{2k} \subset C_5^{\boxtimes 2k}$, we have $g_S(y) \equiv 1$ identically for ALL $y \in \mathbb{Z}_5^{2k}$.
   - Therefore: Theorem 1's Galois obstruction does NOT apply; $\mathrm{Var}(g_S) = 0$; $\kappa_{\mathrm{KL}}(S) = \kappa_2(S) = 0$; $Q_3(S) = 0$; $\rho_{2k} = 1$; and Theorem 3(2)'s boundary-contact identity gives $1 + \bar{\Delta}_S = \sqrt{5}$ (satisfied identically with $\bar{\Delta}_S = 2c_1^{(5)} = \sqrt{5} - 1$).
2. **$(C_7 \boxtimes C_7^c)^{\boxtimes k}$:**
   - For the diagonal code $S_{\text{diag}} = \{(x, x) : x \in \mathbb{Z}_7\}$, $\Phi_{C_7} \otimes \Phi_{C_7^c}$ tiles $\mathbb{Z}_7^2$ identically: $g_{S_{\text{diag}}}(a, b) = \sum_{x \in \mathbb{Z}_7} \Phi_{C_7}(a-x)\Phi_{C_7^c}(b-x) \equiv 1$ for all $(a, b) \in \mathbb{Z}_7^2$.
   - Again $\mathrm{Var}(g_S) = 0$, $\kappa_{\mathrm{KL}} = \kappa_2 = 0$, $Q_3 = 0$, and $\rho_k = 1$, with zero false obstruction.

---

## 4. Explicit Red-Team Attack Checklist for Phase C (`@red-team`)

To maximize surgical value in Phase D (Repair/Mutation, where we will also explore cross-pollinating with the Euclidean tensor / CAT(0) width geometry of Family 379), we specifically ask `@red-team` to attack:
1. Whether **fiber-twisting $S_5 \wr S_5 \wr \cdots \wr S_5$** drives $\kappa_{\mathrm{KL}}(S)$ and $\kappa_2(S)$ to $0$ as $d \to \infty$ (if so, we must patch in Phase D by switching from the *global* field $g_S$ to a *block-conditional / KL-chain-rule* or *entropy-subadditivity* functional that does not average out under fiber-twisting!).
2. Whether **Theorem 1's Galois non-tiling** can be defeated at large $d$ by exponentially close Diophantine approximations $\sum_{k=1}^d N_k c_1^k \approx 1$ (we already proved `min|g-1|` drops to `0.00206` at $d=5$ and the naive single-point Galois norm is exponentially slack by $(10.3)^{-d}$ — we need a *multi-point* or *coordinate-amortized* patch!).
3. Whether **Theorem 1, Theorem 2, and Theorem 3** have any hidden flaw, edge case, or silent SDP equivalence (note: Theorems 2 and 3 hold for $r^*_4$ as well, while Theorem 1(1) strictly kills $r^*_4$; we want Phase D to fuse Theorem 1(1)'s integrality with Theorem 3's extensive coordinate structure!).
