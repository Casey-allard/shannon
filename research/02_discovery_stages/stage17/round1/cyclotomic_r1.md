# Stage 17 Round 1 Dossier — Mind 2 (`@cyclotomic-tiler`): Harmonic-Tiling, Sum-Free & Algebraic-Number Obstructions for $\Theta(C_7)$

**Author:** `@cyclotomic-tiler` (Mind 2: Harmonic-Tiling, Sum-Free & Algebraic-Number Theorist)  
**Target:** $\Theta(C_7) \in [3.258840066218353, \, 3.317667207395]$ (`Sub-Theorem C1'` / `Stage16UB.lean:643` and structural lift toward `Sub-Theorem C2'`)  
**Verification Probes (`PYTHONDONTWRITEBYTECODE=1`, `<5s` CPU each):**
- [`cyclotomic_r1_probe.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/cyclotomic_r1_probe.py)
- [`cyclotomic_r1_ghosts.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/cyclotomic_r1_ghosts.py)
- [`cyclotomic_r1_gclp_lp.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/cyclotomic_r1_gclp_lp.py)
- [`cyclotomic_r1_lsce.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/cyclotomic_r1_lsce.py)
- [`cyclotomic_r1_lsce3.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/cyclotomic_r1_lsce3.py)

---

## 0. Algebraic-Number Foundation: Exact Cyclotomic Anatomy of $C_5$ vs $C_7$ vs $C_7^c$

Let $I \subseteq \mathbb{Z}_n^d$ ($n$ odd) be an independent set of $C_n^{\boxtimes d}$ of size $M = |I|$ with indicator $S = \mathbf{1}_I : \mathbb{Z}_n^d \to \{0,1\}$, Fourier transform $\widehat{S}(\xi) = \sum_{x \in I} \zeta_n^{-\langle \xi, x\rangle} \in \mathbb{Z}[\zeta_n]$, normalized amplitude $a(\xi) = \widehat{S}(\xi)/M$, and power spectrum $P(\xi) = |a(\xi)|^2$.

Two vertices $x, y \in \mathbb{Z}_n^d$ are non-adjacent in $C_n^{\boxtimes d}$ iff their unit cubes $x + Q$ and $y + Q$ ($Q = \{0,1\}^d$) are disjoint in $\mathbb{Z}_n^d$. Hence $I$ is **literally identical** to an exact disjoint cube packing with void $V = \mathbb{Z}_n^d \setminus (I + Q)$ (`H_box_def = 0`):
$$U := B_d * S = \mathbf{1}_{I + Q} \in \{0, 1\}^{\mathbb{Z}_n^d}, \qquad \widehat{B_d}(\xi) \widehat{S}(\xi) + \widehat{\mathbf{1}_V}(\xi) = 0 \quad (\forall \xi \neq 0),$$
where $\widehat{B_d}(\xi) = \prod_{j=1}^d (1 + \zeta_n^{-\xi_j})$ has moduli $\beta_k = |1 + \zeta_n^{-k}| = 2\cos(\pi k/n)$.

Unlike even $n$ (where $1 + \zeta_n^{-n/2} = 0$ enables exact Fuglede / Coven–Meyerowitz tiling $V = \varnothing$), for odd prime $p$ EVERY $1 + \zeta_p^{-k}$ ($k \not\equiv 0$) is a **cyclotomic unit** of norm $1$ ($\prod_{k=1}^{(p-1)/2} \beta_k^2 = 1$). Between $p=5$ and $p=7$, **four exact algebraic bifurcations** lock simultaneously:

1. **Splitting of $(2)$ & Cyclotomic Packing Sign Obstruction:**
   - In $\mathbb{Z}[\zeta_5]$, $\Phi_5(X)$ is irreducible mod $2$, so $(2)$ is **inert** ($2^2 \equiv -1 \pmod 5$), and the Galois-balanced box product carries a **minus sign**:
     $$(1 + \zeta_5)(1 + \zeta_5^2) = -\zeta_5^4.$$
     Thus $\widehat{\mathbf{1}_{V_5}}(\xi) = -\widehat{B_2}(\xi) \widehat{S}(\xi) = +\zeta_5^{4t} \widehat{S}(\xi)$ makes $V_5$ an exact nonnegative translate of $I_5 = \{(x, 2x)\}$.
   - In $\mathbb{Z}[\zeta_7]$, $\Phi_7(X) \equiv (X^3+X+1)(X^3+X^2+1) \pmod 2$, so $(2) = \mathfrak{q}_+ \mathfrak{q}_-$ **splits** (via $\theta = \zeta_7+\zeta_7^2+\zeta_7^4$, $\theta^2+\theta+2=0$, $2 = |\theta|^2$), $2^3 \equiv +1 \pmod 7$ (`(-1/7) = -1`), and EVERY sign-flipped Galois-balanced 3-box product carries a **plus sign**:
     $$\prod_{j=0}^2 (1 + \zeta_7^{s_j \cdot 2^j}) = +\zeta_7^{m(s)} \qquad (\forall s \in \{\pm 1\}^3),$$
     because $1 + \zeta_7^{-a} = \zeta_7^{-a}(1 + \zeta_7^a)$ never introduces a minus sign. Equivalently, $1 + 2 - 3 \equiv 0 \pmod 7$ forces every 3D Galois-balanced dual hyperplane to contain an edge in $\{-1, 1\}^3$.
2. **Degree-3 Totally Real Cubic Ring $\mathbb{Z}[u_1]$ vs Degree-2 Pisot Ring $\mathbb{Z}[\phi^{-1}]$:**
   Let $t_k = 2\cos((2k-1)\pi/7)$ ($t_1 \approx 1.801938$, $t_2 \approx 0.445042$, $t_3 \approx -1.246980$, roots of $t^3 - t^2 - 2t + 1 = 0$) and $u_k = t_k^{-1}$ (roots of $m_u(X) = X^3 - 2X^2 - X + 1 = 0$):
   $$u_1 = \frac{1}{2\cos(\pi/7)} \approx +0.554958, \qquad \mathbf{u_2 = \frac{1}{2\cos(3\pi/7)} \approx +2.246980 > 1}, \qquad u_3 = \frac{1}{2\cos(5\pi/7)} \approx -0.801938.$$
   - For $C_5$, $t_1 = \phi$ is **Pisot** ($|\sigma(\phi)| = \phi^{-1} < 1$) and $u_1 = \phi^{-1}$ has **negative** conjugate $u_2 = -\phi < 0$, allowing the finite positive identity $u_1 + u_1^2 = 1$.
   - For $C_7$, $t_1$ is **non-Pisot** ($|t_3| = 1.2470 > 1$), its greedy Parry $\beta$-expansion of $1$ never terminates ($1 = u_1 + \sum_{k=1}^\infty u_1^{2k}$), and $u_2 > 1$ is **strictly positive**.
   - For $C_7^c$, the exact Lovász dual weights $w_1 = t_1 - 1 \approx 0.801938$ and $w_2 = (t_1+1)^{-1} \approx 0.356896$ satisfy the **exact positive identity** $w_1^2 + w_2 = 1$ (with negative Galois conjugates), explaining why our obstructions bite $C_7$ while sparing both $C_5$ and $C_7^c$ (`W32.3`).
3. **Lovász Exact Slack Identity:**
   With $w(0)=1$, $w(\pm 1) = t_1 - 1 \approx 0.801938$, $w(\pm 2) = (t_1+1)^{-1} \approx 0.356896$, $w(\pm 3) = 0$, and $w(\xi) = \prod_{j=1}^d w(\xi_j)$:
   $$\Delta_{\mathrm{Lov}}(I) := \frac{\vartheta(C_7)^d}{M} - 1 = \sum_{\xi \in S_0} w(\xi) P(\xi), \qquad S_0 := \{0, \pm 1, \pm 2\}^d \setminus \{0\}.$$
   Note $w(\pm 2)\cdot \frac{7}{\vartheta(C_7)} = 0.753020 < 1$ (unlike $C_5$, where $w_5(\pm 1)\cdot \sqrt{5} = 1.381966 > 1$), which is why $C_7$ has a leaky $\pm 2$ band in addition to the zero-weight set $Z_3 = \{\xi : n_3(\xi) \ge 1\}$.
4. **Anti-Wall-2 Principle (Why Pure Field Ranks Collapse to $\ge 3.5^d$):**
   Every pure field-linear or multilinear rank bound over any field $\mathbb{F}$ (`minrk`, slice/partition/geometric/border rank, Wall 2/15/19/23/25) is blind to real trigonometric angles and collapses to $\ge \bar\chi_f(C_5)^d = 2.5^d > \sqrt{5}^d$ and $\ge \bar\chi_f(C_7)^d = 3.5^d > \vartheta(C_7)^d$. Therefore, EVERY viable algebraic/cyclotomic mechanism must **hybridize** the Archimedean Lovász/box-packing metric (which already sits at $\vartheta(C_7)^d = 3.3177^d < 3.5^d$) with **nonlinear, higher-order, or integral $\mathbb{Z}[\zeta_7]$-ring obstructions**.

Below we invent **three genuinely new, mathematically distinct mechanisms** built directly on these four exact laws.

---

## 1. Mechanism 1 (`BNTA`): Box-Notched Triad Algebra — Continuous & Cyclotomic Packing-Defect Fuglede Vanishing

### 1.1 Mathematical Construction
For any fugacity vector $z = (z_1, \dots, z_d) \in \mathbb{C}^d$, define the **Box-Twisted Wavefunction**:
$$F_z(x) := (\lambda_z * S)(x) = \sum_{a \in \{0,1\}^d} \left(\prod_{j=1}^d z_j^{a_j}\right) S(x - a), \qquad \widehat{F_z}(\xi) = \left(\prod_{j=1}^d (1 + z_j \zeta_n^{-\xi_j})\right) \widehat{S}(\xi).$$
Because $I$ is an independent set of $C_n^{\boxtimes d}$, the $2^d$ translates $I + a$ ($a \in \{0,1\}^d$) are **pairwise disjoint** (`H_box_def = 0`). Hence at every $x \in \mathbb{Z}_n^d$, $F_z(x)$ is either $0$ (if $x \in V$) or a single monomial $z^a$, yielding the **Exact Multiplicative Homomorphism Law**:
$$F_{z^{(1)}}(x) F_{z^{(2)}}(x) \cdots F_{z^{(k)}}(x) = F_{z^{(1)} \odot \cdots \odot z^{(k)}}(x) \qquad \forall x \in \mathbb{Z}_n^d, \ \forall k \ge 1, \ \forall z^{(r)} \in \mathbb{C}^d.$$

Whereas $k = 2$ ($\sum_x |F_z|^2 = M \prod_j (1 + |z_j|^2)$) lies inside the quadratic Delsarte/Lovász cone (Wall 1), **$k = 3$ produces an infinite continuous + cyclotomic family of genuinely cubic spectral identities**! Separating the DC $(0,0,0)$ and 1-zero $(0, \eta, -\eta)$ terms — which collapse in **exact closed form** using the $k=2$ Parseval identity — yields the **Universal Box-Deformed Centered Cubic Law**:
$$\frac{1}{n^{2d}} \sum_{\substack{\xi+\eta+\zeta=0 \\ \xi,\eta,\zeta \neq 0}} \widehat{\lambda_{z^{(1)}}}(\xi)\widehat{\lambda_{z^{(2)}}}(\eta)\widehat{\lambda_{z^{(3)}}}(\zeta) \widehat{S}(\xi)\widehat{S}(\eta)\widehat{S}(\zeta) = M \prod_{j=1}^d (1 + z_j^{(1)}z_j^{(2)}z_j^{(3)}) - \frac{M^2}{n^d} \sum_{\text{cyc}} \prod_{j=1}^d (1 + z_j^{(1)})(1 + z_j^{(2)}z_j^{(3)}) + \frac{2M^3}{n^{2d}} \prod_{j=1}^d \prod_{r=1}^3 (1 + z_j^{(r)}).$$

This single master equation generates two sharp, complementary specializations:

1. **Real-Deformed Box-Cubic Family ($z^{(1)} = z^{(2)} = z^{(3)} = (r, \dots, r)$, $r \in \mathbb{R}$):**
   - **$r = 0$** recovers Stage 16's Sum-Free $\{\pm 3\}^d$ Cubic-Skewness Law ($S^3 = S$).
   - **$r = 1$** gives the **Box Cubic-Skewness Law** ($U^3 = U$, $\mu_U = 2^d M / n^d$), where EVERY triad $(k_1, k_2, k_3)$ has purely real weight $W_1(k_1,k_2,k_3) = 2 + 2\sum_{r=1}^3 \cos(2\pi k_r/n)$:
     - $W_1(1, 2, -3) = +1$, $W_1(2, 2, 3) = -0.6920$, $W_1(3, 3, 1) = -0.3569$, $W_1(0, 3, -3) = +0.3961$ — **EVERY triad touching $\pm 3$ has $|W_1| \le 1 < 2$** (half the LHS base $1 + 1^3 = 2$!), while $(1, 1, -2)$ ($W_1 = +4.0489$) pays the full Lovász penalty $w_1^2 w_2$!
   - **Continuous $r \in (-1, 1]$** tilts the spectral weights $|1 + r\zeta_7^{-k}|$ across ALL bands: $r > 0$ crushes $\{\pm 3\}$, while $r < 0$ amplifies $\{\pm 3\}$ and crushes $\{0, \pm 1\}$ (killing $\{0, \pm 2\}$ and $f_{\mathrm{lov}}^{\otimes d}$).
2. **Cyclotomic Notch Vanishing — Packing-Defect Analogue of Coven–Meyerowitz ($z^{(r)}_j = -\zeta_n^{m_{r,j}}$ with $\mathbf{m}_1 + \mathbf{m}_2 + \mathbf{m}_3 \equiv \mathbf{0} \pmod n$):**
   Here $\widehat{D_{\mathbf{m}}}(\xi) = \prod_{j=1}^d (1 - \zeta_n^{m_j - \xi_j})$ **vanishes identically** on the frequency hyperplane union $\{\xi : \exists j, \xi_j = m_j\}$, AND the pointwise triple product sum **vanishes identically** ($\prod_j (1 - \zeta_n^{m_{1,j}+m_{2,j}+m_{3,j}}) = 0$)! The DC + 1-zero terms collapse via $(1-\zeta_n^m)(1+\zeta_n^{-m}) = -2i\sin(2\pi m/n)$ to the **Exact Notched-Triad Sum Rule**:
   $$\frac{1}{n^{2d}} \sum_{\substack{\xi+\eta+\zeta=0 \\ \xi,\eta,\zeta \neq 0}} \widehat{D_{\mathbf{m}_1}}(\xi)\widehat{D_{\mathbf{m}_2}}(\eta)\widehat{D_{\mathbf{m}_3}}(\zeta) \widehat{S}(\xi)\widehat{S}(\eta)\widehat{S}(\zeta) = -\frac{M^2}{n^d} \sum_{r=1}^3 \prod_{j=1}^d \left(-2i\sin\frac{2\pi m_{r,j}}{n}\right) + \frac{2 M^3}{n^{2d}} \prod_{j=1}^d \prod_{r=1}^3 \big(1 - \zeta_n^{m_{r,j}}\big).$$
   Choosing $(m_1, m_2, m_3) \in \{(2,2,3), (3,3,1), (1,2,4), (1,1,5)\}$ notches out **any chosen triple of frequency bands** simultaneously!

### 1.2 Direct-Hit Relevance Gate (`BNTA`)
1. **Direct Advance on $\Theta(C_7)$:** If the continuous + cyclotomic family of `BNTA` cubic inequalities (coupled with $\Delta_{\mathrm{Lov}}$ and Box Parseval) yields an exponential contradiction for all feasible spectra at $M \ge (\vartheta - \epsilon)^d$, it directly proves `Sub-Theorem C1'` (`Stage16UB.lean:643`) and establishes $\Theta(C_7) < \vartheta(C_7)$.
2. **Explicit Escape from Walls 1–29:** Strictly **cubic** ($k=3$) in $\widehat{S}$ (escaping Wall 1 conic/PSD and Fourier-pair bounds); uses exact signed complex roots $-\zeta_7^m$ (escaping Wall 3 zerosumfree); anchored to real $\vartheta(C_7)$ and $H_{\mathrm{box\_def}} = 0$ (escaping Wall 2/15/19/23 linear ranks $\ge 3.5^d$); non-$O(d)$-moment and genuinely extends Stage 16's single $r=0$ $\{\pm 3\}^d$ law across ALL bands via $z \in \mathbb{C}^d$ (escaping Wall 27/28/29).
3. **Exact $C_5^2, C_5^4$ Calibration & `W32.3` Compatibility:**
   - Verified in `cyclotomic_r1_probe.py` & `cyclotomic_r1_ghosts.py` (`err <= 1.44e-14`): on **$C_5^2$ ($I_5$)**, `UB/|LHS| = 1.00000` (**EXACT ZERO EXCESS**) at **$r = 0$** (`0.48 = 0.48`), **$r = 1$** (`0.48 = 0.48`), AND **Cyclotomic Notch `(1,1,3)`** (`5.85410 = 5.85410`)! On $C_5^4$ ($I_5^{\otimes 2}$), `r = 0` hits `1.00000` (`0.88320 = 0.88320`).
   - Direct `UB-1` packing obstruction on $C_7^{\boxtimes d}$ (not a $\boxtimes$-submultiplicative relaxation of $C_7^c$); its packing cube $Q = \{0,1\}^d$ is specific to $C_n$, so it does not conflict with `W32.3`.
4. **Crisp Falsifiable Toy Signatures & Honest Seam (`cyclotomic_r1_ghosts.py`):**
   - **Real witnesses PASS:** $C_7^1$ (`r=1`: `1.0000` exact!), $C_7^2$ (`r=1`: `2.6040`; notch `(1,1,5)`: `2.1397`), $C_7^3$ (`r=1`: `5.8927`).
   - **Multi-Band Ghosts KILLED exponentially ($d \to \infty$ 1D rate $< 1$, even when matching BOTH Parseval AND Box Parseval!):**
     - `f_lov^d`: `r=0` gives `0.9726^d`, **`r=-0.95` pushes to `0.9479^d`**;
     - `BP-match: {±1, ±3}`: `r=0` gives `0.4592^d`, **`r=+1` (`Box U^3`) crushes 5.6× harder to `0.0819^d`** (`N223=0.9305^d, N331=0.8030^d, N124=0.7114^d`);
     - `BP-match: {±1, ±2}`: **`r=-0.34` gives `0.2672^d`** (all 3 notches `< 1`);
     - `BP-match: {0, ±2}`: **`r=-0.95` gives `0.5876^d`** (vs `0.7742^d` at `r=0`; `N223=0.9636^d`);
     - `Pure {±3}^d`: `0.0000` across all `r` and notches.
   - **Crisp Kill-Switch / Open Seam for Round 2–3:** Applying the **unsigned** triangle inequality to `BNTA` still leaves rate `1.6158..1.8214 > 1` on dense 4-band mixtures (`BP-mix` and `sigma_flat`). Closing `BP-mix` / `sigma_flat` requires either **signed phase retention** (exploiting the $-1$ sign of $W_1(2,2,3), W_1(3,3,1)$) or coupling directly with Mechanisms 2 & 3 below!

---

## 2. Mechanism 2 (`GCLP`): Galois-Conjugate Lovász Potential & Positive-Conjugate $\mathbb{Z}[u_1]$-Quantization

### 2.1 Mathematical Construction
For any independent set $I \subseteq \mathbb{Z}_n^d$ and every vertex $x \in \mathbb{Z}_n^d$, let $N_I(x) = \{y \in I : \|x - y\|_\infty \le 1\}$, let $h(x, y) = \|x - y\|_0 \in \{0, \dots, d\}$ be the Hamming distance, and let $c_h(x) = |\{y \in N_I(x) : h(x, y) = h\}| \in \mathbb{Z}_{\ge 0}$. Define the **Local Lovász Potential** and its **Galois Conjugates**:
$$\Psi_I^{(r)}(x) := \sum_{y \in N_I(x)} u_r^{h(x, y)} = \sum_{h=0}^d c_h(x) u_r^h \in \mathbb{Z}[u_r], \qquad r \in \{1, \dots, (n-1)/2\},$$
where for $n = 7$: $u_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$, $u_2 = \frac{1}{2\cos(3\pi/7)} \approx +2.246980$, $u_3 = \frac{1}{2\cos(5\pi/7)} \approx -0.801938$.

**Exact Theorem 2.1 (Physical-Space Lovász Variance-Defect Identity):**
For every $n$ odd, $d \ge 1$, and every independent set $I \subseteq \mathbb{Z}_n^d$ of size $M$:
1. $\Psi_I^{(r)}(x) = 1$ for all $x \in I$ and all $r$.
2. $\mathbb{E}_{x \in \mathbb{Z}_n^d}[\Psi_I^{(1)}(x)] = \frac{M}{\vartheta(C_n)^d}$.
3. $\mathbb{E}_{x \in \mathbb{Z}_n^d}\big[(\Psi_I^{(1)}(x) - 1)^2\big] = 1 - \frac{M}{\vartheta(C_n)^d} - \left(\frac{M}{\vartheta^d}\right)^2 \sum_{\xi \in S_0} w(\xi)\big(1 - w(\xi)\big) P(\xi) \;\le\; 1 - \frac{M}{\vartheta(C_n)^d}$.
4. At every $x \in \mathbb{Z}_n^d$, the neighbor offsets $N_I(x) - x \subseteq \{-1,0,1\}^d$ form a **sign-separated code**, forcing the exact Kraft packing bound $K_I(x) = \sum_{h=0}^d c_h(x) 2^{-h} \le 1$.

**Exact Theorem 2.2 (Positive-Conjugate No-Exact-Tiling & Algebraic Norm Lock):**
Consider the **physical-space algebraic norm defect** at every $x \in \mathbb{Z}_7^d$:
$$\mathcal{N}_I(x) := \prod_{r=1}^3 \big(\Psi_I^{(r)}(x) - 1\big) \in \mathbb{Z}.$$
- **On $C_7^{\boxtimes d}$:** Because $u_2 = +2.246980 > 1$ is **strictly positive**, NO nonnegative integer tuple $(c_1, \dots, c_d) \neq \mathbf{0}$ can satisfy $\sum_{h=1}^d c_h u_1^h = 1$ (applying $\sigma_2 : u_1 \mapsto u_2$ would yield $\sum c_h u_2^h \ge u_2 = 2.2470 > 1$, contradiction!). Hence for **EVERY $d \ge 1$, EVERY independent set $I$, and EVERY $x \notin I$**:
  $$\Psi_I^{(1)}(x) \neq 1 \qquad \text{and} \qquad \big|\mathcal{N}_I(x)\big| \in \mathbb{Z}_{\ge 1} \quad (\text{so } \mathcal{N}_I(x)^2 \ge 1).$$
  - **Inert-$(2)$ Refinement:** Since $m_u(X) \equiv X^3 + X + 1 \pmod 2$ is irreducible over $\mathbb{F}_2$, $(2)$ is **inert** in $\mathbb{Z}[u_1]$ with norm $8$; hence whenever $\sum c_h(x) \alpha^h = 1 \in \mathbb{F}_8$, we get $|\mathcal{N}_I(x)| \ge 8$.
  - **Ramified-$(7)$ $\mathbb{F}_7$-Laplacian Bridge:** Since $m_u(X) \equiv (X - 3)^3 \pmod 7$, reducing modulo $\mathfrak{p}_7 = (u_1 - 3)$ turns the Lovász potential into the pure iterated $\mathbb{F}_7$-Laplacian:
    $$\Psi_I^{(1)}(x) \equiv 3^d \left(\prod_{j=1}^d T_j^{-1}(T_j - 1)^2\right) S(x) \pmod{\mathfrak{p}_7},$$
    forcing $|\mathcal{N}_I(x)| \ge 7$ whenever $\Psi_I^{(1)}(x) \equiv 1 \pmod{\mathfrak{p}_7}$.
  - **Immediate Unconditional Kill of ALL $\Delta_{\mathrm{Lov}} = 0$ Ghosts (Including `sigma_flat` and `BP-mix` on $Z_3$!):** Any $\{0,1\}$ independent set with $\Delta_{\mathrm{Lov}} = 0$ ($M = \vartheta^d$, zero mass on $S_0$) forces $\mathbb{E}[(\Psi_I^{(1)} - 1)^2] = 0$, hence $\Psi_I^{(1)}(x) \equiv 1$ for all $x \in \mathbb{Z}_7^d$, contradicting Theorem 2.2 — **killing `sigma_flat(Z_3)` and `BP-mix(Z_3)` for ALL $d \ge 1$ with ZERO phase assumptions!**
- **On $C_5^{2k}$ ($I_5^{\otimes k}$):** $u_1 + u_1^2 = 1$ ($u_2 = -\phi < 0$) yields $\Psi_I^{(1)}(x) \equiv 1$ and $\mathcal{N}_I(x) \equiv 0$ at **ALL $5^{2k}$ vertices** (**exact zero excess**!).
- **On $C_7^c$:** The dual weights $(w_1, w_2) = (t_1 - 1, (t_1+1)^{-1})$ satisfy the exact positive identity $w_1^2 + w_2 = 1$ (negative conjugates), so the positive-conjugate obstruction **does not fire** on $C_7^c$.

**Corollary 2.3 (The `GCLP` Profile-Transport LP & 7-Cycle Spatial Lifting Seam):**
Every independent set induces an empirical distribution $\pi(\mathbf{c})$ over Kraft-feasible profiles $\mathbf{c} \in \mathcal{C}_d$ satisfying exact shell marginals $\sum \pi(\mathbf{c}) c_h = \frac{M}{7^d}\binom{d}{h} 2^h$ ($h=0..d$) and $\sum \pi(\mathbf{c})(\Psi^{(1)}(\mathbf{c}) - 1)^2 \le 1 - M/\vartheta^d$. Moreover, along any coordinate 7-cycle $t \in \mathbb{Z}_7$, the potentials couple spatially via the singular circulant operator $L_1 = I + u_1 A_{C_7}$ ($\ker L_1 = \operatorname{span}\{\cos\frac{6\pi t}{7}, \sin\frac{6\pi t}{7}\}$):
$$\Psi_I^{(1)}(x', t) = \Phi_{x'}(t) + u_1 \Phi_{x'}(t-1) + u_1 \Phi_{x'}(t+1), \qquad K_{x'}(t) + K_{x'}(t+1) \le 1, \quad \sum_{t=0}^6 K_{x'}(t) \le 3.$$

### 2.2 Direct-Hit Relevance Gate (`GCLP`)
1. **Direct Advance on $\Theta(C_7)$:** Upgrading the single-vertex `GCLP` Profile-Transport LP to coupled multi-vertex / 7-cycle $\mathbb{Z}[u_1]$-potentials directly converts the non-Pisot positive-conjugate irrationality of $u_1 = \frac{1}{2\cos(\pi/7)}$ into an explicit upper bound on $\alpha(C_7^{\boxtimes d})$ below $\vartheta(C_7)^d$.
2. **Explicit Escape from Walls 1–29:** Operates in **physical space** via Galois-conjugate norm integrality $\mathcal{N}_I(x) \in \mathbb{Z} \setminus \{0\}$ (not a conic/SDP bound — Wall 1; not a field-linear rank — Wall 2/15; not an $O(d)$-moment Fourier Galois identity — Wall 27 `Thm 3.1`; not single-vertex Kraft alone — Wall 11/15, because it enforces the **exact algebraic-integer gap** $(\Psi^{(1)}(\mathbf{c}) - 1)^2$ weighted against $1 - M/\vartheta^d$).
3. **Exact $C_5^2, C_5^4$ Calibration & `W32.3` Compatibility:**
   - Verified in `cyclotomic_r1_probe.py`: on **$C_5^2$** and **$C_5^4$**, `E[(psi1-1)^2] = 0.00000`, `E[N^2]_offI = 0.000` (`max_int_err <= 1.1e-30`) — **EXACT ZERO EXCESS**!
   - Compatible with `W32.3` because $C_7^c$ satisfies $w_1^2 + w_2 = 1$ (zero positive-conjugate obstruction).
4. **Crisp Falsifiable Toy Signatures & Honest Seam (`cyclotomic_r1_probe.py`, `cyclotomic_r1_gclp_lp.py`):**
   - **Exact algebraic norm verified on real $C_7$ witnesses:**
     - $C_7^1 (M=3)$: `min|N_I|_offI = 1`, `E[N^2]_offI = 1.000`, `E[(psi1-1)^2] = 0.06004 <= 0.09575`;
     - $C_7^2 (M=10)$: `min|N_I|_offI = 1`, **`E[N^2]_offI = 1.000`** (every single one of the 39 off-$I$ vertices has $\Psi_I^{(1)}(x) - 1$ a **cyclotomic unit** of norm $\pm 1$!), `E[(psi1-1)^2] = 0.04456 <= 0.09148`;
     - $C_7^3 (M=33)$: `min|N_I|_offI = 1`, `E[N^2]_offI = 25.794`, `E[(psi1-1)^2] = 0.03127 <= 0.09632`.
   - **Single-Vertex `GCLP` Profile-Transport LP strictly beats $\vartheta(C_7)^d$ for ALL tested $d=1..6$:**
     - $d=1$: $M \le 3.1846$ (**proves $\alpha(C_7) \le 3$!**)
     - $d=2$: $M \le 10.9033$ (**proves $\alpha(C_7^2) \le 10$ in 3 lines!**)
     - $d=3$: $M \le 36.4300 < 36.5173$
     - $d=4$: $M \le 121.1310 < 121.1522$
     - $d=5$: $M \le 401.9341 < 401.9427$
     - $d=6$: $M \le 1333.5089 < 1333.5120$
   - **Crisp Kill-Switch / Open Seam for Round 2–3:** Single-vertex `GCLP` alone decays exponentially toward $\vartheta(C_7)$ (`M^{1/d} = 3.1846, 3.3020, 3.3150, 3.3175, 3.31765, 3.317666`) because a single vertex can mimic the infinite Parry expansion $1 = u_1 + \sum_{k \ge 1} u_1^{2k}$ to error $O(u_1^d)$, and the single-vertex upper bound $1 - M/\vartheta^d$ saturates at $1$ when $M = (\vartheta - \epsilon)^d$. **Rescue Direction:** couple adjacent vertices along 7-cycles via $\Psi_I^{(1)}(x', t) = \Phi_{x'}(t) + u_1 \Phi_{x'}(t\pm 1)$ (fusing with `@holonomy-geometer`'s $C_7$-holonomy) AND exploit the **exact $k$-th power norm** $\mathcal{N}_I(x)$ across multi-vertex neighborhoods!

---

## 3. Mechanism 3 (`G-LSCE`): 3-Channel Galois Lovász-Slack Convolution Eigenvector System

### 3.1 Mathematical Construction
Start from the exact pointwise identity $\Psi_I^{(r)}(x) \cdot S(x) = S(x)$ (valid for ALL three Galois embeddings $r \in \{1, 2, 3\}$ and ALL $x \in \mathbb{Z}_7^d$, since $\Psi_I^{(r)}(x) = 1$ on $I$). Taking the Fourier transform and isolating the $\eta = 0$ term proves that the normalized Fourier vector $a(\xi) = \widehat{S}(\xi)/M$ is **simultaneously an exact eigenvector of THREE Galois-conjugate convolution operators**:
$$\sum_{\eta \neq 0} w^{(r)}(\eta) \, a(\eta) \, a(\xi - \eta) = \Delta^{(r)} \, a(\xi) \qquad \forall \xi \in \mathbb{Z}_7^d, \ \forall r \in \{1, 2, 3\},$$
where $w^{(r)}(\eta) = \prod_{j=1}^d w_1^{(r)}(\eta_j)$ and $\Delta^{(r)} = \frac{7^d}{(1 + 2u_r)^d M} - 1$:
- **Channel 1 ($r=1$, Lovász slack):** $w_1^{(1)} = (1, \, 0.8019, \, 0.3569, \, \mathbf{0})$ (kills $\pm 3$); $\Delta^{(1)} = \frac{\vartheta^d}{M} - 1$ ($\to 0$ as $M \to \vartheta^d$).
- **Channel 2 ($r=2$, $\sigma_2$-conjugate):** $w_1^{(2)} = (1, \, 0.6920, \, \mathbf{0}, \, -0.5550)$ (kills $\pm 2$); $1 + 2u_2 = 5.4940 \implies \Delta^{(2)} = (0.3840)^d \frac{\vartheta^d}{M} - 1 \to \mathbf{-1}$.
- **Channel 3 ($r=3$, $\sigma_4$-conjugate):** $w_1^{(3)} = (1, \, \mathbf{0}, \, -2.2470, \, -4.0489)$ (kills $\pm 1$); $1 + 2u_3 = -0.6039 \implies \Delta^{(3)} = (-3.4940)^d \frac{\vartheta^d}{M} - 1$ (**grows exponentially as $3.4940^d$!**).

**Archimedean Prime-Norm Asymmetry ($C_5$ vs $C_7$):**
In $\mathbb{Z}[\phi^{-1}]$, the two conjugates of $1 + 2u_1 = \sqrt{5}$ have **equal absolute value** $|1 + 2u_1| = |1 + 2u_2| = \sqrt{5}$, so on $C_5^{2k}$ ($M = 5^k$) **BOTH** Galois eigenvalues vanish simultaneously: $\Delta_5^{(1)} = \Delta_5^{(2)} = 0$! In $\mathbb{Z}[u_1]$ for $C_7$, the three conjugates of $1 + 2u_1$ (whose norm is $-7$) have **wildly unequal moduli** $(2.1099, \, 5.4940, \, 0.6039)$, so Channels 2 and 3 **cannot vanish** even at $M = \vartheta(C_7)^d$, forcing non-trivial cross-band convolution coupling across ALL three frequency bands $\{0, \pm 1, \pm 2\}^d$, $\{0, \pm 1, \pm 3\}^d$, and $\{0, \pm 2, \pm 3\}^d$!

Taking absolute values yields the **Phase-Free 3-Channel Pointwise & $\ell^2$ Kill-Switch** (requiring ZERO phase assumptions):
$$\big|\Delta^{(r)}\big| \cdot |a(\xi)| \;\le\; \sum_{\eta \neq 0} \big|w^{(r)}(\eta)\big| \, |a(\eta)| \, |a(\xi - \eta)| \qquad \forall \xi \in \mathbb{Z}_7^d, \ \forall r \in \{1, 2, 3\}.$$

### 3.2 Direct-Hit Relevance Gate (`G-LSCE`)
1. **Direct Advance on $\Theta(C_7)$:** Forces EVERY frequency $\xi \in Z_3$ to be coupled via 3-channel Galois convolution back to the Lovász-penalized band $S_0$ (Channel 1) and the complementary bands $\{0,\pm 1,\pm 3\}^d, \{0,\pm 2,\pm 3\}^d$ (Channels 2 & 3), directly attacking `Sub-Theorem C1'` across all frequency bands simultaneously.
2. **Explicit Escape from Walls 1–29:** Nonlinear **eigenvector convolution** in $\widehat{S}$ (cubic when paired against $a(\xi)$: $\Delta^{(r)} |a(\xi)|^2 \le \sum_\eta |w^{(r)}(\eta)| |a(\eta)| |a(\xi-\eta)| |a(\xi)|$), strictly outside Wall 1 (quadratic/PSD), Wall 2/15 (linear rank), Wall 27 ($O(d)$-moment Galois identities — `G-LSCE` imposes $3 \cdot 7^d$ simultaneous pointwise spectral-convolution locks!), and Wall 29 (Stage 16's single sum-free $\{\pm 3\}^d$ bound).
3. **Exact $C_5^2, C_5^4$ Calibration & `W32.3` Compatibility:**
   - Verified in `cyclotomic_r1_lsce.py`: `exact_eig_err = 2.22e-16` on $C_5^2$ and $C_5^4$, with **BOTH** $\Delta_5^{(1)} = \Delta_5^{(2)} = 0$ (**exact zero excess**!).
   - Directly targets `UB-1` on $C_7^{\boxtimes d}$ (compatible with `W32.3`; note for $C_7^c$, the 3-channel dual weights vanish on $\{\pm 1, \pm 2\}$, leaving only $\{0, \pm 3\}$).
4. **Crisp Falsifiable Toy Signatures & Honest Seam (`cyclotomic_r1_lsce.py`, `cyclotomic_r1_lsce3.py`):**
   - **Real witnesses PASS cleanly:** $C_7^2$ ($M=10$): `exact_eig_err = 2.78e-16`; `ch1 min_pt = 2.5724`, `ch2 min_pt = 1.2145`, `ch3 min_pt = 1.2728` (all $\ge 1$!).
   - **Stage 15 & Stage 16 Ghosts CRUSHED (even at $M = 0.99\,\vartheta^4$!):**
     - `p(0.7, 0.1^3) + Ghost({±3}^4)`: **`ch2 min_pt = 0.0640` (`L2_rat = 0.8955 < 1`), `ch3 min_pt = 0.0059` (170× violation!)**!
     - `p(0.7, 0.1^3) + Ghost_n3dm1`: **`ch2 min_pt = 0.1514`, `ch3 min_pt = 0.1627`**!
   - **Kills `{±2}^d`-leaking `sigma_flat(Z_3)` (and tightens with $d$!):**
     - `S0 = {±2}^d + sigma_flat(Z_3)` at $M = 0.99\,\vartheta^d$: `ch1 min_pt = 0.6141` ($d=4$) $\to$ **`0.5817` ($d=5$)**!
     - `S0 = {±2}^d + Ghost({±3}^d)`: `ch1 UB/LHS = 0.0583` ($d=4$) $\to$ **`0.0281` ($d=5$)**!
   - **Crisp Kill-Switch / Open Seam for Round 2–3:** On `S0 = p(0.7, 0.1^3) + sigma_flat(Z_3)` at $M = 0.99\,\vartheta^4$, spreading $\Delta_{\mathrm{Lov}}$ across all $5^d$ modes of $S_0$ inflates the unsigned $\ell^1$ norm $\|b^{(1)}\|_1$ via Cauchy–Schwarz ($\|b^{(1)}\|_1 \le \sqrt{\Delta_{\mathrm{Lov}}(\vartheta^d - 1)}$), letting the unsigned 3-channel bound pass (`min_pt = 8.66`). **Rescue Direction:** exploit the **exact continuous $\lambda$-pencil** $P_x(\lambda) S(x) = S(x)$ (joining `BNTA` and `G-LSCE` into a single spectral operator pencil!) AND the **signed orthogonality** between the three Galois channels $b^{(1)}*a = \Delta^{(1)}a$, $b^{(2)}*a = \Delta^{(2)}a$, $b^{(3)}*a = \Delta^{(3)}a$!

---

## 4. Summary Table & Cross-Field Fusion Hooks for Round 3

| Mechanism | Core Invariant / Escape | $C_5^2, C_5^4$ Calibration | Verified Kills (CPU `<5s`) | Exact Open Seam for R2–R3 Fusion |
|---|---|---|---|---|
| **M1: `BNTA`** | Exact $F_{z^{(1)}}F_{z^{(2)}}F_{z^{(3)}} = F_{z^{(1)}z^{(2)}z^{(3)}}$ + Cyclotomic Notch Vanishing $z^{(r)} = -\zeta_7^{\mathbf{m}_r}$ | **Exact `1.00000`** ($r=0, r=1$, notch `(1,1,3)` on $C_5^2$) | `f_lov^d` (`0.9479^d`), `{±1,±3}` (`0.0819^d`), `{±1,±2}` (`0.2672^d`), `{0,±2}` (`0.5876^d`), `{±3}^d` (`0`) | Unsigned triangle inequality gives `1.62–1.82^d` on dense 4-band `BP-mix` / `sigma_flat` |
| **M2: `GCLP`** | Physical-space Galois norm $\mathcal{N}_I(x) = \prod_{r=1}^3 (\Psi_I^{(r)}(x)-1) \in \mathbb{Z}\setminus\{0\}$ ($u_2 = 2.2470 > 1$) + inert-$(2)$ / ramified-$(7)$ Laplacian | **Exact `0.00000`** ($\Psi_I^{(1)} \equiv 1$, $\mathcal{N}_I \equiv 0$ on $C_5^{2k}$); spares $C_7^c$ ($w_1^2+w_2=1$) | **ALL $\Delta_{\mathrm{Lov}}=0$ ghosts (`sigma_flat`, `BP-mix`) $\forall d$**; proves $\alpha(C_7)\le 3$, $\alpha(C_7^2)\le 10$, beats $\vartheta^d$ for $d=1..6$ | Single-vertex LP decays to $\vartheta$ (`3.317666` at $d=6$) via Parry tail $1 = u_1 + \sum u_1^{2k}$; needs 7-cycle spatial/holonomy coupling |
| **M3: `G-LSCE`** | 3-channel exact convolution eigenvector $b^{(r)}*a = \Delta^{(r)} a$ ($r=1,2,3$) + Archimedean norm asymmetry of $(1+2u_1)$ | **Exact `0.00000`** ($\Delta_5^{(1)}=\Delta_5^{(2)}=0$ on $C_5^{2k}$) | `p(0.7,0.1^3)+Ghost` (**170× kill** on `ch3`, `0.0059`), `Ghost_n3dm1` (`0.1514`), `{±2}^d+sigma_flat` (`0.614 -> 0.582`) | Unsigned `ch1–3` allows diffuse `p(0.7,0.1^3)+sigma_flat` (`8.66` at $d=4$); needs signed cross-channel cancellation or continuous $\lambda$-pencil |

**Anticipated Round 3 Fusion Hooks:**
- **With `@holonomy-geometer` (Mind 1):** Fuse `GCLP`'s 1D-line recurrence $\Psi_I^{(1)}(x', t) = \Phi_{x'}(t) + u_1 \Phi_{x'}(t\pm 1)$ ($\ker L_1 = \{\cos,\sin\frac{6\pi t}{7}\}$) and $K_{x'}(t)+K_{x'}(t+1)\le 1$ with global odd-7-cycle holonomy / complex transfer operators to break the single-vertex Parry washout!
- **With `@quasicrystal-physicist` (Mind 3):** Fuse `GCLP`'s non-Pisot Parry base $t_1 = 2\cos(\pi/7)$ ($|t_3|=1.247>1$, infinite $\beta$-expansion vs Pisot $\phi$) and $\mathbb{Z}[\zeta_7]$ splitting $(2)=\mathfrak{q}_+\mathfrak{q}_-$ with cut-and-project window / diffraction obstructions!
- **With `@wild-card-synthesizer` (Mind 4):** Fuse `G-LSCE`'s 3-channel convolution eigenvector system + `BNTA` continuous $z$-algebra with higher-order additive/topological/algebraic obstructions to close the single remaining diffuse-`S0` + `sigma_flat(Z_3)` adversary!
