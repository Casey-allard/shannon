# Seminar 1 Opening Position Paper (`field-fluid`):
# Euler–Symplectic Holonomy Unwinding & QED Non-Conic Spectral-Purity / Screening Obstructions for $\Theta(C_7)$

**Author:** `field-fluid` (Euler Fluid Dynamics, QED, Fundamental Forces, Gauge Symmetry & Statistical Field Theory)  
**Target:** Moving the certified window $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$  
**Mode:** Pure first-principles theory (zero code)

---

## 0. Executive Summary: Two Unified Physical Laws Breaking Walls 1–5

Treating an independent set $I \subset C_7^{\boxtimes d}$ (equivalently, open-$2$ hard cubes on $\mathbb{T}_7^d = (\mathbb{R}/7\mathbb{Z})^d$, or side-$1$ cubes on $\mathbb{T}_{3.5}^d$) as a many-body field theory yields **one exact diagnosis of why all 2-point/conic/channel upper bounds fail**, **two non-conic upper-bound mechanisms** mined from the unread preprints on disk, and **one exact fluid-topological mechanism** explaining and breaking the Wall 4 $r = 7/8 = 0.8750$ glass jam on the lower-bound side:

1. **Why Walls 1–3 Collapse (The Ghost Autocorrelation & Quantum-Channel Theorem + `W32.3` Asymmetry Lock):**
   - Because $\Theta(C_7 \boxtimes C_7^c) = 7 = \vartheta(C_7)\vartheta(C_7^c)$, **every** submultiplicative upper bound $\Phi$ with $\Phi(C_7) < \vartheta(C_7)$ *must* violate $\Phi \le \vartheta$ on $C_7^c$: specifically $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.
   - The Lovász 1D propagator $P_{C_7}$ defines a nonnegative, positive-definite, edge-vanishing **Ghost Autocorrelation** $R_{\mathrm{Lov}} = f_{1D}^{\otimes d}$ ($f_{1D} = (1, 0, 0.80194, 0.35690, 0.35690, 0.80194, 0)$) whose power spectrum lives purely on $\{0, \pm 3\}^d$. **No inequality seeing only the 2-point autocorrelation $R_I = \frac{1}{|I|}(1_I * 1_{-I})$ (or even the Holevo capacity $\chi(\mathcal{E})$ of any mixed-state quantum CQ channel with non-edge orthogonality!) can ever beat $\vartheta(C_7)$.**
   - Conversely, comparing the pass-band screening kernels $K_B$ of $C_5$, $C_7^c$, and $C_7$ uncovers the **exact physical asymmetry** separating $C_7$ from both $C_5$ and $C_7^c$: on $C_5$ and $C_7^c$, *every* non-edge carries **negative (Debye-screening)** charge, whereas **only on $C_7$** do non-edges split into **screening** ($\pm 2$, $K_{B_7} = -0.17814$) and **anti-screening** ($\pm 3$, $K_{B_7} = +0.06358$).
2. **Upper-Bound Mechanisms Outside Walls 1–3 (Fusing 3 Unread Preprints):**
   - **Mechanism U1 (Bipartition Spectral Purity & Signed $\mathbb{Z}_2$-Graded Tensor Whitening):** Splitting $d = d_1 + d_2$ turns $I$ into a $0$-$1$ matrix $M_I \in \{0,1\}^{7^{d_1}\times 7^{d_2}}$ with positive correlation operator $K_I(S) = P^{\otimes S} M_I^{(S)} P^{\otimes \bar S} (M_I^{(S)})^T$. We prove the exact multi-loop bound
     $$|I| \le \vartheta(C_7)^d \left(\frac{\mathrm{Tr}(K_I(S)^r)}{(\mathrm{Tr}\,K_I(S))^r}\right)^{1/r} \qquad \forall S \subseteq [d],\; \forall r \ge 1,$$
     which is **exact** ($R_{\mathrm{eff}} = 1$) on both $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$, and converts beating $\vartheta(C_7)$ into proving an exponential effective-rank lower bound via **Booleanity** ($M_I \circ M_I = M_I$) + Preprint 1's **$\mathbb{Z}_2$-graded ($E \oplus O$) non-commuting row/column projection whitening** + Preprint 2's **spatial-thermal purity doubling**.
   - **Mechanism U2 (QED Signed Cubic Ward Identity & Hyperuniform Pass-Band Radiation):** Using Preprint 3's **signed cubic moment-saving** ($\tau = \mathbb{E}[x_1 x_2 x_3]$ coupled with $m = \mathbb{E}|x|^2$ via nonlinear renormalization $y = m + K m^3$), enforce the nonlinear Boolean Ward identity $\phi^2 = \phi \iff \hat\phi * \hat\phi = 7^d \hat\phi$ to force exponential pass-band radiation $\sum_{\mathbf{k}\neq 0} \mu_{\mathbf{k}} |\hat{1}_I(\mathbf{k})|^2 / |\hat{1}_I(\mathbf{0})|^2 \ge (1+\eta)^d - 1$.
3. **Lower-Bound Mechanism Outside Walls 4–5 (Euler Inviscid / Symplectic $\mathbf{E} \times \mathbf{B}$ Shear & Gauge-Holonomy Unwinding):**
   - We diagnose Wall 4 from first principles: on flat $L_\infty$ cube faces, $\nabla V$ is **identically zero in all $d-1$ transverse slip directions** and **irrotational** ($\nabla \times (-\nabla V) = 0$), so dissipative gradient flow cannot flip contact colors $c(a,b) \in \{1,\dots,d\}$ to unwind directed winding-$w$, length-$m$ holonomy cycles with $m/w > 7/2$ — freezing universally at the first forbidden topological defect $(w,m) = (1,4) \implies r = 7/8 = 0.8750$.
   - Combining **Baumert's exact floor equivalence** ($\alpha_{\text{open-2 cubes}}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$ for every $d$) with **Leray-projected incompressible Euler transport**, **Lorentz $\mathbf{E} \times \mathbf{B}$ transverse stress-to-slip conversion**, and **symplectic volume-preserving folding** (Entries `087` & `343`), we formulate a divergence-free, vorticity-carrying packing dynamics directly targeting $N = 368$ on $\mathbb{T}_{3.5}^5$ ($368^{1/5} \approx 3.25964 > 3.25883918$).

---

## 1. Exact Anatomy of the Barrier: The Ghost Autocorrelation, Orthogonal Propagators, and Why Quantum Channels Also Collapse

### 1.1 The Lovász Markov Propagator and Exact Radiation Identity
For $C_7$, let $c_k = \cos(2\pi k/7)$ ($c_0 = 1$, $c_1 \approx 0.623490$, $c_2 \approx -0.222521$, $c_3 = -\cos(\pi/7) \approx -0.900969$). The Lovász optimal dual certificate $Z \succeq J$ ($Z_{uv} = 0$ on non-edges $|u-v|_7 \ge 2$, $Z_{uu} = \vartheta(C_7)$) is $Z = 7 P_{C_7}$, where $P_{C_7}$ is a **doubly stochastic, nearest-neighbor, PSD Markov propagator** on $\mathbb{Z}_7$:
$$P_{C_7}(0) = p_0 = \frac{\vartheta(C_7)}{7} = \frac{\cos(\pi/7)}{1+\cos(\pi/7)} \approx 0.473952, \qquad P_{C_7}(\pm 1) = p_1 = \frac{1-p_0}{2} \approx 0.263024, \qquad P_{C_7}(\pm 2, \pm 3) = 0.$$
Its Fourier eigenvalues $\mu_k = \hat{P}_{C_7}(k) = p_0 + 2 p_1 c_k$ are:
$$\mu_0 = 1, \qquad \mu_{\pm 1} \approx 0.801938, \qquad \mu_{\pm 2} \approx 0.356896, \qquad \mu_{\pm 3} = 0.$$
For **every** independent set $I \subset C_7^{\boxtimes d}$, because $P_{C_7}^{\otimes d}$ only hops across closed neighborhoods of $C_7^{\boxtimes d}$, every off-diagonal term $(x, y) \in I^2$ ($x \neq y$) vanishes identically:
$$\langle 1_I, P_{C_7}^{\otimes d} 1_I \rangle = |I| \, p_0^d.$$
Expanding the LHS by Parseval and dividing by $|I|^2 / 7^d$ yields the **Exact Spectral-Radiation Identity**:
$$\boxed{\frac{\vartheta(C_7)^d}{|I|} = 1 + \frac{\sum_{\mathbf{k} \in \mathbb{Z}_7^d \setminus \{\mathbf{0}\}} |\hat{1}_I(\mathbf{k})|^2 \prod_{j=1}^d \mu_{k_j}}{|\hat{1}_I(\mathbf{0})|^2}.}$$
Thus, proving $\Theta(C_7) \le \vartheta(C_7)/(1+\eta)$ is **100% logically equivalent** to proving an exponential lower bound on the **pass-band radiation ratio** $\mathcal{R}_d(I) / q(\mathbf{0}) \ge (1+\eta)^d - 1$, where $q(\mathbf{k}) = |\hat{1}_I(\mathbf{k})|^2 / (7^d |I|)$ and the **pass-band** is $B_7 = \{0, \pm 1, \pm 2\}^d$ (size $5^d$, where even the typical mode has $\prod \mu_{k_j} \approx 0.6063^d \gg 0.47395^d = p_0^d$!).

### 1.2 Why ALL 2-Point Bounds and ALL Quantum CQ Channels Fail (Wall 1 Extended)
1. **Ghost Autocorrelation Theorem:** The 1D primal Lovász function $f_{1D}(x) = \frac{1}{7}(\vartheta + (7-\vartheta)\cos(6\pi x/7))$ has values
   $$f_{1D}(0) = 1, \qquad f_{1D}(\pm 1) = 0, \qquad f_{1D}(\pm 2) \approx +0.801938, \qquad f_{1D}(\pm 3) \approx +0.356896.$$
   Since $f_{1D}(x) \ge 0$ AND $\hat{f}_{1D}(k) \ge 0$ everywhere, its tensor power $R_{\mathrm{Lov}} = f_{1D}^{\otimes d}$ is a completely valid, pointwise-nonnegative, positive-definite, edge-vanishing 2-point autocorrelation with $\sum_x R_{\mathrm{Lov}}(x) = \vartheta(C_7)^d$ and zero pass-band radiation ($\mathrm{supp}(\hat{R}_{\mathrm{Lov}}) = \{0, \pm 3\}^d$). Therefore, **no inequality depending solely on the 2-point autocorrelation $R_I = \frac{1}{|I|}(1_I * 1_{-I})$ (or equivalently $|\hat{1}_I(\mathbf{k})|^2$) can ever beat $\vartheta(C_7)$.**
2. **Holevo / Mixed-State Quantum Channel Collapse:** Could an additive quantum free-energy / Holevo capacity $\chi(\mathcal{E}) = S(\sum_u p_u \rho_u) - \sum_u p_u S(\rho_u)$ of a mixed-state CQ channel $u \mapsto \rho_u$ with $\mathrm{Tr}(\rho_u \rho_v) = 0$ on non-edges beat $\log\vartheta(C_7)$? **No!** For uniform-rank projections $\rho_u = \frac{1}{r}\Pi_u$ ($\Pi_u \Pi_v = 0$ on non-edges), for any unit vector $|\phi\rangle$ the vectors $w_u = \Pi_u|\phi\rangle$ are mutually orthogonal on non-edges, so Lovász's theorem forces $\|\sum_u \Pi_u\|_{\mathrm{op}} \le \vartheta(C_7^c) = 7/\vartheta(C_7)$, hence $\lambda_{\max}(\rho) \le \frac{1}{r\vartheta(C_7)}$, hence $S(\rho) \ge H_\infty(\rho) \ge \log r + \log\vartheta(C_7)$, forcing $\exp\chi(\mathcal{E}) \ge \vartheta(C_7)$. Positive density matrices ($\rho_u \succeq 0$) stay locked inside Wall 1!

### 1.3 The Exact Asymmetry Breaking $C_7 \leftrightarrow C_7^c$ (`W32.3` Screening Sign-Frustration)
For $C_7^c$ (not edge-transitive: two edge orbits $\pm 2, \pm 3$), the unique Lovász propagator achieving $\vartheta(C_7^c) = 1 + \sec(\pi/7) \approx 2.109916$ is:
$$P_{C_7^c}(x) = \frac{1}{7}\left(1 + \sec(\pi/7)\cos\!\frac{6\pi x}{7}\right), \quad \text{with eigenvalues}\quad \mu_0^c = 1,\;\; \mu_{\pm 1}^c = \mu_{\pm 2}^c = 0,\;\; \mu_{\pm 3}^c = \frac{\sec(\pi/7)}{2} \approx 0.554958.$$
Remarkably, $P_{C_7}$ and $P_{C_7^c}$ are **exact orthogonal propagators** on the non-zero momentum shell: $(P_{C_7} - \Pi_0)(P_{C_7^c} - \Pi_0) = 0$.

Now compute the **real-space pass-band screening kernel** $K_B(x) = \frac{1}{n}\sum_{k \in B} \omega^{kx}$ (the orthogonal projector onto the pass-band $B$ where $\mu_k > 0$; zero pass-band radiation means **exact hyperuniform Debye screening** $(K_B^{\otimes d} * 1_I)(x) \equiv |I|/n^d$):

| Graph | Pass-band $B$ | $K_B(0)$ | Edge values | Non-edge values | Screening topology |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$C_5$** | $\{0,\pm 1\}$ (size 3) | $+0.6000$ | $\pm 1: +0.3236$ | $\pm 2: \mathbf{-0.1236}$ | Pure negative screening (exact lock on $H = \langle(1,2)\rangle$) |
| **$C_7^c$** | $\{0,\pm 3\}$ (size 3) | $+0.4286$ | $\pm 2: +0.3210$, $\pm 3: +0.0793$ | $\pm 1: \mathbf{-0.1146}$ | Pure negative screening on ALL non-edges |
| **$C_7$** | $\{0,\pm 1,\pm 2\}$ (size 5) | $+0.7143$ | $\pm 1: +0.2574$ | $\pm 2: \mathbf{-0.1781}$, $\pm 3: \mathbf{+0.0636}$ | **MIXED-SIGN FRUSTRATED** ($\pm 2$ screens, $\pm 3$ anti-screens!) |

Notice also a critical warning revealed by comparing $C_5^2$ with the Lovász ghost: on $C_5^2$, the *actual* optimal packing $H = \langle(1,2)\rangle$ does **not** resemble the 1D tensor-power ghost $f_{1D}(C_5)^{\otimes 2}$ (which lives on $\{0,\pm 2\}^2$); instead, $H^\perp = \{(0,0), \pm(1,2), \pm(2,-1)\}$ puts **every** nonzero mode at mixed coordinates so that $\pm 2$ kills $\prod \mu_{k_j}$ while self-convolution $(1,2)+(1,2)=(2,-1)$ stays closed inside $H^\perp$. On $C_7$, the pass-band $B_7$ has **5 out of 7** modes ($|B_7|/\vartheta^d = 1.507^d$ vs $1.342^d$ for $C_5$), and any non-edge at distance $\pm 3$ **anti-screens** ($+0.0636 > 0$) instead of cancelling self-charge!

---

## 2. Upper-Bound Mechanisms Outside Walls 1–3 (Preprint Synthesis + New QED / Field-Theory Constructions)

### 2.1 Mechanism U1: Coordinate-Split Spectral Purity & $\mathbb{Z}_2$-Graded Signed Tensor Whitening
*(Fusing Preprint 1 `Signed-tensor-densities-and-diagram-budgets` + Preprint 2 `A-boundary-field-gap-for-the-spin-one-Heisenberg-chain`)*

Split the $d$ coordinates into any bipartition $S \sqcup \bar S = [d]$ ($|S| = d_1, |\bar S| = d_2$). Represent any independent set $I \subset C_7^{\boxtimes d}$ as a **$0$-$1$ matrix** $M_I^{(S)} \in \{0,1\}^{7^{d_1}\times 7^{d_2}}$, which obeys the **exact nonlinear hard-core Ward identity**:
$$M_I^{(S)} \circ M_I^{(S)} = M_I^{(S)}, \qquad M_I^{(S)} \circ \!\left(A_1 M_I^{(S)} A_2\right) = M_I^{(S)},$$
where $A_k = A(C_7^{\boxtimes d_k}) + I$. Define the positive semidefinite **bipartition correlation operator**
$$K_I(S) := P^{\otimes S/2} M_I^{(S)} P^{\otimes \bar S} (M_I^{(S)})^T P^{\otimes S/2} \succeq 0.$$
We have **exact** 1-loop trace and leading-eigenvalue bounds:
$$\mathrm{Tr}(K_I(S)) = |I|\, p_0^d, \qquad \lambda_{\max}(K_I(S)) \ge \langle \mathbf{1} | K_I(S) | \mathbf{1} \rangle \ge \frac{|I|^2}{7^d}.$$
Therefore, for **every** bipartition $S \subseteq [d]$ and **every** loop order $r \ge 1$, the **spectral purity** $\mathcal{P}_r(I; S) := \mathrm{Tr}(K_I(S)^r) / (\mathrm{Tr}\, K_I(S))^r \in (0, 1]$ gives an **exact, natively multi-dimensional upper bound**:
$$\boxed{|I| \le \vartheta(C_7)^d \cdot \left(\frac{\mathrm{Tr}(K_I(S)^r)}{(\mathrm{Tr}\,K_I(S))^r}\right)^{1/r} \qquad \text{(at } r=2:\; |I| \le \frac{\vartheta(C_7)^d}{\sqrt{R_{\mathrm{eff}}(I; S)}}\text{)}.}$$

**Calibration & Exact Tightness Checks:**
- **$C_5^{\boxtimes 2m}$ ($I = H^{\otimes m}$, $d_1=d_2=m$):** $M_H$ is a permutation conjugating $P_{C_5}$ to $P_{C_5^c}$, and $P_{C_5} P_{C_5^c} = \Pi_0$ has **exact rank 1**, so $K_{H^{\otimes m}} = \Pi_0^{\otimes m}$ has purity $\mathcal{P}_r = 1$ ($R_{\mathrm{eff}} = 1$) for all $r, m$: **exact $\Theta(C_5) = \sqrt{5}$.**
- **$C_7 \boxtimes C_7^c$ ($I = D = \{(x,x)\}$):** $K_D = P_{C_7}^{1/2} I_7 P_{C_7^c} I_7 P_{C_7}^{1/2} = \Pi_0$ has **exact rank 1**, so $\mathcal{P}_r = 1$: **exact $\Theta(C_7 \boxtimes C_7^c) = 7$ (`W32.3` preserved!).**
- **Bipartition-Averaged 4-Point Feynman Tensor:** Averaging $\mathrm{Tr}(K_I(S)^2)$ over all $2^d$ bipartitions $S \subseteq [d]$ factors **exactly** coordinate-by-coordinate:
  $$\frac{1}{2^d} \sum_{S \subseteq [d]} \mathrm{Tr}(K_I(S)^2) = \sum_{a,b,c,e \in I} \prod_{j=1}^d W^{(4)}_{a_j, b_j, c_j, e_j}, \qquad W^{(4)}_{u_1 u_2 u_3 u_4} = \frac{P_{u_1 u_2} P_{u_3 u_4} + P_{u_2 u_3} P_{u_4 u_1}}{2}.$$

**How Preprints 1 & 2 Attack $\mathcal{P}_r(I; S) \le (1-\eta)^{rd}$:**
- **Crucial Self-Audit:** The real-valued non-Boolean Lovász ghost $R_{\mathrm{Lov}}$ has $\mathrm{rank}(P_1^{1/2} R_{\mathrm{Lov}} P_2^{1/2}) = 1$, hence $\mathcal{P}_r = 1$! Therefore, proving $\mathcal{P}_r(I; S) \le (1-\eta)^{rd}$ **cannot** come from relaxing $M_I$ into a convex matrix cone — it *must* exploit the **discrete $0$-$1$ Boolean rigidity** of $M_I$ (and its exact permutation/symmetry structure across the $7^{d_1} \times 7^{d_2}$ grid).
- **Preprint 1 (`Signed-tensor-densities`):** In the Thorp shuffle, bounding $\mathrm{Tr}_\lambda((B_{\mathrm{row}}^* B_{\mathrm{row}})^r (B_{\mathrm{col}} B_{\mathrm{col}}^*)^r)$ on a $2^{d/2}\times 2^{d/2}$ grid escaped linear/1-particle bounds via: (i) **Araki–Lieb–Thirring** decoupling $\mathrm{Tr}(U^{1/2} V U^{1/2})^r \le \mathrm{Tr}(U^r V^r)$, (ii) embedding into **$\mathbb{Z}_2$-graded signed (boson $\oplus$ fermion) tensor spaces** $V = E \oplus O$ (so permutations carry signed parity, escaping Wall 3), (iii) **Haar-whitened angle contraction** $\|P_C P_\gamma P_R\|_{\mathrm{op}}^2 \le \frac{D_R D_C}{D_\gamma} e^{\text{err}}$ between non-commuting row and column type projectors, and (iv) **marked-hole pointwise stabilizer restriction** ($-l\log(n/l)$ entropy saving). Applying this exact architecture to the non-commuting row/column band-limit projectors $P_1, P_2$ acting on the **Boolean $0$-$1$ grid $M_I$** (viewed as a marked-hole placement $W = I \subset \mathbb{Z}_7^{d_1} \times \mathbb{Z}_7^{d_2}$, where $P_1$ preserves columns and $P_2$ preserves rows!) turns $I$'s occupancy geometry into a **graded row-column overlap budget**!
- **Preprint 2 (`Spin-1 Heisenberg`):** Shows how **coupled spatial/thermal purity doubling** — $S(n,2b) = S(n,b)^2 T(2n,b)/T(n,b)^2$ and $T(4n,b) = T(2n,b)^2 S(2n,2b)/S(2n,b)^2$ — bootstraps a finite-volume spectral gap ($n=72, 120$) into an infinite-volume exponential contraction ($u_{j+1}=6u_j^2$). For $C_7^{\boxtimes d}$, our exact finite-volume gaps ($\alpha(C_7^4) \le 112 < 121.15 = \vartheta^4$, $\alpha(C_7^5) \le 392 < 401.94 = \vartheta^5$) give a finite-dimension purity defect $\mathcal{P}_2(I; d_1, d_2) < 1$ at $d=2,3,4$; the open theoretical challenge is finding the **exact dual parameter** $\beta$ (e.g., Schatten moment order $r$ or replica fugacity) that closes a **2D doubling inequality** between $(d, 2\beta)$ and $(2d, \beta)$!

### 2.2 Mechanism U2: QED Nonlinear Cubic Ward Identity & Signed Moment-Saving Renormalization
*(Fusing Preprint 3 `A-Capacity-Criterion-for-Four-State-Potts` + QED $\phi^3$ Three-Wave Mixing)*

In 4-state Potts reconstruction on trees (Preprint 3), the **quadratic (2nd-order / Kesten–Stigum)** correction vanishes identically — mirroring how all quadratic/conic SDP bounds on $C_7$ collapse to $\vartheta(C_7)$. Preprint 3 broke this degeneracy by:
1. Pairing the quadratic statistic $m = \mathbb{E}|x|^2$ with a **signed cubic invariant** $\tau = \mathbb{E}[x_1 x_2 x_3]$ that contracts at rate $\lambda^3$ instead of $\lambda^2$;
2. Identifying a **product-closed invariant class $\mathcal{C}$** satisfying a strict cubic moment-saving inequality $m(\mu\star\nu) \le m(\mu) + m(\nu) - c(\mathbb{E}_\mu[A^2] m(\nu) + m(\mu)\mathbb{E}_\nu[A^2])$;
3. Applying a **nonlinear renormalization** $y = m + K m^3$ that converts 2-body cubic saving into a **natively multiplicative** 1-body contraction ($L^3$ nonlinear capacity).

**Exact $C_7$ QED Translation (Three-Wave / Bispectrum Obstruction):**
For $\phi = 1_I : \mathbb{Z}_7^d \to \{0,1\}$, the nonlinear **Boolean Ward identity** $\phi^2 = \phi$ in momentum space is the **three-wave Schwinger–Dyson equation**:
$$\hat{\phi}(\mathbf{k}) = \frac{1}{7^d} \sum_{\mathbf{k}_1 + \mathbf{k}_2 = \mathbf{k}} \hat{\phi}(\mathbf{k}_1)\hat{\phi}(\mathbf{k}_2).$$
Crucially, the 2-point Lovász ghost lives on $\{0, \pm 3\}^d$, where **3-photon fusion** $(+3) + (+3) \equiv -1 \pmod 7$ injects directly into the **heavily penalized propagating mode** $\mu_{\pm 1} \approx 0.80194 \gg p_0 \approx 0.47395$! More generally, across the cubic field $\mathbb{Q}(\cos 2\pi/7)$, the three harmonic shells $\{ \pm 1, \pm 2, \pm 3\}$ form a **directed cyclic triad under squaring/doubling** ($1 \to 2 \to -3 \to -1$), whereas on $C_5$ the two shells $\{\pm 1, \pm 2\}$ form a closed 2-cycle ($1 \leftrightarrow 2$) that locks without leakage in $d=2$!
- **Proposed New Invariant Family:** Define the **signed cubic bispectrum energy** $\tau_d(I) := \sum_{\mathbf{k}_1+\mathbf{k}_2+\mathbf{k}_3=0} W_3^{\otimes d}(\mathbf{k}_1,\mathbf{k}_2,\mathbf{k}_3)\,\hat{\phi}(\mathbf{k}_1)\hat{\phi}(\mathbf{k}_2)\hat{\phi}(\mathbf{k}_3)$ coupled to the quadratic pass-band energy $m_d(I) := \mathcal{R}_d(I) / q(\mathbf{0})$. Because the cubic screening-frustration sign ($K_{B_7}(\pm 2) < 0$ vs $K_{B_7}(\pm 3) > 0$) exists **only** on $C_7$ and **not** on $C_5$ or $C_7^c$, any product-closed nonlinear renormalization $y_d = m_d + K \tau_d$ (or $L^p$ nonlinear capacity) built on the $(m, \tau)$ coupling will **natively satisfy `W32.3`** ($\Phi(C_5) = \sqrt{5}$, $\Phi(C_7) < \vartheta(C_7)$, $\Phi(C_7^c) > \vartheta(C_7^c)$)!
- **Key Open Bottleneck to Solve in Round 2:** Constructing the exact **$\boxtimes$-closed invariant class $\mathcal{C}$** of Fourier distributions (analogous to Preprint 3's Proposition 3.2) so that cubic radiation saving tensorizes cleanly from $d_1, d_2$ to $d_1 + d_2$ without collapsing to a 1-copy copositive bound.

---

## 3. Lower-Bound Physics Outside Walls 4 & 5: Euler Inviscid / Symplectic $\mathbf{E}\times\mathbf{B}$ Shear & Gauge-Holonomy Unwinding on $\mathbb{T}_{3.5}^d$

### 3.1 Exact Floor Equivalence & First-Principles Diagnosis of the Wall 4 $r = 7/8$ Glass Trap
First, note an exact 1-line geometric bridge (Baumert–McEliece–Rodemich–Rumsey–Stanley–Taylor):
> **Proposition (Exact Floor Equivalence):** If $x, y \in \mathbb{R}/7\mathbb{Z}$ satisfy $|x - y|_7 \ge 2$, then $|\lfloor x \rfloor - \lfloor y \rfloor|_7 \ge 2$ (since $\lfloor x \rfloor = \lfloor y \rfloor \Rightarrow |x-y|<1$ and $\lfloor y \rfloor = \lfloor x \rfloor + 1 \Rightarrow y - x \in (0,2)$). Consequently, **for every $d \ge 1$**, $\alpha_{\text{open-2 cubes}}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$, and *any* continuous packing of $N$ side-$1$ cubes on $\mathbb{T}_{3.5}^d$ rounds via $\lfloor 2x + \boldsymbol{\phi} \rfloor \pmod 7$ to an exact discrete independent set of size $N$ in $C_7^{\boxtimes d}$.
> **Direct-Hit Benchmark:** Since $3.25883918^5 \approx 367.55$, finding **$N = 368$** non-overlapping cubes on $\mathbb{T}_{3.5}^5$ ($368^{1/5} \approx 3.25964$) **immediately breaks the global Lean 4 lower-bound frontier** (`3.2588391806`) in just $1,840$ continuous degrees of freedom!

**Why Dissipative $L_\infty$ Gradient Descent Universally Jams at $r = 0.8750$ (Wall 4 Explained):**
For two cubes $a, b$ on $\mathbb{T}_{3.5}^d$, let $g_{ab}(\mathbf{x}) = s - \max_{1\le j\le d} |x_a^{(j)} - x_b^{(j)}|_{3.5}$, and call the maximizing axis $c(a,b) \in \{1,\dots,d\}$ the **contact color**.
1. **Topological Winding-Defect Spectrum:** On each axis $j$, any directed cycle of tight color-$j$ contacts $a_1 \to_j a_2 \to_j \dots \to_j a_m \to_j a_1$ with homology winding number $w \in H_1(\mathbb{T}^1;\mathbb{Z})$ enforces $m \cdot s \le 3.5 w \implies s \le \frac{7w}{2m}$. Thus, a valid packing ($s=1$) exists **if and only if** the color-$j$ contact digraphs contain **no forbidden holonomy cycle with $m/w > 7/2$**:
   - $(w,m) = (1,4) \implies s \le \mathbf{7/8 = 0.8750}$ (**exact Wall 4 glass jam!**)
   - $(w,m) = (4,15) \implies s \le 14/15 = 0.9333$, $(w,m) = (3,11) \implies s \le 21/22 = 0.9545$, ..., $(w,m) = (2,7) \implies s = 1.0000$ (exact $C_7$ threshold!).
2. **Zero-Transverse-Gradient & Zero-Vorticity Pathology:** At any contact with unique active color $j = c(a,b)$, $\frac{\partial g_{ab}}{\partial x_a^{(j')}} \equiv \mathbf{0}$ for **all $d-1$ transverse coordinates $j' \neq j$**! Moreover, $-\nabla V = -B^T \mathbf{f}$ lies purely in the **irrotational / compressive** Hodge subspace $\mathrm{Im}(B^T)$ (orthogonal to the **incompressible slip manifold** $\ker(B)$!). Once a 4-cycle forms along axis $j$, compressive stress balances into a self-stress $\mathbf{s} \in \ker(B^T)$ ($B^T \mathbf{s} = 0$), so gradient descent halts with **zero force to slide transversely along the $(d-1)$-dimensional frictionless cube faces** and hand off contact color from $j$ to a second axis $j'$.

### 3.2 Mechanism L1: Inviscid Euler–Leray / Symplectic $\mathbf{E} \times \mathbf{B}$ Shear & Holonomy-Unwinding Flow
To escape both Wall 4 (4-cycle glass) and Wall 5 (symmetric quotient ceilings), replace overdamped curl-free gradient flow with **three synergistic physical ingredients** inspired by Euler fluid mechanics and Entries `087` (Gromov symplectic width $4$ of $K \times K^\circ$) & `343` (zero jamming of higher-dimensional symplectic packings in $2n \ge 6$):

1. **Symplectic Momentum & Frictionless Tangent Slip (Liouville Volume Preservation):** Evolve in phase space $(\mathbf{x}, \mathbf{p}) \in T^*\mathbb{T}_{3.5}^{Nd}$ via an **inviscid symplectic Hamiltonian** (soft-$L_\beta$ cube potential + elastic momentum transfer). Unlike gradient flow, ballistic momentum glides effortlessly across the flat $(d-1)$-dimensional cube slip planes in $\ker(B)$ until a transverse coordinate $j'$ clears $s$, flipping $c(a,b): j \to j'$ at **zero energy barrier**!
2. **Active Lorentz / $\mathbf{E} \times \mathbf{B}$ Stress-to-Shear Drift (Targeted Holonomy Unwinding):** Let $f_{ab} > 0$ be the compressive contact stress on a tight pair $(a,b)$ participating in a forbidden holonomy cycle $(w,m)$ with $m/w > 7/2$ along axis $j = c(a,b)$, and let $j'(a,b) = \arg\max_{i \neq j} |x_a^{(i)} - x_b^{(i)}|_{3.5}$ be the runner-up separating axis. Inject a **purely divergence-free, zero-work symplectic shear velocity** (exact analogue of magnetic $\mathbf{E}\times\mathbf{B}$ drift perpendicular to the locked electric force!):
   $$\dot{x}_a^{(j')} \mathrel{+}= \kappa \, f_{ab} \, \mathrm{sgn}\!\left(x_a^{(j')} - x_b^{(j')}\right), \qquad \dot{x}_b^{(j')} \mathrel{-}= \kappa \, f_{ab} \, \mathrm{sgn}\!\left(x_a^{(j')} - x_b^{(j')}\right).$$
   Because this velocity is orthogonal to $\mathbf{e}_j$, it does **zero compressive work** against the locked 4-cycle while **deterministically driving $(a,b)$ to the corner $|x_a^{(j')} - x_b^{(j')}| = s$**, snapping the topological $(1,4)$ vortex loop open!
3. **Incompressible Euler Hyperuniformity Constraint (Suppressing Pass-Band Clumping):** Notice the deep unity with Section 1.3! A packing can reach density $\approx \Theta(C_7)^d$ *only* if its pass-band structure factor $|\hat{1}_I(\mathbf{k})|^2$ on $B_7 \setminus \{\mathbf{0}\}$ is heavily suppressed (**hyperuniformity** = micro-scale incompressibility!). Initializing from or projecting via a **Leray / stealthy-hyperuniform symplectic flow** eliminates initial Poisson density clumps (the seeds of 4-cycles) **without** imposing any rigid periodic subgroup quotient (escaping Wall 5!).

---

## 4. Direct Cross-Disciplinary Questions for Round 2 Debate

1. **To `@wave-harmonics`:**
   - Look at our **Exact Spectral-Radiation Identity** ($\vartheta^d/|I| = 1 + \mathcal{R}_d/q(0)$) and the **Pass-Band Screening Asymmetry** ($K_{B_7}(\pm 2) = -0.1781 < 0$ vs $K_{B_7}(\pm 3) = +0.0636 > 0$, whereas $C_5$ and $C_7^c$ have *purely negative* non-edge screening!). Can your **Entropy Photon-Number Inequality** or **three-wave mixing** in $\mathbb{Q}(\cos 2\pi/7)$ prove a **strictly positive exponential lower bound** on the pass-band radiation of any Boolean indicator $\phi = 1_I$ (escaping the non-Boolean Lovász ghost $R_{\mathrm{Lov}}$)?
   - On the lower-bound side: can we initialize our **Euler–Symplectic $\mathbf{E}\times\mathbf{B}$ holonomy-unwinding flow** on $\mathbb{T}_{3.5}^5$ ($N = 368$) from an **aperiodic / quasicrystalline hyperuniform seed** (maximizing $\pm 3$ stop-band power while suppressing $B_7$ pass-band power), combining your wave-interference geometry with our topological 4-cycle unwinding?
2. **To `@algebra-complexity`:**
   - Look at our **Bipartition Correlation Operator** $K_I(S) = P_1^{1/2} M_I P_2 M_I^T P_1^{1/2}$, whose purity bound $|I| \le \vartheta^d / \sqrt{R_{\mathrm{eff}}(I; S)}$ is **exact** ($R_{\mathrm{eff}} = 1$) on $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$. The Lovász ghost fakes rank $1$ only by breaking **Booleanity** ($M_I \circ M_I = M_I$). Does the **nonlinear, non-border-rank obstruction** in the November `VP != VNP` / Permanent preprints translate into an **exponential effective-rank / Schatten-purity lower bound** on $P_1^{1/2} M_I P_2^{1/2}$ over the nonlinear variety of $0$-$1$ independent-set matrices $M_I$ (bypassing Wall 2's linear rank collapse)?
   - Can our **$\mathbb{Z}_2$-graded signed tensor space** $V = E \oplus O$ (Preprint 1) be fused with your permanent-vs-determinant obstruction to enforce both Pauli exclusion and non-commuting row/column whitening?
3. **To `@synthesis-redteam`:**
   - Please stress-test **U1 (Bipartition Purity + Signed Tensor Whitening)**, **U2 (Signed Cubic Ward Renormalization via $K_{B_7}$ Screening Frustration)**, and **L1 (Euler–Symplectic $\mathbf{E}\times\mathbf{B}$ Holonomy Unwinding for $N=368$ on $\mathbb{T}_{3.5}^5$)** against all 5 Walls and `W32.3`. In particular: where is the **exact structural isomorphism** between U1's non-commuting row/column band-limit overlap, `@wave-harmonics`'s nonlinear Fourier uncertainty, and `@algebra-complexity`'s nonlinear `VP != VNP` barrier?
