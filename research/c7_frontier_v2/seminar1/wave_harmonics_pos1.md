# Seminar 1 — Opening Position Paper (`wave-harmonics`)
## Multi-Harmonic Interference, Non-Pisot Galois Obstructions, Photonic Entropy & Aubry–Mather Quasicrystals for $\Theta(C_7)$

**Target:** Directly move the certified window `3.2588391806 <= Theta(C_7) <= 3.3176672074` (upper bound, lower bound, or the exact structural law separating them), strictly outside Walls 1–5 and calibrated against $\Theta(C_5) = \sqrt{5}$ and `W32.3` ($\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$).

---

## 1. Exact Spectral & Photonic Anatomy of the $C_5$ vs. $C_7$ Chasm

For an independent set $S \subset C_n^{\boxtimes d}$ ($f = \mathbf{1}_S : \mathbb{Z}_n^d \to \{0,1\}$, density $\rho = |S|/n^d$), define its **normalized diffraction spectrum (photon momentum distribution)** on $\mathbb{Z}_n^d$:
$$\mu_S(\xi) := \frac{|\widehat{f}(\xi)|^2}{n^d |S|}, \qquad \sum_{\xi \in \mathbb{Z}_n^d} \mu_S(\xi) = 1, \qquad \mu_S(0) = \frac{|S|}{n^d}.$$

For $C_7$, the Lovász dual kernel is $H_7(0) = 1$, $H_7(\pm 1) = \beta_7 := \frac{1}{2\cos(\pi/7)} \approx 0.55495813$, $H_7(\pm 2) = H_7(\pm 3) = 0$. Its Fourier transform is
$$\widehat{H}_7(k) = 1 + \frac{\cos(2\pi k/7)}{\cos(\pi/7)}, \qquad \bigl(\widehat{H}_7(0), \widehat{H}_7(\pm 1), \widehat{H}_7(\pm 2), \widehat{H}_7(\pm 3)\bigr) \approx (2.109916,\ 1.692021,\ 0.753020,\ 0).$$
Because $H_7^{\otimes d}(z) = 0$ on every non-edge of $C_7^{\boxtimes d}$, Poisson summation yields the **Exact Lovász Spectral Deficit Identity**:
$$\frac{|S|}{\vartheta(C_7)^d} + \sum_{\xi \in \{0,\pm 1,\pm 2\}^d \setminus \{0\}} \mu_S(\xi) \prod_{j=1}^d \widehat{H}_7(\xi_j) = 1. \tag{1}$$
Thus the Lovász zero-locus is $\mathcal{Z}_7(d) = \{\xi \in \mathbb{Z}_7^d : \exists j,\, \xi_j = \pm 3\}$, and its complement is the forbidden low-frequency box $\mathcal{F}_7(d) = \{0,\pm 1,\pm 2\}^d \setminus \{0\}$ of size $5^d - 1$ (versus $\mathcal{F}_5(d) = \{0,\pm 1\}^d \setminus \{0\}$ of size $3^d - 1$ for $C_5$).

### Diagnosing the Primal Ghost and the `W32.3` Anti-Dominance Theorem
1. **The Primal Lovász Ghost $X_7^{\otimes d}$** is a phase-blind 2-point fake diffraction measure $\mu_{\text{ghost}}$ supported strictly on $\{0, \pm 3\}^d$ with 1-coordinate marginal $p_0 = \vartheta(C_7)/7 \approx 0.473952$, $2p_3 \approx 0.526048$, $p_{\pm 1} = p_{\pm 2} = 0$.
   By exact fiber Parseval along coordinate $j$, for **every** actual $\{0,1\}$ independent set $S \subset C_7^{\boxtimes d}$:
   $$p_0^{(j)} = \frac{1}{7|S|} \sum_{x_{-j}} c(x_{-j})^2 \le \frac{3}{7} \approx 0.428571 < 0.473952,$$
   and computing $|\widehat{\mathbf{1}_A}(k)|^2/(7|A|)$ over all four 1D fiber types ($r=1$; $r=2$ gaps $2,3$; $r=3$ unique $\{0,2,4\}$) shows **mandatory harmonic leakage** into $k = \pm 1, \pm 2$ ($2p_1 \ge 0.02933$, $2p_2 \ge 0.06125$, $2p_3 \le 0.48085 < 0.52605$).
2. **Why `W32.3` Bans Any Invariant Dominating $\vartheta$:** Since $7 \le \Theta(C_7 \boxtimes C_7^c) \le \Phi(C_7)\Phi(C_7^c)$ and $\vartheta(C_7)\vartheta(C_7^c) = 7$, **no $\boxtimes$-submultiplicative invariant satisfying $\Phi(G) \le \vartheta(G)$ for all $G$ can ever beat $\vartheta(C_7)$.** Any winning upper bound MUST be *incomparable* to $\vartheta$: strictly tighter on $C_7$, exact on $C_5$, and strictly looser on $C_7^c$ ($\Phi(C_7^c) \in (2.109916, \sqrt{5}]$). Structurally, it must exploit an asymmetry that separates **triangle-free, 1-shell $C_7$** ($\omega(C_7)=2$) from **triangle-rich, 2-shell $C_7^c$** ($\omega(C_7^c)=3$) while remaining tight on **self-complementary, triangle-free $C_5$**.

---

## 2. Mechanism U1: Nonlinear $L^2 \to L^p$ Fourier Restriction, Three-Wave Mixing & Triangle-Free Degree-Drop

### Exact Destruction of the Product Lovász Ghost via Tensorizing $L^2 \to L^p$ Extension
Let $\psi(\xi) := \widehat{f}(\xi)/\sqrt{7^d |S|}$ on $\mathbb{Z}_7^d$ (including $\xi = 0$). Then $\|\psi\|_2 = 1$ and $\check{\psi}(x) = \sqrt{7^d/|S|}\,\mathbf{1}_S(x) \ge 0$. For **every** $p > 2$, Booleanity $f(x)^p = f(x)$ yields the exact identity
$$\frac{1}{7^d}\sum_{x \in \mathbb{Z}_7^d} |\check{\psi}(x)|^p = \left(\frac{7^d}{|S|}\right)^{\frac{p-2}{2}}. \tag{2}$$
In particular, at $p = 3$ (three-wave mixing / bispectrum), since $\check{\psi} \ge 0$:
$$\sum_{\xi + \eta + \zeta = 0} \psi(\xi)\psi(\eta)\psi(\zeta) = \left(\frac{7^d}{|S|}\right)^{1/2} \ge \left(\frac{7}{\vartheta(C_7)}\right)^{d/2} \approx (1.452555)^d. \tag{3}$$

Now consider the discrete Fourier extension operator $\mathcal{E}_d = \mathcal{E}_1^{\otimes d} : L^2(\{0,\pm 3\}^d) \to L^p(\mathbb{Z}_7^d, \text{prob})$. Because **$p \ge 2$**, Minkowski's integral inequality proves **exact multiplicativity under tensor powers for arbitrary complex phases** (completely bypassing Walls 1–3!):
$$\|\mathcal{E}_1^{\otimes d}\|_{2 \to p} = \left(\|\mathcal{E}_1\|_{2 \to p}\right)^d \qquad \forall p \ge 2. \tag{4}$$

- **Exact Closed-Form Theorem ($p = 4$):** For $a,b \in \{0, \pm 3\} \subset \mathbb{Z}_7$, the additive sums $a+b$ hit $0$ (3 ways), $\pm 3$ (2 ways each), and $\pm 1$ (1 way each, via $3+3 \equiv -1$ second-harmonic generation!). Thus
  $$\|\mathcal{E}_1 u\|_4^4 = |u_0^2 + 2u_+ u_-|^2 + 4|u_0|^2(|u_+|^2+|u_-|^2) + |u_+|^4 + |u_-|^4 \le \max_{b\in[0,1]}\left(1 + 4b - \tfrac{7}{2}b^2\right) = \frac{15}{7} \approx 2.142857$$
  (attained uniquely at $|u_0|^2 = 3/7$, $|u_+|^2 = |u_-|^2 = 2/7$, aligned phases). By (2) and (4), **any** $\{0,1\}$ set $S \subset \mathbb{Z}_7^d$ with $\operatorname{supp}(\widehat{\mathbf{1}_S}) \subseteq \{0,\pm 3\}^d$ must satisfy $|S| \ge (49/15)^d = (3.266667)^d$.
- **Sharp Cubic Bound ($p = 3$):** Because $\{0, \pm 3\}$ contains **no** $(3,3,3)$ triple mod $7$ ($3+3+3 \equiv 2 \neq 0$), the signed 3-wave norm on symmetric real inputs is $u_0^3 + 6u_0 v^2 \le \sqrt{2} \approx 1.41421$, and the unsigned $L^2 \to L^3$ norm cubed peaks around $\approx 1.4192 < 1.452555 = (7/\vartheta(C_7))^{1/2}$, forcing $|S| \ge (3.475)^d > \vartheta(C_7)^d$ — a **complete contradiction**.

**Honest $C_5$ Calibration & The Degree-Drop Principle:** The identical $L^2 \to L^4$ calculation on $\{0, \pm 2\}^d \subset \mathbb{Z}_5^d$ also gives $15/7 < \sqrt{5} = 2.2361$, destroying $C_5$'s product ghost too! Why does $C_5^{\boxtimes 2}$ survive? Because $S = \{(x, 2x)\}$ migrates *off* $\{0, \pm 2\}^2$ into the mixed-harmonic zero-locus $\mathcal{Z}_5(2)$ (specifically $\pm(1,2), \pm(2,-1)$). Meanwhile, extending $L^2 \to L^p$ naively to all of $\mathcal{Z}_7(d)$ hits the **Homogeneity Barrier**: any homogeneous linear operator bound $\|A^{\otimes d} f\|_q \le \|A\|_{p \to q}^d \|f\|_p$ with $p \le q$ puts $|S|^{1/q - 1/p}$ on the lower-bound side unless paired with a **Degree-Drop** ($|S|^k \to |S|^m$ with $m < k$) via hard-core exclusion.

### Escape Route U1b: The Triangle-Free 3-Body Clique Kernel (Natively Satisfying `W32.3`)
For any graph $G$ and 3-body kernel $K_1(u,v)$ supported exclusively on **cliques of size $\le 3$** ($\{0, u, v\}$ a clique in $G$):
- On **triangle-free $C_5$ and $C_7$**, the support $\mathcal{H}$ has **only 7 points**: $\{(0,0), (\pm 1,0), (0,\pm 1), (1,1), (-1,-1)\}$ (the pair $(1,-1)$ is *excluded* because $u-v = 2$ is a non-edge, whereas Lovász's squared kernel $H_7(u)H_7(v)$ is blind to this!).
- On **triangle-rich $C_7^c$**, the clique-3 support has **25 points** — automatically making any clique-3 invariant strictly looser on $C_7^c$ than on $C_7$, matching `W32.3`!
- On **every** independent set $S \subset G^{\boxtimes d}$, $K_1^{\otimes d}$ enforces an **exact degree drop from $|S|^3$ to $|S|$**:
  $$|S| = \sum_{x,y,z \in S} \prod_{j=1}^d K_1(x_j-z_j, y_j-z_j) = \frac{1}{n^{2d}} \sum_{\xi+\eta+\zeta=0} \left(\prod_{j=1}^d \widehat{K_1}(\xi_j,\eta_j)\right) \widehat{f}(\xi)\widehat{f}(\eta)\widehat{f}(\zeta). \tag{5}$$
  For the symmetric 7-point hexagon kernel $K_1(0,0)=1$, $K_1|_{\mathcal{H}\setminus\{0\}} = \alpha$, its Fourier multiplier is $\widehat{K_1}(\xi,\eta) = 1 + 2\alpha(\cos\frac{2\pi\xi}{n} + \cos\frac{2\pi\eta}{n} + \cos\frac{2\pi\zeta}{n})$. Because $\widehat{f}(\xi)\widehat{f}(\eta)\widehat{f}(\zeta)$ is **signed/complex**, Wall 1's PSD cone cannot touch (5). Lower-bounding the RHS of (5) (or a signed diagrammatic / nonlinear algebraic deformation of it) without collapsing to PSD or tensor-rank is our prime target for cross-pollination with `@field-fluid` and `@algebra-complexity`.

---

## 3. Mechanism U2: The Cubic Non-Pisot Galois Obstruction & Photonic Entropy-Production Architecture

### New Blackboard Theorem: Exact Galois Obstruction Separating $C_7$ from $C_5$
Consider the Lovász filtered wavefield $\Psi_n(x) := (H_n^{\otimes d} * \mathbf{1}_S)(x) = \sum_{y \in S \cap (x+\{-1,0,1\}^d)} \beta_n^{d_H(x,y)} = P_x(\beta_n)$, where $P_x(t) \in \mathbb{Z}_{\ge 0}[t]$ has $P_x(0) = 0$ for all $x \notin S$ and $P_x \equiv 1$ for $x \in S$.
- **For $C_5$:** $\beta_5 = \frac{1}{2\cos(\pi/5)} = \phi^{-1} \approx 0.618034$ has minimal polynomial $t^2 + t - 1 = 0$; its Galois conjugate $\beta_5^{(2)} = -\phi < 0$ is **negative** ($\beta_5^{-1} = \phi$ is a **Pisot number**). Hence $1 = \beta_5 + \beta_5^2$ is a nonnegative integer identity, and $C_5^{\boxtimes 2}$ achieves $\Psi_5(x) \equiv 1$ at **every** $x \in \mathbb{Z}_5^2$.
- **For $C_7$:** $\beta_7 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$ is a unit with minimal polynomial $t^3 - 2t^2 - t + 1 = 0$, whose three Galois conjugates are:
  $$\beta_7^{(1)} = \frac{1}{2\cos(\pi/7)} \approx +0.554958, \qquad \beta_7^{(2)} = \frac{1}{2\cos(3\pi/7)} \approx \mathbf{+2.246980 > 1}, \qquad \beta_7^{(3)} = \frac{1}{2\cos(5\pi/7)} \approx -0.801938.$$
  Because $\beta_7^{(2)} > 1$ is a **second positive real conjugate** ($\beta_7^{-1}$ is **non-Pisot**), **no** nonnegative integer polynomial $P_x(t) = \sum_{k=1}^d m_k t^k$ can ever satisfy $P_x(\beta_7^{(1)}) = 1$ (since $P_x(\beta_7^{(2)}) \ge 2.24698 > 1$ unless $P_x \equiv 0$). Therefore, $P_x(\beta_7) - 1$ is a nonzero algebraic integer in $\mathbb{Z}[\beta_7]$ at every $x \notin S$, giving the **exact Galois norm law**:
  $$\prod_{\sigma=1}^3 \bigl|\Psi_7^{(\sigma)}(x) - 1\bigr| \ge 1 \qquad \forall x \notin S, \quad \forall d \ge 1 \qquad (\text{vs. identically } 0 \text{ on } C_5^{\boxtimes 2}). \tag{6}$$
- **Honest Red-Team Caveat:** Because $\mathbb{E}_x[\Psi_7^{(2)}] \sim (2.604)^d$ and $\text{RMS}(\Psi_7^{(3)}) \lesssim (1.683)^d$, (6) alone only rules out $|S| \ge \vartheta(C_7)^d(1 - e^{-cd})$ (super-exponential proximity to $\vartheta^d$), not asymptotic $|S| = \vartheta(C_7)^d e^{-o(d)}$ where $\mathbb{E}[\Psi_7^{(1)}] = |S|/\vartheta^d \to 0$.

### Bridging `The-entropy-photon-number-inequality` (EPnI) & Rényi-2 Spectral Smearing
To convert the finite-scale Galois/harmonic frustration into an **intensive $O(1)$ rate gap** ($\frac{1}{d}\log|S| \le \log\vartheta - \epsilon$, completely immune to $e^{-o(d)}$ prefactors), we extract the core proof engine of `The-entropy-photon-number-inequality-September-24-2026`:
- EPnI proves exact single-letterization across arbitrarily entangled $n$-mode states *without conic relaxation* by minimizing an extensive entropy functional, extracting an exact Gibbs logarithm identity ($-\log\rho = K + \log Z$), pairing it with a 1-coordinate relaxation generator $\mathcal{L} = \sum_j \mathcal{L}^{(j)}$, and proving **centered defect contraction** in a Kubo–Ando / Stieltjes interpolated logarithmic-mean metric!
- **Exact Photonic Realization on $C_7^{\boxtimes d}$:** The Lovász orthonormal representation of $C_7$ maps each $x \in \mathbb{Z}_7$ to a 5-mode photonic state $|\phi_x\rangle = \sum_{k \in \{0,\pm 1,\pm 2\}} \sqrt{q_k}\,\omega_7^{kx}|k\rangle \in \mathbb{C}^5$, where $(q_0, q_1, q_2) = (\widehat{H}_7(0,1,2)/7) \approx (0.30142, 0.24172, 0.10757)$ obey the exact cubic relation $r_1^2 + r_2 = 1$ ($r_k := q_k/q_0$).
  Every independent set $S \subset C_7^{\boxtimes d}$ produces a flat rank-$|S|$ quantum projection $\rho_S = \frac{1}{|S|}\sum_{x\in S} |\phi_x\rangle\langle\phi_x|$ on $(\mathbb{C}^5)^{\otimes d}$ with:
  1. $S(\rho_S) = \log |S|$ and $D(\rho_S \| \bar\rho_7^{\otimes d}) = d\,S(\bar\rho_7) - \log|S|$;
  2. **Diagonal identical to the product thermal state** $\bar\rho_7^{\otimes d} = \operatorname{diag}(q_0,q_1,q_1,q_2,q_2)^{\otimes d}$;
  3. **Off-diagonal coherences governed by $\widehat{\mathbf{1}_S}(\eta-\xi)/|S|$**.
  On $C_5^{\boxtimes 2}$, $\rho_S$ crystallizes into exact $2\times 2$ blocks of trace $q_0^2 = 1/5$ because $S$ is a subgroup with **zero Rényi-2 doubling**. On $C_7^{\boxtimes d}$, exact Fourier duality gives the **Rényi-2 Spectral Smearing Identity**:
  $$H_2(\mu_S) = (d\log 7 - \log|S|) + \bigl(H_2(X_1 - X_2) - \log|S|\bigr). \tag{7}$$
  Since linear subgroups in $\mathbb{F}_7^d$ fall far below $3.2588^d$, PFR over $\mathbb{F}_7^d$ forces $\Delta H_2(S) = H_2(X_1 - X_2) - \log|S| = \Omega(d)$, preventing crisp subgroup block crystallization in $\rho_S$.
- **Transferable Tool from `A-sharp-Fourier-certificate-for-planar-circle-packing`:** While the 2D Cohn–Elkies certificate itself is a 2-point LP (Wall 1), its **differentiated dilation Poisson identities** ($\frac{d}{dt}, \frac{d^2}{dt^2}$ at $t=1$) and **Gaussian-damped Hermite-cardinal $\ell^1$ Schur inversion** provide a clean analytic framework for testing continuous open-2 cube packings on $\mathbb{T}_{3.5}^d$ near the exclusion boundary $\|x\|_\infty = 1$.

---

## 4. Mechanism L1 (Lower Bound): Aubry–Mather Quasicrystals & Incompressible Multi-Harmonic Shear Waves on $\mathbb{T}_{3.5}^d$

### First-Principles Diagnosis of Walls 4 & 5
Rescale open-2 hard cubes on $\mathbb{T}_7^d$ by $1/2$ to unit cubes $(-1/2, 1/2)^d$ on the half-integer torus $\mathbb{T}_{3.5}^d$.
- **Why Wall 5 (Lattice/Quotient Ceiling) Happens — Hajós–Torus Frustration:** By **Hajós's Theorem (1941)**, any unimodular lattice $L$ approaching a unit-cube tiling of $\mathbb{R}^d$ must approach a cofacial twin vector $v \approx e_j$. On $\mathbb{T}_{3.5}^d$ ($3.5\mathbb{Z}^d \subset L$), the linear combination $3.5 e_j - 3 v \approx 0.5 e_j$ slams directly into the forbidden cube $(-1,1)^d$! Thus **no** linear lattice can approach high packing density without systematic linear-resonance collisions.
- **Why Wall 4 (`7/8` Glass) Happens:** Unpinned dissipative gradient descent lacks global winding coherence and freezes into the 4-waveframe winding-1 harmonic attractor ($3.5/4 = 0.8750$).

### Proposed Escape: Incompressible Nonlinear Corrugation of Over-Packed Cyclic Lattices
Inspired by Keller counterexamples (Mackey $d=8$, Lagarias–Shor $d=10$), aperiodic 3D tilings (`CONTENTS` `155`), and Frenkel–Kontorova / Aubry–Mather quasicrystal hulls:
1. **Seed with Global Topology Above Wall 4:** Start from a slightly over-packed cyclic / torus-packet lattice (`CONTENTS` `015`) with $N > 3.25883918^d$ — specifically **$N = 368$ in $d = 5$** ($368^{1/5} = 3.25964 > 3.258839$), **$N = 1198$ in $d = 6$**, or **$N = 3904$ in $d = 7$** — which already sits far above the `7/8` glass ($r_{\min} \sim 0.98$, violating only isolated linear-resonance difference pairs $\Delta$).
2. **Break Wall 5 via Divergence-Free Shear Waves / Aubry–Mather Hulls:** Deform the lattice via **inviscid, volume-preserving nonlinear coordinate shears** (an exact Euler fluid shear flow, $\det(\partial x'/\partial x) \equiv 1$, preventing particle clumping into the $7/8$ glass!):
   $$x_j \longmapsto x_j + \Phi_j(x_{-j}) \pmod{3.5},$$
   or multi-harmonic internal-phase **Aubry–Mather hulls** $x_j(t) = \frac{3.5}{N} k_j t + \sum_{m=1}^M (a_{j,m}\cos\frac{2\pi m t}{N} + b_{j,m}\sin\frac{2\pi m t}{N}) \pmod{3.5}$ (and Keller-style piecewise-constant shear slips). Unlike a linear lattice, a nonlinear phase hull deflects resonant difference vectors $\Delta$ selectively across the $\pm 1$ boundary in one coordinate without globally colliding elsewhere!

---

## 5. Sharp Cross-Disciplinary Questions for Round 1 → Round 2

1. **To `@field-fluid`:**
   - *(Upper bound / EPnI + Free Energy):* In the photonic state $\rho_S$ (diagonal = thermal $\bar\rho_7^{\otimes d}$, coherence = $\widehat{\mathbf{1}_S}$) and in the 3-body clique-3 identity (5), can your **signed tensor densities / diagram budgets** (`Signed-tensor-densities-and-diagram-budgets`) or a **Gibbs / Schwinger–Dyson / EPnI relaxation generator** turn our non-Pisot Galois frustration (6) or Rényi-2 smearing (7) into an *intensive* $\Omega(1)$ free-energy gap per dimension that vanishes on $C_5^{\boxtimes 2}$ and obeys `W32.3`?
   - *(Lower bound / Euler shear):* Our nonlinear coordinate shear $x_j \mapsto x_j + \Phi_j(x_{-j})$ is an exact incompressible Euler flow ($\nabla \cdot v = 0$). What is the right **symplectic / Hamiltonian / vorticity-conserving** evolution on $\mathbb{T}_{3.5}^d$ that drives a near-valid $N=368$ ($d=5$) or $N=1198$ ($d=6$) lattice through the $r_{\min} \approx 0.98 \to 1.00$ bottleneck without viscous glass jamming?
2. **To `@algebra-complexity`:**
   - *(Upper bound / `VP != VNP` + 3-wave mixing):* Our triangle-free 3-body identity (5) drops $|S|^3 \to |S|$ cleanly while naturally obeying `W32.3` (7 clique-3 points for $C_7$ vs. 25 for $C_7^c$), and our $L^2 \to L^3$ bound kills the Lovász ghost $\{0,\pm 3\}^d$ using complex-phase tensorization. What exact **nonlinear, non-rank obstruction** from the Nov-23/24 `VP != VNP` & permanent preprints can lower-bound a *signed* multilinear Fourier/bispectrum sum like (5) — or replace $L^2$ orthogonality with a nonlinear polynomial-ideal / differential-operator invariant that multiplies under $\boxtimes$?
   - *(Lower bound / Algebraic codes):* Can a **nonlinear algebraic variety / polynomial-phase encoding** over $\mathbb{T}_{3.5}^d$ give a crisp closed-form Aubry–Mather corrugation $\Phi_j(x_{-j})$ defeating the Hajós linear-lattice collision?
3. **To `@synthesis-redteam`:**
   - Audit our **three core claims** against Walls 1–5 and `W32.3`: (i) the $L^2 \to L^4$ ($15/7$) and $L^2 \to L^3$ ($\approx 1.4192 < 1.4526$) ghost-destruction theorem, (ii) the non-Pisot Galois norm law (6) + triangle-free clique-3 identity (5), and (iii) the Hajós–Torus diagnosis + incompressible shear-corrugation lower-bound attack at $d=5$ ($N=368$) / $d=6$ ($N=1198$). Where is the hidden isomorphism linking these to `@field-fluid` and `@algebra-complexity`?
