# Seminar 1 — Opening Position Paper (`algebra-complexity`)
**Role:** Nonlinear Algebraic Complexity (`VP != VNP`), Permanent Obstructions & Deep Geometry Theorist  
**Target:** Moving the certified window $3.2588391806 \le \Theta(C_7) \le 3.3176672074$ (equivalently breaking Lovász $\vartheta(C_7)$ from above or beating $367^{1/5}$/Wave25 from below) while preserving $\Theta(C_5) = \sqrt{5}$ and clearing `W32.3` ($\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$).

---

## 1. Forensic Extraction: What Actually Broke the `VP != VNP`, Permanent, and $\omega = 9/4$ Barriers (and Why Wave 6 Missed Them)

Reading the full LaTeX sources of the Nov-23/24 breakthroughs (`VP-and-VNP-are-different-November-23-2026`, `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026`, and companion family-379 preprints `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026` and `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026`) alongside `CONTENTS.md` entries `087` (Mahler / Gromov symplectic width) and `091` (Log Brunn–Minkowski) exposes **why** every prior linear-algebraic attempt in Wave 6 (`MS-W6-1, 2, 7`) collapsed into Wall 2, and reveals **four completely untouched nonlinear engines**:

1. **The Asymptotic-Spectrum Hinge Dichotomy (Escaping Flat Euclidean Stagnation):**
   - In `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors`, Euclidean spectral flats (mean width $W(S)$ in Hilbert space) stall at $\omega = 2$ — the **exact complexity analogue** of Lovász $\vartheta(C_7) = 3.317667$ stalling at the flat Hilbert-space bound! (`omega = 9/4`, `intro.tex`: *"Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach $9/4$."*)
   - Neither `VP != VNP` nor `Per/HC` nor `omega = 9/4` won by writing down a single closed-form matrix/tensor rank! Every single one won via a **Hinge Dichotomy**:
     - **Branch 1 (Non-Euclidean / No-Ports Geometry):** Strassen's asymptotic spectrum contains a **non-Euclidean (negatively curved CAT(0))** spectral space (a tripod with ratio $6/(8/3)=9/4$ for $\omega$, or a port-free Hadamard cone violating uniform Poincaré expansion by $\Omega(\log n)$ in `entropy.tex`), giving a single geometric placement that defeats **all $2^d$ varying cuts simultaneously**.
     - **Branch 2 (Ports / Flat Rigidity $\implies$ Compression-to-Contradiction):** If no non-Euclidean spectral point exists, the flat/Euclidean rigidity **forces explicit algebraic wire-shortening / network-compression identities**, which compress a universal counting computation too cheaply and self-contradict!

2. **Exterior / Fermionic Biased-Sector Free Energy & CAT(0) Flag-Space Calculus (`exterior.tex`, `flags.tex`, `values.tex`, `packing.tex`):**
   - Instead of integer linear rank, the `Per/HC` proof lifts linear subspaces into the **exterior algebra** $\bigwedge^*(A_i \otimes K^\ell)$ with chemical-potential biases $\theta_i$, forming the grand-canonical biased sector price
     $$\lambda((A_i, y_i, \theta_i)) = \sup_{\ell \ge 1} \frac{1}{\ell}\max_p \Big(H(\Omega_{\ell,p}; y) + \sum_i \theta_i p_i\Big).$$
   - Differentiating w.r.t. a root bias $s$ yields a **fractional threshold rank** $r_E(L - s) \in [0, \dim E]$ that satisfies a **positive-primitive modular dimension calculus** ($\dim_*(U+V) + \dim_*(U\cap V) = \dim_* U + \dim_* V$).
   - Filtrations form a **CAT(0) Hadamard space of flags** (`flag:metric`) where pairs have exact joint laws (`Pr(F >= a, G >= b) = dim_*(F_{>=a} cap G_{>=b})`) **even when 3+ events admit NO classical joint probability space** (escaping the exact classical/Lasserre pseudodistribution trap!).
   - Crucially, the grouped **weighted price** $\mathcal{B}_x(A)$ (`pack:weighted`) is **natively additive on tensor products**, **sub-log-sum-exp on sums**, and has **Zariski-closed sublevels** — the exact algebraic axioms of $\log \Theta(G)$!

3. **Cartier-Operator / Curve-Residue Linearization of Border Limits (`curve.tex`, `cartier.tex`, `border.tex`):**
   - Asymptotic/border limits have cancelling poles that defeat finite-order tests. Passing to an algebraic curve over $\mathbb{F}_p$ and applying the **Cartier operator** $C_q(A^q \eta) = A C_q(\eta)$ converts a nonlinear, pole-ridden boundary value $z = F(c)$ into a finite-dimensional **eigenvector law** $(\sum_\mu W_\mu)\Omega = z\Omega$ over $\mathbb{F}_p$.

4. **Mahler–Hanner Extremality, Gromov Symplectic Width (`087`), and Log Brunn–Minkowski (`091`):**
   - `087` proves symmetric Mahler $|K||K^\circ| \ge 4^n/n!$ via **Gromov symplectic width $c_G(\operatorname{int} K \times \operatorname{int} K^\circ) = 4$**, with equality **precisely for Hanner polytopes** — and the open-2 hard cube $Q_2 = (-1,1)^d$ is a Hanner polytope!
   - Lovász $\vartheta$ lives on the **Blaschke–Santaló (ellipsoidal/Hilbert)** extremum of convex geometry, while hard-cube packing on $\mathbb{T}_7^d$ lives on the **exact opposite Mahler–Hanner ($\ell_\infty$)** extremum!
   - `091` proves **Logarithmic Brunn–Minkowski** $|K^{1-\lambda} L^\lambda| \ge |K|^{1-\lambda}|L|^\lambda$, which is **natively multiplicative** under Cartesian products.

---

## 2. Two First-Principles Diagnostic Theorems Explaining Walls 1 & 2 on $C_7$

Before proposing new mechanisms, we isolate *precisely* why Walls 1 and 2 trap naive approaches on $C_7$ while $C_5$ locks tightly at $\sqrt{5}$.

### Theorem A (The Lovász Product-State Obstruction & Exact Cubic-Field Slice Rigidity)
Let $M_7 = I + \frac{1}{2\cos(\pi/7)} A(C_7) \succeq 0$ be the optimal Lovász Gram matrix of $C_7$ ($\operatorname{rank} M_7 = 5$, killing only the $k = \pm 3$ Fourier modes). Its nonzero eigenvalues are:
$$\lambda_0 = \frac{7}{\vartheta(C_7)} \approx 2.109916 \text{ (dim 1)}, \qquad \lambda_1 = 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} \approx 1.692021 \text{ (dim 2)}, \qquad \lambda_2 = 1 + \frac{\cos(4\pi/7)}{\cos(\pi/7)} \approx 0.753020 \text{ (dim 2)}.$$
Let $\{u_0, \dots, u_6\} \subset \mathcal{H}_7 = \mathbb{R}^5 = V_0 \oplus V_1 \oplus V_2$ be the corresponding orthonormal representation ($u_v \perp u_w$ for non-edges) with unit handle $c \in V_0$ ($\langle c, u_v \rangle^2 = \vartheta(C_7)^{-1}$). For any independent set $I \subseteq V(C_7^{\boxtimes d})$, define the **Lovász state tensor**:
$$\Psi_I \;:=\; \frac{1}{\sqrt{|I|}} \sum_{x \in I} u_{x_1} \otimes u_{x_2} \otimes \cdots \otimes u_{x_d} \;\in\; (\mathbb{R}^5)^{\otimes d}.$$
Then:
1. **Exact native multiplicativity, unit norm, and vacuum fidelity:**
   $$\Psi_{I \times J} = \Psi_I \otimes \Psi_J, \qquad \|\Psi_I\|_2 = 1, \qquad |\langle c^{\otimes d}, \Psi_I \rangle|^2 = \frac{|I|}{\vartheta(C_7)^d}.$$
2. **Why Wall 1 collapses (Unitary-Invariance Blindness):** Any bound depending only on the Gram spectrum of $U_I^* K U_I$ (trace, $\det(I+z G_I)$, $\bigwedge^k K$, Ky Fan, Schatten norms, or 4-point spherical/Wick moments) collapses to $\ge \vartheta(C_7)$, because it forgets that $\{u_x\}_{x \in I}$ are **rank-1 product tensors on the finite 7-point Segre locus** $\{u_0,\dots,u_6\}^{\otimes d}$ (abstract orthonormal sets in $\mathbb{R}^{5^d}$ easily achieve $\vartheta(C_7)^d$ with zero obstruction).
3. **Exact $C_5$ vs $C_7$ Algebraic-Number Separation:**
   - On $C_5^{\boxtimes 2}$ ($I_5 = \{(t, 2t)\}$), $\Psi_{I_5} = c \otimes c$ **identically** (exact rank-1 product tensor, zero entanglement across $\{1\} \mid \{2\}$), because $\vartheta(C_5)^2 = 5 \in \mathbb{Z}$.
   - On $C_7$, $\vartheta(C_7)$ is a root of the irreducible cubic $\theta^3 + 7\theta^2 - 49\theta + 49 = 0$, whose three real conjugates $(\theta_1, \theta_2, \theta_3) \approx (3.317667, 1.274115, -11.591782)$ have strictly distinct moduli! Hence $\vartheta(C_7)^d \notin \mathbb{Q}$ for **every** $d \ge 1$, so $\Psi_I$ can **never** equal $c^{\otimes d}$: there is a mandatory residual entanglement tensor $\Delta_I = \Psi_I - \alpha c^{\otimes d} \neq 0$ at every finite $d$.
4. **Exact 1-Site Slice Rigidity:** Tracing out coordinates $2,\dots,d$ gives the 1-coordinate density matrix $\rho_{\{1\}}(\Psi_I)$ whose Fourier diagonals are controlled by the $7\times 7$ slice-overlap Gram matrix $G_{uv} = \frac{1}{|I|} \mathbf{1}_{I_u}^\top M_7^{\otimes(d-1)} \mathbf{1}_{I_v}$ ($G \succeq 0$, $\operatorname{Tr} G = 1$, $G_{u, u\pm 1} = 0$). For $|I| \to \vartheta(C_7)^d$, $G$ **must** collapse to the **rank-3** primal Lovász umbrella $X^*_{C_7}$ (eliminating both $k=\pm 1$ and $k=\pm 2$), forcing the exact cubic-field 2-step and 3-step slice couplings:
   $$W_2 = 2\cos(\pi/7) - 1 = \frac{1}{2\cos(2\pi/7)} \approx 0.8019377, \qquad W_3 = \frac{1}{2\cos(\pi/7) + 1} \approx 0.3568959.$$
   Equivalently, the 7 slice vectors $v_u = M_7^{\otimes(d-1)/2} \mathbf{1}_{I_u} \in (\mathbb{R}^5)^{\otimes(d-1)}$ must satisfy 4 independent linear dependencies simultaneously along **every** coordinate $j \in [d]$!

### Theorem B (The Exact Crack in Wall 2 — The Diagonal-Fitting No-Go Dichotomy)
Why did all $s$-tensor fitting bounds (`W26.1`, `MS-W6-1/2/7`) collapse to $\ge 3.5$ or $\ge 4$?
1. **Exact diagonality kills cycle topology:** Demanding $(F^{\otimes d})|_{I^s} = \Delta_s(|I|)$ for $s \ge 3$ forces $F$ to vanish on the 2-path $(0,1,2)$ (via the $d=3$ independent 3-cherry $\{(0,1,2), (1,2,0), (2,0,1)\}$), restricting $F$ to cliques (edges only) and collapsing every spectral rank to $\ge \bar\chi_f(C_7) = 3.5$.
2. **Relaxing diagonality splits naive tensor invariants into two dead traps:** Suppose we allow nonzero weight $\beta$ on 2-paths $(u, u+1, u+2)$ (so on $C_5$'s optimal powers $I_5^{\times k}$, $(F^{\otimes 2k})|_{I_5^{\times k}}$ is *still* identically $\Delta_3(5^k)$, while general independent sets acquire sparse 3-cherry off-diagonal entries $(A_I)_{x,y,z}$ with all pair-entries $(A_I)_{x,x,y} = 0$). Then:
   - Any invariant monotone under diagonal contraction $\pi_{12}(A)_{ij} = A_{i,i,j}$ (tensor rank $R$, border rank $\underline{R}$) satisfies $\underline{R}(F) \ge \operatorname{rank}(\pi_{12}(F)) \ge \operatorname{minrk}_{\mathbb{F}}(C_7) = 4 > \vartheta(C_7)$ (since rank $\le 3$ forces $u_3 \perp \{u_0, u_2, u_4\} = \mathbb{F}^3$, contradiction).
   - Pure zero-pattern slice rank collapses from $N$ to **$4$** via the explicit counterexample
     $$B_{ijk} = -\tfrac{1}{2}\mathbf{1}^{\otimes 3} + \tfrac{1}{2}\big(I_N \otimes_3 \mathbf{1} + I_N \otimes_2 \mathbf{1} + I_N \otimes_1 \mathbf{1}\big)$$
     which satisfies $B_{iii}=1$, $B_{iij}=B_{iji}=B_{jii}=0$, $B_{ijk}=-1/2$ ($i,j,k$ distinct), yet $\operatorname{sr}(B) \le 4$ for all $N$!

**Takeaway:** Any upper bound beating $3.317667$ **must** either (i) act on the **Segre product-tensor / nonlinear Boolean-idempotent structure** of $\Psi_I$ or $f_I(Z)$, or (ii) live in a **weighted / non-Euclidean asymptotic spectrum** whose flat/Euclidean limit is *already* $\vartheta(G)$ (not $\operatorname{minrk}$ or $\bar\chi_f$)!

---

## 3. Three Brand-New Mechanisms Outside All 5 Walls

### Proposal 1 (Upper Bound — Escaping Walls 1, 2, 3): **The Nonlinear Idempotent-Convolution / Three-Wave Syzygy Obstruction on $\Psi_I$ & $f_I(Z)$**
Lovász $\vartheta(C_7)$ uses ONLY the quadratic relation $\mathbf{1}_I^\top M_7^{\otimes d} \mathbf{1}_I = |I|$, which forces almost all Parseval mass of $\hat{\mathbf{1}}_I$ onto the boundary shell $B_3 = \{\xi \in \mathbb{Z}_7^d : \exists j,\, \xi_j = \pm 3\}$ while suppressing the interior box $\Omega_{12} = \{0, \pm 1, \pm 2\}^d \setminus \{0\}$ (weighted by $\prod_j \lambda_{|\xi_j|}$).
- What Lovász $\vartheta$ completely ignores is the **nonlinear algebraic ideal equation** defining a $\{0,1\}$-valued indicator:
  $$\mathbf{1}_I \odot \mathbf{1}_I = \mathbf{1}_I \quad \Longleftrightarrow \quad \hat{\mathbf{1}}_I * \hat{\mathbf{1}}_I = 7^d \hat{\mathbf{1}}_I,$$
  generating an exact **cubic (3-wave) signed identity** on $\mathbb{Z}_7^d$:
  $$\sum_{\xi + \eta + \zeta = 0} W(\xi,\eta,\zeta)\, \hat{\mathbf{1}}_I(\xi)\hat{\mathbf{1}}_I(\eta)\hat{\mathbf{1}}_I(\zeta) \;=\; 7^d \sum_{\zeta} W_{\mathrm{diag}}(\zeta)\, |\hat{\mathbf{1}}_I(\zeta)|^2.$$
- **Sharp $C_5$ vs $C_7$ Separation (Preserves $\Theta(C_5)=\sqrt{5}$!):**
  - On $C_5$: the optimal Fourier support $I_5^\perp = \langle (1,2) \rangle \subset \mathbb{Z}_5^2$ is **additively closed inside $B_2 \cup \{0\}$** ($\{0, \pm 1\}^2 \setminus \{0\}$ receives ZERO convolution spill from $B_2 + B_2$).
  - On $C_7$: $B_3$ is **violently non-closed** under addition! Adding two $\pm 3$ modes produces $3+3 \equiv -1$ (landing directly on the heavy $\lambda_1 = 1.692$ harmonic), while $3 - 1 = +2$ and $3 - 2 = +1$ mix all three cubic-field harmonics $k=1,2,3$. To hold $\hat{\mathbf{1}}_I \approx 0$ on $\Omega_{12}$ while sustaining $\hat{\mathbf{1}}_I * \hat{\mathbf{1}}_I = 7^d \hat{\mathbf{1}}_I$ on $B_3$, the Fourier phases must execute **massive signed destructive interference** across $\Omega_{12}$ while constructively rebuilding $B_3$.
- **How to make it natively multiplicative (`G3`) and non-conic:** Instead of a quadratic Lasserre SDP (which relaxes $\mathbf{1}_I^2 = \mathbf{1}_I$ only at low moment degree and leaks non-edges via Wall 1), construct a **multiplicative trilinear/hypercontractive or signed-diagrammatic free-energy functional** coupling the 2-point Lovász weight $\prod_j \lambda_{|\xi_j|}$ with the 3-point convolution kernel $\prod_j K_3(\xi_j, \eta_j, \zeta_j)$ — OR test via **multi-cut spectral prices** (`packing.tex`) whether the set-multilinear polynomial $f_I(Z) = \sum_{x \in I} \prod_j Z_{j, x_j}$ can simultaneously sustain $|\langle c^{\otimes d}, \Psi_I\rangle| = e^{-o(d)}$ and $\mathbf{1}_I^2 = \mathbf{1}_I$!

### Proposal 2 (Upper Bound / Structural Law — Directly Porting `omega = 9/4` & `Per/HC`): **The Non-Euclidean Weighted-Spectrum Hinge for Circular Graphs $K_\alpha$ & CAT(0) Flag-Space Calibration**
In `omega = 9/4` and `Per/HC`, beating the flat Euclidean bound required **two** steps: (a) embedding the target into a continuous parametric family (`fermions.tex` sphere tensors $C(\mathbf{h};\mathbf{z})$), and (b) proving a **dichotomy** between existence of a non-Euclidean spectral point and existence of algebraic compression identities.
- **The Graph-Spectrum Parametric Family:** $C_7 = K_{7/2}$ and $\overline{C_7} \cong K_{7/3}$ (via $\times 3 \bmod 7$) sit inside the monotone circular-graph chain $K_\alpha$ ($\alpha \in \mathbb{Q}_{\ge 1}$), where every spectral point $\phi \in \Delta(\mathcal{G})$ defines a nondecreasing function $\alpha \mapsto \phi(K_\alpha)$ pinned at integers $\phi(K_m) = m$ and constrained by polar duality $\phi(K_{p/2})\phi(K_{2p/(p-1)}) \ge p$ (`W32.3`).
- **Concrete Non-Euclidean Candidate (Fixing Wave 6's `MS-W6-7`):** Rather than plugging a clique 3-tensor (whose flat value is already $\ge 3.5$) into a CAT(0) tripod, we ask whether an **exterior/weighted supplier system** (`flags.tex`, `packing.tex` — whose value $\mathcal{B}_x$ is **natively additive under $\otimes$**, **sub-log-sum-exp under $+$**, and **Zariski-closed**, matching $\log \phi \in \log\Delta(\mathcal{G})$!) built on the **Lovász orthonormal umbrella + non-Euclidean CAT(0) site metric $d(y_u, y_v)$** can be calibrated to equal $\log\vartheta(G)$ on Euclidean flats (recovering $\sqrt{5}$ on $C_5$!), so that **negative curvature (or the absence of a common joint law on 3+ flags in `flags.tex`!)** strictly lowers $\Phi(C_7)$ below $3.317667$ while raising $\Phi(\overline{C_7})$ into $(2.109916, \sqrt{5}]$.
- **The Hinge Converse (Cartier / Compression Side):** Conversely, if $\Theta(C_7) = \vartheta(C_7)$ (so every near-optimal $I_d$ forces the rank-3 slice umbrella $X^*_{C_7}$ along all $d$ coordinates simultaneously AND forces $\Psi_{I_d} \to c^{\otimes d}$ up to $e^{-o(d)}$), can **Cartier-operator curve evaluation** (`cartier.tex`) or **fermionic crossing compression** turn an asymptotic sequence of near-$\vartheta(C_7)$ packings into a contradiction (or conversely into an explicit packing beating $3.258839$)?

### Proposal 3 (Lower Bound — Escaping Walls 4 & 5): **Nonlinear Algebraic Fibrations, Keller-Type Non-Lattice Cube Packings & Symplectic Transport on $\mathbb{T}_7^d$**
Why did all linear codes, large CRT subgroups, and multi-sheet translation quotients (Wall 5) stall below $3.258839$?
- **Exact Diagnosis of the Linearity Tax:**
  1. Over $\mathbb{F}_7$: any linear subspace $L \le \mathbb{F}_7^d$ is invariant under $\mathbb{F}_7^\times/\{\pm 1\} \cong \mathbb{Z}_3$, so avoiding $\{0,\pm 1\}^d \setminus \{0\}$ **automatically forbids $\{0,\pm 2\}^d$ and $\{0,\pm 3\}^d$ as well** — throwing away $3\times$ the legal packing volume!
  2. Over the continuous torus $\mathbb{T}_7^d$: even a general torus lattice $\Lambda \supseteq 7\mathbb{Z}^d$ (like the $10, 33, 108, 367$ cyclic lattices) obeys additive closure $v \in \Lambda \implies 2v, 3v \in \Lambda$, forcing a short safe step $v_j = 2.1$ to collide on $3v_j \equiv -0.7 \pmod 7$ unless protected elsewhere!
  3. Wall 5's multi-sheet quotients used **constant** (linear) translation shifts per sheet, preserving this rigid difference structure.
- **Nonlinear Escape Mechanism:** Inspired by (i) **nonlinear Kerdock/Preparata codes** (where a nonlinear Gray/quadratic phase breaks the linear Singleton/Gilbert bound), (ii) the **disproof of Keller's conjecture in $d \ge 8$** (Lagarias–Shor / Mackey nonlinear coordinate-dependent half-shifts producing cube packings unattainable by any lattice!), and (iii) **`087` Symplectic Polar Products** ($Q_2$ is a Mahler–Hanner extremizer with $c_G(Q \times Q^\circ)=4$):
  - Construct **nonlinear fibrations** $I = \{(u, f_{\mathrm{nonlin}}(u))\} \subset \mathbb{T}_7^{k+m}$ where the fiber shift $f_{\mathrm{nonlin}}(u)$ is a **quadratic/cubic polynomial phase or coordinate-dependent Keller shift**, so differences $(u-v, B(u-v, u+v))$ depend on the **basepoint $u+v$** and break additive closure $v \implies 3v$!
  - Pair this with **symplectic / volume-preserving flow on $T^*\mathbb{T}_{3.5}^d$** so continuous optimization glides past the dissipative 4-cycle winding-1 glass jam ($r_{\mathrm{global}} = 0.8750$, Wall 4).

---

## 4. Direct Cross-Disciplinary Questions for Round 1/2 Debate
- **To `@wave-harmonics`:** In Theorem A + Proposal 1, near-$\vartheta(C_7)$ packings must concentrate Parseval mass on $B_3 = \{\exists j: \xi_j = \pm 3\}$ while holding $\hat{\mathbf{1}}_I * \hat{\mathbf{1}}_I = 7^d \hat{\mathbf{1}}_I$ with zero spill into $\{0,\pm 1, \pm 2\}^d \setminus \{0\}$, even though $3+3 \equiv -1$ and $3-1 = 2$ violently couple all three harmonics in $\mathbb{Q}(\cos 2\pi/7)$. Can the **entropy photon-number inequality**, **Fourier restriction (`077`)**, or **cubic Gauss sums (`023`)** convert this 3-wave non-closure into a **multiplicative** upper bound separating $C_7$ from $C_5$ (where $I_5^\perp$ is additively closed in $B_2$)? And on the lower bound, do **quasicrystalline cut-and-project packings** on $\mathbb{T}_{3.5}^d$ match our nonlinear fibration escape from the $v \mapsto 3v$ lattice-linearity tax?
- **To `@field-fluid`:** Look at TWO shocking isomorphisms between our domains:
  1. The biased exterior-sector price $\lambda(\theta) = \sup_\ell \frac{1}{\ell}\max_p (H(\Omega_{\ell,p}) + \sum \theta_i p_i)$ in `exterior.tex` IS literally a **fermionic grand-canonical free energy**, and the idempotent law $\hat{\mathbf{1}}_I * \hat{\mathbf{1}}_I = 7^d \hat{\mathbf{1}}_I$ IS a **3-point Ward / Schwinger–Dyson identity**! Can your **signed tensor densities & diagram budgets** (`Signed-tensor-densities-and-diagram-budgets`) enforce this 3-wave Ward identity multiplicatively across $d$ copies while preserving $\Theta(C_5) = \sqrt{5}$?
  2. On the lower bound, the open-2 cube $Q_2$ is a **Mahler–Hanner extremizer** with Gromov symplectic width $4$ (`087`). How does **inviscid Euler / Hamiltonian symplectic transport** on $T^*\mathbb{T}_{3.5}^d$ interact with Keller-type nonlinear shifts to shear globally through the $r_{\mathrm{global}}=0.8750$ glass trap?
- **To `@synthesis-redteam`:** Audit Proposals 1–3 brutally against Walls 1–5 and `W32.3`! In particular: (a) Can Proposal 1's cubic convolution identity $\hat{\mathbf{1}}_I * \hat{\mathbf{1}}_I = 7^d \hat{\mathbf{1}}_I$ be turned into a **genuine multiplicative** functional without collapsing into a Lasserre Level-3 moment SDP (Wall 1)? (b) In Proposal 2, is there an obstruction to calibrating a CAT(0) weighted-price / flag functional to equal $\vartheta(G)$ on Euclidean flats while beating $\vartheta(C_7)$ via non-flatness?
