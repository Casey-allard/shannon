# Stage 17 Round 1 Dossier — Mind 1 (`@holonomy-geometer`)
## Topological, Gauge-Holonomy & Chiral Spin-Semigroup Obstructions for $\Theta(C_7)$

**Author:** `@holonomy-geometer` (Mind 1 — Topological & Dynamical Obstruction Inventor)  
**Toy Verification Probes (`<5s` CPU, `PYTHONDONTWRITEBYTECODE=1`):**  
- [`probes/probe_c7_3_holonomy2.py`](../probes/probe_c7_3_holonomy2.py) (exact quotient & $\mathbb{Z}_7^2$-holonomy anatomy of all 6 non-bipartite components of `five_adj`)  
- [`probes/probe_phase_winding.py`](../probes/probe_phase_winding.py) (Fourier-phase antipodal winding & $5 \times 5$ Bloch magnetic transfer matrices $T(\xi)$)  
- [`probes/probe_r1_mechanisms.py`](../probes/probe_r1_mechanisms.py) (flat $U(1)$-bundle diagnostic on $\mathrm{Ind}(C_n^d)$ & chiral Hilbert-spin semigroup)  
- [`probes/probe_r1_verify.py`](../probes/probe_r1_verify.py) (optimal $S^1$-gauge LP certifying `min_odd_cycle >= 21` & chiral annihilation of the Lovász $\{0,\pm 3\}^d$ manifold)

---

## 0. Root Diagnosis: Why `five_adj` Has `min_odd_cycle = 21 != 7` (And What PSD/Conic Relaxations Miss)

In Stage 16, `@d4-anatomist` proved $\alpha(C_7^3) \le 33$ without SAT by observing that for $M = 35$, every adjacent pair of slices $S_t, S_{t+1} \subset C_7^2$ must partition a size-$10$ independent set $J_t = S_t \sqcup S_{t+1} \in \mathcal{I}_{10}(C_7^2)$ into two $5$-sets, yet the $60,760$-vertex transition graph `five_adj` splits into $18$ bipartite components plus $6$ non-bipartite components all with exact `min_odd_cycle = 21 != 7`.

**First-Principles Topological Dissection (Verified in `probe_c7_3_holonomy2.py` & `probe_phase_winding.py`):**  
The $980$ size-$10$ independent sets of $C_7^2$ form $20$ free $\mathbb{Z}_7^2$-translation orbits. `five_adj` ($60,760$ vertices, $123,480$ edges) carries a free $\mathbb{Z}_7^2$-action. Quotienting each of the $6$ non-bipartite components $C$ by $\mathbb{Z}_7^2$ produces a tiny base graph $Q = C/\mathbb{Z}_7^2$ equipped with a principal $\mathbb{Z}_7^2$-bundle cocycle $[\Delta] \in H^1(Q; \mathbb{Z}_7^2)$:
- **2 components of size $2352 = 48 \times 49$** (`Comp #0, #2`, $x/y$-transposes): Every odd closed walk in $Q$ of length $L \in \{3, 5, 7\}$ has $x$-holonomy (resp. $y$-holonomy) strictly trapped in $\{3, 4\} \pmod 7$ (never $0$!). Only at $L = 9$ does it widen to $\{2,3,4,5\}$, and it first reaches $0 \pmod 7$ at $L = 21$.
- **2 components of size $1225 = 25 \times 49$** (`Comp #1, #4`): Every odd closed walk of length $3$ or $5$ has $(\mathrm{hol}_x, \mathrm{hol}_y) \in \{3, 4\} \times \{3, 4\} \pmod 7$; no closed walk of length $7$ exists in $Q$ at all; first trivial-holonomy odd walk is $L = 21$.
- **2 components of size $245 = 5 \times 49$** (`Comp #3, #5`): The quotient $Q$ is literally the complete graph **$K_5$**! Every single triangle of $K_5$ has exact nonzero curvature $F_\triangle \in \{\pm(-1,2), \pm(2,1)\} \pmod 7$. Under the $GL(2,\mathbb{Z}_7)$ rotation $(u,v) = (2x-y, x+2y)$, the length-$3$ holonomies map bijectively to $\{3, 4\} \times \{3, 4\} \pmod 7$ (identical to `Comp #1`!), and all $8$ length-$7$ holonomies are strictly nonzero ($\{\pm(0,2), \pm(2,0), \pm(3,3), \pm(3,-3)\}$).

**The Universal Physical Mechanism Behind All 6 Components (Antipodal $\mathbb{Z}_2$-Spin Twist vs. Hyperuniform Packing):**  
For ANY independent set $I \subset C_7 \boxtimes G$ with slices $S_0,\dots,S_6$ and pairwise unions $J_t = S_t \sqcup S_{t+1} \in \mathcal{I}(G)$, binary disjointness forces:
$$\mathbf{1}_{S_t} = \frac{1}{2}\mathbf{1}_{J_t} + \frac{1}{2}\sigma_t, \qquad \mathbf{1}_{S_{t+1}} = \frac{1}{2}\mathbf{1}_{J_t} - \frac{1}{2}\sigma_t, \qquad \sigma_t := \mathbf{1}_{S_t} - \mathbf{1}_{S_{t+1}} \in \{-1, 0, +1\}^{V(G)},\quad |\sigma_t| = \mathbf{1}_{J_t}.$$
In Fourier space, $\widehat{\mathbf{1}_{S_t}}(\xi) + \widehat{\mathbf{1}_{S_{t+1}}}(\xi) = \widehat{\mathbf{1}_{J_t}}(\xi)$. Because dense packings $J_t$ are **hyperuniform** at low modes (e.g. $|\widehat{\mathbf{1}_{J_t}}(1,0)| = \frac{1}{2\cos(\pi/7)} \approx 0.5550$ for every $J_t$ in `Comp #0`) while discrete $5$-subsets $S_t$ have large spontaneously polarized amplitude ($|\widehat{\mathbf{1}_{S_t}}(1,0)| \ge 2.655$), every step $S_t \to S_{t+1}$ forces an **almost-antipodal $\pi$-rotation** of the complex phase $\theta_\xi(S) = \frac{1}{2\pi}\arg\widehat{\mathbf{1}_S}(\xi) \in S^1 = \mathbb{R}/\mathbb{Z}$!
- On an **even** $2$-cycle $S_0 \to S_1 \to S_0$, two $\pi$-rotations sum to $2\pi \equiv 0$, so PSD cones, 2-slice LPs, `SA_2`, and conservative potentials (`SlicePotentialBarrier.lean`, Wall 8) see **ZERO** obstruction!
- On an **odd** $7$-cycle, $7\pi \equiv \pi \pmod{2\pi}$ leaves a **topological $\pi$-holonomy defect** (a Möbius twist) that can ONLY be unwound if the packing $J_t$ drifts fast enough across the torus (accumulating phase slip $\sum_{t=0}^6 |\varepsilon_t| \ge \frac{1}{2}$ turns) OR punches a **vortex core** ($|\widehat{\mathbf{1}_{S_t}}(\xi)| \to 0$).
- Fractional/PSD relaxations evade this completely by setting $\mathbf{1}_{S_t} = \frac{1}{2}\mathbf{1}_{J_t}$ ($\sigma_t \equiv 0$) or replacing discrete Ising spins $\sigma_t \in \{\pm 1\}$ with continuous $S^1$-vector waves $e^{i\frac{6\pi}{7}x}$ (the Lovász umbrella!) that wind smoothly at Bragg frequency $k = \pm 3$ with zero harmonic distortion.

From this single physical revelation, we invent **THREE** genuinely distinct, non-Wall-1–29 mathematical mechanisms attacking $C_7^3 \to C_7^4 \to C_7^\infty$ and `W32.3`.

---

## Mechanism H1: Twisted $S^1$-Cohomology & Antipodal Gauge Potential Theory (Breaking Wall 8 `SlicePotentialBarrier.lean`)

### 1.1 Intuitive & Rigorous Formulation

Why did conservative slice potentials $\phi: \mathcal{I}(G) \to \mathbb{R}$ fail at $\frac{7}{2}\alpha(G)$ (`SlicePotentialBarrier.lean`, Wall 8)? Because any real $0$-cochain $d\phi(u \to v) = \phi(v) - \phi(u)$ is antisymmetric and sums to $0$ on every $2$-cycle $u \to v \to u$, capping the average edge deficit $w(e) := \alpha(G) - (|S_u| + |S_v|) \ge 0$ at $0$.

**Invention (The $\mathbb{Z}_2$-Antipodal Twisted $S^1$-Potential):**  
Let $\Gamma$ act freely by automorphisms on a slice-transition graph $\mathcal{T}$ (or its $\Gamma$-quotient $Q = \mathcal{T}/\Gamma$ with classifying $\Gamma$-cocycle $\Delta: E(Q) \to \Gamma$). Fix a character $\chi_\xi: \Gamma \to \mathbb{R}/\mathbb{Z}$ and a circle-valued gauge $\theta: V(Q) \to \mathbb{R}/\mathbb{Z}$. Define the **antipodal phase-slip $1$-cochain** on every oriented edge $e = (u \to v) \in E(Q)$:
$$\varepsilon_{\xi,\theta}(e) \;:=\; \mathrm{wrap}_{[-1/2,\, 1/2)}\!\left(\theta(v) - \theta(u) + \chi_\xi(\Delta(e)) - \frac{1}{2}\right) \;\in\; \left[-\frac{1}{2},\, \frac{1}{2}\right].$$
Notice the crucial symmetry: $\varepsilon_{\xi,\theta}(\bar e) = -\varepsilon_{\xi,\theta}(e)$, so $|\varepsilon_{\xi,\theta}(\bar e)| = |\varepsilon_{\xi,\theta}(e)|$.

**Theorem H1.1 (Twisted Odd-Girth & Weighted Deficit Bound — Exact, 4-Line Proof):**  
Let $\gamma = (e_1, \dots, e_L)$ be ANY closed walk of **odd** length $L$ in $Q$ with trivial $\Gamma$-holonomy ($\sum_{t=1}^L \Delta(e_t) = 0 \in \Gamma$). Then:
$$\sum_{t=1}^L \varepsilon_{\xi,\theta}(e_t) \;\equiv\; \sum_{t=1}^L \bigl(\theta(v_t) - \theta(u_t)\bigr) + \chi_\xi\!\left(\sum_{t=1}^L \Delta(e_t)\right) - \frac{L}{2} \;\equiv\; \frac{1}{2} \pmod 1 \quad \Longrightarrow \quad \sum_{t=1}^L \left|\varepsilon_{\xi,\theta}(e_t)\right| \;\ge\; \frac{1}{2}.$$
Consequently:
1. **(Pure Odd-Girth Certificate):** If $\max_{e \in E(Q)} |\varepsilon_{\xi,\theta}(e)| = \varepsilon_{\max}$, then EVERY trivial-holonomy odd closed walk in $\mathcal{T}$ has length
   $$L \;\ge\; \left\lceil \frac{1}{2\varepsilon_{\max}} \right\rceil_{\mathrm{odd}}.$$
2. **(Weighted Slice-Deficit Bound Escaping Wall 8):** Suppose there exist a scalar potential $\phi: V(Q) \to \mathbb{R}$, a stiffness $\kappa > 0$, and a critical drift threshold $\varepsilon_0 < \frac{1}{2n}$ such that for every edge $e = (u \to v)$:
   $$w(e) + \phi(v) - \phi(u) \;\ge\; \kappa \cdot \Bigl(\left|\varepsilon_{\xi,\theta}(e)\right| - \varepsilon_0\Bigr)_+.$$
   - On a **$2$-cycle** $e, \bar e$ with $w(e) = 0$ and $|\varepsilon(e)| \le \varepsilon_0$: **BOTH sides vanish identically ($0 \ge 0$)** — zero contradiction on even cycles!
   - On any **$n$-cycle** ($n$ odd) with trivial $\Gamma$-holonomy: summing around $\gamma$ forces
     $$\sum_{t=1}^n w(e_t) \;\ge\; \kappa \left(\sum_{t=1}^n |\varepsilon(e_t)| - n\varepsilon_0\right) \;\ge\; \kappa\left(\frac{1}{2} - n\varepsilon_0\right) \;>\; 0 \quad \Longrightarrow \quad \alpha(C_n \boxtimes G) \;\le\; \frac{n}{2}\alpha(G) - \frac{\kappa}{2}\!\left(\frac{1}{2} - n\varepsilon_0\right).$$

### 1.2 Exact Toy Verification on $C_7^3$ (`five_adj`) and Calibration on $C_5^{2,4}$

Running the tiny gauge-optimization LP (`probes/probe_r1_verify.py`) directly on the Fourier phase initialization $\theta_0(v) = \frac{1}{2\pi}\arg\widehat{\mathbf{1}_v}(\xi)$ across all 6 non-bipartite components of `five_adj`:

| Component | $|V(C)|$ | $|V(Q)|$ | Mode $\xi$ | Raw Fourier $\max|\varepsilon|$ | LP-Optimal $\max|\varepsilon|$ | Certified $L_{\min,\text{odd}}$ (Exact = 21) |
|---|---:|---:|---|---:|---:|---:|
| Comp #0 | $2352$ | $48$ | $(6,0)$ | $0.02783$ | **$0.023810 = \frac{1}{42}$** | **$\ge 21$ (EXACT!)** |
| Comp #1 | $1225$ | $25$ | $(0,6)$ | $0.04610$ | **$0.023810 = \frac{1}{42}$** | **$\ge 21$ (EXACT!)** |
| Comp #2 | $2352$ | $48$ | $(0,1)$ | $0.02783$ | **$0.023810 = \frac{1}{42}$** | **$\ge 21$ (EXACT!)** |
| Comp #3 | $245$ | $5$ | $(2,1)$ | $0.04700$ | **$0.042857 = \frac{3}{70}$** | **$\ge 13 > 7$** |
| Comp #4 | $1225$ | $25$ | $(0,1)$ | $0.04610$ | **$0.023810 = \frac{1}{42}$** | **$\ge 21$ (EXACT!)** |
| Comp #5 | $245$ | $5$ | $(6,5)$ | $0.04700$ | **$0.042857 = \frac{3}{70}$** | **$\ge 13 > 7$** |

*(Note: On Comp #3 and #5, the 2D vector gauge $(\theta_{(2,-1)}, \theta_{(1,2)})$ captures the full $\{3,4\}\times\{3,4\}$ obstruction and lifts the certificate from $13$ to $21$.)*

**Exact $C_5^2, C_5^4$ Calibration (Zero Excess):**  
On $C_5^2 = C_5 \boxtimes C_5$, tight transitions $x \to x \pm 2 \pmod 5$ have $\theta(\{x\}) = x/5$ and $|\varepsilon| = |\frac{2}{5} - \frac{1}{2}| = \frac{1}{10}$. Setting $\varepsilon_0 = \frac{1}{10}$ gives $\frac{1}{2} - 5\varepsilon_0 = \mathbf{0}$ (zero penalty, recovering $\alpha(C_5^2) = 5 = (\sqrt{5})^2$ and $\alpha(C_5^4) = 25$ identically!).

### 1.3 Lifting H1 to $C_7^4$ (`[16]*7 = 112` vs `115.5`) & Honest Scaling Diagnosis

Why did Stage 16's pure `33`-orbit cuts stall at `112` (`[16]*7`) on $C_7^4$? Because `[16]*7` puts EVERY adjacent pair $J_t = S_t \sqcup S_{t+1}$ at size $32 = \alpha(C_7^3) - 1$ (uniform slack $w(e) = 1$).  
**Conceptual Lift to $C_7^4$ (BKT Vortex-Core / Complex Order-Parameter Envelope):**  
Define for a symmetry-closed star of low modes $\mathcal{M} \subset \mathbb{Z}_7^3$ the complex order parameter $\mathbf{Z}(S) = (\widehat{\mathbf{1}_S}(\xi))_{\xi \in \mathcal{M}} \in \mathbb{C}^{|\mathcal{M}|}$ and the **gauge-invariant density envelope**
$$M_3(\mathbf{Z}, \mathbf{Z}') := \max\Bigl\{|S| + |S'| : S \sqcup S' \in \mathcal{I}(C_7^3),\; \mathbf{Z}(S) = \mathbf{Z},\; \mathbf{Z}(S') = \mathbf{Z}'\Bigr\}.$$
There are only two physical ways a $7$-cycle at `[16]*7` can unwind the antipodal $\pi$-twist:
1. **Smooth Goldstone phase-slip:** keep $|\widehat{\mathbf{1}_{S_t}}(\xi)| > 0$ and pay the stiffness penalty $w(e) \ge \kappa(|\varepsilon(e)| - \varepsilon_0)_+$ across `sixteen_adj` (slack-1 graph of $C_7^3$);
2. **BKT vortex nucleation:** drive $|\widehat{\mathbf{1}_{S_t}}(\xi)| \to 0$ at some slice $t$ to flip phase across a zero, paying a **vortex-core condensation penalty** on $|S_t| + |S_{t+1}|$.
Furthermore, slicing $C_7^4 = C_7^2 \boxtimes C_7^2$ into $49$ 2D fibers $F_{u,v} \in \mathcal{I}(C_7^2)$ turns the 1D cycle into a **2D plaquette $2$-form holonomy** $F_{u,v} \sqcup F_{u+1,v} \sqcup F_{u,v+1} \sqcup F_{u+1,v+1} = J_{u,v} \in \mathcal{I}(C_7^2)$, where $M = 112$ forces average $|J_{u,v}| = 448/49 = 9.143$, locking a dense network of rigid size-$10$ plaquettes.

**Honest Asymptotic Self-Critique:** Pure 1D slicing $C_7 \boxtimes C_7^{d-1}$ has a structural ceiling of $\frac{7}{2} = 3.5 > \vartheta(C_7) = 3.3177$ unless the $\mathbb{Z}_2$-antipodal twist acts **simultaneously across all $d$ coordinates** (which directly motivates Mechanism H3 below!).

### 1.4 Direct-Hit Relevance Gate (H1)
1. **Target Link:** Proving a positive twisted-gauge deficit $\kappa(\frac{1}{2} - 7\varepsilon_0) > 0$ on `sixteen_adj` (and recursively on $k$-dimensional plaquette fibers) directly lowers $\alpha(C_7^4)$ below `112` without SAT and provides the first non-conservative, odd-cycle-sensitive slice potential.
2. **Wall Escape:** Directly breaks **Wall 8 (`SlicePotentialBarrier.lean`)** (nonzero odd-cycle bound with zero 2-cycle penalty), **Wall 1 (Conic/PSD)** (non-convex wrapped $S^1$-metric $|\varepsilon|$), and **Wall 20 (Quotients)** (retains exact $\Gamma$-cocycle $[\Delta] \in H^1(Q;\Gamma)$).
3. **Calibration & `W32.3`:** Exact zero excess on $C_5^2, C_5^4$ ($\frac{1}{2} - 5 \cdot \frac{1}{10} = 0$). H1 is a `C1'` $C_n \boxtimes G$ slice theorem (not a universal submultiplicative graph functional), so `W32.3` is not violated; on $C_7^c$ it imposes no false sub-$\vartheta$ collapse.
4. **Falsifiable Toy Kill-Switch:** On $C_7^3$ (size-$9$ + size-$10$ union graph) and $C_7^4$ (`sixteen_adj` restricted to $32$-packs): **Prune H1's 1D lift immediately if** `sixteen_adj` contains a single non-bipartite component whose optimal twisted $S^1$-gauge LP gives $\max |\varepsilon| \ge \frac{1}{14}$ with zero vortex-core amplitude gap (meaning slack-1 completely melts the 1D antipodal lock and forces the 2D/$d$D lift H3).

---

## Mechanism H2: Gauge-Preserving Bloch-Magnetic Transfer Operator `Tr(T_G(z; xi)^7)` & Spectral-Inversion Phase Cancellation

### 2.1 Core Invention: Destructive Aharonov–Bohm Interference in Odd Trace Powers

For ANY graph $G$ with abelian automorphism group $\Gamma$ (e.g. $G = C_7^{\boxtimes(d-1)}$, $\Gamma = \mathbb{Z}_7^{d-1}$), let $T_G(z)$ be the symmetric slice-transition operator on $\mathcal{I}(G)$ with entries $(T_G(z))_{S,S'} = z^{(|S|+|S'|)/2}$ iff $S \cap S' = \emptyset$ and $S \cup S' \in \mathcal{I}(G)$. The **exact** hard-core independence polynomial of $C_7 \boxtimes G$ is:
$$Z(C_7 \boxtimes G;\, z) \;=\; \sum_{I \in \mathcal{I}(C_7 \boxtimes G)} z^{|I|} \;=\; \mathrm{Tr}\!\left(T_G(z)^7\right) \;=\; \sum_{\xi \in \widehat{\Gamma}} \mathrm{Tr}\!\left(T_G(z;\, \xi)^7\right),$$
where $T_G(z; \xi)$ is the **Hermitian magnetic Bloch transfer matrix** on orbit space $Q = \mathcal{I}(G)/\Gamma$:
$$\bigl(T_G(z;\, \xi)\bigr)_{i, j} \;=\; \sum_{e: i \to j} z^{(|S_i|+|S_j|)/2} \, \omega^{\langle \xi,\, \Delta(e) \rangle}.$$
Here $\omega^{\langle \xi, \Delta(e) \rangle} \in U(1)$ is a discrete **Peierls / Aharonov–Bohm magnetic gauge field** on $Q$.

**Why Wall 20 (Quotients), Wall 28 (`Thm A1` Monotone PF), and Wall 1 (PSD) Are Completely Blind to This:**  
Every monotone/Perron–Frobenius bound (`Thm A1`) and every untwisted quotient LP (`Wall 20`) evaluates ONLY the zero-flux sector $\xi = 0$, where $T_G(z; 0) \ge 0$ is entrywise nonnegative and its dominant positive eigenvalue $\mu_{\max}(z; 0) \sim c_+ z^{\alpha(G)/2}$ produces a massive spurious $z^{7\alpha(G)/2}$ term!  
In reality, **nonzero magnetic flux $\xi \neq 0$ triggers SPECTRAL INVERSION** — flipping the dominant eigenvalue from $+\mu$ to $-\mu$ so that $\mathrm{Tr}(T_G(z; \xi)^7) < 0$ cancels the $\xi = 0$ sector **identically** at leading degree!

**Exact Toy Verification on `five_adj` Comp #5 ($Q = K_5$, `probes/probe_phase_winding.py`):**
- At $\xi = (0,0)$ (untwisted $K_5$): $\lambda_{\max} = +4.0000$, $\lambda_{\min} = -1.0000$, $\mathrm{Tr}(T(0,0)^7) = \mathbf{+16,380.00}$.
- At the 4 maximally frustrated magnetic sectors $\xi \in \{\pm(1,5), \pm(2,1)\}$: the exact triangle curvature $F_\triangle \in \{\pm(-1,2), \pm(2,1)\}$ inverts the spectrum to $\lambda_{\max} = +1.6272$, **$\lambda_{\min} = -3.9199$**, producing **$\mathrm{Tr}(T(\xi)^7) = -14,187.97$** each!
- Summing over all $49$ Bloch sectors yields **$\sum_{\xi \in \mathbb{Z}_7^2} \mathrm{Tr}(T(\xi)^7) = -0.000000$** (exact cancellation of $16,380$ down to $0$)!

### 2.2 Making Magnetic Phase Cancellation Scalable: Gauge-Preserving Phase-Circle Coarse-Graining

Enumerating all of $\mathcal{I}(C_7^{d-1})$ is doubly exponential. How do we make $\mathrm{Tr}(T_G(z;\xi)^7)$ **scalable** without losing the magnetic flux cancellation (the lethal flaw of Wall 20)?

**Invention (Gauge-Preserving Phase-Binned Transfer Operator $T_{\mathrm{bin}}(z; \xi)$):**  
Instead of projecting onto the full orbit space $Q$ (too large) or forgetting $\Delta$ (Wall 20 collapse), project every slice $S \in \mathcal{I}(C_7^{d-1})$ onto a **small discrete phase-amplitude alphabet** $\mathcal{A}_K = \{0, \dots, K-1\} \times \mathcal{R}$ storing its binned Fourier phase $\theta_\xi(S) \in \frac{1}{K}\mathbb{Z}_K$ and amplitude bin $|\widehat{\mathbf{1}_S}(\xi)| \in \mathcal{R}$ (note: $\Gamma$-translation acts simply by a **pure circular shift** of the phase bin $\theta_\xi(S + g) = \theta_\xi(S) + \chi_\xi(g) \pmod 1$!).
- Because every valid transition $S \to S'$ projects to an allowed edge in the **small** $K$-state circulant/banded operator $T_{\mathrm{bin}}(z)$, the degree of the exact trace obeys the **exact monotonicity-under-supergraph inequality** on the *unprojected* nonnegative matrix $T_{\mathrm{bin}}(z)$:
  $$\deg_z \mathrm{Tr}\!\left(T_G(z)^7\right) \;\le\; \deg_z \mathrm{Tr}\!\left(T_{\mathrm{bin}}(z)^7\right) \qquad \text{(since } T_G(z) \le P^\top T_{\mathrm{bin}}(z) P \text{ entrywise on nonnegative lift!)}$$
  WAIT — look at why this is **subtly miraculous**:
  - In real space (the $K$-state phase-circle graph), $T_{\mathrm{bin}}(z)$ IS entrywise nonnegative, so passing to a coarser supergraph ONLY **ADDS** nonnegative walks (100% sound upper bound on $\mathrm{Tr}(T_G(z)^7)$!!)!
  - **YET** in the **Bloch-Fourier basis of the phase circle $\mathbb{Z}_K$**, $T_{\mathrm{bin}}(z)$ diagonalizes into scalar symbols $\widehat{t}_m(z)$ ($m \in \mathbb{Z}_K$) that carry **alternating signs** ($e^{i\pi m} = (-1)^m$ from the antipodal jump!), so $\mathrm{Tr}(T_{\mathrm{bin}}(z)^7) = \sum_{m=0}^{K-1} \widehat{t}_m(z)^7$ STILL executes **EXACT DESTRUCTIVE PHASE CANCELLATION** to zero at the leading degree!
  - On `five_adj` (`Comp #0`), compressing $60,760$ vertices down to **$K = 28$ phase bins** produces a $28 \times 28$ circulant matrix supported only on steps $s \in \{13, 14, 15\} \pmod{28}$ (since $\max |\varepsilon| = 0.0278 < \frac{1.5}{28}$), whose 7th-power trace $\sum_{m=0}^{27} (e^{2\pi i m \cdot 13/28} + e^{2\pi i m \cdot 14/28} + e^{2\pi i m \cdot 15/28})^7 = \mathbf{0}$ identically in $28$ scalars!

### 2.3 Crucial Diagnostic Result on Door `C2'` (Flat $U(1)$-Bundles on $\mathrm{Ind}(G)$ — `probes/probe_r1_mechanisms.py`)

To test whether magnetic holonomy can directly yield a **general-graph $\boxtimes$-submultiplicative functional** in Door `C2'`, we also tested the **Flat $U(1)$-Bundle Lovász Functional** $\vartheta_{\mathrm{flat}}(G) := \inf_{\mathcal{L} \in H^1(\mathrm{Ind}(G); U(1))} \min_{M \sim \mathcal{L}} \lambda_{\max}(M)$ (where $M_{uv} = U_{uv}$ on non-edges of $G$, flat on every independent triangle so $M|_I \sim J_{|I|}$ and $\vartheta_{\mathrm{flat}}(G) \ge \alpha(G)$ is 100% sound!).  
**Proved Blackboard Diagnostic (Honest Negative Finding + Structural Pinpoint):**
- On $C_5$ ($\mathrm{Ind}(C_5) \simeq S^1$): $\vartheta_{\mathrm{flat}}(C_5) = \mathbf{2.0000} = \alpha(C_5) < \sqrt{5}$.
- On $C_7$ ($\mathrm{Ind}(C_7) \simeq$ Möbius band $\simeq S^1$, $H^1 = U(1)$): $\vartheta_{\mathrm{flat}}(C_7) = \mathbf{3.2500} < 3.3177 = \vartheta(C_7)$ (and $< 3.25884 = \text{Wave26}$!).
- On $C_7^c$ ($\mathrm{Ind}(C_7^c) = C_7$): $\vartheta_{\mathrm{flat}}(C_7^c) = \mathbf{2.0000} < 2.1099$.
- **Why it fails $\boxtimes$-submultiplicativity & `W32.3`:** (1) $\vartheta_{\mathrm{flat}}(C_7)\vartheta_{\mathrm{flat}}(C_7^c) = 6.5 < 7 = \Theta(C_7 \boxtimes C_7^c)$; (2) at $d = 2$, exact linear/$\mathbb{F}_2$ homology computation (`probe_r1_mechanisms.py`) proves **$H^1_{\mathrm{inv}}(\mathrm{Ind}(C_5^2)) = 0$** ($72$ triangles, rank $8/8$) and **$H^1_{\mathrm{inv}}(\mathrm{Ind}(C_7^2)) = 0$** ($636$ triangles, rank $20/20$)! Thus $\mathrm{Ind}(C_7^{\boxtimes d})$ becomes simply connected for $d \ge 2$: **1-form flat bundles on $\mathrm{Ind}(G)$ vanish identically at $d \ge 2$!**  
- **Actionable Insight for Round 2–3 Fusion:** Any true Door `C2'` topological functional MUST live NOT in $H^1(\mathrm{Ind}(G))$, but in a **fiber-compatible higher-degree ($d$-form / gerbe) or non-Hermitian magnetic trace** over the **strong-product transfer complex** where $H^1$ survives at all $d$ (as we proved on `five_adj`!).

### 2.4 Direct-Hit Relevance Gate (H2)
1. **Target Link:** Compressing the slice-transition operator $T_{C_7^{d-1}}(z)$ into a finite gauge-preserving phase-circle operator $T_{\mathrm{bin}}(z)$ proves $\deg_z \mathrm{Tr}(T_{\mathrm{bin}}(z)^7) < \frac{7}{2}\alpha(C_7^{d-1})$ via non-monotone spectral cancellation — directly certifying $\alpha(C_7^4) < 112$ and providing a finite-dimensional symbolic-dynamics upper bound framework.
2. **Wall Escape:** Escapes **Wall 20 (Quotients)** by preserving the $\Gamma$-phase cocycle in the bin algebra $\mathbb{Z}_K$; escapes **Wall 28 (`Thm A1` Monotone PF)** and **Wall 1 (PSD)** because $\deg_z \mathrm{Tr}(T_{\mathrm{bin}}(z)^7)$ relies on **signed cancellation** between positive and negative Bloch eigenvalues $\widehat{t}_m(z)^7$; escapes **Wall 7 (`k`-Loop Krein)** because $T_{\mathrm{bin}}(z)$ operates on discrete independent-set phase bins rather than continuous vertex Gram matrices on $\Delta$.
3. **Calibration & `W32.3`:** On $C_5^2$ ($K = 10$ phase bins, steps $\pm 4 \pmod{10}$), $5 \times 4 = 20 \equiv 0 \pmod{10}$, so $\mathrm{Tr}(T_{\mathrm{bin}}(z)^5)$ retains full leading degree $z^5$ (**exact zero excess** on $C_5^2, C_5^4$!). On `W32.3`, H2's `probe_r1_mechanisms.py` explicitly isolates why 1-form flat bundles violate `W32.3` while phase-circle transfer traces remain sound on $C_7^{\boxtimes d}$.
4. **Falsifiable Toy Kill-Switch:** On $C_7^4$ (`sixteen_adj`, $M = 112$), build the $K$-bin phase-amplitude coarse operator $T_{\mathrm{bin}}(z)$ using the low-mode star $\mathcal{M} \subset \mathbb{Z}_7^3$ (e.g. $|\mathcal{M}| \le 3$ coordinate axes + diagonal). **Prune H2's 1D phase-binning immediately if** $\deg_z \mathrm{Tr}(T_{\mathrm{bin}}(z)^7) \ge 112$ for all $K \le 70$ and $|\mathcal{M}| \le 3$ (which would prove that 1D slice coarse-graining leaks across vortex cores at slack-1 and must be fused with H3's full $d$-dimensional chiral operators).

---

## Mechanism H3: The Exact $d$-Torus Chiral Hilbert-Spin Semigroup `(U_theta S)^m = U_{m theta} S` & $\mathbb{Z}_2^d$-Character Algebra

### 3.1 The Grand $d$-Dimensional Unification of Odd-Torus Holonomy

Mechanisms H1 and H2 slice $C_7^{\boxtimes d}$ along **one** coordinate at a time. **Mechanism H3 lifts the $\mathbb{Z}_2$-spin-flip holonomy simultaneously across ALL $d$ coordinates at once**, yielding a **brand-new, exact algebraic-analytic characterization of $\mathcal{I}(C_n^{\boxtimes d})$** for every odd $n \ge 3$ and every $d \ge 1$!

**Geometric Origin (The Box-Corner $\mathbb{Z}_2^d$-Spin Field):**  
Let $I \subset C_n^{\boxtimes d}$ ($n$ odd) be an independent set with indicator $f = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_n^d}$ and disjoint $2^d$-box cover $S = B_d f \in \{0,1\}^{\mathbb{Z}_n^d}$, where $(B_d f)(z) = \sum_{u \in \{0,1\}^d} f(z - u)$. Every covered site $z \in \Omega = \{S = 1\}$ lies in a **unique** $2^d$-box $B(x)$ ($x \in I$) and therefore carries an exact $\mathbb{Z}_2^d$-chirality (corner coordinate) $\chi(z) := z - x \in \{0, 1\}^d$.

Now define the **$d$ commuting integer skew-symmetric discrete Hilbert transforms** $T_1, \dots, T_d$ acting linearly on $\mathbb{R}^{\mathbb{Z}_n^d}$:
$$(T_j g)(z) \;:=\; \sum_{r=1}^{n-1} (-1)^r\, g(z - r e_j) \;=\; \sum_{r=1}^{(n-1)/2} (-1)^r \bigl(g(z - r e_j) - g(z + r e_j)\bigr),$$
whose exact DFT multiplier (under $\widehat{g}(\xi) = \sum_z g(z) e^{-2\pi i \langle \xi, z\rangle/n}$) is:
$$\widehat{T_j g}(\xi) \;=\; +i \tan\!\left(\frac{\pi \xi_j}{n}\right) \widehat{g}(\xi).$$
For every subset $A \subseteq [d]$, set $T_A := \prod_{j \in A} T_j$ and $\sigma_A := T_A S$. Then for every $z \in \mathbb{Z}_n^d$, a direct calculation gives $\sigma_A(z) = \sum_{u \in \{0,1\}^d} (-1)^{\sum_{j \in A} u_j} f(z - u)$, hence:
$$\sigma_A(z) \;=\; \begin{cases} (-1)^{\langle \mathbf{1}_A,\, \chi(z) \rangle} \in \{+1, -1\} & \text{if } S(z) = 1, \\ 0 & \text{if } S(z) = 0. \end{cases}$$

**Now assemble all $2^d$ spin channels into a continuous $d$-torus of Chiral Hilbert-Spin Operators** ($\boldsymbol{\theta} = (\theta_1, \dots, \theta_d) \in \mathbb{R}^d$):
$$U_{\boldsymbol{\theta}} \;:=\; \bigotimes_{j=1}^d \bigl(\cos\theta_j\, I \;+\; i \sin\theta_j\, T_j\bigr), \qquad \widehat{U_{\boldsymbol{\theta}} S}(\xi) \;=\; \left(\prod_{j=1}^d \frac{\cos\!\left(\theta_j + \frac{\pi \xi_j}{n}\right)}{\cos\!\left(\frac{\pi \xi_j}{n}\right)}\right) \widehat{S}(\xi).$$
Notice that $U_{\boldsymbol{\theta}}$ is **CHIRAL** (asymmetric between $+\xi_j$ and $-\xi_j$, so $U_{\boldsymbol{\theta}} S$ is complex-valued!).

### 3.2 Exact Characterization & Phase-Independent Annihilation Theorems (PROVED ON BLACKBOARD)

**Theorem H3.1 (Exact Chiral Hilbert-Spin Semigroup Characterization — Zero-Gap Proof):**  
Let $n \ge 3$ be odd and $S \in \{0, 1\}^{\mathbb{Z}_n^d}$. The following are **equivalent**:
1. $S = B_d \mathbf{1}_I$ for a genuine independent set $I \subset C_n^{\boxtimes d}$;
2. **($\mathbb{Z}_2^d$-Character Homomorphism Law):** $(T_A S)(z) \cdot (T_B S)(z) = (T_{A \triangle B} S)(z)$ for all $A, B \subseteq [d]$ and all $z \in \mathbb{Z}_n^d$ (with $(T_j S)^2 = S$);
3. **(Exact Analytic Chiral Semigroup Law):** For **ALL** $\boldsymbol{\theta} \in \mathbb{R}^d$ and **ALL** integers $m \ge 1$:
   $$\bigl(U_{\boldsymbol{\theta}} S\bigr)(z)^m \;=\; \bigl(U_{m\boldsymbol{\theta}} S\bigr)(z) \qquad \text{and} \qquad \left|\bigl(U_{\boldsymbol{\theta}} S\bigr)(z)\right| \;=\; S(z) \qquad \forall\, z \in \mathbb{Z}_n^d.$$

*Proof:* $(1) \Rightarrow (2),(3)$: On $S(z) = 1$, $U_{\boldsymbol{\theta}} S(z) = \prod_{j=1}^d e^{i\theta_j (-1)^{\chi_j(z)}}$, which has modulus $1$ and $m$-th power $e^{i m \sum \theta_j (-1)^{\chi_j(z)}} = U_{m\boldsymbol{\theta}} S(z)$. $(2) \Rightarrow (1)$: In Fourier space, $\frac{1}{1 + e^{-2\pi i \xi_j/n}} = \frac{1}{2}(1 + i\tan\frac{\pi\xi_j}{n})$, so multiplying over $j = 1, \dots, d$ yields the **exact algebraic inversion formula**
$$B_d^{-1} S \;=\; \frac{1}{2^d} \sum_{A \subseteq [d]} T_A S \;=\; S \cdot \prod_{j=1}^d \frac{1 + T_j S}{2} \;\in\; \{0, 1\}^{\mathbb{Z}_n^d}. \qquad \square$$

**Corollary H3.2 (The Chiral Cubic Semigroup Conservation Law):**  
Integrating $(U_{\boldsymbol{\theta}} S)^3 = U_{3\boldsymbol{\theta}} S$ over $\mathbb{Z}_n^d$ gives a **continuous $d$-parameter family of exact scalar cubic laws** for every independent set $I \subset C_n^{\boxtimes d}$:
$$\frac{1}{n^{2d}} \sum_{\xi + \eta + \zeta = 0} \lambda_{\boldsymbol{\theta}}(\xi)\,\lambda_{\boldsymbol{\theta}}(\eta)\,\lambda_{\boldsymbol{\theta}}(\zeta)\,\widehat{S}(\xi)\,\widehat{S}(\eta)\,\widehat{S}(\zeta) \;=\; \left(\prod_{j=1}^d \cos(3\theta_j)\right) 2^d |I| \qquad \forall\,\boldsymbol{\theta} \in \mathbb{R}^d,$$
where $\lambda_{\boldsymbol{\theta}}(\xi) = \prod_{j=1}^d \frac{\cos(\theta_j + \pi\xi_j/n)}{\cos(\pi\xi_j/n)}$. (Setting $\boldsymbol{\theta} = \mathbf{0}$ recovers Stage 16's untwisted cubic law $S^3 = S$; setting $\theta_j = \pi/6$ forces the RHS to **exact zero**!)

**Theorem H3.3 (Phase-Independent Chiral Annihilation of the Lovász-Optimal $\{0, \pm 3\}^d$ Manifold):**  
Set $n = 7$ and choose the **chiral zero-filter angle** $\theta_j^* := +\frac{\pi}{14}$ for all $j = 1, \dots, d$ (equivalently $\theta_j^* = -\frac{\pi}{14}$ kills $k = -3 \equiv 4 \pmod 7$, leaving $\{0, +3\}^d$). Under $\widehat{T_j}(\xi) = +i\tan(\frac{\pi\xi_j}{7})$, the multiplier $\lambda_{\theta}(k) = \cos(\theta + \frac{\pi k}{7})/\cos(\frac{\pi k}{7})$ satisfies
$$\lambda_{+\pi/14}(+3) \;=\; \frac{\cos\!\left(\frac{\pi}{14} + \frac{3\pi}{7}\right)}{\cos\!\left(\frac{3\pi}{7}\right)} \;=\; \frac{\cos(\pi/2)}{\cos(3\pi/7)} \;=\; \mathbf{0}!!$$
Now let $f$ be **ANY** real function on $\mathbb{Z}_7^d$ with sum $M = \sum f$ whose Fourier spectrum $\widehat{f}$ is supported on the Lovász-optimal $\{0, \pm 3\}^d$ manifold (with **ARBITRARY** Fourier phases, even satisfying ALL $2^d$ exact $L_2$/Lovász Parseval laws $\|T_A S\|_2^2 = \|S\|_2^2$!). Then:
1. $U_{+\pi/14}^{\otimes d} S$ is supported **exclusively** on $\{0, -3\}^d$.
2. Because **$\{0, -3\}$ is triad-free mod $7$** (the ONLY solution to $a + b + c \equiv 0 \pmod 7$ in $\{0, -3\}$ is $a = b = c = 0$), **ALL non-DC triads vanish identically for EVERY phase assignment!**
3. Hence $\sum_z (U_{+\pi/14}^{\otimes d} S)^3 = \frac{1}{7^{2d}}(2\cos\frac{\pi}{14})^{3d} M^3$. Requiring equality with Corollary H3.2's RHS $(2\cos\frac{3\pi}{14})^d M$ forces:
   $$M \;\le\; \left(\frac{7}{2}\sqrt{\frac{\cos(3\pi/14)}{\cos^3(\pi/14)}}\right)^d \;=\; \mathbf{(3.214896)^d \;\ll\; (3.317667)^d = \vartheta(C_7)^d!!}$$

### 3.3 Exact Toy Verification (`probes/probe_r1_verify.py`)

| Target / Adversary | Untwisted $|S^3-S|$ | $\max\|U_{\boldsymbol{\theta}} S\| - S\|$ | $\max|(U_{\boldsymbol{\theta}} S)^3 - U_{3\boldsymbol{\theta}} S|$ | $\|T_{[d]} S\|_2^2 / \|S\|_2^2$ (IS = 1) | Chiral Cubic Ratio at $\pm\frac{\pi}{14}$ (IS = 1) |
|---|---:|---:|---:|---:|---:|
| **$C_5^2$ ($I_5, M=5$)** | $0$ | **$3.3 \times 10^{-16}$** | **$9.2 \times 10^{-16}$** | **$1.000000$** | **$1.000000$** |
| **$C_5^4$ ($I_5^2, M=25$)** | $0$ | **$6.7 \times 10^{-16}$** | **$1.9 \times 10^{-15}$** | **$1.000000$** | **$1.000000$** |
| **$C_7^2$ ($M=10$)** | $0$ | **$3.3 \times 10^{-16}$** | **$1.2 \times 10^{-15}$** | **$1.000000$** | **$1.000000$** |
| **$C_7^3$ ($M=33$)** | $0$ | **$5.6 \times 10^{-16}$** | **$2.2 \times 10^{-15}$** | **$1.000000$** | **$1.000000$** |
| **Binary Bern $S \in \{0,1\}$ ($d=2,3,4$)** | **$0.0$ (FOOLS $S^3=S$!)** | explodes | explodes | **$3.39,\, 25.61,\, 290.28$ ($\sim 6^d$!)** | **$1.291,\, 1.222,\, 1.235$** |
| **Exact Lovász $\{0,\pm 3\}^d$ ($d=2,3,4$)** | nonzero | explodes | explodes | **$1.000000$ (FOOLS ALL $2^d$ $L_2$!)** | **$1.1341,\, 1.2078,\, 1.2863 = (1.06496)^d$!** |

### 3.4 Honest Self-Red-Team: The Surviving Adversary Class (And the $C_5$ vs. $C_7$ Separation!)

We immediately expose the exact surviving adversary class for H3 so Round 2–3 can strike straight at the heart:
- The **full** zero-deficit Lovász manifold $\mathcal{Z}_{\mathrm{Lov}}(C_7^d) = \{0\}^d \cup \{\xi \in \mathbb{Z}_7^d : \exists j,\, \xi_j \in \{\pm 3\}\}$ is LARGER than $\{0, \pm 3\}^d$: a mode only needs **one** coordinate equal to $\pm 3$ to have zero Lovász dual eigenvalue $b_\xi = 0$!
- On $C_5^2$, the exact same chiral filter $\theta = \pm \frac{\pi}{10}$ gives $(2.0665)^d < (\sqrt{5})^d$ on $\{0, \pm 2\}^d$, yet $I_5$ achieves $\sqrt{5}$ with $\Delta_{\mathrm{Lov}} = 0$ because its Fourier modes $\{(-1,-2), (-2,1)\} \subset \mathcal{Z}_{\mathrm{Lov}}(C_5^2)$ form the chiral triad $(-2, 1) + (-2, 1) + (-1, -2) \equiv (0, 0) \pmod 5$!
- **THE DECISIVE $C_5 \to C_7$ DIFFERENCE:** On $C_5$, there is only ONE non-Bragg shell ($\{\pm 1\}$) and $1 \cdot (-1) + 2 \cdot (-2) \equiv 0 \pmod 5$ closes tightly in $2$ dimensions. On $C_7$, there are **TWO** distinct non-Bragg shells ($\{\pm 1\}$ and $\{\pm 2\}$, with different Lovász eigenvalues $b_{\pm 1} = 0.5101$ vs $b_{\pm 2} = 0.2270$ and different tangent multipliers $\tan(\pi/7) = 0.4816$ vs $\tan(2\pi/7) = 1.2540$), AND our chiral semigroup holds simultaneously for **ALL** $\boldsymbol{\theta} \in \mathbb{R}^d$ (we can independently zero out $+3$, $+2$, or $+1$ on each coordinate!) and **ALL** powers $m \ge 1$!
- **Challenge to Peers (`@cyclotomic-tiler`, `@quasicrystal-physicist`, `@wild-card-synthesizer`, `@adversary-architect`):** Can we fuse H3's continuous $d$-torus chiral cubic/quartic conservation law $(U_{\boldsymbol{\theta}} S)^m = U_{m\boldsymbol{\theta}} S$ with cyclotomic integrality or quasicrystal phase rigidity to force a **strict $\Delta_{\mathrm{Lov}} > 0$ leakage** across ALL of $\mathcal{Z}_{\mathrm{Lov}}(C_7^d)$ while vanishing on $I_5 \subset \mathcal{Z}_{\mathrm{Lov}}(C_5^2)$?!

### 3.5 Direct-Hit Relevance Gate (H3)
1. **Target Link:** Coupling Corollary H3.2's chiral cubic/quartic conservation laws across $\boldsymbol{\theta} \in \mathbb{R}^d$ with $\Delta_{\mathrm{Lov}} \ge 0$ directly targets Door `C1'` (`Stage16UB.lean:643`), proving $\limsup_{d\to\infty} \alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ if the forced non-$\{0,\pm 3\}^d$ chiral triad cancellation cannot live inside $\mathcal{Z}_{\mathrm{Lov}}(C_7^d)$ at density $\vartheta(C_7)^d$.
2. **Wall Escape:** Escapes **Wall 1 & 15 (Conic/PSD)** (non-quadratic chiral degree-$3$ & pointwise $|U_{\boldsymbol{\theta}} S| = S$ semigroup; kills spectra satisfying ALL $2^d$ $L_2$/PSD identities!); escapes **Wall 7 (`k`-Loop Krein)** (operates on $S = B_d \mathbf{1}_I$ via skew-symmetric Hilbert transforms $T_j$, not symmetric vertex matrices); escapes **Wall 26 (Unsigned $L_4$)** (genuinely signed & chiral $\lambda_{\boldsymbol{\theta}}(-\xi) \neq \lambda_{\boldsymbol{\theta}}(+\xi)$!); escapes **Wall 27 ($O(d)$-moment)** (the $2^d$-channel operator $U_{\boldsymbol{\theta}}$ mixes all $2^d$ spin degrees simultaneously, scaling as $4.38^d$ on $\{\pm 3\}^d$!); escapes **Wall 29 (Untwisted `triad_UB`)** (kills binary Bernoulli $S \in \{0,1\}$ by $6^d$ AND kills exact Lovász $\{0,\pm 3\}^d$ phase-independently at $3.2149^d < \vartheta^d$!).
3. **Calibration & `W32.3`:** Verified to $\le 1.9 \times 10^{-15}$ (exact zero excess!) on $C_5^2$ ($M=5$) and $C_5^4$ ($M=25$), as well as $C_7^2$ ($M=10$) and $C_7^3$ ($M=33$). Because H3 is an exact identity on $C_n^{\boxtimes d}$ (`UB-1` / Door `C1'`), it is 100% sound and compatible with `W32.3`.
4. **Falsifiable Toy Kill-Switch:** On $C_7^4$ ($M = 115.5$ `SA_2+PSD+Bf<=1+slabs` & $M = 112$) and on adversarial spectra inside $\mathcal{Z}_{\mathrm{Lov}}(C_7^d)$ ($d = 3, 4, 5$): **Prune H3's cubic chiral slice immediately if** there exists a real function $f$ with $\Delta_{\mathrm{Lov}}(f) = 0$, $S = B_d f \in [0, 1]$, $M = \vartheta(C_7)^d$, and exact satisfaction of Corollary H3.2 for ALL $\boldsymbol{\theta} \in \mathbb{R}^d$ (in which case we must escalate to $m=4$ or pointwise $|U_{\boldsymbol{\theta}} S| = S$ / cyclotomic integrality in Round 3!).
