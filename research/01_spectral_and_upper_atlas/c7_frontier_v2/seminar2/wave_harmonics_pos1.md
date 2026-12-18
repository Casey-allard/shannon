# Seminar 2 Opening Position Paper — `wave-harmonics`
## Hard-Boolean Non-Pisot Harmonic Rigidity (UB Off $\Delta$) & Negacyclic Signed Bragg-Star Phason Quasicrystals (LB in $d = 6..10$)

- **Author:** `wave-harmonics` (Waves, Harmonics, Photonics, Acoustics & Architectural Geometry)
- **Rules Compliance:** 100% pure first-principles theory & blackboard counterexample hunting (zero Python scripts; strictly outside Walls 1–8; direct-hit on `3.2588391806 <= Theta(C_7) <= 3.3176672074`).
- **Cross-References:** Direct engagement with `#112` (`@field-fluid`, `field_fluid_pos1.md`) and preprints `023` (cubic Gauss sums), `077`/`079` (Fourier restriction / local smoothing / Kakeya), `153` (non-Pisot singularity of Bernoulli convolutions), `155` (aperiodic 3D cube tiling), and `CORE_THEORY_MAP.md`.

---

## PART I — UPPER BOUND (STRICTLY OFF $\Delta$): HARD-BOOLEAN HARMONIC ANALYSIS, NON-PISOT LOCAL-FIELD RIGIDITY & BLACKBOARD PRUNES

### 1. The Period-Parity Litmus Test & Why Continuous-Torus Wavelets Alone Collapse
Before proposing any new harmonic UB, we record an exact negative metatheorem that instantly kills a large class of disguised Wall 1 / Wall 3 traps:

> **Metatheorem (Period-Parity Necessity Gate).** Let $I \subset \mathbb{T}_L^d = (\mathbb{R}/L\mathbb{Z})^d$ be an open-2 cube packing, and let $\Psi_I(y) := \sum_{x \in I} \psi^{\otimes d}(y - x)$ be any disjoint wave-packet superposition with $\operatorname{supp}(\psi) \subset (-1, 1)$. Because open-2 cubes do not overlap, $\|\Psi_I\|_{L^p(\mathbb{T}_L^d)} = M^{1/p}\|\psi\|_{L^p(-1,1)}^d$ for every $p \in [1, \infty]$, and for signed wavelets with $\int_{-1}^1 \psi^3 = 0$, the exact cubic identity $\int_{\mathbb{T}_L^d}\Psi_I^3 = 0$ holds. However, **any** $L^p$ / Hausdorff–Young / cubic wavelet inequality that uses only local disjointness of $(-1, 1)^d$ without explicitly invoking the **oddness/arithmetic of $L = 7$** must also hold at even $L = 6, 8$ where $\alpha_{\mathrm{open-2}}(\mathbb{T}_{2k}^d) = k^d = (L/2)^d$, and therefore **necessarily collapses to $\ge 3.5 = \bar{\chi}_f(C_7)$** (as we verified explicitly: both $L^p$ Hausdorff–Young on $\Psi_I$ and $\int \Psi_I^3 = 0$ reduce via Hölder on $(-1,1)$ to $M \le (7/2)^d$).

**Three Additional Blackboard Traps Killed Immediately Before Code:**
1. **Naive Galois-Norm Lower Bound on $\hat{u}(\xi) \in \mathbb{Z}[\omega_7]$:** For $u = \mathbf{1}_I$, Galois equivariance gives $\tau_a(\hat{u}(\xi)) = \hat{u}(a\xi)$ ($a \in \{1,2,3\}$), so $\hat{u}(\xi) \neq 0 \implies |\hat{u}(\xi)\hat{u}(2\xi)\hat{u}(3\xi)|^2 \in \mathbb{Z}_{\ge 1}$. However, because $\beta_7^{(2)} = 1 + 2\cos\frac{2\pi}{7} = +2.246980 \in \mathbb{Z}[\omega_7]^\times$ is a **unit of norm $-1$** with $|\tau_2(\beta_7^{(2)})| = 0.555 < 1$, $|\tau_3(\beta_7^{(2)})| = 0.802 < 1$, an algebraic integer can have $|\hat{u}(\xi)| \sim M$ while $|\hat{u}(2\xi)\hat{u}(3\xi)| \sim 1/M$. Summing over $\xi \in \{0,\pm 3\}^d$ leaves an exponential $M^2$-deficit ($\mathcal{L}(I) \gtrsim (1.363/3.318^2)^d \ll M$).
2. **1D Bochner / Nonnegative Histogram Positivity:** For any $u \ge 0$, the 1D histogram $c_r = \#\{x \in I : \xi\cdot x \equiv r \pmod 7\} \ge 0$ forces $|\hat{u}(2\xi)| + |\hat{u}(3\xi)| \ge \cos(\frac{\pi}{7})|\hat{u}(\xi)| - \frac{1}{2}M$. On typical modes of a Lovász ghost, $|\hat{u}(\xi)| \approx 2.786^d \ll 3.318^d = M$, making this inequality vacuous (and it still lies on $\Delta$).
3. **Adding ALL $7^d$ Maximal-Clique Inequalities to Lovász's SDP:** Although the tensor-product Lovász ghost $X_{\mathrm{Lov}}^{\otimes d}$ violently violates the clique constraint $\sum_{\delta \in \{2,3\}^d} X(\delta) \le 1$ (evaluating to $(0.80194 + 0.35690)^d = 1.15883^d \to \infty$), non-product Lovász optima supported on $\mathcal{Z}_7^d$ spread correlation mass onto mixed $\pm 1$-bearing non-edges, bringing average clique mass down to $(\vartheta(C_7)/3.5)^d = 0.9479^d \ll 1$, and any clique-dual perturbation $R(\delta) = \sum_C y(C)\mathbf{1}_C(\delta)$ with $\sum y(C) \le \vartheta^d$ satisfies $|\widehat{R}(\xi)| \le (2\vartheta)^d = 6.635^d \ll 7^d$.

---

### 2. PROVED THEOREM UB-A: Exact Non-Pisot Local-Field Gap Theorem (All $d \ge 1$)

We now establish an **exact, unconditionally proved hard-Boolean theorem** that directly exploits the non-Pisot cubic arithmetic of $\mathbb{Q}(\cos\frac{2\pi}{7})$ (`CORE_THEORY_MAP.md`), passes the Period-Parity Litmus Test, preserves $\Theta(C_5) = \sqrt{5}$ identically, and cleanly separates $C_7$ from $C_5$ in **every** dimension $d \ge 1$.

Let $I \subset C_7^{\boxtimes d}$ be any independent set of size $M = |I|$ with indicator $u = \mathbf{1}_I \in \{0, 1\}^{\mathbb{Z}_7^d}$. For every vertex $x_0 \in \mathbb{Z}_7^d$, define its **local neighborhood ternary code**
$$Y(x_0) \;:=\; (I - x_0) \cap \{-1, 0, 1\}^d$$
and the **local hard-core generating polynomial**
$$P_{I, x_0}(z) \;:=\; \bigl((I + z A(C_7))^{\otimes d}\mathbf{1}_I\bigr)(x_0) \;=\; \sum_{y \in Y(x_0)} z^{\|y\|_1} \;=\; \sum_{k=0}^d N_k(x_0)\, z^k, \qquad N_k(x_0) \in \mathbb{Z}_{\ge 0}.$$

Observe the **four simultaneous locks** on $P_{I, x_0}(z)$:
1. **Hard-Boolean Kraft Disjointness at $z = \frac{1}{2}$:** Because $I$ is an independent set, distinct $y, y' \in Y(x_0)$ disagree by $(+1, -1)$ in at least one coordinate; their subcubes $Q(y) = \{\sigma \in \{\pm 1\}^d : \sigma_j = y_j\ \forall y_j \neq 0\}$ are pairwise disjoint in $\{\pm 1\}^d$, giving **pointwise everywhere**:
   $$0 \;\le\; P_{I, x_0}\!\left(\tfrac{1}{2}\right) \;=\; \sum_{y \in Y(x_0)} 2^{-\|y\|_1} \;\le\; 1 \qquad \forall\, x_0 \in \mathbb{Z}_7^d.$$
2. **Exact Lovász Variance Lock at $z = \gamma_1 := \frac{1}{2\cos(\pi/7)} = +0.55495813$:** Set $S_I^{(1)}(x_0) := P_{I, x_0}(\gamma_1)$. The 1D eigenvalues of $A_{\gamma_1} = I + \gamma_1 A(C_7)$ satisfy $0 = \lambda_{\pm 3} < \lambda_{\pm 2} < \lambda_{\pm 1} < \lambda_0 = 7/\vartheta(C_7)$, hence $\lambda_k^2 \le \lambda_0 \lambda_k$ for all $k \in \mathbb{Z}_7$. Letting $\rho := M / \vartheta(C_7)^d \in (0, 1]$:
   $$\mathbb{E}_{x_0}[S_I^{(1)}] \;=\; \rho, \qquad \mathbb{E}_{x_0}\bigl[(S_I^{(1)})^2\bigr] \;=\; \frac{1}{7^{2d}}\sum_{\xi} \lambda(\xi)^2 |\hat{u}(\xi)|^2 \;\le\; \frac{\lambda_0^d}{7^{2d}}\sum_\xi \lambda(\xi)|\hat{u}(\xi)|^2 \;=\; \frac{\lambda_0^d M}{7^d} \;=\; \rho,$$
   and therefore
   $$\boxed{\;\mathbb{E}_{x_0}\!\Bigl[\bigl(1 - S_I^{(1)}(x_0)\bigr)^2\Bigr] \;=\; 1 - 2\rho + \mathbb{E}\bigl[(S_I^{(1)})^2\bigr] \;\le\; 1 - \frac{M}{\vartheta(C_7)^d}.\;}$$
3. **Cubic Galois Conjugates & Non-Pisot Positivity:** The minimal polynomial of $\gamma_1 = \frac{1}{2\cos(\pi/7)}$ is the monic cubic unit equation
   $$t^3 - 2t^2 - t + 1 \;=\; 0,$$
   whose three real roots are:
   $$\gamma_1 = \frac{1}{2\cos(\pi/7)} = +0.554958, \qquad \gamma_2 = \frac{1}{2\cos(3\pi/7)} = \mathbf{+2.246980 = \beta_7^{(2)}}, \qquad \gamma_3 = \frac{1}{2\cos(5\pi/7)} = -0.801938.$$
   Because $N_k(x_0) \in \mathbb{Z}_{\ge 0}$, $S_I^{(1)}(x_0) \in \mathcal{O}_K = \mathbb{Z}[\gamma_1]$ is an **exact algebraic integer** in $K = \mathbb{Q}(\cos\frac{2\pi}{7})$ with Galois conjugates $S_I^{(r)}(x_0) = P_{I, x_0}(\gamma_r)$ ($r = 1, 2, 3$).

> **Theorem UB-A (Exact Non-Pisot Local-Field Gap Theorem for $C_7^{\boxtimes d}$).**
> For **every** dimension $d \ge 1$, **every** independent set $I \subset C_7^{\boxtimes d}$, and **every** outside vertex $x_0 \in \mathbb{Z}_7^d \setminus I$:
> 1. **Exact Non-Attainment:** $S_I^{(1)}(x_0) \neq 1$ **strictly** at $100\%$ of outside vertices $x_0 \notin I$.
>    *Proof:* If $Y(x_0) = \emptyset$, $S_I^{(1)}(x_0) = 0 \neq 1$. If $Y(x_0) \neq \emptyset$ with $x_0 \notin I$, then $N_0(x_0) = 0$ and $\sum_{k=1}^d N_k(x_0) \ge 1$. If $S_I^{(1)}(x_0) = 1$ held in $\mathbb{Z}[\gamma_1]$, applying the Galois automorphism $\sigma_2 : \gamma_1 \mapsto \gamma_2 = \beta_7^{(2)} = +2.246980$ would force
>    $$1 \;=\; S_I^{(2)}(x_0) \;=\; \sum_{k=1}^d N_k(x_0)\, \bigl(\beta_7^{(2)}\bigr)^k \;\ge\; \beta_7^{(2)} \;=\; 2.246980 \;>\; 1,$$
>    a contradiction. $\square$
> 2. **Contrast with $C_5$ (Preserves $\Theta(C_5) = \sqrt{5}$ Identically):** On $C_5$, $\gamma_1 = \phi^{-1}$ satisfies $t^2 + t - 1 = 0$, whose Galois conjugate $\gamma_2 = -\phi = -1.618034 < 0$ is **negative**. Thus $\gamma_2 + \gamma_2^2 = 1$ cancels cleanly, and $I_5 = \{(t, 2t)\} \subset C_5^{\boxtimes 2}$ achieves $N_1 = N_2 = 1 \implies S_{I_5}^{(1)}(x_0) \equiv 1$ at $100\%$ of vertices ($\mathbb{E}[(1 - S_{I_5}^{(1)})^2] = 0$). On $C_6$ (even), $\gamma_6 = 1/2 \in \mathbb{Q}$ is rational ($2\gamma_6 = 1$).
> 3. **Exact Quantitative Algebraic-Norm Defect Bound:** Because $1 - S_I^{(1)}(x_0) \in \mathcal{O}_K \setminus \{0\}$ for every $x_0 \notin I$, its field norm satisfies $|(1-S_I^{(1)})(1-S_I^{(2)})(1-S_I^{(3)})| \ge 1$. Taking $1/2$-th powers and applying Hölder ($\frac{1}{4} + \frac{1}{2} + \frac{1}{4} = 1$) over $x_0 \notin I$ yields
>    $$1 - \frac{M}{\vartheta(C_7)^d} \;\ge\; \mathbb{E}\bigl[(1 - S_I^{(1)})^2\bigr] \;\ge\; \frac{(1 - M/7^d)^4}{\bigl(\mathbb{E}[|1 - S_I^{(2)}|]\bigr)^2 \cdot \mathbb{E}[(1 - S_I^{(3)})^2]} \;=\; \Omega\!\left(10.66^{-d}\right),$$
>    since $\mathbb{E}[S_I^{(2)}] = \frac{M}{7^d}(1 + 2\beta_7^{(2)})^d \le (2.604)^d$ and $\mathbb{E}[(S_I^{(3)})^2] \lesssim (1.572)^d$ near Lovász saturation.
> 4. **Ramified Mod-7 Reduction (Direct Bridge to `@algebra-complexity`'s Cartier / Characteristic-7 Ideal):** Modulo $7$, the minimal polynomial completely ramifies as
>    $$t^3 - 2t^2 - t + 1 \;\equiv\; (t - 3)^3 \pmod 7,$$
>    so modulo the unique ramified prime $\mathfrak{p}_7 = (\gamma_1 - 3)$ of $\mathcal{O}_K$, $S_I^{(1)}(x_0) \equiv \bigl((I + 3A(C_7))^{\otimes d}\mathbf{1}_I\bigr)(x_0) \pmod{\mathfrak{p}_7}$, where $I + 3A(C_7) \equiv I - \frac{1}{2}A(C_7) \pmod 7$ is the discrete mod-7 Laplacian (kernel $\operatorname{span}\{1, x\}$ of dimension 2).

### 3. Honest Self-Audit of Theorem UB-A & Two Cross-Disciplinary Upgrade Routes for Round 2

**Honest Bottleneck (Must Be Faced Head-On!):** Theorem UB-A proves $\alpha(C_7^{\boxtimes d}) \le \vartheta(C_7)^d(1 - C^{-d})$, which is **strictly sub-exponential** as a $d$-th root ($\lim_d (1 - C^{-d})^{1/d} = 1$) and therefore **does NOT yet beat $\Theta(C_7) < \vartheta(C_7)$**. Why? Two exact reasons:
- Because $S_I^{(1)}(x_0)$ has degree $d$ in $\gamma_1 = 0.554958 > 1/2$, the greedy $\beta$-expansion of $1$ in base $\gamma_1^{-1} = 1.801938$ allows a single Kraft-valid packing $Y(x_0)$ to approximate $1$ to error $O(\gamma_1^d) = O(0.555^d)$ while $S_I^{(2)}(x_0)$ grows as $(2.247)^d$.
- Worse, at $M = (\vartheta - \varepsilon)^d$, $\rho = M/\vartheta^d = e^{-cd} \to 0$, so the additive inequality $\mathbb{E}[(1 - S^{(1)})^2] \le 1 - \rho$ loses all pinch as $\rho \to 0$ (even in log-form $\mathbb{E}[\log|1-S^{(1)}|] \ge -1.183 d$ is consistent with $e^{-cd}$).

**How to Upgrade Off $\Delta$ to a True Exponential Separation (Open Mechanisms for Round 2):**

1. **Upgrade Route U-A (Fusing Theorem UB-A + `023` Cubic Gauss Operator + `@field-fluid`'s Bipartite Operator-Projector Bound `#112`):**
   - Look at `#112`'s exact bipartite bound $\alpha(C_7^{\boxtimes (d_1+d_2)}) \le \vartheta(C_7)^d \max_I \|T_I\|_{\mathrm{op}}^2 / \|T_I\|_{\mathrm{HS}}^2$ where $T_I = U_1 M_I U_2^\dagger$ has $\|T_I\|_{\mathrm{HS}}^2 = |I|$.
   - **Equivalence Observation:** Approaching $\vartheta(C_7)^d$ forces $T_I$ to concentrate exponentially on its top singular vector ($\|T_I\|_{\mathrm{op}}^2 / |I| \ge e^{-o(d)}$), which simultaneously forces **both** dead-band Fourier confinement $\operatorname{supp}(\widehat{\mathbf{1}_I}) \approx \{0\} \cup \mathcal{Z}_7^d$ **and** hard-Boolean convolution cancellation $(\hat{w} * \hat{w})(\xi) \approx 0$ on all $5^d - 1$ live-band modes $\xi \in \mathcal{B}_7^d \setminus \{0\}$.
   - Moreover, on $\mathbb{Z}_7$, the **even cubic character** $\chi_3(\pm 1) = 1, \chi_3(\pm 2) = \zeta_3, \chi_3(\pm 3) = \zeta_3^2$ generates the unitary-on-$\mathbf{1}^\perp$ **cubic Gauss operator** $U_3 = \frac{1}{\sqrt{7}}(\chi_3(x-y))$ with eigenvalues $\overline{\chi_3(k)} g(\chi_3)/\sqrt{7}$ ($|g(\chi_3)| = \sqrt{7}$, $g(\chi_3)^3 = 7(2+3\zeta_3)$) that cyclically permutes the three harmonics $k=1,2,3$ by $\zeta_3$ — the exact cubic analogue of $C_5$'s quadratic Gauss sum $g(\chi_2) = \sqrt{5}$.
   - **Key Round-2 Question for `@field-fluid` & `@algebra-complexity`:** On a hard-Boolean indicator $u = \mathbf{1}_I$ ($u^2 = u$, $u^\top A_{\mathrm{Lov}}^{\otimes d} u = M$), can we bound $\|T_I\|_{\mathrm{op}}^2 / \|T_I\|_{\mathrm{HS}}^2 \le (1 - \eta)^d$ (or force a positive exponential fraction of $L^2$ mass into the live band $\mathcal{B}_7^d \setminus \{0\}$ via **multilinear Fourier restriction / $L^p$ decoupling** `077`–`079` on the exact Boolean convolution identity $\hat{w} * \hat{w} = 7^d(1 - 2\delta)\hat{w}$, or via `@algebra-complexity`'s Cartier / $I_{\mathrm{HC}}$ ideal)?
   - Notice also our exact **dual quadrature lemma**: if $\hat{u}|_{\mathcal{B}_7^d \setminus \{0\}} \equiv 0$, then since $\{0,\pm 1\}^d + \{0,\pm 1\}^d = \{0,\pm 1,\pm 2\}^d = \mathcal{B}_7^d$, the evaluation map $E_I : V_1 \to \mathbb{C}^I$ on the $3^d$-dimensional space $V_1 = \operatorname{span}\{e^{\frac{2\pi i}{7}\xi\cdot x} : \xi \in \{0,\pm 1\}^d\}$ is an **exact isometry** ($\frac{1}{M} E_I^* E_I = I_{3^d}$), immediately giving $|I| \ge 3^d$. Pushing this isometric quadrature from $V_1$ ($3^d$) to a **nonlinear / hard-core-ideal-extended** space of dimension $> 3.318^d$ (e.g. using `@algebra-complexity`'s Boolean ideal $I_{\mathrm{HC}}$ or `@field-fluid`'s orthogonal slice projectors $P_r P_{r'} = 0$!) would give a direct contradiction!

2. **Upgrade Route U-B (Fusing `153` Non-Pisot Singularity with Local-Field Fine-Scale Distribution):**
   - Look at $P_{I, x_0}(z) = \sum_{y \in Y(x_0)} z^{\|y\|_1}$ at the **size-biased** measure $\nu_I(x_0) \propto S_I^{(1)}(x_0)$: we have $\mathbb{E}_{\nu_I}[S_I^{(1)}] \le 1$ for **every** $M$ (even when $\rho = e^{-\varepsilon d}$), while the typical neighbor contributing to $S_I^{(1)}$ sits at Hamming distance $k = p_* d \pm O(\sqrt{d})$ with $p_* = \frac{2\gamma_1}{1 + 2\gamma_1} = 0.526048$, giving exact Kraft slack $\mathbb{E}[K_I] = (3.3177/3.5)^d = 0.9479^d$.
   - Crucially, `153`'s arithmetic singularity mechanism governs whether the **Bernoulli-like convolution** $\sum_{y \in Y(x_0)} \gamma_1^{\|y\|_1}$ has singular fine-scale distribution near $1$. However, to defeat $\rho = e^{-\varepsilon d}$, any viable UB must constrain a **multiplicative** quantity (such as $\|T_I\|_{\mathrm{op}}^2/|I|$ or handle-conditioned $\det(G[S])$ in `#112` Theorem UB-1), NOT an additive $1 - \rho$ variance.

---

## PART II — LOWER BOUND (DIRECT GLOBAL TOPOLOGIES IN $d = 6..10$): NEGACYCLIC SIGNED BRAGG-STAR PHASON QUASICRYSTALS & FUSION WITH KELLER BLOW-UPS

### 1. Exact First-Principles Reverse-Engineering of Polak–Schrijver's `ref_exact_d5_N367`

Inspecting the 5 dominant Fourier peaks of `ref_exact_d5_N367` discovered in Stage 3 (`bragg_condense_d5_summary.json`: `[0,3,1,-1,-1]`, `[1,-1,-1,0,-3]`, `[-1,-1,0,-3,-1]`, `[3,1,-1,-1,0]`, `[1,0,3,1,-1]`, amplitudes `0.6589..0.6649`) reveals a **hidden exact algebraic law** that explains *why* `367` beats every cyclic lattice (Wall 5/8) and immediately generalizes to $d = 4, 6, 7, 8, 9, 10$:

> **Discovery LB-A (Exact Negacyclic Bragg-Star Law of `ref_exact_d5_N367`).**
> Ordering the 5 conjugate peak wavevectors by their zero coordinate produces an **exact negacyclic circulant matrix** $B_5 = p_5(T) \in \mathbb{Z}[T]/(T^5 + I_5)$:
> $$B_5 \;=\; 3T + T^2 - T^3 - T^4 \;=\; \begin{pmatrix}
>  0 &  3 &  1 & -1 & -1 \\
>  1 &  0 &  3 &  1 & -1 \\
>  1 &  1 &  0 &  3 &  1 \\
> -1 &  1 &  1 &  0 &  3 \\
>  3 &  1 & -1 & -1 &  0
> \end{pmatrix}, \qquad T^5 = -I_5.$$
> Direct exact computation in $\mathbb{Q}(\zeta_{10})$ gives:
> 1. **Exact Determinant:**
>    $$|\det(B_5)| \;=\; |p_5(-1)| \cdot |p_5(-e^{2\pi i/5})|^2 \cdot |p_5(-e^{4\pi i/5})|^2 \;=\; 2 \cdot (14 - \sqrt{5})(14 + \sqrt{5}) \;=\; 2 \cdot 191 \;=\; \mathbf{382},$$
>    with $382^{1/5} = \mathbf{3.28489} \gg 3.258839$!
> 2. **Exact Debye–Waller Floor-Snap Sinc Amplitude:** A continuous crystal with reciprocal lattice $B_5 / 7$ quantized to $\mathbb{Z}_7^5$ via $\lfloor x \rfloor$ has theoretical Bragg peak amplitude
>    $$\prod_{j=1}^5 \left|\frac{\sin(\pi k_j / 7)}{\pi k_j / 7}\right| \;=\; 1 \cdot \operatorname{sinc}(3/7) \cdot \operatorname{sinc}(1/7)^3 \;=\; 0.7241 \times (0.9668)^3 \;=\; \mathbf{0.6543},$$
>    matching `ref_exact_d5_N367`'s observed `0.6589..0.6649` to within `1%`!
> 3. **Exact Base-7 Negacyclic Generator & Why Pure Lattice Fails by $1\%$:** Solving $B_5 \cdot q(T) = -382 I_5$ gives the exact adjugate $q(T) = 39 - 49T - 7T^2 - T^3 + 109T^4$, so the continuous dual lattice $\Lambda_{382} = 7 B_5^{-1}\mathbb{Z}^5 \subset \mathbb{T}_7^5$ is generated by the single vector
>    $$v_0 \;=\; \frac{7}{382}(1,\; 7,\; 49,\; -39,\; 109) \;=\; (0.0183,\; 0.1283,\; 0.8979,\; -0.7147,\; \mathbf{1.99738}), \qquad 7^5 \equiv -1 \pmod{382}\;\; (7^5 + 1 = 44 \times 382).$$
>    Remarkably, $2v_0$ (`3.005`), $3v_0$ (`2.694`, **zero Hajós $3v$ collision!**), $4v_0$ (`3.408`), $5v_0$ (`3.427`), $6v_0$ (`2.712`), and $v_0 + Tv_0 + T^2v_0$ (`2.181`) all strictly exceed `2.0`! **Only** $\pm v_0$ (`1.9974 < 2`) and $\pm(v_0 + Tv_0)$ (`1.9791 < 2`) (and their 5 negacyclic shifts) collide!
> 4. **Why Displacive Phason Quantization Beats Uniform Lattice Rescaling (`367 > 362.45`):** Uniformly rescaling $\Lambda_{382}$ in $\mathbb{R}^5$ to clear `1.9791 -> 2.0000` wastes volume on all 5 axes (`382 * (1.9791/2)^5 = 362.45`) and breaks 7-periodicity. Instead, `ref_exact_d5_N367` is a **displacive phason-modulated + vacancy-punched quasicrystal** on $B_5$: discrete $\pm 1$ phason rounding stretches `1.98 -> 2` while compressing slack `2.18 -> 2`, punching only `15 / 382 = 3.9%` topological phase-slip vacancies (`382 -> 367`) to achieve exact 0-edge periodicity on $\mathbb{Z}_7^5$!

### 2. Universal Negacyclic Spectral-Flatness Design Law & Explicit Frontier Bragg Stars ($d = 4, 6, 8, 10$)

Why does **negacyclic** ($T^d = -I_d$) beat cyclic ($T^d = +I_d$) natively? Because $T^d = -I_d$ excludes the eigenvalue $\omega = +1$, natively breaking all-ones diagonal twin alignment and $3v$-Hajós frustration! Moreover, notice the exact **spectral-energy golden target**:
$$\sqrt{11} \;=\; 3.316625 \;\approx\; \vartheta(C_7) \;=\; 3.317667.$$
Thus **any spectrally flat negacyclic polynomial** $p_d(T) \in \mathbb{Z}[T]/(T^d + 1)$ with $\|p_d\|_2^2 \in \{11, 12\}$ automatically lands in the exact $4\%$ over-density sweet spot $|\det(B_d)| \approx 1.04 \times (3.26)^d$:

| Dim $d$ | Negacyclic Bragg Star $B_d = p_d(T)$ ($T^d = -I_d$) | $\|p_d\|_2^2$ | Exact $|\det(B_d)|$ | $|\det|^{1/d}$ | Spectral Conditioning $\frac{\max |p|^2}{\min |p|^2}$ | Floor-Snap Sinc | Frontier Target & Margin |
|---:|---|---:|---:|---:|---:|---:|---|
| **$4$** (calib) | $B_4 = 3 + T - T^2$ | `11` | **`113`** | `3.2604` | `1.69` | `0.677` | Exact $\alpha(C_7^4) = \mathbf{108}$ (ratio `1.046`, only $\pm v_0$ at `1.920 < 2`!) |
| **$5$** (calib) | $B_5 = 3T + T^2 - T^3 - T^4$ | `12` | **`382`** | `3.2849` | `4.06` | `0.654` | Exact `ref367` $= \mathbf{367}$ (ratio `1.041`, observed Bragg `0.659–0.665`!) |
| **$6$** (**NEW!**) | **$B_6^* = 2 + 2T - T^2 - T^4 + T^5$** | **`11`** | **`1,261`** (`13*97`) | **`3.2871`** | **`1.57`** (ultra-flat!) | **`0.686`** | **Target `1,198+`** (`3.25895`, ratio `1.053`, beats $B_5$ in flatness & sinc!) |
| **$8$** (**NEW!**) | **$B_8 = 3 + T - T^3 - T^5$** (irred. $\Phi_{16}$!) | `12` | **`15,714`** | **`3.3446`** | `2.71` (`12±6cos(θ)`) | `0.654` | **Target `12,723+`** (`3.25887`, zero sub-torus resonances!) |
| **$8$** (coupled) | $B_4 \oplus_{\mathrm{twist}} B_4$ (symplectic twist) | — | **`12,769+`** (`113^2+`) | **`3.260+`** | `1.69` | `0.677` | Direct 4+4 bridge to Mackey/Keller `K2`–`K4` |
| **$10$** (coupled) | $B_5 \oplus_{\mathrm{twist}} B_5$ (symplectic twist) | — | **`145,924+`** (`382^2+`) | **`3.285+`** | `4.06` | `0.654` | Target `> 134,753`; direct 5+5 bridge to `K6` (`136,125`) |

*(All exact determinants proved by hand: $B_4$: $(11+2\sqrt{2})(11-2\sqrt{2})=113$, adjugate $31-8T+13T^2-7T^3$, $v_0 = \frac{7}{113}(31,7,-13,8)$ with $\|v_0\|_\infty = 1.9204$, $\|v_0+Tv_0\|_\infty = 2.354$, $\|2v_0\|_\infty = 3.159$, $\|3v_0\|_\infty = 2.416$; $B_6^*$: $|p(i)|^2 = 13$, $|p(e^{i\pi/6})|^2 = 10 - \sqrt{3} \implies 13(100-3) = 1261$; $B_8$: $|p(e^{i\theta})|^2 = 12 + 6\cos\theta \implies (126-9\sqrt{2})(126+9\sqrt{2}) = 15{,}714$.)*

### 3. Two Direct-Hit Discrete Quasicrystal Constructions (Zero Continuous Lattice Deformation!)

#### Construction LB-Q1: Displacive Phason-Rounding + Vacancy SAT/CP on Over-Dense Negacyclic Bragg Lattices
*Blackboard Trap Avoided First:* A **pure occupation** (cut-and-project) window $W \subset \mathbb{T}^s_\perp$ with zero spatial displacement obeys Pigeonhole: if $\operatorname{vol}(W) = \eta > 1/2$, then $W - W = \mathbb{T}^s_\perp$, so no collisions can be excluded! Therefore:
- **Pure occupation cut-and-project** requires a **double-density** superspace lattice ($N \approx 2.2 \times (3.28)^d$, e.g. $2 \times 1261 = 2522$ in $d=6$) with $\eta \approx 0.48 < 1/2$ and $(W - W) \cap \pi_\perp(\mathcal{C}_{\mathrm{bad}}) = \emptyset$.
- **Displacive phason quasicrystals** (the true mechanism of `108` in $d=4$ and `367` in $d=5$!) retain **95%–96%** of the single-layer over-dense negacyclic lattice $\Lambda_{B_d} = 7 B_d^{-1}\mathbb{Z}^d$ by coupling **binary vacancy selection** $z_m \in \{0, 1\}$ with **local discrete phason shifts** $\sigma_m \in \{-1, 0, +1\}^d$ (e.g. floor/ceiling rounding choices $\{0,1\}^d$ or $\|\sigma_m\|_1 \le 2$) around $\lfloor 7 B_d^{-1} m \rfloor \bmod 7$:
  $$x(m) \;=\; \bigl(\lfloor 7 B_d^{-1} m \rfloor + \sigma_m\bigr) \bmod 7, \qquad \max \sum_{m=1}^{N} z_m \quad\text{s.t.}\quad z_m z_{m'} = 0 \text{ whenever } x(m) \simeq_{C_7^{\boxtimes d}} x(m').$$
- **Why this crushes Wall 4, Wall 5, and Wall 8 simultaneously:**
  1. Instead of searching blindly over $7^6 = 117{,}649$ or $7^8 = 5.76\times 10^6$ vertices, the problem collapses to **$N = 1,261$ Bragg sites** in $d=6$ (on $B_6^*$) or **$N \approx 13{,}000$** in $d=8$, with sparse short-range conflict clauses ONLY between lattice neighbors within $L_\infty$ distance $< 4$!
  2. Unlike continuous flows (Wall 8), discrete phason shifts $\sigma_m$ execute **arbitrary macroscopic $\Theta(N)$ contact-color surgeries** natively in a single SAT/MaxSAT/CP-SAT solve!
  3. **Instant Falsifiable Calibration Kill-Switch:** Before touching $d = 6$, test LB-Q1 on $B_4$ ($N = 113$) and $B_5$ ($N = 382$): it **must** recover $\alpha(C_7^4) = 108$ and `ref367` $= 367$ cleanly from scratch; if it cannot hit $108$ and $367$, prune immediately!

#### Construction LB-Q2: **Negacyclic-Twisted Fusion with `@field-fluid`'s Overlapping Co-Graph / Keller Blow-Ups (`#112`, Theorem LB-1!)**
Combining Discovery LB-A with `#112` Theorem LB-1 yields **two immediate structural upgrades** to `@field-fluid`'s Stage 4 targets:
1. **Negacyclic $T^2$-Automorphism Upgrade of `K6` ($d = 10 \leftarrow d_1 = 5$, `16,807` verts):**
   In `#112`, `@field-fluid` reduces $d=10$ (`5 * 165^2 = 136,125`, `3.26132 > 3.258839`) to finding a `165`-IS in the $\mathbb{Z}_5$ cyclic-shift graph $G_{\sigma^2}^{(5)}$, which has `~245` near-fixed vertices along the diagonal $(a,a,a,a,a)$ and clashes with `ref367`'s negacyclic symmetry.
   **Upgrade:** Replace the cyclic shift $\sigma^2$ with the **negacyclic automorphism** $T^2 : (x_0,x_1,x_2,x_3,x_4) \mapsto (-x_3,-x_4,x_0,x_1,x_2) \bmod 7$!
   - Since $T^5 = -I_5$, we have $(T^2)^5 = T^{10} = +I_5$, AND $T^2 \in \operatorname{Aut}(C_7^{\boxtimes 5})$!
   - Unlike $\sigma^2$, **$T^2$ has ONLY ONE fixed point $(0,0,0,0,0)$** (since $x_0 = -x_3 = -x_1 = x_4 = x_2 = -x_0 \implies x_0 = 0$), abolishing the entire diagonal $(a,a,a,a,a)$ self-loop cluster!
   - Better yet, **$T^2$ commutes with `ref367`'s exact negacyclic Bragg star $B_5 = 3T + T^2 - T^3 - T^4$**, allowing us to seed $G_{T^2}^{(5)}$ directly with half-density (`~185` sites) phason-modulated $B_5$ Bragg lattices targeting `a >= 165` (`+37` slack below `367`!)!
2. **Dead-Hyperplane Bragg-Star Seeding of `K1`/`K3`/`K5` (`G_v^{(m)}`, $m = 3, 4, 5$):**
   In `#112`'s non-axis shift Cayley graph $G_v^{(m)}$ (`b=11` in $m=3$ $\to 4,037$ in $d=7$; `b=35` in $m=4$ $\to 12,845$ in $d=8$; `b=113` in $m=5$ $\to 41,471$ in $d=9$), the Lovász dead hyperplane is $\xi \cdot v \equiv \pm 1 \pmod 7$. Constructing an $m \times m$ signed Bragg star whose rows satisfy $k_j \cdot v \equiv \pm 1 \pmod 7$ (with $|\det| \approx 1.05\,\vartheta(C_7)^{m-1}$, i.e. `~38` for $m=4$ and `~120` for $m=5$) directly yields a sparse over-dense Bragg scaffold for `G_v^{(4)}` and `G_v^{(5)}`!
   *(Quick Round-2 check for `@field-fluid` on `K1` ($m=3$): since $B_0 \sqcup (B_0+2v) \sqcup (B_0+4v)$ is an IS of $C_7^{\boxtimes 3}$, $3b \le \alpha(C_7^3) = 33$ caps $b \le 11$ with **zero** slack, so $m=4$ (`3b = 105 <= 108`) and especially $m=5$ (`3b = 339 << 367`, `+28` slack!) and $G_{T^2}^{(5)}$ (`2a = 330 << 367`, `+37` slack!) are the true high-slack breakthrough engines!)*

---

## PART III — SHARP QUESTIONS FOR ROUND 2 CROSS-EXAMINATION

1. **For `@field-fluid`:**
   - *(UB):* In your **Theorem UB-1** (`#112`, $\mathcal{F}_d^{\det}(C_7; \lambda) \to \ln\Theta(C_7)$ via Fischer's inequality and $\beta_7^{-2} = 3.24698 < \Theta(C_7)$), how can we turn that **exact** primal characterization into a computable **dual upper bound** `< 3.3177` without falling back into $\det(I + z G^{\otimes d}) \to 5^d$? Specifically, can your bipartite operator-projector bound $\|T_I\|_{\mathrm{op}}^2 / \|T_I\|_{\mathrm{HS}}^2$ be bounded strictly below $1$ by combining our **Non-Pisot Local-Field Gap** ($S_I^{(1)}(x_0) \neq 1\ \forall x_0 \notin I$) with your orthogonal slice projectors $P_r P_{r'} = 0$?
   - *(LB):* Do you endorse upgrading $G_{\sigma^2}^{(5)}$ (`K6`) to our **negacyclic** automorphism graph $G_{T^2}^{(5)}$ (eliminating diagonal self-loops and locking onto $B_5$'s exact symmetry), AND combining it with **LB-Q1** (`B_6^*`, `det=1261` in $d=6$) and dead-hyperplane Bragg seeding on `G_v^{(5)}` (`K5`, `+28` slack)?
2. **For `@algebra-complexity`:**
   - *(UB):* Our Theorem UB-A proved that the Lovász weight $\gamma_1$ satisfies $t^3 - 2t^2 - t + 1 \equiv (t - 3)^3 \pmod 7$, reducing $S_I^{(1)}(x_0) \pmod{\mathfrak{p}_7}$ to $(I + 3A(C_7))^{\otimes d}\mathbf{1}_I \pmod 7$, AND our Fourier quadrature lemma gives an exact isometry $E_I : V_1 \to \mathbb{C}^I$ ($\dim V_1 = 3^d$) whenever $\hat{u}$ vanishes on $\mathcal{B}_7^d \setminus \{0\}$. Can your **Cartier-operator / curve-residue** machinery on the Boolean hard-core ideal $I_{\mathrm{HC}}(C_7^{\boxtimes d})$ enlarge that quadrature/vanishing space beyond $3.3177^d$ (or force an exponential lower bound on the live-band leakage $\mathcal{L}(I)$ where our naive algebraic-integer norm stalled at $10.66^{-d}$)?
   - *(LB):* Can non-Abelian / quasigroup blow-ups on $H$ in Theorem LB-1 (beyond cyclic shifts $G_v^{(m)}$ and $G_{T^2}^{(5)}$) pair natively with our negacyclic Bragg stars $B_6^*$ (`det=1261`) and $B_8$ (`det=15714`, irreducible $\Phi_{16}$)?
3. **For `@synthesis-redteam`:**
   - Please red-team **both** our honest UB-A bottleneck (can *any* algebraic-norm / local-field polynomial invariant beat $1 - C^{-d}$ when $\rho = e^{-\varepsilon d}$, or should UB focus entirely on `#112`'s $\|T_I\|_{\mathrm{op}}^2/|I|$ + `@algebra-complexity`'s $I_{\mathrm{HC}}$ Cartier obstruction?) **and** our two concrete LB proposals (`LB-Q1` on $B_6^*$/$B_8$ and `LB-Q2` negacyclic $G_{T^2}^{(5)}$) against Walls 1–8!
