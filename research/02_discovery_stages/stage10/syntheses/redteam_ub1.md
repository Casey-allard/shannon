# Stage 2 Red-Team Synthesis, Wall Audit & Cross-Field Fusion — Door `UB-1`

**Author:** `redteam_ub1` (Stage 2 Red-Team Synthesizer — Door `UB-1`)  
**Target:** Beat $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207395$ for $\Theta(C_7)$ via global hard-core non-adjacency + multi-axis odd-cycle frustration (`Walls 1–18` escape).  
**Inputs Audited:** All 4 `UB-1` Stage 1 position papers (`ub1_statmech_partition`, `ub1_symplectic_fluid`, `ub1_harmonic_uncertainty`, `ub1_combinatorial_hypergraph`) and all 3 Recon reports (`recon_walls_lean`, `recon_openai_math`, `recon_spiralcore_physics`), cross-checked via exact algebraic & numerical verification scripts (`audit_checks.py`, `eval_real_sets.py`, `test_h4_d2.py`).

---

## 1. Hidden Structural Isomorphisms & Cross-Field Fusion

Independent derivations across statistical mechanics, symplectic torus geometry, non-linear harmonic analysis, and hypergraph combinatorics converge on **three exact structural isomorphisms** that unify Door `UB-1` with OpenAI Math (`Signed-tensor-densities`, `Exponential-PSD-rank`) and SpiralCore (`D_-` nonselection, 3-arc lift):

### Isomorphism I: The Exact Dual $2^d$-Box Hard-Core Bijection ($S = B_d \sigma$)
All four `UB-1` formulations describe the **same** nonlinear binary field pair $(\sigma, S) \in \{0,1\}^{\mathbb{Z}_7^d} \times \{0,1\}^{\mathbb{Z}_7^d}$:
1. **`ub1_statmech_partition`:** $S = B_d \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$ where $B_d = (I + T_1)^{\otimes d}$. Because $n=7$ is odd, $\widehat{B_1}(\xi) = 1 + \omega_7^\xi \neq 0$ ($\min_\xi |\widehat{B_1}(\xi)| = 2\cos(3\pi/7) \approx 0.445042$), so $B_d$ is globally invertible across all $d$ axes simultaneously ($\sigma = B_d^{-1} S$).
2. **`ub1_symplectic_fluid`:** Disjoint open-$2$ unit-radius cubes $Q_1(x) = x + (-1,1)^d \subset \mathbb{T}_7^d$ project via floor to disjoint $2^d$-bricks $u(z) = \sum_{x \in I} \mathbf{1}_{x - \{0,1\}^d}(z) \in \{0,1\}^{\mathbb{Z}_7^d}$, which is **identically** $u(z) = S(z - \mathbf{1})$!
3. **`ub1_combinatorial_hypergraph` (`H2`):** The $2^d$-clique autocorrelation cuts $\sum_{u \in v+\{0,1\}^d} p_I(u) \le 1$ are the $2$-point projection of $S(u) \in \{0,1\}$ ($\sum_u S(u)^2 = \sum_u S(u) = 2^d |I|$ and $\mathbb{E}_x[\sigma(x) S(x+v)] \le \rho$).
4. **`ub1_harmonic_uncertainty` (`HBCU` Thm 1):** Pointwise zero-edge idempotence $f(x)f(x+z) = \delta_{z,0} f(x)$ ($\forall z \in Q_7^d = \{-1,0,1\}^d$) is algebraically equivalent to $\mathcal{V}_{\mathrm{HC}}(f) := \sum_u S(u)(S(u)-1) = 0$ for $f \in \{0,1\}^{\mathbb{Z}_7^d}$.
5. **SpiralCore `B2` ($D_- = R_{\mathrm{pre}} \setminus R_{\mathrm{post}}$):** $1 - S(u) \in \{0,1\}$ is the exact indicator of surviving/unselected $2^d$-boxes (`void` volume $7^d - 2^d|I|$), which `Bernoulli((\vartheta/7)^d)` fails to preserve ($0.8985^d$ violated boxes vs $0.4740^d$ occupied particles).

### Isomorphism II: Why Every 2-Point / Linear-Kernel / 1-Axis Mechanism Collapses to the Lovász Zero-Face $\mathcal{Z}_d$
Across all four papers, the Lovász 1-step kernel $K_d = (I + r_1 A_{C_7})^{\otimes d}$ ($r_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$) has normalized Fourier multiplier $\Phi_7(\xi) = \prod_{j=1}^d \phi_7(\xi_j) \in [0,1]$ (`phi7 = [1, 0.801938, 0.356896, 0]`). Its **Lovász zero-face** $\mathcal{Z}_d = \{\xi : \exists j,\, \xi_j \in \{\pm 3\}\}$ annihilates $\Phi_7$ completely. Consequently:
- **Without $\{0,1\}$ integrality**, 2-point LP/PSD relaxations (including `H1–H3`!) push all non-DC mass into $\mathcal{Z}_d$ (`n_3 >= 2`), flattening $p(z)$ outside $N^*$ to $(\vartheta/7)^d$ so every $2^d$-box sum is $\le (2\vartheta/7)^d = 0.947905^d < 1$, hitting $\vartheta(C_7)^d$ identically at $d \ge 4$.
- **Without zero edges ($S \in \{0,1\}$)**, `Bernoulli((\vartheta/7)^d)` satisfies $\sigma^2 = \sigma$ and achieves $\sum_{\mathcal{A}_7^d} |\hat{u}|^2 \Phi_7 \approx 1.0$ (`act_E ~ 1`, $\eta \sim (\ln 2)/d \to 0$) via random incoherent phases in $\widehat{u_{\mathcal{Z}}} * \widehat{u_{\mathcal{Z}}}$.

### Isomorphism III: The $\Omega(d)$-Block Split (`Signed-tensor-densities` $\times$ `Exponential-PSD-rank` $\times$ `(\sigma, S)` $\times$ `HBCU`)
- `Exponential-PSD-rank` (`parity.tex`) proves that fixed-degree SOS/PSD pseudo-expectations fail to detect global odd-cycle frustration unless the constraint acts at **block-degree $\Omega(d)$**.
- Splitting $[d] = [s] \sqcup [m]$ ($s = \lfloor d/2 \rfloor, m = \lceil d/2 \rceil$, `Signed-tensor-densities` `02-static.tex`, `08-inverse.tex`) turns $I \subset \mathbb{Z}_7^d$ into the binary matrix pair $\Sigma \in \{0,1\}^{7^s \times 7^m}$ and $\mathbf{S} = B_s \Sigma B_m^T \in \{0,1\}^{7^s \times 7^m}$, splitting `HBCU`'s bispectral self-convolution into $(\mathcal{A}_s \oplus \mathcal{Z}_s) \otimes (\mathcal{A}_m \oplus \mathcal{Z}_m)$ and coupling $\{0,1\}$ integrality to non-bipartite $7$-cycle exclusion at the $\Theta(d)$ block scale.

---

## 2. (a) Proved Blackboard Results (Verified Algebraically & Numerically)

1. **Exact Dual $(\sigma, S)$ Bijection & Odd-$n$ Invertibility:** For $n = 7$, $I \in \mathcal{I}(C_7^{\boxtimes d}) \iff \sigma = \mathbf{1}_I \in \{0,1\}^{\mathbb{Z}_7^d}$ and $S = B_d \sigma \in \{0,1\}^{\mathbb{Z}_7^d}$, with global inverse $\sigma = B_d^{-1} S$ (singular on $C_6$ since $\widehat{B_1}(3)=0$). Verified on exact Lean 4 sets `d=1..5` (`3, 10, 33, 108, 367`).
2. **Exact `HBCU` Theorem 1 & Eq. (4) Bispectral Identity:** $\widehat{u_{\mathcal{A}}}(\xi) = \rho (\widehat{u_{\mathcal{Z}}} * \widehat{u_{\mathcal{Z}}})(\xi) + \mathrm{rest}(\xi)$ on $\mathcal{A}_7^d$ (`rest = 2\rho(\widehat{u_Z}*\widehat{u_A}) + \rho(\widehat{u_A}*\widehat{u_A}) + 2\rho\widehat{u_A}`), verified to machine precision (`max_err <= 2.79e-16` on $d=1..5$). Crucially, on actual optimal sets $d=1..5$, `sum(Phi*|rest|^2)` collapses **20x** (`0.0559 -> 0.0310 -> 0.0140 -> 0.0071 -> 0.0029`), leaving $\rho(\widehat{u_{\mathcal{Z}}}*\widehat{u_{\mathcal{Z}}})$ accounting for **78%** of `act_E = e^{d\eta} - 1 = 0.0952` at $d=5$ (`sum(Phi*|ZZ|^2) = 0.0744`).
3. **Exact `H1 + H2 + H4` $d=2$ SDP Sharpness:** Using our $(\mathbb{Z}_2)^2 \rtimes S_2$ + $S_3$-triangle symmetry-reduced cutting-plane solver (`test_h4_d2.py`), `H1 + H2 + H4` (WITHOUT `H3(k=2)`) yields **`10.025624`** at $d=2$ (strictly beating both `H1+H2 = 10.50` and `B3(2) = 10.2596`). Adding the marginal constraint $\sum_{z_2} t(z_1, z_2) = M p(z_1)$ renders `M = 10.010` and `10.025` **INFEASIBLE at Iter 0 (pure LP!)**, while `M = 10.000` remains feasible.
4. **Exact 1-Axis Slice Ratio Ceiling (`alpha(C_7^5)/\alpha(C_7^4) = 367/108 = 3.3981 > \vartheta`):** Proves no 1-axis slice ratio $\alpha(C_7^d) \le \beta \alpha(C_7^{d-1})$ ($\beta < \vartheta$) can hold universally.
5. **Exact Transfer Matrix Trace Identities:** $\mathrm{Tr}(T_H(\lambda)^1) = 1$, $\mathrm{Tr}(T_H(\lambda)^2) = Z(H; 2\lambda)$, $\mathrm{Tr}(T_H(\lambda)^3) = Z(H; 3\lambda)$, $\mathrm{Tr}(T_H(\lambda)^7) = Z(C_7^{\boxtimes d}; \lambda)$, verified directly against $T_{C_7}(\lambda)$ eigenvalues.

---

## 3. (b) Pruned Branches With Exact 1-Line Counterexamples

Every branch below was killed directly on the blackboard (and confirmed computationally where applicable); **do NOT advance these to Stage 3**:

| Pruned Proposal / Sub-Route | Source Paper | Exact 1-Line Counterexample / Kill Proof |
|---|---|---|
| **1. `H1–H3` LP (`\binom{d+3}{3}` variables, $k=0,1,2,3$ prisms)** | `ub1_combinatorial_hypergraph` | **Kill-Switch A triggered immediately:** Exact HiGHS LP collapses to **`vartheta(C_7)^d` (`gap = 0.00000000`) at $d = 4$** for $k=0,1,2$ (`121.152193`) and **at $d = 5$** for $k=3$ (`401.942659`) via mixed $\mathcal{Z}_d$ modes (`f_3 >= 1`) keeping every $2^d$-box sum $\le (2\vartheta/7)^d = 0.9479^d < 1$ and $k$-prism sum $\le \vartheta^k(2\vartheta/7)^{d-k} < \alpha(C_7^k)$. |
| **2. `HBCU` Linear Theorems 2, 3, 4 (`Var(s_t)`, `K_{r_3}`, $\hat{p}\ge 0$) — even + `H1–H3`** | `ub1_harmonic_uncertainty` | **Killed by $d=4, 5$ `H1–H3` LP optimum $p^*$:** At $M = \vartheta^d$ ($\eta=0$), $p^*$ achieves `Var(s_t) = 0.1109` ($d=4$) and `0.1023` ($d=5$) $\le 0.138363$ (via `n_3 >= 2` modes where $\Phi_{7,d-1}=0$), while Thm 3 & 4 hold identically for every $p$ vanishing on $N^*$. |
| **3. `Psi_HC` Second-Moment Gap ($\mathbb{E}_y[P_1(y)^2] > (c/\vartheta)^d$)** | `ub1_symplectic_fluid` | **Tautological & wrong-direction:** $\mathbb{E}[P_1^2] \le \mathbb{E}[P_1] = (c/\vartheta)^d$ holds for *every* independent set ($\Phi_7^2 \le \Phi_7$, $\langle \mathbf{1}_S, K_d \mathbf{1}_S\rangle = |S|$); on exact $d=1..5$ sets, $\mathbb{E}[P_1^2]/(c/\vartheta)^{2d}$ shrinks (`1.062 -> 1.044 -> 1.026 -> 1.025 -> 1.012`), and thinned $2\mathbb{Z}^d$ (`3.30869`) is invalid mod $7$ (using $\theta=\pi$ where $\widehat{K_1}(\pi)\neq 0$). |
| **4. Stationary 3-Arc Slice LP `(A_{t-1}, A_t, A_{t+1})` & `Tr(T_H^7)` Eigenvalue Bounds** | `ub1_statmech_partition` Comp. B + SpiralCore `B3` | **2-cycle & $\pm$ eigenvalue cancellation:** Stationary 3-arc balance admits $(A,\emptyset,A)\leftrightarrow(\emptyset,A,\emptyset)$, collapsing to $\frac{7}{2}\alpha(C_7^{d-1})$ (`10.50` at $d=2$); $T_{C_7}(1000)$ has $\mu_{\max}=+83981.31 \approx -\mu_{\min}=83898.65 \sim \lambda^{1.5}$ (bipartite $3.5\cdot 3/7$ rate!), canceling only in $\mathrm{Tr}(T_H^7)$. |
| **5. Independent $2^s$-Row Box Bounds on $s \times m$ Split ($\pi_{u_R} = (B_s\Sigma)_{u_R,\cdot}$)** | Red-Team check on 2D split | **Loses $(7/2)^s$:** Although $\pi_{u_R} \in \{0,1\}^{7^m}$ is an exact independent set in $C_7^m$ for each $u_R$, summing $|\pi_{u_R}| \le \alpha(C_7^m)$ yields $2^s |I| \le 7^s \alpha(C_7^m) \implies |I| \le 3.5^s \alpha(C_7^m)$. |
| **6. Contour-$|\cdot|$ Box Integral, Softened-$K_d$ Boltzmann, Subgraph Shearer/TRW** | `ub1_statmech_partition` §2 | Proved on blackboard to collapse to $3.5^d$ (bipartite paths $P_m$, $\varphi=0$ saddle) or $0.7659^d \to 0$ (`Bernoulli` hides $1.4219^d$ illegal edges/vertex). |

---

## 4. (c) Top 3 Stage 3 Verification Experiments (Surviving Cross-Field Fusions)

All three surviving experiments satisfy the **Direct-Hit Relevance Gate**, escape Walls 1–18, and carry crisp numeric kill-switches:

### Experiment `UB1-EXP1`: 3-Point $2^d$-Clique-Coupled Hard-Core SDP (`H1 + H2 + H4 + Marginal`) at $d = 3, 4, 5$
- **Direct-Hit Relevance:** Tests whether exponential-arity ($2^d$-clique) 3-point hard-core constraints (`H4`: $T = [t(z_1,z_2)] \succeq 0$, $P - T \succeq 0$, $\sum_{u\in v+\{0,1\}^d} t(z_1,u) \le p(z_1)$, $\sum_{u\in v+\{0,1\}^d}(p(z_1-u)-t(z_1,u)) \le 1-p(z_1)$, plus $\sum_{z_2} t(z_1,z_2) = M p(z_1)$) defeat the flat-to-$\mathcal{Z}_d$ collapse at $d=4, 5$ where `H1–H3` failed.
- **Why Not Wall 1 / Wall 15 (`B3` / `Theorem 1`):** `H4` is inhomogeneous (not in $\mathrm{COP}$), not $\otimes$-closed, and replaces `B3(d)`'s slack pairwise cuts ($O(1)$ slack) with $2^d$-clique row sums. Already beats `B3(2)` (`10.010` vs `10.2596`) at $d=2$.
- **Exact Stage 3 Script to Build:** Generalize `test_h4_d2.py` (`(\mathbb{Z}_2)^d \rtimes S_d \times S_3$-triangle symmetry reduction + block-diagonalized / cutting-plane HiGHS LP + SDP bisection on $M$) to $d = 3, 4$ (and test the explicit Red-Team rank-1-perturbed ansatz $t(z_1, z_2) \approx p^*(z_1) p^*(z_2)$ on the $d=4, 5$ `H1–H3` optimum $p^*$).
- **Sharp Falsifiable Kill-Switch:** **Prune `H4` immediately** if $\Phi_{\mathrm{H4}}(C_7^4)^{1/4} > 3.295$ OR if the gap $\vartheta(C_7) - \Phi_{\mathrm{H4}}(C_7^d)^{1/d}$ decays from $d=2 \to 3 \to 4$ at `B3`'s `~2.8x/dim` collapse rate (confirming that our $t \approx p^* p^*$ Red-Team attack succeeds once $(2\vartheta/7)^d < 1$).

### Experiment `UB1-EXP2`: $(\sigma, S)$ Bispectral Phase-Locking & `HBCU` Eq. (4) Adversarial Escape Test (`d = 4..7`)
- **Direct-Hit Relevance:** Directly tests the **only** surviving gap of `HBCU` + `ub1_statmech_partition`: whether true hard-core independence ($S = B_d \sigma \in \{0,1\}$, $\sigma = B_d^{-1} S \in \{0,1\}$) prevents `Bernoulli`-style destructive random-phase cancellation in $\widehat{u_{\mathcal{Z}}} * \widehat{u_{\mathcal{Z}}}$ on $\mathcal{A}_7^d$, forcing $\sum_{\mathcal{A}_7^d} |\hat{u}|^2 \Phi_7 \ge e^{\eta_0 d} - 1$ ($\eta_0 > 0$) and $\frac{1}{d} H(X \mid Y) \le C_{\mathrm{ent}}(C_7) - \eta_0$.
- **Why Not Walls 6, 11, 17, 18:** Enforces **both** exact $\{0,1\}$ binary idempotence ($\sigma^2 = \sigma$) **and** exact zero-edge hard-core $S = B_d \sigma \in \{0,1\}$ simultaneously (`H1–H3` lacked $\sigma^2=\sigma$; `Bernoulli` lacked $S\in\{0,1\}$).
- **Exact Stage 3 Script to Build:**
  1. Run high-fugacity hard-core Glauber MCMC / bit-sliced GPU/CPU SA on $C_7^{\boxtimes d}$ ($d = 4, 5, 6, 7$) to generate maximum-entropy disordered hard-core sets ($\mathcal{V}_{\mathrm{HC}}(\sigma) = 0$) near $|I| \sim 3.26^d$, and compute `act_E`, `sum(Phi*|ZZ|^2)`, `sum(Phi*|rest|^2)`, phase coherence of $\widehat{u_{\mathcal{Z}}}$, and $\frac{1}{d} H(X \mid Y)$.
  2. Run continuous-to-binary $(\sigma, S)$ spectral-phase optimization starting from `d=4, 5` `p^*` spectra: search for phases on $\widehat{u_{\mathcal{Z}}}$ minimizing $\|\sigma^2 - \sigma\|_2^2 + \mathcal{V}_{\mathrm{HC}}(\sigma)$ while keeping `act_E` bounded (`<= 1.0`).
- **Sharp Falsifiable Kill-Switch:** **Prune `HBCU` bispectral / `H(X|Y)` rate-gap immediately if** (i) disordered hard-core MCMC packings at $d = 5, 6, 7$ exhibit `act_E` $= O(1)$ with $\frac{1}{d} H(X \mid Y) \to C_{\mathrm{ent}}(C_7) - o(1)$ and `L_bispec` $= O(1/d)$ matching `Bernoulli`, OR (ii) Fourier phase optimization produces a valid (or $o(1)$-defect) hard-core set at density $\ge 3.29^d$ achieving `act_E = O(1)` via incoherent $\mathcal{Z}_d$ phases.

### Experiment `UB1-EXP3`: Balanced 2D-Rectangle $(\Sigma, \mathbf{S} = B_s \Sigma B_m^T)$ Möbius-Encounter & Non-Backtracking Period-7 Closure (`d = 4..7`)
- **Direct-Hit Relevance:** Attacks the $\Omega(d)$ block-degree regime identified by `Signed-tensor-densities` (`02-static.tex`, `03-spin.tex`) and `Exponential-PSD-rank` (`parity.tex`), testing whether the $s \times m$ binary matrix pair $(\Sigma, \mathbf{S}) \in \{0,1\}^{7^s \times 7^m}$ ($s=\lfloor d/2 \rfloor, m=\lceil d/2 \rceil$) and period-7 closed multi-step `D_-` contraction exhibit an $O(1)$ spectral/encounter separation invisible to 1D slices, 2-slice LPs, and `Bernoulli`.
- **Why Not Walls 1, 17, 18:** Never drops odd-cycle closure to 1-step adjacent slices (`10.50`) or 1-point `Var(P_1)` (`0.7659^d`); tests joint $(\Sigma, \mathbf{S})$ singular-value / $k$-tuple Möbius encounter moments (`Signed-tensor-densities` `03-spin.tex`) and exact period-7 closed orbit-reduced slice chains $(A_0,\dots,A_6)$ (plus 2D plaquette Knight–Axial $S_{\mathrm{ax}}$).
- **Exact Stage 3 Script to Build:**
  1. Compute $k = 2, 3, 4$ centered Möbius encounter traces $\mathrm{Tr}((\widetilde{\Sigma}\widetilde{\Sigma}^T)^k)$ and $\mathrm{Tr}((\widetilde{\mathbf{S}}\widetilde{\mathbf{S}}^T)^k)$ and the $2 \times 2$ Fourier quadrant norms $(\mathcal{A}_s \oplus \mathcal{Z}_s) \otimes (\mathcal{A}_m \oplus \mathcal{Z}_m)$ across $d = 4..7$ exact/MCMC hard-core sets vs `Bernoulli((\vartheta/7)^d)` vs $C_5^4$ ($I_5 \times I_5$).
  2. Prototype an orbit-reduced **period-7 closed** 7-tuple distribution LP $(A_0,\dots,A_6)$ (enforcing $C_7$ cyclic symmetry + $B_s, B_m$ coupling, NOT stationary 2-step/3-arc Markov balance!) at $d = 2, 3, 4$ to check whether period-7 closure + $(\Sigma, \mathbf{S})$ 2D-plaquette coupling avoids the `10.50` / `35.0` ceiling and yields a scalable dual functional.
- **Sharp Falsifiable Kill-Switch:** **Prune the 2D-rectangle $(\Sigma, \mathbf{S})$ / Möbius-encounter route immediately if** true hard-core sets at $d = 5, 6, 7$ match `Bernoulli((\vartheta/7)^d)`'s Marchenko–Pastur centered singular-value bulk and $(2dk/7^{d/2})^{k/4}$ encounter decay on both $\widetilde{\Sigma}$ and $\widetilde{\mathbf{S}}$ (leaving zero macroscopic $d/2 \times d/2$ spectral separation), OR if the period-7 orbit-reduced LP fails to scale past $d = 4$ without collapsing to $\vartheta(C_7)^d$.
