# Prior Barriers & Authoritative Frontier Index (`upper_attack_v6`)

Do NOT repeat or re-test any closed barrier below unless introducing a strictly stronger, structurally distinct mechanism that explicitly evades the documented obstruction.

---

## 1. Authoritative Verified Frontier (`/home/callard/shannon/ShannonC7/`)
- **$\Theta(C_7)$:** $3.258839180620259 \le \Theta(C_7) < 3.317667207395$ (`Wave25Lower.lean` $d=330$, `W2BLower.lean` $d=660$ at `3.258838151461088`; `LovaszC7.lean` $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394096$).
- **$\Theta(C_7^c)$:** $2.036699207167477 \le \Theta(C_7^c) \le 1 + \sec(\pi/7) \approx 2.109916264175$ (`ComplementLower.lean` $d=140$).
- **Complement Product:** $\Theta(C_7 \boxtimes C_7^c) = 7$, and $\alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ strictly for every finite $d \ge 1$.
- **Continuous Torus Equivalence:** $\Theta(C_7)$ equals the unit-cube ($L_\infty$) packing capacity on $(\mathbb{R}/3.5\mathbb{Z})^d$ (`ContinuousTorusAndCatalytic.lean`).
- **Finite Powers:** $\alpha(C_7)=3$, $\alpha(C_7^2)=10$, $\alpha(C_7^3)=33$, $108 \le \alpha(C_7^4) \le 113$ (pure-kernel Lean $\le 114$), $367 \le \alpha(C_7^5) \le 395$ (Lean $\le 399$), $\alpha(C_7^{10}) \ge 134{,}753$, $\alpha(C_7^{20}) \ge 18{,}184{,}254{,}657$.

---

## 2. Hard-Closed Conic, Algebraic & Quantum Families (`search/upper/UPPER_RESEARCH_REPORT.md`, `M6_3_UPPER_REPORT.md`)
1. **Conic / SDP Hierarchy:** Any $\otimes$-closed PSD / copositive / Schrijver $\vartheta'$ / Szegedy $\vartheta^+$ / Lasserre / SOS conic relaxation collapses to $\ge \vartheta(C_7) \approx 3.3176672$.
2. **Associative Algebras & Standard Ranks:**
   - Any associative algebra rank, Clifford / octonion rank, cellular sheaf PSD, $S=2$ SFT, CW slice- or partition-rank bound.
   - $k=1,2$ universal Haemers minrank ($\ge 3.5$ or $\ge 11^{1/2}$? No, $H_f^\mathbb{R}(C_7) = 7/2$); $k=3$ $\mathbb{F}_2$ Haemers minrank; projective rank / fractional Haemers $H_f^\mathbb{R}(C_7) = 7/2 = 3.5$.
3. **Vrana Probabilistic Simplex Collapse (Barrier B2):** Any $\mathrm{Aut}(G)$-invariant Jensen-concave functional on $\Delta(V)$ of a vertex-transitive graph is maximized at uniform $1/|V|$, collapsing $\exp(E_{\mathrm{TH}}) = \vartheta$, $\exp(E_{\mathrm{QSTAB}}) = \bar{\chi}_f = 3.5$, $\exp(E_{\mathrm{TH}_{0.5}}) = 3.407614$.
4. **Lexicographic Blowup $\vartheta$ (Barrier B3):** $\vartheta(C_7[\bar{K}_s]) / s = \vartheta(C_7)$ identically for all $s \ge 1$ (same for $\vartheta'$).
5. **Quantum / Spectral Barriers:**
   - **Petz Rényi $\alpha \ge 1/2$ (Barrier B4):** $\Theta_\alpha^{\mathrm{Petz}}(G) \ge \vartheta(G)$ for all $\alpha \ge 1/2$.
   - **Wang–Duan $\Upsilon(G)$:** Equals $\bar{\chi}_f(G) = 3.5$ on classical channels.
   - **Multi-letter $\xi_{\mathrm{NPA}}^{(1+E)}$:** Evaluates to $3.5$ on $C_7$ and $(C_7^{\boxtimes 2})^{1/2}$.
   - **$\mathbb{Z}_7$-circulant 3-tensor Sinkhorn / DFT (Barrier B1):** Min 3-mode Sinkhorn $F_{(1/3,1/3,1/3)} = 245^{1/3} \approx 6.257325$ (and $7.0$ generically); 4-mode quantum Sinkhorn on $T_{\mathrm{cl}}^{(4)} \to 7.0$, $T_{\mathrm{cc}}^{(4)} \to 4.0$.

---

## 3. Closed `discovery_v5` Stage 2 Mechanisms (M1–M6) (`research/discovery_v5_archive/stage2_upper_report.md`)
- **M1 (Boolean $1_S^2=1_S$ single-step CS):** Finite $d=1$ gives $\alpha=2$ on $C_5, C_7^c$ (fails soundness); asymptotic CS moment factor $n\sqrt{w_0 \sum w^2} > 1$ is exponentially slack.
- **M2 (Bonami–Beckner / Diaconis–Saloff-Coste Level-$k$ + Hoffman):** Yields $6.972226$ on $C_7$; $x\log(1/x) \gg x$ as $x = k/d \to 0^+$ defeats negative-eigenvalue cancellation.
- **M3 (Continuous Torus Blichfeldt / Brunn–Minkowski Halo / 1D Fiber-Gap):** $\mathbb{Z}^d$ shift-averaging forces $M(B) \ge \mathrm{Vol}(B)$ for any non-wrapping $B \subset \mathbb{R}^d$, locking rate at $\ge L = 3.5$.
- **M4 (Multi-scale Circulant Discretization $C_{7m}^{(2m-1)}$):** $\vartheta(C_{7m}^{(2m-1)}) = \vartheta(C_7)$ identically for all $m \ge 1$, and $C_7^c$ locks at $2.109916$.
- **M5 (Hypergraph-Container / Shearer Clique-Cover Entropy):** Maximal cliques of $C_7^{\boxtimes d}$ are $K_2^{\boxtimes d}$, converging asymptotically to $\bar{\chi}_f(C_7) = 3.5$.
- **M6 (3-Tensor Injective Spectral Norm $\|T\|_\sigma^{2/3}$):** Yields $C_5 = 2.0 < \sqrt{5}$, $C_7^c = 2.000004$, and fails $\otimes$-submultiplicativity ($\|\epsilon \otimes \epsilon\|_\sigma = 1.1547 > 1$).

---

## 4. Key Quantitative Tools & Structural Barriers from `discovery_v5`
1. **Exact Active-Mode Conservation Law** (`stage1_spectral_report.md`):
   For any independent set $S \subset C_7^d$ with $\rho_d = |S|/\vartheta(C_7)^d$ and $\mu = 1_S/|S|$:
   $$\frac{1}{|S|} \sum_{\omega \in \{0,\pm 1,\pm 2\}^d \setminus \{0\}} (0.801938)^{n_1(\omega)} (0.356896)^{n_2(\omega)} |\hat{1}_S(\omega)|^2 = 1 - \rho_d, \qquad \sum_{\omega \in \mathcal{A}\setminus\{0\}} \left(\frac{\lambda_1}{2\lambda_0}\right)^{n_1}\left(\frac{\lambda_2}{2\lambda_0}\right)^{n_2} |\hat{\mu}(\omega)|^2 = \frac{1-\rho_d}{\rho_d}.$$
   - **Extensive vs. Constant Slack:** Proving $\rho_d \le 1 - c_0$ is NOT enough to beat $\vartheta(C_7)$ asymptotically; one must force exponential growth $(1-\rho_d)/\rho_d = \Omega((1+\varepsilon)^d)$ (witnesses $S_1..S_{10}$ stay in $0.095..0.199$).
   - **Kernel Dominance:** Optimal packings concentrate $92.0\%\,(d=5) \to 99.33\%\,(d=10)$ of total Parseval mass in $\{\pm 3\}$-kernel modes ($m_3 \ge 1$) and suppress $\{0,\pm 1\}^d \setminus \{0\}$ to $0.052\%\,(d=5)$ and $0.002\%\,(d=10)$.
2. **Complement-Product Lock:** Any $\boxtimes$-submultiplicative graph functional $\varphi$ with $\varphi(C_7) < \vartheta(C_7)$ **must** satisfy $\varphi(C_7^c) > 7/\vartheta(C_7) \approx 2.109916264$ (intentionally giving up tightness on $C_7^c$).
3. **Explicitly Open Corners Worth Attacking:**
   - **Direct asymptotic $C_7^d$ non-multiplicative proofs** (exempt from the single-letter $\varphi(C_7^c)$ lock, provided they do NOT falsely refute $\Theta(C_5)=\sqrt{5}$ or $\Theta(C_7 \boxtimes C_7^c)=7$).
   - **$\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \le 36$** over $\mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}, \mathbb{C}$ ($36^{1/3} \approx 3.3019 < \vartheta(C_7)$; consistent with $36 \cdot 27 = 972 \ge 343$).
   - **Non-circulant / asymmetric tensors at $k \ge 2$** and **asymmetric quantum functionals / Sandwiched Rényi $\widetilde{\Theta}_\alpha$ at $\alpha \in (0, 1/2)$ or $k \ge 2$**.
   - **Non-multiplicative / catalytic / statistical-physics / topological / wrapping-torus mechanisms** that escape $\mathbb{Z}^d$ shift-averaging Blichfeldt and single-step hypercontractivity.

---

## 5. Newly Closed Dead Ends (Generation 1 Verified No-Go Theorems)
1. **All 2-Tensor Minranks on $C_7^{\boxtimes k}$ (`spectrum` Thm 1):** $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}) \ge \lceil (7/2)^k \rceil$ over EVERY field $\mathbb{F}$ (in particular $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 49 > 36$).
2. **All Catalytic 2-Tensor Minranks (`spectrum` Thm 1 + `wild` W0.3):** $(\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)/\Theta(H))^{1/k} \ge 3.5$ for EVERY catalyst $H$, $k \ge 1$, $\mathbb{F}$.
3. **All CQ Rényi Graph Bounds (`spectrum` Thm 2):** $\Theta_\alpha^{\mathrm{Petz}}(G) \ge \vartheta(G)$ for ALL $\alpha > 0$, $\widetilde{\Theta}_\alpha(G) \ge \vartheta(G)$ for ALL $\alpha \ge 1/2$, and $\widetilde{\Theta}_\alpha(\overline{K_2}) < 2$ violates soundness for $\alpha \in (0, 1/2)$.
4. **All Slice-Rank / CLP / Strassen $\rho^\theta$ / CVZ $F_\theta$ / `BCW` Cores on $\mathcal{T}$-Fitting $s$-Tensors (`spectrum` Thms 8, 9):** Universal Peeling–Haemers Collapse forces $\ge H_f(C_7) = 3.5$.
5. **Family 379 Pure Wire-Network Euclidean Tensor Prices (`fourier` Thm D4, `spectrum` Thm 6, `wild` Thm W3.1):** Any connected $H_{\mathrm{fit}}$-fitting pure wire-network embedding of $G[\overline{K_b}]$ into Euclidean sites $S \subset \mathbb{R}^D$ (including arbitrary Steiner sites $Z$) is lower-bounded via Crofton cut-integrals by $H_f^{\mathbb{F}}(G) = 3.5$ on $C_7$.
6. **Retired Direct $C_7^d$ Candidates:** Global $\kappa_{\mathrm{KL}}/\kappa_2$ (`S5^{wr k} -> O(1/k)`), pointwise Galois norm `|g_1-1|`, pointwise boundary-contact cap $\Delta_S$, Heavy–Light transfer involution (all-Light `LLLLLLL` extremal slices), bare Prop W2.2 4-point LP (principal Lasserre-2 submatrix, feasible at $d=2, N=10.5$), and raw Hirschman excess entropy $\Delta H/d$ (ghosts $p^*$ exceed $S_{10}$).

---

## 6. Newly Closed Dead Ends (Generation 2 Verified No-Go Theorems)
1. **Partition-Rank & Border-Partition-Rank on $\mathcal{T}$-Fitting Tensors (`spectrum` Thm 10):** $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \le \mathrm{pr}_{\overline{\mathbb{F}}}(T) \implies H_f^{\overline{\mathbb{F}}}(G) \le \widetilde{\mathrm{pr}}/b \le \underline{\mathrm{pr}}/b$ over every characteristic ($\ge 3.5$ on $C_7$).
2. **Complete OpenAI Family 379 Closure on $\mathcal{T}$-Fitting Tensors (`wild` Thm W5.1 + `spectrum` Thm 11 + `red-team` Thm R-F379):** Single shared-label hypergraph networks $\Delta_A(q_A)$, Steiner sites $Z$, Zariski border closures, exact catalysts, AND arbitrary $m$-summand ordinary sums / shifted-crossing sums (`thm:crossing`) all collapse to $\ge H_f(C_7) = 3.5$ (plus CPIC single-network closure directly over $\mathbb{F}$). Only approximate nonzero-error catalysts (`eq:catalyst-gap`) or non-$\mathcal{T}$-fitting weakly-fitting tensors evade R-F379.
3. **Universal $(1,1,1)$ Weakly-Fitting 3-Clique-Cover Theorem (`spectrum` Thm 12):** Forces $\bar{\chi}(G) \le 3$ over every field $\mathbb{F}$; $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7) = \mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$.
4. **Global Fixed-Radius `Biv-GKB` Hybrid LPs (`wild` Prop W6.1b, Prop W7.1, `oracle` W2-P1):** Exact subcube filter $\mathcal{P}_{\mathrm{subcube}}^{(d)} \equiv \mathcal{K}_d$, and while `Biv-GKB` kills finite $d=4,5$ super-ghosts (`121.0229`, `401.9169`), slack decays exponentially (`0.0958 -> 0.000064`) to $\vartheta(C_7)$ asymptotically.

---

## 7. Generation 3 Verified Closures & Phase Barriers
1. **$\kappa = 0.25$ Zero-Drop Plateau (`spectrum` Thm S3' + `oracle` `#39`, `#44`):** $\Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1$ for ALL $\kappa \in [0, 0.25]$ via certified pure-kernel $U_{8,2} \le \mathbb{F}_7^8$ (`2.10e-12`). No density or single-step $r=1$ bound on the first `53.6%` of the critical window can force a drop; the obstruction lives exclusively in **$\kappa \in (0.25, 0.383701]$**.
2. **Retired Algebraic Corners:** Coherently oriented / 1D Family 379 approximate catalysts (`spectrum` Thm S5', with explicit $k=2$ `SWAP` counterexample); Petersen-10 `wsr` (`oracle` `G3-S2`: $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10})$).
3. **Retired Gen 3 Sub-Mechanisms:** Bipartite 2-slice Thm G6 on $\kappa \le 0.25$ (`+5.496%` interior ceiling); raw $\Delta Y = A_U$ in Thm G7; raw 30-orbit `(13, 8)` Zonotope B&B (`1.1e16` nodes) & black-box MacWilliams MILP.
4. **Banked Positive Tools for Gen 4:** Exact capacity equivalence $\Psi_{C_7}^{(\mathrm{lin})}(\kappa) < 1$ at ANY $\kappa \in (0.25, 0.383701] \iff \Theta_{(\mathrm{lin})}(C_7) < \vartheta(C_7)$; `Thm S4+` (spectral-sublevel collapse + Parseval edge-energy $\kappa_{\mathrm{var}} = 0.246634$ + block-tensorized shifted dual); `Thm G8(a)-(d)` (3-color lemma, sharp $C_7^c$-cosine floor, multivariate sublevel exclusion, deterministic edge-distance variance); `Thm G9` ($\mathrm{Simp}_7(s)$ frustration for $s=3,5$ only + extensive $\mathrm{Hex}_7^{\boxtimes t}$ decay); `Thm W9.1` (universal intermediate-step Hilbert-loop conservation); `Thm W9.2` ($m_{\min}^{\mathrm{prod}}(r) \ge \lceil 1.95456166\,r\rceil$); `Thm W9.3` (Abelian $q$-lift monodromy rigidity $\delta \ge \eta/(2C_0)$).

---

## 8. Generation 4 Verified Closures, Pinpoints & No-Go Boundaries
1. **Pure-Kernel Linear Subspace Cutoff (`fourier` Cor G13b):** $\kappa_{\mathrm{pk}}^* = 1/3$ exact — ZERO pure-kernel subspaces exist in $\kappa \in (1/3, 0.383701]$ (instantly closing `(8, 3)` pure-kernel UNSAT), and $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ everywhere in $\kappa > 1/3$.
2. **Weight-1 Pole Ceiling on Pure PSD $t^*(U)$ & Convex 2-Point Mixtures (`fourier` G10(d), `spectrum` Thm S9, `fourier` Prop G14):** The weight-1 coset $\xi_0 = (3,0,\dots,0)$ drives $t^*(U) - c_1 = O(7^{-(\kappa_c-\kappa)n})$ on high-$d(W)$ subspaces, and any 2-point convex mixture enforcing $\widehat{K}(\xi^{(1)}) = 0$ satisfies $\widehat{K}(0) < (1+2c_1)^n$ and stays stuck at `1.0000` on `|Z|>0` (only non-log-convex Radial LP or negative-tail Schrijver Water-Filling `Thm S10` breaks `|Z|>0`).
3. **Parity-Check Dropping Barrier (`red-team` `#52`, `fourier` Thm G11'):** High $d_{\mathrm{edge}}(U)$, high $d(W)$, and $\mathrm{Var} = e^{-\Omega(n)}$ do NOT automatically imply `G11-Conj` without forbidding an embedded $\varepsilon n$-dim zero-coset subspace $L \subseteq \mathcal{Z}(W)\cup\{0\}$.
4. **Direct-Product Scope Boundary (`wild` Thm W11.3, `oracle` `#54` `G4-D2`):** Direct-product Caro–Wei ceiling (`0.9042` at $d=2$) is shattered by twisted blowups $H \subseteq C_7^c \times K_q$ (`0.99994` at $d=2, q=4$; `1.00000` at $d=3, q=6$); loopless fiber-union decay requires $\bar{d}_{\mathrm{union}}(H) < \vartheta(C_7)^r - 1$.

---

## 9. Generation 5 Verified Closures & Sealed Families (`gen5/redteam/gen5_final_verdict.md`)
1. **Multi-Letter $\mathfrak{P}$-adic Block Polynomials (`fourier` Thm G18):** Lagrange–Vandermonde inversion proves $v_{\mathfrak{P}}(g(0)) \ge \deg(\bar G)(p-1)b$ for ALL block lengths $b \ge 1$, sealing multi-letter $\mathfrak{P}$-adic polynomials on $C_7^{\boxtimes b}$ at $7^{2/3} = 3.6593$.
2. **Continuous Galois / Derivative LP Cuts (`red-team` `Lemma R-PolyCollapse`, `oracle` `W5-P3` & `G5-F3`):** Every Bochner-feasible $p(\omega) \ge 0$ already satisfies $P(t) \equiv 1$ at all Galois embeddings and derivatives (`0` continuous LP tightening); only integer/$\mathfrak{p}$-adic modular constraints escape `R-PolyCollapse`.
3. **Isotropic Radial Edge-Supported Duals (`spectrum` Thms S11(c), S14 + `red-team` `Thm R-RadPole`):** $\max S_1(p)/p_0 = 2n$ across all audited subspaces, and flattening poles uniformly to $-\Delta$ yields uniquely $K^* = (1+\Delta)M(c_1) - \Delta I$ (`Thm S4(3)`). Only **anisotropic** selective pole routing (`Thm S15`, $Q_U(\boldsymbol{\beta}, \mathbf{H})$) escapes this wall (`20/20` on `pk(10,3)`, `5/5` on `pk(11,3)`).
4. **Stand-Alone Continuous Galois-2/3 (`wild` `W5-P3`):** Implied identically by Bochner LP on `4/4` test graphs.

---

## 10. Generation 6 Sealed Dead Ends (`gen6/redteam/gen6_final_verdict.md`)
1. **Non-Product / Coupled $\mathbb{F}_p$ Polynomials & CLP on $C_7^{\boxtimes n}$ (`fourier` Thm G19):** Möbius killing polynomial $Q_n$ proves $\deg(P) \ge (p-1)\lfloor \frac{p-3}{p-1}n \rfloor$ on $\mathcal{S}_{\mathrm{lin}}^{(n)}$ ($7^{2/3}=3.6593$) and CLP rate $\ge 6.156205$.
2. **Bounded-Feedback Fixed-Degree-$D$ & Factorized Anisotropic Ambient Duals + `S10` Water-Filling (`spectrum` Thms S18', S20'):** Closed at exact negative slope $-0.801938$ and $\delta_j = O(\tau_{1,j} 7^{-(\kappa_c-\kappa)n}) \to 0$.
3. **Asymptotic $\mathbb{F}_7^*$-Line-Averaged Spectral Floors (`fourier` Thm G21'):** `2/3`-zero-line pairing forces $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for all $m \ge 2$, and $(k-1)$-hyperplane identity `lin_S4 = 7^{k-1}` is vacuous below $\kappa_c - 1/n$.
4. **2D $C_7^{\boxtimes 2}$ Pair-Entropy Boosts (`oracle` `W6-P3`)** and **Line-Avoidance Only $t_{\max}=0$ Bounds (`fourier` G22(c))**.

---

## 11. Generation 7 Sealed Dead Ends & Corrections (`gen7/redteam/gen7_final_verdict.md`)
1. **Universal Second-Moment Water-Filling Barrier (`fourier` Thm G23(c)):** NO second-moment Chebyshev or Paley–Zygmund bound — neither Lovász `Thm G8(d)` ($\vartheta(C_7)\alpha^2 = 1.021770 > 1$) nor ANY 5-cube probability measure $\mu$ ($\vartheta(C_7)^2/5 = 2.201383 > 1$) — can trigger `Thm G11(a)`'s extensive-decay threshold $|B_\tau| \le \frac{1}{2}\lambda(0)$ on bounded-$c(W)$ subspaces. Only higher moments ($2q \ge 8..12$) on the upper-truncated typical Lovász shell $\mathcal{T}_n(\delta)$ (`Thm G26`) bypass both upper-tail spikes and Gap 1.
2. **Clamped-Tensor Schrijver $m \ge 3$ Double Obstruction (`spectrum` Thm S25(b), `red-team` R-SchrProd2):** While $K_2^{(1)} \equiv K_G^{\otimes 2} - K_-^{\otimes 2}$ strictly beats `Thm S22` at $m=2$ on $U_{8,2}^{\times 2}$ (`0.9994955 < 0.9996838`), on any Lovász-tight block ($\lambda_0(c_1) > 1$) NEITHER $K_{\mathrm{fix}}^{(m)}$ ($\sigma_{\mathrm{even}}^{(m)} \ge \binom{m}{2}e_0^{m-2}\sigma_-^2$) NOR $K_m^{(1)}$ (exact $k=2$ blow-up $\widehat{K_m^{(1)}}(\xi_*^2, 0^{m-2}) \le -\mu^2 e_0^{m-2} - (m-2)\mu^2\sigma_- e_0^{m-3} < 0$) sustains extensive $m \to \infty$ decay; both collapse as $O(\lambda_0^{-(m-2)}) \to 0$.
3. **Complete Ambient Schrijver Kernel Closure (`spectrum` Thm S24 + Thm S26):** ALL subspace-oblivious (ambient) Schrijver kernels on $\mathbb{Z}_7^n$ — even with arbitrary negative mixed and pure-23 non-edges — satisfy $\ge 2\cos(\pi/7)(\Delta + \Pi_{\mathrm{p23}})(1+2c_1)^n$ (`-0.801938` water-filling slope), sealing them permanently alongside ambient Lovász kernels (`Thms S14, S18'`).
4. **Perturbed Balanced-Cluster & Cut Families + Product Notation Guard (`wild` Thm W15.1'–W15.4, `Cor W15.3b`):** All perturbed balanced-cluster families $m \cdot ((C_7^c)^{\boxtimes r}[\overline{K_d}])$ for $\varepsilon \in [0, 1]$, all Galois-degenerate subspace cuts ($\le 7/13$), and all coordinate arc cuts with fixed $\eta \in [0, 1)$ (`0.673988^r \to 0.590619`) are closed. *Notation guard:* `W15.1'` / `W14.4` twin blowups use the lexicographic product $G[\overline{K_d}]$, NOT strong product $G \boxtimes \overline{K_d} = d \cdot G$.

---

## 12. Generation 8 Sealed Dead Ends & Corrections (`gen8/redteam/gen8_final_verdict.md`)
1. **Complete 1D Quotient Saturation ($w \ge 4$ to $\infty$, `spectrum` Thm S27(b)–(c) + `fourier` Thm G27(b)'):** Coordinate-Duplication Lifting proves ALL 1D quotients $C_7^{\boxtimes w}/\langle u\rangle$ of weight $w \ge 4$ (plus `(1,2,3)` at $w=3$) are Schrijver-tight ($7\vartheta' = 7\vartheta = \vartheta^w$) forever to infinity.
2. **Fixed-$k$-Step Lasserre-2 Localization Ceiling (`spectrum` Thm S29(c)):** $1 + \vartheta'(G[\overline{N}(0)])$ converges to $\vartheta'(G)$ as $1 - O((3/7)^n)$ on BOTH $C_7^{\boxtimes n}$ and linear subspaces $G_U$, and is strictly supermultiplicative on $H_{(1,2,3)}^{\boxtimes 2}$ (`>= 16.3489 > 16`).
3. **Exact $n = 4$ Clique-Constrained Lasserre-2 Saturation (`spectrum` Thm S31(c) — LANDMARK):** Enforcing ALL 2-point clique inequalities of global Lasserre-2 simultaneously ($\vartheta_{\mathrm{clq}}(C_7^{\boxtimes n})$) drops strictly at $n = 1, 2, 3$ (`3.0, 10.5, 36.331540`) then **snaps to exact $\vartheta(C_7)^n$ for EVERY $n \ge 4$ to infinity**. Any asymptotic Lasserre-2 gain on $C_7^{\boxtimes n}$ MUST come strictly from genuine 3-point / 4-point PSD coupling beyond all 2-point clique constraints.
4. **Pure Code-Parameter `Thm G26` Off-Diagonal & Single-Shell $d(V_n) = o(n)$ Forcing (`fourier` Thm G28(a)–(c)):** Hidden near-Lovász subcodes $V_n \subset U$ force `Thm G26`'s off-diagonal $2q$-tuples up to `Thm G11(a)`'s threshold regardless of $(d_{\mathrm{edge}}, d, \Delta_v)$, and GV-distance codes (`0.145n`) satisfy both `G28(a)` and the smooth $\beta = 1$ identity (`1.30567595^n`) via bulk weight $\mu_w = 0.6370n$.
5. **Single-Product & Pure-$\{0,\pm 1,\pm 3\}^r$ Primal Ceilings (`wild` Thm W16.5(1),(3)):** ALL single-product primals $h_1(a_3)^{\otimes r}$ and convex mixtures saturate at $\beta = 0.132035$ (3-param + exact spectral norm fails at $\beta = 0.15$), while non-product pure-$\{0,\pm 1,\pm 3\}^r$ primals saturate at typicality $\mathbb{E}_{h_1}[n_3/r] = 0.483435$.
6. **2D Multilinear Collapse & Naive Product-Domination Primals (`spectrum` Thm S28(c)', `Thm S30(b)`):** 1-component-$K_-$ multilinear lifts on $G_{U_{8,2}}^{\boxtimes m}$ collapse at $m = 4$ (`1.000119 > 1`; overcome only by 2-component 3D lifts `0.99956804 < 1`), and $X_L^{\otimes m} + c P^{\otimes m}$ fails due to $\operatorname{Tr}(P) > 1$. *(Note: in `G27(a3)'`, contracting a `(w, d)` subcode strictly raises $|V|^{1/n}$ iff $|V|^{1/n} > 7^{d/w}$, so fixed-$n$ exclusions use ratio $\rho(V) > 7^d/\vartheta^w$ or capacity root $\ge 7^{3/5}$.)*

---

## 13. Generation 9 Sealed Dead Ends & Corrections (`gen9/redteam/gen9_final_verdict.md`)
1. **Even-Sign $k = [0]$ All-$n$ Saturation & $n = 4$ NO-$S_3$ / `k = [0, 1]` Walls (`spectrum` Thm S32(b)–(c) + `oracle` G9-S1, G9-S2):** Purely even-sign $k = [0]$ 3-point Lasserre-2 saturates identically at $\vartheta(C_7)^n$ for EVERY $n \ge 1$ to $\infty$ (via exact Kronecker lift $Y_1^{\otimes n}$); BOTH NO-$S_3$ ($\vartheta_{\mathrm{loc+2}}$) AND `k = [0, 1]` saturate at $n = 4$; and on $C_7^{\boxtimes 2}$, `100%` of extra 4-point global Lasserre-2 drop lies strictly outside Lovász-zero frequencies. *(Exact $k=1$ quadratic endpoint is `0.385513`, still strictly disjoint from `[0.5157, 0.7313]`.)*
2. **Complete Schrijver Collapse on Strict-Gap Involution Graphs & Edge-Only Lifting Cap (`spectrum` Thm S33, `Prop S34(a2)`, `Thm S34(b)`):** $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ holds identically on `H(5,{1,2})` and `H(5,{3,4})` ($\inf \vartheta'/\vartheta^m \ge 1/2$), proving Schrijver $\vartheta'$ can suffer `100%` asymptotic collapse from a `25%` 1-block gap; single-involution edge-only lifts are capped at $L(1+d)$ (`8.0` exact on `H(9,{1..4})`, `945 << 14,678` on `G_{U_{8,2}}`), while diameter-2 $H_{(2,2,3)}$ has `0/8` independent order-7 lines.
3. **Provable Insufficiency of Global-Only Multi-Filter + Global $\vartheta$ on Regime 6 (`wild` Thm W17.5 — LANDMARK):** The Hankel-Antipodal sparse ghost $H'_{\mathrm{Hankel}, t}(r)$ ($t \in \{1, 2, 3\}$) achieves uniform shift deletion $7^{-t} > \varepsilon_0$ (evading every global filter in $\Delta_2$) while keeping $\vartheta((H')^c)/\vartheta(C_7)^r > \frac{1}{2} - 7^{-t}$ (`>= 0.5873` at $t=3$) for ALL $r \ge t$ (complement is co-normal product $F_t^c * C_7^{*(r-t)}$). Global `Thm W17.2'` + global $\vartheta$ cannot close Regime 6 without hereditary induced-subgraph restriction.
4. **Complete Elimination of All $o(r^2)$ Thin-Shell Bypasses (`wild` Thm W17.2'):** Exact Dirichlet–Beta integration $\frac{1}{(r+1)(r+2)}$ + deterministic 4D B&B on $\mathcal{Q}(0.2930)$ permanently rules out all $O(1)$-orbit, $O(r)$ thin-shell, and $o(r^2)$-orbit deletions.
5. **Disproof of `0.853356` `(6, 3)` Conjecture (`fourier` Thm G30(a),(c1)):** The unique $B_6$-orbit formally self-dual code $D_{\mathrm{sp}}$ (triangle-free $\overline{H_{D_{\mathrm{sp}}}}$, $\alpha = 2 < 3$, $\vartheta = 3.38775634$, $\vartheta' = 3.36538639$) disproves `0.853356` and establishes `0.87138357 < 1` as the true universal `(6, 3)` ceiling.

---

## 14. Generation 10 Sealed Dead Ends (`gen10/redteam/gen10_final_verdict.md`)
1. **Restricted-$D_S$ Triangle-Inequality Polarization Dead-Lock (`wild` Thm W18.3 + `oracle` W10-P3):** Splitting `W_polar` across $j \in \mathbb{Z}_7$ via the triangle inequality dead-locks at `1.000000` through $r = 9$ (`40.35M` verts) on 2D-$M_1$-box-restricted `Diag I_r` even when true $\vartheta$ drops to `0.5398`; coherent non-triangle-inequality primals (`Z_mod`, `Z_coh`) are strictly required.
2. **Non-Bent Additive Cubic Spectral Boundary of `Z_spec` (`wild` Thm W18.4(3)):** Global spectral cut-norm closure `Z_spec` requires $\lambda < \vartheta(C_7) \approx 3.317667$; ALL 49 1D additive symmetric cubics have $\min \max_j \|K_j\| = 4.740939 > \vartheta(C_7)$ and pure 2D cubic has $3.724252 > \vartheta(C_7)$.
3. **2D Hyperplane Obstruction Sharpness at $t = 8$ (`fourier` Thm G31(b) + `oracle` G10-F1):** $d_2(W_R) \ge 8$ ($t = 7$) is exact and best possible from 2D dual subcodes (`6/17` pure-inactive `[8, 2]_7` hit `1.00000000`).
4. **Pure-Inactive & Zero-$\mathrm{Hex}_7$ `[9, 3]_7` Obstructions (`fourier` Thm G31(e2)):** Pure-inactive `[9, 3]_7` codes with $d_1 = 5, d_2 = 8$ exist (`Q0`: `0.728216`), blocking pure $c(U_3) > 0$ proofs; zero-$\mathrm{Hex}_7$ pure-inactive codes exist when $d_2 \le 7$ (`Q_zh`: `0.927106`), so $d_2 \ge 8$ is essential for `d_3(W_R) >= 10`.
5. **Macroscopic Wei Barrier & `(8, 4)` Schrijver Ceiling Refutation (`fourier` Thm G32(a),(c2)):** Macroscopic Wei profiles satisfy generalized Singleton (`1 - (1-\beta)R_W > \beta`) on random codes; sporadic `P_sp84*` breaks BOTH the decomposable `(8,4)` $\vartheta$ ceiling (`0.910925 > 0.853356`) AND Schrijver ceiling (`0.856812 > 0.853356`).
6. **Odd-Sectors-Only Saturation, $C_7^{\boxtimes 5}$ `k=[0,1,2]` Saturation & `>94%` Rebound (`spectrum` Thm S35(a)–(c2)'):** BOTH `k=[0]` alone AND `k=[1..n]` combined saturate at $\vartheta(C_7)^n$ for ALL $n \ge 1$; `k=[0,1,2]` snaps to exact saturation at $n=5$; ALL-32-block $\mathrm{Las}_2(C_7^{\boxtimes 5})^{1/5} \ge 3.315117$ (`99.923%` of $\vartheta(C_7)$), confirming rapid non-monotonic rebound toward $\vartheta(C_7)$.
7. **Sparse-Submatrix 4-Point Barrier on $C_7^{\boxtimes 3}$ (`spectrum` Thm S35(d)' + `oracle` G10-S2):** Adding sparse `21/343`-vertex Hermitian 4-point blocks gives zero gain (`<= 2.2e-4`) across both `{0,2,3}` and `{±1}`-mixed triples; dense/full-irrep 4-point support is mandatory.
8. **Parseval Sparse-Edge Rigidity on $G_{U_{8,2}}$ (`spectrum` Thm S36(a)–(b)' + `oracle` G10-S3):** Order-7 packing lines (`w = 2..8`) fail to collapse $\vartheta'(G_{U_{8,2}})$ (`OPT <= 14,313.89 < 14,628.49`), instead proving Quotient Gap Amplification ($\ge 2.48\%$ gap).

---

## 15. Generation 11 Sealed Dead Ends & Corrections (`gen11/redteam/gen11_final_verdict.md`)
1. **Permanent All-$n$ Closure of Global 3-Point Lasserre-2 AND Full Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ (`spectrum` Thm S37(a)–(e) + `oracle` G11-S1):** Both $\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n})$ AND full $N_+(C_7^{\boxtimes n})$ ($M_1 \succeq 0, M_1^{(v)} \succeq 0, M_1 - M_1^{(v)} \succeq 0$ simultaneously) obey $\lim_{n\to\infty} N_+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ (and identically on $C_5, C_7^c, C_7 \boxtimes C_7^c$). NO 3-point SDP relaxation (even with complement localization!) beats $\vartheta(C_7)$ asymptotically; SDP attacks MUST use dense/full 4-point Lasserre-2 (`Prop S37(d)`, `G11-S3`: $C_7^{\boxtimes 2} = 10.0093$).
2. **Complete Closure of ALL 3-Tensor (`512`/`1,024`) & ALL Maximal 4-Tensor (`18`) Support Rules (`spectrum` Thm S38(a),(c) + `oracle` G11-S2):** Every $\otimes$-closed 3-tensor and 4-tensor support rule collapses to $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T) \implies \ge H_f(C_7) = 3.5$ via extended leaf-peeling + Pair-Contraction Farkas Peeling; non-$\otimes$-closed `wsr` fails by $m \le 3$ (zero hits below $3H_f$ at $b=3$).
3. **Non-PSD Phased Schatten-$p$ ($p \ge 1$) & Non-Hermitian Spectral Norm Collapse (`spectrum` Thm S38(b)):** $\Sigma_p^{\mathrm{phase}}(G) = |V(G)|$ for all $p \ge 1$; non-Hermitian $\min \|B\|_{\mathrm{op}} = \vartheta(G)$ by Hermitian symmetrization.
4. **Continuous-Torus $L^2$/$s$-Slice Parseval Fiber-Defect Compatibility Barrier (`wild` Thm W19.3 + `red-team` #151):** Purely Lovász-zero (`{0, ±3}^n`) shells at $w_2^*/n = 0.230629$ achieve $\Delta_{\mathrm{fib}} = +0.3072 > 0$ with $|S| = \vartheta(C_7)^n$, and `S_2 x {0,1,2}^{n-2}` achieves $\Delta_{\mathrm{fib}} = 0.20/n$; breaking $\vartheta(C_7)$ on $\mathbb{T}_{3.5}^n$ requires non-Parseval ($L^3$ sum-free / signed integrality / $L^1$) constraints.
5. **Scalar/Circulant Polarized `Z_coh` Scaling Wall on Restricted-$D_S$ `Diag I_r` (`wild` Thm W19.4 + `oracle` W11-P2):** Full 4-FFT `Z_coh` grows `> 1` at $r = 4, 5$ (`1.0698 -> 1.2059` at $S = 5/7$), sealing scalar/circulant polarized ansatzes on restricted-$D_S$ `Diag I_r` at $r \ge 4$.
6. **Alon–Füredi Fixed-$s$ Multiplicity CLP Barrier (`fourier` Thm G33(a)' + `red-team` #152):** While $\deg(F) \ge (p-3)mn$ is FALSE (refuted by $F_n$ `deg=4n+6` & $G_n$ `deg=4n+18`), Alon–Füredi $\deg(F) \ge (p-3)n$ strictly degrades ALL fixed-$s$ multiplicity CLP above `6.156205` (`6.7254 -> 6.75`). Arbitrary non-shell-patching scaling-$s = \alpha n$ remains open.
7. **Disproof of `Conj G31(e3)` (`fourier` Thm G33(c)):** Explicit `[9, 3]_7` `Q_ce` (`d_1=6, d_2=8, Hex_7=0, act=2, rho=0.8997`) proves $\mathrm{Hex}_7$ triangles are NOT forced by $d_1 \ge 5, d_2 \ge 8$ alone (`act=0` appears required, `Conj G33(c2)`).
8. **Non-3-Group & $b \in \{1, 2, 4\}$ `(13, 8)` + $\mathbb{Z}_9$ `(18, 11)` Structured Linear Barriers (`fourier` Thm G34(a)–(c) + `oracle` G11-F2):** Zero `(13, 8)` codes exist with automorphism order divisible by $p \in \{2, 5, 7, 11, 13\}$ or $\mathbb{Z}_3$ cycle count $b \in \{1, 2, 4\}$; zero $\mathbb{Z}_9$ (`2x9`) `(18, 11)` codes exist (`0/344`). *(Correction note for `Thm G34(c)` L83: $\alpha_{\mathrm{lin}}(C_7^6)=3$, not $2$, via $V_5\times\{0\}$; the $b=2$ exclusion still holds 100% directly by Lemma G34.1(2) forcing $d_2+d_4 \le 2 \implies \dim V_{13} \le 7 < 8$.)*

---

## 16. Generation 12 Sealed Dead Ends & Corrections (`gen12/redteam/gen12_final_verdict.md`)
1. **Convolutional Multiplicity-CLP Across All $s(n)$ & Fields (`fourier` Thm G35(a)'–(b)):** All fields $\mathbb{F}$ and all multiplicity schedules $s(n) \ge 1$ (fixed, sublinear, or scaling $s = \alpha n$) under standard total-degree monomial counting saturate strictly above $H_f(C_7) = 3.5$ (`C_7`: $3.619856 > 3.5 > \vartheta(C_7)$; `C_5`: $2.509693 > 2.5$). Only non-convolutional bivariate ($P(x,y)$ char-0 `G12-F1` / Hermite `Prop G35(c)'`) or low-rank non-degree bounds remain open.
2. **Rank-1, Rank-2, Complex-Phase & Product-Tensor Bochner Concentration Saturation (`fourier` Thm G36(a)' + `oracle` G12-F2(a) + 120-digit `mpmath`):** The entire single-kernel and product-tensorized Bochner family on $\mathcal{A}_n(W_r)$ saturates at exact active exponent `0.334698` ($1.918016^n$; 120-digit `mpmath` proves `#178` Rank-2 `0.331628` was float64 cancellation, converging back to `0.335129` at $n\to\infty$). Cannot beat $\log_7\vartheta \approx 0.61614$ via unsigned cardinality alone; requires signed Galois cancellation (`0.337983^k`) or non-product incidence.
3. **Pure Global $L^2 + L^3$ Moment Bounds on $\mathcal{Z}_n$ (`wild` Thm W20.1(2)–(3) + `oracle` W12-P2):** Permanently closed for ALL $n \ge 4$ by explicit 4-orbit nonnegative-Fourier $B_n$-invariant witnesses `u_4..u_7` (`u_4^{\otimes k}` lifts to $\infty$, full $7^6$-FFT verified to `< 1e-15`) via severe spatial negativity (`min(g) = -5.59..-21.81`).
4. **Non-Convex $\mathcal{K}_n(\rho; \text{Bessel})$ Tautology, Convex Bessel SOCP ($n^*=3$), and Circulant-PSD / Box-Clique Shor Relaxation ($n^*=4$) (`wild` Thm W20.3–W20.4 + `oracle` W12-P1):** $\rho_{\mathrm{crit}}(n) = \alpha(C_7^{\boxtimes n})/\vartheta^n$ identically; convex Bessel SOCP snaps to `1.0` at $n^*=3$; **Circulant-PSD / Box-Clique Shor relaxation** snaps to exact saturation `U_n^{PSD} == 1.000000` for ALL $n \ge 4$ to $\infty$ via strictly interior `u_*^{(4..5)}` (`s_4 = +2.67e-2, s_5 = +1.80e-2`), forming the continuous-torus twin of `Thm S31(c)`.
5. **Gowers $U^2$ / Global $L^4$ + Kernel-Floor Bounds (`wild` Thm W20.5(2)):** DC term $25.1587 \alpha^2$ overwhelms the 6-fold cross-term at any $\rho_n = e^{-o(n)}$.
6. **Sparse Low-Weight Keystone Cascades & Pairwise-Product 4-Point $\mathrm{Las}_2$ (`spectrum` Thm S39(b)'–(c)' + `oracle` G12-S1a):** Naive pairwise-product 4-point lifts fail PSD exponentially (`1.8089^n` vs `1.5500^n` on $C_7$, `1.3607^n` vs `1.1188^n` on $C_5$, exact for $n \ge 3$ with `red-team` L39/L47/L64 clarifications); sparse axis-shift keystone `"0,0,0,2;0,0,1,2"` in $\mathrm{Las}_2(C_7^{\boxtimes 4})$ shuts off at $d^*=4$ (`pobj = 121.1687`, `dobj = 121.1514` pinned on $\vartheta^4 = 121.152193$, matching $e_{2,0}/(dM) \to 0.012$).
7. **DJPR / Bethe–Kikuchi Free Energy & Global DSC Cube-Packing Boundary Bounds (`spectrum` Thm S40(a)–(b)'):** Mean-field cavity / Bethe–Kikuchi saturates at $\ge 3.5^d$, and cube-packing edge-isoperimetric ratios (`|\partial(A)| \ge \frac{1}{3}d|A|`) suffer a lockstep $5.0169\times$ DSC gap.

---

## 17. Permanent Historical Archive Cross-Reference (Pre-`upper_attack_v6` Closures)
All closed barriers from earlier campaigns on `/mnt/nvme2tb/` and `/home/callard/shannon/` remain permanently in force (do NOT re-test):

| Campaign / Archive Location | Closed Upper-Bound Mechanisms & Key Assets |
|---|---|
| **Wave 1–2 (`B6–B15`)** (`/home/callard/shannon/notes/RESEARCH_BREAKTHROUGHS.md`, `ShannonC7/`) | **B6–B7:** CQ/mixed-state Sandwiched/Petz Rényi, Holevo, $C_{\mathrm{EA}}$, Wang–Duan $\beta/\Upsilon$; **B8:** $\mathbb{F}_7[\mathbb{Z}_7^d]$, `ST_exp >= 4`, **Bukh–Cox** $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}) \ge \lceil (7/2)^k \rceil$ (`>=13` at $k=2$, `>=43` at $k=3$ over all fields & div. algebras); **B9:** Diagonal-slice minrank, CPSD `CS_+`, 2-copy optimal face; **B10:** Independence poly roots (all real neg), Bethe, twisted tropical transfer, $E_{p/q}$; **B11–B12:** Körner entropy, Marton auxiliary bounds; **B13–B15:** Torus hypercontractivity, radial Cohn–Elkies LP, `TH_r`, NPA/Schur-cb/Fuglede–Kadison, 132-dim `SPD(n)` geodesics (`consult_geodesic`). |
| **Sprint 1 (`agent1_openai`..`agent6_synthesis`)** (`/mnt/nvme2tb/shannon_exact_attack/`) | OpenAI tensor networks (`oaG`/`oaM`/`oaS`), Crofton hyperplane bounds, `3sum-apsp`/ETH analogies, **Marton/PFR/BSG/Sanders/Kelley–Meka/Sunflower** box-escape ($\log_7 2 = 0.3562 < 1$), rank-1 PSD dual tensor collapse on 132-dim face, and reusable `<1.2s` 8-graph + 10-pair gate [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py). |
| **Sprint 2–4 (`sprint2..4`)** (`/mnt/nvme2tb/shannon_exact_attack/`) | Hyperbolic $\mathbb{H}^d$/Lorentz/Krein bounds (`sprint2_noneuclidean`), **SpiralCore v69 / `uor-r4` / `prime-router`** octonion rank collapse $X\bar X^T=2I_3$ & `Cl(0,6)` block-SDP collapse + Kuramoto `G2` failure (`sprint2_uor_spiralcore`), `sprint3_cross_swarm` 6-track closures, `sprint4_goal_campaign` Cracks 1–3. |
| **Sprint 5 (`40` Rounds)** (`sprint5_socratic_frontier/SOCRATIC_LEDGER.md`) | `containers_transport` (R1–6: pure `(0,...,0,2)` $d^*=4$ vanishing, `Las_2` dual edge-monomial leakage blocking `G \boxtimes H`, Sibson Rényi `=3.5`), `spectrum_new_point` (R1–9: $P_6 \boxtimes C_7^2$ `>=5` slice feasibility, `M^{(0,(2,0,0))}` & isotropic $B_d$-`Las_2` collapse, Kubo–Ando, Promise-CSP `BLP+AIP`, `TwoRDM_RLT1_PSD`). |
| **`discovery_v2..v5`** (`/mnt/nvme2tb/shannon_exact_attack/discovery_v{2..4}`, `research/discovery_v5_archive/`) | **v2–v3 (21 Cycles):** `Theorem O4` convex-corner collapse (`ConvexCornerAndQuad113Reduction.lean`); **v4 (96 Cycles / 67 Waves):** Schatten-$p$, Banach $\ell_p\to\ell_q$, Hausdorff–Young, Loomis–Whitney, Galois `CV^2`; **v5:** Stage 1 conservation identity `(1-\rho_d)/\rho_d = \Omega((1+\varepsilon)^d)` & Stage 2 `M1–M6` litmus. |
