# Stage 26 Living Theory Map — Exact Asymptotic Shannon Capacity $\Theta(C_7)$

**Status:** Rev 2 (Mid-Cycle 1 Archive Guard + Blackboard Integration — Dec 10, 2026)  
**Policy:** Plain-English, human-readable conceptual synthesis with zero artificial size caps and zero cryptic shorthand. Every entry connects directly to the exact asymptotic value of $\Theta(C_7)$.

---

## 1. Exact Target & Certified Ground Truth (`ShannonC7/Main.lean`)

All Tier I bounds below are machine-verified in Lean 4's pure kernel (`74` files, `20,010` theorems, `0 sorry`, `0 native_decide`, standard axioms only):

- **Primary Open Problem ($\Theta(C_7)$):**
  $$3.258840066218353 \;\le\; \Theta(C_7) \;:=\; \lim_{d \to \infty} \alpha(C_7^{\boxtimes d})^{1/d} \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.317667207394096 \;<\; 3.317667207395.$$
  - Gap width: `0.058827141176` (`1.7731%` of $\vartheta(C_7)$).
  - **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open** after 34 campaigns (Stages 1–25).
- **Complement Capacity ($\Theta(\overline{C_7})$):**
  $$2.056599295491104 \;\le\; \Theta(\overline{C_7}) \;\le\; \vartheta(\overline{C_7}) \;=\; 1 + \sec(\pi/7) \;\approx\; 2.109916264174742.$$
  - Crucial asymmetry: nonlinear $\Theta(\overline{C_7})$ already reaches **`97.47%`** of $\vartheta(\overline{C_7})$, whereas linear capacity is locked at **`90.66%`**!
- **Complement Product & Linear Separation:**
  - $\Theta(C_7 \boxtimes \overline{C_7}) = 7$ (exact).
  - $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} \approx 1.912931 < 2.056599 \le \Theta(\overline{C_7})$ (strict linear-vs-nonlinear separation proved in pure Lean 4).
  - Continuous-torus equivalence (`ContinuousTorusAndCatalytic.lean`): $\Theta(C_7)$ equals the asymptotic unit-cube $L_\infty$-packing capacity on the continuous torus $(\mathbb{R}/3.5\mathbb{Z})^d$.
  - Non-Perron obstruction (`NonPerronBarrier.lean`): $\vartheta(C_7)$ is a cubic algebraic integer with conjugates `[3.317667, 1.274127, -11.591794]`, so $\vartheta(C_7)^d \notin \mathbb{N}$ for every $d \ge 1$ and **no** finite nonnegative integer transfer matrix (regular language, finite substitution, periodic finite-state automaton) can attain $\vartheta(C_7)$.

---

## 2. Deep Conceptual Reasons Prior Approaches Stalled (Stages 1–25) & Which Hidden Assumption Must Break

Across 34 campaigns, every sealed approach failed because of a concrete structural assumption—never mere lack of compute. Any Stage 26 mechanism MUST name which assumption below it explicitly breaks.

### 2.1 Upper-Bound Obstructions (Why Everything Collapsed to $\ge \vartheta(C_7)$ or $\ge 3.5$)

1. **Conic, Matrix-SDP, Copositive, Quantum 1-Marginal, & Sublinear-Round Hierarchy Collapse (Sealed at $\ge \vartheta(C_7)$):**
   - *Closed families:* All $\otimes$-closed copositive cones (even asymmetric/non-convex), Schrijver $\vartheta'$, Szegedy $\vartheta^+$, unconditional all-$d \ge 4$ `THETA + SA_3 + ALL 3-pt 2^d-cliques + ALL 3-pt MET`, sublinear Lovász–Schrijver $N_+^{o(n)}$, 1-vertex Schrijver conditioning, bounded-weight `Las_2^+`, `KS_{o(n)}` / `KS_2^+`, single-party `NPA_k`, all 1-marginal operator cones $\mathcal{C}_m \supseteq \mathrm{SEP}_m$, Petz/Sandwiched quantum Rényi, Holevo, entangled-ONB stabilization (`Thm W2-21`), Wang–Duan $\beta$-capacity, 2-point & 3-body continuous-torus packings, fixed-$a$ `WrapSlab` (dilutes as $0.9479^{d-a}$), and Umklapp $S^3$/enstrophy.
   - *Hidden assumption that caused collapse:* Every relaxation relaxes binary $\{0, 1\}$-integrality ($\mathbf{1}_I^2 = \mathbf{1}_I$) into continuous/positive moments or $o(n)$-point marginals. Strictly interior continuous Lovász primals (`u_*^{(4..7)}` in `Thm W21.3`) satisfy every low-order positivity, box-packing, and 1-marginal operator constraint simultaneously at exact $\vartheta(C_7)^n$.
   - *How to break it:* Either exit conic/1-marginal relaxations completely via a genuinely **non-conic, non-1-marginal multiplicative invariant** in Strassen's asymptotic spectrum $\Delta(\mathcal{G})$ (Frontier **U-A**), or couple global **exact $\{0, 1\}$-idempotence** ($\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = 7^n \widehat{\mathbf{1}_I}$) across $\Omega(n)$ coordinates simultaneously (Frontier **U-B**).

2. **Rank, Polynomial, Tensor-Fitting, Polymatroid, & Topological Collapse (Sealed at $\ge 3.5$ or $\le 2$):**
   - *Closed families:* Haemers & Bukh–Cox fractional Haemers over every field (`= 3.5`), projective rank, clique-tensor partition/slice rank, all sound $\boxtimes$-closed $s$-tensor supports (`Thm W26.1`), all 9 3-tensor Haemers fitting functionals, OpenAI Family 379 wire-network prices, oblique projectors (`C_5 ⊠ H27`), non-adaptive & adaptive multiplicity-CLP over $\mathbb{F}_7^n$, classical & quantum polymatroids ($\overline{\Gamma_n^*}, \overline{\Sigma_n^*}$), mixed-base/single-bound co-homomorphisms (`Phi_T`, `Thm W30.4`), and equivariant cohomology / Box-complex / `Hom(T, C_n^d)` ($\le 2$).
   - *Hidden assumption that caused collapse:* Every algebraic/rank/fitting/entropic invariant either factors through fractional clique cover $\bar\chi_f(C_7) = 3.5$ or fails the **Complement-Sacrifice Lock (`Thm W32.3`)**: any $\boxtimes$-submultiplicative upper bound $\Phi$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place
     $$\Phi(\overline{C_7}) \in \bigl(\vartheta(\overline{C_7}) \approx 2.109916264,\; \sqrt{5} \approx 2.236067977\bigr].$$
   - *How to break it:* Intentionally design a non-conic, non-fitting multiplicative functional $\Phi \in \Delta(\mathcal{G})$ that **sacrifices $\overline{C_7}$ into $(2.109916, \sqrt{5}]$** by distinguishing triangle-rich $\overline{C_7}$ from triangle-free $C_5$ without collapsing to $\bar\chi_f = 3.5$ or $\vartheta$.

3. **Linear-Subspace Spectral, Nonnegative Riesz, & Genus-$g$ Block-Kronecker Collapse (Sealed at $\vartheta(C_7)$):**
   - *Closed families:* All nonnegative edge-free Poisson/Riesz bounds, cosine Riesz products, 1D tri-shell Poisson products (`Thm W31.4`), standalone $U \supseteq W$ Hoffman/Chebyshev/$L_{2p}$ bounds (`|W|`-floor tautology + Gate `G1`), and ALL single-term & multi-term group-orbit / dominated-sum Block-Kronecker Genus-$g$ duals (`Thm C4-G2`).
   - *How Stage 25 broke this for linear / high-energy codes (`NL-1`):* By coupling the $C_7$-exclusive `LinearPrimeCayley` active dual pool ($|A(W^\perp)| \ge 7^{0.050368 n} - 1$) to **additive closure** via zero-box analytic discrete Prékopa–Leindler (`Thm C5-A2.0`/`C6-A1.3`), Edmonds matroid double-basis extraction (`Thm C7-A1`), Block-Triangular Rigidity (`Thm C7-A1.2`), unconditional $K=2$ sparse-rational contraction (`Thm C9-B1A`), and edge-tolerant $Z(M)$ hole-packing (`Thm C9-B2'`).

4. **Naive Nonlinear `NL-2` Obstructions Killed by Gate `G1` ($C_5^{\boxtimes 2m}$) & `Thm S42`:**
   - *Closed in Stage 25:* Raw `N_-(I)` / `L1/N`, global additive energy `Conj C6-B1` (refuted by triangularly twisted $C_5^{\boxtimes 2m}$ crystals), single-constant $L^\infty$ Fourier spikes `Conj C6-B2` (refuted by Stage 25's **symmetric fiber-switch crystals `Thm C7-S1`:** $J_4 \to S_8 \to S_{16}$, driving $\max_{\xi \neq 0}|\hat{1}_I(\xi)|/|I|$ down `0.600 -> 0.360 -> 0.323136` with exact `100%` `Z+Z->A*` cancellation!), cyclotomic/Galois-norm quantization on $\mathcal{A}_n$ (killed by `Thm S42` + 1-vertex deletion $I \setminus \{x_0\}$ losing `0.000%` asymptotic capacity), and coordinate-slice conditional energy `NL2-Slice` (refuted by $J_4^{\boxtimes m} \subset C_5^{\boxtimes 4m}$).
   - *Hidden assumption that caused collapse:* All five candidates assumed low-energy / small-$L^\infty$ / small-slice-fiber sets cannot achieve exact destructive convolution cancellation—forgetting that **piecewise-affine / quadratic-phase constructions on $C_5^{\boxtimes 4m}$** (like $J_4^{\boxtimes m}$ and $S_{16}$) ARE bounded-piece unions of affine subspaces (small Gowers-$U^3$ structure!) that preserve `100%` exact `Z+Z->A*` cancellation while crushing $L^\infty$ modes and coordinate slices.
   - *How to break it:* Any viable `NL-2` theorem MUST distinguish $C_7^{\boxtimes n}$ from **every** $C_5^{\boxtimes 2m}$ piecewise-affine fiber-switch crystal (`J_4, S_8, S_{16}, J_4^{\boxtimes m}`) AND survive $o(1)$-rate perturbations like 1-vertex deletion $I \setminus \{x_0\}$.

### 2.2 Lower-Bound Obstructions (Why Every Prior Construction Stalled at $\le 3.2588400662$)

1. **5D `baseR5` / `H_6` / `H_7` / `G_15` / `G_44` / `5+5` / `5+5+5` Gravity Well (PERMANENTLY RETIRED):**
   - *Why it stalled:* `baseR5` sits at the unique 5D negacyclic singularity $7^5 + 1 = 44 \times 382$, jammed by `|S| = 2M + h <= 742` cavity conservation, first-order phase barrier $M \in (302, 355)$, `0` free `+1`s/`(2,1)` swaps on 10D `S2a` (`282.5M`v) and 15D `S3b` (`4.75T`v$\times 8$), exact `baseR5` odd-cycle LP ceiling `134,825 < 135,093`, `G_44^2 <= 134,829`, and `G_15^3 = 49,496,015`.
2. **Single Lattices, Linear-Code Quotients, & Convex-Window Meyer Quasicrystals (PERMANENTLY SEALED):**
   - *Why they stalled:* Single lattices suffer Fubini $\mathbb{E}[\sum p_1] = M(3/7)^d$ + $\operatorname{sinc}^2$ damping; irreducible `[10, 5]_7` linear-code quotients suffer the **Quotient-$\vartheta(Q(H))$ Collapse Law** (`<= 7.00 < 8.0379` across all 18 codes) because irreducibility destroys non-edge holes $Z(H)$; Kerdock `[10,6]_7` pairs are totally unimodular (`+0`); convex-window Meyer/Kronecker cut-and-project quasicrystals pay the **Brunn–Minkowski $2^m$ penalty** $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W) \implies (2^{-m})^{1/d}$ asymptotic drag.
3. **Shift-Equivariant Catalysis, Finite-State Automata/PDAs/CFGs, & Static $C_5 \boxtimes C_7^d$ Basins:**
   - *Why they stalled:* Non-Perron obstruction (`NonPerronBarrier.lean`) forbids finite-state grammars from reaching $\vartheta(C_7)$; shift-equivariant catalysis collapses universally (`Stage19C2`); static `C_5 ⊠ C_7^{6,7}` basins (`2,577` / `8,441`) are locally jammed.
   - *How to break all three:* Leave periodic 5D cores, linear quotients, and convex windows completely behind—explore **direct asymptotic $d \to \infty$ non-periodic / infinite-state constructions** (Frontier **L-A**) OR **genuinely nonlinear algebraic varieties / degree-2+ polynomial level sets over $\mathbb{F}_7^d$** & non-`baseR5` asymmetric weighted cores (Frontier **L-B**).

---

## 3. Active Stage 26 Breakthrough Vectors

### Frontier U-A — Non-Conic, Non-Fitting Functional $\Phi \in \Delta(\mathcal{G})$ in the `W32.3` Window (Untouched Since Stage 24!)
- **Goal:** Construct a single-shot multiplicative graph invariant $\Phi$ in Strassen's asymptotic spectrum $\Delta(\mathcal{G})$ (automatically giving $\Theta(C_7) \le \Phi(C_7) < \vartheta(C_7)$ for ALL nonlinear codes at once!) that satisfies:
  1. Soundness $\Phi(G) \ge \alpha(G)$ and $\boxtimes$-submultiplicativity $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$;
  2. Escape from ALL closed conic/copositive/minrank/$s$-tensor-fitting/1-marginal-operator/polymatroid families;
  3. Intentional placement of $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5} = 2.236067977]$.
- **Cross-Disciplinary Invention Space (Refined by Cycle 1 Archive Guard — `integration/CYCLE1_BLACKBOARD.md`):**
  - *Newly flagged Stage 15/18 traps (do not repeat):* `Stage15UB Thm B3` seals all $C^*$/$II_1$/free-probability orthogonal projection sums ($\le \vartheta$); `Thm A1` seals all VT monotone Nussbaum & Kubo–Ando cone operators; `Corners E1–E2` seal tropical Barvinok/Kapranov/Gondran–Minoux ranks and single-simplex Shannon-entropy Gibbs minimax ($H'(0^+) = +\infty$ fails $K_2 = 1$); any convex transpose-invariant norm $\ge \lambda_{\max}$ on Lovász-fitting $M$ collapses via $\|(M+M^T)/2\| \le \|M\|$.
  - *Active Blueprint U-A1:* Dualize to complement chromatic number $\tilde\chi(\overline{G}) := \Phi(G)$ (where $\omega(\overline{C_7}) = 3 > 2 = \omega(C_7)$ mirrors $H_{27}/S_{27}$!). Benchmark immediately on **`C_5 ⊠ H_27 < 17.50`** (`target 7*sqrt(5) = 15.6525`) + **`S_27 ⊠ H_27 >= 27`** + **`C_7^c in (2.109916, sqrt(5)]`**. Target non-uniform **pair-orbit Vrana–Zuiddam** ($C_7$ has `2` non-edge orbits vs `1` on $C_5, C_7^c$), co-normal-closed non-linear target graphs $T_{r_1}*T_{r_2} \to T_{r_1 r_2}$, and complement-$C^*$ ($C^*_{\mathrm{IS}}(\overline{G \boxtimes H}) \twoheadrightarrow C^*_{\mathrm{IS}}(\overline{G}) \otimes_{\max} C^*_{\mathrm{IS}}(\overline{H})$) non-convex/non-1-marginal norms.

### Frontier U-B — Complete Nonlinear `NL-1 + NL-2` Directly on $C_7^{\boxtimes n}$
1. **Closing `NL-1` / $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (Only 2 Lemmas Left from Stage 25 — Must Stay 100% Edge-Tolerant!):**
   - **Lemma U-B1 (One-Sided Chernoff / Active-Cone Overlap & Isoperimetric $Z(M)$ Hole-Packing):** Cycle 1 Minute-1 probes caught that BOTH 1-block Hausdorff–Young $L^p$ (`1 < p < 2`) AND raw even moments $\mathbb{E}_a[(L_a-1)^{2k}]$ (`k >= 3`, right-tail blowup!) fail to beat 2nd-moment Chebyshev `7/9`. Instead, use **one-sided Chernoff** $\mathbb{P}_a(X_a = 0) \le \mathbb{E}_a[e^{-\lambda X_a}]$ (already slashing `0.643^4 -> 0.362^4` on `EF(8,4)`!) + **exact active-cone overlap duality** ($B_w \cap B_{w'} \neq \emptyset \iff M^T(w-w') \in \mathcal{A}_d$) + **discrete $C_7^{\boxtimes d}$ vertex isoperimetry** on $Z(M) - A$ to beat $0.217463^d$.
   - **Lemma U-B2 (Lift `Thm C9-B1A` Past $K=2$ into `Thm C9-B1B` Without $S_2$-Chain Blowup):** Pair conditional 2-variable projection + `2V-0` Universal SVD with **symmetric joint polymer weight** $\alpha^{\mathrm{wt}(S_2 z)} \beta^{\mathrm{wt}(S_1 z)}$ to crush long $S_2$-cancellation chains, staying 100% edge-tolerant (`|E_U| <= 7^{0.075756 n}`).
2. **Cracking `NL-2` (Low-Additive-Energy Nonlinear Core — REQUIRED for Actual $\Theta(C_7) < \vartheta(C_7)$!):**
   - *Cycle 1 Archive Corrections:* `Stage 17 Thm R4B.1` (`Wall 30`) seals ALL $\alpha = 1/2 < u_1$ box-unimodularity functionals past $d_* = 12.956$. Also, on $(\mathbb{R}/2.5\mathbb{Z})^{2m}$, $C_5^{\boxtimes 2m}$ has unit-cube density $0.8944^{2m} < 0.9479^{2m}$ (it is NOT a 100% unit-cube tiling; its exact tiling holds instead for the **$\alpha = u_1$ Lovász potential** $\Phi_I \equiv 1$!).
   - *Active Blueprints U-B2a/b:*
     - **Relative Gowers-$U^3$ Rigidity (`U-B2a`):** On `TRUE J_4`, $\|\mathbf{1}_{J_4}\|_{U^3}^8 / \mu^4 = 0.02032$ (exponentially below $\mu^4$!), YET beats trivial diagonal $\mu^6$ by `12.70^m` (`U3_coh = 0.6974`, robust to `J_4 \setminus \{0\}: 0.7013`). Gate-`G1` stress-test on `S_8` and `J_4^{\boxtimes 2}` first!
     - **Physical-Space 3-Conjugate Galois-Norm Floor (`U-B2b`):** Staying strictly at $\alpha = u_1$, every $x \notin I$ on $C_7^{\boxtimes n}$ satisfies $\prod_{i=1}^3 |\Phi_I^{(\sigma_i)}(x) - 1| \ge 1$ (vs `= 0` identically on 100% of ALL $C_5^{\boxtimes 2m}$ crystals, and `1 - (3/5)^{2m}` on `I \setminus \{x_0\}`!). Stress-test immediately against `C_7^{3..5}` and projected Bernoulli!

### Frontier L-A — Direct Asymptotic $d \to \infty$ Infinite-State / Non-Periodic Lower Bounds (`> 3.258840066218353`)
- **Cycle 1 Archive Traps & Exact Correction:** `Stage 15 pos1_lb_asymp` & `Stage 18` seal raw $\mathbb{T}_7^d$ Klartag/nibble ($\le 1.75^d$), discrete nibble/Bethe/1RSB ($\le 2.333^d$), ALL stationary PSD Gaussian alterations ($\le 2.4339^d$), and Pirogov–Sinai around optimal jammed ground states ($\le |I_0|$). Crucially, general Brunn–Minkowski proves $\mathrm{vol}(W-W) \ge 2^m \mathrm{vol}(W)$ for **every** measurable $W \subset \mathbb{R}^m$ (non-convexity *increases* it in $\mathbb{R}^m$!).
- **Active Blueprints L-A1/A2:**
  - **Hole-Avoiding Multi-Lobe Cayley Windows (`L-A1`):** Take an over-packed non-bipartite superlattice in $\mathbb{T}_{3.5}^d$ with ultra-sparse conflict set $\mathcal{F} \subset \mathbb{Z}_M$ and weave a non-convex multi-lobe independent set $W \subset \mathbb{Z}_M$ around $\mathcal{F}$ (Minute-5 gate: 1D-FFT $\vartheta(\mathrm{Cay}(\mathbb{Z}_M, \mathcal{F})) > \text{Wave26}^d$).
  - **Flexible Unjammed Continuous-Torus Template + Positive-Gain Dislocation Polymers (`L-A2`):** Start from an unjammed non-`baseR5` continuous-torus product template and insert localized positive-gain ($\Delta |I| \ge 1$) phason-shear dislocation polymers via LLL / cluster expansion.

### Frontier L-B — Genuinely Nonlinear Degree-2+ Algebraic Varieties over $\mathbb{F}_7^d$ & Non-`baseR5` Asymmetric Weighted Cores
- **Cycle 1 Archive Traps (`Stage 15 Wall 28`):** `Thm L2-A` seals ALL full-domain even phase graphs $(u, Au + Q_2(u))$ ($Q_2(4\delta) - Q_2(3\delta) \equiv 0$); `Thm L2-B` seals generic/trace/Dickson/`SL(2,7)`/$\mathbb{Z}_{49}$ maps (`effMult ~ 4.5`).
- **Active Blueprints L-B1/B2:**
  - **`J_4`-Style Multi-Subspace Fiber-Switch Varieties & Degenerate-Polar Quadratics (`L-B1`):** Switch between **multiple non-parallel** edge-free subspaces (`[5,3]_7, [7,4]_7, [10,6]_7`)—escaping single-code Quotient-$\vartheta$ collapse!—plus structured low-rank-polar quadratic level sets $Q(x) \in S$ and chiral partial-domain odd-degree maps.
  - **Non-`baseR5` High-Odd-Cycle-Excess Asymmetric Weighted Cores (`L-B2`):** Directly in $d = 6, 7$, strictly gated at Minute 5 by $\vartheta_w(G_w)^{1/d} > 3.258840066218353$.

---

## 4. Unexplained Structural Anomalies & High-Leverage Open Clues

1. **The Primal–Dual $Z(M)$ Unification (Stage 25 Cycle 9):** Track 2's Quotient-$\vartheta(Q(H))$ collapse on irreducible `[10, 5]_7` codes (`<= 7.00 < 8.0379`) and Track 1's `Thm C9-B2'` active-pool double-basis inequality govern the **exact same object**: the non-edge hole set $Z(M) = \mathbb{F}_7^d \setminus (\{-1,0,1\}^d + M^T\{-1,0,1\}^d)$. Closing the gap from 2nd-moment $(7/9)^d = 0.7778^d$ to $0.2175^d$ via higher-moment / Chernoff concentration unlocks BOTH sides simultaneously.
2. **The $C_5^{\boxtimes 4m}$ Fiber-Switch Crystal Anomaly (`J_4 -> S_8 -> S_{16}`):** These piecewise-affine crystals achieve exact `100%` destructive `Z+Z->A*` Fourier cancellation AND exact $\sqrt{5}^n$ capacity while driving every single nonzero Fourier mode $|\hat{1}_I(\xi)|/|I| \to 0$ and every `|T|=2` slice fiber below `5`. Crucially (corrected in Cycle 1), on continuous $(\mathbb{R}/2.5\mathbb{Z})^{2m}$, $C_5^{\boxtimes 2m}$ has unit-cube density $0.8944^{2m} < 0.9479^{2m}$—the exact `100%` tiling separation lives instead in the **$\alpha = u_1$ Lovász potential $\Phi_I(x)$**, where $\Phi_I \equiv 1$ on 100% of $\mathbb{Z}_5^{2m}$ versus $\prod_{i=1}^3 |\Phi_I^{(\sigma_i)}(x) - 1| \ge 1$ on 100% of $\mathbb{Z}_7^n \setminus I$! Meanwhile, on `TRUE J_4`, Gowers-$U^3$ sits exponentially below $\mu^4$ (`0.02032^m`) yet `12.70^m` above trivial diagonal $\mu^6$. Testing `S_8, J_4^{\boxtimes 2}` and the 3-conjugate Galois norm floor is Cycle 1's sharpest compass for `NL-2`.
3. **Why $\Theta(\overline{C_7})$ Reaches `97.47%` of $\vartheta(\overline{C_7})$ While $\Theta_{\mathrm{lin}}(\overline{C_7})$ Stalls at `90.66%`:** Nonlinear algebraic realizations (`champR8` in $d = 8$) already obliterate linear capacity on $\overline{C_7}$. Can an analogous **quadratic / non-linearizable variety over $\mathbb{F}_7^d$** do the same on $C_7$, or does the frustrated two-scale geometry of $C_7$ (`\{\pm 2, \pm 3\}` vs `\{\pm 1\}` edges) turn quadratic phase interference against nonlinear packings too?
4. **The `W32.3` Blind Spot:** Across Stages 1–25, almost all upper-bound attempts either preserved tightness on $\overline{C_7}$ (forcing collapse to $\vartheta(C_7)$) or fell into rank/tensor/polymatroid families (forcing $\ge 3.5$). Almost ZERO genuinely non-conic, non-fitting invariants have been engineered *specifically* to land inside $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$.

---

## 5. Essential Operational Rules (Quick Reference)
- **Asymptotic Litmus Test** required before every experiment.
- **Zero Drift:** No finite-power trophies $\le 3.258840$, no `[13, 8]_7` finite grinding, no `baseR5`/`H_6`/`H_7`/`G_15`/`G_44`/`5+5` variants, no premature Lean 4 edits.
- **CPU-Only:** `CUDA_VISIBLE_DEVICES=""` on every command, `<= 24T` total, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`, `PYTHONDONTWRITEBYTECODE=1`, `Vast.ai = NO-GO` by default.
- **Independent Verification:** Every surviving Cycle 1 claim passes 100% zero-shared-code audit by `cross-field-synth`.
