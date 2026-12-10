# Stage 26 Living Theory Map — Exact Asymptotic Shannon Capacity $\Theta(C_7)$

**Status:** Rev 1 (Launch — Dec 10, 2026)  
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
- **Cross-Disciplinary Invention Space:**
  - Genuinely **multi-party / non-1-marginal quantum-graph or entanglement-assisted invariants** (e.g., bipartite/tripartite non-commutative operator norms or non-1-marginal completely bounded / Haagerup-like norms that avoid both `SEP_m` 1-marginal collapse and `Thm W2-21` ONB stabilization).
  - **Free-probability / von Neumann / operator-algebraic spectral functionals** (free cumulants, non-commutative entropy/capacity on graph $C^*$-algebras or operator systems without collapsing to single-party `NPA_k`).
  - **Non-linearizable tropical, submodular, or nonlinear-potential spectrum functionals** (nonlinear variational free energies on the independence/non-edge hypergraph that are strictly non-conic yet super-additive under $\boxtimes$ in log-space).

### Frontier U-B — Complete Nonlinear `NL-1 + NL-2` Directly on $C_7^{\boxtimes n}$
1. **Closing `NL-1` / $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (Only 2 Lemmas Left from Stage 25 — Must Stay 100% Edge-Tolerant!):**
   - **Lemma U-B1 (Higher-Moment / Chernoff / Hypercontractive $Z(M)$ Hole-Packing):** Upgrade Stage 25 `Thm C9-B2'`'s 2nd-moment Chebyshev bound ($|Z(M)|/7^d \le (7/9)^d = 0.7778^d$) to a higher-moment, exponential-tilt (Chernoff), or hypercontractive bound beating the 3rd-block injectivity density floor $0.217463^d$ (note $(7/9)^7 = 0.172 < 0.2175$!). This simultaneously pierces `Thm C8-A2.0`'s `11.76%` $\Delta_2$ interior island AND mathematically explains Track 2's Quotient-$\vartheta(Q(H))$ collapse!
   - **Lemma U-B2 (Lift `Thm C9-B1A` Past $K=2$ into `Thm C9-B1B`'s $w_0 \ge 3$ Cluster Expansion):** Extend the unconditional weight-$\le 2$ local factor-graph Cauchy–Schwarz + universal SVD contraction (`Thm C9-B1A`) to $K = 3$ (or general sparse-rational $K \ge 3$), bridging cleanly into `Thm C9-B1B`'s cluster expansion while remaining 100% edge-tolerant (`|E_U| \le 7^{0.075756 n}`).
2. **Cracking `NL-2` (Low-Additive-Energy Nonlinear Core — REQUIRED for Actual $\Theta(C_7) < \vartheta(C_7)$!):**
   - Attack exact binary `{0, 1}`-integrality convolution $7^n \widehat{\mathbf{1}_I} = \widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I}$ across $\mathcal{Z}_n + \mathcal{Z}_n \to \mathcal{A}_n \setminus \{0\}$ (`Thm C5-1`: `99.98%` destructive phase cancellation required on $C_7^{\boxtimes n}$) via:
     - **Inverse Gowers-$U^3$ / Bounded-Piece Freiman Quadratic Phase Rigidity** (leveraging the Stage 25 insight that $C_5^{\boxtimes 4m}$'s fiber-switch killers $J_4, S_8, S_{16}$ are bounded-piece unions of affine/quadratic pieces with large $U^3$-norm, NOT truly $U^3$-uniform!).
     - **Dilute-Void Non-Convex $\{0, 1\}$ Geometry on $(\mathbb{R}/3.5\mathbb{Z})^n$** (exploiting the `0.947905^n` continuous-torus packing dilution vs $C_5$'s exact `100%` tiling on $(\mathbb{R}/2.5\mathbb{Z})^2$, where $J_4$ and $S_{16}$ remain exact tilings!).
   - **Mandatory Minute-5 Gate `G1` Survival:** Every `NL-2` proposal must immediately survive `I_5^m, Twisted_C5, J_4, S_8, S_16, J_4^{\boxtimes m}` AND 1-vertex deletion `I \setminus \{x_0\}` before any compute is spent.

### Frontier L-A — Direct Asymptotic $d \to \infty$ Infinite-State / Non-Periodic Lower Bounds (`> 3.258840066218353`)
- **Goal:** Escape `NonPerronBarrier.lean` and every finite-dimension periodic ceiling by building genuine $d \to \infty$ constructions (also directly testing whether $\Theta(C_7) = \vartheta(C_7)$ could be true!):
  - **Probabilistic-Combinatorial / Semi-Random Methods:** Rödl nibble, template + absorption, alteration/local-lemma packings on $C_7^{\boxtimes d}$ or $(\mathbb{R}/3.5\mathbb{Z})^d$ (starting from non-trivial base structures so raw alteration doesn't stall at $O(d \cdot (7/3)^d)$).
  - **Statistical-Physics High-Fugacity Hard-Core Gas / Cluster Expansions & Multi-Scale Hierarchical Renormalization:** Pirogov–Sinai or Dobrushin-style polymer expansions / hierarchical scale-coupled packings on $(\mathbb{R}/3.5\mathbb{Z})^d$ or $C_7^{\boxtimes d}$ where phase coherence is maintained across scales without finite transfer-matrix periodicity.
  - **Non-Convex Bohr-Set & Nonlinear-Phase Packings:** Explicitly break Stage 25's Brunn–Minkowski $2^m$ obstruction by replacing convex acceptance windows $W$ with **non-convex, fractal, Cantor-like, or multi-lobe difference-avoiding acceptance windows** (`vol(W-W) / vol(W) << 2^m`) or nonlinear phase maps on $(\mathbb{R}/3.5\mathbb{Z})^d$.

### Frontier L-B — Genuinely Nonlinear Degree-2+ Algebraic Varieties over $\mathbb{F}_7^d$ & Non-`baseR5` Asymmetric Weighted Cores
- **Goal:** Construct genuinely nonlinear algebraic independent sets—e.g., quadratic/cubic level sets $Q(x) \in S \subset \mathbb{F}_7^r$ (escaping linear-code Quotient-$\vartheta$ collapse & `Theta_lin <= 3.3177` limitations via quadratic Gauss-sum phase interference!) or non-`baseR5` asymmetric weighted blow-up cores where verified $\alpha_w(G^{\boxtimes k})^{1/(kd)} > 3.258840066218353$.
- **Strict Early Kill Gate:** Any finite-dimensional core must clear `3.2588400662` asymptotically (either directly or via a verified blow-up capacity bound); mutate or kill immediately if capped below `3.258840`.

---

## 4. Unexplained Structural Anomalies & High-Leverage Open Clues

1. **The Primal–Dual $Z(M)$ Unification (Stage 25 Cycle 9):** Track 2's Quotient-$\vartheta(Q(H))$ collapse on irreducible `[10, 5]_7` codes (`<= 7.00 < 8.0379`) and Track 1's `Thm C9-B2'` active-pool double-basis inequality govern the **exact same object**: the non-edge hole set $Z(M) = \mathbb{F}_7^d \setminus (\{-1,0,1\}^d + M^T\{-1,0,1\}^d)$. Closing the gap from 2nd-moment $(7/9)^d = 0.7778^d$ to $0.2175^d$ via higher-moment / Chernoff concentration unlocks BOTH sides simultaneously.
2. **The $C_5^{\boxtimes 4m}$ Fiber-Switch Crystal Anomaly (`J_4 -> S_8 -> S_{16}`):** These piecewise-affine crystals achieve exact `100%` destructive `Z+Z->A*` Fourier cancellation AND exact $\sqrt{5}^n$ capacity while driving every single nonzero Fourier mode $|\hat{1}_I(\xi)|/|I| \to 0$ and every `|T|=2` slice fiber below `5`—yet they are built strictly from **bounded-piece affine/quadratic switches** (high Gowers-$U^3$ norm!) and tile $(\mathbb{R}/2.5\mathbb{Z})^n$ at **100% density** (zero void dilution!). On $C_7^{\boxtimes n}$, exact tiling is impossible (`0.947905^n` void volume ratio!). This contrast is the sharpest compass for cracking `NL-2`.
3. **Why $\Theta(\overline{C_7})$ Reaches `97.47%` of $\vartheta(\overline{C_7})$ While $\Theta_{\mathrm{lin}}(\overline{C_7})$ Stalls at `90.66%`:** Nonlinear algebraic realizations (`champR8` in $d = 8$) already obliterate linear capacity on $\overline{C_7}$. Can an analogous **quadratic / non-linearizable variety over $\mathbb{F}_7^d$** do the same on $C_7$, or does the frustrated two-scale geometry of $C_7$ (`\{\pm 2, \pm 3\}` vs `\{\pm 1\}` edges) turn quadratic phase interference against nonlinear packings too?
4. **The `W32.3` Blind Spot:** Across Stages 1–25, almost all upper-bound attempts either preserved tightness on $\overline{C_7}$ (forcing collapse to $\vartheta(C_7)$) or fell into rank/tensor/polymatroid families (forcing $\ge 3.5$). Almost ZERO genuinely non-conic, non-fitting invariants have been engineered *specifically* to land inside $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$.

---

## 5. Essential Operational Rules (Quick Reference)
- **Asymptotic Litmus Test** required before every experiment.
- **Zero Drift:** No finite-power trophies $\le 3.258840$, no `[13, 8]_7` finite grinding, no `baseR5`/`H_6`/`H_7`/`G_15`/`G_44`/`5+5` variants, no premature Lean 4 edits.
- **CPU-Only:** `CUDA_VISIBLE_DEVICES=""` on every command, `<= 24T` total, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`, `PYTHONDONTWRITEBYTECODE=1`, `Vast.ai = NO-GO` by default.
- **Independent Verification:** Every surviving Cycle 1 claim passes 100% zero-shared-code audit by `cross-field-synth`.
