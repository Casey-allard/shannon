# Stage 26 Living Theory Map — Exact Asymptotic Shannon Capacity $\Theta(C_7)$

**Status:** Rev 5 (Mid-Cycle 2 Archive Guard + Blackboard Integration — Dec 10, 2026)  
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

4. **Naive Nonlinear `NL-2` Obstructions Killed by Gate `G1` ($C_5^{\boxtimes 2m}$) & `Thm S42` (Updated Post-Cycle 1):**
   - *Closed in Stage 25:* Raw `N_-(I)` / `L1/N`, global additive energy `Conj C6-B1` (refuted by triangularly twisted $C_5^{\boxtimes 2m}$ crystals), single-constant $L^\infty$ Fourier spikes `Conj C6-B2` (refuted by Stage 25's **symmetric fiber-switch crystals `Thm C7-S1`:** $J_4 \to S_8 \to S_{16}$), cyclotomic/Galois-norm quantization on $\mathcal{A}_n$ (`Thm S42` + 1-vertex deletion $I \setminus \{x_0\}$), and coordinate-slice conditional energy `NL2-Slice` ($J_4^{\boxtimes m}$).
   - *Newly Closed in Stage 26 Cycle 1 (Minute-5 Kills `#7`, 100% Audited):*
     1. **Relative Gowers-$U^3$ Rigidity (`U-B2a`):** Refuted on Gate `G1` by **`S_8`** (`U3_coh` plunges `1.000 -> 0.697 -> 0.634 -> 0.609`; non-degenerate `C_3_nz / M^2 = 2.180` is FLAT `O(1)` vs `J_4`'s `2.176`, a `47.5×` crash vs `J_4^2`, with `86.93%` trivial $h_i = 0$ floor!).
     2. **Physical-Space 3-Conjugate Galois-Norm Floor (`U-B2b`):** Killed by double asymptotic obstruction — for any $|I| = (\vartheta - \varepsilon)^n$, $\mathbb{E}[\Phi_I^{(\sigma_1)}] \to 0$ makes voids satisfy $1 \cdot 1 \cdot 1 = 1$ trivially, AND even at $|I| = \lfloor \vartheta^n \rfloor$, $\mathbb{E}[\Phi_I^{(\sigma_2)}] = 2.603875^n$ creates `1.429565^n` exponential slack above Lovász RMS `0.549014^n`!
     3. **Fixed Canonical-Cut Schmidt Entropy `<= 0.500`:** Refuted on Gate `G1` by `AsymS6 = Switch(J_4, I_5)` (`H_four = 0.9053`, canonical `3|3` Schmidt entropy **`0.6280 > 0.500`**); any entanglement bound must minimize over ALL balanced bipartitions.
   - *How to break it (Surviving Cycle 2 Needle — `Thm S26-C1`):* Couple **`Theorem S26-C1`** (`0.000000` Fourier mass on $\{0,\pm 2\}^{2m}\setminus\{0\}$ across ALL optimal $C_5^{\boxtimes 2m}$ crystals, `(9/125)^m -> 0` under `I \setminus \{x_0\}`, vs forced odd-$n_3$ $\hat{\psi}_2$-carrier power $\sum_{\{0,\pm 1,\pm 3\}^n\setminus\{0\}} \hat{\psi}_2(\xi) P_I(\xi) = -1 + (0.384043\cdot 7^\varepsilon)^n$ on every $I \subseteq C_7^{\boxtimes n}$) directly to **exact $\{0,1\}$-idempotence** $\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} = 7^n \widehat{\mathbf{1}_I}$ (breaking continuous 2-pt primal blindness of `Thm W21.3`!).

### 2.2 Lower-Bound Obstructions (Why Every Prior Construction Stalled at $\le 3.2588400662$)

1. **5D `baseR5` / `H_6` / `H_7` / `G_15` / `G_44` / `5+5` / `5+5+5` Gravity Well (PERMANENTLY RETIRED):**
   - *Why it stalled:* `baseR5` sits at the unique 5D negacyclic singularity $7^5 + 1 = 44 \times 382$, jammed by `|S| = 2M + h <= 742` cavity conservation, first-order phase barrier $M \in (302, 355)$, `0` free `+1`s/`(2,1)` swaps on 10D `S2a` (`282.5M`v) and 15D `S3b` (`4.75T`v$\times 8$), exact `baseR5` odd-cycle LP ceiling `134,825 < 135,093`, `G_44^2 <= 134,829`, and `G_15^3 = 49,496,015`.
2. **Single Lattices, Linear-Code Quotients, & Convex-Window Meyer Quasicrystals (PERMANENTLY SEALED):**
   - *Why they stalled:* Single lattices suffer Fubini $\mathbb{E}[\sum p_1] = M(3/7)^d$ + $\operatorname{sinc}^2$ damping; irreducible `[10, 5]_7` linear-code quotients suffer the **Quotient-$\vartheta(Q(H))$ Collapse Law** (`<= 7.00 < 8.0379` across all 18 codes) because irreducibility destroys non-edge holes $Z(H)$; Kerdock `[10,6]_7` pairs are totally unimodular (`+0`); convex-window Meyer/Kronecker cut-and-project quasicrystals pay the **Brunn–Minkowski $2^m$ penalty** $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W) \implies (2^{-m})^{1/d}$ asymptotic drag.
3. **Shift-Equivariant Catalysis, Finite-State Automata/PDAs/CFGs, & Static $C_5 \boxtimes C_7^d$ Basins:**
   - *Why they stalled:* Non-Perron obstruction (`NonPerronBarrier.lean`) forbids finite-state grammars from reaching $\vartheta(C_7)$; shift-equivariant catalysis collapses universally (`Stage19C2`); static `C_5 ⊠ C_7^{6,7}` basins (`2,577` / `8,441`) are locally jammed.
4. **Stage 26 Cycle 1 Certified Primal Rigidity Walls (100% Zero-Shared-Code Audited — DO NOT RETRY!):**
   - **Over-Packed Superlattice Clique-vs-Expander Dilemma (`L-A1`):** Forbidding half-cube vectors pushes `~M(4/7)^d` shell edges that crash exact Delsarte LP `2.5x–3.0x` below Hoffman (`M=3803: 438.68`, `M=4201: 610.90`, all `128` negacyclic HC-free `<= 201.63` vs `1,197.8` break).
   - **Continuous Hyperstatic Jamming & `>= 32%` Critical-Nucleus Barrier (`L-A2`):** `d=3 (33)` & `d=4 (108)` have `free_r_max = 1.0000` (`1,507` tight pairs vs `428` DOF); even unjammed `I_2^2` (`100` cubes, `+5%` slack) locks at `Delta = 0 OPT` through `k_del = 24` (first `+1` requires `32%` nucleus) and `I_3^2` locks through `k_del = 45`, sealing local low-degree LLL / Kotecký–Preiss polymer absorption.
   - **Two-Regime Gauss-Sum Wall & Multi-Subspace Domination Rigidity (`L-B1`):** Pure-quadratic maps DO beat $7^{4/3}$ on $\overline{C_7}^4$ (`14 > 13.39`), YET hit white-noise `E/E_rand = 1.000` on $C_7^{5,6}$; dominating (`N_0 = 0`) multi-subspace `J_4`-style unions give `0/195` `[5,3]_7` & `0/26` `[7,4]_7` gains (`K=3` exact `alpha = 343 OPT`); chiral partial-domain cubic maps (`|U|=1,200`) yield `+0` edge drop over linear (`1,151 -> 1,151`).
   - **Local Cage Clique-Cover Lock (`L-B2`):** `19/19` Venn-atom cores on non-`baseR5` `d6_chiral_1118` / `d7_chiral_3674` lock at `theta_w = 1,118 / 3,674`; carving up to `55.6%` of `euler_d4_108` gives `0` odd-cycle gain (`C_5 ⊠ H_cav = 64 OPT`, `120 OPT`).
   - *How to break all four in Cycle 2:* Abandon local perturbations and crystal-carving completely—pursue **global Fourier/phase-field alternating projection** supported on $\mathcal{Z}_d$ in $d = 6, 7, 8$, **ab-initio $\vartheta_w(G_w)^{1/d} > 3.260$ optimization** of small asymmetric separation cores, or **non-dominating ($N_0 \gg 0$)** co-designed multi-subspace switches.

---

## 3. Active Stage 26 Breakthrough Vectors (Updated Post-Cycle 1 Audit)

### Frontier U-A — Non-Conic, Non-Fitting Functional $\Phi \in \Delta(\mathcal{G})$ in the `W32.3` Window
- **Cycle 1 Audited Seals (`Theorem S26-A1` — DO NOT RETRY):** All $\otimes$-submult spectral sums ($\ge 3.874$), indefinite signature-mixing & Hadamard-splitting Lovász–Haemers (`S_27 ⊠ H_27: 3×7 = 21 < 27`, `H_27` Lorentzian `(6,1,20)`), non-normal spectral radius / asymmetric bilinear / stable rank, non-edge pair-orbit Vrana (`14/49` diagonal IS edge weight), multi-party Choi positive maps (product separability of $X_*^{\otimes k}$), and $k = 1$ integer co-normal targets.
- **Cycle 2 Option 3 Bootstrap Obstruction (`Thm S26-C2-O3`, `integration/CYCLE2_BLACKBOARD.md`):** Any sound co-normal-closed family hitting `r = 11` on $C_7^{\boxtimes 2}$ ($\sqrt{11} = 3.316625 < 3.317667$) forces its complement $S_{11} = \overline{T_{11}}$ to satisfy $\alpha(S_{11}) \le \Theta(S_{11}) \le 11 < \min(\vartheta(S_{11}) \ge 11.006916, \inf_{\mathbb{F}}\mathcal{H}_f^{\mathbb{F}}(S_{11}) \ge 12.25)$ AND $\Phi_{\{T\}}((\overline{C_7})^{\boxtimes 2}) \ge 5$, sealing ALL Kneser/circular-chromatic, finite-field polar/unit-sphere, Frankl–Wilson/polynomial-zeroing, and volume/Dilworth/LP/rounding target families.

### Frontier U-B — Complete Nonlinear `NL-1 + NL-2` Directly on $C_7^{\boxtimes n}$
1. **Closing `NL-1` / $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (ON THE 1-YARD LINE AFTER CYCLE 1!):**
   - **PROVED IN CYCLE 1 (`Theorem S26-B1`, 100% Audited):** Fujishige principal partition + Edmonds base-polytope Brascamp–Lieb Hölder + Möbius lower-rank suppression certifies for generic $M \in \mathrm{GL}_d(\mathbb{F}_7)$: `2k=14` gives $\max_C \mathcal{B}(C) \le (7/9)^7 = \mathbf{0.172182 < 0.217463}$ (piercing 3rd-block injectivity & explaining Track 2's Quotient-$\vartheta$ collapse) and `2k=18` gives $\mathbf{0.146019 < 0.148093}$ (beating full `NL-1` edge tolerance!). Plus 3-line discrete $C_7^{\boxtimes d}$ vertex-isoperimetry: $|Z(M) - A| \ge 3.571563^d$.
   - **PROVED IN CYCLE 1 (`Theorem S26-B2`, 100% Audited):** Unconditional **ALL-$K$** bounded-degree sparse-rational contraction $F(S_1 S_2^{-1}) \le (1-\delta_K)^{\lceil r_{\mathrm{mono}}(M)/(4K^5)\rceil}$ for every fixed $K \ge 1$ and all $d \ge 1$ (`0` $w_0$ or expansion hypotheses, 100% edge-tolerant!).
   - **SOLE REMAINING `NL-1` GAP FOR CYCLE 2 (Sharpened by Cycle 2 Archive Guard):** `M_5^{\oplus k}` shows $r_{\mathrm{mono}} \ge 0.6d$ & $F(M) \to 0$ alone do NOT prevent $|Z(M)|/7^d \to 1$. Cycle 2 attacks: (i) exact KL identity $\mathrm{KL}(Z\|q_5^{\otimes d}) + \mathrm{KL}(MZ\|q_5^{\otimes d}) = 2\ln(1/F(M))$ + symplectic extraction for unbounded-degree `Conj C6-A2`; (ii) **Edmonds matroid basis exchange** swapping dense 3rd-block columns of $N$ into $\widetilde{M}$ to destroy block-diagonal traps inside the `11.76%` $\Delta_2$ island before deterministic `Thm S26-B1`/Hankel–Stieltjes!
2. **Cracking `NL-2` (Low-Additive-Energy Nonlinear Core — REQUIRED for Actual $\Theta(C_7) < \vartheta(C_7)$!):**
   - **PROVED IN CYCLE 1 (`Theorem S26-C1`, 100% Audited):** Gate-`G1`-clean $\hat{\psi}_2$-carrier asymmetry law (`0.000000` on $\{0,\pm 2\}^{2m}\setminus\{0\}$ across ALL optimal $C_5^{\boxtimes 2m}$ crystals, `(9/125)^m -> 0` under `I \setminus \{x_0\}`, vs forced odd-$n_3$ carrier power $-1 + (0.384043 \cdot 7^\varepsilon)^n$ on every $I \subseteq C_7^{\boxtimes n}$).
   - **Cycle 2 Update (`#17` & `#18`):** `cross-field-synth` proved `AsymS6` ALREADY achieves `min_cut_S_ent = 0.6215 > 0.500` (`rk=23`) across ALL `10/10` balanced `3|3` cuts (ruling out any `<= 0.500` balanced-cut conjecture!). Active Cycle 2 needles: (i) **`O2-A` mixed $(\mu_2, \mu_1)$ cubic potential** $\mathcal{C}_{2,2,1}(I) = \sum_x (\mu_2^{\otimes n} * \mathbf{1}_I)^2(\mu_1^{\otimes n} * \mathbf{1}_I) \ge |I| Z_2^{-2n} Z_1^{-n}$ exploiting `Thm S26-C1`'s exact bijection $2\cdot\{0,\pm 1,\pm 3\}^n \equiv \mathcal{A}_n$ (breaking `Thm W21.3` & `Stage 18 Iso IV`); (ii) joint `H_four + min_cut_S` & unbalanced-cut stress tests.

### Frontier L-A & L-B — Primal Escapes Beyond Cycle 1's 4 Certified Rigidity Walls (`> 3.258840066218353`)
- With `L-A1`, `L-A2`, `L-B1`, `L-B2` sealed AND Cycle 2's Archive Guard catching that **discrete $7^d$-grid $\mathcal{Z}_d$ RRR/DR/GS phase retrieval** ALREADY stalled in Stage 16 (`1,109 / 3,670 / 12,111` due to dumping `61%–86%` energy into $\{\pm 3\}^d$ with $\sigma_- \sim 1.6^d$), Cycle 2 primal exploration pivots strictly to:
  1. **Continuous-Torus $M$-Particle Spectral-Guided Flow (`O4-A`):** $X \in (\mathbb{R}/3.5\mathbb{Z})^{M\times d}$ (automatic $\sigma \ge 0$, targeting real champions' `63%–88%` $n_3 = 1, 2$ shell concentration);
  2. **Sub-Critical Non-Dominating ($N_0 \gg 0$) `[6,3]_7`/`[8,4]_7` Multi-Subspace Switches & Ab-Initio $\vartheta_w(G_w)^{1/d} > 3.260$ Asymmetric Core Synthesis (`O4-B`).**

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
