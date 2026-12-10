# Stage 26 Living Theory Map — Exact Asymptotic Shannon Capacity $\Theta(C_7)$

**Status:** Rev 6 (Post-Cycle 2 Zero-Shared-Code Audited Synthesis — Dec 10, 2026)  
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
   - *Newly Closed in Stage 26 Cycle 2 (Minute-5 & Audited Kills):*
     4. **Mixed $(\mu_2, \mu_1)$ Cubic Potential (`O2-A`):** Triple-killed at Minute 5 — $\mu_1^{\otimes n}*\mathbf{1}_I$ freezes identically to a constant whenever $D_{\mathrm{act}} \to 0$ (zero 3-body coupling!), trivial DC beats the pointwise floor by `14.3056^n`, and `Bernoulli` beats every real $C_7$ crystal.
     5. **ALL Bipartite Schmidt + Fourier Entropy Uncertainty Inequalities (`O2-B`, Balanced & Unbalanced Cuts):** Refuted on Gate `G1` by `AsymS6` (`H_four + min_bal = 1.5268 > 1.4422 = euler_d4_108`) and `Fiber_EF63_x_RandSlopeShiftI5_d8` (`H_four = 0.8171`, `min_S >= 0.6585–0.6629` across ALL cuts $k=1..4$, `H_four + min_all_k = 1.4744–1.4800 > 1.4422`).
   - *How to break it (Surviving Cycle 3 Needle — `Thm S26-C2-3` + Exact $k=3$ Even-$\pm 3$-Parity Separator):* Staying strictly non-$\mu_1$, **`Theorem S26-C2-3`** proves unconditionally $\sigma^2(I) \ge 0.554958^n(1-o(1))$ and $T_{\mathcal{A}^*}^{(3)}(I) + T_{\mathcal{Z}}^{(3)}(I) \le -3/4 - (\sigma^2 - 1/2)^2 + O((0.384043 \cdot 7^\varepsilon)^n)$ (killing `Bernoulli` and 2-point `P1_lov`). Crucially, Cycle 2's red-team audit showed Gate `G1` ($C_5^{\boxtimes 2m}$) obeys the same quartic floor under non-zeroing $\mathrm{Unif}\{-1,0,1\}$ AND isolated the **exact $C_5$-vs-$C_7$ arithmetic separator at $k = 3$**: $\hat{\psi}_2(\pm 2) = 0$ leaves **`0 / 19`** odd-$\pm 3$ zero-sum triples on $C_7$ ($\kappa_3 \ge 0$ on linear codes, $> 0$ on all $C_7^{2..6}$), whereas $1 + 1 + (-2) \equiv 0 \pmod 5$ gives $\kappa_3 < 0$ on $C_5$ Gate `G1`! Cycle 3 targets the matching upper bound $|T_{\mathcal{Z}}^{(3)}(I)| < 3/4$ + non-CS control of $T_{\mathcal{A}^*}^{(3)}$ built explicitly on this positive-triple / parity-conserving $\{0, \pm 1, \pm 3\}^n$ arithmetic.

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
5. **Stage 26 Cycle 2 Certified Primal Rigidity Walls (`23/23 ALL_PASS` — DO NOT RETRY!):**
   - **Discrete Phase-Field Blurring & 1D-Stripe Dominance (`Option 4A`):** Exact $u_1^d = 0.555^d$ weight-$d$ blurring fits `303.1` weight-5 edges inside Lovász slack at $d = 5$; Motzkin–Straus ADMM collapses to $3^d$ via `2.00^d–2.30^d` 1D-stripe dominance (`AltProj_TopK_Zd <= 3.154`).
   - **Stealthy Hyperuniform Hard-Cube Glass Wall (`Blueprint O4-A`):** Continuous-torus $M$-particle spectral flow completely cured Stage 16's negative lobes ($\sigma_- \equiv 0$, `E_act` cut `99.44%` in $d=3$ and `93.8%` in $d=4$, `n_3=d` share `0.00%–0.01%`), YET jammed into an amorphous glass at `3.06^d–3.14^d` (`d=4: 97, d=5: 284, d=6: 824`) for lack of 4-point phase coherence (exact physical mirror of `Thm S26-C2-3`!).
   - **Half-Rate Multi-Subspace Rigidity & Linear-Coset Hole-Parity Cage (`Option 4B-2`):** Half-rate `[6,3]_7 / [8,4]_7` irreducible multi-subspace Hermitian SDPs give `+0.00000` gain; sub-half-rate `[7,3]_7` shows a genuine `+0.2322` Lovász lift (`3.2434 -> 3.2530`), yet discrete coset placement locks holes into rigid parity cages (`[5,2]_7`: `ub = 278–294`; `[6,3]_7`: `ub = 1,107 <= 3.216^6`).
   - **Ab-Initio Clique-Degeneration & Super-Critical Headroom Wall (`Option 4B-1`):** Across 5 non-`baseR5` templates (`C_9`, `Wagner_8`, `Asym7_tri_free`, `C7_ear_9`, `Clebsch_16`) + exact $C_9^{\boxtimes 3}$ `81`-pt partition bound, best exact $\vartheta_w(H)^{1/d} \le 3.2141$, and free-topology `m = 8` bilevel SDP collapsed `6/6` to pure cliques (`3.0886`).

---

## 3. Active Stage 26 Breakthrough Vectors (Updated Post-Cycle 2 Audit)

### Frontier U-A — Non-Conic, Non-Fitting Functional $\Phi \in \Delta(\mathcal{G})$ (`Thm S26-A1` + `Thm S26-C2-O3`)
- **Audited Seals (`Thm S26-A1` + `Thm S26-C2-O3`):** All 6 non-conic matrix/Choi/Vrana classes AND all Kneser/circular-chromatic, finite-field polar/unit-sphere, Frankl–Wilson/polynomial-zeroing, and volume/Dilworth/LP/rounding `k=2, r=11` co-normal targets are certified sealed (`7/7 ALL_PASS`). Keep U-A deprioritized unless a genuinely new combinatorial $r=11$ graph construction outside all 4 families emerges.

### Frontier U-B — Complete Nonlinear `NL-1 + NL-2` Directly on $C_7^{\boxtimes n}$ (HIGHEST LEVERAGE!)
1. **Closing Deterministic `Theta_lin(C_7) < vartheta(C_7)` & `100%` of Edge-Tolerant `NL-1` (2 Sharp Barriers Left!):**
   - **PROVED IN CYCLE 2 (`Thm S26-C2-1`, `15/15 ALL_PASS` + `1.88x` Free Bonus):** Polynomial-Degree KL–Shearer Contraction $F_{\mathrm{shift}}(M;b) \le \exp(-0.01977765\, m/\Delta)$ (ZERO row-weight cap, **`10^{+38}x`** tighter than `Thm S26-B2`!), Heavy-Column Conditioning, 1- & 2-row sparse-rational gaps, Rank-$s$ Stability, PLUS `cross-field-synth`'s free `1.31x–1.88x` asymmetric Chernoff tilt $\lambda = 1/(\Delta+1)$.
   - **PROVED IN CYCLE 2 (`Thm S26-C2-2`, `11/11 ALL_PASS`):** Basis-Free Full-Code 6th-Moment Law $\mathcal{M}_6(H)$ on ALL $n$ columns: single-point $a=0$ gives $\mathcal{M}_6(H) \ge 7^{-0.383701 n}(1-o(1))$ (`2.388x` `NL-1` edge tolerance!) vs Fujishige DP `<= 7^{-0.460589 n}` (`+0.076888 n` margin, slashing `2k=18 -> 6` and neutralizing `M_5^{\oplus k}`). X-ray of irreducible `EF [10,6]_7` & `EF [12,7]_7` reveals `91%–96%` of $\mathcal{M}_6$ lives in the Gaussian 3-pair term `15 M_2^3`!
   - **PROVED IN CYCLE 2 (`Thm S26-C2-4`, `10/10 ALL_PASS`):** Sharpened Symplectic `Thm C8-A2.1` (`11.658 -> 7.761`).
   - **Cycle 3 Option A Targets (Barriers O1-1 & O1-2):**
     - **Option A1 (Direct Joint $(\mathcal{M}_2(H), D_{\mathrm{act}}(V))$ Weight-Enumerator Contradiction):** Whenever `M_6` lacks high-order additive collapse, `Thm S26-C2-2` forces a massive 2nd-moment excess $\mathcal{M}_2(H) \ge 7^{-0.1279 n} \gg 7^{-0.1809 n}$ WHILE Lovász forces $\sum_{v \in V \cap \mathcal{A}_n \setminus \{0\}} \phi_7(v) \le 7^{\varepsilon n}$. Attack the joint $(\mathcal{M}_2, D_{\mathrm{act}})$ Delsarte/MacWilliams contradiction directly on the dual code $V$ (completely bypassing $M$-matrix factorization!).
     - **Option A2 (Linear-Weight $K = cd$ Finite-Field Darmois–Skitovich + Asymmetric Chernoff KL–Shearer):** Fold the `1.88x` asymmetric Chernoff boost into `Thm S26-C2-1` and attack linear-weight $K = cd$ via joint multi-row / BSG-entropic stability on $(Z, MZ)$.
2. **Cracking `NL-2` Directly (Cycle 3 Option B):**
   - **PROVED IN CYCLE 2 (`Thm S26-C2-3`, `15/15 ALL_PASS`):** Centered-$\tilde{u}_2$ $k=3$ quartic $\{0,1\}$-idempotence floor $T_{\mathcal{A}^*}^{(3)} + T_{\mathcal{Z}}^{(3)} \le -3/4 - (\sigma^2 - 1/2)^2 + O(0.384043^n)$, paired with `cross-field-synth`'s exact $k=3$ **$C_5$-vs-$C_7$ even-$\pm 3$-parity separator** (`0/19` odd-$\pm 3$ zero-sum triples on $C_7 \implies \kappa_3 \ge 0$ vs $1+1-2 \equiv 0 \pmod 5 \implies \kappa_3 < 0$ on $C_5$).
   - **Cycle 3 Option B Target:** Prove a matching low-additive-energy upper bound $|T_{\mathcal{Z}}^{(3)}(I)| < 3/4$ (and non-CS control of $T_{\mathcal{A}^*}^{(3)}$) explicitly leveraging this positive-triple / parity-conserving $\{0, \pm 1, \pm 3\}^n$ arithmetic so the argument MUST fail on $(C_5^{\boxtimes 2m}, \mathrm{Unif}\{-1,0,1\})$ and pass Gate `G1` cleanly!

### Frontier L-A & L-B — Targeted Algebraic Primal Probes (Cycle 3 Option C — `<= 15%` Budget)
- With every known geometric, local, spectral-glass, superlattice, polynomial-variety, multi-subspace-cage, and ab-initio weighted-core family quantitatively sealed below `3.25884`, reserve `<= 15%` budget for two fast Minute-5 purely algebraic probes: (i) $\mathbb{Z}_9$-twisted Frobenius-orbit $\overline{C_9} \boxtimes C_7^{\boxtimes 6}$ via $\zeta_9 \in \mathbb{F}_{7^3}^\times$ (`Gate: |S_0| >= 277`), and (ii) Frobenius-coupled `[7,3]_7` multi-subspace quotient blow-up $\alpha_w(Q_{\mathrm{pure}}^{\boxtimes 2})^{1/14}$ — killing immediately at Minute 5 if `<= 3.258840`.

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
