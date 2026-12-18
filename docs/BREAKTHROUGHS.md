# Mathematical Breakthroughs & Novel Discoveries

This document highlights the principal mathematical breakthroughs, world-record constructions, zero-computer obstruction theorems, and novel computational/formal methods produced across our research on the Shannon capacity of the 7-cycle:

$$\Theta(C_7) := \sup_{d \ge 1} \alpha(C_7^{\boxtimes d})^{1/d}, \qquad 3.258840066218353 \le \Theta(C_7) \le 3.317667207395.$$

Every result is tagged with its exact epistemic verification tier:
- **`[Lean 4 Certified]`** — Machine-checked in [`ShannonC7/`](../ShannonC7/) (`leanprover/lean4:v4.32.2`, Mathlib `v4.32.2`, zero `sorry`, zero `native_decide`, zero `partial`, standard axioms `{propext, Classical.choice, Quot.sound}` only).
- **`[Lean 4 Prototype — 0 sorry]`** — Standalone pure-kernel Lean 4 proof in [`research/stage*/lean_proto/`](../research/README.md) compiled with zero `sorry`, zero `native_decide`, and `#print axioms` checked, awaiting modular promotion into `ShannonC7/`.
- **`[Zero-Solver-Trust Audited]`** — Exact integer, rational, or algebraic witness/proof independently verified from scratch with zero shared code (not yet formalized in Lean 4).
- **`[Audited Analytic/Computational]`** — Independently audited numerical or theoretical result.

---

## 1. Asymptotic & Finite-Power Lower-Bound World Records

### 1.1 Pure-Kernel Asymptotic Lower Bound for $\Theta(C_7)$ `[Lean 4 Certified]`
- **Result:** $\displaystyle \Theta(C_7) \ge \frac{3258840066218353}{10^{15}} = 3.258840066218353$ (certified at dimension $d = 340$ in [`ShannonC7/Wave26Lower.lean`](../ShannonC7/Wave26Lower.lean), exported via [`c7_shannonCapacity_sandwich`](../ShannonC7/Main.lean)).
- **Why It Matters:** Strictly surpasses the 2026 literature records—Gao (`3.258789`), Buys–Polak–Zuiddam (`3.25882798`), and Tandon (`3.25883262`)—and improves Polak–Schrijver ($367^{1/5} \approx 3.257866$) by $+0.0009741$.
- **Novel Mechanism (`Vec4` Signature Monoid):** Instead of storing gigantic lookup tables for higher-dimensional blowups, `Wave26Lower.lean` introduces an associative-commutative 4-state signature monoid (`Vec4`) over iterated `s2aProd` chains of the 5D core `baseR5` paired with an asymmetric port coupling (`inp20_s1_w26`) inside a 3-slot $S_{3b}(R_{40}, R_{75}, R_{55})$ blowup. This achieves $+8.856 \times 10^{-7}$ over Wave 25 ($284\times$ Wave 25's gain) with **zero new trie or `Vec16` tables**.
- **Strict Certified Progression (`c7_lower_hierarchy_w26`):** A 14-step machine-checked strict chain in [`ShannonC7/Main.lean`](../ShannonC7/Main.lean):
  `FrontierLower (3.258822358)` $<$ `PortfolioLower (3.258827799)` $<$ `TandonLower (3.258835619)` $<$ `ParityPeakLower (3.258838086)` $<$ `W2BLower (3.258838151)` $<$ `S3bJ45Lower (3.258838602)` $<$ `Wave18..25Lower` $<$ **`Wave26Lower (3.258840066218353)`**.

### 1.2 World-Record Lower Bound for the Complement $\Theta(\overline{C_7})$ `[Lean 4 Certified]`
- **Result:** $\displaystyle \Theta(\overline{C_7}) \ge \frac{2056599295491104}{10^{15}} = 2.056599295491104$ vs. Lovász upper bound $1 + \sec(\pi/7) \approx 2.109916264$ ([`ShannonC7/Stage20Records.lean`](../ShannonC7/Stage20Records.lean), `c7_compl_sandwich_s20`).
- **Why It Matters:** Closes **27.18%** of the entire pre-Stage-20 gap above our earlier $d=140$ record (`2.036699207167477` in [`ShannonC7/ComplementLower.lean`](../ShannonC7/ComplementLower.lean)) and dramatically exceeds Bohman–Holzman's benchmark $17^{1/4} \approx 2.030543$.
- **Novel Mechanism:** An algebraic 8-dimensional `H₆` realization `champR8` in $(\overline{C_7})^{\boxtimes 8}$ with port weight profile `[319, 308, 6, 6, 0, 1, 1]` lifted via `BPZTables` (`K4a(S3b(S2a^6))`) to dimension $d = 6144$, accompanied by an exact finite-power ladder up to $\alpha((\overline{C_7})^{\boxtimes 10}) \ge 1{,}280$.

### 1.3 Certified Finite-Power Ladder $\alpha(C_7^{\boxtimes d})$ & Catalytic Separations `[Lean 4 Certified]` / `[Zero-Solver-Trust Audited]`
- **Certified $d = 1..20$ Records (`ShannonC7/`):**
  - Exact small powers: $\alpha(C_7) = 3$, $\alpha(C_7^{\boxtimes 2}) = 10$, $\alpha(C_7^{\boxtimes 3}) = 33$ ([`AlphaC7Cube.lean`](../ShannonC7/AlphaC7Cube.lean)).
  - Pure-kernel finite sandwiches: $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ and $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ ([`AlphaC7Quad.lean`](../ShannonC7/AlphaC7Quad.lean)), plus conditional reduction $\alpha(C_7^{\boxtimes 4}) \le 113 \implies \alpha(C_7^{\boxtimes 5}) \le 395$ ([`ConvexCornerAndQuad113Reduction.lean`](../ShannonC7/ConvexCornerAndQuad113Reduction.lean)).
  - High-dimensional pure-kernel lower records: $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$ ([`Pow6Lower.lean`](../ShannonC7/Pow6Lower.lean)), $\alpha(C_7^{\boxtimes 8}) \ge 12{,}143$ ([`Stage21Records.lean`](../ShannonC7/Stage21Records.lean)), $\alpha(C_7^{\boxtimes 9}) \ge 39{,}684$ ([`Stage21C2Records.lean`](../ShannonC7/Stage21C2Records.lean)), $\alpha(C_7^{\boxtimes 10}) \ge 134{,}753$ ([`Pow20Lower.lean`](../ShannonC7/Pow20Lower.lean)), $\alpha(C_7^{\boxtimes 15..17}) \ge 49{,}496{,}279 / 150{,}928{,}469 / 499{,}837{,}158$ ([`Pow15to19Lower.lean`](../ShannonC7/Pow15to19Lower.lean)), $\alpha(C_7^{\boxtimes 18}) \ge 1{,}643{,}048{,}719$ and $\alpha(C_7^{\boxtimes 19}) \ge 5{,}359{,}696{,}580$ ([`Stage21C2Records.lean`](../ShannonC7/Stage21C2Records.lean)), and $\alpha(C_7^{\boxtimes 20}) \ge 18{,}184{,}849{,}857$ ([`Wave26Lower.lean`](../ShannonC7/Wave26Lower.lean)).
  - Additional Tier II exact-integer records (not yet promoted to Lean 4): $\alpha(C_7^{\boxtimes 7}) \ge 3{,}686$, $\alpha(C_7^{\boxtimes 4}) \le 112$, $\alpha(C_7^{\boxtimes 5}) \le 392$, and $d = 11..14$ (`407,155`, `1,352,834`, `4,450,641`, `14,555,236`).
- **Catalytic Strong-Product Separations `[Lean 4 Certified]`:**
  - $\alpha(C_7^{\boxtimes 2} \boxtimes C_5) \ge 23 > 10\sqrt{5}$ ([`Pow15to19Lower.lean`](../ShannonC7/Pow15to19Lower.lean)), $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 74$ and $\alpha(C_5 \boxtimes C_7^{\boxtimes 4}) \ge 236$ ([`Stage20Records.lean`](../ShannonC7/Stage20Records.lean)), plus general vertex-transitive and Paley quadratic-lift theorems for $p \in \{5, 13, 17, 29\}$ ([`Stage21Records.lean`](../ShannonC7/Stage21Records.lean)).

---

## 2. Novel Primal Structures & Packing Geometry

### 2.1 Continuous 7-Torus Open-Cube Equivalence `[Lean 4 Certified]`
- **Result:** For every $d \ge 1$, $\alpha(C_7^{\boxtimes d})$ equals the maximum number of disjoint open side-2 hypercubes that can be packed into the continuous torus $(\mathbb{R}/7\mathbb{Z})^d$ (equivalently, unit-cube $L_\infty$ packing on $(\mathbb{R}/3.5\mathbb{Z})^d$), and $\Theta(C_7 \boxtimes \overline{C_7}) = 7$ ([`ShannonC7/ContinuousTorusAndCatalytic.lean`](../ShannonC7/ContinuousTorusAndCatalytic.lean)).
- **Significance:** Establishes a rigorous continuous-geometry bridge showing that discrete graph packings in $C_7^{\boxtimes d}$ and continuous $L_\infty$ torus tilings are identically equivalent.

### 2.2 Zero-Loss $K_{7/2}$ Function-Graph Ladder `[Lean 4 Prototype — 0 sorry]`
- **Result:** Pure $K_{7/2}$ function-graph (circular-homomorphism) packings match the global finite-power records through $d = 6$ and nearly match $d = 7$: $\alpha_{\mathrm{func}}(C_7^{\boxtimes 3..7}) \ge 33, 108, 367, 1109, 3684$, alongside a zero-triple sheared-square supermultiplicativity witness $\alpha(W_L^{\boxtimes 2}) \ge 1{,}108 > 33^2 = 1{,}089$ ([`research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean), [`Stage22C2.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C2.lean)).

### 2.3 Spontaneous Chiral Symmetry Breaking & `(1,3,6)` Wave Condensation `[Lean 4 Prototype — 0 sorry]` / `[Zero-Solver-Trust Audited]`
- **Discovery:** Dropping $-I$ / dihedral reversal symmetry ($D_7$) on $C_7^{\boxtimes 7}$ reveals a dramatic phase transition: optimal packings spontaneously break chirality ($|S \cap (-S)| = 0$) and condense onto the coherent `(1,3,6)` raised-cosine wave (`4.337×` contrast, `#1` of `77,659` hyperplanes in $\mathbb{F}_7^7/\mathbb{Z}_7$).
- **Verified Witnesses:**
  - `3,426` strictly chiral ($|S \cap (-S)| = 0$) independent set in $C_7^{\boxtimes 7}/\mathbb{Z}_7$ (`492` orbits, `+427` over $C_7^7/(D_7 \times \mathbb{Z}_2) = 2{,}999$), plus zero-triple `3,404` in $W_{6^7}(6,1,3,6,0,0,0)/\mathbb{Z}_7$ ([`research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean), [`audit_c2.md`](../research/02_discovery_stages/stage23/cycle2/audit_c2.md)).
  - `3,430` strictly chiral multi-fiber $d = 7$ packing (`0` edges, $|S \cap (-S)| = 0$, independently verified in [`research/04_specialized_attacks/asymptotic_dual_attack/audit/AUDIT_REPORT.md`](../research/04_specialized_attacks/asymptotic_dual_attack/audit/AUDIT_REPORT.md)).
- **Integrality-Gap Inversion Law:** Across sheared $5^d$ and $6^d$ waveguides, higher LP/$\vartheta'$ ceilings or lower average degree systematically *fail* to pack densely unless coherent `(1,3,6)` alignment is present (e.g., `circ(1,4,6,2,3)` has $\vartheta' = 385.37$ yet stalls at `303`, whereas coherent $W_{55555}$ has $\vartheta' = 376.55$ and packs `367`).

### 2.4 Divergence-Free 4D Euler Shear & 2-Flank Horseshoe Packing `[Zero-Solver-Trust Audited]`
- **Discovery:** Modeling $L_\infty$ packing on $(\mathbb{R}/7\mathbb{Z})^4$ as a divergence-free incompressible Euler shear flow breaks the flat Korobov lattice ceiling (`105 -> 107`) continuously, and counter-propagating 2-flank horseshoe partitioning reaches the exact optimal `108` in $d = 4$ (`0` edges across all `5,778` pairs, audited in [`research/04_specialized_attacks/saturn_geometry_c7/audit/AUDIT_SATURN_REPORT.md`](../research/04_specialized_attacks/saturn_geometry_c7/audit/AUDIT_SATURN_REPORT.md)).

### 2.5 Exact 5-Diagonal $C_7^2$ Theorem & Waveguide Closures `[Lean 4 Prototype — 0 sorry]`
- **Result:** All three non-isomorphic 35-vertex 5-diagonal subgraphs $G_{35} \subset C_7^{\boxtimes 2}$ have exact independence number $\alpha(G_{35}) = 9$ (certified via 41-node pure-kernel clique-branching in [`Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean)). Consequently, every 10-vertex independent set of $C_7^{\boxtimes 2}$ must hit at least 6 of the 7 diagonals, collapsing exact waveguide upper bounds to `W_{(1,1,2,2)}({0,4}) <= 108`, `W_{(1,2,3,-1)}({0,2}) <= 108`, and `H_{(1,1,2,2,3)} <= 378 < 401.94`.

---

## 3. Landmark Universal Upper-Bound Barrier Theorems

A major scientific outcome of this project is a near-complete structural map explaining **why** Lovász's 1979 bound $\vartheta(C_7) \approx 3.3176672$ has resisted 47 years of upper-bound attacks. Many of these proofs are **zero-computer** and/or **pure-kernel Lean 4 certified**.

### 3.1 The Complement-Sacrifice Lock (`ComplementDuality` & `Thm W32.3`) `[Lean 4 Certified]` / `[Audited Analytic]`
- **Theorem:** Because $\Theta(C_7 \boxtimes \overline{C_7}) = 7$ while $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$, **any** $\boxtimes$-submultiplicative upper bound $\Phi$ with $\Phi(C_7) < \vartheta(C_7)$ MUST strictly sacrifice tightness on the complement: $\Phi(\overline{C_7}) > \vartheta(\overline{C_7}) \approx 2.109916264$ ([`ShannonC7/ComplementDuality.lean`](../ShannonC7/ComplementDuality.lean)).
- **Sharpening (`Thm W32.3`):** If $\Phi$ is also tight on the pentagon ($\Phi(C_5) = \sqrt{5}$), circular graph embeddings pin it to the narrow window $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$ ([`research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md`](../research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md)). This single criterion serves as a rapid litmus test eliminating dozens of candidate functionals before touching $C_7^{\boxtimes d}$.

### 3.2 Complete Asymmetric All-Power Copositive Cone Collapse `[Lean 4 Certified]`
- **Theorem:** For *any* real matrix $M$ (with **zero** symmetry, convexity, or cone-family assumptions), if every Kronecker power $M^{\otimes k}$ ($k \ge 1$) is copositive on the nonnegative orthant, then either $\frac{1}{2}(M + M^T) \succeq 0$ or $M \ge 0$ entrywise ([`ShannonC7/ConicSubmultCollapse.lean`](../ShannonC7/ConicSubmultCollapse.lean)).
- **Consequence:** Permanently seals **every** $\otimes$-closed copositive conic relaxation—including PSD, copositive, Schrijver $\vartheta'$, and asymmetric variants—at $\ge \vartheta(C_7)$ (or $\ge 3.5$).

### 3.3 Unconditional All-$d \ge 4$ Collapse of `THETA + SA_3 + CLQ + MET` `[Lean 4 Prototype — 0 sorry]`
- **Theorem (`thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`):** Combining Lovász's 2-point PSD constraint with the full 3-point Sherali–Adams hierarchy (`SA_3`), ALL 3-point $2^d$-box clique inequalities (`CLQ`), and ALL 3-point metric inequalities (`MET`) collapses identically to $\vartheta(C_7)^d$ for **every $d \ge 4$** ([`research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean), `242/242` public theorems compiled and `#print axioms`-verified in [`audit_c2.md`](../research/02_discovery_stages/stage23/cycle2/audit_c2.md)).
- **Novel Proof Architecture:** Zero-float $\mathbb{Q}(\cos\pi/7)$ Fourier Gram PSD certificates plus exact bit-packed branch-and-bound over `102,136,139` 3-point $2^d$-cliques for the Frobenius base dimensions $d \in \{4, 5, 6, 7\}$, lifted to every $d \ge 4$ via strong-product tensor closure ($\langle 4, 5, 6, 7 \rangle_{\mathbb{N}} = \{d \ge 4\}$).

### 3.4 Sublinear Lovász–Schrijver $N_+^{o(n)}$ & 1-Vertex Schrijver $(3/7)^d$ Collapse `[Lean 4 Prototype — 0 sorry]` / `[Audited Analytic]`
- **Sublinear $N_+$ (`Thm S48'`):** A 10-line zero-computer proof establishes $\lim_{n\to\infty} N_+^{k(n),\mathrm{sym}}(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ for **every** sublinear round schedule $k(n) = o(n)$ ([`research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md`](../research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md)).
- **1-Vertex Schrijver (`thm_D23C2_one_vtx_schrijver_asymptotic_collapse`):** Proved unconditionally for all $d \ge 1$ in [`Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean) that $1 + \vartheta'(C_7^{\boxtimes d} \setminus N[0]) \ge (1 - O((3/7)^d))\vartheta(C_7)^d \to \vartheta(C_7)$; empirically, full untruncated `16,564`-dim `Las_{1.5}(C_7^{\boxtimes 5})` collapses to `401.928` vs $\vartheta^5 = 401.9427$ ($\le 0.004\%$ gap).

### 3.5 Total Matrix-Rank, Fractional Haemers & $s$-Tensor Fitting Collapse `[Lean 4 Certified]` / `[Lean 4 Prototype — 0 sorry]` / `[Audited Analytic]`
- **Universal-Field Fractional Haemers (`thm_C23C2_fractional_haemers_odd_cycle`):** A 3-line Grassmann submodularity proof establishes $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$ and $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}^c) = (2m+1)/m$ over **every field $\mathbb{F}$** ([`Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean)), extending [`ShannonC7/MinrankLower.lean`](../ShannonC7/MinrankLower.lean) and [`ShannonC7/HigherOrderPartitionRank.lean`](../ShannonC7/HigherOrderPartitionRank.lean).
- **All $\boxtimes$-Closed $s$-Tensor Supports (`Thm W26.1`) & All 9 3-Tensor Haemers Functionals (`Thm W2-12/13/15`):** Oblique telescoping-projection peeling collapses **every** sound $\boxtimes$-closed $s$-tensor support ($\forall s \ge 2$) and all 9 standard 3-tensor asymptotic-spectrum fitting functionals (Strassen $\zeta^\theta$, CVZ $F_\theta$, slice/geometric/$G$-stable rank, dual-`cb`, Haagerup, etc.) to $\ge \mathcal{H}_f(C_7) = 3.5$ ([`PRIOR_BARRIERS_INDEX.md`](../research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md)).
- **Complete All-Field Refutation of Conjecture B2.3:** Proved that slice rank *can* beat Haemers minrank without $\otimes$-stability ($\mathrm{SR}_{\mathbb{F}}(G) < \mathrm{minrk}_{\mathbb{F}}(G)$) via `Cay(Z_41, H_10)^c` ([`ShannonC7/Stage21C2Records.lean`](../ShannonC7/Stage21C2Records.lean), `conj_b23_refuted_cay41`) and `T_ori` across 100% of fields ([`Stage22C1.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean)).

### 3.6 Zero-Trig Equivariant Topology & Cohomology Seal `[Lean 4 Certified]`
- **Theorem (`p7_multilinear_biclique_separation`):** Using a zero-trigonometry rational-circle multilinear biclique separation in [`ShannonC7/Stage21C2Records.lean`](../ShannonC7/Stage21C2Records.lean), we proved that all equivariant topological chromatic bounds—including Box complexes, `Hom(T, C_n^d)`, and $\mathbb{Z}_7$ Fadell–Husseini cohomological index bounds—are permanently capped at asymptotic rate $\le 2 < \vartheta(\overline{C_7}) \approx 2.1099$.

### 3.7 Holevo–Restricted-Invertibility Collapse of Entangled-ONB Stabilization (`Thm W2-21`) `[Audited Analytic]`
- **Theorem:** Combining Spielman–Srivastava Restricted Invertibility with the von Neumann Asymptotic Equipartition Property, `Thm W2-21` proves $M_{\mathrm{ON}}^{\mathrm{stab}}(f_m) \ge \Phi_{\mathrm{Hol}}(G)/f_m^0 > \vartheta(G)$ ([`research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md`](../research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md)). Together with `Thm S80(a)` (sealing all 1-marginal cones $\mathcal{C}_m \supseteq \mathrm{SEP}_m$), this closes the last remaining Lovász-umbrella / orthogonal-representation corner.

### 3.8 Non-Perron Algebraic Barrier `[Lean 4 Certified]`
- **Theorem (`lovaszThetaC7_pow_not_perron`, `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`):** Because the minimal cubic of $\vartheta(C_7)$ has a Galois conjugate $\lambda_3 \approx -11.59$ of strictly larger modulus, $\vartheta(C_7)^d$ is **never** a Perron number for any $d \ge 1$, so no finite nonnegative integer transfer matrix (or 2-state SFT) can achieve $\vartheta(C_7)$ ([`ShannonC7/NonPerronBarrier.lean`](../ShannonC7/NonPerronBarrier.lean), [`SheafAndSFTBarriers.lean`](../ShannonC7/SheafAndSFTBarriers.lean)).

---

## 4. Exact Linear-Code Capacity & Fourier-Analytic Discoveries

### 4.1 Exact Linear Shannon Capacity of Prime Cycle Complements `[Lean 4 Certified]`
- **Theorem (`LinearPrimeCayley.lean`, Theorems G13, G15 & Cor G15b):** Pure-kernel Lean 4 proof that for every prime $p \ge 5$, $\alpha_{\mathrm{lin}}((\overline{C_p})^{\boxtimes d}) = p^{\lfloor d/3 \rfloor}$ for $p=7$, giving the exact linear Shannon capacity:
  $$\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} \approx 1.912931 < 2.056599 \le \Theta(\overline{C_7}),$$
  proving a strict linear-vs-nonlinear Shannon capacity separation (`c7_compl_linear_vs_nonlinear_gap` in [`ShannonC7/Main.lean`](../ShannonC7/Main.lean)), plus an infinite family of prime Cayley graphs with $\Theta_{\mathrm{lin}}(G) < 2 \le \alpha(G)$ ([`ShannonC7/LinearPrimeCayley.lean`](../ShannonC7/LinearPrimeCayley.lean)).

### 4.2 Lovász Fourier-Idempotence Defect & Hard-Core 3-Wave Annihilation Identity `[Zero-Solver-Trust Audited]`
- **Exact Conservation Law:** Every independent set $S \subseteq V(C_7^{\boxtimes d})$ obeys the exact Fourier defect identity $\Delta_\vartheta(S) = 1 - |S|/\vartheta(C_7)^d = \frac{1}{7^d |S|}\sum_{\xi \in U_d} \widehat{f_d}(\xi)|\widehat{\mathbf{1}_S}(\xi)|^2$, while optimal packings concentrate `92.0%` ($d=5$) to `99.33%` ($d=10$) of their Parseval energy inside the Lovász kernel modes ($\{\pm 3\}$) ([`research/01_spectral_and_upper_atlas/discovery_v5_archive/stage1_spectral_report.md`](../research/01_spectral_and_upper_atlas/discovery_v5_archive/stage1_spectral_report.md)).
- **Hard-Core 3-Wave Identity ($K_3 - 1$):** Exact identity coupling the real-space $\{0,1\}$ idempotence of $S$ to stop-band triple-wave interference, verified to `< 1e-12` across witnesses up to $d=7$ (`3,430`) in [`research/04_specialized_attacks/boolean_3wave_attack/audit/AUDIT_REPORT.md`](../research/04_specialized_attacks/boolean_3wave_attack/audit/AUDIT_REPORT.md).

### 4.3 $C_7$-Exclusive Constant Negative-Edge 4-Triple Kernel (`Thm G78(c)`) `[Audited Analytic]`
- **Discovery:** An equalized 4-triple distribution yields an identically constant negative edge value $\eta_{\mathrm{eq}} = -0.094412713344$ across all 8 edge pairs of $C_7$, contrasting sharply with $+0.309017$ on $C_5$ ([`research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md`](../research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md)).

### 4.4 Linear-Code Exact `R_sat^*` Refutation, Block-Kronecker No-Go & Matroid Structure `[Zero-Solver-Trust Audited]`
- **Refutation of $R_{\mathrm{sat}}^* = 1/4$ and $w_0^{(4)} = 15$:** Constructed explicit, zero-solver-trust primal saturation witnesses proving that private-glued active-free codes `H_{15,4}^{priv_glue}(2,2)`, `(3,3)`, and `(2,3)` **exactly saturate** $\vartheta(C_7)^{15}$ at dual rate $R = 4/15 = 0.2667 > 1/4$ (`0` violations across `7.52M` coset-codeword pairs, `max|avg_cos + 1| < 5e-14`), whereas `0/61` multi-private gluings at $n \in \{12, 13, 14\}$ saturate ([`research/04_specialized_attacks/gen25_linear_exact_attack/audit/AUDIT_GEN25_REPORT.md`](../research/04_specialized_attacks/gen25_linear_exact_attack/audit/AUDIT_GEN25_REPORT.md), [`research/04_specialized_attacks/gen26_saturation_and_branch3/audit/AUDIT_GEN26_REPORT.md`](../research/04_specialized_attacks/gen26_saturation_and_branch3/audit/AUDIT_GEN26_REPORT.md)).
- **Branch-3 Closure & Zero-FFT Poisson-Gradient Hierarchy:** Closed spectral expanders (`Thm W2-19`), reducible non-expanders via polynomial-time Edge-Span Factorization (`Thm G78(b)`), and connected-matroid `Thm W2-22` families via Disjoint Dual-Subcode Projection, coordinate-anisotropic duals, and a 3-tier `d_dual = 6` hierarchy ([`gen25`](../research/04_specialized_attacks/gen25_linear_exact_attack/audit/AUDIT_GEN25_REPORT.md), [`gen26`](../research/04_specialized_attacks/gen26_saturation_and_branch3/audit/AUDIT_GEN26_REPORT.md)).
- **Genus-2 MacWilliams Block-Kronecker No-Go & Matroid Indecomposability:** Scaled exact $\mathrm{GL}_2(\mathbb{F}_7) \times B_d$ Genus-2 MacWilliams LPs to $d = 7$ (`G2_unc(7) = 3,291.72`, `G2_cpl(7) = 2,842.65`, zero solver failures) and proved an unconditional Block-Kronecker No-Go theorem showing why single-term Kronecker duals cannot beat $\vartheta(C_7)$ ([`research/04_specialized_attacks/linear_code_gateway_v2/audit/AUDIT_V2_REPORT.md`](../research/04_specialized_attacks/linear_code_gateway_v2/audit/AUDIT_V2_REPORT.md)); established that `70/70` cold-start `[10,6]_7`, `[12,7]_7`, `[15,9]_7` edge-free linear codes are genuinely matroid-indecomposable, while exhausting `912,029+` `[12,7]_7` codes toward `[13,8]_7` via 3-slab and arithmetic-diamond pruning.

---

## 5. Novel Engineering & Formal-Verification Instruments

1. **Pure-Kernel Lean 4 `TrieVerifier` & `Vec4` Monoid ([`TrieVerifier.lean`](../ShannonC7/TrieVerifier.lean), [`Wave26Lower.lean`](../ShannonC7/Wave26Lower.lean)):** Certifies 340-dimensional strong-product independent sets directly inside Lean 4's C++ kernel in milliseconds with zero `native_decide` and zero trusted external code.
2. **Bit-Sliced Balanced-Ternary `XOR + POPCOUNT` Engine (`stage5`, `c7_new_math/cycle16`):** Encodes ternary/mod-7 conflict checks into bit-sliced `(pos_bits, neg_bits)` operations (`__popcll` / `avx512_vpopcntdq` / `uint8` mod $\mathbb{Z}/256\mathbb{Z}$), reaching `14.15 TOPS` on GPU and zero-float exact screening on CPU.
3. **32-Thread OpenMP Factorized Superfluid Tabu ([`factor_wmis.cpp`](../research/03_charter_probes/charter_p3/factor_wmis.cpp)) & 16-Thread AVX-512 SWAR Linear Forge ([`linear_code_gateway_v2/`](../research/04_specialized_attacks/linear_code_gateway_v2/)):** High-throughput CPU-only discrete search engines handling `390,625`-vertex strong products and `2.39M`-vector projective ternary checks.
4. **Lossless `Stab_{B_d}(\pm k)` Midpoint-Fourier `Las_2` Reduction (`stage23/cycle2`):** Exploits signed-permutation stabilizers and midpoint symmetry for a `16.2×`–`29.6×` lossless block-diagonalization of 4-point Lasserre SDPs.
5. **Zero-Shared-Code Independent Verification & 12-Graph `W32.3` Gate:** Every major research campaign includes an independent audit script with zero shared code from the exploratory scripts, testing all upper-bound candidates against `C_5`, `C_7`, `C_7^c`, and `C_7 ⊠ C_7^c` before accepting any claim.

---

## 6. Socratic Step 19 Discoveries (2026-12-15): Why C₇ Cannot Close Like C₅

The full proofs are in [`research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md) (§0–18, with an end-to-end review in §11). There is a plain-language summary in [`r7_SUMMARY.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_SUMMARY.md); round-6 seat reports are under [`blackboard/r6_*.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/).

**Tag used in this section:** `[Proved — lead-reviewed]` means the proof was written and re-derived line by line by the lead, with seconds-scale numerical checks under `research/06_socratic_steps/socratic_step19_blackboard/verify/`. It has not yet had an independent zero-shared-code audit. The corridor is unchanged: 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇).

### 6.1 The Galois obstruction to finite certificates `[Proved — lead-reviewed; R7, R8, R8′ independently audited by round-7 Seat Ω]`
- **Not new as a phenomenon (corrected 2026-12-16).** The positive conjugate 1.2741 had been used locally at least seven times before Step 19:
  - `ShannonC7/NonPerronBarrier.lean` (Lean-certified): no finite nonnegative integer transfer matrix attains ϑ.
  - Stage 17 (three Galois channels, cyclotomic R3.2).
  - Stage 20 Lemma A1.
  - Stage 26 cycles 1, 8–16, 17 and 20 (Galois non-flatness; D20-2: breaks only at r ≥ n/2).
  - Stage 36 T1.4.

  See `research/06_socratic_steps/socratic_step19_blackboard/review/REVIEW_MASTER.md` §2. R7–R8′ restate that phenomenon as a theorem about *finite certificate formats*.
- **Theorem R7.** Every ϑ-tight true relation A⊠L ≤ A⊠R, with L, R disjoint unions of strong powers of C₇ and A vertex-transitive, is trivial. So no finite relation in ℕ[C₇] certifies Θ(C₇) = ϑ(C₇).
  - Mechanism: ϑ(C₇)'s minimal polynomial y³ + 7y² − 49y + 49 has a second positive root, 1.2741. Combined with the χ̄_f budget λ = 3.5/ϑ per dimension, this gives a Farkas contradiction.
  - Checks: 50-digit margins plus an independent LP. The C₅ calibration is feasible, as it must be (K̄₅ ≤ C₅²).
- **Theorem R8 (Galois curve).** For any finite family of vertex-transitive graphs with a positive real embedding σ sending ϑ(C₇) ↦ 1.2741, every ϑ-tight relation is ≥ 0 along the curve G ↦ ϑ(G)e^{−τd_G}. No finite set of such relations certifies Θ(C₇) = ϑ(C₇).
  - Covers C̄₇, C₅, G₂₇, Kneser, Paley and perfect graphs.
  - **Scope repaired by Seat Ω:** the field condition is *joint* linear disjointness of the compositum. Non-vertex-transitive perfect graphs are covered by G0, not by R8.
- **Theorem R8′ and the odd-cycle classification.** A finite vertex-transitive certificate of Θ(G) = ϑ(G) is impossible whenever ϑ(G) has a real conjugate in (0, ϑ(G)).
  - **Among odd cycles, only C₃, C₅ and C₉ are "Galois-silent"** (verified for n ≤ 45, proved for all n). C₇, C₁₁, C₁₃, … are obstructed.
  - Every Shannon capacity known exactly today is Galois-silent.

### 6.2 Gadgets, catalysts and the Galois affinity `[Proved — lead-reviewed]`
- **G0–G4.**
  - The 42-, 44- and 45-vertex ϑ-cores of C₇⊠C₇ are not preorder-equivalent to C₇⊠C₇: their χ̄_f is 12, against 12.25.
  - They cannot be filled tightly from powers of C₇.
  - Gadgets used linearly and on one side of each relation are eliminable.
- **R9 (Galois entropy).** J(G) = inf D(x‖z) over optimal ϑ-weightings x and nonnegative Galois-conjugate z. It is a monotone ϑ-derivation for one-gadget-per-component relations with admissible gadgets.
- **R10 (Galois affinity).** Φ_s(G) = sup Σ x^{1−s}z^s gives an exact curve, closing second-order cuts. *Repaired by Seat Ω:* it needs R9's support condition, not the weakened admissibility first stated (`round7_c9audit.md` §2).
- **R11.** The row-sum lemma holds for every graph, because (1/ϑ(H))·1 ∈ TH(H̄). So Φ_s is multiplicative whenever one factor is Galois-proportional. All vertex-transitive graphs are Galois-proportional.
- **R12.** Conditional multiplicativity, via a minimax dual. The remaining finite door is products of two non-proportional gadgets (theta-body curvature, correlated conjugate couplings).

### 6.3 Bridges between the two branches `[Proved — lead-reviewed]`
- **Theorem BD.** Θ(C₇) < ϑ(C₇) implies a monotone ϑ-derivation with D(C₇) < 0 on all graphs: the derivative of a Vrana path.
  - Hence a *first-order* finite certificate made only of ϑ-tight relations would prove Θ(C₇) = ϑ(C₇).
  - R7–R12 show none exists in their classes.
- **The boundary case of Fritz's theory.** The monotone ϑ-derivation extension problem is the boundary case of Fritz's Vergleichsstellensätze (arXiv:2112.05949, 2003.13835): equality at a non-degenerate point. It appears open.
- **Branch-B candidate: Galois-twisted Lovász F_c = ϑ^{1−c}(σϑ)^c.**
  - σ permutes C₇'s three distance classes, and σϑ(C₇) is the Hoffman ratio at the second eigenvalue.
  - Consistent with every recorded relation for c ≤ 0.018694 (the C23 code is binding).
  - Spectral for some c > 0 iff α(C₇^{⊠k}) ≤ ϑᵏ(1.2741/ϑ)^{ck}. *(Corrected 2026-12-16: this equivalence holds only for F_c's value on C₇, not for F_c as a function on all graphs. Review digest 16.)*
  - It has no shortcut via PSD certificates, Galois transfer, or known capacities.

### 6.4 Round-6 structural results (lead-checked) `[Audited Analytic/Computational]`
- **B1 — what makes Haemers win on G₂₇.** One eigenspace serves as both S₂₇'s ϑ-certificate and G₂₇'s rank-7 Picard form, −(A−I)/6.
- **B1′ — why C₇ resists that.** C₇ has two non-adjacency classes, so its minimum circulant fitting rank is 5.
- **B2.5.** Every signature-plus-handle functional is ≥ ϑ on C₇.
- **A2.1 (ghost theorem).** ϑ-statistics cannot separate C₇ from G₂₇.
- **S6-3 and S6-8.**
  - Finite product-type relation sets are blind at the apex.
  - M₁(n, C₅) = 7·3^{n−1}.
  - The Stage-34 squeeze relations are false.

### 6.5 C₉ versus C₇ `[Audited Analytic/Computational]`
- **C₉ escapes both obstructions that kill C₇.** C₉'s minimal polynomial is y³ + 27y² − 81y − 243, and its tight-fill LP is feasible even with the χ̄_f budget.
- **But C₉ needs two-dimensional compressions.** A one-sided, C₅-style certificate is provably impossible.
- ~~Smallest integral certificate skeleton … 27-vertex piece of C₉^{⊠4}~~ **REFUTED by round-7 Seat Ω.** The 27-vertex piece is impossible, and the minimum compression size is restored to j ≥ 3 (`round7_c9audit.md`). The r7 §18 text is wrong and still unmarked in that read-only file.
- **Speculative dichotomy (conjecture, not a claim):** Θ(C_n) = ϑ(C_n) iff n ∈ {3, 5, 9}.


---

## 7. Socratic Step 19, rounds 8 onward and r8–r14 (2026-12-15/16): what was found, and what was closed

Sources: `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r8_coupling.md`, `r9_galois_height.md`, `r10_integral_lasserre.md`, `r11_first_principles.md`, `r12_gluing_loss.md`, `r13_face_rotation.md`, `r14_parity_route.md`; round-8 seat reports `round8_*.md`; `review/REVIEW_MASTER.md` (partial-coverage review of the whole programme). Tags are as in §6. `[Numerical]` = exact or two-solver computation on small n, not a theorem. The corridor is unchanged.

### 7.1 Structural facts (checked against git history, PR #1–#3, and the lead's full read of `upper_attack_v6`, `c7_frontier_v2`, Stages 28–30, the external sprints and the chronicle on 2026-12-16; table in `review/LEAD_READ_NOTES.md`)

**Read this first.** Most items below restate earlier work. Only these appear new: (a) C₃/C₉ added to the Galois-silent list; (b) Lemma P and the AR reduction; (c) a negative answer, for product and joint kernels, to Stage 26 anomaly §4.2 (routing energy); (d) two null results (r13 rational directions; r14 §7 creation rates); (e) Lemma C1's numbers. None of them moves Θ(C₇).
- **Lemma C1** `[Proved]`. The largest rational subspace of the optimal-face directions of ϑ(C₇ⁿ) is spanned by frequencies with a coordinate in each distance class. Dimensions 0, 0, 48, 768 for n = 1–4. Depends on Stage 26's face theorem. *Known object:* the symmetrised face dimension d(d−1)(d+4)/6 is frontier_v2 MS-W5-2; only these numbers are new.
- **Las₂ is Galois-blind** `[Proved, observation — NOT NEW: Stage 14 Thm 3.1, all O(d)-moment Galois identities embed in Las_m]`, and **Las₂(C₇) = 3** `[Numerical, two solvers; trivial]`. The n = 2 Las₂ optimum equals the mixture of the 980 maximum 10-codes to within its 0.17% surplus `[Numerical]`.
- **Clique sandwich γ-6** `[Proved; lead re-derived]`: Las_k(G)Las_k(H) ≤ Las_k(G⊠H) ≤ χ̄_f(H)Las_k(G). It explains why ℓ_n/ϑⁿ cannot rise on G₂₇.
- **Places of ϑ** (round 8 α-2, ω-1) `[Proved; ω-1's lemma cited from memory]`: the linear-code bound equals the geometric mean of ϑ's conjugates. At the prime above 7 the conjugates are indistinguishable. *NOT NEW:* `upper_attack_v6` Gen 4–5 G13/G15/G18 (Lean `LinearPrimeCayley.lean`) and c7_frontier_v2 Seminar 2 UB-2 (7 totally ramified, 2 inert).
- **Unit-flatness** `[Numerical, exact integer norms]`: in every maximum code of C₇², P_x(t₁)−1 is a unit of ℤ[t₁] at 38–39 of 39 off-code points (211–256 of 310 for C₇³). *Inside a sealed family:* Gen 13 S42 (A₂ unit lattice) proves no bound from integrality, Galois norms and Parseval beats ϑ.
- **Box-gluing loss = α-ratio** `[Proved — NOT NEW]`: D_n = 7A_n − 2A_{n+1}. This is the m = 1 form of the identity already in Stage 26 `dual/cycle3_box_gluing/README.md` (PR #1, 10 Dec; m = 2: D_n = 49 − 4A_{n+2}/A_n). The odd-cycle loss certificates are in the same PR (`SLACK_HOLONOMY.md`). **Exchange rigidity** (slices rotate C₀→C₂→…→C₅→C₀) `[Proved]` restates the README's zero-loss closed-walk test.
- **Γ* = D/a** `[Numerical, 63 atlases, toy-validated LP; new computation on the routing energy defined in Stage 26 `cycle3_gluing_census/ROUTING_ENERGY.md`]`: the best single-copy routing certificate captures the entire loss of optimal C₇³ codes. The best tensor-stable version found is 0.3574, against the 0.3647 needed (local optimisation). *Context:* this routing energy and its "53/16 crossing on synchronized products" were already listed as sidelined open clue §4.2 in Stage 26 `CORE_THEORY_MAP.md`; r12 gives a negative answer for product and joint kernels only.
- **Lemma P** `[Proved, elementary; no earlier statement found]`: α(C₅^{2m})/α(C₅^{2m−1}) > √5 for every m. Per-step loss bounds are false on C₅ infinitely often.
- **One-±3 convergence** `[Numerical]`: Stage 40 Law M3-D1, the r8 §7.7 Las₂-versus-codes measurement and Stage 38 D1-1 all single out frequencies with exactly one ±3 coordinate. A family of linear identities explains it, so it is Delsarte-level. *NOT NEW:* Gen 12 W20.2 (Bragg extinction, exhaustive over 242,972 sets), Gen 13 W21.1′ (thin-Bragg localization), Stage 13 n₃ ≤ 1 waves.
- **Orientation law** `[Proved, mod-7 arithmetic; related prior work: Stage 26 `dual/cycle3_deformation` (10 Dec) proved a *rooted orientation* invariant separating the two continuous components of the 980 optimal C₇² packings, and studied continuous motion of packings along geodesics, i.e. the owner's "tangent movement" picture; Stage 41 chirality counts]`: inside idempotence, ±3 components are created only by co-oriented class pairs (1,2), (1,3), (2,2), and two ±3 components always leave the ±3 class. *NOT NEW in substance:* {±3} sum-free mod 7 is Gen 11 W19.3 and Stage 16's sum-free cubic-skewness law; orientation and chirality were Stage 28's multi-orientation observers and Stage 26's "33 → 32 opposite-handedness loss"; parity balance on the ±3 slabs is Stage 29 R29-1.
- **Permutohedron** (owner's picture): the cube seen down its diagonal is the permutohedron (the Kelvin cell at n = 4). Stage 40 Move 3 did the n = 3 case (A₂ sheets); Stage 26 `dual/cycle3_twistor` and Stage 21 `routing_twistor` did twistor geometry. No file uses the all-n permutohedral version.

### 7.2 Routes closed, with the exact reason
- **Fixed-field arithmetic** (averaged Galois height, norms, valuations at the prime above 7): only e^{−O(n)} deficits. This is the "fixed-field Liouville barrier", already Stage 36 T1.4, and before that Gen 13 S42 and frontier_v2 O3 (N(1+2α₇) = −7 absorption).
- **Orbit-separable arithmetic** (group-ring norm): covered by round-7 K-Γ2 / Γ-4.
- **Fourier-shell inequalities and face-annihilating forms** (including Z_Bridge2): Delsarte-level after translation averaging; dilution.
- **Three-channel idempotence** (Stage 17): 3 Galois equations against n distance classes; determined only for n ≤ 2. Precedents: `boolean_3wave_attack` (S² = B∗σ² admits signed solutions), Seminar 1 flat-Toeplitz rigidity, Stage 3 Walls 6–7.
- **Label transport, odd-run parity, label process** (r11 H1–H3): H1 fails per step (10/3 > ϑ, exact); H2 was already in Stage 26 `SLACK_HOLONOMY.md`; H3 reduces to Stage 17 automata plus the Lean non-Perron barrier.
- **Box-gluing / routing via Hypothesis AR:** every form is false (small n; Lemma P for C₅), harder than Θ < ϑ, or equal to it.
- **Lift and blow-up ghosts for Las₂:** the blow-up gives exactly the product; lifting reaches 9.02 against the 9.953 needed. **Conjecture M** has no support outside C₇.
- **Parity amount and parity creation:** neither separates codes from the Γ-2 ghost or from random sets at n = 2, 3. This was predictable: Stage 29 Ceiling-1/2 (random-set and decision-tree ghosts reproduce single-neighbourhood statistics), Stage 30 2-point blindness, Gen 13 W21.3 and Gen 20 W28.5 (no 2-point statistic beats ϑ).
- **Gmix as a door gadget** (round 7 Δ): solver artefact, withdrawn.
- **The owner's physics and geometry proposals this session** (E₈/octonions, Hopf S³ → S², spin/magnetic/gyroscopic flow, chirality, phase e^{iπ}, golden ratio, sliding motion, twistors, hyperbolic geometry) had all been tested before: `sprint2_uor_spiralcore` (Hopf chiral cone ≡ ϑ′), c7_new_math cycle 37 (T⁴ ↪ S⁷ Hopf collapse to the S³ equator), Seminar 1 candidate 2 and Socratic Step 7 (gyroscopic, spin-b Hopf/Dirac), Stage 19 Wall 32 (phase no-go), Stage 30 R30-1 (jump at (√5−1)/2), MS-W4-5 (7/8 jamming), Stage 21/26/41 twistor work, `sprint2_noneuclidean`. Sources in `review/LEAD_READ_NOTES.md`.
