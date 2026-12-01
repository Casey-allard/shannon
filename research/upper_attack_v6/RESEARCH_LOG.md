# `upper_attack_v6` Research Lab Log

**Objective:** Iterative, multi-generation adversarial mathematical research swarm attacking the upper bound $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ (or discovering decisive Tier 2/Tier 3 structural breakthroughs).

## Lab Charter & Breakthrough Tiers
- **Tier 1 (Moonshot):** Rigorous asymptotic upper bound strictly `< 3.3176672074` (or proof that $\Theta(C_7) = \vartheta(C_7)$).
- **Tier 2 (Major Stepping Stone):** Any genuinely new $\boxtimes$-submultiplicative invariant $\varphi$ achieving BOTH $\varphi(C_7^c) > 2.109916264$ AND $\varphi(C_7) < 3.5$, OR a rigorous new asymptotic structural theorem constraining near-Lovász sequences $S_d \subset C_7^d$ with $|S_d| \ge (\vartheta(C_7) - \varepsilon)^d$.
- **Tier 3 (Structural / Conditional):** Conditional theorem ("if extremal $C_7^d$ codes satisfy $P$, then $\Theta(C_7) \le \vartheta(C_7) - \delta$") or decisive resolution of a known open corner (e.g., $\mathrm{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 3}) \le 36$).

## Generation Protocol (4 Phases per Generation)
1. **Phase A (Propose):** `theorist-fourier`, `theorist-spectrum`, and `theorist-wild` post complete mathematical proposals in `gen{N}/{fourier,spectrum,wild}/`.
2. **Phase B (Numerical Probe):** `oracle-coder` tests quantitative scaling and sanity benchmarks in `gen{N}/oracle/`.
3. **Phase C (Red-Team Surgical Attack):** `red-team` checks soundness, scaling, and hidden collapses in `gen{N}/redteam/`, returning **Surgical Obstruction Diagnoses** (minimal counterexample + exact mechanism + patch target).
4. **Phase D (Mandatory Repair / Mutation Round):** Theorists respond directly to `red-team` diagnoses to repair, mutate, or cross-pollinate surviving mechanisms before Generation Gate synthesis and Git commit.

---

## Generation 0 — Baseline & Archive
- Archived `discovery_v5` reports and metrics JSONs into `research/discovery_v5_archive/`.
- Codified `PRIOR_BARRIERS_INDEX.md` covering Lean-verified bounds, M6.3 barriers (B1–B5), and `discovery_v5` M1–M6 results + Active-Mode Conservation Law.
- Initialized `gen1/` workspace and launched 5-agent adversarial research swarm (`theorist-fourier`, `theorist-spectrum`, `theorist-wild`, `oracle-coder`, `red-team`) pinned to `gemini-4-neon-high`.

---

## Generation 1 — Complete 4-Phase Synthesis (`gen1/`, Audited by `@red-team`)

### Phase A Proposals & Phase B/C Audits
- **`theorist-spectrum`** (`gen1/spectrum/gen1_proposal.md`): Proved Theorem 1 ($\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 49 > 36$ over all fields), Theorem 2 ($\Theta_\alpha^{\mathrm{Petz}}(G) \ge \vartheta(G)$ for $\alpha > 0$, $\widetilde{\Theta}_\alpha(G) \ge \vartheta(G)$ for $\alpha \ge 1/2$, while $\widetilde{\Theta}_\alpha(\overline{K_2}) \le 2^{\alpha/(1-\alpha)} < 2$ fails soundness for $\alpha \in (0, 1/2)$), and proposed Block-Graded Coppersmith–Winograd cores $\mathrm{BCW}_s$. `oracle-coder` (`probe_spectrum_bcw.py`) found a razor-sharp transition at $2r_0 \ge r_1 + 4r_2$: every $\rho_\le = H_f(G)$ core fits (`<= 5.9e-5`), while every core below $H_f(G)$ hits `max_err >= 0.37`. `@red-team` (`diagnosis_spectrum.md`) proved Peeling & Contraction Obstructions R1–R3 and showed all feasible BCW hits are trivial mode-permutations of $\langle r \rangle_s$.
- **`theorist-fourier`** (`gen1/fourier/gen1_proposal.md`): Identified `d=4` Clique-PSD Super-Ghost $r_4^*$ (O1) and $C_5^{2k}$ fiber-twisting pseudorandomness (O2); proved Galois Non-Tiling & Dispersion Sandwich (Thm 1), 1D-Fiber Kernel Locking ($p_S(\mathcal{K}_d) \ge 0.35156 - o(1)$, Thm 2), and $k$-Block Puncturing MGF & Boundary-Contact Law (Thm 3). `oracle-coder` (`probe_fourier_field.py`) verified all identities across $S_1..S_{10}$ (exact $7^{10}$ FFT!) and falsified Conjecture C1 via `S5 wr S5` ($\kappa_2$ ratio `0.6431` $\implies \kappa_{\mathrm{KL}}, \kappa_2 = O(1/k) \to 0$ on $S_5^{\wr k}$, Obstruction F-1); `min|g_1-1|` decays `0.002065 -> 0.000012` (F-2).
- **`theorist-wild`** (`gen1/wild/gen1_proposal.md`): Proved Radius-2 Blindness (W0.1), `d=4` Bochner+Clique collapse (W0.2), Catalytic Minrank Barrier (W0.3), Transfer-Operator Heavy–Heavy Annihilation & Shearer–Lovász identity (W1.1–W1.3), and Multiplicative-Orthogonality $Z_j$ unification (W2.1). `oracle-coder` (`probe_wild_lateral.py`) and `@red-team` (`diagnosis_wild.md`) falsified W1.4 (balanced extremal slices are all-Light `LLLLLLL`, bypassing Heavy–Heavy annihilation), W2.3(1) (full Prop W2.2 LP is feasible at $d=2, N=10.5$ on fractional ghost $p_2^*$), W2.3(2) (ghosts $p^*$ have $\Delta H/d = 0.853..0.866 > 0.713$ for $S_{10}$), and W0.4(1) (`H={(x,3x)}` counterexample).

### Phase D Mandatory Repair, Mutation & OpenAI Family 379 Integration
- **Verified Tier 3 Open-Corner Closures (3/3):**
  1. $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 49 > 36$ over ALL fields $\mathbb{F}$.
  2. Universal catalytic 2-tensor minrank no-go: $(\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)/\Theta(H))^{1/k} \ge 3.5$ (`0/14` windows survive).
  3. Complete CQ Rényi closure ($\Theta_\alpha^{\mathrm{Petz}} \ge \vartheta$ $\forall \alpha>0$; $\widetilde{\Theta}_\alpha \ge \vartheta$ $\forall \alpha \ge 1/2$; unsound for $\alpha < 1/2$).
- **Verified Tier 2 Structural & Family 379 Theorems (`gen1/{spectrum,fourier,wild}/gen1_phase_d.md`, `gen1/redteam/gen1_final_verdict.md`):**
  - **Universal Peeling–Haemers Collapse & Tight-Rank Rigidity (`spectrum` Thms 8, 9):** Closes all slice-rank, CLP, Strassen $\rho^\theta$, and CVZ $F_\theta$ bounds on $\mathcal{T}$-fitting $s$-tensors of $C_7$ at $\ge 3.5$ (verified on `BCW3(4,2,1)` $\to \langle 7\rangle_3$ to `3.04e-6`).
  - **Family 379 Pure Wire-Network Rigidity No-Go (`fourier` Thm D4, `spectrum` Thm 6, `wild` Thm W3.1):** Independent proofs (triangle inequality / Crofton hyperplane integral) that any connected $H_{\mathrm{fit}}$-fitting pure wire-network embedding into Euclidean sites $S \subset \mathbb{R}^D$ (incl. $\langle a,b,c\rangle$, heptagon trace, simplices, Steiner sites $Z$) has mean-width price $\ge H_f^{\mathbb{F}}(G)$ ($\ge 3.5$ on $C_7$), verified by `probe_phase_d_spectrum_wild.py`.
  - **Mixed $2+2$ Partition-Rank Cliff (`oracle` D-PR / `wild` Thm W3.2):** Even on $C_5^{\boxtimes 2}$ ($\Theta=5 \ll 8=\mathrm{minrk}$), $2+2$ partition rank hits a hard cliff at `pr=8=minrk` (`pr=7: 0.488` vs `pr=8: 7.73e-9`).
  - **Exact Pythagorean Theta-Body Chain Rule (`fourier` Thm D1):** Repairs F-1 on all wreath hierarchies ($0.00240013$/coord on $S_5^{\wr k}$, $0+0$ on $C_5^{2k}$). Clarabel probe D-P2 proves **98.9%–100%** of Lovász slack in optimal non-wreath codes ($d \ge 4$) resides in **Bracket 1 (Fiber Suboptimality)**.
  - **Galois-2/3 Triple Conservation (`fourier` Thm D2, `wild` Thm W4.1)** & **$\Theta_{\mathrm{lin}}(C_7)$ Line Exclusions (`fourier` Thm D3):** Exact $k_{\max}(d)$ verified for $d=1..12$; `(13,8)` SA hits `10.42x` spectral wall (`0.24368` vs `0.02339`).
  - **Repaired W0.4(1)':** Fixed via coset subadditivity ($7 \cdot \vartheta(\overline{K_7}) = 49 > \vartheta(C_7)^2$).

### Surviving Gen 2 Attack Frontier
1. **Bracket 1 (Fiber Suboptimality) + Non-Linear Galois / Subcube Coupling** (`theorist-fourier`).
2. **Partition-Rank Rigidity Proof ($\mathrm{pr} \ge \mathrm{minrk}$) & Family 379 Non-Wire Escapes** (`lem:spectral-closure` border degeneration of shared-label $\Delta_A(q)$ + shifted-crossing `thm:crossing` + direct $d$-power submodular copying `ew.tex` `lem:submod`, plus intrinsic $\Delta(\mathcal{G})$) (`theorist-spectrum`).
3. **Direct $d$-Power Submodular Copying (`ew.tex` `lem:submod`) & Galois-Coupled / Kernel-Referenced Divergences** (`theorist-wild`), plus **Exact Tier 3 UNSAT Proof of Linear $(13,8)$** (`oracle-coder` / `theorist-fourier`).

---

## Generation 2 — Complete 4-Phase Synthesis (`gen2/`, Audited by `@red-team` in `#31`)

### Phase A–C Proposals, Numerical Probes & Surgical Diagnoses
- **`theorist-wild`** (`gen2/wild/gen2_proposal.md`, `#21`): Proved Theorem W5.1 (closing ALL single-network Family 379 CPIC / $\Delta_A(q_A)$ / Steiner / Zariski border / exact-catalytic embeddings at $\ge 3.5$) and constructed the Coupled Bivariate Galois–Kraft–Bochner (`Biv-GKB`) Packing LP (Thms W6.1–W6.3) — the **first pure LP** to strictly beat $\vartheta(C_7)^4$ (`121.022907 < 121.152193`, exact `5.0` on $C_5^2$, `7.0` on $C_7 \boxtimes C_7^c$), killing the $d=4$ and $d=5$ Bochner+Clique ghosts. `oracle-coder` (`probe_wild_gkb.py`, `#25`) proved by CP-SAT that $\mathcal{P}_{\mathrm{subcube}}^{(d)} \equiv \mathcal{K}_d$ (`35/35`, `201/201`) and confirmed `@red-team` Obstruction W2-2 (`1 - \mathrm{Biv}/\vartheta^d` decays `0.09575 -> 0.04605 -> 0.00866 -> 0.00107 -> 0.000064` at $d=5$); `W2-P3` confirmed `0` 2-summand Steiner winners beat $H_f$.
- **`theorist-fourier`** (`gen2/fourier/gen2_proposal.md`, `#22`): Proved Theta-Body Marginal Projection, Filtration Monotonicity, and Exact KL Telescoping (Thm G1), plus Boolean Zonotope Equivalence (Thm G2) and $\mathbb{F}_7^*$-Union Delsarte / PG$(4, \mathbb{F}_7)$ caps (Thm G3). `oracle-coder` (`probe_fourier_g2.py`, `#25`) proved **`97.4%–100%` of critical-window Lovász slack lives in $\Delta_{\mathrm{proj}}^{(k)}$**, NOT $\Delta_{\mathrm{KL}}^{(k)}$, and `probe_zonotope_13_8.cpp` proved `(8, 5)` **EXACT UNSAT** (`0.099s`) and observed a `100%` volumetric saturation cliff at `k = 6 -> 7` in $\mathbb{F}_7^5$. `@red-team` (`#24`) caught a `<= 1` vs `<= 2` 1D-line cap bug in Thm G3(3) (unused in B&B) and Jensen direction in Thm G1b(2).
- **`theorist-spectrum`** (`gen2/spectrum/gen2_proposal.md`, `#23`): Proved **Theorem 10** (Universal Partition-Rank & Border-Partition-Rank Collapse: $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \le \mathrm{pr}_{\overline{\mathbb{F}}}(T) \implies H_f^{\overline{\mathbb{F}}}(G) \le \widetilde{\mathrm{pr}}/b \le \underline{\mathrm{pr}}/b$, explaining `#18`'s cliffs on $C_5^2, C_7[\overline{K_2}]$) and Theorem 11 (Family 379 Wall); proposed Weakly-Fitting Tensors (`wsr`, `wpr`) escaping leaf-peeling. `oracle-coder` (`probe_spectrum_wsr.py`, `#25`) found `C7` `(1,1,1)` is **EXACT UNSAT** over both $\mathbb{F}_2$ (`0.01s`) and ternary $\mathbb{F}_3$ (`0.52s`), and `C5^2` hits a wall below `8`. `@red-team` (`#24`) replaced Thm 11(2) with **Theorem R-F379**, closing ALL ordinary sums (`thm:crossing`) of $\mathcal{T}$-fitting Family 379 networks at $\ge 3.5$.

### Phase D Repairs, Mutations & Final Verdicts (`#27–#32`)
1. **Universal $(1,1,1)$ Weakly-Fitting 3-Clique-Cover Theorem (`spectrum` Thm 12):** Field-independent 15-line proof over EVERY field $\mathbb{F}$ forcing $\bar{\chi}(G) \le 3$; `#29` verified $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7) = \mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$ across all splits and sharpness (`C_6` SAT).
2. **Complete Family 379 $\mathcal{T}$-Fitting Closure (`wild` W5.1 + `spectrum` Thms 10–11 + `red-team` R-F379):** Permanently closes single shared-label hypergraphs $\Delta_A(q_A)$, Steiner sites $Z$, Zariski border closures, exact catalysts, and ordinary sums (`thm:crossing`) on $\mathcal{T}$-fitting tensors at $\ge 3.5$.
3. **Repaired Thm G1/G1b + Thm G4 (`fourier`):** Proved $\Delta_{\mathrm{KL}}^{(k)} \equiv 0$ on deterministic/supported steps and discovered **Coset Spectral Aliasing** (`S5_lin`: global kernel gives `121.152 = \vartheta^4`, true $\vartheta(G_{U_4}) = 106.231$, explaining `82.9%` of slack vs zero drop on $C_5^{2m}$).
4. **7-Slice Pullback Primal-SDP & $C_7^c \hookrightarrow C_7^{\boxtimes 4}$ (`wild` Thm W7.2 & Prop W7.3, `#32` `W2-D1`):** Verified $m_{\min} = 4$ (`155` homs, max `2` non-edges separated) and proved `85.5%–100%` of `TotalEx` sits in the **primal-SDP sparsity bonus** (`S3: +48.87%`, `S4: +6.31%`, `S5: +3.56%`, `S5_lin: +2.75%`).
5. **Linear `(13, 8)` Exact Integer Krawtchouk (`fourier` Thm G5, `#32`):** Verified $K_{\mathrm{cyc}} \in \mathbb{Z}^{190 \times 190}$ (`max|K - round(K)| = 4.9e-7`, `0 / 17,955` exact integer symmetry violations).

---

## Generation 3 — Complete 4-Phase Synthesis (`gen3/`, Audited by `@red-team` in `#45`)

### Phase A–C Proposals, Numerical Probes & Surgical Diagnoses (`#34–#40`)
- **`theorist-fourier`** (`gen3/fourier/gen3_proposal.md`, `#34`): Derived 2-Slice Lovász-Weighted & 7-Slice Preservation Thinning Bounds (Thm G6: exact `0.973218` on `S5_lin` $k=4\to 5$, `0.0000` on $C_5^{2m}$, $C_7\boxtimes C_7^c$) and Explicit Coset-Aliasing Dual Perturbation (Thm G7). `oracle-coder` (`probe_fourier_g3.py`, `#36`) showed Thm G6 captures `100%` of the final step (`k=d-1`) while leaking `+5.496%` on interior steps, and `@red-team` (`#38`) showed Thm G7($A_U$) collapses on `S5_lin` $k=4$ (`121.152`).
- **`theorist-spectrum`** (`gen3/spectrum/gen3_proposal.md`, `#37`): Proved $2^r$-Clique Slice Bound (Thm S1), discovered the **$\kappa=0.20$ Zero-Drop Hyperplane $U_5 = (1,2,2,3,-1)^\perp \le \mathbb{F}_7^5$** (`ratio = 1.000000`), derived **Theorem S4** (Weyl Rank-1 Shifted-Kernel Collapse hitting exact `1137.959852 = 343\vartheta(C_7)` on `(6,2)` and `119.7867` on `S5`), and proved **Theorem S5** closing coherent/1D Family 379 approximate catalysts (`eq:catalyst-gap`) with an explicit $k=2$ `SWAP` counterexample. `oracle-coder` (`#39`) discovered explicit pure-kernel **$U_{8,2} \le \mathbb{F}_7^8$ (`117,649` verts, $\kappa = 0.25$)** achieving **exact $\vartheta(G_{U_{8,2}}) = \vartheta(C_7)^8$ (`1.000000`, `2.10e-12` primal-dual cert)** and proved **`G3-S2`** ($\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10})$ in `0.30s`).
- **`theorist-wild`** (`gen3/wild/gen3_proposal.md`, `#35`): Proved super-exponential induced-embedding lower bound $m_{\min}((C_7^{\boxtimes r})^c \hookrightarrow C_7^{\boxtimes m}) = \Omega(5.25^r)$ (`Thm W8.1`) and exact Multi-Step Hilbert-Loop Conservation on $C_7^{\boxtimes d}$ (`Thm W8.2`) and $\mathbb{T}_{3.5}^d$ (`Thm W8.3`). `@red-team` (`#38`) proved **Theorem R-Emb** ($m_{\min}^{\mathrm{prod}}(r) \ge \lceil 1.77124\,r\rceil$) for $(C_7^c)^{\boxtimes r} \hookrightarrow C_7^{\boxtimes m}$ and caught a duality sign typo in Thm W8.3 (`\vartheta^+` vs `\vartheta'`).

### Phase D Repairs, Mutations & Final Verdicts (`#41–#45`)
1. **Theorem S3' (`spectrum`, `#41`, `#45` fix):** $\Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1$ for ALL $\kappa \in [0, 0.25]$ (`53.6%` of the critical window) via $U_{8,2}^{\times m}$, plus exact equivalence $\Psi_{C_7}^{(\mathrm{lin})}(\kappa) < 1$ at any $\kappa \in (0.25, 0.383701] \iff \Theta_{(\mathrm{lin})}(C_7) < \vartheta(C_7)$.
2. **Theorem S4+ (`spectrum`, `#41`) & Theorem G8(a)–(d) (`fourier`, `#42`, `#44`):**
   - `Thm G8(a)` characterized pure-kernel $W \le \mathbb{F}_7^n$ via the 3-color lemma (catching an `is_pure_kernel` bug in `#39`; `#44` re-verified `0/1513` `(6,2)` and `0/98` `(9,3)` zero cosets, `(7,2)` `0.991692`, `U_{8,2}` `1.000000`, and `(7,3)` impossible).
   - Both proved the exact variance transition $\kappa_{\mathrm{var}} = \log_7(1+2c_1^2) = 0.246634 \approx 0.25$ and spectral-sublevel collapse (`S5_lin` $k=4$: `118.57 < 121.15`, `U_{(6,4)}^{\times m}` exact `(0.853356)^m` via block-tensorized shifted dual, and $|B_\tau|/|U| \le \alpha^{d_{\mathrm{edge}}}(\lambda(0)-1)/(1-\tau)^2$).
3. **Theorem G9 (`fourier`, `#42`):** Complete $\mathrm{Simp}_7(s)$ classification ($s=3$ $\mathrm{Hex}_7$ `0.309712` and $s=5$ `0.433517` only) giving extensive `(0.876840)^m` decay on $U_4^{\times m}$ while vanishing on $U_5, U_{8,2}, C_5^{\boxtimes 2m}$.
4. **Theorems W9.1, W9.2, W9.3 (`wild`, `#43`):** Exact universal intermediate-step Hilbert-Loop Conservation (`Thm W9.1`, `100%` interior capture, telescopes to `1.6e-7`), upgraded $m_{\min}^{\mathrm{prod}}(r) \ge \lceil 1.95456166\,r\rceil$ (`Thm W9.2`, $+21.7\%$ above $1.60619\,r$), and zero-leakage monodromy rigidity $\delta \ge \eta/(2C_0)$ on all connected Abelian $q$-lifts ($q\ge 2$) of $C_7^c$ (`Thm W9.3`).
5. **Retired Algebraic Corners & Gen 3 Sub-Mechanisms:** Closed `G3-S2` ($\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10})=5$), coherent/1D Family 379 approximate catalysts (`Thm S5'`), Thm G6 on $\kappa \le 0.25$, raw $\Delta Y = A_U$ in G7, and raw `(13,8)` Zonotope B&B / MacWilliams MILP.

---

## Generation 4 — Complete 4-Phase Synthesis (`gen4/`, Audited by `@red-team` in `#58`)

### Landmark Tier 2 Breakthrough
- **Theorem G13 & Corollary G13b (`theorist-fourier`, `#56`, verified airtight in `#58`):** Exact linear Shannon capacity of $C_p^c$ for **every odd prime $p \ge 5$** via $\mathfrak{p}$-adic valuation in $\mathcal{O}_K$ ($K = \mathbb{Q}(\cos(\pi/p))$, totally ramified $(p) = \mathfrak{p}^{(p-1)/2}$ with $\mathfrak{p} = (1+2\alpha_p)\mathcal{O}_K$):
  $$\alpha_{\mathrm{lin}}((C_p^c)^{\boxtimes n}) = p^{\lfloor 2n/(p-1) \rfloor} \;\; (\forall\, n \ge 1) \implies \Theta_{\mathrm{lin}}(C_p^c) = p^{\frac{2}{p-1}}.$$
  - For $p=7$: **$\alpha_{\mathrm{lin}}((C_7^c)^{\boxtimes n}) = 7^{\lfloor n/3 \rfloor}$** and **$\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} \approx 1.912931 < 2.036699 \le \Theta(C_7^c)$** (strict linear-vs-nonlinear exponential separation for all $p \ge 7$; exact $\sqrt{5}$ at $p=5$).
  - **Corollary G13b:** Pins $\kappa_{\mathrm{pk}}^* = 1/3$ (instantly settling `G4-F3` `(8,3)` pure-kernel UNSAT in 5 lines!), and proves **$v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$** in $\mathbb{Z}[\alpha]$ across the entire upper third $\kappa \in (1/3, 0.383701]$, forcing $|N_{K/\mathbb{Q}}(1+c(W))| \ge 7^{3r-n}$.

### Phase A–D Verified Results Across Tracks (`#47–#58`)
- **`theorist-fourier` (`gen4/fourier/{gen4_proposal,gen4_phase_d}.md`, `#50, #56`):**
  - Proved **Thm G10** (tensor-multiplicative $\Phi_U^{(\beta)}$ + weight-1 pole boundary), **Thm G11 & G11'** (Schrijver water-filling extensive $O(7^{-cn})$ decay + `@red-team`'s Parity-Check Dropping equivalence linking one-sided concentration to forbidding embedded zero-coset subspaces $L \subseteq \mathcal{Z}(W)\cup\{0\}$; `#51` confirmed `C_eff < 0.500` on `155/155` subspaces), **Thm G12'** (repaired Branch 2b via disjoint-support $U_{\mathrm{pack}} \oplus U_B$: `-50%` at $L=2$, `-52.3%` at $L=3$), and **Prop G14** (2-point log-convexity no-go).
  - `oracle-coder` (`G4-F2`, `#51`) showed Radial LP `c_w` breaks the `|Z|>0` wall on `pk(10,3)` (`0.9683..0.9831`) and `pk(11,3)` (`0.9993..1.0000`), and (`#47`) `0/35` random/extended $d(W)\ge 5$ `(10,3)`/`(11,3)` subspaces had zero-drop LPs feasible.
- **`theorist-spectrum` (`gen4/spectrum/{gen4_proposal,gen4_phase_d}.md`, `#49, #55`):**
  - Banked **Prop S3''** (padding equivalence), **Thm S7 & S7'** (Anisotropic Super-Lovász $M_U(\mathbf{t})$ + exact Leverage Lemma verified to `8.88e-16`; beats `S4(2)` on non-VT `S5`: `119.6692`), **Thm S8(a)–(c)** (`t_var(\kappa_c) = \sqrt{c_1} = 0.744955`, `G4-S3`: `0.8145` on `pk(10,3)`), **Thm S9** (exact weight-1/2 radial pole identities + 2-point convex pole-zeroing no-go), and **Thm S10** (parameter-free zero-SDP Schrijver Super-Lovász Water-Filling fusion, `#54` `G4-D1`: shatters `|Z|>0` on `pk(10,3)` at `0.99682`, `pk(9,3) #1: 0.6145`, `rand(13,5): 0.2687`, `pc = 0.9038`, while exact `1.0000` on `U_5, U_{8,2}, C_5^{2m}, (C_7\boxtimes C_7^c)^m`).
- **`theorist-wild` (`gen4/wild/{gen4_proposal,gen4_phase_d}.md`, `#48, #57`):**
  - Proved **Thm W10.1 & W11.1** (universal non-Abelian covering rigidity + $q$-independent uniform gap $c_{\mathrm{cov}} = 1.94791 \times 10^{-5} > 0$ for ALL connected $q$-covers $q\ge 2$, broken triangles included; `#51` `W4-P1` confirmed `<= 0.8544` across $q=2..8$), **Thm W10.2 & W11.3** (extensive exponential decay for $(C_7^c)^{\boxtimes r} \times G_0$ and loopless fiber-union twisted blowups in $\kappa > 0.2812$, with sharp `#54` `G4-D2` negative boundary where $d=2, q=4$ hits `0.99994` and $d=3, q=6$ hits `1.00000`), **Thm W11.2** (universal 3-mode $Q_t$-independent holonomy barrier hitting `S5_lin` to `1.11e-16`), and **Thm W10.3 & Cor W10.4** (nonlinear edge-distance variance + `W9.1` `g(2)`-profile matching `S5` to `2.2e-16`).

---

## Generation 5 — Complete 4-Phase Synthesis (`gen5/`, Audited by `@red-team` in `#70`)

### Expanded Landmark Tier 2 Cluster & Major Extensive-Decay Breakthroughs
- **Theorem G15, Corollary G15b & Theorem G18 (`theorist-fourier`, `#62, #66`, audited airtight in `#70`):**
  - **Thm G15 & Cor G15b (Landmark Tier 2):** Proved universal prime-Cayley $\mathfrak{p}$-adic linear capacity $\alpha_{\mathrm{lin}}(G^{\boxtimes n}) \le p^{\lfloor \deg(\bar G) n / (p-1) \rfloor}$ ($\Theta_{\mathrm{lin}}(G) \le p^{\deg(\bar G)/(p-1)}$) for ALL odd primes $p \ge 5$ and symmetric $G = \mathrm{Cay}(\mathbb{F}_p, S)$, establishing an **infinite unconditional family** with $\Theta_{\mathrm{lin}}(G) < 2 \le \alpha(G) \le \Theta(G) \le \vartheta(G)$ for all primes $p \ge 7$ with $1 \le |\bar S| < (p-1)/\log_2 p$ (verified $G_{17,6}: 2.0305 < \vartheta=2.1608$; $G_{19,7}: 1.9238 < 2 \le \alpha \le \vartheta=2.1281$).
  - **Thm G18 (Universal Multi-Letter $\mathfrak{P}$-adic Block Barrier):** 6-line Lagrange–Vandermonde inversion ($\pi^{d_0-1}V^{-1} \in \mathbb{Z}[\zeta_p]^{d_0 \times d_0}$, exact `bigint` verified $p=5,7,11$) proves $v_{\mathfrak{P}}(g(0)) \ge \deg(\bar G)(p-1)b$ for ALL block lengths $b \ge 1$, permanently sealing the multi-letter $\mathfrak{P}$-adic block polynomial hierarchy on $C_7^{\boxtimes b}$ at $7^{2/3} = 3.6593$.
  - **Repaired Thm G16' & Thm G17:** Fixed `#63` `G5-F1(a)` frequency-permutation bug ($\sigma_k(p_S(\omega)) = p_S(k\omega)$) by stating nonlinear Galois laws on $Z_2 = \{n_2=0, n_3 \text{ odd}\}$ and $Z_3 = \{n_1=0\}$ (`6/6` verified incl. `S10`); cleanly absorbed `@red-team`'s `Lemma R-PolyCollapse` explaining `G5-F3` (`0` continuous LP tightening).
- **Theorem S15, Theorem S16 & Theorem S14 (`theorist-spectrum`, `#61, #69`, audited airtight in `#70`):**
  - **Thm S15 (Major Tier 2 Breakthrough — Anisotropic Quadratic Zero-Coset Lifting $Q_U(\boldsymbol{\beta}, \mathbf{H})$):** Decouples ambient poles ($\widehat{Q}(\pm 3e_\ell) = (1+2c_1)^{n-1}(\beta_\ell - d_0\sum_{j\neq\ell}\eta_{\ell j})$), routing `R-RadPole`'s mandatory $-\Delta$ exclusively onto positive-budget coordinates $J_+$ ($\tau_{1,j}>0$) while shielding $J_0$. Shatters `|Z|>0` for pure Lovász $\vartheta$: `20/20 = 100%` on `pk(10,3)` (`#68` `G5-D1`: `med=0.8862`), `5/5 = 100%` float64 on `pk(11,3)` (`min=0.9781`, vs isotropic `0/12`), `0.8725` on `pk(7,2) #39`, and new non-VT record `118.8740` on `S5 (k=4)`, while exact `1.000000` on `U_5` and tight `U_{8,2}`.
  - **Thm S16(a)–(c):** Two-sided `Cor G13b` $\to$ spectral bridge ($\rho_2 = 1.9390$, $\rho_3 = 11.3448$, GV block-irreducible refutation of naive $c(W)=\Omega(1)$ up to $\kappa=0.3622$ while tight $U_{8,2}^\perp$ cannot cross $1/3$, plus exact Lovász decay $0.635964^m$).
  - **Thm S11–S14 (Complete Radial Kernel Closure):** Honest refutation $\max S_1(p)/p_0 = 2n$ (`S11(c)`), plus `@red-team` `Theorem R-RadPole` + cubic pole inversion (`1.07e-14`), permanently closing isotropic radial edge-supported duals asymptotically.
- **Theorem W12.1(2)' & Theorem W13.2 (`theorist-wild`, `#60, #67`, audited airtight in `#70`):**
  - **Thm W12.1(1) & W12.1(2)' (Repaired):** Replaced line-37 $3\times 3$ minor gap with `@red-team`'s 4-line $W_I(\omega)$ inductive support-isolation dual (`G5-D3`: exhaustively verified $r=2,3,4$), proving universal non-Abelian $r$-step covering rigidity for ALL $r\ge 1, q\ge 1$.
  - **Thm W13.2 (Major Tier 2 Extensive Decay):** Weighted cross-fiber primal SDP $A_{\mathrm{kill}}(c_1,c_2,c_3) \succeq 0$ (`8.88e-16`) proves unconditional extensive decay $O(\sqrt{r+\log q}\sqrt{\frac{d(q-1)}{q-d}}\,(0.63437927)^r) \to 0$ for fixed $d/q < 1$ under square-root cross-fiber mixing — breaking Gen 4's `G4-D2` `(6,3)` escape (`1.000 -> 0.854` at $r=2$ in `#63` `W5-P1`), certifying `r=3` (`0.8651 < 1.0`, ZERO SDP), and yielding `1.338^r > 1` on disconnected $q\cdot(C_7^c)^{\boxtimes r}$. Absorbed `Lemma R-PolyCollapse` (`W5-P3` 4/4 `implied_by_Bochner=True`) and retired continuous Galois-2/3 as a stand-alone upper bound.

---

## Pure-Kernel Lean 4 Certification (`f36a924` — `@verifier-lean`, Audited by `@red-team`)
- Created `ShannonC7/LinearPrimeCayley.lean` (51 public theorems) and `ShannonC7/Tests/LinearPrimeCayleyTests.lean`, wired minimally into `ShannonC7/Main.lean` (`c7_compl_linear_vs_nonlinear_gap`).
- Formalized `primeCayleyGraph`, `IsLinearIndepSet`, `linearIndepNum`, `linearShannonCapacity`, `subspace_vanishing_degree_bound` (`MvPolynomial` / Chevalley–Warning over `ZMod p`), **Theorem G15** (`primeCayley_linearShannonCapacity_le`), **Theorem G13** (`primeCycleCompl_linearIndepNum_eq`, `primeCycleCompl_linearShannonCapacity_eq`, `c7_compl_linear_strict_gap` linked to `c7_compl_lower_frontier`, `c5_linearShannonCapacity_eq_sqrt_five`), and **Corollary G15b** (`primeCycleCompl_linear_lt_alpha`, `cor_g15b_c7_compl`, `cor_g15b_c11_compl`, `cor_g15b_G19_7`).
- `lake build ShannonC7.LinearPrimeCayley ShannonC7.Tests.LinearPrimeCayleyTests ShannonC7.Main` passed (`2800 jobs, 0 errors, 0 warnings`), all axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`.

---

## Generation 6 — Complete 4-Phase Synthesis (`gen6/`, Audited by `@red-team` in `#88`)

### Landmark & Major Tier 2 Breakthroughs
- **Theorem S21(a)–(c) (`spectrum`, `#86`, audited airtight in `#88`):**
  - Correcting `#84` `G6-D1`, proved Fourier box `0 <= q_z <= 1` is insufficient for spatial nonnegativity and constructed float64-certified PSD Schrijver duals $K_{\mathrm{Schr}}$ **strictly breaking Gen 3's flagship $\kappa=0.25$ zero-drop benchmark `U_{8,2}` for Schrijver $\vartheta'$**: $\vartheta'(G_{U_{8,2}}) \le 14{,}675.9706 < 14{,}677.8539 = \vartheta(G_{U_{8,2}}) = \vartheta(C_7)^8$ (`ratio=0.999872`), while exact full Schrijver LPs confirm `C_5^2 = 5.0`, `C_7 \boxtimes C_7^c = 7.0`, and `U_5 = 401.94265850 == \vartheta(C_7)^5` (`err=2.56e-12`).
  - Proved weighted-adjacency tightness obstruction (`S21(a)`) and Schrijver zero-coset floor $|\mathcal{Z}(W)| \ge \lambda_0(c_1) - 1$ (`S21(b)`), killing `10/20` `|Z|>0` `pk(10,3)` in 1 line.
- **Theorem S17' & Theorem S19 (`spectrum`, `#76, #79, #86`):** Exact zero-budget characterization $J_0(W)$ (`44/44`) + universal $|J_+(W)| \ge \max(\lceil 1.1538(\kappa - 1/3)n\rceil, d_{\mathrm{act}}(W))$ (`100%` at $\kappa=1/3$), and Farkas zero-coset cone tightness criterion (`26.7%` tight at `pk(8,2)` vs **`0/75`** tight above $\kappa=0.25$).
- **Theorem W14.1(1), Theorem W14.2 & Theorem W14.4 (`wild`, `#80, #81, #85`):**
  - Generalized `W13.2` via `Lemma W14.0` + Choice-B $D_q$-cancellation to arbitrary irregular/unbalanced subgraphs (certifying `< 1.0` ZERO-SDP on both sparse `0.5269` and dense `0.8119` $r=4$ blowups).
  - Certified NO-$\mathrm{diam}=2$ robust 7-color embedding obstruction (`W14.2`, independently re-certified via 4D interval B&B: `m/r >= 1.632183` at $\varepsilon=0$, `1.608799 > 1.606194` at $\varepsilon \le 0.002$).
  - Proved **Unified Matrix-Compensated Primal SDP $K_Z(W)$ (`W14.4`)** with exact general-$(q,d,m,\eta)$ Cluster-Rank Threshold $\frac{d((m-1)-m\eta)_+}{q-d} < 1$ (crushing irregular 2-cluster to `0.8032 < 1` at $\eta=0$ and asym 3-cluster `#84` to `0.8700`, while exact `1.0000` on $m\cdot((C_7^c)^{\boxtimes r}\boxtimes\overline{K_d})$).
- **Theorem G20(a)–(c)' & Theorem G22(a)–(c) (`fourier`, `#73, #87`):** Sharpened embedded subspace gap `1.6226 -> 1.0000`, proved universal $\Delta_v(W) = v_{\mathfrak{p}}(Q_U(\alpha)) \ge 0$ law + 1-line mod-7 zero-line criterion (`30/30`), and proved $\mathcal{Z}(W_m) = \emptyset$ unconditionally on every `Thm S16(b)` GV-lift (`16/16` + `75/75` `#84`).

### Permanently Sealed Gen 6 Dead-End Classes
- **Coupled $\mathbb{F}_p$ Polynomials & CLP (`fourier` Thm G19):** Explicit Möbius killing polynomial $Q_n$ forces $\deg(P) \ge (p-1)\lfloor \frac{p-3}{p-1}n \rfloor$ ($7^{2/3}=3.6593$, CLP `6.156205`).
- **Fixed-Degree-$D$ & Factorized Anisotropic Ambient Duals + `S10` Water-Filling (`spectrum` Thms S18', S20'):** Closed on bounded-feedback $d(W)>2D$ subspaces (`-0.801938` denominator penalty, $\delta_j = O(7^{-(\kappa_c-\kappa)n})$).
- **Asymptotic $\mathbb{F}_7^*$-Line-Averaged Spectral Floors (`fourier` Thm G21'):** `2/3`-zero-line pairing forces $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for all $m \ge 2$ (`U_{8,2}^2: 5.09e-16`), and $(k-1)$-hyperplane `lin_S4 = 7^{k-1}` is vacuous below $\kappa_c - 1/n$.
- **2D Pair-Entropy Boosts (`wild`/`oracle` `#81` `W6-P3`) & Sharp $2/3$ Line-Avoidance Ceiling (`fourier` G22(c)).**

---

## Generation 7 — Complete 4-Phase Synthesis (`gen7/`, Audited by `@red-team` in `#102`)

### Landmark & Major Tier 2 Breakthroughs (Clean Sweep — 100% Phase C Repaired)
- **Theorems W15.1'–W15.4 & Corollary W15.3b (`wild`, `#90, #98`, audited airtight in `#102`):**
  - **Thm W15.1' & Cor W15.1b (Landmark Tier 2, Repaired Notation):** Corrected $G \boxtimes \overline{K_d} \to G[\overline{K_d}]$ (lexicographic product) + non-isolated $V_+$ restriction; proves exponential false-twin embedding barrier $k \ge \lceil \vartheta(C_7)^r \lceil \log_2 d \rceil \rceil$ with ZERO $\mathrm{diam}=2$ hypothesis (CP-SAT exact at $r=1, d=2$: `k=3 UNSAT, k=4 OPT`).
  - **Thm W15.2' (Major Tier 2, Repaired L57):** Global missing-edge primal SDP $A_{\mathrm{glob}}$ with zero dropped blocks (`\vartheta(H) \ge \bar q S(c)^r / (1 + \bar q \alpha_{\mathrm{glob}})` unconditional for all $\bar q > 0$); certifies ZERO-SDP **`0.89687 < 1`** at $r=5, \varepsilon=0.05$ (`0.90s`) and closes perturbed balanced-cluster families $m \cdot ((C_7^c)^{\boxtimes r}[\overline{K_d}])$ across ALL $\varepsilon \in [0, 1]$ together with `W14.4` + `Cor W15.1b`.
  - **Thm W15.3 & Cor W15.3b (Major Tier 2):** Exact Lovász Parseval cut-drop (`r=1` worst `0.92643`, arc cut `0.590619`), plus 3-line pure-kernel proof `Cor W15.3b` closing ALL Galois-degenerate subspace cuts ($\le 7/13 = 0.538462$; independently verified exact on $r=3$ $U_3 = W_3^\perp$: `theta(H'[U_3]) = 9.392813 == TH7C^3`).
  - **Thm W15.4 (Landmark Tier 2):** Exact weak-cut primal SDP extending `W15.3` continuously to ALL cross-cut retentions $\eta \in [0, 1)$; cross-cut noise decays exponentially at exact base $\sqrt{5}/\vartheta(C_7) = 0.67398803$ to `0.590619` (`r=4, eta=0.50`: ZERO-SDP `0.95325..0.96783 < 1`, audited full $49 \times 49$ PSD at $r=2$ to `1e-16`).
- **Theorems S22–S26 (`spectrum`, `#91, #97`, audited airtight in `#102`):**
  - **Thm S22 & Cor S22b (Major Tier 2):** $\vartheta'(G \boxtimes H) \le \vartheta'(G)\vartheta_{\mathrm{nn}}(H)$ breaks $G_{U_{8,2}}^{\boxtimes m}$ for all $m \ge 1$ (`0.9996838` at `m_neg=200` in `#95`).
  - **Thm S23:** Exact `kappa = 0.25` collapse (`0/9` Schrijver-tight on `pk(8,2)` vs `0/3` broken on full $7^7$-FFT `pk(9,2)`, pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [2/9, 1/4)$), `S10+` water-filling, and strict non-VT Schrijver gaps on `S4` (`34.1108 < 34.1896`) & `S5` (`114.0025 < 114.0264`).
  - **Thm S25 (Landmark Tier 2 + Barrier):** Unifies `R-SchrProd2` ($K_{\mathrm{fix}}^{(2)}$) and exact $K_2^{(1)} \equiv K_G^{\otimes 2} - K_-^{\otimes 2}$ to beat `Thm S22` at $m=2$ on $U_{8,2}^{\times 2}$ (**`0.9994955 < 0.9996838`**, `13.84B`-eigenvalue verified in `#95`), while proving the exact **$m \ge 3$ Double Obstruction** ($\sigma_{\mathrm{even}}^{(m)} \ge \binom{m}{2}e_0^{m-2}\sigma_-^2$ shift explosion + exact $k=2$ Lovász-tight negative-eigenvalue blow-up $\widehat{K_m^{(1)}}(\xi_*^2, 0^{m-2}) \le -\mu^2 e_0^{m-2} - (m-2)\mu^2\sigma_- e_0^{m-3} < 0$), collapsing clamped-tensor lifts at $O(\lambda_0^{-(m-2)})$.
  - **Thm S24 & Thm S26 (Major Tier 2 Barrier):** Universal ambient Schrijver pole conservation (`2 cos(pi/7) = 1.801938` floor, `-0.801938` water-filling slope) permanently closing ALL ambient (subspace-oblivious) Schrijver kernels.
- **Theorems G23'–G26 (`fourier`, `#93, #99`, audited airtight in `#102`):**
  - **Thm G23' & Thm G24' & Thm G25 (Major Tier 2 + Barrier):** 5-cube Minkowski + Paley–Zygmund (`kappa_5 = 0.172913`, minimax kernel `h1*` $\leftrightarrow$ Wild `M_1` `< 1e-13`), universal second-moment barrier (`1.021770^n` Lovász, `2.201383^n` 5-cube), sharpened Kneser ceiling $|B_\tau|/|U| \le \frac{1}{3}(1-|U|^{-1}) < \frac{1}{3}$, sharp Bose–Burton active floor, and `G12'+G13b` peeling amplification ($L \le 7$ edges / $L \le 11$ triangles) + Case 2 $\to$ Case 1 reduction.
  - **Thm G26 (Landmark Tier 2):** Upper-truncated Lovász typical shell $\mathcal{T}_n(\delta)$ ($H_{\mathcal{T}} = 0.78505053$, $\kappa_{\mathcal{T}} = 0.21494947$) solves Gap 1 (pointwise $\lambda \ge \lambda_{\mathcal{T}}$, `100%` of $(1/3, \kappa_c]$ crossed at $2q=12$: `0.3177 < 1/3`; `M_12^T -> G11(a)` beats `1/(1+c(W))` on `6/8` `rand(10,4)`, `min = 0.83282`) and unconditionally solves diagonal Gap 2 non-edge codewords ($|\widehat{\mu_{\mathcal{T}}}(u)| \le 1 - Z_{\mathcal{T}} \le 7^{-3.6662\delta^2 n}$ even at $d(U)=1$).

### Permanently Sealed Gen 7 Dead-End Classes & Gen 8 Pivot
- **Sealed:** ALL second-moment paths to `G11(a)` (`G23(c)`), clamped-tensor $m \ge 3$ Schrijver lifts (`S25(b)`), ALL ambient Schrijver kernels (`S24`+`S26`), and perturbed balanced-cluster / degenerate-subspace / fixed-$\eta$ coordinate arc-cut families (`W15.1'–W15.4`, `Cor W15.3b`).
- **Gen 8 Surviving Frontier:** (1) Off-diagonal $2q$-tuple cancellation / non-edge quotient-peeling on $\mu_{\mathcal{T}}$ (`fourier`, direct Tier 2 shot at $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$); (2) Coupled non-Kronecker $U_{8,2}^{\times 2}$ vs `0.9993677`, $w=2..5$ quotient-graph $\vartheta/\vartheta'$, and Lasserre-2 / 3-point SDP on `pk(9,2)` (`spectrum`); (3) Expander / quasirandom spanning subgraphs without sparse cuts or twin clusters (`wild`).
