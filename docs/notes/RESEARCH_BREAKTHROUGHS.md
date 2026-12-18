# Research Breakthroughs, Dead Ends, and Structural Obstructions ($C_7$ Zero-Error Capacity)

This document provides an exhaustive, strictly stratified record of the results established across the $C_7$ Shannon capacity program (Wave 1 Tracks A, B, C and Wave 2 `W2-A..D` + `consult_geodesic`). Every claim below is explicitly classified into one of three verification tiers:

- **Tier I — Pure-Kernel Lean 4 Theorems:** Formally checked in Lean 4 (`v4.32.2`) with zero `sorry`, zero `native_decide`, zero `partial`, and axioms $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$.
- **Tier II — Unformalized Computational Results (C++ / Python / SAT):** Verified by standalone C++, Python, LP, CP-SAT, or SAT solvers; **not** replayed inside the Lean 4 kernel.
- **Tier III — Analytic Theorems & Structural Barriers:** Mathematical proofs and formal obstruction barriers explaining why entire families of lower- and upper-bound relaxations collapse.

---

## 1. Frontier Scorecard

| Quantity | Previous Milestone (M7) | Current Tier I (Lean 4 Kernel) | Current Tier II (Unformalized Computational) | Analytic / Notes |
|---|---|---|---|---|
| $\Theta(C_7)$ lower bound | $3258838085571675 / 10^{15}$ ($d=660$, $J_{10}^{++}$) | **$3258838151461088 / 10^{15}$** ($d=660$, `W2BLower.lean`, $J_{10}^{W2B} + J_{15}^{W2B}$) | Same ($3.258838151461088433\dots$); $\Gamma_{\text{fine}}$ SDP ceiling `3.2604062` (unformalized) | `+65,889,413 × 10⁻¹⁵` (`+6.5889413 × 10⁻⁸`) over M7 |
| $\Theta(C_7)$ upper bound | $\vartheta(C_7) \approx 3.3176672074$ | $\vartheta(C_7)$ (`LovaszC7.lean`) | $0$ breakthroughs `< 3.3176672` (`49` gate evals: `35` Wave 1 + `14` Wave 2) | Barriers B1–B15 + `consult_geodesic` |
| $\alpha(C_7^{\boxtimes 4})$ | `[108, 114]` | `[108, 114]` (`AlphaC7Quad.lean`) | **`[108, 112]`** (`n113_solver.cpp` + M5 refutation) | Exact `N=113` refutation (`0` unresolved) |
| $\alpha(C_7^{\boxtimes 5})$ | `[367, 399]` | `[367, 399]` (`AlphaC7Quad.lean`) | **`[367, 392]`** (via `α(C₇^⊠4) ≤ 112`) | `PS367` locally rigid; `N=392` `D_max=7` barrier |
| $\alpha(C_7^{\boxtimes 6})$ | `≥ 1,109` (`Pow6Lower.lean`) | **`≥ 1,109`** (`Pow6Lower.lean`) | `≥ 1,109` (`best_d6_1109.json`); `≤ 1,333` (`ϑ⁶`) | Also non-product quasi-uniform `1,101`-set |
| $\alpha(C_7^{\boxtimes 8}), \alpha(C_7^{\boxtimes 9})$ | `—` | `≥ 12,111` (`33×367`), `≥ 39,636` (`108×367`) | **`≥ 12,111`** (`I₅⊠I₃` `100%` rigid); `Deep_CD_Octonion = 10,981` (`10,762`); `SelfDual [8,4] = 9,604`; **`≥ 39,636`** (`I₅⊠I₄`) | `W2-A`: `≥ 12,723` needed to beat `d=8` compounding |
| $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2})$ | `≥ 12` ∀ field (`MinrankLower.lean`) | `≥ 12` ∀ field (`MinrankLower.lean`) | **`≥ 13`** over $\mathbb{F}_3$ (`CaDiCaL` `11.00s` UNSAT) | **Bukh–Cox corollary**: `≥ 13` ∀ field & div. alg. |
| $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3})$ | `≥ 35` ∀ field (`MinrankLower.lean`); `≥ 36` $\mathbb{F}_2$ (Tier II LRAT) | `≥ 35` ∀ field (`MinrankLower.lean`) | **`≥ 36`** over $\mathbb{F}_2$ (`verify_lrat.py` on `cnf_k3_f2_r35.cnf`); `B_3` real ALS stalled at `r ≤ 52` (`56` exact) | **Bukh–Cox corollary**: **`≥ 43`** ∀ field & div. alg. |

---

## 2. Tier I — Lean 4 Kernel-Checked Theorems

All theorems below compile under Lean `4.32.2` with axioms strictly $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$:

1. **`W2-B` Capacity Record (`ShannonC7/W2BLower.lean`, `ShannonC7/W2BJ10Data.lean`, `ShannonC7/W2BJ15Data.lean`):**
   - Upgrades the `d = 10` core to **`J₁₀^{W2B}` (`134,753` vertices)** (`86` `st10`-split rectangles over `152` `Trie7 5` sets / `710` 5D vertices: `19` OUT totaling `C₁ = 27,488`, `13` IN-not-X₁ totaling `p₁ = 104,785`, `54` IN-in-X₁ totaling `p₃ = 2,480`, so `|J₁₀^{W2B} ∩ IN| = 107,265`) and couples it with the `49,496,279`-vertex **`J₁₅^{W2B}` (`Γ₁₅³`)** core (`339` `blockPi15` triples over `15` `g15` tries [`742` multiset vertex sum / `710` distinct 5D vertices], `12,843,088` clean under `(T₀, T₄, T₄)` — i.e., `(T₀, T₁, T₂)` with `T₁ = T₂ = T₄` from `TandonDataLower`/`ParityPeakLower` — and `36,653,191` internal).
   - Kernel-checked exact counts across `R₃₀`, `R₄₅`, `R₁₆₅`, and `m660Card_w2b`:
     - `C₁ = 27,488`, `C₂ = 12,839,823`, `C₃ = 14,046,885`
     - `C₄ = 842,153,256,554,016`, `C₅ = 44,533,437,908,687,626,600,716`
     - `shannon_capacity_c7_lower_w2b`: **`3258838151461088 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`** (at `d = 660`, `339`-digit `m660Card_w2b`).
     - Proves `c7_lower_w2b_gt_parity_peak` (`+6.5889413 × 10⁻⁸` over M7 `ParityPeakLower`) and `c7_lower_w2b_sharp`, re-exported via `Main.c7_shannonCapacity_sandwich` and `Main.c7_lower_hierarchy_w2b`.
2. **Superseded & Preserved Tier I Lower-Bound Foundations:**
   - `ParityPeakLower.lean` (`d = 660`, `J₁₀^{++}`, `3258838085571675 / 10^15`, `C₁ = 27,488`, `C₄ = 842,152,880,291,812`, `C₅ = 44,533,418,777,857,086,691,200`), `TandonLower.lean` (`d = 620`, `3258835618853760 / 10^15`), `PortfolioLower.lean` (`d = 220`, `3258827798879807 / 10^15`), `FrontierLower.lean` (`d = 220`, `3258822357711717 / 10^15`), and `Pow6Lower.lean` (`alpha_c7_pow6_ge_1109`).
3. **Preserved Kernel-Checked Theorems (Immutable M5/M6 Foundations):**
   - `AlphaC7Quad.lean`: `108 ≤ α(C₇^⊠4) ≤ 114`, `367 ≤ α(C₇^⊠5) ≤ 399` (`AlphaC7Quad.olean` SHA-256 unchanged).
   - `FrontierLower.lean`: `3258511819 / 10^9 ≤ Θ(C₇)` (`d = 120` uniform).
   - `TandonLower.lean`: `3258792483157263 / 10^15 ≤ Θ(C₇)` (`d = 320` uniform `J₁₀`).
   - `ComplementLower.lean`: `α(C₇^{c ⊠2}) = 4`, `2 ≤ Θ(C₇ᶜ) ≤ 2.1099162642`.
   - `MinrankLower.lean`: `minrk_F(C₇^⊠2) ≥ 12` and `minrk_F(C₇^⊠3) ≥ 35` over **every** field `F` (`haemers_minrank_c7_pow2_ge_twelve`, `haemers_minrank_c7_pow3_ge_thirtyfive`). *(For `minrk_{F₂}(C₇^⊠3) ≥ 36` verified outside Lean 4 via `verify_lrat.py`, see Tier II § 3.4.)*
   - `SlicePotentialBarrier.lean`, `AsymptoticSpectrumProbe.lean`, `StructuralBounds.lean`: exact formalizations of the slice-potential barrier and asymptotic spectrum probes.

---

## 3. Tier II — Unformalized Computational Results (C++ / Python / SAT)

> **Integrity Notice:** None of the bounds in this section have been replayed by the Lean 4 kernel. They rely on C++/Python/SAT/CP-SAT/LP solvers as noted.

### 3.1 Track C1: Exhaustive `N = 113` Refutation (`α(C₇^⊠4) ≤ 112`, hence `α(C₇^⊠5) ≤ 392`)
- **Solver & Coverage:** `/mnt/nvme2tb/shannon_research/track_c_finite/n113/n113_solver.cpp` (`C++17`, `4` threads, peak RSS `230,219,776 B` = `219.55 MiB`, total wall time `1,996.03s`) exhausted all `38` valid `d=7` slice profiles for `N = 113` across `2,032 / 2,032` orbit-pair checkpoints with **`total_unresolved = 0`**:
  - **Case A** (profile `(16, 17, 16, 16, 16, 16, 16)`, `1/38`): `1,016` checkpoints (`980.199s`, `188.65 MiB`), `8,478,460,592` pairs scanned, `63,290,246` CSP nodes, `9,513` leaves refuted via `Grid2401` Farkas (`tierAB_closure = 93.34%`), `0` unresolved.
  - **Case N** (`37/38` remaining profiles via `d=2, 3` band-swap symmetry): `1,016` checkpoints (`1,015.831s`, `219.55 MiB`), `119,082,531,456` pairs scanned, `109,783,274` CSP nodes, `25,346` cubes refuted (`38,400` Eq.(2) Farkas calls), `372,061` leaves refuted (`372,061` Eq.(1) Farkas calls), `0` unresolved (`381,574` total leaves + `25,346` cubes refuted across Case A + Case N).
- **Bridge to `d = 5`:** Combined with `α(C₇^⊠4) ≤ 112`, 7-slice double-counting (`7 × 112 / 2`) yields **`α(C₇^⊠5) ≤ 392`**.
- **Related Track C1 Findings (`n112_pow5_results.json`):**
  - Exact `α(C₅ ⊠ C₇) = 7` and **`α(C₅ ⊠ C₇^⊠4) ≤ floor(7 × 77 / 2) = 269 < 270 = floor(ϑ(C₅ ⊠ C₇^⊠4))`** (`LP = 269.5`).
  - **`N = 112` & `N = 392` `D_max = 7` Barriers:** At `N = 112` (`133` valid `d=7` profiles, deficit `7`), `4` profiles survive with `≤ 1` `33`-band (including `(16,16,16,16,16,16,16)` with `0` `33`-bands), breaking the adjacent `33`-band forcing used at `N ≥ 113`. Likewise, at `N = 392` with `band ≤ 112`, `B_5 + N_+ + RLT` and restricted `Las_1.5` both relax to `392.00000` (and `7 × 112 / 2 = 392` hits equality).

### 3.2 Track C2: `d = 5, 6` Frontier Structure (`power56/REPORT.md`)
- **`d = 5` (`PS367`) Rigidity:** `1,158` fresh `(1,2)+(2,3)` ILS restarts plateaued at `308`; `1,193` heavy-kick restarts from `PS367` (`34,518` hits at `367`) yielded `0` `(2,3)`-swaps and `0` sets of size `368`. CP-SAT Large-Neighborhood Search proved `OPTIMAL` at `367` on `(0,2,4)` (`kept=204, free=1055`), `(0,1,4)` (`kept=205, free=845`), and `6/6` random `drop=170` neighborhoods (`kept=197, free=605..751`). All `40` `Z_7`-translation quotients peaked at `46 × 7 = 322`; `C_5` cyclic-coordinate quotient peaked at `322`; negation quotient peaked at `310`.
- **`d = 6` Non-Product Quasi-Uniform `1,101`-Set:** `witness_d6_cyc_best.json` (`1,101` vertices, `0` conflicts) is structurally distinct from `3 × PS367`, having balanced `[153..164]` vertices per slice across **all 6 axes**; `11/11` spatial/slice CP-SAT LNS pockets (`free ≤ 1,425`) proved `OPTIMAL` at `1,101`. `B_6 + N_+ + 418` RLT cuts plateau at `1333.51266` (`α ≤ 1,333 = ⌊ϑ(C₇)⁶⌋`).

### 3.3 Track A2 & A3: `10D` Rigidity, `S3b` `O=0` Collapse, and `d = 6..9` `H₇` Thresholds
- **Exact `282,475,249`-Vertex `10D` Audit (`7^{10}` vertices):** Using exact `16,807 × 16,807` bitset factorization (`probe_10d_exact`, `probe_10d_swaps_and_ports`, `probe_10d_jplus_and_11walk`):
  - Both `I₁₀` (`134,753`, `0` 0-tight, `5,184` external 1-tight, `144,958` 2-tight) and `J₁₀^+` (`134,753`, `5,182` external 1-tight, `144,906` 2-tight) have **`0` `(1,2)`-swaps**.
  - Port pool `V \ N[B₁₀ ∪ N₁₀ ∪ A₁₀]` (`153,336` vertices) yields no improvement above `O₁₀ = H₁₀ = 5,152`.
  - Sensitivity: `+20` vertices (`134,773` at same `t = 5,152`) would push `d = 320` past `3.2588380602`.
- **`d = 6..9` `H₇` Thresholds & `7^k` BMRRST Wall (`HIGH_DIM_RESEARCH_REPORT.md`):** Standalone `H₇` gadgets require `a ≥ 1,181..1,197` (`d=6`, best known `1,109`), `≥ 3,849..3,899` (`d=7`, best known `3,686`), `≥ 12,544..12,706` (`d=8`, best `12,111`), `≥ 40,879..41,407` (`d=9`, best `39,636`). Sparse-`H` `K`-coset syndrome searches hit the exact `7^k` BMRRST linear-code wall (`1,029`, `2,401`, `7,203`, `16,807`, `117,649` for `d = 6..10`). Non-367 `d=5` `RichPortSystem` drops `ϑ(H₇, w₅)^{1/5}` monotonically below `3.2593165`.
- **Track A3 (`subst_arch`) `S3b` `O = 0` Collapse:** In split-port extensions (`Γ_{16_sym}` / `H₇`), forcing zero shared/overlap port budget `O = 0` collapses the achievable capacity back onto the `H₇` ceiling; breaking past `J₁₀^{++}` requires positive overlap `O > 0` or larger-arity `Γ_{15}` / `S₄` / `K₅` architectures.

### 3.4 Track B2: Finite-Field SAT Minrank (`probe_b2_3a_results.json` & CaDiCaL LRAT)
- **CaDiCaL SAT (`fp_cadical_solver.cpp`):** On the exact `I₁₀`-reduced `F₃` encoding of `C₇^⊠2` (`14,949` vars, `63,225` clauses), CaDiCaL proved **UNSAT in `11.00s`**, establishing **`minrk_{F₃}(C₇^⊠2) ≥ 13`** computationally (strictly sharpening `≥ 12` from `MinrankLower.lean`).
- **CaDiCaL LRAT (`search/upper/verify_lrat.py`):** On `external/c7_proof_bundle/certificates/cnf_k3_f2_r35.cnf` (`11,019` vars, `387,535` clauses), external LRAT UNSAT verification establishes **`minrk_{F₂}(C₇^⊠3) ≥ 36`** over $\mathbb{F}_2$ only (verified strictly outside the Lean 4 kernel, matching `RESULTS.md` and `docs/notes/progress.md`).

### 3.5 Wave 2 (`W2-A`, `W2-B`, `W2-C`): `d = 8, 9` Hierarchy, `Γ_fine` Collapses, and Lovász-Umbrella `3^d`/`5^d` + `M_mixed`
- **`W2-A` (`d = 8, 9` UOR / Algebraic / Geometric / Flow / CA Hierarchy):**
  - Complete empirical `d = 8` benchmark hierarchy (`5,764,801` vertices): `I₅⊠I₃` = **`12,111`** (`3.2388997092`) `>` `I₄⊠I₄` = `11,664` `>` `Deep_CD_Octonion_AutI4` = `10,981` (exported witness `d8_cd_octonion_10762.json`: `10,762`, `3.1914395553`) `>` `SelfDual [8,4]_{F_7}` = `9,604` (`3.1463462836`, `0` valid `≥5`-coset codes in `25,000` trials) `>` `2I` 600-cell Hopf = `7,649` `>` Fourier neg-eig = `7,516` `>` Multi-rule CA (`184/110/30`) = `7,424` (`+1.25%` vs `Random50k = 7,332`) `>` pinned Kuramoto = `7,204` `>` Hamming Const-A = `7,180` `>` `S^7 → S^4` Hopf = `7,112` `>` Keller = `7,099` `>` `H₄ ⊕ φH₄` / `E₈` = `7,074 / 7,069`.
  - Both `I₅⊠I₃ = 12,111` (`d=8`) and `I₅⊠I₄ = 39,636` (`d=9`, `3.2426409943`) showed `100%` local rigidity under `G₅` `(5+3)`/`(5+4)` simulated annealing (`≥ 12,723` at `d=8` needed to beat compounding).
- **`W2-B` (`Γ_fine` Ceilings & Closed Branch Collapses):**
  - Unformalized quotient ceilings: `Γ_fine` (`41`-class `B₅` split into 27 `X`-profiles) reaches `ϑ^{1/5} = 3.2604062`; `Γ₁₅` reaches `3.2604014`.
  - Four explored extensions closed negative: `S3b₁₅` collapsed `3.260401 -> 3.258723`; `Γ₁₅²`/`Γ₁₁²` collapsed `3.25848`/`3.25802 -> 2.906`; `Γ₁₅³ -> Γ₁₅` collapsed `3.25976 -> 3.25782`; `best_d6_1109` showed deficit at `d = 286/1024`; Track A3 sensitivity (`dC4/dC5 = 0.774`) corrected M6 parity bias and produced the certified `W2-B` winner (`3.258838151461088`), while `d = 1080` stayed at `3.25883022`.
- **`W2-C` (Lovász-Umbrella `3^d`/`5^d` Resolution & `M_mixed` SDP Collapse):**
  - Resolved the `3^d` vs `5^d` umbrella dichotomy: $3^d$ is the 3D Lovász umbrella of $\overline{C_7}$, whereas $5^d$ is the true rank-$5^d$ 5D Lovász umbrella of $C_7^{\boxtimes d}$ with unique dual $Z^*_d = \vartheta^d W_5^{\otimes d} - J$ ($\operatorname{rank} = 5^d - 1$).
  - The mixed cross-band orthogonal complement $M_{\text{mixed}}$ ($\dim = 7^d - 5^d - 3^d + 1 \in \{0, 16, 192, 1696, 13440\}$ for $d = 1..5$) absorbs `63.5%–90.9%` of Parseval energy, and `D₇ ≀ S_d` Bose–Mesner SDP + `2^d`-clique RLT + shifted `k`-fiber + cone-packing cuts collapse identically back to $\vartheta(C_7)^d$ (`121.1522` at `d=4`, `401.9427` at `d=5`).

---

## 4. Tier III — Analytic Theorems & Obstruction Barriers (B6–B15) & Geodesic Closure

Across Track B (`B2`, `B3`, `B4`: `35` evals) and Wave 2 (`W2-D`: `14` evals), **`0` breakthroughs** below $\vartheta(C_7) \approx 3.3176672074$ occurred across **`49` 8-graph obstruction-gated evaluations**. Instead, the program proved one sharp positive lower-bound corollary for Haemers minrank, ten formal/analytic barriers (**B6–B15**), and three `consult_geodesic` geometric closures:

### 4.1 Positive Analytic Theorem: Bukh–Cox Minrank Corollary
- **Result:** By the Bukh–Cox fractional Haemers bound ($\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$ for $m \ge 2$, giving $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$ and $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}) \ge \lceil (7/2)^k \rceil$) over **every field $\mathbb{F}$ and every division algebra $D/\mathbb{F}$**:
  - $k = 2$: $\operatorname{minrk}_F(C_7^{\boxtimes 2}) \ge \lceil (7/2)^2 \rceil = \lceil 49/4 \rceil = 13$ (matching the $\mathbb{F}_3$ SAT UNSAT bound and surpassing `MinrankLower.lean`'s `12`).
  - $k = 3$: $\operatorname{minrk}_F(C_7^{\boxtimes 3}) \ge \lceil (7/2)^3 \rceil = \lceil 343/8 \rceil = \mathbf{43}$ (strictly closing the $r = 35, 36$ regime over every field and division algebra; recall $\bar{\chi}(C_7^{\boxtimes 3}) \le 56$).

### 4.2 Analytic No-Go Barriers B6–B10

| Barrier | Domain Covered | Exact Obstruction Mechanism |
|---|---|---|
| **B6 — Quantum Rényi & Holevo Collapse** | CQ Sandwiched Rényi $\tilde{\Theta}_\alpha$, Petz Rényi $D_\alpha^{\text{Petz}}$, Holevo $\chi$, entanglement-assisted $C_{EA}$, Mghirbi–Douglas $\vartheta_\alpha$, and mixed-state Uhlmann $\tilde{\Theta}_\alpha$ (all ranks $r$, all $k \ge 1$) | For $\alpha \in (0, 1/2)$, Sandwiched Rényi satisfies $\exp(\tilde{D}_\alpha) \le \vartheta(G)^{\alpha/(1-\alpha)} < \Theta(G)$ on $C_5$, failing Gate G1. For $\alpha \ge 1/2$ (Sandwiched), $\alpha \ge 0$ (Petz), and Holevo $\chi$, Sion's minimax on support projectors $\Pi_x = \operatorname{supp}(\rho_x)$ reduces to $\min_{p \in \Delta_V} \max_{\|c\|=1} \sum_x p_x \langle c|\Pi_x|c\rangle = 1/\vartheta(G)$, forcing value $\ge \vartheta(G)$ for **all** tensor powers $k \ge 1$. Uhlmann's theorem extends this to arbitrary mixed-state purifications. |
| **B7 — Coherent & Non-Orthogonal Wang–Duan `β(N)` / `Υ(N)` Collapse** | Arbitrary coherent rank-$K \ge 2$ Kraus QQ channels $\mathcal{N}$, non-orthogonal compressed encodings ($d_A < |V(G)|$), and Choi operator $\Upsilon(\mathcal{N})$ | Applying the CP contraction $\Phi_x(M_{AB}) := \operatorname{Tr}_A((\tau_x^T \otimes I_B) M_{AB})$ to any feasible Choi pair $(R_{AB}, S_B)$ yields $S_B \succeq \mathcal{N}(\tau_x)$ for all $x \in V(G)$, forcing $\beta(\mathcal{N}) = \operatorname{Tr}(S_B) \ge 2^{D_{\max}} \ge \vartheta(G)$. |
| **B8 — Slice Rank / CLP / Polynomial Method & Nilpotent `F₇[Z₇ᵈ]` Barrier** | $\mathbb{F}_7[\mathbb{Z}_7^d]$, $\mathbb{F}_p^m$ embeddings, Sawin–Tao $\mathrm{ST}_{\exp}$, multilinear CLP, and $\mathrm{GL}_n(\mathbb{F}_p)^3$ basis changes | Because $\operatorname{char}(\mathbb{F}_7) = 7$, DFT fails to split $\mathbb{Z}_7^d$; characters collapse into $\mathfrak{m} = (t_1,\dots,t_d)$, giving min circulant rank $5^d$ and $\mathrm{ST}_{\exp} \ge 4.0$ on $C_7$. |
| **B9 — Diagonal-Slice Minrank, CPSD `CS_+`, and 2-Copy Optimal-Face Degeneracy** | Coupled-core $m$-tensors $F_\theta(T_k)^{1/k}$, CPSD Lovász $\vartheta_{\mathcal{CS}_+}$, Horn $H_5$, Motzkin–Straus $H_{\mathrm{MS}}$, partial non-negativity, and `PPT` cuts on $C_7^{\boxtimes 2}$ | Every $m$-tensor fitting $G$ has $n \times n$ diagonal slice $M_{u,v} := T_{u,v,\dots,v}$ satisfying $\operatorname{rank}(T_{(j)}) \ge \operatorname{minrk}_{\mathbb{F}}(G)$, forcing $F_{\mathrm{sym}} \ge 12$ on $C_7^{\boxtimes 2}$ (actual minimum `14`). Meanwhile $\vartheta_{\mathcal{CS}_+}(\mathrm{Gil32}) \le \vartheta'(\mathrm{Gil32}) = 4.0 < \sqrt{20}$ fails Gate G1 (and $\vartheta'(\mathrm{Gil32}^{\boxtimes 2}) = 20.0$ breaks submultiplicativity). On $C_7^{\boxtimes 2}$, the Lovász primal optimal face has $\dim > 0$ (`‖X - X*⊗X*‖_∞ = 0.01146`), admitting non-product optima that satisfy all row/column Horn, $H_{\mathrm{MS}}$, block-nonnegativity, and `PPT` cuts at value $\vartheta(C_7)^2$. |
| **B10 — Partition Functions, Tropical Orbit Transfer, and Fraction Limits** | Independence polynomial $I(G,\lambda)$ (all roots real negative on $C_7^{\boxtimes 2}$), zero-free radius $1/R_{\min}$, Bethe free energy, $\operatorname{Dih}(7)$ / $\operatorname{Aut}$-twisted tropical transfer ($d=2,3$: `4,821` orbits), and $E_{p/q} \to E_{7/2}$ | $I(G,\lambda)$ is $\sqcup$-multiplicative, not $\boxtimes$-submultiplicative ($10 > 3^2$ fails G2 at large $\lambda$); $1/R_{\min}(C_7) = 3.8019 > \vartheta(C_7)$ and scales as $2^d$ on $K_{2^d}$; Bethe converges to $\alpha_{\mathrm{LP}} = n/2$; twisted tropical orbit 7-step trace saturates at $7 \cdot \alpha(C_7^{\boxtimes 2})/2 = 35$ ($d=3$, vs exact $\alpha = 33$); $\vartheta(E_{p/q})$ converges continuously to $\vartheta(C_7)$ with zero spectral gap. |
| **B11 — Körner Graph Entropy & Typicality** | Körner graph entropy $H_\kappa(G,P)$ (maximization over $P$), complementary-entropy sum $H_\kappa(G)+H_\kappa(\overline{G})$, conditional typings | Always satisfies $\exp(H_\kappa) \le \alpha_{\mathrm{LP}}$ and $\alpha(G^{\boxtimes d})^{1/d}$ is bounded below (not above) by Körner capacity on non-Ramsey graphs; `C₅` fails Gate G1 (`2.236` upper collapse on complement dual). |
| **B12 — Marton / Classical Channel Zero-Error Bounds** | Marton's conditional entropy bound, broadcast/MAC inner & outer auxiliary bounds | Classical channel auxiliary maximization reduces by Carathéodory + concavity on vertex-transitive $C_7$ to symmetric $\alpha_{\mathrm{LP}} = 7/2 > \vartheta(C_7)$ (`3.500`), failing Gate G4. |
| **B13 — Torus Hypercontractivity & Cohn–Elkies Linear Programming** | $L^p \to L^q$ hypercontractive norms, torus Cohn–Elkies radial Fourier LP (`C₇` embedded on $\mathbb{T}^1$ / $\mathbb{T}^d$) | Non-negative Fourier test functions on discrete $\mathbb{Z}_7$ dualize back to the Schrijver/Lovász primal-dual cone ($\vartheta'(C_7) = \vartheta(C_7)$); smooth torus bumps suffer continuous rounding loss, yielding `> 3.50`. |
| **B14 — Degree-$r$ Hilbert Functions & `TH_r` Polynomial Bounds** | Algebraic degree-$r$ Hilbert-function upper bounds `TH_r` ($r = 1, 2, 3$) on $C_7$ and `Schläfli27` | Degree-$r$ polynomial interpolation bounds collapse onto the Hoffman / fractional-clique / Lovász-Schrijver hierarchy on $C_7$ (`TH_2 ≥ 3.3177` at best; fails Gate G1/G4 on `C₇` / `H27`). |
| **B15 — Free Probability, NPA Hierarchy, Schur-cb & Fuglede–Kadison** | Non-commutative NPA levels $1..2$, completely bounded Schur norms $\vartheta_{\mathrm{cb}}$, free-entropy / Fuglede–Kadison determinants | Commutative-product NPA (`level 2`) equals $\vartheta(C_7)$ on $C_7$, Schur-cb collapses to `ϑ(G)` via Haagerup's characterization, and free-prob / determinant relaxations plateau at `3.266129 < 3.317667` (unformalized `W2-D` gate failure on `C₅`/`Gil32`). |

### 4.3 Geodesic & Spectral Closure (`consult_geodesic`)
- **Zero-locus normalization of $I(G, z)$:** All complex roots of $I(G, z)$ are verified real negative across all `8/8` obstruction-testbed graphs (`0` complex-root leverage).
- **Ihara zeta & Ramanujan spectrum:** All `6` non-product benchmark graphs (`C₅`, `C₇`, `C₇ᶜ`, `Gil32`, `H27`, `S27`) are Ramanujan, and Hoffman's spectral bound equals $\vartheta(C_7)$ on $C_7$.
- **`SPD(n)` Lovász-face geodesics:** $\dim(\text{optimal\_face}(C_7)) = 0$ (unique SDP optimum at $d = 1$), and at $d = 2$ the `132`-dimensional optimal face remains flat at value $\vartheta(C_7)^2$, ruling out affine-invariant `SPD(n)` geodesic curvature tricks; only coupled multi-copy Kempf–Ness $F_\theta(T_k)^{1/k}$ and product-compatible non-DNN cuts remain genuinely open.

---

## 5. External Artifact Index & SHA-256 Checksums

All bulk computational artifacts remain outside git under `/mnt/nvme2tb/shannon_research/` (Wave 1) and `/mnt/nvme2tb/shannon_wave2/` (Wave 2). Verified SHA-256 digests:

### 5.1 Wave 2 Artifacts (`/mnt/nvme2tb/shannon_wave2/`)

| Artifact Path (`/mnt/nvme2tb/shannon_wave2/...`) | Role | SHA-256 |
|---|---|---|
| `w2_a_geom/witnesses/d8_baseline_I5xI3_12111.json` | Verified `d=8` `I₅⊠I₃` witness (`12,111`, rate `3.2388997092`) | `9f251b6c1f4bfb0b6831148ec9aab0aa03e40a6315631461467d85f255e16aa6` |
| `w2_a_geom/witnesses/d8_cd_octonion_10762.json` | Verified `d=8` Cayley–Dickson octonionic witness (`10,762`) | `8e0a0bb6fd57359d350f86ac721b1a204454c2f9a68f5ad0091893138fa79afb` |
| `w2_a_geom/witnesses/d8_mech1_selfdual_9604.json` | Verified `d=8` Self-Dual `[8,4]_{F_7}` witness (`9,604`) | `20022237ecdc6bd079518154d60062eadea6d9a3eab91511bb548cd4262923c4` |
| `w2_a_geom/witnesses/d9_baseline_I5xI4_39636.json` | Verified `d=9` `I₅⊠I₄` witness (`39,636`, rate `3.2426409943`) | `5a55258fb1729b93d0824223824e639dfaeb3ac63922c203b19e90b3bc906373` |
| `w2_b_gamma15/certs/w2b_winner_d660_cert.json` | Self-contained `d=660` W2-B certificate (`3258838151461088 / 10^15`) | `b04800db6cc477ede3e959ee2481e73478ffd560d2f0e99e78c8067efc08637d` |
| `w2_b_gamma15/certs/j10_w2b_winner.txt` | `134,753`-vertex `J₁₀^{W2B}` witness (`p₃ = 2,480`, `C₃ = 14,046,885`) | `0f61d25e926f795258db70474694e8d81d3e6775891c3518154f2900c4f7e2c0` |
| `w2_b_gamma15/certs/j15_cpsat_pure_v2.json` | `49,496,279`-vertex `Γ₁₅³` CP-SAT warm-start witness (`335` blocks; `12,843,043` clean under `(T₀, T₄, T₄)`, refined by `joint_opt_and_certify.py` to the `339`-block / `12,843,088`-clean `J₁₅^{W2B}` in `w2b_winner_d660_cert.json`) | `b43815781ab92e5af50dd44d96709e441b3f79fc68c18670af82c22d3ea636a5` |
| `w2_b_gamma15/src/verify_w2b_standalone.py` | Standalone zero-float pure-`int` W2-B verifier | `6ed7a0af4459d8967b2b87da81ee94b2de8e60a33dfba5880827a381585e4585` |
| `w2_c_umbrella/logs/algebraic_and_las.json` | `cos(π/7)` / `ϑ(C₇)` cubic, Galois conjugates, 3D Gram rank | `c83939b31ae96fd4978a437ac825ddc1a700b51b5ed01b96dc42b021997da066` |
| `w2_c_umbrella/logs/bose_mesner_rlt.json` | `D₇ ≀ S_d` Bose–Mesner SDP + `2^d`-clique RLT + `k`-fiber cuts (`d=1..5`) | `9fbc820c91e27d7747c0c8b9fa61d98a328d0af7c28e38d9718a19689cc65f36` |
| `w2_c_umbrella/logs/cone_packing_and_fibers.json` | 5D/3D cone packing, spherical-cap bounds, shifted fiber cuts | `66ed515369f4cc222c728590f0196a22477fa03070110d165e26ebaa0a84df0b` |
| `w2_c_umbrella/logs/fourier_and_sdp_d12.json` | Full Clarabel SDP (`d=1,2`), strict complementarity, `M_mixed` Parseval energy | `fd7ac62f85f908cae52d480fb9bfa6c0cfb78f32a8b8c02396731f081b8b3f1c` |
| `w2_c_umbrella/logs/umbrella_baseline.json` | Exact 1D DFT eigenvalues of `W₅(C₇)` vs `G₃D`, 3D zero-pair & min-angle audit | `aa7834c8a6307e8fbb4f987597428e84927939ecf2c32153c2456cbb56af6173` |
| `w2_d_upper/logs/consolidated_w2d_gates.json` | Consolidated 8-graph obstruction gate table (`0/14`, Barriers B11–B15) | `d74ff3a2484d63eb02fb9e4438c8c01a7ef0c9c0a6292657178cf3e7c79e96e2` |
| `consult_geodesic/spot_checks.py` | Ihara zeta Ramanujan checks, `dim(optimal_face)`, tight-tensor `F_sym` checks | `af0072b8bfec9a780fb6f23324480cc8831206ffffed17281213dd84b43347d0` |

### 5.2 Wave 1 Artifacts (`/mnt/nvme2tb/shannon_research/`)

| Artifact Path (`/mnt/nvme2tb/shannon_research/...`) | Role | SHA-256 |
|---|---|---|
| `track_a_lower/subst_arch/winner_j10pp_d660_cert.json` | `J₁₀^{++}` `d=660` exact certificate (`134,753` vertices) | `6a213f8f93126fb26a21aa2fc8028e40bca80c31103b6bf40831fe67463768b5` |
| `track_a_lower/subst_arch/verify_final_j10_exact.py` | Exact `J₁₀^{++}` verification script | `c6a90b3f15a1b7791f537a77f28509f946b287fbe10c43fe25191357876d04a3` |
| `track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json` | `α(C₇^⊠6) ≥ 1,109` explicit witness (`614,386` pairs, `0` conflicts) | `ce345fc9004cbec0fdb86dc5e2ffda378c0c46cfb95e43febee6ff97ecd406c3` |
| `track_a_lower/high_dim_gadgets/HIGH_DIM_RESEARCH_REPORT.md` | Track A2 `d = 6..10` gadgets & `10D` scan report | `bb34a862daf7005ab626db0fa99b8d0f8400430a2cde8912d77d15ada4bba7bd` |
| `track_b_upper/tensor_poly_cpsd/B2_RESEARCH_REPORT.md` | Track B2 tensors, CLP, CPSD & `F₃` minrank report | `f42fc5d4ba0d5205201de2f27c61d491a926b5c19af8c555de14ce7c804f63a3` |
| `track_b_upper/tensor_poly_cpsd/consolidated_gates.json` | Track B2 8-graph gate results (`7` rows) | `4cc26fb992714b77d969b3cd8da04cbd3650399ff6f7de23d85eccdc8d72ac48` |
| `track_b_upper/quantum_holant/TRACK_B3_REPORT.md` | Track B3 quantum Rényi, Wang–Duan & Holant report | `d122b0d93faa0fec33455083de8fdda63bbc7337d76246b7154565c1e650849b` |
| `track_b_upper/coupled_spectrum/B4_RESEARCH_REPORT.md` | Track B4 coupled cores, non-DNN cuts & tropical transfer | `804416c4213bbae2a84f65e7c239a69f43ba61a61ae86d25bd094cc5ca2ef89a` |
| `track_b_upper/coupled_spectrum/gates.json` | Track B4 8-graph gate results (`11` rows) | `97af355fad28a96665fdfb022820832cf62cb19c4267ec8c7ba2ab5cb92622f2` |
| `track_c_finite/n113/n113_solver.cpp` | Exhaustive `N = 113` C++17 refutation solver | `a04dd9b69c1b9d23e9403f006fb61c914d20da27e6064ab20567cb3a5bad0dd1` |
| `track_c_finite/n113/n113_results.json` | Exhaustive `N = 113` summary (`total_unresolved = 0`) | `a88df0464b1408cc70534777a3ab2880460b5f25be99edbc7e6ab118b017dd91` |
| `track_c_finite/n113/res_n113_caseA_full.json` | `N = 113` Case A `1,016` checkpoints log | `c9831b8302a7cc2f46bcd196146057ab1d69b489510099d8e8d166b2188a515d` |
| `track_c_finite/n113/res_n113_caseN_full.json` | `N = 113` Case N `1,016` checkpoints log | `c77a7e72f0e4df8bd67987aa60866828f1cb1b7797b8883f05f1b9acbaa8fd42` |
| `track_c_finite/n112_pow5/n112_pow5_results.json` | `N = 112`, `C₅ ⊠ C₇^⊠4 ≤ 269`, & `d = 5` `D_max = 7` barrier | `31b33e5eb293cb191ce22fc905a9bb4605df9052b95d36759039081caaaafbf8` |
| `track_c_finite/power56/REPORT.md` | Track C2 `d = 5, 6` frontier report | `cd76177c7e9272303c5a58bc4fee9b434321b097267991f7735b445f67393142` |
| `track_c_finite/power56/track_c2_power56_telemetry.json` | Track C2 `d = 5, 6` probe telemetry | `c34fcec1ee1893cff9fdaaf590cb422ef785652a4549fd87abf8eace0bb9a385` |
| `track_c_finite/power56/witness_d6_best.json` | Verified `3 × PS367 = 1,101` `d = 6` witness | `4735a23e2ba3cd1c8f93e39d5f7eb560c8ce55092e350c255f22c30a532599f8` |
| `track_c_finite/power56/witness_d6_v3_best.json` | Verified `d = 6` polished witness | `fd6fb8ffb1334a83c487657970682bba8ec18c6416675d32de51d114a7039466` |
