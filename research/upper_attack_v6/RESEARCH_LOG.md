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
