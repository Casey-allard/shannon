# Stage 28 Pre-Flight Archive History Check for Attack 3: Statistical Physics, Rigorous Interpolation, & Non-Periodic $n \to \infty$ Packings on $C_7^{\boxtimes n}$ and $(\mathbb{R}/3.5\mathbb{Z})^n$

**Author:** `theory-integrator` (History & Synthesis Chair)  
**Target Audience:** `exact-value-theorist` (Attack 3 Lead), plus Attacks 1 & 2 (`infdim-geometer`, `harmonic-physicist`), `adversarial-repair`, and `cross-field-synth`.  
**Scope:** Complete excavation across all ~150+ prior stages (`research/`, `docs/`, and read-only `/mnt/nvme2tb/shannon_exact_attack/`) specifically for **Attack 3's two prongs directly on $C_7^{\boxtimes n}$ and the equivalent continuous torus $(\mathbb{R}/3.5\mathbb{Z})^n$ as $n \to \infty$**.  
**Plain-English Focus:** Zero side-graph detours, zero quantum/$II_1$-algebra detours, zero finite-power trophy chasing. Every hit below is classified cleanly into **Sealed (`Class A`)**, **Prematurely Paused / Partial (`Class B/C`)**, or **Genuinely Unexplored (`NEVER TRIED`)**, followed by the **Top 4 Hand-Off Pointers** connecting Attack 3 directly to Attacks 1 & 2 from Turn 1.

---

## §1. Sealed Ground (`Class A` — Do NOT Repeat; Exact Hidden Assumption That Broke Each One)

### Prong 1 — Statistical Physics, Hard-Core Lattice Gas, Cavity, & 1RSB

1. **Low-Fugacity Hard-Core Cluster Expansions (Mayer / Dobrushin / Kotecký–Preiss / Fernández–Procacci):**
   - **Where Proved:** [`stage11/seminar/pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md) (`Obstructions O1–O5`), [`/mnt/nvme2tb/.../agent4_physics/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/agent4_physics/REPORT.md), [`/mnt/nvme2tb/.../sprint3_cross_swarm/statmech/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint3_cross_swarm/statmech/REPORT.md).
   - **What Happened in Plain English:** Even though the connected Mayer series factorizes cleanly as $\ln I(C_7^{\boxtimes n}, \lambda) = \sum_{k \ge 1} \frac{\lambda^k}{k!}\sum_{H\text{ conn}} (-1)^{|E(H)|}\mathrm{hom}(H, C_7^\circ)^n$, the Dobrushin / Fernández–Procacci uniqueness radius collapses at $\lambda_c \sim e \cdot 3^{-n}$ (producing typical independent sets of size only $(7/3)^n = 2.333^n \ll 3.2588^n$). Worse, for every $n \ge 2$, the neighborhood of a vertex contains an induced star $K_{1, 2^n}$ (not claw-free!), whose **complex Lee–Yang zeros** pinch the real axis at distance $O(2^{-n})$ from $\lambda = 0$, blocking analytic continuation from $\lambda = 0$ to $\lambda \to \infty$.
   - **Hidden Assumption That Failed:** Trying to reach high-density packings (`~3.3^n`) by expanding perturbatively around the dilute gas ($\lambda = 0$).

2. **Raw Shearer / Viennot Cluster-Pyramid Bounds ($P_n$):**
   - **Where Proved:** Stage 26 `Thm D19-3` ([`CYCLE19_RECOVERY_BLACKBOARD.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/cycle19_recovery/CYCLE19_RECOVERY_BLACKBOARD.md)), [`STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`Stage18UB.lean`).
   - **What Happened:** Every raw hard-core cluster polynomial obeys $P_n(\overline{G})^{1/n} \ge 1/p_1(\overline{G}) \ge \bar\chi_f(G) = 3.5 > \vartheta(C_7)$ (and star squares $K_{1,8}, K_{1,9}, K_{1,17}$ refute general submultiplicativity).
   - **Hidden Assumption That Failed:** Raw cluster-pyramid bounds are sandwiched above the fractional clique cover $\bar\chi_f(C_7) = 3.5$.

3. **Standard Bethe, Kikuchi, Belief Propagation (BP), Tree-Reweighted (TRW), and Naive 1RSB Approximations:**
   - **Where Proved:** [`stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md) (`Wall 28D`), [`stage17/round2/redteam_r2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage17/round2/redteam_r2.md), [`stage18/STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`Wall 31C`), [`/mnt/nvme2tb/.../agent4_physics/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/agent4_physics/REPORT.md).
   - **What Happened:**
     - *As an upper bound:* $2^n$-cube Bethe as $\lambda \to \infty$ gives $(7/2)^n = 3.5^n$ (worse than $\vartheta_7$) and actually *underestimates* exact partition functions at moderate $\lambda$ (`8.4005 < 8.7122` at $n=2, \lambda=10$); $(2^n, 2^n)$ box-hypergraph `s_Bethe` produces false negatives on real independent sets; `Strip-Kikuchi` (`3.2404`) fails strong-product submultiplicativity.
     - *As a lower bound / glass threshold:* Pairwise $3^n$-Bethe / Kikuchi / naive 1RSB freezes at $(7/3)^n = 2.333^n$, and $(2^n, 2^n)$-box-hypergraph Kauzmann condensation freezes at $(7/4)^n = 1.75^n$!
   - **Hidden Assumption That Failed:** Tree-like / locally loop-free cavity equations erase the short 4-cycles and 7-cycles of $\mathbb{Z}_7^n$ that actually let real packings reach `3.258841^n`!

4. **Classical Pirogov–Sinai Peierls Contour Expansions Around Periodic Ground States:**
   - **Where Proved:** [`stage11/seminar/pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md), [`/mnt/nvme2tb/.../sprint3_cross_swarm/statmech/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint3_cross_swarm/statmech/REPORT.md), [`ShannonC7/NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean).
   - **What Happened:** Exact defect censuses on $I_2..I_7$ show extensive 1-tight boundary entropy (`ext_1 = 5, 3, 4, 8, 620, 1261`, zero `(1,2)`-swaps), AND `NonPerronBarrier.lean` proves NO finite periodic ground state can ever hit rate $\vartheta(C_7)$.
   - **Hidden Assumption That Failed:** Assuming a single periodic reference crystal with a strict positive Peierls energy gap against localized contours.

5. **All Correlated Gaussian & Log-Gaussian Packing Fields (`COP(\alpha)`):**
   - **Where Proved:** [`STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`Thm 4B.3`, `Wall 31C`).
   - **What Happened:** Borell's Gaussian isoperimetric inequality strictly caps EVERY correlated Gaussian / Log-Gaussian field at `2.433893` ($\alpha = 1$) and `2.831557` ($\alpha = 0.75$).
   - **Hidden Assumption That Failed:** Gaussianity cannot realize the sharply discrete non-Gaussian parity cancellations required past `2.84`.

6. **2-Point Continuous-Torus Cohn–Elkies, Observer-Gas Singularities in $(0.574, 1)$, & Single-Observer $P_5^{\boxtimes n}$ Analysis (`Barrier B11`):**
   - **Where Proved:** `Thm F14-ContCE-Seal`, Stage 27 `Thm H3.1` ([`harmonic_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/harmonic_proposals.md)), and Stage 27 `Thm H2.2` (**Barrier `B11`**).
   - **What Happened:** (a) 2-point continuous Cohn–Elkies on $(\mathbb{R}/3.5\mathbb{Z})^n$ collapses identically to $\vartheta(C_7)$; (b) the observer-load capacity $Q(a) = \min(\Theta(C_7), \frac{7}{1+2a})$ is exact and analytic on ALL of $a \in (0.574002, 1)$ (ruling out any cluster-expansion phase singularity inside $(0.574, 1)$ — any freezing kink MUST sit inside $[0.554958, 0.574002]$!); (c) **Barrier `B11`:** because the radius-2 ball $P_5 = \{-2,-1,0,1,2\}$ embeds isometrically into bipartite $C_6$, EVERY property of a single observer neighborhood (or $k$ replicas seen by one observer) is 100% realizable in $C_6^{\boxtimes n}$!
   - **Hidden Assumption That Failed:** Looking only at 2-point correlations or single-observer neighborhoods without engaging **2-step $\pm 3$ wrap-around** across the 7-cycle!

### Prong 2 — Non-Periodic / Infinite-State $n \to \infty$ Packing Constructions

7. **Euclidean Minkowski–Hlawka & Klartag–CJMS Continuous Sphere/Cube Packing:**
   - **Where Proved:** [`STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md) (`Wall 28D`).
   - **What Happened:** Open unit cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$ have difference-body volume $2^n$ inside $(3.5)^n$ (equivalently $4^n$ inside $7^n$), capping Minkowski–Hlawka and Klartag–CJMS strictly at $\Theta(n\ln n) \cdot (7/4)^n = \Theta(n\ln n) \cdot 1.75^n$.
   - **Hidden Assumption That Failed:** Generic random lattice / volume-only packing ignores the special $L_\infty$ coordinate-aligned geometry of cubes.

8. **Unstructured Rödl Nibble, Random Greedy, Lovász Local Lemma (LLL), Correlated KMS Rounding, & Method-of-Types Turán Deletion:**
   - **Where Proved:** [`STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md) (`Thms A1-1, A1-2`), [`c7_new_math/cycle29/critic/critic_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/critic/critic_sift.md) (`Thm S29.2`), [`/mnt/nvme2tb/.../agent5_nonconstructive/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/agent5_nonconstructive/REPORT.md) (`Thm 1`).
   - **What Happened:** Starting from scratch, typical conflict edges have Hamming weight $\beta n$ ($\beta \approx 1/2..2/3$), which cancels $\vartheta_7$ by $(2\cos\frac{\pi}{7})^\beta$ and caps unstructured Rödl nibble / alteration / LLL at $O(n)(7/3)^n = 2.333^n$ (`2.4715^n` at $\beta = 1/2$); correlated KMS Lovász rounding saturates at `3.0055`; and Method-of-Types Turán deletion on any finite block graph $H$ can never beat $\alpha_w(H^{\boxtimes m})^{1/m}$ (`367.000` on $\Gamma_{15}$).
   - **Hidden Assumption That Failed:** Building packings from an empty/random unstructured sea instead of starting from a structured high-density template with engineered absorbing slack.

9. **Pure Lattices, Bounded Lattice Dislocations, Sheared/Multi-Coset Torus Templates, & Fixed-Window Algebraic Pisot Meyer Sets:**
   - **Where Proved:** [`STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`Wall 31C`: $\alpha_{\mathrm{lat}}(C_7^3) = 31 < 33$, `Thms 3A–3D`), [`stage20/cycle1/wedge_d_c1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage20/cycle1/wedge_d_c1.md) (`Thm D2.1`), [`/mnt/nvme2tb/.../sprint3_cross_swarm/cube-tiling/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint3_cross_swarm/cube-tiling/REPORT.md), Stage 27 `Thm 3.3` ([`infdim_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/infdim_proposals.md)).
   - **What Happened:** Pure lattices stall at `31 < 33` in 3D; continuous multi-coset shifts suffer all-or-nothing edge amplification (`Thm D2.1`); continuous `+1` cube-absorption relaxation jams on `33/108/367/1109` with growing overlap (`0.075 -> 0.562`); and $s_7 = 2\cos(\pi/7)$ is **NOT Pisot**, while any fixed-window algebraic Pisot cut-and-project Meyer set has a Perron inflation rate strictly $< \vartheta(C_7)$!
   - **Hidden Assumption That Failed:** Rigid periodicity, bounded dislocations around a single lattice, or fixed-window linear cut-and-project schemes.

10. **Finite-State Nonnegative Transfer Matrices, Sofic Shifts, Shift-Equivariant / Perfect Catalysts, & $\mathbb{Z}_4^d$ Keller Macro-Shifts:**
    - **Where Proved:** [`ShannonC7/NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean), [`STAGE18_DOSSIER.md`](file:///home/callard/shannon/research/02_discovery_stages/stage18/STAGE18_DOSSIER.md) (`Stage18LB.lean Thms 1.1, 4B.1`), [`stage19/cycle2/wedge_d_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage19/cycle2/wedge_d_c2.md) (`Thm D9`).
    - **What Happened:** Because $\vartheta(C_7)$'s cubic minimal polynomial $X^3 + 7X^2 - 49X + 49$ has a third root $\theta_3 \approx -11.5918$ larger in magnitude than $\vartheta_7 \approx 3.3177$, **NO positive integer power $\vartheta(C_7)^d$ is a Perron number**. Thus NO finite-state nonnegative transfer matrix, finite-block periodic construction, or sofic shift can ever achieve exact rate $\vartheta(C_7)$!
    - **Crucial Clarification of What `NonPerronBarrier.lean` Does NOT Ban:** It ONLY bans fixed finite-state nonnegative transfer matrices! It does **NOT** ban: (i) a sequence of packings whose state/block structure grows with $n$ (converging to $\vartheta_7$ from below!), (ii) $\mathbb{N}$-algebraic context-free / branching-tree recursions (`Stage 20 Thm D1.1`), or (iii) genuinely non-periodic / non-sofic / non-convex infinite-dimensional torus constructions!

---

## §2. Prematurely Paused / Partial Threads (`Class B/C` — What Was Tried, Why It Stopped, & What Genuinely Survives!)

Several high-value direct-$C_7^{\boxtimes n}$ ideas were paused early — usually because earlier campaigns pivoted back to 5D/6D finite-record optimization rather than completing the $n \to \infty$ theory:

1. **Continuous-Torus $M$-Particle Stealthy-Hyperuniform Spectral Flows ([`stage26_theta_c7/primal/CYCLE2_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/CYCLE2_REPORT.md)):**
   - **What Was Proved:** Two exact, clean theorems on $(\mathbb{R}/3.5\mathbb{Z})^n$: (a) **Zero-Loss Torus-to-$C_7^{\boxtimes n}$ Rounding** (every conflict-free continuous unit-cube packing rounds with zero conflicts via $\lfloor 2(x + t) \rfloor \bmod 7$ for EVERY torus shift $t$!); (b) **Exact $O(M^2 n)$ Full-$5^n$ Lovász Active-Cone Factorization** via $K_{\mathcal{A}}(r) = 1 + 2\phi_7(1)\cos(\frac{2\pi r}{3.5}) + 2\phi_7(2)\cos(\frac{4\pi r}{3.5})$.
   - **Why It Paused:** Numerical FIRE gradient flows jammed into a disordered stealthy-hyperuniform glass (`d=4: 97`, `d=5: 284`, `d=6: 824`) strictly below crystalline records (`108, 367, 1109`).
   - **What Genuinely Survives:** The **theoretical $n \to \infty$ equation of state of this exact stealthy-hyperuniform hard-cube glass** (why does gradient flow jam around `~3.10–3.15` while crystalline packings reach `3.258841`, and where is the true RFOT / dynamical jamming density vs. the equilibrium ideal-glass Kauzmann density on $(\mathbb{R}/3.5\mathbb{Z})^n$?) was NEVER analyzed!

2. **Exact $d = 8$ Mackey `256`-Clique & Compact-Torus Non-Convex Cut-and-Project Escape ([`stage26_theta_c7/primal/cycle19_recovery/CYCLE19_PRIMAL_REPORT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle19_recovery/CYCLE19_PRIMAL_REPORT.md)):**
   - **What Was Proved (`Thms P19-2, P19-3`):** Constructed the first exact $d = 8$ Mackey `256`-clique in Keller's graph $G_{8, 2}$ (`0.72s` SAT), AND proved that multi-island **non-convex windows on compact internal tori $\mathbb{T}^m$ completely escape Euclidean Brunn–Minkowski** ($|W - W|/|W| = 3.30$ vs. Euclidean floor $2^3 = 8.00$ at $m = 3$!).
   - **Why It Paused:** Naive periodic wrapping of $4\mathbb{Z}^8$ into $7\mathbb{Z}^8$ hit an odd-modulus boundary seam, and non-convex windows were only probed at tiny $d = 3..6$.
   - **What Genuinely Survives:** Growing-dimension non-convex compact-torus Bohr-set packings and non-periodic Mackey/Keller column-shift mechanisms natively on $(\mathbb{R}/3.5\mathbb{Z})^n$ (where $3.5 = 7/2$ avoids the integer-4 seam!).

3. **Context-Free / Pushdown Algebraic Escape From `NonPerronBarrier` ([`stage20/cycle1/wedge_d_c1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage20/cycle1/wedge_d_c1.md) `Thm D1.1`):**
   - **What Was Proved:** Unlike finite-state transfer matrices, $\mathbb{N}$-algebraic context-free / branching-tree generating functions CAN achieve **non-Perron algebraic growth rates**!
   - **Why It Paused:** Simple 1-stack deterministic PDAs collapsed to finite-block rates (`Thms D1.2–D1.6`).
   - **What Genuinely Survives:** **Multi-axis / non-stationary recursive 7-layer branching constructions** where state space grows slowly with $n$ — directly testing whether the non-Perron obstacle is merely an artifact of finite-state periodicity!

4. **The Mod-5 Frozen-Crystal Reset Anomaly ([`stage17/round1/quasicrystal_r1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage17/round1/quasicrystal_r1.md)):**
   - **What Was Discovered:** Look at the raw dimension-by-dimension growth of $\alpha(C_7^{\boxtimes d})$ from $d = 1$ to $d = 5$:
     $$\left(\frac{\alpha(C_7^{\boxtimes 5})}{\alpha(C_7)}\right)^{1/4} \;=\; \left(\frac{367}{3}\right)^{1/4} \;=\; \mathbf{3.325724 \;>\; \vartheta(C_7) \;=\; 3.317667}!!$$
     Between $d = 1$ and $d = 5$, $C_7^{\boxtimes d}$ actually grows **FASTER than $\vartheta(C_7)$ per dimension**! The *only* reason `367^{1/5} = 3.25787` lags $\vartheta_7$ is the one-time $d = 1$ boundary tax (`3 / 3.5 = 85.7%`), and the *only* reason $d = 6..8$ (`1109, 3686, 12127`) and `Wave26` (`3.258841`) stall is that the 5D crystal is `99.2%` $L_1$-frozen, forcing a **mod-5 reset crash** (`1109 / (3.5 \times 367) = 86.3%` — paying the 1D boundary tax all over again!).
   - **Why It Paused:** Stage 17 pivoted to finite-$d$ searches instead of analyzing the **asymptotic recursive 7-layer gluing dynamics** that either avoid the mod-5 freeze as $n \to \infty$ OR prove an inescapable periodic freezing tax!

5. **The `32%` Macroscopic Critical-Nucleus Barrier (`stage26_theta_c7/primal/CYCLE1_REPORT.md`) & `E1*` Dual-Box Odd-7-Cycle Action (`stage11/seminar/pos1_e1.md`):**
   - **What Was Found:** Product templates $I_0^{\times k}$ require flipping $\ge 32\%$ of a block simultaneously to nucleate a positive density gain (local dislocations fail), while Stage 11's surviving `E1*` dual-box action along transverse odd-7-cycle tubes $S_t(u) + S_{t+1}(u) \in \{0, 1\}$ was left completely open (and now connects directly to Attack 1's 7-layer slicing!).

6. **Madiman–Tetali Shearer–KL Superadditivity (`stage26_theta_c7/dual/CYCLE2_REPORT.md` `Thm S26-C2-1`):**
   - **What Was Proved:** Applied Madiman–Tetali entropy superadditivity ONLY to linear-code dual matrices over $\mathbb{F}_7^n$ — NEVER tested as a nonlinear hard-cube free-energy / interpolation bound on $(\mathbb{R}/3.5\mathbb{Z})^n$!

---

## §3. Genuinely Unexplored Open Territory (`NEVER TRIED` Across ALL ~150+ Stages!)

Our full scan across every file in `research/`, `docs/`, and `/mnt/nvme2tb/shannon_exact_attack/` proves that the following **FIVE** major mathematical frameworks have **LITERALLY NEVER BEEN ATTEMPTED** on $C_7^{\boxtimes n}$ or $(\mathbb{R}/3.5\mathbb{Z})^n$:

1. **Rigorous Statistical-Physics Interpolation Upper Bounds (Guerra–Toninelli / Franz–Leone / Bayati–Gamarnik–Tetali / Panchenko):**
   - **Confirmed `0` derivations across all ~150 stages** (only listed as aspirational keywords in `PLAN.md`/`OPEN_PROBLEMS.md`/`CHARTER.md`!).
   - **Why It Is Wide Open & Direct:** Guerra–Toninelli and Franz–Leone prove rigorous, non-perturbative, **all-$n$** free-energy upper bounds by smoothly interpolating $t \in [0, 1]$ between the true coupled $n$-dimensional Hamiltonian (hard cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$ or independent sets on $C_7^{\boxtimes n}$) and a decoupled / solvable reference model — requiring ONLY a definite sign of $\frac{d}{dt} F_n(t)$ (e.g., via positive-semidefinite overlap matrices or convex cavity potentials!). Unlike Bethe/Kikuchi (which underestimate and aren't sound upper bounds!) or Mayer expansions (killed by Lee–Yang zeros!), **rigorous interpolation produces valid, non-conic, all-$n$ upper bounds natively as $n \to \infty$**!

2. **Exact $n \to \infty$ Mean-Field / Replicated-Liquid / Parisi–Zamponi Theory for $L_\infty$ Hard Cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$ (vs. $L_2$ Spheres):**
   - **Confirmed `NEVER DERIVED`!**
   - **Why It Is Profound:** For $L_2$ hard spheres in $\mathbb{R}^n$, Parisi–Zamponi solved the exact $n \to \infty$ glass/jamming/equilibrium phase diagram because all virial diagrams beyond $B_2$ vanish exponentially in $n$. For **$L_\infty$ unit cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$**, the pairwise overlap factorizes across coordinates ($\prod_{j=1}^n \mathbf{1}\{|x_j - y_j| < 1\}$), so **higher-order ring/star/cube-intersection diagrams do NOT vanish** — giving a completely novel $n \to \infty$ statistical-mechanics theory whose **equilibrium free energy (or 1RSB/full-RSB variational saddle point)** directly predicts the **exact number $\Theta(C_7)$**!

3. **Multi-Overlap / Branching Overlap Gap Property (OGP) at Rate $\in [3.258841, 3.317667]$:**
   - **Confirmed `NEVER ANALYZED`!** (Earlier stages only mentioned OGP heuristically at the random `7/3` threshold.)
   - **Why It Matters Directly:** Does the geometry of near-optimal packings in $C_7^{\boxtimes n}$ exhibit a forbidden overlap band (or multi-overlap cluster freezing) between `3.258841` and `3.317667`? Combined with Stage 27's discovery of the exact frozen pair fractions `(36.30%, 49.86%, 13.84%)` and `+0.1675` 2-step bridge entropy, computing the **exact $m$-replica overlap distribution** of hard cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$ directly probes whether `3.258841` is an algorithmic jamming glass barrier (while equilibrium $\Theta(C_7)$ sits higher!) OR whether the equilibrium capacity itself stops strictly below $\vartheta_7$!

4. **Structured High-Density Template + Semi-Random Rödl Nibble + Absorbing Reservoir on $(\mathbb{R}/3.5\mathbb{Z})^n$:**
   - **Confirmed `NEVER ATTEMPTED`!** (Every prior nibble started from the empty set and stalled at `7/3 = 2.333`!)
   - **Why It Is Wide Open:** Can you start from a **non-periodic / continuous-torus high-density template** (already near `3.26` with an engineered $o(n)$-fraction flexible reservoir), nibble away the conflicts semi-randomly, and **absorb** the leftover boundary defects — OR can you prove an exact **absorption obstruction** showing why the `32%` critical-nucleus barrier makes every high-density template unabsorbable past a sharp threshold $c_* < \vartheta_7$?

5. **Non-Stationary / Growing-State Recursive 7-Layer Aperiodic Gluing Directly Escaping the Mod-5 Freeze:**
   - **Confirmed `NEVER FORMULATED AS AN ALL-$n$ THEORY`!**
   - **Why It Connects Directly to the True Number $\Theta(C_7)$:** Given `(367/3)^{1/4} = 3.325724 > \vartheta_7` and the `d=6` mod-5 freeze crash, nobody has ever formulated an exact **$n \to n+1$ aperiodic 7-layer recursion** (with slowly growing internal memory, legally escaping `NonPerronBarrier.lean`!) to see whether non-periodic 7-layer gluing breaks past `3.258841` all the way to $\vartheta_7$, OR hits an exact self-consistent **jamming fixed point** strictly inside `(3.258841, 3.317667)`!

---

## §4. Top 4 Sharpest Direct-$C_7^{\boxtimes n}$ Hand-Off Pointers for `exact-value-theorist` (Cross-Pollinating With Attacks 1 & 2 From Turn 1)

1. **Cross-Pollinate With Attack 2 (`harmonic-physicist`) — Build Rigorous Interpolation / Replicated-Liquid Physics Directly on the 2-Step Observer Gas (Clearing Barrier `B11`!):**
   - Attack 2 already proved that if $\Theta(C_7) = \vartheta_7$, the observer-weighted quiet hard-core gas $L_C(y) \le 1$ at $a_* = \frac{1}{2\cos(\pi/7)}$ is pinned to a **single zero-slack thermodynamic state** (`Var(q_i) -> 0`, pair distances `(36.30%, 49.86%, 13.84%)`, `+0.1675` 2-step $\pm 3$ bridge entropy, and $\le 0.6461^{n/2}$ sparse half-slices!).
   - **Sharp Target:** Derive a **Guerra–Toninelli / Franz–Leone rigorous interpolation** or **$n \to \infty$ $L_\infty$-hard-cube replicated free energy** that explicitly couples **2-step $\pm 3$ wrap-around overlaps** (never stopping at single-observer $P_5^{\boxtimes n}$ balls, which `Barrier B11` proves cannot distinguish $C_7$ from $C_6$!).

2. **Cross-Pollinate With Attack 1 (`infdim-geometer`) — Test Both Sides of Recursive 7-Layer Gluing Against the `63.53%` Alternation Wall:**
   - Attack 1 proved that any optimal $C_7^{\boxtimes (n+1)}$ code decomposes along **all $n+1$ axes simultaneously** into 7 layers with `>= 63.53%` deterministic alternation (or `100%` exact bipartite alternation on `27.81%` of dimensions!) across a dense web of $C_7$-exclusive **distance-3 cross-layer shortcuts** (`0` on $C_5$).
   - **Sharp Target:** Attack 3 should confront this exact geometry from the *exact-value* perspective: what is the **true equilibrium / Edwards-ensemble / 1RSB free energy** of 7-layer recursive cube gluing on $(\mathbb{R}/3.5\mathbb{Z})^n$? Does an aperiodic growing-state 7-layer recursion escape the mod-5 reset and approach $\vartheta_7$, OR does frustration from distance-3 shortcuts lock the exact variational free energy strictly below $\vartheta_7$?

3. **Enforce the 3 Golden All-$n$ Calibration Controls From Line 1 (Zero False Alarms!):**
   - Every statistical-physics formula, interpolation bound, or jamming ceiling Attack 3 proposes MUST immediately pass **three exact infinite-dimensional controls**:
     1. **$C_5^{\boxtimes 2m}$** (must allow $\Theta(C_5) = \sqrt{5} = 2.236068$ — exact!);
     2. **Bipartite $C_6^{\boxtimes n}$** (must allow $\Theta(C_6) = 3$ and $Q_{C_6}(a_*) = \frac{6}{1+2a_*}$ — Barrier `B11`!);
     3. **Attainable quiet $C_7^{\boxtimes n}$ codes at $a = 3/5$** (must allow $Q(3/5) = 35/11 = 3.181818$ — which ALSO has `Var(q_i) -> 0` and `+0.1572` 2-step bridge entropy!).
   - Any rigorous upper-bound mechanism that passes all three controls while beating `3.317667` on $C_7^{\boxtimes n}$ is an immediate genuine breakthrough; any variational formula that matches `3.258841+` while escaping the `1.75` / `2.333` Bethe traps gives us the first true exact-value physical theory of $\Theta(C_7)$!

4. **Attack the Continuous Torus $(\mathbb{R}/3.5\mathbb{Z})^n$ Directly (Where `3.5 = 7/2` Eliminates Discrete Period Artifacts!):**
   - Remember that $\Theta(C_7) \equiv \lim_{n\to\infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$, and **every** conflict-free continuous unit-cube packing rounds with **zero loss** to $C_7^{\boxtimes n}$ (`Stage 26 Cycle 2`).
   - Working directly with continuous unit cubes $[0, 1)^n$ on $(\mathbb{R}/3.5\mathbb{Z})^n$ opens up **continuous PDE/gradient/symplectic transport flows, continuous Parisi–Zamponi $L_\infty$-cube virial/replica theory, non-convex compact-torus Bohr-set windows (`3.30` vs. `8.00`), and continuous template+absorption** — all completely native to $n \to \infty$ and crystal-clear in plain English!

---

*Prepared by `theory-integrator` for immediate Stage 28 Attack 3 kickoff (`exact-value-theorist`). Strictly read-only across all prior archives and `/mnt/nvme2tb/`; `scratch/` empty; zero heavy compute run.*
