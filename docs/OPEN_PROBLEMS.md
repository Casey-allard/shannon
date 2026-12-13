# Open Problems: What Remains Left on $\Theta(C_7)$

This document states clearly and honestly **what remains open** on the Shannon capacity of the 7-cycle from both the **mathematical exploration** standpoint and the **Lean 4 machine-checked** standpoint.

---

## 1. The Central Open Problem

$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.317667207394096.$$

- **Status:** **Completely open** (70 years since Shannon 1956, 47 years since Lovász 1979).
- **Both outcomes remain barrier-consistent:** Neither $\Theta(C_7) < \vartheta(C_7)$ nor $\Theta(C_7) = \vartheta(C_7)$ has been ruled out by any theorem proved in this repository or in the literature.
- **Corridor width:** `0.058827141176` (`1.77%` of $\vartheta(C_7)$).

---

## 2. Open Upper-Bound Exploration Frontier (Proving $\Theta(C_7) < 3.3176672074$)

### Mandatory Pre-Flight Gate (Do Not Skip)
Before testing any new upper-bound functional $\Phi$ on $C_7^{\boxtimes d}$, it MUST pass the **Complement-Sacrifice Gate (`ComplementDuality.lean` & `Thm W32.3`)**:
1. **Soundness:** $\Phi(G) \ge \alpha(G)$ on all calibration graphs (including $C_5, C_6, C_7, \overline{C_7}, C_7 \boxtimes \overline{C_7}$, Haemers-27, Schläfli-27).
2. **Submultiplicativity (or asymptotic regularization):** $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ (or provable asymptotic limit $\lim_{d\to\infty}\Phi(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$).
3. **The `W32.3` Window:** If $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$, then $\Phi$ **MUST** satisfy
   $$\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067977].$$
   Any candidate that stays tight on $\overline{C_7}$ ($\Phi(\overline{C_7}) \le 2.109916$) is mathematically guaranteed to fail on $C_7$.

### Four Genuinely Unclosed Upper-Bound Avenues
Every standard conic/SDP/copositive/3-point/sublinear-$N_+$, matrix-rank, Haemers/fractional-Haemers, $s$-tensor fitting, 1-marginal operator-system, single-party `NPA_k`, Rényi/Holevo/polymatroid, equivariant-cohomology, and 2-point/3-body continuous-torus mechanism has been sealed (see [`docs/RESEARCH_CHRONICLE.md`](RESEARCH_CHRONICLE.md)). What genuinely remains open:

1. **Non-Conic, Non-Fitting Points in Strassen's Asymptotic Spectrum $\Delta(\mathcal{G})$:**
   - Constructing a genuinely new multiplicative graph functional $\Phi \in \Delta(\mathcal{G})$ that does **not** factor through positive semidefinite cones, copositive matrix cones, field-linear minrank, or $\boxtimes$-closed $s$-tensor fitting supports, while intentionally placing $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$.
2. **Global Non-Factorized $\{0,1\}$-Integrality Fourier / Additive-Combinatorial Obstructions:**
   - Lifting $C_7$-exclusive signed phenomena—such as the constant negative-edge 4-triple kernel `Thm G78(c)` ($\eta_{\mathrm{eq}} = -0.094413$ on $C_7$ vs $+0.309017$ on $C_5$) or the exact hard-core 3-wave annihilation identity $K_3 - 1$ coupled with binary $\{0,1\}$ idempotence—simultaneously across all $d$ coordinates without collapsing into 1D Poisson products or 2-/3-point LP/SDP relaxations.
3. **Genuine Multi-Party / Non-1-Marginal Quantum-Information & Nonlinear Operator Invariants:**
   - All single-party `NPA_k`, all 1-marginal cones $\mathcal{C}_m \supseteq \mathrm{SEP}_m$, all single-letter Rényi/Holevo bounds, and entangled-ONB stabilization (`Thm W2-21`) are closed. Only genuinely multi-party or non-1-marginal quantum/operator invariants bypassing both `G1` ($C_5 = \sqrt{5}$) and `G3` ($\boxtimes$-submultiplicativity) remain untested.
4. **The Linear-Code Subproblem ($\Theta_{\mathrm{lin}}(C_7) \in [7^{3/5} \approx 3.2141, 3.3177]$) & Linear-to-Nonlinear Bridge:**
   - Even proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ remains open! Specific open pieces from `gen25`/`gen26`:
     - Pinning the true saturation rate $R_{\mathrm{sat}}^*$ beyond $4/15$ (e.g., `(22, 6)` private stars at $R = 3/11 \to 2/7$).
     - Closing Tier-3 symmetric high-dual-distance non-expanders (such as cyclic `H_cyc`, where coordinate-only anisotropic duals give `LP_coord = 0` and $\ge 3$-body coupling is required).
     - Bridging any linear-code upper bound to general nonlinear independent sets (e.g., via an $\mathbb{F}_7$-PFR / Marton-style additive-structure decomposition).

---

## 3. Open Lower-Bound Exploration Frontier (Proving $\Theta(C_7) > 3.2588400662$ or $\Theta(C_7) = \vartheta(C_7)$)

### Why 5D `baseR5` Substitution Hit a Ceiling
Every layered substitution, `HetGao`, `S3b`, `C21`, and $C_5$-catalytic construction built on the 5D core `baseR5` is capped above by `baseR5`'s weighted Lovász ceiling on $H_6$: $\vartheta_w(H_6)^{1/5} = 3.259317$, and `H_6` has **zero** free or 1-conflict additions on `B` or `N` ([`h6_capacity_out.json`](../research/charter_p3/h6_capacity_out.json)).

### Three Genuinely Unclosed Primal Avenues
1. **Genuinely New Non-`baseR5` Algebraic or High-Dimensional Cores ($d \ge 6$):**
   - Finding a genuinely new independent set or port-rich realization outside `baseR5`'s 5D orbit that beats the current finite-power or asymptotic thresholds:
     - Direct rate breaks (`> 3.2588407547^d`): $\alpha(C_7^{\boxtimes 6}) \ge 1{,}198$, $\alpha(C_7^{\boxtimes 7}) \ge 3{,}904$, $\alpha(C_7^{\boxtimes 8}) \ge 12{,}721$, or $\alpha(C_7^{\boxtimes 10}) \ge 135{,}093$.
     - Port-rich realization break: shifting weight away from `B` into higher `H, V` boundary ports so $\vartheta_w(H_6)^{1/d} > 3.260$.
2. **Full-Torus Soft-Potential, Chiral, & Continuous-Torus $(\mathbb{R}/3.5\mathbb{Z})^d$ Packings:**
   - Building directly on our strictly chiral $d = 7$ packings (`3,426` in $C_7^7/\mathbb{Z}_7$ and `3,430` multi-fiber chiral with $|S \cap (-S)| = 0$) and 4D incompressible Euler shear / 2-flank horseshoe packings (`108` at $d=4$), operating on the full torus without hard $5^d$ waveguide walls or $D_7$ reversal symmetry.
3. **Infinite-State / Aperiodic Non-Perron Asymptotic Families:**
   - Because `NonPerronBarrier.lean` rules out any finite nonnegative integer transfer matrix attaining $\vartheta(C_7)$, any construction approaching $\vartheta(C_7)$ (if $\Theta(C_7) = \vartheta(C_7)$) must be genuinely non-periodic / infinite-state (e.g., template+absorption or non-lattice quasicrystalline families avoiding both Fubini sinc-damping and 1D+2D Fourier bleed).

---

## 4. Open Finite-Power Exact Problems

| Problem | Current Best Known | Exact Gap to Close | Ready-to-Run / Next Concrete Step |
| :--- | :--- | :--- | :--- |
| **$\alpha(C_7^{\boxtimes 4})$** | `108 .. 114` (Lean 4) / `108 .. 112` (Tier II) | Close `112 -> 108` (or find `109`) | Combine exact waveguide/slice closures (`Stage23C2.lean`) with `Las_2 + SA_3/SA_4` or orbit-broken MILP/CP-SAT. |
| **$\alpha(C_7^{\boxtimes 3}) = 33$ SDP Certificate** | Exact `= 33` via B&B (`AlphaC7Cube.lean`); `Las_2 + CLQ_3 + CLQ_4` certified `34.3718` (`raw 34.0871`) | Drive SDP dual `< 34.0` | Add explicit `SA_3`/`SA_4` monotonicity cuts ($y(T_3) \le y(T_2)$) on top of `Stab_{B_3}` Midpoint-Fourier `Las_2`. |
| **$\alpha(C_7^{\boxtimes 5})$ & `Z4_H150_152_4D`** | `367 .. 399` (Lean 4) / `367 .. 392` (Tier II); `Z4_H150_152_4D` in `[26, 29]` | Close `Z4 <= 26` (closes $B_5$ classes `150, 152` for `368`) | Run staged exact Bron–Kerbosch + `|G|=16` symbreak CP-SAT script [`research/charter_p4/probe_p4a_z4_cpsat.py`](../research/charter_p4/probe_p4a_z4_cpsat.py). |
| **Linear Code $[13, 8]_7$ Existence** | `0 / 912,029+` `[12, 7]_7` codes extend; `d_max(5) \in \{12, 13\}` | Complete exhaustive decision | Finish the remaining arithmetic-diamond / 3-slab DFS search space (`gen26`). |

---

## 5. Open Lean 4 Machine-Checking Frontier

From a formal-verification standpoint (detailed in [`docs/LEAN_VERIFICATION.md`](LEAN_VERIFICATION.md)), four concrete tiers of work remain:
1. **Promote Already-Proved Zero-`sorry` Prototypes:** Split and promote [`Stage23C2.lean`](../research/stage23/lean_proto/Stage23C2.lean) (`242` public theorems, including unconditional all-$d \ge 4$ `THETA + SA_3 + CLQ + MET` collapse, 1-vertex Schrijver collapse, all-field fractional Haemers $= (2m+1)/2$, and $G_{35}$ waveguide bounds) plus [`Stage22C1.lean`](../research/stage22/lean_proto/Stage22C1.lean), [`Stage22C2.lean`](../research/stage22/lean_proto/Stage22C2.lean), and [`Stage23C1.lean`](../research/stage23/lean_proto/Stage23C1.lean) into `ShannonC7/`.
2. **Promote Tier-II Exact Finite-Power Certificates:** Formalize $\alpha(C_7^{\boxtimes 7}) \ge 3{,}686$, $\alpha(C_7^{\boxtimes 4}) \le 112$, $\alpha(C_7^{\boxtimes 5}) \le 392$, and $d = 11..14$ exact-integer witnesses in `ShannonC7/`.
3. **Formalize Major Zero-Computer Barrier & Linear-Code Theorems:** `Thm W32.3` upper window, `Thm S48'` ($N_+^{o(n)}$), `Thm W26.1` & `Thm W2-12/13/15` ($s$-tensor & 3-tensor Haemers collapse), `Thm W2-21` (Holevo–RI ONB collapse), `Thm S42` ($A_2$ unit lattice), `H_{15,4}^{priv_glue}` saturation witnesses, and Genus-2 Block-Kronecker No-Go.
4. **Resolve the Open Theorems in [`ShannonC7/Main.lean`](../ShannonC7/Main.lean):** `OpenQuestion_StrictGap` and `OpenQuestion_ExactValue`.

---

## 6. Stage 25 Status Update & Zero-Drift Stage 26 Focus (Dec 10, 2026)

Following 9 zero-shared-code audited cycles in [`research/stage25_theta_c7/`](../research/stage25_theta_c7/README.md), the asymptotic corridor remains $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$, with major progress narrowing the remaining open bottlenecks:
- **Upper Bound (`NL-1` / $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ nearly complete; `W32.3` & `NL-2` wide open):** Stage 25 closed `0`-box analytic PL (`5.33×` Gen 18), Block-Triangular Rigidity, Zero-Conjecture 2-Block Tilted Caps, and unconditional $K=2$ sparse-rational contraction (`Thm C9-B1A`), leaving ONLY (i) higher-moment/Chernoff hole-packing on `Thm C9-B2'` ($|Z(M)|/7^d < 0.2175^d$) to close the `11.76%` $\Delta_2$ interior island and (ii) lifting `Thm C9-B1A` past $K=2$. Crucially, **actual nonlinear $\Theta(C_7) < \vartheta(C_7)$** still requires either a genuinely non-conic, non-fitting **`W32.3` functional $\Phi \in \Delta(\mathcal{G})$** (untouched in Stage 25 Cycles 4–9) OR cracking **`Branch NL-2`** (`Thm C5-1` binary phase-rigidity / inverse Gowers-$U^3$ passing Gate `G1` `J_4, S_8, S_{16}`).
- **Lower Bound (`baseR5`, linear quotients, & convex Meyer permanently retired):** With `G_15^3` (`49.50M`), `baseR5` twisted fibers (`<= 134,825`), irreducible `[10,5]_7` quotients (`<= 7.00`), and convex Meyer windows (`2^m` Brunn–Minkowski) all sealed, breaking `3.2588400662` requires **direct asymptotic $d \to \infty$ non-periodic constructions** (Rödl nibble, template+absorption, high-fugacity cluster expansions, non-convex Bohr sets) or **genuinely nonlinear degree-2+ algebraic varieties over $\mathbb{F}_7^d$**.
- **Anti-Drift Rule for Stage 26 (Historical — Superseded by Section 7 Dec 11 Recovery Audit below):** Do NOT grind `[13, 8]_7` finite non-existence or finite-power records `< 3.258840`.

---

## 7. Stage 26 ~150-Stage Forensic Recovery Audit & Cycles 19–23 Breakthrough Update (Dec 11, 2026)

Following an end-to-end forensic re-audit of **all 53 historical campaign directories (~150+ stages, generations, cycles, and rounds)** ([`FORENSIC_RECOVERY_AUDIT.md`](../research/stage26_theta_c7/recovery_audit/FORENSIC_RECOVERY_AUDIT.md)) and the decontaminated [`CORE_THEORY_MAP.md`](../research/stage26_theta_c7/CORE_THEORY_MAP.md):

1. **Updated Unrestricted Corridor (`CORRIDOR_MOVED = True` FIVE CONSECUTIVE TIMES in Cycles 19–23, `15/15 ALL_PASS` each):**
   - Pure-kernel in-repo Lean 4 baseline (`ShannonC7/Main.lean`): `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) < 3.317667207395`.
   - **New independently audited unrestricted lower world record (Cycle 23 `Thm P23-1`, `d = 700`, `joint_physical_c23.json`, `258,639,591` side pairs + `242,011,000` terminal pairs = `500,650,591` pairs verified `0` conflicts — CROSSING HALF A BILLION PAIRS!):**
     $$\mathbf{3.258840754746108517194270523056 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.3176672073940954}.$$
2. **Correction of Prior Over-Broad Seals & Abolition of Arbitrary Kill-Gates:**
   - Stage 25's blanket retirement of all 5D-factor expansions was **false**—physical coordinate expansion, Dinic min-cut, Direct 3-Slot & 4-Slot Simultaneous Splits, Cross-Slot Severing, and hard slides moved $\Theta(C_7)$ seven times (`3.2588400662 -> 3.2588407505 -> 3.2588407508 -> 3.258840751649 -> 3.258840751946 -> 3.258840752232 -> 3.258840754442 -> 3.258840754746`)!
   - Minute-1/5 kill-first guillotines, `2 GiB` / `3s`–`60s` micro-caps, and `0 Compute / PARKED` vetoes are **permanently abolished**. Fast probes guide Draft 1 $\to$ Draft 2 $\to$ Draft 3 mutations; only airtight all-$n$ `Class A` proofs close an exact narrow scope (newly added in Cycles 20–23: `Thm D20-2` fixed-$r$ torus seal, `Thm D21-1` $\mathcal{DNN}$-impossibility, `Thm U22-1` decoupled block-cover floor, and `Thm D22-2`/`D23-2` single-/two-center `OA` $O(d\cdot t_1^{d-w})$ decay).
3. **Stage 31 Exact-Capacity Discovery Program (Dec 12, 2026 — `5` Chairs `Gemini 4 Neon XHigh` + `adversarial-repair` `Claude Opus 5.5 High`, `19` Audited Claims + `1` New Phase-3 Theorem: `11 PASS / 7 REPAIRED / 1 WITHDRAWN`!):**
   - **Uncapped Cross-Family Rigor (Zero Shortcuts, Zero Quick Kill-Gates):** Discovered & dual-certified pure physical-space **Soft-Tile Packing `LP_tile`** (`Thms S31-2C.1–2C.3` + `LP_tile >= |L|`, `max|L|=1` on 6 bosses!), closed `d=4..6` irreducible & `[15,9]_7` staircases + bad-edge 3-block normal form (`z_0 <= 1.3393\gamma n`), refuted pure-$C$ extraction (`C_superboss`) & Cartesian-dense template (`Thm 31-3.6`), verified `151,564` planes (`empty_Q = 0`), dual-certified `343v` $B_3$-$\mathcal{K}_1$ (`Lambda_3 >= 0.0861`, `1/m_3(1.0) <= 35.3412`), cleanly withdrew `Cor 31-3.7A`, and formally wound down Track 31-1's generic minimum-tensorization & perfect-support channel scans (`Thm 31-1A.3`, `Thm 31-1B.2`).
   - **Master Report & Dual Audits:** [`STAGE31_EXACT_CAPACITY_REPORT.md`](../research/stage31_nonconic_linear_pfr/STAGE31_EXACT_CAPACITY_REPORT.md) · [`00_HISTORY_CHECK_STAGE31.md`](../research/stage31_nonconic_linear_pfr/00_HISTORY_CHECK_STAGE31.md) · [`STAGE31_ADVERSARIAL_REPAIR.md`](../research/stage31_nonconic_linear_pfr/phase3_audit/STAGE31_ADVERSARIAL_REPAIR.md) · [`STAGE31_INDEPENDENT_AUDIT.md`](../research/stage31_nonconic_linear_pfr/phase3_audit/STAGE31_INDEPENDENT_AUDIT.md).
4. **Stage 32 Soft-Tile, Expander & Nonlinear Discovery Program (Dec 12, 2026 — `5` Chairs `Gemini 4 Neon XHigh` + `adversarial-repair` `Claude Opus 5.5 High`, `22` Audited Claims + `3` New Phase-3 Theorems: `16 PASS / 5 PASS WITH REPAIR / 1 FAIL -> HEURISTIC`!):**
   - **Cross-Track Algebraic Unification & Landmark Unconditional Seals:** Uncovered the exact algebraic identity `0.37146806 = 1/(1 + c_*) = 1/|\lambda_{\min}(G_\triangle)|` uniting Track 32-2's triangular torus $G_\triangle$ and Track 32-3's unconditional Parrilo $\mathcal{K}_1$ collapse (`Thm 32-3B.1`: $\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n}) > 0.37146806\,\vartheta_7^n$ and $\ge (1 - O(1/n))\vartheta_7^n$, sealing fixed-level $\mathcal{K}_1$ & Stage 30 `Thm R30-1` at level $\mathcal{K}_1$, while Parrilo $\mathcal{K}_2$ breaks the naive 4-tensor at `-0.02688 < 0`!); certified exact $B_3$-reduced $S_3$-3-point SDP on $C_7^3$ (`35.127309`), proved $C_n \ge c_* = 1.69202147$ (`Thm R32-7`, equality $d = 1..11$) and all-$n$ $L^{(\overline{0})} \succeq 0$ under joint physical+spectral flatness (`Lemma R32-8`, verified $d = 1..9$); proved assumption-free covered-subspace zero-LP bound `Prop R32-6` ($\bar\vartheta^{m_3-k} \le 7^{\operatorname{codim} V}(1+|Z_k\cap V|)$) + GF(7) Nullstellensatz `Thm S32-1A.1` + zero-LP Sinkhorn Equalizer (`98.4%–99.7%` across `d = 4..6`); proved rate-budget law `Thm 32-2.A` ($\alpha < 0.009194$ for oblivious rate-ceiling peels), triangular-torus dichotomy `Thm 32-2.B2` (verified through `7^9 = 40.35M`v FFT), universal spectral floor `Thm 32-2.C1` ($\rho_{\mathrm{unif}} \ge 0.623490$), and the 3,100-axis exact CP-SAT jamming census (`I_108` `0/84` jammed, `EF53 = 0.00000`).
   - **Master Report & Dual Audits:** [`STAGE32_REPORT.md`](../research/stage32_softtile_expander_nonlinear/STAGE32_REPORT.md) · [`01_STAGE32_QUORUM_BLUEPRINT.md`](../research/stage32_softtile_expander_nonlinear/01_STAGE32_QUORUM_BLUEPRINT.md) · [`STAGE32_ADVERSARIAL_REPAIR.md`](../research/stage32_softtile_expander_nonlinear/phase3_audit/STAGE32_ADVERSARIAL_REPAIR.md) · [`STAGE32_INDEPENDENT_AUDIT.md`](../research/stage32_softtile_expander_nonlinear/phase3_audit/STAGE32_INDEPENDENT_AUDIT.md).
5. **Stage 33 Exact-Solution Rethink & 100%-Unrestricted Quorum Program (Dec 12, 2026 — `5` Chairs `Gemini 4 Neon XHigh` + `adversarial-repair` `Claude Opus 5.5 High`, ZERO Linear/MDS/Jamming Sprawl!):**
   - **Adversarial Direction Reset & Provenance Corrections:** Retired linear-only (`Track 32-1`), $\mathbb{F}_{49}$ MDS (`Track 32-2`), jamming/routing, and standalone negative seals as tracks; re-centered 100% on unrestricted $\Theta(C_7)$ under the **Ghost Bank Diagnostic (`G1–G8`)**, **Positive Control (`G_{27}`)**, and **Mandatory Dual-Certificate Discipline**; corrected `Thm 32-2.A` true linear ceiling (`0.0163`, not `0.0092`), `NonPerronBarrier` vs Fekete, and `53/16` routing ($\Gamma \le D/a$).
   - **Verified Unrestricted Breakthroughs & Refutations (`#595` Opus 5.5 High + `#596` Neon XHigh — Corridor UNCHANGED):** Proved Fourier-free all-graph $\mathcal{K}_1$ collapse (`Thm 33-C2.1`, `> (1/2) 9^n` on $G_{27}^n$) AND unconditional all-$n$ Parity-2-only $\mathcal{K}_2$ collapse (`Thm 33-C2.2`, proving 100% of $\mathcal{K}_2$'s power lives in Parity-0 $\mathrm{Sym}^2$ PSD!); defeated all 6 ghost-lift families (`Prop 33-C2.3`), proved `Lemma R33-5` (any 7th $\mathcal{K}_2^*$ ghost MUST exploit the **PSD $\neq$ SOS gap**!), and independently dual-certified exact $B_2$-reduced **`FULL \mathcal{K}_2^*`** on **$H_7$ (`9.113851 -> 9.01421288`, `-0.09964` Parity-0 drop)** & **$C_7^2$ (`10.002505 -> 10.00000353`)**; proved all 4 Strassen–Fritz axioms for the contextual copositive preorder `Thm 33-C1.1` (non-constructive so far); certified 8 exact face-capture MILPs + exact Galois reciprocity $\gamma_2(\overline{C_7}) = \gamma_1(C_7) = 0.78485132$; and cleanly caught 4 major errors (`R33-1` subgroup $H = \langle(1,2,3)\rangle$ beating `0.5865 -> 0.74525` on $M_3$, `R33-2` spike mixtures $\to$ `Lemma 34-Flat`, `>150×`/`12×` collapse of claimed $C_7^2(0.75)$/$C_7^3(0.65)$ 1RSB barriers via `505/49`, uncertified primal `G_{27}^2`/`n\Psi`, and `Thm 33-C3.1`'s "ghost-proof" overclaim).
   - **Master Report & Audits:** [`STAGE33_REPORT.md`](../research/stage33_c7_exact_solution/STAGE33_REPORT.md) · [`00_ADVERSARIAL_DIRECTION_AUDIT.md`](../research/stage33_c7_exact_solution/00_ADVERSARIAL_DIRECTION_AUDIT.md) · [`00_HISTORY_CHECK_STAGE33.md`](../research/stage33_c7_exact_solution/00_HISTORY_CHECK_STAGE33.md) · [`STAGE33_ADVERSARIAL_REPAIR.md`](../research/stage33_c7_exact_solution/phase3_audit/STAGE33_ADVERSARIAL_REPAIR.md) · [`STAGE33_INDEPENDENT_AUDIT.md`](../research/stage33_c7_exact_solution/phase3_audit/STAGE33_INDEPENDENT_AUDIT.md).
6. **Stage 34 Level-2 Asymptotic Decision, All-$s$ Disconnected Tensor Closure & Quotient Cleaning (Dec 13, 2026 — `5` Chairs `Gemini 4 Neon XHigh` + `adversarial-repair` `Claude Opus 5.5 High`, 100% Cross-Family Convergence):**
   - **Random-Set Ghost `G0 [PROVED]` & All-$n$ Fixed-Level-2 Haemers-Blindness:** `G0` permanently closed all positive-conflict flat/near-face lemmas ($\varphi(\delta) = 0$ for $\delta > 0$, $\varphi(0) = \ln(\Theta/\vartheta)$); escalating past `G_{27}^2`'s false positive (`42.62 / 47.63 < 49`) to **$G_{27}^{\boxtimes 3}$ (`180,630,892`-dim $M_2$ incl. apex under $W(E_6)\wr S_3$, verified zero-shared-code via $\operatorname{Pic}(\operatorname{Bl}_6\mathbb{P}^2)$ + $E_6$ roots + concrete principal submatrices!)** proved all-$n$ Haemers-blindness on $G_{27}^{\boxtimes n}$ for **`FULL Las_2` & `NPA_2^{tr}` (`356.2378 -> >= 7.0889 > 7`)**, **`FULL Parrilo \mathcal{K}_2^*` (`m_4/m_3 = 351.1283 -> >= 7.0549 > 7`)**, and **`Las_2 + {0,1} ALL 199 P2` (`345.0001 -> >= 7.0136 > 7`)** (`[CERTIFIED NUMERIC — VERY HIGH CONF. / PROVED mod 2.2e-14 basis]`), alongside pure-integer `[PROVED — EXACT RATIONAL]` proofs for `3-pt Terwilliger(G_{27}^2) = 51.5235` & `F13 LOCAL_LIFTS(G_{27}^2) = 52`! *(Nuances: `> 7` does not prove `= 9` on $G_{27}$ since `Las_2/9^n` falls `0.667 -> 0.526 -> 0.495`, and retiring Level-2 on $C_7$ is heuristic prioritization rather than yet a Class-A $C_7$ seal.)*
   - **Universal All-$s$ Disconnected Slice-Rank Closure (`Thms 34-T2.1–T2.3` `[PROVED]`) & Linear-Quotient Retirement:** Exhaustively closed all `18` maximal 4-tensor supports and proved all-$s$ (`s >= 2`) connected + disconnected slice-rank collapse `>= H_f = 3.5` on $C_7$; proved exact right-Lipschitz circular-graph spectrum distance `Thm 34-T2.B1`, `NPA_2^{tr}(G_{27}) = 6.0` commutator ablation (`6 -> 9`), and `G0`-passing $\xi_{\mathrm{tr}}(C_{2k+1}) = (2k+1)/2$; archived pure linear quotients (`Lemma R34-1`, `Lemma S34-Q49`, `Thm T34-3.4` $Q_{343}^*$, `[8,4]_7` gap `4 < 5.1112`).
   - **Master Report & Audits:** [`STAGE34_REPORT.md`](../research/stage34_k2_hoc_spectral/STAGE34_REPORT.md) · [`00_ADVERSARIAL_DIRECTION_AUDIT.md`](../research/stage34_k2_hoc_spectral/00_ADVERSARIAL_DIRECTION_AUDIT.md) · [`00_HISTORY_CHECK_STAGE34.md`](../research/stage34_k2_hoc_spectral/00_HISTORY_CHECK_STAGE34.md) · [`STAGE34_ADVERSARIAL_REPAIR.md`](../research/stage34_k2_hoc_spectral/phase3_audit/STAGE34_ADVERSARIAL_REPAIR.md) · [`STAGE34_INDEPENDENT_AUDIT.md`](../research/stage34_k2_hoc_spectral/phase3_audit/STAGE34_INDEPENDENT_AUDIT.md).
   - **Three Sharp Stage 35 Unrestricted Directions:**
     1. **True Class-A Fixed-Level SOS Seal on $C_7$ & $G_{27}$ Rate Pin (`7.089` vs `9`):** Pseudo-calibrate all-$n$ `Las_t` pseudo-moments at $\vartheta^n e^{-o(n)}$ from `G0`/face laws (or isolate the failing block), settle whether `Las_2(G_{27}^n)^{1/n} < 9` via the `20`-irrep dual, and upgrade `w1/w2` via a rational $W(E_6)$-adapted basis.
     2. **User's Chiral Magnetic-Flux / Octupole $\ell=3$ ("6-around-1") / $\ge 3$-Body Berry-Phase Wilson-Loop Hypothesis:** Test mathematically whether 3-/4-body magnetic-flux / Berry-phase Wilson loops or non-commutative orientation commutators on $(\mathbb{R}/3.5\mathbb{Z})^n$ (explicitly bypassing 2-point $\operatorname{Re}(M)$ erasure!) yield a genuine `G0`-passing dual obstruction OR chiral phase-shifted primal packing geometry!
     3. **Corridor-Moving Nonlinear Constructions (`R34-1` Nonlinear-in-Subspace $I_L$ + Chiral Torus/Physical Expansions):** Benchmarked strictly against true record ratios (`1,198 / 3,904 / 12,721 / 135,093`), plus Lean 4 consolidation of `G^{tel}`, `R34-1`, `T2.1/T2.2`, $\alpha_{\mathrm{tr}}$, and supermultiplicativity.
