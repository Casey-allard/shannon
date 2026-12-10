# Stage 26 — Exact Asymptotic Shannon Capacity of $C_7$ (`PLAN.md`)

## Current research decision, December 10 (Stage 26 Rev 7 — Fused Cycle 3 Launch)

- **Certified In-Repo Pure-Kernel Corridor (`ShannonC7/Main.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$.
- **Extended External-Dependency Checkpoint (`2a748f6`, `d = 700` on pinned Ahmed/Sparks inputs):** $3.258840750758974434095161047464 < \Theta(C_7) \le \vartheta(C_7)$ (`3.258840750512030026069398059684` standalone Lean replay).
- **Stage 26 Fused Cycle 3 (Dec 10, 2026):** Synced `main` to `2a748f6`, repaired `RESULTS.md` so `verify/run_e2e.sh` passes 100%, and launched **Fused Cycle 3** combining Astra6.2 Ultra's two strongest unrestricted theorems (`Q(a) = min(Theta(C_7), 7/(1+2a))` pointwise quietness + `n/200` low-separator partner law) directly with our Stage 26 Cycles 1–2 Dual breakthroughs (`Thm S26-C2-1..3`), plus fast Minute-5 gated algebraic/quiet primal probes! [Astra6.2 Decision](integration/RESEARCH_DECISION.md) · [Cycle 2 Audit](synth/CYCLE2_AUDIT_SYNTHESIS.md)

**Revision:** Rev 8 (Mid-Cycle 6 Fused Archive Guard & Blackboard Checkpoint — Dec 10, 2026)  
**Repository:** `/home/callard/shannon` (`Casey-allard/shannon`, branch `main`)  
**Campaign Workspace:** `/home/callard/shannon/research/stage26_theta_c7/`  
**Swarm Title:** `Theta(C7) Stage 26 Exact-Capacity Lab`  
**Swarm Architecture:** 4 lean research workers explicitly pinned to **Gemini 4 Neon (XHigh)** (`gemini-4-neon-xhigh`) + swarm stall `monitor`:
- `theory-integrator` (`integration/`, `<= 1T` CPU) — 5-Minute Archive Deduplication Guard across Stages 1–25 & cross-disciplinary blackboard blueprints.
- `dual-theorist` (`dual/`, `<= 8T` CPU) — Upper-bound Frontiers **U-A** (non-conic `Phi in Delta(G)` in `W32.3`) & **U-B** (complete `NL-1` + genuinely nonlinear `NL-2` on $C_7^{\boxtimes n}$).
- `primal-architect` (`primal/`, `<= 12T` CPU) — Lower-bound Frontiers **L-A** (asymptotic $d \to \infty$ non-periodic/infinite-state constructions) & **L-B** (genuinely nonlinear degree-2+ algebraic varieties over $\mathbb{F}_7^d$ & non-`baseR5` asymmetric weighted cores).
- `cross-field-synth` (`synth/`, `<= 4T` CPU) — Minute-5 Killer Pre-Flight Gates (`W32.3`, Gate `G1` including `J_4, S_8, S_16, J_4^{\boxtimes m}` & 1-vertex deletion, asymptotic `> 3.2588400662` break-gate) + 100% zero-shared-code independent verification.
- `lean-certifier` — **NOT spawned at launch.** On-demand only after an independently audited asymptotic breakthrough (`Theta(C_7) < 3.3176672074` or `Theta(C_7) > 3.258840066218353`, or a complete audited `Theta_lin(C_7) < vartheta(C_7)` proof upon user approval).

---

## 1. The ONLY Goal That Counts (Zero-Drift Policy)

Certified pure-kernel Lean 4 asymptotic corridor (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`):
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} < 3.317667207395$$
*(Also certified: $\Theta(\overline{C_7}) \ge 2.056599295491104$, $\Theta(C_7 \boxtimes \overline{C_7}) = 7$, $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3}$.)*

### Mandatory Asymptotic Litmus Test (Before EVERY Experiment)
Every worker must state in one plain-English sentence before writing any compute code:
> *"If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` by [EXACT MECHANISM], and here is why it does NOT stall on a finite dimension `d` or a linear-only assumption."*

### Explicitly Banned Drift Sinks
1. **NO finite-power trophy chasing** ($\alpha(C_7^{\boxtimes d})$ records with $\alpha^{1/d} \le 3.2588400662$).
2. **NO `[13, 8]_7` finite non-existence grinding** (`Thm C9-A1` already proved $d_1 \ge 6, d_2 \ge 9, d_3 \ge 10$; finishing it moves asymptotic $\Theta(C_7)$ by `0.000000`).
3. **NO `baseR5`, `H_6`, `H_7`, `G_15`, `G_44`, `5+5`, or `5+5+5` fiber variants** (permanently retired after Stage 25).
4. **NO premature Lean 4 formalization** (`ShannonC7/` remains strictly read-only until an asymptotic break or user-approved complete asymptotic proof passes zero-shared-code audit).
5. **NO linear-only upper-bound isolation:** Every upper-bound cycle must actively advance a genuinely nonlinear path (`U-A` non-conic $\Phi \in \Delta(\mathcal{G})$ AND/OR `U-B` `NL-2` binary phase-rigidity), not linear codes alone.

---

## 2. Strict Hardware, Compute, & Hygiene Rules

- **ZERO LOCAL GPU USAGE:** Always prefix every compute command with `CUDA_VISIBLE_DEVICES=""`. Never invoke CUDA or touch the local RTX 4090.
- **CPU Thread Cap (`<= 24T` total):** `dual-theorist <= 8T`, `primal-architect <= 12T`, `cross-field-synth <= 4T`, `theory-integrator <= 1T`. Prefer compiled C++ (`-O3 -march=native -fopenmp`) with bit-sliced balanced-ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` (`avx512_vpopcntdq`) mod $\mathbb{Z}/256\mathbb{Z}$ where discrete exponential search applies.
- **Cloud GPU Gate (`Vast.ai`):** `NO-GO` by default. Escalate only if a candidate passes its mathematical asymptotic pre-flight gate on CPU and hits a verified FLOP-bound scaling wall.
- **Filesystem Hygiene:** Never write to `/tmp` (`export TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`). Always use `PYTHONDONTWRITEBYTECODE=1` and `/home/callard/shannon/.venv/bin/python -B`. Remove compiled binaries after runs; never detach `PPID=1` jobs.
- **Read-Only Protection:** Never edit `ShannonC7/`, `paper/`, `arxiv_paper_*`, `/mnt/nvme2tb/`, `shannon/`, or `research/<stage1..25>/`.
- **Continuous GitHub Checkpointing (`origin main`):** Stage ONLY `research/stage26_theta_c7` (excluding `scratch/`) at Launch (Rev 1), Mid-Cycle Blackboard + Archive Guard, and Final Cycle 1 Zero-Shared-Code Audit.

---

## 3. Cycle 1 Execution Roadmap

| Phase | Owner(s) | Objective & Gate | Status |
| :--- | :--- | :--- | :---: |
| **Phase 0: Launch & Rev 1 Push** | `coordinator` | Create directories, initialize `PLAN.md` & `CORE_THEORY_MAP.md`, push Rev 1 to `origin main`, launch 4-worker Gemini 4 Neon (XHigh) swarm. | `done` (`67140a0`) |
| **Phase 1: 5-Min Archive Guard & Blackboard** | `theory-integrator` | Deduplicate Cycle 1 candidate mechanisms across all 34 prior campaigns (`Stages 1–25`); publish falsifiable cross-disciplinary blueprints in `integration/CYCLE1_BLACKBOARD.md` covering **U-A**, **U-B (`NL-1` + `NL-2`)**, **L-A**, and **L-B**. | `done` (`#6`) |
| **Phase 2: Minute-5 Killer Pre-Flight Gates** | `cross-field-synth` | Immediately stress-test every Cycle 1 blueprint before heavy compute: (i) U-A soundness + $\boxtimes$-submultiplicativity on `{C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schläfli-27, C_5 ⊠ H_27, S_27 ⊠ H_27}` + `W32.3`; (ii) U-B `NL-2` Gate `G1` against `I_5^m, Twisted_C5, J_4, S_8, S_16, J_4^{\boxtimes m}` and 1-vertex deletion `I \setminus \{x_0\}` (including `S_8` Gowers-$U^3$ and 3-conjugate Galois norm floor); (iii) L-A/L-B exact asymptotic break-gate `> 3.258840066218353`. Kill dead ideas at Minute 5. | `done` (`#7`, 2 kills!) |
| **Phase 3: Parallel Execution (No Permission Locks)** | `dual-theorist` & `primal-architect` | **Track 1 (`dual/`):** Execute surviving U-A1 non-conic $\Phi \in \Delta(\mathcal{G})$ (`C_5 ⊠ H_27 < 17.50` + `W32.3`) + U-B1a one-sided Chernoff/active-cone/isoperimetry $Z(M)$ hole-packing (`< 0.2175^d`) & U-B1b $K \ge 3$ conditional 2-var SVD + joint polymer weight + U-B2a/b Gate-`G1`-passing `NL-2`. **Track 2 (`primal/`):** Execute surviving L-A1 hole-avoiding Cayley windows on over-packed non-bipartite superlattices + L-A2 flexible continuous-torus positive-gain dislocation polymers + L-B1 `J_4`-style multi-subspace fiber switches & degenerate-polar quadratic varieties + L-B2 non-`baseR5` asymmetric weighted cores (`vartheta_w^{1/d} > 3.258840`). | `done` (`#9`, `#10`) |
| **Phase 4: Zero-Shared-Code Independent Audit & Checkpoint** | `cross-field-synth` & `coordinator` | Re-derive and independently verify 100% of surviving Cycle 1 claims with zero shared code (`synth/CYCLE1_AUDIT_SYNTHESIS.md`), update `PLAN.md` and `CORE_THEORY_MAP.md`, clean binaries/scratch, push to `origin main`, and report Cycle 1 verdict & Cycle 2 options to the user. | `done` (`#11`, `100% ALL_PASS`) |

---

## 3.5 Cycle 1 Audited Verdict Matrix (`synth/CYCLE1_AUDIT_SYNTHESIS.md`)

- **Asymptotic Corridor Status:** Unchanged at $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$.
- **Zero Drift & Hygiene:** `0` `[13,8]_7` grinding, `0` finite-power trophies, `0` `baseR5`/`H_6`/`H_7`/`G_15`/`G_44`/`5+5` variants, `0` Lean 4 edits, `Vast.ai = NO-GO` (`$0` spent), CPU-only (`CUDA_VISIBLE_DEVICES=""`), `0` stray binaries/pyc/scratch files.
- **Surviving Audited Breakthroughs (Track 1 Dual):**
  1. **`Theorem S26-B1` (U-B1a, `100% CERTIFIED PASS`):** Fujishige principal partition + Edmonds base-polytope Brascamp–Lieb Hölder + Möbius lower-rank suppression proves in `mpmath.iv(50)` for generic $M \in \mathrm{GL}_d(\mathbb{F}_7)$: `2k=14` gives $\max_C \mathcal{B}(C) \le (7/9)^7 = \mathbf{0.172182 < 0.217463}$ (piercing 3rd-block injectivity & explaining Track 2's Quotient-$\vartheta$ collapse) and `2k=18` gives $\mathbf{0.146019 < 0.148093}$ (beating full `NL-1` edge tolerance $|E_U| \le 7^{0.075756 n}$!). Companion 3-line discrete $C_7^{\boxtimes d}$ vertex-isoperimetry proves $|Z(M) - A| \ge 3.571563^d$ (`1.530670^d` hit boost).
  2. **`Theorem S26-B2` (U-B1b, `100% CERTIFIED PASS`):** Unconditional **ALL-$K$** bounded-degree sparse-rational contraction $F(S_1 S_2^{-1}) \le (1-\delta_K)^{\lceil r_{\mathrm{mono}}(M)/(4K^5)\rceil}$ for every fixed $K \ge 1$ and all $d \ge 1$ (`0` $w_0$ or expansion hypotheses, 100% edge-tolerant!), via maximal-weight unmatched-row $w^*$-D DFT line-isolation (`Delta_L^2 = 0.61743823 > 0`, exact `R = 11.234898`).
  3. **`Theorem S26-C1` (U-B2, `100% CERTIFIED PASS` + Cycle 2 caveats):** Gate-`G1`-clean $\hat{\psi}_2$-carrier asymmetry law: `0.000000` Fourier mass on $\{0,\pm 2\}^{2m}\setminus\{0\}$ across ALL optimal $C_5^{\boxtimes 2m}$ crystals (`(9/125)^m -> 0` under `I \setminus \{x_0\}`), versus forced negative-weighted odd-$n_3$ carrier power $\sum_{\{0,\pm 1,\pm 3\}^n\setminus\{0\}} \hat{\psi}_2(\xi) P_I(\xi) = -1 + (0.384043 \cdot 7^\varepsilon)^n$ on every nonlinear $I \subseteq C_7^{\boxtimes n}$. (Must couple to $\{0,1\}$-idempotence in Cycle 2; `AsymS6` `S_ent = 0.6280 > 0.500` requires min-cut across all balanced bipartitions.)
- **Newly Sealed Obstructions (Zero Wasted Future Compute):**
  - **Minute-5 `NL-2` Kills (`#7`):** `U-B2a` (Relative Gowers-$U^3$ refuted on Gate `G1` by `S_8`: `U3_coh -> 0.609`, flat `C_3_nz/M^2 = 2.180`, `47.5×` crash vs `J_4^2`) and `U-B2b` (Physical-Space 3-Conjugate Galois Norm killed by $\mathbb{E}[\Phi^{(\sigma_1)}] \to 0$ trivial voids + `1.4296^n` $\sigma_2$-slack).
  - **6 Non-Conic U-A Seals (`Thm S26-A1`):** Subadditive spectral sums (`>= 3.874`), indefinite signature-mixing & Hadamard-splitting Lovász-Haemers (`S_27 ⊠ H_27: 21 < 27`), non-normal/asymmetric/stable rank, non-edge pair-orbit Vrana (`14/49` diagonal IS edge weight), multi-party Choi positive maps (product separability), and $k=1$ integer co-normal targets (minimal break is $r = 11$ at $k = 2$: $\sqrt{11} = 3.316625 < 3.317667$).
  - **4 Certified Primal Rigidity Walls (`#9`, `100% ALL_PASS`):** `L-A1` Over-Packed Superlattice Clique-vs-Expander Dilemma (`exact theta <= 610.9` vs `1,197.8`, `2.5x–3.0x` below Hoffman); `L-A2` Continuous Hyperstatic Jamming (`free_r_max = 1.000` at $d=3,4$) & `>= 32%` Critical-Nucleus Barrier (`Delta = 0 OPT` through `k_del = 24` on $I_2^2$ and `k_del = 45` on $I_3^2$); `L-B1` Two-Regime Gauss-Sum Scaling (`E/E_rand = 1.000` on $C_7^{5,6}$ despite beating $7^{4/3}$ on $\overline{C_7}^4$) + Multi-Subspace Domination Rigidity (`0/195` `[5,3]_7`, `0/26` `[7,4]_7`, `K=3` `alpha = 343 OPT`, chiral cubic `+0`); `L-B2` Local Cage Clique-Cover Lock (`19/19` Venn cores locked, `0` odd-cycle gain carving up to `55.6%` of `euler_d4_108`).

---

## 3.6 Cycle 2 Execution Roadmap (User-Approved Recommended Portfolio: Options 1 + 2 + 3 + 4)

| Phase | Owner(s) | Objective & Gate | Status |
| :--- | :--- | :--- | :---: |
| **C2-Phase 0: Launch & Rev 4 Push** | `coordinator` | Update `PLAN.md` (Rev 4), push to `origin main`, brief and wake all 4 Gemini 4 Neon (XHigh) workers cleanly. | `done` (`8bf4eaa`) |
| **C2-Phase 1: 5-Min Cycle 2 Archive Guard + Option 3 Scoping + Blackboard** | `theory-integrator` | Deduplicate Options 1–4 across Stages 1–25 + Stage 26 Cycle 1; prove Option 3 bootstrap obstruction `Thm S26-C2-O3` + 4 target-family kills; catch Option 1 block-diagonal trap & Option 4 Stage 16 discrete-grid $\mathcal{Z}_d$ trap; publish `integration/CYCLE2_BLACKBOARD.md`. | `done` (`#18`) |
| **C2-Phase 2: Minute-5 Killer Pre-Flight Gates** | `cross-field-synth` | Immediately stress-test Cycle 2 blueprints: `#17` & `#19` killed `O2-A` (triple-kill: $\mu_1*\mathbf{1}_I$ freezes at $D_{\mathrm{act}}=0$ + `14.31^n` DC slack + Bernoulli) and balanced `O2-B` (`AsymS6: 1.5268 > 1.4422`); built 6 adversarial `GL_5` dense matrices & exact `C_7^2` benchmarks. | `done` (`#17`, `#19`) |
| **C2-Phase 3: Parallel Execution (Zero Drift, No Permission Locks)** | `dual-theorist` & `primal-architect` | **Track 1 (`dual/`, `<= 8T`):** Executed Options 1, 2, & 3 (`#21`, `#23`) — certified `Thm S26-C2-1`, `S26-C2-2`, `S26-C2-3`, `S26-C2-4`, `S26-C2-O3` + all-cuts `O2-B` seal (`Fiber_EF63_d8`). **Track 2 (`primal/`, `<= 12T`):** Executed Option 4A/4B (`#24`) — proved exact Stealthy Hyperuniform Hard-Cube Glass wall, half-rate multi-subspace rigidity / sub-half-rate hole-parity cage, exact $C_9^3$ partition bound, and free-topology `6/6` clique degeneration (`<= 3.2141`). | `done` (`#23`, `#24`) |
| **C2-Phase 4: Zero-Shared-Code Independent Audit & Checkpoint** | `cross-field-synth` & `coordinator` | Independently re-derived and verified 100% of Cycle 2 claims with zero shared code (`synth/CYCLE2_AUDIT_SYNTHESIS.md`: **`58/58` Dual + `23/23` Primal `ALL_PASS`**), uncovered `1.88x` asymmetric Chernoff sharpening & exact $k=3$ even-$\pm 3$-parity $C_5$-vs-$C_7$ separator, updated `PLAN.md`/`CORE_THEORY_MAP.md`, pushed Rev 6 to `origin main`, and paused cleanly for Cycle 3 selection. | `done` (`#25`, `81/81 ALL_PASS`) |

---

## 3.7 Cycle 2 Audited Verdict Matrix (`synth/CYCLE2_AUDIT_SYNTHESIS.md`)

- **Asymptotic Corridor Status:** Unchanged at $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$.
- **Zero Drift & Hygiene:** `0` `[13,8]_7` grinding, `0` finite-power trophies, `0` `baseR5`/`H_6`/`H_7`/`G_15`/`G_44`/`5+5` variants, `0` Lean 4 edits, `Vast.ai = NO-GO` (`$0` spent), CPU-only (`CUDA_VISIBLE_DEVICES=""`), `0` stray binaries/pyc/scratch files (`58/58` Dual + `23/23` Primal `ALL_PASS`).
- **Surviving Audited Breakthroughs (Track 1 Dual):**
  1. **`Theorem S26-C2-1` (Option 1, `15/15 CERTIFIED AIRTIGHT` + `1.88x` Free Sharpening):** Polynomial-Degree KL–Shearer Contraction $F_{\mathrm{shift}}(M; b) \le \exp(-0.01977765\, m/\Delta)$ (ZERO row-weight cap, **`10^{+38}x`** tighter than Cycle 1 `Thm S26-B2`!), universal $c_{\mathrm{KL}}^* = c_{\mathrm{KL}}^{\mathrm{shift}} = 0.03955530$, 1-row & 2-row sparse-rational gaps, airtight Heavy-Column Conditioning (`+H(Z_H) <= |H|\ln 7` unmultiplied by $\Delta$), and Rank-$s$ Stability $F(M_0+E) \le 7^s \max_b F_{\mathrm{shift}}(M_0;b)$. Bonus audit discovery: asymmetric Chernoff tilt $\lambda = 1/(\Delta+1)$ gives a free `1.31x–1.88x` boost (`KL(q_5\|\nu_{2,0,0}) = 0.074346`).
  2. **`Theorem S26-C2-2` (Option 1, `11/11 CERTIFIED AIRTIGHT`):** Basis-Free Full-Code 6th-Moment Law $\mathcal{M}_6(H)$ on ALL $n$ columns: single-point $a=0$ gives $\mathcal{M}_6(H) \ge 7^{-0.383701 n}(1-o(1))$ (`eta < 0.180874 = 2.388x` `NL-1`!), while Fujishige DP + shifted dual Poisson certifies ALL coloop-free $C \le \mathbb{F}_7^6$ at `<= 7^{-0.460589 n}` (`+0.076888 n` margin; `+0.097680 n` at $\alpha = 1.5$), slashing `2k = 18 -> 6` and eliminating the `M_5^{\oplus k}` trap (`48.1x` $Z$-collapse on `M_3 \oplus M_3` under 2-col swap). X-ray of irreducible `EF [10,6]_7` & `EF [12,7]_7` shows `91%–96%` of $\mathcal{M}_6$ lives in `15 M_2^3`.
  3. **`Theorem S26-C2-4` (Option 1, `10/10 CERTIFIED AIRTIGHT`):** Sharpened Symplectic `Thm C8-A2.1`, cutting `11.6582 -> 8.2126 (v=0) / 7.7611 (v!=0 simul B; 9.7283 piv; 10.1147 49^s)`.
  4. **`Theorem S26-C2-3` (Option 2 `NL-2`, `15/15 CERTIFIED TRUE` + Critical Red-Team Nuance & Exact $k=3$ Separator):** Proves $\sigma^2(I) \ge A_1^n(1-o(1)) = 0.554958^n$ and $T_{\mathcal{A}^*}^{(3)}(I) + T_{\mathcal{Z}}^{(3)}(I) \le -3/4 - (\sigma^2 - 1/2)^2 + O((0.384043 \cdot 7^\varepsilon)^n)$, cleanly separating `C_7^{2..6}` from `Bernoulli` (`+O(0.384^n) -> 0`) and 2-point `P1_lov`. Red-team audit showed Gate-`G1` ($C_5^{\boxtimes 2m}$) gives `0.000` under $\mu_2^{(C_5)}$ only because $Y \equiv 1$ (under non-zeroing $\mathrm{Unif}\{-1,0,1\}$, Gate `G1` obeys the same quartic floor) — AND isolated the exact $C_5$-vs-$C_7$ arithmetic separator at $k = 3$: $\hat{\psi}_2(\pm 2) = 0$ leaves **`0 / 19`** odd-$\pm 3$ zero-sum triples on $C_7$ ($\kappa_3 \ge 0$ on linear codes, $> 0$ on all $C_7^{2..6}$), whereas $1 + 1 + (-2) \equiv 0 \pmod 5$ gives $\kappa_3 < 0$ on $C_5$ Gate `G1`!
  5. **`Theorem S26-C2-O3` (Option 3 `<= 10%`, `7/7 CERTIFIED AIRTIGHT`):** Bootstrap obstruction sealing Kneser/circular-chromatic, finite-field polar/unit-sphere, Frankl–Wilson/polynomial-zeroing, and volume/Dilworth/LP/rounding `k=2, r=11` co-normal target families.
- **Newly Sealed Mechanisms (Zero Wasted Future Compute):**
  - **Option 2 Kills:** `O2-A` mixed $(\mu_2,\mu_1)$ cubic potential (triple-killed at Minute 5: $\mu_1*\mathbf{1}_I$ freezes at $D_{\mathrm{act}}=0$, `14.31^n` DC slack, Bernoulli beats every crystal) and **ALL-cuts `O2-B`** bipartite Schmidt + Fourier entropy uncertainty (`AsymS6: 1.5268 > 1.4422` balanced; `Fiber_EF63_d8: 1.4744–1.4800 > 1.4422` across ALL cuts $k=1..4$!).
  - **Primal Option 4A/4B Sealed Walls (`23/23 ALL_PASS`):** Discrete $7^d$ phase-field $u_1^d$ edge blurring (`303.1` wt-5 edges at $d=5$) & `2.00^d–2.30^d` 1D-stripe collapse; **Stealthy Hyperuniform Hard-Cube Glass** on continuous-torus $M$-particle flows (`E_act` cut `99.44%`, `n_3=d` `0.00%`, yet stalled `<= 3.138` at $d=4..6$); half-rate `[6,3]_7 / [8,4]_7` multi-subspace rigidity (`+0.00000`) & sub-half-rate linear-coset hole-parity cage (`<= 3.216`); and *ab-initio* non-`baseR5` asymmetric weighted separation cores (`<= 3.2141`, free-topology `6/6` clique degeneration).

---

## 3.8 Fused Cycle 3 Execution Roadmap (Post-`2a748f6` Synthesis — Plain-English Two-Jaw Attack on Exact $\Theta(C_7)$)

| Phase | Owner(s) | Objective & Gate | Status |
| :--- | :--- | :--- | :---: |
| **C3-Phase 0: Sync, E2E Fix, & Rev 7 Launch** | `coordinator` | Fast-forward `main` to `2a748f6`, repair `RESULTS.md` E2E alignment (`verify_results_md == True`), push Rev 7 to `origin main`, and brief all 4 Gemini 4 Neon (XHigh) workers. | `done` (`767dedf`) |
| **C3-Phase 1: 5-Min Fused Archive Guard & Blackboard** | `theory-integrator` | Deduplicated across Stages 1–25, Cycles 1–2, and Astra6.2 `2a748f6`; proved 3-line PSD $V-V=V$ active-cone shell cap (slashing `(2,7,0,1)` `M_2` to `7^{-0.0977n}`, within `0.0302n` of `-0.1279n`), proved 4-line `Q(a)` winner-vs-secondary ceiling (`>= 1.140805^n` observed words/observer), and published `integration/CYCLE6_FUSED_BLACKBOARD.md`. | `done` (`#33`) |
| **C3-Phase 2: Minute-5 Killer Pre-Flight Gates** | `cross-field-synth` | Armed `synth/cycle6_fused/cycle6_preflight_suite.py` (`#31`): proved all 8 Gate-`G1` $C_5$ crystals quiet at $a = 9/16$ & $a_*$ (`(C_5, a=5/8)` attains `20/9`), caught `PAIR_LP`'s bounded 2-point variance under BOTH $\mu_{9/16}$ & $\mu_2$, and set exact two-kernel coupling rule; now auditing Primal `#32` & stress-testing Dual. | `in_progress` |
| **C3-Phase 3: Parallel Fused Execution** | `dual-theorist` & `primal-architect` | **Track 2 (`primal/cycle6_fused/`):** `#32` `[done]` (sealed `P1a/P1b/P2a/P2b`, new `q_4(9/16) >= 79`, sharpened rank-3 Bessel ceiling `3.2514 -> 3.2336` + exact rank-4 `4,096` exclusions; checking `#33`'s punctured `d=7` nuance). **Track 1 (`dual/cycle6_fused/`):** Actively executing `1A-1/1A-2` (`V-V=V` shell caps + `M_6(V)` + `1.88x` Chernoff KL–Shearer) and `1B-1/1B-2` (Two-Kernel Coupled 3/4-Word SOS + `SEPARATOR_COUNTS` geometry). | `in_progress` |
| **C3-Phase 4: Zero-Shared-Code Independent Audit & Checkpoint** | `cross-field-synth` & `coordinator` | Re-derive and verify 100% of surviving Fused Cycle 3 claims with zero shared code (`synth/cycle6_fused/CYCLE6_AUDIT_SYNTHESIS.md`), verify `verify/run_e2e.sh` + spotless hygiene, push Rev 9 to `origin main`, and report plainly to the user. | `pending` |

---

## 4. Revision & GitHub Checkpoint Log

- **Rev 1 (Launch, `67140a0`):** Initialized `research/stage26_theta_c7/`, created `PLAN.md` and `CORE_THEORY_MAP.md`, enforced Zero-Drift Policy and Asymptotic Litmus Test.
- **Rev 2 (Mid-Cycle 1 Blackboard & Archive Guard, `a2334e4`):** Added `integration/CYCLE1_BLACKBOARD.md` (`#6`), incorporating the 34-campaign Deduplication Guard (catching `Stage15UB Thm A1/B3/E1-E2`, `Wall 28/30`, Hausdorff–Young & raw even moment traps on $Z(M)$, Brunn–Minkowski measurable-set correction, and $C_5^{\boxtimes 2m}$ unit-cube density correction) and concrete Cycle 1 blueprints across U-A1, U-B1a/b, U-B2a/b, L-A1/A2, and L-B1/B2.
- **Rev 3 (Cycle 1 Complete — 100% Zero-Shared-Code Audited, `90606ec`):** Audited all 4 tracks (`synth/CYCLE1_AUDIT_SYNTHESIS.md`, `100% ALL_PASS`); certified `Thm S26-B1` (unconditional Fujishige/Brascamp–Lieb $2k=14,18$ $Z(M)$ hole-packing beating both `0.2175^d` and `NL-1` `0.1481^d` + 3-line discrete isoperimetry), `Thm S26-B2` (unconditional ALL-$K$ bounded-degree sparse-rational contraction), `Thm S26-A1` (6 non-conic U-A seals), `Thm S26-C1` (Gate-`G1`-clean $\hat{\psi}_2$-carrier asymmetry law), Minute-5 kills of `U-B2a`/`U-B2b`, and 4 Primal rigidity walls (`L-A1, L-A2, L-B1, L-B2`). Paused cleanly for Cycle 2 routing.
- **Rev 4 (Cycle 2 Launch, `8bf4eaa`):** User approved recommended Cycle 2 portfolio: **Option 1** (deterministic closure of `Theta_lin(C_7) < vartheta(C_7)` + 100% `NL-1`), **Option 2** (true nonlinear `NL-2` via `Thm S26-C1` + binary idempotence + min-cut Schmidt entropy), **Option 3** (`k=2` `r=11` non-matrix co-normal target scoping), and **Option 4** (global Fourier phase-field alternating projection + ab-initio $\vartheta_w$-core synthesis & non-dominating multi-subspace switches).
- **Rev 5 (Mid-Cycle 2 Blackboard & Archive Guard, `148ebd4`):** Added `integration/CYCLE2_BLACKBOARD.md` (`#18`) and armed `synth/cycle2_preflight_suite.py` (`#17`): caught Option 1 block-diagonal $M_5^{\oplus k}$ trap, Option 2 `AsymS6` `min_cut_S = 0.6215 > 0.500` balanced-cut kill & proposed mixed $(\mu_2,\mu_1)$ cubic potential `O2-A`, proved Option 3 `Thm S26-C2-O3` bootstrap obstruction sealing 4 target families, and caught Stage 16 discrete-grid $\mathcal{Z}_d$ phase-retrieval trap (mutating Option 4A to continuous-torus $M$-particle spectral-guided flow targeting $n_3 = 1, 2$ shells).
- **Rev 6 (Cycle 2 Complete — 100% Zero-Shared-Code Audited, `09bb3ac`):** Independently verified `58/58` Dual + `23/23` Primal = `81/81 ALL_PASS` (`synth/CYCLE2_AUDIT_SYNTHESIS.md`): certified `Thm S26-C2-1` (Polynomial-Degree KL–Shearer + `1.88x` Chernoff bonus), `Thm S26-C2-2` (Basis-Free Full-Code 6th-Moment Law $\mathcal{M}_6(H)$), `Thm S26-C2-4` (Sharpened Symplectic), `Thm S26-C2-3` (Centered-$\tilde{u}_2$ $k=3$ quartic floor + exact $C_5$-vs-$C_7$ even-$\pm 3$-parity separator), `Thm S26-C2-O3`, Minute-5 kills of `O2-A` & all-cuts `O2-B`, and Primal Option 4A/4B walls (Stealthy Hyperuniform Glass, linear-coset hole-parity cage, free-topology clique degeneration). Paused cleanly for Cycle 3 selection.
- **Rev 7 (Post-`2a748f6` Sync, `RESULTS.md` E2E Fix, & Fused Cycle 3 Launch, `767dedf`):** Fast-forwarded local `main` across 31 Astra6.2 Ultra commits (`PR #1–#3` -> `2a748f6`), repaired `RESULTS.md` to restore `verify_results_md` (`verify/run_e2e.sh` passing), and launched Fused Cycle 3 (`cycle6_fused/`) uniting `Q(a) = min(Theta(C_7), 7/(1+2a))` + `n/200` low-separator partners with `Thm S26-C2-1..3` (keeping zero filename collisions with Astra6.2's `cycle3..5` directories).
- **Rev 8 (Mid-Cycle 6 Fused Blackboard Checkpoint):** Added `integration/CYCLE6_FUSED_BLACKBOARD.md` (`#33`) with the 3-line PSD $V-V=V$ active-cone shell cap (`(2,7,0,1)` `M_2` slashed to `7^{-0.0977n}`), 4-line `Q(a)` winner-vs-secondary ceiling (`>= 1.140805^n` observed words/observer), Two-Kernel Coupled 3/4-Word SOS blueprint, and `#31` Gate-`G1` quiet-mode + `PAIR_LP` pre-flight constraints.
