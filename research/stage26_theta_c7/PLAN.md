# Stage 26 — Exact Asymptotic Shannon Capacity of $C_7$ (`PLAN.md`)

**Revision:** Rev 5 (Mid-Cycle 2 Archive Guard + Option 3 Scoping + Blackboard Checkpoint — Dec 10, 2026)  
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
| **C2-Phase 2: Minute-5 Killer Pre-Flight Gates** | `cross-field-synth` | Immediately stress-test Cycle 2 blueprints: `#17` armed `cycle2_preflight_suite.py` (catching `AsymS6` `min_cut_S = 0.6215 > 0.500` across all `10/10` balanced `3|3` cuts + building 6 adversarial `GL_5` dense matrices); now testing `O2-A` mixed $(\mu_2,\mu_1)$ cubic potential & `O2-B`/`O4` proposals at Minute 5. | `in_progress` |
| **C2-Phase 3: Parallel Execution (Zero Drift, No Permission Locks)** | `dual-theorist` & `primal-architect` | **Track 1 (`dual/`, `<= 8T`):** `90%` budget on **Option 1** (KL identity + Edmonds basis exchange destroying block-diagonal `M_5^{\oplus k}` + deterministic `Thm S26-B1/B2`) and **Option 2** (`O2-A` mixed $(\mu_2,\mu_1)$ cubic potential + `O2-B` joint `H_four + min_cut_S` / unbalanced cuts); `<= 10%` on **Option 3** post-`Thm S26-C2-O3`. **Track 2 (`primal/`, `<= 12T`):** **Option 4A** mutated to continuous-torus $M$-particle spectral-guided flow ($n_3 = 1, 2$ shells, zero negative lobes) + **Option 4B** sub-critical non-dominating ($N_0 \gg 0$) `[6,3]_7`/`[8,4]_7` multi-subspace switches & *ab-initio* $\vartheta_w(G_w)^{1/d} > 3.258840$ asymmetric cores. | `in_progress` |
| **C2-Phase 4: Zero-Shared-Code Independent Audit & Checkpoint** | `cross-field-synth` & `coordinator` | Re-derive and independently verify 100% of surviving Cycle 2 claims with zero shared code (`synth/CYCLE2_AUDIT_SYNTHESIS.md`), update `PLAN.md` and `CORE_THEORY_MAP.md`, verify spotless hygiene, push Rev 6 to `origin main`, and report Cycle 2 verdict & next options to the user. | `pending` |

---

## 4. Revision & GitHub Checkpoint Log

- **Rev 1 (Launch, `67140a0`):** Initialized `research/stage26_theta_c7/`, created `PLAN.md` and `CORE_THEORY_MAP.md`, enforced Zero-Drift Policy and Asymptotic Litmus Test.
- **Rev 2 (Mid-Cycle 1 Blackboard & Archive Guard, `a2334e4`):** Added `integration/CYCLE1_BLACKBOARD.md` (`#6`), incorporating the 34-campaign Deduplication Guard (catching `Stage15UB Thm A1/B3/E1-E2`, `Wall 28/30`, Hausdorff–Young & raw even moment traps on $Z(M)$, Brunn–Minkowski measurable-set correction, and $C_5^{\boxtimes 2m}$ unit-cube density correction) and concrete Cycle 1 blueprints across U-A1, U-B1a/b, U-B2a/b, L-A1/A2, and L-B1/B2.
- **Rev 3 (Cycle 1 Complete — 100% Zero-Shared-Code Audited, `90606ec`):** Audited all 4 tracks (`synth/CYCLE1_AUDIT_SYNTHESIS.md`, `100% ALL_PASS`); certified `Thm S26-B1` (unconditional Fujishige/Brascamp–Lieb $2k=14,18$ $Z(M)$ hole-packing beating both `0.2175^d` and `NL-1` `0.1481^d` + 3-line discrete isoperimetry), `Thm S26-B2` (unconditional ALL-$K$ bounded-degree sparse-rational contraction), `Thm S26-A1` (6 non-conic U-A seals), `Thm S26-C1` (Gate-`G1`-clean $\hat{\psi}_2$-carrier asymmetry law), Minute-5 kills of `U-B2a`/`U-B2b`, and 4 Primal rigidity walls (`L-A1, L-A2, L-B1, L-B2`). Paused cleanly for Cycle 2 routing.
- **Rev 4 (Cycle 2 Launch, `8bf4eaa`):** User approved recommended Cycle 2 portfolio: **Option 1** (deterministic closure of `Theta_lin(C_7) < vartheta(C_7)` + 100% `NL-1`), **Option 2** (true nonlinear `NL-2` via `Thm S26-C1` + binary idempotence + min-cut Schmidt entropy), **Option 3** (`k=2` `r=11` non-matrix co-normal target scoping), and **Option 4** (global Fourier phase-field alternating projection + ab-initio $\vartheta_w$-core synthesis & non-dominating multi-subspace switches).
- **Rev 5 (Mid-Cycle 2 Blackboard & Archive Guard):** Added `integration/CYCLE2_BLACKBOARD.md` (`#18`) and armed `synth/cycle2_preflight_suite.py` (`#17`): caught Option 1 block-diagonal $M_5^{\oplus k}$ trap, Option 2 `AsymS6` `min_cut_S = 0.6215 > 0.500` balanced-cut kill & proposed mixed $(\mu_2,\mu_1)$ cubic potential `O2-A`, proved Option 3 `Thm S26-C2-O3` bootstrap obstruction sealing 4 target families, and caught Stage 16 discrete-grid $\mathcal{Z}_d$ phase-retrieval trap (mutating Option 4A to continuous-torus $M$-particle spectral-guided flow targeting $n_3 = 1, 2$ shells).
