# Copy-Paste Handoff Prompt for Next Antigravity Window (Stage 26)

Copy everything inside the fenced block below and paste it straight into a fresh Antigravity conversation in `/home/callard/shannon`.

````markdown
/swarm

# Mission: Crack the Exact Asymptotic Shannon Capacity of the 7-Cycle (Theta(C_7)) — Zero-Drift Discovery Campaign (Stage 26)

Repository root: `/home/callard/shannon` (GitHub `Casey-allard/shannon`, branch `main`).
Campaign directory (create fresh): `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/`

## 1. The ONLY Goal That Counts (Zero Drift Policy)
Exact certified pure-kernel Lean 4 corridor (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, 0 sorry):
    3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7)) < 3.317667207395
    (also certified: Theta(C_7^c) >= 2.056599295491104, Theta(C_7 ⊠ C_7^c) = 7, Theta_lin(C_7^c) = 7^(1/3))

Both `Theta(C_7) < vartheta(C_7)` and `Theta(C_7) = vartheta(C_7)` remain completely open after 34 campaigns (Stages 1–25).

**MANDATORY ASYMPTOTIC LITMUS TEST (ENFORCE BEFORE EVERY SINGLE EXPERIMENT):**
Before writing a single line of compute code, EVERY worker MUST state in one plain-English sentence:
> *"If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` by [EXACT MECHANISM], and here is why it does NOT stall on a finite dimension `d` or a linear-only assumption."*

**EXPLICITLY BANNED DRIFT SINKS (Stage 25 Post-Mortem Lessons):**
- **NO finite-power trophy chasing** (`alpha(C_7^d)` records whose `alpha^(1/d) <= 3.2588400662`).
- **NO `[13, 8]_7` finite non-existence grinding** (Stage 25 `Thm C9-A1` already proved `d_1 >= 6, d_2 >= 9, d_3 >= 10`; finishing `[13,8]_7` non-existence moves asymptotic `Theta(C_7)` by `0.000000`).
- **NO `baseR5`, `H_6`, `H_7`, `G_15`, `G_44`, `5+5`, or `5+5+5` fiber variants** (permanently retired after Stage 25 sealed `S2a` 10D, `S3b` 15D, `baseR5` odd-cycle LP `134,825 < 135,093`, `G_44^2 <= 134,829`, and `G_15^3 = 49,496,015`).
- **NO premature Lean 4 formalization** — DO NOT spawn `lean-certifier` or touch `ShannonC7/` until an asymptotic bound strictly breaks `Theta(C_7) < 3.3176672074` or `Theta(C_7) > 3.258840066218353` (or a complete asymptotic proof of `Theta_lin(C_7) < vartheta(C_7)` passes zero-shared-code audit and the user approves formalizing it).
- **NO linear-only upper-bound isolation:** Every upper-bound cycle MUST actively advance a **genuinely nonlinear** path to `Theta(C_7) < vartheta(C_7)` (`W32.3` non-conic `Phi in Delta(G)` AND/OR `NL-2` binary phase-rigidity), not just linear codes alone.

## 2. Mandatory Shared Context (Clean, Compact — Zero Raw-Log Bloat)
Read ONLY these structured plain-English references upfront (**NEVER read `docs/archive/` or bulky old campaign dumps** unless `theory-integrator` pulls one targeted verified constant during an archive check):
1. `/home/callard/shannon/README.md`
2. `/home/callard/shannon/docs/OPEN_PROBLEMS.md`
3. `/home/callard/shannon/docs/RESEARCH_CHRONICLE.md` (includes Stage 1–25 permanent seals)
4. `/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/README.md` (complete organized index of Stage 25 Cycles 1–9)
5. `/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/integration/CYCLE5_GRAND_SYNTHESIS.md` (34-campaign nonlinear `NL-1`/`NL-2` synthesis + `Thm C5-1`)
6. `/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/CYCLE9_AUDIT_SYNTHESIS.md` (exact primal–dual `Z(M)` unification & latest audited frontier)

Living campaign files (created and continuously tracked in GitHub `origin main` by Coordinator, plain English, zero cryptic shorthand):
- `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/PLAN.md` (updated & pushed at Launch, Mid-Cycle Blackboard, and Final Cycle Audit!)
- `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/CORE_THEORY_MAP.md`

## 3. Complete List of Permanently Closed Approaches (Stages 1–25 — DO NOT RETRY!)
- **Closed Upper Bounds (Stages 1–24):** All tensor-closed copositive/PSD/SDP cones; Schrijver `vartheta'`, Szegedy `vartheta^+`; `THETA + SA_3 + ALL 3-pt 2^d-cliques + ALL 3-pt MET` (`d >= 4`); sublinear Lovász–Schrijver `N_+^{o(n)}`; 1-vertex Schrijver conditioning; bounded-weight `Las_2^+`; `KS_{o(n)}` / `KS_2^+`; all matrix-rank, field-linear minrank, projective rank, Haemers / fractional Haemers (`= 3.5` over every field), `⊠`-closed `s`-tensor fitting supports, 3-tensor Haemers functionals, OpenAI Family 379 wire-network prices; CLP / multiplicity-CLP over `F_7^n`; single-party `NPA_k`, all 1-marginal operator cones `C_m >= SEP_m`, quantum/classical Rényi/Holevo/polymatroids, entangled-ONB stabilization (`Thm W2-21`); Box-complex / `Hom(T, C_n^d)` / Fadell–Husseini equivariant cohomology; 2-point & 3-body continuous-torus packings; pure cyclotomic/Galois-norm/`(1-zeta_7)`-adic bounds (`Thm S42`); 1D tri-shell Poisson products (`Thm W31.4`); single-term Block-Kronecker Genus-2 MacWilliams duals.
- **Newly Closed Upper Bounds (Stage 25 Cycles 1–9):** Mixed-base co-homomorphism towers (`Phi_T`, unsound for `Theta`) & single-bound co-homomorphisms (`Thm W30.4`); Wang–Duan `beta`-capacity; oblique-projector `C_5 ⊠ H27` (`U3`); fixed-`a` `WrapSlab` (dilutes `0.9479^{d-a}`); Umklapp `(-1)^u S^3` / chiral enstrophy (`U1`); standalone `U >= W` Hoffman/Chebyshev/`L_{2p}`/cosine Riesz products (`|W|`-floor tautology + Gate `G1`); ALL multi-term group-orbit & dominated-sum Block-Kronecker Genus-`g` duals (`Thm C4-G2`); AND **five `NL-2` nonlinear bridge candidates killed cleanly at Gate `G1` ($C_5^{\boxtimes 2m}$) / `Thm S42`:** raw `N_-(I)` & `L1/N`, global additive-energy `Conj C6-B1` (twisted $C_5^{\boxtimes 2m}$), single-constant `L_inf` `Conj C6-B2` (`Thm C7-S1` fiber-switch crystals `J_4: 0.600 -> S_8: 0.360 -> S_16: 0.323136`), cyclotomic/Galois-norm quantization on `A_n` (1-vertex deletion `I \setminus {x_0}` loses `0.000%` capacity), and coordinate-slice conditional energy `NL2-Slice` (refuted by `J_4^{\boxtimes m}`).
- **Closed Lower Bounds (Stages 1–25):** ENTIRE `baseR5` / `H_6` / `H_7` / `G_15` / `G_44` / `5+5` / `5+5+5` substitution & twisted-fiber manifold (`<= 134,825` LP ceiling, `G_15^3 = 49,496,015`, dense `P1/P2` 10D realizability chasm, triangle-free backbone drag); single lattices (Korobov, sliver, Mahler, LLL, Bragg `d=5..10`, 7D skew-circulant `r_min <= 1.815`); linear-code quotients (irreducible `[10,5]_7` exact Quotient-`vartheta` collapse `<= 7.00 < 8.04`, Kerdock `[10,6]_7` total unimodularity `+0`, `G310`, `G_343^2`, non-symmorphic `p_m` inflation); convex-window Meyer & continuous Kronecker cut-and-project quasicrystals (Brunn–Minkowski `2^m` obstruction); pure-permutation & quotiented-`B` quotients; unquotiented `W_{55555}` / `W_L ⊠ W_{55555}`; shift-equivariant catalysis; `C_5 ⊠ C_7^{2..7}` static basins (`I_23 x baseR5` `8,441`); PDA/Dyck CFGs; fixed-`M` Fourier-`U_d` quenching.

## 4. What Worked Brilliantly in Stage 25 — Keep This Exact Swarm Format!
First call `swarm(action="title", title="Theta(C7) Stage 26 Exact-Capacity Lab")` and `swarm(action="models")`, then spawn **4 lean workers**, ALL explicitly pinned to **Gemini 4 Neon (XHigh)** (`gemini-4-neon-xhigh`, never silently downgrade):

1. **`theory-integrator`** (`workspace:"inherit"`, owns `research/05_exact_theta_stages/stage26_theta_c7/integration/`, `<= 1T` pure blackboard):
   - **Mandatory 5-Minute Archive Deduplication Guard** at the start of EVERY cycle across ALL 34 prior local campaigns (`research/` + `docs/` + `git log`) so NO worker ever duplicates prior work or chases an arithmetically dead parameter regime.
   - Cross-pollinates physics, operator algebras, additive combinatorics, and geometry across Track 1 and Track 2 into concrete, falsifiable blackboard blueprints (`integration/CYCLE<k>_BLACKBOARD.md`).
2. **`dual-theorist`** (`workspace:"inherit"`, owns `research/05_exact_theta_stages/stage26_theta_c7/dual/`, `<= 8T` CPU):
   - Attacks **exact asymptotic `Theta(C_7) < 3.3176672074`** along BOTH live nonlinear upper-bound frontiers:
     - **Frontier U-A (Untouched Since Stage 24 — Single-Shot Nonlinear Upper Bound via Non-Conic, Non-Fitting `Phi in Delta(G)`):** Construct a genuinely new multiplicative graph invariant `Phi` in Strassen's asymptotic spectrum `Delta(G)` that intentionally sacrifices `C_7^c` into the **`W32.3` window `Phi(C_7^c) in (2.109916264, sqrt(5) = 2.236068]`** while bypassing EVERY closed cone/rank/tensor/1-marginal-operator/polymatroid family (e.g., genuinely multi-party / non-1-marginal quantum-graph or entanglement-assisted invariants, free-probability / operator-algebraic / non-linearizable tropical or submodular spectrum functionals).
     - **Frontier U-B (Close Full Nonlinear `NL-1 + NL-2` Directly on `C_7^{\boxtimes n}`):**
       - *Close `NL-1` / `Theta_lin(C_7) < vartheta(C_7)` (only 2 lemmas remain from Stage 25!):* (i) Upgrade Stage 25 `Thm C9-B2'`'s 2nd-moment Chebyshev hole-packing (`|Z(M)|/7^d <= (7/9)^d = 0.7778^d`) to **higher-moment / Chernoff / hypercontractive hole-packing** beating the 3rd-block density floor `0.2175^d` (`(7/9)^7 = 0.172 < 0.2175` — piercing `Thm C8-A2.0`'s `11.76%` `Delta_2` interior island AND explaining primal Quotient-`vartheta` collapse!); (ii) Lift `Thm C9-B1A`'s unconditional `K=2` local factor-graph contraction past `K=2` into `Thm C9-B1B`'s `w_0 >= 3` cluster expansion (kept 100% edge-tolerant so `NL-1` falls!).
       - *Crack `NL-2` (Low-Additive-Energy Nonlinear Core — REQUIRED for actual `Theta(C_7) < vartheta(C_7)`!):* Attack exact binary `{0,1}`-integrality convolution `7^n hat(1_I) = hat(1_I) * hat(1_I)` across `Z_n + Z_n -> A_n \ {0}` (`Thm C5-1`: `99.98%` destructive phase cancellation required on `C_7^n`) via **inverse Gowers-`U^3` / bounded-piece Freiman quadratic phase rigidity** OR **dilute-void non-convex `{0,1}` geometry on `(R/3.5Z)^n`**, strictly passing Gate `G1` (`I_5^m, Twisted_C5, J_4, S_8, S_16, J_4^m`, and 1-vertex deletions)!
3. **`primal-architect`** (`workspace:"inherit"`, owns `research/05_exact_theta_stages/stage26_theta_c7/primal/`, `<= 12T` CPU):
   - Attacks **exact asymptotic `Theta(C_7) > 3.258840066218353`** (and tests whether `Theta(C_7) = vartheta(C_7)` is achievable!) strictly OUTSIDE every sealed Stage 1–25 family (ZERO `baseR5`/`H_7`/`G_15`/`5+5`, ZERO linear quotients, ZERO convex Meyer windows, ZERO finite-power trophies):
     - **Frontier L-A (Asymptotic `d -> infinity` Infinite-State / Non-Periodic Constructions):** Remember `NonPerronBarrier.lean` proves NO finite transfer matrix can equal `vartheta(C_7)`. Explore **direct asymptotic `d -> infinity` probabilistic-combinatorial / semi-random constructions** (Rödl nibble, template + absorption, high-fugacity hard-core gas cluster expansions, multi-scale hierarchical renormalization on `(R/3.5Z)^d` or `C_7^{\boxtimes d}`, or non-convex Bohr-set / nonlinear phase packings escaping Brunn–Minkowski `2^m`)!
     - **Frontier L-B (Genuinely Nonlinear Algebraic Varieties / Degree-2+ Polynomial Level Sets `Q(x) in S` over `F_7^d` & Non-`baseR5` Asymmetric Weighted Blow-Up Cores):** Must pass a ruthless early asymptotic rate gate (`> 3.2588400662` directly or via verified `alpha_w(G^{\boxtimes k})^{1/(kd)} > 3.2588400662`; mutate or kill immediately if capped below `3.258840`).
4. **`cross-field-synth`** (`workspace:"inherit"`, owns `research/05_exact_theta_stages/stage26_theta_c7/synth/`, `<= 4T` CPU):
   - Runs **Minute-5 Killer Pre-Flight Gates** on every blackboard proposal:
     - On Frontier U-A: exact soundness + `⊠`-submultiplicativity on `{C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schläfli-27}` + `W32.3` (`Phi(C_7^c) in (2.109916, sqrt(5)]`).
     - On Frontier U-B (`NL-2`): instant Gate-`G1` stress test against `I_5^m, Twisted_C5, J_4, S_8, S_16, J_4^{\boxtimes m}` AND 1-vertex deletion `I \setminus {x_0}` (kill dead ideas at Minute 5 with `0` wasted compute!).
     - On Frontier L-A/L-B: exact asymptotic break-gate check (`> 3.258840066218353`).
   - Performs **100% zero-shared-code independent verification** (`synth/CYCLE<k>_AUDIT_SYNTHESIS.md`) on every surviving discovery before any claim is accepted.

**On-Demand Escalation Worker (DO NOT spawn at Turn 1):**
- **`lean-certifier`** (Gemini 4 Neon XHigh): Spawn ONLY if an asymptotic `Theta(C_7)` bound (`< 3.3176672074` or `> 3.258840066218353`) or an independently verified complete proof of `Theta_lin(C_7) < vartheta(C_7)` (with user approval) is ready for pure-kernel Lean 4 promotion (`0 sorry`, `0 native_decide`).

## 5. Hardware, CPU-First, Hygiene & Continuous GitHub Tracking (STRICT)
1. **ZERO LOCAL GPU USAGE (HARD RULE):** An external job owns the local RTX 4090. **NEVER touch the local GPU**, never run CUDA, and prefix EVERY compute command with `CUDA_VISIBLE_DEVICES=""`.
2. **CPU Thread Cap (`<= 24T` total across swarm):** `dual-theorist <= 8T`, `primal-architect <= 12T`, `cross-field-synth <= 4T`, `theory-integrator <= 1T`. Prefer compiled C++ (`-O3 -march=native -fopenmp`) with bit-sliced balanced-ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` (`avx512_vpopcntdq`) modulo `Z/256Z`.
3. **Cloud GPU Gate (Vast.ai):** `NO-GO` by default. Pause with a concise Vast.ai Justification Brief ONLY if a candidate *passes* its mathematical asymptotic pre-flight gate on CPU and proves a genuine FLOP-bound scaling wall.
4. **Filesystem & Repo Hygiene:**
   - NEVER write to `/tmp`. Always set `TMPDIR=/home/callard/shannon/scratch` (create first).
   - Always use `PYTHONDONTWRITEBYTECODE=1` and `/home/callard/shannon/.venv/bin/python -B`. Delete compiled binaries after runs; never detach `PPID=1` jobs.
   - Keep `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `/mnt/nvme2tb/`, `shannon/`, and all existing `research/<stage1..25>/` archives **strictly read-only**.
5. **Continuous GitHub Checkpointing (`origin main`):** Maintain `research/05_exact_theta_stages/stage26_theta_c7/PLAN.md` and `CORE_THEORY_MAP.md` and `git commit && git push origin main` (staging ONLY `research/05_exact_theta_stages/stage26_theta_c7` excluding `scratch/`) at EVERY milestone: (a) Cycle Launch, (b) Mid-Cycle Blackboard + Archive Guard, and (c) Final Zero-Shared-Code Audit.

## 6. Execution Loop & Stop Conditions
Run **Cycle 1** cleanly end-to-end (5-Min Archive Guard + Blackboard Invention -> Minute-5 Gate-`G1`/`W32.3`/Asymptotic Pre-Flight -> Parallel Execution across Frontiers U-A, U-B, and L-A/L-B -> Zero-Shared-Code Independent Audit -> GitHub Push), then pause and report honestly to the user with exact corridor status, what survived, what was falsified and why, and sharp Cycle 2 options (NEVER drift into finite sub-problems!).

Begin now: create `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/{dual,primal,synth,integration,scratch}`, initialize `PLAN.md` and `CORE_THEORY_MAP.md`, push Rev 1 to GitHub, check `swarm(action="models")`, set swarm title, launch all 4 workers explicitly pinned to Gemini 4 Neon (XHigh), and wait via `swarm_wait`.
````
