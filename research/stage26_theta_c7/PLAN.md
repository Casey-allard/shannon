# Stage 26 — Exact Asymptotic Shannon Capacity of $C_7$ (`PLAN.md`)

**Revision:** Rev 1 (Campaign Launch — Dec 10, 2026)  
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
| **Phase 0: Launch & Rev 1 Push** | `coordinator` | Create directories, initialize `PLAN.md` & `CORE_THEORY_MAP.md`, push Rev 1 to `origin main`, launch 4-worker Gemini 4 Neon (XHigh) swarm. | `in_progress` |
| **Phase 1: 5-Min Archive Guard & Blackboard** | `theory-integrator` | Deduplicate Cycle 1 candidate mechanisms across all 34 prior campaigns (`Stages 1–25`); publish falsifiable cross-disciplinary blueprints in `integration/CYCLE1_BLACKBOARD.md` covering **U-A**, **U-B (`NL-1` + `NL-2`)**, **L-A**, and **L-B**. | `pending` |
| **Phase 2: Minute-5 Killer Pre-Flight Gates** | `cross-field-synth` | Immediately stress-test every Cycle 1 blueprint before heavy compute: (i) U-A soundness + $\boxtimes$-submultiplicativity on `{C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schläfli-27}` + `W32.3`; (ii) U-B `NL-2` Gate `G1` against `I_5^m, Twisted_C5, J_4, S_8, S_16, J_4^{\boxtimes m}` and 1-vertex deletion `I \setminus \{x_0\}`; (iii) L-A/L-B exact asymptotic break-gate `> 3.258840066218353`. Kill dead ideas at Minute 5. | `pending` |
| **Phase 3: Parallel Execution (No Permission Locks)** | `dual-theorist` & `primal-architect` | **Track 1 (`dual/`):** Execute surviving U-A non-conic $\Phi \in \Delta(\mathcal{G})$ prototype + U-B Chernoff/higher-moment $Z(M)$ hole-packing (`< 0.2175^d`) & $K \ge 3$ sparse-rational contraction + Gate-`G1`-passing `NL-2` phase-rigidity/dilute-void obstruction. **Track 2 (`primal/`):** Execute surviving L-A asymptotic $d \to \infty$ non-periodic/probabilistic-combinatorial or non-convex Bohr/renormalization construction + L-B degree-2+ $\mathbb{F}_7^d$ algebraic varieties & non-`baseR5` asymmetric weighted cores. | `pending` |
| **Phase 4: Zero-Shared-Code Independent Audit & Checkpoint** | `cross-field-synth` & `coordinator` | Re-derive and independently verify 100% of surviving Cycle 1 claims with zero shared code (`synth/CYCLE1_AUDIT_SYNTHESIS.md`), update `PLAN.md` and `CORE_THEORY_MAP.md`, clean binaries/scratch, push to `origin main`, and report Cycle 1 verdict & Cycle 2 options to the user. | `pending` |

---

## 4. Revision & GitHub Checkpoint Log

- **Rev 1 (Launch):** Initialized `research/stage26_theta_c7/`, created `PLAN.md` and `CORE_THEORY_MAP.md`, enforced Zero-Drift Policy and Asymptotic Litmus Test.
