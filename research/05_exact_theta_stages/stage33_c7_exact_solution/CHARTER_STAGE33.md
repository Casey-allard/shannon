# Stage 33 Charter — Exact Solution of $\Theta(C_7)$: Adversarial Direction Rethink & Option 4 Cross-Family Quorum Lab

- **Created:** 2026-12-12 | **Base Commit:** `5f7bb75` (`Stage 32 Rev 80`, `origin/main`)
- **Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage33_c7_exact_solution/`
- **North Star (The ONLY Goal That Counts):** Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
  $$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
- **Certified Ground-Truth Corridor:**
  - Pure-kernel in-repo Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only): $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$.
  - Independently audited `d = 700` physical lower checkpoint (Stage 26 Cycle 23): $3.2588407547461085 < \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$.
  - Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain open.

---

## 1. Mandatory User Course-Correction & Zero-Sprawl Mandate

> *"Above all else, the goal of this project is to find a solution to the shannon capacity cycle 7 problem — if we are sprawling off to things that are inconsequential to the actual $C_7$ problem, please rethink the direction with an adversarial advisor who has proper project history, understanding, and goal context. Pursue Option 4: first review to make sure we haven't already ruled any of this out historically in our work by reviewing project history and math we have already explored; have the agents cross-pollinate their work across each other and across all of the historical math locally and in GitHub to find novel connections and solutions in a blackboard think tank session with expert theorists and adversarial experts engineering the solution to the problem; do not set arbitrary research limits as gates or kill tests."*

### Concrete Implications for Stage 33
1. **Ruthless Relevance Filter (Phase 0 Before Any Compute!):**
   - Do **NOT** blindly execute Stage 32's draft Option 4 (`Track 1: Prop R32-6` linear-only, `Track 2: Conj 32-3B.3' + K_2`, `Track 3: F_49 growing-s MDS` almost-linear) without first putting ALL THREE tracks under an **Adversarial Strategic Direction Audit** by `@adversarial-repair` (`Claude Opus 5.5 High`) + `@theory-integrator` (`Gemini 4 Neon XHigh`)!
   - Explicitly examine where Stages 30–32 may have drifted into **inconsequential side-quests** (e.g., polishing $\mathbb{F}_{49}$ MDS toy exponents when the GGMT linear-to-nonlinear bridge has an unresolved $C_7 \gg 1$ gap; proving yet another negative collapse theorem on $S_3$-3-point without a constructive breakthrough; or isolating linear codes from unrestricted $\Theta(C_7)$).
   - **Re-architect Option 4's 3 parallel tracks** so that **EVERY SINGLE TRACK** has a direct, unblocked, mathematically rigorous line-of-sight to actually **solving unrestricted $\Theta(C_7)$** (whether proving $\Theta(C_7) < \vartheta(C_7)$, proving $\Theta(C_7) = \vartheta(C_7)$ via genuinely asymptotic $n \to \infty$ non-periodic theory — NOT 700D finite-book grinding! — or pinning an exact algebraic/variational characterization of $\Theta(C_7)$!).
2. **Zero Arbitrary Research Limits, Shortcuts, or Kill-Gates:**
   - No Minute-1/Minute-5 kill-first guillotines, no arbitrary timeout/RAM/iteration caps, no rushing, no truncating frontier solvers.
   - Strict provenance tagging on every claim: `[PROVED]`, `[CERTIFIED NUMERIC — EXACT INTEGER]`, `[CERTIFIED NUMERIC — FP]`, `[HEURISTIC NUMERIC]`, `[CONDITIONAL]`, `[OPEN]`, `[WITHDRAWN]`.

---

## 2. Six-Chair Cross-Family Architecture & Stage 33 Phases

- **Active 6-Chair Quorum:** `theory-integrator`, `exact-value-theorist`, `infdim-geometer`, `harmonic-physicist`, `cross-field-synth` (`Gemini 4 Neon XHigh`) + **`adversarial-repair` (`Claude Opus 5.5 High` — Chief Adversarial Strategic Advisor & Proof Auditor)**.
- **Phase 0 (History Check + Adversarial Direction Rethink — Parallel):**
  - `@theory-integrator` $\to$ `00_HISTORY_CHECK_STAGE33.md`: Full ~150+ stage local + GitHub `git log` review of every relevant closed barrier AND every unmined cross-disciplinary goldmine across the entire project.
  - `@adversarial-repair` (`Claude Opus 5.5 High`) $\to$ `00_ADVERSARIAL_DIRECTION_AUDIT.md`: Brutally honest strategic audit of Stage 32's Option 4 against the sole goal of solving $\Theta(C_7)$ — ruthlessly cutting/redirecting inconsequential sprawl and proposing the highest-leverage re-engineered 3-track Option 4 architecture (considering BOTH $\Theta(C_7) < \vartheta(C_7)$ AND $\Theta(C_7) = \vartheta(C_7)$ / exact characterization!).
- **Phase 1 (Live 6-Chair Blackboard Think Tank + Blueprint Checkpoint `Rev 81`):**
  - Beat 1: All 3 invention chairs (`exact-value-theorist`, `infdim-geometer`, `harmonic-physicist`) read BOTH Phase-0 documents and pitch deep, cross-pollinated, solution-engineered blueprints for the re-engineered 3 tracks (`beat1/`).
  - Beat 2A: `@adversarial-repair` (`Opus 5.5 High`) + `@cross-field-synth` (`Neon XHigh`) red-team, repair, and run zero-shared-code diagnostic probes (`beat2/`).
  - Beat 2B: `@theory-integrator` locks `01_STAGE33_QUORUM_BLUEPRINT.md` $\to$ commit & push `Rev 81` to `origin/main`.
- **Phase 2 (Uncapped Parallel Execution with Live `[spark]` Cross-Pollination):**
  - All 3 invention chairs execute the re-engineered Option 4 tracks (`phase2_track1/`, `phase2_track2/`, `phase2_track3/`) with live `[spark]` cross-pollination and full machine-readable JSON receipts.
- **Phase 3 (Cross-Family Dual Audit & Constructive Repair):**
  - `@adversarial-repair` (`Opus 5.5 High`) $\to$ `phase3_audit/STAGE33_ADVERSARIAL_REPAIR.md`
  - `@cross-field-synth` (`Neon XHigh`) $\to$ `phase3_audit/STAGE33_INDEPENDENT_AUDIT.md`
- **Phase 4 (Plain-English Master Synthesis, Top-Level Sync & GitHub Push `Rev 82`):**
  - `@theory-integrator` $\to$ `STAGE33_REPORT.md` $\to$ update `README.md`, `docs/OPEN_PROBLEMS.md`, `CORE_THEORY_MAP.md`, `PLAN.md` (NEVER `RESULTS.md`!), push `Rev 82`.

---

## 3. Strict Hardware & Repository Hygiene

- **ZERO LOCAL GPU USAGE:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (an external job owns the local RTX 4090).
- **CPU Thread Budget (`<= 24T` total across swarm):** `<= 6T` per active worker during 3-way parallel phases.
- **Filesystem & Read-Only Guards:** `TMPDIR=/home/callard/shannon/scratch` (leave empty when done; delete temporary compiled binaries), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `Vast.ai = NO-GO`. Strictly read-only: `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, and `research/stage1..32/`.
