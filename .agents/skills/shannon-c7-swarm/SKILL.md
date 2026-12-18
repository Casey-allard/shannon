---
name: shannon-c7-swarm
description: >-
  Runbook for launching and managing a cross-family adversarial discovery swarm
  on Theta(C_7) (only when the user explicitly invokes /swarm). Covers the
  7-chair Gemini 4 Neon + Claude Opus 5.5 adversarial proof auditor setup,
  zero-shared-code dual Phase-3 audits, doc sync, and zero-mention closure.
---

# Shannon $\Theta(C_7)$ Cross-Family Discovery Swarm Runbook

*Activate ONLY when the user explicitly invokes `/swarm` or asks to orchestrate a multi-agent Stage campaign.*

## 1. Proven Cross-Family Quorum Setup
- Use `workspace: "inherit"` for all chairs (avoids stale branch/worktree merge conflicts).
- Pin **`adversarial-repair`** to `Claude Opus 5.5 (High)` (`claude-opus-5-5-high`) for cross-family proof checking & counterexample hunting; keep coordinator and remaining chairs on `Gemini 4 Neon (XHigh)` (`gemini-4-neon-xhigh`).
- Create a fresh campaign directory `/home/callard/shannon/research/stage<N>_<slug>/` with `{phase0_blackboard,phase1_moves,phase3_audit}` and `scripts/` subdirectories.

## 2. Four-Phase Execution Flow (Zero Arbitrary Time/Compute Caps)
1. **Phase 0 (History Check + Live Blackboard + Blueprint Lock):**
   - `theory-integrator` runs `scripts/archive_search.py` across all 4,100+ indexed files and writes `00_HISTORY_CHECK_STAGE<N>.md`.
   - `adversarial-repair` (Opus 5.5) vets every proposed direction and proves Beat-0A sharpening lemmas.
   - All chairs cross-pollinate on the board; lock `01_STAGE<N>_QUORUM_BLUEPRINT.md` and commit Phase 0 before Phase 1.
2. **Phase 1 (Parallel Deep Execution):**
   - Run move chairs in parallel (`<= 5T` CPU per chair via `OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=5`), keeping `adversarial-repair` and the Audit-B chair parked cleanly for Phase 3.
   - Emit live unbuffered board milestones whenever a decisive theorem, number, or counterexample lands.
3. **Phase 3 (Dual Zero-Shared-Code Audits A & B in Parallel):**
   - **Audit A (`Claude Opus 5.5 High`):** Independent line-by-line proof audit and counterexample hunt (`AUDIT_A_PROOFS_OPUS55.md`).
   - **Audit B (`Gemini 4 Neon XHigh`):** Brand-new standalone replay scripts from scratch (ZERO imports from `phase1_moves/`) checking every number, solver residual, eigenvalue, and link (`AUDIT_B_REPLAY_NEON.md`).
   - Grade every claim honestly: `CERTIFIED`, `CERTIFIED WITH PRECISION FIX`, or `REFUTED / OVERREACH`.
4. **Phase 4 (Reconciliation, Doc Sync, Health Check & Zero-Mention Closure):**
   - `theory-integrator` writes `STAGE<N>_REPORT.md` enforcing 100% of Audit A & B corrections.
   - Sync `memory/WORKING_STATE.md`, `README.md`, `docs/OPEN_PROBLEMS.md`, `docs/RESEARCH_CHRONICLE.md`, `research/05_exact_theta_stages/stage26_theta_c7/CORE_THEORY_MAP.md`, and `PLAN.md`.
   - Run `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py --fix`, verify zero stray ELF binaries or broken links, commit explicit paths, push to `origin/main`, and post a zero-`@mention` closure message on the board.
