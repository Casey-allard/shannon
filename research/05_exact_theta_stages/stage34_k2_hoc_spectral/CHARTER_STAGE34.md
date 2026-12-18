# Stage 34 Charter — Exact Solution of $\Theta(C_7)$: Adversarial Direction Audit, Historical Cross-Pollination & Option 4 Unrestricted Quorum Lab

- **Created:** 2026-12-12 | **Base Commit:** `3d73dcc` (`Stage 33 Rev 82`, `origin/main`)
- **Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/`
- **North Star (The ONLY Goal That Counts):** Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
  $$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
- **Certified Ground-Truth Corridor (Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ Remain Open):**
  - Pure-kernel in-repo Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only): $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$.
  - Independently audited `d = 700` physical lower checkpoint (Stage 26 Cycle 23): $3.2588407547461085 < \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$.

---

## 1. Standing User Mandate (Zero Sprawl, Zero Arbitrary Kill-Gates!)

1. **Above all else, solve unrestricted $\Theta(C_7)$:** If ANY candidate direction in Stage 34's draft Option 4 (`Chokepoint 1: FULL \mathcal{K}_2^*`, `Chokepoint 2: Lemma 34-HOC/Flat`, `Chokepoint 3: Constructive \Delta_{\mathrm{ctx}} / G5 / G10`) is sprawling off into something inconsequential to actually solving $\Theta(C_7)$, **Phase 0's Chief Adversarial Strategic Advisor (`Claude Opus 5.5 High`) + Historical Auditor (`theory-integrator`) must ruthlessly expose and re-engineer it BEFORE Beat 1 begins!**
2. **Full Historical Pre-Check (Local + GitHub `git log`):** Confirm across all ~150+ stages (`273+` commits) that zero proposed mechanisms repeat already-sealed `Class A` walls (e.g., `Stage23C2.lean`, `Thm F13`, `Thm W22.3'`, `Thm W31.4`, `Thm 32-3B.1`, `Thm 33-C2.1/C2.2`, `R33-1/R33-2`), while actively mining unexploited cross-disciplinary connections across physics, geometry, operator algebras, additive combinatorics, and prior repo theorems!
3. **Constructive Mathematical Diagnostics — ZERO Arbitrary Kill-Gates:** Never impose artificial wall-clock, RAM, or Minute-1/5 kill-switches. Use our **Ghost Bank (`G1–G8`)**, **Positive Control (`Haemers G_27`)**, **3-Control Calibration (`C_5, C_6, C_7^c`)**, **`W32.3`**, and **Mandatory Dual-Certificate Discipline** (primal local-search values are NEVER reported as upper bounds; stop non-obstructive property transfers and relabelings!) strictly as constructive mathematical engineering standards!

---

## 2. Stage 34 Architecture & Workflow

- **Active 6-Chair Cross-Family Quorum:** `theory-integrator`, `exact-value-theorist`, `infdim-geometer`, `harmonic-physicist`, `cross-field-synth` (`Gemini 4 Neon XHigh`) + **`adversarial-repair` (`Claude Opus 5.5 High` — Chief Adversarial Strategic Advisor & Proof Auditor)**.
- **Phase 0 (Parallel History Check + Adversarial Direction Rethink):**
  - `@adversarial-repair` (`Claude Opus 5.5 High`) $\to$ `00_ADVERSARIAL_DIRECTION_AUDIT.md`
  - `@theory-integrator` (`Gemini 4 Neon XHigh`) $\to$ `00_HISTORY_CHECK_STAGE34.md`
- **Phase 1 (Live 6-Chair Collaborative Blackboard Think Tank + Blueprint Checkpoint `Rev 83`):**
  - Beat 1 (`beat1/`): All 3 invention chairs (`exact-value-theorist`, `infdim-geometer`, `harmonic-physicist`) read BOTH Phase-0 documents and pitch solution-engineered, cross-pollinated blueprints.
  - Beat 2A (`beat2/`): `@adversarial-repair` (`Opus 5.5 High`) + `@cross-field-synth` (`Neon XHigh`) red-team, repair, and run zero-shared-code diagnostic probes.
  - Beat 2B: `@theory-integrator` locks `01_STAGE34_QUORUM_BLUEPRINT.md` $\to$ commit & push `Rev 83` to `origin/main`.
- **Phase 2 (Uncapped Parallel Execution with Live `[spark]` Cross-Pollination):**
  - All 3 invention chairs execute the re-engineered unrestricted Option 4 tracks (`phase2_track1/`, `phase2_track2/`, `phase2_track3/`) with full machine-readable JSON receipts and mandatory dual certificates.
- **Phase 3 (Cross-Family Dual Audit & Constructive Repair):**
  - `@adversarial-repair` (`Opus 5.5 High`) $\to$ `phase3_audit/STAGE34_ADVERSARIAL_REPAIR.md`
  - `@cross-field-synth` (`Neon XHigh`) $\to$ `phase3_audit/STAGE34_INDEPENDENT_AUDIT.md`
- **Phase 4 (Plain-English Master Synthesis, Top-Level Sync & GitHub Push `Rev 84`):**
  - `@theory-integrator` $\to$ `STAGE34_REPORT.md` $\to$ update `README.md`, `docs/OPEN_PROBLEMS.md`, `CORE_THEORY_MAP.md`, `PLAN.md` (NEVER `RESULTS.md`!), push `Rev 84`.

---

## 3. Strict Hardware & Repository Hygiene

- **ZERO LOCAL GPU USAGE:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (external job owns local RTX 4090).
- **CPU Thread Budget (`<= 24T` total across swarm):** `<= 6T` per active worker during 3-way parallel phases.
- **Filesystem & Read-Only Guards:** `TMPDIR=/home/callard/shannon/scratch` (leave empty when done; delete temporary compiled binaries), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `Vast.ai = NO-GO`. Strictly read-only: `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, and `research/stage1..33/`.
