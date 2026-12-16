# Claude Session Entry Guide (`/home/callard/shannon`)

Welcome to the Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) research repository (`Casey-allard/shannon`, branch `main`).
Read this file and follow **all rules in [`AGENTS.md`](AGENTS.md)** strictly.

---

## 1. Mandatory First Reads (Read ONLY These Two First — Do NOT Dump Giant Logs)

1. **[`docs/HANDOFF_CLAUDE_STEP19.md`](docs/HANDOFF_CLAUDE_STEP19.md)** — Complete Past / Present / Future master briefing covering Stages 1–41 + Socratic Steps 1–18, all permanent seals, the exact unsealed frontier, and the Step 19+ battle plan.
2. **[`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)** — Compact live working-memory anchor (update whenever a genuine mathematical finding, refutation, or step completes).

Do **NOT** read giant chronological archives (`README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `research/stage26_theta_c7/PLAN.md`, or old multi-hundred-line stage reports) wholesale into context. Query the full 50+ campaign, 4,300+ file SQLite FTS5 index on demand at zero context cost:
```bash
PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"
# Flags: --code (scripts), --lean (Lean 4 theorems), --all (everything), --raw (exact FTS5)
```

---

## 2. Exact Certified Ground-Truth Corridor (100% Honest Status)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Pure-kernel Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only):**
  `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7)) ≈ 3.3176672073940954`
- **Independently audited `d = 700` `C23` lower checkpoint (`500,650,591` pairs verified `0` conflicts):**
  `3.2588407547461085 < Theta(C_7) <= vartheta(C_7) ≈ 3.3176672073940954`
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**

---

## 3. Non-Negotiable Operating Constitution (Zero Drift, Zero Excuses)

1. **Prior Art Check Before Pitching:** Run `scripts/archive_search.py` using both the proposed phrasing AND its underlying mathematical primitives before proposing any mechanism or experiment. Prior hits are **diagnostic** (showing *which hidden assumption failed before*), never a blanket stop sign.
2. **Calibration Quartet First:** Calibrate every upper-bound or structural claim against `scripts/calibration_suite.py`:
   - `W32.3` Complement-Sacrifice Window: $\Phi(C_5)=\sqrt{5},\,\Phi(C_7)<\vartheta_7 \implies \Phi(\overline{C_7}) \in (2.109916264,\;\sqrt{5}]$.
   - Gate `G1`: Must NOT over-kill $C_5^{\boxtimes 2m}$ (both linear AND nonlinear keyed-flat $C_5^4$).
   - Ghost `G0` & Null `A38-3`: Must separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (`G0`), and empirical patterns must beat size-matched random-MIS nulls (`A38-3`).
   - Positive Control (`Haemers G_27`): $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$.
3. **Zero Side-Quests, Zero Arbitrary Limits, Zero Quit Talk, Zero Defensiveness:**
   - Stay strictly on $\Theta(C_7)$ / $C_7^{\boxtimes n}$ / $(\mathbb{R}/3.5\mathbb{Z})^n$. Do **NOT** retreat into sub-`C23` finite-power trophy chasing (`<= 3.2588407548`) or unrelated toy-graph mini-careers unless the user explicitly asks.
   - **NEVER** impose arbitrary time/size/compute caps, premature kill gates, or suggest stopping/pausing/stepping back.
   - If the user catches an error, overclaim, or duplicate idea: acknowledge it in one plain sentence and fix it immediately.
4. **Zero-Shared-Code Verification:** Never trust a single low-accuracy solver residual (`SCS` `1e-5` overshoot) or unverified script. Independently verify every theorem, certificate, and `0`-conflict code with a standalone script (`python -B -W error`) and dual solvers (`CLARABEL`/`HIGHS`/`SymPy`/CP-SAT) or strict primal/dual matrix projections.
5. **Never Work in a Silo (user rule, 2026-12-15):** Before and during *every* step, search the repo for prior work that helps, or that could spark a new idea combined with the current path. Sources: `scripts/archive_search.py`, stage reports, Socratic steps, seals, blackboard files, and other seats' outputs. Always cross-pollinate: connect each new result to everything else in the project, and state those connections. Never restart a line of work already shown unable to decide $\Theta(C_7)$. Every agent brief must carry this rule.
6. **Hardware & Read-Only Hygiene:**
   - Default `CUDA_VISIBLE_DEVICES=""` unless the user explicitly authorizes the local RTX 4090.
   - Run Python as: `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch /home/callard/shannon/.venv/bin/python -B -W error <script.py>`.
   - Delete compiled ELF binaries and leave `research/stage26_theta_c7/scratch/` completely empty before committing.
   - **STRICTLY READ-ONLY (never modify unless explicitly authorized):** `ShannonC7/`, `paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (gitignored nested Dec 9 clone), and closed `research/stage1..41/` and `research/socratic_step12..18/`.
   - Check repository health anytime via:
     `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py`
   - Commit and `git push origin main` clean verified milestones.
