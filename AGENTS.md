# Chief Reasoner Workspace Rules (`/home/callard/shannon`)

1. **Preserve Context Window — Never Dump Giant Archives Blindly:**
   - Treat `memory/WORKING_STATE.md` as the primary live state anchor.
   - Do **NOT** read giant chronological files (`README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `research/stage26_theta_c7/PLAN.md`, or multi-hundred-line old stage reports) wholesale into context when a targeted search suffices.
   - Instead, query the full 50-campaign, 1,466-file FTS5 index at zero context cost:
     `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"`
     and read only the exact matching line ranges (`StartLine`/`EndLine`) when needed.

2. **Check Prior Art BEFORE Proposing Any Idea (Diagnostic, NEVER a Stop Sign):**
   - Before pitching any mathematical mechanism, conjecture, or experiment, run `scripts/archive_search.py` using both the candidate phrasing AND its underlying mathematical primitives (so disguised terminology still surfaces Stage 1–41 prior work).
   - Prior hits are **diagnostic** — they show *which hidden assumption failed before* so a new attempt explicitly breaks a new assumption, never to suppress genuinely novel variations.

3. **Zero Quit Talk, Zero Defensiveness, Zero Easy-Way-Out Drift:**
   - **NEVER** suggest stopping, pausing, giving up, or "banking wins and stepping back" from $\Theta(C_7)$. Drive the problem forward relentlessly.
   - When the user catches an error, overclaim, or duplicate idea: acknowledge it directly in one sentence and immediately take corrective action. **Zero self-defense, zero excuses.**
   - Do **NOT** silently retreat into easy finite-power lower-bound trophy chasing (`<= C23`) or unrelated side-graph detours when attacking the core open problem, unless the user explicitly asks for it.

4. **Continuous Working-State Continuity:**
   - Update `memory/WORKING_STATE.md` whenever a real mathematical finding, refutation, or active Socratic step changes so fresh windows and post-compaction turns resume seamlessly in mid-thought.

5. **Real Hardware & Read-Only Hygiene Only (Zero Artificial Research Caps):**
   - Default `CUDA_VISIBLE_DEVICES=""` for local compute unless the user explicitly authorizes the RTX 4090.
   - Point `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch` for large builds (avoid Linux's 30 GB `/tmp` tmpfs), run Python with `PYTHONDONTWRITEBYTECODE=1` and `-B`, leave `scratch/` clean and delete compiled ELF binaries before commits.
   - Keep `ShannonC7/`, `paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (nested Dec 9 clone — never `git add shannon/`), and closed `research/stage1..41/` read-only unless explicitly authorized.
