# Chief Reasoner Workspace Rules (`/home/callard/shannon`)

1. **Preserve Context Window — Query the Full-Repo Index On Demand:**
   - Treat `memory/WORKING_STATE.md` as the primary live state anchor.
   - Do **NOT** read giant chronological files (`README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `research/05_exact_theta_stages/stage26_theta_c7/PLAN.md`, or multi-hundred-line old stage reports) wholesale into context when a targeted search suffices.
   - Instead, query the full 50+ campaign, 4,145-file SQLite FTS5 index (`.md`, `.lean`, `.tex`, `.py`, `.cpp`, `.cu`) at zero context cost:
     `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<concepts>"`
     (`--code` for scripts, `--lean` for Lean 4 theorems, `--all` for everything, `--raw` for exact FTS5 queries), then read only the exact matching line ranges (`StartLine`/`EndLine`).

2. **Check Prior Art BEFORE Proposing Any Idea (Diagnostic, NEVER a Stop Sign):**
   - Before pitching any mathematical mechanism, conjecture, or experiment, run `scripts/archive_search.py` using both the candidate phrasing AND its underlying mathematical primitives so disguised terminology surfaces Stage 1–41 prior work.
   - Prior hits are **diagnostic** — they show *which hidden assumption failed before* so a new attempt explicitly breaks a new assumption, never to suppress genuinely novel variations.
   - Calibrate new upper bounds and structural claims directly against `scripts/calibration_suite.py` (`W32.3`, $C_5$, nonlinear keyed-flat $C_5^4$, Haemers $G_{27}$).

3. **Zero Arbitrary Limits, Zero Blocking Gates, Zero Quit Talk, Zero Defensiveness:**
   - **NEVER** introduce or suggest arbitrary time/size/line/compute limits, premature kill gates, or blocking hooks that silently fail or obstruct research.
   - **NEVER** suggest stopping, pausing, giving up, or "banking wins and stepping back" from $\Theta(C_7)$. Drive the problem forward relentlessly.
   - When the user catches an error, overclaim, or duplicate idea: acknowledge it directly in one plain sentence and immediately fix it. **Zero self-defense, zero excuses.**
   - Do **NOT** silently retreat into easy finite-power lower-bound trophy chasing (`<= C23`) or unrelated side-graph detours when attacking $\Theta(C_7)$, unless the user explicitly asks for it.

4. **Continuous Working-State Continuity & Observable Health:**
   - Update `memory/WORKING_STATE.md` whenever a real mathematical finding, refutation, or active Socratic step changes so fresh windows and post-compaction turns resume seamlessly in mid-thought.
   - Run `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py` anytime to verify index, hook logs, solvers, and git cleanliness.

5. **Real Hardware & Read-Only Hygiene:**
   - Default `CUDA_VISIBLE_DEVICES=""` for local compute unless the user explicitly authorizes the RTX 4090.
   - Point `TMPDIR=/home/callard/shannon/scratch` for large builds (avoid Linux's 30 GB `/tmp` tmpfs), run Python with `PYTHONDONTWRITEBYTECODE=1` and `-B`, leave `scratch/` clean and delete compiled ELF binaries before commits.
   - Keep `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `/shannon/` (gitignored nested Dec 9 clone), and every campaign marked `read-only` in `research/campaigns.json` untouched unless explicitly authorized.

6. **Keep the Repository Structure Coherent:**
   - Follow [`CONTRIBUTING.md`](CONTRIBUTING.md): campaigns live in `research/NN_<phase>/<campaign>/`, new ones start with `python -B scripts/research_index.py --new <phase> <slug> "<question>"`, and no campaign folder is ever renamed or moved.
   - Run `python -B scripts/research_index.py --check` before committing. Advice for open-ended exploration: [`docs/DISCOVERY_GUIDE.md`](docs/DISCOVERY_GUIDE.md).
   - New campaigns follow the `_template/` "Folder layout" (checks/, data/, runs/, artifacts/): commit summaries and pointers, not run-exhaust. The 2026-12-22 guardrails (`.gitignore`, `.gitattributes`) block new `*.npz`/`*.npy`/`*.log`/`*.stdout`/etc.; `python -B scripts/repo_layout_check.py` reports bloat and naming anomalies (non-blocking).
