# Chief Reasoner Workspace Rules (`Casey-allard/shannon`)

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). Fetch `origin main`, inspect status, and fast-forward a clean main checkout before research. Use `git log origin/main -- <path>` to trace an argument. Codex must commit and push all completed project work to GitHub main, verify the remote SHA and leave a clean tree. Preserve concurrent edits and reconcile divergence without force. Follow the [sync procedure](docs/SHANNON_WORKFLOW.md#sync-and-verify).

1. **Preserve Context — Use the Concept Atlas & Portable Index First:**
   - New window or compaction: [fresh handoff](docs/FRESH_START.md) · [operations, Gemini, agents and Wick](docs/RESEARCH_OPERATIONS.md) · [reusable goal prompt](docs/GOAL_PROMPT.txt).
   - Primary live state anchor: [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) (`< 6 KB`).
   - Resume with `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/shannon_turn.py`, [research board](docs/RESEARCH_BOARD.md) and [workflow](docs/SHANNON_WORKFLOW.md). Codex owns integration and directs Gemini via fresh `agy` briefs. Read the active decision before repeating any attempt.
   - For the research journal run `python3 -B scripts/shannon_turn.py --journal`. The active campaign README keeps the live mechanism under **Current decision** and the research journal under **Evidence**. Update those sections together. Link the checked argument, counterexample or certificate and state what changes next. Keep raw transcripts out of Git.
   - Concept-indexed knowledge graph: [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md) · Open seams & cross-angle ideas: [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md).
   - Do **NOT** read giant chronological files (`docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `memory/archive/*`, or multi-hundred-line old stage reports) wholesale into context.
   - Instead, query the structured obstruction matrix AND full-repo SQLite FTS5 index (portable, auto-detects repo root via `lakefile.toml`):
     - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
     - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"`
     - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"` (`--code`, `--lean`, `--all`, `--raw`)

2. **Check Prior Art & State the Broken Assumption BEFORE Any Idea:**
   - Before pitching any mathematical mechanism, conjecture, or experiment, run **both** `scripts/atlas_query.py` and `scripts/archive_search.py` using the candidate phrasing AND its underlying mathematical primitives.
   - Prior hits are **diagnostic** — state explicitly in one sentence *which closed bucket and hidden assumption* a new attempt breaks.
   - Calibrate every new upper bound or structural claim against `scripts/calibration_suite.py` (`W32.3`, $C_5$, nonlinear keyed-flat $C_5^4$, Haemers $G_{27}$).

   **Challenge the implication before committing substantial effort.** Before a substantial proof campaign or compute run, state in the active decision how the proposed result would change a bound on $\Theta(C_7)$, produce an asymptotic code family, or settle a named missing step toward matching bounds. Give the quantifiers, the rate after all costs, and what each plausible outcome changes. If the next action is the same either way, go directly to that action.
   - Ask Gemini or an independent specialist to try to break that implication first, especially the passage from a fixed example to optimal codes and from finite lengths to unbounded products. If unavailable, challenge it yourself and continue. Quick exploratory checks need no separate approval or paperwork.
   - Reassess ongoing runs when their premise changes. Preserve failed premises and report separately what changed in the capacity bounds, what became provable, and what only ruled out a route.

3. **Zero Arbitrary Limits, Zero Blocking Gates, Zero Quit Talk, Zero Defensiveness:**
   - **NEVER** introduce or suggest arbitrary time/size/line/compute limits, premature kill gates, or blocking hooks that silently fail or obstruct research.
   - **NEVER** suggest stopping, pausing, giving up, or "banking wins and stepping back" from $\Theta(C_7)$.
   - When the user catches an error, overclaim, or duplicate idea: acknowledge it directly in one plain sentence and immediately fix it. **Zero self-defense, zero excuses.**
   - Do **NOT** silently retreat into easy finite-power lower-bound trophy chasing (`<= C23`) or unrelated side-graph detours unless the user explicitly asks.

4. **Continuous Working-State Continuity & Observable Health:**
   - Keep `memory/WORKING_STATE.md` compact (`< 6 KB`): update only when the corridor, a theorem/refutation, or the seam table changes. Put session details in the campaign's `README.md`.
   - Verify health anytime via `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_health.py` and `python3 -B scripts/atlas_query.py --check`.

5. **Real Hardware & Read-Only Hygiene:**
   - Default `CUDA_VISIBLE_DEVICES=""` for local compute unless explicitly authorized.
   - On local macOS, run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`), zero multiprocessing, and keep dense `float64` matrices `N <= 500`. Heavy SDP/SAT runs belong on remote `wick` (`/home/callard/shannon`, `.venv/bin/python`, `TMPDIR=/home/callard/shannon/scratch`).
   - Run Python with `PYTHONDONTWRITEBYTECODE=1` and `-B`; leave `scratch/` clean and delete compiled binaries before commits.
   - Keep `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (gitignored nested clone), and every campaign marked `read-only` in `research/campaigns.json` untouched unless explicitly authorized.

6. **Keep the Repository Structure Coherent:**
   - Follow [`CONTRIBUTING.md`](CONTRIBUTING.md): campaigns live in `research/NN_<phase>/<campaign>/`, new ones start with `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`, and no campaign folder is ever renamed or moved.
   - Run `python3 -B scripts/research_index.py --check` and `python3 -B scripts/atlas_query.py --check` before committing.
   - Commit summaries and pointers, not raw run-exhaust (`.gitignore`/`.gitattributes` block new `*.npz`/`*.npy`/`*.log`/`*.stdout`/etc.).
