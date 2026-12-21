# Pod 6 worker contract (red-team, Round 1 pre-sync)

Campaign root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
(relative to the repository root that contains `lakefile.toml`).

## Mandatory first reads (use the read tool, all of them, before acting)
1. `COMMON_BRIEF.md` at the campaign root.
2. `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (all Buckets 1-28).
3. `checks/README.md`, `checks/verify_candidate.py`, `checks/test_verify_candidate.py`,
   `checks/exclusion_buckets.json`, and `templates/` as needed for your assignment.

## Hard rules
- You are one of exactly 23 workers of Pod 6. **Do not spawn any subagent or agent.**
- Round-1 isolation: do NOT read outputs of other pods (`runs/round1/pod1_*` ... `pod5_*`)
  before the root sends the hard-sync signal. Work only from the map, the existing
  repository, and `checks/`. Only read files outside your own directory; never modify them.
- Write ONLY inside your own directory `runs/round1/pod6_redteam/<your-agent-name>/`.
  Never edit `checks/`, the master map, `ShannonC7/`, `memory/`, or any campaign-level file.
- Never run `git commit`, `git push`, `git switch`, `git restore`. No network needed.
- Always: `export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`; run
  `python3 -B -W error <script>` (Python 3.15, numpy/scipy available; no sympy/mpmath/ortools).
- Keep repo `scratch/` empty. Clean any temporary dirs you create (use tempfile only).
- Do not import candidate evaluators. Independent gate/harness code must be written from the
  spec in COMMON_BRIEF.md / the map, not by importing `checks/verify_candidate.py`.
  Probing the shared verifier as a black box via subprocess is allowed and expected where
  your assignment is about the shared verifier's behaviour.

## Deliverables in your directory (all four)
- `submission.json` following `templates/SUBMISSION_TEMPLATE.json`:
  `agent`, `pod` = `pod6_redteam`, `subteam` = `redteam`, `claim`, `status`,
  `is_candidate` = false, `gate_passed` = false, `scripts`, `outputs`, `files`,
  `falsifier`, `closed_bucket_check` {`closest_buckets`, `why_not_closed`}.
  Status vocabulary: `proved (Lean)`, `proved (written proof)`, `computer-assisted (exact
  arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`.
- `script.py` (or `script_*.py`): runnable, deterministic, exits 0 with `-B -W error`.
- `output.json` (or `output.txt`): the exact captured output of the script(s).
- `README.md`: what is checked, what is exact vs numerical, what is killed / found.

## Reporting
Keep the script self-contained and rerunnable from the repository root with
`python3 -B -W error <your-dir>/script.py`. Print a final one-line JSON summary or
write machine-readable JSON to stdout captured into `output.json`.
