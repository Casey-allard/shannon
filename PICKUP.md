# PICKUP — Start a New Session on $\Theta(C_7)$

**Start with the [research board](docs/RESEARCH_BOARD.md) and [live state](memory/WORKING_STATE.md).** Codex coordinates integration and delegates specific reviews through `agy`.

> **Navigation & durable rules only (2026-12-23).** Volatile numbers live in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md). Concept knowledge lives in [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md). Open seams & cross-angle ideas live in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md). Previous snapshots: [`docs/archive/PICKUP_2026-12-18.md`](docs/archive/PICKUP_2026-12-18.md).

## 1. Premise Check (Run First)

```bash
git status --short --branch
python3 -B scripts/research_index.py --check   # expect: research_index: OK
python3 -B scripts/atlas_query.py --check      # expect: atlas_query: OK (52 buckets, 8 domains, 5 open seams)
python3 -B scripts/atlas_query.py --open-seams # see the open seams (S1, S2, S3, S4, S6)
```

Read in order (all concise): [`AGENTS.md`](AGENTS.md), [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md), [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md), [`PLAN.md`](PLAN.md), [`HANDOFF.md`](HANDOFF.md).

## 2. Off Limits

- Never modify `ShannonC7/`, `papers/`, `RESULTS.md`, or any campaign marked `read-only` in `research/campaigns.json`.
- Never rename or move any folder under `research/`.
- Never append session diaries to `README.md`, `HANDOFF.md`, or `memory/WORKING_STATE.md` — write them in the campaign folder's `README.md`.
- Never quote finite relaxations (`alpha_q`, `VSC`, `m3(3/5)`, `Phi_2`) as asymptotic $\Theta(C_7)$ bounds.

## 3. Mandatory Before Any New Idea or Computation

1. Search **both** structured obstructions and full text:
   ```bash
   python3 -B scripts/atlas_query.py --search "<primitives>"
   python3 -B scripts/archive_search.py "<concepts AND primitives>"
   ```
2. State one sentence: *"This escapes Bucket(s) `[X]` because it drops/breaks assumption `[A]`."*
3. Calibrate against `python3 -B scripts/calibration_suite.py` (`W32.3`, $C_5$, nonlinear keyed-flat $C_5^4$, Haemers $G_{27}$).
4. Start new campaigns with `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`.
5. Verify independently (zero shared code, `python3 -B -W error`, exact rationals or two solvers).

## 4. Hardware & Compute Hygiene

- **Local macOS:** Always set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`, strictly sequential, no multiprocessing, no dense `N > 500` `float64` matrices.
- **Remote `wick` (heavy SDP/SAT):** `/home/callard/shannon` with `.venv/bin/python` and `TMPDIR=/home/callard/shannon/scratch`.
- Leave `scratch/` clean and commit zero `.pyc`, `.dylib`, `.npy`, `.npz`, or `.sqlite` files.
- Label every claim: `proved (Lean)`, `proved (written)`, `computer-assisted (exact)`, `numerical`, `refuted`, or `conjecture`.

## 5. Manifest (Non-Volatile Checks)

```text
MANIFEST
- branch: main                          check: git branch --show-current
- tree clean: yes                       check: git status --short
- research index: OK                    check: python3 -B scripts/research_index.py --check
- obstruction matrix: OK (52 buckets)   check: python3 -B scripts/atlas_query.py --check
- repo health runs                      check: python3 -B scripts/repo_health.py >/dev/null
```
