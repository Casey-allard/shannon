# How This Repository Is Organized, and How to Keep It That Way

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). Follow the [sync and verification procedure](docs/SHANNON_WORKFLOW.md#sync-and-verify) at entry and after each result. Start from the [active decision](docs/RESEARCH_BOARD.md).

For every contributor, human or AI. Agent entry guides: [`CLAUDE.md`](CLAUDE.md), [`AGENTS.md`](AGENTS.md). Advice for open-ended exploration: [`docs/DISCOVERY_GUIDE.md`](docs/DISCOVERY_GUIDE.md).

## Layout

```
.
├── README.md, RESULTS.md, CONTRIBUTING.md   overview, certified results (read-only), these rules
├── CLAUDE.md, AGENTS.md                     entry guides for AI agents
├── ShannonC7/ + lakefile.toml, lean-toolchain, lake-manifest.json
│                                            pure-kernel Lean 4 library (read-only)
├── research/                                every campaign, one folder each
│   ├── README.md                            generated index (do not edit by hand)
│   ├── campaigns.json                       the registry: single source of truth for the index
│   ├── MIGRATION_2026-12-17.json            old -> new paths from the one reorganization
│   ├── _template/                           skeleton copied for every new campaign
│   └── NN_<phase>/<campaign>/               e.g. 05_exact_theta_stages/stage26_theta_c7/
├── docs/                                    cross-campaign writing: syntheses, open problems, guides
│   ├── notes/                               early briefings and the 2026-12-16 review pack
│   └── archive/                             superseded documents
├── memory/                                  WORKING_STATE.md (live state), WORKING_STATE_HISTORY.md
├── papers/                                  paper sources and arXiv bundles (read-only)
├── external/c7_proof_bundle/                certificate bundle with MANIFEST.sha256
├── search/                                  original lower/upper search code (verify/ depends on this path)
├── verify/                                  tiered end-to-end audit harness
├── scripts/                                 archive search/index, calibration suite, repo health, research index, layout check
└── scratch/                                 TMPDIR for big jobs (gitignored, keep it empty)
```

## Running a campaign

1. **Search first.** `scripts/archive_search.py "<idea>"` and again with the idea's underlying primitives. Read the hits that matter and note which hidden assumption failed before.
2. **Create the folder.** `python -B scripts/research_index.py --new <phase> <slug> "<question>"` makes `research/<phase>/<YYYY-MM-DD>_<slug>/` from `_template/` and registers it. New work goes in `08_open_exploration` unless you open a new phase (add it to `research/campaigns.json`, then rerun the script).
3. **Fill in the README header**: the question, what it builds on (paths), and which assumption from the diagnostic map (`memory/WORKING_STATE.md` §2) it breaks.
4. **Keep everything for the campaign inside its folder**, using the standard interior that `_template/` documents in its "Folder layout" table: `checks/` for standalone verifiers, `data/` for small curated inputs, `runs/` for agent/compute output, `artifacts/` for preserved certificate blobs. Commit the result and a pointer to it — a short `runs/SUMMARY.md` and the claims in the campaign README — not the raw exhaust. Big intermediates go in `scratch/` (the gitignored TMPDIR) or outside git. Since 2026-12-22 the repo guardrails (`.gitignore`, `.gitattributes`) already block **new** `*.npz`/`*.npy`/`*.stdout`/`*.stderr`/`*.err`/`*.out`/`*.log`; use `git add -f` (or a narrow negation) only for a genuine artifact you mean to preserve.
5. **Log as you go**, negative results included.
6. **After any real finding, refutation or finished step**, update `memory/WORKING_STATE.md`: §4 (current frontier) and §5 (dated log, newest at the bottom).
7. **When the campaign ends**, write its closing summary and set its status to `closed` in `research/campaigns.json`.

## Rules that keep the structure coherent

- **Never rename or move a folder under `research/` once it exists.** Other files hardcode its path.
- **Find the repo root robustly in new code**:
  `ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())`.
  Avoid `parents[k]` counting and absolute `/home/...` paths; they break when anything moves.
- **One campaign, one folder.** Cross-campaign syntheses belong in `docs/`.
- **Campaign interior is conventional, not free-form.** New campaigns start from `_template/` (README, `checks/`, `data/`) and follow its "Folder layout" table. Compute output belongs in `runs/` with a committed summary, preserved blobs in `artifacts/`, and never as loose `.npz`/`.log`/`.stdout` files at the campaign root.
- **Before committing**, run `python -B scripts/research_index.py --check` (the correctness gate: registry ↔ folders ↔ generated READMEs) and `python -B scripts/repo_health.py`, leave `scratch/` empty, and commit no compiled binaries or `__pycache__` (run Python with `PYTHONDONTWRITEBYTECODE=1 ... python -B`). `python -B scripts/repo_layout_check.py` is a non-blocking bloat/naming report — run it when you change research layout or after large agent runs.
- **Read-only:** `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, the gitignored nested clone `shannon/`, and every campaign marked `read-only` in `research/campaigns.json`.

## What counts as a result

Give every claim one status: **proved (Lean)**, **proved (written proof, independently reviewed)**, **computer-assisted (exact arithmetic)**, **numerical**, **refuted**, or **conjecture**.

- **Calibrate upper bounds and structural claims** with `scripts/calibration_suite.py`. A claim must not over-kill C₅ (Θ = √5, including C₅^⊠2m and the nonlinear keyed-flat C₅⁴ codes). It must allow Θ(G₂₇) ≤ 7 < 9 = ϑ(G₂₇). It must put Φ(C̄₇) in the W32.3 window (2.109916264, √5]. It must separate exact zero-conflict codes from flat random ghosts and beat size-matched random-MIS nulls.
- **Verify independently.** Use a standalone script that shares no code with the computation, run with `python -B -W error`, plus exact rationals or two solvers (CLARABEL, HiGHS, SymPy, CP-SAT). Never accept a single low-accuracy SDP residual: SCS at 1e-5 has produced false values here before.
- **Moving the corridor** (3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) ≈ 3.3176672074) needs a certificate that someone else can rerun.
