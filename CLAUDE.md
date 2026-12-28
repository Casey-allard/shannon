# Claude Session Entry Guide (`Casey-allard/shannon`)

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). Follow the [sync and verification procedure](docs/SHANNON_WORKFLOW.md#sync-and-verify) at entry and after each result. Start from the [active decision](docs/RESEARCH_BOARD.md).

Welcome to the Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) research repository (`Casey-allard/shannon`, branch `main`).
Read this file and follow **all rules in [`AGENTS.md`](AGENTS.md)** strictly. Layout & contribution rules: [`CONTRIBUTING.md`](CONTRIBUTING.md).

---

## 1. Mandatory First Reads (Concise — Do NOT Dump Giant Logs)

1. **[`PICKUP.md`](PICKUP.md)** — premise check, hardware hygiene, and manifest.
2. **[`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)** — compact live state sheet (`< 6 KB`: corridor, benchmarks, 5 open seams and S5 closeout).
3. **[`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)** — concept-indexed knowledge graph across 8 mathematical domains and the obstruction records.
4. **[`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)** & **[`PLAN.md`](PLAN.md)** — five open seams and the S5 closeout, cross-angle synthesis matrix, and current priority order.
5. **[`HANDOFF.md`](HANDOFF.md)** — durable traps (never repeat closed families or trust single low-accuracy solver residuals).

**Where things live:**

| Path | Contents |
| :--- | :--- |
| `docs/MATHEMATICAL_ATLAS.md` | Concept-indexed map by math domain (8 domains) |
| `docs/SYNTHESIS_PLAYBOOK.md` | Open seams (`S1`–`S6`), cross-angle combinations, 4-step invention protocol |
| `docs/OBSTRUCTION_MATRIX.json` | Machine-readable obstructions and seam status (query via `scripts/atlas_query.py`) |
| `memory/WORKING_STATE.md` | Compact live state (`< 6 KB`); old logs in `memory/archive/` |
| `research/NN_<phase>/<campaign>/` | One folder per campaign; generated index [`research/README.md`](research/README.md) from `research/campaigns.json` |
| `ShannonC7/` + `lakefile.toml` | Read-only pure-kernel Lean 4 library (74 files, 20,010 theorems, `0 sorry`) |
| `scripts/` | `atlas_query.py`, `archive_search.py`, `archive_index.py`, `calibration_suite.py`, `research_index.py`, `repo_health.py`, `repo_layout_check.py`, `verify_axioms.sh` |
| `papers/`, `external/`, `verify/`, `search/` | Read-only papers, external bundles, audit harness, original search code |
| `scratch/` | `TMPDIR` for large builds (gitignored; keep empty) |
| `.agents/` | Hooks and skills for agent runners |

Query structured obstructions and full-text archives portably (works on macOS and Linux — auto-detects repo root via `lakefile.toml`):
```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"
# Flags: --code (scripts), --lean (Lean 4 theorems), --all (everything), --raw (exact FTS5)
```

---

## 2. Exact Certified Ground-Truth Corridor

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Pure-kernel Lean 4 (`ShannonC7/Main.lean`, read-only):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) ≈ 3.3176672073940954`
- **Audited `d = 700` `C23` lower checkpoint:** `3.2588407547461085 < Theta(C_7) <= vartheta(C_7) ≈ 3.3176672073940954`
- **Exact-$\mathbb{Q}$ finite quantum theorems (Bucket 49):** `alpha_q(C_7^2) = alpha_qc(C_7^2) = 10` and `alpha_q(C_7^3) <= alpha_qc(C_7^3) <= 35 < vartheta(C_7^3)` (not yet an all-$d$ bound).
- **Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**

---

## 3. Non-Negotiable Operating Constitution

1. **Prior Art & Broken Assumption First:** Run `scripts/atlas_query.py` AND `scripts/archive_search.py` using both your candidate phrasing and its mathematical primitives before proposing any idea. State one sentence naming which closed bucket/assumption you are breaking.
2. **Calibration Quartet First:** Calibrate every upper bound or structural claim via `scripts/calibration_suite.py` (`W32.3`, $C_5$ incl. nonlinear keyed-flat $C_5^4$, ghost/null controls `G0`/`A38-3`, Haemers $G_{27}$).
3. **Zero Side-Quests, Zero Arbitrary Limits, Zero Quit Talk, Zero Defensiveness:** Stay on $\Theta(C_7)$; never add arbitrary time/compute caps or suggest stopping; acknowledge caught errors in one plain sentence and fix immediately.
4. **Zero-Shared-Code Verification:** Never trust a single low-accuracy solver residual (`SCS` `1e-5`). Verify independently with `python3 -B -W error` and exact rationals (`Fraction`) or dual solvers (`CLARABEL` + `HiGHS`/`SymPy`/CP-SAT).
5. **Cross-Pollinate Across Domains:** Use the cross-angle matrix in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md) — combine verified artifacts across domains instead of working in silos.
6. **Hardware & Read-Only Hygiene:**
   - Default `CUDA_VISIBLE_DEVICES=""`. On local macOS, run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`) with light RAM (`< 40 MB`). Heavy SDP/SAT runs belong on remote `wick` (`/home/callard/shannon`, `.venv/bin/python`).
   - Strictly read-only: `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (gitignored nested clone), and every `read-only` campaign in `research/campaigns.json`.
   - Before committing: run `scripts/research_index.py --check`, `scripts/atlas_query.py --check`, and `scripts/repo_health.py`.
