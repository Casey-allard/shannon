# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$)

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). Agents start with [AGENTS.md](AGENTS.md) and the [current research board](docs/RESEARCH_BOARD.md). Run `git fetch origin main`, check the tree, fast-forward clean main and run `python3 -B scripts/shannon_turn.py` to see the active decision. See [sync and verification](docs/SHANNON_WORKFLOW.md#sync-and-verify).

Research repository attacking the exact asymptotic Shannon capacity of $C_7$:

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$

**Audited bounds.** $3.2588576710968 < \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672073940954$. The lower endpoint comes from [our exact replay of Jason Champagne’s partial code](research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTERNAL.md). Our Lean lower bound remains `3.258840066218353`. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

---

## Start Here (Humans & AI Agents)

[Fresh-window onboarding and full research handoff](docs/FRESH_START.md) includes the restart prompt, proof map, recent findings and unresolved implications.

| If you want to… | Go to… |
|---|---|
| Resume the [live mechanism](docs/RESEARCH_BOARD.md#current-blackboard) and [research journal](docs/SHANNON_WORKFLOW.md#live-mechanism-and-research-journal) | Run `python3 -B scripts/shannon_turn.py` for the decision. Add `--journal` for the evidence and history command. |
| Check research ownership, evidence and the next proof obligation | [Research board](docs/RESEARCH_BOARD.md) · [Campaign evidence](docs/CAMPAIGN_EVIDENCE.md) · [Live state](memory/WORKING_STATE.md) |
| Resume a session in 60 seconds | [`PICKUP.md`](PICKUP.md) → [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md) |
| Understand **everything** learned & closed (by math domain, not dates) | [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md) |
| See the **4 open seams** & historical suggestions to invent new math | [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md) · [`PLAN.md`](PLAN.md) |
| Avoid repeating prior work (indexed buckets, queryable JSON) | [`docs/OBSTRUCTION_MATRIX.json`](docs/OBSTRUCTION_MATRIX.json) · [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md) |
| Browse all campaigns & results | [`research/README.md`](research/README.md) (generated from [`research/campaigns.json`](research/campaigns.json)) |
| Check certified Lean 4 theorems & exact-$\mathbb{Q}$ certificates | [`ShannonC7/`](ShannonC7/) · [`docs/LEAN_VERIFICATION.md`](docs/LEAN_VERIFICATION.md) · [`2026-12-21_quantum-alphaq-c7-exact-certs/`](research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/README.md) |
| Know the rules & traps before editing or computing | [`CONTRIBUTING.md`](CONTRIBUTING.md) · [`HANDOFF.md`](HANDOFF.md) · [`AGENTS.md`](AGENTS.md) |

---

## Four-Layer Architecture

1. **Certified Core (Read-Only):** [`ShannonC7/`](ShannonC7/) (74 Lean 4 files, 20,010 theorems, `0 sorry`), [`RESULTS.md`](RESULTS.md), [`papers/`](papers/), [`external/`](external/), [`verify/`](verify/), [`search/`](search/).
2. **Synthesis Hub (Concept-Indexed Knowledge Graph):** [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md) (8 mathematical domains), [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md) (4 open seams + cross-angle synthesis matrix), [`docs/OBSTRUCTION_MATRIX.json`](docs/OBSTRUCTION_MATRIX.json) (indexed obstructions).
3. **Portable Search & Validation Tools (`scripts/`):**
   ```bash
   python3 -B scripts/atlas_query.py --open-seams           # list the 4 open seams & cross-angle hooks
   python3 -B scripts/atlas_query.py --search "positive-map" # search the obstruction matrix
   python3 -B scripts/archive_search.py "<concepts>"        # full-text FTS5 recall over docs/Lean/TeX/code
   python3 -B scripts/calibration_suite.py --selftest       # W32.3, C_5, G_27 calibration quartet
   python3 -B scripts/research_index.py --check             # validate campaign registry ↔ folders ↔ READMEs
   python3 -B scripts/repo_health.py                        # health check (index, syntax, git, solvers)
   ```
   *(All scripts auto-detect the repo root via `lakefile.toml` — works on macOS and Linux. Rebuild local search index anytime with `python3 -B scripts/archive_index.py --rebuild`.)*
4. **Campaign Archive (`research/`):** 8 phase folders (`01_spectral_and_upper_atlas` … `08_open_exploration`), never renamed/moved. New work starts with `python3 -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`.

---

## Historical Archives (Do Not Read Whole — Query via `archive_search.py`)

- [`docs/BREAKTHROUGHS.md`](docs/BREAKTHROUGHS.md) · [`docs/OPEN_PROBLEMS.md`](docs/OPEN_PROBLEMS.md) · [`docs/DISCOVERY_GUIDE.md`](docs/DISCOVERY_GUIDE.md) · [`docs/RESEARCH_CHRONICLE.md`](docs/RESEARCH_CHRONICLE.md)
- Previous snapshots: [`docs/archive/`](docs/archive/) · [`memory/archive/`](memory/archive/) · [`memory/WORKING_STATE_HISTORY.md`](memory/WORKING_STATE_HISTORY.md)

On remote `wick` (32-CPU server for heavy SDPs/SAT), the checkout is `/home/callard/shannon` with `/home/callard/shannon/.venv/bin/python`. Local macOS work runs strictly single-threaded with light RAM (`< 40 MB`).
