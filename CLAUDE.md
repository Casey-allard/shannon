# Claude Session Entry Guide (`/home/callard/shannon`)

Welcome to the Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) research repository (`Casey-allard/shannon`, branch `main`).
Read this file and follow **all rules in [`AGENTS.md`](AGENTS.md)** strictly.
Repository layout and rules for adding work: [`CONTRIBUTING.md`](CONTRIBUTING.md). Advice for open-ended exploration: [`docs/DISCOVERY_GUIDE.md`](docs/DISCOVERY_GUIDE.md).

---

## 1. Mandatory First Reads (Read ONLY These First — Do NOT Dump Giant Logs)

1. **[`PICKUP.md`](PICKUP.md)** — self-contained session starter: premise check, next task (currently W-01), manifest. Then read **[`HANDOFF.md`](HANDOFF.md)** (ground truth, corrections, traps) and **[`PLAN.md`](PLAN.md)** (the new strategy and prioritized research portfolio).
2. **[`memory/WORKING_STATE.md`](memory/WORKING_STATE.md)** — the short live state sheet (bounds, current frontier, pointers). The old append-only log is archived at `memory/archive/WORKING_STATE_2026-12-18.md`; find older material through `memory/WORKING_STATE_HISTORY.md` and `scripts/archive_search.py`.
3. **[`research/README.md`](research/README.md)** — Index of every campaign, in phase folders `research/NN_<phase>/`. Generated from `research/campaigns.json` by `scripts/research_index.py`; start new campaigns with its `--new` option (see `CONTRIBUTING.md`).
4. **[`docs/HANDOFF_CLAUDE_STEP19.md`](docs/HANDOFF_CLAUDE_STEP19.md)** — historical background briefing for Stages 1–41 + Socratic Steps 1–18; not the current state. Current state is HANDOFF.md.

**Current active campaign:** `research/08_open_exploration/2026-12-18_m3-global-certificate/` (level-2 lower bound for m3(3/5); gap-close). The prior Grand Blackboard through Wave 6 is closed; the main new plan is [`PLAN.md`](PLAN.md).

**Where things live:**

| Path | Contents |
| :--- | :--- |
| `memory/` | `WORKING_STATE.md` (live), `WORKING_STATE_HISTORY.md` (older log), `ARCHIVE_INDEX.sqlite` (search index, gitignored; rebuild with `scripts/archive_index.py --rebuild`) |
| `research/NN_<phase>/<campaign>/` | One folder per campaign, in phases `01_spectral_and_upper_atlas` … `07_mechanism_campaigns`; new work goes in `08_open_exploration/`. Never rename or move a campaign folder. Registry: `research/campaigns.json`; old→new paths: `research/MIGRATION_2026-12-17.json` |
| `docs/` | Cross-campaign docs: `BREAKTHROUGHS.md`, `OPEN_PROBLEMS.md`, `LEAN_VERIFICATION.md`, `REASSESSMENT_2026-12-17.md`, `DISCOVERY_GUIDE.md`, `RESEARCH_CHRONICLE.md` (large), `HANDOFF_CLAUDE_STEP19.md`; `docs/notes/` (early briefings, 2026-12-16 review pack); `docs/archive/` (superseded) |
| `ShannonC7/` + `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` | Lean 4 library (read-only) |
| `scripts/` | `archive_search.py`, `archive_index.py`, `calibration_suite.py`, `repo_health.py`, `research_index.py`, `update_live_stats.py` (writes `stats.json`), `verify_axioms.sh`, `setup_env.sh` |
| `verify/` | Tiered end-to-end audit harness (Nov 29) |
| `search/` | Original lower/upper search code (Nov 29); `verify/` depends on this path |
| `external/c7_proof_bundle/` | Certificates, `MANIFEST.sha256`, `THEOREM_LEDGER.md` (Nov 28) |
| `papers/` | `paper/`, `arxiv_paper_c7_lower/`, `arxiv_paper_c7_lower_v2/` (read-only) |
| `scratch/` | `TMPDIR` for large jobs (gitignored; keep it empty) |
| `.agents/` | Hooks and skills for agent runners |

Do **NOT** read giant chronological archives (`README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `research/05_exact_theta_stages/stage26_theta_c7/PLAN.md`, or old multi-hundred-line stage reports) wholesale into context. Query the full 50+ campaign, 5,800+ file SQLite FTS5 index on demand at zero context cost:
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
   - Run Python as: `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error <script.py>`.
   - Delete compiled ELF binaries and leave `scratch/` completely empty before committing.
   - **STRICTLY READ-ONLY (never modify unless explicitly authorized):** `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/` (gitignored nested Dec 9 clone), and every campaign marked `read-only` in `research/campaigns.json` (stages 7–41 and Socratic steps 12–18).
   - Check repository health anytime via:
     `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py`
   - Commit and `git push origin main` clean verified milestones.
