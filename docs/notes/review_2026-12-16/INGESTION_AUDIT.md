# INGESTION AUDIT — local→origin/main gap, blockers, exact ingest procedure

**Task:** task-3 (ingestion-auditor) · **Prepared:** 2026-12-16 ET · **Companion files:** `STATE_SYNTHESIS.md` (state), plus the attack-plan and GitHub-audit notes in this folder.
**Scope:** the mechanics of fully ingesting the current GitHub state into a fresh session. No mathematics synthesis here except the reading map.
**Anchors (measured):** local HEAD `6b8fddcaacd5efca3036b684926764df111438f3` = 2026-12-14 20:14:31 -0500 · `origin/main` = `bb2c0583495cc95abd3dc270462d2bb3309b81dc` = 2026-12-16 14:20:50 -0500 · local tree clean; HEAD is an ancestor of origin/main (fast-forward only).
**Host:** macOS arm64; `python3` 3.15.0 (`/opt/homebrew/opt/python@3.15/bin/python3.15`); sqlite 3.54.0 with FTS5; `uv 0.12.7`; elan/lake/lean present; g++, rg present. No `.venv`. `/home/callard/shannon` does not exist; `/home` is a read-only root symlink.
**Method:** read-only git (`ls-tree`, `diff`, `show`, `grep` on origin/main), an independent eligible-file count, and a full rehearsal in `/tmp/shannon_ingest_test` (`git archive origin/main` → 4-line path patch → index build → searches → repo_health). No tracked repo file and no git state was touched by this audit (one deliverable file only).

## 0. TL;DR

1. **Do not read the local (`6b8fddc`) docs as current.** They stop at Socratic Step 15; origin/main is at Step 20. Sync first.
2. The gap: **69 commits, 1,229 changed paths = 1,224 added + 5 modified, 0 deleted; +791,918 / −26 lines; tree 7,807 → 9,031 files; 753.3 MB → 1,199.0 MB**. Five new `research/socratic_step16..20` directories (1,222 new files); new `CLAUDE.md` + `docs/HANDOFF_CLAUDE_STEP19.md`.
3. **The index cannot be pulled:** `memory/ARCHIVE_INDEX.sqlite` is gitignored and absent (`memory/` holds only `WORKING_STATE.md`). It is rebuilt locally — measured **14.73 s, 4,756 files → 82,017 chunks, 264.26 MB** from the 137.87 MB eligible text.
4. **Four hardcoded `REPO_ROOT` lines block everything** (`scripts/archive_index.py:31`, `scripts/archive_search.py:17`, `scripts/repo_health.py:18`, `.agents/hooks/_hook_utils.py:15`). Patch them to `Path(__file__)...` (see §4) before any index/search/health command. The other ~3,338 files mentioning `/home/callard/shannon` are prose: do not mass-sed.
5. **`.venv` is absent** (documented commands and all three hooks call `/home/callard/shannon/.venv/bin/python`); `.agents/hooks.json` is therefore dark. But **index + search need only stdlib**: host `python3` 3.15 + SQLite FTS5 is sufficient. `scripts/setup_env.sh` is Linux/apt-only and should not be run here.
6. Fastest order: (verify clean/ancestor) → `git pull --ff-only` → 4-line path patch (commit) → `python3 -B scripts/archive_index.py --rebuild` → `repo_health.py` → smoke queries → Tier-0 read (§5) → write `INGESTION_LEDGER.md` (§6).
7. **The index is disposable and cheap**: `--ensure` after the build is 0.135 s; a first `archive_search.py` with no DB auto-builds it in 13.3 s. Do not copy an index from anywhere.

## 1. Exact local ↔ origin/main gap (measured)

| quantity | local HEAD `6b8fddc` | `origin/main` `bb2c058` | Δ |
|---|---:|---:|---:|
| commits | 304 | 373 | **+69** |
| commit time (ET) | 2026-12-14 20:14:31 | 2026-12-16 14:20:50 | +42 h 06 m |
| tracked files (tree) | 7,807 | 9,031 | +1,224 |
| tree bytes (blob sum) | 753,263,519 | 1,199,046,464 | +445,782,945 (+59.2 %) |
| index-eligible files | 4,244 | 4,756 | +512 |
| index-eligible bytes | 133,064,327 | 137,868,020 | +4,803,693 |
| research top-level dirs | 54 | 59 | +5 |

- `git diff --shortstat HEAD origin/main` → `1229 files changed, 791918 insertions(+), 26 deletions(-)`; status split 1,224 `A` + 5 `M`; 63 distinct directories touched.
- Commit distribution: Dec 14 = 2, Dec 15 = 42, Dec 16 = 25 (first gap commit 22:06:54 Dec 14; last 14:20:50 Dec 16).
- Five modified files: `README.md` (+7/−1), `docs/BREAKTHROUGHS.md` (+98), `docs/OPEN_PROBLEMS.md` (+47/−13), `docs/RESEARCH_CHRONICLE.md` (+16/−5), `memory/WORKING_STATE.md` (+166/−7).
- New directories/files: `research/06_socratic_steps/socratic_step19_blackboard` 1,123 files (52 dirs, 439.1 MB), `socratic_step16_triad` 49 files, `socratic_step18_c7_head_to_head` 31, `socratic_step20_theorists` 10, `socratic_step17_theta_tr_c7` 9; new `CLAUDE.md` (54 lines) and `docs/HANDOFF_CLAUDE_STEP19.md` (118 lines). No new path outside `docs/`, `memory/`, `research/` except `CLAUDE.md`.
- Total tree 1.20 GB; **eligible text = 137.87 MB = 11.5 % of bytes** (4,756/9,031 files = 52.7 %). Most new bytes are non-eligible data (`.npz` 433 MB, `.qgraph` 338 MB, `.txt` 136 MB, `.json` 123 MB at origin/main).

### 1.1 Eligible set (archive_index filter, re-derived from the tree)

`archive_index.iter_target_files()` = files under `research, docs, memory, notes, ShannonC7, verify, search, paper, papers/arxiv_paper_c7_lower, papers/arxiv_paper_c7_lower_v2, scripts` + `README.md`, `RESULTS.md`, `AGENTS.md`; skip any path with a directory in `{.git,.lake,.licenses,.venv,.agents,build,__pycache__,shannon,node_modules,scratch}` or starting with `.`; keep suffixes `.md .lean .tex .py .cpp .cu`.

| kind | files | bytes | chunks after rebuild |
|---|---:|---:|---:|
| code (`.py/.cpp/.cu`) | 3,147 | 57,066,088 | 24,710 |
| doc (`.md`) | 1,487 | 27,524,367 | 14,062 |
| lean (`.lean`) | 119 | 53,093,789 | 43,156 |
| tex (`.tex`) | 3 | 183,776 | 89 |
| **total** | **4,756** | **137,868,020** | **82,017** |

Actual `--rebuild` produced exactly 4,756 files / 82,017 chunks → the filter re-derivation is confirmed. 73 distinct stages. Lean is 52.6 % of all chunks (43,156) but 38.5 % of bytes — dominated by huge files (`ShannonC7/AlphaC7Quad.lean` 22.1 MB, `research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean` 15.5 MB, `ShannonC7/J10ppDataLower.lean` 2.2 MB).

### 1.2 Why reading local docs first would mislead

- Local `memory/WORKING_STATE.md` (221 lines, 62,208 B) ends at **Socratic Step 15**; its final block is “Socratic Step 15 Findings … ready for Step 16”. `origin/main`'s WORKING_STATE (380 lines, 89,693 B) has two new top-level blocks: **“2026-12-16 (end of session) — WHERE WE LEFT OFF”** and “2026-12-16 (later) — lead's full read of the unread review slices”.
- Local docs lack whole sections: `docs/OPEN_PROBLEMS.md` ends at §7; remote adds **§7 (Step 19, Dec 15) and §8 (Step 19–20, Dec 16)**. Local `docs/BREAKTHROUGHS.md` ends at §5; remote adds **§6 and §7**. Local has no `CLAUDE.md` and no `docs/HANDOFF_CLAUDE_STEP19.md`.
- The new mathematics (absent locally) is exactly what a fresh session would otherwise re-derive: linear capacity = weighted Davenport constant, Conjecture L, the [13,8]₇ decision, Galois-silent C₃/C₉, Lemma P / Hypothesis AR, Q-Ψ, the lead's duplication audit, and the Step 20 reduction. `LEAD_READ_NOTES.md` (new, 41,980 B) says most Step-19 rounds 7–8/r8–r14 “findings” restate `upper_attack_v6`, `c7_frontier_v2`, Stages 26–30.
- Local docs quote a “4,145-file index” (AGENTS.md, WORKING_STATE.md); origin/main's new CLAUDE.md/HANDOFF say “4,300+”. The true eligible count at origin/main is **4,756** (4,244 at local HEAD). Neither number was verifiable in this checkout: the index is not in git.
- The local tree is exactly HEAD (clean; `git status --ignored` is empty too: no `.venv`, no `memory/*.sqlite`, no `.agents/state`). There is nothing “extra” to gain by reading it first.

## 2. Ingestion blockers found on this host

**B1 — The index is not in git and is absent.** `.gitignore:11` ignores `memory/ARCHIVE_INDEX.sqlite*`; `ls memory/` = only `WORKING_STATE.md`. Consequence: the zero-context search workflow cannot run until a rebuild. Fix = §3 step 4 (no copy needed; rebuild is fast). `git status --ignored --short` is empty today.

**B2 — Four hardcoded `REPO_ROOT` lines point at `/home/callard/shannon` (nonexistent here).** `scripts/archive_index.py:31`, `scripts/archive_search.py:17`, `scripts/repo_health.py:18`, `.agents/hooks/_hook_utils.py:15` — all `REPO_ROOT = Path("/home/callard/shannon").resolve()`. Everything derives from them (`DB_PATH`, `LOCK_PATH`, `SCAN_ROOTS`, `WORKING_STATE`), so any index/search/health call fails with a permission/no-such-path error. `/home` here is a root-owned read-only symlink to `/System/Volumes/Data/home` (`dr-xr-xr-x`), so the symlink shim `/home/callard/shannon → checkout` is **not** available without `/etc/synthetic.conf` + reboot. The string occurs in 3,342 tracked files (11,039 lines; 27 non-research) — almost all prose/history: **do not mass-replace**; only the four lines above are operational (plus hook commands, B4).

**B3 — `.venv` is absent; docs and hooks assume it.** No `.venv` exists. All docs and `scripts/repo_health.py:5` say `/home/callard/shannon/.venv/bin/python`. **Not needed for ingestion**: `archive_search.py` imports only stdlib (`argparse, json, re, sqlite3, sys, pathlib`) and `archive_index.py` adds `fcntl, os, time`; host `python3` 3.15.0 + sqlite 3.54.0 passes the FTS5 test (below). If a venv is wanted: `uv venv --python 3.12 .venv` (`uv 0.12.7` exists), but **`scripts/setup_env.sh` cannot run on this Mac** — step [4/5] presupposes Linux `dpkg-query` and `sudo apt-get install` (both absent), plus an Ubuntu solver list (coinor-cbc, cadical, nauty, …). Use a Linux container if the full solver stack is needed. `repo_health.tooling.python` on system python: numpy 2.5.4 present, scipy/sympy/cvxpy/clarabel/scs/ortools MISSING — still `overall: OK` because that check does not gate `overall`. No separate archive-index selftest exists in the repo (no test references `ARCHIVE_INDEX`); the §5 integrity checks plus the §6 recovery queries are the selftest.

**B4 — `.agents/hooks.json` is dead on this host.** Three commands (lines 7, 14, 24) invoke `/home/callard/shannon/.venv/bin/python` → no such file. Even after replacing the interpreter, `_hook_utils.py:15` still resolves WORKING_STATE to the wrong path (needs its own fix), and the relative `./hooks/...` script path assumes an unstated cwd (likely `.agents/`; unverified). Consequence: the designed auto-memory loop — SessionStart injects WORKING_STATE + ensures index; PreInvocation does prior-art recall; PostToolUse single-file index updates — is **off**; do ingestion manually. (No auto-injection was observed in this DSH session; `.agents/hooks.json` is a Claude-Code-style spec and may not be wired into DSH — treat hooks as optional.) Verification: in the `/tmp` copy, `session_start.py` after the correct patch returned 93,669 B of JSON with the WORKING_STATE injection and an empty hook_errors log. Gotcha: `.parent.parent` for `_hook_utils.py` is `.agents/`, not the repo root — use `parents[2]` (wrong depth silently injected 355 B and no error).

**B5 — Paths contain spaces (and live in iCloud Drive).** Always quote: `cd "$HOME/Library/Mobile Documents/com~apple~CloudDocs/shannon"`. All measurements here came from an APFS `/tmp` extraction, not from the iCloud directory: in-place rebuild might be slower (unmeasured). Free space at measurement: 62 GiB; the pull adds 446 MB of worktree and the index 264 MB. `git check-ignore` confirms `memory/ARCHIVE_INDEX.sqlite*` and `.agents/state/` stay ignored, so building the index leaves `git status` clean. The `docs/notes/review_2026-12-16/` files are untracked (`??`) until committed — expected.

**B6 — `git pull --ff-only` is safe in principle only.** `git merge-base --is-ancestor HEAD origin/main` returns 0, status is clean and there are no untracked collisions, but this audit did not run the pull (instructed not to). Use ff-only; if it refuses, stop and re-measure — do not merge/reset.

## 3. Ordered ingest checklist (copy-paste; run from the repo root)

### 0 — record the pre-state (read-only)
```bash
cd "$HOME/Library/Mobile Documents/com~apple~CloudDocs/shannon"
git status --porcelain --branch          # expect: ## main...origin/main [behind 69]
git rev-parse HEAD; git rev-parse origin/main
git merge-base --is-ancestor HEAD origin/main && echo FF-OK
```
Expect `6b8fddc…`, `bb2c058…`, `FF-OK`.

### 1 — sync (fast-forward only)
```bash
git fetch origin
git merge-base --is-ancestor HEAD origin/main || echo "STOP: not a fast-forward"
git pull --ff-only origin main
test "$(git rev-parse HEAD)" = "bb2c0583495cc95abd3dc270462d2bb3309b81dc" && echo SYNCED
git status --porcelain                   # expect empty except docs/notes/review_2026-12-16/...
git ls-tree -r --name-only HEAD | wc -l # expect 9031
```

### 2 — environment probe (no writes)
```bash
python3 - <<'PY'
import sqlite3, sys
print("python", sys.executable, sys.version.split()[0])
print("sqlite", sqlite3.sqlite_version)
c = sqlite3.connect(":memory:")
print("FTS5", c.execute("select sqlite_compileoption_used('ENABLE_FTS5')").fetchone()[0] == 1)
c.execute("create virtual table t using fts5(x)"); print("FTS5 table OK")
PY
```
Expect Python 3.15.0, sqlite 3.54.0, `FTS5 True`, `FTS5 table OK` (measured). `import fcntl` is also available (macOS).

### 3 — path-portability patch (4 lines; recommended)
```bash
python3 - <<'PY'
from pathlib import Path
root = Path.cwd()
subs = {
  "scripts/archive_index.py":     "parents[1]",
  "scripts/archive_search.py":    "parents[1]",
  "scripts/repo_health.py":       "parents[1]",
  ".agents/hooks/_hook_utils.py": "parents[2]",
}
old = 'REPO_ROOT = Path("/home/callard/shannon").resolve()'
for rel, expr in subs.items():
    p = root / rel; t = p.read_text()
    assert t.count(old) == 1, (rel, t.count(old))
    p.write_text(t.replace(old, f"REPO_ROOT = Path(__file__).resolve().{expr}"))
    print("patched", rel)
PY
git diff --stat                             # 4 files, 4 lines
python3 -B -c 'import sys; sys.path.insert(0,"scripts"); import archive_index as a; print(a.REPO_ROOT, a.DB_PATH)'
```
Then commit the patch (so `repo_health`'s `git.dirty_entries` is 0) — or record it as an accepted dirty diff in the ledger. Optional only if you want the hooks: replace the 3 `.venv` interpreter commands in `.agents/hooks.json` and the two message strings in `.agents/hooks/session_start.py:40-41`; fix `_hook_utils` as above. **Do not** touch the other 3,338 files that mention the same path.

*No-edit alternative (this review only):* run the build in a `/tmp` copy exactly as this audit did — `git archive origin/main | tar -x -C /tmp/shannon_ingest_test` (1.1 GB, ~1 min), apply the same 4 replacements there, run everything there. Or monkeypatch in memory (set `archive_index.REPO_ROOT/DB_PATH/LOCK_PATH/SCAN_ROOTS/EXTRA_FILES` and the same `archive_search` globals before calling `full_rebuild()`); brittle and not usable from the CLI or hooks.

### 4 — build the index (system python, no venv)
```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --rebuild
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --stats
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_index.py --ensure
```
Measured on this host: `rebuilt ARCHIVE_INDEX.sqlite: 4756 files, 82017 chunks in 14.73s (264.26 MB)`; then `healthy: true, schema_version "4", files 4756, chunks 82017, ... db_bytes 264257536`; then `up_to_date: +0/-0 (4756 files, 82017 chunks, 134.6 ms)`. A missing DB is also healed automatically by any `archive_search.py` call (`ensure_synced` → `_rebuild_unlocked`); measured 13.28 s for the first query from scratch.

### 5 — integrity + acceptance checks (all measured PASS in /tmp)
```bash
python3 - <<'PY'
import sqlite3
c = sqlite3.connect("memory/ARCHIVE_INDEX.sqlite")
print("quick_check", c.execute("PRAGMA quick_check").fetchone()[0])
for q in ("SELECT COUNT(*) FROM files", "SELECT COUNT(*) FROM chunks", "SELECT COUNT(*) FROM chunks_fts",
          "SELECT COUNT(DISTINCT stage) FROM chunks"):
    print(q, c.execute(q).fetchone()[0])
print(c.execute("SELECT kind, COUNT(*) FROM files GROUP BY kind").fetchall())
print(c.execute("SELECT COUNT(*) FROM files WHERE rel_path LIKE '.agents/%' OR rel_path LIKE '%/.venv/%'").fetchone()[0])
PY
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_health.py | tee /tmp/repo_health_ingest.json
```
Expect: quick_check `ok`; 4756 / 82017 / 82017 / 73; kinds code 3147, doc 1487, lean 119, tex 3; excluded-dir count 0; then `overall: OK`, `archive_index.healthy: true`, `sync_action: up_to_date`, `sync_seconds ~0.13`, `syntax_errors: []`, `hook_errors_logged: 0`, `pycache_leftovers: []`, `git.dirty_entries: 0` (once the patch and review notes are committed). `tooling.python` will show missing solver modules — expected on the bare host, not a blocker.

### 6 — search-recovery smoke test (all observed in the /tmp build)
```bash
python3 -B scripts/archive_search.py 'W32.3 complement sacrifice window' --limit 3 --compact
python3 -B scripts/archive_search.py 'linear capacity Davenport constant' --limit 3 --compact
python3 -B scripts/archive_search.py 'c7_upper_lovasz' --lean --limit 3 --compact
python3 -B scripts/archive_search.py 'archive_index' --code --limit 3 --compact
python3 -B scripts/archive_search.py '"Q-Ψ"' --raw --limit 3 --compact
```
Observed top hits: ① `docs/BREAKTHROUGHS.md#L68-L71` (3.1 Complement-Sacrifice Lock); ② `research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md#L14-L28` (and `docs/OPEN_PROBLEMS.md#L149-L164` at #3); ③ `ShannonC7/LovaszC7.lean#L426-L433` (`theorem c7_upper_lovasz`); ④ `scripts/repo_health.py#L99-L157` then archive_index defs; ⑤ `research/06_socratic_steps/socratic_step20_theorists/04_SYNTHESIS_BRANCH_A.md#L26-L35`. Any other top hit = investigate before accepting the build.

Query caveats (measured): default term extraction is ASCII-only (`re.findall(r"[A-Za-z0-9_'-]+")`), so `Q-Ψ` (non-raw) returns **0 hits** — use a quoted `--raw` phrase or ASCII tokens. Search deliberately skips `memory/WORKING_STATE.md` and `AGENTS.md` in its hit list (hard-coded filter), so check those with grep. `--raw` expects FTS5 syntax; quote phrases. `archive_search` is bm25 diagnostic recall, not an oracle.

## 4. Path-portability options

| option | what | verdict |
|---|---|---|
| **A. 4-line in-tree patch** (recommended) | `REPO_ROOT = Path(__file__).resolve().parents[1]` in the 3 scripts, `parents[2]` in `_hook_utils.py`; optionally 3 `hooks.json` interpreter paths + session_start message | fixes CLI + `repo_health`; leaves repo dirty until committed; minimal, reversible, visible in diff |
| B. symlink `/home/callard/shannon` | `/home` read-only root symlink (`dr-xr-xr-x`), target `/System/Volumes/Data/home` is `dr-xr-xr-x` too | **not available** without `/etc/synthetic.conf` + reboot (or SIP changes); don't spend time |
| C. in-memory monkeypatch | set `archive_index.REPO_ROOT/DB_PATH/LOCK_PATH/SCAN_ROOTS/EXTRA_FILES` (+ same globals on `archive_search`) in a wrapper before `full_rebuild()` | no edits, one-shot only; CLI/hook invocations remain broken; brittle |
| D. `/tmp` rehearsal (what this audit did) | `git archive origin/main` → `/tmp/shannon_ingest_test` → patch 4 lines → build/test | proves counts/time without touching repo; 1.1 GB; throwaway |
| E. Linux container | bind the checkout at `/home/callard/shannon`; `setup_env.sh` works (apt) | only if you need the full solver stack; heavier |

A slightly cleaner permanent variant: read a `SHANNON_REPO_ROOT` env var with the `__file__` default. Not needed for ingest; the 4-line patch is enough. Whatever you choose, record it in the ledger and commit it (or note the dirty diff).

## 5. Reading order and context budget

All sizes/line numbers are `origin/main` (`git show … | wc -c`). Token estimates = bytes/4 (rough; assume ±25 %). Line numbers are for `sed -n 'a,bp'`.

### Tier 0 — fresh-context minimum (55.6 KB ≈ 13.9k tokens)

| # | read | lines | bytes | est. tok |
|---|---|---|---:|---:|
| 1 | `AGENTS.md` + `CLAUDE.md` | 28 + 54 | 8,871 | 2.2k |
| 2 | `memory/WORKING_STATE.md` §1–3 **and** the two newest blocks | 1–55, 335–380 | 11,428 | 2.9k |
| 3 | `docs/OPEN_PROBLEMS.md` §8 (Step 19 update) | 149–164 | 2,574 | 0.6k |
| 4 | `docs/BREAKTHROUGHS.md` §6–7 (Step 19 closed routes) | 131–225 | 14,565 | 3.6k |
| 5 | `research/06_socratic_steps/socratic_step20_theorists/00_BRIEF.md` | 73 | 8,649 | 2.2k |
| 6 | `research/06_socratic_steps/socratic_step20_theorists/04_SYNTHESIS_BRANCH_A.md` | 40 | 4,573 | 1.1k |
| 7 | `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md` §duplication audit | 339–379 | 4,960 | 1.2k |
| | **subtotal** | | **55,620** | **13.9k** |

Skip WORKING_STATE L56–334 (78,265 B — historical active-thread log; query it instead). These 55.6 KB are ~7 % of a 200k-token window; no reason to start reading before the index exists. `CLAUDE.md` additionally mandates `docs/HANDOFF_CLAUDE_STEP19.md` first — that is a Step-19-era briefing (Dec 15), now superseded in detail: read only its §1–2 and §4–5 (Tier 1) rather than all 21 KB.

**Tier 1 (only when a step needs it; don't read all at once):** `docs/HANDOFF_CLAUDE_STEP19.md` §1–2 (L1–58, 5,465 B) and §4–5 (L83–118, 5,718 B); Step 20 synth `01_SYNTHESIS_R1.md` 4,336 B, `02_SYNTHESIS_R2.md` 4,873 B, `03_BRANCH_A_BRIEF.md` 3,920 B; `research/06_socratic_steps/socratic_step19_blackboard/00_BRIEF.md` 6,198 B; `blackboard/r7_SUMMARY.md` 3,879 B; `review/REVIEW_MASTER.md` 14,653 B (coverage map); `docs/OPEN_PROBLEMS.md` §1–7 (33,240 B); `docs/BREAKTHROUGHS.md` §1–5 (23,614 B); `docs/LEAN_VERIFICATION.md` 20,433 B; `STEP19_BLACKBOARD_SYNTHESIS.md` 34,029 B (grep `^#` first, read 2–3 sections). Tier 0 + all Tier 1 ≈ 216 KB ≈ 54k tokens (~27 % of a 200k window) — query rather than read.

### Do NOT read wholesale (measured)

| file | bytes | est. tok |
|---|---:|---:|
| `README.md` | 78,112 | 19.5k |
| `docs/RESEARCH_CHRONICLE.md` | 55,685 | 13.9k |
| `docs/archive/` (11 files; incl. 7-Cycle_… 878,288 B; TEST_INFRA 56,280; DEAD_ENDS 53,459) | 1,104,619 | 276k |
| `research/05_exact_theta_stages/stage26_theta_c7/PLAN.md` | 174,005 | 43.5k |
| `research/06_socratic_steps/socratic_step19_blackboard/review/` (17 files; 04_… = 395,164 B) | 1,522,352 | 380k |
| `docs/notes/progress.md` / `docs/notes/RESEARCH_BREAKTHROUGHS.md` | 32,608 / 28,959 | 8.2k / 7.2k |
| `ShannonC7/AlphaC7Quad.lean` / `stage23/lean_proto/Stage23C2.lean` | 22,126,403 / 15,467,937 | — |

Plus old stage reports under `research/stage*/` and the data trees (stage22 233 MB, stage23 153 MB, c7_frontier_v2 149 MB; `.npz` 433 MB) that are not text-indexed. Use `archive_search.py` → its `#Lx-Ly` range → `sed -n 'x,yp' file` (md chunks ≤120 lines, code ≤150). Do not paste whole slices.

**Query-first loop after the build.** `python3 -B scripts/archive_search.py "<concept> <primitive>" --limit 8` (repeat with the underlying math primitives), `--lean "<symbol>"`, `--code "<symbol>"`, `--raw '"exact phrase"'`. Then read only the reported line range. (Reading via `git show origin/main:<path> | sed -n` also works before syncing.)

## 6. Proposed output artifact — `docs/notes/review_2026-12-16/INGESTION_LEDGER.md`

A one-page, evidence-first ledger written by the person who runs the ingest (alongside this audit and `STATE_SYNTHESIS.md`). Required fields:

1. **Header** — date/time (ET), operator, host, cwd (`$HOME/…/shannon`), task.
2. **Git** — `HEAD` before (`6b8fddc…`), `origin/main` (`bb2c058…`), `HEAD` after, `git merge-base --is-ancestor` result, `git status --porcelain` output, commit count 69, files 9,031, `git diff --stat` digest.
3. **Environment** — `python3` version, `sqlite3.sqlite_version`, FTS5 yes/no, `uv`/lean/lake/`g++` presence; the path-patch file list and whether committed; missing solver modules.
4. **Index** — the `--rebuild` stdout line verbatim, stats JSON (compact), `db_bytes`, `--ensure` line/time, `PRAGMA quick_check`, file/chunk/kind counts, distinct stages.
5. **Recovery** — the 5 smoke queries with top hit path+lines and PASS.
6. **Read** — exact file ranges read, bytes; running total; what was deliberately not read.
7. **Verdict** — PASS/FAIL per acceptance check; residual blockers; next action.
8. Optional fenced JSON for later diffing: `{commit_before, commit_after, index:{files,chunks,db_bytes,seconds}, checks:{...}}`.

**Acceptance checks (pass criteria; all listed values were observed in the /tmp rehearsal):**

- [ ] HEAD = origin/main = `bb2c0583495cc95abd3dc270462d2bb3309b81dc`; `HEAD` before was ancestor; tree 9,031 files; `git status --porcelain` has only review notes / the committed path patch.
- [ ] FTS5 available via host python3; `import fcntl` works.
- [ ] `--stats`: `healthy true`, schema_version `4`, files **4756**, chunks **82017**, files_by_kind {code 3147, doc 1487, lean 119, tex 3}, chunks_by_kind {24710, 14062, 43156, 89}, db_bytes ≈ 264,257,536 (measured).
- [ ] quick_check/integrity_check `ok`; counts files 4756, chunks 82017, chunks_fts 82017; distinct stages 73; zero indexed paths from `.agents/`/`.venv/`; count equals the independently computed eligible count.
- [ ] `--ensure` → `up_to_date: +0/-0`, ≈0.13 s (any second run is the same); a missing DB auto-heals in ≈13 s.
- [ ] All five smoke queries return the expected top hit (above), including one `--lean`, one `--code`, one non-ASCII `--raw` query.
- [ ] `repo_health.py`: `overall: OK`, `archive_index.healthy: true`, `sync_action: up_to_date`, `syntax_errors: []`, `hook_errors_logged: 0`, `pycache_leftovers: []`, `git.dirty_entries: 0`.
- [ ] `git check-ignore` still covers `memory/ARCHIVE_INDEX.sqlite*` and `.agents/state/`; after the build `git status` shows no index/state files.
- [ ] Ledger filled and committed (or explicitly left as an accepted untracked note).

## 7. Measured vs inferred

**Measured (this audit, 2026-12-16):** all git counts/bytes/dates (§1; `git rev-list`, `git diff --name-status/--numstat/--shortstat`, `git ls-tree -r -l`); the eligible counts and per-kind totals (independent Python filter over `git ls-tree -r -l origin/main`, then exactly matched by the rebuild); the `/tmp` rebuild: **14.73 s** wall (9.20 user + 3.94 sys), max RSS **183,304,192 B**, peak memory footprint 157,434,456 B, **82,017 chunks**, **264,257,536 B DB**, 73 stages, quick/integrity_check `ok`; `--ensure` **134.6 ms**; fresh auto-build **13.28 s**; the five smoke hits; `repo_health` `overall OK`; hook smoke test 93,669 B injected, zero hook errors; `git check-ignore`; host probes (python 3.15.0, sqlite 3.54.0 FTS5, uv 0.12.7, elan/lake/lean, numpy 2.5.4, scipy/sympy/cvxpy/clarabel/scs/ortools missing, `/home` read-only, 62 GiB free, tree du 1.3 GB with `.git` 597 MB).

**Inferred / not tested:** in-place iCloud-volume rebuild time (only /tmp APFS was timed — could be slower); Linux timing (assumed same order); `git pull --ff-only` outcome (ancestry + cleanliness shown, pull not executed per instructions); token estimates (bytes/4 ±25 %); that DSH itself ever runs `.agents/hooks.json` (no evidence seen; hook scripts verified only by direct invocation); the relative `./hooks/...` cwd; the HEAD-tree index count 4,244 (tree arithmetic only, not built); exact DB bytes can vary slightly with SQLite build (ours: 3.54.0); all solver/Lean verification timings (untouched).

**Reproduce the core count** (no index needed): `git ls-tree -r -l origin/main` → apply the filter in §1.1 → `files=4756, bytes=137868020`. Reproduce the build as in §3 steps 3–4 in a `/tmp` copy. Raw count script used here: `/tmp/ingest_audit_counts.py` (ephemeral).
