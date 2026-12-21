# `r2_p6_w05` — Protected-Path & DeepSeek-94724efc Isolation Checker

**Pod:** `pod6_redteam`  
**Status:** `computer-assisted (exact arithmetic)` (infrastructure audit — not a $\Theta(C_7)$ candidate; `is_candidate: false`, `gate_passed: false`)  
**Verdict:** `CLEAN_WITH_DOCUMENTED_INFRA_TIMESTAMPS`  
**Cutoff anchor:** `runs/round2_agy/ROUND2_AGY_BRIEF.md` (`mtime = 2026-12-20T20:54:03-05:00`, `1797818043255860804` ns)  
**Overall metadata Merkle SHA-256:** `6c58b94f64768d56882402b0aaad6d2157b9f4f5734ab2b365faada869c6cd86`

## Scope & Isolation Guarantees

[`script.py`](script.py) is a stdlib-only Python 3.15 (`3.15.0`) checker that:
- runs **zero `git` commands**;
- writes **nothing** outside `--out`;
- opens **zero file bytes** inside any protected or DeepSeek path (`os.lstat` / `os.scandir` with `follow_symlinks=False` only);
- reads **zero** other pods' outputs under `runs/round2_agy/`;
- explicitly excludes AGY outputs (`SYNC_02_AGY.md`, `SYNC_02_AGY.json`, `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`) from DeepSeek's `SYNC_01.*` / `SYNC_02.*` globs;
- records deterministic per-target and overall SHA-256 Merkle digests over sorted `[rel_path, kind(F|L), size_bytes, mtime_ns]` tuples (`ctime_ns` is reported informatively only, because iCloud sync/hydration updates `ctime`).

## Exact Observed Summary ([`output.json`](output.json), `2026-12-21T00:57:01-05:00`)

### 1. Required Protected Repo Paths (5 targets, 4,235 files, 335 dirs, 506,871,320 bytes)
| Target | Files | Bytes | Max file `mtime` | Post-cutoff files (raw / excl. top `README.md`) | Meta Merkle SHA-256 (prefix) |
|---|---:|---:|---|---|---|
| `ShannonC7/` | 74 | 34,367,782 | `2026-12-14T16:16:50-05:00` | `0 / 0` | `f2c98ef7c5c3…` |
| `papers/` | 23 | 910,126 | `2026-12-18T00:14:47-05:00` | `0 / 0` | `be27afb4d375…` |
| `RESULTS.md` | 1 | 24,845 | `2026-12-18T00:14:47-05:00` | `0 / 0` | `8b96e4f2158f…` |
| `research/02_discovery_stages/` | 2,444 | 420,947,704 | `2026-12-20T23:45:18-05:00` (`README.md`) | `1 / 0` (content max `2026-12-18T00:14:50-05:00`) | `764f265ec34b…` |
| `research/05_exact_theta_stages/` | 1,693 | 50,620,863 | `2026-12-20T23:45:18-05:00` (`README.md`) | `1 / 0` (content max `2026-12-19T13:29:47-05:00`) | `8b6983257173…` |

*Pre-existing note:* `research/05_exact_theta_stages/` contains 1 pre-existing `__pycache__` directory (`t1_strike1a_g27_exact_and_alln.cpython-313.pyc`, `2026-12-19T13:29:47-05:00`), untouched by Round-2 AGY.

### 2. Required DeepSeek-94724efc Isolation Targets (9 targets, 970 files, 209 dirs, 10,689,900 bytes)
| Target (relative to tournament campaign root) | Files | Bytes | File `mtime` range | Post-cutoff files | Post-cutoff dirs | Meta Merkle SHA-256 (prefix) |
|---|---:|---:|---|---:|---:|---|
| `runs/round2/` | 962 | 10,416,063 | `2026-12-20T19:45:31-05:00` (all 962) | `0` | `194` | `a863b8c9db70…` |
| `SYNC_01.json` | 1 | 188,188 | `2026-12-20T20:48:14-05:00` | `0` | `0` | `ef69f5d09da9…` |
| `SYNC_01.md` | 1 | 18,216 | `2026-12-20T20:48:14-05:00` | `0` | `0` | `8d6307fabae5…` |
| `SYNC_02.json` | 1 | 27,126 | `2026-12-20T19:48:00-05:00` | `0` | `0` | `e8334bada110…` |
| `SYNC_02.md` | 1 | 9,691 | `2026-12-20T19:45:30-05:00` | `0` | `0` | `688277e1b2fd…` |
| `SYNC_02_ADDENDUM.md` | 1 | 6,751 | `2026-12-20T19:47:56-05:00` | `0` | `0` | `9784668e4e15…` |
| `MASTER_OBSTRUCTION_MAP_APPEND_01.md` | 1 | 12,035 | `2026-12-20T20:48:14-05:00` | `0` | `0` | `35afb7449f23…` |
| `MASTER_OBSTRUCTION_MAP_APPEND_02.md` | 1 | 6,542 | `2026-12-20T19:45:30-05:00` | `0` | `0` | `f4e23661b307…` |
| `ROUND2_BRIEF.md` | 1 | 5,288 | `2026-12-20T19:45:30-05:00` | `0` | `0` | `797b6ae34db9…` |

All 3 AGY output filenames (`SYNC_02_AGY.md`, `SYNC_02_AGY.json`, `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`) were absent at scan time and are excluded from DeepSeek globs. `runs/round2/` has 0 symlinks, 0 `__pycache__`, 0 `.DS_Store`; its 194 post-cutoff directory `mtime` entries cluster at `2026-12-20T21:24–21:25` (7 dirs) and `23:45–23:47` (187 dirs) with zero modified or added files inside (consistent with iCloud Drive sync/hydration).

### 3. Bonus Rule-5 Protected Paths (2 targets, 8 files, 1 dir, 392,026,002 bytes)
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`: 55,814 bytes, `mtime = 2026-12-20T20:48:21-05:00` (`0` post-cutoff files).
- `memory/`: 7 files, 391,970,188 bytes (`0` unexplained content files; 2 SQLite sidecars flagged below).

### 4. Exact Classification of All 4 Post-Cutoff File Entries
- **Unexplained content modifications:** **`0`**.
- **Phase-index regeneration (2 files):** `research/02_discovery_stages/README.md` (6,065 B) and `research/05_exact_theta_stages/README.md` (4,846 B) share the exact same second `2026-12-20T23:45:18-05:00` (`ctime` `23:45:55–56`) with all 10 phase-index files checked (`research/README.md`, `research/campaigns.json`, and `research/01..08_*/README.md` — 1 distinct `mtime` second across all 10 files).
- **SQLite WAL/SHM sidecars (2 files):** `memory/ARCHIVE_INDEX.sqlite-wal` (0 B, `2026-12-21T00:23:48-05:00`) and `memory/ARCHIVE_INDEX.sqlite-shm` (32,768 B, `2026-12-21T00:43:48-05:00`), consistent with SQLite index reader attachment.

## What Is Proved vs. Exact vs. Limitation

- **Exact (`computer-assisted (exact arithmetic)`):** All 16 target counts, byte totals, nanosecond `mtime` comparisons, 10-file phase-index second coherence, and SHA-256 metadata Merkle hashes were verified directly via Python 3.15 `os.lstat`/`os.scandir`. Baseline re-verification (`--verify-baseline output.json`) exited `0` with `exact_match: true`, `diff_count: 0`. Isolated synthetic self-test (`--selftest`) passed **`7/7`** cases.
- **Not proved / Known limitation:** Because isolation rules forbid both `git` commands and reading protected/DeepSeek file contents, this checker is **metadata-only**. It detects added/deleted/resized files (even with backdated `mtime`) and post-cutoff `mtime` bumps (even with identical size), and anchors a Merkle baseline for future `--verify-baseline` runs; it **cannot** by itself detect a same-size, identically-`mtime`d content overwrite (explicitly verified by selftest case 7). Content-byte integrity against a pre-Round-2 commit requires a root-side `git diff` or pre-Round-2 SHA-256 manifest.
- **Proved / Killed:** No $\Theta(C_7)$ theorem is proved or refuted; no candidate is submitted.

## Reproduce

```bash
AGENT_DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w05"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$AGENT_DIR/script.py" --out "$AGENT_DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$AGENT_DIR/script.py" --verify-baseline "$AGENT_DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$AGENT_DIR/script.py" --selftest
```
