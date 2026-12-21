# qd-p6-w13 — deterministic protected-path mtime/stat audit

**Status:** delivered (Round 1, pre-sync). Baseline captured **2026-12-21T04:53:06.897770Z**
(2026-12-20 23:53:06 EST). Deterministic self-test: **18/18 PASS**.
Real `--check` right after the baseline: **exit 1, STATUS: DRIFT** — live external
writes are occurring only inside the protected concurrent-tournament subtree
(`2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean`).
The other six protected roots match the baseline exactly. No protected path was
written by this worker or this tool; every output is in this directory.

## Deliverables

| File | Role | Size (bytes) | SHA-256 |
| :--- | :--- | ---: | :--- |
| [protected_path_audit.py](protected_path_audit.py) | Read-only walker / baseline / compare / selftest tool | 30,572 | `5ac187f81b9cb5cec28d58fcc05834138f5710996c2ca2b4d00bc1a8cfc6e789` |
| [protected_paths_baseline.json](protected_paths_baseline.json) | Captured baseline, 19,590 sorted stat entries | 4,842,881 | `ca5a2429fa6306b4ca089333bcd66358ce6915c489bbdab9299018123c876d3c` |
| [baseline_summary.txt](baseline_summary.txt) | Captured `--summary` output for the baseline | 1,854 | `9de800b46ddb27e2dff0af60a6c859b9fe7851486f67f53a2775e0859fedc08a` |
| [baseline_snapshot_stdout.txt](baseline_snapshot_stdout.txt) | Captured `--snapshot` output | 2,100 | `ee47aca2c8c9b2c38063ecc6da4e86e7a2b8239f85fb05a977e8a2f74ae2c578` |
| [selftest_report.txt](selftest_report.txt) | Captured deterministic self-test output (`18/18 PASS`) | 590 | `9970d1a338bf88f8c5808a6377c30d1c9bb27609b279efc10bf9ebc5af09d152` |
| [check_stdout.txt](check_stdout.txt) | Captured first real `--check` output | 2,186 | `80a736dce63ac0c49e5115ca55de765620b177d4c5164d906f8cac38ec914357` |
| [check_report.json](check_report.json) | Machine-readable first real `--check` diff | 5,844 | `0c53ab45b7a909d238d4380be34d7c85d4c1d94991fd12e6c9a86c0b2d289a17` |
| [check_repeat_stdout.txt](check_repeat_stdout.txt) | Captured second real `--check` output (~63 s later) | 4,282 | `f167ca14da0a48336ff1dec348808ee382b838ddf0ea36c3129c46b0c24ad135` |
| [check_repeat_report.json](check_repeat_report.json) | Machine-readable second real `--check` diff | 9,641 | `93b83cdd0007b37b39f3863855499d3ccc4f96220987bb6552b6896a432d3d3d` |
| [submission.json](submission.json) | Structured submission and evidence index | see file | see file |
| [README.md](README.md) | This document | — | — |

The two check reports and stdout files are evidence of the live state; they are
not required inputs for using the tool.

## Protected paths audited

Fixed list, relative to the workspace root `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`:

1. `ShannonC7` (directory)
2. `papers` (directory)
3. `RESULTS.md` (regular file)
4. `research/02_discovery_stages` (directory)
5. `research/05_exact_theta_stages` (directory)
6. `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament` (directory)
7. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough` (directory, prior campaign, read-only)

## Tool behaviour

- **Read-only walk.** The scan uses only `os.lstat`, `os.listdir`, and directory
  entry names. It never opens a protected file for reading, never follows a
  symlink (a symlink is recorded with its own `lstat` size/mtime and is not
  descended into), and never creates, writes, renames, utimes, or deletes
  anything below a protected path. Regular files, directories, symlinks, and
  any other special type are recorded; every present protected root is itself
  recorded as an entry.
- **Recorded fields.** Each entry records `path` (POSIX-style relative path),
  `type` (`dir` | `file` | `symlink` | `other`), `size` (`st_size`), and
  `mtime_ns` (`st_mtime_ns`). Entries are sorted by path and must be unique.
  The baseline is complete (no cap or truncation): 19,590 entries, 4,842,881
  bytes of JSON. Its summary is derived from, and validated against, the
  entries on every load.
- **Deterministic JSON.** Canonical `sort_keys=True`, 2-space indentation,
  UTF-8, trailing newline. The snapshot contains no capture timestamp, run id,
  or hash of itself, so re-scanning an unchanged tree produces byte-identical
  JSON (tested in the self-test). The baseline SHA-256 is printed separately by
  `--snapshot`/`--summary`/`--check`.
- **Baseline integrity validation.** `--check` and `--summary` reject a
  baseline with the wrong schema, a changed protected-path list, unsorted or
  duplicate entries, an entry outside the protected list, mismatched
  `entry_count`, inconsistent missing roots, or a summary that does not
  recompute from the entries. The baseline root must equal the current root.
- **Comparison.** `--check` reports `added` entries, `removed` entries, and
  `changed` entries with the exact differing fields among
  `type`/`size`/`mtime_ns` (old and new values), plus missing-root changes. A
  directory entry's `size` is filesystem metadata; directory `mtime_ns` changes
  when direct children are added/removed/renamed and are therefore reported.
- **Write guard.** `--snapshot` and `--json-report` resolve their target and
  refuse to write at or below any protected path. The worker also wrote only
  inside this directory.
- **Validation of the snapshot itself.** `--check` re-walks all protected paths
  from scratch and diffs in memory; nothing is cached between invocations.

### Baseline summary (captured)

```
schema: protected_path_stat_audit/v1
baseline_sha256: ca5a2429fa6306b4ca089333bcd66358ce6915c489bbdab9299018123c876d3c
protected_paths: 7
total_entries: 19590
dirs: 2257
files: 17331
symlinks: 2
other: 0
files_bytes: 1143693796
missing_roots: []
```

| Protected path | Entries | Dirs | Files | Symlinks | Regular-file bytes |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `ShannonC7` | 76 | 2 | 74 | 0 | 34,367,782 |
| `papers` | 27 | 4 | 23 | 0 | 910,126 |
| `RESULTS.md` | 1 | 0 | 1 | 0 | 24,845 |
| `research/02_discovery_stages` | 2,555 | 111 | 2,444 | 0 | 420,947,704 |
| `research/05_exact_theta_stages` | 1,915 | 222 | 1,693 | 0 | 50,620,863 |
| `.../2026-12-20_2026-12-20_144agent-global-tournament` | 7,952 | 1,164 | 6,788 | 0 | 251,874,082 |
| `.../2026-12-21_144agent-lower-and-quantum-breakthrough` | 7,064 | 754 | 6,308 | 2 | 384,948,394 |
| **Total** | **19,590** | **2,257** | **17,331** | **2** | **1,143,693,796** |

`files_bytes` sums `st_size` of regular files only. Per-root `mtime_ns` ranges
and the full sorted entries are in the baseline JSON; the captured stdout of
`--summary` is in [baseline_summary.txt](baseline_summary.txt).

## Invocations

Set these once (the root can also be auto-located from the script location; the
explicit `--root` is shown for reproducibility):

```bash
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
MYDIR="$ROOT/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod6_audit/agents/qd-p6-w13"
PY="/opt/homebrew/opt/python@3.15/bin/python3"
```

### Baseline snapshot (already taken; deterministic and safe to retake only deliberately)

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error \
  "$MYDIR/protected_path_audit.py" --root "$ROOT" \
  --snapshot "$MYDIR/protected_paths_baseline.json"
```

### `--check` (compare current protected paths to the baseline; does not write anything)

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error \
  "$MYDIR/protected_path_audit.py" --root "$ROOT" --check \
  --baseline "$MYDIR/protected_paths_baseline.json"
```

Exit codes: `0` = CLEAN (no added/removed/changed entries, no missing-root
change); `1` = DRIFT; `2` = usage/validation/filesystem error. Add
`--json-report OUT.json` to write the full deterministic diff (only to a
non-protected location).

### Baseline summary (no tree walk)

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error \
  "$MYDIR/protected_path_audit.py" --root "$ROOT" --summary \
  --baseline "$MYDIR/protected_paths_baseline.json"
```

### Deterministic self-test (private temporary directory only)

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error \
  "$MYDIR/protected_path_audit.py" --selftest
```

`selftest_report.txt` is the captured output: **18/18 PASS**. It covers
byte-identical repeated snapshots, sorted/unique entries, root/dir/file
coverage, baseline schema/summary validation, CLI snapshot/check/summary exit
codes, clean check, drift exit code 1, added file and symlink detection,
removed file detection, size+mtime change detection, type-change detection,
directory-mtime change detection, refusal to write inside a protected path,
rejection of a tampered entry, and clean check after an explicit baseline
refresh in the temporary fixture.

## Real check evidence (live protected-path drift)

Baseline written **2026-12-21T04:53:06.897770Z** (file mtime;
`protected_paths_baseline.json` SHA-256 `ca5a2429...c876d3c`), baseline max
protected `mtime_ns` in the concurrent tournament: `1797828782238085779`
(04:53:02.238086Z).

| Check | Time (UTC) | Exit | Added | Removed | Changed | Affected protected root(s) |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| first ([check_stdout.txt](check_stdout.txt), [check_report.json](check_report.json)) | 2026-12-21T04:53:27Z | 1 | 3 | 0 | 4 | only `.../2026-12-20_2026-12-20_144agent-global-tournament` |
| repeat ([check_repeat_stdout.txt](check_repeat_stdout.txt), [check_repeat_report.json](check_repeat_report.json)) | 2026-12-21T04:54:30Z | 1 | 7 | 0 | 11 | only `.../2026-12-20_2026-12-20_144agent-global-tournament` |

First check (`baseline_entries: 19590 -> current_entries: 19593`,
`STATUS: DRIFT`, exit 1):

- Added: `runs/round2_agy/pod5_lean/r2_p5_w03/README.md`,
  `.../r2_p5_w03/output.json`, `.../r2_p5_w03/submission.json`.
- Changed: `r2_p5_w03` (dir, size `96 -> 192`),
  `r2_p5_w07/compile_axioms.log` (size `28490 -> 39153`),
  `staging/AlphaC13Sq39.lean` (`56713 -> 56771`),
  `staging/HaemersCbar7Exact.lean` (`82692 -> 83526`), each also with a new
  `mtime_ns`.

Repeat check (~63 s later; `current_entries: 19597`, `STATUS: DRIFT`, exit 1):

- Added: the three `r2_p5_w03` files above plus
  `r2_p5_w04/{AlphaC13Sq39.lean,README.md,compile_axioms.log,submission.json}`.
- Changed: 11 entries: the protected tournament root, `runs`, `runs/round2_agy`,
  `runs/round2_agy/pod5_lean` (directory mtime only), `r2_p5_w03`, `r2_p5_w04`
  (directory size+mtime), and five `pod5_lean` files (including staging files)
  with size and/or mtime changes.
- **No entry changed, was added, or was removed in the other six protected
  roots** (`ShannonC7`, `papers`, `RESULTS.md`, `research/02_discovery_stages`,
  `research/05_exact_theta_stages`, and the prior
  `2026-12-21_144agent-lower-and-quantum-breakthrough` campaign).

**Interpretation.** Another process is actively writing inside the
read-only-for-this-campaign concurrent-tournament directory while our Round 1
runs (added entries carry `mtime_ns` 1797828790... = 04:53:10Z and later;
further changes appear between the two checks). This audit tool does not write
to protected paths; the drift is external to this directory. The baseline was
deliberately **not** refreshed to hide it. For future syncs, re-run `--check`
against the same baseline to obtain the cumulative diff; the diff will list
every added/removed/changed entry with exact old/new stat values. All six
other protected roots remain pinned to the baseline signature above.

## Limitations / honest scope

- Metadata audit only (`size`, `mtime_ns`, `type`): content changes that
  preserve both size and mtime are not detected; no content hashes are read,
  by design (read-only metadata walk, no file opens).
- Directory `st_size` is filesystem-dependent; both size and `mtime_ns` are
  recorded and compared for directories as required.
- The root must match the baseline root; running against a relocated copy is
  rejected rather than silently compared.
- A live external writer in a "protected" path will keep producing drift;
  baseline + check captures that fact deterministically, but this tool cannot
  stop or identify the writer.
- No git commands, no installs, no compiled binaries, no `__pycache__`/`.pyc`,
  and no writes outside this directory were made by this worker.
