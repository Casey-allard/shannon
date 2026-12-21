# qd-p6-w14 — protected/read-only path content-hash baseline audit

Pod 6 (independent adversarial auditor), Round 1 worker **qd-p6-w14**.
Shared task reference: **task-40**; timeline tree **tree-a7e8c2de89848c9d**.
Audit started 2026-12-21T04:48Z; baseline captured
**2026-12-21T04:54:00.888396Z → 2026-12-21T04:54:06.757115Z** (UTC).

## Deliverables in this directory

| file | bytes | sha256 | purpose |
| --- | ---: | --- | --- |
| `hash_audit.py` | 59,239 | `cfd43ab1ca139c71385effd802b647840229141e05ca82bc1897cfab65ce248d` | read-only baseline / compare / selftest script (stdlib only) |
| `baseline.json` | 8,052,473 | `98fe38b205053c37ceb2d14439b461843af19914177a81ae6d5fda0616dff4f6` | full deterministic content manifest + stat snapshot + stability report |
| `baseline_summary.json` | 4,768 | `89b8e0e22de742b79751f769058569a8daf2aaa9840236ec77a1d88d07d5c25e` | compact digest summary (same data without per-file arrays) |
| `selftest_output.txt` | 291 | `001adae0eed9a26c9cecb0a00b93db6f074a4695ff45229a21ebea4b26072b8f` | captured `selftest` output (44/44 checks) |
| `baseline_run.txt` | 2,279 | `857f3a77b09daba5e8f49a32cfc2f441b638f06dde9c85eaf130d6a5779e98a9` | captured baseline stdout |
| `compare_check_1.txt` | 2,778 | `6c9a137da82669d34ca55d7dcdd6c89914e5dd566f815e0809d1ec23dc7e9639` | text output of a real compare run 11 s after the baseline |
| `compare_check_1.json` | 7,796 | `d2491530bac4dad0e840a7cbdf3fd07b867e8843d58154686d5bac220b3f0a0f` | full machine-readable report of that compare run |
| `compare_check_2.txt` | see `SHA256SUMS` | see `SHA256SUMS` | text output of a later compare run (~6 min after baseline) |
| `compare_check_2.json` | see `SHA256SUMS` | see `SHA256SUMS` | full report of that later compare run; again only the live tournament drifted |
| `README.md`, `submission.json`, `SHA256SUMS` | — | listed in `SHA256SUMS` | this report, submission, artifact checksums |

## Scope — seven protected / read-only targets

Relative to the repository root
`/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`:

1. `ShannonC7/`
2. `papers/`
3. `RESULTS.md`
4. `research/02_discovery_stages/`
5. `research/05_exact_theta_stages/`
6. `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
7. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`

## Key baseline results

Captured state: **2026-12-21T04:54:06.757115Z** (UTC).

| quantity | value |
| --- | ---: |
| regular files hashed | **17,338** |
| total bytes hashed | **1,143,778,586** (≈ 1090.8 MiB) |
| symlinks recorded (not followed) | 2 |
| other non-regular entries | 0 |
| manifest entries total | 17,340 |
| directories visited | 2,257 |
| unhashed regular files | 0 |
| scan/hash errors | 0 |
| re-hashed files (changed during snapshot) | 0 |
| in-snapshot events / post-snapshot drift | 0 / 0 |
| `content_digest_sha256` (deterministic manifest digest) | `38642e06d3bbbe1ac8adce7ce79a957e38fc5a95c0f322fba3e6797cd8f16338` |
| `stat_digest_sha256` (metadata snapshot digest) | `77b723aa891cfacca6df009021f058f4dafeb054d4cb1a321747cb7a1b9ddeb8` |
| `baseline.json` file sha256 | `98fe38b205053c37ceb2d14439b461843af19914177a81ae6d5fda0616dff4f6` |

Wall-clock time for the full baseline run: **5.868 s** total
(scan1 0.348866 s, hash1 4.013061 s, scan2 0.506377 s, rehash 0.000001 s,
scan3 0.345545 s; 8 hash threads, 1 MiB read chunks), measured throughput
**271.81 MiB/s** over 1,143,778,586 hashed bytes.

### Per-target results

| target | regular files | bytes | symlinks | in-snapshot events | `content_digest_sha256` |
| --- | ---: | ---: | ---: | ---: | --- |
| `ShannonC7` | 74 | 34,367,782 | 0 | 0 | `27a3a1792aa55fba6cd6ce557ea1b8e9e50f0661bf5fb4defa39b067b0ec357c` |
| `papers` | 23 | 910,126 | 0 | 0 | `6bed2e4432c1f38f320509cd5426b1ee5e40d293b9ef9d5d816f4b680204ae4d` |
| `RESULTS.md` | 1 | 24,845 | 0 | 0 | `cf4e42ad0438a6884242bb6bb141daacad2a1e6983e0a7a420297a62e182a19f` |
| `research/02_discovery_stages` | 2,444 | 420,947,704 | 0 | 0 | `1b9338870fab2ba44464ecd2ec0c2e07e5228ffcc8eca5237f660bcec151ceae` |
| `research/05_exact_theta_stages` | 1,693 | 50,620,863 | 0 | 0 | `1a66dea1358e356368178e0302657b89a948b07a9d725623c560b083a869eb32` |
| `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament` | 6,795 | 251,958,872 | 0 | 0 | `c8e019b38317bd0737326127360a059d62bf106f229d38f5afcf436b8664c549` |
| `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough` | 6,308 | 384,948,394 | 2 | 0 | `1918687e9dfec901e7b6e9d262805c932d96397bb7c8d2b28815dbc2e029b89f` |

The two symlinks are pre-existing test fixtures inside the prior campaign:
`runs/round1/pod6_verifier/agents/lq-p6-w23/cases/symlink_broken.json -> does_not_exist_target.json`
and `.../symlink_to_valid.json -> d1_valid_3.json`. They are recorded by
type/target (target bytes sha256 in the manifest digest), not followed, and are
not counted as regular files.

## What the baseline is — and is not

* It is a **point-in-time, content-based observation** of the seven targets,
  with metadata (mtime/ctime/inode/mode/nlink/dev) captured as read.
* It is **not** proof of historical immutability and **not** proof of when a
  file was written relative to campaign start. In particular, the concurrent
  tournament is a live, protected directory: see the next section.
* The deterministic part is the content manifest: `entries` sorted by path,
  `content_digest_sha256`, per-target digests, and `stat_digest_sha256`.
  Run metadata (`created_utc`, `finished_utc`, timings, `baseline_json_sha256`)
  is outside the deterministic digest.
* Canonical manifest digest: SHA-256 over newline-terminated canonical JSON
  lines (ASCII, `separators=(",",":")`), sorted by UTF-8 path bytes:
  - regular file: `["regular",path,size,sha256]`
  - symlink: `["symlink",path,len(target_bytes),sha256(target_bytes)]`
  - other: `["other",path,null,null]`

  Per-target digests are the same construction restricted to entries under
  that target. Empty directories are not tracked as entries; all files,
  symlinks and other non-directory entries are tracked.

## Snapshot stability and concurrent-write observations (honest record)

**Inside the baseline's own window** (04:54:00.888Z–04:54:06.757Z) no change
was observed: `snapshot_stability.stable = true`, `events = []`,
`post_snapshot_drift = []`, `read_instability_count = 0`, zero files needed a
re-hash, and every target reports `stable_during_snapshot = true`.

**However, the concurrent `2026-12-20_..._144agent-global-tournament` directory
was demonstrably being written around the snapshot** (it is read-only for this
campaign, but its own writers were still active):

* Newest mtime at baseline: **2026-12-21T04:53:57.446471Z**
  (`.../runs/round2_agy/pod5_lean/r2_p5_w04/AlphaC13Sq39.lean`), only 3.44 s
  before the baseline started.
* Counted from `baseline.json` stat snapshot: **12** tournament files with
  mtime within 60 s and **33** within 600 s before the baseline started.
* Recon at 2026-12-21T04:48:47Z (plain `find`, read-only) counted 6,768
  regular files / 251,424,241 bytes for the tournament; the baseline counted
  **6,795 regular files / 251,958,872 bytes**: +27 files, +534,631 bytes
  appeared between recon and baseline. The other six targets had identical
  counts at recon and baseline.
* A real `compare` run immediately after the baseline (command window
  04:54:17Z–04:54:24Z; full report in `compare_check_1.txt/json`) found
  baseline/current entries 17,340/17,340, **added 0, removed 0, modified 3,
  type_changed 0, metadata_only 0**, with all three modified paths inside the
  concurrent tournament:
  - `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w07/compile_axioms.log`
    `039bb46f... -> 6573ca80...` (17,518 bytes both)
  - `.../runs/round2_agy/pod5_lean/staging/HaemersCbar7Exact.lean`
    `2111e2a2... -> 651bc8dd...`
  - `.../runs/round2_agy/pod5_lean/staging/VarthetaIrrational.lean`
    `8d2e2e53... -> 8f8de7aa...`
  The other six targets showed **0** changes.
* During the compare run's own snapshot (04:54:17Z–04:54:24Z), one further
  in-snapshot event was detected: the same `compile_axioms.log` was modified
  again, metadata-only (mtime `04:54:10.425064Z -> 04:54:19.050784Z`), same
  content sha256 `6573ca80...`, size 17,518.
* **Prior `2026-12-21_..._lower-and-quantum-breakthrough` campaign:** newest
  mtime **2026-12-21T04:32:59.104445Z** (a fixtures manifest), 0 files within
  600 s of baseline start, and **0 diffs** in the compare run. No evidence of
  change during this audit; it is the stable source of the 2 fixture symlinks.
* **`research/02_discovery_stages/README.md`** and
  **`research/05_exact_theta_stages/README.md`** carry mtime
  **2026-12-21T04:45:18.289052Z** and **2026-12-21T04:45:18.289697Z**
  respectively (about 8.7 min before the baseline). They are recorded in the
  baseline and showed 0 content diffs in the compare run; their mtimes are not
  attributed to this worker or treated as changes caused by this campaign.
* Old/static material at baseline: newest mtime `ShannonC7` =
  2026-12-14T21:16:50.459577Z; `papers` = 2026-12-18T05:14:47.694944Z;
  `RESULTS.md` = 2026-12-18T05:14:47.675578Z; all 0 diffs.

**Bottom line:** the baseline is a clean point-in-time observation (no
instability inside its 5.9 s window), but it must not be read as proof that
the tournament directory was unchanged before it. Any later compare is
expected to flag continued concurrent-tournament writes; changes confined to
that target should be treated as live activity of the protected concurrent
campaign, while changes in the other six targets are the actionable
protected/read-only drift signal.

## Method (read-only by construction)

1. **Enumerate** each target with `os.scandir`/`lstat` (`follow_symlinks=False`),
   recording type, size, mtime_ns, ctime_ns, inode, mode, nlink, dev; symlinks
   are recorded by `os.readlink` and never followed; directories are recursed
   into, never modified.
2. **Hash pass 1** (`hash1`): every regular file is opened with
   `os.open(path, O_RDONLY | O_NOFOLLOW)`, read in 1 MiB chunks into
   `hashlib.sha256`, and `fstat`-checked before and after the read (inode,
   device, size, mtime, ctime; bytes read == size). 8 worker threads; results
   are merged into a dict keyed by path, so ordering is deterministic.
3. **Verification enumeration** (`scan2`): full second lstat pass. Any
   appeared / vanished / metadata-changed path, any read flagged unstable,
   and any read-stat vs scan-stat disagreement is queued for **re-hash**
   (`rehash`), and the manifest keeps the latest successful observation.
4. **Verification enumeration 3** (`scan3`): any residual additions, removals
   or metadata changes after the re-hash are recorded as
   `post_snapshot_drift`; they are never silently dropped.
5. **Report:** entries, stat snapshot, deterministic digests, per-target
   summary, full list of in-snapshot events, elapsed timings, errors. Exit
   code 2 if any target could not be scanned/hashed.

## Compare mode

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  hash_audit.py compare --baseline baseline.json \
  --json-out compare_latest.json --max-list 100
```

Classification by content:

* **added** — path present now, absent from baseline;
* **removed** — path in baseline, absent now;
* **modified** — regular file sha256 or size changed, or symlink target
  changed; entries carry baseline/current sha256 + size or link targets;
* **type_changed** — same path changed kind (regular ↔ symlink ↔ other);
* **metadata_only** — content identical but stat fields (mtime_ns, ctime_ns,
  ino, mode, nlink, dev) differ; reported separately, non-fatal by default,
  exit 1 under `--strict-metadata`;
* **unchanged_content** — intersection minus modified/type_changed.

Exit codes: **0** clean, **1** content differences (or metadata-only with
`--strict-metadata`), **2** scan/hash errors or baseline integrity failure.
Before diffing, compare recomputes both baseline digests from the stored
entries and rejects a baseline whose `content_digest_sha256` or
`stat_digest_sha256` does not match (tamper/corruption detection). The report
also includes per-target added/removed/modified counts, the current snapshot's
own stability events, and the current digest. A compare against a baseline
captured from a live directory may legitimately return exit 1; read
`per_target` to see where.

`compare_check_1.txt/json` is the captured first real comparison; its exit
code was 1 with exactly the three concurrent-tournament modifications listed
above (no other target affected, baseline integrity OK).

A second real comparison (`compare_check_2.txt/json`, command window
2026-12-21T05:00:00Z–05:00:13Z, about six minutes after the baseline) returned
exit code 1 with baseline integrity OK and counts: added 11, removed 0,
modified 5, type_changed 0, metadata_only 7 (17,351 current entries,
unchanged content 17,335). **Every one of those changes was confined to the
concurrent `2026-12-20_..._global-tournament` target; the other six targets
again had zero added/removed/modified/metadata-only entries.** The compare
run's own snapshot saw one in-snapshot addition (`.../r2_p5_w05/compile_log.txt`).
This confirms the compare mode works on real data and that the protected
static targets and the prior 2026-12-21 campaign remained drift-free while the
concurrent tournament continued its own writes.

## Self-test (deterministic fixture)

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error hash_audit.py selftest
```

Captured result (`selftest_output.txt`): **`SELFTEST OK: 44 checks passed`**.
It builds a temporary fixture under this worker's own directory (removed
afterwards) and verifies: regular/symlink/broken-symlink/empty-file hashing and
counts; deterministic entries and digests (entry-list order independence);
clean compare with exit 0; metadata-only touch detected without changing
content digest; added, removed, modified regular, modified symlink retarget;
type change at the same path; per-target breakdown; CLI exit codes 0 and 1;
and baseline content/stat digest tamper detection.

## Reproduce the baseline

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  hash_audit.py baseline --out baseline.json \
  --summary-out baseline_summary.json --jobs 8
```

(Runs from this directory; `--root` is auto-detected by walking up to the
repository root. Re-running overwrites only the explicit `--out` /
`--summary-out` files inside this worker directory and never writes to any
target. Expect tournament counts/digests to differ on a later rerun because
that directory is live.)

## Hygiene and limitations

* No git commands, no package installs, no network, no compiled artifacts, no
  `__pycache__`/`.pyc` left behind. All Python runs used
  `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`,
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
* Writes by this worker are only the files listed above under this worker's
  directory. Targets were only opened read-only (`O_RDONLY|O_NOFOLLOW`).
  Reading iCloud-managed files can materialize them locally; it does not
  alter file contents or metadata captured here.
* The content hash covers exact file bytes. `stat_snapshot` additionally
  captures mtime_ns, ctime_ns, inode, mode, nlink, device (ctime catches most
  metadata changes); atime, xattrs and ACLs are not separately tracked.
* This is a point-in-time baseline with explicit nearby instability evidence;
  it does not by itself prove any path was untouched before or after the
  snapshot window. Compare mode is the tool for detecting later drift.
