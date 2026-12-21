# qd-p6-w17 — fresh pinned-verifier audit of all campaign seeds

**Agent:** `qd-p6-w17` (Pod 6, independent adversarial auditor; reports to `qd-pod6`)
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Status:** complete — all 4 seed files independently verified and accepted by a
fresh subprocess run of the pinned verifier; no seed beats the certified
baseline; no new claims are made here.

## Scope performed

1. Listed `campaign_root/seeds/` (4 files, no unexpected or missing files) and
   computed SHA-256 + byte size of each stored file.
2. Confirmed the pinned verifier identity: `checks/verify_lower_and_quantum.py`
   SHA-256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`,
   matching the documented v1.1.0 copy. Ran its `--schema` and `--selftest`
   fresh as subprocesses (schema exit 0, tool/version reported v1.1.0;
   selftest exit 0, **64/64 matched**, 1.747894 s).
3. Ran the pinned verifier **fresh** (one subprocess per witness, exact
   stdout/stderr/exit code captured, wall-clock timing recorded) on every
   seed:
   - `seeds/d6_M1120.json` and `seeds/d10_M134705.json` are JSON
     `discrete_z7` witnesses and were passed directly.
   - `seeds/d5_M367.txt` and `seeds/d8_M12143.txt` are **raw
     whitespace-separated coordinate files, not JSON witnesses**. They were
     wrapped verbatim (comments/blank lines skipped; no coordinate changed,
     added, removed or reordered) into `kind: "discrete_z7"` witness JSONs
     under `wrappers/`, and those wrappers were then verified fresh. An
     independent re-parse confirmed the wrapper `points` arrays equal the
     raw coordinate rows exactly.
4. Recorded verified `M`, `kind`, accepted/rejected, failed checks, exact
   rational bound-certificate verdict, exit codes and timings. Saved exact
   captured outputs and summary tables under this directory.

No manifest-format seed was present, so `--manifest` was not exercised. No
Pod-1..5 Round-1 outputs were read (Round-1 isolation preserved). Nothing
outside this agent's directory was written; `seeds/` and `checks/` were
read-only.

## Environment

- `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR` inside this
  agent directory.
- Python: `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- No git, no installs, no network. No `__pycache__`, `.pyc` or binaries left.

## Seed inventory (SHA-256 of file bytes as stored in `seeds/`)

| Seed file | Bytes | SHA-256 | Format |
|---|---:|---|---|
| `d10_M134705.json` | 2,964,267 | `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b` | JSON witness (run directly) |
| `d5_M367.txt` | 3,670 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | raw coordinates (wrapped verbatim) |
| `d6_M1120.json` | 50,463 | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | JSON witness (run directly) |
| `d8_M12143.txt` | 194,478 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` | raw coordinates (wrapped verbatim) |

Derived verbatim wrappers (our own files, not seeds):

| Wrapper | SHA-256 | Points |
|---|---|---:|
| `wrappers/d5_M367.witness.json` | `a72815130c510f63466e96388ba020c3023f1c60347a7241e7f19e2c10a4e0ee` | 367 |
| `wrappers/d8_M12143.witness.json` | `58bd6632d1ebceeb7da68ee6ecb9c62be6cc42a6a0a9330b7e096153c12b0d38` | 12,143 |

## Fresh pinned-verifier results

Timings are wall-clock seconds for one fresh subprocess
(`python3 -B -W error checks/verify_lower_and_quantum.py --witness <path>
--json-out <report>`) on the final recorded run; see `out/raw/*.runner.json`
for command, UTC start/finish, hashes and exit codes.

| Seed | kind | d | claimed M | verified M | accepted | status | failed checks | beats baseline | exit | duration (s) |
|---|---|---:|---:|---:|---|---|---|---|---:|---:|
| `d10_M134705.json` | discrete_z7 | 10 | 134,705 | **134,705** | **True** | verified | none | False | 0 | 16.972735 |
| `d5_M367.txt` | discrete_z7 | 5 | 367 | **367** | **True** | verified | none | False | 0 | 0.553519 |
| `d6_M1120.json` | discrete_z7 | 6 | 1,120 | **1,120** | **True** | verified | none | False | 0 | 0.432010 |
| `d8_M12143.txt` | discrete_z7 | 8 | 12,143 | **12,143** | **True** | verified | none | False | 0 | 1.338846 |

Every witness passed all **12/12** verifier checks:
`schema.kind`, `schema.witness_id`, `schema.source`, `schema.notes_type`,
`schema.d`, `schema.claimed_M`, `schema.claimed_M_matches`,
`schema.points_integer_range`, `duplicates_unique`, `conflict_bigint_bitmask`,
`conflict_direct_cyclic`, `methods_agree`. `failed_checks` is empty for all 4.
All subprocess exit codes are 0; all captured stderr files are 0 bytes; each
`--json-out` report is byte-identical to captured stdout. Total witness
verification time: 19.297110 s.

Exact rational bound-certificate verdicts (from the verifier, no floats used
for the verdict): none of the four seeds beats the certified baseline
`3.2588407547461085`.

| Seed | verified M | d | M^(1/d) (verifier display) | minimal integer M to beat baseline at this d | beats baseline |
|---|---:|---:|---:|---:|---|
| `d10_M134705.json` | 134,705 | 10 | 3.25790466561506 | 135,093 | False |
| `d5_M367.txt` | 367 | 5 | 3.25786596678352 | 368 | False |
| `d6_M1120.json` | 1,120 | 6 | 3.22257477860518 | 1,198 | False |
| `d8_M12143.txt` | 12,143 | 8 | 3.23996821276700 | 12,721 | False |

## Required confirmations

- **d10 M134705 SHA-256:** seed file and verifier-reported `details.sha256`
  both equal
  `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`,
  which **matches** the expected hash exactly. Verified `d = 10`,
  `kind = discrete_z7`, verified `M = 134,705`, accepted = **True**,
  status = **verified**, failed checks = none, exit 0.
- **d5 M367:** verified `d = 5`, `kind = discrete_z7`, verified **M = 367**,
  accepted = **True**, status = **verified**, failed checks = none, exit 0.
  (Does not beat baseline; threshold at d=5 is 368.)
- **d6 M1120:** verified `d = 6`, `kind = discrete_z7`, verified **M = 1,120**,
  accepted = **True**, status = **verified**, failed checks = none, exit 0.
  (Does not beat baseline; threshold at d=6 is 1,198.)
- **d8 M12143:** verified `d = 8`, `kind = discrete_z7`, verified
  **M = 12,143**, accepted = **True**, status = **verified**, failed checks =
  none, exit 0. (Does not beat baseline; threshold at d=8 is 12,721.)

Note: the verifier-reported `details.sha256` is the hash of the exact witness
bytes it loaded. For the JSON seeds that is the seed file hash; for the two raw
`.txt` seeds it is the derived wrapper hash (their raw seed hashes are recorded
separately in `out/summary.json`).

## Files in this directory

| Path | Purpose |
|---|---|
| `scripts/run_seed_audit.py` | Deterministic audit driver (stdlib only); writes only under this directory |
| `wrappers/d5_M367.witness.json`, `wrappers/d8_M12143.witness.json` | Verbatim raw-coordinate wrappers used for verification |
| `out/summary.json` | Full machine-readable audit record (inventory, per-seed results, checks, timings, confirmations) |
| `out/SUMMARY.md` | Generated human-readable summary table |
| `out/seed_inventory.json` | Seed list with sizes, hashes, mtimes and expected (d, M) |
| `out/<seed>.verify_report.json` | Verifier's `--json-out` report per seed (byte-identical to captured stdout) |
| `out/raw/seed_*.stdout`, `out/raw/seed_*.stderr` | Exact captured child streams per witness run |
| `out/raw/seed_*.runner.json` | Command, cwd, env pins, UTC start/finish, duration, exit code, stream hashes |
| `out/raw/verifier_schema.*`, `out/raw/verifier_selftest.*` | Exact captured `--schema` and `--selftest` runs |
| `out/run_console.json`, `out/run_console.stderr` | Console digest and stderr of the final audit run |
| `submission.json` | Worker deliverable summary |

## Reproduce

```bash
cd "runs/round1/pod6_audit/agents/qd-p6-w17"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_seed_audit.py \
  > out/run_console.json 2> out/run_console.stderr
```

The script re-runs the verifier fresh for all four seeds and overwrites only
this directory's generated outputs. It reads `seeds/` and `checks/` read-only.
