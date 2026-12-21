# r2_p6_w20 — Independent Verification of Buckets 1–28 + 29–37 Coverage

**Pod:** `pod6_redteam` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false`  
**Verdict:** **YES — `checks/exclusion_buckets.json` SHOULD be updated to 37 buckets.** (Read-only audit: `checks/exclusion_buckets.json` was **not** modified by this agent.)

## Exact Findings (Script-Verified on Python 3.15.0)

1. **`MASTER_OBSTRUCTION_MAP_2026-12-20.md` coverage: `37/37` complete & contiguous**
   - **§2** (heading line 16, table lines `18-47`, data rows `20-47`): **28/28** contiguous IDs `1..28`, `0` malformed rows under math-aware 4-column parsing.
   - **§8** (heading line 265, table lines `269-279`, data rows `271-279`): **9/9** contiguous IDs `29..37`, `0` malformed rows under math-aware 4-column parsing, **9/9 verbatim byte-for-byte row match** against `MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md` §1 (lines `13-21`).
   - *Advisory formatting note:* 7 rows in §2 (IDs `3, 5, 7, 12, 18, 19, 21`) and 2 rows in §8 (IDs `32, 34`) contain unescaped `|` characters inside `$...$` math mode (strict non-math pipe counts range from `5` to `16`); all 37 parse cleanly into 4 non-empty columns when `$...$` math mode is respected.

2. **`checks/exclusion_buckets.json` coverage: `28/37` (STALE — update required)**
   - Contains contiguous IDs `1..28` (`0` extra IDs), **missing all 9 Buckets `[29, 30, 31, 32, 33, 34, 35, 36, 37]`**.
   - `source_lines` is `"18-47"`, matching §2 exactly but **omitting §8 (`269-279`)**. Proposed value: `"18-47, 269-279"`.
   - Bucket `1..28` label alignment vs. §2: **19/28** match exactly after LaTeX/ASCII normalization (IDs `1..19`). The remaining **9** (IDs `20..28`) differ only by stripped parenthetical tags (`(\`max x_0\`)`, `exp120`–`exp133`, `380d7f28`, `D61/S34–S36`), `C7^2` abbreviation, and minor punctuation (`B_0 Leakage`, `Triangle/Subcube-alpha`). No semantic mismatch was found in `1..28`.
   - `auto_rejected_families` lists only the **5** original families; it omits the **3** new Round-2 exclusions (`POD1C-FINITE-POSET-ANSATZ` 8-vertex refutation, `T4-SHEARER-TC-1118` cube-injection Shearer, single-vertex `P_3^d` local Lovász-field `Phi_I(x)`) and retired `p2_w11` (`T_7(1.75)`). In `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, only `p2_w11` appears (Bucket 37); the other 3 appear only in `ROUND2_AGY_BRIEF.md`.

3. **Gate v8 & `checks/` directory drift (read-only cross-check)**
   - `checks/verify_candidate.py`: `GATE_VERSION = "2026-12-20-v8"`, `MAX_BUCKET_ID = 37`, `SPECIES2_KEYS = 19`, enforces `1 <= x <= MAX_BUCKET_ID`, and **does not read `checks/exclusion_buckets.json` or enforce `auto_rejected_families`**.
   - `checks/test_verify_candidate.py`: contains `22` static `expect()` call sites (including `pass_bucket37`).
   - `checks/README.md`: **stale** — still documents `2026-12-20-v7`, `Buckets 1–28`, and `"seventeen"` tests.
   - `checks/collect_artifacts.py`: does not reference `exclusion_buckets.json` or validate `closest_buckets`.

## Separation of Evidence

- **Exact / deterministic (script-verified):** Contiguous ID sets `1..28`, `29..37`, `1..37`; line ranges `18-47` and `269-279`; `9/9` verbatim §8 vs `APPEND_01_AGY` match; SHA-256 digests of all 8 audited files in `output.json`; `verify_candidate.py` constants (`2026-12-20-v8`, `MAX_BUCKET_ID=37`, `19` Species 2 keys).
- **Numerical:** None (pure structural/schema audit).
- **Proved (Lean / written):** None claimed.
- **Killed / Refuted:** None (audit only; no candidate submitted).

## Files

- `script.py` — reproducible read-only Python 3.15 audit script (`-B -W error`).
- `output.json` — full audit output, SHA-256 hashes, 1–28 alignment table, `proposed_buckets_29_to_37_for_update`, `proposed_source_lines`, and 10 flags.
- `submission.json` — tournament submission metadata matching `SUBMISSION_TEMPLATE.json`.
- `README.md` — this summary.
