# `r2_p5_w23` — Round-2 Lean 4.32.2 Staging Index & `ShannonC7/` Zero-Diff Audit

**Pod:** `pod5_lean`  
**Role:** Index every `.lean` file in `runs/round2_agy/pod5_lean/staging/`, run standalone Lean 4.32.2 compile/axiom/token/namespace audits, and confirm zero modifications to root `ShannonC7/` (strictly read-only, zero `git` commands).  
**Toolchain:** Lean 4.32.2 (`arm64-apple-darwin24.6.0`, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`, `/opt/homebrew/bin/lean`, pure `Init` only, no `-o` / no `.olean`).  
**Snapshot (UTC):** `2026-12-21T05:33:55Z`  
**Deliverables:** [`STAGING_R2_INDEX.md`](STAGING_R2_INDEX.md), [`staging_r2_index.json`](staging_r2_index.json), [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json).

## Exact Audit Outcome

- **21** `.lean` files present in `runs/round2_agy/pod5_lean/staging/` (`33,778` lines, `1,589,950` bytes, `0` non-`.lean` entries, `0` R1 filename overlaps, `0` external imports, `0` top-level namespace collisions, `0` forbidden tokens in comment/string-stripped code, `0` code references to `ShannonC7`).
- **19 / 21 compiled cleanly** (`exit_code = 0`, `0` errors, `13` unused-simp warnings in `Bucket31S4Gauge.lean`, `28,086` lines, `1,299,627` bytes, `2,036` theorems/lemmas [`1,905` public], `958` defs/abbrevs, `96` types, `118` instances):
  - `16 / 19` carry in-file `#print axioms` commands (`363 / 363` reports strictly inside `{Classical.choice, Quot.sound, propext}`, `0` non-standard axioms).
  - `3 / 19` omit in-file `#print axioms` and are backed by companion owner logs, all strictly standard axioms (`291` reports total, `0` bad):
    - `BaseV8.lean` (`r2_p5_w01/axioms.log`): `88` reports (`48` with deps, `40` axiom-free), `{Classical.choice, Quot.sound, propext}`.
    - `Bucket29Gamma2.lean` (`r2_p5_w13/axiom_audit.log`): `49` reports (`49` with deps, `0` axiom-free), `{Classical.choice, Quot.sound, propext}`.
    - `PetbarPinch.lean` (`r2_p5_w06/axioms.log`): `154` reports (`102` with deps, `52` axiom-free), `{Quot.sound, propext}`.
- **2 / 21 failed at snapshot (actively mid-edit, no owner `submission.json` yet; `r2_p5_w17` and `r2_p5_w18` absent):**
  - `Bucket34NeutralFlips.lean`: `3,254` lines, `159,698` bytes, exit `1`, `79` errors, `13` warnings, `0` suspect tokens, `0` in-file `#print axioms`.
  - `Bucket35ConstR.lean`: `2,438` lines, `130,625` bytes at snapshot (subsequently observed growing to `130,905` bytes at `00:34` local), exit `1`, `47` errors, `8` warnings, `0` suspect tokens, `9` `sorryAx` reports caused by elaboration failures.
- **Root `ShannonC7/` zero-diff audit (read-only, zero `git` commands):**
  - **`59 / 59`** core `.lean` files match the read-only Round-1 mirror `runs/round1/pod5_lean/staging/ShannonC7/` byte-for-byte (SHA-256 + size, `0` mismatches, `0` missing, `0` unexpected non-test additions).
  - **`0 / 74`** root files modified since `2026-12-20T00:00:00Z` (all `74` files, including all `15` `ShannonC7/Tests/*.lean`, have mtime `2026-12-14T21:16:50Z`).
  - Root `ShannonC7.lean` absent (`false`); 74-file manifest SHA-256: `c75f221396a06462a731dd72cfcee494a350e5208bec7eb1b15606ab16bcd398`.

## Epistemic Separation

- **Proved (Lean 4.32.2, standalone `Init`-only):** The `19` passing R2 staging modules (`AlphaC13Sq39`, `AlphaC9Sq18`, `BaseV8`, `Bucket29Gamma2`, `Bucket30DiagSlice`, `Bucket31S4Gauge`, `Bucket33Pinching`, `Bucket36PolarRecip`, `Cbar9CoHom`, `HaemersCbar7Exact`, `P6EquivKbar3`, `Paley17SRG`, `PetbarPinch`, `RefuteP2W22`, `RefutePod1c`, `SmallPosetCoHom`, `Species1V8Verifier`, `Species2V8Verifier`, `VarthetaIrrational`), all with `0` errors, `0` suspect tokens, and standard-only axioms.
- **Exact (SHA-256 / audit / compilation):** All file checksums, line/byte/declaration counts, `59 / 59` mirror equality, and `74 / 74` mtime checks in [`staging_r2_index.json`](staging_r2_index.json).
- **Numerical:** None.
- **Not yet passing / mid-edit:** `Bucket34NeutralFlips.lean` and `Bucket35ConstR.lean` (re-run `script.py` after `r2_p5_w17`/`r2_p5_w18` finish).
- **Killed / Not claimed:** This is an infrastructure audit (`is_candidate: false`, `gate_passed: false`). It claims no upper bound below `vartheta(C_7) = 3.3176672073940954` and leaves closed Buckets 1–37 and the 3 Round-2 exclusions untouched.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w23/script.py
```

Note: An earlier sequential pass audited the initial 15 files (`15/15` pass, `22,854` lines, `1,080,586` bytes, `1,567` thm/lem, `254` axiom reports, `0` suspect hits, `0` non-standard axioms). The final parallelized run (4 workers) captures all 21 staging files present at `2026-12-21T05:33:55Z`.
