# `p5_lead` — Pod 5 Lean 4 Formalizer Lead Synthesis

**Pod:** `pod5_lean`  
**Role:** Lead verification pass and synthesis across all `.lean` files in `runs/round1/pod5_lean/staging/` and all 23 workers (`p5_w01`..`p5_w23`).  
**Full Summary (including all 1,993 exact theorem/lemma names):** [`../POD5_SUMMARY.md`](../POD5_SUMMARY.md)

## Files in This Directory

- `script.py` — Runs `../p5_w22/audit_lean_staging.py` fresh across all 80 `.lean` files in `../staging/`, extracts all source-declared theorem/lemma names and `#print axioms` targets, verifies `ShannonC7/` immutability via `git` + SHA-256 comparison, reconciles against `p5_w23/staging_index.json`, and rolls up `p5_w01`..`p5_w23`.
- `audit_report.json` — Raw output of the fresh three-layer Lean 4.32.2 audit (139.396s).
- `output.json` — Complete structured synthesis output (pass/fail counts, per-module metrics, all 1,993 theorem/lemma names, all 434 `#print axioms` targets, `ShannonC7/` integrity proof, `p5_w23` reconciliation, and 23-worker rollup).
- `submission.json` — Tournament evidence metadata (`is_candidate: false`, `gate_passed: false`).

## Status Summary

- **Proved (Lean 4.32.2, standalone `Init`-only, zero `sorry`/custom axioms):** **21 / 21** top-level files in `staging/` (20 substantive modules + 1 comment-only placeholder `ShannonC7.lean`), **0 errors**, **0 warnings**, **0 static violations**, **24,793 lines**, **1,113,209 bytes**, **1,993** source-declared theorems/lemmas (**1,872 public**, **121 private**), **6,617** kernel constants, **4,278** kernel theorem constants, **434 / 434** `#print axioms` checks parsed, unique kernel axioms strictly `["Classical.choice", "Quot.sound", "propext"]`.
- **Snapshot files (`staging/ShannonC7/`, 59 `.lean` files):** **0 / 59** static violations, **0 / 59** compile (`compile_failed_rc_1` because local `.lake/` Mathlib cache is absent).
- **`ShannonC7/` immutability:** **Zero modifications confirmed** (`git status --short --ignored -- ShannonC7/` empty, `git diff --stat HEAD -- ShannonC7/` empty, 59/59 shared SHA-256 matches, 15 files only in `ShannonC7/Tests/`, 0 extra files in `staging/ShannonC7/`).
- **Only numerical / unproved (not formalized):** The open hypotheses `Phi_d(rho) < 1` for all `d` at some `rho < vartheta(C_7)` (Target a) and existence of a global Vrana anti-blocking corner achieving `c(C_7) > 1/vartheta(C_7)` with `c(C_7bar) <= 1/(7*c(C_7))` (Target b). No candidate is proposed; the certified corridor remains `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`.
- **Killed (formally confirmed in staging):** Bucket 15 biorthogonal Lovász handles (`Bucket15Biorthogonal.lean`), Bucket 16 fractional/submodular Haemers rank lock at `7/2` (`Bucket16HaemersSubmod.lean`), Bucket 19 `2^d`-cube hole-counting / parity defect (`Bucket19HoleCounting.lean`), Bucket 23 Weyl+Haemers Schatten-`p` locks `>= n/2` (`Bucket23SchattenLock.lean`, noting the explicit counterexample for un-squared `p=1/2` without spectral cap or unit lower bound), Bucket 26 degree-4 Schur-product frame superoperator (`Bucket26SchurRep.lean`), and Bucket 27 fixed-level Terwilliger/Lasserre-`k` `(3/7)^d` decay to 1 (`LocalConditioningDecay.lean`).

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_lead/script.py
```

Pass `--skip-audit-rerun` to regenerate `output.json` quickly from the saved `audit_report.json`.
