# E2E Verification Suite Ready (`TEST_READY.md`)

**Status:** M4 INTEGRATED & READY (`FinalIntegrationAndPush`)  
**Track:** `E2E_Track` (Feature F15 — Independent Opaque-Box Verification Suite)  
**Specification:** [`TEST_INFRA.md`](TEST_INFRA.md)  
**Target Toolchain:** `leanprover/lean4:v4.32.2` + `mathlib4@v4.32.2` (Lake `5.0.0`)  
**Runtime Dependencies:** POSIX `bash` + Python 3 standard library only (zero third-party packages, zero network calls)

---

## 1. Suite Inventory & Verified Self-Test Status

| Component | Path | Count | Verification Status |
|---|---|---:|---|
| CLI Wrapper | `verify/run_e2e.sh` | — | Verified (`PYTHONDONTWRITEBYTECODE=1`, dynamic `elan` PATH) |
| Python CLI Driver | `verify/runner.py` | — | Verified (strict exit codes `0` / `1` / `2`, `--lean-timeout 180`, `--axioms-timeout 3600`, JSON schema v1.0) |
| Shared Harness | `verify/common.py` | — | Verified (Mathlib `.olean` pre-flight guard, `LEAN_NUM_THREADS=2 lake build ShannonC7.Main`, `LEAN_NUM_THREADS=1` + `axioms_timeout` for `verify_axioms.sh`, RSS monitoring, zero-traceback boundary) |
| Independent Verifier | `verify/cross_check.py` | — | Verified (single-pass O(N) Lean 4.32.2 fail-closed pure-math lexer, strict axiom whitelist, exact `int`/`Fraction` math, 5-graph obstruction testbed, Option A-Report honesty audit) |
| Opaque-Box Lean Audit | `verify/e2e_audit.lean` | 52 `#print axioms` | Verified (imports ONLY `ShannonC7.Main` + 14 non-deprecated Mathlib leaf modules; independent textbook Fekete equivalence; audits M1–M3, `PortfolioLower`, `FrontierLower`, `ComplementLower`, `AlphaC7Quad`, `StructuralBounds`) |
| Tier 1 (Category-Partition) | `verify/tiers/tier1.py` | **70** | `T1-F01-01` .. `T1-F14-05` |
| Tier 2 (BVA & Negative) | `verify/tiers/tier2.py` | **70** | `T2-F01-01` .. `T2-F14-05` |
| Tier 3 (Pairwise Cross-Feature) | `verify/tiers/tier3.py` | **16** | `T3-P01` .. `T3-P16` |
| Tier 4 (Real-World Workloads) | `verify/tiers/tier4.py` | **8** | `T4-W01` .. `T4-W08` (incl. 37 `EXPECTED_PROJECT_DELIVERABLES`) |
| **Total E2E Tests** | `verify/tiers/` | **164** | **Ready** |
| Isolated Mutation Self-Tests | `verify/self_test.py` | **18** | **18/18 PASS** (`ST-01` .. `ST-18`, exit 0, 0 bytecode pollution) |

---

## 2. M4 Synchronization Notes

1. **`verify_axioms.sh` Timeout Separation (`verify/common.py`, `verify/runner.py`):** Separated `axioms_timeout: int = 3600` (`--axioms-timeout`, default `3600`s, `LEAN_NUM_THREADS=1`) for `scripts/verify_axioms.sh` (whose trust-level-0 replay of `AlphaC7Quad.lean` takes `~38 min`) from `--lean-timeout 180` for `e2e_audit.lean`.
2. **Upgraded Bounds & Deliverables (`e2e_audit.lean`, `cross_check.py`, `tiers/*.py`):** Synchronized `c7_shannonCapacity_sandwich` (`3258835618853760 / 10^15` via `c7_lower_num_m1`/`c7_lower_den_m1`), `c7_compl_sandwich` (`2036581869953041 / 10^15`), `c7_pow4_sandwich` (`≤ 114`), `c7_pow5_sandwich` (`≤ 399`), `StructuralBounds`, and all 52 `#print axioms` checks.

---

## 3. Execution Commands

```bash
# Run isolated self-tests (18/18)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test

# List exact test inventory (164 E2E + 18 self-tests)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --list

# Run full 4-tier E2E suite (164/164)
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build
```
