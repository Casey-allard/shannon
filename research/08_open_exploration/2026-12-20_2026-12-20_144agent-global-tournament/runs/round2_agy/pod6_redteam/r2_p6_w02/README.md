# `r2_p6_w02` — Gate v8 Stress Test: New Graph Keys (`K_2`..`Petbar`)

- **Pod:** `pod6_redteam`
- **Status:** `numerical` (executable Gate v8 boundary audit; not a `Theta(C_7)` candidate)
- **Gate version:** `2026-12-20-v8` (`checks/verify_candidate.py`, Python `3.15.0`)
- **Selftest baseline:** `27/27 PASS`
- **Full stress run:** `127/127` evaluations (all with AST anti-hardcoding screen + Python 3.15 subprocess), `0` mismatches vs. Gate v8 coded rules, `0` unexpected co-failures, `5.397 s`.

---

## 1. Exact Boundary Matrix (`eps in {1e-16, 1e-12, 1e-9}`)

All 11 assigned checks + 2 bonus new v8 checks (`K_2 <= Cbar9`, `C9_sq <= C9^2`). `col` = sub-ULP collapsed to `stored_violation = 0.0` in IEEE-754 float64.

| Check | Gate v8 Check ID | Coded Tol | `eps = 1e-16` | `eps = 1e-12` | `eps = 1e-9` |
|---|---|---:|---|---|---|
| `K_2 >= 1` | `gate0.known_lower_bound.K_2` | `1e-14` | PASS (`1.110223e-16`) | FAIL (`9.999779e-13`) | FAIL (`1.000000e-09`) |
| `Cbar9 >= 2` | `gate0.known_lower_bound.Cbar9` | `1e-14` | PASS (`0.0`, col) | FAIL (`1.000089e-12`) | FAIL (`1.000000e-09`) |
| `C9 >= sqrt(18)` | `gate0.known_lower_bound.C9` | `1e-14` | PASS (`0.0`, col) | FAIL (`1.000089e-12`)* | FAIL (`1.000000e-09`)* |
| `C9_sq >= 18` | `gate0.known_lower_bound.C9_sq` | `1e-14` | PASS (`0.0`, col) | FAIL (`9.983125e-13`) | FAIL (`1.000000e-09`) |
| `C13 >= sqrt(39)` | `gate0.known_lower_bound.C13` | `1e-14` | PASS (`0.0`, col) | FAIL (`1.000089e-12`) | FAIL (`1.000000e-09`) |
| `Petbar >= 2` | `gate0.known_lower_bound.Petbar` | `1e-14` | PASS (`0.0`, col) | FAIL (`1.000089e-12`) | FAIL (`1.000000e-09`) |
| `Cbar9 <= Cbar7` | `gate0.monotonicity.Cbar9_le_Cbar7` | `1e-12` | PASS (`0.0`, col) | PASS (`1.000089e-12`)† | FAIL (`1.000000e-09`) |
| `C7 <= C9` | `gate0.monotonicity.C7_le_C9` | `1e-12` | PASS (`0.0`, col)‡ | PASS (`1.000089e-12`)†‡ | FAIL (`1.000000e-09`)‡ |
| `C7 <= Pet` | `gate0.monotonicity.C7_le_Pet` | `1e-12` | PASS (`0.0`, col)‡ | PASS (`1.000089e-12`)†‡ | FAIL (`1.000000e-09`)‡ |
| `C9*Cbar9 >= 9` | `complement_duality.C9_Cbar9` | `1e-9` | PASS (`0.0`, col) | PASS (`1.000089e-12`) | PASS (`1.000000e-09`)§ |
| `Pet*Petbar >= 10` | `complement_duality.Pet_Petbar` | `1e-9` | PASS (`0.0`, col) | PASS (`1.000089e-12`) | PASS (`1.000000e-09`)§ |
| *bonus* `K_2 <= Cbar9` | `gate0.monotonicity.K_2_le_Cbar9` | `1e-12` | PASS (`0.0`, col) | PASS (`1.000089e-12`)† | FAIL (`1.000000e-09`) |
| *bonus* `C9_sq <= C9^2` | `gate1.submultiplicative.C9_sq` | `1e-12` | PASS (`0.0`, col) | PASS (`9.983125e-13`) | FAIL (`1.000000e-09`) |

Notes:
- `*` At `eps = 1e-12` and `1e-9`, `C9 = sqrt(18) - eps` with `C9_sq = 18.0` also co-fires `gate1.submultiplicative.C9_sq` (expected: `18 - C9^2 ≈ 2*sqrt(18)*eps > 1e-12` for `eps > 1.1785e-13`).
- `†` `stored_violation = 1.000089e-12 > 1e-12` in exact rational arithmetic, yet `lhs <= rhs + 1e-12` passes because float64 rounds both `lhs` and `rhs + 1e-12` to the same representable value.
- `‡` Overall gate fails solely due to the irreducible `gate3.C7_below_vartheta` background failure when forcing `C7 = C9` or `C7 = Pet`.
- `§` Inclusive boundary `prod >= target - 1e-9` accepts exact `1e-9` deficit; CLI check confirms `1.01e-9` fails with exit code `2`.

---

## 2. Exact IEEE-754 Threshold-Edge Crossings & Redundancy Audit

### Exact / Computer-Verified Findings
1. **Sub-ULP collapse at `eps = 1e-16`:** `12/13` checks round `threshold ± 1e-16` identically to `threshold`. Only `K_2 = 1.0 - 1e-16` remains distinct (`deficit = 2^-53 = 1.110223e-16`).
2. **Float64 boundary flips at `requested_eps = 1.01e-14` (`LOWER_BOUND_EPS = 1e-14`):** `5/6` lower-bound checks pass when real-math `eps > tol`:
   - `Cbar9`, `Petbar`: `stored_violation = 9.992007221626409e-15` (PASS).
   - `C9`, `C13`: `stored_violation = 9.769962616701378e-15` (PASS).
   - `C9_sq`: `stored_violation = 1.0658141036401503e-14` (`> 1e-14`!), yet PASS because `math.ulp(18.0) = 3.552713678800501e-15`, so both `18.0 - 1e-14` and `18.0 - 1.01e-14` round to `18.0 - 3*ulp`.
3. **Monotonicity (`1e-12`) and complement duality (`1e-9`) edge crossings:** `0` boundary flips at `{0.99, 1.00, 1.01} * tol` (`0.99*tol` and `1.00*tol` PASS; `1.01*tol` FAIL).
4. **Additional float64 identity:** `math.sqrt(18.0)**2 - 18.0 = -3.552713678800501e-15` (`-1 ULP`), while `sqrt(18)*(9/sqrt(18)) - 9.0 = 0.0`, `4.25*(9/4.25) - 9.0 = 0.0`, `4.0*2.5 - 10.0 = 0.0`.
5. **Mathematical redundancy of `C7 <= C9` and `C7 <= Pet`:** Any candidate passing `gate3.C7_below_vartheta` (`C7 < 3.317667204076429`) and `gate0.known_lower_bound.{C9,Pet}` has forced slack `+0.9249734830428462` (`C7 <= C9`) and `+0.682332795923561` (`C7 <= Pet`).
6. **CLI subprocess checks (`4/4` OK):** `cli_pass_baseline` (`rc=0`), `cli_pass_pet_petbar_1e9_inclusive` (`rc=0`), `cli_fail_pet_petbar_1p01e9` (`rc=2`, `complement_duality.Pet_Petbar`), `cli_fail_k2_1e12` (`rc=2`, `gate0.known_lower_bound.K_2`).

### Proved / Exact / Numerical / Killed Separation
- **Proved (elementary arithmetic):** Redundancy slack bounds for `C7 <= C9` (`>= 0.92497`) and `C7 <= Pet` (`>= 0.68233`), and `C9`/`C9_sq` coupling threshold `1e-12/(2*sqrt(18)) ≈ 1.1785e-13`.
- **Exact (IEEE-754 / `Fraction`):** All `ulp(...)`, sub-ULP collapse flags, exact rational deficits, and `sqrt(18)^2 - 18 = -2^-48`.
- **Numerical (Gate v8 execution):** 127 full `verify_candidate.evaluate(..., skip_ast_check=False)` runs + 4 CLI invocations recorded in `output.json`.
- **Killed:** None (no Gate v8 logic/sign bug found; additive float64 tolerances behave exactly as coded, with the documented `1.01e-14` quantization effect on `LOWER_BOUND_EPS`).

---

## 3. Files

- [script.py](script.py) — runnable boundary & threshold-edge stress-test harness
- [output.json](output.json) — complete JSON record of all 127 evaluations, float64 audit, and CLI checks
- [submission.json](submission.json) — tournament submission record
- [README.md](README.md) — this summary
