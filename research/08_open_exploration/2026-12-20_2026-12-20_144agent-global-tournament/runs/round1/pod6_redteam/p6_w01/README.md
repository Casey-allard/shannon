# p6_w01 — Gate Stress Test: Precision & Boundary Tolerances

**Pod:** `pod6_redteam` | **Target:** `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v7"`)  
**Status:** `numerical` (gate-verifier red-team audit; **not** a $\Theta(C_7)$ candidate)  
**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w01/script.py
```

## Summary

- Bundled `verify_candidate.py --selftest`: **17/17 PASS** (exit 0).
- Adversarial pytest-free suite (`script.py` → `output.json`): **95 cases** (including 17 direct CLI runs with `-B -W error`), **95/95 matched expected pass/fail**, **22 loophole/defect cases documented**.
- Required boundary attacks **properly rejected** by the gate:
  - `C7 = VARTHETA_C7 - 1e-16` (note: in float64 this equals `VARTHETA_C7` identically since `ulp(VARTHETA_C7) = 4.441e-16`; `VARTHETA_C7` itself is rounded UP from exact by `+4.258e-16`), rejected by `gate3.C7_below_vartheta` (CLI exit 2).
  - `Cbar7 = VARTHETA_C7_COMP + 1e-16` (equals `VARTHETA_C7_COMP` in float64; rounded DOWN from exact by `-1.764e-16`), rejected by `gate3.Cbar7_above_vartheta` (CLI exit 2).
  - `C7 * Cbar7 = 7 - 1e-8`, rejected by both `complement_duality.C7_Cbar7` and `gate1.submultiplicative.C7_x_Cbar7` (CLI exit 2).
  - `NaN`, `Infinity`, `-Infinity`, `bool`, `str`, `null`, `list`, `dict`, negative `C7`/`d7` all return `passed: false`.

## Verified Loopholes & Defects (22 cases)

1. **Species-1 `d=5` float64 rounding before `Fraction(str(value))` (false PASS):**
   - `verify_candidate.py` converts `got[d]` via `float(got[d])` before `Fraction(str(value))` (lines 425–426).
   - The JSON literal `d5 = 0.014458261453144523115268597319` is **strictly below** `(3/7)^5 * (1 + Fraction(STRICT_MARGIN))`, yet float64 rounds it UP to `0.014458261453144524` (`+8.846e-19`), so the gate returns **`passed: true` (CLI exit 0)**. Same for `float(Fraction(3,7)**5 * (1 + Fraction("1e-9")))`.
2. **Tolerance-slack bypasses (`1e-9`, `1e-12`, `1e-14`):**
   - `complement_duality.C7_Cbar7` uses `1e-9` slack (1000× looser than `gate1.submultiplicative`'s `1e-12` and `1e5×` looser than `gate0`'s `1e-14`). At `C7*Cbar7 = 7 - 9.99e-10`, `complement_duality.C7_Cbar7` itself passes (only other checks block it). At `C7*Cbar7 = 7 - 9e-13` (with `C7_x_Cbar7 = 7.0`), the **entire gate passes (CLI exit 0)**.
   - Full-gate passes despite strict violations: `Kbar_2 = 2 - 9e-13`, `C5 = sqrt(5) - 2e-13` (with `C5_sq = 5.0`), `C5_sq = 5 + 9e-13`, `C7 = THETA_LOWER_LEAN - 9e-15`, `Cbar7 = C5 + 9e-13`.
3. **Missing Species-2 graph invariants (full-gate PASS, CLI exit 0):**
   - `Kbar_2 = 1000, Kbar_3 = 3, Kbar_4 = 4, P3 = C4 = 1000, C5 = 3.28 (> 2.5 = chi_bar_f(C5)), C9 = Pet = 1000` passes every v7 check. Missing: `Kbar_m = m` (or `<= m`), `Kbar_2 <= Kbar_3 <= Kbar_4`, `Kbar_2^2 >= Kbar_4`, `C5 <= 2.5`, `C5 <= Kbar_3`, `Cbar7 <= Kbar_3`.
4. **Species-1 missing `d4` nonnegativity & upper sanity bounds (full-gate PASS, CLI exit 0):**
   - With `direction = "higher_is_better_nonnegative"`, `d4 = -1e100` (logged as `advisory.d4_above_local_decay: passed=true`) and `d5 = d6 = d7 = 1e308` pass. `d4 = -1.0` also passes.
   - Conflicting alias keys (`d7 = +0.0127`, `d=7 = -1.0`, `"7" = -0.5`) silently pass via `_get_dim_value` precedence.
   - Duplicate JSON key (`"C7": 3.5, "C7": 3.29`) silently passes (last wins in `json.loads`).
5. **Invalid RFC 8259 JSON in `gate_result.json` on `NaN`/`Infinity`/`-Infinity` (6 CLI cases):**
   - Rejected (`passed: false`, CLI exit 2), but `json.dumps` defaults to `allow_nan=True`, writing raw `NaN`/`Infinity`/`-Infinity` from `raw_output` into `gate_result.json` and stdout.
6. **Uncaught `OverflowError` on huge integers (`10**400`) in `_finite_number` (2 cases):**
   - Calling `evaluate()` directly raises `OverflowError: int too large to convert to float` on `C7 = 10**400` or `d7 = 10**400`. CLI `main()` catches it and emits `passed: false` with `checks: []` / `failed_checks: []` (bypassing structured checks).

## What Is Proved vs Numerical vs Killed

- **Exact / computer-assisted checks:** Constant error audit (`VARTHETA_C7`, `VARTHETA_C7_COMP`, `Fraction(1e-9) - 1/10^9 = +6.228e-26`), `d=5` float64 round-up counterexample, and all 95 executable gate test outcomes in `output.json`.
- **Numerical / test evidence:** Empirical verification of `checks/verify_candidate.py` (v7) behavior only; no new mathematical theorem on $\Theta(C_7)$ is claimed.
- **Killed / ruled out:** Claim that v7 enforces exact strict inequalities, RFC 8259 JSON outputs, `d4 >= 0` for `higher_is_better_nonnegative`, or complete `Kbar_m`/poset invariants on Species-2 tables.
