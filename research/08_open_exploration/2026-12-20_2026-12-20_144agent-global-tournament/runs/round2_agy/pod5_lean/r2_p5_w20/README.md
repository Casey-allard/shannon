# `r2_p5_w20` — Gate v8 Species 2 Exact Rational Certificate Verifier (Lean 4.32.2)

Standalone, `Init`-only Lean 4.32.2 module [`Species2V8Verifier.lean`](../staging/Species2V8Verifier.lean) formalizing **all 19 Gate v8 Species 2 graph keys** and **all 37 inequality predicates** from `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v8"`) over self-contained exact arbitrary-precision rationals (`ExactRat`).

## Classification (Proved / Exact / Numerical / Killed)

- **Proved (Lean 4.32.2, `Init`-only, 0 warnings, 0 errors, 0 `sorry`/`admit`/`native_decide`/custom axioms):**
  - `ExactRat` ordered-rational field arithmetic (`add`, `sub`, `mul`, `neg`, `sq`, `cube`, cross-multiplication `equiv`/`le`/`lt`, `geSqrt`, `prodGe`) and soundness lemmas (`le_trans`, `lt_trans`, `le_of_sq_le_sq_nonneg`, `mul_le_mul_of_nonneg_left`, `mul_le_mul_of_nonneg_right`, `mul_lt_mul_of_pos_right`).
  - Minimal-polynomial sign-change bracket theorems (`minpoly_varthetaC7_bracket`, `minpoly_varthetaC7Comp_bracket`, `vartheta_brackets_ordered`):
    - `p(x) = x³ + 7x² - 49x + 49`: `p(33176672073940953/10^16) < 0 < p(33176672073940954/10^16)` (width `10⁻¹⁶`).
    - `q(x) = x³ - 7x² + 7x + 7`: `q(21099162641747423/10^16) > 0 > q(21099162641747424/10^16)` (width `10⁻¹⁶`).
  - Key completeness: `Species2Key` (`allKeys_length = 19`, `allKeys_nodup`, `mem_allKeys`, `hasAllKeysBool_eq_true_iff`, `ofAssocList` returns `none` if any key is missing).
  - Verifier soundness & completeness: `verifySpecies2Bool_eq_true_iff`, `failedChecks_eq_nil_iff`, `verifySpecies2_implies_gate3_no_margin`.
  - 10 structural implication / redundancy theorems:
    - `kbar2_valid_of_P3`, `kbar2_valid_of_C4`, `kbar3_valid_of_P6`
    - `c5_geSqrt_of_submult`, `c9_geSqrt_of_submult`, `c7_cbar7_duality_of_submult`
    - `c7_le_c9_of_bounds`, `c7_le_pet_of_bounds`, `cbar7_gt_gate3_of_c7_duality`, `c7_c5_product_ge_7`
  - Axiom-free `decide` test suite covering:
    - 2 synthetic passing fixtures (`samplePassCert` with tight `C9*Cbar9 = 9` and `Pet*Petbar = 10`, and `slackPassCert`),
    - 6 missing-key negative tests (`K_2`, `Cbar9`, `C9_sq`, `C13`, `Petbar`, `ofAssocList` missing `Cbar9`),
    - 6 historical / margin-trap tests (`lovaszThetaFail`, `p2w22ExactFail` with `P6 = 201/61`, `p2w04ExactFail`, `p2w11StyleFail`, `marginTrapC7`, `marginTrapCbar7`),
    - All 37 individual Gate v8 check activations (`fail_01_lb_C7` through `fail_37_dual_Pet_Petbar`), including exact irrational-root traps (`C5 = 2.23606`, `C9 = 4.24264`, `C13 = 6.24499`) and negative-root rejections (`fail_neg_C5/C9/C13_rejected`).
- **Exact (Python 3.15 cross-check, `script.py` → `output.json`):**
  - 19/19 exact key-list parity and 37/37 exact check-ID parity with `checks/verify_candidate.py`.
  - 10/11 fixtures match identically; on `lovaszThetaFail`, `C7*Cbar7 = 6.999999999999999` (deficit `8.88e-16`), so zero-slack Lean also flags `gate1.submultiplicative.C7_x_Cbar7` and `complement_duality.C7_Cbar7` while float64 `verify_candidate.py` absorbs it inside its `1e-12`/`1e-9` slack (failing only both Gate 3 checks).
  - Zero forbidden tokens (`sorry`, `admit`, `native_decide`, `axiom`, `import`) outside comments.
- **Numerical:** None (all verifier inequalities are exact rational arithmetic).
- **Killed / Notes:** Not a new `Θ(C₇)` candidate (`is_candidate: false`, `gate_passed: false`). `samplePassCert` and `slackPassCert` are synthetic unit-test fixtures only, not graph functionals. Unlike `verify_candidate.py`'s float64 tolerances (`1e-14`, `1e-12`, `1e-9`) on non-strict inequalities, `Species2V8Verifier.lean` enforces zero-slack exact rational inequalities.

## Reproduction

```bash
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Species2V8Verifier.lean
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w20/script.py
```

Compile/axiom log saved to [`lean_compile_axioms.log`](./lean_compile_axioms.log) (exit code `0`, 17s, only standard axioms `propext`, `Classical.choice`, `Quot.sound` on proved theorems; zero axioms on all `decide` tests).
