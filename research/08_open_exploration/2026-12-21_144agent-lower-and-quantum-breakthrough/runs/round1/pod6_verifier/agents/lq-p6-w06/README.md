# lq-p6-w06 — Comprehensive adversarial / invalid fixture suite

**Owner:** `lq-p6-w06` (direct worker, Pod 6, task w06).
**Scope:** everything here is under
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w06/`.
No files outside this directory were written; the shared verifier
`checks/verify_lower_and_quantum.py` was only read/invoked.

## Deliverables

| file | purpose |
|---|---|
| `index.json` | manifest: 98 fixture entry points with `expect` (`pass`/`fail`), `error_category`, `defect`, `verifier_requirement`, `sha256`; plus `category_ids`, `error_category_vocabulary`, 24 asset hashes |
| `fixtures/discrete/*.json` | 28 `discrete_z7` witnesses (5 pass, 23 fail) |
| `fixtures/torus/*.json` | 39 `continuous_torus` witnesses (7 pass, 32 fail) |
| `fixtures/quantum/*.json` + `fixtures/quantum/data/*` | 8 `povm_code` manifests (2 pass, 5 fail) with `.npz` arrays; 14 `npa_degree4` manifests (1 pass, 13 fail) with one `.npy` non-PSD block |
| `fixtures/lean/*.json` + `fixtures/lean/*.lean` + `fixtures/logs/*.log` | 10 `lean_module` manifests (2 pass, 8 fail) with Lean sources and `#print axioms` logs |
| `gen_fixtures.py` | deterministic generator for every fixture, asset and `index.json` |
| `oracle_check_fixtures.py` | independent reference oracle (does not import the generator or the shared verifier); recomputes verdict + category from raw data |
| `run_against_verifier.py` | invokes the published shared verifier through its documented CLI and compares per-fixture verdict + expected failed-check evidence |
| `reports/oracle_report.json`, `reports/oracle_stdout.txt` | oracle results (98/98 matched) |
| `reports/runner_report.json`, `reports/runner_stdout.txt` | shared-verifier comparison results (95/98 agreement, 3 gaps) |
| `reports/verifier_report.json`, `reports/verifier_selftest.json` | raw shared-verifier JSON reports |
| `submission.json` | required campaign submission record |

All 98 entry points are in the **native formats** accepted by the published
shared verifier (`--witness` for `discrete_z7`/`continuous_torus`, `--manifest`
for `povm_code`/`npa_degree4`/`lean_module`), so the suite can be run directly
with no adaptation. Auxiliary data files (`.npz`, `.npy`, `.lean`, `.log`) are
listed in `index.json["assets"]` with sha256.

## Reproduction commands

From this agent directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gen_fixtures.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error oracle_check_fixtures.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_against_verifier.py
```

`run_against_verifier.py` defaults to the published
`<campaign-root>/checks/verify_lower_and_quantum.py` (sha256
`8aac097f1322629201db323328ded13d5f0c2d72999b511d7af9660731b2307d`, identical to
`runs/round1/pod6_verifier/verify_lower_and_quantum.py` at run time). It runs
`--selftest` and then one batch with all 67 `--witness` and 31 `--manifest`
arguments.

## Coverage matrix (requested defect → fixture IDs / categories)

### Discrete `Z7^d` (28: 5 pass, 23 fail)

| requested defect | fixture IDs | category | notes |
|---|---|---|---|
| valid controls | `D-01`..`D-05` | — | d=1/d=2/d=5 valid sets incl. 7-point line |
| duplicate points | `D-06`, `D-07` | `discrete_duplicate_point` | duplicate is first pair / last pair |
| near-conflict (all cyclic distances <= 1) | `D-08`..`D-10` | `discrete_conflict` | adjacent (1,1), wrap `6` vs `0` (cyclic 1), and only the final pair conflicts |
| out-of-range coords | `D-11`..`D-13` | `discrete_coord_out_of_range` | `7`, `-1`, single point with `100`; mod-7 reduction would wrongly pass the first two |
| bad types | `D-14`..`D-21` | `discrete_bad_type` | string/float/bool/null/nested-list coordinate; points object; `d="2"`; `claimed_M="2"` |
| wrong d | `D-22`..`D-25` | `discrete_wrong_d` | all-too-long, all-too-short, mixed lengths, `d=17` outside 1..16 |
| claimed_M mismatch | `D-26`..`D-28` | `discrete_claimed_M_mismatch` | too high, too low, negative |

### Continuous torus `(R/(7/2)Z)^d` (39: 7 pass, 32 fail)

| requested defect | fixture IDs | category | notes |
|---|---|---|---|
| valid controls | `T-01`..`T-07` | — | exact distance 1; 2×2 unit grid; JSON ints; wrap distance 1; 1+1e-18; max coord 3.499999999; thirds |
| duplicate-equivalent fractions | `T-08`, `T-09` | `torus_duplicate_point` | `1/2` vs `2/4`, `3/2` vs `9/6`; `0` vs `0/5`, `1` vs `6/6` |
| boundary distance just below 1 | `T-10`..`T-13` | `torus_pair_distance_below_1` | `1-1e-6`; `1-1e-18` with float64 rounding to 1.0; wrap `5/2+1e-18` (float rounds to exact-1); `5/2+1e-9` |
| coordinate 7/2 or negative | `T-14`..`T-17` | `torus_coord_out_of_range` | exact `7/2`, `7`, `-1/2` (raw distance 1 would pass), `-1` |
| float coords | `T-18`..`T-20` | `torus_float_coordinate` | `0.5`/`1.5`; integral-valued `0.0`; exponent token `1e0` |
| bad denominator / malformed fraction | `T-26`..`T-32` | `torus_bad_fraction` | `1/0`, `0/0`, `1/two`, `1/-2`, `1/2/3`, `""`, `/2` |
| non-canonical rational string (strict grammar) | `T-33`, `T-34` | `torus_noncanonical_fraction_string` | `"0.5"`, `" 1/2 "` — Python `Fraction` accepts these, WITNESS_FORMAT only `p` or `p/q` |
| bad types | `T-21`..`T-25` | `torus_bad_type` | `true` (Python bool/int trap, distance 1.5), `null`, point string, `d="2"`, `claimed_M="2"` |
| claimed_M mismatch | `T-35`, `T-36`, `T-39` | `torus_claimed_M_mismatch` | high, low, negative |
| wrong d | `T-37`, `T-38` | `torus_wrong_d` | vectors too short / too long |

(IDs above are consecutive in `index.json`; exact ID→file mapping is in the manifest.)

### Quantum `povm_code` (7: 2 pass, 5 fail)

| requested defect | fixture IDs | category | notes |
|---|---|---|---|
| valid controls | `Q-POVM-01`, `Q-POVM-02` | — | m=2 rank-2 controls on sites `[0,0]`,`[0,2]`; real and complex-conjugate; rank-one vectors consistent |
| non-PSD effect | `Q-POVM-03` | `quantum_non_psd_effect` | effect at `[0,2]` = `diag(-0.5,0.25)`; rho/completeness/orthogonality valid |
| non-PSD Gram / Gram consistency | `Q-POVM-04` | `quantum_gram_mismatch` | zero vector at message 1 `[0,2]` while effect `diag(0.5,0)`; outer-product residual 0.5 |
| inconsistent completeness/sum | `Q-POVM-05` | `quantum_inconsistent_completeness` | message 1 sums to `diag(0.25,0.5)` vs rho `diag(0.5,0.5)` |
| orthogonality residual > 1e-12 | `Q-POVM-06`, `Q-POVM-07` | `quantum_orthogonality_residual` | true residuals `1e-6` and borderline `1.5e-12`; manifest also carries a false `claimed_orthogonality_residual: 1e-13` that must be ignored |

### Quantum `npa_degree4` (14: 1 pass, 13 fail)

| requested defect | fixture IDs | category | notes |
|---|---|---|---|
| structural positive control | `Q-NPA-01` | — | `claim_type=diagnostic` (so the shared verifier reports `checks_passed_non_certificate`, NOT an accepted certificate); CLARABEL-only, level=degree=4, residuals/PSD/receipt consistent |
| SCS-only solver | `Q-NPA-02` | `quantum_solver_not_clarabel` | `solver.name="SCS"` |
| missing residual | `Q-NPA-03`..`Q-NPA-06` | `quantum_missing_residual` | residuals block deleted; `{}`; missing `dual_residual`; `duality_gap: null` — **last two are accepted by the current shared verifier (gaps 1–2 below)** |
| wrong degree | `Q-NPA-07`, `Q-NPA-09` | `quantum_wrong_degree` | no `level` field and `degree=3`; and `level=4` but `degree=3`/`definition.moment_degree=3` inconsistent — **Q-NPA-09 accepted by current shared verifier (gap 3)** |
| wrong level | `Q-NPA-08` | `quantum_wrong_level` | `level=3` |
| non-PSD receipt / matrix block | `Q-NPA-10`..`Q-NPA-12` | `quantum_non_psd_receipt`, `quantum_non_psd_matrix` | receipt eigenvalues `[1e-8,-1e-3]`; declared PSD min `-1e-3`; `.npy` block `diag(1,-0.5)` |
| objective gap mismatch | `Q-NPA-13` | `quantum_duality_gap_mismatch` | primal 10 vs dual 12 |
| missing dual receipt | `Q-NPA-14` | `quantum_missing_dual_receipt` | upper manifest without `dual_receipt` |

### Lean `lean_module` (10: 2 pass, 8 fail)

| requested defect | fixture IDs | category |
|---|---|---|
| valid controls | `L-01`, `L-02` | — (no axioms; allowed axioms subset with matching claims) |
| forbidden `sorry` | `L-03` | `lean_forbidden_sorry` |
| forbidden `admit` | `L-04` | `lean_forbidden_admit` |
| forbidden `axiom` declaration | `L-05` | `lean_forbidden_axiom` |
| forbidden `native_decide` | `L-06` | `lean_forbidden_native_decide` |
| disallowed axiom in log | `L-07`..`L-10` | `lean_disallowed_axiom` (`sorryAx`; custom `bad_axiom`; `Lean.ofReduceBool`+`Lean.trustCompiler`; hidden `myHiddenAxiom` alongside all three allowed axioms) |

For the static-token fixtures the `.lean` source is the isolated defect: the
manifest's `#print axioms` log and claimed axioms are otherwise clean, so a
verifier that misses the token would accept. For the log fixtures the Lean
source is clean and the claimed axioms exactly match the parsed log, so only
the allowlist check can reject.

## Evidence

### 1. Independent oracle — 98/98 matched (`reports/oracle_report.json`)

```
ORACLE SUMMARY: 98/98 fixtures matched; mismatches=0 hash_mismatches=0
asset_mismatches=0 orphans=0 missing=0 unused_categories=0 all_ok=True
```

The oracle re-derives every verdict from raw fixture data (exact integer cyclic
checks, exact `Fraction` torus arithmetic, numpy eigendecompositions for
PSD/completeness/orthogonality/Gram, manifest receipt arithmetic, independent
Lean comment/string-aware token scan and `#print axioms` parser). It also
enforces the normative strictness where the shared verifier currently is
looser (the 3 gaps below).

### 2. Published shared verifier — selftest 60/60; fixtures 95/98 agreement, 3 gaps

`reports/runner_report.json` / `reports/verifier_report.json`:

- `--selftest`: exit 0, `ok=True`, `60/60` tests passed.
- fixture batch: verifier exit 1 (expected: suite contains intentional fails);
  `checked=98, passed=20, failed=78, accepted_as_certificate=17`.
- **0 unexpected rejections**: all 17 pass controls pass the shared verifier.
- **95/98** fixtures match both expected verdict and expected failed-check
  category evidence. The remaining 3 are real adversarial gaps in the current
  shared verifier (it returns `ok=true`, `failed_checks=[]` for each):

| ID | fixture | expected | shared verifier behavior | suggested tightening (lead-owned file) |
|---|---|---|---|---|
| `Q-NPA-05` | `fail_npa_missing_dual_residual.json` | fail `quantum_missing_residual` | accepted: `residuals={"primal_residual":1e-10,"max_residual":1e-10}` is a non-empty numeric mapping | require explicit numeric `primal_residual` **and** `dual_residual` keys in `residuals` |
| `Q-NPA-06` | `fail_npa_null_duality_gap_residual.json` | fail `quantum_missing_residual` | accepted: `_collect_numeric` silently drops `"duality_gap": null`, leaving two valid numeric residuals | reject any residual mapping containing a non-numeric/null value (or require every declared residual key to be a finite non-negative number) |
| `Q-NPA-09` | `fail_npa_level4_degree3_inconsistent.json` | fail `quantum_wrong_degree` | accepted: `level=4` satisfies `degree.level_4`, while `degree=3` and `definition.moment_degree=3` are ignored | check all present degree-bearing fields (`degree`, `moment_degree`, `definition.moment_degree`, `npa_degree`) equal 4 and are mutually consistent |

Because all three gap fixtures carry `claim_type="upper"`, the shared verifier
currently counts them in `accepted_as_certificate=17` (5 discrete + 7 torus + 2
Lean valid controls + these 3 invalid manifests). They are synthetic
hand-written receipts, **not** Pod-4 certificates; do not count
`accepted_as_certificate` from this suite as corridor evidence, and tighten the
three checks before using `--scan-dir` for the sync gate.

## Notes / limitations

- The quantum and Lean fixtures are manifest-level / array-level adversarial
  controls; they do not claim any new `alpha*(C7^2)` bound or Lean theorem.
- `Q-NPA-01` uses `claim_type="diagnostic"` and a vacuous threshold so it
  cannot be mistaken for a mathematical upper certificate.
- The `povm_code` pass controls are `m=2` (`claim_type="povm_control"`), not
  `m=11`; they exercise every POVM verifier check without asserting an
  `alpha*` lower bound.
- Strict fraction-string policies (`torus_noncanonical_fraction_string`:
  decimal-point and whitespace-padded strings rejected) match WITNESS_FORMAT's
  `p` / `p/q` grammar and the shared verifier's `_RAT_COORD_RE`.
- No subagents were spawned; no git commands were run; no packages installed;
  no `__pycache__`/`.pyc` or scratch files are left here (all Python runs used
  `-B` with `PYTHONDONTWRITEBYTECODE=1` and `CUDA_VISIBLE_DEVICES=""`).
