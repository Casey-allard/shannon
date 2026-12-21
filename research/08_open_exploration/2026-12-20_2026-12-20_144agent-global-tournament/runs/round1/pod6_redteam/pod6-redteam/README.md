# pod6-redteam (Pod 6 lead) — pre-sync gate audit

Runnable artifacts (stdlib only, deterministic, no network, no GPU):
- `script.py` → exact captured output `output.json` (current run: gate **v5 FINAL**, sha256 `cbd50cc9…`,
  selftest 15/15 PASS; 26 black-box probes).
- `strict_margin_test.py` → exact captured output `strict_margin_test_output.json` (named strict-margin
  test, 10/10 assertions PASS against v5).
- `output_v1_prepatch.json` is the historical exact capture of the same `script.py` probe set against the
  original v1 gate (sha `d5e87c70…`, selftest 8/8). The gate was patched v1→v2→v3→v4→v5 by the root
  while Pod 6 audited; v5 is declared FINAL. At hard sync all candidates are rerun fresh against v5 and
  old `gate_result.json` files are stale.

## What `script.py` does
1. Reads `roster.json`: headcount 24 (lead + 23 workers), 23 worker directories present.
2. Records the current verifier sha256 / `GATE_VERSION`, float constants and `(3/7)^d` baselines.
3. Runs `checks/verify_candidate.py --selftest` as a subprocess → **15/15 PASS** (v5).
4. Builds synthetic Species-2 (14-key set required by v5), Species-1 and metadata-bypass candidate
   directories in tempfiles and records the shared verifier's exact `gate_passed` / `failed_checks`.
5. Prints the v5 weakness summary.

## Current v5 probe results (from `output.json`)

| Probe | v5 verdict | Interpretation |
|---|---|---|
| `s2_strict_valid` (14 keys, P3=2,C4=2,P6=3,C9=4,Pet=4) | PASS | control |
| `s2_invalid_tiny_C7_huge_Cbar7` (C7=0.07, Cbar7=100) | FAIL gate0 C7,C7_sq | FIXED in v3 |
| `s2_negative_submult_values` (C5_sq=C7_sq=C7_x_Cbar7=-1) | FAIL gate0 | FIXED in v3 |
| `s2_gate0_C7_clearly_below_lean_lower` (C7=3.2588) | FAIL gate0 C7 | FIXED in v3 |
| `s2_gate0_negative_C7_sq` | FAIL gate0 C7_sq | FIXED in v3 |
| `s2_C7_at_vartheta` / `s2_Cbar7_at_threshold` | FAIL gate3 | strict bounds (with 1e-9 v2 margin) |
| `s2_inflated_Kbar` (Kbar_4=1e9) | **PASS** | no upper bound / Vrana S1-S2 normalization |
| `s2_v3_squeeze_violation_Cbar7_gt_C5` (Cbar7=2.30, C5=2.24) | **PASS** | violates map §4 co-order/squeeze |
| `s2_v3_huge_C5_Cbar7` (C5=100, Cbar7=100) | **PASS** | violates φ(C5)≤2.5 and φ(Cbar7)≤C5 |
| `s2_tolerance_C5_below_sqrt5_combined_v3` (C5=√5−4e-13, C5_sq=5−1e-12) | **PASS** | 1e-12 tolerance admits C5 below √5 |
| `s2_tolerance_complement_product_below_7` (true product 7−3.29e-13) | **PASS** | complement slack admits product<7 |
| `s2_gate0_C7_below_lean_lower_by_tolerance` (C7=3.258840066218353−5e-13) | **PASS** | gate0 tolerance admits value below certified Lean lower bound |
| `s2_v3_C5_sq_tolerance_below_5` (C5_sq=5−5e-13) | **PASS** | gate0 tolerance admits value below α(C5²)=5 |
| `s1_constant_0p1` | **PASS** | Species-1 unchanged: constant > (3/7)^d at d=5..7 |
| `s1_vartheta_powers` (≈ϑ^d) | **PASS** | trivial-scale huge margins pass |
| `s1_local_decay_plus_1e-6` | **PASS** | local-decay + epsilon passes |
| `s1_equality_d7` | FAIL species1.beats_local_decay.d7 | strict float baseline enforced |
| `meta_boilerplate_all_len_floor` | **PASS** | metadata is length-only |
| `meta_whitespace_claim`, `meta_bucket_out_of_range`, `meta_missing_novelty`, `meta_blank_source_pod`, `meta_claim_19_chars` | FAIL | length/type checks enforced |
| `meta_dangling_source_fields` | **PASS** | source never cross-checked |
| `meta_script_path_escape` (absolute script outside candidate dir) | **PASS** | metadata.script only checks is_file() |

## Named strict-margin test (`strict_margin_test.py`, v5 output)
Rule: a strict-gate pass needs absolute margin ≥1e-9 **and** relative margin ≥1e-9 for both
`C7 < ϑ(C₇)` and `Cbar7 > 1+sec(π/7)`; rounding equality is rejected. v5 verdicts:
- root-reported p2_w12 case (C7=3.317667207394095, Cbar7=threshold+2.7e-9): **REJECT**;
- nearest-binary64 C7, nextafter boundaries, equality at thresholds: **REJECT**;
- C7=ϑ−1e-8 with Cbar7=7/C7 (rel margin 3.01e-9): PASS;
- C7=ϑ−1e-7: PASS; C7=ϑ−1e-10: REJECT;
- **C7=ϑ−2e-9, rel margin 6.02e-10: v5 PASSES, named abs+rel rule REJECTS** → residual gap
  (v5 implements an absolute-only 1e-9 margin; recommended strengthening: abs ≥ max(1e-9, 1e-9·threshold)
  and record both margins).

## Exact vs numerical
Every gate verdict is the exit code/boolean from the frozen verifier; probe tables are exact float64
literals. High-precision constants (60 digits) and their ULP analysis are in `p6-w13/`; exact
Fractions/Decimals for the `(3/7)^d` baselines are in `p6-w11/`.

## What this does NOT establish
No candidate survives and no Θ(C₇) bound is claimed. The certified corridor remains
3.258840066218353 ≤ Θ(C₇) ≤ 3.3176672073940954; Pod 6 never edited `checks/` (root patched it).
The root-reported `p2_w12_nonhermitian_hyperbolic_pencil` is explicitly not a survivor.

## Falsifier
Re-run `python3 -B -W error script.py` and `python3 -B -W error strict_margin_test.py` here and compare
to `output.json` / `strict_margin_test_output.json` (must be run against gate v5 sha `cbd50cc9…`).
