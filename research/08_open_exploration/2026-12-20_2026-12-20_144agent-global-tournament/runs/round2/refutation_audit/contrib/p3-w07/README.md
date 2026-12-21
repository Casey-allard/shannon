# p3-w07 — P2-W04-CLOSEDWALK-FCC refutation reproduced under gate v7

**Status: `refuted` (gate v7). `is_candidate: false`, `gate_passed: false`.**
Finite-gate / computer-assisted refutation; this does not move the Θ(C₇)
corridor and is not an upper-bound candidate.

## What was done

1. Read (never modified) the frozen Round-1 candidate
   `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` and copied only
   its `manifest.json` and `evaluate.py` into `candidate_copy/` here.
   Source hashes are recorded in `output.json`; round-1 files are unchanged.
2. Ran the copied evaluator fresh (`python3 -B -W error evaluate.py`); its
   exact stdout is `candidate_copy/output.json` and its values equal the
   Round-1 `output.json` exactly.
3. Ran the updated verifier `checks/verify_candidate.py`
   (`GATE_VERSION = "2026-12-20-v7"`) with `--manifest candidate_copy/manifest.json --json-out v7_gate_result.json`.
   Exit code 2, `passed: false`.
4. Compared the v7 checks with the stored Round-1 v6 `gate_result.json`.

## Fresh evaluator values (identical to Round-1 output.json)

| key | value |
|---|---:|
| Kbar_2 | 2.0 |
| Kbar_3 | 3.0 |
| Kbar_4 | 4.0 |
| P3 | 2.4369773604518072 |
| C4 | 2.068510089292281 |
| P6 | 3.373720863910995 |
| C9 | 4.2153457655663455 |
| Pet | 5.306768340168354 |
| C5 | 2.5516105845956156 |
| C7 | 3.278602262107158 |
| Cbar7 | 2.4062548822006633 |
| C5_sq | 6.510716575420379 |
| C7_sq | 10.749232793094174 |
| C7_x_Cbar7 | 7.889152699989488 |

Evaluator exit 0; v7 gate run ≈2.39 s (evaluator ≈2.56 s), well under 60 s.

## Exact v7 failed checks (4 of 42) and violation excesses

`lower <= upper` monotonicity; violation excess = `lower − upper > 0`:

| check id | lower value | upper value | excess | required |
|---|---:|---:|---:|---|
| `gate0.monotonicity.P3_le_Kbar_2` | P3 = 2.4369773604518072 | Kbar_2 = 2.0 | **+0.43697736045180724** | P3 <= Kbar_2 (verified co-homomorphism) |
| `gate0.monotonicity.C4_le_Kbar_2` | C4 = 2.068510089292281 | Kbar_2 = 2.0 | **+0.06851008929228097** | C4 <= Kbar_2 (verified co-homomorphism) |
| `gate0.monotonicity.P6_le_Kbar_3` | P6 = 3.373720863910995 | Kbar_3 = 3.0 | **+0.3737208639109948** | P6 <= Kbar_3 (verified co-homomorphism) |
| `gate0.monotonicity.P6_le_C7` | P6 = 3.373720863910995 | C7 = 3.278602262107158 | **+0.0951186018038368** | P6 <= C7 (verified co-homomorphism) |

Gate v7 adds exactly these four verified small-graph co-homomorphisms
`P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`.

## Full v7 pass/fail list (42 checks: 38 PASS, 4 FAIL)

PASS (38): `metadata.candidate_id`, `metadata.claim`, `metadata.definitions`,
`metadata.source`, `metadata.closest_buckets`, `metadata.why_not_closed`,
`metadata.prior_art_queries`, `metadata.species`, `metadata.script_path_contained`,
`metadata.script`, `runtime.exited_zero`, `runtime.within_60_seconds`,
`output.json`, `output.species`, `output.candidate_id`, `output.values_present`,
`output.values_finite`, `gate0.known_lower_bound.C5_sq`,
`gate0.known_lower_bound.C7`, `gate0.known_lower_bound.C7_sq`,
`gate0.known_lower_bound.C7_x_Cbar7`, `gate0.known_lower_bound.P3`,
`gate0.known_lower_bound.C4`, `gate0.known_lower_bound.P6`,
`gate0.known_lower_bound.C9`, `gate0.known_lower_bound.Pet`,
`gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C5_le_C7`,
`gate1.validity.Kbar_2`, `gate1.validity.Kbar_3`, `gate1.validity.Kbar_4`,
`gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`,
`gate1.submultiplicative.C7_x_Cbar7`, `gate2.C5`, `gate3.C7_below_vartheta`,
`gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7`.

FAIL (4): `gate0.monotonicity.P3_le_Kbar_2`,
`gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`,
`gate0.monotonicity.P6_le_C7`.

The same list with pass/fail flags is in `output.json`
(`v7_gate.full_pass_fail_list`, `full_check_table`) and in
`v7_gate_result.json`.

## v6 → v7 comparison

- Stored Round-1 `gate_result.json`: `gate_version = "2026-12-20-v6"`,
  `passed: true`, 38 checks, `failed_checks: []`.
- Fresh v7 run: `gate_version = "2026-12-20-v7"`, `passed: false`, 42 checks,
  4 failed.
- `new_checks_in_v7` = the four `gate0.monotonicity.*` checks above;
  `removed_checks_in_v7 = []`; all four new checks fail;
  every v6 check still passes (`checks_flipped_pass_to_fail = []`).

So the refutation is entirely due to the new gate-v7 co-homomorphism
monotonicity checks: the P2-W04 weighted corner
`C(G)=D_{w(G)}QSTAB(G)^∘ ∩ STAB(G)^∘` with
`w_v=c4(v)^3·c5(v)^(-2.23)` is numerically multiplicative on the gate products
but is not co-homomorphism monotone on the minimal poset.

## Files

- `script.py` — reproduces copy → fresh evaluator → v7 verifier → v6-v7 diff;
  prints the full JSON report (captured as `output.json`).
- `output.json` — exact captured report of `script.py` (values, failed checks,
  excesses, full pass/fail list, v6 comparison, hashes).
- `v7_gate_result.json` — frozen output of `checks/verify_candidate.py` (v7).
- `candidate_copy/manifest.json`, `candidate_copy/evaluate.py`,
  `candidate_copy/output.json` — verbatim copy of the Round-1 manifest and
  evaluator plus fresh evaluator stdout; Round-1 originals untouched.
- `submission.json`, `README.md`.

## Falsifier

Re-run `checks/verify_candidate.py` (v7) on `candidate_copy/manifest.json`:
`passed: true`, or evaluator values satisfying `P3<=Kbar_2`, `C4<=Kbar_2`,
`P6<=Kbar_3`, `P6<=C7` simultaneously, would refute this refutation. One would
also have to show the four co-homomorphisms are invalid in Vrana's
co-homomorphism order (`T <= G` iff `hom(bar T -> bar G)`).

## Hygiene

All commands ran with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error`; no `__pycache__`, no binaries, no git operations, no
writes outside `runs/round2/refutation_audit/contrib/p3-w07/`; Round-1
artifacts were read-only and are unchanged. `closed_bucket_check`: audit only,
not a new candidate; closest buckets `[1, 3, 10, 16, 24]` are those of the
refuted P2-W04 corner, and no closed-bucket mechanism is proposed.
