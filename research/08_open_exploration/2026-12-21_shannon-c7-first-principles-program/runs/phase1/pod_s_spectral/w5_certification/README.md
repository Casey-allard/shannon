# w5_certification — Phase 1 independent certification of `rho_2`, counterexample rechecks and Phase-0 anchors

**Worker:** `c7-s-w5` (Pod S) · **Phase 1** · **Write scope:** this directory only.
Phase-0 dir `runs/phase0/pod_s_spectral/w5_calibration/` was read-only input; its
`number_field.py`, `graphs.py`, `verify_candidate.py` were **copied** here (Phase-0 files
untouched).  No git, package installs, `__pycache__`, protected paths or other-pod writes.

## Contents

| Path | Purpose |
| :--- | :--- |
| `scripts/rho2_eval.py` | Independent second implementation of `rho_2` (affine sparse moment matrix formulation, primal+dual solves, residuals); builds exact rational certificates for C5, C7, C5². |
| `scripts/verify_exact_certificates.py` | Standalone (does not import `rho2_eval`) exact re-verifier of `outputs/exact_certificates.json`. |
| `scripts/verify_phase1.py` | Phase-1 verification helper: closure-candidate checks via copied `verify_candidate.py`, `rho_2` table validity, H2/H3 tolerance auditors, independent pair/counterexample recheck CLI. |
| `scripts/reproduce_findings.py` | Independent reproduction/certification of w1/w2/w3/lead findings (read-only inputs, our own evaluator). |
| `scripts/pushforward_product_check.py` | Exact indicator-moment checks of the H2 pushforward maps and of product-supermultiplicativity moments. |
| `scripts/anchors_check.py` | Re-verifies Phase-0 anchors (`theta`, `alpha(C7^n)`, C5 powers, G27) against Phase-0 w5 JSON. |
| `scripts/verify_candidate.py`, `graphs.py`, `number_field.py` | Copied Phase-0 helpers (unchanged). |
| `outputs/rho2_values.json` | Full numerical rho_2 table (small graphs, both solvers & dual residuals, level-1 C5², big attempts C5² level-2 and G27). |
| `outputs/exact_certificates.json` | Exact rational primal/dual certificates (full dual Y matrices, constraints, PSD flags, C5² theorem chain, K/Kbar proofs). |
| `outputs/exact_certificate_recheck.json` | Output of standalone exact re-verifier. |
| `outputs/certification.md` | Human-readable summary of all exact/numerical results. |
| `outputs/anchors_recheck.json` | Phase-0 anchor recheck + comparison (no discrepancies). |
| `outputs/reproduce_findings.json` | w1/w2/w3/lead reproduction, discrepancies, pushforward map checks. |
| `outputs/h2_violation_recheck.json` | Independent recheck of lead's flagged H2 n=6 pair. |
| `outputs/pushforward_product_check.json` | Exact pushforward and product-moment verification results. |
| `outputs/rho2_table_check.json` | `verify_phase1.py --rho2-table` result on our rho_2 table (all validity pass). |
| `outputs/verify_phase1_selftest.json` + logs | Self-test of verification helper. |
| `outputs/*.log` | Raw run logs. |

## Reproduction commands

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w5_certification
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

$PY -B -W error scripts/rho2_eval.py --big          # numeric rho_2 table + exact certs
$PY -B -W error scripts/verify_exact_certificates.py
$PY -B -W error scripts/anchors_check.py
$PY -B -W error scripts/verify_phase1.py --selftest --json-out outputs/verify_phase1_selftest.json
$PY -B -W error scripts/verify_phase1.py --rho2-table outputs/rho2_values.json --json-out outputs/rho2_table_check.json
$PY -B -W error scripts/reproduce_findings.py
$PY -B -W error scripts/pushforward_product_check.py
```

`rho2_eval.py --big` also re-runs the exact certificates (~6 s) and the small-graph
table; SCS on C5² level-2 took ~8.4 s, G27 level-2 ~8.4 s on this Mac.  (Without `--big`
the big attempts are absent; `outputs/rho2_values.json` was merged from the `--big` run.)

## Phase-1 verification helper usage

```bash
# Candidate closure / spectral-point table (same format as Phase 0):
$PY -B -W error scripts/verify_phase1.py --candidate candidate.json --json-out out.json

# rho_2 value table lower-bound audit rho_2(G) >= alpha(G), upper sanity <= theta:
$PY -B -W error scripts/verify_phase1.py --rho2-table rho2_values.json --json-out out.json

# Independent recheck of a reported H2 pair/counterexample:
# JSON: {"G_adj": [[...]], "H_adj": [[...]], "phi": [...], "tol": 1e-4}
$PY -B -W error scripts/verify_phase1.py --recheck pair.json --json-out out.json
```

`verify_phase1.py` exposes Python functions `check_rho2_table`, `check_candidate_closure`,
`check_monotonicity_table`, `check_submultiplicativity_table`, and `recheck_pair`.
It reports per-check pass/fail and tolerances explicitly; passing is necessary only.

## Key results (exact vs numerical labelled)

**Exact rational certificates (all verified in Q; see `outputs/certification.md`):**
- `rho_2(C5) = 2`: rational indicator moment matrix `{0,2}` + exact rational PSD dual
  `Y` (11×11, `Y00=2`, all dual constraints exact, LDL^T PSD).
- `rho_2(C7) = 3`: rational indicator moment matrix `{0,2,4}` + exact rational PSD dual
  `Y` (22×22, `Y00=3`).
- `rho_2(C5²) = 5`: rational 5-code indicator moment matrix + exact theorem chain
  `5 = α(C5²) ≤ rho_2(C5²) ≤ rho_1(C5²) = θ(C5²) = θ(C5)² = 5`.
- `rho_2(K_n) = 1`, `rho_2(K̄_n) = n` for all n≥1 (analytic proofs).
- The exact duals were found via a dihedral-symmetry orbit ansatz: constraints +
  complementary slackness `Y v_I=0` solved over Q by RREF; a small cvxpy interior-margin
  SDP only locates a rational point; the returned rational matrix is verified
  symbolically.  Free orbit values: C5 `[2, 3/2, 1]`; C7
  `[3/5,-1/5,1/5,3/5,1/4,-1/5,-1/5,1,0,1/4,1/4]`.

**Numerical values (two solvers; residuals in JSON; not claimed exact unless above):**
- `rho_2(C5)≈2.00000003/2.00000079`, `rho_2(C7)≈3.00000000/2.99999197`,
  `rho_2(C7bar)≈2.00000001/2.00000483` (CLARABEL/SCS means; C7bar ∈[2,2.109916]),
  `rho_2(P3)=2`, `C4=2`, `C6=3`, `P6=3` to solver tolerance.
- `rho_2(C5²)` level-2 SCS `5.0000001063` (basis 226, 1400 μ vars, eig −1.5e-8);
  level-1 both solvers `5.00000010/4.99999999` (basis 26, 225 vars).
- `rho_2(G27)` SCS `6.000000000003` (basis 244, 2043 μ vars, eig −3.9e-13);
  G27 gate `≤7` passes strongly.  (Not exact-certified; α(G27)=6, θ(G27)=9.)
- Solver tolerances: SCS errors up to ~6e-5 on K5/K̄5/C5/C7bar; use `tol ≥ 1e-4`
  for raw solver tables unless exact certificates apply.

**Phase-0 anchors recheck** (`anchors_recheck.json`): all matched Phase-0 w5 output with
no discrepancies: `θ(C5)=√5`, `θ(C7)=3.3176672073940954…` (cubic root in (3,4)),
`θ(C7bar)=2.109916264174742…<√5`; `α(C5^n)=2,5,10,25` (n=1..4; n=3 via exact slice DP
over 1411 independent sets of C5²); `α(C7)=3`, `α(C7²)=10` (exact B&B 3725 nodes),
`α(C7³)=33` cited from prior Lean certificate; G27 SRG exact, `α=6`, `rank_Q(I−A)=7`,
`θ=9` exact rational PSD.

**Findings reproduction / discrepancies** (`reproduce_findings.json`):
- w1 18 calibration cases recomputed: max |CLARABEL diff| `5.09e-8`.
- w1 H2 pushforward proof: maps independently checked (valid cohom, clique fibers); no
  gap found. w1 exhaustive n≤6: 208 graphs, 28,594 cohom pairs, 0 violations within 1e-4.
- **Lead H2 n=6 flagged violation `5:0 → 6:5` is a numerical artifact**: exact
  `α(G)=α(H)=5`, lead `rho_H=4.999949` is below exact α(H)=5; our independent
  CLARABEL=4.999962, SCS=5.000015 straddle 5.  Not a genuine H2 violation.
- **Lead `h2_n6` pair-count discrepancy**: lead tests only injective homomorphisms
  (`used[]` in `h2_small.py:86-118`), getting 13,556 pairs; w1 allows non-injective
  cohomomorphisms, getting 28,594 pairs. Coverage difference, not a contradiction.
- **w2 numerical underestimates**: C5² SCS `4.9999999159` is 8.4e-8 below exact α=5;
  C5×C7 SCS `6.9999972707` is 2.73e-6 below exact α(C5×C7)=7 (we recomputed α=7,
  309 B&B nodes); true rho_2(C5×C7)∈[7,7.418529402455…] (θ=√5·θ(C7)).
- w3 / lead C5² SCS values agree with exact 5 within solver tolerance.
- w2 02b C7² was not present when this check ran; no claim.

See `outputs/certification.md` for the full tables and caveats.
