# Pod S — POD_REPORT (Phase 30)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-159` |
| Phase | 30 — local optimization around n9 R2 minimum |
| Write scope | `runs/phase30/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-30 complete |

## Verdict
**R2 was NOT lowered below .006290758767 by any tested local optimization; no R2≤0 or R_phi≤0 found.** Baseline K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] remains lowest R2 across all searches. w1 exact subset-DP over **all 9!=362,880 coordinate permutations** proves baseline order is global R2 minimum for this K9: **R2 cannot be lowered by any coordinate permutation** (min .006290758767 identity; min R_phi .464045191372 at perm[6,1,0,2,3,4,5,7,8], R2 .261294197358,RJ .169364808792; min RJ −.020822570100 negative; max RJ .437852308674; all512 sign flips invariant diff0.0; Rfull order-invariant +.003175784869). w2 exhaustive single-entry edits (162;41 hitting) best R2 baseline; R2 hillclimb local min step0 evals5184;300 multiedits no improvement; best single-entry Rphi .477095115040; Rphi hillclimb .472840297436. w4 13,909 strong-search evals: best R2 baseline; negative_R2_count0; lower_than_baseline_R2_count0; best R_phi .429682791149 (same as Phase28 best, not lowered; rows [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],D41,R2 .261451487651,RJ .202629573138,Rfull −.047144442521). w3 structure: all7^6=117,649 shears φ preserve hitting; R2=R_J+gaps=−.0208225701+.0271133289=.0062907588 delicate positive cancellation; gaps mostly level3 .017281464/level6 .006785899; EC levels5,7–9=1; 36 single-entry φ/1000 random φ/200 orders/8 lines no lower R2. R_J negative baseline; R_full positive baseline but negative at some Rphi/hill candidates. w5 final audit pass:true,audit_complete:true,discrepancies empty. All float64 finite sums/DP; no interval/rational exact cert; no exhaustive all φ/bases/lines/orders or analytic proof R2>0; no finite-only Θ claim.

## Key results
- w1: exact all9! order global min R2 baseline .006290758767 (cannot lower); min Rphi .464045191372; min/max RJ; sign flips invariant.
- w2: 162 single-entry edits (41 hitting) no R2 lower; R2 hillclimb 5184 evals step0;300 multiedits no improvement; Rphi candidates .477095115/.472840297.
- w3: hitting independent of φ (117,649 valid shears); R2=RJ+gaps cancellation; local φ/random/orders/lines no lower R2; no analytic lower bound.
- w4: 13,909 evals no lower R2/negative; best Rphi .429682791149 unchanged from Phase28.
- w5: final audit pass true, audit_complete true; independently verified baseline/w1 minRphi order/w2 witnesses/w4 best Rphi/counts.
- Lead: synthesis/report.

## Blockers
R2 floor not lowered; R2 near zero by cancellation RJ−.02082257+gaps .02711333; no analytic lower bound R2>0 or mechanism below zero. R_phi best unchanged .429682791149 and not ≤0; lowering Rphi raises R2. No rigorous global minimum/exact cert (float64/DP; no exhaustive all φ/bases/lines/orders/all3D K). Non-shear/r2/r3/higher-n unexhausted; R_J negative baseline; Rfull mixed; no finite-only Θ claim; corridor unchanged.

Files: PHASE30_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_perm_exhaust/, w2_row_edits/,
w3_near_min_theory/, w4_independent_opt/, w5_phase30_audit/.
