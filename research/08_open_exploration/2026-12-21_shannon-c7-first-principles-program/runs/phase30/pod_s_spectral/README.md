# Pod S — Phase 30 (`c7-pod-s`, task-159, tree-6be26c8968d658d3)

Focus: take n9 R2=.006290758767 shear and locally optimize row edits/shears/
coordinate permutations preserving hitting; try to lower R2 toward zero/below.
Report best candidates. No finite-only Θ claim.

Read: PHASE30_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_perm_exhaust/, w2_row_edits/,
w3_near_min_theory/, w4_independent_opt/, w5_phase30_audit/.

Headline: **R2 NOT lowered below .006290758767; no R2≤0 or R_phi≤0.** Baseline
K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
D39,Ea2.801243955546,target1.649547815037,Cfull .191527553174,RJ−.020822570100,
R2 .006290758767,Rphi .516431574789,Rfull+.003175784869,H−L9 .882103906111.
w1 exact all9!=362880 orders via512-subset DP: global min R2 baseline
(identity; cannot lower by any perm); min Rphi .464045191372 at
perm[6,1,0,2,3,4,5,7,8] (R2 .261294197358,RJ .169364808792); min RJ
−.020822570100 negative; all512 sign flips invariant. w2 exhaustive162
single-entry edits (41 hitting): best R2 baseline; R2 hillclimb step0 evals
5184;300 multiedits no improvement; Rphi hill best .472840297436; single
edit best Rphi .477095115040. w3 all117649 φ shears preserve hitting;
R2=RJ+gaps=−.0208225701+.0271133289=.0062907588; gaps mostly level3 .017281464/
level6 .006785899;36 single φ/1000 random φ/200 orders/8 lines no lower R2.
w4 13,909 evals: best R2 baseline, negative_R2_count0, lower-than-baseline
R2_count0; best Rphi .429682791149 same as Phase28 best (rows [[0,2,4,0,1,0,
6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],D41). w5 final pass true,
audit_complete true,discrepancies empty. Floats/DP only; no exhaustive all
φ/bases/lines/orders or exact global min/analytic R2>0 proof; R_J negative
baseline; Rfull mixed; no finite-only Θ claim; corridor unchanged.
