# Pod S lead submission — Phase 30 (task-159)

- Claimed task-159; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase30/pod_s_spectral/.
- **R2 not lowered below .006290758767; no R2≤0 or R_phi≤0.** Baseline
  remains lowest R2 in all searches.
- w1 exact all9!=362880 coordinate order DP: global min R2 .006290758767
  baseline (cannot lower by permutation); min Rphi .464045191372 at
  perm[6,1,0,2,3,4,5,7,8]; min RJ −.020822570100; all512 sign flips invariant.
- w2 exhaustive162 single-entry edits (41 hitting) best R2 baseline; R2
  hillclimb step0 evals5184;300 multiedits no improvement; Rphi hill
  .472840297436, best single-edit Rphi .477095115040.
- w3 all117649 φ shears preserve hitting; R2=RJ+gaps=−.0208225701+
  .0271133289=.0062907588; gaps level3 .017281464/level6 .006785899; local φ/
  random/orders/lines no lower R2; no analytic lower bound.
- w4 13,909 strong-search evals: best R2 baseline, negative_R2_count0,
  lower-than-baseline0; best Rphi .429682791149 same as Phase28 best.
- w5 final audit pass true, audit_complete true, discrepancies empty.
- Floats/DP only; no exhaustive all φ/bases/lines/orders or exact global
  minimum/analytic R2>0 proof; R_J negative baseline; Rfull mixed; no
  finite-only Θ claim; corridor unchanged.
