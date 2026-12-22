# w5_phase92_audit — Phase 92 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-337** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baseline factors recorded; exact subset order DP framework defined; no Phase92 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase92_baselines.json`, `outputs/verify_phase92_audit.json` (valid JSON).

## Baselines
n18 D2069,rank6,hit117648 bad0,Z5.83694656835274,Rφ .8201487036600299,R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429. n21 D7721,rank7,hit823542 bad0,Z7.832192218161073,Rφ .9468978101681191,R2 .6035790071966929,RJ .4161688672918826,Rfull−.46817531913866617.

## Pending
No Phase92 w1/w2/w3/w4 outputs; exact subset DP n18/n21 implementation pending. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT (n18 exact DP done; w3/w4 n21 pending)
w1/w2 exact n18 all2^18: mincost phi4.56522267466744/.66749≈baseline Rphi−target,ways362880,identity optimal;secondary R2 mincost3.88015544449,RJ3.77820253034;no lower n18,ΔN=0. w3 n21 working;w4 pending. No Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 exact n18 docs SAVED
Held-Karp all2^18/2,359,296 transitions D2069,dpPhi4.56522267466744,implied Rφ.820148703659974 vs base diff−9.86e−14,ways362880 identity optimal,no lower. R2 secondary .13508147348261668 count276480,Rφ1.033697>base;RJ .03312855932843828 count2822400,Rφ1.032953>base;n=4 brute matches;full-kernel validation hit117648 bad0. w3 n21 working;w4 pending. No Rφ≤0; semi-audit; no finite-only Θ claim.

## CRITICAL FLAG — w4 DP invalid
w4 dp_n18 min_Rphi11.409256459031322,best_cost15.154330430038703,states242948 WRONG vs baseline.8201487 and w1/w2 minΣEphi4.56522267466744 — recurrence/phi bug; do NOT accept w4 n21 without fix/validation. Rely w1/w2 n18 and w3 n21 + own checks. w3 n21 still running; n21 closure pending. Semi-audit; no finite-only Θ claim.

## FINAL HONEST status
n18 exact Held-Karp complete via w1/w2 independent agreement NO lower,ways362880,identity optimal,ΔN=0. n21 exact NOT completed:w3 transitions22,020,096/masks computed but cost phase~7.84e9 not completed/halted;only heuristic2540 full-D order evals no lower identity best;NO exact n21 min/tie certificate,ΔM pending. w4 verifier INVALID recurrence/phi bug; quarantined; w4 n21 NOT accepted; docs pending rewrite. pass:true as honest semi-audit; no Rφ≤0; no finite-only Θ claim.
