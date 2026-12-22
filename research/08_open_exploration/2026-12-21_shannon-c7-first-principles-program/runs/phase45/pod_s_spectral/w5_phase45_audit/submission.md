# w5_phase45_audit — Phase 45 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-204** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Phase44 new n12 baseline recorded; no Phase45 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase45_baselines.json`, `outputs/verify_phase45_audit.json` (valid JSON).

## Baseline
K12 (K9=n9bestgap,s=[4,2,2]) independently verified Phase44: rank4,2400 nonzero,hitting bad0,D149,Z3.2418318034649185,Ea3.84309280552469,target2.263053643645233,Cfull.111023022266802,RJ−.00323473552371434,R2=.04042893361482491,Rφ=.6619989804046229,Rfull−.06503595227842762,H−L12=1.1761385414818104. Targets: R2<.04042893361482491 or Rφ<.573899143626 or ≤0.

## Pending
No Phase45 w1/w2/w4 local candidates/permutations/sign checks or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEW w2 n12 record independently verified
K12 rows [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]] (swap coords3↔4 then edit[3,6]=5).
Independent: rank4; all2400 nonzero hitting bad0; direct D enumeration D171,Z3.241831803464918; clean recompute **R2=.013283064285296131,Rphi=.638258822395037,RJ=-.05982171105844625,Rfull=-.20070418698672698**; Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438. **R2 below Phase44 .04042893361482491 and semigroup2a .0439108644508406, but still above n9 .006290758767.** Rphi .6382588224 > known best .573899143626; no R2/Rphi≤0. w4 swap best R2 .01939079117 and Rphi best .597010956279 (R2 .164495309) semi-audited, above new record/known Rphi best. w1 pending; no finite-only Θ claim.

## w1 order-opt outputs now audited
All66 swaps on Phase44 D149: best[3,4] R2=.019390791170123656,Rφ=.6470151951342253,RJ−.0209309321667,Rfull invariant−.065035952278; matches w2 first drop. Random120/greedy5starts no better R2/RJ. Best Rφ=.5970109562787642 at order[0,1,2,5,6,4,3,7,8,9,10,11],R2=.164495308787,RJ=.111944386256 > known Rφ best .573899. Sign flips invariant0. w1 did not run entry edits; new w2 record remains lowest audited R2; order candidates above it. No R2/Rφ≤0; no finite-only Θ claim.
