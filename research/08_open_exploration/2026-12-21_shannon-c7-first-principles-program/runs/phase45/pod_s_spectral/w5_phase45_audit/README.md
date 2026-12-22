# w5_phase45_audit — Phase 45 local order/mutation/shear audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-204** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase45/pod_s_spectral/w5_phase45_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** New n12 baseline recorded; no Phase45 worker outputs at audit time.

## Phase44 new n12 baseline (independently verified in Phase44 w5)
K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]: rank4,nonzero2400,hitting bad0,D149,Z3.2418318034649185,Ea3.84309280552469,target2.263053643645233,Cfull.111023022266802,RJ−.00323473552371434,R2=.04042893361482491,Rφ=.6619989804046229,Rfull−.06503595227842762,H−L12=1.1761385414818104. Targets for any improvement: R2 strictly below .04042893361482491; Rphi strictly below .573899143626; or R2/Rφ≤0.

## Pending
No Phase45 w1/w2/w4 local order/mutation/shear candidates/permutations/sign checks or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEW w2 n12 record independently verified
K12 = [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]] (Phase44 K12, swap coords3↔4, edit [3,6]=5).
- Independent checks: **rank4; all2400 nonzero K hitting bad0; direct3^12 D enumeration D171; Z3.241831803464918; clean p36.stats recompute** matches w2/lead: **R2=.013283064285296131,Rphi=.638258822395037,RJ=-.05982171105844625,Rfull=-.20070418698672698**; Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438,H−L12=1.1761385414818104.
- **R2 .0132830642853 < Phase44 .04042893361482491 and < semigroup2a .0439108644508406**, NEW record among audited n12 points; **still ABOVE n9 R2 .006290758767**. Rphi .6382588224 > known n12 best .573899143626 (not lower). R2/Rphi remain positive; no≤0; RJ/Rfull negative allowed.
- w4 permutation best R2 .0193907911701241 (swap coords3↔4), best Rphi .5970109562787651 (R2 .164495309): semi-audited, above new R2 record; Rphi .597>known best .573899. w1 pending.
- Semi-audit caveat: new record independently verified; other w4/permutation values from summaries; no full recompute all candidates; no finite-only Θ claim.

## w1 order-opt outputs now audited
- All66 single swaps on Phase44 D149: best [3,4] R2=.019390791170123656,Rφ=.6470151951342253,RJ−.0209309321667,Rfull invariant−.065035952278 (matches w2 first drop).
- Random120 none beat; greedy swap hillclimb5 starts/141s no improve R2/RJ beyond swap[3,4].
- Best Rφ order [0,1,2,5,6,4,3,7,8,9,10,11]: Rφ=.5970109562787642,R2=.164495308787,RJ=.111944386256; still > known n12 Rφ min .573899143626.
- All12 coordinate sign flips+global negation invariant maxdiff0.0. w1 did NOT run entry edits; new w2 record R2=.0132830642853,D171 remains lowest audited R2; w4/w1 order candidates above it. Semi-audit other values; no R2/Rφ≤0.
