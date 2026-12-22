# w5_phase73_audit — Phase 73 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-276** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n21 D7317 baseline independently verified; no Phase73 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase73_baselines.json`, `outputs/phase73_baseline_D7317_verification.json`, `outputs/verify_phase73_audit.json` (valid JSON).

## Verified baseline
n21 D7317 K rows above; w5 full-kernel MITM: rank7,hitting823542 bad0,D7317,Z7.8321922181610715,Rφ .969450504132582,R2 .6109684990837616,RJ .4487924565637531,Rfull−.41908259929045055,Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934.

## Pending
No Phase73 w1/w2/w4 candidates or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT — NEW n21 ordered swap[4,5] record independently verified
Perm swap cols4↔5; ordered K rows in JSON. w5 full-kernel MITM: rank7,D7317,Z7.8321922181610715,Rφ=.9689125033620156(w1 .3622359,w2 .3626755 rounding),R2=.6110452716245955,RJ=.4487823898011385,Rfull−.41908259929045055,Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934; hitting all823542 bad0 by column-perm invariance. Beats baseline .9694505041325705 by .000538000770555 — genuine new record; positive, still>n9 .429682791149129; no Rφ≤0. w4 partial/w3 pending; semi-audit; no finite-only Θ claim.

## URGENT BETTER w1 best_order record independently verified
order [0,2,3,1,5,4,6..20],K=Kbase[:,order]; w5 full-kernel MITM rank7,D7317,Z7.8321922181610715,Rφ=.9677050396321647(w1 .967705039632162),R2=.6110491316828455,RJ=.4487898937186836,Rfull−.41908259929045055,Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934; beats baseline by.001745464500406 and swap45 .9689125033620156; new n21 record; still>n9 .429682791149129; positive no≤0. w4 partial/w3 pending; w1 docs to save; semi-audit; no finite-only Θ claim.

## w1 best_order docs SAVED/validated — final
w1 docs/outputs saved; full hitting K_ordered all823542 bad0; full-kernel split10+11 and11+10 both D7317,no factor slicing; hillclimb3 iters34.27s,no SA chains/partial states. w5 matches Rφ .9677050396321647,D7317,Z. No Rφ≤0; >n9; no finite-only Θ claim.
