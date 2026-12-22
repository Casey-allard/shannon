# w5_phase60_audit — Phase 60 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-240** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. D141 baseline recorded; no Phase60 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase60_baselines.json`, `outputs/verify_phase60_audit.json` (valid JSON).

## Baseline D141
D141 Rφ=.5692533082091198,R2=.341589235681,RJ=.017489409077,Rfull=−.047301849339,rank4,nonzero2400,hitting bad0. Known identity rows/order Rφ=.573899143626,R2=.348599872351. Record-order discrepancy flagged since Phase47 (w1 order vs earlier lead order, same values). Comparators n9 .429682791149129,n18 .8593655822778619,n21 .9989360993582488.

## Pending
No Phase60 w1/w2/w4 hitting-subspace candidates/full rows/symmetry/canonicalization/evolutionary validation/coverage or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEW n12 Rφ record independently verified
w2 final saved best_Rphi supersedes interim .565031875670976: K rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]. Independent: rank4;2400 nonzero hitting bad0;D153,Z3.241831803464918; **Rφ=.5650165430524439,R2=.34329714899081676,RJ=.2573691867855956,Rfull=−.14757344989641386** (matches w2~7e−12). New record beats .5692533082091198 by .00423676516; still>n9 .429682791149129; no Rφ≤0; R2 positive. w4 best .5692533082091193 diff−4.4e−16 rounding,genuine_below false; new low positive R2 .0005645459703491618 at D171,Rφ.5987458024 not target. w1 running/log only; w3 qualitative. Semi-audit; no finite-only Θ claim.

## w1 evolutionary search completed (audited)
60000 iter/60075 proposals/29986 valid evals/13385 unique RREF states,69.89s,7 seeds; best D141 .5692533082091198,R2 .3415892356811647,RJ .268343230513123,Rfull−.047301849339272284; validation rank4,hitting2400 bad0,D141,exact order DP same min. Top50 all D141 variants — stayed D141 basin, no new record/no Rφ≤0. w2 final .56501654305244 remains new record. Coverage partial/no completeness; semi-audit; no finite-only Θ claim.
