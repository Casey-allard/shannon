# w5_phase60_audit — Phase 60 hitting-subspace search audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-240** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase60/pod_s_spectral/w5_phase60_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known D141 baseline recorded; no Phase60 worker outputs at audit time.

## Known baseline D141
- D141, **Rφ=.5692533082091198**, R2=.341589235681, RJ=.017489409077, Rfull=−.047301849339; rank4, nonzero2400, hitting bad0.
- Known identity-order K12 rows [[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]]; identity order Rφ=.573899143626,R2=.348599872351.
- Record-order discrepancy flagged since Phase47: w1 final order [0,1,8,4,5,2,3,6,7,9,10,11] vs earlier lead order [0,1,8,4,5,3,6,7,2,9,10,11], same Rφ/R2. Full current rows/order to audit when Phase60 outputs present.
- Comparators n9 .429682791149129; n18 .8593655822778619; n21 prev best .9989360993582488; n15 .7217439711627707.

## Pending
No Phase60 w1/w2/w4 candidate hitting-subspace search outputs (rank4/all2400 hitting bad0, D, R2/Rφ/RJ/Rfull, symmetry/canonicalization/evolutionary validity, duplicates/neighborhood-only coverage) or w3 theory present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEW n12 Rφ record independently verified (w2 final witness)
- w2 final saved witness from `01_search.json` best_Rphi (anneal_mut; 11973 evals/distinct11973 sec52.4) **supersedes earlier lead interim .565031875670976**:
  K rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]].
- **Independent w5 checks:** rank4 over F7; all2400 nonzero K hitting bad0; direct3¹² D enumeration **D153**; Z3.241831803464918. Clean p36.stats recompute matches w2 to~7e−12: **Rφ=.5650165430524439,R2=.34329714899081676,RJ=.2573691867855956,Rfull=−.14757344989641386**, Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124672.
- New n12 Rφ record beats old .5692533082091198 by .00423676516; **still above n9 Rφ .429682791149129; Rφ>0, no Rφ≤0; R2 positive**. w2 reported .5650165430592486 vs w5 .5650165430524439 diff~6.8e−12 rounding.
- **w4:**452 tested/438 unique; best Rφ .5692533082091193 diff−4.4e−16 rounding noise, genuine_below_record false; new low positive R2 .0005645459703491618 at D171,Rφ .5987458024 (not Rφ target; not global R2 min due Phase46 negative). No Rφ≤0.
- w1 running/log only; w3 theory done qualitative. Semi-audit; no full search/evolutionary path recompute; no finite-only Θ claim.

## w1 evolutionary search completed (audited)
- 60,000 iterations/60,075 proposals/**29,986 valid evaluations/13,385 unique valid RREF states** in69.89s from7 seeds; RREF canonicalization, split D-builder, vectorized m≤3 stats, mutations (single/two-entry edits,col swaps/perms,crossover,row replacement); checkpoints every2000 iters.
- **Best remains known D141** Rφ=.5692533082091198,R2=.3415892356811647,RJ=.268343230513123,Rfull=−.047301849339272284; validation rank4,hitting all2400 nonzero bad0,direct D141,exact12! order DP min Rφ .5692533082091198 at identity order.
- **No new record/no Rφ≤0; top50 archive all D141 variants same Rφ — search stayed D141 basin.** w2 final anneal_mut witness .56501654305244 remains the new lower record; w1 did not reproduce it. Neighborhood/evolutionary coverage only, no completeness proof. Semi-audit; no finite-only Θ claim.
