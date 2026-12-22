# w5_phase85_audit — Phase 85 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-316** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. CURRENT n15final baseline independently verified; no Phase85 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase85_baselines.json`, `outputs/phase85_baseline_n15_verification.json`, `outputs/verify_phase85_audit.json` (valid JSON).

## Verified baseline
n15final rank5,hitting16806 bad0,D563,Z4.349988393135243,Rφ .6874849560509886,R2 .42503544806341376,RJ .3079638415747703,Rfull−.2749749750577499,Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242. Propagation conditional: n30=n15² Rφ+2Δ; n36=n21⊕n15 Rφ−Δ.

## Pending
No Phase85 w1/w2/w3/w4 candidates present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT current
w2 complete docs no lower;secondary bestR2 .1769467/RJ .098211 at swap3↔13 Rφ.814279>base tradeoff;validated D563 rank5 hit16806bad0. w4 partial01 false best baseline rounding delta5.77e−15 artifact/genuine false;02 deepSA partial true baseline best;no lower;docs saving. w1 partial states total7862 proposals/rank_reject4518/rank5hitpass3344,no lower;docs asked. w3 JSON sign orbit16384,ties/random higher/replacements/shears worse;docs asked. No genuine Rφ<base/no Rφ≤0; no propagation; semi-audit; docs gaps flagged; no finite-only Θ claim.

## w4 COMPLETE both runs; w1/w3 docs gaps flagged
w4 run1 146 full evals2.0s,run2 deep completed partial:false604 full evals12.8s,identity baseline best Rφ .6874849560509926,genuine_below false/delta+5.77e−15 roundoff;no lower. w3 JSON base D563 sign orbit16384,margin .657284,Iq14.909977,ratio21.687714;ties/random higher/replacements/shears worse;docs being saved. w1 states saved main3846/b4016 proposals,no lower,docs missing/fallback. No genuine Rφ<base/no Rφ≤0;no propagation change; semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED — final confirmation
Order105 swaps tie,hillclimb iter0,3000 random/3000 permSA no lower;secondary bestR2 .17694674916724829,RJ .09821118504815374 at order swap3↔13 Rφ .814278686>base;40×250 SA both complete:main10040 props/rank_reject5745/rank5hitpass4295/D4295,b10040/5776/4264/4264;totals proposals20080,rank_reject11521,rank5/hitpass8559,Drebuilds8559;no IMPROVED;no lower/no Rφ≤0;full hit16806+MITM7+8/no D-slicing. All w1/w2/w3/w4 docs saved; semi-audit; no finite-only Θ claim.
