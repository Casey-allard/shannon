# w5_phase29_audit — Phase 29 submission to lead `c7-pod-s` (FINAL RE-AUDIT)

**Worker:** `c7-s-w5` · **task-156** · **tree-6be26c8968d658d3**
**Status:** final re-audit complete; **pass:true, audit_complete:true**, early audit superseded; discrepancies empty. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase29_audit.py`, outputs `phase29_audit.json`, `phase29_audit.log`, `verify_phase29_audit.json`.

## Findings
- **Calibration/direct products (independently recomputed):** n6 leadK R2=.190253473026,Rφ=.328820050559; n6 K* R2=.030747107975,Rφ=.328194578473; n9 bestR2 R2=.006290758767,Rφ=.516431574789. H−L n12=8ln7−12lnθ=1.1761385414818104.
- leadK⊕leadK D169: R2=.380506946052,Rφ=.657640101119,RJ=.211297533799,Rfull=−.130694001636.
- **K*⊕K* D121:** base R2=.061494215950,Rφ=.656389156946,**RJ=−.040796239919**,Rfull=+.096342222157,C=.112885980272,target=2.085034771661.
- leadK⊕K* D143: R2=.221000581001,Rφ=.657014629032,RJ=.085250646940,Rfull=−.017175889740.
- n9 bestR2⊕line D117: R2=.087541969856,Rφ=.668922237743; n9 bestRphi⊕line D123: R2=.342702698740,Rφ=.582173454103.
- **w1 order minima verified (using w1 K* basis [0,2,3,1,1,0],[1,5,3,2,0,2]):** K*⊕K* order [6,9,7,0,8,3,4,5,2,11,10,1] gives **R2=.043910864451** (matches w1), RJ=.005354763912,Rφ=.654844100390,Rfull=.096342222157,D121,bad0; this is global lowest R2 across n12 results. K*⊕K* min Rφ order independently Rφ=.639585159641,R2=.192990484878,RJ=.077958298649. All w1 R2/Rφ values positive; RJ negative at K*⊕K* base; Rfull negative lead⊕lead/mixed.
- **w2:** 8725 sampled of 588245 possible; minima at u=0 split; no shear lowered below split; best R2=.087541969856,Rφ=.582173454092,RJ min=.034997508545. Independent witness checks: bestR2 rows D117,R2=.087541969856,Rφ=.668922237742,RJ=.060428640989,bad0; RJ witness D149,RJ=.034997508545,R2=.103283139438,Rφ=.682171337526,bad0. Sampling not exhaustive; no nonpositives.
- **w4:** 5559 tested,negative_count0; **best_Rφ K** given rows independently verified: **2400 nonzero,0 hitting bad,D141,Z3.241831803465,C=.111068502502,Ea=3.812281431596,target=2.244909977707,RJ=.272202479484,R2=.348599872351,Rφ=.573899143626,Rfull=−.047301849339**, matches w4 exactly; lowest Rφ all n12. w4 best searched R2=.0899069, above baseline .08754197 and K*⊕K* order-min .043910864; w4 omitted K*⊕K* so best_R2 not global min. No R2/Rφ≤0.
- **Global summary:** lowest R2=.043910864451 (K*⊕K* order-min); lowest Rφ=.573899143626 (w4 best Rφ); both positive. R_J can be negative; R_full can be negative. No nonpositive R2/Rφ candidate; search not exhaustive; float64 finite sums, hitting exact, no interval/rational exact cert; no finite-only Θ claim.
