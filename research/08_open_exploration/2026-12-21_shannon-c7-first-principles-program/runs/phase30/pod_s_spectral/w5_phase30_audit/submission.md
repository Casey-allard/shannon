# w5_phase30_audit — Phase 30 submission to lead `c7-pod-s` (FINAL RE-AUDIT)

**Worker:** `c7-s-w5` · **task-159** · **tree-6be26c8968d658d3**
**Status:** final re-audit complete; **pass:true, audit_complete:true**, early audit superseded; discrepancies empty. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase30_audit.py`, outputs `phase30_audit.json`, `phase30_audit.log`, `verify_phase30_audit.json`.

## Findings
- **Baseline K9 verified:** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], rank3,|K|343,342 nonzero,0 hitting fails,D39; Ea=2.801243955546,target=1.649547815037,C=.1915275531742883; **R_J=−.02082257009973043,R2=.006290758767102833,R_phi=.5164315747890063,R_full=.003175784868794329,H−L=.8821039061113574**.
- **w1 exact permutation DP:** baseline global min R2=.006290758767; min Rphi=.464045191372 at perm [6,1,0,2,3,4,5,7,8]. Independently reordered and recomputed: K343,bad0,D39,**R_J=.169364808792,R2=.261294197358,R_phi=.464045191372**,R_full=.0031757848688; matches. min RJ=−.020822570100; max RJ=.437852308674; 512 sign flips invariant (w1). w5 did not rerun full362880 DP; coverage is w1 subset-DP claim.
- **w2:** 162 single edits (41 hitting), best R2 baseline .006290758767; best single Rphi .477095115040; R2 hillclimb steps0/evals5184/best baseline; 300 multiedits no improvement; Rphi hill rows [[0,0,0,0,0,0,3,6,2],[4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]] independently verified K343,bad0,D43,R_J=.126981557527,R2=.213198690232,R_phi=.4728402974266,R_full=−.124882544109; matches w2; above w1 perm-min and n9 min.
- **w4:** 13909 tested; best R2 baseline .006290758767; negative_R2_count0; lower_than_baseline_R2_count0; best Rphi rows [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] independently verified K343,bad0,D41,R_J=.202629573138,R2=.261451487651,**R_phi=.429682791149**,R_full=−.047144442521; matches w4 and same as Phase28 best Rphi. No R2 below baseline or nonpositive R2/Rphi.
- **w3:** baseline checks match; 200 random orders best R2 .12357>baseline; consistent.
- **Conclusion:** baseline R2=.006290758767 lowest across w1 exact permutation DP,w2 edits/hillclimb,w4 13909 search; lowest Rphi=.429682791149 (w4); w1 perm-min .464045191372; w2 .472840297426. R_J negative baseline; R_full negative in some best-Rphi/hill candidates but positive baseline .003175784869. All R2/Rphi positive across tested; no nonpositive candidate. Float64 finite sums/DP; no exact interval/rational cert; no finite-only Θ claim.
