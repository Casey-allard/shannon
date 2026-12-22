# w5_phase91_audit — Phase 91 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-334** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Prior factors recorded; independent old-vs-refreshed additive DP recomputed; no Phase91 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase91_dp_recomputation.json`, `outputs/phase91_expected.json`, `outputs/verify_phase91_audit.json` (valid JSON).

## DP recomputation findings
n57 expected2.581280576387 unchanged old/new; n60 expected2.713944323996 unchanged old/new — not improvements (newly recorded only if absent earlier). n69/90/111/132 n27-driven improvements .004631223633 (n27new=1.2391139908767414); n72/93/114 improvements .009106814717 are C9new+N21^k not n27-driven. Expected D/rank/Z in JSON. n27new D97243 rank9 Rφ1.2391139908767414 matches Phase90.

## Pending
No Phase91 w1/w2/w3/w4 candidates; explicit witnesses/EC concat pending. Pass false; no finite-only Θ claim.

## FINAL SEMI-AUDIT current
w2 n57 real Rφ2.581280576379166,rank19,D33562592483,Z266.84235999603777,newly recorded additive min NOT improvement;no explicit prior n57 min. w3 n60 real Rφ2.7139443239962673,rank20,D123341037029,Z358.0571846876637,gap.985778,per.045232,margin2.557067,Iq59.383294,ratio21.880808;newly recorded NOT improvement. w4 real DP: n27-driven periodic n69,90,111,132,153,174,195,216,237; C9-driven periodic n30,51,72,93,114,135,156,177,198,219;dp table3..240;w5 independent DP agrees. w1 heavy factor audit outputs present/running/docs pending flagged. Semi-audit; no finite-only Θ claim.

## FINAL data update
w4 docs saved n57 Rφ2.581280576387225,D33562592483,rank19,Z266.84235999603777,n60 Rφ2.713944323996268,D123341037029,rank20,Z358.0571846876637 identical noC DP => newly recorded NOT improvements; prior absent. n27-driven periodic real n69 Rφ3.132909611212979,D5797028740363,rank23,Z865.0580491467899;n90 Rφ4.079807421381099,D44758858904342723,rank30,Z6775.300920785088;k2..10 values through10.708092092557932;impr.004631223632736. Distinct C9-driven n30,51,72..219 impr.009106814717144 not n27-driven. w1 factors/candidates real;w1/w2/w3 READMEs being saved flagged;w4 docs saved. Semi-audit; no finite-only Θ claim.

## FINAL data update
w4 docs saved n57 Rφ2.581280576387225,D33562592483,rank19,Z266.84235999603777,n60 Rφ2.713944323996268,D123341037029,rank20,Z358.0571846876637 identical noC DP => newly recorded NOT improvements; prior absent. n27-driven periodic real n69 Rφ3.132909611212979,D5797028740363,rank23,Z865.0580491467899;n90 Rφ4.079807421381099,D44758858904342723,rank30,Z6775.300920785088;k2..10 values through10.708092092557932;impr.004631223632736. Distinct C9-driven n30,51,72..219 impr.009106814717144 not n27-driven. w1 factors/candidates real;w1/w2/w3 READMEs being saved flagged;w4 docs saved. Semi-audit; no finite-only Θ claim.

## w1 docs SAVED — direct n27new full D verification
Factors full-kernel hit0; n27new direct D97243,rank9,piv[0,1,2,3,5,9,18,20,22],bad_nonzero0,Rφ1.2391139908766657 vs adv−7.35e−14,R2 .6637649222972835,RJ .4587596797908402,Rfull−.49065779007062194,Cfull.006432401750847485,Z14.101930717569086. Support n60 candidate matches current not new;n57 candidate n30+n27=2.604977 worse;n30/n48/n33 rounding. w4/w1 docs saved;w2/w3 READMEs pending flagged. Semi-audit; no Rφ≤0; no finite-only Θ claim.
