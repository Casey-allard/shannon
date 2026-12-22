# w5_phase36_audit — Phase 36 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-177** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n21 direct sum verified; no Phase36 w2/w4 outputs at audit time (only w1 script).

## Deliverables
`README.md`, `submission.md`, `scripts/phase36_audit.py`, outputs `phase36_audit.json`, `phase36_audit.log`, `verify_phase36_audit.json`.

## Verified n21 direct sum
Independent product-D trie. n9bestR2 calibration D39 matches; line3 D3,R2=.08125121108865302,Rφ=.1524906629536505.
**n9bestR2²⊕L3:** D=4563; Z=7.832192218161072; uniform K⊥7¹⁴ exact P21; Ea=6.3667358742026465,target=3.7491326770793356,C=.021563882767355307.
- **R2=.09383272862285219** (=2×n9+.08125121108865302; diff−8.3e−15).
- **Rφ=1.1853538125316718** (diff7.0e−15); RJ=.03960607088891921; Rfull=.0876027808262414.
- **H−L=14ln7−21lnθ=2.058242447593166.** Matches expected .093832728623/1.185353812532/D4563.

## Pending
Only w1 script present; no w2/w4 outputs. n12bestR2⊕n9bestR2 (.050201623218,D4719),n15best⊕n6bestR2 and other direct sums expected additive not independently rebuilt. Cannot audit hitting823542 nonzero, D sizes/P21 membership for search candidates, R2/Rφ/RJ/Rfull, drops below .006290758767 or negative minima. Pass false pending outputs; float64 finite sums; no interval/rational cert; no finite-only Θ claim.

## Re-audit (w1/w2/w3 ready; w4 pending)
- **w1:** AB n9bestR2²⊕L3 D4563 matches our independent values. C n12bestR2⊕n9bestR2 D4719 R2=.050201623218,Rφ1.171275675179,RJ−.015467806188,Rfull.099518007026; D n15best⊕n6bestR2 same R2/Rφ/Rfull,RJ−.029714103487; seven_lines D2187 R2=RJ=Rfull.568758477621,Rφ1.067434640676. Order scans17 each: R2 unchanged; min Rφ AB1.115165026,C1.164610847,D1.171275675; all positive; sampled not exhaustive. One-line Rfull .087602781 matches ours; lead .250105203 would be3×line.
- **w2:**5 shear keys; bestR2 .093832729 (n9best²; others .1213–.4648); bestRφ1.053952246; no R2/Rφ≤0 or drop below n9 .006290759 reported; D4563–4797; numeric/search not independently fully re-evaluated.
- **w3:** theory effective s∈F7^6 (7^12 fibers); values match; no all-n proof.
- **w4:** only scripts; no output JSON at audit time → unaudited. Audit pass:false/audit_complete:false pending w4; no finite-only Θ claim.
