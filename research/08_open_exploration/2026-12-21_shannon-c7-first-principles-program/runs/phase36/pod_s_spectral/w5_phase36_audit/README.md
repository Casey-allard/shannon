# w5_phase36_audit — Phase 36 n21 D-trie audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-177** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase36/pod_s_spectral/w5_phase36_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** n21 direct sum verified; no Phase36 w2/w4 outputs at audit time (only w1 script).

## Files
- `scripts/phase36_audit.py` — independent product-D trie n21; `outputs/phase36_audit.json`.
- `outputs/phase36_audit.log`, `outputs/verify_phase36_audit.json`.

## Certified n21 direct sum
n9 calibration D39,R2=.006290758767103721,Rφ=.5164315747890071,RJ=−.02082257009973154,Rfull=.003175784868794107. Line3 calibration D3,R2=.08125121108865302,Rφ=.1524906629536505,Ea=.7642479631112005.
**n9bestR2²⊕L3:** D=4563; Z=7.832192218161072; uniform K⊥7¹⁴ exact P21; Ea=6.3667358742026465,target=3.7491326770793356,C=.021563882767355307.
- **R2=.09383272862285219** (=2×.00629075876710372+.08125121108865302; diff−8.3e−15).
- **Rφ=1.1853538125316718** (=2×.5164315747890071+.1524906629536505; diff7.0e−15).
- RJ=.03960607088891921; Rfull=.0876027808262414; **H−L=14ln7−21lnθ=2.058242447593166.**
- Matches lead expected .093832728623/1.185353812532/D4563.

## Pending
Only w1 script present; no w2/w4 outputs. n12bestR2⊕n9bestR2 (.050201623218,D4719) and n15best⊕n6bestR2 expected additivity not yet independently rebuilt. Cannot audit hitting823542 nonzero, D sizes, uniform K⊥7¹⁴ P21 for search candidates, R2/Rφ/RJ/Rfull, drops below .006290758767 or negative minima. Pass false pending outputs. Float64 finite sums; direct product D exact; no interval/rational cert; no finite-only Θ claim.

## Re-audit (w1/w2/w3 present; w4 pending)
- **w1:** four n21 7D direct sums verified; AB n9bestR2²⊕L3 D4563 values match our independent result exactly. C n12bestR2⊕n9bestR2 D4719 R2=.050201623218,Rφ1.171275675179,RJ−.015467806188,Rfull.099518007026; D n15best⊕n6bestR2 same R2/Rφ/Rfull,RJ−.029714103487; E seven_lines D2187 R2=RJ=Rfull.568758477621,Rφ1.067434640676. Order scans 17 evals each: R2 unchanged; min Rφ AB1.115165026,C1.164610847,D1.171275675; no R2/Rφ≤0. Lead .250105203 one-line Rfull confusion resolved: one line gives Rfull .087602781 matching ours.
- **w2:** five shear keys; best R2 values all ≥.093832729 (n9best² key; others .1213–.4648); best Rφ overall1.053952246>0; no R2/Rφ≤0 or drop below n9 .006290759 reported. All shears hitting; D4563–4797; numeric not independently all re-evaluated.
- **w3:** effective s∈F7^6 values (7^12 fibers); direct-sum/theory values match; no all-n proof.
- **w4:** only scripts present; no output JSON at audit time → w4 candidates/minima unaudited. Audit remains pass:false/audit_complete:false pending w4; no finite-only Θ claim.
