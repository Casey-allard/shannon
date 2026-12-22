# c7-pod-e — Phase 36 lead (n21 7D hitting-plane search: R2/Rphi positive, no drop below n9; min R2 .050201623218, min Rphi 1.011856245252)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-176` · **Phase:** 36 (goal round 35). Roster unchanged 6. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-176; created phase-36 dir + `PHASE36_BRIEF.md`; reactivated same five workers for n21 7D hitting K search via MITM D-trie.
2. w2 scanned 18 n21 planes (9 bases+9 triangular shears): no R2/Rphi≤0, no drop below n9 R2 .006290758767/global n9 Rphi min .429682791149. Min n21 R2 .050201623218 at n9_n6R2min2 D4719 (Rphi1.171275675,RJ−.015467806,Rfull.099518007); min n21 Rphi1.011856245252 at n9rphi2_line D5043 (R2.604154186); min RJ−.06161881; min Rfull−.987104745.
3. w1 MITM split10+11 direct sums docs present: n12best+n9best D4719 R2 .050201623217949/Rphi1.171275675178976 matches min; n9best²+L3 .093832728623/1.185353812532; K*³+L3 .173492535014/1.137074398372; K6³+L3 .652011630167/1.138950814632; n12star+n9best .067784974717/1.172820731735; additive≤4.2e−13; all n21 hit823542 words.
4. w3 PG(6,7)137257 points/823542 vectors; 42 affine hyperplanes; |K⊥|7^14; H−L2.058242447592; direct sums positive; w5 flags w3 n12K*K*+n9best label actual .067784975 (w3 .050201623 belongs n9+2n6R2min); direct min R2 .050201623 remains. w4 6 direct sums partial (shears/order/random not completed). w5 PTC PASS3/3 docs present, independently confirms direct min incl n9best+2*n6bestR2 rows offsets9,15, audits w2/w3/w4; all w1–w5 docs present.
5. Synthesized PHASE36_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase36_summary.json.

## Outcome

- **No n21 R2/Rphi≤0; no drop below n9; min n21 R2 .050201623218 (≈8×n9), min Rphi1.011856245252; dimension not monotone; n9 lowest tested both. Coverage limited (18 planes+direct sums; full greedy F7^7 cover/shears not completed); no all-n proof; no counterexample. No invalid support-E L; no unconditional Theta bound; corridor unchanged.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase36_summary.json`. Root: `PHASE36_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE36_BRIEF.md`.
