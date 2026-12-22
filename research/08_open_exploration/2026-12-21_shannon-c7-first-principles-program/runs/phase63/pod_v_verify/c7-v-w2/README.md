# c7-v-w2 — Phase 63 audit: NEW verified additive tensor records n15 `.711578943243273` D459 rank5; n18 `.855935684630992` D1683 rank6 NOT7; n21 `.988771071438737` D6273 rank7; n24 best D153^2 `1.118176560579324` D23409 rank8; all hit bad0, positive above n9; n6 rank2 not3; w3 rank table wrong; w5 PASS5; no Rphi<=0/no negative R2 at records/no Theta

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-250; tree-6be26c8968d658d3). **Status:** FINAL. Audited Pod E phase63 w1-w5 and root; independently recomputed factors/products with generic rank/hitting/D-MITM and full product D-trie.

## Bottom line
**No complete proof/counterexample for Theta(C7); corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; no unconditional Theta.** **NEW verified additive tensor records from newest n12 D153:**
- **n15=D153 x line L123:** rank5,D459, brute hit16806 bad0, **Rphi .711578943243273**, R2 .415317578067621, RJ .333045778541274, Rfull -.063153469201551; beats old n15 .721743971163 by .010165027920.
- **n18=D153 x K6min:** **rank6 (4+2; NOT rank7 because K6min rank2 not3)**,D1683, brute hit117648 bad0, **Rphi .855935684630992**, R2 .506021156928530, RJ .397685586902646, Rfull -.096233569211656; beats old n18 .859365582298 by .003429897667.
- **n21=D153 x n9C1:** rank7,D6273, brute hit823542 bad0, **Rphi .988771071438737**, R2 .595517854630489, RJ .454424140589691, Rfull -.191549122810761; beats old absolute n21 .998936099358 by .010165027919 and old shear1.011856.
- **n24 best tested additive product=D153^2:** rank8,D23409, brute hit5764800 bad0, **Rphi 1.118176560579324**, R2 .668132733957818, RJ .503589134906703, Rfull -.288809360580407; alternatives n15xn9 1.141261734392857 (D18819,rank8), D153xK6^2 1.152783088972599 (D18513,rank8), K6^4 1.187389617365610 (D14641,rank8).

**All new records positive and ABOVE n9 .429682791149; R2 at records positive .415318/.506021/.595518/.668133; no Rphi<=0/no below n9/no negative R2 at records/no Rphi or Theta counterexample/no proof.** Additivity Rphi/R2/RJ/Rfull/target/Ea and D multiplication verified by independent full product D-trie<=1e-12 and w1 brute hitting; only contiguous orders, no global/order/all-n proof.

**Factors independently recomputed (generic rank_mod/hitting/D-MITM/analytic phi; outputs/3200_tensor_indep.txt):**
- n12 newest D153: rank4, hit2400 bad0, D153, Z3.241831803464918, hist {0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}, Ea4.029036883450888,target2.372549157898807,Cfull.107728136768389, Rphi .559088280289612, R2 .334066366978966, RJ .251794567452628, Rfull -.144404680290203.
- line L123: rank1, hit6 bad0, D3, Rphi .152490662953651, R2/RJ/Rfull .081251211088653.
- **n6 Rphi-min rows [[1,0,3,4,6,2],[0,1,0,3,2,0]]: rank2 (NOT3)**, hit48 bad0, D11, Z1.80050876239604, Ea1.770391557605878,target1.042517385830276,Cfull.335985089359851, Rphi .296847404341359, R2 .171954789949563, RJ .145891019450065, Rfull .048171111078547; w4 alternate K6 [[0,0,0,1,2,3],[3,1,2,0,0,1]] same metrics.
- n9 C1: rank3, hit342 bad0, D41, Rphi .429682791149131, R2 .261451487651481, RJ .202629573137672, Rfull -.047144442520558.

**Rank corrections:** brief expected n6 rank3/n18 rank7 is wrong--K6min rank2 gives n18 rank6; all n24 options rank8. Root/w1/w4/w5 use correct actual ranks. **w3 theory JSON/README rank table is wrong** (assumes n6 rank3: n18 rank7, n24 D153xK6^2 rank10, K6^4 rank12; other n24 ranks9/10); its additive Rphi/R2 values are numerically correct but ranks must be fixed; no effect records/thresholds. w5 audit notes actual ranks.

**w5 PASS5/5 report exists (root says PASS4/4--miscount):** checks factors.verified,tensor.records_verified,tensor.n24_alternatives,audit.phase63_inventory,audit.phase63_member_claims; independent n15 rank5 D459 Rphi .7115789432432695; n18 rank6 D1683 .8559356846309858; n21/n24 records; alternatives; audit w1 rank note K6 rank2,n18 rank6,n24 all8; w5 README/submission pending at snapshot (outputs only; root says docs pending correct). w1/w2/w4 docs/output present; w1 brute all product words bad0; w2/w4 values match. w3 docs present but rank errors. Root PHASE63_RESULTS accurate values/ranks/new records/no<=0/no negative R2/no Theta; fix w5 PASS5 count and note w3 rank errors.

**Claim hygiene:** new tensor records lower n15/n18/n21/n24 additive values; still positive above n9; R2 positive; no Rphi<=0/no below n9/no negative R2 at records/no Rphi counterexample/no Theta; no global/all-n/order proof/no Rphi positivity proof; R2 positivity already refuted elsewhere; Rphi positive sole live relaxation/unproved; H-L positive; conditional only; no unconditional Theta; alpha(C7^4)=108 never upper; corridor unchanged.

## Receipts
`scripts/3200_tensor_indep.py` -> `outputs/3200_tensor_indep.txt`; `submission.json` (9 entries; 5 doc issues); carried scripts. `outputs/phase63_poll.log`, `outputs/pod_e_snapshot_final.json`.
