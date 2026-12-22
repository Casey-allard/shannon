# Pod S — PHASE 67 RESULTS (timeline solve-phase67, tree-6be26c8968d658d3)

**LATE ADDENDUM (supersedes statements below that n18 propagation was unverified / old n18 best):** w4 completed after first wrap and independently constructed n18=n15new(D451)⊕L3: rank6,hitting all117648 nonzero bad0,D1353,Z5.83694656835274, identity Rphi .8524979341702843,R2 .5069913582508887,RJ .4119616584106236,Rfull−.08102807569930182. **w4 then found a genuine further n18 ordered record by perm [1,2,0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17] on K18 identity: Rphi .8524971950493065 (w5 independent .8524971950492914 diff1.5e−14), R2 .5069829058406499 (w5 .5069829058406268 diff2.3e−14), RJ .41193354391894355, Rfull−.08102807569930359,D1353,rank6,hitting117648 bad0.** Ordered K18 rows: [[0,0,1,0,0,2,0,0,0,0,0,4,2,0,0,0,0,0],[1,0,0,0,0,0,3,5,6,2,0,0,0,1,0,0,0,0],[0,1,0,0,0,0,0,0,2,0,0,0,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]. **NEW n18 RECORD .8524971950493065 (w5 .8524971950492914) beats identity n18 .8524979341702665 by ~.000000739120975 and Phase66 n18 .8544368358573374 by .001939640808; still above n9 .429682791149; Rphi positive/no≤0. w5 independently verified ordered record rank6,hitting117648 bad0,D1353,Z5.83694656835274.** w4 also independently validated w1 n15 D451: Rphi .700007271216625,R2 .4257401471622262,RJ .3307104473219753,Rfull−.1622792867879559; local K15 single-entry450 tried217 hitting no improvement. w4 docs now present; w5 pass:true,audit_complete:true. **Best verified n15=.7000072712166161(w1)/.625(w4),D451; best verified n18=.8524971950493065(w4)/.8524971950492914(w5),D1353.** w2/w3 guidance remain on old D539/D1617 not updated for these latest records. No n18 further edits/DP beyond w4 order search300 random+700 swaps; no global proof.


**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase67/pod_s_spectral/`. **Status:** Phase-67 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** continue deep anneal/evolution from n15 D539 record and n18 D1617
record; order/edits; seek lower Rphi or ≤0.

# HEADLINE: NEW n15 Rphi RECORD .7000072712166161 (w1 raw .7000072712166232),
# D451, found by w1 deep anneal and independently verified by w5. Beats n15 D539
# .7019461729036869 by .00193890168707; beats Phase63 product .7115789432432673
# by .011571672027. Still above n9 .429682791149; Rphi positive/no Rphi≤0.
# PREDICTED n18=n15new(D451)⊕L3 additive .8524979341702665,D1353 (would beat
# Phase66 n18 .8544368358573374 by .00193890168707) — NOT independently
# product-verified in Phase67; prediction only. w2/w4 old-record searches no
# lower/new record.

**NEW n15 record K15 rows (RREF, identity order, w1 state b):**
```
[[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],
 [0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],
 [0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],
 [0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],
 [0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]]
```
**rank5; hitting all16806 nonzero bad0; D451**,Z4.349988393135243. **Rphi
.7000072712166161 (w1 validation/w5; w1 raw state b .7000072712166232 =+7.1e−15
rounding),R2 .4257401471622124 (w5 .4257401471622133),RJ .33071044732193844,
Rfull−.16227928678795545,Ea5.028424058018903,target2.9610508936797304,Cfull
.060884807185510065.** EC=[.539259186198878,.530346503864527,.5910128291583714,
.5924499963069113,.5427975433034474,.7499290835176246,.9123096576439594,
1,1,1,1,1,1,1,1]. Beats n15 D539 `.7019461729036869` by .00193890168707;
beats product n15 `.7115789432432673` by .011571672027; beats old D141⊗H3
`.7217439711627707`. R2 decreases .0034313155965 vs D539; target rises
+.001010555 vs D539; gap Rphi−R2 .2742671240544. Variant c independently found
same score region .7000072712166241 at chain2 step153,D451 (alternate K in
state_c/log). Still above n12 .559088/n9 .429682791149; Rphi positive/no≤0.

**PREDICTED n18 propagation (additive only; not independently constructed in
Phase67):** n15new(D451)⊕L3 gives Rphi .8524979341702665 (D1353,rank6,Z
5.83694656835274,R2 .5069913582508654,RJ .4119616584105908,Rfull
−.08102807569930287,Ea5.7926720211301035,target3.411087940685448,Cfull
.035790962378053015). If product valid, improves Phase66 n18
.8544368358573374 by .00193890168707. Needs independent product check; leave as
prediction only.

---

## 1. w1 deep n15 anneal (new record; complete checkpoint; docs/output present)
Continuation of multi-chain SA/evolution from n15 D539 and seeds. Partial runs
stopped/frozen at urgent checkpoint: main2/30 chains proposals4253,valid536,
unique536,best.701946172904 D539,50.65s; **variant b2/20 proposals4073,valid509,
unique512,best .700007271217 D451,47.45s (chain2 step18 raw .7000072712166232);
variant c2/20 proposals4073,valid531,unique529,best .700007271217 D451,47.82s
(chain2 step153 raw .7000072712166241).** Total proposals12399,valid1576,
per-run unique sum1577. States complete=false (stochastic partial, not global
proof). Validated `03_validate_deep_best.json`: rank5,hitting16806 bad0,
D_split7_8=451,Z4.349988393135243,Rphi .7000072712166161,R2
.4257401471622124,RJ .33071044732193844,Rfull−.16227928678795545,Ea
5.028424058018903,target2.9610508936797304,Cfull.060884807185510065,EC above.
Local order hillclimb on old D539 record: all105 single swaps+iterations found
identity already local optimum (`01_order_local_best.json`). n18 propagation
predicted as above (not verified). docs present.

## 2. w2 orders/edits old D539 and D1617 (complete; docs/output present)
No lower Rphi in searches on old records. n15 D539 baseline .7019461728973959,
R2.42917146275873774,RJ.3182126942523338,Rfull−.1876798872364409,Ea
5.026707944855289,target2.9600403388104226,Cfull.06251426854509566. n18 D1617
baseline .854436835850136,R2.5104226738474202,RJ.3994639053409945,Rfull
−.1064286761477891,Ea5.790955907966492,target3.4100773858161415,Cfull
.03674883664773286. **Orders:** n15 2359 unique evals(105 swaps+500 random+1800
anneal+8 assumed12+3 block perms);best Rphi identity .7019461728973959;assumed
12+3 block perms all worse (n15new is not block product);bestR2 order
.24686381990151673 perm[0,3,4,7,10,6,14,13,8,9,1,12,11,5,2],Rphi
.79267109273 tradeoff. n18 903 unique evals(153 swaps+150 random full18+600
anneal+8 interleavings);bestRphi identity .854436835850136;bestR2 order
.27637850165527533 perm[0,1,4,12,7,17,3,8,6,10,15,14,13,16,2,11,5,9],Rphi
.97300308517;product interleaving invariant8.88e−16. **Edits/twists:** n15
single entries450 rank5,199 hitting via MITM,best tied baseline([0,3,4,4]),no
improve. n18 single-entry sample36 tried36 rank6,18 hitting via MITM D18,best
tied baseline([2,2,6]),not exhaustive648 entries. n18 upper twists20 random
Φ∈F7^{5×3} best .9803093166766299(D2111) worse;lower-left line-row shear5
random t∈F7^15 best .9098158562947383(D2065) worse. No Rphi≤0. **w2 did not
independently validate w1's new D451 candidate (K not provided before wrap);
w5 did.** docs present.

## 3. w3 structure/guidance (prepared on old D539/D1617; docs/output present)
n15 D539 rank5,RREF pivots[0,1,2,4,5]=I5,free cols[3]+6..14,50 open-cell
degrees;rankA9=5,rankB6=4,MI4ln7;hitting16806 bad0,Z4.349988393; gap.272774710;
b* margin.571280044;Iq15.028887974890,ratio21.410314. n18 D1617 rank6,first15=5,
last3=1,MI0 product,hitting117648 bad0;gap.344014162;b* margin.723765170;Iq
~18.176636591,ratio~21.273;per-symbol.047468713. GL5 row invariance;RREF;
column sign flips group2^15=32768 preserve hitting/D/Rphi fixed order;sign orbit
16384,stabilizer2;column scaling only±1. Coordinate perms preserve hitting/D/
target/Rfull,Rphi order-dependent. **Local n15 single-entry probe on old D539:60
random free-col edits,33/60 valid;2 tie baseline;31 worse Rphi .713473–1.00065;
none lower; min R2 .371227735 at Rphi.758796070 tradeoff.** Guidance:multi-entry/
anneal/uphill paths,pivot/orbit changes,nonproduct n18 twists;immediate single-
entry alone low chance;no theorem forbids lower. **Note: w3 guidance was computed
on old D539 and was not updated for w1's new D451 record.** Rphi≥R2 strict gaps;
no Rphi≤0/all-n;docs present.

## 4. w4 independent evolution/order (partial; outputs present, fallback docs)
w4 independent n15 evolution from old D539: **840 evals,840 valid hitting,819
unique subspaces/orders,wall42.94s.** best baseline D539 .7019461729036891
(delta+2.22e−15 vs .7019461729036869 rounding);bestR2 .08314507244968006 at
D513,Rphi.777380054884 (not lower Rphi);below_baseline false,Rphi≤0 false.
n18 order search **2500 evals,42.17s**,best Rphi identity .8544368358573604
(delta+2.3e−14 rounding),genuine_below_baseline false,rank6,hittingbad0. w4 did
not validate w1 new D451 record; w5 independently verified it. No README/
submission authored by w4; fallback docs from outputs. No lower/no≤0.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: w1 improved n15 candidate
independently verified via MITM from K rows: **rank5,hitting all16806 nonzero
bad0,D451,Z4.349988393135242,Rphi .7000072712166161 (w1 raw .7000072712166232
diff~1e−14),R2 .4257401471622133,RJ .33071044732192956,Rfull
−.1622792867879559,Ea5.028424058018903,target2.9610508936797304,Cfull
.060884807185510106.** Beats D539 .7019461729036869 by .00193890168707;still
above n9 Rphi .429682791149129;Rphi positive/no≤0. w5 notes predicted n18
propagation .8524979341702737,R2 .506991358250876,D1353,rank6 if additive;NOT
independently product-verified at urgent step (prediction only). w2/w4/w3
outputs present but not fully audited at urgent step; no other lower candidate
reported. Search state stochastic partial,not global proof. w1/w2/w3 docs
present;w4 fallback. **Open:** new n15 record .7000072712166161,D451 verified
w1,w5;predicted n18 .8524979341702665,D1353 NOT independent product verified;
old n18 .8544368358573374 holds as best verified n18; w2/w4 order/edit searches
on old records no lower;w1 states incomplete/stochastic;w3 guidance pre-new
record;no n18 local edits verified;no better additive independently verified;
global min not proven;Rphi positivity/all-n proof absent;float64 only;no
exact/interval cert;no finite-only Θ claim;corridor unchanged.

## 6. Files
`PHASE67_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n15_deep/`,
`w2_orders_edits_n15_n18/`, `w3_structure_guidance/`, `w4_independent_deep/` (fallback docs),
`w5_phase67_audit/`.
