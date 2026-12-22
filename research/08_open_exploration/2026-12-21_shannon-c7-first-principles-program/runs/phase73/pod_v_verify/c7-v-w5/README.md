# c7-v-w5 (Phase 73) — **GENUINE NEW n21 ORDER RECORD `Rφ=.9677050396321665`** (w1 `.967705039632162`, w3 `.9677050396321745`, w5 `.9677050396321647`, lead own `.9677050396324391`) via coordinate permutation `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` on current D7317 K; **ordered K rank7, RREF pivots `[0,1,2,3,5,8,12]`, hit823542 bad0, full-kernel MITM D7317, hist baseline same. R₂`.6110491316828428` positive (slightly higher than baseline/tradeoff), R_J`.448789893718688` slightly lower/improved, Rfull−`.4190825992904488` unchanged, Z/Ea/target/Cfull unchanged.** Beats baseline `.9694505041325705` by `.001745464500404` (~.180%) and old n21 product `.9726393666136968` by `.004934326982` (~.507%); positive above n9 `.429682791149` by `.538022248483`. Intermediate swap45 `.9689125033620165` and adjacent `.9689124896510011` independently valid/superseded. n24 unchanged `1.1169961080014525` D22759. No further lower at snapshot01:11:01; PodE w1 smoke baseline/partial → evidence only, no negative proof. **Entry count 8.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p73_baseline.py`,
`scripts/audit_p73_orders.py`, `scripts/audit_p73_best_order.py`,
`outputs/independent_phase73_baseline.json`,
`outputs/independent_phase73_order_swap.json`,
`outputs/independent_phase73_best_order.json`,
`outputs/verify_p73_*_output.txt`, `outputs/prior_art_phase73.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.

## 0. Current n21 D7317 baseline — independent full audit

Canonical RREF rows from brief:
`[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]`.

My `scripts/audit_p73_baseline.py` → `outputs/independent_phase73_baseline.json`:
**rank_F7=7, pivots `[0,1,2,3,4,8,12]`, brute all823542 nonzero hittingbad0,
full-kernel column-split MITM D7317**, hist
`{0:1,3:2,4:6,5:14,6:18,7:44,8:72,9:134,10:254,11:360,12:532,13:718,
14:894,15:1186,16:1326,17:1026,18:526,19:172,20:30,21:2}`;
Z7.832192218161073,Ea7.405797397545261,target4.360997153261568,
Cfull.019411015709756927,Rfull−.4190825992904488,HminusL2.0582424475931655;
**Rφ `.9694505041325838`, R₂ `.6109684990837563`, R_J `.44879245656375755`.**
Brief range `.9694505041325705–.9694505041328538`; lead/w1/w4 identity
`.9694505041328032`; all rounding. R₂ positive, higher than old product
`.6022596` (tradeoff); Rφ far above n9 `.429682791149`.
- **n24 unchanged:** `1.1169961080014525` range `.00138–.00145`, D22759,
  rank8,piv `[0,1,2,3,5,9,18,19]`, hit5764800bad0; our Phase70 direct
  `1.1169961080013806`,R₂`.6929631464545203`,R_J`.5174412455223178`,
  Rfull−`.3179634361563961`; no new n24 candidate at snapshot.

## 1. NEW n21 order record — ordered K and exact metrics

`K_ordered = K_D7317[:, order]`, `order = [0,2,3,1,5,4,6,7,8,9,10,11,12,13,
14,15,16,17,18,19,20]` (swaps (4,5),(1,2),(2,3)); identity order on this
ordered K:
```
[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
```
My `scripts/audit_p73_best_order.py` → `outputs/independent_phase73_best_order.json`:
**rank7, RREF pivots `[0,1,2,3,5,8,12]`, brute all823542 nonzero hittingbad0,
full-kernel MITM D7317**, hist baseline same (sum7317),
Z7.832192218161073,Ea7.405797397545261,target4.360997153261568,
Cfull.019411015709756927,Rfull−.4190825992904488,HminusL2.0582424475931655;
**Rφ `.9677050396321665`, R₂ `.6110491316828428` positive, R_J
`.44878989371868805`.** EC `[.5094179315815598,.5591786848263207,
.5331150981357378,.5518090245298956,.5464005324686237,.559193612424954,
.6041946110413057,.898011301393637,.6829851427369829,.8680388575630118,
1.0000000000001463,.9895073407169637,1.0000000000001563×9]`.
- Cross-check: w1 `.967705039632162` (diff4e−15), PodE w3 `.9677050396321745`
  (8e−15), w5 `.9677050396321647`, lead own `.9677050396324391` (2.7e−13);
  all rounding.
- **Beats baseline `.9694505041325705` by `.001745464500404` (~.180%); beats
  old product `.9726393666136968` by `.004934326981532` (~.507%); still
  positive above n9 `.429682791149` by `.538022248483`.**
- Tradeoff: R₂ `.6110491316828428` positive slightly **higher** baseline
  `.6109684990837563` (tiny regression) and higher old product `.6022596`;
  R_J `.44878989371868805` slightly lower/improved baseline
  `.44879245656375755`; Rfull/Cfull/Ea/target/Z unchanged from baseline. Not
  Pareto all; Rφ/R_J record only. No Rφ≤0/no negative R₂.

### Intermediate orders — valid, superseded

- **swap[4,5]** order `[0,1,2,3,5,4,6,...]`: `scripts/audit_p73_orders.py` →
  `outputs/independent_phase73_order_swap.json`: rank7,piv[0,1,2,3,5,8,12],
  hit823542bad0,D7317,hist same; **Rφ `.9689125033620165`, R₂
  `.6110452716245902`, R_J `.44878238980114293`**; w1 `.9689125033622359`,
  w2 `.9689125033626755`, w4 `.9689125033622359` rounding.
- **adjacent order `[0,2,1,3,5,4,...]`:** same receipts rank7,piv
  [0,1,2,3,5,8,12],hit823542bad0,D7317; **Rφ `.9689124896510011`, R₂
  `.6110453101462792`, R_J `.44878233809218315`**; w4
  `.9689124896512205` rounding; beats swap45 by1.37e−8, superseded by
  `.9677050396321665`.

## 2. No further lower at snapshot — evidence only

- **PodS w1:** order hillclimb3 iterations×210 swaps, 34.27s + validation
  7.4s, permutation swaps (4,5),(1,2),(2,3) → `.967705039632162`; no SA
  chains launched urgent window; validated rank7/hit823542bad0/D7317; no
  Rφ≤0. **PodS root01:09:25 reports NEW order record, no lower.**
- **PodS w4:** full-kernel evolution partial, best identity baseline
  `.9694505041328032` D7317, wall~57s; adjacent assessment found intermediate
  `.9689124896512205`; no lower than `.967705`.
- **PodS w2:** order329 unique (210 swaps+40 random+80 anneal) best baseline/
  swap45; single edits24 tried, rank7 24, hitting9, best
  `1.0370007698231234` worse; row replacements10 tried,hitting1,best
  `1.2914724565` worse; signflip invariant; no lower. Root S complete.
- **PodE w3 order search:** natural `.9694505041325909` → adjacent
  `.9677050396321745` → wide `.9677050396321745` (adj2.1s,wide23.8s),
  independently confirms best order, no lower.
- **PodE w1:** seven smoke/states `order,anneal1,anneal2,colfull,colsa1,
  evolve,sweep1` at01:10:35 all best baseline `.9694505041325705` D7317
  (partial runs, seeds include current D7317 plus old historical). No lower.
- **PodE w2:** baseline verification only at snapshot. **PodE w5:** baseline,
  peer poll, order probe structural PASS for adjacent swap1,2
  `.9694504904215746` and swap4,5 `.9689125033620236`, baseline candidate
  audit; no lower. Root E absent poll.
- **Searches partial/incomplete → evidence only, NOT negative proof.**

## 3. Stale/rounding/order/full-kernel audit; carried

- All active baselines current n21 D7317 `.9694505041325705`; PodE w1 seeds
  old n21_D6207 `.972639`,D6193 `.984332`,D6273 `.988771`,D5043 `1.011856`
  etc historical only; no active stale old product/n18 D1689/D2101/D2099/
  n15D563.
- Rounding baseline/order/workers ≤2.7e−13; ordered K gives genuine lower
  beyond rounding. Baseline pivots `[0,1,2,3,4,8,12]` differ ordered K
  pivots `[0,1,2,3,5,8,12]`; store ordered K rows and permutation. Same code/
  D7317/hitting, Rφ order-dependent.
- Full-kernel MITM n21 split10+11 D7317 + direct brute823542 bad0 + hist
  sum7317; no D-slice/subset shortcut (Phase72 lesson), no int64 overflow;
  n24 D22759 unchanged. Phase72 false lower-left artifacts not reused.
- Current records: n21 **`.9677050396321665` D7317 rank7, ordered pivots
  `[0,1,2,3,5,8,12]`**; n24 `1.1169961080014525` D22759 rank8; n18
  `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12
  `.5590882802896169`; n9 `.429682791149` lower absolute; all positive.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ
  sole live positive relaxation all-n unproved; new R₂ positive. α(C7⁴)
  authority only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33,
  α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor unchanged.
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex `.159996678354`;
  p2 min sampled P2 R_J/B₂; no Pod T; no pycache/npy from me. **No complete
  proof; no corridor movement.**
