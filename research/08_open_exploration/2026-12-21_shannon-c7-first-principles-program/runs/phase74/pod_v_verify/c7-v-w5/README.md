# c7-v-w5 (Phase 74) — **GENUINE NEW n21 D7633 RECORD `Rφ=.9644766238689995`** (w1 `.9644766238689924`, w5 `.9644766238689968`, lead own `.9644766238692943`) found by PodS w1 variant b deep anneal step155; **rank7, RREF pivots `[0,1,2,3,4,5,12]`, hit823542 bad0, full-kernel MITM D7633, hist sum7633. R₂`.6224871091423321` positive (higher/regresses upward vs baseline — tradeoff); R_J`.4363896940487155` lower/improved; Rfull−`.4941458586608447` more negative/improved; Cfull`.019340056435314574` lower/improved; Ea/target upward regress.** Beats current ordered D7317 `.9677050396321665` by `.003228415763167` (~.3336%), prior identity `.9694505041325705` by `.004973880264`, old product `.9726393666136968` by `.008162742745` (~.839%); positive above n9 `.429682791149` by `.534793832720`. Intermediate w1 step80 `.9650877001556246` D7633 valid/superseded. n24 unchanged `1.1169961080014525` D22759. No further lower at snapshot01:25:58; PodE searches baseline/partial → evidence only, no negative proof. **Entry count 8.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p74_baseline.py`,
`scripts/audit_p74_candidate.py`,
`outputs/independent_phase74_baseline.json`,
`outputs/independent_phase74_candidates_w1b.json`,
`outputs/verify_p74_baseline_output.txt`,
`outputs/verify_p74_candidates_output.txt`, `outputs/prior_art_phase74.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.

## 0. Current ordered n21 baseline — independent full audit

Brief ordered canonical RREF rows (row5 col11=6 sign-equivalent):
`[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]`.

`scripts/audit_p74_baseline.py` → `outputs/independent_phase74_baseline.json`:
**rank7,pivots[0,1,2,3,5,8,12],brute all823542 nonzero hittingbad0,full-kernel
MITM D7317**, hist `{0:1,3:2,4:6,5:14,6:18,7:44,8:72,9:134,10:254,11:360,12:532,
13:718,14:894,15:1186,16:1326,17:1026,18:526,19:172,20:30,21:2}` sum7317;
Z7.832192218161073,Ea7.405797397545261,target4.360997153261568,
Cfull.019411015709756927,Rfull−.4190825992904488,HminusL2.0582424475931655;
**Rφ`.9677050396321665`, R₂`.6110491316828437`, R_J`.44878989371868805`.**
Brief range `.9677050396321487–.9677050396324391`; w2 `.9677050396350264`
evaluator offset2.9e−12; all rounding. R₂ positive slightly higher prior
identity `.610968499084` (tradeoff).
- Prior identity `.9694505041325838`; swap45 `.9689125033620165`; old product
  `.9726393666137003`. Current improves by `.001745464500/.00120746/.00493433`;
  positive above n9 `.429682791149`.
- **n24 unchanged:** `1.1169961080014525` range `.00138–.00145`, D22759,rank8,
  piv `[0,1,2,3,5,9,18,19]`, hit5764800bad0; our Phase70 direct
  `1.1169961080013806`,R₂`.6929631464545203`,R_J`.5174412455223178`,
  Rfull−`.3179634361563961`; brief/PodE rounding. No new n24 candidate.

## 1. NEW n21 D7633 record — witness and independent audit

K identity rows (order identity `[0..20]`):
```
[[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,3,2,6,3,0,0,6,0,3,0,6,0,0],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,0,0]]
```
`scripts/audit_p74_candidate.py` → `outputs/independent_phase74_candidates_w1b.json`:
**rank7, RREF pivots `[0,1,2,3,4,5,12]`, brute all823542 nonzero hittingbad0,
full-kernel column-split MITM D7633**, hist `{0:1,3:2,4:6,5:14,6:14,7:38,
8:76,9:144,10:254,11:364,12:566,13:790,14:1052,15:1342,16:1310,17:948,
18:504,19:170,20:34,21:4}` sum7633; Z7.832192218161073,
Ea7.53948830528583,target4.439722729560324,Cfull.019340056435314574,
**Rφ`.9644766238689995`, R₂`.6224871091423321` positive, R_J`.4363896940487155`,
Rfull−`.4941458586608447`,H−L2.0582424475931655.** EC
`[.5094179315815512,.5591786848263209,.5331150981357368,.5262232959218082,
.5591403187626401,.5459129929855847,.6080831451959104,.8993141132642911,
.7407767467761642,.8672157914190018,.9556816671926652,1.000000000000128,
.9844383477946365,.9459767886140277,1.0000000000001399×7]`.
- **w1 `.9644766238689924`, w5 `.9644766238689968`, lead own `.9644766238692943`;
  my `.9644766238689995`; all rounding≤3e−13.**
- **Beats current `.9677050396321665` by `.003228415763167` (~.3336%); prior
  identity `.9694505041325705` by `.004973880264` (~.5133%); old product
  `.9726393666136968` by `.008162742744688` (~.839%); still positive above n9
  `.429682791149` by `.534793832720`.**
- **Tradeoff:** R₂ positive `.6224871091423321` regresses upward vs baseline
  `.6110491316828437` (and old identity `.610968499084`); R_J lower/improved;
  Rfull more negative/improved; Cfull lower/improved; Ea/target upward
  (7.405797→7.539488 / 4.360997→4.439723; regress). **Not Pareto all; Rφ/R_J/
  Rfull/Cfull record, R₂ positive regress/Ea-target upward. No Rφ≤0/no negative
  R₂/no proof/Θ.**

### Intermediate w1 step80 — valid, superseded

`.9650877001556246` (w1 log `.9650877001559088`; lead `.9650877001559133`),
**D7633, rank7,piv[0,1,2,3,4,5,12], hit823542bad0**, hist `{0:1,3:2,4:6,5:14,
6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,
17:962,18:478,19:174,20:40,21:2}` sum7633; R₂`.6225928984440428` positive,
R_J`.4362713956350568`,Rfull−`.4941434901343822`,Ea7.539485984017253,
target4.43972136265206,Cfull.019340037063971794. Valid lower than ordered
baseline by `.002617339476`; **superseded by `.9644766238689995`**.

## 2. No further lower at snapshot — evidence only

- **PodS root01:25:03 reports NEW n21 D7633 `.9644766238689924`; w5 independent
  `.9644766238689968`**, rank7,hit823542bad0,D7633 both MITM splits. **w1
  variant b step155 record; main/c no improving lines before freeze/save; no
  chain-end counters saved (partial process).** w4 independent search/guidance
  no new lower; w3 guidance no lower.
- **PodS w2 current-ordered deeper order search:** identity local optimum under
  all210 swaps round0 evals211 unique20.9s; random30 perms+100 anneal unique339
  33.4s best baseline `.9677050396350264`; bestR₂ alternative
  `.4039017978199624` at perm `[0..5,10,7,8,9,6,11..20]` with Rφ
  `1.0151094898162771` higher (not lower record); edits/shears not run before
  wrap. No lower. Summary's pre-wrap note that w1 candidate "not verified" is
  outdated; w5/lead/our full audit later verified `.9644766`.
- **PodE w1:** baseline verification pass27/30 exact current metrics; 3 FAILs
  are benign representation checks ordered K vs literal RREF(original perm)/
  permuted D sets due brief sign-equivalent row5 col11=6 vs original1; direct
  rank7,piv[0,1,2,3,5,8,12],hit823542bad0,D7317,metrics PASS. w1 has own C++/
  dylib order evaluator under its scope; no candidate at snapshot.
- **PodE w2:** selftest8/8 baseline current; baseline verify; no search
  candidate at snapshot. **w3:** baseline verification. **w5:** baseline,
  order-neighborhood, peer poll; no new candidate. **Root E absent our poll.**
- **Searches/process partial/incomplete → evidence only, NOT negative proof.**

## 3. Stale-seed/rounding/order/full-kernel audit; carried

- Current target ordered `.9677050396321487–.4391`; PodE w2/w3/w5/w4 use current.
  PodS w1 main/c seeds include n21_ordered_D7317_record `.967705`; **w1 variant b
  seeds were n21_base_D7317 old identity `.9694505041328032`, n21_D6207
  `.972639`, D6193 `.984332`, D6273 `.988771` — did NOT include current ordered
  `.967705`.** Flag seed omission/stale-identity starting factor for b, but b's
  candidate `.9644766` independently verified genuine and beats both identity
  and ordered current. Not a stale artifact/false lower. Other old seeds
  historical only.
- Rounding: brief baseline range; my baseline `.9677050396321665`; w2
  `.9677050396350264` offset2.9e−12; record candidates range
  `.9644766238689924–.9644766238692943`, my `.8689995`; all ≤3e−13. No
  rounding-only false lower: D7633 lowers baseline by `.003228 >> rounding`.
- Ordered baseline pivots `[0,1,2,3,5,8,12]`; **new D7633 candidate identity
  order pivots `[0,1,2,3,4,5,12]`; hist sum changes 7317→7633, so new code**;
  raw K rows logged w1 final candidate. Brief row5 col11=6 sign-equivalent;
  PodE w1 three representation FAILs benign; direct audit passes.
- Full-kernel MITM n21 split10+11/11+10 both D7633 + direct brute all823542
  bad0; our independent D7633; no D-slice/subset bug (Phase72 lesson), no int64
  overflow. n24 D22759 unchanged. No Rφ≤0/no negative R₂ from valid records/no
  proof/Θ.
- Current records: **n21 D7633 `.9644766238689995` rank7,piv
  `[0,1,2,3,4,5,12]`**; n24 `1.1169961080014525` D22759 rank8; n18
  `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12
  `.5590882802896169`; n9 `.429682791149` lower absolute; all positive.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ sole
  live positive relaxation all-n unproved; new R₂ positive. α(C7⁴) authority
  only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q
  baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T; no
  pycache/npy from me. **No complete proof; no corridor movement.**
