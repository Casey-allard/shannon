# c7-pod-v — Phase 65 lead submission

**Answer: GENUINE NEW n15 Rφ RECORD `.7019461729036891` own (range `.701946172903683–.6900`), D539, rank5, pivots[0,1,2,4,5], hit all16806 nonzero bad0, R2 `.429171462758724–73774` positive, RJ `.318212694252331–34355`, Rfull `−.18767988723644`, Ea5.026707944855289,target2.960040338810423,Cfull.062514268545096,Z4.349988393135242.** Found by PodS w1 long parallel anneals after early cutoffs; independently validated own + PodV w1/w2/w3/w4/w5 + PodS validation. **Still POSITIVE far above n9 `.429682791149` (margin `.2722633817547`) and above n12 `.559088` absolute; R2 positive higher old baseline; NO Rφ≤0/no below n9/no negative R2 at record/no counterexample/proof/Θ; corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`; NO complete proof.** Finite stochastic anneals stopped at checkpoints ~23:36:44, not global n15 optimum proof.

## New record K15 and exact values

```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```

- rank_F7=5,RREF pivots[0,1,2,4,5],brute all7^5−1=16806 nonzero hitting bad0.
- own independent syndrome-dictionary MITM D enumeration **D539**; weight hist `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}` sum539,Z4.349988393135242.
- own exact `Rφ .7019461729036891,R2 .42917146275873774,RJ .31821269425234355,Rfull −.1876798872364409,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566`; state_b identical `.7019461729036891/.42917146275873685/.3182126942523418/−.1876798872364409`.
- Other independent: w1 `.70194617290369`;w2 `.701946172903683`;w3 `.7019461729036856`;w4 `.7019461729036842`;w5 `.701946172903686`;PodS validation `.7019461729036869`. Spread ~`e−14–e−15` φ rounding—one record.
- EC `[.5332012186611781,.5596792489068694,.5953465671298616,.859303956954537,.5462014826407745,.9688964649833925,1,.5629375388128844,1,1,.8287725106518729,1,1,1,1]`.

## Record chain and improvements

| stage | Rφ | D | rank | R2 positive | Rfull | status |
|---|---:|---:|---:|---:|---:|---|
| old additive n15 n12D153⊕line | `.7115789432432664` | 459 | 5 | `.415317578067618` | `−.063153469201550` | retired |
| in-chain first improved | `.7103198771689812` | 451 | 5 | `.427240156135224` | `−.162279286787956` | valid superseded |
| state_a chain6 step392 | `.7092178782848841` | 445 | 5 | `.451300487044283` | `−.197974121684661` | valid superseded |
| state_c chain5 step450 | `.7041730700917772` | 563 | 5 | `.423706919656914` | `−.300309903155345` | valid superseded |
| **state_b FINAL** | **`.7019461729036891`** | **539** | **5** | **`.429171462758738`** | **`−.187679887236441`** | **current record** |

- b beats old additive by **`.00963277033958` (~1.354%)**, c by `.0022268971881`, a by `.0072717053812`, pre-Phase63 n15 `.7217439711627711` by `.019797798259`.
- a,c valid lower-than-baseline records at their times; superseded. Tie/grid values e.g. w2 `.7115789432392696` −4e−12 or PodE `.7115789432432651` −2e−15 are rounding artifacts, not records.
- R2 at records all positive: b `.429171` higher than old baseline `.415318`—not an R2 low or negative; Rfull negative allowed. RJ positive.

## Search final state and stale claims

- By23:36:44 all three PodS w1 parallel anneal processes had stopped at checkpoints before planned40 chains. `summary.json`: a best `.7092178782848837`,D445,chain16,props23674,valid4534,unique4453,sec316.36,archive300; b `.7019461729036891`,D539,chain14,props13422,valid3206,unique3152,sec244.36,archive300; c `.7041730700917812`,D563,chain15,props13501,valid3068,unique3018,sec246.85,archive300; total proposals50597,valid10808,sum unique10623. `03_validate_best_n15.json` b `.7019461729036869,D539,rank5,bad0,hit16806,below_baseline true`. No further lower after b.
- **PodS root PHASE65_RESULTS.md mtime23:33:09 is STALE/FALSE:** says “NO genuine Rphi below baseline/no new record/baseline holds” and line106 says w1 states all baseline/no lower; its own later w1 states/summary/validation contradict. Must be replaced; lead synthesis must cite `.701946 D539`.
- **PodV w4 original/c-only finals, w5 original final, w3 first/second finals** transient; all corrected to new record chain: w4 final7 entries S65-01..06,ALL65-01;w5 final7;w3 6 candidates+4 errata (b newest; a,c superseded; old no-lower withdrawn). w1 final at b;w2 final at b.
- Early local searches valid only for own budgets: PodS w2 order3151/105 swaps/600 perms/2500 anneal,450 single edits/60 two-entry/40 row repl/3 lower-left shears—all best baseline within old neighborhood; PodS w4 MITM evolution594/583 unique wall20.2s best baseline+4.4e−15,bestR2 `.094534` D513 positive Rφ `.790749`; PodE w1 landscape59.21s swaps/edits/shears/orderSA/random200 hitting0; additional probes~191s multi-entry,row replacements,sparse additions,crossover,repairs—no lower;PodE w5 final audit34 unique,bad_claims[],best independent baseline `.7115789432432749`. Their “no lower/baseline holds” global claims REFUTED/SUPERSEDED by long anneals escaping neighborhood.

## Late PodE root

PodE had no root at23:37:12–30; root appeared **23:38:10** (~50s after PodV early snapshot) and was audited. PodE's own local evaluated set found no valid lower candidate (D435 bad32 .992544 invalid hitting;D459 .906013 higher). However PodE root headline “GLOBAL rank5 hitting K≤F7^15 search … NO improvement below baseline .711578/best remains baseline” is misleading/stale relative to PodS w1 new record `.7019461729036891,D539` which PodE did not audit. Qualify PodE conclusion local-to-its-coverage; globally refuted by new record. Absence at early snapshots was not negative evidence.

**Ledger:** **32 counted candidate entries,0 solution claims** =5 lead+7 w2+7 w4+7 w5+6 w3 candidates(+4 errata notes not counted)+w1 audits in P65-W1-REPRO. Classes `VALID_FRAGMENT=15, OPEN=1, REFUTED=7, CONDITIONAL=1, PRIOR_ART=1, OTHER=3, OVERCLAIM=2, PROVED_FRAGMENT=2`. w1 final254 files manifest `4ceae6c7d9ec95f92dfaf2ac97faffb546b104793a921e5c47c64a8352e7435c` (244 hashed files;submission.json80003 bytes);w2 7,w3 6+4errata,w4 7,w5 7. All five PodV dirs complete/JSON validated;PodsE/S/V only;no PodV pycache;no npy from us.

**Status:** New n15 record `.7019461729036891` D539 rank5 positive above n9 `.429682791149` by `.2722633817547`, above n12 `.559088` absolute. Old additive `.7115789432432664` and old `.7217439711627711` retired. Other records unchanged: newest n12 D153 `.5590882802896151`;n18 `.855935684630974` D1683 rank6;n21 `.98877107143875` D6273 rank7 below1;n24 n12² `1.11817656057923` D23409 rank8;n9 `.429682791149` lowest absolute. Rφ actual positive all tested sole live positive entropy relaxation unproved uniformly;R2 positivity dead finite;H−L positive. No global n15/all-n positivity/no Θ proof/counterexample;corridor unchanged; **NO complete proof.**

