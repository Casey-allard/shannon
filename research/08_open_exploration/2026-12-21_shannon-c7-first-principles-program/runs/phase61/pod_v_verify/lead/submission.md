# c7-pod-v — Phase 61 lead submission

**Answer: NEWEST VALID n12 rank4 hitting Rφ record `.5590882802896151`–`.5590882802896218` (own T.phi `.5590882802865407`, ~3e−12 rounding), D153, NEW RREF rowspace, from PodS w1 anneal final archive. It beats intermediate Phase61 permutation record `.5642481330892415` by `.005159852800` (~0.914%), Phase60 D153 baseline `.5650165430524434` by `.005928262763`, old D141 `.5692533082091198` by `.010165027920` (~1.786%). Still POSITIVE and ABOVE n9 `.429682791149` by `.129405489140`; NO Rφ≤0, NO below n9, NO negative R2 at new best, NO counterexample/proof/Θ; no global optimum proof. Corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`.**

## Newest record witness

K (4×12 over F7, RREF identity order0..11, pivots [0,1,2,3]):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Source PodS `w1_anneal_D153/outputs/02_anneal_state.json` best.K (final completeTrue,proposals74446,valid_evaluated22165,unique_valid21701,wall163.18s,archive_len300; final36168bytes sha256 `df810b17c9b9a12e10eb33f254f86d1c76a8193262c61e92aff63165612ce823`). `03_validate_best.json` gives rank4, hitting2400 bad0,D_direct_enum153,Rphi `.5590882802896164`,R2 `.3340663669789663`; `matches_D153 false` confirms new rowspace, not Phase60 D153 permutation.

- Own independent brute: rank_F7=4; all2400 nonzero codewords hit bad0; D=Kperp∩{0,±1}¹² = **153**; Z `3.241831803464918`; weight hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}` sum153 (differs from Phase60 D153 base, same D count).
- Own T.phi evaluator: **Rφ `.5590882802865407`, R2 `.3340663669789756`, RJ `.2517945674526496`, Rfull `−.14440468029020392`, Ea `4.029036883450888`, target `2.372549157898807`, Cfull `.10772813676838938`**. PodV w1 own analytic `.5590882802896151`, R2 `.33406636697896497`, RJ `.2517945674526265`, Rfull `−.14440468029020348`; archive final `.5590882802896218/.3340663669789743`; PodV w4 `.559088280289616/.33406636697896586`. Agreement ~3e−12 φ rounding.
- EC `[.5418187041866394,.5568211828526168,.5921258261958288,.5506063177165664,.7801609648632545,.9749345865338863,1,.968896464983393,1,1,1,1]`.
- **R2 `.334066366978965` positive is a new positive n12 R2 low** below old D141 `.341589235681`, prior perm `.339274190789`, Phase60 base `.343297148991`; still >0, no negative R2 at new best. RJ positive; Rfull negative allowed.
- **Still positive above n9 `.429682791149` by `.129405489140`; no below-n9/no Rφ≤0/no counterexample/proof/Θ.** Finite stochastic anneal only, not exhaustive, no global n12 optimum proof.

## Intermediate permutation record `.5642481330892415` — valid but superseded

Apply permS `[0,1,2,4,5,9,3,8,11,6,7,10]` to Phase60 D153 base columns: programmatic K rows
```
[[1,0,0,4,0,0,0,3,1,3,2,0],
 [0,1,0,2,0,2,0,6,4,3,1,0],
 [0,0,1,0,2,0,0,0,0,0,2,3],
 [0,0,0,0,0,0,1,3,0,5,0,0]]
```
(w5 hand transcription row2 missed final `3`; use programmatic rows). rank4, pivots[0,1,2,6], hitting2400 bad0,D153. Analytic Rφ `.5642481330892415`, R2 `.339274190788817` positive, RJ `.2557037819542`, Rfull `−.147573449896414`; PodS archive T.phi `.5642481330958686` (~6.6e−12 grid rounding). Independent PodE w2 SA order `[0,1,2,4,5,8,6,9,7,10,11,3]` also attains analytic `.5642481330892415`, D153, R2 `.3392741907888168`—independent corroboration of intermediate. It beat Phase60 base `.5650165430524434` by `.0007684099632` but is superseded as current best by `.559088` D153; do not cite `.564248`/`.565016`/`.569253` as current record.

## Neighborhood/order searches vs Phase60 D153 base

- **All66 coordinate swaps exact:** best ties identity baseline `.565016543052443–0592486`; no swap lower. Best R2 among swaps `.219495674528` positive at different order/Rφ `.594764`.
- **All288 single-entry edits:** total288, rankfail0, hitfail183, feasible105 across E w1/E w2/E w4/S w2. Best feasible edits are pivot-sign-equivalent baseline within `4.4e−16`; no genuine lower. Best-R2 feasible edit D123 R2 `.333540683652` positive,Rφ `.570915584357`.
- Greedy single-swap hillclimb steps0 from identity. PodS w2 multistart/order search 16337 unique perms/29.9s found intermediate `.564248`; PodE w2 SA 10×180+hill uniqueorders2804/timing11.938s found same intermediate; w2 bestR2 `.06668604285` positive at Rφ`.681887`; w3 random300 perms best `.58036`; w4 evolution562/549 unique best only seed baseline. PodE w4 swaps/edits/hill/SA min `.56502300602676` is +6.46e−6 φ-grid high artifact above exact baseline; no lower. PodS w1 anneal_diverse final found newest `.559088` new rowspace. All finite/no global proof.

## Artifacts/corrections/roots

- **PodE w2 early transient wrong baseline 2.609887/R2 2.494981 overwritten; current final `01_d153_search.json` (mtime22:59:43,size170331,sha256 `4d975590ab129ebac092dda87f9d001006308deb3734c94dcc7c4b83ce9f2926`) is valid:** baseline `.5650165430524434/.3432971489908172`,D153,rank4,bad0; all66 min baseline, edits best baseline, SA best `.5642481330892415`. PodV w2/w4 initial invalid-evaluator claims were transient snapshots and are retracted; final valid and corroborates intermediate.
- PodS w1 early state01/log repeated “NEW RECORD” `.5650165430524496` is float-tolerance baseline tie, not genuine; final state02 completeTrue `.559088` is newest. PodS w4 `below_record True` vs D153 is `−6.8e−12` rounding, README genuine false. PodE w4 coarse values high~5e−6 flagged.
- **Bonus negative-R2 witness (not Rφ record):** PodS w4 D173 K `[[1,0,4,1,5,6,0,0,1,6,0,6],[0,1,2,2,4,2,0,0,1,6,0,2],[0,0,0,0,0,0,1,0,0,3,3,5],[0,0,0,0,0,0,0,1,5,3,0,1]]`,rank4,hit2400 bad0,D173, **R2 `−.09185907847529462`–`506`,Rφ `+.6263511276327378` positive**,RJ−.156135340554802,Rfull−.2079607924803506,Ea4.140854551041586,target2.438394401006458,Cfull.1074818149987799. Deeper than prior swap witness−.091654324888 by.000204754, **but prior D149 DP-order R2−.098152577055 remains most negative**; Rφ positive, no Rφ≤0. Do not call it overall most-negative R2.
- **RootsE/S STALE:** both cite intermediate `.5642481330892415` as new record, written before final w1 anneal `.559088`. Must update both to newest `.5590882802896151`–`.6218`,D153,new rowspace,above n9 by`.12940549`,R2 positive`.334066`,no Rφ≤0/no global proof. RootE w1 baseline metadata Ea/target/Cfull `2.901287858/1.708459928/.189889` are n9 values, NOT true D153 values (newest Ea`4.029036883450888`,target`2.372549157898807`,Cfull`107728136768389`); do not copy; E w1 SA incomplete/unclaimed. RootS “new n12 R2 minimum−.091859” wording should be qualified as new D173 witness, not overall most-negative. PodV w3/w5 finals predate newest archive and validate intermediate only; PodV w1/w2/w4 updated validate newest, own lead independently verified.

## Status

Ledger **35 entries, 0 solution claims** = 5 lead-curated + w2 10 + w3 7 + w4 6 + w5 7 (w1 audits in P61-W1-REPRO); classes VALID_FRAGMENT=23,OPEN=2,PROVED_FRAGMENT=3,CONDITIONAL=1,PRIOR_ART=2,OTHER=2,OVERCLAIM=2. w1 final236 files manifest `37fd7c65d9710e3746423c94a702b42adf0efbaebf89b4138f2cca73dd28d919` (229 hashed files; submission.json65139bytes); w2 10,w3 7,w4 6,w5 7. All PodV docs present/JSON validated; Pods E/S/V only,no A/L/T; no PodV pycache; no npy from us.

**NEWEST valid n12 record `.5590882802896151`–`.6218` D153 positive above n9 `.429682791149`; intermediate perm `.5642481330892415`, Phase60 base `.5650165430524434`, old D141 `.5692533082091198` superseded as current best.** No Rφ≤0/no below n9/no negative R2 at best/no counterexample/no global optimum proof/no Θ. Rφ actual positive all tested remains sole live positive relaxation unproved uniformly; R2 positivity dead finite n12/n15 (most-negative `−.098152577055` D149 with Rφ+.643255619926; new D173−.091859; swap−.091654); negative R2 does not imply negative Rφ; H−L positive; **corridor unchanged; NO complete proof.** Records now n3H `.152490662954`, n6 `.296847404346`, n9 `.429682791149`, **n12 NEWEST `.5590882802896`**, n15 `.7217439711627711`, n18 `.8593655822982713`, n21 absolute additive `.9989360993582621`.

