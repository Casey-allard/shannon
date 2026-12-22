# Pod S lead submission — Phase 69 (timeline solve-phase69)

- Same five workers under runs/phase69/pod_s_spectral/.
- **NO genuine Rphi below FINAL n15 D563 `.6874849560509868` or FINAL n18 D1689
  `.8399756190046381` (identity `.8399756190046421` rounding; canonical range
  `.6381–.6421`) and NO Rphi≤0 found. Both records hold; no new record/no
  counterexample; still above n12 `.559088`/n9 `.429682791149`.**
- Final n15 D563 K15 identity rows [[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
  [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
  [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]];rank5,
  hitting16806 bad0,D563,Z4.349988393135243;Rphi .6874849560509868,R2
  .425035448063415,RJ .30796384157477,Rfull−.27497497505775,Ea
  5.228641366336081,target3.078951379573974,Cfull.0605687373390242;pivots
  [0,1,2,5,9],free cols[3,4,6,7,8,10,11,12,13,14],50 free degrees;rankA9=4,
  rankB6=5,MI4ln7;gap.262449508;b* margin.542727519;iq14.909976934,ratio
  21.687714. Final n18 D1689=n15 rows padded3 zeros+line[0^15|1,2,3],identity
  canonical;rank6,first15=5,last3=1,MI0 product,hitting117648 bad0;Rphi
  .8399756190046381–.0046421(identity .8399756190046421;PodE exact
  .83997561900463664),R2 .506286659152102,RJ .38921505266345,Rfull
  −.193723763969098,Ea5.992889329447282,target3.528988426579691,Cfull
  .0356051616092349;gap.333688960;b* margin.695212645;per .046665312. w3
  confirms .6381 vs .6421 4e−15 rounding, not separate genuine order gain.
- **Correction:** w1 initial runs mis-seeded old D539 `.701946173`; stopped/
  renamed `STALE_D539_*`, NOT used/cited. Corrected `deep_final_*` runs seeded
  final D563; logs confirm SEED n15finalrecord D563/globalbest .687484956051
  D563. Three partial states complete=false:main props2854,valid574,unique575,
  48.19s;b props2674,valid510,unique508,42.61s;c props2674,valid498,unique501,
  42.58s;total8202 proposals,1582 valid,per-run unique sum1584; all best
  `.6874849560509926`=baseline+5.8e−15 rounding;no lower/no≤0. Partial/
  stochastic;docs present.
- w2 final: n15 orders2345 unique evals34.3s (105 swaps+500 random+1800 anneal+
  8 assumed block perms) bestRphi identity .687484956042697;block perms all
  worse (not block product);bestR2 .17694674916724873 perm[0,1,2,13,4,5,6,7,8,
  9,10,11,12,3,14],Rphi.814278686636;bestRJ .09821118504815374 same. n18 orders
  894 unique evals bestRphi identity .839975618995437;bestR2 .258197960255929
  same swap +15,16,17,Rphi.966769349588;product interleaving invariant
  8.88e−16. n15 single edits450 rank5,200 hitting MITM7.2s best[0,0,6] tied
  baseline .6874849560426965;n18 sample36 rank6,19 hitting2.7s best[2,2,6] tied
  baseline;not exhaustive648. n18 upper twists20 best1.027183976230917 D2233
  worse;lower-left shears5 best.8912818093575452 D2167 worse;total47.6s;
  no lower/no≤0;docs present.
- w3 final: D563 structure/local probe as above;40 random full15 orders all
  worse Rphi best.749145805(R2.432754007),minR2 .400981647 atRphi.833989063;
  sign group2^15=32768,orbit16384/stab2. Local60 random free edits:33/60 valid,
  27 invalid,D481–595,none lower,3 symmetry/e ties,30 strictly worse Rphi
  .695840–.955602,best distinct .695840449 at[3,14]0→2,D571,R2.438166412,Rfull
  −.298546452;next .703830721 at[0,12]/[0,14],D563;min localR2 .399698393 at
  [1,14]3→5 or[1,12]6→1,D555,Rphi.771765110 tradeoff. immediate single-entry
  no lower;multi-entry/anneal/pivot orbit/nonproduct n18 untested. per-symbol
  B .045832330 best<A .046590690<C .047742532<F .049474567<L .050830221;
  Rphi≥R2 strict;no Rphi≤0;n15 below n9 needs .257802165102(37.50%) cut;no
  theorem/no evidence;no all-n proof;docs present.
- w4 final: own MITM n15 D563 D563,rank5,hitting16806 bad0,Rphi
  .6874849560509926(lead diff5.8e−15),R2.4250354480634222;deep evolution
  D563+9 seeds:1040 evals,1040 valid,1014 unique,61.01s;single/two-entry,swaps,
  signs,row replacement,crossover;no genuine improvement best baseline+5.77e−15
  rounding,below false,Rphi≤0 false;bestR2 .09453427537395 atD513,Rphi
  .790749485349 not lower. n18 independent D1689,rank6,hitting117648 bad0,Z
  5.83694656835274,Rphi.8399756190046603(lead diff2.2e−14 rounding),R2
  .5062866591521034,RJ.38921505266344747,Rfull−.19372376396909718,E
  5.992889329447282,target3.528988426579691,Cfull.035605161609234846;order
  search500 random+1200 swap hillclimb identity remains best,no improve. docs
  present.
- w5 semi-audit final **pass:true,audit_complete:true**: final D563/D1689
  baselines verified;w2/w3/w4 verified no genuine lower/no≤0;w1 old mis-seeded
  flagged/stopped STALE_D539; corrected D563-seeded runs verified baseline
  rounding,no lower. Semi-audit only values from outputs/summaries,no full
  independent evaluator/order recompute;w1 partial;no finite-only Θ.
- Open: final n15 `.6874849560509868`,D563 and n18 `.8399756190046381–.0046421`,
  D1689 hold;no genuine lower/no Rphi≤0;still above n12/n9;global min not
  proven;w1 partial/incomplete;w2 n18 edit sample36;no n15 two-entry/row general
  twists;no n18 multi-edit;no global proof;Rphi positivity/all-n proof absent;
  float64 only;no exact/interval cert;no finite-only Θ claim;corridor unchanged.
