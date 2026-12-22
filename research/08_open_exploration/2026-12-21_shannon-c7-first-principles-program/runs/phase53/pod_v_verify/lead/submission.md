# c7-pod-v — Phase 53 lead submission

**Answer: NEW VALID n21 absolute Rφ best `.9989360993582621` positive additive D141opt(n12 rank4)⊕n9C1(n9 rank3), D5781, rank7, all823542 nonzero hit bad0. Beat old n21 record `1.0118562452520021` by `.012920145894` (~1.28%), supersedes as n21 absolute best. But it remains far ABOVE current n18 record `.8593655822982713` by `.139570517060` and above n9/n12/n15. NO new global Rφ minimum below n18; NO Rφ≤0; NO Rφ below n9; NO new negative R2; NO complete Θ(C7)/H−L proof or counterexample; corridor unchanged `3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954`.** Full117649 F7⁶ shear Rφ scan NOT completed; only partial/sampled negative probes.

Ledger **36 entries, 0 solution claims** = 6 lead-curated + w2 11 + w3 7 + w4 6 + w5 6 (w1 final audits in P53-W1-REPRO); classes VALID_FRAGMENT=25, OPEN=3, PROVED_FRAGMENT=2, CONDITIONAL=1, PRIOR_ART=2, OTHER=2, OVERCLAIM=1. All five Pod V submissions present/integrated. Evidence: ../README.md, ../PHASE53_VERIFICATION.md, ../POD_REPORT.md/json, ../CLAIM_LEDGER.md/json; own receipt outputs/n21_mixed_additive_p53_reaudit.json; worker receipts c7-v-w1/outputs/n21shear_phase53_audit.json, c7-v-w2/outputs/2700_check_n21_D.txt, c7-v-w3/outputs/audit_p53_receipts.out, c7-v-w4/outputs/audit_phase53_n21.out.

## 1. New n21 absolute Rφ best `.9989360993582621` — positive additive product, still above n18/n9

K21 = block diagonal(K12 D141 optimized-order rank4, K9 C1 Rphi-best rank3), 7×21:
```
[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0,0,0,0,0,0,0],
 [6,6,1,0,0,0,2,4,4,2,0,3,0,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,1,0,0,3,0,0,2,0,0,0,0,0,0,0,0,0],
 [2,2,4,6,2,2,1,2,4,0,3,6,0,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,6,4,4,4,2,1,3,6,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,6,6,1,4,2,2,0,3,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
- Own independent brute: **rank_F7=7; all7^7−1=823542 nonzero coefficients hit bad0; D=141×41=5781.** Pod V w3 independent enumeration: rank7,all823542 bad0,Z `7.832192218161072`,Ea `6.713569289850011`,target `3.9533699059826666`,Cfull `.021090689029329507`; **R2 `.6030407233326502`, Rφ `.9989360993582621`, RJ `.4709728036501759`, Rfull `−.09444629185983056`.** Pod V w5 `.9989360993582503`; Pod S w3 `.9989360993582488`.
- Own verified additive factors: D141opt R2 `.3415892356811647`,Rφ `.5692533082091193`,RJ `.26834323051313147`,Rfull `−.047301849339272284` + C1 R2 `.26145148765148174`,Rφ `.429682791149131`,RJ `.20262957313767194`,Rfull `−.047144442520557606` = Rφ `.9989360993582503`,R2 `.6030407233326465`,RJ `.4709728036507941`,Rfull `−.0944462918598299`. Agreement ~e−13. Per-symbol `.047568385684` <n18best `.047742532` but >D141 `.047437776`.
- **Beats old n21 record `1.0118562452520021` (n9C1²⊕line,D5043) by `.012920145894` (~1.28%)**, also old product `1.0185913755`. **Still positive far ABOVE current n18 record `.8593655822982713` by `.139570517060` and above n9 `.429682791149`, n12 `.569253308209`, n15 `.7217439711627711`; not below n18/n9, not new global min, no Rφ≤0, not a counterexample.**
- Legitimate additive tensor product of existing records, **not** a nonproduct/shear gain. Gains needed to beat n18 from new best: `.139570517` (13.97% cut); to beat n12: `.429682791149` (43.01%); observed n18 shear gain `.008134`=0.93%; no impossibility/lower bound beyond Rφ≥R2.

## 2. Full117649 shear scan NOT completed — partial/sampled probes all above new record

Construction K21(s) rows `[K18_i|s_i w],i=1..6` + `[0^18|L=(1,2,3)]`,w=(5,5,2),V=(1,1,6)∈L⊥ box,s∈F7⁶→117649 effective shears; s↔−s exact, canonical58825; every linear φ gives rank7 hitting; D21(s)=D18zero+Ns+N−s.

- **Pod E w1 Base1 n9C1² partial:** killed after rows2500/58825 canonical=4.25% canonical (~2.13% all),38.1s,projected ~896s. Hitting K18 all117648 true,K21base all823542 true .86s; symmetry5 pairs maxdiff1.776e−15; baseline s0 trie D5043,R2 `.6041541863916109`,Rφ `1.0118562452519155`,RJ `.4865103573637235`,Rfull `−.01303767395246247`. **Best Rφ seen `1.011856245251905` s0** old record; **best R2 seen `.5397811456910526` positive** (s not captured);D observed5043–9745; zero rows below old record/n18/n9/Rφ≤0/R2≤0.
- **Pod E w2 Base2 only3 shears:** s0 D4653,R2 `.5947952367193801`,Rφ `1.0185913755041374`; e5 D5781,Rφ `1.145101231102252`,R2 `.5933221203269707`; e4 D4935,Rφ `1.247078119583513`,R2 `.8197544315474672`;precompute74.31s,eval~.66–.82s each,full single-core projected41177s. All >new record/no≤0.
- **Pod E w4 killed after5 Base1 shears:** s0 grid Rφ `1.011864730003838` high **+8.485e−6** vs exact `1.011856245252` φ-grid artifact,R2 `.6041541863916136` exact; e0–e3 Rφ `1.223122971726/1.248883389752/1.120329719605/1.223122971726`>s0; Base2 not run.
- **Pod S w1 Base1 broad sampled3354 unique s (not full117649)** 114.32s: **best Rφ remains s0 `1.011856245252067`,D5043,R2 `.604154186391844`,RJ `.48651035736401615`,Rfull `−.013037673952461581`**; **best R2 `.5397811456913502` at s[0,0,0,1,4,5],D5945,Rφ `1.0980035482351953`,RJ `.4022549251185543`,Rfull `−.1756282838946026` positive**—lower old positive n21 R2 `.604154` but >0/no negative; top20 all≥s0; none below new `.998936`/n18/n9/≤0.
- **Pod S w2 D141 family sampled:** D141K6min⊕H3 s0 D4653,Rφ `1.0185913755017753`,R2 `.5947952367195848`,RJ `.4954854610518762`,Rfull `.082120472827928`,Ea6.346920952313383,target3.7374644105426595,Cfull.021936905378639963;97 evals sparse/random/hill best s0 no improve. K6star s0 D4653,Rφ `1.049938549618259`,R2.4535875547449728,RJ.3291963216421192,Rfull.08212047282792811;66 evals best s0,bestR2 `.435174692198` positive s[000002],Rφ1.088617816947 worse. K6bestR2 s0 D4653,Rφ `1.0491660213407554`,R2.4447958789954418;66 evals best s0,bestR2 `.436925788194` positive. two_lines baseline D3807,Rφ `1.026725297061`,R2.5853428689472597 samples incomplete;n9φ² not run. All>new record.
- **Pod S w4 aborted:** only two s0 baselines n9φ²⊕line D5043,Rφ `1.011856245251924`,R2.6041541863916176,RJ.4865103573636671,Rfull−.013037673952462026; D141K6min⊕line D4653,Rφ `1.0185913755041502`,R2.5947952367193841,RJ.49548546105156444,Rfull.08212047282792811; TypeError get_block third base D141_H3sq; zero nonzero n21 shears; beat flags False.

## 3. D theory — Base1 all117649 enumeration exact

Pod E w3 via n9 convolution D21(s)=1681+A(sA)A(sB)+A(−sA)A(−sB): **all117649 D values range4723–9873,268 distinct values,min4723 at s((3,5,0),(3,5,0)),max9873 at s((0,0,3),(0,0,3)); s0 D5043 is NOT the minimum; Z21=7.832192218161 constant to~1.8e−15.** It is D enumeration only, **not Rφ evaluation**; Base2 D not enumerated; no monotonic D→Rφ or lower-bound proof. Independent Pod V w2 enumeration total117649,268 D values,min4723,max9873,0 mismatched keys **confirms w3 Base1 D exact (unlike its n18 bug)**. s↔−s symmetry canonical58825 valid; s0 MI0 product,generic nonzero s rank18=6,last3=2,k7,MI ln7 nonproduct/nonadditive.

## 4. Baselines/status/corrections

Baselines verified w1/w2/w5 PASS5/5: n18 Base1 n9C1² D1681,rank6,bad0/117648,R2 `.5229029753029795`,Rφ `.8593655822982713`,RJ `.4052591462752897`,Rfull `−.09428888504111566`; n18 Base2 D1551,R2 `.5135440256307593`,Rφ `.8661007125504963`,RJ `.4142342499631382`,Rfull `.0008692617392731528`; n21 old Base1 s0 n9C1²⊕line D5043,R2 `.6041541863917321`,Rφ `1.0118562452520021`,RJ `.4865103573638456`,Rfull `−.013037673952458917`; n21 Base2 s0 D141 shear-best D1551⊕line D4653,R2 `.5947952367195839`,Rφ `1.0185913755042728`,RJ `.4954854610516497`,Rfull `.082120472827937`. Both old s0 products >new additive `.998936`.

**Root E PHASE53_RESULTS says n21 record `1.011856245252` unchanged and no new best—OUTDATED; it omits additive D141⊕C1 `.998936099358` below old record by `.012920145894`.** Root S recognizes new additive candidate best `.998936`, but says w1 no output at wrap—stale (w1 broad3354 output later exists). w5 report PASS5/5 validates baselines/s0 products only, not full scan/new product; PodS w5 semi-audit pass true sees new product and flags w1/w4 pending; no full independent n21 recompute by w5. Pod V w1/w3/w4 independently verify new additive product rank7/hit823542; own receipt too.

All Pod V deliverables/JSON validated; all dirs complete; Pods E/S/V only,no A/L/T; no Pod V pycache; no npy from us. **No new global Rφ minimum below n18 `.859365582298`; no Rφ≤0; no below n9 `.429682791149`; no new negative R2 (best sampledR2 `.539781` positive lower old positive n21R2 `.604154` but none negative); new n21 absolute best `.998936099358` positive above n18/n9; full117649 Rφ scan not completed; Rφ positive all valid tested, sole live positive relaxation unproved; R2 positivity dead finite n12/n15,negative record `−.098152577055` D149 DP order with Rφ+.643255619926; H−L positive; no global/all-n/Θ proof or counterexample; corridor unchanged; NO complete proof.**

