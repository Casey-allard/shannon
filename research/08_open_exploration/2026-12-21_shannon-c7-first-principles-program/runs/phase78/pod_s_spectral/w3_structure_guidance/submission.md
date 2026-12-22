# W3 Phase-78 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase78, tree-6be26c8968d658d3). **Scope:** only `runs/phase78/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Current n21 D7721 reproduced/full profile

K21 rows given; canonical pivots[0,1,2,3,4,7,11],free[5,6,8,9,10,12,13,14,15,16,17,18,19,20] (14;RREF degrees98); rank7; rankA9=6,B12=7⇒MI(9|12)=6ln7 (MI10|11=6ln7); zero cols0; hitting823542 bad0; sign stab2/orbit1048576.
PodE n21_lib full MITM: **D7721**,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726; **Rphi.9468978101681191**,**R2.6035790071966929**,**RJ.4161688672918826**,Rfull−.46817531913866617; **gap.343318802971426**; per**.045090372865**.
EC=[.50941793,.55917868,.53311510,.55904501,.54118775,.60383271,.89797453,.80501961,.54958568,.78442377,.93424452,.98889928,1,1,1,1,1,1,1,1,1]: nondeg1–12, deterministic13–21(9); near-det7 .897975,11 .934245,12 .988899.
Elog=[.67448652,.58358176,.63006727,.58313946,.61437394,.52086683,.13952908,.26552312,.60723336,.29239569,.09119675,.01485798,0…] sum5.017251751498.
Ephi=[.68369946,.63221798,.65944361,.63265382,.65129289,.59904860,.14846955,.28371163,.65469510,.30326853,.09631190,.01575749,0…] sum5.360570554469.
gap=[.00921294,.04863623,.02937635,.04951437,.03691895,.07818177,.00894047,.01818851,.04746174,.01087284,.00511515,.00089951,0…] sum.343318802971.
h=[.49288158,.46688239,.48119430,.46731823,.47776890,.37167046,−.05129706,.04201444,.47999422,.03454788,−.19626654,−.13425486,−.22635414,−.27466271,−.19976661,−.23017551,−.15001235,−.15001235,−.25075850,−.22737814,−.27643581]; sum=Rphi; negatives7,11–21; positives1–6,8–10.
**b* margin=.894781406594>0**; **Iq20.770826894880**,ratio**21.935658390838** (new highest known; lower Rphi raises ratio; base D7633 ordered ratio21.6224).

## 2. Comparisons/mechanism

**vs ordered D7633 .9594114929005713:** Rphi**−.012513682732**;R2**−.006258108906**;RJ**−.019010320972**;Rfull**+.025968170996** (less negative−.4681753 vs−.4941435);Ea−.044235477166(7.495250507 vs7.539485984),target−.026048618351(4.413672744301 vs4.439721362652),Cfull+.000001555917,D7721 vs7633. Ephi sum5.360570554469 vs5.399132855553(−.038562301084); target decreases .026048618351 but Ephi decreases more ⇒Rphi lower .012513682732. Elog sum5.017251751498 vs5.049558478755(−.032306727257)>target decrease ⇒R2 lower .006258108906. Gap current.343318802971 vs.349574376798 −.006255573827; Rfull less negative. New different nonproduct code D7721 (not order-only); improves Rphi,R2,RJ,Rfull all, while Ea/target lower.
Parent context vs intermediate D7015 .9515559 current Rphi lower .004658089832; not recomputed details here.
per-symbol current.045090372865 **new best factor** <N.045563816870<previous M.045686261567<B.045832330403<A.046590690024<C.047742532350<F.049474567390<L.050830220985.
Additive implications (computed, not rerun as records): M+L n24**.1.099388473122**,D23163 beats M_base+L1.1131703946954552 by**.013781921574**; M+F n27**1.243745214510** beats current B+A1.246573236341 by**.002828021832**; M+C n30 1.376580601317 slightly worse than current B²1.374969912102 by+.001610689215; M² n42 1.893795620336.

## 3. Local single-entry probe (current K21)

60 random single-entry changes free cols,rows0..6,new≠old; full MITM/hitting823542:
- **27/60 valid(45%)**,33 invalid; valid D6395–8597.
- **None lowers Rphi below .946897810168.** 1 valid symmetry/equal(D7721,same): trial1 [2,20]2→5.
- Remaining26 worse Rphi**.961376732831–1.237675210834**.
  * best distinct trial38 [4,16]6→4,D7561,Rphi**.9613767328309137**,R2.6227956927527067,Rfull−.5224407985441117;
  * trial29 [4,17]1→3,D7565,.9614162897462046,R2.622807494137195;
  * trial37 [2,16]0→5,D7661,.9651176852817054,R2.6249354556320981;
  * trial25 [2,16]0→2,D7721,.9705992217607449,R2.6200803895152687;
  * trial6 [2,18]0→5,D7811,1.017090461761291,R2.6443852685640099; trial36 [4,14]0→3,D8125,1.0224960710460476,R2.6696101730091133.
- Min local R2 equals base .6035790071966929 at equal trial1; among distinct valid minR2**.620080389515** at trial25; no local single-entry R2 lower than base either.
- Immediate neighborhood no lower.

## 4. All210 swaps + multi-step hillclimb from current order

All210 single swaps exact on D7721:
- **Best swap[9,10] gives Rphi=.9468978101681191,R2=.6035790071966929 — equal current (symmetry/equivalence), no lower. Current record strict/tied local optimum vs all210 single swaps.**
- Greedy iterative swap hillclimb: step0 best[9,10] tied current, no improving swap, chain stops immediately.
- Random10 full orders minRphi**1.196943464227**,all much worse.
- Next: two-swap/insertion/reversal/block moves or uphill SA; current single-swap neighborhood tied-only at best. Gain vs D7633 came from new code, not single swap.

## 5. Bounds/Rphi≤0/limits

Rphi≥R2 strict gap.343318802971; equality iff uniform conditionals; nonuniform/near-det ⇒strict.
b* margin current.894781406594>0; no universal/all-n lower proof.
Iq20.770826894880,ratio21.935658390838; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; negatives7,11–21 offset positives1–6,8–10; Rphi.946898>0; no candidate; Rphi≤0⇒R2≤0.
n21 below n9 .429682791149 needs**.517215019019(~54.62%)** cut from current .946897810168; no theorem/no evidence. No all-n proof; finite only.

## 6. Guidance w1/w2/w4

1. Current D7721 is **best per-symbol factor** and strict/tied local optimum over all210 single swaps and all60 single-entry probes (no lower; closest distinct Rphi+.014478923). Continue two-swap/insertion/reversal/block order moves/uphill SA; multi-entry edits/row adds/crossover/hitting repair from D7721; new code improved Rphi/R2/RJ/Rfull while Ea/target lower.
2. Target EC reshaping: nondeg1–12,near-det7 .897975,11 .934245,12 .988899; deterministic13–21; h negatives7,11–21,positives1–6,8–10. Current gain vs D7633 via Ephi sum−.038562 while target−.026049 (Ephi drops more); seek further Ephi reduction.
3. Nonproduct shears/twists/row replacements from D7721; hitting823542; full MITM fast; MI6ln7.
4. **Additive products from current M:** M+L n24=1.099388473122 (beats old1.113170394695 by.013781921574,D23163); M+F n27=1.243745214510 beats current B+A1.246573236341 by.002828021832; M+C n30=1.376580601317 worse than current B²1.374969912102; M² n42=1.893795620336. Propagate current M; w1/w2/w4 verify.
5. Track Rphi≥R2 strict gap.343318803;b* margin.894781407 positive;Iq ratio21.935658391; no Rphi≤0/all-n. No finite-only Θ claim.

## Files

- `scripts/01_probe78.py` → `outputs/01_probe78.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** current n21 D7721 canonical pivots[0,1,2,3,4,7,11],free14,degrees98,rank7,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617,gap.343318802971426,per.045090372865,b* margin.894781406594,Iq20.770826894880,ratio21.935658390838,sign stab2/orbit1048576;full EC/Elog/Ephi/h. **vs ordered D7633:** Rphi−.012513682732,R2−.006258108906,RJ−.019010320972,Rfull+.025968170996,Ea−.044235477166,target−.026048618351;different nonproduct D7721. **Local60:**27 valid,1 equal,26 worse,none lower;best distinct.961376732831;min local R2 base equal,distinct min.620080389515. **All210 swaps from current:** no lower(best[9,10] tied);greedy chain stops step0;random10 min1.196943464227;current single-swap local optimum. **Limits:** no two-swap/deeper order/anneal/shear yet;additive implications not rerun;no Rphi≤0/all-n;no finite-only Θ claim;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
