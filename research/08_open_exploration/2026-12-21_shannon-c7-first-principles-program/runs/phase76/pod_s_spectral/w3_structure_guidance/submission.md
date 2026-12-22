# W3 Phase-76 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase76, tree-6be26c8968d658d3). **Scope:** only `runs/phase76/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Current n21new D7633 reproduced/full EC profile

K21 rows given; canonical RREF pivots[0,1,2,3,4,5,13],free[6,7,8,9,10,11,12,14,15,16,17,18,19,20] (14 free;RREF degrees7×14=98); rank7; rankA9=6,B12=7 ⇒MI(9|12)=6ln7 (MI10|11=6ln7); zero cols0; hanging823542 bad0; sign stab2/orbit1048576.
PodE n21_lib full MITM: **D7633**,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179;**Rphi.9606797317418057**,**R2.6198393001165323**,RJ.43623425454101294,Rfull−.4941434901343822; **gap.340840431625273**; per**.045746653892**.
EC=[.50941793,.55917868,.53311510,.52622549,.55914359,.54591002,.60808885,.89931446,.74077834,.86244612,.89503166,1,1,1,1,1,1,1,1,1,1]: levels1–11 nondeg; levels12–21 deterministic(10); near-det8 .899314,11 .895032,9 .740778,10 .862446.
Elog=[.67448652,.58358176,.63006727,.64212156,.58307949,.61136048,.51631000,.13728422,.35511404,.18485084,.14130450,0…] sum5.059560662769.
Ephi=[.68369946,.63221798,.65944361,.66666856,.63263293,.66157372,.59764050,.14640816,.37122499,.19641920,.15247198,0…] sum5.400401094394.
gap=[.00921294,.04863623,.02937635,.02454700,.04955343,.05021324,.08133050,.00912394,.01611095,.01156837,.01116749,0…] sum.340840431625.
h=[.49288158,.46688239,.48119430,.48520863,.46729734,.48687283,.37026236,−.05335845,.09656228,−.04315048,−.09828651,−.24169719,−.27643581,−.15001235,−.15001235,−.19976661,−.27361778,−.29257844,−.15001235,−.22737814,−.23017551]; sum=Rphi; negatives8,10–21; positives1–7,9.
**b* margin=.902830752884>0**; **Iq=20.744778276529**,ratio**21.593854425259**.

## 2. Comparisons/mechanism

**vs ordered D7317 .967705039632162:** Rphi lower by**.007025307890**; R2 higher+.008790168434(.619839300117 vs.611049131683); gap lower−.015815476324(.340840431625 vs.356655907949); target+.078724209390(4.439721363 vs4.360997153),Ea+.133688586472,Rfull more negative−.075060890844(−.494143490 vs−.419082599),D7633 vs7317. Ephi sum5.400401094394 vs5.328702192894(+.0716989015); target gain.0787242094>Ephi gain⇒Rphi lower. Elog sum5.059560662769 vs4.972046284944(+.0875143778)>target⇒R2 higher. Different nonproduct subspace D7633 (not order-only); Rphi lower,R2 worse,Rfull more negative.
**Parent context vs previous D7633 .964476:** current Rphi.960679732 improves**.0037969**; R2.619839300 vs.622487 lower.002648; Rfull same−.494143,target/Ea same—gain came from edit/order EC alignment, not target increase; previous EC not recomputed here.
per-symbol.045746654 beats ordered D7317 .046081192, above N.045563817, below B.045832330. Gap lower than D7317 ordered/oldD6207; R2 higher than both; Rphi lower because target gain exceeds entropy cost.

## 3. Local single-entry probe (current K21)

60 random single-entry changes free cols,rows0..6,new≠old; full MITM/hitting823542:
- **30/60 hitting-valid(50%)**,30 invalid; valid D6185–8539.
- **None lowers Rphi below .960679732.** 1 valid symmetry/equal (D7633,same): trial22 [3,9]3→4.
- Remaining29 worse Rphi**.960993003397–1.260752190223** (very tight best distinct +.00031327):
  * trial31 [3,18]6→3,D7633,Rphi**.9609930033974079**,R2.619849892751,Rfull−.494145858661; trial33 [2,12]5→2,D7633,.9609930033974088 tied.
  * next trial6 [2,18]0→5,D7573,.977984481442,R2.635201027652; trial44 [3,15]0→5,D7655,.980777611111; trial52 [0,18]0→2,D7633,.985184827858,R2.605346614355.
- Min local **R2.443062139290** at trial32 [4,18]2→0,D6185,Rphi1.036466758218; local moves trade Rphi/R2.
- Immediate single-entry no lower.

## 4. All210 swaps + multi-step hillclimb from current order

All210 single transpositions exact on D7633:
- **Best swap[11,12] Rphi=.9606797317418057,R2=.6198393001165323 — equal current (symmetry/equivalence), no lower. Current record strict local optimum vs all210 single swaps.**
- Greedy iterative swap hillclimb from current: step0 best[11,12] tied, no improving swap, chain stops; no multi-step gain from single-swap descent.
- Random10 full orders minRphi**1.271560246506**, all much worse.
- Next moves: two-swap combos/insertion/reversal/block moves or uphill SA; current single-swap neighborhood flat/tied-only at best.

## 5. Bounds/Rphi≤0/limits

Rphi≥R2 strict gap.340840431625; equality iff uniform conditionals; nonuniform EC ⇒strict.
b* margin current.902830752884>0; edits/order alter EC/EC2 slightly; positive; no universal/all-n proof.
Iq20.744778276529,ratio21.593854425259; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; negatives8,10–21 offset positives1–7,9; Rphi.960680>0; no candidate; Rphi≤0⇒R2≤0.
n21 below n9 .429682791149 needs**.530996940593(~55.27%)** cut from current .960679732; no theorem/no evidence. per-symbol.045746654 vs n9.047742532 vs N.045563817. No all-n; finite only.

## 6. Guidance w1/w2/w4

1. Current D7633 record strict local optimum over all210 single swaps and all60 single-entry probes (no lower; closest distinct +.000313). Continue two-swap/insertion/reversal/block order moves/uphill SA; multi-entry edits/row adds/crossover/hitting repair from D7633; previous D7633 .964476→current .9606798 gain from edit/order alignment with target/Rfull same.
2. Target near-det reshaping: nondeg1–11,near-det8 .899314,11 .895032,9 .740778,10 .862446; deterministic12–21; h negatives8,10–21,positives1–7,9. Current lower Rphi via target gain>Ephi gain while R2 higher; seek further Ephi reduction vs target.
3. Nonproduct shears/twists/row replacements from D7633; hitting823542; full MITM fast. D7633 nonproduct MI6ln7.
4. Product M+L n24=1.1131703946954552 uses current M; any M improvement propagates to n24 (and M+F/M+C/M²); N best per-symbol.045563817; M second.045746654.
5. Track Rphi≥R2 strict gap.340840432,b* margin.902830753 positive,Iq ratio21.593854425; no Rphi≤0/all-n. No finite-only Θ claim.

## Files

- `scripts/01_probe76.py` → `outputs/01_probe76.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** current n21new D7633 rank7,pivots[0,1,2,3,4,5,13],free14,degrees98,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179,Rphi.9606797317418057,R2.6198393001165323,RJ.43623425454101294,Rfull−.4941434901343822,gap.340840431625,per.045746653892,b* margin.902830752884,Iq20.744778276529,ratio21.593854425259,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **vs ordered D7317:** Rphi−.007025307890,R2+.008790168434,gap−.015815476324,target+.078724209390; new subspace D7633. **Local60:**30 valid,1 equal,29 worse,none lower; best distinct.960993003397; minR2.443062139290 at Rphi1.036466758218. **All210 swaps from current:** no lower (best[11,12] tied current); greedy chain stops step0; random10 min1.271560246506; current single-swap local optimum. **Limits:** no two-swap/anneal/row-add/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
