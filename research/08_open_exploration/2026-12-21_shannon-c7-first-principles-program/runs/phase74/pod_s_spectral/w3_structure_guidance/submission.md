# W3 Phase-74 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase74, tree-6be26c8968d658d3). **Scope:** only `runs/phase74/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.


**PHASE74 UPDATE (parent, pending validation): w1 b SA candidate Rphi=.9650877001559088,R2=.6225928984444957,D7633, beating validated ordered .967705039632162 by .0026173394762532; pending w5 validation. Ordered probe .967705039632 is last validated record; candidate not probed by w3.**

## 1. Ordered record reproduced/EC profile

Given ordered K21 rows; canonical RREF **pivots[0,1,2,3,5,8,12]**, free[4,6,7,9,10,11,13,14,15,16,17,18,19,20] (14; RREF degrees7×14=98); rank7; rankA9=6,B12=7 ⇒MI=6ln7; zero cols0; hitting823542 bad0; sign stabilizer exact2/orbit2^21/2=**1048576**.
PodE n21_lib full MITM: D**7317**,Z7.832192218161074,Ea7.4057973975452605,target4.360997153261567,Cfull.01941101570975692; **Rphi.9677050396321514** (w1 .967705039632162 diff~1e−14),**R2.6110491316828552** (w1 .6110491316828526),**RJ.4487898937206518** (w1 .4487898937190815),Rfull−.41908259929044744(w1−.41908259929044966); **gap.356655907949296**; per-symbol.046081192363.
EC=[.50941793,.55917868,.53311510,.55180902,.54640053,.55919361,.60419461,.89801130,.68298514,.86803886,1,.98950734,1,1,1,1,1,1,1,1,1]: nondeg1–10,12; deterministic11,13–21(10); near-det8 .898011,12 .989507,9 .868039.
Elog=[.67448652,.58358176,.63006727,.59458932,.61104988,.58304324,.52056091,.13946837,.44019551,.18116359,0,.01383993,0…] sum4.972046284944.
Ephi=[.68369946,.63221798,.65944361,.64039587,.66303286,.63315309,.59918674,.14841276,.45914920,.19484033,0,.01517029,0…] sum5.328702192894.
gap=[.00921294,.04863623,.02937635,.04580655,.05198298,.05010985,.07862584,.00894439,.01895369,.01367674,0,.00133036,0…] sum.356655907949.
h=[.49288158,.46688239,.48119430,.47253843,.42292212,.46781750,.37180860,−.05135385,.18448649,−.05591817,−.23017551,−.22652690,−.15001235,−.15001235,−.27643581,−.29257844,−.17470088,−.19976661,−.22737814,−.15001235,−.20795500]; sum=Rphi; negatives8,10–21; positives1–7,9.
**b* margin ordered=.898358600091>0** (base order .898367659032; slight order dependence via EC/E[C²]); **Iq=20.823502485920** order-invariant; **ordered ratio=21.518439641314** (base ratio21.479696381768; task's quoted21.479696 was base).

## 2. vs base order

Base identity (Phase73): Rphi.9694505041325705,R2.6109684990837678,RJ.44879245656571154,Rfull−.41908259929044833,target4.360997153261568,gap.358482005049; target/Ea/Rfull/D/Z invariant.
Ordered Δ: **Rphi−.0017454645004085**; **R2+.0000806325990874**; **gap−.0018260970995051**; Elog sum4.971965652345→4.972046284944(+.000080632599); Ephi sum5.330447657394→5.328702192894(−.001745464500); target fixed ⇒Rphi lower,Elog slightly higher⇒R2 higher,gap shrinks. vs old product n21 D6207 .9726393666136804 ordered improves**.0049343269815184**.

## 3. Local single-entry probe (ordered free cols)

60 random single-entry changes in free cols,rows0..6,new≠old; full D rebuild/hitting823542:
- **28/60 hitting-valid(46.7%)**,32 invalid; valid D5945–8067.
- **None lowers Rphi below .967705039632.** 2 valid symmetry/equal (D7317,same): [2,11]3→4 and [5,10]2→5.
- Remaining26 worse Rphi **.987459060098–1.302065971297**; best distinct trial24 [0,7]1→3,D7317,Rphi**.987459060098**,R2 .607996445444,Rfull−.352874017872; next trial15 [5,7]0→1,D7345,.993366947379,R2.638892319037; trial5 [5,7]0→6,D7361,.995473068632; trial48 [4,18]0→5,D6921,1.011400929374,R2.538619991196.
- Min local **R2 .455744042588** at trial25 [4,13]0→5,D5945,Rphi1.040157856379; local moves trade Rphi/R2.
- Single-entry neighborhood no lower.

## 4. All210 swaps from ordered record

All210 transpositions of ordered21 coords via exact order_stats (D7317,target/Rfull invariant):
- **Best swap [10,11] gives Rphi.9677050396321514,R2.6110491316828552 — equal to ordered base (symmetry/equivalence), no lower. Ordered record is strict local optimum vs all single swaps.**
- Min R2 swap [6,10]: Rphi1.015109489816,R2.403901797820. Worst swap[1,15]: Rphi1.334130868654,R2.839557930304.
- Random10 full orders minRphi**1.276419273473**, all worse.
- Ordered record (w1 order hillclimb) supersedes swap[4,5] intermediate .9689125033622359; all one-swap neighbors from ordered exhausted no gain. Deeper two-swap/insertion/reversal/hillclimb still possible.

## 5. Bounds/Rphi≤0/limits

Rphi≥R2 strict gap.356655907949; equality iff uniform conditionals. b* margin ordered.898358600091>0; base.898367659032>0; no universal/all-n lower.
Iq20.823502485920, ratio ordered21.518439641314; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; negatives8,10–21 offset positives1–7,9; ordered Rphi.967705>0; no candidate; Rphi≤0⇒R2≤0; no all-n.
n21 below n9 .429682791149 needs**.538022248483(≈55.60%)** cut from ordered .967705039632; per-symbol.046081192363 vs n9.047742532 vs N.045563817; no theorem/no evidence. No all-n proof; finite only.

## 6. Guidance w1/w2/w4

1. Ordered record is strict local optimum over all210 single swaps; pursue two-swap/insertion/reversal/block order hillclimb/DP beyond one-swap; order cheap lever behind all recent n21 gains (swap[4,5] .9689125→hillclimb .9677050).
2. Deep multi-entry/anneal from ordered D7317: single-entry valid mostly raise Rphi(26/28); accept uphill/anneal/row adds/crossover; target near-det8 .898011,12 .989507,9 .868039; deterministic11,13–21; h negatives8,10–21, positives1–7,9; ordered Rphi lower via Ephi sum−.001745 while Elog+ .000081/target fixed (R2+.000081,gap−.001826).
3. Nonproduct shears/twists/row replacements from ordered K21; hitting823542; MITM fast; order reallocates EC levels2–6; similar moves may yield further small gains.
4. Track Rphi≥R2 gap.356655908,b* margin.898358600091>0,Iq ratio21.518439641314; no Rphi≤0/all-n. No finite-only Θ claim.

## Files

- `scripts/01_ordered_probe.py` → `outputs/01_ordered_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** ordered record canonical RREF pivots[0,1,2,3,5,8,12],free14,degrees98,rank7,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7317,Z7.832192218161074,Ea7.4057973975452605,target4.360997153261567,Cfull.01941101570975692,Rphi.9677050396321514,R2.6110491316828552,RJ.4487898937206518,Rfull−.41908259929044744,gap.356655907949,per.046081192363,b* margin.898358600091,Iq20.823502485920,ratio21.518439641314,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **vs base:** Rphi−.001745464500,R2+.000080632599,gap−.001826097099; target/Ea/Rfull/D invariant. **Local60:**28 valid,2 equal,26 worse,none lower;best distinct.987459060098;minR2.455744042588 at Rphi1.040157856379. **All210 swaps from ordered:** no lower(best[10,11] tied same);minR2 swap[6,10].403901797820 at Rphi1.015109489816; ordered single-swap local optimum. **Limits:** no two-swap/deeper order/anneal/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
