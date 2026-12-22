# W3 Phase-73 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase73, tree-6be26c8968d658d3). **Scope:** only `runs/phase73/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D7317 reproduced / structure

K21 identity RREF rows as given; pivots[0,1,2,3,4,8,12]; free[5,6,7,9,10,11,13,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=**98**). rank7; **rankA9=6, last12=7 ⇒ MI(9|12)=(6+7−7)ln7=6ln7** (MI10|11 also6ln7; nonproduct standalone); zero cols0; hitting823542 bad0. Sign flips ±1: exact stabilizer **2** (identity, global−1) ⇒ orbit2^21/2=**1048576**.

PodE n21_lib full MITM/trie reproduction: **D=7317**,Z7.832192218161074,Ea7.405797397545261,target4.360997153261568,Cfull.01941101570975692,**Rphi.9694505041325705**,**R2.6109684990837678**,RJ.44879245656571154,Rfull−.41908259929044833; **gap.358482005049**; per.046164309721.
EC=[.50941793,.55177639,.55917928,.53315006,.55904808,.54653727,.60419461,.89801130,.68298514,.86803886,1,.98950734,1,1,1,1,1,1,1,1,1]: levels1–10,12 nondeg; **levels11,13–21 deterministic(10)**; near-det8 .898011,12 .989507,9 .868039.
Elog=[.67448652,.59461284,.58358144,.63004019,.58313748,.61087887,.52056091,.13946837,.44019551,.18116359,0,.01383993,0…] sum4.971965652345.
Ephi=[.68369946,.64043789,.63221715,.66060988,.63274318,.66398078,.59918674,.14841276,.45914920,.19484033,0,.01517029,0…] sum5.330447657394.
gap per level=[.00921294,.04582504,.04863571,.03056969,.04960570,.05310190,.07862584,.00894439,.01895369,.01367674,0,.00133036,0…] sum.358482005049.
h=[.49288158,.47258045,.46688156,.48236057,.46740759,.42387003,.37180860,−.05135385,.18448649,−.05591817,−.23017551,−.22652690,−.15001235,−.15001235,−.27643581,−.29257844,−.17470088,−.19976661,−.22737814,−.15001235,−.20795500]; sum=Rphi; negatives8,10–21; positives1–7,9.
**b* margin=.898367659032>0**; **Iq=20.823502485920**,ratio**21.479696381768**.

## 2. NEW n21 ordered record: swap[4,5] on D7317

All210 single coordinate transpositions evaluated exactly on D7317 (D/target/Rfull invariant):
- **swap [4,5] (0-index coords4↔5): Rphi=.9689125033622359 (w1/w2; our n21_lib .9689125033620023 diff~2.3e−13 rounding), R2=.6110452716250192 (ours .6110452716246026 diff4.1e−13), RJ≈.448782389803, Rfull−.41908259929044833, Ea7.405797397545261,target4.360997153261568,Cfull.01941101570975692,D7317,rank7,hitting823542 bad0.**
- **Beats current D7317 identity .9694505041325705 by .0005380007703; beats old n21 D6207 .9726393666136804 by .003726863251.** New n21 ordered record (w1/w2 independently found; our all210 swap scan found same swap[4,5]).
- Independently verified by direct K21[:,perm] evaluate (swap cols4,5): RREF pivots[0,1,2,3,5,8,12],rank7,hitting823542 bad0,D7317,Rphi/R2/RJ/Rfull matching listed values (ours within rounding).
- Min R2 over swaps: swap[6,10] Rphi1.016854954317,R2.403821165220 (R2 much lower at Rphi cost). Random10 full orders minRphi1.179856813 (all worse). Identity/swap[4,5] are local order optimum region; continue local order hillclimb/DP around swapped order.
- This is coordinate-order only: same subspace D7317/rank/hitting; target/Rfull unchanged.

**LATEST w1 order-hillclimb record (parent update, after our swap scan): Rphi=.967705039632162, R2=.6110491316828526, RJ=.4487898937190815, Rfull=−.41908259929044966, D7317, rank7, hitting823542 bad0; perm begins [0,2,3,1,5,4,6,7,...].** This beats swap[4,5] .9689125033622359 (w2 intermediate) by .0012074637300739 and base .9694505041325705 by .0017454645004085 and old D6207 .9726393666136804 by .0049343269815184; same D7317/rank/hitting; target/Rfull invariant. w1/w2 own final ordered record; w5 seal .967705039632162.

## 3. Local single-entry probe on D7317 base order

60 random single-entry changes in free cols, rows0..6, new≠old; full MITM D rebuild+hitting823542:
- **34/60 hitting-valid (56.7%)**,26 invalid; valid D5945–8125.
- **None lowers Rphi below base .969450504133.** 3 valid symmetry/equal (D7317,same Rphi/R2): [1,20]3→4 (twice), [5,10]2→5.
- Remaining31 strictly worse Rphi **.989402568063–1.368908685561**. Best distinct: trial24 [0,7]1→3,D7317,Rphi**.989402568063**,R2 .607883773945,Rfull−.352874017872; next trial15 [5,7]0→1,D7345,.993716051917,R2.638610210810; trial5 [5,7]0→6,D7361,.995403800643; trial0 [3,18]0→5,D7345,.998591469586.
- Min local **R2 .455638307423** at trial25 [4,13]0→5,D5945, but Rphi1.041478337; local moves trade Rphi up for R2 down.
- Single-entry neighborhood has no lower; order swap productive; multi-entry/anneal/uphill needed for more.

## 4. Compare old n21 D6207 / mechanism

Old n21=N(D2069)⊕L3 D6207: Rphi.9726393666136804,R2.6022595675936267,RJ.452801437160232,target4.195111018013183,Rfull−.2848833361462903,Ea7.124091387305716,Cfull.020035938722389516,gap.370379799020,product MI0.
New D7317 base: Rphi.9694505041325705,R2.6109684990837678,RJ.44879245656571154,target4.360997153261568,Rfull−.41908259929044833,Ea7.405797397545261,Cfull.01941101570975692,gap.358482005049; swapped Rphi.9689125033622359,R2.6110452716250192,RJ~.4487823898,target/Rfull same.
- target gain new−old=.165886135248; Ephi sum new5.330447657394−old5.167750384627=.162697272767 ⇒target gain>Ephi gain ⇒Rphi lower .003188862481 base (swapped more).
- Elog sum new4.971965652345−old4.797370585607=.174595066739>target ⇒R2 higher .008708931491; gap shrinks .011897793971; Rfull more negative−.134199263144; Ea+.281706010240; D7317>6207. New nonproduct MI6ln7; R2 worse than old but Rphi/Rfull better.

## 5. Bounds/Rphi≤0/limits

Rphi≥R2 strict base gap.358482005049; equality iff uniform conditionals. b* margin.898367659032>0 computed using EC/E[C²]; no universal/all-n proof.
Iq20.823502485920,ratio21.479696381768; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; negatives8,10–21 offset positives1–7,9; Rphi.96945>0; no candidate; Rphi≤0⇒R2≤0; no all-n.
n21 below n9 .429682791149 needs**.539767712984(55.68%)** cut from base; after swap .539229712213(55.65%); no theorem/no evidence. per-symbol .046164309721 base/new best n21; after swap .046138690? (approx .968912503362/21); vs n9 .047742532 vs N .045563817.
All-n absent; finite evidence only.

## 6. Guidance w1/w2/w4

1. Latest w1 order-hillclimb record **.967705039632162** (perm begins [0,2,3,1,5,4,6,7,...]) supersedes our swap[4,5] .9689125033622359 intermediate; w5 seal .967705039632162. Continue local order hillclimb/DP/insertion/reversal around w1 perm; all210 one-swaps around identity already scanned; w1 found further improvement.
2. Deep multi-entry/anneal from D7317: single-entry valid mostly raise Rphi(31/34); accept uphill/anneal; target near-det8 .898011,12 .989507,9 .868039; h negatives8,10–21, positives1–7,9; aim target gain>Ephi gain (new vs old target+.165886>Ephi+.162697 while R2+.008709/gap−.011898).
3. Nonproduct shears/twists/row adds/crossover from D7317; hitting823542; full MITM; coordinate order cheap lever (swap gain.000538; minR2 swap[6,10].403821 at Rphi1.016855; random full orders worse min1.179857).
4. Track Rphi≥R2 strict gap.358482,b* margin.898368 positive,Iq ratio21.479696; no Rphi≤0/all-n. No finite-only Θ claim.

## Files

- `scripts/01_n21_probe.py` → `outputs/01_n21_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** D7317 rank7,pivots[0,1,2,3,4,8,12],free14,degrees98,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7317,Z7.832192218161074,Rphi.9694505041325705,R2.6109684990837678,RJ.44879245656571154,Rfull−.41908259929044833,Ea7.405797397545261,target4.360997153261568,Cfull.01941101570975692,gap.358482005049,per.046164309721,b* margin.898367659032,Iq ratio21.479696381768,sign stab2/orbit1048576. **Order record:** swap[4,5] Rphi**.9689125033622359**,R2.6110452716250192,RJ≈.448782389803,Rfull same,D7317,rank7,hitting verified; beats base .0005380007703 and old D6207 .003726863251. **Local60:**34 valid,3 equal,31 worse,none lower;best distinct.989402568063;minR2.455638307423 at Rphi1.041478337. **Limits:** no deeper order/anneal/shear; no Rphi≤0/all-n; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
