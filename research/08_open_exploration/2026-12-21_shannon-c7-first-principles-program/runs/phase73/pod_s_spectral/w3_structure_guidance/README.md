# Pod S / W3 Phase 73 — structure/theory/local probes for CURRENT n21 D7317 .969450504133; **order swap [4,5] lowers to .968912503362**

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase73, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase73/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-73 complete; D7317 reproduced D7317,rank7,pivots[0,1,2,3,4,8,12],hitting823542 bad0; full EC/Elog/Ephi/h; sign orbit1048576; local60:34 valid,3 equal,31 worse Rphi,none lower; **NEW n21 ordered record from w1 order hillclimb: Rphi=.967705039632162,R2=.6110491316828526,RJ=.4487898937190815,Rfull−.41908259929044966,D7317,rank7,hitting823542 bad0; perm begins [0,2,3,1,5,4,6,7,...]; w2 swap[4,5] .9689125033622359 was intermediate**; b* margin .898367659032; no Rphi≤0; no all-n proof |

## 0. D7317 reproduced / profile

K21 identity RREF rows as given; pivots [0,1,2,3,4,8,12]; free [5,6,7,9,10,11,13,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=**98**). rank7; **rank first9=6, last12=7 ⇒ MI(9|12)=(6+7−7)ln7=6ln7** (nonproduct standalone; MI(10|11)=6ln7 too); zero columns0; hitting823542 bad0. Sign flips ±1: exact stabilizer **2** (identity, global−1) ⇒ orbit 2^21/2=**1048576**; quotient RREF+sign.

Reproduced via PodE n21_lib full MITM/trie:
* **D=7317**, Z=7.832192218161074, E[a]=7.405797397545261, target=4.360997153261568, Cfull=.01941101570975692; **Rphi=.9694505041325705**, **R2=.6109684990837678**, RJ=.44879245656571154, Rfull=−.41908259929044833; **gap=.358482005049**; per-symbol .046164309721.
* EC=[.50941793,.55177639,.55917928,.53315006,.55904808,.54653727,.60419461,.89801130,.68298514,.86803886,1,.98950734,1,1,1,1,1,1,1,1,1]: levels1–10,12 nondegenerate; **levels11,13–21 deterministic (10 levels)**; near-det level8 .898011, level12 .989507, level9 .868039.
* Elog=[.67448652,.59461284,.58358144,.63004019,.58313748,.61087887,.52056091,.13946837,.44019551,.18116359,0,.01383993,0…] sum=4.971965652345.
* Ephi=[.68369946,.64043789,.63221715,.66060988,.63274318,.66398078,.59918674,.14841276,.45914920,.19484033,0,.01517029,0…] sum=5.330447657394.
* gap Eφ−E(−lnC)=[.00921294,.04582504,.04863571,.03056969,.04960570,.05310190,.07862584,.00894439,.01895369,.01367674,0,.00133036,0…] sum=.358482005049.
* h=Eφ−Epnz L=[.49288158,.47258045,.46688156,.48236057,.46740759,.42387003,.37180860,**−.05135385**,.18448649,**−.05591817,−.23017551,−.22652690,−.15001235,−.15001235,−.27643581,−.29257844,−.17470088,−.19976661,−.22737814,−.15001235,−.20795500**]; sum=.969450504133=Rphi. Negative levels8,10–21; positive1–7,9.
* **b* margin (Phase54 β, using EC/E[C²]) = .898367659032>0**; sumln=−4.971965652345; no universal/all-n proof.
* **Iq=20.823502485920** (=14ln7−lnZ−target), ratio **21.479696381768**.

## 1. New n21 order candidate found by all210 swaps

All 210 single transpositions of the 21 coordinates were evaluated exactly on D7317 (target/D/Rfull invariant):
* **Best swap [4,5] (0-index coordinates 4↔5): Rphi=.9689125033620023, R2=.6110452716246026, RJ=.4487823898030996, Rfull=−.41908259929044833, E[a]=7.405797397545261, target4.360997153261568, Cfull=.01941101570975692, D=7317,rank7; improvement over current .9694505041325705 = .000538000771; improves old n21 D6207 .9726393666136804 by .003726863252.**
  * Independently verified by direct K21[:,perm] (perm swapping cols4,5) evaluate: RREF pivots [0,1,2,3,5,8,12], rank7, hitting823542 bad0, D7317, identical Rphi/R2/RJ/Rfull to print precision. This is a genuine coordinate-order-only improvement (same subspace D, different permutation); candidate new n21 record .9689125033620023 (subject to parent/w5 full audit).
* Min R2 over swaps: swap [6,10] Rphi=1.016854954317,R2=.403821165220 (R2 much lower, Rphi cost).
* Worst swap Rphi in JSON; all other209 swaps > best; identity .9694505 second? (JSON best then presumably identity or others); random10 full orders min Rphi **1.179856813**, all worse. Local coordinate swap [4,5] is productive; continue adjacent/local order hillclimb/DP around swapped order, not random reorder.


**LATEST w1 order-hillclimb record (parent update, after our all210 swap scan):** w1 found **Rphi=.967705039632162**, **R2=.6110491316828526**, RJ=.4487898937190815, Rfull=−.41908259929044966, **D7317, rank7, hitting823542 bad0**, coordinate order perm begins `[0,2,3,1,5,4,6,7,...]` (full permutation in w1 record). This **beats the swap[4,5] candidate .9689125033622359** (w2 intermediate) by .0012074637300739 and beats base identity .9694505041325705 by .0017454645004085 and old n21 D6207 .9726393666136804 by .0049343269815184. Same subspace D7317/rank/hitting; target/Rfull/D invariant; order-only improvement. w1/w2 own the record; w5 should seal .967705039632162.

## 2. Local single-entry probe

60 random single-entry changes in free columns [5,6,7,9,10,11,13,14,15,16,17,18,19,20], rows0..6, new value≠old; full MITM D rebuild + hitting823542:
* **34/60 hitting-valid (56.7%)**, 26 invalid; valid D range5945–8125.
* **None lowers Rphi below .969450504133.** 3 valid are symmetry/equal (D7317,same Rphi/R2): trial27/31 `[1,20]3→4`, trial46 `[5,10]2→5`.
* Remaining31 strictly worse Rphi **.989402568063–1.368908685561**; best distinct:
  * trial24 `[0,7]1→3`, D7317, Rphi **.989402568063**, R2 .607883773945, Rfull−.352874017872;
  * trial15 `[5,7]0→1`, D7345, Rphi .993716051917, R2 .638610210810, Rfull−.487720642408;
  * trial5 `[5,7]0→6`, D7361, Rphi .995403800643;
  * trial0 `[3,18]0→5`, D7345, Rphi .998591469586.
* Min local **R2 .455638307423** at trial25 `[4,13]0→5`, D5945, but Rphi1.041478337; local moves trade Rphi for R2.
* Immediate single-entry neighborhood has no lower; order swap is the productive learned direction; multi-entry/anneal/uphill needed for more.

## 3. Compare old n21 D6207 / mechanism

Old n21=N⊕L3 D6207: Rphi .9726393666136804,R2 .6022595675936267,RJ .452801437160232,target4.195111018013183,Rfull−.2848833361462903,Ea7.124091387305716,Cfull.020035938722389516,gap .370379799020,D6207 product MI0.
New D7317 (base order): Rphi .9694505041325705,R2 .6109684990837678,RJ .44879245656571154,target4.360997153261568,Rfull−.41908259929044833,Ea7.405797397545261,Cfull.01941101570975692,gap .358482005049; after swap Rphi .9689125033620023,R2 .6110452716246026,RJ .4487823898030996,target/Rfull same.
* target gain new−old=.165886135248; Ephi sum new5.330447657394−old5.167750384627=.162697272767 ⇒ target gain>Ephi gain ⇒ Rphi lower by .003188862481 (base); after swap more.
* Elog sum new4.971965652345−old4.797370585607=.174595066739 > target gain ⇒ R2 higher by .008708931491; gap shrinks .011897793971; Rfull more negative−.134199263144; Ea+.281706010240; D7317>6207. New is nonproduct standalone MI6ln7 (not product); R2 worse than old; Rphi/Rfull better.

## 4. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; base gap .358482005049; strict (nonuniform EC/near-det levels); equality iff uniform conditionals.
* **b* margin .898367659032>0** (computed EC/E[C²]); no universal/all-n lower proof.
* Iq=20.823502485920, ratio21.479696381768; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; negatives8,10–21 offset positives1–7,9; weighted Rphi .969451>0; no candidate; Rphi≤0⇒R2≤0; no all-n proof.
* n21 below n9 absolute .429682791149 needs **.539767712984 (55.68%)** cut from base .969450504133; after swap .539229712213 (55.65%); no theorem forbids/no evidence. Per-symbol .046164309721 (new) vs old .046316160315 vs n9 .047742532 vs n18 N .045563817; new best n21 per-symbol.
* All-n proof absent; finite evidence only.

## 5. Guidance for w1/w2/w4

1. **Take swapped order [4,5] candidate .968912503362 as new sealed n21 Rphi record** (if w5 confirms) and run local order hillclimb/DP around it: adjacent swaps, insertion/reversal, targeted swaps of coordinates affecting near-det/deterministic levels; all210 one-swaps already scanned; next two-swap/local SA/hillclimb.
2. **Deep multi-entry/anneal from D7317** (base or swapped order): single-entry valid moves mostly raise Rphi (31/34); accept uphill/anneal; target near-det/EC reshaping: nondeg1–10,12, near-det8 .898011,12 .989507,9 .868039; deterministic11,13–21; h negatives8,10–21, positives1–7,9; aim target gain>Ephi gain (as new vs old: target+.165886 vs Ephi+.162697 while R2+.008709/gap−.011898).
3. Nonproduct shears/twists/row adds/crossover from D7317; Hitting823542; full MITM fast. Candidate line-like degrees/pivots [0,1,2,3,4,8,12]; D7317 nonproduct MI6ln7.
4. Order remains cheap lever: swap [4,5] gained .000538; minR2 swap [6,10] .403821 at Rphi1.016855; random full orders much worse (min1.179857), so local structure around identity is key.
5. Track Rphi≥R2 strict gap .358482, b* margin .898368 positive, Iq ratio21.479696; no Rphi≤0/all-n. No finite-only Θ claim.

## 6. Files

* `scripts/01_n21_probe.py` → `outputs/01_n21_probe.json` — full D7317 stats/EC/Elog/Ephi/EC2/Epnz/h/gap/b*/Iq, ranks, sign stabilizer/orbit,60 local mutations (34 valid), all210 swaps,10 random orders; includes swapped-order best candidate and identity base.
* Copy/summary of Phase72 w1 final candidate context not copied; used n21_lib read-only.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** D7317 rank7,pivots[0,1,2,3,4,8,12],free14,degrees98,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7317,Z7.832192218161074,Rphi .9694505041325705,R2 .6109684990837678,RJ .44879245656571154,Rfull−.41908259929044833,Ea7.405797397545261,target4.360997153261568,Cfull.01941101570975692,gap.358482005049,per.046164309721,b* margin.898367659032,Iq ratio21.479696381768,sign stab2/orbit1048576. **Order candidate:** swap[4,5] Rphi **.9689125033620023**,R2 .6110452716246026,RJ .4487823898030996,Rfull same,D7317,rank7,hitting verified via K permute; improves base/old. **Local60:**34 valid,3 equal,31 worse,none lower; best distinct .989402568063; minR2 .455638307423 at Rphi1.041478337. **Limits:** no deeper order/anneal/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
