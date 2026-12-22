# Pod S / W3 Phase 74 — ordered n21 D7317 record .967705039632: per-level EC/Elog/Ephi/h, local probe, all210 swaps from ordered order, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase74, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase74/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-74 complete; **PENDING w1 b SA candidate Rphi .9650877001559088,R2 .6225928984444957,D7633 beats ordered by .0026173394762532 (pending validation)**; ordered record reproduced .9677050396321514/.967705039632162; canonical RREF pivots[0,1,2,3,5,8,12],free14,degrees98,rankA9=6,B12=7,MI6ln7; full EC/Elog/Ephi/h; gap.356655907949; local60:28 valid,2 equal,26 worse,none lower; **all210 swaps from ordered: no improvement (best [10,11] tied same Rphi)**; minR2 swap[6,10].403901798 at Rphi1.01510949; b* margin.898358600091>0; Iq ratio21.51843964; no Rphi≤0; no all-n proof |

## 0. Ordered record reproduced / canonicalization

Given ordered K21 rows; RREF canonical rows yield **pivots [0,1,2,3,5,8,12]**, free columns [4,6,7,9,10,11,13,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=**98**); rank7; **rank first9=6,last12=7 ⇒ MI(9|12)=6ln7** (MI(10|11)=6ln7); zero columns0; hitting823542 bad0. Sign stabilizer exact **2** (identity/global−1) ⇒ orbit 2^21/2=**1048576**; quotient RREF+sign.

PodE n21_lib full MITM/trie reproduction:
* **D=7317**, Z=7.832192218161074, E[a]=7.4057973975452605, target=4.360997153261567, Cfull=.01941101570975692; **Rphi=.9677050396321514** (w1 record .967705039632162; diff ~1e−14 rounding), **R2=.6110491316828552** (w1 .6110491316828526), **RJ=.4487898937206518** (w1 .4487898937190815), Rfull=−.41908259929044744 (w1 −.41908259929044966); **gap=.356655907949296**; per-symbol .967705039632/21=**.046081192363**.
* EC (ordered)=[.50941793,.55917868,.53311510,.55180902,.54640053,.55919361,.60419461,.89801130,.68298514,.86803886,1,.98950734,1,1,1,1,1,1,1,1,1]: nondeg levels1–10,12; deterministic levels11,13–21 (10 deterministic); near-det level8 .898011,12 .989507,9 .868039.
* Elog=[.67448652,.58358176,.63006727,.59458932,.61104988,.58304324,.52056091,.13946837,.44019551,.18116359,0,.01383993,0…] sum=4.972046284944.
* Ephi=[.68369946,.63221798,.65944361,.64039587,.66303286,.63315309,.59918674,.14841276,.45914920,.19484033,0,.01517029,0…] sum=5.328702192894.
* gap Eφ−E(−lnC)=[.00921294,.04863623,.02937635,.04580655,.05198298,.05010985,.07862584,.00894439,.01895369,.01367674,0,.00133036,0…] sum=.356655907949.
* h=Eφ−Epnz L=[.49288158,.46688239,.48119430,.47253843,.42292212,.46781750,.37180860,−.05135385,.18448649,−.05591817,−.23017551,−.22652690,−.15001235,−.15001235,−.27643581,−.29257844,−.17470088,−.19976661,−.22737814,−.15001235,−.20795500]; sum=.967705039632=Rphi. Negative levels8,10–21; positives1–7,9.
* **b* margin ordered=.898358600091>0** (computed EC/E[C²]; slightly differs from base-order .898367659032 by −9.06e−6 because EC/E[C²] are order-dependent; margin not strictly order-invariant, though positive both). Iq=**20.823502485920** (order-invariant), ratio ordered **21.518439641314** (Iq/Rphi; base-order ratio21.479696381768; task's quoted21.479696 was base ratio).


**PHASE74 UPDATE (parent, pending validation):** w1 b SA found candidate **Rphi=.9650877001559088**, **R2=.6225928984444957**, **D=7633**, beating ordered record .967705039632162 by **.0026173394762532**; pending w5 validation. Our ordered probe .967705039632 remains last validated ordered record; candidate not independently probed by w3.

## 1. Ordered vs base order

Base D7317 identity (Phase73): Rphi=.9694505041325705,R2=.6109684990837678,RJ=.44879245656571154,Rfull−.41908259929044833, target4.360997153261568,Ea7.405797397545261,Cfull.01941101570975692,gap .358482005049; EC base had levels2/3/4/5/6 systematically different from ordered; target/Ea/Rfull/D/Z **invariant** under order.
Ordered Δ vs base: **Rphi −.0017454645004085**; **R2 +.0000806325990874**; gap **−.0018260970995051**; Elog sum base4.971965652345→ordered4.972046284944 (+.000080632599); Ephi sum base5.330447657394→ordered5.328702192894 (−.001745464500). So order lowers Ephi sum while raising Elog slightly, target fixed: Rphi lower, R2 slightly higher; gap shrinks. Rfull/target/D fixed. Compared old product n21 D6207 .9726393666136804: ordered improves **.0049343269815184**; base improves .003188862481.

## 2. Local single-entry probe on ORDERED record

60 random single-entry changes in free columns [4,6,7,9,10,11,13,14,15,16,17,18,19,20], rows0..6, new value≠old; full D rebuild/hitting823542:
* **28/60 hitting-valid (46.7%)**,32 invalid; valid D5945–8067.
* **None lowers Rphi below .967705039632.** 2 valid are symmetry/equal (D7317,same Rphi/R2): trial18 `[2,11]3→4`, trial46 `[5,10]2→5`.
* Remaining26 strictly worse Rphi **.987459060098–1.302065971297**. Best distinct:
  * trial24 `[0,7]1→3`,D7317,Rphi**.987459060098**,R2 .607996445444,Rfull−.352874017872;
  * trial15 `[5,7]0→1`,D7345,Rphi .993366947379,R2 .638892319037,Rfull−.487720642408;
  * trial5 `[5,7]0→6`,D7361,Rphi .995473068632;
  * trial48 `[4,18]0→5`,D6921,Rphi1.011400929374,R2 .538619991196.
* Min local **R2 .455744042588** at trial25 `[4,13]0→5`,D5945, but Rphi1.040157856379; local moves trade Rphi for R2.
* Single-entry neighborhood no lower; order currently local swap optimum (below).

## 3. All210 swaps from ordered record

Exact order_stats on ordered D (D7317,target/Rfull invariant) for all 210 transpositions of the ordered 21 coordinates:
* **Best swap [10,11] gives Rphi=.9677050396321514,R2=.6110491316828552 — exactly equal to ordered base (symmetry/equivalence), not lower.** Thus **ordered record is a strict local optimum against all single coordinate swaps** (no swap lowers Rphi).
* Min R2 swap [6,10]: Rphi=1.015109489816,R2=.403901797820 (R2 much lower, Rphi cost). Worst swap [1,15]: Rphi1.334130868654,R2 .839557930304.
* Random10 full orders min Rphi **1.276419273473**, all much worse.
* Deeper order moves (two swaps/insertion/reversal/hillclimb) could still lower slightly; w1 order hillclimb found current record from swap[4,5] intermediate; all210 single swaps from ordered exhausted no gain.

## 4. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; ordered gap .356655907949 strict; equality iff all conditional laws uniform on support C=1/m a.s.; nonuniform EC ⇒strict.
* **b* lower-bound margin ordered .898358600091>0**; base order .898367659032>0; product/same subspace; no universal/all-n proof. (Order changes EC/E[C²]; margin slightly order-dependent by 9e−6, stays positive.)
* Iq=20.823502485920, ordered ratio **21.518439641314** (base ratio21.479696381768; Iq order-invariant, Rphi lower raises ratio); no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; ordered negatives8,10–21 offset positives1–7,9; Rphi .967705>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
* n21 below n9 absolute .429682791149 needs **.538022248483 (≈55.60%)** cut from ordered record .967705039632; per-symbol .046081192363 vs n9 .047742532 vs N .045563817; no theorem forbids/no evidence. No all-n proof; finite evidence only.

## 5. Guidance for w1/w2/w4

1. Current ordered record .967705039632162 is **strict local optimum for all210 single coordinate swaps**; pursue two-swap/insertion/reversal/adjacent-block order hillclimb/DP beyond one-swap; coordinate order cheap lever and has produced all recent n21 gains (swap[4,5] .9689125→hillclimb .9677050).
2. **Deep multi-entry/anneal from ordered D7317:** single-entry valid moves mostly raise Rphi (26/28 distinct worse); accept uphill/anneal/row adds/crossover; target near-det levels8 .898011,12 .989507,9 .868039; deterministic11,13–21; h negatives8,10–21, positives1–7,9; ordered Rphi lower via Ephi sum decrease −.001745 while Elog sum +.000081/target fixed (R2 +.000081, gap−.001826).
3. Nonproduct shears/twists/row replacements from ordered K21; D7317/hitting823542; MITM fast. Compare base/ordered EC profiles: order reallocates EC at levels2–6; similar moves may yield further small gains.
4. Track Rphi≥R2 strict gap .356655908; b* margin .898358600091 positive; Iq ratio21.518439641314; no Rphi≤0; no all-n proof.
5. n21 below n9 needs ~55.6% cut; per-symbol .046081192; n18 N per .045563817 best; no theorem/no evidence.

## 6. Files

* `scripts/01_ordered_probe.py` → `outputs/01_ordered_probe.json` — ordered K21 RREF/rank/pivots/free; full EC/Elog/Ephi/EC2/Epnz/h/gap; sign stabilizer/orbit; b*/Iq; local60 mutations (28 valid); all210 swaps from ordered; random10 orders.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** ordered record canonical RREF pivots[0,1,2,3,5,8,12],free14,degrees98,rank7,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7317,Z7.832192218161074,Ea7.4057973975452605,target4.360997153261567,Cfull.01941101570975692,Rphi .9677050396321514,R2 .6110491316828552,RJ .4487898937206518,Rfull−.41908259929044744,gap.356655907949,per.046081192363,b* margin.898358600091,Iq20.823502485920,ratio21.518439641314,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **vs base order:** Rphi−.001745464500,R2+.000080632599,gap−.001826097099; target/Ea/Rfull/D invariant. **Local60:**28 valid,2 equal,26 worse,none lower; best distinct .987459060098; minR2 .455744042588 at Rphi1.040157856379. **All210 swaps from ordered:** no lower (best [10,11] tied same); minR2 swap[6,10] .403901797820 at Rphi1.015109489816; ordered is single-swap local optimum. **Limits:** no two-swap/deeper order/anneal/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
