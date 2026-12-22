# Pod S / W3 Phase 76 — structure/guidance/local probes for current n21new D7633 .9606797317418057

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase76, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase76/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-76 complete; current n21new D7633 reproduced rank7,pivots[0,1,2,3,4,5,13],hitting823542 bad0,D7633,Rphi.9606797317418057,R2.6198393001165323,RJ.43623425454101294,Rfull−.4941434901343822,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179,gap.340840431625273; full EC/Elog/Ephi/h; sign orbit1048576; local60:30 valid,1 equal,29 worse Rphi,none lower; all210 swaps no lower (best tied); current single-swap local optimum; b* margin.902830752884; no Rphi≤0; no all-n proof |

## 0. Current n21new D7633 reproduced / per-level stats

K21 rows as given; canonical RREF pivots **[0,1,2,3,4,5,13]**, free columns [6,7,8,9,10,11,12,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=**98**); rank7; rank first9=6,last12=7 ⇒ **MI(9|12)=6ln7** (MI(10|11)=6ln7); zero cols0; sign stabilizer exact2 (identity/global−1) ⇒ orbit2^21/2=**1048576**.

PodE n21_lib full MITM/trie:
* **D=7633**, Z=7.832192218161073, E[a]=7.539485984017253, target=4.43972136265206, Cfull=.01934003706397179; **Rphi=.9606797317418057**, **R2=.6198393001165323**, RJ=.43623425454101294, Rfull=−.4941434901343822; **gap=.340840431625273**; per-symbol **.045746653892**.
* EC=[.50941793,.55917868,.53311510,.52622549,.55914359,.54591002,.60808885,.89931446,.74077834,.86244612,.89503166,1,1,1,1,1,1,1,1,1,1]: levels1–11 nondegenerate; **levels12–21 deterministic (10)**; near-det8 .899314,11 .895032,9 .740778,10 .862446.
* Elog=[.67448652,.58358176,.63006727,.64212156,.58307949,.61136048,.51631000,.13728422,.35511404,.18485084,.14130450,0…] sum=5.059560662769.
* Ephi=[.68369946,.63221798,.65944361,.66666856,.63263293,.66157372,.59764050,.14640816,.37122499,.19641920,.15247198,0…] sum=5.400401094394.
* gap Eφ−E(−lnC)=[.00921294,.04863623,.02937635,.02454700,.04955343,.05021324,.08133050,.00912394,.01611095,.01156837,.01116749,0…] sum=.340840431625.
* h=Eφ−Epnz L=[.49288158,.46688239,.48119430,.48520863,.46729734,.48687283,.37026236,−.05335845,.09656228,−.04315048,−.09828651,−.24169719,−.27643581,−.15001235,−.15001235,−.19976661,−.27361778,−.29257844,−.15001235,−.22737814,−.23017551]; sum=.960679731742=Rphi. Negative levels8,10–21; positives1–7,9.
* **b* margin=.902830752884>0**; **Iq=20.744778276529**, ratio **21.593854425259**; no universal/all-n proof.

## 1. Comparisons / mechanism

* **vs ordered D7317 .967705039632162:** current D7633 Rphi lower by **.007025307890**; R2 higher by .008790168434 (.619839300117 vs .611049131683); gap lower by .015815476324 (.340840431625 vs .356655907949); target +.078724209390 (4.439721363 vs4.360997153), E[a]+.133688586472, Rfull more negative by −.075060890844 (−.494143490 vs −.419082599), D7633 vs7317. Ephi sum current5.400401094394 vs ordered5.328702192894 (+.0716989015); target gain .0787242094>Ephi gain ⇒Rphi lower. Elog sum current5.059560662769 vs4.972046284944 (+.0875143778)>target gain ⇒R2 higher. New is a different nonproduct subspace D7633 (not order-only); Rphi lower, R2 worse, Rfull more negative.
* **Parent context: vs previous D7633 .964476:** current Rphi .960679732 improves by **.0037969**; R2 .619839300 vs .622487 lower by .002648; Rfull same −.494143, target/Ea same. Same target/D/Rfull context indicates gain came from edit/order EC alignments (Ephi/Elog redistribution) rather than target increase; exact previous EC not stored/recomputed here.
* Per-symbol current .960679732/21=**.045746653892**; beats ordered D7317 .967705/21=.046081192; still above n18new N .045563817 but below old n15 B .045832330.
* Gap .340840431625 lower than D7317 ordered .356655908 and old D6207 .370379799; R2 .6198393 higher than both .6110491/.6022596; Rphi is lower despite R2 higher—target gain exceeds entropy cost.

## 2. Local single-entry probe (current K21)

60 random single-entry changes in free cols [6,7,8,9,10,11,12,14,15,16,17,18,19,20], rows0..6, new≠old; full MITM D rebuild/hitting823542:
* **30/60 hitting-valid (50%)**, 30 invalid; valid D range6185–8539.
* **None lowers Rphi below .960679732.** 1 valid is symmetry/equal (D7633,same Rphi/R2): trial22 `[3,9]3→4`.
* Remaining29 strictly worse Rphi **.960993003397–1.260752190223** (very tight best distinct!).
  * trial31 `[3,18]6→3`,D7633,Rphi **.9609930033974079**,R2 .619849892751,Rfull−.494145858661; trial33 `[2,12]5→2`,D7633,Rphi .9609930033974088, same R2/Rfull (tied).
  * next trial6 `[2,18]0→5`,D7573,Rphi .977984481442,R2 .635201027652,Rfull−.541850336914;
  * trial44 `[3,15]0→5`,D7655,Rphi .980777611111,R2 .639215928428,Rfull−.522248754863;
  * trial52 `[0,18]0→2`,D7633,Rphi .985184827858,R2 .605346614355 (R2 lower, Rphi higher).
* Min local **R2 .443062139290** at trial32 `[4,18]2→0`,D6185,Rphi1.036466758218,Rfull−.373847660702; local moves trade Rphi for R2.
* Immediate single-entry neighborhood no lower; closest alternatives are tiny +0.00031327 above record.

## 3. All210 swaps + multi-step hillclimb from current order

All210 single transpositions of current ordered21 coords via exact order_stats(D7633,wt):
* **Best swap [11,12] gives Rphi=.9606797317418057,R2=.6198393001165323 — exactly equal to current (symmetry/equivalence), no lower.** Current record is strict local optimum vs all210 single swaps.
* Greedy iterative swap hillclimb from current order: at step0 best swap [11,12] tied current; **no improving swap, chain stops immediately**; no multi-step gain from single-swap descent.
* Random10 full order permutations min Rphi **1.271560246506**, all much worse.
* Next possible order moves: two-swap combinations/insertion/reversal/block moves or SA accepting uphill swaps; current single-swap neighborhood flat/tied-only at best.

## 4. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; current gap .340840431625>0 strict; equality iff every conditional law uniform on support C=1/m a.s.; nonuniform EC/near-det ⇒strict.
* **b* margin current .902830752884>0**; order/row edits change EC/E[C²] slightly; still positive; no universal/all-n lower proof.
* Iq=20.744778276529, ratio **21.593854425259**; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; current negatives8,10–21 offset positives1–7,9; Rphi .960680>0; no candidate; Rphi≤0⇒R2≤0; no all-n proof.
* n21 below n9 absolute .429682791149 needs **.530996940593 (~55.27%)** cut from current .960679732; no theorem forbids/no evidence. Per-symbol .045746654 below n9 .047742532 but above N .045563817.
* No all-n proof; finite evidence only.

## 5. Guidance for w1/w2/w4

1. Current D7633 record is **strict local optimum over all210 single coordinate swaps** and all60 single-entry probes (no lower; closest distinct +.000313). Continue **two-swap/insertion/reversal/block order moves, uphill SA**, and **multi-entry edits/row adds/crossover/hitting repair** from D7633; coordinate order still cheap lever and previous D7633 .964476→current .9606798 gain came from edit/order alignment with target/Rfull same.
2. Target near-det/deterministic reshaping: nondeg1–11, near-det8 .899314,11 .895032,9 .740778,10 .862446; deterministic12–21; h negatives8,10–21, positives1–7,9. Current lower-than-D7317 Rphi via target gain> Ephi gain while R2 higher; seek further Ephi reduction vs target.
3. Nonproduct shears/twists/row replacements from current D7633; hitting823542; full MITM fast. D7633 nonproduct MI6ln7; compare old D7317 order/rank profiles.
4. Product M+L n24=1.1131703946954552 uses current M; any M improvement propagates to n24 (and M+F/M+C/M²); N remains best per-symbol .045563817; M second .045746654.
5. Track Rphi≥R2 strict gap .340840432; b* margin .902830753 positive; Iq ratio21.593854425; no Rphi≤0/all-n. No finite-only Θ claim.

## 6. Files

* `scripts/01_probe76.py` → `outputs/01_probe76.json` — current K21 reproduction, full EC/Elog/Ephi/EC2/Epnz/h/gap/b*/Iq/ranks/sign;60 local mutations (30 valid); all210 swaps+greedy multi-step chain; random10 orders; all local valid details.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** current n21new D7633 rank7,pivots[0,1,2,3,4,5,13],free14,degrees98,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179,Rphi.9606797317418057,R2.6198393001165323,RJ.43623425454101294,Rfull−.4941434901343822,gap.340840431625,per.045746653892,b* margin.902830752884,Iq20.744778276529,ratio21.593854425259,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **vs ordered D7317:** Rphi−.007025307890,R2+.008790168434,gap−.015815476324,target+.078724209390; new subspace D7633. **Local60:**30 valid,1 equal,29 worse,none lower; best distinct .960993003397; minR2 .443062139290 at Rphi1.036466758218. **All210 swaps from current:** no lower (best[11,12] tied current); greedy chain stops step0; random10 min1.271560246506; current single-swap local optimum. **Limits:** no two-swap/anneal/row-add/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
