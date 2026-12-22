# Pod S / W3 Phase 77 — CURRENT ordered n21 D7633 record .959411492900571: full EC profile, local probe, all210 swaps, bounds

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase77, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase77/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-77 complete; current ordered n21 D7633 reproduced Rphi .9594114929005713 (task .9594114929005944 diff~2e−14),R2 .6098371161027787,RJ .43517918826398105,Rfull−.4941434901343835,gap.349574376797793; canonical pivots[0,1,2,3,4,5,12],free14,degrees98,MI6ln7; full EC/Elog/Ephi/h; sign orbit1048576; local60:29 valid,3 equal,26 worse,none lower; all210 swaps no lower (best [8,17] tied); current single-swap local optimum; b* margin.895922443903>0; no Rphi≤0; no all-n proof |

## 0. Current ordered record reproduced / canonical structure

Given ordered K21 rows; canonical RREF **pivots [0,1,2,3,4,5,12]**, free columns [6,7,8,9,10,11,13,14,15,16,17,18,19,20] (14 free; RREF degrees7×14=**98**); rank7; rank first9=6,last12=7 ⇒ **MI(9|12)=6ln7** (MI(10|11)=6ln7); zero cols0; hitting823542 bad0; sign stabilizer exact2 (identity/global−1) ⇒ orbit2^21/2=**1048576**.

PodE n21_lib full MITM/trie:
* **D=7633**, Z=7.832192218161072, E[a]=7.5394859840172535, target=4.439721362652061, Cfull=.019340037063971798; **Rphi=.9594114929005713** (task .9594114929005944; ~2e−14 rounding), **R2=.6098371161027787** (task .6098371161029), **RJ=.43517918826398105**, Rfull=−.4941434901343835; **gap=.349574376797793**; per-symbol **.045686261567**.
* EC=[.509417932,.559178685,.533115098,.526225490,.559143585,.545910022,.608698213,.734981671,.850329772,.841146723,.984154600,1,.994018514,1,1,1,1,1,1,1,1]: levels1–11 and13 nondegenerate; **levels12,14–21 deterministic (9 levels)**; near-det level11 .984155,13 .994019,9 .850330,10 .841147.
* Elog=[.674486516,.583581755,.630067266,.642121561,.583079495,.611360475,.515326264,.358258775,.208363117,.214077062,.020946547,0,.007889646,0…] sum=5.049558478755.
* Ephi=[.683699458,.632217980,.659443612,.666668561,.632632928,.661573715,.596997058,.383193192,.222711316,.228500276,.022846723,0,.008648035,0…] sum=5.399132855553.
* gap Eφ−E(−lnC)=[.009212942,.048636225,.029376346,.024547000,.049553433,.050213241,.081670794,.024934417,.014348200,.014423214,.001900176,0,.000758389,0…] sum=.349574376797793.
* h=Eφ−Epnz L=[.492881583,.466882388,.481194300,.485208633,.467297336,.486872833,.369618919,.108530477,−.069867127,−.011069409,−.176919885,−.241697193,−.141364314,−.227378138,−.250758499,−.273617778,−.150012349,−.276435811,−.150012349,−.199766608,−.230175514]; sum=.959411492901=Rphi. Negative levels9,10,11,12,13,14–21; positives1–8.
* **b* margin computed=.895922443903>0** (order changes EC/E[C²]; differs from base order .902830752884 by −.006908309 due to order; still positive). **Iq=20.744778276529** (order-invariant), ratio **21.622399179117** (Iq/Rphi; base order ratio21.593854425259).

## 1. Comparisons / mechanism

* **Current vs base D7633 .9606797317418057:** Rphi **−.001268238841234**; R2 **−.010002184013754**; RJ **−.001055066277032**; Rfull/target/E[a]/Cfull/D invariant (Rfull−.49414349013438,target4.43972136265206,Ea7.539485984017253,Cfull.0193400370639718). **Strict dominance on Rphi,R2,RJ** with target/Rfull unchanged.
* Elog sum base5.059560662769→current5.049558478755 (−.010002184014); Ephi sum base5.400401094394→current5.399132855553 (−.001268238841); target fixed ⇒ Rphi lower via Ephi decrease; R2 lower via Elog decrease; **gap increases** base .340840431625→current .349574376798 (+.008733945173) because Elog drops more than Ephi. Current order is a nontrivial reordering/rowspace presentation of same D7633 with EC profile reallocated (levels7–13 changed).
* **Current vs ordered D7317 .967705039632162:** Rphi lower by **.008293546732**; R2 lower by .001212015580; gap lower by .007081531151; target +.078724209390; Rfull more negative −.075060890844; D7633 vs7317.
* Per-symbol current .959411493/21=**.045686261567**; between N .045563816870 and old M base .045746653892 /B .045832330403; beats ordered D7317 .046081192363.

## 2. Local single-entry probe on current ordered K21

60 random single-entry changes in free cols [6,7,8,9,10,11,13,14,15,16,17,18,19,20], rows0..6, new≠old; full MITM/hitting823542:
* **29/60 hitting-valid (48.3%)**,31 invalid; valid D6185–8527.
* **None lowers Rphi below .959411492901.** 3 valid are symmetry/equal (D7633,same Rphi/R2): trial22 `[3,9]3→4`, trial26 `[0,14]4→3`, trial44 `[3,15]2→5`.
* Remaining26 strictly worse Rphi **.976835238447–1.2607**.
  * best distinct trial32 `[4,18]2→0`,D6185,Rphi **.9768352384468795**,R2 .6176457260303003,Rfull−.373847660701939;
  * next trial6 `[2,18]0→5` / trial25 `[2,16]0→2`,D7573,Rphi .9844672796468616,R2 .6367163424375715,Rfull−.5418503369144321;
  * trial37 `[2,16]0→5`,D7633,Rphi .9903133422999177,R2 .6327747578555183;
  * trial41 `[3,6]0→2`,D7633,Rphi .9929759261085449,R2 .6416837653674534;
  * trial38 `[4,16]0→5`,D7633,Rphi1.0244382910459393,R2 .677359456034293.
* Min local R2 **.569507953588** at trial39 `[1,18]5→0`,D7939, but Rphi1.088498845550; local moves trade Rphi for R2. Immediate single-entry neighborhood has no lower.

## 3. All210 swaps + multi-step hillclimb from current order

All210 single transpositions of current ordered21 coords via exact order_stats(D7633,wt):
* **Best swap [8,17] gives Rphi=.9594114929005704,R2=.6098371161027787 — equal to current within 9e−16 rounding (symmetry/equivalence), no genuine lower.** Current record is strict/tied local optimum against all210 single swaps.
* Greedy iterative swap hillclimb from current: step0 best `[8,17]` tied current, no improving swap, chain stops immediately; no multi-step gain from single-swap descent.
* Random10 full order permutations min Rphi **1.135861393490**, all much worse.
* Next moves: two-swap combos/insertion/reversal/block order moves or uphill SA; current single-swap neighborhood tied-only at best. Order is productive: base .960679732→current .959411493 (−.001268239 Rphi/−.010002184 R2), strict dominance.

## 4. Bounds / Rphi≤0 / limits

* Rigorous **Rphi≥R2**; gap .349574376798>0 strict; equality iff every conditional law uniform on support C=1/m a.s.; nonuniform EC/near-det ⇒strict.
* **b* margin current .895922443903>0**; no universal/all-n lower proof.
* Iq=20.744778276529, ratio **21.622399179117**; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; current negatives9–21 offset positives1–8; Rphi .959411>0; no candidate; Rphi≤0⇒R2≤0; no all-n proof.
* n21 below n9 absolute .429682791149 needs **.529728701752 (~55.21%)** cut from current .959411493; no theorem forbids/no evidence.
* No all-n proof; finite evidence only.

## 5. Guidance for w1/w2/w4

1. Current ordered D7633 record is strict/tied local optimum over all210 single swaps and all60 single-entry probes (no lower; closest distinct Rphi +.0174237). Continue **two-swap/insertion/reversal/block order moves, uphill SA**, **multi-entry edits/row adds/crossover/hitting repair** from current order D7633; target/Ea/Rfull/D invariant, order/edit changes EC/Elog/Ephi.
2. Current order changes EC levels7–13 vs base; near-det11 .984155,13 .994019,9 .850330,10 .841147; nondeg1–11,13; deterministic12,14–21; h negatives9–21, positives1–8. Aim further Ephi/Elog reductions without target loss; current order lowered both Rphi and R2, gap increased.
3. Nonproduct shears/twists/row replacements from current D7633; hitting823542; full MITM fast. Current nonproduct MI6ln7; compare old D7317.
4. Product M+L n24=1.1131703946954552 uses M current order? (n24 earlier used base order M .960679732); any M/order improvement propagates to n24 if same ordered product; N remains best per-symbol .045563817; current M .045686262 second; B .045832330.
5. Track Rphi≥R2 strict gap .349574377; b* margin .895922444 positive; Iq ratio21.622399179; no Rphi≤0/all-n. No finite-only Θ claim.

## 6. Files

* `scripts/01_probe77.py` → `outputs/01_ordered_probe77.json` — current ordered K21 reproduction, full EC/Elog/Ephi/EC2/Epnz/h/gap/b*/Iq/ranks/sign;60 local mutations (29 valid); all210 swaps+greedy chain; random10 orders.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Verified/computed:** current ordered n21 D7633 canonical RREF pivots[0,1,2,3,4,5,12],free14,degrees98,rank7,rankA9=6,B12=7,MI6ln7,hitting823542 bad0,D7633,Z7.832192218161072,Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971798,Rphi.9594114929005713,R2.6098371161027787,RJ.43517918826398105,Rfull−.4941434901343835,gap.349574376797793,per.045686261567,b* margin.895922443903,Iq20.744778276529,ratio21.622399179117,sign stab2/orbit1048576; full EC/Elog/Ephi/h. **vs base D7633:** Rphi−.001268238841,R2−.010002184014,RJ−.001055066277; Rfull/target/Ea/Cfull invariant; gap+.008733945173. **Local60:**29 valid,3 equal,26 worse,none lower; best distinct.976835238447; minR2.569507953588 at Rphi1.088498845550. **All210 swaps from current:** no lower (best[8,17] tied9e−16); greedy chain stops step0; random10 min1.135861393490; current single-swap local optimum. **Limits:** no two-swap/anneal/row-add/shear yet; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
