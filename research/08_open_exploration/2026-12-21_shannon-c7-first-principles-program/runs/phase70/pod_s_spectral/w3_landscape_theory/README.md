# Pod S / W3 Phase 70 — n18new D2069 .820148703660, new n21 .972639366614 / n24 1.116996108001 records, additive landscape/guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase70, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase70/pod_s_spectral/w3_landscape_theory/` only |
| status | phase-70 complete; n18new D2069 reproduced facts: rank6,pivots[0,1,2,3,5,9],rankA9=5,rankB9=6,MI5ln7,hitting117648 bad0,D2069,Rphi .820148703660,R2 .521008356505; new n21=N+L .972639366614,D6207 (beats .984332360392 by .011692993779); new n24=N+F 1.116996108001,D22759 (beats1.117167747200 by .000171639199); N best per-symbol factor .045563817; n27/n30 current B-based remain; no Rphi≤0; no all-n proof |

## 0. n18new D2069 structure / metrics (from PodE/w5 verified data)

K18 RREF identity rows as given; rank6; pivots[0,1,2,3,5,9]; **rank first9=5, last9=6 ⇒ MI(9|9)=(5+6−6)ln7=5ln7**; zero columns0; column nonzero counts [1,1,1,1,1,1,2,1,1,1,1,3,2,2,2,3,1,2]; hitting117648 bad0; **D=2069**, Z=5.836946568352741, weight hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2}`. w5 verified D via MITM splits9+9,8+10,10+8/digest 3a34cd5b…; rank6/pivots; hitting exhaustive.

* **Rphi=.8201487036600299** (Decimal70 .820148703660028165857767889573380878146407734779547047446448609530270), **R2=.5210083565049737**, RJ=.3715502260715797, Rfull=−.3661345472349429, E[a]=6.359843424194515, target=3.7450739710074648, Cfull=.03408358381113028; **gap=.2991403471550562**.
* EC/Elog/Ephi per-level not stored in PodE best_known (only aggregate R2/Rphi); would require recomputing trie from D2069 (MITM); not done here. Aggregate mechanism vs old n18 B(D563)⊗L:
  * old n18 B+L .839975619005,R2 .506286659152,target3.528988426580,Ea5.992889329447,gap.333688960,D1689.
  * new−old: Rphi **−.019826915345**, R2 **+.014721697353**, target **+.216085544428**, Ephi sum new4.565222674667 vs old4.368964045584 **+.196258629083**; target gain>Ephi gain ⇒Rphi lower. Elog sum new4.266082327513 vs old4.035275085732 **+.230807241781**; Elog gain>target gain ⇒R2 higher. Gap shrinks .034548613; D2069>1689; Z same; new better Rphi but worse R2.
* vs records: n18 old B+L .839975619→new improves **.019826915345**; old A+F .855935685→improves .035786981; old n9phi² .859365582→improves .039216879. Per-symbol new .04556381687 (old .046665312).

## 1. Factors / per-symbol (N=n18new D2069)

| factor | n | Rphi | R2 | D | per-symbol |
|---|---:|---:|---:|---:|---:|
| **N=n18new** |18|**.820148703660**|.521008356505|2069|**.045563816870**|
| B=n15final D563 |15|.687484956051|.425035448063|563|.045832330403|
| A=n12new |12|.559088280290|.334066366979|153|.046590690024|
| C=n9C1 |9|.429682791149|.261451487651|41|.047742532350|
| F=n6min |6|.296847404341|.171954789950|11|.049474567390|
| L=H3 |3|.152490662954|.081251211089|3|.050830220985|

**N is now best per-symbol factor** .045563816870 < B .045832330 < A .046590690 < C .047742532 < F .049474567 < L .050830221. Tensor additive; only nonproduct coupling can beat sums.

## 2. Additive landscape n18..n30

| n | best | Rphi | D | R2 | per-symbol | record |
|---:|---|---:|---:|---:|---:|---|
|18| **N** |**.820148703660**|2069|.521008356505|.045563817| **new n18 record** |
|21| **N+L** |**.9726393666136804**|**6207**|.6022595675936267|**.046316160315**| **NEW n21 record**, beats B+F .9843323603923446 by .011692993778664 |
|24| **N+F** |**1.1169961080013877**|**22759**|.6929631464545368|**.046541504500**| **NEW n24 record**, beats B+C1.1171677472001178 by .0001716391987301 |
|27| **B+A** |**1.246573236341**|86139|.759101815042|.046169379| current stays; N+C1.249831494809 worse by .003258258468 |
|30| **B+B** |**1.374969912102**|316969|.850070896127|.045832330| current stays; N+A1.379236983950 worse by .004267071848 |

Predicted n21 N+L matches .9726393666136804,D6207,rank7,hitting823542,R2 .6022595675936267,RJ .4528014371602317,Rfull−.2848833361462903. Predicted n24 N+F matches1.1169961080013877,D22759,rank8,hitting5764800,R2 .6929631464545368,RJ .5174412455216446,Rfull−.3179634361563961.

Other variants: n21 B+F .984332360392,D6193,per .046872970; A+C .988771071439,D6273,per .047084337; B+2L .992466281958,D5067,per .047260299; A+F+L1.008426347585; n24 B+C1.117167747200,D23083,per .046548656; A²1.118176560579,D23409,per .046590690; N+2L1.125130029567,D18621; B+F+L1.136823023346; n27 N+C1.249831494809,D84829,per .046290055; N+F+L1.269486770955,D68277; B+C+L1.269658410154; A²+L1.270667223533; n30 N+A1.379236983950,D316557,per .045974566; B+A+L1.399063899294; N+C+L1.402322157763; N+2F1.413843512343; A²+F1.415023964921.

**Why new n21/n24:** N is best per-symbol .045563817; N+L weighted per=(18×.045563817+3×.050830221)/21=.046316160 < B+F .046872970 and A+C .047084337; absolute new n21 .972639<.984332<.988771. N+F per=(18×.045563817+6×.049474567)/24=.046541505 < B+C .046548656 < A² .046590690; new n24 1.116996108<1.117167747<1.118176561. Margin n24 improvement tiny .0001716.
**n27/n30:** N+C1.249831495 > current B+A1.246573236; N+A1.379236984 > current B²1.374969912. Why? Current combos pair B with stronger partner (A .046590690) vs N with C .047742532; and B² per .045832330 vs N+A weighted (18*.045563817+12*.04659069)/30=.045974566; despite N best, partner quality matters. n27 B+A weighted per=(15*.045832330+12*.046590690)/27=.046169379 <.046290055; n30 B² per .045832330 <.045974566.

## 3. Bounds / Iq / Rphi≤0

* Rphi≥R2 strict; N gap .299140347155; products gaps additive: n21 N+L=.972639366614−.602259567594=.370379799020; n24 N+F=.424033? 1.116996108001−.692963146455=.424032961547; n18 .299140347155. Equality iff uniform conditionals; none.
* b* linear lower-bound margins additive under products. Known factor margins: B .542727519318; A .458254768046; C .4168408796; L .152485126292. N margin not recomputed from saved PodE outputs (requires per-level E[C²]); products B+A/B² known positive. All separately tested crystals had positive b* margin; N b* margin should be checked from PodE trie/EC for a formal product margin; not claimed here.
* Iq N=**17.841640005434** =12ln7−lnZ−target; ratio **21.75415254** (highest known uniform-crystal ratio, above n15 B21.687714 and old n12 A21.4968); no universal Iq≤C Rphi proof. Products ratios weighted averages within factor range.
* Rphi≤0 would need average h≤0; N positive .820149; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
* N absolute vs n9 .429682791149: n18 .820149; n15 B .687485; no n12 below n9 (best n12 A .559088; needs .129405 cut23.15%). No theorem forbids lower; finite evidence only.

## 4. Guidance for w1/w2/w4

1. **N=n18new D2069 now best factor per-symbol**; search should focus on improving/stabilizing N basin: deep multi-entry/anneal/hitting repair from D2069; N R2 higher/gap smaller than old D1689; order polish used in its discovery (phase69 w2 order SA); continue order/coordinate/perturbation; hitting117648 cost.
2. New product records: n21 N+L .972639366614(new best), n24 N+F1.116996108001(new best), n18 N .820149(new best). n27/n30 remain B-based (B+A, B²); try improving N or partners A/F/L, nonproduct shears/twists on N+L/N+F, or lattice crossovers.
3. Tensor products additive; only nonproduct coupling can beat sums. Factor per-symbol order N<B<A<C<F<L; N best but pairing with weak C/F can lose to B+A/B². For n21 N+L uses strongest small factor L; n24 N+F; n27 B+A; n30 B².
4. n18new structure: rank6,pivots[0,1,2,3,5,9],rankA9=5,rankB9=6,MI5ln7,D2069,hist; R2 .521008356505, gap .299140347155; target3.745074,Ea6.359843; no EC per-level stored (would need trie). N improves Rphi via target gain .216086 > Ephi gain .196259 while R2 worsens .014722.
5. Bounds/track: Rphi≥R2 strict; b* margins known factors positive, N margin to compute; Iq ratio N21.754153 new max; no universal/all-n; no Rphi≤0. No finite-only Θ claim.

## 5. Files

* `scripts/01_landscape.py` → `outputs/01_landscape.json` — N/B/A/C/F/L factors, additive combos n18..n30 sorted, n18new rank/hist/facts, Iq N, known b* margins.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Reproduced facts:** n18 D2069,rank6,pivots[0,1,2,3,5,9],rankA9=5,rankB9=6,MI5ln7,hitting117648 bad0,Z5.836946568352741,Rphi .8201487036600299,R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,gap.299140347155. **Landscape:** N best per-symbol .045563816870; new n18 .820149(D2069); n21 N+L .972639366614(D6207) new record beats .984332 by .011692994; n24 N+F1.116996108001(D22759) new record beats1.117167747 by .000171639; n27 current B+A1.246573236 vs N+C1.249831495 worse; n30 current B²1.374969912 vs N+A1.379236984 worse. **Limits:** no N EC per-level/b* margin recomputed; no universal/C proof; no Rphi≤0/all-n. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
