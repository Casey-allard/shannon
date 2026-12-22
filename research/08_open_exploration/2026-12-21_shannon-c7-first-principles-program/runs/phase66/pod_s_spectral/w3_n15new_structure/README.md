# Pod S / W3 Phase 66 — structure of new n15 record .701946172904 (D539, rank5, MI4ln7); n18 .854436835857 product; additive landscape/guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase66, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase66/pod_s_spectral/w3_n15new_structure/` only |
| status | phase-66 complete; new n15 reproduced D539,rank5,rankA9=5,rankB6=4,MI4ln7,hitting16806 bad0,Rphi .701946172904,R2 .429171462759,RJ .318212694252,Rfull−.187679887236,Ea5.026707945,target2.960040339,Cfull.062514268545; improves old n15 product .00963277, old D141n15 .01979780; n18 product .854436835857 new record; no Rphi≤0; no all-n proof |

## 0. New n15 reproduced

K15 rows (given):
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]].
Columns[0,1,2,4,5]=I5; free cols[3]+6..14 (10 free symbols) solve pivots. Direct enumeration:
* **D=539**, Z=**4.349988393135**, weight hist `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}`.
* rank5; **rank first9=5, last6=4** ⇒ MI(9|6)=(5+4−5)ln7=**4ln7** (highly entangled non-block); zero columns0; column nonzero counts [1,1,1,1,1,1,3,3,1,3,1,4,1,3,1].
* Hitting: 7^5−1=16806 nonzero c, **bad0**.
* **Rphi=.701946172903685**, **R2=.429171462758733**, RJ=.318212694252335, Rfull=−.187679887236441, E[a]=5.026707944855, target=2.960040338810, Cfull=.0625142685451; gap Rphi−R2=**.272774710145**.
* EC=[.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,.562937539,1,1,.828772511,1,1,1,1]: levels1–6,8,11 nondegenerate; levels7,9,10,12–15 deterministic; near-det levels6 .968896,11 .828773,4 .859304.
* Elog=[.628856405,.583019527,.524763481,.191640861,.605251066,.041631142,0,.582230527,0,0,.231818793,0,0,0,0] sum=3.389211801569.
* Ephi=[.659568400,.633014391,.597223105,.204185320,.646102135,.044151505,0,.636559854,0,0,.241181803,0,0,0,0] sum=3.661986511714.
* gap Eφ−E(−lnC)=[.030711995,.049994864,.072459624,.012544459,.040851069,.002520363,0,.054329327,0,0,.009363011,0,0,0,0] sum=.272774710145.
* h=Eφ−Epnz L=[.481944520,.467678798,.369844966,**−.024758035**,.475165185,**−.105860844,−.150012349**,.469659046,**−.199766608,−.150012349,−.014477126,−.204848834,−.217954102,−.235280787,−.259375308**]; sum=Rphi. Negative levels4,6,7,9–15; positives levels1–3,5,8 offset.

## 1. New vs product old n15 / old D141n15

| qty | old D141⊗H3 | old product n12new⊗H3 | **new n15** | new−product |
|---|---:|---:|---:|---:|
| D |423|459|**539**|+80|
| E[a] |4.576529395|4.793284847|**5.026707945**|+.233423098|
| target |2.694947025|2.822586205|**2.960040339**|+.137454134|
| Cfull |.065291306|.063327682|**.062514269**|−.000813413|
| Elog sum |3.117787471|3.237903783|**3.389211802**|+.151308018597|
| Ephi sum |3.416690996|3.534165148|**3.661986512**|+.127821363566|
| **R2** |.422840447|.415317578|**.429171463**|+.013853884691|
| **Rphi** |.721743971|.711578943|**.701946173**|**−.009632770340**|
| gap |.298903524|.296261365|**.272774710**|−.023486655|
| RJ |.349594442|.333045779|**.318212694**|−.014833084|
| Rfull |+.033949362|−.063153469|**−.187679887**|−.124526418|

Improvements: vs old product .711578943: **−.009632770340**; vs old D141⊗H3 .721743971: **−.019797798259**. R2 worsens .013854 vs product (still .429171).

**Mechanism:** Rphi=Ephi−target. Target rises .137454134 > Ephi rises .127821364 ⇒ Rphi drops .009632770. R2=Elog−target: Elog rises .151308019 > target gain ⇒ R2 rises .013853885. Gap shrinks .023486655. New E[a] +.233423, target +.137454, Cfull down; EC reshaped with high MI4ln7 and near-det levels6/11, more target while φ deficit controlled. Z same4.349988; D539 bigger; weight hist shifts to higher levels. Old D141→product delta −.010165; product→new −.009633, roughly half each; non-block annealing gives new basin.

## 2. n18 product = new n15⊕H3

Additive: Rphi=**.8544368358573348**, D=**1617**, R2=**.510422673847386**, per-symbol **.047468713103185**.
Compare:
* old n18 best n12new⊕n6min .8559356846356164 → new improves **.0014988487783**; old n9phi² .8593655822778619 → improves .0049287464205; old n15product⊕H3 .711578943243+.152490663=.864069606197 → improves .0096327703396.
* old n18 D1683/1681; new D1617; per-symbol .047468713 < old .047551982/.047742532; still > n12new .046590690.
* b* margin additive: new n15 .571280043658 + H3 .152485126292 = **.723765169950>0**.
* Iq new n15=**15.028887974890** (10ln7−lnZ−target), ratio **21.410314** within known range (max n12new21.4968).

## 3. Additive landscape from new n15

| product | n | D | Rphi | R2 | per-symbol | vs current best |
|---|---:|---:|---:|---:|---:|---|
| **new n15⊕H3** |18|**1617**|**.854436835857**|.510422673847|**.047468713103**| **new n18 record** |
| new n15⊕n6min |21|5929|.998793577250|.601126252709|.047561598917| worse than n21 best n12new⊕n9 .988771071439 |
| new n15⊕n9bestRphi |24|22099|1.131628964053|.690622950410|.047151206835| worse than n24 n12new²=1.118176560579 |
| new n15⊕2H3 |21|4851|1.006927498811|.591673884936|.047948928515| worse than n21 best .988771071439 |
| new n15² |30|290521|1.403892345807|.858342925517|.046796411527| per-symbol .0467964 > n12new .0465907; current n12new-based products better |
| new n15⊕n12new |27|82467|1.261034453193|.763237829738|.046704979748| per-symbol > n12new .0465907 |

**Propagation:** new n15 factor (per-symbol .0467964115) improves old n15 product (.0474385962) but is still higher per-symbol than n12new factor (.0465906900). Therefore it sets a new **n15** record and new **n18** record (mixed with H3 per-symbol .050830); for n21/n24/n27/n30, n12new-based combinations (n12new⊕n9 .988771 per .047084337; n12new² n24 1.118176561 per .04659069) remain better. Best lever factors: n12new .046590690, new n15 .046796411; combine via tensor products or improve further; nonproduct coupling can beat additive.

## 4. Order / bounds / Rphi≤0

* 60 random full15 permutations: **all Rphi worse than identity**: best random .794959477 (perm [1,4,9,8,0,13,11,10,12,5,14,7,6,2,3],R2 .490187160); min random R2 .398365467 at Rphi .857184821,RJ .288776209. Identity strongly Rphi-favorable; some order lowers R2 below identity .429171 at Rphi cost; order is Rphi/R2 tradeoff (not exhaustive15!).
* Rigorous Rphi≥R2; new gap .272774710 positive; equality iff all conditional laws uniform on support C=1/m a.s. (nonuniform EC ⇒strict).
* Phase54 b* linear margin positive .571280044; n18 margin .723765170; additive products all positive. No universal/all-n lower bound.
* Rphi≤0 would need average h≤0; new h has positive levels1–3,5,8 dominating negative tail; weighted Rphi .701946>0. Rphi≤0⇒R2≤0; no candidate; negative-R2 D149 Rphi .658>0; no all-n positivity.
* n15 below n9 absolute .429682791149 needs .272263379765 (38.79%) cut; per-symbol n15 .046796411 vs n9 .047742532; n12 .046590690; no theorem forbids/no evidence.

## 5. Guidance for w1/w2/w4

1. Continue mutation/anneal from **new n15** (non-block rank5 D539, MI4ln7), and from n12new; hitting check16806; RREF/sign canonicalization; seeds new n15,n12new, old n15,D141,K6r²,D149,D171. New n15 shows non-block high-MI rank5 can improve; deepen local search.
2. Non-product 18D shears/twists on new n15⊕L3 or general rank6 planes may lower n18 .854437 below additive; product exact additive/no product beats sum; **only nonproduct coupling can go below factor sums**.
3. Factor lattice: n12new .046590690 per-symbol best; new n15 .046796411 second; H3 .050830, n6 .049475, n9 .0477425. Best current products: n15 new .701946; n18 new .854437; n21 n12new⊕n9 .988771; n24 n12new² 1.118176561; n27 n15new+n12new1.261034; n30 n15new²1.403892; n12new-based generally wins longer n.
4. Orders: identity best Rphi sampled; coordinate order search can lower R2 at Rphi cost; target/D/Rfull invariant; interleavings preserving factor internal order invariant for products; arbitrary reorder changes factors (Phase65 correction).
5. Bounds/track: Rphi≥R2; b* margin positive; Iq ratio~21.41; no Rphi≤0; all-n proof open.

## 6. Files

* `scripts/01_n15new_structure.py` → `outputs/01_n15new_structure.json` — pivot-solve D539 enumeration, trie metrics/EC/Elog/Ephi/h/gap, ranks/hitting, b* margin, Iq,60-order sample, hist, product landscape.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Reproduced:** new n15 rank5,hitting16806 bad0,D539,Z4.349988393,Rphi .701946173,R2 .429171463,RJ .318212694,Rfull−.187679887,Ea5.026707945,target2.960040339,Cfull.062514269,gap.272774710; rankA9=5,rankB6=4,MI4ln7. **vs old product:** Rphi−.009632770,R2+.013853885,target+.137454>Ephi+.127821; gap−.023486655; vs D141n15−.019797798. **n18 product:** .854436835857,D1617,R2.510422674,per.047468713 new record; improves old .001498849/.004928746/.009632770. **Landscape:** n21/n24/n27/n30 product alternatives worse than n12new-based current records. **Bounds:** Rphi≥R2;b* margin.571280;Iq ratio21.410314; no Rphi≤0/all-n; n15 below n9 needs38.79% cut. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
