# W3 Phase-66 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase66, tree-6be26c8968d658d3). **Scope:** only `runs/phase66/pod_s_spectral/w3_n15new_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. New n15 reproduced

K15 rows given; cols[0,1,2,4,5]=I5, solve pivots from 3^10 free combinations. **D=539**,Z4.349988393135,hist `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}`. rank5; **rankA9=5,rankB6=4 ⇒ MI(9|6)=4ln7**; zero cols0; column counts [1,1,1,1,1,1,3,3,1,3,1,4,1,3,1]; hitting16806 bad0.

Identity: **Rphi=.701946172903685**, **R2=.429171462758733**,RJ.318212694252335,Rfull−.187679887236441,Ea5.026707944855,target2.960040338810,Cfull.0625142685451; gap=.272774710145.
EC=[.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,.562937539,1,1,.828772511,1,1,1,1]: nondeg1–6,8,11; deterministic7,9,10,12–15; near-det6 .968896,11 .828773,4 .859304.
Elog sum3.389211801569; Ephi sum3.661986511714; gap per level sum.272774710145.
h=[.481944520,.467678798,.369844966,−.024758035,.475165185,−.105860844,−.150012349,.469659046,−.199766608,−.150012349,−.014477126,−.204848834,−.217954102,−.235280787,−.259375308]; sum=Rphi; negatives4,6,7,9–15; positives1–3,5,8.

## 2. New vs old product/D141n15

| qty | old D141⊗H3 | old product n12new⊗H3 | **new n15** | new−product |
|---|---:|---:|---:|---:|
| D |423|459|539|+80|
| Ea |4.576529395|4.793284847|5.026707945|+.233423098|
| target |2.694947025|2.822586205|2.960040339|+.137454134|
| Cfull |.065291306|.063327682|.062514269|−.000813413|
| Elog sum |3.117787471|3.237903783|3.389211802|+.151308018597|
| Ephi sum |3.416690996|3.534165148|3.661986512|+.127821363566|
| R2 |.422840447|.415317578|**.429171463**|+.013853884691|
| **Rphi** |.721743971|.711578943|**.701946173**|**−.009632770340**|
| gap |.298903524|.296261365|**.272774710**|−.023486655|
| RJ |.349594442|.333045779|.318212694|−.014833084|
| Rfull |+.033949362|−.063153469|−.187679887|−.124526418|

Improvements: vs product **−.009632770340**; vs old D141n15 **−.019797798259**. R2 worse +.013853885 vs product.
**Mechanism:** Rphi=Ephi−target; target+.137454134>Ephi+.127821364⇒Rphi−.009632770. R2=Elog−target; Elog+.151308019>target gain⇒R2+.013853885. Gap−.023486655. Ea+.233423,target+.137454,Cfull down; EC reshaped high MI4ln7 near-det6/11, more target while φ deficit controlled; Z same,D539+80,hist shifts higher.

## 3. n18 product new n15⊕H3

Additive: Rphi=**.8544368358573348**,D=**1617**,R2=**.510422673847386**,per-symbol**.047468713103185**.
- old n12new⊕n6min .8559356846356164 → improves .0014988487783; old n9phi² .8593655822778619 → improves .0049287464205; old n15product⊕H3 .864069606197 → improves .0096327703396.
- old n18 D1683/1681; new D1617; per .047468713<old .047551982/.047742532; >n12new .046590690.
- b* margin additive new n15 .571280043658+H3 .152485126292=**.723765169950>0**.
- Iq n15new=15.028887974890 (10ln7−lnZ−target), ratio21.410314 within known max21.4968.

## 4. Additive landscape from new n15

| product | n | D | Rphi | R2 | per-symbol | vs current |
|---|---:|---:|---:|---:|---:|---|
| **new n15⊕H3** |18|1617|**.854436835857**|.510422673847|.047468713103| **new n18 record** |
| new n15⊕n6min |21|5929|.998793577250|.601126252709|.047561598917| worse than n21 best n12new⊕n9 .988771071439 |
| new n15⊕n9bestRphi |24|22099|1.131628964053|.690622950410|.047151206835| worse than n24 n12new²=1.118176560579 |
| new n15⊕2H3 |21|4851|1.006927498811|.591673884936|.047948928515| worse than n21 best |
| new n15² |30|290521|1.403892345807|.858342925517|.046796411527| worse than n12new-based |
| new n15⊕n12new |27|82467|1.261034453193|.763237829738|.046704979748| per-symbol>n12new .04659069 |

**Propagation:** new n15 per-symbol .0467964115 improves old n15 product .0474385962 but >n12new .0465906900. Hence new n15 sets new n15 and n18 records; for n21/n24/n27/n30, n12new-based combinations (n12new⊕n9 .988771 per .047084337; n12new² n24 1.118176561 per .04659069) remain better. Best lever factors: n12new .046590690, new n15 .046796411; products additive; nonproduct coupling only way below sum.

## 5. Order/bounds/Rphi≤0

60 random full15 permutations all Rphi worse than identity: best random .794959477 (perm[1,4,9,8,0,13,11,10,12,5,14,7,6,2,3],R2 .490187160); min random R2 .398365467 at Rphi .857184821,RJ .288776209. Identity strongly Rphi-favorable; order can lower R2 below identity .429171 at Rphi cost; nonexhaustive15!.

Rphi≥R2; new gap .272774710 strict; equality iff all conditional laws uniform on support C=1/m a.s. Phase54 b* margin .571280044; n18 .723765170; no universal/all-n lower. Rphi≤0 needs avg h≤0; positive levels1–3,5,8 dominate negatives; Rphi .701946>0; Rphi≤0⇒R2≤0; no candidate; D149 negativeR2 Rphi .658>0.

n15 below n9 .429682791149 needs .272263379765 (38.79%) cut; per-symbol n15 .046796411 vs n9 .047742532; n12 .046590690; no theorem/no evidence.

## 6. Guidance

1. Continue mutation/anneal from new n15 (nonblock rank5 D539, MI4ln7) and n12new; hitting check16806; RREF/sign canonicalization; seeds new n15,n12new,old n15,D141,K6r²,D149,D171; deepen.
2. Nonproduct 18D shears/twists on new n15⊕L3 or general rank6 may lower n18 .854437 below additive; no product beats sum; only nonproduct coupling can.
3. Factor lattice: n12new .046590690 best per-symbol; new n15 .046796411 second; H3 .050830,n6 .049475,n9 .0477425. Best current products n15 .701946,n18 .854437,n21 n12new⊕n9 .988771,n24 n12new²1.118176561,n27 1.261034,n30 new n15²1.403892; n12new-based wins longer n.
4. Orders identity best Rphi sampled; order search R2 tradeoff; target/D/Rfull invariant; interleavings preserving factor internal order invariant; arbitrary reorder changes factors.
5. Track Rphi≥R2,b* margin positive,Iq ratio~21.41; no Rphi≤0; all-n proof open.

## Files

- `scripts/01_n15new_structure.py` → `outputs/01_n15new_structure.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Reproduced new n15:** rank5,hitting16806 bad0,D539,Z4.349988393,Rphi.701946173,R2.429171463,RJ.318212694,Rfull−.187679887,Ea5.026707945,target2.960040339,Cfull.062514269,gap.272774710; rankA9=5,rankB6=4,MI4ln7. **vs old product:** Rphi−.009632770,R2+.013853885,target+.137454>Ephi+.127821,gap−.023486655; vs D141n15−.019797798. **n18:** .854436835857,D1617,R2.510422674,per.047468713 new record; improves old by.001498849/.004928746/.009632770. **Landscape:** n21/n24/n27/n30 alternatives worse than n12new-based current. **Bounds:** Rphi≥R2;b* margin.571280;Iq ratio21.410314; no Rphi≤0/all-n; n15 below n9 needs38.79%. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
