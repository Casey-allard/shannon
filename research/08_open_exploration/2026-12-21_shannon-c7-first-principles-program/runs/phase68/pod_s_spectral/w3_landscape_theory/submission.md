# W3 Phase-68 CORRECTED submission to `c7-pod-s` — final D563 n15 and additive lattice

**Worker:** `c7-s-w3` (timeline solve-phase68, tree-6be26c8968d658d3). **Scope:** only `runs/phase68/pod_s_spectral/w3_landscape_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

**CORRECTION:** earlier Phase68 draft used stale intermediate n15 D451 .7000072712166161 and products D4961/D18491. Those are superseded and **not current**; all current numbers use final verified D563 canonical K15. Outputs/script/README overwritten.

## 1. Final n15 D563 reproduced

Canonical K15 rows as given (PodV identity); pivots[0,1,2,5,14] after row order[0,1,2,4,3], free[3,4,6,7,8,9,10,11,12,13]. Direct pivot enumeration:
- **D=563**,Z=4.349988393135,rank5; **rankA9=4,rankB6=5 ⇒ MI=(4+5−5)ln7=4ln7**; zero cols0; column counts [1,1,1,2,1,1,1,2,1,2,2,2,3,1,1]; hitting16806 bad0.
- Identity: **Rphi=.687484956050987** (task .6874849560509868), **R2=.425035448063415**,RJ.307963841574779,Rfull−.274974975057751,Ea5.228641366336082,target3.078951379573974,Cfull.060568737339024,gap**.262449507988**.
- EC=[.533201219,.559679249,.539899453,.595615519,.859372229,.545881289,.768954375,.976769482,1×7]; nondeg1–8, deterministic9–15; near-det8 .976769,5 .859372.
- Elog sum3.503986827637; Ephi sum3.766436335625; gap per level sum.262449507988.
- h=[.481944520,.467678798,.478538393,.369375795,−.024857434,.484042760,.054672135,−.166380243,−.283779840,−.150012349,−.259375308,−.236038775,−.150012349,−.228298799,−.150012349]; sum=Rphi; negatives5,8–15, positives1–4,6,7.
- b* margin**.542727519318**; Iq=**14.909976934127**,ratio**21.687714** (new max known; no universal proof).
- 40 random orders all worse Rphi (best random.749145805,R2.432754007); min randomR2.400981647 atRphi.833989063.
- vs old n15 D539 .701946173 improves .014461216854; vs old D141n15 .721743971 improves .034259015112.

## 2. Factors/per-symbol final

| factor | n | Rphi | R2 | D | per-symbol |
|---|---:|---:|---:|---:|---:|
| **B=n15 D563** |15|**.687484956051**|.425035448063|563|**.045832330403**|
| A=n12new |12|.559088280290|.334066366979|153|.046590690024|
| C=n9C1 |9|.429682791149|.261451487651|41|.047742532350|
| F=n6min |6|.296847404341|.171954789950|11|.049474567390|
| L=H3 |3|.152490662954|.081251211089|3|.050830220985|

**B now best per-symbol** (.045832330<A .046590690). Tensor additive Rphi/R2/RJ/Rfull/gap/b* margin; only nonproduct coupling beats sums; interleavings preserving factor internal order invariant.

## 3. Corrected additive landscape n15..n30

| n | best | Rphi | D | R2 | per-symbol | status |
|---:|---|---:|---:|---:|---:|---|
|15| **B** |**.687484956051**|563|.425035448063|.045832330| new n15 record |
|18| **B+L identity** |**.839975619005**|1689|.506286659152|.046665312| new n18 record; beats .852497195 by .012521576; order refine possible |
|21| **B+F** |**.984332360392**|6193|.596990238013|.046872970| **new n21 record**, beats A+C .988771071439 by .004438711046 |
|24| **B+C** |**1.117167747200**|23083|.686486935715|.046548656| **new n24 record**, beats A²1.118176560579 by .001008813379 |
|27| **A+B** |**1.246573236341**|86139|.759101815042|.046169379| new n27 record |
|30| **B+B** |**1.374969912102**|316969|.850070896127|.045832330| new n30 record |

n21 B+F matches task .9843323603923446,D6193,rank7,hitting823542,R2.596990238012978,RJ.4538548610248338,Rfull−.2268038639792032,Ea6.99903292394196,target4.12146876540425. n24 B+C matches task1.1171677472001178,D23083,rank8,hitting5764800,R2.6864869357148963,RJ.5105934147124415,Rfull−.3221194175783076,Ea8.129929224589789,target4.787411307849974.

Other variants: n15 A+L .711578943,F+C .726530195,C+2L .734664117; n18 A+F .855935685,A+2L .864069606,F+C+L .879020858; n21 A+C .988771071,B+2L .992466282,A+F+L1.008426348; n24 A²1.118176561,B+F+L1.136823023,A+C+L1.141261734; n27 B+C+L1.269658410,A²+L1.270667224; n30 A+B+L1.399063899,B+F+C1.414015152,A²+F1.415023965.

**Why B wins:** per-symbol B .045832330<A .046590690<C .047742532<F .049474567<L .050830221.
- n21 B+F per=(15×.045832330+6×.049474567)/21=**.046872970** < A+C .047084337; absolute .984332360<.988771071.
- n24 B+C per=(15×.045832330+9×.047742532)/24=**.046548656** < A² .046590690; absolute1.117167747<1.118176561.
n18 B+L .839975619 new record (per.046665312); vs previous .852497195 improves.012521576; vs old best A+F .855935685 improves.015960065; vs old n9phi² .859365582 improves.019389963.

Records: n15 .721743971→.701946173(D539)→**.687484956051(D563)**; n18 .859365582→.855935685→.852497195→**.839975619**; n21 .988771071→**.984332360**; n24 1.118176561→**1.117167747**; n27 old1.261034453→**1.246573236**; n30→**1.374969912**.

## 4. Bounds/Rphi≤0/limits

Rphi≥R2 strict; B gap.262449508. Product gaps additive: n18 .333688960,n21 .387342122,n24 .430680812,n27 .486471421,n30 .524899016. Equality iff all conditional laws uniform on support C=1/m; none.
b* additive positive: B .542727519; C .416840880; A .458254768; L .152485126; n24 B+C .959568399>0; n21 B+F additive positive. No universal/all-n lower.
Iq B=14.909976934,ratio21.687714 (new max known); products weighted averages; no universal Iq≤C Rphi proof.
Rphi≤0 needs avg h≤0; B negatives5,8–15 offset positives1–4,6,7; Rphi .687485>0; no candidate; Rphi≤0⇒R2≤0.
n15 below n9 .429682791149 needs .257802165102 (37.50%) cut; per-symbol B .045832330 vs n9 .047742532; no theorem/no evidence.
B new best factor improves every product n15/18/21/24/27/30; local factor gains propagate; nonproduct shears/twists untested; no no-go theorem; finite lattice only; no all-n.

## Files

- `scripts/01_landscape.py` → `outputs/01_landscape.json` rewritten final D563; stale D451 output overwritten/removed.
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**CORRECTED final:** D563 n15 rank5,hitting16806 bad0,D563,Z4.349988393,Rphi.687484956051,R2.425035448063,RJ.307963842,Rfull−.274974975,Ea5.228641366,target3.078951380,Cfull.060568737; rankA9=4,rankB6=5,MI4ln7; gap.262449508;b* margin.542727519;Iq ratio21.687714. **New records:** n15 .687485(D563),n18 .839976(D1689),n21 .984332(D6193) beats.988771,n24 1.117168(D23083) beats1.118177,n27 1.246573(D86139),n30 1.374970(D316969). **Stale D451/D4961/D18491 not current.** **Limits:** no Rphi≤0/all-n; no theorem forbids lower; nonproduct untested; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
