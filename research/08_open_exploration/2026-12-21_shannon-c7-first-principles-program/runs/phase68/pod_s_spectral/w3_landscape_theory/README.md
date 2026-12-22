# Pod S / W3 Phase 68 CORRECTED — final D563 n15 .687484956051 and additive landscape n15..n30

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase68, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase68/pod_s_spectral/w3_landscape_theory/` only |
| status | **CORRECTED** using final verified D563 K15 identity; stale D451/D4961/D18491 removed from current outputs/docs; final B=D563 Rphi .687484956051; new records n15 .687485,n18 .839976,n21 .984332,n24 1.117168,n27 1.246573,n30 1.374970 |

**Correction notice:** earlier Phase68 draft used stale intermediate n15 D451 (.7000072712166161) and its products (D4961 n21, D18491 n24). Those are **superseded and not current**; all current numbers below use the canonical final D563 K15 from PodV. Any D451/D4961/D18491 mention is historical only.

## 0. Final n15 D563 reproduced / structure

Canonical K15 rows (PodV identity):
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]].
Pivot cols [0,1,2,5,14] after row order [0,1,2,4,3]; free cols [3,4,6,7,8,9,10,11,12,13]; direct pivot enumeration:
* **D=563**, Z=4.349988393135; hist in JSON.
* rank5; **rank first9=4, last6=5** ⇒ MI(9|6)=(4+5−5)ln7=**4ln7**; zero columns0; column nonzero counts [1,1,1,2,1,1,1,2,1,2,2,2,3,1,1].
* Hitting: 16806 nonzero c, bad0.
* Identity order:
  - **Rphi=.687484956050987** (task .6874849560509868), **R2=.425035448063415**, RJ=.307963841574779, Rfull=−.274974975057751, E[a]=5.228641366336082, target=3.078951379573974, Cfull=.060568737339024; **gap=.262449507988**.
  - EC=[.533201219,.559679249,.539899453,.595615519,.859372229,.545881289,.768954375,.976769482,1,1,1,1,1,1,1]: levels1–8 nondegenerate, levels9–15 deterministic; near-det level8 .976769, level5 .859372.
  - Elog=[.628856405,.583019527,.616551202,.524643604,.191531675,.614075182,.314525766,.030783467,0…] sum=3.503986827637.
  - Ephi=[.659568400,.633014391,.652661288,.596753933,.204085921,.660549401,.326416637,.033386365,0…] sum=3.766436335625.
  - gap per level=[.030711995,.049994864,.036110086,.072110329,.012554246,.046474219,.011890871,.002602898,0…] sum=.262449507988.
  - h=[.481944520,.467678798,.478538393,.369375795,−.024857434,.484042760,.054672135,−.166380243,−.283779840,−.150012349,−.259375308,−.236038775,−.150012349,−.228298799,−.150012349]; sum=Rphi; negatives5,8–15; positives1–4,6,7 offset.
* b* unit margin **.542727519318** positive; **Iq=14.909976934127** (10ln7−lnZ−target), ratio **21.687714** (new highest among known uniform crystals; still no universal C proof).
* 40 random full15 orders all worse Rphi: best random .749145805 (R2 .432754007); min random R2 .400981647 at Rphi .833989063; identity strongly Rphi-favorable; some orders lower R2 at Rphi cost.
* vs old n15 D539 .701946173: Rphi improves .014461216854; vs old n15 D141⊗H3 .721743971: improves .034259015112.

## 1. Factors / per-symbol (final)

| factor | n | Rphi | R2 | D | per-symbol |
|---|---:|---:|---:|---:|---:|
| **B=n15 D563 final** |15|**.687484956051**|.425035448063|563|**.045832330403**|
| A=n12new |12|.559088280290|.334066366979|153|.046590690024|
| C=n9C1 |9|.429682791149|.261451487651|41|.047742532350|
| F=n6min |6|.296847404341|.171954789950|11|.049474567390|
| L=H3 |3|.152490662954|.081251211089|3|.050830220985|

**B is now the best per-symbol factor** (.045832330<A .046590690); final D563 resolves previous disadvantage. Tensor products add Rphi/R2/RJ/Rfull/gaps/b* margins; only nonproduct shears/twists can beat additive sums; product interleavings preserving internal factor order are invariant.

## 2. Corrected additive landscape n15..n30

| n | best | Rphi | D | R2 | per-symbol | record status |
|---:|---|---:|---:|---:|---:|---|
|15| **B** |**.687484956051**|563|.425035448063|.045832330| **new n15 record** |
|18| **B+L identity** |**.839975619005**|1689|.506286659152|.046665312| **new n18 record**, beats previous .852497195 by .012521576; order search may refine |
|21| **B+F** |**.984332360392**|6193|.596990238013|.046872970| **NEW n21 record**, beats A+C .988771071439 by .004438711046 |
|24| **B+C** |**1.117167747200**|23083|.686486935715|.046548656| **NEW n24 record**, beats A²1.118176560579 by .001008813379 |
|27| **A+B** |**1.246573236341**|86139|.759101815042|.046169379| **NEW n27 record** |
|30| **B+B** |**1.374969912102**|316969|.850070896127|.045832330| **NEW n30 record** |

**n21 B+F** matches task .9843323603923446,D6193,rank7,hitting823542,R2 .596990238012978,RJ .4538548610248338,Rfull−.2268038639792032,E[a]6.99903292394196,target4.12146876540425,Cfull≈.02035. **n24 B+C** matches task1.1171677472001178,D23083,rank8,hitting5764800,R2 .6864869357148963,RJ .5105934147124415,Rfull−.3221194175783076,E[a]8.129929224589789,target4.787411307849974,Cfull≈.0115.

Other top variants (final lattice): n15 A+L .711578943,F+C .726530195,C+2L .734664117; n18 A+F .855935685,A+2L .864069606,F+C+L .879020858; n21 A+C .988771071,B+2L .992466282,A+F+L1.008426348; n24 A²1.118176561,B+F+L1.136823023,A+C+L1.141261734; n27 B+C+L1.269658410,A²+L1.270667224; n30 A+B+L1.399063899,B+F+C1.414015152,A²+F1.415023965.

**Why corrected B wins n21/n24:** B per-symbol .045832330 < A .046590690. n21 B+F weighted per=(15×.045832330+6×.049474567)/21=**.046872970** < A+C .047084337; absolute .984332360<.988771071. n24 B+C weighted per=(15×.045832330+9×.047742532)/24=**.046548656** < A² .046590690; absolute1.117167747<1.118176561. Even though F/C weaker than B, B's gain outweighs. n18 B+L .839975619 new record (per .046665312); vs previous n18 ordered .852497195 improves .012521576; vs old best A+F .8559356846 improves .015961065; vs old n9phi² .8593655823 improves .019389963. n18 order refinement identity additive .839975619; ordered search may lower slightly.

Records history: n15 old .721743971→.701946173(D539)→**.687484956051(D563)**; n18 .859365582→.855935685→.852497195→**.839975619**; n21 .988771071→**.984332360**; n24 1.118176561→**1.117167747**; n27 old1.261034453→**.1.246573236**; n30 old1.400014542? (D451 stale)→**.1.374969912**.

## 3. Bounds/Rphi≤0/limits

* Rphi≥R2 strict; B gap .262449507988; products gaps additive: n18 .839975619−.506286659=.333688960; n21 .984332360−.596990238=.387342122; n24 1.117167747−.686486936=.430680812; n27 .486471421; n30 .524899016. Equality iff uniform conditionals; none.
* b* margins additive positive: B .542727519318; n24 B+C margin=.542727519+.416840880=.959568399>0; n21 B+F positive (margin additive); all known positive. No universal/all-n lower bound.
* Iq B=14.909976934, ratio21.687714 (new max known); products weighted avg; no universal Iq≤C Rphi proof.
* Rphi≤0 would need average h≤0; B negatives5,8–15 offset positives1–4,6,7; Rphi .687485>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity.
* n15 below n9 absolute .429682791149 needs .257802165102 (37.50%) cut; per-symbol B .045832330 vs n9 .047742532; no theorem forbids/no evidence.
* Chance: B is new best factor and improves every product n15/18/21/24/27/30; local factor improvements propagate; nonproduct shears/twists may beat additive sums untested; no no-go theorem; finite lattice only; no all-n.

## 4. Files

* `scripts/01_landscape.py` → `outputs/01_landscape.json` — **rewritten final D563** K15 pivot enumeration/metrics/EC/Elog/Ephi/h, ranks/hitting, hist, b* margin/Iq,40-order sample; corrected additive lattice A,B(D563),C,F,L. Old D451 output overwritten/removed from active data.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**CORRECTED final:** D563 n15 rank5,hitting16806 bad0,D563,Z4.349988393,Rphi .687484956051,R2 .425035448063,RJ .307963842,Rfull−.274974975,Ea5.228641366,target3.078951380,Cfull.060568737; rankA9=4,rankB6=5,MI4ln7; gap.262449508;b* margin.542727519;Iq ratio21.687714. **New records:** n15 .687485(D563); n18 .839976(D1689); n21 .984332(D6193) beats .988771; n24 1.117168(D23083) beats1.118177; n27 1.246573(D86139); n30 1.374970(D316969). Stale D451/D4961/D18491 not current. **Limits:** no Rphi≤0/all-n; no theorem forbids lower; nonproduct coupling untested; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
