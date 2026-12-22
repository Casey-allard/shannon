# Pod S / W3 Phase 69 — structure/theory/guidance for deep search from FINAL n15 D563 .687484956051 and n18 D1689 .839975619005

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase69, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase69/pod_s_spectral/w3_structure_guidance/` only |
| status | phase-69 complete; D563 canonical PodE RREF reproduced D563,rank5,pivots[0,1,2,5,9],rankA9=4,rankB6=5,MI4ln7,hitting16806 bad0,Rphi .687484956051,R2 .425035448063; sign orbit16384/stab2; local60 single-entry:33 valid,3 symmetry-equal,30 worse, none lower; n18 canonical identity D1689,rank6,hitting117648 bad0,Rphi .8399756190046381 rounding-equivalent to identity; bounds positive; no Rphi≤0; no all-n proof |

## 0. Final n15 D563 (canonical PodE RREF) / structure

Canonical K15 rows (pivots [0,1,2,5,9], free [3,4,6,7,8,10,11,12,13,14]):
r0=(1,0,0,3,4,0,0,1,0,0,2,0,1,0,0), r1=(0,1,0,2,0,0,0,3,0,0,0,0,6,0,3), r2=(0,0,1,0,0,0,2,0,0,0,0,5,0,3,0), r3=(0,0,0,0,0,1,0,0,5,0,5,3,0,0,0), r4=(0,0,0,0,0,0,0,0,0,1,0,0,5,0,3).
Same rowspace as parent-issued basis (rank of union5); direct pivot enumeration → **D=563**, Z=4.349988393135, rank5; **rank first9=4,last6=5 ⇒ MI(9|6)=(4+5−5)ln7=4ln7**; zero columns0; column nonzero counts [1,1,1,2,1,1,1,2,1,2,2,2,3,1,1]; hitting16806 bad0; RREF open-cell degrees50.

Identity order:
* **Rphi=.687484956050987** (PodV exact .6874849560509868), **R2=.425035448063415**, RJ=.307963841574779, Rfull=−.274974975057751, E[a]=5.228641366336082, target=3.078951379573974, Cfull=.060568737339024; **gap .262449507988**.
* EC=[.533201219,.559679249,.539899453,.595615519,.859372229,.545881289,.768954375,.976769482,1,1,1,1,1,1,1]: levels1–8 nondegenerate, levels9–15 deterministic; near-det levels8 .976769,5 .859372.
* Elog=[.628856405,.583019527,.616551202,.524643604,.191531675,.614075182,.314525766,.030783467,0…] sum=3.503986827637.
* Ephi=[.659568400,.633014391,.652661288,.596753933,.204085921,.660549401,.326416637,.033386365,0…] sum=3.766436335625.
* gap Eφ−E(−lnC)=[.030711995,.049994864,.036110086,.072110329,.012554246,.046474219,.011890871,.002602898,0…] sum=.262449507988.
* h=Eφ−Epnz L=[.481944520,.467678798,.478538393,.369375795,−.024857434,.484042760,.054672135,−.166380243,−.283779840,−.150012349,−.259375308,−.236038775,−.150012349,−.228298799,−.150012349]; sum=Rphi. Negative levels5,8–15; positives1–4,6,7 offset.
* b* unit margin **.542727519318>0**; **Iq=14.909976934127**, ratio **21.687714** (highest known uniform-crystal ratio; no universal C proof).
* 40 random full15 orders all Rphi worse than identity: best random .749145805 (R2 .432754007); min random R2 .400981647 at Rphi .833989063; identity strongly Rphi-favorable; some orders lower R2 at Rphi cost.
* vs old records: D539 .701946173 → D563 improvement **.014461216854**; old D141⊗H3 .721743971 → improvement .034259015112.

## 1. Final n18 D1689 = n15final⊕L3

Canonical PodE **best_known**: K18 = canonical D563 K15 rows padded with last3 zeros + row (0^15,1,2,3); order identity [0..17]; RREF pivots[0,1,2,5,9,15]; rank6; first15=5,last3=1,k6 ⇒ MI(15|3)=0 product; hitting all **117648** nonzero bad0; D=563×3=**1689**; Z=4.349988393135×1.34183=5.836946568353.
* additive metrics: **Rphi=.839975619004637** (reported .8399756190046381/.8399756190046421 differ ~4e−15 float rounding; PodE exact Decimal .83997561900463664342), **R2=.506286659152068**, RJ=.38921505266345, Rfull=−.193723763969098, E[a]=5.992889329447282, target=3.528988426579691, Cfull=.0356051616092349; gap=.333688959853.
* **Current "ordered" .8399756190046381 vs identity product .8399756190046421 is a 4e−15 rounding difference, not a genuine separate order improvement**: canonical best_known order is identity. For D563 factor, identity order is best sampled; n18 identity order canonical. Product interleavings preserving internal factor order invariant; arbitrary full18 permutations reordering n15 factor change Rphi/R2 and generally worsen Rphi (n15 40 random all worse).
* Records: n18 old n9phi² .859365582→A+F .855935685→old ordered .852497195→**final .839975619**; improvement vs old best .012521576; vs old D451-era .852497934 .012522315; vs A+F .855935685 .015960065; vs n9phi² .019389963.
* per-symbol n18 .839975619/18=**.046665312**; old n18 .852497195 per .047360955.

## 2. Symmetry / degrees / local moves

* **Sign flips ±1:** group2^15=32768; preserve hitting/D/weights/conditionals/Rphi,R2,RJ,Rfull fixed order; **D563 sign orbit=16384, stabilizer2** (global−1). Canonicalize via RREF+sign normalize; quotient up to16384. Column scaling only±1.
* Row basis GL5 invariance; RREF canonical; free cell50 entries; pivot set [0,1,2,5,9], free [3,4,6,7,8,10,11,12,13,14]. Other pivot orbits/Grassmannian boundary untested.
* Coordinate order: preserve hitting/D/target/Rfull, change Rphi/R2; identity best Rphi sampled (40 random all worse; best random .749145805; min random R2 .400981647 at Rphi .833989063).
* **Local single-entry probe on D563** (60 random changes in free entries, rows0..4, new value≠old; hitting16806):
  * **33/60 hitting-valid (55%)**, 27 invalid; valid D range481–595.
  * **None lowers Rphi below .687484956051.** 3 valid mutations are symmetry/equal to record (D563,Rphi same): [3,11]3→4, [2,6]2→5, [3,11]3→4; remaining30 strictly worse Rphi **.695840–.955602** (best distinct .695840449 at [3,14]0→2,D571,R2 .438166412,Rfull−.298546452; next .703830721 at [0,12]/[0,14],D563).
  * R2 can be lowered: min local R2 **.399698393** at [1,14]3→5 or [1,12]6→1,D555, but Rphi .771765110; local moves trade Rphi up for R2 down.
  * Immediate single-entry neighborhood has no lower; multi-entry/anneal/uphill needed.

## 3. Candidate moves/guidance for w1/w2/w4

1. **Deep multi-entry/anneal in 50 free RREF entries** with hitting rejection/repair/SA; single-entry valid moves often raise Rphi; seed D563, n12new, old D539/n15; target near-det/deterministic levels: EC nondeg1–8, near-det8 .976769,5 .859372; h negative5,8–15 offset by positive1–4,6,7. Reshape EC toward φ small near C→1/high target while keeping hitting.
2. **Pivot/orbit changes** beyond [0,1,2,5,9]; column shears/multi-entry; coordinate order hillclimb/DP (identity best sampled for Rphi; some order cuts R2); sign orbit symmetry only.
3. **n18 local edits/search difficulty:** D1689, hitting check117648 (~7× n15); mutate n15 factor then tensor H3 cheaper than direct n18; nonproduct 18D shears/twists/line placement untested could beat additive .839975619. Product adds; only nonproduct coupling below sum.
4. Factor lattice final: B D563 per-symbol **.045832330** (best) < A n12new .046590690 < C n9 .047742532 < F n6 .049474567 < L H3 .050830221. Therefore B improves n15 .687485, n18 .839976, n21 B+F .984332 (beats old A+C .988771), n24 B+C1.117167 (beats A²1.118177), n27 A+B1.246573, n30 B²1.374970. Local B improvements propagate to all B-products; current record ladder.
5. Bounds: Rphi≥R2 strict; B gap .262449508; n18 gap .333688960. b* margins positive: B .542727519; n18 additive .695212645 (=B+H3 .152485126). Iq ratios B21.687714 (new max known), n18≈21.498; no universal Iq≤C Rphi proof. No universal lower bound/all-n proof.
6. Rphi≤0 would need avg h≤0; B negatives5,8–15 offset positives1–4,6,7; Rphi .687485>0; no candidate; Rphi≤0⇒R2≤0. n15 below n9 absolute .429682791149 needs **.257802165102 (37.50%)** cut; per-symbol B .045832330 vs n9 .047742532; no theorem forbids/no evidence. Chance: local single-entry no lower; deeper anneal/constrained repair/multi-entry/nonproduct may; finite evidence only; no no-go theorem.

## 4. Files

* `scripts/01_final_probe.py` → `outputs/01_final_probe.json` — canonical D563 D/metrics via pivot enumeration, sign orbit,60 single-entry mutation results (33 valid, equal/different), etc.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Verified/computed:** D563 canonical rank5,pivots[0,1,2,5,9],rankA9=4,rankB6=5,MI4ln7,hitting16806 bad0,D563,Z4.349988393,Rphi .687484956051,R2 .425035448063,RJ .307963842,Rfull−.274974975,Ea5.228641366,target3.078951380,Cfull.060568737; gap.262449508;b* margin.542727519;Iq ratio21.687714; sign orbit16384/stab2; local60:33 valid,3 equal,30 worse Rphi, none lower; min distinct .695840449; minR2 .399698393 at Rphi .771765110. **n18:** D1689,rank6,pivots[0,1,2,5,9,15],hitting117648 bad0,identity canonical order; Rphi .839975619004638 (rounding-equivalent to identity; no genuine new order gain); gap.333688960;b* margin.695212645; per.046665312. **Limits:** no lower found; no theorem forbids; multi-entry/anneal/pivot orbit/n18 nonproduct untested; no Rphi≤0/all-n. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
