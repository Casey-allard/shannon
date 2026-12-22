# W3 Phase-69 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase69, tree-6be26c8968d658d3). **Scope:** only `runs/phase69/pod_s_spectral/w3_structure_guidance/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Final n15 D563 canonical PodE structure

K15 rows canonical (pivots[0,1,2,5,9],free[3,4,6,7,8,10,11,12,13,14]) same rowspace as parent basis. Direct pivot enum: **D=563**,Z4.349988393135; rank5; **rankA9=4,rankB6=5 ⇒ MI(9|6)=4ln7**; zero cols0; column counts [1,1,1,2,1,1,1,2,1,2,2,2,3,1,1]; hitting16806 bad0; RREF free degrees50.
Identity: **Rphi=.687484956050987** (PodV exact .6874849560509868),**R2=.425035448063415**,RJ.307963841574779,Rfull−.274974975057751,Ea5.228641366336082,target3.078951379573974,Cfull.060568737339024; **gap=.262449507988**.
EC=[.533201219,.559679249,.539899453,.595615519,.859372229,.545881289,.768954375,.976769482,1,1,1,1,1,1,1]: nondeg1–8,deterministic9–15; near-det8 .976769,5 .859372.
Elog sum3.503986827637; Ephi sum3.766436335625; gap per level sum.262449507988.
h=[.481944520,.467678798,.478538393,.369375795,−.024857434,.484042760,.054672135,−.166380243,−.283779840,−.150012349,−.259375308,−.236038775,−.150012349,−.228298799,−.150012349]; sum=Rphi; negatives5,8–15; positives1–4,6,7.
b* margin**.542727519318**; Iq=**14.909976934127**, ratio**21.687714** (highest known; no universal C proof).
40 random orders all worse identity Rphi: best random.749145805(R2.432754007); min randomR2.400981647 at Rphi.833989063.
vs old records: D539 .701946173 improves .014461216854; D141n15 .721743971 improves .034259015112.

## 2. Final n18 D1689 canonical

PodE best_known: K18=canonical D563 rows padded last3 zeros + row(0^15,1,2,3); **order identity[0..17]**; pivots[0,1,2,5,9,15]; rank6; first15=5,last3=1,k6⇒MI(15|3)=0; hitting117648 bad0; D1689;Z5.836946568353.
Additive: **Rphi=.839975619004637** (reported .8399756190046381/.8399756190046421 differ4e−15 rounding; PodE exact .83997561900463664342),**R2=.506286659152068**,RJ.38921505266345,Rfull−.193723763969098,Ea5.992889329447282,target3.528988426579691,Cfull.0356051616092349; gap**.333688959853**; per-symbol**.046665312**.
**Ordered vs identity:** current .8399756190046381 vs identity .8399756190046421 is 4e−15 float rounding, not genuine separate order improvement; canonical best_known order is identity. Product interleavings preserving internal factor order invariant; arbitrary reorders n15 factor and generally worsen Rphi (40 random all worse).
n18 records: .859365582→.855935685→old ordered .852497195→**final .839975619**; improves old best .012521576, old A+F .015960065, old n9phi² .019389963.

## 3. Symmetry/order/local probe

Sign flips ±1 group2^15=32768 preserve hitting/D/weights/conditionals/Rphi,R2,RJ,Rfull fixed order; **D563 sign orbit16384, stab2**; canonicalize RREF+sign; quotient≤16384. Column scaling only±1. Row GL5 invariance. Order: identity best Rphi sampled; random40 all worse; some cut R2 at Rphi cost.
**Local60 single-entry probe** (random free entries rows0–4, new≠old, hit16806): **33/60 valid(55%)**,27 invalid; valid D481–595; **none lowers Rphi .687484956051**; 3 valid symmetry/equal (D563,Rphi same): [3,11]3→4,[2,6]2→5,[3,11]3→4; 30 strictly worse **.695840–.955602** (best distinct .695840449 at [3,14]0→2,D571,R2.438166412,Rfull−.298546452; next .703830721 at [0,12]/[0,14],D563). Min local R2 **.399698393** at [1,14]3→5 or [1,12]6→1,D555,Rphi.771765110. Immediate single-entry no lower; need multi-entry/anneal/uphill.

## 4. Guidance

1. Deep multi-entry/anneal in50 free RREF entries with hitting rejection/repair/SA; seed D563,n12new,old D539/n15; target near-det/deterministic reshaping: EC nondeg1–8,near-det8 .976769,5 .859372; h negatives5,8–15 offset positives1–4,6,7.
2. Pivot/orbit changes beyond[0,1,2,5,9]; column shears/multi-entry; order hillclimb/DP (identity best Rphi sampled; some lower R2); sign flips symmetry only.
3. n18 local edits expensive D1689,hitting117648 (~7× n15); mutate n15 factor then tensor H3 cheaper; nonproduct 18D shears/twists/line placement untested could beat .839975619.
4. Final factor lattice per-symbol: **B D563 .045832330 (best)** < A .046590690 < C .047742532 < F .049474567 < L .050830221. B improves n15 .687485,n18 .839976,n21 B+F .984332(beats old A+C .988771),n24 B+C1.117167(beats A²1.118177),n27 A+B1.246573,n30 B²1.374970; local B improvements propagate.
5. Bounds: Rphi≥R2 strict; B gap.262449508,n18 gap.333688960; b* margins B.542727519,n18 additive.695212645>0; Iq B ratio21.687714,n18≈21.498; no universal Iq≤C Rphi. No universal lower/all-n.
6. Rphi≤0 needs avg h≤0; B negatives5,8–15 offset positives1–4,6,7; Rphi.687485>0; no candidate; Rphi≤0⇒R2≤0. n15 below n9 .429682791149 needs**.257802165102(37.50%)** cut; per-symbol B .045832330 vs n9 .047742532; no theorem/no evidence. Local single-entry no lower; deeper anneal/repair/multi-entry/nonproduct may; finite evidence only; no no-go theorem.

## Files

- `scripts/01_final_probe.py` → `outputs/01_final_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** D563 rank5,pivots[0,1,2,5,9],rankA9=4,rankB6=5,MI4ln7,hitting16806 bad0,D563,Z4.349988393,Rphi.687484956051,R2.425035448063,RJ.307963842,Rfull−.274974975,Ea5.228641366,target3.078951380,Cfull.060568737,gap.262449508,b* margin.542727519,Iq ratio21.687714; sign orbit16384/stab2; local60:33 valid,3 equal,30 worse Rphi,none lower; best distinct.695840449;minR2.399698393 at Rphi.771765110. **n18:** D1689,rank6,pivots[0,1,2,5,9,15],hitting117648 bad0,identity canonical order; Rphi.839975619004638(rounding-equivalent identity; no genuine order gain);gap.333688960;b* margin.695212645;per.046665312. **Limits:** no lower found; no theorem forbids; multi-entry/anneal/pivot orbit/n18 nonproduct untested; no Rphi≤0/all-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
