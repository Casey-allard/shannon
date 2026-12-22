# Pod S — Phase 49 BLOCKER/HEADLINE (task-216, tree-6be26c8968d658d3)

**Graph-level NEGATIVE cycle/min cycle mean EXISTS; NOT a realizable P_n Rphi≤0
counterexample. Actual crystal Rphi all positive; no Rphi≤0/no new realizable
R2≤0 in Phase49.**

**Cost (w3):** row type R=q(·|u) over next d_i∈{0,+1,−1}; C=Σp²; Pnonzero=
P(d_i≠0|R); L=ln(1/u1)=.58886260576168; **h(R)=φ7(C)−Pnonzero·L**;
**Rphi=Σ_i E[h(R_i)]**; h∈[−L,ln3]; deterministic nonzero h=−L,zero h=0;
negative h concentrated C with nonzero mass.

**w2 graph (12 crystals n6–18):134 unique types,38845 observed edges,298
distinct type pairs; closure all observed targets in type set true;0 types no
out. Observed self-loop type0=(0,0,1) deterministic nonzero h=−ln7:
MIN CYCLE MEAN=−0.5888626057616796 (global min possible since min edge weight
=h_min). 50 negative simple cycles len≤12;29 negative-h types.** Examples
[0]−.5888626;[0,13]−.4098607;[0,14]−.3628938;[0,29,3]−.2702046;[0,20]
−.2466395. Actual crystals Rphi positive; weighted path h sum matches Rphi.

**w3 C0 D39 graph:** V18,E51,h range[−.588862606,.459231468]; observed
self-loops id6→id6/id5→id5 weight−.588862606, deterministic zero id14→14
weight0. Karp min cycle mean−.588862606 via [6]; actual weighted trie Rphi
=.516431574789>0.

**w4 independent graph:**85 types,212 edges,22 negative-h types; type6=
(0,0,1) h−.5888626057616796 self_loop true,outdeg14; Karp min cycle mean
−0.5888626057616761 argmin vertex6. Explicit negative cycles self-loop[6]
−.5888626; 2-cycle [6,8] ((0,0,1)↔(0,.11557,.88443)) mean−.409860690658;
3-cycle [6,4,31] mean−.175371320068; Bellman 72→31→6 mean−.016872202759418.
Negative rows contribute negative weighted h (n9base−.884,D171−1.251,n18
−1.768) but positive-h rows dominate. Self-type edge occurrences finite
(n9base98,n9Rphibest139,D171468,D149570,Rphibest434,tensor276,n15 1096,n18
3920).

**Realizability/no Rphi≤0:** trie graph depth-acyclic; type graph merges nodes
across depths/crystals. Type0 deterministic-nonzero chains finite: max run
n6=4,n9phi=6,n9best=5,n12=9,n15≤10,n18≤6. Root-to-leaf unweighted path h sums
can be negative (min n6−1.6726,n9phi−2.4102,n9best−3.4803,n12D149−4.3934,
D171−3.6817,n15−5.5524,n18 n9best²−6.9606; many leaves n18 n9best²1412/1521,
n9phi²1484/1681) **but probabilities make expected Rphi positive every crystal:
n6 .296847;n9phi .429682791149/n9best .516431574789;n12 .661999/.638259/
.631184;n15 .726530/.770931/.841805;n18 .859366/1.032863/.890542.** Negative
cycle mean is **abstract type-merging/unweighted finite deterministic-run
artifact**, not actual cycle, not Rphi≤0 counterexample. Repeating self-loop
would need infinite forced nonzero tail with zero/asymptotically vanishing
prefix mass and incompatible suffix/context law; row type not sufficient
Markov state; no consistent invariant weighted Markov flow μ with conservation
over all positive outgoing symbols/exits and child type actual suffix law.
**w3 realizability conditions:** invariant weighted Markov flow/measure μ on
types/branches, all used transitions positive, flow conservation over all
positive outgoing symbols/exits, child row type equal actual suffix conditional
law in consistent projective crystal family unbounded depth, closure,
stationary Σμh≤0. Abstract union/self-loop meets none. Rphi≥R2 from φ≥−lnC;
Rphi≤0 requires average h≤0 with substantial mass on deterministic-nonzero/
concentrated rows; no physical example. No all-n proof; no physical negative
cycle.

**w5 semi-audit final pass:true,audit_complete:true:** independently checked
graph edges/weights/cycles/min mean arithmetic; flagged graph-level negative
min cycle mean NOT realizable P_n/hitting Rphi≤0; actual crystal Rphi positive;
no Rphi≤0/new realizable R2≤0 in Phase49; semi-audit (no full independent
graph rebuild). w1 only script/no output at wrap; equivalent n9 C0 graph from
w3. w2/w3/w4 docs present. **Open:** abstract negative cycle/min mean
−.5888626 computed; no realizable Rphi≤0; negative cycles nonphysical due
type-merging/finite forced runs; global realizable negative-cycle search open;
float64 only; no exact cert; no all-n proof; no finite-only Θ; corridor
unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
