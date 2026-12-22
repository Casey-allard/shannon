# Pod S lead submission — Phase 49 (task-216)

- Claimed task-216; same five workers under runs/phase49/pod_s_spectral/.
- **Graph-level negative min cycle mean/negative cycle exists; NOT realizable
  P_n Rphi≤0; actual crystal Rphi all positive; no Rphi≤0/new realizable R2≤0
  in Phase49.**
- Cost h(R)=φ(C)−Pnonzero·L,L=ln(1/u1)=.58886260576168; Rphi=Σ_i E[h].
- w2:12 crystals n6–18,134 types,38845 observed edges,298 pairs; closure all
  targets in types true,no-out0; **min cycle mean −0.5888626057616796 at
  observed self-loop type0=(0,0,1) h=−ln7**;50 negative simple cycles len≤12;
  29 negative-h types. Actual Rphi all positive .296847–1.032863; type0 max
  runs finite4–10; path h sums can be negative but probabilities dominate.
- w3: C0 D39 graph V18,E51,h range[−.588862606,.459231468]; observed self-
  loops id6/id5 weight−.588862606,zero id14 weight0; Karp min−.588862606
  cycle[6]; actual Rphi.516431574789>0. Realizability conditions: invariant
  weighted Markov flow μ, flow conservation all positive outgoing symbols/
  exits, child type actual suffix law consistent projective crystal family
  unbounded depth, closure, stationary Σμh≤0; abstract union/self-loop meets
  none. Rphi≥R2; no physical negative cycle/all-n proof.
- w4 independent:85 types,212 edges,22 negative-h states; type6=(0,0,1)
  selfloop,outdeg14; Karp min−.5888626057616761 argmin6; cycles [6]−.5888626,
  [6,8]−.409860690658,[6,4,31]−.175371320068,72→31→6−.016872202759418;
  negative rows weighted h n9base−.884,D171−1.251,n18−1.768 outweighed;
  self-type occurrences finite; actual Rphi .516432,.429683,.638259,.661999,
  .573899,.593695,.843854,1.032863 positive.
- w5 semi-audit final pass:true,audit_complete:true; independently checked
  graph weights/cycles/min mean; flagged graph-level negative cycle NOT
  realizable Rphi≤0; no Rphi≤0/new realizable R2≤0 Phase49; semi-audit only.
- w1 n9 graph script only/no output at wrap; not used; equivalent C0 graph
  independently from w3. w2/w3/w4 docs present.
- Open: abstract negative min cycle mean−.5888626 computed; no realizable
  Rphi≤0 counterexample; global realizable negative-cycle search open; float64
  only; no exact/interval cert; no all-n proof; no finite-only Θ claim;
  corridor unchanged.
