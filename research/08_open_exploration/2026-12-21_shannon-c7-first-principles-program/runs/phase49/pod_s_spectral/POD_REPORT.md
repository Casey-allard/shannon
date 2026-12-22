# Pod S — POD_REPORT (Phase 49)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-216` |
| Phase | 49 — weighted finite-state transition graph from observed conditional row types; min cycle mean/non-closure; Rphi≤0/cycle counterexample |
| Write scope | `runs/phase49/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-49 complete; w5 semi-audit final pass:true,audit_complete:true |

## Headline
**Observed row-type graph has a negative minimum cycle mean / negative cycle (graph-level cycle counterexample), but it is NOT a realizable P_n Rphi≤0 counterexample. All actual crystal Rphi remain positive; no Rphi≤0 and no new realizable R2≤0 in Phase49.**

## Cost and graph-level result
**h(R)=φ7(C(R))−Pnonzero·L**, L=ln(1/u1)=.58886260576168; Rphi=Σ_i E[h(R_i)]; h∈[−L,ln3]; deterministic nonzero h=−L; deterministic zero h=0; negative h needs concentrated C with nonzero mass.

- **w2:** 12 crystals n6–18,134 unique types,38845 observed edges,298 distinct type pairs; closure all targets in type set true,0 no-out types. **Min cycle mean −0.5888626057616796 = −ln7 at observed self-loop type0=(0,0,1) deterministic nonzero.** 50 negative simple cycles (len≤12),29 negative-h types; e.g. [0]−.5888626,[0,13]−.4098607,[0,14]−.3628938,[0,29,3]−.2702046,[0,20]−.2466395. Self-loop attains global min possible mean (min edge weight).
- **w3 C0 D39:** V18,E51,h range[−.588862606,.459231468]; observed self-loops deterministic nonzero id6→id6/id5→id5 weight−.588862606,zero id14→14 weight0. Karp min cycle mean **−.588862606** cycle[6]; actual weighted trie Rphi .516431574789>0.
- **w4 independent:** 85 types,212 edges,22 negative-h states; type6=(0,0,1) h−.5888626057616796 self-loop true,outdeg14; Karp min **−0.5888626057616761** argmin vertex6. Explicit cycles: [6]−.5888626; 2-cycle [6,8] (0,0,1)↔(0,.11557,.88443) mean **−.409860690658**; 3-cycle [6,4,31] mean **−.175371320068**; Bellman 72→31→6 mean−.016872202759418. Negative rows contribute negative weighted h (n9base−.884,D171−1.251,n18−1.768) but positive-h rows dominate.
- w1 n9 graph pending/no output at wrap (script only); equivalent C0 graph from w3.

## Realizability — why graph negative cycle is not physical Rphi≤0
Trie graph depth-acyclic; type graph merges nodes across depths/crystals. Type0 deterministic-nonzero chains finite: max runs n6=4,n9phi=6,n9best=5,n12=9,n15≤10,n18≤6. Self-type edge occurrences finite (n9base98,n9Rphibest139,D171468,D149570,Rphibest434,tensor276,n15 1096,n18 3920). Root-to-leaf unweighted path h sums can be negative (min n6−1.6726,n9phi−2.4102,n9best−3.4803,n12D149−4.3934,D171−3.6817,n15−5.5524,n18 n9best²−6.9606; many leaves n18 n9best²1412/1521,n9phi²1484/1681) **but probabilities make expected Rphi positive for every crystal:** n6 .296847; n9phi .429682791149/n9best .516431574789; n12 D149 .661999,D171 .638259,negativeR2 .631184; n15 .726530,.770931,.841805; n18 .859366,1.032863,.890542. Weighted path-sum matches Rphi for all12. Repeating self-loop would require infinite forced nonzero tail with zero/asymptotically vanishing prefix mass and incompatible suffix/context law; row type not sufficient Markov state (same type different children). w3 realizability: need consistent invariant weighted Markov flow μ on types/branches, flow conservation over all positive outgoing symbols/exits, child row type equal actual suffix conditional in consistent projective crystal family unbounded depth, closure, stationary Σμh≤0; abstract union/self-loop meets none. Rphi≥R2 from φ≥−lnC; Rphi≤0 would require average h≤0 with substantial mass on deterministic-nonzero/concentrated rows; no physical example; no all-n proof.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: independently checked graph edges/weights/cycles/min mean arithmetic; flagged graph-level negative min cycle mean NOT realizable P_n/hitting Rphi≤0; actual crystal Rphi positive; no Rphi≤0/new realizable R2≤0 in Phase49; semi-audit only (no full independent graph rebuild). w2/w3/w4 docs present; w1 incomplete fallback. **Open:** abstract negative min cycle mean−.5888626 computed; no realizable Rphi≤0 counterexample; negative cycles nonphysical due type-merging/finite forced runs; global realizable negative-cycle search open; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE49_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_graph_n9/ (INCOMPLETE),
w2_graph_large/, w3_cycle_theory/, w4_independent_cycles/, w5_phase49_audit/.
