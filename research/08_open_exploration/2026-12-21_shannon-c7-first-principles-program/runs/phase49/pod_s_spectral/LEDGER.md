# Pod S — Phase 49 LEDGER (task-216, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BJ1 | Cost h(R)/Rphi identity | VERIFIED w3/w2 | h=φ(C)−Pnonzero·L,L=.58886260576168; Rphi=ΣE[h]; range[−L,ln3]; actual weighted path sums match Rphi for all12 crystals. |
| BJ2 | w2 type graph/min cycle mean | VERIFIED | 12 crystals,134 types,38845 edges,298 pairs; closure true,no-out0; min cycle mean−.5888626057616796 at observed selfloop type0=(0,0,1) h−L;50 negative simple cycles len≤12;29 negative-h types; actual Rphi positive. |
| BJ3 | w3 C0 graph/theory | VERIFIED | V18,E51,D39,h range[−.588862606,.459231468]; selfloops id6/id5 −.588862606,zero id14 weight0; Karp min−.588862606 cycle[6]; actual Rphi.516431574789>0; realizability conditions/invariant Markov flow; no physical counterexample/all-n. |
| BJ4 | w4 independent graph | VERIFIED-ish numeric | 85 types,212 edges,22 negative-h; type6 selfloop,outdeg14; Karp min−.5888626057616761 argmin6; negative cycles [6]−.5888626,[6,8]−.409860690658,[6,4,31]−.175371320068,72→31→6−.016872202759418; finite self-edge occurrences; negative rows outweighed; no Rphi≤0/R2≤0. |
| BJ5 | Realizability | ASSESSED | Trie depth-acyclic; type graph merges depths/crystals; type0 max runs finite4–10; negative path sums exist but expected Rphi positive all crystals (.296847–1.032863); infinite selfloop requires zero-mass forced tail/incompatible suffix; not P_n Rphi≤0. |
| BJ6 | w1 n9 graph | INCOMPLETE | Script only/no output at wrap; not used/audited; equivalent n9 C0 graph independently w3. |
| BJ7 | w5 semi-audit | pass:true | final pass true,audit_complete true; checked graph weights/cycles/min mean; flagged graph-level negative cycle not realizable Rphi≤0; no Rphi≤0/new realizable R2≤0 Phase49; semi-audit only. |
| BJ8 | Open | OPEN | Graph-level negative min cycle mean−.5888626 computed; no realizable Rphi≤0 counterexample; global realizable negative-cycle search open;float64 only;no exact cert;no all-n proof;no finite-only Θ;corridor unchanged. |

## One-line outcome
Observed row-type transition graph has negative min cycle mean−.5888626057616796 via deterministic-nonzero selfloop [0,0,1] h−ln7;50 negative cycles; independent w3 C0 graph V18 E51 min−.588862606, w4 85types min−.5888626057616761/explicit cycles. But abstract type-merging/finite-run artifact: max runs4–10, negative path sums outweighed, actual crystal Rphi positive .296847–1.032863; no realizable Rphi≤0/no new realizable R2≤0; w5 pass true; w1 incomplete;float64;no all-n;corridor unchanged.
