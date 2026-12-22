# Phase 49 submission — type transition graph: negative abstract cycle mean; no Rphi≤0

**Worker:** c7-s-w2 (task-216, tree-6be26c8968d658d3).

## Graph
12 crystals n=6..18 (n6 Rphi-min D11; n9 bestRphi D41; n9 bestR2 D39; n12 D149 edit
D149; n12 D171 primary/negative D171; n15 product D451; n15 negative shears D609/
D523; n18 n9phi² D1681, n9best² D1521, n6min³ D1331).  Node at each trie prefix;
type=sorted conditional triple over d_i∈{−1,0,+1} rounded12; cost h(R)=φ(C)−
P(nonzero)ln(1/u1).  Node sum equals Rphi for all12 (validated).
**134 types, 38,845 observed edges, 298 distinct pairs; closure: all edge targets
in type set; 0 types no-out, 4 no-in.**

## Min cycle mean
Min edge weight h_min=−ln7=−0.5888626057616796 at type0=(0,0,1); observed
**self-loop type0→type0**, so global minimum cycle mean = **−0.58886260576168**
(any cycle mean≥min edge weight and selfloop attains).  50 negative simple cycles
found length≤12/time30s; 29 negative-h types; examples [0],[0,13],[0,14],[0,29,3].

## Realizability
Type graph merges depths/crystals; actual trie is acyclic. Type0 runs finite:
max consecutive runs n6=4,n9phi=6,n9best=5,n12=9,n15≤10,n18≤6. Actual root-leaf
unweighted path h sums can be negative (min −1.67 n6, −2.41 n9phi, −4.39 n12D149,
−5.55 n15, −6.96 n18n9best²; negative paths e.g.1412/1521 n18n9best²), but
probabilities weight them and **expected Rphi positive for every crystal**
(.29685,.42968,.51643,.6620,.6383,.6312,.72653,.77093,.84180,.85937,1.03286,
.89054). Negative cycle is abstract finite-run/type-merging artifact; **no Rphi≤0
counterexample**.

## Caveats
12 collected crystals only; sorted rounded types; negative cycles enumerated
limited length/time but min proven via min-edge selfloop; no all-n/exact proof;
no finite-only Theta(C7) claim; all numeric.

## Files
- `scripts/01_type_graph.py`, `02_realizability.py`
- `outputs/01_type_graph.json`, `02_realizability.json`, `03_summary.json`, logs
