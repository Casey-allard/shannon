# Phase 49 / Pod S / c7-s-w2 — conditional row-type transition graph; negative abstract cycle

**Write scope:** this directory only (`runs/phase49/pod_s_spectral/w2_graph_large/`).
No git/installs/pycache/other-pod writes.

## Graph built from full trie nodes

12 crystals across n=6..18: n6 Rphi-min (D11), n9 bestRphi (D41), n9 bestR2 (D39),
n12 D149 edit (D149), n12 D171 primary (D171), n12 D171 negative-R2 order (D171),
n15 product n6min⊗n9phi (D451), n15 negative-n12 bestRphi shear s[5,2,0,3] (D609),
n15 negative shear s[0,0,0,2] (D523), n18 n9phi² (D1681), n18 n9best² (D1521),
n18 n6min³ (D1331).

At each trie prefix node, conditional distribution over next d_i∈{−1,0,+1};
node type = **sorted rounded probability triple** (round12). Cost
`h(R)=φ(C(R))−P(d_i≠0)ln(1/u1)`.  Node sum `Σ_i E[h_i]` validated equal to
D-trie Rphi for all12 crystals (e.g. n6min .2968474043465, n9phi .4296827911389,
n12D149 .6619989804111, D171neg .6311841667658, n15prod .7265301954854,
n18n9phi² .8593655822780 — see JSON).

Graph edges parent type→child type for observed trie transitions; edge weight
h(child type).  **134 unique sorted types; 38,845 observed edges, 298 distinct
type pairs.**  Every observed edge target is in the type set (**closure holds**);
types with no outgoing observed occurrence: 0; no incoming: 4 (root/boundary
starts).  Terminal occurrences are merged with nonterminal occurrences of same
type; no edge leaves the collected type set.

## Minimum cycle mean: negative -0.58886260576168 (abstract)

**Global minimum edge weight h = −LP = −ln7 = −0.5888626057616796**, attained at
type0 = (0,0,1) (conditional next digit deterministic nonzero: C=1, φ=0,
P(d_i≠0)=1).  The observed graph contains a **self-loop type0→type0**; therefore
it achieves the minimum possible cycle mean = **−0.58886260576168** (any cycle
mean≥min edge weight, self-loop attains it).  Enumerated 50 negative simple cycles
(length≤12 search/time30s), e.g. [0], [0,13], [0,14], [0,29,3], [0,20]; 29 types
have negative h (all have p_minus=0, deterministic-ish sorted patterns).

## Realizability / overlap assessment (`02_realizability.json`)

The type graph merges nodes from different depths/crystals; actual trie is a
depth-DAG with no real cycles.  Negative self-loop is realizable only as **finite
deterministic type0 runs**:
- max consecutive type0 run lengths: n6min4, n9phi6, n9best5, n12 D149/D171 9,
  n15 product6, n15 negRphi10, n15 negR2 8, n18 n9phi²6, n9best²5, n6min³4.
- Actual root-to-leaf unweighted path h sums can be negative (min n6 −1.67,
  n9phi −2.41, n12 −4.39/−3.68, n15 −5.55, n18 −6.96), and some paths have
  non-positive h; e.g. n18 n9best² 1412/1521 leaves negative path h; n12
  D149128/149, D171neg156/171.  But path probabilities weight these small; the
  **expected Rphi is positive for every crystal** (node sums above).
- No infinite repetition of type0 within a finite crystal; negative cycle mean is
  an abstract non-closure/type-merging artifact, not an Rphi≤0 counterexample.
  Finite type0 segments from boundary do contribute negative h but expected Rphi
  stays positive.

## Bottom line/caveats
- Negative **abstract** min cycle mean −0.58886 found; 50 negative cycles; graph
  closed under observed edges but type abstraction merges depths; no actual
  Rphi≤0 and no actual cycle.
- No proof for all crystals/all n; types from12 collected crystals only; sorted
  rounding12; no exact rational proof; no finite-only Theta(C7) claim; all numeric.

## Files
- `scripts/01_type_graph.py`, `02_realizability.py`
- `outputs/01_type_graph.json`, `02_realizability.json`, `03_summary.json`,
  `run.log`, `realiz.log`
