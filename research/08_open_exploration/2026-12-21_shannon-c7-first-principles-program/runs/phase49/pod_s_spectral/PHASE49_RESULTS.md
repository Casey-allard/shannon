# Pod S — PHASE 49 RESULTS (task-216, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase49/pod_s_spectral/`. **Status:** Phase-49 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** build weighted finite-state transition graph from observed conditional
row types; compute minimum cycle mean or show non-closure; seek Rphi≤0/cycle
counterexample.

# HEADLINE: observed type graph has a NEGATIVE minimum cycle mean / negative
# cycle (graph-level cycle counterexample), but it is NOT a realizable P_n
# Rphi≤0 counterexample. All actual crystal Rphi remain positive.

**Formal cost (w3):** at prefix u row type R=q(·|u) over next difference
symbol d_i∈{0,+1,−1}; C(R)=Σp²; Pnonzero=P(d_i≠0|R); L=ln7·u1=ln(1/u1)=
.58886260576168. **h(R)=φ7(C(R))−Pnonzero·L**; target=E[a]L=Σ_i E[Pnonzero]L,
so **Rphi=Σ_i E[h(R_i)]**. h range [−L,ln3]; deterministic nonzero h=−L;
deterministic zero h=0; negative h requires concentrated C with nonzero mass.

**Graph-level negative cycle / min cycle mean (w2,w3,w4):**
- w2:12 crystals n6–18,134 unique row types,38845 observed edges,298 distinct
  type pairs; observed closure all targets in type set true,0 no-out types.
  **Global min edge weight / min cycle mean = −ln7 = −0.5888626057616796 at
  type0=(0,0,1) deterministic nonzero, via observed self-loop type0→type0.**
  **50 negative simple cycles enumerated (length≤12),29 negative-h types.**
  Examples [0] self-loop −.5888626; [0,13] mean−.4098607; [0,14]−.3628938;
  [0,29,3]−.2702046; [0,20]−.2466395. Since no edge weight below h_min, the
  self-loop attains the global minimum possible cycle mean.
- w3 C0 baseline D39 observed graph V18,E51,h range[−.588862606,.459231468]:
  observed self-loop deterministic nonzero id6→id6 (and id5→id5) weight
  −.588862606; deterministic zero id14 self-loop weight0. Karp DP min cycle
  mean **−.588862606** (Bellman-Ford cycle[6]); actual weighted trie
  Rphi=.516431574789>0.
- w4 independent graph85 types,212 edges;22 negative-h states; type6=(0,0,1)
  h−.5888626057616796 self_loop true,outdeg14; Karp min cycle mean
  **−0.5888626057616761** argmin vertex6. Also explicit Bellman negative
  cycle 72→31→6 mean **−.016872202759418** with h .4754973519,.0627486456,
  −.5888626058 (cycle length3). So both min self-loop and longer negative
  cycles observed.
- **w1 n9 graph pending/no output at wrap (script only); equivalent C0 graph
  independently from w3.**

**Realizability: finite runs, no Rphi≤0 (w2,w3):** trie graph is depth-acyclic;
type graph merges nodes across depths/crystals. Type0 deterministic-nonzero
chains are finite: max consecutive run n6=4,n9phi=6,n9best=5,n12=9,n15≤10,
n18≤6. Root-to-leaf unweighted path h sums can be negative (min n6−1.6726,
n9phi−2.4102,n9best−3.4803,n12D149−4.3934,n12D171−3.6817,n15−5.5524,
n18 n9best²−6.9606; many leaves negative: n18 n9best² 1412/1521, n9phi²
1484/1681 etc), **but probabilities make expected Rphi positive for every
actual crystal:** n6 .296847; n9phi .429682791149/n9best .516431574789; n12
D149 .661999,D171 .638259,negativeR2 .631184; n15 .726530,.770931,.841805;
n18 .859366,1.032863,.890542. Weighted path-sum check matches Rphi for all12
crystals.
So negative min cycle mean is an **abstract type-merging / unweighted
finite-deterministic-run artifact**, not an actual cycle and **not an
Rphi≤0 crystal counterexample**. Repeating self-loop would need infinite
forced nonzero tail having zero/asymptotically vanishing prefix mass and
incompatible suffix/context law; row type not sufficient Markov state
(same type different children); no consistent invariant Markov flow/measure
achieved. **No Rphi≤0 and no R2≤0 in Phase49** (previous Phase46/47 R2≤0 at
n12/n15 still has Rphi .631–.842>0). Graph-level negative cycle exists; no
physical Rphi≤0 counterexample.

**w3 theory:** h range/bounds; realizability conditions for a negative physical
cycle: consistent invariant Markov flow μ on types/branches, all positive
outgoing transitions/exits conservation, child row type equals actual suffix
conditional in consistent projective crystal family across unbounded depth,
closure, stationary average Σμh≤0; abstract union graph/self-loop meets none.
Rphi≥R2 from φ≥−lnC; Rphi≤0 would require average h≤0 with substantial mass
on deterministic-nonzero/concentrated rows. No all-n proof; no physical
negative cycle.

**Audit/status/open:** w5 semi-audit final **pass:true,audit_complete:true**:
independently checked graph edges/weights/cycles/min mean and flagged that
graph-level negative min cycle mean is NOT a realizable P_n/hitting crystal
Rphi≤0 counterexample; actual crystal Rphi positive; no Rphi≤0/R2≤0 in
Phase49. w2/w3/w4 docs present; w1 incomplete fallback. **Open:** graph-level
negative cycle/min mean−.5888626 computed; no realizable Rphi≤0 counterexample;
negative cycle nonphysical due type-merging/finite forced runs; global
realizable negative-cycle search open; no all-n proof; float64 only; no
exact/interval cert; no finite-only Θ claim; corridor unchanged.

## Files
`PHASE49_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_graph_n9/` (INCOMPLETE),
`w2_graph_large/`, `w3_cycle_theory/`, `w4_independent_cycles/`,
`w5_phase49_audit/`.
