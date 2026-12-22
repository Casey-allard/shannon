# c7-v-w5 (Phase 49) — six minimizers extracted; four SUPPORT shapes close trivially but NOT four-state probability/KKT closure (30 global patterns, n12 triple38, extended134 types); formal negative cycles (min mean −.5888626) are abstract union artifacts not realizable negative-Rφ trajectories/counterexamples; actual Rφ positive; no Rφ≤0/no below n9; no Θ proof/counterexample; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase49.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Minimizer extraction verified (w1/w5 independent)

- n6 Rφ .296847404341,R₂.171954789950,D11,nodes46; n9 C1
  .429682791149/.261451487651,D41,nodes243; n9best .516431574789/
  .006290758767,D39,nodes185; n12 D141 .569253308209/.341589235681,
  D141,nodes1090; n15 .726530195490/.433406277601,D451,nodes2719;
  n18 .859365582298/.522902975303,D1681,nodes10206; n21
  1.011856245252/.604154186392,D5043,nodes21973. w5 diffs Rφ≤2.1e−11,
  R₂≤5e−13. Coverage flag: n15 used product .726530195, not prior
  possibly-lower `.72638980658`.
- **Per-type Eφ:** singleton always C=1,φ=0; triple dominates.
  n9C1 triple1.971019067559,gap2.080019226518,adjacent.087104425348;
  n9best triple1.705714122200,gap2.154224357873,adjacent.306040909753;
  n12 triple2.678311536966,gap2.114524620641,adjacent.021327128309;
  n15 triple3.203630164221,adjacent.193858118858,gap2.080019226518;
  n18 triple3.942038135118,gap2.160038453036,adjacent.174208850696;
  n21 triple4.544565845078,gap2.160038453036,adjacent.174208850696.
  Rφ=ΣEφ−target positive.

## 1. Four SUPPORT shapes closed — true but trivial; four finite STATES not closed

- Four normalized support shapes: singleton size1, adjacent_pair size2
  distance1, gap2_pair size2 distance2, triple size3. w5 closure True,
  new_shapes[], nonclosing[]; w4 partial closure True. Transition union:
  triple→{triple1402,singleton7162,adjacent398,gap2 602}; singleton→
  {singleton23050,gap2 8,triple1779,adjacent6}; adjacent_pair→{singleton812,
  adjacent2,gap2 2}; gap2_pair→{singleton1226,adjacent2,gap2 4}.
- **Why trivial:** any conditional next-symbol support is a nonempty subset
  of local three positions {−1,0,1}; up to normalization exactly four
  shapes. Thus support-shape closure holds for ANY face point, independent
  of KKT/minimizer. It does **not** give four finite probability/KKT states.
- **Not finite four-state closure:** w2 six minimizers distinct
  (support,assigned-probability) patterns: n6 5,n9 13,n12 28,n15 16,n18 13,
  n21 14; **global30 patterns,75 observed transitions**, observed-union
  closure trivial. w5 distinct probability patterns by shape: n12 triple38,
  singleton3,gap2 11,adjacent8; n15 triple19; etc. Pod S w2 extended graph
  (12 crystals):134 sorted types,298 distinct edges,38845 observed edges,
  no-out0,no-in4, observed-union closure True, cycles145. Pod S w4
  independent85 types/212 edges (different convention/crystal set). All≫4.
  Probability patterns vary with n/crystal; n12 adds new patterns not in
  n6/n9. **No closed four-state parameter/KKT transition table; no
  finite-state/all-n proof.** Pod E w4 partial missing n6 Rφ-min orbit
  (used K/K* .3288/.3282 not .296847),n12 D141 (used WitnessA .631184),
  n18,n21—flagged. Pod S w4 lists n12 D141 old Rφ .573899 not new
  .569253—coverage inconsistency.

## 2. Negative formal type-graph cycles — not realizable counterexamples

- Pod S w2: **min cycle mean −.5888626057616796** at singleton type
  [0,0,1], C=1, h=−ln(1/u) self-loop; other negative means −.40986069
  [0,13], −.3628938 [0,14], −.2702046 [0,29,3]; **50 negative cycles/145**.
  Pod S w4 Karp independent −.5888626057616761, negative states22,
  negative 3-cycle mean −.0168722027594; types85.
- h(R)=φ(C)−P(d_i≠0|R)ln(1/u); deterministic nonzero has h=−.58886
  negative; negative h nodes possible. w3 theory: observed graph is an
  abstraction union of edges from different prefixes/crystals; same R may
  have different children; **abstract cycles may not lift to any consistent
  prefix/Markov law**; realizability requires stationary Markov measure with
  transition probabilities matching. Baseline V18 observed graph had no
  negative cycle (w3).
- **All actual crystal Rφ sums positive** (.296847…1.011856) and
  per-crystal type sums match. Negative formal cycle means are real graph
  computations but **not a proven realizable negative-Rφ path/
  counterexample; no Rφ≤0; no construction of consistent Markov chain**.
  Flag as obstruction, not counterexample; do not claim Rφ≤0/Θ
  counterexample.

## 3. Carried/hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity refuted Phase46/47 (most-negative
  −.098152577055 D149); R_J/Rfull earlier refuted. Rφ positive tested;
  current minima above; overall tested min n3 H `.152490662954`; negative-R₂
  n12 witnesses Rφ .631184/.658238/.643256 positive; no Rφ≤0/no below n9
  in Phase48. Rφ sole live positive relaxation unproved all-n. H u1
  Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only
  R2; B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected
  mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q
  baseline w4 vertex .159996678354<p2 .161684483225; p2 min sampled P2
  R_J/B2.
- **Hygiene:** roots absent at our poll (Pod E root later); no pycache
  phase49 at poll; no npy from me; no Pod T. w4 partial/missing minimizers
  flagged; w4 per-crystal types_count0 reporting bug though global85;
  conventions30/85/134 differ; n15 coverage flag; negative cycles not
  counterexample. **No complete proof; no corridor movement.**
