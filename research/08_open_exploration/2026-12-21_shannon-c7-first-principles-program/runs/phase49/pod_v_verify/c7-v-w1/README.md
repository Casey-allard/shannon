# c7-v-w1 — Phase-49 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 49 (goal round 48), shared
task-217, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase49/pod_v_verify/c7-v-w1/`; phase0–48 and other pod dirs read-only.
Pinned env as assigned. Baseline docs `README_phase48_baseline.md`,
`submission_phase48_baseline.md`; phase48 hash baseline
`outputs/phase48_hashes_baseline.json`.

## Answer

**No complete Θ(C7)/H−L proof or counterexample; no actual R_phi≤0; no new
minimizer/drop below n9 `.429682791149`, n6 `.296847404346` or n3 H
`.152490662954`; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤
θ(C7)=3.3176672073940954`; α(C7⁴)=108 NEVER upper** (authority108–112,
Lean114). Finite-type findings are **observed finite enumeration**, not a
theorem. E w5 PTC PASS3/3 independently verifies minimizer values/tries.

**Four support-shape families {singleton, adjacent_pair, gap2_pair, triple}
are support-closed in the observed extracted tries** (E w5
support_shape_closure True,new_shapes[],nonclosing[]; E w4 limited subset
True). **But exact probability-pattern states are NOT four:** E w2
six-crystal union has **30 distinct (support,probability) patterns and75
observed transitions** (support sizes 1:1,2:6,3:23; E w5 PTC confirms);
observed union-closure is finite/tautological, not all-n theorem.

**Formal abstract type graphs contain negative h-nodes and negative
directed cycles** (Karp min mean −.58886260576168 at deterministic-nonzero
self-loop). These are **context-collapsed abstract union cycles, not
realizable Markov paths/R_phi≤0 counterexamples**; per-crystal reconstructed
R_phi stays positive. One Pod S w3 theory sentence “No negative cycle found
in baseline observed graph” contradicts its own result
(karp_min_cycle_mean −.5888626057616795, negcycle node6 self-loop); correct
it. **Current n15 lowest `.726389806580` (Phase30 n12bestRphi⊕line) is
omitted by E w1/w2/w5, which use higher product `.726530195490` by
+.000140388910**; “six minimizers” extraction is incomplete for n15.

Own code/receipts: `scripts/audit_finitetype_phase49.py` →
`outputs/finitetype_phase49_audit.json`.

## 1. Verified minimizer tries/values (E w5 PTC PASS3/3)

- n6 D11 R_phi **.29684740434135826**,R2 .17195478994956326,nodes46;
- n9 C1 D41 R_phi **.4296827911491299**,R2 .26145148765148063,nodes243;
- n9best D39 R_phi .5164315747890063,R2 .006290758767102833,nodes185;
- n12 D141 R_phi **.5692533082091229**,R2 .34158923568116917,nodes1090;
- n15 product D451 R_phi **.7265301954904904**,R2 .4334062776010481,nodes2719;
- n18 D1681 R_phi .8593655822982713,R2 .5229029753029795,nodes10206;
- n21 D5043 R_phi1.0118562452520021,R2 .6041541863917321,nodes21973.
E w1 rows_count 46,243,1090,2719,10206,21973 and K values match; E w2/PodS
graphs agree ~e−11/e−12. **n15 used is not lowest:** Phase30
.7263898065799976 (n12bestRphi⊕line,R2 .4298510834396949) lower by
.000140388910 than product; E w1/Ew2/Ew5 all use product, so n15 pattern/
shape counts are from a higher crystal and current n15 lowest omitted.

## 2. Support-shape closure vs probability-pattern closure

- E w5 PTC check `support_shape_closure:True`,new_shapes[],nonclosing[];
  union transition graph only S/A/G/T (triple→ triple1402,single7162,
  adj398,gap2602; singleton→single23050,gap28,triple1779,adj6; etc).
- E w4 closure_shapes True,outgoing_shapes[] on six rows n6 K D13 R_phi
  .328820, n6 K* D11 .328195, n9C1 D41 .429683,n9bestD39 .516432,
  n12 WitnessA D171 .631184,n15 K*+n9best D429 .844626; **missing current
  n12 Rphi-best D141,n18,n21,n6 Rphi-min** (used n6 K/K*, not .296847).
  Its closure is limited finite sample.
- E w5 spans E w1 six rows (correct n6 Rphi-min,n12D141,n18,n21; n15
  product not lowest). So support-shape closure is finite observed, not
  all-n theorem.
- **Probability patterns:** E w2 union of six extracted crystals has30
  distinct (support,probability) patterns;75 observed transitions;
  per-crystal pattern counts n6 5,n9 13,n12 28,n15 16,n18 13,n21 14;
  support sizes23 triple,6 pair,1 singleton. `every_transition_inside_union`
  True and every endpoint lies in global30 by construction/observation;
  observed-transition closure is tautological, not fixed-point for
  unobserved contexts. E w5 PTC confirms30 states/75 transitions and no new
  support shape. Four-shape hypothesis only coarse support families; exact
  probability/KKT states ≥30 in finite sample, values continuous; no finite
  four-state probability closure/transition theorem.

## 3. Formal negative h/cycles — abstract, not realizable

h(R)=φ(C)−P(d_i≠0|R)ln(1/u1); deterministic nonzero h=−ln(1/u1)
=−.5888626057616796, deterministic zero h=0.

- **Pod S w2:**134 types,38845 observed edges→298 distinct edges,
  closure_all_edge_targets True,n_types_no_out0/no_in4,cycles145,**negative
  cycles50**, min mean −.5888626057616796 at type[0,0,1] self-loop; other
  negative cycles [0,13]−.40986069,[0,14]−.36289381,[0,29,3]−.27020463,
  [0,20]−.24663952,[0,53]−.14424912. Crystal node-sum R_phi positive
  .296847–1.032863.
- **Pod S w4:**85 types,212 edges,negative states22,min_h
  −.5888626057616796,Karp min mean −.5888626057616761 at id6 q[0,0,1]
  self-loop, another negative cycle mean −.0168722; crystal
  R_phi_from_types positive .429683,.516432,.638259,.661999,.573899,
  .593695,.843854,1.032863.
- **Pod S w3 baseline n9:**V18,E51,D39,h range[−.5888626,.4592315],
  karp_min_cycle_mean −.5888626057616795,negcycle node6 self-loop
  q[0,1,0]. **Its theory text “No negative cycle found in baseline
  observed graph” contradicts its own result; flag/correct.**
- All are formal cycles in ABSTRACT union graphs collapsing distinct
  prefix contexts/x; deterministic-nonzero self-loop cannot be iterated as
  consistent crystal; w3 theory explicitly says abstract union cycles may
  not lift. They are NOT realizable R_phi≤0 paths/counterexamples. Exact
  per-crystal node-mass sums positive; no actual R_phi≤0.

## 4. Per-type R_phi contributions

W_t=Σ_state:type t weight(s)φ(C(s)), R_phi=Σ_tW_t−target.
- n9 C1 D41: triple15,single218,pair_adjacent4,pair_gap2 6; contributions
  triple1.971019067559,pairadj .087104425348,pairgap2 .080019226518,
  single0; sum2.138142719425−target1.708459928276=.429682791149.
- n9best D39: triple1.7057141222,pairadj .306040909753,pairgap2
  .154224357873,single0; sum2.165979389826−1.649547815037=.516431574789.
- n6 Rphi-min: triple Ephi1.232611096662,mass2.0; adjacent_pair
  .106753693510,mass.163830341; singleton Ephi0,mass3.836169659;
  sum1.339364790172−target1.042517385830=.296847404341.
- n12 D141: triple50 Ephi2.678311536966 plus singleton/pairs; E w5 full
  totals verify. E w4 per-row contributions all stored. Singleton
  deterministic contributes zero; high-visit triple dominates; no negative
  actual per-type contribution in six crystals. E w4 n6 K/K* higher
  .32882/.328195 are non-minimizers not used as current min.

## 5. Theory closure caveat (E w3)

State=(level,prefix x~,conditional law next symbol); support shape S/A/G/T;
support closure requires every reachable positive child law shape in set;
probability closure needs finite closed exact patterns/C-transition
weights; KKT constraints on probabilities do not imply support/probability
closure or exclusion of omitted symbols; observed finite closure not proof.
Support closure sufficient only for finite-state aggregation, not necessary
for R_phi positivity; closure failure does not refute R_phi>0. E w3 did no
extraction/closure yes-no itself; w1/w2/w4 data govern. Good theoretical
caveat; no all-n theorem.

## 6. Verdict / carried

No complete Θ proof/counterexample; no actual R_phi≤0; no new minimizer/
drop; corridor unchanged; α(C7⁴)=108 never upper. Four support shapes
observed closed;30 probability patterns/75 transitions; formal negative
cycles abstract/non-realizable; n15 current lowest omitted by E w1/w2/w5.
No proof finite closure all-n/KKT positivity; finite observations only; R2
negative crystals Phase46/47 remain valid finite witnesses; R_phi all actual
tested positive; no Θ bound.

Carried: n6 Rphi .296847404346,n9C1 .429682791149,n9best .516431574789,
n12D141 Rphi .569253308209 (R2 .341589235681),n15 lowest .726389806580
(Phase30),n18 .859365582298,n21 1.011856245252; R2 neg D149 DP
−.098152577055 with R_phi+.643255619926; R_phi positivity unproved but
actual tested positive; R_phi≥R2≥RJ; Phase48 continuous C1 vertex no drop;
Phase47 D141 DP new Rphi record; Phase46 R2 positivity refuted finite n12;
Phase45 P5 structural min H×p2 R2 .392719957157/R_phi .584176013899,
invalid w1 npy discarded,no P5 LP vertex; Phase44 semigroup products
matched R2 but n12 non-product refuted lower bound;n9 b indecomposable/
sheared;no KKT proof; Phase42 P4 corrected gaussian/sparse R2 .948095/
.904328,R_phi1.160974/1.118162;E w4 raw .215/.412 falsified missing u;
Phase41 no P6 LP vertex;known n6 corrected; Phase40 general n21
improvements vs seed only; Phase39 covering expected uncovered703.0674689;
Phase38 mixtures positive/far above n9; phase33 late G3 cert
R2≥.006262318627345616>0 local only; Phase32–26 findings carried;
α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase49.json`, `outputs/phase49_claim_audit.json`,
`outputs/finitetype_phase49_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
