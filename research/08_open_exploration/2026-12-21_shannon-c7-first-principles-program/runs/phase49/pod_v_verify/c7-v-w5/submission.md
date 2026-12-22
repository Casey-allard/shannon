# c7-v-w5 Phase-49 submission — six minimizers extracted; four SUPPORT shapes close trivially but NOT four-state probability/KKT closure (30 global patterns, n12 triple38, extended134 types); formal negative cycles (min mean −.5888626) are abstract union artifacts not realizable negative-Rφ trajectories/counterexamples; actual Rφ positive; no Rφ≤0/no below n9; no Θ proof/counterexample; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof and NO Θ/H−L counterexample; R2 positivity remains REFUTED. Rphi: NO Rphi≤0 and NO Rphi below n9 .429682791149 found; Rphi positive current minima n6 .296847404341,n9C1 .429682791149,n12 .569253308209,n15 .726530195490,n18 .859365582298,n21 1.011856245252; overall tested min n3 H .152490662954. Phase49 extraction verified six minimizers: nodes/D n6 46/11 R2.171954789950;n9C1 243/41 .261451487651;n9best185/39 .006290758767;n12 1090/141 .341589235681;n15 2719/451 .433406277601;n18 10206/1681 .522902975303;n21 21973/5043 .604154186392; w1/w5 independent match≤2e−11. Four support shapes singleton/adjacent_pair/gap2_pair/triple close across all observed transitions—TRUE but trivial/tautological (any nonempty subset of local3 positions maps to one of four). NOT finite four-state probability/KKT closure: Pod E w2 six minimizers distinct assigned-probability patterns per crystal n6 5,n9 13,n12 28,n15 16,n18 13,n21 14; global30 patterns75 transitions, observed-union closure trivial; w5 distinct probability patterns n12 triple38,singleton3,gap2 11,adjacent8 etc; Pod S extended graph134 sorted types298 edges (w4 independent85 types212 edges)—conventions differ but all>>4. Pod E w4 partial missing n6 Rphi-min,n12 D141,n18,n21 flagged; n15 uses .726530195 vs possibly lower .72638980658 flag. Per-type Ephi: singleton C=1 phi0 always; triple dominates (n9C1 triple1.971019,gap2.080019,adjacent.087104;n12 triple2.678312 etc); Rphi=sumEphi−target positive. Formal negative cycles exist in abstract type graph: Pod S w2 min cycle mean−.5888626057616796 at singleton [0,0,1] self-loop,50 negative of145; w4 Karp independent−.5888626057616761,negative states22, negative 3-cycle mean−.0168722; h=phi(C)−P(nonzero)ln(1/u), deterministic nonzero h−.58886. BUT abstract union edges from incompatible prefixes/crystals may not lift to consistent Markov law; w3 theory says not realizable; baseline V18 no negative cycle; actual crystal Rphi sums all positive; no negative-Rphi trajectory/counterexample constructed. Hence negative formal cycles NOT counterexample/no Rphi≤0. No finite-state/all-n proof;noΘ;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent our poll;no pycache from me.


## P49-MINIMIZER-EXTRACTION-VALID — VALID EXTRACTION: six minimizer values/D/node counts/per-type Ephi verified independently; singleton zero/triple dominates; n15 coverage flag

**Pod:** Pod E w1/w2/w5, Pod S w2/w4 + my audit  
**Claim:** Extract prefix conditional row supports/probability patterns/transitions and per-type Rphi for current n6/n9/n12/n15/n18/n21 Rphi minimizers.

**Checks:**
- `values`: Pod E w1 & w5 independent D-trie extraction matches: n6 Rphi=.29684740434135826,R2=.1719547899495633,D11,rows/nodes46; n9 C1 Rphi=.42968279114913055,R2=.26145148765148174,D41,nodes243; n9best Rphi=.5164315747890063,R2=.006290758767102833,D39,nodes185; n12 D141 Rphi=.5692533082091185,R2=.34158923568116384,D141,nodes1090; n15 Rphi=.7265301954904886/4904899,R2=.4334062776010454,D451,nodes2719; n18 Rphi=.8593655822982682,R2=.5229029753029648,D1681,nodes10206; n21 Rphi=1.0118562452519155,R2=.6041541863916109,D5043,nodes21973. w5 differences Rphi≤2.1e−11,R2≤5e−13.
- `pertype`: Pod E w5 per-type Ephi mass sums: n6 triple Ephi1.232611096662,singleton0,adjacent_pair.106753693510 (no gap2? n6 Rphimin used); n9C1 triple1.971019067559,singleton0,gap2.080019226518,adjacent_pair.087104425348; n9best triple1.705714122200,gap2.154224357873,adjacent_pair.306040909753,singleton0; n12 triple2.678311536966,singleton0,gap2.114524620641,adjacent_pair.021327128309; n15 triple3.203630164221,singleton0,adjacent_pair.193858118858,gap2.080019226518; n18 triple3.942038135118,singleton0,gap2.160038453036,adjacent_pair.174208850696; n21 triple4.544565845078,singleton0,gap2.160038453036,adjacent_pair.174208850696. Singletons always C=1,phi=0; triples dominate. Rphi=sum Ephi−target positive.
- `scope`: extraction valid/current minimizers; n15 used product .726530195 not possibly-lower prior .72638980658 — coverage flag; no global/all-n claim.

**Exact checks/outcomes:**
- six minimizers values/D/nodes above;w1/w5 independent match;n12 D141 new .569253308209/n12 R2 .341589235681;n21 1.011856245252
- per-type Ephi: singleton0;triple dominates (n9C1 triple1.971019,gap2.080019,adjacent.087104);n12 triple2.678312;target separate
- n15 coverage uses .726530195 product not strict lowest .72638980658 flagged;extraction valid no all-n proof

**Verdict:** VALID EXTRACTION: six minimizer values/D/node counts/per-type Ephi verified independently; singleton zero/triple dominates; n15 coverage flag
**Proof gaps:** n15 not absolute known lowest; finite tested only; no all-n; noΘ
**Prior art:** prefix conditional trie/phi envelope standard;internal Phase49
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/rphi_trie_extract.json; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase49_report.txt

## P49-SUPPORT-SHAPES-CLOSED-TRIVIAL — VALID CONDITIONAL: four support shapes are closed across all transitions, but trivially/structurally; not a four-state probability/KKT finite closure; no all-n proof

**Pod:** Pod E w4/w5, Pod S w2 + my audit  
**Claim:** Test closure of four KKT support shapes across all transitions.

**Checks:**
- `shapes`: Four normalized support shapes: singleton size1 {0}; adjacent_pair size2 distance1; gap2_pair size2 distance2 endpoints; triple size3 contiguous normalized. Pod E w5 support_shape_closure True,new_shapes[],nonclosing[]; w4 closure_shapes True,outgoing_shapes[] on available6 rows; every parent→child transition stays in these four shapes. w5 transition graph union counts triple→{triple1402,singleton7162,adjacent398,gap2 602};singleton→{singleton23050,gap2 8,triple1779,adjacent6};adjacent_pair→{singleton812,adjacent2,gap2 2};gap2_pair→{singleton1226,adjacent2,gap2 4}.
- `why`: Any conditional next-symbol support is a nonempty subset of the local three positions {−1,0,1}; up to translation/reflection/normalization there are exactly four shapes; so support-shape closure is structural/tautological for any face point, independent of KKT or minimizer. It does NOT imply finite closure of probability states/KKT parameters. No new support shape found across tested crystals; w4 partial set but w5/w2 six-minimizer extraction same four.
- `scope`: support-shape closure VALID but coarse/trivial; finite-state/probability closure is separate and fails four-state sufficiency (see P49-FINITE-STATE-CLOSURE). No proof Rphi positivity/all-n.

**Exact checks/outcomes:**
- four support shapes singleton/adjacent pair/gap2 pair/triple;w5 closure True,new_shapes[],nonclosing[];w4 partial closure True outgoing[]
- transition union counts recorded; any nonempty subset of local3 positions yields one of four shapes (tautology)
- does not imply finite probability/KKT state closure;no positivity/all-n proof

**Verdict:** VALID CONDITIONAL: four support shapes are closed across all transitions, but trivially/structurally; not a four-state probability/KKT finite closure; no all-n proof
**Proof gaps:** support-only criterion coarse; probability patterns many; no KKT closure theorem;noΘ
**Prior art:** local 3-symbol support classification standard;internal Phase49
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase49_report.txt; .../pod_e_entropy/members/c7-e-w4/outputs/support_trie.json

## P49-FINITE-STATE-CLOSURE-NOT-ESTABLISHED — CONDITIONAL/REFUTED as four-state closure: support shapes close trivially, but probability/KKT states do NOT reduce to four—30 global patterns/38 n12 triple patterns/134 extended types; observed-union closure tautological; w4 partial; no finite-state/all-n proof

**Pod:** Pod E w2/w4/w5, Pod S w2/w4 + my audit  
**Claim:** Whether four KKT support shapes close as finite states/transition graph; probability patterns/quantifiers.

**Checks:**
- `patterns`: Pod E w2 six current minimizers: distinct (support,assigned-probability) patterns per crystal n6 5,n9 13,n12 28,n15 16,n18 13,n21 14; global union30 distinct patterns,75 observed transitions, every transition inside observed30 union (trivial observed closure), outgoing_shapes for all30. w5 distinct probability patterns by shape: n6 triple4,singleton3,adjacent2;n9C1 triple15,singleton3,gap2 5,adjacent2;n9best triple5,gap2 4,adjacent6,singleton3;n12 triple38,singleton3,gap2 11,adjacent8;n15 triple19,singleton3,adjacent2,gap2 5;n18 triple15,singleton3,gap2 5,adjacent2;n21 triple17,singleton3,gap2 5,adjacent2.
- `extended`: Pod S w2 extended graph (12 crystals incl D149/D171/negativeR2,n15/n18 products): total_types_sorted134,distinct_edges298,observed edges38845,closure_all_edge_targets_in_types True (observed union),types_no_out0,types_no_in4,cycles145,negative50. Pod S w4 independent types_count85,edges212 (different crystal/type conventions). Counts differ from Pod E w2 30 because assigned-vs-sorted/probability rounding/crystal set differ—flag convention sensitivity.
- `verdict`: Four support shapes do NOT close as finite probability/KKT states: at least30 (support,probability) patterns among six minimizers, up to38 triple patterns at n12 alone,134 sorted types in extended graph. Observed-union closure is tautological (all observed targets included); no closed four-state transition table/KKT parameter set; probability patterns vary with n/crystal and n12 adds new patterns not in n6/n9. Pod E w4 partial missing n6 Rphi-min,n12 D141,n18,n21 (used n6 K/K* .328 not .296847) so cannot certify global closure. No finite-state/all-n proof.

**Exact checks/outcomes:**
- w2 six minimizers patterns counts 5,13,28,16,13,14;global30 patterns75 transitions;closure only observed union of30 trivial
- w5 distinct probability patterns per shape: n12 triple38,singleton3,gap2 11,adjacent8;n6 triple4;counts sensitive convention
- Pod S extended134 sorted types298 edges;w4 85 types212 edges; w4 partial missing n6Rphimin/n12D141/n18/n21; four-state probability/KKT closure not established;no all-n proof

**Verdict:** CONDITIONAL/REFUTED as four-state closure: support shapes close trivially, but probability/KKT states do NOT reduce to four—30 global patterns/38 n12 triple patterns/134 extended types; observed-union closure tautological; w4 partial; no finite-state/all-n proof
**Proof gaps:** no closed parameter/KKT state set;counts convention-sensitive;w4 missing minimizers;no positivity proof;noΘ
**Prior art:** finite-state/KKT support stratification standard;internal Phase49
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_shapes.json; .../pod_s_spectral/w2_graph_large/outputs/01_type_graph.json; .../pod_s_spectral/w4_independent_cycles/outputs/01_type_cycles.json

## P49-FORMAL-NEGATIVE-CYCLES-NOT-COUNTEREXAMPLE — CONDITIONAL/NOT COUNTEREXAMPLE: formal type-graph negative cycles exist (min mean−.588863,karp−.588863) but are abstraction/union artifacts not shown realizable; actual Rphi positive; no Rphi≤0/no Θ counterexample

**Pod:** Pod S w2/w3/w4, Pod V + my audit  
**Claim:** Negative formal cycle means in type graph: do they give Rphi≤0 or counterexample?

**Checks:**
- `numbers`: Pod S w2 extended graph: cycles145,negative_cycles50,min_cycle_mean−.5888626057616796 at single type [0,0,1] singleton C=1,h=−ln(1/u)=−.5888626 self-loop; other negative cycles mean−.40986069 [0,13],−.3628938 [0,14],−.2702046 [0,29,3], etc. Pod S w4 independent: types85,edges212,min_h−.5888626057616796,negative_states22,karp_min_cycle_mean−.5888626057616761,argmin vertex6; negative_cycle len3 with mean−.0168722027594 (h of id72 .475497 etc combined). w3 baseline_n9 graph V18,E51 h_range[−.5888626,.4592315],negative_nodes include deterministic nonzero h−.58886 and deterministic zero h0; reports no negative cycle in baseline observed graph.
- `interpretation`: h(R)=φ(C)−P(d_i≠0|R)ln(1/u); Rphi=Σ_i E h(R_i) (target distributed per level). Negative h for concentrated/deterministic nonzero rows. Abstract union type graph edges from different prefixes/crystals may be incompatible; a cycle in union need not lift to any consistent prefix/Markov law. w3 theory explicitly: realizability requires Markov stationary measure with transition probs R_j(sigma) and next-type conditionals matching observed continuations; abstract cycle combining edges from incompatible positions not realizable. All actual crystal Rphi sums positive (.296847..1.011856) and type-graph per-crystal sums match.
- `verdict`: Formal negative cycle means are real graph computations but NOT a proven realizable negative-Rphi path/counterexample; no Rphi≤0 found; no construction of consistent Markov chain realizing negative cycle. So cycle mean negative is an obstruction/flag, not counterexample. Do not claim Rphi≤0 or Θ counterexample.

**Exact checks/outcomes:**
- Pod S w2 min cycle mean−.58886260576168 [0,0,1] self-loop;50 negative cycles/145;w4 independent Karp−.58886260576168,85 types212 edges,negative states22
- h=phi−pnz ln1/u; deterministic nonzero h−.5889;abstract union cycles may not lift to consistent prefix/Markov law (w3 theory)
- actual crystal Rphi all positive .296847..1.011856; baseline V18 no negative cycle; no realizable negative cycle constructed; not counterexample/no Rphi≤0

**Verdict:** CONDITIONAL/NOT COUNTEREXAMPLE: formal type-graph negative cycles exist (min mean−.588863,karp−.588863) but are abstraction/union artifacts not shown realizable; actual Rphi positive; no Rphi≤0/no Θ counterexample
**Proof gaps:** realizability of abstract cycles unproved;no Markov construction;edge/oracle/count conventions;no all-n proof;noΘ
**Prior art:** trie type graph/Karp/Bellman-Ford h decomposition standard;internal Phase49
**Receipts:** .../pod_s_spectral/w2_graph_large/outputs/01_type_graph.json; .../pod_s_spectral/w3_cycle_theory/outputs/01_cycle_theory.json; .../pod_s_spectral/w4_independent_cycles/outputs/01_type_cycles.json

## P49-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; R2 dead; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; updated Rphi status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `status`: R2 positivity REFUTED Phase46/47 (most-negative−.098152577054815 D149); R_J/Rfull earlier refuted. Rphi positive tested: current minimizers n6 .296847404341,n9C1 .429682791149,n12 .569253308209,n15 .726530195490,n18 .859365582298,n21 1.011856245252; negative-R2 n12 witnesses .631184/.658238/.643256; overall tested min n3 H .152490662954. No Rphi≤0/no below n9 in Phase48 coset search; Phase49 finite-type extraction no new bound. Rphi sole live positive relaxation unproved all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2 positivity refuted;Rphi positive tested no Rphi≤0;minimizer list above;finite-type cycle negative not realizable counterexample;Rphi all-n unproved;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; R2 dead; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no all-n Rphi proof;no finite-state closure;no realizable negative cycle;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-49
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE48_SYNTHESIS.md

## P49-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Prefix conditional trie extraction, support-shape/KKT stratification, type graph/Karp negative-cycle detection, h=phi−pnz ln1/u decomposition standard;internal Phase49;no external prior hit.
- `hygiene`: Roots absent our poll (Pod E root later21:43:28). No pycache phase49 at poll;no npy from me;no Pod T. Pod E w4 support_trie incomplete: missing n6 Rphi-min orbit (used n6 K/K* .32882/.32819 not .296847),n12 Rphi-best D141 (used WitnessA .631184),n18,n21; its closure True partial not full closure audit; flagged. Pod S w2 extended graph includes12 crystals but misses new n12 D141 Rphi-best .569253? It lists D149,D171,n15,n18 etc; D141 appears in w4 with Rphi .573899 old order not .569253—coverage inconsistency flagged. Pod S w4 85 types/212 edges vs Pod S w2 134 sorted types/298 edges vs Pod E w2 30 global assigned-probability patterns—different conventions/crystal sets/rounding; counts sensitive, none yields four probability states. w4 crystals types_count0 in per-crystal record likely reporting bug but global types_count85; flag. w5 independent matches six minimizer values/nodes and per-type; w1/w2 valid. n15 used .726530195 product rather than prior possibly lower .72638980658—flag. Formal negative cycles flagged not realizable counterexample. No Rphi≤0; no Rphi below n9; no all-n proof/noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent poll;no pycache;w4 partial missing minimizers flagged;w4 types_count0 reporting bug;n15 .726530 vs .7263898 coverage flag;convention counts30/85/134
- no Rphi≤0;formal negative cycles not counterexample;no finite-state closure/no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase49.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof and NO \u0398/H\u2212L counterexample; R2 positivity remains REFUTED. Rphi: NO Rphi\u22640 and NO Rphi below n9 .429682791149 found; Rphi positive current minima n6 .296847404341,n9C1 .429682791149,n12 .569253308209,n15 .726530195490,n18 .859365582298,n21 1.011856245252; overall tested min n3 H .152490662954. Phase49 extraction verified six minimizers: nodes/D n6 46/11 R2.171954789950;n9C1 243/41 .261451487651;n9best185/39 .006290758767;n12 1090/141 .341589235681;n15 2719/451 .433406277601;n18 10206/1681 .522902975303;n21 21973/5043 .604154186392; w1/w5 independent match\u22642e\u221211. Four support shapes singleton/adjacent_pair/gap2_pair/triple close across all observed transitions\u2014TRUE but trivial/tautological (any nonempty subset of local3 positions maps to one of four). NOT finite four-state probability/KKT closure: Pod E w2 six minimizers distinct assigned-probability patterns per crystal n6 5,n9 13,n12 28,n15 16,n18 13,n21 14; global30 patterns75 transitions, observed-union closure trivial; w5 distinct probability patterns n12 triple38,singleton3,gap2 11,adjacent8 etc; Pod S extended graph134 sorted types298 edges (w4 independent85 types212 edges)\u2014conventions differ but all>>4. Pod E w4 partial missing n6 Rphi-min,n12 D141,n18,n21 flagged; n15 uses .726530195 vs possibly lower .72638980658 flag. Per-type Ephi: singleton C=1 phi0 always; triple dominates (n9C1 triple1.971019,gap2.080019,adjacent.087104;n12 triple2.678312 etc); Rphi=sumEphi\u2212target positive. Formal negative cycles exist in abstract type graph: Pod S w2 min cycle mean\u2212.5888626057616796 at singleton [0,0,1] self-loop,50 negative of145; w4 Karp independent\u2212.5888626057616761,negative states22, negative 3-cycle mean\u2212.0168722; h=phi(C)\u2212P(nonzero)ln(1/u), deterministic nonzero h\u2212.58886. BUT abstract union edges from incompatible prefixes/crystals may not lift to consistent Markov law; w3 theory says not realizable; baseline V18 no negative cycle; actual crystal Rphi sums all positive; no negative-Rphi trajectory/counterexample constructed. Hence negative formal cycles NOT counterexample/no Rphi\u22640. No finite-state/all-n proof;no\u0398;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent our poll;no pycache from me.",
 "key_findings": [
  "six minimizers extracted verified values/D/nodes;per-type Ephi singleton0/triple dominates;w1/w5 independent match",
  "four support shapes closed TRUE trivial; NOT four-state probability/KKT closure:30 global patterns,per crystal5/13/28/16/13/14,n12 triple38,extended134 sorted types/298 edges,w485/212; w4 partial missing minimizers flagged",
  "formal negative cycles min mean\u2212.5888626 self-loop[0,0,1],50/145,Karp w4\u2212.5888626,negative states22;abstract union not realizable Markov;baseline V18 no negative cycle;actual Rphi positive;not counterexample",
  "Per-type Ephi n9C1 triple1.971019/gap2.080019/adjacent.087104;n12 triple2.678312;Rphi=sumEphi\u2212target positive; no Rphi\u22640",
  "no finite-state/all-n proof;no \u0398 proof/counterexample;n15 coverage .726530195 vs prior .72638980658 flagged;R2 positivity refuted;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase49.txt"
 ]
}
```
