# w5_phase49_audit — Phase 49 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-216** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. No Phase49 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/verify_phase49_audit.json` (valid JSON).

## Target / known context
h(R)=φ(C)−P(nonzero)ln(1/u1), Rφ=sum E[h]. Known prior Rφ: n9 C1 .429682791149129/C0 .5164315747890063; n6 .2968474043464966; n12 .5692533082091198; n18 product1.0328631495780098. R2≤0 known n12 −.09165432488815961; R2≤Rφ so Rφ≤0⇒R2≤0.

## Pending
No Phase49 w1/w2/w4 graphs/edges/weights/cycle means/negative cycles/closure/hitting realizability or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- Actual crystals all Rφ positive: n6 .296847; n9 .429683/.516432; n12 .631184/.638259/.661999; n15 .726530/.770931/.841805; n18 .859366/1.032863/.890542. No Rφ≤0.
- **w2 graph:**134 types,38845 edges,298 pairs,closure true,no out0; min cycle mean −.5888626057616796 at self-loop type0=(0,0,1) h=−ln7;50 negative simple cycles len≤12,29 negative-h types; type0 max run4–10; path h sums min n9−2.41,n12−4.39,n15−5.55,n18−6.96 but expected Rφ positive.
- **w4:**85 types,212 edges;type6=(0,0,1) h−.58886 outdeg14; Karp min mean−.5888626057616761; explicit cycle72→31→6 mean−.0168722. Independent graph-level reproduction.
- **Graph-level only:** negative cycle is type-merging/finite deterministic-run artifact, not realizable Rφ≤0 crystal; needs consistent Markov/stationary measure. w3 h range/negative-h/incompatible edges/Rφ≥R2 qualitative. No full independent graph recompute; no Rφ≤0/no new R2≤0 in Phase49 (R2≤0 already Phase46 n12); no finite-only Θ claim.

## w1 full n9 graph outputs audited
Nodes185/243/139/119/121;57 types(56 observed+terminal h0),158 edges; realized Σh matches Rφ≤2.7e−15; closure true. Karp min mean −.5888626057616761=−ln(1/u1) at deterministic-nonzero self-loop types R+=(0,0,1),R−=(1,0,0);2 negative selfloops,13 negative2-cycles,12 negative-h types. R+→R+ and R−→R− each occur66 times levels2–6; actual Rφ positive all planes (C1 .429682791149 min). Graph-level artifact ignoring probability/entry/terminal/finite depth, NOT Rφ≤0 counterexample; DFS explosion, Karp exact. No Rφ≤0; no new R2≤0; no finite-only Θ claim.
