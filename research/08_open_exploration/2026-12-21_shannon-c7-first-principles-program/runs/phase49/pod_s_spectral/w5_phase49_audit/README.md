# w5_phase49_audit — Phase 49 cost/graph/min-cycle-mean audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-216** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase49/pod_s_spectral/w5_phase49_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** No Phase49 worker outputs at audit time (only lead dirs).

## Target / known context
Cost definition: h(R)=φ(C)−P(nonzero)ln(1/u1) per row; Rφ=sum E[h]. Known prior vertex Rφ: n9 C1 .429682791149129, C0 .5164315747890063; n6 Rφmin .2968474043464966; n12 Rφmin .5692533082091198; n18 product 1.0328631495780098. R2≤0 already known at n12 witness (−.09165432488815961); R2≤Rφ implies Rφ≤0 would force R2≤0.

## Pending
No Phase49 w1/w2/w4 graph nodes/edges/weights/cycle means/negative cycles/closure/hitting realizability or w3 theory outputs present. Cannot verify Rφ≤0 counterexample claims/non-closure. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- **Cost/known actual crystals all Rφ positive:** n6 .296847404346; n9 .429682791149/.516431574789; n12 .631184166760/.638258822395/.661998980405; n15 .726530195485/.770931476738/.841805; n18 .859365582278/1.032863149578/.890542213039. No Rφ≤0.
- **w2 abstract graph:** 12 crystals n6–18;134 types,38845 observed edges,298 distinct pairs; closure all targets in types true; n_types_no_out0. **Min cycle mean=−.5888626057616796 at self-loop type0=(0,0,1), deterministic nonzero h=−ln7**; 50 negative simple cycles len≤12;29 negative-h types; type0 chains finite max run4–10. Path h sums can be negative (n9 −2.41,n12 −4.39,n15 −5.55,n18 −6.96) but expected Rφ positive.
- **w4 independent graph:** 85 types,212 edges; type6=(0,0,1) h−.58886 outdeg14; Karp min mean −.5888626057616761; explicit cycle72→31→6 mean−.0168722. Reproduces graph-level negative cycle.
- **Interpretation:** negative min cycle mean is **abstract type-merging/finite deterministic-run artifact, NOT Rφ≤0 crystal counterexample**; cycle realizability requires consistent Markov/stationary measure. Actual Rφ all positive.
- **w3:** h range[−ln1/u,ln3]; negative h high C; incompatible edges in union; Rφ≥R2; qualitative sound; no global proof.
- Semi-audit caveat: no full independent graph rebuild; no Rφ≤0 found in Phase49 actual crystals; R2≤0 already known Phase46 n12 but not new here. No finite-only Θ claim.

## w1 full n9 graph outputs audited
- C0..C4 row-type graphs nodes185/243/139/119/121; global57 types(56 observed+TERMINAL h0),158 edges; **realized Σh matches Rφ within≤2.7e−15**; closure all child types observed, only depth9 TERMINAL added → closure true.
- Karp min cycle mean **−.5888626057616761=−ln(1/u1)**, attained by deterministic-nonzero self-loops R+=(0,0,1) and R−=(1,0,0);2 negative selfloops,13 negative2-cycles;12 types h<0.
- R+→R+ occurs66 times levels2–6; R−→R−66 times; actual expected h sums positive all planes: C1 .429682791149 min,C0 .516431574789,C2 .481310714,C3 .480685241,C4 .483797850.
- Negative cycle mean is abstract type-graph artifact ignoring prefix/edge probabilities, entry/root/terminal, finite depth; **no P9/higher Rφ≤0 counterexample.** All-simple-cycle DFS aborted explosion; Karp exact, negative len1/2 listed. Semi-audit from w1 outputs.
