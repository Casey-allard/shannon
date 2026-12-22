# Pod S — Phase 37 BLOCKER (task-180, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: sample/optimize mixtures of multiple distinct n9 hitting
crystals and other feasible P9 combinations; evaluate R2/Rphi; seek drop/
counterexample. No finite-only Θ claim.

## VERIFIED RESULTS

1. **Distinct-K mixtures (w1 COMPLETE; core task):** five n9 crystals C0
   n9bestR2 [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
   R2 .006290758767,Rphi.516431574789; C1 n9bestRphi [[6,4,4,4,2,1,3,6,0],
   [6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] .261451487651/.429682791149;
   C2 orbit6 split .271504684115/.481310713513; C3 orbit5 split
   .111998319064/.480685241426; C4 phase31 bestgap .125286163881/.483797849567.
   **All 10 pairs ×11 t mixture curves** (p_t=t p_a+(1−t)p_b): all interior
   R2 and Rphi far ABOVE both endpoints; hump max at t=.5; minima at endpoints;
   no interior dip/no R2/Rphi≤0/no drop below n9 .006290758767. Maxima at .5
   (R2,Rphi): C0_C1 .939978156,1.256519526; C0_C2 .901692291,1.241418550;
   C0_C3 .838251515,1.206352884; C0_C4 .655403566,1.066711651; C1_C2
   .973405970,1.277851085; C1_C3 .912541043,1.207938974; C1_C4
   .946659202,1.234012066; C2_C3 .900721491,1.201149449; C2_C4
   .932607673,1.210479131; C3_C4 .867501948,1.175829445. Grids in
   PHASE37_RESULTS.md §2 / w1 outputs/01_mixture_curves.json. E_a/Rfull also
   peak interior. Preparation H_dim4,H_size2401,reps97 most pairs; C0_C4
   H_dim5,H_size16807,reps13; total121s. w1 README/submission now present; outputs complete; extra coset-translate tests (C0+shifted C0 disjoint max R2 .908760/Rphi1.294458; C0+c0+C1+c1 shifted max .969858/1.283187; C0+C4+shift max .976452/1.281864; same-support shift constant baseline) all interior humps/no drop; w5 semi-audit did not re-run these extra coset tests.
2. **Same-K coset-simplex q∈Δ343 (w2 2,825 unique evals; w4 5,730 points):**
   p_q(y)=q_{Ky}/|K⊥| feasible P9. w2 C0 pair midpoints best R2 .6056/Rphi
   1.0765; random sparse best nonvertex .1187; coordinate descent to boundary;
   C0 best nonvertex R2 .006290760512 (above vertex); C1 best nonvertex
   .2640102664/.4375990054 vs vertex .2614514877/.4296827911. w4 K0 single-
   coset all342c×9ε=3078: best R2 .006311023178(c154,ε1e−5) above baseline,
   best Rphi .516487096770(c193,ε1e−5) above baseline; all directions raise;
   K0 random sparse300 best baseline; K1 random sparse300 best baseline; K1
   single-coset grid2052 best baseline. **No interior lower R2/Rphi, no
   R2/Rphi≤0.** Vertex C0 .006290758767/.516431574791; C1
   .261451487651/.429682791139. Dense q not exhaustively optimized.
3. **Theory (w3):** P9 convex; crystals p_a uniform cosets on H_a in P9;
   mixture m=p^TWp=θ^-9Σw_a²+2Σw_aw_b c_ab, c_ab=1/7^12 Σ_{H_a×H_b}W≥0;
   target=(ln1/u1)/m p^T(W∘A)p; cross transitions across H_a,H_b exist unless
   cross W zero; rows become mixtures; support≤3, four types remain; R2/Rphi
   formulas; no convexity/concavity theorem; interior could lie either side in
   principle; Phase31 same-K evidence interiors above vertices; R2≤Rphi;
   KKT/P9 extremes not classified; no all-n bound.
4. **w5 semi-audit final:** **pass:true,audit_complete:true** (early false
   superseded; explicitly semi-audit). Verified C0/C1 singles,C2/C3/C4 match
   prior audits,K343/0 bad/P9 exact. Arithmetic checked w1 saved curves:
   all10 pairs interior R2 minima exceed min endpoint R2 and interior Rphi
   minima exceed min endpoint Rphi — no interior dip below endpoints; e.g.
   C0_C1 interior minima R2 .037803145,Rphi .485687693 above endpoint minima;
   endpoints match singles. Full distinct-K mixture supports/weights not
   independently re-run. w2 no nonvertex improved; C1 best Rphi .429682791139
   vs baseline .429682791149 ~1e−11 floating noise not real; w4 lower counts0
   best above baseline; w3 qualitative. No final independent mixture
   recomputation/full audit; w5 pass is semi-audit.

## REMAINING BLOCKERS

### B1. No drop/counterexample in tested mixtures
All distinct-K pair interiors above endpoints; minima at C0 (.006290759) and
C1 (.429682791). Same-K cosets no interior improvement. No R2≤0/Rphi≤0.
But only10 pairs of five crystals/11 t; continuous/multi(≥3)-crystal weights
not optimized; nonlinear interior could dip near endpoints not sampled
(t=.01/.99 etc all above endpoints; no dip observed).

### B2. Coverage/optimization gap
Multi-crystal mixture weight optimization not done; dense343 q not exhausted
(w2/w4 sampled sparse); other P9 extreme points/cosets from different K/
affine translations combinations beyond pair curves not optimized; cross
transitions make evaluator expensive; no general SLSQP/projected gradient on
full mixture polytope. No all-n/uniform bound.

### B3. w5 final audit absent; w1 docs fallback
w5 re-audit not finished; w1 README/submission absent (fallback); w2/w4
outputs numeric; w3 qualitative. Numeric double precision only; no exact/
interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **No mixture drop/counterexample: all10 distinct-K pair curves show interior
> hump (e.g. C0_C1 midpoint R2 .939978/Rphi1.256520; C0_C4 .655404/1.066712)
> with minima at endpoints C0 .006290758767,C1 .429682791149. Same-K coset-
> simplex (w2 2,825;w4 5,730 evals) no interior lower/negative. Only10 pairs
> ×11 t, no multi-crystal weight optimization/dense q; w5 final audit absent;
> numeric only; no all-n proof; no finite-only Θ claim.**
