# Pod S — PHASE 37 RESULTS (task-180, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase37/pod_s_spectral/`. **Status:** Phase-37 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** sample/optimize mixtures of multiple distinct n9 hitting crystals
and other feasible P9 combinations; evaluate R2/Rphi; seek drop/counterexample.

**VERDICT: NO drop below the n9 vertex minima and NO R2≤0/Rphi≤0 in any tested
mixture/P9 family.** **Distinct-K crystal mixtures (w1, core task): all 10
pairs of five n9 crystals at 11 t values show a large interior HUMP — R2 and
Rphi at every interior t are far ABOVE both endpoints; minima occur at
endpoints; no interior dip.** Global mixture minimum R2=.006290758767 at C0
vertex, Rphi=.429682791149 at C1 vertex. Same-K coset-simplex families
(w2 2,825 q evals; w4 5,730 points) likewise have vertex minima/no interior
improvement. w3 theory: P9 convex, cross transitions exist; no convexity/
concavity theorem; interior dips not excluded in principle but none observed.
No counterexample. All numeric double precision; no exact/interval cert; no
all-n proof. w5 semi-audit final pass:true,audit_complete:true (early false superseded; explicitly semi-audit: arithmetic checked w1 saved curves and w2/w4 same-K scans; full distinct-K mixture supports not independently re-run). Corridor unchanged.

---

## 1. Five n9 crystals C0..C4

| label | rows | single R2 | Rphi | R_J | R_full | D |
|---|---|---:|---:|---:|---:|---:|
| C0 n9bestR2 | [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] | **.006290758767** | .516431574789 | −.020822570100 | .003175784869 |39|
| C1 n9bestRphi | [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |41|
| C2 orbit6 split | [[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]] | .271504684115 | .481310713513 | .186899977988 | .015904210271 |39|
| C3 orbit5 split | [[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]] | .111998319064 | .480685241426 | .060853091129 | .129422322167 |33|
| C4 phase31 bestgap | [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]] | .125286163881 | .483797849567 | .108207721679 | .129422322167 |33|
w1 singles validate these; all K343/342 nonzero hitting0 bad; w5 independently
verified C0/C1.

## 2. Distinct-K mixture curves (w1 COMPLETE; core result)

Construction: p_t=t p_{K_a⊥}+(1−t)p_{K_b⊥} (or t reverse; t=0 one endpoint,t=1
other); mixture evaluator built from cross-transition syndrome reps; prep
H_dim=4,H_size=2401,reps97 for 9 pairs (C0_C4 H_dim5,H_size16807,reps13);
11 t each; total121 s. P9 preserved (convex); row_avg_support40ish; E_a/target
nonlinear. **All curves U-shaped/hump: interior R2/Rphi far above endpoints;
minima at endpoints.** Summary per pair (R2 endpoints → max@t=.5 → endpoints;
Rphi endpoints → max@t=.5 → endpoint):
| pair | R2 t0 | R2 max(.5) | R2 t1 | Rphi t0 | Rphi max(.5) | Rphi t1 |
|---|---:|---:|---:|---:|---:|---:|
| C0_C1 | .261451488 | **.939978156** | .006290759 | .429682791 | 1.256519526 | .516431575 |
| C0_C2 | .271504684 | .901692291 | .006290759 | .481310714 | 1.241418550 | .516431575 |
| C0_C3 | .111998319 | .838251515 | .006290759 | .480685241 | 1.206352884 | .516431575 |
| C0_C4 | .125286164 | .655403566 | .006290759 | .483797850 | 1.066711651 | .516431575 |
| C1_C2 | .271504684 | .973405970 | .261451488 | .481310714 | 1.277851085 | .429682791 |
| C1_C3 | .111998319 | .912541043 | .261451488 | .480685241 | 1.207938974 | .429682791 |
| C1_C4 | .125286164 | .946659202 | .261451488 | .483797850 | 1.234012066 | .429682791 |
| C2_C3 | .111998319 | .900721491 | .271504684 | .480685241 | 1.201149449 | .481310714 |
| C2_C4 | .125286164 | .932607673 | .271504684 | .483797850 | 1.210479131 | .481310714 |
| C3_C4 | .125286164 | .867501948 | .111998319 | .483797850 | 1.175829445 | .480685241 |
(orientation varies by pair per w1 curve; t0/t1 endpoints as stored; endpoints
values match singles.) Grid examples: C0_C1 t=.01 R2.298903974,Rphi.485687693;
.05 .436227526/.640804550; .10 .577469767/.793071797; .25 .850674146/
1.107898942; .75 .650018828/1.035452667; .90 .304424063/.774439267;
.95 .161051676/.665850910; .99 .037803145/.556359856. C0_C3 t=.01
.139903076/.527862389;.05 .248167141/.662750113;.10 .372112479/.785462641;
.25 .654103545/1.030967887;.75 .648279055/1.042115785;.90 .325339149/.786620647;
.95 .176474737/.671960789;.99 .041575700/.557583905. C0_C4 t=.01
.140747449/.530086764;.05 .202745119/.645607597;.10 .279442878/.746571896;
.25 .485309667/.939709656;.75 .520375160/.953699864;.90 .269454264/.748370203;
.95 .149409498/.653037413;.99 .036255978/.553880062. All interior t>endpoints
min. No interior lower R2/Rphi; no R2/Rphi≤0. Across all pair points global
min R2 .006290758767=C0 vertex, min Rphi .429682791149=C1 vertex. E_a/Rfull
also peak interior (E_a midpoints ~3.1–3.4 vs endpoints2.5–2.9); target
nonlinear. Exact curves all 110 points in w1 outputs/01_mixture_curves.json;
w1 README/submission absent at wrap -> fallback docs in dir; w5 early audit
predates outputs (re-audit requested).

## 3. Same-K coset-simplex P9 families

For fixed hitting K, p_q(y)=q_{K y}/|K⊥|, q∈Δ343, is feasible P9 (Fourier
support⊂K⊂A9, Wp=θ^-9 1). **w2 (2,825 unique q evals; C0 1422,C1 1403):**
all342 pair midpoints, t-grids for12 random differences,600 random sparse
Dirichlet supports3/4/5/6/8, weight coordinate descent. No interior improved
vertex. C0 pair midpoints best R2=.6056 (s=89), Rphi best1.0765; C1 midpoints
.8625 (s=57),Rphi1.1452. Random sparse C0 best nonvertex R2 .1187
{q0:.95,307:.05}; coordinate descent pushes to boundary; C0 best nonvertex
R2=.006290760512 q≈{0:1−7.74e−10,307:7.74e−10} (above vertex); C1 best
nonvertex R2=.2640102664,Rphi=.4375990054 vs vertex .2614514877/.4296827911.
Vertex C0 .006290758767/.516431574791; C1 .261451487651/.429682791139. Dense
343-dim q not exhaustively optimized; no distinct-K cross in w2.
**w4 (5,730 coset points):** K0 single-coset (1−ε)δ0+εδ_c all342c×9ε=3078:
best R2 .006311023178 (c154,ε1e−5) above baseline; best Rphi
.516487096770 (c193,ε1e−5) above baseline; all342 directions from δ0
increase R2/Rphi. K0 random sparse q support2–6+δ0 perturb300: best R2/phi
baseline; K1 random sparse300: best baseline; K1 single-coset grid2052: best
baseline. No R2 below .006290758767; no Rphi below .429682791149; no
R2/Rphi≤0. Dense q not exhaustive; distinct-K not evaluated by w4.

## 4. Theory (w3)

P9={p≥0,sum1,Wp=θ^-9 1} convex; uniform coset crystals on H_a=x_a+K_a⊥ in
P9; convex combinations stay P9. For mixture:
m=p^T W p=θ^-9Σw_a²+2Σ_{a<b}w_aw_b c_ab, c_ab=1/7^12 Σ_{x∈H_a,y∈H_b}W_{x−y}≥0;
target=(ln1/u1)/m p^T(W∘A)p; K_x(y)=p_yW_xy/m.
For x∈H_a, y may lie in any H_b with W_xy>0: **cross transitions across
crystals exist unless cross W zero**; rows become mixtures of component
row laws. Conditional next symbols still subset{x_i−1,x_i,x_i+1}, support≤3,
four centered support types remain; mixtures/cross terms change probability
patterns/C_i, not type set. R2=ΣE[−lnC_i]−target, Rphi=ΣEφ(C_i)−target,
RJ=−ΣlnEC_i−target,R2=RJ+Σgaps.
No convexity/concavity theorem for w↦R2,Rphi; m,target rational with cross
c_ab; rows rational; metrics logs/φ; if cross W small mixture approaches
weighted averages; if large can smooth collisions or concentrate; interior
could lie either side in principle. Same-K Phase31 evidence: all343 vertices
tied at R2 .006290758767,Rphi .516431574789; pairwise q=(1−t)δ0+tδ_g t=.5
gives R2 .954975817,Rphi1.361423108 far above vertices; all342 pairwise
minima at vertices (19,494 evals); dense simplex above; uniform q R2 6.332395,
Rphi6.659396. R2≤Rphi always so R2≤0 would require Rphi≤0. KKT/P9 extreme
points: crystals vertices of fixed-K quotient; need not exhaust full P9
extremes; no convexity/global minimizer classification; no uniform all-n
bound. Candidate mixtures C0+C1/C0+C3 etc tested w1; no dip.

## 5. w1 coset-translate mixture tests

w1 outputs/02_coset_tests.json,summary.json (~24s): C0+shifted C0 (disjoint coset, reps2) R2 min .006290759,max **.908760** (t=.5),Rphi min .516431575,max1.294458; C0+shifted C0 same support (shift∈K0⊥, reps1) constant baseline .006290759/.516431575; C0+c0+C1+c1 shifted (reps98) R2 range[.006290759,.969858],Rphi[.429682791,1.283187]; C0+C4+shift (reps14) R2 range[.006290759,.976452],Rphi[.429682791,1.281864]. Cross transitions require full D9 syndrome maps; even disjoint same-crystal cosets have many cross neighbors. All coset cases show interior humps only; endpoints recover vertex values; no R2/Rphi drop. w5 semi-audit did not independently re-run these extra coset tests.

## 6. Audit/status

w5 semi-audit final: **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit). Verified C0/C1 single crystals, C2/C3/C4 match prior audits, K343/0 bad/P9 exact. Arithmetic check w1 saved curves: for all10 pairs interior R2 minima exceed min endpoint R2 and interior Rphi minima exceed min endpoint Rphi — **no interior dip below endpoints**; e.g. C0_C1 interior minima R2 .037803145,Rphi .485687693 above endpoint minima; endpoints match singles. Full distinct-K mixture supports/weights not independently re-run. w2: no nonvertex improved; C1 best Rphi .429682791139 vs baseline .429682791149 ~1e−11 floating noise not real; w4 lower counts0/best above baseline. w3 qualitative no overclaim. w1 README/submission absent→fallback; outputs complete. All numeric double precision; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below n9.

## 7. Status/gaps

**Established:** distinct-K pair mixtures all interior above endpoints
(hump; C0_C1 midpoint R2 .939978/Rphi1.256520; C0_C4 .655404/1.066712;
C0_C3 .838252/1.206353); minima at vertices; global min R2 C0
.006290758767,Rphi C1 .429682791149. Same-K coset-simplex searches no
interior lower/negative. w3 theory cross rows/no convexity. **Open:** only10
pairs/11 t and five crystals; no continuous optimization of multi-crystal
weights beyond sampled grid; no multi (≥3) crystal mixtures beyond same-K q;
dense343 q not exhaustively optimized; no all-n proof; w5 final audit absent;
numeric only; no finite-only Θ claim; corridor unchanged.

## 8. Files
`PHASE37_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_mixture_eval/` (complete
outputs+fallback docs), `w2_mixtures_opt/`, `w3_mixture_theory/`,
`w4_other_P9/`, `w5_phase37_audit/` (early audit).
