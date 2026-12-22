# Pod S — POD_REPORT (Phase 37)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-180` |
| Phase | 37 — mixtures of distinct n9 hitting crystals, other feasible P9 |
| Write scope | `runs/phase37/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-37 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No drop below n9 vertex minima and no R2≤0/Rphi≤0 in tested mixtures/P9 families.** **Distinct-K crystal mixtures (w1, core task): all 10 pairs of five n9 crystals at 11 t values show a large interior HUMP — R2 and Rphi at every interior t far above both endpoints; minima at endpoints; no interior dip.** Global mixture min R2=.006290758767 at C0 vertex; Rphi=.429682791149 at C1 vertex. Same-K coset-simplex families (w2 2,825 q evals; w4 5,730 points) likewise vertex minima/no interior improvement. w3 theory P9 convex/cross transitions; no convexity theorem; interior dips not excluded in principle but none observed. No counterexample. All numeric double precision; no exact/interval cert; no all-n proof. w5 semi-audit final pass:true (arithmetic checked w1 saved curves/w2/w4; full distinct-K supports not independently re-run).

## Distinct-K mixture curves (w1 complete)
p_t=t p_a+(1−t)p_b; prepared with cross-transition syndrome reps H_dim4,H_size2401,reps97 (C0_C4 H_dim5,H_size16807,reps13); 10 pairs×11 t; total121s. All interior R2/Rphi above endpoints; maxima at t=.5:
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
Endpoints match singles C0 n9bestR2 .006290758767/.516431574789; C1 n9bestRphi .261451487651/.429682791149; C2 orbit6 split .271504684115/.481310713513; C3 orbit5 split .111998319064/.480685241426; C4 phase31 bestgap .125286163881/.483797849567. Grids show small t already raises e.g. C0_C1 t=.01 .298904/.485688;.05 .436228/.640805;.10 .577470/.793072;.25 .850674/1.107899;.75 .650019/1.035453;.90 .304424/.774439;.95 .161052/.665851;.99 .037803/.556360. C0_C3 t=.5 .838252/1.206353; C0_C4 t=.5 .655404/1.066712. Ea/Rfull also peak interior. w1 README/submission absent→fallback docs; outputs complete; w5 semi-audit arithmetic-checked all10 curves: interior R2 minima exceed min endpoint R2 and interior Rphi minima exceed min endpoint Rphi (C0_C1 interior minima R2 .037803145,Rphi .485687693 above endpoint minima); full distinct-K mixture supports/weights not independently re-run.

## Same-K coset-simplex families
- **w2:** 2,825 unique q evals C0 1422,C1 1403: all342 pair midpoints,t-grids12 random differences,600 random sparse Dirichlet support3/4/5/6/8,weight coordinate descent. No interior improved vertex. C0 midpoints best R2 .6056/Rphi1.0765; C1 midpoints .8625/1.1452; random sparse C0 best nonvertex .1187; C0 best nonvertex R2 .006290760512 above vertex; C1 best nonvertex .2640102664/.4375990054 vs vertex .2614514877/.4296827911; C1 best Rphi .429682791139 vs baseline .429682791149 ~1e−11 floating noise not real improvement. Dense q not exhaustive.
- **w4:** 5,730 points: K0 single-coset all342c×9ε=3078 best R2 .006311023178(c154,ε1e−5) above baseline, best Rphi .516487096770(c193,ε1e−5) above baseline; all directions from δ0 increase; K0 random sparse300 best baseline; K1 random sparse300 best baseline; K1 single-coset grid2052 best baseline. No R2/Rphi lower than vertex; no≤0; dense not exhaustive.

## Theory (w3)
P9 convex; crystals uniform cosets on H_a=x_a+K_a⊥ in P9. Mixture m=p^TWp=θ^-9Σw_a²+2Σ_{a<b}w_aw_b c_ab, c_ab=1/7^12Σ_{H_a×H_b}W≥0; target=(ln1/u1)/m p^T(W∘A)p; rows K_x(y)=p_yW_xy/m. Cross transitions across crystals exist unless cross W zero; rows mixtures of component row laws; conditional support still subset{x_i−1,x_i,x_i+1} size≤3, four types remain; R2=ΣE[−lnC_i]−target,Rphi=ΣEφ(C_i)−target,RJ=−ΣlnEC_i−target,R2=RJ+Σgaps. No convexity/concavity theorem; interior can lie either side in principle; Phase31 same-K evidence interiors above vertices; R2≤Rphi; KKT/P9 extreme points not classified; no all-n bound. Candidate mixtures tested w1; no dip.

## Audit/open
w5 semi-audit final pass:true,audit_complete:true (early false superseded; explicitly semi-audit: verified C0/C1 singles,C2/C3/C4 prior audits,K343/0 bad/P9; arithmetic checked w1 saved curves all10 pairs no interior dip below endpoints; w2 no genuine nonvertex improvement;C1 Rphi diff~1e−11 floating noise; w4 lower counts0/best above; w3 qualitative). Full distinct-K mixture supports/weights not independently re-run. Open: only10 pairs×11t of five crystals; no continuous/multi(≥3)-crystal weight optimization; dense343q not exhaustive; other P9 extremes/cosets not exhaustively optimized; numeric only/no exact cert/no all-n proof; no R2/Rphi≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE37_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_mixture_eval/ (outputs+fallback docs),
w2_mixtures_opt/, w3_mixture_theory/, w4_other_P9/, w5_phase37_audit/.
