# Pod S — POD_REPORT (Phase 38)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-183` |
| Phase | 38 — many n9 crystals, multiweight P9 mixtures |
| Write scope | `runs/phase38/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-38 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No multiweight mixture drop below n9 vertex minima and no R2≤0/Rphi≤0.** Every evaluated m≥3 mixture (known subsets, common-base shears, same-K many-cosets, random crystals) is far ABOVE the pure vertices. Best actual mixture values: **w4 common-base m3 R2=.308651380494,Rphi=.555618999402** (near pure s=(4,2), weights [.000218251,.999308310,.000473439]); w1 m3 C0,C4,C1 Dirichlet R2=.562297536,Rphi1.015232057; w1 m3 C0,C4,R23 Dirichlet R2=.952996600,Rphi1.344662844; w2 common-base m5 best random R2=.790997840843,Rphi1.095802355530. Same-K cosets k10/20/50 R2 2.36–4.34; w2 k100 4.40. Global minima remain pure C0 R2=.006290758767 and C1 Rphi=.429682791149. **Full all-five C0..C4 NOT evaluated:** K span rank9 ⇒ H={0} size1, reps117649; lead/w1 prep infeasible (>2min, killed). w3 corrects Phase37 theory draft: **m=p^TWp=θ^-9 constant, c_ab=θ^-9 always**; target quadratic. All float64; no exact cert; no all-n proof.

## Completed evaluations
**w1 general m-crystal evaluator** quotient H=∩K_a⊥, D9 syndrome maps, overlap-correct masses; validated singles C0..C4 and Phase37 pair midpoints (C0+C1 .939978156/1.256519526; C0+C4 .655403566/1.066711651).
- **Family A m3 known:** C0,C4,C1 equal R2=1.204212982,Rphi=1.536752179,RJ=1.023054165,Rfull=1.077763306,Hdim3/reps967; Dirichlet1 weights [.75586183,.213730467,.030407702] R2=.562297536,Rphi=1.015232057,RJ=.450502916,Rfull=.377325788. C0,C4,R23 equal 1.209456655/1.553870562; Dirichlet1 [.501627206,.371428449,.126944345] .952996600/1.344662844. Console-only C0,C2,C3 equal Hdim2/reps7057,prep1.45s/eval64.17s R2 1.307789992/Rphi1.644195279. Full5 infeasible Hdim0/reps117649.
- **Family B common-base 49-shear family (v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6), φ_i=(s_i,0,0),L):** m5 equal R2=1.790483102,Rphi=2.143669242,RJ=1.603400469,Rfull=1.568097144 (reps229,5.15s); Dirichlet1 weights [.054469661,.188427176,.021067308,.144902114,.591133741] 1.202495027/1.569835990/1.043612750/.783999487. m10 equal R2=2.390588520,Rphi=2.739829636,RJ=2.173856690,Rfull=1.965035941 (reps427,11.62s); Dirichlet1 [.034458864,.004397554,.131176105,.005462105,.086268917,.250052819,.276635052,4.616e−5,.113245755,.098256667] 1.879774823/2.263092462/1.680433377/1.574254344. **m20 equal R2=2.979581765,Rphi=3.331969465,RJ=2.749251825,Rfull=2.328999310** (reps799,prep4.26s/eval44.76s).
- **Family C same-K C0 cosets:** k10 equal 2.702581577/3.024486426,RJ2.553046263,Rfull2.556502807; Dirichlet1 2.362019041/2.739439244,RJ2.234475953,Rfull1.960434543. k20 equal 3.423000215/3.738395866; Dirichlet1 2.731516532/3.122729161. k50 equal 4.340794288/4.677372674; Dirichlet1 3.642770342/4.049386591. Row supports k10~552,k20~1125,k50~2855. All huge above vertex.

**w2:** 49 common-base singles all hitting; C0=s(1,6) exact .006290758767/.516431574791/RJ−.020822570099732/Rfull.003175784869; C4=s(0,0) exact .125286163881/.483797849572; s=(1,0) NOT C0 R2 .309521189/Rphi.503656873/D43. Best single R2 C0; best single Rphi s=(1,2) .477095115040 (above n9 global .429682791); best RJ s=(6,1). Family B m5 subset pairs[(1,6),(1,2),(0,0),(4,4),(1,0)],reps31: equal R2 1.671382072099,Rphi2.025296815766,RJ1.479184893267,Rfull1.037234400193; best of20 random Dirichlet weights [.0158174364,.8161761252,.0168123736,.0714729205,.0797211442] R2=.790997840843,Rphi=1.095802355530; descent stopped at wrap; m10/m20 not run w2. Family A random q same-K cosets: k10 2.349806939/2.752177940;k20 2.914040724/3.311302878;k50 3.836580507/4.246339906;k100 4.403698198/4.820243612.

**w4 independent:** 70 evals (49 pure+16 common-mix+5 cosets),25.6s. Pure all49 min R2 .006290758767 at s(1,6),(6,1); min Rphi .477095115039 at(1,2),(6,5). Common-base random Dirichlet m3 10 samples: best R2=.308651380494,Rphi=.555618999402,weights [.000218251,.999308310,.000473439] on s[(1,6),(4,2),(4,0)] near pure (4,2),support133,RJ.245245407,Rfull−.046298889,Ea2.902535911. m5 5 samples best R2=.591009827087,Rphi=.899525093412; m10 1.544622369874/1.904050637067; K0 coset q m10 3 samples best 2.004341148093/2.422020104303; m20 2 samples 2.845660851353/3.227312275131. All far worse; no lower/negative; m20 common-base omitted cost; cross-base random mixes not covered.

## Theory correction (w3)
For P9 Wp=θ^-9 1 ⇒ **m=p^TWp=θ^-9 constant**; any P9 p_a,p_b: p_a^TWp_b=θ^-9, c_ab=θ^-9 always. Phase37 w3 variable m/c_ab draft was wrong. Target=(ln1/u1)/m Σw_aw_b p_a^T(W∘A)p_b, m=θ^-9; diagonal endpoint targets, cross τ_ab vary. Rows P(Y=y|X=x)=θ^9p_yW_xy=Σw_aK_a(x,y), K_a stochastic; p_mix linear,target quadratic,collision nonlinear. Quotient H=∩H_a^0 shrinks: generic pair Hdim4/reps97; C0/C4 Hdim5/reps13; full C0..C4 Hdim0/reps117649. Four support types remain; no convexity theorem; many components likely larger humps, overlaps smaller; C0 strict local min only tested directions; no all-n bound.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit: verified C0..C4; w1 A/B/C incl m20; w2/w4 key values; w3 correction; no full independent mixture support/weights re-evaluation). w4 not exhaustive; w2 partial; w1 docs/scripts/summary present; pycache none. Open: full all-five C0..C4 infeasible; no global multiweight optimization/KKT; cross-base random mixes/m≥20 common-base/dense q not exhaustive; numeric float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE38_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_many_eval/, w2_multiweight_opt/,
w3_many_theory/, w4_random_many/, w5_phase38_audit/.
