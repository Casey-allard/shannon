# Pod S — Phase 38 BLOCKER (task-183, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: sample/optimize convex combinations of many n9 crystals
(all known plus random), multi-weight; evaluate R2/Rphi; seek drop/counterexample.

## VERIFIED RESULTS (w5 semi-audit final pass:true,audit_complete:true; early false superseded; semi-audit only)

1. **General m-crystal evaluator (w1):** P9 convex; p=Σw_a p_a on affine cosets;
   quotient H=∩H_a^0; syndrome maps; exact rows. Validated C0..C4 singles and
   Phase37 pairs (C0+C1 t=.5 R2 .939978156/Rphi1.256519526; C0+C4 t=.5
   .655403566/1.066711651).
2. **All tested multiweight mixtures far ABOVE vertices; no drop below
   .006290758767, no R2/Rphi≤0.** Global vertex minima remain C0 R2
   .006290758767 and C1 Rphi .429682791149. Best actual mixture values:
   - w4 common-base m3 Dirichlet: R2 **.308651380494**, Rphi .555618999402,
     weights [.000218251,.999308310,.000473439] on s[(1,6),(4,2),(4,0)]
     (near pure s=(4,2)); 21 random m3 total.
   - w2 common-base m5 best of20 random Dirichlet: weights
     [.0158174364,.8161761252,.0168123736,.0714729205,.0797211442] on
     s[(1,6),(1,2),(0,0),(4,4),(1,0)] R2 **.790997840843**,Rphi1.095802355530;
     equal R2 1.671382072099/Rphi2.025296815766.
   - w1 Family A m3 C0,C4,C1 equal R2 1.204212982/Rphi1.536752179; Dirichlet1
     weights [.75586183,.213730467,.030407702] R2 .562297536/Rphi1.015232057.
     m3 C0,C4,R23 equal R2 1.209456655/Rphi1.553870562; Dirichlet1
     [.501627206,.371428449,.126944345] R2 .952996600/Rphi1.344662844.
     Console-only m3 C0,C2,C3 equal Hdim2/reps7057,prep1.45s/eval64.17s:
     R2 1.307789992,Rphi1.644195279.
   - w1 Family B common-base shears: m5 equal R2 1.790483102/Rphi2.143669242,
     Dirichlet1 R2 1.202495027/Rphi1.569835990; m10 equal R2 2.390588520/
     Rphi2.739829636, Dirichlet1 R2 1.879774823/Rphi2.263092462; m20 equal
     R2 **2.979581765**,Rphi3.331969465,RJ2.749251825,Rfull2.328999310,
     reps799,prep4.26s/eval44.76s.
   - w1 Family C same-K C0 cosets: k10 equal R2 2.702581577/Rphi3.024486426,
     Dirichlet1 2.362019041/2.739439244; k20 equal 3.423000215/3.738395866,
     Dirichlet1 2.731516532/3.122729161; k50 equal 4.340794288/4.677372674,
     Dirichlet1 3.642770342/4.049386591.
   - w2 Family A same-K many-cosets random q k10/20/50/100: R2
     2.349806939/2.914040724/3.836580507/4.403698198, Rphi
     2.752177940/3.311302878/4.246339906/4.820243612.
   - w4 common-base m5 best R2 .591009827/Rphi.899525093; m10 1.544622370/
     1.904050637; K0 coset q m10 2.004341148/2.422020104; m20 2.845660851/
     3.227312275.
3. **Common-base 49 pure shears (w2,w4):** all hitting0 bad; C0=s(1,6) exact;
   C4=s(0,0) exact R2 .125286163881/Rphi.483797849572; s=(1,0) is NOT C0
   (R2 .309521189,Rphi.503656873,D43). Min single R2 baseline s(1,6),(6,1);
   min single Rphi .477095115040 at s(1,2),(6,5) — above n9 global Rphi min
   .429682791149. Best RJ s(6,1)−.02082257.
4. **Full all-five C0..C4 mixture NOT evaluated:** K rows span rank9 ⇒ common
   stabilizer H={0} size1 ⇒ reps=117649; lead prep >2min killed; w1 explicit
   obstruction. So "all known together" remains coverage gap; only subsets m3.
5. **w3 theory CORRECTION:** for every P9 point m=p^TWp=θ^-9 is CONSTANT
   (Wp=θ^-9 1); any P9 p_a,p_b satisfy p_a^TWp_b=θ^-9; c_ab=θ^-9 always;
   m does not vary with weights. **Phase37 w3 draft allowing variable m/c_ab
   was wrong.** Target remains quadratic: target=(ln1/u1)/m Σw_aw_b
   p_a^T(W∘A)p_b; row kernels P(Y=y|X=x)=θ^9p_yW_xy=Σw_aK_a(x,y); K_a
   stochastic; p_mix linear,target quadratic,collision nonlinear. H quotient
   shrinks as crystals diversify; support types four remain; no convexity
   theorem; many components spread cross mass likely larger humps; overlaps
   smaller humps; C0 strict local min tested directions only; no all-n bound.
6. **Audit:** w5 semi-audit final pass:true,audit_complete:true (early false
   superseded); verified C0..C4, w1 A/B/C incl m20, w2/w4 key values;
   **no full independent mixture support/weights re-evaluation**; w4 not
   exhaustive; w2 descent/m10/m20 incomplete; w1 docs now present; pycache
   cleanup verified none.

## REMAINING BLOCKERS

### B1. No counterexample/drop
All tested multiweight mixtures far above vertices; min actual mixture R2
.308651380 (w4, near-pure), Rphi .555618999; no R2/Rphi≤0; no drop below
.006290758767. But searches are sampled/partial, not global multiweight
optimization; nonlinear KKT not solved.

### B2. Full all-known/random mix not evaluated
Full C0..C4 has H={0}, reps117649 infeasible in current evaluator; mixtures
across different n6-base families/random arbitrary n9 crystals not covered;
m≥20 common-base sparse; dense same-K q not optimized; w4 m20 omitted.

### B3. Audit/numeric limits
w5 semi-audit only (no full independent mixture recompute); w2 partial
convergence; all float64; no exact/interval cert; no all-n/uniform proof;
Phase37 variable-m theory superseded by constant m=pWp=θ^-9; no finite-only
Θ claim; corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **No drop/counterexample: every tested m≥3 mixture is a large positive hump
> above vertices; best actual mixtures w4 R2 .308651380/Rphi .555618999 on
> common-base m3 near pure, w1 m3 .562298/1.015232, w2 m5 .790998/1.095802.
> Full all-five C0..C4 infeasible H={0},reps117649; no global optimization;
> w5 semi-audit pass:true; w3 corrects Phase37 m=pWp=θ^-9 constant; numeric
> only; no all-n proof; no finite-only Θ.**
