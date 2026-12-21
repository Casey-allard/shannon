# Pod S — Phase 24 BLOCKER (task-140, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: fix target scaling (Tcoef missing1/u1) in n=2 SOS SDP,
actually solve, verify rational PSD reconstruction or rigorous dual gap; if
no cert report status. No finite-only Θ claim.

## ANSWER / VERIFIED

1. **Corrected n=2 level-1 SOS SDP was actually run (w1):** 50 PSD blocks
   25×25,16,250 Gram variables,2,925 identity constraints,A2925×16250,nnz
   391,950; CLARABEL max_iter500 tol1e−8 → **infeasible**,145.6 s; SCS
   eps1e−7 max_iters100000 → **infeasible**,25.3 s. No optimal/inaccurate;
   no Gram matrices/min eig/identity residual; no certificate; no rational
   PSD reconstruction; no rigorous dual/Farkas gap extracted. w2 independently
   built matching corrected A,L but fast SCS produced no solver JSON/status
   before finalization; w5 re-audit did not rerun SDP; numerical infeasibility
   evidence only.
2. **Face correction:** uniform u=1/49 DOES satisfy W2u=θ^-2 1
   (residual2.78e−17; row sum M7=1+2u1=7/θ); B=nullspace(W2) dim24 valid.
   Phase23 lead "w2 invalid face" retracted (w3/w4/w5/Phase24 confirmed).
   Old w2 error ONLY target scaling: A1_old=M7−I=u1 A_ind ⇒ T_old=u1 T_true;
   L_old=L_true+(1−u1)T_true. Old values p2 .263384916,p1² .507012966,
   uniform1.234902060,w4vertex .308676071; correct values p2 .161684456312,
   p1² .384305579362,uniform .959181065323,w4vertex .159996678354
   (C0=.404881748688). w1/w2/w3/w4/w5 agree ≤1e−12.
3. Correct polynomial/values (w1,w2,w3,w4,w5): uniform2 C.131764601,
   T.619539452,Rfull1.407198822,L.959181065323; p1² C.503727011,
   T.275720995,Rfull.409999807,L.384305579362; p2 C.612973525,T.228518858,
   Rfull.260914676,L.161684456312; w4 support23 vertex C.570917272561,
   T.334079562499,Rfull.226431399003>0,L.159996678354 (sampled P2 min below
   p2). w1 poly error9.3e−16; w4/w5 random errors≤1.8e−13. w3 300 vertices
   L[.159996678354,.482186946468],300 mixtures[.250209484,.959054782];
   no Q<0/below vertex. w4 old values reproduced by target scaling only.
4. w5 re-audit pass:true,audit_complete:true: corrected values verified; w1
   SDP JSON infeasible CLARABEL/SCS; no Gram/dual; w5 did not rerun SDP;
   no actual certificate; w2 no solver output at audit; numerical-only
   caveat; no finite-only Θ claim.
5. Lift: P2 proof extends only products P2⊗P1/tensor powers, not nonproduct
   H/P3/P6; active margins .0022247 untouched. No P2 certificate exists.

## REMAINING BLOCKERS

### B1. No certificate/PSD reconstruction
Level1 quadratic-module SOS returns infeasible in w1 CLARABEL/SCS (no Gram);
no optimal Gram to round to rational PSD, no min-eig margin/identity residual
to certify. Need higher module degree/multipliers or different SOS/Handelman
ansatz; not completed.

### B2. No rigorous dual/Farkas gap
No dual extracted from cvxpy infeasible result; numerical solver statuses
only, not an exact rational/interval dual certificate. w2 independent solver
result not available before finalization. Infeasibility is evidence for this
specific level1 ansatz, not proof L<0.

### B3. P2 positivity/global
All sampled P2 values positive; sampled min w4 support23 vertex .159996678
(Rfull .226431399>0) below p2 .161684456; no Q<0; no global proof Q≥0 on P2;
no exhaustive vertex/face proof. Phase23 Handelman d3/d4 infeasible on samples.

### B4. w2 incomplete
w2 corrected A,L match but fast SCS pending/timeout; no solver JSON/Gram/
status/certificate from w2. Lead should not count w2 as independent solved
status.

### B5. Lift/Θ
P2 certificate (if ever found) only products P2⊗P1, not active nonproduct
H/P3/P6. No finite-only Θ claim; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward

> **Corrected level-1 SOS SDP actually ran and returned INFEASIBLE in w1
> (CLARABEL145.6s, SCS25.3s); NO certificate/Gram/rational PSD/dual gap.
> w2 independent solver pending/no output; w5 confirmed corrected values and
> infeasibility JSON only numerically. All sampled P2 values positive (min
> .159996678), so infeasibility is failure of this SOS ansatz, not Q<0.
> Higher-degree/multiplier SOS or exact dual/counterexample still needed.**
