# Pod S — Phase 24 LEDGER (task-140, tree-6be26c8968d658d3)

Statuses: VERIFIED, NUMERICAL, NEGATIVE, OPEN, NOT DONE. All writes under
`runs/phase24/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AJ1 | Face correction | VERIFIED (w1,w2,w3,w4,w5) | uniform u=1/49 satisfies W2u=θ^-2 1 residual2.78e−17; row sum M7=1+2u1=7/θ; B=nullspace(W2)49×24 valid. Phase23 lead "invalid face" retracted; old w2 error only target scaling. |
| AJ2 | Correct target/polynomial values | VERIFIED | A1_ind=(M7−I)/u1 raw adjacency indicator; T=(ln(1/u1)/m)Σp_xp_yW a; C=m^-2Σp_xp_y²W². Values C0=.404881748688: uniform L.959181065323 (C.131764601,T.619539452,Rfull1.407198822); p1² L.384305579362 (C.503727011,T.275720995,Rfull.409999807); p2 L.161684456312 (C.612973525,T.228518858,Rfull.260914676); w4 support23 vertex L.159996678354 (C.570917272561,T.334079562499,Rfull.226431399003>0). w1 poly error9.3e−16; w4/w5 random errors≤1.8e−13. |
| AJ3 | Old w2 scaling diagnosis | VERIFIED | old A1=M7−I=u1 A_ind ⇒ T_old=u1 T_true; L_old=L_true+(1−u1)T_true; old values p2 .263384916,p1² .507012966,uniform1.234902060,w4vertex .308676071 exactly; old L[0]=1.234902060=old uniform Q. |
| AJ4 | **Corrected SOS SDP actual status** | **NUMERICAL INFEASIBLE, NO CERT** | w1:50 blocks25×25,16250 Gram vars,2925 constraints,A2925×16250,nnz391950,L_const.959181065323,face residual2.78e−17; **CLARABEL max_iter500 tol1e−8 → infeasible,145.6s; SCS eps1e−7 max_iters100000 → infeasible,25.3s**; no optimal/inaccurate; no Gram matrices/min eig/identity residual; no PSD/rational reconstruction; no rigorous dual/Farkas gap extracted. |
| AJ5 | w2 corrected independent | PARTIAL/NO SOLVER RESULT | w2 corrected A,L values match w1/w3/w4/w5, polynomial random error2.89e−15; fast SCS attempts timed out/failed to return (failure JSON only; no solver status/Gram/certificate/dual). Do not count as independent solved status. |
| AJ6 | P2 sample/global | VERIFIED NUMERIC | w3 300 true vertices supports23:14,24:47,25:239,L[.159996678354,.482186946468];300 mixtures[.250209484,.959054782]; no Q<0/below vertex. w4/w5 support23 vertex .159996678354 below p2 .161684456312; all Rfull>0. No global proof Q≥0 on P2. Phase23 Handelman d3/d4 infeasible on samples. |
| AJ7 | w4 theory | VERIFIED | Corrected polynomial/A/L; bug diagnosis; rational reconstruction theory (round Gram denominators, interval identity, exact LDL PSD) not applicable without feasible Gram; no cert. |
| AJ8 | w5 re-audit | PASS with caveats | pass true,audit_complete true; corrected values verified; w1 SDP JSON infeasible CLARABEL/SCS; no Gram/dual; w5 did not rerun SDP; no actual P2 certificate; w2 no solver output at audit; numerical-only. |
| AJ9 | Actual P2 certificate | **NO** | No SDP certificate, no PSD Gram/rational reconstruction, no rigorous dual, no Handelman d≤4 cert, no Q<0 counterexample. Level1 SOS infeasible numerically in w1. |
| AJ10 | Higher degree/other ansatz | NOT DONE | higher quadratic-module degree/multipliers, symmetry-reduced SOS, other certificates not completed. |
| AJ11 | Lift/Θ | VERIFIED no lift | P2 proof only products P2⊗P1/tensor powers, not nonproduct H/P3/P6; margins .0022247 untouched; no finite-only Θ claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line Phase-24 outcome
Corrected level1 n2 SOS SDP actually ran in w1: CLARABEL infeasible145.6s,
SCS infeasible25.3s; NO certificate/Gram/rational PSD/rigorous dual; w2
independent solver no output; w5 confirmed values/infeasibility JSON
numerically only. Correct target scaling only; face uniform valid (Phase23
lead wrong-face retracted). All P2 sampled values positive min.159996678;
failure of this SOS ansatz, not Q<0; higher module/exact dual open.
