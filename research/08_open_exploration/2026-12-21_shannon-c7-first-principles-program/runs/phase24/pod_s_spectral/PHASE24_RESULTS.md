# Pod S — PHASE 24 RESULTS (task-140, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase24/pod_s_spectral/`. **Status:** Phase-24 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** fix target scaling (Tcoef missing 1/u1) in n=2 SOS SDP, actually
solve; verify rational PSD reconstruction or rigorous dual gap; if no cert
report status.

**ANSWER TO LEAD:** **Corrected n=2 level-1 quadratic-module SOS SDP was
actually run by w1: CLARABEL → status INFEASIBLE (145.6 s), SCS → status
INFEASIBLE (25.3 s). NO certificate, NO PSD Gram matrices, NO rational/PSD
reconstruction, NO rigorous dual/Farkas gap was produced.** No optimal or
optimal_inaccurate return; no min-eig/residual available. w2 independently
built matching corrected A,L but its fast SCS did not finish/produce a
solver JSON before finalization; no independent solver status there. w5
re-audit passed corrected values/arrays but did not rerun the SDP; numerical
two-solver infeasibility in w1 is evidence, not a rigorous SDP proof. P2
sampled values all positive (min .159996678); no Q<0. No P2 certificate
exists in hand. No lift to P3 beyond products. No finite-only Θ claim.

**Correction of Phase23 lead error:** uniform u=1/49 **does** satisfy
W2u=θ^-2 1 (row sum M7=1+2u1=7/θ ⇒ W2 row sum=(7/θ)^2 ⇒ /49=θ^-2;
residual2.78e−17). B=nullspace(W2) valid. The Phase23 "w2 invalid face" claim
is RETRACTED. Old w2 error is **only target scaling**: old A1=M7−I=u1·A_ind,
so Aadj=u1·a(x,y), T_old=u1·T_true, L_old=L_true+(1−u1)T_true. Old values
p2 .263384916,p1² .507012966,uniform1.234902060,w4vertex .308676071; correct
values p2 .161684456312,p1² .384305579362,uniform .959181065323,w4vertex
.159996678354 (C0*=.404881748688). w1/w2/w3/w4/w5 agree ≤1e−12.

---

## 1. Corrected polynomial/face (w1,w2,w3,w4,w5)

True P2: W=W_{u1}^{⊗2},49 vars,rank25,dim24; u=1/49; Wu=θ^-2 1 residual
2.78e−17; B=nullspace(W)49×24, WB=0. Correct target uses raw adjacency
indicator a(x,y): T=(ln(1/u1)/m)Σp_xp_yW_xy a(x,y) with A1_ind=(M7−I)/u1.
C_full=m^-2Σp_xp_y²W_xy². Normalized L=1−lnC0−C_full/C0−T.
- uniform2 L=.959181065323 (C=.131764601,T=.619539452,R_full=1.407198822)
- p1² L=.384305579362 (C=.503727011,T=.275720995,R_full=.409999807,support25)
- p2 L=.161684456312 (C=.612973525,T=.228518858,R_full=.260914676,support21)
- w4 support23 vertex L=.159996678354 (C=.570917272561,T=.334079562499,
  R_full=.226431399003>0,support23) = sampled P2 minimum, below p2.
w1 poly direct check max9.3e−16; w4/w5 random polynomial checks ≤1.8e−13.
w3 300 true P2 vertices supports{23:14,24:47,25:239}, L range
[.159996678354,.482186946468]; 300 mixtures range[.250209484,.959054782];
no Q<0/below vertex; old values reproduced by target missing1/u1.

## 2. Corrected SOS SDP actual solve (w1; w2 partial)

w1 built quadratic-module level1: L(z)=σ0(z)+Σ_{i=0}^{48} p_i(z)σ_i(z),
σ_i=m(z)^T G_i m(z), m=[1,z0..z23], G_i≽0 25×25; 50 PSD blocks, **16,250
Gram variables**, **2,925 polynomial-identity constraints**, A shape2925×16250,
nnz391,950; L coefficient range[−59.691066,65.948726], L_const=.959181065323;
face residual2.78e−17.
**Solver results (actual return):**
| solver | settings | status | value | seconds | Gram/min eig/residual |
|---|---|---:|---:|---:|---|
| CLARABEL | max_iter500,tol_gap1e−8,tol_feas1e−8 | **infeasible** | inf | 145.6 | none |
| SCS | eps=1e−7,max_iters100000 | **infeasible** | inf | 25.3 | none |
No optimal/optimal_inaccurate; no Gram matrices/min eig/identity residual to
save; no SCS polishing; no dual/Farkas extracted from cvxpy. Therefore **no
certificate and no rigorous dual gap**; status is numerical SDP infeasibility
of this level-1 ansatz. w2 independently assembled corrected A,L (values match
w1/w3/w4/w5; polynomial random error2.9e−15) but its fast SCS had not produced
solver JSON/Gram/status by finalization; no independent certificate/dual.
w4 rational reconstruction theory only (round Gram denominators, interval
identity, exact LDL PSD) not applicable without feasible Gram.

## 3. Interpretation / status

- Corrected SDP is infeasible at level1 (σ0+Σ p_iσ_i, linear multipliers, 25×25
  SOS blocks) in w1's numerical solvers; no certificate. This complements
  Phase23 w1 Handelman d3/d4 infeasibility. It does NOT prove L<0; all sampled
  P2 values positive (min .159996678, R_full>0); no Q<0.
- Higher module degree/multipliers (p_i quadratic, degree4 SOS, etc), reduced
  symmetry ansatz, or exact dual extraction not attempted/completed.
- w5 audit re-run pass:true,audit_complete:true; corrected values/arrays
  verified; w1 solver JSON infeasible CLARABEL/SCS; no Gram/dual; w5 did not
  rerun SDP; no actual certificate; numerical-only caveat; w2 no solver output
  at audit; no finite-only Θ claim.
- Lift: P2 proof extends only products P2⊗P1/tensor powers, not nonproduct
  H/P3/P6; active H/p_outer .0022247 untouched. No finite-only Θ claim;
  corridor unchanged.

## 4. Files

`PHASE24_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_corrected_sdp/`,
`w2_independent_sos/`, `w3_corrected_validation/`, `w4_cert_theory/`,
`w5_phase24_audit/`.
