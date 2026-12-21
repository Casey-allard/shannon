# c7-v-w1 — Phase-24 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 24. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-142. **Write scope:** only
`runs/phase24/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase23_baseline.md`, `submission_phase23_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. Corrected n2 target scaling and SOS/SDP

Own `scripts/audit_n2_sos_b1_phase24.py` → `outputs/n2_sos_b1_phase24_audit.json`.
**Target bug:** old A1=M7−I=u1·A_ind ⇒ T_old=u1·T_true,
L_old=L_true+(1−u1)T_true,1−u1=.4450418679. Own checks: uniform old1.234902060
vs true .959181065 (diff .275720995=(1−u1)·.619539452); p2 .263384916 vs
.161684456 (diff .101700460=(1−u1)·.228518858); p1² .507012966 vs .384305579;
w4 vertex .308676071 vs .159996678. **Face valid:** uniform p0=1/49 satisfies
Wp0=θ^-2 1 residual2.78e−17;B=nullspace(W),dim24;w3 validation corrected
values match.
**Corrected true-P2 SOS SDP (w1):** L=σ0+Σp_iσ_i, σ=mᵀGm,m=[1,z0..z23],
50 blocks25×25=16250 Gram variables,2925 constraints,A_nnz391950; L range
[−59.6911,65.9487],L_const=.9591810653,poly_direct_check_max9.3e−16; own
artifact A[2925,16250],nnz391950 finite,L len2925,L0=.95918106532345;w5
independent poly eval max1.77e−13. Corrected values uniform .959181065,
p1² .384305579,p2 .161684456,w4 vertex .159996678.
**Solver statuses:** CLARABEL **infeasible,value inf,145.6s**; SCS **infeasible,
value inf,25.3s**; no Gram/PSD/eigenvectors/dual/Farkas/objective/gap files.
w2 independent fast SCS eps1e−5/max30000 and eps1e−4/max3000 both killed after
~95s/>120s wall, no status/value/Gram/eig/cert/Farkas (02_sdp_solver.json:
certificate false,Farkas null). w5 final pass:true,complete:true,
discrepancies[] but explicitly did NOT rerun SDP and actual_certificate_exists
false; calls w1 infeasibility plausible numerical report. Thus level1
quadratic-module SOS ansatz numerically infeasible on true P2; **no exact/
rational/interval/dual certificate of Q<0/Q≥0**, no proof; higher-degree/
alternative SDP open. Old Phase23 wrong-target SDP not a certificate.

## 2. B1 claims

Own n2 evaluator (`outputs/b1_best_vertex_audit.json`): p2 B1=.181092201352,
B2=.226114669412,R_J=.234696531457,EC[.73972228778,.85066665261]; own eval
of w1 saved SLSQP best vertex EC[.611208951470,.886390182928],target
.329890162890,**B1=.172510702712**,B2=.254543537688,R_J=.283024270885,Wp
residual1.39e−16,minp0; matches w1 reported new/SLSQP min. B1≤B2≤R_J.
**Wider minima:** w2 1488 points any_B1≤0 false, min **.170320517586**
LP_1/gauss_1 support25 (EC[.66397660,.84252001],target .323182865716,
B2 .239176352054,R_J .257683362332);25 below p2,22 below prior .17877708;
min slope at p2 .8105175,max1.1238122. w4 800 vertices min
**.171582641566** V125 support25 (EC[.600983538608,.896456558048],target
.330977261778,B2 .256550331982,R_J .287515917439);5 vertices≤p2;mixtures
min .248581728,rays min .186241073;negative_B1 empty. w1 1200 Phase23
vertices min .178866939;900 new vertices/SLSQP .172510703.
p2 remains sampled min B2/R_J (.226114669/.234696531);new B1 minima have
larger B2/R_J. w3 250 random vertices min .180068997; **198/198 segments
concave-like** (midpoint>avg,min excess .0519686,median .177211),0 convex;
w1 100/100 lines concave-like;p2→uniform increases. Numerical only: **no
concavity proof,no vertex exhaustion,no SOS/interval cert**;w5 PTC PASS;
no global proof B1≥0 on P2,no B1≤0 counterexample; H n3 B1 −.037884 outside
P2. n2 positivity OPEN.

## 3. Carried

Phase23 valid P2 vertex t65 Q_C0*=.159996678<p2 .161684456,R_full=.226431399
<p2 .260914676, while its R_J .282407662,B2 .257748344 >p2; p2 not min
Q/Rfull, still sampled min R_J/B2. Phase21 Handelman full586 numeric
infeasible only (float error comparable margins;restricted41 LP used non-P3
points invalid). K2 correction: K2=B2+½ΣVar bounds R2 only,exceeds R_J at
12/16 rows. R_J/B2/R_full valid; corrected Phase20 mixture C_full=.199885639488,
R_full=.403201620267/per n .067200270>cH; prior .11489899/.01914983
retracted. V=1 fails p1 prefixes; finite-DAG harmonic equivalence only; roots≤1
at cH(H/H×H saturation1); no universal V/ρ proof. Support bound refuted at
H×H n6(EL2.196965>EH1.488143;Sgap1.296891>gap.588069). m4 Q_H² best225,no
code≥226;225≤α(Q_H²)≤299(θ²299.548039152,θ′=θ no improvement;rowfibre
LP321.5625/MILP dual320 weaker);no α≥260/290/300 or θ-tightness proof;
α(Q_H²)=21;Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2
LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried;no new Θ bound.

## 4. Receipts

`outputs/selftest_phase24.json`, `outputs/phase24_claim_audit.json`,
`outputs/n2_sos_b1_phase24_audit.json`, `outputs/b1_best_vertex_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
