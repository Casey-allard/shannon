# c7-v-w5 Phase-23 submission — exact p2 Q(u1) values; p2 min sampled R_J/B2; Q baseline vertex correction; no P2 certificate; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase23 exact n2: p2 in Q(u1), u³−2u²−u+1=0, support21, exact weights; W^{⊗2}p=θ^{-2}1 all49 exact; EC0=(-77739/49)+(174760/49)u+(-62372/49)u²=.7397222877822244; EC1=(2799/7)+(-6276/7)u+320u²=.8506666526062364; target.22851885825988036; R_J=.23469653145681188,B2=.22611466941223177,R2=.311468746. p1²RJ.4099998068/B2.389056883; uniform n2 RJ1.4071988216/B2=1.0602493856; S20 RJ.1933887094/B2.1897704214. p2 remains min sampled R_J/B2: w1 1200 unique LP vertices p2 orbit min (numerical .234696531456815 is +3e−15 ABOVE exact p2; below_p2_RJ tolerance mislabel), next distinct RJ.271052725/B2.252138412; w4 150 verts p2 LPvertex108 min; w3 100 verts minRJ.278396/B2.253438; w2 340 points any≤0 false/below_p2 false min p2 both,150 verts minRJ.276835/B2.257104,120 mixes>p2,70 rays slopes minRJ1.10379/B2 1.02054 positive, SLSQP/Powell p2 within tolerance slightly above; no below-p2/negative RJ/B2. B1 positive on250 P2 samples min vertex.17877708,p2.18109220; if B1≥0 on P2 then B2/RJ>0 unproved; B1 fails H/HxH so not all-n. Q baseline CORRECTED: w4 support23 P2 vertex deterministic seed20261221 (p_min0,sum1,W²p residual1.25e−16) has Cfull.570917272561,target.334079562499,Rfull.226431399003>0,Q=.159996678354(C0w4)/.159996699828(C0w3)<p2 .161684483225; RJ.282407661995,B2.257748343816>p2; saved w4_min_vertex_p.npy. w3 300 vertices Qmin.18145 missed it; baseline Q now .159996678 vertex; p2 still min sampled RJ/B2. No Q<0. p2 Q Hessian unrestricted kerA24 all negative, but boundary support21 feasible cone tangent LP min+1.697155891>0 first-order local only. Certificates: w1 n2 Handelman d3 orbits[1,1,10,73]85 cols rank12 LP infeasible stated Farkas minbTy−.165119/minATy−3.64e−17; d4 808 extra,893 cols rank81 infeasible stated Farkas−.001371775/minATy−1.08e−18; ONLY y saved, matrices absent signs not independently verified, floating numeric only. w2 SOS SDP only Lcoeff.npy2925,A_sos.npz2925x16250 csr nnz391950; no result JSON/Gram/solver status => pending/unverified, no SOS certificate. Concavity midpoint>avg199/199 both RJ/B2 observed no proof; vertex enumeration incomplete; no exact global/SOS/Handelman/interval proof over P2. C_H stands; four entropy bounds positive; c_cap retracted; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T. No complete proof.


## P23-EXACT-P2-RJ-B2 — VALID EXACT ALGEBRAIC VALUES + NUMERIC MINIMA for p2; p2 min sampled R_J/B2; global over P2 OPEN; no counterexample

**Pod:** Pod E w1-w5, Pod S w1/w3/w4/w5, Pod V w1 + my audit  
**Claim:** Exact/rational p2 in Q(u1) and R_J/B2 identities, vertices, optimization, p2 global minimality claims on P2.

**Checks:**
- `exact`: w1 exact Q(u1): u³−2u²−u+1=0; exact p2 weights support21 from exact_p2_weights.json; W^{⊗2}p=θ^{-2}1 all49 states exact, weights≥0 sum1,m=θ^{-2}. EC0=(-77739/49)+(174760/49)u+(-62372/49)u²=.7397222877822244; EC1=(2799/7)+(-6276/7)u+320u²=.8506666526062364; target .22851885825988036; R_J .23469653145681188; B2 .22611466941223177; R2 .311468746; B1 .1810922014. Known p1²/uniform/p1/S20 values verified (p1² B2=2*.19452844=.389056883; uniform n2 B2=1.0602493856).
- `search`: w1 1200 unique LP vertices p2 orbit min; next distinct RJ.271052725/B2.252138412; numerical p2 orbit .234696531456815 is +3e−15 above exact p2 .23469653145681188; w1 below_p2_RJ row is tolerance/mislabel, not real below. w4 150 vertices min p2 LPvertex108;100 mixes minRJ.55903/B2.50471; rays minRJ.2442555/B2.2349279>p2. w3 100 vertices minRJ.278396/B2.253438;199 segments concave-like midpoint>avg both, no proof. w2 340 points any≤0 false below_p2 false min p2 both;150 verts minRJ.276835/B2.257104;120 mixes>p2;70 p2 rays slopes all positive minRJ1.10379,B2 1.02054; SLSQP/Powell return p2 within tolerance slightly above; no below-p2/negative. B1 positive on250 P2 samples min vertex.17877708,p2.18109220; if B1≥0 on P2 then B2>0/RJ>0 (B1 unproved; fails H n3/HxH).
- `proof`: No global proof over P2. EC_i rational, target quadratic-over-m, R_J log-rational, B2 quadratic in rational z; no convexity/majorization; concavity only observed199/199 no proof; vertex enumeration incomplete (w1 1200,w4 150,w3 100 samples; w4 found lower Q vertex missed by w3); no SOS/interval/B&B/exact global min certificate. p2 is first-order feasible local min for Q and best sampled RJ/B2, not proven global for RJ/B2; exact global p2 minimality unproved. Even n2 min alone not all-n.

**Exact checks/outcomes:**
- exact p2 Q(u1): EC formulas, R_J.23469653145681188,B2.22611466941223177,R2.311468746; membership all49 exact
- p2 min sampled RJ/B2; no below-p2/negative; w1 below_p2_RJ tolerance above exact p2 not real
- no global proof/convexity/SOS; B1 positive P2 samples unproved

**Verdict:** VALID EXACT ALGEBRAIC VALUES + NUMERIC MINIMA for p2; p2 min sampled R_J/B2; global over P2 OPEN; no counterexample
**Proof gaps:** no global P2 proof (concavity unproved, incomplete vertices, no SOS/interval); p2 exact local only; B1 route unproved
**Prior art:** algebraic field Q(u1), moment/Taylor bounds; internal Phase23
**Receipts:** .../pod_e_entropy/members/c7-e-w1/README.md; .../pod_e_entropy/members/c7-e-w2/outputs/01_p2_opt.json; .../pod_e_entropy/members/c7-e-w4/outputs/p2_scan.log

## P23-P2-CERTIFICATES — VALID NEGATIVE/ARTIFACT AUDIT: no exact/SOS/Handelman/interval global certificate on P2; Handelman numerical sample Farkas unverified due missing matrices; w2 SDP pending; no global proof

**Pod:** Pod E w1/w3/w4/w5, Pod S w1/w2/w3/w5, Pod V w1 + my audit  
**Claim:** Exact/SOS/Handelman/interval global certificate attempts on P2: LP matrices, Farkas duals, SDP status, concavity, vertex enumeration claims.

**Checks:**
- `handelman`: w1 n2 Handelman orbit counts degree0..3 [1,1,10,73] (85 cols); train300 rows rank12; HiGHS primal infeasible status2; reported Farkas minbTy−.1651191082893042,minATy−3.642919299551295e−17,||y||₂17.1534. d4 adds808 orbits:893 cols,rank81,primal infeasible; reported Farkas minbTy−.0013717752474791123,minATy−1.0842021724855044e−18,||y||₂15.9201,max_t−.0128444. ONLY farkas_y saved; A/q matrices not saved; w5 re-audit confirms signs not independently verifiable; floating/numeric only, not exact/rational/interval certificate. d3 max_t−.200826.
- `sos`: w2 SOS SDP quadratic-module ansatz L=σ0+Σ p_i σ_i,50 blocks25x25 Gram, basis z_0..z_23+1,2925 degree≤3 equality rows,nvar16250; saved Lcoeff.npy2925 finite and A_sos.npz shape2925x16250 csr nnz391950; NO result JSON, Gram matrices, PSD solver status/objective/dual gap at audit -> SDP pending/unverified, no SOS certificate. w4 only geometry/lift theory; no code lift.
- `other`: w3 concavity-like along199 random LP-vertex segments and targeted p2↔uniform/p1² (midpoint>endpoint avg both RJ/B2 199/199) but no proof of concavity/quasiconcavity; vertex enumeration incomplete; no SOS/Lasserre/interval B&B; no exact global proof. w1 exact p2 Q(u1) but no over-all-P2 proof. w5 PTC PASS5/5 but explicitly no exact certificate; w1 d3/d4 matrices absent. No negative counterexample/Q<0.
- `scope`: Numerical sample infeasibility of Handelman d3/d4 is obstruction only and not rigorously certified; w2 SDP absent result not evidence either way; no global proof; no P2/SOS certificate exists in receipts at audit.

**Exact checks/outcomes:**
- Handelman d3 85 cols rank12 Farkas−.165119; d4 893 cols rank81 Farkas−.001371775; matrices absent signs not independently verified; floating only
- w2 SOS SDP only A_sos.npz/Lcoeff.npy no result/Gram/status -> pending no certificate
- concavity199/199 unproved; no SOS/Lasserre/B&B/exact global proof; no negative/Q<0

**Verdict:** VALID NEGATIVE/ARTIFACT AUDIT: no exact/SOS/Handelman/interval global certificate on P2; Handelman numerical sample Farkas unverified due missing matrices; w2 SDP pending; no global proof
**Proof gaps:** matrices/results absent; floating signs not rigorous; concavity unproved; vertices incomplete; SDP pending; no counterexample
**Prior art:** Handelman/SOS/Farkas standard; internal Phase23
**Receipts:** .../pod_s_spectral/w1_p2_handelman/outputs/01_n2_handelman_d3.json; .../pod_s_spectral/w1_p2_handelman/outputs/01_n2_handelman_d4.json; .../pod_s_spectral/w5_phase23_audit/README.md

## P23-Q-P2-BASELINE — VALID CORRECTION: lowest sampled Q on P2 is w4 support23 vertex .159996678 < p2 .161684483, so p2 not min Q; Rfull/RJ/B2 positive and above p2 RJ/B2; no Q<0/global proof

**Pod:** Pod S w3/w4/w5 + Pod V w1 + my audit  
**Claim:** Q_C0* baseline/minimum on P2 and p2 local/global claims.

**Checks:**
- `correction`: w5 re-audit: w4 random LP vertex support23 (deterministic RNG seed20261221,p_min0,sum1,W²p residual1.25e−16) has Cfull.570917272561,target.334079562499,Rfull=.226431399003>0,Q=.159996678354 at C0w4(.404881748688)/.159996699828 at C0w3(.404881769889), BELOW p2 Q=.161684456312(C0w4)/.161684483225(C0w3). Saved w4_min_vertex_p.npy. Its R_J=.282407661995,B2=.257748343816,target.334079562499; BOTH above p2 R_J/B2 .234696531/.226114669. So p2 is NOT min Q on sampled P2; w3 300-vertex scan Qmin.18145 missed it; baseline Q corrected to .159996678 vertex (still positive).
- `local`: w3 SLSQP p2 nit1 Q.161684483 stays; p1²/uniform stationary; 300 random LP vertices Q range.18145164-.44119205;300 mixtures Q.19556-.95916; SLSQP random vertices min.20833341. Hessian at p2 unrestricted tangent kerA dim24 all negative eig(−59.906..−5.940); p2 boundary support21; feasible tangent cone LP min∇Q·d=+1.697155891>0 => first-order local min only; negative unrestricted curvature does not feasible-descend. w4 vertex .159996678 below p2 means local min evidence does not rule lower nonconvex vertices. No Q<0/negative mass valid candidate.
- `scope`: Q_C0* baseline corrected; p2 not global/min sampled Q; R_J/B2 p2 still min sampled values. No Q<0; no global proof; H first-order tangent only for n3. No R/Theta.

**Exact checks/outcomes:**
- w4 support23 P2 vertex Q=.159996678354(C0w4)/.159996700(C0w3)<p2 .161684483225; Rfull.226431399>0; RJ.282407662,B2.257748344>p2; valid, saved npy
- w3 missed it;300 verts Qmin.18145; p2 boundary Hessian24 negative but cone tangent+1.697 local only; no Q<0
- p2 still min sampled RJ/B2; no global Q/R proof

**Verdict:** VALID CORRECTION: lowest sampled Q on P2 is w4 support23 vertex .159996678 < p2 .161684483, so p2 not min Q; Rfull/RJ/B2 positive and above p2 RJ/B2; no Q<0/global proof
**Proof gaps:** Q global minimum unproved; local first-order only; vertex enumeration incomplete; no SOS certificate; no counterexample Q<0
**Prior art:** Q tangent C0*; internal Pod S phase23
**Receipts:** .../pod_s_spectral/w5_phase23_audit/README.md; .../pod_s_spectral/w4_p2_lift_theory/README.md; .../pod_v_verify/c7-v-w1/outputs/n2_sos_rj_phase23_audit.txt

## P23-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested; H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242. B2 valid minH+.04705074; K2/TK only R2 not RJ. c_H=.027083737 stands; corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_cap.01915 retracted; Bellman roots≤1 at c_H H/HxH saturation; Rfull valid/not ordered R2; normalized Phase18 example valid, raw4.439 invalid.
- `podT`: No Pod T phase23; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE22_SYNTHESIS.md

## P23-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Q(u1) algebraic field arithmetic, Rényi/Taylor/Jensen bounds, convexity/concavity, Handelman/SOS/Farkas standard; internal P2 vertex scans; no new external prior hit.
- `hygiene`: w1 below_p2_RJ mislabel: p2 orbit numerical RJ.234696531456815 is +3e−15 ABOVE exact p2 .23469653145681188; no real below-p2; w5 confirms. w4 support23 vertex Q.159996678 <p2 .161684483 corrects w3 p2 sampled-min Q claim; R_J/B2 vertex above p2 so p2 min RJ/B2 unaffected. Handelman d3/d4 w1 matrices absent; only y; signs not independently verifiable; numeric only. w2 SOS SDP pending only Lcoeff/A_sos.npy/A_sos.npz, no result JSON/Gram/solver status; not certificate. Binary npys/npz many: Lcoeff.npy,A_sos.npz,p2_lp_minQ.npy,p2_slsqp_best.npy,p2_best_vertex.npy,best_p.npy,w4_min_vertex_p.npy,n2_d4_data.npz; flagged. w4 random vertex baseline Q lower; p2 boundary Hessian all negative unrestricted but cone tangent+1.697 local only. Root E18:30:44 present; root S absent at poll; Pod E/S/V dirs; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; below_p2_RJ tolerance; Q baseline vertex correction; missing matrices/SDP pending
- binary npys/npz; local Hessian caveat; roots E present S absent; no Pod T
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase23.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase23 exact n2: p2 in Q(u1), u\u00b3\u22122u\u00b2\u2212u+1=0, support21, exact weights; W^{\u22972}p=\u03b8^{-2}1 all49 exact; EC0=(-77739/49)+(174760/49)u+(-62372/49)u\u00b2=.7397222877822244; EC1=(2799/7)+(-6276/7)u+320u\u00b2=.8506666526062364; target.22851885825988036; R_J=.23469653145681188,B2=.22611466941223177,R2=.311468746. p1\u00b2RJ.4099998068/B2.389056883; uniform n2 RJ1.4071988216/B2=1.0602493856; S20 RJ.1933887094/B2.1897704214. p2 remains min sampled R_J/B2: w1 1200 unique LP vertices p2 orbit min (numerical .234696531456815 is +3e\u221215 ABOVE exact p2; below_p2_RJ tolerance mislabel), next distinct RJ.271052725/B2.252138412; w4 150 verts p2 LPvertex108 min; w3 100 verts minRJ.278396/B2.253438; w2 340 points any\u22640 false/below_p2 false min p2 both,150 verts minRJ.276835/B2.257104,120 mixes>p2,70 rays slopes minRJ1.10379/B2 1.02054 positive, SLSQP/Powell p2 within tolerance slightly above; no below-p2/negative RJ/B2. B1 positive on250 P2 samples min vertex.17877708,p2.18109220; if B1\u22650 on P2 then B2/RJ>0 unproved; B1 fails H/HxH so not all-n. Q baseline CORRECTED: w4 support23 P2 vertex deterministic seed20261221 (p_min0,sum1,W\u00b2p residual1.25e\u221216) has Cfull.570917272561,target.334079562499,Rfull.226431399003>0,Q=.159996678354(C0w4)/.159996699828(C0w3)<p2 .161684483225; RJ.282407661995,B2.257748343816>p2; saved w4_min_vertex_p.npy. w3 300 vertices Qmin.18145 missed it; baseline Q now .159996678 vertex; p2 still min sampled RJ/B2. No Q<0. p2 Q Hessian unrestricted kerA24 all negative, but boundary support21 feasible cone tangent LP min+1.697155891>0 first-order local only. Certificates: w1 n2 Handelman d3 orbits[1,1,10,73]85 cols rank12 LP infeasible stated Farkas minbTy\u2212.165119/minATy\u22123.64e\u221217; d4 808 extra,893 cols rank81 infeasible stated Farkas\u2212.001371775/minATy\u22121.08e\u221218; ONLY y saved, matrices absent signs not independently verified, floating numeric only. w2 SOS SDP only Lcoeff.npy2925,A_sos.npz2925x16250 csr nnz391950; no result JSON/Gram/solver status => pending/unverified, no SOS certificate. Concavity midpoint>avg199/199 both RJ/B2 observed no proof; vertex enumeration incomplete; no exact global/SOS/Handelman/interval proof over P2. C_H stands; four entropy bounds positive; c_cap retracted; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T. No complete proof.",
 "key_findings": [
  "exact p2 Q(u1): EC formulas,RJ.23469653145681188,B2.22611466941223177,R2.311468746; known values verified",
  "p2 min sampled RJ/B2; below_p2_RJ tolerance +3e\u221215 above exact; no below-p2/negative; no global proof; B1 positive P2 unproved",
  "Q baseline correction: w4 support23 vertex Q.159996678<p2 .161684483; Rfull.226431399>0,RJ/B2 above p2; p2 not min Q but min RJ/B2",
  "no exact/SOS/Handelman certificate: d3/d4 matrices absent numeric only; SOS SDP pending no result; concavity unproved; p2 Hessian boundary local first-order +1.697",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase23.txt"
 ]
}
```
