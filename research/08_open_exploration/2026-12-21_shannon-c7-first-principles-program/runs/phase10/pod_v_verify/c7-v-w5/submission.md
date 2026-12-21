# c7-v-w5 Phase-10 submission — entropy-gap proof attempts, derivative correction, n2 fragment, copositive SDP, alpha carried

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7) exists in Phase10; corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Entropy-gap/weak-TRMI/PZ: no proof of ANY positive beta, H>=L_n+c n, PZ E2 lemma, H>=17/16L, or certified-global counterexample. Major correction: total-envelope identity E2=s m'/m+s²m''/m FALSE when p(s) varies; exact n1 BranchA s=.6 m=31/101,m'=1200/10201,m''=-221500/1030301,E=s m'/m=720/3131; actual E2=720/3131 but total formula=-7020/316231=-.022199 negative; difference -79740/316231; fixed-p identity valid; log m_n numerically concave in t=ln s (n1 exact D_t²lnm=-736020/9803161=-.07508<0); coefficient positivity gives no E2 upper bound. Pod S w3 n2 max-atom LP fill bound H>=2.401648939>L2=2.398523775 margin.003125 (LP-numeric no rational dual cert; only H>=L_n finite n2 fragment; not17/16L2=2.5484315, not collision). Copositive S+N: lead unbounded formulation invalid; w5 corrected min c=.0908519729≈theta^-2=.0908519722 >>target.0746797084; no valid certificate below target. Pod A new valid lower bound H-L>=Σp_xh(p_x/m)−nΛln(1/s) positive+.11745586 at hyperplane; uniform positivity open. All28 window candidates pass; outside crystals fail; no search violations. alpha(Q_H^2)=21 carried exact finite (my Phase9 independent kInfeasible204.55s, max-a kOptimal a3, fixedW all kInfeasible) no new Pod L phase10; theta(Q)=5.216754752740535 and Theta(C7) open. No Pod T phase10. No complete proof; no uniform beta; no strict Theta bound.


## P10-ENTROPY-GAP-NO-PROOF — OPEN: no entropy-gap proof and no certified-global counterexample; all mechanisms insufficient

**Pod:** Pod E root/w1-w5, Pod S root/w1-w5, Pod A w1-w5  
**Claim:** Phase10 grand proof sprint: any proof of uniform beta>0 TRMI, H>=L_n+c n, PZ E2 lemma, H>=17/16L, or certified-global counterexample?

**Checks:**
- `Pod_E`: PHASE10_RESULTS24: NO proof of ANY uniform beta>0, H>=L_n+c n(c>0), PZ E2<=E2max=(nΛ)²/(1−m^{1/16}), or H>=17/16L_n; no certified-global counterexample. All28 window candidates pass PZ/LP; mean-only qx<=1−Λ fails11/28; tightest PZ margin+.042234 at n3 S62; tightest E2 deficit .160019 at p*; outside n2 crystals s=.70-.95 fail PZ/LP (s=.70 PZ margin−.058321).
- `Pod_S`: PHASE10_RESULTS: no proof/no counterexample for strong collision ||p||²<=7^{-2n/3} or weak H>=17/16L; n1 collision bound carried; n3 H equality; n2 relaxations too weak; copositive S+N no valid cert; all known points pass.
- `Pod_A`: w4 search no violations; w1 sparse reweighted L1 n2 H3.008/norm².05463, n3 H4.5646/norm².01220 no violation; w2 exact n1 support enumeration and exact-rational KKT n2 candidates c positive min.098 at u1 H n3; DNN global bracket numeric not certified; w3 hyperplane exact and new lower bound +.11746; no proof/counterexample.
- `searches`: Pod E w4 targeted n3 s=.6 FISTA best m=.0287346774 support73 > global p* .0284379907 (no violation), H4.099,c=.1831,gap17 .3275,gap23 .2072; Pod S w2 single-swap p_H isolation all14406 infeasible; Pod E w1 logm_shape/LSI; no counterexample.

**Exact checks/outcomes:**
- no proof of any positive beta/gap/PZ; no certified-global counterexample
- all known window candidates pass; outside crystals fail
- search no violation; no complete proof

**Verdict:** OPEN: no entropy-gap proof and no certified-global counterexample; all mechanisms insufficient
**Proof gaps:** global minimizer certification n2/n3; nonlinear all-n entropy/collision proof; s>u1 global; no uniform beta
**Prior art:** entropy programme phases0-9 carried
**Receipts:** .../pod_e_entropy/PHASE10_RESULTS.md; .../pod_s_spectral/PHASE10_RESULTS.md

## P10-DERIVATIVE-ENVELOPE-CORRECTION — VALID EXACT CORRECTION/OBSTRUCTION: derivative identity false; mechanism gives no proof

**Pod:** Pod E w1/w3/w5 + my independent exact Fraction verification  
**Claim:** Phase10 brief identity E2=s m'/m+s²m''/m with total envelope derivative m''; coefficient positivity/log-convexity mechanism for E2 upper bounds.

**Checks:**
- `false_total_identity`: FALSE when p(s) varies: total m_n=min_p m_p envelope second derivative includes p'(s) response; only first derivative E=s m_n'/m survives. Fixed-p m_p(s)=sum c_a s^a,c_a>=0: E=s m_p'/m_p and E2=s m_p'/m_p+s²m_p''/m_p valid (residuals<=1.4e-17 w3).
- `exact_counterexample`: Independent Fraction check outputs/phase10_key_exact_checks.txt: n1 BranchA s=3/5 m=(1+s−s²)/(5−s²−s)=31/101; m'=1200/10201; m''=−221500/1030301; E=s m'/m=720/3131=.2299584797; actual E2=E=720/3131. Brief total formula s m'/m+s²m''/m=−7020/316231=−.02219896 NEGATIVE impossible; difference−79740/316231. w5 exact same.
- `fixed_p_check`: p_H F=(1+2s³)/49 at s=3/5: m=179/6125,m'=54/1225,m''=36/245; E=162/179,E2=486/179 exact; w3 fixed-p use correct, not false total identity.
- `logm_shape`: w1 D_t²ln m_n numerically NEGATIVE on window branches (opposite fixed-p log-convexity): n1 exact D_t²lnm1=E+s²m''/m−E²=−736020/9803161=−.0750798645 at s=.6 (my exact match); dense n1 [−.07508,−.03325]; n2 −1.602,−.788,−1.007,−.738,−1.749,−.390,−.024 at .56,.58,.60,.625,.65,.70,.80; n3 −3.003,−1.725,−2.662,−.891 at .58,.60,.62,.625; p* .6025-.6175 −1.702..−2.015,−3.886. Slopes E decrease. PD coefficient positivity gives only LOWER bounds Var>=0,E2>=E²,E2>=E; no upper E2; even concavity proof gives only slope ordering/lower m_n bounds.
- `scope`: Numerical log-concavity is observation not theorem; exact rational n1 counterexample proves total-envelope identity false; no E2 upper bound/PZ proof. Any claim using total m'' as E2−E² would be OVERCLAIM/error. Pod E w5/root correctly flags.

**Exact checks/outcomes:**
- independent exact n1 m31/101,E720/3131,total formula−7020/316231 negative verified
- fixed-p identity valid; total-envelope false; log m concavity numeric; no E2 bound/proof
- w3 fixed-p use correct; w1/w5 correction accepted

**Verdict:** VALID EXACT CORRECTION/OBSTRUCTION: derivative identity false; mechanism gives no proof
**Proof gaps:** no E2 upper bound; log-concavity unproved; coefficient positivity insufficient
**Prior art:** entropy programme; fixed-p derivative standard
**Receipts:** outputs/phase10_key_exact_checks.txt; .../c7-e-w5/README.md; .../c7-e-w1/outputs/logm_shape.json

## P10-N2-ENTROPY-FLOOR-FRAGMENT — CONDITIONAL/LP-NUMERIC FINITE n=2 FRAGMENT; not uniform beta/all-n proof

**Pod:** Pod S w3 + my independent recomputation  
**Claim:** Finite n=2 fragment: max-atom LP M1=θ^{-2}=.0908519722822264 on P2 ⇒ fill bound H(p)>=2.4016489394 > L2=2lnθ=2.3985237752 for all p∈P2; margin+.00312516.

**Checks:**
- `logic`: For any distribution with all weights<=M1, entropy minimized by filling k=11 atoms at M1 and remainder r=1−kM1=.0006283048955 on one more atom: H>=−kM1 ln M1−r ln r=2.4016489393521017. LP HiGHS optimal max atom=θ^{-2}; no rational dual certificate extracted (LP-numeric). My independent recomputation outputs/phase10_key_exact_checks.txt matches all numbers.
- `scope`: Proves only weaker H>=L_n at n=2 u1 (already true generally from cap p_x<=θ^{-n}: H>=−ln p_max=nlnθ=L_n); refines n2 by+.003125. Does NOT reach (17/16)L2=2.548431511; does NOT prove collision/Rényi2 target ||p||²<=.0746797084; no uniform n constant/beta; no all-n/s>u1. Pod S root/w3 label finite/LP-numeric explicitly.

**Exact checks/outcomes:**
- independent Hfill2.401648939>L22.398523775 verified; margin.00312516; not17/16L
- LP no rational dual cert; n2 only; no uniform beta/proof

**Verdict:** CONDITIONAL/LP-NUMERIC FINITE n=2 FRAGMENT; not uniform beta/all-n proof
**Proof gaps:** LP dual certification absent; only n2 u1 H>=L_n; target17/16L and collision open
**Prior art:** entropy phase9/10
**Receipts:** outputs/phase10_key_exact_checks.txt; .../c7-s-w3_n2_cert/outputs/01_entropy_floor.json

## P10-COPOSITIVE-SDP-OBSTRUCTION — VALID NEGATIVE OBSTRUCTION / formulation correction: copositive SDP gives θ^{-2} not target

**Pod:** Pod S lead/w1/w5 audit + my read  
**Claim:** Degree-2 copositive S+N relaxation for n2 collision target: any valid upper certificate below θ^{-2}?

**Checks:**
- `status`: Pod S lead/w1 direct formulation: SCS/CLARABEL unbounded at target/θ^{-2} (free directions/missing normalization). w5 independent corrected audit: A rows ones+cos/sin for B² nonzero, N49,m25,rank25,b=e0; Ap=b valid; S>=0,N>=0,S+N=−I−A^TMA,b^TMb=−c =>||p||²<=c valid. Feasibility at c=target .0746797084: SCS infeasible; c=.09 infeasible; c=θ^{-2}+1e-4 and1 optimal. Meaningful MINIMAL c (not literal max c): SCS .0908519722814 (optimal,bMb residual9.5e-15,S min eig−1.9e-10,N min entry−1.6e-10), CLARABEL .0908519729058; both≈θ^{-2}=.0908519722822; >>target gap .0161723. Literal MAX c unbounded trivial M=−λbb^T,S=0,N=−I+λ11^T gives c=λ.
- `scope`: No valid copositive certificate below target; S+N relaxation no stronger than weak θ^{-2}/level1/autocorrelation bound. Lead 'infeasible at target' vs w1 'unbounded' are formulation artifacts; w5 corrected min-c shows θ^{-2}. No proof/counterexample.

**Exact checks/outcomes:**
- w5 corrected min c=.0908519729≈θ^-2>target; feasibility target/.09 infeasible; no valid certificate
- lead unbounded formulation invalid/free directions; w5 audit resolves
- no proof/counterexample

**Verdict:** VALID NEGATIVE OBSTRUCTION / formulation correction: copositive SDP gives θ^{-2} not target
**Proof gaps:** no higher-degree SOS/copositive proof; no certificate below target
**Prior art:** Pod S phase10
**Receipts:** .../c7-s-w5_phase10_audit/README.md; .../c7-s-w5_phase10_audit/outputs/copos_audit.json

## P10-NEW-INEQUALITY-PODA — VALID FRAGMENT/CONDITIONAL lower bound; uniform positivity OPEN

**Pod:** Pod A w3 + my logical audit  
**Claim:** New information-theoretic lower bound: KKT q marginals=p; H(p)-L_n=H(Y|X)-nΛ_n ln(1/s) >= sum_x p_x h(p_x/m_n)-nΛ_n ln(1/s); positive +.11745586 at u1 H n3.

**Checks:**
- `derivation`: q_xy=p_xp_y M_xy/m; KKT Wp>=m1 equality on support => q marginals p (q symmetric); M_xx=1 => atom q(x|x)=p_x/m=t_x; entropy of distribution with one atom mass t >=h2(t); so H(Y|X)>=Σ p_x h2(p_x/m). H(Y|X)=H(p)-L_n+nΛ_n ln(1/s); rearrange. At u1 H t=.745250679,h2(t)=.567492909,nΛln(1/s)=.450037047,difference .117455862>0; actual H-L=.294034635.
- `scope`: Valid nonlinear lower bound for global minimizers/KKT with q marginals p. Uniform positivity of RHS over all global minimizers/window unproved; max-atom cap alone insufficient (concentrating at p_x=m can make sum p_x h small). Does not prove H>=17/16L or any c>0 all-n. No counterexample; new fragment only.

**Exact checks/outcomes:**
- identity/inequality derivation valid; hyperplane RHS+.11745586>0 actual gap.29403
- uniform positivity unproved; cap alone insufficient; no proof

**Verdict:** VALID FRAGMENT/CONDITIONAL lower bound; uniform positivity OPEN
**Proof gaps:** uniform positivity of RHS; no all-n/s>u1 proof; no uniform beta
**Prior art:** Pod A phase10
**Receipts:** .../c7-a-w3/outputs/phase10_entropy_attack.run.log

## P10-CARRIED-ALPHA-AND-THETA — VALID CARRIED FINITE THEOREM (independent solver reproduction phase9); no asymptotic Theta claim

**Pod:** carried Phase9 alpha=21 + my Phase9 independent audit; no Pod L phase10 dir  
**Claim:** carried alpha(Q_H^2)=21 status and theta(Q)/Theta(C7) status.

**Checks:**
- `alpha`: alpha(Q_H^2)=21 exact finite carried from Phase9; independently validated by my own binary a=0 normalized MILP kInfeasible204.55s/nodes18038, w3 402.92s/17697, w1 247.42s/18038; my max-a kOptimal a3 (50.55s); my fixedW a1 1/1,a2 10/10,a3 198/198 kInfeasible; normalization/cuts6763/cliques1379/model8143 rows independently rebuilt. No Pod L phase10 directory; no new22-set/alpha claim.
- `theta`: alpha=21 finite gives alpha(G')=20, Theta(Q)>=sqrt21=4.582575695, lift1029 rate3.1773805237, alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; theta(Q)=5.216754752740535 and theta-tightness open; no all-n theta-rate family; no Theta(C7) upper/lower movement.
- `no_podT`: No Pod T phase10 dir; carried tensor status unchanged.

**Exact checks/outcomes:**
- alpha=21 carried and independently confirmed phase9; no new phase10 claim
- finite only; theta(Q),Theta(C7) open
- no Pod T phase10

**Verdict:** VALID CARRIED FINITE THEOREM (independent solver reproduction phase9); no asymptotic Theta claim
**Proof gaps:** theta-tightness open; no all-n rate; no Theta(C7) bound
**Prior art:** Phase9 alpha proof
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7

## P10-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Entropy-gap/PZ/LSI/copositive programme internal Pod E/S phases5-10; Alon–Füredi/Jamison–Brouwer–Schrijver classical; information-theoretic decomposition standard; fixed-p derivative identity standard; no new external prior hit found.
- `hygiene`: Pod E w5 correctly flags phase10 brief derivative identity false with exact rational n1 counterexample; Pod E w1 logm_shape confirms envelope concavity; Pod S root/w5 correct lead unbounded copositive formulation to meaningful min c=theta^-2; Pod S w3 n2 fragment explicitly LP-numeric/no rational dual cert; Pod A w3 new inequality correctly says uniform positivity open; Pod E root docs appeared16:24, Pod S root16:22; Pod A root results docs absent at final poll (workers/STATUS present); no Pod T/L phase10 dirs; no pycache from me.

**Exact checks/outcomes:**
- prior internal/classical
- hygiene: derivative identity corrected; copositive min-c correction; n2 fragment LP-numeric scope; no overclaim from Pods E/S/A
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase10.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7) exists in Phase10; corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Entropy-gap/weak-TRMI/PZ: no proof of ANY positive beta, H>=L_n+c n, PZ E2 lemma, H>=17/16L, or certified-global counterexample. Major correction: total-envelope identity E2=s m'/m+s\u00b2m''/m FALSE when p(s) varies; exact n1 BranchA s=.6 m=31/101,m'=1200/10201,m''=-221500/1030301,E=s m'/m=720/3131; actual E2=720/3131 but total formula=-7020/316231=-.022199 negative; difference -79740/316231; fixed-p identity valid; log m_n numerically concave in t=ln s (n1 exact D_t\u00b2lnm=-736020/9803161=-.07508<0); coefficient positivity gives no E2 upper bound. Pod S w3 n2 max-atom LP fill bound H>=2.401648939>L2=2.398523775 margin.003125 (LP-numeric no rational dual cert; only H>=L_n finite n2 fragment; not17/16L2=2.5484315, not collision). Copositive S+N: lead unbounded formulation invalid; w5 corrected min c=.0908519729\u2248theta^-2=.0908519722 >>target.0746797084; no valid certificate below target. Pod A new valid lower bound H-L>=\u03a3p_xh(p_x/m)\u2212n\u039bln(1/s) positive+.11745586 at hyperplane; uniform positivity open. All28 window candidates pass; outside crystals fail; no search violations. alpha(Q_H^2)=21 carried exact finite (my Phase9 independent kInfeasible204.55s, max-a kOptimal a3, fixedW all kInfeasible) no new Pod L phase10; theta(Q)=5.216754752740535 and Theta(C7) open. No Pod T phase10. No complete proof; no uniform beta; no strict Theta bound.",
 "key_findings": [
  "NO entropy-gap/weak-TRMI/PZ proof, NO certified-global counterexample; all28 window candidates pass",
  "exact correction: total-envelope E2 derivative identity FALSE; n1 BranchA E2 formula negative; fixed-p valid; log m_n numerically concave; no E2 bound",
  "n2 H>=2.401648939>L2 finite LP-numeric fragment only (not17/16L, not collision, no uniform beta)",
  "copositive SDP corrected min c=theta^-2>target; lead unbounded artifact; no proof",
  "Pod A new lower bound H-L>=\u03a3p_xh(p_x/m)-n\u039bln(1/s) valid fragment; uniform positivity unproved",
  "alpha(Q_H^2)=21 carried finite exact, phase9 independently confirmed; theta(Q),Theta(C7) open; no Pod T phase10"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/phase10_key_exact_checks.txt",
  "outputs/prior_art_phase10.txt"
 ]
}
```
