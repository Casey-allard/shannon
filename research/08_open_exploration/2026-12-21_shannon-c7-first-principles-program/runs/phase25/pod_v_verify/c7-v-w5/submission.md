# c7-v-w5 Phase-25 submission — slices NOT face (H line crystals); naive induction fails; no amortized potential; P2 d5/d6/SOS no certificate; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Slice-face claim FALSE at tight/nonproduct points: H n3 all7 first and last slices nonface uniform affine-line crystals size7 mass1/7 energy1/7=.142857 vs theta^-2=.090852 residual .05200517, q diagonal all C_i=1,E[a]=0,slice R_J=R2=R_phi=0; p2 n2 all7 nonface supports2-4 energies .448-.680 vs theta^-1 .301417, slice R_J [.185725,0,.041478,.041478,0,.185725,.399924] two zero-gap; S62/S65/p*/Hdef/S20 nonface; H×H first slices line⊗H nonface energy .003912 vs theta^-5 .002488 RJ=R2=.08125121; H^m slice (m−1)*.08125121 deficit constant2c_H=.054167; only products/uniform first slices face (p1xp2 last7 nonface). Entropy chain exact residual≤6.66e−16 but suffix conditional given X,Y1 is Y-row-weighted, not X-slice; no X-slice decomposition. Weighted X-slice mean below parent: p2 .120482 vs.234697 Δ.114215; S62 .134870 vs.210745 Δ.075874; S65 .146831/.232442 Δ.085611;p* .167577/.252734 Δ.085157;H 0/.081251 Δ.081251;uniform n3 .703599. w2 p2 weighted .110084 differs w3/w4 authoritative .120482; w2 S62/S65/p* at u1 .173802/.193706/.225176 caveat. Naive slicing induction R_J>=first+ΣwRJ(pa) FALSE at nonproducts: gaps H−.30002470,p2−.07300636,S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; products~1e−15; target residuals H.300025,p2.035827,S62.076366,S65.073607,p*.020202,Hdef.308208,S20.020645. Weighted-slice inequality alone held tested10 with positive surplus H.081251,uniform.703599,p1 products.205,H×H.081251 but NOT proved; gives no lower bound slice sum. H B1 mixing−.037884 while slices B1=0; B2 mixing+.047051 -> must use nonlinear B2/RJ not B1. No amortized potential: need R_J>=ΣwRJ^mod+M+cn or Y-prefix drift with row-weighted suffix controlling zero-gap crystals/energy excess; H slice energy excess .052 weighted below .300 deficit; no proof/counterexample. P2 higher degree: orbits exact d0..6[1,1,10,73,808,7639,67224], cumulative85,893,8532,75756; d5/d6 ranks unknown/no Handelman d5 solve (only d5 orbit npz9.76MB/meta); corrected level1 SOS CLARABEL infeasible145.6s/SCS25.3s reported no Gram/min-eig/identity/dual/Farkas, w2 independent SCS timed out; w3 verified A identical diff0,L maxdiff2.06e−11,poly error1.79e−13; no SOS certificate. Hessian negative definite at104 sampled vertices/points (min−66.28,max−3.765,0 positive) evidence concavity only; no all-vertex/Hessian PSD proof/vertex enum/exact interval reconstruction; no Q<0. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T; root E present root S absent poll. No complete proof.


## P25-SLICE-FACE — VALID NEGATIVE/CORRECTION: slices of global minimizers NOT generally face; H line-uniform crystals, p2 all nonface, S62/S65/p*/HxH nonface; no counterexample to entropy floors

**Pod:** Pod E w1/w2/w3/w4/w5, Pod S/V + my audit  
**Claim:** Slices of u1 global minimizers are face points / conditioning structures.

**Checks:**
- `face_results`: Products/uniform face: p1²5/5→p1; p1³5/5→p1²; p1xp2 first5/5→p2,last7/7 nonface; uniform n2/n3 7/7 face. Nonface: p2 n2 all7 first/last nonface supports2-4 energies.448-.680 vs theta^-1 .301417 residual.288-.423; slice R_J values [.185725,0,.041478,.041478,0,.185725,.399924], two zero-gap slices mass.122 each. H n3 all7 first and last nonface uniform affine lines size7 mass1/7 density1/49 energy1/7=.142857 vs theta^-2=.090852 residual .05200517; q diagonal all C_i=1,E[a]=0,slice R_J=R2=Rphi=0 crystals. S62/S65/p* all first/last nonface (u1 eval; max residual.206/.183/.237); Hdef/S20 s.6 nonface. HxH n6 first slices line-uniform⊗H n5 support343 mass1/7 energy.003912 vs theta^-5 .002488 residual.0014 nonface R_J=R2=.08125121,Rphi=.15249066; H^m slice line⊗H^{m-1} R_J=(m-1)*.08125121 parent m*.08125121; per-n deficit vs c_H(3m-2)=2c_H=.054167. No negative slice R_J found; slices can be zero-gap crystals.
- `support`: w4 slices.log/slices.json and w1 slice_study, w2/w3 agree on main face pattern; w2 S62/S65/p* u1 eval differs from window s.6 parent values; w3/w4 authoritative.
- `scope`: Slice-face claim FALSE at tight/nonproduct points. This does not refute R_J positivity; totals remain positive; zero-gap slices obstruct naive induction. No counterexample to floors; no proof.

**Exact checks/outcomes:**
- H 7/7 first+last slices nonface line crystals energy.142857 vs.090852 residual.052,slice RJ=R2=Rphi=0
- p2 all7 nonface supports2-4 energy.448-.680 vs.301417; slice RJ list two zero-gap; products/uniform face
- HxH line⊗H nonface RJ.081251; H^m deficit2c_H; no negative slice; no proof/counterexample

**Verdict:** VALID NEGATIVE/CORRECTION: slices of global minimizers NOT generally face; H line-uniform crystals, p2 all nonface, S62/S65/p*/HxH nonface; no counterexample to entropy floors
**Proof gaps:** no proof of floors; slice-face false; zero-gap slices block induction; no amortized potential
**Prior art:** entropy slice/chain-rule standard; internal Phase25
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/slices.log; .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_e_entropy/members/c7-e-w1/outputs/slice_study.json

## P25-SLICING-INDUCTION — VALID NEGATIVE/OBSTRUCTION + CORRECTION: naive slicing induction false at nonproducts; weighted X-slice inequality only empirical (w2 p2 weighted discrepancy flagged); no X-slice identity; B1 mixing negative; no amortized potential/proof; no counterexample to floors

**Pod:** Pod E w1-w5, Pod V + my audit  
**Claim:** All-n slicing/entropy-chain induction, weighted-slice/amortized potential claims, B1 mixing.

**Checks:**
- `identity`: Entropy chain H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1) residual≤6.66e−16; but suffix conditional given X,Y1 is ∝p_{y,z}W_{n-1}(x_suf,z) Y-row-weighted, not X-slice. No exact X-slice R_J decomposition. Weighted X-slice mean below parent tested: p2 .120482 vs .234697 Δ.114215; S62 .134870 vs .210745 Δ.075874 (window s.6); S65 .146831/.232442 Δ.085611; p* .167577/.252734 Δ.085157; H 0/.081251 Δ.081251; uniform n3 1.407199/2.110798 Δ.703599.
- `discrepancy`: w2 table p2 weighted slice .110084/surplus .124613 differs from w3/w4 authoritative .120482/.11421451; root E flags w2 discrepancy; w2 uses some different mass/slice convention; qualitative w2 no-counterexample stands; use w3/w4 p2 numbers. w2 S62/S65/p* base at u1 .173802/.193706/.225176 not window .210745/.232442/.252734.
- `false_induction`: Naive induction R_J(p)>=first-level term+Σw R_J(pa) FALSE at nonproducts: gaps H−.30002470 (first .38127591,weighted slice0),p2−.07300636 (first .18722102,weighted .12048187),S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; products/uniform gaps~1e−15. target residual nonzero p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645. Weighted-slice inequality R_J(p)>=Σw R_J(pa) alone held tested10 with positive surplus H .081251,p2 .114215,uniform .703599,p1 products .205,S62 u1 .067947,S65 .080540,p* .068997; NOT proved; gives no lower bound on weighted slice sum since slices can have RJ0. H×H surplus .08125121.
- `B1_B2`: At H linear B1 full−.03788423 while all slices B1=0 -> B1 mixing negative; B2 mixing +.047051>0; induction must use nonlinear B2/R_J not linear B1. H slice energy excess weighted .052 below .300 deficit; KKT global p not normalized slices.
- `potential`: No amortized potential/mixing theorem: need R_J(p)>=Σw R_J^mod(pa)+M(p)+c n or Y-prefix/conditional potential with drift≥c including q1/row-weighted suffix; handle zero-gap crystals and H×H/H^m block correction .081251 per H block arbitrary n not multiple3. No such inequality proved; no counterexample to R_J/R2/Rphi>0; no invalid support-E L; no Theta.

**Exact checks/outcomes:**
- entropy chain exact residual6.66e−16 but suffix law not X-slice; no exact X-slice identity
- naive induction gaps negative H−.300025,p2−.073006,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540; products~0
- weighted-slice inequality held tested but unproved; w2 p2 weighted .110084 vs authoritative .120482; H B1 mixing−.037884,B2+.047051; no amortized potential/proof/counterexample

**Verdict:** VALID NEGATIVE/OBSTRUCTION + CORRECTION: naive slicing induction false at nonproducts; weighted X-slice inequality only empirical (w2 p2 weighted discrepancy flagged); no X-slice identity; B1 mixing negative; no amortized potential/proof; no counterexample to floors
**Proof gaps:** no all-n induction; Y-row conditional not X-slice; zero-gap slices; no lower bound slice sum; w2 weighted p2 discrepancy; no potential theorem
**Prior art:** entropy chain-rule/slicing standard; internal Phase25
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_e_entropy/members/c7-e-w4/README.md; .../pod_e_entropy/members/c7-e-w2/README.md

## P25-P2-HIGHDEG-SOS — VALID NEGATIVE/NUMERIC + PENDING: no higher-degree/level1 SOS certificate; reported numerical infeasibility without Gram/dual; corrected arrays verified; sampled Hessian concavity evidence only; no global P2 proof/counterexample

**Pod:** Pod S w1/w2/w3/w4/w5 + Pod V + my audit  
**Claim:** P2 higher-degree Handelman d5/d6 and higher/lower SOS certificate, Hessian concavity, exact verification design.

**Checks:**
- `orbits`: P2 symmetry G2=F7²⋊(C2²⋊S2) order392. Orbit counts exact degree d [1,1,10,73,808,7639,67224] d0..6; cumulative cols d3 85,d4 893,d5 8532,d6 75756; raw monomials d5 2869685,d6 25827165; known ranks d3=12,d4=81; d5/d6 ranks uncomputed; w1 generated d5 orbit members npz9.76MB/meta only, NO Handelman d5/d6 LP solve/result.
- `SOS`: Corrected level1 quadratic-module SOS 50 blocks25×25,16250 vars,2925 constraints,391950 nnz: reported CLARABEL infeasible145.6s value Infinity,SCS infeasible25.3s value Infinity; NO Gram matrices/min-eigenvalues/identity residual/dual/Farkas gap saved; w2 independent SCS timed out no output. Not rigorous certificate/counterexample. w3 verified corrected w1/w4 arrays: A shape2925×16250 nnz391950 identical diff0; L coeff maxdiff2.06e−11, constants .95918106532324/.95918106532345, range[−59.69106562,65.94872601]; poly eval at10 random P2 points error vs direct L max1.79e−13, true const .9591810653234492. No candidate SOS/Handelman cert or dual exists.
- `concavity`: w3 Hessian B^T H_L(p)B negative definite at uniform[-36.73,-22.11],p2[-59.91,-5.94],p1²[-66.51,-4.17],w4[-63.23,-4.22] and100 random P2 vertices eig min−66.28004..max−3.76505,0/100 positive. Hessian of cubic affine in p; if negative semidefinite at all vertices then concavity -> min at vertex; but no exhaustive vertex list/Hessian PSD certificate -> evidence only. Corrected P2 sampled min .159996678354 at w4 support23 vertex; p2 .161684456312; positive.
- `field`: u1³−2u1²−u1+1=0 degree3 discriminant49 basis{1,u,u²},theta=7/(1+2u1); W/poly coeffs in Q(u1); ln(1/u1),lnC0* transcendental need rational intervals; no exact/rational/interval reconstruction; no feasible Gram; d5/d6 and higher module untested. No Q<0 counterexample; no P2 global proof/certificate. 

**Exact checks/outcomes:**
- d5 8532 cols/7639 orbits,d6 75756/67224; ranks unknown; no Handelman d5/d6 solve
- level1 SOS CLARABEL/SCS reported infeasible no Gram/dual/Farkas; w2 timed out; arrays verified A identical/poly error1.79e−13; no cert
- Hessian negative at104 sampled points/vertices evidence concavity only; no all-vertex/Hessian PSD cert/vertex enum; no exact/rational reconstruction; no proof/Q<0

**Verdict:** VALID NEGATIVE/NUMERIC + PENDING: no higher-degree/level1 SOS certificate; reported numerical infeasibility without Gram/dual; corrected arrays verified; sampled Hessian concavity evidence only; no global P2 proof/counterexample
**Proof gaps:** d5/d6 untested, no Gram/Farkas/PSD cert; vertex enum incomplete; exact/interval reconstruction absent; Hessian evidence finite sampled; no Q<0
**Prior art:** Handelman/SOS/PSD standard; Q(u1) field; internal Phase25
**Receipts:** .../pod_s_spectral/w4_degree_theory/README.md; .../pod_s_spectral/w3_alt_cert/README.md; .../phase24/PHASE24_SYNTHESIS.md

## P25-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B2/K2, c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested; H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242; B2 valid minH+.04705074; K2/TK only R2 not RJ. B1 positive P2 samples new min .1703205175864 LP_1; no B1≤0; p2 min sampled B2/RJ .2261146694/.2346965315. c_H=.027083737 stands; corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_cap.01915 retracted; Bellman roots≤1 at c_H H/HxH saturation; Rfull valid/not ordered R2. Q sampled min w4 support23 vertex .159996678354<p2 .161684483225; p2 not min Q but min sampled RJ/B2; corrected n2 polynomial identity errors≤1.55e−15.
- `podT`: No Pod T phase25; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive; B2 valid/K2 only R2; B1 new min .1703205 no negative; c_H stands/c_cap retracted; Q baseline vertex; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE24_SYNTHESIS.md

## P25-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Entropy chain rule, slicing/conditional face tests, amortized potentials, Handelman/SOS/PSD, algebraic field Q(u1), Hessian concavity standard; internal Phase25; no new external hit; no complete proof.
- `hygiene`: w2 p2 weighted slice .110084 vs w3/w4 authoritative .120482 (root E flags; w2 convention discrepancy; use authoritative); w2 S62/S65/p* base at u1 .173802/.193706/.225176 vs window .210745/.232442/.252734 caveat. Slice S62/S65/p* evaluated at u1 for face tests (max residual .206/.183/.237); not window face. H all slices nonface crystals; no negative slice RJ. Naive induction gaps negative nonproducts; weighted-slice inequality empirical only. Pod S d5/d6 ranks unknown/no solve; w1 d5 only orbit member npz9.76MB/meta; no Handelman d5 result. Corrected level1 SOS reported CLARABEL/SCS infeasible no Gram/dual/Farkas saved; w2 independent SCS timed out; w5 early audit pass false pending; not certificate. w3 Hessian negative sampled104 but no all-vertex proof; no exact interval reconstruction. Binary/npz: deg5_orbits_members.npz9.76MB, Phase24 SOS npys etc flagged; no npy from me. Root E18:43:26 present; root S absent poll; Pod S w5 early audit; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; w2 weighted p2 discrepancy; u1 vs window caveat; SOS numerical infeasible no Gram; d5 pending; binary npz; no Pod T
- no complete proof/certificate/counterexample; root E present S absent poll

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase25.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Slice-face claim FALSE at tight/nonproduct points: H n3 all7 first and last slices nonface uniform affine-line crystals size7 mass1/7 energy1/7=.142857 vs theta^-2=.090852 residual .05200517, q diagonal all C_i=1,E[a]=0,slice R_J=R2=R_phi=0; p2 n2 all7 nonface supports2-4 energies .448-.680 vs theta^-1 .301417, slice R_J [.185725,0,.041478,.041478,0,.185725,.399924] two zero-gap; S62/S65/p*/Hdef/S20 nonface; H\u00d7H first slices line\u2297H nonface energy .003912 vs theta^-5 .002488 RJ=R2=.08125121; H^m slice (m\u22121)*.08125121 deficit constant2c_H=.054167; only products/uniform first slices face (p1xp2 last7 nonface). Entropy chain exact residual\u22646.66e\u221216 but suffix conditional given X,Y1 is Y-row-weighted, not X-slice; no X-slice decomposition. Weighted X-slice mean below parent: p2 .120482 vs.234697 \u0394.114215; S62 .134870 vs.210745 \u0394.075874; S65 .146831/.232442 \u0394.085611;p* .167577/.252734 \u0394.085157;H 0/.081251 \u0394.081251;uniform n3 .703599. w2 p2 weighted .110084 differs w3/w4 authoritative .120482; w2 S62/S65/p* at u1 .173802/.193706/.225176 caveat. Naive slicing induction R_J>=first+\u03a3wRJ(pa) FALSE at nonproducts: gaps H\u2212.30002470,p2\u2212.07300636,S62\u2212.10405138,S65\u2212.10381254,p*\u2212.03270733,Hdef\u2212.30820764,S20\u2212.05254044; products~1e\u221215; target residuals H.300025,p2.035827,S62.076366,S65.073607,p*.020202,Hdef.308208,S20.020645. Weighted-slice inequality alone held tested10 with positive surplus H.081251,uniform.703599,p1 products.205,H\u00d7H.081251 but NOT proved; gives no lower bound slice sum. H B1 mixing\u2212.037884 while slices B1=0; B2 mixing+.047051 -> must use nonlinear B2/RJ not B1. No amortized potential: need R_J>=\u03a3wRJ^mod+M+cn or Y-prefix drift with row-weighted suffix controlling zero-gap crystals/energy excess; H slice energy excess .052 weighted below .300 deficit; no proof/counterexample. P2 higher degree: orbits exact d0..6[1,1,10,73,808,7639,67224], cumulative85,893,8532,75756; d5/d6 ranks unknown/no Handelman d5 solve (only d5 orbit npz9.76MB/meta); corrected level1 SOS CLARABEL infeasible145.6s/SCS25.3s reported no Gram/min-eig/identity/dual/Farkas, w2 independent SCS timed out; w3 verified A identical diff0,L maxdiff2.06e\u221211,poly error1.79e\u221213; no SOS certificate. Hessian negative definite at104 sampled vertices/points (min\u221266.28,max\u22123.765,0 positive) evidence concavity only; no all-vertex/Hessian PSD proof/vertex enum/exact interval reconstruction; no Q<0. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T; root E present root S absent poll. No complete proof.",
 "key_findings": [
  "slice-face FALSE H all line crystals RJ0 energy.142857 vs.090852;p2 all7 nonface supports2-4;H\u00d7H line\u2297H nonface; only products/uniform first face",
  "entropy chain exact but suffix Y-row-weighted not X-slice; weighted X-slice below parent; no exact X-slice identity",
  "naive induction gaps negative H\u2212.300025,p2\u2212.073006,S62\u2212.104051,S65\u2212.103813,p*\u2212.032707,Hdef\u2212.308208,S20\u2212.052540; products~0; weighted-slice inequality empirical only; w2 p2 weighted .110084 vs authoritative .120482",
  "H B1 mixing\u2212.037884,B2+.047051 -> nonlinear; no amortized potential/proof/counterexample",
  "P2 d5/d6 cols8532/75756 ranks unknown no solve; level1 SOS CLARABEL/SCS numeric infeasible no Gram/dual; arrays verified; Hessian negative104 sampled evidence only; no cert/Q<0",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase25.txt"
 ]
}
```
