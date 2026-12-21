# c7-v-w5 Phase-22 submission — B2 moment bound positive; K2 variance only R2; wider search no negative; Q structured positive; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase22 moment route: z=1−EC; B1=Σz−target fails H−.03788423,HxH−.0757679; B2=Σ(z+z²/2)−target valid ≤R_J and positive all tested min H n3 +.0470507426 (z .41215282,z²/2 .084935; H×H .094101; B2>0 all rows); no negative R_J/B2. K2=B2+½ΣVar≤R2 but NOT ≤R_J: p2 K2.26564849>RJ.23469653,S62 .25064383>.21074461,p* .30160893>.25273391; Pod V w4 audit K2>RJ count9/15; at H Var0,K2=B2 so variance cannot rescue worst point; B_K/TK raw moments only R2. No uniform proof B2/RJ≥cn; pointwise z+z²/2≥p ln1/s+c fails p>p*≈.75187/deterministic p=1; KKT/support/energy no relation to EC; missing global compensation/potential bound. Wider RJ search449 points min H.0812512111 any_RJ≤0 False below_H False; w1 n2 17 starts best p2.23469653 (n2 s.6 grid min .19217031>H), n3 1200 mixes/200 dirs minH, products positive. Q_C0* known min H/p_outer .002224761133; w1 134 LP vertices minH L.00222473747,100 mixes minH,60 rays min.002429727 t1e−4; SLSQP20 minL−7.09e31 from infeasible/diverged ignored; negative_found False; feasible best H_eps.00222473744 with p_min−1.1e−13 tolerance. w3 scan8 hyperplanes/56 cosets minH;40 random LP125 minQ.40565263;5 reweighted min.38059512;200 low mixes min.05629744>H. w2 line quotient19608 lines29 orbits8 allowed patterns all positive: p_outer(0,2,2,2).002224811 ties H,next(0,1,2,3).017458537,(0,1,3,2).037324736,(1,1,2,2).043340982,(0,1,1,4).087658387,(1,1,1,3).118173304,(2,1,1,2).174523201,(3,1,1,1).455370065; K-second mixes positive t.1 .174166,t.5 .131528. H×H↔p_outer interior uncomputed. No Q<0/separating direction; H first-order tangent min+2.5146266578 only; no full Hessian/global B&B/SOS. Phase21 full586 Handelman Farkas numerical: error bounds eps_q≈1.13e−5,eps_A≈1.09e−11,||y||1≈108 comparable margins; signs not rigorously preserved; not exact certificate. c_H stands; mixture corrected .40320162>c_H, c_cap retracted; four entropy bounds positive; Rfull valid/not ordered R2. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T; root docs absent poll. No complete proof.


## P22-MOMENT-BOUNDS — VALID LOWER BOUNDS/DIAGNOSTICS: B2≤RJ positive all tested; K2/TK only R2 not RJ; B1 fails; no uniform proof/counterexample

**Pod:** Pod E w1/w3/w4/w5 + Pod V w4 + my audit  
**Claim:** Moment/variance lower bounds B1,B2,K2,TK for R_J and claimed variance rescue.

**Checks:**
- `validity`: z_i=1−E C_i∈[0,2/3]; −ln(EC)=−ln(1−z)≥z+z²/2 ⇒ B1=Σz−target≤B2=Σ(z+z²/2)−target≤R_J≤R2≤H−L: B1,B2 valid R_J bounds. Higher z-only BK valid. K2=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target valid ≤R2 but NOT ≤R_J; p2 K2 .26564849>R_J .23469653,S62 .25064383>.21074461,p* .30160893>.25273391; Pod V w4 audit K2>R_J count9; w1/w4 independent agreement. At H Var0,K2=B2; variance cannot rescue worst point.
- `values`: B1: H u1−.03788423,HxH−.0757679 (fail),Hdef+.0045282; p1 .15240222;p2 .181092;p1³.457207;uniform n3 .981709;S62 .168173;S65.183900;p*.219403;S20.163242. B2: H+.0470507426,HxH+.094101,Hdef+.113497,p1+.194528,p2+.226115,p1².389057,p1³.583585,p1xp2.420643,S62.204982,S65.225526,p*.249405,S20.189770,uniform n1.530125,n2 1.060249,n3 1.590374,p1⁴.778114,p2².452229,S20².379541,p1⁶1.167171. All B2 positive tested; min H+.04705074; R_J min H+.0812512111; no negative B2/RJ/K2 found.
- `proof_status`: No uniform proof B2≥cn or RJ≥cn. Pointwise z+z²/2≥p ln1/s+c fails for p>p*≈.75187 and at deterministic adjacent p=1 z=0 negative energy margin; H levels1,2 each −.150012 target; KKT/support/energy do not relate E C_i to energy; z-only means B_K; variance only strengthens R2; exact missing global compensation/potential inequality; prefix sums positive empirical only.

**Exact checks/outcomes:**
- B2 valid lower bound RJ positive all tested minH+.04705074; B1 fails H−.037884; H quadratic term+.084935 is z²/2 not variance
- K2/TK valid R2 only; K2>RJ 9/15 e.g. p2 .265648>.234697; variance cannot rescue RJ/H Var0
- no negative; no uniform proof/missing global KKT/potential

**Verdict:** VALID LOWER BOUNDS/DIAGNOSTICS: B2≤RJ positive all tested; K2/TK only R2 not RJ; B1 fails; no uniform proof/counterexample
**Proof gaps:** no global KKT/moment/potential proof B2/RJ≥cn; pointwise fails; prefix empirical; H boundary
**Prior art:** Moment Taylor/Jensen expansion standard; internal
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_e_entropy/members/c7-e-w3/outputs/01_run.log; .../pod_e_entropy/members/c7-e-w4/outputs/collision_moments.log; .../pod_v_verify/c7-v-w4/outputs/audit_moment_ordering.out

## P22-RJ-WIDER-SEARCH — VALID NUMERIC/NEGATIVE: no R_J≤0 or below-H found; H sampled min .0812512111; uniform positivity OPEN

**Pod:** Pod E w1/w2/w4 + my audit  
**Claim:** Wider R_J optimization/search for negative or below-H values.

**Checks:**
- `results`: Pod E w2 449 points min R_J H n3 .08125121108865274, any_RJ_le0 False, below_H False/below_H_points []; n2 s.6 min .19217031, n3 min H, products HxH .16250242 etc; no negative/below-H. Pod E w1 n2 17 starts best p2 .23469653145681; n3 1200 mixtures/200 directions min H .0812512111; products p1⁴.81999961,p2².46939306,S20².38677742,p1²xp2.64469634,HxH.16250242,H³.24375363,p1⁵1.02499952,p1⁶1.22999942,p2³.70408959,H⊗p1.28625111,H⊗p2.31594774 all positive. Pod E w4 16 rows all positive B2 etc; no negative. Search non-exhaustive finite samples/multistart; H remains sampled min; no proof uniform.
- `scope`: No R_J≤0/below-H found; no global proof or certified counterexample; H boundary deterministic rows; P6 nonproduct not full RJ scan (Cfull/Rfull separate); no TRMI.

**Exact checks/outcomes:**
- 449 points w2 any≤0 false/belowH false minH; w1 multistart1200 mixes/200 dirs minH; products positive
- no negative/belowH; finite/non-exhaustive; no global proof

**Verdict:** VALID NUMERIC/NEGATIVE: no R_J≤0 or below-H found; H sampled min .0812512111; uniform positivity OPEN
**Proof gaps:** finite sample non-exhaustive; no global KKT/moment proof; H boundary; no certified counterexample
**Prior art:** moment/variance search internal; standard numerical optimization
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_wider_rj_search.json; .../pod_e_entropy/members/c7-e-w1/outputs/wider_rj_search.json

## P22-QSTRUCTURED — VALID NUMERIC/PARTIAL/NEGATIVE: no Q<0 or below-H Q found; structured hyperplanes/mixes positive; H/p_outer sampled min; global proof OPEN

**Pod:** Pod S w1/w2/w3/w4/w5 + my audit  
**Claim:** Q_C0* structured hyperplanes, multistart, extreme faces, mixtures counterexample search.

**Checks:**
- `search`: Q known values positive: H/p_outer min .002224761133,HxH .150591718695,uniform3 .85671836349,p1 .01335021476,p2 .16168448322,p1³ .60757069135,p1xp2 .46326921080. Pod S w1 P3 multistart134 LP vertices min L .00222473747 at H,max .55690583;100 mixtures min H;60 H-ray scans min .002429727 at t1e−4; SLSQP20 uniform .85671841,H_eps .0022247374 within1e−13 ofH,min_L−7.09e31 from infeasible/diverged run ignored; negative_found False; best feasible H_eps.001 .00222473744,minp−1.1e−13 tolerance. w3 scan8 hyperplanes,56 cosets minQ .00222476113; n6 products .15059172;40 random LP support125 minQ .40565263;5 reweighted min.38059512;200 low-point mixtures min.05629744>H; no Q<0/no belowH. w2 hyperplane line classification19608 lines,29 signed-perm orbits,8 allowed patterns all positive: p_outer(0,2,2,2).002224811 tiesH,next(0,1,2,3).017458537,(0,1,3,2).037324736,(1,1,2,2).043340982,(0,1,1,4).087658387,(1,1,1,3).118173304,(2,1,1,2).174523201,(3,1,1,1)product.455370065; all Cfull>0,Rfull>2.1,Z12.60356134; K-second mixtures with HxH t.1 L.17416632,Rfull.25605286,RJ.39961421;t.5 L.13152842,Rfull1.13613333,RJ1.43415767 positive. H×H↔p_outer interior uncomputed; endpoints positive.
- `certificate_status`: No Q<0/separating direction found; H first-order tangent min+2.5146266578 only; no full Hessian/global B&B/SOS proof. Phase21 full586 Handelman sample Farkas numerical only: Phase21 synthesis error bounds ε_q≈1.13e−5,ε_A≈1.09e−11,||y||1≈108 comparable to margins; rigorous signs not preserved; not exact certificate. No exact rational/PSD/SOS/global dual gap.
- `scope`: No counterexample Q<0; no global proof Q_C0*≥0; H/p_outer sampled min; structured hyperplane/mixture evidence finite; c_H stands; no Theta.

**Exact checks/outcomes:**
- Q known positive min H/p_outer .002224761; 8 hyperplane patterns positive p_outer tie; 134 verts/100 mixes/60 rays/20 SLSQP no negative; diverged SLSQP artifact ignored
- H×H↔p_outer interior uncomputed; no global Hessian/B&B/SOS; Phase21 Farkas non-rigorous float errors comparable margins
- no Q<0; no proof

**Verdict:** VALID NUMERIC/PARTIAL/NEGATIVE: no Q<0 or below-H Q found; structured hyperplanes/mixes positive; H/p_outer sampled min; global proof OPEN
**Proof gaps:** no global proof/SOS/exact certificate; H×H↔p_outer interior uncomputed; diverged SLSQP artifact; Farkas not rigorous; no counterexample
**Prior art:** Q tangent/Handelman internal; Phase22 Pod S
**Receipts:** .../pod_s_spectral/w1_p3_multistart/outputs/01_multistart_p3.json; .../pod_s_spectral/w2_p6_search/outputs/01_hyperplane_K_orbits.json; .../pod_s_spectral/w3_extreme_faces/outputs/01_phase22_scan.json; .../pod_s_spectral/w4_theory_structured/outputs/01_hyperplane_lines.json

## P22-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four bounds and c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested; H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242. Correct mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_cap.01915 retracted; H/HxH Bellman roots saturate1; Rfull valid/not ordered vs R2; normalized Phase18 example valid, raw4.439 invalid.
- `podT`: No Pod T phase22; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive; c_H stands/c_cap retracted; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE20_SYNTHESIS.md

## P22-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Moment expansion −ln(1−z)≥z+z²/2, Jensen/variance, KKT, LP/multistart, Handelman/Farkas standard; no new external prior hit; no complete proof.
- `hygiene`: Phase21 Farkas qualification: Phase21 synthesis gives float error bounds ε_q≈1.13e−5,ε_A≈1.09e−11,||y||1≈108 comparable to margins; my Phase21 word 'robust' should be read numerical only; signs not rigorously preserved, no exact certificate. Pod S w1 SLSQP min_L=-7.09e31 from infeasible/diverged run ignored; negative_found False; feasible H_eps p_min−1.1e−13 tolerance. K2/TK not RJ lower bounds; Pod V w4 audit9 K2>RJ rows. H×H↔p_outer interior uncomputed. Binary npy best_p.npy/previous slsqp_best.npy/handel586 npy flagged; no npy from me. Root docs absent at poll; Pod E/S/V dirs present. No pycache from me. w2 min by n2 grid .19217031 below p2 .23469653 but above H .08125121; do not misquote as below-H.
- `corrections`: B2 valid RJ; K2 variance only R2; SLSQP divergent negative invalid; Farkas Phase21 non-rigorous; no complete Theta proof.

**Exact checks/outcomes:**
- prior standard/internal; Farkas error margins not rigorous; SLSQP divergent artifact; K2 correction
- w2 n2 grid .19217>H not below-H; binary npy/hygiene; roots absent poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase22.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase22 moment route: z=1\u2212EC; B1=\u03a3z\u2212target fails H\u2212.03788423,HxH\u2212.0757679; B2=\u03a3(z+z\u00b2/2)\u2212target valid \u2264R_J and positive all tested min H n3 +.0470507426 (z .41215282,z\u00b2/2 .084935; H\u00d7H .094101; B2>0 all rows); no negative R_J/B2. K2=B2+\u00bd\u03a3Var\u2264R2 but NOT \u2264R_J: p2 K2.26564849>RJ.23469653,S62 .25064383>.21074461,p* .30160893>.25273391; Pod V w4 audit K2>RJ count9/15; at H Var0,K2=B2 so variance cannot rescue worst point; B_K/TK raw moments only R2. No uniform proof B2/RJ\u2265cn; pointwise z+z\u00b2/2\u2265p ln1/s+c fails p>p*\u2248.75187/deterministic p=1; KKT/support/energy no relation to EC; missing global compensation/potential bound. Wider RJ search449 points min H.0812512111 any_RJ\u22640 False below_H False; w1 n2 17 starts best p2.23469653 (n2 s.6 grid min .19217031>H), n3 1200 mixes/200 dirs minH, products positive. Q_C0* known min H/p_outer .002224761133; w1 134 LP vertices minH L.00222473747,100 mixes minH,60 rays min.002429727 t1e\u22124; SLSQP20 minL\u22127.09e31 from infeasible/diverged ignored; negative_found False; feasible best H_eps.00222473744 with p_min\u22121.1e\u221213 tolerance. w3 scan8 hyperplanes/56 cosets minH;40 random LP125 minQ.40565263;5 reweighted min.38059512;200 low mixes min.05629744>H. w2 line quotient19608 lines29 orbits8 allowed patterns all positive: p_outer(0,2,2,2).002224811 ties H,next(0,1,2,3).017458537,(0,1,3,2).037324736,(1,1,2,2).043340982,(0,1,1,4).087658387,(1,1,1,3).118173304,(2,1,1,2).174523201,(3,1,1,1).455370065; K-second mixes positive t.1 .174166,t.5 .131528. H\u00d7H\u2194p_outer interior uncomputed. No Q<0/separating direction; H first-order tangent min+2.5146266578 only; no full Hessian/global B&B/SOS. Phase21 full586 Handelman Farkas numerical: error bounds eps_q\u22481.13e\u22125,eps_A\u22481.09e\u221211,||y||1\u2248108 comparable margins; signs not rigorously preserved; not exact certificate. c_H stands; mixture corrected .40320162>c_H, c_cap retracted; four entropy bounds positive; Rfull valid/not ordered R2. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T; root docs absent poll. No complete proof.",
 "key_findings": [
  "B2 valid\u2264RJ positive all tested min H+.04705074; B1 fails H\u2212.037884; no negative RJ/B2",
  "K2=B2+half Var\u2264R2 only not RJ (K2>RJ 9 rows; p2 .265648>.234697); H Var0 variance cannot rescue",
  "wider RJ449 points minH any\u22640 false/belowH false; P3 multistart/SLSQP no Q<0, divergent -7e31 artifact ignored; H/p_outer min Q.002224761;8 hyperplane patterns positive",
  "H\u00d7H\u2194p_outer interior uncomputed; no global proof/Hessian/SOS; Phase21 Farkas non-rigorous error margins",
  "c_H stands; mixture corrected; four bounds positive; alphaC74 only[108,112] never108 upper; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase22.txt"
 ]
}
```
