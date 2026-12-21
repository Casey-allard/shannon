# c7-v-w5 Phase-19 submission — Bellman V=1 REFUTED pointwise; A/B operators; canonical potentials circular; tangent Q no SOS; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase19 Bellman wildcard unspecified V/rho; conventions recorded. V=1 pointwise uniform contraction REFUTED: p1³ at positive-prob root x=(5,5,5), prob p1[5]^3=.02738429342=theta^-3, C_i=1 each, M_A=M_B=1>rho³=.6096728947 ratio1.640223; also p1⁴/p1^6 ratio1.640224, p1xp2 1.358701,S62 1.403641,S65orig1.418697,p*1.322986,p2²1.327009,S20²1.302272; H/H×H ratio1 all windows; Hdef.918173. w3 README 'V=1 root works all n3' only average E[Z]/rho³=.5864 at p1³; pointwise false. Two operators: A C_j multipliers iterate to E_q[Z]/Rrep, NOT C_full; B path probabilities q_j(Y_j) iterate to C_full/Rfull; conflation invalid; must use B for Rfull. Canonical W_A=E[remaining C product], W_B=Csuf harmonic eigenvalue1; scaled V=W/rho^{n-i} gives T V=rho³V exact; normalized supersolution root<=1 equivalent to target; Bellman LP/SOS not independent. No explicit admissible V/rho strict proof; no cycle/negative R; V=1 obstruction only refutes V=1. Polynomial tangent Q_C0 correct m²(1−lnC0−Cfull/C0−target)=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/s)Σp_xp_yW a; assigned formula extra m²/missing m flagged. No fixed C0 works all known: H interval[.402908845676,.905589637962], uniform6 Cfull=.0022876848 needs near .00229; at C0=C_H=.5878471828 Q/m² H×H+.04336698,uniform6−.33122173,p_outer−.35716487; at Cstar=.6542492418(midpoint not maximin) H×H−.00399170,uniform6−.43784812,p_outer−.46115820; w4 maximin five known C0*=.4048817487 min+.00222473747. w2 P3-only best C0=.588 min LB .08125117731 H; p1³ corrected .5095319693. NO SOS/moment SDP certificate: no PSD/dual gap; degree4 Gram59,340 monomials, simplex positivity essential; no global P3 proof; even P3 doesn't cover nonproduct P6. No R_full<=0/Rrep<=0/R2<=0/Rphi<=0; no Bellman/polynomial/SOS proof. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T; root docs absent at poll. FIXED-C0 CORRECTION: C0*=~.40488175 gives Q>=0 at all known benchmarks INCLUDING uniform6: my check uniform6 (C.0022876848,target1.8586183573) Q/m²=+.03989162; H+.00222474,p_outer+.00222481,H×H+.15059173,uniform3+.85671841,p1³+.60757070. So known points do NOT refute fixed-C0 tangent; only C_H/midpoint fail uniform6/p_outer. Obstruction is no all-P_n proof/SOS/global cubic, not known benchmark failure. w1 'no fixed C0 works all known' must be read as C_H/Cstar; C0* covers known set.


## P19-BELLMAN — REFUTED/OVERCLAIM for V=1 uniform pointwise Bellman contraction; canonical potentials trivial/harmonic, Bellman LP circular/equivalent to target; no valid uniform contraction proof; no counterexample to R

**Pod:** Pod E w1-w5 (root absent poll) + my audit of w3/PTC/w4  
**Claim:** Wildcard three-coordinate Bellman contraction E[C_{i+1}C_{i+2}C_{i+3}V(next)|prefix]<=rho^3 V(prefix) uniform, seek rho,V or positive-probability cycle/path violating R_full.

**Checks:**
- `operators`: A uses C_j collisions: T_A iterates bound E_q[prod C_j]=E[Z], hence R_rep, NOT C_full. B uses path probabilities q_j(Y_j): product over n=K_x(Y); iterating at root gives C_full and R_full. Brief writing C_j only while targeting R_full conflates A/B; w3 formalizes. For R_full must use B. A/B coincide at n=3 on H/uniform/p1^k/H×H? root A=EEZ vs B=Cfull differ at p2,p1xp2,S62,S65,p*,S20.
- `V1_refuted`: V=1 pointwise contraction fails at positive-probability prefixes. p1 n1 per-x C: x0,x3 C=.68233279; x1,x2 C=.36466559; x5 C=1 (p=.3014166); rho^3(p1)=e^{-3Λln1/s-3c}=.609672894707. At p1³ root prefix x=(5,5,5), probability p1[5]^3=.02738429342=theta^-3, each C_i=1 ⇒ M_A=M_B=1>rho^3 ratio1.640223; PTC p1^3 count_gt1=7 weight.159147 max1.640223; w4 p1³ n3 i=1 ratio1.640224 count7 prob.1591. Also p1xp2 1.358701,S62 1.403641,S65orig 1.418697,p* 1.322986,p1⁴ 1.640224 (i=1,2),p2²1.327009,S20²1.302272,p1^6 1.640224; p1 n1 ratio1.640223. H u1 M_A=M_B=.58784718=rho^3 ratio1 all x; H×H any three-window product=.58784718 ratio1; uniform .131395,Hdef .918173. w3 README's 'V=1 root works at all n3 candidates' is only averaged E[Z]/rho³=.586 at p1³; pointwise root state includes x so false; flag. V=1 uniform REFUTED.
- `potentials`: Canonical W_A(pi)=E[prod_{j>i}C_j|pi]: T_A W_A=W_A eigenvalue1. Csuf/W_B(pi)=E[prod_{j>i}q_j(Y_j)|pi]: T_B W_B=W_B. Scaling V=W/rho^{n-i} gives T V=rho³ V exactly for every rho; roots E[Z]/rho^n or C_full/rho^n. General nonnegative V with TV<=rho³V all reachable prefixes, terminal>=1, root<=1 exists iff desired E[Z]<=rho^n or C_full<=rho^n; Bellman LP/SOS with arbitrary V is equivalent to target, not independent shortcut. No small explicit V strict/root<=1 found.
- `scope`: V=1 path obstruction refutes only V=1, not R_rep/R_full (root averaged positive; E[Z] p1³ .35751384, Cfull same; positive probability path decays). No R_full<=0/Rrep<=0/R2<=0/Rphi<=0; no uniform contraction/potential proof or counterexample. No cycle in prefix DAG; H boundary deterministic rows; no unconditional Theta.

**Exact checks/outcomes:**
- V=1 pointwise fails p1³ x=(5,5,5) prob.027384 M=1>rho³.609673 ratio1.640223; also p1⁴/6,p1xp2,S62,S65,p*,p2²; H/H×H ratio1
- A bounds E[Z]/R_rep; B bounds C_full/R_full; conflating invalid; canonical W_A/W_B harmonic eigenvalue1/scaled exact; normalized supersolution equivalent to target
- no explicit strict V/root<=1 proof; no cycle/negative R; no Theta claim

**Verdict:** REFUTED/OVERCLAIM for V=1 uniform pointwise Bellman contraction; canonical potentials trivial/harmonic, Bellman LP circular/equivalent to target; no valid uniform contraction proof; no counterexample to R
**Proof gaps:** no admissible explicit potential V/rho with strict contraction root<=1; arbitrary Bellman LP/SOS equivalent; A-vs-B conflation must be fixed; no all-n proof
**Prior art:** Bellman/tower/Markov standard; wildcard unspecified V/rho; Pod E w3 formalization
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase19_report.txt; .../pod_e_entropy/members/c7-e-w4/outputs/prefix_multipliers.log

## P19-POLY-SOS — VALID PARTIAL/NEGATIVE: tangent cubic correct; C0*=~.40488 makes all known benchmarks incl uniform6 positive, so known points don't refute fixed-C0 tangent; but NO all-P_n proof/SOS/moment certificate obtained; global gap remains

**Pod:** Pod S w1/w2/w3/w4/w5 + my audit  
**Claim:** Polynomial/SOS certificate claims: tangent cubic Q_C0, fixed C0, SOS/moment SDP global proof of R_full>=0.

**Checks:**
- `normalization`: Correct tangent: -lnC>=-lnC0+1-C/C0; L_C0=1-lnC0-C_full/C0-target; Q_C0=m²L_C0=m²(1-lnC0)-(1/C0)Σp_xp_y²W²-m ln(1/s)Σp_xp_yW a, m=theta^-3=.02738429342,m²=.000749899526. Assigned formula m²(1-lnC0)-(m²/C0)Σ-ln(1/s)Σa differs (extra m² collision, missing m energy); w4/w1 flag; w2 code normalized tangent_LB correct, README Q formula typo/misnormalized.
- `fixedC0_obstruction`: H interval Q>=0 C0∈[.402908845676,.905589637962]. C0=C_H=.5878471828: H×H+.04336698, uniform6-.33122173, p_outer-.35716487. Cstar=.6542492418 midpoint H interval: H×H-.00399170,uniform6-.43784812,p_outer-.46115820. BUT w4 maximin C0*=.4048817487 over five benchmarks: H+.00222474,p_outer+.00222481,uniform3+.85671841,p1³+.60757070,H×H+.15059173; additionally my check uniform6 C=.0022876848,target1.8586183573 gives Q/m²=1−lnC0−C/C0−target=+.03989162>0. So C0* makes ALL SIX known benchmarks (H,uniform3,p1³,H×H,p_outer,uniform6) positive; known points do NOT refute fixed-C0 tangent. H lower .402908845676 and p_outer upper .405824366305 bound intersection. p1³ corrected .5095319693 at C_H (at C0* .60757070). w1 Cstar arbitrary midpoint not maximin. w2 P3-only grid best .588 minLB .08125117731 H; 30 random P3 vertices/mixtures positive. No known-point obstruction; global all-P_n cubic inequality absent.
- `SOS_status`: No SOS/moment SDP certificate obtained: no explicit PSD matrices, no SDP objective/dual gap/rational PSD certificate. Q cubic nonhomogeneous; degree4 Gram after multiplying by sum p has59,340 monomials before affine elimination; p_x>=0 essential; 218-dim P3; symmetry reduction not built. No global P3 proof; even P3 proof extends only tensor products, not nonproduct P6. No counterexample to R_full/no polynomial proof; fixed-C0 tangent route insufficient for all n. No Theta claim.

**Exact checks/outcomes:**
- correct tangent Q normalization; w4/w1 flag task formula; w2 code matches
- C_H/midpoint fail uniform6/p_outer, but C0*=.40488175 makes H,p_outer,uniform6,H×H,uniform3,p1³ all positive (uniform6+.03989162,H/p_outer+.0022247); known points do NOT refute fixed-C0 tangent
- no SOS/PSD/dual certificate; no global proof; Cstar midpoint corrected; p1³ corrected

**Verdict:** VALID PARTIAL/NEGATIVE: tangent cubic correct; C0*=~.40488 makes all known benchmarks incl uniform6 positive, so known points don't refute fixed-C0 tangent; but NO all-P_n proof/SOS/moment certificate obtained; global gap remains
**Proof gaps:** SOS SDP not run/size obstruction; p_x>=0 multipliers; nonproduct P6 not covered; P3 global proof absent; fixed C0* only finite known benchmark maximin, not all-P_n theorem; no counterexample to R_full
**Prior art:** -ln tangent/SOS classical; p_x simplex positivity; internal cubic Q
**Receipts:** .../pod_s_spectral/w1_cubic_reduction/outputs/summary.json; .../pod_s_spectral/w2_sos_moment/README.md; .../pod_s_spectral/w4_tangent_theory/outputs/01_C0_tangent.json

## P19-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged. R_full valid lower bound; R_full vs R2 not ordered in general; Phase18 normalized nonordering example R_full1.01614>R2.93996 valid; raw unnormalized witness4.439 invalid.
- `podT`: No Pod T phase19 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- R_full/R2 nonordering normalized example; raw4.439 invalid; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/R_full
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE18_SYNTHESIS.md

## P19-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Bellman/tower/Markov, Jensen/Renyi bounds, -ln tangent and SOS/moment relaxations standard; no external prior hit; Bellman V/rho unspecified in wildcard; conventions recorded.
- `hygiene`: Pod E w3 README overstates 'V=1 root works at all n3 candidates': its root ratio p1³ .5864 is averaged over x; pointwise prefix x=(5,5,5) positive prob .027384 has M=1>rho³ .609673 ratio1.640223 (w4/PTC/w2 confirm); cite pointwise failure. A-vs-B operator conflation: C_j multipliers bound E Z/Rrep not C_full/Rfull; B path probabilities needed. Canonical potentials W_A/W_B harmonic eigenvalue1/scaled exact; Bellman LP/SOS equivalent target. Pod S w2 README Q normalization typo/mismatch; script correct; w4/w1 flag assigned formula extra m²/missing m. w1 Cstar .654249 midpoint arbitrary not maximin; p1³ correction .509532 vs earlier uniform error. w5 audit PASS; w4 five-known maximin .404882; fixed C0 fails uniform6/p_outer. No SOS certificate; no Bellman proof/cycle negative; no R<=0. Pod E/S/V dirs; no Pod T; root docs absent at poll; w4 initial script syntax error fixed; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; V=1 pointwise p1³ failure vs w3 averaged claim; A/B conflation; potential circularity
- Q normalization/w2 README, Cstar midpoint/p1³ corrected; no SOS; fixed C0 obstructions
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase19.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase19 Bellman wildcard unspecified V/rho; conventions recorded. V=1 pointwise uniform contraction REFUTED: p1\u00b3 at positive-prob root x=(5,5,5), prob p1[5]^3=.02738429342=theta^-3, C_i=1 each, M_A=M_B=1>rho\u00b3=.6096728947 ratio1.640223; also p1\u2074/p1^6 ratio1.640224, p1xp2 1.358701,S62 1.403641,S65orig1.418697,p*1.322986,p2\u00b21.327009,S20\u00b21.302272; H/H\u00d7H ratio1 all windows; Hdef.918173. w3 README 'V=1 root works all n3' only average E[Z]/rho\u00b3=.5864 at p1\u00b3; pointwise false. Two operators: A C_j multipliers iterate to E_q[Z]/Rrep, NOT C_full; B path probabilities q_j(Y_j) iterate to C_full/Rfull; conflation invalid; must use B for Rfull. Canonical W_A=E[remaining C product], W_B=Csuf harmonic eigenvalue1; scaled V=W/rho^{n-i} gives T V=rho\u00b3V exact; normalized supersolution root<=1 equivalent to target; Bellman LP/SOS not independent. No explicit admissible V/rho strict proof; no cycle/negative R; V=1 obstruction only refutes V=1. Polynomial tangent Q_C0 correct m\u00b2(1\u2212lnC0\u2212Cfull/C0\u2212target)=m\u00b2(1\u2212lnC0)\u2212(1/C0)\u03a3p_xp_y\u00b2W\u00b2\u2212m ln(1/s)\u03a3p_xp_yW a; assigned formula extra m\u00b2/missing m flagged. No fixed C0 works all known: H interval[.402908845676,.905589637962], uniform6 Cfull=.0022876848 needs near .00229; at C0=C_H=.5878471828 Q/m\u00b2 H\u00d7H+.04336698,uniform6\u2212.33122173,p_outer\u2212.35716487; at Cstar=.6542492418(midpoint not maximin) H\u00d7H\u2212.00399170,uniform6\u2212.43784812,p_outer\u2212.46115820; w4 maximin five known C0*=.4048817487 min+.00222473747. w2 P3-only best C0=.588 min LB .08125117731 H; p1\u00b3 corrected .5095319693. NO SOS/moment SDP certificate: no PSD/dual gap; degree4 Gram59,340 monomials, simplex positivity essential; no global P3 proof; even P3 doesn't cover nonproduct P6. No R_full<=0/Rrep<=0/R2<=0/Rphi<=0; no Bellman/polynomial/SOS proof. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T; root docs absent at poll. FIXED-C0 CORRECTION: C0*=~.40488175 gives Q>=0 at all known benchmarks INCLUDING uniform6: my check uniform6 (C.0022876848,target1.8586183573) Q/m\u00b2=+.03989162; H+.00222474,p_outer+.00222481,H\u00d7H+.15059173,uniform3+.85671841,p1\u00b3+.60757070. So known points do NOT refute fixed-C0 tangent; only C_H/midpoint fail uniform6/p_outer. Obstruction is no all-P_n proof/SOS/global cubic, not known benchmark failure. w1 'no fixed C0 works all known' must be read as C_H/Cstar; C0* covers known set.",
 "key_findings": [
  "V=1 pointwise Bellman REFUTED p1\u00b3 x=(5,5,5) prob.027384 M=1>rho\u00b3.609673 ratio1.640223; p1\u2074/6,p1xp2,S62,S65,p*,p2\u00b2 more; H/HxH ratio1",
  "A operator bounds E[Z]/Rrep not C_full; B path-prob operator bounds C_full; A-vs-B conflation; canonical potentials harmonic eigenvalue1/scaled exact; Bellman LP equivalent to target",
  "no negative R/cycle counterexample; no uniform Bellman/SOS proof; no complete Theta proof",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T",
  "polynomial tangent Q correct; C0*~.40488 covers ALL known benchmarks incl uniform6 (+.03989) and H/p_outer (+.0022247); known points do NOT refute fixed-C0 tangent; no all-P_n/SOS proof; C_H/midpoint fail uniform6/p_outer; no SOS/PSD dual certificate"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase19.txt"
 ]
}
```
