# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:08:22+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
- **Complete solution claims accepted: 0** (unless explicitly listed in summary; see `solution_claims` field).

## 0. What Pod V checks (the five gates)

| Gate | Requirement for an upper-bound functional/tensor point | Typical failure caught |
| :--- | :--- | :--- |
| V1 well-defined + normalization | Total, finite, deterministic object on its stated domain; F(G) >= alpha(G) (or H(<m>)>=m) | undefined on non-diagonal tensors; normalization off by log/root |
| V2 monotonicity | graph homomorphism / tensor restriction monotone in the correct direction | reversed inequality; monotone only at one level |
| V3 multiplicativity | F(G boxtimes H) <= F(G)F(H) (or H(X otimes Y) <= H(X)H(Y)) | only submultiplicative at fixed d; product norm not multiplicative |
| V4 C7 evaluation | rigorous F(C7) < vartheta(C7) (or H(T) < vartheta) with exact/interval certificate | float-only, one-level SDP, rounding at equality |
| V5 calibration + prior art | C5 (sqrt5), G27 (Theta in [6,7], vartheta=9), alpha(C7^2)=10 respected; finite-level-only overclaim flagged; reduction to closed families flagged | over-kills C5 (F(C5)<sqrt5), under-kills G27 (F(G27)<6), duplicates prior closed mechanism |

### Calibration anchors (lead harness `lead/scripts/pod_v_harness.py`, exact stdlib arithmetic)

- (calibration receipt not yet generated)

## 1. Candidate ledger

Total entries: **29**. Canonical verdict classes: `CONDITIONAL`=2, `OPEN`=1, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=2, `REFUTED`=8, `VALID_FRAGMENT`=13.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P19-CAL-01 — Phase-19 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase19 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase19/pod_v_verify/lead/outputs/pod_v_harness_p19.json
  - runs/phase19/pod_v_verify/lead/outputs/check_pod_l_constants_p19.json
  - runs/phase19/pod_v_verify/lead/outputs/check_msquad47_p19.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P19-STATE — Phase-19 starting state: NO complete proof; four valid entropy lower bounds R_phi,R2,R_J,R_full; R_full valid via full-row Renyi-2+Jensen across x (w3/w4 retract Phase17 mislabels); R_J valid Jensen; no R_J<=0/R_full<=0/feasible below-H found; H n3 u1 sampled min both .0812512111, H×H doubles .16250242; SLSQP 5e-11 below-H infeasible p_min<0 slack not counterexample; n6 nonproduct p_outer uniform H6 support16807 R_J2.239112264/R_full2.184750498 and all tested mixes above H×H; generic Rphi +∞ barrier; R2 levels0,3 analytic derivative open; R_full/R2 non-ordered, w5 raw 4.439 witness invalid unnormalized, w2 normalized example R_full1.01614>R2.93996; searches non-exhaustive no global/uniform proof/counterexample; alpha(Q_H²)=21 finite carried; theta-tightness open; corridor unchanged

- **Pod/source:** carried Phase-18 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-19 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-18 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Four valid entropy lower bounds: R_phi=Σ_iEφ(C_i)−target≤H−L; R2=Σ_iE[−lnC_i]−target≤H−L; R_J=Σ_i−ln(E C_i)−target≤R2≤H−L (per-level Jensen); R_full=−ln C_full−target≤H−L, C_full=Σp_xC_x=m^{−2}Σp_xp_y²W²=E_q[Σ_yK_x(y)²], via full-row Renyi-2 H(K_x)≥−lnC_x and Jensen across x; R_rep valid sequential Jensen≤R2. Proven hierarchies R_rep≤R2≤Rphi≤H−L,R_J≤R2≤H−L,R_full≤H−L; R_full not ordered vs R2/RJ/Rrep; w3/w4 retract Phase17 R_full mislabels; w5 raw abstract witness R_full4.439>R2.0173 INVALID unnormalized q sumZ.023602247; normalized R_full.692998<R2.732832 satisfies; w2 normalized Monte Carlo example R_full1.01613556>R2.93996460 proves non-ordering; root should not cite4.439. All values positive tested: H u1 R_J=R_full=R2=.08125121108865 (E C[.587847,1,1],Cfull.587847183,target.450037047006,gap.294034635); H×H .1625024221773=2H; p1 R_J/Rfull .2049999034 both;p2 .2346965315/.2609146756(R2.3114687461,Rrep.25355816);p1⊗p2 .4396964349/.4659145790;p2².4693930629/.5218293512;p1⁴.8199996136 both;H s=.6 .16662106 both;uniform n1/2/3 .70359941/1.40719882/2.11079823 both;S62 .21074461/.24157123;S65 .23244166/.25948500;p*.25273391/.23834819;S20 .19338871/.21028498;BranchA .20850467 both. NO R_J≤0/R_full≤0 feasibility below H u1 found. SLSQP Pod S w1 R_J.081251211036 (~5e−11 below H) p_min≈−2.01e−13 negative infeasible numerical slack NOT counterexample; feasible min H. P3 dim218 rank125/nullity218;12 random LP vertices min RJ.48490059/Rfull.41243504; H→vertices slopes min RJ1.64067/Rfull1.04471; H→uniform RJ2.19117/Rfull1.18632 finite positive. w3 12 n3 vertices min RJ.50921057/Rfull.47428273;60 mixtures .57579958/.49898016;cosets min H;n2 random verts>p2. Pod E w2 98 P3 points any≤0 False min H;7 rays positive RJ1.82-2.19,Rfull1.09-1.23; interior projected gradient .093238→.08173124 never below. Pod E w4 192 rows incl60 n2 LP,25 n3 LP,products min_RJ_all=min_Rfull_all=H t=0 any≤0[]; n2 vertices min.29334439/.26174244;n3 vertices.48759280/.45416616. Pod E w1 n1 p1 min.2049999034 both;n2 p2 min RJ.2346965315/Rfull.2609146756;500 n3 mixtures keep H. n6 products p2² RJ.46939306/Rfull.52182935;p1⁴.81999961;p1²⊗p2.64469634/.67091448;p1⁵1.02499952;S20².38677742/.42056996; additive. n6 outer p_outer uniform H6=ker(1,2,3,1,2,3) support16807: R_J2.239112263965,R_full2.184750497754 (R2 2.301911489432); ray increases; slopes Rphi9.808188,R2 2.560748,RJ2.191171,Rfull1.186316 positive finite (deterministic C=1−a_i t gives −ln(E C)≈a_i t positive; no φ+∞ barrier for RJ/Rfull). R_full-only n6 coset mixes .163888/.176515/.235915/.586117/.865219≥base; uniform mixes .163222/.169894/.203830/.489126/1.192521/4.221596≥base.162502423; all tested nonproduct mixes above baseline; dense n6 outer R_J not computed w3. H×H best known. No uniform/global proof R_J/R_full≥cn; no induction/potential/KKT lower bound; H boundary deterministic C_i=1 ordinary Hessian unusable; finite positive slopes only; per-coordinate positivity fails H deterministic levels; prefix empirical only; tensor only products; nonlinear p2/S62/S65 exist. Searches non-exhaustive P2/P3 dim218/P6; no certified-global counterexample; H global minimizer over full P3/P6 open. Conditional only RJ≥cn or Rfull≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; no unconditional. Phase15 support bound REFUTED global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no updates; Pod L/A absent); α(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-19 focus: audit Phase19 Bellman contraction and polynomial/SOS certificate claims.
- **Evidence files:**
  - runs/phase18/pod_v_verify/PHASE18_VERIFICATION.md
  - PHASE18_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase18 open obligations carried; Phase19 Bellman contraction and polynomial/SOS certificate claims untested

### P19-RESULT-BELLMAN — Phase 19 Bellman contraction: V≡1 pointwise contraction REFUTED at positive-probability prefixes (p1³ ratio1.640223812936, p1 etc; no V/ρ certificate); H/H×H ratio1 saturation; A/B operator correction (C-tower controls R_rep/E[Z], path-prob tower controls C_full/R_full); canonical potentials eigenvalue1 scaled equality, arbitrary super-solution equivalent to target not shortcut; no R_full<=0/R_rep/TRMI counterexample; no proof; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED V≡1 POINTWISE CONTRACTION AT POSITIVE-PROBABILITY PREFIXES (MAX RATIO1.640223813; H/H×H RATIO1 SATURATION) + A/B OPERATOR CORRECTION + CANONICAL POTENTIAL EIGENVALUE1 EQUIVALENCE/OPEN; NO R_FULL<=0/R_REP COUNTEREXAMPLE; NO V/Ρ CERTIFICATE/PROOF; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-19 Bellman contraction audit (w1,w3,w4,w5; Pod E): wildcard three-step test E_q[C_{i+1}C_{i+2}C_{i+3}V(next)|prefix]≤ρ³V(prefix). Conventions: prefix u=(x,y_1..y_i), weight under q; C_j=Σq_j²; M_i(u)=E_q[C_{i+1}C_{i+2}C_{i+3}|u]; normalized target T=exp(−3Λln(1/s)−3c), c=.02708374 (H margin; any c>0 target). For n<3 use block length min(3,n); conventions differ: root bl=min gives p1 n1 1.179327,p2 1.152098; padded3 gives p1 root1.164128,p2 .9436 pass; both state conventions, do not mix; 3-step n≥3 unaffected. V≡1 uniform contraction is FALSE at many positive-probability prefixes for non-H candidates. Worst normalized M=1.6402238. H u1 u: M0=E[Z]=C_full=.587847182779, T=.58784718, ratio exactly1; all49 root prefixes; H×H all24010 prefixes ratio1 saturation (not violation). Hdef s=.6 .918173; uniform n3 .131395 pass. FAIL V≡1: p1 n1 ratio1.179327 at x=5 weight .301417 (own root p1 ratio1.164128 with rho³.609672895 vs M_A=M_B.709737283? w1/w4 record root ratio1.164128; max C over positive-prob prefixes=1.0 ratio1.640223812936 overall); p1²1.390813; p2 two-step1.152098 (x=18,22 weight .084430); p1³ **1.640223812936** (7/125 prefixes >1; triple x2=x3=x4=5, each C=1 product1, weight .02738429>0); p1⊗p2 1.358701 (4/105,prob.1018); p*1.322986 (13/87,prob.3617,x=100 wt.028438); S20 1.174041; S62 1.403641 (8/62,prob.2141,x=34 wt.028736); S65 1.418697 (10/65,prob.2598,x=34/142 wt.028765); p1⁴1.640224 (112/2000 prefixes), p2²1.327009 (168/1554), S20²1.302272, p1⁶1.640224 (875 prefixes prob.1591), p1²⊗p2 1.505307. Worst example x2=x3=x4=5 C=1 product1 ratio1.6402238 positive weight. No negative M; weighted mean M≤1 everywhere. C-path ratios ∏C/T exceed: p1³1.64022,p1×p2 1.48765,p2 1.26144,p*1.32299,S62 1.40364,S65 1.41870,S20 1.20894, nonproduct n6 mixture 0.8H×H+0.2H2×H2 (H2=ker((1,2,4)·x)) 1.74768. K-path (path probabilities ∏q_j/T) exceeds even at H/H×H (H1.26776,H×H1.60722,Hdef1.20261,nonproduct2.54648) but max path≠expected bound; expectation at root equals C_full/T=1 saturation at H×H. No positive-probability cycle/path violating R_full found: H×H block product ratio exactly1 saturation not >1; p1³ repeated block ratio1.640>1 per block but expected/root ratio .586403^m→0, R_full=m*.615>0; nonproduct n6 worst C-path1.74768 still R_full=.11489899>0 (C_full=.26667963,Λ=.34156475). All tested R_full positive min H .08125121; no R_full≤0/R_rep≤0/R2≤0 candidate. A/B OPERATOR CORRECTION: tower with C_j=Σq_j² (operator A) gives E_q[∏C_j]=E[Z] controlling R_rep route, NOT C_full; to bound full-row collision C_full=E_q[∏q_j(Y_j)] need path-probability operator B using q_j(Y_j). Roots coincide at H/uniform/p1^k/H×H but differ at p2 (EZ .617499500 vs Cfull .612973525),p1⊗p2 (.438262418/.435050164),S62,S65,p*,S20. Brief statement C_j-triples⇒C_full≤ρ^n⇒R_full misattributed; C route still sufficient via R_rep if proved. V≡1 failure is not a counterexample to averaged R_rep/R_full/TRMI/Theta. Arbitrary state-dependent potential: canonical W_A(π)=E[∏_{j>i}C_j|π] satisfies T_A W_A=W_A eigenvalue1; W_B(π)=E[∏_{j>i}q_j(Y_j)|π] satisfies T_B W_B=W_B; scaled V=W/ρ^{n−i} satisfies TV=ρ³V exactly. Any positive super-solution TV≤ρ³V, terminal V≥1 iterates to product≤V(root)ρ^n; root≤1 exactly target. Bellman LP with arbitrary V is not independent shortcut; existence open. No V/ρ certificate/LP/SOS solution found; no uniform/global proof; no R_full/R_rep counterexample; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_v_verify/c7-v-w1/submission.json
  - runs/phase19/pod_v_verify/c7-v-w3/submission.json
  - runs/phase19/pod_v_verify/c7-v-w4/submission.json
  - runs/phase19/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - T=exp(−3Λln(1/s)−3c) c.02708374; H ratio1 saturation all49 roots; H×H all24010 prefixes ratio1; p1³ ratio1.640223812936 at positive-prob triple x2=x3=x4=5 weight.027384; p1⁴/p1⁶1.640224; fails p1,p1²,p1³,p1⊗p2,p2,p*,S20,S62,S65,p2²,S20²,p1²⊗p2; weighted means≤1; no negative M; no R_full≤0; A/B roots differ p2 etc; canonical W eigenvalue1 scaled equality; arbitrary super-solution root≤1 target
- **Proof gaps:**
  - V≡1 contraction false pointwise but no state-dependent V/ρ super-solution; canonical potentials eigenvalue1 scaled equality, Bellman LP equivalent to target; no V certificate/proof; no R_full/R_rep counterexample; uniform positivity unproved; conditional only; no Theta(C7) bound

### P19-RESULT-POLY — Phase 19 polynomial/SOS certificate claims: correct tangent cubic Q_C0≤m²R_full; fixed-C0 finite intervals intersection [.4029088457,.4058243663], maximin C0*≈.40488175–.40488177 min L≈+.0022247>0 on known benchmarks only; NO universal C0 across n6 (uniform6/p_outer disjoint, Q negative at wrong C0 but R_full positive); NO SOS/moment SDP certificate, no PSD matrices/objective/gap, no rigorous interval B&B/dual global lower bound; finite positive scans only; no proof/counterexample; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TANGENT CUBIC REDUCTION Q_C0≤M²R_FULL (NORMALIZATION CORRECTED; Q(1) H NEGATIVE −.0378842; Q(C_H)=R_FULL+.08125121) + FINITE BENCHMARK MAXIMIN C0*≈.40488175–.77 MIN L≈+.0022247>0 ON ALL SIX KNOWN BENCHMARKS INCL UNIFORM6 (+.03989162) AND P_OUTER (+.00222481); KNOWN POINTS DO NOT REFUTE FIXED-C0 TANGENT; NO ANALYTIC UNIVERSAL C0/GLOBAL PROOF OVER ALL P_N/P6; NO SOS/MOMENT SDP CERTIFICATE (NONE BUILT), NO INTERVAL B&B/DUAL GLOBAL BOUND; SAMPLES-ONLY NO PROOF/COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-19 polynomial/SOS certificate audit (w1,w3,w4,w5; Pod S): tangent lower bound −ln C≥1−lnC0−C/C0 gives R_full=−lnC_full−target≥L_{C0}:=1−lnC0−C_full/C0−target=Q_{C0}/m² for every C0>0. Correct scaled cubic Q_{C0}=m²(1−lnC0)−(1/C0)Σ_{x,y}p_xp_y²W_xy²−m ln(1/u1)Σ_{x,y}p_xp_yW_xy a(x,y), a(x,y)=#{i:|x_i−y_i|=1}, m=θ^{−3} (n3; m6=m² n6), m² target=m ln(1/u1)Σp_xp_yW_xy a; assigned formula using (m²/C0)Σ and missing m factor is mis-normalized; w4/w1 corrected; w2 README stale formula while numerics normalized. Q cubic nonconvex. Q≤m²R_full; equality at C0=C_full(p); tangent gap ln(C/C0)+1−C/C0≥0. At C0=1: Q/m²=1−C_full−target=R1; at H Q(1)/m²=−.037884229785 negative (C0=1 fails); at C0=C_H=.587847 Q(H)/m²=+.081251211089=R_full(H). Known benchmark intervals: H [.4029088457,.9055896380]; H,uniform,p1³,H×H,p_outer intersection [.4029088457,.4058243663]; maximin C0*≈.4048817487–.40488177 gives min normalized tangent LB +.0022247375 to +.0022247611>0 (H and p_outer tie), finite benchmark only; Q/m²>0 at all known n3/n6 points incl H×H .15059, uniform n3 .85672. Pod S w2 numeric 39 points best minimax C0=.588 min tangent LB .08125117731055 at H; 30 random P3 vertices C_full .2982-.3570,R_full .4514-.5757; mixtures positive. Pod S w3 scans n3 vertices/mixtures/coset lines Q≥0 at C0_H; best single C0=.404881769889,min sampled Q=.00222476113348; sample-only. Pod S w1/w4 finite scans: at C0_H 15 random P3 vertices Q>0 min .332495;60 mixtures Q>0 min .369073; coset lines endpoints H .0812512 no dip; P3 SLSQP min H positive; at C0* min sample .002224761>0;30 random vertices min .319363; no P3 Q<0/no Rfull≤0. CORRECTION via w5: C0* maximin (~.40488175) makes ALL SIX known benchmarks positive, including uniform6 (C_full=.0022876848,target1.8586183573 ⇒ Q/m²=+.03989162) and p_outer (+.00222481), H+.00222474,H×H+.15059173,uniform3+.85671841,p1³+.60757070; C0=C_H/Cstar fail uniform6/p_outer only. Thus known benchmarks (incl n6 uniform6 and p_outer) do NOT refute fixed-C0 tangent; 'no universal C0 across n6' is WRONG. What remains open: NO proof for all P_n / global P6; no analytic universal C0, no SOS/global certificate; cubic nonhomogeneous/nonconvex; p_x≥0 essential; negative Q at wrong C0 does NOT refute R_full. NO SOS/moment SDP CERTIFICATE BUILT: w2 explicit no SOS/moment SDP certificate obtained, no explicit PSD matrices, no SDP objective/gap, no proof; dense degree-2 Gram in343 vars ~59,340 monomials before symmetry/affine elimination (degree4 SOS huge), symmetry reduction incomplete, positivity constraints multipliers missing; not built. NO rigorous interval B&B/dual global lower bound; only exact pointwise intervals and finite scans. No polynomial identity/PSD/SOS/dual certificate in audited materials; no exact rational positivity proof; no R_full≤0 counterexample; no point tested below H. Q≤R_full valid conditional reduction finite only; no global cubic certificate; no uniform proof; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase19/pod_s_spectral/PHASE19_RESULTS.md
  - runs/phase19/pod_v_verify/c7-v-w1/submission.json
  - runs/phase19/pod_v_verify/c7-v-w3/submission.json
  - runs/phase19/pod_v_verify/c7-v-w4/submission.json
  - runs/phase19/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Q_C0≤m²R_full valid; H Q(1)=−.037884229785,Q(C_H)=+.081251211089; benchmark C0 intersection [.4029088457,.4058243663],C0*≈.40488175–.77 min L≈.0022247>0 finite; n6 uniform6 C.00228768,p_outer.01753829 disjoint from H interval Q negative at C_H/Cstar while R_full positive; w2 no SOS/PSD certificate, no objective/gap; dense Gram~59k monomials; finite scans only
  - w5 correction: C0* covers uniform6 +.03989162 and p_outer+.00222481; all six known benchmarks positive; C_H/Cstar fail uniform6/p_outer only; no global proof
- **Proof gaps:**
  - No universal C0 across P_n; fixed-C0 tangent finite only; n6 uniform6/p_outer outside H interval; no SOS/moment SDP certificate built/no PSD matrices or dual; no interval B&B/global lower bound; finite scans only; no R_full≤0/below-H counterexample; no uniform proof; no Theta(C7) bound

### P19-W1-REPRO — w1 phase19 final: V≡1 Bellman contraction false pointwise (p1³ ratio1.640224); no V/ρ certificate; tangent cubic valid/no SOS certificate; no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID_FRAGMENT (V≡1 BELLMAN CONTRACTION REFUTED POINTWISE MAX RATIO1.640224; NO V/RHO CERTIFICATE; A/B CORRECTION; TANGENT CUBIC VALID BUT NO SOS CERTIFICATE/GLOBAL PROOF; NO R_FULL COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase19 final: 111 files; ALL_PHASE19_SELFTESTS_PASSED, PHASE19_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 2c064565e813a2335d31108351d0c5b770b639e07ff14a7003b6ab304ada0d66 (107 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Bellman audit: own audit_bellman_poly_phase19.py rho3=exp(−3Λln(1/s)−3c),c=.027083737029551. H n3 u1 Λ.254749321037,target.450037047006,rho3=.587847182779; root M0=E[Z]=C_full=.587847182779 ratio1 exactly; H/H×H all prefixes ratio1 saturation. p1 n1 rho3=.609672894707; max C over positive-prob prefix=1.0 (Phase14 C_max1), ratio1.640223812936. For p1³/p1⁴/p1⁶ product paths future deterministic rows x_i=5 three-step multiplier1>rho3 at positive probability ⇒ V=1 fails even p1 family; root averages passing≠pointwise contraction. Pod E w2 11 points max_M_ratio_overall=1.640223812936; V=1 fails p1³1.640224,p1⊗p2 1.358701,p2 1.152098,p*1.322986,S20 1.174041,S62 1.403641,S65 1.418697,p1,p1²,p1⁴,p1⁶,p2²,S20²,p1²⊗p2; H/Hdef/H×H≤1. Worst example prefix x2=x3=x4=5 C=1 each product1 ratio1.6402238 weight.02738429. Weighted mean M≤1 everywhere; no negative M; no cycle/path violating R_full; all R_full positive. A/B operator correction: T_A with C_j iterated controls R_rep E[Z]≤rho^n not C_full; path-prob B operator q_j(Y_j) gives root C_full controls R_full; p2 EZ.617499500 vs Cfull.612973525 etc differ; brief misattributed. No shortcut via arbitrary V: canonical W_A=E[remaining C product],W_B=E[remaining path probability] eigenvalue1 fixed points; scaled V=W/rho^{n−i} gives equality TV=rho³V; any positive super-solution TV≤rho³V terminal≥1 iterates product≤V(root)rho^n; root≤1 exactly target; Bellman LP not independent shortcut; existence open. V=1 failure not counterexample to R_rep/R_full/TRMI/Theta; both valid. Polynomial/SOS: Q_C0≤R_full valid via lnC≤lnC0+C/C0−1; at H C_full.587847183,target.450037047,Q(1)=−.037884229785=R1 failure,Q(C0=C_full)=+.081251211089=R_full equality. Scaled Q_correct=m²(1−lnC0)−(m²/C0)B−m ln(1/s)S_a? corrected formula m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln1/u Σp_xp_yW a; displayed assignment typo flagged w4/w1. Pod S w2 explicit NO SOS/moment SDP certificate obtained; no PSD matrices/objective/gap/proof; numeric39 points best minimax C0.588 min tangent LB.08125117731055 at H;30 random P3 vertices Cfull.2982-.3570,Rfull.4514-.5757; mixtures positive. w1/w3 scans n3 vertices/mixtures/coset lines Q≥0 at C0_H; best single C0=.404881769889,min sampled Q=.00222476113348; sample only no B&B/global cert/SOS/proof. No universal C0 across n6; negative Q at C0=1/other does not refute R_full. No R_full/R_J/R2 negative counterexample. Carried m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts bellman_poly_phase19_audit.json,phase19_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase19/pod_v_verify/c7-v-w1/submission.json
  - runs/phase19/pod_v_verify/c7-v-w1/README.md
  - runs/phase19/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash2c064565...107 files; H/H×H ratio1; p1³ ratio1.640223812936 positive-prob; fails many; no negative M; canonical W eigenvalue1; tangent Q(1) H negative,Q(C_H)=R_full; w2 no SOS/PSD certificate; finite scans only

### P19-CORR-REGISTER — Phase-19 corrections register

- **Pod/source:** V (phase19 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (V≡1 POINTWISE CONTRACTION REFUTED MAX RATIO1.640224, NOT AVERAGED COUNTEREXAMPLE; A/B CORRECTION; CANONICAL POTENTIAL EQUALITY/SUPER-SOLUTION EQUIVALENT/OPEN; TANGENT CUBIC VALID FINITE-ONLY; C0* PASSES ALL SIX KNOWN BENCHMARKS INCL UNIFORM6/P_OUTER SO KNOWN POINTS DO NOT REFUTE FIXED-C0; NO GLOBAL/ALL-P_N PROOF, NO SOS CERTIFICATE; NO R_FULL COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-19 corrections: (a) V≡1 BELLMAN CONTRACTION REFUTED POINTWISE at positive-probability prefixes: p1 n1 ratio1.640223812936 (max C=1 at x=5 weight.301417 or own root ratio1.164128 vs max); p1³ ratio1.640223812936 at triple x2=x3=x4=5 weight.02738429; p1⁴/p1⁶1.640224; fails p1,p1²,p1³,p1⁴,p1⁶,p1⊗p2,p2,p*,S20,S62,S65,p2²,S20²,p1²⊗p2 (values in P19-RESULT-BELLMAN). H/H×H all tested prefixes ratio exactly1 saturation (not violation); Hdef .918173, uniform .131395 pass. Weighted mean M≤1 everywhere; no negative M; no R_full≤0/R_rep counterexample/cycle/path violating R_full. V≡1 failure NOT counterexample to averaged R_rep/R_full/TRMI/Theta. (b) A/B OPERATOR CORRECTION: T_A using C_j iterated gives E_q[∏C_j]=E[Z] controlling R_rep route; T_B using path probabilities q_j(Y_j) gives C_full and R_full. Roots coincide H/uniform/p1^k/H×H but differ p2 EZ.617499500 vs Cfull.612973525,p1⊗p2.438262418/.435050164,S62,S65,p*,S20. Brief/belief C_j-triples⇒C_full misattributed. Canonical W_A,W_B eigenvalue1 fixed points; scaled V=W/ρ^{n−i} gives exact TV=ρ³V equality; any positive super-solution TV≤ρ³V terminal≥1 iterates product≤V(root)ρ^n; root≤1 exactly target; Bellman LP arbitrary V equivalent to target not shortcut; existence open. No V/ρ/Bellman LP/SOS certificate found. (c) TANGENT CUBIC: correct Q_{C0}=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a; assigned formula with (m²/C0)Σ and missing m factor mis-normalized; w4/w1 corrected; w2 README stale formula while numerics normalized; Q≤m²R_full valid; equality C0=C_full. At C0=1 H Q/m²=−.037884229785 (R1 fails); C0=C_H Q/m²=+.081251211089=R_full. Benchmark intervals intersection [.4029088457,.4058243663], maximin C0*≈.4048817487–.40488177 min L≈+.0022247375–.0022247611>0 on known benchmarks only. CORRECTED via w5: C0* maximin (~.40488175) makes ALL SIX known benchmarks positive incl uniform6 (Q/m²=+.03989162) and p_outer (+.00222481), H+.00222474,H×H+.15059173,uniform3+.85671841,p1³+.60757070; C0=C_H/Cstar fail uniform6/p_outer only; known benchmarks do NOT refute fixed-C0 tangent. Still NO analytic universal C0/global proof over all P_n/P6 and NO SOS certificate; Q negative at wrong fixed C0 while R_full positive does NOT refute R_full. (d) NO SOS/MOMENT SDP CERTIFICATE BUILT (Pod S w2 explicit): no explicit PSD matrices, no SDP objective/gap, no proof; dense degree-2 Gram in343 vars ~59,340 monomials before symmetry/affine elimination; symmetry reduction incomplete; positivity multipliers missing. No rigorous interval B&B/dual global lower bound; only exact pointwise C0 intervals and finite scans (30 random P3 vertices min Q.319363 at C0=C_H? w4; Q≥0 etc); no R_full≤0/no point below H; no global cubic certificate; no uniform proof. (e) Carried: R_full/R_J/R2/Rphi valid positive all tested H min .0812512111, H×H .16250242=2H; R_full/R2 nonordered; w5 raw abstract witness invalid unnormalized corrected via w2 normalized example; R_J/R_full no feasible≤0/below-H found; SLSQP slack not counterexample; n6 outer p_outer R_J2.239112264/R_full2.184750498 above H×H; dense n6 outer R_J not computed w3. Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no phase19 update; Pod A/L/T absent); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. Phase19 dirs Pod E/S/V; no Pod A/L/T; Pod E root PHASE19_RESULTS.md/json present18:06? (BLOCKER/LEDGER/POD_REPORT/ROSTER absent at poll); Pod S root complete PHASE19_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; w1/w3/w4/w5 submissions present; w2 submission absent at final ledger build (its audits covered via messages/w1/w3/w4/w5: Bellman values, no SOS certificate, finite scans, SOS normalization note); no Pod V pycache. n<3 conventions differ: root bl=min gives p1 n1 1.179327,p2 1.152098 (both fail); padded3 gives p1 root1.164128,p2 .9436 pass; both valid conventions, don't mix; 3-step n≥3 unaffected. w2 final7 arrived and integrated: P19-V1-BELLMAN-CONTRACTION-FAILS REFUTED, A/B distinction VALID, canonical W harmonic equivalence VALID_FRAGMENT, no R_full counterexample, no uniform proof; no actual SOS/poly certificate in Pod E; w2 notes Pod A phase19 absent. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_s_spectral/PHASE19_RESULTS.md
  - runs/phase19/pod_v_verify/c7-v-w1/submission.json
  - runs/phase19/pod_v_verify/c7-v-w3/submission.json
  - runs/phase19/pod_v_verify/c7-v-w4/submission.json
  - runs/phase19/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - V1 fails p1³ ratio1.640223812936 positive-prob triple; H/H×H ratio1; no R_full<=0; A/B roots differ p2 etc; canonical W_A/W_B eigenvalue1 scaled equality; arbitrary super-solution equivalent target; tangent Q valid finite C0 only; w2 no SOS/PSD cert; n6 intervals disjoint; no proof

### P19-V1-BELLMAN-CONTRACTION-FAILS — Uniform three-step Bellman contraction with V≡1 fails at positive-probability prefixes (p1³ M=1/T=.609673 ratio1.640224, 7/125 prefixes weight .1591; p1⊗p2 1.358701; S62 1.403641; S65 1.418697; p*1.322986; p1⁴1.640224; p2²1.327009; S20²1.302272; p1²⊗p2 1.505307); H/H×H saturate ratio1; Hdef .918173/uniform .131395 pass; V=1 fails independent of c; no R_full≤0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Pod E phase19 exact prefix multipliers M_i(u)=E_q[C_{i+1}C_{i+2}C_{i+3}|u], normalized T=exp(−3Λln1/s−3c) with c=.027083737 (H margin); n<3 bl=min(3,n). **V=1 contraction M_i(u)≤T fails** at positive-probability prefixes: p1³ n3 max M=1 at root prefix x=(5,5,5) (C1=C2=C3=1; weight .02738429; T=.609672895; ratio1.6402238), 7/125 prefixes >1 weight .159147; p1⊗p2 1.3587006 (4/105 weight .10179); S62 1.4036412 (8/62 weight .21414); S65-orig 1.4186969 (10/65 weight .25982); p* 1.3229862 (13/87 weight .36170); p2 2-step 1.152098 (x18/22 weight .08443); p1 n1 1.179327 (x5 weight .301417); p1²1.390813; S20 1.174041; p1⁴1.6402238 (112/2000 across levels; w4 i1 35,i2 77, weight .1591); p2²1.327009; S20²1.302272; p1⁶1.640224 (875 prefixes); p1²⊗p2 1.505307. **H u1 saturates ratio1 at all49 root prefixes (M=C1=.5878471828,T=.5878471775); H×H n6 saturates ratio1 all24010 prefixes/windows; Hdef .6 .918173, uniform .131395 pass.** H/H×H saturation not violation; any c>.02708374 makes H fail V=1 too. Weighted mean M≤1 everywhere; no negative M. V=1 failure refutes only uniform V=1 contraction, not R_full/entropy (all R_full positive). w4 c=0 p1 max ratio1.512>1 so fails independent of c. w5 PASS4/4; w1 16/w2 11/w4 13.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/members/c7-e-w1/outputs/prefix_bellman.json
  - runs/phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json
  - runs/phase19/pod_e_entropy/members/c7-e-w4/outputs/prefix_multipliers.json
  - runs/phase19/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase19_report.txt
- **Laws checked:**
  - prefix u=(x,y≤i) weight under q; M_i expectation over next3 symbols of product C collisions; T exp(-3Λln1/s-3c); ratio M/T; V=1 contraction is universal ratio≤1
  - H C=[.587847,1,1] per block so every 3-window product .587847=T ratio1; p1³ x=(5,5,5) C=1 each M=1>T; p1⁴ intermediate prefix x2..x4=5 M=1; positive probability weight>0
  - No negative M; weighted mean≤1; failure only V=1 not R_full; c chosen H margin
- **Exact checks / receipts:**
  - w1 prefix_bellman: p1³ maxratio1.6402238 count>1 7 weight .159147; p1xp2 1.3587 count4; S62 1.40364 count8 weight.21414; S65 1.41870 count10 weight.25982; p*1.32299 count13 weight.36170; p1⁴1.64022 count112 weight.3183; p2²1.32701 count168 weight.4067; H ratio1 count0; HxH ratio1 count0; uniform .1314
  - w2 summary,max_M_ratio1.640223813 fail points p1³,p1⊗p2,p2,p*,S20,S62,S65; H maxM .587847 ratio1; HxH all windows .587847 ratio1; Hdef .918, uniform .1314; w4 any_ratio_gt1_c max1.6402
  - w3 p1_product_failure C=1 triple x2=x3=x4=5 prob .02738429 ratio1.64022; HxH all windows ratio1; w5 PASS4/4
- **Proof gaps:**
  - V=1 contraction false; arbitrary V equivalence not proof; no uniform R_full/Rrep proof; no counterexample to entropy/R_full. H/H×H saturation at c.
- **Prior-art note:**
  - Phase19 w1-w5
- **Notes:**
  - Uniform V=1 Bellman contraction refuted; not a refutation of R_full.

### P19-A-B-OPERATOR-DISTINCTION — A-operator with C_j collisions bounds E_q[∏C_j]=E[Z] ⇒ R_rep, NOT C_full/R_full; B-operator with path probabilities q_j(Y_j) has root expectation C_full=E_q[∏q_j] ⇒ R_full; E Z vs C_full differ p2 .6174995/.6129735,p1⊗p2 .4382624/.4350502,S62 .6121032/.6069009,S65 .5945197/.5897995,p* .6525513/.6459789; bare C-tower does not prove R_full

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Operator A: T_A V(u)=E[C_{i+1}C_{i+2}C_{i+3}V(u_{i+3})|u]; iterating root with V=1 gives E_q[∏C_j]=E[Z]=.617499500(p2),.438262418(p1⊗p2),.612103164(S62),.594519690(S65),.652551313(p*), .587847183(H), equal C_full at H/uniform/p1^k/H×H only. So A-tower bounds R_rep=−lnE[Z]−target, not R_full. Operator B: T_B V(u)=E[q_{i+1}(Y)...q_{i+3}(Y)V(u_{i+3})|u]; root expectation E_q[∏q_j(Y_j)]=Σp_xΣ_yK_x(y)²=C_full=.612973525(p2),.435050164(p1⊗p2),.606900915(S62),.589799541(S65),.645978919(p*), giving R_full. Thus lead/any claim 'C_full≤ρ^n⇒R_full≥cn' needs B-operator/path-probability multipliers or equivalent potential, not bare C-product tower. w3/w5 verified distinction; both A/B root coincide at H/H×H etc; at p2 etc differ. No conflation of Rrep and Rfull.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json
  - runs/phase19/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase19_report.txt
  - runs/phase19/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - T_A C-collision products root iterates to E Z; T_B path-prob q products root iterates to E[∑K²? E product q]=C_full
  - E Z=E_q[∏C_i]; C_full=Σp_xΣ_yK_x(y)²=E_q[∏q_i(Y_i)]; distinct unless product-symmetric/deterministic; roots coincide H/uniform/p1^k/H×H
  - R_rep≤R2 valid; R_full≤H−L valid; Rfull not ordered R2; A tower does not establish C_full bound/R_full
- **Exact checks / receipts:**
  - w3 root_table p2 root_M_A .6174995 vs root_M_B .6129735; p1xp2 .4382624 vs .4350502; S62 .6121032/.6069009; S65 .5945197/.5897995; p* .6525513/.6459789; H both .5878472; uniform both .04782975
  - w5 report A/B root distinction: p2 E Z .6174995 vs C_full .6129735 diff .004525975; p1xp2 diff .003212254; S62 diff .005202249; S65 .004720149; p* .006572393; H/uniform/p1 powers/HxH zero
  - Phase16/17 R_full values; root P19 A/B section
- **Proof gaps:**
  - Operator distinction correct; no proof of E Z≤rho or C_full≤rho; V=1 fails; arbitrary V equivalent; no counterexample.
- **Prior-art note:**
  - Phase16 E Z identity; Phase19 w3/w5
- **Notes:**
  - A bounds Rrep; B bounds Rfull; don't conflate.

### P19-CANONICAL-POTENTIAL-HARMONIC-EQUIVALENCE — Canonical W_A(u)=E[∏remaining C|u] is T_A-harmonic, W_B(u)=Csuf=Σ_suffixK²=E[∏remaining q_j|u] T_B-harmonic; scaling V=W/ρ^{remaining} gives T V=ρ³V exactly; normalized super-solution terminal≥1 root≤1 equivalent to E Z≤ρ^n or C_full≤ρ^n — Bellman LP/SOS is a reformulation, not independent shortcut; no strict V found; no SOS certificate constructed

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For A/B operators, W_A(u)=E[∏_{j>i}C_j|u], W_B(u)=E[∏_{j>i}q_j(Y_j)|u]=Σ_suffixK(suffix|u)² are harmonic: T_A W_A=W_A/T_B W_B=W_B by tower. Scaling V(u)=W(u)/ρ^{n-i} gives T V=ρ³ V exactly. Terminal W(n)=1; root V=W(root)/ρ^n≤1 iff W(root)≤ρ^n. Conversely a normalized super-solution T V≤ρ³V with terminal V≥1 gives E[∏C or q]≤ρ^n V(root)≤ρ^n if V(root)≤1 by iteration. Hence existence of such V is equivalent to E Z≤ρ^n or C_full≤ρ^n (desired R_rep/R_full≥cn); not an independent proof shortcut. Natural harmonic potentials are eigenvalue1 identities, not strict contraction; V=1 fails at p1³/p1⁴/etc (max ratio1.6402). w4 tested Csuf/Vprod: Csuf does not dominate M (max M/Csuf p1⊗p2 1.1257,S62 1.2671,S65 1.4334,p*1.4038,p1⁴2.7422,p2²2.217/1.849,S20²2.082/1.712); V=E remaining product gives ratio1 identity. No admissible strict V/rho found; no actual polynomial/SOS certificate constructed in Pod E; 'circular' is rhetorical—it's a reformulation/equivalent target, not logical circularity nor a proof.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/LEDGER.md
  - runs/phase19/pod_e_entropy/BLOCKER.md
  - runs/phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json
  - runs/phase19/pod_e_entropy/members/c7-e-w4/outputs/prefix_multipliers.json
- **Laws checked:**
  - W_A=A-harmonic by tower; W_B=B-harmonic; scaling gives T V=ρ³V exact; terminal/root normalization equivalence derived
  - Super-solution equivalence: T V≤ρ³V, terminal≥1 ⇒ iterating E product≤ρ^n V(root)≤ρ^n; converse canonical W scaled
  - No strict potential found; Csuf/Vprod numerical tests; no SOS/polynomial cert in Pod E; reformulation not proof
- **Exact checks / receipts:**
  - w3 theory canonical_potential; w4 H max M=Csuf=Vprod; p1xp2 M/Csuf1.1257; S62 1.2671; S65 1.4334; p*1.4038; p1⁴ i1 2.7422; p2²2.217/1.849; S20²2.082/1.712; Vprod max ratio ~1
  - H/H×H saturation ratio1 c=.02708374; p1³ max1.640224; no strict V; no negative Rfull
  - no polynomial/SOS certificate present; Pod A absent; root calls Bellman LP/SOS reformulation
- **Proof gaps:**
  - Equivalence/reformulation valid; no actual V/rho or SOS certificate proved; no uniform bound; no counterexample.
- **Prior-art note:**
  - Phase19 w3/w4; Bellman
- **Notes:**
  - Canonical potential identity; arbitrary V equivalent to target; no proof shortcut.

### P19-NO-RFULL-COUNTEREXAMPLE-PATH-TESTS — No R_full≤0 / positive-probability cycle-path violating R_full found; pathwise C-path ratios >1 at p1³1.640,p1⊗p2 1.488,p*1.323,S62 1.404,S65 1.419, nonproduct n6 mixture .8H×H+.2H2×H2 C-path1.7477/K-path2.5465 but R_full=.114899>0; K-path >1 even H1.2678/H×H1.6072 but root expectation saturation; p1³ repeated blocks expected ratio .5864^m→0,R_full=m*.615>0; all tested R_full positive

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** No R_full≤0 and no positive-probability cycle/path with accumulated product≥threshold violating R_full found. Pathwise C-path ∏C/T: H1.0,H×H1.0,Hdef .91817,uniform .13140,p1³1.64022,p1⊗p2 1.48765,p2 1.26144,p*1.32299,S62 1.40364,S65 1.41870,S20 1.20894, non-product n6 mixture 0.8H×H+0.2H2×H2 (H2=ker((1,2,4)·x)) **1.74768**. K-path (path probabilities) ∏q_j/T: H1.26776,Hdef1.20261,H×H1.60722,nonproduct2.54648,p1³1.64022,p1⊗p2 1.454,p*1.32299,S62 1.40364,S65 1.41870,S20 1.20154,p2 1.23291,uniform .29247. Pathwise >1 at H/H×H even though root expectation C_full/T=1 saturation: max path ≠ expected bound; V=1 expectation M root H=.587847=T saturates; p1³ root expected .357514<T .609673 (ratio .5864); repeated p1³ blocks root expected ratio .5864^m→0 and R_full=m*.615>0. Non-product n6 mixture has R_full=.11489899>0,C_full=.26667963,Λ=.34156475; positive. All tested R_full positive H min .08125121,H×H .16250242; no negative. Tests finite not proof of uniform positivity.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/LEDGER.md
  - runs/phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json
- **Laws checked:**
  - Pathwise product ratio can exceed1 though expectation root E product/T≤1; max path ≠ expectation; expectation iterated via tower not max product
  - p1³ repeated block expected C_full/T=.357514/.609673=.5864<1; R_full positive linear m*.615; H×H root saturation ratio1 not >1
  - No R_full≤0; nonproduct n6 mixture calculated positive; limited tests
- **Exact checks / receipts:**
  - w2 path ratios H .587847/.587847=1; p1³ C-path1.64022 root mean .357514 ratio .5864; HxH C-path1.0,K-path1.60722; nonproduct mixture C-path1.74768,K-path2.54648,R_full .11489899,Cfull .26667963,Lambda .34156475
  - root/w2 H min Rfull .08125121,HxH .16250242; all tested positive; no negative
  - p1³ repeated block R_full m*.615>0; H×H block ratio product exactly1 saturation
- **Proof gaps:**
  - Finite path/cycle tests negative coverage only; no uniform proof; pathwise ratios do not violate expectation but could indicate potential hardness; no negative Rfull.
- **Prior-art note:**
  - Phase19 w2/w4
- **Notes:**
  - No R_full counterexample; pathwise>1 not expectation violation.

### P19-NO-UNIFORM-PROOF-CONDITIONAL — No uniform proof R_full/R_rep/R2/Rφ≥cn or strict Bellman potential; V=1 false; arbitrary V equivalent to target; H/H×H saturation; no admissible strict V found; no certified counterexample R_full≤0; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform proof of R_full≥cn or R_rep≥cn (or R2/Rφ) for all window global minimizers; no certified counterexample R_full≤0. V=1 contraction false; arbitrary-V super-solution root≤1/terminal≥1 equivalent to desired bound (canonical harmonic W scaled); natural harmonic not strict; no admissible strict V/rho found; no actual SOS/polynomial certificate; H boundary C=[.5878,1,1] deterministic trailing levels, per-coordinate delta negative; H and H×H saturate ratio1 at c=.02708374; any larger c makes H fail V=1; n6 nonproduct only limited mixtures around H×H; no negative R_full. Conditional only: uniform R_full≥cn (or R_rep≥cn/R2/Rφ) ⇒ H−L≥cn ⇒ Δ≥c ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; H c=.027083737⇒β=.022583; all unproved. No unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/LEDGER.md
  - runs/phase19/pod_e_entropy/BLOCKER.md
  - runs/phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json
- **Laws checked:**
  - V=1 false; canonical potential equivalence; no strict V/rho; no SOS cert; no counterexample
  - R_full≤H−L valid; R_rep≤R2≤H−L; uniform positivity gives conditional TRMI/Θ only
  - H/H×H saturation; per-coordinate negative; c=.027083737 H margin
- **Exact checks / receipts:**
  - V=1 fails max ratio1.640224; H/H×H ratio1; Hdef .918,uniform .131; no negative Rfull; all tested positive H min .08125121
  - canonical W harmonic/scaled exact; no admissible strict V; no polynomial/SOS certificate
  - c=.027083737⇒β=.022583; K1 .092765173 gap .000491897; corridor unchanged
- **Proof gaps:**
  - No uniform proof; arbitrary V equivalent to target; no strict potential/SOS cert; no certified counterexample; conditional only; no unconditional Θ.
- **Prior-art note:**
  - Phase19 w1-w5; Phase18
- **Notes:**
  - Bellman route no shortcut; V=1 false; target open.

### P19-ROOT-DOCS-AUDIT — Root Pod E PHASE19_RESULTS/LEDGER/BLOCKER/POD_REPORT honest: V=1 contraction false at positive-probability prefixes, H/H×H saturation, no R_full counterexample, A/B distinction, arbitrary-V equivalence, no uniform proof/no unconditional Θ; minor wording 'LP/SOS circular' rhetorical/no SOS cert; n<3 normalization conventions differ w3 padded vs root bl=min; no Pod A phase19; Pod S empty

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E docs accurate: V=1 contraction fails p1 n1/p1²/p2/p1³/p1⊗p2/S62/S65/p*/S20/p1⁴/p2²/S20²/p1⁶/p1²⊗p2 max1.640224; H/H×H saturate1 (49 root /24010 prefixes); Hdef .918173,uniform .131395; weighted mean≤1; no negative; pathwise ratios C/K >1 at H etc but root expectation saturation, no R_full≤0/positive cycle; A/B distinction E Z vs C_full; canonical W_A/W_B harmonic scaled V gives T V=ρ³V; arbitrary-V normalized super-solution equivalent target; w5 PASS4/4; w1 16/w2 11/w4 13; no uniform proof/no unconditional Θ; corridor unchanged; R_full valid from phase18. Minor notes: (i) phrase 'arbitrary-V Bellman LP/SOS route circular' rhetorical: equivalence/reformulation to target is valid, but not logical circularity; no SOS/polynomial certificate constructed in Pod E; SOS would still need V/rho certificate. (ii) n<3 ratios convention differs: root uses bl=min(3,n) (w1/w2 p1 n1 1.179327,p2 1.152098 fail); w3 root_table uses 3-step padding rho3 giving p1 ratio1.164,p2 .9436 pass—both honest but don't mix; root defines its convention. (iii) H×H '24,010 prefixes' matches w1 n_prefixes count (2401*10) not obviously all levels; saturation all windows independently verified w3/w5; count semantics minor. (iv) Pod A phase19 absent; only Pod E; Pod S empty; no other entropy claims. Root no proof overclaim; H/H×H saturation not violation; 'V=1 fails independent of c' valid p1 c0 ratio1.512.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/LEDGER.md
  - runs/phase19/pod_e_entropy/BLOCKER.md
  - runs/phase19/pod_e_entropy/POD_REPORT.md
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.json
- **Laws checked:**
  - root V=1 failures/saturation counts match w1/w2/w4/w5; no negative; pathwise vs expectation; A/B; canonical equivalence; no unconditional Θ
  - minor wording LP/SOS circular and n<3 conventions; no actual SOS cert; H×H count semantics
  - no Pod A phase19; only Pod E
- **Exact checks / receipts:**
  - root p1³ max1.640224,7/125,prob.1591; H1.0; HxH1.0; Hdef .918173; uniform .131395; p2 1.152098; p1 n1 1.179327; w5 PASS4/4; w1/w2/w4 consistent
  - w3 canonical W theorem; w4 Csuf/Vprod numeric; w2 path ratios; no negative Rfull; root R_full min .08125121
  - n<3 w3 p2 ratio .9436 vs root1.152098 convention difference; HxH prefix count w1 24010
- **Proof gaps:**
  - No uniform V/rho or direct R_full/Rrep proof; arbitrary V equivalent target; V=1 false; no counterexample; minor wording/convention notes; no unconditional Θ.
- **Prior-art note:**
  - Pod E phase19 roots/w1-w5
- **Notes:**
  - Honest no proof; V=1 false; A/B/canonical equivalence valid; minor LP/SOS wording.

### P19-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_full/Rrep/R_J/R2/Rφ≥cn; prior phase18 R_full valid and R_J valid positive tested, no negative; phase17 identity/witness fixes; phase16 E Z identity false actual Rrep positive tested; phase15 support refuted; CE/Fourier/alpha finite/108 retraction/K1 unchanged; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase19; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_full/R_rep/R_J/R2/Rφ uniform positivity, Λ lower bound all unproved; no certified counterexample to true gap; no R_full≤0 found; Bellman V=1 false, arbitrary V equivalent to target. Prior: phase18 R_full valid H−L (full-row Rényi-2+Jensen) positive tested min H .0812512111, R_J valid≤R2 positive tested, no negative/below H finite local searches; phase17 R_J valid; R_full candidate corrected; phase16 proposed E Z identity false p2 actual .6174995 vs candidate .6129735 (both-sign differences, actual Rrep positive tested min H .08125121 unproved); phase15 support-size bound H(Y|X)≥E[L(a)] REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 chain/φ valid Rφ/R2 positive tested; phase11 CE binary target refuted; phase12 Fourier-width refuted/Gibbs dual upper; phase13 finite m4 alpha direct closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional bounds only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper; no finite-only promotion.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_RESULTS.md
  - runs/phase19/pod_e_entropy/LEDGER.md
  - runs/phase19/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No proof uniform R_full/Rrep/RJ/R2/Rφ; Bellman route equivalent/no shortcut; no R_full≤0; conditional only; no unconditional Θ
  - prior corrections/refutations/finite alpha unchanged; alpha(C7⁴)=108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - root V=1 false; all tested R_full positive; w5 PASS4/4; K1 constants unchanged; alpha authority108..112 Lean114
  - prior receipts phase18 Rfull/RJ, phase17 etc
- **Proof gaps:**
  - Uniform positivity/true entropy gap/weak TRMI unproved; Bellman V=1 false/arbitrary V equivalent target; no certified counterexample; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–18; Phase19
- **Notes:**
  - No solution; Bellman contraction route not a proof.

### P19-E1 — Three-step Bellman V=1 contraction M_i(prefix)<=rho^3 with rho^3=exp(-block target) or exp(-target-3c) uniform.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED V=1 CONTRACTION / NOT R_FULL COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** Three-step Bellman V=1 contraction M_i(prefix)<=rho^3 with rho^3=exp(-block target) or exp(-target-3c) uniform.

### P19-E2 — Operator choice A vs B, canonical potential/eigenvalue1, Bellman LP as proof route/cycles.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EQUIVALENCE THEORY / NO PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Operator choice A vs B, canonical potential/eigenvalue1, Bellman LP as proof route/cycles.

### P19-S1 — Tangent cubic Q_C0 lower bound, C0 intervals, finite minimization, p_outer known point.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE TANGENT CERTIFICATES / GLOBAL PROOF OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Tangent cubic Q_C0 lower bound, C0 intervals, finite minimization, p_outer known point.

### P19-S2 — Polynomial/SOS/PSD nonnegativity certificate for Q_C0 on P_n or R_full≥0.

- **Pod/source:** ?  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** NO SOS CERTIFICATE / OVERCLAIM NOT PRESENT, OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Polynomial/SOS/PSD nonnegativity certificate for Q_C0 on P_n or R_full≥0.

### P19-S3 — Prior phase18 abstract nonordering witness validity; Pod L; complete Θ(C7).

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** PRIOR ERRATUM CORRECTED / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Prior phase18 abstract nonordering witness validity; Pod L; complete Θ(C7).

### E19-01 — Naive Bellman contraction with V=1 is REFUTED at positive-probability prefixes. Three-step operators: A uses C_{i+1}C_{i+2}C_{i+3} (tower bounds E[Z]=R_rep route); B uses q_{i+1}(Y)...q_{i+3}(Y) (tower at root gives C_full=E_q[K_x(Y)], R_full route). Targets with c=.02708374: rho^3=exp(−3Λln1/s−3c). p1 (n1 Λ=.23411318): rho3=.609672895; root M_A=M_B=.709737283, ratio1.164128. At p1^3/p1^k intermediate prefix where future symbols all5: each C_j=1, M_A=M_B=1; positive probability example triple x2=x3=x4=5 prob .027384 at p1^3 (w4 count>1=7,prob.1591 overall); ratio to rho3=1.640223828 max overall. V1 fails for points p1³,p1⊗p2,p2,p*,S20,S62,S65 (C expectation and C path), ratios up1.64; K-path V1 fails additionally H,Hdef,HxH, max K path ratio at H .74525/.58785=1.26776. V=1 insufficient; no constant rho contraction with V1. This does NOT refute R_rep/R_full averages (p1 root Rrep=.2049999>0; root means reduce) nor entropy gap/Theta; only V1 Bellman step. No R_full≤0 found.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED V=1 BELLMAN CONTRACTION POINTWISE: P1 PREFIXES MAX RATIO1.640224; V1 FAILS MANY CANDIDATES; ROOT/AVERAGE R_REP/R_FULL STILL POSITIVE; NOT A TRMI/THETA COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Naive Bellman contraction with V=1 is REFUTED at positive-probability prefixes. Three-step operators: A uses C_{i+1}C_{i+2}C_{i+3} (tower bounds E[Z]=R_rep route); B uses q_{i+1}(Y)...q_{i+3}(Y) (tower at root gives C_full=E_q[K_x(Y)], R_full route). Targets with c=.02708374: rho^3=exp(−3Λln1/s−3c). p1 (n1 Λ=.23411318): rho3=.609672895; root M_A=M_B=.709737283, ratio1.164128. At p1^3/p1^k intermediate prefix where future symbols all5: each C_j=1, M_A=M_B=1; positive probability example triple x2=x3=x4=5 prob .027384 at p1^3 (w4 count>1=7,prob.1591 overall); ratio to rho3=1.640223828 max overall. V1 fails for points p1³,p1⊗p2,p2,p*,S20,S62,S65 (C expectation and C path), ratios up1.64; K-path V1 fails additionally H,Hdef,HxH, max K path ratio at H .74525/.58785=1.26776. V=1 insufficient; no constant rho contraction with V1. This does NOT refute R_rep/R_full averages (p1 root Rrep=.2049999>0; root means reduce) nor entropy gap/Theta; only V1 Bellman step. No R_full≤0 found.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/PHASE19_BRIEF.md
  - runs/phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json
  - runs/phase19/pod_e_entropy/members/c7-e-w4/outputs/prefix_multipliers.log
  - runs/phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json
- **Laws checked:**
  - rho^3=exp(−3Λln1/s−3c) with c=.02708374
  - p1 future all5 prefix C=1 each => M=1>rho3; positive prob
  - V1 failures are pointwise/path not average; root R_rep/Rfull positive
- **Exact checks / receipts:**
  - Read w2 summary max_M_ratio1.640223813, fail lists; w4 log detailed p1³ max1/prob.027384/ratio1.640224; w3 p1_product_failure max multiplier1.0 ratio1.6402228; HxH ratio1. Valid refutation of V1 contraction; no counterexample to R bounds.
- **Proof gaps:**
  - V1 insufficient; state-dependent potential needed; no uniform contraction/proof; no R_full≤0.
- **Prior-art note:**
  - Phase19 Bellman wildcard; Pod E w2/w3/w4.

### E19-02 — Canonical potential equivalence: W_A(pi)=E[∏_{j>i}C_j|pi] satisfies T_A W_A=W_A (eigenvalue1); W_B(pi)=E[∏_{j>i}q_j(Y_j)|pi] satisfies T_B W_B=W_B. Scaled V=W/ρ^{n-i} satisfies T V=ρ³ V exactly. At root V(root)=W(root)/ρ^n: W_A(root)=E[Z] (root coinciding with M_A=E Z at n=3, not always C_full), W_B(root)=C_full. A super-solution V>0 with terminal V≥1 (or boundary) and T V≤ρ³ V iterated to leaves gives E_q[product]≤V(root)ρ^n; root≤1 is exactly desired target. Thus arbitrary Bellman LP potential with root≤1/terminal≥1 is equivalent to proving the bound, not an independent shortcut; existence open, no proof/no counterexample. Root M_A=E Z vs M_B=C_full coincide at p1,H,uniform, HxH etc but differ p2 (.6174995 vs .6129735), p1⊗p2, S62/S65/p*/S20; must not conflate A and B. No Rfull≤0 found; HxH W/rho ratio1 saturation.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BELLMAN EQUIVALENCE/OBSTRUCTION: CANONICAL SCALED POTENTIAL EXACT EIGENVALUE; BELLMAN LP NOT INDEPENDENT OF TARGET; A/B ROOT DISTINCTION; NO PROOF/NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Canonical potential equivalence: W_A(pi)=E[∏_{j>i}C_j|pi] satisfies T_A W_A=W_A (eigenvalue1); W_B(pi)=E[∏_{j>i}q_j(Y_j)|pi] satisfies T_B W_B=W_B. Scaled V=W/ρ^{n-i} satisfies T V=ρ³ V exactly. At root V(root)=W(root)/ρ^n: W_A(root)=E[Z] (root coinciding with M_A=E Z at n=3, not always C_full), W_B(root)=C_full. A super-solution V>0 with terminal V≥1 (or boundary) and T V≤ρ³ V iterated to leaves gives E_q[product]≤V(root)ρ^n; root≤1 is exactly desired target. Thus arbitrary Bellman LP potential with root≤1/terminal≥1 is equivalent to proving the bound, not an independent shortcut; existence open, no proof/no counterexample. Root M_A=E Z vs M_B=C_full coincide at p1,H,uniform, HxH etc but differ p2 (.6174995 vs .6129735), p1⊗p2, S62/S65/p*/S20; must not conflate A and B. No Rfull≤0 found; HxH W/rho ratio1 saturation.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json
  - runs/phase19/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json
- **Laws checked:**
  - T_A W_A=W_A,T_B W_B=W_B; scaled V gives equality rho3
  - root W_A=E[Z], W_B=C_full; root/rho^n≤1 equivalent target
  - super-solution terminal>=1 root<=1 implies product bound; not independent
- **Exact checks / receipts:**
  - Read w3 theory/root table/HxH and w2 summary; root values p1 .709737 vs rho3 .609673; p2 A .6174995,B .6129735; HxH ratio1; theory correct. No proof/counterexample; valid equivalence/obstruction.
- **Proof gaps:**
  - Existence of super-solution/root≤1 equivalent to open R_full/R_rep bound; V1 insufficient; no uniform proof.
- **Prior-art note:**
  - Phase19 Pod E w2/w3.

### E19-03 — Pod E Bellman numerical coverage: w2 11 points max ratios overall; min R_full H .0812512111; V1 fail lists as E19-01; no R_full≤0, no accumulated path giving negative bound. w4 13 rows/prefix multipliers: H all windows mean=.587847 maxratio1; p1³ mean.357514 min.048494 max1 ratio1.640224 count>1=7 prob.1591; p1⊗p2 max.868401 ratio1.358701; uniform ratio.131395; S62 max1 ratio1.403641; S65 max1 ratio1.418697; p* max1 ratio1.322986; Hdef .918173; p1⁴/p1⁶ ratios1.640224 multiple windows; p2² max.868401 ratio1.327009; S20² max.954215 ratio1.302272; HxH all windows ratio1. Pointwise failures widespread, averages positive. Bellman contraction not proven with any explicit normalized V; no cycle giving Rfull≤0 found; no uniform proof/no counterexample to R bounds.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE BELLMAN NUMERICS: POINTWISE V1 FAILS UP1.64; AVERAGES/ROOT POSITIVE; H/HXH SATURATE; NO UNIFORM CONTRACTION PROOF/NO RFULL≤0  |  **Auditor:** c7-v-w4
- **Claim:** Pod E Bellman numerical coverage: w2 11 points max ratios overall; min R_full H .0812512111; V1 fail lists as E19-01; no R_full≤0, no accumulated path giving negative bound. w4 13 rows/prefix multipliers: H all windows mean=.587847 maxratio1; p1³ mean.357514 min.048494 max1 ratio1.640224 count>1=7 prob.1591; p1⊗p2 max.868401 ratio1.358701; uniform ratio.131395; S62 max1 ratio1.403641; S65 max1 ratio1.418697; p* max1 ratio1.322986; Hdef .918173; p1⁴/p1⁶ ratios1.640224 multiple windows; p2² max.868401 ratio1.327009; S20² max.954215 ratio1.302272; HxH all windows ratio1. Pointwise failures widespread, averages positive. Bellman contraction not proven with any explicit normalized V; no cycle giving Rfull≤0 found; no uniform proof/no counterexample to R bounds.
- **Evidence files:**
  - runs/phase19/pod_e_entropy/members/c7-e-w1/outputs/prefix_bellman.json
  - runs/phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json
  - runs/phase19/pod_e_entropy/members/c7-e-w4/outputs/prefix_multipliers.json
- **Laws checked:**
  - w2/w4 finite prefix enumeration; pointwise max vs expected root; H2/HxH saturation ratio1
  - no negative accumulated bound/path reported
- **Exact checks / receipts:**
  - Read w2 summary and w4 log/JSON; values consistent; max ratio1.640224; H/HxH saturate1; no Rfull≤0. Valid finite/negative.
- **Proof gaps:**
  - No explicit super-solution normalized; V1 fails; uniform proof absent; no counterexample to Rfull.
- **Prior-art note:**
  - Phase19 Pod E w1/w2/w4/w5.

### S19-01 — Tangent cubic reduction of R_full valid but no global proof: ln C≤ln C0+C/C0−1 => R_full=−lnC−T≥1−lnC0−C/C0−T=:L_C0; equality C=C0. Correct scaled formula Q_correct=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a; target term m²T=m ln1/u Σ...; assigned formula m²/C0 sum and missing m on target was mis-normalized (w4/w1/w2 README text still stale; w2 numerics correctly use normalized L=1−lnC0−Cfull/C0−target). Q is cubic in p, nonconvex. Single C0: H interval [.4029088457,.9055896380]; intervals for H,uniform,p1³,H×H,p_outer intersect [.4029088457,.4058243663]; maximin C0*=.4048817487 min L=.0022247375>0 finite five-point test. No universal C0: n6 uniform6 C=.00228768 and p_outer C=.01753829 intervals disjoint from H ([.010293,1.0243], [.003699,.405824]); Q at C_H/Cstar negative (−.331/−.438 etc) although Rfull positive 2.11/2.185; fixed C0 cannot prove all P_n. No SOS/moment SDP certificate obtained (w2 none; no PSD/rational dual). P3 SLSQP/random scans Q>0 but finite; no proof/no counterexample.

- **Pod/source:** S  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID TANGENT REDUCTION/CONDITIONAL + NORMALIZATION CORRECTION; FIXED-C0 OBSTRUCTED AT N6 KNOWN POINTS; FIVE-POINT POSITIVE MARGINS ONLY; NO SOS/GLOBAL PROOF; NO RFULL COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Tangent cubic reduction of R_full valid but no global proof: ln C≤ln C0+C/C0−1 => R_full=−lnC−T≥1−lnC0−C/C0−T=:L_C0; equality C=C0. Correct scaled formula Q_correct=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a; target term m²T=m ln1/u Σ...; assigned formula m²/C0 sum and missing m on target was mis-normalized (w4/w1/w2 README text still stale; w2 numerics correctly use normalized L=1−lnC0−Cfull/C0−target). Q is cubic in p, nonconvex. Single C0: H interval [.4029088457,.9055896380]; intervals for H,uniform,p1³,H×H,p_outer intersect [.4029088457,.4058243663]; maximin C0*=.4048817487 min L=.0022247375>0 finite five-point test. No universal C0: n6 uniform6 C=.00228768 and p_outer C=.01753829 intervals disjoint from H ([.010293,1.0243], [.003699,.405824]); Q at C_H/Cstar negative (−.331/−.438 etc) although Rfull positive 2.11/2.185; fixed C0 cannot prove all P_n. No SOS/moment SDP certificate obtained (w2 none; no PSD/rational dual). P3 SLSQP/random scans Q>0 but finite; no proof/no counterexample.
- **Evidence files:**
  - runs/phase19/pod_s_spectral/w4_tangent_theory/README.md
  - runs/phase19/pod_s_spectral/w4_tangent_theory/outputs/01_C0_tangent.json
  - runs/phase19/pod_s_spectral/w1_cubic_reduction/scripts/q_lib.py
  - runs/phase19/pod_s_spectral/w2_sos_moment/README.md
- **Laws checked:**
  - ln tangent inequality; Q cubic; equality at C0=Cfull
  - five-point intersection; n6 intervals disjoint proves fixed single C0 tangent approach cannot cover known points, not Rfull failure
  - no SOS certificate; w2 README formula stale vs correct normalized numerics
- **Exact checks / receipts:**
  - Read w4/w1/w2 outputs; correct formula and numeric normalized L verified: at H C0=C_H L=Rfull .0812512111; C0* .40488175 min .00222474; n6 uniform6/p_outer Q negative at H C0 while Rfull positive; w2 reports no SOS. Valid conditional/finite; no global proof.
- **Proof gaps:**
  - No universal cubic inequality/SOS; no single C0 covers P_n; nonconvex; no all-n proof; no Rfull≤0.
- **Prior-art note:**
  - Phase19 Pod S w1/w2/w4.

### S19-02 — Pod S finite Q_C0 scans: at C0_H=.58784718, 15 random P3 vertices all Q_C0H>0 min .332495; 60 mixtures all Q>0 min .369073; coset lines Q min at endpoints H .0812512111, max at t=.5 .4272, no dip below H; known H,p1,p2,p1³ etc Q_C0H positive except Q_at1 negative at H (−.037884). At C0*=C0star, min over samples Q=.002224761>0, active H/p_outer known; P3 min search H positive .0812512 at C_H, .0757234 at Cstar; 30 random P3 vertices min .319363. No P3 Q<0 for tested C0; no Rfull≤0. n6 uniform6/p_outer intervals disjoint from H and Q negative at C_H/Cstar only shows those C0 fail as universal tangent lower bounds (not Rfull negative). No global proof; no SOS/convexity; no counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE Q_C0 SCAN NEGATIVE FOR RFULL (NO Q<0 P3 AT TESTED C0; NO RFULL≤0); FIXED-C0 OBSTRUCTION AT N6; NO GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S finite Q_C0 scans: at C0_H=.58784718, 15 random P3 vertices all Q_C0H>0 min .332495; 60 mixtures all Q>0 min .369073; coset lines Q min at endpoints H .0812512111, max at t=.5 .4272, no dip below H; known H,p1,p2,p1³ etc Q_C0H positive except Q_at1 negative at H (−.037884). At C0*=C0star, min over samples Q=.002224761>0, active H/p_outer known; P3 min search H positive .0812512 at C_H, .0757234 at Cstar; 30 random P3 vertices min .319363. No P3 Q<0 for tested C0; no Rfull≤0. n6 uniform6/p_outer intervals disjoint from H and Q negative at C_H/Cstar only shows those C0 fail as universal tangent lower bounds (not Rfull negative). No global proof; no SOS/convexity; no counterexample.
- **Evidence files:**
  - runs/phase19/pod_s_spectral/w3_bb_counterexample/outputs/01_qc0_scan.json
  - runs/phase19/pod_s_spectral/w3_bb_counterexample/outputs/02_dual_intervals.json
  - runs/phase19/pod_s_spectral/w5_phase19_audit/outputs/tangent_audit.json
- **Laws checked:**
  - finite vertex/mixture/coset scans only; Q_C0 is a lower bound only when C0 fixed; negative Q_C0 not Rfull negative
  - no P3 Q<0 at tested C0; no Rfull<=0
- **Exact checks / receipts:**
  - Read w3 scan/dual intervals; min values match; H/p_outer interval endpoints; no negative Q at C0H for samples; no Rfull negative. Valid finite negative.
- **Proof gaps:**
  - Finite sampling; no universal C0/SOS; no global proof; no counterexample.
- **Prior-art note:**
  - Phase19 Pod S w1/w3/w4/w5.

### S19-03 — Docs/overclaim audit: Pod E/S PHASE19_RESULTS roots absent at cutoff18:05:52; briefs + worker outputs present. Pod S w2 explicitly NO SOS/moment SDP certificate, no PSD/rational dual, degree-3 Q dense degree4 SOS 59,340 monomials obstruction; correctly no proof claim. w4 marks normalization discrepancy vs assigned formula; w1 correct Q_correct and calls Cstar arbitrary midpoint not w4 maximin; w3 scans finite. Pod E w3 distinguishes A C-operator vs B q-path operator and canonical super-solution equivalence; w2/w4 finite Bellman failure lists; w5 PTC report. No Pod A/L/T dirs; only Pod E/S/V. No Q_H² updates/carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; no Theta; corridor unchanged.

- **Pod/source:** S/E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: NO SOS/GLOBAL PROOF CLAIMED; NORMALIZATION/BELLMAN A-VS-B CORRECTLY FLAGGED; ROOTS ABSENT CUTOFF; NO MATERIAL OVERCLAIM; NO Q_H²/THETA  |  **Auditor:** c7-v-w4
- **Claim:** Docs/overclaim audit: Pod E/S PHASE19_RESULTS roots absent at cutoff18:05:52; briefs + worker outputs present. Pod S w2 explicitly NO SOS/moment SDP certificate, no PSD/rational dual, degree-3 Q dense degree4 SOS 59,340 monomials obstruction; correctly no proof claim. w4 marks normalization discrepancy vs assigned formula; w1 correct Q_correct and calls Cstar arbitrary midpoint not w4 maximin; w3 scans finite. Pod E w3 distinguishes A C-operator vs B q-path operator and canonical super-solution equivalence; w2/w4 finite Bellman failure lists; w5 PTC report. No Pod A/L/T dirs; only Pod E/S/V. No Q_H² updates/carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; no Theta; corridor unchanged.
- **Evidence files:**
  - runs/phase19/pod_s_spectral/w2_sos_moment/README.md
  - runs/phase19/pod_s_spectral/w4_tangent_theory/README.md
  - runs/phase19/pod_e_entropy/PHASE19_BRIEF.md
- **Laws checked:**
  - roots absent cutoff; worker docs honest finite/no proof/SOS none
  - no Q_H²/108/Theta overclaim; w2 README stale formula flagged w4/w1
- **Exact checks / receipts:**
  - Read worker READMEs/outputs; w2 no SOS claim; w4/w1 normalization correction; Pod E w3 theory correct; no roots; no other pods; no overclaim. Valid audit.
- **Proof gaps:**
  - No Bellman super-solution/SOS/universal C0 proof; roots pending; no Rfull≤0; no Theta.
- **Prior-art note:**
  - Phase19 Pod E/S.

### ALL19-01 — FINAL ANSWER phase19: NO complete proof of Theta(C7) exists in audited phase19 material. Naive V=1 Bellman contraction REFUTED pointwise: p1 future all5 prefixes C=1 each, max ratio1.6402238>1 over rho³=.6096729; V1 fails p1³,p1⊗p2,p2,p*,S20,S62,S65 etc; K-path fails H/Hdef/HxH ratio1.26776; but only V1 pointwise, not R_rep/R_full averages (root positive), not TRMI/Theta. Canonical W_A/W_B eigenvalue1; scaled V=W/ρ^{n-i} satisfies T V=ρ³V; root V=rootW/ρ^n≤1 iff target; arbitrary potential super-solution terminal≥1 root≤1 equivalent to bound, not shortcut. A operator C vs B q-path distinct roots E Z vs C_full; no proof/no Rfull≤0. Pod S tangent cubic L_C0 valid conditional; Q_correct normalization corrected vs assigned; five-point maximin C0*.40488175 min L.00222474>0 only finite; n6 uniform6/p_outer disjoint intervals so no universal C0; w2 NO SOS/moment certificate; finite P3 scans no Q<0/Rfull≤0. Roots Pod E/S absent cutoff; pods E/S/V only; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); BELLMAN V=1 REFUTED POINTWISE, CANONICAL SUPER-SOLUTION EQUIVALENT/OPEN; TANGENT C0 FINITE/NO SOS/NO GLOBAL; NO RFULL≤0; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase19: NO complete proof of Theta(C7) exists in audited phase19 material. Naive V=1 Bellman contraction REFUTED pointwise: p1 future all5 prefixes C=1 each, max ratio1.6402238>1 over rho³=.6096729; V1 fails p1³,p1⊗p2,p2,p*,S20,S62,S65 etc; K-path fails H/Hdef/HxH ratio1.26776; but only V1 pointwise, not R_rep/R_full averages (root positive), not TRMI/Theta. Canonical W_A/W_B eigenvalue1; scaled V=W/ρ^{n-i} satisfies T V=ρ³V; root V=rootW/ρ^n≤1 iff target; arbitrary potential super-solution terminal≥1 root≤1 equivalent to bound, not shortcut. A operator C vs B q-path distinct roots E Z vs C_full; no proof/no Rfull≤0. Pod S tangent cubic L_C0 valid conditional; Q_correct normalization corrected vs assigned; five-point maximin C0*.40488175 min L.00222474>0 only finite; n6 uniform6/p_outer disjoint intervals so no universal C0; w2 NO SOS/moment certificate; finite P3 scans no Q<0/Rfull≤0. Roots Pod E/S absent cutoff; pods E/S/V only; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase19/pod_v_verify/c7-v-w4/submission.md
  - runs/phase19/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - V1 Bellman failure pointwise not average; canonical super-solution equivalence
  - tangent cubic valid/C0 obstruction/no SOS; no Rfull<=0; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Read Pod E w2/w3/w4 Bellman outputs, Pod S w1/w2/w3/w4/w5 tangent outputs; V1 max ratio1.640224 and fixed-C0 intervals verified from outputs; w2 no SOS; no negative R_full; roots absent; no complete proof; no Theta.
- **Proof gaps:**
  - Uniform super-solution/Bellman contraction; SOS/universal cubic; Rfull≤0 absence proof; Q_H² alpha/code; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase17-18 Rfull/RJ; phase19 Pod E/S.

### P19-BELLMAN — Wildcard three-coordinate Bellman contraction E[C_{i+1}C_{i+2}C_{i+3}V(next)|prefix]<=rho^3 V(prefix) uniform, seek rho,V or positive-probability cycle/path violating R_full.

- **Pod/source:** Pod E w1-w5 (root absent poll) + my audit of w3/PTC/w4  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM FOR V=1 UNIFORM POINTWISE BELLMAN CONTRACTION; CANONICAL POTENTIALS TRIVIAL/HARMONIC, BELLMAN LP CIRCULAR/EQUIVALENT TO TARGET; NO VALID UNIFORM CONTRACTION PROOF; NO COUNTEREXAMPLE TO R  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard three-coordinate Bellman contraction E[C_{i+1}C_{i+2}C_{i+3}V(next)|prefix]<=rho^3 V(prefix) uniform, seek rho,V or positive-probability cycle/path violating R_full.
- **Laws checked:**
  - operators
  - V1_refuted
  - potentials
  - scope
- **Exact checks / receipts:**
  - V=1 pointwise fails p1³ x=(5,5,5) prob.027384 M=1>rho³.609673 ratio1.640223; also p1⁴/6,p1xp2,S62,S65,p*,p2²; H/H×H ratio1
  - A bounds E[Z]/R_rep; B bounds C_full/R_full; conflating invalid; canonical W_A/W_B harmonic eigenvalue1/scaled exact; normalized supersolution equivalent to target
  - no explicit strict V/root<=1 proof; no cycle/negative R; no Theta claim
- **Proof gaps:**
  - no admissible explicit potential V/rho with strict contraction root<=1; arbitrary Bellman LP/SOS equivalent; A-vs-B conflation must be fixed; no all-n proof
- **Prior-art note:**
  - Bellman/tower/Markov standard; wildcard unspecified V/rho; Pod E w3 formalization
- **Notes:**
  - V=1 pointwise fails p1³ x=(5,5,5) prob.027384 M=1>rho³.609673 ratio1.640223; also p1⁴/6,p1xp2,S62,S65,p*,p2²; H/H×H ratio1
  - A bounds E[Z]/R_rep; B bounds C_full/R_full; conflating invalid; canonical W_A/W_B harmonic eigenvalue1/scaled exact; normalized supersolution equivalent to target
  - no explicit strict V/root<=1 proof; no cycle/negative R; no Theta claim

### P19-POLY-SOS — Polynomial/SOS certificate claims: tangent cubic Q_C0, fixed C0, SOS/moment SDP global proof of R_full>=0.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL/NEGATIVE: TANGENT CUBIC CORRECT; C0*=~.40488 MAKES ALL KNOWN BENCHMARKS INCL UNIFORM6 POSITIVE, SO KNOWN POINTS DON'T REFUTE FIXED-C0 TANGENT; BUT NO ALL-P_N PROOF/SOS/MOMENT CERTIFICATE OBTAINED; GLOBAL GAP REMAINS  |  **Auditor:** c7-v-w5
- **Claim:** Polynomial/SOS certificate claims: tangent cubic Q_C0, fixed C0, SOS/moment SDP global proof of R_full>=0.
- **Laws checked:**
  - normalization
  - fixedC0_obstruction
  - SOS_status
- **Exact checks / receipts:**
  - correct tangent Q normalization; w4/w1 flag task formula; w2 code matches
  - H interval[.40291,.90559]; C_H/Midpoint fail uniform6/p_outer, but maximin C0*=.40488175 makes H,p_outer,uniform6,H×H,uniform3,p1³ all Q>=0 (uniform6+.03989162,H+.00222474,p_outer+.00222481,H×H+.15059173); known points do NOT refute fixed-C0 tangent; only no all-P_n proof/SOS. C_H: uniform6−.33122,p_outer−.35716; midpoint: H×H−.00399,uniform6−.43785,p_outer−.46116.
  - no SOS/PSD/dual certificate; no global proof; Cstar midpoint corrected; p1³ corrected
- **Proof gaps:**
  - SOS SDP not run/size obstruction; p_x>=0 multipliers; nonproduct P6 not covered; P3 global proof absent; fixed C0* only finite known benchmark maximin, not all-P_n theorem; no counterexample to R_full
- **Prior-art note:**
  - -ln tangent/SOS classical; p_x simplex positivity; internal cubic Q
- **Notes:**
  - correct tangent Q normalization; w4/w1 flag task formula; w2 code matches
  - C_H/midpoint fail uniform6/p_outer, but C0*=.40488175 makes H,p_outer,uniform6,H×H,uniform3,p1³ all positive (uniform6+.03989162,H/p_outer+.0022247); known points do NOT refute fixed-C0 tangent
  - no SOS/PSD/dual certificate; no global proof; Cstar midpoint corrected; p1³ corrected

### P19-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.
- **Laws checked:**
  - alpha
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - R_full/R2 nonordering normalized example; raw4.439 invalid; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/R_full
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - R_full/R2 nonordering normalized example; raw4.439 invalid; no Pod T

### P19-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; V=1 pointwise p1³ failure vs w3 averaged claim; A/B conflation; potential circularity
  - Q normalization/w2 README, Cstar midpoint/p1³ corrected; no SOS; fixed C0 obstructions
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; V=1 pointwise p1³ failure vs w3 averaged claim; A/B conflation; potential circularity
  - Q normalization/w2 README, Cstar midpoint/p1³ corrected; no SOS; fixed C0 obstructions
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_cubic_reduction/README.md`, `pod_s_spectral/w1_cubic_reduction/outputs/summary.json`, `pod_s_spectral/w1_cubic_reduction/submission.md`, `pod_s_spectral/w2_sos_moment/README.md`, `pod_s_spectral/w2_sos_moment/submission.md`, `pod_s_spectral/w3_bb_counterexample/README.md`, `pod_s_spectral/w3_bb_counterexample/submission.md`, `pod_s_spectral/w4_tangent_theory/README.md`, `pod_s_spectral/w4_tangent_theory/submission.md`, `pod_s_spectral/w5_phase19_audit/README.md`, `pod_s_spectral/w5_phase19_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE19_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase18.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase18.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase19_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase19_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase19_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

