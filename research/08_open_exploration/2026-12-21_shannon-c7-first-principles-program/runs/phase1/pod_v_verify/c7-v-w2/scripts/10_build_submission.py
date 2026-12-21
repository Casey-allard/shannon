#!/usr/bin/env python3
"""Build c7-v-w2 submission.json (audited Pod S candidates)."""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "submission.json")
P = "runs/phase0/pod_s_spectral/"

C = []


def add(**kw):
    kw.setdefault("pod", "pod_s_spectral")
    kw.setdefault("claims_solution", False)
    C.append(kw)


add(
    id="S0-WEIGHTED-C5-REDUCTION",
    title="Recorded weighted-C5 / type-adaptive strict-branch reduction (S0)",
    claim="There is a full-support P with C(C5,P) < lambda(C5,P); equivalently Theta_w(C5,P*)<vartheta_w(C5,P*). By Step-19 Thm D2 and Vrana's G-join formula this implies Theta(C7)<vartheta(C7).",
    files=[P + "LEDGER.md", P + "CALIBRATION.md", P + "w3_entropy_type/outputs/01_marton_lambda.json",
           P + "w1_weighted_c5/outputs/02_weighted_theta.json", P + "w1_weighted_c5/outputs/03_exact_weighted_alpha.json"],
    laws_checked=["REDUCTION IMPLICATION (recorded): C(C5,P)<lambda(C5,P) => Theta_w(C5,P)<vartheta_w(C5,P) => Theta(C7)<theta(C7)",
                  "constants: alpha_w=367, alpha_w^2=134753, alpha_w^3=49475407, theta_w=367.5885577389, lambda(C5,p*)=0.1417522471, H(p*)=0.7460183049",
                  "definition/convention of lambda(C5,P): orthonormal reps orthogonal on NONadjacent pairs; lambda = H(P)+max_{x in TH_edges(C5)} sum P_i log x_i"],
    exact_checks=["my 00/01: alpha(C5[q])=367 (maximizers {0,2},{0,3},{1,4}), diagonal alpha_w^2=134753, MILP alpha_w^2=134753, alpha_w^3=49475407 optimal, max(alpha_w,|q|/2)=371; theta_w=367.5885577937 in recorded bracket [367.588537328,367.589300180]; H(p*)=0.746018304489, lambda(C5,p*)=0.141752247364 (record 0.141752247105)",
                 "my 05 independent SDP: lambda(C5,U)=0.8047189531=log sqrt5, P2=0.7599959542, p*=0.1417522466, q/742=0.1935231812; identity lambda(C5,P)+lambda(C5bar,P)=H(P) residual <=6.4e-9; Vrana G-join lambda(p*)+p*.log q=log theta_w residual 5.7e-10",
                 "w3 01_marton_lambda matches record (U 0.8047189562, P2 0.7599959553, p* 0.1417522586; weighted theta identity residual 8.9e-16)",
                 "w1 03 MILP: alpha_w^2=134753 optimal, alpha_w^3=49475407 optimal with verified witnesses (agrees with my independent HiGHS runs)"],
    verdict="PRIOR_ART",
    proof_gaps=["The strict gap C(C5,P)<lambda(C5,P) for ONE non-uniform full-support P is OPEN for every P (Tuncel et al. 2009; Charpenay-Le Treust-Roumy 2023/25). Pod S does not close it.",
                "All finite-level n<=4 screens (w1 explore_theta_prime / explore_lasserre2, not yet reported) are laboratory data only per Vrana Prop 3.4 and W-01."],
    prior_art=["Step 19 Thm D2 pentagon sandwich; Step 21 spectral_synth S1 Bridge A (research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:110-130); W-01 README research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md"],
    notes=["This entry is the recorded open core, not a new object. Pod S correctly labels it OPEN-REDUCED.",
           "Doc defects in Pod S CALIBRATION.md table: P2 lambda listed 0.7898300906 ('matches record .78983') is WRONG: it is H(P2)-lambda = lambda(C5bar,P2); recorded lambda(C5,(2,2,1,1,1)/7)=0.759996 (memory/WORKING_STATE.md:25) and w3's correct value is 0.7599959553. Also 'P*=q/742=(0.7009...)' mislabels the vector: q/742=(0.483827,0.025606,0.010782,0.010782,0.469003), p* is the theta gradient type. Chain 'y<=f(C5)<=7/3' is wrong in the middle (c can be 5/2). See README doc_issues."],
)

add(
    id="S1-TYPE-FRACTIONAL-HAEMERS",
    title="Type-refined fractional Haemers b_n^F(P) (T1a) as gap candidate",
    claim="b_n^F(P)=(1/n)log H_f^F(C5^{boxtimes n}[T_P^n]) could dip below lambda(C5,P) at a type near p*.",
    files=[P + "LEDGER.md"],
    laws_checked=["normalization: H_f^F(G)>=alpha(G) (valid upper bound); strong-product submultiplicative; uniform-C5 calibration H_f(C5)=5/2 vs sqrt5"],
    exact_checks=["prior record re-read: W-01 all 15 n=2 types H_f^F=alpha; nearest type equality 0=0; 5 strict deficits are finite-level only (edgeless pair types, C=H=log2)",
                 "H_f(C5)=5/2>sqrt5 (Lean fracHaemers_oddCycle k=2); H_f(C5^2)>=21/4>5; fractional clique cover surrogate 25/4; H_f^F(P*)=371=max(367,371)>theta_w",
                 "Vrana G-join check: log 371 - p*.log q = 5.916202-5.765212 = 0.150990 > lambda(p*)=0.141752 (computed from my 05 p*.log q)"],
    verdict="PRIOR_ART",
    proof_gaps=["Relaxation fails the mandatory exact uniform-C5 calibration (G1): H_f(C5)=5/2 != sqrt5; logical kill recorded in W-01."],
    prior_art=["research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md (closed; logical kill); H22-001; Step-21 S1 T1a"],
    notes=["Pod S LEDGER S1 correctly records PRIOR-CLOSED / KILLED. No new claim."],
)

add(
    id="S2-FIXED-TYPE-THETA-DELSARTE",
    title="Ordinary fixed-type theta / Delsarte type-LP / weighted HTS / theta* / minrank*",
    claim="Fixed-type LP/SDP or weighted HTS/theta*/minrank* could separate below lambda at a type near p*.",
    files=[P + "LEDGER.md", P + "w1_weighted_c5/scripts/explore_theta_prime.py", P + "w1_weighted_c5/scripts/explore_lasserre2.py"],
    laws_checked=["theta_w-tightness of ordinary Delsarte type-LP; fixed-type theta limit via Vrana Prop 3.4 = e^lambda; finite-level dips are not asymptotic gaps"],
    exact_checks=["prior record: unweighted C5 Delsarte type-LP = sqrt5^n for n<=7; P=(2,1,1,1,1)/6 lambda=.780355, e^{6lambda}=108, theta_n=45.0003; P=(2,2,1,1,1)/7 lambda=.759996, e^{7lambda}=204.3781, theta_n=104.9995; ratio .51 at n=2; nth-root limit e^lambda",
                 "w1 explore_theta_prime.py enumerates n<=4 exact-type graphs computing theta and theta' (no output/claim file yet); explore_lasserre2.py is a finite-level Lasserre-2 probe (no output/claim file yet)"],
    verdict="PRIOR_ART",
    proof_gaps=["All theta_w-tight (Step 19 Prop H; spectral_synth S1); finite-type LP cannot see p* (first positive-lambda rational type n=23, WORKING_STATE:24)."],
    prior_art=["memory/WORKING_STATE.md:24-25; research/08_open_exploration/2026-12-18_trackw-smalltype-lp; Step-21 spectral_synth; H22-001"],
    notes=["If w1's n<=4 theta'/Lasserre-2 scripts are later reported, any finite-level dip must NOT be quoted as a Theta bound: the nth-root limit for fixed-type theta is e^{lambda} (Vrana Prop 3.4), equal to Marton, not below."],
)

add(
    id="S3-OP-TRACIAL-QUANTUM-RENYI",
    title="O_p / tracial / quantum / Renyi / Petz-Renyi functionals",
    claim="A quantum/tracial/Renyi entropy point could lie below theta(C7).",
    files=[P + "LEDGER.md"],
    laws_checked=["admissibility window L6; known-point list all f(C7)>=theta(C7)"],
    exact_checks=["prior screens (Step-21 spectral_synth Sec.2): O_p locks at chibar_f=3.5; tracial Schatten-Lp>=theta; tracial Haemers=3.5; Petz-Renyi theta_alpha>=theta (nondecreasing, theta_0=theta); tensor pullbacks>=H_f=3.5"],
    verdict="PRIOR_ART",
    proof_gaps=["No known quantum/Renyi point enters the window (all >=theta)."],
    prior_art=["research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md Sec.2; WORKING_STATE.md:17"],
    notes=["Pod S correctly does not retry these. No new claim."],
)

add(
    id="S4-VRANA-CORNER-FRAMEWORK",
    title="Vrana convex-corner framework (C1-C4); crossed corner TH-target",
    claim="A tensor-compatible corner functor C_f with C_f(C7) strictly larger than TH and C_f(C7bar) strictly smaller would give a new window point.",
    files=[P + "LEDGER.md", P + "w2_graphlimit_corner/submission.md"],
    laws_checked=["C1 C_f(K1)=[0,1]; C2 tensor inclusions; C3 disjoint-union direct sum; C4 hom pullback; f(G)>=alpha(G); G1 C5 gate"],
    exact_checks=["framework reorganization only: no concrete crossed corner constructed by Pod S; prior FRAC/QSTAB/C_loc/F_t candidates all fail exact axioms as recorded"],
    verdict="PRIOR_ART",
    proof_gaps=["No concrete new corner exists yet; (C2) right inclusion and tensor compatibility are the missing lemmas."],
    prior_art=["Vrana arXiv:1903.01857 Thm 5.10; Step-21 spectral_synth S4; curvature-asymmetry notes research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md"],
    notes=["Framework is standard/prior; an open search target, not a candidate object."],
)

add(
    id="S5-FT-COMPLEMENT-REFLECTION",
    title="Complement-reflection refinement F_t=(1-t)F_theta(G)+tF_theta(Gbar)",
    claim="A complement-reflection entropy could enter the window.",
    files=[P + "LEDGER.md"],
    laws_checked=["P3 normalization on Kbar_2; universal perfect-graph value"],
    exact_checks=["prior refutation: f_t(Kbar_2)=2^{1-t}!=2; f_t(P6)=2^t 3^{1-t}<3=alpha(P6) for t>0"],
    verdict="PRIOR_ART", proof_gaps=["Refuted prior; not a spectral point for t>0."],
    prior_art=["theory_convex_corner.md:15 (curvature-asymmetry)"], notes=["Pod S correctly records killed."],
)

add(
    id="S6-CLOC-SATURATION",
    title="Induced-perfect-subgraph saturation corner C_loc",
    claim="C_loc could be a new corner.",
    files=[P + "LEDGER.md"],
    laws_checked=["normalization f(C5)>=sqrt5; C2 product condition on C5^2"],
    exact_checks=["prior refutation: f(C5)=2<sqrt5; f(C7)=3<Theta_lo; (1/2 1)o(1/2 1)=1/4 1_25 not in C_loc(C5^2)"],
    verdict="PRIOR_ART", proof_gaps=["Refuted prior."], prior_art=["theory_convex_corner.md:19"], notes=["Correctly recorded killed."],
)

add(
    id="S7-FRAC-QSTAB-CORNERS",
    title="FRAC(G) / QSTAB(G) as convex corners",
    claim="Fractional stable-set polytope corners give an entropy functional.",
    files=[P + "LEDGER.md"],
    laws_checked=["normalization f(C7)>=alpha(C7)=3; C2/C4"],
    exact_checks=["prior: uniform entropy gives f(C7)=2<3; violates C2/C4"],
    verdict="PRIOR_ART", proof_gaps=["Refuted prior."], prior_art=["Step-21 spectral_synth S4 calibration trap"], notes=["Correctly recorded killed."],
)

add(
    id="S8-PHI-T-QUADRATIC",
    title="Lead quadratic functional phi_t(G)=1/min_{x in simplex} x^T(I+tA_G)x",
    claim="phi_t(G) with t=4/7 gives phi(C7)=3.29508<theta and could be a monotone multiplicative graph parameter / Theta upper bound.",
    files=[P + "lead/scripts/test_qt.py", P + "lead/outputs/test_qt_outputs.json", P + "LEDGER.md"],
    laws_checked=["L0 well-defined (t>=0: Q=I+tA; q in (0,1]); L1 F>=alpha: PROVED for all t>=0 (uniform x on max independent set gives q<=1/alpha)",
                  "L2 cohomomorphism monotonicity: FAILS for every t!=1",
                  "L3 strong-product submultiplicativity: FAILS at t=0.75 (C5^2); logically FALSE at t=0.6 (value below certified Theta_lo); NOT refuted at t=4/7 on any tested pair",
                  "L6 window: at t=4/7 x=201/61, y=140/61, c=7/3: c in [sqrt5,5/2], xy=7.562>7 passes scalar window but L2 fails",
                  "L7 G27: not needed after L2 failure"],
    exact_checks=["exact support-enumeration (n<=14) by my 06/09: phi_{4/7}(C7)=201/61=3.295081967213 (support {0,1,2,3,5}, x=(49,21,21,49,0,61,0)/201); phi_{4/7}(C5)=7/3; phi_{4/7}(C7bar)=140/61; phi_{4/7}(K3)=7/5; phi_{0.6}(C7)=101/31=3.258064516129 < Theta_lo=3.2588407547461085; phi_{0.75}(C5)=15/7, phi_{0.75}(C7)=22/7",
                 "L2 counterexamples: K3 and K1 are cohomomorphism-equivalent (K3 has no nonadjacent pair so K3->K1 cohom is vacuous; K1->K3 exists) hence any spectral point has f(K3)=f(K1)=1, but phi_{4/7}(K3)=7/5=1.4; also cohom P6->E3 exists (P6bar has 2-colouring {0,2,4},{1,3,5} -> hom P6bar->K2->K3) but phi_{4/7}(P6)=201/61=3.295>3=phi(E3) (lead's own P6 witness reproduced)",
                 "L3 at t=0.75: phi(C5^2)=5 > (15/7)^2=225/49=4.5918 (exact; lead's witness reproduced)",
                 "L3 at t=4/7 RESOLVED by Pod V lead's exact counterexample (lead/scripts/check_msquad47.py -> lead/outputs/msquad47_counterexample.json; prior p1a-w1 partial_counterexample), independently re-verified by me in outputs/11_S8_L3_counterexample_check.txt with Fraction arithmetic: G=C5[Kbar_2] (10 vertices, 20 edges) has q_{4/7}(G)=1/4 exactly (exhaustive 1023-support KKT enumeration, 368 interior candidates, 0 singular; witness support {0,1,4,5} uniform x=1/4), so phi(G)=4; the 20-point set {((t,f),(2t,g)): t in Z5, f,g in{0,1}} is exactly independent in G boxtimes G (0 edges among it), so uniform x gives q(G boxtimes G)<=1/20 and phi(G boxtimes G)>=20>16=phi(G)^2 (violation factor >=5/4). Hence L3 FAILS at t=4/7 too.",
                 "My earlier 07/08 search (140+373 random graph pairs |V|<=5, structured C5xC5,C5xC7,C7xC7,C5xK3/K4/K5,C7xK3/K5,C7^2xK2,C5^2xC5,C5^3) found no violation because it did not include the blow-up C5[Kbar_2] and its square; recorded here as a false-negative of random small-graph screening."],
    verdict="REFUTED",
    proof_gaps=["Not a spectral point (L2 fails for every t!=1); naive n=1 value is not an all-n Theta bound: L3 fails at t=0.75 (C5^2), at t=0.6 (value 101/31<Theta_lo, so L3 must fail somewhere), and at t=4/7 explicitly via G=C5[Kbar_2]: phi(G)=4 but phi(G^2)>=20>16=phi(G)^2 (lead receipt, independently re-verified).",
                "Minor precision note in LEDGER S8: phi_t is the n=1 member only of the Track-33 m_n(t)=min p^T(I+tA)^{tensor n}p family; phi_t(G^n) != m_n(t) for n>=2 since I+tA_{G^n}=(1-t)I+t(I+A)^{tensor n}."],
    prior_art=["Motzkin-Straus (t=1 gives phi_1=alpha exactly; alpha(C5^2)=5>4 so alpha itself fails L3); Track-33 m_n(s)/theta_COP(s) family (Pod E/C1); no prior sub-theta bound from this quadratic."],
    notes=["At t=1, phi_1=alpha (exact via Motzkin-Straus): L1/L2 hold, L3 fails on C5^2. At t=0 phi_0=|V| (fails L2).",
           "FULLY REFUTED: L2 (all t!=1) and L3 at t=4/7 via C5[Kbar_2] -> G^2 exact counterexample (5/4 violation); no residual doubt."],
)

add(
    id="S9-LEAKY-THETA-CORNER",
    title="Lead leaky theta corner C_eps (allow non-edge Gram overlaps <= eps)",
    claim="A small symmetric leak eps>0 in the orthonormal-representation corner could enlarge TH just enough to lower f(C7) below theta without over-killing C5.",
    files=[P + "lead/scripts/leak_corner.py", P + "LEDGER.md"],
    laws_checked=["G1 C5 gate: f(C5)>=sqrt5; spectral-point axiom C2/C4"],
    exact_checks=["lead's exact symmetric analysis: on C5 symmetric circulant Gram with edge entries a, non-edge overlaps eps, PSD iff 1+0.618a-1.618eps>=0 and 1-1.618a+0.618eps>=0; maximizing symmetric point gives radius=(sqrt5+2.764 eps)/5 so f(C5)=5/(sqrt5+2.764 eps)<sqrt5 for every eps>0",
                 "for eps=0, f(C5)=sqrt5 (theta corner); qualitative direction verified: enlarging the corner lowers f below Theta(C5), impossible for a spectral point"],
    verdict="REFUTED",
    proof_gaps=["Any eps>0 over-kills C5 (violates f(C5)>=Theta(C5)=sqrt5); graph-dependent leak has no defined multiplicative rule."],
    prior_art=["Same G1 gate as Step-21 calibration quartet; no prior leaky-corner sub-theta point."],
    notes=["Sound kill; I did not re-solve the leaky SDP myself (formula is lead's); the qualitative G1 violation is the decisive axiom check."],
)

add(
    id="S10A-NCRANK-FIT-COLLAPSE",
    title="Free-skew-field (noncommutative) Haemers fitting rank H_nc^F",
    claim="Allowing free-algebra polynomial fitting matrices and inner rank over the universal skew field could beat classical minrank on C7.",
    files=[P + "w4_beyond_closed/README.md", P + "w4_beyond_closed/outputs/ledger.json"],
    laws_checked=["validity alpha<=H_nc^F; submultiplicativity; normalization H_nc(K_n)=1,H_nc(Kbar_n)=n"],
    exact_checks=["Theorem 2.1 (w4): H_nc^F(G)=H^F(G) by generic scalar specialization of a fitting free-algebra matrix (valid proof: constant matrices give >=, generic point of M=BC gives <=); fractional/blowup version = H_f^F; C7 integer 4, fractional 7/2>theta(C7)",
                 "prior H_f^F(C7)=7/2 all fields (cycle21 A21.1)"],
    verdict="PRIOR_ART",
    proof_gaps=["Collapses exactly to ordinary/fractional Haemers; value 7/2>theta on C7."],
    prior_art=["Classical Haemers minrank; prior cycle21 A21.1; Cycle 28 linear-pencil analysis; w4's collapse theorem is a valid extension (not a new point)."],
    notes=["w4's collapse proof is correct; candidate killed."],
)

add(
    id="S10B-UNITARY-NORM-FITTING",
    title="Unitary-invariant / absolute / Frobenius / classical operator norm fitting",
    claim="A multiplicative matrix norm ||.|| with fitting parameter F(G)=inf{||M||: diag1, zero on nonedges} could bound Theta below theta.",
    files=[P + "w4_beyond_closed/README.md", P + "w4_beyond_closed/outputs/matrix_norm_fitting.json", P + "w4_beyond_closed/outputs/norm_multiplicativity.json"],
    laws_checked=["normalization/validity F(G)>=alpha(G) forces ||I_n||>=n; Kronecker multiplicativity of the norm; strong-product submultiplicativity of F"],
    exact_checks=["w4 Thm 3.1 (valid): unitary invariant multiplicative norm => F_||.||(G)=||I_n||=c_n for every n-vertex graph; validity requires c_n>=n; normalized Schatten p gives c_n=n^{1/p}, valid power form min||M||_{S_p}^p = n (graph-independent n)",
                 "nuclear-norm SDP on C5/C7 = n (5.0, 7.0) CLARABEL/SCS; identity attains n",
                 "l_inf->2 fitting F=min||M||^2 = n (C5=5, C7=7) via E_sign||Mx||_2^2=||M||_F^2>=n and identity",
                 "exact nonmultiplicativity witnesses verified by me: ||A||_{2->1}^2=11, ||B||^2=11, ||A(x)B||^2=129>121 (ratio 1.03253); ||H2||_{inf->1}=2, ||H2(x)H2||=8>4"],
    verdict="REFUTED",
    proof_gaps=["Fitting values are graph-independent n>=5 (C5) / n=7 (C7) — trivial, above theta; remaining norms not multiplicative."],
    prior_art=["Prior map: Schatten/operator/factorization norm fitting bounds mostly trivial (=|V| or >=theta); no new point."],
    notes=["NORMALIZATION TRAP in w4 outputs: F_root=sqrt(F) is NOT an alpha/Theta upper bound: F_root(C7)=sqrt7=2.64575<alpha(C7)=3. Only squared F (=7) is valid and trivial. w4 README correctly labels F_root only as a root of the squared parameter; do not quote sqrt7 as Theta bound."],
)

add(
    id="S10C-LPQ-NORM-FITTING",
    title="l_p->l_q operator norms with non-unitary norm fitting",
    claim="Classical l_p->l_q norms could be Kronecker multiplicative and give a sub-theta fitting bound.",
    files=[P + "w4_beyond_closed/outputs/norm_multiplicativity.json", P + "w4_beyond_closed/scripts/_explore_norms_more.py"],
    laws_checked=["Kronecker multiplicativity ||A(x)B||=||A||||B||; normalization ||I_k|| growth; F>=alpha"],
    exact_checks=["identity norms for p,q in {1,2,inf}: only (inf,1) grows as k, (2,1),(inf,2) as sqrt(k), rest 1; hence cannot bound alpha (w4)",
                 "exact nonmultiplicativity: l_inf->1 Hadamard ratio 2; l_2->1 and l_inf->2 ratio sqrt(129/121); my independent recomputation confirms all three",
                 "l_inf->2 and l_2->1 fitting F=min||M||^2=n (moment bound/Frobenius)"],
    verdict="REFUTED",
    proof_gaps=["All candidate norms either have F=n (trivial) or are exactly nonmultiplicative; none yields a sub-theta all-n bound."],
    prior_art=["Standard operator-norm nonmultiplicativity; prior record: factorization/operator norms either >=theta or trivial."],
    notes=["Exact integer counterexamples make this a clean kill (verified by my 09)."],
)

add(
    id="S10D-PSD-BOX-SPECTRAL",
    title="PSD sign-rank / box parameter Phi_Box(G)=1+r_+(G) as spectral point",
    claim="Phi_Box(C5)=Phi_Box(C7)=3 and Phi_Box(C7^2) in [10,11] below theta^2; maybe Phi_Box is a multiplicative spectral point.",
    files=[P + "w4_beyond_closed/outputs/psd_signrank_box.json", P + "w4_beyond_closed/outputs/signrank_r10_integer_certificate.json", P + "w4_beyond_closed/README.md"],
    laws_checked=["normalization alpha<=Phi_Box; strong-product submultiplicativity; G27 gate (<=7 useful)"],
    exact_checks=["Phi_Box(C5)=Phi_Box(C7)=3: rank-2 polygon Gram with cos(4pi/5)=-0.809, cos(4pi/7)=-0.2225, cos(6pi/7)=-0.90097 on nonedges (verified); lower bound from alpha and r_+>=2",
                 "Phi_Box(C7^2) in [10,11]: alpha(C7^2)=10; I independently verified w4's exact integer Vint(49x10) Gram: all nonedges strictly negative (max -16348207668), diag positive, exact rank over Q = 10 => r_+<=10 => Phi_Box<=11",
                 "EXACT nonmultiplicativity: Phi_Box(C7^2)>=10 > 9=Phi_Box(C7)^2",
                 "G27 probe numerical: r_+(G27)>=8 => Phi_Box(G27)~9>7 (not certified; fails useful gate anyway)"],
    verdict="REFUTED",
    proof_gaps=["Fails strong-product submultiplicativity at C7->C7^2; finite-level sqrt(11)<theta is NOT a Theta bound."],
    prior_art=["Prior Track H (PLAN.md:85): r_+(C7^2)=10, Phi_Box(C7^2)=11<theta^2, n=3 far above; WORKING_STATE.md:29,54-55. The rank-10 witness and even-power finite beat are prior art; w4 adds exact integer certificate."],
    notes=["w4 correctly labels Phi_Box dead as spectral point; only conditional CB survives."],
)

add(
    id="S10E-CB-CONDITIONAL",
    title="Even-power box-rank conditional lead (CB): 1+r_+(C7^{boxtimes 2k})<=11^k for all k",
    claim="If 1+r_+(C7^{2k})<=11^k for every k>=1 then alpha(C7^{2k})<=11^k hence Theta(C7)<=sqrt(11)=3.3166247904<theta(C7).",
    files=[P + "w4_beyond_closed/README.md", P + "w4_beyond_closed/outputs/psd_signrank_box.json"],
    laws_checked=["implication logic: alpha(G)<=Phi_Box(G); alpha(C7^{2k})^{1/(2k)}->Theta(C7) along even subsequence (Fekete); sqrt(11)<theta(C7)",
                  "k=1 verified exactly by rank-10 integer Gram; k>=2 OPEN"],
    exact_checks=["k=1: 1+r_+(C7^2)<=11 verified by my independent rank-10 integer Gram check; lower alpha=10; sqrt(11)=3.3166247903554 < theta=3.3176672073940954; gap theta^2/11=1.0006288",
                 "falsifier: any k>=2 with 1+r_+(C7^{2k})>11^k (first at C7^4, 2401 vertices, bound <=121 required)"],
    verdict="CONDITIONAL",
    proof_gaps=["All-n inequality (CB) is OPEN; only k=1 verified. No product/submultiplicativity law; Phi_Box nonmultiplicative at k=1 (10>9).",
                "Even if CB holds, it is a finite-level-family assumption, not a proved monotone/multiplicative functional."],
    prior_art=["Prior Track H (PLAN.md:85; WORKING_STATE.md:29,54-55): PSD sign-rank finite n=2 beat, n=3 far above, no all-n engine. CB is the same open finite-beat lead restated."],
    notes=["Valid conditional implication (CONDITIONAL); fragile gap 0.06%; prior-art duplication risk high."],
)

add(
    id="S10F-INTEGER-DICHOTOMY",
    title="Integer/half-integer dichotomy meta-obstruction for multiplicative upper bounds",
    claim="Any integer-valued submultiplicative upper bound phi with phi(C7)^2>=phi(C7^2)>=alpha(C7^2)=10 has phi(C7)>=4>theta; half-integer-valued gives >=7/2>theta.",
    files=[P + "w4_beyond_closed/README.md", P + "w4_beyond_closed/outputs/ledger.json"],
    laws_checked=["strong-product submultiplicativity + integrality + normalization alpha=10 at C7^2"],
    exact_checks=["proof: phi(C7)^2>=phi(C7 boxtimes C7)=phi(C7^2)>=alpha(C7^2)=10 -> phi(C7)>=sqrt10; integer -> >=4>theta; half-integer -> >=3.5>theta",
                 "explains plain Haemers minrank 4, Boolean/tropical/slice/partition/orthogonal ranks (all integer-valued multiplicative) cannot be below 4 on C7"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Meta-obstruction only; does not rule out real-valued or non-submultiplicative parameters (e.g. fractional Haemers 3.5, theta 3.3177)."],
    prior_art=["Prior record already notes rank/partition-rank floors >=3.5; integer floor follows immediately from alpha(C7^2)=10; w4 states it cleanly."],
    notes=["Correct elementary lemma; useful as a kill filter."],
)

add(
    id="S11A-W2-LASSERRE2-CLOSURE",
    title="Tensor-power closure F_rho(G)=lim rho(G^n)^{1/n} (Lasserre-2 rho_2)",
    claim="If rho is normalized, cohom-monotone, rho>=alpha and rho(G boxtimes H)<=C rho(G)rho(H) for a constant C>=1, then F_rho(G)=lim rho(G^n)^{1/n} exists, is cohom-monotone, submultiplicative, F_rho>=Theta, and F_rho(C7)<=C^{1/n}rho(C7^n)^{1/n} for every n. Missing lemma: constant-C submultiplicativity and cohom-monotonicity for rho_2.",
    files=[P + "w2_graphlimit_corner/submission.md", P + "w2_graphlimit_corner/scripts/01_framework_window.py"],
    laws_checked=["Fekete submultiplicativity of b_n=C rho(G^n); L1 F_rho>=Theta; L2 cohom-monotone (strong product preserves cohom order, Lemma 3.2 valid); L3 submultiplicative; normalization F_rho(Kbar_m)=m, F_rho(K_n)=1"],
    exact_checks=["closure theorem proof checked line by line: b_{n+m}=C rho(G^n boxtimes G^m)<=C^2 rho_n rho_m=(C rho_n)(C rho_m)=b_n b_m; F_rho=lim=r-inf; F_rho>=Theta from rho>=alpha and lim alpha^{1/n}=Theta; submultiplicativity via rho((G boxtimes H)^n)<=C rho(G^n)rho(H^n); Lemma 3.2 valid (complement strong product adjacency)",
                 "rho_2 calibration (w2 02): rho_2(C5)=2.00000002, rho_2(C7)=2.999999996 (alpha-exact); rho_2 is NOT a spectral point (2<sqrt5 at C5)",
                 "quantitative obstruction: C>=sqrt5/rho_2(C5)=1.1180339887 forced by C5, and C>=rho_2(C5^2)/rho_2(C5)^2>=alpha(C5^2)/4=5/4=1.25 forced by C5^2 (my addendum; rho_2(C5)=2, alpha(C5^2)=5); n=1 needs C<theta/3=1.105889 (incompatible); recorded level-2 '+' C7^4 root 3.272087 needs C<(theta/3.272087)^4=1.0569 (incompatible even with C>=1.25) => only asymptotic rho_2(C7^n)^{1/n}<theta*(rho_2(C5)/sqrt5)^{1/n} can work"],
    verdict="CONDITIONAL",
    proof_gaps=["H2 (cohom-monotonicity of Lasserre-2 rho_2) and H3 (constant-C submultiplicativity with a workable C) are OPEN; no proof supplied.",
                "Prior record: constant-degree positivity/SOS relaxations converge to theta (or stay >=3.2721); if lim rho_2(C7^n)^{1/n}=theta then F_2(C7)=theta and no strict bound follows even with finite C."],
    prior_art=["Generic Fekete closure is standard; theta split closure (VSC) was a non-submultiplicative finite-level relaxation; constant-degree SOS theta-tightness recorded WORKING_STATE.md:17."],
    notes=["Closure theorem is a VALID generic implication; candidate itself is CONDITIONAL/OPEN and theta-tight expected."],
)

add(
    id="S11B-W2-ANGLE-THETA-CORNER",
    title="Angle-threshold theta corner C_t (non-edge Gram overlaps <=t)",
    claim="Relaxing non-edge orthogonality to inner product <=t gives a new convex-corner functor C_t with C_t(C7) larger than TH, lowering f(C7) below theta.",
    files=[P + "w2_graphlimit_corner/submission.md", P + "w2_graphlimit_corner/outputs/02_candidate_corners.json"],
    laws_checked=["C1; C4 all t; C2-left t in[0,1]; C3 disjoint-union direct sum; G1 C5 gate f(C5)>=sqrt5"],
    exact_checks=["C3 failure for every t>0: on K1+K1, C_t(Kbar_2) contains (x1,x2)=((1+t)/2,(1+t)/2) with x1+x2=1+t>1 (Gram of u1,u2,c with <u1,u2>=t, <ui,c>^2=(1+t)/2 PSD), while C_t(K1)(+)C_t(K1) is the simplex x1+x2<=1; t=0 gives theta corner",
                 "C5 gate numeric (w2 02; CLARABEL+SCS): t=0 -> 2.236068=sqrt5; t=0.001 -> 2.2333075<sqrt5; t=0.01 -> 2.2087661<sqrt5; t<0 gives >sqrt5; C7 t=0.001 -> 3.3099958, t=0.01 -> 3.2425165",
                 "any t>0 over-kills C5 (f(C5)<Theta(C5)=sqrt5), so violates spectral-point normalization"],
    verdict="REFUTED",
    proof_gaps=["C3 fails for all t>0 and G1 over-kill for all t>0; t=0 is the known theta corner; t<0 above theta."],
    prior_art=["Theta corner TH(Gbar); calibration quartet G1; no prior leaky corner point."],
    notes=["Kill sound. Minor typos in w2 text: 'choosing u1=u2' for the Kbar_2 witness should be u1,u2 with <u1,u2>=t; c=sqrt5 over-kill conclusion unaffected."],
)

add(
    id="S11C-W2-POWER-PROJECTION-CORNER",
    title="Power-projection corner P_k(G)=proj_1 VP(G^k)",
    claim="Projecting the stable-set polytope of G^k to one coordinate could define a new corner.",
    files=[P + "w2_graphlimit_corner/submission.md"],
    laws_checked=["normalization f(G)>=alpha(G) on C5"],
    exact_checks=["C5^2 independent code S={(t,2t):t in Z5} (verified independent) projects to all-ones (1,1,1,1,1); max geo over corner >=1 => f(C5)<=1 < 2=alpha(C5); also fails C3"],
    verdict="REFUTED",
    proof_gaps=["Over-kills C5 exactly; corner too large / C3 fails."],
    prior_art=["Standard trap; no prior benefit."],
    notes=["Clean exact kill."],
)

add(
    id="S11D-W2-RENYI-CORNER",
    title="Renyi-entropy deformation of convex-corner entropy",
    claim="Replacing CKLMS entropy H_A(P)=min -sum P log a by alpha-Renyi entropy could yield a multiplicative functional.",
    files=[P + "w2_graphlimit_corner/submission.md"],
    laws_checked=["P3/C3 disjoint-union mixing identity H(p delta1+(1-p)delta2)=h(p)"],
    exact_checks=["on unit corner [0,1]^n Renyi entropy is 0, while on S(+)S the mixed distribution has (1/(1-alpha))log(p^alpha+(1-p)^alpha) != h(p) for alpha!=1; fails P3/C3; alpha=1 is Shannon"],
    verdict="REFUTED",
    proof_gaps=["Axiom P3/C3 fails for any alpha!=1; no spectral point."],
    prior_art=["CKLMS/Vrana convex-corner entropy axioms; prior Renyi/quantum screens."],
    notes=["Axiom-level kill; not numerically re-checked beyond the elementary identity."],
)

add(
    id="S12A-W3-MARTON-LAMBDA-CERT",
    title="Marton lambda(C5,P) via theta-body SDP + explicit rank-3 orthonormal reps (w3)",
    claim="Two-sided computations of lambda(C5,P) for U, P2, p*, q/742 with primal/dual certificates.",
    files=[P + "w3_entropy_type/outputs/01_marton_lambda.json", P + "w3_entropy_type/scripts/01_marton_lambda.py"],
    laws_checked=["convention: lambda(C5,P)=min over orthonormal reps (u_i perp u_j for NONadjacent pairs) sum P_i log 1/<u_i,c>^2 = H(P)+max_{x in TH_edges(C5)} sum P_i log x_i",
                  "splitting identity lambda(C5,P)+lambda(C5bar,P)=H(P); uniform lambda(C5,U)=log sqrt5"],
    exact_checks=["my 05 independent SDP: U 0.8047189531 (= log sqrt5=0.8047189562), P2 0.7599959542, p* 0.1417522466, q/742 0.1935231812; identity residuals <=6.4e-9; Vrana G-join residual 5.7e-10",
                 "w3 01_marton_lambda.json: U lambda_via_TH_C5=0.804718956217; P2=0.759995955302; pstar=0.141752258574; weighted-theta identity residual 8.9e-16; matches record (lambda(p*)=0.141752247105)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["lambda values are numerical SDP (CLARABEL/SCS) + numerical explicit-rep brackets; no rational dual certificate of lambda is given (not claimed as new theorem).",
                "No new upper bound on C(C5,P) below lambda; this is an anchor computation only."],
    prior_art=["Marton 1993; Vrana 2019/2021 Prop 3.4; W-01 README anchors; H22-001; record WORKING_STATE.md:25."],
    notes=["Convention is the correct one (matches record); no overclaim."],
)

add(
    id="S12B-W1-WEIGHTED-ANCHORS",
    title="w1 weighted-pentagon constants: lambda anchors, weighted theta, alpha_w ladder",
    claim="Reproduce alpha_w(C5[q])=367, alpha_w^2=134753, alpha_w^3=49475407, theta_w=367.5885577389, p*, lambda(C5,p*) and type-adaptive anchors.",
    files=[P + "w1_weighted_c5/outputs/01_lambda_c5.json", P + "w1_weighted_c5/outputs/02_weighted_theta.json", P + "w1_weighted_c5/outputs/03_exact_weighted_alpha.json"],
    laws_checked=["convention of lambda; weighted theta SDP; exact weighted alpha witnesses"],
    exact_checks=["w1 03: MILP exact alpha_w^2=134753 optimal, alpha_w^3=49475407 optimal (matches my independent HiGHS: 134753, 49475407); alpha_w=367",
                 "w1 02: theta_w=367.5885577388696 in recorded bracket; p from SDP differs from record p* by 9.44e-9 (w1) / 1.92e-5 (my CLARABEL, gradient accuracy only); exp(lambda+plogq)=367.58855773887 identity to 1e-13",
                 "w1 01 convention_check: edge-zero H+val gives P2 0.7599959553, p* 0.1417522467, q/742 0.1935231817 = correct lambda(C5,P); nonedge-zero H+val gives H-lambda: P2 .78983009, p* .60426606, qnorm .70437781"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Constants valid; theta_w/lambda are numerical SDP values (inside recorded exact rational bracket for theta_w)."],
    prior_art=["W-01 README Sec.1.2 anchors; Step-19 Thm D1; my independent 00/01/05/09 agree."],
    notes=["DEFECT: in 01_lambda_c5.json the summary field results[name]['lambda'] is set to the NONEDGE-zero H+val value = H(P)-lambda(C5,P) = lambda(C5bar,P) for non-uniform P: P2 .789830091 (correct lambda .759995955), pstar .604266058 (correct .141752247), q/742 .704377806 (correct .193523182); only U coincides (.804718956). The correct value is present under lambda_H22_edge_zero. This defect propagated into Pod S CALIBRATION.md Sec.1 table (P2 row .7898300906 'matches record .78983' -- record is .759996 per memory/WORKING_STATE.md:25). Must be fixed in Pod S docs; does not change any candidate verdict."],
)

add(
    id="S12C-W1-EXACT-CERT-LABEL",
    title="w1 'exact_certificates' in 02_weighted_theta.json",
    claim="Field named exact_certificates lists lo_fraction/hi_fraction for theta_w, theta_uniform, theta_Q_core.",
    files=[P + "w1_weighted_c5/outputs/02_weighted_theta.json"],
    laws_checked=["L4 rigor: exact certificate must be a rational dual/PSD witness or rigorous interval from exact arithmetic, not a decimal rounding of a float solve"],
    exact_checks=["lo_fraction q_Pstar = 220553120194686517/600000000000000 = 367.5885336578; hi = 1148716563/3125000 = 367.58930016; these are rounded decimals of SDP values; true theta_w=367.58855779 lies inside only as a wide numeric bracket; no rational PSD dual/primal is stored in this file",
                 "same for q_uniform bracket [2.2360678597, 2.23606858] and q_Q_core [45.8177515, 45.8177642]"],
    verdict="OVERCLAIM",
    proof_gaps=["Not exact certificates; should be labelled numerical brackets. theta_w is separately inside the prior verified exact rational bracket [367.588537328,367.589300180]."],
    prior_art=["w5 exact certificates are the genuine exact ones (Q(sqrt5)/Q(cos pi/7))."],
    notes=["Minor labelling defect; no mathematical value is wrong (both brackets contain the true values)."],
)

add(
    id="S13A-W5-EXACT-CALIBRATION",
    title="w5 exact calibration suite: theta(C5)=sqrt5, G27 7 vs 9, theta(C7) cubic bracket, alpha ladder, W32.3",
    claim="Exact rational/Q(sqrt5)/Q(cos pi/7) certificates for the calibration quartet and window.",
    files=[P + "w5_calibration/outputs/exact_calibration.json", P + "w5_calibration/outputs/certificates.md", P + "w5_calibration/scripts/exact_calibration.py", P + "w5_calibration/outputs/prior_art.md"],
    laws_checked=["exact primal/dual theta certificates; exact Haemers rank-7 fitting matrix; exact alpha witnesses; rational cubic root isolation; W32.3 window rational inequalities"],
    exact_checks=["my independent 00/09: theta(C7) bracket fractions satisfy p(lo)<0<p(hi) to ~1e-54 and midpoint matches 3.3176672073940954 to <1e-15; theta(C7bar)=7/theta(C7); 49<5 Theta_lo^2; Theta_lo^2>49/5",
                 "theta(C5): primal X*=(1/5)I+((sqrt5-1)/10)A' has tr=1, zero on C5 edges, J.X=sqrt5, PSD (min eig ~-5e-17) (my check agrees with w5 exact LDL)",
                 "G27: SRG(27,10,1,5), alpha=6, spectrum 10^1,1^20,(-5)^6, rank_Q(I-A)=7, theta=9 via X=(1/54)(I+J-A) (tr=1, J.X=9, PSD; my check) and dual Z=9I+(9/5)A-J eigen 0^7,54/5^20 (w5 exact)",
                 "alpha(C5)=2, C5^2=5, C5^3=10 (my HiGHS recheck optimal 10), C5^4=25; alpha(C7)=3, C7^2=10 (my exact B&B and MILP), C7^3=33 (record/Lean; my MILP time-limited incumbent 32/33 not a proof)"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Some values are numerical/cited (theta SDP cross-checks; alpha(C7^3)=33 cited prior Lean; alpha(C5^4)=25 keyed-flat + theta^4). All exact parts check out."],
    prior_art=["Calibration compass scripts/calibration_suite.py; HANDOFF Sec.6; my 00/01."],
    notes=["Independent reproduction agrees; genuine exact certificates, VALID."],
)

add(
    id="S13B-W2-WINDOW-ARITHMETIC",
    title="w2 exact rational W32.3 window arithmetic",
    claim="pi/theta/sqrt5 rational intervals; window nonempty for every x in [Theta_lo,theta); exact cubic root isolation.",
    files=[P + "w2_graphlimit_corner/scripts/01_framework_window.py", P + "w2_graphlimit_corner/outputs/01_framework_window.json"],
    laws_checked=["rational interval enclosures of pi (Machin), cos(pi/7) (Taylor remainder), sqrt5 (isqrt); monotone theta=7c/(1+c); cubic sign-change + derivative certificates"],
    exact_checks=["values agree with my independent Fraction bisection of 8c^3-4c^2-4c+1=0: theta in [3.3176672073940953,3.3176672073940955]; theta(C7bar) in (2.109916,2.109917); sqrt5 in [2.2360679774997896...,2.23606798...]; window lower endpoints 7/x match; 49<5*Theta_lo^2 (53.1002)",
                 "minor typo: submission says '5*Theta_lo^2=52.6...' but actual 5*Theta_lo^2=53.1002153 (inequality 49<53.1 still true); cohom order sentence in w2 submission heading is reversed (correct: G<=_c H iff hom(Gbar->Hbar); their derivations use the correct direction)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Framework/window arithmetic only; not a candidate functional."],
    prior_art=["Step-21 spectral_synth window table; W32.3; my 00/09."],
    notes=["Window constants reproduced."],
)

add(
    id="S10G-W1-DUAL-LAMBDA-CERT",
    title="w1 04_lambda_dual_cert: Legendre dual formula for lambda(C5,P) + convention/splitting checks",
    claim="lambda(C5,P)=inf_s[log theta_w(e^s)-P.s] with gradient P_i=sqrt(w_i)(X sqrt(w))_i/theta_w(w); primal/dual agreement for U, P2, p*, q-type; complement-convention and splitting identity checks.",
    files=[P + "w1_weighted_c5/outputs/04_lambda_dual_cert.json", P + "w1_weighted_c5/scripts/04_lambda_dual_cert.py"],
    laws_checked=["lambda convention: edge-zero theta body H(P)+max sum P log x; dual Legendre identity; lambda(C5,P)+lambda(C5bar,P)=H(P)"],
    exact_checks=["U: lambda_exact=log sqrt5=0.8047189562, primal SDP=0.8047189562, dual_w=1,s=0 gives 0.8047189562",
                 "p*: primal SDP 0.1417522467; dual at q=(359,19,8,8,348) gives 0.1417522472; record 0.1417522471; gradient_p at q differs from P* by 9.44e-9",
                 "P2=(2,1,1,1,2)/7: primal SDP lambda=0.7599959553 -- matches record .759996, w3 and my 05 independent value; contradicts Pod S CALIBRATION.md table .7898300906 (which is H-lambda=lambda(C5bar,P2)). w1's own 04 output is correct and should replace the 01 summary field."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["SDP/dual values numerical (CLARABEL); no exact rational dual certificate of lambda."],
    prior_art=["Marton/Vrana; record W-01 anchors; my independent 05 SDP."],
    notes=["Confirms the mislabel defect in 01_lambda_c5.json results[*].lambda and CALIBRATION.md; no new mathematical claim beyond anchors."],
)

add(
    id="S10H-W2-H2H3-EMPIRICAL",
    title="w2 04: empirical screen of H2 (cohom-monotonicity) and H3 (constant-C submultiplicativity) for rho_2",
    claim="rho_2 satisfies H2 on all tested graphs <=4 vertices (201 hom pairs) and H3 with ratio ~1 on a few small products (K2xK3, K2xP3, K2xC4, K2xC5, P3xP3, K3xP3).",
    files=[P + "w2_graphlimit_corner/outputs/04_monotonicity_submult.json", P + "w2_graphlimit_corner/scripts/04_monotonicity_submult_test.py"],
    laws_checked=["H2 cohom-monotonicity; H3 rho_2(G boxtimes H)<=C rho_2(G)rho_2(H); normalization H4 rho_2>=alpha"],
    exact_checks=["w2 json: n_graphs_le4=18, H2_pairs_tested=201, H2_violations=[], ratios ~0.99999999-1.00000002 (SDP tol 1e-5)",
                 "AUDIT ADDENDUM: C5xC5 is absent from the H3 product list; it forces C>=rho_2(C5^2)/(rho_2(C5)^2)>=alpha(C5^2)/rho_2(C5)^2=5/4=1.25 (alpha(C5^2)=5; rho_2(C5)=2.00000002), stronger than the w2 submission's C>=sqrt5/2=1.118 from C5 alone. With C>=1.25 the n=4 requirement C<(theta/3.272087)^4=1.0569 is still violated, so the obstruction stands."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Finite numerical screen only (SDP tolerance, graphs <=4 vertices, 6 products); NOT a proof of H2 or H3 for all graphs. H2/H3 remain the open hypotheses of S11A."],
    prior_art=["Lasserre-2 theta-tightness; WORKING_STATE.md:17."],
    notes=["Useful empirical support for H2; H3 clearly cannot hold with C=1 for all G,H because Theta(C5)=sqrt5>2=rho_2(C5)."],
)

add(
    id="S12D-W3-ENTANGLED-TESTSTATE",
    title="w3 Candidate A: entangled/mixed test-state overlap bound B_n(P,U) (Renyi-infinity two-replica)",
    claim="For an orthonormal rep U of C5 and type class T_P^n, tau_n=max_{rho psd tr1} min_{x in T_P} <v_x,rho v_x> with v_x=tensor u_{x_t}; B_n=-(1/n)log tau_n is a valid finite-level upper bound on (1/n)log alpha(C5^n[T_P]); claimed Theorem lim_n B_n(P_n,U)=lambda_U(P)=min_c sum P_i log(1/<u_i,c>^2), hence min_U lambda_U=Marton lambda(C5,P).",
    files=[P + "w3_entropy_type/scripts/02_candidates_calibration.py", P + "w3_entropy_type/outputs/02_candidates_calibration.json"],
    laws_checked=["validity B_n >= (1/n)log alpha(T_P^n): product vectors of an independent set are orthonormal (independence in strong product gives a distinct nonadjacent coordinate, hence orthogonal u-factors), trace bound gives tau_n<=1/alpha",
                  "asymptotic upper bound limsup B_n <= lambda_U(P): explicit rank-1 product test state rho=|c><c|^{tensor n} gives <v_x,rho v_x>=prod_t <u_{x_t},c>^2=exp(-n lambda_U(P)) for exact type P",
                  "claimed collapse theorem: lim_n B_n(P_n,U)=lambda_U(P) (equivalently liminf B_n>=lambda_U(P))"],
    exact_checks=["script docstring + partial output at read time: variational identity lambda_U = -min_p[log||sum p_i |u_i><u_i|| + D(P||p)] checked on 6 random trials with residual ~1e-15 (outputs/02_candidates_calibration.json 1185 bytes, finite_type_calibrations incomplete at read)",
                 "my own derivation of the upper bound B_n<=lambda_U(P) for exact types confirms that side; the matching lower bound/equality is the unproved step"],
    verdict="CONDITIONAL",
    proof_gaps=["COLLAPSE TO MARTON IS NOT PROVED at snapshot. Only B_n<=lambda_U(P) (product test state) and B_n>=(1/n)log alpha are immediate. The equality lim B_n=lambda_U(P) needs a lower bound on tau_n (product states asymptotically optimal / conditional-product-Gibbs minimax), which is asserted in the script docstring but not supplied as proof or completed numerics.",
                "If the collapse theorem is false, min_U B_n could be strictly between C(C5,P) and lambda(C5,P) (an open candidate needing all-n limit; finite-level B_n values alone are NOT Theta bounds). If true, it merely recovers Marton lambda (prior art) and gives no strict gap.",
                "No all-n limit theorem for B_n; finite-level numbers are laboratory data only."],
    prior_art=["Marton 1993; Vrana probabilistic refinement; Rényi-infinity/entangled-test-state ideas; prior quantum/tracial entropy screens (spectral_synth §2)."],
    notes=["Partial output at 12:56 EST; pending completion. Worth auditing the collapse proof when w3 finishes."],
)

add(
    id="S12E-W3-RENYI-PURITY",
    title="w3 Candidate B: Renyi-k purity family B_{n,k}(P,U)",
    claim="B_{n,k}=-(1/n)log(min_{mu on T_P} Tr(rho_mu^k))^{1/(k-1)} with rho_mu=sum_x mu_x|v_x><v_x|; since Tr(rho^k)^{1/(k-1)}<=||rho||, B_{n,k}>=B_n=B_{n,inf}; k=inf is the strongest member and collapses to lambda_U; k=2 is the purity/two-replica functional.",
    files=[P + "w3_entropy_type/scripts/02_candidates_calibration.py"],
    laws_checked=["norm monotonicity Tr(rho^k)^{1/(k-1)}<=||rho||; validity as upper bound would follow from norm<=||rho|| and B_n validity; all-n collapse open"],
    exact_checks=["no output rows for B_{n,k} found at snapshot (script only; output partial/incomplete); inequality checked trivially from Schatten norm monotonicity"],
    verdict="CONDITIONAL",
    proof_gaps=["Only k=inf inherits B_n's validity directly; whether B_{n,k} is a valid upper bound on (1/n)log alpha for finite k needs Tr(rho_mu^k)^{1/(k-1)} <= tau_n-type relation (from the min over mu), not proved; no all-n limit; no numerics at snapshot."],
    prior_art=["Rényi entropy screens (spectral_synth §2: Rényi continuum >=theta); no known below-lambda point."],
    notes=["Derived from Candidate A; same collapse caveat."],
)

add(
    id="S12F-W1-TYPECLASS-TABLE",
    title="w1 06: exact type-class calibration theta(H_n(P))=alpha(H_n(P)) for all 120 types n<=4",
    claim="theta of every exact type-class graph H_n(P) (n<=4) equals alpha; lambda and e^{n lambda} reported per type.",
    files=[P + "w1_weighted_c5/outputs/06_type_class_calibration.json", P + "w1_weighted_c5/scripts/06_type_class_calibration.py"],
    laws_checked=["theta>=alpha>=...; type-class theta as upper bound; Vrana Prop 3.4 fixed-type limit e^lambda"],
    exact_checks=["my reading: 120 types checked, max(theta-alpha)=7.04e-11; all theta<=e^{n lambda}; conforms to prior H22-001/W-01 (all n<=3 exact type graphs Haemers-tight)",
                 "note: 'theta==alpha on n<=4 types' is a finite-level table, NOT evidence that C(C5,P)=lambda(C5,P); the limit of (1/n)log theta_n is e^lambda by Vrana Prop 3.4"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Numerical SDP values (tolerance ~1e-10); finite n<=4 only; no asymptotic statement."],
    prior_art=["H22-001 (n=2,3 all 50 types H_f=alpha); W-01 15 n=2 types; WORKING_STATE.md:24-25 (fixed-type theta limit e^lambda)."],
    notes=["Laboratory data; any future finite-type theta dip below e^{n lambda} must not be quoted as a Theta bound."],
)

add(
    id="S12G-W1-PINNED-THETA-HAEMERS",
    title="w1 05: pinned theta/Haemers refinement F_pin(G,P)=min(F_theta(G,P), F_{H_f^F2}(G,P))",
    claim="Pointwise min of the theta refinement and the F2 fractional-Haemers refinement could define a new type-adaptive functional; calibrate on C5 uniform, G27, Schrijver theta', W32.3.",
    files=[P + "w1_weighted_c5/outputs/05_calibration.json", P + "w1_weighted_c5/scripts/05_calibration.py"],
    laws_checked=["L1 F_pin>=alpha: min of two valid upper bounds (if both valid for weighted types); L3 strong-product submultiplicativity: min of two submultiplicative functions is NOT automatically submultiplicative; Vrana refinement axioms P1-P4 (concavity/mixing) not preserved by pointwise min in general",
                  "W32.3 complement obstruction: for any submultiplicative upper-bound functional f (L1+L3) one has f(C7)f(C7bar)>=f(C7 boxtimes C7bar)>=alpha(C7 boxtimes C7bar)>=7; if f(G)<=theta(G) pointwise then f(C7bar)<=theta(C7bar)=7/theta(C7), forcing f(C7)>=theta(C7). So f_pin(C7)<theta(C7) is impossible for a spectral/submultiplicative f_pin<=theta."],
    exact_checks=["w1 05: F_pin(C5,U)=log sqrt5 (exact/limit reason); f_pin(C5)=sqrt5; G27: alpha=6, theta=9, theta'=9, rank(I-A)=7 so H_f^F2<=7 (passes <=7); Schrijver theta'=theta on C5,C5bar,C7,C7bar,G27 (differences <=7.2e-10)",
                 "w1 05 finite weighted: alpha_w=367,134753,49475407; theta_w=367.58855773887; C23 fifth power 367.5493801; needed rate share 0.9998934; finite C5: alpha=2,5,10 vs theta^m",
                 "obstruction text checked: f(C7)f(C7bar)>=alpha(C7 boxtimes C7bar)>=7 uses only L1+L3; C7 boxtimes C7bar contains independent diagonal of size 7; theta(C7)theta(C7bar)=7"],
    verdict="REFUTED",
    proof_gaps=["As a C7 strict-bound candidate it is excluded by the valid W32.3-style obstruction: any submultiplicative f<=theta pointwise cannot beat theta on C7. Its own status as a spectral point / Vrana refinement is unproved (pointwise min of two refinements need not satisfy concavity/mixing P1-P4 or L3).",
                "It could only address the weighted-C5 fixed-type gap; there one needs F_Hf(C5,p*)<lambda(C5,p*) with margin >=log(theta_w/367.54938)=1.066e-4 in the max rate; prior W-01 uniform-C5 calibration failure makes this route unpromising and no value is exhibited."],
    prior_art=["Known spectral points theta, H_f^F2; Vrana refinement framework; my rubric L6 consequence; W-01 kill of fractional-Haemers type refinement."],
    notes=["The general lemma (submultiplicative f<=theta pointwise => f(C7)>=theta) is a useful valid fragment; the pinned candidate itself is dead for the C7 strict branch."],
)

add(
    id="S11E-W2-PULLBACK-LP",
    title="w2 06: C5 pullbacks alone cannot obstruct a below-theta spectral point on C7",
    claim="LP over C5-cohomomorphism pullback constraints (910 homomorphisms C5->C7bar cycles) maximises geometric mean of a corner point x on C7; compare to 1/theta=0.30142 needed for f(C7)<theta.",
    files=[P + "w2_graphlimit_corner/outputs/06_pullback_lp.json", P + "w2_graphlimit_corner/scripts/06_pullback_lp.py"],
    laws_checked=["entropy max at uniform for vertex-transitive G: f(G)=1/max geo; pullback constraints from C5->C7bar cohomomorphisms"],
    exact_checks=["LP optimum max_geo=1/sqrt5=0.4472135955 at uniform x=(1/sqrt5,...,1/sqrt5); needed below-theta geo =1/theta(C7)=0.3014166092; 0.4472>0.3014 => pullbacks alone do not obstruct",
                 "consistent with theta(C7bar)=7/theta(C7) and W32.3: C5 pullbacks enforce f(C7)>=? They give f(C7?) bound 1/0.4472=sqrt5=2.236 only, far below theta"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Negative screen only: shows C5 pullback constraints (C4) alone are insufficient; genuinely new C2/C4 constraints needed. No candidate."],
    prior_art=["Vrana corner axioms; W32.3; my rubric L6/L7."],
    notes=["Useful exact LP screen: any new corner must enlarge beyond pullbacks of TH(C5) to reach the window."],
)

sub = {
    "worker": "c7-v-w2",
    "pod": "pod_v_verify",
    "target_pod": "pod_s_spectral",
    "timeline_tree": "tree-6be26c8968d658d3",
    "shared_task": "task-51",
    "audited_snapshot_utc": "2026-12-21T17:50:04Z (outputs/pod_s_snapshot_1251.json; later files noted in README)",
    "calibration_refs": {
        "exact_calibrations": "outputs/00_exact_calibrations.txt",
        "milp_theta": "outputs/01_milp_and_theta.txt",
        "law_harness_selftest": "outputs/02_laws_harness_selftest.txt",
        "independent_lambda": "outputs/05_independent_lambda_checks.txt",
        "phi_t_probe": "outputs/06_quadratic_phi_t_probe.txt",
        "l3_search": ["outputs/07_phi_t_L3_counterexample.txt", "outputs/08_search_L3_at_4over7.txt"],
        "pod_s_claim_checks": "outputs/09_verify_pod_s_claims.txt",
        "w4_signrank_cert": "outputs/10_w4_signrank_cert_check.txt",
    },
    "summary": {
        "n_candidates": len(C),
        "solution_claims": 0,
        "corridor_moved": False,
        "verdict_counts": {},
        "headline": "No Pod S candidate is a proved all-n functional below theta(C7). Valid fragments: w5 exact calibration, w3 lambda anchors, w2 window arithmetic, w4 collapse/norm/dichotomy theorems, w4 exact rank-10 sign-rank certificate. Conditional/open: F_2 closure (Lasserre-2), CB box-rank even-power law. Killed: lead phi_t, leaky theta corner, w2 angle/power/Renyi corners, w4 nc-rank/norm fitting, PSD box nonmultiplicativity. Defects: w1 lambda-field mislabel propagated to CALIBRATION.md; w1 'exact_certificates' are numeric brackets; CALIBRATION typos.",
    },
    "doc_issues": [
        {"file": P + "CALIBRATION.md", "issue": "Sec.1 table row P2=(2,1,1,1,2)/7 lists lambda(C5,P2)=0.7898300906 and says 'matches record .78983'. WRONG: record lambda=0.759996 (memory/WORKING_STATE.md:25); 0.7898300906 = H(P2)-lambda = lambda(C5bar,P2), produced by w1's mislabelled results.lambda. Correct lambda=0.7599959553 (w3 output and w1 lambda_H22_edge_zero)."},
        {"file": P + "CALIBRATION.md", "issue": "Sec.1 writes 'P*=q/742=(0.7009033385,...)' but q/742=(0.4838274933,0.0256064690,0.0107816712,0.0107816712,0.4690026954); the listed vector is the theta-optimal type p*, not q/742."},
        {"file": P + "CALIBRATION.md", "issue": "Sec.3 chain 'x<=f(C5)<=7/2; y<=f(C5)<=7/3' is wrong in the middle: c=f(C5) can be up to 5/2 (later in the same bullet c in [sqrt5,5/2]); correct relation is y<=min(c,7/3)."},
        {"file": P + "w1_weighted_c5/outputs/01_lambda_c5.json", "issue": "results[*]['lambda'] uses nonedge-zero H+val = H(P)-lambda(C5,P) = lambda(C5bar,P) for non-uniform P; P2 .789830, p* .604266, q/742 .704378 instead of .759996, .141752, .193523. Use lambda_H22_edge_zero or -val_nonedge."},
        {"file": P + "w1_weighted_c5/outputs/02_weighted_theta.json", "issue": "'exact_certificates' are rounded decimal brackets of SDP outputs, not rational dual/PSD certificates; relabel as numerical brackets."},
        {"file": P + "w2_graphlimit_corner/submission.md", "issue": "Sec.1.1 cohom order sentence 'G<=_c H means hom(Hbar->Gbar)' is reversed; correct and internally used: hom(Gbar->Hbar). Also '5*Theta_lo^2=52.6...' should be 53.1002153; theta-corner paragraph writes n/theta(G)=theta(G) where n/theta(G)=theta(Gbar) is the correct identity (their theta corner TH(Gbar) gives theta(G))."},
        {"file": P + "LEDGER.md", "issue": "S8 says phi_t is 'the n=1 member of the Track-33 m_n(s)=min_p p^T(I+sA)^{tensor n}p family'. True only at n=1: phi_t(G^n)=1/q_t(G^n) uses I+sA_{G^n}=(1-s)I+s(I+A)^{tensor n}, not (I+sA)^{tensor n}. Also the t=4/7 kill is not an L3 refutation (see S8 notes)."},
    ],
    "audited_candidates": C,
}

from collections import Counter
sub["summary"]["n_candidates"] = len(C)
sub["summary"]["verdict_counts"] = dict(Counter(c["verdict"] for c in C))
with open(OUT, "w") as fh:
    json.dump(sub, fh, indent=2)
print("wrote", OUT, "with", len(C), "candidates:", sub["summary"]["verdict_counts"])
