#!/usr/bin/env python3
"""Build phase-1 c7-v-w2 submission.json (audited Pod S phase-1 candidates/claims)."""
from __future__ import annotations

import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "submission.json")
P = "runs/phase1/pod_s_spectral/"
C = []


def add(**kw):
    kw.setdefault("pod", "pod_s_spectral")
    kw.setdefault("phase", 1)
    kw.setdefault("claims_solution", False)
    C.append(kw)


add(
    id="P1-RHO2-SUPERMULTIPLICATIVITY",
    title="Lead theorem: level-2 Lasserre rho_2 is supermultiplicative under strong product",
    claim="For all finite graphs G,H: rho_2(G boxtimes H) >= rho_2(G) rho_2(H). Proof by product pseudo-distribution rho(U)=mu(pi_G U) nu(pi_H U) on G boxtimes H, Gram vectors g_{pi_G(S)} tensor h_{pi_H(S)}.",
    files=[P + "lead/SUPERMULTIPLICATIVITY.md", P + "lead/scripts/product_moments_check.py", P + "lead/outputs/products_supermult.json",
           P + "w1_h2_monotonicity/scripts/04_pushforward_product.py", P + "w1_h2_monotonicity/outputs/04_pushforward_product.json"],
    laws_checked=["feasibility of product moments: rho(U)=0 on edge-containing U; moment matrix M^rho[S,T]=rho(S union T)=<z_S,z_T> PSD with z_S=g_{pi_G(S)} tensor h_{pi_H(S)}",
                  "objective sum_{(u,v)} rho({(u,v)})=rho_2(G)rho_2(H)",
                  "immediate consequence: a_n=rho_2(G^n)^{1/n} is nondecreasing (Fekete supermultiplicative), so F_2(G)=lim_n rho_2(G^n)^{1/n}=sup_n exists WITHOUT H3"],
    exact_checks=["I audited the proof line by line: zero-row extension of mu to all subsets |U|<=4; g_A units and <g_0,g_S>=mu(S); projections commute with union; if U not independent in strong product then an adjacent cell pair forces an edge in pi_G(U) or pi_H(U) => rho(U)=0; identity <z_S,z_T>=mu(pi_G(S) union pi_G(T))nu(pi_H(S) union pi_H(T))=rho(S union T) holds also when a projection contains an edge (both sides 0). Proof is valid.",
                 "numerical checks: lead products_supermult (P3xP4, P4xP4, C5xP3, C5xC5 product moment objective matches rho_A rho_B to ~1e-8; min_eig >= -2.1e-8); w1 04 product supermult C5xC5 objective 4=2*2 feasible, C5xE2 4=2*2 feasible",
                 "exact strictness at C5: rho_2(C5)=2 exact (w5 rational dual), alpha(C5^2)=5, theta(C5^2)=5 => rho_2(C5^2)=5 > 4=rho_2(C5)^2; ratio =5/4=1.25 exact"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Supermultiplicativity is the WRONG direction for an upper-bound handle: it makes F_2=sup_n rho_2(G^n)^{1/n} exist and F_2>=Theta, but gives no finite-level control F_2<=rho_2(G). H3 (opposite inequality rho_2(G boxtimes H)<=C rho_2(G)rho_2(H)) remains open; C5^2 forces C>=5/4."],
    prior_art=["alpha is supermultiplicative; Lasserre/theta hierarchies are known to be supermultiplicative at fixed level (product of pseudo-distributions); this is a clean self-contained proof for level 2."],
    notes=["New clean theorem (valid). It does NOT yield Theta(C7)<theta."],
)

add(
    id="P1-RHO2-EXACT-CERTIFICATES",
    title="w5 exact rational certificates: rho_2(C5)=2, rho_2(C7)=3, rho_2(C5^2)=5, K_n=1, Kbar_n=n",
    claim="Exact rational primal rank-one moments + exact rational dual PSD matrices certify rho_2(C5)=2, rho_2(C7)=3; level nesting rho_2<=rho_1=theta with alpha=theta=5 certifies rho_2(C5^2)=5; K_n and Kbar_n exact for all n.",
    files=[P + "w5_certification/outputs/exact_certificates.json", P + "w5_certification/scripts/rho2_eval.py", P + "w5_certification/outputs/rho2_values.json", P + "w5_certification/outputs/rho2_values_big.json"],
    laws_checked=["L0/L1: rho_2 is the level-2 Lasserre upper bound; rho_2>=alpha always; dual Y>=0 with <Y,A_U>=-c_U and Y00=t certifies optimum <=t",
                  "level nesting rho_2(G)<=rho_1(G)=theta(G) (restrict moment matrix to |S|<=1 rows)"],
    exact_checks=["my independent exact verification (scripts/22_verify_exact_rho2_certs.py, outputs/22_verify_exact_rho2_certs.txt): C5 Y 11x11 symmetric, PSD by exact rational LDL, all 10 dual constraints exact, Y00=2, primal objective 2 => rho_2(C5)=2 EXACT; C7 Y 22x22 symmetric, PSD exact, all 28 dual constraints exact, Y00=3, primal objective 3 => rho_2(C7)=3 EXACT",
                 "C5^2: alpha=5 exact (my 00), theta(C5^2)=5 exact, rho_2<=rho_1=theta and rho_2>=alpha => rho_2(C5^2)=5 EXACT (independently also SCS 4.9999999/5.0000001)",
                 "K_n=1, Kbar_n=n exact proofs in w5 json; G27 SCS rho_2=6.000000000003 = alpha(G27)=6 (numeric; no exact dual stored)"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["C7^2 value not certified; G27 only numeric; no all-n value."],
    prior_art=["Lasserre level-2 exactness on C5,C7,C5^2 is consistent with small-alpha exactness; K_n/Kbar_n textbook; certificates are new exact artifacts."],
    notes=["Strongest exact content of phase 1; independently reproduced."],
)

add(
    id="P1-RHO2-CALIBRATION-BASICS",
    title="Dense rho_2 calibration: all graphs n<=6, named graphs to 15 vertices, G27, plain/signed/pos variants",
    claim="rho_2 equals alpha on all 208 unlabeled graphs with n<=6 and on all named small graphs tested (Petersen, Groetzsch, Paley13, C9bar, etc.); plain, signed and positivity variants coincide; rho_2(G27)=6.",
    files=[P + "lead/outputs/lead_rho2_basics.json", P + "lead/outputs/h2_n6_rho.json", P + "w1_h2_monotonicity/outputs/01_verify_rho2.json",
           P + "w1_h2_monotonicity/outputs/02_exhaustive_n6.json", P + "w1_h2_monotonicity/outputs/03_structured_h2.json",
           P + "w3_asymptotics_theta/outputs/01_rho2_calibration.json", P + "w5_certification/outputs/rho2_values.json", P + "w5_certification/outputs/rho2_values_big.json"],
    laws_checked=["rho_2>=alpha; rho_2<=theta; variant comparison plain/signed/pos; solver agreement CLARABEL/SCS"],
    exact_checks=["my independent 20_lasserre2_indep.py reproduces lead's 13-graph table within 1.1e-9 (outputs/20_lasserre2_basics.txt, 21_verify_pod_s_phase1.txt check 1); w1 20-graph table passes known alpha (max error 5.96e-5, from SCS tolerance; CLARABEL ~1e-8)",
                 "lead h2_n6_rho: 208 graphs, max|rho2-alpha|<=1.33e-7 (CLARABEL); w1 n6: max_abs_rho2_minus_alpha=1.33e-7, CLARABEL vs SCS diff<=1.02e-4; rho_2(G27) SCS=6.000000000003=alpha(G27) (w5 big) ; rho_2(C5xC7) SCS=6.99999727~7 (w2)",
                 "w3 01: plain=signed=pos values coincide on K1..K3,Kbar2,Kbar3,P2..P7,C4,C5,C6,C7,C7bar (16 graphs), all =alpha within solver tolerance"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Numerical SDP values (solver tolerance); exact only for C5,C7,C5^2,K_n,Kbar_n. rho_2=alpha observed on small graphs is empirical; not a general theorem."],
    prior_art=["Level-2 Lasserre is known to be exact on many small/perfect-like graphs; consistent with Bucket-27 finite-level values for C7^n (n=1..3)."],
    notes=["Useful calibration; does not by itself give any sub-theta all-n bound."],
)

add(
    id="P1-RHO2-C5SQ-C5XC7-TARGETS",
    title="w2 symmetry-reduced targets: rho_2(C5^2)=5, rho_2(C5 boxtimes C7)=7 (numeric), alpha(C5xC7)=7 exact",
    claim="Symmetry-reduced (Aut-invariant) SDP on C5^2 and C5x C7; alpha by HiGHS; theta SDP; sandwich for C5^2 pins rho_2=5.",
    files=[P + "w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json", P + "w2_h3_submultiplicativity/scripts/02_targets_c5sq_c5xc7.py", P + "w2_h3_submultiplicativity/scripts/rho2_lib.py"],
    laws_checked=["invariant optimizer exists for convex SDP with finite symmetry group (averaging); symmetry reduction exact if group action preserves constraints",
                  "C5^2: alpha=5=MILP, theta=5, rho_2 SCS 4.9999999159 -> rho_2(C5^2)=5 exact via alpha<=rho2<=theta",
                  "C5xC7: alpha MILP 7 optimal, theta 7.418529, rho_2 SCS 6.99999727 -> numeric rho_2~7 (not exact; 7<=rho2<=7.4185)"],
    exact_checks=["alpha(C5xC7)=7 re-verified? HiGHS reports optimal value 7 with witness of size 7; independent alpha(C5xC7) not recomputed here (witness size 7 matches alpha>=7; upper bound 7 via HiGHS dual). C5^2 alpha=5 independently verified (my 00: alpha_sq=5)",
                 "my independent SCS rho_2(C5^2)=4.9999125 (below alpha => solver noise) and level1=5.000000001 => exact sandwich rho_2(C5^2)=5 confirmed",
                 "w2 01_verify_small reproduces generic SDP values on 20 graphs (C5=2, C7=3, C4=2, C6=3, P3=2, K_n=1, Kbar_n=n, ...)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["C5xC7 rho_2 numeric only (SCS 6.99999727; not certified =7). No C7^2 value: w2/w3 attempts were still running/killed at snapshot."],
    prior_art=["C5^2 exact value consistent with Lasserre level-1=theta=5=alpha; C5xC7 alpha standard."],
    notes=["C5^2 exact ratio rho_2(C5^2)/(rho_2(C5))^2 = 5/4 is the binding H3 constant lower bound."],
)

add(
    id="P1-H2-COHOM-MONOTONICITY",
    title="H2 (cohomomorphism monotonicity of rho_2): exhaustive n<=6 + structured tests + pushforward construction",
    claim="rho_2 is cohomomorphism-monotone: hom(Gbar->Hbar) => rho_2(G)<=rho_2(H). Lead/w1 exhaustively test all unlabeled graphs n<=6; w1 proposes pushforward proof nu(U)=mu(prod_{h in U} sum_{g in phi^{-1}(h)} x_g) with clique fibers, numerically verified on C5->C7 and C7bar->C5.",
    files=[P + "lead/outputs/h2_n6.json", P + "lead/outputs/h2_n6.log", P + "lead/scripts/h2_n6.py", P + "lead/scripts/h2_small.py",
           P + "w1_h2_monotonicity/outputs/02_exhaustive_n6.json", P + "w1_h2_monotonicity/scripts/04_pushforward_product.py", P + "w1_h2_monotonicity/outputs/04_pushforward_product.json", P + "w1_h2_monotonicity/outputs/03_structured_h2.json"],
    laws_checked=["L2 cohom order: G<=_c H iff hom(Gbar->Hbar); H2 is rho_2 monotone in this order",
                  "pushforward proof audit: fibers of a cohomomorphism are cliques in G (two distinct vertices in one fiber cannot be nonadjacent); for independent U in H, expansion product over fibers; for edge h~h' in H, mu(S_h S_h')=0 because any g in fib(h),g' in fib(h') are adjacent or equal in G (contrapositive of cohomomorphism); moment matrix PSD from mu(P^2)>=0 for degree<=2 polynomials P in the S_h; objective sum_h nu({h})=sum_g mu_g; hence rho_2(G)<=rho_2(H)"],
    exact_checks=["lead h2_n6: 13556 cohom pairs, 1 reported 'violation' G=E5 -> H=(6,5)=K1,5: rho_2(E5)=5.000000007, rho_2(K1,5)=4.999949014. AUDIT: K1,5 has independent set {1,2,3,4,5} of size 5 => alpha=5 => rho_2(K1,5)>=5 mathematically; reported value below alpha is solver error (CLARABEL 'optimal_inaccurate'). My independent CLARABEL rho_2(K1,5)=5.000000020. So NO genuine H2 violation; witness phi=[1,2,3,4,5] is valid (maps E5 to 5 distinct nonadjacent leaves).",
                 "w1 exhaustive n6: 208 graphs, 28594 cohom pairs, H2_violations=[], H2_holds=True, tolerance 1e-4, min margin -1.6e-7; max_abs_rho2-alpha=1.33e-7; max CLARABEL-SCS diff=1.02e-4",
                 "w1 structured H2: 11 graphs up to 15 vertices, 58 pairs, no violations; surjective-hom pairs 7, no violations (C5<->C5bar, C7->C5 etc.)",
                 "w1 pushforward numeric: C5->C7 injective cohom (phi=[0,0,2,2,4]? fibers are cliques, cohom valid), rho/objectives 2=2 feasible PSD; C7bar->C5 non-injective, objectives 2=2 feasible PSD"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["Full proof is in w1 submission.md §3 (pushforward of degree-4 pseudo-distribution along a cohomomorphism; fibers cliques; F_h^2=F_h; F_h F_h'=0 on H-edges; moment matrix B M B^T PSD; objective preserved). My independent check of the algebra (fibers cliques; S_h S_h'=0 when h~h' by contrapositive of cohomomorphism; N PSD from mu(P^2)>=0 for degree<=2 polynomials; objective sum_h nu_h=sum_g mu_g) confirms it is valid for all finite graphs.",
                "Exhaustive n<=6 test is not a proof; all 208 graphs have rho_2=alpha (numerically), so the test is effectively alpha-monotonicity. Lead's n<=6 code tested only injective maps (13556 pairs); w1's non-injective-inclusive run has 28594 pairs and 0 violations."],
    prior_art=["Lasserre bounds are generally not automatically cohom-monotone; if the pushforward proof is completed this is a new structural theorem."],
    notes=["Sole 'violation' in lead run is a solver accuracy artifact (rho_2<alpha); w1's independent run has 0. H2 not refuted; likely provable by pushforward."],
)

add(
    id="P1-H3-CONSTANT-SUBMULT",
    title="H3 constant-C strong-product submultiplicativity of rho_2: empirical ratios and exact lower bounds on C",
    claim="rho_2(G boxtimes H) <= C rho_2(G) rho_2(H) for a universal constant C. Small-product ratios are ~1; C5^2 forces C>=5/4; C5xC7 >=7/6; C7^2 >=10/9. H3 is NOT proved.",
    files=[P + "lead/outputs/h3_small.json", P + "w2_h3_submultiplicativity/outputs/01_verify_small.json", P + "w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json", P + "w2_h3_submultiplicativity/scripts/fourier_block.py"],
    laws_checked=["L3 submultiplicativity up to constant C; supermultiplicativity gives ratio >=1; H3 gives ratio <=C"],
    exact_checks=["lead h3_small: 115 pairs among graphs n<=4, max ratio 1.000000041 (all <=1+1e-5)",
                 "exact lower bounds: C >= rho_2(C5^2)/rho_2(C5)^2 =5/4=1.25 (exact: rho_2(C5)=2, rho_2(C5^2)=5=alpha=theta); C>=alpha(C5xC7)/(rho_2(C5)rho_2(C7))=7/6=1.1667 (alpha(C5xC7)=7 exact MILP; rho_2(C5)=2,rho_2(C7)=3 exact); C>=alpha(C7^2)/(rho_2(C7)^2)=10/9",
                 "w2 C5xC7 numeric ratio rho_2(C5xC7)/(2*3)=6.99999727/6=1.1666662 <=5/4; C5xC5 exact ratio 5/4 saturates C>=5/4",
                 "no C7^2 value available at snapshot (w2 02b and w3 c7sq SDP runs not finished/killed)"],
    verdict="CONDITIONAL",
    proof_gaps=["H3 is OPEN: no proof of any finite universal C. It is logically compatible with supermultiplicativity (1<=ratio<=C).",
                "Even a proof of H3 with any finite C would not give a strict bound: with supermultiplicativity F_2 exists, and H3 only makes F_2<=? multiplicative; finite-level rho_2(C7)=3<theta does NOT imply F_2<theta because F_2=sup_n rho_2(C7^n)^{1/n} can rise to theta."],
    prior_art=["Phase 0 H3 open; C>=5/4 from C5^2 recorded there and re-derived exactly."],
    notes=["C=1 is FALSE (C5^2 ratio 5/4). H3 remains the main unproved law of the phase-0 closure theorem (though F_2 existence no longer needs it thanks to supermultiplicativity).",
           "w2 ratio facts: R(G,H)>=1 always; R<=d(G)d(H) with d=theta/rho_2; d(C5)=1.118, d(C7)=1.106, d(G27)=1.5, Paley(17) d=1.374, Paley(29) d=1.345, Mycielski complements M_k d=1.118->1.1999->1.2647->1.3194; no witness of unbounded R; R(C7,C7) in [10.00628/9,10.01476/9]=[1.11181,1.11275] using the w3/Stage41 bracket; observed sup R remains 5/4 at (C5,C5)."],
)

add(
    id="P1-F2-CLOSURE-STATUS",
    title="F_2(G)=lim_n rho_2(G^n)^{1/n}: well-defined via supermultiplicativity; no strict bound below theta; theta-tight prior-art claim",
    claim="With supermultiplicativity F_2(G)=sup_n rho_2(G^n)^{1/n} exists and F_2(G)>=Theta(G); F_2 is a valid all-n upper-bound functional (not necessarily a spectral point). Strict F_2(C7)<theta would require rho_2(C7^n) <= (c theta)^n for infinitely many n with c<1. w4 argues prior Bucket-27 fixed-level theta-tightness gives F_2(C7)=theta.",
    files=[P + "lead/SUPERMULTIPLICATIVITY.md", P + "w4_alternative_closure/README.md", P + "w4_alternative_closure/outputs/closure_ledger.json"],
    laws_checked=["L1 F_2>=Theta (rho_2>=alpha, lim alpha^{1/n}=Theta); existence by supermultiplicative Fekete",
                  "relative-gap criterion: F_liminf(C7)=theta*liminf r_n^{1/n}, r_n=rho_2(C7^n)/theta^n; strict iff exponential absolute deficit infinitely often",
                  "spectral point? F_2 is cohom-monotone (if H2) and normalized; multiplicity/submultiplicativity not established (H3 open); supermultiplicative is opposite direction",
                  "theta-tight claim: rho_2(C7^n)/theta^n -> 1 would give F_2(C7)=theta"],
    exact_checks=["rho_2(C7)=3 exact (w5 rational dual; my independent verification); rho_2(C7^2)=10.0170797579 numeric (w3 SCS optimal_inaccurate; alpha=10, theta^2=11.0069; root 3.1650); recorded level-2+ C7^4 lower bound 114.630277 root 3.272087<theta; no finite-level exponential deficit established",
                 "F_2(C7) = sup_n rho_2(C7^n)^{1/n} >= max(3, sqrt(10)=3.1623, (114.6303)^{1/4}=3.2721, Theta=3.25884) and <=theta",
                 "w4 Theorem 1/Theorem 3 proofs audited valid; w4 cites prior Bucket-27 for fixed-level ratio->1. CAVEAT: Bucket-44/dual-frontier A2(c) record the coupled S3 theta_3 ratio->1 as UNDECIDED (root limit theta proved via a constant-beta lift for theta_3); no analogous lift/proof for rho_2 is supplied in Pod S phase-1 files. SCOPE CAVEAT (w3 submission §3 + my audit): Bucket-27 conditioning is stated for the WEAKER fixed-level Terwilliger/k-point hierarchy theta_k (theta_3(C7^2)=10.259283>rho_2(C7^2)~10.01) and does NOT automatically lower-bound the STRONGER level-2 Lasserre rho_2; an extra conditioning lift (e.g. rho_2(G)>=theta(G-N[v])) is unverified. Hence w4 RHO_2-KILLED-theta-tight is an UNSUPPORTED scope extension; F_2(C7)=theta is a plausible prior-art expectation, NOT proved."],
    verdict="CONDITIONAL",
    proof_gaps=["No all-n proof that F_2(C7)<theta; no all-n proof that F_2(C7)=theta (prior-art citation only). Even proving F_2(C7)=Theta would not bound Theta below theta.",
                "No finite-level (n<=4) values for rho_2(C7^n) beyond recorded lower bounds; C7^2 SDP attempted by w2/w3 did not finish at snapshot."],
    prior_art=["Phase 0 w2 closure theorem; w4 Theorem 1-4; Bucket 27 (recorded fixed-level Terwilliger/Lasserre theta-tightness); Bucket 44 / dual-frontier A2(c) (ratio undecided for coupled S3 theta_3; root limit theta proved via beta lift)."],
    notes=["As a strict upper-bound route F_2 is not proved and is expected/argued theta-tight; no complete proof of Theta<theta."],
)

add(
    id="P1-FIXED-LEVEL-CLOSURE-THEORY",
    title="w4 closure theory: F_liminf validity, relative-gap criterion, local redundancy theorem, finite pointwise-min theorem",
    claim="(T1) F_liminf(G)=liminf rho(G^n)^{1/n}>=Theta for any rho>=alpha, no H2/H3 needed. (T3) relative-gap criterion for rho<=theta. (T4) finite pointwise min of theta-tight closures is theta-tight. (T5) local redundancy theorem: for C7^n n>=2, any permutation-invariant convex relaxation STAB<=R<=TH with value<=theta^n has uniform optimizer of density <=(theta/7)^2<1/3, so all odd-cycle and clique inequalities are redundant on powers.",
    files=[P + "w4_alternative_closure/README.md", P + "w4_alternative_closure/outputs/01_structural_certificates.json", P + "w4_alternative_closure/outputs/closure_ledger.json"],
    laws_checked=["T1 proof: rho(G^n)^{1/n}>=alpha(G^n)^{1/n}->Theta by Fekete",
                  "T3 proof: rho(C7^n)^{1/n}=theta r_n^{1/n}; liminf<theta iff r_n<=(1-eps)^n infinitely often",
                  "T4 proof: finite intersection of eventual lower bounds",
                  "T5 proof: averaging optimizer over Aut => uniform optimizer; density c<= (theta/7)^n <= (theta/7)^2 < (10/21)^2=100/441<1/3 (theta<10/3 via cubic p(3)=-8,p(10/3)=13/27,p'>0); odd cycle L: Lc<=L/3<=(L-1)/2; clique |K|<=2^n: |K|c<=(2theta/7)^n<1"],
    exact_checks=["theta<10/3 certified rationally (p(3)=-8, p(10/3)=13/27, p'>0 on [3,10/3])",
                 "my exact checks (21_verify): (theta/7)^2<1/3 (0.22463), theta/7>1/3 (0.47395); 2theta/7<1 (0.94790); C5 (sqrt5/5)^2=1/5<1/3, sqrt5/5>1/3, 2sqrt5/5<1; 5*Theta_lo^2=53.1002>49",
                 "w4 VSC recompute (03): C5^1=2.00000008, C7^1=3.00000001, C5^2=5.00000000, C7^2=10.93672207 matching recorded 2,3,5,10.936722072597528"],
    verdict="PROVED_FRAGMENT",
    proof_gaps=["T5 as stated assumes R(C7^n)<=theta^n and permutation invariance; valid. Fixed-level theta-tightness (used in RHO_2/RHO_MIN entries) is prior-art citation, not reproved here."],
    prior_art=["w4 Theorems 1,3,4,5 are elementary/valid; T5 extends odd-cycle/clique redundancy beyond theta to any invariant relaxation; consistent with prior Bucket-27 fixed-level kill."],
    notes=["Important structural clarification: pointwise min of theta-tight closures is dead; local cuts cannot bite on powers n>=2."],
)

add(
    id="P1-RHO-OC-ODD-CYCLE-THETA",
    title="w4 new candidate: odd-cycle-closed theta body rho_OC(G)=max{sum x: x in TH(G), x(C)<=(|C|-1)/2 all odd cycles C}",
    claim="rho_OC(C5)=2, rho_OC(C7)=3, rho_OC(C7^n)=theta(C7)^n for all n>=2, rho_OC(C5^n)=theta(C5)^n for n>=2, rho_OC(G27)=9; closure rate liminf rho_OC(C7^n)^{1/n}=theta; G27=9>7 fails quality gate.",
    files=[P + "w4_alternative_closure/README.md", P + "w4_alternative_closure/outputs/02_odd_cycle_theta.json", P + "w4_alternative_closure/outputs/closure_ledger.json"],
    laws_checked=["L1 normalization alpha<=rho_OC<=theta (STAB subset by odd-cycle inequality; inequality valid on stable sets)",
                  "L3-validity as Theta bound: rho_OC(C7)=3 < Theta_lo=3.25884 => rho_OC is NOT a theta/Theta upper bound (fails L3 somewhere necessarily); closure liminf =theta not <theta",
                  "uniform theta point feasibility: n>=2 density (theta/7)^n<1/3; G27 density 1/3, omega=3"],
    exact_checks=["exact inequalities verified: (theta/7)^2<1/3, theta/7>1/3 (n=1 cut), 2theta/7<1; C5 analogues; G27 omega=3 density 1/3",
                 "rho_OC(C7^n)=theta^n for n>=2: upper since subset of TH<=theta^n; lower since uniform theta point x=(theta/7)^n 1 is in TH(C7^n) and satisfies all odd cycle constraints L( theta/7)^n <= L/3 <=(L-1)/2; sum = theta^n. Exact.",
                 "rho_OC(C7)=3=alpha(C7); rho_OC(C5)=2=alpha(C5); G27=9=theta(G27) (uniform density 1/3; odd cycles tight at L=3)"],
    verdict="REFUTED",
    proof_gaps=["Not a strict closure: exactly theta on all powers n>=2; at n=1 it is 3<Theta so not even an upper bound on Theta. Fails G27 quality (9>7)."],
    prior_art=["theta body + odd cycle inequalities; local redundancy theorem explains failure; no prior sub-theta point."],
    notes=["Clean new exact structural negative result (valid fragment: exact all-n evaluation). Candidate killed."],
)

add(
    id="P1-RHO-CLQ-CLIQUE-THETA",
    title="w4 candidate: clique-closed theta body rho_clq(G)=max{sum x: x in TH(G), x(K)<=1 all cliques K}",
    claim="rho_clq equals theta on C5, C7, C5^2, C7^2, G27 and all powers; no improvement.",
    files=[P + "w4_alternative_closure/README.md", P + "w4_alternative_closure/outputs/02_odd_cycle_theta.json", P + "w4_alternative_closure/outputs/closure_ledger.json"],
    laws_checked=["alpha<=rho_clq<=theta; uniform theta point satisfies clique inequality because (2theta/7)^n<1 and 2sqrt5/5<1; G27 omega=3,density 1/3 equality"],
    exact_checks=["(2theta/7)=0.9479049<1; 2sqrt5/5=0.894427<1; G27 density 1/3, omega=3 => 3*(1/3)=1",
                 "theta values SDP: C5 2.23606798, C7 3.3176672, C5^2 5.0000000, C7^2 11.0069157, G27 9.0000001 (w4 02; CLARABEL/SCS)"],
    verdict="REFUTED",
    proof_gaps=["Equals theta on tested graphs/powers -> no strict gap; not new."],
    prior_art=["Lovasz theta body; clique inequalities; Bucket-27."],
    notes=["Dead (trivial theta)."],
)

add(
    id="P1-RHO-MIN-HYBRID",
    title="w4 candidates: pointwise-min closures RHO_MIN=min(theta,rho_clq,rho_OC,rho_2,VSC,H_f) and hybrid min(rho_OC,H_f)",
    claim="Pointwise minima could combine finite-level drops of components; G27-repaired hybrid min(rho_OC,H_f) passes G27<=7.",
    files=[P + "w4_alternative_closure/outputs/closure_ledger.json", P + "w4_alternative_closure/README.md"],
    laws_checked=["min of valid upper bounds is valid (L1); min of theta-tight closures is theta-tight (Theorem 4, valid); hybrid: for n>=2 rho_OC(C7^n)=theta^n < (7/2)^n=H_f(C7^n) so hybrid=theta^n; n=1 gives min(3,7/2)=3; closure rate theta"],
    exact_checks=["finite_min_theorem valid: if rho_i(C7^n)^{1/n}->theta for finitely many i, then min_i rho_i(C7^n)^{1/n}->theta (eventual lower bounds intersect finitely)",
                 "hybrid G27=min(9,7)=7 passes <=7 quality gate but closure still theta"],
    verdict="REFUTED",
    proof_gaps=["No component has a proved strict closure rate below theta (VSC open; rho_2 prior theta-tight); min cannot create strictness from theta-tight components."],
    prior_art=["Pointwise min of spectral points not multiplicative; finite-min theorem valid."],
    notes=["No new engine; G27-repaired hybrid still theta-tight."],
)

add(
    id="P1-VSC-CLOSURE-ANALYSIS",
    title="w4: variable-split closure VSC recomputed and analyzed (prior finite-level candidate)",
    claim="VSC(C5)=2, VSC(C7)=3, VSC(C5^2)=5, VSC(C7^2)=10.9367220726; roots 3, 3.3070715, 3.3175138 rise to theta; relative gaps to theta^n shrink 46x from n=2 to n=3; F_VSC(C7) in [3.3175138407, theta]; no useful closure proof.",
    files=[P + "w4_alternative_closure/outputs/03_vsc_recompute.json", P + "w4_alternative_closure/scripts/03_vsc_recompute.py", P + "w4_alternative_closure/outputs/01_structural_certificates.json"],
    laws_checked=["alpha<=VSC<=theta; VSC not submultiplicative (VSC(C5)=2<sqrt5, VSC(C5^2)=5>4); finite-level roots not Theta bounds"],
    exact_checks=["my 21 verification: C5^1 2.00000008, C7^1 3.00000001, C5^2 5.00000000, C7^2 10.93672207 match recorded values",
                 "relative gaps: n=1 0.09575, n=2 0.0063772, n=3 0.00013868; gap ratios 0.0666 (n2/n1), 0.02175 (n3/n2) => 46x shrink n2->n3",
                 "constant-c thresholds: c=3.30 fails n=2,3; c=sqrt(11) passes n=2 fails n=3; root_n3 passes n=2, equality at n=3"],
    verdict="PRIOR_ART",
    proof_gaps=["No exponential absolute deficit; VSC(C7^n)/theta^n->1 is consistent with data and unproved; VSC(C7^3) is SCS-only from prior record.",
                "No all-n bound: VSC roots are NOT Theta bounds."],
    prior_art=["Phase-0 recorded VSC values (HANDOFF Sec.2; 2026-12-18_split-closure); w4 recomputation agrees; VSC was already closed as finite-level curiosity."],
    notes=["Confirms phase-0 closure; no new candidate."],
)

add(
    id="P1-W5-CERTIFICATION-ANCHORS",
    title="w5 certification backdrop: anchors recheck, exact certificates, dual/primal solver receipts",
    claim="Rechecks theta constants, alpha, Haemers G27, exact rho_2 certificates; primal/dual solver agreement for CLARABEL and SCS.",
    files=[P + "w5_certification/outputs/anchors_recheck.json", P + "w5_certification/outputs/exact_certificates.json", P + "w5_certification/outputs/rho2_values.json", P + "w5_certification/outputs/rho2_values_big.json"],
    laws_checked=["primal/dual residuals recorded; exact rational certificates verified in Q"],
    exact_checks=["my 22 independent verification: C5/C7 exact rational dual PSD and constraints verified; C5^2 sandwich; K_n/Kbar_n exact proofs in w5",
                 "w5 rho2 dual/primal differences <= ~1e-7 CLARABEL; SCS errors up to ~1e-4 on some graphs; exact certificates independent of solver"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Numerical solver values are labelled; exact only where certified."],
    prior_art=["Phase-0 w5 calibration suite reused."],
    notes=["Supports exact claims; no new candidate."],
)

add(
    id="P1-W5-AUDIT-RECHECKS",
    title="w5 independent rechecks: H2 violation artifact, w2 SCS under-estimates, cohom pair count discrepancy",
    claim="Independent rho2_eval recheck of the lead's single H2 'violation' (E5 -> K1,5) and reproduction of w1/w2 tables; flags numerical discrepancies.",
    files=[P + "w5_certification/outputs/h2_violation_recheck.json", P + "w5_certification/outputs/reproduce_findings.json", P + "w5_certification/scripts/reproduce_findings.py"],
    laws_checked=["rho_2>=alpha must hold; any solver value below alpha is error; exact alpha comparison"],
    exact_checks=["w5 h2_violation_recheck: alpha(E5)=5, alpha(K1,5)=5 exact; phi=[1,2,3,4,5] is a valid hom(E5bar->K1,5bar); independent CLARABEL recheck gives rho_2(E5)=5.0000000075 and rho_2(K1,5) (primal) ~5 (see file) -> lead's rho_H=4.999949 is solver error below alpha",
                 "w5 reproduce_findings: 18 w1 calibration cases reproduced (max abs diff CLARABEL 5.09e-8); w1 01 vs lead basics agree; flags w2 C5^2 rho2_SCS=4.9999999159 < alpha=5 (underestimate 8.4e-8) and w2 C5xC7 rho2_SCS=6.99999727 < alpha=7 (underestimate 2.7e-6); flags lead pair count 13556 (injective-only hom check) vs w1 28594 (non-injective allowed)",
                 "rho2_table_check: values within 1e-4 tolerance of alpha for K1..K5,Kbar2..Kbar5,P3..P6,C4..C7,C7bar; 0 fails"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Solver accuracy limits: SCS/CLARABEL can return values slightly below alpha (exact lower bound) — must clamp/report as numerical; exact certificates only for C5,C7,C5^2,K_n,Kbar_n."],
    prior_art=["Independent verification consistent with my 21 checks (H2 artifact, C5^2 sandwich)."],
    notes=["Confirms the H2 'violation' is an artifact and corroborates my analysis."],
)

add(
    id="P1-W1-GAP-SEARCH",
    title="w1 search for a graph with rho_2 > alpha",
    claim="No graph with rho_2(G)>alpha(G)+1e-4 found: exhaustive n<=6 (208 graphs), structured named graphs up to 15 vertices (Petersen, Groetzsch, Paley13, C9bar...), random n=7..10 (16 graphs) and Petersen complement all have rho_2=alpha to solver accuracy.",
    files=[P + "w1_h2_monotonicity/outputs/05_gap_search.json", P + "w1_h2_monotonicity/scripts/05_gap_search.py", P + "w1_h2_monotonicity/outputs/03_structured_h2.json"],
    laws_checked=["rho_2>=alpha; gap where H2 could be non-trivial because alpha itself is cohom-monotone"],
    exact_checks=["16 random graphs n=7..10: rho_2-alpha between -3.6e-7 and +2.4e-9 (all within 1e-4 tolerance; positive entries are solver noise); Petersen complement alpha=2 rho_2=2.0000000002",
                 "structured extended: Groetzsch n=11 alpha=5 rho_2=4.9999999966; Paley13 alpha=3 rho_2=3.0000000131; C9bar alpha=2 rho_2=2.0000000002; etc."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Numerical screen only; no proof that rho_2=alpha for all graphs (known false in general for Lasserre level 2 on some graphs, but not found here); C7^2 pending."],
    prior_art=["Lasserre level 2 is often exact on small-alpha graphs; prior H22-001/W-01 note Haemers/theta tightness on small type graphs."],
    notes=["Explains why finite H2 tests are automatically satisfied; general pushforward proof is needed and appears valid."],
)

add(
    id="P1-RHO2-C7SQ-VALUE",
    title="w3: certified bracket for rho_2(C7^2): [10.006281876, 10.014761949]; alpha=10, theta^2=11.0069",
    claim="Relayed Stage-41 certified bracket (strict-PD primal LB / CLARABEL certified dual UB; raw CLARABEL 10.0128): 10.006281876191439 <= rho_2(C7^2) <= 10.014761948714701. exact alpha(C7^2)=10; theta(C7^2)=11.006915699; Bucket-27 3-point Terwilliger theta_3(C7^2)=10.259283. w3's own symmetry SCS gave 10.017079757949 (optimal_inaccurate; 0.023% ABOVE certified UB, not certified).",
    files=[P + "w3_asymptotics_theta/submission.md", P + "w3_asymptotics_theta/outputs/02_rho2_c7sq.json", P + "w3_asymptotics_theta/scripts/02_rho2_products.py", P + "w3_asymptotics_theta/scripts/rho2lib.py", P + "w2_h3_submultiplicativity/scripts/02b_target_c7sq.py"],
    laws_checked=["rho_2>=alpha: bracket >= 10.00628 >= alpha=10 OK; rho_2<=theta: <=10.01476 <= 11.00692 OK; symmetry reduction exact (Aut(C7^2) invariance; invariant optimizer exists by averaging)",
                  "plain rho_2 = Stage-41 Las_2^signed (PSD forces mu_S>=0 for |S|<=2); Las_2^+ adds mu_{3,4}>=0 and is slightly tighter: [10.001019582,10.010978898]",
                  "first genuine rho_2>alpha gap observed (bracket above 10 by 0.006-0.015); explains why finite H2 tests on rho_2=alpha graphs were vacuous"],
    exact_checks=["exact alpha(C7^2)=10 (my 00 x 2; w3 MILP code_size 10 witness [0,2,12,15,17,26,29,31,41,46])",
                 "w3 submission: authoritative C7^2 numbers are Stage-41 certified bracket [10.006281876191439,10.014761948714701] (raw CLARABEL 10.0128); Las_2^+ bracket [10.001019582,10.010978898]; both far below theta^2=11.006915699 and below theta_3(C7^2)=10.259283",
                 "w3's independent symmetry SCS: 49 vertices basis 1030, 237 orbit moments, 10 blocks (44+9x42), value 10.017079757949, status optimal_inaccurate, build 13.3s solve 21.5s; this exceeds certified UB 10.014762 by 0.0023 => not certified (w3 does not use it as authoritative)",
                 "root bracket: [sqrt(10.006281876)=3.163270756, sqrt(10.014761949)=3.164610869] (theta=3.317667)",
                 "DISCREPANCY w2 vs w3: w2 02b_target_c7sq.json reports only the rigorous bracket [10,11.0069] (alpha,theta) and says numeric rho2(C7^2) not obtained (SCS invariant/Fourier runs not completed, killed at wrap-up); w3 relays the sharper Stage-41 certified signed bracket [10.006281876,10.014761949] = plain rho_2. w3 supersedes w2 on the sharp bracket; I have not independently re-derived the Stage41 certificate."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Certified bracket is recorded Stage-41 strict-PD primal/CLARABEL dual data relayed by w3; not independently re-derived here. w2 02b direct CLARABEL/SCS runs did not complete at snapshot. SCS value 10.01708 is inaccurate (above certified UB) and must not be quoted."],
    prior_art=["Stage-41 certified Las_2^signed/plus values; Bucket-27 3-point Terwilliger theta_3; Bucket-44."],
    notes=["Plain rho_2(C7^2) is strictly above alpha=10 (by ~0.006-0.015) yet far below theta^2; root in [3.16327,3.16461]. No all-n conclusion."],
)

add(
    id="P1-W3-ASYMPTOTICS",
    title="w3 asymptotics analysis: recorded Las_2^+ root sequence tends to theta, no exponential absolute deficit; Aitken > theta",
    claim="Recorded Stage41 Las_2^+ intervals for C7^n (n=1..4) give midpoint roots 3, 3.16323, 3.23958, 3.27828 rising to theta=3.31767; deficits 0.3177,0.1544,0.0781,0.0394 shrink ratio ~0.50 per step; geometric fit ratio 0.4993, Aitken(n=2,3,4)=3.31809 slightly above theta; plain rho_2(C7^2) certified bracket [10.00628,10.01476], root [3.16327,3.16461].",
    files=[P + "w3_asymptotics_theta/outputs/03_asymptotics_analysis.json", P + "w3_asymptotics_theta/scripts/03_asymptotics_analysis.py", P + "w3_asymptotics_theta/outputs/02_rho2_c7sq.json"],
    laws_checked=["no finite-level number quoted as Theta bound; recorded Stage41 Las_2^+ intervals labelled recorded; plain rho_2(C7^2) numeric"],
    exact_checks=["pos midpoint roots {1:3.0, 2:3.1632259831, 3:3.2395751200, 4:3.2782832109}; deficits {1:.3176672, 2:.1544412, 3:.0780921, 4:.0393840}; deficit ratios {.48617,.50564,.50433}; Aitken n2-4 3.3180885951 > theta (finite-sample extrapolation)",
                 "recorded pos value ratios to theta^n: .90425,.90906,.93103,.95338 (increasing toward 1); root ratios: .90425,.95345,.97646,.98813",
                 "plain w3 SCS rho_2(C7^2)=10.01707976 root 3.164977; recorded Las_2^+ interval [10.00102,10.01098] is lower as expected for stricter positivity variant"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Data-analysis/extrapolation only: recorded Stage41 values for a variant (Las_2^+), 4 data points; does NOT prove F_2(C7)=theta nor <theta. Aitken slightly above theta shows extrapolation noise; limit conjecturally theta."],
    prior_art=["Stage41 Las_2^+ intervals (m1_wp1_1_c7_results.json, m1_wp1_3_c7_pow4_results.json) cited by w3; Bucket-27 fixed-level theta-tightness context."],
    notes=["Consistent with F_2(C7)=theta (no strict bound); no exponential absolute deficit in recorded data."],
)

add(
    id="P1-FINAL-ROOT-DOCS-AUDIT",
    title="Final Pod S root docs (13:47): README/LEDGER/BLOCKER/PHASE1_RESULTS/POD_REPORT audited for S0 compliance and late overclaims",
    claim="Pod S root docs present 13:47 EST; LEDGER P1-P21, BLOCKER A1/A2/C/D, PHASE1_RESULTS sections 1-6, POD_REPORT. Summary: H2 proved, supermultiplicativity proved, H3 open C>=5/4, F_2 theta-tight by strong numerical evidence (not proof), alternative closures killed, weighted-C5 reduction remains not established (not addressed this phase), corridor unchanged, no unproved all-n claim promoted to Theta bound.",
    files=[P + "README.md", P + "LEDGER.md", P + "BLOCKER.md", P + "PHASE1_RESULTS.md", P + "POD_REPORT.md", P + "POD_REPORT.json", P + "ROSTER.json", P + "lead/submission.md"],
    laws_checked=["S0 compliance: LEDGER P20 'Recorded C(C5,P)<lambda(C5,P)=>Theta(C7)<theta remains not established (Step-19 letters/Thm D2 point the other way); not addressed this phase'; BLOCKER D and PHASE1_RESULTS §6.4 same substance; POD_REPORT 'weighted-C5 reduction audit remains'. NO relapse; route not revived. Label wording is softer than Phase-0 'NOT A PROOF ROUTE' (OPEN/AUDIT) but mathematically corrected.",
                  "L1-L6: root docs state H2 proved, supermultiplicativity proved, H3 open, F_2 exists >=Theta; no all-n bound below theta claimed; finite-level numbers labelled certified brackets from Stage-41 or numeric.",
                  "late-overclaim check: POD_REPORT headline 'F_2 is not a valid spectral point' and README 'F_2 is theta-tight and not a spectral point' are stronger than proved; see notes.",
                  "parameter/table consistency: LEDGER P12-P14 rho_OC/rho_clq/min values match w4; P9 exact certs match w5; P6 brackets match w3/Stage-41; P2/P3 proofs match w1/lead; P17 direction correction correct."],
    exact_checks=["S0: nearest positive claim about weighted C5 in final docs is only 'not established/points the other way/not addressed/remains open' — no 'gap implies Theta(C7)<theta' assertion; phase-1 files contain no weighted-C5 candidate or reduction claim.",
                 "theta values in root docs: theta(C7)=3.3176672073940954; theta^2=11.006915699018139; theta^3=36.51728326918374; my 00/01 independently match.",
                 "H3 thresholds in BLOCKER: theta/(5/4)^{1/4}=3.137656..., theta/(5/4)^{1/8}=3.226406..., theta/(5/4)^{1/10}=3.244455...; arithmetic checks (theta/C^{1/n}).",
                 "P18 artifact key: lead flagged n=6 H2 'violation' Kbar5 -> cone(Kbar5)=K1,5, alpha=5; my independent check confirms artifact (rho_2(K1,5)>=alpha=5; CLARABEL 5.00000002)."],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Wording issues only (not mathematical claims of a Theta bound): (1) README/POD_REPORT/LEDGER P5 assert F_2 'is not a spectral point' / 'not a valid spectral point'. Proved: H2 monotone, normalization, supermultiplicativity, F_2 exists >=Theta. NOT proved: F_2 is not a spectral point (would need failure of exact strong-product multiplicativity or additivity; supermultiplicativity does not refute exact multiplicativity). Correct wording: 'not proved to be a spectral point; spectral-point laws (exact multiplicativity, disjoint-union additivity) are open'. PHASE1_RESULTS table 'NO as proved' is ambiguous but reads as 'not proved'. (2) README 'F_2 is theta-tight' unqualified vs POD_REPORT 'theta-tight by strong numerical evidence' and PHASE1_RESULTS 'not plausible ... evidence not proof' — the qualified version is correct. (3) BLOCKER §6.1 'Equivalent to d(G)=theta(G)/rho_2(G) bounded?' — d bounded is SUFFICIENT via R<=d(G)d(H), not shown equivalent. (4) S0 label 'OPEN/AUDIT' vs explicit 'NOT A PROOF ROUTE' — substance corrected, no relapse."],
    prior_art=["Phase-0 PV-CORR-WC5-01; Phase-0 verdict ledger."],
    notes=["Root docs are honest overall; the three wording overstatements (F_2 not a spectral point; unqualified theta-tight in README; d-bounded 'equivalent') should be downgraded in any final synthesis. No complete proof exists."],
)

sub = {
    "worker": "c7-v-w2",
    "pod": "pod_v_verify",
    "target_pod": "pod_s_spectral",
    "phase": 1,
    "timeline_tree": "tree-6be26c8968d658d3",
    "shared_task": "task-57",
    "audited_snapshot_utc": "2026-12-21T18:34:11Z (outputs/pod_s_snapshot_mid.json); later files read in place; see README §4-5",
    "calibration_refs": {
        "exact_calibrations": "outputs/00_exact_calibrations.txt",
        "law_harness_selftest": "outputs/02_laws_harness_selftest.txt",
        "independent_rho2_basics": "outputs/20_lasserre2_basics.txt",
        "independent_rho2_c5sq": "outputs/20_lasserre2_C5xC5.txt",
        "pod_s_phase1_checks": "outputs/21_verify_pod_s_phase1.txt",
        "exact_rho2_cert_check": "outputs/22_verify_exact_rho2_certs.txt",
    },
    "summary": {
        "n_candidates": len(C),
        "solution_claims": 0,
        "corridor_moved": False,
        "verdict_counts": {},
        "headline": "No complete proof of Theta(C7)<theta; corridor unchanged. Phase 1 Pod S proved rho_2 supermultiplicativity (valid new fragment), supplied exact rational certificates rho_2(C5)=2, rho_2(C7)=3, rho_2(C5^2)=5, and structural closure theory (F_liminf validity, relative gap, finite-min, local redundancy). F_2 remains CONDITIONAL/open (H3 open; no all-n value below theta; prior Bucket-27 suggests theta-tight; H2 pushforward plausible but not written as full theorem). New closures rho_OC/rho_clq/min/hybrid are theta-tight or equal theta; VSC prior finite-level only. H2 empirically holds on all graphs n<=6 (one reported violation is a solver artifact rho_2(K1,5)=4.999949<alpha=5; independent CLARABEL 5.00000002).",
    },
    "doc_issues": [
        "Phase-1 prose cohomomorphism order reversed (hom Hbar->Gbar); w1 corrects: G<=_c H iff hom(Gbar->Hbar). Literal reversed order gives fake C7->C5 counterexample (rho_2(C7)=3>2).",
        "Lead h2_n6 exhaustive test used injective maps only (13,556 pairs) vs w1 28,594 pairs allowing non-injective cohomomorphisms; w5 flags. Both report 0 genuine violations.",
        "Solver values below exact alpha are numerical errors: lead rho_2(K1,5)=4.999949<5 (sole reported H2 violation; artifact), w2 SCS rho_2(C5^2)=4.99999992<5 and rho_2(C5xC7)=6.99999727<7, w1 SCS errors up to 6e-5, w5 K4 SCS 0.99999929<1.",
        "w4 closure_ledger RHO_2 says 'KILLED as strict closure (theta-tight), independently of H2/H3' citing prior Bucket-27; w3 submission explicitly flags Bucket-27 proof is for the weaker Terwilliger/k-point hierarchy and does not automatically lower-bound the stronger level-2 Lasserre rho_2. Overreach; F_2(C7)=theta unproved (plausible).",
        "w3 SCS rho_2(C7^2)=10.0170797579 is optimal_inaccurate and 0.023% ABOVE the certified Stage-41 UB 10.014761949; not a certified value (w3 itself uses the certified bracket [10.006281876,10.014761949]).",
        "No completed plain rho_2(C7^2) CLARABEL confirmation: w2 02b_target_c7sq and w2 fourier_block runs did not finish; w3 process_sample*.txt are sample dumps of hung Python processes.",
        "Final root docs present 13:47 EST: README, LEDGER P1-P21, BLOCKER, PHASE1_RESULTS, POD_REPORT.md/json, ROSTER. S0 check: LEDGER P20 / BLOCKER D / PHASE1_RESULTS 6.4 / POD_REPORT state weighted-C5 reduction remains NOT established (Step-19 letters/Thm D2 point the other way), not addressed this phase; no relapse to a proof route. Label wording OPEN/AUDIT is softer than Phase-0 NOT A PROOF ROUTE.",
        "Root-doc wording overclaims: README/POD_REPORT/LEDGER P5 assert F_2 is (not) a spectral point / not a valid spectral point, but this is NOT proved (only not shown; exact multiplicativity/additivity and H3 open; supermultiplicativity does not refute exact multiplicativity). README states F_2 is theta-tight unqualified while POD_REPORT/PHASE1_RESULTS correctly label it strong numerical evidence. BLOCKER 6.1 asks whether H3 is equivalent to bounded d=theta/rho_2; only sufficient (R<=d(G)d(H)) is proved.",
        "w2 vs w3 on rho_2(C7^2): w2 02b reports only rigorous bracket [10,11.0069] and no completed numeric value; w3 relays sharper Stage-41 certified signed bracket [10.006281876,10.014761949] (plain rho_2=Las_2^signed). w3 is authoritative for the sharp bracket; w2 SCS/Fourier attempts incomplete.",
        "Some files read while being written (w3 outputs partial at 13:39; logs); final Pod S docs may supersede.",
    ],
    "audited_candidates": C,
}
sub["summary"]["n_candidates"] = len(C)
sub["summary"]["verdict_counts"] = dict(Counter(c["verdict"] for c in C))
with open(OUT, "w") as fh:
    json.dump(sub, fh, indent=2)
print("wrote", OUT, "with", len(C), "candidates:", sub["summary"]["verdict_counts"])
