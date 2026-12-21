#!/usr/bin/env python3
"""Build phase-2 c7-v-w2 submission.json (audit of Pod S phase 2 + Q_H relevance)."""
from __future__ import annotations

import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "submission.json")
P = "runs/phase2/pod_s_spectral/"
C = []


def add(**kw):
    kw.setdefault("pod", "pod_s_spectral")
    kw.setdefault("phase", 2)
    kw.setdefault("claims_solution", False)
    C.append(kw)


add(
    id="P2-REFLEXIVE-MONOMIALS",
    title="Reflexive hom-density monomials f(G)=prod_F t(F,G^refl)^{e_F} (lead + w2 + w5)",
    claim="t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|} is exactly strong-product multiplicative because I+A_{G⊠H}=(I+A_G)⊗(I+A_H). Candidate class: real-exponent monomials. Lead LP over 9 F (K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4) + testbench validity + edgeless growth: min f(C7)=3.5>theta. w2 extended to all connected F<=5 (31) and to 38 F incl C6,C7,C8,C9,P6,P7,P8: 31-F LP gives 3.5; 38-F LP gives f(C7)=sqrt(10)=3.16227766<theta (and Theta_lo-pinned ~3.25884).",
    files=[P + "lead/PHASE2_LEAD_NOTES.md", P + "lead/scripts/reflexive_monomial_lp.py", P + "lead/outputs/reflexive_monomial_lp.json",
           P + "w2_closure_hypotheses/scripts/reflexive_lib.py", P + "w2_closure_hypotheses/scripts/01_reflexive_monomials.py", P + "w2_closure_hypotheses/outputs/01_reflexive_monomials.json",
           P + "w2_closure_hypotheses/scripts/02_validate_reflexive_candidates.py", P + "w2_closure_hypotheses/outputs/02_validate_reflexive_candidates.json",
           P + "w5_phase2_cert/outputs/hom_density_cert.json", P + "w5_phase2_cert/outputs/reflexive_lp_repro.json", P + "w5_phase2_cert/outputs/reflexive_counterexample.json"],
    laws_checked=["L0 normalization f(K_n)=1 (t(F,K_n^refl)=1); L3 exact multiplicativity f(G⊠H)=f(G)f(H) (proved from tensor identity) — the algebra is valid",
                  "positive exponents: f(Kbar_n)=n^{-sum e d_F}->0 for any edge-containing F, invalid (fails alpha(Kbar_n)=n) — Lemma 2.2 valid",
                  "negative exponents allowed but validity must be tested on ALL graphs incl disconnected; cohom monotonicity is NOT automatic (t(K2,C5)=3/5 > 3/7=t(K2,C7) while C5<=_c C7; t(K2) itself is anti-monotone on this pair)"],
    exact_checks=["EXACT (my independent scripts/32, outputs/32_reflexive_extended_check.txt/json): generated all 31 connected unlabeled F<=5; brute-force hom counts on C6^refl,C7^refl; verified hom(F,C7^refl)/7 == hom(F,C6^refl)/6 EXACTLY for all 31 F. Hence t(F,C7)=t(F,C6)(6/7)^{d_F}, f(C7)=f(C6)*(7/6)^{-sum e_F d_F}. Validity f(C6)>=alpha(C6)=3 and edgeless growth -sum e d>=1 then give f(C7)>=3*(7/6)=7/2=3.5 EXACTLY. LP optimum 3.5 (same as lead) is this identity (dual marginals -1,-0.15415068=-ln(7/6)); no strict sub-theta value in the 31-F class.",
                 "w2 01: lead_LP f(C7)=3.499999999999; extended over all connected F<=5 (before extras) f(C7)=3.5; updated 38-F extended_LP (extras C6,C7,C8,C9,P6,P7,P8) f(C7)=3.162277660168<theta, edgeless exponent 1.0; extended_LP_with_Theta_lo f(C7)=~3.2588407547; lead_LP_with_Theta_lo etc.",
                 "w5 reflexive_lp_repro: LP success f(C7)=3.500000000000005 (independent exponents), min validity margin -1.3e-14 at P7, edgeless exponent 1.0",
                 "w5 reflexive_counterexample (exact rational t values): lead_9F_LP fails validity already on K3⊔K1 (f=0.589688<alpha=2) and P3⊔K1 (f=2.846603<3); w2_extended_LP fails on K3⊔K1 (f=1.890425<2), K2⊔K1⊔K1 (f=0.287812<3), P3⊔K1 (f=2.144004<3); w2_extended_Theta_lo also fails same (1.76655<2, 0.295865<3, 2.072123<3)",
                 "w2 02: extended_LP fails validity on 12 random/connected graphs (e.g. rand_n9_12 f=0.528615<alpha=3; rand_n6_8 f=2.462255<4; rand_n7_2 f=3.315423<4) and on disconnected graphs; fails cohom monotonicity on conn5_2->conn5_21 (2.08622>2.00000, margin 0.0862); lead_LP fails monotonicity conn5_0->conn5_10 (1.0 vs 3.5e-9); extended_LP f(C7)=3.16228 < audited Theta_lo=3.25884075 so cannot be a valid upper bound; extended_LP_with_Theta_lo pinned to Theta_lo still invalid/monotone-failing",
                 "w2 02 identity all 31 hold; single density nonmonotone t_K2(C5)=3/5 > 3/7=t_K2(C7) for C5<=_c C7; extended_T w/ Theta_lo also fails"],
    verdict="REFUTED",
    proof_gaps=["Refuted as a strict engine: (i) over all connected F<=5 the class cannot beat 3.5>theta (exact identity); (ii) adding F with 6-9 vertices gives sub-theta LP optima but the extremal monomials are not valid upper bounds (disconnected/random counterexamples) and are not cohom-monotone. No candidate in this class is shown valid on all graphs. Larger F (>9 vertices) untested; not a proof of impossibility for arbitrary F, but the proposed LP mechanism is killed by explicit counterexamples.",
                  "w2's LP testbed omitted disconnected graphs (K3⊔K1 etc.); w5 supplies exact counterexamples. lead LP minimizer also fails validity on disconnected graphs."],
    prior_art=["Graphon homomorphism densities and categorical products (reflexive graphs); hom-density algebra standard. t(F,K_n^refl)=1, t(F,I_n)=n^{c(F)-|V(F)|}."],
    notes=["Exact identity a_F(C7)=a_F(C6) for F<=5 is a clean new observation (also independently found by w2). Lead note complement-density example has a normalization slip: t(K2,C5bar)=2/5 not 0.2; t(K2,(C5⊠C5)bar)=16/25 not 0.32; nonmultiplicativity still holds (16/25 != 4/25)."],
)

add(
    id="P2-ASYMMETRIC-CORNER-CLAMBDA",
    title="w4 asymmetric enlargement corner C_lambda(G)=conv(TH(Gbar) ∪ lambda VP(G))",
    claim="For vertex-transitive G, f_lambda(G)=1/max(1/theta(G), lambda alpha(G)/n). w4: C5 tight for all lambda<=1; C7<theta requires lambda>7/(3theta)=0.70330542139; Kbar2 validity/C3 requires lambda<=1/2; also W32.3 product f(C7)f(C7bar)>=7 requires lambda<=7/(3theta) exactly (for lambda>0.5 f(C7)=7/(3lambda), f(C7bar)=theta(C7bar)). Hence no lambda gives a valid strict C7 point.",
    files=[P + "w4_asymmetric_corners/outputs/01_asymmetric_enlargement.json", P + "w4_asymmetric_corners/outputs/corner_ledger.json", P + "w4_asymmetric_corners/README.md", P + "w4_asymmetric_corners/submission.md", P + "w5_phase2_cert/outputs/asymmetric_corner_cert.json", P + "w5_phase2_cert/outputs/asymmetric_corner_cert.log"],
    laws_checked=["C1 normalization K1; C3 direct-sum compatibility; validity f>=alpha; W32.3 product f(C7)f(C7bar)>=7",
                  "Kbar2 forcing: C1+C3 force C(Kbar_m)=simplex, f(Kbar_m)=m; for lambda>1/2, (lambda,lambda) in C_lambda(Kbar2) has sum 2lambda>1 outside simplex; f_lambda(Kbar2)=1/lambda<2"],
    exact_checks=["thresholds: lambda_below_theta = 7/(3*theta(C7)) = 0.7033054213915806; 1/2 = 0.5; exact gap 0.2033054213915806>0; w5 asymmetric_corner_cert PASS, exact rational bracket lambda_min 9990733848941719167408001786146465954679226368/14205398600758343792487649404688207334766876723 .. 89202980794122492566142873090593446023921664/126833916078199498147211155399001851203275685 (~0.7033054214), gap to 1/2 0.2033054214",
                 "C5: f=sqrt5 for all lambda<=1 (sqrt5/2=1.118034 max); C7: valid iff lambda<=7/9, below theta iff lambda>7/(3theta), G27: valid iff lambda<=3/4 and <=7 iff lambda>=9/14 (window [9/14,3/4] but lambda>1/2 already kills Kbar2)",
                 "W32.3: f(C7)f(C7bar)>=7 iff lambda<=7/(3theta) — exactly opposite to f(C7)<theta; so any lambda lowering C7 violates product. Sample lambda=3/4: C7=3.111111<theta, G27=6<=7, but Kbar2=1.3333<2 and product 6.56418<7.",
                 "lambda=1/2: f(C7)=theta exactly; f(C7^2)=49/(0.5*10)=9.8<alpha(C7^2)=10 -> invalid; no strict improvement"],
    verdict="REFUTED",
    proof_gaps=["Exact incompatibility; no lambda survives. Single-corner convexity/set geometry is valid; the functor axioms C1/C3 fail together with validity for lambda>1/2."],
    prior_art=["Corners of fractional vertex packing bodies / antiblockers; Lovasz theta, fractional clique cover, fractional Haemers; W32.3 complement-sacrifice window from Phase 0/1."],
    notes=["Clean exact kill; w5 exact rational certificate."],
)

add(
    id="P2-TENSOR-ROOT-CORNERS",
    title="w4 tensor-root corners D_k^A(G)={x>=0: x^{⊗k}∈C_theta(G^k)}, D_k^B(G)={x>=0: x^{⊗k}∈TH(Gbar^k)}",
    claim="For vertex-transitive G both tensor-root sets have max geometric mean = 1/theta(G) (uniform point attains), so f=theta(G), never below: C5 sqrt5, C7 theta, C7^n theta^n, G27 9 (fails <=7). A: C1,C2-left proved, C4 open; B: C1,C4 proved, C2-left open; convexity, C2-right, C3 open for both. Strict enlargement D_2^A(C5)⊋TH(C5) witness x=(0.8,0.4,0,0,0.4) numerically verified.",
    files=[P + "w4_asymmetric_corners/outputs/02_tensor_root_corners.json", P + "w4_asymmetric_corners/scripts/02_tensor_root_corners.py", P + "w4_asymmetric_corners/submission.md"],
    laws_checked=["C1 normalization; C2-left strong-product; C4 homomorphism monotonicity; C2-right/C3 open; spectral-point status NOT proved",
                  "value computation: max geo C_theta(G^k)=1/theta(G)^k (theta multiplicative); max geo TH(Gbar^k)=1/theta(G)^k for vertex-transitive (theta(G)theta(Gbar)=n); uniform point attains"],
    exact_checks=["C5 value sqrt5, C7 value theta=3.317667207394096, G27 value 9; C7² theta²=11.006915699; D_k strictly larger than TH on C5: x=(0.8,0.4,0,0,0.4) outside TH(C5) (CLARABEL and SCS infeasible), x⊗x∈C_theta(C5²) (both optimal)",
                 "values never <theta for vertex-transitive G; even if all axioms held, not a strict engine. G27=9>7 fails quality gate."],
    verdict="REFUTED",
    proof_gaps=["Dead for strict sub-theta value; spectral point not established (C2-right/C3/convexity open) and irrelevant since value is theta."],
    prior_art=["Theta-body corner/tensor power constructions; Lovasz theta multiplicativity; Vrana-type spectral points."],
    notes=["Useful structural note: tensor roots strictly enlarge TH on C5 but preserve value sqrt5 — shows finite-level value equality does not pin the corner."],
)

add(
    id="P2-SINGLE-CORNER-RIGIDITY",
    title="w4 set-level rigidity audit: C5 tightness of a single convex corner does NOT force equality with TH(C5)",
    claim="x=(0.8,0.4,0,0,0.4) outside TH(C5) but x^{⊗2}∈C_theta(C5²); conv(TH(C5)∪{x}) has max geo=1/sqrt5=0.447213595 (CLARABEL/SCS), so strictly larger convex corner with same C5 value. Claim (d) refuted for single convex corners; for C1-C4 functors open.",
    files=[P + "w4_asymmetric_corners/outputs/03_claim_audit.json", P + "w4_asymmetric_corners/scripts/03_claim_audit.py", P + "w4_asymmetric_corners/submission.md"],
    laws_checked=["single convex corner (not a functor); numerical SDP feasibility; max geo computed after homogenization (w4 submission reports CLARABEL 0.447213595, SCS 0.447213834)"],
    exact_checks=["x outside TH(C5): CLARABEL and SCS infeasible; x⊗x∈C_theta(C5²): both solvers optimal; max geo ≈0.447213595≈1/sqrt5 within solver tolerance; w4 submission reports same_C5_value confirmed in README/submission (earlier 03_claim_audit.json had DCP error and same_C5_value False — resolved in updated output)"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Numerical SDP (not exact rational); statement only about a single convex corner, NOT a C1-C4 functor; no counterexample among C1-C4 functors; no Theta(C7) bound."],
    prior_art=["Phase-0/1 corner rigidity question"],
    notes=["Important negative audit result against an over-rigid claim; not a solution ingredient."],
)

add(
    id="P2-ESH-HIERARCHY",
    title="w3/w5 exact subgraph hierarchy (ESH) with exact k-vertex subgraph constraints on C5, C7, C7²",
    claim="Level-k theta SDP with exact subgraph constraints X[W] in STAB²(G[W]) for every k-vertex induced subgraph W. w3 01_esh_results: on C5, ESH_{3,4,5}(C5)=2.00000000=alpha(C5) (< theta(C5)=sqrt5); on C7, ESH_{3,4,5}(C7)=3.00000000=alpha(C7) (< theta(C7)=3.3177) — strict finite-level drop at n=1; on C7², ESH_3=11.006915728 and ESH_4=11.006915716 = theta(C7²)=11.006915699 within solver noise (NO drop at n=2); ESH_5(C7²) not completed in phase-2 timebox.",
    files=[P + "w3_nonconic_invariants/scripts/eshlib.py", P + "w3_nonconic_invariants/scripts/01_esh_results.py", P + "w3_nonconic_invariants/outputs/01_esh_results.json", P + "w3_nonconic_invariants/outputs/probe_esh_c7sq_k3.json", P + "w3_nonconic_invariants/outputs/probe_esh_c7sq_k4.json", P + "w5_phase2_cert/outputs/esh_recheck.json", P + "w5_phase2_cert/outputs/esh_recheck.log"],
    laws_checked=["ESH_k is an upper bound on alpha (adds valid constraints), so ESH_k(G)>=alpha(G); on C5,C7 values 2,3 equal alpha; on C7² value>=alpha=10 and ≈theta²=11.0069",
                  "finite-level only: ESH_k(C7) = alpha(C7)=3 < theta at n=1 is NOT a Theta bound; the same k at C7² gives theta², so the finite drop does not persist. Need liminf_n ESH_k(C7^n)^{1/n}<theta for an all-n bound; data: n=1 root 3.0, n=2 root sqrt(11.0069157)=3.317667 = theta (no strict <theta at n=2). No closure/rate theorem supplied."],
    exact_checks=["w3 01_esh_results: C5 k=3 2.00000000269 (ineq6), k=4 2.00000001998 (ineq4), k=5 2.00000004327 (ineq3); C7 k=3 3.00000000905 (ineq14), k=4 3.00000000535 (ineq17), k=5 2.99999999965 (ineq21); C7² k=3 11.00691572806178 (ineq164), k=4 11.006915716281691 (ineq2377, optimal_inaccurate); k=5 None not_completed",
                 "theta values: C5 2.2360679797; C7 3.3176671892; C7² exact 11.006915699018; ESH k3,k4 on C7² exceed exact theta² by +2.9e-8,+1.7e-8 (solver tolerance; no improvement); w5 esh_recheck PASS: orbit counts (C5 2,1,1; C7 4,4,3; C7² 63,627,5061) and probes within 1e-5 of theta²; no discrepancies",
                 "w3 03_other_bounds: theta'(C5)=2.236067978, theta'(C7)=3.317667201, theta'(C7bar)=2.109916312 all =theta; theta'(C7²)=11.0069274 vs theta(C7²)=11.0069308 (solver noise); no improvement over theta'"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["ESH drops below theta only at n=1 (where it equals alpha=3, already the known exact independence number); at n=2 on C7² it is theta² within 3e-8 (no strict drop); no all-n closure theorem; finite-level laboratory data only. k=5 on C7² not completed. Cannot prove Theta(C7)<theta."],
    prior_art=["Exact subgraph constraints / Lasserre-Schrijver-type theta hierarchies (Schrijver theta', Laurent); theta'=theta on C5,C7,C7bar already in Phase 0/1; Phase-1 local redundancy theorem explains redundancy at powers n>=2 for invariant relaxations."],
    notes=["Clean finite-level trap: ESH_3(C7)=3<theta would be a strict single-graph upper bound on alpha(C7) (trivially alpha=3), but ESH_3(C7²)=theta²; not a Theta bound and no strict rate."],
)

add(
    id="P2-INERTIA-BOUNDS",
    title="w3/w5 inertia (Cvetkovic) bounds on C7^n",
    claim="alpha(G)<=n0+min(n+,n-) gives for C7^n bounds: n=1:3, n=2:21, n=3:117, n=4:825; roots 3, 4.5826, 4.8910, 5.3594 — grow far above theta^n (ratios to theta^n 0.904,1.908,3.204,6.810,...). I+A(C7) is not a valid adjacency inertia instance (nonzero diagonal would give 2<alpha=3).",
    files=[P + "w3_nonconic_invariants/outputs/02_inertia_bounds.json", P + "w3_nonconic_invariants/scripts/02_inertia_bounds.py", P + "w5_phase2_cert/outputs/inertia_bounds.json", P + "w5_phase2_cert/outputs/inertia_bound.log"],
    laws_checked=["Cvetkovic inertia bound alpha<=n0+min(n+,n-) valid for adjacency matrices (zero diagonal); values checked by two independent scripts (w3,w5) using Kronecker sums; w5 also checks C5,C5²,C7bar,G27"],
    exact_checks=["w3 rows: C7 n=1 (n+,n-,n0)=(3,4,0) bound 3; n=2 (21,28,0) bound 21; n=3 (117,226,0) bound 117; n=4 (825,1576,0) bound 825; roots/theta^n: 0.90425,1.90789,3.20396,6.80962; growing",
                 "w5 inertia_bounds PASS: C5 bound2; C7 bound3; C7bar bound3; G27 bound6; C5² bound12; C7² bound24; C7³ bound171; C7⁴ bound1184; matches w3 for C7^n",
                 "inertia bound on C7^n is supermultiplicative-ish and explodes; e.g. n=2 bound 21 > theta²=11.007; useless as upper closure"],
    verdict="PRIOR_ART",
    proof_gaps=["Classical bound; not competitive with theta on C7^n; no new candidate."],
    prior_art=["Cvetkovic inertia bound (classical); spectral bound for Shannon capacity"],
    notes=["Documented negative/prior-art; w5 corrects invalid use on I+A."],
)


add(
    id="P2-CLOSURE-OTHER-HYPOTHESES",
    title="w2 other closure hypotheses: target/cover closure, catalytic closure, ordinary hom-density monomials, operator norm",
    claim="(a) Target closure f_beta(G)=inf{beta(T):G<=_cT} equals beta for cohom-monotone beta (trivial); for beta=Phi_box, f_beta(C7)=3 but f_beta(C7²)>=10>9=f_beta(C7)^2, so target closure is NOT submultiplicative. (b) Catalysis: F^cat_inf=inf_H F(G⊠H)/F(H), F^cat_sup=sup_H...; submultiplicative F => F^cat_sup=F; supermultiplicative F => F^cat_inf=F; theta/chibar_f/H_f multiplicative => both=F; alpha supermult => inf=alpha, sup at C5 >=α(C5²)/α(C5)=2.5>theta; rho_2 supermult => inf=rho_2(C5)=2<sqrt5 invalid; powder exponent p only p=1 valid; half-ratio sqrt(theta) gives 5^{1/4}<alpha(C5). (c) Ordinary loopless hom-density monomials C n^b prod t_F(G)^{a_F}, t_F=hom(F,G)/n^{|V(F)|}: any edge-containing F has t_F(K1)=0 and t_F(Kbar_m)=0, so finite nonzero at K1 forces all a_i=0; then M=C n^b, M(K1)=1 => C=1, cohom monotonicity K_n<=_cK1<=_cK_n forces M(K_n)=1 for all n => b=0, contradicting validity on Kbar_m (1<m). (d) F(G)=||I+A_G||_op=1+rho(A_G) exactly multiplicative but F(Kbar_m)=1<m invalid; |V|/(1+rho) at C5=5/3<2 invalid.",
    files=[P + "w2_closure_hypotheses/scripts/03_closure_other.py", P + "w2_closure_hypotheses/outputs/03_closure_other.json"],
    laws_checked=["monotone closure identity; submultiplicativity preservation; catalysis identities; normalization/monotonicity on K_n and Kbar_m; validity f(Kbar_m)>=m"],
    exact_checks=["target closure Phi_box contradiction: f(C7)=3 exactly (alpha=3 lower, Phi_box(C7)=3 upper), f(C7²)>=alpha(C7²)=10, but if submultiplicative f(C7²)<=3²=9 -> impossible; exact assuming recorded Phi_box(C7)=3 and Phi_box>=alpha",
                 "catalysis numbers: theta(C5)^0.5=5^{1/4}=1.495<2=alpha(C5); alpha(C5²)/alpha(C5)=5/2=2.5; rho2(C5)=2; rho2(C5²)/rho2(C5)=5/2; chi(C5)=3, chi(C7)=3, chi(C7bar)=4; chi(C5bar orb Kbar2)=3 (coloring MILP)",
                 "ordinary t_K2: K1 0, Kbar2 0, K2 1/2, K3 2/3, C5 3/5, C7 3/7; argument exact",
                 "operator norm F(Kbar_m)=1<m; |V|/(1+rho(A_C5))=5/3<2"],
    verdict="REFUTED",
    proof_gaps=["No new candidate survives; target closure of Phi_box fails submultiplicativity exactly; catalysis of existing bounds reduces to the same theta-tight/known points; ordinary hom-density monomials and operator norm fail validity/normalization."],
    prior_art=["Target-cover closure (Phase-0 closure theorem context); catalytic transformations; homomorphism densities of loopless graphs; operator-norm multiplicative bound"],
    notes=["Reinforces that no simple closure/catalysis of theta/rho_2/Phi_box gives a strict engine; consistent with Phase-1 finite-min/closure obstructions."],
)

add(
    id="P2-THETA-PRIME-TYPE-REFINEMENT",
    title="w1 new candidate: Schrijver theta-prime type refinement F_{theta'}(C5,P)=limsup (1/n) log theta'(C5^n[T_{P_n}^n])",
    claim="theta'(H)=Schrijver theta prime (theta SDP + X>=0); alpha<=theta'<=theta. Candidate F_{theta'} on C5 type classes. Proved: alpha<=theta'<=theta; graph-level cohomomorphism monotonicity of theta' (pushforward Y=PXP^T); upper bound & uniform-C5 pin F_{theta'}(C5,U)=log sqrt5; finite-level separation theta'(H_5(U))=29.0018117 < 30=theta(H_5(U)), alpha=25 exactly. Not proved: P1-P4 (concavity/subadditivity/P3), asymptotic gap lemma E', spectral point status. G27: theta'(G27)=9 fails <=7 quality signal.",
    files=[P + "w1_weighted_type/submission.md", P + "w1_weighted_type/README.md", P + "w1_weighted_type/outputs/01_vrana_obstruction.json", P + "w1_weighted_type/outputs/02_small_types_n4.json", P + "w1_weighted_type/outputs/03_named_types.json", P + "w1_weighted_type/outputs/05_crosscheck_h5u.json"],
    laws_checked=["L1 alpha<=theta'<=theta (valid); finite values theta'>=alpha checked",
                  "L2 graph-level cohom monotonicity of theta' proved (Y=PXP^T, fibers cliques, X>=0, objective preserved) — proof audited valid",
                  "L3 strong-product/subadditivity/additivity for theta'/F_{theta'}: OPEN, not claimed; P1-P4 open",
                  "L6b/W32.3: any spectral point f<=theta pointwise forces f(C7)=theta; theta' is pointwise<=theta and G27=9 fails quality => cannot give f(C7)<theta if spectral",
                  "L5: theta'<theta at n=5 uniform is finite-level only; roots: theta'^(1/5)=1.9610, theta^(1/5)=1.9744, e^lambda=2.2361; no asymptotic gap theorem"],
    exact_checks=["w1 02: all 120 exact C5 types n=2,3,4: max|theta-alpha|=1.98e-10, max|theta'-theta|=1.54e-10, all theta=alpha=theta' within 1e-6; finite deficit logtheta/n - lambda in [-0.34657,+9.8e-9], count positive deficit 0; theta/e^{n lambda} in [0.375,1.00000004] (finite-level convergence to lambda, not asymptotic bound)",
                 "w1 03: H_5(U) N=120 edges=720 alpha=25 exact (HiGHS gap0); theta=29.99999998 (orbital), theta'=29.00181171; e^{5lambda}=55.9017; theta' root 1.96103; n=6 (2,1,1,1,1) alpha=45 exact, theta=45.000308, theta'=45.0000; n=7 types in 03b/03c finite only",
                 "MY INDEPENDENT CHECK (scripts/33, outputs/33_theta_prime_type5.txt): built all 120 words (permutations of 0..4, degree 12, edges 720); full 120x120 SCS theta=29.99999220 (2.68s), theta'=29.00183860 (3.51s), root theta' 1.96103; separation theta-theta'≈0.998 > solver noise, confirms finite-level strict separation. (CLARABEL full SDP attempt too slow, killed; SCS matches w1 full SDP SCS.)",
                 "w1 01: theta(C5)=sqrt5 < H_f(C5)=2.5; theta(C7)=3.317667<H_f(C7)=3.5; H_f(G27)<=rank_Q(I-A_G27)=7<9=theta(G27); no single known point realizes min on C5/C7 vs G27; rank 7 exact rational",
                 "w1 05 crosscheck: full SDP SCS theta=29.9999922, theta'=29.0018386; orbital reference theta=29.99999998, theta'=29.00181171 (diff 2.7e-5)"],
    verdict="CONDITIONAL",
    proof_gaps=["F_{theta'} is NOT a verified spectral point: P1-P4 (especially multiplicative/subadditive laws; only graph-level cohom monotonicity and uniform-C5 pin proved) and evaluation lemma E' are open; theta' fails G27 quality (9>7) and is pointwise<=theta so W32.3 would force f(C7)=theta even if spectral. No f(C7)<theta obtained. Finite separation 29.0018<30 is finite-level laboratory data, not an all-n bound."],
    prior_art=["Schrijver theta' (1979); Vrana's type refinement framework (P1-P4, Prop 3.4, Thm 1.2); Marton lambda / theta-body; Phase-0 F_pin candidate analysis; W32.3 complement sacrifice."],
    notes=["Valuable finite-level first strict type-class theta'<theta separation; candidate at best weighted-category (C5[q]), not C7."],
)

add(
    id="P2-WEIGHTED-C5-VRANA-OBSTRUCTION",
    title="w1: weighted-C5 / Vrana refinement route — what a strict weighted-type gap can and cannot give",
    claim="A strict weighted-pentagon fixed-type gap (C(C5,P*)<lambda(C5,P*)) yields via G-join formula + Zuiddam a spectral point f with f(C5[q])=Theta(C5[q])<theta(C5[q]) on the weighted blow-up C5[q] (742 vertices), NOT f(C7)<theta. No recorded inequality links C7 to the weighted blow-up. W32.3: any spectral point f<=theta pointwise satisfies f(C7)=theta (f(C7)f(C7bar)>=7, f(C7bar)<=theta(C7bar)=7/theta => f(C7)>=theta); strict C7 point needs f(C7bar)>theta(C7bar)=2.109916264. Weighted-C5 gap supplies no such value.",
    files=[P + "w1_weighted_type/submission.md", P + "w1_weighted_type/outputs/01_vrana_obstruction.json", P + "lead/PHASE2_LEAD_NOTES.md"],
    laws_checked=["W32.3 complement sacrifice: valid spectral point f with f<=theta pointwise forces f(C7)=theta (since 7<=f(C7)f(C7bar)<=f(C7) theta(C7bar)); need f(C7bar)>theta(C7bar) to lower C7",
                  "weighted-category point: G-join formula, Zuiddam's theorem; conclusion only for C5[q]; weighted-C5 gap is NOT A PROOF ROUTE to Theta(C7)<theta (reaffirms Phase-0 PV-CORR-WC5-01)",
                  "known point crossing: theta better on C5/C7, H_f better on G27 (rank7), no single known point realizes min on all; data on C5 types does not select C7 minimizer"],
    exact_checks=["theta(C5)=2.2360679775 < H_f(C5)=2.5; theta(C7)=3.3176672074 < H_f(C7)=3.5; H_f(G27)<=7<9=theta(G27); rank_Q(I-A_G27)=7 exact rational",
                 "theta(C7bar)=7/theta(C7)=2.109916264174742; W32.3 window for strict C7: f(C7bar)>2.109916264; weighted-C5 gap gives no C7bar value",
                 "phase-0 correction PV-CORR-WC5-01: Theta_w(P*) sits on lower-bound side (Theta(C7)^5>=Theta_w(H6); Theta_w(P*)<=...<=322+Theta_w(Q)); no Step-19 upper-bound w.r.t. C7"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["No new spectral point on C7; weighted-type route at best produces weighted-category points; exact missing global P1-P4 extension with C7 bound not constructed."],
    prior_art=["Vrana 1903.01857 (spectral points, Prop 3.4, Prop 3.10, Thm 1.2); Zuiddam; Phase-0 PV-CORR-WC5-01; W32.3 complement sacrifice"],
    notes=["Important S0 reinforcement: weighted-C5 strict gap remains NOT A PROOF ROUTE to Theta(C7)<theta; w1 independently re-derives obstruction."],
)

add(
    id="P2-OTHER-BOUNDS-AND-PRIOR-ART",
    title="w3 other nonconic/non-theta bounds: Schrijver theta', fractional clique cover, rank/box/H_f/G_p prior art",
    claim="theta'=theta on C5,C7,C7bar (and C7² within solver noise); fractional clique cover chi_bar_f(C7^n)=(7/2)^n rate 3.5>theta; fractional Haemers H_f(C7)=7/2>theta; PSD box Phi_box(C7²)<=11, C7⁴<=147 (root 3.482>theta); anisotropic/rank/orthogonal/G_p(Schatten) all >=3.508>theta or >=theta; no sub-theta all-n bound from these families.",
    files=[P + "w3_nonconic_invariants/outputs/03_other_bounds.json", P + "w3_nonconic_invariants/scripts/03_other_bounds.py", P + "w5_phase2_cert/outputs/phi_box_cert.json", P + "w5_phase2_cert/outputs/phi_box_cert.log"],
    laws_checked=["valid upper bounds >=alpha; validity on C7/C7²; closure rate vs theta; PSD box/submultiplicativity failure", "theta' values via SDP; fractional clique cover formula for vertex-transitive graph (n/omega)^n?"],
    exact_checks=["w3: theta'(C5)=2.236067978, theta'(C7)=3.317667201, theta'(C7bar)=2.109916312; fractional clique cover values 3.5,12.25,42.875,150.0625,... roots all 3.5; chi_bar_f(C7^n)=(7/2)^n",
                 "w5 phi_box_cert PASS: C5/C7 r_+=2 (exact integer rank-2 Gram; rank-1 impossible), Phi_box=3; C7² Vint 49x10 exact integer Gram: diag>0, all 980 nonedges strictly <0, rank mod 1000003 =10 => r_+<=10, Phi_box<=11; sqrt(11)=3.31662479<theta (theta rational bracket lo^2>11); C7⁴ rank146 witness: shape 2401x146, all 2,785,160 nonedges negative, diag positive; Phi_box<=147 root 147^{1/4}=3.482>theta",
                 "w5 inertia counts match; theta' C7² ~11.00693 vs exact theta² 11.0069157 (solver noise; no strict improvement)"],
    verdict="PRIOR_ART",
    proof_gaps=["All these bounds are equal to/above theta or give closure rates >=theta; none yields a new strict engine. PSD box not submultiplicative (Phi(C7)²=9<10<=Phi(C7²)); root 3.482>theta."],
    prior_art=["Pod A Phase 1 (PSD box, Schatten-p, rank bounds); W-01/H22 fractional Haemers; Schrijver theta'; fractional clique cover; theta-body entropy"],
    notes=["w5 certifies PSD-box facts exactly; no new candidate."],
)

add(
    id="P2-W5-CERTIFICATIONS",
    title="w5 phase-2 independent certification suite (hom densities, reflexive LP, counterexamples, VSC, ESH, inertia, corners, PSD box)",
    claim="Independent exact/numeric rechecks: exact t(F,G^refl) tables; multiplicativity; complement counterexample; negative monomial nonmonotone; reflexive LP reproduction f(C7)=3.5 (9 F) and counterexamples to w2/lead LP extremals; VSC recompute; ESH orbit/probe rechecks; inertia bounds; asymmetric corner exact bracket; PSD-box cert; anchor recheck.",
    files=[P + "w5_phase2_cert/outputs/hom_density_cert.json", P + "w5_phase2_cert/outputs/reflexive_lp_repro.json", P + "w5_phase2_cert/outputs/reflexive_counterexample.json", P + "w5_phase2_cert/outputs/vsc_recompute.json", P + "w5_phase2_cert/outputs/esh_recheck.json", P + "w5_phase2_cert/outputs/inertia_bounds.json", P + "w5_phase2_cert/outputs/asymmetric_corner_cert.json", P + "w5_phase2_cert/outputs/phi_box_cert.json", P + "w5_phase2_cert/outputs/anchors_recheck.json", P + "w5_phase2_cert/outputs/phase2_audit_report.json"],
    laws_checked=["all exact checks in Q where claimed; solver values labelled; tolerance rules (rho_2 below alpha = solver error; CLARABEL/SCS comparisons)"],
    exact_checks=["hom_density_cert PASS: K2 C5 3/5, C5²9/25, C7 3/7, C7²9/49; K3 C5 7/25, C5²49/625, C7 1/7, C7²1/49; P3 C5 9/25, C7 9/49; C4 C5 19/125, C7 19/343; K_n=1, Kbar2=1/2,1/4; complement t(K2,C5bar)=2/5, t(K2,(C5²)bar)=16/25 (not multiplicative: 16/25≠4/25); negative monomial f=1/t(K2): C5 5/3, C7 7/3; monotone violation on pair with values 9/5,9/7",
                 "reflexive_lp_repro: f(C7)=3.500000000000005, min margin -1.3e-14 at P7, edgeless 1.0; independent exponents",
                 "reflexive_counterexample PASS: see P2-REFLEXIVE-MONOMIALS exact counterexamples",
                 "vsc_recompute: prior values 2,3,5,10.93672207,... matched within solver tolerance (CLARABEL C5^1 2.0000000836, C7 3.0000000121, C5²5.0000000047; ...); discrepancies listed",
                 "esh_recheck PASS; inertia_bound PASS; asymmetric_corner_cert PASS exact rational bracket; phi_box_cert PASS; anchors_recheck PASS; selftests PASS"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Certifies finite-level values and counterexamples; does not create a new strict all-n bound."],
    prior_art=["Phase-0/1 certification practice"],
    notes=["w5 report flags: lead complement-density normalization slip; LP extremals nonunique/ill-conditioned; ESH probes above exact theta² by solver tolerance; w3 theta(C7²) value differs 1.5e-5 from exact due inaccurate solver."],
)

add(
    id="P2-QH-THETA-TIGHTNESS-PODS",
    title="Q_H theta-tightness: Pod S phase-2 contribution check + independent Q_H calibration",
    claim="Pod S phase-2 files (through audit snapshot) contain NO mention of Q_H / quotient graphs / coset lines and no closure/spectral-point claim about Q_H theta-tightness. My independent calibration: all 8 Q_H (H=<(1,b,c)>, bc=±1 mod7) have |S_H|=26, degree 26, Lovasz theta SDP 5.216754757 = theta(C7)^3/7=5.21675475274 to 4.3e-9, alpha=4 exact (HiGHS MILP optimal for all 8).",
    files=[P + "README.md (no Q_H content; grep 0 hits)"],
    laws_checked=["Q_H own laws: a bounded relaxation evaluated on Q_H must satisfy F(Q_H)>=alpha(Q_H)=4 and (if a valid upper bound on Theta(Q_H)) >= Theta(Q_H)>=alpha=4; theta(Q_H)=5.21675475 is an upper bound on Theta(Q_H), NOT equality; proving Theta(Q_H)=theta(Q_H) needs all-n lower family reaching rate 5.21675475 (n=1 alpha=4<5.217; n=2 greedy 17 code rate 17^{1/2}=4.123 from Pod L phase2 >4 but far below 5.217); a strict upper bound Theta(Q_H)<theta(Q_H) would kill this equality route"],
    exact_checks=["scripts/30_qh_calibrate.py outputs/30_qh_calibration.txt/json: 8 lines (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4); each |S|=26, degree 26; theta SDP CLARABEL 5.216754757 optimal; theta^3/7=5.216754752740535; diff 4.31e-9; alpha MILP 4 status 0 for all 8",
                 "grep -rIn 'Q_H|QH|quotient|coset' runs/phase2/pod_s_spectral -> 0 hits (through audit snapshot). Pod S phase-2 work is weighted-type/Vrana (w1), reflexive monomials (lead,w2), ESH/inertia/theta' (w3), asymmetric/tensor corners (w4), certification (w5)."],
    verdict="NOT_A_CANDIDATE",
    proof_gaps=["No Pod S phase-2 Q_H claim to audit; Q_H theta-tightness remains OPEN (Pod L phase2 is attacking it separately). My calibration only verifies the target's basic values; it neither proves nor refutes Theta(Q_H)=theta(Q_H)."],
    prior_art=["Pod L phase1/phase2 Q_H target: theta(Q_H)=theta(C7)^3/7, alpha=4; if Theta(Q_H)=theta(Q_H) then Theta(C7)=theta; Pod L phase2 reports all 8 Q_H linearly equivalent (one isomorphism class) and greedy 17-set in Q_H^2 (rate 4.123)"],
    notes=["Explicit answer to lead: Pod S phase 2 does NOT contribute Q_H theta-tightness claims; only closure/spectral candidates (all refuted/conditional) relevant in general."],
)

add(
    id="P2-FINAL-ROOT-DOCS-AUDIT",
    title="Pod S phase-2 root docs (14:13): README, LEDGER Q1-Q24, BLOCKER B1-B5, PHASE2_RESULTS, POD_REPORT, ROSTER audited for overclaim / S0 weighted-C5 / F2 wording / reflexive status",
    claim="Root docs present 14:13 EST (108 files at snapshot). Headline: no corridor movement; no new admissible strict monotone multiplicative invariant/closure below theta; no unproved all-n claim promoted. Reflexive monomial hypothesis exact-falsified for F<=5 (LP 3.5 via identity) and larger-F sub-theta extremals invalid on disconnected graphs/monotonicity; ESH/inertia/theta'/Phi_box/VSC theta-tight or invalid; C_lambda killed; tensor-root open but value theta; weighted-type yields only weighted-category points not C7; F_{theta'} live finite-level only with G27 fail and P1-P4 open.",
    files=[P + "README.md", P + "LEDGER.md", P + "BLOCKER.md", P + "PHASE2_RESULTS.md", P + "POD_REPORT.md", P + "POD_REPORT.json", P + "ROSTER.json"],
    laws_checked=["no overclaim check: root docs label LP 3.5 numerical, ESH probes tolerance-limited, F_{theta'} finite-level only/open, tensor-root axioms open and value theta; no strict Theta bound claimed; corridor unchanged",
                  "S0 weighted-C5 compliance: BLOCKER B4 says strict C(C5,p*)<lambda(p*) gives a new point only for weighted blow-up category, no C7 conclusion follows; PHASE2_RESULTS 4 says weighted-C5 reduction remains broken/not established; LEDGER Q12 PROVED/OBSTRUCTION; w1 submission Sec 1.3 re-derives obstruction and W32.3; NO relapse to 'weighted-C5 gap => Theta(C7)<theta'",
                  "F2 wording: root docs only say 'theta-tight rho2 closure' / 'numerically theta-tight' in focus and list fixed-level Lasserre rho_2 a_n->theta as evidence; no assertion F_2 is a spectral point or theta-tight theorem; Phase-1 overclaims not repeated",
                  "reflexive hypothesis status: Q1-Q7 correct: Q1 exact multiplicative PROVED; Q3 positive exponents killed; Q4 single negative killed; Q5 LP 3.5 (for F<=5) ; Q6 exact C6->C7 identity for 31 F<=5 PROVED; Q7 larger-F sub-theta points FALSIFIED globally on disconnected graphs + monotonicity"],
    exact_checks=["root docs present 14:13:06-14:13:47 (README, LEDGER, BLOCKER, PHASE2_RESULTS, POD_REPORT.md/json, ROSTER); 108 files; my snapshot outputs/pod_s_snapshot_final.json",
                 "weighted-C5 grep: BLOCKER B4 'strict C(C5,p*)<lambda(C5,p*) gives a new point only for weighted blow-up category; no C7 conclusion follows'; PHASE2_RESULTS 4 'weighted-C5 reduction remains broken'; PHASE2_RESULTS 9.4 'not established (Phase 0 audit)'; no claim 'gap implies Theta(C7)<theta'",
                 "F2 grep: README 'theta-tight rho2 closure' (focus line), PHASE2_RESULTS 'numerically theta-tight'; no 'not a spectral point' or unqualified theta-tight theorem; BLOCKER B1 lists rho_2 deficits halve as evidence r_n->1",
                 "LEDGER Q1-Q24 match worker files; Q24 NONE FOUND; POD_REPORT verdict no new strict point; corridor unchanged"],
    verdict="VALID_FRAGMENT",
    proof_gaps=["Minor doc inaccuracies (not overclaims): (1) root docs say 'all 38 connected F<=5' (PHASE2_RESULTS 2.2, LEDGER Q5, POD_REPORT) — there are only 31 connected unlabeled F<=5; 38 = 31 plus C6,C7,C8,C9,P6,P7,P8. (2) Root docs/w5 call LP optimum 3.5 'numerical, not an exact rational proof'; however w2 found and my scripts/32 independently verified exactly hom(F,C7)= (7/6)hom(F,C6) for all 31 F<=5, which gives an exact proof that any monomial over F<=5 with f(C6)>=3 and edgeless growth >=1 has f(C7)>=3.5>theta. So the F<=5 bound IS exact (LP computation itself numeric but its value explained by exact identity). (3) PHASE2_RESULTS 2.2 says '38 F' with F<=5 wording as above. (4) POD_REPORT typo 'weighted-bloy-up'. (5) w3 theta(C7^2) invariant SDP value 11.00693076 differs 1.5e-5 from exact theta^2 due optimal_inaccurate; w5 flags; ESH probes at 11.0069157 are closer.",
                "F_{theta'} and tensor-root candidates remain OPEN (not refuted); no proof of any strict C7 bound."],
    prior_art=["Phase-0/1 ledgers; W32.3; Vrana; Schrijver; Gaar ESH; Cvetkovic"],
    notes=["Root docs honest overall: no solution, no late overclaim; S0 maintained; reflexive hypothesis clearly marked falsified for F<=5 and invalid for larger-F LP points; only minor count/numerical-proof wording fixes needed."],
)

sub = {
    "worker": "c7-v-w2",
    "pod": "pod_v_verify",
    "target_pod": "pod_s_spectral",
    "phase": 2,
    "timeline_tree": "tree-6be26c8968d658d3",
    "shared_task": "task-63",
    "calibration_refs": {
        "independent_rho2_phase1": "runs/phase1/pod_v_verify/c7-v-w2/outputs/21_verify_pod_s_phase1.txt",
        "exact_rho2_certs_phase1": "runs/phase1/pod_v_verify/c7-v-w2/outputs/22_verify_exact_rho2_certs.txt",
        "qh_calibration": "outputs/30_qh_calibration.txt",
        "reflexive_lp_lead9": "outputs/31_reflexive_lp_check.txt",
        "reflexive_lp_extended31": "outputs/32_reflexive_extended_check.txt",
        "theta_prime_type5": "outputs/33_theta_prime_type5.txt",
    },
    "summary": {
        "n_candidates": len(C),
        "solution_claims": 0,
        "corridor_moved": False,
        "verdict_counts": {},
        "headline": "Phase-2 Pod S: no complete proof; corridor unchanged. New candidates all killed or conditional: reflexive hom-density monomials (exact identity + f(C7)>=3.5 for F<=5; extended LP sub-theta values invalid on disconnected/random graphs and non-monotone), asymmetric corner C_lambda (exact lambda incompatibility 0.7033 vs 0.5 / W32.3 product), tensor-root corners (=theta, never below), ESH/theta' finite-level only (theta'=theta on C7²/C5/C7; theta'<theta at finite uniform C5 type class n=5 only), inertia bound useless; w1 theta' type refinement CONDITIONAL with G27 fail and P1-P4 open. Pod S phase 2 does NOT address Q_H theta-tightness (no Q_H mentions); my independent Q_H calibration confirms theta=theta^3/7 and alpha=4 for all 8 quotients.",
    },
    "doc_issues": [
        "Root docs say 'all 38 connected F<=5' (PHASE2_RESULTS 2.2, LEDGER Q5, POD_REPORT): there are 31 connected unlabeled F<=5; 38 = 31 + C6,C7,C8,C9,P6,P7,P8.",
        "Root docs/w5 call LP optimum 3.5 numerical not exact; my independent exact check (scripts/32) verifies hom(F,C7^refl)=(7/6)hom(F,C6^refl) for all 31 F<=5, giving an EXACT proof of f(C7)>=3.5>theta for any monomial over F<=5 valid on C6 and edgeless. LP value itself numeric; bound is exact for F<=5.",
        "w2 extended_LP (38 F) sub-theta LP points f(C7)=sqrt(10)=3.16228 and Theta_lo-pinned 3.25884 are INVALID: exact counterexamples on disconnected K3⊔K1, K2⊔K1⊔K1, P3⊔K1 (w5) and random connected graphs; fail cohom monotonicity on conn5 pairs (w2). w2's wider validation covered only connected graphs.",
        "Lead PHASE2_LEAD_NOTES complement-density example normalization slip: t(K2,C5bar)=2/5 not 0.2, t(K2,(C5^2)bar)=16/25 not 0.32; nonmultiplicativity conclusion unchanged (w5; root docs corrected).",
        "ESH k=5 on C7^2 not completed (5061 orbits); ESH k=3,4 on C7^2 = theta^2 within +2.9e-8/+1.7e-8 (solver tolerance, no improvement); C5,C7 ESH k=3,4,5 = alpha =2,3 (finite-level drop only; not a Theta bound).",
        "w3 theta(C7^2) value 11.006930759 vs exact theta^2 11.006915699 diff 1.5e-5 (optimal_inaccurate); w5 flags. w1 03c row 1 time-limited alpha=67 status 1 (not exact; w5 flags).",
        "w1 finite separation theta'(H5(U))=29.0018117<theta=30 independently reproduced by full 120x120 SCS (29.0018386 vs theta 29.9999922); finite-level only; F_{theta'} not spectral point (P1-P4 open), G27 theta'=9 fails <=7; no f(C7)<theta.",
        "S0 weighted-C5 compliance: maintained; BLOCKER B4/PHASE2_RESULTS 4 say weighted-C5 reduction remains broken/not established and gives no C7 conclusion; w1 re-derives obstruction; no relapse.",
        "F2 wording: root docs do not repeat Phase-1 overclaims; only 'theta-tight rho2 closure' / 'numerically theta-tight' as focus/evidence. No claim F_2 is spectral point or theta-tight theorem.",
        "Pod S phase-2 files contain NO Q_H/quotient/coset-line mentions; no Pod S contribution to Q_H theta-tightness. My independent Q_H calibration (scripts/30): all 8 Q_H degree 26, theta=5.216754757 vs theta^3/7=5.2167547527 (diff 4.3e-9), alpha=4 exact MILP.",
    ],
    "audited_candidates": C,
}
sub["summary"]["n_candidates"] = len(C)
sub["summary"]["verdict_counts"] = dict(Counter(c["verdict"] for c in C))
with open(OUT, "w") as fh:
    json.dump(sub, fh, indent=2)
print("wrote", OUT, "with", len(C), "candidates:", sub["summary"]["verdict_counts"])
