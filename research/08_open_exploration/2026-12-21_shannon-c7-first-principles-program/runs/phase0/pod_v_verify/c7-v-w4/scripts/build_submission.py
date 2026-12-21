#!/usr/bin/env python3
"""Build submission.json for the c7-v-w4 audit (write only inside c7-v-w4)."""
import json, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CR = os.path.dirname(os.path.dirname(os.path.dirname(ROOT)))  # .../runs/phase0
PODL = "runs/phase0/pod_l_lower/"
PODE = "runs/phase0/pod_e_entropy/"
MY = "runs/phase0/pod_v_verify/c7-v-w4/"

def C(**kw):
    return kw

candidates = [
 C(id="L-01", pod="L", files=[PODL+"OBJECT.md (Def 1.1-1.3, Lemma 1.3)", PODL+"BLOCKER.md"],
   claim="Versioned block products: if W is independent in the looped conflict graph strong power H_A^{box N}, then C_W(A) is a code in C7^{box mN} and |C_W(A)| = sum_{w in W} prod_j |A_{w_j}|.",
   laws_checked=["independent-set separation: same-word coordinate -> version independent; different words -> a coordinate with A_a perp A_b", "size: distinct rows give disjoint Cartesian products; formula is preprint eq.(2)"],
   exact_checks="read proof; definitions and direction checked. Matches rowdep preprint Lemma 2.1 / eq.(2); no arithmetic claim.",
   verdict="VALID / PROVED FRAGMENT",
   proof_gaps="none for Lemma 1.3. Note A_a perp A_a is false for nonempty independent A_a because x~x; the paper convention is handled correctly by W independent distinct rows.",
   prior_art="Abdul-Hadi preprint Lemma 2.1/eq.(2); the VBP abstraction is a repackaging, not a new construction."),

 C(id="L-02", pod="L", files=[PODL+"OBJECT.md (Lemma 2.1)", PODL+"members/c7-pod-l/README.md"],
   claim="Renormalization monotonicity: if B is built from A-row codes at width mN, then R_{mN}(B) <= R_m(A).",
   laws_checked=["expansion of C_W(B) into concatenations of rows of A", "independence of concatenated rows follows from outer independence and each W_b independent", "weight product sums match; root/sup bookkeeping"],
   exact_checks="proof checked line by line; valid. Consequence 'iterated re-encoding cannot increase rate' valid (only <=).",
   verdict="VALID / PROVED FRAGMENT (with minor overclaim in its stated equality consequence)",
   proof_gaps="The text also asserts 'lim_k R^(k) = R_m0(A0)'. Only R^(k+1) <= R^(k) <= R_m0(A0) is proved; equality needs the (unproved) equality case at every step. 'Renormalization invariance' should read non-increase. No numerical test needed.",
   prior_art="Elementary consequence of the rowdep union-of-products grammar; not a new mechanism."),

 C(id="L-03", pod="L", files=[PODL+"OBJECT.md (Lemma 2.2)", PODL+"members/c7-l-w1/outputs/rate_ceiling.txt", PODL+"members/c7-l-w1/outputs/ordinary_width_bound.txt"],
   claim="Row-multiplicity ceiling: if all |A_a| <= rho^m then rate <= rho*|W_N|^{1/(mN)}. For the 700-coordinate 22001-row layout with largest block rate rho_side=3.2585882880711665 the ceiling is 3.305468184792 < theta; reaching theta needs >= (theta/rho_side)^700 ~ 289954 rows (13.18x the actual 22001).",
   laws_checked=["elementary bound sum_w prod |A| <= |W| rho^{mN}", "mN=700, |W|<=22001", "root arithmetic"],
   exact_checks="Independently recomputed: exp(ln(22001)/700)=1.014386566; rho_side*that=3.305468185 < theta=3.317667207; (theta/rho_side)^700=289954.28; with 367^{1/5}=3.2578659668 ceiling 3.304735472 and threshold 338629.7. All match w1 output. theta^700/M=274642.39 consistent.",
   verdict="VALID FRAGMENT",
   proof_gaps="The ceiling is a true bound on any layout with that row budget and max block rate; it is NOT a proof that no other growing-row/layout family reaches theta. The actual top-level tokens of the preprint layout include non-ordinary mixed tokens; w1 explicitly says the finite mixed-token verification needs the absent ancillary nodes/representations table, so the strict ceiling for the actual published layout is conditional on that finite check.",
   prior_art="Row-budget inequality is elementary; numerical layout values are read from the external rowdep report/scratch/rowdep.txt (not independently re-certified)."),

 C(id="L-04", pod="L", files=[PODL+"OBJECT.md (Prop 3.3, Lemma 3.4)", PODL+"members/c7-l-w3/README.md", PODL+"members/c7-l-w4/outputs/theta_exact_brackets.json"],
   claim="theta(C7) = 7cos(pi/7)/(1+cos(pi/7)) is the unique root >7/3 of p(x)=x^3+7x^2-49x+49; it has a real conjugate in (-12,-11) with modulus >11>theta, hence is not a Perron number and is not the spectral radius of any nonnegative integer/rational matrix. No finite-state linear integer transfer tower can have rate theta. Also theta^d irrational for all d; floor(theta^d) for d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557.",
   laws_checked=["p irreducible over Q (no rational roots +-1,+-7,+-49)", "root intervals: p(-12)<0<p(-11), p(1)>0>p(2)", "Perron number definition (algebraic integer dominating all conjugates in modulus)", "floor theta^d computed by exact integer comparison", "irrationality -> alpha_d <= floor(theta^d) < theta^d"],
   exact_checks="Independently confirmed: Decimal theta=3.317667207394095392733208298072381371461931021996677379180551322...; floor(theta^d), d=1..10, reproduced exactly [3,11,36,121,401,1333,4424,14677,48696,161557]; p(3.317667...)=0 to 90 digits; cubic has no rational root; roots sum -7, product -49.",
   verdict="VALID / PROVED FRAGMENT (with a minor false inequality and scope caveat)",
   proof_gaps="Lemma 3.4 writes 'floor(theta^d) <= theta^d - 1'; this is FALSE (d=1: 3 > 2.317...). Correct: floor(theta^d) < theta^d (since irrational). The Perron argument rules out finite-state nonnegative integer/rational LINEAR transfer towers only; growing-state, nonlinear or non-integer-weight recursions are not excluded (the text says so).",
   prior_art="theta multiplicativity/irrationality and theta-tight dual structure are in the prior record; Perron obstruction to finite-state integer towers appears to be a new elementary observation, not a capacity result."),

 C(id="L-05", pod="L", files=[PODL+"OBJECT.md (Def 1.5, B7)", PODL+"CALIBRATION.md (B7 note)"],
   claim="Definition 1.5: TH(H)={x>=0: exists M>=0, M_aa=x_a, M_ab=0 for ab in E(H)}; theta_w(H)=max{sum w_a x_a : x in TH(H)}; R_m(A) <= theta_w(H_A)^{1/m}; if theta_w(H_A)^{1/m}<theta then A is ruled out.",
   laws_checked=["boundedness/normalization of a theta body", "weighted theta inequality R(H,w) <= theta_w(H)", "monotonicity of theta body under inclusion"],
   exact_checks="As written TH(H) is a cone: if (M,x) is feasible then (lambda M, lambda x) is feasible for every lambda>0. With positive weights w_a, max sum w_a x_a = +infinity. For example H=C7: x=(1,1,...,1) is feasible via M=J PSD with diag 1 and edge entries 1 (not zero)...; more directly scale any feasible M. Therefore theta_w as defined is not finite and B7's screen is vacuous.",
   verdict="UNSUPPORTED / OVERCLAIM as written (fixable definitional defect)",
   proof_gaps="Missing normalization 0<=x_a<=1 (equivalently M_aa<=1 / the standard theta body with orthogonality on edges of H). With x in [0,1]^s the standard weighted theta body bound is valid (integer weights = blow-up with stable sets; theta multiplicative under strong powers), so B7 is repairable. No weighted-theta SDP value is used in any positive proof in Pod L; only the screen is affected.",
   prior_art="Standard Lovasz theta body/weighted theta; the omission is a definitional bug, not a mathematical obstruction."),

 C(id="L-06", pod="L", files=[PODL+"OBJECT.md (Lemma L*, Sec 4)", PODL+"BLOCKER.md"],
   claim="Single missing lemma L*: exists m>=1 and a width-m block system A with R_m(A)=theta; 'or, equivalently, a sequence A^(k) at widths m_k with R_{m_k}(A^(k))->theta'. Claimed equivalence with the equality branch Theta(C7)=theta.",
   laws_checked=["R_m(A) <= Theta(C7) (every C_W(A) is a code in C7^{mN})", "sup_{m,A} R_m(A)=Theta(C7) via singleton-symbol system m=1,s=7,A_a={a}", "quantifier check: fixed m vs growing m_k"],
   exact_checks="sup_{m,A} R_m(A)=Theta(C7) is correct (m=1 singletons give R_1=Theta; all R_m<=Theta). The 'sequence at widths m_k' form is immediate from any sequence of codes with |C_k|^{1/n_k}->theta; it is literally equivalent to Theta=theta and adds no lemma. Fixed-m existence is strictly stronger and not implied by Theta=theta.",
   verdict="CONDITIONAL / OPEN (definitional quantifier overclaim)",
   proof_gaps="The main 'equivalence' is not an equivalence: the sequence form is tautological, the fixed-m form is an extra strong compactness/attainment conjecture. No candidate (m,A) with R_m(A)=theta is exhibited; no finite code is claimed as a capacity proof (honest). Rephrase: either find a fixed-m block system with R_m(A)=theta (strong), or prove Theta=theta (equivalent to the sequence form).",
   prior_art="Reformulates the row-dependent-substitution architecture (Abdul-Hadi); no new all-n construction."),

 C(id="L-07", pod="L", files=[PODL+"CALIBRATION.md", PODL+"members/c7-pod-l/outputs/lead_analysis.json", PODL+"members/c7-l-w4/outputs/exact_small_powers.json"],
   claim="Exact calibration: theta bracket/floors; alpha(C7)=3, alpha(C7^2)=10 (MILP), alpha(C7^3)>=33 witness; C5 pentagon alpha(C5^2)=5=theta(C5)^2; known lower records table; theta/B etc.",
   laws_checked=["exact zero-conflict test for every displayed witness", "independent exact alpha values"],
   exact_checks="Independently verified: theta 90-digit value; floor table; C7^2 witness (10 words, 0 conflicts, exact MILP optimum 10 by HiGHS); C7^3 33-word witness (528 pairs, 0 conflicts, rate 3.20753433<theta; upper bound <=33 cited from read-only Lean/Cited literature, not re-run); alpha(C5)=2, alpha(C5^2)=5, alpha(C5^3)=10 by MILP; C5 pentagon witness; C5^4=25 by product witness + theta(C5)^4=25 (not MILP).",
   verdict="VALID (calibration; minor errata only)",
   proof_gaps="Minor errata found: BLOCKER/CALIBRATION say the d=10 deficit is 26794; correct 161557-134753=26804. CALIBRATION renders the 30-digit bracket interval as ...0953744..0953745; the exact integers give ...095392733208298072..073. Neither affects any result. alpha(C7^3) upper bound is cited (Lean), not independently recomputed here or by w4; our MILP for C7^3 was killed after >5 min.",
   prior_art="All small alpha values and theta are prior record (Baumert et al., Lean SmallPowers/AlphaC7Cube); no corridor change."),

 C(id="L-08", pod="L", files=[PODL+"BLOCKER.md (P1-P13, Sec 3)", PODL+"CALIBRATION.md"],
   claim="Structural constraints P1-P13: separation-pair bound w_a+w_b<=alpha_m; no single-version tightness; edgeless conflict graph reduces to union code; row-multiplicity ceiling; Perron obstruction; weighted theta screen; homomorphism non-monotonicity examples (C5->C3, K2->C5).",
   laws_checked=["T=P2: A_a,A_b disjoint independent and separated -> union is independent -> w_a+w_b<=alpha_m", "P1,P3: valid", "hom-monotonicity: tested claimed counterexamples"],
   exact_checks="P2/P1/P3 valid. C5->C3: Theta(C5)=sqrt5>1=Theta(C3) is a genuine refutation of homomorphism monotonicity. K2->C5 is NOT a counterexample: Theta(K2)=1<sqrt5=Theta(C5) (consistent). All stated record numbers checked where reproduced above.",
   verdict="VALID FRAGMENT (one non-refuting example; minor typos)",
   proof_gaps="Only C5->C3 refutes homomorphism monotonicity; drop or replace K2->C5. No proof of any strict bound below theta; status open is honest.",
   prior_art="Homomorphism non-monotonicity of Shannon capacity is standard; P2-P13 assemble known facts."),

 C(id="L-09", pod="L", files=[PODL+"members/c7-l-w1/README.md", PODL+"members/c7-l-w1/outputs/{rate_ceiling,ordinary_B_rate,ordinary_width_bound,tropical_perron,algebra_check}.txt"],
   claim="Row-budget theorem and strict ceilings for fixed-row-budget/fixed-layout iteration classes; ordinary (seed+flip) algebra: |N|=E_k=(367^k+277^k)/2, |A|+|D|=R_k=(367^k-277^k)/2; balanced-doubling rate 3.2586275363; universal bound 3.2923503905; exact componentwise DP upper bound 3.2613769999 for widths k<=35; iterated ceilings 3.3050750939 (from 367^{1/5}) and 3.2591757598 (from rowdep rate).",
   laws_checked=["row-budget inequality |C|<=N rho^L valid", "recurrence limsup R_t<=R_0 M^{1/(L0(k-1))} valid", "ordinary recursion checked against algebra_check for k=1..12", "universal scalar recursion c->c^2+4/45: log(c_t)/2^t converges even though c_t diverges, giving a valid loose upper rate 3.29235", "componentwise max DP: F monotone, so MV[k] upper bounds every ordinary tree at width k"],
   exact_checks="Verified ordinary formulas N=E_k, A+D=R_k against table k=1..12; verified all quoted ceilings arithmetically (22001^{1/700}=1.014386566; 3.258588288*that=3.305468185; 3.2613769999*1.014386566=3.308297; iterated numbers match). mincut/price values k=3..9 recomputed exactly: lambda_k=(R_k-Q_k)/(J_k-367^k)=18.874600933, 15.878019254, 13.653242003, 11.988526214, 10.784139859, 9.878355681, 9.145763892 (paper values match to printed digits).",
   verdict="VALID FRAGMENT / CONDITIONAL for the actual paper layout",
   proof_gaps="No positive all-n rate result. The strict ceiling for the actual 700-code layout needs the top-level mixed-token block-rate verification against rho_theta=3.2706142977; w1 says the ancillary nodes/representations tables were not supplied, so that finite check is NOT done. The row-budget ceiling applies only to fixed row budget/fixed grammar towers. 'limsup R_t<=...' fine; 'no fixed-layout tower reaches theta' true under the stated fixed-M, fixed k assumptions.",
   prior_art="Ordinary algebra/side tables and row-dependent substitution are from the external rowdep preprint; w1 only re-derives and adds a simple row-budget ceiling."),

 C(id="L-10", pod="L", files=[PODL+"members/c7-l-w2/README.md", PODL+"members/c7-l-w2/outputs/verification.json"],
   claim="Linear/dissociated arithmetic family: L_n=max dim F7-subspace avoiding {-1,0,1}^n minus {0} = n - min{m: D_7(m)>=n}; D_7(m)>=floor(5m/2) all m; D_7(m)<=floor(2.606193906...m) via Lovasz theta; exact values 2,5,7,10,(12..13),15,17..18,20; 3/5<=R_lin<=log_7 theta=0.6162986961; n=5 kernel code 343 words; Conjecture C D_7(m)=floor(5m/2) => rate 7^{3/5}=3.21409585.",
   laws_checked=["dissociated <-> no nonzero {-1,0,1} relation", "ker parity-check dimension n-m and H cap B={0}", "counting 2^n<=7^m", "Lovasz bound 7^{n-m}<=alpha(C7^n)<=theta^n gives D_7(m)<=m/(1-log_7 theta)"],
   exact_checks="Independently verified: [1,7,9,11,22] is a dissociated 5-set in F7^2; bitset DFS finds no 6-set containing e0,e1 (consistent with D_7(2)=5, since any spanning dissociated set has a basis; D_7(1)=2 by brute force); M=[[1,0,2,4,1],[0,1,1,1,3]] columns dissociated, kernel has 343 words, 0 box hits, 58653/58653 pairs 0 conflicts; 7^{3/5}=3.2140958497; log_7 theta=0.6162986960946102; threshold coefficient 1/(1-log_7 theta)=2.606193906097782; lower density floor(5m/2)/m -> 2.5.",
   verdict="VALID / PROVED FRAGMENT; PRIOR-ART DUPLICATE",
   proof_gaps="Conjecture C (D_7(m)=floor(5m/2)) is open; first open D_7(5) in {12,13} (= edge-free [13,8]_7 question). Reaching theta requires density delta>=2.606193906 (not 2.60655 as in lead relay); the proved construction reaches only 2.5, gap 0.10619; counting alone gives 2.807. No route to theta is new or proved. Note the lead's 2.60655 is a numerical slip; use 2.606193906.",
   prior_art="Essentially identical to the 2026-12-16 Socratic Step-19 linear thread (research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md, WORKING_STATE_HISTORY lines 290-295): D_pm(Z7^r)=floor(5r/2)+1 iff max dissociated size floor(5r/2) for r=1,2,3,4,6,8; theta upper 2.606r; Conjecture L; [13,8]_7 open; Theta_lin=7^{3/5}. w2's README does not cite this prior art. Not a refutation, but not new."),

 C(id="L-11", pod="L", files=[PODL+"members/c7-l-w3/README.md", PODL+"members/c7-l-w3/outputs/{theta_exact,dual_spectrum,dual_structure_theorem,calibration,face_rigidity,mechanism_lp}.json"],
   claim="Exact n=1 theta primal/dual; Theorem 2.1 explicit extremal dual M_n for all strong powers with kernel {0} union {a: some |a_i|=3} (dim 7^n-5^n+1); Theorem 3.1 defect identity (1/7^n) sum_{a in B0 minus {0}} muhat_n(a)|hat 1_S(a)|^2 = |S|(theta^n-|S|) and star-bounds; equality architecture corollaries (a),(c).",
   laws_checked=["dual feasibility M_n=theta^n I-J+Y_n, Y_n zero-diag edge-supported, eigenvalues prod w(a_i)-7^n delta_{a,0}", "alpha, beta eigenvalues of M*", "X* circulant first row f, eigenvalues theta/7, 1/2-theta/14, 0", "defect identity via 1_S^T M_n 1_S=theta^n|S|-|S|^2 (independence kills Y_n)", "monotone/concave inequality manipulations for (a),(c)"],
   exact_checks="Formulas independently checked: M*=theta I-J+yA(C7), y=(7-theta)/2; eigenvalues alpha=theta+(7-theta)cos(2pi/7)=5.613564..., beta=theta+(7-theta)cos(4pi/7)=2.498271..., zeros on modes {0,+-3}; X* row sums theta/7, circulant eigenvalues match. M_n eigenvalues prod_i w(a_i)-7^n delta_{a,0}, w=(7,alpha,beta,0); zero set and min positive beta^n, max 7^{n-1}alpha verified. Defect identity algebra valid; resulting bounds (theta/alpha)(theta/7)^{n-1} delta_n <= phi_n <= (theta/beta)^n delta_n verified. Numeric calibrations phi_1=0.09058, phi_2=0.06746 consistent with bounds 0.05659/0.12715 and 0.02562/0.16133.",
   verdict="VALID / PROVED FRAGMENT for theta structure + defect identity; UNSUPPORTED / OVERCLAIM for corollaries (a) and (c) as stated",
   proof_gaps="(a) writes phi_n(S_n) <= (theta/beta)^n delta_n -> 0 from delta_n->0; false without exponential rate on delta_n (theta/beta=1.328>1). A correct converse needs phi_n=o((theta/7)^n) (theta/7=0.47395), not o((theta/alpha)^n) (theta/alpha=0.59099) as written. (c) needs a uniform lower bound decaying slower than (theta/beta)^n to contradict near-extremal sets; c decaying like (theta/alpha)^n is insufficient. (d) frac(theta^n) tiny examples not recomputed; (e) theta multiplicative statement is standard. No strict bound proved.",
   prior_art="theta dual kernel/dim 7^n-5^n+1 (u1 face), DNN dual theta^d-tight, and defect/Fourier identities are prior record (2026-12-18 u1 Rényi-2/stress tests, A41 etc.). No new mechanism."),

 C(id="L-12", pod="L", files=[PODL+"members/c7-l-w5/README.md (Sec 1-3)", PODL+"members/c7-l-w5/scripts/{quotient_codes,circular_rounding,averaging_scan,lp_delsarte}.py"],
   claim="Transfer laws: (1) subgraph (not necessarily induced) H subset G => alpha(H^{box m})<=alpha(G^{box m}), Theta(H)<=Theta(G); (2) surjective homomorphism quotient transfer; (3) strong product supermultiplicativity. Quotient/gauge results; Appendix-A 362 sharp for prescribed phases; phase-averaged rounding bound (N-E)^{1/d} (table max 3.225373); Delsarte LP=theta^n.",
   laws_checked=["non-induced subgraph direction", "surjective homomorphism preimage of independent set is independent and >=|I|", "averaging probability formula p_i(t) and E(d,N)=sum_{t=1}^{N-1}(N-t) prod p_i(t)", "exact zero-conflict for listed codes"],
   exact_checks="Independently verified with check_witness: 105-word union-of-cosets code in C7^4 (0 conflicts, rate 3.201085873) and 362-word code in C7^5 (0 conflicts, rate 3.248940172<367^{1/5}); Delsarte LP values at n=1..5 from w5 output are theta^n to solver precision (no independent LP rerun). Averaging formula derived and checked logically; reported values not rerun.",
   verdict="MIXED: REFUTED for transfer law (1) and for 'any subgraph transfer never exceeds Theta(C7)'; VALID FRAGMENT for surjective quotient, strong product, quotient computations, 362/105 witnesses, averaging theorem; UNSUPPORTED minor overclaim on 'maximum translation-invariant code'.",
   proof_gaps="Law (1) is false as stated: non-induced subgraph has fewer edges, so independent sets of H need not be independent in G. Exact counterexample: H=two isolated vertices (edgeless on 2 vertices) is a non-induced subgraph of K2; alpha(H)=2>1=alpha(K2), Theta(H)=2>1=Theta(K2). It is true only for INDUCED subgraphs. Also the claimed general 'f monotone decreasing under graph homomorphisms' is false: K2->C5 is a homomorphism, f(K2)=1<sqrt5=f(C5) for the Lovasz point (and Theta(K2)=1<Theta(C5)). The W32.3 window is a recorded prior fact, but its one-line derivation in w5 via hom-monotonicity is not valid and should be replaced. 'Maximum translation-invariant code in C7^4 is 105' is false if H={0} is allowed (any 108-code is translation-invariant); should say maximum over NONTRIVIAL subgroups H with H cap B={0}.",
   prior_art="Appendix A/circular rounding is the external rowdep preprint; quotient/Delsarte/gauge negative results align with prior record; the averaging bound (max 3.225) is elementary and weaker than certified 3.25884."),

 C(id="L-13", pod="L", files=[PODL+"members/c7-l-w4/README.md", PODL+"members/c7-l-w4/outputs/exact_small_powers.json", PODL+"members/c7-l-w4/outputs/theta_exact_brackets.json"],
   claim="Exact calibration lab: alpha(C7)=3 (7 max sets, 0 of size 4), alpha(C7^2)=10 (1061-node max-clique and Bron-Kerbosch 980 max sets), alpha(C7^3)>=33 explicit witness with 528 pairs 0 conflicts (upper <=33 cited Lean/literature), C5 exact, theta brackets 90d, weight-rule toy checks (784 products etc.).",
   laws_checked=["exact zero-conflict on witness words", "bracket arithmetic", "weight rule 2 toy identity"],
   exact_checks="Independently ran my exact checker on the C7^2 witnesses and the C7^3 33-word witness: 0 conflicts (45/45 pairs and 528/528 pairs), alpha(C7^2)=10 also confirmed by my HiGHS MILP; floors/theta confirmed; C7^3 rate 3.20753433<theta. C7^3 upper bound only cited (Lean theorem present read-only).",
   verdict="VALID / PROVED FRAGMENT (calibration)",
   proof_gaps="C7^3 upper bound not recomputed by w4 nor by me; no new all-n claim. Weight-rule toy checks are reported from their script, not rerun by me.",
   prior_art="alpha(C7^n) n<=3 = 3,10,33 are classical (Baumert et al. 1971) and Lean-proved in repo; no new result."),

 # ------------------------------- Pod E -------------------------------
 C(id="E-01", pod="E", files=[PODE+"members/c7-pod-e/README.md", PODE+"members/c7-pod-e/scripts/lead_constants.py", PODE+"members/c7-e-w5/outputs/calibration_report.txt"],
   claim="Calibration constants: theta(C7)=7cos/(1+cos)=3.3176672073940954...; u1=1/(2cos(pi/7)); m1(3/5)=31/101 on support {0,1,2,3,5}; weighted C5 q=(359,19,8,8,348): alpha_w=367, alpha_w^2=134753, theta_w=367.5885577389; G27 alpha=6, theta(G27)=9, Theta(G27)<=7; alpha(C7)=3, alpha(C7^2)=10; W32.3 window.",
   laws_checked=["exact support enumeration KKT", "exact integer/weighted MIS arithmetic", "G27 SRG(27,10,1,5) identities and exact alpha by two solvers", "SDP theta values"],
   exact_checks="Independently re-derived m1(3/5)=31/101 over all 127 supports with Fractions: unique min, support {0,1,2,3,5}, p=(25,10,10,25,0,31,0)/101, all 15 stationary supports enumerated; matches exactly. alpha_w=367, alpha_w^2=134753, sum(q)=742, best affine pair weight 250474 confirmed. theta 90-digit value and polynomial sign confirmed. alpha(C7)=3, alpha(C7^2)=10, alpha(C5)=2, alpha(C5^2)=5, alpha(G27)=6 by my MILP; theta SDP: C7 3.31766720742, G27 9.0000000009. theta_w/λ(C5,p*) are w5 SDP numerics (residuals recorded; reproduced to 3e-11 vs record), not exact arithmetic. G27 alpha=6 is correct (task prompt's 7 is a typo).",
   verdict="VALID / calibration (SDP values numerical)",
   proof_gaps="theta_w and lambda(C5,p*) are floating SDP values, not certified exact; they match prior record brackets. No strict bound claimed.",
   prior_art="All constants are prior record (W-01 weighted C5, grand-blackboard calibration suite, ROUND4_FOLLOWUP); independent recheck adds no new theorem."),

 C(id="E-02", pod="E", files=[PODE+"members/c7-pod-e/README.md (Lead-level structural findings)", PODE+"members/c7-pod-e/submission.json"],
   claim="Mixed-LM superadditive envelope: M_{d,k}=L_{u1}^{tensor(d-k)} tensor Q_{C7}^{tensor k}, Psi_{d,k}=1/min_p p^T M_{d,k}p. Then Psi_{d1+d2,k1+k2} >= Psi_{d1,k1}Psi_{d2,k2}; Theta_mix(theta)=lim_{k/d->theta} Psi_{d,k}^{1/d}=sup_d Psi_{d,theta d}^{1/d} for rational theta; f(theta)=log Theta_mix is concave on [0,1], f(0)=log theta, f(1)=log Theta; tensor floor Psi_{d,k}>=theta^{d-k} alpha_k gives f(theta)>=(1-theta)log theta + theta log Theta.",
   laws_checked=["product-distribution test p=q tensor r: p^T(M1 tensor M2)p=(q^T M1 q)(r^T M2 r) => min<=product => Psi>=product", "Fekete superadditive limit along a ray", "concavity of f via combining sequences (d1,k1)+(d2,k2)", "tensor floor from separate minima", "endpoint values Psi_{d,0}=theta^d, Psi_{d,d}=alpha_d"],
   exact_checks="Algebra and directions verified: supermultiplicativity correct; f concave and endpoint values correct; chord lower bound correct. Psi_{2,0}=theta^2=11.0069157, Psi_{2,2}=alpha_2=10, and the two recorded slopes -0.053435,-0.042503 match ln(Psi_{2,1}/Psi_{2,0}), ln(Psi_{2,2}/Psi_{2,1}); Psi_{3,2}=30+theta=33.317667 and Psi_{3,3}=33 are consistent with d=3 slopes. No strict bound on Theta(C7) obtained.",
   verdict="VALID PROOF FRAGMENT",
   proof_gaps="The equality 'lim_{k/d->theta} Psi^{1/d}=sup_d along the exact ray' needs monotonicity of k->Psi_{d,k} (or a definition restricting the limit to the ray); supermultiplicativity alone proves Fekete along rational rays, not along arbitrary k/d->theta. Also f is a log of a limit; no strict-gap lever: it is a reformulation, not an upper bound below theta. Endpoint f(1)=log Theta uses the unknown Theta; so not computable.",
   prior_art="Mixed Lovasz-Motzkin family and Psi_{d,k} values (Psi_{2,1}=10.4341959791, Psi^infty=7+theta, etc.) are prior cycle20/21 record; superadditivity/concavity is a clean reformulation, not a new bound."),

 C(id="E-03", pod="E", files=[PODE+"members/c7-pod-e/README.md", PODE+"members/c7-pod-e/submission.json"],
   claim="Conditional affineness obstruction for Track M: if k->log Psi_{d,k} is discretely convex for every d, then log Psi_{d,k}<=(d-k)log theta+(k/d)log alpha_d, hence f(theta)<=(1-theta)log theta+theta log Theta, so Theta_mix(theta)=theta^{1-theta}Theta(C7)^theta (Track M gives no strict-gap lever beyond Theta itself). Numerics d=2,3,4 slopes increasing.",
   laws_checked=["discrete convex sequence lies below its endpoint chord", "divide by d and take k/d->theta", "combine with tensor-floor chord lower bound"],
   exact_checks="Logic valid. Numerics: d=2 slopes verified from record values (-0.053435,-0.042503); d=3,4 slope lists from record are finite data only and not independently recomputed (d=3 endpoints consistent with known Psi_{3,2}=30+theta, Psi_{3,3}=33). No all-d proof.",
   verdict="CONDITIONAL (finite-level numerics only; no strict upper bound)",
   proof_gaps="Discrete convexity of k->log Psi_{d,k} is unproved for any d>4 and for all d. Even if true, conclusion is an identity Theta_mix(theta)=theta^{1-theta}Theta^theta, not a value of Theta and not a strict bound below theta; it only says Track M is equivalent to the original problem. Do not present as progress on strict branch.",
   prior_art="Track M was previously reduced/ stress-tested (DNN theta^d-tight, transfer matrix, etc.); this is a conditional affine reformulation."),

 C(id="E-04", pod="E", files=[PODE+"members/c7-e-w4/outputs/{n1_exact,n2_exact,n3_pstar_exact,c5_calibration}.json", PODE+"members/c7-e-w1/outputs/{n1_exact,n2_minimizers,n3_minimizers}.json", PODE+"members/c7-pod-e/README.md"],
   claim="C1/SP/G2 architecture and exact minimizer data at s=3/5: n=1 m1=31/101, H=1.5116641, Delta=0.3305308, E=0.2299585, Vh=0.0565348, Iq=1.0636646; n=2 H=2.7354658, Delta=0.1815352, C1=0.2606271, Theta_n=-0.1288041, Gamma=0.0448112; n=3 exact p* support 87, m*=2218112/77998197, H=4.0483999, Delta=0.1627902, Lambda=0.1296204, E=0.3888611, VarA=0.4467795, Vh=0.1671534, Vr=0.3272502, C1=0.3959177, Theta_n=0.2763885, Gamma=0.0597646, qx=0.7056065, Iq=3.3613891, H(Y|X)=0.6870108. Also Delta_n=(H-H2)/n + log(1/qx)/n >=0. Scaling Delta/Iq=0.311,0.0818,0.0484.",
   laws_checked=["exact KKT: W p = m on support, off-support slack >0", "exact definitions E,VarA,Vh,Vr,C1,Theta,Gamma", "identity Delta=(H-H2)/n+log(1/qx)/n", "C1=Theta+2 Gamma"],
   exact_checks="Independently re-derived n=1 exact minimum (31/101) and n=1 features (match to displayed digits); n=3 p* parsed from prior exact file: m=2218112/77998197, C1=0.3959177195645597 matches prior record 0.3959177; Delta=0.1627902029, H=4.0483999361, E etc. read from exact output and algebraically consistent (Theta=0.2763884852, Gamma=0.0597646172, qx=0.7056065226, Iq=3.3613891099). n=2 values read from w4 exact JSON (not separately recomputed); n=1 matches our enumeration. Ratios 0.3305308/1.0636646=0.31075, 0.1815352/2.2192454=0.08180, 0.1627902/3.3613891=0.04843 consistent.",
   verdict="VALID / PROVED FRAGMENT (exact finite data); all-n SP/G2 OPEN",
   proof_gaps="No all-n entropy floor SP, no global-minimizer C1>=0 proof, no G2; finite n<=3 data only. Constant-beta two-replica incompatibility is only a scaling diagnostic (depends on assumed asymptotic positivity of Delta floor and linear growth of Iq).",
   prior_art="p* and C1 data are prior record (2026-12-18 m3-low-branch-search / c1-sp stress test); w4 reruns exact KKT checks. No new theorem about Theta."),

 C(id="E-05", pod="E", files=[PODE+"members/c7-e-w1/README.md (appeared ~12:55, 813 lines, status candidate)", PODE+"members/c7-e-w1/outputs/{exact_ineq,inequality_tests}.json", PODE+"members/c7-e-w1/scripts/{exact_ineq_check,inequality_analysis}.py"],
   claim="Candidate TRMI(1/8): Delta_n(s) >= (1/8) * I_q(X;Y)/n for all n, all s in [u1,3/5], all global minimisers p. README states status=candidate, one missing all-n lemma, no Theta(C7) bound claimed; unscaled constant-beta form refuted by scaling (I_q=Theta(n)); fails outside window at s=1 (Delta=0, I_q=ln alpha_n>0); exact n=1 interval certificate on [277479/500000,3/5] (100 cells) and finite exact point checks n=2,3; min ratio 0.1452883 at n=3 p*, s=3/5 (beta=1/7 also passes finite window data by 0.00243).",
   laws_checked=["n=1 exact support analytic formulas / interval arithmetic (reported certified)", "finite point values for n=2 (exact rational KKT) and n=3 (p* and grid)", "attempted all-n proof: none"],
   exact_checks="Finite data consistent: at n=3, Delta/(Iq/n)=3*0.1627902/3.3613891=0.14529>1/7=0.142857 (margin 0.00243), >1/8; at n=2 2*0.1815352/2.2192454=0.16364; n=1 0.31075. Ratios n*Delta/Iq decrease with n; no proof they stay >=beta for all n. n=1 interval certificate and n=2,3 checks are from w1 scripts (not independently rerun by me beyond the numbers above).",
   verdict="CONDITIONAL / UNPROVED candidate (honestly labelled candidate; finite verification only)",
   proof_gaps="Inequality is unproved for all n and all global minimizers; β=1/7 passes at n=3 by only 0.0024 and the observed ratio is decreasing, so an all-n proof needs a new argument; no all-n implication to Theta<theta is supplied. n=1 exact interval check does not establish n>=4. Treat as laboratory inequality, not a theorem.",
   prior_art="Related to prior C1/SP/two-replica inequalities (W6_C1/W6_SP, 2026-12-18 stress tests); not a new all-n mechanism."),

 C(id="E-06", pod="E", files=[PODE+"members/c7-e-w4/outputs/{eoh_calibration,structural_lemmas,kkt_counterexample_eoh}.json", PODE+"members/c7-e-w4/scripts/06_structural_lemmas.py"],
   claim="Candidate EOH: Delta_n(s) >= c * Lambda_n(s)^{1/2}, c=9/20, on interval [0.56,0.6]; all checked global minimizer points pass (min ratio 0.452159 at n=3 p*, s=3/5); if proved for all n on the interval, conditional integral floor 0.000327677 and conditional Theta bound 3.31658026 < theta=3.31766721.",
   laws_checked=["finite point ratio checks", "integral-floor implication (R30-1) conditional on EOH", "KKT points outside global minimizers"],
   exact_checks="Ratios at n=3 p*, s=3/5: Delta/sqrt(Lambda)=0.1627902/sqrt(0.12962037)=0.452159>0.45 (tight margin 0.00216). KKT counterexamples S62/S65 (local, non-global, m>global min): ratios 0.34054 and 0.35836 < 0.45, so EOH_c=0.45 is FALSE for all KKT stationary points. It may only be a statement about global minimizers. Conditional bound arithmetic from their JSON: Theta bound 3.31658026<theta.",
   verdict="CONDITIONAL / UNPROVED candidate; local-KKT counterexample",
   proof_gaps="EOH unproved for all n; it already fails at non-global KKT points. Even granted, the resulting Theta improvement is tiny (3.31658 vs 3.31767) and requires establishing a uniform positive interval floor and all-n global minimizer classification (SP/G2-level difficulty). No theorem yet.",
   prior_art="Delta_n(s) floor programme is the prior C1/SP interval entropy-floor architecture; this is a numerical candidate inequality, not a proof."),

 C(id="E-07", pod="E", files=[PODE+"members/c7-e-w5/README.md", PODE+"members/c7-e-w5/outputs/{calibration_report,corner_obstruction}.txt", PODE+"members/c7-e-w5/scripts/corner_obstruction.py"],
   claim="Vrana convex-corner analysis: radius lemma f_C(G)=max_P exp H_C(P)=1/m(C), m(C)=max{a in C} min_v a_v; known corner table (VP, QSTAB, FRAC, VP(Gbar), TH, C_theta); obstructions: VP(C7) subset C subset TH(C7) => f in [7/theta,7/3] < alpha=3; VP(C7) not subset C_theta(C7); restrictions of C_theta can only increase f; four parametric families F1-F4 all fail calibration/axioms; no new strict-gap corner.",
   laws_checked=["Sion minimax / radius lemma", "inclusion monotonicity of m(C)", "corner radius computations for vertex-transitive graphs", "F1-F4 interval arithmetic", "axiom diagnostics C1-C4"],
   exact_checks="Radius lemma proof checked (H_C(P)=min_a -sum P log a is concave in P, convex in a; Sion gives max_P min_a = min_a max_P and max_P -sum P log a = -log min a; Aut averaging gives m=max{t:t1 in C}). Table values checked against theta/alpha/omega: TH(C7) m=theta/7, f=7/theta=2.109916<3; C_theta(C7)=TH(C7bar) m=1/theta, f=theta; VP m=3/7, f=7/3; G27 alpha=6, theta=9. F1 window lambda<=0.0315353 and G27 lambda>=1/7 disjoint (recomputed lambda*=0.03153533, 1/7=0.142857). Numeric SDP values referenced match our independent checks (theta C7/G27, alpha G27=6). Obstruction VP subset C subset TH is valid conditional on definitions.",
   verdict="VALID FRAGMENT for radius lemma/obstructions on tested corner families; REFUTED sub-claim on homomorphism monotonicity of f",
   proof_gaps="The README claims 'f is monotone decreasing under graph homomorphisms'. FALSE: K2->C5 is a homomorphism, f(K2)=1 (for C_theta=TH(Gbar): TH(edgeless2)=[0,1]^2, m=1) < sqrt5=f(C5). The listed 'K2->C5' elsewhere as a falsity example is also not a refuter of G->H => Theta(G)<=Theta(H) (Theta(K2)=1<sqrt5). Only C5->C3 is a refuter. The W32.3 window is a recorded prior fact; its derivation by hom-monotonicity in w5 is invalid. The obstructions cover only corners inside TH/inside C_theta or four parametric families; not arbitrary functors. Numeric SDP inputs are not exact certificates (residuals reported). No strict bound below theta.",
   prior_art="Vrana convex-corner/entropy framework and FRAC/QSTAB traps are prior Step-21 S4 material; theta/VP/TH corner table is standard; the obstruction family analysis is a negative screen, not a new bound."),

 C(id="E-08", pod="E", files=[PODE+"members/c7-pod-e/README.md Sec 4", PODE+"members/c7-e-w2/scripts/explore_*.py", PODE+"members/c7-e-w4/outputs/c5_calibration.json"],
   claim="Weighted-C5 landscape: C(C5,U)=lambda(C5,U)=log sqrt5 is the unique known equality case of C<=lambda; lambda(C5,P)+lambda(C5,sigma_*P)=H(P); W-01 killed relaxation H_f(C5)=5/2!=sqrt5; status of F_{H_f}(C5,P) vs lambda for non-uniform P is open; weighted pentagon C(C5,P)<lambda(C5,P) for one full-support P would imply Theta(C7)<theta.",
   laws_checked=["recorded weighted-pentagon reduction direction (C<lambda strict for full-support P => Theta<theta)", "uniform C5 calibration C=U=lambda=log sqrt5", "lambda identity"],
   exact_checks="C5 uniform equality log sqrt5=0.804718956 and alpha_w constants verified. The identity lambda(C5,P)+lambda(C5,sigma_*P)=H(P) and the non-uniform F_Hf statements had no completed proof/README from w2 at audit time (only scripts, no outputs/README); not independently verified. No strict inequality C<lambda was established.",
   verdict="CONDITIONAL / UNVERIFIED (prior-record context; no new theorem)",
   proof_gaps="Strict C(C5,P)<lambda(C5,P) for a full-support P remains open; no numeric minimizer counts as proof. The stated identity needs a proof and definition of sigma_*; w2's work at audit time is exploratory scripts only. Do not cite as proved without w2 report.",
   prior_art="Weighted C5 reduction, P*=C5[359,19,8,8,348], lambda=0.1417522471, theta_w=367.5885577 and W-01 kill are prior record; nothing new proved."),
]

submission = {
  "auditor": "c7-pod-v/c7-v-w4",
  "role": "independent adversarial audit of Pod L and Pod E (phase 0)",
  "tree": "tree-6be26c8968d658d3",
  "shared_task": "task-51",
  "audit_window_EST": "2026-12-21 12:36-12:55",
  "write_scope": MY,
  "ground_truth": {
    "theta_C7_90d": "3.3176672073940953927332082980723813714619310219966773791805513220057744353093304477125674273158074971514992036",
    "certified_lower": "3.2588407547461085",
    "rowdep_report_external": "3.258840854198368095938177042064 (NOT independently re-certified here; external report)",
    "theta_C5": "sqrt(5)=2.2360679774997896964",
    "alpha_C7": 3, "alpha_C7_2": 10, "alpha_C7_3": 33,
    "alpha_C5": 2, "alpha_C5_2": 5,
    "alpha_G27": 6, "vartheta_G27": 9, "Theta_G27_upper": 7
  },
  "independent_tools_delivered": [
    "scripts/auditlib.py", "scripts/check_witness.py", "scripts/check_calibration.py",
    "scripts/check_entropy_laws.py", "scripts/check_dissociated.py", "scripts/dissoc_fast.py",
    "scripts/verify_pod_e_constants.py", "scripts/verify_linear_n5.py", "scripts/AUDIT_RUBRIC.md",
    "scripts/build_submission.py"
  ],
  "independent_reproductions": [
    {"check": "theta closed form + cubic + roots + floors d<=10", "result": "PASS", "artifact": "outputs/verify_pod_e_constants.out; check_calibration.out"},
    {"check": "m1(3/5)=31/101 exact over all 127 supports (Fractions)", "result": "PASS unique global min; support {0,1,2,3,5}; p=(25,10,10,25,0,31,0)/101", "artifact": "outputs/verify_pod_e_constants.out"},
    {"check": "alpha(C5)=2, alpha(C5^2)=5, alpha(C5^3)=10, alpha(C7)=3, alpha(C7^2)=10, alpha(G27)=6 (HiGHS MILP)", "result": "PASS", "artifact": "outputs/check_calibration.out; outputs/check_entropy_laws_selftest.out"},
    {"check": "theta(C7)=3.3176672073940954, theta(C5)=sqrt5, theta(G27)=9 by CLARABEL SDP", "result": "PASS within 3e-10", "artifact": "outputs/check_entropy_laws_selftest.out"},
    {"check": "C7^2 10-word witnesses (Pod L lead + Pod L w4 + Pod E w5): exact zero-conflict, 45 pairs", "result": "PASS 0 conflicts; rate 3.16227766<theta", "artifact": "outputs/check_witness_podl_c7_2.out; witness_podl_c7_2b.out"},
    {"check": "C7^3 33-word witness from Pod L w4/external bundle: exact zero-conflict, 528 pairs", "result": "PASS 0 conflicts; rate 3.20753433", "artifact": "outputs/witness_podl_c7_3.out"},
    {"check": "Pod L w5 105-word union-of-cosets code in C7^4", "result": "PASS 0 conflicts; rate 3.201085873", "artifact": "outputs/witness_podl_c7_4_105.out"},
    {"check": "Pod L w5 362-word code in C7^5 (Appendix A phases)", "result": "PASS 0 conflicts; rate 3.248940172<367^{1/5}", "artifact": "outputs/witness_podl_c7_5_362.out"},
    {"check": "Pod L w2 D_7(2)=5 witness and 343-word linear [5,3] code kernel of [[1,0,2,4,1],[0,1,1,1,3]]", "result": "PASS: 5-set dissociated; no 6-set containing basis (bitset DFS, 861 nodes); 343 words, 0 box hits, 58653 pairs 0 conflicts; 7^{3/5}=3.21409585", "artifact": "outputs/verify_linear_n5.out; outputs/dissoc_m2_n6.out"},
    {"check": "weighted C5 q=(359,19,8,8,348): alpha_w=367, alpha_w^2=134753, |q|=742, best affine pair 250474", "result": "PASS", "artifact": "outputs/verify_pod_e_constants.out"},
    {"check": "Pod L w1 price table lambda_k k=3..9 and layout ceilings", "result": "PASS exact Fractions match to printed 6dp", "artifact": "outputs (see L-09/L-10)"}
  ],
  "prior_art_headlines": [
    "Pod L w2 (dissociated/linear F7 codes) duplicates the 2026-12-16 Socratic Step-19 linear thread L1_linear_state.md: D_pm(Z7^r)=floor(5r/2)+1 (Davenport constant) exact for r=1,2,3,4,6,8, D_pm-1 = max dissociated set; theta upper 2.606r; Conjecture L (D_7(m)=floor(5m/2)); first open [13,8]_7; Theta_lin=7^{3/5}=3.2141. w2 README omits this citation.",
    "Pod L w1 ordinary algebra/prices and Pod L w5 Appendix-A/circular rounding re-derive the external Abdul-Hadi rowdep preprint; VBP is a repackaging of its Lemma 2.1/eq.(2), not a new construction.",
    "Pod L w3 theta dual/defect structure and Pod E C1/SP, mixed-LM, weighted-C5, Vrana-corner material are prior-campaign record (u1 face dim 7^n-5^n+1; DNN theta^d-tight; W-01; Psi_{2,1}; 2026-12-18 stress tests).",
    "New (to this audit) elementary fragments: Pod L row-budget ceiling; Pod L w5 phase-averaged rounding bound (weak, max 3.225); Pod L Perron obstruction to finite-state nonnegative-integer linear transfer towers; Pod E superadditive/concave envelope of mixed-LM (reformulation only)."
  ],
  "bottom_line": "Neither pod proves Theta(C7)=theta or Theta(C7)<theta. Pod L's positive content is an honest conditional renormalization/row-budget/calibration framework with several fixable errata and one real transfer-law error (non-induced subgraph direction). Pod E's lead content is calibration + a conditional affine reformulation of Track M (no strict gap lever) + open entropy-floor candidates (TRMI/EOH) verified only at finite n; no all-n theorem. Independent checks all reproduced the claimed finite witnesses/constants; no strict bound below theta exists in either pod's audited deliverables.",
  "candidates": candidates
}

with open(os.path.join(ROOT, "submission.json"), "w") as f:
    json.dump(submission, f, indent=2)
print("wrote submission.json with", len(candidates), "candidates")
