#!/usr/bin/env python3
"""Build c7-v-w3 submission.json (per-candidate verdict ledger)."""
import json, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "submission.json")
P = "runs/phase0/pod_t_tensor/"

def f(x): return P + x

sub = {
 "auditor": "c7-pod-v/c7-v-w3",
 "timeline_tree": "tree-6be26c8968d658d3",
 "shared_task": "task-51",
 "audit_target": "Pod T (c7-pod-t and c7-t-w1..w5)",
 "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
 "status": "final_audit_of_available_Pod_T_deliverables",
 "pod_t_deliverables_at_audit": [
   f("paper_text.txt"), f("COMMON_BRIEF.md"), f("ADDENDUM_T_FITTING.md"),
   f("OBJECT.md"), f("CALIBRATION.md"), f("BLOCKER.md"), f("LEDGER.md"),
   f("agents/c7-pod-t/README.md"), f("agents/c7-pod-t/scripts/*"), f("agents/c7-pod-t/outputs/*"),
   f("agents/c7-t-w1..w5/scripts/*"), f("agents/c7-t-w1..w5/outputs/*")
 ],
 "overall_verdict": {
   "positive_candidate_H_below_theta": "NONE",
   "corridor_movement": "NONE",
   "summary": "Pod T produced no valid tensor spectral point H with H(T)<theta(C7). Its main new results are exact obstruction/narrowing fragments: (i) the sound pattern-fitting class and capacity implication are valid; (ii) all cut/geometric-cut functionals >=4; (iii) known additive functionals >=3.5 by prior Stage-34 Thm T2.2; (iv) an exact computer-assisted monomial-degeneration seal at >=4 for every P3-star-fitting tensor with >=21 nonzero off-diagonal entries (8470 matchings, min hitting set 36), leaving only sparse supports with <=20 nonzero off-diagonal entries; (v) no universal true-diagonal monomial <4> degeneration exists. Several wording overclaims/errata are recorded below; none changes the negative/obstruction status."
 },
 "calibration_receipts_w3": {
   "outputs": ["outputs/calibration_w3.out","outputs/calibration_w3.json","outputs/lawcheck_selftest.out","outputs/lawcheck_selftest.json","outputs/fitting_selftest.out","outputs/fitting_selftest.json","outputs/addendum_audit.out","outputs/addendum_audit.json","outputs/indep_w2_rank_loci.out","outputs/min_hitting_set.out","outputs/verify_extra_claims.out","outputs/verify_extra_claims.json","outputs/verify_matching_enum.out","outputs/verify_w5_Tclique_f2.out"],
   "exact_facts": {
     "sqrt5_bracket_width_le_2^-170": True,
     "theta_C7_root_of_x3_plus_7x2_minus_49x_plus_49_in_3_4": True,
     "theta_C7_float": 3.3176672073940954,
     "alpha_C5": 2, "alpha_C5sq": 5, "alpha_C5cube": 10,
     "alpha_C7": 3, "alpha_C7sq": 10,
     "alpha_C7cube_w3_milp_incumbent": 32,
     "alpha_C7cube_exact_prior_record": 33,
     "alpha_C5pow4_w3_milp_incumbent": 21,
     "alpha_G27": 6, "rank_Q(I-A_G27)": 7, "theta_G27_SDP_diagnostic": 9.00000000092362,
     "theta_C7_SDP_diagnostic": 3.31766720742445,
     "minrank_F_C7": 4,
     "minrank_witness": "block diag of three [[1,1],[1,1]] and [1] over any field; lower bound ceil(H_f(C7))=ceil(7/2)=4"
   }
 },
 "candidates": [
  {
   "id": "T-A1 / T-C1 / T-C2",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("LEDGER.md"), "research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md"],
   "claim": "Clique-fitting (49-support K3) is the closed sub-case: T_clique is sealed at >=4 by prior S30-3C.1; T_cover is GL-equivalent to <4>, so every semiring spectral point gives phi(T_cover)=4 exactly, pinning the prior [3.396,4] interval to 4.",
   "laws_checked": ["fitting/support", "GL-equivalence/direct sum", "monomial border degeneration", "exact subrank F2 certificate"],
   "checks": [
     "Independent check of S30 certificate A=[1,6,3,4],B=[2,6,3,5],C=[2,5,3,4], alpha=(0,4,3,4),beta=(0,-4,-1,-3),gamma=(0,0,-2,-1): all 4 diagonal selected triples are cliques with exponent sum 0; zero non-diagonal clique triples with exponent<=0; so <4> <=_deg T_clique(all-ones) valid (outputs/addendum_audit.out).",
     "Independent check T_cover = sum of four (sum_{v in C} e_v)^{otimes 3} on C={01},{23},{45},{6}: fitting; flattening ranks (4,4,4); direct sum of 4 nonzero simple tensors -> every additive spectral point = 4; also equals rank-4 fitting matrix block diag [[1,1],[1,1]]^3 + [1] over any field.",
     "Exact check of w5 F2 certificate for <4> <= T_clique: A,B,C 4x7 matrices mod 2 map T_clique to unit4 exactly (outputs/verify_w5_Tclique_f2.out); valid only mod 2 (other primes false)."
   ],
   "outcome": "Both calibration/seal statements for T_clique(all-ones) and T_cover are correct. Monomial degeneration is valid for T_clique; exact D4 restriction exists over F2.",
   "verdict": "VALID / PROVED FRAGMENT (with precision erratum below)",
   "proof_gaps": ["S30-3C.1 proves <4> <=_deg for the all-ones closed-neighbourhood clique tensor T_G^{(k)}, not literally for every sparse clique-fitting T: 3 of its 4 selected diagonal tuples (1,2,2),(6,6,5),(4,5,4) are not true diagonal, so a clique-fitting tensor with those allowed entries zero does not get the limiting diagonal from this certificate. OBJECT.md s3.4 wording 'for every clique-fitting T' should be restricted to T_clique (all-ones)/dense tensors satisfying the selected entries, or supported by another argument. w5 independently flags the same triple."],
   "prior_art_note": "Prior S30-3C.1; T_cover exact value 4 supersedes prior numerical interval [3.3960,4]."
  },
  {
   "id": "T-A2 / ADDENDUM",
   "pod": "T",
   "files": [f("ADDENDUM_T_FITTING.md"), f("COMMON_BRIEF.md"), f("OBJECT.md"), f("LEDGER.md"), "research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_proposal.md"],
   "claim": "The live fitting class is the larger sound pattern-fitting class (connected pattern graph T on modes; P3-star 63 support = 49 clique + 14 extra triples (u,u+-1,u-+1)). This supersedes the zero-outside-cliques wording of DIAGNOSIS.md.",
   "laws_checked": ["soundness (diagonal restriction on independent sets of C7^{boxtimes n})", "capacity implication", "strong-product closure", "maximality of support class"],
   "checks": [
     "Soundness proof independently checked: if T^{otimes n}(x_1..x_s)!=0 then for every pattern edge {i,j} and every coordinate r the C7 values are closed-adjacent, hence x_i,x_j are closed-adjacent in the strong product; an independent set forces equality along every edge; connectedness gives x_1=...=x_s. Valid.",
     "Explicit check on a random P3-fitting tensor: for alpha(C7)=3 and alpha(C7^2)=10 maximum independent sets, 24 and 990 non-all-equal triples have zero T^{otimes n} entry; diagonal entries nonzero (outputs/addendum_audit.out).",
     "Sound support families at s=3: all 8 closed-adjacency pattern graphs on 3 modes are realizable in C7. Using Stage-34 Thm T2.1 twin-partition criterion I enumerated all subsets containing K3: 7 are sound, and there are 3 inclusion-maximal families, masks {3,5,7},{3,6,7},{5,6,7}, each with support size 77 = K3 + two P3 patterns. The P3-principal family {K3,P3_0} (63) is NOT maximal among graph-universal sound families."
   ],
   "outcome": "Capacity implication and soundness are valid for pattern-fitting tensors. However the broad class is not the literal class 'zero outside cliques' required by DIAGNOSIS.md; the root should ratify the scope change. The maximality statement is true only for gen1's AND-closed support classes / single connected pattern T, not for graph-universal sound families; larger 77-support sound classes exist and are also covered by Stage-34 seals for slice/partition/quantum functionals, but remain in the unsealed Q~ frontier and are missed by a P3-only search.",
   "verdict": "VALID FRAGMENT (soundness/capacity) + QUALIFIED/OVERCLAIM on maximality + scope deviation requiring root ratification",
   "proof_gaps": ["DIAGNOSIS.md line 23-28 and the w3 assignment literally require zero outside cliques; P3-fitting allows nonzero on the 14 non-clique triples.", "Open frontier is larger than P3-star: 3 maximal 77-support graph-universal sound families."],
   "prior_art_note": "gen1 Thm 3(3) maximality is among entrywise-relation support classes closed under strong products (bitwise AND); Stage-34 Thm T2.1 handles the broader graph-universal sound notion."
  },
  {
   "id": "T-A3 / T-A4 / T-A5",
   "pod": "T",
   "files": [f("OBJECT.md"), f("BLOCKER.md"), f("LEDGER.md")],
   "claim": "(A3) Capacity implication: for a sound C7-fitting T and any monotone multiplicative/submultiplicative H with H(<m>)>=m, |S|<=H(T^{otimes n})<=H(T)^n, hence Theta(C7)<=H(T). (A4) integer-valued monotone multiplicative invariants are >=4 on every sound T. (A5) any winner is a non-integer in (3.2588407547,3.3176672074).",
   "laws_checked": ["M1 restriction monotonicity", "M2 submultiplicativity", "M3 normalization on unit/diagonal tensors", "integrality"],
   "checks": [
     "Read the restriction argument: Lambda_S^{otimes s}(T^{otimes n}) = sum_{x in S} T(x,...,x)^n e_x^{otimes s}; soundness makes it a scaled <|S|>; monotonicity gives |S|<=H(scaled unit) and normalization >= |S|; M2 iterated gives <=H(T)^n. Correct with H in multiplicative/spectral-value units (paper's H=a log phi would read log|S|<=H(T^{otimes n})<=nH(T)).",
     "A4 follows from A3 plus the imported certified corridor Theta(C7)>=3.2588407547461085>3 and integrality. A5 immediate."
   ],
   "outcome": "Correct proved fragments. Note H must be the spectral-value convention; the paper's logarithmic H is additive and needs exponentiation. The phrase 'monotone multiplicative' is stronger than needed (submultiplicative suffices).",
   "verdict": "VALID / PROVED FRAGMENT",
   "proof_gaps": ["Theta(C7)>=3.2588407547461085 is an imported prior-audited record, not re-proved here; the argument only needs Theta(C7)>3, which follows already from alpha(C7^n)^{1/n}->Theta>=alpha(C7)=3 and non-attainment? purely integer-valued H>=3.2588 uses the imported lower bound; exact alpha(C7)=3 alone gives H>=3 and integrality does not exclude H=3, so the imported strict lower bound is needed for the rounding to >=4."],
   "prior_art_note": "Standard; consistent with prior Fact A."
  },
  {
   "id": "T-B1 / T-B2",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("agents/c7-t-w1/outputs/candidates.json"), f("agents/c7-t-w1/outputs/candidates.log"), f("agents/c7-t-w1/outputs/verify_core.log")],
   "claim": "Every nontrivial cut flattening rank R_S(T) of a sound C7-fitting tensor is >=4 (prior Stage-34 Thm T2.3 / integer + Theta>3). The arithmetic-geometry Gaussian cut integral I(T;x)=exp((sqrt(2pi)/2) E_g int log r_T({i:g.x_i>t}) dt), normalized phi_cut=I^{1/Delta}, is restriction-monotone and multiplicative, and equals a weighted geometric mean of cut ranks R_1^{w_1}R_2^{w_2}R_3^{w_3} (w_i>0, sum=1; equilateral w_i=1/3), hence >=4 on every sound T; it cannot beat theta.",
   "laws_checked": ["flattening rank monotonicity/multiplicativity/normalization", "cut integral monotonicity/multiplicativity/normalization", "additivity failure"],
   "checks": [
     "Independent cut-integral evaluations w1: T_cover 4.0, T_clique 7.0, T_star_allones 7.0, T_star_677 6.6494, P4 8.7885; normalization I(D_I(q);x)=Delta(I) log q verified to 1e-11 for I subsets and q=2,3,5,7 (outputs/verify... w1 candidates.json read; matches formula).",
     "Pointwise floor: on a 3-mode placement with distinct points, for t between min and max projections the cut S_t is nonempty proper, so every integrand rank is a nontrivial flattening rank >=4; trivial-cut intervals contribute log1=0; prefactor times expected range is Delta; hence phi_cut>=4.",
     "w1 explicitly demonstrates non-additivity on 0,1,2 line: I_X=1.58496, I_Y=1.58496, I_{X+Y}=4.0 bits (4 > 1.58496+1.58496), as the paper notes."
   ],
   "outcome": "Floor >=4 and normalized cut functional are valid. Two precision points: (1) the cut integral is monotone+multiplicative+normalized but NOT additive, so it is a capacity spectral point, not a semiring spectral point; (2) in OBJECT/ADDENDUM 'weights w_i>0' holds for a non-collinear placement; for collinear points the middle point's flattening rank has weight 0 (only R_first and R_last appear). The >=4 conclusion is unaffected. Paper Thm A.1 (Gaussian cut formula) is proven only for abelian code tensors; for general T the integral is a definition of a monotone multiplicative functional, which is sufficient for the bound.",
   "verdict": "VALID / PROVED FRAGMENT (with precision caveats)",
   "proof_gaps": ["Thm A.1 exactness for general fitting tensors is not proved (only for code tensors); not needed for >=4 but must not be quoted as exact for arbitrary T.", "w_i>0 needs non-collinearity/general position; w_i>=0 always."],
   "prior_art_note": "Prior Stage-34 Thm 34-T2.2/34-T2.3 rank floor; Arithmetic tensor geometry s2 Theorem A.1."
  },
  {
   "id": "T-B3 / T-B4 / T-B9",
   "pod": "T",
   "files": [f("OBJECT.md"), f("LEDGER.md"), f("BLOCKER.md")],
   "claim": "(B3) arithmetic-paper compatible spectral systems are genuine ordinary spectral points but not evaluable below the cut integral; (B4) scored exterior powers give no C7-fitting determinant tensor; (B9) there exists a monotone multiplicative normalized H with H(T)<theta iff Q~(T)<theta, via connectedness of the tensor asymptotic spectrum (Vrana-Zuiddam 2026, external) and the set of values being [Q~(T),R~(T)].",
   "laws_checked": ["spectral-point axioms", "Strassen duality min_phi phi(T)=Q~(T)", "external connectedness theorem"],
   "checks": [
     "B3/B4: read w1 candidates and OBJECT; no explicit value <theta is produced; the only computable geometric object (cut integral) is >=4. Paper Appendix A formula applies to abelian code tensors; no non-diagonal C7-fitting code tensor identified. Treated as dormant/non-evaluable, not refuted.",
     "B9: Q~(T)<=phi(T) for every ordinary spectral point and min_phi phi(T)=Q~(T) is Strassen duality, so ('exists phi with phi(T)<theta') <=> Q~(T)<theta follows from the duality (no connectedness needed for existence, only compactness/attainment or inf definition). The extra claim that the value set is the full interval [Q~(T),R~(T)] uses an external Vrana-Zuiddam 2026 connectedness result that is NOT in-repo verified; treat that part as CONDITIONAL/external. Q~ itself is monotone under degeneration, multiplicative, normalized, so it is a valid capacity spectral point for the RHS."
   ],
   "outcome": "B9 is a valid reformulation of the target; the interval/connectedness sentence is external and unnecessary for the iff. B3/B4 remain unevaluated (no positive result).",
   "verdict": "B9: VALID FRAGMENT (duality part) / CONDITIONAL (interval-connectedness part); B3/B4: DORMANT/UNSUPPORTED as positive routes",
   "proof_gaps": ["External Vrana-Zuiddam 2026 connectedness theorem is not independently checked in this audit.", "No explicit arithmetic-geometry system evaluated below theta."],
   "prior_art_note": "Strassen asymptotic spectrum; external Vrana-Zuiddam 2026 cited by lead."
  },
  {
   "id": "T-B5 / T-B6 / T-B7 / T-D8",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("LEDGER.md"), f("agents/c7-t-w5/outputs/verify_obstruction.json"), "research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md"],
   "claim": "Stage-34 Thm 34-T2.2 applies to every order s>=2 and every graph-universal boxtimes-sound support family (connected or disconnected), every field and blowup: H_f^{Fbar}(G) <= sr_F(T)/b <= sr~_F(T)/b <= rho^theta_F(T)/b; over C H_f^C(G) <= F_theta(T)/b for all theta. On C7 H_f=7/2=3.5 in every field, so F_theta, rho^theta, asymptotic slice rank >=3.5; slice/partition/tensor/flattening ranks >=4. External Mergen collapse preprint is consistent and superseded by the in-repo theorem.",
   "laws_checked": ["prior theorem scope", "numerical entropy lower bounds", "exact T_cover pinning"],
   "checks": [
     "Read S34_2_DISCONNECTED_4TENSOR_W323.md Thm 34-T2.2 exact statement; it indeed covers all graph-universal sound S, all orders, all fields/blowups. C7-fitting (K3) and P3-fitting supports are sound families, so the seal applies to every Pod T tensor.",
     "Consistent numerical entropy lower bounds (w4/w5, floats, diagnostics): T_clique 4.8712226, T_P3_ones 4.4945940, T_cover 3.3960464 (not tight; exact spectral value is 4 because T_cover is GL-equivalent to <4>), T_E12plus 3.4392654. None below theta; T_cover value pinned to 4 by additive spectral points.",
     "Confirm T_cover is direct sum of 4 nonzero simple tensors -> every additive spectral point gives exactly 4; the entropy filter value 3.396 is therefore a lower bound only and not the spectral value."
   ],
   "outcome": "Correct application of prior proved theorem. Entropic lower bounds are numerical (floating SVD) and are not used as proofs of exact values; the exact statement for T_cover is 4. No positive H below theta.",
   "verdict": "VALID / PROVED FRAGMENT (prior theorem application; numerical diagnostics correctly labelled)",
   "proof_gaps": ["F_theta/slice/support values are inherited from Stage-34; not re-proved here.", "Mergen preprint external/unverified; unnecessary given Stage-34."],
   "prior_art_note": "Stage-34 Thm 34-T2.2; gen1 Thm 9 (Beat-1 claim repaired at s=4 by Stage-34 Beat-2; the all-order Beat-2 theorem is the one relied on)."
  },
  {
   "id": "T-C5 / T-D5 / T-D6 (main new structural claim)",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("BLOCKER.md"), f("LEDGER.md"), f("agents/c7-t-w4/scripts/p3_degeneration_matchings.py"), f("agents/c7-t-w4/outputs/p3_degeneration_matchings.json"), f("agents/c7-pod-t/scripts/minimal_hitting.py"), f("agents/c7-pod-t/outputs/minimal_hitting.json"), f("agents/c7-t-w5/outputs/verify_obstruction.json")],
   "claim": "Every P3-fitting 3-tensor with at least 21 nonzero off-diagonal triples (at most 35 zero off-diagonal triples) admits a coordinate-weight monomial degeneration <4> <=_deg T, hence H(T)>=4 for every degeneration-monotone spectral point. Evidence: 8470 feasible monomial 4-matchings D; E_D=D\\diag; minimum hitting set of the 7952 distinct hyperedges E_D has size 36 of 56. Also the simple certificate alpha=(0,-2,-4,-6,2,10,10), beta=gamma=(0,1,2,3,4,4,5) indexed (6,0,1,2,3,4,5) has unique minimisers D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)} and nonnegative exponents on all 63 P3 triples, >=1 off D.",
   "laws_checked": ["completeness of 4-matching enumeration", "tiling of supports by E_D", "exact weights/nonnegativity", "degeneration => H(T)>=4", "hitting-set optimality"],
   "checks": [
     "Independent fresh enumeration of all coordinate-weight unique-minimizer 4-matchings D for the P3 support: 35 choices of 4-centre set A; acyclic strict-preference b/c maps; result 8470 distinct D, histogram of true diagonal triples {0:5278,1:2800,2:378,3:14}; exactly equal to w4's list (no missing/extra). outputs/verify_matching_enum.out.",
     "Independent hypergraph: 7952 distinct nonempty E_D; size histogram {1:14,2:322,3:2338,4:5278}; independent HiGHS MILP minimum hitting set = 36 (status 0). outputs/verify_matching_enum.out and outputs/min_hitting_set.out (36; lead's independent minimal_hitting.json also 36).",
     "Verified the simple weights with the indexing stated in CALIBRATION.md: exponents on the 4 stated minimizers are 0; all 63 P3 triples have exponent >=0 and all other 59 have exponent >=1 (w5 verify_obstruction.json and verify_extra_claims).",
     "Logic check: if T has >=21 nonzero off-diagonal triples O, its zero set Z has size <=35 < 36, so Z cannot hit every E_D; some E_D subset O. Then all 4 triples of D are nonzero in T (D\\diag in O, diagonal entries nonzero by fitting), the weight limit is a diagonal 4-tensor with nonzero entries, rescalable to <4>; hence <4> <=_deg T. Valid over any field.",
     "Caveat on spectral points: the conclusion H(T)>=4 is for ordinary/Strassen spectral points (which are degeneration-monotone) and for Q~ (asymptotic subrank is degeneration-monotone). It is not proved for an arbitrary monotone multiplicative H that lacks degeneration monotonicity; the spec must require the ordinary spectral point class."
   ],
   "outcome": "The main new exact obstruction is correct: any P3-fitting T with <=35 zero off-diagonal entries is sealed at >=4. Completeness of the 8470-list was independently reproduced. No positive H. Caveats: the seal is only for the P3-star centre; for the larger 77-support sound families (or P4) no analogous enumeration is given; and OBJECT.md s3.4 bullet 'for every clique-fitting T' is a wording overclaim (S30-3C.1 is for the all-ones T_clique; sparse clique tensors not covered by that certificate).",
   "verdict": "VALID / COMPUTER-ASSISTED EXACT PROVED FRAGMENT (under the stated coordinate-weight monomial degeneration and ordinary spectral point class)",
   "proof_gaps": ["Enumeration completeness relies on every 4-minimizer coordinate weight factoring as a graph over a 4-subset of centres; checked by reading w4/w5 scripts and independent re-enumeration, not a formal proof.", "No extension to >4-minimizer weighted leading tensors or non-monomial degenerations.", "Applies to P3-star support only, not to the 3 maximal 77-support sound families or P4."],
   "prior_art_note": "Extends S30-3C.1 beyond the all-ones clique tensor to dense P3-fitting tensors; W1-TENSOR-03 P3 border-subrank frontier narrowed to sparse supports."
  },
  {
   "id": "T-D7 / T-C7 (escape locus)",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("BLOCKER.md"), f("LEDGER.md"), f("agents/c7-pod-t/outputs/minimal_hitting.json"), f("agents/c7-pod-t/scripts/minimal_hitting.py")],
   "claim": "Only sparse supports with >=36 zero off-diagonal triples (<=20 nonzero off-diagonal) can escape the monomial <4> seal. Lead constructed a minimal-escape support O of 20 off-diagonal triples + 7 true diagonal triples whose all-ones tensor has flattening ranks (7,7,7) over all tested fields; Q~ unknown; no H below theta certified.",
   "laws_checked": ["hitting set size", "fitting", "flattening ranks", "absence of monomial matching"],
   "checks": [
     "O (20 triples) from lead minimal_hitting.json verified: T=diag+O ones is P3-fitting, nnz 27, flattening ranks = (7,7,7) over Q and primes 2,3,5,7,11,13,17,101,1000003; its complement Z of size 36 was independently checked to hit all 7952 hyperedges (outputs/verify_matching_enum.out; outputs/min_hitting_set.out).",
     "Checked w4 agents/c7-t-w4/outputs/p3_hitting_set.json is STALE/BUGGY: greedy gave Z=all 56 offdiag, O=[], making the claim vacuous; the corrected result is the lead's minimal_hitting.json with min size 36 (also flagged by w5 audit_w4_escapes.log). CALIBRATION/LEDGER use the corrected O, so root docs are fine."
   ],
   "outcome": "Escape locus correct as a statement about coordinate-weight monomial <4> certificates only. It is NOT proved that sparse escape tensors have Q~<theta or Q~<3.5; lower bounds only Q~>=Theta(C7)>=3.25884; upper bounds available (F_theta/slice/support) are provably >=3.5 so useless as <theta upper bounds. Coarse circulant zero-pattern scans are superseded; w1 found P3 examples with one flattening rank 6 (profile 6-7-7) but none with all ranks <7; w4 p3_rank_search found 0 candidates with all modular ranks <7.",
   "verdict": "VALID NARROWING FRAGMENT (negative/escape-locus; no positive bound below theta)",
   "proof_gaps": ["Q~ of sparse escape supports is unknown; no certified lower bound beyond Theta(C7) (or 3) and no certified upper below theta.", "Higher-order P4/P5 patterns not enumerated.", "77-support sound families not covered."],
   "prior_art_note": "W1-TENSOR-03 / Stage-41 sub-partition-rank gap; consistent with prior frontier."
  },
  {
   "id": "T-D3 / S30-certificate-gap",
   "pod": "T",
   "files": [f("ADDENDUM_T_FITTING.md"), f("CALIBRATION.md"), f("LEDGER.md"), f("agents/c7-t-w5/outputs/verify_obstruction.json")],
   "claim": "The prior Stage-30 clique certificate fails on general P3-star-fitting tensors: among the 64 selected triples, the non-diagonal triples with exponent sum <=0 that are P3-star-fitting are exactly ONE: (i,j,l)=(3,3,2), tuple (4,5,3), exponent -1 (non-clique); its D7 orbit gives the 14 extra triples. Also 3 of the 4 diagonal selected tuples (1,2,2),(6,6,5),(4,5,4) are not true diagonal.",
   "laws_checked": ["exact exponent arithmetic", "clique vs P3 support membership", "unique non-clique bad triple"],
   "checks": [
     "Independently enumerated all 64 selected triples: 4 diagonal tuples are cliques with exponent sum 0; zero clique non-diagonal triples have exponent<=0; for fixed centre mode A exactly one P3-allowed non-diagonal triple has exponent<=0: (3,3,2)->(4,5,3) exp -1. Valid (outputs/addendum_audit.out).",
     "Across all three possible P3 centres there are SIX such non-clique triples; the word 'exactly ONE' is correct only with the fixed centre (mode A) used by the certificate. By mode symmetry the certificate fails for each P3 centre.",
     "D7 orbit of (4,5,3) = 14 extra triples (u,u+-1,u-+1): confirmed count 14."
   ],
   "outcome": "Correct and useful falsifier of the prior certificate as a P3 seal. Precision: state 'fixed-centre P3-fitting'; and note the three non-true-diagonal selected tuples also mean the certificate is not valid for all sparse clique/P3 tensors.",
   "verdict": "VALID / PROVED FRAGMENT",
   "proof_gaps": [],
   "prior_art_note": "S30-3C.1 repaired; first explicit failure on P3."
  },
  {
   "id": "T-D4 / no universal monomial degeneration",
   "pod": "T",
   "files": [f("OBJECT.md"), f("CALIBRATION.md"), f("BLOCKER.md"), f("LEDGER.md"), f("agents/c7-pod-t/scripts/find_degen2.py"), f("agents/c7-pod-t/outputs/find_degen2.json"), f("agents/c7-t-w5/outputs/verify_obstruction.json"), f("agents/c7-t-w5/outputs/verify_adapted_certificates.log")],
   "claim": "No coordinate-weight monomial <4> <=_deg certificate valid for ALL P3-fitting tensors exists using only the 7 true diagonal triples: exhaustive 2401/2401 vertex 4-tuples LP infeasible; equivalently no D in the 8470 list has 4 true diagonal triples.",
   "laws_checked": ["analytic obstruction for true diagonal tuples", "exhaustive LP infeasibility", "matching histogram"],
   "checks": [
     "Read w5's analytic argument: T_diag (only true diagonal nonzero) forces any universal 4-term certificate's four leading tuples to be true diagonals (u_i,u_i,u_i), so A=B=C=(u_0..u_3). Alpha(C7)=3 forces an adjacent pair u_i~u_j; the mixed triples (u_i,u_i,u_j),(u_j,u_j,u_i) are P3-allowed and nonzero in T_P3_ones; their exponents are alpha_i+beta_j+gamma_j = alpha_i-alpha_j and alpha_j-alpha_i (using diagonal sums 0), which cannot both be >=1. Repeats similarly impossible (w5 analytic_reason_repeats). Sound.",
     "Matching list histogram: no D with 4 true diagonal triples (max 3; 14 such). Lead's find_degen2.json: found [], lp_feasible_no_int 0, infeasible 2401. Consistent.",
     "w5 adapted_certificates.log: P3 adapted cert valid (min exponents per i [61,1,1,118], 0 violations), K3 adapted cert valid, K3 under P3 invalid as expected."
   ],
   "outcome": "Valid no-go for universal 4-term coordinate-weight monomial <4> certificates. It does NOT rule out non-monomial degenerations, >4-term leading tensors, or degenerations to <k> with k<4/other spectral values.",
   "verdict": "VALID / PROVED FRAGMENT (within the 4-term coordinate-weight diagonal monomial class)",
   "proof_gaps": ["Only the 4-term coordinate-weight class is excluded; no general no-go for all border degenerations on P3."],
   "prior_art_note": "Strengthens T-D4/T-D5; explains why the escape locus is sparse."
  },
  {
   "id": "w4-numerical-rank4 / probe_subrank",
   "pod": "T (w4 / lead)",
   "files": [f("agents/c7-pod-t/scripts/probe_subrank.py"), f("agents/c7-pod-t/outputs/probe_subrank.json"), f("agents/c7-pod-t/scripts/probe_subrank_sparse.py"), f("agents/c7-t-w4/scripts/search_rank4_sym3.py"), f("agents/c7-t-w4/scripts/probe_rank4_sym3.py"), f("agents/c7-t-w4/outputs/rank4_sym3_search.log"), f("agents/c7-t-w4/outputs/_probe_rank4_*.npz"), f("CALIBRATION.md")],
   "claim": "Numerical diagnostics: least-squares D4-restriction residuals for T_cover 5.3e-15 and random clique-fitting dense tensors ~1e-9..7e-8 (inconclusive); symmetric rank<=4 fitting search found 'sols 0'; rank4 probes have nonzero diag only at 2 of 7 vertices (not fitting).",
   "laws_checked": ["numerical-only status", "fitting predicate on saved probes", "exact rank-444 classification over F2"],
   "checks": [
     "T_cover residual 5e-15 corroborated by exact GL-equivalence to <4>. Other ~1e-8 least-squares residuals are NOT certificates: no exact rational A,B,C; least-squares local minima possible; CALIBRATION/LEDGER correctly label them diagnostics/inconclusive.",
     "Saved w4 _probe_rank4_*.npz: K nullities 0 or 1; diagmat rows have nonzero entries at only 2 of 7 vertices (or none), so no fitting symmetric rank<=4 candidate; search log ends 'done best 1.01e-23 sols 0'. Correctly negative/numerical.",
     "Independent F2 symmetric exhaustive reproduction: rank-tuple distribution (4,4,4):7, (5,5,5):126, (6,6,6):1547, (7,7,7):14704; the seven (4,4,4) tensors are EXACTLY the seven cover tensors. outputs/indep_w2_rank_loci.out. w4 p3_rank_search found 0 tensors with all three modular ranks <7."
   ],
   "outcome": "No exact positive claim; numerical diagnostics are honest and correctly scoped. Any use of ~1e-8 residuals as proof of D4 restriction or Q(T)>=4 would be unsupported; currently they are not so used.",
   "verdict": "VALID NEGATIVE / DIAGNOSTIC FRAGMENTS (not proofs)",
   "proof_gaps": ["No certified Q(T)=3 witness and no certified Q(T)>=4 for all fitting tensors."],
   "prior_art_note": "Generic subrank heuristics; w1 found P3 examples with one flattening rank 6 (6-7-7) but no all-mode rank drop; consistent with floor >=4."
  },
  {
   "id": "w1-candidates / envelope / entropy",
   "pod": "T (w1)",
   "files": [f("agents/c7-t-w1/scripts/candidates.py"), f("agents/c7-t-w1/outputs/candidates.json"), f("agents/c7-t-w1/outputs/candidates.log"), f("agents/c7-t-w1/outputs/verify_core.log")],
   "claim": "Candidate functionals from arithmetic geometry: cut integral I (>=4 on sound tensors), directional chain, convex-envelope U (phi_U values 4.96 on T_cover, 8.9 on T_star_677, 9.46 on T_clique), entropy identity filter; profile test shows U is strictly supermultiplicative in the model (M2 fails); entropy increases under restriction X<=Y (monotonicity violated).",
   "laws_checked": ["normalization", "multiplicativity", "restriction monotonicity", "calibration"],
   "checks": [
     "Cut integral values independently consistent with formula; normalization D_I verified by w1 to ~1e-16; C5 calibration no over-kill (phi_cut 5>sqrt5; K2 <2> 2; edgeless m gives m); T_path4_allones phi 8.788.",
     "w1's own profile test reports strict_super True for ((2,2,1),(2,2,2)) and ((3,2,2),(2,2,2)): U(r*s)>U(r)+U(s), so U fails M2/multiplicativity; phi_U >4 anyway, not a winning candidate. Entropy filter is explicitly non-monotone (X=diag(1,3,3)Y is a restriction of Y while H increases 0.8659->1.5850 bits).",
     "Code tensor C={(x,y,x,x+y)}: F_theta(T_C)=2 exactly for all theta (single-mode flattening rank 2 and reduced entropies 1 bit -> LB=UB=2), whereas geometric cut-integral phi is 2.665; shows F_theta is not a geometric system (valid diagnostic; values are floating)."
   ],
   "outcome": "All w1 candidates are negative/diagnostic; no valid H below theta. The 'envelope U' is not a spectral point (M2 fails) and its values exceed theta. Entropy filter is not monotone. Updated CALIBRATION (12:57) records w3's F_{1/3}(T_clique) in [6.999991,7] (essentially 7) and F_theta(T_cover)=4, both above theta.",
   "verdict": "VALID NEGATIVE DIAGNOSTICS / NO POSITIVE CANDIDATE; envelope U NOT a valid spectral point",
   "proof_gaps": ["phi_U / directional chain / entropy values are floating diagnostics; not used as proofs. Geometric-vs-CVZ code calculation uses floating cut integral but exact ranks/entropies support equality 2."],
   "prior_art_note": "Arithmetic tensor geometry s2/A.1; CVZ F_theta; prior entropy-filter diagnostics."
  },
  {
   "id": "w5-subrank-F2 / adapted certs / T_cover pinned",
   "pod": "T (w5)",
   "files": [f("agents/c7-t-w5/outputs/verify_obstruction.json"), f("agents/c7-t-w5/outputs/verify_obstruction.log"), f("agents/c7-t-w5/outputs/adapted_certificates.json"), f("agents/c7-t-w5/outputs/verify_adapted_certificates.log"), f("agents/c7-t-w5/outputs/certificate_supports_audit.json")],
   "claim": "w5 verifies: T_clique exact F2 subrank certificate D4<=T_clique (only mod 2); T_cover pinned to value 4 for every spectral point; CVZ entropy lower bounds; adapted P3/K3 monomial certificates valid; S30 P3 gap; no universal monomial degeneration; T_P3_ones F2 certificate found; alpha(C7^2)=10 witness independent (upper bound from clique cover only 14).",
   "laws_checked": ["exact restriction mod2", "exact GL-equivalence", "monomial certificate validity", "witness independence"],
   "checks": [
     "Independently verified T_clique F2 certificate: R=(A x B x C)T_clique is exactly unit4 mod2 (diag 1, offdiag 0), A,B,C all rank 4 mod2; valid only p=2 (outputs/verify_w5_Tclique_f2.out).",
     "T_cover exact value 4 verified by direct-sum/GL argument. Adapted P3 certificate (diag tuples [2,2,1],[3,4,2],[6,6,0],[4,5,5]) verified independently: all exponents>=1 off diag, 0 on diag, valid for dense P3 tensors; adapted K3 cert similarly valid (outputs/verify_extra_claims.out).",
     "w5's alpha(C7^2) witness has 10 independent points (matches our exact MILP alpha=10); note w5's stated upper bound 14 is from a non-optimal clique cover, not exact 10; their 'ilp_status 0' claim should be read as only witness verification unless their ILP actually proved 10 (not needed)."
   ],
   "outcome": "Exact certificates independently verified (T_clique F2, adapted P3/K3). No positive value below theta. The alpha(C7^2) upper bound of 14 in the JSON is weaker than the known exact 10 and is not an error if read as a cover bound, but the log line 'ilp_status 0' alongside 'upper_bound_from_cover 14' is potentially confusing; our exact MILP gives 10.",
   "verdict": "VALID / EXACT COMPUTER-ASSISTED FRAGMENTS",
   "proof_gaps": ["P3_ones F2 subrank certificate reported in log but matrices not independently re-verified here; dense monomial certificate already seals T_P3_ones at >=4, so immaterial."],
   "prior_art_note": "T_cover pinning supersedes prior [3.396,4]; exact F2 subranks new diagnostic."
  }
 ],
 "errata_in_pod_t_docs": [
   {"file": f("OBJECT.md"), "location": "s1.2 lines 63-64", "quote": "(For `s>=4` the clique pattern has support only on the diagonal, so pattern-fitting is the only non-trivial notion.)", "issue": "False: the closed-neighbourhood K_s clique pattern in triangle-free C7 allows tuples using at most two adjacent vertices; support at order s is 7(2^s-1): 105 at s=4, 217 at s=5, as the Pod's own CALIBRATION support table states. Should be deleted/rewritten."},
   {"file": f("OBJECT.md"), "location": "s3.4 and s1.1", "quote": "Clique tensor: `<4> <=_deg T_clique` (prior S30-3C.1) for every clique-fitting T.", "issue": "Overclaim: S30-3C.1's certificate is for the all-ones T_clique and uses three non-true-diagonal selected tuples (1,2,2),(6,6,5),(4,5,4); a sparse clique-fitting T with those allowed entries zero is not covered by this certificate. State 'T_clique (all-ones)' or restrict to tensors nonzero at those selected entries. w5 itself flags diag_P3_not_true_diag."},
   {"file": f("OBJECT.md"), "location": "s1.2 line 58 and LEDGER T-A2", "quote": "`P3`-star is the unique inclusion-maximal `⊠`-closed 3-mode support family (gen1_proposal.md Thm 3(3))", "issue": "True only for gen1's AND-closed (closed under strong products) support classes / single-connected-pattern classes. Under the Pod's own broader 'sound' notion (independent-set diagonal restriction) there are 3 inclusion-maximal 77-support families (K3 + two P3 patterns); P3-star (63) is not maximal. Should qualify both statements; the unsealed Q~ frontier includes the 77-support families."},
   {"file": f("OBJECT.md"), "location": "s3.1 lines 114-116", "quote": "phi_cut(T;x) = R_1^{w_1} R_2^{w_2} R_3^{w_3} (weights w_i>0, Sum w_i=1; at an equilateral placement w_i=1/3)", "issue": "For collinear placements a middle point is never extreme, so its weight is 0; w_i>0 requires a non-collinear/general-position placement. w_i>=0 and the >=4 bound hold in all placements."},
   {"file": f("OBJECT.md"), "location": "s3.4 (12:57 revision)", "quote": "For every restriction-monotone semiring spectral point \u03c6 that is degeneration-monotone (equivalently lower semicontinuous at the limit ...", "issue": "RESOLVED in the 12:57 revision: the text now states the required lsc/degeneration-monotonicity hypothesis and notes w1's proof that every ordinary spectral point is degeneration-monotone. Residual point: for an arbitrary capacity spectral point satisfying only M1-M3 the monomial argument does not follow; Q~ (asymptotic subrank) is degeneration-monotone, so the live target is covered. No open erratum remains here."},
   {"file": f("CALIBRATION.md"), "location": "s6 / probe_subrank", "quote": "random clique-fitting dense tensors residual ~1e-9..7e-8 (inconclusive, suggests solutions exist over R, i.e. Q(T)>=4 generically). Not used as a claim.", "issue": "Correctly labelled diagnostic; keep strictly out of claims. A residual of 1e-8 is not a proof of exact restriction."},
   {"file": f("agents/c7-t-w4/outputs/p3_hitting_set.json"), "location": "output file", "quote": "{\"Z\": [...56 entries...], \"O\": [], ...}", "issue": "Stale/buggy greedy result; superseded by lead minimal_hitting.json (Z size 36, O size 20). w5 audit_w4_escapes.log also flags it. Root docs use the corrected 36."},
   {"file": f("agents/c7-t-w4/scripts/p3_universal_witness.py"), "location": "module docstring", "quote": "This gives an explicit monomial degeneration of EVERY non-diagonal P3-star-fitting tensor to a tensor GL-equivalent to <4>.", "issue": "Overclaim: for e=(0,0,1) the witness D_e contains no true-diagonal triple, so the sparse P3-fitting tensor T = diag(1)+single entry e degenerates under this certificate only to a rank-1-supported tensor (limit support size 1), not <4>. Valid only for tensors nonzero on all four entries of D_e (e.g. all-ones/dense), as the code's hist {0:47,1:9} shows. outputs/verify_extra_claims.out."},
   {"file": f("agents/c7-t-w5/outputs/verify_obstruction.json"), "location": "alpha_C7sq_certificate", "quote": "\"ilp_status\": 0, \"clique_cover_size\": 14, \"upper_bound_from_cover\": 14", "issue": "The clique cover gives only alpha<=14, not exact 10; independent HiGHS MILP in our audit certifies alpha(C7^2)=10 exact. Not a substantive error if read as a cover bound; avoid quoting 14 as an exact alpha."}
 ],
 "prior_art_notes": {
   "sealed_known_functionals": "Stage-30 Thm S30-3C.1 (clique tensors); Stage-34 Thm 34-T2.2 all-order all-sound-family slice/asymptotic-slice/support/CVZ collapse at H_f(C7)=7/2; Thm 34-T2.3 bipartition flattening rank >= minrank_F(C7)=4; Stage-41 all-s order partition-rank/crossing seals conditional on S34 T2.1/T2.2(1).",
   "open_frontier": "Q~ (asymptotic subrank) / strictly sub-partition-rank border invariant on a sparse escape support; or a new non-additive non-slice-rank spectral point. Nothing here proves or refutes Q~<theta.",
   "external": "Vrana-Zuiddam 2026 connectedness of tensor asymptotic spectrum (B9 interval claim) and Mergen collapse preprint are external/unverified; in-repo Stage-34 supersedes Mergen for the sealed functionals."
 }
}
with open(OUT, "w") as fh:
    json.dump(sub, fh, indent=1)
print("wrote", OUT, "candidates", len(sub["candidates"]), "errata", len(sub["errata_in_pod_t_docs"]))
