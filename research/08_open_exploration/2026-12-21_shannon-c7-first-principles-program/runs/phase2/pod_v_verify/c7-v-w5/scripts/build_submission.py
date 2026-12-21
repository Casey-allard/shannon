#!/usr/bin/env python3
"""Build Phase-2 submission.json/md for c7-v-w5."""
from __future__ import annotations
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)

META = {
    "agent": "c7-v-w5",
    "role": "Phase-2 independent adversarial audit of Pod A (G_p focus, carried Theta_box/box-secant, new objects) + prior-art/novelty",
    "tree": "tree-6be26c8968d658d3",
    "shared_task": "task-63",
    "campaign_root": "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program",
    "write_scope": "runs/phase2/pod_v_verify/c7-v-w5/ only",
    "target": "runs/phase2/pod_a_algebraic/",
    "status": "FINAL: Pod A phase2 content 13:51-13:58 ET audited; root README/OBJECT/LEDGER/BLOCKER/POD_REPORT absent at final poll (only STATUS.md)",
}

CALIBRATION = {
    "theta_C5": "sqrt5=2.23606797749979", "theta_C7": 3.317667207394096,
    "corridor": "3.2588407547461085 <= Theta(C7) <= theta(C7)",
    "alpha": {"C5": 2, "C7": 3, "C7sq": 10, "C7cube": 33, "G27": 6},
    "G_p_intervals_phase2": "outputs/gp_phase2.txt: C5 lower sqrt5 p<1, best upper 2.5*2^p: .02 [2.2361,2.5349], .1 [2.2361,2.6794], .5 [2.2361,3.5355], p=1 exact5; C5^2 [5,(2.5*2^p)^2]: .02 [5,6.4257], .1 [5,7.1794], .5 [5,12.5]; C7 lower max(sqrt10,33^(1/3),3.25884)=3.25884 p<1, upper 3.5*2^p: .02 [3.25884,3.54886], .1 [3.25884,3.75121], .5 [3.25884,4.94975], p=1 exact7; no tested p has explicit C7 value below theta",
    "box_finite": "alpha(C7^2)=10; r_+(C7^2)>=9; 1+r_+>=10>9=Phi_box(C7)^2; sqrt11=3.3166247904<theta gap1.042417e-3 finite n=2 only",
}

PRIOR_ART = {
    "G_p": "no exact archive duplicate found; nearest W25.3 psi_p d=1 (killed), cycle15 Schatten-p fitting, Li quantum O_p (2.5/3.5 numerically closed), fractional Haemers p->0. Novelty plausible, not externally certified.",
    "Theta_box": "PRIOR_ART Stage-27 S3: spectrum_proposals.md:266,270-272,278,280,291-292,309,335-354; ADVERSARIAL_STRESS_TEST.md:110-121; REPAIR_SPECTRUM.md:27,163-165; ROUND2_CONVERGENCE_MEMO.md:39; EXACT_SOLUTION_DICHOTOMY:118; PROGRAM1Q:229; Stage18UB.lean/STAGE18_DOSSIER.md:40-52 same 49x10 witness. Stage27 Thm3.2(1) rank-24 D7xD7 floor refuted by w2 rank-16 symmetric Gram (phase1). Open power law Tier-2.",
    "Q_H": "quotient concept PRIOR: research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift.md Thm S18.1 exhaustive k=1,2 subgroup quotients Q_H=C7^n/H; §1.2 refutes arbitrary-I coset projection upper bounds. Phase-2 Pod L 49-vertex theta-tightness target is new specialization, not Pod A; no Pod A Q_H work.",
    "umbrella_defect": "prior umbrella/Bessel defect & Lovasz umbrella purity literature (asymptotic_dual_attack Track1_UB REPORT; invention-first blackboard sceptic-U); no new Pod A object",
    "weighted_clique_cover": "classical/prior (Stage18LB Lean weighted clique cover/catalyst; weighted theta objects). No new Pod A phase2 object",
    "TRMI_EOH": "no exact archive FTS hits (new Phase-0 Pod E names); Pod E phase2 audits by other V worker",
    "Qtilde": "prior W1-TENSOR-03 / stage11 asymptotic subrank residual; Pod T target, not Pod A",
    "F2_rho2": "prior Lasserre-2 lineage; Pod S target, not Pod A",
    "VBP": "prior external row-dependent substitution record; Pod L target",
}

CANDIDATES = [
    {
        "id": "P2-GP", "pod": "Pod A (carried primary phase-2 target)",
        "files": ["runs/phase2/pod_v_verify/c7-v-w5/scripts/gp_phase2.py", "runs/phase2/pod_v_verify/c7-v-w5/outputs/gp_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/gp_phase2.json"],
        "claim": "G_p(G)=inf_{d,M}||M||_p^p/d, M vv-block I_d, zero nonedges; laws alpha<=G_p (Fan interlacing), strong-product submultiplicative (Kronecker), p>=1=|V|, p->0 H_f; best explicit upper 3.5*2^p; any explicit matrix below theta or rigorous dual >=theta?",
        "laws_checked": {"definition": "LAW_OK", "normalization": "LAW_OK proved: independent S -> I_{|S|d}; sigma_i(M)>=1 for i<=|S|d; sum sigma^p>=|S|d; /d>=|S|; 24 random d-reps each C5/C7 all >=alpha",
                     "submultiplicativity": "LAW_OK proved: Kronecker d-rep x e-rep = de-rep strong product; singular values multiply; tensor identity 1e-8",
                     "endpoints": "p>=1: sum sigma>=nd -> sum sigma^p>=nd -> /d>=n; I attains n (C5 5, C7 7, C5^2 25); p->0 -> H_f 2.5/3.5 calibration",
                     "all_n_closure": "LAW_OK: Theta<=G_p; explicit matrix <theta would prove Theta<theta"},
        "exact_checks": ["outputs/gp_phase2.txt: C7 best explicit upper 3.5*2^p (clique witness d=2, rank7, sigma all2): .005 3.512151, .02 3.548858, .05 3.623427, .1 3.751207, .2 4.020444, .3 4.309005, .5 4.949747, .9 6.531231, .95 6.761554; p=1 exact7; all >theta, limit3.5",
            "C5 best upper 2.5*2^p: .005 2.5024, .02 2.5349, .1 2.6794, .5 3.5355, p=1 exact5; lower sqrt5 p<1 (NOT 5^p by trace); C5^2 [5,(2.5*2^p)^2] tensor; all gates pass",
            "C7 lower p<1: max(sqrt10=3.1623,33^(1/3)=3.2075,Theta lower 3.2588407547461085)=3.2588407547461085; NO dual >=theta; G_p>=H_f=3.5 open",
            "CORRECTION on n^p: phase-1 statement 'n^p invalid' was based on trace bound /d = n^p d^{p-1}; that only invalidates the trace derivation, not the inequality. w4 test_block_np and my random probe find NO violation of stronger candidate sum sigma^p >= d n^p for diag-block-I matrices; J⊗I attains equality d n^p; status OPEN (see P2-NP-INEQUALITY)"],
        "outcomes": ["no explicit matrix below theta in any phase1/2 search; no rigorous dual >=theta; best rigorous explicit upper remains 3.5*2^p",
                     "n^p lower bound status corrected to OPEN-CONJECTURE (not false)"],
        "verdict": "CONDITIONAL (valid laws; live open; no strict value, no closing dual)",
        "proof_gaps": ["prove G_p(C7)>=theta or G_p>=H_f; or exhibit explicit d-rep <theta; dual/trace lower bounds insufficient"],
        "prior_art_note": PRIOR_ART["G_p"],
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/gp_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/gp_phase2.json"],
    },
    {
        "id": "P2-NP-INEQUALITY", "pod": "pod_a_algebraic/c7-a-w4 test_block_np + my check",
        "files": ["runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/test_block_np.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/test_block_np.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/w4_test_block_np_rerun.txt"],
        "claim": "Candidate inequality: for M in C^{nd x nd} with all d x d diagonal blocks I_d (no other constraints), is sum_i sigma_i(M)^p >= d n^p (p<1)? If true for all d-representations then G_p(G)>=|V|^p; for C7 p>=ln(theta)/ln7~0.6165 gives G_p(C7)>=7^p>=theta (closing those p); combined with p->0 H_f=3.5 and maybe continuity would be major.",
        "laws_checked": {"status": "OPEN: neither proved nor refuted", "w4_test": "15 (n,d,p) cases (n=2,3,4; d=2,3; p=.1,.5,.9), 15 L-BFGS starts each: printed violation=False everywhere", "caveat": "w4 optimizer missed the exact equality point J_n⊗I_d (all blocks I_d) which attains sum sigma^p=d n^p; e.g. n=2,d=2,p=.1 w4 best 3.0365 > target 2.1435 while J⊗I gives 2.1435. So the test is inconclusive about the infimum; no violation found", "my_random_probe": "4000 random complex diag-block-I matrices per (n,d,p) for n=2,3,d=2,3,p=.1,.5,.9: no violation; best values equal target d n^p in many cases (attaining J-block equality)"},
        "exact_checks": ["outputs/w4_test_block_np_rerun.txt (read-only rerun of their script): all violation=False; their reported 'best' misses J⊗I equality (see e.g. n=2 d=2 p=.1 3.0365 vs 2.1435)",
            "my inline random probe: best random sum sigma^p equals d n^p at p=.5,.9 for all tested n,d; at p=.1 slightly above target (2.164 vs 2.143 etc); no violation",
            "if inequality true: G_p(C7)>=7^p; ln(theta)/ln7 = 0.61645...; for p>=0.6165 lower 7^p>=theta (3.3177); for p<0.6165 only 7^p<theta so still need p->0/H_f interpolation",
            "related relaxation w4 relaxation_global shows constraints sum=7d, product top3d>=1 alone give one-large pattern value ->3 as d->infinity, i.e. those constraints do NOT imply the d n^p bound; block-diagonal structure is essential"],
        "outcomes": ["n^p lower bound is NOT disproved; prior claim 'invalid' only concerns the trace derivation. It is an OPEN candidate with promising numerical support (no violation in all tested small cases); no proof",
                     "w4 test_block_np implementation incomplete for minima because J⊗I seed absent; still no counterexample"],
        "verdict": "CONDITIONAL / OPEN CONJECTURE (not proved; not refuted); w4 test is inconclusive but negative-search consistent",
        "proof_gaps": ["prove sum sigma_i(M)^p >= d n^p for all block matrices with diagonal blocks I_d (p<=1), OR find explicit counterexample (n>=2,d>=2); special d-representation case may be easier"],
        "prior_art_note": "no archive hit for this block-diagonal-I Schatten inequality found; related to Schatten quasi-norm inequalities; novelty plausible.",
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/w4_test_block_np_rerun.txt", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/test_block_np.txt"],
    },
    {
        "id": "P2-LEAD-SEARCH", "pod": "pod_a_algebraic/lead (Phase 2)",
        "files": ["runs/phase2/pod_a_algebraic/agents/lead/scripts/gp_d2_complex_search.py", "runs/phase2/pod_a_algebraic/agents/lead/outputs/gp_d2_complex_search.json", "runs/phase2/pod_a_algebraic/agents/lead/scripts/gp_rank7_manifold.py", "runs/phase2/pod_a_algebraic/agents/lead/outputs/gp_rank7_manifold.json"],
        "claim": "lead complex d=2 general search (48 starts p=.005...5) reports best 5.87-6.50, below_theta false; rank7 manifold 120 trials reports best_Gp_.05=4.164, pseudodet 128-129.85; claim negative search.",
        "laws_checked": {"reported_best_validity": "BUG: gp_d2_complex_search never evaluates/retains the starting clique witness; it only compares minimized endpoints r.fun. Reported best is WORSE than the feasible clique witness at every p: p=.005 6.498993 vs 3.512151 (+2.987), .01 6.492861 vs 3.524344, .02 6.483567 vs 3.548858, .05 6.504984 vs 3.623427, .1 6.499455 vs 3.751207, .2 6.259134 vs 4.020444, .3 5.999207 vs 4.309005, .5 5.870937 vs 4.949747. Gradient itself matches finite differences (verified separately); the bug is warm-start value omitted + L-BFGS wandering from nonsmooth witness. 'below_theta false' remains true but 'best' is not evidence."},
        "exact_checks": ["outputs/audit_pod_a_phase2.txt section A: all 8 reported bests exceed feasible clique witness by +0.92..+2.99; source check confirms best=1e9 and only r.fun compared; witness_x() in starts but initial value not evaluated",
            "rank7 manifold: best_Gp_.05 reported 4.164029; recomputed from saved svals with threshold sv>1e-9 = 3.623456; recomputed including all 14 numerical svals (7 ~1e-16 zeros contribute ~0.54 at p=.05) = 4.164029. Reporting bug: numerical-zero singular values^0.05 inflated profile by +0.5406. Thresholded 3.623456 is ~clique at p=.05 (3.623427) slightly worse; still >theta (margin .3058)",
            "pseudodet first7 128.0-129.85; all samples rank~7 near N7; no matrices saved (only svals) so cannot independently recompute beyond saved svals"],
        "outcomes": ["both lead phase-2 search reports have metric bugs; no evidence of any point better than clique; no sub-theta value; negative conclusion true but receipts must be fixed"],
        "verdict": "CONDITIONAL / NUMERICAL ONLY; OVERCLAIM if reported 'best' cited as search optimum; bugs require fix (evaluate seed value; threshold singular values)",
        "proof_gaps": ["fix reporting bugs; save candidate matrices/vectors if claiming best values"],
        "prior_art_note": "n/a",
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase2.json"],
    },
    {
        "id": "P2-W4-ROUND2", "pod": "pod_a_algebraic/c7-a-w4 (Phase 2)",
        "files": ["runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_d2.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_dims.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_dims.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_hermitian.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_hermitian.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_rank_targets.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/lower_bound_relaxation.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/lower_bound_relaxation.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/relaxation_global.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/relaxation_global.json"],
        "claim": "w4 phase2: eps-homotopy d=2 search (17 seeds incl witness), d=3..6 search (incl padded clique/witness), Hermitian d=2 search, rank-target sampling; lower-bound relaxation of necessary spectral constraints and global relaxation showing one-large ->3; all no improvement.",
        "laws_checked": {"round2_d2": "correctly initializes best to witness value; improved=False at all p .005-.9; best values equal witness to <=1e-10 (some tiny float difference), e.g. p=.5 4.949747468 vs 4.949747468",
            "round2_dims": "d=3 base direct 4.699-5.2, d=4 padded clique 3.548858..., d=5 base 5.62..., d=6 padded clique 3.548858...; improved=False all; all best >= clique/direct base >theta",
            "hermitian": "best=witness all p, improved False",
            "rank_targets": "AP low-rank targets rank7,11,... have huge sigma and profiles 6.6-16.6 >theta",
            "lower_bound_relaxation": "imposes sum sigma=14 EQUALITY though only nuclear>=14 is necessary; extra restriction raises min; values 5.49,.02;4.93,.1;4.75,.2;4.77,.35;4.71,.5 >theta are NOT rigorous lower bounds on G_p (SLSQP nonconvex, extra equality, numeric); no proof",
            "relaxation_global": "with sum=14/product>=1 (six top) differential evolution finds relaxed values 3.001(.02),3.019(.1),3.079(.2),3.269(.35),3.619(.5): BELOW theta for small p; one-large pattern limit 3 as d->infty. Correctly shows spectral constraints alone insufficient for a uniform lower bound; not a counterexample to G_p (these sigma vectors not shown realizable)."},
        "exact_checks": ["read all JSONs: every improved=False; every best/witness > theta; round2_d2 witness 3.512151/.005 ..6.531231/.9",
            "relaxation_global values below theta; consistent with my earlier observation x=(5,1,1,eps)->3.175 at p=.1; no proof lower bound from spectral constraints",
            "lower_bound_relaxation equality sum=14 is an extra assumption (trace=14, nuclear>=14) invalid as a relaxation of all d-reps"],
        "outcomes": ["all w4 phase2 searches negative (no improvement over clique witness); best remains 3.5*2^p",
                     "relaxation route cannot yield dual >=theta; numerical relaxation values below theta confirm insufficiency",
                     "test_block_np: see P2-NP-INEQUALITY (open; w4 missed J⊗I equality point)"],
        "verdict": "VALID NEGATIVE SEARCH CALIBRATION; relaxation lower-bound claims must be labelled numerical/insufficient (not certified lower bounds)",
        "proof_gaps": ["G_p>=H_f/theta still open; prove or refute block n^p inequality"],
        "prior_art_note": "w4 phase2 is continuation of phase1 G_p; no exact prior duplicate; no subtheta result.",
        "receipts": ["runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_dims.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/lower_bound_relaxation.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/relaxation_global.json"],
    },
    {
        "id": "P2-W5-CERT", "pod": "pod_a_algebraic/c7-a-w5 (Phase 2)",
        "files": ["runs/phase2/pod_a_algebraic/agents/c7-a-w5/scripts/sharp_certifier.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/scripts/search_gp_phase2.py", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/search_gp_phase2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_clique_N7.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/candidate_rational_similarity_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_rational_similarity_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/candidate_integer_rank14_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_integer_rank14_d2.json", "runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/profile_analysis.json"],
        "claim": "w5 exact rational/interval certifier (theta enclosure via Machin/Sturm; rational-rank factorization; eigenvalue isolation); certifies clique witness intervals above theta; certifies rational similarity candidate and integer rank14 candidate above theta; searches negative; toy profile frontier thresholds.",
        "laws_checked": {"certifier": "VALID tool: I ran sharp_certifier __main__ and imported it: theta interval rational width 3.73e-61 enclosing theta to float precision 4.4e-16; clique N7 rational intervals at p=1/200,1/100,1/50,1/20,1/10,1/5,1/2,9/10,19/20 all certified_above_theta True, below False; exact rank7",
            "rational_candidate": "VALID d=2 rational matrix 14x14 structure ok; exact certificates: p=1/200 interval [3.51583760712,3.51583760722] above theta True; p=1/20 [3.6618251116,3.6618251117] above True; rank7; >theta",
            "integer_rank14": "VALID d=2 rational integer matrix structure ok rank14; p=1/200 [7.0055344589,7.0055344654] above theta True",
            "search": "random integer scan 920 samples best_min 3.5165556 > clique; sparse 6.005; D7 symmetric = clique; general_d2_gradient best 6.50-6.87 is WORST than clique 3.5*2^p -> same warm-start/starting-value reporting bug as lead (general d2 6.5007 at p=.005 vs clique 3.51215); similarity family best 3.512748 > clique; no subtheta",
            "profile_frontier": "threshold eps tables for k large sigma~14 and rest eps; at p=.005 one-large eps->0 gives value_at_eps0=0.5066<theta, thresholds ~2.2e-6; this is only a spectral frontier, NOT a feasible matrix; w5 correctly says frontier alone does not exclude theta; no claim of feasibility. Need structural constraints; no bound."},
        "exact_checks": ["outputs/w5_sharp_certifier_selftest.txt; outputs/audit_pod_a_phase2.txt section C: theta width 3.73e-61; clique p=.005 3.512151 interval above; p=.1 3.751207 above; p=.5 4.949747 above; p=.95 6.761554 above",
            "certify_rational_similarity_d2.json: valid structure true, p=1/200 lower 3.515837607119 > theta (theta 3.317667) certified_above True; p=1/20 3.661825 certified_above True; no below",
            "certify_integer_rank14_d2.json: p=1/200 7.005534 certified_above True; rank14",
            "search_gp_phase2.json: random_integer_scan n=920 best 3.5165556; sparse best 6.005; D7 best ~clique; general_d2_gradient 6.50-6.87 (bug); similarity n=300 best_min 3.512748 >3.512151; time 9.56s",
            "hygiene: w5 scripts/__pycache__ created at 13:53:48 and 13:55:12 (cpython pyc) inside Pod A phase2 dir -> violates no-pycache rule; report to lead/Pod A"],
        "outcomes": ["strongest new receipts: exact rational/interval G_p certificates for feasible d=2 matrices, all strictly above theta; no subtheta matrix found",
                     "general_d2_gradient search bug (best worse than feasible witness); should initialize best with witness value and save candidates",
                     "profile frontier exploratory only; no feasible one-large matrix; no lower bound"],
        "verdict": "VALID / PROVED FRAGMENT (exact certifier + certified above-theta rational candidates); searches negative (with one reporting bug); no strict improvement",
        "proof_gaps": ["no subtheta candidate; G_p>=theta/H_f open"],
        "prior_art_note": "w5 certifier new tool for G_p; no exact prior duplicate; exact interval method sound (verified selftest).",
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/w5_sharp_certifier_selftest.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase2.json"],
    },
    {
        "id": "P2-W1-W2-SEARCH", "pod": "pod_a_algebraic/c7-a-w1, c7-a-w2 (Phase 2)",
        "files": ["runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/01_rank7_manifold.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/02_matching_search.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/03_rank_r_and_01_search.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w2/outputs/gp_blockcirculant_explore.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w2/outputs/gp_symmetry_general.log"],
        "claim": "w1: rank7 manifold sampling (120 trials; 61 good rank7 real-eig), rank-r sampling r=8,9,10,12,14, 0/1 simulated annealing search; exhaustive 16640 perfect matchings of C7[K2] (16 cycle types). w2: block-circulant explore d=2,3; Hermitian/reflection/general symmetry search.",
        "laws_checked": {"w1_rank7": "best min-over-p 3.512175022 at p=.005 (clique 3.512151) slightly worse; profile .005 3.512175, .02 3.548955, .1 3.751718, .5 4.953118; 61/120 good real rank7; pseudodet etc; no subtheta; near-clique local min",
            "w1_ranks": "rank8 best 4.0107; rank9 none good; rank10 5.0074; rank12 6.0045; rank14 6.9877; all >theta; 0/1 SA returns N7 (3.548858 at p=.02,3.751207 at p=.1)",
            "w1_matching": "exact enumeration all 16640 perfect matchings in 16 cycle types; best per p equals N7 (2^7 cycle type) exactly: .001 3.50242686, .005 3.51215112, .02 3.54885818, .1 3.75120712, .5 4.94974747, .99 6.95164747; no matching subtheta",
            "w2": "block-circulant d=2 best=witness exactly at p=.02-.8 (ratio1.0); d=3 best 5.025/.02,5.729/.05 (worse); Hermitian d=2=witness; reflection worse 5.62-6.08; d=3 6.24-6.64; general d=2=witness; no subtheta"},
        "exact_checks": ["read logs; all best values > theta; matching search exhaustive over perfect matchings (not all matrices) gives clique for every p",
            "w1 rank-r best values are upper bounds from AP-like sampling; no npy saved? (no matrix files scanned in phase2 yet; only logs/json)"],
        "outcomes": ["all independent structured searches negative; clique witness consistently best; perfect-matching exhaustive within class confirms clique optimal among perfect matchings",
                     "no subtheta value; no lower bound"],
        "verdict": "VALID NEGATIVE SEARCH / CALIBRATION",
        "proof_gaps": ["not all matrices covered; no proof G_p>=theta"],
        "prior_art_note": "independent phase2 confirmations of G_p negative search; no prior duplicate issue",
        "receipts": ["runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/01_rank7_manifold.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/02_matching_search.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/03_rank_r_and_01_search.log", "runs/phase2/pod_a_algebraic/agents/c7-a-w2/outputs/gp_symmetry_general.log"],
    },
    {
        "id": "P2-THETABOX", "pod": "Pod A (carried; Pod A phase2 STATUS: do NOT revisit)",
        "files": ["runs/phase0/pod_a_algebraic/OBJECT.md", "runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/02_lift_C7_4.json", "runs/phase2/pod_v_verify/c7-v-w5/outputs/box_phase2.txt"],
        "claim": "Theta_box/box-secant carried facts: Phi_box=1+r_+, r_+(C5)=r_+(C7)=2, non-submultiplicative 10>9, sqrt11<theta finite n=2 only; r_+(C7^3)<=41, r_+(C7^4)<=146 (root147^.25=3.482>theta), target<=120 unattainable; bar chi(C7^2)=14, bar chi(C7^3)=49. Stage-27 prior art; rank-24 floor refuted by rank-16 symmetric Gram.",
        "laws_checked": {"normalization": "LAW_OK alpha<=1+r_+; Theta_box>=Theta", "multiplicativity": "Phi_box LAW_FAIL; Theta_box capacity closure; power law r_+(C7^{2k})<=11^k-1 OPEN; no phase2 work", "finite_level": "box_phase2 re-verified alpha C7^2=10; r_+>=9; 10>9; sqrt11=3.3166247904<theta gap1.042417e-3 finite only; prior rank10 witness verified; no npy scanned phase2 yet"},
        "exact_checks": ["outputs/box_phase2.txt: all carried explicit values re-verified (alpha, non-submult, witness, sqrt11<theta)"],
        "outcomes": ["unchanged prior art/open; no new power law construction; Pod A STATUS explicitly says do not revisit (correct)"],
        "verdict": "PRIOR_ART restatement + CONDITIONAL open power law; finite-level only; no new phase2 result",
        "proof_gaps": ["r_+(C7^{2k})<=11^k-1 all k unproved; r_+(C7^4)<=120 impossible via block-simplex lift (min rank 128); full rank interval r_+(C7^4) in [107,146]"],
        "prior_art_note": "Stage27 S3 prior art exact lines; Stage27 Thm3.2(1) rank24 REFUTED by w2 rank16; Z7-circulant asymmetric drop 24->14 claim uses 24 floor; note as prior-theorem erratum; open power law remains Tier-2/gated",
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/box_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/box_phase2.json"],
    },
    {
        "id": "P2-PRIOR-ART-NOVELTY", "pod": "Prior-art / novelty scan (Phase-2 acronyms + carried)",
        "files": ["runs/phase2/pod_v_verify/c7-v-w5/scripts/prior_art_phase2.py", "runs/phase2/pod_v_verify/c7-v-w5/outputs/prior_art_phase2.txt"],
        "claim": "Archive FTS for phase2 acronyms: Q_H, umbrella defect, weighted clique cover, theta-tight quotient, G_p, theta_w, TRMI/EOH, F2/rho2, Q~, VBP.",
        "laws_checked": {"n/a": "prior-art scan"},
        "exact_checks": ["Q_H prior cycle18 S18.1 exhaustive k=1,2 subgroup quotients; §1.2 arbitrary-I coset projection refuted; phase2 Pod L 49-vertex theta-tightness is specialization (not Pod A)", "umbrella prior art asymptotic_dual_attack / invention-first blackboard", "weighted clique cover prior Stage18LB Lean", "TRMI/EOH no exact archive hits (new names)", "G_p no exact duplicate; W25.3 psi_p d=1 killed/cycle15/Li O_p/fractional Haemers", "Theta_box Stage27 prior; rank24 floor refuted", "Qtilde prior W1-TENSOR-03/stage11; F2 prior Lasserre-2 lineage; VBP prior external row-dependent record"],
        "outcomes": ["no new Pod A acronym needing novelty claim beyond G_p (no duplicate, plausible); Q_H/umbrella/weighted clique are prior concepts; TRMI/EOH new names"],
        "verdict": "PRIOR_ART / NOVELTY RECORD",
        "proof_gaps": [],
        "prior_art_note": "See prior_art_phase2.txt and PRIOR_ART dictionary in submission.json",
        "receipts": ["runs/phase2/pod_v_verify/c7-v-w5/outputs/prior_art_phase2.txt"],
    },
    {
        "id": "P2-ERRATA", "pod": "Phase0/1 root docs and phase2 hygiene",
        "files": ["runs/phase1/pod_a_algebraic/STATUS.md", "runs/phase2/pod_a_algebraic/STATUS.md"],
        "claim": "Carried wording errata: homomorphism monotonicity direction; integer-obstruction shorthand; W1-D no-go proof gap; W2-A non-translation coherent-config scope; minrank(G27)=7; sign-theta nonpos=1; n^p status; w4 weighted-clique 'equal every p'; Stage27 rank24; w5 pycache; phase2 root docs absent.",
        "laws_checked": {"homomorphism_law": "REFUTED as stated; C5->K3 counterexample; induced-subgraph monotonicity correct", "integer": "use alpha(C7^2)=10>9 or Theta>3.25884 => integer F>=4>theta", "W1D": "proof gap in Lemma 4.3; LP deg<=7 no counterexample", "W2A": "translation Schur rings prior F03-C1; non-translation scope unproved", "minrank_G27": "rank witness I-A=7 => <=7 only; alpha=6 => >=6; equality uncertified", "n^p": "CORRECTED: not invalid; trace derivation insufficient; block inequality sum sigma^p>=d n^p open with numerical support"},
        "exact_checks": ["phase1 README/submission detail; outputs/audit_pod_a_phase2.txt; phase2 Pod A STATUS acknowledges Theta_box prior art and restricts to G_p (correct)",
            "w5 scripts/__pycache__ created inside Pod A phase2 dir at 13:53:48 and 13:55:12 -> hygiene violation (no pycache); report",
            "phase2 Pod A root only STATUS.md; no OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT at final poll"],
        "outcomes": ["errata still unresolved in root docs; phase2 STATUS corrected Theta_box scope; n^p status updated to open; pycache hygiene issue in w5"],
        "verdict": "OVERCLAIM / definitional errors carried; phase2 STATUS correct on Theta_box; hygiene violation (pycache) to fix",
        "proof_gaps": ["fix OBJECT law M, integer shorthand, W1-D, W2-A scope, minrank G27, weighted-clique sentence; remove pycache"],
        "prior_art_note": "n/a",
    },
]

SUMMARY = {
    "n_candidates_audited": len(CANDIDATES),
    "complete_proof_exists": False,
    "answer": "NO complete proof exists in Pod A phase-2/carried material. Pod A phase-2 focus is G_p; all searches/certificates are negative (best explicit upper 3.5*2^p, all >theta; no dual >=theta; G_p>=H_f open). Exact rational/interval certificates confirm clique/rational candidates are above theta. Theta_box remains Stage-27 prior art with open power law (no new phase2 work; Pod A STATUS correctly says do not revisit). All phase2 results are finite calibrations/negative searches/exact finite certificates/numerical-only; none proves Theta(C7)<theta or equality.",
    "G_p_summary": {"explicit_matrix_below_theta": False,
        "best_explicit_C7_upper": "3.5*2^p (clique-partition d=2; 3.512151 at p=.005, 3.548858 .02, 3.751207 .1, 4.020444 .2, 4.949747 .5, 7 p>=1; limit3.5)",
        "dual_lower_bound_ge_theta": "none; only Theta corridor 3.2588407547461085 and max(sqrt10,33^(1/3)); G_p>=H_f=3.5 open",
        "C5_C7_intervals": "C5 [sqrt5,2.5*2^p] p<1 exact5 p>=1; C5^2 [5,(2.5*2^p)^2]; C7 [3.25884,3.5*2^p] p<1 exact7 p>=1; all gates pass",
        "n_p_status": "OPEN: sum sigma^p>=d n^p for diag-block-I matrices not disproved; w4 test_block_np no violation (but misses J⊗I equality); my random probe no violation; if proved G_p>=7^p and p>=ln(theta)/ln7~0.6165 closes those p"},
    "key_phase2_findings": [
        "w4 round2 d2/dims/hermitian/rank-target searches all improved=False; clique witness best; no subtheta",
        "w4 relaxation_global: spectral constraints alone give relaxed min below theta (3.00-3.27 for p<=.35) and one-large limit 3 as d->inf; not a lower-bound proof; lower_bound_relaxation adds invalid equality sum sigma=14",
        "w5 exact certifier validated: theta interval width 3.73e-61; clique intervals above theta at 9 p; rational similarity candidate exact intervals 3.5158376(p=1/200),3.6618251(p=1/20) above theta; integer rank14 candidate p=1/200 7.005534 above theta",
        "w5 general_d2_gradient best 6.50-6.87 worse than feasible clique (reporting bug, warm start value omitted like lead)",
        "w1 rank7 manifold 120 trials best 3.512175 ~clique; perfect-matching exhaustive 16640 best clique at every p; rank8/10/12/14 worse; 0/1 SA returns N7",
        "w2 block-circulant/symmetry: d2=witness; d3 worse; Hermitian/reflection worse; no subtheta",
        "lead complex d2 search reported best 5.87-6.50 ALL worse than feasible clique 3.51-4.95 by +0.92..+2.99 (never retains start value; best init 1e9)",
        "lead rank7 manifold reported best_Gp_.05=4.164 inflated by numerical-zero svals (~1e-16)^.05; thresholded=3.623456 ~clique slightly worse; still >theta",
        "Pod A phase2 root docs absent at final poll (only STATUS.md); STATUS correctly scopes G_p only and acknowledges Theta_box prior art; w5 created __pycache__ inside its scripts dir (13:53:48,13:55:12) violating no-pycache hygiene",
    ],
    "carried_thetabox": "Stage27 prior art exact lines; no new power law; r_+(C7^4)<=146/root3.482>theta; bar chi C7^2=14,C7^3=49; rank24 floor refuted by rank16 symmetric Gram",
    "prior_art_novelty": PRIOR_ART,
    "errata_unresolved": ["homomorphism law direction", "integer obstruction shorthand", "W1-D Lemma 4.3 proof gap", "W2-A scope", "minrank(G27)=7 equality uncertified", "sign-theta nonpos=1", "w4 weighted-clique sentence", "w5 pycache"],
    "receipt_paths": ["runs/phase2/pod_v_verify/c7-v-w5/README.md", "runs/phase2/pod_v_verify/c7-v-w5/submission.json", "runs/phase2/pod_v_verify/c7-v-w5/submission.md", "runs/phase2/pod_v_verify/c7-v-w5/outputs/gp_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/box_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/w5_sharp_certifier_selftest.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/w4_test_block_np_rerun.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/prior_art_phase2.txt", "runs/phase2/pod_v_verify/c7-v-w5/outputs/pod_a_poll.log"],
}

OUT = {"meta": META, "calibration": CALIBRATION, "prior_art": PRIOR_ART, "candidates": CANDIDATES, "summary": SUMMARY}


def main():
    with open(os.path.join(W5, "submission.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    L = ["# c7-v-w5 Phase-2 submission — Pod A adversarial audit + prior-art/novelty\n",
         "| Field | Value |", "| :--- | :--- |"]
    for k in ["agent", "role", "tree", "shared_task", "campaign_root", "write_scope", "target", "status"]:
        L.append(f"| {k} | {META[k]} |")
    L += ["", "## Bottom line", "", "**No complete proof exists.** " + SUMMARY["answer"], "", "## Verdict table", "",
          "| id | pod | verdict |", "| :--- | :--- | :--- |"]
    for c in CANDIDATES:
        L.append(f"| {c['id']} | {c['pod'].replace('|','/')} | {c['verdict'].replace('|','/')} |")
    L.append("")
    for c in CANDIDATES:
        L.append(f"### {c['id']} — {c['verdict']}\n")
        L.append("**Pod:** `" + c["pod"] + "`  ")
        L.append("**Files:** " + "; ".join("`" + f + "`" for f in c["files"]) + "\n")
        L.append("**Claim:** " + c["claim"] + "\n")
        L.append("**Laws checked:**")
        for k, v in c["laws_checked"].items():
            L.append(f"- `{k}`: {v}")
        L.append("\n**Exact checks + outcomes:**")
        for e in c["exact_checks"]:
            L.append(f"- {e}")
        L.append("\n**Outcomes:** " + "; ".join(c["outcomes"]) + "\n")
        L.append("**Verdict:** " + c["verdict"] + "\n")
        L.append("**Proof gaps:** " + "; ".join(c["proof_gaps"]) + "\n")
        L.append("**Prior-art note:** " + c["prior_art_note"] + "\n")
        if c.get("receipts"):
            L.append("**Receipts:** " + "; ".join("`" + r + "`" for r in c["receipts"]) + "\n")
    L.append("## Summary JSON\n")
    L.append("```json")
    L.append(json.dumps(SUMMARY, indent=1))
    L.append("```\n")
    L.append("Full evidence: `README.md` and `outputs/` captured stdout.")
    with open(os.path.join(W5, "submission.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote submission.json/md with", len(CANDIDATES), "candidates")


if __name__ == "__main__":
    main()
