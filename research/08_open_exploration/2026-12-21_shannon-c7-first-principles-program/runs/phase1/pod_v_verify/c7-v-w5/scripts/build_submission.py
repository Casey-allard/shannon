#!/usr/bin/env python3
"""Build Phase-1 submission.json and submission.md for c7-v-w5."""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)

META = {
    "agent": "c7-v-w5",
    "role": "Phase-1 independent adversarial audit of Pod A + prior-art/novelty checks (Pod V, lead c7-pod-v)",
    "tree": "tree-6be26c8968d658d3",
    "shared_task": "task-57",
    "campaign_root": "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program",
    "write_scope": "runs/phase1/pod_v_verify/c7-v-w5/ only",
    "target": "runs/phase1/pod_a_algebraic/",
    "pinned_interpreter": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error (CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1)",
    "status": "FINAL: Pod A phase1 content arrived 13:24-13:39 ET and was audited; root README/OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT still absent at final poll 13:40 ET (only STATUS.md)",
}

CALIBRATION = {
    "corridor": "3.2588407547461085 <= Theta(C7) <= theta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.317667207394096",
    "theta_C5": "sqrt5=2.23606797749979",
    "theta_C7": 3.317667207394096,
    "theta_G27": 9,
    "alpha_C5": 2, "alpha_C7": 3, "alpha_C7sq": 10, "alpha_G27": 6,
    "note": "independent calibration receipts in phase1 outputs: gp_phase1 (G_p), box_phase1 (alpha C7^2=10, rank10 witness, sqrt11<theta); phase0 receipts remain read-only at runs/phase0/pod_v_verify/c7-v-w5/outputs/.",
}

PRIOR_ART = {
    "Theta_box_stage27": {
        "status": "PRIOR_ART restatement (not new)",
        "files_lines": [
            "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md:266 (heading Mechanism 3 ... Asymptotic Multi-Power PSD Sign-Rank Capacity Theta_Box(G))",
            "spectrum_proposals.md:270-272 (Stage18UB.lean explicit 49x10 strict vector coloring of complement C7^2; 980/980 nonedges strictly negative, zero sorry; 10 <= Phi_Box(C7^2) <= 11 < 11.006916 = theta(C7)^2; Phi_Box(C7)=3; Phi_Box(C7^3)<=42<42.875)",
            "spectrum_proposals.md:278 (Thm 3.1 exact identity Phi_Box(G)=1+rank_+^neg(G)>=...>=alpha(G))",
            "spectrum_proposals.md:280 (exact co-homomorphism monotonicity / continuous-torus equivalence)",
            "spectrum_proposals.md:291-292 (rank 24->14->10; factorized-bundle Haemers wall >=3.5; any all-n Theta_Box(C7)<theta needs genuinely non-factorized arrangement)",
            "spectrum_proposals.md:309 (Theta_Box(C7):=liminf_n Phi_Box(C7^{box n})^{1/n})",
            "spectrum_proposals.md:335-348 (proof tree: Main Lemma 3.A all-n non-factorized PSD sign-rank compression; Sub-Lemma 3.2 HARDEST OPEN LEMMA tropical/min-kernel PSD-rank submultiplicativity; Sub-Lemma 3.3 equivariant-cohomology lower bound)",
            "spectrum_proposals.md:352-354 (Weak Spot 1: C5 drift warning; needs non-factorized all-n compression)",
            "round2_adversarial_repair/ADVERSARIAL_STRESS_TEST.md:110-121 (S3 audit; L120: 'Unless a genuinely non-factorized compression beats Thm 3.2(4)'s Haemers wall (B12: >=3.5), Theta_Box(C7) risks drifting to >=3.5>theta_7 (making n=1,2 beats 3 and 11 finite-dimension artifacts!)')",
            "round2_adversarial_repair/REPAIR_SPECTRUM.md:27,163-165 (direct Theta_Box(C7)<theta truthfully downgraded to Tier-2; C5^2=7 drift warning; kill-switches Phi_Box(C7^3)<=36 and Phi_Box(H7^2)<121.15)",
            "round2_adversarial_repair/ROUND2_CONVERGENCE_MEMO.md:39 (S3 status 'CLOSED & GATED (TIER-2)')",
            "round3_blueprint/EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md:118 (D7 S3 kill-switch item)",
            "round3_blueprint/PROGRAM1Q_TRACIAL_AND_PROGRAM3_TENT_HOLEVO.md:229 (strict gating of direct Theta_Box claim)",
            "research/02_discovery_stages/stage18/lean_proto/Stage18UB.lean (same 49x10 rank-10 certificate; dossier research/02_discovery_stages/stage18/STAGE18_DOSSIER.md:40-52: 980/980 complement edges negative, integer-scaled x100 max dot -75<0; c7_pow2_svc_R10_cert)",
        ],
        "conclusion": "Lead's Theta_box definition, rank-10 witness, factorized wall and finite-level-only guard are all prior Stage-27 S3. The concrete target r_+(C7^{2k})<=11^k-1 is repackaging of the same open Main Lemma 3.A/Sub-Lemma 3.2; Stage 27 already downgraded it to Tier-2 (closed & gated). No new construction/theorem in Phase 0/1.",
    },
    "G_p": {
        "status": "no exact archive duplicate found; novelty plausible, not externally certified",
        "nearest_prior": [
            "gen17 Thm W25.3 (research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/gen17_proposal.md:70-75): single-matrix psi_p (=d=1 case), recorded killed in W1_SPEC KT-SPEC-03",
            "cycle15 Schatten-p quasi-norm fitting (research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/cycle15_packing.md)",
            "Li quantum O_p (research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md; values 2.5/3.5 on C5/C7; numerically closed)",
            "fractional Haemers as p->0 limit (cycle21 A21.1 H_f(C_{2m+1})=(2m+1)/2 all fields)",
        ],
    },
    "F_p": "PRIOR_ART duplicate of gen17 W25.3 / W1_SPEC KT-SPEC-03 (killed): Cycle15 0<p<1 values 4.2153-7 > theta; F_p(C7)<=3*2^p+1; p>=1 F_p=n.",
    "H_p": "No exact duplicate found; nearest Li O_p / gen11 PSD-Hermitian Schatten collapse; same closed behaviour (C7 values >theta).",
    "R_PSD": "No exact archive duplicate under this name; FTS hits for 'R_PSD' are unrelated cosine-function names in gen12/gen13. Object closed by integer obstruction.",
    "Q_valuation": "No archive hit for Q-valuation/translate-rank; prior char7_d1 group-ring/circulant study (n=1 exact min 5 vs prior README claim 3), R5 group-algebra autocorrelation; negative barrier (q-2)^d rate 5>theta.",
    "Phi_op_R": "No direct archive hit; Phi_op overkill 10/3>theta recorded prior Stage18 Thm 3B.1; R open.",
    "TRMI_EOH": "No archive FTS hits (new Phase-0 Pod E names). Not Pod A.",
    "Qtilde": "Prior W1-TENSOR-03 / stage11 residual (asymptotic subrank Q~ unsealed); Pod T Phase-1 obligation is pre-existing open object.",
    "VBP_Lstar": "Prior external row-dependent substitution record (research/08_open_exploration/2026-12-18_founding_lab/checks/external_record/README.md, Zenodo 25299873) and Phase-0 Pod L; block-system abstraction prior packaging.",
    "WC5": "Phase-0 program correction PV-CORR-WC5-01: weighted-C5 strict gap is not a proved route to Theta(C7)<theta (Step-19 inequalities put Theta_w on lower-bound side). Carried.",
}

CANDIDATES = [
    {
        "id": "P1-GP",
        "pod": "Pod A (carried live fragment)",
        "files": ["runs/phase1/pod_v_verify/c7-v-w5/scripts/gp_phase1.py",
                  "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.txt",
                  "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.json",
                  "runs/phase1/pod_v_verify/c7-v-w5/scripts/gp_search_phase1.py",
                  "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_search_phase1.txt"],
        "claim": "G_p(G)=inf_{d>=1,M d-representation} ||M||_p^p/d, M_vv=I_d, M_uv=0 on ordered non-edges; alpha<=G_p (Fan interlacing), strong-product submultiplicative (Kronecker), p>=1 gives |V| exactly, p->0+ -> H_f (2.5 C5, 3.5 C7); explicit odd-cycle/clique witnesses; question: any explicit block matrix with sum sigma_i^p/d < theta(C7) or dual lower bound >=theta?",
        "laws_checked": {
            "domain": "LAW_OK: affine feasible set contains I_{nd}; objective coercive for p>0; inf attained",
            "normalization": "LAW_OK PROVED: independent S -> principal block submatrix I_{|S|d}; Fan interlacing sigma_i(M)>=1 for i<=|S|d; sum sigma_i^p>=|S|d; /d>=|S|; verified on 24 random d-reps (d=1,2,3) per C5/C7 all >= alpha",
            "submultiplicativity": "LAW_OK PROVED: Kronecker product of d- and e-representations is de-representation of strong product; singular values multiply; tensor identity verified to 1e-8 for p=.1,.5,1",
            "endpoints": "p>=1: Tr=nd -> sum sigma_i^p>=nd -> /d>=n; I_{nd} attains n (exact for C5 5, C7 7, C5^2 25); p->0+: for fixed M sum sigma^p/d -> rank(M)/d -> fractional minrank inf = H_f(C5)=2.5, H_f(C7)=3.5 (matching liminf not proved here)",
            "all_n_closure": "LAW_OK: Theta(G)<=G_p(G); any explicit feasible M with sum sigma^p/d < theta(C7) would prove Theta(C7)<theta",
        },
        "exact_checks": [
            "outputs/gp_phase1.txt: explicit witness w4 clique partition N_q=sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}: d=2, verified diag I2, nonedges 0, rank q, singular values all exactly 2 => G_p(C_q)<= (q/2) 2^p",
            "C7 best explicit intervals [max(sqrt10,33^(1/3),3.2588407547461085), 3.5*2^p] = [3.25884, upper] for all p<1: .02 [3.25884,3.54886], .05 [3.25884,3.62343], .1 [3.25884,3.75121], .2 [3.25884,4.02044], .25 [3.25884,4.16222], .5 [3.25884,4.94975], .75 [3.25884,5.88627], p=1 exact 7; ALL > theta=3.317667207394096; best tested explicit upper 3.548858 at p=.02; p->0 limit 3.5",
            "C5 explicit intervals [sqrt5, 2.5*2^p] for p<1: .02 [2.23607,2.53490], .1 [2.23607,2.67943], .5 [2.23607,3.53553], p=1 exact 5; C5^2 [5,(2.5*2^p)^2]: .02 [5,6.42571], .1 [5,7.17936], .5 [5,12.5], p=1 exact 25; sanity G_p(C5^2)<=G_p(C5)^2 and tensor identity pass",
            "w2 odd-cycle 2-block matrix gives slightly worse explicit upper (C7 3.5680(.02),3.8538(.1),5.6707(.5)); both witnesses checked feasible",
            "independent analytic-gradient perturbation search seeded at clique (scripts/gp_search_phase1.py, outputs/gp_search_phase1.txt): gradient check 3e-9; 14 starts per (q,p) at p=.05,.1,.2,.5,d=2: no perturbation improves clique value; C7 best 3.6234/3.7512/4.0204/4.9497; C5 2.5882/2.6794/2.8717/3.5355; no sub-theta value",
            "no dual lower bound >=theta found: proved laws give only G_p(C7)>=Theta(C7)>=max(sqrt10,33^(1/3),3.2588407547461085)=3.2588407547461085; G_p>=H_f=3.5 is an open sufficient conjecture (not proved). CORRECTION: the naive n^p term (5^p/7^p) is NOT a valid lower bound on G_p for p<1 because with d-blocks sum sigma>=nd gives sum sigma^p/d >= n^p d^{p-1}, which decreases with d (valid only for F_p d=1); phase-0/early phase-1 entries using it were corrected here (w4 README independently notes 7^p invalid); conclusions (no sub-theta upper bound) unchanged",
        ],
        "outcomes": ["NO explicit d-representation matrix below theta found (any d, any tested p in [.02,2]); no all-p dual >=theta; refined interval table computed; clique witness is strong local minimum",
                     "G_p remains a valid multiplicative family but currently far above theta; p->0 limit H_f=3.5>theta, explicit upper 3.5*2^p"],
        "verdict": "CONDITIONAL (valid laws PROVED FRAGMENT; live open; no strict sub-theta value and no closing dual bound)",
        "proof_gaps": ["exhibit explicit d-rep with sum sigma^p/d < theta(C7), OR prove G_p(C7)>=theta for some/all p; G_p>=H_f=3.5 would close (C7 3.5>theta, C5 2.5>sqrt5); p->0 liminf matching not proved"],
        "prior_art_note": "No exact archive duplicate found (lead's FTS + mine). Nearest: gen17 W25.3 single-matrix psi_p (=d=1, killed), cycle15 Schatten-p quasi-norm fitting, Li quantum O_p (2.5/3.5 numerically closed), fractional Haemers as p->0 limit. Novelty plausible, not externally certified.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.json", "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_search_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_search_phase1.json"],
    },
    {
        "id": "P1-THETABOX",
        "pod": "Pod A (carried live fragment)",
        "files": ["runs/phase1/pod_v_verify/c7-v-w5/scripts/box_phase1.py",
                  "runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.txt",
                  "runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.json"],
        "claim": "Phi_box=1+r_+, r_+(G)=min{rank X: X PSD, X_ii>0, X_ij<0 nonedges}; alpha<=Phi_box; r_+(C5)=r_+(C7)=2; non-submultiplicative 1+r_+(C7^2)>=10>9; Theta_box(G)=liminf_n Phi_box(G^{box n})^{1/n} >= Theta(G); finite n=2 gain sqrt11<theta gap 1.0424e-3; target r_+(C7^{2k})<=11^k-1 (open).",
        "laws_checked": {
            "normalization": "LAW_OK: alpha<=1+r_+ (Perron-Frobenius on I-B, nullity<=1); Theta_box>=Theta termwise",
            "multiplicativity": "Phi_box LAW_FAIL: alpha(C7^2)=10 => r_+(C7^2)>=9 => 1+r_+>=10>9=Phi_box(C7)^2 (explicit exact); Theta_box is capacity-closure (no product law needed)",
            "finite_level": "n=2 rank-10 witness re-verified: 49 vertices, rank 10, lambda_min -2.66e-15, diag 1, max nonedge -0.016348578998606582, all nonedges strictly negative; sqrt11=3.3166247903554 < theta=3.317667207394096, gap 1.042417e-3; finite n=2 ONLY",
            "power_law": "OPEN: r_+(C7^{2k})<=11^k-1 for all k not proved/exhibited; n=3 prior rank-41 gives 42^{1/3}=3.4760>theta; kronecker sign (-)(-)>0 obstruction",
        },
        "exact_checks": [
            "outputs/box_phase1.txt: alpha(C7^2)=10 exact MILP with zero-conflict witness; r_+>=9; 10>9",
            "prior Stage18/Track H witness JSON path witness_c7sq_signrank_r10_verified.json loaded read-only and re-verified against own C7^2 builder",
            "Stage27 dossier STAGE18_DOSSIER.md:40-52 / Stage18UB.lean same 49x10 witness (980/980 complement edges strictly negative, integer-scaled x100 max dot -75<0; c7_pow2_svc_R10_cert)",
        ],
        "outcomes": ["all stated finite facts valid (prior Track H); non-submultiplicativity exact; finite beat confirmed; NO all-n power-law construction, NO stronger certificate; Theta_box value open; no Theta proof"],
        "verdict": "PRIOR_ART restatement of Stage-27 S3 + CONDITIONAL (open power law; finite-level only; no new theorem)",
        "proof_gaps": ["r_+(C7^{2k})<=11^k-1 for all k (or any c<theta along a subsequence) is unproved; Stage27 calls it Main Lemma 3.A / Sub-Lemma 3.2 HARDEST OPEN; factorized wall >=3.5; Stage27 gated it Tier-2 on Phi_box(C7^3)<=36 and Phi_box(H7^2)<121.15"],
        "prior_art_note": "Exact prior art: Stage27 spectrum_proposals.md §3 (L266-L354), ADVERSARIAL_STRESS_TEST.md §1.3 (L110-L121), REPAIR_SPECTRUM.md L27/L163-L165, ROUND2_CONVERGENCE_MEMO.md L39 ('CLOSED & GATED (TIER-2)'), EXACT_SOLUTION_DICHOTOMY L118, PROGRAM1Q L229. Same rank-10 witness; same open power law; Stage27 already identified factorized-bundle Haemers wall >=3.5 and C5 drift warning. Lead Theta_box is a restatement, not new.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.json", "runs/phase1/pod_v_verify/c7-v-w5/outputs/prior_art_phase1.txt"],
    },
    {
        "id": "P1-PODA-PHASE1",
        "pod": "Pod A phase1 directory status",
        "files": ["runs/phase1/pod_a_algebraic/STATUS.md", "runs/phase1/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/"],
        "claim": "Phase-1 Pod A content arrived 13:24-13:39 ET: w4 G_p block-circulant/global/weighted/DE/seeded searches + clique certificate + lower bounds; w2 symmetric PSD sign-rank floors + lower/lift rate + prior-art audit; w1/w5 exact clique cover C7^3=49 + block-simplex lift r_+(C7^4)<=146 + truncation probe; lead heuristic 59-cover, spectral relaxation, d=2 general search. Root README/OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT absent at final poll (only STATUS.md).",
        "laws_checked": {"content": "all listed results audited in P1-W4-SEARCH, P1-W2-SYM, P1-W1-COVER-LIFT, P1-LEAD-GP-RELAX, P1-LEAD-CLAIM-ERRATA; none proves Theta(C7)<theta or G_p<theta"},
        "exact_checks": ["poll log outputs/pod_a_poll.log; independent receipts outputs/audit_pod_a_phase1.txt, sym_bounds_phase1.txt, witness_c74_check.txt, gp_phase1.txt"],
        "outcomes": ["new valid finite results: bar chi(C7^2)=14, bar chi(C7^3)=49, r_+(C7^4)<=146 (Phi<=147 root3.482>theta), symmetric floors 16/74/448; all G_p searches >theta; Stage27 rank-24 claim REFUTED; no new sub-theta object; spectral relaxation numerical only"],
        "verdict": "CONTENT ARRIVED AND AUDITED; no complete proof, no new sub-theta candidate; root synthesis docs not present at final poll",
        "proof_gaps": ["G_p(C7)<theta or >=theta unresolved; Theta_box power law open; root docs to be written by Pod A"],
        "prior_art_note": "Theta_box prior Stage27 S3; rank24 prior claim refuted; G_p no exact duplicate; w2 prior_art_audit confirms prior-art",
    },
    {
        "id": "P1-ERRATA-CARRIED",
        "pod": "Phase-0 Pod A root docs (read-only check; phase1 root docs absent)",
        "files": ["runs/phase0/pod_a_algebraic/OBJECT.md:19 (homomorphism law M still wrong in 13:07 update)", "runs/phase0/pod_a_algebraic/LEDGER.md", "runs/phase0/pod_a_algebraic/POD_REPORT.md", "runs/phase0/pod_a_algebraic/BLOCKER.md"],
        "claim": "Phase-0 root-doc errata to check for fix in Phase 1: (1) OBJECT §0 law (M) homomorphism monotonicity direction; (2) integer-obstruction shorthand 'integer F>=alpha => F(C7)>=4' without alpha(C7^2)=10/Theta>3.25884; (3) W1-D entrywise-polynomial no-go listed as proved despite Lemma 4.3 proof gap; (4) W2-A coherent-configuration Delsarte scope beyond translation Schur rings unproved; (5) minrank(G27)=7 overclaim (rank of witness I-A=7 => <=7 only; alpha=6 => >=6); (6) sign-theta nonpos=1 normalization error.",
        "laws_checked": {"homomorphism_law": "REFUTED: C5->K3 homomorphism gives F(C5)<=F(K3) but alpha(C5)=2>1=alpha(K3); even F=n fails (5<=3). Correct law: induced-subgraph monotonicity H induced in G => F(H)<=F(G)", "integer_obstruction": "README/POD_REPORT shorthand wrong; OBJECT Lemma A correct: F(C7)=3 excluded by F(C7^2)<=F(C7)^2 and alpha(C7^2)=10>9, or by Theta(C7)>=3.25884>3 => integer F(C7)>=4>theta", "W1D": "Lemma 4.3 proof gap (c_i0j0>0 unjustified); LP deg<=7 no counterexample; not proved as written", "W2A": "translation Schur rings covered by prior F03-C1; non-translation coherent configurations excluded there; extension unproved", "minrank_G27": "w5 part_b_verification ranks M=I-A (7 over Q/mod primes) => minrank<=7 only; equality not certified"},
        "exact_checks": ["phase0 receipts: runs/phase0/pod_v_verify/c7-v-w5/submission.json (23 candidates), README §5.17-5.18", "phase1 root docs absent at 13:24; no fix to verify yet"],
        "outcomes": ["errata unresolved in phase-0 root docs; must be fixed before Phase-1 Pod A submission"],
        "verdict": "OVERCLAIM/definitional errors carried from phase0; pending fix; no new phase1 docs to check",
        "proof_gaps": ["fix OBJECT law (M); replace integer shorthand; soften/repair W1-D lemma; restrict W2-A scope; cite minrank(G27)=7 lower bound or write <=7"],
        "prior_art_note": "n/a",
    },
    {
        "id": "P1-PRIOR-ART",
        "pod": "Prior-art / novelty scan (all Phase-1 acronyms)",
        "files": ["runs/phase1/pod_v_verify/c7-v-w5/scripts/prior_art_phase1.py", "runs/phase1/pod_v_verify/c7-v-w5/outputs/prior_art_phase1.txt"],
        "claim": "Archive FTS for Pod A objects and emerging Phase-1 acronyms; nearest prior and novelty status per object.",
        "laws_checked": {"n/a": "prior-art scan"},
        "exact_checks": ["Theta_box: PRIOR_ART Stage27 S3 exact lines/targets/witness recorded above", "G_p: no exact duplicate; nearest W25.3 psi_p/cycle15/Li O_p/fractional Haemers", "F_p: killed W25.3 duplicate", "H_p: no exact duplicate; nearest Li O_p/gen11", "R_PSD: no exact duplicate; FTS name collision with gen12/13 cosine R_PSD", "Q-valuation: no archive hit; nearest char7_d1/R5", "Phi_op/R: no direct hit; 10/3 overkill prior Stage18 Thm 3B.1", "TRMI/EOH: zero archive hits (new names)", "Qtilde: prior W1-TENSOR-03/stage11", "VBP: prior external row-dependent record"],
        "outcomes": ["Theta_box novelty claim must be withdrawn (Stage27 prior); G_p novelty plausible only; TRMI/EOH names new in archive"],
        "verdict": "PRIOR_ART / NOVELTY RECORD",
        "proof_gaps": [],
        "prior_art_note": "See PRIOR_ART dictionary in submission.json and outputs/prior_art_phase1.txt for exact paths/lines.",
    },
    {
        "id": "P1-W4-SEARCH",
        "pod": "pod_a_algebraic/c7-a-w4 (Phase 1)",
        "files": ["runs/phase1/pod_a_algebraic/agents/c7-a-w4/README.md",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_blockcirculant.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_blockcirculant.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_global_scan.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_global_scan.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_weighted_cliques.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_weighted_cliques.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_blockcirculant_d7.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/certify_clique_rep.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/clique_rep_certificate.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_lower_bounds.json"],
        "claim": "Phase-1 G_p search: block-circulant (Z7-Fourier) d=1..5,7; global Monte-Carlo d=2,3; PSD weighted fractional-clique-cover d=2; exact clique-representation certificate N_q^2=2N_q; lower/upper bounds table. Conclusion: no G_p value below theta; best rigorous upper (7/2)2^p; lower Theta corridor 3.25884; G_p>=H_f open.",
        "laws_checked": {"block_circulant": "VERIFIED: full block-circulant M singular values = union of 7 symbol singular values to 8.9e-16 for random d=2,3; d=2 clique seed gives exactly 3.5*2^p to 8.9e-16",
                         "global_scan": "VERIFIED top candidates feasible and profiles reproduced", "weighted_cliques": "optimizer suboptimal; see exact checks", "clique_cert": "VERIFIED exact integer identity etc from certificate"},
        "exact_checks": [
            "outputs/audit_pod_a_phase1.txt section C: block-circulant symbol identity max diff 8.88e-16 (d=2,3); clique seed rank7 sigma all 2, profile=3.5*2^p to 8.88e-16; reported bests: d1 5.0632(p=.05), d2 3.512151(p=.005), d3 5.8150(p=.5), d4 6.0236(p=.5), d5 6.0509(p=.5), all > theta; d7 JSON values 6.011-6.835 > theta",
            "outputs/audit_pod_a_phase1.txt section B: gp_global_scan top candidate d=2 reconstructed from x: diag_dev 0, nonedge_max 0, rank7, profile min 3.512637 at p=.005 (slightly worse than clique 3.512151); d=3 top candidate feasible rank21, min profile 6.885354 at p=.2; both > theta; no sub-theta sample",
            "outputs/audit_pod_a_phase1.txt section D: gp_weighted_cliques PSD clique-cover d=2: clique-partition point is feasible in their polytope and has value 3.5*2^p (3.512151 at p=.005, 3.524344 at .01, 3.548858 at .02, 3.623427 at .05, 3.751207 at .1, 4.949747 at .5). Their reported best at p=.01 =4.020867, .02=4.041878, .05=4.105795, .1=4.257128 are WORSE than that feasible point by +0.48..+0.51: SLSQP missed the clique-partition vertex. Their README claim 'best values equal clique witness at every p' is inaccurate (it also prints '[worse]' in one example). All reported values still > theta; no improvement",
            "outputs/audit_pod_a_phase1.txt: lead heuristic 59-box cover of C7^3 valid (343/343 covered, all boxes cliques, no clique violations)",
            "gp_lower_bounds.json: rigorous lower 3.2588407547461085; rigorous upper clique 3.5*2^p; upper_above_theta true for all p in [.005,.95]; honest labels",
            "clique_rep_certificate.json: N^2=2N, diag blocks I2, nonedges zero, symmetric, trace 2q, exact rank q for q=5,7 (I independently verified N feasible, rank q, sigma all 2 in gp_phase1/explicit_table)",
            "late w4 outputs: diffev_gp d=2 values 7.303/.05, 8.186/.2, 10.417/.5 (worse); gp_seeded_basin: d2 witness unchanged (improved false), d4 witness values 5.274/.02, 5.375/.1, 5.655/.3, 5.975/.5 (worse than d2 clique); lead gp_d2_general_search.json: 61 real d=2 starts per p, best = clique 3.5*2^p exactly at p=.005,.01,.02,.05,.1,.2,.3,.5, below_theta false",
        ],
        "outcomes": ["all Phase-1 w4 G_p searches (block-circulant d<=7, general d=2,3 Monte Carlo/DE, PSD weighted cliques d=2) fail to find any explicit matrix below theta or below clique profile; best rigorous upper remains (7/2)2^p; no new record",
                     "weighted-clique optimizer is unreliable (misses feasible clique point at most p); its outputs cannot be used as infimum evidence beyond being valid upper bounds; all > theta",
                     "exact clique-representation certificate valid; w4 README corrected earlier naive n^p lower-bound error (7^p invalid for G_p)"],
        "verdict": "VALID CALIBRATION / NEGATIVE SEARCH (no strict improvement; no sub-theta matrix); clique certificate VALID FRAGMENT; weighted-clique optimizer suboptimal (not a math refutation)",
        "proof_gaps": ["G_p(C7)>=theta or G_p>=H_f still open; no dual bound >=theta"],
        "prior_art_note": "No exact G_p duplicate; nearest W25.3 psi_p d=1, cycle15, Li O_p, fractional Haemers; block-circulant/PSD-clique searches new but all above theta.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase1.json", "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.txt"],
    },
    {
        "id": "P1-W2-SYM",
        "pod": "pod_a_algebraic/c7-a-w2 (Phase 1)",
        "files": ["runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/symmetric_bounds_c7_4.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w2/outputs/symmetric_bounds_c7_4.log",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/lower_bounds_and_lift_rate.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/prior_art_audit.py"],
        "claim": "Symmetry-structured PSD sign-rank floors for r_+(C7^n) in wreath types: n=2 ->16, n=3->74, n=4->448. Also clique cover numbers q_b=bar chi(C7^b) and block-simplex lift rate rho=lim q_b^{1/b} in [3.5, sqrt14], hence lift gives >=3.5>theta (no sub-theta). Prior-art audit of Theta_box.",
        "laws_checked": {"symmetric_MILP": "VALID exact MILP over nonnegative frequency weights w (PSD circulant), strict negativity on nonbox differences, binary rank support; min rank in the symmetry class", "lower_bounds": "slice lower bound q3>=ceil(7*14/2)=49 valid; fractional q_b>=(7/2)^b; limit rho>=3.5; block-simplex lift inequality Phi_box(G box H)<=bar chi(H) Phi_box(G) gives limsup Phi_box(C7^n)^{1/n}<=inf_b q_b^{1/b}=rho which is >=3.5>theta -> lift cannot yield sub-theta"},
        "exact_checks": ["outputs/sym_bounds_phase1.txt: independent type-kernel MILP n=2: R=15 delta=-0.02644 (infeasible), R=16 delta=+0.029607 feasible, support types {(0,1,1,0):N=8, (0,2,0,0):N=4, (1,1,0,0):N=4}, rank sum 16; explicit 49x49 Gram: diag 1.0000000004, lambda_min -6.1e-15, rank 16, max nonedge -0.02960736 strict, min nonedge -0.434",
            "independent n=3: R=73 delta=-0.01806, R=74 delta=+0.004325 feasible rank sum74; n=4: R=448 delta=+0.000545 feasible rank sum448 (w2 log; my independent n=4 run not completed beyond R=448 feasible; symmetric roots 16^{1/2}=4, 74^{1/3}=4.198, 448^{1/4}=4.6 all >> theta)",
            "IMPORTANT: rank-16 n=2 witness is invariant under D7 wr S2 (f(g) depends only on coordinate absolute differences, the defining wreath-type condition), hence invariant under D7 x D7. It is PSD, diag>0, strictly negative on all nonedges of C7^2, rank16. This REFUTES Stage-27 Thm 3.2(1) (spectrum_proposals.md:287: 'Every D7 x D7-invariant PSD matrix X on C7^2 with X_xy<0 on all non-edges has rank 24'). Minimum over symmetry class is 16 (not 24); 24 is only the rank of the canonical M2, not a floor",
            "w2 lower_bounds log: b=2 cover=14; q1=4, q2=14; rho lower 3.5; lift rate >=3.5>theta; q3 exact 49 (from w1/w5) gives rho<=49^{1/3}=3.659"],
        "outcomes": ["symmetric-class floors valid and huge -> no sub-theta route (indeed symmetric restriction hurts: global r_+(C7^2)<=10 <16)",
                     "Stage27 prior claim of D7xD7-invariant floor 24 REFUTED by explicit rank-16 symmetric Gram; prior '24->14->10' floor narrative corrected",
                     "block-simplex lift rate >=3.5>theta: this factorized lift can never prove Theta_box<theta (consistent Stage27 factorized wall)"],
        "verdict": "VALID FRAGMENT/CALIBRATION + PRIOR-ART CORRECTION (refutes Stage27 rank-24 floor claim); no strict improvement",
        "proof_gaps": ["w2 n=4 sign-flip class output may still be running; not needed for conclusions"],
        "prior_art_note": "Stage27 Thm3.2(1) rank-24 floor now REFUTED by independent rank-16 witness; other Stage27 factorized-wall conclusions unaffected. w2 prior_art_audit.py also concludes Theta_box prior art.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/outputs/sym_bounds_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/sym_bounds_phase1.json"],
    },
    {
        "id": "P1-W1-COVER-LIFT",
        "pod": "pod_a_algebraic/c7-a-w1 and c7-a-w5 (Phase 1)",
        "files": ["runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/01_clique_cover_c7_3.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/01_clique_cover_c7_3.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/02_lift_C7_4.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/02_lift_C7_4.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/03_truncation_probe.py",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w5/outputs/clique_cover_c73.json",
                  "runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/witness_C7_4_rank146.npy"],
        "claim": "Exact clique cover numbers: bar chi(C7^2)=14, bar chi(C7^3)=49 (LP with slice cuts lower 49 + explicit 49-box cover). Block-simplex lift: r_+(C7^4)<=3*49-1=146 via explicit integer strict Gram V (2401x146), so Phi_box(C7^4)<=147, fourth root 3.4820>theta. Naive rank truncation k=107..115 fails strict negativity. Target r_+(C7^4)<=120 not reached.",
        "laws_checked": {"clique_cover": "VALID: slice-counting lower bound each 3D box meets <=2 z-slices and each C7^2 slice needs >=14 cliques -> ceil(7*14/2)=49; explicit 49-box cover verified (w1 and w5 JSON) covers all 343, boxes cliques", "lift": "VALID: V rows = (W(z), S_c) blocks; nonedges strictly negative; rank 146 over Q by modular rank 146 at 3 primes and full column count"},
        "exact_checks": ["independent verification of w5 49-box cover: boxes=49, covered343/343, box sizes8, clique violations0, each box meets at most2 slices in every coordinate",
            "independent verification of w1 witness_C7_4_rank146.npy (outputs/witness_c74_check.txt): shape(2401,146) int32, mod rank 146 at 1e9+7 and 1e9+9; full Gram V V^T: diag min 99993674 max 100009372, 5,570,320 nonedge pairs, max nonedge Gram -1.0 (<0 strict), min -90099952, numeric rank146 smin45.44 -> r_+(C7^4)<=146 valid",
            "Phi_box(C7^4)<=147; fourth root 147^{1/4}=3.482005 > theta=3.317667; beats_theta False",
            "target r_+(C7^4)<=120 is IMPOSSIBLE via this lift: any clique cover has m>=bar chi(C7^3)>=ceil((7/2)^3)=43 (actual 49), formula rank=3m-1 >=128>120; achieved 3*49-1=146",
            "03_truncation_probe: truncating 146-dim lift to k=107,108,110,112,115 gives max nonedge raw positive (+486..+545; normalized ~5e-6) -> strict negativity lost; no rank reduction",
            "04_optimize_truncated.py (k=120): stages beta up to 2e6 keep max_nonedge positive (min 5.72e-6 at stage 3, never <0); script then crashed TypeError log(...,flush=True); opt_V_C7_4_k120.npy saved but NOT strict -> no r_+(C7^4)<=120 witness"],
        "outcomes": ["new exact finite calibration bar chi(C7^2)=14, bar chi(C7^3)=49 (both w1 LP+cover and w5 independent MILP/cover agree)",
                     "new finite upper r_+(C7^4)<=146 (Phi<=147) but fourth root 3.482>theta; NOT a Theta/Theta_box improvement; cannot reach prior target <=120 by fractional lower bound",
                     "lift route rate (q_b^{1/b}) >=3.5>theta (see P1-W2-SYM); factorized wall confirmed"],
        "verdict": "VALID FRAGMENTS / NEGATIVE RESULT: exact finite clique-cover numbers and r_+(C7^4)<=146 confirmed; no sub-theta bound; target<=120 unattainable by this lift",
        "proof_gaps": ["clique cover LP with slice cuts gives lower 49; explicit cover attains; both verified. r_+(C7^4) lower is alpha-1=107, so interval [107,146], root interval [108^{1/4},147^{1/4}]=[3.223,3.482] (not below theta)"],
        "prior_art_note": "Stage18 block-simplex lift V41 gave Phi_box(C7^3)<=42; present n=4 lift is same construction with exact bar chi(C7^3)=49 -> Phi<=147, confirming Stage27/my prediction it cannot reach sqrt11 at n=4. w5 block_simplex_lift_c74.py crashed (rational_simplex assertion) but w1 lift independently verified by me.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/outputs/audit_pod_a_phase1.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/witness_c74_check.txt", "runs/phase1/pod_v_verify/c7-v-w5/outputs/sym_bounds_phase1.txt"],
    },
    {
        "id": "P1-LEAD-GP-RELAX",
        "pod": "pod_a_algebraic/lead (Phase 1)",
        "files": ["runs/phase1/pod_a_algebraic/agents/lead/scripts/gp_spectral_relax.py",
                  "runs/phase1/pod_a_algebraic/agents/lead/outputs/gp_spectral_relax.json",
                  "runs/phase1/pod_a_algebraic/agents/lead/scripts/gp_d2_search.py"],
        "claim": "Abstract singular/eigenvalue relaxation lower bounds for G_p(C7): variables x_i (singular values), constraints sum x=7d (PSD; or >=7d), product top3d>=1, rank>=ceil(3.5d), PSD x in [0,3]; minimize sum x_i^p/d via SLSQP; output psd_lb/general_lb. Also direct real d=2 general optimization script (output gp_d2_general_search.json appears later).",
        "laws_checked": {"relaxation_constraints": "necessary conditions are valid for PSD d-reps: trace=7d, edge block norms<=1 -> lambda_max<=3 Gershgorin; independent set log-majorization product top3d>=1; H_f=3.5 -> rank>=ceil(3.5d). For general: sum x>=7d, product top3d>=1, rank>=ceil(3.5d) valid", "numerics": "SLSQP output NOT a rigorous lower bound: nonconvex constrained minimization, discontinuous rank constraint sum(x>1e-10)-r, many entries 1e9 (failures). The relaxation infimum itself can be below theta: at p=.1, d=1, x=(5,1,1,eps) with sum≈7, product top3=5>=1, rank4 (eps>0) gives sum x^.1≈3.175<theta (limit eps->0, not attained); so relaxation minimum <theta at small p. Their finite psd/general entries are all >3.73 (min general d=5 p=.2 3.7323) but are optimizer-dependent and not proven global; psd/general values cannot be called 'lb' rigorously."},
        "exact_checks": ["outputs/gp_spectral_relax.json: many entries 1e9 (optimizer failures, e.g. psd d1 p=.7, general d1 p=.7); finite PSD min ~4.0, general min ~3.732; all >theta but purely numerical; no witness x saved in JSON",
            "relaxation allows sub-theta infimum at p=.1 as shown by x=(5,1,1,eps), d=1 (constraints sum>=7, prod top3>=1, rank>=4); hence relaxation is too weak to prove G_p>=theta; lead's numeric values overestimate it",
            "gp_d2_search.py: not evaluated/output absent at audit time; direct real d=2 search framework valid but results need independent verification"],
        "outcomes": ["do NOT use gp_spectral_relax values as rigorous lower bounds; they are heuristic solver outputs; relaxation constraints valid but nonconvex + nonsmooth optimization and relaxation itself permissive at small p",
                     "all finite entries >theta is consistent with no sub-theta witness but not a proof"],
        "verdict": "CONDITIONAL/NUMERICAL ONLY; OVERCLAIM if psd_lb/general_lb presented as rigorous lower bounds",
        "proof_gaps": ["global optimization/certification of relaxation; relaxation not strong enough at small p; no saved feasible vectors"],
        "prior_art_note": "n/a; abstract spectral relaxation to G_p, no new proof.",
        "receipts": ["runs/phase1/pod_v_verify/c7-v-w5/README.md §5.20", "runs/phase1/pod_a_algebraic/agents/lead/outputs/gp_spectral_relax.json"],
    },
    {
        "id": "P1-LEAD-CLAIM-ERRATA",
        "pod": "pod_a_algebraic/lead & w4 Phase-1 docs",
        "files": ["runs/phase1/pod_a_algebraic/agents/c7-a-w4/README.md", "runs/phase1/pod_a_algebraic/STATUS.md", "runs/phase1/pod_a_algebraic/agents/lead/README.md (if appears)"],
        "claim": "Check Phase-1 statements for overclaims/typos: w4 README claims weighted-clique best equals clique witness at every p; w4 README corrects 7^p invalid lower bound; STATUS ack Theta_box prior art.",
        "laws_checked": {"w4_weighted_claim": "REFUTED by own output: at p=.01,.02,.05,.1 reported best exceeds feasible clique-partition value by +0.48..+0.51; README's 'equal at every p' inaccurate (it itself prints '[worse]')", "w4_7p_note": "CORRECT: n^p lower bound invalid for G_p p<1; audit phase0/phase1 earlier lower table used it, corrected in our outputs/gp_phase1.txt", "STATUS_prior_art_ack": "CORRECT: Theta_box treated as prior art Stage27; good"},
        "exact_checks": ["outputs/audit_pod_a_phase1.txt section D for exact values", "see corrected outputs/gp_phase1.txt"],
        "outcomes": ["w4 README one false summary sentence (weighted-clique best equals clique at every p) must be corrected; all values still upper bounds >theta",
                     "Self-correction recorded: G_p lower bounds using 5^p/7^p for p<1 are invalid; phase-1 table now uses sqrt5 (C5), max(sqrt10,33^(1/3),3.25884) (C7)"],
        "verdict": "CONDITIONAL / minor OVERCLAIM in w4 README; numerical conclusions unchanged",
        "proof_gaps": ["fix w4 README sentence; replace any n^p lower bound wording"],
        "prior_art_note": "n/a",
    },
]

SUMMARY = {
    "n_candidates_audited": len(CANDIDATES),
    "complete_proof_exists": False,
    "answer": "NO complete proof of Theta(C7)<theta or equality branch exists in the audited Pod A material. Carried live fragments: G_p (CONDITIONAL, valid laws, best explicit upper 3.5*2^p, p->0 3.5, no sub-theta value, no dual >=theta); Theta_box (PRIOR_ART Stage27 restatement + open power law, finite sqrt11<theta beat only, non-submultiplicative). Pod A phase1 directory: empty at final poll; no new phase1 Pod A candidates.",
    "G_p_summary": {
        "explicit_matrix_below_theta": False,
        "dual_lower_bound_ge_theta": "none beyond Theta corridor 3.2588407547461085 / max(sqrt10,33^(1/3)); G_p>=H_f=3.5 open. NOTE: n^p=5^p/7^p lower invalid for p<1 (d-blocks divide by d); corrected.",
        "best_explicit_C7_upper": "3.5*2^p from clique-partition d=2 (3.5489 p=.02, 3.7512 p=.1, 4.0204 p=.2, 4.9497 p=.5, 7 p>=1); limit 3.5",
        "C5": "best upper 2.5*2^p; lower sqrt5 for p<1 (NOT 5^p); p=1 exact 5; C5^2 [5,(2.5*2^p)^2]; all gates pass",
        "valid_p_calibration_range": "all p>0 (laws force G_p(C5)>=sqrt5, G_p(C5^2)>=5); strict-improvement window only 0<p<1",
    },
    "Theta_box_summary": {
        "finite_beat": "sqrt11=3.3166247903554 < theta=3.317667207394096 gap 1.042417e-3; finite n=2 only",
        "non_submultiplicativity": "1+r_+(C7^2)>=10 > 9=Phi_box(C7)^2 (exact: alpha(C7^2)=10, r_+>=9)",
        "power_law": "r_+(C7^{2k})<=11^k-1 all k unproved; no stronger certificate",
        "prior_art": "Stage27 S3 exact restatement; same 49x10 witness; Stage27 Main Lemma 3.A/Sub-Lemma 3.2; downgraded Tier-2; factorized wall >=3.5; kill-switches Phi_box(C7^3)<=36 and Phi_box(H7^2)<121.15",
    },
    "pod_a_phase1_status": "CONTENT ARRIVED 13:24-13:38 ET and was audited: w4 G_p searches/certificate/lower-bounds; w2 symmetric floors (refutes Stage27 rank-24 claim) + lift rate; w1/w5 exact clique cover C7^3=49 + rank-146 r_+(C7^4) lift + truncation probe; lead heuristic cover 59, spectral relaxation (numerical only), d2 search; no root README/OBJECT/LEDGER/BLOCKER/POD_REPORT yet at 13:38 ET",
    "late_phase1_updates": ["w1 04 optimizer for rank120 failed to achieve strict negativity (max_nonedge stayed >=5.7e-6), script crashed on log(flush=) after saving opt_V_C7_4_k120.npy; no rank<=120 witness",
        "lead gp_d2_general_search best equals clique at all p<=.5 (below_theta false); w4 diffev/seeded/d7 all worse or equal",
        "w5 block_simplex_lift_c74 still crashes AssertionError in rational_simplex; w1 lift rank146 independently verified by me",
        "w2 symmetric floors confirmed; symmetric json still being written; n=2,3 independently verified, n=4 feasible at R=448"],
    "phase1_new_findings": [
        "w4: no G_p sub-theta matrix; block-circulant d=1..5,7, global scan d=2,3, PSD weighted cliques all >theta; clique certificate (7/2)2^p exact; weighted-clique optimizer suboptimal (p=.01 4.0209 vs feasible clique 3.5243)",
        "w2: symmetric-class floors 16(n=2),74(n=3),448(n=4) independently verified; rank-16 D7 wr S2 (=D7xD7) invariant explicit PSD strict Gram REFUTES Stage27 Thm3.2(1) rank-24 claim; symmetric floors far above theta; lift rate >=3.5>theta",
        "w1/w5: exact bar chi(C7^2)=14, bar chi(C7^3)=49 (slice LB 49 + explicit 49-cover; verified independently); block-simplex lift r_+(C7^4)<=146 -> Phi<=147, fourth root 3.4820>theta; target <=120 impossible (rank>=3*43-1=128); witness rank-146 independently verified; truncation k=107..115 loses strict negativity",
        "lead: heuristic 59-box cover valid (not optimal; exact49); gp_spectral_relax numerical only, NOT rigorous lower bounds (relaxation infimum can be <theta at p=.1 via x=(5,1,1,eps)); many 1e9 solver failures",
        "correction: n^p (5^p/7^p) lower bound on G_p invalid for p<1 (d-blocks divide by d); earlier phase0/phase1 table entries corrected (w4 README independently notes 7^p invalid)",
    ],
    "prior_art_key_update": "Theta_box NOT new (Stage27 S3 exact restatement; same rank-10 witness/lines cited); NEW prior-art correction: Stage27 Thm3.2(1) rank-24 D7xD7-invariant floor REFUTED by w2/my rank-16 symmetric Gram; G_p no exact archive duplicate (nearest W25.3 psi_p/cycle15/Li O_p/fractional Haemers); TRMI/EOH zero archive hits; Qtilde prior W1-TENSOR-03; VBP prior external row-dependent record",
    "errata_unresolved": ["OBJECT §0 law (M) homomorphism direction wrong; use induced-subgraph monotonicity", "integer-obstruction shorthand", "W1-D Schur-polynomial no-go proof gap", "W2-A non-translation coherent-configuration scope", "minrank(G27)=7 equality uncertified", "sign-theta nonpos=1 normalization"],
    "receipt_paths": [
        "runs/phase1/pod_v_verify/c7-v-w5/README.md",
        "runs/phase1/pod_v_verify/c7-v-w5/submission.json",
        "runs/phase1/pod_v_verify/c7-v-w5/submission.md",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.txt",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_phase1.json",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_search_phase1.txt",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/gp_search_phase1.json",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.txt",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/box_phase1.json",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/prior_art_phase1.txt",
        "runs/phase1/pod_v_verify/c7-v-w5/outputs/pod_a_poll.log",
    ],
}

OUT = {"meta": META, "calibration": CALIBRATION, "prior_art": PRIOR_ART,
       "candidates": CANDIDATES, "summary": SUMMARY}


def md_table(rows, headers):
    out = ["| " + " | ".join(headers) + " |", "| " + " | ".join([":---"] * len(headers)) + " |"]
    for r in rows:
        out.append("| " + " | ".join(str(r.get(h, "")).replace("\n", " ").replace("|", "/") for h in headers) + " |")
    return "\n".join(out)


def main():
    with open(os.path.join(W5, "submission.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    L = []
    L.append("# c7-v-w5 Phase-1 submission — Pod A adversarial audit + prior-art/novelty\n")
    L.append("| Field | Value |")
    L.append("| :--- | :--- |")
    for k in ["agent", "role", "tree", "shared_task", "campaign_root", "write_scope", "target", "status"]:
        L.append(f"| {k} | {META[k]} |")
    L.append("")
    L.append("## Bottom line\n")
    L.append("**No complete proof exists.** " + SUMMARY["answer"] + "\n")
    L.append("## Verdict table\n")
    rows = [{"id": c["id"], "pod": c["pod"], "verdict": c["verdict"], "prior/status": c["prior_art_note"][:130]} for c in CANDIDATES]
    L.append(md_table(rows, ["id", "pod", "verdict", "prior/status"]))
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
    L.append("## Prior-art key update (exact lines)\n")
    tp = PRIOR_ART["Theta_box_stage27"]
    L.append("### Theta_box = PRIOR_ART (Stage-27 S3)\n")
    for fl in tp["files_lines"]:
        L.append("- `" + fl + "`")
    L.append("\nConclusion: " + tp["conclusion"] + "\n")
    L.append("### G_p novelty\n")
    L.append("- Status: " + PRIOR_ART["G_p"]["status"])
    for n in PRIOR_ART["G_p"]["nearest_prior"]:
        L.append("  - " + n)
    L.append("")
    L.append("## Summary JSON\n")
    L.append("```json")
    L.append(json.dumps(SUMMARY, indent=1))
    L.append("```\n")
    L.append("Full evidence: `README.md` and `outputs/` (captured stdout of every checker).")
    with open(os.path.join(W5, "submission.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote submission.json/md with", len(CANDIDATES), "candidates")


if __name__ == "__main__":
    main()
