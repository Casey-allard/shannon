#!/usr/bin/env python3
"""Build Phase-3 submission.json/md for c7-v-w5 (focused Q_H audit)."""
from __future__ import annotations
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)

META = {
    "agent": "c7-v-w5",
    "role": "Phase-3 independent computational/prior-art audit focused on Q_H and Q_H^2",
    "tree": "tree-6be26c8968d658d3",
    "shared_task": "task-65",
    "campaign_root": "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program",
    "write_scope": "runs/phase3/pod_v_verify/c7-v-w5/ only",
    "target": "Q_H=Cay(Z7^2,S_H) for H=<(1,b,c)>, bc=+-1 mod7 (Pod L phase2/3)",
    "status": "FINAL (14:23 ET): Pod L/Q_H artifacts audited; 21<=alpha(Q_H^2)<=23 proven (upper 23 by my maximal-clique row-fibre ILP; lead reproduced); lead's exact alpha=24 claim REFUTED then RETRACTED at 14:22:47 ET; no exact alpha(Q^2), no strict upper below theta(Q), no complete proof. Lead's new structural_milp_q2 (449747 rows incl conflict edges) only started; w1 long ILS/full ILP pending; no further result at final poll."
}

CALIBRATION = {
    "theta_C7": 3.317667207394096, "theta_Q": 5.216754752740535,
    "theta_Q_exact": "theta(Q)=theta(C7)^3/7=-35+98y-42y^2, y=2cos(pi/7); =5.216754752740535",
    "theta_Q_sq": 27.214530150240957,
    "alpha_Q": 4, "omega_Q": 8, "aut_Q_order": 294,
    "alpha_Q2": "21 <= alpha(Q_H^2) <= 23 (rigorous; lower 21 independently verified, upper 23 from my maximal-clique row-fibre integer LP)",
    "alpha_Gprime": "20 <= alpha(G') <= 22 (G'=non-neighbours of origin in Q^2, 1672 vertices; alpha(Q^2)=1+alpha(G'))",
    "Q_invariants": "49 vertices, 637 edges, 26-regular, connected, spectrum 26^1,10.344814283^2,2.740938811^6,1.801937736^6,0.445041868^6,-0.829084811^2,-1.246979604^6,-1.515729472^2,-2^6,-2.335125604^6,-6.405813207^6; independent 3-sets=1372,4-sets=735",
    "theta_prime": "Pod V w3 SDP: theta'(Q)=theta(Q), theta'(Q^2)=theta(Q)^2; Delsarte LP same; no gap found",
    "finite_rate": "sqrt(21)=4.58257569495584; 1029-word lift into C7^6 rate 3.17738 (w1); both below theta(Q)/C7 checkpoint; finite only",
}

PRIOR_ART = {
    "Q_H_quotient": "PRIOR cycle18 Thm S18.1 (research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift.md:12-30): exhaustive k=1,2 subgroup quotients Q_H=C7^n/H; §1.2 refutes arbitrary-I coset projection upper bounds (only H-invariant sets). 49-vertex theta-tightness specialization is the new Phase-1/2/3 target, not a new Q_H concept.",
    "Q2_alpha": "alpha(Q_H^2) finite target: no prior result found; current [21,23] is new Phase-3 data.",
    "theta_tight_quotient": "Q_H theta-tightness open; conditional: if Theta(Q)=theta(Q) then Theta(C7)=theta; equivalently Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Not a proof.",
    "other_phase3": "umbrella/Bessel defect prior; weighted clique cover prior Stage18LB; theta_w prior Pod L; TRMI/EOH new names (no exact archive hits); Q~ prior W1-TENSOR-03/stage11; F2/rho2 prior Lasserre-2 lineage.",
}

CANDIDATES = [
    {
        "id": "P3-QH-OBJECT", "pod": "Pod L (phase2/3) + my independent build",
        "files": ["runs/phase3/pod_v_verify/c7-v-w5/scripts/qh_phase3.py", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.json"],
        "claim": "Q_H=Cayley(Z7^2,S_H), S_H=pi({-1,0,1}^3 minus 0), H=<(1,b,c)>, bc=+-1 mod7; all eight one GL(2,7) orbit Q=(1,2,3); |S|=26, 637 edges, 26-regular, connected; alpha(Q)=4; theta(Q)=theta^3/7=-35+98y-42y^2=5.216754752740535.",
        "laws_checked": {"construction": "my independent pi(x,y,z)=(y-bx,z-cx); kernel H; all 8 H give |S|=26, edges637, deg26, connected True (BFS); same spectrum; explicit GL(2,7) M found mapping each S_H to S_(1,2,3): (0,2,6,3),(0,2,1,3),(0,1,1,0),(0,1,6,0),(0,1,6,0),(0,1,1,0),(0,2,1,3),(0,2,6,3)",
                     "alpha": "my MILP: alpha(Q)=4 status0; brute independent 3-sets=1372, 4-sets=735; no 5-set (MILP optimum)",
                     "theta": "exact identity from Pod V w3: theta(C7)^3/7=-35+98y-42y^2; my numeric theta(C7)^3/7=5.216754752740535, poly=5.216754752740542 diff7e-15 (roundoff); my CLARABEL SDP=5.216754757053237 (tolerance 4e-9) matches"},
        "exact_checks": ["outputs/qh_phase3.txt: all 8 lines |S|=26 edges637 degrees[26] connected True; spectrum matches Pod L phase2; SPECTRUM values listed", "compare with phase2 Pod L invariants (49,637,26-reg,Aut294,rank11 scheme) matches; quotient concept prior cycle18 S18.1"],
        "outcomes": ["Q_H object/alpha(Q)=4/theta formula independently VERIFIED", "Q_H subgroup quotient concept PRIOR; 49-vertex theta-tightness specialization new target"],
        "verdict": "VALID object/calibration; PRIOR_ART concept (Cycle-18 S18.1); theta(Q)=5.216754752740535 exact",
        "proof_gaps": ["Theta(Q)=theta(Q) OPEN; no all-n code family to theta(Q); no strict upper"],
        "prior_art_note": PRIOR_ART["Q_H_quotient"],
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.json"],
    },
    {
        "id": "P3-QH2-LOWER21", "pod": "Pod L c7-l-w1 phase3 + my verification",
        "files": ["runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json", "runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness21_verify.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness20_verify.txt"],
        "claim": "alpha(Q_H^2)>=21 via w1 ILS C++ G'=20+origin; earlier phase2/w5 20-set; Q^3 product size84 etc.",
        "laws_checked": {"witness21": "I reconstructed allowed list from q2_meta and dec(id)=Q-vertex pair; generated allowed IDs exactly match meta allowed; w1 set_Gprime 20 indices -> allowed points + origin; direct pairwise Q^2 test: 21 distinct points, bad_pairs=0, includes origin; projection sizes 21x21. PASS.",
                     "witness20": "phase3 w1 q2_meta incumbent_set_Q2 and w5 q2_ils.json witness both size20 distinct20 bad0 under same decoding; my own ILS/plateau also found 20 bad0"},
        "exact_checks": ["outputs/podl_witness21_verify.txt: len21 distinct21 bad0; ids [0,1430,99,69,...]; projection sizes 21/21",
            "outputs/podl_witness20_verify.txt: both Pod L 20-sets bad0",
            "w1 verify_q2_21.txt: Q^2 independent True; lifted 1029 in C7^6 rate3.17738; Q^3 product84; these are finite codes, below theta(Q) rate (sqrt21=4.5826<5.2168) and below C7 checkpoint"],
        "outcomes": ["alpha(Q^2)>=21 rigorously verified; alpha(G')>=20; no exact value yet",
                     "my ILS 100k greedy + 1M ILS, plateau 12x40k max20; warm-start plateau from 21-set 4x120k max21; no 22+ found by my searches; w1 long ILS 180s still running at poll"],
        "verdict": "VALID WITNESS / rigorous lower bound 21 verified (finite-level only)",
        "proof_gaps": ["no 22,23,24 witness yet; no all-n family approaching theta(Q); sqrt21=4.5826 far below5.2168"],
        "prior_art_note": "new Phase-3 finite computation; no prior result",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness21_verify.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness20_verify.txt"],
    },
    {
        "id": "P3-QH2-UPPER23", "pod": "c7-v-w5 independent new upper bound",
        "files": ["runs/phase3/pod_v_verify/c7-v-w5/scripts/qh_fibre_ilp.py", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json"],
        "claim": "alpha(Q_H^2)<=23. Row sizes m_x=|{y:(x,y) in I}| satisfy m_x in {0..4} and sum_{x in C}m_x<=4 for EVERY clique C of Q (row fibres over clique C form an independent set of Q). Enumerate all 1379 maximal cliques of Q (49 size8 + 1330 size7, Bron-Kerbosch); integer LP max sum m_x optimal=23. Only size-8 cliques gives 24.",
        "laws_checked": {"validity": "PROVED combinationally: for x,x' in clique C, x=x' -> fibre independent in Q; x!=x' -> x~x' in Q; if y=y' or y~y' then (x,y)~(x',y') in Q^2 (dx in S subset S0; dy=0 or S subset S0), contradiction. Thus union fibres independent in Q, size<=alpha(Q)=4. m_x integer 0..4. Every clique contained in maximal clique; sum over C<=sum over maximal<=4. Sum all m_x=|I|.",
                     "MILP": "HiGHS status0 optimal=23; m vector binary sum23 saved; only size8 cliques status0 optimal=24; all maximal cliques counts 49 size8,1330 size7; independent sets counts alpha=4 verified"},
        "exact_checks": ["outputs/qh_fibre_ilp.txt: maximal cliques1379 {8:49,7:1330}; ILP all maximal status0 optimum23.000; optimal m vector sum23; ILP only 49 size-8 status0 optimum24.000",
            "this implies alpha(Q_H^2)<=23 (alpha(G')<=22); combined with verified lower21 => 21<=alpha(Q^2)<=23"],
        "outcomes": ["NEW rigorous finite upper bound 23, improving Pod L w3's 24 and phase2 theta floor27 by one/four; rules out alpha=24 (and hence Pod L lead's claimed 24-set); finite-level only, no asymptotic consequence yet"],
        "verdict": "VALID FRAGMENT / rigorous integer upper bound alpha(Q^2)<=23; new improvement (no exact alpha yet)",
        "proof_gaps": ["does not prove alpha=20/21; gap [21,23]; no all-n upper bound on Theta(Q) below theta(Q); finite 23 does not cap Theta"],
        "prior_art_note": "new row-fibre maximal-clique integer LP; w3 fibre bound24 was the base; no prior alpha(Q^2) exact result found",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json"],
    },
    {
        "id": "P3-QH2-UPPER24-W3", "pod": "pod_l_lower/c7-l-w3 phase3",
        "files": ["runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json", "runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set_stdout.txt"],
        "claim": "Fibre upper bound alpha(Q^2)<=24 using 294 Aut(Q) images of an 8-clique; improved phase2 [20,27] to [20,24].",
        "laws_checked": {"proof": "VALID as I independently verified (outputs/qh_fiberbound_phase3.txt): Aut(Q) order294 (translations49 x linear stabilizer6); w3 clique C0 size8; 294 group-element images =49 distinct cliques each multiplicity6; every vertex covered48 (sum sizes2352=49*48); for independent I sum over images sum_{x in C}|S_x| <=294*4=1176, LHS=48|I| => |I|<=24.5 => <=24",
                     "scope": "uses only size-8 clique orbit; valid but not tight (my all-max-cliques ILP improves to23)"},
        "exact_checks": ["outputs/qh_fiberbound_phase3.txt: linear stabilizer size6; Aut294; clique size8; distinct images49; multiplicities[6]; coverage48/48; bound floor(4*294/48)=24"],
        "outcomes": ["w3 upper24 VALID; superseded by my 23 upper; their lower20 superseded by w1 21-set"],
        "verdict": "VALID FRAGMENT (rigorous upper 24; superseded by 23)",
        "proof_gaps": ["not tight; no asymptotic bound"],
        "prior_art_note": "new Phase-3 fibre bound; no prior exact alpha",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fiberbound_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fiberbound_phase3.json"],
    },
    {
        "id": "P3-QH2-EXACT24-LEAD", "pod": "pod_l_lower/c7-pod-l phase3 (exact_alpha_q2_milp.py/json)",
        "files": ["runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json", "runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.txt", "runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt", "runs/phase3/pod_l_lower/members/c7-pod-l/scripts/exact_alpha_q2_milp.py"],
        "claim": "Lead claimed exact alpha(Q_H^2)=24 via MILP with 1672 free vertices, 49 cliques size8, 98 row/column constraints, obj23+1=24, status optimal, dual -22, with S list of 24 points.",
        "laws_checked": {"S_independence": "REFUTED: S has 24 distinct points, 24 distinct row supports, but 76 bad pairs in Q^2 under same S0/H=(1,2,3); not an independent set. First bad pair ((0,3,1,0),(3,0,5,5)); also ((0,3,1,0),(3,5,3,3)).",
                     "model": "Their MILP has only 98 constraints = row/column sums over the 49 size-8 cliques (sum<=4); NO Q^2 edge/conflict constraints. Optimum 24 is a relaxation upper bound (consistent with my ILP only-size8=24), NOT exact alpha and S is not a witness. Missing 1330 size-7 maximal-clique inequalities allowed objective24; adding them gives23.",
                     "true status": "alpha(Q^2) is in [21,23], so claimed exact=24 is impossible (my upper23 independently valid). Must RETRACT exact claim and S witness."},
        "exact_checks": ["outputs/qh_fibre_ilp.txt: lead S size24, distinct24, row-support24, bad_pairs=76, first bad pairs shown; S row/col max over 49 size8 cliques =4/4 (so it satisfies the relaxation)", "S is not an independent set, cannot certify lower 24; relaxation upper 24 is valid but weaker than 23"],
        "outcomes": ["LEAD exact_alpha_q2_milp=24 REFUTED: malformed/underconstrained MILP; S has 76 bad pairs; optimal value24 equals relaxation optimum only.",
                     "LEAD RETRACTED at 14:22:47 ET (exact_alpha_q2_milp.RETRACTED.txt + exact_alpha_q2_milp.json now {RETRACTED:true, reason: only row/column fibre inequalities; no pairwise conflict edges; returned 24-set has 76 conflicts; objective24 is fibre relaxation only, rigorous_interval:[21,23]}). Retraction verified; lead reproduced my row-fibre upper23. Do NOT cite exact_alpha_q2_milp as alpha=24/code. Retraction reference says Pod V audit c7-v-w1, but our independent audit qh_fibre_ilp.txt also has the 76 bad pairs; both consistent."],
        "verdict": "REFUTED AS CLAIMED then RETRACTED BY LEAD at 14:22:47 ET (retraction verified; not a result; do not cite)",
        "proof_gaps": ["to get exact alpha need Q^2 conflict constraints plus all clique inequalities; solver timeouts so far; no exact value"],
        "prior_art_note": "n/a; solver/model artifact",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json"],
    },
    {
        "id": "P3-QH2-MILP-FULL", "pod": "c7-v-w5 + Pod L w1 full-conflict ILP",
        "files": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.json", "runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ilp.txt", "runs/phase3/pod_l_lower/members/c7-l-w1/scripts/solve_q2_ilp.py"],
        "claim": "Attempt independent exact alpha(Q^2) via full MILP on G_allowed (1672 binary vars, 444588 edge constraints), time-limited; and Pod L w1 full-conflict ILP 444687 rows (adding 49x2 clique inequalities) time-limited.",
        "laws_checked": {"my_milp": "1672 vars, 444588 rows, HiGHS presolved 85s, status1 time limit at180s; incumbent only G=13 total14 bad0; no exact/upper. outputs/q2_milp_phase3.txt",
                     "w1_full_ilp": "w1 solve_q2_ilp.py builds conflict edges + 49x2 row/col clique constraints; q2_ilp.txt at poll only constraint build line; no completed result yet (180s). Their earlier BnB w1 110s / w4 timeouts found G'=19 only; ILS w1 C++ 60s found G'=20 total21; long ILS180s still running at final poll.",
                     "conclusion": "no exact alpha(Q^2) from MILP/BnB; only rigorous interval21<=alpha<=23. Any future solver claim must provide explicit verified witness plus valid upper certificate."},
        "exact_checks": ["my MILP status1 time limit, fun -13 total14, no dual; outputs/q2_milp_phase3.txt/json", "w1/w4 BnB logs/timeouts; w1 ILS21 witness independently verified; their ILP pending"],
        "outcomes": ["no exact alpha; interval [21,23]; MILP full formulations too hard in time limits so far"],
        "verdict": "INCOMPLETE / NUMERICAL-NEGATIVE (no result beyond interval; exact alpha OPEN)",
        "proof_gaps": ["exact alpha(Q^2) unknown; candidates 21,22,23"],
        "prior_art_note": "n/a",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.txt"],
    },
    {
        "id": "P3-THETA-SCREENS", "pod": "Pod V w3 / Pod L phase2-3 + my theta SDP",
        "files": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w3/outputs/qh_fourier_indep.out", "runs/phase3/pod_v_verify/c7-v-w3/outputs/exact_theta_identity.out"],
        "claim": "theta(Q)=theta(C7)^3/7 exact; Delsarte LP, Schrijver theta' equal theta on Q and all powers; no upper gap; Haemers probes no rank<=5; fractional clique cover 49/8=6.125.",
        "laws_checked": {"thetaQ": "my SDP CLARABEL=5.21675475705 (roundoff) vs exact5.216754752740535; exact identity verified by Pod V w3 mod minimal poly; theta(C7)^3/7 matches",
                     "theta_prime": "Pod V w3 qh_fourier_indep.out: theta standard5.216754752740542, Schrijver5.216754752740534, complement9.392812643580514; Q^2 theta=27.214530150240538; theta'=theta on Q and Q^2; no gap",
                     "haemers": "Pod L phase2: constant-diag ranks F2(42,49),F3(49,30),F5(49,49),F7(49,49); no rank<=5; only symmetric F2 CSP ansatz excluded; fractional Haemers not implemented"},
        "exact_checks": ["outputs/qh_phase3.txt theta formula diff7.1e-15; SDP5.216754757", "Pod V w3 outputs accepted; no strict upper below theta(Q) emerged"],
        "outcomes": ["all standard upper screens equal theta(Q) on Q/powers; no strict upper bound on Theta(Q) below theta(Q); theta-tightness open"],
        "verdict": "VALID CALIBRATION / NEGATIVE SCREEN; theta(Q)=5.216754752740535 exact; no strict bound",
        "proof_gaps": ["Theta(Q)<theta(Q) or =theta(Q) both open; no multiplicative upper below theta(Q); finite alphaQ2 is far below thetaQ^2"],
        "prior_art_note": "theta(Q) quotient relation from Pod L phase1/2; quotient concept prior cycle18; no new strict bound",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w3/outputs/qh_fourier_indep.out", "runs/phase3/pod_v_verify/c7-v-w3/outputs/exact_theta_identity.out"],
    },
    {
        "id": "P3-PRIOR-ART-NOVELTY", "pod": "c7-v-w5 prior-art/novelty scan",
        "files": ["runs/phase3/pod_v_verify/c7-v-w5/scripts/prior_art_phase3.py", "runs/phase3/pod_v_verify/c7-v-w5/outputs/prior_art_phase3.txt"],
        "claim": "Q_H subgroup quotient concept prior cycle18 S18.1; arbitrary-I coset projection refuted; 49-vertex theta-tightness specialization new target; other acronyms prior/new status.",
        "laws_checked": {"n/a": "archive FTS + phase2 knowledge"},
        "exact_checks": ["outputs/prior_art_phase3.txt query Q_H quotient hits cycle18_sift.md:12-30 Thm S18.1 and §1.2; no prior result for alpha(Q_H^2)=21-23 or exact theta-tightness", "umbrella/Bessel prior; weighted clique cover prior; TRMI/EOH no exact hits; Q~ prior W1-TENSOR-03; F2 prior Lasserre2; VBP prior"],
        "outcomes": ["Q_H concept PRIOR; current 49-vertex theta-tightness and alpha(Q^2) interval are new; no novelty overclaim for Q_H concept"],
        "verdict": "PRIOR_ART concept + new finite specialization; novelty plausible for alpha interval",
        "proof_gaps": [],
        "prior_art_note": "See PRIOR_ART dictionary and outputs/prior_art_phase3.txt",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/prior_art_phase3.txt"],
    },
    {
        "id": "P3-ERRATA-CLAIMS", "pod": "Phase3 Pod L docs + carried errata",
        "files": ["runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json", "runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json"],
        "claim": "Check all Phase3 Q_H claims: lead exact24 REFUTED; w3 upper24 valid; w1 lower21 valid; w4 audit [21,24] consistent; carried errata (theta_box prior, G_p n^p open, etc.).",
        "laws_checked": {"lead_exact24": "REFUTED (S 76 bad pairs; only relaxation constraints 98 rows; optimum24 of relaxed LP row/col size8 bound; not exact alpha; must retract)", "w3_upper24": "VALID proof via 294 Aut images coverage48; superseded by23", "w1_lower21": "VALID witness verified; w1 w4 confirm", "finite_asymptotic": "alpha(Q^2)<=23 finite; no all-n upper/lower; cannot promote to Theta(Q); sqrt21=4.5826<5.2168; lift1029^(1/6)=3.177<C7 checkpoint; no complete proof"},
        "exact_checks": ["outputs/qh_fibre_ilp.txt; outputs/qh_fiberbound_phase3.txt; outputs/podl_witness21_verify.txt"],
        "outcomes": ["retract lead exact alpha=24 and its S; cite alpha(Q^2) in [21,23]; do not cite M27 Delsarte timed-out as proof; Pod L w1 q2_milp earlier timed-out no bound; phase2 invalid drafts already retracted"],
        "verdict": "OVERCLAIM/REFUTED (lead exact alpha=24); otherwise valid bounds 21,23; asymptotic still OPEN",
        "proof_gaps": ["exact alpha(Q^2) unknown (21,22,23); Theta(Q) open; no all-n theorem"],
        "prior_art_note": "n/a",
        "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fiberbound_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness21_verify.txt"],
    },
]

SUMMARY = {
    "n_candidates_audited": len(CANDIDATES),
    "complete_proof_exists": False,
    "answer": "NO complete proof, no equality Theta(Q_H)=theta(Q_H), and no strict upper bound Theta(Q_H)<theta(Q_H) exists in audited phase3 Pod L / my results. Q_H theta-tightness remains OPEN; conditional theorem unchanged. New rigorous finite result: 21 <= alpha(Q_H^2) <= 23 (lower 21 witness independently verified; upper 23 is my strengthened maximal-clique row-fibre integer LP). Pod L lead's claimed exact alpha(Q^2)=24 is REFUTED (its 24-set has 76 bad pairs and the MILP has only 98 relaxation clique constraints, no Q^2 edges). No exact alpha(Q^2). No asymptotic code family approaching theta(Q) and no new strict upper bound. All phase3 finite numbers are not Theta(Q) bounds.",
    "QH_object": CALIBRATION["Q_invariants"],
    "theta_Q": "5.216754752740535 = theta(C7)^3/7 = -35+98y-42y^2; theta'=theta on Q and powers; no gap",
    "alpha_Q2_interval": [21, 23],
    "alpha_Gprime_interval": [20, 22],
    "key_findings": [
        "Q_H all 8 lines one GL(2,7) orbit; alpha(Q)=4 exact (735 4-sets,1372 3-sets); theta(Q) formula/SDP match",
        "Pod L w3 fibre bound alpha(Q^2)<=24 VALID: Aut order294, clique C0 size8, 294 images cover every vertex48 times, 48|I|<=294*4 => |I|<=24.5=>24",
        "NEW upper: all maximal cliques of Q = 1379 (49 size8 +1330 size7); row-fibre integer LP sum m_x<=4 per maximal clique, m_x in0..4, max sum=23 => alpha(Q^2)<=23 (only size8 gives24, explaining lead)",
        "Pod L w1 ILS found 21-set (G'=20+origin); independently verified 21 distinct, 0 bad pairs, projections21x21 => alpha(Q^2)>=21; w4 audit confirms 21<=alpha<=24",
        "Pod L lead exact_alpha_q2_milp claims exact24 with S: REFUTED (S has 76 bad pairs; MILP only 98 row/col fibre constraints over 49 size8 cliques, no Q^2 conflict edges; optimum24 is relaxation bound only); lead RETRACTED at 14:22:47 ET and reproduced my upper23; exact_alpha_q2_milp.json now RETRACTED:true",
        "my full MILP (1672 vars,444588 rows) timed out at180s with incumbent total14 only; Pod L w1 full-conflict ILP (444687 rows) still pending; no exact alpha(Q^2)",
        "my searches: 100k greedy +1M ILS max20; plateau 12x40k max20; warm-start plateau from 21-set 4x120k max21; no 22+ found; Pod L w1 long ILS180s pending at poll",
        "theta/theta' screens equal theta(Q); no strict upper; Q_H theta-tightness OPEN; conditional if Theta(Q)=theta(Q) then Theta(C7)=theta unchanged",
        "Q_H quotient concept PRIOR cycle18 Thm S18.1; 49-vertex theta-tightness specialization new; arbitrary-I coset projection refuted",
        "finite rates sqrt21=4.5826, 1029-lift rate3.1774, all below theta(Q)/C7 checkpoint; no all-n family; no complete proof",
    ],
    "errata": ["RETRACT Pod L lead exact_alpha_q2_milp=24 and its S (76 bad pairs; relaxation only)", "w3 upper24 valid but superseded by my23; w1 lower21 valid; update interval [21,23]", "carried theta_box prior art; G_p n^p open; no asymptotic promotion of finite alpha"],
    "receipts": ["runs/phase3/pod_v_verify/c7-v-w5/README.md", "runs/phase3/pod_v_verify/c7-v-w5/submission.json", "runs/phase3/pod_v_verify/c7-v-w5/submission.md", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fiberbound_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness21_verify.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness20_verify.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_search_phase3_seed2.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_plateau_phase3_seed11.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.txt", "runs/phase3/pod_v_verify/c7-v-w5/outputs/prior_art_phase3.txt"],
}
OUT = {"meta": META, "calibration": CALIBRATION, "prior_art": PRIOR_ART, "candidates": CANDIDATES, "summary": SUMMARY}


def main():
    with open(os.path.join(W5, "submission.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    L = ["# c7-v-w5 Phase-3 submission — focused Q_H audit\n", "| Field | Value |", "| :--- | :--- |"]
    for k in ["agent", "role", "tree", "shared_task", "campaign_root", "write_scope", "target", "status"]:
        L.append(f"| {k} | {META[k]} |")
    L += ["", "## Bottom line", "", "**No complete proof / equality / strict bound.** " + SUMMARY["answer"], "",
          "**Rigorous finite interval: 21 ≤ α(Q_H²) ≤ 23** (α(G')∈[20,22]).", "",
          "## Verdict table", "", "| id | pod | verdict |", "| :--- | :--- | :--- |"]
    for c in CANDIDATES:
        L.append(f"| {c['id']} | {c['pod'].replace('|','/')} | {c['verdict'].replace('|','/')} |")
    L.append("")
    for c in CANDIDATES:
        L.append(f"### {c['id']} — {c['verdict']}\n")
        L.append("**Pod:** `" + c["pod"] + "`  ")
        L.append("**Files:** " + "; ".join("`" + f + "`" for f in c["files"]) + "\n")
        L.append("**Claim:** " + c["claim"] + "\n")
        L.append("**Laws/checks:**")
        for k, v in c["laws_checked"].items():
            L.append(f"- `{k}`: {v}")
        L.append("\n**Exact checks:**")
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
    with open(os.path.join(W5, "submission.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote submission.json/md with", len(CANDIDATES), "candidates")


if __name__ == "__main__":
    main()
