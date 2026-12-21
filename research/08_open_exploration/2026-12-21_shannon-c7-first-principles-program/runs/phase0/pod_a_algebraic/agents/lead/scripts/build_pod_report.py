import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
POD = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

report = {
    "pod": "pod_a_algebraic",
    "pod_id": "c7-pod-a",
    "campaign": "2026-12-21_shannon-c7-first-principles-program",
    "round": "phase0",
    "tree": "tree-6be26c8968d658d3",
    "tasks": "solve-pod-a",
    "shared_team_task": "task-50",
    "headcount": 6,
    "lead": "c7-pod-a",
    "roster_file": "ROSTER.json",
    "roster_verified": True,
    "status": "phase0_complete_no_all_n_sub_theta_invariant_found",
    "corridor": {
        "lower_certified": 3.2588407547461085,
        "theta_C7": 3.3176672073940954,
        "theta_C7_formula": "7*cos(pi/7)/(1+cos(pi/7))",
        "theta_C5": 2.23606797749979,
        "theta_G27": 9.0,
    },
    "headline": {
        "all_n_sub_theta_bound_found": False,
        "all_n_lower_construction_found": False,
        "strongest_rigorous_finite_level_datum": "Phi_Box(C7^2) <= 11 with alpha(C7^2)=10, hence sqrt(11)=3.3166247903554 < theta(C7)=3.3176672073940954 (gap 1.042417038696e-3); finite-level only, NOT a Theta bound.",
        "main_obstruction": "Box-secant rank r_+ is NOT submultiplicative: r_+(C7)=2 but r_+(C7^2)>=9, i.e. 1+r_+(C7^2)>=10>3^2; the Kronecker product gives positive inner products on pairs that are non-edges in both coordinates.",
        "meta_integrality_obstruction": "Any integer-valued F>=alpha has F(C7)>=4>theta(C7) (alpha(C7)=3) and F(C5)>=3>sqrt(5), so the strict branch requires a fractional/irrational nonconic invariant.",
        "collapse_findings": [
            "association-scheme/Delsarte LP >= theta'(C7^n) >= theta(C7)^n (proved; LP_disc(n)=theta^n numerically n=1..8)",
            "semisimple-algebra inner-rank >= H_f^C(C7)=7/2 > theta (proved)",
            "Q-valuation translate rank = (q-2)^d (proved all d and all rational weights): C7 5^d, C5 3^d",
            "fractional clique cover = C7 3.5, C5 2.5, G27 9",
            "Schatten-p fitting F_p -> minrank 4 and fractional G_p -> H_f 7/2; numerical F_p(C7)>=5.57 for p>=0.1; all above theta",
            "sign-restricted theta (X_ij>=0 on non-edges) equals theta on C5,C7,G27 to 1e-9; X_ij<=0 collapses to 1",
            "integer PSD minrank R_PSD: C5=3, C7=4 (numerical), both >theta"
        ],
        "new_finite_level_objects": [
            "box-secant capacity Theta_box(G)=liminf_n (1+r_+(G^boxtimes n))^(1/n): proved >=Theta(G); target <=sqrt(11)<theta; open power law r_+(C7^boxtimes 2k)<=11^k-1",
            "cyclotomic totally-positive algebraic-integer Fourier profile relaxation K_n: K_1=3, K_2=10 (M=11,12 MILP-infeasible; floating-point caveat); full-support lemma hat 1_I(y)=0 => 7||I| proved",
            "Schatten-p families F_p, G_p, H_p: normalization/monotonicity/submultiplicativity proved; values above theta",
            "fractional clique cover collapse F_p distributional version -> theta_f; hard-core partition function refuted (C5^2 lambda^2 coefficient 200>35)"
        ],
    },
    "lead_object": {
        "name": "Box-secant rank / box-secant capacity",
        "definitions": {
            "r_plus": "min{rank X : X PSD, X_ii>0, X_ij<0 for every non-edge ij, i!=j}",
            "Phi_box": "1 + r_+",
            "Theta_box": "liminf_{n->inf} (1 + r_+(G^{boxtimes n}))^{1/n}",
        },
        "laws": {
            "normalization": "alpha(G) <= 1 + r_+(G) (proved via PSD negative-off-diagonal nullity <=1 / Perron-Frobenius)",
            "monotonicity": "induced-subgraph monotone (proved)",
            "submultiplicativity": "FALSE for Phi_box: r_+(C7)=2, r_+(C7^2)>=9; 1+r_+(C7^2)>=10>9. Theta_box is defined as a capacity closure and satisfies Theta_box>=Theta (proved); its own multiplicativity/power law is open.",
        },
        "calibration": {
            "C5": {"r_plus": 2, "Phi_box": 3},
            "C7": {"r_plus": 2, "Phi_box": 3},
            "C5^2": {"alpha": 5, "r_plus_lower": 4, "r_plus_upper": 6, "Phi_box_upper": 7},
            "C7^2": {"alpha": 10, "r_plus_lower": 9, "r_plus_upper": 10, "Phi_box_lower": 10, "Phi_box_upper": 11, "root_upper": 3.3166247903554, "theta": 3.3176672073940954, "finite_beat": True},
            "C7^3": {"alpha": 33, "r_plus_lower": 32, "r_plus_upper": 41, "Phi_box_upper": 42, "root_upper": 3.4759, "note": "alpha=33 exact via w5; rank-41 witness prior Track H / w1"},
            "G27": {"alpha": 6, "theta": 9.0, "haemers_minrank": 7, "r_plus_not_computed": True},
        },
        "blocker": "MSL: there exist c<theta(C7) and infinitely many n with 1+r_+(C7^{boxtimes n})<=c^n; sharp target c=sqrt(11).",
    },
    "members": [
        {
            "agent": "c7-pod-a", "role": "lead", "dir": "agents/lead/",
            "verdict": "Box-secant rank calibrated exactly and obstructed; asymptotic Theta_box open; sign-theta and R_PSD collapsed/integer; no all-n sub-theta bound.",
            "key_artifacts": ["README.md", "submission.json", "scripts/lead_calibration.py", "scripts/lead_boxsecant.py", "scripts/lead_psd_minrank.py", "scripts/probe_theta_sign_variants.py", "outputs/lead_calibration.json", "outputs/lead_boxsecant.json", "outputs/lead_psd_minrank.json", "outputs/probe_theta_sign_variants.json"],
        },
        {
            "agent": "c7-a-w1", "role": "worker", "dir": "agents/c7-a-w1/",
            "verdict": "PSD sign-rank/box secant exact obstruction; two multiplicative closures (Phi_op overkill, R open); Schur-polynomial no-go; rank-3 contraction escape falsified; spectral box-theta variants collapse to theta. No all-n sub-theta bound.",
            "key_results": ["alpha<=1+r_+ proved", "r_+(C5)=r_+(C7)=2", "Phi_box(C7)^2=9<10<=Phi_box(C7^2)", "Phi_op(C7)>=10/3>theta", "C5^2 contraction m*=0.25; C7^2 contraction m*=-(1-cos(pi/7))/2<0 with dual certificate", "G27 r_+=8 numerical"],
            "artifacts": ["README.md", "submission.json", "scripts/", "outputs/"],
        },
        {
            "agent": "c7-a-w2", "role": "worker", "dir": "agents/c7-a-w2/",
            "verdict": "Association-scheme/Delsarte LP collapses to theta^n; semisimple inner-rank collapses to >=H_f=7/2; cyclotomic profile K_2=10 finite-level; full-support lemma proved. No all-n sub-theta invariant.",
            "key_results": ["LP_disc(1)=3.3176672073940954", "LP_disc(2)=11.00691569901813", "wreath LP=theta^n n=1..8 (max diff 2.4e-10)", "F2 minrank C5=3, C7=4", "H_f(C5)=5/2, H_f(C7)=7/2", "K_2=10 float MILP; exact certificate pending", "Lambda_n=floor(theta^n) n<=6"],
            "artifacts": ["README.md", "submission.json", "scripts/", "outputs/"],
        },
        {
            "agent": "c7-a-w3", "role": "worker", "dir": "agents/c7-a-w3/",
            "verdict": "Q-valuation translate rank sharp all-d floor (q-2)^d (C7 5^d, C5 3^d); fractional clique cover 3.5 wall; alpha-weighted cover collapses to alpha and is not multiplicative; Gowers U2=theta; analytic rank/tropical rank far above theta. No sub-theta invariant.",
            "key_results": ["tau_d=5^d C7, 3^d C5 all-d weighted floor proved", "theta_f C5=2.5, C7=3.5, G27=9", "kappa=alpha not submultiplicative", "U2 values equal theta^d", "tropical rank 3 C5, 5 C7"],
            "artifacts": ["README.md", "submission.json", "scripts/", "outputs/"],
        },
        {
            "agent": "c7-a-w4", "role": "worker", "dir": "agents/c7-a-w4/",
            "verdict": "New multiplicative Schatten-p and fractional block Schatten-p families normalized/monotone/submultiplicative; exact collapses F_p=n (p>=1), F_p->minrank=4, G_p->H_f=7/2; numeric values above theta; nearby algebraic variants refuted. No sub-theta bound.",
            "key_results": ["F_p(C7) numeric 5.57-6.16 for p in [0.1,0.75]", "G_p(C7)<=3.5489 (p=.02)..4.9497 (p=.5)", "explicit fractional witness H_f(C_q)<=q/2", "H_a(C7) in [7/2,4]", "anisotropic orthogonal rank >=minrank pointwise => asymptotic closure >=H_a(C7)>=H_f(C7)=7/2", "stable/effective rank fail normalization srank~1<3"],
            "artifacts": ["README.md", "submission.json", "scripts/", "outputs/"],
        },
        {
            "agent": "c7-a-w5", "role": "worker", "dir": "agents/c7-a-w5/",
            "verdict": "Fractional/entropy lane mapped: theta_f=3.5 wall, chi_f fails normalization, Korner entropy collapses to theta_f, Marton theta-tight, FI-4 theta-strength, N1 collapses, N2 refuted. Independent verification all PASS including exact alpha(C7^3)=33.",
            "key_results": ["alpha(C5)=2, C5^2=5, C7=3, C7^2=10 exact enumeration/MILP", "alpha(C7^3)=33 exact (witness + slice trap + five_adj odd-walk M35 + 4-profile transfer M34)", "theta SDP matches closed forms <=1e-11", "minrank(G27)=7 exact rational factorization", "sibling rechecks w1..w4 all PASS"],
            "artifacts": ["README.md", "submission.json", "scripts/", "outputs/"],
        },
    ],
    "calibration_anchors": {
        "alpha": {"C5": 2, "C5^2": 5, "C7": 3, "C7^2": 10, "C7^3": 33, "G27": 6},
        "theta": {"C5": 2.23606797749979, "C7": 3.3176672073940954, "G27": 9.0},
        "sqrt11": 3.3166247903554,
        "theta7_minus_sqrt11": 0.001042417038696,
        "G27_haemers_minrank": 7,
    },
    "claims": [
        {"id": "PA-1", "statement": "alpha(G) <= 1+r_+(G) for every finite graph", "status": "proved"},
        {"id": "PA-2", "statement": "r_+(C5)=r_+(C7)=2, Phi_box(C5)=Phi_box(C7)=3", "status": "proved"},
        {"id": "PA-3", "statement": "Phi_box is not submultiplicative: Phi_box(C7)^2=9<10<=Phi_box(C7^2)", "status": "proved"},
        {"id": "PA-4", "statement": "Theta_box(G)=liminf_n Phi_box(G^boxtimes n)^(1/n) >= Theta(G) for every G", "status": "proved"},
        {"id": "PA-5", "statement": "Phi_box(C7^2)<=11 via verified rank-10 PSD sign-rank witness; hence finite root <=sqrt(11)<theta(C7); finite-level only", "status": "computer_assisted"},
        {"id": "PA-6", "statement": "theta SDP with X_ij>=0 on non-edges stays equal to theta on C5,C7,G27 (numerical to 1e-9); X_ij<=0 collapses to 1", "status": "computer_assisted"},
        {"id": "PA-7", "statement": "R_PSD(C5)=3, R_PSD(C7)=4 (numerical); R_PSD submultiplicative and >=alpha", "status": "numerical"},
        {"id": "PA-8", "statement": "Any integer-valued F>=alpha has F(C7)>=4>theta(C7)", "status": "proved"},
        {"id": "PA-9", "statement": "Association-scheme/Delsarte LP on Z7^n is >= theta(C7)^n; discrete/translation LP equals theta(C7)^n for n=1..8 numerically", "status": "proved+computer_assisted"},
        {"id": "PA-10", "statement": "Semisimple-algebra inner rank >= H_f^C(C7)=7/2 > theta", "status": "proved"},
        {"id": "PA-11", "statement": "Q-valuation translate rank floor: tau_d=(q-2)^d for all d (C7 5^d, C5 3^d)", "status": "proved"},
        {"id": "PA-12", "statement": "Fractional clique cover theta_f(C5)=2.5, theta_f(C7)=3.5, theta_f(G27)=9", "status": "proved+computer_assisted"},
        {"id": "PA-13", "statement": "alpha-weighted cover kappa=alpha for all graphs and is not submultiplicative", "status": "proved"},
        {"id": "PA-14", "statement": "Schatten-p F_p,G_p,H_p: alpha<=., monotone, submultiplicative; F_p=n, G_p=n for p>=1; F_p->minrank_C, G_p->H_f as p->0+", "status": "proved"},
        {"id": "PA-15", "statement": "alpha(C7^3)=33 exact via w5 independent exhaustive upper proof and explicit witness", "status": "computer_assisted"},
        {"id": "PA-16", "statement": "hard-core partition function is supermultiplicative under strong product; C5^2 lambda^2 coefficient 200>35", "status": "proved"},
    ],
    "blockers": {
        "primary_missing_lemma": "MSL (box-secant power law): exist c<theta(C7) and infinitely many n with 1+r_+(C7^{boxtimes n})<=c^n; sharp target c=sqrt(11), i.e. r_+(C7^{boxtimes 2k})<=11^k-1. Falsifier: liminf_n (1+r_+(C7^{boxtimes n}))^(1/n)>=theta(C7).",
        "worker_blockers": {
            "c7-a-w1": "same sign-preserving strong-product lift / constant-factor product inequality for Phi_box plus all-n upper bound",
            "c7-a-w2": "independence-specific Fourier-support bound |supp hat 1_I|>=c^n with c>7/theta=2.109916, or lim K_n^(1/n)<theta, or non-semisimple rank<7/2",
            "c7-a-w3": "non-fitting/non-polynomial tensor or hypergraph invariant Q with Q(C7)<theta, alpha<=Q, restriction monotone, submultiplicative closure (Q~<pr~ direction)",
            "c7-a-w4": "decide inf_{0<p<1} F_p(C7)<theta or inf_{0<p<1} G_p(C7)<theta; sufficient F_p>=minrank (=>4>theta) or G_p>=H_f (=>3.5>theta); current window G_p in [3.25884, 3.5*2^p]",
            "c7-a-w5": "nonlinear tensorizing entropy defect / code-aware Shearer charge with strict gap beyond theta (entropy floor Delta_n(s0)>=c>0 or strict Marton fixed-type gap C(C5,P)<lambda(C5,P))",
        },
    },
    "honesty": {
        "no_finite_level_claimed_as_theta_bound": True,
        "prior_work_map_not_ban": True,
        "exact_arithmetic_where_possible": "MILP/LP exact for alpha and LP; SDP CLARABEL numeric; rank witnesses float but integer-rounded and rationalized where noted; box-secant finite beat is computer-assisted pattern check of a floating-point PSD witness (lambda_min -2.66e-15, rank 10).",
        "worker_files_untouched_by_lead": True,
        "writes_only_under_pod_dir": True,
    },
    "artifacts": [
        "OBJECT.md", "CALIBRATION.md", "BLOCKER.md", "LEDGER.md", "ROSTER.json",
        "POD_REPORT.md", "POD_REPORT.json",
        "agents/lead/", "agents/c7-a-w1/", "agents/c7-a-w2/", "agents/c7-a-w3/", "agents/c7-a-w4/", "agents/c7-a-w5/",
        "agents/c7-a-w5/outputs/part_b_verification.json", "agents/c7-a-w5/outputs/sibling_rechecks.json",
    ],
}
with open(os.path.join(POD, "POD_REPORT.json"), "w") as f:
    json.dump(report, f, indent=2)
print("wrote", os.path.join(POD, "POD_REPORT.json"))
