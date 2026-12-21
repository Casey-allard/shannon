#!/usr/bin/env python3
"""Build POD_REPORT.json from member submissions plus fixed pod synthesis (lead qd-pod4)."""
import json, os, glob

HERE = os.path.dirname(os.path.abspath(__file__))
AG = os.path.join(HERE, 'agents')

def load_sub(name):
    p = os.path.join(AG, name, 'submission.json')
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)

def verdict_text(d):
    if not isinstance(d, dict):
        return ''
    v = d.get('verdict') or d.get('honest_verdict') or d.get('status') or ''
    if isinstance(v, dict):
        v = v.get('headline') or v.get('status') or json.dumps(v)[:200]
    return str(v)

agents = []
summary_lines = []
for d in sorted(os.listdir(AG)):
    if not d.startswith('qd-p4-') and d != 'qd-pod4':
        continue
    s = load_sub(d)
    agents.append({
        'agent': d,
        'dir': 'agents/' + d,
        'has_submission': s is not None,
        'has_readme': os.path.exists(os.path.join(AG, d, 'README.md')),
        'verdict': verdict_text(s)[:500],
        'status_field': (s or {}).get('status', '') if isinstance((s or {}).get('status', ''), str) else '',
    })
    if d != 'qd-pod4':
        summary_lines.append(d)

roster = None
with open(os.path.join(HERE, 'ROSTER.json')) as fh:
    roster = json.load(fh)

report = {
    'pod': 'pod4_upper_frontiers',
    'campaign': '2026-12-21_144agent-quantum-decision-and-d10-breakthrough',
    'round': 1,
    'lead': 'qd-pod4',
    'timeline': {'tree': 'tree-a7e8c2de89848c9d', 'task': 'task-38'},
    'headcount': 24,
    'worker_count': 23,
    'roster_file': 'ROSTER.json',
    'roster_headcount': roster.get('headcount'),
    'corridor': {
        'upper': 3.3176672073940954,
        'lower_certified': 3.2588407547461085,
        'moved': False,
        'new_upper_bound_below_theta': False,
        'live_candidates': 0,
    },
    'headline': ('No new upper bound below theta(C7) and no live candidate. All three Pod-4 frontiers screened to '
                 'kill/closure or finite-d-only diagnostics. Fractional Haemers over F_p for p=2,3,5,7,11 at k>=3 is '
                 'CLOSED (Bucket 16 + Bukh-Cox multiplicativity): H_f=(7/2)^k > theta^k for all k. Non-Lovasz quantum '
                 'functionals give >=4 (CVZ graph tensor) / >=3.396 (clique-cover 3-tensor) on C7 and >=23.729 on C7^2, '
                 'all above theta. Schrijver theta\'(C7^3)=theta(C7)^3=36.51728326918374 exactly (level 1, no gap). '
                 'Level-2 nonnegative Lasserre finite-d ceilings (prior Stage-41 Las_2^+ in [33.968681306,34.029026734]; '
                 'self-run C7^3 model built but not solved) are finite-d only and fixed-level asymptotic kill (Bucket 27) '
                 'applies. Polynomial/tensor methods are killed by diagonal-slice Haemers floor 42.875 or give weak '
                 'finite-d upper bounds (>=125, >=216, >=343), never below theta^3=36.517283. Corridor unchanged: '
                 '3.2588407547461085 <= Theta(C7) <= 3.3176672073940954.'),
    'frontiers': {
        'A_asymptotic_spectrum': {
            'w01_w05_fractional_haemers': {
                'verdict': 'KILLED/CLOSED by Bucket 16 exact submodularity + Bucket 28/Bukh-Cox multiplicativity',
                'fields': [2, 3, 5, 7, 11],
                'H_f_C7': '7/2',
                'H_f_C7_pow_k': '(7/2)^k = 3.5, 12.25, 42.875, 150.0625 for k=1..4',
                'theta_pow_k': '3.3176672073940954, 11.006915699018139, 36.51728326918374, 121.15219320529195',
                'integer_minrank_floors_k1_to_k4': [4, 13, 43, 151],
                'no_finite_k_dip': True,
                'notes': ('w01: 256-var submodular LP dual -2t<=-7; w02: F3 rank-r representations; w03: F5 explicit '
                          '14x14 clique incidence; w04: exhaustive symmetric F7 d=1 (823543 matrices, min rank 4), char-7 '
                          'nilpotent structure; w05: F11 + cross-prime synthesis, per-characteristic fitting families '
                          'differ (circulant I+cA min ranks 7,6,6,5,6) but H_f pinned at 7/2. Asymmetric/shear/drop-diagonal '
                          'variants fail multiplicativity or validity (e.g. w05 asymmetric C5 rank 2<sqrt5; w03 dropped-diagonal '
                          'rank ratio 2<alpha(C7)=3).')
            },
            'w06_w07_quantum_functionals': {
                'verdict': 'KILLED (no F_theta below theta)',
                'w06_C7': ('CVZ graph tensor <C7;2>: F_theta=4 for every theta in Delta_7 (2-regular), flattening ranks [4]*7; '
                           'clique-fitting 3-tensor ranks [7,7,7] gives F_theta in [4.8712226,7.0]; rank-4 clique-cover tensor '
                           'ranks [4,4,4] gives F_theta in [3.3960464,4.0]; Vrana theta-body entropy simplex max = 3.3176672012 '
                           '= theta(C7); C5 = 2.236067984 = sqrt5; K2=1, edgeless=2.'),
                'w07_C7_sq': ('Clique 3-tensor flattening rank exactly 49; explicit X=I orbit F_theta >= 23.728809871 for every theta; '
                              'quantum Sinkhorn converges to 49 across 15+4 theta grid points; all > theta(C7)^2=11.006915699; '
                              'calibration C5=5, C5^2=25, K2=1, Kbar2=2; closed buckets 14,16,24,28,30,31,41.'),
                'screen': 'Closed by Bucket 2/3/16/24/28/30 + diagonal-slice Haemers floor; no assumption broken.',
            },
            'w08_spectrum_survey': {
                'verdict': 'negative/diagnostic: no new sub-theta spectral point; 43-entry kill/live ledger',
                'key': ('theta SDP max err 9.24e-8; chi_bar_f(C7)=3.5; geometric theta/chi_bar mixture at t=.5 gives 3.407614>theta; '
                        'abstract finite-axiom value LP min phi(C7)=3.258840754746108 = certified lower ladder, theta feasible -> '
                        'no axiom-only linear dual can certify phi(C7)<theta. Unclosed only: S1 weighted-pentagon type-adaptive, '
                        'S2 tracial asymptotic limit, S3 mixed Lovasz-Motzkin Theta_mix, S4 Vrana convex-corner functor, non-quantum '
                        'tensor point zeta; none constructed.')
            },
            'w19_support_functional': {
                'verdict': 'KILLED/screened: Strassen support functional zeta^theta, Derksen G-stable rank, CVZ etc. all >= H_f floor',
                'key': ('Clique tensor F_id=4.871223, zeta=7.0; E12+ F_id=3.439265; clique-cover F_id=3.396046, F_dft=3.552266; '
                        'group tensor Z7^3 Q=Qtilde=343 exactly; all valid subset-closed 3-tensors floored at (7/2)^3=42.875 by prior Thm W2-12; '
                        'T_slice not fitting (invalid).')
            }
        },
        'B_higher_order_lasserre_schrijver': {
            'w09_symmetry': {
                'verdict': 'exact symmetry quotient delivered',
                'group_orders': {'C7_wr_S3': 2058, 'D7_wr_S3': 16464, 'note': "brief's 'D7 wr S3 (order 2058)' is C7 wr S3; full Aut(C7^3)=D7 wr S3 order 16464"},
                'orbits': {'vertex': 1, 'ordered_pair_C7wrS3_incl_diag': 84, 'ordered_pair_D7wrS3_incl_diag': 20, 'edge_pair_orbits': [9, 3], 'ordered_tuple_k3_all_distinct': {'C7wrS3': [20825, 20575], 'D7wrS3': [2925, 2867]}, 'ordered_tuple_k4_all_distinct': [6784540, 6660508, 862924, 845588], 'ordered_tuple_k5_all_distinct': [2309764401, 2242643700, 289442201, 280914360], 'fourier_char_orbits': [84, 20]},
                'theta3_vars': '17+406=423 (matches exp130/Bucket-27 and prior r2_p3_w05); S3-only 75+2706=2781',
                'theta_LP': '36.5172832691836 (20 vars) / 36.51728326918354 (84 vars) vs exact 36.51728326918374 (diff <=2.1e-13)',
                'theta3_independent_SDP_w09': '35.127307801636675 (cvxpy+CLARABEL, 423 vars, 20 PSD blocks, no scalar cuts, status optimal, gap 1.96e-9, min dual eig +8.80e-10, min primal eig -1.40e-9); matches prior r2_p3_w05 35.1273078015 to 6.4e-10 and differs from exp130 printed 35.127881 by 5.73e-4 (float64 only)'
            },
            'w10_w14_theta_prime_level1': {
                'verdict': 'KILLED/NEGATIVE: theta\'(C7^3)=theta(C7)^3 exactly (no submultiplicative gap at level 1)',
                'theta_C7_cubed': 36.51728326918374,
                'theta_prime_C7_cubed': 36.517283269184155,
                'exact_algebraic_certificate': 'w10: exact in Q(rho); CLARABEL block SDP 36.517283270290, HiGHS LP 36.517283269184, <=1e-9 agreement',
                'w14_independent': 'full 343x343 exact primal tensor: trace 1, min entry 0, min eig -2.9e-17, objective 36.51728326918372; exact dual found (15 active, 9 used); rigorous interval for theta^3 [36.517215807620531, 36.517327551237749]'
            },
            'w11_w12_w15_lasserre_level2_plus': {
                'verdict': 'finite-d diagnostics only; no asymptotic improvement; fixed-level kill (Bucket 27) applies',
                'w11': ('built exact symmetry-reduced Lasserre-2 SDP for d=3: 22671 orbit vars (+empty), 20 momentum blocks (160x160 + '
                        '19x159x159), 1,406,280 stored upper-triangle nnz; NOT solved. d=1 validated 3.000000016 (CLARABEL) / 3.000001691 '
                        '(SCS) / 3.000000002 dense = alpha(C7)=3; earlier 1.0 Hermitian double-count bug withdrawn. d=2: 237 vars, 10 blocks, '
                        'no certified value.'),
                'w12': ('level-1 theta\'=theta^3 proved; fresh Las_2^+ C7^2 re-run UB_trace 10.010863274, LB_strict 10.001784583; '
                        'C7^3 ADMM killed at iter 100 not certified; prior Stage-41 certified Las_2^+(C7^3) in [33.968681306, 34.029026734]; '
                        'no submultiplicative gap (Las_2^+(C7^2)*theta=33.213 < 34.029).'),
                'w13_corrected_strong_product_orbits': ('CORRECTED strong-product run (v-u in {-1,0,1}^3\\{0}, degree 26, E=4459): H=Z7^3 rtimes S3 (order 2058) orbits through k=4: all=[1,43,3508,279432], independent=[1,38,2706,170842]; G=D7 wr S3: k2 all=19 indep=16, k3 all=544 indep=406 (calibrated to 423=1+16+406 vars), k4 not computed. Identity independent k-subsets: 343, 54194, 5242755, 348220117. 4-point Lasserre-2 M2: 54538 rows = 1+343+54194; translation blocks chi=0 dim160, 342 nonzero dim159 (158 pair classes/momentum); 20 B3 character orbits; 173588 H-orbits for |S|<=4. Full 4-point SDP not assembled/solved; no new numeric bound. Benchmark theta_3(C7^3)=35.127307801 (w05 no scalar cuts); Bucket-27 quoted 35.127881 is +5.73e-4 looser. Earlier Cartesian-adjacency draft was wrong and retracted/overwritten.'),
                'w15': 'representation-theoretic 4-point Terwilliger orbit counts: |H0|=48; pair classes 20 (3 adjacent, 16 free nonzero); anchored independent 4-sets 4,060,876; total independent 4-sets 348,220,117; anchored 4-set H0-orbits 86,342; exact full Gamma=D7 wr S3 orbits of independent 4-subsets = 22,248 (Burnside: group order 16464, Burnside sum 366,291,072); invalidated earlier fields 21 and n3=86342 were coordinate-decoding/label bugs and are NOT used; counts/n4 in outputs/counts.json and n4_burnside.json. NOTE: w11/w12 quote k4=22248 orbit-variable count; matches w15 exact Gamma 4-set orbit count 22248.',
                'prior_archive_values': {'Las_2_plus_C7cube_sandwich_prior': [33.90314580, 35.08033846], 'sparse_Las3_plus_upper_K167': 34.194152, 'S3_coupled_3pt': 35.128204, 'Terwilliger_theta3_printed': 35.127881, 'Terwilliger_theta3_prior_exact_rerun': 35.127306891554696, 'VSC_SCS_only': 36.512219}
            }
        },
        'C_polynomial_tensor_rank': {
            'w16_asymmetric_lifts': {'verdict': 'KILL/no survivor', 'key': 'translation-invariant closed-clique 3-tensor mode-1 flattening rank 7^d=343 at d=3 over F2,F3,F7; diagonal slice ranks d3 F2=343,F3=216,F7=343; D7 wr S3-invariant fitting-matrix ansatz minima F2=271, F3=216, F7=125 (exhaustive over c1,c2,c3) all >>42.875 floor.'},
            'w17_polynomial_method': {'verdict': 'KILLED/NO-GO', 'key': 'CLP translate-matrix exact-rank bound: d=1 exhaustive F7 min rank 5; d=2 symmetric exhaustive min 25; d=3 factorized f=h^tensor3 rank 125; theorem (p!=7) every valid f has rank >= (7-2)^3=125; F7-valued matrix over F2,3,5,11 rank 295, over F13 282; k=2 locked >=42.875; 33<34.609<36.517283<42.875<125. No live candidate.'},
            'w18_flattenings_koszul': {'verdict': 'KILL', 'key': '7x7x7 Q/Fp flattening ranks 7; Koszul/Young border-rank LBs delta 7, clique 11, indep_indicator 12, indep_vanishing 12, pair_collision 8, diagonal 7; all 128 Boolean 3-copy tensors f(x+y+z) on Z7 rank {0:1,1:1,7:126}; 343-vertex flattening ranks 343; diagonal-slice H_f floors 4,13,43; ranks 35,36 impossible (<43).'},
            'w19_support_functional': {'verdict': 'KILL/screened', 'key': 'see frontier A'},
            'w20_group_tensors': {'verdict': 'KILL (honest negative) + NEW NO-GO', 'key': 'exact Fp flattening rank = tensor = slice = partition rank = Fourier support in splitting chars (p=29,43); box indicator d=3 ranks {2:343,3:216,5:343,7:343,11:343,29:343,43:343}; NEW NO-GO: no nonzero group tensor f(x+y+z) is weakly fitting for C7^d any field d>=1 (triple u-2e_i,u,u+2e_i pairwise non-adjacent sums to 3u); machine-checked 7/98/1029 triples 0 violations.'},
            'screen': 'Buckets 8,11,14,16,30 closed, diagonal-slice Haemers floor (7/2)^d=42.875 at d=3; CLP closed; no assumption broken.'
        }
    },
    'calibration': {
        'w21_verdict': 'GATE NOT CLEARED / NO CORRIDOR MOVE; calibration quartet + self-tests PASS',
        'anchors': {'theta_C7': 3.3176672073940954, 'theta_C7_sq': 11.0069156990181356, 'theta_C7_cube': 36.5172832691837252, 'theta_C7_cube_prompt_36.517666_error': -0.0003827308162747528, 'theta_C7bar': 2.109916264174742, 'theta_product_C7_C7bar': 7.0, 'Theta_lower': 3.2588407547461085, 'floor_theta_pow_d_d1_to_d7': [3,11,36,121,401,1333,4424], 'M_thresholds_d7_to_d12': {'7':3904,'8':12721,'9':41455,'10':135093,'11':440246,'12':1434689}},
        'quartet': {'C5': 'theta=sqrt5, H_f(C5)=5/2 witnessed by d=2 rank-5 block-circulant matrices over F_p p=2,3,5,7,11', 'W32.3': 'theta(C7)*theta(C7bar)=7 exactly; window (2.109916264,sqrt5]; at certified lower 7/lower=2.1480030866', 'G27': 'SRG(27,10,1,5); rank_Q(I-A)=7; theta=9, alpha=6 -> Theta<=7<9=theta', 'K2_null_random': 'theta(K2)=1, theta(Kbar_m)=m, exact alpha<=SDP theta on 5 seeded random graphs; negative control alpha caught'},
        'theta3_discrepancy': 'Bucket-27 printed theta_3(C7^3)=35.127881 vs prior exact CLARABEL rerun 35.127306891554696 (Delta 5.74e-4); ratio 0.90425->0.932076->0.961936; supermultiplicative point, fixed-level kill stands'
    },
    'provenance': {
        'exp168_173': 'ABSENT from checkout; only cited in COMMON_BRIEF.md L117/L127 and TARGETS.md L55; archive snapshot 7318 files/140719 chunks has 0 hits for exp168..exp173; prior experiment ledger stops at exp133 (exp143/144 also absent); no mechanism closed on exp168-173.',
        'w22_ledger': 'SCREENING_LEDGER.json/md: 15 mechanisms, 37 bucket labels; genuinely open residuals only: (1) new non-complement-symmetric asymptotic-spectrum point in W32.3 window; (2) growing-degree deg=c n non-univariate SOS/Boolean inequality with all-n rate; (3) genuinely sub-partition-rank Q~<pr~ on non-tight/non-fitting tensors (W1-TENSOR-03 CONJECTURE). "Asymmetric subrank" 0 archive hits.',
        'w23_audit': 'independent audit outputs/verify_output.json; see agents/qd-p4-w23/AUDIT.json/md'
    },
    'corrections_ledger': [
        'Aut(C7^3)=D7 wr S3 has order 14^3*6=16464; brief\'s "D7 wr S3 (order 2058)" is C7 wr S3=7^3*6=2058 (index 8). Brief + task-38 description fixed by lead; all orbit quotients use correct groups.',
        'theta(C7)^3 = 36.51728326918374 (exact), not 36.517666 (diff +3.827e-4); prompt shorthand 36.517 is fine. Several worker submissions quote the wrong 36.517666 from assignment text; this report uses the exact value.',
        'Bucket-27 printed theta_3(C7^3)=35.127881 vs prior exact CLARABEL rerun 35.127306891554696 (Delta 5.74e-4); both are finite-d below theta^3=36.517283 and above alpha=33; do not overclaim either as new.',
        'exp168-173 absent from checkout (prior ledger stops at exp133); w05 notes original exp107 artifact absent too (prior cycle21 algebra / Lean records consulted read-only).',
        'w11 initial d=1 Lasserre value 1.0 was a Hermitian double-count bug, withdrawn; corrected d=1 value 3.000000016 matches alpha(C7)=3.',
        'w19 highlights two slips in brief/assignment text: 36.517666 vs 36.517283.',
        'w15 invalidated its own earlier fields n4_Gamma=21 (coordinate-decoding bug) and n3=86342 (mislabelled anchored 4-set H0 orbit count); final exact values: Gamma-orbits of independent 4-subsets = 22248 (Burnside), anchored 4-set H0-orbits = 86342.',
        'w23/w21/w12 note Bucket-27 printed theta_3(C7^3)=35.127881 vs primary Stage-32 receipts 35.12751009 (L0+G), 35.12750861 (L0+G+BF), 35.12730932 (L0+L0bar+BF); w21 CLARABEL 35.127306891554696; delta 5.74e-4. True ~35.1273; qualitative 33<~35.1273<36.517283 unchanged.',
        'w14 note: theta multiplicative for strong product (Lovasz), theta\' supermultiplicative but NOT submultiplicative in general (Sason 2025 arXiv:2505.07778, 32-vertex Gilbert graph); moot on C7^d since theta\'=theta all d. theta(C7)^3 = -1519+392t+686t^2 with t=2cos(2pi/7) (w14 exact over K).',
        'w15/w14 note slight count inconsistency w11/w12 k4=22248 vs their own earlier interpretation; final w15 exact Burnside Gamma orbit count 22248 confirms.',
        'w13 CORRECTION: an early draft used Cartesian-product adjacency (6 neighbors); retracted/overwritten. Corrected strong-product C7^3 adjacency v-u in {-1,0,1}^3\\{0}, degree 26, E=4459. Corrected counts: H orbits all [1,43,3508,279432], independent [1,38,2706,170842]; G k2 all=19 indep=16, k3 all=544 indep=406; identity independent k-subsets 343, 54194, 5242755, 348220117; 4-point M2 54538 rows, translation blocks 160 + 342x159, 20 B3 character orbits, 173588 H-orbits |S|<=4. Pair-orbit convention note: w09/w15 report ordered-pair orbits including the diagonal class (D7 wr S3: 20 = 1 zero + 3 adjacent + 16 free; C7 wr S3: 84 incl diagonal, 9 edge orbits); w13 reports unordered distinct-vertex subset orbits (k2 all=43 under H, k2 all=19 indep=16 under G) -- consistent after removing the diagonal.'
    ],
    'claims': [
        {'claim': 'No Pod-4 mechanism yields a valid upper bound below theta(C7)=3.3176672073940954', 'status': 'numerical + cited proof-level kills; no corridor move', 'evidence': 'this report; w01-w23 submissions'},
        {'claim': 'theta\'(C7^3)=theta(C7)^3 exactly', 'status': 'proved analytically + exact/numeric LP/SDP verification', 'evidence': 'w10, w12, w14, lead qd-pod4'},
        {'claim': 'H_f^{F_p}(C7^{boxtimes k})=(7/2)^k for p in {2,3,5,7,11}, k=1..4', 'status': 'proved (Bucket 16 + Bukh-Cox) + exact modular verification', 'evidence': 'w01-w05'},
        {'claim': 'No nonzero group tensor f(x+y+z) is weakly fitting for C7^d over any field, d>=1', 'status': 'proved (w20) + machine-checked d=1..3', 'evidence': 'w20'},
        {'claim': 'Las_2^+(C7^3) in [33.968681306,34.029026734] (prior Stage-41 certified, quoted)', 'status': 'quoted prior numerical; not freshly re-certified', 'evidence': 'w12 out/comparison.json'},
        {'claim': 'Lasserre-2 symmetry-reduced d=3 model built (22671 orbit vars, 20 blocks)', 'status': 'built, not solved', 'evidence': 'w11'},
    ],
    'live_candidates': [],
    'open_questions': [
        'Genuinely sub-partition-rank Q~<pr~ on non-tight/non-fitting tensors (W1-TENSOR-03 conjecture; w22) remains the only undefined multi-copy non-fitting shape.',
        'New non-complement-symmetric asymptotic-spectrum point in the W32.3 window, or growing-degree/all-n Boolean inequality with rate <theta: not constructed here.',
        'Full Lasserre-2 (theta and theta\') C7^3 SDP value is not certified at d=3 by w11 (model built); prior Stage-41 Las_2^+ interval quoted only. Any d=3 value is finite-d; Bucket 27 fixed-level kill precludes asymptotic improvement without growing level.'
    ],
    'agents': agents,
    'all_members_have_submission': all(a['has_submission'] for a in agents),
    'all_members_have_readme': all(a['has_readme'] for a in agents),
}
with open(os.path.join(HERE, 'POD_REPORT.json'), 'w') as fh:
    json.dump(report, fh, indent=2)
print('wrote POD_REPORT.json; agents=', len(agents), 'subs=', sum(a['has_submission'] for a in agents), 'readmes=', sum(a['has_readme'] for a in agents))
