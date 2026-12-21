# c7-v-w5 Phase-9 submission — entropy/collision floors, cap-defect relaxation, Q_H histogram/max-a/fixedW, binary a=0

**No complete proof; corridor unchanged.** NO complete proof; corridor unchanged. U1-face entropy/norm floors: no proof, no counterexample. New phase9 cap-defect example (36 atoms at m=θ^-3 + remainder .014165 on one atom +12→0, H=3.607123<3.891820) is ONLY a counterexample to support+cap sufficiency relaxation, NOT in face/non-global; H<=lnT so support lower bound gives wrong entropy direction. PZ bound qx<=1−μ²/E2 proved and passes16 tested window points; sufficient second-moment lemma E2<=μ²/(1−m^{1/16}) unproved; mean-only qx<=1−Λ fails5; PZ not enough for (2/3)nln7; no proof. n2 moment SDP .0908520, autocorr LP .09085197, majorization .09079528 all >target .0746797, too weak. Q_H: my independent max-a MILP kOptimal max_a=3 (50.55s; w3 84.9s, lead 91.7s), witness valid {0:30,1:16,2:3}, all1379 clique rows satisfiable known90 => no a>=4 row-fibre pattern. Known90 histogram {0:84,1:3,2:1,3:2}; orbit counts a1=1,a2=10,a3=198 verified; my independent fixedW reruns a1 1/1,a2 10/10,a3 198/198 all kInfeasible same class, cuts safe => all nonbinary a>=1 excluded. Binary a=0 open: lead kTimeLimit85.1s, w4 root/branches timeouts, w1 B&B incomplete; no new binary orbit; alpha(Q_H^2) remains [21,22], no alpha=21 proof/no22-set/no overclaim. Pod T phase9 absent. Pod S n3_best_sparse.npy hygiene flag. Receipts: outputs/{audit_max_twos.json/log,audit_fixedW_a1,a2,a3.json/log,qh_histogram_audit.txt,qh_w_orbit_counts.txt,cap_defect_check.txt,known_union_all.json}.


## P9-U1-FACE-FLOORS — OPEN/NO COUNTEREXAMPLE: conjectures hold all sampled vertices/structured points; p_H equality; no proof

**Pod:** c7-v-w5 audit of Pod E/S phase9 + my phase8 independent LP/FW  
**Claim:** u1-face entropy floor H>=(2/3)nln7 and Rényi2/collision bound ||p||²<=7^{-2n/3} or any counterexample/proof via nonlinear vertices/small n.

**Checks:**
- `no_counterexample`: No face point violating H floor or norm target found in phase9. Pod S w5 independent n2 250 random LP vertices max collision .0613628168/minH2.9121; Pod S w2 n2 300 vertices maxcollision .0613341677/H2.9022 and n3 13 collision-ascent starts best collision .0204081633=1/49 at p_H H=ln49 equality; Pod S lead n3 60 sparse-objective LP vertices support125 min H4.4524262221,maxcollision .0141511377<1/49; Pod S w1 phase8 probes n2 maxcollision .060827/H2.9134,n3 random H4.47859/maxcollision .01331; Pod E w2 vertex search; Pod E w4 n2 FISTA s=.5552-.60 all margins positive, n3 mixtures300 minH4.480063,min gap17.657416,min gap23.588243; no violation. My phase8 independent LP/FW: n1 7 vertices maxnorm².230851<.273276/minH1.527638>1.297273; n2 248 unique LP maxnorm².061394<.074680/minH2.88387>2.59455, FW .060811; n3 maxnorm²1/49=.0204081633 equality Hln49 equality at p_H; 0 violations. Pod S w2/w4/w1/w5 all agree; n2 vertex random sparse supports15-24 infeasible, size25 generic feasible; supports21-25 observed. n3 supports<49 not found; random supports21-100 infeasible,125 generic feasible. n4 structured products pass (p1^4 collision.002840<target.005577,H6.1106>5.1891; p2 products .003675-.003762<target,H5.8079-5.8401>floor); n4 full face dim1776 not enumerated.
- `proof_attempts`: All insufficient: n2 level-1 moment SDP value .0908520328 > target .0746797084; n2 positive-definite autocorrelation LP .09085197228; pair-mass majorization top1/top2 bound .0907952843; max-atom/autocorrelation linear relaxations θ^{-n}>. All need higher-order SOS/exact branch-and-bound/quadratic factorization; no proof. Exact vertex criterion: support T<=5^n, box characters independent, unique positive solution; entropy concave min at vertex; nonlinear vertices p1(T5,H1.527638<ln5=1.609438),p2(T21,H2.846534<ln21=3.044522) exist; linear Alon-Füredi not exhaustive.
- `nuance`: Rényi2/collision bound is stronger than needed: at n3 H floor ln49=3.89182 while (17/16)3lnθ=3.8226; a point with H in (3.8226,ln49) would refute collision/entropy conjecture but still pass entropy-gap sufficient TRMI(1/16); only H<3.8226 would threaten that route. No such point found. s>u1 not attempted beyond conditional.

**Exact checks/outcomes:**
- no counterexample n<=4 sampled/structured; p_H equality n3; n1/n2 strict margins; n2 SDP/LP relaxations still too weak
- no all-n proof; exact n2 global max/minH not certified; n4 full face not enumerated; nonlinear vertices unclassified
- entropy floor open; no complete proof

**Verdict:** OPEN/NO COUNTEREXAMPLE: conjectures hold all sampled vertices/structured points; p_H equality; no proof
**Proof gaps:** no all-n proof; n2 global certification; n3 support classification; nonlinear extreme points; s>u1 separate
**Prior art:** linear-code prior phase7; u1 face prior phase6-8
**Receipts:** outputs/known90_and_n1_check.txt

## P9-CAP-DEFECT-RELAXATION — VALID RELAXATION OBSTRUCTION / ENTROPY-DIRECTION CORRECTION; NOT a face counterexample

**Pod:** Pod E w3 + my independent entropy recomputation  
**Claim:** Cap-defect / support+cap relaxation counterexample and entropy-direction correction: T=49 plus p_x<=m=θ^{-3} does NOT force H>=(2/3)3ln7; H<=ln T so support lower bound does not imply entropy lower bound.

**Checks:**
- `claimed_counterexample`: Pod E w3 01_face_vertex_structure.json: n3 T=49, 36 atoms at m=θ^{-3}=.02738429342151754, one atom at remainder 1−36m=.014165436825368527, 12 atoms→0+; max weight=m cap; H_cap_min=3.6071230178775004 < floor ln49=3.8918202981106265. My independent recomputation outputs/cap_defect_check.txt: m=.02738429342151754, q36, remainder .014165436825368527, sum1, maxweight=m cap, H=-(36m ln m+rem ln rem)=3.6071230178775004, floor3.8918202981106265, below true margin .284697280233126.
- `scope`: VALID counterexample ONLY to sufficiency of (support T>=49 + atom cap p_x<=m) for entropy floor; distribution is NOT in face P_3 (does not satisfy p_hat=0 on B^3\{0}); not global minimizer; NOT a counterexample to H floor or norm conjecture; Pod E w3 correctly labels cap-defect and entropy-direction correction. Any citation as actual u1-face/global counterexample would be OVERCLAIM.
- `entropy_direction`: H(p)<=ln T always, so support LOWER bound gives upper not lower; nonuniform vertices have H<ln T (p1,p2). Box kernel identity <p,K_B^{⊗n}p>=Σ_{B^n}|p_hat|²=1 only gives lower norm bound ||p||²>=5^{-n} (wrong direction).

**Exact checks/outcomes:**
- independent H=.3.607123<floor3.891820 verified; max weight cap verified
- not in face; only refutes cap+support sufficiency; no actual counterexample

**Verdict:** VALID RELAXATION OBSTRUCTION / ENTROPY-DIRECTION CORRECTION; NOT a face counterexample
**Proof gaps:** not in P_n; does not refute main floor conjecture; no norm floor consequence
**Prior art:** entropy phase8/9
**Receipts:** outputs/cap_defect_check.txt; .../c7-e-w3/outputs/01_face_vertex_structure.json

## P9-SECOND-MOMENT-PZ — CONDITIONAL/OPEN: proved PZ bound + open sufficient second-moment lemma; no proof/counterexample

**Pod:** Pod E w3/w1/w5  
**Claim:** Second-moment/Paley–Zygmund mechanism: q_x=Pr_q[a=0]<=1−μ²/E2 (μ=E[a]=nΛ,E2=E[a²]); sufficient lemma E2<=μ²/(1−m_n^{1/16}) would imply q_x<=m^{1/16}⇒H2>=(17/16)L_n⇒TRMI(1/16); check known window points.

**Checks:**
- `proved`: PZ valid for nonnegative integer a: P(a>0)>=E[a]^2/E[a²]; qx=1−P(a>0)<=1−μ²/E2. Mean-only bound qx<=1−Λ is trivial E2<=nμ and fails at S62/S65 etc. Pod E w3 16 window test rows: PZ/two-moment LP pass qx<=m_n^{1/16} all16 incl tightest hyperplane; actual mean-only fails5; PZ does NOT prove (2/3)nln7 target at all (passes 13/16 as sufficient bound, fails p*,S62,S65 though actual qx passes). Universal improved E2 bound unproved; universal Var<=n²Λ(1−Λ) equivalent to trivial a<=n. No counterexample among tested; not a proof.
- `sufficient_lemma`: E_q[a²]<= (nΛ_n)²/(1−m_n^{1/16}) for all window global minimizers would give q_x<=m_n^{1/16}⇒H2=L+ln(1/qx)>=(17/16)L⇒H>=(17/16)L⇒TRMI(1/16)⇒conditional Theta<=3.3141480544. Unproved; clean new analytic target.

**Exact checks/outcomes:**
- PZ bound proved; passes all16 tested window points; mean-only fails5
- universal E2 bound unproved; PZ not enough for (2/3)nln7; no counterexample

**Verdict:** CONDITIONAL/OPEN: proved PZ bound + open sufficient second-moment lemma; no proof/counterexample
**Proof gaps:** E2 universal upper unproved; actual tightness at hyperplane; no all-n proof
**Prior art:** entropy phase8/9
**Receipts:** .../c7-e-w3/README.md; .../c7-e-w1/outputs/second_moment_bound.json

## P9-QH-MAX-A — VALID computer-assisted MILP result: max a=3, a>=4 infeasible

**Pod:** Pod L w3 max_twos_milp + my independent MILP rerun  
**Claim:** Every feasible size-22 row-fibre m∈{0,1,2}^49 (sum22, all1379 maximal-clique sums<=4) has a=#{m_x=2}<=3; no a>=4 pattern.

**Checks:**
- `model`: u_i=1[m_i>=1], w_i=1[m_i=2] binary, m_i=u_i+w_i, w_i<=u_i, sum(u+w)=22, sum_{v∈C}(u_v+w_v)<=4 for all1379 maximal cliques C (49 size8+1330 size7); maximize sum w_i. Equivalent to max a. Any feasible a>=4 gives objective>=4.
- `my_independent_run`: scripts/audit_max_twos.py from max_cliques.txt (1379 cliques; known90 all clique-feasible): HiGHS HighsModelStatus.kOptimal in 50.55s, max_a=3, witness m valid: sum22, entries{0,1,2}, counts{0:30,1:16,2:3}, all clique sums<=4, w<=u; a_ge4_infeasible true. Outputs/audit_max_twos.json/.log. Pod L w3 original kOptimal max_a3 84.9s; Pod L lead verify_max_a.json independent kOptimal max_a3 91.7s witness hist{0:30,1:16,2:3}; consistent.
- `conclusion`: VALID exact computer-assisted MILP proof no a>=4 row-fibre pattern; not alpha claim; no counterexample. a>=4 excluded.

**Exact checks/outcomes:**
- my HiGHS kOptimal max_a3 50.55s witness valid; w3 kOptimal84.9s; lead independent91.7s
- model/objective/cliques correct; known90 satisfy rows; no a>=4 pattern

**Verdict:** VALID computer-assisted MILP result: max a=3, a>=4 infeasible
**Proof gaps:** MILP relaxation only row-fibre patterns; does not imply alpha=21; binary a=0 still open; lift still needed
**Prior art:** Pod L phase8 histogram reduction; HiGHS exact solver
**Receipts:** outputs/audit_max_twos.json; outputs/audit_max_twos.log; scripts/audit_max_twos.py

## P9-QH-FIXED-A123 — VALID computer-assisted exclusion of all nonbinary a>=1 row-fibre patterns

**Pod:** Pod L phase8 fixedW + my independent reruns + histogram audit  
**Claim:** Known90 a-distribution and fixed-W infeasibility for a=1,2,3 up to stabilizer: no unknown size-22 row-fibre orbit with a=1,2,3.

**Checks:**
- `histogram`: known_union_all.json: 90 reps, a distribution {0:84,1:3,2:1,3:2}; all reps sum22 entries0..2; orbit_sizes sum23912 (294:73,147:16,98:1); no known a>=4. Verified outputs/qh_histogram_audit.txt.
- `orbit_counts`: Aut order294, Stab_Aut(0) order6; W-support orbit reps a1=1,a2=10,a3=198 (my computation outputs/qh_w_orbit_counts.txt; matches fixedW files and w3/w4 reports; phase8 w4 noted k=3 has70 triple orbits, lead198 W reps cover all with redundancy).
- `my_independent_reruns`: scripts/audit_fixedW.py copied p8_fixedW logic in phase9 scope with OUT redirected only; same build_cuts/cliques/known90; ran a=1,2,3: a1 entries1 all kInfeasible; a2 entries10 all kInfeasible; a3 entries198 all kInfeasible; feasible/witness count0. Receipts outputs/audit_fixedW_a{1,2,3}.json/.log. Same class m∈{0,1,2}^49,sum22,clique sums<=4.
- `logic_checked`: Fix W={m=2} (a rows), translate one doubled row to0, fix W orbit under Stab0; u=1[m>=1]=1 on W, sum u=22-a; clique row sum_C u<=4-|W∩C|; no-good cuts exclude known same-a image supports with same W. Cuts safe: all u have fixed cardinality22-a, so cannot exclude a distinct proper superset; known90 verified feasible. Infeasibility => no new orbit for each W; all W reps exhausted for a=1,2,3.

**Exact checks/outcomes:**
- my reruns: a1 1/1, a2 10/10, a3 198/198 all kInfeasible; 0 feasible
- orbit counts1,10,198 verified; histogram84/3/1/2; cuts safe
- combined with max-a kOptimal => all nonbinary a>=1 excluded; only a=0 binary remains

**Verdict:** VALID computer-assisted exclusion of all nonbinary a>=1 row-fibre patterns
**Proof gaps:** does not exclude binary a=0; no alpha=21 proof; no new 22-set
**Prior art:** Pod L phase8/9
**Receipts:** outputs/qh_histogram_audit.txt; outputs/qh_w_orbit_counts.txt; outputs/audit_fixedW_a3.json

## P9-QH-BINARY-A0-ALPHA — UNCHANGED/OPEN: 21<=alpha(Q_H^2)<=22; binary a=0 unresolved; no new22-set; no alpha=21 proof

**Pod:** Pod L/lead/w1/w4 phase9 + audit  
**Claim:** Binary a=0 size-22 support: any new orbit/22-set/alpha=21?

**Checks:**
- `status`: OPEN/NO new binary a=0 orbit. Lead p9_binary.py a=0,u0=1,u1=0,84 known binary orbits,6763 cuts: binary_u0u1_result.json HighsModelStatus.kTimeLimit85.1s no x, no infeasibility. Pod L w4 root binary_a0_result.json kTimeLimit26.8s cuts6763 rows8143 no solution; branches u2u3=00,01,10 each kTimeLimit~26-27s no valid incumbent; fourth branch killed; no status2/new orbit. Pod L w1 binary proof run logged up to~2767 nodes/1358 leaves at145.8s no status2; p9_log ends1551 nodes20.2% at74.9s, no solution. Pod L w3 README: binary a=0 remains OPEN, no22-set, no M22_FOUND. Pod L w4 phase9_final: completed false, new_orbits[], new_count0, certified bounds[21,22].
- `riemann_check`: No new 22-set/lift SAT in phase9; all known90 lifts UNSAT carried; no exact alpha=21. Known84 binary orbits (known90 union raw binary images22589 per w3 README); normalization u0=1,u1=0 by |U|=22 not divisible by7 and Aut/translation.
- `verdict`: alpha(Q_H^2) remains rigorously in{21,22}; exact open; no alpha<=21 proof; no new22-set. No overclaim in Pod L/lead/w1/w4 outputs—all explicitly kTimeLimit/open.

**Exact checks/outcomes:**
- lead binary MILP kTimeLimit85.1s; w4 root+branches kTimeLimit; w1 B&B incomplete; no new binary orbit
- 85 known? known84 binary; no exact21; interval[21,22]
- any alpha=21 claim from these or max-a/fixedW would be OVERCLAIM; none made

**Verdict:** UNCHANGED/OPEN: 21<=alpha(Q_H^2)<=22; binary a=0 unresolved; no new22-set; no alpha=21 proof
**Proof gaps:** exhaustive enumeration of binary supports; lift of any new orbit; no 22-set found is not proof
**Prior art:** Pod L prior phases
**Receipts:** .../c7-pod-l/outputs/binary_u0u1_result.json; .../c7-l-w4/outputs/phase9_final.json; .../c7-pod-l/outputs/verify_max_a.json

## P9-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior-art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: u1-face entropy/vertex/PZ programme internal phase0-9 Pod E/S; Alon–Füredi/Jamison–Brouwer–Schrijver classical; Q_H histogram/row-fibre reduction and max-a MILP internal Pod L phase8/9; no new external prior hit found.
- `hygiene`: Pod S lead wrote binary n3_best_sparse.npy phase9 output (pod_s_spectral/lead/outputs/n3_best_sparse.npy) — binary .npy discipline violation (carried phase8 .npy flags also); Pod E w3 correctly labels cap-defect as relaxation-only and corrects wrong support→entropy direction; Pod E w3 01_face_vertex_structure H_below_floor true refers cap-defect NOT face; w3 max_twos and lead verify_max_a independent kOptimal agree; Pod L binary timeouts honestly labelled; Pod E/L root PHASE9_RESULTS absent at final poll (Pod S root appeared15:05:27 and matches); no Pod T phase9 dir; no pycache from me.

**Exact checks/outcomes:**
- prior internal/classical
- hygiene flags: Pod S n3_best_sparse.npy binary; cap-defect must not be cited as face counterexample; Pod E/L root results absent at poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase9.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete proof; corridor unchanged. U1-face entropy/norm floors: no proof, no counterexample. New phase9 cap-defect example (36 atoms at m=\u03b8^-3 + remainder .014165 on one atom +12\u21920, H=3.607123<3.891820) is ONLY a counterexample to support+cap sufficiency relaxation, NOT in face/non-global; H<=lnT so support lower bound gives wrong entropy direction. PZ bound qx<=1\u2212\u03bc\u00b2/E2 proved and passes16 tested window points; sufficient second-moment lemma E2<=\u03bc\u00b2/(1\u2212m^{1/16}) unproved; mean-only qx<=1\u2212\u039b fails5; PZ not enough for (2/3)nln7; no proof. n2 moment SDP .0908520, autocorr LP .09085197, majorization .09079528 all >target .0746797, too weak. Q_H: my independent max-a MILP kOptimal max_a=3 (50.55s; w3 84.9s, lead 91.7s), witness valid {0:30,1:16,2:3}, all1379 clique rows satisfiable known90 => no a>=4 row-fibre pattern. Known90 histogram {0:84,1:3,2:1,3:2}; orbit counts a1=1,a2=10,a3=198 verified; my independent fixedW reruns a1 1/1,a2 10/10,a3 198/198 all kInfeasible same class, cuts safe => all nonbinary a>=1 excluded. Binary a=0 open: lead kTimeLimit85.1s, w4 root/branches timeouts, w1 B&B incomplete; no new binary orbit; alpha(Q_H^2) remains [21,22], no alpha=21 proof/no22-set/no overclaim. Pod T phase9 absent. Pod S n3_best_sparse.npy hygiene flag. Receipts: outputs/{audit_max_twos.json/log,audit_fixedW_a1,a2,a3.json/log,qh_histogram_audit.txt,qh_w_orbit_counts.txt,cap_defect_check.txt,known_union_all.json}.",
 "key_findings": [
  "max-a MILP independently kOptimal max3; witness valid; no a>=4 pattern",
  "fixedW a1-3 independently all kInfeasible; histogram/orbit counts verified; all nonbinary excluded",
  "binary a0 MILP time limits; interval[21,22]; no alpha=21 claim",
  "cap-defect relaxation counterexample H3.607123<floor; not in face; entropy direction correction",
  "PZ proved passes16; sufficient E2 lemma open; n2 relaxations too weak; no entropy proof/counterexample",
  "Pod S n3_best_sparse.npy binary hygiene flag; Pod S root matches; Pod E/L roots absent at poll; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/audit_max_twos.json",
  "outputs/qh_histogram_audit.txt",
  "outputs/qh_w_orbit_counts.txt",
  "outputs/cap_defect_check.txt"
 ]
}
```

## FINAL ADDENDUM 16:17 ET — P9-ALPHA-QH2-EXACT21 — VALID computer-assisted exact finite alpha=21

Independent validation: U binary size22; if invariant under +e1 then union7-cycles =>7|22 contradiction; ∃x∈U with x+e1∉U; translate x→0,e1→(0,1) WLOG u0=1,u1=0. Independently rebuilt: B0=(1,2,3), S0 size27; GL2 stabilizer6; translations=>294 unique permutations all preserve Q adjacency; known90 valid,binary84,raw images22589,normalized u0=1,u1=0 distinct images6763 all valid; cliques w1/w3 1379 same set; model49 binary vars,sum22,u0=1,u1=0,1379 clique rows<=4,6763 cuts sum<=21 =>8143 rows; cuts safe fixed cardinality22; equals w1 model.

w1 binary a=0: p9_result.json: HighsModelStatus.kInfeasible,247.424s,nodes18038,primal0,dual0,hasx false; p9_log.txt Status Infeasible 244.31s MIP solve,18038 nodes; p9_infeasibility_certificate.json consistent.

w3 independent solver rerun: Pod V c7-v-w3 audit_binary_a0_repro.py/json/.out: independent rebuild, HighsModelStatus.kInfeasible,402.92s,nodes17697,primal0,dual0,hasx false; binary84,norm images6763,rows8143,cuts6763.

My own reruns: My independent stats audit PASSED (audit_binary_a0_stats.json). My own MILP rerun scripts/audit_binary_a0_milp.py with300s limit returned kTimeLimit300.1s,nodes12059,no x (not counterexample; slower under contention). Longer rerun launched (log audit_binary_a0_milp_long.log); w1+w3 independent kInfeasible already confirm.

Chain: binary a=0 exhausted by kInfeasible + my max-a kOptimal a3 excludes a>=4 + my fixedW reruns a1 1/1,a2 10/10,a3 198/198 kInfeasible exclude a1-3 => no size22 row-fibre pattern => alpha<=21. Carried Phase3 exact21-set with210 pairs0 conflicts => alpha>=21. Thus alpha=21 exact.

Verdict: VALID computer-assisted exact finite alpha(Q_H^2)=21; Pod V w3 independent kInfeasible + w1 + my surrounding validations; no overclaim beyond finite alpha. Receipts: outputs/audit_binary_a0_stats.json; outputs/audit_binary_a0_stats.log; scripts/audit_binary_a0_stats.py; scripts/audit_binary_a0_milp.py; outputs/audit_binary_a0_milp.json; outputs/audit_binary_a0_milp_long.log; .../c7-v-w1/outputs/p9_result.json; .../c7-v-w1/outputs/p9_log.txt; .../c7-v-w3/outputs/audit_binary_a0_repro.json.

### FINAL CONFIRMATION 16:20 ET — my own independent solver rerun kInfeasible

My longer rerun scripts/audit_binary_a0_milp_long.py on the independently rebuilt model finished **HighsModelStatus.kInfeasible, time204.55s, nodes18038, primal/dual0, obj inf, has_x False, cuts6763, binary84, rows8143, vars49** (outputs/audit_binary_a0_milp_long.json/.log). So binary a=0 infeasibility is independently solver-reproduced by me (c7-v-w5 204.6s,18038 nodes), Pod V w3 (402.9s,17697 nodes), and w1 original (247.4s,18038 nodes). Earlier 300s kTimeLimit due contention is superseded; full chain confirmed: alpha(Q_H^2)=21 exactly, alpha(G')=20, no22-set, finite only, no Theta(C7) proof.
