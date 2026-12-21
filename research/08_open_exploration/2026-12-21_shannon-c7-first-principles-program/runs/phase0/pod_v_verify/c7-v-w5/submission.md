# c7-v-w5 submission — Pod A adversarial audit & prior-art duplication scan

| Field | Value |
| :--- | :--- |
| agent | c7-v-w5 |
| role | direct worker of Pod V (lead c7-pod-v); independent adversarial audit of Pod A + prior-art duplication scan |
| tree | tree-6be26c8968d658d3 |
| shared_task | task-51 |
| campaign_root | /Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program |
| write_scope | runs/phase0/pod_v_verify/c7-v-w5/ only |
| target | runs/phase0/pod_a_algebraic/ |
| status | final for this audit window (Pod A content still arriving was audited up to its capture time; see outputs/pod_a_poll.log) |

**Brief discrepancy.** The brief phrase 'G27 theta=6' is inaccurate: alpha(G27)=6, vartheta(G27)=9, Haemers rank bound Theta<=7 (calibration_suite constants 7 and 9). My independent checks confirm alpha=6, theta=9, rank_Q(I-A)=7.

## Calibration compass (independent exact checks)

```json
{
 "source": "outputs/check_calibration.txt, outputs/check_minrank_fp.txt, outputs/check_sign_variants.txt, outputs/audit_w2_w3.txt, outputs/audit_lead_and_gp.txt",
 "C5": {
  "alpha": 2,
  "alpha_method": "exact MILP optimal",
  "theta_sdp": 2.2360679774999737,
  "theta_exact": "sqrt(5)=2.23606797749979",
  "sdp_error": 1.8e-13,
  "explicit_primal_witness": "circulant X, x0=1/5, x_{+-2}=(sqrt5-1)/10, eigen-min -5e-17, objective=sqrt5"
 },
 "C7": {
  "alpha": 3,
  "alpha_method": "exact MILP optimal",
  "theta_sdp": 3.3176672073943982,
  "theta_exact": "7*cos(pi/7)/(1+cos(pi/7))=3.317667207394096",
  "sdp_error": 3e-13,
  "lower_corridor_imported": 3.2588407547461085
 },
 "G27": {
  "alpha": 6,
  "alpha_method": "exact MILP optimal",
  "theta_sdp": 9.000000000009234,
  "theta_exact": 9,
  "rank_Q(I-A)=7": true,
  "srg": "SRG(27,10,1,5)",
  "minpoly_identity": "A^3-6A^2-45A+50I=0 verified over integers",
  "corridor": "6 <= Theta(G27) <= 7 < 9 = vartheta(G27)",
  "note": "Haemers minrank witness gives <=7; equality 7 is not proved here (alpha-1=5/alpha=6 only give >=6)."
 },
 "codes": {
  "C5^2": {
   "alpha": 5,
   "witness": "{(t,2t mod5)} exact zero-conflict"
  },
  "C5^4": {
   "lower": 25,
   "witness": "product code, zero-conflict"
  },
  "C7": {
   "alpha": 3
  },
  "C7^2": {
   "alpha": 10,
   "method": "exact MILP optimal + zero-conflict witness"
  },
  "C7^3": {
   "alpha": 33,
   "status": "prior record, NOT re-run here (MILP too slow); lead's run time-limited with 30-witness only"
  }
 },
 "exact_minrank_Fp": {
  "C5": {
   "F2": 3,
   "F3": 3,
   "F5": 3
  },
  "C7": {
   "F2": 4
  },
  "K3": {
   "F2": 1
  },
  "P3": {
   "F2": 2,
   "F3": 2
  },
  "C4": {
   "F2": 2
  },
  "K24=P3[Kbar2]": {
   "F2": 4
  }
 },
 "fractional_haemers_prior": {
  "H_f(C5)=5/2": true,
  "H_f(C7)=7/2": true,
  "note": "exact all-field values cycle21 A21.1 / Lean; both > theta(C7) and > sqrt5"
 },
 "g27_brief_discrepancy": "brief says 'G27 theta=6'; correct: alpha=6, theta=9, Haemers UB=7"
}
```

## Verdict table

| id | pod | verdict | prior/status |
| :--- | :--- | :--- | :--- |
| A-LEAD-01 | pod_a_algebraic/lead | REFUTED (nonpos variant as a bound; normalization violation) / nonneg is VALID CALIBRATION only (not new lead) | Track H report records entrywise sign variants collapsed/weakened; matrix-Delsarte seat same. Not new. |
| A-W4-01 | pod_a_algebraic/c7-a-w4 | VALID / PROVED FRAGMENT but PRIOR-ART DUPLICATE of recorded KILLED family; UNSUPPORTED / OVERCLAIM if presented as new strict-bound lead | gen17 Thm W25.3 exact same psi_p definition/laws/P>=1 barrier/H27 separation; W1_SPEC KT-SPEC-03 records famil |
| A-W4-02 | pod_a_algebraic/c7-a-w4 | CONDITIONAL / VALID FRAGMENT (NEW LIVE CANDIDATE): laws hold; evaluation open; no sub-theta value yet | No exact archive duplicate found. Nearest prior: W25.3 single-matrix psi_p (d=1 case, killed), cycle15 Schatte |
| A-W4-03 | pod_a_algebraic/c7-a-w4 | VALID CALIBRATION DATA (not a candidate); compression worry resolved | minrank values prior all-field record (cycle21/Stage38); duplicate calibration. |
| A-W1-01 | pod_a_algebraic/c7-a-w1 | VALID CALIBRATION / PRIOR-ART DUPLICATE (Track H closed) ; 02 script has an unresolved crash | 2026-12-19_psd-signrank-and-trackm-nondnn README; PLAN.md Track H; AG-2 Box-theta; F09-C1/C2. |
| A-W2-01 | pod_a_algebraic/c7-a-w2 | VALID / PROVED FRAGMENTS (finite-level calibration; prior-art duplicates) ; no new lead for Theta; cyclotomic MILP only finite n=2 | cycle21 A21.1 H_f all fields; F03-C1 Schur-ring Delsarte theta^n; char7_d1 circulant study. |
| A-W3-01 | pod_a_algebraic/c7-a-w3 | VALID / PROVED FRAGMENT as negative barrier (no sub-theta route); NOT a solution / not a strict-improvement candidate | char7_d1 group-ring/circulant fittings (with apparent n=1 error); R5 group-algebra autocorrelation; fractional |
| A-W5-01 | pod_a_algebraic/c7-a-w5 | VALID CALIBRATION DATA (not a candidate) | known alpha records; finite-n data only, never a Theta bound. |
| A-LEAD-02 | pod_a_algebraic/lead | CONDITIONAL / VALID FRAGMENT (Theta_box capacity-closure; missing all-n power law); finite beat not a Theta proof | Track H PSD sign-rank report; AG-2 Box-theta; F09-C1/C2; finite n=2 beat prior; Theta_box restatement is new p |
| A-LEAD-03 | pod_a_algebraic/lead | VALID / PROVED FRAGMENT (closed integer invariant) | PSD minrank/orthogonal-representation type; Haemers minrank vicinity; closed by integer obstruction. |
| A-LEAD-04 | pod_a_algebraic/lead | CONDITIONAL / proof gap in README shorthand (fixable; OBJECT.md correct) | na; standard observation. |
| A-LEAD-05 | pod_a_algebraic/lead | VALID CALIBRATION DATA with C7^3 caveat (already acknowledged in lead README) | prior alpha(C7^3)=33 record; finite-n calibration only. |
| A-OBJ-01 | pod_a_algebraic | VALID / PROVED FRAGMENT (definition-first synthesis; some citations/prior-only values and G27 minrank wording flagged) | synthesis of recorded PSD sign-rank, R_PSD/orthogonal rank, integrality obstruction; no new all-n mechanism. |
| A-W1-02 | pod_a_algebraic/c7-a-w1 | VALID / PROVED FRAGMENT (closed overkill closure) | Stage 18 Thm 3B.1 recorded 10/3 ratio; semiring/operator-norm closure is prior semi-ring/spectral-point style; |
| A-W1-03 | pod_a_algebraic/c7-a-w1 | CONDITIONAL (R open; entrywise-kernel lemma proof gap, no counterexample found; contraction lift negative finite experiment) / CALIBRATION | Track H PSD sign-rank; Stage19 flat band collapse prior; entrywise polynomial no-go appears new but unproven a |
| A-W2-02 | pod_a_algebraic/c7-a-w2 | VALID / PROVED FRAGMENT (collapse to fractional Haemers/minrank; prior-art closure) with minor definitional-direction typo | fractional Haemers H_f(C_{2m+1})=(2m+1)/2 all fields (cycle21 A21.1); noncommutative/inner rank envelope equal |
| A-W2-03 | pod_a_algebraic/c7-a-w2 | CONDITIONAL / scope OVERCLAIM beyond translation Schur rings; translation case VALID CALIBRATION (prior F03-C1) | F03-C1 theta-prime sandwich for symmetric Schur rings over Z7^n; matrix-Delsarte no-go; prior explicitly exclu |
| A-OBJ-02 | pod_a_algebraic | REFUTED as stated (definitional error) / fixable; objects' L1.2 induced-subgraph version is the correct sufficient law | na; standard graph-parameter order direction. |
| A-W4-04 | pod_a_algebraic/c7-a-w4 | VALID COLLAPSES (O3,O4,O6) + REFUTED surrogate (O5 stable/effective rank); no strict improvement | orthogonal representation rank, noncommutative rank, stable rank all recorded/standard rank-algebraic closures |
| A-W4-05 | pod_a_algebraic/c7-a-w4 | CONDITIONAL / VALID FRAGMENT (new family; no sub-theta value; closed if F_p>=minrank proved) | Hermitian/PSD Schatten variants of minrank; d=1 Schatten-p prior W25.3; no archive exact H_p duplicate found,  |
| A-W5-02 | pod_a_algebraic/c7-a-w5 | VALID / PROVED FRAGMENTS & REFUTATIONS, all collapsed/theta-tight; no new lead for strict branch | Shannon fractional packing = fractional Haemers on odd cycles; Marton/Korner graph entropy known theta/theta_f |
| A-W3-02 | pod_a_algebraic/c7-a-w3 | VALID NEGATIVE SCREENS / CALIBRATION; no sub-theta invariant | U^2 = Delsarte/theta; analytic rank of fitting tensor non-spectral (P4-10/W2-13); tropical rank prior explorat |
| A-ROOT-01 | pod_a_algebraic (root LEDGER/BLOCKER/OBJECT) | CONDITIONAL / VALID SYNTHESIS with listed definitional/scope corrections required; POD_REPORT bottom line accurate, four errata repeated there | LEDGER prior-art section says none repeats killed mechanism; my scan agrees except w1-audit's w4 d=1 re-deriva |

### A-LEAD-01 — REFUTED (nonpos variant as a bound; normalization violation) / nonneg is VALID CALIBRATION only (not new lead)

**Pod:** `pod_a_algebraic/lead`  
**Files:** `runs/phase0/pod_a_algebraic/agents/lead/scripts/probe_theta_sign_variants.py`; `runs/phase0/pod_a_algebraic/agents/lead/outputs/probe_theta_sign_variants.json`; `runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_calibration.py`

**Claim:** theta SDP with entrywise sign constraint on nonedges: nonneg variant gives ~theta on C5/C7/G27 (2.2360679775, 3.3176672081, 9.0000000002); nonpos variant gives 1.0000000000.

**Laws checked:**
- `domain`: LAW_OK: standard theta SDP plus entrywise sign constraint on nonedges
- `normalization`: nonneg: reproduces theta (>=alpha) but is not new; nonpos: LAW_FAIL (value 1 < alpha for C5/C7/G27/P3)
- `multiplicativity`: LAW_NA: single-graph SDP values, no product law defined

**Exact checks + outcomes:**
- independent CLARABEL rerun: nonneg-theta diff 2.75e-11 (C5), 6.35e-12 (C7), 1.57e-10 (G27); nonpos = 1.0000000000 within 1e-11
- analytic proof nonpos optimum identically 1 for every graph: <J,X>=Tr X + sum_nonedges X_ij <=1, X=I attains
- explicit C5 theta circulant has x_{+-2}=(sqrt5-1)/10>0: nonneg constraint not binding

**Outcomes:** nonneg nonedges = theta to 1e-10: calibration only, not a new bound; nonpos nonedges identically 1 for every graph: normalization refuted

**Verdict:** REFUTED (nonpos variant as a bound; normalization violation) / nonneg is VALID CALIBRATION only (not new lead)

**Proof gaps:** none for the refutation; nonneg not equal to a new invariant

**Prior-art note:** Track H report records entrywise sign variants collapsed/weakened; matrix-Delsarte seat same. Not new.

### A-W4-01 — VALID / PROVED FRAGMENT but PRIOR-ART DUPLICATE of recorded KILLED family; UNSUPPORTED / OVERCLAIM if presented as new strict-bound lead

**Pod:** `pod_a_algebraic/c7-a-w4`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/schatten_minrank_explore.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/schatten_probe_v1.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/lowrank_fitting_probe.py`

**Claim:** F_p(G)=inf{||M||_p^p: M_ii=1, M_ij=0 nonedges}, ||M||_p^p=sum sigma_i(M)^p; docstring claims alpha<=F_p (compression/weak majorization), F_p(G box H)<=F_p(G)F_p(H), F_p->minrank_C as p->0+.

**Laws checked:**
- `domain`: LAW_OK: affine feasible set contains I, objective coercive for p>0, inf attained
- `normalization`: LAW_OK (true) but stated proof route insufficient as written: weak majorization does not preserve sum of p-powers for 0<p<1. Repair: submatrix singular-value interlacing sigma_i(M)>=sigma_i(M_SS)=1 for i<=alpha; or log-majorization of compounds + AM-GM
- `multiplicativity`: LAW_OK: M tensor N feasible on strong product; Schatten p-power multiplicative on singular values
- `all_n_closure`: would be OK if evaluation <theta; F_p(G^{box n})<=F_p(G)^n
- `endpoints`: p>=1: F_p(G)=n exactly (Holder + M=I); p->0+: pointwise limit rank -> minrank_C (C5 3, C7 4)

**Exact checks + outcomes:**
- reproduced w4 schatten_probe_v1.json exactly via read-only rerun (outputs/w4_schatten_rerun.txt): C5 best 3.99968 at p=.5, 4.11-4.49 other p<1, 5 at p=1; C7 best 5.908 at p=.4, 5.95-6.35 p<1, 7 at p=1
- independent multi-start L-BFGS: C5 best 4.0804/4.2787/4.3946 (p=.25/.5/.75); C7 best 6.0232/5.9089/6.2252; all >theta
- random feasible matrices (400 per graph): sum sigma^p >= alpha for p=.1,.25,.5,.75,1,2; min product top-alpha sigma >=1.02
- explicit upper construction from prior record: psi_p(C7)<=3*2^p+1 (4.2153 at p=.1, 5.243 at p=.5, 7 at p=1) -- w4 values are suboptimal
- relaxation from sum sigma>=n and sigma_i>=1 (i<=alpha): C7 min 3.1746 at p=.1 (<theta, too weak), 3.355 at p=.25, 3.765 at p=.5, 6.046 at p=.9

**Outcomes:** laws true (with proof repair); no strict improvement; family closed above theta at all known values; w4 numbers are local-optimizer outputs far above the best known upper bound 3*2^p+1

**Verdict:** VALID / PROVED FRAGMENT but PRIOR-ART DUPLICATE of recorded KILLED family; UNSUPPORTED / OVERCLAIM if presented as new strict-bound lead

**Proof gaps:** replace 'weak majorization' wording by interlacing; need actual evaluation of F_p(C7) (not done; prior record says 4.2153-7); w4 domination_test (10 small graphs) found no F_p estimate undercutting minrank at p=.2/.5 (e.g. C5 4.03>=3, P3 2.15>=2, W5 4.03>=2), supporting the conjecture F_p>=minrank which if proved closes d=1 (F_p(C7)>=4>theta)

**Prior-art note:** gen17 Thm W25.3 exact same psi_p definition/laws/P>=1 barrier/H27 separation; W1_SPEC KT-SPEC-03 records family killed (Cycle15 values 4.2153-7 >theta).

### A-W4-02 — CONDITIONAL / VALID FRAGMENT (NEW LIVE CANDIDATE): laws hold; evaluation open; no sub-theta value yet

**Pod:** `pod_a_algebraic/c7-a-w4`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/block_representation_probe.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/schatten_grad_opt.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/block_representation_probe_C5_d2_r5_M.npy`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/block_representation_probe_C7_d2_r7_M.npy`

**Claim:** G_p(G)=inf_{d>=1,M d-representation} ||M||_p^p/d, M blocks M_vv=I_d, M_uv=0 on nonedges; docstring: G_p>=alpha, submultiplicative, G_p->H_f, G_p=|V| for p>=1.

**Laws checked:**
- `domain`: LAW_OK: finite inf, contains I_{nd}, coercive
- `normalization`: LAW_OK proved: independent S -> principal block submatrix I_{md}; Fan interlacing sigma_i(M)>=1 for i<=md; sum sigma_i^p>=md; divide by d. Numerically all random representations >=alpha
- `multiplicativity`: LAW_OK proved: Kronecker product of d- and e-representations is de-representation of strong product; singular values multiply; numerically verified on C5 M tensor M to 1e-14
- `endpoints`: p>=1: G_p=|V| exactly (nuclear norm/trace lower bound + I attains); p->0+: G_p->H_f (2.5 C5, 3.5 C7)
- `all_n_closure`: LAW_OK: Theta(G)<=G_p(G); any explicit d-representation with sum sigma^p/d < theta(C7) closes Theta<theta

**Exact checks + outcomes:**
- outputs/gp_c5_table.txt/json: G_p(C5) intervals [lower, best explicit upper U_p=min(w2 block, w4 clique 2.5*2^p)]: .02 [2.2361,2.5349], .05 [2.2361,2.5882], .1 [2.2361,2.6794], .2 [2.2361,2.8717], .25 [2.2361,2.9730], .5 [2.2361,3.5355], .75 [3.3437,4.2045], p=1 exact 5; G_p(C5)>=sqrt5 proved for ALL p>0; explicit U_p >= sqrt5 for all tested p
- outputs/gp_c5_table.txt/json: G_p(C5^2) intervals [5, best explicit upper = (2.5*2^p)^2 via clique tensor (4-representation)]: .02 [5,6.4257], .05 [5,6.6986], .1 [5,7.1794], .2 [5,8.2469], .25 [5,8.8388], .5 [5,12.5], .75 [5,17.6777], p=1 exact 25; explicit tensor identity U_p(C5^2)=U_p(C5)^2 exact (sanity 5<=G_p(C5^2)<=G_p(C5)^2 holds for all tested p)
- G_p(C7) best explicit upper = w4 clique-partition N=sum_i 1_{P_i}1_{P_i}^T (d=2, rank 7, singular values all 2; independently verified feasible: diag I2, nonedges 0) giving 3.5*2^p: 3.5489(.02), 3.6234(.05), 3.7512(.1), 3.8835(.15), 4.0204(.2), 4.1622(.25), 4.9497(.5), 5.8863(.75), exact 7 at p>=1; all > theta=3.317667; no tested p in [.02,2] gives <theta; p->0 limit 3.5. w2 block values 3.5680/3.8538/5.6707 are slightly worse.
- w4's optimizer upper bounds (README 3.2/3.3): F_p(C7) 5.76-6.16, G_p(C7) 5.97-6.55 -- all worse than our w2-block explicit values; w4 C5 G_p d=2 4.18-4.52 also worse than 2.75 at p=.1
- w4 gp_focus.json (12:53): generic-start d=2 profiles C5 4.24-4.48, C7 5.13-6.22 (p=.02-.5) are much worse than the clique-partition basin 2.5*2^p / 3.5*2^p; w4 itself now reports the clique bound. All explicit feasible matrices checked exactly for diag I_d and zero nonedge blocks; clique N verified independently by me (rank q, sigma all 2, diag I2, nonedges 0)

**Outcomes:** valid new multiplicative family; no strict bound found; best explicit C7 upper bound 3.7512 at p=.1 (3.5*2^p; 3.5489 at p=.02; p->0 limit 3.5) > theta

**Verdict:** CONDITIONAL / VALID FRAGMENT (NEW LIVE CANDIDATE): laws hold; evaluation open; no sub-theta value yet

**Proof gaps:** compute/optimize G_p(C7) over d>=2 with certified upper bound; prove d->infty limit or a lower bound; G_p->H_f limit interchange not proved

**Prior-art note:** No exact archive duplicate found. Nearest prior: W25.3 single-matrix psi_p (d=1 case, killed), cycle15 Schatten-p quasi-norm fitting, and Li O_p (quantum spectral-mass, 2.5/3.5 on C5/C7, numerically closed); fractional Haemers is the p->0 limit of G_p. Novelty plausible but not externally certified. Lead's FTS 'Schatten p norm fitting matrix' likewise found no inf-over-d block representation.

### A-W4-03 — VALID CALIBRATION DATA (not a candidate); compression worry resolved

**Pod:** `pod_a_algebraic/c7-a-w4`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/lowrank_fitting_probe.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/lowrank_fitting_probe.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/compression_check.py`

**Claim:** Alternating-projection low-rank fitting matrices: C5 r=3 feasible (tail 5.6e-14), C7 r=4 feasible (tail 6.8e-14); r=2 C5 fails, r=3 C7 fails; Schatten profiles; compression check for p<1.

**Laws checked:**
- `domain`: calibration data
- `normalization`: LAW_OK: profiles are upper bounds on F_p; not near optimal
- `multiplicativity`: LAW_NA

**Exact checks + outcomes:**
- independently loaded saved .npy: C5_r3 exact feasible rank 3 profile min 3.6567 (p=.1); C7_r4 exact feasible rank 4 profile min 4.8919 (p=.1); C7_r3 numeric rank 7 (not rank3) feasible but worse
- compression_check read-only rerun: max submatrix Schatten-p ratio <1 (0.86-0.98 p=.1-1.5); Fan interlacing proves sigma_i(B)<=sigma_i(A) so monotonicity holds

**Outcomes:** corroborates minrank_C(C5)=3, minrank_C(C7)=4; profiles far above theta; no new bound

**Verdict:** VALID CALIBRATION DATA (not a candidate); compression worry resolved

**Proof gaps:** none

**Prior-art note:** minrank values prior all-field record (cycle21/Stage38); duplicate calibration.

### A-W1-01 — VALID CALIBRATION / PRIOR-ART DUPLICATE (Track H closed) ; 02 script has an unresolved crash

**Pod:** `pod_a_algebraic/c7-a-w1`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/01_box_calibration.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/01_box_calibration.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/02_verify_witnesses_and_obstructions.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/02_obstructions.log`

**Claim:** Recalibration of PSD sign-rank/Box secant Phi_Box=1+r_+ on C5,C7,C5^2,C7^2,G27; exact alpha; rank-2 polygon witnesses; r_+ search; verification of prior rank-10 C7^2 witness and G27_r8/C5sq_r6.

**Laws checked:**
- `domain`: LAW_OK: Track H definitions
- `normalization`: LAW_OK in prior record: alpha<=1+r_+ proved (Stage-27 Thm 3.1); finite numerical r_+ are not all-n bounds
- `multiplicativity`: LAW_FAIL: Phi_Box not submultiplicative (r_+(C7^2)>=9>4=r_+(C7)^2)

**Exact checks + outcomes:**
- log: alpha C5=2,C7=3,C5^2=5,C7^2=10,G27=6; theta C5/C7/G27; C5^2 r=6 negative (-0.11855), r=4,5 positive; G27 r=8,9 negative (~-0.125), r<=7 positive
- prior C7^2 rank-10 witness re-verified: rank 10, lambda_min -2.66e-15, max nonedge dot -0.01634858; integer-rounded rounding certificate -15539
- C7^2 r=10 local search in 01_box_calibration returned +0.00352 (failed); this is optimizer failure, not refutation (prior witness verified)
- 02_obstructions crashed: ValueError inhomogeneous rows in kernel_lift_lp(D=1..4) -- incomplete

**Outcomes:** all values match prior Track H report; finite n=2 beat only; no all-n engine; no new candidate

**Verdict:** VALID CALIBRATION / PRIOR-ART DUPLICATE (Track H closed) ; 02 script has an unresolved crash

**Proof gaps:** no all-n power law; kernel_lift_lp script bug unfixed

**Prior-art note:** 2026-12-19_psd-signrank-and-trackm-nondnn README; PLAN.md Track H; AG-2 Box-theta; F09-C1/C2.

### A-W2-01 — VALID / PROVED FRAGMENTS (finite-level calibration; prior-art duplicates) ; no new lead for Theta; cyclotomic MILP only finite n=2

**Pod:** `pod_a_algebraic/c7-a-w2`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/calibration_anchors.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/module_rank_collapse.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/delsarte_collapse.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/arithmetic_fourier_refinement.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/cyclotomic_integrality_probe.py`

**Claim:** odd-cycle 2-block fitting (det(zI+Az^2+B)==0) gives H_f(C_q)<=q/2; wreath Delsarte LP=theta^n; arithmetic Fourier lemma 7∤|I| => all nontrivial Fourier coeffs nonzero => Lambda_n=floor(theta^n); cyclotomic integrality MILP: M=11,12 infeasible, M=10 feasible.

**Laws checked:**
- `domain`: LAW_OK for all finite computations
- `normalization`: H_f bound valid; Delsarte LP is theta-tight finite-level; Fourier lemma valid; cyclotomic relaxation valid if MILP sound (M=10 feasible consistency check passed)
- `multiplicativity`: H_f multiplicative (prior); Lambda_n finite-level only, no all-n closure

**Exact checks + outcomes:**
- independent exact arithmetic: det(zI+Az^2+B) coefficients [0,0,0,0,0] (identically zero); rank_Q = q (5 for C5, 7 for C7); H_f <= q/2 exact = cycle21 A21.1 value 2.5/3.5
- delsarte log n=1..8 wreath LP = theta^n to <=3e-11
- arithmetic Fourier refinement log: Lambda_n = floor(theta^n) = 3,11,36,121,401,1333 for n=1..6; weaker than known alpha n=2..5 (10,33,108,367)
- cyclotomic log current: M=10 divFalse optimal success, M=10 divTrue time limit, M=11/M=12 infeasible; earlier 12:47 snapshot had M=10 infeasible (inconsistent with verified 10-code [0,2,12,15,17,26,29,31,41,46]), fixed by 12:48:45
- exhaustive F2 minrank C5=3, C7=4 agrees with my exact F2/F3/F5 probes; cyclotomic_integrality_n3.log: M=30 div=False HiGHS time limit (no result yet)

**Outcomes:** all are calibration / finite-level fragments; H_f exact values are prior-art duplicate; no strict Theta improvement

**Verdict:** VALID / PROVED FRAGMENTS (finite-level calibration; prior-art duplicates) ; no new lead for Theta; cyclotomic MILP only finite n=2

**Proof gaps:** Lambda_n not a Theta bound; cyclotomic MILP infeasibility numerical HiGHS status only; finite-level

**Prior-art note:** cycle21 A21.1 H_f all fields; F03-C1 Schur-ring Delsarte theta^n; char7_d1 circulant study.

### A-W3-01 — VALID / PROVED FRAGMENT as negative barrier (no sub-theta route); NOT a solution / not a strict-improvement candidate

**Pod:** `pod_a_algebraic/c7-a-w3`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/q_valuation_translate.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w3/outputs/q_valuation_translate.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/hypergraph_conflict_valuations.py`

**Claim:** Q-valuation translate rank: for every d, weight w, nonzero P in fitting support, dim(in_w(G_P)) >= (q-2)^d; tau_d >= (q-2)^d attained by product polynomial; q=5 floor 3^d, q=7 floor 5^d. Hypergraph: chi_f(C5)=5/2,C7=7/2; kappa(G)=alpha(G) hence not submultiplicative.

**Laws checked:**
- `domain`: LAW_OK: translate-span fitting bound alpha<=tau_d valid (submatrix c0 I_|S|)
- `normalization`: bound direction valid (upper bound >=alpha) but numerically far above theta
- `multiplicativity`: tau_d is translation minrank bound; (q-2)^d rate q-2 =5 (C7) or 3 (C5) > theta, so no sub-theta closure

**Exact checks + outcomes:**
- my independent d=1 F7 enumeration over c0!=0,c1,c_{-1}: rank hist {5:6,6:36,7:252}, min 5=q-2; F5 hist {3:4,4:16,5:80}, min 3
- my exact modular rank of product polynomial d=2: C5 rank 9=(5-2)^2, C7 rank 25=(7-2)^2; w3 logs product d=3 C7 rank 125
- hypergraph kappa LP dual C5=2, C7=3 equals alpha
- prior char7_d1 README claim 'n=1 F7 circulant min=3' conflicts with exact min=5 (our enumeration + w3)

**Outcomes:** negative barrier: valuation lane rate q-2=5 > theta(C7)=3.3177 (and 3>sqrt5 for C5); no strict improvement; chi_f = fractional clique cover = fractional Haemers 3.5 closed above theta; kappa=alpha nonmultiplicative

**Verdict:** VALID / PROVED FRAGMENT as negative barrier (no sub-theta route); NOT a solution / not a strict-improvement candidate

**Proof gaps:** finite-d random sampling is not a proof of barrier; w3 README (12:55) proof of floor checked: V=span{1,y,y^2 u(y)} (u unit) => lowest-weight initial form h in span{y^alpha: alpha in {0,1,2}^d}; leading monomial y^beta times y^gamma (gamma in {0..q-3}^d) gives (q-2)^d linearly independent monomials => tau_w(P)>=(q-2)^d, tau(P)>=tau_w(P) by degeneration; sound. Attainment by product P*=q0 tensor (q0=t^4+t^2+1 for q=7, t^2+1 for q=5); d=1,2 verified by me, d>=3 computer-assisted/random only. Barrier rate q-2 far above theta anyway

**Prior-art note:** char7_d1 group-ring/circulant fittings (with apparent n=1 error); R5 group-algebra autocorrelation; fractional clique cover=cycle21 A21.1; zero-support/slice rank dead ends.

### A-W5-01 — VALID CALIBRATION DATA (not a candidate)

**Pod:** `pod_a_algebraic/c7-a-w5`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_explore_mis.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_states.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_explore_c73b.py`

**Claim:** MILP alpha for C5^n, C7^n n<=3 as calibration data.

**Laws checked:**
- `domain`: calibration data only
- `normalization`: LAW_NA
- `multiplicativity`: LAW_NA

**Exact checks + outcomes:**
- my independent MILP alpha(C5)=2,C5^2=5,C7=3,C7^2=10 optimal; C7^3=33 not re-run (slow); prior record 33

**Outcomes:** only calibration; no invariant or all-n claim

**Verdict:** VALID CALIBRATION DATA (not a candidate)

**Proof gaps:** none

**Prior-art note:** known alpha records; finite-n data only, never a Theta bound.

### A-LEAD-02 — CONDITIONAL / VALID FRAGMENT (Theta_box capacity-closure; missing all-n power law); finite beat not a Theta proof

**Pod:** `pod_a_algebraic/lead`  
**Files:** `runs/phase0/pod_a_algebraic/agents/lead/README.md`; `runs/phase0/pod_a_algebraic/agents/lead/submission.json`; `runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_boxsecant.py`; `runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_boxsecant.json`

**Claim:** r_+(C5)=r_+(C7)=2, Phi_box=1+r_+, alpha<=1+r_+, non-submultiplicative (1+r_+(C7^2)>=10>3^2); new asymptotic closure Theta_box(G)=liminf_n(1+r_+(G^{box n}))^{1/n} >= Theta(G); finite beat Phi_box(C7^2)<=11 => sqrt11<theta gap 1.0424e-3; target r_+(C7^{2k})<=11^k-1 along subsequence (open).

**Laws checked:**
- `domain`: LAW_OK: r_+ defined; Theta_box liminf well-defined (possibly infinite)
- `normalization`: LAW_OK: alpha<=1+r_+ proof via Perron-Frobenius valid; Theta_box>=Theta termwise
- `multiplicativity`: Phi_box LAW_FAIL (explicit C7^2 inequality); Theta_box is capacity-closure (no product law required); target all-k power law OPEN
- `finite_level`: n=2 rank-10 witness independently re-verified: rank 10, lambda_min -2.66e-15, max nonedge dot -0.016348579, all 637 nonedge negative

**Exact checks + outcomes:**
- my MILP alpha(C7^2)=10; 1+r_+>=10>9=Phi_box(C7)^2
- independent load of prior rank-10 witness: sqrt11=3.3166247903554 < theta=3.317667207394096 gap=1.042417e-3
- sign variant nonneg=theta, nonpos=1; R_PSD rank-4 Gram saved residual 1.5e-8 (numerical)

**Outcomes:** Thetas_box finite n=2 beat is exactly prior Track H data; no all-n power-law; conditional open; non-submultiplicativity of Phi_box is a valid exact obstruction

**Verdict:** CONDITIONAL / VALID FRAGMENT (Theta_box capacity-closure; missing all-n power law); finite beat not a Theta proof

**Proof gaps:** prove r_+(C7^{2k})<=11^k-1 for all k (or any c<theta along a subsequence); no tensor product construction (naive product fails: negative*negative>0)

**Prior-art note:** Track H PSD sign-rank report; AG-2 Box-theta; F09-C1/C2; finite n=2 beat prior; Theta_box restatement is new packaging only.

### A-LEAD-03 — VALID / PROVED FRAGMENT (closed integer invariant)

**Pod:** `pod_a_algebraic/lead`  
**Files:** `runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_psd_minrank.py`; `runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_psd_minrank.json`; `runs/phase0/pod_a_algebraic/agents/lead/outputs/R_PSD_C7_rank4_Gram.npy`; `runs/phase0/pod_a_algebraic/OBJECT.md`

**Claim:** R_PSD(G)=min{rank X: X PSD, X_ii>0, X_ij=0 on all nonedges}; alpha<=R_PSD; submultiplicative via Kronecker; numerical R_PSD(C5)=3, R_PSD(C7)=4; integer and >=4>theta so cannot beat theta.

**Laws checked:**
- `domain`: LAW_OK
- `normalization`: LAW_OK: independent-set principal submatrix is diagonal positive => rank>=alpha
- `multiplicativity`: LAW_OK: Kronecker product zero on every strong-product nonedge

**Exact checks + outcomes:**
- R_PSD is integer; alpha(C7)=3; certified corridor Theta(C7)>=3.2588407547461085>3 => any valid normalized multiplicative integer bound >=4>theta
- rank-4 C7 Gram saved; numerical residual 1.5e-8; rank-3 best 0.2525 (local search, not infeasibility proof; exact R_PSD(C7)>=4 already follows from Theta>3.2588)

**Outcomes:** valid closed integer invariant; no strict improvement possible

**Verdict:** VALID / PROVED FRAGMENT (closed integer invariant)

**Proof gaps:** if asserting exact R_PSD(C7)=4 certification of rank-4 witness (residual 1.5e-8) still needed; lower bound 4 follows from Theta corridor

**Prior-art note:** PSD minrank/orthogonal-representation type; Haemers minrank vicinity; closed by integer obstruction.

### A-LEAD-04 — CONDITIONAL / proof gap in README shorthand (fixable; OBJECT.md correct)

**Pod:** `pod_a_algebraic/lead`  
**Files:** `runs/phase0/pod_a_algebraic/agents/lead/README.md`; `runs/phase0/pod_a_algebraic/OBJECT.md`

**Claim:** README: 'Any integer-valued invariant F with F>=alpha satisfies F(C7)>=4>theta(C7) (since alpha(C7)=3).' OBJECT Lemma A: correct version using F(C7^2)<=F(C7)^2 and alpha(C7^2)=10 or Theta corridor.

**Laws checked:**
- `domain`: meta-theorem
- `normalization`: README shorthand is a proof gap: integer F>=alpha allows F(C7)=3<theta; need multiplicative/all-n validity
- `multiplicativity`: OBJECT Lemma A correct: F(C7)=3 => F(C7^2)<=9 but alpha(C7^2)=10 contradiction; equivalently F(C7)>=Theta>3.2588 => integer >=4

**Exact checks + outcomes:**
- alpha(C7^2)=10 verified; floor: 3.2588407547461085>3; 4>3.317667207394096

**Outcomes:** correction needed in README wording; OBJECT.md already states the correct proof

**Verdict:** CONDITIONAL / proof gap in README shorthand (fixable; OBJECT.md correct)

**Proof gaps:** replace 'since alpha(C7)=3' with 'since Theta(C7)>3.25884' or F multiplicative + alpha(C7^2)=10

**Prior-art note:** na; standard observation.

### A-LEAD-05 — VALID CALIBRATION DATA with C7^3 caveat (already acknowledged in lead README)

**Pod:** `pod_a_algebraic/lead`  
**Files:** `runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_calibration.py`; `runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_calibration.json`

**Claim:** calibration MILP alpha C5=2,C5^2=5,C7=3,C7^2=10,C7^3=33; theta SDP; sign variants; G27 rank.

**Laws checked:**
- `domain`: calibration data
- `normalization`: LAW_OK for C5,C7,C5^2,C7^2; C7^3 status time limit
- `multiplicativity`: LAW_NA

**Exact checks + outcomes:**
- lead_calibration.json: C7^3 status 'Time limit reached (HiGHS Status 13)', witness_size 30 independent, value 33 (incumbent/objective not certified); README acknowledges prior 33 not reproved
- lead_calibration theta values match my independent SDP; g27 rank_I_minus_A=7; rank mod2=7

**Outcomes:** valid for small graphs; C7^3=33 must be cited prior record, not this run

**Verdict:** VALID CALIBRATION DATA with C7^3 caveat (already acknowledged in lead README)

**Proof gaps:** no 33-vertex witness in this run

**Prior-art note:** prior alpha(C7^3)=33 record; finite-n calibration only.

### A-OBJ-01 — VALID / PROVED FRAGMENT (definition-first synthesis; some citations/prior-only values and G27 minrank wording flagged)

**Pod:** `pod_a_algebraic`  
**Files:** `runs/phase0/pod_a_algebraic/OBJECT.md`

**Claim:** Pod-level admissibility laws (N/M/S), calibration quartet, Lemma A integer obstruction, lead L1 box-secant, sign theta, R_PSD; worker portfolio placeholder.

**Laws checked:**
- `domain`: LAW_OK: admissible invariant definition; CAPACITY-CLOSURE label for Theta_box
- `normalization`: Lemma A correct as stated in OBJECT; G27 minrank=7 wording only witness <=7
- `multiplicativity`: Phi_box not submultiplicative (explicit); R_PSD submultiplicative; Theta_box capacity-closure

**Exact checks + outcomes:**
- alpha/theta/corridor values consistent with my independent calibration; C7^3=33 prior exact only; G27 alpha=6 theta=9 rank(I-A)=7; C5^3=10 prior not rechecked

**Outcomes:** OBJECT.md is a sound definition-first synthesis after README fix; worker portfolio placeholder <!-- WORKER_PORTFOLIO --> to be filled

**Verdict:** VALID / PROVED FRAGMENT (definition-first synthesis; some citations/prior-only values and G27 minrank wording flagged)

**Proof gaps:** G27 'minrank=7' should be '<=7' unless source given; C5^3=10 not re-verified

**Prior-art note:** synthesis of recorded PSD sign-rank, R_PSD/orthogonal rank, integrality obstruction; no new all-n mechanism.

### A-W1-02 — VALID / PROVED FRAGMENT (closed overkill closure)

**Pod:** `pod_a_algebraic/c7-a-w1`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w1/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/01_box_calibration.py`

**Claim:** Phi_op(G)=sup_H Phi_Box(G box H)/Phi_Box(H) is submultiplicative, induced-subgraph monotone, normalized (Phi_op>=alpha via H=E_n); evaluations Phi_op(C5)>=7/3>sqrt5 and Phi_op(C7)>=alpha(C7^2)/Phi_Box(C7)=10/3>theta; hence valid all-n upper bound but provably overkill.

**Laws checked:**
- `domain`: LAW_OK: sup over H; well-defined as extended real
- `normalization`: LAW_OK: H=E_n gives Phi_Box(G box E_n)=Phi_Box(n copies G)>=n alpha(G), /Phi_Box(E_n)=n => >=alpha(G)
- `multiplicativity`: LAW_OK: sup ratio proof valid (submultiplicative)
- `evaluation`: Phi_op(C7)>=10/3=3.3333>theta valid using alpha(C7^2)=10 and Phi_Box(C7)=3; Phi_op(C5)>=7/3 uses prior Phi_Box(C5^2)<=7 (witness rank 6, computer-assisted)

**Exact checks + outcomes:**
- checked lemma 4.1 proof: normalization via empty graphs, monotonicity, submultiplicativity all valid
- 10/3 > theta 3.317667
- prior Stage18 Thm 3B.1 already recorded 10/3 obstruction

**Outcomes:** valid multiplicative upper bound but provably cannot beat theta (10/3>theta at C7; 7/3>sqrt5 at C5)

**Verdict:** VALID / PROVED FRAGMENT (closed overkill closure)

**Proof gaps:** none for laws; phi_op(C7) value only lower bounded >=10/3, enough to kill route

**Prior-art note:** Stage 18 Thm 3B.1 recorded 10/3 ratio; semiring/operator-norm closure is prior semi-ring/spectral-point style; no new strict lead.

### A-W1-03 — CONDITIONAL (R open; entrywise-kernel lemma proof gap, no counterexample found; contraction lift negative finite experiment) / CALIBRATION

**Pod:** `pod_a_algebraic/c7-a-w1`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w1/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/03_psd_contraction_lift.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/03_psd_contraction_lift.log`

**Claim:** R(G)=limsup_n Phi_Box(G^{box n})^{1/n} (>=Theta, induced-subgraph monotone; submultiplicativity open iff constant-factor product inequality); entrywise polynomial/Schur lift no-go Lemma 4.3 (nonnegative-coefficient f cannot satisfy sign pattern); band/near-flat lifts collapse to theta (prior); PSD contraction lift: C5^2 strict (-0.25, rank8), C7^2 +0.0495 not strict at eta=.2,.8,2.0.

**Laws checked:**
- `domain`: R limsup well-defined; C5/C7 finite calibration only
- `normalization`: R>=Theta valid termwise
- `multiplicativity`: R submultiplicativity OPEN; no all-n upper bound on R; finite n=2 does not refute
- `Lemma_4_3`: proof gap: 'lowest-order term c_{i0,j0}(-eps)^{i0+j0}>0' unjustified (c_{i0,j0} may be 0 and lowest total degree may be odd); my LP search degree<=7 with zero constant/axis terms found NO counterexample, so lemma plausibly true but written proof incomplete

**Exact checks + outcomes:**
- R(C7)>=Theta>=3.2588407547461085 and >=sqrt10=3.1623 (lower bounds only; trivial R<=7 upper)
- PSD contraction lift log: C5^2 strict max nonedge dot -0.25 rank 8; C7^2 max nonedge dot +0.0495156 (not strict) for all eta tested; w1 05_verify_dual.log gives explicit dual certificate y,lam (sum_lam=1, lam>=0, S>=0) proving no strict contraction Q for C7^2 (certifies_no_strict_Q=true), exact value -0.0495155660488 equals half(1-cos(pi/7))
- LP grid test of Lemma 4.3: infeasible D=2..7, no counterexample; abstract proof step unverified

**Outcomes:** R is a capacity-type upper bound with no all-n evaluation; entrywise kernel class plausibly blocked (proof gap); contraction lift fails on C7^2; no strict bound

**Verdict:** CONDITIONAL (R open; entrywise-kernel lemma proof gap, no counterexample found; contraction lift negative finite experiment) / CALIBRATION

**Proof gaps:** R all-n upper bound / submultiplicativity; Lemma 4.3 proof needs repair (c_{i0,j0}>0 not established); no all-n product inequality for Phi_Box

**Prior-art note:** Track H PSD sign-rank; Stage19 flat band collapse prior; entrywise polynomial no-go appears new but unproven as written.

### A-W2-02 — VALID / PROVED FRAGMENT (collapse to fractional Haemers/minrank; prior-art closure) with minor definitional-direction typo

**Pod:** `pod_a_algebraic/c7-a-w2`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w2/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/module_rank_collapse.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/outputs/module_rank_collapse.json`

**Claim:** Object B algebraic inner-rank H_A(G)=inf rk_A(M) over semisimple C-algebra A; laws normalization alpha<=H_A, submultiplicativity via tensor, collapse H_A(G)=max_i h_{d_i}(G), H_A>=H_f^C(G); for A=C[H] finite group trivial rep gives >=minrank_C(G). In particular H_A(C7)>=7/2>theta; universal envelope H=inf_A H_A=H_f.

**Laws checked:**
- `domain`: LAW_OK: A finite-dim semisimple over C; M in M_n(A) fitting with units on diagonal, zeros on nonedges
- `normalization`: LAW_OK: independent set principal submatrix diagonal units; inner rank factorization gives k>=|I|d_i/d_i
- `multiplicativity`: LAW_OK: Kronecker product induces tensor algebra fitting; inner rank <= product
- `collapse`: LAW_OK: Fourier decomposition A=direct sum M_{d_i}; inner rank = max_i ceil(rank(M_i)/d_i); diagonal units normalize to I; gives H_A=max_i h_{d_i}>=H_f

**Exact checks + outcomes:**
- proof checked line by line: h_d(G)=inf rank/d over d-representations = H_f-level; max_i h_{d_i}>=inf_d h_d=H_f(C7)=7/2; A=C[H] has trivial 1-dim block => >=h_1=minrank_C(C7)=4
- numerical calibration minrank_F2 C5=3,C7=4 from exhaustive 2^10/2^14 patterns; my exact F2/F3/F5 probes agree C5=3, C7=4
- w2 README states 'H_A(G) <= H_A(G[U])' for induced subgraphs: DIRECTION ERROR; correct is H_A(G[U])<=H_A(G) (principal submatrix restricts, inf over smaller feasible set)

**Outcomes:** clean general collapse theorem; all values >=H_f(C7)=3.5>theta and for group algebras >=minrank_C=4>theta; no strict improvement; two wording errors: induced-subgraph inequality reversed in README; Theorem A scope overclaim (below)

**Verdict:** VALID / PROVED FRAGMENT (collapse to fractional Haemers/minrank; prior-art closure) with minor definitional-direction typo

**Proof gaps:** fix README monotonicity inequality direction; Theorem A general non-translation scope not proved (see A-W2-03)

**Prior-art note:** fractional Haemers H_f(C_{2m+1})=(2m+1)/2 all fields (cycle21 A21.1); noncommutative/inner rank envelope equals H_f; closed above theta.

### A-W2-03 — CONDITIONAL / scope OVERCLAIM beyond translation Schur rings; translation case VALID CALIBRATION (prior F03-C1)

**Pod:** `pod_a_algebraic/c7-a-w2`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w2/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/delsarte_collapse.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w2/outputs/delsarte_collapse.log`

**Claim:** Theorem A: for ANY symmetric association scheme (or coherent configuration) C on Z7^n with adjacency a union of basis relations, LP_C(n)>=LP_disc(n)=theta'(C7^n)>=theta(C7)^n; 'non-translation/noncommutative schemes cannot help because discrete scheme is finest coherent configuration'.

**Laws checked:**
- `domain`: translation-invariant Schur rings: covered by prior F03-C1; general coherent configurations/non-translation schemes: NOT established
- `normalization`: LP bounds valid finite-level but theta' equality theta^n recorded prior for n>=4
- `multiplicativity`: not needed finite-level; theta' submultiplicative known

**Exact checks + outcomes:**
- delsarte_collapse log n=1..8 wreath LP=theta^n to <=3e-11; discrete LP n=1: theta, n=2: theta^2
- prior F03-C1 explicitly says: 'Non-translation association schemes are not covered: D_n is not their refinement'

**Outcomes:** translation / wreath case is valid prior-art calibration; Theorem A's extension to all non-translation/noncommutative coherent configurations is UNSUPPORTED/OVERCLAIM: 'discrete scheme finest' does not make theta' LP monotonicity/duality go through for arbitrary coherent configurations

**Verdict:** CONDITIONAL / scope OVERCLAIM beyond translation Schur rings; translation case VALID CALIBRATION (prior F03-C1)

**Proof gaps:** prove or restrict Theorem A to translation-invariant schemes/Schur rings; general coherent configuration Delsarte LP has no established theta' collapse

**Prior-art note:** F03-C1 theta-prime sandwich for symmetric Schur rings over Z7^n; matrix-Delsarte no-go; prior explicitly excludes non-translation schemes.

### A-OBJ-02 — REFUTED as stated (definitional error) / fixable; objects' L1.2 induced-subgraph version is the correct sufficient law

**Pod:** `pod_a_algebraic`  
**Files:** `runs/phase0/pod_a_algebraic/OBJECT.md`

**Claim:** OBJECT.md §0 admissible laws: '(M) monotonicity: G→H homomorphism => F(G) ≤ F(H)'; also 'induced-subgraph monotonicity suffices'.

**Laws checked:**
- `domain`: definition of admissible invariant
- `normalization`: for upper bound F>=alpha, homomorphism monotonicity direction as written is FALSE: C5→K3 (3-coloring homomorphism) would give F(C5)≤F(K3), but alpha(C5)=2>1=alpha(K3); even F=n fails (5≤3 false)
- `multiplicativity`: correct law used by all objects is induced-subgraph monotonicity: H induced subgraph of G => F(H)≤F(G) (larger graph larger bound); L1.2 states it correctly

**Exact checks + outcomes:**
- counterexample C5→K3: chi(C5)=3 so homomorphism exists; alpha(C5)=2>alpha(K3)=1

**Outcomes:** definitional error in OBJECT §0 (M); does not refute any object (objects use L1.2 induced-subgraph monotonicity); must be fixed before submission

**Verdict:** REFUTED as stated (definitional error) / fixable; objects' L1.2 induced-subgraph version is the correct sufficient law

**Proof gaps:** replace with: F monotone under induced subgraphs (or subgraph inclusion), not general homomorphisms

**Prior-art note:** na; standard graph-parameter order direction.

### A-W4-04 — VALID COLLAPSES (O3,O4,O6) + REFUTED surrogate (O5 stable/effective rank); no strict improvement

**Pod:** `pod_a_algebraic/c7-a-w4`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w4/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/stablerank_counterexample.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/stablerank_probe.py`

**Claim:** Variants O3 anisotropic orthogonal representations (xi_F>=minrank_F => on C7^2 >=sqrt12=3.464>theta), O4 noncommutative rank >= commutative rank, O5 stable/effective rank multiplicative but fails compression (explicit C7 counterexample), O6 simultaneous/field-adaptive minrank collapses.

**Laws checked:**
- `O3`: VALID COLLAPSE: Gram matrix is a fitting matrix of rank <= ambient dim => xi_F(G)>=minrank_F(G); C7^2 minrank>=12 (prior all fields/division rings) => asymptotic rate >=sqrt12>theta
- `O4`: VALID COLLAPSE: nc-rank >= generic commutative rank (Garg-Gurvits-Oliveira); symbolic fitting space generic rank n; cannot lower minrank
- `O5`: REFUTED surrogate: stablerank/effective rank multiplicative but normalization fails; inspected counterexample JSON: srank=1.000000000018<3=alpha(C7), erank=1.0, diag/nonedge ok
- `O6`: VALID COLLAPSE: all-field values equal (minrank_C7=4, H_f=7/2); min_i not submultiplicative (min a_i b_i > min a min b possible)

**Exact checks + outcomes:**
- stablerank_counterexample.json: diagonal 1, nonedges 0, srank=1.000000000018, erank=1.0000000005, singular values [859109.8,2.71,1.64,1.33,1.02,0.79,0.167]; <alpha=3
- xi_F(C7^2)>=minrank(C7^2)>=12 => 12^{1/2}=3.4641>theta 3.3177
- O3/O4/O6 proofs checked at statement level; no new strict lead

**Outcomes:** O3/O4/O6 valid collapses (closed); O5 explicit normalization-failure refutation

**Verdict:** VALID COLLAPSES (O3,O4,O6) + REFUTED surrogate (O5 stable/effective rank); no strict improvement

**Proof gaps:** w4 README text quotes different sigma for O5 than saved JSON but conclusion (srank<alpha) same

**Prior-art note:** orthogonal representation rank, noncommutative rank, stable rank all recorded/standard rank-algebraic closures; prior-art scan finds no sub-theta route.

### A-W4-05 — CONDITIONAL / VALID FRAGMENT (new family; no sub-theta value; closed if F_p>=minrank proved)

**Pod:** `pod_a_algebraic/c7-a-w4`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w4/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/hermitian_p_probe.py`

**Claim:** Hermitian spectral Schatten-p fitting H_p(G)=inf_{M=M* fitting over C} sum_i |lambda_i(M)|^p; laws alpha<=H_p (Cauchy interlacing on I_m), submultiplicative (Hermitian tensor, eigenvalues multiply), H_p=n for p>=1, H_p>=F_p, p->0 Hermitian minrank >=minrank_C=4; numerical C5 4.00-4.41, C7 5.88-6.40 for p=.05-.75.

**Laws checked:**
- `domain`: LAW_OK: Hermitian fitting affine set nonempty (I)
- `normalization`: LAW_OK: independent set principal block I_m; Cauchy interlacing gives top m eigenvalues of M >=1 => sum|lambda|^p>=m
- `multiplicativity`: LAW_OK: M tensor N Hermitian fitting G box H, eigenvalues multiply => submultiplicative
- `collapse`: p>=1 gives n exactly; H_p>=F_p => any lower bound F_p>=minrank closes; values above theta

**Exact checks + outcomes:**
- proof of laws checked; H_p>=F_p since Hermitian matrices subset of all fitting matrices
- README numeric H_p(C7) 5.88-6.40 above theta; H_p(C5) 4.00-4.41 above sqrt5

**Outcomes:** valid new multiplicative family but no strict improvement; H_p>=F_p means only chance if F_p dips; values far above theta

**Verdict:** CONDITIONAL / VALID FRAGMENT (new family; no sub-theta value; closed if F_p>=minrank proved)

**Proof gaps:** evaluate inf over Hermitian p in (0,1); F_p>=minrank conjecture would imply H_p>=F_p>=4>theta

**Prior-art note:** Hermitian/PSD Schatten variants of minrank; d=1 Schatten-p prior W25.3; no archive exact H_p duplicate found, but same closed behaviour.

### A-W5-02 — VALID / PROVED FRAGMENTS & REFUTATIONS, all collapsed/theta-tight; no new lead for strict branch

**Pod:** `pod_a_algebraic/c7-a-w5`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w5/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/calibrate_fractional.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w5/submission.json`

**Claim:** Fractional packing/clique cover theta_f=chi_f(complement) valid multiplicative upper bound: C5 5/2, C7 7/2, G27 9; chi_f (fractional chromatic) submultiplicative but fails F>=alpha (C7 7/3<3, G27 9/2<6); Marton lambda max=log theta; Korner uniform entropy log(n/alpha), complement gives theta_f wall; FI-4 Shearer/block-Marton theta-strength only; N1 Shearerized clique cover collapses to theta_f; N2 hard-core partition function supermultiplicative (C5^2 lambda^2 coefficient 200>35) refuted as upper bound.

**Laws checked:**
- `domain`: LAW_OK definitions
- `normalization`: theta_f>=alpha, submultiplicative, vertex-transitive n/omega = 3.5 C7; chi_f lower-side fails normalization
- `multiplicativity`: theta_f multiplicative; chi_f submultiplicative; N2 supermultiplicative (not upper bound)

**Exact checks + outcomes:**
- calibrate_fractional.json: theta_f LP primal=dual=2.5,3.5,9; chi_f 2.5,2.3333,4.5; vartheta matches closed forms
- C5^2 hard-core coefficient check: independent pairs 200 > 35 = [lambda^2] Z_C5^2 => supermultiplicative
- N1/N2 laws checked at statement level; FI-4 at best Theta<=theta (prior record consistent)

**Outcomes:** fractional clique cover = 3.5 wall (equals fractional Haemers/H_f(C7)=7/2; prior cycle21 A21.1); all entropy invariants theta-tight or lower-side; no strict improvement

**Verdict:** VALID / PROVED FRAGMENTS & REFUTATIONS, all collapsed/theta-tight; no new lead for strict branch

**Proof gaps:** FI-4 missing code-aware Shearer defect charge; N1 collapse; N2 refuted

**Prior-art note:** Shannon fractional packing = fractional Haemers on odd cycles; Marton/Korner graph entropy known theta/theta_f bounds; FI-4 prior open card; thread duplicates existing fractional-cover closures.

### A-W3-02 — VALID NEGATIVE SCREENS / CALIBRATION; no sub-theta invariant

**Pod:** `pod_a_algebraic/c7-a-w3`  
**Files:** `runs/phase0/pod_a_algebraic/agents/c7-a-w3/README.md`; `runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/gowers_analytic_screen.py`; `runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/tropical_valuation_rank.py`

**Claim:** O3 Gowers/analytic-rank screen: U^2 LP equals Delsarte theta^d exactly (C5 sqrt5, C7 theta, C5^2 5, C7^2 11.0069157); higher U^k do not vanish on max codes; level-1 analytic-rank bound C7 ~9.22 loose; not a spectral point (prior P4-10/W2-13). O4 tropical rank: C5 closed-neighborhood 0/inf rank 3, C7 5; random integer C5 min 4, C7 min 5; submultiplicativity tested on random 2x2 only (no violation), general proof open; integer >=5>theta.

**Laws checked:**
- `domain`: LAW_OK screens
- `normalization`: finite-level screens; analytic rank not multiplicative/subadditive in needed direction; tropical rank not proved submultiplicative
- `multiplicativity`: U^2 = theta^d tautological; higher-order no small-norm law; tropical submultiplicativity only numeric

**Exact checks + outcomes:**
- Gowers U^2 table values match Delsarte theta^d to 1e-12
- max codes have nonzero 3-APs (C7 {0,2,4} 3-AP; C5^2 code 25 ordered 3-APs vs random 9); no independence=>small U^k implication
- tropical ranks 3 (C5),5 (C7); both >=theta; no sub-theta even granting submultiplicativity

**Outcomes:** all screens collapse to theta or are coarse integer >=5; no strict improvement

**Verdict:** VALID NEGATIVE SCREENS / CALIBRATION; no sub-theta invariant

**Proof gaps:** tropical rank submultiplicativity general proof missing (not needed: value >=5>theta anyway)

**Prior-art note:** U^2 = Delsarte/theta; analytic rank of fitting tensor non-spectral (P4-10/W2-13); tropical rank prior exploratory; all closed/coarse.

### A-ROOT-01 — CONDITIONAL / VALID SYNTHESIS with listed definitional/scope corrections required; POD_REPORT bottom line accurate, four errata repeated there

**Pod:** `pod_a_algebraic (root LEDGER/BLOCKER/OBJECT)`  
**Files:** `runs/phase0/pod_a_algebraic/LEDGER.md`; `runs/phase0/pod_a_algebraic/BLOCKER.md`; `runs/phase0/pod_a_algebraic/OBJECT.md`; `runs/phase0/pod_a_algebraic/POD_REPORT.md`; `runs/phase0/pod_a_algebraic/POD_REPORT.json`; `runs/phase0/pod_a_algebraic/agents/c7-a-w5/outputs/part_b_verification.json`

**Claim:** Root LEDGER/BLOCKER synthesize pod results: no strict sub-theta invariant; strongest finite datum box-secant sqrt11<theta (not liftable); open directions box-secant power law, cyclotomic Fourier support, Schatten infimum, non-fitting tensor, entropy defect. OBJECT §0 still states homomorphism monotonicity law (M).

**Laws checked:**
- `synthesis`: matches my independent audit: no Pod A all-n proof; all closed above theta
- `OBJECT_law_M`: STILL WRONG at line 19 of OBJECT.md 12:59 update: homomorphism monotonicity direction C5->K3 refuted; must fix
- `LEDGER_A0`: integer obstruction row shorthand 'alpha=3, theta in (3,4)' insufficient; use OBJECT Lemma A (F(C7^2)<=F(C7)^2/Theta>3.25884)
- `LEDGER_W1-D_BLOCKER`: claims Schur-polynomial entrywise no-go 'proved'; audit finds Lemma 4.3 proof gap (c_{i0,j0}>0 unjustified), no counterexample found by LP degree<=7; soften to plausible/proof incomplete
- `LEDGER_W2-A`: claims coherent-configuration LP_C>=theta^n proved; prior F03-C1 only covers translation Schur rings, non-translation scope unproved (w2 README same overclaim)

**Exact checks + outcomes:**
- LEDGER/BLOCKER values match my calibration and audit on all closed objects
- POD_REPORT.md/json appeared 13:07:38 ET; bottom line matches (no breakthrough; exact collapses; finite box beat only)
- OBJECT.md 13:07 update STILL contains (M) homomorphism wording at line 19 and G27 minrank=7 wording
- POD_REPORT point 4 repeats incorrect shorthand 'integer F>=alpha => F(C7)>=4>theta (since alpha=3)' (needs Lemma A route); point 5 repeats coherent-configuration Delsarte scope overclaim and calls Schur-polynomial no-go proved despite Lemma 4.3 proof gap
- POD_REPORT claims 'Haemers minrank(G27)=7' from w5 part_b_verification: w5 JSON ranks the witness M=I-A (rank 7 over Q and mod 2,3,5,7,11) but this proves only minrank<=7; with alpha=6 lower bound is 6; equality not established by that certificate
- w5 part_b_verification.json C7^3 size-33 witness independently checked by me with own C7^3 adjacency builder: 33 coords, is_independent True, conflicts 0; w5's upper bound <=33 (slice trap 60760-vertex graph + transfer profiles) is a claimed exhaustive combinatorial certificate, not re-proved by me

**Outcomes:** root synthesis accurate on bottom line (no strict bound); needs four wording/scope fixes before final submission: OBJECT law M, A0 integer argument, W1-D lemma proof status, W2-A non-translation scope

**Verdict:** CONDITIONAL / VALID SYNTHESIS with listed definitional/scope corrections required; POD_REPORT bottom line accurate, four errata repeated there

**Proof gaps:** fix OBJECT §0 (M); replace A0 shorthand; soften W1-D proof claim; restrict W2-A to translation schemes

**Prior-art note:** LEDGER prior-art section says none repeats killed mechanism; my scan agrees except w1-audit's w4 d=1 re-derivation (prior killed) and w1/W2 calibration duplicates, all recorded.

## Prior-art duplication map (summary)

| mechanism | recorded_state | audit_consequence | sources |
| :--- | :--- | :--- | :--- |
| fractional Haemers over finite fields | H_f^F(C7)=7/2 all fields (cycle21 A21.1); H^F(C7)=4; W-01 type-refined failed uniform C5 | closed above theta; exact F2/F3/F5 probes reproduce single-copy values | research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md; research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md |
| Schatten-p fitting functional psi_p (d=1) | same object in gen17 Thm W25.3; W1_SPEC KT-SPEC-03: Cycle15 0<p<1 values 4.2153-7 all >theta, family killed | w4 d=1 re-exploration is a prior-art duplicate; upper psi_p(C7)<=3*2^p+1 | research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/wild/gen17_proposal.md; research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_SPEC.md |
| fractional/block Schatten G_p (d>=2) | not found in prior-art scan; closest Li O_p quantum spectral-mass (2.5/3.5 on C5/C7, numerically closed) | NEW live valid multiplicative family; no explicit matrix below theta; best explicit C7 upper 3.7512 at p=.1 via w4 clique-partition 3.5*2^p (limit 3.5 as p->0), all >theta | research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1B_OP_QUANTUM_TAX_AND_DIRECTED_SPECTRUM.md |
| PSD sign-rank / Box secant (Track H) | finite beats n<=2 (Phi_Box(C7^2)=11); n=3 r<=40 no beat; no all-n engine; closed as lead | lead Theta_box is capacity-closure restatement; finite beat prior; open all-n power law | research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/README.md; PLAN.md |
| Delsarte / Schrijver theta' / wreath association scheme / Schur rings | F03-C1: LP(A)>=theta'(C7^n)=theta^n for every translation Schur ring n>=4; matrix/operator Delsarte collapses to theta | w2 wreath LP=theta^n n=1..8 is calibration/duplication; arithmetic Fourier refinement gives only floor(theta^n) | research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md; research/08_open_exploration/2026-12-18_founding_lab/seats/matrix-delsarte.md |
| Lasserre / SOS finite levels | finite-level only; fixed-level Schrijver theta'=theta on C7 powers n>=4 | finite-level improvements are not Theta bounds | HANDOFF.md; memory/WORKING_STATE.md; F03-C1 |
| minrank / slice / partition rank | minrank(C7)=4 all fields, minrank(C7^2)>=12; universal higher-order partition rank collapses; slice rank dead | closed; w4 lowrank matrices corroborate minrank_C 3/4 | research/08_open_exploration/2026-12-19_haemers-minrank-stage38-continuous/README.md; ShannonC7/HigherOrderPartitionRank.lean; research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md K-09 |
| Q-valuation / translate rank / group algebra | char7_d1 group-ring/circulant study; R5 group-algebra autocorrelation; zero-support dead end; char7_d1 n=1 min=3 claim conflicts with exact min=5 | w3 negative barrier (q-2)^d; rate 5>theta for C7 (3>sqrt5 C5): no strict improvement | research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/README.md; research/08_open_exploration/2026-12-18_invention-first-blackboard/session1/round0/inventor-a.md |
| hypergraph conflict / fractional clique cover / kappa=alpha | fractional clique cover equals fractional Haemers (cycle21 A21.1) | w3 chi_f=3.5 closed above theta; kappa=alpha trivial non-multiplicative | cycle21_algebra.md |
| group-algebra / association-scheme / hypergraph bounds (new Pod A ideas) | this audit covers all Pod A files up to 12:51; no other new candidate found | see candidates below | runs/phase0/pod_a_algebraic/ |

## Bottom line

```json
{
 "n_candidates_audited": 23,
 "verdict_counts": {
  "REFUTED_or_proof_gap": [
   "A-LEAD-01 (nonpos variant)",
   "A-LEAD-04 (README shorthand)"
  ],
  "VALID_FRAGMENT_but_prior_art_or_closed": [
   "A-W4-01",
   "A-W1-01",
   "A-W2-01",
   "A-W3-01",
   "A-LEAD-03",
   "A-OBJ-01"
  ],
  "CONDITIONAL_live": [
   "A-W4-02 G_p",
   "A-LEAD-02 Theta_box",
   "A-W4-01 if treated as new"
  ],
  "CALIBRATION_ONLY": [
   "A-W4-03",
   "A-W5-01",
   "A-LEAD-05"
  ]
 },
 "only_live_pod_a_leads": [
  "A-W4-02 G_p(G)=inf_{d,M} ||M||_p^p/d fractional block Schatten family: valid multiplicative upper bound; no explicit matrix below theta yet (best 3.7512>theta at p=.1 (3.5*2^p); 3.5489 at p=.02; p->0 3.5); optimization over d>=2 open.",
  "A-LEAD-02 Theta_box(G)=liminf_n(1+r_+(G^{box n}))^{1/n}: valid capacity-closure; needs r_+(C7^{2k})<=11^k-1 for all k (open; prior Track H finite n=2 beat only)."
 ],
 "no_strict_proof": "Pod A produced no all-n proof of Theta(C7)<theta and no equality construction; all concrete numerical values are finite-level or above theta.",
 "object_fixes_requested": [
  "OBJECT.md \u00a70 law (M): homomorphism monotonicity is wrong direction (C5->K3 counterexample); use induced-subgraph monotonicity (otherwise L1.2) as the sufficient law.",
  "w2 README: 'H_A(G)<=H_A(G[U])' for induced subgraphs is reversed; should be H_A(G[U])<=H_A(G).",
  "w2 Theorem A: restrict to translation-invariant schemes/Schur rings (F03-C1); non-translation coherent-configuration extension unproved.",
  "w1 Lemma 4.3 entrywise-polynomial no-go: proof gap (c_{i0,j0}>0 not justified); LP degree<=7 found no counterexample; repair proof or soften claim.",
  "w4 README G_p/F_p table: current optimizer upper bounds are suboptimal; w4 now reports its own clique-partition bound G_p(C7)<=3.5*2^p (3.7512 at p=.1) and G_p(C5)<=2.5*2^p (2.6794 at p=.1), independently verified by me and tabulated in outputs/gp_c5_table.txt; random-start numbers 5.7-6.6 should be superseded.",
  "lead README integer-obstruction shorthand: OBJECT Lemma A gives correct version via Theta(C7)>3.25884 or F(C7^2)<=F(C7)^2, alpha(C7^2)=10.",
  "a-W1 02 script crash (kernel_lift_lp ValueError) unresolved; 03 PSD contraction lift C7^2 not strict (05 dual certifies no strict Q).",
  "OBJECT.md 12:59 update still has homomorphism law (M) at line 19: fix.",
  "LEDGER A0 integer row shorthand; W1-D 'no-go proved' overstates Lemma 4.3 (proof gap); W2-A non-translation coherent configuration scope unproved per F03-C1.",
  "G_p best explicit upper is w4 clique-partition 3.5*2^p (verified by me), tabulated in outputs/gp_c5_table.txt; use it rather than random-start values."
 ],
 "lemma_A_final_wording_confirmed": "OBJECT.md Lemma A: integer F>=alpha gives F(C7) in {3,4,...}; F(C7)=3 invalid as all-n bound because alpha(C7^2)=10>9 or Theta(C7)>=3.2588407547461085>3; hence F(C7)>=4>theta. CONFIRMED correct final wording (README shorthand should be replaced by this).",
 "G_p_answer": {
  "evidence": [
   "runs/phase0/pod_v_verify/c7-v-w5/outputs/gp_c5_table.txt",
   "runs/phase0/pod_v_verify/c7-v-w5/outputs/gp_c5_table.json",
   "runs/phase0/pod_v_verify/c7-v-w5/scripts/gp_c5_table.py"
  ],
  "C5": "G_p(C5) in [max(sqrt5,5^p), U_p]; best U_p = 2.5*2^p: 2.5349(.02), 2.5882(.05), 2.6794(.1), 2.8717(.2), 2.9730(.25), 3.5355(.5), 4.2045(.75), exact 5 (p>=1). G_p(C5)>=sqrt5 all p>0; p->0 limit candidate 2.5.",
  "C5sq": "G_p(C5^2) in [5, U_p^2]; best U_p^2 = (2.5*2^p)^2: 6.4257(.02), 6.6986(.05), 7.1794(.1), 8.2469(.2), 8.8388(.25), 12.5(.5), 17.6777(.75), exact 25 (p>=1); tensor identity U_p(C5^2)=U_p(C5)^2 exact.",
  "valid_p_range": "ALL p>0 satisfy the C5 gate G_p(C5)>=sqrt5 and G_p(C5^2)>=5; strict-improvement window only 0<p<1 (p>=1 gives G_p=n=5 / 25 exactly). Explicit d=2 upper bounds are >=sqrt5 for all tested p in [.02,2].",
  "C7_below_theta": "NO tested p in [.02,2.0] gives an explicit G_p(C7) upper bound below theta=3.317667207394096; best tested explicit upper = 3.5*2^p: 3.5489 at p=.02, 3.7512 at p=.1, 4.0204 at p=.2, 4.9497 at p=.5, exact 7 at p>=1; p->0 limit 3.5, still >theta."
 }
}
```

Full evidence: `README.md` (rubric, trap list, detailed audit log) and `outputs/` (stdout of every checker).
