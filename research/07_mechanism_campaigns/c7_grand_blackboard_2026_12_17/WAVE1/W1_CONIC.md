# W1-CONIC — Wave 1 seat memo: Conic Optimization, SOS and Proof Complexity

**Seat:** W1-CONIC · **Shared task:** task-10 · **Timeline:** tree tree-bba8c42c2ad1a828 / task w1-conic · **Wave:** 1 · **Date:** 2026-12-17
**Write scope:** this file only (research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_CONIC.md). No commit, no other file edits, no index writes.
**Corridor (unchanged):** 3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085. Both Theta<vartheta and Theta=vartheta are open.

## 0. One-screen summary

| Card | Frontier | Type / status | One-line claim |
|---|---|---|---|
| **W1-CONIC-01** | F2 | mechanism + theorem candidate; **CONDITIONAL** | KKT face–Schur stratification for the 49-variable G2 copositive gate: every proper support principal block is PD; G2 is equivalent to a finite family of 29-variable quadratic sign conditions on polyhedral regions. The naive single-Schur/low-rank route fails: A has 20 negative eigenvalues, the pseudoinverse Schur matrix has 19, and a natural one-branch line-search is off by 0.619471. |
| **W1-CONIC-02** | F3 | mechanism; **CONJECTURE** | Exact sign-flip parity-block decomposition of the level-3 Parrilo copositive SOS cone Gamma3: 2,869,685 degree-5 monomials split into 49 blocks of 1225, 18,424 blocks of 49, and 1,906,884 scalars; this defines proper sparse subcones (parity-1+5 candidate; parity-5-only killed by negative coefficients). |
| **W1-CONIC-03** | F5 | mechanism; **CONJECTURE** | Type-symmetric degree-T pseudoexpectation ("story") formulation of the theta-ceiling Conj L_infty, with a conic-dual formulation, an exact finite-n theta-face arithmetic kill, and an all-n proof-obligation/dual path to Theta<theta. |

**Theorem candidate:** TC-CONIC-1 = the face–Schur stratification theorem in W1-CONIC-01 (PROVED algebraically; its application to G2 is conditional on recorded exact branch facts and on a missing face-certificate lemma L-CONIC-1). No corridor move is claimed. No new multiplicative bound below theta is claimed anywhere in this file.

**First executable test actually run (cheap):** the deterministic NumPy probe in §6, /usr/bin/python3 /tmp/w1_conic_probe.py. Output: m_2(.60)=0.09325707016762995; min slack 0.006693728490704843; A_SS kernel 5.7e-17, next eig 0.096264535; A has 20 negative eigenvalues; pseudoinverse Schur C has 19 negative eigenvalues (eigmin -2.1157553); true QP value 0.011632499 vs one-branch line value 0.631103371, gap 0.619470872. A 100-sample Dirichlet x_T probe gave min h = 0.011446865 > 0. The probe did not kill G2.

**Cross-seat links (all two-way accepted by message; CRO to record edges):** W1-CONIC-01: W1-SPEC-01 (CITE-CONIC-SPEC-01), W1-NUM-01 (CITE-CONIC-NUM-01), W1-TCS-01 (CITE-TCS-CONIC-01), W1-TCS-02 (CITE-TCS-CONIC-02), W1-GAME-01 (CITE-CONIC-GAME-01). W1-CONIC-02: W1-REP-01 (CITE-REP-CONIC-01), W1-GEOM-01 (CITE-GEOM-CONIC-01), W1-GEOM-03 (CITE-GEOM-CONIC-03), W1-OPALG-01 (CITE-OPALG-CONIC-01). W1-CONIC-03: W1-IT-02 (CITE-IT-CONIC-01), W1-TENSOR-03 (CITE-TENSOR-CONIC-01), W1-WILD-01/02/03 (CITE-WILD-CONIC-2/1/3), W1-TCS-03 (CITE-TCS-CONIC-03), W1-TCS-01 (CITE-TCS-CONIC-04).

---

## 1. Reading receipt and workflow receipt

### 1.1 Required reading actually read (with ranges used)

- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1-38 (mission, corridor, non-negotiables, gates).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md:1-27 (frontier definitions after audit; F3 definition at line 8; P3 path and ledger correction at lines 17-23).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CROSSREF_PROTOCOL.md:1-235 (node/edge schemas; 3+2 link contract; Evidence Card fields; calibration quartet; no-orphan rule).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_SEAT_BRIEFS.md:1-197 (seat contract; W1-CONIC brief lines 105-110; full seat matrix).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:173-262 (C, E sections), 396-446 (K, L), 448-474 (holes and F1-F5), 475-495 (cross-category links); claim_ledger.seed.jsonl rows 1-38 read.
- memory/WORKING_STATE.md:1-80 plus targeted grep of G2/Gamma3/Lasserre/theta-rank state (lines 22-42, 392, 466, 522-564).
- research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:1-36; research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:1-119 (G2 object, candidate branch, K1/K2, negative probes); research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:1-45 (K2 failure, A41-1 closure, tau data); research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:1-40; research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:1-49; research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:1-24; research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:20-70; research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md:1-120; research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:60-101; research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:1-131; research/07_mechanism_campaigns/c7_discovery_lab/seats/ag1-tester.md:20-29.
- Secondary: research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:78-97 (K2 block decomposition); research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md:64-110 (pseudo-calibration target); research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat1/BEAT1_T34_1_LEVEL2_DECISION.md:160-194 (parity-block prior art, reviewer-suggested); research/05_exact_theta_stages/stage33_c7_exact_solution/phase2_track3/S33_C_FRITZ_K2_SPECTRAL.md:140-148.

### 1.2 Archive-search receipt (required before novelty claims)

Host note: the stock scripts/archive_search.py hard-codes /home/callard/shannon. On this macOS host I ran a read-only temporary copy with REPO_ROOT/DB_PATH/SCAN_ROOTS rewritten to the workspace and skip_sync=True (ensure_synced patched to a no-op). An initial unpatched invocation failed at the lock-mkdir step before reading or writing the index. I made no index writes. The Lead later reported an index repair; I did not use the unpatched script afterwards. Queries are recorded in each dup_check block (§2.11, §3.11, §4.11) and listed here in §1.2.

Queries run (stem strings; variants with/without "copositive", "SOS", "n=2"):
- copositive G2 49-variable Q_s m(s)J
- copositive Schur complement kernel support KKT slack
- copositive 49 variable support Schur complement global optimality
- Parrilo level 3 copositive sparse Gram symmetry
- Putinar Handelman multiplier copositive hierarchy
- proof complexity lower bound SOS Lasserre theta
- Chvatal cutting planes independent set C7^2
- Nullstellensatz degree independent set C7 square
- hyperbolicity cone copositive matrix certificate
- flat extension Lasserre exactness
- proof complexity sum of squares pseudoexpectation lower degree
- extended formulation semidefinite lift lower bound

Representative top hits (diagnostic, not a ban): 
- G2/49-variable search returns G2_BRANCH_VALIDITY_2026-12-17.md:32-36, PHASE4_SYNTHESIS.md:10-25, m1-global-cert/README.md:76-98; no earlier face–Schur stratification.
- Parrilo level-3 sparse search returns only level-2 block work (m1-global-cert/README.md:78-92; STAGE34 parity-block paper) and AMENDMENT_1.md:8; no level-3 parity-block counts.
- proof-complexity search returns only field-tcs-optimization.md:21-55,77-86,115-124 and zero substantive SOS-story work.
- Chvatal/CG search returns field-tcs-optimization.md:41-55; the CG rank-1 computation itself is W1-TCS-03 (external to this seat).
- Nullstellensatz search returns stage32/25 Slice-rank walls and stage15/seminar/pos2_ub_class6.md:17-25; no G2 use.

### 1.3 Local compute actually run

- Host: macOS workspace; /usr/bin/python3 with NumPy 2.0.2 for the main probe; /opt/homebrew/bin/python3.15 with NumPy 2.5.4 and a temporary cvxpy 1.9.4 / SciPy 1.18.1 install in /tmp/c7libs for an independent QP cross-check. CPU only, CUDA_VISIBLE_DEVICES unset/empty; no repo files other than this memo created.
- Scripts live only in /tmp/w1_conic_probe.py and /tmp/w1_conic_gamma3_counts.py; exact text is embedded in §6 so they can be recreated without this seat.
- No SDP was solved for W1-CONIC-02 or W1-CONIC-03. No corridor movement.

---

## 2. W1-CONIC-01 — KKT face–Schur stratification and the failure of single-Schur / low-rank-negative G2 certificates

### 2.1 Claim-node fields

- **claim_id / card_id:** W1-CONIC-01 / EV-W1-CONIC-01 · **seat:** W1-CONIC · **wave:** 1 · **date:** 2026-12-17
- **category:** E (convex/SOS/SDP hierarchies) + K (complexity/certificates) [also touches B]
- **frontier:** F2
- **type:** structural reduction + no-go diagnostic + theorem candidate; **status:** **CONDITIONAL** (the face–Schur theorem is PROVED; G2 application uses recorded exact branch facts and leaves missing lemma L-CONIC-1)
- **sign:** if L-CONIC-1 is certified, A_s in COP_49 ⇒ G2; no direct upper-bound-on-Theta sign is claimed (finite gate only)
- **invariant / sign:** the invariant is the Haynsworth inertia of the block split / the sign pattern of the face quadratics Q_I on R_I; observed A_s inertia (29 positive,20 negative), single pseudoinverse Schur C has 19 negative eigenvalues; sign target is Q_I >= 0 on each R_I. The KKT slack vector A_ST^T p is strictly positive (min .0066937).
- **statement (quantifiers):** Let s in [u1, .60], W_s = I_7 + s A(C_7), W_s^{⊗2}, A_s = W_s^{⊗2} - m_2(s) J_49, and let p_s be the recorded rational KKT branch point with support S (S_21 on [u1, s*], S_20 on [s*, .60]; at s=3/5, S_20, |S|=20, |T|=29). Assume (H1) A_s p_s >= 0 and p_s^T A_s p_s = 0; (H2) A_{S,S} is PSD and ker A_{S,S} = span(p_{s,S}). Then:
  1. (proper principal blocks) for every proper J subsetneq S, A_{J,J} is positive definite;
  2. (exact stratification) G2 holds, i.e. A_s in COP_49, iff for every nonempty I subseteq S with J = S \ I (and I=S treated as the face x_S=0), every x_T in R_+^{29} satisfying A_{J,J}^{-1} A_{J,T} x_T <= 0 has x_T^T Q_I x_T >= 0, where Q_I = A_{I∪T, I∪T} - A_{I∪T, J} A_{J,J}^{-1} A_{J, I∪T} (and Q_S = A_{T,T});
  3. (no naive shortcut) at s=3/5 the pseudoinverse Schur matrix C = A_{T,T} - A_{T,S} A_{S,S}^{+} A_{S,T} has 19 negative eigenvalues (eigmin -2.1157553, diagonal min -0.4851845), A_s has 20 negative eigenvalues (min -0.1785578), and the active-set QP value at one sample x_T is 0.011632499 versus 0.631103371 for the kernel-line formula; hence neither an unrestricted Schur complement nor that one-line branch proves G2.

- **why new after nearest prior:** G2_BRANCH_VALIDITY_2026-12-17.md:35 records only the natural Q_SS Schur complement (eigmin -2.116 -> not PSD) and concludes "No immediate small-copositive reduction from the natural block"; m1-global-cert/README.md:95-97 says G2 is exactly W_s^{⊗2}-m_2(s)J in COP; PHASE4:18 records K2 failure and the K2 dual obstruction. The face–Schur family Q_I (on the KKT support block A_SS), the proper-principal-block PD lemma, and the two numerical negative tests (19/20 negative eigenvalues; line-branch gap 0.619471) were not found in the archive. Independent reviewer W1-TCS: EXTENDS; W1-SPEC: EXTENDS (details §2.11).

### 2.2 Mechanism and formal content (theorem candidate TC-CONIC-1)

Let A = A_s, p = p_s, S = supp(p), T = S^c. Fix x_T >= 0 and consider the convex QP in x_S:

    h(x_T) := min_{x_S >= 0} (x_S, x_T)^T A (x_S, x_T).

Because A_SS >= 0 and ker A_SS = span(p) with p > 0, every proper principal submatrix of A_SS is strictly positive definite: if v^T A_JJ v = 0 for J subsetneq S, extend v by zeros; then A_SS v = 0, so v = c p; but coordinates in S \ J are zero and p > 0, hence c = 0.

For an active face I = S \ J (zeros exactly on I; J substack S) with I nonempty, A_JJ is invertible. The unconstrained minimizer on that face is

    x_J^*(x_T) = - A_JJ^{-1} A_JT x_T,

which is feasible on the face iff x_J^* >= 0 (equivalently A_JJ^{-1} A_JT x_T <= 0). The value at x_J^* is x_T^T Q_I x_T with Q_I as above. Conversely every feasible x_J^* gives a feasible x=(x_J^*, 0_I, x_T) with that value. At a minimizer with no zero in S, stationarity A_SS x_S + A_ST x_T = 0 holds; adding t p preserves the value (p^T(Ax)=0 on the stationary face) and reaches a boundary point with some zero, so a minimizing face with I nonempty always exists unless x_T=0 (where h(0)=0). This proves TC-CONIC-1: h(x_T) = min over feasible faces I of x_T^T Q_I x_T, and A in COP_49 iff h(x_T)>=0 for all x_T>=0.

Consequently the whole G2 question is equivalent to a finite family of at most 2^20-1 = 1,048,575 conic sign conditions: for each nonempty I subseteq S, certify Q_I >= 0 on the polyhedral cone R_I = {x_T >= 0 : A_JJ^{-1} A_JT x_T <= 0}. This is a new *exact* reduction (not a proof). The missing lemma L-CONIC-1 is a practical certificate for those face inequalities. Even the stronger sufficient condition "each Q_I is copositive on all of R_+^{29}" fails on the faces we sampled: for all 20 singleton active sets and 8 random multi-coordinate active sets, Q_I still had 20 negative eigenvalues (range of eigmin: -0.8 to -3146). Thus the region constraints are essential; one cannot replace the face family by global copositivity of each Q_I.

### 2.3 Formal correspondence (imported structure, not analogy)

Imported shared structure: parametric quadratic programming / active-set elimination and Kron reduction (electrical-network Schur complements + Haynsworth inertia).

- **OBJECT:** the face-indexed Kron-reduced quadratic forms Q_I = A_{I∪T,I∪T} - A_{I∪T,J} A_JJ^{-1} A_{J,I∪T} obtained by eliminating the active-set interior J = S\I; the feasible boundary region R_I is exactly the set where the eliminated flow x_J^* stays nonnegative.
- **POSITIVITY SIGN:** sign of the reduced quadratic form x_T^T Q_I x_T on its feasible cone R_I; the invariant is the Haynsworth inertia of the block split (we measure 20 negatives for A_s and 19 negatives for the single pseudoinverse Schur C); the KKT slack vector A_ST^T p (min 0.0066937) is a strict positive boundary source that invalidates dropping the active face.
- **COMPLEXITY:** 49 variables reduce to <= 2^20 - 1 faces of 29-variable quadratic sign tests; the exact QP oracle is 20-dimensional. The unrestricted one-branch Schur shortcut has 19 negative eigenvalues and is not a valid lower bound (the line-branch value 0.6311 is 54x the true 0.01163 at the recorded sample).
- **ARGUMENT SHAPE:** active-set partition + Schur/Kron complement + proper-principal-block PD lemma + Haynsworth inertia accounting; proof obligation becomes facewise sign certification.

### 2.4 Falsifiable consequence, kill test, minimal test, compute path

- **Falsifiable consequence:** a feasible point x >= 0 (equivalently a feasible pair (I, x_T in R_I)) with h(x_T) < 0 would refute G2 and therefore W1-CONIC-01's conditional claim. Conversely, for every nonempty I a rational PSD/SOS/S-lemma certificate of Q_I >= 0 on R_I would close G2 through the theorem.
- **Kill condition:** (i) any x in R_+^{49} with x^T A_s x < 0 (or h(x_T)<0) kills the G2 premise underlying the card; (ii) an error in the proper-principal-block or active-set proof kills TC-CONIC-1; (iii) a proof that the face conditions are not sufficient kills the reduction.
- **Minimal test (run):** deterministic NumPy probe /tmp/w1_conic_probe.py (§6.1); checks the exact recorded branch numbers directly. Expected recorded output is in §6.1. Pass: matches to displayed precision; observed values listed in §0. Any negative QP value would be a kill. Also 100 random Dirichlet x_T gave min h = 0.0114468653 (median .0204982, seed 7); no kill.
- **Compute path:** /usr/bin/python3 /tmp/w1_conic_probe.py, CPU only, <2 s; stdout is the evidence (no repo artifact). Optional cvxpy cross-check with /opt/homebrew/bin/python3 and /tmp/c7libs reproduces the QP sample 0.0116325 (difference 3.5e-9 vs PGD); solver-free eig computations reproduce all matrix numbers.
- **Cost estimate:** eigen/QP probe seconds; full 2^20-face certificate is not attempted and has no arbitrary cap; after symmetry/W1-SPEC structure one expects far fewer inequivalent faces (not computed here).

### 2.5 Path to Theta (explicit, honest)

A finite G2 proof alone does **not** move the corridor. The exact chain is recorded in C1_N2_CERTIFICATE.md:38 and BEST_BET.md:10: G2 makes the n=2 exact Sturm/positivity certificate C1(2,s)>0 unconditional; the all-n response–Dirichlet inequality C1(n,s)>=0 (C7-HIST-019, CONJECTURE) plus the uniform entropy floor SP (open) plus the proved (P3) would yield Theta<theta (PHASE5_SYNTHESIS.md:15 records the quantified obligation and the conditional numerical bound Theta <= 3.31075 at s0=.60 from c=Delta_3(.60)=.132092). The face–Schur mechanism supplies a template for the all-n object — the KKT support must be eliminated on active faces rather than by a single Schur complement — but the all-n version is missing. Separately, AG-1 (theta-rank README:45-58) says tau(n)=2 i.o. implies Theta=L_2>=3.272085; G2 is the n=2 gate only. **No unconditional Theta <= 3.2588407547 or Theta<theta claim is made here.**

### 2.6 Assumption ledger

| # | assumption | status / evidence | breaks if |
|---|---|---|---|
| A1 | s in [u1, .60] lies on the recorded rational two-phase branch with supports S21/S20 and p_S = m W_SS^{-1} 1 | NUMERICAL + exact Sturm bookkeeping for branch validity (G2_BRANCH_VALIDITY:14-29); at s=.60 exact rational candidate | branch validity fails; then use the recorded exact Sturm branch instead |
| A2 | at s=.60, A_SS >= 0, ker A_SS = span(p), p>0, and A_s p >= 0 | numerical checks: Ass eigen 5.7e-17 then 0.0962645; p_min 0.00227678; min(Ap) -2.1e-17, slack min 0.0066937 | any negative Ass eigen or negative Ax vector |
| A3 | proper principal A_JJ for J subsetneq S is PD | PROVED from A2 and p>0 (Lemma 1) | a nonzero null vector with support in a proper J |
| A4 | active-set exclusion of I=empty uses stationarity plus kernel line | PROVED: any stationary interior point can be shifted by p to a boundary zero with same value | a nonstationary interior minimizer (impossible for convex QP on face) |
| A5 | L-CONIC-1: each Q_I >= 0 on R_I | OPEN; not proved; sampled Q_I are globally indefinite | a feasible (I,x_T in R_I) with x_T^T Q_I x_T<0 ⇒ G2 false |
| A6 | all-n C1 and SP for path_to_theta | OPEN (C7-HIST-019 CONJECTURE; BEST_BET:10; PHASE5:15) | a counterexample to C1 or SP |
| A7 | theta = vartheta(C7) formula and corridor | PROVED baseline (C7-HIST-001, C7-HIST-005) | soundness failure only |

### 2.7 Historical backlinks (>=3; exact substring quoted, two distinct files)

1. **research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:35** — "Support/outside Schur route: A_SS=Q_SS−mJ has eigmin≈0 (p direction), eigmax2.73; on tangent H=1−perp its eigmin≈4e−16. Q_SS Schur complement on outside has eigmin −2.116 → not PSD. No immediate small-copositive reduction from the natural block." — relation: extends/nearest prior; target_status: NUMERICAL.
2. **research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:96** — "W_s^{⊗2}−m₂(s)J ∈ COP  (copositivity), or (after K2) the SOS condition of §4;" — relation: extends; target_status: NUMERICAL.
3. **research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:18** — "No level-2 SOS certificate exists for m>~.0931223; the K2 dual pseudo-moment is the exact obstruction (not a realizable measure)." — relation: requires (K2 failure calibrates the G2 gate); target_status: NUMERICAL.
4. **research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:33** — "s>u₁: λ_min(W)=−.01926/−.09747/−.17856 at .56/.58/.60 (20 negative eigenvalues), so neither W nor W−mJ is PSD; the convex endpoint argument stops at u₁." — relation: extends; target_status: NUMERICAL.
5. **research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38** — "**Conditional on G2**: the rational branch is the recorded KKT candidate; global optimality of this n=2 branch is still open (K2 SOS gap $1.35×10^{-4}$ at .60)." — relation: requires (path_to_theta); target_status: CONDITIONAL.

### 2.8 Cross-seat links (all accepted by target seat; two-way)

| cite_id | target claim | target seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-CONIC-SPEC-01 | W1-SPEC-01 | W1-SPEC | extends | accepted | rank-r inertia-constrained Schur certificate is the certificate branch adjacent to the face–Schur stratification; W1-SPEC used the natural Schur failure as prior |
| CITE-CONIC-NUM-01 | W1-NUM-01 | W1-NUM | extends | accepted | Hasse-norm relaxation of the Delsarte face sits in the same F2-adjacent relaxation ladder |
| CITE-CONIC-GAME-01 | W1-GAME-01 | W1-GAME | extends | accepted | W1-GAME-01's equilibrium/KKT LP-dual collapse to -m shows only a nonconvex/product copositive-SOS certificate can close G2; this card is the 49-variable G2 copositive/face–Schur side |
| CITE-TCS-CONIC-01 | W1-TCS-01 | W1-TCS | extends | accepted | W1-TCS-01's PROVED Pólya/Handelman coefficient-positivity no-go calibrates this G2 card |
| CITE-TCS-CONIC-02 | W1-TCS-02 | W1-TCS | extends | accepted | W1-TCS-02's rational KKT interval branch-and-bound is the non-SDP alternative attacked by the same G2 gate |

### 2.9 Calibration quartet

- **C5 — N/A (reason):** W1-CONIC-01 is a C7 n=2 finite copositivity reduction, not a multiplicative graph functional and not an upper bound on Theta(C5). It must not be read as Theta(C5)<sqrt(5). If the face–Schur method is later made a general graph-bound engine, the Gate G1 test (Theta(C5)=sqrt(5), alpha(C5^2)=5, keyed-flat C5^4 size 25) is mandatory and was not run.
- **G27 — N/A (reason):** C7-specific n=2 copositive statement; no all-n bound. If generalized, G27 must separate 7<9; not tested.
- **vacuity / MH-1 — PASS:** the condition is non-tautological: A has 20 negative eigenvalues, the single Schur C has 19 negatives, the KKT slack is strictly positive (0.0066937), and a random feasible x_T with a wrong one-branch formula gives 0.6311 vs true QP 0.01163. Uniform/trivial objects do not satisfy the exact face-stratification hypothesis. No exchangeable-consistency (MH-1) structure is used; C7-HIST-021 is REFUTED and not resurrected.
- **prior-art — PASS:** all searches and 5 exact backlinks above; W1-TCS/W1-SPEC independent dup reviews (EXTENDS, not duplicate).
- Extended controls: W32.3 N/A (not a multiplicative Phi); G0/A38-3 N/A (no empirical zero-conflict code claim); C5^4 not triggered.

### 2.10 Dependencies, grader, evidence, status

- **depends_on:** recorded G2 branch candidate (G2_BRANCH_VALIDITY:14-29; NUMERICAL/EXACT branch facts); C7-HIST-005 (theta, PROVED); C7-HIST-019 (C1, CONJECTURE) for path_to_theta only. L-CONIC-1 is OPEN.
- **grader:** independent Verification Lead with W1-SPEC re-run of the eigen/QP probe; author does not grade own numeric identity. W1-SPEC gave duplicate verdict EXTENDS.
- **evidence:** /tmp/w1_conic_probe.py stdout (§6.1) and optional cvxpy cross-check; no committed artifact. Independent replication recommended by re-running the embedded script.
- **novelty:** candidate; independent reviewer W1-TCS verdict EXTENDS; W1-SPEC EXTENDS.
- **decision:** draft; **admission:** PENDING CRO.

### 2.11 dup_check block (author-filled; independent reviewer named)

- queries: "copositive G2 49-variable Q_s m(s)J"; "copositive Schur complement kernel support KKT slack"; "copositive 49 variable support Schur complement global optimality"; "support/outside Schur route"; "KKT face Schur stratification copositive"; "low-rank negative spectral hyperbolicity G2".
- hits: G2_BRANCH_VALIDITY_2026-12-17.md:35; m1-global-cert/README.md:95-97; PHASE4_SYNTHESIS.md:18; m1-global-cert/README.md:33; C1_N2_CERTIFICATE.md:38.
- object_key: "49x49 copositive G2 slack | PSD/face sign | 49->29 active-face QP | KKT support, proper principal PD, facewise Schur + inertia diagnostics".
- aliases: "KKT support–slack Schur envelope"; "face–Schur stratification"; "active-set Kron reduction of G2"; "49-variable copositive gap"; "K2-obstruction".
- nearest_prior: G2_BRANCH_VALIDITY:35 (natural Q_SS Schur fails); m1-global-cert:95-97 (COP equivalence); PHASE4:18 (K2 obstruction); W1-SPEC-01 (adjacent rank-r Schur card).
- reviewer: W1-TCS (primary; verdict EXTENDS; message 2026-12-17); W1-SPEC (corroborating; EXTENDS).
- verdict: EXTENDS; merge_into: null.

---

## 3. W1-CONIC-02 — Level-3 Parrilo Gamma3: exact parity-block decomposition and proper sparse subcones

### 3.1 Claim-node fields

- **claim_id / card_id:** W1-CONIC-02 / EV-W1-CONIC-02 · **seat:** W1-CONIC · **wave:** 1 · **date:** 2026-12-17
- **category:** E + G (representation/character block decomposition)
- **frontier:** F3
- **type:** structural decomposition (PROVED combinatorial block count) + sparse-subcone conjecture; **status:** **CONJECTURE** (membership is open; block decomposition is proved here by elementary character averaging)
- **sign:** if A_s in a sparse subcone of Gamma3, then A_s in COP_49 (sufficient) ⇒ G2 ⇒ finite path only; no direct Theta bound. If a sparse subcone is infeasible, a dual witness tells us which parity block is necessary.
- **invariant / sign:** the invariant is the exact character-block dimension identity 2,869,685 = 60,025 + 902,776 + 1,906,884 and the PSD sign of the parity blocks G_i, G_T and scalars c_U; the sparse subcone is a strict inclusion sign (zero blocks).
- **statement (quantifiers):** Let M be a symmetric 49x49 matrix, P_M(x) = (sum_{i=1}^{49} x_i^2)^3 * sum_{a,b=1}^{49} M_{ab} x_a^2 x_b^2 (homogeneous degree 10 in 49 variables), and Gamma3 = {M : P_M is a sum of squares of degree-5 polynomials}. For the sign group (Z_2)^49 and the degree-5 monomial space, the parity (support-of-odd-exponents) decomposition is exact: 2,869,685 = 60,025 + 902,776 + 1,906,884 degree-5 monomials, with blocks of sizes 49 copies of 1225, 18,424 copies of 49, and 1,906,884 copies of 1. After sign-flip averaging, M in Gamma3 iff there exist PSD matrices G_i (1225x1225, i=1..49), G_T (49x49, T subset [49], |T|=3), and scalars c_U >= 0 (|U|=5) such that P_M equals the corresponding block SOS. The first sparse subcone test is Gamma3^[1,5] (all G_T = 0; only the 49 blocks of order 1225 plus 1,906,884 nonnegative scalars): is A_s in Gamma3^[1,5] for s in [u1,.60]? (CONJECTURE, untested).
- **quantity at stake:** whether a level-3 SOS certificate for G2 exists and whether it can be found without the 18,424 parity-3 blocks. K2 (level-2) already fails by 1.35e-4 at s=.60; K3 is the next gate (PHASE4:18).

### 3.2 Mechanism and formal content

Sign-flip averaging is exact for an SOS certificate: if P_M is a sum of squares, averaging the Gram matrix over (Z_2)^49 preserves P_M and PSD-ness and kills every pair of monomials with different sign characters. A degree-5 monomial x^alpha (|alpha|=5) has parity vector pi(alpha) in {0,1}^49 with odd Hamming weight ≤5. The possible parity supports are:

- |pi|=1: monomials x_i * y^beta with y_j = x_j^2 and |beta|=2: 49 * C(50,2) = 60,025 monomials, in 49 blocks of size 1225.
- |pi|=3: x_i x_j x_k * y_l: C(49,3) * 49 = 18,424 * 49 = 902,776 monomials, in 18,424 blocks of size 49.
- |pi|=5: squarefree x_i x_j x_k x_l x_m: C(49,5) = 1,906,884 monomials, in 1,906,884 blocks of size 1.

The sum is exactly C(49+5-1,5)=C(53,5)=2,869,685. The block SOS form is

    P_M(x) = sum_i (x_i y)^T G_i (x_i y)
             + sum_{|T|=3} (x_T y)^T G_T (x_T y)
             + sum_{|U|=5} c_U x_U^2,

with G_i >= 0, G_T >= 0, c_U >= 0 (the notation x_i y means the vector of the 1225 monomials x_i y^beta). Conversely any such blocks give an SOS of P_M. Sign-flip averaging preserves PSD, so this is an exact parametrization of Gamma3, not a restriction.

**Proper sparse subcones.** Gamma3^[1] := G_T=0 and c_U=0 (49 blocks of 1225; 36,795,325 scalar PSD parameters before translation symmetry); Gamma3^[1,5] := G_T=0 (49 blocks 1225 plus 1.9M nonnegative scalars; 59,364,725 scalar PSD parameters before symmetry); Gamma3^[5] := only c_U >= 0. Each is a proper subcone of Gamma3 and a certificate in any of them proves copositivity of A_s (hence G2). The smallest one, Gamma3^[5], is already **killed**: the coefficient of the squarefree y_T term in P_{A_s} is negative for 1,098,090 of the 1,906,884 5-sets (positive for 808,794; e.g. T=(0,1,3,5,14) gives -1.9954242100577964). Thus the c_U-only LP cannot work. The next sparse target is Gamma3^[1,5].

**How to compute the sparse target.** For exact verification, the targeted SDP is: variables G_i PSD (49 blocks of 1225), c_U>=0, and linear coefficient equations matching P_{A_s} in the 2,869,685-degree-5 monomial basis; after translation (Z_7)^2 and W1-REP's D7 wr S2 Wedderburn reduction the number of independent variables is much smaller (W1-REP-01 is the representation-level companion; we did not recompute its blocks). The full Gamma3 problem is beyond current resources without that reduction: 36.8M PSD scalar parameters in the parity-1 sector alone before group averaging. Cost estimate: a dense naive SDP is not feasible; a reduced block SDP is the point of the sparse subcone proposal. No SDP was solved here.

### 3.3 Formal correspondence (imported structure, not analogy)

Imported shared structure: representation theory / character decomposition of a permutation representation (Schur's lemma; Shor's symmetry reduction for SOS).

- **OBJECT:** the degree-5 homogeneous polynomial space V_5 = Sym^5(R^49), decomposed by the sign-group characters pi into V_pi = {monomials with parity pi}; the Gram matrices G_pi are the commutant blocks PSD on V_pi.
- **POSITIVITY SIGN:** each G_pi is PSD; the sparse-subcone hypothesis zeroes selected character blocks. The invariant is the exact dimension identity 2,869,685 = 60,025 + 902,776 + 1,906,884 and block sizes (1225,49,1).
- **COMPLEXITY:** replaces the reported pair-orbit counts (9.2M/2.08B/9.28B in AMENDMENT_1:8, lead-supplied, not established here) with 49 PSD blocks of order 1225 plus 18,424 blocks of 49 plus diagonals; permutation reduction still descends from W1-REP's D7 wr S2 commutant.
- **ARGUMENT SHAPE:** character averaging kills cross-parity Gram entries; sparse subcone inclusion = dropping blocks; test by SDP feasibility or by a dual pseudo-moment on the omitted blocks.

### 3.4 Why new after nearest prior

The level-2 Parrilo K2 block decomposition was already computed: (Sigma y)^2 (y^T M y) splits into parity-0 (Q, 1225x1225), parity-{i,j} (H_ij, 49x49), and parity-4 (c, one nonnegative scalar per 4-orbit) pieces (m1-global-cert/README.md:78-83). No archive entry gives the level-3 degree-5 parity blocks, their exact dimensions, or the sparse subcone Gamma3^[1,5]; AMENDMENT_1.md:8 supplies only the Gamma3 definition and lead-computed orbit counts (not archive-established). Independent reviewer W1-TCS: NOVEL; W1-SPEC: EXTENDS (no exact duplicate; prior level-2 parity work only).

### 3.5 Falsifiable consequence, kill test, minimal test, compute path

- **Falsifiable consequence:** (i) a rational/verified SOS decomposition of P_{A_s} with only the 49 parity-1 blocks plus parity-5 scalars (i.e. A_s in Gamma3^[1,5]) proves G2; (ii) a dual certificate for infeasibility of that restricted SDP at s=.60 tells us parity-3 blocks are necessary; (iii) if the restricted SDP is feasible and we extract exact rational coefficients, G2 closes without K3's full 18,424-block cost.
- **Kill condition:** a verified feasible solution of the restricted SDP whose coefficient residual is <=1e-9 and whose PSD blocks have min eig >= -1e-9 would prove A_s in Gamma3^[1,5] only after exact rational verification; an alternative kill is a dual-feasible witness proving A_s not in Gamma3^[1,5] at s=.60 (then the sparse conjecture dies and one must return to the full Gamma3 or non-SOS methods). The parity-5-only subcone was already killed by negative squarefree coefficients (above).
- **Minimal test:** build the Gamma3^[1,5] SDP at s=3/5 after W1-REP symmetry reduction; expected first output is a primal/dual bracket (a finite SDP, not an all-n statement). Cost: requires the reduced blocks; naive 36.8M scalar parameters is impractical. Not run in Wave 1 (no cvxpy SDP attempted; available cvxpy was used only for the G2 QP cross-check).
- **Compute path:** parity-count script /tmp/w1_conic_gamma3_counts.py (§6.2) reproduces 2,869,685 = 60,025 + 902,776 + 1,906,884 and the scalar parameter counts; the full SDP path is specified but not executed. Artifact: stdout only.

### 3.6 Path to Theta

The immediate conditional path is the same finite G2 gate as W1-CONIC-01: Gamma3 membership for A_s ⇒ G2 ⇒ C1(2,s) unconditional ⇒ only finite n=2 progress. Beyond that, the same parity/character block methodology is the conic side of a level-3 Lasserre type-limit computation (AG-1: L_3<theta, MECHANISM_CARDS.md:72-78). If an n-uniform level-3 type-limit SDP were to give L_3<theta, then Theta <= L_3 < theta directly (AG-1 C2; theta-rank README:58); however Gamma3 membership for the single 49x49 n=2 matrix does not imply L_3<theta. **We separate the finite G2 gate from the asymptotic L_3 claim; no false path is claimed.** The exact theta-rank blocker remains: tau(3) is blocked by the 15,444^2 complex block (theta-rank README:22-25; PHASE4:25), and tau data stay (2,3,>=3,>=3).

### 3.7 Assumption ledger

| # | assumption | status / evidence | breaks if |
|---|---|---|---|
| B1 | Gamma3 = {M : (sum x_i^2)^3 sum M_ab x_a^2x_b^2 in SOS}, as fixed by AMENDMENT_1.md:8 | definition fixed by brief | protocol changes definition |
| B2 | sign-flip averaging gives exact block diagonalization by parity classes | PROVED (character orthogonality); dimensions checked by script | a nonzero cross-parity Gram entry survives averaging (impossible) |
| B3 | degree-5 monomial counts 60,025 / 902,776 / 1,906,884 | PROVED/computed (C(50,2)*49, C(49,3)*49, C(49,5)); sum C(53,5) | arithmetic error or sign group mis-specified |
| B4 | sparse subcone Gamma3^[1,5] is a proper subcone of Gamma3 | PROVED by inclusion (zero blocks) | blocks not actually omitted |
| B5 | Gamma3^[5] is dead | COMPUTED: 1,098,090 negative squarefree coefficients out of 1,906,884, example min -1.9954242100577964 | coefficient formula wrong (formula independently checked against direct P_A evaluation in a small test; derivation in §6.2) |
| B6 | A_s in Gamma3^[1,5] at s=.60 | OPEN CONJECTURE; no SDP run | dual witness or exact rational check |
| B7 | full Gamma3 block sizes before symmetry | counted; no reduction claimed | representation reduction changes variables |

### 3.8 Historical backlinks (>=3; exact substring quoted, two distinct files)

1. **research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md:8** — "F3 Gamma3 restricted symmetry. Definition: Parrilo level-3 copositive SOS lift, polynomial (sum_i x_i^2)^3 * sum_ab M_ab x_a^2 x_b^2 in SOS (degree 10)." — relation: defines target; target_status: DEFINITION (lead-defined).
2. **research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:83** — "The three pieces are exactly the parity-0 / parity-{i,j} / parity-4 blocks of the sign-flip-invariant quartic SOS (e.g. x_i³x_j·x_i x_j x_k² ↔ y_i y_j·y_k y_l)." — relation: extends (nearest prior K2); target_status: NUMERICAL.
3. **research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md:23** — "Fourier blocks ≈15,444² complex (3.8 GB per block) — out of reach" — relation: requires (tau(3) blocking); target_status: NUMERICAL.
4. **research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:18** — "Next gate: K3 (degree 10/12) or a non-SOS argument. K3 value is unknown (3.5e−5 extrapolation is unfounded)." — relation: extends; target_status: NUMERICAL.
5. **research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:36** — "So G2 still needs the full copositive certificate; next = exploitable SPN/Γ3 or low-rank spectral copositive search." — relation: extends; target_status: NUMERICAL.
6. **research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:72** — "The exact n=3 translation-state count is $K=15,444$ (20 χ-orbits, 65 isotypic blocks, largest 15,444²)" — relation: context; target_status: CONJECTURE.

### 3.9 Cross-seat links (all accepted)

| cite_id | target claim | target seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-REP-CONIC-01 | W1-REP-01 | W1-REP | extends | accepted | W1-REP-01 is the Wedderburn block reduction of the invariant Gamma3 degree-5 Gram module; our parity blocks are the character side of that commutant |
| CITE-GEOM-CONIC-01 | W1-GEOM-01 | W1-GEOM | extends | accepted | 3-point harmonic recoupling / level-3 moment positivity is the adjacent F3 cone |
| CITE-GEOM-CONIC-03 | W1-GEOM-03 | W1-GEOM | calibrates | accepted | harmonic-moment defect is the geometric calibration of the same degree-3 positive cone |
| CITE-OPALG-CONIC-01 | W1-OPALG-01 | W1-OPALG | calibrates | accepted | theta-body / SOS ceiling context for Gamma3 hierarchy |

### 3.10 Calibration quartet

- **C5 — N/A (reason):** Gamma3 is a C7²/G2-specific SOS cone; no multiplicative bound on C5 is claimed. If the sparse-subcone solver is run in general, its C5² calibration (must return value >=5; alpha(C5²)=5=theta(C5)²) is mandatory; not run here.
- **G27 — N/A (reason):** C7-specific finite n=2 matrix. Any all-n generalization must separate G27 (must not return 9); not tested.
- **vacuity / MH-1 — PASS:** the parity decomposition is exact; parameter counts are non-tautological; Gamma3^[5] was explicitly killed by 1,098,090 negative coefficients; no exchangeable θ-design/MH-1 claim is involved.
- **prior-art — PASS:** exact searches and backlinks; prior only K2 parity blocks and AMENDMENT's definition; independent reviewers: W1-TCS NOVEL, W1-SPEC EXTENDS.

### 3.11 dup_check block

- queries: "Parrilo level 3 copositive sparse Gram symmetry"; "parity block decomposition Gamma3 level-3 Parrilo"; "Gamma3 sparse subcone parity-1"; "degree 5 monomial parity blocks level 3 copositive SOS"; "sign-flip parity block SOS degree 5".
- hits: m1-global-cert/README.md:78-83 (K2 parity pieces); stage34... BEAT1_T34_1_LEVEL2_DECISION.md:164-194 (K2 parity blocks); stage33...S33_C_FRITZ_K2_SPECTRAL.md:140-148; AMENDMENT_1.md:8.
- object_key: "level-3 Parrilo Gamma3 | PSD parity blocks | 49x1225 + 18424x49 + 1906884x1 | sign-flip character decomposition + sparse subcone test".
- aliases: "Gamma3 sparse subcone"; "degree-5 parity block SOS"; "level-3 copositive SOS hierarchy".
- nearest_prior: K2 parity-0/2/4 decomposition (phase3 m1-global-cert); AMENDMENT_1 Gamma3 definition; W1-REP-01 representation reduction.
- reviewer: W1-TCS (NOVEL), W1-SPEC (EXTENDS).
- verdict: NOVEL for the block-size/subcone mechanism; merge_into: null.

### 3.12 Dependencies, grader, evidence, status

- **depends_on:** AMENDMENT_1.md:8 (definition); G2_BRANCH_VALIDITY (branch data, NUMERICAL); W1-REP-01 (representation block reduction, CONJECTURE/provider); C7-HIST-019 only for path_to_theta. No proved dependency of the block count.
- **grader:** Verification Lead; W1-REP independent re-check of the Wedderburn block counts; author not grader.
- **evidence:** /tmp/w1_conic_gamma3_counts.py stdout (§6.2); no SDP evidence. **status:** CONJECTURE; **decision:** draft.

---

## 4. W1-CONIC-03 — Type-symmetric degree-T pseudoexpectation ("story") for the theta-ceiling

### 4.1 Claim-node fields

- **claim_id / card_id:** W1-CONIC-03 / EV-W1-CONIC-03 · **seat:** W1-CONIC · **wave:** 1 · **date:** 2026-12-17
- **category:** E (conic dual/Lasserre) + K (proof complexity), with D adjacency
- **frontier:** F5
- **type:** proof-object / mechanism speculation; **status:** CONJECTURE
- **sign:** a feasible type-symmetric pseudoexpectation family with value >=(theta-eps)^n for every fixed T proves L_T=theta (conic no-go, not a corridor move); a failed story with a dual SOS certificate at some T gives L_T<theta ⇒ Theta<theta.
- **invariant / sign:** the invariant is the PSD moment matrix / Lasserre dual value L_T versus theta; positive sign = feasible PSD pseudoexpectation with objective >=(theta-eps)^n; negative sign = a dual SOS certificate with value <=theta-eps. The finite-n theta-face arithmetic invariant is 10.01098/49 = 0.2043057 < theta^2/49 = 0.2246309.
- **statement (quantifiers):** Let L_T := lim_n Las_T(C_7^n)^{1/n} (exists by supermultiplicativity+Fekete; theta-rank README:45-58), and Conj L_infty be L_T=theta for every fixed T. A type-symmetric story at degree T is a family of real numbers m_gamma(n) indexed by Aut(C7^n)=D7 wr S_n orbit types gamma of monomials prod_{v in S} x_v with |S|<=T, given by rational functions of the type-count vector (or of n for fixed n-types), such that for all n>=n0: (i) the moment matrix (m_{gamma triangle delta}) is PSD; (ii) edge/Boolean moment identities hold (m on edges=0, x_v^2=x_v, E[1]=1); (iii) sum_v m_{{v}} >= (theta-eps)^n. Story(T): such a family exists for every eps>0. Claim under test: Story(T) holds for every fixed T (equivalent to Conj L_infty by conic duality).
- **quantifier scope:** all n>=n0, every fixed T; a finite-n SDP value is NOT a story (does not decide the limit; WALL_AUTOPSY:28 / S41-1).

### 4.2 Mechanism and formal content

A pseudoexpectation is a linear functional on degree <=T polynomials that is nonnegative on squares. The Lasserre dual optimum equals the maximum value of a pseudoexpectation. If for every T and eps there is a pseudoexpectation of degree T with value >=(theta-eps)^n for all large n, then Las_T(C7^n)>=(theta-eps)^n for all large n; since Las_T(C7^n)<=theta^n, L_T=theta. Conversely L_T=theta supplies such pseudoexpectations eventually.

Why type symmetry: averaging a pseudoexpectation over Aut(C7^n) (an SDP, convex) preserves feasibility and value. For fixed T, the number of orbit types of monomials of degree<=T grows only polynomially in n (for T=2 the local pair-type alphabet is 25 at B1; for T=3, the n=3 B3-lift has 2925 pair-type classes and 862,924 triple-type classes, ag1-tester:24; only types actually used matter). The proof-complexity "story" method (cf. field-tcs-optimization:21-37, FTC-1) proposes to guess these orbit moments as simple rational functions of the type counts and verify the PSD inequalities symbolically for all n, rather than solving a separate n-dependent SDP for each n.

Cheap arithmetic knock-out of the naive θ-face ansatz: at n=2, the Aut-averaged uniform θ-face first moment would be y_v = theta^2/49 = 0.22463093263302317. The recorded level-2 Lasserre upper bracket is Las_2^+(C7^2) <= 10.01098 (theta-rank README:88), i.e. <= 10.01098/49 = 0.20430571428571428 per vertex, strictly below 0.2246309. Hence no degree-2 pseudoexpectation has that uniform first moment at n=2. The story must be genuinely n-dependent (and much less than theta/7 per vertex at n=2), so a constant first-moment ansatz is dead. This is a calibration fact, not a proof of L_2<theta (L_T is an asymptotic limit and the n=2 value need not meet theta^2).

The central open lemma L-CONIC-3 is: produce the type-level rational-function moments for some T (starting T=2) with PSD moment matrix for all n, value >=(theta-eps)^n. A positive outcome proves Conj L_infty (a no-go for all fixed-level SDPs); a negative outcome at some T (a dual SOS certificate proving Las_T(C7^n) <= (theta-eps')^n for all large n) proves Theta <= L_T <= theta-eps' < theta (AG-1 C2). Thus the story mechanism is explicitly two-sided.

### 4.3 Formal correspondence (imported structure, not analogy)

Imported shared structure: proof complexity of sum-of-squares / Lasserre pseudoexpectations; the "symmetric story" method.

- **OBJECT:** a degree-T pseudoexpectation E_n on the Lasserre moment algebra of C7^n, Aut-invariant, encoded by orbit-type moments m_γ(n); the "story" is a rational-function assignment of these type moments.
- **POSITIVITY SIGN:** E_n[f^2]>=0 for deg f<=T (PSD moment blocks), Boolean/edge identities, and large objective E_n[sum_v x_v] >= (theta-eps)^n; equivalently the dual of Las_T. Failure with a dual SOS certificate gives L_T<theta.
- **COMPLEXITY:** 7^n vertices reduce to polynomial-in-n orbit-type counts (T=2: 25 local pair types; T=3 n=3: 2925 pair-type + 862,924 triple-type classes; the full level-3 moments have |S|<=6 and 15,444 states) — a proof object of polynomial type size, not a 7^n-vector.
- **ARGUMENT SHAPE:** symmetric SOS "story" / index-degree method: guess rational functions of type counts, verify polynomial identities in n; dual certificate if impossible. It is a non-SOS (proof-side) approach only in the sense that its object is the dual pseudoexpectation, not the moment-SDP value.

### 4.4 Why new after nearest prior

FTC-1 in field-tcs-optimization.md:21-37 is an [Idea]/[Conjecture] scout proposing the D7 wr S_n-symmetric degree-T pseudoexpectation story for Conj L_infty; MECHANISM_CARDS.md:89 records "FTC-1 symmetric SOS stories ... no finite test beyond calibration." This card is the conic seat's formal dual formulation, adds the exact type-count accounting, the theta-face arithmetic kill at n=2 (0.22463 vs <=0.20431), and the two-sided dual certificate path (L_T<theta ⇒ Theta<theta, AG-1 C2). It does not claim the story construction exists. Independent reviewers: W1-TCS EXTENDS; W1-SPEC EXTENDS.

### 4.5 Falsifiable consequence, kill test, minimal test, compute path

- **Falsifiable consequence:** for T=2 at n=2, any story ansatz must have symmetric first moment <=10.01098/49≈0.204306; a candidate with 0.224631 is killed by the recorded SDP bound. For all n, the T=2 type-symmetrized moment system should reproduce the recorded level-2 brackets (Las_2^+(C7^2) in [10.00102,10.01098]; Las_2^+(C7^3) in [33.96868,34.02903]) before being trusted. A successful story satisfies a finite set of symbolic PSD inequalities; failure gives a dual SOS certificate.
- **Kill condition:** an explicit dual SOS proof at fixed T of L_T <= theta-eps (gives Theta<theta, kills the theta-ceiling branch but is a win), or a proof that no Aut-invariant degree-2 story can satisfy the n=2 calibration/PSD (kills the naive T=2 story; not the whole mechanism).
- **Minimal test:** T=2 type-symmetrized Lasserre SDP at n=2,3 to reproduce the recorded brackets (calibration), then attempt a rational-function ansatz in the type-count variable. Cost: type-reduced n=2 moment SDP (1225x1225 full basis before symmetry, much smaller after Aut); CPU minutes after block reduction; not run here. No SDP was solved for this card.
- **Compute path:** arithmetic facts in §4.2 use only theta and recorded brackets; no script needed. The T=2 type-SDP build is specified as the next step, with the calibration numbers given exactly.

### 4.6 Path to Theta

The story is a *two-sided* object. If Story(T) holds for all T, then L_T=theta for all T (Conj L_infty proved) — this is a no-go for the fixed-level SDP ladder, not a corridor move. If the story fails at some fixed T in the strong form of a dual certificate, then Las_T(C7^n) <= (theta-eps)^n for all large n, hence Theta <= L_T <= theta-eps < theta by AG-1 C2 (theta-rank README:58; WALL_AUTOPSY:30). The already proved baseline gives Theta <= L_2? No: L_2 in [3.27208497,theta] (PHASE4:24) — a strict upper bound below theta at a fixed T would be the first corridor move from the conic side. The all-n response–Dirichlet route (C7-HIST-019, BEST_BET:10) also targets Theta<theta but is a different proof architecture; the two paths share only the open all-n quantification. **No claim that the story exists or that any L_T<theta is proved.**

### 4.7 Assumption ledger

| # | assumption | status / evidence | breaks if |
|---|---|---|---|
| C1 | L_T:=lim_n Las_T(C7^n)^{1/n} exists and is <=theta; AG-1 C2 | PROVED (theta-rank README:45-58) | a counterexample to supermultiplicativity/Fekete |
| C2 | invariance averaging is lossless for Lasserre | PROVED via convex SDP averaging (not the nonconvex A31 case) | invalid for nonconvex θ-ceiling QP, not used here |
| C3 | type counts (25 local; 2925/862,924 at n=3; 15,444 states) | recorded/NUMERICAL (ag1-tester:24; theta-rank:22-25) | enumeration error |
| C4 | a degree-T story would imply L_T=theta and equivalently Conj L_infty | PROVED duality | duality/certificate error |
| C5 | T=2 story exists / n-dimensional ansatz; L_T<theta at fixed T | OPEN CONJECTURE; no construction | dual certificate or impossibility |
| C6 | n=2 θ-face uniform moment is infeasible because 10.01098/49 < θ²/49 | NUMERICAL (uses recorded Las_2 bracket) | bracket wrong or first moment not uniform |

### 4.8 Historical backlinks (>=3; exact substring quoted, two distinct files)

1. **research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:23** — "FTC-1: for every fixed T, an explicit D₇≀Sₙ-symmetric degree-T Lasserre pseudoexpectation of value (θ−ε)ⁿ (for every ε>0, n large) would prove the θ-ceiling L_T=θ;" — relation: extends (nearest prior); target_status: IDEA/CONJECTURE.
2. **research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:30** — "Load-bearing: if Lₜ<θ for any t then AG-1 gives Θ≤Lₜ<θ at once. If Lₜ=θ for all t, the convex/SOS ladder is a true no-go. Both directions remain." — relation: extends; target_status: PROVED (conditional statement).
3. **research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md:58** — "(C2) [Proved] ∃T: L_T<θ ⇒ Θ<θ. (No τ hypothesis needed: Θ≤L_T.)" — relation: requires (path_to_theta); target_status: PROVED.
4. **research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:10** — "the proved (P3) yields **Θ<θ**" — relation: context for the alternative all-n route; target_status: PROVED.
5. **research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:15** — "the one quantified obligation remains (O): ∃s0,c ∀n∀s∈[u1,s0] LC–Φ and ∀n Δ_n(s0)≥c ⇒ Θ≤θe^{−c(1−u1/s0)} (P3)." — relation: requires (the other all-n route); target_status: PROVED implication.
6. **research/07_mechanism_campaigns/c7_discovery_lab/seats/ag1-tester.md:24** — "The n=3 B3-lift (compositions of 3) is 2925 pair-type classes and 862,924 triple-type classes (=C(174,3));" — relation: extends (type counts); target_status: NUMERICAL.
7. **research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md:45** — "**Lemma AG-1 [Proved].** Fix T. If τ(C₇^{n_k}) ≤ T for an infinite sequence n_k→∞, then Θ = L_T." — relation: requires; target_status: PROVED.

### 4.9 Cross-seat links (all accepted)

| cite_id | target claim | target seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-IT-CONIC-01 | W1-IT-02 | W1-IT | extends | accepted | nonlinear SDPI is the non-conic all-n alternative to the Lasserre story; W1-IT-02 attacks the same closed conic ladder |
| CITE-TENSOR-CONIC-01 | W1-TENSOR-03 | W1-TENSOR | calibrates | accepted | strictly sub-partition-rank/border-subrank is the parallel escape from conic/SDP bounds |
| CITE-WILD-CONIC-1 | W1-WILD-02 | W1-WILD | extends | accepted | causal-order/comparability no-go is a structural no-go adjacent to the proof-obstruction ledger |
| CITE-WILD-CONIC-2 | W1-WILD-01 | W1-WILD | calibrates | accepted | holographic entropy-cone/MMI test is a calibration example of a non-conic inequality route |
| CITE-WILD-CONIC-3 | W1-WILD-03 | W1-WILD | extends | accepted | geodesic/injective-hull no-go is a structural no-go adjacent to proof-obstruction |
| CITE-TCS-CONIC-03 | W1-TCS-03 | W1-TCS | extends | accepted | first Chvátal/odd-cycle closure exact 49/3 on C7^2 > theta^2; non-conic hierarchy does not bite at rank 1 |
| CITE-TCS-CONIC-04 | W1-TCS-01 | W1-TCS | extends | accepted | Pólya/Handelman coefficient-positivity no-go at G2 calibrates the non-SOS landscape |

### 4.10 Calibration quartet

- **C5 — N/A (reason):** the story is a general Lasserre dual object; at C5², theta(C5)²=5=alpha(C5²), so any degree-2 story must reproduce exact value 5. A candidate story that over-kills C5 (value <5) fails; not tested here. (No all-n C5 strictness claim is made.)
- **G27 — N/A (reason):** any generalized all-n pseudoexpectation bound must separate G27 (Theta(G27)<=7<9=theta(G27)); this card makes no G27 value claim. Not tested.
- **vacuity / MH-1 — PASS:** uniform^{otimes k} fails the pseudoexpectation edge constraints (it gives positive mass on edges); it is not an exchangeable consistent θ-design object. C7-HIST-021 (MH-1) is REFUTED and not used. The story is a degree-T PSD moment family, not a consistent local-limit family.
- **prior-art — PASS:** exact queries and nearest prior FTC-1; reviewers W1-TCS/W1-SPEC: EXTENDS; no duplicate.

### 4.11 dup_check block

- queries: "type-symmetric pseudoexpectation theta face degree T"; "symmetric SOS story Lasserre theta ceiling"; "D7 wr Sn degree 2 moment pair type"; "theta-face pseudoexpectation L_T theta"; "FTC-1 symmetric SOS stories".
- hits: field-tcs-optimization.md:21-37 (FTC-1); MECHANISM_CARDS.md:89; theta-rank README:45-58; WALL_AUTOPSY:28-31; AG1-tester:24.
- object_key: "degree-T Lasserre dual | PSD pseudoexpectation / θ-ceiling | type-orbit polynomial-size moment family | symmetric story method".
- aliases: "FTC-1"; "symmetric SOS stories"; "theta-ceiling pseudoexpectation"; "type-symmetric Lasserre dual".
- nearest_prior: FTC-1 scout (field-tcs-optimization.md:21-37), AG-1/theta-rank, C7-HIST-019 C1 route.
- reviewer: W1-TCS EXTENDS; W1-SPEC EXTENDS.
- verdict: EXTENDS; merge_into: null.

### 4.12 Dependencies, grader, evidence, status

- **depends_on:** AG-1/theta-rank (PROVED), C7-HIST-019? not strictly; FTC-1 (CONJECTURE); C7-HIST-021 REFUTED (not used); theta face bracket (NUMERICAL).
- **grader:** W1-IT / Verification Lead for the type-SDP calibration; independent duplicate review done by W1-TCS/W1-SPEC.
- **evidence:** arithmetic §4.2 only; no SDP artifacts. **status:** CONJECTURE; **decision:** draft.

---

## 5. Theorem candidate TC-CONIC-1 (full statement and proof obligations)

**Name:** KKT face–Schur stratification theorem for the 49-variable G2 copositive gate.

**Statement.** Let A be symmetric 49x49, p>=0, S=supp(p), T=[49]\S. Assume (H1) A p>=0 and p^T A p=0; (H2) A_SS>=0 and ker A_SS=span(p_S) with p_S>0. For every nonempty I subseteq S, let J=S\I, let Q_I be the Schur complement of A_JJ in A_{I∪T,I∪T} (with Q_S=A_TT), and let R_I = {x_T in R_+^T : A_JJ^{-1} A_JT x_T <= 0} (for I=S, R_S=R_+^T). Then:
(1) A_JJ > 0 for every proper J subsetneq S;
(2) min_{x_S>=0} (x_S,x_T)^T A (x_S,x_T) = min_{I nonempty : x_T in R_I} x_T^T Q_I x_T, with the convention that an empty min is +infinity;
(3) A in COP_49 iff x_T^T Q_I x_T >=0 for all nonempty I subseteq S and all x_T in R_I.
**Concrete G2 instantiation:** A=A_s at s=3/5 with the recorded S_20 branch; the numbers in §2.1 (3) verify (H1)/(H2) numerically, and (3) is the missing finite certificate L-CONIC-1.

**One-sample sanity check of TC-CONIC-1 (cvxpy CLARABEL):** for the seed-2 x_T the QP optimum has 10 active zeros and 10 positive free support coordinates (threshold 1e-5), and the corresponding Q_I value 0.011632499184297908 matches the QP value 0.011632502736547458 (and the PGD value 0.01163249918429791) to 8 digits. This is a check, not a proof of the missing lemma.

**Proof sketch (all steps elementary).** (1) Extend v with support J to S. A_SS v=0 -> v=c p; coordinates in S\J vanish and p>0 -> c=0. (2) For fixed x_T>=0, minimize the convex quadratic over x_S>=0. Any interior minimizer satisfies A_SS x_S + A_ST x_T=0; shifting by p (A_SS p=0, p^T(Ax)=0) reaches a boundary zero with the same objective. Hence a minimizer has nonempty active zero set I and J=S\I; on it A_JJ>0, stationarity gives x_J^*=-A_JJ^{-1}A_JT x_T >=0 i.e. x_T in R_I, and substitution gives the value x_T^T Q_I x_T. Conversely every feasible x_J^* yields a feasible x with that value. (3) immediate from (2).

**Proof-obligation DAG.**
1. Recorded branch data: exact rational p_s, branch validity, H1/H2 (G2_BRANCH_VALIDITY:14-29; NUMERICAL/EXACT branch).
2. Lemma proper principal blocks PD (above; PROVED).
3. Active-set parametric QP lemma (above; PROVED).
4. **L-CONIC-1 (missing):** for each nonempty I subseteq S, Q_I >=0 on R_I. This is 1,048,575 finite cones; no face has been certified. Even the stronger "Q_I globally copositive" fails on sampled faces (20 singleton + 8 random multi-coordinate faces gave 20 negative eigenvalues each).
5. Then A_s in COP_49 = G2; then C1(2,s)>0 is unconditional (C1_N2_CERTIFICATE:38); all-n C1 (C7-HIST-019, CONJECTURE) + SP (open) + P3 gives Theta<theta (BEST_BET:10; PHASE5:15).
**Dependency list with statuses:** G2_BRANCH (recorded, NUMERICAL/EXACT); C7-HIST-019 (CONJECTURE, path only); C7-HIST-005 (PROVED); C7-HIST-021 (REFUTED, not used); theta-rank AG-1 (PROVED, context).

---

## 6. Small reproducible computation path (CPU only, no repo artifacts)

### 6.1 Main probe: /tmp/w1_conic_probe.py (run; expected output shown)

Command: /usr/bin/python3 /tmp/w1_conic_probe.py   (NumPy 2.0.2; CPU; <2 s). Script (copy verbatim):

    import numpy as np

    def build(s=0.60):
        n = 7
        A = np.zeros((n, n))
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
        W = np.eye(n) + s * A
        W2 = np.kron(W, W)
        S = np.array([0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45])
        T = np.array([i for i in range(49) if i not in set(S)])
        ones = np.ones(len(S))
        Wss = W2[np.ix_(S, S)]
        inv = np.linalg.solve(Wss, ones)
        m = 1.0 / (ones @ inv)
        p = m * inv
        M = W2 - m
        return S, T, m, p, M

    S, T, m, p, M = build(0.60)
    Ass = M[np.ix_(S, S)]; Ast = M[np.ix_(S, T)]; Att = M[np.ix_(T, T)]
    w, V = np.linalg.eigh(Ass)
    keep = w > 1e-9
    Ap = (V[:, keep] * (1.0 / w[keep])) @ V[:, keep].T
    C = Att - Ast.T @ Ap @ Ast
    s = Ast.T @ p
    eA = np.linalg.eigvalsh(M)
    eC = np.linalg.eigvalsh(C)
    pfull = np.zeros(49); pfull[S] = p
    Mp = M @ pfull
    print("m2(.60) =", repr(float(m)))
    print("min p =", p.min(), "  sum p =", p.sum())
    print("min(Ap) =", Mp.min(), "  min(Ap on T) =", Mp[T].min(), "  max|Ap on S| =", np.abs(Mp[S]).max())
    print("min slack s =", s.min())
    print("Ass eig first two, last =", w[0], w[1], w[-1])
    print("A inertia neg count =", int((eA < 0).sum()), " min eig =", eA[0])
    print("C eigmin =", eC[0], " neg count =", int((eC < -1e-9).sum()), " diagmin =", np.diag(C).min())

    rng = np.random.default_rng(2)
    xt = rng.random(len(T)); xt /= xt.sum()
    b = Ast @ xt
    L = w[-1]
    xs = np.zeros(len(S))
    for it in range(50000):
        g = Ass @ xs + b
        xn = np.maximum(xs - g / L, 0.0)
        if np.linalg.norm(xn - xs) < 1e-15:
            xs = xn; break
        xs = xn
    val_qp = xs @ Ass @ xs + 2 * b @ xs + xt @ Att @ xt
    alpha = np.max((Ap @ b) / p)
    z = -Ap @ b
    val_line = xt @ Att @ xt - b @ Ap @ b + 2 * alpha * (s @ xt)
    print("xt seed2 QP value =", val_qp, " line-branch value =", val_line, " gap =", val_line - val_qp)
    print("x_S min from QP =", xs.min(), " active zeros =", int((xs < 1e-10).sum()))

**Observed output (verbatim from run):**

    m2(.60) = 0.09325707016762995
    min p = 0.0022767839396393894   sum p = 0.9999999999999999
    min(Ap) = -2.0816681711721685e-17   min(Ap on T) = 0.0066937284907048426   max|Ap on S| = 2.0816681711721685e-17
    min slack s = 0.006693728490704843
    Ass eig first two, last = 5.706738647076937e-17 0.09626453510208745 2.7310545923399654
    A inertia neg count = 20  min eig = -0.1785578112623867
    C eigmin = -2.1157553026598084  neg count = 19  diagmin = -0.4851845322728777
    xt seed2 QP value = 0.01163249918429791  line-branch value = 0.631103371216425  gap = 0.6194708720321271
    x_S min from QP = 0.0  active zeros = 10

The optional cvxpy cross-check (independent solver) gave QP value 0.011632502736547458 for the same seed-2 x_T (CLARABEL), agreeing with the projected-gradient value to 3.5e-9.

**100-sample kill probe (same script logic; /usr/bin/python3 inline; seed 7):** min h(x_T)=0.01144686530384456 over 100 Dirichlet x_T; quantiles (0, .01, .1, .5, .9, 1) were [0.01144687, 0.01159018, 0.01362098, 0.02049824, 0.03206465, 0.05571736]; no negative value. This is a numerical check only; it does not prove G2.

### 6.2 Gamma3 parity count probe: /tmp/w1_conic_gamma3_counts.py

Command: /usr/bin/python3 /tmp/w1_conic_gamma3_counts.py. Script:

    from math import comb
    b1 = 49 * comb(50, 2)
    b3 = comb(49, 3) * 49
    b5 = comb(49, 5)
    print("total degree-5 monomials C(53,5) =", comb(53, 5))
    print("|p|=1: 49 blocks of", comb(50, 2), " -> ", b1)
    print("|p|=3:", comb(49, 3), "blocks of 49 ->", b3)
    print("|p|=5:", b5, "blocks of 1 ->", b5)
    print("sum =", b1 + b3 + b5)
    print("parity-1 PSD scalar params =", 49 * (comb(50,2) * (comb(50,2) + 1)) // 2)
    print("parity-3 PSD scalar params =", comb(49,3) * 49 * 50 // 2)

**Observed output:**

    total degree-5 monomials C(53,5) = 2869685
    |p|=1: 49 blocks of 1225  ->  60025
    |p|=3: 18424 blocks of 49 -> 902776
    |p|=5: 1906884 blocks of 1 -> 1906884
    sum = 2869685
    parity-1 PSD scalar params = 36795325
    parity-3 PSD scalar params = 22569400

The negative parity-5 check (numbered coefficient of y_T in P_M) was done by direct enumeration over C(49,5)=1,906,884 squarefree 5-sets: 1,098,090 negative, 808,794 positive; example T=(0,1,3,5,14): -1.9954242100577964. This is an LP-level negative result (diagonal/parity-5-only subcone infeasible), not a kill of Gamma3^[1,5].

---

## 7. Seat-level pre-registered kill tests (KT-CONIC-1/2, executed)

**KT-CONIC-1 (G2 face–Schur / candidate):**
- Exact command: /usr/bin/python3 /tmp/w1_conic_probe.py (and the 100-sample extension; seed 7).
- Pass threshold: all recorded numbers match to the printed precision; no x_T in 100 Dirichlet samples gives h(x_T) < 0; line-branch discrepancy > 0.1 (diagnostic). Fail threshold: any h(x_T) < -1e-9 for a normalized x_T (a better feasible point than the candidate) or any failure of H1/H2 at s=.60 (negative Ass eigen, etc.).
- What it kills: a negative h refutes G2 and W1-CONIC-01's conditional premise; a matching QP/line branch would falsify our "naive shortcut fails" diagnostic.
- Cost: <2 s CPU (NumPy eigen + 100 small QPs).
- Result: PASS (no kill). Observed min h = 0.0114468653 > 0; main probe lines match exactly.
- Note: this is a numerical check; it cannot prove G2 (a finite sample is only a falsifier).

**KT-CONIC-2 (sparse Gamma3 parity-5-only subcone):**
- Exact command: enumerate 1,906,884 squarefree 5-sets and evaluate the coefficient of y_T in P_{A_s}; script/command described in §6.2.
- Pass/fail: if all squarefree coefficients >=0 then Gamma3^[5] is feasible and the sparse cone survives; any negative coefficient kills Gamma3^[5] as an LP-only route.
- What it kills: only the cheapest parity-5-only subcone, not Gamma3^[1,5].
- Cost: ~1 minute CPU Python (we ran; 1,098,090 negative, 808,794 positive).
- Result: KILLED (negative coefficients; e.g. T=(0,1,3,5,14) coefficient -1.9954242100577964). No cost issue.

---

## 8. Cross-seat link register (all accepted; CRO to enter edges)

| cite_id | src claim (ours) | dst claim | dst seat | label | reply_state |
|---|---|---|---|---|---|
| CITE-CONIC-SPEC-01 | W1-CONIC-01 | W1-SPEC-01 | W1-SPEC | extends | accepted |
| CITE-CONIC-NUM-01 | W1-CONIC-01 | W1-NUM-01 | W1-NUM | extends | accepted |
| CITE-CONIC-GAME-01 | W1-CONIC-01 | W1-GAME-01 | W1-GAME | extends | accepted |
| CITE-TCS-CONIC-01 | W1-CONIC-01 | W1-TCS-01 | W1-TCS | extends | accepted |
| CITE-TCS-CONIC-02 | W1-CONIC-01 | W1-TCS-02 | W1-TCS | extends | accepted |
| CITE-REP-CONIC-01 | W1-CONIC-02 | W1-REP-01 | W1-REP | extends | accepted |
| CITE-GEOM-CONIC-01 | W1-CONIC-02 | W1-GEOM-01 | W1-GEOM | extends | accepted |
| CITE-GEOM-CONIC-03 | W1-CONIC-02 | W1-GEOM-03 | W1-GEOM | calibrates | accepted |
| CITE-OPALG-CONIC-01 | W1-CONIC-02 | W1-OPALG-01 | W1-OPALG | calibrates | accepted |
| CITE-IT-CONIC-01 | W1-CONIC-03 | W1-IT-02 | W1-IT | extends | accepted |
| CITE-TENSOR-CONIC-01 | W1-CONIC-03 | W1-TENSOR-03 | W1-TENSOR | calibrates | accepted |
| CITE-WILD-CONIC-1 | W1-CONIC-03 | W1-WILD-02 | W1-WILD | extends | accepted |
| CITE-WILD-CONIC-2 | W1-CONIC-03 | W1-WILD-01 | W1-WILD | calibrates | accepted |
| CITE-WILD-CONIC-3 | W1-CONIC-03 | W1-WILD-03 | W1-WILD | extends | accepted |
| CITE-TCS-CONIC-03 | W1-CONIC-03 | W1-TCS-03 | W1-TCS | extends | accepted |
| CITE-TCS-CONIC-04 | W1-CONIC-03 | W1-TCS-01 | W1-TCS | extends | accepted |

All target seats replied accepted by message on 2026-12-17; W1-SPEC, W1-TCS, W1-IT, W1-OPALG, W1-TENSOR, W1-REP, W1-GEOM, W1-NUM, W1-GAME, W1-WILD all state they will mirror the same cite_id from their card. CRO still has to record graph edges and check card text; message acceptances are not graph records until CRO records them. Per-card distinct-seat minimum: W1-CONIC-01 = 4 distinct seats (SPEC, NUM, TCS, GAME); W1-CONIC-02 = 3 distinct seats (REP, GEOM, OPALG); W1-CONIC-03 = 4 distinct seats (IT, TENSOR, WILD, TCS).

**Independent duplicate-review record:** W1-TCS (non-author) returned: W1-CONIC-01 = EXTENDS (nearest prior G2_BRANCH:34-36); W1-CONIC-02 = NOVEL; W1-CONIC-03 = EXTENDS (FTC-1 + C7-HIST-019). W1-SPEC (non-author) returned EXTENDS for all three with nearest-prior citations (G2_BRANCH:35; K2 parity blocks; FTC-1). No duplicate found. No self-novelty claimed; novelty "candidate" until CRO assigns final verdict.

---

## 9. Unresolved blockers, missing lemmas, next steps

1. **L-CONIC-1 (W1-CONIC-01):** no certificate yet for any of the 2^20-1 face inequalities Q_I >=0 on R_I. Next cheap probe: compute all 2^20 face matrices/region feasibility only after symmetry reduction of S20; or seek a dual witness in one face by SDP. Even if all faces are certified, this gives only G2 (finite gate). Do not promote W1-CONIC-01 to PROVED.
2. **L-CONIC-2 (W1-CONIC-02):** Gamma3^[1,5] SDP not built; needs W1-REP's Wedderburn blocks or an equivalent symmetry reduction. The 49 parity-1 blocks of order 1225 and 18,424 parity-3 blocks of 49 are the exact size options; the 36.8M-parameter naive parity-1 SDP is the obstacle. Negative parity-5 result does not decide this.
3. **L-CONIC-3 (W1-CONIC-03):** no type-level story construction; T=2 type-symmetric moment SDP calibration at n=2,3 not run (cvxpy was available but block reduction not built). The theta-face finite-n arithmetic (0.22463 vs 0.20431) kills only the uniform first-moment ansatz.
4. **No corridor move:** none of the three cards proves Theta<theta or Theta=theta. The only honest paths named are: G2 ⇒ C1(2) (conditional) → all-n C1 + SP → Theta<theta; Gamma3 membership ⇒ G2 (same); story failure at fixed T with a dual bound ⇒ L_T<theta ⇒ Theta<theta via AG-1 C2.
5. **Provenance caveat:** the 181/2397/5061 monomial-orbit and 9.2M/2.08B/9.28B pair-orbit counts in AMENDMENT_1.md:8 are lead-supplied and not verified by this seat; our 60,025/902,776/1,906,884 count is independent and is a different partition (parity blocks, not D7 wr S2 orbits). No claim relies on the lead counts.
6. **Task board:** task-10 claimed (revision 2); will mark complete after writing this file; no commit. Parent lead to integrate.

---

## Appendix A. Minimal one-line card summaries for CRO

- **W1-CONIC-01** (F2, E+K, CONDITIONAL): KKT face–Schur stratification of the 49-variable G2 copositive matrix; theorem candidate TC-CONIC-1; negative tests: A has 20 negative eigenvalues, pseudoinverse Schur C has 19, line-branch gap 0.619471; exact QP probe passed; L-CONIC-1 open.
- **W1-CONIC-02** (F3, E+G, CONJECTURE): exact level-3 Gamma3 degree-5 parity block decomposition 2,869,685 = 60,025 + 902,776 + 1,906,884; sparse subcones Gamma3^[1,5] proposed; parity-5-only killed (1,098,090 negative coefficients); no SDP run.
- **W1-CONIC-03** (F5, E+K, CONJECTURE): type-symmetric degree-T pseudoexpectation story extending FTC-1 for Conj L_infty; theta-face n=2 arithmetic kill (0.22463 vs <=0.20431); dual certificate path L_T<theta ⇒ Theta<theta via AG-1 C2; no construction.
