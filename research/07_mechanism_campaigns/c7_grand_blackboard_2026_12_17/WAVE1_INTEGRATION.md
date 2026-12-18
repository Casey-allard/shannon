# WAVE 1 INTEGRATION — C7 GRAND BLACKBOARD v2

**Timeline:** tree-bba8c42c2ad1a828 · task w1-integration  
**Shared task:** task-22 (revision 2; owner w1-integrator)  
**Date:** 2026-12-17 (compiled 15:33 EST)  
**Write scope:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_INTEGRATION.md only. No commit. No other file modified.  
**Inputs:** all 14 WAVE1 seat memos, 5,887 lines total, plus CHARTER.md, AMENDMENT_1.md, STAFFING_MATRIX.md, WAVE1_SEAT_BRIEFS.md, PHASE0_INTEGRATION.md and the shared task board (task-1..task-22).  
**Red-team/chimera flag:** WAVE1_REDTEAM.md (task-20, w1-redteam, in_progress) and WAVE1_CHIMERAS.md (task-21, w1-chimera, in_progress) were NOT on disk at integration close. This report integrates the 14 field memos only. Their independent top-5 ranking, killed-claims list and chimera cards are not represented here and must be added when they land.

**Truth anchor (unchanged):** 3.258840066218353 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085. Both Theta < vartheta and Theta = vartheta remain open.

**Integration verdict.** 42/42 mechanism cards received (14 seats x 3); **0/42 moves the corridor**; no status is promoted by this report. The strongest live object is the F6 response–Dirichlet chain (G2 + C1_alln + SP => Theta < vartheta), now with a written proof-obligation DAG and equivalent all-n matrix forms. Two new all-n rate candidates remain uncomputed: W1-GEOM-01 (three-point rate L3 = lim b_n^(1/n)) and W1-REP-03 (type-limit beta3). F3 arithmetic is **resolved in favour of the original six numbers**: they are exact orbit counts on the three parity sectors; see §8.

---

## 1. Inputs, ownership and provenance

### 1.1 Seat ownership (read from the shared task board)

| Seat | Owner agent | Shared task | File | Lines |
|---|---|---|---|---:|
| W1-IT | w1-it | task-6 | WAVE1/W1_IT.md | 426 |
| W1-COMB | w1-comb | task-7 | WAVE1/W1_COMB.md | 354 |
| W1-SPEC | w1-spec | task-8 | WAVE1/W1_SPEC.md | 441 |
| W1-OPALG | w1-opalg | task-9 | WAVE1/W1_OPALG.md | 391 |
| W1-CONIC | w1-conic | task-10 | WAVE1/W1_CONIC.md | 591 |
| W1-TENSOR | w1-tensor | task-11 | WAVE1/W1_TENSOR.md | 600 |
| W1-NUM | w1-num | task-12 | WAVE1/W1_NUM.md | 448 |
| W1-REP | w1-rep | task-13 | WAVE1/W1_REP.md | 372 |
| W1-GEOM | w1-geom | task-14 | WAVE1/W1_GEOM.md | 400 |
| W1-STAT | w1-stat | task-15 | WAVE1/W1_STAT.md | 292 |
| W1-TCS | w1-tcs | task-16 | WAVE1/W1_TCS.md | 451 |
| W1-GAME | w1-game | task-17 | WAVE1/W1_GAME.md | 227 |
| W1-LOGIC | w1-logic | task-18 | WAVE1/W1_LOGIC.md | 449 |
| W1-WILD | w1-wild | task-19 | WAVE1/W1_WILD.md | 445 |
| Red Team | w1-redteam | task-20 | WAVE1_REDTEAM.md | **missing** |
| Chimera | w1-chimera | task-21 | WAVE1_CHIMERAS.md | **missing** |
| Integration | w1-integrator | task-22 | WAVE1_INTEGRATION.md | this file |

All 14 W1 files were read for integration (full text, 5,887 lines). Additional read: CHARTER.md, AMENDMENT_1.md, STAFFING_MATRIX.md, WAVE1_SEAT_BRIEFS.md, PHASE0_INTEGRATION.md, and the task board. No other W1 file was edited and no command changed git state.

### 1.2 What this report did and did not verify

- No card is promoted by INT. All statuses below are quoted from the author memos; independent grading is pending across the board (VER, CRO).
- The one new calculation performed for this report is the Burnside cross-check of the F3 orbit counts in §8 (pure stdlib, <1 s). It confirms all six original F3 numbers and resolves the W1-REP-01/W1-TCS F3 provenance flag.
- No other numeric result was re-run here. Do not cite this report as independent verification of any seat number; cite VER after its replay.
- The seat memos report that scripts/archive_search.py hard-codes /home/callard/shannon and that they used read-only FTS5 queries or a temporary patched copy; the Lead reports the index repaired. This is a tooling provenance note, not a mathematical claim.

---

## 2. Headline findings (what the Wave-1 board now knows)

1. **No corridor movement.** Every one of the 14 seats says explicitly that its cards do not prove Theta(C7) < vartheta(C7) or Theta = vartheta. The corridor remains 3.258840066218353 <= Theta <= 3.3176672073940954 (audited lower checkpoint 3.2588407547461085).
2. **The F6 response–Dirichlet chain is the only architecture with every arrow named and only three open mathematical nodes (G2, C1_alln, SP).** W1-IT-01 supplies the C1 Dirichlet budget, W1-SPEC-02 its equivalent bordered-pencil inertia form, W1-STAT-01 a strictly stronger window concavity conjecture, W1-GAME-03 the replica-overlap second-variation reading, W1-IT-02 the candidate SP inequality, and W1-LOGIC-02 the proof-obligation DAG (G2 ∧ C1_alln ∧ SP => Theta < vartheta). No node is proved all-n.
3. **G2 remains an open finite side gate, not a corridor mover.** Three live proof systems target it (W1-CONIC-01 face–Schur with L-CONIC-1; W1-SPEC-01 inertia-Schur KT-SPEC-02; W1-TCS-02 rational interval KKT branch-and-bound). Two attempted systems are killed (W1-GAME-01 correlated-equilibrium LP dual; W1-TCS-01 Pólya/Handelman). Even a proof of G2 gives only C1(2,s) on the recorded branch; the all-n gap stays.
4. **Two new all-n rate candidates are the best non-F6 route.** W1-GEOM-01: L3 = lim b_n^(1/n), observed b_1=3, b_2=10.259447586, b_3=35.12750962, rho_2=0.93209, rho_3=0.96194; conjecture L3=vartheta, but any certified L3<vartheta would at once give Theta<=L3<vartheta. Missing lemma L-GEOM-1; the n=4 B4-block SDP (2,321 indices; 31 vertex orbits; 9,514 pair orbits) is unrun. W1-REP-03: type-limit SDP beta3, missing ML-TL and the unrun n=2 calibration (325 pair types, 14,878 triple types).
5. **F3 arithmetic is resolved.** 181/2397/5061 are the exact D7≀S2 orbit counts on the degree-5 monomial parity sectors 1/3/5 (sizes 60,025 / 902,776 / 1,906,884), and 9,199,810 / 2,079,209,134 / 9,276,400,710 are the corresponding ordered-pair-orbit counts. Sum 181+2397+5061=7,639 = the full degree-5 orbit count computed by W1-REP-01; only 5,061 is the squarefree (parity-5) orbit count. W1-REP-01's claim that 181/2397/9.2M/2.08B are 'not reproduced' is corrected; its 20-block Wedderburn table is unaffected. Details and the Burnside check are in §8.
6. **F1 adjudication (W1-TENSOR).** The original AMENDMENT_1 wording 'Family 379 Escape B/C' is stale: all T-fitting partition-rank/slice-rank/ordinary-sum/catalyst primitives are recorded closed at >= H_f(C7)=3.5 (conditional on S34 T2.1/T2.2(1)); every T-fitting tensor-pullback floor is 3.5 > vartheta. Only two residues survive: multi-axis crossing-wire approximate catalysts (W1-TENSOR-01) and intrinsic graph-limit spectral points (W1-TENSOR-02, Escape C). A sub-vartheta tensor invariant must be strictly sub-partition-rank (F9, W1-TENSOR-03).
7. **Important self-corrections landed.** W1-STAT-01's all-s concavity conjecture is FALSE at n=2 (support jump 14->12 near s=0.707, g''>0 on s in [.708,.90]); only the window s in [u1,.60] survives. W1-COMB-03 corrects the FC-1/CJ-3 inference 'R0 => K-flatness at rate vartheta': R0 alone does not imply it; the 1,016-orbit 33-code defect spectrum is D in [0.0502197, 0.0774424], median 0.0606513, and there is no nonempty K-flat independent set at n=2. W1-GEOM-02 refutes its own small-doubling=>coset subclaim (28 non-coset subsets of Z7; min ratio 7/6) while retaining the Brunn–Minkowski no-go for all measurable windows.
8. **Killed / closed levers (do not re-run):** CE/CCE LP dual for G2 (W1-GAME-01); Pólya/Handelman at exact G2 (W1-TCS-01); rank-1 Chvátal closure (odd-cycle value 49/3 on C7^2, 25/3 on C5^2, above vartheta^2; W1-TCS-03); bounded-degree Boolean Nullstellensatz (degree >= alpha+1; W1-LOGIC-01); two-point coherent-configuration functors (collapse to vartheta; W1-LOGIC-03); Schatten-p p>=1 fitting (F_p=|V|; W1-SPEC-03); free-cumulant positivity (kappa_4(nu_C5)=-25/16<0; W1-OPALG-03); universal holographic MMI (28-code in C7^3, -0.149260 nats; W1-WILD-01a); causal-order width transfer (C7 not a comparability graph, 0/128 orientations; W1-WILD-02); single-region geodesic ceiling ((7/2)^n=3.5^n, vartheta-blind; W1-WILD-03); Lee–Yang/Newton degree test (excludes no candidate; W1-STAT-03); orbit-unsymmetric flag-algebra LP at n=2 (still vartheta^2; W1-COMB-02); Weighted-R0 rate=>defect route (no current path after correction; W1-COMB-03).

---

## 3. Status census (author-declared, headline label only)

| Headline label | Count | Cards |
|---|---:|---|
| PROVED | 8 | W1-COMB-03, W1-GAME-01, W1-GEOM-02, W1-LOGIC-03, W1-TCS-01, W1-TCS-03, W1-WILD-02, W1-WILD-03 |
| NUMERICAL | 5 | W1-COMB-01, W1-COMB-02, W1-GEOM-03, W1-REP-01, W1-STAT-03 |
| CONJECTURE | 19 | W1-CONIC-02, W1-CONIC-03, W1-GAME-03, W1-GEOM-01, W1-IT-01, W1-IT-02, W1-IT-03, W1-NUM-02, W1-OPALG-01, W1-OPALG-02, W1-REP-02, W1-REP-03, W1-SPEC-01, W1-SPEC-02, W1-STAT-01, W1-STAT-02, W1-TCS-02, W1-TENSOR-01, W1-TENSOR-03 |
| CONDITIONAL | 6 | W1-CONIC-01, W1-LOGIC-01, W1-LOGIC-02, W1-NUM-01, W1-NUM-03, W1-TENSOR-02 |
| REFUTED | 4 | W1-GAME-02, W1-OPALG-03, W1-SPEC-03, W1-WILD-01 |
| **TOTAL** | **42** | |

Mixed cards are simplified to their headline label: several carry both a proved component and a conjecture/refuted branch (e.g. W1-GAME-01 = PROVED collapse lemma + NUMERICAL LP; W1-STAT-01 = PROVED identity + window CONJECTURE + numerically REFUTED all-s extension; W1-REP-01 = exact character computation labelled NUMERICAL; W1-CONIC-02 block count proved inside a CONJECTURE card). Do not read these counts as gate admissions: all are self-declared and independent verification/dup review is pending.

---

## 4. Top candidates by path_to_theta (INT ranking; not a status claim)

Ranking rule: (i) is there a displayed implication chain from a definite quantity to Theta(C7) <= c < vartheta or to Theta != vartheta; (ii) how many open nodes remain; (iii) is there a concrete finite next computation with a pass/fail threshold; (iv) does it survive the calibration and prior-art checks in the memo. Only Tier A/B earn a rank; finite gates and no-gos are listed separately because path_to_theta is absent or conditional on the F6 chain.

### Tier A — F6 response–Dirichlet chain (highest path_to_theta; all-n, 3 open nodes)

**Rank 1. F6 chain — W1-IT-01 + W1-SPEC-02 + W1-STAT-01 + W1-GAME-03 + W1-IT-02 + W1-LOGIC-02; G2 side gates W1-CONIC-01, W1-SPEC-01, W1-TCS-02.**

- path_to_theta: prove C1(n,s)>=0 for all n and s in [u1,.60] (W1-IT-01). C1>=0 implies Theta_n>=0 implies Phi_n>=0 (LC). Independently prove SP: exists s0 in (u1,3/5), c>0, forall n: Delta_n(s0)>=c (W1-IT-02 candidate). Then the recorded proved P3/R30-1 gives Theta(C7) <= vartheta * exp(-F_{s0}^{-1}(c)(1-u1/s0)) < vartheta. W1-LOGIC-02 records the DAG G2 ∧ C1_alln ∧ SP => Theta(C7) < vartheta, with the exact n=2 C1 certificate on the recorded branch conditional only on G2.
- Equivalent matrix forms: W1-SPEC-02 bordered-pencil inertia (|T|,1,0) for every KKT minimiser (CONJECTURE, identity PROVED); W1-STAT-01 says g_n''(beta)=n Lambda_n(s)-Phi_n(s)<=0 <=> Phi_n>=E_q[a]/n at every KKT minimiser, strictly stronger than LC on the window (CONJECTURE; its all-s extension is numerically REFUTED); W1-GAME-03 reads LC/C1 as second-variation/ESS stability of the replica-symmetric overlap q (identity PROVED to 1.4e-17; missing Theta_n>=0).
- First tests already passed (self-declared): C1 = .260627141366 at the n=2 s=.60 branch, .230685610836 at the n=3 33-code branch; truncated hierarchy C_0..C_5 all >0. n=3 shows no n=2 small spectral sector (effective rank 18.10 vs 6.36 at n=2), so a low-dimensional proof must be genuinely all-n.
- Next computations: (a) evaluate C1/C_m at n=3 and n=4 KKT branches and search for a counterexample; (b) evaluate W1-STAT-01 g'' on the n=3 branch s in [.56,.60]; (c) attempt the 2-replica/Hessian block against C1 on the n=2 branch; (d) write the nonlinear SDPI/entropy-power inequality G of W1-IT-02; (e) the 343-state Lambda_3 theta-body SDP at the 33-code. Owners (proposed): W1-IT lead, W1-SPEC, W1-STAT, W1-GAME; VER independent replay.
- Why it is first: it is the only chain where every implication arrow is already recorded proved except the three named open nodes, and the open nodes have concrete equivalent matrix/inequality formulations. It is not a theorem yet.

### Tier B — live all-n rate or spectral-point candidates (definite quantity, one large missing lemma)

**Rank 2. W1-GEOM-01 — three-point harmonic recoupling and the three-point rate L3.**
- path_to_theta: L3 := lim b_n^(1/n), where b_n is the translation-invariant B_n-symmetrised 3-point Bachoc–Vallentin/Lasserre SDP value on C7^n (b_n >= alpha(C7^n), supermultiplicative by Thm 34-T1.3). If a recoupled dual block certifies L3 <= c < vartheta, then Theta <= L3 < vartheta directly. Conjecture in the memo is the opposite (L3=vartheta), which would close this route as vartheta-tight; the signed invariant is rho_n=b_n/vartheta^n (0.93209 at n=2, 0.96194 at n=3).
- Missing: L-GEOM-1 (recoupled degree-2 harmonic block is an n-independent all-n dual; non-negligibility of the harmonic defect); upper anchor L3<=vartheta not proved here.
- Next: n=4 B4-block 3-point SDP (index set 2,321 = 7^4-3^4+1; 31 vertex orbits; 9,514 pair orbits) on a solver host — not run on the author host (no cvxpy/CLARABEL). Owner: W1-GEOM + VER + OPS.

**Rank 3. W1-REP-03 — stable type-limit SDP via the B_n type algebra (beta3).**
- path_to_theta: beta3 := sup over consistent level-3 type moment families; limsup alpha(C7^n)^(1/n) <= beta3, so beta3<vartheta => Theta<=beta3<vartheta. This is the Step-23 R2 / AG-1 card restated with verified type counts: pair types 25/325/2,925/20,475 and triple types 172/14,878/862,924/37,752,925 for n=1..4.
- Missing: ML-TL (type-limit SDP value is a valid upper bound; projective consistency and n-uniformity) and the unrun first calibration: n=2 pair-type LP (325 vars) must equal vartheta^2=11.006915699; then add the 14,878-index triple PSD block (sparse; dense about 1.8 GB per block). Owner: W1-REP with W1-COMB (flag-algebra LP).

**Rank 4. W1-REP-01 + W1-CONIC-02 — Gamma3 invariant block SDP and parity-adapted sparse subcone (F3).**
- path_to_theta: if an all-n tensor-compatible family of level-3 (Gamma3) dual certificates has rate L3<vartheta, then Theta<=L3<vartheta. The finite first object is the n=2 G-invariant Gamma3 SDP (20 Wedderburn blocks; all-monomial max block 58,565 = 27.4 GB dense; squarefree max 38,916 = 12.1 GB dense; Sigma m^2=21,008,955,902 all / 9,276,400,710 squarefree). A value <vartheta^2=11.006915699 (and >10) would be a new finite-n upper bound, NOT an asymptotic theorem.
- Exact parity decomposition (W1-CONIC-02): 2,869,685 = 60,025 + 902,776 + 1,906,884; 49 blocks of order 1,225, 18,424 blocks of order 49, 1,906,884 scalars. Proper sparse subcone Gamma3^[1,5] (drop the parity-3 blocks); Gamma3^[5] already killed by 1,098,090 negative squarefree coefficients (example -1.9954242100577964). No SDP run in Wave 1.
- Missing: L-CONIC-2 (build the sparse SDP) and ML-Gamma3 (all-n dual sequence/type limit). Next: compose parity split with Wedderburn reduction and solve sparse n=2 SDP at s=3/5; independent VER replay of W1-REP-01 character counts. Owners: W1-CONIC + W1-REP + OPS + VER.

**Rank 5. W1-TENSOR-02 — Escape C circular-limit spectral transfer.**
- path_to_theta: if the Circular-Extension Lemma CEL holds and g_lambda is monotone, the circular graph-limit point gives Phi(C7)=g_lambda(G_{7/2})=vartheta(C7)-3lambda/32<vartheta, hence Theta<vartheta. No explicit finite C7^2 evaluator yet.
- Missing: CEL, monotonicity of g_lambda (KT-T2), and an explicit finite evaluator. F1 closure residues depend on S34 T2.1/T2.2(1) (conditional). Next: prove CEL; run KT-T2 on the recorded grid; evaluate g_lambda(G_{7/2}) at a candidate lambda. Owner: W1-TENSOR.

**Rank 6. W1-CONIC-03 — type-symmetric degree-T pseudoexpectation story (Conj L_infinity).**
- path_to_theta (two-sided): a feasible Aut-invariant degree-T pseudoexpectation family with value >=(vartheta-eps)^n for all n proves L_T=vartheta (a no-go for fixed-level SDPs); a dual SOS certificate at fixed T proving L_T<vartheta gives Theta<=L_T<vartheta by AG-1 C2. Finite kill of the naive theta-face ansatz: at n=2 uniform first moment theta^2/49=0.2246309 exceeds the recorded Lasserre bound 10.01098/49=0.2043057.
- Missing: L-CONIC-3 (no story construction); T=2 type-symmetric moment SDP calibration at n=2,3 not run. Owner: W1-CONIC + W1-REP.

**Rank 7. W1-NUM-01 + W1-NUM-03 — arithmetic relaxations D_HN and D_pc/L_pc.**
- W1-NUM-01: Hasse-norm local-global relaxation D_HN is supermultiplicative, Theta<=L_HN<=vartheta; L_HN<vartheta implies Theta<vartheta. Missing lemma P6 (rational HN-admissibility at the n=2 M=11 exact rank-5 LP point; strict interior margin .20510204081632655).
- W1-NUM-03: cyclotomic count-vector relaxation D_pc with Fekete limit L_pc in [Theta,vartheta]; exact n=3 leaf unresolved (D_pc(7,3) in {33..36}, D_int in {35,36}); missing C5,C6 (L_pc<vartheta).
- Next: rational HN search at n=2 M=11; validate local norm checker; compute D_pc(7,3) at 36. Owner: W1-NUM.

**Rank 8. W1-TENSOR-03 — border-subrank defect functional Phi_Q (F9).**
- path_to_theta: Phi_Q is a spectral point (monotone, multiplicative); if Phi_Q(C7)<vartheta then Theta<=Phi_Q(C7)<vartheta. Missing BS: existence of a P3-fitting tensor with Qtilde<vartheta (KT-T3 unrun). Strictly sub-partition-rank is necessary because all T-fitting bounds floor at 3.5>vartheta. Owner: W1-TENSOR.

**Rank 9. W1-OPALG-01 — theta-body domination of the degree-3 tracial NC SDP (F4).**
- path_to_theta: if Tracial_NC(C7^n)<=vartheta^n all n, this is a ceiling (L_NC<=vartheta), not a strict bound; a strict all-n deficit Tracial_NC<= (vartheta-eps)^n would give Theta<=L_NC<vartheta. Observed roots 3.0000, 3.2095747, 3.2786394, 3.3176444 for n=1..4 climb to vartheta. Missing theta-body lemma L1; n=4 gap = theta^4 - recorded feasible = 121.15219320529195 - 121.14885761 = 0.003335595292 (not run: no solver on host). Owner: W1-OPALG + VER.

**Rank 10. W1-TENSOR-01 — multi-axis crossing-wire SWAP approximate catalyst (sole Escape-B residue).**
- path_to_theta: only if the amplification/completion step CA closes with price <vartheta; the exact rank–Crofton Lemma L1 proves H^rk(X)=2 log Q+(sqrt2-1) log C(Q,2) < 2 sqrt2 log Q=H^rk(I_X) for Q=2..6 (negative excess). Missing: CA completion/non-completion theorem. Owner: W1-TENSOR.

**Watch list (not ranked; conditional or theta-strength only):**
- W1-WILD-01c: any holographic entropy-cone inequality valid for every near-theta code + entropy-LP dual certificate R_holo<vartheta => Theta<vartheta. No explicit R_holo, no LP certificate; universal MMI refuted. Owner W1-WILD.
- W1-IT-03: fractional-cover Lambda-Shearer defect (FI-4) gives only Theta<=vartheta (iid uniform theta-design saturates all faces); needs equality-case incompatibility to matter. Owner W1-IT.
- W1-STAT-02: pinning free energy exact identity log(7/Theta)=lim D_n^infinity/n; convexity D_n''>=0 observed n=1..3, beta in [0,5]. This is an equality-route diagnostic, not a strict bound. Owner W1-STAT.
- W1-TCS-02: G2 side gate only. W1-COMB-01/03, W1-REP-02, W1-NUM-02: no all-n path shown (W1-REP-02/W1-NUM-02 char-7 closes only n=3 D1 branch, not Theta).

---

## 5. The 42-card register (per seat; statuses quoted from authors)

Legend: F = frontier(s) named by the author; status = author-declared headline status. 'path' abbreviates path_to_theta. Dependencies/missing steps are the ones the card itself names.

### W1-COMB (w1-comb, task-7)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-COMB-01 | F2 | NUMERICAL | Q-Psi design-strength LP boundary at d=13: T=7 optimum 5,899,655.625072874 vs vartheta^13, ratio 0.999999999999959 (HiGHS status 0); T=8 numerically infeasible (phase-I slack t*=-0.7155461497); T=7 slack -5.1e-15. path: none (LP boundary datum only, no strict bound). Missing: exact rational dual/Farkas certificate; T=8 infeasibility still numerical. |
| W1-COMB-02 | F2 | NUMERICAL negative | Orbit-unsymmetric 4-point/triangle flag-algebra LP on C7^2: 20 orbit variables + 2,401 triangle inequalities, optimum 11.006915699018 = vartheta^2. Kills this lever at n=2. path: none. |
| W1-COMB-03 | F5 | PROVED core + NUMERICAL | Weighted R0 defect theorem TC-COMB-01 (CONDITIONAL on archived R0+B11); corrects FC-1/CJ-3: R0 does NOT imply K-flatness at rate vartheta; all 1,016 C7^3 33-code orbits D in [0.0502197,0.0774424], median 0.0606513, W=delta; no nonempty K-flat independent set at n=2. path: none after correction; missing code-specific D(S_n)=o(1) or Lambda_n g(delta)=o(delta). |

### W1-CONIC (w1-conic, task-10)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-CONIC-01 | F2 | CONDITIONAL | KKT face–Schur stratification of the 49-variable G2 copositive gate (TC-CONIC-1); support blocks PD, G2 <=> 2^20-1 quadratic face sign conditions; A has 20 negative eigenvalues, pseudoinverse Schur 19, naive one-branch line gap 0.619470872; exact QP probe passed. Missing L-CONIC-1 (no face-certificate yet). path: only G2 => C1(2) conditional side gate, then the F6 chain. |
| W1-CONIC-02 | F3 | CONJECTURE (block count proved) | Exact sign-flip parity-block decomposition of Gamma3: 2,869,685 = 60,025+902,776+1,906,884; blocks 49x1225, 18,424x49, 1,906,884x1; proper sparse subcone Gamma3^[1,5] proposed; Gamma3^[5] killed (1,098,090 negative squarefree coefficients). No SDP run. path: finite G2 => C1(2); all-n only via level-3 type limit (L3<vartheta); missing L-CONIC-2 and ML-Gamma3. |
| W1-CONIC-03 | F5 | CONJECTURE | Type-symmetric degree-T pseudoexpectation ('story') for Conj L_infinity; exact theta-face n=2 arithmetic kill (0.2246309 vs <=0.2043057); dual story L_T<vartheta => Theta<vartheta via AG-1 C2; no construction. Missing L-CONIC-3. |

### W1-GAME (w1-game, task-17)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-GAME-01 | F2 | PROVED lemma + NUMERICAL | Symmetric potential-game duality for G2: KKT <=> symmetric Nash; correlated/coarse-correlated equilibrium LP dual is vacuous, optimum = -m = -0.09325707016762994 at s=.60. No-go for that convex relaxation; no path. |
| W1-GAME-02 | F1 | REFUTED | Complement-sacrifice / theta-thetabar interpolation is multiplicative and W32.3-compatible but unsound; interpolation candidate killed (edgeless graph). No path. |
| W1-GAME-03 | F4 | PROVED identity + CONJECTURE | Replica-symmetric overlap coupling q; LC/C1 as second-variation (ESS/AT) condition; identity verified 1.4e-17 at n=2,s=3/5; missing Theta_n>=0. Feeds rank-1 F6 chain. |

### W1-GEOM (w1-geom, task-14)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-GEOM-01 | F1,F3 | CONJECTURE | Three-point harmonic recoupling; b_n=3, 10.259447586, 35.12750962 for n=1,2,3; rho_2=.93209, rho_3=.96194; conjecture L3=lim b_n^(1/n)=vartheta. If L3<vartheta => Theta<=L3<vartheta. Missing L-GEOM-1; n=4 B4 SDP unrun (2,321 indices; 31 vertex orbits; 9,514 pair orbits). |
| W1-GEOM-02 | F5,F1 | PROVED (+ REFUTED subclaim) | Window-doubling dichotomy: Brunn–Minkowski for all measurable windows kills Euclidean non-convex escape; finite-torsion Z7 small-doubling=>coset false (28 non-coset subsets, min ratio 7/6); finite-torsion lane = discrete Bohr sets. No path (no-go). |
| W1-GEOM-03 | F1,F3 | NUMERICAL | Euclidean spherical-code LP on the natural Fourier embedding unbounded (dual infeasible) at n=2 up to degree 80 and n=2,3 two-constant up to 40; 33-code not a spherical 2-design (defect 0.23447). No path from this embedding. |

### W1-IT (w1-it, task-6)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-IT-01 | F6 | CONJECTURE | Response–Dirichlet C1 budget: C1=2Var_p(h)+E_q[a]-Var_q(r)>=0 <=> Theta_n+E_q[(h(X)-h(Y))^2]>=0; positive at n=2 (.260627141366) and n=3 33-code (.230685610836); n=2 exact conditional on G2. C1_alln => LC; with SP => Theta<vartheta. Missing all-n proof. |
| W1-IT-02 | F6 | CONJECTURE | Nonlinear SDPI / entropy-power defect: need G with F_s(G(x))<=x-eps; first slack values F_s(Lambda)-Delta (.268,.307); no explicit G written. Supplies SP. |
| W1-IT-03 | F6 | CONJECTURE | Fractional-cover Lambda-Shearer defect (FI-4) and code-aware charge; survives n=3 33-code (+.03489785), n=4 108-code (+.108763); weight-only FS_theta route REFUTED numerically. theta-strength only (no strict path unless equality case impossible). |

### W1-LOGIC (w1-logic, task-18)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-LOGIC-01 | F5 | CONDITIONAL | Boolean Nullstellensatz degree barrier: any degree-d refutation of independent-set system needs d>=alpha(G)+1; bounded-degree unconstrained-multiplier NS is asymptotically vacuous. Proof complete in memo; independent grader pending; char-p p<=number_of_vertices open; extension-variable/IPS not covered. |
| W1-LOGIC-02 | F2 | CONDITIONAL | Proof-obligation DAG G2 ∧ C1_alln ∧ SP => Theta<vartheta; exact n=2 C1 certificate on recorded branch conditional on G2. Premises open. |
| W1-LOGIC-03 | F1 | PROVED | Two-point coherent-configuration/Delsarte functor collapses to vartheta; homotopy invariants blind on C5 vs C7; surviving categorical routes need >=3-point data or a new monoidal spectral point. No path. |

### W1-NUM (w1-num, task-12)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-NUM-01 | F5 | CONDITIONAL + CONJECTURE | Hasse-norm local-global filter D_HN, supermultiplicative, Theta<=L_HN<=vartheta; L_HN<vartheta => Theta<vartheta; exact rank-5 n=2 Galois-covariant LP interior margin .20510204081632655; my 'rational HN-admissibility at n=2 M=11' leaf open; missing P6. |
| W1-NUM-02 | F5 | CONJECTURE | Characteristic-7 Frobenius–socle/apolar 48-dimensional F7 fitting for M2; construction not built; if built only closes/raises char-7 n=3 branch, no all-n path (missing ML-M2-alln). |
| W1-NUM-03 | F5 | CONDITIONAL + CONJECTURE | Cyclotomic count-vector relaxation D_pc and Fekete amplifier L_pc in [Theta,vartheta]; n=3 leaf D_pc(7,3) in {33..36}, D_int in {35,36}; missing C5,C6 for L_pc<vartheta. |

### W1-OPALG (w1-opalg, task-9)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-OPALG-01 | F4 | CONJECTURE | theta-body domination: degree-3 anchored tracial moment SDP Tracial_NC(G)<=vartheta(G) for every vertex-transitive G (all-n ceiling); missing theta-body lemma L1; n=4 theta^4=121.15219320529195 vs recorded feasible 121.14885761, gap 0.003335595292. Needs strict all-n deficit for strict Theta. |
| W1-OPALG-02 | F4 | CONJECTURE | Tracial rigidity alpha_tr(G)=alpha(G) for every finite graph (Universe I); predicts alpha_tr(C7^2)=10; no proof. No-go for the tracial programme if true. |
| W1-OPALG-03 | F4 | REFUTED positivity (exact NUMERICAL) | Free-cumulant/Ursell transform: exact table n<=3; kappa_4(nu_C5)=-25/16<0; p3/p4=97/1133; positivity route refuted; archived decimal (0.97,0.924898) normalisation discrepancy registered. |

### W1-REP (w1-rep, task-13)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-REP-01 | F3 | NUMERICAL | Wedderburn block reduction of D7≀S2-invariant Gamma3 Gram cone at n=2: 20 blocks; all-monomial max 58,565, squarefree max 38,916; Sigma m^2=21,008,955,902 all / 9,276,400,710 squarefree; m_trivial 7,639 all / 5,061 squarefree. F3 orbit-count audit corrected in §8. Missing ML-Gamma3; block SDP unrun. |
| W1-REP-02 | F5 | CONJECTURE | Modular p=7 representation theory: Loewy layers (n=2: 1,2,3,4,5,6,7,6,5,4,3,1); A(C7) over F7 Jordan 4+3; covariant M2 route no-go; non-covariant Loewy-symbol residual. No Theta path (ML-M2-alln missing). |
| W1-REP-03 | F3 | CONJECTURE | Stable type-limit SDP via B_n type algebra: pair types 25/325/2,925/20,475 and triple types 172/14,878/862,924/37,752,925 (n=1..4); beta3<vartheta => Theta<=beta3<vartheta; missing ML-TL; n=2 calibration unrun. |

### W1-SPEC (w1-spec, task-8)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-SPEC-01 | F2 | CONJECTURE | Inertia-constrained Schur-complement certificate for the n=2 G2 copositive gate; KT-SPEC-02 rank-r shape unrun (no PSD solver on host); chain only to G2. |
| W1-SPEC-02 | F6 | CONJECTURE (identity PROVED) | Bordered-pencil inertia form of the all-n LC budget; equivalent to LC; n=1 inertia (4,1,0) at checked s; missing C_m>=0 all n (or L1'); attack by Loewner monotonicity/effective resistance. Feeds F6. |
| W1-SPEC-03 | F1 | REFUTED candidate; Theorem A PROVED | Schatten-p fitting family collapses: F_p(G)=number_of_vertices for every graph and p>=1; failed new-point probe. Only live spectral avenues: Escape C (W1-TENSOR-02) and weighted-pentagon type LP (S1). |

### W1-STAT (w1-stat, task-15)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-STAT-01 | F4 | CONJECTURE (window) | Thermodynamic second law: g_n''(beta)=E_q[a]-Phi_n(s)=n Lambda_n(s)-Phi_n(s); g_n''<=0 <=> Phi_n>=E_q[a]/n at every KKT minimiser (stronger than LC), window s in [u1,.60]. All-s extension REFUTED numerically at n=2: support jump 14->12 near s=.707; g''>0 on s in [.708,.90]. Feeds F6. |
| W1-STAT-02 | F4 | exact identity + CONJECTURE | Pinning free energy D_n(beta)=log(7^n / E(abs(I))); exact log(7/Theta)=lim D_n^infinity/n; convexity D_n''>=0 observed n=1,2,3, beta in [0,5]; equality route only. |
| W1-STAT-03 | F4 | NUMERICAL no-go | Lee–Yang/Newton real-rootedness degree test excludes no candidate degree at n=2 (10..200) or n=3 (33..120); Newton lower bounds 5.44 and 12.70 far below alpha_n; no corridor move. |

### W1-TCS (w1-tcs, task-16)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-TCS-01 | F5,F2 | PROVED | Pólya/Handelman nonnegative-coefficient certificate impossible at exact s=3/5 G2: rational S20 zero p*, degree-8 witness coefficient -445050014976/1534511<0, so no r>=0; exact arithmetic. No-go; no bound. |
| W1-TCS-02 | F2 | CONJECTURE (local leaf PROVED) | Rational interval KKT branch-and-bound for G2; local S20 KKT+SOSC leaf verified (slack 51358/7672555; min tangent LDL pivot 1651237276/5361238125); full rational exclusion tree not built. G2 side gate only. |
| W1-TCS-03 | F5,F2 | PROVED (CG ID conditional) | Odd-cycle closure of edge relaxation value 49/3 on C7^2 (25/3 on C5^2) via 196/100 triangles, both > vartheta^2; under external Gerards–Schrijver this is first Chvátal closure -> rank-1 CG no engine. |

### W1-TENSOR (w1-tensor, task-11)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-TENSOR-01 | F1 | PROVED finite lemma + CONJECTURE | Crossing-wire SWAP approximate catalyst (sole Escape-B residue); rank–Crofton Lemma L1 H^rk(X)=2logQ+(sqrt2-1)log C(Q,2) < 2sqrt2 logQ=H^rk(I_X), verified Q=2..6; missing CA completion. Path only if CA gives price<vartheta. |
| W1-TENSOR-02 | F1 | CONDITIONAL | Escape C circular-limit spectral transfer; triple-crossing ansatz; Phi(C7)=g_lambda(G_{7/2})=vartheta-3lambda/32<vartheta; missing CEL, g_lambda monotonicity (KT-T2), finite C7^2 evaluator. |
| W1-TENSOR-03 | F9 | CONJECTURE | Border-subrank defect functional Phi_Q (strictly sub-partition-rank); if Phi_Q(C7)<vartheta then Theta<=Phi_Q(C7)<vartheta; missing BS (a P3-fitting tensor with Qtilde<vartheta); KT-T3 unrun. |

### W1-WILD (w1-wild, task-19)

| Card | F | Status | Result, path and missing step |
|---|---|---|---|
| W1-WILD-01 | F1,F4,F5 | REFUTED / CONJECTURE / CONDITIONAL | Holographic MMI entropy-cone cut on zero-error code entropies: universal MMI REFUTED by explicit 28-code in C7^3 (MMI=-0.149260 nats); high-rate form CONJECTURE; conditional rate cut R_holo<vartheta, no explicit R_holo or LP certificate. |
| W1-WILD-02 | F1 | PROVED | Causal-order Alexandrov antichain-width transfer unavailable: C7 not a comparability graph (0 of 128 orientations transitive), hence no poset comparability graph for C7^n any n. No path. |
| W1-WILD-03 | F1 | PROVED | Geodesic/single-region volume ceiling with cliqueness multiplicity bound 2^n gives only (7/2)^n=3.5^n>vartheta; theta-blind; multi-region correlations are the only residue. No path. |

---

## 6. Dependency / proof-obligation map (shared nodes)

### 6.1 The F6 chain in one picture

    G2 (n=2 finite gate) ---> exact C1(2,s) certificate on recorded branch [W1-LOGIC-02; conditional]

    W1-IT-01: C1_alln >=0  -->  Theta_n >=0  -->  Phi_n >=0 (LC)
       equivalent forms: W1-SPEC-02 bordered-pencil inertia; W1-STAT-01 window concavity (stronger); W1-GAME-03 second variation

    W1-IT-02: SP  (exists s0, c>0, forall n: Delta_n(s0)>=c)
           |
           +-- with LC, via recorded proved P3/R30-1 --> Theta <= vartheta*exp(-F_{s0}^{-1}(c)(1-u1/s0)) < vartheta

    W1-LOGIC-02: G2 AND C1_alln AND SP  =>  Theta(C7) < vartheta    (CONDITIONAL; premises open)

### 6.2 Other independent chains

    W1-GEOM-01 --L-GEOM-1--> L3<vartheta => Theta<=L3<vartheta
    W1-REP-03 --ML-TL------> beta3<vartheta => Theta<=beta3<vartheta
    W1-REP-01 + W1-CONIC-02 --ML-Gamma3--> all-n Gamma3 rate<vartheta; finite n=2 SDP is only finite-n
    W1-TENSOR-02 --CEL + KT-T2--> Phi(C7)=vartheta-3lambda/32<vartheta
    W1-TENSOR-03 --BS-----> Phi_Q(C7)<vartheta
    W1-CONIC-03 --L-CONIC-3--> dual certificate L_T<vartheta => Theta<vartheta (or Story => no-go)
    W1-NUM-01 --P6-------> L_HN<vartheta;  W1-NUM-03 --C5,C6--> L_pc<vartheta
    W1-OPALG-01 --L1------> all-n ceiling; strict all-n deficit needed
    W1-TENSOR-01 --CA-----> Escape-B residue price<vartheta
    W1-IT-03 --FI-4-------> theta-strength only unless equality case impossible
    W1-WILD-01c --entropy LP--> R_holo<vartheta (no value yet)

### 6.3 Shared open nodes / missing lemmas (what must be proved, not what was re-proved)

| Node | Statement (short) | Used by | Status / next |
|---|---|---|---|
| G2 | recorded rational n=2 branch is global minimiser of m_2(s), s in [u1,.60] | all F6 chain; W1-LOGIC-02; G2 side gates | OPEN; K2 gap 1.35e-4 at .60; three proof systems live |
| C1_alln | C1(n,s)>=0 at every KKT minimiser, all n, window | W1-IT-01, W1-LOGIC-02 | OPEN; n=2/3 numerical support only |
| SP | exists s0,c>0 forall n Delta_n(s0)>=c | W1-IT-02, W1-LOGIC-02, STAT-01 | OPEN; no inequality G yet |
| O3 / window concavity | Phi_n >= E_q[a]/n (equiv g_n''<=0) for all n in window | W1-STAT-01 | OPEN; all-s extension refuted |
| L-CONIC-1 | all 2^20-1 face sign conditions Q_I>=0 on R_I | W1-CONIC-01 | OPEN; no certificate |
| L-CONIC-2 | build sparse Gamma3^[1,5] SDP after symmetry reduction | W1-CONIC-02, W1-REP-01 | OPEN; no SDP run |
| L-CONIC-3 | type-symmetric story moments for fixed T | W1-CONIC-03 | OPEN; n=2,3 T=2 calibration unrun |
| L-GEOM-1 | recoupled degree-2 harmonic block is an n-independent all-n dual | W1-GEOM-01 | OPEN |
| ML-Gamma3 | all-n Gamma3 dual sequence with rate <vartheta | W1-REP-01/TC1, W1-CONIC-02 | OPEN |
| ML-TL | type-limit SDP value beta3 is a valid upper bound; n-uniformity | W1-REP-03 | OPEN |
| CEL | circular-extension lemma for graph-limit spectral transfer | W1-TENSOR-02 | OPEN |
| KT-T2 | g_lambda monotone on the recorded grid | W1-TENSOR-02 | OPEN scalar check |
| BS | exists P3-fitting tensor with Qtilde<vartheta | W1-TENSOR-03 | OPEN; KT-T3 unrun |
| P6 | rational HN-admissibility at n=2 M=11 | W1-NUM-01 | OPEN; local-norm checker unvalidated |
| C5, C6 | L_pc<vartheta and exact D_pc(7,3) leaf | W1-NUM-03 | OPEN |
| L1 | theta-body SDP equals vartheta(G) for vertex-transitive G | W1-OPALG-01 | OPEN |
| ML-M2-alln | all-n char-7 rank inequality rate<vartheta | W1-REP-02, W1-NUM-02 | OPEN; n=3 only not Theta |
| CA | crossing-wire catalyst completion/non-completion | W1-TENSOR-01 | OPEN |
| TC-COMB-01 premises | archived R0 + B11 | W1-COMB-03 | CONDITIONAL on archived facts |
| S34 T2.1/T2.2(1) | conditional closure premise for Stage-41/Gen2 partition-rank floor 3.5 | F1 adjudication (W1-TENSOR) | CONDITIONAL; failure reopens seal |
| D_n convexity | D_n''(beta)>=0 | W1-STAT-02 | observed n=1..3 only |

---

## 7. Exact next computations and owner assignment slate

The owner column is the INT assignment proposal; it becomes effective when the lead/PMO writes it onto the task board (INT cannot create or reassign shared tasks). Role hats are those of WAVE1_SEAT_BRIEFS §3: VER = Verification Lead, CRO = Cross-Reference Officer, RTL = Red Team Lead, FPL = Formal Proof Lead, OPS = Operations Lead, PMO = Program Manager. All computation is CPU-only unless explicitly authorized; cost notes are the seats' own, no arbitrary caps.

| # | Exact next computation (acceptance / kill rule) | Depends on | Proposed owner | Cost note |
|---|---|---|---|---|
| N1 | Re-run the F3 parity Burnside check independently and record the correction: 181/2397/5061 orbits; ordered pairs 9,199,810 / 2,079,209,134 / 9,276,400,710; total 7,639 = 181+2397+5061. Kill if any count differs. | none | VER + CRO + RTL | <1 s stdlib (INT already ran; see §8) |
| N2 | Re-run W1-REP-01 character/multiplicity table (KT-REP-01) and confirm 20 blocks / sums; record that 5,061 is only the parity-5/squarefree orbit count. | N1 | VER + W1-REP | 0.10 s CPU |
| N3 | G2 face certificates (L-CONIC-1): enumerate/certify the 2^20-1 face sign conditions after S20 symmetry reduction, or find one SDP dual witness in a face. Kill if a face fails. | G2 branch data | W1-CONIC | SDP; symmetry reduction first |
| N4 | G2 inertia-Schur rank-r test (KT-SPEC-02): run the rank-r Schur shape with a PSD solver on corrected K2 rows; kill shape if all r<=6 fail. | G2 branch data | VER (with W1-SPEC) | PSD solver on solver host |
| N5 | G2 rational interval KKT branch-and-bound: extend the verified local S20 leaf to the full rational exclusion tree on s in [u1,.60]. Acceptance: exact rational tree leaves; kill on a feasible point below m_cand. | s=3/5 leaf VERIFIED | W1-TCS | exact rational arithmetic; tree size open |
| N6 | C1 all-n attack: (a) evaluate C1/C_m at n=3 and n=4 KKT branches; (b) test the 2-replica/Hessian block against C1 on the n=2 branch; (c) try SOS on the 5–6-state lumped n=2 chain; (d) evaluate STAT-01 g'' on the n=3 branch s in [.56,.60]. Kill C1 on any negative point. | C1 identity, G2 branch data | W1-IT lead + W1-SPEC + W1-STAT + W1-GAME | small CPU; OPS artifacts |
| N7 | Write and calibrate the W1-IT-02 nonlinear SDPI/entropy-power inequality G with F_s(G(x))<=x-eps; first numbers F_s(Lambda)-Delta = .268,.307. Kill if no G exists or SP fails at a KKT point. | LC (C1) | W1-IT | symbolic + small SDP |
| N8 | 343-state Lambda_3 theta-body SDP at the n=3 33-code, and the CMI-charge numeric on the same code (the cheapest next IT computation). | 33-code KKT point | W1-IT + VER | SDP of 343 states |
| N9 | Compose parity split (W1-CONIC-02) with the Wedderburn block table (W1-REP-01); build Gamma3^[1,5] n=2 SDP at s=3/5 and compute value. Acceptance: <vartheta^2=11.006915699 and >10 gives a finite new bound; ==vartheta^2 kills this truncation; infeasible -> need parity-3 blocks. | N2, L-CONIC-2 | W1-CONIC + W1-REP + OPS + VER | sparse block SDP; largest block 58,565 (27.4 GB dense all) / 38,916 (12.1 GB squarefree) |
| N10 | Type-limit n=2 calibration: 325-variable pair-type LP must equal vartheta^2=11.006915699; then add the 14,878-index triple-type PSD block (sparse; dense ~1.8 GB per block) and check for a drop. | ML-TL | W1-REP + W1-COMB | CPU; sparse |
| N11 | n=4 three-point B4-block SDP: 2,321 indices; 31 vertex orbits; 9,514 pair orbits; compute b_4 and its root. If L3<vartheta certified at some order -> corridor move. | L-GEOM-1 | W1-GEOM + VER + OPS | SDP on solver host (author host had no cvxpy) |
| N12 | Escape C: prove CEL, run KT-T2 (g_lambda monotonicity), evaluate a finite C7^2 evaluator of g_lambda(G_{7/2}); kill on non-monotone lambda or CEL counterexample. | d_Delta Thm 34-T2.B1 | W1-TENSOR | small exact/numeric |
| N13 | F9 BS test (KT-T3): construct a P3-fitting tensor with Qtilde<vartheta, or certify a lower bound; also compute Phi_Q(C7) if an evaluable family exists. | Strassen Qtilde facts | W1-TENSOR | pure tensor / SDP |
| N14 | Arithmetic leaves: rational HN search at n=2 M=11 (validate local norm checker); exact D_pc(7,3) at 36; build the char-7 48-dim fitting module (with W1-REP-02). | P6; C5,C6 | W1-NUM | exact rational/linear algebra |
| N15 | OPALG theta-body n=4 test: theta^4=121.15219320529195 vs recorded feasible 121.14885761, gap 0.003335595292; solve/verify on a solver host (record that SCS n=4 121.234920 is infeasible and excluded). | L1 (theta-body lemma) | W1-OPALG + VER | SDP on solver host |
| N16 | COMB certificates: exact rational dual/Farkas certificates for Q-Psi d=13 T=7/T=8; re-run 33-code defect spectrum; optionally extend to the 980 d=2 optima. | none for rerun | W1-COMB + VER | 43.6 s T=7, 33.4 s T=8, 65.4 s phase-I HiGHS |
| N17 | STAT follow-ups: g'' at n=3 window; D_n'' at n=4; check whether Phi_n-E_q[a]/n is the response-chain Dirichlet form of W1-IT-01. | W1-IT-01 | W1-STAT + W1-IT | exact coefficient data / small QP |
| N18 | WILD high-rate holographic entropy inequality: state the restricted inequality valid on every near-theta code and produce an entropy-LP dual certificate R_holo<vartheta (none exists yet). | W1-WILD-01 | W1-WILD | LP / proof search |
| N19 | Process close-out: record F3 correction in ledger notes; complete duplicate/verification records for all 42 cards; store crossref graph edges (message-level accepted links not yet graph records); append redteam/chimera verdicts when landed. | card admission | CRO + VER + RTL + PMO | n/a |

Note on 'assigned owners' for the 14 field seats: the current assignments are in §1.1 (owner agents w1-* and shared task ids). No seat has been reassigned by this report. The owner slate above is a proposal for the next wave.

---

## 8. F3 correction (resolved; include in the ledger)

### 8.1 What was disputed

- AMENDMENT_1.md:8 states F3 Gamma3 restricted-symmetry counts 181/2397/5061 monomial-orbit and 9.2M/2.08B/9.28B ordered-pair-orbit counts as 'our new computations'. WAVE1_SEAT_BRIEFS.md:26 repeats the frontier. REDTEAM_PLAN_AUDIT.md:97 flagged them as unsourced.
- W1-REP-01 (§3, provenance audit line 71) reported a literal D7≀S2 orbit count of 7,639 (all degree-5 monomials) / 5,061 (squarefree), said only 5,061 and 9.28B match F3, and declared 181, 2397, 9.2M and 2.08B 'not reproduced' / UNVERIFIED. W1-TCS §9 repeated the warning and used none of these numbers.
- The red-team task-20 description already announced the resolution: 'Brute-force check already confirms |O|=1 orbit count 181 (60025 monomials/G392), so W1-REP's "not reproducible" flag is wrong; record correction.' (WAVE1_REDTEAM.md itself is not yet on disk.)

### 8.2 The resolution: F3 counted parity sectors; all six numbers are exact

G = D7≀S2, |G|=392, acts on the 49 variables of Z7^2. Split the degree-5 monomials (2,869,685 = C(53,5)) by parity r = number of variables with odd exponent; the parity is G-invariant. This is the same split used in W1-CONIC-02:

| parity r | monomials | structure | G-orbits | ordered pair orbits |
|---:|---:|---|---:|---:|
| 1 | 60,025 | 49 blocks x 1,225 (x_i y^beta, abs(beta)=2) | **181** | **9,199,810** |
| 3 | 902,776 | 18,424 blocks x 49 (x_T y_l) | **2,397** | **2,079,209,134** |
| 5 | 1,906,884 | squarefree C(49,5), scalars | **5,061** | **9,276,400,710** |
| total | 2,869,685 | all degree-5 monomials | **7,639** | 21,008,955,902 (= all Sigma m_lambda^2) |

Exact Burnside values computed by INT (pure stdlib, <1 s): for r=1,3,5, sum over g in G of fix_r(g) = 70,952 / 939,624 / 1,983,912, which divided by 392 gives 181 / 2,397 / 5,061; sum fix_r(g)^2 = 392 x (9,199,810 / 2,079,209,134 / 9,276,400,710). The six advertised magnitudes 181 / 2,397 / 5,061 and 9.2M / 2.08B / 9.28B match these exactly (the pair counts rounded). Also 181+2,397+5,061 = 7,639 = W1-REP-01's m_trivial (all); 5,061 = its squarefree m_trivial. W1-REP-01's own squarefree Sigma m_lambda^2 = 9,276,400,710 and all Sigma m_lambda^2 = 21,008,955,902 are consistent with the parity-split totals.

### 8.3 Required correction wording (for CRO/ledger; files are frozen by scope)

- F3 arithmetic is CONFIRMED, not UNVERIFIED: the six numbers are exact orbit/ordered-pair-orbit counts of D7≀S2 on the parity-1/3/5 degree-5 monomial sectors. The F3 line should name the parity sectors to avoid the ambiguity with the full-module orbit count 7,639.
- W1-REP-01's audit paragraph must retract '181 and 2397 are not obtainable from this action' and the 'not reproduced' list: they are obtainable and exact as parity-1 and parity-3 counts; 9.2M and 2.08B are the matching ordered-pair counts (9,199,810 and 2,079,209,134). The 20-block Wedderburn table, its multiplicities, Sigma m^2 and the block dimensions are unaffected and stand as a separate true decomposition.
- W1-TCS §9's F3 note should drop the provenance warning ('Red Team's KT-F3 provenance warning stands'); no W1 claim relies on the disputed interpretation in any case.
- W1-CONIC-02 and W1-REP-01 give two different, complementary decompositions of the same module (sign-parity blocks; D7≀S2 Wedderburn blocks). They are not duplicates and not contradictory: parity split first, then Wedderburn inside each parity sector, is the natural combined reduction (see N9).

---

## 9. Remaining holes, unresolved disputes and flags

### 9.1 Process holes

1. **Red-team and chimera missing.** WAVE1_REDTEAM.md and WAVE1_CHIMERAS.md are absent (task-20/task-21 in_progress). This report cannot report their top-5 live cards, top-5 killed claims, audited duplicates or chimera rank; add them as an addendum when landed. (The task-20 description's F3 sentence is used only for cross-check, not as a substitute for the file.)
2. **Independent verification pending for every numeric claim.** No author numeric result has been independently replayed by VER. Statuses are author-declared; INT only cross-checked F3. Duplicate review and CRO admission are pending for all 42 cards; message-level accepted links are not yet graph edges.
3. **Calibration red-team has not run.** Several cards report PASS/N-A self-declarations; W1-REP-03 explicitly has C5 NOT RUN; W1-OPALG-01 solver test not run; no shared RT-CAL/RT-PA/RT-CX verdicts exist yet.
4. **F1 wording.** AMENDMENT_1 F1 remains conditionally suspended; W1-TENSOR supplies the adjudication. The recorded closure premise S34 T2.1/T2.2(1) remains conditional; failure reopens the seal.
5. **Tooling provenance.** archive_search.py path defect and index rebuild were reported; seats used read-only FTS5 queries or temporary patched copies. Lead reports the index repaired. Re-run independent archive queries under CRO/ARCH before final admission.

### 9.2 Mathematical holes (top-level)

- **No all-n proof of any strict upper bound.** The F6 chain needs all-n C1 (W1-IT-01), SP (W1-IT-02), and G2 for its n=2 certificate. None is proved.
- **All candidate routes have an explicit missing lemma:** L-GEOM-1 (GEOM-01), ML-TL (REP-03), ML-Gamma3/L-CONIC-2 (REP-01/CONIC-02), CEL + KT-T2 (TENSOR-02), BS (TENSOR-03), L-CONIC-3 (CONIC-03), P6 (NUM-01), C5/C6 (NUM-03), L1 (OPALG-01), CA (TENSOR-01), ML-M2-alln (REP-02/NUM-02). See §6.3.
- **G2 remains open** with K2 gap 1.35e-4 at s=.60; even if closed it is a finite side gate. K1/K2 SDP values are recorded but not a certificate.
- **W1-STAT-01 all-s extension is false** (n=2, support jump at s~.707, g''>0 on [.708,.90]); only the window remains. Do not cite the all-s form.
- **Near-u1 numeric branches** in W1-STAT are unstable; the memo excludes them from claims.
- **W1-COMB-01 T=8 infeasibility is numerical** until an exact rational/Farkas dual certificate exists; T=7 optimum is numerical (HiGHS status 0) and needs exact certification.
- **W1-TCS-03** equates odd-cycle closure with first Chvátal rank only under an external untrusted theorem (Gerards–Schrijver); the exact LP value 49/3 stands without it. No strong-product composition law for Chvátal rank is known.
- **W1-LOGIC-01** proof complete but ungraded; char-p p<=|V| and extension-variable/IPS proof systems are outside its scope.
- **W1-OPALG-03** archived decimal pair (0.97,0.924898) for p3/p4 is inconsistent with 97/1133=.0856134157; normalisation reconciliation is pending. The archived SCS n=4 value 121.234920 is recorded infeasible and excluded.
- **W1-NUM-01** local norm checker not validated end-to-end; rational HN leaf open. **W1-NUM-03** n=3 leaf open. **W1-NUM-02** construction not built.
- **W1-REP-02/NUM-02** char-7 route cannot move Theta by itself: even with M2, the n=3 record is below the rise threshold; need an all-n char-7 rate (missing).
- **W1-WILD-01b/01c** no numerical LP certificate and no explicit R_holo. **W1-IT-03** theta-strength only unless the equality case is excluded. **W1-STAT-02** is an equality-route diagnostic, not a strict bound.
- **W1-CONIC-02 Gamma3^[5] killed** (1,098,090 negative squarefree coefficients); the sparse Gamma3^[1,5] SDP was never run; dense block sizes (58,565 all / 38,916 squarefree) require sparse/matrix-free methods.
- **W1-OPALG-01** n=4 feasible-vs-theta gap is tiny (0.003335595292) and the feasible value is recorded, not re-solved; theta-body lemma L1 is the load-bearing unproved step.

### 9.3 Unresolved disagreements / conflicts to record

| Item | Status after integration |
|---|---|
| F3 counts (W1-REP-01/W1-TCS vs AMENDMENT_1) | **Resolved** by INT Burnside check in §8: six numbers exact on parity sectors; correct W1-REP/W1-TCS notes. |
| W1-CONIC-02 parity blocks vs W1-REP-01 Wedderburn blocks | **Not a conflict.** Different decompositions (sign-parity; isotypic); compose them. |
| W1-STAT-01 all-s vs window | Author self-refuted all-s numerically; window claim survives as CONJECTURE only. |
| W1-COMB-03 vs FC-1/CJ-3 | Author corrects the rate-to-defect inference; FC-1/CJ-3 contrapositive should be withdrawn unless a new rate-to-defect lemma is proved. |
| W1-GEOM-02 small-doubling=>coset subclaim | Author self-refuted by 28 non-coset Z7 subsets (min ratio 7/6); main BM no-go stands. |
| Red-team / chimera verdicts | Missing; any ranking/kills from them not yet reconciled with this report. |

### 9.4 Frontier status after Wave 1 (for the next slate)

| Frontier | Wave-1 state |
|---|---|
| F1 Family 379 Escape B/C | Adjudicated stale as written; only residues W1-TENSOR-01 (CA) and W1-TENSOR-02 (CEL, Escape C); closure conditional on S34 T2.1/T2.2(1). |
| F2 G2 global optimality | Open finite gate; face–Schur (L-CONIC-1), inertia-Schur (KT-SPEC-02), rational KKT B&B (global tree); CE/CCE LP and Pólya/Handelman killed. Not a corridor mover alone. |
| F3 Gamma3 restricted symmetry | Arithmetic confirmed (§8); 20-block Wedderburn + parity split; no block SDP run; ML-Gamma3/L-CONIC-2 and type-limit n=2 calibration unrun. |
| F4 free probability/spin glass/cavity | W1-OPALG-01 theta-body ceiling (L1 open), W1-OPALG-02 rigidity, W1-OPALG-03 positivity refuted; W1-STAT-01 window concavity, W1-STAT-02 pinning convexity, W1-STAT-03 no-go; W1-GAME-03 second variation. No all-n result. |
| F5 number theory / exact algebraic structure | W1-NUM-01 D_HN and W1-NUM-03 D_pc conditional; W1-NUM-02 char-7 proposal; W1-TCS-01 Pólya no-go, W1-TCS-03 odd-cycle value; W1-LOGIC-01 NS barrier (conditional). |
| F6 C1 / Phi_n / SP response–Dirichlet (TOP PRIORITY) | Still the best bet; W1-IT-01 C1, W1-IT-02 SP, W1-SPEC-02 equivalent inertia, W1-STAT-01 window concavity, W1-GAME-03 second variation, W1-LOGIC-02 DAG. All-n C1 and SP open; G2 open. |
| F7 Branch-A / aperiodic construction | Not advanced by any W1 card; W1-GEOM-02 removes the Euclidean non-convex window escape and reduces finite torsion to discrete Bohr sets. No construction claim. |
| F8 theta-rank / Conj L_infinity | W1-CONIC-03 story gives a two-sided plan (L-CONIC-3 open) and the theta-face arithmetic kill; no new value. No L_T<vartheta result. |
| F9 strictly sub-partition-rank invariants | W1-TENSOR-03 border-subrank Phi_Q; BS open; no evaluation. |

---

## 10. Recommended integration actions for the lead / PMO

1. Accept this file as task-22 delivery; leave redteam/chimera as the two outstanding Wave-1 deliverables and attach an addendum when they land. Do not treat their missing ranking as agreement with the INT ranking above.
2. Record the F3 correction in the next ledger update (or as an addendum note): six counts confirmed with parity-sector interpretation; retract the W1-REP-01/W1-TCS provenance warning paragraphs.
3. Put N1 (independent F3 replay) and N2 (W1-REP-01 block replay) at the front of the VER queue; they are sub-second and remove the only arithmetic dispute in Wave 1.
4. Prioritise F6 all-n attempts N6/N7 and the cheap n=3/n=4 branch checks before any large SDP: they test the top-ranked chain directly. Keep G2 work alive as a parallel finite gate (N3–N5), not as the corridor claim.
5. Run N9 (Gamma3 sparse SDP) and N10 (type-limit n=2 calibration) on the solver host; both are finite and decide whether the F3 route is live. Use OPS artifact paths and VER independent reruns.
6. Do not cite G2 as a theorem, do not cite any self-declared PROVED as admitted, and do not use W1-STAT-01's all-s form. Preserve the absent redteam/chimera gap explicitly in the Wave-1 status memo.

---

## Appendix A — F3 Burnside verification (INT, reproducible description)

Group action: G = D7≀S2, order 392 = 14^2 x 2, acting on the 49 points (i,j) in Z7^2 by (x,y) -> (d1(x), d2(y)) and optional coordinate swap, with d1,d2 in D7 = {x -> +x+b, x -> -x+b : b in Z7}. Monomials are degree-5 exponent vectors on 49 variables. For each g compute its cycle type on the 49 variables; count fixed degree-5 monomials of parity r (r odd = 1,3,5 = number of variables with odd exponent) by DP over cycles (a cycle of length L assigned exponent e contributes degree eL and parity L if e odd). Then Burnside: orbits = (1/392) Sum_g fix_r(g); ordered pair orbits = (1/392) Sum_g fix_r(g)^2.

- parity 1: Sum fix = 70,952 -> 181; Sum fix^2 / 392 = 9,199,810.
- parity 3: Sum fix = 939,624 -> 2,397; Sum fix^2 / 392 = 2,079,209,134.
- parity 5: Sum fix = 1,983,912 -> 5,061; Sum fix^2 / 392 = 9,276,400,710.
- all degree 5: orbit count 7,639 = 181+2,397+5,061; ordered pair orbits 21,008,955,902 = Sigma m_lambda^2 reported by W1-REP-01; unordered pair orbits 10,504,763,496 = Sigma m_lambda(m_lambda+1)/2.


## Appendix B — One-line status index of all 42 cards

PROVED: COMB-03, GAME-01, GEOM-02, LOGIC-03, TCS-01, TCS-03, WILD-02, WILD-03.  
NUMERICAL: COMB-01, COMB-02, GEOM-03, REP-01, STAT-03.  
CONJECTURE: CONIC-02, CONIC-03, GAME-03, GEOM-01, IT-01, IT-02, IT-03, NUM-02, OPALG-01, OPALG-02, REP-02, REP-03, SPEC-01, SPEC-02, STAT-01, STAT-02, TCS-02, TENSOR-01, TENSOR-03.  
CONDITIONAL: CONIC-01, LOGIC-01, LOGIC-02, NUM-01, NUM-03, TENSOR-02.  
REFUTED: GAME-02, OPALG-03, SPEC-03, WILD-01.

*End of WAVE1_INTEGRATION.md — w1-integrator, task-22, tree-bba8c42c2ad1a828. No commit.*
