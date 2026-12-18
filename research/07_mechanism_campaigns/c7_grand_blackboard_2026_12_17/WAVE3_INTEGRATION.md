# WAVE 3 INTEGRATION — C7 GRAND BLACKBOARD v2

**Timeline:** tree-bba8c42c2ad1a828 · task w3-integrate  
**Shared task:** task-34 (revision 2; owner w3-integrator)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md` only. No commit. No other file modified.  
**Inputs read:** all three Wave-3 reports in full — `WAVE3/W3_C1SP.md` (task-32), `WAVE3/W3_B4.md` (task-33), `WAVE3/W3_G2F.md` (task-31) — and `WAVE2_INTEGRATION.md` in full; targeted context from `WAVE1_INTEGRATION.md` §4 (frontier labels and ranking rule) and the source numbers quoted in the W3/W2 reports. The independent Wave-3 verification report `WAVE3_VERIFY.md` (task-35, w3-verifier) was in progress and not present in `WAVE3/` at write time; no independent verification of any W3 result is claimed here.

**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and `Theta(C7) = vartheta(C7)` remain open. **No Wave-3 result moves the corridor; this memo makes no corridor claim.**

**Status conventions.** `author-PROVED` / `author-exact` — author proof or exact computation, independent grader pending; `VERIFIED` — independently replayed; `NUMERICAL` — floating-point solver evidence; `RETRACTED`, `REFUTED`, `OPEN`, `UNRESOLVED` as in WAVE2_INTEGRATION. No status is promoted by this integration; no CRO admission, ledger row, crossref edge, or commit is produced.

---

## 0. BOTTOM LINE

1. **0/3 Wave-3 reports move the corridor; none establishes an all-n bound.** Wave 3 returns numerical KKT diagnostics for C1/Phi/SP (W3-C1SP, task-32), exact rational G2 F-branch leaves plus numerical SOS-3 evidence (W3-G2F, task-31), and a numerical B4 three-point SDP value (W3-B4, task-33). No new theorem about Theta(C7) is proved. The corridor and both open alternatives `Theta < vartheta` and `Theta = vartheta` are unchanged.
2. **W3-C1SP: no C1<0 point; new n=3 support-73 KKT candidate; SP composition template killed.** No recorded branch or multistart KKT hit in the n=2,3,4 scans has C1<0; the smallest recorded branch value is 0.230685611 (n=3 33-code, s=.60) and the smallest scanned hit 0.176264514 (non-global, n=2, s=.60). C1>=0 remains OPEN (numeric support only). A 300-start scan at n=3, s=.60 found a support-73 KKT point with m=0.0285949417144582, below the 33-code 0.0286046394945827 and the block 0.0286234571801637; it has on-support KKT residual 2.1e-17, off-support slack 1.3000e-5, tangent Hessian PSD (min positive eigenvalue 2.2e-16; W_S minimum eigenvalue 0.0109844), C1=0.260015497, Phi-E=1.541378565, Delta=0.162384102. It is a **lower-of-record numerical KKT candidate, not a global certificate**; independent check is pending and an INT local numeric replay of the printed Appendix A weights agrees (§1.1). Corrected window curvature Phi-E>0 on the sampled global branches but not for all local KKT points (n=2,s=.60: 20/300 have Phi-E<0, worst -0.056134575); the statement must carry the global-minimiser qualifier. The literal W1-IT-02 concave-G composition template is **IMPOSSIBLE** (elementary author lemma); SP itself is not refuted (observed floor Delta=0.132092, n=3 33-code .60). The 343-state Lambda_3 theta-body was not run.
3. **W3-G2F: all |I|=2,3,4 F leaves are now exact rational at s=3/5; 1,565 of 262,415 face orbits closed (all 6,195 faces of sizes 1–4, 0.6%); 260,850 orbits (k=5–20) remain OPEN.** Of the 50/285/1225 orbit reps at k=2/3/4, the 47/284/1224 nonvacuous reps have rational conic-product certificates (c rounded at D=10^5, exact Q_I and exact rational LDL with all 29 pivots >0); the 3/1/1 vacuous reps have exact rational Farkas certificates R_I={0}. With W2's 5 singleton orbits this is 1,565 closed orbits: 1,558 rational conic-product + 7 rational Farkas. All exact claims are author-exact pending independent grader. SOS degree 3 is numerically positive on seed_active (+2.4372746568e-4) and on 10/11 W2-failing faces, with one k=15 face at -7.8871e-5. DNN+CP gives no gain; Handelman degree 3 is infeasible on seed_active; no counterexample was found. L-CONIC-1 and G2 remain OPEN.
4. **W3-B4: numerical b4 bracket [119.5367099074, 119.5367122133], b4^{1/4}=3.3065517534, rho4=0.9866656702; theta-tightness strengthened.** b4 passes the pre-registered window [116.541,121.152], exceeds C23^4=112.7853146981 (ratio 1.05986), and lies 1.6155 below theta^4=121.1521932053. The deficit trend is 1-rho_n = 0.06791 -> 0.03806 -> 0.01333 for n=2,3,4 and n(1-rho_n)=0.13582 -> 0.11417 -> 0.05334 — the direction predicted for L3=theta, stronger than the flat ansatz guess b4~117.5, but finite-n numerical evidence only. The numerical floor improves to L3 >= b4^{1/4}=3.3065517534. **L3=theta and L3<theta both remain OPEN; O3 (b_n<=theta^n) is not separately proved.** The SDP is `AlmostSolved` with an approximate dual certificate, not an exact rational certificate; no corridor move.
5. **Corrections and bookkeeping carried forward.** (i) W3-G2F reruns the W2 CP census and records k=12 5/8 failures where W2 reported 6/8; the borderline face has t=+1.0e-5 at the t<=1e-9 threshold — a solver-borderline discrepancy, not a theorem. (ii) W3-B4 corrects the finite-n supermultiplicativity reading: for n=4 the finite constraint is only max(b2^{1/2},(b3 b1)^{1/4})=3.203997..., while 3.2750338 is the asymptotic floor b3^{1/3}; both are below the new b4^{1/4}. (iii) The global-minimiser qualifier on Phi>=E and the scope of the degenerate s=u1 endpoint must be respected; the s=u1 scan contains 287/300 KKT hits with Phi-E<0 and min m equals m2(u1), which W3-C1SP does not classify. (iv) All W2 retractions/refutations stand unchanged (CH-02 exact certificate RETRACTED; TDD REFUTED; g_lambda killed for all lambda>0; beta3=L3 REFUTED/unformulated).
6. **W3 independent verification is pending.** `WAVE3_VERIFY.md` / task-35 (w3-verifier) was still in progress at write time. All new W3 claims in this memo carry author-level status only; W3-01/W3-02 (Gamma3 repair), W3-04/W3-05 (I/N branches), W3-09/W3-10, the Lambda_3 SDP and the W3-12 ledger intake were not reported in this wave.
7. **Frontier bottom line.** F6 remains rank 1 (only complete conditional chain to Theta<vartheta), but its SP composition route is now closed and C1/SP are still unproved. F2 is the strongest finite progress (exact rational F leaves of all sizes 1–4) and remains a finite gate only. O-GEOM-L3 now has the sharpest non-F6 finite-n signal, with theta-tightness strengthened and no all-n certificate. F3 is unchanged from W2.

---

## 1. SCOPE, EVIDENCE STATE, AND WHAT THIS INTEGRATION REPLAYED

### 1.1 Verification state

| layer | source | what it covers | verdict |
|---|---|---|---|
| Wave-3 diagnostic report | `W3_C1SP.md` (task-32; W3-06+W3-07) | C1 / Phi / Hessian / SP diagnostics, elementary impossibility lemma | author-reported; NUMERICAL except the Section 4.2 lemma (author proof); independent replay pending |
| Wave-3 G2 F-branch report | `W3_G2F.md` (task-31; W3-03) | exact rational F leaves k=2–4; DNN+CP, Handelman-3, SOS-3; counterexample tests | exact leaves author-exact pending grader; all SDP values NUMERICAL; independent replay pending |
| Wave-3 B4 report | `W3_B4.md` (task-33; W3-08) | B4 three-point SDP: geometry, slice SDP, solver bracket | author-reported NUMERICAL bracket; independent replay pending |
| Wave-2 integration | `WAVE2_INTEGRATION.md` | W2 statuses, frontier slate, obligations | quoted context; no W2 status changed by W3 |
| Independent Wave-3 audit | `WAVE3_VERIFY.md` (task-35, w3-verifier) | replay support-73 candidate, b4 bracket/structure, spot-check | **IN PROGRESS; absent from WAVE3/ at write time; not cited** |
| INT local replay | this task (local Python 3.15.0, NumPy 2.5.4, CPU only) | W3-C1SP Appendix A support-73 witness; arithmetic of b4 derived numbers; G2F/B4 counts | agrees to rounding; a replay, not independent grading |

**INT local replay details.**

- **W3-C1SP support-73 witness.** Parsed the 73 support indices and 73 12-significant-digit weights from Appendix A (`W3_C1SP.md:234`); at s=.60 built W_s^{otimes3} with the reported base-7 lexicographic indexing and recomputed: m=0.028594941714481 (reported 0.0285949417144582); on-support KKT residual max 8.9e-14 (reported 2.1e-17; the printed rounded weights are slightly less exact than the author's full-precision vector); off-support slack 1.30002204367e-5; E=0.471528130166; Vh=0.161030500423; Var_q(a)=0.652973071090; Theta=0.140616059921; C1=0.260015496932; Phi=2.012906695314; Phi-E=1.541378565149; Delta=0.162384101711; Lambda=0.157176043389; support-Hessian minimum eigenvalue 0.010984420306. All reported candidate numbers reproduced to printed rounding. The parsed weights sum to 1.000000000000398 (report: 1.0000000000000002).
- **b4 arithmetic.** Recomputed theta^4=121.1521932052919; b4/theta^4=0.9866656702191562; 1-rho4=0.0133343297808438; the n(1-rho_n) sequence; b4^{1/4}=3.306551753366279 and dual root 3.3065517693122506; b4/C23^4=1.0598605876 and fourth-root ratio 1.0146404818; finite-n supermultiplicativity floor max(b2^{1/2},(b3 b1)^{1/4})=3.2039973929; window position 0.6497.
- **G2F/B4 counts.** 50+285+1225=1560; +5 singleton orbits = 1,565; all faces sizes 1–4 = 20+190+1140+4845=6,195; 262,415-1,565=260,850 open (0.596% closed). B4 dims d_lambda and multiplicities m_lambda (as listed in W3-B4 §2) satisfy sum d^2=384, sum d*m=2321, sum m=486, sum m^2=18604, sum (d*m)^2=584553, sum m(m+1)/2=9545.
- **Not replayed here:** the B4 solver bracket and residual audit were not re-solved; no exact rational LDL certificate was re-run; no independent verification of either SDP is claimed. These are the objects assigned to w3-verifier task-35.

**This integration promotes no status, writes no ledger row, creates no crossref node, and commits nothing.**

---

## 2. WAVE 3 OUTCOMES, CARD BY CARD

### 2.1 W3-C1SP — all-n C1, corrected pressure curvature, Hessian blocks, SP/SDPI gate (task-32; W3-06+W3-07)

**Overall status: C1>=0, LC/Phi>=0, SP and corrected window concavity all remain OPEN. No C1<0 point found; new n=3 support-73 lower-of-record KKT candidate; literal W1-IT-02 concave-G composition template is IMPOSSIBLE (author lemma); 343-state Lambda_3 not run. No corridor move.**

| item | status after W3 | evidence / caveat |
|---|---|---|
| C1>=0 on recorded n=2,3,4 branches | **OPEN; NUMERICAL support** | all recorded branch values C1>0; minimum recorded branch C1=0.230685611 (n=3 33-code, s=.60); smallest n=2 global-branch C1=0.260627141 at s=.60; n=4 .60 product 0.521254283 |
| 300-start-like C1 kill search | **NUMERICAL: no C1<0; no counterexample** | n=2 (300 starts at u1,.56,.58,.60): 300/274/300/300 KKT hits, min C1 .427842481/.273345371/.219594798/.176264514; n=3 .60: 300 starts, 300 hits, min C1 .201252570; n=4 .60: 100 starts, 100 hits, min C1 .308891552 |
| new n=3 support-73 KKT candidate | **NUMERICAL lower-of-record KKT; not a global certificate; independent check pending** | m=.0285949417144582, 73 support; on-support residual 2.1e-17; off-slack 1.3000e-5; tangent Hessian PSD (min positive eigenvalue 2.2e-16; W_S min eigenvalue .0109844); C1=.260015497; Phi-E=1.541378565; Delta=.162384102; Lambda=.157176043. Beats block at s=.59, block lower at s=.585. INT replay agrees (§1.1) |
| corrected pressure curvature Phi-E = -g'' | **OPEN; NUMERICAL support on sampled global branches; literal all-KKT reading false** | n=3 window minima: block .624675 (s=.565); 33-code 2.20929 (s=.597); new branch 1.0686 (s=.59); n=4 product 4.13458/5.34991/1.48857/2.02571 at u1/.56/.58/.60. Local KKT: n=2 s=.60 20/300 with Phi-E<0 (worst -.056134575, m=.09410244>m2(.60)); n=2 u1 287/300 with Phi-E<0 (min -.58711995) |
| 2-replica / bordered Hessian block | **identity PROVED algebra; inertia NUMERICAL** | C1=2<u,(2I-K)u>_p-(Var_q(a)-E); B_C1=[[A,u],[u^T,(Var_q(a)-E)/2]], A=(2I-K)^{-1} on T, Schur complement -C1/2, inertia (dim T,1,0) iff C1>0; verified on n=2 branches and n=3 33-code / n=4 .60 points (Schur complement to 1e-14); B_Phi analogously for Phi. Covariance block R=[[Vh,Kuu],[Kuu,Vh]] is automatically PSD and gives only C1=Theta+2 lambda_min(R)>=Theta; p-weighted tangent Hessian is local stability only |
| SP entropy floor | **OPEN; not refuted** | observed floor Delta=0.132092 (n=3 33-code, s=.60); new n=3 branch Delta=.162384; n=4 .60 .181535; no sampled KKT point has Delta<=0; recorded slacks F_s(Lambda)-Delta .268338806 (n=2) and .307221424 (n=3) |
| literal W1-IT-02 concave-G composition template | **IMPOSSIBLE (author-PROVED lemma, pending independent grader); template KILLED; SP not killed** | any concave nondecreasing G:[0,inf)->[0,inf), G(0)=0 with F_s(G(x))<=x-eps on some (0,x0] is identically zero; then condition (i) Lambda<=G(Delta) fails at every KKT point since Lambda>0. Even without concavity, (ii) is incompatible with the recorded n=3 point. Proof in W3-C1SP §4.2 |
| 343-state Lambda_3 theta-body | **NOT SEEDED / NOT RUN** | only the 49-state Lambda_2 script exists (`checks/fi4_test.py`); W1-IT-03 leaves the 343-state SDP as an unrun next falsifier |
| corridor | unchanged | no corridor claim |

**New n=3 support-73 candidate — the exact record.** `W3_C1SP.md` §0 item 2 and Appendix A: 300-start FISTA (seed 12345, 150 Dirichlet(1) + 150 random-support Dirichlet(1), 10000 iterations, then refinement) at n=3, s=.60; start index 221 before refinement. Support indices and weights are listed in Appendix A (not repeated here). It lies below the recorded 33-code m=.0286046394945827 and block m=.0286234571801637. It also beats the grid block branch at s=.59 (.028363375 vs .028365582) while the block is lower at s=.585 (.028232968 vs .028242782); the branch ordering is not uniform across s. **This is a numerical KKT local candidate; no global optimality is claimed.** Independent verification was requested (task-35, w3-verifier); any promotion of it to a recorded branch must wait for that replay, and no branch-table replacement is made in this integration memo.

**Multistart scan table (W3-C1SP §2.5).** All tested KKT hits have C1>0. The scan also reconfirms that local non-global KKT points can violate TDD and Phi-E; TDD remains dead.

| n | s | starts | KKT hits | min C1 | min(Phi-E) | #(Phi-E<0) | min(C1-E/n) | #(TDD<0) | min m among KKT |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | u1 | 300 | 300 | .427842481 | -.58711995 | 287 | -.052807101 | 23 | .09085197228 |
| 2 | .56 | 300 | 274 | .273345371 | .05637932 | 0 | .018457446 | 0 | .09116299813 |
| 2 | .58 | 300 | 300 | .219594798 | .063974829 | 0 | .0019855841 | 0 | .09226538771 |
| 2 | .60 | 300 | 300 | .176264514 | -.056134575 | 20 | -.022344085 | 11 | .09325707017 |
| 3 | .60 | 300 | 300 | .201252570 | .034882123 | 0 | .031404997 | 0 | .02859494171 |
| 4 | .60 | 100 | 100 | .308891552 | .557626005 | 0 | — | — | .00880997280 |

For completeness, the C_m ladders (C0..C5) are all positive and increasing to Phi in every listed row (e.g. n2 .60 S20: .171004665, .260627141, .338033761, .406847507, .468463699, .523852552; n3 .60 new: .140616060, .260015497, .354485126, .432962854, .499836140, .557964230; n4 .60 product: .342009331, .521254283, .676067522, .813695015, .936927397, 1.04770511). No negative C_m was recorded.

**Scope note on the u1 endpoint.** W2-CH03 placed the corrected window concavity on (u1,3/5]. The W3-C1SP scan at n=2, s=u1 records 287/300 KKT hits with Phi-E<0 and min m equal to m2(u1)=.09085197228; the report does not classify whether any of those negative hits are global minimisers. The recorded u1 branch value Phi-E=2.06728958 is positive, but this does not settle the degenerate endpoint face. Treat the u1 endpoint as unresolved and keep the global-minimiser qualifier explicit.

---

### 2.2 W3-G2F — CH-01 F-branch exact extension (task-31; W3-03)

**Overall status: L-CONIC-1 OPEN; G2 not proved; not refuted. Exact rational F leaves now cover all |I|=2,3,4 at s=3/5 (with W2 singletons: 1,565/262,415 orbits = all 6,195 faces of sizes 1–4; 0.6%). SOS degree 3 is numerically positive on seed_active and 10/11 W2-failing faces; no counterexample. No corridor move.**

**Exact rational coverage (author-exact; pending independent grader; s=3/5, S20)**

| k | orbits | CP exact | vacuous (Farkas) | min SDP t | max SDP t | min exact LDL pivot (face) |
|---:|---:|---:|---:|---:|---:|---|
| 2 | 50 | 47 | 3 | .0286864774 | .6074942989 | .0340951323 ([9,18]) |
| 3 | 285 | 284 | 1 | .0102535874 | .4966259013 | .0132395946 ([9,44,45]) |
| 4 | 1225 | 1224 | 1 | .0016736211 | .4017383161 | .0020416172 ([9,31,44,45]) |

- All nonvacuous reps used denominator D=10^5 with no escalation; c rounded to integers, exact rational Q_I and C_I, exact rational symmetric LDL of P_I=Q_I-Σ c_ab sym(l_a l_b); all 29 pivots > 0. The three vacuous k=2 reps are [4,36], [16,17], [16,24]; the k=3 rep is [16,17,23]; the k=4 rep is [16,17,23,24]; exact Farkas margins min_j (C_I^T y)_j: 1.0099981490, 1.0055897872, 1.0291571445, 1.0045849408, 1.0029008945.
- Worst exact pivot is face [9,31,44,45] at D=1e5, a rational with 419-bit numerator and 428-bit denominator (~0.002041617174446668). The SDP margins reproduce W2's census: min/max t as in the table.
- Together with W2-CH01 §5.1's 5 singleton orbits (3 rational CP + 2 rational Farkas): **5+50+285+1225 = 1,565 orbits**, i.e. **all 6,195 faces of sizes 1–4** (20+190+1140+4845). This is 0.6% of 262,415 orbits; **260,850 orbits (k=5–20) remain OPEN**. No full cover, no G2 proof.

**Stronger certificate classes on the failing faces (all NUMERICAL)**

| class / test | result |
|---|---|
| DNN+conic-product (add entrywise-nonnegative N) | no gain: optimum equals CP optimum on all 13 seed-999 sampled faces and all 11 W2-failing faces (max abs(Delta)=4.57e-7 and 2.48e-8); seed_active stays -0.00464646; DNN alone on seed_active -0.3514 |
| Handelman degree 3 on seed_active | **infeasible**: LP T(x)Q(x)=Σ c_abc l_a l_b l_c, c>=0; 4,495 rows, 10,660 columns, 1,813,370 nnz; HiGHS-IPM status 8 in 25.1 s; FISTA max residual ~1.42. Obstruction for this class, not a G2 kill |
| SOS degree 3 on seed_active | **numeric positive**: moment optimum +2.4372746568e-4 (CLARABEL optimal_inaccurate, ~85–100 s); 4,960 moments, 30×30 M1 block, 39 localizing 30×30 blocks, 465 T=1 equalities; dual Gram blocks all PSD (min eigenvalue 3.28e-8), coefficient identity residual <=3.97e-7 away from constant 2.4356e-4. **Not rationalised** |
| SOS degree 3 on the 11 W2-failing faces | positive on 10/11 (range 4.6503e-5 to 7.4700e-4); the exception is k=15 face [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45] with -7.8871e-5. A negative relaxation value is a class failure, not a counterexample |
| Face-condition counterexample tests | no counterexample: 24 targeted faces, 30 SLSQP starts + 120 random LP vertices + 2000 random convex combinations each; minimum SLSQP value 6.68883e-4 (w2fail_4), random vertex 0.0291363, convex combination 0.0117832; seed_active SLSQP min 0.00162065 (improves W2 0.0018489) |

**Status:** exact rational k<=4 leaves author-verified exact pending independent grader; all SOS/CP values NUMERICAL; L-CONIC-1 OPEN; G2 not proved; no admission; no crossref node; no commit. **No certified face point with x_T^T Q_I x_T < 0 was found; the G2 kill test was not triggered.** A failure of a certificate class is not a G2 kill.

**Census reproduction discrepancy (bookkeeping).** W3-G2F reruns the W2 seed-777 census with t<=1e-9 and gets failures k=8 2/8, k=10 2/8, k=12 5/8, k=15 2/8, k=18 0/8. W2 reported k=12 6/8. W3-G2F identifies the borderline face [0,4,7,16,18,20,23,31,33,36,44,45] with t=+1.0e-5; it is a borderline solver value, not a contradiction of any exact claim. Treat the failing census as threshold-sensitive in this one slot.

---

### 2.3 W3-B4 — B4 three-point SDP (task-33; W3-08)

**Overall status: the B4 SDP is feasible and gives a numerical bracket for b4; theta-tightness is strengthened at finite n; no corridor move. L3=theta and L3<theta remain OPEN; L-GEOM-1 stays open.**

**Headline numbers (W3-B4 §0; numerical, AlmostSolved)**

| quantity | value |
|---|---:|
| B4 state set I_4 | 2321 indices (`{0} ∪ {x in (Z/7)^4 : max_i lee(x_i)>=2}`) |
| B4 vertex orbits / pair orbits | 31 / 9514 (9545 including the 31 diagonal orbits) |
| shift-reduced SDP variables | 3665 |
| **b4 (solver primal)** | **119.53670990742003** |
| b4 upper end from returned dual certificate | 119.53671221330139 |
| **b4^{1/4}** (primal; dual root) | **3.306551753366279** (3.3065517693122506) |
| **rho4 = b4 / theta(C7)^4** | **0.9866656702** (1-rho4 = 0.0133343298) |
| 4(1-rho4) | 0.0533373191 |
| theta^4 - b4 | 1.6154832978719185 |
| b4 / C23^4, b4^{1/4} / C23 | 1.0598605876, 1.0146404818 |
| position in pre-registered window [116.541,121.152] | 0.6497 of the interval |

**Structure (exact recomputation by the author).** B4 = C2^4 ⋊ S4, |B4|=384; 20 irreps with dims d_lambda and permutation multiplicities m_lambda as listed in W3-B4 §2 (sum d^2=384, sum d m=2321, sum m=486, sum m^2=18604, sum (d m)^2=584553). The shift union-find reduces 9545 pair-orbit variables to C=3665: 31 diagonal-to-origin equalities (30 nontrivial), 474 edge orbit classes fixed to 0, 16924 triangle-inequality triples (50772 scalar inequalities). CVXPY canonicalization: A shape (64487,3665), nnz 33,984,662; cone dims 505 zero, 54437 nonnegative, 19 PSD blocks with dimensions [31,15,32,30,6,3,58,1,4,35,18,57,56,12,38,15,19,14,42]. The slice reduction replaces the full isotypic d*m blocks (total area 584553) by one multiplicity slice m_lambda per irrep; verified on a random invariant M for all 19 nonzero blocks: max spectral error 3.5e-12, orthonormality residual 8.8e-13, projector residual <=5.6e-14. Slicing is a basis/PSD-equivalence check only; not a proof of the SDP value.

- **Solver runs (wick, 32 CPU, CPU only; Python 3.14.4, cvxpy 1.9.4, clarabel 0.11.1, numpy 2.5.5, scipy 1.18.1):** geometry+shift+slice basis 73.9 s; coefficient blocks 9.5 s; CVXPY model build 12.2 s; get_problem_data 53.6 s; solve 246.4 s (stage-2 total 312.3 s); direct restarts 202.1 s. CVXPY/CLARABEL stage 2 status `optimal_inaccurate` (Clarabel `AlmostSolved`), 42 iterations, value 119.53670990742003. Direct Clarabel restart (tol_* 1e-9, max_iter 2000): `AlmostSolved`, 42 iterations, primal 119.53670990742003, dual bound 119.53671221330139, gap 2.3059e-6. Residual audit: max |Ax+s-b|=1.26e-9, max |A^T y+c|=1.38e-8, min nonnegative-cone dual 6.25e-11, dual PSD block min eigenvalue 4.58e-11, primal z min -3.76e-10; independent primal audit block min eigenvalue W^T M W = -6.78e-9.
- **Bracket:** **b4 in [119.5367099074, 119.5367122133]** (gap 2.31e-6), with an approximate dual certificate; it is **not** a rational/exact certificate and status is `AlmostSolved`. No infeasibility obstruction was hit.

**Calibration trend and theta-tightness (finite-n NUMERICAL; not a proof)**

| n | b_n | b_n^{1/n} | rho_n = b_n/theta^n | 1-rho_n | n(1-rho_n) |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 0.90424983 | 0.09575017 | 0.09575017 |
| 2 | 10.259447586 | 3.20303724 | 0.93209105 | 0.06790895 | 0.13581790 |
| 3 | 35.12750962 | 3.27503380 | 0.96194203 | 0.03805797 | 0.11417391 |
| 4 | 119.5367099 | 3.30655175 | 0.98666567 | 0.01333433 | 0.05333732 |

The relative deficit resumes shrinking (1-rho: .06791 -> .03806 -> .01333; ratio .3504 for n=4 vs n=3); n(1-rho_n) falls .1358 -> .1142 -> .0533. This is the predicted direction for **L3=theta** (T-GEOM-1), is stronger than the flat ansatz guess b4~117.5, and is finite-n numerical evidence only. **Neither L3=theta nor L3<theta is proved.** Because b_n is supermultiplicative, the new value gives the numerical floor **L3 >= b4^{1/4}=3.3065517534**, improving the W1 floor 3.2750338.

**Verdict against pre-registered W1-GEOM-01 tests.** KT-GEOM-1 numeric PASS: b4 in [116.541,121.152] (0.65 of window) and b4^{1/4}=3.30655>=3.2750338; b4<theta^4 by gap 1.334%. No corridor move: b4 is far above C23^4=112.7853147 (ratio 1.05986; fourth-root ratio 1.01464); no new upper bound below theta. **Not proved:** L3=theta, L3<theta, L-GEOM-1, O3 (b_n<=theta^n for all n). **Finite-n caveat:** for n=4, supermultiplicativity gives only b4^{1/4}>=max(b2^{1/2},(b3 b1)^{1/4})=3.203997; 3.2750338 is the n->infinity floor from b3^{1/3}, not a finite-n=4 constraint. The computed b4 clears both.

**Reproducibility:** W3-B4 reproduces n=2 at 10.259447607606406 (W1 record 10.259447586; +2.2e-8) and n=3 at 35.127507462466625 (W1 record 35.12750962; -2.16e-6; slice dual bracket [35.12750746274,35.12751418404] contains the record; the original full-isotypic-block script gives 35.127509619686506). These are solver-tolerance differences, not contradictions. Transient scripts lived outside the repo on wick (`/tmp/w3b4_*`), no commit.

---

## 3. WHAT SURVIVED, WHAT DIED, AND EXACT STATUS LEDGER

### 3.1 Survived / strengthened

- **W3-G2F exact rational F leaves:** all |I|=2,3,4 face orbits at s=3/5 are exact rational leaves (author-exact, pending grader); closed coverage is 1,565/262,415 orbits = all faces of sizes 1–4 (0.6%).
- **W3-G2F SOS-3 numerical evidence:** positive on seed_active (+2.4372746568e-4) and 10/11 W2-failing faces; DNN+CP no gain; Handelman-3 infeasible on seed_active; no counterexample (SLSQP minimum 6.68883e-4).
- **W3-C1SP C1/Phi diagnostics:** no C1<0 among recorded branches or multistart KKT hits for n=2,3,4; corrected Phi-E>0 on sampled global branches; C0..C5 all positive; bordered C1 block identity.
- **New n=3 support-73 lower-of-record KKT candidate:** numerical only, not global; INT replay agrees; independent verification pending.
- **W3-B4 b4 numerical bracket and theta-tightness:** b4=119.5367099..119.5367123, b4^{1/4}=3.3065517534, rho4=.9866656702; improved numerical floor L3>=3.3065517534; theta-tightness finite-n signal.
- **W2 survivors unchanged:** CH-01 exact seed leaf/H1/H2 at s=3/5; CH-02 H-multiplicity/F3 arithmetic; CH-04 W32.3 kill theorem; CH-05 exact configuration counts; F6 core identities; all other W1 live leaves.
- **W2 verified W1 replays unchanged:** `W2_VERIFY.md` 6/6 PASS (quoted W1 numbers only).

### 3.2 Died / retracted / refuted / newly corrected

- **W1-IT-02 literal concave-G composition template:** KILLED by the W3-C1SP §4.2 lemma (any concave nondecreasing G with G(0)=0 satisfying F_s(G(x))<=x-eps on a right neighbourhood of 0 is identically zero; then Lambda<=G(Delta) fails since Lambda>0). This kills the template only; **SP itself is not refuted**. Author-level lemma, independent grader pending.
- **Literal all-KKT reading of corrected window concavity Phi>=E:** false; W3-C1SP records 20/300 local KKT hits with Phi-E<0 at n=2,s=.60 (worst -.056134575, m>m2(.60)) and 287/300 at n=2,u1. The global-minimiser qualifier is mandatory (as W2-CH03 already imposed for TDD); the degenerate u1 endpoint scope is unresolved.
- **W2 CP census k=12 failure count:** W3-G2F gets 5/8 vs W2 6/8; borderline face [0,4,7,16,18,20,23,31,33,36,44,45] has t=+1.0e-5; solver-borderline bookkeeping, not a theorem.
- **W1-GEOM-01 finite-n supermultiplicativity reading:** finite n=4 floor is only max(b2^{1/2},(b3 b1)^{1/4})=3.203997; 3.2750338 is the asymptotic floor b3^{1/3}. Corrected in W3-B4 §4; both below b4^{1/4}.
- **W2 retractions/refutations remain in force:** CH-02 exact certificate RETRACTED; TDD REFUTED; g_lambda killed for all lambda>0; beta3=L3 REFUTED/unformulated. No Wave-3 result revives them.
- **No new G2 counterexample, no C1<0 point, no new upper bound on Theta(C7).**

### 3.3 Master status ledger (after Wave 3; author-level unless marked)

| item | exact status after W3 | evidence note |
|---|---|---|
| certified corridor / truth anchor | **unchanged historical baseline** | no W3 result modifies it; no corridor claim |
| CH-01 exact F leaves k=2,3,4 at s=3/5 | **author-exact; pending independent grader** | 47/284/1224 rational CP (D=1e5, all 29 LDL pivots >0) + 3/1/1 rational Farkas |
| CH-01 F coverage after W3 | **author-exact; 1,565/262,415 orbits = all 6,195 faces of sizes 1–4; 260,850 orbits k=5–20 OPEN** | 5 singleton + 50+285+1225; 0.6% |
| CH-01 conic-product census | **NUMERICAL** | k=12 5/8 vs W2 6/8 at t<=1e-9, borderline face t=+1.0e-5 |
| CH-01 DNN+CP | **NUMERICAL negative result (no gain)** | same optimum; max abs(Delta) 4.57e-7 / 2.48e-8; seed_active -0.00464646 |
| CH-01 Handelman degree 3 on seed_active | **NUMERICAL infeasible (class obstruction)** | HiGHS status 8; LP 4,495×10,660, 1,813,370 nnz; FISTA residual ~1.42 |
| CH-01 SOS degree 3 on seed_active | **NUMERICAL positive; not rationalised** | +2.4372746568e-4; 4,960 moments; 40 PSD Gram blocks (min eig 3.28e-8); coefficient residual <=3.97e-7 |
| CH-01 SOS degree 3 on 11 W2-failing faces | **NUMERICAL positive 10/11; one negative relaxation** | exception k=15 [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45] = -7.8871e-5 |
| CH-01 face-condition counterexample tests | **NUMERICAL: no counterexample** | 24 faces: min SLSQP 6.68883e-4; min vertex .0291363; min convex combo .0117832 |
| L-CONIC-1 / G2 | **OPEN; not proved; not refuted** | exact partial cover only; kill test not triggered |
| C1>=0 on recorded/scanned n=2,3,4 | **OPEN; NUMERICAL support (no C1<0)** | min recorded branch .230685611; min scan .176264514; n=2/3/4 multistart no C1<0 |
| new n=3 support-73 KKT candidate | **NUMERICAL lower-of-record KKT; not global certificate; INT replay agrees; verification pending** | m=.0285949417144582; C1=.260015497; Phi-E=1.541378565; Delta=.162384102 |
| corrected window concavity Phi>=E | **OPEN; NUMERICAL support on sampled GLOBAL branches; literal all-KKT reading false; u1 endpoint unresolved** | n=3 minima .624675/2.20929/1.0686; n=4 product 1.48857–5.34991; local KKT counterexamples at n=2 .60 and u1 |
| bordered C1 block | **identity PROVED algebra; inertia NUMERICAL** | Schur complement -C1/2; inertia (dim T,1,0); verified n=2 branches, n=3 33-code, n=4 .60 |
| SP entropy floor | **OPEN; not refuted; observed floor .132092** | n=3 33-code .60; new branch .162384; no Delta<=0 sampled |
| W1-IT-02 literal concave-G composition template | **IMPOSSIBLE (author-PROVED lemma, pending grader); template KILLED; SP not killed** | W3-C1SP §4.2: any such G is identically zero |
| 343-state Lambda_3 theta-body | **NOT SEEDED / NOT RUN** | only 49-state Lambda_2 script exists |
| B4 SDP b4 | **NUMERICAL bracket, AlmostSolved** | b4 in [119.5367099074,119.5367122133], gap 2.31e-6; no exact certificate |
| b4^{1/4}, rho4 | **NUMERICAL** | 3.3065517534 (dual root 3.3065517693); rho4=.9866656702; 1-rho4=.0133343298 |
| theta-tightness of L3 | **finite-n NUMERICAL signal; L3=theta and L3<theta both OPEN** | 1-rho_n .06791→.03806→.01333; n(1-rho_n) .13582→.11417→.05334 |
| L3 numerical floor | **NUMERICAL: L3 >= 3.3065517534** | from b4^{1/4}; supermultiplicativity; not an exact/all-n certificate |
| CH-02 exact rational certificate | **RETRACTED (W2; unchanged)** | orbit-summed map vs per-monomial target |
| CH-02 sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED (W2; no W3 work)** | corrected SCS boundary only; no point/dual witness |
| CH-03 TDD | **REFUTED (W2; unchanged)** | endpoint global-minimiser counterexample margin -0.080463283182 |
| CH-04 g_lambda ansatz | **REFUTED for all lambda>0 (W2; unchanged)** | W32.3 p=7 complement-product violation |
| CH-05 beta3=L3 | **REFUTED / unformulated (W2; unchanged)** | b2 41-state SDP vs Las3 233-state value |
| F6 conditional chain G2 ∧ C1_alln ∧ SP ⇒ Theta<vartheta | **CONDITIONAL; all premises open; SP composition template killed** | W1-LOGIC-02; no all-n proof |
| Wave-3 independent verification | **PENDING** | task-35 w3-verifier in progress; `WAVE3_VERIFY.md` absent at write time |
| overall corridor | **unchanged** | no corridor movement claimed |

---

## 4. UPDATED FRONTIER SLATE FOR WAVE 4

Ranking rule unchanged: (i) explicit route to a strict corridor move or decisive separation; (ii) number and sharpness of open nodes; (iii) concrete next finite computation with acceptance/kill test; (iv) calibration and prior-art status. Wave 3 created no new all-n upper bound. F6 remains the only complete conditional architecture. F2 has the largest exact gain. I add O-GEOM-L3 as an explicit row (in W2 it appeared as an obligation only) because W3-B4 is the main non-F6 all-n rate check and now carries the strongest finite-n theta-tightness signal. This slate is an integration recommendation, not an admission.

| Priority | Frontier | Wave-3 delta and current status | Wave-4 objective |
|---|---|---|---|
| **1** | **F6 — all-n response–Dirichlet C1 / Phi / SP** | Still the only complete conditional chain. W3-C1SP: no C1<0 at n=2,3,4; new n=3 support-73 candidate; Phi-E>0 on sampled global branches only (all-KKT reading false, u1 endpoint unresolved); bordered C1 block restates the conjecture; literal W1-IT-02 concave-G composition template KILLED; SP open, observed floor .132092; Lambda_3 not run. | Prove C1_alln; replace SP composition by a direct n-uniform entropy-floor inequality; independently verify the support-73 candidate; run the 343-state Lambda_3 test; keep global-minimiser qualifier. |
| **2** | **F2 — G2 global optimality at n=2** | W3-G2F: all card(I)<=4 face orbits are exact rational F leaves at s=3/5 — 1,565/262,415 orbits = all 6,195 faces of sizes 1–4 (0.6%); 260,850 orbits k=5–20 OPEN; SOS-3 numeric positive on seed_active and 10/11 W2-failing faces, one k=15 face negative; DNN+CP no gain; Handelman-3 infeasible on seed_active; no counterexample. | Rationalise SOS-3 Gram certificates; extend exact cover to k=5 and beyond; attack the k=15 negative face with SOS-4/stronger class; define type-I; build N tree; repair Gamma3 (W3-01/02 not done). Finite gate only. |
| **3** | **F3 — Gamma3 restricted-symmetry / level-3 finite cone** | No Wave-3 report. CH-02 exact certificate RETRACTED; sparse-subcone membership UNRESOLVED; full H-invariant Gamma3 never solved. | W3-01/W3-02 still open: solve corrected row-normalised sparse SDP for an exact point or dual witness, else full H-invariant Gamma3. Finite gate only; no all-n bound. |
| **4** | **O-GEOM-L3 — b4 three-point rate (W1-GEOM-01)** | W3-B4: numerical b4 bracket [119.5367099074,119.5367122133], root 3.3065517534, rho4=.9866656702; theta-tightness strengthened (n(1-rho_n) .13582→.11417→.05334); numerical floor L3>=3.3065517534; L3=theta and L3<theta both OPEN; no exact certificate. | Exactify/interval-certify b4; scope b5 (B5 orbits/shift/slice) if tractable; pursue all-n T-GEOM-1/L-GEOM-1 arguments to decide L3=theta vs L3<theta; do not infer L3=theta from finite n. |
| **5** | **F1 — Family 379 Escape B/C** | No Wave-3 progress; only explicit g_lambda ansatz still killed for all lambda>0; CEL conditional fork only; no new sound candidate. | Any new circular ansatz must first pass W32.3 odd-cycle complement products (all odd p>=5) and finite C7^2/soundness; otherwise F1 remains conditionally suspended. |
| **6** | **F4 — free probability / spin glass / cavity** | W3-C1SP provides corrected window-concavity and Hessian diagnostics for n=3,4 (shared with F6); Lambda_3 theta-body NOT RUN. | Corrected window-concavity tests beyond sampled global branches; 343-state Lambda_3 SDP; OPALG-01 n=4; no new all-n result. |
| **7** | **F5 — number theory / exact algebraic structure** | Untouched by Wave 3; W1 open leaves remain (HN P6; D_pc n=3; char-7 modules; Polya no-go; proof-complexity barriers). | Carry forward; promote only if an exact leaf gives an all-n strict bound. |
| **8** | **F7 — Branch-A / aperiodic construction** | No Wave-3 progress. | No active construction; keep dormant unless a genuine periodic-to-aperiodic step is proposed. |
| **9** | **F8 — theta-rank / Conj L_infinity** | No Wave-3 progress; W1 story and theta-face arithmetic kill remain. | L-CONIC-3 construction/calibration only if seeded. |
| **10** | **F9 — strictly sub-partition-rank invariants** | No Wave-3 progress; W1 border-subrank Phi_Q and BS remain. | Construct P3-fitting tensor with Qtilde<theta or close BS. |

**Frontier bottom line.** F6 retains rank 1 because it is the only fully written conditional chain to Theta<vartheta; after W3 its open goals are still C1_alln + SP, with the SP composition template dead, so the SP side needs a genuinely new argument. F2 is the leading finite gate and now has exact rational leaves for all faces of size ≤4. O-GEOM-L3 is the leading non-F6 all-n rate candidate, with a strong finite-n theta-tightness trend but no proof either way. F3 is untouched. No frontier moves the corridor now.

---

## 5. PROOF OBLIGATIONS AND DEPENDENCY MAP

### 5.1 F6 dependency picture (after Wave 3)

```
G2 (finite n=2 gate: W_2^⊗2 - m_2(s) J in COP_49, s in [u1,3/5])
   |   [OPEN: exact F leaves only for |I|<=4 at s=3/5; 260,850 orbits k=5-20 open;
   |    SOS-3 numerical only; CH-02 sparse Gamma3 still unresolved]
   +--> exact C1(2,s) certificate on recorded branch becomes unconditional

C1_alln: C1(n,s;p) >= 0 for all n, s in window, every global KKT minimiser
   |   [OPEN; W3-C1SP numerical support n=2,3,4; new n=3 support-73 KKT candidate]
   +--> Theta_n >= 0  -->  Phi_n >= 0 (LC)

SP: exists s0 in (u1,3/5), c>0, forall n: Delta_n(s0) >= c
   |   [OPEN; observed floor .132092 (n=3 33-code .60);
   |    W1-IT-02 literal concave-G composition template IMPOSSIBLE (W3-C1SP 4.2)]
   |
W1-LOGIC-02: G2 AND C1_alln AND SP  ==>  Theta(C7) < vartheta(C7)

Corrected window concavity (separate strengthening; GLOBAL minimisers only):
   g_n'' = E - Phi <= 0 iff Phi >= E  on (u1, 3/5]
   [W3-C1SP: numerical support on sampled global branches; literal all-KKT reading false;
    u1 endpoint unresolved]
```

### 5.2 Numbered proof obligations (status after Wave 3)

| ID | obligation (precise) | current status / blocking fact |
|---|---|---|
| **O-G2** | Prove `A_s = W_s^{⊗2} - m_cand(s) J_49 in COP_49` for `s in [u1,3/5]` (recorded S21/S20 branches), with exact rational/document certificate. | **OPEN.** Exact partial F cover now all card(I)<=4 (1,565/262,415 orbits) at s=3/5; 260,850 orbits k=5–20 open; SOS-3 numerical on seed_active and 10/11 W2-failing faces; Gamma3 unresolved. G2 alone does not move corridor. |
| **O-CH01-F** | Prove L-CONIC-1: for all nonempty `I subset S20`, `x_T^T Q_I x_T >=0` on `R_I`. | **OPEN.** Author-exact for all card(I)<=4 at s=3/5: 1,565 orbits = all 6,195 faces of sizes 1–4 (47/284/1224 rational CP + 3/1/1 rational Farkas at k=2/3/4, plus W2 singletons). 260,850 orbits k=5–20 remain; no full cover. |
| **O-CH01-F-SOS3** | Rationalise the degree-3 SOS dual Gram certificates (seed_active + 10 positive W2-failing faces); resolve the k=15 negative face `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` with SOS-4 or another class; extend to k>=5. | **NEW, OPEN.** Values NUMERICAL positive except one negative relaxation; not rationalised; failure of a class is not G2 kill. |
| **O-CH01-I/N** | Define a genuine type-I cone (`E_s` rank<=r etc.), test r<=6; define type-N rational boxes and build global exact tree covering K_s for both branches and all `s in [u1,3/5]`. | **UNFORMULATED / NOT RUN.** W1/W2 status; W3 did not address; natural PSD reading of I vacuous; N only local s=3/5 leaf. |
| **O-CH02-REPAIR** | Solve corrected sparse Gamma3 system `D_s^{-1} A_map x + c = a` at s=3/5; produce exact rational PSD/slack certificate or exact dual infeasibility witness. | **UNRESOLVED; no W3 work.** Corrected SCS boundary only; no exact point; no dual witness. Then optionally full H-invariant Gamma3 incl. parity-3 blocks. |
| **O-N3-73** | Independently reproduce the W3-C1SP n=3 support-73 witness from Appendix A; confirm local KKT, C1, Phi, Hessian; then global-check by branch continuation / other solvers. | **OPEN / PENDING.** INT numeric replay agrees to rounding; task-35 (w3-verifier) in progress; no global optimality claimed. |
| **O-C1** | Prove `C1(n,s;p) = 2 V_h + E - Var_q(r) >= 0` (equiv `Theta_n + E_q[(h(X)-h(Y))^2]>=0`) for all n and window s, every global KKT minimiser. | **OPEN; NUMERICAL support n=2,3,4 (no C1<0); new n=3 KKT candidate.** TDD remains dead; no all-n proof; block identities are equivalent restatements. |
| **O-SP** | Prove entropy floor: exists `s0 in (u1,3/5), c>0` with `Delta_n(s0)>=c` for all n. | **OPEN; observed floor .132092 (n=3 33-code .60); no Delta<=0 sampled.** W1-IT-02 literal concave-G composition template is **IMPOSSIBLE** (W3-C1SP §4.2); a new, genuinely different proof route is needed. |
| **O-PHI** | Optionally prove corrected window concavity `Phi_n >= E_q[a]` (equiv `g_n''<=0`) on `s in (u1,3/5]` at every GLOBAL minimiser. | **OPEN; NUMERICAL support on sampled global branches n=2,3,4; literal all-KKT reading false; u1 endpoint unresolved.** W1-STAT-01 form has factor-n slip corrected in W2. |
| **O-GEOM-L3** | Prove L-GEOM-1 / compute `b4` and decide whether `L3 := lim b_n^(1/n) < vartheta`. | **OPEN.** W3-B4: numerical b4 bracket [119.5367099074,119.5367122133], b4^{1/4}=3.3065517534, rho4=.9866656702; theta-tightness strengthened at finite n; numerical floor L3>=3.3065517534; no exact certificate; L3=theta and L3<theta both open. |
| **O-GAMMA3-ALLN** | ML-Gamma3: all-n Gamma3 dual sequence/rate `<vartheta` (not just finite n=2). | **OPEN; no construction.** W2 only attempted finite n=2 sparse cone and failed certification; W3 no work. |
| **O-TYPE-LIMIT** | If `beta3` is retained, define an explicit n-uniform SDP and prove ML-TL; n=2 specialisation must reproduce b2 (41 states/73 vars/blocks 5,20,8,5,3, value 10.259447586) not Las3 ~10. | **UNFORMULATED; CH-05 calibration refuted (W2; unchanged).** Do not cite beta3=L3. |
| **O-ESCAPEC** | Either prove CEL or a new circular spectral candidate that is sound on all circular graphs; any candidate must satisfy W32.3 odd-cycle complement product (all odd p>=5) and finite C7^2 gate. | **OPEN; g_lambda killed (W2); no W3 candidate.** CEL conditional fork only. |
| **O-ESCAPEB** | Complete crossing-wire catalyst CA; conditional closure premise S34 T2.1/T2.2(1). | **OPEN conditionally; untouched by W3.** |
| **O-LEGACY** | Remaining W1 obligations: P6 (HN), C5/C6 (D_pc), BS/Phi_Q, L1 theta-body, L-CONIC-3, CA, ML-M2-alln, D_n convexity, etc. | **OPEN; unchanged by W3.** The 343-state Lambda_3 theta-body is explicitly NOT SEEDED/NOT RUN (W3-C1SP). |
| **O-VERIFY** | Independent grading of W2 author claims (CH-01 exact partial, CH-03 counterexample, CH-04 kill proof, CH-05 counts/refutation) and W3 claims (support-73 candidate, b4 bracket/structure, exact card(I)<=4 leaves); record corrections in the ledger without silent erase. | **PENDING.** W3 task-35 in progress; `WAVE3_VERIFY.md` absent at write time. No W3 or W2 author claim is admitted by this memo. |

---

## 6. PROPOSED NEXT COMPUTATIONS FOR WAVE 4

These are proposed assignments for the lead/PMO; no task is created by this memo. Acceptance and kill criteria are explicit; costs are solver/CPU estimates, not limits.

| ID | next computation | acceptance / kill criterion | depends on / suggested lead |
|---|---|---|---|
| **W4-01** | **Verify Wave-3 key claims (task-35 continuation/intake).** Replay the n=3 support-73 witness from Appendix A; recompute b4 bracket/structure; spot-check exact card(I)<=4 leaves. | PASS if all quoted numbers reproduce to stated tolerance and exact rational LDL pivots are >0; any discrepancy is an erratum. This is verification of author claims, not a new result. | W3 reports; w3-verifier + independent verifier; CPU |
| **W4-02** | **Rationalise SOS-3 on seed_active and the 10 positive W2-failing faces; attack the negative k=15 face.** Extract exact rational PSD factors/Gram certificate; try SOS level 4 or another class on [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]. | PASS: exact rational SOS-3 leaf for a face (exact coefficient identity, rational PSD blocks). G2 KILL only if a certified face point has x_T^T Q_I x_T < -1e-9 (or a certified x in simplex below m_cand). Failure of a class is not a G2 kill. | W3-G2F §3.4–3.5; W3-conic + geometry + verifier; SDP/exact arithmetic |
| **W4-03** | **Extend exact F-branch coverage beyond k=4.** All 3,876 k=5 orbits (15,504 faces) by CP first and SOS-3 on failures; then stratified k=6–20 samples. | PASS adds exact leaves; if all k=5 closes, exact coverage becomes 5,441/262,415 orbits (21,699 faces of sizes 1–5, ~2.07%). KILL G2 on any certified face point with x_T^T Q_I x_T<0; otherwise report coverage fractions, not a proof of L-CONIC-1. | W3-G2F coverage; W3-conic + geometry + exact verifier; CPU/SDP |
| **W4-04** | **G2 I-branch formalisation and N-branch rational s-tree (W3-04/W3-05, not run in W3).** Define admissible type-I cone E_s and run r=1..6; extend the s=3/5 rational leaf to rational boxes over s in [u1,3/5], including S21/S20 switching and support-drop boundaries. | I live if optimum reaches m_cand-1e-8; kill I branch if all r<=6 stay at <=K2*+1e-7=0.093122281; if undefined, record definition obstruction. N: PASS = complete rational covering tree proves G2 all-s; KILL = any feasible x/s with value below m_cand. | O-G2; W3-TCS/W3-conic + verifier; exact rational arithmetic |
| **W4-05** | **Gamma3 repair (W3-01/W3-02, not reported in W3).** Build the row-normalised map `D_s^{-1} A_map` with slack columns scaled by orbit size and RHS `D_s a`; solve feasibility/interior for an exact point, or extract a dual witness; fallback full H-invariant Gamma3 incl. parity-3 blocks. | PASS if exact rational PSD/slack certificate for `A_{3/5} in Gamma3` (all 7,639 corrected equalities exact); FAIL/kill sparse subcone only if exact dual witness `L` with dual cones nonnegative and `L(P_A)<0`. Boundary numeric alone stays UNRESOLVED. | CH-02 map + H blocks; W3-conic/W3-rep + verifier; sparse SDP |
| **W4-06** | **SP after the composition kill.** Search for a direct all-n entropy-floor inequality or new route not using F_s(G(x))<=x-eps near 0: test the diagonal-deficit bound route indicated in W3-C1SP §4.3 (`Delta >= -(1/n) ln(1-eta) >= eta/n` from the record) and any other n-uniform lower bound; calibrate on recorded branches and the new candidate. | PASS = explicit n-uniform c>0 at some s0 (candidate proof); any feasible/KKT point with Delta<=0 kills SP; failure of a candidate bound is not a kill unless a counterexample is certified. Do not retry only the killed template. | O-SP; w3-c1sp line + O-IT + stat + verifier; symbolic/numerical |
| **W4-07** | **C1 all-n proof attempt and n=3 support-73 branch global check.** Use the bordered C1 pencil B_C1 / inertia equivalence to look for structural positivity; continue the support-73 branch over the window and compare to block and 33-code branches; decide if it is the global lowest-m branch where it exists. | Any KKT point with C1<0 kills C1 (none expected); improvement of the branch record is numerical only, not a proof; report margins and branch crossings. | O-C1/O-N3-73; w3-it/spec/stat + verifier; CPU diagnostics |
| **W4-08** | **b4 exactification and next geometric step (O-GEOM-L3).** Produce a rigorous rational/interval certificate for the B4 SDP (e.g. exact rational dual feasible point and/or primal rational point plus interval residual), and compute B5 orbit/shift/slice counts to assess whether a b5 SDP is tractable. | PASS = a certified interval for b4 (or an exact rational feasible dual certificate) with stated rigorous bound; if b5 is run, report bracket, root, rho5 and whether it continues toward theta. Finite b4 never proves L3=theta; no corridor claim without L3<theta certified at some finite order or all-n proof. | W3-B4; W3-geom + verifier + solver host; SDP/exact arithmetic |
| **W4-09** | **343-state Lambda_3 theta-body SDP (unrun W1-IT-03 falsifier).** Run the specified 343-state Lambda_3 SDP at the n=3 33-code point (and optionally the new support-73 candidate). | Use W1-IT-03's pre-registered test; record value and compare to the theta-body/theta ceiling; no limit on attempts. | W1-IT-03; W3-IT + verifier; SDP |
| **W4-10** | **Ledger/verification intake and carry-forward leaves.** Independently grade remaining W2 author claims and W3 claims; apply corrections (W3 census count, finite-n b4 caveat, global qualifier, new candidate) without silent erase; carry W1 legacy leaves (W3-09/W3-10/W3-11, OPALG-01, TENSOR-03 BS, NUM-01 P6, NUM-03 D_pc, etc.). | PASS if independent replays reproduce reported results; no corridor/admission change from bookkeeping alone. Do not revive killed TDD/g_lambda/old CH-02 certificate. | VER + CRO + RTL + PMO; no new compute |

**Recommended emphasis.** Work W4-02/W4-03/W4-04 on the finite G2 gate in parallel with W4-06/W4-07 on F6 (C1_alln + SP), because F6 needs both gates. Keep W4-08 as the main non-F6 all-n rate check, with W4-01/W4-05 as verification and repair prerequisites. W3-01/W3-02 (Gamma3) and W3-04/W3-05 (I/N) are still unrun and remain on the slate. Do not spend Wave-4 compute on the killed TDD statement, the killed g_lambda, the invalid old CH-02 certificate, or the killed literal W1-IT-02 composition template. Do not treat the support-73 candidate or the b4 theta-tightness trend as proof.

---

## 7. UNRESOLVED DISAGREEMENTS, CORRECTIONS, AND BOOKKEEPING

1. **Wave-3 verification is pending.** `WAVE3_VERIFY.md` / task-35 (w3-verifier) was in progress and absent from `WAVE3/` at write time. All W3 claims in this memo remain author-level; no CRO admission, no crossref node, no ledger row, no commit. W2's pending independent-grader items remain pending too.
2. **New n=3 support-73 candidate is a record candidate, not an admitted branch.** It is a numerical KKT local point (strict local Hessian, positive off-support slack, on-support residual 2.1e-17) but global optimality is not claimed; the scan seed/starts are given in W3-C1SP. INT replay agrees to printed rounding. If independent verification passes, the numerical record of the lowest n=3 s=.60 branch changes from the 33-code (m=.0286046394945827) to the support-73 point (m=.0285949417144582); the block (m=.0286234571801637) was already local. This is a numerical record update, not a contradiction of any exact theorem.
3. **W1-IT-02 template kill is not an SP refutation.** The §4.2 lemma shows no nondegenerate concave nondecreasing G with G(0)=0 can satisfy F_s(G(x))<=x-eps on a right neighbourhood of 0; the logical consequence (i)+(ii) is valid but the premise has no admissible nonzero G. SP (the entropy floor) is not refuted: observed floor .132092, no sampled point with Delta<=0. Any wording that cites a live G or declares SP dead must be corrected.
4. **Global-minimiser qualifier.** W3-C1SP reconfirms that literal all-KKT statements of Phi>=E (and TDD) are false: at n=2,s=.60, 20/300 local KKT hits have Phi-E<0, worst -.056134575 with m=.09410244>m2(.60); at n=2,u1, 287/300 have Phi-E<0 (min -.58711995) and min m equals m2(u1)=.09085197228. W2-CH03 had already restricted corrected window concavity to (u1,3/5]. The u1 endpoint scope is unresolved by the reported branch values; keep the global-minimiser qualifier and do not claim an all-KKT theorem.
5. **W2 CP census k=12 count discrepancy.** W2 reported 6/8 failures at k=12; W3-G2F's same-seed rerun gives 5/8; the borderline face [0,4,7,16,18,20,23,31,33,36,44,45] has t=+1.0e-5 (threshold t<=1e-9). Record the rerun count and the solver-borderness; no exact claim depends on it.
6. **W1-GEOM-01 finite-n supermultiplicativity caveat.** W3-B4 corrects the finite-n reading: at n=4, supermultiplicativity gives only b4^{1/4}>=max(b2^{1/2},(b3 b1)^{1/4})=3.203997; 3.2750338 is the asymptotic floor b3^{1/3}, not a finite-n=4 constraint. The new floor is L3>=3.3065517534 (numerical). Both are lower bounds only.
7. **W3-B4 reproduction differences are solver-tolerance-level.** n=2 10.259447607606406 vs W1 10.259447586 (+2.2e-8); n=3 35.127507462466625 vs W1 35.12750962 (-2.16e-6; slice dual bracket [35.12750746274,35.12751418404] contains the W1 record; original script gives 35.127509619686506). No contradiction.
8. **W3-B4 is numerical.** b4 bracket [119.5367099074,119.5367122133] has an approximate dual certificate, gap 2.31e-6, status AlmostSolved; block min eigenvalue -6.78e-9; no exact rational certificate. Quote the bracket, not a point value, when precision matters.
9. **W3-G2F exact claims are author-exact pending independent grader.** D=1e5 was used for all nonvacuous k=2–4 reps; the worst exact pivot is the 419-bit/428-bit rational for [9,31,44,45]. The exact Farkas reps and margins are listed in W3-G2F §2.2.
10. **All W2 §7 items remain in force (no W3 change).** CH-02 erratum governs; corrected factor-n pressure identity; F3 provenance; CH-05 interpretation; CH-03 archive flag; W2_VERIFY wording V1–V5; no CRO admission/no crossref/no commit.
11. **No corridor claim and no admission.** This integration writes only this memo; the truth anchor is quoted only for calibration. No Wave-3 result moves the corridor; both Theta<vartheta and Theta=vartheta remain open.

---

## 8. DELIVERY NOTE

This is the task-34 (`w3-integrator`, tree-bba8c42c2ad1a828) Wave-3 integration memorandum. It read all three Wave-3 reports and `WAVE2_INTEGRATION.md` in full, replayed locally only the numeric checks listed in §1.1, and writes only `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md`. It commits nothing, modifies nothing else, and makes no corridor claim. The shared task description's path matches the file written. `WAVE3_VERIFY.md` (task-35) was not present at write time, so its verdict must be appended by the lead/verifier when available.

*End of WAVE3_INTEGRATION.md — task-34, tree-bba8c42c2ad1a828. No commit.*
