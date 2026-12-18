# WAVE 4 INTEGRATION — C7 GRAND BLACKBOARD v2

**Timeline:** tree-bba8c42c2ad1a828 · task w4-integrate  
**Shared task:** task-42 (revision 2; owner w4-integrator)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4_INTEGRATION.md` only. No commit. No other file modified.  
**Inputs read:** all six Wave-4 reports in full — `WAVE4/W4_SOS3.md` (task-36), `WAVE4/W4_FCOVER.md` (task-37), `WAVE4/W4_SP.md` (task-38), `WAVE4/W4_C1N3.md` (task-39), `WAVE4/W4_B4EXACT.md` (task-40), `WAVE4/W4_GAMMA3.md` (task-41) — and `WAVE3_INTEGRATION.md` (task-34) and `WAVE3_VERIFY.md` (task-35) in full. `WAVE4_VERIFY.md` (task-43) was not present at write time; no independent verification of any W4 result is claimed here.

**Truth anchor (unchanged, calibration only):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and `Theta(C7) = vartheta(C7)` remain open. **No Wave-4 result moves the corridor; this memo makes no corridor claim.**

**Status conventions.** `author-PROVED` / `author-exact` — author proof or exact computation, independent grader pending; `VERIFIED` — independently replayed (Wave-3 only, see `WAVE3_VERIFY.md`); `NUMERICAL` — floating-point solver or local-KKT evidence; `PENDING`; `OPEN`; `RETRACTED`, `REFUTED`, `UNRESOLVED` as in WAVE3_INTEGRATION. No status is promoted by this integration; no CRO admission, ledger row, crossref edge or commit is produced.

---

## 0. BOTTOM LINE

1. **0/6 Wave-4 reports move the corridor; none establishes an all-n bound.** Wave 4 returns exact finite F leaves (W4-SOS3, W4-FCOVER), new numerical low-m branches and a bordered-pencil restatement (W4-C1N3), an elementary diagonal-deficit inequality plus an ED target (W4-SP), a rigorous one-sided rational upper bound on b4 and B5 sizing (W4-B4EXACT), and an unresolved corrected sparse Gamma3 with numerical exposed-face structure (W4-GAMMA3). No new theorem about Theta(C7) is proved. The corridor and both open alternatives `Theta < vartheta` and `Theta = vartheta` are unchanged.
2. **F2 — merged exact F coverage after Wave 4 is 5,419 / 262,415 orbits = 21,611 / 1,048,575 faces (2.06505% of orbits, 2.06099% of faces); 256,996 orbits remain open.** This is the union of three parts: W3 k<=4 exact leaves (1,565 orbits / 6,195 faces); W4-SOS3's 11 exact rational SOS-3 leaves (11 / 44); W4-FCOVER's full k=5 CP census (3,843 of 3,876 orbits exact = 15,372 faces; 33 CP failures). **The two W4 partial totals 1,576 and 5,408 are not additive as printed: the merged total is 5,419.** W4-FCOVER's stratified k=6-20 sample (110 reps) is 84 CP-positive (also exact at D=10^5) and 26 CP failures; these sampled leaves are NOT added to the exhaustive coverage. SOS-3 on the 59 failures (33 k=5 + 26 sample) was still running at report write; the k=15 negative face remains the sole unclosed W2-failing face (SOS-3 -7.8871e-5, SOS-3+DNN -7.5956e-5 still negative, Handelman-3 infeasible, full SOS-4 not run; no counterexample). L-CONIC-1 and G2 remain OPEN.
3. **F6 — no C1<0; new lower branch B at s=.60 (support 85, m=0.0284386208659826); exact diagonal-deficit inequality but no all-n SP floor.** W4-C1N3 continues support-73 (P73) over [.555,.60], finds N85 and branch B, and shows P73 is never lowest among discovered points: B is lowest-of-record on `(0.5646559759415672, .60]`, BLK on `[.555, 0.5646559759415672]`. Over 4,809 distinct multistart KKT points: min C1 = 0.1860069143, min Theta = 0.0768392873, min Phi-E = 0.0261587904; no negative value. Random scans missed B (0/2400 at .60), so B is a numerical local-KKT record, not global. The bordered C1 pencil identity is exact but no structural positivity proof was found; C1>=0 remains OPEN. W4-SP proves `Delta >= -(1/n) ln(1-eta) >= eta/n` (elementary, all p) and shows the linear `eta/n` route cannot prove any n-uniform positive floor; ED (`q_x <= exp(-cn)`) is an open stronger sufficient target; the record-level Delta floor stays 0.132092123 at the n=3 33-code, s=.60, and its diagonal L2 value 0.104430322 supersedes the old .14164 record. SP remains OPEN and is not refuted.
4. **F3 — Gamma3 remains UNRESOLVED / NOT CERTIFIED.** W4-GAMMA3 obtained neither an exact rational feasible point nor an exact dual witness for the corrected row-normalised sparse Gamma3 at s=3/5. Also new: exact peel of 4,988 rows (0 remaining), numerical boundary point, low-rank complementary dual structure (ranks 5,5,5,5,10), face-restricted margin SDP numerically positive (t=0.0498 at iter 3250, pri res 0.088, not converged), full H-invariant Gamma3 incl. parity-3 not built. No KILL is declared. W2-CH02-4 stays RETRACTED.
5. **O-GEOM-L3 — rigorous one-sided b4 upper bound only; no rigorous lower bound; b5 sized, not run.** W4-B4EXACT gives the author-exact bound `b4 <= 61202798242797358407/512000000000000000 = 119.53671531796358` (rational dual + exact residual; FLINT fflu PSD on all 19 exact integer blocks) from a compressed 19-block SDP (primal 119.53671015397009, solver dual 119.53671497564575). No rational primal was certified: rounding satisfies the linear constraints exactly but fails exact PSD on 16/19 blocks; a max-margin interior SDP did not complete. **There is no certified interval [L,U] with rigorous L; W3's [119.5367099074,119.5367122133] remains a numerical bracket only.** B5 counts: `|I5|=16565`, `|B5|=3840`, 51 vertex orbits, 57,187 unordered pair orbits (57,238 incl. diagonal), C5=20,551, 36 irreps, max slice multiplicity 132. b5 SDP not run; no b5 value claimed. L3=theta and L3<theta both OPEN.
6. **Corrections and bookkeeping.** (i) Coverage merge: use **5,419 orbits / 21,611 faces** after W4 (1,565 + 11 + 3,843), not 5,408 (W4-FCOVER's total before the 11 SOS-3 leaves) or 1,576 (W4-SOS3's total before k=5). (ii) W4-SP line 41 calls `0.00729135` the support-73 “off-support slack”; that number is the **maximum** off-support excess `max_{x notin S}(Wp)_x - m`. The minimum off-support slack is `1.3000220448e-5` (W4_C1N3 §1, W3_VERIFY §1.2, W3_C1SP Appendix A); the INT local arithmetic confirms both. This is a labelling slip in W4-SP and does not affect any Delta/eta/L2 number. (iii) W4-B4EXACT is one-sided; do not call it a certified interval. (iv) W4-C1N3 branch B is a numerical local KKT record, not global, and independent verification is pending; if it passes, it replaces the W3 support-73 numerical record at s=.60 (improvement 1.563208485e-4). (v) All W2/W3 retractions stay in force. (vi) No W4-04 (I/N branches) or W4-09 (Lambda_3 theta-body) report exists; those remain unrun.
7. **Wave-4 verification is pending.** `WAVE4_VERIFY.md` / task-43 was absent at write time. All new W4 claims carry author-level status only; no status promotion, admission, ledger row, crossref node or commit is made here.

---

## 1. SCOPE, EVIDENCE STATE, AND WHAT THIS INTEGRATION REPLAYED

### 1.1 Verification state

| layer | source | what it reports | verdict |
|---|---|---|---|
| Wave-4 SOS-3 rationalisation | `W4_SOS3.md` (task-36; W4-02) | 11 exact rational SOS-3 leaves; k=15 negative face after SOS-3/CP/DNN/Handelman-3 | author-exact leaves pending independent grader; class values NUMERICAL |
| Wave-4 exact F cover | `W4_FCOVER.md` (task-37; W4-03) | full k=5 CP census, 3,843 exact CP leaves, 84 sampled exact leaves, 26 sample CP failures, SOS-3 batch pending | exact claims author-exact pending grader; CP census NUMERICAL; SOS-3 results PENDING |
| Wave-4 C1/SP diagnostics | `W4_C1N3.md` (task-39; W4-07) | P73 continuation, N85/B branches, crossings, 4,809 KKT scan, bordered-pencil identities/attempts | NUMERICAL except algebra identities |
| Wave-4 SP diagonal route | `W4_SP.md` (task-38; W4-06) | diagonal-deficit identities (proved), ED target, conditional/cap screens | elementary identities PROVED (author); all calibration NUMERICAL |
| Wave-4 b4 exactification | `W4_B4EXACT.md` (task-40; W4-08) | exact rational subblock reduction, rigorous b4 upper bound, B5 sizing | strategy/upper-bound author-exact pending grader; compressed solve NUMERICAL; no rigorous lower |
| Wave-4 Gamma3 repair | `W4_GAMMA3.md` (task-41; W4-05) | corrected sparse system, peel, dual-witness SDP, exposed-face structure | UNRESOLVED / NOT CERTIFIED; all numerical structure author-NUMERICAL |
| Wave-3 integration + verification | `WAVE3_INTEGRATION.md` (task-34), `WAVE3_VERIFY.md` (task-35) | W3 statuses; independent W3 replay | VERIFIED for W3 scope (support-73 PASS, b4 structure/bracket PASS, G2F card(I)<=4 spot-check PASS) |
| Wave-4 independent verification | `WAVE4_VERIFY.md` (task-43) | W4-SOS3 certificates, W4-FCOVER counts/sample, W4-C1N3 B branch, W4-B4EXACT upper bound | **PENDING; absent at write time; not cited** |
| INT local replay | this task (local Python 3, CPU) | coverage arithmetic; support-73 Appendix A off-slack; branch-B appendix count/sum; b4 upper-bound arithmetic; orbit sum | agrees where checked; a replay, not independent grading |

**INT local replay details (only these arithmetic checks were done here).**

- **Coverage merge.** `1,565 + 11 + 3,843 = 5,419`; `6,195 + 44 + 15,372 = 21,611`; `5,419/262,415 = 2.06505%` orbits; `21,611/1,048,575 = 2.06099%` faces; open `256,996` orbits / `1,026,964` faces. W4_FCOVER's `5,408 / 21,567` and W4_SOS3's `1,576 / 6,239` are partial totals only; neither W4 report includes the other report's increment. The 84 sampled exact leaves are not in these totals. Sum of the all-k orbit table (5, 50, 285, 1225, 3876, 9720, 19380, 31550, 41990, 46252, 41990, 31550, 19380, 9720, 3876, 1225, 285, 50, 5, 1) = 262,415 and sum C(20,k), k=1..20 = 1,048,575.
- **Support-73 Appendix A arithmetic.** Parsed 73 support indices + 73 weights (sum 1.000000000000398), rebuilt `W = (I + .6 A(C7))^{tensor 3}` from coordinates: `m=0.028594941714458227`, on-support residual `7.8e-14`, `min_{x notin S} ((Wp)_x - m) = 1.3000220448e-5`, `max_{x notin S} ((Wp)_x - m) = 7.2913485957e-3`. Thus W4_SP's `0.00729135` is a max, not the min slack. This also reproduces W3_VERIFY §1.2's min off-support slack.
- **Branch-B appendix arithmetic.** Appendix A has 85 support indices and 85 weights, sum 1.000000000000045, minimum 3.14538796361e-4, 25 distinct weight values. Appendix B has 83 support indices (70 overlap B's support; no branch relation inferred).
- **b4 arithmetic.** `U = 61202798242797358407/512000000000000000 = 119.5367153179635906...`; `U^{1/4} = 3.3065517907820695`; `U - W3 numerical primal = 5.4105e-6`, `U - W3 solver dual = 3.1047e-6`; W4 compressed primal `119.53671015397009` lies inside W3's numerical bracket `[119.5367099074,119.5367122133]`; `119.53671015397009^{1/4}=3.306551755071258`.
- **Not replayed here:** no exact rational identity, no FLINT/rational LDL, no SOS-3 SDP, no branch continuation, no B4 compressed SDP, no Gamma3 SDP. These belong to W4 verification (task-43).

**This integration promotes no status, writes no ledger row, creates no crossref node, and commits nothing.**

---

## 2. WAVE 4 OUTCOMES, CARD BY CARD

### 2.1 W4-SOS3 — 11 exact rational SOS-3 leaves; k=15 negative face survives (task-36; W4-02)

**Overall status: 11 rational SOS-3 leaves are author-exact (pending independent grader), giving +11 orbits / +44 faces on top of the W3 k<=4 exact set; the k=15 negative face remains unclosed by SOS-3, SOS-3+CP, SOS-3+DNN and Handelman-3. L-CONIC-1 and G2 remain OPEN. No corridor move.**

| tag | face I | k | nu | min LDL pivot X0 | min LDL pivot X_a | sha256[:16] |
|---|---|---:|---:|---:|---:|---|
| seed_active | [4,7,9,17,22,31,35,36,40,45] | 10 | 2.43465e-4 | 5.869e-6 | 6.853e-5 | fa699eba2a5afc84 |
| p2 | [0,5,16,18,22,24,31,44] | 8 | 6.89585e-4 | 1.247e-5 | 1.301e-4 | b855c39af8095f0a |
| p8 | [0,17,18,20,22,27,31,45] | 8 | 2.85487e-4 | 8.434e-6 | 8.426e-5 | 9f26750367b2c557 |
| p7 | [0,4,5,9,18,20,22,23,24,31] | 10 | 3.06491e-4 | 9.941e-6 | 1.110e-4 | 4d1d28b0fd7bb625 |
| p10 | [0,5,7,16,17,20,22,24,31,40] | 10 | 4.644e-5 | 1.594e-6 | 1.145e-5 | 4c92053d8605f1db |
| p1 | [0,4,5,7,16,17,27,31,33,36,44,45] | 12 | 7.46528e-4 | 9.206e-6 | 8.794e-5 | ff52e385ad20f594 |
| p3 | [0,4,16,17,18,20,23,27,31,33,40,44] | 12 | 6.7046e-4 | 1.876e-6 | 1.933e-5 | 7526e051335dd27b |
| p4 | [0,4,9,16,17,20,22,27,31,33,35,44] | 12 | 5.43069e-4 | 4.361e-6 | 4.109e-5 | 8d4461662dd498d2 |
| p5 | [0,4,9,16,17,18,22,23,31,35,36,44] | 12 | 4.68311e-4 | 8.259e-6 | 7.702e-5 | 4e6fdb4a40383014 |
| p9 | [0,4,7,16,17,18,20,22,27,31,33,36] | 12 | 2.06742e-4 | 2.386e-6 | 2.335e-5 | c96bfb3403e37a0a |
| p6 | [0,4,5,7,9,17,18,20,22,24,27,33,35,36,44] | 15 | 3.61628e-4 | 4.936e-6 | 6.444e-5 | 3490f7065f6d4f1f |

- **Certificate form (exact, author-level).** At s=3/5 with `W=I+(3/5)A(C7)`, `W2=W⊗W`, `m=143104/1534511`, S20 as in W2-CH01, `Q_I` the Schur-reduced matrix, `L_I=[I_29;-C_I]=[l_a]`, write `v(x)=(1,x_1,...,x_29)` in 30 monomials and `tau=sum_j x_j`. For each face: rational symmetric Gram blocks `X0` and `X_a` (a=1..m, m=29+|J|), rational `lambda(x)` and `nu>0` such that `Q_I(x)=v^T X0 v + sum_a l_a(x) v^T X_a v + (1-tau(x)) lambda(x) + nu` coefficient-exactly on all 4,960 monomials of degree <=3, and all m+1 Gram blocks are PSD by exact rational LDL with every pivot >0. Then on `R_I ∩ {tau=1}`, `Q_I >= nu >0`, giving an exact rational F leaf. D=10^9 for every face; identity residual 0; all pivots strictly positive; the in-session independent sympy verifier (author-level) passes all 11.
- **Method.** Fresh CLARABEL SOS-3 duals at tol 1e-9; weighted minimum-norm affine projection (weight 10 on X0) to drive identity residual to 4e-15..1e-14 while all blocks stay positive definite; then rationalisation with the 465 X0 entries and a 4,495-entry triangular localiser pivot set; exact Fraction verification + independent sympy rebuild. Values: seed_active 2.4372746568e-4, p1 7.4699790698e-4 ... p10 4.6502749474e-5 (W3 values reproduced).
- **Coverage gain.** +11 face orbits = +44 faces; the 11 are distinct stabiliser-trivial (size-4) S20-stabiliser orbits at k=8,10,12,15. With W3's 1,565 orbits: 1,576 / 262,415 orbits = 6,239 faces. After merging with W4-FCOVER k=5: **5,419 / 21,611**. 260,839 orbits were open before the k=5 merge; the merged open count is 256,996.
- **Negative k=15 face** `I_neg=[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]`: tight CLARABEL SOS-3 reproduces **-7.887106163134011e-5**; SOS-3+CP (595 cuts) -7.969850394814147e-5 (no gain; 8.3e-7 change is solver noise); SOS-3+DNN -7.59560072670587e-5 (`optimal`; small gain, still negative); Handelman-3 **infeasible** (HiGHS-IPM status 2, 4,495x7,140 LP, 414,120 nnz); full SOS-4 not run (40,920 moments, 35 blocks 465x465, ~3.79M symmetric unknowns; size report only); SOS-3+DNN+CP not run. W3's SLSQP minimum 7.49e-4 on this face stands; no point with `x_T^T Q_I x_T <0` was found. A negative relaxation is a **failure of the certificate class, not a G2 kill**.
- **Backlinks:** W3 integration W4-02 (`WAVE3_INTEGRATION.md:296`), O-CH01-F-SOS3 (`:272`); W3 values `W3_G2F.md:90-92,98-112`; W3 verify scope limitation `WAVE3_VERIFY.md:158`; S20 stabilizer `W2-CH01.md:59-65`.

### 2.2 W4-FCOVER — full k=5 CP census, 3,843 exact rational leaves, k=6-20 stratified sample (task-37; W4-03)

**Overall status: all 3,876 k=5 orbit reps run; 3,843 are exact rational CP leaves, 33 fail CP; a pre-registered 110-rep k=6-20 sample gives 84 CP-positive exact leaves and 26 CP failures; SOS-3 on the 59 failures PENDING. L-CONIC-1 and G2 remain OPEN; no corridor move.**

| quantity | value |
|---|---:|
| k=5 orbits / faces | 3,876 / 15,504 |
| LP-feasible (R_I != {0}) | 3,876 (0 vacuous) |
| CP t>0 exact rational leaves | **3,843** (99.15%) = **15,372 faces** |
| CP t<=0 class failures | **33** (0.85%), listed `W4_FCOVER.md` Appendix A |
| CLARABEL status optimal / optimal_inaccurate | 3,875 / 1 |
| min t / max t / median t | -0.004163731675 (idx 795, [0,5,7,9,20]) / 0.384744527269 (idx 3312) / 0.021240848184 |
| min t over exact leaves | 2.98707298793e-5 |
| min exact LDL pivot | 3.692122876991411e-5 (idx 1240, [0,7,9,16,22]) |
| max exact LDL pivot | 0.38633413774752806 (idx 3312) |
| rationalisation denominators | 3,843 at D=10^5, no escalation; all 29 LDL pivots >0 |

- **Exact rationalisation.** Exact Fraction `Q_I,C_I` rebuilt from `W,m`; CLARABEL `c` (990 entries for k=5) rounded at D=10^5 (all rounded entries nonnegative; raw c minimum 0.0); exact symmetric rational LDL of `P_I=Q_I - sum c_ab sym(l_a l_b)` has all 29 pivots positive for all 3,843. Author-exact, pending independent grader; saved `certs_k5.npz`, `ratify_k5.npy`, `ratify5.py` on wick. No Farkas needed at k=5 (no vacuous orbits).
- **Coverage after k=5 alone (W4-FCOVER's own total):** 1,565 + 3,843 = 5,408 / 262,415 orbits; 6,195 + 15,372 = 21,567 faces; 2.06086% orbits / 2.05679% faces. **Integration correction:** adding W4-SOS3's 11 exact orbits gives **5,419 / 21,611** (2.06505% / 2.06099%), open 256,996 orbits / 1,026,964 faces. The full-k=5 ceiling (if all 3,876 reps were exact) would have been 5,441 orbits / 21,699 faces (2.07343%); it was not reached because 33 CP failures remain.
- **Stratified k=6-20 sample.** `numpy.random.default_rng(20261217)`, uniform without replacement per stratum before seeing any k>=6 result: 8 reps per k=6..18, all 5 at k=19, 1 at k=20 = 110 orbit reps, all LP-feasible. Per stratum (sample / CP-positive / CP-fail): k6 8/8/0; k7 8/7/1; k8 8/5/3; k9 8/5/3; k10 8/4/4; k11 8/5/3; k12 8/7/1; k13 8/7/1; k14 8/4/4; k15 8/4/4; k16 8/7/1; k17 8/8/0; k18 8/7/1; k19 5/5/0; k20 1/1/0. **Total 84 CP-positive, 26 CP failures, 0 vacuous.**
- **Sampled exact leaves.** All 84 CP-positive sample reps rationalise exactly at D=10^5, all 29 LDL pivots >0; min exact sample pivot 2.480282150704158e-4 at sample idx 27 (k=9, [0,4,5,20,22,24,27,35,36]). They are **not** exhaustive coverage and are NOT added to 2.1's totals. The 26 CP failures are listed in `W4_FCOVER.md` Appendix B.
- **SOS-3 batch.** 59 tasks = 33 k=5 CP failures + 26 sample CP failures, launched at 18:43 EST on 12 wick workers; at report write `sos3_all.log` had only its header and no face value had returned. **No SOS-3 numeric value is claimed.** PENDING.
- **Backlinks:** W3 integration W4-03 (`WAVE3_INTEGRATION.md:297`), W2 setup `W2-CH01.md:33-35`, orbit table `:63`, W3 exact `W3_G2F.md:10,49`, W3 SOS-3 `:86-92`, W3 verify `WAVE3_VERIFY.md:118,142`.

### 2.3 W4-C1N3 — support-73 continuation, new N85 and B branches, bordered C1 pencil (task-39; W4-07)

**Overall status: numerical lower-of-record curve is now B above .5646559759 and BLK below; no C1<0 anywhere in 4,809 KKT points or the branch tracks; C1>=0 remains OPEN; no global optimality certificate; no structural positivity proof. No corridor move.**

**Branch facts (numerical; local KKT).**

| branch | at s=.60: support, m | C1 | Theta | Phi-E | notes |
|---|---:|---:|---:|---:|---|
| P73 (W3 support-73 continuation) | 73, .028594941714458 | .260015496933 | .140616059922 | 1.541378565 | continued .60 to .555, support 73 -> 124; every stored row KKT (on-res ≤5.3e-16, min off-slack 2.1e-7 at .555); matches W3 new-branch Phi-E |
| BLK | 100, .028623457180164 | .471444724562 | — | — | lowest below .5646559759 |
| C33 | 66, .028604639495 | .230685610836 | — | — | lowest nowhere |
| N85 | 83, .028541224620418 | .383557712567 | .264984142180 | 2.056110657 | from seed-12345 scan at .585 (min m=.0282178608182496, support 88); at .60 KKT on-res 1.9e-16, off-slack 1.52e-5 |
| **B** | **85, .028438620865983** | **.384426622142** | **.266490110288** | **1.656175387** | lowest-of-record above .5646559759; see below |

- **Branch B full statistics at s=.60:** support 85; m=0.0284386208659826; E=0.3882973599875444; V_h=0.1642152998942662; Var_q(a)=0.4502378494885635; Var_r=0.3323013376339592; Theta=0.2664901102875133; C1=0.3844266221421176; <u,Ku>_p=0.1052470439669640; Phi=2.044472747020393; Phi-E=1.656175387032849; Delta=0.1589142603769723; Lambda=0.1294324533291815; F_s(Lambda)=0.4089047240945059; slack 0.2499904637175336; C0..C5 = .2664901103, .3844266221, .4849869118, .5753070879, .6573092942, .7322082752; KKT_on=2.29e-16; min off-slack 9.10e-5; W_SS min eigenvalue .0158555; K_T min eigenvalue .00059249; tangent Hessian min 1.68e-5>0; support/weights in W4_C1N3 Appendix A (85 weights, 25 distinct values).
- **Crossings (bisection, active-set valid):** P73-BLK `s=0.5891125544280458`, m=.0283422166942959; BLK-C33 `s=0.5956882054849673`, m=.0285135109593311; B-BLK `s=0.5646559759415672`, m=.0276708603769037. Therefore among all discovered branches: **B lowest on (0.5646559759415672, .60]; BLK lowest on [.555, .5646559759415672]; P73/C33 never lowest; P73 is not lowest below .58911255**. N85 meets B at the .576 hop point and is separately above B above .576.
- **Global check (numerical record only).** 300-start scans at nine s (seed 12345, 10,000 FISTA iterations) plus 2,400 additional starts at .60 (8 seeds) gave 2,413 + 2,396 = 4,809 distinct KKT points. None has m below the stated lowest track. No C1<0: min C1=0.1860069143, min Theta=0.0768392873, min Phi-E=0.0261587904. **But the scans missed B**: 0/2400 at .60; the .60 eight-seed minimum is .0284877196 (seed 3, support 67), above B=.0284386209; the .59 scan minimum .0283633749 is above B=.0282473163. Thus B is a lowest-of-record branch, not a proved global minimiser.
- **Bordered C1 pencil (exact algebra; inertia numerical).** With `A=(2I-K_T)^{-1}`, `u=h-E`, `c=(Var_q(a)-E)/2`, `B_C1=[[A,u],[u^T,c]]`, the Schur complement is `c-u^T(2I-K_T)u=-C1/2`; inertia `(k-1,1,0)` iff C1>0. Numerically verified at five .60 points (incl. B: lambda_min=-.151623071, exactly one negative eigenvalue, Schur = -C1/2 to 1e-15). Scalar reduction `C1/(2V_h)=2-x-y`, x=<u,Ku>_p/V_h, y=(Var_q(a)-E)/(2V_h); C1>0 iff x+y<2; observed max x+y = 1.230004 on branch tracks, 1.436849651 over the 4,809 scan points (margin .56315). No structural proof: the Phi-pencil Loewner comparison gives only Phi-C1=D_res>=0 and does not imply B_C1; covariance blocks give only a lower bound on Var_q(a) (wrong direction); tangent Hessian gives only Gamma(h)>=0 (equiv Theta>=0); pointwise SOS (`2u(X)^2+E-r^2>=0`) fails (min -6.00185 C33, -7.24643 P73, -4.39372 B); h-level lumpability fails for B (30 levels, spread .283); the simple trial vector is a restatement.
- **Record update.** If independent replay passes, B (m=.0284386209) replaces the W3 support-73 point (m=.0285949417) as the lowest numerical branch at s=.60 (improvement 1.563208485e-4); no branch-table admission is made here.
- **Backlinks:** W3_C1SP full; WAVE3_INTEGRATION W4-07 (`:301`); WAVE3_VERIFY §1; data files as listed in W4_C1N3 §1; reproduction scripts `/tmp/w4c1n3/` on wick.

### 2.4 W4-SP — diagonal-deficit route: exact inequality, linear obstruction, ED target (task-38; W4-06)

**Overall status: SP remains OPEN and is not refuted; no all-n entropy-floor proof; the W4-06 PASS criterion is not met. Two elementary identities are proved (author-level); everything else is calibration/diagnostic. No corridor move.**

- **Exact diagonal-deficit identities (proved, every p with m=p^T W p).** For `Delta_n(s;p)=(H(p)+ln m)/n`, `eta_n=1-||p||_2^2/m`, `q_x=||p||_2^2/m`, `a_x=1-p_x/m`: `n Delta_n = H(p)+ln m = sum_{x in supp p} p_x ln(m/p_x)` and `eta_n = sum_x p_x a_x = s p^T A p/m`. Then `Delta_n >= -(1/n) ln(1-eta_n) >= eta_n/n` via `H>=H_2=-ln sum p_x^2` and `-ln(1-a)>=a`. Equality in the first requires H=H_2; `Delta-L2=(H-H_2)/n>=0` was checked on all rows. (This is EM-1, `research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/README.md:9-10,18-20`.)
- **Linear route obstruction (algebraic).** `eta<=1` makes `Delta >= eta/n` at most `1/n`, so no n-uniform positive c can come from it. On the product branch `p2^{tensor k}` at s=.60, `Delta_{2k}=.181535178` (constant), `q_x,2k=q_x,2^k`, `eta_{2k}=1-q_x,2^k -> 1` while `eta_{2k}/(2k) -> 0`: eta/n = .123348 (n=2), .108134 (n=4), .08475 (n=8). Any diagonal proof must use the logarithmic form.
- **ED target (sufficient, stronger; NOT proved).** `ED(s0,c): exists s0 in (u1,3/5), c>0, forall n and every p in Argmin m_n(s0): q_x(n,s0;p)<=exp(-c n)`. Then SP holds with the same c; converse not asserted. Pre-registered candidates: `ED(.56,.17)` and `ED(.60,.10)`, both consistent with recorded branches (e.g. .56 p2 q_x=.707030 < exp(-.34)=.711770; .60 33-code q_x=.731037 < .740818). A KKT/global point violating q_x <= exp(-cn) falsifies that candidate (not SP).
- **Record calibration.** Record Delta floor = **0.132092123** at n=3 33-code, s=.60 (W4_SP precision; W3 quoted .132092 at its precision). Diagonal L2 floors: **.104430322** at .60 33-code (supersedes old .14164 from the n<=4 grid), **.173340872** at .56 (p2/p4), .125287846 at .60 support-73. L1 floor .0896543 at .60 33-code. Other rows: .60 p2/p4 Delta=.181535178, eta=.246696870/.432534395, L2=.141643785/.141643785, L1=.123348435/.108133599; .60 support-73 Delta=.162384102, eta=.313303966, L2=.125287846, L1=.104434655; n=5 product Delta=.211334303; n=5 dir1 .216171520; n=5 sparse500 .176011664 (n=5 local records, not global).
- **Other screened routes.** Conditional-entropy bounds valid but weaker: `L_cond,h2` min .031352 (grid p4, u1), `L_cond,R2` min .091724 (33-code, .60) vs diagonal .104430; cap/max-atom bound `H_cap+ln m <= m/e` hence `(H_cap+ln m)/n <= m_n/(e n)->0`, observed minima ~2.765e-5 overall / 3.504e-5 at .60; entropy-slope `Delta <= F_s(Lambda)` is an upper bound only (slacks .2683/.3072); literal concave-G template stays IMPOSSIBLE and was not retried. P1 block product is REFUTED at .60 (33-code/support-73 lower); restricted window unproved.
- **Backlinks:** W3_C1SP; WAVE3_INTEGRATION W4-06 (`:300`); WAVE3_VERIFY §1; W1_IT W1-IT-02; EM-1 `research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/README.md`.

### 2.5 W4-GAMMA3 — corrected sparse Gamma3 remains UNRESOLVED (task-41; W4-05)

**Overall status: neither exact rational feasible point nor exact dual witness; sparse-subcone membership UNRESOLVED; no KILL; full H Gamma3 incl. parity-3 NOT BUILT. No corridor move.**

- **Exact data of the corrected system.** `D_s^{-1} A_map x + c = a` at s=3/5: `V=K*49/8` integral exactly (max round err 0); 7,639 rows = 2,578 non-squarefree + 5,061 squarefree; orbit sizes s_r in {49,98,196,392} histogram 7/33/575/7024, sum 2,869,685=C(53,5); target a exact rationals from the W2 bundle; block map 7,639 x 94,891, 492,073 nonzeros; 5,061 squarefree rows all support 5. New exact fact: adding the 2,410 squarefree rows whose corrected SCS slack is <=1e-12 still peels completely — **4,988 rows peeled, 0 remaining** (0.86 s).
- **Numerical boundary point.** Reproduced W2 corrected SCS: max residual 1.244516170118004e-7, 2,410 slacks <=1e-12, block eigmin -2.95e-9..-7.10e-10. Not a certificate.
- **Direct dual-witness SDP.** Bounded formulation `max t s.t. D_l(lambda)>=0, lambda_sq>=0, t<=-a.lambda, t<=1` (7,640 vars, 99,954 constraints, 504,775 nnz); trajectory t hovered within ~2e-4 of 0, no t=1 witness; no dual infeasibility certification.
- **Low-rank dual structure (numerical).** Near-optimal dual blocks ranks 5,5,5,5,10; objective b.lambda=-1.7603e-9, normalized ratio -3.338e-13; cone violations ~1e-13; range(D_l) matches small-eigenvalue primal subspaces (overlap singular values 1); 2,410 active squarefree rows with lambda_norm>0 and c<=1e-12; complementarity. This identifies the exposed face (r_l=5,5,5,5,10).
- **Exact rationalisation attempts (not completed).** Rounding+peeling from boundary point leaves 21 negative slacks (min -7.6009375e-10) and block eigmin -6.48e-9..-7.09e-10. Face-restricted margin SDP (fix c_I=0 on 2,410 rows, maximize t with B_l - t(I-U U^T)>=0, c_J>=t): t still positive at iter 3250 (0.0498) but pri res 0.088, not converged; no point saved; exactification pipeline prepared but not executed. Full H Gamma3 (incl. 104 parity-3 irreps, 58,287 additional parameters; 158,239 scalar params total) not built.
- **Backlinks:** W2-CH02 + W2_CH02_VERIFY; WAVE3_INTEGRATION W4-05 (`:299`), O-CH02-REPAIR (`:274`); W2-CH02 §2.2, §13.

### 2.6 W4-B4EXACT — rigorous one-sided b4 upper bound, B5 sizing (task-40; W4-08)

**Overall status: author-exact rational upper bound for b4; no rigorous lower bound; no certified interval; B5 counts exact, no b5 SDP; theta-tightness and finite-n-only caveats unchanged. No corridor move.**

- **Exact rational subblock reduction (author-exact).** 19 integer blocks with sizes `[31,15,64,30,6,3,116,1,4,35,18,57,56,12,38,15,19,14,42]`, `sum s_lambda=576`, `sum s_lambda^2=31768`; exact integer character orthogonality verified; rational subspaces replace numeric slice bases (H-weight or involution eigenspaces, r_lambda*m_lambda dims); equivalent compressed SDP `A_comp` shape (71114, 3665), nnz 425154. This is a strict refinement of W3's numeric slice basis.
- **Compressed solve (numerical).** Clarabel direct, tol 1e-9, max_iter 3000, `AlmostSolved`, 43 iterations, 1841.4 s on wick: primal `119.53671015397009`, solver dual `119.53671497564575`; diagnostics: dual residual 1.16e-8, min nonnegative dual 1.13e-10, dual PSD block min eig ~1e-9..4e-8, primal block min eig ~-1e-10.
- **Rigorous rational upper bound (author-exact).** `b4 <= 61202798242797358407 / 512000000000000000 = 119.53671531796358`. Construction: D=10^15 round of the dual y (505 free equalities, 54,437 nonnegative duals, all positive integers), 19 integer PSD blocks checked by FLINT fmpz_mat.fflu (P=I, all pivots >0), exact rational stationarity residual with common denominator D*2^26 = 67108864000000000000000, sum positive residuals 3.4231807463867185e-7, b_lin^T y = 118.53671497564552; weak duality plus box 0<=z<=1 (from compressed PSD + M_00=1 + Cauchy-Schwarz) gives U. Fourth root 3.3065517907820694. This is 5.41e-6 above W3's numerical primal and 3.10e-6 above its solver dual end.
- **Rigorous lower bound — NOT CERTIFIED.** Rational rounding of the compressed primal at D=10^6 satisfies all linear constraints exactly (value 373552/3125 = 119.53664) but the FLINT exact PSD check fails on 16/19 blocks (only blocks 5,7,8 pass); same for W3 stage-4 point rounding. A max-margin interior SDP (`max t s.t. C_l(z)-t I>=0`) did not complete; no value used. So no certified interval `[L,U]`; W3's numerical bracket remains numerical.
- **B5 sizing (exact recomputation, author-level).** `|I5|=7^5-3^5+1=16565`; `|B5|=3840`; Burnside sums give 51 vertex orbits, 112,976 ordered pair orbits (incl. diagonal), 57,187 unordered distinct pair orbits, 57,238 incl. diagonal; shift-reduced `C5=20551`; 36 irreps (32 nonzero multiplicities; max m=132); `sum m^2=112976`, `sum m(m+1)/2=57238`, `sum (dm)^2=19792625`. Ratios vs B4: states 7.14, group 10, vertex 1.65, pair 6.00, C variables 5.61, slice area 6.07, sum m^3 12.28, full isotypic area 33.9. **b5 SDP not run; no b5 value.**
- **Backlinks:** W3_B4; WAVE3_INTEGRATION W4-08 (`:302`); WAVE3_VERIFY §2; W4_B4EXACT §1-§5.

---

## 3. WHAT SURVIVED, WHAT DIED, AND EXACT STATUS LEDGER

### 3.1 Survived / strengthened

- **W4-SOS3 exact rational SOS-3 leaves:** 11 faces, 11 orbits / 44 faces; exact identity + exact LDL; author-exact pending independent grader.
- **W4-FCOVER exact F cover:** full k=5 census 3,843/3,876 exact CP leaves (15,372 faces); 84 sampled CP-positive exact leaves; 0 k=5 vacuous orbits. **Merged exact coverage = 5,419 orbits / 21,611 faces = 2.06505% / 2.06099%.**
- **W4-C1N3 numerical branch structure:** branch B at s=.60 support 85 m=.0284386208659826 (new lowest-of-record); N85 m=.0285412246204182; P73 continuation; no C1<0 in 4,809 KKT points or branch tracks; bordered C1 pencil exact identity.
- **W4-SP diagonal-deficit inequality:** `Delta >= -(1/n) ln(1-eta) >= eta/n` (proved for every p); ED sufficient target defined; record Delta floor .132092123 and diagonal L2 floor .104430322.
- **W4-B4EXACT:** rigorous b4 upper bound 119.53671531796358 (author-exact); exact rational 19-block B4 reduction; exact B5 counts.
- **Unchanged survivors:** W3 G2F exact k<=4 leaves (1,565 orbits); W2 survivors; W2_VERIFY 6/6; W3_VERIFY PASS on its scope; F6 conditional architecture.

### 3.2 Died / retracted / refuted / newly corrected

- **No new retraction or refutation in Wave 4.** All W2/W3 retractions/refutations remain in force: CH-02 old certificate RETRACTED; CH-03 TDD REFUTED; CH-04 g_lambda killed for all lambda>0; CH-05 beta3=L3 REFUTED/unformulated; literal W1-IT-02 concave-G template KILLED (SP itself not refuted).
- **Coverage merge correction:** do not quote W4-FCOVER's 5,408/21,567 or W4-SOS3's 1,576/6,239 as the after-W4 total; use **5,419/21,611**. W4_FCOVER and W4_SOS3 were written within a minute of each other; each baseline excludes the other's increment.
- **W4-SP off-support slack label erratum:** `0.00729135` is max off-support excess, not min slack; min slack is `1.3000220448e-5`. No effect on conclusions.
- **W4-B4EXACT is not a certified interval:** only the upper endpoint is rigorous; the lower endpoint is numerical. Quote `b4 <= 119.53671531796358` (author-exact), and the W3 bracket as numerical.
- **W4-C1N3 branch B is not global:** 0/2400 starts at .60 hit it; record only; independent verification pending.
- **W4-SOS3 negative k=15 relaxation is not a G2 kill:** no certified point with `x_T^T Q_I x_T<0`; a class failure is not a counterexample. SOS-4 not run.
- **W4-GAMMA3 is not a KILL:** no exact dual witness; sparse subcone unresolved; full H Gamma3 not built.

### 3.3 Master status ledger (after Wave 4; author-level unless marked)

| item | exact status after W4 | evidence note |
|---|---|---|
| certified corridor / truth anchor | **unchanged historical baseline** | no W4 result modifies it; no corridor claim |
| CH-01 exact F leaves k<=4 (W2+W3) | **author-exact; W3 spot-check PASS; pending full grader** | 1,565 orbits / 6,195 faces |
| W4-SOS3 11 rational SOS-3 leaves | **author-exact, pending independent grader** | 11 orbits / 44 faces; exact identity + positive LDL; D=10^9 |
| W4-FCOVER k=5 exact CP leaves | **author-exact, pending independent grader** | 3,843 / 3,876 orbits = 15,372 faces; 33 CP failures; all D=10^5, 29 pivots >0 |
| W4-FCOVER k=6-20 sample CP census | **NUMERICAL** | 110 reps: 84 CP-positive (exact leaves, sampled only), 26 CP failures, 0 vacuous; seed 20261217 |
| **merged exact F coverage after W4** | **5,419 / 262,415 orbits; 21,611 / 1,048,575 faces; 2.06505% / 2.06099%** | 1,565 + 11 + 3,843; open 256,996 orbits / 1,026,964 faces |
| SOS-3 batch on 59 CP failures (33 k=5 + 26 sample) | **PENDING at report write** | 59 tasks launched 18:43 EST, 12 workers; no value returned |
| k=15 negative W2-failing face | **UNCLOSED by SOS-3; not a counterexample** | SOS-3 -7.887106e-5; +CP -7.96985e-5; +DNN -7.59560e-5; Handelman-3 infeasible; SOS-4 not run |
| W4-C1N3 P73 continuation | **NUMERICAL** | .60 -> .555, support 73 -> 124; all KKT; reproduces W3 new branch |
| W4-C1N3 N85 branch | **NEW NUMERICAL local KKT** | .60 support 83, m=.0285412246204182 |
| W4-C1N3 B branch | **NEW NUMERICAL lowest-of-record local KKT; pending verification** | .60 support 85, m=.0284386208659826; C1=.3844266221; Theta=.2664901103; Phi-E=1.6561753870; Delta=.1589142604; strict local Hessian |
| W4-C1N3 crossings / lowest-of-record | **NUMERICAL** | B on (.5646559759415672,.60]; BLK on [.555,.5646559759415672]; P73-BLK .5891125544; BLK-C33 .5956882055 |
| C1>=0 | **OPEN; NUMERICAL support (no C1<0)** | 4,809 KKT points: min C1=.1860069143; branch-track min .2306856108; no structural proof |
| bordered C1 pencil | **identity PROVED algebra; inertia NUMERICAL; structural positivity NOT obtained** | Schur -C1/2; inertia (k-1,1,0); x+y<2 scalar restatement |
| corrected window concavity Phi>=E | **OPEN; unchanged from W3** | global-minimiser qualifier; u1 endpoint unresolved |
| SP entropy floor | **OPEN; not refuted** | record Delta floor .132092123; diagonal L2 .104430322; no n-uniform c |
| diagonal inequality `Delta >= -(1/n)ln(1-eta) >= eta/n` | **PROVED (elementary, author)** | §2.4; all rows checked; linear route cannot give uniform c |
| ED target `q_x <= exp(-c n)` | **OPEN; sufficient for SP, stronger** | candidates (.56,.17), (.60,.10); no proof |
| 343-state Lambda_3 theta-body | **NOT RUN (W4-09 not reported)** | W1-IT-03 unrun falsifier |
| corrected sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | W4-GAMMA3: numerical boundary; dual witness not found; face margin t=.0498 unconverged; peel 4,988 rows |
| full H Gamma3 incl. parity-3 | **NOT BUILT** | 158,239 scalar parameters; 104 parity-3 irreps |
| CH-02 old exact certificate | **RETRACTED (unchanged)** | orbit-summed map vs per-monomial target |
| B4 exact rational subblock reduction | **author-exact, pending independent grader** | 19 integer blocks, sum s^2=31,768; exact character orthogonality |
| B4 compressed SDP | **NUMERICAL, AlmostSolved** | primal 119.53671015397009, dual 119.53671497564575, 43 iter |
| b4 rigorous upper bound | **author-exact, pending independent grader** | b4 <= 119.53671531796358 (rational dual + exact residual + FLINT PSD) |
| b4 rigorous lower bound | **NOT CERTIFIED (blocker)** | rounding fails exact PSD on 16/19 blocks; max-margin SDP not complete |
| b4 numerical bracket | **NUMERICAL only** | W3 [119.5367099074, 119.5367122133]; no certified interval |
| B5 counts | **exact recomputation, author-level** | 16,565 states; 3,840 group; 51 vertex orbits; 57,187 pair (57,238 incl. diag); C5=20,551; 36 irreps |
| b5 SDP | **NOT RUN** | sizing only |
| theta-tightness of L3 | **finite-n NUMERICAL signal only; unchanged** | L3=theta and L3<theta both OPEN |
| F6 conditional chain G2 ∧ C1_alln ∧ SP => Theta<vartheta | **CONDITIONAL; all premises open** | no all-n proof |
| W4 independent verification | **PENDING** | WAVE4_VERIFY.md (task-43) absent at write time |
| overall corridor | **unchanged** | no corridor movement claimed |

---

## 4. UPDATED FRONTIER SLATE FOR WAVE 5

Ranking rule unchanged: (i) explicit route to a strict corridor move or decisive separation; (ii) number and sharpness of open nodes; (iii) concrete next finite computation with acceptance/kill test; (iv) calibration and prior-art status. Wave 4 created no new all-n upper bound. F6 remains the only complete conditional architecture; F2 has the largest exact-coverage gain; O-GEOM-L3 gained a rigorous finite-n upper bound but still has no rigorous lower bound; F3 is unresolved.

| Priority | Frontier | Wave-4 delta and current status | Wave-5 objective |
|---|---|---|---|
| **1** | **F6 — all-n response–Dirichlet C1 / Phi / SP** | W4-C1N3: new lower branch B/N85, P73 continuation, no C1<0 in 4,809 KKT points, bordered pencil identity but no structural proof. W4-SP: exact diagonal inequality, linear eta/n obstruction, ED target, no all-n proof. SP composition template still dead. | Prove C1_alln; replace SP with direct n-uniform entropy-floor argument (ED or another); verify branch B; find KKT-specific inequality for x+y<2. |
| **2** | **F2 — G2 global optimality at n=2** | Merged exact F coverage 5,419/262,415 orbits (21,611 faces) = 2.065%/2.061%; W4-SOS3 11 rational SOS-3 leaves; W4-FCOVER full k=5 3,843/3,876 exact CP leaves; 33 k=5 CP failures + 26 sample CP failures pending SOS-3; k=15 negative face; SOS-4 not run. | Collect SOS-3 batch, rationalise positives, attack k=15 face; complete k=6 exact CP census; keep exact coverage counts only. |
| **3** | **F3 — Gamma3 restricted-symmetry / level-3 finite cone** | W4-GAMMA3: corrected sparse Gamma3 UNRESOLVED, no certificate or dual witness; numerical exposed-face structure; peel 4,988 rows; face margin t=.0498 unconverged; full H Gamma3 incl parity-3 not built. | Converge face-restricted SDP + exactify via peel/face solve; or exact dual witness; fallback full H Gamma3 incl. parity-3. Finite gate only. |
| **4** | **O-GEOM-L3 — b4/b5 three-point rate (W1-GEOM-01)** | W4-B4EXACT rigorous upper bound b4 <= 119.53671531796358; compressed primal 119.53671015397009; no rigorous lower bound; B5 counts exact (C5=20,551, 36 irreps, max m=132); b5 SDP not run. | Certify rational primal feasible point/lower bound; close b4 interval; decide whether to launch b5 SDP; all-n T-GEOM-1/L-GEOM-1 still open. No inference L3=theta from finite n. |
| **5** | **F1 — Family 379 Escape B/C** | No W4 progress; g_lambda killed; CEL conditional fork only. | New circular candidate must first pass W32.3 odd-cycle complement products and finite C7^2 gate; otherwise suspended. |
| **6** | **F4 — free probability / spin glass / cavity** | No W4 progress beyond shared C1/SP diagnostics; Lambda_3 theta-body NOT RUN. | Run 343-state Lambda_3 SDP; OPALG-01 n=4; no all-n result yet. |
| **7** | **F5 — number theory / exact algebraic structure** | Untouched by W4. | Carry forward; promote only if an exact leaf gives an all-n strict bound. |
| **8** | **F7 — Branch-A / aperiodic construction** | No W4 progress. | Dormant unless genuine periodic-to-aperiodic step proposed. |
| **9** | **F8 — theta-rank / Conj L_infinity** | No W4 progress. | L-CONIC-3 construction/calibration only if seeded. |
| **10** | **F9 — strictly sub-partition-rank invariants** | No W4 progress. | Construct P3-fitting tensor or close BS. |

**Frontier bottom line.** F6 stays rank 1: it is still the only fully written conditional chain to Theta<vartheta, and Wave 4 supplied no proof of either premise. F2 has the strongest finite exact progress after W4 but is still a finite gate. F3 is unchanged-unresolved. O-GEOM-L3 now has a rigorous upper endpoint but no rigorous lower endpoint and no b5 value. No frontier moves the corridor now.

---

## 5. PROOF OBLIGATIONS AND DEPENDENCY MAP (after Wave 4)

### 5.1 F6 dependency picture

```
G2 (finite n=2 gate: W_2^tensor2 - m_2(s) J in COP_49, s in [u1,3/5])
   |   [OPEN: merged exact F coverage 5,419/262,415 orbits (2.065%);
   |    11 SOS-3 leaves (W4-SOS3), 3,843 k=5 CP leaves (W4-FCOVER);
   |    33 k=5 CP failures + 26 sample CP failures pending SOS-3;
   |    k=15 negative face unclosed; SOS-4 not run; CH-02 sparse Gamma3 unresolved]
   +--> exact C1(2,s) certificate on recorded branch becomes unconditional

C1_alln: C1(n,s;p) >= 0 for all n, s in window, every global KKT minimiser
   |   [OPEN; W4-C1N3: 4,809 KKT points no C1<0; new branch B at .60 support 85
   |    m=.0284386209 (numerical record); bordered pencil identity; no structural proof]
   +--> Theta_n >= 0  -->  Phi_n >= 0 (LC)

SP: exists s0 in (u1,3/5), c>0, forall n: Delta_n(s0) >= c
   |   [OPEN; W4-SP: Delta >= -(1/n)ln(1-eta) >= eta/n proved;
   |    linear eta/n cannot give n-uniform c; ED q_x<=exp(-cn) sufficient target;
   |    record Delta floor .132092123; diagonal L2 .104430322; no proof]

W1-LOGIC-02: G2 AND C1_alln AND SP  ==>  Theta(C7) < vartheta(C7)

Corrected window concavity (separate strengthening; GLOBAL minimisers only):
   Phi_n >= E_q[a] on (u1, 3/5]  [unchanged W3; global-minimiser qualifier; u1 unresolved]
```

### 5.2 Numbered proof obligations (status after Wave 4)

| ID | obligation (precise) | current status / blocking fact |
|---|---|---|
| **O-G2** | Prove `A_s = W_s^{tensor2} - m_cand(s) J_49 in COP_49` for `s in [u1,3/5]`, with exact rational/document certificate. | **OPEN.** Merged exact F coverage 5,419 / 262,415 orbits; 33 k=5 CP failures; 26 sampled CP failures; k=15 negative face; SOS-4 not run; Gamma3 unresolved. G2 alone does not move corridor. |
| **O-CH01-F** | Prove L-CONIC-1: for all nonempty `I subset S20`, `x_T^T Q_I x_T >=0` on `R_I`. | **OPEN.** Author-exact for W3 k<=4 (1,565 orbits) + W4-SOS3 11 orbits + W4-FCOVER 3,843 k=5 orbits = **5,419 orbits / 21,611 faces (2.065%/2.061%)**; 256,996 orbits open. |
| **O-CH01-F-SOS3** | Rationalise SOS-3 leaves; resolve the k=15 negative face with SOS-4 or another class; extend to k>=5. | **PARTIAL:** 11 faces rationalised (W4-SOS3, D=10^9); k=5 census 3,843 exact CP leaves already; **59 SOS-3 tasks pending** (33 k=5 + 26 sample); k=15 negative face: SOS-3 -7.887e-5, +CP -7.970e-5, +DNN -7.596e-5, Handelman-3 infeasible, SOS-4 not run. |
| **O-CH01-I/N** | Define genuine type-I cone `E_s`; define type-N rational boxes and build exact covering tree over `s in [u1,3/5]`. | **UNFORMULATED / NOT RUN (W4-04 not reported).** |
| **O-CH02-REPAIR** | Solve corrected sparse Gamma3 system at s=3/5; produce exact rational PSD/slack certificate or exact dual infeasibility witness; then optionally full H Gamma3 incl. parity-3. | **UNRESOLVED; no certificate and no witness.** W4-GAMMA3: peel 4,988 rows exact; boundary numeric; dual SDP no t=1; face margin t=.0498 not converged; full H Gamma3 not built. |
| **O-N3-73 / branch B** | Verify support-73 witness; continue branch over window; compare to block/33-code; find global lowest branch. | **W3 support-73 PASS (W3_VERIFY); W4-C1N3 continues it and supersedes record with B at .60.** B support 85, m=.0284386208659826, local KKT, not global; independent verification pending. |
| **O-C1** | Prove `C1(n,s;p) = 2 V_h + E - Var_q(r) >= 0` for all n, window s, every global KKT minimiser. | **OPEN; no C1<0 in 4,809 KKT points + tracks (min .1860069143); branch B C1=.3844266221.** Bordered pencil identity exact, inertia numerical; no structural proof. |
| **O-SP** | Prove entropy floor: exists s0 in (u1,3/5), c>0 with Delta_n(s0)>=c for all n. | **OPEN; not refuted; record floor .132092123.** W4-SP diagonal inequality proved; linear route obstructed; ED sufficient target open (.56,.17)/(.60,.10). |
| **O-ED** | Prove `ED(s0,c)`: for all n and global minimisers, `q_x=norm(p)_2^2/m <= exp(-c n)`. | **NEW; OPEN; sufficient for SP, strictly stronger; no proof no counterexample.** |
| **O-PHI** | Optionally prove corrected window concavity `Phi_n >= E_q[a]` (equiv g_n''<=0) on `s in (u1,3/5]` at every GLOBAL minimiser. | **OPEN; unchanged from W3; global-minimiser qualifier; u1 endpoint unresolved.** |
| **O-GEOM-L3** | Prove L-GEOM-1 / compute `b4`; decide whether `L3 := lim b_n^(1/n) < vartheta`. | **OPEN.** W4-B4EXACT: author-exact upper bound b4 <= 119.53671531796358; no rigorous lower bound; compressed primal 119.53671015397009; W3 numerical bracket; B5 counts exact, no b5 SDP. |
| **O-B4-LOWER** | Certify a rational exactly PSD primal feasible point for the B4 compressed SDP (or a certified lower bound/interval). | **NEW; OPEN (blocker).** Rational round fails PSD on 16/19 blocks; max-margin SDP not completed. |
| **O-GAMMA3-ALLN** | ML-Gamma3: all-n Gamma3 dual sequence/rate `< vartheta`. | **OPEN; no construction; W4 finite n=2 sparse cone unresolved.** |
| **O-TYPE-LIMIT** | If beta3 is retained, define explicit n-uniform SDP reproducing b2 not Las3. | **UNFORMULATED; CH-05 calibration refuted (W2; unchanged).** |
| **O-ESCAPEC** | Prove CEL or new circular spectral candidate sound on all circular graphs; pass W32.3 odd-cycle complement products and finite C7^2 gate. | **OPEN; g_lambda killed (W2); no W4 candidate.** |
| **O-ESCAPEB** | Complete crossing-wire catalyst CA; conditional closure premise S34 T2.1/T2.2(1). | **OPEN conditionally; untouched by W4.** |
| **O-LEGACY** | Remaining W1 obligations: P6 (HN), C5/C6 (D_pc), BS/Phi_Q, L1 theta-body, L-CONIC-3, CA, ML-M2-alln, D_n convexity; **343-state Lambda_3 theta-body**. | **OPEN; unchanged by W4; Lambda_3 still NOT SEEDED/NOT RUN; W4-09 not reported.** |
| **O-VERIFY** | Independent grading of W4 claims (SOS-3 rational certificates, FCOVER exact counts/sample, C1N3 branch B, B4EXACT upper bound, GAMMA3 structural, SP identities). | **PENDING; WAVE4_VERIFY.md / task-43 absent at write time.** W3_VERIFY PASS on its declared scope only (15 exact reps + 5 vacuous spot-check, not full census). |

---

## 6. RECOMMENDED NEXT COMPUTATIONS FOR WAVE 5

These are proposed assignments for the lead/PMO; no task is created by this memo. Acceptance and kill criteria are explicit; no arbitrary limits.

| ID | next computation | acceptance / kill criterion | depends on / suggested lead |
|---|---|---|---|
| **W5-01** | **Independent Wave-4 verification and coverage-merge audit (task-43 intake).** Verify W4-SOS3 11 exact rational SOS-3 certificates (identity + positive rational LDL), W4-FCOVER k=5 count/spot-check/sample protocol, W4-C1N3 branch B/N85 replay, W4-B4EXACT rational upper bound and B5 counts, W4-GAMMA3 structural claims (peel/ranks). Record merged coverage 5,419/21,611 and the W4-SP off-slack erratum. | PASS if quoted exact claims reproduce; any discrepancy is an erratum. Verification is not a new result. | W4 reports; w4-verifier + independent verifier; CPU |
| **W5-02** | **SOS-3 batch intake + k=15 negative-face attack.** Retrieve the 59-task batch results (33 k=5 CP failures + 26 sample CP failures); rationalise all positive SOS-3 leaves exactly (identity + exact LDL); classify negatives. For `I_neg=[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` try restricted SOS-4 / SOS-4 proper / SOS-3+DNN+CP; search for a certified violating point. | PASS = exact rational SOS-3/SOS-4 leaf (identity + PSD) or certified point with x_T^T Q_I x_T < -1e-9 (G2 kill). A negative relaxation is a class failure, not a kill. | W4-SOS3 §4; W4-FCOVER §4-5; w4-sos3 + w4-fcover + verifier; SDP/exact arithmetic |
| **W5-03** | **Complete k=6 exact CP census (9,720 orbit reps / 38,760 faces per orbit-size data) and rationalise CP-positive reps; run SOS-3 on CP failures; optionally extend the k=7-20 stratified sample.** | Adds exact leaves; if all k=6 closes, merged total becomes 15,139 orbits / 60,371 faces (5.77% / 5.76%). KILL G2 only on certified negative point. Report coverage fractions, not proof of L-CONIC-1. | W4-FCOVER pipeline; w4-fcover + geometry + verifier; CPU/SDP |
| **W5-04** | **C1 all-n continuation.** Replay branch B and N85; continue B over the window to u1; global-check B; test whether B has a combinatorial structure (25 distinct weights, many repeated); attempt a KKT-specific structural inequality for `x+y<2` / `C1>=0`; keep bordered-pencil routes that failed in W4 as closed. | PASS = all-n C1 proof; any KKT C1<0 kills C1; branch improvement only numerical record. Do not claim global optimality without certificate. | W4-C1N3; w4-c1n3 + w1-it/spec; CPU |
| **W5-05** | **SP/ED program after the diagonal route.** Compute Delta, eta, q_x, L2 for new branches B/N85; search n=5-6 global-like minimisers at s=.56 and .60 for ED candidate violations; attempt structural proof of ED via `eta=s p^T A p/m` (exponential collision bound). | PASS = proof of ED (=> SP) or any KKT/global point Delta<=0 kills SP; violation of an ED candidate is not SP kill; report calibration only. | W4-SP; W4-C1N3; w4-sp + IT/stat; CPU |
| **W5-06** | **Gamma3 repair continuation (W4-05).** Converge the face-restricted margin SDP with checkpointing/warm start; exactify a relative-interior point via the 4,988-row peel + 115 face constraints; if no point, find an exact rational dual witness; fallback full H Gamma3 incl. parity-3. | PASS = exact rational feasible certificate for corrected sparse Gamma3 at s=3/5; KILL sparse subcone = exact dual witness L with L(P_A)<0; otherwise UNRESOLVED. Finite gate only. | W4-GAMMA3 §4-5; w4-gamma3 + W3-conic/W3-rep; sparse SDP |
| **W5-07** | **b4 rigorous lower bound and b5 build.** Obtain an exact rational exactly-PSD primal feasible point for the B4 compressed SDP (or certified lower bound/interval); optionally construct B5 exact rational subblock bases and attempt the b5 SDP. | PASS = rigorous lower bound / certified interval for b4; b5 bracket/root/rho only if run; finite n only, no L3=theta inference. | W4-B4EXACT; w4-b4exact + W3-geom + verifier; SDP/exact arithmetic |
| **W5-08** | **G2 type-I and type-N branches (W4-04 never run).** Define admissible type-I cone E_s and run r=1..6; extend the s=3/5 rational leaf to rational boxes over s in [u1,3/5], including S21/S20 switching and support-drop boundaries. | I live if optimum reaches m_cand-1e-8; kill I branch if all r<=6 stay at <=K2*+1e-7=0.093122281; if undefined record definition obstruction. N PASS = complete rational covering tree proves G2 all-s; KILL = feasible x/s below m_cand. | O-G2; w3-tcs/w3-conic + verifier; exact rational arithmetic |
| **W5-09** | **343-state Lambda_3 theta-body SDP (W4-09 never run).** Run the W1-IT-03 Lambda_3 SDP at the n=3 33-code point and at the new B/support-73 candidates. | Use W1-IT-03's pre-registered test; record value vs theta-body ceiling. No arbitrary limit. | W1-IT-03; w3-it/stat + verifier; SDP |
| **W5-10** | **Ledger/verification intake and carry-forward.** Apply coverage 5,419/21,611, the W4-SP off-slack erratum, the one-sided b4 status and branch-B record only after W4_VERIFY; carry W1/W2/W3 legacy leaves; do not revive killed TDD/g_lambda/old CH-02 certificate/concave-G template. | PASS if independent replays and corrections are recorded without silent erase; no corridor/admission change from bookkeeping. | VER + CRO + RTL + PMO |

**Recommended emphasis.** W5-02/W5-03 finish the F2 push (SOS-3 intake plus full k=6); W5-04/W5-05 attack the two open F6 premises; W5-06 gives Gamma3 its needed exact conclusion; W5-07 is the main non-F6 finite-n rate task, now one-sided. W5-08 and W5-09 are carried unrun W4 items (I/N branches, Lambda_3). Do not treat branch B, ED candidates or the b4 upper bound as proofs; do not quote W4 partial coverage totals in place of the merged 5,419 total.

---

## 7. UNRESOLVED DISAGREEMENTS, CORRECTIONS, AND BOOKKEEPING

1. **Wave-4 verification is pending.** `WAVE4_VERIFY.md` / task-43 was absent at write time. All W4 claims in this memo remain author-level; no CRO admission, no crossref node, no ledger row, no commit. W3_VERIFY PASS covers only its declared W3 scope (15 exact reps + 5 vacuous spot-check plus support-73/b4 replays); it did not audit SOS-3/DNN/Handelman/counterexample claims or the full k<=4 census.
2. **Coverage merge.** W4_FCOVER reports 5,408 orbits / 21,567 faces because it starts from the W3 1,565 exact orbits; W4_SOS3 reports 1,576 / 6,239 because it adds its 11 orbits to the same W3 baseline. Neither includes the other. The integrated exhaustive total is **5,419 / 262,415 orbits = 21,611 / 1,048,575 faces = 2.06505% / 2.06099%**. The 84 W4-FCOVER sampled exact leaves are not exhaustive coverage and were excluded; the 11 W4-SOS3 orbits are not in W4_FCOVER Appendix B's 26 sample CP failures (INT face-list comparison), so no double counting with the sample-failure list was found.
3. **W4-SP off-support slack label.** Line 41 of W4_SP calls `0.00729135` the support-73 off-support slack. Arithmetic on W3_C1SP Appendix A gives `min_{x notin S}((Wp)_x - m) = 1.3000220448e-5` (as W3_VERIFY §1.2 and W4_C1N3 §1) and `max_{x notin S}((Wp)_x - m) = 7.2913485957e-3`. The former is the off-support slack; the latter is the max excess printed in W4-SP. No Delta/eta/L2 result is affected; recommend correcting the label.
4. **b4 is one-sided.** The W4-B4EXACT upper bound `119.53671531796358` is author-exact only after independent grading; the lower endpoint is NOT certified. W3's `[119.5367099074, 119.5367122133]` is a numerical bracket, not a certified interval. The W4 compressed solve primal 119.53671015397009 lies inside that numerical bracket; its solver dual 119.53671497564575 is weaker than W3's dual; the rigorous upper bound is above both. Quote the bound as an upper bound only.
5. **New branch B is a record candidate, not admitted and not global.** It is a strict local KKT point on its support with positive off-support slack and positive tangent Hessian; independent verification is pending. The scans missed it (0/2400 at .60), so 'lowest-of-record' is not 'global minimum'. If verification passes, it replaces the W3 support-73 numerical record at s=.60; the W3 support-73 point itself remains a valid strict local KKT record. No exact theorem is contradicted.
6. **SOS-3 batch results not in hand.** W4-FCOVER §4/§5.2 explicitly say no SOS-3 value had returned; the absence of a value is not a negative result. The k=15 negative relaxation is a failure of that certificate class, not a G2 counterexample. Full SOS-4 was not run; its reported size is a size report, not a theorem against SOS-4. W4-SOS3's positive SOS-3 leaves are exact rational F leaves, not a proof of L-CONIC-1 or G2.
7. **Gamma3 stays UNRESOLVED, not killed.** No exact dual witness was found (dual SDP t hovered near 0); no exact rational feasible point (rounding leaves negative slacks/eigmin); the face-restricted margin SDP still had t>0 at iter 3250 with pri res .088 and was not converged; full H Gamma3 incl. parity-3 not built. The W2-CH02-4 certificate and its consequence remain RETRACTED; the corrected sparse system is the only live finite membership question.
8. **B5 counts are author-level exact recomputation only; no b5 SDP value exists.** The b5 sizing is not a tractability proof; b5 SDP was not run. b4/b5 statements are finite-n only.
9. **All W2/W3 corrections and retractions remain in force:** W2 CH-02 retraction; CH-03 TDD refuted; CH-04 g_lambda killed for all lambda>0; CH-05 beta3=L3 refuted/unformulated; W3 concave-G composition template IMPOSSIBLE (SP not refuted); literal all-KKT reading of Phi>=E false (global-minimiser qualifier mandatory, u1 endpoint unresolved); W2 CP k=12 census 5/8 vs 6/8 borderline; W1-GEOM-01 finite-n supermultiplicativity caveat. Nothing in Wave 4 revives a killed claim.
10. **No corridor claim and no admission.** This integration writes only this memo; the truth anchor is quoted only for calibration. No W4 result moves the corridor; both `Theta<vartheta` and `Theta=vartheta` remain open.

---

## 8. DELIVERY NOTE

This is the task-42 (`w4-integrator`, tree-bba8c42c2ad1a828) Wave-4 integration memorandum. It read all six WAVE4 reports and `WAVE3_INTEGRATION.md`/`WAVE3_VERIFY.md` in full, performed only the INT arithmetic checks listed in §1.1, and writes only `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4_INTEGRATION.md`. It commits nothing, modifies nothing else, and makes no corridor claim. `WAVE4_VERIFY.md` (task-43) was not present at write time; its verdict must be appended by the lead/verifier when available.

*End of WAVE4_INTEGRATION.md — task-42, tree-bba8c42c2ad1a828. No commit.*
