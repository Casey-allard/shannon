# WAVE 2 INTEGRATION — C7 GRAND BLACKBOARD v2

**Timeline:** tree-bba8c42c2ad1a828 · task w2-integrate  
**Shared task:** task-29 (revision 2; owner w2-integrator)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2_INTEGRATION.md` only. No commit. No other file modified.  
**Inputs read:** all seven WAVE2 Markdown files (`W2-CH01.md`, `W2-CH02.md`, `W2-CH03.md`, `W2-CH04.md`, `W2-CH05.md`, `W2_VERIFY.md`, `W2_CH02_VERIFY.md`), including the embedded CH-02 erratum/retraction and its post-verifier repair section; `WAVE1_INTEGRATION.md`; `WAVE1_CHIMERAS.md`; `WAVE1_REDTEAM.md`; `CHARTER.md`; `AMENDMENT_1.md`; `PHASE0_INTEGRATION.md`; the W1 status register and source-card numbers as recorded in WAVE1_INTEGRATION and the W2 reports. W1 source memos were not re-read in full by this integration seat. The CH-02 certificate metadata was checked and its SHA-256 and byte count were re-checked locally.

**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and `Theta(C7) = vartheta(C7)` remain open. **No Wave-2 result moves the corridor.**

**Status conventions.** `author-PROVED` / `author-exact` means an author proof or exact computation with an independent grader still pending; `VERIFIED` means independently replayed; `NUMERICAL` means floating-point solver evidence; `RETRACTED` means explicitly withdrawn; `REFUTED` means an explicit counterexample or failed calibration; `OPEN` / `UNRESOLVED` means no conclusion. No claim here is CRO-admitted. Self-labelled PROVED statuses below are deliberately kept at author-level until independent grading and CRO admission.

---

## 0. BOTTOM LINE

1. **0/5 Wave-2 chimera cards moves the corridor; none establishes an all-n bound.** The corridor is unchanged. Wave 2 produced one retraction, two refutations, one exact kill theorem, one partial G2 advance, and a 6/6 PASS independent replay of selected Wave-1 numbers.
2. **CH-01 (G2 hybrid certificate) remains OPEN.** It is not proved and not refuted, and as stated it is not yet a well-posed theorem (type-I predicate and rational partition undefined). New exact partial results at `s=3/5`: the recorded seed leaf and H1/H2 replay exactly; the S20 face family has 262,415 nonempty orbits; all 20 singleton face conditions are certified exactly (12 faces by rational conic-product certificates, 8 by rational Farkas vacuity). The tested SDP certificate class is incomplete at larger faces. L-CONIC-1 stays OPEN.
3. **CH-02's central claim is RETRACTED.** `W2_CH02_VERIFY.md` found that the stored Gram map is orbit-summed while the target coefficients are per-monomial; row 0 gives `B_0[0,0]=a_0/49` instead of `P(e_0)=a_0`. The exact rational certificate W2-CH02-4 and the claimed consequence `A_{3/5} in Gamma3`, `A_{3/5} in COP_49`, and global optimality of `m_2(3/5)=143104/1534511` are RETRACTED. The exact H-multiplicity vector and F3 arithmetic survive. A row-normalised SCS rerun is boundary/near-infeasible (max residual 1.24e-7; negative block eigenvalues around 1e-9); exact rationalisation fails (804 nonpositive slacks; block eigmin about -5.7e-9). Post-repair status: **UNRESOLVED / NOT CERTIFIED**.
4. **CH-03 (TDD, `C1 >= E_q[a]/n`) is REFUTED at the closed-window endpoint `s=u1`.** For `n=2`, `p = (1/49) 1 + (1/50) f tensor f`, `f_i=cos(6 pi i/7)`, is a global minimiser at `s=u1` with `C1 = 0.445584258619` and `E/2 = 0.526047541801`, margin `-0.080463283182`. An `n=3` counterexample has margin `-0.038513957691`. The claimed pressure-concavity implication is also wrong: the correct equivalence is `g_n'' <= 0` iff `Phi_n >= E_q[a]`, not `>= E_q[a]/n`. `C1 >= 0`, LC, SP, and the corrected window-concavity claim are not refuted; they remain open.
5. **CH-04's `g_lambda` ansatz is killed for every `lambda > 0`.** With `a=3/32`, `b=55/972`, `D=b*vartheta-a*vartheta_bar=-0.010076567043465<0`, `g_lambda(C7)g_lambda(C7bar)=7+lambda(D-ab lambda)<7`; this violates the proved W32.3 odd-cycle complement-product inequality at `p=7` and soundness on `C7 box C7bar` (alpha=7). The finite monotonicity and single-generator checks pass but do not rescue the ansatz. CEL remains open, only in the conditional fork.
6. **CH-05's `beta3 = L3` identification is REFUTED at its own n=2 calibration and beta3 is not well-defined in the record.** The exact B_n orbit counts (25/172, 325/14,878, 2,925/862,924, 20,475/37,752,925) pass, but 325 and 14,878 are ordered 3- and 4-point configuration counts, not SDP dimension. The actual 3-point b2 SDP has 41 states, 73 variables, five blocks (5,20,8,5,3), value `10.259447586228582`; the only concrete level-3 object (`Las_3^+`) has K=233 states, 2164 variables and value at most `10.006075` fresh (recorded at most `10.000025`). The types do not match.
7. **W2 independent verification:** `W2_VERIFY.md` reports 6/6 target groups PASS on quoted Wave-1 numbers (G2 candidate `m`, W1-TCS exact rationals, F3 counts, W1-IT n=2/n=3 audit rows, WILD 28-code MMI, W1-GEOM counts) with only minor wording caveats; it did not verify any new Wave-2 author result. `W2_CH02_VERIFY.md` is the one dedicated Wave-2 verification: verdict FAIL for the CH-02 certificate.
8. **F6 remains the only complete architecture to a strict corridor move, but it is weaker after Wave 2.** Its three open nodes are still G2 (finite n=2 side gate), all-n `C1 >= 0`, and SP. TDD is no longer a live strengthening; the corrected window-concavity target is `Phi_n >= E_q[a]`, and the unwindowed all-s form remains refuted. F6 has no all-n proof yet.

---

## 1. SCOPE, EVIDENCE STATE, AND WHAT THIS INTEGRATION REPLAYED

### 1.1 Verification state

| layer | source | what it covers | verdict |
|---|---|---|---|
| Independent Wave-1 replay | `W2_VERIFY.md` (task-28) | six requested W1 target groups | **6/6 PASS**; minor wording ambiguities only; no W2 author result audited |
| Independent Wave-2 audit | `W2_CH02_VERIFY.md` | CH-02 exact certificate bundle | **FAIL**; exact arithmetic passes but map scaling is fatally wrong; PSD blocks and orbit/target checks separately pass |
| Author Wave-2 reports | `W2-CH01..CH05.md` | new partial results, refutations, kill theorem | author-reported; independent grader pending for all new material except CH-02 verifier finding |
| INT local replays | this task | CH-01 exact seed leaf, CH-03 n=2 counterexample, CH-04 scalar kill, CH-02 artifact hash | all quoted values reproduced; this is an integration replay, not a substitute for independent grading |

**INT local replay details.** Using local Python 3 + NumPy 2.5.4 (CPU only):
- CH-01 seed arithmetic: `W_SS` LDL minimum pivot `385024/1294375`; `m=143104/1534511`; max on-support residual 0; min off-support slack `51358/7672555`; tangent LDL minimum pivot `1651237276/5361238125`; `p^T A p=0`. All match W2-CH01.
- CH-03 n=2 endpoint counterexample: `eigmin(W)=-1.22e-15`, `eigmin(W-theta^-2 J)=-1.79e-15`; `E=1.0520950836`, `V_h=5.18e-32`, `Theta=C1=0.445584258619`, `C1-E/2=-0.0804632831818`; uniform margin `+0.02740449067`, S21 margin `+0.10638814407`. Identical to W2-CH03.
- CH-04 scalar: `D=-0.010076567043465`, `theta*theta_bar=7`, and `(theta-a lambda)(vartheta_bar+b lambda)-7` equals `-1.0077e-6`, `-1.0082e-5`, `-1.0130e-4`, `-1.539e-2` at lambdas `1e-4,1e-3,1e-2,1`. Matches W2-CH04.
- CH-02 artifact integrity: SHA-256 `c84b0398373171446b16a0fbd6540a718cb7054d47b6e3d3b0647ee25abf72ca`, size 1,845,201 bytes, matching the meta JSON. The content was not re-audited by INT; use `W2_CH02_VERIFY.md`.

**No status is promoted by this integration report.** It writes no ledger row, makes no CRO admission, creates no crossref graph edge, and commits nothing.

---

## 2. WAVE 2 OUTCOMES, CARD BY CARD

### 2.1 CH-01 — active-face / inertia / interval certificate for G2 (W2-CH01, task-23)

**Overall status: OPEN; not proved; not refuted; not yet a well-posed theorem.** A finite covering of the KKT cell by type-F/I/N leaves was not built. The type-I predicate is undefined and the rational partition is not defined precisely. The fully specified part is the F branch. No corridor movement.

| item | status after W2 | evidence / caveat |
|---|---|---|
| KT-CH-01a seed leaf at s=3/5 | **PASS**, author-exact; INT exact replay | `m=143104/1534511`; min off-support slack `51358/7672555`; min tangent LDL pivot `1651237276/5361238125`. Added exact H1/H2 via rational LDL of `W_SS` (20 positive pivots, min `385024/1294375`) and rank-one identity. |
| KT-CH-01b probe and amplified search | **PASS**, NUMERICAL (no counterexample) | 1024 batched projected-gradient starts + 290 SLSQP refinements per `s in {0.555,0.56,0.58,0.60}`; 32,000 random-support KKT solves per s (128,000 total). No point below `m_cand`; not a proof. |
| KT-CH-01c rank-r augmented dual | **NOT RUN / undefined** | Under natural convex reading `E_s` PSD rank <= r is vacuous since PSD subset K2: `K2 + PSD = K2`; no nonconvex rank-r cone formulation exists in record. |
| Face symmetry reduction | author-exact finite Burnside; pending grader | `Stab_{Aut(C7 box C7)}(S20)` has order 4; 1,048,575 nonempty faces collapse to **262,415 orbits**. Sizes by k: `1,5,50,285,1225,3876,9720,19380,31550,41990,46252,41990,31550,19380,9720,3876,1225,285,50,5,1`. |
| All 20 singleton faces at s=3/5 | author-exact; pending grader | 3 singleton orbits (12 faces) have exact rational conic-product certificates with positive rational LDL (`0.080634943,0.112020085,0.174719242` minima); two orbits (8 faces) have exact rational Farkas `R_I={0}` certificates. |
| Conic-product SDP census | **NUMERICAL** (CLARABEL) | k=2: 50 orbits, 47 certified, 3 vacuous, min t 0.028686, max t 0.607494; k=3: 285, 284 certified, 1 vacuous, min 0.010254, max 0.496626; k=4: 1225, 1224 certified, 1 vacuous, min 0.001674, max 0.401738. Random samples k=5,6 positive; k=8 has 2/8 negative margins; k=10,12,15,18 have failures. Seed-2 active face `card(I)=10` has t=-0.004646. |
| L-CONIC-1 full F-branch | **OPEN** | The tested conic-product certificate class is incomplete; failures are not counterexamples to face positivity. DNN certificate for `I=S` is numerical only (margin 0.05606). |

**Why CH-01 is still a conditional gate only.** If a full certified covering were completed, it would prove G2 (all-s; currently only the seed s=3/5 leaf is exact). G2 then makes the recorded exact n=2 C1 certificate unconditional; all-n C1 plus SP plus the proved P3 chain would be required for `Theta < vartheta`. No all-n bound is implied by CH-01 or by its partial results.

### 2.2 CH-02 — double-symmetry Gamma3 sparse block (W2-CH02, task-24) and independent audit

**Overall status: central exact-certificate claim RETRACTED; CH-02 sparse-subcone membership UNRESOLVED; exact structural pieces survive.**

**Defect and verification verdict.** `W2_CH02_VERIFY.md` independently recomputed the intended polynomial and found that the stored coefficient map is orbit-summed: row r stores s_r times the per-monomial coefficient, while `a_r` is per-monomial. Row 0 has a single map entry `V=49`, and the stored point gives `B_0[0,0]=a_0/49=1391407/75191039`, whereas `P_{A_{3/5}}(e_0)=a_0=1391407/1534511`; required ratio 49. Every one of the 7,639 rows is off by its orbit size (`49 x 7`, `98 x 33`, `196 x 575`, `392 x 7024`). All exact equality, slack, and block-PSD checks pass for the stored system, but it is not the coefficient system of `P_{A_{3/5}}`. The implication `Gamma3 => COP_49` is sound; its premise is not established. The old exact bundle is invalid as a Gamma3 certificate and is kept for audit only.

| item | status after W2 | evidence / caveat |
|---|---|---|
| W2-CH02-1 H-multiplicity vector / block sizes | **author-PROVED (exact finite computation); pending grader; unaffected** | 5,170 positive-multiplicity irreps; `[181,156,156,132,300]` block sizes; `sum d m=2,869,685`; `sum m^2=307,405`; `sum m(m+1)/2=158,239`. Parity dimensions 60,025 / 902,776 / 1,906,884. |
| W2-CH02-2 F3 arithmetic | **exact; independently confirmed by W2_VERIFY** | 181/2397/5061 monomial G-orbits and 9,199,810 / 2,079,209,134 / 9,276,400,710 ordered-pair orbits on parity sectors 1/3/5; sum 7,639. |
| W2-CH02-3 old sparse SDP feasibility | **SUPERSEDED / not valid as a Gamma3 certificate** | It solved the same mis-scaled system. After row normalisation an SCS rerun has status optimal with max residual 1.24e-7, `c>=0` with cmin=0, but negative eigmin around -2.2e-9 to -7.1e-10: boundary, not an interior feasible point. |
| W2-CH02-4 exact rational point | **RETRACTED** | 2,578 exact equalities, 5,061 strict slacks min 1.3955440617238978e-7, all five blocks PD exactly: true for the stored (wrong) system. Corrected system fails on all 7,639 rows for the old x. |
| Consequence `A_{3/5} in Gamma3^[1,5],H subset Gamma3 subset COP_49`, `min p^T W_{3/5}^{otimes2} p=143104/1534511` | **RETRACTED / NOT PROVED** | The exact upper bound at the recorded S20 KKT vector remains independently valid (W2_VERIFY), but the global lower bound/copositivity certificate is missing. |
| Post-verifier repair attempt | **UNRESOLVED / NOT CERTIFIED** | Corrected system `D_s^{-1} A_map x + c = a` (equivalently `A_map x + D_s c = D_s a`). Exact rationalisation from the boundary point: 2,578 equalities hold exactly, but 804 slacks are nonpositive (min -1.82e-9) and block eigmin about -5.7e-9, -1.5e-9, -2.1e-9, -7.1e-10, -3.0e-9. No dual infeasibility witness obtained either. |

**What survives.** The exact H-reduced block list, the exact F3 parity arithmetic, and the proper definitions of the sparse subcone. The corrected boundary/near-infeasible numerics neither prove nor kill the sparse-subcone conjecture. A valid certificate for the corrected system, or a dual witness, is still needed; full Gamma3 with parity-3 blocks remains a fallback.

### 2.3 CH-03 — thermodynamic–Dirichlet domination TDD (W2-CH03, task-25)

**Overall status: REFUTED (author counterexample; n=2 counterexample numerically replayed by INT; independent formal grader pending).** No corridor move by itself.

Let `u1=1/(2 cos(pi/7))=0.5549581320873712`, `theta=7/(1+2u1)=3.317667207394095`, `W_1=I+u1 A(C7)`. At `s=u1`, `W_1` is PSD with a 2-dimensional kernel spanned by `f_i=cos(6 pi i/7)`, `g_i=sin(6 pi i/7)`, so `W_1^2 >= theta^-2 J tensor J`; hence `m_2(u1)=theta^-2=0.09085197228222659` and the global-minimiser set is 24-dimensional. On this face the proposed inequality fails.

| witness (n=2, s=u1) | E | C1 | E/2 | margin C1-E/2 |
|---|---:|---:|---:|---:|
| uniform `(1/49)1` | 1.0520950836 | 0.553452032469 | 0.526047541801 | +0.027404490669 |
| S21 branch (21-support) | 0.388068211539 | 0.300422249838 | 0.194034105770 | +0.106388144069 |
| **`p=(1/49)1+(1/50) f tensor f`** | **1.0520950836** | **0.445584258619** | **0.526047541801** | **-0.080463283182** |
| `p_c`, `c=0.022628700978` | 1.0520950836 | 0.415365612005 | 0.526047541801 | -0.110681929796 |

At `n=3, s=u1`, a second exact-face candidate with `c=0.00294`, `p=1/343 1 + c(f tensor f tensor 1 + f tensor 1 tensor f + 1 tensor f tensor f)`, has `E=1.5781426254`, `C1=0.48753358411`, `E/3=0.5260475418`, margin `-0.038513957691`. The same `(n,s)` face spans margins from `-0.11068` to `+0.10639`, so TDD is not a function of the equilibrium identities alone. The 300-start local KKT scan finds violation of TDD at `s=0.60` too (7/273 local minima, all with `m > m_2(.60)` and `C1>0`; none is global). Uniform independent pair-law null also fails TDD; the statement was genuinely KKT-specific. No sampled point has `C1<0`.

**Corrections carried forward.** `g_n''(beta)=E_q[a]-Phi_n(s)`, so `g_n''<=0` iff `Phi_n >= E_q[a]`, not `E_q[a]/n`; TDD only gives `Phi_n>=C1` and never gives `Phi_n>=E_q[a]`. The threshold `C1>=E_q[a]` is itself false on the record (`n=2,s=.60`: `C1-E=-0.03918161`; n=3 33-code: `-0.20269069`; n=5 records `-0.40014833`, `-0.54688326`). Thus TDD was not a common strengthening of C1 and pressure concavity. Also flagged for CRO: the phase-4/m1-lc product row `Kuu/C1` discrepancy at n=5 (direct `C1=0.732071866` vs printed `0.65314`; signs unchanged).

**What survives.** `C1(n,s;p)>=0` remains a CONJECTURE (not refuted); LC / `Theta_n>=0`, SP, and the corrected window-concavity claim `Phi_n>=E_q[a]` (window only; all-s form already refuted) remain open. Any restricted TDD-like claim must specify `s>u1` and/or a branch-selection rule and has its own open status; no restricted claim is admitted.

### 2.4 CH-04 — soundness-first circular spectral transfer (W2-CH04, task-26)

**Overall status: exact kill of the `g_lambda` candidate ansatz for all `lambda>0`; author-PROVED pending independent grader. CH-04 alternative (2) empty; CEL remains OPEN; no corridor movement.**

With `a=3/32`, `b=55/972`, `theta=vartheta(C7)`, `theta_bar=vartheta(C7bar)=7/theta`:
`D = b*theta - a*theta_bar = -0.010076567043465... < 0`.
Exact algebra: `D = (2351 c^2 - 1458 c - 729)/(7776 c(1+c))` with `c=cos(pi/7) in (0.9,0.91)`; the numerator has derivative `4702c-1458>0` there and value `-1089169/10000<0` at `c=91/100`, so `D<0`.
Therefore for every `lambda>0`,
`g_lambda(C7) g_lambda(C7bar) = (theta - a lambda)(theta_bar + b lambda) = 7 + lambda(D - ab lambda) < 7`.
This is the `p=7` member of the proved W32.3 odd-cycle complement-product family and equals `g_lambda(C7 box C7bar)`; `alpha(C7 box C7bar)=7`, so `g_lambda` is not sound even on the circular subsemiring. No extension to a spectral point `Phi in Delta(G)` can restrict to `g_lambda`.

The finite checks proposed in CH-04 pass but are not enough: KT-T2 monotonicity on the 44-rational grid at lambda `1e-4,1e-3,1e-2`; single-generator soundness cap `2.509351` at r=11/3; `C7^2` cap `1.657489`; `C7^3` cap `1.174751`; `C7^4` (>=108) cap `1.002212`; asymptotic cap `0.627482`. The nonlinear complement-product p=7 inequality kills the whole `lambda>0` family. CEL is not refuted: only the conditional fork remains — if some lambda gives a globally well-defined monotone map on all of `R_circ`, then CEL would fail; no such monotonicity was proved.

### 2.5 CH-05 — type-limit `beta3` = three-point rate `L3` (W2-CH05, task-27)

**Overall status: REFUTED at the n=2 calibration; `beta3` lacks a formal definition; no corridor move.**

**What passed (exact finite computation; author-exact, pending independent grader).** The B_n orbit counts on ordered pairs/triples are `25/172`, `325/14878`, `2925/862924`, `20475/37752925` for n=1..4. These are exact Burnside integers. They equal (by translation normalization) the numbers of `Aut(C7^n)`-orbits on ordered `(d+1)`-tuples: at n=2, 325 = ordered triples, 14878 = ordered quadruples. They are configuration counts, not state/PSD-block dimensions.

**The actual objects and why the identification fails.**

| object | dimension | value / result |
|---|---:|---|
| W1-GEOM-01 3-point SDP b2 | 41 states, 73 orbit variables, blocks (5,20,8,5,3), total 41 | `10.259447586228582` (CLARABEL optimal, fresh) |
| level-3 Lasserre `Las_3^+(C7^2)` | K=233 translation-orbit states, 2164 variables | at most `10.006075` fresh (`[9.926769,10.006075]`); recorded at most `10.000025` |
| proposed 325 pair-type LP | not the b2 SDP; 25 signed difference types (or 10 B2 distance types) collapse to Delsarte LP | `theta^2=11.006915699` (C7^2), `5.0` for C5^2 |
| B2 type counts 325/14,878 | ordered 3-/4-point configuration counts | no PSD block, no attached SDP value |

Thus CH-05 statement 2 is false: the 325 pair-type/14,878 triple-type object is not the W1-GEOM 3-point SDP and does not reproduce b2. `beta3` has no explicit objective, variables, constraints or PSD block in the record; the only concrete level-3 object is `Las_3^+`, whose n=2 value differs from b2. The asymptotic equality `beta3=L3` is therefore unformulated/unproved. The exact counts remain useful for configuration enumeration but do not establish a new rate. C5 calibration passes; G27/W32.3/G0/A38-3 are N/A for this finite calibration.

### 2.6 W2 independent verification report (`W2_VERIFY.md`, task-28)

**Verdict: 6/6 requested W1 target groups PASS on every quoted number; no numerical or sign discrepancy found; no admission decision.** This is verification of selected Wave-1 claims, not of the new Wave-2 author results.

| target group | result |
|---|---|
| G2 candidate `m` | **PASS**: `m=143104/1534511`; off-support slack `51358/7672555`; `C_ii=1391407/1534511`; tangent min pivot `1651237276/5361238125`; K2 gap 1.35e-4. |
| W1-TCS exact rational constants and Polya coefficient | **PASS**: degree-8 coefficient `-445050014976/1534511<0`; triangle counts 100 -> 25/3, 196 -> 49/3; Polya-cone scope caveat (not general Handelman). |
| F3 parity orbit counts | **PASS**: 181/2397/5061 and 9,199,810 / 2,079,209,134 / 9,276,400,710; sum 7,639; W1-REP-01's not-reproduced flag wrong; red-team resolution confirmed. |
| W1-IT n=2/n=3 audit rows and entropy slopes | **PASS** (one wording caveat: n=3 c_j^2 counts are share-normalized; absolute thresholds give 51,32 not 58,48). |
| WILD 28-code MMI witness | **PASS**: 28 independent points; MMI `-0.14926048144110515`; exact integer N<D certificate. |
| W1-GEOM count rows | **PASS**: n=2,3,4 counts 41/8/119, 317/17/1261, 2321/31/9514; Z7 scan 28 violations, min ratio 7/6. |

**Action list from W2_VERIFY (bookkeeping).** V1 confirm F3 correction; V2 restrict W1-TCS-01 headline to the Polya cone (not general Handelman); V3 say W1-IT c_j^2 counts are share-normalized; V4 min tangent pivot is basis/ordering-specific; V5 W1-GEOM-03's LP status-3 and 33-code defect numbers still lack inline reproducible script and remain unreproduced from the memo. None changes the corridor.

### 2.7 CH-02 independent verification report (`W2_CH02_VERIFY.md`, task-30)

**Verdict: FAIL — the exact certificate does not establish `A_{3/5} in Gamma3`.** Artifact integrity PASS (SHA-256/size/keys); stored-system exact arithmetic PASS; PSD blocks PASS; orbit enumeration and target formula PASS; exact upper bound at p* PASS. Fatal defect: orbit-summed map versus per-monomial target (`row 0`: `B_0[0,0]=a_0/49` vs `P(e_0)=a_0`; all 7,639 rows off by s_r). The implication `Gamma3 => COP_49` has no sign/index error. Repair requires row-normalized map (`D_s^{-1} A_map x + c = a`, equivalently `A_map x + D_s c = D_s a`); the old x fails corrected equations on all 7,639 rows. See §2.2 for post-repair status.

---

## 3. WHAT SURVIVED, WHAT DIED, AND EXACT STATUS LEDGER

### 3.1 Survived / strengthened
- **Truth anchor and certified corridor**: unchanged, historical baseline.
- **W1 independent rechecks (W2_VERIFY)**: G2 candidate `m`; TCS exact rationals; F3 six counts; W1-IT n2/n3 audit rows; WILD 28-code MMI; W1-GEOM counts.
- **CH-01 exact partial F-branch**: exact seed leaf and H1/H2 at s=3/5; 262,415 face orbits; all 20 singleton face conditions certified at s=3/5; the F-branch is live but incomplete.
- **CH-02 structural exactness**: H-multiplicity vector and block sizes; F3 parity arithmetic; corrected diagnosis shows exactly which map row scaling must be used.
- **CH-04 soundness kill**: `g_lambda` impossible for all `lambda>0`; W32.3 complement-product family is a mandatory soundness gate for future circular ansatz.
- **CH-05 exact finite counts**: B_n/Aut configuration counts remain valid exact computations (not SDP dimensions).
- **F6 chain core**: `C1>=0`, `Theta_n>=0`, `Phi_n>=0` (LC), SP, the proved P3 implication, and the corrected pressure curvature identity remain live/open.
- **Other W1 live leaves not touched by W2**: K2/G2 face and rational-tree machinery; TCS Pólya no-go; GEOM b_n route; NUM/HN and D_pc leaves; OPALG theta-body; TENSOR border-subrank; others in WAVE1_INTEGRATION §6.3.

### 3.2 Died / retracted / refuted
- **CH-03 TDD (`C1>=E_q[a]/n` for all n>=2, all s in [u1,3/5], every global minimiser)**: REFUTED at s=u1 by the n=2 and n=3 global-minimizer counterexamples. The factor-n pressure-concavity implication is also refuted/corrected.
- **CH-04 candidate g_lambda**: killed for every lambda>0. CH-04 alternative (2) is empty; CEL has no surviving candidate ansatz.
- **CH-05 `beta3=L3` and its proposed 325/14,878 n=2 calibration**: finite calibration REFUTED; beta3 unformulated. The configuration-count interpretation of 325/14,878 is established, not an SDP block.
- **CH-02 exact rational certificate W2-CH02-4 and its consequence `A_{3/5} in Gamma3 subset COP_49` / global optimality at s=3/5**: RETRACTED after independent audit. Old W2-CH02-3 numerical feasibility is superseded.
- **No other W2 card produced an all-n bound or a new spectral point.**

### 3.3 Master status ledger (author-level unless marked)

| item | exact status after W2 | evidence note |
|---|---|---|
| certified corridor / truth anchor | unchanged historical baseline | no W2 result modifies it |
| CH-01 hybrid finite-cover statement | **OPEN; not well-posed as stated** | I predicate undefined; no full cover |
| CH-01 exact seed leaf + H1/H2 at s=3/5 | **author-exact; INT replay; pending independent grader** | `m`, slack, pivot exact values reproduced |
| CH-01 face symmetry reduction 262,415 orbits | **author-exact; pending grader** | Burnside; stabilizer order 4 |
| CH-01 all 20 singleton face conditions at s=3/5 | **author-exact; pending grader** | 12 rational conic-product + 8 rational Farkas |
| CH-01 conic-product census k=2,3,4 / larger samples | **NUMERICAL** | CLARABEL; incomplete at larger faces |
| CH-02 W2-CH02-1 H multiplicity / block sizes | **author-PROVED exact; pending grader; unaffected** | 5,170 irreps; sums exact |
| CH-02 W2-CH02-2 F3 arithmetic | **exact; independently confirmed (W2_VERIFY)** | six parity counts |
| CH-02 W2-CH02-3 old sparse feasibility | **SUPERSEDED / not valid; corrected rerun boundary** | same mis-scaled system |
| CH-02 W2-CH02-4 exact certificate | **RETRACTED** | orbit-summed map vs per-monomial target |
| CH-02 sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | no exact point, no dual witness |
| CH-02 consequence `A_{3/5} in COP_49`, global m2(3/5) | **RETRACTED; not proved** | exact upper bound at p* remains valid |
| CH-03 TDD | **REFUTED** (author; INT numeric replay of n=2) | endpoint face counterexample; margin -0.080463283182 |
| CH-03 pressure concavity implication | **REFUTED / corrected** | `g''=E-Phi`; `g''<=0` iff `Phi>=E` |
| `C1>=0`, LC/`Phi>=0`, SP, corrected window concavity `Phi>=E` | **OPEN** | unchanged conjectures; TDD was a dead strengthening |
| CH-04 kill theorem W2-CH04-K | **author-PROVED; pending independent grader** | exact algebraic D<0 proof + W32.3 p=7 |
| CH-04 `g_lambda` ansatz | **REFUTED for all lambda>0** | violates complement product and soundness on C7 box C7bar |
| CEL | **OPEN** (conditional fork only) | full `R_circ` monotonicity not proved |
| CH-05 B_n exact orbit counts | **author-exact; pending grader** | 25/172, 325/14878, 2925/862924, 20475/37752925 |
| CH-05 `beta3=L3` / 325/14,878 calibration | **REFUTED / unformulated** | b2 41-state SDP vs Las3 233-state value |
| F6 conditional chain G2 ∧ C1_alln ∧ SP => Theta<theta | **CONDITIONAL; all three premise groups still open** | TDD removed; no all-n proof |
| overall corridor | **unchanged** | no corridor movement claimed |

---

## 4. UPDATED FRONTIER SLATE FOR WAVE 3

Ranking rule unchanged: (i) an explicit route to a strict corridor move or a decisive separation; (ii) number and sharpness of open nodes; (iii) concrete next finite computation with acceptance/kill test; (iv) calibration and prior-art status. Wave 2 did not create a new all-n upper bound, so F6 remains the only complete conditional architecture; G2 and Gamma3 are finite gates, not corridor movers by themselves.

| Priority | Frontier | Wave-2 delta and current status | Wave-3 objective |
|---|---|---|---|
| **1** | **F6 — all-n response–Dirichlet C1 / Phi / SP** | Still TOP; only named complete chain. W2 does NOT refute C1/LC/SP; it kills TDD and corrects pressure concavity. Open: `C1>=0` all n in window; SP entropy floor; corrected window concavity `Phi>=E` (not E/n). G2 needed for exact n=2 C1 certificate. | Prove `C1(n,s)>=0` all n and SP; run n=3/n=4 tests; test corrected curvature `Phi>=E`; no restricted TDD resurrection without new proof/kill. |
| **2** | **F2 — G2 global optimality at n=2** | OPEN; CH-01 gives exact partial F leaves and 262,415-orbit reduction; I/N branches unbuilt; CH-02 Gamma3 attempt unresolved after retraction. | Complete or refute G2 on `[u1,3/5]`: repair normalised CH-02 SDP; extend CH-01 F-certificate class and rationalise k=2–4; formalise I; build N tree. Finite side gate only. |
| **3** | **F3 — Gamma3 restricted symmetry / level-3 finite cone** | Exact H-block reduction and F3 arithmetic survive; sparse subcone membership at s=3/5 UNRESOLVED; exact certificate RETRACTED; full parity-3 blocks never solved. All-n ML-Gamma3 still missing. | Resolve corrected sparse SDP exactly (point or dual); fall back to full H-invariant Gamma3; only after finite success seek all-n dual sequence. No all-n bound currently. |
| **4** | **F1 — Family 379 Escape B/C** | CH-04 kills the only explicit Escape-C ansatz `g_lambda` for all lambda>0. CEL and Escape-B catalyst CA remain open; no live spectral candidate. W1 conditional closure premise unchanged. | Any new circular ansatz must first pass the W32.3 odd-cycle complement-product family (at least p=7) and finite soundness; do not revive g_lambda. Otherwise F1 remains conditionally suspended. |
| **5** | **F4 — free probability / spin glass / cavity** | TDD removed; correct target is window concavity `Phi>=E`; theta-body L1, OPALG-01 n=4 test, pinning/statistical diagnostics remain as W1. | Corrected window concavity tests; theta-body n=4 SDP; no new all-n result in W2. |
| **6** | **F5 — number theory / exact algebraic structure** | Untouched by W2; W1 open leaves remain (HN admissibility P6; D_pc n=3; char-7 modules; Polya no-go; proof-complexity barriers). | Carry forward and only promote if an exact leaf gives an all-n strict bound. |
| **7** | **F7 — Branch-A / aperiodic construction** | No Wave-2 progress. | No active construction; keep dormant unless a genuine periodic-to-aperiodic step is proposed. |
| **8** | **F8 — theta-rank / Conj L_infinity** | No Wave-2 progress; W1 story and theta-face arithmetic kill remain. | L-CONIC-3 construction / calibration if seeded; not top priority. |
| **9** | **F9 — strictly sub-partition-rank invariants** | No Wave-2 progress; W1 border-subrank Phi_Q and BS remain. | Construct P3-fitting tensor with Qtilde<theta or close BS. |

**Frontier bottom line.** F6 retains rank 1 because it is the only fully written conditional chain to `Theta<theta`; after W2 its open goals are **C1_alln + SP**, plus G2 only for the recorded exact n=2 certificate. F2/F3 are live finite gates but cannot move the corridor alone. F1's only concrete spectral ansatz is dead; restarting it requires a genuinely new sound candidate.

---

## 5. PROOF OBLIGATIONS AND DEPENDENCY MAP

### 5.1 F6 dependency picture (after W2)

```
G2 (finite n=2 gate: W_2^⊗2 - m_2(s) J in COP_49, s in [u1,3/5])
   |   [still OPEN: CH-01 partial; old CH-02 certificate retracted]
   +--> exact C1(2,s) certificate on recorded branch becomes unconditional

C1_alln: C1(n,s;p) >= 0 for all n, s in window, every KKT minimiser
   +--> Theta_n >= 0  -->  Phi_n >= 0 (LC)

SP: exists s0 in (u1,3/5), c>0, forall n: Delta_n(s0) >= c
   |
W1-LOGIC-02: G2 AND C1_alln AND SP  ==>  Theta(C7) < vartheta(C7)

Corrected window concavity (separate strengthening): g_n''=E-Phi <=0 iff Phi >= E
   (TDD gave only Phi>=C1; TDD is REFUTED; all-s concavity already refuted)
```

### 5.2 Numbered proof obligations

| ID | obligation (precise) | current status / blocking fact |
|---|---|---|
| **O-G2** | Prove `A_s = W_s^{⊗2} - m_cand(s) J_49 in COP_49` for `s in [u1,3/5]` (recorded S21/S20 branches), with exact rational/document certificate. | OPEN. Only exact local leaf at s=3/5; CH-01 face branch partial; CH-02 finite Gamma3 certificate retracted. G2 alone does not move corridor. |
| **O-CH01-F** | Prove L-CONIC-1: for all nonempty `I subset S20`, `x_T^T Q_I x_T >=0` on `R_I`. Existing exact coverage: only the 5 singleton orbits (20 faces) at s=3/5. | OPEN. SDP census certifies k=2–4 numerically but fails at larger faces; need stronger certificate class or full covering. |
| **O-CH01-I/N** | Define a genuine type-I cone (`E_s` rank<=r etc.), test r<=6; define type-N rational boxes and build global exact tree covering K_s for both branches and all `s in [u1,3/5]`. | UNFORMULATED / NOT RUN. Natural PSD reading of I is vacuous; N only local s=3/5 leaf. |
| **O-CH02-REPAIR** | Solve corrected sparse Gamma3 system `D_s^{-1} A_map x + c = a` at s=3/5; produce exact rational PSD/slack certificate or exact dual infeasibility witness. | UNRESOLVED. Corrected SCS boundary only; no exact point; no dual witness. Then optionally include parity-3 blocks (full Gamma3). |
| **O-C1** | Prove `C1(n,s;p) = 2 V_h + E - Var_q(r) >= 0` (equiv `Theta_n + E_q[(h(X)-h(Y))^2]>=0`) for all n and window s, every KKT minimiser. | OPEN. W1 has n=2/n=3 numeric checks; W2 kills TDD strengthening only. |
| **O-SP** | Prove entropy floor: exists `s0 in (u1,3/5), c>0` with `Delta_n(s0)>=c` for all n. Need explicit nonlinear SDPI/entropy-power inequality G. | OPEN. No G written; first slacks F_s(Lambda)-Delta .268, .307. |
| **O-PHI** | Optionally prove corrected window concavity `Phi_n >= E_q[a]` (equiv `g_n''<=0`) on `s in (u1,3/5]` at every KKT minimiser. | OPEN; stronger than LC; all-s extension refuted. TDD does not imply it. |
| **O-GEOM-L3** | Prove L-GEOM-1 / compute `b4` (2321 indices, 31 vertex orbits, 9514 pair orbits); decide whether `L3 := lim b_n^(1/n) < vartheta`. | OPEN. W2 CH-05 calibrates b2/b3 but does not refute W1-GEOM-01; n=4 SDP unrun. |
| **O-GAMMA3-ALLN** | ML-Gamma3: all-n Gamma3 dual sequence/rate `<vartheta` (not just finite n=2). | OPEN; no construction. W2 only attempted finite n=2 sparse cone and failed certification. |
| **O-TYPE-LIMIT** | If `beta3` is retained, define an explicit n-uniform SDP and prove ML-TL; n=2 specialisation must reproduce b2 (41 states/73 vars/blocks 5,20,8,5,3, value 10.259447586) not Las3 ~10. | UNFORMULATED; CH-05 calibration refuted. Do not cite beta3=L3 until redefined and matched. |
| **O-ESCAPEC** | Either prove CEL or a new circular spectral candidate that is sound on all circular graphs; any candidate must satisfy W32.3 odd-cycle complement product (all odd p>=5) and finite C7^2 gate. | OPEN; g_lambda killed. CEL conditional fork only. |
| **O-ESCAPEB** | Complete crossing-wire catalyst CA; conditional closure premise S34 T2.1/T2.2(1). | OPEN conditionally; untouched by W2. |
| **O-LEGACY** | Remaining W1 obligations: P6 (HN), C5/C6 (D_pc), BS/Phi_Q, L1 theta-body, L-CONIC-3, CA, ML-M2-alln, D_n convexity, etc. | OPEN; see WAVE1_INTEGRATION §6.3. No W2 change except W1-TCS Polya scope and pressure correction. |
| **O-VERIFY** | Independent grading of W2 author claims (CH-01 exact partial, CH-03 counterexample, CH-04 kill proof, CH-05 counts/refutation); apply W2_VERIFY V1–V5 wording corrections; record CH-02 retraction in ledger without silent erase. | PENDING. No W2 claim admitted; INT did local numeric replays only. |

---

## 6. PROPOSED NEXT COMPUTATIONS FOR WAVE 3

These are proposed assignments for the lead/PMO; no task is created by this memo. Acceptance and kill criteria are explicit; costs are solver/CPU estimates, not arbitrary limits.

| ID | next computation | acceptance / kill criterion | depends on / suggested lead |
|---|---|---|---|
| **W3-01** | **CH-02 corrected sparse Gamma3 SDP at s=3/5.** Build exact row-normalised map (`D_s^{-1} A_map`), slack columns scaled by orbit size, RHS `D_s a`; solve feasibility/interior with sparse SDP; rationalise or extract exact boundary point. | PASS if exact rational (B_lambda PSD, c>=0, all 7,639 corrected equalities exact); FAIL/kill sparse subcone if exact dual witness `L` with dual cones nonnegative and `L(P_A)<0`. Boundary numeric alone stays UNRESOLVED. | CH-02 exact map + H blocks; owner w2-ch02/W3-conic + independent verifier; SCS ~113 s on 32-core for corrected prototype; exact peel/PSD checks follow. |
| **W3-02** | **Full H-invariant Gamma3 (include parity-3 blocks) at s=3/5.** Use the 5,170-irrep block list; solve the full finite SDP if W3-01 fails/unresolved; search feasible exact point or dual witness. | PASS if exact rational certificate for `A_{3/5}` in Gamma3; FAIL if dual witness shows no H-invariant SOS Gram; report solver status otherwise. | W3-01/H-table; W3-conic + W3-rep + verifier; larger block SDP, use sparse/matrix-free methods. |
| **W3-03** | **CH-01 F-branch exact extension.** Rationalise the CLARABEL k=2–4 SDP certificates; attack the failing active face `card(I)=10` and sampled k>=8 faces with a stronger certificate class (SOS level >=2 / non-conic argument); also test face condition values for counterexamples. | PASS adds exact rational F leaves; full 262,415-orbit cover proves L-CONIC-1 and G2. KILL G2 if any certified face point gives `x_T^T Q_I x_T < -1e-9` (or any x in simplex below `m_cand`). Failure of certificate class is not a G2 kill. | CH-01 face data; W3-conic + W3-geometry; SDP worker on solver host plus exact verification. |
| **W3-04** | **CH-01 I-branch formalisation and rank-r scan.** Write explicit definition of admissible indefinite `E_s` (support/sign constraints) and cone for `C_s=S_s+E_s`; run r=1..6. | Live if optimum reaches `m_cand-1e-8`; kill I branch if all r<=6 stay at <= `K2*+1e-7=0.093122281`. If undefined, record definition obstruction only. | CH-01; W3-conic/W3-spec + verifier; CPU/SDP. |
| **W3-05** | **CH-01 N-branch exact rational tree over s in [u1,3/5].** Extend s=3/5 leaf to rational boxes, include S21/S20 branch switch and support-drop boundaries; certify interval LDL and KKT inequalities through full cell. | PASS = complete rational covering tree proves G2 for all-s; KILL = any feasible x/s with value below m_cand. Ensure leaf predicates fixed in advance. | O-G2; W3-TCS/W3-conic; exact rational arithmetic; tree size open. |
| **W3-06** | **All-n C1 / corrected concavity tests at n=3,n=4.** Compute the n=4 branch if available, evaluate `C1`, `C_m`, `Phi_n-E` and `C1-E/n` (as diagnostic only); 300-start-like counterexample search; test 2-replica/Hessian block against C1 on n=2; compute n=3 branch corrected `g''` on window. | Any KKT point with `C1<0` kills C1; no such point is expected; report margins. PASS diagnostics support but do not prove all-n. Also compute 343-state Lambda_3 theta-body n=3 33-code if seeded. | O-C1; W3-IT lead + W3-spec + W3-stat + verifier; small CPU/SDP. |
| **W3-07** | **SP / nonlinear SDPI inequality.** Write explicit entropy-power/matrix inequality G with `F_s(G(x))<=x-eps`; calibrate at recorded `F_s(Lambda)-Delta` values .268 (n=2), .307 (n=3); test against KKT points. | PASS gives SP candidate; KILL if no admissible G or a KKT point violates SP. No all-n inequality has been written yet. | O-SP; W3-IT + W3-stat + verifier; symbolic + small SDP. |
| **W3-08** | **W1-GEOM-01 b4 three-point SDP.** Build B4 blocks (2321 indices; 31 vertex orbits; 9514 pair orbits), compute b4 and root; update rho_4. | If certified L3<theta at some order -> corridor move; if b4 continues toward theta, route may be theta-tight; no arbitrary cap. | O-GEOM-L3; W3-geom + verifier + solver host; SDP large. |
| **W3-09** | **Type-limit re-foundation (optional).** Write an explicit n-uniform type SDP only if it passes the mandatory calibration: n=2 specialisation must give actual b2 (41 states/73 vars/5 blocks/10.259447586), not Las3 (~10). Prove ML-TL/projective consistency. | PASS only with explicit object + exact n=2 calibration to b2; otherwise retire beta3 label. | O-TYPE-LIMIT; W3-rep + W3-comb; exact counts + SDP. |
| **W3-10** | **Escape-C soundness-first candidate search (new ansatz only).** State any candidate circular spectral functional first; test all W32.3 complement products `g(p/2)g(p/((p-1)/2))>=p` (odd p>=5), finite C7^2, single-generator grid; only then attempt CEL. | Kill candidate immediately on any complement-product or soundness violation; do not re-test killed `g_lambda`. CEL proof needed for any surviving candidate. | CH-04 kill theorem; W3-tensor/W3-game; small exact/numeric. |
| **W3-11** | **Carry-forward W1 leaves (selective).** NUM-01 P6 rational HN n=2 M=11; NUM-03 exact D_pc(7,3); OPALG-01 theta-body n=4 SDP; TENSOR-03 BS/Phi_Q; COMB exact certificates; remaining LOGIC/SPEC proof objects. | Use each W1 card's original kill/acceptance condition. No W2 result weakens these open leaves; none is promoted by being listed. | W1 owners/verification lead; see WAVE1_INTEGRATION §7. |
| **W3-12** | **Verification/ledger intake.** Independent grader for W2-CH01 exact partial results, W2-CH03 counterexample, W2-CH04 kill proof, W2-CH05 counts/refutation; apply W2_VERIFY V1–V5; record CH-02 retraction as an erratum, not a silent deletion. | PASS if independent replays reproduce reported results. No corridor/admission change is implied by bookkeeping alone. | VER + CRO + RTL + PMO; no compute. |

**Recommended emphasis.** Work W3-01/W3-03/W3-05 (G2 finite gate) in parallel with W3-06/W3-07 (all-n C1+SP), because F6 needs both gates; keep W3-08 as the main non-F6 all-n rate check and W3-10 only as a soundness-gated restart of Escape C. Do not spend Wave-3 compute on the killed TDD statement, the killed `g_lambda`, or the invalid old CH-02 certificate; do not cite `A_{3/5} in Gamma3` as established.

---

## 7. UNRESOLVED DISAGREEMENTS, CORRECTIONS, AND BOOKKEEPING

1. **CH-02 erratum governs.** The bottom-line and §4 claims in early parts of `W2-CH02.md` are superseded by its erratum and §13; `W2_CH02_VERIFY.md` is the independent FAIL verdict. Any ledger/CRO intake must record the retraction explicitly and not preserve the old PROVED line.
2. **WAVE1_CHIMERAS/WAVE1_INTEGRATION factor-n error.** W2-CH03 and W1 red-team R2 require changing the displayed window-concavity equivalence from `Phi_n>=E_q[a]/n` to `Phi_n>=E_q[a]` (and `g_n''=E-Phi_n`). The old line in WAVE1_CHIMERAS.md:181 and WAVE1_INTEGRATION.md:227 is stale.
3. **W1-REP-01 F3 provenance.** W2 CH-02 §5 and W2_VERIFY both confirm the red-team resolution: the six parity counts are correct. W1-REP-01's not-reproduced flag is wrong; the 20-block Wedderburn table stands.
4. **CH-05 changes the meaning of the W1-REP-03 type counts.** 25/172 etc are exact configuration counts; they are not PSD dimensions. `beta3` requires a new formal definition; no proof of `beta3=L3` exists.
5. **CH-03 archive-bookkeeping flag.** The phase-4/m1-lc n=5 product row has a discrepancy (`Kuu=0.131821979`, direct `C1=0.732071866` vs printed `Kuu=0.17127`, `C1=0.65314`); signs unchanged, CRO should correct the table.
6. **W2_VERIFY minor wording corrections.** W1-TCS-01 scope is Polya cone, not general Handelman; W1-IT n=3 c_j^2 counts are share-normalized; tangent LDL pivot is basis/ordering dependent; W1-GEOM-03 LP/design-defect numbers still lack an inline script (V5).
7. **No CRO admission / no crossref graph records / no commit.** All Wave-2 memos label themselves draft. This integration neither creates a graph record nor resolves any admission gate. No corridor claim is made.

---

## 8. DELIVERY NOTE

This is the task-29 (`w2-integrate`, tree-bba8c42c2ad1a828) Wave-2 integration memorandum. It has read all Wave-2 reports and verifies nothing beyond the local replays recorded in §1.1 and the independent reports quoted. It writes only this file, and does not commit. The shared-task description still names an older path (`WAVE2/W2-INTEGRATE.md`); the assignment message directs this file at `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2_INTEGRATION.md`, which is the file written.
