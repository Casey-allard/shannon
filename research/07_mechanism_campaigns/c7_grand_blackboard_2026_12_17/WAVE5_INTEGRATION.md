# WAVE 5 INTEGRATION — C7 GRAND BLACKBOARD v2

**Timeline:** tree-bba8c42c2ad1a828 · task w5-integrate  
**Shared task:** task-52 (revision 2; owner w5-integrator)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5_INTEGRATION.md` only. No commit. No other file modified by this task.  
**Inputs read:** all eight Wave-5 reports actually present in `WAVE5/` — `W5_SOSBATCH.md`, `W5_K6.md`, `W5_C1.md`, `W5_SP.md`, `W5_GAMMA3.md`, `W5_B4.md`, `W5_G2IN.md`, `W5_LAMBDA.md` — plus `WAVE4_INTEGRATION.md` in full. `WAVE4_VERIFY.md` was also read for its now-existing verdict and coverage audit; `W4_FCOVER.md` was checked only for sample/coverage semantics.

**Input-count correction.** task-52 says "six WAVE5 reports", but `WAVE5/` contains eight completed reports for tasks 44–51 (W5-02 through W5-09), and the shared board shows all eight completed. This memo integrates all eight rather than silently dropping two. The eight reports are the complete Wave-5 report set at write time.

**Truth anchor (unchanged, calibration only):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and `Theta(C7) = vartheta(C7)` remain open. **No Wave-5 result moves the corridor; this memo makes no corridor claim.**

**Status conventions.** `author-exact` / `session-exact` — exact arithmetic in the reporting seat, not an external grader; `NUMERICAL` — floating-point solver or local-KKT evidence; `WAVE4 VERIFIED` — independently replayed in `WAVE4_VERIFY.md` on its stated scope; `OPEN`, `UNRESOLVED`, `NOT CERTIFIED`, `REFUTED`. No status is promoted by this integration. `WAVE5_VERIFY.md` / task-53 was absent and in progress at write time; every new Wave-5 exact result is therefore still pending independent grading.

---

## 0. BOTTOM LINE

1. **No Wave-5 report moves the corridor or proves an all-n bound.** W5 proves new finite-face certificates, a finite-`b4` interval, endpoint/branch facts, and several negative diagnostics; the false routes and the remaining premises are stated below. Wave-4 verification is now in hand: `WAVE4_VERIFY.md` PASSes the W4 B replay, B4 upper bound, SOS-3 certificates, FCOVER counts/spot-checks, and merged coverage arithmetic on its stated scope. Wave-5 independent verification is still pending.
2. **Authoritative merged exact F coverage after Wave 5: 14,580 / 262,415 orbits = 58,155 / 1,048,575 faces = 5.55608483% of orbits / 5.54609828% of faces; open 247,835 orbits / 990,420 faces.** Arithmetic: W4 merged `5,419 / 21,611` + W5-K6 exact `9,127 / 36,408` = `14,546 / 58,019` + W5-SOSBATCH `33 k=5 orbits / 132 faces` + `1 k=15 orbit / 4 faces` = **`14,580 / 58,155`**. **Do not add W5-SOSBATCH's standalone `5,453 / 21,747` total to W5-K6's `14,546 / 58,019`:** both start from W4's `5,419 / 21,611`, so doing that double-counts the W4 block. Add only the SOSBATCH deltas `34 orbits / 136 faces`. The entire k=5 stratum is now exact: `3,876 / 3,876` orbits = `15,504 / 15,504` faces. The exact k=6 set is `9,127 / 9,720` orbits (93.899%) = `36,408 / 38,760` faces (93.932%).
3. **F2 residual and new closures.** W5-SOSBATCH accounts for all 59 W4-FCOVER SOS-3 batch tasks: 56 numeric positives, 3 numeric negatives, after re-solving all 8 CLARABEL primal errors in the dual SOS form (`optimal`); 46 exact rational SOS-3 leaves (all 33 k=5 plus 13 of 23 positive sample leaves), 10 positive sample leaves pending, 3 sample negatives open. It closes the last W2-failing k=15 face `I_neg` by an exact rational certificate in the stronger sound class **SOS-3 + 5,415 valid cuts** (`nu = 2230546/3000000000`, `D=3e9`, numerical optimum `+7.435159732636378e-4`, sha256 prefix `cd78df49246027f2`). This adds `1 orbit / 4 faces`; it is not pure SOS-3 or full SOS-4. W5-K6 leaves 592 k=6 CP failures (`2,348` faces) plus one zero-margin rationalisation borderline (index 7043, 4 faces) outside the exact set; only one SOS-3 probe on the 592 failures was run (`idx 2918`, `+2.199167e-4`, `optimal_inaccurate`, NOT exact), with 591 unrun.
4. **F6 — C1 remains OPEN, with a new exact local rational point at B and no C1<0.** B/N85 replay PASS numerically. At `s=3/5`, B has an exact rational KKT point on its 85-state support: `m = 17689443200 / 622021837253 = 0.028438620865982602...`, all 85 weights positive, all 258 off-support slacks strictly positive, and exact rational `C1 = 0.38442662214211776... > 0` (full fraction in §3.3 / `W5_C1.md:84`); this is session-exact and local only. B continues from `.60` to `u1` through 457 KKT rows, support `85 -> 125`, with `C1` in `[0.3844266, 0.5671611]` and no negative; at `u1` it is a degenerate rank-125 PSD endpoint (same value as grid `p3`, different support). Twelve new seed scans (`3,600` starts) give `3,593` KKT supports, none B, min `m = .0285466400222279 > B`, and new min `C1 = .122521960112 > 0`; with W4's 0/2,400 starts at `.60`, B is still only a lowest-of-record local branch, **not global**. The W4 "25 distinct weights" is corrected to **22 exact values** (printing artifact). Structural C1 attempts fail; the non-KKT coupling with `C1=-3/4` shows `C1>=0` is KKT/global-specific. `C1>=0` remains OPEN.
5. **F6 — SP/ED: ED on `Argmin` remains OPEN and unrefuted, while the all-KKT strengthening of `ED(.60,.10)` is FALSE.** At `s=.60`: B `Delta=.158914260377`, `q_x=.707605392181`, `L2=.115289565448`; N85 `Delta=.166505903985`, `q_x=.691345009002`, `L2=.123038763460`; neither changes the `.60` or `.56` branch-record floors. The W4 scan record L67 (n=3, support 67, strict local KKT, `m=.0284877196342684`, not global because B is lower) has `q_x=.749156024475 > e^{-.30}=.740818220682`; its square `L67⊗L67` (n=6, strict local KKT) has `q_x=.561234749006 > e^{-.60}=.548811636094`. These **falsify "all KKT points satisfy ED(.60,.10)"**, not ED as defined on global minimizers (`Argmin`). The W4 wording that a KKT point falsifies the candidate is corrected. Branch-record `Delta/L2` floors are not all-KKT floors: over the 4,809 W4 n=3 scan records the minima are `Delta=.128528875`, `L2=.096269336` at L67. The general-`n` identity is `eta = s p^T B p / m` with `B=(W-I)/s`, not W4's n=1 `A(C7)` formula. No point with `Delta<=0` was found; SP stays OPEN.
6. **F3 — corrected sparse Gamma3 remains UNRESOLVED / NOT CERTIFIED; no certificate, no dual witness, no KILL; full H Gamma3 not built.** New exact structural corrections: the normalized dual support has **2,501** squarefree rows (`mu>1e-9`), not W4's 2,410; adding them gives **5,079 peeled rows, 0 remaining, 89,812 free columns**. W4's 115-scalar face conditions are necessary but not sufficient after rounding; exactification must enforce the full linear face `B W=0`, with **6,040 independent scalar equations** (`6,125` raw rows). Numerical near-compatibility of the approximate SCS face (`a.mu ~ -1.734e-9`) explains the ill-conditioning. LSQR, eigen/slack local repair, and dual repair obtain no certificate/witness; full H incl. 104 parity-3 irreps (58,287 extra scalar params) remains unbuilt.
7. **O-GEOM-L3 — first author-exact rational two-sided interval for `b4`, finite-`n` only.** W5-B4 supplies the exact rational lower endpoint `L = 1494110567923441/12500000000000 = 119.52884543387528` by an exactly linearly feasible rational primal point (`z = nzmix/614400000000000000`) with all 19 exact blocks strictly positive definite via FLINT `fflu` (positive pivots, P=I); the upper endpoint remains `U = 61202798242797358407/512000000000000000 = 119.536715317963590638...`, independently verified in `WAVE4_VERIFY.md` §2. Thus `L <= b4 <= U`, width `4029380653215047/512000000000000000 = 0.007869884088310639...`, and `b4^(1/4) in [3.3064973664536637, 3.3065517907820694]`. The lower endpoint is pending W5 independent grading. `b5` was not built. No all-n `L3` inference and no corridor claim.
8. **G2 — Type-N gives an exact recorded-branch validity tree, not a global G2 proof.** The 162-leaf rational tree covers the whole window `[u1,3/5]` for the recorded S21/S20 branch (32 S21 boxes + 128 S20 boxes + endpoint leaf + switch leaf), with exact Sturm positivity/zero counts and exact cubic/degree-34 boundary certificates; replays print `VERIFY TREE PASS`. It certifies weights/slacks signs, strict local KKT, and the unique support drop at `s*` for the recorded branch; it does not partition the full KKT cell or simplex and does not prove `A_s in COP_49`. Type-I remains a definition obstruction: r=1 of the chosen literal copositive-correction interpretation equals `K2*` vacuously; r=2..6 were not run and no live/kill claim is made. G2 stays OPEN.
9. **F4/Lambda3 — the n=3 single-block test is exactly tautological, not an FI-4 kill or support.** For any independent-set code C and uniform `q`, `x=1_C in TH(G)`, hence `Lambda3(q)=H(q)=log|C|` exactly; `Lambda3(u33)=log 33 = 3.4965075614664802` (SCS agrees to 4e-9). The KKT candidate bracket values (`p33` `3.42721626`, `p73` `3.39846878`, `p85/B` `3.44920002`, `p83/N85` `3.41545877`) are theta-body diagnostics, not code laws and not FI-4 violations. FI-4 remains OPEN; its genuinely new test is n=4 triples at `alpha=1/3`.
10. **Wave-5 verification is pending.** `WAVE4_VERIFY.md` now exists and PASSes the W4 scope; do not repeat the stale W4 integration statement that W4 verification was absent. `WAVE5_VERIFY.md` / task-53 is in progress; this integration is only arithmetic/bookkeeping and promotes nothing. No commit, no ledger/crossref/admission.

---

## 1. EVIDENCE STATE AND LOCAL INTEGRATION CHECKS

### 1.1 Evidence layers

| layer | source | what it establishes | status at write time |
|---|---|---|---|
| Wave-4 independent verification | `WAVE4_VERIFY.md` (task-43) | B at `.60` replay, exact B4 upper bound, all 11 W4 SOS-3 certificates, FCOVER counts/sample/spot checks, merged arithmetic | **PASS on declared W4 scope** |
| W5-SOSBATCH | task-44; `W5_SOSBATCH.md` | W4 59-task intake; 46 exact SOS-3 leaves; k15 exact cut-certificate; sample accounting | author/session-exact, W5 grader pending |
| W5-K6 | task-45; `W5_K6.md` | full 9,720-rep census; 9,127 exact leaves; 592 CP failures; 1 borderline; 1 SOS-3 probe | exact leaves author-exact; census/probe NUMERICAL; grader pending |
| W5-C1 | task-46; `W5_C1.md` | B/N85 replay; exact rational local B at s=3/5; continuation; scans; structure/negative structural tests | exact rational session-exact; rest NUMERICAL |
| W5-SP | task-47; `W5_SP.md` | B/N85 diagonal stats; products; ED/SP audits; all-KKT ED counterexample | identities exact; all values NUMERICAL |
| W5-GAMMA3 | task-48; `W5_GAMMA3.md` | exact active/face corrections; numerical continuation/dual repair failures | structural counts author-exact; rest NUMERICAL; unresolved |
| W5-B4 | task-49; `W5_B4.md` | exact rational B4 primal lower bound; two-sided finite interval | author-exact, W5 grader pending; W4 upper VERIFIED |
| W5-G2IN | task-50; `W5_G2IN.md` | Type-I obstruction; 162-leaf exact Type-N branch-validity tree | session-exact, W5 grader pending; not G2 |
| W5-LAMBDA | task-51; `W5_LAMBDA.md` | 343-state Lambda3 SDP, calibrations, tautology, candidate diagnostics | NUMERICAL only; no certification |
| W5 independent verification | task-53; `WAVE5_VERIFY.md` | replay of W5-SOSBATCH k15/leaves, K6 counts, B4 lower, G2IN tree | **PENDING; file absent at write time** |

### 1.2 Integration arithmetic actually replayed locally

Only local Python integer/Fraction arithmetic and report-table parsing were done here; no SDP, no rational certificate, no FLINT/LDL, no branch continuation, and no external grader was rerun.

- Orbit table sum: `5+50+285+1225+3876+9720+19380+31550+41990+46252+41990+31550+19380+9720+3876+1225+285+50+5+1 = 262,415`; `sum_{k=1}^{20} C(20,k) = 1,048,575`.
- W4 baseline: `1,565+11+3,843 = 5,419` orbits and `6,195+44+15,372 = 21,611` faces; matches W4 and W4 verify.
- W5 merge: `5,419+9,127+33+1 = 14,580`; `21,611+36,408+33*4+4 = 58,155`; `14,580/262,415 = 5.55608483%`, `58,155/1,048,575 = 5.54609828%`; open `247,835` orbits / `990,420` faces.
- W5-K6 Appendix A parsed in full: **592** unique rows, all `t_CP <= 0`, `10` size-2 + `582` size-4 = `2,348` faces; parsed min `-0.0083261785` and max `-6.25103e-6` agree with the report's endpoint values. From the reported totals (`9,128` CP-positive orbits = `36,412` faces, including the size-4 borderline), the exact `9,127`-orbit set decomposes as `50` size-2 + `9,077` size-4 = `36,408` faces. This resolves the apparent `9,127*4 != 36,408` without an error.
- W5-SOSBATCH tables: 33 unique k=5 leaf rows and 13 exact sample rows (k7:1, k8:3, k9:3, k10:3, k11:3), total 46; plus one k15 certificate; the report's 10 positive pending sample names and 3 negative sample faces are accounted separately.
- B4 interval arithmetic: `L`, `U`, exact width, and fourth-root endpoints reproduce the quoted decimals; `L` denominator 12,500,000,000,000 and `U` denominator 512,000,000,000,000,000 are as stated. G2IN box sums reproduce `111/200 + 32*(17/64000) = 1127/2000` and `1409/2500 +128*(91/320000) = 3/5`; `32+128+2 = 162` leaves.
- **Not replayed here:** exact Q/C or rational SPD checks, SOS-3 runs, CP census rows, Gamma3 systems, Lambda SDPs, or any wick artifact. Those remain author-plus-session/pending-grader evidence.

---

## 2. MERGED EXACT COVERAGE — AUTHORITATIVE WAVE-5 ARITHMETIC

### 2.1 The merge table

| set | orbits exact | faces exact | % orbits | % faces |
|---|---:|---:|---:|---:|
| W3 exact `k<=4` baseline | 1,565 | 6,195 | 0.59638% | 0.59080% |
| W4-SOS3 11 rational SOS-3 leaves | 11 | 44 | 0.00419% | 0.00420% |
| W4-FCOVER k=5 exact CP leaves | 3,843 | 15,372 | 1.46447% | 1.46599% |
| **W4 merged baseline** | **5,419** | **21,611** | **2.06505%** | **2.06099%** |
| + W5-K6 exact k=6 CP leaves | 9,127 | 36,408 | 3.47808% | 3.47214% |
| **after W5-K6** | **14,546** | **58,019** | **5.54313%** | **5.53313%** |
| + W5-SOSBATCH exact 33 k=5 leaves | 33 | 132 | | |
| + W5-SOSBATCH exact k=15 `I_neg` leaf | 1 | 4 | | |
| **AUTHORITATIVE WAVE-5 MERGED TOTAL** | **14,580** | **58,155** | **5.55608483%** | **5.54609828%** |
| open after W5 | 247,835 | 990,420 | 94.44392% | 94.45390% |

Final accounting by certificate block is even simpler and serves as an independent cross-sum:

| disjoint exact block | orbits | faces |
|---|---:|---:|
| `k<=4` (W2/W3) | 1,565 | 6,195 |
| `k=5` (W4-CP 3,843 + W5-SOS3 33 = all 3,876) | 3,876 | 15,504 |
| `k=6` (W5 exact CP leaves) | 9,127 | 36,408 |
| `k in {8,10,12,15}` (W4-SOS3 11 + W5 k15 `I_neg` 1) | 12 | 48 |
| **total** | **14,580** | **58,155** |

The W4-SOS3 and W5-SOSBATCH extra blocks all have orbit size 4 in the reports (`33*4+4=136` faces added by SOSBATCH; `11*4=44` W4-SOS3 faces already in the baseline). The k=6 `50` size-2 orbits are why its face block is `36,408`, not `9,127*4`; see §2.2.

### 2.2 W5-K6 orbit-size and residual audit

| k=6 class | orbits | size-2 orbits | size-4 orbits | faces | status |
|---|---:|---:|---:|---:|---|
| CP-positive numerically (`t>0`) | 9,128 | 50 | 9,078 | 36,412 | includes the borderline |
| exact rational CP leaves | **9,127** | **50** | **9,077** | **36,408** | author-exact pending grader |
| borderline idx 7043 `[0,17,20,23,24,36]` | 1 | 0 | 1 | 4 | NUMERICAL CP-positive, unresolved |
| CP failures (`t<=0`) | **592** | **10** | **582** | **2,348** | class failures, no counterexample |
| total | 9,720 | 60 | 9,660 | 38,760 | complete census |

- The borderline has direct CLARABEL `t=6.772668023424848e-8`, cvxpy `t=4.0100322960235504e-8`; no `D in {10^5,...,10^9,10^10,10^12}` yields a positive-pivot exact rational `P` (minimum pivots remain negative). It is excluded from both exact leaves and CP failures.
- Exact k=6 leaves: 9,125 at `D=10^5`, 2 at `D=10^6` (indices 4206, 4252), all 29 rational LDL pivots positive, min pivot `1.4034174062455244e-6` (idx 4206). Status author-exact pending independent grader.
- CP failures are Appendix A of `W5_K6.md`; all have `t<=0`, with 10 size-2 and 582 size-4 orbits (`20+2,328=2,348` faces). The full-k6 ceiling on the W5-SOSBATCH base would be `5,453+9,720 = 15,173` orbits / `21,747+38,760 = 60,507` faces; the K6 report's `15,139 / 60,371` is the older W4-baseline ceiling (`5,419+9,720`), not the post-SOSBATCH number. Neither ceiling is coverage.
- SOS-3 on k6 failures is **not** an exhaustive closure: only idx 2918 `[0,5,7,9,20,22]` was probed, giving `+2.1991672235361671e-4` (`optimal_inaccurate`, 471.6 s), a NUMERICAL SOS-3 value only; remaining 591 and borderline 7043 were not run at report close. It is not in exact coverage.

### 2.3 Why the W5-SOSBATCH total must not be added wholesale

`W5_SOSBATCH.md` §3.5 quotes `5,453 orbits / 21,747 faces` starting from the W4 baseline; `W5_K6.md` quotes `14,546 / 58,019` starting from the same W4 baseline. They are not disjoint snapshots. The union over both new reports is:

```
W4 baseline                                5,419 orbits   21,611 faces
  + W5-K6 exact k6 leaves                   9,127          36,408
  + W5-SOSBATCH 33 k5 exact leaves             33             132
  + W5-SOSBATCH 1 k15 exact leaf                1               4
  = WAVE-5 EXHAUSTIVE EXACT               14,580          58,155
```

The k=5 closure is real: `3,843` W4 CP leaves + `33` W5-SOS-3 leaves = `3,876/3,876` orbits = `15,504/15,504` faces, 100% of that stratum. The k15 `I_neg` leaf is new and disjoint by k from the W4-SOS3 11; both have orbit size 4. Do not quote `14,546`, `5,453`, `5,452`, `5,408`, or `1,576` as the post-Wave-5 total.

### 2.4 What is excluded from exhaustive coverage

- **13 W5 sampled SOS-3 leaves**: these are the non-exhaustive sample leaves (the other 33 SOS-3 exact leaves are k=5 and are included in exhaustive coverage); `13 orbits / 52 faces`, reported separately, not any stratum cover. They are disjoint from the 84 W4 CP-positive sample leaves and from the exhaustive block; W4's 84 sampled CP leaves also remain separate by convention. `W5_SOSBATCH.md:164-166` gives the standalone W4-base sum 5,466/21,799 only as a separate bookkeeping note, not exhaustive coverage. One should not add the W4 sample count again either.
- **10 W5 positive sample leaves pending rationalisation** (`sample_50_k12, sample_64_k14, sample_65_k14, sample_69_k14, sample_70_k14, sample_72_k15, sample_76_k15, sample_78_k15, sample_80_k16, sample_103_k18`): not counted.
- **3 W5 SOS-3-negative sample faces** (`sample_39_k10`, `sample_56_k13`, `sample_77_k15`): SOS-3 class failures only; no exact leaf, no certified negative point; not counted and not a G2 kill.
- **591 unrun k=6 CP-failure faces + borderline 7043**: not counted; only exact rational leaves are counted.
- **k15 one-face exact leaf**: it closes the last W2-failing face and is included as +1 orbit/+4 faces, but it does not exhaust any stratum and does not prove global L-CONIC-1/G2.

---

## 3. WAVE-5 OUTCOMES, REPORT BY REPORT

### 3.1 W5-SOSBATCH — task-44 / W5-02 (`W5_SOSBATCH.md`)

**Status: 46 exact SOS-3 leaves + 1 exact k15 cut-certificate; W4 batch fully classified; 3 sample negatives and 10 positive sample rationalisations open; k=5 stratum complete.**

- Input 59-task W4 batch: **48 numeric-positive, 3 numeric-negative, 8 CLARABEL `SolverError`**, all 8 in k=5. Dual SOS re-solve (`max nu`) gives `optimal` with positive objective for all 8; final 56 positives / 3 negatives.
- Exact rational leaves: **46** = all 33 k=5 (25 numeric + 8 dual-form) + 13 sample-stratum leaves (k7:1, k8:3, k9:3, k10:3, k11:3). Every leaf uses `D=10^9`, exact identity with 0 mismatches over 4,960 monomials, all Gram blocks exact-LDL positive definite, and fresh sympy verifier `RESULT True` (author-level, 46/46). 10 numeric-positive sample leaves were still pending at snapshot (20:42:59 EST).
- Three new SOS-3 negatives are sample faces `sample_39_k10`, `sample_56_k13`, `sample_77_k15` (values `-3.2671e-4`, `-2.7290e-4`, `-1.3638e-4`), with extended search minima `~7e-4` or larger; no point `Q_I < -1e-9`; they remain SOS-3 class failures, not G2 kills.
- k15 face `I_neg = [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` is closed by an exact rational certificate in the **strictly stronger sound class SOS-3 + 5,415 valid cuts** (435 DNN-2 + 4,495 DNN-3 + 470 cubic generator + 15 dense-dense CP cuts). Numerical optimum `+7.435159732636378e-4` (`optimal`); exact `nu = 2230546/3000000000 = .0007435153333333333`; `D=3,000,000,000`; X0 min pivot `7.71163819207141e-9`, 34 localizers min pivot `2.997612601753323e-8`, identity bad 0; sha256[:16] `cd78df49246027f2`. This is one exact leaf (+1 orbit/+4 faces), not pure SOS-3/full SOS-4. Restricted square-only SOS-4 collapsed for n>=4 and was not solved; full SOS-4 was not run. Counterexample search found min SLSQP `.00074869`, no negative point.
- Its standalone W4-base merge is `5,453 / 21,747` (2.07801% / 2.07396%), **not the final post-W5 number**; see §2.3 for the authoritative merge with K6. Exact status: author/session-exact pending W5 verdict.

### 3.2 W5-K6 — task-45 / W5-03 (`W5_K6.md`)

**Status: complete numerical k=6 CP census; 9,127 author-exact rational CP leaves; 592 CP class failures plus 1 unresolved borderline; SOS-3 on failures mostly unrun.**

- All `9,720` k=6 orbit reps (`38,760` faces: 9,660 size-4 + 60 size-2) were LP-feasible, zero vacuous; all CLARABEL statuses `Solved`. CP margins: 9,128 `t>0` (`36,412` faces), 592 `t<=0` (`2,348` faces). min `t=-.008326178515280802` at idx2918; max `t=.405047919738065`; median `.01322847`; min positive `t=6.772668e-8` at idx7043; max nonpositive `-6.2510297e-6` at idx6210.
- Exact rationalisation: **9,127 orbits / 36,408 faces**; 9,125 at `D=10^5`, 2 at `10^6`; all 29 LDL pivots positive, min pivot `1.4034174062455244e-6`. The single failure is idx7043 `[0,17,20,23,24,36]`, essentially zero CP margin, not CP-negative and not exact; left UNRESOLVED. The 592 failures are Appendix A (parsed: 10 size-2, 582 size-4); no certified point below zero exists.
- Full census validation: direct CLARABEL t agrees with W4 cvxpy `test_face` on all 8 W4 k=6 samples to `|dt|<=2.401e-8` (`Appendix B`). `SOS-3` on the k6 CP failures: only idx2918 probe `+2.1991672235361671e-4` (`optimal_inaccurate`), no exact leaf, no negative; 591 tasks plus borderline 7043 remain. This is separate from W5-SOSBATCH's 59 W4 tasks.
- Local merge in the K6 report is `14,546 / 58,019` (5.54313% / 5.53313%) against W4 baseline; SOSBATCH adds 34 orbits /136 faces => final §2 total. K6's report is correct for its snapshot, but not the final union.

### 3.3 W5-C1 — task-46 / W5-04 (`W5_C1.md`)

**Status: B/N85 replay PASS numerically; exact rational local KKT B at s=3/5; B branch continued to u1 with positive C1; no C1<0 found; all-n C1 proof remains OPEN; B global optimality not certified.**

- Replay: B support 85, `m=.028438620865982606`, `C1=.38442662214211765`, on-residual `2.325e-16`, min off-slack `9.100359e-5`; N85 support83, `m=.02854122462041819`, `C1=.3835577125670547`, residual `2.012e-16`, off-slack `1.5248e-5`. Matches W4/W4_VERIFY.
- Exact rational B at `s=3/5`: `m=17689443200/622021837253`, all 85 weights positive, exact on-support residual 0, all 258 off-support slacks >0, exact rational `C1>0` (`0.38442662214211776...`; fraction `575746320062428280234069203332781399634702520952354671 / 1497675464967100994897076162524671648953509478400000000`); all local, session-exact.
- Continuation `.60 -> u1`: 457 rows, all stored rows KKT, support `85 -> 125`, `C1` range `[0.3844266, 0.5671611]`, max `x+y=.8295042` at `.60`; min off-slack `>=4.58e-10` except roundoff at u1; 4 warm-restart events. At `u1`, `W` numerical rank125 PSD, endpoint support125 `m=.0273842934215175` equals grid `p3` m to `1.6e-15` but different support (105); minimizer set is a convex face at u1, no uniqueness. On shared s, m agrees with the W4 down path to `4.4e-10`; supports agree except one warm event at `.5560` (ours 119, W4 122), with max C1 difference `4.84e-4`.
- New global check at `.60`: 12 seeds ×300 starts = 3,600 starts -> 3,593 KKT supports; none B; min new m `.0285466400222279 > B`; new min `C1=.122521960112` (support70, m `.0287742130206`), all `C1>0`. Together with W4 0/2,400 starts at `.60`, B is still only lowest-of-record, not global; min scan C1 lowered from W4 `.1860069` to `.122522` but no negative.
- B structure: **22 exact weight values**, not W4's 25 (multiplicities 24,12,12,12,6,2,2 +15 singles); stabilizer in wreath group trivial; support-set stabilizer trivial; WL seeded by weight classes becomes discrete (85 colours); weight partition not equitable; Hamming-1 support graph 84+1 components; no lumping found.
- Structural C1: non-KKT symmetric coupling gives `C1=-3/4`, so `C1>=0` is not a universal pair-law inequality (KKT/global essential). Conditional-range lower bound positive at B/N85 (`.01851/.01015`) but negative at C33/BLK/new low-C1 (`-.01732/-.12538/-.21135`), so not a proof. Operator `M` PSD at B but negative at N85/C33/new; W4 closed pencil routes stay closed. **C1 OPEN.**

### 3.4 W5-SP — task-47 / W5-05 (`W5_SP.md`)

**Status: SP and ED-as-Argmin remain OPEN; all-KKT strengthening of ED(.60,.10) is REFUTED by strict local-KKT points; B/N85 diagonal stats computed; new product records numerical; no Δ≤0 point found.**

- B at `.60`: `m=.028438620866`, `Delta=.158914260377`, `eta=.292394607819`, `q_x=.707605392181`, `L2=.115289565448`; N85: `m=.028541224620`, `Delta=.166505903985`, `eta=.308654990998`, `q_x=.691345009002`, `L2=.123038763460`. Both track minima of Delta/L2 at `.60`; at `.56` merged B=N85 `Delta=.238241662285`, `q_x=.586594151137`, `L2=.177807364425`; no `.60/.56` branch floor change; at `.58` tracked branches lower W4 grid summary to min Delta `.179084723` (33-code) / L2 `.132104081` (B).
- New lowest-m product KKT records: `p2⊗B` n=5 support1700 `m=.0026521024615696` (beats old `.00266933975469`); `B⊗B` n=6 support7225 `m=.0008087551567591` (beats p2^3 `.000811045654363`). Products are stationary test points, not global certificates. n=5/6 multistarts found no ED-candidate violation among searched points (max q ratio `<.981`); n=4 scan no violation. Only L67 products violate.
- L67 n=3 support67: `m=.0284877196342684`, `H=3.94386879945648`, `Delta=.128528874954498`, `q_x=.749156024474537`, `eta=.250843975525463`, `L2=.0962693355928741`, on-res `8.3e-17`, off-slack `1.46384e-5`, W_SS min eig `.0348876` (strict local). It has lower m than 33-code but higher m than B, so not Argmin; it has q_x > `e^-.3` and L2<.1. Its square n=6 support4489: `m=.000811550169961`, `q_x=.561234749006`, `L2=.096269335593`, strict local KKT, above `e^-.6`. Thus all-KKT ED(.60,.10) FALSE at n=3 and n=6; ED on Argmin OPEN.
- Errata/record correction: W4_SP's wording that a KKT point would falsify the candidate is corrected to the all-KKT strengthening only; W4's branch-record floors `.132092123/.104430322` are tracked-branch floors, not all-KKT floors (scan-wide n3 minima `.128528875/.096269336` at L67). W4_SP's general identity `eta=s p^T A p/m` holds only n=1; correct general is `eta=s p^T B p/m`, `B=(W-I)/s`. Both corrections leave SP OPEN; no `Delta<=0` point found.
- Structural ED proof: no proof; KKT-only route dead by L67; cap `p_x<=m` tight at B (attained at p_100=m), tensorization not submultiplicative (`q_x(C33,3)=.731037 > .5802`), marginal-product fails (ratio 7.26), spectral negative λmin, conditional entropy wrong direction, symmetrization increases m. Any valid proof must use global minimality (competitor/exchange inequality), not local KKT only.

### 3.5 W5-GAMMA3 — task-48 / W5-06 (`W5_GAMMA3.md`)

**Status: UNRESOLVED / NOT CERTIFIED; no exact rational feasible point, no exact dual witness, no KILL; full H Gamma3 not built.**

- Exact structural corrections in the corrected row-normalized sparse system at s=3/5: dual support `mu>1e-9` has **2,501** squarefree rows (not 2,410; all 2,410 with slack <=1e-12 are included, extra 91 have slack to 3.37e-12); active set `[2,578 nonsquarefree; 2,501 squarefree] = 5,079` rows with integer K and singleton peeling removes **5,079 rows, 0 remaining, 89,812 free columns** (extends W4's 4,988 peel). Exact active S-space face has `88,851` variables.
- Exact PSD-face correction: 115 scalar `U^T B U=0` conditions are equivalent to `B U=0` only for a PSD matrix; after rounding full blocks are indefinite. Must enforce full linear face `B_l W_l=0`: raw 6,125 rows, **6,040 independent scalar equations** (`895+770+770+650+2,955`). The W4 115-scalar rounding route is not a valid exactification plan.
- New sparse complement-coordinate model `AS` shape `5,079 x 88,851`, nnz `10,858,380`, built from integer `W=rint(1000 U)`; numerical near-compatibility of approximate SCS dual face `a.mu ~ -1.734e-9`, block mins ~`-1e-11..-3e-13`; if exact faces matched, trace would contradict PSD, so restricted map nearly rank-deficient. Numerical full active+face LSQR stalls/ill-conditions; local eigen/slack search stalls ~`1e-18`; dual witness repair G=`5.14e-6` with 347 negative eigenvalues; no certificate/witness. Dense QR `AS` did not complete and is not evidence; full H (104 parity-3 irreps, 58,287 extra params; total 158,239) not built.

### 3.6 W5-B4 — task-49 / W5-07 (`W5_B4.md`)

**Status: first author-exact rational two-sided interval for b4; lower endpoint pending W5 grader, upper endpoint independently PASS in W4_VERIFY; b5 not built; finite-n only.**

- Exact certified endpoints: `L = 1494110567923441/12500000000000 = 119.52884543387528`; `U = 61202798242797358407/512000000000000000 = 119.536715317963590638...`; `L <= b4 <= U`; width `4029380653215047/512000000000000000 = 0.007869884088310639...`; `b4^(1/4) in [3.3064973664536637, 3.3065517907820694]`.
- Lower certificate: exact rational primal `z_cert = nzmix / 614400000000000000`, from convex mix `(1-1/15000)z_r + (1/15000)z_I`; 505 equality rows exact residual0, 54,437 nonnegative rows exact, all 19 integer PSD blocks strictly positive definite via FLINT `fflu` (`P=I`, positive pivots); objective `1+cvec^T z_cert = L`. sha256 of nzmix bytes `214edc0aae427df4d22a1ec25158f1855b8923f12c7f8480457cb761faa374b6`. Alternative mixes 1/10000,1/12500,1/14000 also exact, showing not knife-edge.
- W4 max-margin erratum: the stored `/tmp/w4b4/aux_t_comp.py` did finish, but optimizes `q^T z + t`, returns `t=-5.3988`, not a pure max-margin point; do not cite it. A corrected pure max-margin run was stopped/unused. This does not affect either endpoint. b5 remains unbuilt; no L3=theta inference; no corridor claim.

### 3.7 W5-G2IN — task-50 / W5-08 (`W5_G2IN.md`)

**Status: Type-I definition obstruction persists (r=1 K2* vacuous; r=2..6 unrun); Type-N exact rational 162-leaf tree certifies the recorded branch over the full window but is NOT a global G2 proof. G2 OPEN.**

- Type-I original predicate undefined (S_s not a 49x49 SDP object; sign-constrained support undefined). Chosen labelled interpretation I-A is literal rank-r copositive correction `W_s⊗2 - m J49 = S + E`, `S∈K2`, `E∈COP_49`, `rank E<=r`. For r=1 rank-1 copositive implies PSD⊂K2, so `m_I(1,s)=K2*(s)` (`.093122280...` at s=.60), a vacuous kill threshold. r=2..6 nonconvex rank-constrained copositive set has no recorded SDP description; not run. No live/kill; natural convex PSD-rank reading is vacuous all r.
- Type-N tree for recorded S21/S20 branch: **162 leaves** = endpoint `[u1,111/200]` (S21), 32 equal rational S21 boxes covering `[111/200,1127/2000]` (width 17/64000), switch `[1127/2000,1409/2500]`, 128 equal rational S20 boxes covering `[1409/2500,3/5]` (width91/320000).
- Bulk certification: exact rational Sturm root counts of 70 S21 / 69 S20 reconstructed polynomial families (D,U,G, leading minors); zero roots and positive midpoint each box => D>0, all u>0, slacks>0, W_SS≻0 (positive tangent Hessian), `m_cand=1/D`. Endpoint leaf uses cubic `u^3-2u^2-u+1` for u1: 42 polys zero roots, 28 S21 slack numerators vanish exactly at u1, positive beyond; at u1 `W_{u1}` is PSD (rank5), hence `W_{u1}^{⊗2}` is PSD and `m=theta^-2` is global. Switch leaf has common monic degree-34 `u48`/`g48` root s*; S21 valid `[u1,s*]`, S20 `[s*,3/5]`, point/value coincide at s*, unique support drop. Replay prints `VERIFY TREE PASS`.
- **Not certified:** no other point in Δ49 has lower value; `W_s⊗2 - m_cand(s)J49 ∈ COP49` not proved; tree covers only recorded branch, not full KKT cell/simplex. No KILL. Session-exact pending W5 grader.

### 3.8 W5-LAMBDA — task-51 / W5-09 (`W5_LAMBDA.md`)

**Status: 343-state Lambda3 theta-body SDP implemented/calibrated; n=3 33-code single-block test exactly tight and vacuous as falsifier; candidate values NUMERICAL diagnostics only; FI-4 remains OPEN.**

- Solves sparse conic dual on `G=C7⊠3` (343 vertices, 4459 edges, 344x344 PSD block, 343 exp cones) with SCS; calibration n=1 CLARABEL `Lambda1=1.1992618875648` vs logtheta1 `1.1992618875801` (diff -1.5e-11), n=2 uniform `Lambda2=2.3985237817932` vs 2logtheta `2.3985237751601` (+6.6e-9), n=3 uniform `3.5977854766078` vs 3logtheta `3.5977856627402` (-1.9e-7 solver floor); n=2 three u33 pair marginals match W1-IT-03 to <=2.1e-9.
- Exact identity: for every independent code C and uniform q, `x=1_C∈TH(G)`; `0≤x_i≤1` gives max `<q,log x>=0`, so `Lambda3(q)=H(q)=log|C|`. u33 gives `log33=3.4965075614664802`, SCS 3.49650755743. Thus n=3 single-block pre-registered test cannot fail; it is **not** a new FI-4 pass, no FI-4 kill.
- Candidate diagnostics (tight SCS brackets): p33 `[3.427216253661,3.427216261920]`; p73 `[3.398468775611,3.398468792592]`; p85/B `[3.449199990774,3.449200015467]`; p83/N85 `[3.415458698799,3.415458771506]`. All below `logtheta(C7^3)=3.597785662740174` and below their `H(q)`, but these are KKT marginals, not uniform independent-set laws; no FI-4 violation. Next genuine test is n=4 triples alpha=1/3 (or the already-passed three-pair cover), not further n=3 single-block runs.

---

## 4. CONFLICTS, CORRECTIONS, SUPERSESSIONS (AUTHORITATIVE RULINGS)

| # | report conflict / stale statement | Wave-5 ruling |
|---|---|---|
| 1 | Task brief says "six WAVE5 reports" | There are **eight** completed reports (tasks 44-51); all eight integrated. |
| 2 | W5-K6 `14,546/58,019` vs W5-SOSBATCH `5,453/21,747` vs W4 `5,419/21,611` | Partials start from W4. Merged exhaustive is **14,580/262,415 orbits, 58,155/1,048,575 faces**. Use SOSBATCH deltas only (`34` orbits / `136` faces); never add standalone totals. See §2. |
| 3 | WAVE4_INTEGRATION says W4 verification pending | `WAVE4_VERIFY.md` now exists and PASSes its declared W4 scope; W5 verification (`WAVE5_VERIFY.md`, task-53) is pending. |
| 4 | W4-B4EXACT had only rigorous upper bound; no certified interval | W5-B4 supplies author-exact lower endpoint `L`; interval is now two-sided, lower pending W5 grader, upper already W4-verified. |
| 5 | W4-B4EXACT max-margin note ambiguity | `aux_t_comp.py` finished but solved `q^Tz+t`, not pure max-margin; returned t<0. Corrected pure run unused. Certificate independent of this. |
| 6 | W4-C1N3 reports "25 distinct weights" for B | Exact rational count is **22** (`24,12,12,12,6,2,2` plus 15 singletons); 25 was a 12-significant-digit printing artifact. |
| 7 | W4-SP says a KKT point would falsify ED(.60,.10) | As defined on `Argmin`, local KKT L67/L67^2 do **not** falsify; the all-KKT strengthening is false. ED-as-Argmin stays OPEN. |
| 8 | W4-SP calls `.132092123/.104430322` record floors; `eta=s p^T A p/m` quoted generally | They are tracked-branch floors, not all-KKT floors (W5 W4-scan floors `.128528875/.096269336`); general identity is `eta=s p^T B p/m`, `B=(W-I)/s`. |
| 9 | W4-GAMMA3 active support 2,410, peel 4,988, and 115 scalar face repair | Normalized dual support **2,501**, peel **5,079**, free columns **89,812**; 115 scalars insufficient, full linear face `B W=0` has **6,040 independent equations** (`6,125` raw rows). No certificate yet. |
| 10 | W4 says k=15 `I_neg` unclosed, and 33 k5 CP failures pending SOS-3 | W5-SOSBATCH closes k15 with exact stronger-cut class; all 33 k5 leaves exact => k5 complete. **New K6 residual** is 592 k6 CP failures +1 borderline, not covered by that batch. |
| 11 | Apparent `9,127*4 != 36,408` in K6 | Not an error: exact k6 leaves include 50 size-2 +9,077 size-4 orbits. `50*2+9,077*4=36,408`; CP failures 10 size-2+582 size-4=2,348; borderline size4. |
| 12 | W5_K6 `15,139/60,371` full-k6 ceiling vs new base | `15,139/60,371` is on W4 base; after SOSBATCH 34 exact leaves the ceiling for all k6 exact would be `15,173/60,507`. Neither is coverage. |
| 13 | W5_K6 one SOS-3 probe might be mistaken for exact leaf | It is `+2.199e-4` NUMERICAL (`optimal_inaccurate`), not exact, not counted; 591 unrun. Only exact rational identity+LDL leaves enter coverage. |
| 14 | W5_LAMBDA n=3 33-code value might be cited as FI-4 pass or kill | It is exact tautology for every code (`Lambda3=H=log|C|`); no evidence beyond prior conditional inequality. Candidate KKT values are diagnostics only; next test n=4 triples. |
| 15 | W5-G2IN tree might be called G2 proof | It certifies only the recorded branch's validity; no global copositivity cover. Type-I original remains undefined; r=1 chosen reading is vacuous. G2 OPEN. |

---

## 5. RANKED SURVIVORS AND MASTER STATUS LEDGER

### 5.1 Ranked live survivors (by leverage toward a strict gap / decisive decision)

| rank | survivor after W5 | evidence / gain | hard limit |
|---:|---|---|---|
| **1** | **F6 conditional architecture (`C1_alln ∧ SP ∧ G2 => Theta<vartheta`)** | Remains the only written complete conditional route to a strict gap. W5 adds exact rational local B, positive C1 along the B continuation, and sharp negative diagnostics that prune false shortcuts. | All three premises remain OPEN; no all-n proof. C1/SP need global minimality; ED all-KKT form is false. |
| **2** | **F2 exact finite coverage + k5/ k15 closures** | Largest exact gain: exhaustive `14,580/262,415` orbits (5.55608%), `58,155/1,048,575` faces (5.54610%); k5 complete (`3,876/3,876`), k6 `9,127/9,720`; k15 `I_neg` exact via SOS-3+5,415 cuts; 46 new exact SOS-3 leaves. | Finite-face coverage only; k6 592 failures+1 borderline remain; no global L-CONIC-1/G2 proof. |
| **3** | **O-GEOM-L3 finite `b4` interval** | First rigorous two-sided rational interval `119.52884543387528 <= b4 <= 119.53671531796359`, root interval `[3.306497366,3.306551791]`; upper independent PASS, lower author-exact pending W5 grader. | Finite-`n` only; b5 unbuilt; no all-n `L3<theta` or `L3=theta` inference. |
| **4** | **G2 Type-N exact recorded-branch-validity tree** | 162 rational leaves cover `[u1,3/5]` for recorded S21/S20 branch, exact Sturm counts, unique switch and endpoint certificates; fresh replay PASS. | Only recorded branch; not partition of full simplex/KKT cell; G2 remains OPEN. Type-I still definition-blocked. |
| **5** | **F3 Gamma3 full-face diagnostics** | Correct exact active support 2,501, 5,079-row peel, 6,040-equation full face, sparse-S-space model and near-compatibility obstruction; rules out W4's flawed 115-scalar exactification. | UNRESOLVED; no certificate or dual witness; full H not built; numerical only beyond counts. |
| **6** | **FI-4 n=3 Lambda3 calibration** | Working 343-state SDP with n=1/2/pair-marginal calibration; proves n=3 single-block test tautological, removing a false lead. | No FI-4 result; candidate values diagnostics; next genuine test n=4 triples `alpha=1/3` is unrun. |

**Not survivors (killed/corrected/obsolete rules).** All-KKT ED(.60,.10) is false; universal-pair-law `C1>=0` is false (`C1=-3/4`); conditional-range and operator-PSD C1 candidate proofs fail; W4 `25 weights` is corrected to 22; W4 115-scalar face repair is insufficient; W4 max-margin completion note is not a valid pure margin certificate; original type-I predicate remains undefined; W5-SOSBATCH's standalone totals and W5-K6's standalone totals are not final exhaustive coverage; W5-K6 one SOS-3 probe is not exact. All prior W2/W3/W4 retractions remain in force (old CH-02 certificate, CH-03 TDD, CH-04 g_lambda, CH-05 beta3, concave-G template, etc.).

### 5.2 Master status ledger after Wave 5

| item | status after W5 | evidence note |
|---|---|---|
| certified corridor / truth anchor | **unchanged historical baseline** | no W5 result modifies it; no corridor claim |
| **exhaustive exact F coverage** | **14,580 / 262,415 orbits; 58,155 / 1,048,575 faces; 5.55608483% / 5.54609828%** | 5,419 W4 + 9,127 k6 +33 k5 +1 k15; open 247,835 / 990,420 |
| k=5 exact status | **COMPLETE: 3,876/3,876 orbits; 15,504 faces** | W4 3,843 + W5-SOS3 33; all exact |
| k=6 exact CP leaves | **author-exact pending grader: 9,127/9,720 orbits; 36,408 faces** | 50 size2 +9,077 size4; D 10^5 (9,125) /10^6 (2); min pivot1.403e-6 |
| k=6 CP census | **NUMERICAL complete: 9,128 t>0 (36,412 faces), 592 t<=0 (2,348 faces), 1 borderline** | all 9,720 Solved, LP-feasible; no vacuous; Appendix A 10 size2+582 size4 |
| k=6 borderline idx7043 | **UNRESOLVED; not counted** | t~4e-8..7e-8; rationalisation fails through D=1e12; size4 |
| k=6 SOS-3 on 592 failures | **NOT COMPLETE** | one probe idx2918 +2.199167e-4 optimal_inaccurate; 591 unrun; borderline separate |
| W4 59-task SOS-3 batch | **fully accounted: 56 pos, 3 neg; 46 exact rational leaves** | 33 k5 exact +13 sample exact; 10 positive sample pending; 3 sample negatives open |
| k=15 `I_neg` face | **EXACT leaf in SOS-3 + 5,415 cuts class** | D=3e9, nu=2230546/3e9, sha `cd78df49246027f2`; +1 orbit/+4 faces; not pure SOS-3/SOS-4 |
| 3 new SOS-3 sample negatives | **class failures; OPEN faces; no kill** | SOS3 -3.267e-4/-2.729e-4/-1.364e-4; search minima >=~7e-4; no certified Q<0 |
| G2 global optimality / L-CONIC-1 | **OPEN** | exact finite branch tree and leaves do not cover all faces or prove global copositivity |
| G2 Type-I branch | **DEFINITION OBSTRUCTION** | r=1 chosen reading =K2* vacuous; r=2..6 not run; original predicate undefined |
| G2 Type-N branch validity | **session-exact pending grader** | 162-leaf rational tree over `[u1,3/5]`, unique S21->S20 switch at s*, endpoint u1; recorded branch only |
| B at s=.60 / N85 replay | **NUMERICAL PASS** | B m .028438620865982606, C1 .38442662214211765; N85 matches W4/W4_VERIFY |
| exact rational B at s=3/5 | **session-exact pending grader; local only** | m=17689443200/622021837253, C1>0 exact, 85 weights >0, 258 slacks >0; not global |
| B continuation `.60 -> u1` | **NUMERICAL; all rows KKT, C1>0** | 457 rows, support85->125, C1 .3844266..0.5671611; u1 degenerate rank125 PSD |
| B global optimality | **NOT CERTIFIED** | 0/3,600 new +0/2,400 W4 starts at .60 hit B; min new m .028546640 >B |
| C1>=0 all-n | **OPEN; no C1<0 found** | W5 new min C1 .122521960112; structural candidates fail; non-KKT C1=-3/4 null |
| SP entropy floor | **OPEN; not refuted** | record Delta .132092123 / L2 .104430322 (33-code branch) unchanged at .60; no Δ<=0 |
| ED on Argmin | **OPEN; not refuted** | only all-KKT strengthening false via L67/L67^2; no global minimizer violation |
| Gamma3 sparse membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | no exact feasible point or exact dual witness; no KILL; full H unbuilt |
| Gamma3 exact structural counts | **author-exact** | 2,501 active squarefree; 5,079-row peel, 89,812 free; 6,040 face equations |
| b4 interval | **two-sided; lower author-exact pending grader; upper W4 VERIFIED** | `L=1494110567923441/12500000000000 <= b4 <= U=61202798242797358407/512000000000000000`; root anchor §0 item 7 |
| b5 / all-n L3 | **b5 NOT BUILT; L3<theta and L3=theta OPEN** | finite-n b4 only; no inference |
| Lambda3 theta-body SDP / FI-4 | **implemented; n3 single-block tautological; FI-4 OPEN** | u33 Lambda=log33 exact; candidate brackets diagnostic; n4 triples alpha=1/3 next |
| W4 verification | **PASS on W4 declared scope** | `WAVE4_VERIFY.md` task43 |
| W5 verification | **PENDING** | `WAVE5_VERIFY.md` task53 absent at write time; no admission |
| overall corridor | **unchanged** | no corridor movement claimed |

---

## 6. UPDATED FRONTIER AND PROPOSED WAVE 6 SLATE

### 6.1 Frontier ranking after W5

| priority | frontier | W5 delta / state | W6 objective |
|---:|---|---|---|
| **1** | **F6 — all-n response–Dirichlet C1 / Phi / SP** | Conditional chain remains only complete route to `Theta<vartheta`; exact local B, B continuation/C1>0, no C1<0; B not global; ED all-KKT false, ED Argmin open; no structural C1/SP proof. | Exploit global minimality/KKT structure for C1 and SP/ED; no reopening closed local routes; certify B globally if used. |
| **2** | **F2 — G2 finite-face exact coverage → global G2** | Exact exhaustive coverage `14,580/262,415` (5.55608%); k5 complete, k6 93.90% exact, k15 face closed, 162-leaf branch tree exact; 592 k6 CP failures +1 borderline remain; global copositivity open. | Close k6 residual (SOS-3/stronger, borderline), then attempt global G2 proof beyond branch validity; do not call finite leaves G2. |
| **3** | **O-GEOM-L3 — b4/b5 three-point finite rate** | b4 now two-sided rational interval (lower pending grader), b5 unbuilt; finite-n only; all-n lifting open. | Tighten/certify b4 optimum via full-face rational PSD or build exact B5; lift only with a genuine all-n argument. |
| **4** | **F3 — corrected Gamma3 / level-3 finite cone** | UNRESOLVED; exact peel/face corrections; no cert/witness; full H unbuilt. | Recast exactification on full 6,040-equation face/exact dual; then exact feasible or dual witness; fallback full H incl. parity-3. |
| **5** | **F4 — free probability / Lambda3 / FI-4** | 343-state Lambda3 implemented/calibrated; n3 single-block tautological; candidates diagnostics; next test unrun. | Run genuine n=4 triples alpha=1/3 FI-4 test; no n3 reruns as falsifier. |
| **6** | **F1 — Family 379 escape B/C** | No W5 progress; g_lambda killed; conditional CEL fork only. | No new candidate without W32.3/calibration and finite C7^2 gate. |
| **7–10** | **F5 number theory, F7 branch-A, F8 theta-rank, F9 sub-partition-rank** | No W5 progress. | Carry forward only with explicit exact mechanism; no revival of killed claims. |

### 6.2 Proposed Wave-6 tasks (for lead/PMO; no task is created here)

Every task below is acceptance-driven; no arbitrary time/compute cap, no narrow target below the hard problem, and no corridor claim. W5 `task-53` independent verification is an existing prerequisite, not a new W6 assignment.

| ID | proposed W6 task | acceptance / kill criterion | dependencies / suggested lead |
|---|---|---|---|
| **W6-01** | **F6 C1 all-n proof via global-minimality structure.** Continue `C1>=0` using KKT/stationarity plus global minimality to bound the Dirichlet term/negative Theta part; test on exact rational B and all branch records. W4 closed pencil routes and W5 failed range/operator/universal candidates stay closed. | PASS = all-n proof of `C1(n,s;p)>=0`; KILL = certified KKT point with `C1<0`; branch improvement alone is numerical record only. | `W5_C1`, `W4_C1N3`; F6 lead |
| **W6-02** | **F6 SP/ED-as-Argmin.** Replace all-KKT attempts; prove ED on global minimizers via an explicit competitor/exchange map or a global-optimality inequality, or prove a different n-uniform entropy floor. Re-bookkeep all floors as Argmin/branch-level, not all-KKT. | PASS = ED proof (=> SP) or independent all-n SP proof; KILL = global/KKT point with `Delta<=0`; L67 is not an ED(Argmin) counterexample. | `W5_SP`, `W5_C1`; F6 lead |
| **W6-03** | **B global certification at s=3/5.** Turn the exact rational local KKT point into a global lower-bound certificate (dual/interval branch-and-bound or equivalent) or find a certified lower-m point. | PASS = certified `m_3(s)>=m_B` at s=3/5 (or certified lower candidate); multistart alone is not acceptance. | `W5_C1`; exact/SDP seat |
| **W6-04** | **G2 global proof beyond recorded-branch validity.** Use the 162-leaf cover as base; seek exact cover of full KKT cell/simplex or an exact copositivity/dual certificate for `A_s∈COP_49` on all s. | PASS = global G2 proof on `[u1,3/5]`; KILL = certified feasible point/s with value below `m_cand`; branch tree alone is not G2. | `W5_G2IN`, `W4_INTEGRATION`; TCS/conic |
| **W6-05** | **Finish k=6 residual.** Run SOS-3 on the 591 remaining k=6 CP failures and the borderline idx7043; rationalise all positive SOS3 leaves exactly (identity + rational LDL); attack SOS3-negative faces with stronger sound classes/SOS4. | PASS = exact rational leaf or certified point `Q_I<0`; a negative relaxation is a class failure, not a G2 kill; only exact leaves add coverage. | `W5_K6`; F2 lead |
| **W6-06** | **Gamma3 exactification on the true full face/dual.** Replace 115-scalar rounding by full `B W=0` face (6,040 independent equations)/exact sparse S-space; seek exact rational feasible point or exact rational dual witness; build/run full H incl. parity-3 as fallback. | PASS = exact rational feasible certificate; KILL = exact rational dual witness L with `L(P_A)<0`; otherwise UNRESOLVED, no KILL. | `W5_GAMMA3`, `W4_GAMMA3`; F3 lead |
| **W6-07** | **Finish W5 SOSBATCH sample tail.** Rationalise the 10 pending numeric-positive sample faces; for the 3 SOS3-negative sample faces, search stronger sound classes/certified negative points. Keep all sample results separate. | PASS = exact rational certs or certified negative point; samples never enter exhaustive coverage; 3 negatives still class failures only. | `W5_SOSBATCH`; F2/SOS lead |
| **W6-08** | **b4 interval tightening / exact optimality or B5 build.** Improve certified rational lower/upper bracket by exact full-face rational PSD points, or construct exact B5 bases and run; maintain finite-n caveat. | PASS = strictly improved certified bracket or exact optimum certificate (or certified B5 bracket if built); no `L3=theta` inference from finite n. | `W5_B4`, `W4_B4EXACT`; geometry/SDP |
| **W6-09** | **FI-4 genuine n=4 triples test.** Implement W1-IT-03's next unrun `n=4` triple-cover `alpha=1/3` Lambda test on genuine independent-code marginals; do not rerun n=3 single-block tautology. | KILL only a genuine code-law/cover with RHS `< log|C|`; KKT-candidate diagnostics cannot kill FI-4; report outcome without corridor claim. | `W5_LAMBDA`, `W1_IT`; F4/IT seat |

**Wave-6 ordering suggestion.** W6-01/W6-02 attack the two all-n F6 premises; W6-04 attacks the finite G2 premise; W6-03 makes the numerical B record certifiable; W6-05/W6-07 finish the high-yield exact F2 tail; W6-06 and W6-08 are the corrected finite-cone/rate continuations; W6-09 opens the only genuinely new FI-4 test identified.

---

## 7. DELIVERY NOTE

This is the task-52 (`w5-integrator`, tree-bba8c42c2ad1a828) Wave-5 integration memorandum. It read all eight Wave-5 reports (input brief said six; eight exist), read `WAVE4_INTEGRATION.md` in full and `WAVE4_VERIFY.md` for status/coverage, performed only local arithmetic/table checks (§1.2), and wrote only `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5_INTEGRATION.md`. It commits nothing, modifies nothing else, creates no ledger/crossref/admission, and makes no corridor claim. `WAVE5_VERIFY.md` (task-53) was pending; its verdict must be attached by the lead/verifier when available.

*End of WAVE5_INTEGRATION.md — task-52, tree-bba8c42c2ad1a828. No commit.*
