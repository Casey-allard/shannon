# W5_SOSBATCH — SOS-3 batch intake, exact rational leaves, and exact closure of the k=15 negative face

**Seat:** w5-sosbatch · **shared task:** task-44 · **timeline:** tree-bba8c42c2ad1a828 / task w5-sosbatch · **wave:** 5 · **date:** 2026-12-17.
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_SOSBATCH.md`); no other repo file written; no commit.
**Inputs read:** `WAVE4_INTEGRATION.md` (W5-02 at line 303; §2.1–2.2; §7), `WAVE4/W4_FCOVER.md` (full), `WAVE4/W4_SOS3.md` (full), `WAVE4_VERIFY.md` (SOS-3 scope, lines 97–111), `W3_G2F.md` §3.5–4; wick scratch `/tmp/w4-fcover` and `/tmp/w4-sos3`.
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta < vartheta` and `Theta = vartheta` remain open. **No corridor claim.**

**Close-out snapshot.** All counts below are frozen at **2026-12-17 20:42:59 EST** (snapshot file `/tmp/w5-sosbatch/final_aggregate.json` on wick). Work still running after the snapshot is not counted; the pending list is in §3.4.

---

## 0. Bottom line

1. **The 59-task W4-FCOVER SOS-3 batch is fully accounted for.** Original batch: 48 numeric positive, 3 numeric negative, and **8 CLARABEL `SolverError` (NumericalError at iter 1)** — all 8 in the k=5 stratum. The 8 were re-solved with the **dual SOS SDP** (max ν; the primal moment SDP fails numerically); all returned status `optimal` with positive objective. Final classification: **56 positive, 3 negative**. All 8 dual-form values are listed in §2.2; the 3 negatives are in §4.
2. **Exact rational SOS-3 leaves at snapshot: 46** — **all 33 k=5 leaves** (25 numeric positives + 8 dual-form reruns) and **13 of the 23 numeric-positive sample-stratum leaves**. Every one is an exact rational certificate (`Q_I = v^T X0 v + Σ_a l_a v^T X_a v + (1−τ)λ + ν`), D=10^9, exact polynomial identity with **0** mismatches over all 4,960 monomials, every Gram block positive definite by exact rational LDL, ν>0. The independent sympy verifier (`verify_cert.py`, fresh sympy rebuild of `Q_I,C_I`, fresh dict-ring identity) returns **RESULT True for all 46**. Exact certificate fields are tabulated in §3.2–3.3.
3. **The k=5 stratum is now complete.** 3,876/3,876 k=5 orbits are exact leaves. Merged exhaustive coverage: 5,419 → **5,452 orbits / 21,743 faces = 2.07763% / 2.07358%** (base 5,419 from WAVE4_INTEGRATION; +33 orbits / +132 faces). With the exact k=15 leaf below: **5,453 orbits / 21,747 faces = 2.07801% / 2.07396%**, open 256,962 orbits / 1,026,828 faces. The 13 sampled SOS-3 leaves add 13 orbits / 52 faces reported separately (with them 5,466 / 21,799 = 2.08296% / 2.07892%); W4-FCOVER's 84 sampled CP leaves remain separately reported as in W4.
4. **The three new SOS-3 negatives are class failures, not counterexamples.** `sample_39_k10`, `sample_56_k13`, `sample_77_k15` have SOS-3 values −3.2671e−4, −2.7290e−4, −1.3638e−4. Extended counterexample tests (600 LP vertices, 70 SLSQP starts, 5000 convex combinations each) find minima well above 0 (§4). No exact leaf, no certified violating point.
5. **The k=15 negative face is CLOSED by an exact rational certificate** in a strictly stronger sound class: **SOS-3 + 5,415 valid moment cuts** (435 DNN-2 monomial moments, 4,495 DNN-3 cubic monomial moments, 470 cubic generator-product cuts, 15 dense–dense conic-product cuts). Numerical optimum **+7.435159732636378e−4** (status `optimal`, 540 s), versus −7.8871e−5 for SOS-3. Exact rational certificate at **D=3,000,000,000**: ν=2230546/3000000000=0.0007435153333333333; identity bad=0; X0 exact LDL min pivot 7.71163819207141e−9; all 34 localizer blocks PSD min pivot 2.997612601753323e−8; all d_t≥0; sha256[:16]=`cd78df49246027f2`. An independent sympy-path verifier (fresh rebuild of Q,C, fresh exact cut construction, identity/LDL) returns **RESULT True**. This makes the last W2-failing face an exact leaf (+1 orbit / +4 faces).
6. **Status.** The finite-face results above are exact. **L-CONIC-1 and G2 remain OPEN globally**: no exhaustive cover outside those certified leaves; the sample leaves are not a stratum cover. Calibration quartet N/A for finite-face F-certificates; no corridor move; no admission, ledger row or crossref node; **no commit**.

---

## 1. Setup and certificate forms

Notation is exactly W3-G2F §1 / W4-SOS3 §1. At s=3/5: `W=I_7+(3/5)A(C_7)`, `W_2=W⊗W`, `m=143104/1534511`, `A=W_2−m J_49`, `S=S_20={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45}`, `T=[49]\S` (29 coordinates). For nonempty `I⊆S`, `J=S\I`:

    Q_I = (A_{I∪T,I∪T} − A_{I∪T,J} A_JJ^{-1} A_{J,I∪T})_{T,T},   C_I = A_JJ^{-1} A_JT,
    R_I = {x_T ∈ R_+^{29}: C_I x_T <= 0},   L_I=[I_29; −C_I]  (rows l_a, a=1..m=29+|J|).

Write `v(x)=(1,x_1,...,x_29)`, `τ(x)=Σ_i x_i`. The **SOS-3 leaf form** (W4-SOS3 §1) is an exact rational tuple `(X0,(X_a)_{a=1}^m,λ,ν)` with `X0,X_a∈Q^{30×30}` symmetric, `λ` degree≤2 (465 coefficients), `ν>0`, such that

    Q_I(x) = v(x)^T X0 v(x) + Σ_{a=1}^{m} l_a(x) v(x)^T X_a v(x) + (1−τ(x))λ(x) + ν     (identity in all 4,960 monomials |α|≤3),
    X0 ⪰ 0, X_a ⪰ 0 (exact rational LDL, all pivots >0).

On `R_I ∩ {τ=1}` every `l_a≥0`, so `Q_I ≥ ν > 0`; this proves (F_I). For the k=15 stacked certificate we use the same form plus `Σ_t d_t q_t(x)` with `d_t∈Q`, `d_t≥0`, where each `q_t` is one of the 5,415 valid inequalities of §5.2 (also nonnegative on `R_I`); again `Q_I ≥ ν > 0`.

**Orbit sizes.** A direct action of the order-4 S20 stabilizer on all 59 batch faces gives orbit size **4** for every one (59/59). The k=15 face also has orbit size 4 (W4-SOS3 §3). Hence each exact leaf adds 4 faces. All 59 batch faces are LP-feasible (no vacuous case; W4-FCOVER §2).

---

## 2. Intake of the 59 SOS-3 results

Source: wick `/tmp/w4-fcover/sos3_results_all.json` (59 records; the same file whose header-only state was reported at W4 write time) and `/tmp/w4-fcover/sos3_all.log`.

### 2.1 Original classification

| stratum | tasks | SOS-3 > 0 | SOS-3 <= 0 | CLARABEL SolverError |
|---|---:|---:|---:|---:|
| k=5 CP failures (W4_FCOVER Appendix A) | 33 | 25 | 0 | 8 |
| sample k=6–20 CP failures (W4_FCOVER Appendix B) | 26 | 23 | 3 | 0 |
| **total** | **59** | **48** | **3** | **8** |

The 8 failures are all k=5: `k5_126, k5_792, k5_794, k5_838, k5_841, k5_1273, k5_3544, k5_3286`. Diagnostics: default CLARABEL on the SOS-3 moment SDP ends `Terminated with status = NumericalError` at iter 1; `max_threads=1`, `max_threads=8/16`, presolve-off all reproduce it; larger static regularisation or equilibrate-off did not finish in the test window (no value was taken). The dual formulation is numerically healthy (all 8 status `optimal`).

All 48 numeric-positive batch values are reproduced by the fresh tight re-solve at tol 1e-9 (e.g. `k5_13` 0.0003615314945085244 both times; `k5_795` 0.000535539658872289; `k5_796` 0.0006867086275288287; `sample_21_k8` 0.00048279694557492887). W4-FCOVER's 33 CP t-values and Appendix A/B face lists are unchanged.

### 2.2 The 8 CLARABEL-error faces re-solved in the dual SOS form

The dual SOS SDP is `max_ν ν` subject to `qobj = P0^T X0 + Σ_a P_a^T X_a − Aeq^T λ + ν e_0`, all `X0,X_a⪰0` (CVXPY + CLARABEL, default tolerances, wall time 670–811 s per face on wick; all status `optimal`). By strong duality the optimum equals the SOS-3 moment value.

| tag | face I | dual SOS optimum | status |
|---|---|---:|---|
| k5_126 | [0, 4, 5, 35, 40] | 6.0140100818e-4 | optimal |
| k5_792 | [0, 5, 7, 9, 16] | 7.9437198176e-4 | optimal |
| k5_794 | [0, 5, 7, 9, 18] | 8.5759813646e-4 | optimal |
| k5_838 | [0, 5, 7, 20, 22] | 9.4197990663e-4 | optimal |
| k5_841 | [0, 5, 7, 20, 27] | 9.6288147388e-4 | optimal |
| k5_1273 | [0, 7, 9, 20, 22] | 9.4644088053e-4 | optimal |
| k5_3544 | [4, 18, 20, 22, 27] | 8.5455143411e-4 | optimal |
| k5_3286 | [4, 9, 31, 44, 45] | 8.0377109128e-4 | optimal |

### 2.3 Final accounting at snapshot

- Positives: **56** = 33 k=5 (25 numeric + 8 dual-form) + 23 sample.
- Exact rational leaves: **46** = 33 k=5 + 13 sample (§3). Pending: **10** positive sample leaves (§3.4).
- Negatives: **3** sample faces (§4).

---

## 3. Exact rational SOS-3 leaves

### 3.1 Method

**38 numeric-positive leaves** (25 k=5 + 13 sample; the W4-SOS3 pipeline): fresh CLARABEL moment-SDP solve at `tol_gap_abs=tol_gap_rel=tol_feas=1e-9, max_iter=3000`; saved dual blocks; weighted minimum-norm affine projection onto the identity (`weight 10` on the 465 packed X0 entries) driving the coefficient residual to ~1e-14; rationalisation at D=10^9: round λ and non-pivot localizer entries, solve exactly (Fraction) for the 465 X0 entries and a 4,495-entry triangular pivot set of localizer entries; exact identity check (0 mismatches) and exact rational LDL (all pivots >0).

**8 dual-form leaves (CLARABEL primal errors).** The dual SDP solution has excellent identity residual (~1e-11) but its X0 block has a tiny negative minimum eigenvalue (−1.9e−9 … −6.3e−9); weighted projection alone does not change that eigenvalue. We repaired it inside the affine identity space: for the lowest eigenvector w of X0, build the packed direction e for ww^T, project e onto ker(A) (H=AA^T solve), take a small step α in that direction chosen from {1e−9…1e−6} so that both X0 and all X_a remain positive definite; then the same rationalisation at D=10^9. Example: k5_792 initial ev0=−1.90e−9, eva=6.15e−9 → step α=1e−8 gives ev0=8.10e−9, eva=4.92e−9 → D=10^9 exact LDL min pivots 2.90e−7 / 1.10e−6 (CERTIFIED). All 8 succeeded on the first repaired point (see §3.2 for their hashes and pivots).

**Verification.** Every one of the 46 survived (i) the exact Fraction identity rebuild and exact LDL performed during rationalisation, and (ii) the independent sympy verifier `verify_cert.py`: fresh sympy rebuild of exact Q_I,C_I, fresh dict-based polynomial ring over all 4,960 monomials, symmetry, exact rational LDL → `identity bad 0`, `X0 psd True`, all X_a psd True, `nu>0`, `RESULT True` (46/46). This is an in-session independent replay, not an external grader.

All 46 certificates use **D=10^9**. Min-pivot ranges across the 46: X0 2.619e−7 (k5_126) … 1.690e−4; X_a 6.259e−7 (k5_126) … 1.782e−3. All 38 numeric-positive re-solves reproduced the batch objective values.

### 3.2 The 33 k=5 exact rational leaves (all 3,876/3,876 k=5 orbits now exact)

| tag | k | face I | nu | min LDL pivot X0 | min LDL pivot X_a | sha256[:16] |
|---|---:|---|---:|---:|---:|---|
| k5_13 | 5 | [0, 4, 5, 7, 40] | 0.00034996 | 1.026e-04 | 4.260e-04 | d76f3728000b01ef |
| k5_126 | 5 | [0, 4, 5, 35, 40] | 0.000601381 | 2.619e-07 | 6.259e-07 | ab6b0eaa6ea6b93c |
| k5_792 | 5 | [0, 5, 7, 9, 16] | 0.000794361 | 2.901e-07 | 1.102e-06 | 30f42e9f575f2052 |
| k5_794 | 5 | [0, 5, 7, 9, 18] | 0.000857578 | 8.204e-07 | 3.863e-06 | 0727a7eff66caee5 |
| k5_795 | 5 | [0, 5, 7, 9, 20] | 0.000531761 | 1.180e-05 | 3.196e-04 | 3e23d239ee0eeae2 |
| k5_796 | 5 | [0, 5, 7, 9, 22] | 0.000686 | 2.627e-05 | 1.613e-04 | a50f7e3d0281917f |
| k5_802 | 5 | [0, 5, 7, 9, 40] | 0.00094178 | 8.877e-06 | 6.254e-05 | 3c8f517af5693891 |
| k5_803 | 5 | [0, 5, 7, 9, 44] | 0.000762372 | 2.006e-05 | 1.312e-04 | 722b1519aa01ca60 |
| k5_828 | 5 | [0, 5, 7, 18, 20] | 0.000664476 | 2.091e-05 | 1.294e-04 | a76e24e097730e6d |
| k5_833 | 5 | [0, 5, 7, 18, 31] | 0.000610262 | 1.099e-05 | 9.138e-05 | 2dd1a88364667183 |
| k5_838 | 5 | [0, 5, 7, 20, 22] | 0.00094196 | 5.768e-07 | 2.318e-06 | 65bc85cf5a21d202 |
| k5_841 | 5 | [0, 5, 7, 20, 27] | 0.000962852 | 1.048e-06 | 4.333e-06 | 8a12f5a35ca396b6 |
| k5_842 | 5 | [0, 5, 7, 20, 31] | 0.000643298 | 2.486e-05 | 1.573e-04 | fbbbcd39904d2a92 |
| k5_850 | 5 | [0, 5, 7, 22, 31] | 0.000559322 | 4.706e-05 | 2.267e-04 | 11571d26f8f86a2b |
| k5_852 | 5 | [0, 5, 7, 22, 40] | 0.00064432 | 3.021e-05 | 2.310e-04 | 620afc628fc485b0 |
| k5_853 | 5 | [0, 5, 7, 22, 44] | 0.00111799 | 2.339e-05 | 1.371e-04 | 537b5bf67e3d782b |
| k5_874 | 5 | [0, 5, 7, 31, 40] | 0.000866462 | 2.392e-05 | 1.929e-04 | 659951403735f776 |
| k5_1099 | 5 | [0, 5, 18, 20, 31] | 0.000923806 | 1.811e-05 | 1.728e-04 | e11fb5c8b9177869 |
| k5_1248 | 5 | [0, 7, 9, 16, 44] | 0.000817958 | 3.399e-05 | 2.576e-04 | ab93981d38c2c394 |
| k5_1273 | 5 | [0, 7, 9, 20, 22] | 0.000946411 | 1.644e-06 | 7.913e-06 | 76459d9189c03f62 |
| k5_1290 | 5 | [0, 7, 9, 22, 44] | 0.000721802 | 1.103e-05 | 7.792e-05 | 7c08ee3278c142a2 |
| k5_1322 | 5 | [0, 7, 9, 36, 44] | 0.00110638 | 5.975e-06 | 3.923e-05 | 866cb217d492f393 |
| k5_1326 | 5 | [0, 7, 9, 44, 45] | 0.000796034 | 4.008e-05 | 2.591e-04 | c25c975b2c401b23 |
| k5_2003 | 5 | [0, 9, 31, 44, 45] | 0.000905052 | 2.119e-05 | 1.820e-04 | e2818275ca6a56fc |
| k5_2566 | 5 | [0, 18, 31, 44, 45] | 0.000762758 | 4.993e-05 | 3.966e-04 | 98d43be142f0cbbd |
| k5_3208 | 5 | [4, 9, 18, 44, 45] | 0.000649334 | 2.812e-05 | 1.834e-04 | b229f4db8898a441 |
| k5_3256 | 5 | [4, 9, 22, 44, 45] | 0.000879214 | 1.923e-05 | 1.375e-04 | ecf9517d4f98b0dc |
| k5_3286 | 5 | [4, 9, 31, 44, 45] | 0.000803751 | 6.410e-07 | 3.123e-06 | 6b055bf3ea2d4530 |
| k5_3544 | 5 | [4, 18, 20, 22, 27] | 0.000854531 | 5.985e-07 | 1.865e-06 | 8c474de131a164ac |
| k5_3827 | 5 | [9, 17, 31, 44, 45] | 0.00110013 | 2.496e-06 | 1.530e-05 | 5095e404e0d725f6 |
| k5_3828 | 5 | [9, 18, 20, 22, 27] | 0.000425369 | 2.681e-05 | 3.946e-04 | 37f7a899c15af9ad |
| k5_3836 | 5 | [9, 18, 20, 27, 44] | 0.000162005 | 1.690e-04 | 1.782e-03 | 2761973f7da04a6f |
| k5_3839 | 5 | [9, 18, 20, 44, 45] | 0.000707651 | 4.552e-05 | 3.809e-04 | e503660904d052ff |

### 3.3 The 13 sampled-stratum exact rational leaves (k=7:1, k=8:3, k=9:3, k=10:3, k=11:3)

| tag | k | face I | nu | min LDL pivot X0 | min LDL pivot X_a | sha256[:16] |
|---|---:|---|---:|---:|---:|---|
| sample_8_k7 | 7 | [0, 5, 9, 18, 20, 27, 33] | 0.000437153 | 3.835e-05 | 3.443e-04 | a102ed15f8cdf291 |
| sample_21_k8 | 8 | [5, 7, 9, 18, 22, 23, 31, 35] | 0.000482458 | 6.502e-06 | 6.405e-05 | 9088f8db0a5e5cc9 |
| sample_22_k8 | 8 | [0, 5, 7, 16, 20, 22, 24, 40] | 0.000423818 | 3.577e-06 | 2.315e-05 | 49c247850438fe11 |
| sample_23_k8 | 8 | [0, 5, 16, 20, 27, 31, 35, 44] | 0.000629685 | 7.040e-06 | 4.247e-05 | 63913f0d3e4d30e7 |
| sample_24_k9 | 9 | [5, 20, 22, 23, 27, 33, 35, 40, 44] | 0.00063058 | 1.044e-05 | 9.240e-05 | cc43911fecf253ae |
| sample_26_k9 | 9 | [0, 7, 9, 17, 20, 27, 31, 33, 36] | 0.000665964 | 2.581e-05 | 2.548e-04 | a5e7f3dc76de9743 |
| sample_30_k9 | 9 | [0, 5, 7, 9, 16, 20, 23, 31, 35] | 0.000605724 | 3.310e-06 | 2.287e-05 | ac9faabe71d78a79 |
| sample_32_k10 | 10 | [0, 4, 16, 18, 20, 23, 27, 33, 35, 36] | 0.000138724 | 9.225e-06 | 9.468e-05 | 84becb8f7e1f1c46 |
| sample_33_k10 | 10 | [0, 4, 9, 16, 17, 18, 20, 22, 35, 40] | 0.000443789 | 3.816e-06 | 2.235e-05 | be7ebf0ed4bf763b |
| sample_34_k10 | 10 | [0, 4, 5, 7, 22, 24, 27, 35, 36, 40] | 0.000117145 | 1.030e-05 | 1.078e-04 | b5798e3f2176b257 |
| sample_41_k11 | 11 | [0, 9, 16, 17, 18, 20, 23, 27, 31, 35, 36] | 0.000574597 | 1.253e-05 | 8.441e-05 | 9e9fac8f7be46f26 |
| sample_42_k11 | 11 | [5, 9, 16, 18, 20, 22, 23, 27, 31, 36, 44] | 0.000425029 | 2.511e-06 | 2.919e-05 | 8d076a3c0559d267 |
| sample_45_k11 | 11 | [4, 7, 9, 18, 20, 22, 24, 33, 35, 36, 44] | 0.000203096 | 1.664e-06 | 1.988e-05 | 445937d7d55d0757 |

### 3.4 Pending (not counted; still running at snapshot)

10 numeric-positive sample-stratum leaves were still pending at the 20:42:59 snapshot:

`sample_50_k12, sample_64_k14, sample_65_k14, sample_69_k14, sample_70_k14, sample_72_k15, sample_76_k15, sample_78_k15, sample_80_k16, sample_103_k18`.

(Their numeric SOS-3 values were already positive in the 59-task batch list; they simply had not yet been rationalised at the snapshot. The 3 negative sample faces of §4 are not pending — they are classified negatives.)

### 3.5 Coverage arithmetic at snapshot

| set | orbits | faces | fraction orbits | fraction faces |
|---|---:|---:|---:|---:|
| W4 merged exact (WAVE4_INTEGRATION §2.2, §7.2) | 5,419 | 21,611 | 2.06505% | 2.06099% |
| + 33 k=5 SOS-3 leaves (closes k=5 entirely) | **5,452** | **21,743** | **2.07763%** | **2.07358%** |
| + exact k=15 leaf (§5) | **5,453** | **21,747** | **2.07801%** | **2.07396%** |
| open after 5,453 | 256,962 | 1,026,828 | | |
| separately: 13 sampled SOS-3 leaves (+52 faces) | 13 | 52 | 0.00495% | 0.00496% |

If the 13 sampled SOS-3 leaves are included with the exhaustive block: 5,466 orbits / 21,799 faces = 2.08296% / 2.07892%. Following W4's convention, sampled leaves are reported separately and not added to the exhaustive block; W4-FCOVER's 84 sampled CP leaves remain separately reported. This is a coverage count, **not** a proof of L-CONIC-1 or G2.

---

## 4. The three SOS-3-negative faces from the batch

These are the three numeric negatives in the 59-task batch (all in the stratified sample; W4_FCOVER Appendix B). CP t is from W4_FCOVER Appendix B. The counterexample columns are from this task's extended search (600 random LP-objective vertices, 70 SLSQP starts, 5,000 random convex combinations of vertices; bounds x≥0, Cx≤0, Σx=1), on top of W3's 30-start records.

| tag | k | face I | SOS-3 value | CP t (W4) | SLSQP min | vertex min | convex-combo min |
|---|---:|---|---:|---:|---:|---:|---:|
| sample_39_k10 | 10 | [0, 4, 9, 18, 20, 22, 27, 31, 35, 44] | -3.26711e-4 | -1.29e-2 | 0.000973 | 0.039831 | 0.022979 |
| sample_56_k13 | 13 | [0, 5, 7, 16, 18, 22, 24, 27, 31, 33, 35, 40, 44] | -2.72902e-4 | -1.20e-2 | 0.000723 | 0.085980 | 0.028576 |
| sample_77_k15 | 15 | [0, 5, 7, 9, 17, 18, 20, 22, 23, 27, 31, 33, 35, 36, 44] | -1.36381e-4 | -9.70e-3 | 0.000850 | 0.114545 | 0.017594 |

All three minima are ~7e−4 or larger; **no point with x_T^T Q_I x_T < −1e−9 was found**, so there is no G2 kill. These three faces are **SOS-3 class failures with no certified violating point** (F_I open). We did not run stronger classes on them; they remain open.

---

## 5. The k=15 negative face: attack and exact closure

Face: `I_neg = [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` (k=15, m=34, the last W2-failing face; W4_SOS3 §4).

### 5.1 Class values

| class | value | status | source |
|---|---:|---|---|
| SOS-3 (tight) | −7.887106163134011e−5 | optimal_inaccurate | W4_SOS3 §4.2 |
| SOS-3 + DNN | −7.59560072670587e−5 | optimal | W4_SOS3 §4.2 |
| SOS-3 + CP (595 quadratic cuts) | −7.969850394814147e−5 | optimal_inaccurate | W4_SOS3 §4.2 |
| Handelman-3 (LP) | infeasible | — | W4_SOS3 §4.2 |
| **SOS-3 + DNN + CP** | −7.632145667175026e−5 | optimal | this task (646.7 s) |
| **SOS-3 + 470 cubic dense-generator cuts** | −6.179363162503448e−5 | optimal_inaccurate | this task (277.7 s) |
| **SOS-3 + 5,415 valid cuts (§5.2) + DNN-2 + DNN-3** | **+7.435159732636378e−4** | **optimal** | this task (539.9 s) |

SOS-3+DNN+CP is within solver noise of DNN alone (it is 3.6e−7 lower, not a gain). The 470 cubic generator-product cuts gave a real gain of +1.7e−5 but still negative. The 5,415-cut class is the first positive SOS-3-type relaxation on this face.

### 5.2 The 5,415 valid cuts

All are linear inequalities on the degree-3 moment vector y that hold for every actual x∈R_I (x≥0, l_a(x)≥0):

- **435 DNN-2 cuts**: `y_{x_i x_j} ≥ 0` for all i≤j (all quadratic monomial moments nonnegative);
- **4,495 DNN-3 cuts**: `y_{x_i x_j x_k} ≥ 0` for all i≤j≤k (all cubic monomial moments nonnegative);
- **470 cubic generator cuts**: `⟨l_a l_b l_c, y⟩ ≥ 0` for all triples a≤b≤c having at least two dense (C-row) generators; the other C(34+2,3)=7,140 triples with ≤1 dense index are already entries of the PSD localizing blocks M_1(l_a y) and are implied;
- **15 dense–dense CP cuts**: `⟨l_a l_b, y⟩ ≥ 0` for 29≤a≤b≤33; all other quadratic generator pairs are already entries of the 30×30 blocks.

The stacked moment SDP is the SOS-3 moment SDP plus `Ccut y ≥ 0` for these 5,415 rows (4,960 moment variables, same 35 PSD blocks 30×30, 4,960 equalities). Its dual is `Q_I = v^T X0 v + Σ_a l_a v^T X_a v + (1−τ)λ + ν + Σ_t d_t q_t` with `X⪰0, d≥0`; on R_I all `q_t≥0`, so `ν>0` is an exact proof of (F_I). **This is an exact rational leaf in a strictly stronger sound class, not a pure SOS-3 or pure SOS-4 certificate; the class label is explicit.**

### 5.3 Exact rational certificate for the k=15 face

- Numerical stacked optimum: **+7.435159732636378e−4** (`optimal`, 539.9 s; dual re-solve 524.4 s, dual value 7.435158662e−4); 4,960 moment variables as in SOS-3, 5,415 cuts.
- Rationalisation: the dual SDP is solved and its dual variables extracted (X0, 34 X_a, λ, d, constant ν). The dual residual is 2.72e−8; weighted projection gives 1.17e−14. Min eigenvalues after projection: X0 −1.74e−11, X_a 1.42e−10. Nullspace margin repair (same AA^T projection machinery, now in the 22,156-variable stacked affine space A z = qobj) raises them to ev0=2.28e−10, eva=2.10e−10 with d≥0. Direct rationalisation fails at D=1e9 (localizer block 9, pivot 29: −3.03e−8; X0 passes) and at D=1e10, 1e11 (X0 pivot 28 −6.37e−9 / −5.61e−9; localizers pass). A denominator/strategy scan found **D=3,000,000,000, strategy 'min'** works: identity bad=0, X0 min pivot **7.71163819207141e−9**, all 34 localizer blocks positive with min pivot **2.997612601753323e−8**, all 5,415 d_t ≥0 (d_int nonzero all 5,415), ν=2230546/3000000000=**0.0007435153333333333**.
- Certificate file: wick `/tmp/w5-sosbatch/certs/cert_neg15.json` (~1.3 MB) with fields `D, nu_int, lam_int, d_int, X0_frac, Xa_frac, minpiv_X0, minpiv_Xa, sha256`. **sha256[:16] = cd78df49246027f2** (full: cd78df49246027f2a8cfd8f3cdfbf2faf35ad88d6f378901fea4e277363dd9bb).
- Independent verification: `verify_stack_cert.py` rebuilds exact Q_I,C_I via sympy, constructs the 5,415 cuts from scratch in exact arithmetic, expands the full identity: **identity bad 0, maxdev 0.0**, X0 exact LDL min pivot 7.71163819207141e−9, all X_a exact LDL positive (min 2.997612601753323e−8), d nonnegative, ν>0, symmetric → **RESULT True**.
- Consequence: (F_{I_neg}) is proved exactly; the k=15 face becomes an exact leaf. Adds **1 orbit / 4 faces** to coverage. This is the last of the 11 W2-failing faces (W4_INTEGRATION §2.1) to be closed; **L-CONIC-1 / G2 remain open globally** (no exhaustive cover, sampled strata stay sampled).

### 5.4 Restricted SOS-4 and counterexample search

- **Full SOS-4** was not run (size: 40,920 moments, 35 blocks of 465×465, ≈3.79M symmetric unknowns; W4_SOS3 §4.3).
- **Restricted SOS-4 (square-only quadratic basis)** was analysed but not solved: with `B={1,x_i,x_i^2}` (59 monomials), the quartic SOS terms span only even monomials `x_i^2 x_j^2`; the degree-4 identity forces `τ λ_3 = σ0,4`, i.e. `τ λ_3` supported on those even monomials. A direct rank computation gives kernel dimension 0 for n=4 and n=5 (n=2:2, n=3:1), so the square-only restriction collapses to SOS-3 for n≥4; we did not solve it. The productive route was the exact 5,415-cut certificate above (not SOS-4).
- **Counterexample search on the k=15 face**: 600 random LP vertices, 70 SLSQP starts, 5,000 random convex combinations → min SLSQP **0.00074869**, min vertex 0.13696137, min combo 0.01164880, feasible-point value 0.54212889. No point with Q_I<−1e−9 (none negative). This is consistent with the new exact lower bound: 7.435e−4 < 7.487e−4. (W3's SLSQP min 7.49e−4 is reproduced.)

---

## 6. Status, calibration, corridor

| item | status |
|---|---|
| 56 positive SOS-3 batch tasks | 46 exact rational leaves at snapshot (33 k=5 + 13 sample); 10 positive sample leaves pending |
| 3 SOS-3-negative sample faces | SOS-3 class failures; no exact leaf, no counterexample (min ≥ 7.23e−4) |
| k=15 negative face | **exact rational leaf in SOS-3+5,415 valid cuts class**; numerical +7.43516e−4, D=3e9 cert sha cd78df49246027f2 |
| full k=5 stratum | 3,876/3,876 exact leaves (15,504 faces) |
| merged exhaustive coverage at snapshot | 5,453 orbits / 21,747 faces = 2.07801% / 2.07396% (from 5,419/21,611); see §3.5 |
| sampled SOS-3 leaves | 13 orbits / 52 faces, reported separately |
| L-CONIC-1 / G2 | OPEN; no exhaustive cover; no counterexample |
| corridor | unchanged; no corridor claim |

**Calibration.** C5/G27/W32.3/G0/A38-3 are N/A for finite-face F_I certificates (not a multiplicative functional or all-n bound). Vacuity unchanged: all 59 batch faces were LP-feasible; no vacuous face was added or removed. Prior-art check: W4_SOS3/W3_G2F frame the SOS-3 and k=15 attacks; no other prior source found for the 5,415-cut class (it is a direct strengthening with valid moment inequalities).

**What this does not show.** It does not prove L-CONIC-1 or G2: the exact leaves cover the named faces only (although all k=5 orbits are now exact) and the sample strata are not exhaustive. It does not prove an all-n theorem, does not move the corridor, and does not certify that the three remaining negatives are positive (F_I is still open for them). All exact claims are author-exact plus in-session independent sympy verification, pending an independent grader.

---

## 7. Reproduction (wick, CPU only)

All scratch is under `/tmp/w5-sosbatch/`; interpreter `/home/callard/shannon/.venv/bin/python`; `CUDA_VISIBLE_DEVICES=` (empty), `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` for pool workers; no repository script or data file was added.

- `worker_resolve.py` (8→12 workers, tight tol 1e-9 primal SOS-3 solves) → `duals/dual_<tag>.npz`, `logs/worker_*.log`; `worker_dual.py` → dual SOS SDP for the 8 CLARABEL-error faces (jobs `jobs_err.json`).
- `worker_finish.py` (weighted projection c=10 + `ratify_w5.ratify`, D=1e9) → `certs/cert_<tag>.json`, `certs/summary_<tag>.json`; `repair_cert.py` (nullspace PSD repair for the 8 dual-form leaves + rationalisation).
- `verify_cert.py` (sympy) → `logs/verify_all.log`, `logs/vr_*.log` (46 RESULT True); `verify_cert.py certs/cert_sample_33_k10.json` completes the last one.
- k=15 attack: `neg_both.py` (SOS-3+DNN+CP), `neg_cubic.py` (470 cubic cuts), `neg_stack.py` / `neg_stack_dual.py` (5,415-cut primal and dual with all dual variables), `repair_stack.py` (nullspace margin repair), `ratify_stack.py`, `scan_stack.py` (D/strategy scan), `verify_stack_cert.py`; `ctr_neg.py` (counterexample search on k15 + 3 negatives, `ctr_neg.json`).
- Snapshot: `/tmp/w5-sosbatch/final_aggregate.json` (47 rows: 33 k5 + 13 sample + neg15) and this report's tables generated from it. Certificate files: `/tmp/w5-sosbatch/certs/cert_*.json` (46 k5/sample + `cert_neg15.json`).

---

## 8. Backlinks

| source | locator | content |
|---|---|---|
| W5-02 brief | `WAVE4_INTEGRATION.md:303` | `SOS-3 batch intake + k=15 negative-face attack ... PASS = exact rational SOS-3/SOS-4 leaf ... A negative relaxation is a class failure, not a kill.` |
| W4 merged coverage | `WAVE4_INTEGRATION.md:45,99` | `1,565 + 11 + 3,843 = 5,419`; faces `21,611`; open `256,996` |
| k=15 status before this task | `WAVE4_INTEGRATION.md:78,193,324` | SOS-3 −7.8871e−5; +CP −7.96985e−5; +DNN −7.5956e−5; Handelman-3 infeasible; SOS-4 not run; no counterexample |
| W4-FCOVER batch | `W4_FCOVER.md:64-69,102,140-207` | 59 tasks = 33 k=5 + 26 sample failures; Appendix A/B face lists and CP t |
| W4-SOS3 leaf form and k=15 classes | `W4_SOS3.md:27-33,83-105` | exact rational SOS-3 form; negative-face class table and sizes |
| W3 SOS-3 values and counterexample tests | `W3_G2F.md:96-112,114-153` | 10/11 positive, k=15 −7.8871e−5; 30-start SLSQP min 7.49e−4 |
| W4 verification of SOS-3 certs | `WAVE4_VERIFY.md:97-111` | all 11 W4-SOS3 certs exact PASS; numerical SOS-3/DNN/Handelman scope excluded |

*End of W5_SOSBATCH.md — task-44, w5-sosbatch, tree-bba8c42c2ad1a828. No commit, no corridor claim.*
