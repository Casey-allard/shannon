# W3-G2F — CH-01 F-branch exact extension: rational k=2–4 leaves, SOS level-3 attack on the failing active face, counterexample tests

**Seat:** w3-g2f · **shared task:** task-31 · **timeline:** tree-bba8c42c2ad1a828 / task w3-g2f · **wave:** 3 · **date:** 2026-12-17.
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md`); no other file edited; no commit.
**Inputs read:** WAVE2_INTEGRATION.md §6 W3-03 (line 271); W2-CH01.md (§1.2, §3–§5, §9); W1-CONIC-01 (W1_CONIC.md:402–406), W1-TCS-02 (W1_TCS.md:137–138); WAVE1_CHIMERAS.md:92; W2 sampled-face list regenerated exactly with rng seed 777; prior-art search on wick (`SOS degree 3 cone face certificate CH-01`, `Handelman degree 3 copositive conical product`).
**Truth anchor (unchanged):** `3.258840066218353 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta<vartheta` and `Theta=vartheta` remain open.

## 0. Bottom line

1. **ALL |I|=2,3,4 face orbits are now exact rational F leaves (author-verified exact; pending independent grader).** Of the 50, 285, 1225 orbit reps at k=2,3,4, the 47, 284, 1224 nonvacuous reps have a rational conic-product certificate: `c` rounded to denominator `10^5`, exact rational `Q_I,C_I`, and exact rational LDL of `P_I = Q_I − Σ c_ab sym(l_a l_b)` with **all 29 pivots > 0**. The remaining 3+1+1=5 reps have exact rational Farkas certificates showing `R_I={0}`. With the W2 singleton result, every face with 1≤|I|≤4 is closed: **1,565 of the 262,415 orbits = all 6,195 faces of sizes 1–4**. 260,850 orbits remain (k=5–20). No full cover, no G2 proof.
2. **Exact certificate magnitudes.** All rationalisations succeeded at the first denominator D=10^5 (no escalation). Minimum exact LDL pivot per k: k=2 `0.0340951323` (face `[9,18]`), k=3 `0.0132395946` (face `[9,44,45]`), k=4 `0.0020416172` (face `[9,31,44,45]`; exact fraction has a 419-bit numerator and a 428-bit denominator). The SDP margins reproduced W2's census: min/max t = `0.0286864774/0.6074942989` (k=2), `0.0102535874/0.4966259013` (k=3), `0.0016736211/0.4017383161` (k=4).
3. **Stronger-class results on the failing faces.**
   - **DNN+conic-product (add entrywise-nonnegative term N): no gain.** On all 13 seed-999 sampled faces and all 11 W2 failing faces the SDP optimum equals the conic-product optimum (max |Δ| = 4.57e−7 and 2.48e−8 respectively); seed_active remains `−0.00464646`. DNN alone on seed_active is also negative (`−0.3514`).
   - **Handelman degree 3 is infeasible on seed_active.** LP `T(x)Q(x) = Σ_{a≤b≤c} c_abc l_a l_b l_c`, `c≥0`, `T=Σx_j`: 4495 coefficient rows × 10660 triple-product columns, 1,813,370 nnz; HiGHS-IPM proves infeasible (status 8) in 25.1 s; L2 least-squares FISTA stalls at residual max ~1.42. This is a clear obstruction for this class, not a G2 kill.
   - **SOS degree 3 succeeds numerically on seed_active.** The moment relaxation with moments `y_α`, `|α|≤3` (4,960 variables), moment block `M_1(y)≽0` (30×30), all 39 localizing blocks `M_1(l_a y)≽0` (30×30), the `T=1` moment equalities (465) and `y_∅=1` has optimum **+2.4372746568e−4** (CLARABEL, `optimal_inaccurate`, ~85–100 s). A recovered dual SOS certificate has all 40 Gram blocks PSD (min eigenvalue `3.28e−8`) and coefficient identity residual `≤3.97e−7` away from the constant `2.4356e−4`. This is a numerical SOS degree-3 certificate, **not rationalised**. On the 11 W2-failing faces the same moment relaxation is positive on 10/11 (all except the k=15 face `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]`, value −7.8871e−5); see §3.5.
   - **No counterexample found.** Multi-start SLSQP (30 starts), 120 random LP vertices, and 2000 random convex combinations on each of 24 targeted faces all give positive minimum values; see §4.
4. **Status:** L-CONIC-1 remains OPEN; G2 is not proved; no corridor move; no admission; no crossref node; no commit. All exact claims above are author-verified pending independent grader; all SDP values are numerical.

## 1. Exact F-branch setup (unchanged; from W1-CONIC-01, W2-CH01)

At `s=3/5`: `W=I_7+(3/5)A(C_7)`, `W2=W⊗W`, `m=143104/1534511`, `A=W2−m J_49`, `S=S20={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45}`, `T=[49]\S` (29 indices). For nonempty `I⊆S`, `J=S\I`:

`Q_I = (A_{I∪T,I∪T} − A_{I∪T,J} A_JJ^{-1} A_{J,I∪T})_{T,T}`,  `C_I = A_JJ^{-1} A_JT`,
`R_I = {x_T∈R_+^{29}: C_I x_T ≤0}`,  `L_I = [I_29; −C_I]` (rows `l_a`),  `(F_I): x_T^T Q_I x_T ≥0  ∀x_T∈R_I`.

(For I=S, `R_S=R_+^{29}`; this memo only treats 1≤|I|≤4.) Sound **conic-product (CP) certificate**: rational `c_ab≥0` (a≤b) and `P=Q_I−Σ_{a≤b} c_ab sym(l_a l_b^T)` with `P≻0`. For `x∈R_I`, `l_a·x≥0`, so `x^TQ_Ix = x^TPx + Σ c_ab(l_a·x)(l_b·x) ≥ x^TPx >0` unless x=0. **Farkas vacuity certificate**: rational `y≥0` with `C_I^T y ≥ 1` ⇒ for `x∈R_I∩{Σx=1}`, `1=Σx ≤ (C_I^Ty)·x = y^TC_Ix ≤0`, hence `R_I={0}` and (F_I) is vacuous.

## 2. Rationalisation of all k=2–4 CP certificates

### 2.1 Data and exact arithmetic

- Faces are the 50/285/1225 canonical reps of the S20 stabilizer order 4 (same `canon` as W2 §3; Burnside sizes `50,285,1225`).
- Exact rational `Q_I,C_I` were built with `fractions.Fraction` from `W2,m` with no floating decision (entries of Q_I are ~100–120 bits including numerator and denominator; denominators ~40–60 bits).
- For each nonvacuous rep we solved the W2 CP SDP with CLARABEL (`c≥0`, `P≽tI`, `P+Σc sym=Q_I`), kept `t`, rounded `cint=round(10^5·c)` (nonnegative; no negative entries were seen), formed `P=Q_I−Σ (cint/10^5) sym(l_a l_b)` exactly, and ran exact rational symmetric LDL (Fraction arithmetic, no pivoting decisions beyond exact nonzero). `all 29 pivots >0` is the exact certificate.
- The SDP solution alone was never used as a proof; only the rounded `cint` and the exact LDL were.

### 2.2 Coverage table

| k | orbits | CP certified exactly | vacuous exactly (Farkas) | min SDP t | max SDP t | min exact LDL pivot (float; argmin face) |
|---:|---:|---:|---:|---:|---:|---|
| 2 | 50 | 47 | 3 | 0.0286864774 | 0.6074942989 | 0.0340951323 ([9,18]) |
| 3 | 285 | 284 | 1 | 0.0102535874 | 0.4966259013 | 0.0132395946 ([9,44,45]) |
| 4 | 1225 | 1224 | 1 | 0.0016736211 | 0.4017383161 | 0.0020416172 ([9,31,44,45]) |

All nonvacuous faces used denominator `D=10^5`. Every exact LDL succeeded; 0 failures. The worst exact pivot (face `[9,31,44,45]`, D=1e5) is the rational with 419-bit numerator and 428-bit denominator `≈0.002041617174446668`. The three vacuous k=2 reps are `[4,36]`, `[16,17]`, `[16,24]`; the k=3 rep is `[16,17,23]`; the k=4 rep is `[16,17,23,24]`. Exact Farkas margins `min_j (C_I^Ty)_j`: `1.0099981490`, `1.0055897872`, `1.0291571445`, `1.0045849408`, `1.0029008945` (the first was re-solved with RHS 1.01 and rounded at D=1e5; the other four at D=10^4).

### 2.3 What is now covered

Together with W2-CH01 §5.1 (5 singleton orbits: 3 rational CP + 2 rational Farkas), the closed set is 5+50+285+1225 = **1,565 orbits**, i.e. **all 6,195 faces of sizes 1–4** (20+190+1140+4845). It is 0.6% of the 262,415 orbits; 260,850 orbits (k=5–20) are still OPEN. This does not prove L-CONIC-1 or G2 and does not move the corridor.

## 3. Stronger certificate classes on the failing faces

### 3.1 Which faces fail the CP class (reproduction)

Rerunning the W2 census with the same seed 777 gives failures (t≤1e−9): k=8: 2/8; k=10: 2/8; k=12: 5/8; k=15: 2/8; k=18: 0/8 (W2 reported 6/8 at k=12; our borderline face `[0,4,7,16,18,20,23,31,33,36,44,45]` has t=`+1.0e−5`, so the difference is a borderline solver value). The failing reps are:

| k | failing face I | t_CP |
|---:|---|---:|
| 8 | [0,17,18,20,22,27,31,45] | −0.0050674 |
| 8 | [0,5,16,18,22,24,31,44] | −0.0006322 |
| 10 | [0,5,7,16,17,20,22,24,31,40] | −0.0068793 |
| 10 | [0,4,5,9,18,20,22,23,24,31] | −0.0041016 |
| 12 | [0,4,9,16,17,20,22,27,31,33,35,44] | −0.0010160 |
| 12 | [0,4,5,7,16,17,27,31,33,36,44,45] | −0.0000615 |
| 12 | [0,4,16,17,18,20,23,27,31,33,40,44] | −0.0005920 |
| 12 | [0,4,9,16,17,18,22,23,31,35,36,44] | −0.0019334 |
| 12 | [0,4,7,16,17,18,20,22,27,31,33,36] | −0.0051519 |
| 15 | [0,4,5,7,9,17,18,20,22,24,27,33,35,36,44] | −0.0032556 |
| 15 | [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45] | −0.0093383 |
| 10 | seed_active [4,7,9,17,22,31,35,36,40,45] | −0.0046465 |

On an independent seed-999 sample of 13 faces (seed_active + 3 each at k=8,10,12,15), 4 fail: seed_active, k8_3 `[0,4,5,7,9,16,18,36]` t=−0.002359, k10_3 `[4,5,7,18,22,27,33,40,44,45]` t=−0.000471, k15_3 `[0,5,7,9,16,17,22,24,27,31,33,35,40,44,45]` t=−0.003019.

### 3.2 Adding an entrywise-nonnegative term (DNN+CP): no gain

Class: maximize t subject to `Q_I=P+N+Σc_ab sym(l_a l_b)`, `P≽tI`, `N≥0` entrywise, `c≥0`. Since x≥0, `x^TNx≥0`, so this is a sound stronger class. On all 13 seed-999 sampled faces the optimum equals the CP optimum to ≤4.57e−7 (e.g. seed_active `−0.00464646` both; the 8 CP-positive faces stay positive with the same values); on all 11 W2-failing faces it is also unchanged/negative (max |Δ| 2.48e−8). Thus no sampled failure is rescued by the nonnegative part. (DNN alone on seed_active: t=−0.3514; DNN certifies `A_TT` for I=S only, as W2 noted.)

### 3.3 Handelman degree 3: infeasible (clear obstruction)

Domain: on `R_I`, all `l_a(x)≥0`. Seek `c_abc≥0` (a≤b≤c) with
`(Σ_j x_j) Q_I(x) = Σ_{a≤b≤c} c_abc l_a(x) l_b(x) l_c(x)`.
This would imply `Q_I≥0` on `R_I\{0}` (factor `Σx_j>0`). For seed_active (39 generators l, 29 variables): cubic monomial equality system has 4,495 rows, 10,660 triple-product columns, 1,813,370 nonzeros; HiGHS-IPM (scipy linprog) returns **infeasible** (status 8) in 25.1 s. A nonnegative least-squares FISTA run gives `f=0.5||Ac−b||²→160.10`, max residual `≈1.42`, consistent with infeasibility. So no degree-3 Handelman certificate of this form exists for seed_active; not a G2 kill. (Consistent with W1-TCS-01's Pólya/Handelman no-go for G2 at the global level.)

### 3.4 SOS degree 3: succeeds numerically on seed_active

On the affine slice `T(x)=Σx_j=1`, a degree-3 SOS (Putinar) certificate has the form
`Q_I(x) = σ_0(x) + Σ_{a=1}^{39} l_a(x) σ_a(x) + H(x)(T(x)−1)`,
where `σ_0` and all `σ_a` are SOS polynomials of degree ≤2 (squares of affine-linear forms; `v_1=(1,x_1,…,x_29)`, 30 monomials) and H is degree ≤2. Its moment dual uses `y_α` for all monomials `|α|≤3` (4,960 variables), the PSD block `M_1(y)=[y_{α+β}]_{|α|,|β|≤1}` (30×30), the 39 PSD localizing blocks `M_1(l_a y)=[⟨l_a x^{α+β}⟩]_{|α|,|β|≤1}` (30×30), the 465 `T=1` moment equalities `Σ_i y_{β+e_i}=y_β` for |β|≤2, and `y_∅=1`; minimize `⟨Q_I,y⟩`.

Result for seed_active: optimum **`2.4372746568e−4`** (CLARABEL, status `optimal_inaccurate`, 84.8–100.5 s; long solve, so treat as numerical). We extracted the dual variables: `X_0` and 39 localizing Gram matrices `X_a` (all symmetric PSD; minimum eigenvalue `3.2845e−8`; every one of the 40 blocks is nonzero, `tr X0=8.39`, sum `tr Xa=368.16`). With `Pmat=P0^T vec(X0)+Σ Pa^T vec(Xa)` and the 465×4960 equality matrix Aeq, the coefficient identity is
`qobj = Pmat − Aeq^T λ + 2.4356e−4·e_∅ + r`,  `max|r|=3.97e−7` (all nonconstant coefficients; the constant coefficient differs from the moment optimum by 1.6e−7).
Since `Aeq y=0`, `y_∅=1` on feasible moment vectors, this is a dual SOS degree-3 certificate of positivity on the moment cone, up to the numerical residual. The moment relaxation optimum being +2.44e−4>0 is the dual statement: no pseudo-moment in this relaxation attains a negative value. **This is the first stronger class that succeeds on seed_active; it is numerical and not rationalised.**

### 3.5 SOS degree-3 on the other W2 failing faces

Running the same moment SDP on the 11 W2-failing faces (4 CLARABEL workers, 90–355 s per face, all status `optimal_inaccurate`) gives **positive moment-relaxation values on 10 of 11**. The exception is the k=15 face `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` with value `−7.8871e−5`. A negative relaxation value is a failure of this SOS degree-3 certificate class, not a counterexample (a pseudo-moment is not a point). For the 10 positive faces SDP duality gives a numeric SOS degree-3 certificate (duals not extracted individually); for the negative face nothing follows about (F_I).

| failing face I | t_CP | SOS-3 moment optimum |
|---|---:|---:|
| [0,4,5,7,16,17,27,31,33,36,44,45] | -6.148e-5 | 7.4700e-4 |
| [0,5,16,18,22,24,31,44] | -6.322e-4 | 6.9009e-4 |
| [0,4,16,17,18,20,23,27,31,33,40,44] | -5.920e-4 | 6.7051e-4 |
| [0,4,9,16,17,20,22,27,31,33,35,44] | -1.016e-3 | 5.4316e-4 |
| [0,4,9,16,17,18,22,23,31,35,36,44] | -1.933e-3 | 4.6862e-4 |
| [0,4,5,7,9,17,18,20,22,24,27,33,35,36,44] | -3.256e-3 | 3.6175e-4 |
| [0,4,5,9,18,20,22,23,24,31] | -4.102e-3 | 3.0718e-4 |
| [0,17,18,20,22,27,31,45] | -5.067e-3 | 2.8583e-4 |
| [0,4,7,16,17,18,20,22,27,31,33,36] | -5.152e-3 | 2.0680e-4 |
| [0,5,7,16,17,20,22,24,31,40] | -6.879e-3 | 4.6503e-5 |
| [0,4,5,9,17,18,20,22,23,27,35,36,40,44,45] | -9.338e-3 | -7.8871e-5 |

(The seed_active SOS-3 optimum from §3.4 is +2.4373e−4; it is not repeated in this table.)

### 3.6 Face-condition counterexample tests (no counterexample)

See the table in §4. Minimum SLSQP value over all 24 targeted faces: `6.68883e−4` (w2fail_4); minimum random-vertex value `0.0291363`; minimum convex-combination value `0.0117832`. Every targeted face stayed strictly positive in all tests; no counterexample. (The seed_active SLSQP min `0.00162065` improves on the W2 reported `0.0018489`; still >0.)

## 4. Face-condition counterexample tests

For the 24 faces (13 seed-999 faces + 11 W2-failing faces) the tests were:
- SLSQP from 30 starts (LP feasible point + 10 Dirichlet + up to 20 random LP vertices), bounds x≥0, constraints Cx≤0, Σx=1.
- 120 random LP objective vertices (random linear objective over R_I∩Δ); min over evaluated vertices `vmin`.
- 2000 random convex combinations of the sampled vertices, min `combmin`.
All 24 had a positive minimum; no point with `x_T^TQ_Ix_T<0` was found.

| face label | CP t | SLSQP min | vertex min | convex-combo min |
|---|---:|---:|---:|---:|
| seed999_seed_active | -4.646e-3 | 0.001621 | 0.052383 | 0.016362 |
| seed999_k8_1 | 2.056e-2 | 0.003010 | 0.051971 | 0.021663 |
| seed999_k8_2 | 4.624e-3 | 0.001557 | 0.029136 | 0.022727 |
| seed999_k8_3 | -2.359e-3 | 0.001965 | 0.045023 | 0.019111 |
| seed999_k10_1 | 8.835e-3 | 0.001941 | 0.043309 | 0.022399 |
| seed999_k10_2 | 1.982e-2 | 0.002363 | 0.040186 | 0.016155 |
| seed999_k10_3 | -4.710e-4 | 0.001479 | 0.053103 | 0.030242 |
| seed999_k12_1 | 4.914e-2 | 0.004760 | 0.077412 | 0.032508 |
| seed999_k12_2 | 1.646e-2 | 0.001650 | 0.087944 | 0.046995 |
| seed999_k12_3 | 3.516e-2 | 0.003384 | 0.072041 | 0.035083 |
| seed999_k15_1 | 8.213e-3 | 0.001177 | 0.142252 | 0.018308 |
| seed999_k15_2 | 1.842e-2 | 0.001618 | 0.128519 | 0.026304 |
| seed999_k15_3 | -3.019e-3 | 0.001094 | 0.113495 | 0.014906 |
| w2fail_0 | — | 0.001667 | 0.042571 | 0.017885 |
| w2fail_1 | — | 0.001904 | 0.030995 | 0.014846 |
| w2fail_2 | — | 0.000993 | 0.057829 | 0.033564 |
| w2fail_3 | — | 0.001337 | 0.040132 | 0.022821 |
| w2fail_4 | — | 0.000669 | 0.085419 | 0.020887 |
| w2fail_5 | — | 0.001624 | 0.077861 | 0.022070 |
| w2fail_6 | — | 0.001629 | 0.074253 | 0.021901 |
| w2fail_7 | — | 0.001137 | 0.099645 | 0.026397 |
| w2fail_8 | — | 0.001205 | 0.073730 | 0.036518 |
| w2fail_9 | — | 0.001268 | 0.185122 | 0.013917 |
| w2fail_10 | — | 0.000749 | 0.138846 | 0.011783 |

Minimum over all rows: SLSQP `6.68883e−4`, random vertex `0.0291363`, convex combination `0.0117832`. `w2fail_0`–`w2fail_10` are the 11 failing faces of §3.1 in table order; `seed999_*` are the independent seed-999 sample. CP t for `w2fail_*` is in §3.1. No negative value was found.

## 5. Status, calibration, corridor

- **Status:** exact rational k≤4 leaves author-verified pending independent grader; all SOS/CP values NUMERICAL; L-CONIC-1 OPEN; G2 not proved; no admission; no corridor move; no crossref node; no commit. SOS degree-3 is positive on seed_active and on 10/11 W2-failing faces; one W2-failing k=15 face remains negative in the relaxation. Exact rationalisation of SOS-3, SOS-4, and a cover of k≥5 remain unfinished.
- **Calibration:** C5 N/A (C7-specific finite n=2 copositivity gate, not multiplicative); G27 N/A; vacuity PASS (same nonvacuous H1/H2 witnesses; 5/5 vacuous orbits still have exact Farkas); prior PASS (archive_search returns only CH-01/Wave-1/2 sources; nearest is W1-TCS-01 Pólya/Handelman no-go, not a face SOS-3 certificate); W32.3/G0/A38-3 N/A.
- **Corridor unchanged:** `3.258840066218353 ≤ 3.2588407547461085 < Theta(C7) ≤ vartheta(C7)=3.3176672073940954`.
- **What this does not show:** nothing about k≥5 entirely; failure of a certificate class is not a G2 kill; numerical SOS success is not a proof.

## 6. Kill tests for next round

1. Any `x_T∈R_I` with `x_T^TQ_Ix_T<−1e−9` kills G2 (none found).
2. Replay exact rational LDL on any k≤4 rep: a nonpositive pivot or negative c kills that leaf (none).
3. Rationalise an SOS-3 dual Gram matrix exactly (e.g. rational PSD factors + exact identity residual zero) would convert seed_active numeric SOS to an exact leaf; failure to rationalise leaves it numerical.
4. Try SOS level 4 (degree 4) / other stronger classes on the remaining SOS-3 failure `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]`; exact counterexample or exact certificate is decisive.

## 7. Reproduction (wick, CPU only)

All scratch in `/tmp/w3-g2f/` on wick; `/home/callard/shannon/.venv/bin/python` (numpy 2.5.5, scipy 1.18.1, cvxpy 1.9.3, CLARABEL). `CUDA_VISIBLE_DEVICES=`.

- `gen_k.py {2,3,4}` → `certs_k{k}.npz` (reps, status, t, c, feas).
- `ratify.py {2,3,4}` → `ratify_k{k}.npy` (per-rep ok/D/min-pivot). Exact face data and exact LDL in the same script.
- `fark.py` (five vacuous reps; `[4,36]` re-run at RHS 1.01) → exact Farkas margins above.
- `diag.py`, `diag2.py`, `comp.py` → CP/DNN diagnostics, seed-999 samples, DNN+CP comparison.
- `hbuild.py`, `hsolve.py` → Handelman3 matrix (H_mat.npz) and infeasibility/FISTA.
- `sos.py` → seed_active moment SDP (CLARABEL); `sd.py` → extract duals `sos_dual_X0.npy`, `sos_dual_Xa{1..39}.npy`, `sos_dual_lam.npy`; `vd.py`/`vd3.py` → identity residuals.
- `ctr.py` → counterexample search; `sosf.py` → SOS-3 on the 11 W2-failing faces.

## 8. Backlinks (substring-checked locators)

| source | locator | exact content |
|---|---|---|
| W3-03 brief | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2_INTEGRATION.md:271 | `W3-03 ... Rationalise the CLARABEL k=2–4 SDP certificates; attack the failing active face card(I)=10 and sampled k>=8 faces ...` |
| CH-01 statement | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_CHIMERAS.md:92 | `CH-01 candidate, CONDITIONAL ... face-Schur certificate ...` |
| TC-CONIC-1 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_CONIC.md:402,405 | `... Q_I ... R_I = {x_T in R_+^T : A_JJ^{-1} A_JT x_T <= 0} ... A in COP_49 iff x_T^T Q_I x_T >=0 for all nonempty I subseteq S and all x_T in R_I` |
| W2 singleton exact | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH01.md:15,94 | `ALL 20 singleton faces hold ... three singleton orbits (12 faces) ... rational conic-product ... two ... exact rational Farkas` |
| W2 CP census | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH01.md:107 | `... k=8 (2/8 negative, min −.0051), k=10 (2/8), k=12 (6/8), k=15 (2/8), k=18 (0/8) ... seed-2 active face ... t=−0.004646` |
| W1 local leaf | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TCS.md:137–138 | `... exact LDL pivots all >0 ... strict KKT local minimizer ...` |

*End of W3-G2F.md — task-31, tree-bba8c42c2ad1a828. No commit.*