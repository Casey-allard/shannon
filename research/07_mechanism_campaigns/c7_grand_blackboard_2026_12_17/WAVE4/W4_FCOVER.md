# W4_FCOVER — extending the exact F-branch beyond k=4: full k=5 CP census and exact rational leaves, SOS-3 failures, k=6–20 stratified sample

**Seat:** w4-fcover · **shared task:** task-37 · **timeline:** tree-bba8c42c2ad1a828 / task w4-fcover · **wave:** 4 · **date:** 2026-12-17.
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_FCOVER.md`); no other repo file written; no commit.
**Inputs read:** `WAVE3/W3_G2F.md` (full); `WAVE3_INTEGRATION.md` `0`, `2.2`, W4-03 row (line 297), `6`; `WAVE3_VERIFY.md` `3.1–3.3` (independent spot-check of k≤4 leaves); `WAVE2/W2-CH01.md` `1.2`, `3`, `5.2` (setup, orbit counts, initial CP census). Prior-art query on wick (`archive_search.py` query `face orbit conic product certificate k=5`) returns only W2-CH01/W3-G2F/W3 integration sources; no other prior for a k=5 exact cover.
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta < vartheta` and `Theta = vartheta` remain open. **No corridor claim.**

## 0. Bottom line

1. **All 3,876 k=5 orbit reps (15,504 faces) were run through the CP SDP.** The stabilizer action is free at k=5 (15,504 = 4 × 3,876). All 3,876 reps are LP-feasible (`R_I != {0}`; no vacuous k=5 orbit). **3,843 reps (99.15%) have SDP margin t > 0 and are exact rational CP leaves; 33 reps (0.85%) fail the CP class (t <= 0).** CLARABEL statuses: 3,875 `optimal`, 1 `optimal_inaccurate`. t range: −0.004163731675 (face [0,5,7,9,20], index 795) to 0.384744527269 ([4,16,17,23,24], index 3312), median 0.021240848184. Exactly 33 reps have t <= 0; three more have 0 < t <= 1e−4; the min t over the 3,843 exact leaves is 2.98707298793e−05.
2. **Exact rationalisation of all 3,843 positive k=5 reps succeeded at the first denominator D=10^5 (no escalation).** Exact Fraction `Q_I,C_I` were rebuilt from `W,m`; `c` was rounded at D=10^5 with no negative entries (minimum `c` entry 0.0 across all 3,876 arrays); exact rational LDL of `P_I = Q_I − Σ c_ab sym(l_a l_b)` has all 29 pivots > 0. Minimum exact pivot **3.692122876991411e−05** (index 1240, face [0,7,9,16,22]); maximum 0.38633413774752806 (index 3312). Exact k=5 coverage: **3,843/3,876 orbits = 15,372/15,504 faces**. With the W2/W3 exact k≤4 set (1,565 orbits / 6,195 faces) this is **5,408/262,415 orbits (21,567/1,048,575 faces) = 2.06086% of orbits / 2.05679% of faces**. The full-k=5 ceiling 5,441 orbits / 21,699 faces (2.07343%) is not reached because 33 k=5 orbits fail CP; 257,007 orbits remain open. No Farkas certificates are needed at k=5 (zero vacuous orbits).
3. **SOS-3 on the 33 k=5 CP failures:** launched at 18:43 EST as part of a 59-task batch on 12 wick workers; **no face had returned at report write** (log header only at 18:47 EST; see §4). A CP failure is a failure of this certificate class, not a counterexample and not a G2 kill.
4. **Stratified k=6–20 sample (pre-registered seed 20261217):** 110 orbit reps — 8 per k=6..18, all 5 reps at k=19, and the single k=20 rep; uniformly without replacement among each stratum's orbit reps. **84/110 (76.36%) have CP t > 0; 26/110 fail CP (t <= 0); 0 vacuous.** Failures occur in every k=7..16 stratum except k=6,17,19,20; the per-stratum table is `5.1`. The 84 CP-positive sample reps also rationalise exactly at D=10^5 (all 29 LDL pivots > 0; min exact pivot 2.480282150704158e−4 at sample index 27 = k=9 face [0,4,5,20,22,24,27,35,36]); they are sampled exact leaves, not exhaustive coverage of any stratum.
5. **SOS-3 on the 26 sample CP failures:** same 59-task batch still running at report write; no values returned (see §5.2). No counterexample was found and no G2 kill was triggered; all SDP/SOS-3 values are NUMERICAL.
6. **Status:** L-CONIC-1 and G2 remain OPEN; no full cover; no admission, crossref or ledger row; all exact claims are author-exact pending independent grader; no corridor move; no commit.

## 1. Setup and scope

All notation is exactly W3-G2F `1` / W2-CH01 `1.2`. At s=3/5: `W=I_7+(3/5)A(C_7)`, `W_2=W⊗W`, `m=143104/1534511`, `A=W_2−m J_{49}`, `S=S_{20}={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45}`, `T=[49]\S`. For nonempty `I⊆S`, `J=S\I`:

    Q_I = (A_{I∪T,I∪T} − A_{I∪T,J} A_JJ^{-1} A_{J,I∪T})_{T,T},   C_I = A_JJ^{-1} A_JT,
    R_I = {x_T ∈ R_+^{29}: C_I x_T <= 0},   L_I = [I_29; −C_I]  (rows l_a),   (F_I): x_T^T Q_I x_T >= 0 for all x_T in R_I.

Sound CP certificate: rational `c_ab >= 0` (a <= b) and `P = Q_I − Σ_{a≤b} c_ab sym(l_a l_b^T)` with `P > 0`. Since `l_a(x)>=0` on `R_I`, `x^T Q_I x = x^T P x + Σ c_ab (l_a·x)(l_b·x) > 0` for x≠0. The exact/certificate pipeline is the same as W3-G2F `2.1`, rebuilt on wick directly from the rational constants; no repository script was added.

The canonical k=5 orbit reps are the same `canon` minimum over the four `Stab(S_{20})` maps of W2-CH01 `3`. Two independent enumerations agree: itertools `combinations(S,5)` gives 15,504 subsets → 3,876 canonical reps, and the bitmask orbit traversal (`allreps.py`) gives the full W2 orbit table: 5, 50, 285, 1225, 3876, 9720, 19380, 31550, 41990, 46252, 41990, 31550, 19380, 9720, 3876, 1225, 285, 50, 5, 1 for k=1..20 (sum 262,415). Hence every k=5 representative covers a 4-face orbit and the 3,843 exact reps cover 15,372 faces.

## 2. Full k=5 CP census (3,876 orbit reps)

| quantity | value |
|---|---:|
| orbits / faces | 3,876 / 15,504 |
| LP feasible (`R_I != {0}`) | 3,876 (0 vacuous) |
| CP SDP t > 0 (exact rational leaves) | 3,843 |
| CP SDP t <= 0 (class failures) | 33 |
| CLARABEL status optimal / optimal_inaccurate | 3,875 / 1 |
| min t (all reps) | −0.004163731675150202 at index 795, [0,5,7,9,20] |
| max t | 0.38474452726875014 at index 3312, [4,16,17,23,24] |
| median t | 0.021240848183831963 |
| min t over exact leaves | 2.9870729879290338e−05 |
| min exact LDL pivot | 3.692122876991411e−05 at index 1240, [0,7,9,16,22] |
| max exact LDL pivot | 0.38633413774752806 at index 3312 |
| D distribution of all 3,843 rational certificates | 3,843 at D=10^5 (no escalation) |

Census t quantiles (0, 0.1%, 1%, 5%, 25%, 50%, 75%, 95%, 99%, 100%): −0.00416373, −0.00301031, 0.000170280, 0.00379398, 0.0122268, 0.0212408, 0.0330825, 0.0644240, 0.125487, 0.384745. The 33 nonpositive reps are listed in Appendix A with their t values; the 33 are exactly the rationalisation failures (`ok` = `t>0`, checked).

### 2.1 Coverage after this result

| set | orbits exact | faces exact | fraction of 262,415 orbits |
|---|---:|---:|---:|
| k≤4 (W2 singletons + W3 k=2,3,4) | 1,565 | 6,195 | 0.5964% |
| k=5 added here | 3,843 | 15,372 | 1.4645% |
| **total exact after W4-03** | **5,408** | **21,567** | **2.0609%** |
| open (k=5 failures + k≥6) | 257,007 | 1,027,008 | 97.9391% |

The exact count includes 1,558 rational CP leaves and 7 rational Farkas leaves from W3; no further Farkas is needed at k=5. The full-k5 target 5,441/262,415 (2.07343%) was not reached: 33 k=5 orbits remain outside this certificate class (they may still satisfy (F_I); no negative point is claimed). This is a coverage fraction, not a proof of L-CONIC-1 or G2.

## 3. Exact rationalisation: method and audit details

Per feasible k=5 rep: exact `Q_I,C_I,J` from Fraction arithmetic; the CLARABEL `c` vector (length 990 = 44·45/2 for k=5) rounded to integers at D=10^5 (all rounded entries were nonnegative; raw `c` minimum 0.0, negative entries 0 over all reps); `P = Q_I − Σ (ci_ab/D) sym(l_a l_b)` formed exactly; symmetric rational LDL on P, 29 pivots. Every one of the 3,843 succeeded; zero failures; every D=10^5. Min/max pivots and faces are in `2`. This is author-verified exact arithmetic, pending an independent grader (the W3 verifier spot-checked 15 k≤4 reps; no independent replay of this k=5 set has been done in this task).

Reproduce with `ratify5.py 5` on wick: output row format `(index, ok, D, min_pivot_float, n_pivots)`; `ok=1` for 3,843 rows, `ok=0` for the 33 failures. The saved `c` arrays in `certs_k5.npz` (28.7 MB) and the exact code suffice to reconstruct P; no separate exact cert blob was written.

## 4. SOS-3 on the 33 k=5 CP failures

Moment relaxation (identical formulation to W3-G2F `3.4`/`3.5`): moments `y_alpha` for `|alpha|<=3` in 29 variables (4,960 variables), PSD block `M_1(y)` (30×30), all localizing blocks `M_1(l_a y)≽0` (30×30; 44 blocks for k=5), the 465 `T=1` moment equalities `Σ_i y_{beta+e_i}=y_beta` for `|beta|<=2`, and `y_empty=1`; minimize `<Q_I,y>` with CLARABEL. A positive optimum is a numerical SOS-3 certificate (dual moment statement); a negative optimum is a failure of this relaxation class, not a counterexample. This is the same `sosf.py` body as W3 (adapted to `w4common.face_data`), launched as 12 wick workers on the 33 k=5 failures.

**Status at report write (18:47 EST):** the combined SOS-3 batch (`sos3_tasks_all.json`: 33 k=5 + 26 sample failures = 59 tasks) was launched at 18:43 EST with 12 wick workers; `sos3_all.log` contained only the header line `tasks 59 workers 12` and no face value. The batch was still running when this report was written; results will appear in `sos3_all.log` and `sos3_results_all.json`. **No SOS-3 numeric value is claimed in this report.**

## 5. Stratified k=6–20 sample

### 5.1 Sampling protocol and CP census

`allreps.py` enumerated all 262,415 orbit reps by bitmask orbit traversal (counts exactly match the W2-CH01 `3` Burnside row). Before seeing any k≥6 CP result we fixed `numpy.random.default_rng(20261217)` and sampled uniformly without replacement within each stratum k=6..18: 8 reps per k; k=19 has only 5 orbit reps so all 5 are included; k=20 has only 1 orbit rep so it is included. This gives 110 orbit reps (all 15 strata represented). No sample was selected by observed t. The full sample list and indices are in `sample_faces.npz`; all repo conclusions remain per-orbit (the orbit sizes vary at k>5; the sample is uniform over orbit reps, not over faces).

| k | orbits | sampled | CP t>0 | CP t<=0 | min t in sample | max t in sample |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 9,720 | 8 | 8 | 0 | 2.787527e−4 | 5.754131e−2 |
| 7 | 19,380 | 8 | 7 | 1 | −3.773471e−3 | 4.961024e−2 |
| 8 | 31,550 | 8 | 5 | 3 | −5.380829e−3 | 6.207448e−2 |
| 9 | 41,990 | 8 | 5 | 3 | −1.855757e−3 | 2.732883e−2 |
| 10 | 46,252 | 8 | 4 | 4 | −1.286313e−2 | 4.014023e−2 |
| 11 | 41,990 | 8 | 5 | 3 | −6.410156e−3 | 1.414515e−2 |
| 12 | 31,550 | 8 | 7 | 1 | −2.386573e−3 | 7.694649e−2 |
| 13 | 19,380 | 8 | 7 | 1 | −1.199457e−2 | 4.778551e−2 |
| 14 | 9,720 | 8 | 4 | 4 | −7.711101e−3 | 4.581360e−2 |
| 15 | 3,876 | 8 | 4 | 4 | −9.696692e−3 | 2.857422e−2 |
| 16 | 1,225 | 8 | 7 | 1 | −2.874134e−3 | 4.399862e−2 |
| 17 | 285 | 8 | 8 | 0 | 2.680884e−3 | 6.871371e−2 |
| 18 | 50 | 8 | 7 | 1 | −3.901390e−4 | 6.180318e−2 |
| 19 | 5 | 5 | 5 | 0 | 7.018486e−3 | 6.026869e−2 |
| 20 | 1 | 1 | 1 | 0 | 5.606374e−2 | 5.606374e−2 |
| **total** | — | **110** | **84** | **26** | — | — |

All 110 sample reps were LP-feasible (0 vacuous). CP positive 84/110; the 26 CP failures are listed in Appendix B. Minimum positive sample t = 2.787527e−4 (k=6); maximum = 7.694649e−2 (k=12). All 84 CP-positive sample reps rationalised exactly at D=10^5, all 29 LDL pivots >0; minimum exact sample LDL pivot 2.480282150704158e−4 at sample index 27 (k=9, face [0,4,5,20,22,24,27,35,36]). Thus those 84 are also exact sampled leaves; they are not a complete stratum cover and are not counted in `2.1`.

### 5.2 SOS-3 on sample CP failures

Same batch as §4: the 26 sample CP failures are in the batched 59-task list; at report write no SOS-3 value had returned (`sos3_all.log` header only). Their CP t values are listed in Appendix B; SOS-3 outcome pending.

## 6. Status, calibration, corridor

| item | status |
|---|---|
| k=5 exact CP leaves (3,843 orbits / 15,372 faces) | author-exact, pending independent grader |
| k=5 CP failures (33 orbits) | class failure only; no counterexample; no G2 kill |
| k=6–20 stratified sample CP census (110 reps) | NUMERICAL; 84 positive, 26 failures, 0 vacuous |
| 84 sample exact CP leaves | author-exact, pending independent grader |
| SOS-3 on k=5/sample failures | batch launched (59 tasks, 12 workers), no value returned at report write; see §4/§5.2 |
| L-CONIC-1 / G2 | OPEN; no full cover; no proof |
| corridor | unchanged; no corridor claim |

**Calibration quartet.** C5 **N/A**; G27 **N/A** (C7-specific finite n=2 copositivity gate, not a multiplicative functional; no all-n bound); W32.3/G0/A38-3 **N/A**; vacuity **PASS**: no k=5 orbit is vacuous so every added k=5 leaf has a non-vacuous rational CP certificate, and the existing W2/W3 Farkas vacuity set is unchanged; prior **PASS**: archive_search returns only W2-CH01/W3-G2F/W3-integration hits. No new upper/lower bound.

**What this does not show.** 33 k=5 orbit conditions (and all k≥6 stratified samples not certified here) remain open; a CP failure is not a kill; no certified point with `x_T^T Q_I x_T < 0` was found; no all-n statement or corridor movement. Does not prove L-CONIC-1, G2, or CH-01. No claim is admitted, no crossref/ledger entry made, no commit.

## 7. Reproduction (all on ssh wick, CPU only)

Scratch directory `/tmp/w4-fcover/` on wick; interpreter `/home/callard/shannon/.venv/bin/python` (numpy 2.5.5, scipy 1.18.1, cvxpy 1.9.3, CLARABEL); `CUDA_VISIBLE_DEVICES=` (empty); `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` for the pool workers. No repository script or data file was added.

- `w4common.py` — exact S20/T, rational-definition constants, `canon`, `face_data`, CP SDP `test_face`.
- `gen5.py` → `certs_k5.npz`, `gen5.log`: all 3,876 k=5 reps, 24 workers, 1233.7 s. `stats5.py` → `stats5.txt`.
- `allreps.py` → `allreps.npz` (1.3 s); `sample_select.py` → `sample_faces.npz`; `sample_cp.py` → `certs_sample.npz`, `sample_cp.log` (14.7 s).
- `ratify5.py 5` → `ratify_k5.npy`, `ratify5.log` (ok 3,843, fail 33, vac 0, all D=10^5, 124.5 s). `ratify_sample.py` → `ratify_sample.npy` (84 ok / 0 fail, all D=10^5, 2.1 s).
- `mk_sos3_all.py` → `sos3_tasks_all.json` (59 = 33 k=5 + 26 sample failures); `sos3_lib.py` (W3 `sosf.py` body with `w4common.face_data`), `sos3_run.py sos3_tasks_all.json sos3_results_all.json 12` → `sos3_all.log` / `sos3_results_all.json`.
- Exact checker: `ratify5.py` (exact Fraction `Q_I,C_I` via Gauss-Jordan, `build_P`, `ldl_pivots`), copied from W3 and pointed at `/tmp/w4-fcover`. No floating decision enters an exact claim.

## 8. Backlinks (line locators; quoted substrings)

| source | locator | exact content |
|---|---|---|
| W4-03 brief | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_INTEGRATION.md:297 | `**W4-03** ... All 3,876 k=5 orbits (15,504 faces) by CP first and SOS-3 on failures; then stratified k=6–20 samples. ... if all k=5 closes, exact coverage becomes 5,441/262,415 orbits (21,699 faces of sizes 1–5, ~2.07%).` |
| W2 setup/CP | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH01.md:33–35 | `The dual cone of `R_I` is generated by the rows of `L_I=[I_29; −C_I]` ...` / `Qtilde_I = P + Σ_{a≤b} c_ab sym(l_a l_b^T)` |
| W2 orbit table | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2-CH01.md:63 | `1, 5, 50, 285, 1225, 3876, 9720, 19380, 31550, 41990, 46252, ...` (sum 262,415) |
| W3 exact k≤4 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md:10 | `1,565 of the 262,415 orbits = all 6,195 faces of sizes 1–4 ... 260,850 orbits remain (k=5–20).` |
| W3 exact total | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md:49 | `the closed set is 5+50+285+1225 = 1,565 orbits ... 260,850 orbits (k=5–20) are still OPEN.` |
| W3 SOS-3 | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3/W3_G2F.md:86–92 | `a degree-3 SOS (Putinar) certificate ... 4,960 variables ... 39 localizing blocks ... positivity on the moment cone ...` |
| W3 verification | research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE3_VERIFY.md:118,142 | `Lowest-min-pivot rows reproduce ... All 15 × 29 LDL pivots are strictly positive ...` (spot-check, not full replay) |

## Appendix A. The 33 k=5 CP-failing orbit reps

| index | face I | t_CP |
|---:|---|---:|
| 13 | [0, 4, 5, 7, 40] | -5.6094e−4 |
| 126 | [0, 4, 5, 35, 40] | -3.0778e−3 |
| 792 | [0, 5, 7, 9, 16] | -2.0511e−3 |
| 794 | [0, 5, 7, 9, 18] | -9.5973e−4 |
| 795 | [0, 5, 7, 9, 20] | -4.1637e−3 |
| 796 | [0, 5, 7, 9, 22] | -2.2413e−3 |
| 802 | [0, 5, 7, 9, 40] | -3.4004e−4 |
| 803 | [0, 5, 7, 9, 44] | -1.6963e−3 |
| 828 | [0, 5, 7, 18, 20] | -2.8005e−3 |
| 833 | [0, 5, 7, 18, 31] | -1.4657e−3 |
| 838 | [0, 5, 7, 20, 22] | -2.2702e−3 |
| 841 | [0, 5, 7, 20, 27] | -1.4892e−3 |
| 842 | [0, 5, 7, 20, 31] | -1.7057e−3 |
| 850 | [0, 5, 7, 22, 31] | -1.9566e−3 |
| 852 | [0, 5, 7, 22, 40] | -1.3855e−3 |
| 853 | [0, 5, 7, 22, 44] | -1.5107e−4 |
| 874 | [0, 5, 7, 31, 40] | -2.1701e−4 |
| 1099 | [0, 5, 18, 20, 31] | -5.6885e−5 |
| 1248 | [0, 7, 9, 16, 44] | -3.1744e−4 |
| 1273 | [0, 7, 9, 20, 22] | -1.9041e−4 |
| 1290 | [0, 7, 9, 22, 44] | -2.0287e−3 |
| 1322 | [0, 7, 9, 36, 44] | -6.2839e−4 |
| 1326 | [0, 7, 9, 44, 45] | -2.6873e−5 |
| 2003 | [0, 9, 31, 44, 45] | -9.7151e−4 |
| 2566 | [0, 18, 31, 44, 45] | -2.8690e−4 |
| 3208 | [4, 9, 18, 44, 45] | -3.0024e−3 |
| 3256 | [4, 9, 22, 44, 45] | -3.0231e−4 |
| 3286 | [4, 9, 31, 44, 45] | -3.0654e−3 |
| 3544 | [4, 18, 20, 22, 27] | -1.6008e−3 |
| 3827 | [9, 17, 31, 44, 45] | -8.2794e−4 |
| 3828 | [9, 18, 20, 22, 27] | -3.3943e−3 |
| 3836 | [9, 18, 20, 27, 44] | -5.4227e−4 |
| 3839 | [9, 18, 20, 44, 45] | -1.8394e−3 |

## Appendix B. The 26 sample CP-failing orbit reps

| sample index | k | face I | t_CP |
|---:|---:|---|---:|
| 8 | k=7 | [0, 5, 9, 18, 20, 27, 33] | -3.7735e−3 |
| 21 | k=8 | [5, 7, 9, 18, 22, 23, 31, 35] | -1.1042e−3 |
| 22 | k=8 | [0, 5, 7, 16, 20, 22, 24, 40] | -5.3808e−3 |
| 23 | k=8 | [0, 5, 16, 20, 27, 31, 35, 44] | -2.1847e−3 |
| 24 | k=9 | [5, 20, 22, 23, 27, 33, 35, 40, 44] | -1.8558e−3 |
| 26 | k=9 | [0, 7, 9, 17, 20, 27, 31, 33, 36] | -4.7990e−4 |
| 30 | k=9 | [0, 5, 7, 9, 16, 20, 23, 31, 35] | -1.6955e−3 |
| 32 | k=10 | [0, 4, 16, 18, 20, 23, 27, 33, 35, 36] | -6.9808e−3 |
| 33 | k=10 | [0, 4, 9, 16, 17, 18, 20, 22, 35, 40] | -1.6692e−3 |
| 34 | k=10 | [0, 4, 5, 7, 22, 24, 27, 35, 36, 40] | -4.9018e−3 |
| 39 | k=10 | [0, 4, 9, 18, 20, 22, 27, 31, 35, 44] | -1.2863e−2 |
| 41 | k=11 | [0, 9, 16, 17, 18, 20, 23, 27, 31, 35, 36] | -6.6213e−4 |
| 42 | k=11 | [5, 9, 16, 18, 20, 22, 23, 27, 31, 36, 44] | -3.4776e−3 |
| 45 | k=11 | [4, 7, 9, 18, 20, 22, 24, 33, 35, 36, 44] | -6.4102e−3 |
| 50 | k=12 | [0, 5, 7, 9, 20, 22, 23, 27, 33, 36, 40, 44] | -2.3866e−3 |
| 56 | k=13 | [0, 5, 7, 16, 18, 22, 24, 27, 31, 33, 35, 40, 44] | -1.1995e−2 |
| 64 | k=14 | [0, 4, 5, 7, 9, 16, 17, 18, 20, 27, 31, 33, 35, 44] | -4.0127e−3 |
| 65 | k=14 | [4, 7, 9, 16, 18, 20, 22, 23, 27, 31, 33, 35, 40, 44] | -7.7111e−3 |
| 69 | k=14 | [0, 7, 9, 17, 18, 20, 22, 24, 27, 31, 33, 35, 36, 44] | -1.4167e−3 |
| 70 | k=14 | [4, 5, 7, 9, 16, 18, 20, 22, 27, 31, 33, 35, 44, 45] | -6.3532e−3 |
| 72 | k=15 | [0, 4, 7, 9, 16, 17, 18, 20, 22, 24, 27, 31, 33, 40, 44] | -2.2419e−3 |
| 76 | k=15 | [0, 5, 7, 9, 17, 18, 20, 22, 24, 27, 31, 33, 36, 44, 45] | -5.7660e−3 |
| 77 | k=15 | [0, 5, 7, 9, 17, 18, 20, 22, 23, 27, 31, 33, 35, 36, 44] | -9.6967e−3 |
| 78 | k=15 | [0, 5, 7, 16, 17, 18, 20, 22, 24, 27, 31, 33, 35, 44, 45] | -3.3689e−3 |
| 80 | k=16 | [0, 4, 5, 7, 9, 16, 17, 20, 22, 24, 27, 31, 35, 40, 44, 45] | -2.8741e−3 |
| 103 | k=18 | [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 24, 27, 31, 33, 35, 40, 44, 45] | -3.9014e−4 |

*End of W4_FCOVER.md — task-37, timeline tree-bba8c42c2ad1a828, seat w4-fcover. No commit.*
