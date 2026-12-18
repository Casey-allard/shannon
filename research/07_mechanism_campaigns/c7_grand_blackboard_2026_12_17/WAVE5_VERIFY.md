# Wave 5 independent verification report

**Verifier:** w5-verifier (independent Wave-5 Verification Lead)  
**Timeline:** tree-bba8c42c2ad1a828 / task w5-verify  
**Shared task:** task-53 (claimed; completion follows this report)  
**Date:** 2026-12-17  
**Scope:** independently verify the W5-SOSBATCH k=15 exact stacked certificate and SOS-3 rational leaves/counts, the W5-K6 exact coverage count, the W5-B4 rational interval, and the W5-G2IN rational branch tree.  
**Hygiene:** only this file was written in the repository; no commit. All computation was CPU-only on `ssh wick` (CUDA unused) in `/tmp/w5verify/`. Author JSON/npz/npy/pkl data were read as data only; all checks were rebuilt with fresh independent code (no author verifier module imported).
**No corridor claim and no admission.**

## 0. Verdict summary

| item | verdict | independent result |
|---|---|---|
| W5-SOSBATCH k=15 exact stacked certificate | **PASS (exact)** | 5,415 cuts rebuilt from scratch; identity 0 mismatches over all 4,960 monomials; X0 and all 34 localizer blocks exact-rational LDL positive; d_int min 9; ν=2230546/3000000000; self-hash `cd78df49246027f2...` matches |
| W5-SOSBATCH exact SOS-3 leaves | **PASS (exact)** | snapshot 46/46 (33 k=5 + 13 sample) passed; all 56 positive leaves now present are 56/56 PASS; D=1e9; stored pivots and hashes match the aggregate |
| W5-SOSBATCH counts / k=5 closure | **PASS** | 59 roster = 33 k=5 + 26 sample; 48 numeric positive, 3 negative, 8 CLARABEL errors (all k=5) now dual-form-positive; 33 k=5 SOS-3 leaves = the 33 k=5 CP-failing orbits, disjoint from 3,843 W4 CP leaves; 3,876/3,876 k=5 orbits covered |
| W5-K6 complete k=6 census / exact leaves | **PASS** | 9,720 orbits (9,660×4 + 60×2 = 38,760 faces) independently enumerated; 9,128 positive / 592 nonpositive; **all 9,127 exact rational CP leaves independently replayed** (D 9,125 @1e5 + 2 @1e6; pivots match exactly); borderline 7043 reproduced as CP-positive but rationalisation-failing |
| W5-K6 coverage arithmetic as a *Wave-5 merged* total | **CONFLICT** | its `14,546 / 58,019` is W4 baseline + k=6 only; it omits the W5-SOSBATCH +33 k=5 and +1 k=15 exact leaves. Correct combined total: `14,580 / 58,155` orbits/faces; open `247,835 / 990,420` |
| W5-B4 rational lower bound / interval | **PASS (exact)** | `nzmix` sha and scale exact; 505 equality rows residual 0; all 54,437 inequality rows exact-feasible; all 19 blocks PD by FLINT `fflu` (P=I, positive pivots); objective = `1494110567923441/12500000000000`; U unchanged (WAVE4_VERIFY PASS); minor display erratum: printed upper fourth root is rounded down |
| W5-G2IN rational branch tree | **PASS (exact branch tree only)** | 32 S21 + 128 S20 boxes + switch + endpoint = 162 leaves; all bulk `count_roots=0` and midpoint positive for all 70/69 polynomials; switch `u20`/`g48` monic-equal degree 34; endpoint 28 vanishing polynomials divisible by cubic; W5-08 `N PASS = G2` remains NOT met |

Minor errata (non-material to the certificates) are listed in §5 and §6: the W5-B4 fourth-root display rounds the upper endpoint down in the last digit, and W5-G2IN's prose formula for the stored `g` polynomials omits a positive factor. The exact bodies of both claims are unaffected.

---

## 1. W5-SOSBATCH — accounting and source rosters (PASS)

- `sos3_results_all.json` has 59 records: 33 `k5_*` + 26 `sample_*`. 51 have a numeric value: 48 > 0, 3 ≤ 0 (`sample_39_k10 = -3.2671055729e-4`, `sample_56_k13 = -2.7290247162e-4`, `sample_77_k15 = -1.3638146089e-4`); the remaining 8 are CLARABEL `SolverError` records, all k=5 (`k5_126, k5_792, k5_794, k5_838, k5_841, k5_1273, k5_3544, k5_3286`).
- `duals/dual_*.npz` + `logs/dualworker_*.log`: the eight k=5 dual SOS reruns all have `status=optimal` and positive values matching §2.2 of the report to the quoted digits (e.g. k5_126 6.0140100818e-4, k5_841 9.6288147388e-4, k5_3286 8.0377109128e-4). So the snapshot classification 56 positive / 3 negative / 0 unresolved is supported; I did not re-solve these 8 SDPs.
- CP-failing sets match exactly: the 33 k=5 faces with `certs_k5.npz['t'] <= 0` are exactly the 33 `k5_*` SOS-3 faces; the 26 sample faces with `certs_sample.npz['t'] <= 0` are exactly the 26 `sample_*` SOS-3 faces. The other 3,843 k=5 CP leaves are disjoint (`ratify_k5` ok = `t>0`). Thus after the 33 SOS-3 leaves the full k=5 stratum is 3,876 / 3,876 exact orbits (15,504 faces).
- Independent orbit enumeration (not author code): the four stabilizer maps are a closed order-4 group preserving S20 and W2; Burnside cycle index gives the full orbit table `[5,50,285,1225,3876,9720,19380,31550,41990,46252,41990,31550,19380,9720,3876,1225,285,50,5,1]` summing to 262,415 (faces 1,048,575). Direct canonicalisation gives k=5: 3,876 reps all orbit size 4; k=6: 9,720 reps = 9,660 size 4 + 60 size 2 = 38,760 faces. All 59 batch faces have orbit size 4; the k=15 face has orbit size 4. Saved `reps` arrays match my own canonical representatives for k=5 and k=6; `osz[6]` matches the independently computed orbit sizes.
- **Snapshot count is correct as stated, but the directory has since grown.** `final_aggregate.json` has 47 rows = 46 SOS-3 leaves (33 k=5 + 13 sample) + neg15, and the 46 keys all pass my verifier. The 10 sample leaves listed as pending at the 20:42:59 snapshot now have certificate files (mtime 20:45–20:46): `sample_50_k12, sample_64_k14, sample_65_k14, sample_69_k14, sample_70_k14, sample_72_k15, sample_76_k15, sample_78_k15, sample_80_k16, sample_103_k18`. All 10 also pass my verifier, so the current exact SOS-3 leaf count is **56** (33 k=5 + 23 sample), all 56/56 PASS; the report's snapshot statement of 46 is not contradicted.

## 2. W5-SOSBATCH — exact SOS-3 leaves: 46/46 snapshot, 56/56 current (PASS)

**Method (independent rebuild).** I rebuilt `W=I_7+(3/5)A(C_7)`, `W_2=W⊗W`, `m=143104/1534511` by exact rational Gaussian solve (`W_SS u=1`), `A=W_2-mJ_49`, and for each `I` the exact `Q_I,C_I` via the Schur complement with `fractions.Fraction`. I then expanded

    v^T X0 v + Σ_a l_a v^T Xa v + (1−τ) λ + ν − Q_I

exactly over all 4,960 monomials of degree ≤3 (dictionary of `Fraction`, no floating tolerance), checked symmetry of all blocks, and ran exact rational LDL on X0 and on all `m=29+|J|` localizer blocks. `L=[I_29;−C_I]`; on `R_I={x≥0, C_Ix≤0}` every `l_a(x)≥0`, so a positive-pivot LDL certificate plus ν>0 proves `Q_I≥ν>0` on `R_I∩{τ=1}`.

**Results.** All snapshot 46 certificates: identity mismatches **0**, max deviation 0.0; symmetry true; ν>0; every block all-positive LDL pivots; all D=10^9. The exact recomputed pivots equal `final_aggregate` fields and the summary JSON to the reported precision on all 46 rows (0 mismatches at tolerance 1e-15), and each file's `sha256` self-check (sha of canonical JSON without the hash field) holds and its 16-char prefix equals both the aggregate `sha` and the report table.

| quantity | snapshot 46 | all current 56 |
|---|---:|---:|
| exact-identity pass | 46/46 | 56/56 |
| total identity mismatches / maxdev | 0 / 0.0 | 0 / 0.0 |
| D distribution | all 10^9 | all 10^9 |
| min ν / max ν | 1.17145e-4 / 1.117993e-3 | 3.2225e-5 / 1.117993e-3 |
| min X0 pivot (tag) | 2.6191929695e-7 (k5_126) | same |
| max X0 pivot (tag) | 1.6904962013e-4 (k5_3836) | same |
| min Xa pivot (tag) | 6.2586725416e-7 (k5_126) | same |
| max Xa piv (tag) | 1.7819614617e-3 (k5_3836) | same |

These match W5_SOSBATCH §3.1 (X0 2.619e−7 … 1.690e−4; Xa 6.259e−7 … 1.782e−3). Sample values: k5_13 identity 0, min X0 1.0256515339e−4, min Xa 4.2603170367e−4 (report table 1.026e−4 / 4.260e−4); sample_8_k7 3.83521135e−5 / 3.44293608e−4. All 46 snapshot tag→face mappings equal the roster, and all 56 current mappings equal the roster.

## 3. W5-SOSBATCH — k=15 exact stacked certificate (PASS, exact)

Face `I_neg=[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` (k=15, `|J|=5`, `m=34`). Rebuilt exact `Q_I,C_I`. Rebuilt the cut set from scratch in the report's definition order: 435 DNN-2 monomial cuts `x_i x_j` (i≤j), 4,495 DNN-3 `x_i x_j x_k` (i≤j≤k), 470 cubic generator-product cuts (triples of the 34 localizers with ≥2 dense rows) and 15 dense–dense CP cuts; total **5,415**; every cut is a product of localizer rows and hence is `≥0` on `R_I`. The stored `d_int` has length 5,415, min 9>0, no zeros and no negatives; the identity is consistent with this exact ordering.

Certificate (D=3,000,000,000):

- ν = 2230546/3000000000 = 0.0007435153333333333 > 0;
- exact identity mismatch **0**, max deviation 0.0, over all 4,960 monomials; symmetry true;
- X0 exact rational LDL all pivots > 0, min pivot **7.71163819207141e−9**; all 34 localizer blocks LD-positive, min pivot **2.997612601753323e−8**;
- self-hash equals `cd78df49246027f2a8cfd8f3cdfbf2faf35ad88d6f378901fea4e277363dd9bb`, prefix `cd78df49246027f2` as reported; stored min-pivot strings equal my recomputed fractions; `nu_int` and `D` agree.

Therefore this is a valid exact certificate for `F_{I_neg}` in the stated class SOS-3 + 5,415 valid cuts. Scope: it adds exactly 1 orbit / 4 faces; it does **not** prove G2 or L-CONIC-1 and is not a corridor claim. The numerical SDP class values in §5.1 (DNN/CP etc.) were not re-solved; the exact rational certificate is the verified object.

## 4. W5-K6 — k=6 census, full exact replay, and the merge conflict

### 4.1 Independent k=6 count/replay (PASS)

- Independent orbit enumeration: 9,720 orbit reps, orbit-size histogram 9,660×4 + 60×2 = 38,760 faces; identical to `certs_k6.npz['reps']`, and `osz` matches. All 9,720 saved statuses are `Solved`; `feas` is 1 for all.
- Raw arrays: `t>0` 9,128 reps = 36,412 faces; `t<=0` 592 reps = 2,348 faces (10 size-2 + 582 size-4); min t −8.3261785153e−3 at 2918, max 0.4050479197 at 8996, median 0.013228469995; min positive 6.7726680234e−8 at 7043; max nonpositive −6.2510297324e−6 at 6210; quantiles and threshold counts match `report_data.json` exactly.
- **All 9,127 exact CP leaves replayed independently.** For every `ratify_k6` ok row I rebuilt exact `Q_I,C_I` (own Fraction builder), rounded `c` at D (`np.rint(c*D)`, clamp negatives), built `P=Q_I−Σ c_ab sym(l_a l_b)` in exact `Fraction`, and ran exact LDL on all 29 pivots. Result: **9,127 / 9,127 positive-pivot**; D distribution **9,125 at 10^5 + 2 at 10^6** (indices 4206, 4252); min pivot **1.4034174062455244e−6 at 4206**, max **0.4125077963345433 at 8996**; every D and pivot equals `ratify_k6` (0 mismatches). Consequently 9,127 exact orbits / 36,408 faces (sum of `osz` over the exact set) is correct; the remaining 592 + borderline are exactly the non-exact part.
- Borderline index 7043 `[0,17,20,23,24,36]`: direct t=6.7726680234e−8 (positive), cvxpy t=4.0100322960e−8; for the direct c the minimum LDL pivots at D=1e5..1e12 are all negative (e.g. −4.985e−8, −9.706e−9, …); for the cvxpy c the values reproduce the report's list exactly (−1.475e−7, −1.266e−8, −1.255e−8, −3.264e−8, −3.190e−8, −3.123e−8, −3.122e−8). So it is excluded from exact coverage, as stated.
- The single SOS-3 k=6 probe is the face at index 2918 `[0,5,7,9,20,22]`; `sos3_probe.log` gives `optimal_inaccurate`, value 2.1991672235361671e−4. No `sos3_results_k6.json` exists, consistent with 'remaining 591 not run'. Nobody has a negative SOS-3 value for k=6; I did not re-solve the probe SDP.

### 4.2 Coverage merge conflict (must be corrected by the integrator)

W5_SOSBATCH's own arithmetic is correct: from the W4 merged baseline 5,419 orbits / 21,611 faces, +33 k=5 / +132 faces gives 5,452 / 21,743; +1 k=15 / +4 faces gives **5,453 / 21,747** (open 256,962 orbits / 1,026,828 faces). Its percentages 2.07801% / 2.07396% are correct.

W5_K6's coverage block says `merged total after k=6 = 14,546 / 58,019` and `open = 247,869 / 990,556`. Those are exactly `5,419 + 9,127` and `21,611 + 36,408`, i.e. the **W4 baseline + k=6 only**. They omit the W5-SOSBATCH additions (33 k=5 orbits +1 k=15 orbit, which W5-SOSBATCH explicitly says are already in the W4+W5 exhaustive total). Since the two additions are disjoint (k=5/k=15 vs k=6), the correct Wave-5 combined exact coverage is:

    5,419 + 33 + 1 + 9,127 = 14,580 orbits / 262,415 = 5.55608%
    21,611 + 132 + 4 + 36,408 = 58,155 faces / 1,048,575 = 5.54610%
    open: 247,835 orbits / 990,420 faces.

The W5_K6 rows for k=6 alone (9,127 / 36,408, 3.47808% / 3.47214%) and its full-k=6 ceiling (15,139 / 60,371) are correct; only its headline 'merged total' is pre-SOSBATCH at the snapshot. The integrator should replace 14,546 / 58,019 by 14,580 / 58,155 (and 247,869 / 990,556 by 247,835 / 990,420) if merging both Wave-5 reports. The 13 snapshot sampled SOS-3 leaves (23 now) stay separate per the report convention; adding them to the snapshot block would give 5,466 / 21,799 = 2.08296% / 2.07892% (correct as stated, not an exhaustive count).

## 5. W5-B4 — exact rational lower bound and interval (PASS; minor display erratum)

- Certificate data: `nzmix` length 3,665 int64, min 0, max 614,400,000,000,000,000; `sha256(nzmix.tobytes()) = 214edc0aae427df4d22a1ec25158f1855b8923f12c7f8480457cb761faa374b6` exactly as reported; `Den=614400000000000000=15000·10^10·4096`.
- Linear rows: `A_comp[:54942]` has exactly integer entries (float-vs-int maxdev 0; max abs 2). With `r=A_lin·nzmix−Den·b_lin`, all 505 equality rows have residual 0; all 54,437 inequality rows have `r≤0` (max `r=0`, 0 positive entries; 707 rows tight). `M=nzmix[compmat]` is symmetric.
- Exact PSD: for all 19 blocks (sizes `[31,15,64,30,6,3,116,1,4,35,18,57,56,12,38,15,19,14,42]`), FLINT `fmpz_mat.fflu` on `W_l^T M W_l` returns P=I and all diagonal pivots strictly positive (all 19 PD, no shift; integer pivots are large positive). This is exactly the compressed B4 feasible set as audited in WAVE4_VERIFY §2.1.
- Objective: `1+cvec^T nzmix/Den = 73438522634572972032/614400000000000000 = 1494110567923441/12500000000000 = 119.52884543387528` exactly. Hence `b4 ≥ L`.
- Upper end: `U = 61202798242797358407/512000000000000000 = 119.536715317963590638671875`; this is the W4 exact dual certificate independently passed in WAVE4_VERIFY §2. I did not re-derive that dual; arithmetic `U−L = 4029380653215047/512000000000000000 = 0.007869884088310638671875` is exact. `b4` interval is therefore rigorous at both ends, given the prior PASS.

**Display erratum (non-material).** `L^(1/4)=3.3064973664536638357…`, `U^(1/4)=3.3065517907820695009…`. The report's lower decimal 3.3064973664536637 is a valid lower bound, but its printed upper 3.3065517907820694 is **rounded down** by ~1e−16 and is not a rigorous outer upper bound; use e.g. 3.3065517907820696. The exact rational interval itself is unaffected. (Also the summary's `width` decimal ends …0639…, a rounding of the exact …0638671875.)

## 6. W5-G2IN — rational branch tree (PASS; factor erratum in prose)

**Polynomial store consistency (independent replay).** `polys.pkl` has S21: 70 polynomials = 21 leading principal minors (last = det) + 21 u-numerators + 28 off-support g-numerators; S20: 69 = 20 + 20 + 29. `rec['det'] == lead[-1]`, `det_deg` matches, g-keys are exactly `[49]\S`. Degrees: S21 lead max 36, u max 34, g max 36; S20 lead max 32, u max 32, g max 34; all coefficient lists length deg+1 (matches §3.2). For 37 distinct rational s in the S21 window and 37 in the S20 window I rebuilt `W_s`, `W_2=W_s⊗W_s` from the definition, computed leading principal minors by exact fraction-free Gaussian pivots, `U=det(W_SS)·W_SS^{-1}1` by exact solve, and checked every stored polynomial value exactly: 0 mismatches (37 points > degree bounds suffice to force polynomial identity).

**Tree replay (own code, exact `sympy.Poly.count_roots`).**

- L21: 32 boxes, all width 17/64000, contiguous, covering [111/200=0.555, 1127/2000=0.5635]; for all 32 boxes and all 70 S21 polynomials `count_roots(a,b)=0` and midpoint value >0.
- L20: 128 boxes, width 91/320000, contiguous, covering [1409/2500=0.5636, 3/5]; for all 128 boxes and all 69 S20 polynomials `count_roots(a,b)=0` and midpoint value >0.
- Switch [1127/2000,1409/2500]: all S21 polynomials except `u20` have 0 roots and positive value; `u20` has exactly one root with sign + at l and − at h. All S20 polynomials except `g48` have 0 roots and positive; `g48` has exactly one root with − at l and + at h. `u20.monic()==g48.monic()`, degree 34 — the unique common root is s*.
- Endpoint [u1,111/200]: on `[a,b]=[5549/10000,111/200]`, the cubic `m=x^3−2x^2−x+1` has exactly one root there and it equals `1/(2cos(π/7))` to 50 digits; 42 S21 polynomials have zero roots and positive midpoint; exactly the 28 g-numerators have one root, are exactly divisible by `m`, and are positive at b (so they vanish only at u1 on the leaf).
- Leaf count: 32+128+1+1 = 162; total cover [u1,3/5]. At u1, `W_{u1}` has eigenvalue 0 only in the two expected directions (eigenvalues ≈0,0,0.753,0.753,1.692,1.692,2.110) so the stated global-endpoint argument is consistent.

Thus the recorded S21/S20 branch point is certified on the whole window with weights>0, slacks≥0 (strict except at the two expected boundary points) and positive-definite tangent Hessian (leading minors). This is **branch validity only**, not a proof of `A_s∈COP_49`; G2 remains open, as the report says.

**Factor erratum in the prose definition of G_j (signs unaffected).** The stored `g` polynomials are exactly `g_stored = (W_2 U)_j − det(W_SS)` where `U=det(W_SS)·W_SS^{-1}1` (verified at 37 points; the production code's `sample()` also builds them this way). With `u=W_SS^{-1}1`, `D1=1^T u=m_S^{-1}>0`, `p_S=u/D1`, the physical slack is `(W_2 p_S)_j−m_S=(W_2u−1)/D1`, so `g_stored = det·D1·slack`. The report's §3.2 formula `G_j=D[(W_2p_S)_j−m_S]` equals `g_stored/D1` and therefore differs from the stored polynomial by the positive factor D1 (the report also reuses the symbol D for det after §3.1 using D=1^T u). Since all leading minors (hence det) and all u-numerators are positive on every leaf, `sign(g_stored)=sign(slack)` and every positivity conclusion of the tree replay is unchanged. The proof logic only needs the sign equivalence.

Type-I: the report records a definition obstruction; its r=1 reduction to K2* is a definitional argument (rank-1 copositive ⇒ PSD ⊂ K2, so K2+E=K2) and r=2..6 were not run — there is no numerical computation to replay. I make no claim about type-I beyond noting the obstruction is as stated.

## 7. Scope and reproduction

**Verified exactly:** W5-SOSBATCH 46 snapshot + all 56 current SOS-3 certificates; the k=15 stacked certificate; W5-K6 all 9,127 exact CP leaves, orbit counts and borderline failure; W5-B4 exact lower-bound certificate and the exact interval arithmetic (upper U from prior WAVE4_VERIFY PASS); W5-G2IN 162-leaf rational tree from the stored polynomials with independent polynomial-consistency checks.

**Not re-derived / not claimed:** the numerical SDP optima (SOS-3/DNN/CP class values, the single k=6 SOS-3 probe, numerical dual optima) were not re-solved; the k=6 CP SDPs and LP-feasibility were read from the saved arrays; W4's upper-bound dual certificate is taken from WAVE4_VERIFY §2; the W3 k≤4 baseline is taken as previously verified; no G2/L-CONIC-1 proof and no corridor movement.

Independent scripts (wick, `/tmp/w5verify/`, no repo files added): `face_exact.py`, `verify_sos3.py`, `run_all_sos3.py`, `analyze_sos3.py`, `sos3_stats.py`, `neg15_counts.py`, `counts_verify.py`, `orbit_burnside.py`, `k6_replay.py`, `k6_full_replay.py` (log `k6_full_replay.log`, results `k6_replay_results.json`), `k6_borderline.py`, `k6_report_numbers.py`, `b4_verify.py`, `g2in_verify.py`, `g2in_minor.py`. Key raw results: all 56 SOS-3 identities 0 mismatches; k=15 0 mismatches; k=6 replay 9,127/9,127 ok with 0 pivot/D mismatches; B4 all 19 blocks PD; G2IN 162-leaf replay verdict True (after the g-factor convention check).

*End of WAVE5_VERIFY.md — task-53, tree-bba8c42c2ad1a828, seat w5-verifier. No commit. No corridor claim.*
