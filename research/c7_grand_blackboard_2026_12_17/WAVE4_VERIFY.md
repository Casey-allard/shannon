# Wave 4 independent verification report

**Verifier:** w4-verifier (independent Wave-4 Verification Lead)  
**Timeline:** tree-bba8c42c2ad1a828 / task w4-verify  
**Shared task:** task-43 (claimed; completion follows this report)  
**Date:** 2026-12-17  
**Scope:** replay the W4-C1N3 support-85 branch-B point at the `s=.60` boundary (`m`, `C1` and associated statistics); independently verify the W4-B4EXACT rational upper bound; exactly verify the W4-SOS3 rational certificates and orbit/coverage counts; verify W4-FCOVER k=5/sample counts and spot-check its rational CP certificates.
**Hygiene:** only this file was written in the repository; no commit. All computation was CPU-only on `ssh wick` (`CUDA_VISIBLE_DEVICES=`, `OMP_NUM_THREADS=1`). Independent scripts live in `/tmp/w4verify/`; no author module was imported for any check (the author JSON/npz/npy data files were read as data only).
**No corridor claim and no admission.**

## 0. Verdict summary

| item | verdict | independent result |
|---|---|---|
| W4-C1N3 support-85 B point at `s=.60` | **PASS** (numerical replay) | `m=0.028438620865982606`, `C1=0.38442662214211765`; all reported statistics reproduce to 1e-14 or better; on-support KKT residual `2.325e-16`, min off-support slack `9.1003586771e-5`; support-85 point is lowest of the five recorded `.60` vectors |
| W4-B4EXACT exact upper bound | **PASS** (exact) | exact fraction reproduced: `b4 <= 61202798242797358407/512000000000000000 = 119.536715317963590638...`; all 19 rounded dual blocks are exactly positive definite (two independent exact checks); exact residual numerator and `b_lin^T y_lin` reproduce exactly |
| W4-SOS3 rational SOS-3 certificates | **PASS** (all 11, exact) | exact rational rebuild from `W_2`; polynomial identity has 0 mismatches for all 11; every `X0` and all `m=29+|J|` localizer blocks have all rational LDL pivots `>0`; pivots match the report |
| W4-SOS3 orbit/coverage counts | **PASS** | 11 distinct, stabilizer-trivial size-4 orbits at k=8,10,12,15; gives +11 orbits / +44 faces; 1,576 orbits / 6,239 faces (conditional on W3 k≤4 baseline) |
| W4-FCOVER k=5 census counts | **PASS** | independent orbit enumeration gives 3,876 k=5 orbits (15,504 faces; action free); saved arrays give 3,843 positive, 33 nonpositive, 0 vacuous; all rationalisations at D=1e5 |
| W4-FCOVER k=6–20 sample/counts | **PASS** | 110 sample reps reproduced exactly (`default_rng(20261217)`); 84 CP-positive, 26 CP-failing, 0 vacuous; all 84 rationalised at D=1e5 |
| W4-FCOVER rational certificates | **PASS on spot-check** | 6 k=5 leaves + 4 sample leaves rebuilt in exact `Fraction` arithmetic; all 29 rational LDL pivots `>0`; min pivots exactly reproduce the saved `ratify` values |
| Merged exact coverage arithmetic | **PASS** | with W3 k≤4 = 1,565 orbits/6,195 faces: 1,565+11+3,843 = **5,419 orbits**, 6,195+44+15,372 = **21,611 faces** = 2.06505% / 2.06099% of 262,415 orbits / 1,048,575 faces; 256,996 orbits open |

Minor erratum (display only): W4-B4EXACT prints the decimal of its exact rational upper bound as `119.53671531796358`; the exact fraction is `61202798242797358407/512000000000000000 = 119.536715317963590638671875`. The exact fraction is the certificate and is unaffected.

---

## 1. W4-C1N3 — replay of support-85 branch B at the `s=.60` boundary: PASS

### 1.1 Independent reconstruction

- Built `A(C7)` and `W_s=I+sA` at `s=.60` from coordinates; built `W=W_s^{tensor 3}` on the 343 base-7 lexicographic states. Coordinate build and `np.kron` build agree exactly (`max|W-W_coord|=0`). Built `a(x,y)=#{i:x_i~y_i}` independently from adjacency.
- Read the Appendix A support (85 indices) and printed weights from W4-C1N3.md. Printed weights sum to `1.0000000000000451`. Solved the KKT linear system `W_SS p = m 1`, `1^Tp=1` (86×86 linear solve). The resulting `p_S` agrees with the normalised printed weights to `4.75e-14` (max abs), all 85 weights are positive (`min=3.1453879636e-4`).

### 1.2 Replayed numbers

| quantity | W4-C1N3 | independent replay |
|---|---:|---:|
| support | 85 | **85**; all positive |
| `m` | 0.0284386208659826 | **0.028438620865982606** |
| on-support KKT residual | 2.29e-16 | **2.325e-16** |
| min off-support slack | 9.100e-5 | **9.1003586771e-5** |
| `E` | 0.3882973599875444 | **0.38829735998754444** |
| `V_h` | 0.1642152998942662 | **0.16421529989426614** |
| `Var_q(a)` | 0.4502378494885635 | **0.45023784948856349** |
| `Var_r` | 0.3323013376339592 | **0.33230133763395908** |
| `Theta` | 0.2664901102875133 | **0.26649011028751324** |
| **`C_1`** | **0.3844266221421176** | **0.38442662214211765** |
| `<u,Ku>_p` | 0.1052470439669640 | **0.10524704396696399** |
| `Phi` | 2.044472747020393 | **2.0444727470203832** |
| `Phi-E` | 1.656175387032849 | **1.6561753870328388** |
| `W_SS` min eigenvalue | .0158555266334 | **0.0158555266334303** |
| `K_T` eigenvalues | [.000592493145, 1.0] | **min 0.000592493145180935, max 1.0** |
| tangent Hessian min | 1.68e-5 | **1.68496879215e-5** |

The `C_1` identities were checked directly: `C_1 = Theta + E_q[(h(X)-h(Y))^2]` (difference `-1.11e-16`) and `C_1 = Theta + 2(V_h - <u,Ku>_p)` (difference `-1.11e-16`). The `C_m` ladder `C_0..C_5` reproduced as `0.2664901102875132, 0.3844266221421176, 0.4849869118406369, 0.5753070879024667, 0.6573092942002443, 0.7322082752493294`. `q` row/column sums differ from `p` by ≤`1.84e-16`; `K` row sums differ from 1 by ≤`8.2e-15`.

### 1.3 Other `.60` rows (supporting check)

Recomputed `m` and `C_1` directly from the saved full 343-vectors (not used for the main Appendix A replay):

| vector | support | `m` | `C_1` |
|---|---:|---:|---:|
| P73 | 73 | 0.02859494171445823 | 0.2600154969326843 |
| BLK | 100 | 0.02862345718016361 | 0.4714447245618623 |
| C33 | 66 | 0.02860463949458274 | 0.2306856108355446 |
| N85 | 83 | 0.02854122462041819 | 0.3835577125670547 |
| **B** | **85** | **0.028438620865982606** | **0.38442662214211765** |

Thus B is lower than P73 by `1.563208485e-4` at the `s=.60` boundary. Scope: I replayed the B point at `.60` and the `.60` row; I did **not** rerun the continuation tracks, crossings, multistart scan (4,809 points), or the structural positivity no-go arguments. B remains a numerical local-KKT record, not a global minimum certificate.

---

## 2. W4-B4EXACT — exact rational upper bound: PASS

### 2.1 Exact data and subblock reduction audit

- `A_comp` shape `(71114,3665)`, nnz `425154` (`121957` linear + `303197` PSD), matching the report. The linear block `A_comp[:54942]` equals `A_canon[:54942]` exactly (nnz difference 0); `b_comp[:54942]=b_canon[:54942]`; `c_canon=-cvec` exactly. The 54942 linear rows are 505 equality + 54437 inequality rows; `b_lin` is 0/1 and the 505 equality rows include the normalization.
- The 19 exact rational subblock matrices `W_l` in `slices.pkl` have sizes `[31,15,64,30,6,3,116,1,4,35,18,57,56,12,38,15,19,14,42]`, full column rank, integer entries (max abs 6144), `sum s_l=576`, `sum s_l^2=31768`, and Gram condition numbers ≤192 (matching the report). Exact character orthogonality `sum_c |C_c| chi_lambda(c) chi_mu(c) = 384 delta` was checked in integer arithmetic.
- For each `W_l`, the exact central character projector satisfies `sum_g chi_lambda(g) rho(g) W_l = (384/d_lambda) W_l` as an integer identity, so all columns lie in the lambda-isotypic component. For the 13 H-weight blocks, `W_l` is a common ±1 eigenvector space of the 16-element sign subgroup, and its weight-space dimension from the character formula equals `r_lambda m_lambda=s_l`, so it equals the full weight space. For the 6 involution blocks, an order-2 group element `g=16` gives `rho(g)W_l=±W_l` with eigenspace dimension `((d_lambda ± chi_lambda(g))/2) m_lambda = s_l`, so it equals the full eigenspace. Hence the 19 compressed blocks test exactly the 19 isotypic components (`Σ d_lambda m_lambda=2321`).
- For every one of the 19 blocks and sample variables `c in {0,1,777,2000,3664}`, the exact integer PSD coefficient matrices reconstructed from `A_comp` equal `W_l^T A_c W_l` built directly from the integer `W_l` and `compmat` (max difference exactly 0). Rounding from the scaled float blocks recovers the integer coefficients with max residual 0 (two blocks: ≤`9.1e-13`).

### 2.2 Exact dual certificate, PSD, residual and objective

With `D=10^15` and common denominator `D*2^26 = 67108864000000000000000`:

- The rounded linear dual has 505 free equality duals and 54437 nonnegative inequality duals, all strictly positive after rounding (min positive integer `113446`, no zeros).
- For each of the 19 blocks, built the symmetric integer matrix `Y_l = round(D * Y_l^num)` in the column-major upper-triangular svec convention. Its positive definiteness was checked in two independent ways: (i) FLINT `fmpz_mat.fflu` returns `P=I` and all diagonal pivots positive for all 19 blocks; (ii) an independent exact rational LDL (Python `Fraction`) has all pivots positive for all 19 blocks. No diagonal shift was used.
- Exact stationarity residual (with exact integer coefficients): `pos numerator = 22972577115668480`, `neg numerator = -270756573269065728`, so `sum_c max(r_c,0) = 3.4231807463867185e-7` (all 3,665 residuals nonzero), exactly as reported. `b_lin^T y_lin = 118536714975645516 / D`.
- Therefore `U = 1 + b_lin^T y_lin + sum_c max(r_c,0) = 61202798242797358407 / 512000000000000000`. This exact fraction equals the claimed bound (difference 0); its decimal is `119.536715317963590638671875`, and `U^(1/4)=3.3065517907820694`.
- I checked the weak-duality identity algebra `q^T z = b_lin^T y_lin + r^T z - y_in^T s_ineq - Σ_l scale_l^{-1}<Y_l,C_l(z)>`, with box bound `0≤z_c≤1`. The equality-class union from `O['eq']` links `M_ii` with `M_0i` for every `i`; with `M_00=1` this is the stated Cauchy-Schwarz/Cauchy argument for `|z_c|≤1`. This gives a genuine one-sided upper bound; no lower bound is claimed or verified.

Scope: I verified the exact compressed certificate, the exact integer subspace reduction, sampled exact PSD coefficients and the linear canonical match. I did not re-derive the original B4 moment SDP from graph geometry or re-run the compressed Clarabel solve/B5 sizing.

---

## 3. W4-SOS3 — exact rational SOS-3 certificates and counts: PASS

### 3.1 Method

For all 11 certificate JSONs I independently rebuilt `W_2` from the coordinate definition at `s=3/5`, solved the 20×20 KKT system exactly (`m=143104/1534511`), formed `A=W_2-mJ_{49}`, and for each `I` rebuilt exact `Q_I,C_I` by rational Gauss-Jordan. I parsed all `X0`, `X_a`, `lambda`, `nu`, checked symmetry and `nu>0`, re-expanded
`Q_I(x) = v(x)^T X0 v(x) + Σ_a l_a(x) v(x)^T X_a v(x) + (1-tau(x))lambda(x) + nu`
in exact `Fraction` arithmetic over all degree-≤3 monomials (4,960), and ran an exact rational LDL (no pivoting) on every Gram block. All 11 were run, not merely spot-checked.

### 3.2 Results

All 11: exact identity mismatches **0** (max deviation 0.0), symmetry true, `nu>0`, and every Gram block (X0 plus all `m=29+|J|` localizer blocks; 429 blocks total of size 30×30) has all rational LDL pivots strictly positive. Min pivots match W4-SOS3: e.g. `p10` min X0 `1.5944228340960685e-6`, min Xa `1.1452896916671052e-5`; `seed_active` `5.868719387116255e-6` / `6.85250916309665e-5`; `p6` `4.9358630747190845e-6` / `6.444108581489382e-5`. All 11 tags passed (seed_active, p1–p10).

Orbit/coverage checks: the 11 faces are distinct 4-element orbits under the order-4 `S20` stabilizer (each orbit size 4, all subset S20), at k=8,10,12,15. The negative face `[0,4,5,9,17,18,20,22,23,27,35,36,40,44,45]` is a further distinct size-4 orbit. Counts: `1565+11=1576` orbits and `6195+44=6239` faces (0.600575% of orbits, 0.594998% of faces), leaving 260,839 orbits open. With FCOVER k=5 added, the merged exact coverage is 5,419 orbits / 21,611 faces (2.06505% / 2.06099%).

Scope: the rational identities/PSD and orbit counts are exact-checked; the numerical SOS-3/SOS-3+CP/SOS-3+DNN/Handelman-3 values and the k=15 negative class are not independently re-solved here. No counterexample or all-n statement is asserted.

---

## 4. W4-FCOVER — counts, sample and rational certificate spot-check: PASS

### 4.1 Orbit and census counts

- Independent Burnside computation and full subset enumeration both give the orbit table `[5, 50, 285, 1225, 3876, 9720, 19380, 31550, 41990, 46252, 41990, 31550, 19380, 9720, 3876, 1225, 285, 50, 5, 1]` (sum 262,415); `allreps.npz` matches. Sum of all nonempty faces is 1,048,575.
- k=5: all 15,504 subsets have orbit size 4; the 3,876 canonical representatives match `certs_k5.npz['reps']` exactly. Saved data: 3,875 status 0 (`optimal`) + 1 status 1 (`optimal_inaccurate`); 3,843 with `t>0` and 33 with `t<=0`; 0 vacuous; `ratify_k5.npy` has 3,843 ok / 33 fail, all 3,843 at `D=1e5`. `t` min `-0.004163731675150202` (idx 795), max `0.38474452726875014` (idx 3312), median `0.021240848183831963`, min positive t `2.9870729879290338e-5` (idx 1240). Min exact LDL pivot `3.692122876991411e-05` (idx 1240), max `0.38633413774752806` (idx 3312), all match the report.
- Sample: reproduced the seeded (`default_rng(20261217)`) selection for k=6–20 exactly (8 per k, 5 at k=19, 1 at k=20 → 110); `sample_faces.npz`/`certs_sample.npz` agree. Saved data: all 110 status 0, 84 positive / 26 nonpositive / 0 vacuous; `ratify_sample.npy` has 84 rows, all `D=1e5`; min exact sample pivot `0.0002480282150704158` at sample index 27 (k=9, face `[0,4,5,20,22,24,27,35,36]`), matching the report. All `c` arrays checked nonnegative (minimum 0).

### 4.2 Exact rational CP spot-checks

Using the exact `Q_I,C_I` builder, for the selected indices I rounded the saved `c` at its reported `D=1e5`, formed `P=Q_I - Σ_{a≤b} c_ab sym(l_a l_b^T)` in `Fraction` arithmetic, and ran exact rational LDL on all 29 pivots. Results (all `ok=True`, reported min pivot reproduced bit-for-bit):

| set / index | k | face I | `nz c` | min LDL pivot |
|---|---:|---|---:|---:|
| k5 0 | 5 | [0,4,5,7,9] | 239 | 0.006257980309076109 |
| k5 1000 | 5 | [0,5,16,20,44] | 274 | 0.025633177538786647 |
| k5 1240 | 5 | [0,7,9,16,22] | 268 | 3.692122876991411e-05 |
| k5 2000 | 5 | [0,9,31,36,44] | 205 | 0.012508945766158932 |
| k5 3312 | 5 | [4,16,17,23,24] | 854 | 0.38633413774752806 |
| k5 3875 | 5 | [16,20,27,44,45] | 490 | 0.03163622525010212 |
| sample 0 | 6 | [5,7,9,17,24,27] | 258 | 0.038291237120932145 |
| sample 27 | 9 | [0,4,5,20,22,24,27,35,36] | 204 | 0.0002480282150704158 |
| sample 58 | 13 | [0,4,5,7,16,17,20,23,27,33,35,44,45] | 250 | 0.0627048968805835 |
| sample 109 | 20 | all 20 S20 elements | 62 | 0.12303888583377323 |

### 4.3 Coverage arithmetic

With the W3 k≤4 baseline accepted as given (1,565 orbits / 6,195 faces): W4-FCOVER k=5 adds 3,843 orbits / 15,372 faces → `5,408 / 262,415 = 2.0608578%` orbits and `21,567 / 1,048,575 = 2.0567914%` faces; open = `257,007` orbits / `1,027,008` faces; full-k5 ceiling `5,441` orbits / `21,699` faces = 2.0734333%. Adding W4-SOS3's 11 orbits / 44 faces (disjoint by k) gives the merged total `5,419 / 21,611` = 2.0650496% / 2.0609875%; open `256,996` orbits. All arithmetic matches WAVE4_INTEGRATION.

Scope: I did not rerun the 3,876 CP SDPs or the 33 nonpositive cases; the census counts are from the saved status/t/feasibility arrays and exact rationalisation rows, with orbit enumeration and sample selection independently reproduced and the rational certificates spot-checked above. The pending SOS-3 batch values for the 59 failures were not audited.

---

## 5. Reproduction and status

- Independent scripts on wick in `/tmp/w4verify/`: `verify_c1n3.py`, `c1n3_spectral.py`, `c1n3_ladder.py`, `c1n3_table60.py`, `b4_psd.py`, `b4_bound.py`, `b4_ldl.py`, `b4_struct.py`, `b4_struct2.py`, `b4_coeff.py`, `sos3_verify.py`, `sos3_counts.py`, `fcov_inspect.py`, `fcov_counts.py`, `fcov_verify.py`, `misc.py`.
- All checks ran with `CUDA_VISIBLE_DEVICES=` and CPU-only numeric linear algebra; exact checks used Python `Fraction` (and FLINT for the independent fflu cross-check). No repository file other than this report was written; no commit.
- Stated scope is sufficient for the four requested verification items. No corridor movement or admission is implied; `C1>=0`, `L-CONIC-1`, `G2`, and the B4 lower bound remain open.

*End of WAVE4_VERIFY.md — task-43, tree-bba8c42c2ad1a828, seat w4-verifier. No commit.*
