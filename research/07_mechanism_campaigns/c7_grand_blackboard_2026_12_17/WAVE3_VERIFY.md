# Wave 3 independent verification report

**Verifier:** w3-verifier (independent Wave-3 Verification Lead)  
**Timeline:** tree-bba8c42c2ad1a828 / task w3-verify  
**Shared task:** task-35 (claimed; completion follows this report)  
**Date:** 2026-12-17  
**Scope:** replay the W3-C1SP new n=3 support-73 KKT candidate; independently audit the W3-B4 B4 structure and b4 bracket; spot-check W3-G2F exact |I|≤4 certificates.  
**Hygiene:** only this file was written in the repository; no commit. All compute was CPU-only on `ssh wick` (`CUDA_VISIBLE_DEVICES=`, OMP_NUM_THREADS≤4). Verification scripts live on wick in `/tmp/w3verify/`; no author code was imported for the independent checks (only the saved data/certificate arrays were read).  
**No corridor claim and no admission.**

## 0. Verdict summary

| item | verdict | independent result |
|---|---|---|
| W3-C1SP new n3 support-73 KKT candidate | **PASS** (numerical replay) | support 73 reproduced; KKT system solve gives `m=0.028594941714458227`, on-support residual `6.9e-18`, off-support slack `1.300022e-5`, C1 `0.26001549693268`>0, Φ `2.01290669531616`; FISTA seed-12345 rerun also reproduces index 221 with the same 73-support |
| W3-B4 structure | **PASS** (exact replay) | `I_4` size 2321, 31 vertex orbits, 9514 non-diagonal pair orbits (9545 incl. diagonal), shift-reduced `C=3665`, eq/edge/ineq = 31/474/16924 all independently reconstructed |
| W3-B4 b4 bracket | **PASS** (numerical, not exact) | primal `119.53670990742003`; dual-verified upper end `119.53671221330174`; bracket gap `2.3059e-6`; b4^{1/4}=`3.306551753366279`, rho4=`0.9866656702191557` |
| W3-G2F exact face-size ≤4 certificates | **PASS on spot-check** | 15 rational conic-product reps (5 per k=2,3,4, incl. all three k-worst pivots) re-derived in exact Fraction arithmetic: all 29 LDL pivots >0, min pivots match to the last float digit; all 5 vacuous faces independently given exact rational Farkas certificates |
| W3-G2F full k=2–4 census | not independently replayed | metadata inspected only: 47/284/1224 certified, 3/1/1 vacuous, 0 fail; 1565 orbits total |

Minor errata found (none changes a verdict): W3-C1SP §2.3 `C_2..C_5` for the new point are off by ~1e-7 from recomputation (the author's own `w3stats.stats` gives the recomputed values); the W3-C1SP appendix weights print to 12 digits and sum to 1+3.98e-13, not exactly 1; W3-B4's quoted primal min-eigenvalue/edge residual mix the stage-2 and stage-4 primal vectors (both have the same objective). See §4.

---

## 1. W3-C1SP — replay of the new n=3 support-73 KKT candidate: PASS

### 1.1 Independent setup

- Built `A(C7)` and `W1 = I + 0.6 A(C7)`, `W = W1 ⊗ W1 ⊗ W1` (343 states). As a cross-check I independently built `W_xy = 0.6^{#adjacent coordinates}` from coordinates; `max|W-W_coord| = 2.8e-17`. The adjacency-count matrix `a(x,y)=#{i:x_i~y_i}` was also built from coordinates.
- Read the 73 support indices and the 73 printed weights from W3_C1SP Appendix A. The 12-significant-digit weights sum to `1.000000000000398` (not `1.0000000000000002` as printed in the appendix). Normalizing the printed weights by their sum reproduces every reported statistic to printing precision; I also solved the exact KKT linear system on the support (`W_SS p = λ 1`) and obtained a point matching the printed weights to `4.98e-14`.

### 1.2 Replayed candidate

| quantity | W3-C1SP | independent replay |
|---|---:|---:|
| support size | 73 | 73; all 73 weights >0, min `1.940315816e-4` |
| `m` | 0.0285949417144582 | **0.028594941714458227** (KKT solve); 0.028594941714458248 from FISTA index 221 before refinement |
| on-support KKT residual | 2.1e-17 | **6.94e-18** (KKT solve); 1.9e-10 before refinement |
| min off-support slack | 1.3000e-5 | **1.3000220438e-5** |
| E | 0.47152813016614825 | 0.4715281301661484 |
| Vh | — | 0.16103050042272535 |
| Var_q(a) | — | 0.6529730710898975 |
| Var_r | — | 0.533573634078552 |
| Θ | 0.1406160599215327 | 0.14061605992153237 |
| **C1** | 0.26001549693267734 | **0.2600154969326768** |
| Φ | 2.012906695316123 | 2.0129066953161554 |
| Φ−E | 1.5413785651499747 | 1.541378565150007 |
| Δ | 0.16238410171042247 | 0.16238410171042203 |
| Λ | 0.15717604338871607 | 0.15717604338871613 |
| F_s(Λ) | 0.463613885... | 0.463613885671157 |
| slack `F_s(Λ)−Δ` | 0.3012297839607344 | 0.30122978396073496 |
| C1−E/3 (diagnostic only) | 0.102839454 | 0.102839453543961 |

Also verified: `C1 = Θ + E_q[(h(X)−h(Y))²]` and `C1 = 2<u,(2I−K)u>_p − (Var_q(a)−E)` agree with the direct `2Vh+E−Var_r` value to ≤4e-16. Positivity: `W_SS` is positive definite with minimum eigenvalue `0.010984420305672581`; the p-weighted tangent response kernel has minimum eigenvalue `λ_min = 0.00112078400245`, so the tangent Hessian minimum eigenvalue is `m λ_min = 3.204875e-5>0`. Thus the candidate is a strict local KKT point on this support (not a global certificate).

### 1.3 Procedure and branch comparison

- Replayed the reported 300-start FISTA scan (`seed=12345`, 150 Dirichlet + 150 random-support starts, 10000 iterations, step `1/(1+2s)^n`, exact simplex projection). The argmin over the 300 starts is **index 221**, with `m=0.028594941714458248`, support exactly the 73 appendix indices and no other positive entries; after 10000 iterations its on-support KKT residual is `1.91e-10` and off-support slack `1.3000225e-5`. A KKT solve on that support gives the refined numbers above. This confirms the stated discovery procedure.
- Recorded branches checked from the saved files: the n=3 grid block at .60 has `m=0.028623457180163615`, support 100; the stored 33-code has `m=0.028604639494582744`, support 66; the new support-73 candidate is lower than both. The n=4 grid point equals `p2⊗p2` to `1.05e-12`.

### 1.4 Minor erratum in W3-C1SP §2.3 (C_m ladder)

For the new support-73 point the table's `C_2,C_3,C_4,C_5` are `0.354485126, 0.432962854, 0.499836140, 0.557964230`. Independent direct computation (and the author's own `w3stats.stats` run on the exact point) gives `C_2=0.3544849885607`, `C_3=0.4329626862184`, `C_4=0.4998359425642`, `C_5=0.5579640047466`; `C_1=0.2600154969327` agrees. Differences are ~1.4e-7 to 2.3e-7 and are a table transcription/implementation slip only; the ladder is still positive and increasing to Φ. Recommend correcting that row.

---

## 2. W3-B4 — B4 structure and b4 bracket: PASS

### 2.1 Structure (exact, independent replay)

| quantity | W3-B4 | independent replay |
|---|---:|---:|
| state set `I_4` | 2321 | **2321** = 7^4−3^4+1 (enumerated from `{0}∪{max_i lee(x_i)≥2}`) |
| B4 order | 384 | 384 signed coordinate permutations |
| vertex orbits | 31 | **31** (Burnside mean `fix(g)=11904/384`; also direct canonicalization gives 31) |
| pair orbits (distinct unordered) | 9514 | **9514** — Burnside mean `[fix(g)(fix(g)−1)/2 + (fix(g²)−fix(g))/2]` over all 384 g; `Σ_g fix(g²)=186624` used in the cross-check |
| pair classes incl. 31 diagonal orbits | 9545 | **9545**; saved pair array has values 0..9544, symmetric, diagonal all assigned |
| shift-reduced variables `C` | 3665 | **3665** (independent union-find over translation/negation relations on the 9545 pair classes) |
| equality pairs / edge classes / triangle triples | 31 / 474 / 16924 | **31 / 474 / 16924**, and the independently generated sets are exactly equal to the stored `O4` sets (adjacency matrix has 181440 directed entries, i.e. 90,720 unordered edges) |
| irreps | dims `[1,3,8,6,2,3,8,1,4,6,6,6,4,4,4,3,2,1,3,1]`, mults `[31,15,32,30,6,3,58,1,4,35,18,57,56,12,38,15,19,14,42,0]` | same saved data; sums checked: Σd²=384, Σm=486, Σm²=18604, Σdm=2321, Σm(m+1)/2=9545 |

Slice reduction audited on a random B4-invariant symmetric M built from random pair-orbit coefficients: for each of the 19 nonzero blocks the spectrum of the full isotypic block `U_λ^T M U_λ` equals each eigenvalue of the slice block `W_λ^T M W_λ` repeated `d_λ` times, max spectral error `2.15e-12`; `U` and `W` orthonormality residuals ≤`8.8e-13`. Also `compmat` is constant on pair orbits. Hence the slice-reduced PSD formulation is equivalent to the full isotypic-block SDP for invariant M.

### 2.2 Primal and dual bracket (rebuilt canonical SDP data)

I rebuilt the CVXPY/CLARABEL canonical data from the saved slice bases and shift structure: `A` shape `(64487,3665)`, nnz `33,984,662`; cone dims zero 505, nonnegative 54437, 19 PSD blocks `[31,15,32,30,6,3,58,1,4,35,18,57,56,12,38,15,19,14,42]`; `c = −cvec` exactly. The rebuilt data reproduces the reported stage-4 residual `max|Ax+s−b| = 1.26477e-9`.

| quantity | value |
|---|---:|
| primal objective `1+Σ_{i≥1} z_{0i}` | **119.53670990742003** (exact match) |
| dual upper end `1+b^T y` | **119.53671221330174** (report: 119.53671221330139; 4e-13 rounding difference on rebuilding data) |
| **bracket / gap** | **[119.53670990742003, 119.53671221330174]**, gap **2.3059e-6** |
| primal min `z` | −3.764575e-10 |
| equality (nontrivial) max violation | 1.756e-11 |
| edge max abs(z) | 2.690e-11 (min −2.690e-11) |
| triangle ineq1/2 max violation | 2.2198e-10 |
| triangle ineq3 min | −1.474e-13 |
| min slice-block eigenvalue (`W^T M W`) | −7.033e-10 |
| dual residual max abs(A^T y+c) | 1.3816e-8 |
| min nonnegative-cone dual | 6.2512e-11 ≥ 0 |
| min PSD-block eigenvalue of dual | **4.576e-11 ≥ 0** |

The dual PSD blocks were unpacked with Clarabel's **column-major upper-triangular `√2` convention**; a 3×3 probe confirmed this convention (the coefficient sits at column-major position `(0,2)`). Using the row-major triangle ordering instead gives spurious negative eigenvalues (`−114.96`), which explains the negative values printed in the stage-4 log; the correct column-major reconstruction is PSD. The dual certificate is approximate (not rational): dual residual 1.38e-8 and PSD min 4.58e-11 are consistent with `AlmostSolved`/primal-dual gap 2.31e-6.

Derived values reproduce: `b4^{1/4}=3.306551753366279` (dual root `3.306551769312253`), `θ=3.317667207394096`, `θ^4=121.15219320529195`, `ρ4=0.9866656702191557`, `1−ρ4=0.013334329780844`, `4(1−ρ4)=0.0533373191234`, `θ^4−b4=1.6154832978719185`, `b4/C23^4=1.0598605876`, window position `0.64969` of `[116.541,121.152]`. Therefore the pre-registered numeric pass/theta-tightness statements hold and there is **no corridor move**; no exact certificate is claimed.

Bookkeeping note: the report's primal `minz` −3.7646e-10 and equality residual 1.756e-11 are from the stage-4 saved vector (`x4_stage4`), while its block min eigen −6.78e-9 and edge max 1.77e-11 are from the earlier stage-2 vector (`z4_clarabel`). Both have the same objective 119.53670990742003. The stage-4 vector's own slice min eigen is −7.03e-10 (we report it above).

---

## 3. W3-G2F — spot-check of exact |I|≤4 certificates: PASS

### 3.1 Metadata

- `certs_k2.npz`: 50 reps; 47 feasible (CLARABEL status 0), 3 vacuous; `t` range [0.0286864774, 0.6074942989]. `ratify_k2.npy`: 47 exact-ok, 3 vacuous, 0 fail, all D=1e5.
- `certs_k3.npz`: 285 reps; 284 feasible, 1 vacuous; `t` range [0.0102535874, 0.4966259013]. `ratify_k3.npy`: 284 ok, 1 vacuous, 0 fail, all D=1e5.
- `certs_k4.npz`: 1225 reps; 1224 feasible, 1 vacuous; `t` range [0.0016736211, 0.4017383161]. `ratify_k4.npy`: 1224 ok, 1 vacuous, 0 fail, all D=1e5.
- Totals: 1565 exact orbits = 5 singleton (W2) + 50 + 285 + 1225; all 6,195 faces of sizes 1–4; the 262,415-orbit total leaves 260,850. Lowest-min-pivot rows reproduce: k=2 `[9,18]` 0.03409513231284, k=3 `[9,44,45]` 0.01323959458879, k=4 `[9,31,44,45]` 0.002041617174446668 (419-bit numerator / 428-bit denominator).

### 3.2 Independent exact rational conic-product checks

I independently rebuilt `W_2` from the coordinate definition, solved `W_SS u = 1` exactly in `Fraction` arithmetic, and confirmed `m = 143104/1534511`. For each selected face I, I built `A`, solved `A_JJ X = A_JK` exactly, formed the exact `Q_I` and `C_I`, built `P_I = Q_I − Σ c_ab sym(l_a l_b^T)` using the saved rounded integer coefficients (`D=10^5`, no negative entries occurred for any selected face), and ran an exact fraction LDL on all 29 pivots. Five feasible reps per k were chosen: first, quarter, median, three-quarter, and the minimum-pivot rep.

| k | idx | face I | min exact LDL pivot | `ratify` float |
|---:|---:|---|---:|---:|
| 2 | 0 | [0,4] | 0.10367961961709538 | 0.10367961961709538 |
| 2 | 11 | [0,27] | 0.11414386669321643 | 0.11414386669321643 |
| 2 | 23 | [4,20] | 0.5244768377161473 | 0.5244768377161473 |
| 2 | 36 | [9,23] | 0.10035890031976501 | 0.10035890031976501 |
| 2 | 34 | **[9,18]** | **0.03409513231284007** | 0.03409513231284007 |
| 3 | 0 | [0,4,5] | 0.022761681767504656 | 0.022761681767504656 |
| 3 | 71 | [0,16,36] | 0.061400755799573735 | 0.061400755799573735 |
| 3 | 142 | [0,36,45] | 0.07667467411866594 | 0.07667467411866594 |
| 3 | 213 | [4,22,45] | 0.06129890412259812 | 0.06129890412259812 |
| 3 | 270 | **[9,44,45]** | **0.013239594588789195** | 0.013239594588789195 |
| 4 | 0 | [0,4,5,7] | 0.010710394772483256 | 0.010710394772483256 |
| 4 | 306 | [0,7,18,45] | 0.040449124478172935 | 0.040449124478172935 |
| 4 | 612 | [0,18,23,45] | 0.044807654617535865 | 0.044807654617535865 |
| 4 | 918 | [4,16,18,23] | 0.049078592340319645 | 0.049078592340319645 |
| 4 | 1204 | **[9,31,44,45]** | **0.002041617174446668** | 0.002041617174446668 |

All 15 × 29 LDL pivots are strictly positive; the minimum matches the stored `ratify` float exactly (difference 0.0 printed). This directly reconstructs the sound certificate `Q_I = P_I + Σ c_ab sym(l_a l_b^T)` with `P_I≻0` and `l_a(x)≥0` on `R_I`, hence (F_I) holds for those faces.

### 3.3 Independent exact Farkas vacancies

For all five vacuous reps I rebuilt `C_I` exactly, solved a float LP for `y≥0, C_I^T y ≥ 1` and rounded a rational certificate to `D=10^4` (for `[4,36]` the LP used RHS 1.01), then checked `min_j (C_I^T y)_j ≥ 1` exactly:

| k | idx | face I | exact `min_j(C_I^T y)_j` |
|---:|---:|---|---:|
| 2 | 29 | [4,36] | 1.0099256485 (a valid rational y; report quotes another y with 1.0099981490) |
| 2 | 42 | [16,17] | 1.0055897872 |
| 2 | 44 | [16,24] | 1.0291571445 |
| 3 | 272 | [16,17,23] | 1.0045849408 |
| 4 | 1210 | [16,17,23,24] | 1.0029008945 |

These exact inequalities prove `R_I={0}` for the five faces, so their face conditions are vacuous. (The other four margins agree with the report's printed values to all shown digits.)

Scope limitation: this is a spot-check of 15 feasible + all 5 vacuous reps, not a full independent replay of the other 1,540 k=2–4 representatives; those remain author-verified pending a full grader. I did not audit the SOS-3, DNN, Handelman or counterexample claims.

---

## 4. Notes, discrepancies, and reproduction

- **W3-C1SP §2.3 C_m table** for the new point: recalculated `C_2..C_5` differ from the printed row by ~1e-7 (values in §1.4); `C_0,C_1` agree and positivity/monotonicity is unaffected. This looks like a table transcription slip; the author's `w3stats.stats` on the exact point returns the recalculated values.
- **W3-C1SP Appendix A weight sum**: the printed 12-digit weights sum to `1.000000000000398`; all reported statistics match after normalization (and the exact KKT solve reproduces the point to 5e-14). The stated sum `1.0000000000000002` is consistent with the unrounded internal vector.
- **W3-B4 dual endpoint**: my independently reconstructed canonical data gives `1+b^T y=119.53671221330174` versus reported `119.53671221330139` (4e-13 difference; same order as CVXPY re-canonicalization rounding). The bracket conclusion is unchanged.
- **W3-B4 primal diagnostics bookkeeping**: report mixes stage-2 and stage-4 primal diagnostic values (same objective); see §2.2.
- **W3-G2F**: our `[4,36]` Farkas margin differs from the report's because we found a different valid rational y; both exceed 1.

Reproduction scripts (wick `/tmp/w3verify/`, scratch only): `check_c1.py` (appendix replay), `kkt_solve73.py` (exact-support KKT solve and stats), `replay_fista.py` / `compare221.py` (300-start scan and index-221 comparison), `branch_check.py` (0.60 branch m-values), `b4_structure.py` (geometry/Burnside/union-find), `b4_primal_audit.py` (slice reduction + primal feasibility), `b4_dual_audit.py` (rebuilt CVXPY data + dual feasibility/bracket), `g2f_exact_spot.py` (exact Fraction CP and Farkas checks). All run with `/home/callard/shannon/.venv/bin/python -B -W error` except the B4 dual script, which used `/tmp/w3b4_venv/bin/python -B -W error` (CVXPY 1.9.4 / CLARABEL 0.11.1, matching the author's solver).

**Bottom line:** the three assigned Wave-3 results pass independent replay within their stated numerical/exact scopes: the new n=3 support-73 candidate is a genuine strict local KKT point with C1>0; the B4 structure counts are exact and its numerical bracket is [119.5367099074,119.5367122133]; and the spot-checked |I|≤4 rational F leaves and Farkas vacancies check out exactly. No corridor move is claimed or verified.
