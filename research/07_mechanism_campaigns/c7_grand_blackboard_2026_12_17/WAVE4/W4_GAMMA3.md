# W4-GAMMA3 — W4-05 Gamma3 repair / dual witness (row-normalised sparse Gamma3 at s=3/5)

**Timeline:** tree-bba8c42c2ad1a828 · task w4-gamma3 · **shared task:** task-41 (owner w4-gamma3) · Wave 4 · 2026-12-17  
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_GAMMA3.md`); no other repo file modified; no commit.  
**Inputs read:** `WAVE2/W2-CH02.md` in full (including the erratum banner and §13 post-verifier repair status), `WAVE2/W2_CH02_VERIFY.md` in full, `WAVE3_INTEGRATION.md` in full (§2.2, §4 W4-05, §5 O-CH02-REPAIR), `WAVE2_INTEGRATION.md` (CH-02 entries), and the W2 scratch artifacts under `/tmp/w2ch02` (read only).  
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both `Theta<vartheta` and `Theta=vartheta` remain open. **No corridor claim; no all-n statement; no admission; no ledger/crossref edit.**

---

## 0. BOTTOM LINE

**W4-05 outcome: UNRESOLVED / NOT CERTIFIED — neither an exact rational feasible point nor an exact dual witness was obtained for the corrected row-normalised sparse Gamma3 system at s=3/5.** Therefore the W4-05 acceptance condition (PASS = exact feasible certificate, or FAIL/kill sparse subcone = exact dual witness L with dual cones nonnegative and L(P_A)<0) is **not met**; boundary numerics alone stay UNRESOLVED, exactly as the W4-05 kill criterion says.

| item | status after W4-05 | evidence |
|---|---|---|
| W2-CH02-4 exact certificate and consequence | **RETRACTED (unchanged)** | orbit-summed map vs per-monomial target; no W4 result revives it |
| corrected row-normalised system | **defined and exact-arithmetic verified** | `D_s^{-1} A_map x + c = a`; `V=K*49/8`, K integral exactly (max round err 0); `a` rational from bundle; 7,639 rows (2,578 non-squarefree + 5,061 squarefree) |
| corrected SCS boundary point | **NUMERICAL boundary feasible** | residual max 1.244516170118004e-7; 2,410 slacks <=1e-12; block eigmin -2.95e-9 .. -7.10e-10 |
| exact dual infeasibility witness for sparse subcone | **NOT FOUND** | direct dual feasibility SDP t stayed O(1e-4) around 0 (no t=1 witness); prior near-dual has b.lambda=-1.76e-9, normalised -3.3e-13, tiny cone violations only |
| exact rational feasible point for sparse subcone | **NOT OBTAINED** | rounding+peeling leaves 21 negative slacks (min -7.60e-10) and block eigmin -6.48e-9..-7.09e-10; face-restricted margin SDP only approximately solved (not converged) |
| dual structure of the corrected problem | **NUMERICAL structural finding** | optimal-looking dual blocks have rank 5,5,5,5,10; exact complementarity with primal block nullspaces; lambda_sq support coincides with active zero slacks |
| relative interior of the exposed face | **NUMERICAL support only** | face-restricted margin SDP iterates give t>0 (0.0498 at iter 3250, still not converged) |
| full H-invariant Gamma3 incl. parity-3 blocks | **NOT BUILT / NOT RUN** | fallback not needed yet because sparse subcone was not killed by an exact dual witness; plan recorded in §5 |

**One-line result.** The corrected sparse problem is numerically at best boundary-feasible with a low-rank complementary dual structure; a direct dual-witness SDP gave no positive witness, and a face-restricted margin SDP gave positive `t` trajectory without converging in the time available; no exact rational certificate or exact dual witness was produced. The sparse-subcone membership remains UNRESOLVED.

---

## 1. W2-CH02 FINAL STATUS (read; not re-litigated)

* W2's stored certificate was **RETRACTED** after independent verification: the stored coefficient map is orbit-summed (row r = s_r times the per-monomial coefficient, s_r = G-orbit size), while the target a_r is per-monomial; at y=e_0 the certificate's form gives `B_0[0,0]=a_0/49` instead of `P_{A_{3/5}}(e_0)=a_0`. Equivalently the certificate's orbit total equals a_r instead of s_r a_r on all 7,639 rows. The implication `Gamma3 => COP_49` is sound; the old bundle does not establish the premise.
* **Scaling fix (§13 of W2-CH02):** with `D_s = diag(s_r)`, the corrected system is `D_s^{-1} A_map x + c = a`, equivalently `A_map x + D_s c = D_s a` (squarefree slack columns scaled by s_r). This is a positive row scaling, not a variable relabelling; the old x fails the corrected system on all 7,639 rows.
* **W2 post-verifier repair state (unchanged):** corrected SCS (`A_map x + s c = s a`, eps=1e-8, 1100 iters, 113 s) status optimal, residual max 1.24e-7, c>=0 with cmin 0, block eigmin down to -2.2e-9; exact rationalisation from that boundary point gives 2,578/2,578 equalities exact but 804 slacks <=0 (min -1.82e-9) and eigmin ~ -5.7e-9..-7.1e-10; finer grid 1e-15 does not remove them; interior/margin tests did not find a strict interior point and no dual witness was obtained.
* **W2/W3 surviving items used here:** (i) exact H-multiplicity block table: 5 parity-1 blocks of sizes `[181,156,156,132,300]` (94,891 symmetric block entries) plus parity-5 scalar sector 5,061, total 99,952 variables; (ii) exact 7,639 = 2,578 + 5,061 row split, all 5,061 squarefree rows have support size 5; (iii) target coefficients a from the bundle are exact rationals (2,908 negative, all squarefree; range -11.1908..37.7692); (iv) F3 arithmetic 181/2397/5061 unaffected.
* **W3/W4 status:** W3 did no Gamma3 work; this task is the first W4 attempt. No repo file of W2/W3 was modified by W4-GAMMA3.

---

## 2. EXACT DATA OF THE CORRECTED SYSTEM (verified)

* Map: `map_parity1.npz` has 7,639 rows x 94,891 block columns, 492,073 nonzeros. Exact integer scaling checked: `V = K * 49/8` with `K = rint(8V/49)` integral, max deviation **0.0** (all entries are exact multiples of 49/8).
* Orbit sizes: `s_r in {49,98,196,392}` with histogram 7/33/575/7024, sum 2,869,685 = C(53,5). Row 0 check reproduced: row 0 has a single entry V=49 and the corrected target is a_0 (not a_0/49).
* Target: `a_num/a_den` from `W2-CH02_exact_certificate.pkl.gz` agree with target_a.npy to 7.6e-15 (floats). Exact rational values used for all exact-arithmetic steps: a_den takes values including 38,362,775; 76,725,550; 153,451,100; 230,176,650; 460,353,300; 920,706,600.
* Corrected unknown vector: y (94,891 upper-triangular block entries, blocks in order 181,156,156,132,300, i-major upper triangle) and c (5,061 squarefree slacks, aligned with sqrows). Row equations: non-squarefree rows `sum_c A_map[r,c] y_c = s_r a_r`; squarefree rows `sum_c A_map[r,c] y_c + s_r c_r = s_r a_r`. Equivalently normalized form `sum_c (A_map[r,c]/s_r) y_c + c_r = a_r` on squarefree rows.
* Exact row count check: 2,578 non-squarefree rows + 5,061 squarefree rows = 7,639. The 2,578-row non-squarefree block has the W2 singleton-column peeling property (all 2,578 peeled). **New in W4:** adding the 2,410 squarefree rows whose corrected SCS slack is <=1e-12 (active set I) still peels completely: **4,988 rows peeled, 0 remaining** in 0.86 s (using the integer K map). This extends W2's 2,578-row peel and is an exact structural fact, independent of any certificate.

---

## 3. NUMERICAL STATE OF THE CORRECTED SPARSE SDP AT s=3/5

### 3.1 Reproduced boundary point (W2 scratch, wick `/tmp/w2ch02`)

`solve_sdp_fix3_dual.py` (SCS eps=1e-8, 30k iters, wick 32 cores): max |A_scaled x - b| = **1.244516170118004e-7**; c distribution: 2,410 entries <=1e-12, 2,510 <=1e-9, 2,697 <=1e-6, c_max = 74.65905723; block eigenvalues:

| block | m | eigmin | eigmax | #eig<1e-6 |
|---|---:|---:|---:|---:|
| 0 | 181 | -2.24630880884253e-9 | 1101.442817116253 | 6 |
| 1 | 156 | -1.5173992120920408e-9 | 711.7686610652465 | 5 |
| 2 | 156 | -2.097541277101682e-9 | 1093.4878882771723 | 5 |
| 3 | 132 | -7.095879346576661e-10 | 371.31577196413934 | 5 |
| 4 | 300 | -2.952591270320488e-9 | 1036.1380302730972 | 10 |

This is a boundary point to numerical accuracy, not a certificate (negative eigmin and negative slacks at ~1e-9).

### 3.2 Direct dual-witness SDP (new)

Normalized dual feasibility: find lambda in R^7,639 such that `D_l(lambda) >= 0` (5 blocks built from `(A_norm^T lambda)` upper entries: diagonal same, off-diagonal half) and `lambda_r >= 0` on squarefree rows, with a.lambda < 0 (witness). To avoid the homogeneous ray use the bounded formulation `maximize t s.t. D_l(lambda)>=0, lambda_sq>=0, t <= -a.lambda, t<=1` (t=1 iff a scaled witness exists; t=0 when the primal is feasible). CVXPY -> SCS: variables n=7,640; constraints m=99,954 (l=5,063; s=94,891 in 5 PSD blocks); nnz(A)=504,775; eps=1e-9, max_iters=50k.

* Trajectory (SCS objective `-t`, so `t = -obj`): iter 250 t=0.999; iter 500 t=2.71e-5; 750 t=1.18e-7; 1000 t=1.66e-7; 1250 t=3.07e-7; 1500 t=9.79e-6; 1750 t=5.56e-5; 2000 t=-2.04e-4; 2250 t=2.45e-4. Residuals stayed O(1) in the oscillatory phase; the run was stopped at ~2250 iterations to free CPU for the face SDP.
* **No t=1 witness was reached**; the bounded objective hovered within ~2e-4 of 0 (solver noise level), i.e. no dual infeasibility witness was obtained. The primal branch did reach ~0 (t~1e-7) early, consistent with primal feasibility, but with residual not converged this is not a certificate either.

### 3.3 Low-rank dual structure of the near-optimal dual (new)

The cvxpy dual returned by the corrected-primal SCS solve (`dual_eq_fix3.npy`, `dual_psd_fix3.pkl`) has:

* objective `b.lambda = -1.7603269952815026e-9` (with b=s*a); normalized dual `lambda_norm = s*lambda` gives `a.lambda_norm = -1.7580532585270703e-9`; normalization `sum trace(D_l) + sum lambda_norm_sq = 661.87878 + 4604.72213 = 5266.60091` gives normalized ratio **-3.338e-13**. So the near-dual is at objective ~0 (the dual optimum if primal feasible), not a useful witness.
* Cone violations are tiny: `min lambda_sq = -1.16085e-12`; block eigmins of D_l: -3.87e-13, -3.64e-13, -1.77e-13, -1.82e-13, -3.89e-13 (all numerical zero).
* **D_l ranks are 5,5,5,5,10** (threshold 1e-8): top eigenvalues block0 [141.45,15.93,5.97,2.58,0.338], block1 [18.79,10.72,2.38,0.935,0.298], block2 [14.50,12.65,2.85,0.869,0.219], block3 [58.96,8.86,1.575,1.170,0.152], block4 [139.24,135.52,25.45,20.69,15.09,12.58,6.56,3.63,1.18,0.758]; the remaining eigenvalues are <=~4e-13.
* **Exact complementarity (numerical):** the small-eigenvalue subspaces of the primal blocks coincide with the range of D_l: overlap singular values [1,1,1,1,1] (blocks0-3) and ten 1's (block4); `max|B_l D_l|` = 1.45e-7, 8.17e-9, 9.72e-9, 1.22e-8, 7.26e-8. So the primal point sits on the dual-exposed face: range(B_l) subset ker(D_l), nullity 5/5/5/5/10.
* **Slack complementarity:** of 5,061 squarefree rows, 2,501 have lambda_norm > 1e-9; 2,410 have c<=1e-12; intersection 2,410 (every zero slack has a positive multiplier), no row has both lambda>1e-9 and c>1e-9; max c among lambda-positive rows is 3.37e-12. `sum lambda_norm_sq*c = 1.713e-9` and `sum tr(D_l B_l) ~ O(1e-8)`. This identifies the active set I (2,410 rows) and the exposed block faces U_l = range(D_l) (dims r_l=5,5,5,5,10).

---

## 4. EXACT RATIONALISATION ATTEMPTS (not completed)

### 4.1 Exact peeling + rounding from the boundary point (new trial)

* Built the combined exact integer-K submatrix of the 2,578 non-squarefree rows plus the 2,410 active squarefree rows: singleton-column peeling removes all **4,988 rows, 0 remaining** (0.86 s). So the equalities are exactly solvable by choosing free y values rationally and back-substituting the 4,988 pivots (exact Fraction arithmetic; back-substitution ~1 s).
* Trial rounding: set all 89,903 free y entries to `round(y_* 10^12)/10^12` from the W2 corrected SCS point and back-substituted exactly. Result: 21 squarefree slacks become negative (min **-7.6009375e-10**); block eigmin **-6.480679e-9, -1.517569e-9, -2.080119e-9, -7.092942e-10, -3.027706e-9** (2-6 negative eigenvalues per block). Not a certificate; confirms the boundary rounding problem.

### 4.2 Face-restricted margin SDP (new; numerically positive, not converged)

Using the exposed face from §3.3: fix `c_I=0` on I (2,410 rows), impose `U_l^T B_l U_l = 0` (equivalently, for PSD B_l, range in U_l^perp), and maximize a relative-interior margin `t` with `B_l - t (I - U_l U_l^T) >= 0`, `c_J >= t` (J = 2,651 complement of I), `A x = b`. Built via CVXPY/SCS on wick: n=99,953 variables; m=107,791 constraints (z=10,249 [7,639 equalities + 200 scalar U^T B U entries + 2,410 c_I=0]; l=2,651; s=94,891 in 5 PSD blocks); nnz(A)=6,453,153. (An earlier variant imposing the full matrix equality B U=0 with 16,174 zero rows stalled before iteration 0 and was killed; the 200-scalar version is the one reported.)

| iter | pri res | dua res | gap | t |
|---:|---:|---:|---:|---:|
| 0 | 1.48e4 | 5.28e3 | 7.55e5 | 3.77e5 |
| 250 | 1.52e1 | 1.39e-3 | 7.18e-1 | 1.01 |
| 500 | 3.97 | 6.44e-4 | 2.64e-1 | 0.446 |
| 750 | 1.43 | 1.08e-4 | 1.75e-1 | 0.274 |
| 1000 | 0.731 | 3.70e-4 | 1.45e-1 | 0.201 |
| 1250 | 0.363 | 2.18e-4 | 1.15e-1 | 0.152 |
| 1500 | 0.341 | 2.07e-4 | 9.70e-2 | 0.120 |
| 1750 | 0.235 | 2.53e-4 | 8.02e-2 | 0.0981 |
| 2000 | 0.142 | 8.62e-5 | 6.45e-2 | 0.0815 |
| 2250 | 0.0404 | 3.10e-5 | 5.34e-2 | 0.0701 |
| 2500 | 0.0698 | 3.06e-5 | 4.71e-2 | 0.0626 |
| 2750 | 0.0216 | 2.78e-5 | 4.09e-2 | 0.0563 |
| 3000 | 0.471 | 1.31e-4 | 6.18e-2 | 0.0600 |
| 3250 | 0.0881 | 8.67e-5 | 5.31e-2 | 0.0498 |

**Status:** the SCS run was still running and not converged when the lead's status check asked for this report (stopped at iter 3250, t=0.0498 positive but pri res 0.088). The persistent positivity of t over the later iterates is **numerical support** that the exposed face has nonempty relative interior; it is not a proof and not a feasible point. No y face point was saved from this run (CVXPY only returns on termination), so exact rounding of a relative-interior point was not performed. A local warm-start staged attempt gave stage-1 t=-1.857 vs wick's iter-250 t=1.01 (different warm-start/SCS path) and was not used as evidence.

### 4.3 Exact-rationalisation pipeline prepared (not executed)

* With a face-interior numerical point, the planned exact step is: peel the 4,988 rows exactly; set the 89,903 free y values to rationals; impose the 115 independent face scalars `u_k^T B_l u_l=0` using rational `U_rat = round(U*10^9)/10^9`; choose 115 free variables (QR-pivoted from the adjoint gradient), solve the 115x115 linear system exactly, update, recompute y exactly, define the 2,651 remaining slacks exactly and check PSD exactly by rational symmetric-pivot LDL. A rational point in the relative interior of a rational face would then give A_{3/5} in the sparse H-invariant Gamma3 subcone exactly.
* Prototype pieces timed on wick: exact face form evaluation (115 scalars, integer-scaled U, nnz 3,229,365) 10.6 s; numerical adjoint gradient G (115 x 89,903) built in 19 s, singular values 0.6549..26.81 (well conditioned); exact homogeneous column solves for selected free variables 0.07-0.095 s each. These are prepared; the exactification was **not run** because no converged face-interior point was obtained.

---

## 5. FULL H-INVARIANT Gamma3 FALLBACK INCLUDING PARITY-3 (NOT RUN)

* Fallback was not triggered because the sparse subcone was not killed by an exact dual witness (W4-05 says fallback only after sparse repair fails/unresolved; the sparse cone is unresolved, not killed). **No full H Gamma3 SDP was built or solved.**
* Block inventory from W2-CH02 §2.2 (exact): parity-3 dim 902,776 = 18,424*49; 104 H-irreps: 34 orbits with trivial stabilizer (H-irrep dim 392, multiplicity 49), 20 C2 orbits with multiplicities (28,21) (40 irreps dim 196), 3 C2 orbits (25,24) (6 irreps dim 196), 6 V4 orbits (16,12,12,9) (24 irreps dim 98); sum m^2=113,487, sum m(m+1)/2=58,287. Full H-invariant cone: parity-1 94,891 + parity-3 58,287 + parity-5 5,061 = 158,239 scalar parameters; 7,639 coefficient rows; 5,170 H-irreps in total.
* To build parity-3 one would need the induced-character basis U_chi for each 3-subset orbit stabilizer (trivial/C2/V4), the map from block entries to the 7,639 G-orbit coefficients via induced G-transport, and then a full-H feasibility SDP. This construction was not implemented in W4-05.

---

## 6. STATUS REGISTER / ACCEPTANCE

| ID | status after W4-05 | note |
|---|---|---|
| W4-05 acceptance PASS (exact feasible point) | **NOT MET** | no rational PSD/slack certificate |
| W4-05 acceptance FAIL/kill sparse subcone (exact dual witness) | **NOT MET** | no exact L with L(P_A)<0; dual SDP t did not reach 1 |
| corrected sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | numeric boundary feasible, exposed-face interior positively supported numerically; exact status open |
| exact H-multiplicity block table, F3 arithmetic | unchanged from W2 | not re-derived here beyond use |
| W2-CH02-4 and old consequence | RETRACTED | unchanged |
| full H Gamma3 incl parity-3 | NOT BUILT | fallback pending an exact decision on sparse subcone |
| corridor | unchanged | no corridor claim |

No KILL is declared. No exact certificate is declared. No ledger admission, crossref node, or commit is produced by this task.

---

## 7. REPRODUCIBILITY / ARTIFACT PATHS (all outside the repo)

* Data (wick `/tmp/w2ch02`): `map_parity1.npz`, `target_a.npy`, `osize.npy`, `orb_reps.pkl`, `sol_y_fix3.npy`, `sol_c_fix3.npy`, `dual_eq_fix3.npy`, `dual_psd_fix3.pkl`, `solve_sdp_fix3_dual.py`.
* W4 scratch (wick `/tmp/w4g3`): `dual_sdp.py` + `dual_sdp.log` (direct dual-witness SDP), `face2_sdp.py` + `face2_sdp.log` (200-scalar face-restricted margin SDP), `adjoint_proto.py` (`G_proto.npy`, `free_cols.npy`, `G_piv.npy`), `peel_try.py` (4,988-row exact peel + rounding trial), `exactify.py` (prepared rationalisation pipeline), `cert_bundle.pkl.gz` (copy of W2 bundle for a_num/a_den).
* Local `/tmp/w4g3`: `face2_local.log`, `face2_local_staged.log` (local diagnostic runs; not used as evidence).
* No compiled binaries or workspace scratch files were left; the only workspace path written is this report.

## 8. WHAT REMAINS (hand-off)

1. Obtain a converged face-restricted point (or rerun with checkpointed warm-start saving y); then execute §4.3 exactification: exact y from peeling + exact 115x115 face solve + exact rational PSD LDL. If it passes, this yields an exact certificate for `A_{3/5} in Gamma3^{[1,5],H}` (sparse subcone), restoring a repaired finite-n membership claim (s=3/5 only, not all-s, not all-n).
2. If no exact feasible point exists, find an exact rational dual witness (lambda with D_l PSD, lambda_sq>=0, a.lambda<0) by rationalising and exactifying the dual feasibility SDP; that would KILL the sparse subcone only.
3. If the sparse subcone is killed or remains blocked, build the full H-invariant Gamma3 including the 104 parity-3 irreps (58,287 additional parameters) and solve that finite SDP; this is the fallback.
4. Independent verification of any W4-GAMMA3 exact claim is pending; this report is author-level only.
