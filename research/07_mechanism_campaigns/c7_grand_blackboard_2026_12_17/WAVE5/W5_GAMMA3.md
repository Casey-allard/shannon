# W5-06 — Gamma3 repair continuation: margin SDP / dual witness / full-H fallback

**Timeline:** tree-bba8c42c2ad1a828 · task w5-gamma3 · **shared task:** task-48 (owner w5-gamma3) · Wave 5 · 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_GAMMA3.md` only. No other repo file modified; no commit.  
**Inputs read:** `WAVE4_INTEGRATION.md` in full (including the W5-06 brief at §6 and O-CH02-REPAIR at §5.2), `WAVE4/W4_GAMMA3.md` in full, `WAVE4_VERIFY.md` scope section, `WAVE2/W2-CH02.md` §§1–3,13, and the wick artifacts `/tmp/w2ch02/*`, `/tmp/w4g3/*`. There is no separate W5-06 brief file; W5-06 is the §6 row of `WAVE4_INTEGRATION.md`.  
**Truth anchor (unchanged, calibration only):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Both `Theta(C7) < vartheta(C7)` and `Theta(C7) = vartheta(C7)` remain open. **No corridor claim; no admission; no ledger/crossref edit.**

---

## 0. BOTTOM LINE

**W5-06 outcome: UNRESOLVED / NOT CERTIFIED.** No exact rational feasible point and no exact rational dual witness were obtained for the corrected row-normalised sparse Gamma3 system at s=3/5. The full H-invariant Gamma3 with parity-3 blocks was not built. Therefore neither the W5-06 PASS condition (exact rational feasible certificate) nor the KILL condition (exact dual witness L with L(P_A)<0) is met; by the W5-06 rule the sparse-subcone membership remains **UNRESOLVED**, and **no KILL is declared**. W2-CH02-4 stays RETRACTED.

| item | status after W5-06 | evidence |
|---|---|---|
| corrected sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | no rational PSD/slack certificate; no rational dual witness |
| exact dual support / active set | **NUMERICAL support, new exact peeling fact** | dual support 2,501 rows, not 2,410; adding the extra 91 rows to the active set keeps complete peeling: 5,079 rows peeled, 0 remaining, 89,812 free columns |
| exact face for PSD exactification | **structural correction to W4 plan** | W4's 115 scalar `U^T B U=0` conditions are necessary but not sufficient for exact rational PSD after rounding; enforce/factor the full linear face `B W=0` (6,040 independent equations, 6,125 raw rows) |
| near-dependency of the approximate exposed face | **NUMERICAL obstruction identified** | for the SCS dual μ, `a·μ ≈ -1.734e-9`; active equalities imply `trace(D_l B)=a·μ < 0`, incompatible with a PSD B on an exact dual face; the restricted active map is nearly singular |
| exact rational feasible point | **NOT OBTAINED** | full-face LSQR and rounding fail PSD/equalities; local eigen/slack repair stalls at ~1e-18 |
| exact rational dual witness | **NOT OBTAINED** | dual feasibility repair lowers violation objective 5.10e-3 -> 5.14e-6 but stalls with 347 negative eigenvalues |
| full H Gamma3 incl. parity-3 | **NOT BUILT / NOT RUN** | fallback remains available; W4 inventory unchanged |
| W5-06 acceptance | **NOT MET** | neither PASS nor KILL condition satisfied |

**One-line result.** W5-06 identifies two concrete structural defects in the W4 exactification plan (the correct 2,501-row active set and the need for the full linear face) and exposes a near-compatibility obstruction in the approximate SCS dual face; no exact certificate, no dual witness and no full-H solve were obtained.

---

## 1. NEW EXACT STRUCTURAL FACTS

### 1.1 Active slack set is 2,501 rows; the 5,079-row active system peels exactly

Let `D_s=diag(osize_r)` and let `μ = D_s λ` be the normalised dual of the row-normalised system `D_s^{-1} A_map y + c = a` (equivalently `A_map y + D_s c = D_s a`). From the stored W2 SCS dual `/tmp/w2ch02/dual_eq_fix3.npy`:

- `μ_r > 1e-9` on **2,501** squarefree rows (not 2,410). All 2,410 rows with `c_r <= 1e-12` are contained in this support; the extra 91 rows have `c_r` from ~1e-12 to 3.37e-12 (max over the support 3.3677e-12).
- With integer `K = rint(8 A_map / 49)` (exact deviation 0.0), take the active equality rows `[nonsq rows; squarefree rows with μ>1e-9]` = 2,578 + 2,501 = **5,079 rows**. Singleton-column peeling removes **all 5,079 rows, 0 remaining**, leaving **89,812 free columns** (`94,891 - 5,079`). This extends W4's 4,988-row peel (2,578 + 2,410) exactly.
- Checked in `/tmp/w5g3/inspect_dual.py` and again inside `/tmp/w5g3/local_repair.py` (`peel 5079 alive 0`). This is an author-exact structural fact independent of any certificate.

Thus the natural active-set face for exactification has dimension 88,851 after face parameterisation (below), not the 89,903 dimension of the W4 4,988-row peel.

### 1.2 Exact PSD face: 115 quadratic scalars are not enough; need the full linear face

W4-GAMMA3 proposed imposing the 115 scalar conditions `U_l^T B_l U_l = 0` (upper triangles of the 5 blocks) and then checking exact PSD. For PSD `B_l` this is equivalent to `B_l U_l=0`, but after rounding a point that satisfies only the 115 scalar constraints the matrix is generally indefinite: the off-diagonal coupling `W^T B_l U_l` is nonzero. Measured from the W4-style face rounding (Q=1e12): the complementary compression had positive minimum eigenvalues 2.92e-7, 1.95e-6, 5.19e-6, 1.36e-6, 2.24e-6, while the full blocks had minimum eigenvalues -1.52e-8, -1.23e-12, -8.07e-12, -4.51e-13, -2.34e-11. Enforcing all 115 scalars by least squares instead gave full min eigenvalues -0.314, -0.0083, -0.035, because the 115 face functions have rank 114 on the active affine space and the system is nearly inconsistent.

Therefore the exact linear face must be imposed: for a rational approximation `W_l` of the dual range (`m_l x r_l`, `r=(5,5,5,5,10)`), require the full matrix cancellation `B_l W_l = 0` (equivalently `W_l^T B_l = 0`). The raw count is Σ m_l r_l = 6,125 rows; using symmetry the independent codimension is Σ (r_l m_l - r_l(r_l-1)/2) = 895+770+770+650+2,955 = **6,040**. This is also the face used in the new S-space parameterisation below.

### 1.3 Sparse complement-coordinate (S-space) model built

With integer `W = rint(1000 U)` and pivot rows chosen from a QR of `W^T`, a sparse nullspace basis `Q_l` (`m_l x d_l`, `d=(176,151,151,127,290)`, 88,851 total variables) was constructed from the pivot equations `W[P,:]^T q_P = -W[q_i,:]^T`. Each `Q_l` column has support at most `r_l+1`; `W^T Q` max residual is ~1e-13 (float). Parameterising `B_l = Q_l S_l Q_l^T` gives exactly PSD blocks for PSD `S_l` and automatically enforces the full face in exact arithmetic (if Q is used exactly).

Using `K = rint(8 A_map/49)` and the normalised active equations, the active map in S coordinates was built as sparse `AS` of shape **5,079 x 88,851**, nnz **10,858,380** (`/tmp/w5g3/AS_w1000.npz`), after verifying that `AS @ s` equals the direct residual `M @ y_face` with `y_face = Q S Q^T` (row/normalisation bookkeeping checked numerically; residual 0.493548 in both).

### 1.4 Near-compatibility obstruction of the approximate exposed face (NUMERICAL)

Reconstructing the dual blocks `D_l` from the W2 SCS dual (`μ=osize·λ`, `D=An^T μ`, `An = D_s^{-1} A_map`) gives `a·μ = -1.7339e-9` (float sum; reported -1.734e-9 in `/tmp/w5g3/check_dualD.py`) and block min eigenvalues -3.0e-11, -1.33e-11, -1.53e-11, -1.17e-11, -5.52e-11. (The CVXPY PSD-dual blocks saved by W2 are slightly cleaner, with min eig -3.9e-13..-1.8e-13; their Frobenius difference from `An^T μ` is ~1e-10, consistent with SCS tolerance.)

For any y satisfying the 5,079 active equalities, `trace(An^T μ, B(y)) = a·μ ≈ -1.73e-9 < 0`. If `W` were the exact range of the dual PSD blocks and `B W=0` exactly with `B PSD`, the same trace would be `0`, a contradiction. Hence the face spanned by the approximate dual eigenvectors is nearly incompatible with the active equalities: the restricted active map `AS` is nearly rank-deficient along the trace functional. This is the underlying reason both W4's face-margin SDP drifted (`t -> 0`) and the exact face solve below is ill-conditioned. It is a numerical obstruction only, not a proof of infeasibility and not a dual witness.

---

## 2. NUMERICAL CONTINUATION RESULTS (all NUMERICAL, none a certificate)

### 2.1 Full active+face LSQR and rounding attempts

- Full system `[5,079 active equalities; 6,125 raw B W=0 rows]` (11,204 x 94,891, nnz 1,694,679): initial residual norm 2.9015e-8; 200 unconstrained LSQR iterations -> 9.8255e-9 (correction norm 5.51e-8); block full min eigenvalues ~-4.3e-10..-9.6e-10, compressed min eigenvalues positive 3.23e-7..5.19e-6; 2,560 inactive-squarefree slacks min -2.40e-11 (1 negative).
- 1,000 unconstrained LSQR iterations reduce residual to 4.75e-11 but the solution norm blows up (`||y||` grows by 338, blocks full min eigenvalues -2,895 / -1,615 / -1,910 / -1,659 / -5,142; inactive slacks min -232.9, 1,247 negative). This confirms the near-nullspace instability; it is not a feasible point.
- In S-space, 200 LSQR iterations on the sparse `AS` starting from the projected boundary point reduce residual norm 0.49355 -> 0.04914 (dx norm 0.759) and do not converge. Random 5,079-column square subsets of `AS` failed sparse LU in 20/20 trials (singular/numerical failure), consistent with the near rank deficiency above.
- W4's 115-scalar face rounding (Q=1e12, ncon=114/115) is not PSD as described in §1.2; it is not pursued further as a certificate route.

### 2.2 Local eigen/slack feasibility search

Directly minimising `F(y)=Σ_l Σ_{λ<0} λ(B_l)^2 + Σ_{c_J<0} c_J^2` over the exact affine active-equation parameterisation:

- active set I=2,501 (5,079 exact equalities): initial F=3.26e-16; L-BFGS-B drops to ~4e-18 at iter 25 and stalls at ~1.2e-18 (gradient ~6e-9) through iter 55; no zero reached.
- nonsquarefree-only equalities (2,578 rows, all 5,061 slacks free): initial F=6.08e-16; drops to ~3.8e-18 by iter 70 and ~1.4e-18 by iter 300; no zero reached.

These runs found no strictly feasible boundary/interior point and no point with all blocks PSD exactly; the plateau is a numerical local-minimum observation, not a proof that no feasible point exists. No strict interior point was found (consistent with W2's margin/interior tests).

### 2.3 Dual witness repair search

Set `μ = osize·λ` (unscaled `a·μ ≈ -1.734e-9`), rescale by a scalar so that the floating constraint is `a·μ ≈ -1` (the scaled objective evaluates -1.00265 due to cancellation in the float sum), and minimise `G(μ)=Σ_blocks Σ_{λ<0} λ(D_l)^2 + Σ_{sq} min(0,μ_r)^2` under that affine constraint (one coordinate eliminated, L-BFGS-B):

- Initial scaled `G=5.1007e-3` (a·μ=-1.00265 by floating scaling).
- After 366 iterations `G=5.1551e-6`; continuation 5 more iterations `G=5.1450e-6`. `a·μ=-1.000066`; `μ_sq min=-3.19e-5`; negative-eigenvalue counts per block 69,59,59,51,109 (347 total), min eigenvalues -6.53e-4, -3.56e-4, -4.39e-4, -2.14e-4, -1.14e-3.
- No feasible dual point and no `a·μ<0` witness were reached. The objective is far above zero, so no exact rationalisation was attempted. This is not a proof that no witness exists.

### 2.4 What about the remaining face/dual options

- Column-pivoted dense QR of the 5,079 x 88,851 `AS` was launched to select an exact pivot set for a rational solve; it did not complete (terminated after ~21 CPU minutes, log `/tmp/w5g3/qr_AS.log` has no QR result) and is not used as evidence.
- Because of §1.4, even a successful exact solve of the `AS S=b` system with `W=rint(1000 U)` is expected to require large `S` (near-singularity), so it would need a PSD check and likely a different exact dual face before becoming a certificate. No rational point was produced.
- Full H-invariant Gamma3 including the 104 parity-3 irreps (58,287 scalar parameters; total 158,239) was **not built**; the fallback remains unrun. Sparse membership is unresolved rather than killed, so the fallback condition was not triggered by an exact dual witness.

---

## 3. STATUS REGISTER / ACCEPTANCE

| ID | status after W5-06 | note |
|---|---|---|
| W5-06 PASS: exact rational feasible certificate | **NOT MET** | no rational feasible point; no exact LDL/slack certificate |
| W5-06 KILL: exact dual witness | **NOT MET** | dual repair stalls at G=5.14e-6; no exact rational L |
| corrected sparse Gamma3 membership at s=3/5 | **UNRESOLVED / NOT CERTIFIED** | numerical boundary persists; exact question open |
| exact active peel with dual support | **author-exact structural** | 5,079 peeled, 0 remaining, 89,812 free |
| full linear face count | **author-exact count** | 6,040 independent scalar equations (6,125 raw rows) |
| S-space active matrix | **author-NUMERICAL** | 5,079 x 88,851, nnz 10,858,380; verified against direct M y residual |
| dual near-compatibility | **NUMERICAL** | a·μ ≈ -1.734e-9; trace obstruction on approximate face |
| full H Gamma3 incl. parity-3 | **NOT BUILT / NOT RUN** | unchanged W4 inventory |
| corridor | **unchanged** | no corridor claim |

No KILL is declared. No exact certificate is declared. No ledger admission, crossref node or commit is produced by this task.

---

## 4. ARTIFACTS / REPRODUCIBILITY (all outside the repo on wick `/tmp/w5g3`)

- `/tmp/w5g3/inspect_state.py` — W2 boundary spectrum/block `U^T B U` and `W^T B W` diagnostics; `/tmp/w5g3/inspect_dual.py` — dual support counts and candidate peels (2,410 vs 2,501).
- `/tmp/w5g3/proto_face.py`, `proto_round.py` — face-gradient construction and W4 115-scalar round tests (documenting the PSD failure of the 115-only scheme).
- `/tmp/w5g3/face_linear.py`, `lsqr_fresh1000.py`, `lsqr_refine.py` — full active+face LSQR runs and residual/norm logs.
- `/tmp/w5g3/build_AS.py`, `AS_w1000.npz`, `face_w1000.pkl`, `s0_w1000.npy`, `beq_active.npy` — sparse S-space model and projected starting point; `sface_lsqr.py`/`s_solve_test.py` for S-space LSQR tests; `qr_AS.py` + `qr_AS.log` for the dense QR launch.
- `/tmp/w5g3/local_repair.py`, `local_repair_all.py`, their logs — eigen/slack local feasibility searches.
- `/tmp/w5g3/dual_repair.py`, `dual_repair2.py`, logs, `dual_repair_mu.npy`, `dual_repair_mu2.npy` — dual witness repair runs.
- `/tmp/w5g3/check_dualD.py` — dual block reconstruction comparison; `/tmp/w5g3/test_smallW.py` — rational-face compression checks.

Only this report was written in the repository; no W4/W3/W2 file was modified; no compiled binary or repo scratch file was left.

---

## 5. WHAT REMAINS (hand-off)

1. **Exactify on the true face, not the approximate SCS face.** The 115-scalar W4 plan must be replaced by the full linear face `B W=0` (or a PSD-safe parameterisation), and the near-compatibility obstruction (§1.4) must be resolved by an exact/refined dual face or by allowing the block onto the trace direction. A rational point must satisfy all 7,639 corrected equations, nonnegative slacks, and exact rational PSD.
2. **If no feasible point:** obtain an exact rational dual witness (λ with D_l(λ) PSD, λ_sq≥0, a·λ<0). The numerical repair in §2.3 is only a starting point; its 347 negative modes at G≈5e-6 are far from an exact witness.
3. **Fallback:** if the sparse subcone is decisively killed (or blocked), construct and run the full H Gamma3 including the 104 parity-3 irreps (58,287 extra scalar parameters; W4 inventory). This was not built in W5-06.
4. Independent verification of any future exact claim remains pending; W5-06 itself reports no exact certificate or corridor movement.

*End of W5-06 — task-48, tree-bba8c42c2ad1a828. No commit.*
