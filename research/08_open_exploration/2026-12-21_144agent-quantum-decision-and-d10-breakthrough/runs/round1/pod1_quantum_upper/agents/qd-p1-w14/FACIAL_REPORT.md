# FACIAL_REPORT — alternative exact/structural reduction of the m=11 degree-4 K lift

**Agent:** `qd-p1-w14` (Pod 1, quantum upper round 1)
**Tree / task:** `tree-a7e8c2de89848c9d` / `task-35`
**Write scope:** only `runs/round1/pod1_quantum_upper/agents/qd-p1-w14/`
**Model analysed:** the exported m=11 degree-4 clique-localizer `K` lift of the prior
campaign (`lq-p4u-w06/outputs/sdp_export/m11`: 4,957 real variables, 22 realified PSD
blocks, block real dims summing to 771, 19,496 svec rows, 53 equality rows rank 27,
44 inequality rows, objective `min -p` i.e. `max p = τ(A_a)`).
**Status:** computer-assisted exact structural results + numerical facial-reduction
kernels + exact rational optimal diagonal dual. **No `alpha*(C7⊠²) ≤ 10` certificate.**
All float-only items are labelled as such; the exact arithmetic items are labelled exact.

---

## 0. Bottom line

1. **Augmented exact equality system:** the 53 as-built rows can be augmented by 552
   valid zero rows (3 X + 177 E + 372 T zero orbits) and 167 independent valid
   sum-rule rows (`SX` 1, `SE` 54, `ST` 60, `ST2` 52) to a **746-row rank-746 system**
   with **nullspace dimension 4,211** (`4,957 − 746`). Verified over Q by exact
   sparse Fraction RREF, and modulo three primes. Homogeneous (`b = 0`, `x = 0`
   always feasible).
2. **Exact nullspace parameterization** `x = T_aug u` (`T_aug ∈ Q^{4957×4211}`,
   16,962 nonzeros, exact integer numerator/denominator arrays saved; `A_aug T = 0`
   verified exactly mod 3 primes and float residual 0.0). In these coordinates
   `p = u_0` is a single free variable. The equality-eliminated (block-eliminated)
   SDP data `A_red = A T_aug` (19,593 × 4,211, 458,082 nonzeros), `q_red = -e_0`,
   `b` unchanged, are saved.
3. **Facial reduction:** common kernels `K = {v : M(x)v = 0 ∀x ∈ null(A_aug)}`
   computed for all 22 PSD blocks. 53 of 771 real block dimensions are removed
   (718 left); 19,496 → 17,449 svec rows (2,047 saved). 14/22 blocks already have a
   kernel over all variables; 15/22 over the augmented affine hull. This is a
   **modest** reduction, not a dramatic SDP shrink. Kernel vectors are numerical
   (eigenvectors of a Gram matrix; random-nullspace residual ≤ 3.8e-11).
4. **Dual certificate ansatz (decisive negative result):** the LP over **all
   diagonal PSD duals** (771 diagonal block entries + equality multipliers + 44
   inequality multipliers) has optimum **exactly `1/49`** for both the as-built
   53-row and the tightened 746-row models. The optimal dual is trivial and exact:
   **all PSD dual blocks = 0, all equality multipliers = 0, only inequality row
   `Np<=1` active with `λ_1 = 1/49`**; this is exactly the normalization row
   `49 p ≤ 1`. Verified in exact rational arithmetic: `A^T z + q = 0` over Q,
   `λ ≥ 0`, `S_k = 0 ⪰ 0`, dual value `b^T z = 1/49`.
5. **Consequence:** the diagonal/invariant dual ansatz cannot certify `m=11`
   exclusion: its best bound is the trivial `p ≤ 1/49 > 0`. Combined with the
   lead's SCS primal on the tightened model (`p ≈ 0.0204078`, matching dual,
   min PSD eig `-6e-5`; within `3.6e-7` of `1/49 = 0.020408163...`), the max-`p`
   K-lift relaxation appears **feasible with positive `p` at m=11** and saturated
   at its trivial bound. Any dual with objective `< 1/49` must use **non-diagonal
   PSD dual blocks**; a Farkas/`D ≤ 0` certificate for this relaxation cannot exist
   if the primal is genuinely feasible with `p > 0`. **This relaxation does not
   decide `alpha*(C7⊠²) ∈ {10,11}`.** No upper certificate is claimed.

---

## 1. Input model and conventions

Source (read-only): prior campaign
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/`
(`scripts/clique_localizers.py` copied here in `scripts/`; `outputs/sdp_export/m11/{A.npz,b.npy,q.npy,A_eq.npz,A_ineq.npz,block_coefficients_sparse.npz,block_metadata.json}`).

* Variables: 4,957 real = old degree-3 392 (`p, a_0..a_9, b_0..b_9, T3` 371) + `X` 20
  + `E` 1,463 + `T` 3,082. Offsets: old 0, X 392, E 412, T 1875.
* PSD blocks: 22 (12 old + 10 doubled K), real dims summing to 771
  (`[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`), 19,496
  upper-triangle svec rows (√2 off-diagonal scaling, row-major).
* Equalities as built: 53 rows (50 `E_sum` + 3 closed-orbit `b=0`), exact rank 27
  (E_sum rank 24 + 3), nullspace 4,930, all supported on old 392 columns.
* Inequalities: 44 rows `p>=0, Np<=1, S<=p, a0<=S, a_d<=S, b_d<=S, a_d>=0, b_d>=0`.
* Standard conic form: `A x + s = b`, `s ∈ Zero(53) × Nonneg(44) × PSD(22)`,
  objective `min q^T x`, `q = -e_0` (`q[0] = -1`), i.e. `max p = x_0`.
  `b` has two nonzero entries: `b[3444] = 1` (M2_triv constant `(0,0) = 1`) and
  `b[19550] = 1` (inequality row 1, `Np<=1`). Dual: `max -b^T z` s.t.
  `A^T z = -q`, `z ∈ Zero* × Nonneg × PSD`; the implied primal upper bound is
  `D := b^T z` (strong duality: `D* = p*`).

## 2. Augmented exact equalities

Valid identities additional to the as-built 53 rows (all hold for every protocol
`H⪰0, A_i^u⪰0, Σ_u A_i^u = H, A_i^u A_j^v=0` for `i≠j` and `u,v` confusable):

* **Zero-product rows (552):** `M[b,c] = τ(A_b P A_c) = τ(P A_c A_b) = 0` for
  confusable `b,c` with different messages, for `P = H²` (`X`), `H B_0(Q0)` (`T`),
  `B_0(Q0)²` (`E`). 3 X orbits (ids [0,1,4], cols 392,393,396), 177 extra E orbits
  (177 columns), 186 extra T orbits (372 columns). (w06 already excluded the
  `Q0`-specific zeros via `e_zero`/`t_zero` from the parameterization; these are
  the generic ones.)
* **Sum rules from Σ_u A_i^u = H (173 rows, rank 167):**
  * `SX`: for every site `b`, `Σ_{c∈msg j} X[b,c] = τ(A_b H³)` independent of `j`
    → 1 independent row (X is `S_m × Aut` invariant; all `b` give the same row).
  * `SE`: `Σ_{c∈msg j} E[b,c] = τ(A_b B_0² H)` independent of `j` → 56 rows, rank 54.
  * `ST`: `Σ_{c∈msg j} T[b,c] = τ(A_b H B_0 H)` independent of `j` → 60 rows, rank 60.
  * `ST2`: `Σ_{b∈msg i} T[b,c] = τ(H² B_0 A_c)` independent of `i` → 56 rows, rank 52.
    (The analogous first-index sum for `X` is the same row by symmetry; for `E` it
    is the conjugate of an `SE` row.)

| system | rows | rank | nullspace |
|---|---:|---:|---:|
| as built | 53 | 27 | 4,930 |
| + 552 zero rows | 605 | 579 | 4,378 |
| + SX | 606 | 580 | 4,377 |
| + SE | 662 | 634 | 4,323 |
| + ST | 722 | 694 | 4,263 |
| + ST2 (full) | 778 | **746** | **4,211** |

Rank verified mod p = 1,000,003 and 998,244,353 (both 746), and by exact Fraction
RREF. **No further linear identities were derived** beyond these; the 746-row
system is homogeneous so consistent (`x=0`).

### 2.1 Exact RREF / nullspace T_aug

Exact Gauss-Jordan over Q, decomposed by disjoint column families (zero columns
dropped first):

| family | columns after zero drop | nonzero rows used | rank | free | RREF nonzeros |
|---|---:|---:|---:|---:|---:|
| old (0..391) | 392 | 35 (of 53; 18 zero rows) | 27 | 365 | 995 |
| X (392..411) | 17 (20 − 3 zero) | 1 | 1 | 16 | 17 |
| E (412..1874) | 1,286 (1,463 − 177) | 56 | 54 | 1,232 | 3,297 |
| T (1875..4956) | 2,710 (3,082 − 372) | 116 | 112 | 2,598 | 8,636 |
| **total** | | | **746** | **4,211** | |

* Pivot/free counts: old 27/365, X 1/16, E 54/1232, T 112/2598.
* `x_piv = -Σ_free RREF[p, f] x_f`; `T_aug` has the 4,211 free identity entries
  plus 12,751 pivot entries = **16,962 nonzeros** (exact integer num/den after gcd
  normalization; entries are tiny rationals: denominators in {1,2,4,8}, |numerator| ≤ 48, only 805 of 16,962 entries have denominator > 1).
* **Verification:** float `max|A_aug T_aug| = 0.0`; exact integer residual
  `A_aug T_aug ≡ 0 (mod p)` for p = 1,000,003; 998,244,353; 754,974,721.
* Saved: `outputs/augmented_rows_basis.npz` (746×4957 int64 CSR, 12,016 nnz),
  `outputs/augmented_rows_all.npz` (778×4957 int64 CSR, 12,323 nnz),
  `outputs/augmented_rows_labels.json`, `outputs/augmented_rows_meta.npz`,
  `outputs/augmented_nullspace_T_float.npz` (4957×4211 float64 CSR, 16,962 nnz),
  `outputs/augmented_nullspace_exact.npz` (row/col/num/den arrays),
  `outputs/exact_nullspace_report.json`.

## 3. Schur-complement / block elimination of equality-fixed variables

Substituting `x = T_aug u` removes all 746 pivot variables before any conic solve
(`u` has 4,211 free coordinates; `x = 0 ⇔ u = 0`):

* `A_red = A T_aug`: 19,593 × 4,211, **458,082 nonzeros** (from A's true nonzero
  pattern after eliminating explicit zeros; original stored `A.npz` had 749,500
  entries including explicit zeros). The 53 original equality rows become
  identically zero (`max|A_eq T_aug| = 0.0`), as they lie in the augmented span.
* `q_red = T_aug^T q = -e_0` (one nonzero; `p = x_0 = u_0` is the first free
  variable, `p_expression_nnz = 1`).
* `b` unchanged (original `b.npy`).
* Saved: `outputs/A_red_nullspace.npz`, `outputs/q_red.npy`,
  `outputs/b_original.npy`, `outputs/reduced_model_info.json`.
* This is an exact algebraic reformulation of the same SDP (the "Schur complement"
  of the equality block); it reduces variables 4,957 → 4,211 (15.1%) and removes
  all explicit zeros, but does **not** by itself shrink the PSD cones. The PSD
  blocks must be built in the `u` coordinates / restricted to faces as follows.

## 4. Facial reduction: common kernels of the 22 PSD blocks

For each block with realified coefficient matrices `L_j` (`M(x) = const + Σ x_j L_j`,
real symmetric; complex Hermitian blocks are realified as `[[Re,−Im],[Im,Re]]`):

`G = Σ_{j,k} P_{jk} L_j^T L_k = Σ_j L_j^T L_j − Σ_{m,n} C_{mn} U_m^T U_n`,
with `P = I − A_aug^T (A_aug A_aug^T)^{-1} A_aug` the projector on `null(A_aug)`,
`U_m = Σ_j (A_aug)_{mj} L_j`, `C = (A_aug A_aug^T)^{-1}`;
`ker G = {v : M(x)v = 0 ∀x ∈ null(A_aug)}`. Any such `v` lies in the kernel of
every feasible `M(x)`; restricting `M(x)` to `v^⊥` is a valid facial reduction.
`kernel_full` = kernel over all 4,957 variable directions; `kernel_zero` = after
dropping the 552 zero-fixed columns; `kernel_aug` = full 746-row affine hull.
All dimensions are in the realified (real symmetric) basis; for complex blocks a
real kernel of dimension `k` corresponds to a complex kernel of dimension `k/2`.

| block | real dim | k_full | k_zero | k_aug | reduced dim |
|---|---:|---:|---:|---:|---:|
| old:A1_triv | 42 | 6 | 6 | 8 | 34 |
| old:A1_std | 20 | 6 | 6 | 8 | 12 |
| old:A2_triv | 12 | 0 | 0 | 0 | 12 |
| old:A2_std | 6 | 0 | 0 | 0 | 6 |
| old:B1_triv | 24 | 2 | 2 | 2 | 22 |
| old:B1_std | 12 | 2 | 2 | 2 | 10 |
| old:B2_triv | 24 | 2 | 2 | 2 | 22 |
| old:B2_std | 12 | 2 | 2 | 2 | 10 |
| old:E_triv | 48 | 4 | 4 | 4 | 44 |
| old:E_std | 24 | 4 | 4 | 4 | 20 |
| old:M2_triv | 50 | 0 | 0 | 0 | 50 |
| old:M2_std | 49 | 0 | 0 | 1 | 48 |
| K:A1_triv | 84 | 2 | 2 | 6 | 78 |
| K:A1_std | 40 | 2 | 2 | 6 | 34 |
| K:A2_triv | 24 | 0 | 0 | 0 | 24 |
| K:A2_std | 12 | 0 | 0 | 0 | 12 |
| K:B1_triv | 48 | 2 | 2 | 2 | 46 |
| K:B1_std | 24 | 2 | 2 | 2 | 22 |
| K:B2_triv | 48 | 0 | 0 | 0 | 48 |
| K:B2_std | 24 | 0 | 0 | 0 | 24 |
| K:E_triv | 96 | 2 | 2 | 2 | 94 |
| K:E_std | 48 | 2 | 2 | 2 | 46 |
| **total** | **771** | 36 (full vars) | 36 | **53** | **718** |

* 14/22 blocks have a nonzero kernel already over all variables; 15/22 over the
  augmented affine hull (`old:M2_std` gains 1).
* PSD cone svec rows: 19,496 → **17,449** (saved 2,047; 10.5%).
* Reading: the kernels are structural (message-sum relations, `B_0`-annihilated
  words, and symmetry-basis cancellations), but small compared with the cone.
* **Precision caveat.** The kernels are computed by floating-point eigendecomposition
  (`eigh`, relative threshold `1e-8` on `max|eig|`); `eigmin` of the accepted
  kernels is `≤ 10^{-11}` relative to `eigmax`. Residual check on two random
  `x ∈ null(A_aug)`: `max|M(x) Q|` between `2.5e-16` and `3.8e-11` for all blocks
  with nonzero kernel (`verify_random_null_residual` in
  `outputs/common_kernel_aug.json`). The symmetry-reduced basis coefficients live
  in an algebraic field (`√2`, `√(m−1)` factors from the group bases); an exact
  algebraic verification of the kernel vectors in that field was **not** completed.
  Exact rational verification was completed for all linear-algebraic row/rank/dual
  results (sections 2 and 5).
* Saved: `outputs/common_kernel_full.{json,npz}` (kernels over all variables) and
  `outputs/common_kernel_aug.{json,npz}` (keys `<block>|full`, `|zero`, `|aug`,
  and `|augc` for the affine `M2_triv` constant restriction; dimensions match the
  table). Scripts `02_common_kernel.py`, `03_kernel_augmented.py`.

## 5. Dual certificate ansatz: diagonal / invariant dual LP

We tested whether a small invariant dual (`S_k` diagonal in the realified block
basis; PSD automatic if diagonal entries ≥ 0) can certify `m=11`, i.e. solve

`min b^T z  subject to  A^T z = -q,  z_diag ≥ 0 (771 entries),  λ ≥ 0 (44 entries),
y free (53 or 746 equality multipliers)`.

This is a **linear program** in 868 (as-built) or 1,561 (tightened) variables with
4,957 stationarity equations. Results (`scipy.optimize.linprog` HiGHS, tolerances
1e-9; `scripts/07_diagonal_dual_lp.py`):

| model | shape | status | optimal `b^T z` | stationarity `‖A^T z + q‖∞` | min diagonal | min λ |
|---|---|---:|---:|---:|---:|---:|
| as-built 53 eq | 4957×868 | optimal | **0.02040816326530612 = 1/49** | 1.1e-16 | 0.0 | 0.0 |
| tightened 746 eq | 4957×1561 | optimal | **0.02040816326530612 = 1/49** | 1.1e-16 | 0.0 | 0.0 |

In both solutions every diagonal PSD-dual entry is 0, every equality multiplier is
0, and exactly one inequality multiplier is positive: index 1 of the inequality
labels (`'Np<=1'`) with value `1/49`. This is the normalization bound
`49 p ≤ 1`. Rationalized with `Fraction.limit_denominator(10^9)` and checked in
**exact rational arithmetic** (`scripts/08_rationalize_dual.py`,
`outputs/diagonal_dual_rational.json`): `A^T z + q == 0` exactly on all 4,957
coefficients, `λ ≥ 0`, `S_k = 0 ⪰ 0`; the inequality row is literally
`49 e_0^T x ≤ 1`. Therefore:

* **Exact fact:** the m=11 K lift (as-built and tightened) has optimal value
  `p* ≤ 1/49`; the diagonal-dual LP optimum is exactly `1/49` for both models.
* **No diagonal dual certificate with `D ≤ 0` exists** (indeed none with
  `D < 1/49`); the diagonal/invariant ansatz is exhausted by a trivial bound.
* Also computed (`06_dual_ansatz.py`): block-scalar identity duals (`S_k = s_k I`,
  22 unknowns) satisfy stationarity to `1.7e-11` but are not optimal; the full
  dual stationarity equation is solvable numerically (`lsqr` residual `1.1e-12`
  with all 19,593 PSD/eq/ineq columns), so the obstruction is not stationarity
  but the PSD objective value.

### 5.1 Interpretation for the m=11 decision

* With `b` supported on the M2 constant `(0,0)` and the `'Np<=1'` row, and both
  entries `= +1`, the dual objective is `D = d_{M2_triv,00} + λ_{Np<=1}` with
  `d ≥ 0`, `λ ≥ 0`; hence `D ≥ 0` for every dual-feasible point. A Farkas
  certificate of exclusion would need `D = 0` with `d_{M2_triv,00} = λ_{Np<=1} = 0`
  and a non-trivial PSD dual block / other inequality multiplier contributing
  stationarity.
* The lead's SCS solution on the tightened model reaches `p ≈ 0.0204078` (within
  `3.6e-7` of `1/49`) with dual matching and min PSD eig `-6e-5`. That is
  consistent with the exact relaxation optimum being `1/49` at m=11, i.e. the
  primal feasible region is nonempty with positive `p`.
* **Conclusion:** the `max p` K-lift relaxation is saturated at the trivial
  normalization bound and (up to SCS precision) does not exclude `m=11`. A genuine
  upper certificate for `alpha*(C7⊠²) ≤ 10` cannot come from a `D ≤ 0` dual of this
  relaxation; it needs a different/stricter formulation (additional valid
  inequalities or a higher-degree moment model). We do **not** claim
  `alpha*(C7⊠²) ≤ 10` or `≥ 11`.

## 6. Honest status ledger

| Claim | Status |
|---|---|
| Augmented equality rank 746, nullspace 4,211 | **exact** (Fraction RREF + 3-prime modular) |
| 552 zero rows / SX,SE,ST,ST2 rows hold for every protocol | **exact identities** (operator algebra) |
| Exact nullspace `T_aug`, `A_aug T_aug = 0` | **exact** (integer num/den, mod-prime checks) |
| Reduced SDP `A_red = A T_aug`, `q_red = -e_0` | **exact** algebraic reformulation; float sparse export with residual 0.0 on old eq rows |
| Optimal diagonal dual = `1/49`, all-PSD-dual = 0, `λ_{Np<=1}=1/49` | **exact** (rationalized, Q-verified stationarity) |
| `p* ≤ 1/49` for the m=11 K lift, both 53-eq and tightened | **exact** |
| Common kernels per block (771→718 dims, 19,496→17,449 svec rows) | **numerical** (eigh, residual ≤3.8e-11; exact algebraic verification not completed) |
| Diagonal dual cannot give `D < 1/49` | LP optimum 1/49 (HiGHS float; the optimal value is attained by the exact rational point, so the lower bound is exact once the LP's primal/dual feasibility verified; the LP optimum proof itself is solver-certified) |
| `alpha*(C7⊠²) ≤ 10` | **NOT proved**; no `D ≤ 0` certificate; relaxation appears saturated |
| Exact full SDP optimum at m=11 | **not established here**; SCS (lead) ≈ `0.0204078`; exact `1/49` likely but not certified (no exact rational primal point produced) |
| Gap strip inequality / `Σ rank ≤ 3d` for d≥4 | not addressed here; remains open |

## 7. Reproduction

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w14
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_augmented_rank.py        # ranks mod p (~40 s incl. row generation)
$PY -B -W error scripts/04a_export_rows.py          # aug rows npz (~25 s)
$PY -B -W error scripts/02_common_kernel.py         # common kernels, all vars (~10 s)
$PY -B -W error scripts/03_kernel_augmented.py      # kernels over affine hull (~55 s)
$PY -B -W error scripts/05_exact_nullspace.py       # exact RREF + T_aug (~3 s)
$PY -B -W error scripts/05b_verify_T.py             # exact mod-p verification (~2 s)
$PY -B -W error scripts/06_dual_ansatz.py           # dual ansatz lsqr (~4 s)
$PY -B -W error scripts/07_diagonal_dual_lp.py      # diagonal dual LP (~2 s)
$PY -B -W error scripts/08_rationalize_dual.py      # exact rational check (~1 s)
$PY -B -W error scripts/09_reduced_model.py         # A @ T export (~3 s)
$PY -B -W error scripts/10_summary.py               # summary + SHA256
```
(01/02/03/04a all read the prior w06 export read-only; no network, no git, no
installs, CPU only.)

## 8. File map (`outputs/`, hashes in `SHA256.json`)

* `augmented_rank.json` — incremental ranks and nullspace dims.
* `augmented_rows_basis.npz` (746×4957), `augmented_rows_all.npz` (778×4957),
  `augmented_rows_labels.json`, `augmented_rows_meta.npz`,
  `augmented_rows_README.json`.
* `augmented_nullspace_T_float.npz` (4957×4211), `augmented_nullspace_exact.npz`,
  `exact_nullspace_report.json`, `exact_nullspace.log`.
* `A_red_nullspace.npz` (19593×4211), `q_red.npy`, `b_original.npy`,
  `reduced_model_info.json`.
* `common_kernel_full.{json,npz}`, `common_kernel_aug.{json,npz}`, `kernel_aug.log`.
* `dual_ansatz.json`, `diagonal_dual_lp.json`,
  `diagonal_dual_lp_asbuilt53_x.npy`, `diagonal_dual_lp_tightened746_x.npy`,
  `diagonal_dual_rational.json`.
* `REDUCTION_SUMMARY.json`, `SHA256.json`.
