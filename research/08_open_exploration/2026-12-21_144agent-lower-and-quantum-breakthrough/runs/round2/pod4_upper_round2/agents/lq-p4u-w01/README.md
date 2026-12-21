# R2 Seat 1 (`lq-p4u-w01`) — equality/rank elimination and exact structural validation of the 4,957-var K lift

Status: **computer-assisted (exact arithmetic), partial** — exact equality rank/RREF/parameterization of the
as-built Round-1 w06/w05 K lift (m=11); structural validation found additional exact zero-product and
sum-rule identities that the as-built lift omits. No CLARABEL solve and no bound claim (CLARABEL-only rule).

## Artifacts

* `scripts/analyze_k_lift.py` — runnable **fast** script (6.5 s; imports Round-1 w06 read-only) that regenerates
  the 53 equality rows of the K lift from w05/w06, computes exact rational RREF, saves the nullspace
  parameterization, and derives the missing zero-product identities. Writes `outputs/reduction_r2.json`,
  `outputs/K_m11_nullspace_basis.npz`.
* `scripts/build_save_k.py` — full raw-data build script (w05 `build_clique_data(11,'K')` → npz/json; ~165 s);
  written but **not run to completion/saved** before the Round-2 wrap-up (the counts below come from a completed
  in-session build whose console output was captured; raw block arrays were not persisted).
* `outputs/reduction_r2.json` — all exact counts/orders/nnz/identities.
* `outputs/K_m11_nullspace_basis.npz` — exact integer numerator/denominator RREF arrays, pivot columns (27),
  free columns (4930).

## Exact as-built model (m=11, w06/w05 K mode)

* Variables **4,957** real: old degree-3 392 (`p`, 10 `a_d`, 10 `b_d`, 371 `T3`) + `X` 20 real + `E` 1,463 real
  + `T` 3,082 real. Offsets: old 0, X 392, E 412, T 1,875.
* Equalities **53 rows × 4,957**: `E_sum` from `old.build_sum_constraints` (50 rows) + 3 closed-orbit `b=0` rows.
  All rows are supported only on the old 392 columns.
  * Exact rank over Q (Fraction RREF): **27** = rank(`E_sum`) **24** + 3 closed `b` rows.
  * Nonzero integer entries in the 53×4957 equality matrix: **955**; 36 distinct rows (duplicates from real/imag split).
  * Nullspace dimension **4,930** = 4,957 − 27. Pivot columns: 27 (stored). Every one of the 4,565 new
    `X,E,T` variables is free in the as-built equality system.
  * Sparse parameterization: `x_piv = -sum_{j free} RREF[p_row, j] x_j` (RHS = 0); RREF rows have only old-column
    support. Stored exactly as numerator/denominator integer arrays. Substituting this into the 22 Svec blocks and
    44 inequalities gives the reduced 4,930-variable sparse model (script `reduce_model.py` can apply the pivot
    elimination to raw blocks saved by w05/w06).
* Inequalities **44 rows**, 251 integer nonzeros: `p>=0`, `Np<=1`, `S<=p`, `a0<=S`, and for each of 10 orbits
  `a_d<=S`, `b_d<=S`, `a_d>=0`, `b_d>=0` (all on old 392 columns).
* PSD blocks **22** (Svec-basis realified orders / sparse nnz measured in the completed build):
  * old: `A1_triv 42/28112`, `A1_std 20/9184`, `A2_triv 12/1872`, `A2_std 6/694`,
    `B1_triv 24/11024`, `B1_std 12/3642`, `B2_triv 24/7814`, `B2_std 12/2494`,
    `E_triv 48/54140`, `E_std 24/18198`, `M2_triv 50/2254`, `M2_std 49/2205`.
  * K (doubled): `A1_triv 84/369090`, `A1_std 40/126888`, `A2_triv 24/13382`, `A2_std 12/5268`,
    `B1_triv 48/82546`, `B1_std 24/28224`, `B2_triv 48/106522`, `B2_std 24/39002`,
    `E_triv 96/448318`, `E_std 48/162520`.
  * Total svec nnz **1,523,393**; build time 165.1 s.

## Exact structural validation: equality rows vs moment identities

1. **Old equalities verified**: rank 27 reproduces the Round-1 baseline (392 slots incl. closed b zeros, 27
   equalities, 365-dimensional affine old space).
2. **Missing exact zero-product identities in the w06 parametrization (valid, should be added):** for any
   `M[b,c]=tau(A_b W A_c)`, if `b,c` have different messages and are confusable then `A_c A_b=0` gives
   `M[b,c]=tau(W A_c A_b)=0`.
   * **X**: 3 zero orbits (`orbX_key` same_msg=0 with vertex orbit `(0,0),(0,1),(1,1)`): orbit ids `[0,1,4]`,
     real parameter columns `[392,393,396]`.
   * **E**: 177 additional zero orbits (177 real columns) beyond the 162 Q0-specific zeros already hard-coded in
     `e_zero`.
   * **T**: 186 additional zero orbits (372 real columns = 2 per complex orbit) beyond the 84 Q0-specific zeros
     already in `t_zero`.
   * Total **552 scalar zero rows** could be added to the equality system (X 3 + E 177 + T 372); if independent,
     the free dimension would drop from 4,930 to about 4,378. Independence/rank of these zero rows was not
     computed before wrap-up.
3. **Sum-rule identities among new variables — NOT COMPLETED.** `sum_u A_{i,u}=H` gives, e.g.,
   `sum_{c: msg=j} X[b,c] = tau(A_b H^3)` independent of `j`, and likewise for E and T (summing either site
   index over a fixed message equals the same expression with `H`). These are additional exact linear equalities
   on the 20 X + 1,463 E + 3,082 T parameters. A row generator is straightforward using the Round-1 `layout`
   orbit maps (`E_param`, `T_param`, `orbX`) but was not executed; therefore the exact augmented equality rank is
   open and the "4,957-var K lift" as built is weaker than the exact moment identities allow.
4. **No overclaim**: the K lift is a valid relaxation as built (only valid facts used; no `V_Q<=H`, no `tau(HX)=tau(X)`),
   but the missing zero/sum-rule identities mean solving the as-built 4,957-var SDP is a weaker test. For a
   tightened solve add at least the 3+177+186 zero-orbit rows; full sum-rule elimination is future work.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/analyze_k_lift.py
```
(reads Round-1 w06/w05 read-only; writes only under this Round-2 directory).
