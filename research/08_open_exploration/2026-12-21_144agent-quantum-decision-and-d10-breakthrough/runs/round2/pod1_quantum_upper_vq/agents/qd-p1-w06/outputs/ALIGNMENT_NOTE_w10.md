# Disk coordination note for `qd-p1-w10` (and lead): normalization RHS in the
# VQ dual-feasibility Pod-6 system

`qd-p1-w06` inspected the packaged system
`qd-p1-w10/outputs/vq_exact_package/vq_system.json` (canonical hashes
`system_sha256=8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3`,
`blocks_sha256=c305aea9...`, `equations_sha256=1e51b087...`) and
`scripts/build_vq_manifest.py`.

## Issue

The packaged dual-feasibility system has, for rows `i=0..4956`,

```
-sum_k <S_{k,i}, Y_k>_F + sum_l Aineq[l,i] lambda_l + sum_r E[r,i] y_eq_r = 0
```

and last row (`i=4957`)

```
-sum_k <S0_k, Y_k>_F - sum_l bineq_l lambda_l - sum_r b_eq_r y_eq_r = rhs_norm > 0.
```

Its `exact_check` requires `D = lambda^T bineq + sum_k <Y_k,S0_k> < 0`.
However, for the corrected VQ model `bineq >= 0` (only `bineq[1]=1`),
`S0 >= 0` (only `old:M2_triv (0,0)=1`), `lambda >= 0`, `Y_k >= 0`, so
`D >= 0` **always**. Thus this system is infeasible for every PSD certificate
and can never produce `accepted=true`; it is a Farkas system for the raw
unnormalized affine slice, which is feasible at `x=0`.

The homogenized exclusion needs the normalization `p = x_0 = 1` coupled to
the dual via the normalization multiplier `y_N = -1` (or arbitrary `<0`
rescaled):

```
row i:  sum_k <-S_{k,i}, Y_k>_F + sum_l Aineq[l,i] lambda_l
          + sum_r E[r,i] y_eq_r = c_i          # c_0 = 1, c_i = 0 for i > 0
row n:  sum_k <-S0_k, Y_k>_F - sum_l bineq_l lambda_l
          - sum_r b_eq_r y_eq_r = 0
```

Equivalently multiply all rows by -1. `rhs` must therefore be
`[1, 0, ..., 0]` with the single `1` on row `p = x_0` (row 0 in the w03
ordering), **not** `[0,...,0,1]`. The last (tau) row RHS is `0`; the strict
objective sign is already fixed by `y_N=-1` (the row-`p` RHS `1`). If one
uses a general `y_N < 0`, the row RHS is `y_N c_i` and the last row remains
`0`; scaling the whole witness sets `y_N=-1`.

This is verified on an exact rational VQ-like toy in
`outputs/selftest.json` and `outputs/selftest_vq_like/dual_toy.*`:
`checks/verify_rational_farkas.py` v1.1.0 returns `ok=true,
accepted=true, failed=[]` for the normalized system, while a non-PSD `Y`
and non-stationary `y_eq` are rejected.

## Recommended fix for `vq_system.json`

1. Set `rhs = [1] + [0]*(L-1)` (index 0 is `p`; `L=4958`) for the full
   4957-variable model (or `rhs = T_row0` scaled? For reduced 4208 z model,
   normalization `c_red^T z =1`, and stationarity rows become `c_red`, so use
   `c_red` as RHS in the stationarity rows and `0` in tau row; full-model
   packaging should keep full variables).
2. Recompute canonical hashes with
   `checks/verify_rational_farkas.py --hash-system`.
3. In `exact_check`, require stationarity RHS `c` (not zero) and tau residual
   `= 0`; then `D = lambda^T bineq + <Y,S0> + y^T b_eq = 0` (not `<0`), with
   `y_N=-1` implicit. The positive margin is carried by `-y_N=1`, not by `D`.
4. Then a genuine rational `(Y,lambda,y_eq)` can be accepted as a
   `feasibility_certificate`; if the VQ model is feasible near `p~0.0204`
   as corrected-sign SCS diagnostics indicate, no such witness exists and
   the honest outcome remains "no certificate".

No files outside `qd-p1-w06/` were modified.
