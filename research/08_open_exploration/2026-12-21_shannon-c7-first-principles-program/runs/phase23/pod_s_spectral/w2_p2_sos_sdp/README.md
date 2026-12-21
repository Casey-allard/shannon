# Phase 23 / Pod S / c7-s-w2 — quadratic-module SOS SDP for Q_{C0*}>=0 on P2

**Write scope:** this directory only (`runs/phase23/pod_s_spectral/w2_p2_sos_sdp/`).
No git/installs/pycache/other-pod writes.

## Outcome (partial: SDP assembled, solver not completed before lead wrap)

P2 is small enough to build a **real quadratic-module SOS SDP**.  We constructed the
cubic L_{C0*}(z) on the P2 affine face (dim24), a 50-block PSD ansatz, and the exact
polynomial-identity matrix.  **CLARABEL/SCS had not returned when the lead wrap request
arrived; the solve was stopped.  No solver status, primal/dual objective, gap, PSD
minimum eigenvalue, residual, certificate or Farkas dual was obtained.**

## P2 parametrization and numeric values

`P2=ker R2∩Delta` at u1; `W=W_u1^{⊗2}` rank25, nullspace dim24.  `u=1/49 uniform`
satisfies `Wu=theta^-2 1`; `B=null_space(W)` 49x24; `p=u+Bz`, `p_i>=0` are the 49
linear inequalities (affine equalities eliminated).  `m=theta^-2=.0908519722822265`,
`C0*=.40488174868787347`, `L=1−lnC0−C_full/C0−target`.

Direct evaluations (all positive):
- uniform n2: L=**1.23490206048** (C_full=.1317646010,target=.3438184573,R_full=1.68291982)
- p1^2: L=.50701296607 (C_full=.5037270113,target=.1530136085,R_full=.53270719)
- exact n2 minimizer at u1 (Phase0 record, support?): L=**.26338491584**
  (C_full=.6129735246,target=.1268183987,R_full=.36261514)
- 100 random P2 LP vertices: L in [**.3481208707,.6184742739**].
No negative L on these P2 samples.  (Lead reports w3 P2 min p2 .161684 and the P2 H
feasible tangent min +1.6972; consistent with positivity, in different parametrization.)

## SDP formulation actually assembled

Ansatz (quadratic-module level 1 / Putinar):
`L(z) = sigma0(z) + sum_{i=0}^{48} p_i(z) sigma_i(z)`, where all `sigma_i` are SOS
quadratic in z: sigma_i = m(z)^T G_i m(z), m=[1,z_0..z_23] (25 monomials),
`G_i >=0` (25x25).  Since p_i(z)>=0 on P2, this certifies L>=0 on P2.

Built:
- polynomial coefficient vector L over all 2925 monomials z^alpha, |alpha|<=3
  (24 vars); analytic construction verified against direct C_full/target at random z
  (abs diff ~1e-15). L coeff range [-59.6911,65.9487], L_const=1.23490206.
- 50 PSD blocks (sigma0 +49 inequalities), each 25x25; total **16,250 Gram variables**.
- **2,925 polynomial identity constraints**, A shape2925x16250, **nnz=391,950**
  (saved `outputs/A_sos.npz`, `outputs/Lcoeff.npy`).
- cvxpy formulation: `G_i >> 0`, `A vec(G)=L`.
- script `scripts/01_sos_p2.py` launched CLARABEL then SCS; **still running at wrap
  (~45s CPU) and stopped**.  No solver output; no primal/dual values; no gap; no
  min-eig; no residual; no reconstruction.

## No certificate / no dual

- No SOS certificate, no rational/interval reconstruction, no Farkas dual/separation.
- SDP status is **not** known (neither feasible nor infeasible claimed); only the
  dimensions/matrix and numeric P2 positivity evidence.
- Note lead reports w1 P2 Handelman degree3 and degree4 also infeasible; that is a
  separate Handelman ansatz, not this quadratic-module SOS SDP.
- No finite-only Theta(C7) claim; all numeric, no all-n proof.

## Files

- `scripts/01_sos_p2.py`
- `outputs/01_sos_p2.json`, `outputs/Lcoeff.npy`, `outputs/A_sos.npz`
