# Phase 20 / Pod S / c7-s-w2 — sparse Gram/SOS certificate attempt for Q_{C0*} on P3

**Write scope:** this directory only (`runs/phase20/pod_s_spectral/w2_sparse_gram/`).
No git/installs/pycache/other-pod writes.

## Outcome

**No SOS/moment SDP was solved and no PSD/rational certificate or separating dual
direction was obtained.**  We evaluated the normalized tangent lower bound at the
assigned `C0* = 0.40488175` on all Phase19 P3 candidates: every sampled value is positive,
minimum `+0.002224738934760606` at H; no negative Q found.  The SOS/Handelman size counts
show a concrete obstruction; no primal/dual SDP values or gap exist because the SDP was
not run.

## L_{C0*} values

`L_{C0}(p)=1-ln C0 - C_full/C0 - target`, with
`C_full=m^-2 sum p_x p_y^2 W_xy^2`, `target=(ln(1/u1)/m) sum p_x p_y W_xy a(x,y)`,
`m=theta^-3`; `L>=0` on P3 => `R_full>=0`.

At C0*=0.40488175 (39 candidates from Phase19: H, uniform, p1^3, 30 random LP vertices,
mixtures):
- **min L = +0.002224738934760606 at H**
  (`C_full=.587847182779`, target `.450037047006`);
- uniform: L=.856718406810 (C_full .047829751776, target .929309178658);
- p1^3: L=.607570697100 (C_full .357513840491, target .413581492738);
- all 39 sampled candidates have L>0; no separating direction/counterexample found.
(Full values in `outputs/01_L_and_obstruction.json`.)

## SOS / Handelman obstruction (sizes)

P3: N=343 p variables, affine dim218 (Wp=m1 rank125; sum implied), 343 inequalities p_i>=0.
- L is cubic nonhomogeneous; direct SOS needs even degree.  Homogenizing by sum p=1 gives
  degree 4; degree-2 Gram in 343 variables has **M=59,340 monomials**
  (dense symmetric entries M(M+1)/2 = 1,760,647,470) — far too large dense.
- Under the translation group F7^3 (order343), degree<=2 monomials form **174 orbits**
  (constant1; linear1; squares1; 171 cross-difference orbits).  The monomial space is
  1 trivial +173 regular copies: the invariant SOS Gram decomposes into **342 blocks of
  size173 plus one block size174**; total invariant quadratic variables
  **5,162,667**.  This is still too large for a dense CVXPY/CLARABEL run without the
  coordinate hyperoctahedral group (order48) block reduction, which was not built.
- Handelman degree-3 multiplier LP has C(343+3,3)=**6,843,880** monomials before affine
  elimination; not attempted.
- Positivity p_i>=0 (343 inequalities) is essential; on the affine hull alone the cubic
  is not expected nonnegative; Positivstellensatz/Handelman multipliers would be needed.
- Therefore: **SDP run = false; primal/dual objective = none; gap = none; no PSD matrices,
  no exact rational reconstruction**.  No certificate of Q>=0, no proof of R_full>=0.

## Caveats

All L values are floating-point evaluations on sampled P3 points (HiGHS LP vertices and
simple mixtures); sampling is not exhaustive and is not a proof.  No finite-only
Theta(C7) claim; no all-n bound.  Alternate tangent C0/block n6 SOS not attempted.

## Files

- `scripts/01_L_and_obstruction.py`
- `outputs/01_L_and_obstruction.json`
