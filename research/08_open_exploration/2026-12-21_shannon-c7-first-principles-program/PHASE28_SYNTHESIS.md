# Phase 28 synthesis — n=9 hitting-plane scan: R2 margin .00629, still positive

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-28 ledger: 28 entries, **0 solution claims**.

## n=9 geometry

For a 3-dimensional `K≤𝔽7^9` hitting `{3,4}`, uniform on `K⊥` (117,649
points) is an exact P9 `u1` face point (`W^⊗9 p=θ^-9 1`).  The true gap is
positive: `H−L=6ln7−9lnθ=.882103906111`.

The best tested n=9 values are:

- **R2 min `+.006290758767`** at the shear crystal with rows
  `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`,
  `(0,0,0,0,0,0,1,2,3)`.  Here `E[a]=2.80124396`,
  `C_full=.191527553`, `R_J=−.020822570<0`, `R_phi=.516431575`,
  `R_full=.003175785>0`.
- **R_phi min `+.429682791`** at another n=9 shear
  (`R2=.261451488`, `R_J=.202629573`, `R_full=−.047144443`).
- Direct sums are positive and tensor-additive; for example
  `K6⊕L3` gives R2 `.271504684`, R_phi `.481310714`.

So n=9 refines the n=6 minima (R2 `.02195543`, R_phi `.29684740`) to
R2 `.00629076` (much closer to zero) and R_phi `.42968279`.

## Scan coverage

- Pod E: 5,064 hitting 3D subspaces; no R2≤0 or R_phi≤0; R_J≤0 in 5 and
  R_full≤0 in 3,604.
- Pod S: 19,208 rank-1 shears, 3,125 main + 6,000 local search evaluations,
  and order searches; no R2/R_phi≤0; found the `.00629076` R2 minimum.
- No exhaustive classification of all 3D hitting planes, all orders, or
  exact rational minima.  Values are float64/high-precision checks.

Only **R2** and **R_phi** remain live entropy bounds; both are positive at
every tested n6/n9 crystal, with no uniform proof.  Any positive uniform
`c n` bound for either would give the conditional strict upper bound.
