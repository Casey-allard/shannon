# Phase 27 synthesis — R_full and R_J positivity refuted on P6; R2/R_phi survive

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-27 ledger: 31 entries, **0 solution claims**.

## n=6 hitting-plane minimizers

For a 2-dimensional subspace `K≤𝔽7^6` with every nonzero codeword having a
coordinate in `{3,4}`, `K∩{0,±1,±2}^6={0}`, and `p=uniform` on `K^⊥` lies
in the exact `u1` face `P6` (2401 points, `W^⊗6 p=θ^-6 1`).

**Crystal K** (basis `(1,1,2,4,6,4),(5,3,2,1,5,6)`):
`E[a]=2.01228718899`, `C_full=.326405868418`,
`R_full=−.065347000818<0`.  The true gap is positive
`H−L=.588069270741`; `R_J=.1056487669`, `R2=.1902534730`,
`R_phi=.3288200506` all remain positive.

**Crystal K*** (basis `(4,2,1,4,3,0),(4,3,1,1,0,2)`):
`R_J=−.02039811996<0`, while `R2=.03074710797>0`,
`R_phi=.32819457847>0`, `R_full=.04817111108>0`, and
`H−L=.58806927074>0`.

So **R_full positivity and R_J positivity are both false on genuine P6
face points**.  Their validity as lower bounds (`R_J≤R2≤R_phi≤H−L`,
`R_full≤H−L`) is preserved; only positivity is killed.  No counterexample
to `H−L`, `R2`, `R_phi`, weak-TRMI, or `Θ(C7)` exists.

## Enumeration and scan

- n6: 4,228 hitting multisets, 7 signed-permutation/GL2 orbits
  (sizes 28,1008,336,1008,336,1008,504).  R_full is negative only on the
  K-orbit; exhaustive over the 4,228 multisets.
- All 5,040 coordinate orders per orbit: `R_J` negative only in orbit 5
  (min `−.02039812`), `R2` min `+.0219554322`, `R_phi` min
  `+.2968474043`.  No R2/R_phi≤0.
- n6 random 647-plane scan: 96 R_full<0, 13 R_J<0, no R2/R_phi negative.
- n9 direct-sum checks: all positive; general 3D hitting-plane sweep
  incomplete.  n12 `K6⊕K6` makes R_full additive negative but R_J/R2/R_phi
  stay positive.

Pod S w2’s orbit absolute R_J/R2/R_phi values were invalid; authoritative
values are Pod E, Pod S w1/w4/w5, and Pod V.  The earlier H−L print
`4.47989` was an arithmetic typo for `.58806927`.

## Consequence

The all-n entropy program now has only **R2** and **R_phi** (and the true
entropy gap) as live targets.  Any uniform positive lower bound for either
would still yield the conditional strict upper bound; both remain
unproved, with R2 now as low as `.021955` on P6.
