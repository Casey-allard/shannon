# Phase 56 synthesis — SDPI entropy-contraction route fails

**Date:** 2026-12-21.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.

## Fourier-marginal claim corrected

The face condition only says the Fourier support of p lies in the union of
coordinate hyperplanes where some coordinate frequency is a zero
eigenvalue (±3).  A small frequency-±3 perturbation depending only on x1,

`p(x)=7^{-n}(1+ε cos(2π·3x1/7))`,

is a valid face point for |ε|<1 (W^n kills the oscillatory mode), and its
first marginal is nonuniform.  So "all face points have uniform marginals"
is false.

## Entropy-budget / SDPI route fails

The entropy budget gives only `H(X)≥.889492n` versus the needed
`lnθ=1.199262n`.  Equivalently one needs `H(X|Y)≥.30977n` (using the fixed
`I(X;Y)=n(ln7−h_row)=.889492n`).

A strong data-processing route would require the one-coordinate channel's
entropy-contraction coefficient `η=max_p I(X;Y)/H(X)` to be at most
`.889492/1.199262=.7419` (and to tensorize).
Numerical maximization on the 7-simplex gives

**`η=1.043696964`** (near a deterministic input), far above `.7419`.

So ordinary SDPI/entropy-contraction cannot prove the floor; the wildcard's
entropy budget is fundamentally unable by itself.  No new proof or
counterexample; R_phi remains the sole live positive entropy relaxation,
unproved uniformly.
