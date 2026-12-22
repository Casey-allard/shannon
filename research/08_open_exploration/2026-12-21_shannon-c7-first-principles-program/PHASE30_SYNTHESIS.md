# Phase 30 synthesis — n15 and n9 local scans: no R2/R_phi counterexample

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-30 ledger: 31 entries, **0 solution claims**.

## n=15 5D hitting planes

5D `K≤𝔽7^15` hitting `{3,4}` gives exact P15 `u1` face points
(`K⊥` has `7^10=282,475,249` points), true gap
`10ln7−15lnθ=1.470173176852`.  No R2≤0/R_phi≤0 was found.

After the exact direct-sum recomputation, the n15 minima are:

- **R2 min `+.028246190993`** at `n6bestR2⊕n9shear`
  (`R_J=−.018145188`, `R_phi=.843853625`, `R_full=.051346896`);
- **R_phi min `+.726389806580`** at `n12bestRphi⊕line`
  (`R_J=.353453691`, `R2=.429851083`, `R_full=.033949362`).

Both are above the n9 shear minima `R2=.006290758767` and
`R_phi=.429682791149`.  No crossing.  n15 scans: 268 planes, 311
shears, direct sums; R_J/R_full can be negative, only those relaxations.

## n=9 local optimization

The n9 best-R2 crystal was tested exhaustively under all 9!=362,880
coordinate permutations: **no permutation lowers R2 below `.006290758767`**.
All 162 single-entry row edits and hillclimb/annealing searches likewise
found no lower R2; the best R_phi `.429682791149` is unchanged.
Its R2 is a delicate cancellation of a negative R_J (−.02082257) and
a positive Jensen gap .02711333; no analytic lower bound is known.

No R2/R_phi counterexample exists in the tested n6/n9/n12/n15 crystals.
Both remaining entropy bounds are positive but unproved uniformly.
All minima are float64/high-precision; searches are non-exhaustive.
