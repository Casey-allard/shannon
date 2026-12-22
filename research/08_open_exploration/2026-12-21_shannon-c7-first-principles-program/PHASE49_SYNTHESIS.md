# Phase 49 synthesis — finite-type graph fails; abstract negative cycles non-realizable

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-49 ledger: 33 entries, **0 solution claims**.

## Four-type closure fails

Conditional row extraction over six R_phi minimizers (n6/n9/n12/n15/n18/n21)
gives 30 distinct fine probability-pattern states globally and 75 observed
transitions; n9 alone has 13, n12 has 28 (up to 60 if assigned-coordinate
granularity is used).  Thus a four-state automaton on the four support
shapes does **not** close for the probability dynamics.

The coarse four support shapes (singleton, adjacent pair, gap-2 pair,
triple) do close, but trivially: any nonempty subset of `{−1,0,+1}` is one
of these four.  This is not a finite-state/Markov closure or a positivity
theorem.  Triple states dominate `ΣEφ` (about 90–95% on chosen minimizers;
78–89% on some other crystals); deterministic singletons contribute `φ=0`.

Coverage correction: n15 was represented by the product `.726530195490`;
the current n15 R_phi low is `.726389806580` (`n12bestRphi⊕line`), lower
by `.000140389`.  It is still positive.

## Abstract negative cycles are non-realizable

Assign each row type `R` weight
`h(R)=φ7(C)−P(nonzero)·ln(1/u1)`.  Then `R_phi=ΣE h`.
The observed type-union graph has 134 types, 38,845 edges, 50 negative
simple cycles, and minimum cycle mean **`−ln7=−.588862605762`** at the
deterministic-nonzero type `(0,0,1)` self-loop.  But:

- the actual trie is a finite-depth DAG; type merging discards prefix
  context/depth;
- deterministic-nonzero runs are finite (max 4–10 consecutive);
- weighted path sums at every actual crystal equal its **positive** R_phi
  (.296847–1.032863);
- no consistent invariant Markov flow or projective crystal family
  realizing the cycle was constructed.

So the negative cycle is an abstract type-merging artifact, **not** an
R_phi≤0 counterexample.  All actual R_phi values remain positive; no
physical negative cycle, no below-n9 improvement, no all-n proof.
