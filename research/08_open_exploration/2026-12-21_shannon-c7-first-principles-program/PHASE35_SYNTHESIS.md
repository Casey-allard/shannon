# Phase 35 synthesis — n9 Grassmannian search and support types

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-35 ledger: 28 entries, **0 solution claims**.

## n9 Grassmannian local search

Searching 3D hitting subspaces `K≤𝔽7^9` directly (RREF neighbor moves,
pivot/free swaps, shears, generator replacements, column permutations,
hillclimb/SA) found no R2/R_phi≤0 and no genuine drop:

- `R2=+.006290758767` at the n9best plane;
- `R_phi=+.429682791149` at the different n9 R_phi-min plane;
- 535 raw neighbors, 179 feasible; 1,075 unique SA/hillclimb evaluations;
  465 aggressive-search evaluations; geometry scans of chart graph.
- Neighbor ties are different RREFs of the same plane (float noise
  `~1e−15`), not improvements.

Coordinate permutations do **not** preserve R2/R_phi/R_J (only `R_full`
and the weight enumerator are order-invariant); the w3 README claim was
corrected.  The Grassmannian is huge (`[9 choose 3]_7≈1.945e15`); search
is non-exhaustive.

## Conditional support-type extraction

At the n9 baseline there are 185 prefix-trie nodes.  Every conditional
support is one of the four normalized shapes (singleton, adjacent pair,
gap-2 pair, triple), with collision C constant within each of the 20
(level,type) groups.  Hence:

- the size-conditioned envelope `barG_size` leaves residual `2.6124e−6`;
- grouping by exact support **type** and applying Jensen makes the
  conditional collision deterministic, so the type envelope equals the
  actual gap to `3.3e−16` and recovers R2 `.006290758767` exactly.

This is a numerical **identity/tautology at finite n9**, not a new
inequality or interval certificate.  Six tested product/order crystals
(n9/n12/n15/n18) show only the same four support shapes; no new type.

The finite-state/KKT route requires the full weight/probability state,
which grows with n (and product/shear families); known supports range
from 5 to `7^12`.  No uniform finite-state automaton or all-n bound is
known.

No R2/R_phi counterexample exists; both remain positive but unproved
uniformly.  No Θ(C7) bound moved.
