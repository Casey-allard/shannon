# c7-t-w2 — Phase 2: exact D4 certificates for remaining sparse candidates (O34, hard w4 supports, covering/ansätze)

Write scope: only `runs/phase2/pod_t_tensor/agents/c7-t-w2/`.
Scripts: `scripts/block_ansatz_scan.py`, `scripts/zero_one_ansatz.py`,
`scripts/hard_candidates_phase2.py`. Outputs:
`outputs/block_ansatz_scan.json`, `outputs/hard_candidates_phase2_partial.json`,
`outputs/zero_one_ansatz_notes.json`.

All claims below are exact/rational where stated; LS residuals are labelled
numerical diagnostics only. No new Θ upper bound and no `Q(T)=3` candidate was
found.

---

## 1. Exhaustive A=B ordered-block-partition ansatz on the three O34_allones

For a 4×7 0/1 partition matrix A (rows = indicators of an ordered partition of
the 7 vertices into 4 nonempty blocks) and the symmetry-adapted mode swap
`(F357: 0<->1; F367: 0<->2; F567: 1<->2)`, the equation `(A⊗A⊗C)T = <4>` is
linear in C: for each target row c of C one solves a 16×7 rational system
`M(A) x = e_{(c,c)}`. We scanned **all 8,400 ordered partitions** for each of
the three O34 all-ones tensors (O34 = 34 off-diagonal triples, support 41),
using modular consistency filtering plus exact rational solving/verification.
Also checked the lead's O7 block certificate directly.

Results (`outputs/block_ansatz_scan.json`):
* F357 O34 all-ones: **no** certificate among all 8,400 ordered partitions.
* F367 O34 all-ones: **no** certificate among all 8,400 ordered partitions.
* F567 O34 all-ones: **no** certificate among all 8,400 ordered partitions.
* Lead O7 (`O7 = [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]`,
  all-ones on diag+O7) with blocks `[0,1,2,5],[3],[4],[6]` and C rows
  `[0,1/2,0,0,0,0,0]`, `[0,-1,1,0,0,0,0]`, `[0,0,0,0,1,0,0]`, `[1,-1/2,0,0,0,0,0]`
  **verified exactly**: `(A⊗A⊗C)T = <4>` (diag all 1, all off-diag 0).

This independently confirms the lead/w3/w4 finding that the A=B ordered-block
ansatz does **not** cover the three O34 all-ones tensors, while it does cover
the coordinate-W-blocking O7 support.

## 2. Other ansätze attempted

* **Reflection-orbit-union 0/1 rows (A=B):** for F357 O34 (reflection
  v→1−v, orbits {4},{0,1},{2,6},{3,5}), scanned all tuples of rows that are
  unions of reflection orbits: **no certificate found** (run complete).
  F367/F567 not reached.
* **Subsets-of-size≤2 0/1 rows:** started for F357, not completed before stop.
* **General distinct A,B ordered-partition pairs:** for the hard w4 sparse
  supports, tested up to 350 random independently chosen ordered-particle
  partitions A,B per candidate, solving C linearly over Q. **No exact
  certificate found** in any tested candidate. Output records this as partial;
  a complete exhaustive scan of all 8,400² pairs was not attempted.
* **Numerical LS D4 probes on hard sparse candidates:** on the 17 hard w4
  candidates reached before timeout (11 P3: four rank-(7,7,7), seven
  rank-(7,6,7); 6 of 15 hard 77 supports: three rank-(7,7,5), etc.), the
  least-squares D4 residuals were all tiny, from `7.18e-16` to `1.42e-11`
  (`outputs/hard_candidates_phase2_partial.json`). None gave a positive
  residual flag for `Q(T)=3`; these residuals are **not** proofs of `Q≥4`.
* The full hard set was 26 candidates: 11 P3 (4 rank-(7,7,7) + 7 rank-(7,6,7))
  and 15 77-support (4 rank-(7,7,5), 8 rank-6, 3 rank-7). The remaining 9 were
  not reached; recorded as open.

## 3. O34 exact status and negative results

* The three O34_allones tensors remain **numeric-only**: we reproduced LS D4
  residuals of order 1e-15 with symmetry-adapted maps (F357 A=B, F367 A=C,
  F567 B=C) but obtained no exact rational `A,B,C` and no exact infeasibility.
  This agrees with lead/w3: Krawczyk/dominance witness is invalid there and
  O34 is not covered by coordinate or A=B block certificates.
* Approximate structured solutions found (not exact): F357 with A=B has a
  solution where A row0 is supported on {0,1}; F367 with A=C has a solution
  where row1 is supported on {0,1,2}; F567 with B=C has a solution where row0
  is supported on {2}. These patterns are recorded only as guides for future
  rational reconstruction.
* No exact `Q(T)≥4` certificate was obtained in this phase for O34_allones or
  for the hard w4 sparse supports. No `Q(T)=3` or `Q~<θ` example was found.

## 4. Limitations / open items

* Exhaustive general A,B partition-pair scan (8,400²) not attempted; only 350
  randomized pairs per hard candidate (partial run).
* Homotopy/rational reconstruction and symmetry-reduced polynomial elimination
  for O34 not completed.
* Covering theorem ("every sparse escape support admits coordinate/block
  certificate or finite list of ansätze") not proved and already false for
  coordinate/block ansatz as shown by the lead O7 and O34 evidence; no finite
  covering list established.
* All LS residuals are numerical diagnostics; no solver residual is quoted as
  proof.
