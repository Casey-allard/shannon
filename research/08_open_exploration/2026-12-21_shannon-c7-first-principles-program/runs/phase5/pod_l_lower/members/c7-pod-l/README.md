# c7-pod-l — Phase 5 lead member: exact `α(Q²)∈{21,22}` attempt

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-73` (`solve-p5-l`).
**Phase-5 dir:** `runs/phase5/pod_l_lower/`.

## Objective

Decide `α(Q²)=21` or `22` (Phase-4 rigorous `[21,22]`): find a 22-set/lift or
prove `α(Q²)≤21` via stronger structural/integer arguments; continue
theta-tightness/H3 context. No finite-only Θ claim.

## Result

**Exact value NOT settled; rigorous interval stays `21 ≤ α(Q²) ≤ 22`**
(`α(G′)∈[20,21]`). No 22-set found; exhaustive enumeration of size-22
row-fibre integer patterns was **partial** (w3: 67 `Aut(Q)`-orbits, all lift
tests UNSAT, enumeration not exhausted; no proof `α≤21`).

### Lead checks

- **All 22-subsets obtained by deleting one vertex from the representative
  size-23 support:** C++ arc-consistency + MRV backtracking for the
  homomorphism `Q[S0']→complement(Q)` (22 vertices, 112–118 edges) reports
  UNSAT for all 23 deletions (`outputs/test22_subsets.txt`).
- **Nonextendable size-22 binary support:** lead found
  `S0=[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]`
  (clique-feasible, size22, not subset of any of the 147 size-23 supports),
  and its `Q[S0]→complement(Q)` hom test is UNSAT (`hom_support.cpp`/output).
  This shows testing only subsets/removals of the 147 size-23 supports is
  NOT exhaustive for `α≤21`.
- **Size-22 row-fibre patterns:** `m_x≥3` impossible at sum22 (transitivity
  + `m_0≥3` max19, `m_0≥4` max16); every size-22 `m` has entries in
  `{0,1,2}`. Binary supports and patterns with 1–3 rows of value2 occur.
- **w3 exhaustive orbit enumeration (partial):** all 67 tested orbits
  (61 binary `(rows_with_1=22)`, 3 with one 2, 2 with three 2s, 1 with two
  2s) have no lift (`H_m→complement(Q)` UNSAT; no node-limit hit, max nodes
  27,953). MILP enumeration did not reach infeasibility; remaining orbits
  unclassified. w1 independently enumerated 44 orbits and audited all 67 w3 orbits,
  all UNSAT; union with w3 = 75 distinct orbits (intersection 36), all
  lifts UNSAT; w4 audited the formulation and 36
  logged orbits; w5 tested 12 removal orbits + 22 additional random binary
  orbits + 11 patterns with `m_x≥2`, all no lift (heuristic for w5).
- **ILS/targeted search:** w1/w5 no 22-set found; no `M22_FOUND` exists.

### Theta-tightness / H3 context

- No new multiplicative upper bound below `θ(Q)=5.216754752740535`; θ,
  θ′, Delsarte LP remain equal; fractional Haemers brackets
  `√21≤Θ(Q)≤H_f≤6.125`; no `(s,d)` presentation with `d/s<5.21675` found.
- `θ(G′)` still unsolved (earlier 27-block adapted bases; barrier stalled).
- Conditional H3 (cited from Pod S Phase 4, **H3 open**): if
  `ρ₂(G⊠H)≤C ρ₂(G)ρ₂(H)` with `C<θ(Q)/4=1.3041887` (e.g. `C≤5/4`), then
  `Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)`, refuting the equality route for Q (not proving
  `Θ(C7)<θ(C7)`). Observed sup ratio1.25; `C=1` false; `C≥5/4` forced.
- Rates: if `α(Q²)=21`, `√21=4.582575695`; if 22, `√22=4.690415760`; both
  `<θ(Q)`. One-way conditional `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` unchanged.

## Files

`scripts/test22_subsets.cpp`, `scripts/hom_support.cpp` (sources only;
binaries deleted), `outputs/test22_subsets.txt`, `outputs/hom_nonextend_test.txt`.
Worker artifacts in `members/c7-l-w1`…`w5`.

## Status

Phase 5 complete (lead deadline). **Open:** exact `α(Q²)∈{21,22}`; complete
exhaustive orbit enumeration of size-22 row-fibre patterns is the direct
remaining finite proof route; theta-tightness/H3 open. No finite-only Θ
claim; no invalid value cited.
