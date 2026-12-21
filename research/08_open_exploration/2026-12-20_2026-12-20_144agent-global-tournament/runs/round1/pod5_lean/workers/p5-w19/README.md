# p5-w19 — Orthonormal-representation bound on independence number (Lean)

## Deliverables

- `OrthonormalRepBound.lean` — standalone Mathlib-only Lean 4 module.
- `OrthonormalRepBound.lean.compile.log` — exact `lake env lean` output, `exit_code=0`, `#print axioms` evidence.
- `submission.json` — machine-readable submission.

## What is proved in Lean

Namespace `OrthonormalRepBound`.

1. `OrthonormalRepBound.linearIndependent_of_pairwise_orthogonal`
   A finite family `u : ι → E` in any real inner product space `E` with `u i ≠ 0`
   for all `i` and `inner ℝ (u i) (u j) = 0` for `i ≠ j` is `LinearIndependent ℝ u`.

2. `OrthonormalRepBound.card_le_euclidean_of_pairwise_orthogonal`
   A finite pairwise-orthogonal family of nonzero vectors in
   `EuclideanSpace ℝ (Fin n)` (the `PiLp 2` inner-product structure on `Fin n → ℝ`)
   has `Fintype.card ι ≤ n`.

3. `OrthonormalRepBound.card_le_euclidean_of_unit_pairwise_orthogonal`
   Same bound for a family of unit vectors (`‖u i‖ ^ 2 = 1`) that are pairwise orthogonal.

4. `OrthonormalRepBound.OrthonormalRep G n` — structure consisting of
   `u : V → EuclideanSpace ℝ (Fin n)` with `‖u v‖ ^ 2 = 1` for all `v` and
   `inner ℝ (u v) (u w) = 0` whenever `v ≠ w` and `¬ G.Adj v w`.

5. `OrthonormalRepBound.OrthonormalRep.indepSet_card_le`
   For every independent set `s : Finset V` of `G`, `s.card ≤ n`.

6. `OrthonormalRepBound.OrthonormalRep.indepNum_le`
   `G.indepNum ≤ n`. (No `[Fintype V]` hypothesis is needed: the proof restricts to an
   independent set of size `G.indepNum` supplied by Mathlib's
   `SimpleGraph.exists_isNIndepSet_indepNum`, which is unconditional.)

7. `OrthonormalRepBound.OrthonormalRep.indepNum_le_real`
   `(G.indepNum : ℝ) ≤ n`.

All six `#print axioms` lines in the compile log report only
`[propext, Classical.choice, Quot.sound]`. The file uses no `sorry`, `admit`,
custom `axiom`, `native_decide`, or `partial`.

## Prior art and relationship to existing library

`ShannonC7/Lovasz.lean` (read-only) already contains the general
orthonormal-representation (“Lovász umbrella”) bridge over an arbitrary real
inner product space:

- `ShannonC7.LovaszCert.ofOrthonormalRep`
- `ShannonC7.shannonCapacity_le_of_orthonormalRep`

This module is a lightweight, self-contained Mathlib-only **scratch reproof of the
finite-dimensional cardinality core** behind that bridge: it isolates
`α(G) ≤ n` for an orthonormal representation into `EuclideanSpace ℝ (Fin n)`,
with no unit-handle hypothesis and no dependency on `ShannonC7/`. The only new
packaging relative to the existing bridge is the explicit finite-type
cardinality/linear-independence chain and the graph-level `indepNum` corollary;
the mathematics is the classical Lovász/orthonormal-representation argument and
is already inside the Bucket 3 (`ϑ`) closure. It is not a new `Θ(C₇)` bound and
does not reopen any closed bucket.

## Search / duplicate check

Mandatory greps over `ShannonC7/*.lean` for `orthonormal`, `LinearIndependent`,
`EuclideanSpace`, `indepNum`, `theta`, `Lovasz` found the existing declarations
above and `ShannonC7/Tests/UpperTests.lean` tests of
`EuclideanSpace ℝ (Fin 3)` orthonormal representations.

`scripts/archive_search.py --lean` was attempted but is broken in this macOS
workspace because it hardcodes `REPO_ROOT = /home/callard/shannon`. As a
fallback the FTS5 index `memory/ARCHIVE_INDEX.sqlite` was queried read-only for
`orthonormal`, `LinearIndependent`, `EuclideanSpace`, `Lovasz`, and `theta`
restricted to `kind = 'lean'`; the only `ShannonC7/` Lean hits were
`ShannonC7/Lovasz.lean`, `ShannonC7/AsymptoticSpectrumProbe.lean` (projective
representations), and `ShannonC7/Tests/UpperTests.lean`.

## What is only documented / not claimed

- No new numerical value or asymptotic improvement for `Θ(C₇)` is claimed.
- No full Lovász theta SDP or handle optimization is formalized here; only the
  orthonormal-representation cardinality bound.

## What failed or was killed

Nothing was killed. Two elaboration errors (stuck `AddCommMonoid` in
`Finset.sum_eq_single`, and an argument-order mismatch in the orthogonality
rewrite) were fixed during compilation; the final compile log is clean with
`exit_code=0`.
