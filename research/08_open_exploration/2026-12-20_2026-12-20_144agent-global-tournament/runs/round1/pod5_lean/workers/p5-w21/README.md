# p5-w21 — self-contained fractional clique-cover bound

**Worker:** `p5-w21` (Pod 5, Lean 4 formalizer & lemma library)  
**Status:** `proved (Lean)`  
**Candidate / gate:** not a candidate (`is_candidate: false`, `gate_passed: false`).

## Deliverables

- `FractionalCliqueCover.lean` — standalone Mathlib-only module; no `ShannonC7` import.
- `FractionalCliqueCover.lean.compile.log` — exact `lake env lean` command, output, axiom checks, `exit_code=0`.
- `submission.json` — machine-readable submission.
- `README.md` — this file.

## What is proved in Lean

The module is compiled against the staged Mathlib v4.32.2 oleans using
`lake env lean` from `runs/round1/pod5_lean/staging/`. The compile log shows
only the standard kernel axioms `propext`, `Classical.choice`, and `Quot.sound`
for every named declaration, and `exit_code=0`. There is no `sorry`, `admit`,
custom axiom, `native_decide`, `partial`, `unsafe`, or metaprogramming trick.

### 1. General finite fractional clique-cover bound

`FractionalCliqueCover.indepNum_le_sum_of_fractionalCliqueCover`

For any finite vertex type `V` (with `[DecidableEq V]` so the coverage `if` is
computational), finite clique index type `C`, graph `G : SimpleGraph V`,
families `K : C → Finset V`, and weights `w : C → ℝ`, assuming

- `hw : ∀ c, 0 ≤ w c`,
- `hK : ∀ c, G.IsClique (K c : Set V)`,
- `hcover : ∀ v : V, 1 ≤ ∑ c : C, if v ∈ K c then w c else 0`,

it proves

```lean
(G.indepNum : ℝ) ≤ ∑ c : C, w c.
```

Proof structure: take a maximum independent set `s`; write
`|s| = ∑_{v ∈ s} 1`, apply vertex coverage pointwise, swap the two finite sums,
and use that a clique meets the independent set `s` in at most one vertex:
`∑_{v ∈ s} [v ∈ K_c] w_c = |s.filter (· ∈ K_c)| * w_c ≤ 1 * w_c = w_c`.
Nonnegativity of `w c` is used in this last inequality.

`FractionalCliqueCover.indepNum_le_sum_of_fractionalCliqueCover_of_fintype`
is the same theorem with only `[Fintype V]`; decidability of vertex membership
is supplied classically.

### 2. Seven-cycle specialization

The file defines the cyclic successor `next7 : Fin 7 → Fin 7` and the seven
edge 2-cliques `edge7 i = {i, next7 i}` explicitly on `Fin 7`, then proves:

- `FractionalCliqueCover.cycle7_edge_isClique` — each `edge7 i` is a clique of
  `SimpleGraph.cycleGraph 7` (finite case check by `decide`).
- `FractionalCliqueCover.cycle7_edge_cover` — every vertex has edge coverage
  at least `1` when every edge carries weight `1/2`.
- `FractionalCliqueCover.cycle7_indepNum_le_seven_halves`:

```lean
((SimpleGraph.cycleGraph 7).indepNum : ℝ) ≤ (7 : ℝ) / 2
```

No `ShannonC7.C7` or other local module is needed. Assigning weight `1/2` to
each of the seven edges gives total weight `7/2 = 3.5`.

## Prior art and scope

`ShannonC7/StructuralBounds.lean` (read-only, grepped in full for
`fracCliqueCover`, `Clique`, `IsClique`, `clique`, `cover`) already defines
`ShannonC7.FracCliqueCover`, `ShannonC7.fracCliqueCoverNum`,
`ShannonC7.FracCliqueCover.ofFamily`,
`ShannonC7.indepNum_le_fracCliqueCoverNum`, `ShannonC7.oddCycle_fracCliqueCoverNum`,
`ShannonC7.c7_upper_fracCliqueCover`, and related product/power results.
This worker module is therefore a **self-contained staging reproof/reusable
finite lemma**, and explicitly **not** a claim of first formalization.

In particular, the existing library already proves the stronger
`ShannonC7.c7_upper_fracCliqueCover : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ 7 / 2`.
The value `7/2 = 3.5` is strictly above
`vartheta(C_7) ≈ 3.317667`, so this is a known Bucket-1 ceiling and gives no
new Θ(C₇) upper bound.

## Prior-art tooling note

The mandated command
`PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "fractional clique cover bound cycle" --lean`
was run from the repository root and failed in this macOS workspace because
`scripts/archive_index.py` hardcodes `REPO_ROOT = Path("/home/callard/shannon")`
and attempts to create `/System/Volumes/Data/home/callard/shannon/.agents/state`.
No repository file was modified. As a read-only fallback, the existing
`memory/ARCHIVE_INDEX.sqlite` was queried directly in `mode=ro&immutable=1`
for the equivalent FTS terms, returning the same `ShannonC7/StructuralBounds.lean`
entries; the grep-based inventory above is the authoritative check in this
workspace.

## Failed / killed

- No Lean proof obligation failed: the module compiles with `exit_code=0`.
- `scripts/archive_search.py` failed only because of its hardcoded non-macOS
  path (tooling issue, not a mathematical refutation).
- No new candidate is claimed; this is formalized known weak duality, not a
  breach of the Θ(C₇) corridor.
