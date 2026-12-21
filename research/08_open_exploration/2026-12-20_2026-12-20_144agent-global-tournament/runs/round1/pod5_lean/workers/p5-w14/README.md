# p5-w14 — Clean finite consequence of the Vrana anti-blocking body axioms

**Status:** `proved (Lean)` (compile log: `AntiblockingBodyAxioms.lean.compile.log`, `exit_code=0`).
**Scope:** target-(b) preparation — the clean implication from the anti-blocking
body axioms only. This does **not** prove that a family `C` satisfying the
axioms exists, and does not move any bound on `Θ(C₇)`. It is not a candidate and
was not run through the candidate gate.

## What is assumed

`Pod5W14.AntiblockingBodyFamily` is a local structure with:

* `C : ∀ {V : Type} [Fintype V], SimpleGraph V → Set (V → ℝ)` — the body attached to
  each finite graph (on `Type 0` vertex types);
* `nonneg` — every `b ∈ C G` is pointwise nonnegative (the nonnegativity half of
  the validity axiom; not used by the main inequality);
* `validity` — for every finset `s` with `G.IsIndepSet (s : Set V)` and every
  `b ∈ C G`, `∑ v ∈ s, b v ≤ 1`;
* `kronecker` — `b ∈ C G → b' ∈ C H → (fun p : V × W => b p.1 * b' p.2) ∈ C (G ⊠ H)`,
  where `G ⊠ H` is the local strong product `Pod5W14.strongProd`
  (isomorphic to `ShannonC7.strongProd` in `ShannonC7/Defs.lean`; we do not import
  `ShannonC7.Defs` so this file is Mathlib-only);
* `cohom` — co-homomorphism contravariance: any graph homomorphism
  `f : G → H` (edges map to edges) pulls `C H` back to `C G` via precomposition.
  This field is part of the faithful three-axiom interface but is not used in the
  main inequality.

`C7 := SimpleGraph.cycleGraph 7` is Mathlib's 7-cycle on `Fin 7`;
`C7bar := C7ᶜ` is its complement (`SimpleGraph.compl`).

## What is proved in Lean

All declarations live in namespace `Pod5W14` in `AntiblockingBodyAxioms.lean`.

1. `card_mul_le_one` — general finite consequence: if the constant vectors `c`
   on `V` and `c'` on `W` lie in `F.C G` and `F.C H`, then for every independent
   set `s` of `strongProd G H`, `(s.card : ℝ) * c * c' ≤ 1`.
2. `diag_isIndepSet` — the diagonal `diag = {(i,i) : i : Fin 7}` is an independent
   set of `C7 ⊠ C7bar`: two distinct diagonal pairs `(i,i)`, `(j,j)` would need
   both `C7.Adj i j` and `C7bar.Adj i j`, contradicting `SimpleGraph.compl_adj`.
   `diag_card : diag.card = 7`.
3. `seven_mul_le_one` — **main theorem**:
   for any `F : AntiblockingBodyFamily` and `c c' : ℝ`,
   `(fun _ : Fin 7 => c) ∈ F.C C7` and `(fun _ : Fin 7 => c') ∈ F.C C7bar` imply
   `7 * c * c' ≤ 1`.
4. `complement_uniform_le_inv` — with `0 < c`, `c' ≤ 1 / (7 * c)`.
5. `complement_uniform_lt_one` — with `1 / 7 < c`, `c' < 1`.
6. `complement_uniform_le_rational` — with `301417 / 1000000 ≤ c`,
   `c' ≤ 1000000 / 2109919`.
7. `complement_uniform_lt_474` — with `301417 / 1000000 ≤ c`,
   `c' < 474 / 1000`, matching the map's
   `c' ≤ 1/(7 * 0.301417) < 0.474`.

No `sorry`, `admit`, custom `axiom`, `native_decide`, `partial`, or `unsafe` is
used. `#print axioms` in the compile log shows only the standard kernel axioms
`[propext, Classical.choice, Quot.sound]` for every declaration, including
`AntiblockingBodyFamily`, `card_mul_le_one`, `diag_isIndepSet`,
`seven_mul_le_one`, and all four corollaries.

## Numeric checks (exact rational arithmetic)

The rational constants were checked with Python `fractions.Fraction` under
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`:

* `1 / (7 * (301417/1000000)) = 1000000 / 2109919 ≈ 0.47395184365`;
* `7 * (301417/1000000) * (1000000/2109919) = 1`;
* `1000000/2109919 < 474/1000` iff `1000000 * 1000 < 474 * 2109919`
  iff `1000000000 < 1000101606` (true, gap `50803/1054959500`);
* `301417/1000000 > 1/7` (so the two thresholds are consistent).

These inequalities are also checked by `norm_num` inside the Lean proofs of
`complement_uniform_le_rational` and `complement_uniform_lt_474`.

## Compile

Run from `runs/round1/pod5_lean/staging` (Mathlib v4.32.2 cache ready; no
`lake build`/`cache get`):

```bash
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
{
  echo "$ lake env lean $P/workers/p5-w14/AntiblockingBodyAxioms.lean"
  lake env lean "$P/workers/p5-w14/AntiblockingBodyAxioms.lean"
  echo "exit_code=$?"
} > "$P/workers/p5-w14/AntiblockingBodyAxioms.lean.compile.log" 2>&1
```

Result: `exit_code=0`, only `[propext, Classical.choice, Quot.sound]`.

## Prior-art / search note

`scripts/archive_search.py "anti-blocking body Vrana five axioms" --lean` fails
in this macOS workspace because `scripts/archive_search.py` and
`scripts/archive_index.py` hard-code `REPO_ROOT = /home/callard/shannon` and
try to create `/home/callard/shannon/.agents/state/archive_index.lock`.
As a read-only fallback, the existing `memory/ARCHIVE_INDEX.sqlite` was queried
directly with `sqlite3` (`mode=ro&immutable=1`) under `-B -W error` for
`anti-blocking`/`Vrana`/`STAB`/`Kronecker`; results were prior notes on
`STAB(G)°`, `GAP-UB2`, `W32.3`, and a framework idea, with no prior Lean
formalization of the anti-blocking body axioms. `grep` over `ShannonC7/` for
`Antiblock`, `STAB`, `C(G)`, `kronecker`, `cohom` found no anti-blocking body
API; the only related existing definitions are the strong product and
co-homomorphism monotonicity machinery in `ShannonC7/Defs.lean` and
`ShannonC7/StructuralBounds.lean` (`shannonCapacity_mono_cohom`), which are not
imported here.

## What was not done / caveats

* No existence construction for `AntiblockingBodyFamily` (that is the open
  Target (b) problem); the structure is a hypothesis interface only.
* No use of the `nonneg` or `cohom` fields in the main inequality; they are
  included so the interface matches the five-axiom Vrana specification.
* This is a formalization deliverable, not a gate candidate: `is_candidate=false`,
  `gate_passed=false`.
