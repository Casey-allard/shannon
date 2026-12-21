# lq-p5-w05 — Discrete `Z_7^d` → resolution-`q` torus embedding

**Agent:** `lq-p5-w05` (Pod 5, lower-bound Lean formalizer)
**Task:** `discrete_embed` — prove the converse embedding: every discrete
`Z_7^d` packing is a resolution-`q` torus packing via `k ↦ k*q`, for every
`q > 0`.
**Primary file:** `lq-p5-w05.lean` (self-contained, `Init` + `Init.Omega` only,
no Mathlib/Std/Lake).

## Status

`proved (Lean)`. Compiled from this directory with

```
/opt/homebrew/bin/lean lq-p5-w05.lean > compile.log 2>&1
```

using Lean 4.32.2; **exit code 0**, no warnings, no errors. `compile.log`
contains the exact `#print axioms` output; `axioms.log` is its extracted
axiom-only summary. Every theorem depends only on a subset of
`{propext, Classical.choice, Quot.sound}` (see table below). No `sorry`,
`admit`, `native_decide`, `unsafe`, or `partial` is used.

## Canonical definitions

Copied verbatim from `WORKER_BRIEF.md` §3 inside `namespace Pod5`:

- `p5Cyc n a b := let d := (a + n - b) % n; min d (n - d)`
- `TorusPoint q d := Fin d → Fin (7 * q)`
- `p5TorusConflict q d x y := ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q`
- `p5TorusPacking q d S := S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y`
- `Z7Point d := Fin d → Fin 7`
- `p5Z7Conflict d x y := ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2`
- `p5Z7Packing d S := S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y`
- `ThetaGe`, `ThetaGeRat` (included for canon compatibility; not used below).

## New definitions

```lean
def p5ScaleZ7 (q : Nat) (hq : 0 < q) {d : Nat} (x : Z7Point d) : TorusPoint q d :=
  fun i => ⟨(x i).val * q, Nat.mul_lt_mul_of_pos_right (x i).isLt hq⟩

def p5ScaleZ7Succ (q : Nat) {d : Nat} (x : Z7Point d) : TorusPoint (q + 1) d :=
  p5ScaleZ7 (q + 1) (Nat.succ_pos q) x
```

**Forced signature note (honest scope).** The prompt's literal signature
`p5ScaleZ7 (q : Nat) (x : Z7Point d) : TorusPoint q d` is not constructible
for all `q : Nat`: at `q = 0` the codomain
`TorusPoint 0 d = Fin d → Fin 0` is empty whenever `d > 0`, while `Z7Point d`
is nonempty. Hence `p5ScaleZ7` carries the hypothesis `hq : 0 < q` (the exact
scope of every requested theorem, "for every `q > 0`"). The total
successor-resolution variant `p5ScaleZ7Succ q : Z7Point d → TorusPoint (q+1) d`
is also provided. At `q > 0` the coordinate is exactly `(x i).val * q` with
value `(k*q)/(2q) = k/2` mod `7/2`.

## Exact theorem statements (all in `namespace Pod5`)

| Theorem | Statement | Axioms |
|---|---|---|
| `p5ScaleZ7_val` | `(q : Nat) (hq : 0 < q) {d : Nat} (x : Z7Point d) (i : Fin d) → ((p5ScaleZ7 q hq x) i).val = (x i).val * q` | none |
| `p5Cyc_mul_right` | `(q : Nat) (a b : Fin 7) → p5Cyc (7 * q) (a.val * q) (b.val * q) = q * p5Cyc 7 a.val b.val` | `propext` |
| `p5Cyc_scale_lt` | `{q : Nat} (hq : 0 < q) (a b : Fin 7) → p5Cyc 7 a.val b.val < 2 → p5Cyc (7 * q) (a.val * q) (b.val * q) < 2 * q` | `propext` |
| `p5Cyc_scale_lt_iff` | `{q : Nat} (hq : 0 < q) (a b : Fin 7) → (p5Cyc (7 * q) (a.val * q) (b.val * q) < 2 * q ↔ p5Cyc 7 a.val b.val < 2)` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5ScaleZ7_inj` | `(q : Nat) (hq : 0 < q) (d : Nat) → Function.Injective (p5ScaleZ7 (d := d) q hq)` | `propext`, `Quot.sound` |
| `p5Z7Conflict_imp_torusConflict` | `(q : Nat) (hq : 0 < q) {d : Nat} {x y : Z7Point d} → p5Z7Conflict d x y → p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y)` | `propext` |
| `torusConflict_scale_imp_p5Z7Conflict` | `(q : Nat) (hq : 0 < q) {d : Nat} {x y : Z7Point d} → p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y) → p5Z7Conflict d x y` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5Z7Conflict_scale_iff` | `(q : Nat) (hq : 0 < q) {d : Nat} (x y : Z7Point d) → p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y) ↔ p5Z7Conflict d x y` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5Z7Packing_scale_torus` | `(q : Nat) (hq : 0 < q) {d : Nat} {S : List (Z7Point d)} → p5Z7Packing d S → p5TorusPacking q d (S.map (p5ScaleZ7 q hq)) ∧ (S.map (p5ScaleZ7 q hq)).length = S.length` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5Z7Packing_exists_torus_packing` | `(q d : Nat) (hq : 0 < q) {S : List (Z7Point d)} → p5Z7Packing d S → ∃ T : List (TorusPoint q d), p5TorusPacking q d T ∧ T.length = S.length` | `propext`, `Classical.choice`, `Quot.sound` |

The exact `#print axioms` lines are in `compile.log` / `axioms.log`.

## Proof idea

1. **Exact cyclic scaling identity** (`p5Cyc_mul_right`, for *all* `q : Nat`).
   Let `c = a.val + 7 - b.val`. Since `a.val < 7` and `b.val < 7`:
   `a.val*q + 7*q - b.val*q = c*q` by `Nat.add_mul`/`Nat.sub_mul`.
   Applying `Nat.mul_mod_mul_right` (`(x*z) % (y*z) = (x%y)*z`) to
   `(c*q) % (7*q)` gives `r*q` where `r = c % 7`.
   Also `7*q - r*q = (7-r)*q`, and `min` distributes over right
   multiplication (`Nat.mul_min_mul_right`):
   `min (r*q) ((7-r)*q) = q * min r (7-r)`.
   Hence `p5Cyc (7*q) (a*q) (b*q) = q * p5Cyc 7 a b`.
2. **Threshold equivalence** (`p5Cyc_scale_lt`, `p5Cyc_scale_lt_iff`).
   For `q > 0`, `q * c < 2*q ↔ c < 2` is `Nat.mul_lt_mul_right hq`
   (after commuting the left factor), which gives both directions.
3. **Injectivity** (`p5ScaleZ7_inj`). Coordinatewise
   `(x i).val*q = (y i).val*q`; cancel `q > 0` with `Nat.mul_right_cancel`
   and finish with `Fin.ext`.
4. **Conflict transfer.** `p5Z7Conflict d x y` is pointwise
   `p5Cyc 7 (x i) (y i) < 2`; apply `p5Cyc_scale_lt` at each coordinate.
   The converse uses `p5Cyc_scale_lt_iff`, giving `p5Z7Conflict_scale_iff`.
5. **Packing embedding** (`p5Z7Packing_scale_torus`).
   `S.Nodup` is `List.Pairwise (· ≠ ·) S`; `List.Pairwise.map` with
   injectivity yields `(S.map f).Nodup`. Conflicts among mapped points pull
   back along `List.mem_map` to a discrete conflict, contradicting
   `p5Z7Packing`. Length is `List.length_map`.
6. **Corollary** takes `T := S.map (p5ScaleZ7 q hq)`.

## Files

- `lq-p5-w05.lean` — primary compiled file (all definitions and theorems).
- `compile.log` — exact Lean stdout/stderr, exit 0.
- `axioms.log` — extracted `#print axioms` lines.
- `README.md` — this file.
- `submission.json` — machine-readable summary.

No blockers: the only deviation from the literal prompt is the necessary
`hq : 0 < q` argument on `p5ScaleZ7` explained above.
