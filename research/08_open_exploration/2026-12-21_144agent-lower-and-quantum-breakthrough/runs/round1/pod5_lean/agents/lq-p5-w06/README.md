# Pod 5 worker `lq-p5-w06` — rational torus grid refinement

## Task

Formalize, in standalone Lean 4.32.2 using only `Init`/`Init.Omega`, that
refining the common rational torus grid preserves continuous-torus packings and
their cardinality.

The canonical definitions from `WORKER_BRIEF.md` §3 (`Pod5.p5Cyc`,
`TorusPoint`, `p5TorusConflict`, `p5TorusPacking`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`) are copied verbatim
into `lq-p5-w06.lean`.

## Files

- `lq-p5-w06.lean` — self-contained Lean source, compiled successfully.
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w06.lean`.
- `axioms.log` — extracted exact `#print axioms` lines for every theorem.
- `submission.json` — machine-readable submission.
- `README.md` — this file.

## Definitions added

```lean
def p5ScaleTorus (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) : TorusPoint (q * r) d :=
  fun i =>
    ⟨(x i).val * r, by
      have hlt : (x i).val * r < (7 * q) * r :=
        Nat.mul_lt_mul_of_pos_right (x i).isLt hr
      simpa [Nat.mul_assoc] using hlt⟩
```

The explicit proof `hr : 0 < r` is unavoidable in this total dependent
signature: at `r = 0` the target type is `TorusPoint (q * 0) d = Fin d → Fin 0`,
which is not inhabited in positive dimension. For every `r > 0`, the bound is
proved by `Nat.mul_lt_mul_of_pos_right (x i).isLt hr` and associativity.

## Exported theorems (exact statements)

```lean
theorem Pod5.p5Cyc_mul (n r : Nat) (_hn : 0 < n) (_hr : 0 < r)
    (a b : Fin n) :
    p5Cyc (n * r) (a.val * r) (b.val * r)
      = r * p5Cyc n a.val b.val

@[simp] theorem Pod5.p5ScaleTorus_val (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) (i : Fin d) :
    ((p5ScaleTorus q d r hr x) i).val = (x i).val * r

theorem Pod5.p5ScaleTorus_inj (q d r : Nat) (hr : 0 < r) :
    Function.Injective (p5ScaleTorus q d r hr)

theorem Pod5.p5TorusConflict_scale_iff (q d r : Nat) (hr : 0 < r)
    (x y : TorusPoint q d) :
    p5TorusConflict (q * r) d
        (p5ScaleTorus q d r hr x) (p5ScaleTorus q d r hr y)
      ↔ p5TorusConflict q d x y

theorem Pod5.p5TorusPacking_scale_grid
    {q d r : Nat} {S : List (TorusPoint q d)}
    (hr : 0 < r) (h : p5TorusPacking q d S) :
    p5TorusPacking (q * r) d (S.map (p5ScaleTorus q d r hr)) ∧
      (S.map (p5ScaleTorus q d r hr)).length = S.length

theorem Pod5.p5TorusPacking_scale_grid_exists
    {q d : Nat} {S : List (TorusPoint q d)}
    (h : p5TorusPacking q d S) :
    ∀ r : Nat, 0 < r →
      ∃ T : List (TorusPoint (q * r) d),
        p5TorusPacking (q * r) d T ∧ T.length = S.length
```

## Proof idea

1. `p5Cyc_mul`: write `d = (a.val + n - b.val) % n`. The scaled oriented
   difference is `(a.val + n - b.val) * r`; `Nat.mul_mod_mul_right` moves the
   factor `r` out of the modulus, `Nat.sub_mul` moves it out of `n - d`, and
   `Nat.mul_min_mul_right` moves it out of `min`. The equality is stated with
   the required `0 < n`, `0 < r` hypotheses.
2. `p5ScaleTorus_inj`: equality of scaled coordinates gives
   `(x i).val * r = (y i).val * r`; `Nat.mul_right_cancel hr` cancels `r`, and
   `Fin.ext` yields `x = y`.
3. `p5TorusConflict_scale_iff`: for `q > 0`, apply `p5Cyc_mul` at `n = 7*q`
   and cancel the positive factor `r` in the strict inequality
   `r * p5Cyc ... < r * (2*q)`. For `q = 0`, both torus types have coordinates
   in `Fin 0`, so both conflict predicates are vacuous/false by contradiction
   with `(x i).isLt : (x i).val < 0`.
4. `p5TorusPacking_scale_grid`: injectivity transports `S.Nodup` through
   `List.Pairwise.map`; `p5TorusConflict_scale_iff` transports the separation
   condition through `List.mem_map`; `List.length_map` gives cardinality
   preservation.
5. `p5TorusPacking_scale_grid_exists`: immediate existence corollary, taking
   `T = S.map (p5ScaleTorus q d r hr)` for each `r > 0`.

## Compilation and axioms

Compiled from this agent directory with:

```sh
/opt/homebrew/bin/lean lq-p5-w06.lean > compile.log 2>&1
```

Lean version: 4.32.2 (arm64-apple-darwin24.6.0, commit
`f3b06c705e6c85f5314019d5d3baab0fec5b580c`).
Shell exit code: **0**. `compile.log` contains no errors and no warnings.

Every exported theorem is verified by `#print axioms`:

| theorem | axioms |
| --- | --- |
| `Pod5.p5Cyc_mul` | `[propext]` |
| `Pod5.p5ScaleTorus_val` | `[propext]` |
| `Pod5.p5ScaleTorus_inj` | `[propext, Quot.sound]` |
| `Pod5.p5TorusConflict_scale_iff` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5TorusPacking_scale_grid` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5TorusPacking_scale_grid_exists` | `[propext, Classical.choice, Quot.sound]` |

All dependencies are within `{propext, Classical.choice, Quot.sound}`. There
is no `sorry`, `admit`, declared `axiom`, `unsafe`, `partial`, or
`native_decide`.

## Status and limits

All requested grid-refinement results compile and are proved in Lean. No
blockers. The result is a preservation/scaling lemma for the integer-scaled
rational torus model; it does not by itself construct a torus packing or prove
a numerical lower bound.
