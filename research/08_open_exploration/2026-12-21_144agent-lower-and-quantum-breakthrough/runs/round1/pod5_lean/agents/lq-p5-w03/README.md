# lq-p5-w03 — per-coordinate floor lemma for the torus-to-`Z_7` map

## Directory and task

Working directory (relative to the repository root):

`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w03/`

Task name: **floor_coord** (Pod 5, pure `Init` Lean 4.32.2 lower-bound
formalizer).  The goal is the key per-coordinate arithmetic lemma for the
"floor map" from resolution-`q` rational torus numerators to `Z_7` labels.

## Background definitions in `lq-p5-w03.lean`

The file is self-contained and imports only `Init` and `Init.Omega` (Lean core,
no Mathlib/Std/Lake/packages).  It copies the canonical `p5Cyc` from
`pod5_lean/WORKER_BRIEF.md` §3 inside `namespace Pod5`:

```lean
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
```

Thus `p5Cyc n a b` is the cyclic distance of `a` and `b` on `Z/n`.

## Exact required theorems (both compiled)

```lean
theorem p5_floor_conflict_imp {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7 * q) u.val v.val < 2 * q

theorem p5_floor_nonconflict {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q)
```

Fully qualified Lean names are `Pod5.p5_floor_conflict_imp` and
`Pod5.p5_floor_nonconflict`.  The second theorem is the contrapositive of the
first.  An extra corollary `Pod5.p5_floor_labels_ne` states that equality of
floor labels is impossible under `2 * q ≤ p5Cyc (7 * q) u.val v.val`:

```lean
theorem p5_floor_labels_ne {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    u.val / q ≠ v.val / q
```

## Proof idea

1. Write `ku = u.val / q`, `kv = v.val / q`, `ru = u.val % q`,
   `rv = v.val % q`, using `Nat.div_add_mod`:
   `u.val = q * ku + ru`, `v.val = q * kv + rv`, with `ru, rv < q` and
   (from `Nat.div_lt_iff_lt_mul`) `ku, kv < 7`.
2. A finite `Z/7` lemma `Pod5.cyc7_case` proves that
   `p5Cyc 7 ku kv < 2`, for `ku, kv < 7`, is equivalent to one of five cases:
   `ku = kv`, `kv = ku + 1`, `ku = kv + 1`, `(ku, kv) = (0, 6)`, or
   `(ku, kv) = (6, 0)`.  Its only auxiliary finite fact is
   `Pod5.min7_lt_two`: if `x < 7` and `min x (7 - x) < 2`, then
   `x ∈ {0, 1, 6}`.
3. In each case, reduce the cyclic distance on `Z/(7q)` to an ordinary
   difference or a difference across the wrap point using the helper bounds
   `cyc_le_of_ge`, `cyc_le_of_ge_compl`, `cyc_le_of_lt`, `cyc_le_of_lt_mod`:
   - same floor: the difference of numerators is `|ru - rv| < q < 2q`;
   - ordinary adjacent floors `kv = ku + 1` or `ku = kv + 1`: the difference
     is `q + rv - ru` or `q + ru - rv`, strictly between `0` and `2q`;
   - wraparound `(ku, kv) = (0, 6)`: the short distance across zero is
     `u.val + 7q - v.val = q + ru - rv < 2q`;
   - wraparound `(ku, kv) = (6, 0)`: the complementary short distance is
     `7q - (u.val - v.val) = q + rv - ru < 2q`.
4. `p5_floor_nonconflict` follows by `by_cases` on
   `p5Cyc 7 (u.val/q) (v.val/q) < 2`, applying the conflict theorem in the
   positive branch and `omega` in the negative branch.
5. `p5_floor_labels_ne` uses `p5Cyc_self : p5Cyc n a a = 0`, which contradicts
   `2 ≤ p5Cyc 7 (u/q) (v/q)`.

All arithmetic side conditions are discharged by core `omega`
(`Init.Omega`).

## Compilation and evidence

- Lean toolchain: `/opt/homebrew/bin/lean`, Lean 4.32.2 (arm64-apple-darwin,
  commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`).
- Build command (from this directory):
  `/opt/homebrew/bin/lean lq-p5-w03.lean > compile.log 2>&1`.
- **Exit code: 0.**  The file compiles with no errors.
- `compile.log` contains only the `#print axioms` output, reproduced exactly
  in `axioms.log`; there are no warnings/errors.
- Reproducible helper: `./compile.sh` rebuilds both logs and returns the
  Lean exit code.
- No `sorry`, `admit`, `axiom` declaration, `unsafe`, `partial`, or
  `native_decide` occurs.  Every theorem is checked by an explicit
  `#print axioms` line at the bottom of the Lean file.

### Axioms (exact `#print axioms` results)

| theorem | axioms |
|---|---|
| `Pod5.cyc_mod_of_le` | `[propext, Quot.sound]` |
| `Pod5.cyc_mod_of_lt` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_ge` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_ge_compl` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_lt` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_lt_mod` | `[propext, Quot.sound]` |
| `Pod5.min7_lt_two` | `[propext, Quot.sound]` |
| `Pod5.cyc7_case` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.div_lt_seven` | `[propext]` |
| `Pod5.p5_floor_conflict_imp` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5_floor_nonconflict` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5Cyc_self` | `[propext, Quot.sound]` |
| `Pod5.p5_floor_labels_ne` | `[propext, Classical.choice, Quot.sound]` |

All axiom sets are subsets of `{propext, Classical.choice, Quot.sound}`.
There is no `sorryAx` and no `Lean.ofReduceBool`.

## Status

**proved (Lean)**.  Both requested theorems compile in pure `Init` with exit
code 0.  Blockers: **none**.

Files in this directory:
- `lq-p5-w03.lean` — self-contained Lean source (definitions, helper lemmas,
  main theorems, `#print axioms`).
- `compile.log` — exact Lean stdout/stderr.
- `axioms.log` — exact extracted `#print axioms` lines.
- `compile.sh` — reproducible compile/log script.
- `README.md` — this report.
- `submission.json` — machine-readable submission manifest.
