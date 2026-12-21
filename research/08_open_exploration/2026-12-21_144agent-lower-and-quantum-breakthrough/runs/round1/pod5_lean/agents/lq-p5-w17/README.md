# lq-p5-w17 — kernel-certified seed witness `d=4, M=108`

**Agent:** `lq-p5-w17` (Pod 5, pure Lean 4.32.2 lower-bound formalizer)
**Task:** `seed_d4` — kernel-certify the discrete `Z_7^4` seed witness of size 108
from `seeds/d4_M108.txt`.

## Status

**`proved (Lean)`**, exit code **0**, zero `sorry`/`admit`/`axiom` declarations,
no trusted evaluation oracle. The full 108-point seed is accepted by pure kernel
reduction. Compilation from this directory:

```
/opt/homebrew/bin/lean lq-p5-w17.lean
```

Final measured wall time: **58.86 s real** (`user 13.41 s`, `sys 0.76 s`; see
`time.log`). An earlier compile of the core part alone took 48.94 s real; the
extra product/power stretch added about 10 s. `compile.log` contains only the
24 `#print axioms` lines (no errors, no warnings).

## Input / provenance

- Read-only seed: `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt`
- sha256: `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`
  (matches the published prefix `fe438f33338f2401`).
- `gen_data.py` parsed the seed with exact integer arithmetic, verified 108
  distinct rows in `[0,6]^4` and 5778 pairs with **0 conflicts** (cyclic
  distance `< 2` in every coordinate), and emitted `d4_literal.txt`.
  Captured output: `verify_seed.log`:
  `rows: 108`, `pairs: 5778 conflicts: 0`.
- `p5D4Raw` in `lq-p5-w17.lean` is that literal (108 rows, verbatim, in order).

## Formalization (`lq-p5-w17.lean`, `Init` only)

Canonical definitions from `WORKER_BRIEF.md` §3 are copied into namespace
`Pod5`: `p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`,
`Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`.

Raw data conversion:

```lean
def p5D4Raw : List (List Nat) := [ ... 108 rows ... ]
def p5Z7Point4OfRaw (l : List Nat) : Z7Point 4 :=
  fun i => ⟨l.getD i.val 0 % 7, Nat.mod_lt _ (by decide)⟩
def p5D4List : List (Z7Point 4) := p5D4Raw.map p5Z7Point4OfRaw
```

Computable Bool checker:

```lean
def p5Z7NearB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all fun i => decide (p5Cyc 7 (x i).val (y i).val < 2)
def p5Z7OKB (d : Nat) (x y : Z7Point d) : Bool :=
  !p5Z7NearB d x y && !p5Z7NearB d y x
def p5Z7PackingCheck (d : Nat) : List (Z7Point d) → Bool
  | [] => true
  | x :: xs => xs.all (fun y => p5Z7OKB d x y) && p5Z7PackingCheck d xs
```

Soundness theorem (self-contained raw `Z_7` checker soundness):

```lean
theorem p5Z7PackingCheck_sound (d : Nat) (S : List (Z7Point d))
    (h : p5Z7PackingCheck d S = true) : p5Z7Packing d S
```

The proof reflects `List.all`/`List.finRange` membership, shows an accepted
ordered pair is unequal and non-confusable in both orders, and inducts over the
list to obtain `List.Nodup` plus the pairwise non-conflict condition.

## Main theorems

| name | statement | axioms |
|---|---|---|
| `Pod5.p5D4Check_true` | `p5Z7PackingCheck 4 p5D4List = true` (by kernel `decide`) | `[propext]` |
| `Pod5.p5D4List_length` | `p5D4List.length = 108` | `[propext]` |
| `Pod5.p5D4List_packing` | `p5Z7Packing 4 p5D4List` | `[propext, Quot.sound]` |
| `Pod5.p5D4List_packing_and_length` | `p5Z7Packing 4 p5D4List ∧ p5D4List.length = 108` | `[propext, Quot.sound]` |
| `Pod5.p5SeedD4_packing` | `∃ S : List (Z7Point 4), p5Z7Packing 4 S ∧ S.length = 108` | `[propext, Quot.sound]` |
| `Pod5.p5D4_thetaGe` | `ThetaGe 108 4` (stretch, from the product/power lemma) | `[propext, Classical.choice, Quot.sound]` |

Supporting exported lemmas and their axioms are listed in `axioms.log`
(all are subsets of `{propext, Classical.choice, Quot.sound}`):

- `p5Cyc_self` `[propext]`; `p5Z7Conflict_self` `[propext]`
- `p5Z7NearB_eq_true` `[propext, Quot.sound]`
- `p5Z7OKB_not_conflict_left`, `p5Z7OKB_not_conflict_right`, `p5Z7OKB_ne`
  `[propext, Quot.sound]`
- `p5Z7PackingCheck_sound` `[propext, Quot.sound]`
- `p5D4Raw_length` `[]` (no axioms)
- `p5Join_left`, `p5Join_right`, `p5Join_inj`, `p5Z7Conflict_join`
  `[propext, Quot.sound]`
- `p5Prod_length`, `p5Join_mem_prod`, `p5Mem_prod`, `p5Prod_nodup`
  `[propext, Quot.sound]`
- `p5Prod_packing`, `p5Pow_packing_generic`
  `[propext, Classical.choice, Quot.sound]`

`#print axioms` output for every exported theorem is in `compile.log` and
extracted verbatim into `axioms.log`.

## Proof idea

`p5Z7PackingCheck` is a computable structural recursion over the point list.
`p5Z7PackingCheck_sound` turns its `true` result into the canonical
`p5Z7Packing` Prop. `p5D4Check_true` evaluates the checker on the literal
108-point list using kernel reduction (`decide`; no oracle), which covers all
`108·107/2 = 5778` unordered pairs in both coordinate orders. `p5D4List_length`
is the list-length count. Together they give `p5SeedD4_packing`.

Stretch: `p5Join` embeds `Z_7^d × Z_7^e → Z_7^(d+e)`; `p5Prod` takes the
Cartesian product of point lists. `p5Prod_packing` proves the product of two
packings is a packing (using `p5Join_inj` for distinctness and
`p5Z7Conflict_join` for non-confusability), and `p5Prod_length` counts
`|S|·|T|`. `p5Pow_packing_generic` iterates the product `k` times and
`p5D4_thetaGe` instantiates it at `M=108, d=4, seed=p5D4List`.

Note: `ThetaGe 108 4` is a finite-power statement (`108^k` points in
`Z_7^(4k)` for every `k`), equivalent to `Θ(C_7) ≥ 108^(1/4) ≈ 3.2237`.
This seed is a *validation* witness below the certified record baseline
`3.2588407547461085`; it is not a new record and no corridor movement is
claimed.

## Files

- `lq-p5-w17.lean` — the compiled Lean file (all definitions, data, theorems).
- `compile.log` — exact stdout+stderr of `lean lq-p5-w17.lean` (24 axiom lines).
- `axioms.log` — exact `#print axioms` lines extracted from `compile.log`.
- `exitcode.txt` — `0`.
- `time.log` — `/usr/bin/time -p` output for the final compile.
- `gen_data.py` — exact Python seed parser / conflict verifier / literal emitter.
- `d4_literal.txt` — generated Lean list literal.
- `verify_seed.log` — captured exact Python verification output.
- `README.md`, `submission.json`.

## Honest scope / blockers

- None for the assigned `seed_d4` task: the full 108-point kernel `decide`
  check completed in under a minute.
- The `#print axioms` sets include `propext`, `Quot.sound`, and for the
  stretch product theorem `Classical.choice`; all are within the permitted
  `{propext, Classical.choice, Quot.sound}` and no extra axiom is introduced.
- No `ShannonC7/`, seeds, other pods' outputs, or files outside this agent
  directory were modified; no git operations were used.
