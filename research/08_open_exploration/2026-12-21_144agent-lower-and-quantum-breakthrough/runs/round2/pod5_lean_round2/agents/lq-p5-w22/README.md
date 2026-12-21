# Round-2 status (R2-7 Part A)

- **Source:** clean Round-2 copy of the Round-1 primary `lq-p5-w22.lean`
  (`sha256 a5440d66a9bebd7bc40a89a5188c1bfd098082c1f266c4eb174c9f78e08592b5`);
  identical byte-for-byte to Round 1, so no `#eval` removal or proof change was
  needed. All theorem statements are unchanged.
- **Fresh compile:** `/opt/homebrew/bin/lean lq-p5-w22.lean > compile.log 2>&1`
  from this Round-2 directory, exit code `0` (`exit_code.txt`), Lean 4.32.2,
  imports `Init` and `Init.Omega` only.
- **Strict v1.1.0 manifest:** `lean_manifest.json` (`claim_id`
  `pod5r2-lq-p5-w22`), 20 declarations, axioms mapping regenerated from the
  fresh compile log.
- **Strict verifier:** `checks/verify_lower_and_quantum.py --manifest ... --rerun-lean --json-out ...`
  returned `ok: true`, `status: verified`, summary
  `{checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`,
  100/100 checks passing; replay under pinned Lean 4.32.2 matched the captured
  `#print axioms`. Full receipt: `verifier_result.json`.
- **Axioms:** union `{propext, Quot.sound}` (subset of the allowed set); several
  theorems use no axioms. No `Classical.choice`, no `sorryAx`, no
  `Lean.ofReduceBool`.
- **Blockers:** none. (The Round-1 caveat on task item 4 remains documented
  below: the literal hypothesis-free form is false; the proved theorem carries
  `hne : x ≠ y`, with the exact `x = y ∨ p5PowAdj` envelope and a formal
  counterexample to the literal form.)

---

# lq-p5-w22 — task `graph_equiv`

**Pod:** `pod5_lean` (Pod 5, pure Lean 4.32.2 lower-bound formalizer)
**Agent directory (repo-relative):**
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w22/`
**Compiled file:** `lq-p5-w22.lean`
**Toolchain:** `/opt/homebrew/bin/lean` (Lean 4.32.2), `import Init` + `import Init.Omega` only.
**Compile command (run from this directory):**
`/opt/homebrew/bin/lean lq-p5-w22.lean > compile.log 2>&1`
**Compile exit code:** `0` (clean; `compile.log` contains only the `#print axioms` output).

## What was proved

The file is self-contained and copies the canonical definitions from
`WORKER_BRIEF.md` §3 (`p5Cyc`, `TorusPoint`, `p5TorusConflict`,
`p5TorusPacking`, `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`) into namespace
`Pod5`, then adds:

```lean
def p5Adj7 (a b : Fin 7) : Prop :=
  (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val

def p5PowAdj (d : Nat) (x y : Z7Point d) : Prop :=
  x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ p5Adj7 (x i) (y i)
```

### Exact exported theorem statements

```lean
theorem Pod5.fin7_cases (a : Fin 7) :
    a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨
    a.val = 4 ∨ a.val = 5 ∨ a.val = 6

theorem Pod5.p5Cyc_self (n a : Nat) : p5Cyc n a a = 0

theorem Pod5.p5Adj7_iff_cyc_eq_one (a b : Fin 7) :
    p5Adj7 a b ↔ p5Cyc 7 a.val b.val = 1

theorem Pod5.p5Adj7_symm (a b : Fin 7) : p5Adj7 a b ↔ p5Adj7 b a

theorem Pod5.p5Adj7_irrefl (a : Fin 7) : ¬ p5Adj7 a a

theorem Pod5.p5Adj7_not_self (a : Fin 7) : ¬ p5Adj7 a a   -- alias

theorem Pod5.p5Cyc7_lt_two_iff (a b : Fin 7) :
    p5Cyc 7 a.val b.val < 2 ↔ a = b ∨ p5Adj7 a b

theorem Pod5.p5Z7Conflict_iff_strong (d : Nat) (x y : Z7Point d) :
    p5Z7Conflict d x y ↔
      ∀ i : Fin d, x i = y i ∨ p5Adj7 (x i) (y i)

theorem Pod5.p5PowAdj_symm (d : Nat) (x y : Z7Point d) :
    p5PowAdj d x y ↔ p5PowAdj d y x

theorem Pod5.p5PowAdj_irrefl (d : Nat) (x : Z7Point d) : ¬ p5PowAdj d x x

theorem Pod5.p5PowAdj_iff_conflict (d : Nat) (x y : Z7Point d) :
    p5PowAdj d x y ↔ x ≠ y ∧ p5Z7Conflict d x y

theorem Pod5.p5Z7Packing_iff_indepSet (d : Nat) (S : List (Z7Point d)) :
    p5Z7Packing d S ↔
      S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5PowAdj d x y

theorem Pod5.pairwise_of_nodup_forall_mem {α : Type} {R : α → α → Prop}
    (l : List α) (hn : l.Nodup)
    (h : ∀ x ∈ l, ∀ y ∈ l, x ≠ y → R x y) :
    l.Pairwise R

theorem Pod5.forall_mem_of_pairwise {α : Type} {R : α → α → Prop}
    (hR : ∀ {x y : α}, R x y → R y x)
    (l : List α) (hp : l.Pairwise R) :
    ∀ x ∈ l, ∀ y ∈ l, x ≠ y → R x y

theorem Pod5.p5Z7Packing_iff_pairwise (d : Nat) (S : List (Z7Point d)) :
    p5Z7Packing d S ↔
      S.Nodup ∧ S.Pairwise (fun x y => ¬ p5PowAdj d x y)

theorem Pod5.p5TorusConflict_one_iff_z7Conflict (d : Nat) (x y : TorusPoint 1 d) :
    p5TorusConflict 1 d x y ↔ p5Z7Conflict d x y   -- Iff.rfl, 7*1 ≡ 7 and 2*1 ≡ 2

theorem Pod5.p5TorusConflict_one_self (d : Nat) (x : TorusPoint 1 d) :
    p5TorusConflict 1 d x x

theorem Pod5.p5TorusConflict_one_iff_powAdj (d : Nat)
    (x y : TorusPoint 1 d) (hne : x ≠ y) :
    p5TorusConflict 1 d x y ↔ p5PowAdj d x y

theorem Pod5.p5TorusConflict_one_iff_eq_or_powAdj (d : Nat)
    (x y : TorusPoint 1 d) :
    p5TorusConflict 1 d x y ↔ x = y ∨ p5PowAdj d x y

theorem Pod5.not_p5TorusConflict_one_iff_powAdj_literal :
    ¬ (∀ (d : Nat) (x y : TorusPoint 1 d),
        p5TorusConflict 1 d x y ↔ p5PowAdj d x y)
```

## Proof idea

1. **Finite membership reduction.** `fin7_cases` uses core `omega` to show every
   `a : Fin 7` has `a.val ∈ {0,…,6}`. All arithmetic facts about `p5Cyc` and
   `p5Adj7` are then proved by case-splitting into the 49 valuation pairs,
   substituting the values, and closing the resulting closed decidable goals
   with kernel-checked `decide`. This avoids any `native_decide`.
2. **Coordinatewise reduction.** `p5Cyc7_lt_two_iff` proves
   `p5Cyc 7 a b < 2 ↔ a = b ∨ p5Adj7 a b`. Lifting it across `i : Fin d`
   by definitional unfolding gives `p5Z7Conflict_iff_strong`.
3. **Strong-product independent sets.** `p5PowAdj_iff_conflict` notes that for
   distinct points `p5PowAdj` is exactly `p5Z7Conflict`; unfolding
   `p5Z7Packing` yields `p5Z7Packing_iff_indepSet`. The `List.Pairwise`
   characterization is then obtained from two elementary list lemmas
   (`pairwise_of_nodup_forall_mem`, `forall_mem_of_pairwise`) using symmetry
   of `p5PowAdj`; `S.Nodup` must be retained because `p5PowAdj` is irreflexive.
4. **The `q = 1` torus case.** Since `7*1` and `2*1` reduce definitionally,
   `p5TorusConflict 1 d` is definitionally `p5Z7Conflict d`
   (`p5TorusConflict_one_iff_z7Conflict := Iff.rfl`).

## Important correction to the literal task statement (item 4)

The task listed
`p5TorusConflict_one_iff_powAdj : p5TorusConflict 1 d x y ↔ p5PowAdj d x y`
with no distinctness hypothesis. That literal statement is **false**, because
`p5TorusConflict 1 d x x` holds (cyclic distance `0 < 2`) while
`p5PowAdj d x x` is false by its `x ≠ y` conjunct. The file records this
honestly and proves:

* the requested name in corrected form with hypothesis `(hne : x ≠ y)`;
* the full reflexive-envelope equivalence
  `p5TorusConflict 1 d x y ↔ x = y ∨ p5PowAdj d x y`;
* an explicit formal counterexample to the hypothesis-free literal statement,
  `not_p5TorusConflict_one_iff_powAdj_literal`.

All other requested items are proved verbatim. No part of the assignment is
left with a placeholder.

## Axioms

Every theorem was audited with `#print axioms`; the exact output is in
`compile.log` and extracted verbatim to `axioms.log`. No theorem depends on
more than `propext` and `Quot.sound` (many depend on neither); in particular
there is no `Classical.choice`, no `sorryAx`, and no `Lean.ofReduceBool`.
Exact per-theorem dependencies:

| theorem | axioms |
|---|---|
| `Pod5.fin7_cases` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc_self` | `propext` |
| `Pod5.p5Adj7_iff_cyc_eq_one` | `propext`, `Quot.sound` |
| `Pod5.p5Adj7_symm` | none |
| `Pod5.p5Adj7_irrefl` | `propext`, `Quot.sound` |
| `Pod5.p5Adj7_not_self` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc7_lt_two_iff` | `propext`, `Quot.sound` |
| `Pod5.p5Z7Conflict_iff_strong` | `propext`, `Quot.sound` |
| `Pod5.p5PowAdj_symm` | none |
| `Pod5.p5PowAdj_irrefl` | none |
| `Pod5.p5PowAdj_iff_conflict` | `propext`, `Quot.sound` |
| `Pod5.p5Z7Packing_iff_indepSet` | `propext`, `Quot.sound` |
| `Pod5.pairwise_of_nodup_forall_mem` | `propext`, `Quot.sound` |
| `Pod5.forall_mem_of_pairwise` | `propext` |
| `Pod5.p5Z7Packing_iff_pairwise` | `propext`, `Quot.sound` |
| `Pod5.p5TorusConflict_one_iff_z7Conflict` | none |
| `Pod5.p5TorusConflict_one_iff_eq_or_powAdj` | `propext`, `Quot.sound` |
| `Pod5.p5TorusConflict_one_self` | `propext` |
| `Pod5.p5TorusConflict_one_iff_powAdj` | `propext`, `Quot.sound` |
| `Pod5.not_p5TorusConflict_one_iff_powAdj_literal` | `propext` |

All are within the allowed set `{propext, Classical.choice, Quot.sound}`.

## Status and scope

* **Status:** `proved (Lean)` for every theorem listed above.
* **Compiled:** all of `lq-p5-w22.lean`, exit code `0`.
* **Not compiled / unfinished:** none.
* **Blockers:** none. The only issue was the false literal formulation of
  item 4 without `x ≠ y`; it is documented and replaced by the correct
  hypotheses and an explicit counterexample theorem.
* **Scope limits:** this worker only formalizes the graph/conflict dictionary;
  it makes no new lower-bound numeric claim and uses no closed upper-bound
  bucket.
