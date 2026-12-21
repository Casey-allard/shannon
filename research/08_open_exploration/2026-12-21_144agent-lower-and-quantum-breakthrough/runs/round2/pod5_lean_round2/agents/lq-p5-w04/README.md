# lq-p5-w04 — `floor_transfer`

## Task

Self-contained pure-`Init` Lean 4.32.2 proof of the **floor-transfer reduction**:
a resolution-`q` rational torus packing maps, by coordinatewise floor division
by `q`, to a `Z_7^d` packing of the same size.

Deliverables proved (all in namespace `Pod5`, file `lq-p5-w04.lean`):

1. `p5FloorMap (q d : Nat) (hq : 0 < q) (x : TorusPoint q d) : Z7Point d`
   defined by `fun i => ⟨(x i).val / q, _⟩`.
2. `p5_floor_conflict_imp` and its packaged form `p5FloorMap_conflict`:
   `p5FloorMap` pulls back `Z_7`-conflicts to torus conflicts:
   `p5Z7Conflict d (p5FloorMap q d hq x) (p5FloorMap q d hq y) → p5TorusConflict q d x y`.
3. `p5FloorMap_injOn`: on any torus packing `S`, the floor map is injective.
4. `p5TorusPacking_floor_map`:
   `p5TorusPacking q d S → p5Z7Packing d (S.map (p5FloorMap q d hq)) ∧ (S.map (p5FloorMap q d hq)).length = S.length`.
5. `p5TorusPacking_exists_z7_packing`:
   `p5TorusPacking q d S → ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = S.length`.

## Canonical definitions included

From `WORKER_BRIEF.md` §3, verbatim in namespace `Pod5`:
`p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`.
No theorem about `ThetaGe`/`ThetaGeRat` is claimed here; they are included for
vocabulary compatibility. The file imports only `Init` and `Init.Omega`.

## Exact exported theorem statements

```lean
theorem p5Cyc_eq_of_le {n a b : Nat} (_hn : 0 < n) (hab : a ≤ b) (hb : b < n) :
    p5Cyc n a b = min (b - a) (n - (b - a))

theorem p5Cyc_eq_of_ge {n a b : Nat} (hb : b ≤ a) (ha : a < n) :
    p5Cyc n a b = min (a - b) (n - (a - b))

theorem p5Cyc_symm {n a b : Nat} (hn : 0 < n) (ha : a < n) (hb : b < n) :
    p5Cyc n a b = p5Cyc n b a

theorem p5Cyc_self (n a : Nat) (hn : 0 < n) : p5Cyc n a a = 0
theorem p5Cyc_self_lt_two (a : Nat) : p5Cyc 7 a a < 2

theorem p5Cyc_floor_aux (q u v : Nat) (hq : 0 < q)
    (hu : u < 7 * q) (hv : v < 7 * q)
    (huv : u / q ≤ v / q)
    (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q

theorem p5Cyc_floor_lt (q u v : Nat) (hq : 0 < q)
    (hu : u < 7 * q) (hv : v < 7 * q)
    (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q

theorem p5_floor_conflict_imp (q d : Nat) (hq : 0 < q)
    (u v : TorusPoint q d)
    (h : p5Z7Conflict d (p5FloorMap q d hq u) (p5FloorMap q d hq v)) :
    p5TorusConflict q d u v

theorem p5FloorMap_conflict (q d : Nat) (hq : 0 < q)
    (x y : TorusPoint q d)
    (h : p5Z7Conflict d (p5FloorMap q d hq x) (p5FloorMap q d hq y)) :
    p5TorusConflict q d x y

theorem p5FloorMap_injOn (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    ∀ x ∈ S, ∀ y ∈ S,
      p5FloorMap q d hq x = p5FloorMap q d hq y → x = y

theorem p5List_nodup_map {α β : Type} (f : α → β) :
    ∀ (l : List α), l.Nodup →
      (∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) →
      (l.map f).Nodup

theorem p5TorusPacking_floor_map (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    p5Z7Packing d (S.map (p5FloorMap q d hq)) ∧
      (S.map (p5FloorMap q d hq)).length = S.length

theorem p5TorusPacking_exists_z7_packing (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = S.length
```

## Proof idea

* For `a ≤ b < n`, `(a + n - b) % n` is `n - (b - a)` (or `0` if `a = b`),
  giving `p5Cyc n a b = min (b-a) (n-(b-a))`; symmetrically for `b ≤ a < n`.
  Symmetry of `p5Cyc` on range-restricted inputs follows.
* Per-coordinate floor lemma: write `u = q*a + ru`, `v = q*b + rv` with
  `a = u/q`, `b = v/q`, `ru, rv < q`. If `a ≤ b`, `p5Cyc 7 a b < 2` forces
  `b - a ∈ {0, 1, 6}`:
  * `b = a`: `|u - v| = |rv - ru| < q`, so `p5Cyc (7q) u v < q < 2q`.
  * `b = a + 1`: `0 < v - u = q + rv - ru < 2q`, so the cyclic distance on
    `Z_(7q)` is `< 2q`.
  * `b = a + 6`: necessarily `a = 0`, `b = 6`, so
    `0 < 7q - (v - u) = q - rv + ru < 2q`, again giving cyclic distance `< 2q`.
  The case `b ≤ a` is reduced to `a ≤ b` by `p5Cyc_symm`.
* Applying the per-coordinate lemma coordinatewise gives
  `p5FloorMap_conflict`. Injectivity on a packing follows because equal floor
  images are `Z_7`-conflicting (cyclic distance `0 < 2` at each coordinate),
  hence a torus conflict, contradicting the packing condition.
* `p5List_nodup_map` (proved by list recursion using `List.nodup_cons`) maps
  injectivity on a list to injectivity of `List.Nodup`; the separation condition
  of `p5Z7Packing` is exactly the contrapositive of `p5FloorMap_conflict` on
  distinct elements. `List.length_map` gives the length equality.

## Compilation and axioms

* Compiler: `/opt/homebrew/bin/lean` (Lean 4.32.2, arm64-apple-darwin24.6.0).
* Command run from this directory:
  `/opt/homebrew/bin/lean lq-p5-w04.lean > compile.log 2>&1`
* **Exit code: 0.** `compile.log` contains only the `#print axioms` output
  (no errors, no warnings, no `sorryAx`).
* No `sorry`, `admit`, `axiom` declaration, `unsafe`, `partial`, or
  `native_decide` appears in `lq-p5-w04.lean`.
* Every theorem's axioms are listed in `compile.log` / `axioms.log`; all are
  subsets of `{propext, Classical.choice, Quot.sound}`:
  * `{propext, Quot.sound}`: `p5Cyc_eq_of_le`, `p5Cyc_eq_of_ge`, `p5Cyc_symm`,
    `p5Cyc_self`, `p5Cyc_self_lt_two`, `p5List_nodup_map`.
  * `{propext, Classical.choice, Quot.sound}`: `p5Cyc_floor_aux`,
    `p5Cyc_floor_lt`, `p5_floor_conflict_imp`, `p5FloorMap_conflict`,
    `p5FloorMap_injOn`, `p5TorusPacking_floor_map`,
    `p5TorusPacking_exists_z7_packing`.

## Honest status

`proved (Lean)` — all five requested deliverables compiled with exit code 0.
No blockers, no missing parts, no `sorry`. Scope limit: this file proves the
floor-transfer reduction only; it does not construct any packing witness, and
does not prove `ThetaGe`/`ThetaGeRat` bounds.

---

## Round-2 (R2-7) clean copy — strict v1.1.0 validation

- Source `lq-p5-w04.lean` was copied unchanged from Round 1 (identical SHA-256
  `4365d7251e6d1d23f450c58b73719646695c913263f5b316d021b141791efb46`).
- No `#eval` or other non-proof diagnostics were present, so no source cleanup
  was required; all theorem statements and proofs are unchanged.
- Fresh Round-2 compile from this directory with `/opt/homebrew/bin/lean
  lq-p5-w04.lean` exited `0`; `compile.log` contains only the 13 `#print axioms`
  lines (no errors/warnings), and `axioms.log` contains the same lines.
- Strict v1.1.0 manifest `lean_manifest.json` (`claim_id:
  pod5r2-lq-p5-w04`, 13 sorted declarations) was validated from the campaign
  root with
  `checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w04/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w04/verifier_result.json`.
  Result: exit `0`, `ok: true`, `accepted: true`, all static-scan/import/
  provenance/replay/axiom checks passed (72/72 checks, 13 declarations,
  0 blockers).
- Axioms remain subsets of `{propext, Classical.choice, Quot.sound}` exactly as
  listed in `axioms.log` / `lean_manifest.json`.
