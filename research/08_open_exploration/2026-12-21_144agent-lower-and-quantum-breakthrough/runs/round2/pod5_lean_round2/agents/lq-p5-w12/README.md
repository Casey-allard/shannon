# `lq-p5-w12` — Round 2 clean copy

**Round-2 change:** the source `lq-p5-w12.lean` was copied from Round 1 with
identical theorem statements and proofs.  The two `#eval` diagnostic lines were
removed from the kernel-checked primary and moved verbatim to
`diagnostics/eval_receipts.lean` (non-proof diagnostics; not part of the
kernel-checked proof set and not listed in `lean_manifest.json`).  Fresh
Round-2 compile: exit code 0 (`exit_code.txt`), `compile.log` contains only the
36 `#print axioms` lines.  Strict v1.1.0 manifest (`claim_id`
`pod5r2-lq-p5-w12`) validated with `--rerun-lean`:
`ok: true`, `accepted: true`,
`status: verified`, number of checks `164`, failed checks
`0` (`verifier_result.json`).

---

# `lq-p5-w12` — exact-rational witness interface and the integer-scaled torus model

**Agent:** `lq-p5-w12` (Pod 5, pure Lean 4.32.2 formalizer)
**Task:** `rat_torus`
**Status:** all four requested parts formalized and compiled; exit code 0.

## Files

- `lq-p5-w12.lean` — the compiled development (Init + Init.Omega only, no Mathlib/Std, no `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`partial`).
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w12.lean` (includes the `#eval` lines and all `#print axioms` lines).
- `axioms.log` — the 36 `#print axioms` lines extracted from `compile.log`.
- `submission.json` — structured submission.
- `lean_manifest.json` — auxiliary manifest emitted by the Lean toolchain during compilation.

Compile command (run from this directory):

```
/opt/homebrew/bin/lean lq-p5-w12.lean > compile.log 2>&1
echo $?    # 0
```

Lean version: `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`.

## Definitions formalized (namespace `Pod5`)

These copy the canonical vocabulary of `WORKER_BRIEF.md` §3.

```lean
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y
```

The exact-rational witness predicate of `WITNESS_FORMAT.md` §2, with common even
denominator `D = 2q`, integer numerators `U_i = x i`, and coordinates
`U_i / D ∈ [0, 7/2)`:

```lean
def p5EvenRatPacking (q d : Nat) (P : List (Fin d → Nat)) : Prop :=
  P.Nodup ∧ (∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) ∧
    ∀ x ∈ P, ∀ y ∈ P, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)
```

The range inequality `2 * (x i) < 14 * q` is exactly `0 ≤ U_i / (2q) < 7/2`, and
`2 * q ≤ p5Cyc (7 * q) (x i) (y i)` is exactly the cyclic `L∞ ≥ 1` condition
`p5Cyc (7q) (x i) (y i) / (2q) ≥ 1`.

The conversion is packaged with its range proof:

```lean
def p5EvenRatToPoint (q d : Nat) (x : Fin d → Nat)
    (hx : ∀ i, 2 * (x i) < 14 * q) : TorusPoint q d :=
  fun i => ⟨x i, by have := hx i; omega⟩

def p5EvenRatToTorus (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) : List (TorusPoint q d) :=
  List.pmap (P := fun x : Fin d → Nat => ∀ i, 2 * (x i) < 14 * q)
    (fun x hx => p5EvenRatToPoint q d x hx) P h
```

## Main theorems and proof ideas

### 1. Rational–torus interface equivalence

```lean
theorem p5EvenRatPacking_iff_torusPacking (q d : Nat)
    (P : List (Fin d → Nat)) (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) :
    p5EvenRatPacking q d P ↔ p5TorusPacking q d (p5EvenRatToTorus q d P h)
```

Proved for **all** `q` (hence in particular for `q > 0`; the proof does not need
`q > 0`). It is an exact iff, including the `Nodup` component and the exact
integer inequality for the cyclic separation. Proof idea:

- `p5EvenRatToPoint` is injective (`p5EvenRatToPoint_inj`, from `Fin.val`);
- membership in the `pmap` list is characterized by `p5EvenRatToTorus_mem`
  (via core lemma `List.mem_pmap`);
- `p5EvenRatToTorus_nodup` preserves `Nodup` using the generic `pmap` criterion
  `p5_pmap_nodup_iff` (proved by induction on the list);
- `p5EvenRatToTorus_sep` turns `¬ p5TorusConflict` (a negated `∀` over `Fin d`)
  into `∃ i, 2*q ≤ p5Cyc (7*q) ...` using `Classical.not_forall` and
  `Nat.le_of_not_lt`;
- the reverse direction uses `p5_pmap_nodup_iff` to reflect `Nodup`.

A range-free existential form is also proved:

```lean
theorem p5EvenRatPacking_iff_exists_torusPacking (q d : Nat)
    (P : List (Fin d → Nat)) :
    p5EvenRatPacking q d P ↔
      ∃ h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q,
        p5TorusPacking q d (p5EvenRatToTorus q d P h)
```

### 2. Floor transfer to a discrete `Z_7^d` packing

```lean
theorem p5EvenRatPacking_exists_z7 (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = P.length
```

The witness `T` is the image of `P` under the coordinatewise floor map
`p5NumToZ7Point` sending numerator `x i` to residue `(x i) / q ∈ {0,…,6}`.

The key single-coordinate lemma (contrapositive of the floor-map lemma in
`WORKER_BRIEF.md` §3, with the direction corrected as needed for propagation of
packings):

```lean
theorem p5Cyc_floor_lt {q u v : Nat} (hq : 0 < q) (hu : u < 7 * q)
    (hv : v < 7 * q) (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q
```

Proof idea: with `a = u/q`, `b = v/q`, `r = u%q`, `s = v%q`, we have
`u = q*a + r`, `v = q*b + s` with `r,s < q`, and `a,b < 7`.  If
`p5Cyc 7 a b < 2`, then either `a=b`, `a+1=b`, `b+1=a`, `(a,b)=(0,6)`, or
`(a,b)=(6,0)` (`p5Cyc7_lt_two_cases`).  In the first three cases the ordinary
difference `|u-v| < 2q`; in the two wrap-around cases `7q - |u-v| < 2q`.  The
cyclic distance formula `p5Cyc n a b = min (a-b) (n-(a-b))` (lemmas
`p5Cyc_eq_min_sub_of_le` / `p5Cyc_eq_min_sub_of_lt`) and
`p5Cyc_le_abs_sub` / `p5Cyc_le_sub_abs_sub` then yield `p5Cyc (7q) u v < 2q`.

Consequences in `p5EvenRatPacking_exists_z7`:
- pairwise separation of `P` implies the floor map is injective on `P`, hence
  `T.Nodup` and `T.length = P.length`;
- contrapositively, if two floor residues were conflicting in `Z_7^d`, the
  corresponding numerators would have cyclic distance `< 2q`, contradicting
  the packing condition.

### 3. Denominator doubling / scaling

```lean
theorem p5Cyc_mul {k n a b : Nat} (hk : 0 < k) (hn : 0 < n) :
    p5Cyc (k * n) (k * a) (k * b) = k * p5Cyc n a b

theorem p5EvenRatPacking_scale (k q d : Nat) (hk : 0 < k) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    p5EvenRatPacking (k * q) d (P.map (fun x i => k * x i)) ∧
      (P.map (fun x i => k * x i)).length = P.length

theorem p5RatPacking_denom_double (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    p5EvenRatPacking (2 * q) d (P.map (fun x i => 2 * x i))

theorem p5RatPacking_denom_double_length (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    (P.map (fun x i => 2 * x i)).length = P.length
```

Thus a rational packing with common denominator `D = 2q` is re-expressed with
denominator `2D = 4q` by doubling all integer numerators.  More generally,
scaling by any `k > 0` replaces `D = 2q` by `k*D = 2(kq)` and multiplies all
numerators by `k`.  Proof idea: `(k*(a+n-b)) % (k*n) = k*((a+n-b)%n)` by
`Nat.mul_mod_mul_left`, and `min (k*d) (k*(n-d)) = k * min d (n-d)` by
`Nat.mul_min_mul_left`; the range condition is preserved by
`Nat.mul_lt_mul_of_pos_left/right`; injectivity of multiplication by `k > 0`
preserves `Nodup`.

### 4. Concrete passing and failing examples

`q = 2`, `d = 2` (denominator `2q = 4`, torus `R/(7/2)Z`):

- **Passing example** `p5PassExample = [(0,0), (4,4)]` as `Fin 2 → Nat`, i.e.
  rational points `(0,0)` and `(1,1)`.  Cyclic `L∞` distance is `1`, so it is a
  packing.
  - `#eval p5EvenRatPackingB 2 2 p5PassExample` prints `true`.
  - `theorem p5EvenRatPacking_pass_example : p5EvenRatPacking 2 2 p5PassExample`
    (kernel checked via `p5EvenRatPackingB_spec` and `decide`).
- **Failing example** `p5FailExample = [(0,0), (3,3)]`, i.e. rational points
  `(0,0)` and `(3/4,3/4)`.  Their cyclic distance is `3/4 < 1` in both
  coordinates, a near-conflict, so it is **not** a packing.
  - `#eval p5EvenRatPackingB 2 2 p5FailExample` prints `false`.
  - `theorem p5EvenRatPacking_fail_example : ¬ p5EvenRatPacking 2 2 p5FailExample`
    (kernel checked).

Because `Init` has no `DecidableEq` instance for function types and the
predicates quantify over the infinite type `Fin d → Nat`, a computable Boolean
mirror `p5EvenRatPackingB` was defined using coordinatewise comparisons over
`List.finRange d`; its soundness and completeness are proved in
`p5EvenRatPackingB_spec`.  The concrete examples are then checked by kernel
`decide` on Boolean computations (no `native_decide`, no extra axioms).

## Axioms

Every exported theorem was checked with `#print axioms`; exact lines are in
`compile.log` / `axioms.log`.  The union of all axioms used is a subset of
`{propext, Classical.choice, Quot.sound}`:

- `p5EvenRatPackingB_pass` and `p5EvenRatPackingB_fail` depend on **no axioms**.
- Many purely arithmetic/list lemmas depend only on `[propext, Quot.sound]`.
- The interface/floor/checker theorems that use classical logic
  (`Classical.not_forall`, `decide` infrastructure, etc.) depend on
  `[propext, Classical.choice, Quot.sound]`.
- No theorem uses `sorryAx` or `Lean.ofReduceBool`.

## Closed buckets / scope

N/A — lower-bound rational-torus witness formalization; no upper-bound
proposition or closed obstruction-map bucket is used.

## Blockers

None.  All requested items are formalized and compiled with exit code 0.
The interface theorem holds for all `q` (not only `q > 0`); the scaling theorem
is stated for even denominators `D = 2q` and `q > 0`.
