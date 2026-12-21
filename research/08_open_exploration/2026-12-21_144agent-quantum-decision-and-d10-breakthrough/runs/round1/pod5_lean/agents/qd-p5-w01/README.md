# qd-p5-w01 — Generic spatial-bucket independence checker for Z7^d packings

Pod 5 (Lean 4.32.2 certification), Round 1, worker `qd-p5-w01`.
Status: **kernel-proven generic theorem, verifier-accepted (1/1, including independent Lean replay)**.

* Source: `qd-p5-w01.lean`, sha256 `ffde1caad7212e88bb955806f55fd06b4a7ccf1fe3fe740494f758f96d0d2606`
* Manifest: `lean_manifest.json`, sha256 `f787a193dd5d77c5201e48df1e30823c211a01d431a6a125a743ef20df38de5b`
* Compile log: `compile.log` (= `axioms.log`, 40 `#print axioms` lines), `exit_code.txt` = `EXIT=0`, `time.log` (clean recompile ~0.9 s wall on this host).

## Reproduce / audit

From this directory:

```bash
/opt/homebrew/bin/lean qd-p5-w01.lean > compile.log 2>&1
echo "EXIT=$?" > exit_code.txt
cp compile.log axioms.log
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py \
  --manifest lean_manifest.json --rerun-lean \
  --json-out verifier_result.json > verifier.log 2>&1
```

Observed:

* Lean 4.32.2, imports only `Init` and `Init.Omega`, exit code 0, no warnings.
* 40 `#print axioms` results; union of axioms actually used:
  `{propext, Classical.choice, Quot.sound}`. No other axioms, no `sorryAx`,
  no `Lean.ofReduceBool`.
* Pinned verifier v1.1.0: `ok: true`, `accepted: true`, `checked: 1`,
  `passed: 1`, `failed: 0`, `accepted_as_certificate: 1`; static forbidden-token
  scan clean; independent `--rerun-lean --trust=0` replay and axiom comparison
  pass (`replay.pinned_lean_4_32_2`, `replay.file[0].exit_zero`,
  `replay.file[0].no_problems`, `replay.all_declarations_printed`,
  `capture.parsed_matches_replay` all true).

## Exact usable API (namespace `QDP5`)

All definitions use only structural recursion on `Nat` and `List` (no
well-founded recursion) and all checker functions are `Bool`-valued.

```lean
import Init
import Init.Omega

namespace QDP5

abbrev Point (d : Nat) := Fin d → Fin 7

-- cyclic L-infinity coordinate distance in Z7
def cyc7 (a b : Fin 7) : Nat :=
  let d := if a.val ≤ b.val then b.val - a.val else a.val - b.val
  min d (7 - d)

-- Bool mirror of every-coordinate cyclic distance < 2
def conflictB (d : Nat) (x y : Point d) : Bool :=
  allB d (fun i => decide (cyc7 (x i) (y i) < 2))

-- Prop conflict and packing predicate
def Conflict (d : Nat) (x y : Point d) : Prop :=
  ∀ i : Fin d, cyc7 (x i) (y i) < 2

def Packing (d : Nat) (S : List (Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conflict d x y

-- first-k-coordinate bucket key (requires hk : k ≤ d)
def keyOf {d k : Nat} (hk : k ≤ d) (x : Point d) : Point k :=
  fun i => x (Fin.castLE hk i)

-- key compatibility: coordinatewise cyclic distance < 2
def keyNear {k : Nat} (a b : Point k) : Bool :=
  allB k (fun i => decide (cyc7 (a i) (b i) < 2))

-- Bool list helpers
def memB {d : Nat} (x : Point d) : List (Point d) → Bool
def nodupB {d : Nat} : List (Point d) → Bool
def pointEqB (d : Nat) (x y : Point d) : Bool
def nonconflictB (d : Nat) (x y : Point d) : Bool :=
  !conflictB d x y || pointEqB d x y

-- spatial bucketing by the first k coordinates
def bucketAdd {d k : Nat} (hk : k ≤ d) (x : Point d) :
    List (Point k × List (Point d)) → List (Point k × List (Point d))
def group {d k : Nat} (hk : k ≤ d) : List (Point d) → List (Point k × List (Point d))

-- bucket-pair checker and full checker
def bucketOK {d k : Nat} (b1 b2 : Point k × List (Point d)) : Bool :=
  !keyNear b1.1 b2.1 || b1.2.all (fun x => b2.2.all (fun y => nonconflictB d x y))

def bucketsOK {d k : Nat} (bs : List (Point k × List (Point d))) : Bool :=
  bs.all (fun b1 => bs.all (fun b2 => bucketOK b1 b2))

def checker {d k : Nat} (hk : k ≤ d) (S : List (Point d)) : Bool :=
  nodupB S && bucketsOK (group hk S)

-- simpler pair-filter checker (no explicit bucket list; sound variant)
def directChecker {d k : Nat} (hk : k ≤ d) (S : List (Point d)) : Bool :=
  nodupB S && checkAll hk S

-- MAIN SOUNDNESS / COMPLETENESS RESULTS
theorem checker_sound {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : checker hk S = true) : Packing d S

theorem checker_complete {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) : checker hk S = true

theorem checker_iff_packing {d k : Nat} (hk : k ≤ d) (S : List (Point d)) :
    checker hk S = true ↔ Packing d S
```

### Support lemmas (all exported and axiom-audited)

```lean
theorem cyc7_comm (a b : Fin 7) : cyc7 a b = cyc7 b a
theorem cyc7_self (a : Fin 7) : cyc7 a a = 0
theorem cyc7_self_lt_two (a : Fin 7) : cyc7 a a < 2
theorem cyc7_lt_two_of_eq {a b : Fin 7} (h : a = b) : cyc7 a b < 2
theorem allB_eq_true_iff (d : Nat) (f : Fin d → Bool) :
    allB d f = true ↔ ∀ i : Fin d, f i = true
theorem pointEqB_eq_true_iff (d : Nat) (x y : Point d) :
    pointEqB d x y = true ↔ x = y
theorem conflict_comm (d : Nat) (x y : Point d) :
    Conflict d x y ↔ Conflict d y x
theorem conflictB_eq_true_iff (d : Nat) (x y : Point d) :
    conflictB d x y = true ↔ Conflict d x y
theorem conflictB_comm (d : Nat) (x y : Point d) :
    conflictB d x y = conflictB d y x
theorem memB_eq_true_iff {d : Nat} (x : Point d) (S : List (Point d)) :
    memB x S = true ↔ x ∈ S
theorem nodupB_eq_true_iff {d : Nat} (S : List (Point d)) :
    nodupB S = true ↔ S.Nodup
theorem keyNear_eq_true_iff {k : Nat} (a b : Point k) :
    keyNear a b = true ↔ ∀ i : Fin k, cyc7 (a i) (b i) < 2
theorem keyNear_self {k : Nat} (a : Point k) : keyNear a a = true
theorem keyNear_comm {k : Nat} (a b : Point k) :
    keyNear a b = keyNear b a
theorem keyNear_of_conflict {d k : Nat} (hk : k ≤ d) {x y : Point d}
    (h : Conflict d x y) :
    keyNear (keyOf hk x) (keyOf hk y) = true

-- membership and preservation of computed buckets
theorem mem_bucketAdd_self {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ bs : List (Point k × List (Point d)),
      ∃ ys, (keyOf hk x, ys) ∈ bucketAdd hk x bs ∧ x ∈ ys
theorem bucketAdd_preserves {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ (bs : List (Point k × List (Point d))) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ bs →
      ∃ zs, (a, zs) ∈ bucketAdd hk x bs ∧ ∀ y ∈ ys, y ∈ zs
theorem bucketAdd_members {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ (bs : List (Point k × List (Point d))) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ bucketAdd hk x bs →
      ∀ y ∈ ys, (y = x ∧ a = keyOf hk x) ∨ ∃ ws, (a, ws) ∈ bs ∧ y ∈ ws
theorem group_members {d k : Nat} (hk : k ≤ d) :
    ∀ (S : List (Point d)) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ group hk S → ∀ y ∈ ys, y ∈ S ∧ keyOf hk y = a
theorem mem_group_of_mem {d k : Nat} (hk : k ≤ d) :
    ∀ {S : List (Point d)} {y : Point d}, y ∈ S →
      ∃ ys, (keyOf hk y, ys) ∈ group hk S ∧ y ∈ ys

-- pair coverage and bucket-pair soundness
theorem checkList_sound {d k : Nat} (hk : k ≤ d) (x : Point d) (ys : List (Point d))
    (h : checkList hk x ys = true) : ∀ y ∈ ys, ¬ Conflict d x y
theorem checkAll_sound {d k : Nat} (hk : k ≤ d) (S : List (Point d))
    (h : checkAll hk S = true) :
    ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conflict d x y
theorem directChecker_sound {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : directChecker hk S = true) : Packing d S
theorem nonconflictB_true_of_ne {d : Nat} {x y : Point d} (hne : x ≠ y)
    (h : nonconflictB d x y = true) : ¬ Conflict d x y
theorem bucketsOK_pair {d k : Nat} {bs : List (Point k × List (Point d))}
    (h : bucketsOK bs = true) {b1 b2 : Point k × List (Point d)}
    (h1 : b1 ∈ bs) (h2 : b2 ∈ bs) : bucketOK b1 b2 = true
theorem bucketOK_true {d k : Nat} {b1 b2 : Point k × List (Point d)}
    (h : bucketOK b1 b2 = true) (hnear : keyNear b1.1 b2.1 = true) :
    ∀ x ∈ b1.2, ∀ y ∈ b2.2, nonconflictB d x y = true
theorem checker_pair_coverage {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : checker hk S = true) {x y : Point d} (hx : x ∈ S) (hy : y ∈ S)
    (hxy : x ≠ y) (hc : Conflict d x y) : False
theorem bucketOK_true_of_packing {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) {b1 b2 : Point k × List (Point d)}
    (hb1 : b1 ∈ group hk S) (hb2 : b2 ∈ group hk S) : bucketOK b1 b2 = true
theorem bucketsOK_of_packing {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) : bucketsOK (group hk S) = true
```

### Closed kernel-evaluated examples

`exPt2 a b : Point 2 := fun i => if i.val = 0 then a else b`,
`exA = exPt2 0 0`, `exB = exPt2 2 2`, `exC = exPt2 0 2`, `exD = exPt2 1 0`
(all coordinates in `[0,6]`; pairs are cyclic L-infinity distances).

```lean
theorem example_good_direct : directChecker (by decide : 1 ≤ 2) [exA, exB] = true := by decide
theorem example_good_bucket : checker (by decide : 1 ≤ 2) [exA, exB] = true := by decide
theorem example_same_bucket_ok : checker (by decide : 1 ≤ 2) [exA, exC] = true := by decide
theorem example_bad_conflict : checker (by decide : 1 ≤ 2) [exA, exD] = false := by decide
theorem example_good_packing : Packing 2 [exA, exB]
theorem example_k2_good : checker (by decide : 2 ≤ 2) [exA, exB] = true := by decide
theorem example_k2_bad : checker (by decide : 2 ≤ 2) [exA, exD] = false := by decide
theorem example_bad_not_packing : ¬ Packing 2 [exA, exD]
```

These are closed `by decide` proofs (kernel reduction, not `native_decide`).

## Proof structure / why soundness holds

1. `conflictB_eq_true_iff` and `keyNear_of_conflict`: any conflicting pair has
   coordinatewise cyclic distance `< 2`, hence its first-`k` keys are `keyNear`.
2. `mem_bucketAdd_self`, `bucketAdd_preserves`, `group_members`,
   `mem_group_of_mem`: bucket membership is computed from coordinates by
   `bucketAdd`/`group`. Every point of `S` lies in the bucket whose key is
   `keyOf hk x`, and every element of a bucket `(a, ys)` of `group hk S` is in
   `S` with `keyOf hk y = a`.
3. `keyNear_self`: every key is a neighbor of itself, so the all-ordered-bucket-
   pair loop includes same-bucket pairs as well as adjacent-key buckets.
4. `bucketsOK_pair`, `bucketOK_true`, `nonconflictB_true_of_ne`,
   `checker_pair_coverage`: a conflicting distinct pair would be found in its
   two computed buckets, forcing `nonconflictB` true while `conflictB` is true
   and `pointEqB` is false, a contradiction.
5. `checker_sound` combines step 4 with `nodupB_eq_true_iff` to produce
   `Packing d S`. `checker_complete` / `checker_iff_packing` prove the converse.

## Reuse recipe for a concrete Z7^d witness

1. Build `S : List (QDP5.Point d)` (`Point d = Fin d → Fin 7`) from the integer
   coordinate list; a point `v` becomes `fun i : Fin d => ⟨v_i, proof < 7⟩`.
2. Pick a prefix length `k ≤ d` (e.g. `k = 2` or `3` for `d = 5, 6`; choose
   `k` larger to reduce bucket occupancy) and `hk : k ≤ d` (`by decide`).
3. Prove `h : QDP5.checker hk S = true` (closed witness: `by decide`/kernel
   reduction; the `Bool` functions are structural-recursion reducible).
4. `QDP5.checker_sound hk h : QDP5.Packing d S` gives `S.Nodup` (`.1`) and
   absence of conflicting distinct pairs (`.2`); `S.length` is the certified
   packing size. `checker_iff_packing` gives the exact equivalence for
   sanity/rejection tests.

The prior Round-2 compatibility: `QDP5.Conflict d x y` is definitionally the
same condition as `Pod5.p5Z7Conflict d x y` when `cyc7` is identified with
`p5Cyc 7`; both use `Fin d → Fin 7` and the same `Packing` shape.

## Complexity honesty

`group` is structural recursion over `S`; each `bucketAdd` scans the current
bucket association list, and the number of buckets is `B ≤ min(M, 7^k)`.
`bucketsOK` iterates over all ordered bucket pairs and short-circuits on
`keyNear`; the inner cross-product runs only for near-key bucket pairs. There
are at most `3^k` keys near a given key, so for fixed `d, k` and bounded
bucket load (for a packing, bounded by a function of `d-k` only) the number of
cross-point checks is `O(M)`. The outer bucket-pair scan is `O(B^2 k)`, which is
`O(1)` in `M` for fixed `k` since `B ≤ 7^k`, though `7^k` is a real constant.
No asymptotic complexity claim is formalized in Lean; the kernel-evaluated
examples are small (two-point `d = 2` instances).

## Honest scope: kernel-proven vs kernel-evaluated

* **Kernel-proven (all 40 exported theorems):** generic cyclic-distance
  arithmetic and symmetry, `conflictB`/`Conflict` equivalence, `keyNear`
  reflexivity/symmetry/completeness for conflicts, bucket membership and
  preservation, pair coverage, and **soundness + completeness** of the generic
  spatial-bucket `checker`; also soundness of the simpler `directChecker`.
* **Kernel-evaluated:** the eight `example_*` theorems above are closed
  `by decide` reductions on concrete `Point 2` values, including both accepted
  and rejected checker outcomes and packing/non-packing consequences.
* **Not done by this worker / module:** no concrete `d=5 M=367`,
  `d=6 M=1120`, or `d=10 M=134705` coordinate list is embedded or certified in
  this file; no bit-packed witness encoding; no measured kernel runtime for the
  large witnesses; no asymptotic complexity theorem. Those concrete
  instantiations reuse the API above.
* No forms of `sorry`, `admit`, custom constants, `native_decide`, `#eval`, or
  compiler/IO/meta commands are present (static scan clean). Imports are only
  `Init` and `Init.Omega`.
