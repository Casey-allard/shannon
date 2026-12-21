# lq-p5-w16 — `small_witnesses` (Pod 5, pure Lean 4.32.2 `Init`)

**Agent:** `lq-p5-w16` (Pod 5 / `lq-pod5`)
**Status:** all required and stretch targets proved in Lean (`proved (Lean)`), compile exit code **0**.
**Primacy file:** [`lq-p5-w16.lean`](lq-p5-w16.lean) — pure core `Init` + `Init.Omega`, no Mathlib/Std/Lake.
**Axioms:** every exported theorem depends only on `[propext, Quot.sound]`; no `sorryAx`, no `Classical.choice`, no `Lean.ofReduceBool`.
**Blockers:** none.

---

## 1. Exact statements

Canonical definitions copied verbatim from `pod5_lean/WORKER_BRIEF.md` §3:

```lean
def p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)
def Z7Point (d : Nat) := Fin d → Fin 7
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k
```

(To make kernel `decide` work in core `Init`, we add two helper decidable instances:
`z7PointDecEq : DecidableEq (Z7Point d)` via `decidable_of_iff (∀ i, x i = y i)` and
`funext`; and `p5Z7ConflictDecidable` / `p5Z7PackingDecidable` wrappers that expose the
already-decidable unfolded propositions to typeclass search. The definitions themselves
are the canonical ones.)

### Small packing facts (all `by decide`, kernel-checked)

| Theorem | Statement | Witness |
|---|---|---|
| `Pod5.p5Small_d1_M3` | `p5Z7Packing 1 S1 ∧ S1.length = 3` | `S1 = {0, 2, 4}` |
| `Pod5.p5Small_d2_M7` | `p5Z7Packing 2 S2_7 ∧ S2_7.length = 7` | `S2_7 = {(t, 2t mod 7) : t = 0..6}` |
| `Pod5.p5Small_d2_M10` | `p5Z7Packing 2 S2_10 ∧ S2_10.length = 10` | explicit 10-point set below |
| `Pod5.p5Small_d3_M33` | `p5Z7Packing 3 S3_33 ∧ S3_33.length = 33` | explicit 33-point set below |

Explicit data (same as `witnesses_raw.json` / `witness_*.json`):

- `S1 = [(0), (2), (4)]`.
- `S2_7 = [(0,0), (1,2), (2,4), (3,6), (4,1), (5,3), (6,5)]`.
- `S2_10 = [(5,5), (5,0), (3,1), (0,6), (6,2), (3,6), (0,4), (4,3), (1,2), (2,4)]`.
- `S3_33 =`
  `[(0,1,0), (0,3,1), (0,4,4), (0,5,2), (0,6,4), (1,0,2), (1,2,3), (1,2,5), (1,4,6), (1,6,0),`
  `(2,2,1), (2,4,2), (2,4,4), (2,6,5), (3,1,4), (3,1,6), (3,4,0), (3,6,1), (3,6,3), (4,1,2),`
  `(4,3,3), (4,3,5), (4,6,6), (5,0,4), (5,1,0), (5,3,1), (5,5,2), (5,5,4), (6,0,2), (6,2,3),`
  `(6,2,5), (6,4,6), (6,6,6)]`.

### Product lemma and `ThetaGe` corollaries

```lean
def joinPoint {d e : Nat} (x : Z7Point d) (y : Z7Point e) : Z7Point (d + e)
def joinList {d e : Nat} : List (Z7Point d) → List (Z7Point e) → List (Z7Point (d + e))
theorem Pod5.joinPoint_left    : joinPoint x y ⟨a.val, _⟩ = x a
theorem Pod5.joinPoint_right   : joinPoint x y ⟨d + b.val, _⟩ = y b
theorem Pod5.joinPoint_inj     : joinPoint x y = joinPoint x' y' → x = x' ∧ y = y'
theorem Pod5.joinPoint_conflict: p5Z7Conflict (d+e) (joinPoint x y) (joinPoint x' y')
                                   → p5Z7Conflict d x x' ∧ p5Z7Conflict e y y'
theorem Pod5.joinList_length   : (joinList S T).length = S.length * T.length
theorem Pod5.mem_joinList      : u ∈ joinList S T ↔ ∃ x ∈ S, ∃ y ∈ T, u = joinPoint x y
theorem Pod5.joinList_nodup    : S.Nodup → T.Nodup → (joinList S T).Nodup
theorem Pod5.p5Z7Packing_prod  : p5Z7Packing d S → p5Z7Packing e T →
    p5Z7Packing (d + e) (joinList S T) ∧ (joinList S T).length = S.length * T.length
theorem Pod5.thetaGe_of_packing: p5Z7Packing d S → S.length = M → ThetaGe M d

theorem Pod5.p5Small_thetaGe_d1_M3  : ThetaGe 3 1
theorem Pod5.p5Small_thetaGe_d2_M7  : ThetaGe 7 2
theorem Pod5.p5Small_thetaGe_d2_M10 : ThetaGe 10 2
theorem Pod5.p5Small_thetaGe_d3_M33 : ThetaGe 33 3
```

**Proof idea.** `joinPoint` splits `i : Fin (d+e)` into its left `d` and right `e`
coordinates. `joinList` is the Cartesian product list (recursive in the first argument).
`joinList_length` is induction on `S`; `mem_joinList` characterizes membership as a pair
of members; `joinList_nodup` combines `List.nodup_append`, `Pairwise.map` and injectivity
of `joinPoint`; the packing property uses `joinPoint_conflict`: if two joined points
conflict then both halves conflict, so each half must be equal by the constituent
packing property, contradicting distinctness. `thetaGe_of_packing` performs induction on
`k`: the base `k = 0` is the singleton packing in dimension `0`; the step composes the
`k`-fold product with the given packing, using `p5Z7Packing_prod` and the definitional
identities `d * (k+1) = d*k + d`, `M^(k+1) = M^k * M`.

**Interpretation / honest scope.** These certify the small lower bounds
`3` (d=1), `7^(1/2) ≈ 2.6458` (d=2), `10^(1/2) ≈ 3.1623 > 3.1622` (d=2), and
`33^(1/3) ≈ 3.2075` (d=3). They are consistent with, and do not exceed, the certified
record `3.2588407547461085`; no new record is claimed. The theorems assert existence of
the listed packings only; maximality (`alpha(C7^2)=10`, `alpha(C7^3)=33`) is **not**
proved here. `ThetaGe` is the pure-integer formulation: `ThetaGe 10 2` gives, for every
`k`, a `Z_7^(2k)` packing of size `10^k`, i.e. `Theta(C7) ≥ 10^(1/2)`.

---

## 2. Witness provenance and independent exact verification

- `d=1, M=3`: explicit `{0,2,4}`.
- `d=2, M=7`: explicit linear code `{(t, 2t mod 7)}`.
- `d=2, M=10`: found by randomized greedy independent-set search on `C7 ⊠ C7`
  (earliest success trial 30), then stored explicitly.
- `d=3, M=33`: found by exact SciPy/HiGHS MILP (`scipy.optimize.milp`) for a maximum
  independent set of the conflict graph of `Z_7^3` (343 vertices, 4459 conflict edges),
  with feasibility constraint `sum x = 33`; HiGHS status Optimal, 32.96 s, solution
  integral, then stored explicitly.

`verify_witnesses.py` independently re-checks each set with pure Python integers using two
methods: (1) direct cyclic-coordinate pairwise check; (2) big-integer bitmask over the
lexicographic vertex index, requiring `(adj[p] & selected_mask) == (1 << p)` for every
selected `p`. No floating point is involved in certification.

```
$ CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witnesses.py
d1_M3: d=1 M=3 method1_conflicts=0 method2_mask_violations=0 PASS=True
d2_M7: d=2 M=7 method1_conflicts=0 method2_mask_violations=0 PASS=True
d2_M10: d=2 M=10 method1_conflicts=0 method2_mask_violations=0 PASS=True
d3_M33: d=3 M=33 method1_conflicts=0 method2_mask_violations=0 PASS=True
ALL_PASS= True
[exit 0]
```

`witness_d*.json` files follow `WITNESS_FORMAT.md` §1 (`kind: discrete_z7`,
`witness_id`, `d`, `claimed_M`, `points`, `source`, `notes`).

---

## 3. Compile and axiom logs

Compile command (from this directory):

```
/opt/homebrew/bin/lean lq-p5-w16.lean > compile.log 2>&1 ; echo $? > compile_exit.txt
```

- Lean version: 4.32.2 (arm64-apple-darwin24.6.0).
- **Exit code: 0** (`compile_exit.txt`).
- Wall time: 44.6 s (`compile_time.txt`); includes kernel `decide` on the 33-point set.
- `compile.log` contains only the 17 `#print axioms` lines (no warnings/errors).
- `axioms.log` is extracted from `compile.log`:

```
'Pod5.p5Small_d1_M3' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_d2_M7' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_d2_M10' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_d3_M33' depends on axioms: [propext, Quot.sound]
'Pod5.joinPoint_left' depends on axioms: [propext, Quot.sound]
'Pod5.joinPoint_right' depends on axioms: [propext, Quot.sound]
'Pod5.joinPoint_inj' depends on axioms: [propext, Quot.sound]
'Pod5.joinPoint_conflict' depends on axioms: [propext, Quot.sound]
'Pod5.joinList_length' depends on axioms: [propext, Quot.sound]
'Pod5.mem_joinList' depends on axioms: [propext, Quot.sound]
'Pod5.joinList_nodup' depends on axioms: [propext, Quot.sound]
'Pod5.p5Z7Packing_prod' depends on axioms: [propext, Quot.sound]
'Pod5.thetaGe_of_packing' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_thetaGe_d1_M3' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_thetaGe_d2_M7' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_thetaGe_d2_M10' depends on axioms: [propext, Quot.sound]
'Pod5.p5Small_thetaGe_d3_M33' depends on axioms: [propext, Quot.sound]
```

All theorem axiom sets are subsets of `{propext, Classical.choice, Quot.sound}`.
No `sorry`, `admit`, `axiom` declaration, `unsafe`, `partial`, or `native_decide` occurs in
the Lean source. The spec is `import Init` + `import Init.Omega` only.

`lean_manifest.json` is the lead's module manifest for `pod5-lq-p5-w16`; its current
content reflects this final successful compile (exit 0, no `sorryAx`).

---

## 4. Files

| File | Purpose |
|---|---|
| `lq-p5-w16.lean` | primary Lean source (all theorems and `#print axioms`) |
| `compile.log` | exact stdout+stderr of `lean lq-p5-w16.lean` |
| `compile_exit.txt`, `compile_time.txt` | exit code `0`, timing |
| `axioms.log` | extracted axiom lines for all 17 exported theorems |
| `witnesses_raw.json` | exact integer witness coordinates used in Lean |
| `witness_d1_M3.json`, `witness_d2_M7.json`, `witness_d2_M10.json`, `witness_d3_M33.json` | `WITNESS_FORMAT.md` discrete witness files |
| `SHA256SUMS` | hashes of Lean file and witness JSONs |
| `build_witnesses.py` | writes `witnesses_raw.json` |
| `verify_witnesses.py` | exact two-method Python verification |
| `verify_witnesses.out` | captured verifier output (`ALL_PASS= True`) |
| `emit_witness_format.py` | emits per-witness `WITNESS_FORMAT` JSONs and `SHA256SUMS` |
| `lean_manifest.json` | lead-supplied manifest metadata (final state) |
| `submission.json` | machine-readable submission |
| `README.md` | this file |

SHA-256 (final files): see `SHA256SUMS`; the primacy Lean file is
`8e9d3c9b220893e9e252f6bd2310253c2a1b3e0b69ba90e2cbf11c68077fd8cb  lq-p5-w16.lean`.
