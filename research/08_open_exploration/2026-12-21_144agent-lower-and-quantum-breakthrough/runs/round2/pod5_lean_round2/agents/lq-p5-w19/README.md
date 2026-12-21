# lq-p5-w19 — Torus packing supermultiplicativity (Lean 4.32.2, `Init` only)

> **Round 2 (R2-7) clean copy.** This directory is the Round-2 clean copy of the
> Round-1 `lq-p5-w19` formalization. The primary Lean source is byte-identical
> to the Round-1 source (`sha256 222119b79cffb3689ff074455f45cf8a6dd1d7b471e85475990b45610a3fe157`);
> it contains no `#eval` or other diagnostic commands, so no source cleanup was
> needed. A fresh pinned Lean 4.32.2 compile exits `0`; the strict verifier
> v1.1.0 with `--rerun-lean` reports `ok: true`, `accepted: true`,
> `status: "verified"` for claim `pod5r2-lq-p5-w19` with 16 declared theorems
> and allowed axioms only (`verifier_result.json`, `lean_manifest.json`).

**Agent:** `lq-p5-w19` (Pod 5, lower-bound Lean formalizer)
**Directory:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w19/`
**Round-1 source:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w19/`
**Compiled file:** `lq-p5-w19.lean`
**Compiler:** `/opt/homebrew/bin/lean` (Lean 4.32.2, arm64-apple-darwin)
**Imports:** `Init`, `Init.Omega` only
**Compile command:** `cd <agentdir> && /opt/homebrew/bin/lean lq-p5-w19.lean > compile.log 2>&1`
**Compile exit code:** `0`
**Logs:** `compile.log` (exact stdout+stderr, `#print axioms` lines at bottom), `axioms.log` (all 16 axiom-audit lines)

## Task

Formalize supermultiplicativity of rational torus packing numbers at the packing
level: if `S` is a resolution-`q1` torus packing of size `M1` in dimension `d1`
and `T` is a resolution-`q2` torus packing of size `M2` in dimension `d2`, then
there is a resolution-`(q1*q2)` torus packing of size `M1*M2` in dimension
`d1+d2`. The task also asks for grid-refinement (coordinate-scaling) lemmas and
Cartesian concatenation/conflict-splitting lemmas, and for the equal-resolution
specialization.

## Canonical definitions included (WORKER_BRIEF §3)

All definitions of §3 are copied into `lq-p5-w19.lean` inside `namespace Pod5`:

- `p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)`
- `TorusPoint (q d : Nat) := Fin d → Fin (7 * q)`
- `p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop := ∀ i : Fin d, p5Cyc (7*q) (x i).val (y i).val < 2*q`
- `p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop := S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y`
- `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat` (unused canonical vocabulary, included verbatim for consistency with the pod).

## Exact theorem statements

Main result:

```lean
theorem p5TorusPacking_product {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    {S : List (TorusPoint q1 d1)} {T : List (TorusPoint q2 d2)}
    (hS : p5TorusPacking q1 d1 S) (hT : p5TorusPacking q2 d2 T) :
    ∃ U : List (TorusPoint (q1 * q2) (d1 + d2)),
      p5TorusPacking (q1 * q2) (d1 + d2) U ∧ U.length = S.length * T.length
```

Equal-resolution specialization (`q1 = q2 = q`):

```lean
theorem p5TorusPacking_product_same {q d1 d2 : Nat} (hq : 0 < q)
    {S : List (TorusPoint q d1)} {T : List (TorusPoint q d2)}
    (hS : p5TorusPacking q d1 S) (hT : p5TorusPacking q d2 T) :
    ∃ U : List (TorusPoint (q * q) (d1 + d2)),
      p5TorusPacking (q * q) (d1 + d2) U ∧ U.length = S.length * T.length
```

Grid-refinement (coordinate-scaling) lemmas:

```lean
theorem p5Cyc_mul (n m a b : Nat) :
    p5Cyc (n * m) (a * m) (b * m) = m * p5Cyc n a b

theorem p5Cyc_scale_lt (base m a b k : Nat)
    (h : p5Cyc (base * m) (a * m) (b * m) < k * m) :
    p5Cyc base a b < k

def p5RefinePoint {q m d : Nat} (hm : 0 < m) (x : TorusPoint q d) :
    TorusPoint (q * m) d

@[simp] theorem p5RefinePoint_val {q m d : Nat} (hm : 0 < m)
    (x : TorusPoint q d) (i : Fin d) :
    (p5RefinePoint hm x i).val = (x i).val * m

theorem p5RefinePoint_injective {q m d : Nat} (hm : 0 < m) :
    ∀ x y : TorusPoint q d, p5RefinePoint hm x = p5RefinePoint hm y → x = y

theorem p5TorusConflict_refine_iff {q m d : Nat} (hm : 0 < m)
    (x y : TorusPoint q d) :
    p5TorusConflict (q * m) d (p5RefinePoint hm x) (p5RefinePoint hm y) ↔
      p5TorusConflict q d x y

theorem p5TorusPacking_refine {q m d : Nat} (hm : 0 < m)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
    p5TorusPacking (q * m) d (S.map (p5RefinePoint hm))
```

Cartesian concatenation and conflict-splitting lemmas:

```lean
def p5ProdPoint {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) :
    TorusPoint (q1 * q2) (d1 + d2)

@[simp] theorem p5ProdPoint_castAdd {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) (i : Fin d1) :
    (p5ProdPoint hq1 hq2 x y (Fin.castAdd d2 i)).val = (x i).val * q2

@[simp] theorem p5ProdPoint_natAdd {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x : TorusPoint q1 d1) (y : TorusPoint q2 d2) (j : Fin d2) :
    (p5ProdPoint hq1 hq2 x y (Fin.natAdd d1 j)).val = (y j).val * q1

theorem p5ProdPoint_injective {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x x' : TorusPoint q1 d1) (y y' : TorusPoint q2 d2)
    (h : p5ProdPoint hq1 hq2 x y = p5ProdPoint hq1 hq2 x' y') :
    x = x' ∧ y = y'

theorem p5TorusConflict_prod_iff {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (x x' : TorusPoint q1 d1) (y y' : TorusPoint q2 d2) :
    p5TorusConflict (q1 * q2) (d1 + d2)
        (p5ProdPoint hq1 hq2 x y) (p5ProdPoint hq1 hq2 x' y') ↔
      p5TorusConflict q1 d1 x x' ∧ p5TorusConflict q2 d2 y y'

def p5ProdList {q1 q2 d1 d2 : Nat} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (S : List (TorusPoint q1 d1)) (T : List (TorusPoint q2 d2)) :
    List (TorusPoint (q1 * q2) (d1 + d2)) :=
  S.flatMap (fun x => T.map (fun y => p5ProdPoint hq1 hq2 x y))

theorem p5ProdList_nodup ...
theorem p5ProdList_conflict_free ...
theorem p5ProdList_packing ...
theorem p5ProdList_length ...
```

(Full exact binders for the four `p5ProdList_*` theorems are in `lq-p5-w19.lean`; they all take `hq1 : 0 < q1`, `hq2 : 0 < q2`, `hS : p5TorusPacking q1 d1 S`, `hT : p5TorusPacking q2 d2 T` as appropriate. `p5ProdList_length` takes only `hq1 hq2 S T`.)

## Proof idea

1. **Grid-refinement identity.** Write `n = 7*q`. For the cyclic distance
   `p5Cyc n a b = min d (n-d)` with `d = (a+n-b) % n`, scaling all three
   arguments by `m` gives
   `p5Cyc (n*m) (a*m) (b*m) = m * p5Cyc n a b`
   (`p5Cyc_mul`). The proof rewrites the numerator difference as
   `(a+n-b)*m`, applies `Nat.mul_mod_mul_right`, pulls the factor `m` out of
   the subtraction with `Nat.sub_mul`, and uses `Nat.mul_min_mul_right`.
   `p5Cyc_scale_lt` is the strict-inequality form after cancelling `m`.
2. **Refinement of points.** `p5RefinePoint hm x` multiplies every coordinate
   numerator by `m` (bound `x_i*m < (7*q)*m = 7*(q*m)`). Multiplication by a
   positive `m` is injective on numerics (`Nat.mul_right_cancel`), and
   `p5TorusConflict_refine_iff` shows refining both points preserves conflicts
   exactly. Hence `p5TorusPacking_refine`.
3. **Product point.** For `x : TorusPoint q1 d1`, `y : TorusPoint q2 d2`, split
   `Fin (d1+d2)` with `Fin.addCases` into the first `d1` coordinates
   `(x i).val * q2` and the last `d2` coordinates `(y j).val * q1`; both lie in
   `Fin (7*(q1*q2))` because `q1,q2 > 0` (`p5ProdPoint`).
4. **Conflict splitting.** `p5TorusConflict_prod_iff`: a conflict at resolution
   `q1*q2` is equivalent to a conflict of the `S`-factor at `q1` *and* a
   conflict of the `T`-factor at `q2`. The forward direction applies the scaling
   identity on each block; the reverse direction uses `Fin.addCases` on the
   coordinate index and the scaled bound. In particular, product points are
   distinct from distinct pairs (`p5ProdPoint_injective`).
5. **Concatenated product list.** Define
   `p5ProdList = S.flatMap (fun x => T.map (fun y => p5ProdPoint hq1 hq2 x y))`.
   - `Nodup` (`p5ProdList_nodup`): rewrite via `List.nodup_iff_pairwise_ne` and
     `List.pairwise_flatMap`; the inner lists are nodup by
     `List.pairwise_map` + product injectivity, and distinct outer elements have
     disjoint ranges.
   - Conflict-freeness (`p5ProdList_conflict_free`): unwrap two members with
     `List.mem_flatMap`/`List.mem_map`, split the assumed product conflict with
     `p5TorusConflict_prod_iff`, and use `hS.2`/`hT.2` after case-splitting
     `x = x'` and `y = y'`.
   - `p5ProdList_packing` combines the two.
   - Length (`p5ProdList_length`): `List.length_flatMap` reduces the length to a
     sum of `T.length` over `S`; `List.map_congr_left`, `List.map_const'` and
     `List.sum_replicate_nat` give `S.length * T.length`.
6. **Main theorem.** `p5TorusPacking_product` is the triple
   `⟨p5ProdList hq1 hq2 S T, p5ProdList_packing ..., p5ProdList_length ...⟩`;
   `p5TorusPacking_product_same` instantiates `q1 = q2 = q`.

## Axiom audit (from `axioms.log`)

Every exported theorem was checked with `#print axioms` at the bottom of the
file. All results are within the required subset
`{propext, Classical.choice, Quot.sound}`.

| Theorem | Axioms |
|---|---|
| `Pod5.p5Cyc_mul` | `propext` |
| `Pod5.p5Cyc_scale_lt` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5RefinePoint_val` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5RefinePoint_injective` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5TorusConflict_refine_iff` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5TorusPacking_refine` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdPoint_castAdd` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdPoint_natAdd` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdPoint_injective` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5TorusConflict_prod_iff` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdList_nodup` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdList_conflict_free` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdList_packing` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5ProdList_length` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5TorusPacking_product` | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5TorusPacking_product_same` | `propext, Classical.choice, Quot.sound` |

No `unsafe`, `partial`, `native_decide`, or extra axiom declarations are used.
The only imports are `Init` and `Init.Omega`.

## Status

**Proved (Lean), fully compiled, exit code 0, no missing parts.**
All 16 exported theorems compile in Lean 4.32.2 from a clean subprocess with
`Init` only. No blockers.

## Files

- `lq-p5-w19.lean` — primary Lean file (zero missing proofs; 16 audited theorems)
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w19.lean`
- `axioms.log` — exact `#print axioms` output lines for all 16 theorems
- `exit_code.txt` — compile exit code (`0`)
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest (`claim_id: pod5r2-lq-p5-w19`)
- `verifier_result.json` — strict verifier v1.1.0 report with `--rerun-lean` (`ok: true`)
- `README.md` — this file
- `submission.json` — machine-readable submission
