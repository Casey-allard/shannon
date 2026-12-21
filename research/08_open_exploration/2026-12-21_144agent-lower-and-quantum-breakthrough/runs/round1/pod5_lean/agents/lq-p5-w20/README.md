# lq-p5-w20 — independent end-to-end torus/discrete lower-bound formalization

**Agent:** `lq-p5-w20` (Pod 5, lower-bound Lean formalizer)
**Task:** `headline_independent`
**Lean:** 4.32.2, `/opt/homebrew/bin/lean`, imports only `Init` and `Init.Omega`
**Status:** **proved (Lean)** — full chain compiled, exit code **0**, zero `sorry` / `admit` / axiom declarations / `unsafe` / `partial` / `native_decide`.

## Files

| file | contents |
|---|---|
| `lq-p5-w20.lean` | complete self-contained development (386 lines), with `#print axioms` lines for every exported theorem |
| `compile.log` | exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w20.lean` (exit 0; only the 21 `#print axioms` output lines) |
| `axioms.log` | exact `#print axioms` lines extracted from `compile.log` |
| `submission.json` | machine-readable manifest (21 exported theorems, statements, axioms, status, blockers) |
| `README.md` | this file |

## Setting and definitions

All definitions live in `namespace Pod5`.

* `p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)` — cyclic distance on `Z/n`.
* `Z7Point d := Fin d → Fin 7` (definitionally `Fin d → Fin 7`).
* `p5Z7Conflict d x y := ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2`.
* `p5Z7Packing d S := S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y`.
* `ThetaGe M d := ∀ k : Nat, ∃ S : List (Z7Point (d*k)), p5Z7Packing (d*k) S ∧ S.length = M^k`.

## Headline theorems (exact names)

### Raw-numerator torus certificate

```lean
theorem Pod5.p5TorusCertificate_thetaGe (q d : Nat) (hq : 0 < q)
    (pts : List (Fin d → Nat))
    (hrange : ∀ x ∈ pts, ∀ i, x i < 7 * q) (hnodup : pts.Nodup)
    (hsep : ∀ x ∈ pts, ∀ y ∈ pts, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)) :
    ThetaGe pts.length d
```

Each `x ∈ pts` is a vector of numerators of the torus point `(x i / (2q))_i ∈ (R/(7/2)Z)^d`.
The hypotheses are exactly: positive resolution `q`, coordinate range `< 7q`, distinct points,
and for every pair some coordinate has cyclic distance `≥ 2q` (i.e. real cyclic `L∞` distance `≥ 1`).
The conclusion is the pure-integer unbounded-power form `ThetaGe M d` of `Theta(C7) ≥ M^(1/d)`.

### Discrete `Z_7^d` certificate

```lean
theorem Pod5.p5DiscreteCertificate_thetaGe (d : Nat) (pts : List (Z7Point d))
    (hp : p5Z7Packing d pts) : ThetaGe pts.length d
```

A second entry point with explicit separation hypotheses is also exported:

```lean
theorem Pod5.p5DiscreteCertificate_thetaGe_of_sep (d : Nat) (pts : List (Z7Point d))
    (hnodup : pts.Nodup)
    (hsep : ∀ x ∈ pts, ∀ y ∈ pts, x ≠ y → ∃ i : Fin d, 2 ≤ p5Cyc 7 (x i).val (y i).val) :
    ThetaGe pts.length d
```

## Proof chain (all proved in `lq-p5-w20.lean`)

1. **Cyclic-distance arithmetic.** `p5Cyc_self`; two lemmas reducing `p5Cyc N a b < K` to a
   residue bound `(a + N - b) % N = t`; and the finite 49-case lemma
   `p5Cyc7_lt_two_cases` (kernel-checked by `decide`, no axioms): for `a,b < 7`,
   `p5Cyc 7 a b < 2` forces `a = b`, `a = b+1`, `b = a+1`, wrap `(a,b)=(0,6)`, or wrap `(a,b)=(6,0)`.
2. **Floor reduction.** `p5Floor_lt_nat` / `p5Floor_lt`: for `q > 0` and `u,v < 7q`, if
   `p5Cyc 7 (u/q) (v/q) < 2` then `p5Cyc (7q) u v < 2q`. Proof: write `u = q*a + r`,
   `v = q*b + s` with `r,s < q`; apply the finite case split to `a = u/q`, `b = v/q`; in each
   case split `s ≤ r` and compute the explicit residue of `(u + 7q - v) % (7q)` (either it is
   `< 2q` directly or its complement `7q - t` is `< 2q`).
3. **Floor map injectivity on a packing.** `p5FloorPoint q d x := fun i => x i / q` (totalized
   with a dummy value when the bound is absent; `p5FloorPoint_val` recovers `x i / q` under
   `x i < 7q`). Given the raw torus hypotheses, `pts.map (p5FloorPoint q d)` is nodup
   (if two distinct points had the same floor, `hsep` gives a coordinate with
   `2q ≤ p5Cyc (7q)` while the floor equality gives `p5Cyc 7 ... < 2`, contradicting `p5Floor_lt`),
   and it is a `Z_7^d` packing by the same contrapositive. Length is preserved by
   `List.length_map`; `p5DiscreteCertificate_thetaGe` finishes the torus theorem.
4. **Product/power engine.** `p5ProdPoint` appends points across `Fin (m+n)` using
   `Fin.addCases`; `p5TensorList S T` is `S.flatMap (fun x => T.map (p5ProdPoint x))`.
   Proved: length `|S|*|T|` (`p5TensorList_length`), membership
   (`p5TensorList_mem`), nodup (`p5TensorList_nodup`), and that a conflict between two
   tensor elements projects to conflicts in both factors, hence forces equality
   (`p5TensorList_conflict_eq`). Therefore `p5TensorPacking` yields
   `p5Z7Packing (m+n) (p5TensorList S T)`.
5. **Induction on `k`.** `p5PowList S0 0 = [p5ZeroZ7Point]` (the unique point of `Z_7^0`,
   `p5ZeroPacking`), and `p5PowList S0 (k+1) = p5TensorList (p5PowList S0 k) S0`
   (using definitional equality `d*(k+1) = d*k + d`). `p5PowList_length` gives
   `|S0|^k` and `p5PowList_packing` gives the `Z_7^(d*k)` packing. This proves
   `ThetaGe` and both certificate theorems.

## Axiom audit

`#print axioms` was run for all 21 exported theorems (see `compile.log` / `axioms.log`).
Every theorem depends only on a subset of `{propext, Classical.choice, Quot.sound}`;
`p5Cyc7_lt_two_cases` depends on no axioms. No `sorryAx`, no `Lean.ofReduceBool`, no
user axiom is present. (The use of `Classical.choice` comes from `by_cases` on function
equality in `p5TensorList_conflict_eq`; `propext`/`Quot.sound` arise from core
`funext`/`simp` lemmas. All are permitted by the worker brief.)

Compile command executed from this directory:

```
/opt/homebrew/bin/lean lq-p5-w20.lean > compile.log 2>&1; echo $?
# 0
```

## What compiled / what did not

* **Compiled:** the complete chain and both headline theorems above, exit code 0,
  no warnings.
* **Blockers:** none. All contracted deliverables for `headline_independent` are on disk.
* **Scope note:** the theorem is a conditional formal certificate: it does not by itself
  assert the existence of a record-beating torus witness, and no witness data is shipped.
  It is a lower-bound formalization only; no upper-bound bucket is used.
