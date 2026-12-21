# lq-pod5 — Pod 5 lead: integrated pure-Lean 4.32.2 lower-bound formalizer

## Deliverable
`Pod5Master.lean` — self-contained Lean 4.32.2 file importing only `Init` and
`Init.Omega` (both Lean core), zero `sorry`/`admit`/declared axioms/`native_decide`.
Compile command (from this directory):
`/opt/homebrew/bin/lean Pod5Master.lean` → exit code 0 (see `exit_code.txt`,
`time.log`, `compile.log`). Wall time ~2.9 s.

## Mathematical content
Exact rational continuous torus `T = (R/(7/2)Z)^d` packing → `Theta(C7) ≥ M^(1/d)`
blow-up theorem, formalized without real numbers or analysis.

A rational point at resolution `q > 0` is an integer vector `x : Fin d → Fin (7*q)`
representing the real torus point with coordinates `x_i/(2q) mod 7/2`. Its cyclic
`L∞` distance to `y` is `p5Cyc (7*q) x_i y_i / (2*q)`, where
`p5Cyc n a b = min |a-b| (n-|a-b|)`. A **torus packing** is a Nodup list of such
points such that every distinct pair has some coordinate with
`p5Cyc (7*q) x_i y_i ≥ 2*q` (cyclic `L∞ ≥ 1`).

Pure-integer statements of the lower bound:
* `ThetaGe M d := ∀ k, ∃ S : List (Z7Point (d*k)), p5Z7Packing (d*k) S ∧ S.length = M^k`
* `ThetaGeRat a b d := ∀ k, ∃ S : List (Z7Point (d*k)), p5Z7Packing (d*k) S ∧ a^(d*k) ≤ b^(d*k) * S.length`

## Main theorems (all in `namespace Pod5`, all kernel-checked)
* `p5FloorLemma` — **key arithmetic**: for `q > 0`, `u v : Fin (7*q)`,
  `p5Cyc 7 (u.val/q) (v.val/q) < 2 → p5Cyc (7*q) u.val v.val < 2*q`.
  (The floor-coordinate map `x ↦ x/q` sends a conflict in `Z_7^d` to a conflict
  on the resolution-`q` torus; contrapositive: kept-apart torus points have
  non-equal, non-adjacent floor labels.)
* `p5FloorPoint_map_packing` / `p5TorusPacking_exists_z7_packing` — every
  resolution-`q` torus packing of size `M` maps injectively by coordinatewise
  floor division to a `Z_7^d` packing of size `M`.
* `p5Z7Packing_product` — Cartesian product of discrete packings:
  dimensions add and sizes multiply (`M1 * M2`).
* `p5Z7Packing_pow` — one `M`-point packing in dimension `d` yields for every
  `k` an `M^k`-point packing in dimension `d*k`.
* `p5ThetaGe_of_z7Packing` — discrete packing → `ThetaGe`.
* `p5ThetaGeRat_of_ineq` — `0 < b → a^d ≤ M·b^d → ThetaGe M d → ThetaGeRat a b d`.
* `p5Master_torus_to_thetaGe` — **MAIN THEOREM**: `0 < q → p5TorusPacking q d S →
  ThetaGe S.length d`.
* `p5Master_torus_to_thetaGeRat` — rational/decimal form for any certified
  resolution-`q` torus packing `S` satisfying `a^d ≤ S.length · b^d`.
* `p5Master_z7_to_thetaGe` / `p5Master_z7_to_thetaGeRat` — discrete-witness forms.
* `p5BaselineD5Ineq` — kernel `decide`: `32588407547461085^5 ≤ 368·(10^16)^5`.
* `p5TorusD5_368_baseline` — any size-368 torus packing in `d = 5` certifies
  `Theta(C7) ≥ 32588407547461085/10^16 = 3.2588407547461085` (the Round-1 baseline).

## Proof chain (how a Pod-2 witness becomes a Lean lower bound)
1. Pod-2 JSON gives exact `Fraction` coordinates in `[0, 7/2)` with pairwise
   cyclic `L∞ ≥ 1`. Clear denominators to even `D = 2q`, numerators
   `U_i ∈ [0, 7q)`; then `S = [(fun i => U_i)]` satisfies `p5TorusPacking q d S`
   (equivalently formalized in the worker modules `lq-p5-w12`, `lq-p5-w15`).
2. `p5TorusPacking_exists_z7_packing` turns it into a `Z_7^d` packing of size `M`.
3. `p5Z7Packing_pow` takes Cartesian powers: `M^k` points in `Z_7^(d*k)`.
4. `p5Master_torus_to_thetaGe` yields `ThetaGe M d`, i.e. `α(C7^⊠(d*k)) ≥ M^k`
   for every `k`, which is the exact meaning of `lim_m α(C7^⊠m)^(1/m) ≥ M^(1/d)`.
5. `p5Master_torus_to_thetaGeRat` with `a = 32588407547461085`, `b = 10^16`
   (or any stronger decimal) yields the decimal certificate.

## Axioms
`axioms.log` (= `compile.log`) contains the 32 `#print axioms` lines: all
depend only on `propext`, `Classical.choice`, `Quot.sound` (17 with all three,
12 with `propext, Quot.sound`, 2 with `propext`, none with no axioms).
No `sorryAx` and no `Lean.ofReduceBool`.

## Cross-worker redundancy
The lead module is independent of the 23 worker modules. Separate worker
modules (w03/w04/w11/w20/w23) re-prove the floor arithmetic and transfer,
the product/power chain and the end-to-end headline theorems from scratch;
see `../../LEAN_INVENTORY.md` for the full list of compiled modules and
theorem names.
