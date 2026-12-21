# Half-grid rounding lemma: `M_torus(d) = alpha(C7^⊠d)` for every d

**Provenance:** discovered by worker `lq-p2-w13` in the rounding analysis of
`snap.py`; independently re-proved and computer-checked by the pod lead
(`agents/lq-pod2/rounding_lemma_check.py`,
`agents/lq-pod2/rounding_lemma_verification.json`).
**Status:** proved (written proof) + computer-assisted sanity checks.

## Statement

Let `M_torus(d)` be the maximum number of points in `(R/(7/2)Z)^d` whose
pairwise cyclic `L∞` distance is at least 1 (equivalently, a packing of `M`
open unit `L∞` cubes in the `d`-torus of side `7/2`). Let `alpha(C7^⊠d)` be the
independence number of the `d`-th strong power of `C7`, i.e. the maximum size
of a zero-conflict subset of `Z_7^d`. Then

```
M_torus(d) = alpha(C7^⊠d)   for every integer d >= 1.
```

In particular, no continuous-torus packing can give a lower bound on `Theta(C7)`
beyond the finite-power discrete independence numbers: the continuous-torus
relaxation proposed in the mission is exact at every finite `d` and yields no
extra freedom.

## Proof

**Lower bound (`>=`).** Given a zero-conflict set `S ⊆ Z_7^d`, map
`x ∈ Z_7^d` to `x/2 ∈ (R/(7/2)Z)^d` (coordinates are rational with denominator
2). If two points differ in some coordinate by cyclic distance `>= 2` in `Z7`,
their images differ in that coordinate by cyclic distance at least
`min(1, 7/2 - 1) = 1` in the torus of side `7/2`. Distinctness is preserved, so
`M_torus(d) >= alpha(C7^⊠d)`.

**Upper bound (`<=`).** Scale coordinates by 2: write `X = 2x ∈ (R/7Z)^d`. Two
points are compatible iff for every pair there is a coordinate whose cyclic
distance on the circle `R/7Z` is at least 2. Define the integer rounding map

```
R : R/7Z -> Z_7,   R(X) = floor(X + 1/2) mod 7.
```

Fix a pair `X, Y` and a coordinate `k` with cyclic distance `delta >= 2`. Let
`delta' = min(delta, 7 - delta) ∈ [2, 7/2]` and orient the pair so that
`X = Y + delta'` in a lift to `R` (after swapping the roles of `X, Y` if
needed). Then

```
R(X) - R(Y) = floor(Y + delta' + 1/2) - floor(Y + 1/2) ∈ {floor(delta'), floor(delta') + 1} ⊆ {2, 3, 4}.
```

Every integer in `{2,3,4}` has cyclic distance `min(k, 7-k) >= 2` in `Z_7`.
Hence for every pair there is a coordinate where the rounded vectors differ by
cyclic distance `>= 2`, so `R` applied coordinatewise gives a zero-conflict
subset of `Z_7^d`. It is injective: if two rounded vectors coincided, every
coordinate would have cyclic distance `0 < 2`, contradicting the previous
sentence. Thus `M_torus(d) <= alpha(C7^⊠d)`. ∎

## Computer-assisted sanity checks (`rounding_lemma_check.py`)

- Exhaustive fine grid `N=1400` (`step 7/1400 = 0.005`) on the one-coordinate
  inequality: `841,400` pairs with scaled cyclic distance `>= 2`, **0
  violations**.
- `200,000` random real pairs (`Y ~ U[0,7)`, `delta ~ U[2,3.5]`): **0
  violations**.
- Mapped seeds `d4 M=108`, `d5 M=367` round back to the same zero-conflict
  `Z_7^d` codes.

## Corollaries for the campaign

1. Every exact continuous-torus witness is equivalent to a `Z_7^d` witness of
   the same size `M` via `R(2x)`; conversely every `Z_7^d` witness gives a
   half-integral torus witness via `x/2`. Exact snapping at denominator 2 is
   always sufficient for any valid torus packing.
2. Continuous-torus packing thresholds in `TARGETS.md` coincide with the
   discrete thresholds; beating the certified baseline at dimension `d`
   requires a zero-conflict `Z_7^d` code of size at least the threshold for
   that `d` (or a rational witness rounding to one).
3. Rational-subgroup (lattice) torus packings are strictly weaker than general
   discrete codes: exhaustive `d=3` HNF enumeration (w05, cross-checked w01,
   w14) gives maximum lattice `M=31 < 33 <= alpha(C7^3)`; `d=2` lattice max
   is `10 = alpha(C7^2)`.
