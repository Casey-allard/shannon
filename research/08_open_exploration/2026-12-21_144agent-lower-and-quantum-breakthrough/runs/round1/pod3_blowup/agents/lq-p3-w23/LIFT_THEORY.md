# Asymptotic lift theory for C7 — exact lemmas and kill ledger

**Agent:** lq-p3-w23 (Pod 3, task-24, tree `tree-cf3b9aaf4be9b9c1`).
**Companion exact checks:** `lift_theory_checks.py` → `lift_theory_results.json`
(exact JSON; pinned interpreter
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

Notation: `C7` is the cycle on `Z7`; `C7^{⊠d}` is its strong power on `Z7^d`.
Two distinct words `x,y` are adjacent iff every coordinate has cyclic distance
`≤1`. An independent set is a set with, for every pair, some coordinate of
cyclic distance `≥2`. `B = 32588407547461085/10^16 = 3.2588407547461085`;
`α_d := α(C7^{⊠d})`, `α_1=3`, `α_2=10` (verified exhaustively below),
`α_3=33` (Baumert et al.; Polak–Schrijver 2019 Table 1), `ϑ(C7)=3.317667...`.

This is **constructive lower-bound / lift analysis**. No classical upper-bound
bucket is proposed or revived; all closed buckets 1–37 are avoided.

---

## 1. Strong-product composition

**Lemma 1.1 (block lemma).** If `I_i ⊆ Z7^{d_i}` is independent in
`C7^{⊠d_i}` (`i=1,…,k`), then the Cartesian product
`I_1 × ⋯ × I_k` is independent in `C7^{⊠D}`, `D = Σ d_i`, and has size
`∏ |I_i|`.

*Proof.* Take two distinct product words `x=(x_1,…,x_k)`, `y=(y_1,…,y_k)`.
Some factor `i` has `x_i ≠ y_i`. Since `I_i` is independent, there is a
coordinate of that factor with cyclic distance `≥2`; the same coordinate
separates `x,y` in the concatenation of length `D`. ∎

**Lemma 1.2 (rate of pure products).** For `r_i = |I_i|^{1/d_i}`,
`(∏|I_i|)^{1/D} = exp(Σ d_i log r_i / Σ d_i) ≤ max_i r_i`. Equality iff all
rates equal. Hence recursively formed pure products of seeds cannot exceed the
best factor rate.

**Exact finite checks (results §1).**
- All 29 independent sets of `C7` (size distribution `1,7,14,7` for sizes
  `0,1,2,3`); all `29² = 841` ordered products verified independent in
  `C7^{⊠2}` and all `29³ = 24389` triples in `C7^{⊠3}` (max product sizes
  `9` and `27`).
- Exhaustive exact branch-and-bound gives `α_2 = 10 > 3·3 = 9`, witnessing
  that `C7` is not multiplicative already at `d=2`.
- Seeds `d,|I| = (4,108),(5,367),(6,1118),(7,3686),(8,12143)` parsed from
  `seeds/` (sha256 in results) and independently verified by (i) exact
  half-open box disjointness `p+{0,1}^d` in `Z7^d` and (ii) direct cyclic
  Chebyshev loops. (Note: 3^d *closed* neighbourhoods test all-coordinate
  distance `≤2` and are **not** equivalent to independence; `{0,2}` is
  independent but closed neighbourhoods overlap. The exact bitmask object is
  the 2^d forward box.)
- Every seed satisfies `|I_i|·10^{16 d_i} < B_NUM^{d_i}`. All 107 multisets
  of seeds with total `D ≤ 24` were enumerated; for every one
  `M·10^{16D} < B_NUM^D`, so no pure product beats `B`. The best product in
  this range is the single `d=5` seed `367` (rate 3.2578659…).

---

## 2. Twisted strong-product glueings

**Lemma 2.1 (automorphism group).** `Aut(C7) = {x ↦ a x + b mod 7 :
a ∈ {1,6=-1}, b∈Z7}` (order 14). Every automorphism of `C7^{⊠d}` is a
coordinate permutation composed with coordinate-wise automorphisms; all are
isometries of the cyclic Chebyshev metric, hence preserve independence and
cardinality.

**Lemma 2.2 (twists of products).** If `φ_i` are isometries of the factors,
then `(φ_1×⋯×φ_k)(I_1×⋯×I_k)` is independent with the same size. More
generally a factor-wise twist `(f_1,…,f_k)` is valid **iff** each `f_i` is
injective on `I_i` and `f_i(I_i)` is independent. Twists coordinate-wise equal
to `a x+b` with `a ∈ {2,3,4,5}` are not isometries and generally destroy
independence. Couplings such as a shear `x_0 ↦ x_0+x_1` are also invalid.

**Exact falsifiers (results §2).**
- The affine map preserves the ±1/≥2 separation relation on `Z7` **iff**
  `a ∈ {1,6}`; for `a=2,3,4,5` the pair `(0,1)` already changes distance 1
  to distance 2 or 3 (conversely other pairs fail). *Correction to the task
  wording: `a=6 ≡ -1` is an automorphism, not a counterexample.*
- Applied to the `d=5, M=367` seed: `a=2` sends points
  `[0,0,1,0,4], [0,0,5,4,1]` (separated at coordinates 2,3,4, distance 3)
  to `[0,0,2,0,1], [0,0,3,1,2]` with all cyclic distances `[0,0,1,1,1] ≤1`
  — an explicit conflict. `a=3,4,5` similarly fail (explicit pairs in
  results). `a=1` and `a=6` keep the image independent.
- Tiny falsifier: on `{0,2,4} ⊂ C7`, `x↦2x` gives `{0,4,1}` containing the
  adjacent pair `{0,1}`; `a=3,4,5` likewise fail.
- All `392 = 2·14²` wreath-product isometries of `Z7²` (coordinate-wise
  `±x+b` plus swap) preserve the `9`-point product `{0,2,4}²`.
- Shear `x_0↦x_0+x_1 mod 7` on the `d=5` seed is bijective but its image is
  not independent (explicit conflicting pair in results).
- Invalid factor-wise twist: on `{0,2,4}×{0,2,4}`, applying `x↦2x` to the
  first factor only gives `(0,0)` and `(1,0)` conflicting.

Valid conditional twists therefore give only isometric re-encodings; no size
or rate gain.

---

## 3. Weighted vertex blow-up

Let `w_t ≥ 0` (`t∈Z7`) be integer weights. The weighted blow-up `B_w` has
vertex clusters `C_t` of size `w_t` (independent inside, complete join between
adjacent `t~t'`). For an independent base `A ⊆ Z7^d`, the full preimage of `A`
in `B_w^{⊠d}` is independent and has

`W(A) = Σ_{a∈A} ∏_{i=1}^d w_{a_i}`.

**Lemma 3.1 (realisation criterion in `Z7^{d+e}`).** Let `F_a ⊆ Z7^e` be
fibers and `I = {(a,u): a∈A, u∈F_a} ⊆ Z7^{d+e}`. Then `I` is independent in
`C7^{⊠(d+e)}` iff
(C1) each `F_a` is independent in `C7^{⊠e}`; and
(C2) for every pair `a≠b` in `A` that is **adjacent** in `C7^{⊠d}` (i.e.
confusable base words), every `u∈F_a`, `v∈F_b` satisfies `u≠v` and
`d_e(u,v) ≥ 2` in some coordinate (equivalently `F_a ∪ F_b` is an
independent set of `C7^{⊠e}`). Distinct *non-adjacent* base words need no
fiber condition: the base coordinates already separate them. *(The task
phrasing "cross-separation for nonadjacent base symbols" has the direction
reversed; the correct condition is for pairs adjacent in the base. Equality
`u=v` in a fiber is NOT a separation, since equality is allowed in every
strong-product coordinate.)*

If `|F_a| = ∏_i w_{a_i}` for all `a∈A` (for example via a product of local
fibers), then `|I| = W(A)`. If `F_a` are realised inside `Z7^e`, the lift is
an actual independent set of `C7^{⊠(d+e)}` and

`rate(I) = |I|^{1/(d+e)} = W(A)^{1/(d+e)}`.

**Lemma 3.2 (clique/fractional constraints).** For every clique `Q` of
`C7^{⊠d}`, `Σ_{a∈A∩Q} |F_a| ≤ α_e`. In particular for a uniform blow-up
`|F_a| = w^d`:
- if `A` is independent, `w^d ≤ α_e`, so `W(A) ≤ |A| α_e ≤ α_d α_e` and the
  rate is a weighted geometric mean `≤ max(α_d^{1/d}, α_e^{1/e})` — no gain
  over pure products;
- for general `A`, `2^d w^d ≤ α_e` (max cliques of `C7^{⊠d}` have size `2^d`),
  hence `W(A) ≤ (7/2)^d α_e` and
  `W(A)^{1/(d+e)} ≤ ((7/2)^d α_e)^{1/(d+e)}`, a ceiling tending to `3.5` as
  `d→∞` for fixed `e`. Also trivially `W(A) ≤ α_{d+e} ≤ 7^{d+e}`.

**Exact finite checks (results §3).**
- `e=1` exhaustive realizability (`d=1`): the 29 independent subsets of `C7`
  give 127 ordered cross-separable pairs `(F,G)` (disjoint, all cross
  distances ≥2); all `4^7 = 16384` fiber-size profiles on the 7 base
  symbols were tested by boolean matrix closed-walk search. Exactly `1640`
  profiles are realizable, exactly the profiles satisfying the local
  inequalities `s_a+s_{a+1} ≤ 3` (`∀a`). Maximum `Σ s_a = 10 = α_2`, profile
  `[1,1,2,1,2,1,2]`; uniform profiles realizable only for `w∈{0,1}` (so
  `w_max=1`). Explicit non-product lift of size `10` in `C7²` recorded
  (fibers `[4],[2],[0,5],[3],[1,6],[4],[2,6]` over all 7 symbols).
- Independent base `A` with `e=1,d=1`: `max W = 9` at `A={0,2,4}`,
  weights `(3,3,3)`; equals `α_1²=9 < α_2=10`.
- Uniform table using certified upper bounds `U_1=3,U_2=10,U_3=33`,
  `U_e=⌊(7/2)U_{e-1}⌋` (`U_4..U_9 = 115,402,1407,4924,17234,60319`):
  necessary general-base `w_max = ⌊U_e^{1/d}⌋//2` (integer root);
  e.g. `(d,e)=(5,1)`: `2^5=32>3` so `w≥1` impossible; `(1,2,w=5)`:
  necessary `2w≤10` allows `w=5`, but `W≤7·5=35>α_3=33=α(C7³)` so
  infeasible; `(1,1,w=2)`: `2w=4>3`; `(2,2,w=2)`: `2²·2²=16>10`.
  Exact `B` comparisons for every table entry are in results; the crude
  ceiling exceeds `B` in several large-`e` entries (e.g. `(1,2)` bound 35),
  so those are flagged as not killed by the ceiling alone, only by exact
  ambient `α` where known. **No unconditional claim that every naive blow-up
  is below B is made; the asymptotic fractional ceiling is 3.5 > B.**
- Realized example `A={0,2,4}, F={0,2,4}, w=3`: size `9` in `C7²`,
  independent, rate `3.0 < B`.

---

## 4. Rational torus ↔ discrete `Z7`

Let `T = R/(7/2)Z`, cyclic distance `d_T(x,y)=min(|x-y|,7/2-|x-y|)`.
A torus packing is a set `P ⊂ T^d` with `d_T(x_i,y_i) ≥ 1` in some coordinate
for every distinct `x,y`.

**Lemma 4.1 (`floor(2x)` theorem with boundaries).** For `x ∈ [0,7/2)` define
`φ(x)=⌊2x⌋ ∈ {0,…,6}`. If `d_T(x,y) ≥ 1` then
`d_{Z7}(φ(x),φ(y)) ≥ 2`; moreover `φ(x)≠φ(y)`.

*Proof.* Scaling by 2 maps the length-`7/2` circle onto the length-7 circle:
with `u=2x, v=2y ∈ [0,7)`, `d_T(x,y) ≥1` means `min(|u-v|,7-|u-v|) ≥ 2`,
so `|u-v| ∈ [2,5]`. For `u>v` with `u-v∈[2,5]`: `⌊u⌋-⌊v⌋ ≥ ⌊v+2⌋-⌊v⌋ = 2`,
and `⌊u⌋-⌊v⌋ ≤ 5` (if it were 6, `u ≥ ⌊u⌋ ≥ ⌊v⌋+6 > v+5`). Hence the integer
difference lies in `[2,5]`, whose cyclic distance mod 7 is `2` or `3`. Boundary
cases `v=0` or `u→7^-` are included: `u∈[2,5]` gives `⌊u⌋∈{2,3,4,5}`;
`u=7-ε, v∈[2,5]` gives `⌊u⌋=6`, `⌊v⌋∈{2,3,4}`, difference `∈{2,3,4}`. ∎
Therefore `φ^d` is injective on any torus packing and maps it to an
independent set of `Z7^d` of the same cardinality. Hence any torus-achievable
`M` is discretely achievable, and a torus packing cannot exceed `α_d`.

**Lemma 4.2 (reverse lift `x→x/2`).** For `z∈Z7`, map `z ↦ z/2 ∈ [0,3] ⊂
[0,7/2)`. If `d_{Z7}(z,w) ≥2` (so `|z-w|∈[2,5]`), then
`d_T(z/2,w/2) = min(|z-w|,7-|z-w|)/2 = d_{Z7}(z,w)/2 ≥ 1`. Thus every
independent set of `Z7^d` gives a torus packing of the same size.

**Corollary 4.3.** The sets of achievable cardinalities `M` coincide in
every dimension: `M` achievable on `T^d` iff `M ≤ α_d`. Consequently
`sup_d M_torus(d)^{1/d} = sup_d α_d^{1/d} = Θ(C7)`; torus packings cannot
beat discrete `α(C7^d)`.

**Exact finite checks (results §4).**
- `d=1` grid `j/14, j=0..48`: all 539 pairs with torus distance `≥1` have
  floor images at Z7 distance `≥2`; all 28 pairs in Z7 at distance `≥2`
  reverse-lift to torus distance `≥1`. Boundary examples recorded:
  `(7/20,27/20) → (0,2)`, `(69/20,49/20) → (6,4)`, `(349/100,249/100) →
  (6,4)`.
- Exact `Fraction` reverse lifts verified for seeds `d=4,5,6`
  (`108,367,1118` points) with `0≤x<7/2` and all pairwise cyclic `L∞≥1`
  (all pairs checked: 5778, 67161, 624403). For `d=7,8` the integer theorem
  `d_T(z/2,w/2)=d_7(z,w)/2` plus verified seed independence gives the same.
- `d=2`: exact `α_2=10`, reverse lift gives explicit 10-point rational torus
  packing (results), matching the theorem.

---

## 5. Circular graphs `C_{k,n}`

Define `C_{k,n}` (`n≥2k`) on `Z_n`, edges iff cyclic distance `< k`
(Polak–Schrijver 2019 convention). Then `C_{2,7}=C7`, `α(C_{k,n})=⌊n/k⌋`,
and `d_min ≥ k` iff independent in `C_{k,n}^{⊠d}`.

**Fact 5.1 (complement homomorphism criterion).** The complement
homomorphism `C̄_{k',n'} → C̄_{k,n}` exists iff `n'/k' ≤ n/k`. Consequently
`α(C_{k',n'}^{⊠d}) ≤ α(C_{k,n}^{⊠d})` for all `d`, and `α(C_{k,n}^{⊠d})`
and `Θ(C_{k,n})` depend only on `n/k`. In particular equal ratio `n/k=7/2`
gives the same `α` in every strong power as `C7=C_{2,7}`.

**Exact finite checks (results §5).**
- `α(C_{k,n})=⌊n/k⌋` verified exhaustively for all `3≤n≤12`,
  `2≤k≤⌊n/2⌋` (25 cases, no mismatch).
- Complement hom criterion brute-forced for all circular graph pairs with
  `5≤n,n'≤7` (25 cases, all match).
- Equal-ratio `C_{4,14}` (`n/k=14/4=7/2`): both complement homomorphisms
  `C̄_{2,7}↔C̄_{4,14}` found and verified explicitly
  (`[0,2,4,6,8,10,12]` and `[0,0,1,1,2,2,3,3,4,4,5,5,6,6]`); hence
  `α(C_{4,14}^{⊠d})=α(C7^{⊠d})` for all `d`.
- **Polak–Schrijver 382-in-`C_{108,382}^5` obstruction.** The set
  `S={t·(1,7,7²,7³,7⁴) mod 382 : t∈Z382}` was verified exactly independent
  in `C_{108,382}^5` (min cyclic distance `108≥k`). But
  `n/k=382/108=191/54 = 3.537037… > 7/2 = 189/54`, so
  `C̄_{108,382}↛C̄_{2,7}`; the paper's map `i↦⌊2i/k⌋=⌊i/54⌋` lands in
  `C_{2,⌈2n/k⌉}=C_{2,8}` (verified: image independent in `C_{2,8}^5`),
  alphabet 8, not 7. A naive `mod 7` reduction is not independent (conflict
  `t=0,6` in results). Since `382^{1/5}=3.28407…>B` (exact integer check
  true) while `367` does not beat `B` (`367^{1/5}=3.257866…`), the 382 set
  would beat `B` **if** it lifted, but it does not; it sits on the wrong
  (larger-ratio) side of the complement-homomorphism order. Kill, not record.

---

## 6. Bohman–Holzman / Zhu good boxes

For complements `C̄_{2n+1}` (vertices `Z/(2n+1)Z`), Zhu's box
`B(n_1,…,n_k)=[2n_1]×⋯×[2n_k]` has boundary `∂B` whose points have some
coordinate `∈{1,2n_i}`. A skeleton `S⊆∂B`, `|S|=2^k`, with
`x~y` (`x=y` or some `|x_i-y_i|=1`) for all pairs makes `S∪{0}` independent
in `C̄_{2n+1}^{⊠k}`, giving `α(C̄_{2n+1}^{⊠k}) ≥ 2^k+1`. The mechanism is
specific to the **complement**: in `C̄_{2n+1}`, `0` is non-adjacent only to
`±1`, so the boundary isolates `0`, and integer-close words are non-adjacent.
In `C7` the roles reverse: `0` is adjacent to `±1` and independent sets need
separated coordinates; the analogous skeleton condition is precisely
`S∪{0}` independent in `C7^k`.

**Exact finite tests (results §6).**
- Good-box max-skeleton sizes (exact max clique in the `~`-graph on `∂B`):
  `B(1)` good (2/2); `B(2),B(3),B(4)` not good (max 1 < 2).
  `B(1,1)` 4/4 good; `B(1,2)` 4/4 good; `B(1,3)` 4/4 good; `B(2,2)` 4/4
  good; **`B(2,3)` and `B(3,3)` not good (max 3 < 4)**. For `k=3`:
  `B(1,1,1),B(1,1,2),B(1,2,2),B(2,2,2)` good (8/8). For `n=3` (`C̄7`) the
  `k=1,2` boxes fail; Zhu/BH use `r_3=4` and `B(3^4)` with bound
  `α(C̄7^{⊠4})≥17`, `Θ(C̄7)≥17^{1/4}=2.03054…`, far below
  `Θ(C7)≥3.25884`.
- Exact `α(C̄7)=2`, `α(C̄7^{⊠2})=4` (branch-and-bound, witness in results).
- C7 analogue: max skeleton of size `2^k` exists trivially for `k=1,2,3`
  (`2,9,32 ≥ 2,4,8`) but the resulting bound `(2^k+1)^{1/k}→2` is vacuous
  relative to `α_1=3, α_2=10, α_3=33` and to `B=3.25884`. Any C7 analogue
  would need a genuinely new packing mechanism, not the good-box `2^k+1`
  scheme.

---

## 7. Kill ledger

| lift family | exact threshold / falsifier | verdict |
|---|---|---|
| Pure strong products of seeds | each `M_i 10^{16d_i}<B_NUM^{d_i}`; all 107 multisets `D≤24` direct exact check false | killed; rate ≤ best factor `367^{1/5}=3.25787<B` |
| Automorphism twists `±x+b`, coord. permutations | isometry on `Z7^d`; 392 wreath maps preserve 9-pt example | valid, size-neutral, no gain |
| Non-auto affine `x→a x+b`, `a∈{2,3,4,5}` | explicit d5-seed conflicts (see §2); `a=6=-1` is auto and does NOT fail | killed; correction to prompt |
| Shear/coupled linear twists | explicit d5 conflict | killed |
| Naive circular lift 382 in `C_{108,382}^5` | `191/54>7/2`; no `C̄_{108,382}→C̄_{2,7}`; map goes to `C_{2,8}`; mod7 conflict `t=0,6` | killed; not a record |
| Weighted blow-up, independent base | `W≤α_d α_e`; d=1,e=1 max 9 | no gain over product |
| Weighted blow-up, general base | clique constraints; e=1 exact profiles: 1640 realizable, max 10, uniform `w≤1`; kills `(5,1)` no w≥1, `(1,2,w5)` 35>α_3=33, etc.; crude uniform ceiling `((7/2)^d α_e)^{1/(d+e)}→3.5` | killed in explicit small cases; honest asymptotic ceiling 3.5>B, not claimed as universal kill |
| Continuous torus packings | `floor(2x)` injection to independent `Z7^d`; reverse `x/2`; exact grid/seeds | exactly equivalent to discrete `α_d`; cannot exceed |
| Bohman–Holzman / Zhu good boxes | complements `C̄_{2n+1}`; C7 analogue bound→2; `B(3,3)` not good (max skeleton 3) | does not apply to C7; vacuous |
| Closed upper-bound buckets 1–37 | none proposed | N/A (constructive work only) |

**Bottom line.** None of the naive multiplicative/asymptotic lift families
examined here beats `B`; all exact finite checks agree. The only known routes
to beat `B` remain genuinely non-multiplicative recursive constructions or
direct record improvement: `M≥368` at `d=5`, `M≥1198` at `d=6`, `M≥3904` at
`d=7`, `M≥12721` at `d=8`, etc. No closed bucket is revived; any collection of
exact finite `α_d` values only moves the constructive lower bound.
