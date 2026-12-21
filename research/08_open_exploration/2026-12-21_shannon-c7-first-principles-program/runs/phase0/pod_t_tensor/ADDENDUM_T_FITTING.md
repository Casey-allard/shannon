# ADDENDUM to COMMON_BRIEF — the correct "fitting" class: sound pattern-fitting tensors

**Why this addendum exists.** The lead's first reading of `DIAGNOSIS.md` ("zero outside cliques")
covered only the **clique-fitting** (`K3`-pattern) tensor, which for `C7` is the 49-support
`T_clique`. The prior first-principles atlas (`research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_proposal.md`
§3.1, Definitions 3.1–3.2 and Theorem 3) defines the strictly larger, sound, `⊠`-closed class of
**`T`-fitting** tensors for a connected pattern graph `T` on modes `[s]`, and explicitly flags the
**`P3`-star family with 63 support triples** as the unsealed object. Prior `W1-TENSOR-03`
(`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md`, lines
245–330) is the live open frontier. This addendum SUPERSEDES the clique-only restriction in the
first brief whenever the two differ; the capacity implication, Fact A and Fact B below hold for
EVERY sound family.

## 1. Correct definition (`T`-fitting = sound pattern-fitting)

Fix `s >= 2` and a **connected** (indeed any graph-universal `⊠`-sound) pattern graph
`T = ([s], E(T))` (e.g. `P3`-star on modes `{1,2,3}` with edges `{1,2},{1,3}`, or the path `P4`,
`P5`, ...). A tensor `T in F^{V^s}` is **`T`-fitting for `G`** iff
1. `T(u,...,u) != 0` for every `u in V(G)` (nonzero diagonal);
2. `T(u_1,...,u_s) = 0` unless `u_i = u_j` or `u_i ~_G u_j` (closed adjacency) for **every**
   edge `{i,j} in E(T)`.

The prior Stage-34 `Thm 34-T2.1` gives the exact graph-universal `⊠`-soundness criterion for a
*support family* `S` of masks (`S`-fitting). For a single connected `T`, soundness is elementary:
for an independent set `S ⊆ V(G^{⊠n})`, if `T^{⊗n}(x_1,...,x_s) != 0` then along every edge of
`T` the coordinates are equal-along-all-n-coordinates; `T` connected ⇒ `x_1=...=x_s`, so the
restriction `T^{⊗n}|_{S^s}` is diagonal with nonzero diagonal. **No clique condition is
required** — only the pairs on the edges of the pattern graph must be closed-adjacent.

**C7 counts (s=3).**
- `K3` clique-fitting: 49 support triples (7 diagonal + 42 repeats from edges) — the closed,
  sealed tensor `T_clique`.
- `P3`-star-fitting: `7·3^2 = 63` triples (7 diagonal + 42 clique repeats + **14 extra**
  `(u,u-1,u+1)` / `(u,u+1,u-1)` triples where the two "leaves" are non-adjacent). This is the
  unique maximal `⊠`-closed 3-mode support family (`gen1` Thm 3(3)); it **escapes** the closed
  clique families and is the free/non-tight tensor the user asks for.
- Order `s=4`: `P4`-path-fitting has `7·3^3 = 189` support quadruples (vs 105 clique).
- General connected `T`: support size `7·3^{s-1}` for a star `K_{1,s-1}` / path on `C7`
  (each new mode has 3 closed neighbours of its parent), up to sign.

**Soundness notion used by all arguments below:** a tensor `U` is sound for `C7` if for every
`n` and every independent `S ⊆ V(C7^{⊠n})`, `U^{⊗n}|_{S^s}` is diagonal with nonzero diagonal
(equivalently the `⊠`-closed support family is graph-universal sound). Every `T`-fitting tensor
with connected `T` is sound.

## 2. Capacity implication (unchanged, holds for every sound tensor)

If `H` is restriction-monotone, multiplicative/submultiplicative, and `H(<m>) >= m`, then for
every sound `T` (any `s`, any connected pattern, any field)
`α(C7^n) <= H(T^{⊗n}) <= H(T)^n`, hence `Θ(C7) <= H(T)`, so any winning value lies in
`(3.2588407547, 3.3176672074)` and must be a non-integer real value. **Fact A** (all
integer-valued monotone multiplicative invariants `>= 4` on every sound tensor) and **Fact B**
(every cut flattening rank of every sound tensor is `>= 4`) still hold; the prior Stage-34
`Thm 34-T2.2/34-T2.3` proves the bipartition-rank floor `rank_{(S_-|S_+)} T >= minrk_F(G)` for
every graph-universal `⊠`-sound family, and `minrk_F(C7) = 4`.

## 3. What is already sealed for ALL sound families (prior art; do not rerun naively)

`research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md`
— `Thm 34-T2.2` (`[PROVED]`): for **EVERY** order `s>=2`, **EVERY** graph-universal
`⊠`-sound support family (connected or disconnected), every field `F` and blowup `b>=1`:
`H_f^{Fbar}(G) <= sr_F(T)/b <= sr~_F(T)/b <= ρ^θ_F(T)/b`, and over `C`:
`H_f^C(G) <= F_θ(T)/b` for every `θ ∈ Δ_s`. On `C7`: `H_f^C(C7) = H_f^F(C7) = 7/2 = 3.5`
(prior `H_f^C7 = 3.5` in every field). Therefore **slice rank, partition rank (where sealed),
Strassen support functionals `ρ^θ`, CVZ quantum functionals `F_θ`, and all cut/quantum-functionals
are `>= 3.5 > θ` on EVERY sound `C7`-fitting tensor** (and any winning `H` must be a
**non-slice-rank, non-additive** tensor spectral point). The only remaining open route in this
class is the **asymptotic subrank `Q̃(T)`** (degeneration-monotone, multiplicative, not bounded
below by cut-rank products), conjectured to be `< θ` (or `< 3.5`) for some `P3`-star-fitting `T`
on `C7` — see `W1-TENSOR-03` (Conjecture BS). Its finite-copy certificate is `Q(T)` (largest `m`
with `⟨m⟩` a restriction of `T`); its lower bound is `>= Θ(C7)` by independence; the `S30-3C.1`
monomial degeneration `⟨4⟩ <=_deg T_clique` seals `Q̃ >= 4` of the clique tensor only.

**Lead verification (exact):** the `S30-3C.1` certificate for `C7` uses
`A=[1,6,3,4]; B=[2,6,3,5]; C=[2,5,3,4]` with `α=(0,4,3,4); β=(0,-4,-1,-3); γ=(0,0,-2,-1)`.
Among the selected 64 triples `(A_i,B_j,C_l)`, the non-diagonal triples with exponent sum `<= 0`
that are `P3`-star-fitting are exactly ONE: `(i,j,l)=(3,3,2)`, tuple `(4,5,3)`, exponent `-1`.
It is NOT a clique. So for a general `P3`-fitting tensor the entry `T(4,5,3)` may be nonzero and
the degeneration fails (it blows up). **This is precisely the gap**: the clique tensor is sealed
at `>=4`, the `P3`-star family is not. (`P3` symmetry orbit of `(4,5,3)` gives the 14 extra
triples.)

**Task for the pod:** (i) test whether SOME (possibly different) monomial degeneration
`⟨4⟩ <=_deg T` exists for every `P3`-fitting `T` — a universal seal would kill the open frontier
at `>=4`; (ii) if not, construct a `P3`-fitting `T` (e.g. the `D7`-circulant 9-parameter ansatz)
and compute `Q(T)`/flattening ranks/possible degenerations, and search for a certified upper
bound `Q̃(T) < θ` or `< 3.5`; (iii) in parallel keep the clique-fitting results (Facts A/B,
Stage-30 `T_clique` seal, `T_cover` = `⟨4⟩`) as the closed sub-case; (iv) develop the arithmetic
tensor geometry tools for this sound family — the paper's cut-integral/geometric functionals are
`>= 4` (cut ranks `>=4`), so they cannot beat `θ`; state this precisely.

## 4. Corrected assignments

- w1: formalize paper's spectral points and geometric functionals on **sound fitting tensors**;
  prove cut-integral `>=4` for all sound tensors (using Stage-34 rank floor / Fact B); look for
  any non-cut, non-additive geometric spectral point that could be `<θ`; evaluate on P3-star
  tensors and the paper's compatible systems.
- w2: classification now includes the **P3-star 63-support** (63 positions, 56 off-diagonal
  parameters after diagonal normalization; `D7`-circulant 9-parameter ansatz) and `P4` 189;
  compute exact flattening ranks / tensor rank / subrank `Q(T)` (is `⟨4⟩` a restriction of
  generic P3-fitting `T`? exact/algebraic), search for plain subrank `Q(T)=3` tensors;
  characterize which P3 tensors admit `⟨4⟩ <=_deg`.
- w3: real-valued spectral points for sound tensors are sealed `>=3.5` (Stage-34) — verify this
  and check its scope; the only escape is non-additive spectral points (`Q̃`-like). Develop
  candidate `Q̃`-based or other non-additive monotone multiplicative functionals and exact
  evaluations on P3-star tensors; report rigorous certified upper bounds `<θ` if any.
- w4: constructive families now primarily **P3-star-fitting (63)**, `P4` (189), and other
  connected-pattern fitting tensors on `C7`, with `D7`/cyclic symmetry; try to force failure of
  `⟨4⟩<=_deg` and small `Q(T)`; plus keep clique sub-case results. Also test non-clique triples
  coefficients (the 14 extra entries) as the new degrees of freedom.
- w5: obstruction theory: prove/verify the Stage-34 seals, the universal-vs-nonuniversal
  `⟨4⟩<=_deg` analysis, the equivalence `∃` spectral point `H` with `H(T)<θ` ⇔ `Q̃(T)<θ`
  (connectedness of tensor spectrum), and search for a universal monomial degeneration seal on
  P3-star tensors. Audit all claims.

C7 sanity: `α(C7)=3`; independent triples are the 7 sets `{u,u+2,u+4}` etc. (7 sets of size 3,
14 pairs, 7 singletons). `Θ(C7) >= 3.2588407547`; `θ(C7)=3.3176672073940954`;
`H_f(C7)=3.5`; `minrank_F(C7)=4`.
