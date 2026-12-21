# Phase 2 lead notes — new hypotheses, exact no-gos, and the reflexive hom-density algebra

Pod `c7-pod-s`, task-61, tree-6be26c8968d658d3. Phase-1 inputs read-only.

## 0. Starting point after Phase 1

- `F_2` (Fekete closure of `ρ_2` = level-2 Lasserre) is supermultiplicative,
  monotone, exists (`F_2=sup_n ρ_2(C7^n)^{1/n}`), but data strongly indicate
  `ρ_2(C7^n)^{1/n} ↑ θ(C7)` (deficits halve; Aitken overshoot; Bucket-27
  θ-tightness for the weaker Terwilliger hierarchy; scope caveat). Not a
  strict engine.
- Fixed-level Lasserre/Terwilliger closures, θ-body closures with odd-cycle or
  clique cuts (`ρ_OC`, `ρ_clq`), finite minima, VSC (evidence θ-tight),
  fractional-Haemers/type refinements, matrix-norm/rank families are all
  θ-tight, invalid, or ≥θ. Known spectral points all ≥θ.
- Need a genuinely different monotone multiplicative invariant/closure with a
  new hypothesis; falsify candidates exactly; no finite-level Θ claim.

## 1. Exact multiplicative graph-limit data: reflexive-closure hom densities

Let `G^refl` be the reflexive graph with adjacency matrix `I + A_G` (a loop at
every vertex and edges of `G`). The strong product satisfies

```
I + A_{G ⊠ H} = (I + A_G) ⊗ (I + A_H),
```

i.e. `(G⊠H)^refl = G^refl × H^refl` is the **categorical (direct) product**
of reflexive graphs. For every loopless finite graph `F` define the
**reflexive homomorphism density**

```
t(F, G^refl) := hom(F, G^refl) / |V(G)|^{|V(F)|},
```

where a homomorphism of loopless `F` into a reflexive graph may map adjacent
vertices of `F` to equal vertices or to adjacent vertices of `G` (because of
the loops). Then:

**Lemma (exact multiplicativity).** `t(F, (G⊠H)^refl) = t(F, G^refl) ·
t(F, H^refl)` for every loopless `F` and all finite `G,H`.

*Proof.* A homomorphism `F → G^refl × H^refl = (G⊠H)^refl` is exactly a pair
of homomorphisms `F → G^refl`, `F → H^refl` (categorical product adjacency is
componentwise: `(u,v) ~ (u',v')` iff `u~u'` and `v~v'` in the reflexive
factors, with loops allowed). Hence the hom counts multiply; normalizing by
`(|V(G)||V(H)|)^{|V(F)|}` gives the result. ∎

Equivalently, every product `∏_F t(F, G^refl)^{c_F}` (real exponents) is
exactly strong-product multiplicative. This is the correct "graphon
hom-density" multiplicative algebra; **complement hom densities are NOT
multiplicative** (the complement of a strong product is the OR/disjunctive
product of complements, not the tensor product; counterexample K2: C5 gives
`t(K2,C5bar)=2/5` (standard hom-density normalization 2|E|/n²), but `t(K2,(C5⊠C5)bar)=2·200/625=16/25 ≠ 4/25`).

Facts on small graphs:
- `t(K2, G^refl) = (n + 2|E(G)|)/n² = 1 − 2|E(Ḡ)|/n²`.
  C5: `(5+10)/25=0.6`; C5²: `(25+200)/625=0.36=0.6²`; C7: `(7+14)/49=3/7`;
  C7²: `(49+392)/2401=441/2401=(3/7)²`.
- `t(K1,G^refl)=1`.
- On complete `K_n`: `t(F,K_n^refl)=1` for all `F` (all maps are homomorphisms
  since every pair is loop/edge).
- On edgeless `I_n = K̄_n`: `t(F,I_n)=n^{c(F)-|V(F)|}` where `c(F)` is the
  number of connected components of `F` (each component must collapse to a
  point). E.g. `t(K2,I_n)=1/n`; `t(P3,I_n)=1/n²`; `t(C4,I_n)=1/n³`.

Consequences / candidate hypotheses:
1. Any positive-exponent monomial `∏ t(F,G^refl)^{c_F}` (`c_F≥0`) lies in
   `(0,1]`, equals 1 on `K_n`, and tends to 0 on edgeless graphs — cannot
   satisfy `f(G)≥α(G)` for edgeless `n>1`. Positive-exponent monomials are
   killed by validity.
2. Negative exponents can grow on edgeless graphs. Example `F=K2`,
   `f=1/t(K2,G^refl)=n²/(n+2m)`: `f(C7)=7/3=2.333… < α(C7)=3` — exponent 1
   fails validity already on C7. Combinations over several `F` with exponents
   chosen to match edgeless growth may or may not satisfy `f≥α` on all tests;
   this is an open, concretely testable new hypothesis for the graph-limit
   track.
3. `t(F,G^refl)` is monotone under *reflexive homomorphisms*
   `G^refl→H^refl`, but a cohomomorphism `Ḡ→H̄` need not extend to a reflexive
   homomorphism; cohom monotonicity of a monomial is not automatic and must be
   tested/falsified.
4. Since all `t(F,G^refl)` are determined by the graph, and the family of
   multiplicative characters is exactly monomials (under natural continuity),
   any multiplicative invariant built from reflexive hom densities is of this
   monomial/ratio form; this class can be tested exhaustively in exponents on
   a small graph testbed (`K_n, K̄_n, C5, C7, P_k, G27, …`).

## 2. Simple closure-obstruction lemmas (lead exact notes)

**Lemma 2.1 (target-cover closure is trivial for monotone bounds).** Let `β` be
any cohomomorphism-monotone graph parameter, and define
`f_β(G) = inf{ β(T) : G ≤_c T }`. Then `G ≤_c G` gives `f_β(G) ≤ β(G)`, while
`G ≤_c T ⇒ β(G) ≤ β(T)` gives `β(G) ≤ f_β(G)`; hence `f_β = β`. No new point
is obtained by closing a monotone bound under cohom target covers.

**Lemma 2.2 (positive hom-density monomials invalid).** Any monomial
`f(G)=∏_F t(F,G^refl)^{c_F}` with all `c_F ≥0` and at least one `F` with an
edge has `f(K̄_n)→0` as `n→∞` (while `α(K̄_n)=n`), and `f(K_n)=1`; so it
cannot satisfy `f≥α` on all graphs. If all `c_F=0` on edge-containing `F`,
`f≡1` (using `t(K1)=1`), also not `≥α`. (Positive-exponent monomials are not
upper bounds.)

**Lemma 2.3 (max of submultiplicative bounds is submultiplicative but not
strictly better if a component is ≥θ).** If `f,g` are monotone,
strong-product-submultiplicative, valid upper bounds, then `h=max(f,g)` is too
(`h(G⊠H)=max(f(G⊠H),g(G⊠H))≤max(f(G)f(H),g(G)g(H))≤h(G)h(H)`), but if
`f(C7)≥θ` and `g(C7)≥θ` then `h(C7)≥θ`; a new point needs at least one
component with value `<θ` at C7. (Pointwise min need not be submultiplicative;
for a finite family of θ-tight closures min is θ-tight by the Phase-1
finite-min theorem for closure rates.)

## 3. Open questions for the Phase-2 workers

- w1: weighted-type / type-adaptive beyond θ; whether a strict weighted-C5
  gap yields a spectral point (or obstruction); exact small type-class data.
- w2: closure operations (catalytic, target-cover, reflexive hom-density
  monomials, entropy/operator-norm graphon functionals); exact falsifications.
- w3: non-θ-dominated nonconic invariants and closures (ESH, inertia,
  exponential-deficit search); exact small values.
- w4: asymmetric/root tensor corners beyond TH; exact axiom tests and
  witnesses.
- w5: independent certification, tolerance rules, exact counterexamples.

No unproved all-`n` claim is promoted to a Θ(C7) bound.
