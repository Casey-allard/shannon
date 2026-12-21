# Phase 1 submission — `c7-s-w1`: H2 cohomomorphism monotonicity of `rho_2`

**Scope:** Phase 1, Pod S, task `task-55`. Inputs from Phase 0 read-only
(`runs/phase0/pod_s_spectral/w2_graphlimit_corner/` and `PHASE0_SYNTHESIS.md`).
All writes inside `runs/phase1/pod_s_spectral/w1_h2_monotonicity/`.

**Summary.** H2 is **proved for all finite graphs**: `rho_2` is monotone under the
cohomomorphism order. The proof is a pushforward of the degree-4
pseudo-distribution along the cohomomorphism; fibers are cliques, so the OR over
a fiber is linear in the quotient `x_i^2=x_i, x_i x_j=0` on edges. We also prove
`rho_2` is **supermultiplicative** on the strong product (the product
pseudo-distribution is feasible); this is a lower bound and does **not** imply
H3, the upper-bound submultiplicativity up to `C`, which remains open. All
finite screens (all 208 unlabeled graphs n<=6, structured graphs up to 15
vertices, deterministic random n=7..10) found `rho_2=alpha` (no `rho_2>alpha`
gap graph), so they are automatic monotonicity checks; the general proof does
not rely on `rho_2=alpha`.

---

## 1. Object and conventions

For a finite simple graph `G=(V,E)`:

```
basis  B(G) = { S subset V : S independent, |S| <= 2 }   (empty set included)
mu_empty = 1,   mu_U = 0 if U contains an edge,   mu_U variables for independent |U|<=4
moment matrix  M_{S,T} = mu_{S union T}  (S,T in B(G))
rho_2(G) = max { sum_{v in V} mu_{ {v} } : mu is a degree-4 pseudo-distribution,
                                            i.e. M >= 0 }.
```

Including edge-subsets in the basis would only append zero rows/columns (every
entry of such a row is `mu` of a set containing an edge = 0), so the restricted
basis above gives the same SDP. The variables `mu_U` for independent `U` of size
3 and 4 appear in `M_{S,T}` when `|S union T|=3,4`; they are part of the
degree-4 moment vector. This is the assigned definition from w2 Phase 0
(`w2_graphlimit_corner/submission.md` §3.1 and `scripts/04_monotonicity_submult_test.py`).

Known facts:

- `rho_2(G) >= alpha(G)`: for a maximum independent set `S0`, set
  `mu_U = 1` if `U subset S0` and 0 otherwise; the moment matrix is PSD
  (rank-one functional) and objective = `|S0|`.
- `rho_2(G) <= theta(G) <= chi_f(G)`: level-2 Lasserre adds constraints to the
  level-1 theta SDP (at level 1 the moment matrix is `[[1,mu^T],[mu,diag(mu)+...]]`),
  so the optimum can only decrease from `theta`.
- `rho_2(K_n)=1` for all `n`, `rho_2(Kbar_n)=n`, in particular `rho_2(K1)=1`.

### Cohomomorphism order — direction note

For an upper bound on `alpha`, the order that is monotone with `alpha` is:

```
G <=_c H   iff   exists a graph homomorphism phi: complement(G) -> complement(H)
           iff   phi maps every NON-edge of G to a NON-edge of H
                   (distinct images: phi(g) != phi(g') if g,g' nonadjacent in G).
```

Then independent sets of `G` map injectively forward into independent sets of
`H`, so `alpha(G) <= alpha(H)`, and Vrana's spectral-point axiom (S3) gives
`f(G) <= f(H)` for every spectral point `f`. **H2 is the assertion
`rho_2(G) <= rho_2(H)` under this order.**

> **Direction typo in the Phase-1 assignment.** The prompt parenthetical says
> "`G <=_c H` (exists hom `Hbar -> Gbar`, i.e. maps non-edges of H to non-edges
> of G), check `rho_2(G) <= rho_2(H)`". That is the reverse homomorphism
> direction. Under it, `G=C7`, `H=C5` would be an immediate "violation":
> `hom(C5bar -> C7bar)` exists, while `rho_2(C7)=3 > 2=rho_2(C5)=2`. The
> mathematically correct order (used in w2's Phase-0 script and in Vrana (S3))
> is `hom(Gbar -> Hbar)`. Because we enumerate all ordered pairs, both
> orientations are tested; only the correct one is asserted by H2.

All statements below use natural logarithm only where entropy is mentioned;
`rho_2` is a plain real number (no log needed here).

---

## 2. Independent implementation and calibration

`scripts/rho2lib.py` implements the SDP from scratch (cvxpy `cp.Variable`,
`M >> 0`, no graph library): adjacency matrices, independent subsets,
moment matrix, exact backtracking homomorphism finder, exact unlabeled-graph
generator (canonical under `S_n`; verified counts 1,2,4,11,34,156). Two solvers
are used: **CLARABEL** and **SCS**.

`scripts/01_verify_rho2.py` → `outputs/01_verify_rho2.json`:

| graph | exact/known `rho_2` | CLARABEL | SCS |
| :--- | ---: | ---: | ---: |
| `K_n`, n=1..6 | 1 | 0.9999999999 .. 1.0000000001 | 0.9999999 .. 0.9999858 |
| `Kbar_n`, n=1..6 | n | 1.0000000000 .. 6.0000000008 | 0.99999999 .. 5.99994037 |
| `C5` | 2 | 2.000000000657 | 2.000000073643 |
| `C5bar` | 2 | 2.000000001605 | 2.000000073643 |
| `C7` | 3 | 2.999999995990 | 3.000002308618 |
| `C7bar` | 2 | 2.000000000455 | 1.999994885853 |
| `P6` | 3 | 2.999999999257 | 2.999996707029 |
| Petersen `KG(5,2)` | 4 | 3.999999974495 | 4.000000034446 |

Max error vs known values: CLARABEL `2.6e-8`, SCS `6.0e-5`; passes the `1e-4`
calibration gate. CLARABEL statuses are mostly `optimal_inaccurate` because we
push tolerances to `1e-11`; values agree with exact alpha to `<1e-7`. The known
values `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(Kbar_n)=n`, `rho_2(K_n)=1` are all
satisfied.

### Exhaustive test on all unlabeled graphs with n <= 6

`scripts/02_exhaustive_n6.py` → `outputs/02_exhaustive_n6.json`.

- Generated all unlabeled simple graphs: `n=1:1, n=2:2, n=3:4, n=4:11,
  n=5:34, n=6:156` (total 208). Canonical representatives checked by orbit
  generation under all `n!` permutations.
- For each graph: `rho_2` by CLARABEL and SCS, exact `alpha` by brute force
  over all `2^n` vertex subsets (n<=6).
- All ordered pairs `(G,H)` (G != H) among the 208 graphs: exact backtracking
  for `hom(complement(G) -> complement(H))`; when true, checked
  `rho_2(G) <= rho_2(H) + 1e-4`.

Results:

| quantity | value |
| :--- | ---: |
| total graphs | 208 |
| max `|rho_2 - alpha|` (CLARABEL) | `1.33e-7` |
| max `rho_2 - alpha` (CLARABEL) | `2.76e-8` |
| graphs with `rho_2 > alpha + 1e-4` | 0 |
| max `|CLARABEL - SCS|` | `1.022e-4` |
| ordered cohom-comparable pairs tested | **28,594** |
| violations at tolerance `1e-4` | **0** |
| min `rho_2(H)-rho_2(G)` over pairs | `-1.605e-7` |
| pairs by size (G->H) | e.g. 5->6: 4057, 6->6: 16339, 6->5: 2999, 4->6: 1476, ... (full table in JSON) |

The small negative min margin `-1.6e-7` is solver noise (all 208 graphs have
`rho_2=alpha` to `<=1.33e-7`; exact alpha is monotone). The lead's independent
run also found `rho_2=alpha` on all 208 graphs and no genuine violation; the
difference in pair counts (13,556 vs 28,594) is enumeration convention (we
include both orientations and all ordered pairs). One apparent SCS violation
seen by the lead (`edgeless5` vs `K1,5`: SCS `4.999949 < 5`) is a solver
inaccuracy: validity requires `rho_2 >= alpha`, and `alpha(K1,5)=5`, so the true
value is `>=5`; our CLARABEL value for that graph is `5.00000002`. No genuine
violation exists.

Because `rho_2=alpha` on all n<=6 graphs, H2 on this testbed follows already
from exact `alpha`-monotonicity; this is a consistency check, not evidence
beyond the proof in §3.

### Structured graphs (up to 15 vertices) and gap search

`scripts/03_structured_h2.py` → `outputs/03_structured_h2.json`.

| graph | n | edges | alpha | rho_2 (CLARABEL) |
| :--- | ---: | ---: | ---: | ---: |
| C5 | 5 | 5 | 2 | 2.0000000007 |
| C5bar | 5 | 5 | 2 | 2.0000000016 |
| C7 | 7 | 7 | 3 | 2.9999999960 |
| C7bar | 7 | 7 | 2 | 2.0000000005 |
| C8 | 8 | 8 | 4 | 4.0000000003 |
| C9 | 9 | 9 | 4 | 3.9999999263 |
| C10 | 10 | 10 | 5 | 4.9999999416 |
| P6 | 6 | 5 | 3 | 2.9999999993 |
| P7 | 7 | 6 | 4 | 3.9999999995 |
| P8 | 8 | 7 | 4 | 3.9999999993 |
| Petersen `KG(5,2)` | 10 | 15 | 4 | 3.9999999745 |
| Grötzsch (Mycielski C5) | 11 | 20 | 5 | 4.9999999966 |
| Paley13 | 13 | 39 | 3 | 3.0000000131 |
| C9bar | 9 | 27 | 2 | 2.0000000002 |
| C10bar | 10 | 35 | 2 | 2.0000000003 |
| C11bar | 11 | 44 | 2 | 1.9999999912 |
| `KG(6,2)` | 15 | 45 | 5 | 4.9999997240 |

- **58 ordered cohom-comparable pairs** among the 11 graphs with `n<=10`
  (C5,C5bar,C7,C7bar,C8,C9,C10,P6,P7,P8,Petersen): **0 violations** at `1e-4`;
  min margin `-7.4e-8`. These include the nontrivial C5 <=_c C7,
  C7bar <=_c C5 and C5bar <=_c C7bar pairs.
- **Surjective standard homomorphisms** `G -> H` (where `alpha(G)>=alpha(H)`):
  7 ordered pairs tested, 0 violations. (Plain homomorphism monotonicity is
  false for non-surjective maps even for `alpha`; see §5.)
- `scripts/05_gap_search.py` → `outputs/05_gap_search.json`: 16 deterministic
  random graphs n=7,8,9,10 (p in {0.35,0.4,0.5}) plus Petersen complement: all
  `rho_2=alpha` within solver accuracy (`<1e-7`); **no candidate with
  `rho_2>alpha`**.
- Additional exploratory probes (not in the deterministic scripts but same
  solver/settings): C12, C9..C11 complements, Paley13, Petersen complement,
  LineGraph(Petersen), Grötzsch, KG(6,2) — all `rho_2=alpha` to `<1e-6`.
  No Lasserre-gap graph was found up to n=15 in these families. This is a
  negative search, not a theorem that `rho_2=alpha` always.

---

## 3. H2 is proved: pushforward of the degree-4 pseudo-distribution

**Theorem (H2).** Let `G,H` be finite simple graphs and
`phi: complement(G) -> complement(H)` a graph homomorphism. Then
`rho_2(G) <= rho_2(H)`.

**Proof.** Let `mu` be any feasible degree-4 pseudo-distribution on `G` with
objective `r = sum_{g in V(G)} mu({g})`. We construct a feasible `nu` on `H`
with the same objective.

1. **Fibers are cliques; adjacent H-fibers are completely joined.**
   - If `g != g'` have `phi(g)=phi(g')`, then `g,g'` cannot be nonadjacent in
     `G`: a homomorphism of complements would map the nonedge `{g,g'}` to an
     edge of `complement(H)`, but `{phi(g),phi(g')}` is a loop, not an edge.
     Hence `g ~_G g'`: every fiber `phi^{-1}(h)` is a clique in `G`.
   - If `h ~_H h'` and `g in phi^{-1}(h)`, `g' in phi^{-1}(h')`, then
     `g ~_G g'`. Otherwise `{g,g'}` is an edge of `complement(G)`, so its image
     `{h,h'}` would have to be an edge of `complement(H)`, i.e. `h` and `h'`
     nonadjacent in `H`, contradiction.

2. **Linear forms in the quotient algebra.** Work in the commutative algebra
   `R_G = k[x_g : g in V(G)] / ( x_g^2-x_g, x_g x_{g'} for edges g~g' )`.
   For `h in V(H)` put `F_h = sum_{g in phi^{-1}(h)} x_g`.
   By (1):
   - `F_h^2 = sum_g x_g^2 + 2 sum_{g<g' in fiber} x_g x_{g'} = sum_g x_g = F_h`
     (cross terms vanish because fiber is a clique);
   - for an edge `h~h'` of `H`, `F_h F_{h'} = sum_{g in fiber h, g' in fiber h'}
     x_g x_{g'} = 0` (all cross pairs are edges of `G`).
   Hence for every subset `U subset V(H)` with `|U| <= 4`, the product
   `prod_{h in U} F_h` is a well-defined element of the degree-`|U|` part of
   `R_G`. If `U` is **not** independent in `H`, the product is `0` (it contains a
   factor `F_h F_{h'}` for an edge `h~h'`). If `U` is independent, it expands as
   a linear combination of monomials `x_A` with `A subset V(G)` independent and
   `|A|=|U|`, with coefficient the number of tuples `(g_h)_{h in U}` with
   `g_h in phi^{-1}(h)` and `{g_h : h in U}=A`.

3. **Define `nu`.** For every independent `U subset V(H)` with `|U|<=4`, set
   ```
   nu(U) := mu( prod_{h in U} F_h )
          = sum_{(g_h)_{h in U}, g_h in phi^{-1}(h)} mu( {g_h : h in U} ),
   ```
   where a tuple whose chosen `G`-set is not independent contributes 0
   (`mu=0` on edge-containing sets), and `nu(empty)=1`. Note `nu(U)=0`
   automatically for non-independent `U` by (2), so this is consistent with the
   definition of a pseudo-distribution on `H`.

4. **Moment matrix PSD.** Let `B_H` be the basis of independent subsets of
   `V(H)` of size `<=2`, and `B_G` the corresponding basis for `G`. Define the
   matrix `B` with rows `S in B_H`, columns `A in B_G`, by
   `prod_{h in S} F_h = sum_{A in B_G} B_{S,A} x_A` (terms with edge-containing
   `A` vanish; a term `x_g^2` collapses to `x_g` using `x_g^2=x_g`). Then for
   `S,T in B_H`:
   ```
   (B M_mu B^T)_{S,T}
     = sum_{A,B in B_G} B_{S,A} B_{T,B} mu(A union B)
     = mu( prod_{h in S} F_h * prod_{h in T} F_h )
     = mu( prod_{h in S union T} F_h )            (since F_h^2=F_h)
     = nu(S union T) = (M_nu)_{S,T}.
   ```
   Careful: if `S union T` is not independent, both sides are 0 by step (2) for
   edges, and the expansion of the product maps to terms `mu(A union B)` with
   `A union B` containing an edge (the cross-fiber edge argument), so the
   identity holds in all cases. Since `M_mu >= 0`, we get `M_nu = B M_mu B^T >= 0`.

5. **Objective preserved.**
   ```
   sum_{h in V(H)} nu({h})
     = sum_h sum_{g in phi^{-1}(h)} mu({g})
     = sum_{g in V(G)} mu({g}) = r,
   ```
   because the nonempty fibers partition `V(G)` (vertices outside the image of
   `phi` contribute nothing to `nu`, and every `g` appears in exactly one
   fiber). Hence `nu` is feasible on `H` with objective `r`; maximizing over
   `mu` gives `rho_2(H) >= rho_2(G)`. ∎

**Remarks.**
- The proof only uses the assigned definition (basis independent subsets
  `|S|<=2`, moments independent sets `|U|<=4`). It does not use
  `rho_2=alpha` or any gap size.
- For a graph with no edges/loops, `phi` can be non-injective; the proof handles
  arbitrary fibers because they are cliques. The case of an injective
  cohomomorphism is the specialization with singleton fibers.
- **Numerical verification of the construction**
  (`scripts/04_pushforward_product.py`, `outputs/04_pushforward_product.json`):
  - `C5 -> C7` (`phi=[0,0,2,2,4]`, non-injective; fibers `{0,1}`, `{2,3}`,
    `{4}` are cliques): objective `mu=nu=2.000000000657`, `min eig M_nu =
    -3.1e-10`, PSD.
  - `C7bar -> C5` (`phi=[0,2,0,2,4,1,3]`, fibers `{0,2}`, `{1,3}`, `{4}`,
    `{5}`, `{6}` are cliques in `C7bar`): objective `mu=nu=2.000000000455`,
    `min eig M_nu=-1.1e-10`, PSD.
  In both, every fiber is checked to be a clique and the map is checked to
  preserve nonedges of `G` into nonedges of `H`.

**Consequences.**
- `rho_2` is cohomomorphism-monotone, normalized (`rho_2(K1)=1`), bounded
  `alpha<=rho_2<=theta`. It is a valid monotone relaxation; H2 (the open H2 of
  w2 Phase 0) is closed.
- H2 alone does not prove that `F_2(G)=lim_n rho_2(G^{boxtimes n})^{1/n}` is a
  spectral point; that needs the upper-bound/product law H3 (see §4).

---

## 4. Strong-product supermultiplicativity (proved); H3 (open)

### 4.1 Supermultiplicativity: `rho_2(G boxtimes H) >= rho_2(G) rho_2(H)`

**Theorem.** For all finite graphs `G,H`,
```
rho_2(G boxtimes H) >= rho_2(G) * rho_2(H).
```

**Proof.** Let `P = G boxtimes H`, with vertex `(g,h)` and adjacency
`(g,h) ~ (g',h')` iff `(g=g' or g~_G g')` and `(h=h' or h~_H h')` and
`(g,h) != (g',h')`. Let `mu` be a feasible degree-4 pseudo-distribution on `G`
and `nu` on `H`. For a subset `U subset V(P)` write `pi_G(U)`, `pi_H(U)` for its
projections. For every independent `U subset V(P)` with `|U|<=4`, define
```
rho(U) := mu(pi_G(U)) * nu(pi_H(U)),
```
where `mu(A):=0` if `A` is not an independent set in `G` (and similarly `nu`);
for non-independent `U` set `rho(U)=0` (this is automatic: if `U` contains an
edge of `P`, then at least one of `pi_G(U)`, `pi_H(U)` contains an edge or a
repeated vertex collapses to an edge, so the product is 0). Note
`rho(empty)=1`.

Let `B_P` be the independent subsets of `V(P)` of size `<=2`. For `S in B_P`,
put `A_S=pi_G(S)`, `B_S=pi_H(S)`; both have size `<=2`. Extend the moment
matrices `M_mu` and `M_nu` to all subsets of size `<=2` by appending zero
rows/columns for non-independent subsets; call these extensions
`M_mu^ext`, `M_nu^ext` (they remain PSD: zero rows/columns added to a PSD
matrix). Then for `S,T in B_P`:
```
((M_mu^ext (x) M_nu^ext))_{(A_S,B_S),(A_T,B_T)}
   = mu(A_S union A_T) * nu(B_S union B_T)
   = mu(pi_G(S union T)) * nu(pi_H(S union T))
   = rho(S union T) = (M_rho)_{S,T}.
```
Thus `M_rho` is the principal submatrix of the PSD matrix
`M_mu^ext (x) M_nu^ext` indexed by the rows `(A_S,B_S)` (`S in B_P`); hence
`M_rho >= 0`. The moment consistency for `rho(U)` for independent `U` of size
`<=4` holds by the definition (products of two independent events factor as
products of the projections' moments). The objective factorizes:
```
sum_{(g,h) in V(P)} rho({(g,h)})
  = sum_{g,h} mu({g}) nu({h})
  = (sum_g mu({g})) (sum_h nu({h}))
  = rho_2(G) rho_2(H).
```
Therefore the product pseudo-distribution is feasible with this objective, so
`rho_2(P) >= rho_2(G)rho_2(H)`. ∎

**Numerical checks** (`04_pushforward_product.py`):
- `G=H=C5`: construct `M_rho` (basis size 226) from optimal single-copy
  moments: min eigenvalue `-4.68e-10` (PSD within solver accuracy), objective
  `4.0000000026 = 2*2`. (This proves feasibility of objective 4; `alpha(C5^2)=5`
  and `theta(C5^2)=5`, so the true `rho_2(C5^2)=5`, also obtained by the lead's
  SCS solve `5.00000003` and w2's `rho_2(C5^2)` claim; the product bound is a
  lower bound, not the exact value.)
- `G=C5`, `H=E2` (two isolated vertices): product basis 46, min eigenvalue
  `-3.86e-10`, objective `4.0000000013 = 2*2 = rho_2(C5)rho_2(E2)`. Note
  `C5 boxtimes E2 = 2 disjoint copies of C5`, `alpha=4`, so this is also an
  equality instance at the relaxation level.

**Consequence:** `a_n = log rho_2(G^{boxtimes n})` is superadditive
(`rho_2(G^{n+m}) >= rho_2(G^n)rho_2(G^m)`), and `rho_2(G^n) <= theta(G)^n`
bounds it above, so
```
F_2(G) := lim_n rho_2(G^{boxtimes n})^{1/n} = sup_n rho_2(G^{boxtimes n})^{1/n}
```
exists by Fekete's lemma, and satisfies `F_2(G) >= Theta(G)` and
`F_2(G) >= rho_2(G)`. Also `F_2(G boxtimes H) >= F_2(G)F_2(H)` from
`(G boxtimes H)^n = G^n boxtimes H^n` and supermultiplicativity.

### 4.2 What is NOT proved: H3 is an upper bound

H3 (original w2 Phase 0 direction) is:
```
exists C:   rho_2(G boxtimes H) <= C * rho_2(G) * rho_2(H)     for all G,H,
```
the **upper** submultiplicativity up to constant (with `C>=1`). This is a
different inequality from supermultiplicativity. Supermultiplicativity gives
a lower bound and does not imply H3; it only prevents `rho_2` from being
submultiplicative with `C<1` (indeed `rho_2(C5^2)=5 > 2^2=4`, so `C>=5/4` is
forced). Status: **OPEN**; neither proved nor refuted here. Consequences:
- Without H3 (or a direct all-`n` upper bound on `rho_2(C7^n)`), the values
  `rho_2(C7)=3`, `rho_2(C7^n)` are lower bounds on `F_2(C7)` and cannot certify
  `F_2(C7)<theta(C7)`. In particular the n=1 value `3` is not an upper bound on
  `F_2(C7)`; `F_2(C7) >= rho_2(C7)=3` and `F_2(C7) >= Theta(C7)`.
- H2 alone makes `rho_2` monotone but does not make `F_2` a spectral point;
  H3 (plus normalization) is needed to get the upper/product properties
  required by the closure theorem in w2 Phase 0 §3.1.
- The C5 gate: `C >= rho_2(C5^2)/rho_2(C5)^2 = 5/4`; then
  `C rho_2(C7)=1.25*3=3.75 > theta(C7)`, so finite n=1 cannot certify the
  window through H3 either; one needs asymptotic `rho_2(C7^n)^{1/n}<theta`.

---

## 5. Other monotonicity tests

- **Induced-subgraph monotonicity (PROVED).** If `G` is an induced subgraph of
  `H`, then `rho_2(G) <= rho_2(H)`. Proof: take an optimal `mu` on `G`; extend
  it to `nu` on `H` by `nu(U)=mu(U intersect V(G))` when `U subset V(G)` and
  `nu(U)=0` whenever `U` contains a vertex of `V(H)\V(G)`. Then `M_nu` is the
  block matrix `M_mu` plus zero rows/columns (moments involving outside
  vertices are 0), hence PSD; `nu(empty)=1`; objective is the same as on `G`.
  So `rho_2(H) >= rho_2(G)`. (Equivalently, moments involving outside vertices
  set to zero.) This is also automatic for `alpha`.
- **Plain homomorphism monotonicity is false, as for `alpha`.** For a
  non-surjective graph homomorphism `phi:G->H`, `alpha(G)>=alpha(H)` need not
  hold: `G=K1 -> H=Kbar_2` is a homomorphism but
  `rho_2(K1)=1 < 2=rho_2(Kbar_2)` (and `alpha(K1)=1<2=alpha(Kbar_2)`). So
  "plain hom monotonicity" is not a valid general property and its failure is
  not a defect of `rho_2`.
- **Surjective standard homomorphisms `G->H`:** `alpha(G)>=alpha(H)` is true;
  we tested 7 ordered pairs among the structured list (where a surjective hom
  exists), all satisfied `rho_2(G)>=rho_2(H)` within tolerance, 0 violations.
  No general proof is claimed here; H2 is about the cohomomorphism order.

---

## 6. Gap search: graphs with `rho_2 > alpha`

Because `alpha` is already cohomomorphism-monotone, a violation of H2 can only
occur on a graph where `rho_2(G)>alpha(G)` (for G or its image/source). We
searched for such graphs:

- exhaustive unlabeled `n<=6`: `rho_2=alpha` all 208 (`max |rho_2-alpha|=
  1.33e-7`);
- structured named graphs up to `n=15`: C5..C12, complements C9bar..C11bar,
  paths P6..P8, Petersen, Petersen complement, Grötzsch (Mycielski C5), Paley13,
  Kneser KG(6,2): all `rho_2=alpha` within `<1e-6`; also exploratory
  LineGraph(Petersen) `n=15`, C12: equal;
- deterministic random graphs n=7,8,9,10 (`05_gap_search.py`): all equal;
- earlier exploratory random n=7,8 (30+30 graphs) and n=9,10 (8+8 graphs):
  all equal (not all saved in JSON, but same solver/settings; the deterministic
  subset is in `05_gap_search.json`).

No candidate with `rho_2>alpha` was found. This is a negative search, not a
proof that `rho_2=alpha` universally; the H2 proof in §3 does not depend on it.

---

## 7. Deliverables and reproducibility

Files under this directory:

- `scripts/rho2lib.py` — independent rho_2 SDP, homomorphism backtracking,
  unlabeled graph generator.
- `scripts/01_verify_rho2.py`, `scripts/02_exhaustive_n6.py`,
  `scripts/03_structured_h2.py`, `scripts/04_pushforward_product.py`,
  `scripts/05_gap_search.py`, `scripts/06_make_summary.py`.
- `outputs/01_verify_rho2.json`, `02_exhaustive_n6.json`,
  `03_structured_h2.json`, `04_pushforward_product.json`,
  `05_gap_search.json`, `summary.json`.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w1_h2_monotonicity/scripts
for s in 01_verify_rho2.py 02_exhaustive_n6.py 03_structured_h2.py \
         04_pushforward_product.py 05_gap_search.py 06_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

No files outside the write scope were modified; no git commands, no package
installs, no compiled binaries, no `__pycache__`.

### Honest status summary

| statement | status |
| :--- | :--- |
| H2 (`rho_2` cohomomorphism-monotone) | **PROVED** for all finite graphs (§3); finite tests corroborate |
| `rho_2` normalization and `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(Kbar_n)=n`, `rho_2(K_n)=1` | **verified** two solvers |
| exhaustive H2 on all unlabeled n<=6 (28,594 ordered pairs) | **verified** 0 violations (solver tolerance) |
| structured H2 up to n=10 (58 ordered pairs) | **verified** 0 violations |
| `rho_2` strong-product supermultiplicativity | **PROVED** (§4.1), product moment feasibility numerically checked |
| H3 upper submultiplicativity up to `C` | **OPEN**; `C>=5/4` forced; not implied by supermultiplicativity |
| all-n bound `liminf rho_2(C7^n)^{1/n} < theta` | **NOT DECIDED**; requires H3/asymptotic control; no finite value gives it |
| graphs with `rho_2>alpha` | **none found** (all n<=6, named n<=15, random n<=10) |
| induced-subgraph monotonicity | **PROVED** (zero extension) |
| plain non-surjective hom monotonicity | **false** (`K1 -> Kbar2`), as for alpha |
