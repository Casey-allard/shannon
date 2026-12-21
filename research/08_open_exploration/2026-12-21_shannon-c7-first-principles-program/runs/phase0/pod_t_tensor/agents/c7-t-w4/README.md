# c7-t-w4 — Constructive families of non-product / sound fitting tensors (C7)

Agent `c7-t-w4` of Pod T. All writes are inside this directory. Scope follows
`COMMON_BRIEF.md` and the superseding `ADDENDUM_T_FITTING.md`: we build explicit
C7-fitting tensors, both the closed clique-fitting sub-case and the larger
sound **pattern-fitting** class (P3-star, P4-path), compute exact invariants,
and test the monomial degeneration / subrank frontier.

## Bottom line (honest status)

* **No genuine monotone multiplicative functional H and fitting tensor T with
  H(T) < theta(C7) = 3.3176672073940954 was found.** No certified value in the
  window `(3.2588407547, 3.3176672074)` exists in any family evaluated here.
* We proved/enumerated (exact, with runnable verification) a **large structural
  no-go** for sound pattern tensors:
  - **Generic-full-support P3-star tensors are sealed at ≥ 4** by an explicit
    monomial degeneration `<4> ≤_deg T`. The same holds for **every** P3-fitting
    tensor with enough nonzero off-diagonal entries: the zero set must hit all
    feasible 4-matchings, and the minimum hitting set has size **36** of the
    56 off-diagonal P3-support triples.
  - We enumerated **all 8470 feasible monomial 4-matchings** D for the P3-star
    support and gave an exact HiGHS ILP proof that the minimum hitting set of
    the off-diagonal hyperedges `E_D = D \ diag` has size 36, so degeneration-free
    P3 supports have at most 20 nonzero off-diagonal triples.
  - **P4-path support (189 tuples)** also admits explicit monomial
    `<4> ≤_deg T` certificates for generic tensors (explicit integer weights and
    unique-minimiser 4-matching verified).
* On the surviving sparse escape supports we found an **exact rational non-clique
  P3-star-fitting tensor with flattening ranks (7,7,4) and
  `Q(T) = Q~ (T) = 4` exactly**. This is an optimal slack-rank example
  (rank 4 is the proven floor for any sound C7 tensor), but its asymptotic
  subrank is 4, not below theta. A symbolic D7-circulant P3 tensor with ranks
  (7,7,5) is also given.
* For all candidates, exact flattening ranks are ≥ 4 (consistent with Fact A/B
  and Stage-34). The best rigorous upper bound on Theta(C7) certified from the
  tensor invariants evaluated here is **4** (not < theta). CVZ single/two-copy
  moment-polytope lower bounds are recorded numerically; their exact flattening
  rank upper bounds are ≥ 4.

## 1. Setting and notation

`V = Z/7`, `C7` edges `{v,v±1}`. For a tensor `T ∈ F^{V^d}` we normalise
diagonal entries to 1.

* **clique-fitting** (K3 pattern): support = 49 tuples for d=3.
* **sound P3-star-fitting** (edges {1,2},{1,3}, centre mode 1): support =
  `7·3² = 63` triples = 49 clique + 14 extra `(a,a-1,a+1)`, `(a,a+1,a-1)`.
* **P4-path-fitting**: edges {1,2},{2,3},{3,4}; support = `7·3³ = 189` quadruples.
* **degeneration-monotone functional**: a restriction-monotone, GL-invariant
  functional `H` satisfying `H(T_0) ≤ H(T)` whenever `T_0` is a degeneration
  (limit of local linear images) of `T`. Flattening ranks, tensor rank and the
  asymptotic subrank `Q~` (when lower semicontinuous, as used in the prior
  Stage-30/34 arguments) are in this class. For such H,
  `<4> ≤_deg T  ⇒  H(T) ≥ H(<4>) = 4`.

## 2. Abelian code tensors (brief update)

For `C ≤ (Z/7)^d` a subgroup code, `T_C = Σ_{c∈C} ⊗_j e_{c_j}` is C7-fitting
(in the original clique sense) only when `C` is diagonal:
if `c∈C` is nonconstant with two coordinates differing by `δ≠0`, then `2c∈C`
has those coordinates differing by `2δ∉{0,±1}`; moreover as `m` runs over
`1..6`, `mδ` runs over all nonzero residues mod 7, so some `mc` breaks clique
support. For an affine coset `a+C` with C diagonal, diagonal entries are nonzero
for all 7 vertices only if `a` is constant. Hence only diagonal code tensors
(and their scalar rescalings) occur. This is proved directly, no computer search
needed; `scripts/p3_scan.py` and `outputs/p3_scan.json` record the P3 analogue
of the support counts.

## 3. Exact P3-star results

### 3.1 Generic monomial degeneration `<4> ≤_deg T`

Explicit integer weights (vertex order 0,…,6):
```
alpha = (0,-2,-4,-6, 2,10,10)      mode 1
beta  = (1, 2, 3, 4, 4, 5, 0)      mode 2
gamma = (1, 2, 3, 4, 4, 5, 0)      mode 3
```
For `T_t(i,j,k) = t^{alpha_i+beta_j+gamma_k} T(i,j,k)`, over all 63 P3-support
triples the exponent is ≥ 0, and the unique minimisers (exponent 0) are
```
D = {(0,6,6), (1,0,0), (2,1,1), (3,2,2)}   (all four are clique triples)
```
(verified in `scripts/verify_claims.py`, `outputs/verification.json`).
Therefore every P3-star-fitting `T` with `T(0,6,6)T(1,0,0)T(2,1,1)T(3,2,2) ≠ 0`
satisfies `<4> ≤_deg T`: as `t→0` its leading part is the 4-entry tensor
supported on D with distinct coordinates in all modes, GL-equivalent to `<4>`.
Consequently every degeneration-monotone H gives `H(T) ≥ 4` on every such T.
This includes the all-ones P3 tensor and every generic full-support P3 tensor.
It is a different certificate from the lead's adapted one using the extra triple
`(3,4,2)`; both are valid.

### 3.2 Complete enumeration of feasible 4-matchings and hitting-set bound

We characterize all monomial coordinate-weight degenerations to a 4-entry
diagonal tensor. Write `D = {(a, b_a, c_a) : a ∈ A*}`, `|A*|=4`, with all `a`,
all `b_a`, all `c_a` distinct and minimised uniquely by additive weights
`alpha,beta,gamma`. Because P3 support has product structure
`b,c ∈ N[a]={a-1,a,a+1}` over the centre `a`, a set of additive weights has
minimiser set exactly such a matching iff for each `a ∈ A*` the value `b_a` is
the unique β-minimum over `N[a]` (strict preference constraints acyclic) and
`c_a` is the unique γ-minimum over `N[a]`; α can always be chosen to single out
`A*` as the exact minimiser set.

* enumeration (`scripts/p3_degeneration_matchings.py`):
  `532` feasible b-maps total; **8470 distinct feasible 4-matchings D**;
  diagonal-triple count histogram: `{0:5278, 1:2800, 2:378, 3:14}` (max 3, as
  expected from α(C7)=3 local minima on a 7-cycle).
* A support `O ⊆ offdiag` (56 triples) admits a degeneration iff `E_D ⊆ O` for
  some D, where `E_D = D \ diag`.
* Exact minimum hitting set of the 7952 distinct hyperedges `E_D`
  (sizes {1:14, 2:322, 3:2338, 4:5278}) is **36**; computed by ILP
  (`scripts/p3_hitting_set.py`, `outputs/p3_hitting_set.json`). Hence:
  - any P3-fitting tensor with ≥ 21 nonzero off-diagonal entries (and all 7
    diagonal entries nonzero) admits a monomial `<4>≤_deg` degeneration;
  - degeneration-free supports need ≥ 36 off-diag zeros, i.e. at most 20 nonzero
    off-diag triples. We verified an ILP-optimal 20-entry support contains no
    `E_D`; the lead independently built one with ranks (7,7,7).
* Reflection-symmetric/tranlation-invariant orbits: single translation orbit
  patterns `(0,±1)` and `(±1,0)` and their reflection closures have size 7 or 14
  and are degeneration-free; patterns involving a leaf-to-leaf step or
  `(±1,±1)` already contain a matching. `scripts/p3_scan.py` scanned 1715
  reflection-symmetric circulant members: **all have exact Q flattening rank 7**
  (one tensor has rank 6 mod 3, still Q-rank 7).

### 3.3 Exact sparse escape tensor with `Q(T) = Q~(T) = 4`

`T = Σ_{a=0}^{6} e_a ⊗ e_a ⊗ f_a` with columns `f_a` of the rational matrix
```
F = [[ 1,-1, 0, 0, 0, 0, 0],
     [-1, 1, 0, 0, 0, 0, 0],
     [ 0, 0, 1,-1, 0, 0, 0],
     [ 0, 0,-1, 1, 0, 0, 0],
     [ 0, 0, 0, 0, 1,-1, 0],
     [ 0, 0, 0, 0,-1, 1, 0],
     [ 0, 0, 0, 0, 0,-1, 1]]     (rank 4)
```
`T_{a,b,c} = F[c][a] δ_{a,b}`, exactly supported on P3-allowed triples
(diagonal `(0,0)` plus `(0,±1)`-type orbits). Facts (all verified exactly):
* Fitting: diagonal entries `F[a][a]=1` all nonzero; every nonzero entry is
  P3-allowed.
* Exact flattening ranks: `(7,7,4)` (modes 1,2 are 7; mode 3 equals rank F=4).
  In `outputs/final_catalog.json` keys `(0,),(1,),(2,)` → `7,7,4`.
* Tensor rank = 7 exactly (≥7 from mode-1/2 flattening rank; ≤7 from the
  displayed 7-term sum).
* **Restriction `Q(T) ≥ 4`:** with `A=B` the coordinate projection onto
  `{0,2,4,6}` and `C` the map sending independent vectors
  `f_0=e_0-e_1, f_2=e_2-e_3, f_4=e_4-e_5, f_6=-e_5+e_6` to `e_1,e_2,e_3,e_4`,
  `(A⊗B⊗C)T` is diagonal with entries 1 and zero off-diagonal
  (`outputs/verification.json` records the exact contraction).
* **`Q~(T) ≤ 4`:** the flattening rank across the cut `(modes 1,2)|mode 3` is
  the rank of F = 4; flattening ranks are restriction-monotone multiplicative
  upper bounds on `Q~` (asymptotic subrank ≤ asymptotic rank ≤ cut flattening
  rank). Hence `Q(T)=Q~(T)=4` exactly.
* The support contains no `E_D` (only `db=0` patterns with `b=a`), so it is
  **not** covered by the monomial degenerations of §3.1–3.2; its `Q~=4` comes
  from an ordinary restriction instead of a degeneration. It is therefore a
  counterexample to any naive claim that escaping monomial degenerations implies
  `Q~<4`.

Exact tensor entries: `outputs/tensor_p3_rank4_Q4.json` (list of 14 nonzero
mode-normalized entries; diagonal all 1). Symbolic circulant rank-5 companion:
`f_a = e_a + c(e_{a-1}+e_{a+1})`, `c = -1/(2 cos(2π/7))`; eigenvalues
`1+2c cos(2πk/7)` vanish exactly for `k=±1`, so ranks are `(7,7,5)` and
`Q~=5` (by the same independent-columns argument; not saved as an explicit
rational array because c lies in `Q(ζ7+ζ7^{-1})`).

## 4. P4-path support

We found explicit integer mode weights (LP feasibility, exact integer rounding)
with **unique minimiser set** equal to the 4-matching
```
D = {(6,5,5,6), (0,6,0,0), (5,4,3,4), (2,1,2,1)}
```
inside the 189 P4-path-fitting quadruples:
```
w0=(1, 1, 0, 4, 4, 3, 2)
w1=(-1, 0, 4, 4, 0,-4,-2)
w2=(2, 2, 0,-6, 0, 0, 4)
w3=(-1, 0, 4, 4, 3, 3, 2)
```
(rows indexed vertex 0..6; verified in `scripts/verify_claims.py` and
`outputs/p4_lp_search.json`). Hence every P4-path-fitting tensor with nonzero
entries on those four quadruples has `<4> ≤_deg T` and `H(T) ≥ 4` for every
degeneration-monotone H. Generic P4 tensors are therefore sealed at ≥4 too;
only zero-pattern escapes can remain (not enumerated here).

## 5. Other families and exact invariants

`outputs/final_catalog.json`, `outputs/scan_basic.json`, `outputs/p3_scan.json`.

* **Classical clique tensors d=3**: `T_clique` all-ones closed-clique ranks
  `(7,7,7)`; single/two-copy CVZ lower bound `4.8712226259`;
  `T_cover` (4-clique partition) ranks `(4,4,4)` and is GL-equivalent to `<4>`
  (disjoint clique indicators independent with left inverses), so every
  semiring spectral point gives exactly **4**; single-copy entropy bound
  `3.3960464454` (matches prior w06).
* **Symmetric translation-invariant order-3 family** `T(q,r)` (diag=1,
  `T_{v,v,v+1}=q`, `T_{v,v+1,v+1}=r`): grid of 64 rational parameter pairs; all
  exact flattening ranks are 7 (unless zero diagonal). CVZ lower bounds: e.g.
  `q=r=1` (clique) 4.8712; `q=r=1/2` 4.5677; `q=1,r=0` 6.5619; `q=1,r=-1` 6.1475; etc. recorded in `scan_basic.json`. No
  value near the theta window.
* **Edge rank-1 sums** `Σ_v (a e_v + b e_{v+1})^{⊗d}` for d=3,4,5:
  d=3,4,5 generic ranks all 7; the exceptional order-4 member
  `d=4, a=1,b=-1` (diagonal `a⁴+b⁴=2`) has exact flattening ranks
  `(6,6,6,6)` on single-mode cuts and `7` on 2|2 cuts (all other cuts 7),
  single-copy CVZ uniform LB `4.8185920`, rank upper bound 6. This is a genuine
  non-product order-4 fitting tensor with a slack rank-6 cut.
* **Order-4 diagonal lifts** of order-3 symmetric fitting tensors: ranks range
  `(7,21,21,7,7,7,7)` or all-7; no small-rank drop.
* **D7/translation-symmetric order-4/5 families**: all ranks 7 (or 14 on splits);
  CVZ lower bounds: best among d4 sampled is 5.0675 (`p1=1,p2=1`), far above
  theta; upper bounds from ranks are 7.
* **Reflection-symmetric P3 D7-pair orbit tensors** (`db=0,dc=±1` or
  `db=±1,dc=0`): all exact ranks 7; special orbits reduce to `<7>` in disguise
  (`T=Σ_a e_a⊗e_a⊗f_a` with `f_a` forming an invertible circulant matrix).
  Single-copy mode entropies can be as low as 1.99937 bits
  (`2^H=3.99826`), but flattening ranks are 7 and the entropy is not a valid
  monotone functional.
* **Calibration**: `theta(C7)=3.3176672073940954`, lower corridor
  `3.2588407547461085`, `H_f(C7)=3.5`, `alpha(C7)=3`, `sqrt5` for C5,
  G27 positive control (Haemers 7<9) from prior work. Our exact rank library was
  self-checked against Fraction/Integer rank agreement and matches the known
  `T_clique` CVZ entropy value `4.8712226259` and `T_cover` value `3.3960464`.
  C5 sanity: the odd-cycle partition clique-cover uses 3 cliques (`<3>`), so no
  integer functional drops below 3 ≥ sqrt5; no contradiction.

## 6. Functional upper bounds: what is certified

* **Exact spectral point bounds**: all flattening ranks computed exactly over
  Q (fraction-free integer elimination; cross-checked mod several primes, and
  with slow `Fraction` elimination for small matrices). Minimum value on any
  fitting candidate is 4 (cover / rank-4 escape). Hence certified ≤ 4, not
  < theta.
* **CVZ quantum functionals**: we computed single-copy and (d=3) two-copy
  reduced-density spectra and the corresponding moment-polytope entropy lower
  bounds `LB = 2^{Σ θ_i H_i}` (these are numerical floats computed by numpy SVD
  from exact entries; they are lower bounds on F_theta, not certified proofs of
  F_theta itself). Exact flattening rank upper bounds `∏ r_i^{θ_i}` are ≥ 4.
  All reported LB values are ≥ 3.396 (cover) and no certificate places any
  F_theta in the theta window. For our new rank-(7,7,4) tensor the uniform θ
  interval is numerically `[5.5052, 5.8088]`, and the vertex θ=e3 value is
  exactly r3=4.
* **Geometric cut integral**: by Fact B every cut rank of every sound tensor is
  ≥ 4, so the Gaussian cut integral is ≥ 4 on every C7-fitting tensor; no win.
* **Subrank**: the only exact `Q~<theta` candidate would need `Q~<3.3177`; no
  such tensor exists in any family we built. The minimum exact `Q~` found is 4
  (attained by `T_cover` and the new P3 tensor with F rank 4).

## 7. Files and reproduction

Run from this directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

| Script | Role / outputs |
|---|---|
| `scripts/lib_tensors.py` | exact Q/F_p ranks, flattening matrices, fitting/support checks |
| `scripts/families.py` | clique, cover, symmetric edge-profile, edge-rank-1, lifts |
| `scripts/scan_basic.py` | order 3/4/5 family scan → `outputs/scan_basic.json`, log |
| `scripts/p3_scan.py` | P3-star support, circulant 9-param ansatz, ranks → `outputs/p3_scan.json` |
| `scripts/p3_rank_search.py` | random P3 rank-drop search → `outputs/p3_rank_search.json` (none found) |
| `scripts/search_rank4_sym3.py`, `scripts/probe_rank4_sym3.py` | numerical Gr(4,7) search for symmetric rank-4 fitting tensors (exploratory; temporary `.npz` removed) |
| `scripts/p3_degeneration_matchings.py` | enumeration of 8470 monomial 4-matchings → `outputs/p3_degeneration_matchings.json` |
| `scripts/p3_universal_witness.py` | explicit witness per off-diagonal triple → `outputs/p3_universal_witness.json` |
| `scripts/p3_hitting_set.py` | exact ILP minimum hitting set 36 / escape support 20 → `outputs/p3_hitting_set.json` |
| `scripts/p4_degeneration_search.py` | initial random P4 weight search (none found) |
| `scripts/p4_lp_search.py` | LP P4 monomial degeneration search → `outputs/p4_lp_search.json` |
| `scripts/search_lowrank_F.py` | numerical cyclic-tridiagonal rank-4 search (superseded by exact construction) |
| `scripts/final_catalog.py` | exact invariants of final catalog → `outputs/final_catalog.json`, `outputs/tensor_p3_rank4_Q4.json` |
| `scripts/verify_claims.py` | standalone exact verification → `outputs/verification.json` |

All outputs are text/JSON; temporary binary `.npz`/`.npy` files were removed.
No git, no installs, no network, no writes outside this directory.
