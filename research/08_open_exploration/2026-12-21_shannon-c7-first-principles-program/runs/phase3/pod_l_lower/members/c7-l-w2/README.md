# c7-l-w2 — Phase 3: theta(G') for Q_H^2 and fractional Haemers

Worker `c7-l-w2`, Pod L (`task-64`). Read `PHASE2_SYNTHESIS.md` and Phase-2
outputs. Wrote only under this Phase-3 member dir.

## 1. Target and reduced graph G'

`Q = Q_H` (49 vertices, `theta(Q)=5.216754752740535`, `alpha(Q)=4`).
`Q^2 = Q⊠Q` has 2401 vertices, degree 728, and
`theta(Q^2)=theta(Q)^2=27.214530150240957`.
Fix `0=(0,0)`. The closed neighborhood `N[0]` has 729 vertices, so

```
G' = Q^2[Nbar(0)] has 1672 vertices.
alpha(Q^2) = 1 + alpha(G')  (by vertex-transitivity of Q^2),
alpha(Q^2) <= 1 + theta(G').
```

New exact structural data (`scripts/gprime_structure.py`,
`outputs/gprime_structure.json`):

- `|V(G')|=1672`, `|E(G')|=444588`, degrees min/max `215..648`;
- adjacency spectrum min/max `-117.3358835..543.4068203`;
- `G0 = Stab_{Aut(Q^2)}(0)` has order **72**, isomorphic to
  `(C6 x C6) ⋊ S2` (`Aut(Q^2)=Aut(Q) wr S2`, `Aut(Q)=Z7^2 ⋊ C6`);
- **45 vertex orbits**, orbit sizes `4,8,12,24,36,72`;
- **42816 ordered-pair orbits** (Burnside check `(1/72)Σ_g fix(g)^2`);
- `omega(G')=64` (product of a max clique of `Q` contained in the 22
  nonneighbors of 0 in Q with any max 8-clique of Q; upper bound
  `omega(Q^2)=omega(Q)^2=64`). Hence
  `fractional clique cover >= 1672/64 = 26.125 > 26`; no clique-cover or
  disjoint-clique-subgraph theta bound can give `<26`.

## 2. (1) theta(G'): symmetry reduction done, SDP value NOT obtained

Using the character table of `G0=(C6 x C6)⋊S2` (C6 characters `eta_k`,
`k=0..5`; swap `S2`), the permutation representation on `V(G')` decomposes
into 27 irreps:

- 12 one-dimensional irreps `(k,eps)` (`k=0..5`, `eps=±1`), characters
  `eta_k(g1)eta_k(g2)*eps^{sw}`, with multiplicities
  `k=0:45/40, k=1:18/15, k=2:18/15, k=3:40/35, k=4:18/15, k=5:18/15`
  (`eps=+1/-1`);
- 15 two-dimensional irreps indexed by unordered pairs `{a,b}` of distinct
  C6 characters, multiplicities
  `{0,1}:53,{0,2}:53,{0,3}:80,{0,4}:53,{0,5}:53,{1,2}:33,{1,3}:50,{1,4}:33,
  {1,5}:33,{2,3}:50,{2,4}:33,{2,5}:33,{3,4}:50,{3,5}:50,{4,5}:33`.

Checks: `Σ d_rho m_rho = 1672`, `Σ m_rho^2 = 42816` = number of ordered-pair
orbits (commutant dimension). Therefore a `G0`-invariant theta primal SDP
reduces exactly to 12 PSD blocks of size `m_rho` and 15 PSD blocks of size
`2 m_rho` (total PSD side sum 1672), with **42816 real variables** and
**6759 edge-orbit equality constraints**. The `alpha(Q^2)`-relevant
`theta(G')<26` test would be a valid numerical SDP certificate if solved,
but this large block SDP was **not** completed: we constructed the
representation-theory reduction (and began explicit isotypic bases in
`scripts/gprime_basis.py`; the 2-d 2m=106..160 T-operator construction was
too slow and was stopped). **No exact/numerical value of theta(G') is claimed.**

Available rigorous bounds:

```
20 <= alpha(G') <= theta(G') <= theta(Q^2) = 27.214530150240957.
```

The lower 20 comes from the verified 21-set in Q^2 (w1 Phase 3, containing
0 by translation); the upper theta bound is induced-subgraph monotonicity.
Concurrent pods proved `alpha(G')<=23` (row-fibre, w3) and
`alpha(Q^2)<=24`, so `alpha(Q^2) in [21,24]`, `Theta(Q) >= sqrt(21) =
4.58257569495584`, and the question `theta(G')<26` is now weaker than the
already available row-fibre bound; no theta(G') obstruction was obtained.

**Fractional clique-cover lower bound 26.125** shows why the simplest
subgraph/clique-cover theta upper bound cannot reach `<26`; a genuine
block-SDP solve is needed.

## 3. (2) Fractional Haemers bound of Q: formulation and bounds

From Bukh–Cox, *On a fractional version of Haemers' bound* (local copy in
`phase2/pod_a_algebraic/.../_bukh_cox.html`): an `(n,d)`-representation of a
graph over a field F assigns `A_v,B_v in F^{n x d}` to each vertex with
`A_v^T B_v=I_d` and `A_u^T B_v=A_v^T B_u=0` whenever `uv` is a nonedge.
Then

```
H_f(G;F) = inf { n/d : G has an (n,d)-representation over F },
Theta(G) <= H_f(G;F) <= H(G;F),  and H_f is multiplicative.
```

For `Q=Q_H`:

- `alpha(Q)=4`, `Theta(Q)>=sqrt(21)=4.582575695` (w1 21-set in Q^2);
  `theta(Q)=5.216754752740535`.
- Fractional clique cover of `Q` is `49/omega(Q)=49/8=6.125` (phase 2;
  equivalently `chi_f(complement Q)=49/8`), and Theorem 8 of Bukh–Cox gives
  `H_f(Q) <= 49/8 = 6.125`.
- Thus `4.582575695 <= Theta(Q) <= H_f(Q;F) <= 6.125` (same lower bound for
  every field). A theta-tightness refutation requires an explicit
  presentation with `n/d < 5.21675475274`; this is **not excluded** by these
  bounds (gap `[4.5826,5.2168)` in `H_f` is open).
- d=1 presentations are exactly Haemers matrices of rank `n`. To beat theta
  one needs rank <=5. Phase-2 probes found: constant-diagonal ranks over
  F2/F3/F5/F7 `(42,49),(49,30),(49,49),(49,49)`; diagonal local-search best
  `(49,40,45,46)`; exact CSP ruled out only symmetric `M=BB^T` rank<=5 over
  F2. **No rank<=5 matrix and no (n,d) presentation with n/d<5.21675475 was
  found; fractional Haemers (d>=2) and general non-symmetric minrank remain
  open.** The cube-frame/Cayley ansatz was not solved to a presentation.

## 4. Bottom line

- Phase 3 did **not** establish `theta(G')<26`; it did produce the complete
  exact `G0`-isotypic decomposition/reduction sizes of the 1672-vertex
  reduced graph, its spectrum/degree/clique data, and the obstruction
  `fractional clique cover >=26.125`.
- No fractional Haemers presentation below theta(Q) was found; the general
  bounds are `sqrt(21) <= Theta(Q) <= H_f(Q) <= 6.125`, leaving
  `H_f(Q)<theta(Q)=5.21675475` open.
- Conditional target unchanged: `Theta(Q)=theta(Q)` still open; if true then
  `Theta(C7)=theta`. Any strict Q_H upper bound would only refute this
  candidate, not prove `Theta(C7)<theta`.

## 5. Files

- `scripts/gprime_structure.py` — G' construction, orbit/Burnside counts,
  spectrum, irrep multiplicities, symmetry-reduction dimensions.
- `scripts/gprime_basis.py` — attempt to construct adapted isotypic bases
  (1-d parts complete; stopped in the first 2-d T-operator stage; not used
  for a claimed value).
- `outputs/gprime_structure.json` (+ stdout/stderr), `outputs/gprime_basis_stdout.txt`.
- No exact theta(G') or fractional-Haemers certificate was produced; all
  numeric data above are labelled accordingly.

Runs used `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs,
network, git, or writes outside this member dir.
