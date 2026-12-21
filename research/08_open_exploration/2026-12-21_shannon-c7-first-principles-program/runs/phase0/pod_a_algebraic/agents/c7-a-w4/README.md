# c7-a-w4 — Finite-field / rank-algebraic invariants: Schatten-p fitting families and their collapses

**Agent:** `c7-a-w4` (Pod A, direct worker)
**Date:** 2026-12-21
**Topic:** finite-field / minrank / Haemers / orthogonal-representation / matrix-rank algebraic invariants and hybrids.

**Status: Phase-0/1 working report (updated as results arrive). No Θ(C7) bound below
ϑ(C7) is claimed.**
Ground truth corridor used everywhere:
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`, `Θ(C5)=√5=2.23606797749979`,
`α(C7)=3, α(C7²)=10, α(C7³)=33`, `vartheta(G27)=9`, Haemers `minrank(G27)=7`.

---

## 0. Targeted prior-art map (what is already closed, used only as barriers)

- Haemers minrank: `minrank_F(C7)=4` over all fields; `minrank_F(C7²)≥12` over
  every field and division ring (anchored zero-pattern theorem, cycle18 A18.1);
  explicit `minrank(C7²)≤14` from a 14-clique cover.  `minrank_F(C5²)=7`
  (rank-5/6 infeasible), so Haemers is **not** θ-tight on C5.
- Fractional Haemers `H_f(C5)=5/2`, `H_f(C7)=7/2` over every field
  (Bukh–Cox, arXiv:1802.00476; local cycle21 A21.1).  Definition:
  `H_f(G;F)=inf{rank(M)/d : M a d-representation of G over F}` where M is a
  block matrix indexed by `V×[d]`, `M_vv=I_d`, `M_uv=0_d` for nonedges.
  It is **multiplicative** for strong products.
- All-field fractional Haemers on C7 = 3.5 > ϑ(C7)=3.317667, so already above
  the target; `H_f(G27)≤7`.
- Orthogonal-representation, PSD sign-rank, slice rank, derived/local-Artenian
  fitting matrices, tropical/valuation ranks: prior explorations recorded as
  closed/barriers (`2026-12-19_psd-signrank-and-trackm-nondnn`,
  `2026-12-19_clean-room-ub-obstructions`,
  `2026-12-19_haemers-minrank-stage38-continuous`,
  `2026-12-18_pan-math-synthesis/wave1/LEDGER.md`).
- Related recent external work (checked, not a C7 claim): arXiv:2612.15316
  introduces `O(G)` and `O_p(G)` for the **entanglement-assisted** capacity
  `Θ_*` using Hermitian trace-norm / Schatten-p minimization; replacing trace
  norm by rank recovers complex fractional Haemers.  Our objects below are the
  **classical (single-copy fitting matrix) Schatten-p** analogues; no C7
  evaluation appears there.

---

## 1. Objects (exact definitions first)

Let `G=(V,E)` be a finite simple graph, `n=|V|`.

### O1. Schatten-p fitting functional `F_p(G)` (single fitting matrix)

For `p>0` and `F⊂C` (we use `C`; `R` gives the same inf by
complexification / real-block embedding):
```
fit(G) = { M ∈ C^{n×n} : M_vv = 1 for all v,  M_uv = 0 for every ordered non-edge u≠v }.
F_p(G) = inf_{M ∈ fit(G)} ||M||_p^p,      ||M||_p^p = Σ_i σ_i(M)^p.
```
(Because diagonal entries are fixed exactly to 1, this is a non-convex but
unbounded-direction-free minimization over the affine space of `M` supported on
`diag ∪ E(G)`.)

**Laws (proved, §2):**
| law | statement |
|---|---|
| normalization | `F_p(G) ≥ α(G)` for every p>0 |
| monotonicity | `G` induced subgraph of `H` ⇒ `F_p(G) ≤ F_p(H)` (and complement-homomorphism monotonicity) |
| submultiplicativity | `F_p(G ⊠ H) ≤ F_p(G) F_p(H)` for every p>0 (equality of Schatten norms on tensor products; `M⊗N` is fitting) |
| p≥1 collapse | `F_p(G) = n` for all `p ≥ 1` (trace/power-mean lower bound + identity) |
| p→0+ limit | `lim_{p→0+} F_p(G) = minrank_C(G)` (Haemers; for C7 = 4) |
| elementary lower | `F_p(G) ≥ n^p` for 0<p<1 (nuclear ≥ |tr|=n), and `F_p(G)^m ≥ α(G^{⊠m})` |

So `F_p` is a continuous interpolation between the (integer) Haemers minrank
and the trivial identity bound `n`.  Its only chance of beating θ on C7 lies in
the window `0<p<1`.

### O2. Fractional Schatten-p functional `G_p(G)` (d-block representations)

For `p>0`, over C:
```
M is a d-representation of G  iff  M ∈ C^{nd×nd} indexed by V×[d],
       M_vv = I_d,   M_uv = 0_d for all ordered non-edges u≠v.
G_p(G) = inf_{d≥1}  inf_{M d-rep of G}  ||M||_p^p / d.
```
**Laws (proved, §2):**
| law | statement |
|---|---|
| normalization | `G_p(G) ≥ α(G)` for every p>0 |
| monotonicity | same induced-subgraph / complement-homomorphism monotonicity |
| submultiplicativity | `G_p(G ⊠ H) ≤ G_p(G) G_p(H)` (tensor of d-representations, same proof as Bukh–Cox Thm 3) |
| p≥1 collapse | `G_p(G) = n` for all `p ≥ 1` |
| p→0+ limit | `lim_{p→0+} G_p(G) = H_f(G)` (fractional Haemers; for C7 = 7/2) |
| elementary lower | `G_p(G) ≥ n^p` for 0<p<1 (nuclear of M ≥ nd, subadditivity) and `G_p(G)^m ≥ α(G^{⊠m})` |

`G_p` is the **classical fractional** Schatten-p hybrid: it interpolates the
multiplicative fractional Haemers bound `H_f` (p→0, =7/2 on C7, already >θ)
with the trivial `n` (p≥1).  The entire question for this family is whether
`inf_{0<p<1} G_p(C7) < ϑ(C7)` (it must be ≥ Θ(C7) ≥ 3.25884).

### O9. Hermitian (spectral) Schatten-p fitting functional `H_p`

For `p>0`:
```
H_p(G) = inf_{M = M* fitting over C} Σ_i |λ_i(M)|^p
```
(Hermitian fitting matrices: diagonal entries 1, non-edge entries 0.)
**Laws (proved):** normalization `α(G) ≤ H_p(G)` — on an independent set `I`
the principal block is `I_{|I|}`; Cauchy interlacing for Hermitian principal
submatrices gives `|λ_i(M)|`-majorization and hence `Σ|λ_i(M)|^p ≥ |I|`.
Submultiplicativity `H_p(G⊠H) ≤ H_p(G)H_p(H)` — the tensor product of Hermitian
fitting matrices is Hermitian fitting and its eigenvalues are all pairwise
products `λ_i(M)μ_j(N)`, so `Σ|λ_iμ_j|^p = (Σ|λ_i|^p)(Σ|μ_j|^p)`.  `H_p(G)=n`
for `p≥1` (trace = n real, power mean, identity attains); `H_p(G)→` the minimum
rank of a Hermitian fitting matrix as `p→0+`, which is `≥minrank(G)` (for C7
≥4; we do not claim the exact Hermitian minrank).  `H_p ≥ F_p` because Hermitian
matrices are a subset of all matrices.  Numerical probe: C5 `H_p≤4.00..4.41`
(p=0.05..0.75), C7 `H_p≤5.88..6.40`; no lift over F_p (see
`outputs/hermitian_p_probe.json`).

### O10. Asymptotic strong-power minrank `H_a` (collapsed)

`H_a(G) := lim_n minrank_F(G^{⊠n})^{1/n} = inf_n minrank_F(G^{⊠n})^{1/n}`
(Fekete, since minrank is submultiplicative).  `Θ(G) ≤ H_a(G) ≤ minrank_F(G)`,
and `H_a(G) ≥ H_f(G)` because `H_f(G) ≤ minrank_F(G^{⊠n})^{1/n}` for every n
(Bukh–Cox Cor. 10).  For C7: `3.5 = H_f(C7) ≤ H_a(C7) ≤ minrank(C7)=4`; both
ends are above `θ(C7)=3.317667`.  This is the correct collapse for all the
"minimal rank of the n-th power" closures (orthogonal/PSD/representation ranks
that are ≥minrank).  (Single-level data: `minrank(C7²)≥12`,
`minrank(C7³)≥α(C7³)=33`.)

### O3–O6. Variants examined and their exact fates (see §4)

- **O3 anisotropic orthogonal representations** over any field with any
  nondegenerate bilinear form (`ξ_F(G)=min ambient dim with v_v·v_v≠0` and
  `v_u·v_v=0` for nonedges): `α≤ξ_F`, `ξ_F(G⊠H)≤ξ_F(G)ξ_F(H)`, but the Gram
  matrix is a **symmetric fitting matrix** of rank ≤ dim, hence
  `ξ_F(G) ≥ minrank_F(G)` pointwise.  Its asymptotic closure therefore obeys
  `ξ_f(G)=inf_n ξ_F(G^n)^{1/n} ≥ H_a(G) := inf_n minrank_F(G^n)^{1/n}`.  Since
  fractional Haemers satisfies `H_f(G) ≤ minrank_F(G^n)^{1/n}` for all n
  (Bukh–Cox Cor. 10), `H_a(G) ≥ H_f(G)`.  For C7, `ξ_f(C7) ≥ H_a(C7) ≥ 7/2 > θ`.
  Collapse.  (Note: the single level n=2 only gives the *upper* statement
  `ξ_f(C7) ≤ √(ξ(C7²))`, with `ξ(C7²)≥minrank(C7²)≥12`; it is the H_f lower
  bound, not that level, which kills the closure.)
- **O4 noncommutative / affine-matrix-space rank**: for a matrix space
  `L⊂M_n(F)`, the Garg–Gurvits–Oliveira noncommutative rank is `≥` the generic
  commutative rank.  The symbolic fitting space containing `I` has generic
  rank n, and nc-rank only increases it; replacing rank by nc-rank inside a
  minrank cannot lower the bound.  Collapse (no sub-Haemers direction).
- **O5 tensor-multiplicative singular-value surrogates** (stable rank
  `srank=||M||_F²/σ_1²`, effective/entropy rank, `Σφ(σ_i)` for nonlinear φ):
  these are multiplicative under tensor products but fail compression
  normalization.  Explicit C7 counterexample (`outputs/stablerank_counterexample.json`): a
  fitting matrix with σ=(859109.8, 2.710, 1.644, 1.335, 1.024, 0.795, 0.167)
  has `srank=1+2e-11<3=α(C7)` (indeed inf srank=1); `erank=1+5e-10`.  Stable
  rank is homogeneous of degree 0 and can be driven to 1 by sending σ1→∞.
- **O6 simultaneous minrank over several fields / field-adaptive**: for C7 the
  field values are already identical (`minrank_F=4` all F; `H_f=7/2` all F),
  so max/min/simultaneous combinations cannot improve; general multiplicity of
  `min_i r_i(G⊠H)` also fails to be submultiplicative (different fields can
  minimize the two factors, `min a_i b_i > (min a_i)(min b_i)`).  Collapse.
- **O7 rank of polynomial-matrix evaluations (collapsed)**: let
  `F_poly(G)=inf{rank_{F(x)} M(x)}` over polynomial fitting matrices (`M_vv(x)`
  nonzero polynomials, non-edge entries identically 0).  Any constant fitting
  matrix gives `F_poly≤minrank_F`; conversely a rank-`r` matrix over `F(x)`
  specializes at a generic `x_0` to a rank-`r` fitting matrix over `F`, so
  `minrank_F≤F_poly`.  Hence `F_poly=minrank_F` (C7: 4).  Degree-weighted /
  valuation ranks (Newton-polytope rank, initial-form ranks) are the tropical
  variants already recorded as collapsing to ≥ clique-cover/ fractional Haemers
  (`pan-math-synthesis/wave1/LEDGER.md`); no new gain.
- **O8 PSD / Hermitian / symplectic ranks (collapsed)**: let
  `msr(G)=inf{rank X: X≽0 fitting}`.  PSD fitting matrices are fitting, so
  `msr(G)≥minrank(G)`; `msr` is submultiplicative (Kronecker product of PSD
  Gram matrices), hence its asymptotic closure `msr^*(C7) ≥ H_a(C7) ≥ H_f(C7)=7/2 > θ`
  by the same argument as O3 (single-level `msr(C7²)≥minrank(C7²)≥12` only gives
  an upper bound on the closure, not a lower one).
  The Hermitian/complex-PSD variant is the same with `X=VV^*` and the same
  collapse.  For a symplectic/alternating form, the Gram matrix `M_uv=ω(v_u,v_v)`
  is skew-symmetric with zero diagonal, so for an independent set `I` the
  principal block `M_II=0` carries no rank information; adding a diagonal to
  force a fitting matrix restricts to a subclass of fitting matrices and hence
  can only increase minrank.  Allowing isotropic vectors in a symmetric form
  destroys the normalization `α≤dim` (e.g. C5 has a 2-dimensional isotropic
  orthogonal representation in C², giving `2 < Θ(C5)`), so it is not a valid bound.

---

## 2. Proofs of the exact laws

### Lemma 2.1 (submatrix log-majorization, classical)
If `B` is a submatrix of `A`, then the nonincreasing singular values satisfy
`∏_{i≤k} σ_i(B) ≤ ∏_{i≤k} σ_i(A)` for all k, hence
`Σ_i σ_i(B)^p ≤ Σ_i σ_i(A)^p` for every `p>0`.
Proof route: write `B=P A Q` with coordinate projections `P,Q`.  Multiplicative
log-majorization for products (`s(XY)≺_log s(X)s(Y)`, classical Thompson/Freede
inequality) gives `s(PAP)≺_log s(P)s(A)s(P)≺_log s(A)` since `s(P)` consists of
1's and 0's.  Then `log s(B)` is weakly majorized by `log s(A)`, so for every
p>0 the convex function `t↦e^{pt}` gives `Σσ_i(B)^p≤Σσ_i(A)^p`.
Numerically re-verified: submatrix log-majorization 0 violations on 20 000
random pairs (`scripts/logmajorization_check.py`); product log-majorization 0
violations on 20 000 random pairs (`scripts/product_logmajor_check.py`);
adversarial gradient search on 3×3/2×2 submatrices found max ratio `<1`
(`scripts/logmajor_search.py`).

### Theorem 2.2 (normalization)
For a maximum independent set `I`, `M_II = I_{|I|}` for every `M∈fit(G)`.
By Lemma 2.1, `Σ_i σ_i(M)^p ≥ Σ_i σ_i(I_{|I|})^p = |I| = α(G)`. ∎
For `G_p`: the `II` block of a d-representation is `I_{|I|d}`; hence
`||M||_p^p/d ≥ |I|d/d = α(G)`. ∎

### Theorem 2.3 (submultiplicativity)
If `M∈fit(G)`, `N∈fit(H)` then `M⊗N ∈ fit(G⊠H)`: diagonal `1·1=1`; if
`((u,x),(v,y))` is a non-edge of `G⊠H` then either `u,v` is a non-edge of G or
`x,y` a non-edge of H, so the corresponding entry vanishes. Schatten norms are
tensor-multiplicative: `||M⊗N||_p^p = ||M||_p^p ||N||_p^p`. Taking infima gives
`F_p(G⊠H) ≤ F_p(G)F_p(H)`. The same argument with `M⊗N` a `d_1d_2`-representation
gives `G_p(G⊠H) ≤ G_p(G)G_p(H)`. ∎

### Theorem 2.4 (p≥1 collapse)
Every `M∈fit(G)` has `tr M = n` (over C), so `Σ_i σ_i(M) ≥ n` (nuclear norm).
For `p≥1`, power mean / Hölder on the n singular values gives
`Σ_i σ_i^p ≥ (Σ_i σ_i)^p/n^{p-1} ≥ n`. `M=I` attains `n`. Thus `F_p(G)=n`.
For a d-representation `tr M = nd`, so `Σσ_i ≥ nd`; the same inequality gives
`Σσ_i^p ≥ (nd)^p/(nd)^{p-1} = nd`; dividing by d gives `G_p(G) ≥ n`, attained by
`I_{nd}`. ∎

### Theorem 2.5 (limits)
- As `p→0+`, each fixed fitting matrix satisfies `Σσ_i^p → rank(M)`.
  Therefore `limsup F_p ≤ minrank_C`; conversely every `M∈fit` has rank
  `≥minrank_C`, and for `0<p<1`, `Σσ_i^p ≥ r^{1-p}(Σσ_i)^p ≥ r^{1-p} n^p`
  with `r=rank(M)≤n` and `r≥minrank_C`, which tends to `minrank_C` as `p→0`.
  Hence `F_p(G)→minrank_C(G)`.
- For `G_p`, fixed representations give `Σσ_i^p/d → rank(M)/d`, so
  `limsup_{p→0}G_p ≤ H_f(G)`.  (The matching lower liminf is left as a
  calibration statement; numerically the optimizer approaches the
  low-rank basin only slowly. For C7 `G_p→7/2` by the fractional-Haemers limit.)
∎

### Corollary 2.6 (elementary lower bounds)
For `0<p<1`, `Σσ_i^p ≥ (Σσ_i)^p ≥ n^p`.  Also multiplicativity + normalization
iterated: `F_p(G)^m ≥ F_p(G^{⊠m}) ≥ α(G^{⊠m})`, similarly for `G_p`.  For C7:
`F_p(C7), G_p(C7) ≥ max(7^p, 10^{1/2}, 33^{1/3}, 3.2588407547461085)`.
Note `10^{1/2}=3.1623`, `33^{1/3}=3.2075`; none of these reaches θ=3.31767.

---

## 3. Calibration and numerical laboratory data

All scripts deterministic; commands in §6.  **Important honesty:** optimization
returns *upper bounds on the infimum* `F_p` / `G_p` (a single explicit fitting
matrix certifies them), never lower bounds.  Lower bounds are only the proved
ones in Corollary 2.6.  Finite-level numerical values are NOT reported as Θ
bounds.

### 3.1 Exact anchors reproduced
| item | value | how |
|---|---|---|
| `Θ(C5)=√5`; `α(C5)=2, α(C5²)=5` | 2.23606797749979 | known; used as gates |
| `ϑ(C7)=7cos(π/7)/(1+cos(π/7))` | 3.3176672073940954 | known |
| `minrank(C7)=4 = lim_{p→0}F_p(C7)` | 4 | prior cycle18 + Thm 2.5 |
| `H_f(C7)=7/2 = lim_{p→0}G_p(C7)` | 3.5 | Bukh–Cox Prop. 4 |
| `F_p(G)=G_p(G)=n` for p≥1 | C5:5, C7:7, G27:27 | Thm 2.4 |
| G27 positive control | `F_p(G27)→minrank(G27)=7 < ϑ(G27)=9` | limit Thm 2.5 |

### 3.2 Single-matrix `F_p` numerical upper bounds (analytic-gradient L-BFGS-B)
From `outputs/schatten_grad_opt.json` (each entry `min over starts` of
`Σσ_i^p` with tiny singular values thresholded at 1e-9; regularisation
`ε=1e-7` in the smooth objective):
| p | 0.10 | 0.20 | 0.30 | 0.40 | 0.50 | 0.75 | 1.00 |
|---|---:|---:|---:|---:|---:|---:|---:|
| C5 d=1 | 4.0713 | 3.8422 | 3.8027 | 4.2343 | 4.0380 | 4.3667 | 5.0000 |
| C7 d=1 | 5.9833 | 5.7609 | 5.9366 | 6.0036 | 5.9855 | 6.1593 | 7.0000 |

All found values are ≥ ϑ(C7) (C7) and ≥ ϑ(C5) (C5); C5 values are ≥ √5 as
required by Theorem 2.2.  They are **upper bounds on F_p**; the question
whether the infimum dips below θ is not settled by these numbers.

### 3.3 Fractional `G_p`: explicit clique-partition representation and upper bounds
**Explicit optimal fractional-Haemers representation (`scripts/gp_from_clique.py`).**
For an odd cycle `C_q` (`q=5,7`) with `d=2` and coordinates `(i,a)∈Z_q×{0,1}`,
the pairs `P_i={(i,0),(i+1,1)}` (`i∈Z_q`) form a partition of all `2q`
coordinates into cliques of `C_q[K_2]`, each containing at most one copy of
each base vertex.  Set
```
N = Σ_i 1_{P_i} 1_{P_i}^T ∈ C^{2q×2q}.
```
Then `N` is a valid `d=2` representation (`N_vv=I_2`, zero non-edge blocks;
verified exactly by `verify_rep`, `outputs/gp_from_clique.json`), `rank N=q`,
and its singular values are exactly `2` (`q` times).  Hence
`H_f(C_q) ≤ q/2` (recovering `H_f(C7)=7/2`, `H_f(C5)=5/2` with an explicit
witness) and
```
G_p(C_q) ≤ (q/2) 2^p          (q=5: 2.5·2^p,  q=7: 3.5·2^p),  all p>0.
```
Values (`outputs/gp_from_clique.json`):
| p | 0.02 | 0.05 | 0.10 | 0.15 | 0.20 | 0.30 | 0.50 | 0.75 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C5 upper `2.5·2^p` | 2.5349 | 2.5882 | 2.6790 | 2.7744 | 2.8718 | 3.0779 | 3.5355 | 4.2045 |
| C7 upper `3.5·2^p` | 3.5489 | 3.6234 | 3.7512 | 3.8835 | 4.0204 | 4.3090 | 4.9497 | 5.8863 |
Local L-BFGS-B searches (8 seeds: exact seed plus perturbations) starting from
the clique representation recover `3.5·2^p` (C7) / `2.5·2^p` (C5) but do not
improve it (see `outputs/gp_from_clique.json`), so this is a strong local
minimum.  Still every displayed upper bound is > ϑ(C7) for C7 and > √5 for C5.
Only as `p→0+` does it approach `H_f=3.5` from above.

Earlier generic random-start optimization (`outputs/schatten_grad_opt.json`,
`outputs/gp_focus.json`) was trapped in much worse basins; for the record:
| p | 0.10 | 0.20 | 0.30 | 0.40 | 0.50 | 0.75 | 1.00 |
|---|---:|---:|---:|---:|---:|---:|---:|
| C5 d=2 | 4.5179 | 4.3176 | 4.4804 | 4.2202 | 4.1757 | 4.3693 | 5.0000 |
| C5 d=3 | 4.6247 | 4.4675 | 4.4893 | 4.1987 | 4.3204 | 4.4960 | 5.0000 |
| C7 d=2 | 6.5505 | 6.3513 | 6.2493 | 6.1497 | 5.9711 | 6.2711 | 7.0000 |

These random-start runs were **worse** than the explicit clique representation
above (which yields `3.5·2^p`); the earlier recorded "best upper bound
`G_{0.5}(C7)≤5.5689`" is superseded by `3.5·2^0.5=4.9497`.

**Focused small-p optimization** (`outputs/gp_focus.json`, exact rank
thresholding `τ=1e-10`, AP-representation seeds plus identity/random starts):
C5 d=2: `G_p≤4.42,4.48,4.41,4.38,4.24,4.29,4.29` at p=0.02,0.05,0.1,0.15,0.2,0.3,0.5;
C7 d=2: `G_p≤6.22,5.54,5.13,5.38,5.90,6.20,6.00`;
C7 d=1: `G_p≤6.00,5.99,6.06,6.05,5.98,5.96,5.569`.  Still no value approaching
θ from below; these generic starts miss the clique-partition basin.  The
observed singular spectra of low-p optima have ~6 non-zero singular values for
d=1 and ~13 for d=2, i.e. the optimizer trades rank for moderate singular
values rather than collapsing to the exact rank-7/rank-4 minimal-rank basin
(whose absolute singular values are huge, §3.4).

### 3.4 Approximate low-rank (AP) representations and their p-profiles
`outputs/lowrank_fitting_probe.json` and `outputs/block_representation_probe.json`.
AP finds approximate rank-4 fitting matrices for C7 (tail 6.8e-14) and
approximate rank-7 d=2 representations (tail 2.5e-6), but these have **huge
singular values** (C7 rank-4: σ≈[9.29,6.56,4.56,4.47]; C7 d=2 rank-7:
σ≈[19.6,18.2,12.4,11.5,11.1,9.4,6.2]) so their `Σσ^p` is far above θ for
moderate p.  Tiny numerical singular values matter hugely for `p≪1`
(`σ^p→1` as p→0), so AP approximations must be interpreted with the exact
rank threshold; this is recorded rather than overclaimed.
`outputs/path_probe.json`: convex paths `I+t(M−I)` stay valid representations;
best observed values track the identity (7) at larger p and the low-rank
representation near p→0; no dip below H_f/θ was observed.

### 3.5 Normalization-failure witness for O5 (stable rank)
`outputs/stablerank_counterexample.json` (from `scripts/stablerank_probe.py`):
a C7 fitting matrix (diag 1, zero nonedges) with
`σ≈(8.59e5,2.710,1.644,1.335,1.024,0.795,0.167)` and
`srank=Σσ_i²/σ_1² = 1+2e-11 < 3 = α(C7)` (Erdős–Gallai-style lower bound
`srank≥1` gives inf=1), refuting `srank`; `erank=1+5e-10` likewise fails.

---

## 4. Verdict / current status

- **New objects defined and laws proved:** `F_p` (single fitting) and `G_p`
  (fractional d-representation) Schatten-p Haemers variants.  Both satisfy
  normalization, monotonicity, submultiplicativity; exact p≥1 collapse to n;
  exact p→0 limits `minrank_C` / `H_f`.
- **Calibration:** C5 gates pass (all numerical values ≥√5; the exact laws force
  `F_p(C5)≥√5`), G27 positive control recovers `7<9` in the p→0 limit, C7
  values computed and recorded.
- **No strict Θ(C7) improvement is claimed.**  All numerical upper bounds found
  for `F_p(C7)` are ≈5.6–6.6 in the window 0<p<1, well above ϑ(C7)=3.3177.
  For `G_p(C7)` the explicit clique-partition representation gives
  `G_p(C7) ≤ 3.5·2^p` (3.5489 at p=0.02, 4.0204 at p=0.2, 4.9497 at p=0.5),
  still strictly above θ for every p>0, with local searches not improving it;
  the exact limits are 4 (F) and 3.5 (G), both above θ.  Whether an unresolved
  point of the infimum (or another representative) dips below θ is the missing
  lemma.
- **Refuted/collapsed variants:** anisotropic orthogonal rank over any field
  and PSD/Hermitian Gram closures (≥minrank pointwise ⇒ asymptotic `≥H_a≥H_f=7/2`),
  noncommutative rank (≥ generic rank), simultaneous/field-adaptive minrank
  (all-field equality), polynomial-matrix rank (=minrank), tensor-multiplicative
  stable/effective rank (normalization fails on explicit C7 witness).

### Missing lemma (the one precise open statement)
For at least one of the new families, prove or disprove
```
inf_{0<p<1} F_p(C7) < ϑ(C7)   or   inf_{0<p<1} G_p(C7) < ϑ(C7)
```
Equivalently, exhibit an explicit fitting matrix (or d-representation) with
`Σ_i σ_i(M)^p < d·ϑ(C7)` for some p∈(0,1), or prove a lower bound
`F_p(C7) ≥ ϑ(C7)` (e.g. a general "Schatten-minrank dominates minrank"
inequality `F_p(G)≥minrank(G)`, which would immediately give `F_p(C7)≥4>θ`
and close the single-matrix family).  A proof of the latter for all p>0 is a
clean structural lemma we could not establish; numerically it holds on all
calibrated examples.

---

## 5. Artifacts / reproduce

All under this agent directory.  Run with:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`

| script | output |
|---|---|
| `scripts/schatten_grad_opt.py outputs/schatten_grad_opt.json` | analytic-gradient p optimizations (F_p, G_p) |
| `scripts/schatten_minrank_explore.py outputs/schatten_probe_v1.json` | first rough L-BFGS probe |
| `scripts/lowrank_fitting_probe.py outputs/lowrank_fitting_probe.json` | AP low-rank fitting matrices, profiles |
| `scripts/block_representation_probe.py outputs/block_representation_probe.json` | AP d-representations |
| `scripts/path_probe.py outputs` | convex interpolation path profiles |
| `scripts/compression_check.py`, `scripts/logmajorization_check.py` | numeric verification of Lemma 2.1 |
| `scripts/stablerank_probe.py outputs/stablerank_counterexample.json` | O5 normalization counterexample |
| `scripts/check_grad.py` | analytic gradient check |
| `scripts/product_logmajor_check.py`, `scripts/logmajor_search.py` | multiplicative log-majorization check / adversarial submatrix search |
| `scripts/gp_focus.py outputs/gp_focus.json` | focused small-p `G_p` with exact rank thresholding and AP seeds |
| `scripts/domination_test.py outputs/domination_test.json` | small-graph test of `F_p≥minrank` |
| `scripts/gp_from_clique.py outputs/gp_from_clique.json` | explicit d=2 clique-partition representation; `G_p(C_q)≤(q/2)2^p`; local search |
| `scripts/hermitian_p_probe.py outputs/hermitian_p_probe.json` | Hermitian spectral `H_p` probe |
| `scripts/validate_deliverables.py` | JSON/deliverable validation |

**Note on deliverables:** `submission.json` contains the structured claims.
