# CALIBRATION.md — exact values on C5 / G27 / small C7 and falsifiers

All numbers exact integer/rational or exact algebraic unless marked diagnostic.
Scripts: `agents/c7-pod-t/scripts/*`, `agents/c7-t-w*/scripts/*`, outputs in the
corresponding `outputs/`. Pinned interpreter
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`.

## 0. Ground-truth anchors

| quantity | exact value | note |
|---|---|---|
| `alpha(C7)` | 3 | 7 independent triples `{u,u+2,u+4}` (and shifts); 14 pairs, 7 singletons |
| `Theta(C7)` corridor | `3.2588407547461085 <= Theta <= 3.3176672073940954 = theta(C7)` | `theta = 7cos(pi/7)/(1+cos(pi/7))` |
| `H_f^F(C7)` | `7/2 = 3.5` | every field (prior Stage-34 / prior fractional Haemers) |
| `minrank_F(C7)` | 4 | every tested field (prior; `ceil((7/2)^1)=4`) |
| `alpha(C7^2)=10`, `alpha(C7^3)=33` | exact | prior Lean/certified records |
| `Theta(C5)=sqrt(5)` | `2.23606797749979` | exact |
| `H_f(C5)=5/2`, `minrank_F(C5)=3` | | prior |
| `G27` = SRG(27,10,1,5): `alpha=6`, `theta=9`, `minrank=7` | | positive control: `Theta(G27) <= 7 < 9 = theta(G27)` |
| `K2`: `Theta=alpha=1`; `theta=1`; `K2`-bar_m: `alpha=m`, `theta=m` | | sanity |

## 1. Exact check: support sizes and independent sets (`lead_checks.py`)

- Clique-tuple support sizes `|{clique tuples}|` for orders 1..6: `7, 21, 49, 105, 217, 441`
  (`= 7·2^{s-1}`? for `s=3` 49; `s=4` 105; consistent `7 + 7(2^s-2)`).
- Independent sets of `C7` by size: `{1:7, 2:14, 3:7, 4:0}`; `alpha=3`; example `[0,2,4]`.
- `P3`-star-fitting support count on `C7`: 63 = 49 + 14 extras
  `(u,u±1,u∓1)`; `P4`-path: 189; `P5`: 567.

## 2. Exact rank invariants (modular Gaussian elimination over 8 primes + Q)

All ranks were computed over `F_p` for `p=2,3,5,7,11,13,17,101,1000003,1000033`
and agree with the rational rank where stated.

| tensor | support nnz | mode ranks | field notes |
|---|---:|---|---|
| `T_diag` | 7 | (7,7,7) | unit tensor `⟨7⟩`; all spectral points =7 |
| `T_clique` (all-ones 49) | 49 | (7,7,7) | all primes/Q |
| `T_cover` | 25 | (4,4,4) | all primes/Q; every semiring spectral point =4 exactly |
| `T_P3_ones` (all-ones 63) | 63 | (7,7,7) over Q | over `F_3`: (7,6,6) (mode 2,3 rank drop) |
| generic random fitting tensors (clique, d=3, 12 per field) | 49 | (7,7,7) | `F_2,F_3,F_5,F_7`; all random draws full rank |
| generic random fitting tensors (clique, d=4, 4 per field) | 105 | (7,7,7,7) | all cuts rank 7 |
| P4 path all-ones | 189 | 1-3 cuts (7,7,7,7); cuts `{0,2}`, `{0,3}` rank 21 | `verify_core.json` (w1) |
| sparse unsealed P3 support (diag + 20 offdiag, lead `minimal_hitting.py`) | 27 | (7,7,7) | all primes |

- `T_cover` block structure: support is the disjoint union of the cubes
  `{0,1}^3, {2,3}^3, {4,5}^3, {6}^3`; as a tensor
  `T_cover = (e_0+e_1)^{⊗3} + (e_2+e_3)^{⊗3} + (e_4+e_5)^{⊗3} + e_6^{⊗3}` is a
  direct sum of 4 rank-1 tensors and is GL-equivalent to `⟨4⟩` (vectors
  `e_0+e_1, e_2+e_3, e_4+e_5, e_6` are linearly independent with left inverses).
  Hence every semiring spectral point `phi(T_cover) = 4` exactly; the prior w06
  interval `[3.3960454,4]` is pinned to `4`. (w4 independently confirmed
  GL-equivalence; w1 `verify_core.json` `T_cover_equals_less4: true`.)
- D7-translation-invariant P3 tensors: all 256 Boolean circulant coefficient
  patterns give flattening ranks `(7,7,7)` (lead `p3_circulant_scan.json`).


## 2b. Additional exact values from w1 (`agents/c7-t-w1/outputs/`)

- `T_star_677` (deterministic non-clique P3-star tensor with ranks `(6,7,7)`):
  cut value `6.649399761...`; `T_star_allones`: `(7,7,7)`, cut value 7;
  `T_path4_allones`: cut value `8.788466211...`. All `>=4`, consistent.
- Arithmetic cut-integral `I(T;x)=(sqrt(2pi)/2) E_g ∫ log_2 r_T(S_t) dt`:
  monotone & multiplicative; normalisation `I(D_I(q))=Delta(I) log_2 q` verified
  for `q=2,3,5,7` to `1e-11`. **Fails additivity on sums**: points `0,1,2`,
  `X=D_{12}(3)`, `Y=D_{23}(3)` gives `I(X+Y)=4` vs `I(X)+I(Y)=1.585+1.585`
  (this is the paper's noted "cut integral fails the sum rule", yet (M1)–(M3)
  hold and it is a valid capacity functional).
- `I(T;x) >= 2 Delta(x)` bits ⇒ `Phi_cut(T;x) >= 4` for every sound tensor and
  every placement; same floor for directional-chain/cut-diversity averages.
- **Identity-filter entropy functional fails restriction monotonicity**
  (explicit rational counterexample in w1 `candidates.json`: `Y` with Schmidt
  squares `.81,.09,.09`, `X=(diag(1,3,3)⊗id⊗id)Y`, entropy `.865857` vs
  `1.584963` bits). So "obvious" entropy formulas are not spectral points.
- Movement/convexity envelope `U` (two-cluster rank data, SOCP): monotone,
  normalised, upper-bounds every geometric system, `U>=2Delta` ⇒ `>=4`, but is
  **supermultiplicative** (fails M2); values `2^{U/Delta}`: `T_cover 4.956773`,
  `T_clique/T_star_allones 9.458781`, `T_star_677 8.900286` — dead.
- `F_uniform(T_clique) in [6.9999924779,7]` (w3, rational GL transform + exact purity/rational-log bounds; earlier quote 6.999991 was a rounded draft), i.e. essentially 7; `F_theta(T_cover)=4` (entropy-filter lower 3.3960464454; exact).
- Every ordinary spectral point is degeneration-monotone (w1 proof: coefficient
  extraction + subadditivity in tensor powers), so monomial `⟨4⟩<=_deg` seals
  apply to all ordinary spectral points, not just named families.

## 3. Exact obstruction: cut ranks / geometric cut integral ≥ 4

For sound C7-fitting tensors `T` (any order, any field), every nontrivial cut
flattening rank is `>= minrank_F(C7) = 4` (prior Stage-34 `Thm 34-T2.3`; consistent
with our computed ranks: minimum observed 4 at `T_cover`, all others >=6).
Consequences checked on the calibration tensors:
- `T_cover`: cut ranks 4, so `phi_cut = 4`; any convex combination `>=4`.
- `T_P3_ones`: cut ranks 7 (over Q), so `phi_cut=7`.
- `T_diag`: 7.
- `T_clique`: 7 (and `⟨4⟩≤_deg` gives the stronger floor `>=4` for every
  degeneration-monotone spectral point).
The Gaussian cut integral at any placement of the modes is a weighted geometric
mean of these cut ranks, hence `>=4` on every sound tensor (see OBJECT §3.1).
This is the exact falsifier for the arithmetic-paper cut-integral route:
it can never produce `< theta(C7)`.

## 4. Exact obstruction: additive families ≥ 3.5 (Stage-34; verified scope)

Citing prior `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md`
`Thm 34-T2.2` (PROVED, all orders `s>=2`, all graph-universal `⊠`-sound support
families, all fields/blowups): `H_f^{Fbar}(G) <= sr/b <= sr~/b <= rho^theta/b` and
`H_f^C(G) <= F_theta(T)/b` for all `theta`. On `C7` this is `>=3.5` for every
named additive functional. Our own computations are consistent: `T_clique`,
`T_cover`, `T_P3_ones` all have `F_theta`/slice/support values `>=3.5`; the
identity-basis reduced-density entropy lower bound for `T_clique` is 4.87..., for
`T_cover` exact 4 (GL-equivalence), etc.

## 5. Exact new obstruction: generic P3 tensors sealed at ≥4 by monomial degeneration

**w4 certificate (verified by lead):** `P3`-fitting 3-tensors on `C7`, weights
`alpha=(0,-2,-4,-6,2,10,10)` on mode 1 and `beta=gamma=(0,1,2,3,4,4,5)` with the
indexing `(6,0,1,2,3,4,5)` on modes 2,3 (i.e. `beta_6=0, beta_0=1, beta_1=2,
beta_2=3, beta_3=4, beta_4=4, beta_5=5`); over all 63 `P3` support triples the
exponent is `>=0`, with unique minimisers
`D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}` (all four are clique triples). Hence any
P3-fitting `T` with `T(0,6,6) T(1,0,0) T(2,1,1) T(3,2,2) != 0` has
`⟨4⟩ <=_deg T` (exponents `>=1` off D), so every degeneration-monotone spectral
point gives `H(T) >= 4`.
- w4 exact enumeration of all feasible monomial 4-matchings `D` for the `P3`
  support: **8470** (`agents/c7-t-w4/outputs/p3_degeneration_matchings.json`;
  histogram of number of true diagonal triples in D: `{0:5278, 1:2800, 2:378, 3:14}`).
- A support `O` of off-diagonal triples admits a coordinate-weight monomial
  `⟨4⟩` degeneration iff `E_D := D\diag ⊆ O` for some `D`.
- Exact minimum hitting set of the 7952 distinct hyperedges `E_D` over the 56
  off-diagonal `P3` triples: **36** (w4 HiGHS ILP; lead independently reproduced 36
  via `scipy.optimize.milp` in `minimal_hitting.py`). Therefore:
  - **every P3-fitting `T` with `<=35` zero off-diagonal entries (`>=21` nonzero
    off-diagonal triples) satisfies `⟨4⟩ <=_deg T`, so every
    degeneration-monotone spectral point gives `H(T) >= 4 > theta`;**
  - in particular all-ones `T_P3_ones` and every fully-supported P3 tensor are
    sealed at `>=4`;
  - escape requires `>=36` zero off-diagonal triples (`<=20` nonzero off-diagonal).
- No universal certificate exists using only the 7 true diagonal triples: lead
  exhaustive search over all `7^4=2401` vertex 4-tuples (`A=B=C`, diagonal tuples
  genuine) found the exponent LP infeasible for every one
  (`find_degen2.py`, output `found 0, LPfeas 0, infeas 2401`). Equivalently, every
  `D` in w4's list uses at most 3 true diagonal triples.
- A minimal escape support (lead): take the 20 nonzero off-diagonal triples
  `O = [(0,0,1),(0,0,6),(0,1,0),(0,1,6),(0,6,0),(0,6,1),(2,1,2),(2,1,3),(2,2,3),
  (2,3,2),(3,3,2),(3,4,2),(3,4,3),(4,4,5),(5,4,5),(5,4,6),(5,5,4),(5,5,6),(5,6,4),
  (5,6,5)]` plus the 7 true diagonal triples. This support contains no feasible
  matching `E_D`; its all-ones tensor has flattening ranks `(7,7,7)` over all
  tested fields. (Different minimum hitting sets give symmetric variants; the
  ILP solution is not unique.)
- **Falsifier recorded:** the prior Stage-30 clique certificate itself fails for
  general P3 tensors at exactly ONE selected triple: `(i,j,l)=(3,3,2)` →
  tuple `(4,5,3)`, exponent `-1`, which is P3-allowed (`4~5`, `4~3`) and
  non-clique. It is the D7-orbit representative of the 14 extra triples.


## 5b. w4 exact sparse P3 tensor and P4 generic seal (`agents/c7-t-w4/outputs/`)

- **New exact sparse P3 tensor with `Q(T)=Q~(T)=4` exactly**
  (`outputs/tensor_p3_rank4_Q4.json`): `T = sum_a e_a(x) e_a(x) f_a` with a
  rank-4 rational cyclic-tridiagonal `F`; exact flattening ranks `(7,7,4)`,
  tensor rank 7, explicit restriction maps give `⟨4⟩ <= T`, and the mode-3
  flattening rank 4 bounds `Q~(T) <= 4`, while `Q(T) >= 4`; hence
  `Q(T)=Q~(T)=4` exactly. Its support avoids all 8470 monomial matchings `E_D`:
  **escaping the monomial-degeneration seal does NOT imply `Q~<4`**. This is a
  strong soundness check on the escape locus (Q~ can still be 4).
- **P4-path generic seal:** explicit integer weights
  `w0=(1,1,0,4,4,3,2)`, `w1=(-1,0,4,4,0,-4,-2)`, `w2=(2,2,0,-6,0,0,4)`,
  `w3=(-1,0,4,4,3,3,2)` with unique minimisers
  `D={(6,5,5,6),(0,6,0,0),(5,4,3,4),(2,1,2,1)}` among the 189 P4 support
  quadruples: generic P4-fitting tensors are also sealed at `>=4`.
- Family scans: 1715 P3-circulant grid members and 7000 random P3 tensors all
  have exact ranks 7; order-4 edge-rank1 `a=1,b=-1` has rank `(6,6,6,6)` on
  single modes and 7 on 2|2 cuts. No tensor with any evaluated invariant below
  theta; best certified bound 4.


## 5c. w5 independent audit results (`agents/c7-t-w5/`)

- **Fact A proof** (no additivity on direct sums needed): `Λ_S^{⊗s}(T^{⊗n}) =
  Σ_{x∈S}(∏_i T(x_i,...,x_i))e_x^{⊗s} = D(c)` nonzero diagonal, `⟨|S|⟩ <= D(c) <=
  T^{⊗n}`, so `|S| <= H(T)^n`; exact `Λ_S` identity verified for `s=3,n=1` and
  `n=2` (10-set in `C7^2`), and for random `K3`/`P3` tensors over `F_2,F_3,F_5`
  (12/12). Submultiplicativity suffices; normalization `H(⟨m⟩)>=m` is essential.
- **Fact B proof** independent: every nontrivial cut rank of a sound tensor is
  `>= minrank_F(C7)=4`, in fact `>= H_f^F(C7)=7/2` via the diagonal-slice Haemers
  fitting matrix `D(u,v)=T(u on S-, v on S+)`. Hence every monotone function of the
  cut-rank multiset normalised on unit tensors is `>=4`; cut ranks of `T^{⊗n}` are
  `>=(7/2)^n`, so limits of convex/geometric combinations are `>=3.5`; normalized
  Gaussian cut integral is a weighted geometric mean with weights summing to
  `W(P)`; at `W(P)=1` or after dividing by `W(P)` gives `>=4`. No normalization
  loophole.
- **T_cover:** exact invertible local map `A` with `(A⊗A⊗A)T_cover = den^3 ⟨4⟩`
  over Q (verified mod 1000003); all spectral points =4; entropy-filter value
  `3.39604645` is non-tight. Independent entropy audit reproduces w06
  `F_id(T_clique)=4.87122263`, `F_id(T_E12+)=3.43926539` (numerical).
- **w4 certificate verification:** alpha by vertex `(0,-2,-4,-6,2,10,10)`,
  beta=gamma by vertex `(1,2,3,4,4,5,0)`; all 63 P3 exponents `>=0` with zero set
  exactly `D*={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}`. (w2's `final_w2.json` check used
  a shifted beta indexing `(0,1,2,3,4,4,5)` and reports min -2 / 3 minimizers; that
  is an indexing artifact, not a counterexample — with the vertex indexing the
  certificate is exact.)
- **No universal true-diagonal monomial degeneration (analytic proof, w5):**
  repeats `m>=2` give exponent sum 0 over the `m^3` triples of that value class vs
  `m` diagonal zeros + `(m^3-m)` constraints `>=1` (contradiction); distinct four
  vertices always contain an edge `u_i~u_j`, and constraints on `(u_i,u_j,u_j)`
  and `(u_j,u_i,u_i)` give `α_i-α_j>=1` and `α_j-α_i>=1` (sum 0 impossible).
  Counts: 2401 = 1561 repeats + 840 distinct; 840/840 distinct contain an edge;
  0 independent 4-sets.
- **Symmetric D7-circulant escape supports:** exactly 9 of 256 are
  coordinate-weight-degeneration-free: `O=∅`; four size-7 supports
  `{(1,0)},{(0,1)},{(0,-1)},{(-1,0)}`; four size-14 supports
  `{(0,1),(1,0)}`, `{(0,-1),(0,1)}`, `{(-1,0),(1,0)}`, `{(-1,0),(0,-1)}`.
  All have flattening ranks `(7,7,7)` over Q/F_p; size-7 ones satisfy
  `⟨7⟩ <= T` exactly for char !=2 (solve `(I+S)c=e_k`, `det(I+S)=2`) so `Q=7`;
  size-14 subrank not yet computed (limited hill-climb inconclusive).
- **Calibration:** `α(C7^2)=10` (HiGHS MILP optimal + explicit 10-pt witness);
  `C5` clique tensor (35 triples) ranks 5, random fitting min ranks 5; `K2` rank 1;
  `G27` SRG verified `rank_Q(I-A)=7<9`; `T_P3_ones` ranks 7 over Q, 6 mod 3 in
  modes `1|02,2|01` (genuine char-3 drop, still `>=4`).
- **Stage-34 audit:** step-by-step proof of `Thm 34-T2.2` audited, no gap; gives
  `sr>=3.5`, `sr~>=3.5`, `rho^theta>=3.5`, `F_theta>=3.5` (C) on every sound tensor,
  all orders/fields/blowups.
- **Open item:** no non-monomial `⟨4⟩` degeneration or `Q~>=4` proof for the sparse
  P3 escape supports; the only remaining escape route.


## 5d. w2 exact classification / rank data (`agents/c7-t-w2/outputs/final_w2.json`)

- Rank/entropy table over Q and `F_2,F_3,F_5,F_7,F_{11},F_{13}`: `T_clique`,
  `T_edge_sum`, `T_diag` → `(7,7,7)`; `T_cover` → `(4,4,4)`; overlapping 4-clique
  cover → `(4,4,4)` over Q/odd primes; entropies `T_cover 1.763856`,
  `T_clique/T_edge_sum 2.284284`, `T_diag 2.807355`, `T_P3_allones
  (2.505831,1.999371,1.999371)` (mod-3 rank drop).
- Tensor-rank bounds `d=3`: `T_cover` rank 4 exact, slice=partition rank 4 exact;
  `T_edge_sum` rank 7 exact; `T_diag` 7 exact; `T_clique` in `[11,14]` (Koszul ranks
  7,48,140,202,140,48 over F2/F3 lower bound 11; 14-term decomposition).
- `d=4`: `T_clique` 1|3 cuts `(7,7,7,7)`, 2|2 `(14,14,14)`; `T_cover` all 7 cuts 4;
  `T_diag` 1|3 `(7,7,7,7)`, 2|2 `(7,7,7)`; P4 all-ones 1|3 `(7,7,7,7)`, 2|2
  `(7,21,21)`; P4 clique 1|3 7s, 2|2 14s; thin cover all cuts 4; all three w4 P4
  monomial certificates verified.
- Exhaustive symmetric clique `d=3` over `F_2`: rank histogram
  `{4:7, 5:126, 6:1547, 7:14704}`; the 7 rank-4 tensors are exactly the 7 disjoint
  clique covers. No P3 rank `<=5` found in rotation/dihedral/random scans.
- Escape hypergraph check: 7952 unique edges, 14 forced zeros, lead `Z` size 36 hits
  all, `O` size 20; max escape all-ones tensor cut ranks `(7,7,7)` over all fields,
  240 random nonzero-coefficient `F_p` samples all `(7,7,7)`; 391 random maximal
  escape specimens all size 20.
- Plain `Q(T)` numerical LS `<4>`-restriction residuals `~1e-12` for named P3
  tensors and `3.5e-15` for the max escape all-ones tensor ⇒ strongly indicates
  plain `Q(T)>=4` (not exact certificate). No `Q(T)=3` found. (lead's separate LS
  on the diag+20-offdiag tensor: residual `3.55e-15`.)
- **Errata / indexing note:** w2's `final_w2.json` reports w4's weight tuple with
  `beta=gamma=(0,1,2,3,4,4,5)` gives min -2 / 3 minimizers; that used the earlier
  relayed order. With w4's final vertex-indexed tuple
  `alpha=(0,-2,-4,-6,2,10,10)`, `beta=gamma=(1,2,3,4,4,5,0)`, all 63 exponents are
  `>=0` and the zero set is exactly `D*={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}`
  (lead/w5 verified). Not a mathematical discrepancy.


## 5e. w3 audit details (`agents/c7-t-w3/`)

- Fixed-basis support entropy `rho^theta(supp(T))` is NOT a spectral point:
  on `T_cover` it gives `7` (certified uniform-distribution lower bound
  `6.6063627535`), while every spectral point gives exactly `4`. The correct
  GL-invariant object is `zeta^theta(T)=inf_{A in GL} rho^theta(supp(A·T))=F_theta(T)`.
- **Analytic rank fails (M3):** `bias_F2(<m>)=(3/4)^m`, so `ar(<m>)=m log_2(4/3) != m`;
  rescaled analytic rank fails M2 (prior exact `F_7, r=8` witness;
  `ar~_7(T_8)^2=8.6030 < 11.2099 <= ar~_7(T_8^{⊗2})`).
- **Renyi-alpha quantum functionals fail multiplicativity** (`H_alpha` not additive
  on Minkowski sums).
- Non-additive candidates: restriction-envelope `inf_{S>=T} F_theta(S) = F_theta(T)`
  hence `>=3.5`; `sup_{S<=T} F_theta(S)` is supermultiplicative (not capacity-valid);
  any monotone sublinear functional of the moment polytope is a sup of `F_theta`,
  hence `>=3.5`.
- Exact ranks captured: `T_clique [7,7,7]`, `T_cover [4,4,4]`, `T_P3_all_ones
  [7,7,7]`, `T_P3_extra_only [7,7,7]`, w4 `T_w4_P3_rank4_Q4 [7,7,4]`, lead
  minimal-O support `[7,7,7]`.
- Limitations recorded by w3: full `run_w3_all.py` sweep unfinished; C5 purity
  helper dimension bug; no `Q~` upper bound below 3.5; G27 exact ranks not captured.

## 6. Exact subrank/restriction probes (numerical diagnostics; not certificates)

- `probe_subrank.py` (real least squares, `D_4` restriction of fitting tensors):
  `T_cover` residual `5.3e-15` (exact solution exists since GL-equiv `⟨4⟩`); random
  clique-fitting dense tensors residual `~1e-9..7e-8` (inconclusive, suggests
  solutions exist over R, i.e. `Q(T)>=4` generically). Not used as a claim.
- `probe_subrank_sparse.py`: support-size scan; diagnostics only.
- No candidate with certified `Q(T)=3` was found.

## 7. Calibration quartet check

- **C5:** `Theta(C5)=sqrt(5)`. All H's above satisfy (M1)–(M3); on `C5` the same
  floors hold (`minrank_F(C5)=3`, `H_f(C5)=5/2`): cut ranks/flattening `>=3`,
  additive quantum/slice/support `>=2.5>sqrt(5)=2.236`; `T_cover(C5)=⟨3⟩` gives
  `3 > sqrt(5)` (consistent, no over-kill); `T_clique(C5)` all-ones is sealed
  `⟨3⟩<=_deg` (prior S30-3C.1) giving `>=3>sqrt(5)`. No mechanism returns
  `< sqrt(5)`; no over-kill observed.
- **G27 positive control:** `SRG(27,10,1,5)`, `alpha=6`, `theta=9`, fitting-matrix
  minrank `7` over `C` (and tested fields), so rank-type H gives `7<9=theta`,
  consistent with `Theta(G27)<=7`. `H_f(G27)=27/7≈3.857`; Stage-34's `s`-tensor
  seals are `>=27/7`. No violation.
- **K2 / edgeless:** `K2`: `alpha=Theta=theta=1`; fitting tensor `⟨1⟩` gives
  `H=1`. Edgeless `K1`: `H=1`. Consistent.
- **Small C7:** `alpha=3`; all H's on named tensors give values in `{4,7,>=3.5}`,
  never `< theta`; cut-integral/geometric gives `>=4`; generic P3 sealed `>=4`;
  sparse escape locus has no certified H below theta.
- **Falsifier for any claim `<theta`:** would have to be a monotone multiplicative
  `H` with `H(⟨m⟩)>=m` evaluated on a sound tensor and certified `< 3.3177`; by
  the above it must be a non-additive (sub-slice-rank) point, cannot be any cut
  rank/geometric cut integral (>=4), cannot be any Stage-34 sealed additive
  family (>=3.5), and can only live on a sparse (>=36 zero off-diagonal)
  P3-fitting tensor or a pattern with analogous escape.
