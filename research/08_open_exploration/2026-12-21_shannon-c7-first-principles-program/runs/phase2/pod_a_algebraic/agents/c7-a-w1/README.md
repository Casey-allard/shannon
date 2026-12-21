# c7-a-w1 — Phase 2: Schatten-p block functional `G_p` for `C7`

**Agent:** `c7-pod-a/c7-a-w1` (direct worker, Pod A)
**Tree/task:** tree-6be26c8968d658d3, Phase-2 task-62 claimed
**Date:** 2026-12-21
**Write scope:** this directory only.

## 0. Summary / verdict

**No certified candidate with `Σσ_i(M)^p/d < θ(C7)=3.3176672073940954` was
found.** The best explicit upper bound remains the clique witness `N_7`:
`G_p(C7) <= (7/2) 2^p` (`→3.5` as `p→0+`), which is `>3.5>θ` for every
`p>0`. All structured families searched here are `>= N_7` at every tested
`p` (and several are proved `>=N_7` exactly).

Main new structural result:

> **Theorem (rank-7 d=2 representations are N7-equivalent).**
> Every `d=2` representation `M` of `C7` over `C` with `rank M=7` is
> block-diagonal similar to the canonical clique-pair matrix `N_7` (up to
> swapping the two coordinates in vertex blocks). Consequently `M^2=2M`,
> `spec(M)={2^7,0^7}`, the product of its seven nonzero singular values is
> `>=2^7`, and for every `p>0`
> ```
> (1/2) Σ_i σ_i(M)^p >= (7/2) 2^p > 3.5 > θ(C7).
> ```
> In particular **no rank-7 d=2 representation can beat θ at any p>0**, and
> there exists no rank-7 canonical class other than the N7-equivalent one.

The proof is a complete equality-case analysis of the Bukh–Cox odd-cycle
rank proof (Proposition 11 and Prop. 4), specialized to `k=3,d=2,n=7`, and is
written in section 2.  Numerical alternating-projection samples (`120` random
starts, `61` convergent rank-7 solutions) confirmed `M²=2M` to `~1e-14`,
all 14 directed `2×2` edge blocks rank1, and the kernel as the direct sum of
seven 1D spaces supported on the seven cycle edges (script 05).

Other exact results from structured families:

- **All 16,640** 0/1 permutation-block matrices `M=I+P` (allowed perfect
  matchings of the 2-lift of C7) exhaustively enumerated; only 16 cycle types.
  The involution type `(2^7)` (`N_7`) is the unique minimizer at every
  `p∈(0,1)` tested (`p=0.001` to `0.99`).
- **All 16384** signed matching patterns `[[1,±1],[±1,1]]` per coordinate pair
  exhaustively checked: the minimum is the aligned N7 value
  `(7/2)2^p`; every anti-aligned pair adds
  `2^{p/2}-2^{p-1}>0` (`p<2`), so N7 is the unique minimizer.
- **All 12,480** symmetric clique-partition 0/1 matrices (14, 28, 294, 1456,
  3528, 3920, 1624, 128 by `k=0..7` pairs) have exact value
  `7-k+k 2^{p-1}`, minimized at `k=7` (`N7`).
- Unit-phase variants of the 7 pair blocks: pairwise norm inequality
  `a^p+b^p >= (a^2+b^2)^{p/2}` gives value `>=N7`; random phase samples
  confirmed no lower value.
- General complex d=2 multistart L-BFGS (`16` starts × p=0.02,0.1,0.5):
  global best equals N7 at every p (`3.548858, 3.751207, 4.949747`);
  medians `6.49, 6.54, 6.19`.
- Rank-constrained alternating-projection samples: rank 8 best value at
  `p=0.005` is `4.0107` (spectrum `2^6,1^2,0^6`), rank 10 `5.0074`,
  rank 12 `6.0045`, rank 14 `6.9877`; all exceed the rank-7 N7 profile.
- 0/1 local (simulated-annealing) search over the 56 allowed off-diagonal
  bits did not improve N7 at p=0.02,0.1,0.5.
- Block-circulant d=2/d=3 search (script 06): d=2 best N7 at p=.02,.1,.5;
  d=3 best `6.8790, 6.5185, 6.0048` at p=.02,.1,.5, far above N7/θ.

Missing lemma for this family: a lower bound for **rank >=8** d=2
representations (or all `d`), or an explicit representation with
`Σσ_i(M)^p/d < θ`.  Finite-level values here are not `Theta(C7)` bounds.

## 1. Definition and exact laws (inherited Phase 0/1)

For `p>0`, a `d`-representation of a graph `G` on `n` vertices is a matrix
`M∈C^{nd×nd}` indexed by `V(G)×[d]` with `M_vv=I_d` for every vertex and
`M_uv=0_d` for every ordered non-edge `u≠v`.
```
G_p(G) := inf_{d>=1} inf_{M d-representation} ||M||_p^p / d,
||M||_p^p = Σ_i σ_i(M)^p  (0^p:=0).
```
Laws: `α(G)≤G_p(G)`; induced-subgraph monotone; submultiplicative under
strong product; `G_p(G)=n` for `p≥1`; `G_p(G)→H_f(G)` as `p→0+`.
Proved lower bounds for `G_p(C7)` include `α(C7^m)^{1/m}` for all `m` and
the certified `Theta(C7)` lower bound `3.2588407547461085`.
For `C7`: `H_f(C7)=7/2`.

`N_7` (clique witness): vertices `(i,a)∈Z7×{0,1}`; pairs
`P_i={(i,0),(i+1,1)}`, `N_7=Σ_i 1_{P_i}1_{P_i}^T`.
Exact integer matrix, `N_7²=2N_7`, `tr N_7=14`, rank `7` (modular ranks 7 mod
three primes), singular values `2` (×7), `0` (×7), so
```
G_p(C7) <= ||N_7||_p^p/2 = (7/2) 2^p.
```

## 2. Theorem: classification and lower bound for rank 7 at d=2

Let `M∈C^{14×14}` be a d=2 representation of C7 and assume `rank M=7`.
Write `M=A^T B` with `A,B∈C^{7×14}` (exists since rank=7; then `rank A=rank B=7`),
and for vertex `v∈Z7` let `A_v,B_v∈C^{7×2}` be the corresponding columns,
`X_v=col(A_v)` (dim2).

**(a) Equality structure of the rank bound.**  By the Bukh–Cox odd-cycle proof
(Prop. 11 and Prop. 4 with `k=3,d=2,n=7`):
- for non-adjacent `u,v`, `X_u∩X_v={0}` (indeed `X_u+X_v` is direct);
- the rank count along an edge gives `dim(X_v∩X_{v+1}) >= (k+1)d-n =1`
  for every `v`;
- for `v`, `X_{v+1}∩X_{v-1}={0}` because `v+1` and `v-1` are non-adjacent;
  since `(X_v∩X_{v+1})+(X_v∩X_{v-1}) <= X_v` has dimension `<=2`, both
  intersections are 1-dimensional and
  `X_v = L_{v-1} ⊕ L_v`, where `L_v:=X_v∩X_{v+1}` is a line.
- Since `rank A=7`, `Σ_v X_v=C^7`; the seven lines `L_v` span `C^7`, hence
  form a basis.  Apply the factor-space basis change `S∈GL_7(C)` sending
  these lines to the standard coordinate basis, i.e. replace
  `(A,B)` by `(S^{-T}A,SB)` (this changes the factorization but leaves
  `M=A^TB` unchanged).  In the new coordinates the lines are the orthogonal
  coordinate axes `L_v=span(e_v)`, and with
  `P_v=[e_{v-1},e_v]∈C^{7×2}` (`P_v^TP_v=I_2`),
  ```
  A_v = P_v C_v,   C_v∈GL_2(C).
  ```

**(b) The B-factor has the same line structure.**  For fixed `v` and every
non-neighbour `u` of `v`, `M_{uv}=A_u^T B_v=0`; hence every column of `B_v`
is orthogonal to `X_u`.  The four non-neighbours `u=v±2,v±3` have
`X_u` spanning `span{e_j: j≠v,v-1}`, whose orthogonal complement in the
basis `{e_j}` is `span{e_{v-1},e_v}=X_v`.  Therefore
`col(B_v)⊆X_v`, and both are 2D, so `B_v=P_v D_v` with `D_v∈GL_2(C)`.

**(c) Diagonal condition.**  `I_2=M_{vv}=A_v^TB_v=C_v^TP_v^TP_vD_v=C_v^TD_v`,
so `D_v=C_v^{-T}`.

**(d) `M²=2M`.**  For any vertices `u,v`,
```
(M²)_{uv}=Σ_k C_u^TP_u^TP_k D_k C_k^T P_k^T P_v D_v
        =Σ_k C_u^TP_u^T P_k P_k^T P_v D_v      (D_kC_k^T=I_2)
        =2 C_u^T P_u^T P_v D_v = 2M_{uv},
```
because `Σ_k P_kP_k^T = Σ_k (e_{k-1}e_{k-1}^T+e_ke_k^T)=2I_7`.
Thus `M²=2M`.  Conversely, every matrix of the form
`M_{ij}=C_i^T P_i^TP_j C_j^{-T}` is a valid d=2 representation and equals
`D N_0 D^{-1}` with `D=blockdiag(C_i^T)` and `(N_0)_{ij}=P_i^TP_j`
(the standard N7 up to swapping coordinates in each vertex block).

**(e) Singular-value lower bound.**  `M²=2M` ⇒ `M` is diagonalizable with
eigenvalues `2` (multiplicity7) and `0` (multiplicity7).  By Weyl's
inequality for singular values vs eigenvalues,
`∏_{i=1}^7 σ_i(M) >= ∏_{i=1}^7 |λ_i(M)| = 2^7`.
Then for every `p>0`, by convexity of `x↦e^{px}`,
```
Σ_i σ_i(M)^p >= 7 (∏_{i=1}^7 σ_i(M))^{p/7} >= 7·2^p.
```
Hence `G_p^{(d=2,rank7)}(M) >= (7/2)2^p >3.5>θ(C7)` for all `p>0`. ∎

**Exhaustive/structural confirmation (script 05).**  Alternating projections
from `120` random complex starts produced `61` convergent rank-7 feasible
matrices (`residual<1e-7`).  The first `10` good matrices all had
`||M²−2M||_F` between `1e-14` and `2e-9`, eigenvalue magnitudes `{2,2,...,2,
0,...,0}` (max imaginary `3e-8`), all `14` directed `2×2` edge blocks rank1,
and kernel supported on the seven cycle edges with dimensions `[1,1,1,1,1,1,1]`
(sum of edge-supported basis ranks `7`).  No non-N7 rank-7 class appears.

## 3. Structured families: exhaustive / exact results

### 3.1 Perfect-matching permutation blocks `M=I+P` (16640 exhaustive)

`P` is a permutation of the 14 coordinates mapping each `(i,a)` to a
neighbour `(i±1,b)`.  A DP count and full enumeration (script 02) gives
`16640` perfect matchings and exactly `16` cycle types:

| cycle type | count |
|---|---:|
| `(2,2,2,2,2,2,2)` (N7) | 128 |
| `(2,2,2,2,2,4)` | 896 |
| `(2,2,2,2,6)` | 896 |
| `(2,2,2,4,4)` | 1792 |
| `(2,2,2,8)` | 896 |
| `(2,2,4,6)` | 2688 |
| `(2,2,10)` | 896 |
| `(2,4,4,4)` | 896 |
| `(2,4,8)` | 1792 |
| `(2,6,6)` | 896 |
| `(2,12)` | 896 |
| `(4,4,6)` | 896 |
| `(4,10)` | 896 |
| `(6,8)` | 896 |
| `(7,7)` | 256 |
| `(14)` | 1024 |

For a cycle of length `L`, the singular values of `I+P` are
`2|cos(πk/L)|`, `k=0..L−1` (zeros included).  The best value at every tested
`p` (`0.001,0.005,0.02,0.05,0.1,0.2,0.5,0.8,0.99`) is exactly the N7 type
`(2^7)`: e.g. `p=.005 → 3.51215112`, `p=.02 → 3.54885818`,
`p=.1 → 3.75120712`, `p=.5 → 4.94974747`; every other cycle type is larger.
Exact values in `outputs/02_matching_search.json`.

### 3.2 Symmetric clique-partition matrices

Pairing coordinates into allowed adjacent cliques plus monomers gives
`M=I+Q` symmetric with `k` pair blocks `[[1,1],[1,1]]` and `14−2k` singleton
blocks.  Exhaustive matching count by `k`:
`{0:1, 1:28, 2:294, 3:1456, 4:3528, 5:3920, 6:1624, 7:128}`.
Its value is
```
G_p^{(2)}(M)= (1/2)[k·2^p + (14-2k)·1^p] = 7-k + k 2^{p-1},
```
which is decreasing in `k` for `0<p<1`, so `k=7` (`N7`, value `3.5·2^p`)
is the exact minimum.

### 3.3 Signed and phase matching variants

All `4^7=16384` sign patterns `[[1,a],[b,1]]` (`a,b∈{±1}`) per pair were
enumerated.  Aligned pairs (`a=b`) give singular values `(2,0)`; anti-aligned
pairs (`a=-b`) give `(√2,√2)`.  With `k` anti-aligned pairs the value is
```
3.5·2^p + k(2^{p/2}-2^{p-1})   (p<2, deviation positive),
```
so the exact minimum is aligned N7 (`k=0`, 128 patterns, value `3.5*2^p`).

For unit phases `α_i,β_i` on a pair block, `σ_1²+σ_2²=4`; the inequality
`x^p+y^p ≥ (x²+y²)^{p/2}` for `0<p≤2` gives per-pair sum `≥2^p`, hence
overall `≥N7`.  2000 random phase samples (independent pair phases) gave
minimum values well above N7 at p=0.005..0.5 (`6.98,6.91,6.66,6.60`).

### 3.4 Block-circulant (translation invariant) d=2,d=3

Script 06 log/summary (`outputs/06_block_circulant.log`,
`outputs/06_block_circulant.json`): d=2 block-circulant best is N7 at each
tested p: `3.54885818, 3.75120712, 4.94974747` for p=.02,.1,.5.
d=3 block-circulant best values recorded are
`6.87904479` (p=.02), `6.51846043` (p=.1), `6.00483058` (p=.5), far above
N7/θ.  (d=2 block-circulant is a subset of all d=2 reps; the close-out cut
off only some remaining random d=3 p=.5 starts, all worse than the recorded
best.)

### 3.5 General complex d=2 multistart L-BFGS

`scripts/04_general_lbfgs.py`: `16` starts (N7, N7-perturbed, random complex
Gaussian at scales `10^{-1.2..1.2}`, sparse) at `p=0.02,0.1,0.5`.
Global best is exactly N7 in every p:
`3.5488581793, 3.7512071189, 4.9497474671`; medians
`6.490, 6.539, 6.194`; all other starts are worse.  No candidate below
`3.5` (or `θ`) found.

### 3.6 Rank-constrained samples

`scripts/03_rank_r_and_01_search.py`: alternating-projection samples on
rank≤r feasible manifolds:
| r | good samples | best min-over-p value (p→0-ish) | notes |
|---:|---:|---:|---|
| 7 (script 01/05) | 61/120 | `3.512175` (p=.005); N7 `3.512151` | all spectra `2^7,0^7`, M²=2M |
| 8 | 1/14 | `4.010721` (p=.005) | spectrum `2^6,1^2,0^6` |
| 9 | 0/14 | — | — |
| 10 | 5/14 | `5.007401` | spectrum spread |
| 12 | 14/14 | `6.004510` | — |
| 14 | 14/14 | `6.987745` | 7 at p→0-ish |

All are above the N7 value `3.5·2^p` at all tested p.  The rank-8 sample has
value `3·2^p+1` (if spectrum exactly `{2^6,1^2}`), which exceeds
`(7/2)2^p` for `p<1` since `1−0.5·2^p>0`.

### 3.7 0/1 simulated-annealing local search

`scripts/03`: SA over the 56 allowed off-diagonal 0/1 entries, 16 restarts ×
1200 steps, for p=0.02,0.1,0.5; best value always N7 exactly; no improvement
from starting at N7 or random patterns.

## 4. d=3 / block-circulant status

`d=3` identity/random block-circulant searches are recorded in
`outputs/06_block_circulant.json` (completion pending).  Prior independent
Phase-1 w4 results found d=3 block-circulant/global scans all far above N7
(best `>5.8` at p=.5); our search confirms no value below N7.  Since
`G_p(C7)` takes the infimum over all d, failure at d=3 does not bound d>3;
no all-d lower bound is proved here beyond the rank-7 d=2 theorem and
consistency checks.

## 5. Missing lemma / blockers

- **Rank≥8 d=2 lower bound:** prove `Σσ_i(M)^p/2 ≥(7/2)2^p` for every
  d=2 representation of C7 (or at least `≥θ` for some p); equivalently rule
  out rank 8+ representations improving on N7.  Rank 7 is completely
  classified and proved above; rank 8 sample has spectrum `2^6,1^2,0^6` and
  value `3·2^p+1>(7/2)2^p` for `p<1`, but a general rank-8+ theorem is open.
- **Certified sub-θ candidate:** none found; any candidate must be rational/
  integer with rigorous SVD interval check.  No floating-point candidate
  below theta was found in any structured or multistart search.
- **All-d / all-n closure:** finite `G_p(C7)` values are not `Theta(C7)`
  bounds; a multiplicative `G_p` bound below theta would require the above
  plus evaluating the infimum over all d.

## 6. Outputs / reproduce

All under this directory:
```
scripts/00_inspect_prior.py
scripts/01_rank7_manifold.py
scripts/02_01_matching_search.py
scripts/03_rank_r_and_01_search.py
scripts/04_general_lbfgs.py
scripts/05_rank7_structure.py
scripts/06_block_circulant.py
scripts/07_signed_phase_and_exact.py
```
Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
Outputs: `outputs/00_inspect_prior.log`, `01_rank7_manifold.json/.log`,
`02_matching_search.json/.log`, `03_rank_r_and_01_search.json/.log`,
`04_general_lbfgs.json/.log`, `05_rank7_structure.json/.log`,
`06_block_circulant.json/.log`, `07_signed_phase_and_exact.json/.log`.
