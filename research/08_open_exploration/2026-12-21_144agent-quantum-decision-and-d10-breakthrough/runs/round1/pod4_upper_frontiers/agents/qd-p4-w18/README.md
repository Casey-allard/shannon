# qd-p4-w18 — Tensor flattening / Koszul–Young / Strassen asymptotic-rank screen for explicit C7 and C7^⊠3 tensors

**Agent:** `qd-p4-w18` (Pod 4, upper frontiers)
**Verdict:** **KILL** — no sub-θ spectral point and no finite-d ceiling below θ(C7)^3 were produced.
All exact basis flattening ranks of the explicit 343-vertex tensors are **342–343** (rate
`r^{1/3} ≈ 6.98–7.0`), far above `θ(C7)^3 = 36.517283269` and above the certified lower
`Θ(C7)^3 ≥ 34.609029157`. The 7×7×7 (Z7^3) three-copy/Boolean family has rank ≤ 7, and
its Koszul (Young) flattening border-rank lower bounds never exceed 7. No closed assumption
was broken: the only natural relaxation (non-clique / independent-tuple-zero support) is
still locked by the diagonal-slice fitting-matrix argument `T(x,y,y)` and is not
multiplicative under the strong product.

## Files (all in this directory)

| File | Contents |
|---|---|
| `tensor_ranks.py` | Runnable exact-arithmetic script (runtime ≈ 74 s on CPU, `CUDA_VISIBLE_DEVICES=""`, pinned Python 3.15, `-B -W error`). |
| `outputs/run.log` | Captured stdout of the run. |
| `outputs/rank_results.json` | Full exact rank records, Koszul ranks per p, screening/translation table. |
| `outputs/addendum_Q_ranks.json` | Exact Q-rank distribution of all 128 Boolean `f(x+y+z)` tensors. |
| `submission.json` | Structured submission. |

## Explicit tensors and exact ranks

All ranks are computed by exact modular Gaussian elimination over `F_p` (p = 2,3,5,7,11,13,17)
and exact fraction-free integer elimination over Q; the 343-vertex flattenings use exact F_2
bitset elimination over all 117,649 columns and exact `F_p` rank certificates via a nonsingular
343×343 minor from a fixed-seed 2048-column block.

### 1. Tensors on Z7 (7×7×7 entries; C7-level)

Flattening rank `r` (all three modes agree; equal over Q and every tested F_p):

| Tensor | Definition | flattening rank |
|---|---|---:|
| `delta_sumzero_7` | `1[x+y+z ≡ 0 mod 7]` | 7 |
| `clique_indicator_7` | closed-clique indicator of C7 | 7 |
| `indep_indicator_7` | all pairs non-adjacent (equality allowed) | 7 |
| `indep_vanishing_7` | 1 on diagonal, 1 if some pair adjacent, 0 on non-constant independent triples (`IsIndepZero3`) | 7 |
| `diagonal_7` | `1[x=y=z]` | 7 |
| `pair_collision_7` | at least two coordinates equal | 7 |
| `adj_triangle_7` | `A_xy A_yz A_zx` (C7 is triangle-free) | 0 |

### 2. Koszul (Young) flattenings `T^{∧p}_A : Λ^p A ⊗ B^* → Λ^{p+1} A ⊗ C`

Exact mod-p ranks for p=0..5 (A=B=C=F^7). For border rank `r`, `rank(T^{∧p}_A) ≤ r·C(6,p)`;
the table gives the resulting border-rank lower bound `max_p ceil(rank/C(6,p))`.

| Tensor | Koszul p-ranks (p=0..5), all tested p agree except where noted | border-rank LB |
|---|---|---:|
| `delta_sumzero_7` | 7, 42, 105, 140, 105, 42 | 7 |
| `clique_indicator_7` | 7, 48, 140, 202, 140, 48 | 11 |
| `indep_indicator_7` | 7, 48, 140, 224 (223 mod 3), 140, 48 | 12 |
| `indep_vanishing_7` | 7, 48, 140, 222/218/224/220/224 (p=2,3,5,7,11), 140, 48 | 12 |
| `pair_collision_7` | 7, 48 (47 mod 5), 120, 160, 120, 48 (47 mod 5) | 8 |
| `diagonal_7` | 7, 42, 105, 140, 105, 42 | 7 |
| `adj_triangle_7` | all 0 | 0 |

These are **lower bounds on border rank / asymptotic rank**, not upper bounds on α; they cannot
produce an α upper bound. (Exact formulas verified: the diagonal tensor ⟨7⟩ attains equality
`rank(T^{∧p}) = 7·C(6,p)` at every p.)

### 3. Boolean three-copy family `T_f(x,y,z) = f(x+y+z mod 7)`, all 128 f : Z7 → {0,1}

Flattening (single-type slice-rank upper bound) rank distributions over exact fields:

| Field | rank distribution over 128 Boolean f |
|---|---|
| Q | rank 0: 1, rank 1: 1, rank 7: 126 |
| F_2 | 0:1, 1:1, 3:14, 4:14, 6:49, 7:49 |
| F_3 | 0:1, 1:1, 6:42, 7:84 |
| F_5 | 0:1, 1:1, 6:21, 7:105 |
| F_7, F_11, F_13 | 0:1, 1:1, 7:126 |

Koszul q=1,2 over F_2 and F_3 for all 128: border-rank lower bound never exceeds 7
(max LB = 7 on the same full-rank functions; min = 0). No tested f gives a rank below 3
other than f≡0 and f≡δ_0-type rank-1 functions; the maximum is the trivial 7.

### 4. Explicit tensors on V = Z7^3 (343 vertices of C7^⊠3)

Exact mode-1 flattening rank of the 343×117,649 matrix:

| Tensor | nnz | rank F_2 (exact bitset) | rank F_3 | rank F_5 | rank F_7 | rank F_11 | rank Q |
|---|---:|---:|---:|---:|---:|---:|---:|
| `clique_indicator_343` | 117,649 | 343 | 343 | 343 | 343 | 343 | 343 |
| `indep_indicator_343` | 31,782,037 | 343 | 343 | 343 | 343 | 343 | 343 |
| `indep_vanishing_343` | 8,571,913 | 343 | 343 | 343 | 343 | 343 | 343 |
| `delta_sumzero_343` | 117,649 | 343 | 343 | 343 | 343 | 343 | 343 |
| `diagonal_343` | 343 | 343 | 343 | 343 | 343 | 343 | 343 |
| `adj_triangle_343` | 90,552 | **342** | 343 | 343 | 343 | 343 | 343 |

`rank_Q = 343` where a prime gives full row rank 343 (rank_Q ≥ rank_Fp and ≤ #rows = 343).
`adj_triangle_343` has characteristic-2 rank defect 1 (342 vs 343). Where rank_Fp = 343 a
nonsingular 343×343 minor mod p was exhibited, certifying full row rank exactly.

## Translation and screening (honest)

* **Slice-rank / flattening upper bound on α.** For an `IsIndepZero3` or closed-clique-supported
  3-tensor T on a graph G, `α(G) ≤ sr(T) ≤ rank(flattening(T))`. Applied to the above 343-vertex
  tensors this gives only the trivial `α(C7^3) ≤ 343` (known exact `α(C7^3)=33`), and the
  multiplicative rate `343^{1/3} = 7.0` is far above θ(C7) = 3.317667.
* **Diagonal-slice Haemers floor (Bucket 30).** For any such T, `M(x,y)=T(x,y,y)` is a Haemers
  fitting matrix of G (a.k.a. `thmC_B1_single_type` in `ShannonC7/Stage21Records.lean`), so
  `rank(flattening T) ≥ minrk_F(G) ≥ H_f^F(G) = (7/2)^d`. Hence d=1: ≥4, d=2: ≥13, d=3: ≥43,
  and the asymptotic ceiling is ≥ 7/2 = 3.5 > θ(C7) = 3.317667. Our computed ranks 342–343 are
  consistent with (far above) this floor. A rank r on C7^3 would give Θ ≤ r^{1/3}; r ≤ 34
  contradicts the certified lower Θ ≥ 3.25884075 (34^{1/3}=3.2396), r=35,36 would beat θ but
  are prohibited by the floor r ≥ 43; r=43 gives 3.5034 > θ.
* **Independent-zero / non-clique relaxation.** Dropping closed-clique support to
  independent-tuple-zero (M19-B1 candidate escape) still leaves `T(x,y,y)` a fitting matrix
  (`IsIndepZero3`), so the same `minrk/H_f` floor applies. Moreover `T⊗T'` does not preserve
  independent-tuple-zero under the strong product: taking tuples where one coordinate pair is
  adjacent/equal while another coordinate witnesses non-adjacency gives a nonzero product on
  an independent tuple. So no multiplicative family is obtained.
* **Three-copy additive tensors `f(x+y+z)`.** On C7 a diagonal-nonzero `f(x+y+z)` tensor cannot
  be independent-zero because `3u` runs over all of Z7, forcing f nowhere zero. Their flattening
  ranks ≤ 7 anyway, so they neither certify α(C7)=3 tightly (except trivially) nor scale to C7^3.
* **Koszul/Young.** Their ranks lower-bound border rank/asymptotic rank of a tensor and cannot
  upper-bound α; the only resulting rate ceiling comes from single-type flattenings, already
  floored at 3.5. No Young/Koszul flattening of the 7×7×7 tensors yields a bound below θ(C7)^3
  or below θ(C7) at d=1 (all LBs ≤ 12, trivial compared to α(C7)=3? — they are lower bounds on
  tensor border rank, not valid upper bounds on α).

## Closed buckets screened

* **Bucket 8** — characteristic-p P3 slice rank / diagonal-column Haemers flattening floor
  (`minrk_F(C7)=4`; general flattening rank ≥ minrank; no Sawin–Tao support window below 3.5).
* **Bucket 14** — clique 3-tensor functor `T_G^{(3)}(c)` flattening rank 7 and quantum
  functional F=7: reproduced here (`clique_indicator_7` rank 7; Koszul LB 11).
* **Bucket 30** — diagonal-slice Haemers floor `H_f^F(C7)=(7/2)`, `minrk_tdet(C7)=4`,
  MPS/clique k-tensor collapse: reproduced and applied at d=3 (`≥ 43`).
* Also consistent with the paper's `HigherOrderPartitionRank.lean` universal clique-tensor
  partition/slice-rank collapse (`pr, sr ≥ minrk ≥ 3.5` all fields) and
  `Stage21Records.lean` `thmC_B1_single_type` indep-zero single-type collapse.

## Calibration

* `α(C7)=3`, `α(C7^⊠2)=10`, `α(C7^⊠3)=33` (certified prior records).
* `θ(C7)=3.3176672073940954`, `θ(C7)^3=36.51728326918372`; certified lower
  `Θ(C7) ≥ 3.2588407547461085`, cubed `34.60902915671006`.
* `θ(C5)=√5=2.2360679775`, `α(C5)=2`; identity/all-ones/Hadamard exact-rank self-tests all
  pass in `outputs/rank_results.json`; diagonal tensor ⟨n⟩ has flattening rank n and Koszul
  ranks `n·C(n−1,p)` (equality check on the border-rank formula).
* The F_2 bitset rank (all columns) and F_p sampled-minor ranks independently agree wherever
  both are recorded.

## Limitations (no overclaim)

* Koszul/Young flattenings were computed only for the 7×7×7 (`n=7`) tensors; applying them to
  343-dim factors (`Λ^p` of dimension 343) was not attempted.
* 343-dim ranks are exact over F_2 (bitset, all columns) and over F_3,F_5,F_7,F_11 via an
  explicit nonsingular 343×343 sampled minor; over Q they follow from full-row-rank at one p.
  Float SVD on a 2048-column block is diagnostic only and is labelled numeric; tolerance-based
  numeric rank is NOT a proof (integer matrices here are extremely ill-conditioned).
* Only the listed explicit tensors (canonical unweighted indicators, group tensor, diagonal,
  adjacency triangle, pair-collision, and all 128 Boolean `f(x+y+z)`) were tested; no
  optimization over all fitting/indep-zero tensors or weighted families was run.
* Mixed-type slice rank (e.g. `(r1,r2,r3)` decompositions) is not computed; prior Lean work
  refutes the single-type lower-bound conjecture in general (`Conj B2.3`), so it remains an
  open corner outside this screen.
* No all-d asymptotic claim is made: single-copy flattening ranks do not automatically give a
  multiplicative family; where they do (closed-clique support), the Haemers floor 3.5 applies.
