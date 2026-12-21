# qd-p4-w16 — Asymmetric subrank / slice-rank lifts on C7^⊠3

**Assignment:** asymmetric subrank / slice-rank lifts on C7^⊠3 (343 vertices)
beyond single-copy CLP; screen Buckets 8, 11, 14, 30; formulate a genuine
multi-copy / asymmetric lift; exact F_2/F_3/F_7 computations; compare with
α(C7^3)=33, ϑ(C7)^3=36.51728326918372, baseline^3=34.60902915671006.

**Verdict: KILL — negative screen, no live survivor.** No finite-d upper bound
below ϑ(C7)^3 (or below baseline^3 or α=33) was obtained. The best exact
upper bound produced is 125 (F_7 fitting-matrix ansatz), far above 36.5173.

## 1. Lift tested (multi-copy, asymmetric profile)

On G_d = C7^⊠d = Cayley(Z_7^d, S_0), S_0={−1,0,1}^d, define the
translation-invariant closed-clique 3-tensor

    T_d(x,y,z) = 1  iff x,y,z are pairwise equal-or-adjacent, else 0.

At d=3: |V|=343, closed degree 27, support |{(x,y,z):T≠0}| = 7^6 = 117649
(not a tensor product of d=1 tensors). For any field F, **flattening rank is
an exact upper bound on slice rank and on α**:

* Fl_1(T) (rows x, columns (y,z)) has rank r ⇒ explicit mode-1 slice
  decomposition with r slices ⇒ α(G) ≤ r (subset-partition lemma, Cycle-20
  Thm S20.2).
* Directly, restricting Fl_1(T) to an independent set I gives a diagonal
  non-singular |I|×|I| submatrix, so |I| ≤ rank_F Fl_1(T).
* Diagonal slice M_T(x,y)=T(x,y,y) is a Haemers fitting matrix
  (M_xx≠0, M_xy=0 off edges), so α(G) ≤ rank(M_T).

Asymmetric profile: a decomposition with budget (s1,s2,s3) gives
α(G) ≤ s1+s2+s3. The explicit mode-1 decomposition above has (r,0,0).

## 2. Exact results (all ranks exact Gaussian elimination over F_p; no floats)

Scripts: `asymmetric_rank_c7cube.py`, `ansatz_ranks.py`. Fresh logs in
`outputs/run.log`, `outputs/ansatz_ranks_quick.log`; JSON in `outputs/`.

| quantity | F_2 | F_3 | F_7 |
|---|---:|---:|---:|
| d=1 Fl_1(T) rank (C7, 7 vtx) | 7 | 7 | 7 |
| d=2 Fl_1(T) rank (C7^2, 49 vtx) | 49 | 49 | 49 |
| d=3 Fl_1(T) rank (C7^3, 343 vtx) | **343** | **343** | **343** |
| d=1 diagonal-slice rank | 7 | 6 | 7 |
| d=2 diagonal-slice rank | 49 | 36 | 49 |
| d=3 diagonal-slice rank M_T=B (closed adjacency) | 343 | 216 | 343 |

So the invariant lift has **full row rank 7^d** at d=1,2,3 over every tested
field; at d=3 the certified bound is the trivial 343. It cannot beat
ϑ^3 = 36.5173, baseline^3 = 34.6090, or α=33.

### D7 wr S3-invariant fitting-matrix ansatz

M(c1,c2,c3)=I+c1 A1+c2 A2+c3 A3, A_k = 1 on differences with exactly k
nonzero coordinates (k=1,2,3). Every M is a valid Haemers fitting matrix for
C7^3. Exhaustive over all parameter triples:

| field | # tested | min rank | argmin (c1,c2,c3) | rank histogram |
|---|---:|---:|---|---|
| F_2 | 8 | 271 | (0,1,1) | 271:2, 295:3, 343:3 |
| F_3 | 27 | 216 | (1,1,1) | 216:1, 271:2, 276:1, 294:2, 295:6, 324:1, 342:4, 343:10 |
| F_7 | 343 | 125 | (3,2,6) | 125:1, 201:6, 270:42, 343:294 |

F_7 full sweep was observed in an interactive run (~108 s) and saved in
`outputs/ansatz_ranks_f7_observed.json`; reproduce with
`python3 -B -W error ansatz_ranks.py --f7`. These ranks are only upper bounds
on minrank_F(C7^3), consistent with the closed fractional-Haemers floor
H_f^F(C7^3)=(7/2)^3=42.875 (integer ≥43).

## 3. Closed-bucket screen

* **Bucket 8 (char-p P3 slice rank).** Diagonal columns (j,j) of a fitting
  tensor force a Haemers matrix; on C7^3 minrank_F ≥ ceil((7/2)^3)=43.
  Our exact diagonal slice is B (ranks 343/216/343), exactly the closed
  diagonal-slice obstruction. No escape.
* **Bucket 11 (CLP/Tao polynomial slice rank, F_7).** Single-copy C7 minimum
  total degree D=10 gives trivial Γ_7(10/3)=7; multi-copy CLP already closed
  at rate ≥3.4310782149 > ϑ(C7) (prior E4_T1). No polynomial-degree lift
  can beat ϑ; not re-run.
* **Bucket 14 (clique 3-tensor functor).** Our d=1 calibration reproduces
  flattening rank 7; the strong-product lift has rank 7^d = 49, 343 (full row
  rank) over F_2,F_3,F_7. Off-diagonal weights in the tested family cannot
  reduce it.
* **Bucket 30 (diagonal-slice Haemers / MPS / signed-chiral floor).** Any
  closed-clique T has fitting diagonal slice M_T, giving α(C7^3) ≤ rank(M_T);
  the multiplicative fractional-Haemers floor locks diagonal-slice-Haemers at
  (7/2)^3 = 42.875 > ϑ^3 = 36.5173. Also any disjoint clique partition of
  C7^3 uses ≥ ⌈343/8⌉ = 43 cliques (max clique size 8), so the partition
  tensor has bound ≥43 > ϑ^3.

## 4. What assumption was broken, and what survived

Attempted: break (i) the single-copy/product ansatz using a genuine d=3
closed-clique tensor on 343 vertices with support 7^6 (not a d=1 tensor
product), and (ii) symmetric total slice rank using the asymmetric profile
(s1,s2,s3). **No new mechanism survives.** The invariant lift is full-rank
(7^d); the diagonal-slice extraction reduces to the already-closed
fractional-Haemers floor 42.875; CLP already sits at 3.431 > ϑ; Buckets 8/30
lock every diagonal-column Haemers floor.

## 5. Targets (exact double-precision repr)

* α(C7^3)=33 (prior target, not reproved here)
* ϑ(C7)=3.3176672073940954, ϑ(C7)^3 = 36.51728326918372
* baseline 3.2588407547461085, baseline^3 = 34.60902915671006
* (7/2)^3 = 42.875; clique-partition lower bound 43
* best bound from this work: 125 (F_7), 216 (F_3), 271 (F_2) — all ≫ 36.5173

## 6. Limitations (honest)

* Only translation-invariant closed-clique tensors and the D7 wr S3-invariant
  fitting ansatz were tested; fully non-invariant / chiral / signed tensors
  were not searched. The general asymmetric-tensor minimum slice-rank
  question remains open.
* Flattening rank upper-bounds slice rank and α; these computations do not
  lower-bound the minimum slice rank over all closed-clique tensors.
* F_7 ansatz sweep numbers are from the interactive run recorded in
  `outputs/ansatz_ranks_f7_observed.json`; quick F_2/F_3 and all d=1,2,3
  flattening/diagonal ranks are freshly captured in logs.
* α(C7^3)=33 and H_f(C7^3)=(7/2)^3 are prior results, cited not reproved.
* Full calibration quartet not run; only exact finite-d rank calibrations at
  d=1,2,3 are reported, and no asymptotic spectral claim is made.
