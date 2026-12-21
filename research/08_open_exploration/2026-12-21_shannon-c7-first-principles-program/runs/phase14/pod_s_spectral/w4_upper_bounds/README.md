# Phase 14 / W4 — upper bounds/structure for α(G²), G=Q_(1,1,2,3)

**Worker:** `c7-pod-s/c7-s-w4` (task-113, tree-6be26c8968d658d3)
**Write scope:** `runs/phase14/pod_s_spectral/w4_upper_bounds/` only.

## 0. Bottom line

For `G=Q_{(1,1,2,3)}` (343 vertices, degree80, α=15 exact, θ=17.307456172185),
both **Lovász θ(G) and Schrijver θ′(G) are tight**:
`θ(G)=θ′(G)=17.307456172185`. Since `θ′≤θ` and the tensor product
`X_G⊗X_G` of an optimal nonnegative SDP matrix for θ′(G) is feasible for
`θ′(G⊠G)` with objective `θ(G)²`, we get

**`θ′(G²)=θ(G²)=θ(G)²=299.548039152089`, α(G²)≤299.**

So Schrijver's θ′ gives **no improvement** on G². Inertia/Hoffman bounds are far
weaker; α(C7^8) theta ceiling also gives only299. Lower bound from product set:
15²=225. Thus `225≤α(G²)≤299`; targets ≥226/≥248 are open (no new independent
set constructed here). No finite-only Θ(C7) claim.

## 1. Theta and theta-prime (independently computed LP)

`G` is the Cayley graph on the abelian quotient F7^4/H, H=<1,1,2,3>. Averaging
the SDP matrix over translations gives a circulant `X`, so both θ and θ′ reduce
to honest LPs in `y(g)=N x(g)`, `g∈F7^4/H`:

- θ: `y(0)=1`, `y(g)=0` for adjacent nonzero `g∈S` (|S|=80),
  Fourier `1+2Σ y_p cos(2π k·s_p/7)≥0` for all `k∈H⊥` (343 characters),
  maximize `1+2Σ y_p`.
- θ′ (Schrijver): same plus `y(g)≥0` on non-neighbors.

Results (both HiGHS optimal):

| quantity | value |
|---|---:|
| θ(G), circulant LP (free y) | 17.30745617218466 |
| θ′(G), LP with y≥0 | 17.307456172184615 |
| θ target θ(C7)^4/7 | 17.307456172184548 |

They agree to LP tolerance; θ′=θ.

**Tensor obstruction:** Let `X_G` be an optimal primal matrix for θ′(G)
(circulant, PSD, entrywise nonnegative, trace1, zeros on adjacent pairs).
Then `X_G⊗X_G` is PSD, entrywise nonnegative, trace1, and zero on every
non-adjacent pair of `G⊠G` (a pair is nonadjacent iff at least one block is
nonadjacent, where the factor is zero). Its objective is `θ′(G)²=θ(G)²`.
Upper bound `θ′(G²)≤θ(G²)=θ(G)²` confirms equality:
`θ′(G²)=299.548039152089` (floor299). No Schrijver improvement.

Output: [01_theta_prime.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/outputs/01_theta_prime.json>)
(note `S_nonzero_size=80`, `D4_distinct_coset_images_including_zero=81`;
an earlier draft with mis-normalized objective/S_size was replaced).

## 2. Other upper bounds / records

- **Spectrum/inertia of G²:** G eigenvalues min −17.21744, max80, counts
  +113/−230/0. For `A(G²)=(A+I)⊗(A+I)−I`, G² has N=117649, degree6400,
  λmin=−1314.6126, positive43705, negative73944, zero0. Cvetković inertia bound
  `n0+min(n+,n−)=43705`; Hoffman bound `N²(−λmin)/(d²−λmin)=20048.04` — both
  far above299, useless.
- **Row-fibre/clique trivial bound:** each row/column fibre of the 343×343
  vertex array is a copy of G, restriction of an independent set is independent
  in G, so each row≤α(G)=15; gives only `|S|≤343*15=5145`. No stronger
  row-fibre/clique LP was completed here; w1 is doing the full row-fibre model.
- **α(C7^8) records:** Phase0 L-05 records α(C7^d)<θ^d and exact floor θ^d for
  d≤10; `floor(θ^8)=14677`. Dividing by quotient degree49 gives upper
  `floor(14677/49)=299`, identical to θ(G²) ceiling; no improvement.
  **Warning:** α(C7^4)=108 is only a lower bound (authority 108≤α≤112, Lean
  upper114); not used as upper here.
- **Lower bound:** product of exact 15-sets `15²=225`; no new Q_H² set found.
  Remaining target range 225..299; ≥226 and ≥248 open.

## 3. Assessment

Schrijver θ′ is tight at G and therefore also at G² via tensorization, giving
no new upper bound below299. Inertia/Hoffman and finite α(C7^8) ceiling are
weaker. Getting below299 needs a genuinely stronger SDP hierarchy / nonlinear
or combinatorial argument (or new clique/row-fibre LP), and targets 226/248
require new independent-set constructions. No finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_theta_prime.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/scripts/01_theta_prime.py>)
- [scripts/02_spectral_record.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/scripts/02_spectral_record.py>)
- [outputs/01_theta_prime.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/outputs/01_theta_prime.json>)
- [outputs/02_spectral_record.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/outputs/02_spectral_record.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_s_spectral/w4_upper_bounds/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
