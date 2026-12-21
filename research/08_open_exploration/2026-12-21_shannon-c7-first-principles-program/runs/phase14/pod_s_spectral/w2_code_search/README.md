# Phase 14 / Pod S / c7-s-w2 — code search in Q_H² for Q_H=(1,1,2,3)

**Write scope:** this directory only (`runs/phase14/pod_s_spectral/w2_code_search/`).
No git/installs/pycache/other-pod writes.

## Outcome

**No independent set larger than the 225-point product was found.**  Best verified
witness remains the full product `A x A`, `|A|=15`, in `G boxtimes G` (117649 vertices).
Targets >=226 (strict gain) and >=248 (new C7^8 record via 49-fold lift) were not reached.
No new upper bound is claimed.

## Verified inputs / baseline

- `A_E_1123.npy` (343x343 int8): symmetric, zero diagonal, 80-regular; G=Q_H(1123).
- `ind_E_1123_ils.npy`: independent 15-set in G, size alpha(G)=15 (verified all pairs
  nonadjacent).  Vertices: `[42,47,69,77,82,146,154,159,174,231,236,251,264,308,328]`.
- Product witness `A x A`: 225 pairs, all C(225,2)=25200 pairs checked, **0 conflicts**
  in `G boxtimes G` (adjacency `(x,y)~(x',y')` iff `(x=x' or A[x,x'])` and
  `(y=y' or A[y,y'])`, not identical).  Row-fibre view: 15 rows (A), each fibre=A.
- Lift: `C7^8 -> G^2` quotient by `H^2` (|H^2|=49); preimage of independent set is
  independent (`H∩D4={0}`).  Product lift size **49*225=11025**; targets 226 ->11074,
  248 ->12152 words in C7^8.

## Search effort (no improvement)

- Row-fibre state over 343 rows with 343-bit fibre masks: each row fibre independent in
  G; for adjacent/equal rows the union of fibres must be independent.  Baseline is
  **maximal/saturated**: `N_closed(A)=all 343` vertices, all `allowed[x]=0`; no single
  add is possible.
- For each of the 225 pairs (a,y0) of the product: remove that pair, recompute row-fibre
  state, greedily refill all allowed rows.  **No refill produced size >225** (in
  particular no gain >=2).
- Random ILS destroy-and-repair from the product: destroy k in {1,2,2,3,3,4,5,6,8}
  random pairs, randomized greedy extension with random/min/max row ordering; allowed
  ~110 s, stopped at lead's wrap request.  No improved incumbent was found (the script
  writes an improvement file only on size>225; none was written); best remains225.
- Note: only 2 of the 328 outside vertices have exactly one neighbor in A (neighbor-count
  distribution: 1:2, 2:52, 3:115, 4:82, 5:50, 6:19, 7:7, 8:1), so one-row freeing is
  very restrictive; escaping the product requires coordinated multi-row changes.

## Files

- `scripts/01_verify_and_baseline.py` — graph/witness/product verification, lift and
  targets -> `outputs/01_verify_and_baseline.json`.
- `scripts/search_lib.py` — row-fibre State (add/remove/recompute allowed masks).
- `scripts/02_ils_search.py` — single-removal refill and ILS destroy-repair search.
- `outputs/01_verify_and_baseline.json`, `outputs/02_search_result.json` (full 225-pair
  best witness and search summary).

No finite-only Theta(C7) claim.  `theta(G^2)=theta(G)^2=299.548039152` (vertex-transitive
theta multiplicativity) remains the ceiling, not improved here.
