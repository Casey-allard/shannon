# Phase 14 submission — independent-set search in Q_H² for Q_H=(1,1,2,3)

**Worker:** c7-s-w2 (task-113, tree-6be26c8968d658d3).

## Result: best size 225 (no gain)

No independent set >=226 was found in `G boxtimes G` (117649 vertices), G=Q_H(1123)
(343 vertices degree80).  Best verified witness is the product `A x A` from the size15
maximum independent set A:
`[42,47,69,77,82,146,154,159,174,231,236,251,264,308,328]`.

- Graph `A_E_1123.npy` verified: 343x343 int8, symmetric, zero diagonal, all row sums80.
- Witness verified independent in G (15 vertices, all pairs nonadjacent).
- Product A x A = 225 pairs, all 25200 pairs checked: **0 conflicts** under
  `(x,y)~(x',y') iff (x=x' or A[x,x']) and (y=y' or A[y,y'])` and not both equal.
- Full 225-pair witness is in `outputs/02_search_result.json`.
- Lift: 49-fold preimage under `C7^8 -> Q_H^2` gives 11025 independent words; target 226
  would lift to11074, target248 to12152.  No such code found.

## Search effort

1. **Row-fibre structure**: rows x=Y-coordinate with fibre `F_x subset G` independent;
   for x~x' or x=x', `F_x union F_x'` independent.  At baseline 15 rows each fibre=A.
   `N_closed(A)=all343`; all allowed sets empty -> baseline is saturated/maximal, no
   single pair can be added.  Limited one-row freeing: only 2 outside vertices have
   exactly one neighbor in A (counts 1:2, 2:52, 3:115, 4:82, 5:50, 6:19, 7:7, 8:1).
2. **All single-removal refills**: for each of 225 pairs in A x A, remove it and greedily
   refill allowed rows using the exact row-fibre masks.  No refill produced >225.
3. **Random ILS destroy-repair**: remove k random pairs (k in {1,2,2,3,3,4,5,6,8}) and
   randomized greedy repair (random/min/max row choice) from the product; run ~110 s,
   stopped at lead wrap.  No improvement file (written only on size>225) was produced;
   best remains225.

## Targets / upper note / caveats

- Targets >=226 strict gain and >=248 new C7^8 record: **not reached**.
- No new upper bound claimed; `alpha(G)=15` exact is w3's; `theta(G^2)=theta(G)^2=
  299.548039152` remains a loose ceiling (floor299, baseline225).  The row-fibre ILP
  upper of w1 is not improved here.
- No finite-only Theta(C7) claim.  Negative result only: product witness 225 and
  heuristic evidence that escaping it needs coordinated multi-row trades.

## Files

- `scripts/01_verify_and_baseline.py`, `scripts/search_lib.py`,
  `scripts/02_ils_search.py`
- `outputs/01_verify_and_baseline.json`, `outputs/02_search_result.json`
