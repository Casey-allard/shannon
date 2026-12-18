# Unrestricted physical rectangles in widths seven through nine

Appending one independent rectangular product to each of six side books gives **\(\Theta(C_7)>3.258840750512030026069398059684\)**. The inputs are the three-role mask selection with the 45-point factor already inserted. Each row below increases the side's total cardinality. Its outside-neighborhood increment is zero. [Complete physical point lists and terminal integer](cycle3_appended_rows.json) · [Baseline](cycle3_physical_extension.json)

| Book | Sizes of the factors in the appended product | Added words |
| --- | --- | ---: |
| Shared width 7 and both width-7 horizontal exceptions | 8, 322, 1, 8, 322, 2, 26 | 345,060,352 per book |
| Shared width 8 | 8, 322, 322, 1, 322, 15, 8, 8 | 256,406,384,640 |
| Shared width 9 | 322, 322, 322, 2, 322, 8, 322, 6, 2 | 664,630,989,625,344 |
| Width-9 horizontal exception | 322, 322, 8, 322, 322, 8, 322, 6, 2 | 2,658,523,958,501,376 |

For each slot and five-coordinate point, mark the incumbent rows whose factor in that slot has a confusable point. A point tuple is free exactly when the intersection of its masks over all slots is empty. Points with a strict superset of some other point's mask can be discarded for existence testing. In a meet-in-the-middle search, enumerate the choices on half the slots. For each potential surviving incumbent row, encode all choices on the other half that could still hit that row. A free tuple is a right-half choice outside the union for a chosen left half. This tests the entire physical point alphabet, including tuples with no seven-slot agreement with any incumbent row.

The initial singletons found by this test can be used as independent factors. To grow Cartesian products, free one slot and choose a larger independent subset that avoids every incumbent row still confusable in all fixed slots. Repeating this step preserves separation. The width-seven growth used the union of its three occupied row inventories, so the same new product works in each. The complete new rectangles are reproducible directly from the finite certificate. The search gives no optimality statement for their sizes or for the order of such insertions.

The independent physical replay checked 204,579,724 side-row pairs and 242,011,000 terminal rectangle pairs. The author verifier replays the preceding physical code, tests all new factors and their separation from every incumbent rectangle, computes both side statistics, and recovers the terminal integer and strict 700th-root bracket. [Verifier](verify_appended_rows.py)

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/verify_appended_rows.py AHMED_CHECKOUT SPARKS_CHECKOUT
```
