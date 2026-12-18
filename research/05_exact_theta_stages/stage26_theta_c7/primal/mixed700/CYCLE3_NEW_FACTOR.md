# A new five-coordinate factor in the dimension-700 construction

Both width-nine books allow the same enlargement of Ahmed row 8371 at slot 6 (zero-based source indices). Adding 19 explicit points expands its factor from 26 to 45 words. The expanded factor occurs in neither parent catalog. Each affected side code gains 3,986,137,186,304 words, all in the part meeting the neutral neighborhood. The outside count stays fixed. Composition yields the strict lower endpoint **3.258840750502206068598886398565**. The certificate contains the exact 360-digit terminal cardinality, its gain over the three-role source, and complete old/new factor coordinates. [Edit packet](cycle3_physical_extension.json)

## Scope of the finite maximality result

The starting configuration for this test is the audited three-role selection before adding the 19 words. For each selected row, keep all factor slots except one fixed. A permissible addition consists of a singleton word in the free slot and all the old factors in the other slots. Any larger factor in that slot is a union of such singleton additions. Deleting or shrinking incumbent rows changes this search space.

Take a fixed slot. The verifier finds every selected row that could conflict on all retained slots and excludes the union of the closed five-dimensional neighborhoods of their free-slot factors. The resulting subset of the 16,807 physical words is the complete candidate pool. In the seven default books and three exceptional books, widths three through eight have no candidates.

Each of the two width-nine books has exactly the following alternatives.

| Source row | Slot | Eligible five-letter words | Maximum mutually independent | Added full words per chosen word | Added outside words |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Ahmed 8371 | 6 | 39 | 19 | 209,796,694,016 | 0 |
| Ahmed 11667 | 5 | 16 | 8 | 498,267,148,288 | 0 |

The verifier computes each independence number by the exact include/exclude recurrence on a vertex of the finite conflict graph. Between the two sites, the fixed factors can conflict in every common slot. Every candidate from either site also lies in the neighborhood of the other row's fixed factor on its own special slot. All 624 possible cross-site pairs therefore conflict, so every compatible simultaneous addition uses a single site. Either maximum gives exactly the same side increment and outside count. This proves optimality for arbitrary collections of the stated additions to the frozen books. It gives no obstruction to rearrangement or to freeing two slots. [Finite maximality checker](check_one_block_saturation.py)

## Verification

The independent physical replay starts from the eight inherited factors and the two source catalogs, verifies the new factor and its parity mask, checks each amended side book, and reconstructs the complete terminal count. The author verifier passes the same exact mass and 30-place bracket across all 242,011,000 terminal rectangle pairs. The separate compact Lean calculation and the complete physical Lean release have distinct proof obligations. [Author verifier](verify_physical_extension.py)

From the repository root, pass the two clean pinned checkouts to each checker.

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/verify_physical_extension.py AHMED_CHECKOUT SPARKS_CHECKOUT
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/check_one_block_saturation.py AHMED_CHECKOUT SPARKS_CHECKOUT
```

### Two-slot test on the enlarged code

After inserting the 45-word factor, the search freed every pair of slots in each of the two cavity rows (8371 and 11667). For each row the seven remaining factors were fixed, all incumbent rows were retained, and all \(7^{10}=282,475,249\) pairs of five-coordinate words were eligible. The checker groups first-slot words by their exact closed-neighborhood memberships, unions the corresponding forbidden sets in the second slot, and counts the complement. All 36 slot pairs had zero feasible insertions in both rows of both width-nine books, for 144 exact zero counts. Any nonempty new rectangle with those seven fixed factors would contain a feasible singleton pair. Other choices of retained factors and proposals that modify incumbent rows remain open. [Two-slot checker](check_two_block_cavities.py)

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/check_two_block_cavities.py AHMED_CHECKOUT SPARKS_CHECKOUT
```
