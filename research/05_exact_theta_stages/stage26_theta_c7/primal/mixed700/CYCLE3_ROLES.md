# Operand-specific side-code search across the 700-coordinate construction

The three horizontal choices below give an independent set in dimension 700 with the strict root endpoint **3.258840750502150136322809799879**. Relative to the single-exception certificate at 3.258840750499041103495688991451, the added choices occur at width seven with right operand 0 and at width nine with right operand 15. The source row numbers and full 360-digit cardinality are in the certificate. [Physical row masks](cycle3_role_masks.json) · [Exact old-to-new comparison](cycle3_role_result.json)

| Left width in five-coordinate blocks | Ordered operands | Horizontal side words | Words outside the neutral neighborhood | Ahmed rows | Sparks rows |
| ---: | --- | ---: | ---: | ---: | ---: |
| 7 | 33, 0 | 902811986922213487 | 320096845504067551 | 1,303 | 106 |
| 7 | 33, 15 | 902812002104868975 | 320094608439773407 | 1,283 | 130 |
| 9 | 155, 15 | 121990736822860592403951 | 44486839076595730562431 | 13,377 | 514 |

## Experiment and scope

The experiment began with the frozen shared row masks and their one horizontal exception. It made two coordinate sweeps over the 54 combinations of width, canonical left operand, canonical right operand and flat-side role in increasing tuple order. At each class it computed forward unit differences in actual terminal volume with respect to the side cardinality and its outside-neighborhood count. It tried six exact linear scores on the bipartite Ahmed–Sparks row conflict graph, solved each weighted independent-set problem by minimum cut, and accepted a replacement only if direct exact evaluation of the nonlinear terminal volume increased its cardinality. The two accepted changes arose in the first sweep. The second sweep found no further gain among these scores. The exact score choices and counts are recorded in the result file.

The blackboard review checked the compatibility requirement before this search. In a cross-gadget neutral-versus-A separation the aligned horizontal halves must come from the identical physical side code. The analogous neutral-versus-D comparison reads the vertical code. The selector is a global function of the ordered operands, physical role and width, so matching uses share the physical side and its partition. Every candidate side has its own physical row-independence and parity counts. [Alignment argument](ROLE_BOOKS.md)

The independent replay checked 204,543,578 pairs of side rows, 433 physical states and 242,011,000 terminal pairs. The author collapsed the rectangular products by common prefix and independently summed all 22,001 expanded rectangle volumes. The exact strict decimal follows by comparing integer 700th powers.

The negative result applies to the sampled linear scores and successive single-class changes. It leaves open simultaneous changes that have no increasing single-class step, untested scores, and rows outside the two-source inventories. A new source family can test the last possibility by proposing explicit five-coordinate factor sets, then checking physical compatibility and parity at the row level before any terminal optimization.

From the repository root, supply the two clean pinned external checkouts to the same physical verifier used for the preceding role certificate. [Verifier](verify_roles.py)

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/verify_roles.py AHMED_CHECKOUT SPARKS_CHECKOUT --base research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/mincut_masks.json --roles research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/cycle3_role_masks.json
```
