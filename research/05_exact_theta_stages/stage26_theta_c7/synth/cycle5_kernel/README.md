# Physical edits of the dimension-700 code

## Cycle-3 side books

The three remaining geometric inputs for the six-appended-row certificate are explicit independent subsets of the strong products of the five-coordinate graph. For each set Lean proves its total cardinality $J$ and its cardinality $Q$ outside the neutral parity neighborhood.

| Book | Incumbent rows | Removed rectangles | Added rectangles | $J$ | $Q$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Horizontal (7, 33, 0, 0) | 1,408 | 6 | 8 | 902,811,987,267,273,839 | 320,096,845,504,067,551 |
| Shared width 9 | 13,883 | 1 | 2 | 121,990,736,844,376,379,420,143 | 44,486,920,666,823,350,392,687 |
| Horizontal (9, 155, 15, 0) | 13,883 | 61 | 70 | 121,990,739,485,370,688,091,631 | 44,486,839,076,595,730,562,431 |

The incumbent is the appropriate frozen shared min-cut book. Thus the exceptional rows include every selection change specific to their horizontal role. For the two width-nine books the replacements include the original rectangle that gained the 45-point factor. The remaining three side books were proved in the preceding cycle. [The other three side books](../cycle4_kernel/README.md) · [Six-row physical packet](../../primal/mixed700/cycle3_appended_rows.json)

The generator reconstructs the physical row lists from the pinned Ahmed and Sparks inputs, expands the two width-nine factors, and compares each final book with its actual frozen Lean row array. At each added row it intersects the incumbent's checked coordinate conflict masks and proves every surviving index is on the removal list. A surviving incumbent point lies outside the removed union, so it cannot conflict with a point of that added row. The finite proof also checks independence among the additions, their total and outside cardinalities, and the exact correspondence between the removal indices and the physical rectangles subtracted. [Geometric separation lemmas](Patch.lean) · [Edit cardinalities](Counts.lean) · [Source generator](prepare.py)

Standalone Lean replay accepted all 45 modules of this three-book extension in 877.96 seconds. The public independence and cardinality theorems for the three books depend only on propext, Classical.choice and Quot.sound. [Three-book kernel audit](physical_books_report.json)

The terminal adapter specializes the recursive construction with these values and the three preceding physical books. Its final theorem and the repository capacity bridge prove $\Theta(C_7)>3.258840750512030026069398059684$ unconditionally. Both passed standalone replay. [Terminal kernel audit](../cycle5_review/terminal_kernel_report.json) · [Repository capacity bridge audit](../cycle5_review/repository_kernel_report.json)

## Current cycle-5 integer comparison

For the serialized cycle-5 mass $M$ and $N=3258840750758974434095161047464$, Lean proves

$$
N^{700}<M(10^{30})^{700}<(N+1)^{700}.
$$

It also proves that the preceding cycle-4 mass and numerator are strictly smaller, with $M_{\rm prior}(10^{30})^{700}<N^{700}$. Both theorems passed standalone replay and have empty axiom inventories. The numeric replay binds its inputs to the independent geometric report and the exact hash of the author’s final finite witness. [Lean source](Cycle5EndpointNumbers.lean) · [Arithmetic audit](numerical_report.json) · [Cycle-5 physical replay](../cycle5_review/result.json)

## Geometry of the current cycle-5 candidate

Reconstructing the ten final side books requires 18 new physical factor sets beyond the 92 previously checked labels. Across all books, relative to the corresponding frozen shared min-cut books, 364 incumbent rectangles are retired and 467 are added. The two unchanged widths are three and four. Exact integer replay of the retained and added row profiles recovers all ten published pairs $(J,Q)$. The largest of the new factors has 367 five-coordinate points. [Finite reduction and per-book counts](current_preparation.json) · [Inventory generator](next_inventory.py)

Lean verified the complete 110-label physical realization and its parity histogram formula for arbitrary positive-width side codes. Its 2,053 unordered positive separating pairs include 434 between the old and new alphabets and 37 among the 18 new factors. All 42 local modules passed standalone replay in 219.515 seconds across two disjoint lists. Each of the nine audited statements uses only propext, Classical.choice and Quot.sound. [110-label physical kernel audit](current_factor_report.json) The side and terminal theorems still need to be instantiated with the cycle-5 rows to derive the current cycle-5 lower bound in Lean. [New factor generator](prepare_current_factors.py) · [Separation generator](current_relations.py) · [Assembly](CurrentAssembly.lean)

## Reproduction

The following commands use the pinned Lean 4.32.2 toolchain and the existing frozen object caches. Fresh dependency preparation is documented with the [min-cut release](../kernel700/README.md) and the [92-label release](../cycle4_kernel/README.md).

~~~sh
S=research/05_exact_theta_stages/stage26_theta_c7
B=.lake/onboarding/lean-4.32.2-linux/bin
K="$S/synth/cycle5_kernel"
W="$S/scratch/cycle5/kernel"
F="$S/scratch/kernel/mincut-proof/formalization"
C="$S/scratch/cycle4/kernel/augmented"
python3 -B "$K/audit.py" "$F" "$C/objects" /tmp/c7-literature-ahmed /tmp/c7-literature-sparks \
  "$S/primal/mixed700" "$W/books" "$B" "$W/physical_books_report.json"
python3 -B "$K/audit_numbers.py" "$S/primal/cycle4_physical/physical_changes.json" \
  "$S/primal/cycle5_physical/joint_physical.json" "$S/synth/cycle5_review/result.json" \
  "$B" "$W/integers" "$K/Cycle5EndpointNumbers.lean" "$W/numerical_report.json"
python3 -B "$K/next_inventory.py" "$F" /tmp/c7-literature-ahmed /tmp/c7-literature-sparks \
  "$W/current-inventory.json" --deltas "$W/current-side-edits.json"
python3 -B "$K/audit_current_factors.py" "$F" "$C/objects" "$C/lean/Cycle4Factors/Physical.lean" \
  /tmp/c7-literature-ahmed /tmp/c7-literature-sparks "$W/atoms" "$B" "$W/current_factor_report.json"
~~~
