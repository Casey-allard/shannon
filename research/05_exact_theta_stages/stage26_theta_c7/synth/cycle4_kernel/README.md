# Cycle 4 kernel checks

Lean 4.32.2 verified the integer bracket for the final cycle-4 witness and the physical interpretation of the four factor sets introduced in cycle 3. The integer and physical results concern different certificates.

## Final cycle-4 integer

Let $M$ be the 360-digit integer in the author’s 599-exchange certificate and $N=3258840750715091243438808121824$. Lean proved

$$
 N^{700}<M(10^{30})^{700}<(N+1)^{700}.
$$

It also proved $M_3<M$, $N_3<N$, and $M_3(10^{30})^{700}<N^{700}$, where the subscript denotes the preceding cycle-3 appended-row result. Both integer theorems have empty axiom inventories and passed standalone kernel replay. The arithmetic driver checks that the final author and referee packets agree and pin the same preceding certificate and the same 42 added rectangles. The corresponding physical existence claim for this $M$ is supported by the two independent geometric verifiers. [Lean source](Cycle4EndpointNumbers.lean) · [Arithmetic replay](numerical_report.json) · [Physical changes](../../primal/cycle4_physical/physical_changes.json) · [Independent physical replay](../cycle4_review/result.json)

## Physical factor table and appended rectangles

The frozen 88-label min-cut realization extends to 92 labels in the strong graph power $G_5=C_7^{\boxtimes 5}$. The original letters embed by `Fin.castAdd 4`. Every declared separating pair has a proof that points in its two factors never coincide or meet by an edge. There are 1,419 preexisting and 163 new unordered positive pairs. The four new sets have no separating pair among themselves. The proof computes each added set’s independence, cardinality and parity histogram from its list of encoded five-coordinate words.

| New label | Size | Pairs with old labels | Parity histogram (neither, even only, odd only, both) |
| ---: | ---: | ---: | --- |
| 88 | 45 | 5 | (0, 4, 2, 39) |
| 89 | 1 | 52 | (0, 0, 0, 1) |
| 90 | 15 | 58 | (0, 0, 0, 15) |
| 91 | 2 | 48 | (0, 0, 0, 2) |

For every positive width, `Cycle4Factors.Physical.codeFarCard` identifies the actual outside-neighborhood cardinality of an independent code on these 92 labels with the sum of its four-component parity expression over the code’s words. Lean checked all four distinct appended rectangles as physical independent sets. Each has zero points outside the neutral neighborhood.

| Appended rectangle | Physical cardinality |
| --- | ---: |
| Width 7, shared and two horizontal roles | 345,060,352 |
| Width 8, shared | 256,406,384,640 |
| Width 9, shared | 664,630,989,625,344 |
| Width 9, horizontal role | 2,658,523,958,501,376 |

The generic `separatesFromBook` theorem reuses a checked incumbent side book’s row-label coverage. If the intersection of the new row’s possible conflict masks is empty, the new rectangle is separated from the incumbent physical set at every pair of vertices. [Finite-table generator](prepare_factors.py) · [92-label realization](Assembly.lean) · [Append theorem](Append.lean) · [Original physical inputs](../../primal/mixed700/cycle3_appended_rows.json) [Standalone factor audit](factor_report.json)

## Three assembled physical side books

For these three cycle-3 books, Lean proved the new rectangle is separated from every vertex of the preceding side book. Lean then checked independence, total cardinality $J$, and outside-neighborhood cardinality $Q$ of the actual union.

| Side book | Incumbent rows | $J$ after insertion | $Q$ after insertion |
| --- | ---: | ---: | ---: |
| Shared width 7 | 1,408 | 902,811,948,796,259,439 | 320,098,240,378,791,975 |
| Horizontal role (7, 33, 15, 0) | 1,413 | 902,812,002,449,929,327 | 320,094,608,439,773,407 |
| Shared width 8 | 4,142 | 331,856,014,555,154,436,001 | 119,960,773,142,902,759,864 |

The other width-seven role and both width-nine books still require proofs for their entire updated unions. An unconditional cycle-3 appended-row endpoint also requires instantiating the recursive construction and terminal code with all six side books. The final cycle-4 endpoint additionally uses 42 new rectangles and 599 replacements requiring physical proofs. [Physical union lemmas](BookCounts.lean) · [Complete side-book audit](side_books_report.json)

## Reproduction

From the Shannon repository root, supply the frozen min-cut physical project with its compiled imports, the compiled cycle-3 one-role objects, and the pinned Ahmed checkout. On the persisted workspace these paths are available locally. To recreate the two dependency sets, use the [shared release instructions](../kernel700/README.md) and the [one-role release instructions](../kernel700/ROLE_EXTENSION.md).

```sh
S=research/05_exact_theta_stages/stage26_theta_c7
K="$S/synth/cycle4_kernel"
W="$S/scratch/cycle4/kernel"
B=.lake/onboarding/lean-4.32.2-linux/bin
AHMED="$S/scratch/kernel/inputs/ahmed"
python3 "$K/audit_numbers.py" "$S/primal/mixed700/cycle3_appended_rows.json" \
  "$S/primal/cycle4_physical/physical_changes.json" "$S/synth/cycle4_review/result.json" \
  "$B" "$W/integers" "$K/Cycle4EndpointNumbers.lean" "$W/numerical_report.json"
python3 "$K/audit.py" "$S/scratch/kernel/mincut-proof/formalization" \
  "$S/scratch/cycle3/referee/width7v3/objects" "$AHMED" \
  "$S/primal/mixed700" "$W/augmented" "$B" "$W/factor_report.json" --factor-only
python3 "$K/audit.py" "$S/scratch/kernel/mincut-proof/formalization" \
  "$S/scratch/cycle3/referee/width7v3/objects" "$AHMED" \
  "$S/primal/mixed700" "$W/augmented" "$B" "$W/side_books_report.json" \
  --reuse-factor-report "$W/factor_report.json"
```
