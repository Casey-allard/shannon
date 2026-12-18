# Improving the 700-coordinate code by changing the neutral count

The combined physical recipe gives
$$\Theta(C_7)\ \ge\ M^{1/700}\ >\ 3.258840750715091243438808121824.$$
The previous verified construction gave $3.258840750512030026069398059684$ to the same 30 decimal places. The new witness uses 599 one-point replacements in factors of 242 original Cartesian rows, together with 42 new rows from the independent construction desk. The exact 360-digit integer $M$ is stored as a decimal string. [Complete substitutions, profiles and cardinality](physical_changes.json) · [Physical additions](../../synth/cycle4_review/physical_rows.json) · [Previous 700-coordinate certificate](../mixed700/CYCLE3_APPENDED_ROWS.md)

## Why replacing one point can help

A side book is a disjoint independent collection of products of five-coordinate factors. Its two statistics are $J$, the total number of physical words, and $Q$, the number outside the corresponding neutral neighborhood. The terminal recursion uses $Q$ and $J-Q$ in different places. Replacing a single point inside a factor can hold $J$ fixed while increasing $Q$, even in a book where no point can be added to that factor. In the shared width-five book, for example, two one-point substitutions in one original row leave its size unchanged and increase $Q$ by 7,968. The exact terminal sum tests the simultaneous effect across all books.

To test an original row, withdraw it and hold all but one factor fixed. An incumbent row restricts the free slot precisely when it has a collision in every fixed slot. Remove the union of the closed neighborhoods of the restrictive factors from the full set of $7^5$ physical points. Every remaining point is externally compatible. To preserve the factor cardinality, consider a new point with exactly one confusable incumbent in the withdrawn factor and substitute it for that incumbent.

For each five-coordinate point, the seed's physical parity test gives one of four masks: neither parity, even only, odd only, or both. For a product row let $T$ count words with at least one permitted parity in **every** factor, $S$ count words with exactly one parity in every factor, and $D$ be the product of each factor's even-only minus odd-only count. The row contributes $J-T+(S-D)/2$ to $Q$. These four counts tensorize. The search ranks candidates by exact positive gain in $Q$, then checks their full physical compatibility with all current rectangles, including previously accepted changes and newly added rectangles. In each pass at most one substitution is accepted per original row. The next pass recomputes all legal replacements. All ten books finished with zero positive proposals within the tested move: one new point with exactly one internal blocker, distinct parity masks, and every other factor fixed. This stopping condition permits other multi-point or multi-factor improvements.

| Book | Point substitutions | Distinct original rows changed | Gain in $Q$ |
|---|---:|---:|---:|
| Shared 5 | 2 | 1 | 7,968 |
| Shared 6 | 11 | 4 | 10,380,192 |
| Shared 7 | 19 | 10 | 44,061,202,944 |
| Shared 8 | 143 | 50 | 4,299,228,773,784 |
| Shared 9 | 162 | 65 | 19,916,677,708,249,392 |
| Horizontal $(7,33,0,0)$ | 17 | 9 | 234,791,936 |
| Horizontal $(7,33,15,0)$ | 21 | 11 | 1,781,691,563,776 |
| Horizontal $(9,155,15,0)$ | 224 | 92 | 95,096,411,069,071,712 |

Shared widths three and four had no qualifying positive substitution. The new rows independently increase $J$ in the two width-nine books and the three width-seven books. Each book is physical in its indicated role. Shared changes are applied to shared books and each horizontal exception is reconstructed independently.

## Reproduction

Substitutions are applied **in order within each book**. Every five-integer record gives the source (0 for Ahmed, 1 for Sparks X002), zero-based original catalog row, zero-based slot, dropped five-coordinate point, and inserted point. The points use the existing little-endian base-seven encoding. The original row address remains stable across repeated changes. Both prerequisite JSON files are pinned by SHA-256 in the final packet.

The verifier rebuilds the previous physical books and their previously certified terminal mass. It then checks that every inserted factor point preserves internal independence, tests 2,933,135 physical rectangle pairs touching one of the 284 affected final rows, recomputes the complete change in $J,Q$ from the final point lists, and evaluates the 700-coordinate terminal mass. It checks both strict integer inequalities giving the reported 30-place interval. All original–original pairs for untouched rows are inherited from the earlier verified certificate. [Direct verifier](verify_changes.py) · [Independent full physical replay and counts](../../synth/cycle4_review/result.json) · [Independent verifier](../../synth/cycle4_review/verify.py) · [Search code](batch_replacements.py)

From the repository root, supply the two external checkouts specified in the previous physical certificate:

```sh
STAGE=research/05_exact_theta_stages/stage26_theta_c7
python3 -B "$STAGE/primal/cycle4_physical/verify_changes.py" "$AHMED" "$SPARKS" "$STAGE/synth/cycle4_review/physical_rows.json" "$STAGE/primal/cycle4_physical/physical_changes.json"
```

To regenerate the substitution packet, pass an output file and the search budget of sixteen passes per book. Every book reached its stopping condition before that budget.
```sh
python3 -B "$STAGE/primal/cycle4_physical/batch_replacements.py" "$AHMED" "$SPARKS" "$STAGE/synth/cycle4_review/physical_rows.json" "$OUTPUT" --passes 16
```
