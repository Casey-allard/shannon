# A larger independent code in 700 coordinates

Let $M$ be the 360-digit integer in the physical packet. The construction certifies

$$
3.258840750758974434095161047464 < M^{1/700} \leq \Theta(C_7).
$$

The previous physical code had a 700th root between `3.258840750715091243438808121824` and that decimal plus $10^{-30}$. We retain its 700-coordinate terminal layout. Across six side books the new packet retires 82 product rectangles and supplies 123 rectangles built from 46 explicit five-coordinate factors. The independent referee checked all 205,608,963 side-rectangle pairs, all 242,011,000 terminal-rectangle pairs, and the sum of their physical sizes. [Physical packet](joint_physical.json) · [Prior code](../cycle4_physical/README.md) · [Independent physical replay](../../synth/cycle5_review/README.md)

## How the construction was found

1. **Enlarge two existing rectangles in each width-nine book.** Removing one rectangle and fixing all but one factor exposes the points that can be added without a conflict elsewhere. For Cycle 4 appended row 15, we added points 6110 and 13677 at slot 6, and points 6110 and 14027 at slot 1. Row 17 gained 6110 and 14027 at slot 1. All addresses start at zero. The three expansions add 1,333,313,200,128 words per book and preserve the count outside the neutral neighborhood.
2. **Find unoccupied rectangles.** The independent construction desk classified the $7^5$ points in each five-coordinate slot by which existing row factors could collide with that point. Intersecting the row-incidence masks over two complementary groups of slots found products whose joint mask was empty. Enlarging the factors within the available points produced 18 further rectangles in each width-nine book.
3. **Transfer compatible rectangles between roles.** The two sides of a bipartite graph contain products unique to a receiving book and products unique to a donor book of the same width. A cross-edge records an actual physical conflict. Let $J$ count all words and $Q$ count those outside the neutral neighborhood. Minimum vertex cuts with nonnegative linear weights in $J,Q$ propose independent sets. Exact recomputation of the final terminal cardinality decides which proposals to retain. Four roles accepted transfers across widths seven and nine. These choices depend on the destination because the terminal uses $J-Q$ and $Q$ with different multiplicities.
4. **Move groups of three rectangles through the physical space.** For one slot, connect two occupied rectangles when every other slot admits a collision. Translating that slot by the same vector throughout a connected component preserves internal separation. Every external pair already separates in another slot. The fixed neutral frame makes the change in $Q$ measurable. In shared width eight, a translation by $(2,5,2,5,2)$ in slot 2 increases $Q$ by 164,608. In the width-nine horizontal role the vector $(3,4,2,5,0)$ in slot 1 increases $Q$ by 4,887,652,179,590,400. Both moves preserve $J$. Translation candidates came from cyclic correlations over $\mathbb Z_7^5$. The verifier uses the integer point lists in the resulting rectangles.

The recipe records the successful moves. Its transfer addresses refer to the inventories after expansion and insertion, before any transfers. The final packet instead directly edits the Cycle 4 inventory. Source IDs 0 and 1 address the original Ahmed and Sparks catalogs. Source 2 addresses the single Cycle 3 append, and source 3 the indexed Cycle 4 appends. Every new row in the final packet is given in full through the `factors` array. A factor point uses the little-endian encoding $\sum_{i=0}^4 x_i7^i$. [Construction recipe](construction.json) · [Generator](generate.py)

## Reproduction

Use the pinned [Ahmed and Sparks checkouts](../mixed700/README.md) at revisions `312ee77f931dfef8236a60d63e6828c9f71e71d8` and `708730d9ba17032513c8e515c315d2201c7fe967`, respectively. From this directory, set `AHMED` and `SPARKS` to their paths and `OUTPUT` to a fresh file path.

```sh
python3 -B generate.py "$AHMED" "$SPARKS" "$OUTPUT"
cmp "$OUTPUT" joint_physical.json
python3 -B verify.py "$AHMED" "$SPARKS" joint_physical.json
```

The generated packet has SHA-256 `435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92`. For $p=3258840750758974434095161047464$, the verifier checks $p^{700}<10^{21000}M<(p+1)^{700}$ and $M>M_{\rm previous}$. Independent Lean arithmetic replay certifies the endpoint inequalities, while independent physical replay establishes the complete code behind this coefficient. [Author verifier](verify.py) · [Referee result](../../synth/cycle5_review/result.json) · [Lean endpoint numbers](../../synth/cycle5_kernel/Cycle5EndpointNumbers.lean)
