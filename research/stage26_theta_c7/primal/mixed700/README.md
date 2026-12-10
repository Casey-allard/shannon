# Mixing side books in 700 coordinates

The strongest selection on the common LVfa terminal layout gives **$\Theta(C_7)>3.258840750499041103495688991451$**. It uses individual compatible physical rows from Mustafa Ahmed’s December 4 construction and Zach Sparks’s December 7 X002 construction. The resulting code has length 700. [Independent physical replay](../../synth/mixed700/README.md)

| Construction | Strict lower endpoint of the 700th root | Proof object |
|---|---|---|
| Sparks X002 | 3.258840746644975107662540776574 | [Pinned certificate](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/updates/2026-12-07/certificate.json) |
| Ahmed | 3.258840749111019675776102925275 | [Pinned certificate](https://github.com/mustafa-sec/shannon-capacity-c7/blob/312ee77f931dfef8236a60d63e6828c9f71e71d8/results/certificate.json) |
| Whole books | 3.258840750238792847802290239647 | [Integer and selection](result.json) |
| Connected components of the cross-book conflict graph | 3.258840750456331762483223691858 | [Physical row masks](component_masks.json) and [integer](component_result.json) |
| Direction-specific choices at two product nodes | 3.258840750457388115736651264134 | [Role-specific proof and masks](ROLE_BOOKS.md) |
| Individual compatible rows selected by weighted bipartite minimum cut | 3.258840750499006377651695167198 | [Row masks](mincut_masks.json) and [exact integer](mincut_result.json) |
| A width-seven horizontal replacement for one pair of operands | **3.258840750499041103495688991451** | [Replacement mask](role_mincut_masks.json) and [exact gain](role_mincut_result.json) |

## How to replay

From this directory, use Python 3.11 or newer, Node 20 or newer and Git. Acquire both source checkouts in directories of your choice. The commands below use disposable directories and pin the revisions by hash.

```sh
replay_dir="$PWD/../../scratch/mixed700-replay"
mkdir -p "$replay_dir"
export TMPDIR="$replay_dir"
git clone https://github.com/mustafa-sec/shannon-capacity-c7.git "$replay_dir/ahmed"
git -C "$replay_dir/ahmed" checkout --detach 312ee77f931dfef8236a60d63e6828c9f71e71d8
git clone https://github.com/zpsparks2026/falsifai-c7-shannon-capacity.git "$replay_dir/sparks"
git -C "$replay_dir/sparks" checkout --detach 708730d9ba17032513c8e515c315d2201c7fe967
python3 -IB verify.py "$replay_dir/ahmed" "$replay_dir/sparks" > "$replay_dir/whole.json"
diff result.json "$replay_dir/whole.json"
python3 -IB verify_selection.py "$replay_dir/ahmed" "$replay_dir/sparks" component_masks.json > "$replay_dir/component.json"
diff component_result.json "$replay_dir/component.json"
python3 -IB verify_selection.py "$replay_dir/ahmed" "$replay_dir/sparks" mincut_masks.json > "$replay_dir/mincut.json"
diff mincut_result.json "$replay_dir/mincut.json"
```

The two input file SHA-256 values are `e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95` for Ahmed’s `data/improved-books.json` and `e50245bf8d594265c91cc90c134feca20cec0a47618e0d6f308c0d1d8c73fcf1` for the X002 certificate. The common outer layout digest is `3ce42a57757da666b9ed07b705b023d28907be6bf02f97636f247e7f3092055c`. The component mask digest is `55236084a3a5f08f418c0430ea471ed7369d6f39159b6278771e3adffdc86001`.

## Construction and proof

Two physical words in $(\mathbb Z/7)^d$ are confusable if all coordinate differences lie in $\{0,1,-1\}$. Each side book of width $k$ is a list of Cartesian products of $k$ physical factors in $(\mathbb Z/7)^5$, followed by the common coordinate automorphism in each five-coordinate block. Internally each factor is an independent set. Two different product rows are separated if some coordinate block has a factor whose closed confusability neighborhood is disjoint from the other factor. Thus an exact bitset intersection over the blocks verifies both disjointness and nonconfusability of every distinct pair of rows.

For every row, the verifier calculates its size $J$ and the count $Q$ outside the ordinary auxiliary neighborhood used by the heterogeneous product. In the BPZ five-coordinate base, each physical factor has four counts $(z,e,o,b)$ after applying the shared automorphism. These count membership in neither, only the even, only the odd, or both designated neighborhoods. Define its four numbers $s=z+e+o+b, u=e+o+b, v=e+o, t=e-o$. A product row has size and avoidance count given by

$$
J=\prod s_i,\qquad Q=\prod s_i-\prod u_i+\tfrac12(\prod v_i-\prod t_i).
$$

A product word avoids the even-parity neighborhood if at least one block admits neither parity, or every block admits a single parity and the number of odd blocks is odd. The two cases are disjoint. Summing both counts over the separated rows gives the physical side profile. The common ten-coordinate side book is checked directly against the 272 exchanges.

Use the selected book consistently wherever the LVfa tree requests a flat side of width $k$. Tandon’s heterogeneous product accepts an arbitrary independent book on that ordinary left frame. The exact recurrence propagates its profile through the seven BPZ families. The comparisons between two gadgets in a common frame rely on identifying physical books at matching widths and roles. Global width choices give this identification even when rows within a chosen book come from different parents. The grouped Python checker, expanded Python checker and separate Node outer checker verify the required separators for each pair of the 22,001 terminal rectangles and agree on their total size $M$. These are finite computer-assisted certificates using the published product and separation lemmas. [Tandon’s heterogeneous recursion, Theorem 1](https://arxiv.org/html/2608.30273) · [LVfa’s construction and physical definitions](https://github.com/LVfa/c7-shannon-capacity/tree/49bbfc1cb79f2ab570b1b6644fefd1facd610851) · [Sparks’s outer verifier](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/verify_outer.js)

Since the independent set has cardinality $M$ in the 700th strong power, $\Theta(C_7)\ge M^{1/700}$. To certify each strict decimal lower endpoint $q/10^{30}$, the checker verifies $q^{700}<10^{21000}M<(q+1)^{700}$ in integers. The second inequality gives a rate enclosure specific to this finite construction.

## How the masks were found

Taking each width wholly from one source gives 128 choices. Exactly 52 exceed Ahmed’s integer. The unique best takes Sparks at widths 3, 5, 6 and 8 and Ahmed at widths 4, 7 and 9. These widths count five-coordinate blocks.

To construct a different book at a fixed width, retain rows common to both sources and form a bipartite conflict graph on their remaining rows. Rows in opposite books are adjacent precisely when their physical products contain a confusable pair. Across distinct connected components every cross-book pair is separated. Therefore one can choose all Ahmed rows in one component and all Sparks rows in another. Across widths 3 through 9 there are 438 components after common rows are removed. Six involve a strict tradeoff between size and neighborhood avoidance. We took the componentwise larger profile wherever one source weakly dominates both counts, breaking ties toward Ahmed, and evaluated all 64 assignments on the six tradeoffs by exact terminal mass. This optimizes just that finite menu. Full physical validation of the selected masks covers 105,918,423 side-row pairs and all 242,011,000 terminal pairs. A separate lab reviewer also reconstructed the mixed witness from the masks.

The mask file contains two hexadecimal integers per width. Bit $i$ of the first selects zero-based row $i$ from Ahmed’s book. Bit $i$ of the second selects row $i$ from Sparks X002. The generic checker reconstructs all selected physical factors from the originals and verifies the selected sets directly, independently of the search logic. The earlier whole-book winner is reconstructed and verified separately.

The strongest construction permits different choices inside each connected component. Minimum cut finds a maximum-weight set of mutually compatible rows for a specified nonnegative linear objective. We tested six directions per width and chose replacements by evaluating the exact nonlinear terminal count. The first sweep improved widths 7, 8 and 9. The second found no further gain on that menu. The winning eight books, including the common width-two book, give 425 derived physical sets and 22,001 terminal rectangles. The independent audit covers 106,081,069 pairs of selected side rows at widths 3–9 and all 242,011,000 terminal pairs. [Minimum-cut search](optimize_rows.py) · [Independent integer and coverage report](../../synth/mixed700/mincut-books.json)

## Attribution and comparison coverage

The five-coordinate seed is due to Polak and Schrijver. Itty, Rosin, Carstensen and Reichman developed the ten-coordinate product. Gao introduced the recursive gadgets. Buys, Polak and Zuiddam supplied the base port system and combining rules. Tandon introduced heterogeneous recursion. Inan supplied the side books and exchanges. The terminal layout is LVfa’s. The upstream contributions of k4its1t, Alexander LaVerdi and Zach Sparks are documented in their source notices. The new selection reuses physical rows from Ahmed and Sparks X002. This directory stores selectors, counts and verification code. The underlying physical data and upstream verifier programs come from the two pinned checkouts. The authors’ notices give CC BY 4.0 terms for the adapted side selections and terminal layout, Apache-2.0 terms for the BPZ data and rules, and MIT terms for upstream verifier code. [Ahmed’s provenance and notices](https://github.com/mustafa-sec/shannon-capacity-c7/blob/312ee77f931dfef8236a60d63e6828c9f71e71d8/NOTICE.md) · [Sparks’s attribution](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/ATTRIBUTION.md)

The December 10, 2026 comparison checked the project’s documented 340-coordinate endpoint, the Tao optimization catalogue and its recent C7 pull requests, published BPZ and Tandon results, and the Inan, k4its1t, LVfa, Sparks and Ahmed repositories. GitHub and a separate web search covered “Shannon capacity”, “seven-cycle”, “C7”, the leading decimal digits and the two source names. Ahmed’s December 4 witness was the strongest external certificate located. We replayed both parents’ physical certificate checkers. The comparison is time- and source-bounded. The capacity upper bound in the located sources remains $7\cos(\pi/7)/(1+\cos(\pi/7))$. [Catalogue](https://teorth.github.io/optimizationproblems/constants/9a.html) · [Ahmed’s preprint](https://doi.org/10.5281/zenodo.24837393) · [Lovász’s theorem](https://doi.org/10.1109/TIT.1979.1055985)
