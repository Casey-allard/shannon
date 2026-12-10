# Mixing side books in 700 coordinates

The cycle-three selection on the common LVfa terminal layout gives **$\Theta(C_7)>3.258840750512030026069398059684$**. It uses individual compatible physical rows from Mustafa Ahmed’s December 4 construction and Zach Sparks’s December 7 X002 construction. That construction adds six full Cartesian product rows to those books. The resulting code has length 700. [Independent cycle-three replay](../../synth/mixed700/README.md) · [Latest lower bound](../cycle5_physical/README.md)

| Construction | Strict lower endpoint of the 700th root | Proof object |
|---|---|---|
| Sparks X002 | 3.258840746644975107662540776574 | [Pinned certificate](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/updates/2026-12-07/certificate.json) |
| Ahmed | 3.258840749111019675776102925275 | [Pinned certificate](https://github.com/mustafa-sec/shannon-capacity-c7/blob/312ee77f931dfef8236a60d63e6828c9f71e71d8/results/certificate.json) |
| Whole books | 3.258840750238792847802290239647 | [Integer and selection](result.json) |
| Connected components of the cross-book conflict graph | 3.258840750456331762483223691858 | [Physical row masks](component_masks.json) and [integer](component_result.json) |
| Direction-specific choices at two product nodes | 3.258840750457388115736651264134 | [Role-specific proof and masks](ROLE_BOOKS.md) |
| Individual compatible rows selected by weighted bipartite minimum cut | 3.258840750499006377651695167198 | [Row masks](mincut_masks.json) and [exact integer](mincut_result.json) |
| A width-seven horizontal replacement for one pair of operands | 3.258840750499041103495688991451 | [Replacement mask](role_mincut_masks.json) and [exact gain](role_mincut_result.json) |
| Joint selection across 54 operand classes, with three horizontal replacements | 3.258840750502150136322809799879 | [Construction and tested search space](CYCLE3_ROLES.md) and [independent replay](../../synth/mixed700/cycle3-role-books.json) |
| A new 45-word factor in two width-nine physical books | 3.258840750502206068598886398565 | [Construction and search limits](CYCLE3_NEW_FACTOR.md) and [independent replay](../../synth/mixed700/cycle3-physical-extension.json) |
| Six additional physical product rows at widths seven, eight and nine | **3.258840750512030026069398059684** | [How the rows were found](CYCLE3_APPENDED_ROWS.md), [physical packet](cycle3_appended_rows.json) and [independent replay](../../synth/mixed700/cycle3-appended-rows.json) |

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
python3 -B verify_appended_rows.py "$replay_dir/ahmed" "$replay_dir/sparks"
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

## Attribution and reuse

This construction selects compatible rows across two published 700-coordinate certificates and uses a different horizontal side book at one ordered pair of operands. The files here encode those selections and their counts. The companion Lean terminal tables encode the resulting weights and separation data on LVfa’s layout. The physical input books, full upstream layout and upstream checkers are read from the pinned local checkouts in the replay instructions.

- **Parent books.** Mustafa Ahmed supplied his December 4 width-specific books, including six side replacements and his width-eight changes. Zach Sparks (falsIF.ai) supplied the December 7 X002 fragmentation and physical-domain refinements. X002 incorporates Alexander LaVerdi’s (LaV, `alexanderlvdi`) four 19-point factors and prior side-code edits. Its recorded parent witness SHA-256 is `3aa1f36224fde842e3fcc11080e424b014ba68ab3d62e0e1eefe14c721a5b854`. Ahmed and Sparks identify CC BY 4.0 terms for their applicable adapted selections, subject to upstream rights. Sparks describes LaV’s contribution as numerical witness data and makes no additional license grant for LaV’s original material. [Ahmed’s books and notices](https://github.com/mustafa-sec/shannon-capacity-c7/blob/312ee77f931dfef8236a60d63e6828c9f71e71d8/NOTICE.md) · [Sparks’s X002 attribution](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/ATTRIBUTION.md) · [Sparks’s file-specific terms](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/LICENSE.md) · [LaV’s witness](https://github.com/alexanderlvdi/verified-results/tree/c46e51b3626e2715a30a9e473239b3e1e921883b/19-shannon-capacity-c7)
- **Layout, side codes and rules.** LVfa (© 2026 LVfa) supplied the terminal rectangle selection and arrangement. Emirhan Inan supplied the side-code lists and the 272-exchange ten-coordinate side code, which includes eight earlier exchanges by Ravi Tandon. The layout and applicable side-code adaptations retain CC BY 4.0 attribution. Pjotr Buys, Sven Polak and Jeroen Zuiddam (© 2026) supplied the Apache-2.0 base gadget data and S2a, S3b and K4a rules in LVfa’s transcription. The k4its1t coordinated-edits witness documents an earlier use of factor Z. [LVfa’s license and modification history](https://github.com/LVfa/c7-shannon-capacity/blob/49bbfc1cb79f2ab570b1b6644fefd1facd610851/LICENSE.md) · [Inan’s certificate](https://github.com/emirhaninan/shannon-capacity-c7/tree/a710d89afaf32cf1dd85c3b0c7cff556f1f49afb) · [BPZ’s data and license](https://github.com/spectra-research/shannon-capacity-lean/tree/aa21eeb12b75b0413d3fa9fb4208b5d0bf2c4d65) · [k4its1t’s witness](https://github.com/k4its1t/c7-shannon-capacity-certificates/tree/3f675ffc63f3d9f6189dbca61c8e7cc9d8c0002a/coordinated-edits) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Mathematical foundations.** Sven Polak and Alexander Schrijver constructed the 367-word five-coordinate seed. Nathaniel Itty, Christopher D. Rosin, Chase Carstensen and Daniel Reichman developed the ten-coordinate construction. Gao introduced the recursive product, Buys–Polak–Zuiddam supplied the base and combining rules used here, and Tandon developed the heterogeneous recursion. [Polak–Schrijver](https://doi.org/10.1016/j.ipl.2018.11.006) · [Itty et al.](https://arxiv.org/abs/2607.21517) · [Gao](https://arxiv.org/abs/2607.27869) · [Buys–Polak–Zuiddam](https://arxiv.org/abs/2607.29681) · [Tandon](https://arxiv.org/abs/2608.30273)
- **Verification software.** The integer replay calls Ahmed’s code, LVfa’s Python checkers and Sparks’s Node checker from the donors’ local checkouts. Those checkers retain their respective MIT notices (© 2026 Mustafa Ahmed, LVfa and Zach Sparks). The full physical Lean build separately fetches Sparks’s X002 formalization, instantiates its proof generators in a local derivative project and uses BPZ’s ShannonBounds library. The upstream notices preserve the file-specific terms. [Ahmed’s MIT license](https://github.com/mustafa-sec/shannon-capacity-c7/blob/312ee77f931dfef8236a60d63e6828c9f71e71d8/LICENSE) · [LVfa’s MIT license](https://github.com/LVfa/c7-shannon-capacity/blob/49bbfc1cb79f2ab570b1b6644fefd1facd610851/licenses/MIT.txt) · [Sparks’s MIT notice](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/708730d9ba17032513c8e515c315d2201c7fe967/licenses/Sparks-MIT.txt) · [Pinned X002 proof source](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/tree/f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380/formalization)

## Comparison coverage

The December 10, 2026 comparison checked the project’s documented 340-coordinate endpoint, the Tao optimization catalogue and its recent C7 pull requests, published BPZ and Tandon results, and the Inan, k4its1t, LVfa, Sparks and Ahmed repositories. GitHub and a separate web search covered “Shannon capacity”, “seven-cycle”, “C7”, the leading decimal digits and the two source names. Ahmed’s December 4 witness was the strongest external certificate located. We replayed both parents’ physical certificate checkers. The comparison is time- and source-bounded. The capacity upper bound in the located sources remains $7\cos(\pi/7)/(1+\cos(\pi/7))$. [Catalogue](https://teorth.github.io/optimizationproblems/constants/9a.html) · [Ahmed’s preprint](https://doi.org/10.5281/zenodo.24837393) · [Lovász’s theorem](https://doi.org/10.1109/TIT.1979.1055985)
