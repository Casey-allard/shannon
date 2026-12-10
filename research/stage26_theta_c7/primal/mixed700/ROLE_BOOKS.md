# Choosing different horizontal and vertical side codes

This certificate uses the pinned Ahmed and Sparks physical row inventories, the default component masks and two replacements. All three side codes at a given width are defined in the ordinary parity frame of the inherited construction.

| Width in five-coordinate blocks | Canonical left node | Canonical right node | Role | Total words | Words outside the neutral neighborhood |
| ---: | ---: | ---: | --- | ---: | ---: |
| 7 | 33 | 15 | Horizontal | 902811984180775535 | 320090655036768775 |
| 8 | 34 | 0 | Vertical | 331856007133052251553 | 119960731250383058552 |

For a flat side, its width, ordered operands and role determine the physical row mask. The node numbers are the first-occurrence indices after canonicalizing the pinned 264-instruction list as in the source verifier. The explicit masks have one bit per source row. The procedure fixes all choices globally before constructing any words. [Default masks](component_masks.json) · [Replacement masks and exact cardinality](role_component_masks.json)

## Why the replacements preserve the construction

At a heterogeneous product, partition each of the horizontal and vertical independent sets into its part outside the ordinary neutral neighborhood and the complementary part. Local independence follows from the heterogeneous product theorem, which accepts the two sides separately. The right factor separates the horizontal and vertical components. [HetLeftInput.ofJ and Realisation.hetGao2](../../../../ShannonC7/LayeredSubstLower.lean)

Cross-gadget separation needs a further condition. In the inherited aligned-frame argument, distinct gadgets with the same ordered operands compare the neutral family against the A family on the shared right D factor. The left pieces there are the outside and inside portions of the **same horizontal code** when both modes are flat. The common right A factor similarly uses the **same vertical code** for a neutral versus D comparison. The substitutions in the table use a single physical code for each such ordered-operand and role class. The auxiliary source comparisons recurse in smaller dimensions. Comparisons involving a flip recurse after exchanging the inherited labels. The ordinary product and own-side cases retain their defining families. This gives the aligned comparisons used by the terminal rectangle certificate.

For a side of cardinality \(J\) with \(Q\) outside its neutral neighborhood, the neutral output receives \(Q\) times the appropriate right-factor size. The complementary output receives \(J-Q\) times that right-factor size. Counting all terminal rectangles gives the exact integer \(M\) in the replacement masks. The verifier reconstructs each side from the physical factors, checks the terminal rectangle separation and repeats the cardinality calculation by explicit expansion. It verifies
\[
  q^{700} < 10^{21000}M < (q+1)^{700},
  \qquad q=3258840750457388115736651264134.
\]
Thus \(M^{1/700}>3.258840750457388115736651264134\). Taking powers of this finite construction gives the same strict lower endpoint for Shannon capacity. The certificate is an exact-integer computation using the cited construction lemmas. This directory contains no new Lean theorem for this endpoint.

## Replay

Use clean checkouts of [Ahmed at 312ee77](https://github.com/mustafa-sec/shannon-capacity-c7/tree/312ee77f931dfef8236a60d63e6828c9f71e71d8) and [Sparks at 708730d](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/tree/708730d9ba17032513c8e515c315d2201c7fe967). From the project root, substitute the checkout paths in the command. [Verifier](verify_roles.py)

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/stage26_theta_c7/primal/mixed700/verify_roles.py AHMED_CHECKOUT SPARKS_CHECKOUT
```

The author replay checked 22,001 terminal rectangles and 242,011,000 rectangle pairs. It also checked the exact lower endpoint against the uniform-width component certificate. These results concern the stated row selections. Global optimality of role assignments and world-record priority require separate evidence.
