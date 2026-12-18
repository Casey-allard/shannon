# Choosing different horizontal and vertical side codes

This certificate uses the pinned Ahmed and Sparks physical row inventories, the default component masks and two replacements. All three side codes at a given width are defined in the ordinary parity frame of the inherited construction.

| Width in five-coordinate blocks | Canonical left node | Canonical right node | Role | Total words | Words outside the neutral neighborhood |
| ---: | ---: | ---: | --- | ---: | ---: |
| 7 | 33 | 15 | Horizontal | 902811984180775535 | 320090655036768775 |
| 8 | 34 | 0 | Vertical | 331856007133052251553 | 119960731250383058552 |

For a flat side, its width, ordered operands and role determine the physical row mask. The node numbers are the first-occurrence indices after canonicalizing the pinned 264-instruction list as in the source verifier. The explicit masks have one bit per source row. The procedure fixes all choices globally before constructing any words. [Default masks](component_masks.json) · [Replacement masks and exact cardinality](role_component_masks.json)

## Why the replacements preserve the construction

At a heterogeneous product, partition each of the horizontal and vertical independent sets into its part outside the ordinary neutral neighborhood and the complementary part. Local independence follows from the heterogeneous product theorem, which accepts the two sides separately. The right factor separates the horizontal and vertical components. [HetLeftInput.ofJ and Realisation.hetGao2](../../../../../ShannonC7/LayeredSubstLower.lean)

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
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/verify_roles.py AHMED_CHECKOUT SPARKS_CHECKOUT
```

The author replay checked 22,001 terminal rectangles and 242,011,000 rectangle pairs. It also checked the exact lower endpoint against the uniform-width component certificate. These results concern the stated row selections. Global optimality of role assignments and world-record priority require separate evidence.

## Physical Lean adapter for the role-specific minimum-cut certificate

The independently replayed endpoint from the later minimum-cut experiment is **3.258840750499041103495688991451**. The following source inspection concerns that certificate and the frozen shared-book physical project. The compact Lean calculation checks the conditional terminal bound. Discharging the physical realization premise for the role-specific selection is a separate build. [Role masks](role_mincut_masks.json) · [Exact comparison](role_mincut_result.json) · [Frozen shared project inputs](../../synth/kernel700/physical_preparation.json)

**One additional side book suffices.** The alternate width-seven book has 1,413 rows. In physical coordinates it adds 31 rows and removes 26 from the shared 1,408-row book. All 40 physical factors it uses are already in the shared project's 88-label factor table. The factor realization, separation matrix, parity histograms and transports can therefore be imported at their existing labels. Generate a distinct width-seven code and its row-separation, cardinality and parity proofs against those imports. Its required exports are the analogues of `transformedPhysicalIndependence`, `transformedPhysicalSize` and `physicalQ`, with \((J,Q)=(902812002104868975,320094608439773407)\). Keep the ordinary width-seven code available simultaneously. [Side proof generator](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380/formalization/generate_x002_side_integration.py)

**Three direct substitutions have nine DAG descendants including themselves.** Raw and canonical indices coincide for these instructions.

| Node | Left, right, auxiliary source | Horizontal | Vertical |
| ---: | --- | --- | --- |
| 224 | 33, 15, 201 | alternate flat | own |
| 227 | 33, 15, 206 | alternate flat | shared flat |
| 233 | 33, 15, 216 | alternate flat | shared flat |

The transitive closure consists of nodes 224–229 and 233–235. It reaches representations 37, 38 and 40, and token indices 53 (D), 56 (N) and 79 (N). The existing generator caches `side(i, mode)` and names the shared side `side33_flat`. Replacing that symbol globally changes other gadgets, including ones with right operand 0 and the vertical sides above. Cache by actual physical book and left node, then have the dispatcher choose the alternate book only for flat H at ordered operands (33,15). Emit a distinct `Side node33` term for that book with its own J and Q lemmas. Use the same alternate term in all three calls. The numerical reconstruction and fast-terminal input also require this dispatch. Both presently recover flat counts from width alone. [Physical DAG emitter](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380/formalization/generate_x002_physical_dag.py) · [Numerical reconstruction](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/blob/f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380/formalization/generate_recursive.py)

**Cross-separation obligations.** At the changed operands, twelve emitted applications of `mixedPowerAuxSep` consist of the following six pairs and their reverses.

| Pair of node families | Required side identity |
| --- | --- |
| 224A with 227N, 224A with 233N | Both horizontal terms are the same alternate physical side |
| 221D with 227N, 230D with 233N | Both vertical terms are the same shared flat side |
| 221D with 224A, 224A with 230D | The A–D comparison has no horizontal or vertical equality premise to discharge |

The auxiliary-source comparisons recur at the original sources. Re-establish the frame and flip witnesses wherever their types mention a replaced gadget. The frozen terminal relation has 496 directed positive pairs, including 22 incident to at least one of tokens 53, 56 and 79. Those 22 must refer to the new physical token sets. Reuse old lemmas only when their typed terms agree definitionally, or supply an explicit equality transport. Equality of J/Q numbers alone cannot establish equality of physical sides. The abstract rectangle rows and relation masks can be shared once their literal identities and the membership of every physical edge witness are checked.

**Next physical build.** In a fresh derivative project, import the frozen factor and seven default-side modules and generate the extra width-seven proof family with a fresh namespace. Emit the three substitutions, dependent gadget and token proofs, and updated terminal weights. Check the new mass and the same 496 directed physical witnesses through `actualRealisation` and `actualWeights`, then compile the distinct release theorem and audit its axioms. The current preparation command assumes one book per width and cannot perform this adaptation by exchanging a JSON input alone. No physical build for this adapter was run as part of this source inspection. [Current preparation implementation](../../synth/kernel700/prepare_physical.py)
