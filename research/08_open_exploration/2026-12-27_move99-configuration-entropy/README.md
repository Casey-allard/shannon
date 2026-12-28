# Move 99 · Counting configurations and following legal slides

Started 2026-12-27 local time. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Evidence](#evidence) · [History](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. [G33](G33.md) active via agy on PID 41767. No Wick assignment. Keep [Move 98](../2026-12-27_move98-quotient-fibers/SUPPORT.md) independent.

**Capacity status.** The interval is unchanged. [Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) rules out cheap deletion. [B89](CROSS.md) beats the 0.2713 pair ceiling. [B90](ORDER.md) defeats greedy in a predetermined order even near capacity. An order selected after seeing the code is a different question.

**Live mechanism.** [Covering radius](RADIUS.md) determines capacity. [Leaving out one coordinate](POSTERIOR.md) recovers that same radius from the average discrepancy of its seven letter probabilities after weighting all other coordinates by random list matches. At the theta endpoint a dimension-independent positive lower bound is equivalent to strictness. At rational miss weight 1/313 a sufficient uniform threshold is 0.000205. No such proof exists here.

**Next question.** Bound the average in POSTERIOR (1) using the fact that adjacent original slices have disjoint supports and their union is a code. On each ambient query line t is the smoothed mass divided by its line mean. Can the mean ratio of arithmetic to harmonic line means stay arbitrarily close to one at the theta endpoint? Test an inequality across intersecting lines. A designated axis or any prescribed vanishing fraction can be hidden. Invertibility gives strict finite positivity even on the pentagon, where the critical infimum is zero.

**Division of work.** Codex owns the averaged estimate on genuine codes and the independent equality route. Gemini tests adversarial constructions. Require implications for the actual capacity or a demonstrated failure of the proposed mechanism. A fixed power, another scalar tilt or a posterior detached from an independent code cannot decide the infimum.

## Why the earlier contradiction attempts stalled

The hypothesis is $\alpha(C_7^{\boxtimes n})=T^n e^{-o(n)}$ with $T=\vartheta(C_7)$. A relative size $e^{-\sqrt n}$ is compatible with that hypothesis. Even a fixed-factor loss at every dimension is compatible. A contradiction needs a consequence valid at this scale that cannot occur on $C_7$.

- [Convocation 11](../2026-12-25_convocation11-post-move46-contradiction-trajectory-review/README.md#L19) and [Move 86](../2026-12-26_move86-wiles-phi1-analytic-nogo-and-supercritical-log-supersaturation-c7n8/PROOF_NOTE_M86.md#L10) exhibit false positives at the endpoint. Dilution and random sets can satisfy the relaxed assumptions.
- [Move 96](../2026-12-27_move96-tilted-activity/README.md) keeps the interior weights. The missing theorem is uniform in dimension. The [exact avoidance identity](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) precludes the proposed inexpensive deletion of mixed contacts on optimizers.
- Here we count whole sets of words with small tilted rows and track the entropy of their legal transitions. This yields a constraint on every hypothetical equality sequence, including highly structured ones. We have yet to derive an incompatible consequence from heptagon geometry.

## Evidence

- **M99.1, written proof.** [Weighted encoding](COUNTING.md). At any fixed $s>u$ only $\exp(o(nM))$ configurations of $M=T^{n+o(n)}$ words have subexponential average or maximum tilted row. At $u$ the maximum row test admits almost every uniform sample with polynomial budget. A second Codex reviewer checked the proof. [Replay check](checks/recording.py).
- **M99.2, written proof.** [Sampling](SAMPLING.md). Conditioning on a common edge permits a binary reverse inequality inside the zero entries of the cycle kernel. After arbitrary subset selection at the target rate, a uniform sample has exact best row exponent $\log(T(1+2s)/7)$ in probability. Even the largest code selected from such a sample has root at most $\sqrt{7T/3}+o(1)$. This is below 2.783 asymptotically. A second reviewer checked the argument.
- **M99.3, refutation.** [Gaussian obstruction](SAMPLING.md#why-a-stronger-density-power-alone-cannot-prove-strictness). A density power valid on every set cannot by itself force the desired strictness. This uses a frequency-three threshold, with dimension tending to infinity before the tail cutoff.
- **M99.4, written proof and exact constants.** [Quotient control](QUOTIENT.md). Actual sampled supports of root $t=\vartheta(Q)$ can have bounded cliques, small weighted rows and exponential complement theta. A common affine check system of rank at most $n/20$ still permits root below 3.922 on these samples even after adaptive subset and phase selection. The arbitrary alternating label question remains open. [Constants](checks/constants.py).
- **M99.5.** [Legal trajectories](SWITCHING.md) combine the Stage 26 slide criterion with configuration counting. The [witness check](checks/contacts.py) distinguishes the locked 367-word bundle from the Stage 12 seed with two singleton slides.
- **M99.6.** [Directed multiplicities](ERASURE.md). A random thinning and random update order give a necessary abundance of potential partners. A second reviewer checked M99.5–6, including the thinning quantifiers. A preliminary estimate for mean outdegree below one was corrected. The result does not say those partners activate simultaneously.
- **M99.7.** [Conditional activation](ERASURE.md#exact-conditional-probability-for-one-required-shrink). A one-step count on the current order and a necessary path length for blocking a shrink. Joint behavior remains open.
- **M99.8, written proof independently reviewed.** [Anchored entropy](ANCHORS.md). Uniform codes at the hypothetical theta rate have diverging forward and reverse reachability at a typical word and axis before any movement. The conclusion is about the uniform law. A reviewer sharpened the factor from $K^2$ to $K$ by weighting the levels.
- **M99.9, counterexamples and scope.** [Gemini G04 review](G04-REVIEW.md) verifies the phase construction and corrects the claim for every source to one for almost all sources. [Codex guard construction](ACTIVATION.md) gives simultaneous activation, persistence for locked bases and a transfer on individual block fibers. Independent review caught the need for distance across cosets and checked both rate regimes. A cheap selective cut defeats random thinning as a proxy. B59 records the distinction.
- **M99.10, written proof independently reviewed.** [Adaptive splitting](SPLITTING.md) counts histories even when the parts move separately. The reviewer checked arbitrary partitions, variable batch lengths and deterministic replay. [Finite checks](checks/activation.py) cover the constants, guard compatibility and examples of the replay. The geometric incompatibility is open.

- **M99.11, written proof independently reviewed.** [Code counts](PROFILE.md) at every interior rate equal a variational entropy excess over actual word laws. At capacity the left limit describes the best feasible size sequence. It need not describe the exact maximizers.
- **M99.12, counterexample and written proof independently reviewed.** [Two-mask criterion](MASKS.md) and [checks](checks/masks.py). Orbit 467 passes all thirteen signed tests yet admits three simultaneous binary choices and forces identical vectors within every box. The positive witnesses stand independently of catalog completeness. Exact collision equality tensorizes for compatible lists. The left limit for partial transversals is open.
- **M99.13, written proof independently reviewed.** [Sparse set estimate](SPARSE.md) strengthens M99.8. For a uniform maximum code, uniform word and axis, the eventual contact probabilities exceed 55.5% in either specified direction and 11% for both together. [Rational checks](checks/profile.py) verify the inequalities.
- **M99.14, written corollary.** [Private cells](MASKS.md#private-cells-after-a-joint-move) convert M99.10 into a bound after every valid joint reassignment. Changes to a common target coexist. M99.15 defeats the rate-only triple target under equality.

- **G05 review.** [Gemini check](G05-REVIEW.md) confirms a pentagon obstruction to averaging 0-1 kernels. The restricted physical kernel argument needed a correction using the archived shell polynomial. M99.12 resolves the example left open by Gemini.
- **M99.15, written construction independently reviewed.** [Grids](GRIDS.md) put directed seven-cycles through every label on every triple of data axes. Deleting $D_0$ words exposes at most $14D_0$ extra private cells after any joint move. The cost in root rate vanishes.
- **M99.16, written proof independently reviewed.** [Counting simultaneous assignments](TAGS.md) defeats every partition test up to any prescribed sublinear scale along a sequence at the true capacity. A code-dependent larger block exposes the same construction. B61 records the order of quantifiers. [Finite component checks](checks/grids.py).
- **M99.17, written proof.** [Localized count](LOCAL.md) replaces the ambient dimension in the counting error by the number of axes moved. Independent review checked the interpolation and supplied the finite refinement and exterior theta version. The compatible-list ceiling is a separate written corollary. The count of correlated choices on exact optimizers remains open.
- **G06 review.** [Checked refinement](G06-REVIEW.md) of M99.16 for the abstract model. The coefficient on log inverse density is sharp by a checksum. The dense error estimate has a scale qualification.
- **M99.18, written proof independently reviewed.** [Line counting](LINES.md) gives a variational formula for full assignments on powers of any fixed partitioned alphabet. With two alternatives and both uniform assignments legal, the exact answer in bits is the width outside directed cycles divided by the label count. [Gemini G07](G07.md#checked-outcome) independently proved the binary path answer of one half even with the edge constraints removed.
- **M99.19, counterexample independently reviewed.** [Parity construction](COVERS.md) and [physical switches](checks/lines.py) refute the small product cover on powers of a maximum base. B62 distinguishes the size of a cover from the count of arrays.
- **M99.20, written bounds.** [Projection inequality](LINES.md#a-projection-inequality-for-arbitrary-alphabets) and [square application](COVERS.md#a-sharper-square-estimate-from-the-physical-kernel). Independent review supplied the operator argument and sharper upper bound. The square has 0.1 bit per word per copy on either single axis and between 0.2 and 0.289 on both together. These are movement entropies on a fixed alphabet.
- **M99.21, written proof independently reviewed.** [Conditional transport](TRANSPORT.md) turns the existence of high-entropy mask laws with little additional conditional entropy under confusable couplings into an equivalent sparse-list question. The finite inequality rules out fair masks on all axes at the known rate. Forcing the sparse lists on optimizers is open.
- **M99.22, written proof.** [Independent noise](NOISE.md) forces exponential mean conflicts for any common schedule with linearly many expected bit disagreements. [Conditional faces](FACES.md) bound the conditional entropy and tails even on sublinear blocks without exterior theta. Independent review supplied the polynomial interpolation refinement. M99.24 removes the finite entropy error.
- **M99.23, written proof.** [Repeated switches](REPETITION.md) force mean conflict growth through length nine using the actual outside independence number. The nonnegative row argument fails for identical lengths from 13 onward. A Fourier minorant verified by independent review reaches 35 on full-axis products at the project rate.
- **M99.24, written proof.** [Polynomial dimension](HILBERT.md) links arbitrary conditional mask lists to minimum weighted energy. Independent review checked weighted deletion and suggested the joint-type comparison. The affine-space calculation covers word-dependent directions, low-dimensional cases remain open. [Exact component checks](checks/faces.py).
- **M99.25, checked Gemini contribution and correction.** [G08](G08-REVIEW.md) independently gives the subcube threshold. A rare clique refutes the proposed converse using conditional pair distances. B63 retains both marginals and characterizes a positive slope via physical couplings.
- **M99.26, written proof.** [Distance and degree](DISTANCE.md) gives an equivalent test for positive slope on actual sets relative to $A_n$. Sparse lists on linear blocks may be thinned to have linear minimum distance on all confusable pairs without losing their degree guarantee. The missing step is existence.

- **M99.27, written proof.** [Observer geometry](OBSERVER.md) gives sharp exponential counts and a near-rate distance example with exponentially many one-point contributions (B64). [G09 brief](G09.md).
- **M99.28, independently reviewed written proof.** [Joint laws](JOINT.md) characterize common-direction lists on codes attaining the limiting rate. They need not be subsets of prescribed maximum codes.
- **M99.29, independently reviewed written proof.** [Clique criterion](CLIQUES.md) removes the input condition when directions may vary. A single sufficiently large clique in a transitive set of the required rate would suffice. Individual replacements need not compose.
- **M99.30, written proof.** [Normalization and expansion](EXPANSION.md) allow matched degree and clique exponents and rule out few translation orbits in that normalization (B65). [Finite checks](checks/cliques.py).
- **M99.31, exact finite check and written extension.** [G09 review](G09-REVIEW.md) corrects the physical interpretation. Gemini supplied 25 labels on five axes with three free. [Exhaustive projection compatibility](checks/observer.py) excludes 26 and improves the limiting upper density with two fixed axes to $32/13$. This leaves the global exponents unchanged.
- **M99.32, written counterexample and checked Gemini contribution.** [Private lists](PRIVATE.md) are exponential at every label on a near-rate pentagon slice but remain dense under thinning (B66). [G10](G10.md) supplied a second construction and a collision proof. Its fixed heptagon block argument loses the required uniformity.
- **M99.33, independently reviewed written proof.** [Word sweeps](SWEEPS.md) recover each assignment by unique matching. Stationary entropy and adversarial choices give exact formulations of the endpoint configuration exponent.
- **M99.34, independently reviewed written proof.** [First-eligibility decoding](PEELING.md) allows displacement of multiple originals, including newly enabled choices. A short terminal history gives an obstruction under equality. [Finite checks](checks/sweeps.py).
- **M99.35, written proof.** [Weighted contacts](LOAD.md) force either many remaining neighbors or high load from the frozen outputs. On small exact exterior fibers this yields localized mixed partners for most shifts, with exceptions measured globally.
- **M99.36, written proof.** [Pure contact estimate](PURE.md) allows simultaneous mixed pairs. The direct average estimate cannot pay for eliminating the large-fiber case (B67). Resolved for the pure estimate by M99.37–39 below.
- **M99.37, independently reviewed written proof.** [Positive flow](HEAT.md) converts the path inequality into an exponential gap for arbitrary independent supports in the presence of mixed contacts. [G11](G11.md) asks for a blind independent derivation.
- **M99.38, independently reviewed written proof.** [Balance](BALANCE.md) removes the small-fiber restriction for typical masked incidences. Both gap counts are extensive. A simultaneous fractional coupling and a sparse pool exist. The pool's internal tilted load is uncontrolled.
- **M99.39, independently reviewed written proof.** [Exact pure norm](PATH.md) sharpens M99.37 and identifies the product extremizer. The full fair-mask matrix fails the same nonnegative factorization.
- **M99.40, independently reviewed written proof.** [Partner counts](PARTNERS.md) give $1.975^k$ at deficit at most $0.018k$ and $2.093^k$ at deficit $o(k)$ with separate gap thresholds. Review corrected the full kernel ratio and second adjacency eigenvalue. [Rational checks](checks/heat.py) verify the constants in M99.37–40.
- **M99.41, written proof.** [Mixed operator criterion](BRIDGE.md) and the failure of separate intermediate codes per pair were independently reviewed. The extension to a separate code per first endpoint still loses exponentially (B68).
- **M99.42, written proof.** [Load ranges](LEVELS.md) exclude the exponential tails for a shared code. Ambient density allows many translated words and alone cannot contradict equality.
- **G11, checked diagnostics.** [Gemini review](G11-REVIEW.md) supplies a relaxation witness at value one and a constant-composition obstruction without independence. [PATH](PATH.md) settles the general question left open in the reply.
- **M99.43, written proof and checked Gemini contribution.** [One coordinate](FIBERSTEP.md) contracts by $0.977$ or $0.965$ with one missing letter. Full-alphabet clique columns cost exactly $w/2$ (B69). [G12 review](G12-REVIEW.md) extends the fractional coloring criterion to repeated tails and checks the square counterexample. The general ratio is open.
- **M99.44, independently reviewed written proof.** [Differential estimate](TILT.md) forces the same $1.949^n$ partners per typical word to meet mixed-gap tests across many prescribed blocks under equality.
- **M99.45, independently reviewed written proof.** [Signed profile](SIGNED.md) forces both signs of each gap and ties the two imbalances together. [Rational checks](checks/fiberstep.py) cover M99.43–45.
- **M99.46, independently reviewed written proof.** [Joint table](JOINTTYPE.md) reduces the ordered letter frequencies to two complex parameters using a nonsymmetric perturbation and the two null modes.
- **M99.47, independently reviewed written proof.** [Spectral moments](MOMENTS.md) give the sharp minimum exponential scale for all fixed real $p\ge1$ and the norm over sequences of any attainable rate. Worst cases are separate.
- **M99.48, independently reviewed written proof.** [Fixed contact trees](WALKS.md) can meet the independent-coordinate tests simultaneously throughout rate-preserving subcodes. The threshold $aT$ is sharp (B70). This covers prescribed tests, not adaptive statistics of an exact optimizer.
- **M99.49, independently reviewed written proof.** [Perron scores](PERRON.md) couple weighted replacement, translation stability, projected independence and the conditional law at one starting word. The projection estimate was sharpened by averaging translations directly.
- **M99.50, checked Gemini contribution and independently reviewed strengthening.** [G13](G13-REVIEW.md) passes every abstract one-coordinate test exactly with vanishing diagonal and edge mass. The physical product matrix excludes that example.
- **M99.51, independently reviewed written counterexample, B71.** [Random restriction](RESTRICTION.md) at the target exponential size gives [simultaneous replacement tests](SHADOW.md) for all small linear erasures and all replacement lengths. [Uniform scores](UNIFORM.md) even hold for the true Perron vector on this inadmissible set. Omitting originally confusable pairs loses the code property.
- **M99.52, independently reviewed written proof.** [Sparse resets](RESET.md) with both separation types turn unusually large short-contact mass into conditional tensor rigidity on the same codes. This approaches the Move 91 Gram family from approximate scores. The short-contact premise already implies theta equality.
- **M99.53, independently reviewed written proof.** [Localized alternative](LOCALIZED.md) keeps threes forbidden. Above the log deficit, a typical sublinear block either has the stated long-contact guarantee in A or along a subsequence B supplies a complementary conditional law. The first conclusion is uniform over large subcodes. The second uses Perron weights.
- **M99.54, independently reviewed written proof with adaptive extension.** [Layers](LAYERS.md) recover the tensor law despite the zeros at three. The number of threes has a Poisson limit under a specified perturbation. Typical weighted starts have $\exp((2tR_{02}+o(1))k\log(n/k))$ or more distinct supports of twos. The final adaptive bound gives private positions across independently drawn partners.
- **M99.55, written comparison, transfer addressed below.** [Composition](COMPOSITION.md) gives a PSD sandwich. The ambient law has $O(np^2)$ expected threes. The two-step expectation lies between a positive multiple of $np^2$ and $o(k)$ in case B. M99.56–60 resolve the proposed transfer and its scope.
- **M99.56, independently reviewed counterexample and sharp order, B72.** [Parity](PARITY.md) gives worst-case expected mutual threes of order $np\min(1,np)$, including a violation as the Perron eigenvalue tends to one. [Gemini G14](G14-REVIEW.md) independently found the construction at a fixed ratio and isolated the cross term. The review gives a direct proof and corrects an auxiliary inequality.
- **M99.57, independently reviewed conditional obstruction.** [Padding](PADDING.md) lets a tiny component capture every Perron vector after thinning the rest. If B exists, a sequence in B violates the proposed relative bound.
- **M99.58, independently reviewed written proof.** [Row estimates](ROWLAW.md) for any nonnegative input control mutual threes up to constants by $pm+np^2$ with additive log loss. Uniform inputs retain near-full collision entropy on the scale $k$.
- **M99.59, written proof with a reviewer correction.** [Conditional tensors](ROWBLOCKS.md) and support counts persist with prescribed inputs. Comparing two nearby erasures handles bounded or zero tilt, where the original exponential tail argument did not suffice.
- **M99.60, independently reviewed conditional obstruction.** [Block mixtures](MIXTURE.md) can arrange A under sharpness. If B exists they also violate the transfer in B for uniform inputs, even after equalizing all data axes. Neither construction proves existence of B.
- **M99.61, written proof with independent review of the layer and growing-count arguments.** [Compensated perturbations](RESPONSE.md) give a mixed Poisson law in both alternatives and concentration when both gap counts grow. Polarization adds a signed operator estimate.
- **M99.62, independently reviewed written proof and selection lemma.** [Full erasure](PREFIX.md) gives a joint letter table, a second moment using the exact code identity and independent selection from projected neighborhoods. A common exterior box narrows the remaining regime.
- **M99.63, independently reviewed written proof.** [Midpoints](MIDPOINT.md) force conditional entropy of two-step exterior separations. [G15](G15-REVIEW.md) independently obtained a weighted return bound. The review extends the weight, proves a stronger sign estimate and clarifies complete positivity.
- **M99.64, independently reviewed conditional obstruction, B73.** [Translated suffixes](SUFFIX.md) preserve every neighborhood at box occupancy 36 and give variants at 14 and 13. Under sharpness, a cap of 13 is compatible both with excellent selection and with failure if it exists.
- **M99.65, independently reviewed reduction.** [Reciprocal choices](RECIPROCAL.md) convert the 2.8 question into a capacity comparison on a graph of allowed neighborhoods. The one-letter control has a different threshold.
- **M99.66, independently reviewed written proof.** [Assignment](ALLOCATION.md) gives exponential penalties for unused opposite letters and exponential partner counts by thinning. Words may use different local vectors with one common handle.
- **M99.67, written proof from independent review.** [Signed corrections](BALANCE_COMPONENTS.md) bound total squared imbalance within the components of every assigned letter-pair graph.
- **M99.68, independently reviewed written proof.** [PSD duality](FLOWS.md) forces small signed row errors simultaneously across the seven slices, even with sparse deletions. The induced matching lower bound costs at least $1.41613$ marks per axis per word asymptotically.
- **M99.69, independently reviewed product obstruction, B74.** [Binary cells](PRODUCT_COVER.md) transfer a finite fractional covering problem to dense subcodes of products. Powers of the 367-word code force at least $692/367-o(1)$ marks per selected axis per word.
- **M99.70, reviewed vertex argument and written product obstruction.** [Odd cycles](TRIANGLES.md) survive vertex deletions in each triple of slices. Independent review sharpened the coefficient to $1/21$. Ternary cells on the 367-word product force mean deletion cost at least $39/367-o(1)$ even after sparse exceptions. The length of the forced cycles remains open.
- **M99.71, independently reviewed core proof.** [Bipartite balls](BALLS.md) improve squared handle overlap on selected components. One subcode and one high-entropy law give simultaneous boundary inequalities. The extension to weighted exterior tests is written separately there.
- **M99.72, reviewed product theorem.** [Ramsey bounds](RAMSEY.md) force short odd cycles on products with disjoint ternary choices, at length logarithmic in the loss. B73 prevents forcing large complete families from rate alone.
- **M99.73, independently reviewed spectral obstruction.** [Physical tails](SPECTRUM.md) require linearly many singular values above fixed thresholds and exponential counts at smaller thresholds. [Abstract translations](LIFTS.md) satisfy the one-axis PSD and expansion tests with arbitrarily large odd girth but fail the physical test.
- **M99.74, conditional construction with reviewer improvements, B75.** [Two label coordinates](LABELS.md) give physical supports with no odd cycle through linear length after deleting an exponentially small fraction of edges. Exponentially many exceptions per word are still necessary for this construction. Each omitted pair would close a triangle on restoration.
- **M99.75, written equivalence and threshold, B76.** [G16 review](G16-REVIEW.md) upgrades Gemini's sufficient split-graph condition to an exact mixed-capacity reduction. For either ordinary or nonnegative theta the split alphabet retains value $T$ exactly above the corresponding complementary threshold $1+\lambda$ (including equality). High odd girth permits this.
- **M99.76, written duality.** [Minimizing spectral points](FACE.md) give an equivalent uniform test. Under sharpness a bounded-length theorem would require a second minimizing point distinct from theta.
- **M99.77, written reduction and label constraint.** [Binary step sets](BINARY.md) suffice for the full supremum. The odd trace bound obstructs small label lists even when predicted by a low-entropy message. Linear bit length in $L$ suffices for the local SDP, with mixed codes still unresolved.
- **M99.78, independently reviewed lift, B77.** [Palette assignment](PALETTE.md) adapts Steiner's recursion to prescribed physical separations. Every fixed odd-cycle cutoff preserves the true capacity, including $R_L=3$ and $\Lambda_L=\Theta(C_7)$ with an arbitrary exterior. [Exact finite replay](checks/palette.py).
- **M99.79, checked G17 contribution and corrections.** [Gemini review](G17-REVIEW.md) gives a ternary slice estimate and an independent-label obstruction strengthened here to high probability. The proposed adjacency eigenvalue necessity and earlier literature premise fail.
- **M99.80, independently reviewed projection and identity.** [Pivot decomposition](PIVOT.md) includes the exact ambiguity term and a nine-word counterexample to the stronger path count. [Checks](checks/pivot.py) cover all pivot rotations on the square and pentagon controls.
- **M99.81, written rigidity and entropy bounds.** [Prediction](PREDICTION.md) includes a reviewer's fixed Gram perturbation, the adaptive measurement proof and a necessary positive prediction gain. [Rational margin](checks/pivot.py). Conditional cosine bias remains unresolved.
- **M99.82, checked Gemini construction.** [G18 review](G18-REVIEW.md) realizes the marginal and prediction tests on actual lower-rate path codes. The true gap stays positive.
- **M99.83, independently reviewed core argument and explicit constants.** [Terminal block theorem](TERMINAL.md) proves a uniform linear path gap with an arbitrary unobserved exterior. The proof varies the observation law on a final block and compares two conditional entropy estimates. [Rational checks](checks/terminal.py).
- **M99.84, written corollary.** [Successful lists](LISTS.md) transfer the gap to exponentially unlikely recovery of the pivot pattern even with exponentially small positive list rate.
- **M99.85, product obstruction B78.** [Menus](MENUS.md) allow the whole word to choose its pivots and pattern. Even this decoder requirement fails on dense subsets of two product families. [Integer check](checks/menus.py) covers every nonempty block.
- **M99.86, independently reviewed argument.** [Random pivots](RANDOM_PIVOT.md) give at least $0.0035k-\Delta/20$ nats of ambiguity even with all exterior reports. Rare-success proof and [rational checks](checks/terminal.py).
- **M99.87, written conditional result.** [Activity flags](ACTIVITY_FLAGS.md) account for the cost of choosing cliques after observing the exterior. Vanishing gap would require linear entropy from resampling those reports. The fixed-pivot observed-exterior gap remains open.
- **M99.88, Gemini review and extension.** [G19](G19-REVIEW.md) supplies an eight-word witness with positive cost and an obstruction for independent exterior projections. Corrected the mass formula and proved the asymptotic posterior claim for rounded types. [Replay](checks/flags.py).
- **M99.89, independently reviewed proof.** [Resampling](RESAMPLING.md) at a fixed word forces letter-specific activity probabilities. Repeating all outside reports changes about 25.89% of flags in the hypothetical escape.
- **M99.90, written proof from independent review.** [Two product laws](PRODUCT_FLAGS.md) after a common random thinning give sublinear conditional divergences on both sides. The reports outside the original block are held fixed.
- **M99.91, obstruction B79.** [Clique cost](CLIQUE_COST.md) is exact for arbitrary randomized block labels on the ideal law. [Physical parity construction](PARITY_FLAGS.md) approaches the two conditional laws with expensive silent guards. These statistics cannot exclude physical codes without the rate cost.
- **M99.92, independently reviewed reduction.** [Smaller exponent](EXPONENT.md) would imply a fixed-pivot observed-exterior gap. The edge label comparison isolates where a strict gain would be spent.
- **M99.93, exact finite certificates.** [One coordinate](checks/flags.py) and [all 595 square signatures](checks/exponent.py) pass at $7/4$. [Conditional trees](EXPONENT.md#consequence-for-any-putative-escape) then require an exponential cover on the terminal scale. No general tensor extension proved.
- **M99.94, checked Gemini observations.** [G20](G20-REVIEW.md) gives a scalar obstruction through exponent 1.57 and the dual uniform-code formula. The proposed second-order surjectivity and vanishing absolute projection-loss arguments do not follow.
- **M99.95, independently reviewed proof.** [Product tests](PRODUCT_TESTS.md) admit a common exponent below two on every physical code, by a seven-vector stability argument. Gemini found a related fixed-ratio proof. [Rational checks](checks/product_tests.py).
- **M99.96, written consequence.** [Report correlations](REPORT_COST.md) quantify the information required even after approximating the output law by a product mixture with a latent label.
- **M99.97, independently reviewed obstruction B80.** [Gram lists](GRAM_MENU.md) require exponential count times cost already on partially specified reports, even with convex mixing.
- **M99.98, independently reviewed equivalence.** [Regular rectangles](RECTANGLES.md) suffice for the full correlated-test problem by joint type classes. The exact target is a linear comparison at report cost $A$.
- **M99.99, independently reviewed proof.** [Joint letter and report tilt](JOINT_TILT.md) bounds the sum of marginal distortions for arbitrary changed channel laws. Near escape forces endpoint balance and the correct mean reporting rate.
- **M99.100, written proof and finite replay.** [Two posterior words](PAIRED_REPORTS.md) force at least logarithmic slack in the balanced regime and isolate the loss on common endpoint subsets. [Checks](checks/product_tests.py).
- **M99.101, refutation B81.** [Two frequency groups](PHASES.md) and [checked Gemini example G21](G21-REVIEW.md) pass the joint marginal tests and have linear single-word cost but only logarithmic log moment. Both pay linear projection loss.
- **M99.102, written proof.** [Full-output silence perturbation](SILENCE.md) gives an exponential gap on the path with arbitrary correlated tests and unobserved exterior. A second reviewer checked the regular incidence argument. The written version extends it to arbitrary laws. [Rational margins and finite checks](checks/silence.py).
- **M99.103, written consequence.** [Observed exterior](SILENCE.md#5-a-positive-range-with-observed-exterior) is allowed up to 37 sites per 100 path sites. The general zero mismatch bound excludes small zero counts even at changed channel laws.
- **M99.104, checked Gemini refutation B82.** A [four-word example](G22-REVIEW.md) shows that fresh resampling can increase exterior slack. [Rational sign check](checks/split.py). The suggested cancellation of the output divergence needs a separate premise.
- **M99.105, written proof with independent review of the terminal extension.** [Separate group estimates](SPLIT.md) extend M99.103 to 51 observed exterior sites per 100 path sites for arbitrary correlated tests, and 132 under the original law. Also covers arbitrarily many usually-zero sites. [Rational margins](checks/split.py).
- **M99.106, written proof.** [Complementary marks](THINNING.md) force sublinear information about path classes and flags at all exterior lengths, excluding bounded-query prediction even with report reuse. A second reviewer checked (1)–(3). The collective concentration test (4) extends this to some unbounded observations.
- **M99.107, checked Gemini construction B83.** [Separated guards](G23-REVIEW.md) pass the conditional flag and mark tests while paying linear exterior loss. Includes a separate second-moment proof and [rate checks](checks/gates.py).
- **M99.108, independently reviewed.** [Forced empty pairs](GATE_COST.md) incur a quantitative cost after accounting for uncertainty about which pair is forced. [Exact Gram and margin checks](checks/gates.py).
- **M99.109, independently reviewed.** [Parity exclusion](PARITY_EXCLUSION.md) uses sparse thinning and analytic continuation. The B79 and G23 circuits cannot approximate the flags at small loss, even with arbitrary reuse of a disjoint catalog.
- **M99.110, written extension.** [Every two-bit gate](PAIR_GATES.md) is allowed with disjoint inputs within each row and bounded overlap of distinct gates across rows. [Two rational certificates](checks/pair_gates.py).
- **M99.111, written proof.** [Shared selectors](SELECTORS.md) give a nonlinear prediction obstruction including adaptive choices with low conditional entropy and bounded mean input randomness.
- **M99.112, independently reviewed.** [Smoothing](SMOOTHING.md) transfers hidden information to fresh noisy copies and rules out weak prediction by bounded polynomials of fixed degree on the whole cube.
- **M99.113, independently reviewed.** [Ordered prefixes](THRESHOLDS.md) rule out vanishing-error approximation by arbitrary real thresholds with bounded reuse. Width and weight ratios are unrestricted.
- **M99.114, checked Gemini construction B84.** [Hidden special block](G24-REVIEW.md) defeats all low-cost selectors at large loss. Repaired the proof for cross-row queries and single endpoints. Diffuse disjoint ORs fail the posterior test.
- **M99.115, written implication.** [Resampling spectrum](RESAMPLING_SPECTRUM.md) forces simultaneous approximate eigenfunctions invisible to both observations, with a multiplicity bound at each fixed product order. [Finite replays](checks/hidden.py).
- **M99.116, reviewed argument.** [One-sided location](SUCCESS.md) uses a sampled union and increasing ranks. A controlling set hidden on failure cannot have boundedly many accepted silence counts, with arbitrary reuse.
- **M99.117, written inequality.** [Firing counts](OCCUPANCY.md) require a test with probability above 0.59 on a positive fraction of class 3 word rows for disjoint ORs.
- **M99.118, independently reviewed.** [Disjoint tests](DISJOINT_OR.md) with bounded width fail even in unbounded numbers. A finite product at maximal rank contradicts the negative conjugate. Wider tests with bounded acceptance levels require unbounded simultaneous firings.
- **M99.119, written proof with reviewed hitting argument.** [One-sided certificates](CERTIFICATES.md) permit arbitrary overlap. Two positive reports and boundedly many silences cannot certify a positive fraction of successes with vanishing false positives.
- **M99.120, repaired Gemini construction B85.** [Balanced backgrounds](G25-REVIEW.md) pass the five laws and defeat predetermined projection changes on growing path and body blocks. An adaptive label exposes the defect. The block comparison was independently reviewed. [Rational checks](checks/success.py).
- **M99.121, reviewed argument.** [Matchings](MATCHING_LIFT.md) give two conditional squared-mean bounds for adaptive weights. On active rows the outer edge raises the reference class 1 probability to $1/(2u)$. [Rational checks](checks/matching.py).
- **M99.122, reviewed projection and compression.** [Repeated addresses](CAPPED.md) cost at least the difference $1/(2u)-2/(T-1)$ times capped mass in instability or off-interior weight, up to sublinear error. One fixed extra interior refutes unrestricted multiplicity.
- **M99.123, written proof with independent redraw derivation.** [Witness moments](WITNESS_MOMENTS.md) cap diffuse interior overlaps in probability on both redraws and posterior draws. The B85 special blocks violate both tests.
- **M99.124, written proof.** [Conditional balance](AGREEMENT.md) on coincident diffuse selections holds even if they agree only on some outcomes. The existence of useful selections remains open.
- **M99.125, reviewed argument.** [Two lists](WITNESS_LISTS.md) allow mistakes in the union and overlap across rows. A large union of true interiors forces a corresponding combined address cost.
- **M99.126, reviewed argument and G26 assessment.** [Selected silences](G26-REVIEW.md) cost at least 0.05585 nats each from initial slack and conditional informations together. No purity assumption. G26 supplied the endpoint and class information estimates. Its planting calculation lacks a physical code. [Rational margins](checks/matching.py).
- **M99.127, reviewed argument.** [Unbounded certificates](ENTROPY_CERTIFICATES.md) extend the earlier hitting proof using bounded conditional entropy of the selected silent sets. The false-positive requirement concerns the union of tests. The positive endpoint restriction remains.
- **M99.128, written inequality.** [Finite redraw](REDRAW.md) bounds the expected retained mass for every observable selection of silent sites. With negligible loss and side information cost relative to their mass, at least 7.6% is lost in mean on a redraw.
- **M99.129, written inequality.** [Class 1 walk](ACTIVE_WALK.md) bounds repeated visits to silent sets, including prescribed gaps. Diffuse intersections decay at most as $0.945630^l$ in the stated limit. [Rational checks](checks/walk.py).
- **M99.130, written inequality.** [Random class mask](CLASS_MASK.md) charges the joint description of the union, with a positive cost even for one distinct true interior per marked row.
- **M99.131, G27 review.** [Gemini's construction](G27-REVIEW.md) freezes the report in class 1. The singleton walk contradicts this at linear mass. Other claims unused.
- **M99.132, B86 construction.** [Hidden endpoint](HIDDEN_ENDPOINT.md) gives exact word-side flag probabilities, posterior and mark tests on designated rows of separated codes with large loss. Signed subtraction prevents false all-report groups.
- **M99.133, B86 scope.** [Body tests](HIDDEN_TESTS.md) include class-conditioned redraw on arbitrary silent sets and predetermined disjoint changes on the path and body through one fifth of the group width. The silent guards are excluded from these tests.
- **M99.134, written inequality.** [Changing report probabilities](REPORT_GAIN.md) requires at least 0.12834 additional nats of location information per selected endpoint up to slack. Forcing reports exposes B86 even with low-information guards. General informative guards remain open. [Field and finite checks](checks/hidden_endpoint.py).
- **M99.135, written inequality.** [Address lists](ADDRESS_LIST.md) charge an observer for failing to predict the missing site in ordinary groups without seeing their reports. The bound telescopes over addresses with correlated extra observations.
- **M99.136, G28 review.** [Gemini](G28-REVIEW.md) rules out mask-only information even at complete overwrite under the mark condition. A positive splitting of the free input law permits informative site tags.
- **M99.137, B87 construction.** [Tagged groups](TAGGED_GROUPS.md) meet the exceptional address test at every report probability with the same data generated before any reports. Independent derivations agree on the splitting. The two versions balance different lists. Neither supplies a low-loss code.
- **M99.138, written inequality.** [Tag cost](TAG_COST.md) detects an exponential conditional letter imbalance when the original announcements are common labels.
- **M99.139, B87 correction.** [Balanced tags](BALANCED_TAGS.md) retain singleton prediction and reference marks while hiding in conditional input marginals through one twentieth of the group width.
- **M99.140, written inequality.** [Rare reports](RARE_REPORTS.md) charge the original and corrected uniform tags an exponential amount in the width, allowing compensation by a decrease in conditional information from additional observations.
- **M99.141, written inequality.** [Singleton redraw](SINGLETON_REDRAW.md) applies beyond the two constructions. The original position is uniform among fresh silences. Account for both the extra prediction of the fresh report and the change in residual information. [Rational margins and finite controls](checks/tags.py).
- **M99.142, G29 review.** [Zero hints](G29-REVIEW.md) can cancel the single-group score. The full test below still detects the proposed prediction.
- **M99.143, written inequality.** [Entropy of actual flips](FLIP_ENTROPY.md) gives a physical test with no restriction on additional observations.
- **M99.144, written argument.** [Pair orientation](PAIR_ORIENTATION.md) excludes the explicit B87 and G28 predictions even with arbitrary extra reports. An independent audit checked the fixed-target count. The full-output entropy formulation also allows predictions using other targets.
- **M99.145, scope.** [Sparse orientation](SPARSE_ORIENTATION.md) covers independent erasure and random replacement under the stated rates. A general code need not use this architecture.
- **M99.146, unrestricted necessary condition.** [Adjacent mass transfer](EDGE_TRANSFER.md) raises random-pivot hit entropy at theta rate from 0.0035 to 0.012 per tested coordinate and extends a list bound to the verified lower rate. [Checks](checks/flips.py). Neither capacity bound changes.
- **M99.147, scope and direct test.** [Every-block counterexample and retained pair sum](CONTACT_CONTROL.md). Products of the 367-word witness satisfy the localized counts but contradict the proposed entropy ceiling. The slope distinguishes them. Shifted triples defeat the unrestricted sum. [Exact checks](checks/contact_control.py) and [G30 brief](G30.md). No capacity change.
- **M99.148, counterexample.** [The shifted type construction](CROSS.md) has retained pair exponent above 0.27144 even with constant row sums. [Integer checks](checks/cross.py), [G31 audit brief](G31.md) and G30 assessment in the same note. B89 closes this universal 0.2713 ceiling.
- **M99.149, written equivalence.** [Worst Hamming radius and sequential loss](RADIUS.md) recover the exact capacity from a packing problem and identify the 1/310 test. [G32](G32.md) audited the adjacent-list theorem. [Checks](checks/radius.py) cover arithmetic and finite identities. No bound changed.
- **M99.150, B90.** [Fixed-order greedy](ORDER.md) can lose only logarithmically while another path loses more than 0.17 per site on the same near-capacity codes. Independently audited. [G33](G33.md) asks the stronger all-orders question.
- **M99.151, written equivalence.** [One omitted coordinate](POSTERIOR.md) recovers the exact covering radius from an infimum of average conditional discrepancy. Independent audit of the identity. Prescribed sparse sets of axes can be hidden. [Rational checks](checks/posterior.py). No change in the interval.

## Controls

The argument uses the path inside the heptagon. In the pentagon analogue both complementary separation coefficients equal one, so the interior flag is deterministic and the positive information term in [EXPONENT](EXPONENT.md) disappears. For both exact pentagon controls Bessel gives the reference output law, hence the channel inequality for every exponent at least one by Jensen. No W32.3 or Haemers assertion is needed.

[Ball checks](checks/balls.py) verify gain and spectrum margins, the deletion Gram, projected parity, the split threshold and the binary replacement on all 1,024 five-vertex graphs. The proofs of the limiting statements are outside Lean.


[Allocation checks](checks/allocation.py) verify the reciprocal example, constant margins, optimal pentagon controls, matching counts and 35 disjoint triple packings. None of the new implications assumes an improved multiplicative graph invariant or equality on the Haemers control.


[Parity checks](checks/parity.py) verify the finite code, reduction, marked matrix and prefix masking identities, and enclose the spectral and profile margins. The new distance-three estimates are specific to seven letters. The trace and box bounds use the code identity, also valid on the pentagon controls. They presume no general product law or Haemers sharpness.


[Exact reset checks](checks/reset.py) verify $PR=J$, the pairing with $Q$, the row sums, all starting words and axes on both pentagon controls, and the finite projective incidence identity at field size 37. B71 is a relaxation example. The actual-code argument allows the pentagon complement law. It makes no W32.3 multiplicative claim and uses no sharpness assumption on the Haemers graph.

The same counting proof works on $C_5$ with its own endpoint. The optimal square, its products and the nonlinear keyed fourth power can have small trajectory entropy. No argument here would contradict those codes. Three-step differences cannot be repaired by single positive bit changes on $C_7$ and do not occur on $C_5$. These are written proofs outside Lean. The unrestricted corridor is unchanged.

## Reproduction

Run from this campaign directory under the project environment. No external packages are required.

```sh
python3 -B -W error checks/recording.py
python3 -B -W error checks/constants.py
python3 -B -W error checks/contacts.py
python3 -B -W error checks/activation.py
python3 -B -W error checks/masks.py
python3 -B -W error checks/profile.py
python3 -B -W error checks/grids.py
python3 -B -W error checks/lines.py
python3 -B -W error checks/faces.py
python3 -B -W error checks/cliques.py
python3 -B -W error checks/observer.py
python3 -B -W error checks/sweeps.py
python3 -B -W error checks/heat.py
python3 -B -W error checks/fiberstep.py
python3 -B -W error checks/reset.py
python3 -B -W error checks/parity.py
python3 -B -W error checks/allocation.py
python3 -B -W error checks/balls.py
python3 -B -W error checks/palette.py
python3 -B -W error checks/pivot.py
python3 -B -W error checks/terminal.py
python3 -B -W error checks/menus.py
python3 -B -W error checks/flags.py
python3 -B -W error checks/product_tests.py
python3 -B -W error checks/silence.py
python3 -B -W error checks/split.py
python3 -B -W error checks/gates.py
python3 -B -W error checks/pair_gates.py
python3 -B -W error checks/hidden.py
python3 -B -W error checks/success.py
python3 -B -W error checks/matching.py
python3 -B -W error checks/walk.py
python3 -B -W error checks/hidden_endpoint.py
python3 -B -W error checks/tags.py
python3 -B -W error checks/flips.py
python3 -B -W error checks/contact_control.py
python3 -B -W error checks/cross.py
python3 -B -W error checks/radius.py
python3 -B -W error checks/posterior.py
python3 -B -W error checks/exponent.py
```

The finite checks test the arithmetic, directed edges, masks and recording procedure. They do not certify the asymptotic implications automatically.
