# Move 99 · Counting configurations and following legal slides

Started 2026-12-27 local time. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Evidence](#evidence) · [History](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. [G14](G14-REVIEW.md) returned and was checked. No live Gemini or Wick assignment. Preserve [Move 98](../2026-12-27_move98-quotient-fibers/SUPPORT.md) for equality. Both strictness and the exact value remain open.

**Live mechanism.** Count the distinct prefixes of partners whose tails are confusable with one center. [Full erasure](PREFIX.md) on a prescribed block of size $k$ above the log deficit gives at least $(T-o(1))^k$ such prefixes with controlled gap counts at a typical center, where $T=\vartheta(C_7)$. At least $(TQ_{00}-o(1))^k$ can be selected pairwise independent under the equality hypothesis, with $TQ_{00}>2.54$. The same original code supplies every row. [Sparse resets](RESPONSE.md) also control layers of direct pairs in both [contact alternatives](LOCALIZED.md).

**Next question.** For $\Delta=o(k)$, $k=o(n)$ and a prescribed block, is $\alpha(S_x)\ge2.8^k$ for a $1-o(1)$ fraction of starts, with $S_x$ the good prefix support of [M99.62](PREFIX.md) at any fixed small tolerance? This would separate genuine neighborhoods from the [random sample](SAMPLING.md) ceiling below 2.783. A failing row of adequate mass must put exponentially little weight on tails with at most $1.5k$ changes. Use the common physical tails of many centers in that remaining regime. A positive answer calls for a simultaneous constraint across overlapping blocks. If false, identify how exterior choices hide prefix conflicts and test them against [the direct pair law](RESPONSE.md). This threshold alone cannot determine the capacity.

**Division of work.** Codex owns the simultaneous tail argument. Ask Gemini for an adversarial model of the long exterior case, separating a single abstract row from a family of genuine rows. Test the proposed inference on optimal pentagon powers using their own constants. Keep the [support-dependent comparison](G12-REVIEW.md) open.

**Decisions.** [B72](PARITY.md) refutes direct transfer of the ambient two-step estimate. [Block mixtures](MIXTURE.md) preserve the obstruction conditionally in case B even on uniform input. Use [row estimates](ROWLAW.md) when retaining the intermediate codeword. The verified rate corridor is unchanged.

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

## Controls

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
```

The finite checks test the arithmetic, directed edges, masks and recording procedure. They do not certify the asymptotic implications automatically.
