# Move 99 · Counting configurations and following legal slides

Started 2026-12-27 local time. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Evidence](#evidence) · [History](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. [Gemini G10](PRIVATE.md) completed and checked. No live Gemini or Wick assignment. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. Preserve [Move 98](../2026-12-27_move98-quotient-fibers/SUPPORT.md) for equality. Both strictness and the exact value remain open.

**Live mechanism.** [M99.33](SWEEPS.md) characterizes positive endpoint configuration entropy by sustained replacement choices. [M99.34](PEELING.md) gives a quantitative contradiction test relative to the actual maximum $A_n$. At the Lovász rate an exponentially small fraction of changes can reduce the number of legal alternatives at every untouched label below any fixed positive exponent. [M99.35](LOAD.md) even permits substantial conflicts with previously chosen outputs.

**Next question.** Can this loss of choices be forced on the heptagon, or must some label stay flexible in every reachable state? Start with the explicit test in PEELING. From some codes $U$ of size $A_n e^{-o(n)}$, seek a strategy offering $e^{0.1n}$ choices at each of $|U|e^{-0.004n}$ steps, each choice displacing at most $e^{0.003n}$ remaining originals, with mutually independent outputs. These constants would imply a log gap of $0.004$. They are a worked example of the general inequalities, not a required scale. First check supply at the empty history and identify which hypothesis would ensure it persists.

**Division of work.** Codex studies low-multiplicity neighborhoods on actual optimizers and the distinction in LOAD between many residual contacts and weighted coverage by a small set. Separate original pairs with a one outside the moved block from pairs inside one exterior fiber. Test whether the latter can account for suppression after the adaptive choices. Give Gemini a specific competing construction or inequality once this distinction yields a candidate. Check the [pentagon slice](PRIVATE.md) and the [B59 guards](ACTIVATION.md).

**Decisions.** B66 rules out initial private flexibility alone as a graph-independent argument. B67 rules out absorbing all the pure contacts by the current row average and coverage estimates. A failed parameter tuple or fixed block leaves the general test open. Keep [signed cliques](CLIQUES.md) as a stronger sufficient construction and [the unlabeled degree test](DISTANCE.md) separate. A strict gap still requires matching rates to settle the exact value.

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
- **M99.36, written proof.** [Pure contact estimate](PURE.md) allows simultaneous mixed pairs. The direct average estimate cannot pay for eliminating the large-fiber case (B67).

## Controls

The same counting proof works on $C_5$ with its own endpoint. The optimal square, its products and the nonlinear keyed fourth power can have small trajectory entropy. No argument here would contradict those codes. Three-step differences cannot be repaired by single positive bit changes on $C_7$ and do not occur on $C_5$. The method defines no new multiplicative graph invariant, makes no W32.3 complement claim and requires no identification of theta with the capacity of the Haemers graph. These are written proofs outside Lean. The unrestricted corridor is unchanged.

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
```

The finite checks test the arithmetic, directed edges, masks and recording procedure. They do not certify the asymptotic implications automatically.
