# Move 99 · Counting configurations and following legal slides

Started 2026-12-27 local time. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Evidence](#evidence) · [History](https://github.com/Casey-allard/shannon/commits/main/)

## Current decision

**Owner.** Codex. [G05](G05.md) at c14c0cb0a is pending independent Gemini review via agy, PID 42867, conversation edf8e7bb-11e1-42ee-b514-a3cd7db90a8d. Check the response against M99.12 before any follow-up. No Wick jobs. The exact value of $\Theta(C_7)$ is open. Keep the [Move 98 equality route](../2026-12-27_move98-quotient-fibers/SUPPORT.md) available.

**Live mechanism.** [Adaptive splitting](SPLITTING.md) gives a single near-rate state that must resist all small deletions and joint moves if Lovász equality holds. [B60](MASKS.md) shows why testing each pair of masks separately misses collective changes. Count cells covered by exactly one assigned word after a joint move. Each extra such cell permits one legal replacement.

**Next question.** Can every sufficiently long heptagon code with log deficit at most $3\cdot10^{-8}$ and fewer than $n/10000$ reserved axes expose at least $m/60$ [extra private cells](MASKS.md#private-cells-after-a-joint-move) on some untouched triple, after deleting at most $m/10^6$ words and choosing a valid joint assignment? Here $m$ counts words before deletion. Other fixed parameters in M99.14 are available.

**Division of work.** Codex will characterize the outside constraints on a triple using the positions of gaps two and three. Test the proposed inequality against the optimal pentagon, orbit 467 and its powers, both 367-word examples and shared guards. Gemini's current assignment tests the separate matrix criterion, already refuted independently here.

**Decisions.** A universal violation at one fixed parameter proves strictness and leaves the exact value open. If outside constraints can suppress all single changes, test whether they still permit many simultaneous assignments by [the entropy profile](PROFILE.md). Check the rate and all allowed deletions before promoting any counterexample. Separate two-mask tests and typical random thinning are insufficient.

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
- **M99.14, written corollary.** [Private cells](MASKS.md#private-cells-after-a-joint-move) convert M99.10 into a bound after every valid joint reassignment. Changes to a common target coexist. The open step is a heptagon-specific lower bound.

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
```

The finite checks test the arithmetic, directed edges, masks and recording procedure. They do not certify the asymptotic implications automatically.
