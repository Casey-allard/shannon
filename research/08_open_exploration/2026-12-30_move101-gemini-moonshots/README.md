# Move 101 · Gemini moonshots

## Current decision

Codex integrates these parallel attacks into the [live board](../2026-12-28_move100-cross-disciplinary-blackboard/README.md).
All six Gemini sessions and the Opus reviewer returned reports.
The indexed history was split after B134. [Review](phase3_audit/REVIEW.md)
separates the claims from the checks.

Use [exact hard-shift cancellation](phase1_moves/HARD_PHASES.md) with [phase loss](phase1_moves/PHASE_LOSS.md) for the unrestricted
question. At length n put M equal to the nth power of Lovász theta.
The nth root of one plus the minimum loss divided by M tends to
the exact ratio of theta to capacity. A subexponential normalized
loss along an unbounded sequence proves equality. A uniform exponential
loss proves strictness. Neither has been established.

[Prefix noise](phase1_moves/PREFIX_NOISE.md) solves the transcript test and gives a conditional prediction test.
[Mixed roots](phase1_moves/TRIANGULAR_COLORS.md#a-necessary-mixed-root-test-with-many-trees) led to an [exact causal objective](phase1_moves/CAUSAL.md) with capacity as its exponential rate. [Perfect transfer](phase1_moves/DOUBLE.md) is compatible with complete overlap on the available mass. Coloring every pair that separates often on both sides of a cut can cost the full 7/2 base even exponentially close to optimum. [Opposite orders](phase1_moves/BIDIRECTIONAL.md) allow the forward causal maximization at exponent 1/3 to use a single reverse parity tree at full capacity rate. Growth above 3.317 forces [three matchings](phase1_moves/BIDIRECTIONAL.md#forced-matches-with-a-specified-last-difference) of mass above 0.054 each whose last differing suffix letters are 0 and 6. [The three flows alone](phase1_moves/TERMINAL.md) survive at capacity rate with low one-step growth. Retain maximality through the [four middle sets](phase1_moves/TERMINAL.md#exact-optimization-on-the-four-middle-sets). Write K for maximum size with both prediction orders. [Reattaching both symbols on one side](phase1_moves/REATTACH.md) forces a corner larger than 1.456163 times the shorter optimum L at strict records for 3.317. Select records controlling [past and future growth](phase1_moves/REATTACH.md#choosing-records-to-test-longer-competitors). The [combined comparison](phase1_moves/OVERLAP_EXCHANGE.md) forces a core larger than 0.7365555 L and double matches on more than 0.05747 L words of the core or corner. Test whether four-way identities and distinct confusable pairs can supply the required weighted total at all four endpoint orientations with the actual shorter optimum L. Excluding this at all sufficiently large selected records implies capacity at most 3.317. Nested markers realize pure identities at the wrong scale. For the cut alternative seek just one large family on a balanced cut of a maximum code, as quantified in [the extraction test](phase1_moves/DOUBLE.md#every-balanced-cut-can-fail-exponentially-close-to-the-optimum). Ordinary and causal maximizers may differ. Keep [optimal face](phase1_moves/THETA_FACE.md) and [linear parity rules](phase1_moves/SLOPE.md) as independent tests. The [fixed list](phase1_moves/TUPLE_LISTS.md) alternative now needs only [equal-size fibers](phase1_moves/PATH_SPLIT.md), with L = 103 still the first useful threshold. The [infinite source](phase1_moves/SINGULAR_OUTPUT.md) gives a second test using squared prediction deviations given noisy history. For equality seek trial laws with sublinear hard cost
plus the order-infinity channel supremum for the Lovász walk.
A bound b on this sum yields a code of size at least T^n exp(−b).

## Evidence

- [Joint overlap](phase1_moves/OVERLAP_EXCHANGE.md) combines same-length and one-longer competitors to remove the corner split and raise the core threshold from 0.447 L to 0.7365555 L.
- [Hall injections](phase1_moves/OVERLAP_EXCHANGE.md#what-an-identical-match-buys) turn every double hit outside the fourfold intersection into a distinct-word witness. Four reflections preserve maximality. A nested control survives the symmetries alone. Capacity bounds unchanged.

- [Same-side comparison](phase1_moves/REATTACH.md) gives the new corner threshold and a matching bound using physical confusability including equality. A control beats the old size and new deletion thresholds at capacity rate but lacks maximizing growth.
- [Intersection table](phase1_moves/REATTACH.md#retaining-all-physical-unions) uses the same four sets in competitors of every length. Two-sided record selection bounds these simultaneously. Product markers realize the relative counts at the wrong scale. No capacity bound changed.

- [Terminal control](phase1_moves/TERMINAL.md) passes all three wrap thresholds against the true shorter denominator at unbounded lengths. The exact forward norm recursion uses common weights for the one-tree and two-tree choices.
- [Corner test](phase1_moves/TERMINAL.md#a-necessary-failure-of-prediction-in-the-middle) and exact four-set optimization preserve both endpoint constraints. At records one direction in the corner needs more than 0.0257445 K_(j−2) matched pairs. With adjoining sections both weighted sums exceed 0.317 K_(j−1). No bound changed.

- [Two prescribed observations](phase1_moves/BIDIRECTIONAL.md) have worst-case prediction rate min(capacity, q/lambda) when the observation alphabet has exponential base lambda. A grid gives simultaneous parity prediction in opposite orders and monotone subsequences handle any fixed number of orders.
- [Common reverse tree](phase1_moves/BIDIRECTIONAL.md#the-five-edge-test-inside-a-single-reverse-tree) preserves the forward causal rate. Three opposite-parity comparisons must carry actual wrap differences at growth above 3.317. These are separate flows. No contradiction or change of bounds.

- [Star labels](phase1_moves/DOUBLE.md) give perfect simultaneous transfer and full relative overlap. The induced complement of the strong power at depth d needs at least half of 7^d suffix sites. This cost assumes exact induced adjacency.
- [Two-sided separation](phase1_moves/DOUBLE.md#a-robust-result-for-arbitrary-subsets-and-cuts) gives exact rate sqrt(capacity) when every pair has sublinear separation on at least one side of a balanced cut. A translated random code forces maximal coloring exponent on every balanced cut with exponentially small relative loss in size or causal norm. No capacity bound changed.

- [Causal parity](phase1_moves/CAUSAL.md) has the exact capacity rate. Growth above 3.317 forces five strong edges including three consecutive ones. The integer checker covers 35 triples and both objective orders. This gives a necessary condition for equality, with no change to either bound.
- [Shared suffixes](phase1_moves/CAUSAL.md#the-same-word-is-needed-on-both-sides) carry more than 0.12 total overlapping load in the stated normalization. Every prefix length at a causal record also satisfies a weighted clique and projection test. Products of the ten-word square pass the separate ordinary nine-edge tree test.

[Mixed roots](phase1_moves/TRIANGULAR_COLORS.md#a-necessary-mixed-root-test-with-many-trees) suffice at subexponential tree counts with both root fractions bounded away from zero. The weighted maximum uses the tree count to the power 1/4. A fixed contraction of the normalized value below T on all such sequences gives strictness.

[Optimal face](phase1_moves/THETA_FACE.md) gives strict complementarity at every length and an exact rank-24 certificate that deleting a vertex from the heptagon square preserves theta. Even disjoint missing pairs at positive density can leave theta unchanged.

[Two-input slopes](phase1_moves/SLOPE.md) give induced theta at most 36.4652 for every mask on x+2y. On mask 024 the fixed representation stays at T³ while full theta is at most 36.38. Every Boolean function of one linear form on two letters costs a fixed log loss per predicted parity, even with shared inputs. Bounded signed sums also qualify.

[Single-input predictions](phase1_moves/SINGLE_PREDICTION.md) on a positive fraction of distinct targets force exponential loss in induced theta, even with shared inputs. A mixed root gives one factor. Repeating this conclusion would require predictions valid across the code or a bound on the cost of conditioning.

[Projected energy](phase1_moves/PROJECTED_ENERGY.md) survives every fixed product of edge projections and restrictions, even with isolated words pinned. Balanced parity trees also defeat every fixed-depth clique induction of the stated form. Branch-dependent edges remain outside the proof.

Completed final campaign audit of the path-coloring capacity reduction, suffix-opening bounds, and [Color energy](phase1_moves/COLOR_ENERGY.md), confirming that scalar Lovász energy and repeated random label relaxations still reach the theta rate. [Fixed default](phase1_moves/DEFAULT_RUNS.md) precludes a fixed rate gain in the worst color as the base length grows near the record. Test the two-tree recurrence beyond edgewise summation and seek different decoder assignments.

[Balanced suffixes](phase1_moves/PATH_SPLIT.md) suffice for a converse. At 103, opening one cycle per 4415 total coordinates already allows the threshold. The total-size objective can differ from the minimum fiber. Equal fibers have a sharp worst-case pruning fraction (6/7)^r.

[Triangular colorings](phase1_moves/TRIANGULAR_COLORS.md) attain unrestricted capacity in every path color simultaneously, overturning the parity ceiling. A heptagon class with 28 surviving triples already exceeds 27. Binary shifts of arbitrary input codes give the all-length result. The first-difference recursion isolates the union of two parity trees. No bound changed.

[Suffix colors](phase1_moves/SUFFIX_COLORS.md) give balanced fibers at threshold for any disjoint union of suffix cliques. Fractional coloring gives the exact balanced common-pool criterion for L ≥ 3. Independent shifts with a fixed orientation and deletion against original proposals cannot beat the product in expectation. Test adaptive or correlated assignments.

[Tuple alteration](phase1_moves/TUPLE_LISTS.md) counts compatible tuples once and proves r_L ≥ min(Θ, Φ₇(L)). Falling strictly below the threshold for one L would identify r_L with capacity. Rational checks place Φ₇(103) between 3.25891156655189 and 3.25891156655190. No improvement to the interval follows.

[Block tests](phase1_moves/ADVERSARIAL_LISTS.md) allow exponentially many incidences. At budget T^n exp(ηn + o(n)) the worst prescribed family gives rate min(Θ, max(7^λ, T exp(−η/L))). This rules out strictness from sparse tests alone and locates the transition at the unknown L log(T/Θ).

[Three hits per box](phase1_moves/LIST_THREE.md) forces rate below 3.257 at the critical split. The loss for arbitrary sets cannot be uniform in L. [Review](phase3_audit/REVIEW.md#g305--three-hits-per-box).

[Reversed checks](phase1_moves/REVERSED_CHECKS.md) give a counterexample to transferring the full regular-source exponent to arbitrary lengths at D = 3.3.

[Finite-width predictions](phase1_moves/FINITE_WIDTH.md) recover the vanishing threshold on arbitrary finite codes by allowing triples and retaining suffix multiplicities.

[Fixed split](phase1_moves/FIXED_SPLIT.md) gives exact limiting excess for two tests, including log(T/Θ) at the critical split with one specified suffix. No capacity change. [Review](phase3_audit/REVIEW.md#g297-to-g304--arbitrary-lengths-and-a-fixed-split).

[Erasure profile](phase1_moves/ERASURE_PROFILE.md) separates the entropy window from the earlier mean collision transition on the same trees.

[Many cuts](phase1_moves/MANY_MASK_CUTS.md) proves linear growth for critical repeated bases and an exponential gap on the same law for all word-dependent orders under strict rate slack.

[Sequential tests](phase1_moves/WIDTH.md) gives the optimal gain exponent in the stated memory range for regularly separated sources. The unknown rate remains. Bounds unchanged. [Review](phase3_audit/REVIEW.md#g292-to-g295--masks-and-sequential-predictions).

[Empirical fork](phase1_moves/EMPIRICAL_FORK.md) resolves the critical window and the optimal prediction scale. [Retained energy](phase1_moves/RETAINED_ENERGY.md) and [singularity](phase1_moves/SINGULAR_OUTPUT.md) give finite and infinite tests. [Fourier threshold](phase1_moves/FOURIER_THRESHOLD.md) identifies the exact two-harmonic convergence boundary. [Review](phase3_audit/REVIEW.md#g290-and-g292--critical-fluctuations-and-singularity) distinguishes the endpoint conditions.

[Shared phase checks](phase1_moves/SHARED_CHECKS.md) gives a necessary condition on the rank of shared checks in G289's proposed affine fibers. [Exact small controls](checks/shared_checks.py) cover the quotient and dimension two.

[Coupled prefix minimum](phase1_moves/PAIR_CUT.md) gives the cost, first fork and two prediction regimes on actual separated trees. The unknown rate deficit remains in the transition.

[Prior work](phase0_blackboard/HISTORY.md) · [assignments and implications](phase0_blackboard/BLUEPRINT.md).
Independent checks are required
before using candidate matrices or inequalities.

[Retaining terminal phases](phase1_moves/SWITCHED_REGISTER.md)
gives growth 3.164247938… on the original square and an exact
arbitrary-switching upper bound there. [Review](phase3_audit/REVIEW.md)
records the searches and scopes.
The [private hull](phase1_moves/OCEAN_HULL.md) extends Ocean by
convex interpolation. The 1250-round integer calculation at
3.258858884021 is positive. The [phase theorem](phase1_moves/PHASE_LOSS.md)
and the [shorter slope test](phase1_moves/SMALLER_ENVELOPE.md)
are independent of Ocean. They leave the exact rate open.

[G276](phase1_moves/HARD_PHASES.md) proves the new signed
domain retains the exact gap with exponentially few negative
correlations relative to the ambient size. The positive repair
preserves the hard equations and the bias bound. Preserving
the collision cost for the same spectrum is open.

[G277](phase1_moves/PERFECT_SUFFIX.md) recovers the full capacity
exponent with bounded dimension at any fixed accuracy. Scalar
repair has exactly the perfect-array exponent. Both remain unevaluated.

[G278](phase1_moves/FULL_SHIFT.md) recovers capacity from worst
fibers, pair growth and local invertible resampling on one fixed
source. The fixed-window spectral gap is nonuniform.

[G279](phase1_moves/ADAPTIVE_GAIN.md) proves the adaptive
inequality, gives a sliding rule separation, and reduces strictness
to the mass of distant pairs with capped entries.

[G280](phase1_moves/BLOCK_RESAMPLING.md) gives a partition bound
and exponential suppression of disjoint separating sets in a
weighted three-word count, for every separated code.

[G281](phase1_moves/OPPOSITE_BITS.md) identifies hard
resampling entropy through opposite sign biases. The matched
linear example localizes the entropy in the choice of corner.

[G282](phase1_moves/CORNER_DECODER.md) bounds the ratio of decoder
score to independence number by (1+2^(1−z))^n. The error in the
nth root is uniform in length. Optimizing over lengths remains open.

[G282 C and D](phase1_moves/CORNER_DECODER.md#uniform-pools-suffice-even-at-fixed-exponent)
remove the decoder and weights from the asymptotic optimization.
The cost need not be concave. [Check](phase3_audit/REVIEW.md#g282-c-and-d--removing-the-guess).

[G283](phase1_moves/SHORT_REDRAW.md) controls the difference of hard
and short entropy by a fixed multiple of log corner cost. This holds
on arbitrary pools, including those with very uneven degrees.

[G284](phase1_moves/SHIFT_CYCLES.md) forces weighted induced cycles
at every fixed length at least 200 in the binary expansion of a
near-theta code. The six-vertex path explains the product obstruction.
[Triangle bounds](phase1_moves/SHIFT_TRIANGLES.md) also allow
dependent shifts.

[G285](phase1_moves/TERNARY_FILTERS.md) proves the norm of the ternary
average lies between the ratio to theta and its 1/800 power at all
lengths. It gives a fixed moment criterion in both directions.

[G286](phase1_moves/SLICE_FRAME.md) constructs exact projections at
asymptotically full theta mass and separates them from word codes.
A balanced difference cover recovers every word from a smaller rectangle.
No capacity change. [Audit](phase3_audit/REVIEW.md#g286--slice-frames).

[G287](phase1_moves/WALK_GAIN.md) proves uniform 9/10 contraction of
the walk gain, a two-step construction estimate and an adaptive
observation inequality. The loss remains relative to the starting
gain. [Audit](phase3_audit/REVIEW.md#g287--walk-gain).

[G288](phase1_moves/PREFIX_NOISE.md) constructs simultaneous
translated codes, evaluates the optimized observation cost and
controls prediction of a coupled word. No capacity change.
[Audit](phase3_audit/REVIEW.md#g288--prefix-noise).
