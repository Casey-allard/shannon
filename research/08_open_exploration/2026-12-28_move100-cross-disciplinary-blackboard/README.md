# Move 100 · First principles blackboard

## Current decision

**Owner.** Codex integrates. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) owns results and history. Gemini G47–49 returned. [Product review](phase1_moves/PRODUCT_PRICES.md#g47-audit-and-generalization) · [strategy challenge](phase3_audit/G48.md) · [S2 review and council](phase3_audit/COUNCIL.md). [G50](phase3_audit/G50.md) and [G51](phase3_audit/G51.md) returned. [G52](phase3_audit/G52.md) returned. [G53](phase3_audit/G53.md) returned. [G54](phase3_audit/G54.md) returned. [G55](phase3_audit/G55.md) returned. [G56](phase3_audit/G56.md) returned. [G57](phase1_moves/RESIDUAL.md#g57-boundary-review) returned. [G58](phase1_moves/FOREST.md) returned. [G59](G59.md#review) returned. [G60](G60.md#audit-and-quantitative-guard-bound) returned. [G61](G61.md#review) returned. [G62](G62.md#review-and-strengthened-control) returned. [G63](G63.md#audit) returned. [G64](G64.md#audit) returned. [G65](G65.md#audit) and [G66](G66.md#audit) returned. [G67](G67.md#audit) and [G68](G68.md#audit) returned. [G69](G69.md) interrupted and [G70](G70.md) returned with a conditional proposal. [G71](G71.md), [G72](G72.md) and [G73](G73.md) returned. [G74](G74.md) and [G75](G75.md) returned. [G76](G76.md) returned. [G77](G77.md) returned. [G78](G78.md) pending, agy PID 69289, temporary directory basename `tmp.AXA9SGVxRJ`, output `a78`. Verify END78P. [Fresh-window handoff](../../../docs/FRESH_START.md).

**Capacity status.** At entry the project used 3.2588407547461085 as its lower checkpoint. [Exact replay of Jason Champagne's partial code](phase1_moves/EXTERNAL.md) establishes **3.2588576710968** as a strict lower bound. Credit belongs to Champagne. Higher [public candidates](https://teorth.github.io/optimizationproblems/constants/9a.html) remain outside this audit. The repository's Lean bound remains 3.258840066218353. The Lovász upper bound $T\approx3.3176672073940954$ is unchanged. Equality and strictness remain open.

**Live mechanism.** [B162 interpolation](phase1_moves/INTERPOLATION.md) proves exponential independent density loss on the selected B131 maps and outside an exponentially rare event in the random ensemble. This closes arbitrary sublinear repair there. It uses the zero patches of [B160](phase1_moves/LINEAR_REPAIR.md). Neither capacity endpoint moved.

**Next question.** Can a deliberately structured sequence at the [B131](phase1_moves/POOLS.md) rate evade interpolation and admit physical independent density exp(−o(m))? Any such set forces a polynomial of degree o(m) separating zero from all missed differences by the autocorrelation proof. Seek a construction supplying that separator and an actual set, or force local patches without random signs. A separator alone is insufficient. For [selective erasure](phase3_audit/RESET.md), test global compatibility beyond [four sources and per-victim distributions](phase1_moves/STARS.md). Does the 367 witness admit any saving with one or two erased sites per selected word?

## Evidence

- [History check](phase0_blackboard/00_HISTORY_CHECK_STAGE100.md) and [session design](phase0_blackboard/01_STAGE100_QUORUM_BLUEPRINT.md). [Prior journal](../2026-12-27_move99-configuration-entropy/README.md#evidence).
- **M100.1.** [External replay and original alphabet ceiling](phase1_moves/EXTERNAL.md). The [integer cover](data/cover372.txt) includes all 1,017 input blocks and covers 6,163 in total. Any partial family over that fixed alphabet has rate at most $372^{1/5}$. [G34 review](phase3_audit/REVIEW.md) rules out a universal isolated addition on this input.
- **M100.2.** Mathematics. [Fourier certificate](phase1_moves/BAND.md). Equality requires more than 43.1% outside the specific 1,017 blocks, even with the stated moving translations. The estimate concerns sequences approaching $T$.
- **M100.3.** Statistical physics. [Feedback trace](phase1_moves/TRACE.md). Closing a cycle has a normalization cost. Dropping it would exclude the pentagon. Random translations defeat extending the specific switch rule to a subexponential partition.
- **M100.4, B91.** Computer science. [Hidden information and nonperiodic switching](phase1_moves/SWITCH.md). Bounded continuation width at a positive density of cuts in even one ordering excludes equality. [Entropy extension](phase1_moves/OCCUPIED.md) covers partial words at positive occupied cut density. Written arguments independently reviewed.
- **M100.5.** [Synthesis](phase1_moves/PREDICTION.md) gives a width-independent upper estimate for predictability. The reverse estimate needed for strictness has not been established. [Audit and scope](phase3_audit/REVIEW.md).
- **M100.6.** [Two orders on one code](phase1_moves/ORDERS.md). The reviewer found a hidden deterministic jump on 49 words. Extending it to a shared letter hides linearly many jumps. Moving one letter exposes the whole loss. A masked variation defeats every preselected subexponential menu but still admits a successful order chosen from the code. [Finite checks](checks/prediction.py).
- **M100.7.** [Two-sided transport](phase1_moves/TRANSPORT.md) requires at least $(0.88929-o(1))n$ signed imbalance between different old prefixes at theta rate, after summing absolute values. [Both masked orientations](phase1_moves/MASKED.md) now expose the leading loss in every order with sublinear dual slack.
- **M100.8.** [Local certificate and converse](phase1_moves/FACTOR.md). The largest singular value gives a width-independent inverse estimate. [Review including G35](phase3_audit/REVIEW.md). Gemini's rank-three measurement recovers the endpoint of the Move 99 kernel family. Its sector identity does not give a gap.
- **M100.9, B92.** [Seven-word separation and scope](phase1_moves/SPLIT.md). All 126 nontrivial cycle splits pass the earlier signed row test at one step yet cost at least $\log(T/3)$. Correlated extensions can undo the gain. All prescribed sublinear block sizes can be hidden from disjoint projected tests. [Exact finite checks](checks/transport.py).
- **M100.10.** [Gemini G36 review](phase3_audit/G36.md) and [sharp cost of edge observations](phase1_moves/ODDS.md). Losing some information on every shared edge is possible even at zero joint slack. An eight-bin construction exceeds the edge query charge on all seven edges. This rules out transferring the price separately, leaving joint bounds open.
- **M100.11.** [Asymmetric rectangles](phase1_moves/ASSIGNED.md) and weighted prediction. The earlier matching count can miss an unbalanced cut. The signed contraction controls both side masses separately, even after sparse deletion.
- **M100.12.** [Random chords](phase1_moves/CHORD.md). Combining prediction with exact signed cancellation forces mixed partners inside prescribed chords. Coloring after identifying endpoints preserves many one-step differences. Exponentially many partners remain after adaptive exclusion of a linear number of separating sites. [Checks](checks/odds.py) and [review scope](phase3_audit/REVIEW.md). The unrestricted capacity interval is unchanged.
- **M100.13.** [Simultaneous separation patterns](phase1_moves/SUPPORTS.md). Positive endpoint corrections and a Fourier comparison force many different supports on both distance classes at once. [Audit](phase3_audit/REVIEW.md) and [checks](checks/supports.py). [Singleton controls](phase3_audit/SINGLETON.md) explain why counting partners alone cannot justify the support conclusion. Neither bound changes.
- **M100.14.** [G37 and the signed comparison](phase3_audit/G37.md). Undeformed support blocks are contractions after masking. A local perturbation cannot avoid positive adjacent drift everywhere. At theta rate, few support patterns force exponentially many prediction partners with linear expansion inside the marked block, even sharing one support. Neither bound changes.
- **M100.15.** [Gemini G38 review](phase3_audit/G38.md). The uniform crossing threshold is exactly the Lovász adjacent entry by alternating triples and type restriction. A true most-likely predictor permits exponential growth on one masked support at low rate. The disjoint-subcube coloring estimate needs control of the cuts.
- **M100.16.** [Directed prediction](phase1_moves/FOCUS.md). Residual fiber entropy supplies strong preferences. Charging expected adjacent growth forces linearly many separators with opposite decisions and exponentially many patterns. Random thresholds yield total variation separation, then positive mass transport on the first separating cuts. The repeated complement control rules out charging these cuts alone. [Checks](checks/focus.py) and [review scope](phase3_audit/REVIEW.md). Neither endpoint changes.
- **M100.17.** [Cost of a confusable exterior](phase1_moves/PRESSURE.md). Fourier frames give exponential Schatten moment lower bounds including rectangular signed matrices. Even arbitrary relabeling and edge deletion leave exponentially little mass of a complementary product transition near theta at bounded length ratios. The exterior loss can be charged separately for full stochastic contractions.
- **M100.18.** [Shared center](phase1_moves/COMMON.md). Two conditionally iid neighbors must retain linear mutual information near theta. A shared sign supplies an independent proof at critical length. [G39 audit](phase3_audit/G39.md) gives a signed counterexample to the proposed spectral bound and excludes every nonconstant affine exterior letter with at most three inputs at exact terminal equality.
- **M100.19.** [Strict records and selective erasure](phase1_moves/RECORD.md). Translated covers defeat the low-moment premise on a prescribed cut under equality. Record codes require simultaneous exclusive matchings. Minimal partial codes enforce joint neighborhood inequalities, even locally. [Checks](checks/pressure.py) and [review](phase3_audit/REVIEW.md). Neither endpoint changes.
- **M100.20.** [Sparse directed contacts](phase1_moves/SPARSE.md). Revealing only occupied steps for the drift gives a bound independent of ambient length. The second alternative locates positive scores opposite blanks. A private branching tree explains why the full support conclusion needs more.
- **M100.21.** [Countable alternative](phase1_moves/LIMIT.md). Without growing near-theta layers, compactness gives a countable exact identity. Each prescribed distance-two exclusive neighborhood has growth rate at least $7/3$ even after any finite outside prescription. Existence is open.
- **M100.22.** [Reassembly](phase1_moves/REASSEMBLY.md). Minimize words first. Each allowed graph on each component must remain imperfect under small deletions. Simultaneous merger forces shared occurrences with different distances for every assignment. Three clique laws separately force true distance events.
- **M100.23.** [Exclusive pairs](phase1_moves/EXCLUSIVE.md). A three-coloring after removing the incomparable distance-two edges gives component-wise matching mass. A single-site control shows how blanks evade physical adjacency. [Checks](checks/reassembly.py) and [review](phase3_audit/REVIEW.md). Neither endpoint changes.

- **M100.24.** [Reusing private sites](phase1_moves/RECYCLE.md). A 29-word partial code passes every one-site expansion test without a mixed pair. One erasure per selected word detects the joint failure. Merger forces a genuine mixed pair inside every exclusive component of size at most nine for a smallest witness at $r\ge3.31$.
- **M100.25.** [Common observers](phase1_moves/OBSERVER.md). Two proofs give the partial mixed-avoidance base $7/\sqrt5$. Localized partners survive adaptive exclusions. The tilted decoder forces both signs of true adjacency in the same exterior observation with positive conditional mass.
- **M100.26.** [Posterior redraw](phase1_moves/REDRAW.md). Exponential conditional samples have simultaneous pairwise mixed contacts with separated patterns. Independent changes of observation force threes in expectation. [Checks](checks/observer.py) and [scope](phase3_audit/REVIEW.md). Neither unrestricted endpoint changes.

- **M100.27.** [Independent branches](phase1_moves/BRANCHES.md). Conditional entropy after sparse disclosures forces exponential suppression of few mutual threes and provides a marked-block theorem. A center count lowers the threshold for both absolute distances. [Window tests](phase1_moves/ALIGN.md) cover one-patterns and parity constraints on several outputs.
- **M100.28.** [Translated rows](phase1_moves/SHIFT.md). Bessel on each translation, followed by a five-vertex conditional law, forces localized mixed partners with mutual threes and twos on the same block. The sparse estimate is quantitative at the squared shift scale. Mutual twos may also be exterior.
- **M100.29, B93.** [Exact closure costs](phase1_moves/CLOSURE.md) for all fixed cycles and cliques of the specified kernel. A switch at five makes near-identical labels decisive. Requiring linear separation on every pair gives different upper and lower estimates. [Finite replay](checks/branches.py) and [review scope](phase3_audit/REVIEW.md). Neither capacity endpoint changes.

- **M100.30.** [Pinned observations](phase1_moves/PINNING.md) force all ten separations and keep the entire five-letter likelihood.
- **M100.31.** [Delayed splits](phase1_moves/SPLITS.md) give the exact root in probability on independently translated trees. Specially chosen translations remain open.
- **M100.32, B94.** [Independent posterior limit](phase1_moves/CEILING.md). A negative determinant and an explicit divergence witness separate the target from iid mixtures. Actual translated codes realize the obstruction for the first Jensen estimate.
- **M100.33.** [Nonidentical roles](phase1_moves/ROLES.md) recover the target with nine templates. A common reveal and an overlap argument transfer the full tuple law under an output hypothesis. [Rational replay](checks/five.py) and [review](phase3_audit/REVIEW.md). The capacity interval is unchanged.

- **M100.34, B95.** [Three controls](phase1_moves/DETECT.md) show how both output conditions can coexist below capacity, at pentagon equality, and on optimal heptagon matrices. The actual heptagon extremal case stays open.
- **M100.35.** [Fourier masks](phase1_moves/MASKS.md) locate the signal required by any successful original role detector on a near-theta code.
- **M100.36.** [Matched blocks](phase1_moves/ADAPT.md) absorb local correlations with nonnegative log gain. A [distance reward](phase1_moves/REWARD.md) enforces separation in the reference for every fixed block law satisfying the theta band test. The output overlap hypothesis follows the chosen channel.
- **M100.37.** [Conditional overlap](phase1_moves/CONDITIONAL.md) pays for coarse concentration and permits different subcodes in different frames.
- **M100.38.** [Hidden role assignment](phase1_moves/HIDDEN.md) removes auxiliary letter reveals. A failure now forces a linear increase in output divergence after permutations are included. [Checks](checks/five.py) and [review](phase3_audit/REVIEW.md). Neither capacity endpoint changes.

- **M100.39.** [Missing block](phase1_moves/BATCH.md). The conditional divergence forces simultaneous predictions across a linear block from one noisy exterior. Predicting a low mode requires contributions from many exterior high-frequency masks.
- **M100.40.** [Random cuts](phase1_moves/RANDOM_CUT.md). Exact exterior letters or incident edges typically leave exponentially fewer completions than the theta bound in the smaller side. [G41](phase3_audit/G41.md) audited the exact-letter case.
- **M100.41.** [Exterior distances](phase1_moves/OUTSIDE.md). Localized mixed partners move on both sides. Sharing compatible windows costs linear conditional information on linear cuts.
- **M100.42.** [Collective measurements](phase1_moves/WINDOWS.md). A systematic control defeats universal window recovery even with joint quantum observations.
- **M100.43.** [Hidden phases](phase1_moves/LATENT.md). Exact uniformity on small linear sets at the relaxation optimum permits purely third-mode prediction.
- **M100.44.** [Separated control](phase1_moves/PLANTED.md). At any strict subcapacity rate from 3.25 up, phase matching can repay the label cost and beat the five-word benchmark despite a successful detector.
- **M100.45.** [Stationary forecasts](phase1_moves/FORECAST.md). Preserve uniform marginals on large subcodes and force separation of successful predictions, even their mean vectors, throughout exponential trees.
- **M100.46.** [Matched gain](phase1_moves/PAYMENT.md). The pair factor pays four times the retained information. Widths 3 and 8 obstruct that inequality for the original role and coarse channels. [G42 review](phase3_audit/G42.md).
- **M100.47.** [Recursive pair draws](phase1_moves/HISTORY.md). Four likelihood tests imply the discrete lower benchmark simultaneously on ten pairs at 0.058% twos for rates from 3.25 and 0.204% at theta. A single exchangeable triple cannot supply the conditional pair matrices.
- **M100.48.** [Aggregate sign limit](phase1_moves/SIGNS.md). Fixed-composition trees attain the scalar profile bound even with concentrated distances and vanishing average site dependence. [G43 review](phase3_audit/G43.md).
- **M100.49.** [Center-dependent certificates](phase1_moves/ENDPOINTS.md). The guaranteed minimum fraction of twos at the discrete benchmark rises from 0.058% to 0.101% generally and from 0.204% to 0.336% at theta. Seven pairs clear 1% at theta.
- **M100.50.** [Likelihood savings](phase1_moves/SAVINGS.md). Discount the weighted count for missed 1% pairs while preserving the benchmark. The minimum discount exponent is 0.0069 generally and 0.0161 at theta.
- **M100.51.** [G44 review](phase3_audit/G44.md). Observed distances can jump over the target under every choice of pins. Interpolate separately proved scores.
- **M100.52.** [Adaptive observations](phase1_moves/ADAPTIVE.md). All ten pairs reach 1% at limiting rates at least 3.30, or 1.1% at theta. The two final observations pay for their own likelihoods. [Replay](checks/adaptive.py) gives no distance credit on a switched subset.
- **M100.53.** [Saturation](phase1_moves/SATURATION.md). Invert both conditional frame tests. All bounded blocks in disjoint families have vanishing mean discrepancy given the preceding words and sublinear side information, while each draw retains log(7/R) nats of dependence per site.
- **M100.54.** [All eight divergences](phase1_moves/TREE_LAWS.md) can vanish inside every large subcode while the five-word count has an exponential excess. Original posterior draws mostly split early.
- **M100.55.** [Transcript bound](phase1_moves/TRANSCRIPT.md). The excess in log count is at least four times the positive shortfall in fifth-order transcript entropy against 1.2782297593 nats per query, up to sublinear error. Rates at least 3.315, at most 3% of sites.
- **M100.56.** [Changing site orders](phase1_moves/SHUFFLED.md) makes the optimal fixed and adaptive entropy slopes differ by a factor 5/4. The exact tradeoff prices the number of possible query sets. [G45 review](phase3_audit/G45.md).
- **M100.57.** [Small-cut obstruction](phase1_moves/FIBERS.md). A random family passes sharp independence and matching tests on all small cuts in all short query fibers. Restoring separation keeps at most an exponentially small fraction.
- **M100.58.** [G46 audit and threshold](phase3_audit/G46.md). At saturation, fresh cuts of up to 6% of the queried depth can constrain only exponentially rare individual fibers at linear depth.
- **M100.59.** [Uniform report lists and the record dual](phase1_moves/UNIFORM.md). A sparse subset specifies a common candidate set with subexponential ambiguity even on adversarial reports. Fractional transcript laws round at limiting rate. Exact record inequalities require separate tests.
- **M100.60.** [Joint cut certificates](phase1_moves/JOINT.md). Two cuts each admit mass ten with all clique tests, while the combined upper bound is 109/11. A different 15-point control has a product separation for the cut-only relaxation. [Exact checks](checks/fibers.py).
- **M100.61, B102.** [The 31-point product test](phase1_moves/PRODUCT_PRICES.md) has exact root $7+\Theta(C_7)$ versus at most 10.18 for separated codes. [G47](G47.md) also yields an embedding dependence check. [Integer certificates](checks/council.py).
- **M100.62, B49.** [S5 flat input and M95 triangle](phase1_moves/TRACIAL.md) settle S2 for the stated six-block relaxation. [G49](G49.md) independently checked the asymptotic proof. Neither actual quantum nor classical capacity is determined.
- **M100.63.** [Sublinear positive and negative conditioning](phase1_moves/LOCALIZERS.md) with common cardinality-consistent moments still permits the theta root when testing the stated affine squares.
- **M100.64, B103.** [A pair square and its repair](phase1_moves/PAIR_SQUARE.md). The four-word law violates full positivity. A correction invisible to triples repairs the whole marked span. [Constants](checks/council.py).
- **M100.65.** [G48 review](phase3_audit/G48.md). A single flat matrix defeats the proposed asymptotic recurrence combining positivity, all cut-clique cylinders and adjacent-mass floors.
- **M100.66, B104.** [Random whole fibers](phase1_moves/RANDOM_LIFT.md). The two sampling laws fail even for arbitrary nonlinear fillings. The proof gives a necessary spectral test on structured supports.
- **M100.67.** [Cross-track decision and rounding](phase3_audit/COUNCIL.md). [Variable checks](phase1_moves/LOCAL_CHECKS.md) give an exact construction criterion for linear fibers and a component criterion with two checks. The matching control separates rank on a whole set from rate after extraction.
- **M100.68, B105.** [Balanced types and short cycles](phase1_moves/CYCLES.md). Exact types can cost linear rank on entire products. Local integration extracts at negligible rate loss under a short-cycle condition. [Controls](checks/council.py).
- **M100.69.** [Systematic encoding](phase1_moves/SYSTEMATIC.md). A translation cover normalizes the full local-space problem at the endpoint. Quadratic outputs with affine check matrices reduce to a linear physical code. Counting centers extends the reduction to sparse midpoint sets. Independent computer science review covered both entries. [Finite replay](checks/council.py).
- **M100.70.** [G50 review](phase3_audit/G50.md). One-sided local checks already obey the characteristic-seven rank ceiling. The diagonal clique disproves the suggested polynomial cost for growing rank. [Replay](checks/council.py).
- **M100.71.** [Directional ranks](phase1_moves/DIRECTIONS.md). The reviewer’s example defeats any preassigned short list of centers. Compressing directional images handles quadratic checks of low directional rank. [Gemini G51](phase3_audit/G51.md) sharpens high-rank counting and supplies a cubic test.
- **M100.72.** [Correction walks](phase1_moves/WALKS.md) transfer arbitrary second checks when the live directional ranks of the encoder stay bounded. Independent computer science review covered the scalar and multilevel proof. [Finite controls](checks/council.py).
- **M100.73, B106.** [Remainder sets and arbitrary schedules](phase1_moves/FRONTIER.md) yield exact linear rate $7^{3/5}$ at width two. [388-state certificate](checks/frontier.py). [Interval cuts](phase3_audit/G51.md#from-disjoint-supports-to-an-actual-linear-code) turn the cubic test into a linear transfer at sublinear width. Independently reviewed.
- **M100.74, B107.** [Tree merges](phase1_moves/TREE_WIDTH.md). The old path potential fails regrouping. [G52](phase3_audit/G52.md) excludes scalar split formulas. A [25-seed verifier](checks/branchwidth.py) certifies the exact same ceiling for arbitrary binary trees with interface dimension at most two.
- **M100.75, B108.** [Melodies and the missed quotient](phase1_moves/MELODY.md). Exact ordinary theta classification corrects the Phase 1 screen. The degree-22 class has strictly smaller one-letter Schrijver theta. One-ending compression is impossible. [Board coordinates](phase1_moves/MELODY.md#two-intervals-on-a-seven-by-seven-board) exclude arbitrary separate note rules. [Exact verifier](checks/melody.py) · [Interactive demonstration](checks/melody.html).

- **M100.76, B109.** [Harmonic obstruction](phase1_moves/COUPLING.md) · [exact verifier](checks/coupling.py). Any optimal primal on the square needs at least 50 points. The separator forces a negative entry in each supported row at every power. One-neighbor nonlinear feedback fails at any length. [Pair dispersion](phase1_moves/COUPLING.md#a-test-for-unrestricted-constructions) is necessary even for global rules. No assumption of a constant ratio to the theta power.

- **M100.77, B110.** [Unary prediction](phase1_moves/UNARY.md) · [checker](checks/unary.py) · [G53 review](phase3_audit/G53.md). At the joint target even approximate one-input predictions on a linear fraction of outputs fail with exponentially high probability for each fixed template. The harmonic screen leaves 82 normalized cases, all covered by triangles.
- **M100.78, B111.** [Mixing](phase1_moves/MIXING.md) · [checker](checks/mixing.py). The first letter $b+c+2d$ on two boards preserves ordinary theta exactly and extends at the old rate. The Wick replay verifies 13305 strict certificates after symmetry and immediate exclusions for two affine letters on the same pair. A second tight letter passes all one- and two-site deviations on a tournament but fails globally.

- **M100.79, B112.** [Network bounds](phase1_moves/NETWORK.md) · [checker](checks/network.py). Independent sign choices and local private incidences give separate sharp limiting cost-two results. A sparse target needs more than $0.00054m$ disjoint cycles of length at most 15. Sublinear arbitrary repairs cannot remove these obstructions.
- **M100.80, B113.** [Overlap](phase1_moves/OVERLAP.md). Two letters sharing a board preserve theta by a 417-column positive certificate. A directed triangle repeating a fixed ordered pair of forms fails in all 420 normalized cases. This does not classify heterogeneous cycles.

- **M100.81.** [G54 and elimination](phase3_audit/G54.md). The fully affine target has a minimum-degree-three remainder after sublinear peeling. All 12 separating pairs and 92 of 916 separating triples admit elimination by arbitrary offsets. Three active spokes force a Fourier obstruction. The proposed high-girth direction fails the independent cycle count.

- **M100.82.** [Spectral slices](phase1_moves/SLICES.md) · [interactive cube](checks/slices.html) · [exact example](checks/slices.py). Nine words are minimal for opposite independence verdicts under identical three-coordinate deletions in dimension four. Eight fixed linear views recover full collision energy in any dimension at least two, or six more given the ordinary deletions. Both counts are sharp for energy recovery.
- **M100.83, B114.** [Fourth-order test](phase1_moves/FOURTH.md) · [certificates](checks/fourth.py). One triangle has exact threshold four in this moment hierarchy. All 12150 normalized exchange-symmetric cases lose theta. This does not classify arbitrary triangles.

- **M100.84.** [G55 and four-output dependence](phase3_audit/G55.md). A binary clique argument extends the three-output obstruction to four. After deleting sublinearly many positions a target encoder has no affine dependencies on at most four output letters. Two consecutive vertices can defeat the extra-zero screen at every cycle length.

- **M100.85, B115.** [Affine triangles](phase1_moves/TRIANGLES.md) · [enumeration](checks/asymmetric.py) · [exact threshold](checks/fifth.py). All 1,492,010 normalized cases after single-edge pruning lose theta. The 294,504 without extra zero mass include two presentations of one example that requires five scalar entries. The corrected Wick replay checks all sign representatives.
- **M100.86.** [Weight-five relations](phase3_audit/G55.md#the-sharp-limit-of-the-output-relation-test) · [checker](checks/relation.py). The output hyperplane with normal (1,1,2,2,3) attains full ordinary theta. The relation-only argument stops at four.

- **M100.87.** [Two local controls](phase3_audit/G56.md#two-local-tests-that-cannot-suffice). Two independent center forms attain full ordinary theta by a [590-column certificate](checks/independent_basis.txt). Signed cycles pass the extra-zero test and local separation for every length.
- **M100.88, B116.** [Deletion and lifting](phase3_audit/G56.md) · [integer checks](checks/boundary.py). Keeping outside cliques bounds incoming private claims. Freezing the exterior and lifting one adjacent board into another excludes all but six exit types on short cubic cycles and bounds the edge count induced by degree-three vertices.

- **M100.89, B117.** [Affine deletion](phase1_moves/RESIDUAL.md) · [integer checker](checks/residual.py). Linear recombination handles 914 of 916 separating triples. The two exceptions cannot overlap and cost less than 3.389 by a translation kernel. The resulting rate gap resolves the pair model without cycle assumptions.
- **M100.90.** [Sharp limitation](phase1_moves/RESIDUAL.md#why-degree-four-differs) · [Wick certificate](checks/residual_four.py). A degree-four board attains full residual theta with 684 positive weights.
- **M100.91, B118.** [Six-letter quotients](phase1_moves/SIX_QUOTIENTS.md) · [checker](checks/six_quotients.py). For 35,642 normalized admissible rank-three cases, 35,604 admit one-letter compression. Two certified graphs handle the rest. Joint majority fibers lose an exponential factor.

- **M100.92, B119.** [Overlaps](phase1_moves/OVERLAPS.md) · [checker](checks/overlaps.py). Every multiply overlapping pair of the original four-form list collides or loses theta.
- **M100.93, B120.** [Connected control](phase1_moves/REGULAR.md) · [checker](checks/regular.py). A different list passes single-output and two-board tests while missing a global difference.
- **M100.94, B121.** [G58](G58.md) · [forest proof](phase1_moves/FOREST.md) · [checker](checks/forest.py). All five punctures verified. The obstruction to bounded board tests extends to arbitrary fixed size at width three.

- **M100.95, B122.** [Signed cycle proof](phase1_moves/SURPLUS.md) · [finite checks](checks/surplus.py). Thinning at the cubic branching threshold and counting paired paths force an exponential clique. The obstruction survives sublinear nonlinear repairs, subexponential domain loss and sparse prediction errors.

- **M100.96, B123.** [Mixed rows](phase1_moves/FEED.md) · [checker](checks/feed.py) · [G59 review](G59.md#review). A sign twist forces a third hard evaluation. Sparse exceptions have subexponential cost.
- **M100.97, B124.** [Quadratic incidence count](phase1_moves/VERTICAL.md) · [checker](checks/vertical.py). Six vertical separators and centered derivatives force a positive density of unmixed rows under the stated assumptions.

- **M100.98, B125.** [Middle levels](phase1_moves/MIDDLE.md) · [checker](checks/middle.py). Uniform over signs and lifts, independent middle collisions induce a heptagon power. A terminal cycle alone takes one anchor.
- **M100.99, B126.** [Entropy of random lifts](phase1_moves/LIFT_ENTROPY.md) · [exact checks](checks/lift_entropy.py). Even direction-adaptive two-symbol cliques can be uniformly subexponential.
- **M100.100, B127.** [Distance and bounded lists](phase1_moves/DISTANCE.md). In the fixed-base limit missed differences have linear support, and affine cubes of confusable inputs have bounded rank. The remaining target is independent density.

- **M100.101.** [Guard pricing](G60.md#audit-and-quantitative-guard-bound) · [checker](checks/guard.py). An explicit unary loss for distinct guarded boards and the scope of causal peeling.

- **M100.102, B128.** [Subset deficit and redistribution](phase1_moves/BALANCE.md) · [checker](checks/balance.py). Every original signing loses independent density exponentially. A fractional allocation protects all subsets after rewiring.

- **M100.103, B129.** [Average weighted mass](phase1_moves/ANNEAL.md) · [five norm inequalities](phase1_moves/NORM.md) · [G61 review](G61.md#review). Redistributing the long paths at V evades the product kernel rate test.

- **M100.104, B130.** [Two neighboring pair outputs](phase1_moves/PATHS.md) · [Wick certificate](checks/paths.py) · [independent factor obstruction](checks/edge_factors.py).
- **M100.105, B131.** [Uniform distance](phase1_moves/POOLS.md) · [pooled arithmetic](checks/pools.py). A constant additive deficit already forces exponentially many actual collisions on this family.
- **M100.106.** [Spectral mass test](phase1_moves/SPECTRAL_MASS.md). Dense independent sets require many negative frequencies within a translated cube.

- **M100.107, B132.** [Quadratic control](G62.md#review-and-strengthened-control) · [checker](checks/quadratic_control.py). Small weighted mass, linear distance and subexponential cliques can coexist with exponential loss on another alphabet.

- **M100.108, B133.** [Twelfth moment](phase1_moves/LOOPS.md) · [interval checks](checks/loop_mass.py). Typical dense maps retain at most a $0.95^m$ fraction. Global ratios through order four miss this.
- **M100.109, B134.** [Random perturbations](phase1_moves/NOISE.md). Sixth moments give exponential loss at any fixed positive density, with quantitative control down to superlogarithmic expected changes per row.
- **M100.110, B135.** [Frequency overlaps](phase1_moves/FOLD.md). The independent-peak estimate fails exponentially on the original sparse network.
- **M100.111, B136.** [G63 review](G63.md#audit). Uniform observation distance, a gap in cubic alignment and an entropy bound for fourth moments.

- **M100.112, B137.** [Untouched rows](phase1_moves/CORE.md) · [interval checks](checks/loop_mass.py). One noisy triple pool suffices for the loss, regardless of the other rows. The proof allows a correlated input spectrum and a large fixed even moment.
- **M100.113, B138.** [Partial folding](phase1_moves/PARTIAL.md). Near-complete folds retain the diagonal background. Leaving a linear number of independent relations still forces exponential corrections to the cost.

- **M100.114, B139.** [Simultaneous zeros](phase1_moves/ZERO_ROWS.md) · [interval checks](checks/loop_mass.py). Any successful sixth moment requires at least 0.51678 zero probability per output under the loop marginal. The true partial-fold cost strengthens the simultaneous exponent. A high-activity shell cannot give an exponential spectral floor.
- **M100.115, B140.** [Gemini review and cutoff estimates](G64.md#audit). Unit-ratio flips occur at linear density under the reference tilt. Grouping an entire pool before cutting still gives exponential mean control. Cutting on just the core preserves all remaining row harmonics.

- **M100.116, B141.** [Uniform pool projections](phase1_moves/POOL_TAIL.md) · [checks](checks/pool_tail.py). The original off-diagonal weight and a normalized convolution have exponentially small low-output mass. Every coset has exponential mean-square control at a sufficiently small cutoff. A separate family of star phase slices works at the original cutoff.
- **M100.117, B142.** [Positive replacement kernel](phase1_moves/PLATEAU.md). A kernel dominated by the board product and surviving the projection tests has a point tending to .6. This separates the tests from the specific five-port factorization.

- **M100.118, B143.** [Full support](phase1_moves/GRID.md) · [checks](checks/grid.py). The spectral floor decays exponentially. Compatibility with B131 mass selection remains open.
- **M100.119, B144.** [Prescribed lines](phase1_moves/LINES.md) · [checks](checks/line_tilt.py). Exponential escape from preselected lines gives two-choice shift averages.

- **M100.120, B145.** [Two-board lift](phase1_moves/CANCELLATION.md) · [checks](checks/cancellation.py). A single-board Fourier dual forces vertical support. Complementary zeros evade that rigidity on two boards.
- **M100.121, B146.** [Extensive cancellation](phase1_moves/CANCELLATION.md#block-consequence). Lifts with empty inputs over zero output on preassigned bounded blocks miss essentially all the real off-diagonal mass.

- **M100.122, B147.** [Joint law](phase1_moves/ROOT_LAW.md) · [checks](checks/root_law.py). The activity in the second pool rises from .5038241 to .5042150 given cancellation in the first. Sample disjoint pairs of stars before the Fourier bound.
- **M100.123, B148.** [Matched plateau](phase1_moves/MATCHED.md). The exact one-pool triple law and extensive cancellation still permit a .6 point in a replacement core.

- **M100.124, B149.** [Restoring pool two](phase1_moves/RESTORE.md) · [checks](checks/root_law.py). Independent translations expose exponential amplification of the negative term in the matched ansatz.

- **M100.125, B150.** [Extension off the row span](phase1_moves/EXTENSION.md) · [integer checks](checks/extension.py). Cancelling single and paired frequencies permits a uniform two-pool transform bound.
- **M100.126, B151.** [Two positive lifts](phase1_moves/TWO_CORES.md). The B147 joint law and both separate tests coexist with a limiting .6 value. This leaves a common residual factor untested.

- **M100.127, B152.** [Adjacent triples](phase1_moves/JOIN.md) · [checks](checks/extension.py). Multiplying the observed corrections gives exponential gain from a local excess on expanding graphs.
- **M100.128, B153.** [Shared ternary lift](phase1_moves/SHARED_LETTERS.md) · [checks](checks/latent.py) · [G68 audit](G68.md). Multiplying before projection gives a common positive lift with a deficient frequency.

- **M100.129, B154.** [Separated rows](phase1_moves/PORT_GAIN.md) · [interval checks](checks/port_gain.py). Every allowed local ratio gives gain.
- **M100.130, B155.** [Switching law](phase1_moves/CAVITY.md). Counterexamples with all residual rows active for a fixed rule. Growing girth and subexponential mass only.
- **M100.131, B156.** [Binary families](phase1_moves/BINARY_TEST.md). Second moment for the original product after adaptive linear mixing and fresh signs.
- **M100.132, B157.** [Adaptive observations](phase3_audit/OBSERVATION.md). Written proof and [checks](checks/stopped_prefix.py). After any pruning, limiting assignment entropy does not restrict the optimized raw fifth moment at exponential scale. A fixed policy can be pruned.
- **M100.133.** [Council reassessment](phase3_audit/RESET.md) · [G71](G71.md) · [G72](G72.md) · [G73](G73.md). Partial fibers, quantitative propagation and independent strictness test. No capacity change.

- **M100.134, B158.** [Physical lift](phase1_moves/PHYSICAL.md) and [same kernel theorem](phase1_moves/ORIENTATION.md). Written arguments with independent Codex review of the shared character correction, rank and marginal estimates. For every fixed B131 sequence almost all invertible output changes impose exponential loss even with partial fibers. The original orientation remains open.

- **M100.135.** [G74 matching and corrected transfer](G74.md#review) · [G75 audit](G75.md#review). The seven-letter test needs a strict value beyond ordinary theta. Reviewed the physical moment proof and clarified its assumptions.
- **M100.136, B159.** [Squared mass on random coordinate sets](phase1_moves/MASK.md) · [physical consequence](phase1_moves/POOL_MIX.md). Written proof with independent Codex review of interpolation and softening. Any prescribed linear pool can supply the random combinations. A fixed positive fraction of its rows is chosen uniformly to change. This still leaves deterministic sparse encoders open.

- **M100.137.** [Tree recursion and character cancellation](phase1_moves/FLEXIBLE.md) · [exact arithmetic](checks/flexible.cpp) · [local checks](checks/flexible.py). On selected unmodified maps, every physical character involving a fixed positive fraction of boards has exponentially small off-zero transform. Written proof with independent Codex audit of tree transfer and recurrence.
- **M100.138, B160.** [Closure, packing and nonlinear checks](phase1_moves/LINEAR_REPAIR.md). On the same sequence any sublinear list of sums over individual boards plus global quadratics admits a collision. Arbitrary sublinear linear checks retain subexponential weighted mass. Independent Codex audit of closure and switch geometry. Uses external matroidal Hall and Keevash additive basis results as stated.

- **M100.139.** [G76](G76.md#adjudication). Shifted pentagon counterexample to the unperturbed mask inference. Single letters defeat the proposed unsigned test. Combining the signed test with B160 forces linear rank even after excluding extensive frequencies at a suitable threshold.
- **M100.140, B161.** [Polarization](phase1_moves/POLARIZATION.md). Pinned Fourier decay preserves high analytic rank on selected directions. This excludes bounded lists of quartics alongside sublinear quadratics. [G77](G77.md#adjudication) reviewed B160.
- **M100.141, B162.** [Closed-set interpolation](phase1_moves/INTERPOLATION.md). Consistent local zero patches and triangular inversion give exponential loss for arbitrary physical independent sets by two characteristic-seven arguments. Concentration extends this to all but exponentially rare B131 samples. A deliberately exceptional map or another construction is required.
- **M100.142, B163.** [Erasure neighborhoods](phase1_moves/STARS.md). Every power of the public 367 witness rules out a saving on up to four sources. Exact local distributions fail to certify global cost, and the first column excludes a common orthogonal certificate at 3.317. [Integer check](checks/erasure_stars.py).

## Reproduction

For M100.137–138 run from this directory with the project settings. The last minimum numerator is 99998267960963 at scale 10^14. These finite checks do not verify the asymptotic argument.

```bash
set -eu
dir=$(mktemp -d)
trap 'rm -f "$dir/flexible"; rmdir "$dir"' EXIT
python3 -B -W error checks/flexible.py
clang++ -std=c++17 -O3 checks/flexible.cpp -o "$dir/flexible"
"$dir/flexible"
```

From this directory run `python3 -B -W error checks/stopped_prefix.py` for B157. The examples check the finite reduction. The asymptotic proof is written.

[Run the checks](checks/README.md). Keep the downloaded input outside the repository.
