# Independent checks and limits

The construction specialist checked the pending suffix levels
and first-return equation, then reviewed the switching proof.
The unique normalized coloring is required to pass from the
displayed matrix family to every full-support assignment. The
integer scan establishes this separately. Wick reproduced the
114688 cases and the exact eight-level comparison.

[Exploratory CP-SAT model](../scripts/synth.py) allows all 49
positions including omissions. Each 2 by 2 cyclic box times a
source clique has capacity one. These cliques cover all pair
conflicts. Each source clique projects to a separated square of
size at most 10. Rotation of the emitted axis permits a root
occurrence at emitted zero. The fixed positive column is the
displayed Perron column rounded to millionths. Wick reported
OPTIMAL at 3164247 in millionths. This is solver evidence about
one column only. No upper bound on other supports follows.
The emitted witness by rows was

    22 30 43 51
    14 64
    03 24
    02 35
    01 45
    10 56
    16 66
    05

The Opus review questioned preservation of the full numerator
under deletion. The [envelope proof](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ENVELOPE.md)
now spells out the inequalities and the reviewer's Lovász gap.
The proposed correction at .647 conflated two implications.
The [interior formula](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/INTERIOR_SLOPE.md)
gives about 3.2375 there. The stronger 3.259 comes separately
from [erasure](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ERASURE.md).

## G275 returns

Six Gemini sessions and one Opus review returned their main
reports. The two-part index went through B179 and S6. Follow-up
exchanges addressed the Ocean mixing rule and Fourier inversion.
These are checks of selected arguments. A session's receipt of
the index does not establish a full read of all linked proofs.

* **Phase.** The Gemini projection test inverts by Vandermonde
  on each overlap. Codex added the normalized inverse loss and
  the signed lifts. A specialist independently checked the
  arbitrary-length argument and another checked the fixed-length
  constants. Gemini confirmed the pullback identity. The
  [regression](../checks/phase_loss.py) compares physical and
  recovered residuals, the single slice and the hard correlations
  at lengths 1 through 3. This floating-point check supplements
  the algebra. Summing only the unweighted matrix defect has no
  justified rate transfer. A proposed flatness argument using
  a final Fourier tag controlled a vector norm, not each entry.
  The written proof needs only the unitary norm inequality.
* **Rigidity.** The proposed slice Gram telescoping uses the
  suffix marginal after deleting a prefix. A confusable suffix
  pair can have separated prefixes. Hence zero off-diagonal
  adjacent entries cannot be carried through the telescoping
  argument. The continuous-noise proposal still needs a positive
  extensive gap at nearly uniform marginals.
* **Geometry.** The [independent checker](../checks/twisted.py)
  uses seven cycle rows. Keep ordinary strong-product contacts
  except across row 6 to row 0, where contact means twice the
  first row-6 digit minus the row-0 digit belongs to {0,±1}.
  The optimum is 11 versus 10 without the twist. The fractional
  clique cover is 77/6 by explicit primal and dual certificates.
  Their ratio 7/6 is a lower bound on imperfection. Neither the
  ratio nor the extra point on this changed graph gives a
  physical gain. Require a legal return map paying for the seam.
* **Register.** Variable return depths and nonlinear terminal
  partitions need a common state compatibility rule at every
  duration. The suggested 367-word seed lacks a replacement
  with certified positive net growth. Retain the resolvent test.
* **Audit.** Gemini independently reconstructed the register
  characteristic polynomial, giving the cubic factor
  $x^3-2x^2-4x+1$ of the displayed quartic. Its numerical replay
  agrees on the envelope and shortening margins. We checked the
  one-site curvature proof and used unbiased grid rounding in
  [the shorter envelope](../phase1_moves/SMALLER_ENVELOPE.md).
  The suggested fourth-power cutoff assumed an upper bound of
  108. The [benchmark](https://teorth.github.io/optimizationproblems/constants/9a.html)
  cites a construction. We did not use that cutoff.
* **Ocean.** The immediate gain Gemini predicted from affine
  local improvements was unproved. Nonlinear later compositions
  and floors matter. The specialist proposed convex interpolation,
  which gives a componentwise induction. The coin uses the
  mixture's deterministic mean, never a realized denominator.
  A second reviewer checked the disjoint copies, aligned filters,
  two hull algorithms, round index and scales. The first attempt
  at the alternate replay hit an unused empty width. Returning
  an empty list there restores the original map semantics.
  The proposed extra isometry $(a,b,c,d,e)\mapsto
  (2-b,2-c,2-d,2-e,a)$ preserves the full 1352-word library
  as a set. Closing the pinned seed and lists under this map and
  the existing order-four map on Wick left 1352 words and zero
  misses of the 372 cover. The hull proof uses only the original
  four sign coordinates.

Run the two additional checks here from the campaign directory
with a single CPU thread and NumPy available for the first.

    python3 -B -W error checks/phase_loss.py
    python3 -I -B -W error checks/twisted.py

The supplementary grid and curvature margins use rational arithmetic.

    python3 -I -B -W error checks/smaller_envelope.py

## G276 · Common phases

The two-part indexed brief at 1b56933f7 reached B134 then B179
and the end of the index. Gemini's translation-average objection
identified the cost of early versus terminal interactions.
A mean over translations does not rule out correlated placement.
An independent specialist caught the same issue between early
layers. Codex used common suffix blocks, then a guard digit and
Fejér–Riesz factorization to suppress the terminal interaction.
The specialist checked the construction and improved the
cutoff to half the original fraction. Gemini reviewed the
quarter-length guard separately. Its observation on strict
positivity of the tracial terminal away from hard shifts is used.
The blanket claim for prefix-only shifts needed orthogonal
signs. Another specialist checked the signs, counting and rate
bounds and caught that the terminal term alone fails the hard
equations on the prefix. The final repair keeps the prefix
correlations exactly.

The alternative long constant-prefix proposal compared absolute
spectral probabilities with a bound on relative bias squared.
The DC probability divisor is essential. No conclusion about a
square-root bias cap follows from that proposal. Neither a
translation average nor a bad individual choice is a universal
lower bound on the cross term.

    python3 -B -W error checks/hard_phases.py

## G277 · Scalar and vector suffixes

Gemini acknowledged both indexed history packets, suggested the
nonlinear coset lift and distinguished complementary sets from
scalar flatness. For a union of $7^l$ cosets of a linear space
of dimension $s\ge l$, index representatives by j and write the
space in coordinates $(u,v)$ of dimensions l and $s-l$. Use
uniform normalized amplitudes with phases
$\zeta^{j\cdot u+v\cdot v}$. At each frequency summing over u
selects one j with factor $7^l$. The remaining sum has modulus
$7^{(s-l)/2}$ by squaring and summing the nontrivial linear
characters for each nonzero difference. Normalization gives
modulus one. Separation of the whole union remains an input.

The scalar reduction received an independent derivation. Codex
kept all three prefix shifts in Parseval. A separate reviewer
checked the complementary vector argument with complex Fourier
matrices. Using real Walsh matrices after thinning avoids doubling
the dimension. The exact replay checks path coefficients,
correlations and collisions for two alphabets.

Gemini's asserted diffuse tail cost lacks a hypothesis on its
distribution. On follow-up its constant bias violates exact hard
zeros and the claimed matrix norm bound lacks proof. In particular
a pair of opposite copies in the proposed prefix has negative
correlation at their difference with zero suffix shift, of size
$1/(2m)$ independent of length. An exponentially small constant
cannot fix this. Neither claim is used.

    python3 -I -B -W error checks/perfect_suffix.py

## G278 · Fixed source

Continued G277 with the new theorem and the previous indexed
history. Gemini identified the obstruction from long clocks to
fixed trace tests and proposed marginal-preserving resampling.
Its pentagon calibration missed the opposite phases. In the
two-phase clock emitting x then 2x modulo five with uniform reset,
opposite phases survive each transition with probability 3/5
(one new independent uniform letter). That sector has spectral
radius 3/5. Same-phase survival over two steps is 1/5. Hence the
full compression does not attain the same-phase value. We also
do not use the asserted rigidity of bounded-memory couplings.

Codex imposed the uniform de Bruijn chain to remove the external
clock and proved the maximum-fiber and local inverse formulas.
A specialist independently checked the marker argument and fixed
window spectral estimate, then reviewed the complete proof,
including changing periods, inactive intervals and conditional
entropy of local permutations. The dual inequality in the entropy
step follows from simplex elimination with diagonal scaling.
Neither marginal preservation nor a finite-window inverse costs
anything in the infimum. A uniform strict gain is still missing.

The [integer checks](../checks/full_shift.py) cover the guard
differences, periodic continuations and a width-two color rule.
The proof for unbounded width is analytic.

    python3 -I -B -W error checks/full_shift.py

## G279 · Adaptive gain

Gemini continued from the indexed history with Full shift,
Fixed marginal and Product observations. Two conditionally independent
views of one word under static product channels still form a static
product channel. Gemini's posterior identity follows by restricting
each soft kernel to a separated support, where it is the identity.
That does not give a uniform lower bound for the posterior modes.

One specialist independently obtained the noisy prediction special
case with W proportional to the soft kernel and checked the far-pair
criterion, sharpening the deviation term by symmetry. A second
checked the scaling dual, adaptive rule and clique transcript,
including the extra conditional information term. The latter
reviewer caught a possible overreach in using total variation to
extract a uniform mixture. The proof instead retains pairwise
minimum mass and fills the diagonal. The frame proof uses the low
entropy of the entire mark set to control conditional inputs.
A claim of equality for individual rules in (3) was removed during
derivation because the boundary comparison only gives one direction.
The strictness criterion needs only that direction.

[Checks](../checks/adaptive_gain.py) enumerate planes in three
dimensions for the first and second moment identities and test the
coupling on a nonuniform law with a zero. They do not simulate
asymptotic local rules.

    python3 -I -B -W error checks/adaptive_gain.py

## G280 · Complementary projections

Gemini first used compressed rank-three updates. The proposed
trace calculation equated a noncommuting alternating fourth
trace to a squared Frobenius norm and assumed control of a
fourth moment of diagonal scalings from a mean log bound.
Neither step follows. Its rank-one pentagon substitution also
required a change of kernel. Codex switched to a constant
factor off each retained set, so a leaf is exactly a block
update followed by posterior completion. A reviewer corrected
the coefficient in an early raw divergence calculation. The
replacement scales before comparing Gram matrices and the
reviewer checked the resulting bound with no partition-size loss.

Another specialist developed the disjoint-mask information
argument for the rank-three kernels. Codex adapted it to the
constant factor and sharpened the entropy estimate by also
charging the complementary bit class. Gemini checked the
0.01313 threshold and the shared-mask objection after receiving
the corrections. The use of single-site additive noise for
arbitrary projected marginals in an intermediate suggestion
requires stationarity of those marginals. The proof uses the
actual marginal scaling. The general inequality applies even
to non-codes, so entropy alone does not certify separation.

The [checker](../checks/block_resampling.py) encloses the
heptagon constant with rational bounds. Direct pentagon
enumeration gives about 0.07542 nats per site of conditional
information even with zero deficit. The unrestricted question
requires another input specific to the heptagon.

    python3 -I -B -W error checks/block_resampling.py

## G281 · Opposite bits

Gemini continued with the indexed history and the final G280
proof. Its decomposition of each local binary list into faces
for separated inputs is correct. Jensen supplies a lower bound
on the occupied fraction, not an asymptotic equality. A shift
between two lists identifies only their overlapping corners.
Fresh corners can enter. Neither stronger claim is used.

A specialist derived the individual adaptive collision bound.
Codex paired opposite experiments to recover the hard kernel.
A second reviewer verified the opposite channel and the
conditional linear example. The reviewer's initial fixed
leakage inference had the inequality backwards. Codex corrected
it and the reviewer confirmed the correction, including the
additional PSD leakage estimate. The last binary entropy
comparison uses the chain rule with ternary input and Pinsker.

The [exact checks](../checks/opposite_bits.py) enumerate report
probabilities including the quadratic irrational bias, and
test the third-word line argument in three coordinates. All
rate statements use the analytic arguments. The experiment
does not require generating rare events by rejection sampling.

    python3 -I -B -W error checks/opposite_bits.py

## G282 · Corner decoder

[Assignments](../phase0_blackboard/BLUEPRINT.md#g282--binary-corner-decoder)
and [proof](../phase1_moves/CORNER_DECODER.md).

Gemini corrected its earlier negative optimum for independent
posterior redraw. Fair noise always incurs zero steering divergence
and leaves two nonnegative terms, conditional entropy and expected
distance times log two. A negative score for one steering law cannot
bound the maximum. The new decoder uses a common corner from the
optimizing pair. The independent reviewer checked symmetrization
and extended the scalar inequality to all positive real exponents.
The proof needs only sufficiency of base four.

Gemini A derived the adaptive block formula. The normalized weights
in Jensen depend only on the first input block. This remains true
when past true symbols are revealed after guessing. Advice about
the entire input is charged separately and must be chosen before
the noise. Gemini B supplied an independent rational checker with
a different ten-word square. Codex checked both square witnesses,
the entropy argument and the maximization over weights. For the
last step the normalized probabilities are proportional to
the inverse z powers of the costs.

    python3 -I -B -W error checks/corner_decoder.py

### G282 C and D · Removing the guess

Gemini C supplied the square root formula including the independent
redraw step. I initially reported this step missing after viewing
truncated output. The complete argument included it. Gemini D separately verified the inequality. Codex checked
the entropy signs and reduced the scalar step to the earlier estimate
with effective base a squared over four.

Two secondary claims in C require correction. The upper estimate
on the optimized score itself certifies lower bounds by substitution,
so no decoder extraction is necessary. Also the cost need not be
concave. At a equal to 64 take v and w to be indicators of the two
diagonals of a binary square in the torus. Four times either cost
is $6+\sqrt{8194}>96$ from six singleton lists and the central
corner. Four times the cost of their midpoint is
$67+2\sqrt{130}<90$ from four outer corners, four edge lists and
the center. Direct summation over all 49 corners confirms the counts.

## G283 · Conditional redraw

[Assignments](../phase0_blackboard/BLUEPRINT.md#g283--what-grouping-can-save)
and [proof](../phase1_moves/SHORT_REDRAW.md).

Gemini A obtained the regular case from G282. For uniform input
the proof before the scaling step gives $J\le z\log C+
n\log(1+2^{1-z/2})$ for every z. Thus exponential regular
degree already forces exponential cost. B and C independently
tested small binary balls. Their diameter obstruction applies
to the induced bound. It leaves the ambient bound open.
A fixed exponent attaining the correct limiting root need
not give the exact ambient independence number at finite n.

D investigated the mixture entropy bound of
[Kolchinsky and Tracey](https://arxiv.org/abs/1706.02419).
Given X, two possible rivals induce uniform distributions on
subcubes. Their affinity vanishes for incompatible rivals and
equals $2^{-d/2}$ otherwise by the triple intersection formula.
A list-size penalty can overestimate the entropy attainable by
a stationary coupling. We used the coupling itself instead.

Codex proposed drawing a second rival conditional on the first
word and observation. E checked the argument and returned the
proof. Codex replaced the tail split with binary Gibbs weights,
checked both marginal identities and the factor one half in the
distance bound. Small information bounds the distance between
the two rivals. The distance from the original word to either
rival can still be large.

F independently implemented the [checker](../checks/short_redraw.py).
It uses exact rational probabilities for symmetry, marginals,
intersection sizes and forced sites, with floating point only
for the extra entropy comparison. The sampling laws need not
maximize entropy. The optimality step is analytic. Controls
include all 127 nonempty one-site pools and five square pools.
On separated codes including the pentagon controls the redraw
is diagonal. The theorem uses the binary boxes of the cycle
and makes no general graph claim for the Haemers control.

    python3 -I -B -W error checks/short_redraw.py

## G284 · Closing a translated walk

[Assignments](../phase0_blackboard/BLUEPRINT.md#g284--closed-walks-on-translated-codes)
and [triangle estimate](../phase1_moves/SHIFT_TRIANGLES.md).

* A's product between all-ones vectors permits unequal endpoint
  words. A repeated shift alone does not close a word walk. B's
  density assumption in the ambient group loses an exponential
  factor here. C's independent sampling of translated blocks with
  pair energy p gives at most the usual reciprocal-energy test.
  Merging adjacent masses shows that a finite block cannot certify
  theta that way unless it already realizes the bound.
* D observed that mere ternary-box triangle existence follows by
  averaging the list sizes. E tested local restrictions, which
  do not control the unrestricted sum. G supplied the weighted
  calculation with arbitrary shift laws. The probability estimate
  separates the shifts and original words, with no required Hamming
  separation of the shifted outputs. We dropped an unsupported
  alternative bound on the sum of squared neighborhood operators.
* F checked the triangle constants. The proposed rational 0.555
  lies above the PSD endpoint, so the worked PSD example uses
  0.554. For bounding nonnegative walk sums from above, 0.555 is
  valid. Indeed u is the unique root in (0,1) of
  $u^3-2u^2-u+1=0$ by the triple and quadruple angle formulas
  at $\pi/7$ and monotonicity. I's initial recurrence counted
  walks on the line. Codex corrected it to wrap modulo seven
  before testing all inequalities.
* J incorrectly divided the trace by the theta power. The trace
  is M. K confused theta with the number of shifts. L was given
  the exact one-site Gram matrix and the corrected path argument.
  The binary product control matters even for the aggregate weight.

    python3 -I -B -W error checks/shift_cycles.py

## G285 · Three shifts

[Assignments](../phase0_blackboard/BLUEPRINT.md#g285--three-shifts-and-cardinality)
and [combined proof](../phase1_moves/TERNARY_FILTERS.md).

The starting point is the orthogonal representation in
[Lovász, On the Shannon Capacity of a Graph](https://people.orie.cornell.edu/miketodd/cornellonly/or637/lovshannon.pdf).
The new comparison needs to control every eigendirection of the
average. The Fourier handle by itself gives only the lower bound.

* A isolated decay at high Fourier weight. B and K checked the
  complementary umbrella obstruction. C and D explored positive
  eigenvectors and common intersections. Their separate pointwise
  estimates did not yield an exponential ceiling. E's uniform
  component requires a full-support law, absent for three shifts.
* Codex proposed factoring the shift average through modified
  orthogonal representations. F found a pair of tilted filters
  and G checked the split for a mixture of the original spectrum
  and a shift by one. The alternative representations must use
  all seven frequencies before restriction to five.
* H returned the rational enclosure. We corrected the coefficient
  test to use the squared Euclidean norm. The bound 0.99 fails
  for weight one on frequency 1. The bound 199/200 works at both
  nonzero distances.
* Codex proposed random restriction to two frequencies at each
  site, followed by a fourth moment. I's bilinear induction
  sharpened the loss from 24 to less than 29/4 per active site.
  J separately checked the homogeneous argument. Codex combined
  the diagonal inequalities on the top eigenvector. A separate
  specialist confirmed the signs, shifted indices, weighted product
  inequality and final exponent. We added the missing definition
  of the norm parameter.
* M supplied the checker for actual averages on all 28 nonempty separated one-site
  codes, the seven-word slope-two square and the product control.
  These eigenvalue checks use floating point. The filter constants
  and interpolation exponent use rational arithmetic. The product
  control violates the proposed comparison for **binary** shifts
  as expected. The cycle-specific estimates have no implication
  for the Haemers graph. On the pentagon a theta-attaining code
  saturates the common handle under every shift.

    python3 -I -B -W error checks/ternary_filters.py
    python3 -B -W error checks/ternary_matrix.py

L reviewed the combined proof and confirmed the 1/800 exponent.
The suggested joint clique inequalities do hold. Codex checked
that uniform diagonal slices defeat their proposed use as a
standalone upper bound, including if all clique sums are tested
together. The [counterexample](../phase1_moves/TERNARY_FILTERS.md#what-is-lost-on-replacing-slices-by-arbitrary-positive-matrices)
explains the next decision.

## G286 · Slice frames

Gemini via agy handled strategy and inverse tests (A,B), moments
(C), constructions (D), frame design and estimates (E,F), exact
numerics (G), the rectangular test (H), assembly (I), integrated
review (J) and the balanced cover audit (K). The strategy session
had the indexed history. Focused sessions received narrower briefs.
A,B overlapped [phase loss](../phase1_moves/PHASE_LOSS.md).
Tuple weights alone lose Cartesian consistency and uniform sampling
has a degree cost. Neither argument supplied the rate implication.

Codex used the frame proposal with a smaller prefix fraction,
exponential slack and threshold 1.12. The probability estimate
takes a union over every possible label, avoiding conditioning
on a random label. J and a separate Codex reviewer checked the
one-split proof. We clarified when the last column is untouched.
The numerical script was adapted to the actual 0.001 fraction.
It checks scalar margins, not the asymptotic proof.

J stressed that Parseval holds even without separation and shift
inversion is ill-conditioned. We replaced H's proposed balanced
sampling argument with complementary Fourier supports and counted
shared samples in the second moment. K confirmed this cover and
objected to discarding samples from common types. We retain every
sample. Only the permutation pool changes, losing at most exp(m)
out of at least exp(1.12m) positions per common type. This doubles
the probability bound at most. No assertion across different splits.

    python3 -I -B -W error checks/slice_frame.py

Gemini L reviewed the revised proof including the frozen rows and confirmed both estimates.

## G287 · Walk gain

Gemini via agy handled indexed strategy (A), closed frequency walks
(B), the construction route (C), walk returns and audits (D–F),
arbitrary law arguments and mathematical writing (G,H), the gain
comparison (I) and integrated review (J). The indexed conversation
was reused for A,E,I. Focused sessions had scoped briefs.

A and B could sum over origins, but subtracting one annihilator
on a whole word and then tensoring a one-site subtraction gives
different cross terms. No search on the resulting one-site model.
C's variational cost alone did not construct codes. D and E
observed that revealing all but one increment per site in an
exchangeable walk gives the same law in adaptive order. F's
inference from an average error to each site was unsupported.
These proposals led to keeping the full conditional channel cost.

G,H derived type and scaling arguments. We use H's norm identity
and entropy dual, correcting a ratio outside the support. The
separate Codex reviewer checked rounding and proposed nonuniform
sampling. Codex extended the estimate to arbitrary Fourier energies
and all walk steps. I checked the six-step binary proof. The
reviewer then proposed pooling the two frequencies of magnitude one.
The proposed comparison fails for large walk order because
the ratio of the squared first eigenvalue to the second exceeds
one. Codex split the argument after step three. Both the reviewer
and J confirmed the corrected five-step proof. J also checked the
channel estimate with all sites observed. The checker certifies
the rational margins, leaving the operator arguments to proof.

    python3 -I -B -W error checks/slice_frame.py

The contraction requires the heptagon spectrum. No claim is made
for arbitrary graphs. On a theta-attaining code the hard gain
vanishes and relative contraction gives no contradiction. This
is consistent with pentagon controls. No rank comparison on the
Haemers graph or intermediate complement bound is used.

Gemini K checked the unread-site extension in Section 5 and
the adaptive cost. A transcript divergence lower bound has
to exceed the accumulated cost at the stated coefficients.

## G288 · Prefix noise

Gemini via agy supplied indexed strategy and the posterior
conflict identity (A), clique cost (B), the construction review
(C), additive channel and moment arguments (D–F), prefix
estimates and endpoint objections (G,H), the simultaneous proof
(I) and audits (J–L). The strategy conversation carried the
indexed history. Focused sessions had separate briefs.

The higher-step clock multiplier from C changes the score at
the same time as the multiplier. No improvement follows without
new inputs. D proposed replacing the unread input on stopping.
That changes the code law. The proof fills answers on the actual
input instead. H pointed out that the maximum of expected
prefix sums misses the expected maximum at order one.
Codex introduced the path-dependent normalization and the tilted
noise test to treat correlated laws. I drafted that proof and J
audited the result including the grid. We fixed the first
marginal in the joint optimization. A separate Codex reviewer
checked the moment recursion, the normalized prefix argument,
and extended the state count to adaptive reading order.
K checked the last two applications. The maximum-code estimate
requires a clique preimage. The original ternary walk lacks it.
The general minimization uses no clique restriction.

A's posterior balance, the sequential sum estimate and an
independent derivation give the final prediction test. Gemini L
checked normalization and the tower property. The independent
reviewer gave the binary divergence improvement. On B conditional
laws can retain excess center mass. Neither review supplies
independence or a guaranteed extensive prediction advantage.

    python3 -I -B -W error checks/prefix_noise.py

The replay checks rational signs and a two-level correlated
example. The general argument is analytic. The tree proof uses
translation symmetry and separation at the first differing
block. At a theta-attaining rate the endpoint permits zero loss,
as required by the pentagon controls. No inference uses a
universal rank bound or a complement estimate.

## G289–291 · Fork location and common checks

The G289 inline packet was truncated inside S4. It supplied the
varying affine checks idea, without a construction at the target size.
G291 received the indexed history from 588caaabe in two parts,
confirmed both end markers, overlap at B49 and S6, and reviewed
the [proof](../phase1_moves/PAIR_CUT.md) through the two regimes.
An independent Codex reader checked the posterior lift, early forks
and Hölder exponent. The reader questioned whether an additional
state-count factor was needed. It is already paid once because the
log count is at most a constant times n squared times S for
$S\le7^n$. The proof now makes this explicit. The final equivalence
follows by repeating a fixed base on the relevant side of the threshold.

G291 independently confirmed the unique gain description. Codex
derived the [shared check bound](../phase1_moves/SHARED_CHECKS.md).
Run from the campaign directory

    python3 -I -B checks/shared_checks.py

This tests the triple quotient and all pairs of check spaces in
dimension two. The general enlargement argument uses random ordering.
Neither the fork theorem nor this construction test implies a gap.
G291 suggested benchmarking soft lists against the true independence
number at the same length. The extraction guarantee cannot exceed
that number by definition. Failure at small lengths cannot rule
out an asymptotic family. The relevant target remains a growing
family with sublinear total loss. A strictness argument using exact
global minimizers must still prove the entropy floor in seam S1.

## G290 and G292 · Critical fluctuations and singularity

The G290 packet ended inside S3. After the overlapping replay from
B151 Gemini confirmed S6, both end markers and the prior SHA. It
withdrew the tilted-law objection. Expectations in the reader
bound are taken under the true posterior, and the interpolated
weights are unnormalized. The finite derivative at a deterministic
minimizer can lose a linear term near a tie. See the explicit
rounded critical schedule in [empirical fork](../phase1_moves/EMPIRICAL_FORK.md).

G292 confirmed 528acf3c8, the B47 overlap, S6 and both markers.
G290 and a separate Codex reviewer checked the minimizing cut and
Brownian limit. Selecting the cut can change the noise law. We
use joint relative entropy, charging each possible cut separately
before summing. G292 independently derived the suffix estimate
and improved the two-state reader's loss to c. It obtained the
positive-drift logarithmic bound, then checked the coordinator's
bounded mean refinement, cyclic maximum identity and arbitrary
coordinate-set inequality. No microscopic Brownian tail estimate
is used.

G292 checked [retained energy](../phase1_moves/RETAINED_ENERGY.md)
including the need to stop only at block boundaries. G290 audited
the fixed-block [infinite source](../phase1_moves/SINGULAR_OUTPUT.md)
criterion. Separation at arbitrary deterministic unbounded lengths
works by passing to a sufficiently sparse subsequence. The higher
moment and finite entropy conditions are equivalent as existence
statements, with no such upgrade claimed for an individual law.

G292 checked the deterministic type normalization, rare output
argument and [Fourier mask](../phase1_moves/FOURIER_THRESHOLD.md)
including selection for all frequency weights. A proposed relaxed
example had the wrong mass at frequency zero and lacked consistency
across lengths. It supplies no input process. The tree construction
needs translations preserving separation. Its individual block
marginals need not be uniform. We use a fixed base and bounded
padding for finite minima at lengths between separated prefixes.
A finite minimum greater than one at every length does not imply
unboundedness.

Run from the campaign directory

    python3 -I -B -W error checks/empirical_fork.py
    python3 -I -B -W error checks/fourier_threshold.py

The walk, type variance and rational margin controls are exact.
The small Fourier comparisons are numerical. The general statements
are written proofs. Neither side of the capacity interval changed.


## G292 to G295 · Masks and sequential predictions

- **Sequential memory cost** — Proves $\inf_{X\ \mathrm{regular}}\limsup n^{-1}\log V_n(X) = (\log D + \gamma - \log\Theta)_+$ for $1 < D < T$ and $0 \le \gamma \le a\log\Theta$, matching Bernstein translation upper bounds with binary-subtree lower bounds.
- **Multi-cut mask recovery** — Proves $\sum_{t=0}^n c_t \le 2LE$ for arbitrary word-dependent orders via a single tilted mask, gives linear divergence $E \ge (m+1)/(2L)$ on fixed-base trees at $R = D$, and constructs a regular tree with uniformly bounded all-order cut sums and exponentially growing full energy for every $D < \Theta$.
- **Erasure thresholds** — Computes the $O(1/\sqrt{n})$ Brownian-maximum critical window and posterior phase transition at $r_* = \log R / \log(7/2)$ for fair-bit additive noise, and separates $r_*$ from the mean-collision threshold $r_2 = (R-1)/(5/2) < r_*$.

G292 reviewed the erasure calculation. G293 checked the tilted
mask proof, component translations and the uniform row estimate.
The fixed-chain referee used likelihood ratios for diagonal
charges. For word-specific cuts the first word fixes the test
and the second word is independent. Using the second word to
choose its own test would invalidate this step. The mean below
one uses the restricted masked kernel at z below one.

G295 caught the missing unit wager for delayed starts. We added
it to the finite dictionary, made the leaf pruning explicit and
carried the good-tree condition through the erasure limit.
The original prefix proof counts all seven-letter outputs for
each mask. The smaller count in the review is available after
identifying outputs equal on revealed sites. Either count gives
the same logarithmic overhead. G293F's path count applies to
credited paths even if the sink still earns positive payoff.

G294 supplied the small controls. Run from the campaign directory

    python3 -I -B -W error checks/width_and_cuts.py

The decomposition and wagers use rational arithmetic. Kernel,
entropy and fractional-power checks are numerical. The examples
do not certify the asymptotic assertions or change either bound.

## G297 to G304 · Arbitrary lengths and a fixed split

G297 received the indexed history through S6 with B38 and B39
overlap. Its terminal clique count applies to credited words in
a state. A partition of the whole cube into that few cliques
would itself be impossible. We do not infer an obstruction for
general programs from the clique count. G297C confirmed that
integer multiplicities preserve the pruning lower bound.

G299 used edge filters. Counting the full leaf budget at the
split wasted the later growth in width. G299B checked the
correction using the smaller of the branching and leaf counts.
Its random occupancy heuristic for permuted codes is unnecessary.
G300 supplied the weighted proof allowing arbitrary triples,
even on inputs with repeated suffixes. In the numerical controls
nine separated words can leave only three distinct suffixes.

G298 proposed reversing the redundancy blocks. G302 checked the
argument and caught a positive concentration exponent at the
initial 0.19 truncation. At 0.18 the exponent is negative.
We use a fixed systematic fraction and padding. This disproves
general transfer of the exact exponent, without deciding transfer
at the earlier D equal to three.

G303 derived the fixed-split proof from the systematic construction.
G304 independently checked the random suffix shifts and derived
the single-suffix version. Keep the prefix constant for a fixed
attainable rate and take the limit in length first. The two tests
have different normalizations. Counting a single word provides
the elementary lower bound for the equality test. Any numerical
advance needs an additional argument.

Run G301's controls from the campaign directory

    python3 -I -B -W error checks/finite_width.py

Subtree optimization, prefix averaging and reverse log intervals
use integer or rational arithmetic. Fractional powers are numerical.
The optimized suffix value counts credited words. Completing a
partial trie can only add hits. No computation asserts global
optimality for the sequential program.

## G305 · Three hits per box

The first report missed the reduction to four letters and called
the three-word case open. We rejected that conclusion. G305B
rechecked the restriction and bipartite covering proof. The
finite width replay verifies the comparison to 3.257 by integer
powers. Random alteration treats duplicates separately. The
resulting sets need not be separated.

## G306–G315 · List constraints and adversaries

The [tuple proof](../phase1_moves/TUPLE_LISTS.md) replaces the
union over boxes by counting compatible tuples. G307's original
first moment overcounted witnesses. Local repair cost estimates
from G308 do not exclude cheaper repairs. The strict gap test
uses a minimum with capacity. We rejected any inference from
a lower bound below theta to nonattainment by all codes.
The geometric series uses R strictly larger than D, including
on C5. The calibrated strict example G27 checks that a general
transitivity argument cannot imply equality. We checked the
involution against all entries of build_g27 and the integer
power comparison directly. The proof assumes no linearity or
product structure of an optimizer, including keyed-flat and
W32.3 controls.

Replay from this campaign with
`python3 -I -B -W error checks/list_crossing.py`.
We corrected the upper endpoint for a negative logarithm,
checked the two-level moment and the threshold comparisons
through 103, and reran finite_width.py and the calibration
self-test. A single box cannot obstruct all suffixes since
each triple contains an independent pair, so the coloring in
the [block proof](../phase1_moves/ADVERSARIAL_LISTS.md) fits
even inside that box.

G311–312 identified the sparse case. The code may depend on
the prescribed family. G313's concentration step is unnecessary.
G314 also considered a split defined by capacity, which cannot
be substituted for the known theta split. G315 uses the moment
for one fixed product and sums expectations. We checked the
repeated paths, corrected the integer cell widths, handled small
target rates by coloring and used strict slack only for positive
excess. A bad coordinate projection for one order of a tree
does not disprove a rate for unrestricted codes. Neither the
moment argument nor its matching cover settles arbitrary
nonproduct tests.

## G306C and G316 · Which suffix constraints survive?

The indexed worker matched one clique. G316 supplied the weighted
color proof. We verified the two integer slack comparisons,
balanced all colors using surplus classes, and checked necessity
for a shared separated pool. At L one or two the exact integer
color count matters. The full suffix graph recovers the original
minimum. G306C's proposed ban on all independent shifts was too
broad. The [marking argument](../phase1_moves/SUFFIX_COLORS.md)
covers heterogeneous proposals with fixed conflict orientation,
and controls only the expectation after the indicated deletion.

## G317–G326 · Closing cycles

G317 confirmed B179, S1–S6, END INDEX and the attached proofs
after the CLI truncated the initial packet in S3. The balanced
reduction holds. We rejected the claim that a non-common pool
is necessary for equality. A pool made from a sequence of
near-optimal codes suffices if capacity equals theta.

G318's path criterion is sharp for the minimum fiber up to the
threshold. We replaced the coarser total-size comparison by
G319's type optimization, verifying it directly with a
distribution on path edges with uniform marginals on each
parity. A strict separation of the two rates requires slack
in the fiber bound. G320 correctly computed the worst retention
for equal sizes. Its assertion that capacity always lies below
the fixed-list threshold fails already at L one. We restricted
the repair optimality statement to the range where the initial
balanced construction attains the unrestricted projection bound.

G322's overlap witness rules out disjoint expansion. G323 found
a switched pentagon class of size nine after closure. We replayed
the same four switches for seven and found 28 words. G324 caught
the need to delete a second line in the proposed general formula.
G325 verified a greedy disjoint-pool argument. The exact binary
translate decoder removes its packing loss, and a separate
terminal map avoids reserving words. Last difference proves
the coloring, first difference proves separation. These tests
assume no linearity even for a nonlinear input code. The
construction is specific to the cycle and path pair. It does
not equate capacity with theta on any calibration graph.

Replay from this campaign with
`python3 -I -B -W error checks/list_crossing.py` and
`python3 -I -B -W error checks/triangular_colors.py`.
The second test checks all colors in its finite cases. The
arbitrary-length proof is in [triangular colors](../phase1_moves/TRIANGULAR_COLORS.md).

## G330 · Independent review

G317C proposed pinning interior vertices to weight one in the scalar energy relaxation, which survives because isolated vertices have unit row sum and zero cross terms. G321 independently recovered the sizes 9 and 28 on five and seven. G327 established the single-tree and two-tree recurrences for parity trees, though its finite-test inference of C5 asymptotic branch alternation is rejected because small-length ratios can exceed the putative target without forcing eventual alternation. G328 constructed the balanced-sign ordered-tree coloring controlling Lovász energy, and the coordinator strengthened this to exact row restrictions under deletions of arbitrary word entries and repeated random labels in the triangular architecture.

G329 verified the fixed default count. We checked that all free blocks are bounded jointly by one application of theta. The gain bound vanishes for growing near-record bases. It does not eliminate gains from other assignments.

## G339 · Projected energy audit

Across G331 through G338 the campaign systematically closed off successive relaxation families. G331 analyzed the uniform pattern baseline, G332 treated common tails, which cannot be assumed for all assignments, G333 introduced the random decoder perspective, and G334 through G336 mapped the branching structure of multi-tree recurrences. G337 then leveraged pair convexity of the normalized Lovász kernel to construct balanced-sign colorings achieving both clique-LP rate $q/2$ and pinned projected-energy rate T, while G338 separated the question of testing the full Lovász theta SDP on $C_q^n[S]$ as the remaining live avenue beyond fixed ambient kernels.

The proof uses balanced signs with a dummy for odd class sizes. The geometric sum accounts for rounding. Every projection uses one fixed edge per deleted position, including after restriction. No extension to arbitrary branch-dependent edges is asserted. The clique induction allows empty trees and real prefix weights.

## G345–348 · Full theta versus the ambient representation

G345's conditional law for the mask 024 kills every nonconstant low mode. G346 supplied the orbit dual. We extended it to all masks on Wick CPU. CLARABEL and SCS returned objectives near 36.37966 for 024, with small negative minimum eigenvalues. Neither numerical matrix certifies the result. G347's draft elimination mixed an updated upper triangle with stale lower entries. The integrated [checker](../checks/slope.py) reads only the upper triangle and subtracts a rigorous rounding allowance. It passes all 18 representatives. Zero weights and the same 024 weights with bound 36 both fail as negative controls. G348 checked the Fourier law, rounding and symmetry. The equal-slope case needs the separate signed-sum argument. The [proof](../phase1_moves/SLOPE.md) includes the shared-input induction and the conditioning cost. The rate for unrestricted codes remains open.

## G349–353 · Optimal face and weighted mixed roots

The full-history packet was truncated in one call and split across two readers. The projected energy audit suggested an additional cover-transfer theorem. This is unnecessary because the triangular construction already transfers the one-tree rate to unrestricted capacity. The single-prediction review independently singled out unequal slopes, resolved in G346–348. G349 checked the weighted reduction. The fractional cover uses the theta-body maximum convention. A single good ratio says nothing about the limiting rate.

The uniqueness review supplied the dual interpolation and a square primal perturbation. Matching moments on the entire tensor grid extends strict complementarity to every length. G350 and an independent elimination found the same three full ranks. G351–352 led to the exact [one-point certificate](../phase1_moves/THETA_FACE.md). Local diagonal perturbations alone would not establish a zero diagonal entry. The restricted induced graph witness does.

## G354–364 · Causal parity and common suffixes

G354–355 revisited the indexed history and the entropy identity.
G356 supplied the clique dual. G357 conflated parity vector recovery
with sequential information. G358 checked the pentagon failure and
G359 gave the announcement construction exceeding the one-parity
rate. See the [two-block audit](../phase1_moves/CAUSAL.md#audit-of-the-two-block-triangular-construction).

G360–362 developed and checked the [edge test](../phase1_moves/CAUSAL.md#three-consecutive-edges-at-the-same-prefix).
The integrated checker uses integer dual inequalities after SciPy
discovery. All 4,550 objectives passed locally. Replacing 3.317
by 3.000 in a temporary copy failed an endpoint inequality.
G363–364 informed the weighted cover and product control. Direct
Jensen averaging gives the overlap bound. Ordinary records have
simultaneous partial injections on every axis, while the causal
argument uses weighted suffix laws for a specified order.

G365 checked the [prefix extension](../phase1_moves/CAUSAL.md#every-prefix-length-at-the-same-record).
The limiting lower threshold for the mean least probability is
about 0.001203 by inversion on [0,1/7]. Keep the epsilon dependence
at finite records. On the pentagon the corresponding base from
Hölder is 5^(3/4)/sqrt(3) < 2, so the same calculation gives no
positive threshold. Uniform unconditional marginals alone cannot
certify the conditional test.

## G366–370 · Realizing shared laws and testing cuts

G366 found the early same-parity leak in a one-coordinate-per-edge
encoding and repaired it with a preliminary parity bit. G367
recovered the width-four star constraint from W9.2. Assigning 6
to a center and 1 to both neighbors gives the shorter simultaneous
[construction](../phase1_moves/DOUBLE.md). G368 checked the
ordered-pair count and the distinction between the two graph
products. An efficient induced complement is impossible, while
extra separations are allowed in genuine codes.

G369 checked the two-shore argument and suggested extending beyond
cycles. Summing the smaller marginal endpoint per forbidden pair
controls expected marks directly. Counting active nonedges handles
arbitrary fixed alphabets. G370 audited the uniform fixed-round
limit, the covering conversion and the random construction with
an extra tag. The integrated proof removes the tag by averaging
translations of the inserted code. This last strengthening uses
the subset inequality on the unchanged old words. It preserves
near-optimality and makes no claim of exact maximality.

## G371–375 · Predicting from both directions

G371's valid symmetry test for the unrestricted objective is
$D_e\ge g(C(V)-C(\sigma V))$ for every coordinate permutation
and letter rotation preserving the code property. A binary pair
at each site can always be rotated into one parity. The suggested
five-edge counterexample presupposed an equally split optimum.
No such optimum was proved. Permutations also need not preserve
the new reverse constraint.

G372 tested choosing the four highest-weight children afresh
at each node. This loses the superadditivity used in the edge
argument. Take seven separated two-letter tags $w_i$ from
$\{0,2,4\}^2$. Split the words $(i,w_i)$ into $U,V$ of sizes
four and three according to $i<4$. Their adaptive norms are
four and three and the union has norm $c=(4^p+3^p)^{1/p}$.
Prepend $(j,w_j)$ to $U$ for each $j$ from 0 through 3, and
to $V$ for each $j$ from 1 through 4. The disjoint families
have norms 16 and 12. The combined norm to power $p$ is
$(3c+4)^p+3^p<(4c)^p$ by strict convexity, comparing the last
increment of length three with the increment from zero.
A two-child split alone would cost nothing under adaptive masks.

G373 audited the [two directions](../phase1_moves/BIDIRECTIONAL.md)
and monotone subsequence argument. G374 checked the alphabet
tradeoff and balanced pools. G375 checked heredity and the
matching argument, improving Jensen by restricting it to the
three-root group. The middle odd letter 3 is separated from
both endpoints of 60. Neither odd letter on the pentagon has
the analogous property. This identifies a distinction without
assigning it a rate penalty.

## G376–379 · Terminal comparisons

G376 supplied the split-maximizer control. Its final estimate
claimed growth below one from a bound that does not imply it.
The [integrated argument](../phase1_moves/TERMINAL.md) uses
the sufficient factor 5/3. G377 gave the last-symbol decomposition.
A terminal wrap need only have confusable middle strings. Equality
of those strings is special to the control.

G378 checked the common forward weights. G379 audited the discrete
recursion and supplied the two weighted substitution inequalities.
Keeping both endpoint rules gives the four-set optimization.
The corner lower bound follows by duplicating whole endpoint
sections in a restricted code. An individual middle cell cannot
freely replace another while keeping its row and column rules.
Real-valued product counts alone do not rule out theta equality.
The [checker](../checks/terminal.py) enumerates all admissible
one-letter middle quadruples and tests every reconstructed code.

## G380–385 · Reattaching both endpoints

G380's fixed markers and G381's product test motivated a physical
control with a maximum code on one side. G382 checked the product
and conflict counts. Rather than assume ratio convergence, the
integrated argument selects a length controlling all past and
future comparisons. A lower estimate below a target would not
prove the reverse weighted sum falls short. The total size gap
already distinguishes the control from a maximizer.

G383 checked the same-side comparison. G384 verified the stronger
physical matching argument. G385 audited the [combined proof](../phase1_moves/REATTACH.md)
through the intersection table and separated control. The final
marker calculation separates relative counts from absolute size.
In the finite three-rule example two bare tags failed prediction
because neither revealed the other. An intervening even key now
determines both before the opposite tag is read. It incurs two
actual coordinates and makes no rate claim.

G386–G387 examined core overlap and the consistency of reattached
headers. A proposed numerical example exceeded the shorter optimum
on the core, and independent competitors cannot simply be added.
G388 checked the joint matching arithmetic. G389 reviewed the
[Hall injections and reflections](../phase1_moves/OVERLAP_EXCHANGE.md)
and the fixed-letter control. The distinct witnesses can reuse
edges across tests. The finite check compares injections with
maximum replacement on every pair of separated one-letter sets.
