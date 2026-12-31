# Assigned work and decision rule

1. Register synthesis tests mixed active and inactive returns.
   At a threshold t a legal table with positive prices v and
   Mv strictly greater than tv in every row gives physical
   rate above t by paths with fixed endpoints. An infeasible
   solve at fixed v excludes only those prices.
2. The Ocean chair designs simultaneous adaptive replacements.
   Require a repeatable private layout and a positive net margin.
3. The Fourier chair seeks an inequality requiring consistent
   phases. It must survive arbitrary lengths and actual codes.
4. The rigidity chair tests whether joint observations yield a
   positive deficit proportional to entropy excess at all lengths.
5. The geometric chair tests local-to-global gluing against the
   complementary suffix construction on growing graphs.
6. A separate Gemini session derives independent arithmetic checks.
   The adversarial reviewer tests the passages to asymptotic rates.

First run exact combinatorial checks on the 8-state register and
use an integer model to test altered physical transitions at frozen
prices. Maintain the distinction between feasibility, exact replay
of a witness and a certified impossibility. Any positive candidate
must pass independent legality and recurrence tests. If the fixed
price fails, use the actual feedback profile or a larger coupled
return. No fixed-size search is a proof for arbitrary hosts.

## G282 · Binary corner decoder

Use main 73970099a and the [decoder draft](../phase1_moves/CORNER_DECODER.md).
All three Gemini assignments are inline only. Codex reviews and integrates.

* A computes the exact score at every length for adaptive blocks of
  bounded size. Test input advice and show where joint guesses help.
* B independently constructs an exact rational checker for the one-site
  formula and square witnesses on both cycles.
* C uses the indexed history to attack unrestricted simultaneous guesses
  across growing blocks. Ordinary small error can hide exponential cost.
  Give a rate implication after this cost or isolate the first missing step.
  A construction approaching theta would prove equality. A uniform score
  ceiling below theta would prove strictness.

* D checks C's proposed quadratic formula against the coupling proof
  at 1816e0683. Verify the entropy direction under posterior redraw
  and determine whether a construction needs explicit guesses.

## G283 · What grouping can save

Use b7c7d9f89 and the G282 proof. Inline Gemini assignments only.
Codex integrates. A fixed power of the normalized corner cost that
pays for discarding conflicts at every length gives a direct route
from pools to codes. The earlier single-symbol estimate still has
an exponential factor at every fixed power.

* A uses the indexed history to construct regular pools of exponential
  degree with negligible cost or derive a quantitative obstruction.
* B tests the proposed power against induced and ambient independence.
* C seeks an independent list bound from box intersections and a
  family measuring the sharpness of the degree dependence.
* D uses pairwise channel affinities to isolate short hard edges.
* E audits the alternative conditional resampling argument and derives
  a finite inequality, including the cost of rare tail events.
* F writes an independent exact test for the resampling identities.

A short-edge correction would shift the problem to comparing local
ambiguity with the rate paid by the pool. Check every claim on
diameter-two cliques and separated sets.

## G284 · Closed walks on translated codes

Use main 6d8008a1a and [Shift](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHIFT.md).
G283 charges nothing on a separated code. Apply the Lovász Gram
matrix to its translates. A bound on the top eigenvalue of the
average translated projection by a fixed exponential below one
for all codes would give strictness. Test lower-rate controls for
the same spectral behavior before investing in cycle counts.

Gemini through agy received the following inline assignments.
Codex chooses the implication and integrates the checked parts.

* A with indexed history and B examine compatibility around closed
  catalogues of shifts. C seeks constructions with correlated shifts.
* D and E test the triangle trace against repeated words and
  local counting. F writes the exact checks. G derives the general
  shift-law proof with simultaneous word and shift exclusions.
* H audits the long-cycle bound, including diagonal interpolation.
  I certifies the constants. J tests cycle existence and weight on
  products. K tests the path on six letters with two and three shifts.

## G285 · Three shifts and cardinality

At 66e641f1e the [path control](../phase1_moves/SHIFT_CYCLES.md)
retained norm one for two shifts. Ask whether three shifts
force exponential decay whenever the cardinality deficit is linear.
If so the norm criterion detects equality in both directions.
A counterexample would require tracking handle alignment separately.

Gemini assignments through agy are mathematical and inline only.
Codex reviews and integrates.

* A uses the indexed history. B tests ancillary projections. C
  studies positive eigenvectors. D seeks a large-norm construction.
  E handles a full-support reset as a control.
* F tests tilted Fourier weights. G verifies the two filters and
  derives the comparison for non-product codes. H certifies the
  constants with rational arithmetic.
* I and J independently check the fourth moment improvement and
  removal of finite prefactors. K audits the rate and slice claims.
* L receives the combined proof back in A's indexed session.
  M independently constructs the translated matrices. A separate
  specialist reviews the combined argument without changing files.

## G286 · Common phases across pairs

The G285 diagonal substitute discarded projection identities.
Enforce them even on exponentially many prefixes with exact ranks.
A frame can still separate all rare frequencies into distinct
copies, which erases their correlations while preserving the spectrum
of each projection. A word set has only one Fourier coefficient per
difference. Read these coefficients on a rectangle, then require the
same values everywhere they recur in a closed walk contributing to
a ternary moment. [Slice frames](../phase1_moves/SLICE_FRAME.md)
gives the precise separation and the size of the rectangle.

## G287 · A common law at every step

[Walk gain](../phase1_moves/WALK_GAIN.md) uses the same word law
on both sides of a walk. At two steps its entropy score is
equivalent to a freely chosen intermediate channel with a relative
entropy cost. The walk gain contracts uniformly even if the law has
conflicts. A hard observation can instead keep the remaining support
separated. The next comparison has to charge for any additional
information needed to distinguish the hard observations.

## G288 · Keep the posterior

[Prefix noise](../phase1_moves/PREFIX_NOISE.md) solves the
transcript-only minimization on translated trees. At the walk
parameters every channel can have sublinear payoff on the same
code. The endpoint restores the exact unknown capacity loss.
The construction also controls all sequential scores with a
price for the number of states. Apply that result to a second
word coupled to the first through the optimal unread posterior.
The reader knows the first word and the noisy answers. Its
retained information about the second word is charged.

## G289 and G290 · Lower-rate controls

Both inline read-only reviews use the indexed history at 588caaabe
and the full prefix argument. G289 asks for a same-code reader with
linear gain on arbitrary high-rate trees, or an obstruction, and a
competing construction. G290 challenges the proposed prefix minimum
for every A and the geometric interpolation of reader scores. Check
whether the first differing block localizes at the minimum.
A gain bounded below independently of the base deficit would improve
the upper bound. A threshold proportional to the deficit instead
requires a separate way to locate it.

## G291 · Audit the simultaneous estimate

At 588caaabe split the indexed history with overlap at B49.
Check all noisy subsets including those chosen after seeing the
tree, the orientation argument for early forks, and the exponent
for the reader interpolation. Compare G289's varying affine checks
as a competing equality mechanism. Inline read-only review.

## G292 · Fluctuations and the reader after the fork

At 528acf3c8, send the indexed history in overlapping parts and
the actual proof. G290's initial reply tried differentiating the
deterministic cut minimum before taking the length limit. At gaps
smaller than the fluctuation scale this may select the wrong cut.
Test the empirical prefix cost instead, selecting a cut from the
entire source and noise. For every deterministic noisy set ask
whether the optimal reader gain is its expected cost before the
actual fork up to sublinear error. A positive density with forced
linear agreement independent of the base rate would give the
strict ceiling in PAIR_CUT. If only the actual deficit controls
the gain, identify which additional fact about optimal codes is
needed. Check arbitrary adaptive orders and post-tree choices.

G290 and G292 continued in their own conversations. Test whether
bounded expected prefix length can replace the logarithmic regime.
Remove the coupling using retained mass and infinite noisy processes.
The required distinction is strict exceedance at a prescribed rate
versus equality there. Check pathwise fluctuations, consistency
between lengths, and simultaneous source selection. For the spectral
version test the nonnegative mask expansion and the rare-event
argument at an interior threshold. The finite target must distinguish
an unbounded sequence from a large constant.

## G293 · Contributions from many coordinate cuts

At 5b9835d1a G293 receives the index with overlap at B38 and the
Fourier and shared-mask arguments. Attack the finite minimum and
test whether distinct pairs must contribute more than a constant.
G292 separately checks the erasure entropy profile. Prior tensor
growth can disappear under translations. The proposed change is
to identify many disjoint contributions by recovering a cut from
the mask. Test arbitrary orders depending on the word. If totals
over cuts diverge for every separated support at one fixed z,
then the ceiling is 1+z(T−1). If cuts pay only on structured
families, identify the exact exposure required and test whether
rearranging the same blocks avoids it.

## Product tests and state budgets at 5b9835d1a

Inline analysis only, with the three current drafts as evidence.
G293D checks component translations. G293E challenges the product
test converse at the endpoint. G294 supplies independent small
Python controls, including the nonlinear pentagon. G295 audits
all three proofs and drafts corrections and review entries.
G293F takes the indexed synthesis forward. For every regular
source at D equal to three and state exponent log(T/3), seek
a positive exponent uniform in block size or construct sources
approaching zero. A gain depending on a fixed base is insufficient.
Use the failure of the same-law comparison for all orders and
test any proposed extra gain on a theta-tight control. Return a
proof draft or a counterexample with the first missing implication.

## G297 to G299 · Sharing predictions, 0f678f7bb

Use WIDTH at D = 3 and state exponent log(T/3), where T is
Lovász theta. Inline mathematics only. G297 takes the full
indexed history in two parts meeting at B38. Seek a way for
many prefixes to share useful predictions or a construction
making every such predictor ineffective. G298 independently
tests the converse on single finite codes. G299 attacks the
construction side using the failure of injective tracking.
Demand an exponent uniform over block lengths or an explicit
obstruction to the implication. Separate finite inputs from
consistent trees and check any new mechanism on the pentagon.
Return a proof or a counterexample and the first unresolved step.

## G299B and G300 to G301 · Changing the wager

The suffix tree only needs its leaf count in states after
branching. G299B recomputes the binary threshold and suggests
ternary wagers of exactly 7/3. This changes the premise that
a high wager must use only two letters. At state exponent
log(3T/7), G300 tests the implication for every finite code,
including repeated suffixes, and G301 writes exact small controls.
Inline only. Require the output exponent after all losses, a
pentagon calibration and the consequence for unrestricted capacity.

## G302 · Independent check of G298

At 0f678f7bb test the reversed translated tree against the
claimed extension of the regular-source exponent to finite codes.
Use fixed fractions 3/5 and 2/5, D = 3.3 and state exponent
0.41. Check the signs with slack. An upper exponent below the
regular prediction would exclude the general transfer, leaving
the zero-threshold question separate. Inline proof only.

## G303 and G304 · Matching the fixed split at 0f678f7bb

G303 audits and drafts the exact arbitrary-length reduction.
G304 attacks the upper construction independently. Unlike B73
we count hits of actual words in a prefix triple box followed
by a suffix tree. Fix suffix fraction lambda, triple wagers 7/3,
and give independent suffix translations to separated prefixes.
A systematic suffix makes each translated copy contribute at most
one path to a specified long suffix prefix. Does this attain the
integer-weight pruning bound simultaneously for every test?
Check the union, padding, rate costs and pentagon analog. Inline
only. If valid, seek strictness or equality directly on these hits.

## G305 · Fixed list size at the critical split

At 0f678f7bb with G304's suffix equality test, fix lambda
at log base three of 3T/7. The upper construction has exponentially
small expected occupancy when R is below T, permitting a constant
list size for every R below capacity. Does a fixed list size L
force a strict loss below T for all codes? Test list recovery on
each suffix fiber. Return a proof or the exact missing step, inline
only. This distinguishes reaching the supremum at a single L
from merely approaching it.

G305B checks the correction for L equal to three. First restrict
to four symbols at each site, then apply the four-symbol perfect
hash argument. Compare to the known heptagon lower bound and test
how any loss must scale with L for arbitrary sets.

## G306 to G308 · Plateau or improvement at e7969a09e

G306 receives the full strategic index in two parts with B38
overlap. Test whether separation across suffix fibers prevents
a plateau in the fixed-list rates. G307 attacks the converse,
seeking a uniform loss or rigorous obstruction. G308 attacks
construction by increasing the fixed list size and compares
gain to all repair costs. Unlike S1 this constrains occupancy
in each suffix fiber, while the random alteration obstruction
ignores relations between nearby fibers. An improvement over
every fixed list rate forces equality. A uniform loss below T
for all fixed lists forces strictness. Inline proofs only.
Distinguish a single family from maximizers, check the pentagon
and return a verifiable argument or first false implication.

## G307B and G309 · Altering tuples at e7969a09e

The earlier union bound pays for all boxes and forbids even
a single bad event. G307B charges discarded words instead.
G309 checks the stronger tuple count. Use SHARED_PARENTS but
count a coordinate with at most three symbols once, regardless
of its many covering boxes. Predict the ordinary random coding
list exponent can coexist with full separation up to the unknown
capacity. Verify all fixed L, bounded padding and both cycles.
Return a proof draft with the range of the resulting plateau.

## G310 · Independent checks of the crossing

At e7969a09e plus G309, use exact integer or rational intervals
to locate the first L whose critical alteration threshold exceeds
the reported lower bound. Check p_j at small j and the translation
count. A crossing is a converse target only. Return Python source
inline without running tools.

## G311 and G312 · Sparse overlapping tests

At e7969a09e distinguish all triple products from a cover by
exp(o(t)) (7/3)^t of them. G311 reviews whether one word per
box and suffix preserves capacity for every such family fixed
before code design. G312 tests a direct geometric obstruction
or construction, with consecutive triples as a control. The
premise changes from one fiber at a time to an adversary
designing a sparse family coupled across all suffixes. A loss
uniform over codes for even one such family at the critical
split gives strictness. Report exact quantifiers, collision
costs and the first missing implication. Inline only.

## G313 and G314 · Optimal adversarial cost

At e7969a09e with the sparse collision argument, replace each
single-letter test by a product over growing blocks of size
o(n). B178 allows low incidence, here incidence can be
exponential. G313 derives the minimax rate and G314 attacks
its boundary cases. Test whether an adversary can attain the
deletion cost by covering all L+1 subsets of enlarged cells.
Give a rigorous proof or the hidden gap, including the order of
quantifiers. This would identify the exact change in rate when
the number of tests increases, including the transition point
whose value distinguishes strictness and equality. Inline only.

## G315 · Moment proof

Replace G313's simultaneous concentration by a fixed test moment
with repeated paths. Sum the expectations before selecting the
code. Check subexponential budget factors and a direct coloring
at saturation. Return a proof for review.

## G306C and G316 · Suffix assignments

At 09afd9adc return both list results to the indexed session.
B60 warns against inferring collective compatibility from pairs.
Try to match the threshold simultaneously on a maximum suffix
clique and attack equality via proposals on conflicting prefixes.
G316 generalizes the clique test to arbitrary spanning subgraphs
via random partition of a translated prefix pool. Check both
cycles and the fractional chromatic threshold.

## G317–G320 · How much suffix adjacency is needed?

At 9fd0dbc13, B60 and the suffix coloring obstruction require
simultaneous assignments on overlapping cliques. G317 received
the full index in two pieces plus the tuple and coloring proofs.
Audit the balanced reduction and attack the full homomorphism
problem. G318 removes one edge in each of r suffix coordinates
and tests the transition for the minimum fiber and the total.
G319 sharpens the total via type classes and graph entropy.
G320 tests whether subcode repair can recover the loss after
opening cycles. A fixed-list converse that survives the relaxation
would imply strictness. A coloring achieving threshold would
exclude that relaxation. Inline only.

## G321–G323 · Repair beyond parity

At the same revision with G320, test arbitrary minimum path
colorings. Every color class meets every product of path edges
once. Can its separated subset after restoring wrap edges exceed
the parity rate? G321 seeks an arbitrary-length proof, G322 tests
the disjoint-box premise with an exact cover and G323 tries
nonlinear switches after the first counterexample. A universal
bound would exclude approaching theta by repairing this entire
construction with fixed positive path fraction. A counterexample
would reopen the construction, subject to the full rate cost.

## G324–G326 · Complete colorings

At 9fd0dbc13 plus the switched witness, check the general odd-q
formula with both removed lines (G324). G325 audits whether
triangular colors can carry full capacity in every class using
one terminal block. Compare greedy translate allocation with
exact disjoint binary translates. G326 writes independent
replay for the switches and the exact decoder. A successful
embedding invalidates any smaller uniform rate ceiling on a
worst color and transfers the converse to this restricted family.

## G317C and G327–G329 · The growth mechanism

With the checked triangular embedding, G317C attacks the new
linear constraints and reviews the common-pool correction.
G327 checks the tree recursion and mixed roots independently.
G328 challenges the scalar Lovász energy test even with exact
classes and prescribed isolated vertices. G329 checks a
count of runs when the decoder returns zero outside the binary
translates. Compare universal maps with maps inherited from a
given code. An upper bound restricted to a chosen small base
cannot constrain larger inputs.

G330 checks the path interpolation, triangular coloring, tree recursion and energy proofs together and drafts the audit and next decision.

## G317D and G331–G340 · Shared continuations

G317D received all changes to the confirmed full index and the checked proofs. Replace the single-tree scalar test by simultaneous tests on projections and ask which preserve continuation compatibility. Test full theta on two levels separately.

G331 through G339 at b5e7c3c88 establish that clique-only and ambient-kernel relaxations cannot separate parity-tree codes from the $q/2$ and $T^n$ benchmarks.
G337 proves simultaneously that balanced-sign path colorings achieve class size at least $c_1(q/2)^n$, clique LP rate $q/2$, and projected Lovász energy with pinned isolated vertices at rate T.
G339 verifies the G337 proof with only two minor exposition patches needed and proves that no fixed-depth clique-only LP induction can beat rate $q/2$ for any positive $w(k)$.
The barrier leaves open integral code structure, branch-dependent projections, and the full Lovász theta SDP on induced subgraphs $C_q^n[S]$.
Campaign focus now shifts from fixed-kernel and clique-LP certificates to testing the full theta SDP and integral coupling constraints.

## G345–348 · Two letters and a linear form

The fixed ambient kernel misses a strict loss even with a positive conditional law. Full induced theta detects it on all masks at slope two. The [shared-input proof](../phase1_moves/SLOPE.md) only charges rules on the entire set or inside paid fibers. B83 already warns against transferring fixed tests to global structure. Test the joint entropy of descriptions and errors on near-optimal trees, allowing full prefixes. A uniform saving below the proved cost per target implies strictness. If the errors have too much entropy, a fixed local gain alone cannot close the argument.
