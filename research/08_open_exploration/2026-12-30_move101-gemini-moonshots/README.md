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

[Slice frames](phase1_moves/SLICE_FRAME.md) pass the projection and clique tests at one split.
Use the same Fourier coefficient at every occurrence of a difference
in the closed walks for the [ternary moments](phase1_moves/TERNARY_FILTERS.md).
The rectangular Parseval sum detects the frame example but is automatic
even for arbitrary word sets. Keep separation and phase consistency together.
For strictness seek a fixed moment bounded by exp(−n) on every code.
For equality construct codes with moments at least exp(−bn) for fixed b
along unbounded moment orders. Charge all losses from shift inversion.

## Evidence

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
