# Private splits by convex interpolation

Gemini's Ocean session proposed rotating the private source and
moving some of its negative half to the other branch. The
[previous schedule](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_SLOTS.md)
selects a single unrotated source per pair. The specialist's
convexification removes the need for an actual subset of exactly
the desired mass. The following construction works for any finite
number of rounds and any price t in the audited scheme.

## The rule

Keep all public operations, tree addresses, active pairs and
widths fixed. For each available source j of the required width
take the lower estimates of the expected masses of its four-sign
bins, computed in units of $2^{-192}$. Let $W_j$ be their sum
and $Q_j$ the largest of the four sums over a negative sign in
one position. Let q be the scheduled source's first negative
sum. Use
$$
 B(q)=\max\{w:(x,w)\in\operatorname{conv}\{(Q_j,W_j)\},\ x\ge q\}.
$$
The private p and q branches receive lower estimates
$(\lfloor B(q)\rfloor-q,q)$, likewise for the two other pairs.
This dominates the original rule on the same inputs since the
scheduled source is feasible. The optimum is attained by a
single source or interpolation between two at abscissa q.
The rule uses previous-round data only, except in the terminal
forest, which reads the completed round.

## Why the convex hull works

Fix an optimizing mixture with mean $(x,B(q))$. Independently
of the realized earlier families, sample a source from this
mixture and rotate its public blocks by the power of f attaining
its $Q_j$. This preserves separation, the occupied width, exit
avoidance and weight. The profile of a block records its signs
under the four powers in order, so rotation shifts those signs.
Auxiliary positions stay unchanged.

With probability $q/x$ use the whole rotated negative part as
the second branch, otherwise use the empty set there. For $x=0$
use the empty set. The first branch always takes the complement
in the same source with identical placement. Each outcome gives
the required separation between the two parts. A negative product
sign forces odd reference parity for any contacting ordinary
word, proving separation from the even N. Empty roles are legal.
These are exactly the additional comparisons used in the
[private induction](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_AUDIT.md).

The bin estimates are lower bounds. In the split outcome add
the nonnegative bins for p and negative bins for q separately.
In the empty outcome add every bin for p. Averaging these lower
bounds gives at least $B(q)-q$ and q. Subtracting a lower estimate
of an actual negative mass from an actual total would be invalid.

Use a fresh independent realization for each disjoint factor of
a product, including private columns, public factors and fresh
completions. Within a plan reuse the identical realization at
every aligned public key (source, interval, orientation), in both
halves and across filters. Reuse a private column across all
rows and a private pair across all terms at its address. Products
use disjoint addresses, even if two calls read the same numerical
table. In sums dependence is harmless by linearity. Sign filters
act on bins, and a completion chosen by a bin uses a fresh copy
independent of its raw term. Thus the product and sum recursions
bound expectations by induction. Memoization reuses numbers only.
Reserve the maximum required finite spare length and pad by stars.
Every realization satisfies the decoding rules.

All masses are nonnegative. At the next round the incumbent split
on the new data still dominates the old split componentwise by
addition within each of its two parts. Applying the hull again
preserves this domination. Integer multiplication followed by
rounding down is monotone. Thus at the same price the final
expected lower estimate never decreases. A strict local gain
need not reach the terminal forest. If its lower estimate exceeds
one, some single deterministic realization exceeds one, and the
audited finite filling argument applies to that realization.

## Numerical certificate

Use the [pinned Ocean inputs and decoding](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_AUDIT.md#reproduction)
and the [existing private schedule](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_SLOTS.md).
Use rounds 1 through 100 unchanged. Then use the final public
route 1150 times with stream indices 0 through 1149, querying
the hull at each scheduled split. The terminal forest uses
index 1149 with the final histograms. Nothing depends on a
realization of the random choices. In the pinned directory with
checks and tmp set as in that reproduction, run

    python3 -I -B "$checks/ocean_mass.py" "$tmp/atoms.json" 3.258858884021 1250 --hull
    python3 -I -B "$checks/ocean_adaptive.py" --hull

The [integer evaluator](../../2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_mass.py)
uses a concave chain and a vertical query. Its lower excess is
$$
 130061176880465106110507416743467654339325342714067597/2^{192}.
$$
The exploratory loop requested up to 1282 rounds and printed
that request in its footer after exiting early. The first
observed positive checkpoint was round 1250. A fresh packaged
replay at exactly 1250 reproduced the integer above.

The [alternate evaluator](../../2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_adaptive.py)
checks the upstream manifest and uses its compiler. In memory
it replaces the private splitting step after 100 rounds. It
starts the upper boundary at the all-positive policy
$(0,\max W_j)$ and walks by maximum slope. This is equivalent
to allowing any decrease of the negative coordinate and
interpolating at exactly q. The two calculations share the
same input schedule, mathematical rules and decoding argument.

The alternate lower excess is
$$
 2071994088406360734932796155197100959456709833/10^{50}.
$$
Both values exceed .00002071994. Thus the audited filling
argument gives **$\Theta(C_7)>3.258858884021$**. This is
an extension of Pulikkoonattu and Shivaram's Ocean construction.
The numerical increase over the earlier private schedule is
$5\cdot10^{-13}$. It leaves the Lovász upper bound unchanged.
