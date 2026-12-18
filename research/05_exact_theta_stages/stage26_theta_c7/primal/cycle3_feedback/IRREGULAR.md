# Irregular deterministic five-state feedback

We audited the archived 51-transition catalyst and tested two ways of moving away from it. We also recovered a deterministic relation of 47 transitions from the archived 47-transition Perron witness. Their exact transition rates are both below the lower-bound checkpoint for $C_7$.

| Relation | Row sums | Perron root $\rho$ | Per-coordinate rate $\sqrt\rho$ |
|---|---|---:|---:|
| Archived maximum-cardinality relation | $(11,10,9,10,11)$ | $10.205569430400<\rho<10.205569430401$ | $3.19461569369$ |
| Repaired deterministic relation | $(12,9,7,10,9)$ | $10.273686147724<\rho<10.273686147725$ | $3.20525913893$ |

The archived **unrestricted** 47-transition relation has $\rho\approx10.288514$ and projects to 44 distinct (source, physical output) addresses. A deterministic encoder retains one target at each address. All eight resolutions were used as starting candidates.

## Why the paths make a physical code

An arc $(i,w,j)$ emits $(\lfloor w/7\rfloor,w\bmod7)$ and changes state $i$ to $j$. For any two different arcs with equal or distance-two prior states modulo five and equal or adjacent physical outputs, the target states have distance two modulo five. Each listed relation has at most one arc per (source, output). Thus if two paths start together and first differ at some physical symbol, either their symbols already separate physically or the two states acquire distance two. This state difference persists on every subsequent confusable physical symbol. Distinct paths from a common start to a common end are independent words. The largest fixed-endpoint class has asymptotic per-step growth $\rho$, since the sum of all entries of $M^n$ is within a constant factor of its largest entry and has $n$th-root limit $\rho(M)$. Each step consumes two physical coordinates.

## Finite searches

In a deletion test we remove a prescribed set of old arcs. We keep every other old arc and enumerate **all** inclusion-maximal compatible additions among the 1,225 possible (source, letter, target) arcs, with determinism included. Nonnegative-matrix monotonicity lets maximal completions dominate their subsets. Taking all deletion sets of size $k$ includes the sets reachable after fewer deletions.

- From the deterministic 51, up to four deletions gave 664,548 maximal completions and 2,287 distinct transition matrices. Every root is below $10.205569430401$.
- From the eight deterministic resolutions of the archived 47, up to two deletions plus maximal completion gave a new deterministic witness with 47 transitions. From this witness, up to three deletions gave 106,062 maximal completions and 2,975 matrices. Every root in both menus is below $10.273686147725$.
- A coordinated destination-state change applies $j\mapsto\pm j+b$ to the arcs on one physical row or column strip, retaining the original target off the strip. We used every nonidentity permutation of that form, both axes, all seven starts, and widths 1, 2 and 3. Each of the 378 interventions is followed by all maximal ways of resolving conflicts between the two sides within the transformed arc set. The 51-relation gave 85,706 completions and 52,731 matrices, all below its row in the table. The repaired relation gave 57,726 completions and 40,030 matrices, all below its row.

The 51-relation already has two destination phases across the physical grid. In each of 21 saturated $2\times2$ squares the five transitions induce a state permutation. In 19 squares it is $j=i$ and in two it is $j=i-1$. Two saturated squares with different phases share a physical edge. The repaired 47 has six saturated squares distributed over three phases. The tested destination twists change many arcs at once but do not introduce new physical (source, output) locations. A construction introducing new locations on both sides of an interface lies outside this test.

All root comparisons use integer arithmetic. For an upper comparison $t$, the leading principal minors of $tI-M$ are positive. Elimination has positive pivots, keeps the off-diagonal entries nonpositive, and gives a nonnegative inverse. Consequently $(tI-M)^{-1}\mathbf1>0$ certifies $\rho(M)<t$. Each witness's lower comparison uses $\det(tI-M)<0$ and the positive leading coefficient of the characteristic polynomial. Different completions can have indistinguishably close roots inside the last displayed decimal interval; the checks give an upper bound on the full menu.

From the repository root:

```sh
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_feedback/check_irregular.py --full
```

[Deterministic 47-arc witness](deterministic47.json) · [Exact search and root checker](check_irregular.py) · [Archival sources](../../../../02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json)

## Switching the physical relations at every step

A single relabeling improves the archived general five-state Perron example. In its 47-transition relation replace every target $j$ by $3-j\pmod5$. The reflected relation remains independent and its transition matrix has characteristic polynomial

$$t^5-14t^4+40t^3-20t^2+9t-4.$$

Its Perron root lies strictly between $10.295652798537$ and $10.295652798538$, giving per-coordinate rate $3.208683966759\ldots$. The original archived rate was $3.207571388745\ldots$. These general relations may have multiple targets for the same source and letter. Once two paths choose different arcs from a common source, equal or confusable outputs force distance-two next states; the two paths cannot coalesce while remaining physically confusable. Thus fixed initial and final states give a true packing even when several arcs share a physical output.

Arbitrary time-dependent switching among the following generators has per-coordinate rate at most $\sqrt{10.301}=3.209517097633\ldots$.

- Either archived relation or the repaired deterministic 47, independently selected at every step.
- Their time reversals, with both endpoints multiplied by two modulo five to exchange the pentagon and its complement.
- Independent dihedral relabelings of the incoming and outgoing pentagon states at every step, with arbitrary choices at consecutive steps.

To prove the upper bound, take the coordinatewise downward closure in the nonnegative orthant of the convex hull of 186 positive five-vectors in 20 dihedral orbits. All state relabelings preserve this set. For each of the six base matrices $M$ and each vertex $v$, the certificate gives nonnegative weights $k_i$ of sum at most $10^9$ such that
$$1000\cdot10^9 Mv\;\le\;10301\sum_i k_i v_i$$
entrywise. Thus $M$ maps the set into $10.301$ times itself; convexity and entrywise monotonicity extend the vertex comparisons to every point in the set. The set is bounded and contains a positive vector, which controls the row sums of every product from above. This proves the bound at every period and for nonperiodic schedules as well. The upper result applies to the listed generators; the reflected lower witness is an ordinary stationary physical catalyst.

```sh
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_feedback/check_switching.py
```

[Integer switching verifier](check_switching.py) · [Invariant-set data](switch_certificate.json)
