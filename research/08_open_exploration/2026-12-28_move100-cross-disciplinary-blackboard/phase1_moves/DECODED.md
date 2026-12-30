# What a lower layer gives for free

[Harmonic inversion](LOCAL_FLIPS.md#what-harmonic-recovery-gives-the-decoder)
gets all lower moments from the full equatorial degree-seven data.
Here we drop the assumption that the receiver sees a field. We also
remove the artificial cost of [translations](TREE_LIKELIHOOD.md)
indexed by information already decoded. Unlike [cut information](CUT_INFORMATION.md)
we count just the next letter, conditioning on everything guaranteed
to be readable from the preceding noisy output.

Join supported prefixes if they are confusable, including equality.
Write $K_i$ for the component after i letters, with $K_0$ constant.
This is the maximal zero-error label. Any possible output is shared
only by prefixes in a single component, and any common label must
agree across each edge, hence each path. This concerns the standard
binary footprint channel $x\mapsto\{x,x+1\}$.

For a separated law on n letters put
$$
 U=\sum_i I(X_i;X_{<i}\mid K_{i-1})
   =\sum_i H(X_i\mid K_{i-1})-H(X).
$$
Rotating the next letter by any function of the preceding component
leaves U unchanged. Induct on prefixes. Already separated prefixes
stay separated, and confusable ones get identical shifts. The prefix
graphs are thus preserved under the resulting bijections. This
undoes the translated tree in its generating order since completed
block messages are known to the receiver.

## An unconditional price

With natural logs and $a=\log(7/3)/\log2$ we have
$$
 H(X)\le n\log3+(a-1)U.
$$
Thus at a geometric rate of 3.2588588840205 or higher at least
0.37215 nats per site of next-letter dependence remain even after
allowing **all** already decoded information. This holds for every
order, and averages over hints by applying it inside each conditional
law with components recomputed. A hint of sublinear mutual information
changes the total entropy by only a sublinear amount.

For each conditional letter distribution p given the preceding
component, maximize $\sum p_j\log z_j$ over nonnegative vectors with
$z_j+z_{j+1}\le1$ cyclically. Set unused coordinates to zero.
Write $F=-\sum p_j\log z_j$ at the optimum. The polytope has only
independent-set indicators and the all-half vector as possible
vertices. Indeed on strictly fractional entries any path of tight
edges admits alternating perturbations of either sign. A tight edge
cannot join fractional and integral entries. Only the entire odd
cycle escapes, forcing one half. By convexity $\sum z_j^a\le3$,
so relative entropy against normalized $z^a$ gives
$H(p)\le\log3+aF$.

There is an output channel supported on confusable cliques with
conditional entropy F. On the support, the gradient $(p_j/z_j)$ is
a nonnegative combination of active constraint normals by linear
optimality on the tangent cone. The constraints are edges or
singletons after deleting unused letters. Dotting with z shows the
coefficients sum to one. Draw the clique with those weights and then
draw its letter with probabilities z restricted to it, which sum to
one by tightness. This gives marginal p and conditional entropy F.
Use the reverse conditional law to emit the clique given the letter.

Run these channels successively using the preceding component,
which is known from preceding cliques since all compatible prefixes
are pairwise confusable. The final clique transcript determines X.
For each step its information increment about X is at most the mean
$H(p)-F$ by conditioning the output entropy on just the component
and using fresh randomness given the letter and component. Summing
gives $\sum_i\mathbb E F_i\le U$. Sum the previous entropy bound
and subtract U to finish. This auxiliary channel is for the converse
only. The local inequality is tight both on uniform letters and on
a uniform independent triple. Simultaneous global tightness is open.

## Concrete checks

The [checker](../checks/fresh_memory.py) finds a single component
after deleting any one of the five positions of the 367-word code.
Further deletions only add edges. Thus **no nonconstant lower message**
is guaranteed by any proper subset, even four positions of our choice.
This does not exclude partial statistical information or occasional
early decoding. U per site is the total correlation divided by five,
about 0.764212 nats. This holds for arbitrary interleavings of
independent copies because the prefix components are products
(move one factor at a time). Compare the [triple calculation](FRESH_PRODUCT.md),
which additionally lets the predictor see the current clean origin.

For a pentagon replace 7 and 3 by 5 and 2. The diagonal pair has
$U=\log5$ per pair and the inequality gives
$\log5\le2\log2+\log(5/4)\log5/\log2$. Independent triples on
the heptagon have U zero. The proof assumes no linearity or
uniqueness of extremizers and the vertex argument is odd-cycle specific.

The price is necessary. It supplies no upper control of U. The
remaining slack is explicit. In addition to the local slack
$\log3+aF-H(p)$, the proof loses a times the information between
each emitted clique and earlier ones given the component. Which
part of this latter dependence is forced by zero-error decoding
when most components use all seven letters?
