# Consistency across overlapping windows still misses the rate

[CAUSAL](CAUSAL.md) · [Earlier one-atom construction](SIGNS.md) · [Prefix test](FIRST_MASK.md) · [G104](../G104.md)

SIGNS controls scalar statistics around one center. Here we require full probability laws agreeing on every intersection of boxes of cyclic intervals of at most four letters per coordinate. This retains exact disjointness of sign faces at each center. Compare the Boolean geometry of [Filmus et al.](https://arxiv.org/abs/2212.14685). Our families are packings and need not partition the cube.

## A local substitute for a code

Let $a=s/2>1$ and $\alpha=1/2$. In a box, independently at every true prefix choose a fair alternating color of the next interval path. Keep only paths whose next letter always has the selected color. Independently retain the surviving leaves with probability $\alpha a^{-n}$. Two distinct retained words separate by distance two at the first split. Every possible word has inclusion probability $\alpha s^{-n}$, corresponding to expected global size $\alpha T^n$.

Two intervals of size at most four have connected or empty intersection. Otherwise they cover the cycle and overlap in at least two vertices, requiring at least nine incidences. The two alternating colorings thus restrict to the same fair law. Preassign coins even at unused prefixes. This proves exact agreement of the restricted random subsets, not just of individual inclusion probabilities.

This is **not** a global random code. Any pair fits some four-letter box by diameter three. Almost surely every first disagreement in a global realization would have to be distance two. At every prefix that permits at most two children since the distance-two graph is triangle free. The resulting $2^n$ bound contradicts the required rate even after subexponential extra thinning. With only three-letter boxes the next argument still detects failure.

## Causal tests after observing the family

For a fixed box let $Z_L$ sum a CAUSAL test over retained leaves. For every positive integer $p$,
$$
 \mathbb E Z_L^p\le (p-1)!\left(1+\frac1{a-1}\right)^{p-1}.
$$
The first moment is at most $\alpha$. Expand in ordered paths. Given $j-1$ retained paths, duplicates in position $j$ cost at most $j-1$. For longest shared prefix length $h<n$ there are at most $j-1$ such prefixes, and at most one unused departure of the selected color. Future nodes are fresh. The conditional expected sum on that departure is bounded by $a^{n-h-1}\alpha a^{-n}$ by backward summation using the test row bound. Sum over $h$ and integrate out the last path first. Thus the vertex count and moment argument in CAUSAL gives its (2) with no block overhead and failure probability at most $\exp(-n^2)$ by increasing the logarithmic term. Use the tree order for the tests.

Fix a center $z$ and its triple box. Write $F=\sum_x K_n(x-z)$ over retained words. Then $\mathbb EF=\alpha$ and all fixed moments are bounded. Tilt box probability by $F^2/\mathbb EF^2$, and draw a word with weights $K_n/F$. Under the single tilt $F/\alpha$ the noise is exactly product $W$ by the inclusion probabilities. Under any change of the squared experiment of divergence $o(n)$ we still have $\mathbb E|\log F|=o(n)$ by the entropy inequality since the original squared experiment has bounded expectation of $\exp(|\log F|)$. Hence divergence to the single tilt is $o(n)$ too. The noise marginal has divergence $o(n)$ from product and the conditional word law has expected divergence $o(n)$ from the stated posterior. Therefore conditional entropy given the random family is $\mathbb E[-\log K_n(X-z)]+o(n)$, and expected central frequency tends to $1/s$.

The simultaneous test bound still holds in expectation for log sums from above. The exceptional probability under squared tilt is $\exp(-\Omega(n^2))$ by Cauchy–Schwarz, hence $o(1)$ after the change, and log sums are at most $n\log4$. Consequently (3), (4) and bounded-helper prediction in CAUSAL apply at a fixed center with family information given. This does not construct joint redraws across arbitrary centers. Indeed the mask given the true prefix and this family is deterministic, since each triple allows either its center or its endpoints. This violates [the global prediction test](FIRST_MASK.md) if the order and the family come from one fixed physical code under the sampling hypotheses there.

## An exact pair obstruction on triples alone

Independent adversarial review found a stronger separator. In CLUES notation let $B=K^2/s$, $\beta=B(0)$, $\ell=B(1)$, $\gamma=B(2)=u^2/s$, $r=\beta/a$. Put $J=(1,.1,-.6,0,0,-.6,.1)$ in cyclic order. Its Fourier values are $(1-c)(2.4c+2.2)$ at $c=\cos(2\pi j/7)$, nonnegative since $\cos(\pi/7)<.902$. For any physical CLUES experiment with two posterior draws, the counts of distances satisfy
$$
 \mathbb E\left[N_0/\beta+.1N_1/\ell-.6N_2/\gamma\right]\ge0.
$$
Indeed insert $J$ in one factor of the positive semidefinite tensor $B_n$, evaluate against the actual amplitudes, divide by their $B_n$ energy and sum over the insertion site. This is an exact expectation, sensitive to bounded errors in the counts. Like CLUES (3), it uses both harmonics. Here the sign follows without a tail estimate.

For the local model, average the squared tilt over centers. For a fixed difference supported in distances at most two, summing the two $K_n$ weights over centers gives $s^n B_n$. Relative to single inclusion, coincident words contribute $\beta^n$. A first split at distance one is impossible. A first split at distance two after $h$ equal letters multiplies the joint inclusion relative to the product by $2^{h+1}$, since the first $h+1$ coins are shared and the leaf coins are independent. Summing both signs and the unrestricted remaining differences gives relative mass
$$
 2^{h+1}\alpha s^{-n}\beta^h(2\gamma)s^{n-h-1}
 =\alpha(u^2/a^2) r^h .
$$
These terms together sum to $\mathbb EF^2/\mathbb EF$, tending to $\alpha u^2/(u-1/4)<1$. This is why the constant thinning was included. In the score above, each suffix site contributes mean zero since $J$ sums to zero. The diagonal has vanishing weighted contribution. The mean score thus tends to
$$
 \frac{r}{(1-r)\beta}-\frac{.6}{\gamma}
 =\frac{a}{u-1/4}-\frac{.6s}{u^2}<-.6
$$
using $.5549<u<.5550$. This test survives any permutation mixture of the construction. A normalized limit of distance frequencies alone misses the contradiction. See [finite checks](../checks/window_laws.py).

The construction and the obstruction are heptagon specific. In particular the same interval intersection proof fails for length four on the pentagon. Neither a keyed pentagon nor W32.3 nor a Haemers graph is being ruled out by a universal prediction claim.
