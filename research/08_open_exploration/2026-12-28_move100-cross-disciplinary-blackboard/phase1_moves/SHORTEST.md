# Shortest witnesses for the output slope

Use [G271 notation](OUTPUT_SLOPE.md), $d_i=H(Y_i)-\log6$,
$F=F_b=g-be$, $0.64\le b<\beta$. A positive value at every
such b would give $\Theta=T$ by G271 (the cut argument below
ensures positive e). One b with no positive value at any length
would prove strictness. Here is a reduction preserving **all**
of a positive surplus, with simultaneous constraints on the result.

## Removing conflicts

Transfer mass between distinct confusable words. Their two closed
neighborhood masses stay fixed. The remaining terms in J are convex
along this segment by convexity of negative log. The contribution
$-be$ is strictly convex since at least one fair output marginal
varies. An endpoint strictly improves F. Iterate until separated.

There is also an exact accounting. For the random set B of local
clock minima from G271 with law P put $s_x=(Cp)_x$,
$W_B=\sum_{x\in B}s_x$. Tilt P by W to get Q and sample x from
$r^B_x=1_{x\in B}s_x/W_B$. Inclusion probability $p_x/s_x$
on the positive support gives $E_P W=1$ and $E_Q r^B=p$. Thus
$$
 E_Q F(r^B)=F(p)+D(Q\Vert P)+b\sum_i I_Q(B;Y_i)
$$
by averaging $-\log r^B_X$ and the marginal entropies.

## Geometric weights and deletion

For probability vectors $y_i$ put
$$
 a_i(j)=\tfrac13(6\sqrt{y_i(j)y_i(j+1)})^b,\qquad
 Z(S,y)=\sum_{x\in S}\prod_i a_i(x_i).
$$
On a separated S, a law r with output marginals $u_i$ satisfies
$$
 H(r)+E_r\sum_i\log a_i(X_i)=F(r)-b\sum_i D(u_i\Vert y_i).
$$
Maximizing the left over r gives $\log Z$ by Gibbs' inequality.
Taking $y=u$ shows the maximum of F over all laws equals the
maximum of $\log Z$ over S and y. Maxima exist by continuity
(use $0\le-p_x\log s_x\le-p_x\log p_x$). At a maximizing p with
$S=\mathrm{supp}(p)$ and y its output marginals,
$p_x=e^{-F(p)}\prod_i a_i(x_i)$.

At one site let A be the larger of half the sum of a and the
maximum sum on an independent triple. Deleting this site retains
a separated code of weight at least $Z/A$ on the remaining sites
when $Z>0$. Indeed let $h_j$ be the remaining weight of slice j.
Each adjacent pair projects injectively to a separated code.
Dividing h by the largest adjacent sum yields a point of
$$
 Q_7=\{t\ge0:t_j+t_{j+1}\le1\}.
$$
Its vertices are independent indicators and the half vector.
A zero leaves a path, with any fractional run of tight edges
admitting alternating perturbations. With all coordinates positive
all edges must be tight, forcing halves. Every independent set
extends to a triple. Thus $Z=a\cdot h\le A\max_j(h_j+h_{j+1})$.
Whenever $A\le1$ we can delete without losing any surplus.
We can reoptimize after deletion.

## A uniform interior bound

Take the shortest length with $F(p)>nv$ for fixed $v\ge0$,
maximizing F there. Write $\epsilon=F(p)-nv$.
At each site $t_j=p_i(j)/a_i(j)$, interpreted as zero for zero
weight, satisfies $a\cdot t=1$ and
$t_j+t_{j+1}\le e^{-v-\epsilon}$ by the shorter length bound
on the projected pair ($t_j\le h_j/Z$).
Here $p_i$ is the input marginal. With $z=\min_j y_i(j)$,
a triple has weight at most $(1-z)^b\le1-bz$ by disjoint
output pairs, AM-GM and concavity. Hence the half vector has
weight greater than one.

**Every output letter has mass above 1%.** Drop i and set
$y_6=z$, $s=(y_0+y_5)/2$. We have
$\sum_j(6\sqrt{y_j y_{j+1}})^b>6$. At exponent 1 this sum is
at most 6. Convexity in the exponent forces it above 6 at
$c=16/25$ too. If $z\le1/100$, AM-GM and Jensen on the five
interior pairs and concavity on the two boundary terms give
$$
 6<5[6(1-s)/5]^c+2[0.36s]^{c/2}.
$$
Indeed the five interior arithmetic means sum to $1-z-s$.
At $s_0=0.048$ the two terms are below 5.445 and 0.546.
By concavity the sum is bounded above by
$$
 5.445(1-c(s-s_0)/(1-s_0))+0.546(1+c(s-s_0)/(2s_0)).
$$
Both factors are positive and this affine function is below 6
at both ends of $[0,1/2]$, a contradiction.

The half weight is at most $(7/6)^{1-b}<1.06$ by Jensen. Thus
in any vertex decomposition of t in $Q_7$ the half coefficient
is at least $bz/(0.06+bz)>4z$, using $z\le1/7$.
Since $a_i(j)\ge2z$, we obtain simultaneously
$$
 \min_j p_i(j)>4z^2>1/2500.
$$
These estimates are independent of n, v and the size of the
surplus. In particular a shortest witness cannot use arbitrarily
thin perturbations of a product of triples.

## Reweighting on a cut

Let $\nu$ be **any** law on S supported over a clique K on a nonempty
set W of coordinates. Put $R=W^c$. Projection to R preserves
separation and entropy. Expanding relative entropy against the
Gibbs formula gives
$$
 D(\nu\Vert p)=F(p)-F(\nu_R)+
 \sum_{i\in W} E_\nu[-\log a_i(X_i)]
 +b\sum_{i\in R}D(\nu_{Y_i}\Vert y_i).
$$
Thus the first difference is at least $v|W|+\epsilon$.
For empty W use maximality to bound the difference by zero
from below. In particular on a nonempty fiber reweight p by
$1_{\{X_W\in K\}}/\prod_{i\in W}a_i(X_i)$ and normalize to
obtain $\nu$. The normalizer B satisfies
$$
 \log B\le-v|W|-\epsilon-b\sum_{i\in R}D(\nu_{Y_i}\Vert y_i).
$$
Averaging the identity over posteriors given any signal Z from X
with such clique fibers (fresh output noise on R) gives
$$
 I(X;Z)\ge v|W|+\epsilon+|W|\log3+
 b\sum_{i\in W}d_i+b\sum_{i\in R}I(Y_i;Z).
$$
In particular for $Z=Y_W$,
$$
 \sum_{i\in W}H(Y_i)-H(Y_W)+b\sum_{i\in R}I(Y_i;Y_W)
 +v|W|+\epsilon\le(1-b)\sum_{i\in W}d_i.
$$
All sites therefore have positive excess. For empty W the
reweighting bound gives $b\sum_i I(Y_i;Z)\le I(X;Z)$ without
the surplus term.

The fair-output cut also has an exact form before removing
conflicts. Let $k_x$ be the law of $Y_W$ given x and
$l_x=\sum_{x'}C_{xx'}p_{x'}k_{x'}/s_x$. For $k_x(z)>0$ the
posterior neighborhood mass on R at $x_R$ is
$s_x l_x(z)/P(Y_W=z)$ since compatible prefixes form a clique.
Taking negative logs gives
$$
 J(p)=E_z J(p_{R|z})+H(Y_W)-|W|\log2-
 E_X D(k_X\Vert l_X).
$$
The last penalty vanishes on separated codes. The simultaneous
constraints remain unresolved as b approaches the critical exponent.
See [review](../G272.md).
