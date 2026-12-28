# A limiting overlap bound in both experiments

[Matching inequalities (1)](MATCHING_LIFT.md) charge a fixed number of positions at a time. Testing **every fixed order** gives a bound in probability on growing witnesses. A large posterior mass on class 1 does not supply the additional agreement required here.

Use their notation and choose a uniform $i\in K$. A family $v_i$ of nonnegative vectors on the outside sites is admissible if each has norm at most one, $\sum_i v_{ij}^2\le L$ at every site for a fixed $L$, and $\mathbb E\max_j v_{ij}^2=o(1)$ for this random row. These bounds concern amplitudes, so uniform sampling from a nonempty set $S$ uses $\mathbf1_S/\sqrt{|S|}$. Use zero for an empty set.

## Two directions

Under $g_+=o(m)$, for every fixed $\epsilon>0$ both probabilities below tend to zero.

1. For admissible $v_i(U)$ zero on inactive rows, draw $U,U'$ independently at the same $X$. Then
$$
 \Pr\left(C_i=1,\quad
 \sum_{j\in I(X)}v_{ij}(U)v_{ij}(U')>\tau+\epsilon\right)=o(1).
$$
2. For admissible $w_i(X)$ supported on $I(X)$ and zero outside class 1, draw $X,X'$ independently from the posterior given the same $U$. Then
$$
 \Pr\left(F_i=1,\quad
 \langle w_i(X),w_i(X')\rangle>\tau+\epsilon\right)=o(1).
$$
In the second assertion one can instead condition **each** posterior draw on $C_i=1$ on active rows. Indeed the unconditioned event already requires both classes 1, and the conditional class mass on active rows approaches $1/(Tu)>0$ in mean by [PRODUCT_FLAGS](PRODUCT_FLAGS.md). On exceptional contexts of vanishing mass where this conditional experiment is undefined, set both vectors to zero.

**Proof.** For fixed $r$ use $b_{i,H}=\sqrt{r!}\prod_{j\in H}v_{ij}$ in the first inequality or $a_{i,H}=\sqrt{r!}\prod_{j\in H}w_{ij}$ in the second. Their squared row sums are at most one by expanding a power. The total incident at one outside site is at most $rL$ by distinguishing its place in an ordered tuple. Expand the squared conditional means using the two independent draws. Summing over $H$ gives the $r$th power of the displayed score with repeated indices omitted. For summands $z_j\ge0$ with $\sum z_j\le1$, the omitted mass is bounded by $\binom r2\max z_j$, by specifying a colliding pair. Its expectation is $o(1)$ by diffuseness.

Thus for either event, writing $B$ for the preliminary class or flag indicator and $S$ for the score,
$$
 \mathbb E[B S^r]\le (2/T)\tau^r+o(1).
$$
Take the upper limit in Markov's inequality and then let $r$ increase. This gives the claims. In particular the cap is $\tau=2/s$, without a factor from the path posterior.

## Interpretation and control

For uniform weights on sets, the scores are intersection sizes divided by the geometric mean of the two sizes. In the redraw experiment only true interiors count. In the posterior experiment the two words may have different interior sets and only the intersection counts. A common probability law on **addresses** is unnecessary.

For example the [B85 special block](G25-REVIEW.md) on success gives a unit vector uniform on its $7r$ positions, with disjoint row supports in each sample. A class 1 word always succeeds, identifies the same block on redraw, and has at least $7r-5$ interiors there. Its first score tends to one. In the second experiment use each class 1 word's special interiors. On an active report all posterior class 1 words identify the same block, giving the same limit. Thus even discarding all guard sites the new tests detect this construction. The argument also works if a positive fraction of class 1 rows retain agreement above the threshold amid failures elsewhere.

The tests require a spread of actual choices. One candidate is the conditional distribution of a random forced silence from a class 1 posterior sample. Its square root is allowed in the first test if the loads and diffuseness hold. Positive class 1 mass alone gives no lower bound on the resulting intersection. Establishing such a lower bound or finding a way around dispersed posterior supports remains open.
