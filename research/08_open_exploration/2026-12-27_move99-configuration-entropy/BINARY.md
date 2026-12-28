# Binary translation targets and the size of a label list

**Update.** [B77](PALETTE.md) proves the unrestricted target supremum equals the original capacity at every fixed cutoff. A fixed finite target is a different question.

The [mixed capacity test](G16-REVIEW.md) has no bound on the auxiliary alphabet. In contrast to [Stage 28](../../05_exact_theta_stages/stage28_direct_c7_attack/cycle3/S28_C3_3_ATLAS_CAP_AND_NL13.md#L86), where particular components map to a cycle, we need a replacement working on every graph of odd girth greater than $L$. The following reduction preserves that girth requirement and leaves the alphabet dimension as a variable. A short label list is an additional hypothesis.

## Exact replacement

In $\Lambda_L$ one may restrict to graphs on binary vectors, adjacent when their difference belongs to a set $S$ containing no odd sum of at most $L$ terms equal to zero. Repetitions are allowed. Indeed map vertex $x$ of any target $G$ to the unit vector $e_x$, using steps $e_x+e_y$ for its edges. A vanishing odd sum leaves, after canceling repeated edges, an even-degree subgraph with an odd number of edges. Decomposing it into cycles gives an odd cycle of length at most the number of terms. This proves the required condition, which also precludes an odd closed walk of those lengths in the binary graph. The vertex map preserves every allowed separation in the split alphabet.

A linear map to $d$ bits suffices if $2^d>\sum_{j=1}^L (1+|E(G)|)^j$. Under a uniform random binary matrix each nonzero sum in the test has zero image with probability $2^{-d}$, so a union bound gives the desired map. It need not be injective. Distinct words in an independent set are still distinguished by an allowed separation. The bound depends on the size of the original graph. This argument does not give a dimension bound depending only on $L$.

For such a binary target the complementary theta primal can be averaged over translations. Thus $\vartheta(\overline G)$ is exactly
$$
 1+\max\left\{\sum_{s\in S} a_s:\quad
 1+\sum_{s\in S} a_s(-1)^{u\cdot s}\ge0\text{ for every }u\right\}.
$$
Indeed after scaling the matrix to unit diagonal its off-diagonal entries depend only on the difference, and the displayed inequalities are the eigenvalues in the character basis. For $\vartheta'$ also require $a_s\ge0$. This tests the [one-letter threshold](G16-REVIEW.md). It does not test product realizability.

## How many labels are necessary?

Suppose a sequence of split codes with $k$ split axes and $m$ ordinary axes has size $T^{k+m}e^{-o(k)}$, with label graphs of odd girth greater than $L$. Here $L$ can vary. Write $p$ for the largest odd integer at most $L$, and $\lambda$ for the positive eigenvalue in [G16 review](G16-REVIEW.md).

For each fixed $1<a<\lambda$, all but $o(k)$ sites must use **more than $a^p$ distinct labels** among their three split letters. This still holds within every subcode of relative size $e^{-o(k)}$. To see this, consider any target $G$ of size $N$ with no odd closed walk through $p$. Write $t=\vartheta(\overline G)$, normalize an optimal matrix to unit diagonal on its positive support as in the threshold proof and subtract identity. The resulting symmetric matrix $W$ has largest eigenvalue $t-1$, minimum eigenvalue at least $-1$, and $\operatorname{tr}(W^p)=0$ by the support. Therefore $(t-1)^p\le N-1$ if $t>1$. A graph on at most $a^p$ labels has $t\le1+a$ and a **uniform** loss on its split alphabet. Restrict each site to its actual labels and multiply the ordinary theta bounds to get the assertion.

There is also a quantitative constraint on approximate prediction of these labels. For a uniform codeword let a message $Z$ specify, at each site, a list of at most $a^p$ labels. Count a miss only on a split letter outside its list. Write $e_i$ for the miss probabilities and $c_a>0$ for the uniform log theta loss above, decreasing it if necessary to allow empty lists (the four ordinary letters alone have independence and theta three). If the log deficit is $\Delta$, then
$$
 H(Z)+\sum_i h_2(e_i)+\Delta\ \ge\ c_a\left(k-\sum_i e_i\right)
$$
in nats. Condition on the message and the vector of miss indicators. At every nonmiss site the alphabet is restricted to its list, and the other sites still have theta at most $T$. Bound conditional entropy by log code size via the product theta bound, and use entropy subadditivity for the indicator vector. The conclusion even permits randomized messages. A cheap common message predicting short lists with vanishing average error cannot work.

## The size scale is attainable for the local matrix test

For a fixed large $L$ choose $d=100L$, and $100d$ independent uniform steps in $\mathbb F_2^d$. The probability that any nonconstant character has average below $-1/2$ is at most $2^d e^{-100d/8}$ by Hoeffding. For an odd sum, after cancellations only a nonempty subset of at most $L$ steps matters. The union bound for zero sums is at most
$$
 2^{-d}\sum_{j=1}^L\binom{100d}{j}
 \le 2^{-d}L(10000e)^L=o(1).
$$
Choose a successful sample. The normalized step operator has least eigenvalue at least $-1/2$ and no loops. Hence even the nonnegative theta test reaches $T$ on the split graph, using (1) of G16 review. This contrasts with the obstruction for too few labels. Whether a number of bits linear in $L$ suffices for **mixed codes** with vanishing loss per split site is unresolved. An affirmative construction for unbounded $L$ would prove $\Theta(C_7)=T$ by collapse.
