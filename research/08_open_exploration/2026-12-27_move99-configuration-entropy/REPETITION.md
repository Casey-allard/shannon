# A common switch repeated on several axes

The [conditional entropy bound](FACES.md) can miss a mask bit copied across several coordinates. The exterior may already reveal it. To test this exact failure use the [nonnegative expansion](NOISE.md) on a **whole correlated block**. The argument concerns the mean number of conflicts, not the existence of a single simultaneous assignment as in B60.

## A quantitative obstruction

Use disjoint blocks of lengths $b_i$. On each block each label selects between two opposite binary corners with its own independent fair coin. The pair of corners on that block is common to all labels. Equivalently we can start with any two masks per block, take only the positions where they differ and incorporate the common fixed positions into the exterior. Exterior masks are independent of these coins and may vary by label. Put $k=\sum b_i$, $C$ as in [NOISE](NOISE.md), and let $\ell$ be the number of labels.

Reflect coordinates and translate the centers as needed so the switches are between $0$ and $\mathbf1$ on each block. For a difference $d$ of centers put $Q=\{-1,0,1\}^b$. The probability of a confusable output pair on the block is
$$
 K_b(d)=\tfrac12\mathbf1_Q(d)+\tfrac14\mathbf1_{Q+\mathbf1}(d)+\tfrac14\mathbf1_{Q-\mathbf1}(d).
$$
Let $B=\{0,1\}^b$ and $v=(\mathbf1_B+\mathbf1_{B+\mathbf1})/\sqrt{2^{b+1}+2}$. Its autocorrelation is bounded by $K_b$ entrywise. To check this put $f(d)=2^{b-|\mathrm{supp}(d)|}\mathbf1_Q(d)$. The numerator of the autocorrelation is $2f(d)+f(d-\mathbf1)+f(d+\mathbf1)$.

* At zero the normalized value is one. Outside the support of $K_b$ it vanishes.
* For mixed signs in $Q$ only the first term contributes, giving at most $1/2$ after normalization.
* For $t$ positive unit entries and zeros elsewhere the numerator is $2^{b-t+1}+2^t$. This convex function of $t$ is at most $2^b+2$ between $1$ and $b$, giving at most $3/4$. Negative entries follow by symmetry.
* With a two-step difference in the support, only one cross term can contribute and it is at most $2^{b-1}$, giving at most $1/4$.

As $(\sum v)^2=2^{b+1}/(1+2^{-b})$, the nonnegative expansion and exterior independence number give
$$
 C\ge \frac{\ell}{A_{n-k}}\prod_i\frac{2^{b_i+1}}{7^{b_i}(1+2^{-b_i})}.
$$
Hence for $\ell\ge A_n e^{-o(k)}$, $k\to\infty$ and **every $b_i\le9$**, the mean grows exponentially in $k$. Each block gives a factor greater than $1.049$ after charging $3.25884^{b_i}$ from the eventual lower bound on $A_k$. No independence across coordinates within a block is used.

## Where this proof fails

For every $b$, the largest set of centers having all pair differences in the support of $K_b$ has size exactly $2^{b+1}-1$. The union $B\cup(B+\mathbf1)$ attains it. In each coordinate all letters of such a set lie in three consecutive positions. Indeed, translate one letter to zero. The other offsets lie between $-2$ and $2$ and their ordinary span cannot exceed two, since spans three and four have Lee distance three. Normalize each coordinate to $\{0,1,2\}$.

Slice by the first coordinate into tail sets $S_0,S_1,S_2$. Every tail in $S_0$ is componentwise at most every tail in $S_2$, since a difference of two forces all the other differences to be nonnegative in the same orientation. Consequently $S_0\cap S_2$ has size at most one. Both $S_0\cup S_2$ and $S_1$ satisfy the smaller support condition by projection. Starting at size one in dimension zero, the maximum is at most twice the preceding maximum plus one, as required.

In any entrywise minorant of the block kernel written as a sum of nonnegative outer squares, each vector must be supported on such a set. Its squared sum is at most $2^{b+1}-1$ times its squared norm. Summing and using diagonal entries at most one, the mean row sum cannot exceed $2^{b+1}-1$. Translation averaging preserves this bound and makes the row sums constant. On products of blocks the support bound multiplies by projection. Thus even a joint nonnegative expansion across the blocks, followed by charging the asymptotic rate per moved coordinate, cannot give exponential gain for identical blocks of length $b\ge13$, since
$$
 \frac{\vartheta(C_7)^b(2^{b+1}-1)}{7^b}<1.
$$
Already $2(3.317668/3.5)^{13}<1$. On all-axis products this excludes the mean-row certificate even if the full theta rate were available. The bound is specific to this proof. It gives no upper estimate on actual conflicts. Lengths ten through twelve are not decided by these two numerical comparisons.

The obstruction points to a concrete question. Can actual correlations with the exterior force a gain for long repeated switches beyond what is possible using only nonnegative row sums? Arbitrary correlated lists, label-dependent directions and deletion of rare options remain separate issues. The [checker](checks/faces.py) verifies the constants and the autocorrelation by difference counts.

## Going beyond nonnegative expansions

There is a different certificate with gain through **35** when the blocks cover all axes. Geometrically the support graph is the quotient of the physical $(b+1)$-power by common diagonal translation. Take representatives $(0,x)$ and $(0,y)$. They have confusable translates precisely when the translating difference is $0,1,-1$ and the other differences fit the corresponding translate of $Q$. Average a weighted kernel along this direction, keeping the actual switch probabilities in the entrywise comparison.

Put $u=1/(2\cos(\pi/7))$, $T=\vartheta(C_7)$, $v=0.45$ and $P(d)=u^{|\mathrm{supp}(d)|}\mathbf1_Q(d)$. The kernel
$$
 L(d)=\frac{P(d)+vP(d+\mathbf1)+vP(d-\mathbf1)}{1+2vu^b}
$$
is PSD. Its Fourier eigenvalues are those of the physical product kernel multiplied by $(1+2v\cos(2\pi\sum_i\xi_i/7))/(1+2vu^b)$, a positive factor. Its row sum is $(7/T)^b(1+2v)/(1+2vu^b)$.

We have $L\le K_b$. The diagonal is one and mixed signs in $Q$ cost at most $u^2<1/2$. A two-step coordinate permits at most one translated term, costing at most $vu<1/4$. With $t$ positive ones and zeros elsewhere the numerator is $u^t+vu^{b-t}$, maximized at $t=1$ on $1\le t\le b$ by convexity and $v<1$. The desired inequality follows from $u-3/4+v u^{b-1}(1-3u/2)<0$, already true at $b=1$. Negative entries follow by reflection.

Tensor on all blocks. With $k=n$ the constant mode yields
$$
 C\ge\frac{\ell}{T^n}\prod_i\frac{1+2v}{1+2vu^{b_i}}.
$$
For an exterior multiply by the ordinary physical kernel there and keep the same $T^n$ denominator. The [rational checks](checks/faces.py) show that every block through 35 pays more than its ambient log deficit at root $3.25884$, by a uniform margin. Thus with $k=n$ the mean grows exponentially at that rate. For arbitrary lengths the displayed bound itself applies. This does not grant a replacement of the exterior theta denominator by the exterior independence number. The earlier obstruction was about nonnegative outer squares, a stronger requirement than positive semidefiniteness.
