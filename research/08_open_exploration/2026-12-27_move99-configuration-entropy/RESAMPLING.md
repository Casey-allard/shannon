# The probability of changing the activity decision

Work under the putative failure $g_+=o(m)$ of the [observed exterior gap](ACTIVITY_FLAGS.md). Rather than changing a clique cover using reports as if they were free, we keep the word vectors independent of the reports. Only the test direction depends on the outside reports. A word-specific perturbation then constrains **resampling at a fixed true word**, not just the composition of each posterior.

## A common block of tests

Use the [terminal block proof](TERMINAL.md) with $V$ in the conditioning as in [ACTIVITY_FLAGS](ACTIVITY_FLAGS.md). There exist sizes $j\to\infty$, $j=o(m)$ with $g_+/j\to0$ and $c_j\to0$. Indeed fix successively larger finite dyadic ranges $2^{-2l}m$ through $2^{-l}m$, rounding down. For fixed $l$ the cost $g_+/j$ vanishes uniformly and the minimum $c_j$ is at most $2\log2/l$. Increase $l$ by a slow diagonal choice. For random $J$ of size $j$ write $U=(Z_{J^c},V)$, $r_i=\Pr(X_i\in\{1,6\}\mid U)$, $F_i=\mathbf1\{ur_i\ge p/2\}$ on $J$, and $s=T-1$. Thus
$$
 \mathbb E\sum_{i\in J}r_i(ur_i-p)^2=o(j).
$$
In particular an inactive endpoint costs probability $o(1)$ at a random tested site. The chain rule and continuity of binary divergence give
$$
 \mathbb E_J D(P_{Z_J\mid U}\Vert\mu_j\mid P_U)
 =\log(T/s)\,\mathbb E\sum_{i\in J}(1-F_i)+o(j).
$$
Indeed the difference from the sum of conditional marginal divergences is $jc_j$ in expectation. The scalar test forces concentration on $r=0$ or $p/u$, neither of which is at the activity threshold.

## Selecting a test direction

Write $v_a,h$ for the unit vectors of [PIVOT](PIVOT.md), $k=(\sqrt T h-v_0)/\sqrt s$. Outside $J$ use directions $v_0$ and $k$ for bits one and zero, respectively. On $J$ use just **one** direction $h$ if active and $k$ otherwise, depending on $U$. The resulting vectors over all outside strings are orthonormal by their outside factors. With $n=m+d$, the overlap for word $x$ and output $z$ of $U$ is
$$
 T^{-n/2}\frac{P(U=z\mid X=x)}{\sqrt{\mu_{n-j}(z)}}\prod_{i\in J} l_i(x,z)
$$
where $l_i=\sqrt T$ times the tested local overlap. It is one on active sites. On inactive sites it is $\sqrt{T/s}$ times $1-u$ for an endpoint, and $\sqrt{T/s}$ otherwise. Bessel on the sum of word vectors and Jensen, first under the outside output law and then under the posterior, give
$$
 2\mathbb E\sum_{i\in J}\log l_i
 \le n\log T-\log|B|-\mathbb E_J D(P_U\Vert\mu_{n-j})
 =g_+ +\mathbb E_J D(P_{Z_J\mid U}\Vert\mu_j\mid P_U).
$$
Here $B$ is the mixed code. The original left side attains the right side within $o(j)$ by the two estimates above. Therefore no alteration preserving orthonormality of the word family and nonnegative overlaps with the same outside factors can improve the expected sum by order $j$.

## The response at a fixed word

For $a=2,3,4,5$ choose a vector $d_a$ orthogonal to $v_a$ and to the vectors of all separated **path** letters, with $\langle d_a,v_0\rangle=1$. The five vectors comprising $v_a$ and its four possible separated cycle partners are independent by the path Gram argument of [ALLOCATION](ALLOCATION.md). Using that note's normalized complementary kernel $R$ gives
$$
 \sqrt T\langle d_a,h\rangle=R_{a0},\qquad
 \sqrt s\langle d_a,k\rangle=R_{a0}-1.
$$
Fix only one such $a$ at a time. At its occurrences on $J$ replace $v_a$ by the normalization of $v_a+t_{xi}d_a$. Parameters can depend on $J$ and the entire original word, never the random reports. Every original separation still gives a zero since two occurrences of $a$ cannot be a separation, and every other letter stays fixed. For small $t$ the change in log overlap is $t(F_i+R_{a0}-1)+O(t^2)$ uniformly. Let
$$
 f_i(x,J)=\Pr(F_i=1\mid X=x,J).
$$
Taking $t_{xi}$ equal to a sufficiently small positive constant times $f_i(x,J)+R_{a0}-1$ proves
$$
 \mathbb E\sum_{i\in J}\big(f_i(X,J)-(1-R_{X_i0})\big)^2=o(j). \tag{1}
$$
Indeed the expected gain controls the squared deviation on each interior letter, and $R_{10}=R_{60}=0$ so the endpoint assertion follows from the inactive error bound.

Thus on resampling **all** outside reports twice at the same word and the same test block, the mean probability of a change is
$$
 \frac{2}{m}\sum_{i=1}^m\mathbb E R_{X_i0}(1-R_{X_i0})+o(1).
$$
The [fixed marginal proof](PREDICTION.md) applies to $g_+$ by perturbing on the path positions and retaining both original directions at each exterior coordinate. The exterior word factors are unaltered and all coefficients on the support of the unchanged law remain positive. Hence the mean marginal deviation from uniform on the path vanishes. The limiting probability of a change is therefore
$$
 \tfrac23[r(1-r)+b(1-b)],\qquad r=2\cos(\pi/7)-1,\quad b=1-r^2 .
$$
This includes resampling the other path bits. It is distinct from the lower bound in [ACTIVITY_FLAGS](ACTIVITY_FLAGS.md) on changing only exterior bits. The mean-square law (1) need not imply independent decisions across the block.
