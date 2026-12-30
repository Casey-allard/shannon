# A sharp entropy threshold for a single family of separated codes

[Switch Kernel](SWITCH_KERNEL.md) used random final translations to force one large Fourier slice. This left a question about choosing those translations after seeing the prefix. We can keep the optimal one-sided cost while making the lower bound hold for **every** assignment of phases on the prefix. In fact the same construction works for arbitrary spectral weights, with a sharp entropy threshold. Unlike the upper estimates for individual amplitudes in [All Seven](ALL_SEVEN.md), the key step here gives a lower bound simultaneously for all amplitudes.

## Statement

Put $R=\log\Theta(C_7)$, use natural logarithms, and let $b=b_*$ be the [minimum face divergence per letter at rate R](KEY_INFORMATION.md). For a probability law $\lambda$ on seven frequencies, define the Gram matrix on a code $C$ by
$$
 G_\lambda(x,y)=\mathbb E_{\xi\sim\lambda^{\otimes n}}\chi_\xi(x-y),
 \qquad \chi_\xi(z)=\exp(2\pi i\langle\xi,z\rangle/7).
$$
Write $s(C,\lambda)$ for its least eigenvalue. There is a single sequence of separated codes $C$ of lengths tending to infinity with $\log|C|=nR+o(n)$ and face laws $p$ satisfying
$$
 p(x)\ge\exp[-n(R+b)-o(n)]\quad(x\in C),\qquad
 \lim s(C,\lambda)^{1/n}=\exp\left[-\min_{H(\nu)\ge R}D(\nu\Vert\lambda)\right]. \tag{1}
$$
This holds for every fixed $\lambda$, with zero on the right for infinite divergence. If $H(\lambda)\ge R$, then $s(C,\lambda)\to1$, even at equality. The right side of (1) is an upper bound on the limsup for **any** sets of rate $R$, even without separation. Thus the harmonic minimization and the physical zero-error condition cost nothing in this particular spectral optimization. This gives no numerical value of $R$ by itself.

## Constructing the family

Take minimizing length-$d$ codes with optimal face laws. The random variable $-d^{-1}\log p(X)$ on their uniformly sampled words converges in probability to $R+b$. A fixed fraction below $R+b-\epsilon$ would itself give true-rate codes beating $b$. Nonnegativity and convergence of the means then exclude a fixed fraction above $R+b+\epsilon$. Keep the fraction $1-o(1)$ with the stated pointwise lower bound, using a tolerance tending to zero. Call the remaining size $D$.

Take $d$ successive blocks, so $n=d^2$, independently translating this block code at each parent as in Switch Kernel. All $M=D^d$ leaves separate at the first block of disagreement. Translate the block face law in the same way, continuing arbitrarily by face laws off the tree. The resulting joint law is on the face because the last nonconstant block of any frequency vector in $B^n$ has conditional mean zero. Its pointwise bound survives every translation and every subsequent restriction of the code.

For each block independently prescribe a frequency type (empirical distribution) of entropy at least $R-d^{-1/8}$, taking the uniform distribution on its type class. There are at most $(d+1)^{7d}=e^{o(n)}$ lists. Denote by $G$ the Gram matrix for one such product of uniform classes. Each class size is at least $L=e^{d(R-d^{-1/8})}/(d+1)^7$. Two words splitting at a given block have independent uniform future translations along disjoint paths. In each later block, the expected squared absolute Gram entry is the reciprocal class size by character orthogonality. At the split use the bound one. Counting the partners with $j$ blocks after the split gives
$$
 \mathbb E\|G-I\|_F^2\le M\sum_{j=0}^{d-1}D^{j+1}L^{-j}=M e^{o(n)}.
$$
This uses no independence between different pairs.

## One subset for all the matrices

Choose a realization with the sum of the squared errors over all lists at most $M K$, $1\le K=e^{o(n)}$. Choose uniformly a subset of size $m=\lfloor M/(K n^6)\rfloor$. Off-diagonal terms survive with probability $m(m-1)/(M(M-1))$, and all diagonal errors vanish. Hence some restriction has total squared error at most $m/n^6$. From here on $G$ denotes each restricted matrix.

For each $G$, at most $n^2\|G-I\|_F^2$ eigenvalues are below $1-1/n$. In real coordinate space take the orthogonal complement of all real and imaginary parts of the associated bad eigenvectors across all lists. Its projection $P$ has rank at least $m(1-2/n^4)$. The complexification lies in every good subspace. Thus $P$ is bounded above by each good spectral projection, giving $G\succeq(1-1/n)P$ for every list.

Apply [Marcus, Spielman and Srivastava, Theorem 1.1](https://arxiv.org/pdf/1712.07766#page=2) to the real projection $P$ with $k=\lfloor m/n^2\rfloor$. Its stable rank and squared Frobenius norm are both $r=\operatorname{rank}P$. There is one set of $k$ columns whose Gram matrix, the corresponding principal submatrix of $P$, has least eigenvalue at least
$$
 (1-\sqrt{k/r})^2 r/m=1-o(1).
$$
Keep these words. This proves the simultaneous lower bound on every product of admissible block types. All losses in log cardinality are $o(n)$. The final code still minimizes by the pointwise estimate and the definition of $b$.

## Arbitrary spectral weights and the converse

For $H(\lambda)\ge R$ the probability all blocks have admissible types tends to one uniformly. Indeed each coordinate frequency in each empirical law differs from its mean by at most $d^{-1/4}$ except on a set of probability at most $14d\exp(-2\sqrt d)$ by Hoeffding. On this event of agreement the entropy error is $O(d^{-1/4}\log d)$ by the continuity modulus of $-t\log t$ on $[0,1]$. Conditional on the list of types we have exactly the preceding matrices. The other terms are PSD, and trace normalization bounds the least eigenvalue by one.

More generally, fix $\nu$ supported on the support of $\lambda$ with $H(\nu)\ge R$. Round to a type on that support in each block with error $O(1/d)$, using the same type in every block. These types are admissible. Their joint probability is at least $\exp[-nD(\nu\Vert\lambda)-o(n)]$ by the multinomial count. Keeping just this contribution proves the lower bound in (1).

Conversely for fixed $\epsilon>0$, all frequency words of entropy below $R-\epsilon$ span at most $(n+1)^7 e^{n(R-\epsilon)}=o(|C|)$ dimensions of the Gram matrix. On their orthogonal complement the trace is at most $|C|$ times the probability of the remaining types. Divide by the dimension to bound the least eigenvalue by at most
$$
 (1+o(1))(n+1)^7\exp[-n\min_{H(\nu)\ge R-\epsilon}D(\nu\Vert\lambda)].
$$
Let $\epsilon$ decrease to zero using compactness and lower semicontinuity. If the support has entropy ceiling below $R$, the full matrix eventually has deficient rank.

## The one-sided consequence

Let $B=\{0,\pm1,\pm2\}$. Since $\log5>R$, the uniform law on $B$ gives, simultaneously for all complex amplitudes,
$$
 \sum_{\xi\in B^n}\left|\sum_{x\in C}a_x\chi_\xi(x)\right|^2
 \ge (1-o(1))5^n\sum_x|a_x|^2. \tag{2}
$$
The bound holds on every subcode and tensorizes with factor $(1-o(1))^k$ on $k$ copies. For any nonempty fibers of extra words $D_x$ assigned to the retained words, take the zero suffix frequency and $a_x=|D_x|$. By Parseval every real function reproducing evaluation summed over the resulting code has root mean square at least $(1-o(1))\sqrt{5^n\sum_x|D_x|^2}$. This includes arbitrary correlated translations on any sublinear suffix, even if chosen after seeing the prefix. For nonzero suffix frequencies the same inequality holds with the individual fiber character sums as amplitudes. No randomness in those choices is assumed.

In particular on these minimizing prefixes the optimal upper peak has root $e^{R+b}$: the chosen law achieves the upper estimate by the [completion formula](SWITCH_KERNEL.md#the-completion), and a smaller root would violate minimality by the reverse formula. But the absolute peak has root at least $\sqrt{5e^R}$. If $b<\tfrac12(\log5-R)$, the negative part of **every** optimal correction on this family must carry at least $(5e^R)^{n/2}e^{-o(n)}$ root mean square. This includes the conjectured zero-excess regime $R+b=\log T$. The separation between the two peaks then survives even the best choice of phases on these prefixes. No such statement is asserted about all true-rate families.

For the pentagon start with the exact product or keyed codes and their uniform face laws. The same selection preserves rate and zero normalized cost. Selection can discard a subexponential factor, so (2) need not hold on a full exact product. The proof uses no rank bound on Haemers graphs and assumes no multiplicative identity with the complement.

## How much must go to unused positions?

In the strict peak separation case above the negative part is needed **outside the code itself**. Let $H=\max W$, $M=|C|$, $N=7^n$, $A=\sqrt{5e^R}$ and $W_\pm=\max(\pm W,0)$. The function
$$
 W_+-Z,\qquad Z=W_-\mathbf1_{C^c},
$$
represents evaluation on $C$ with coefficients $1+W_-(x)/N\ge1$. By (2), Parseval and disjointness of the positive and negative supports in uniform $L^2$,
$$
 \|Z\|_2^2\ge(1-o(1))5^n M-H^2.
$$
Since $\mathbb E Z\le H$ by $\mathbb E W=M$, for any $L>0$ we have
$$
 \Pr(Z>L)\le H/L,\qquad
 \mathbb E[Z^2\mathbf1_{Z\le L}]\le LH.
$$
If $H=e^{hn+o(n)}$, $h<\log A$, take $L=\exp(n(2\log A-h-\delta))$ with $0<\delta<2(\log A-h)$. Then an exponentially small fraction of the torus outside the code must carry at least $A^{2n}e^{-o(n)}$ second moment. For every face law $p$ dominating $1_C/H$ the same conclusion follows using $W=N1_C+H-NHp$ (whose peak need only be at most $H$). On those unused positions $p(y)>L/(NH)$. In particular
$$
 \sum_{y\notin C}p(y)^2\ge (1-o(1))\frac{5^n M}{7^n H^2}.
$$
These are constraints on the shape of a completion. A large second moment on rare positions alone need not imply a large total probability there.
