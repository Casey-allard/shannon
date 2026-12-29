# A single code for many coordinate orders

[Prefix cover](PREFIX_COVER.md) protects one prescribed order. B176 drops plane constraints. Here we retain every plane and test whether changing orders must reveal exponential loss of surviving span on actual codes.

Put $L=7/2$, $A_b=\alpha(C_7^b)$, $c=\Theta(C_7)$, $\rho=\log_L c$. Let $Z(S,a)$ count codewords in the specified adjacent pairs anchored at $a$ on $S\subseteq[n]$, with no other restrictions. Call $S$ covered when every anchor has positive count.

**Theorem.** There are independent codes of size $M=c^{n-o(n)}$ with both properties below.

1. For some $k=\log_L M-O(\log n)$ an inverse-polynomial fraction or more of the $k$-sets are covered with all counts $(1+o(1))M/L^k$ and polynomially bounded.
2. For each fixed $0<\alpha<\rho$, a positive fraction depending only on $\alpha$ of the $\lfloor\alpha n\rfloor$-sets are covered for all sufficiently large $n$, with counts between half and twice the mean.

These fractions also apply to uniformly ordered prefixes, including every earlier depth by averaging over omitted anchors. The limiting depth is sharp by the mean bound. We assume no convergence speed of $A_b^{1/b}$.

## Block schedule and simultaneous concentration

For length $n$ take $b=\lfloor\sqrt{\log n}\rfloor$ (natural log), and let $s$ be the smallest integer at least $10\log n$ congruent to $n$ modulo $b$. Use the schedule recursively on $s$, then append $t=(n-s)/b$ blocks of length $b$. Use singleton blocks if $b<1$ or $s$ is outside $[1,n-1]$.

A block ending at position $p$ has length $h\le1+\sqrt p$ since the seed in its recursive call has length at least $10\log n'$ for that call's length $n'$. Also $h\to\infty$ uniformly as $p\to\infty$ since $n'\ge p$. At every boundary $p$ the product $M_p$ of the block sizes $A_h$ through $p$ satisfies
$$
 3^p\le M_p,\qquad \log_L M_p=(\rho+o(1))p
$$
uniformly by summing block log rates. The total length ending before any fixed boundary is bounded. Set $M=M_n$.

Use a fresh independent uniform translate of a maximum length-$h$ code for each parent of each block. First differing blocks separate. For a restriction on the first $p$ letters with $u$ constrained in the last block, let $Z'$ count surviving parents. Given earlier choices the child count is a sum of independent variables in $[0,A_h]$ with conditional mean $\nu=Z' A_h L^{-u}$. Require simultaneously at every sufficiently large boundary for every restriction
$$
 \nu\ge A_h p^7\quad\Longrightarrow\quad |Z-\nu|\le p^{-2}\nu .
$$
After division by $A_h$ multiplicative Chernoff gives failure probability at most $2\exp(-p^3/3)$ per restriction. There are $8^p$ choices, so the total beyond an absolute constant is less than one. Fix such a tree.

Start at any sufficiently large boundary $q$ with $S\cap[q]=\varnothing$. If $M_p L^{-|S\cap[p]|}\ge2 A_h p^7$ at all later boundaries, induction gives
$$
 Z(S,a)=(1+O(1/q))M L^{-|S|}.
$$
The conditional mean differs from the prediction by the preceding accumulated factor, bounded between the products of $1\pm p^{-2}$ over $p>q$.

## Two depths

Take $q=s$, $k=\lfloor t\log_L A_b\rfloor$. A uniform $k$-set misses the seed with probability at least $n^{-O(1)}$, since $s=O(\log n)$ and $k/n\to\rho<1$. Conditional on this, at least $1/t$ of the sets have at most $jk/t$ positions in the first $j$ outer blocks for every $j$. Indeed rotate the blocks just after a maximum of the partial sums of block counts minus $k/t$. The law is rotation invariant. The prediction along these boundaries is at least $M_s\ge3^s>2A_b n^7$ for large $n$ since $A_b\le7^b$. At the end it lies in $[M_s,L M_s)$, proving the first assertion.

For fixed $\alpha<\beta<\rho$ instead take $q$ the first boundary at or above a sufficiently large constant. It is bounded independently of $n$ by the bound on $h$. A uniform $\lfloor\alpha n\rfloor$-set misses this seed with probability bounded below. Conditional on missing it, the selection density on the remainder is eventually at most $(\alpha+\beta)/2$. The chance that $|S\cap[p]|>\beta p$ for any $p>q$ is at most
$$
 \sum_{p>q}\exp(-(\beta-\alpha)^2 p/2)
$$
by the [sampling-without-replacement Hoeffding bound, Proposition 1.2](https://arxiv.org/pdf/1309.4029) on $p-q$ positions. This is less than half for large enough $q$. At all subsequent boundaries the prediction is then at least $L^{(\rho-\beta+o(1))p}>2A_h p^7$, proving the second assertion for the same tree.

## Surviving span at every depth

Take the [diagonal representation](PREFIX_COVER.md) with coordinates indexed by all translations and permutations of one code. For each restriction of size $j$, the normalized dimension of the span of compatible images equals the fraction $F_j$ of uniform size-$j$ restrictions with a hit. It is independent of the chosen order and anchor. Always $F_j\le\min(1,M L^{-j})$. As $j$ increases, $F_j$ is nonincreasing and $L^j F_j$ is nondecreasing, since given a hit, at least two of seven next anchors keep a witness. Thus a polynomial lower bound at the first theorem depth implies
$$
 F_j\ge n^{-O(1)}\min(1,M L^{-j})\qquad(0\le j\le n).
$$

A reviewer suggested a sharper variant for this span conclusion alone. Use $t$ equal blocks of size $b$ with no seed, $n=tb$, $M=A_b^t$ and $k=\lfloor\log_L M\rfloor$. Fix a restriction on $k$ positions and let $p_j$ count constraints in block $j$. With $\mu_j=A_b^j L^{-\sum_{i\le j}p_i}$ and $\mu_0=1$, the random tree's survivor count $Z_j$ through block $j$ satisfies
$$
 \mathbb E[(Z_t/\mu_t)^2]\le 1+\sum_{j=1}^t A_b/\mu_j.
$$
Indeed each parent's offspring variance is at most $A_b$ times its mean. Conditional means rescale the preceding count by $\mu_j/\mu_{j-1}$, so normalized second moments telescope.

For the cyclic order starting after block $s$, $0\le s<t$, the new reciprocal means are at most $\mu_s/\mu_{(s+j)\bmod t}$ since $\mu_t\ge1$. Write $D=\sum_{i=0}^{t-1}1/\mu_i$. Cauchy gives hit probability at least $1/((1+A_b)\mu_s D)$ in this rotated experiment. Averaging over rotations and uniform restrictions yields a deterministic tree with
$$
 F_k\ge 1/[t(1+A_b)].
$$
By the monotonicities above, $F_j\ge \min(1,M L^{-j})/[L t(1+A_b)]$ simultaneously. Taking $b\to\infty$, $b=o(\log t)$ gives loss at most $n^{1+o(1)}$ at asymptotically optimal rate along these lengths.

Thus symmetrizing surviving span alone cannot force exponential loss relative to its counting upper envelope on near-capacity codes. This does not exclude an adversarial order for an individual unsymmetrized code, nor bounds using intersections of spans for different restrictions. The construction transfers the unknown rate and supplies no numerical improvement. It also works with pentagon parameters and places no linearity, complementary spectral price or theta equality requirements on the calibration graphs.
