# An abstract assignment with no short odd cycle

The [Stage 28 examples](../../05_exact_theta_stages/stage28_direct_c7_attack/cycle4/HISTORY_CHECK_CYCLE4.md#L76) involve the compatibility graph of slices. Here a vertex represents a word at one selected axis. We test whether the balanced slices, matchings, common PSD matrix and expansion in the new argument already force short cycles. B74 shows why matching tests alone do not suffice. We keep the full seven-slice target **exactly**. The construction fails a different necessary condition for physical codes.

## A translation graph

Take $N\to\infty$ through odd primes and $D=\lceil\exp(\sqrt{\log N})\rceil$. Choose $D$ independent uniform samples $s_j$ in $\mathbb Z_N$. Let $Q$ be averaging by addition of a uniform choice from $\{\pm s_j\}$. There is a choice with all these residues distinct, all nonconstant eigenvalues of absolute value at most $\eta=D^{-1/4}$, and no odd closed walk of length at most $L=\lfloor\sqrt{\log N}/3\rfloor$ in its support.

Indeed collisions or zeros cost $O(D^2/N)$ in probability. Each nonconstant eigenvalue is an average of bounded independent mean-zero cosines by character diagonalization. A union bound and Hoeffding give failure probability at most $2N\exp(-D\eta^2/2)$. For an odd word in the signed steps, the integer multiplicities cannot all sum to zero separately by parity. All coefficients have magnitude less than $N$. Thus each possible odd word returns with probability $1/N$. The sum of $(2D)^j/N$ over $1\le j\le L$ tends to zero. The argument concerns odd walks only, since even cancellations are present.

Use seven slices of $N$ points, putting an edge between $(a,x)$ and $(b,y)$ precisely when $a,b$ are separated and $Q_{xy}>0$. Every walk projects to a walk in the translation graph, so the same odd girth bound holds on **all** triples at once. Every separated pair of slices has a perfect matching for each shift. No edges are assigned within a slice.

## Exact PSD and robustness

Use the [cycle matrix](RESET.md) $R$ and put
$$
 X=I+(R-I_7)\otimes Q.
$$
On constant fiber vectors this is $R\succeq0$. On each other frequency it is $I_7+\lambda(R-I_7)$ with $|\lambda|\le\eta$ and $\|R-I_7\|\le T-1$ by the nonnegative row sums off the diagonal. Thus $X$ is PSD for large $N$. Its diagonal is one, its support is correct, and every target row sum is exact. Entries off the diagonal are $O(1/D)$.

Even after arbitrary deletion of $o(ND)$ edges, feasible matrices with total deviation $o(N)$ exist. Remove from the matrix all vertices losing more than $\epsilon D$ incident edges, choosing $\epsilon\to0$ slowly enough that this removes $o(N)$ vertices. Use the principal submatrix on the others and zero the entries on deleted edges. The symmetric perturbation has operator norm $O(\epsilon)$ by absolute row sums. Add $O(\epsilon)I$ to restore positivity, divide by the new diagonal and use identity on removed vertices. The sum of entries lost to removed vertices is $o(N)$ since each column had constant sum. The other losses are $O(\epsilon N)$. For instance if $k=\lfloor\sqrt{\log N}\rfloor$ this handles $7Nk e^{o(k)}$ arbitrary edge deletions at the tested axis.

The unmodified graph also supports the [one-axis ball expansion](BALLS.md) with uniform mass. In a triple a bipartite induced set has each color class of size at most $(1+2\eta)N$. Indeed two subsets of different slices without edges have product of sizes at most $\eta^2 N^2$, by centering indicators in the $Q$ pairing. Thus at most one slice per class has more than $\eta N$ points. For any nonempty subset of size $xN$ of one slice, its neighbors in a second slice have size at least $xN/(x+\eta^2)$ by Cauchy–Schwarz on $Q\mathbf1_S$ and the spectral bound. Given a bipartite set $U$, put $u=|U|/N$ and take its largest slice of size $xN\ge uN/3$. Its neighbors in the other two slices alone give an external boundary of size at least
$$
 N\left(2x/(x+\eta^2)-(u-x)\right)
 \ge |U|\left(2/(u+3\eta^2)-2/3\right).
$$
For $u\le 2+4\eta$ this is more than $(b-1)|U|$ for large $N$, with $b$ of BALLS.

## Why this cannot be the physical exterior

The support of the block $Q$ between any two separated slices would give a contraction with normalized total one, but **only one** singular value above $0.66$. The [physical support theorem](SPECTRUM.md) requires linearly many if the exterior size is $m$ and $\log(T^n/N)=o(m)$. Consequently even relabeling the fibers arbitrarily and changing the proposed dual cannot embed the graph on whole near-rate slices with all assigned edges confusable outside. This is an obstruction on supports, not a claim that every graph of high odd girth mixes this well.

This example is a one-axis test. It supplies neither a simultaneous assignment covering all pairs nor physical codewords. Its role is to rule out a proof of bounded length from the one-axis PSD equations, expansion and matching information alone.
