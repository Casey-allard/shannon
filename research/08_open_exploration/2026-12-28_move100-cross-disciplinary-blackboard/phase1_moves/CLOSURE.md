# Exact exponential costs of closing the contacts

[SHIFT](SHIFT.md) forces mutual threes, which prevent an edge of its own kernel from joining two typical partners. Could the remaining closed triangles already be too rare at theta rate? [B70](../../2026-12-27_move99-configuration-entropy/WALKS.md) treated trees, where each fresh label can be summed freely. A closing edge changes the normalization and the cost of every possible identification of vertices. Here we calculate both for the shift kernel. The answer also covers cliques, where [trace powers alone](../../2026-12-27_move99-configuration-entropy/MOMENTS.md) do not count all the edges.

Take $K$ of [SHIFT](SHIFT.md) on **all** coordinates, with entries $b,c_1,t,0$ at distances $0,1,2,3$. For a fixed graph $G$ on $r$ vertices and a code of size $M$ write
$$
 Z_G(C)=\frac1M\sum_{x_1,\ldots,x_r\in C}\prod_{ij\in E(G)}K^{\otimes n}(x_i,x_j).
$$
Repeated words are included. For a partition $\pi$ of the vertices into $q$ blocks define
$$
 L_\pi(R)=R^{q-1}\,\mathbb E\prod_{ij\in E(G)}K(U_{\pi(i)},U_{\pi(j)}),
$$
where the $U$ are iid uniform letters and $\pi(i)$ denotes the block of $i$. Write $L_*$ for the discrete partition.

**Theorem.** At any attainable limiting rate $3.25\le R\le T$, the smallest limiting value of $Z_G(C)^{1/n}$ is as follows.

| Graph | Smallest root | At $R=T$ |
|---|---|---|
| Any fixed cycle of length $r\ge3$ | $L_*(R)=R^{r-1}\operatorname{tr}(K^r)/7^r$ | $0.407504\ldots$ for a triangle |
| Four-clique | $L_*(R)$ | $0.082402\ldots$ |
| Any fixed clique of size $r\ge5$ | $b^{\binom r2}$ | $0.012264\ldots$ for size five |

The statement at $T$ is conditional on attainability. The theorem bounds all liminfs from below and constructs sequences achieving the limits. For cycles and four-cliques the construction can also make **every prescribed exponentially unlikely event** under the discrete partition's product law have exponentially small relative mass. This works simultaneously for subexponentially many prescribed events with a common exponent on finitely many such graphs. In particular simply asking for many closed triangles with shifted empirical frequencies cannot separate equality from strictness.

## Lower bounds

For a cycle the sum is the trace of a power divided by $M$, so use the [translation average](../../2026-12-27_move99-configuration-entropy/MOMENTS.md#universal-lower-bounds). For a clique let $W$ be the ambient tensor matrix. The clique sum with vertex weights $f$ in the nonnegative orthant is convex in $f$. In its Hessian, fix the last $r-2$ labels. Their contribution is a nonnegative scalar times
$$
 \operatorname{diag}(g)W\operatorname{diag}(g),\qquad
 g(x)=\prod_{j=3}^r W(x,x_j).
$$
This follows by differentiating on two distinct labeled vertices, including when their chosen words coincide. Each summand is PSD. Averaging translates of the code indicator therefore bounds $Z_G$ below by $L_*(M^{1/n})^n$. The all-equal terms separately give $b^{n|E(G)|}$.

## Upper construction and exceptional events

Take codes of block length $d\to\infty$ and size $B$ with $R_d=B^{1/d}\to R$. Use $m\to\infty$ blocks, so $n=md$. At each node of the tree of message prefixes translate the next block code by an independent uniform vector. The $B^m$ words separate at their first differing block. Follow an ordered tuple of $r$ messages and record the partition by identical message prefixes. It only refines. There are polynomially many such histories in $m$ for fixed $r$, with at most $r-1$ splitting levels.

At a nonsplitting level with $q$ current classes there are at most $B^q$ next-label choices. For each, the translated letters have exactly the law for that partition independently across the block, since the different prefixes have fresh translations. Charging $1/B$ for the normalization, this costs at most $L_\pi(R_d)^d$. A splitting level costs at most $B^{r-1}b^{d|E|}=e^{O_r(d)}$. Summing gives
$$
 \mathbb E Z_G(C)\le e^{o(n)}\max_\pi L_\pi(R_d)^n.
$$

When the discrete partition wins strictly, histories not discrete after $\lfloor\eta m\rfloor$ levels lose $e^{-\Omega_\eta(n)}$ for every small fixed $\eta>0$. On other histories the remaining weighted letters after that prefix are independent with the discrete product law, namely probabilities proportional to the edge products on one letter tuple. Every prefix of positive weight is supported by this same law. If the smallest positive one-coordinate probability is $p_*$, fixing this prefix inflates any event probability by at most $p_*^{-\eta n}$. Choose $\eta$ small enough to retain exponential decay. Markov and a union bound select actual codes satisfying the exceptional-event estimates and the upper exponent simultaneously. The lower bound above normalizes the events on these codes. No adaptive choice of events after seeing the random code is justified.

## Which partitions win?

For cycles put $H=K/(1+2u)$ and $p_i=(H^i)_{00}$. These return probabilities decrease to $1/7$ by PSD and the strict gap of the nonconstant modes. For a partition with $l=r-q$ identifications the ratio to the discrete value is $(7/R)^l$ times the chance that a stationary $H$ walk, conditioned to return at step $r$, satisfies the identifications. For $l=1$ the chance is $p_j p_{r-j}/p_r$ for some $1\le j<r$. In a triangle use $p_1p_2/p_3$. For $r\ge4$ use $7\max(p_1p_3,p_2^2)$. Both give ratios below one. For $l\ge2$ each repeated visit to an already specified label costs at most $p_1$ before conditioning, as does the closing step. The ratio is at most
$7p_1(7p_1/R)^l<1$.

For cliques divide all entries by $b$, making the all-equal value one. For a partition of sizes $s_1,\ldots,s_q$ the normalized value is
$$
 (R/7)^{q-1}\sum_{z_2,\ldots,z_q\in\mathbb Z_7}
 \prod_{i<j}(K(0,z_i-z_j)/b)^{s_i s_j},\qquad z_1=0.
$$
The [rational replay](../checks/branches.py) checks all integer partitions at sizes four and five. For size four the discrete ratio to every competitor is increasing with $R$, so check $3.25$. For five, check all competitors to the single block at $T$. For a larger clique any partition with a repeated vertex reduces to a smaller one by deleting one copy, which can only increase the normalized integrand. For a discrete partition sum out the last letter by Hölder. Its contribution including the factor $R/7$ is bounded by
$$
 (T/7)(1+2(c_1/b)^{r-1}+2(t/b)^{r-1})<1
$$
for $r\ge6$. This proves the table by induction.

### What the fifth word changes

At five the all-distinct **coordinate law** (five independent letters before weighting, which may coincide) has base $0.008942\ldots$ at $T$, below the all-equal contribution. Algebraically deleting the all-equal summands need not remove their exponent. In the feedback construction, choose five distinct compatible words in the last block after a common prefix of length $m-1$. Such a tuple exists for all sufficiently large $d$ by averaging the size of a three-letter box, whose mean is $B(3/7)^d$. Use one such tuple for each prefix. Its last-block weight is at least $t^{10d}$. Even with distinct words the normalized sum therefore exceeds or equals
$$
 B^{-1} b^{10(n-d)} t^{10d}.
$$
Its $n$th root tends to $b^{10}$. This lower example uses differences on only $o(n)$ sites. A test requiring a linear number of differences on **every** edge removes this particular contribution. It does not by itself analyze tuples whose split is delayed for a positive fraction of the length.

## First bounds with all ten pairs separated

Here is a comparison that discards every near-diagonal tuple on **each** edge. Let $Z_{\rm far}$ be the five-clique sum above, requiring at least $n/100$ distance-two sites on every edge. The kernel already rules out threes. If $T$ is attainable, the infimum of the limiting lower roots at that rate satisfies
$$
 \boxed{0.0029\ <\ \inf\liminf Z_{\rm far}^{1/n}\ <\ 0.012025.}
$$
In particular the all-equal base $0.012264\ldots$ is now strictly too high. The discrete base $0.008942\ldots$ lies between the bounds. The conditional comparison does not establish attainability.

**Upper.** In every contributing tuple of the translated construction take a pair that separates into distinct message prefixes at the last split. Earlier than this block its two words agree. Later all five prefixes are distinct. The split itself costs only $\exp(O(d))$. Multiply each later one-coordinate weight by $7.18$ when that designated pair has distance two. Write $g=L_*(T)$ and $h$ for its part where the designated pair has distance two. Then $g+6.18h<b^{10}$ by [exact enclosure](../checks/branches.py). All earlier nonsplitting blocks already have base at most $b^{10}$. At least $n/100-d$ of the rewarded differences are necessary. Summing over histories and applying Markov as before gives upper root at most $b^{10}7.18^{-1/100}<0.012025$. The rate of the block code is at most $T$, as needed for all the upper estimates.

**Lower.** Observe a uniform codeword with independent noise of probability $p=0.4$ at zero and $q=0.3$ on each side. Write $L(z\mid x)$ for the channel, $P_Z$ for the output law, and draw five independent posterior words given the same $Z$. With probability tending to one all ten pairs qualify. Indeed a typical redraw has at most $(p+\epsilon)n$ centers and has posterior mass at most
$$
 \exp\{-n[H(p,q,q)-\log(7/T)-3\epsilon]\}
$$
for sufficiently large $n$. This follows from concentration of its channel log likelihood, the counting bound $P_Z(Z)\ge7^{-n}e^{-\epsilon n}$ outside exponential probability, and the rate assumption. Given $Z$ and a first word with typical center count, at most $\exp(n[h_2(0.01)+(p+\epsilon)\log2])$ second words have too few twos, by [the sign-cylinder argument](REDRAW.md#distances-and-shared-patterns). Here $h_2$ is binary entropy in nats. The difference of exponents at zero error exceeds $0.0089$. Take small fixed $\epsilon$ and use a union bound, counting atypical redraws separately.

Let $D(x_1,\ldots,x_5)=\sum_z\prod_j L(z\mid x_j)$ and $W$ be the ten-edge kernel product. The exact change of law gives
$$
 Z_{\rm far}=M^4\mathbb E[P_Z(Z)^4\,\mathbf1_{\rm far}\, W/D].
$$
Indeed every positive-weight tuple has a common observation. In each coordinate the letters lie within a consecutive triple, as is seen by translating one letter to zero and using the absence of threes. With a uniform noise this identity also needs the multiplicity $D$.

For one coordinate, Hölder over ten pairs bounds its contribution to $D$ by
$\prod_{i<j}(\sum_z L(z\mid x_i)^{5/2}L(z\mid x_j)^{5/2})^{1/10}$,
using single-letter likelihoods in this expression. The three possible sums are $p^5+2q^5,2(pq)^{5/2},q^5$. Divide $b,c_1,t$ by their respective tenth roots and call the results $B_0,B_1,B_2$. They satisfy $B_0>B_1>B_2$ and $(B_1/B_0)^4>B_2/B_0$.

Given an output, let $s$ be a redraw's posterior probability of being off-center at one site. A pair there has probability $2s(1-s)$ of distance one and at most $s^2/2$ of distance two. Its expected log adjusted weight is at least
$$
 \log B_0+\tfrac12 s\log(B_2/B_0),
$$
by the preceding fourth-power inequality. Average $s$ to $2q$ by the original channel. Conditioning on the qualifying event changes normalized log expectations by $o(1)$ because the logs of $W/D$ and of realized $P_Z(Z)$ are bounded in absolute value by $O(n)$. Apply Jensen on that event and use $H(Z)\le n\log7$. The lower root is at least
$$
 (T/7)^4 (B_0^{1-q}B_2^q)^{10}>0.0029.
$$
The two estimates have different sources of slack. The upper allows late separation of the last pair. The lower replaces the full five-word overlap by pairwise Hölder bounds and uses only the mean posterior off-center probability.
