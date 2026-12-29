# An interior reduction for the exact rate

[Observation law](CLUES.md) · [Boundary test](NEIGHBORS.md) · [G103](../G103.md) · [Ordinary channel precedent](CEILING.md) · [Translated trees](CLOSURE.md)

A consequence for strategy is that **if theta is attainable, it is attainable with the opposite of the minimum adjacent density** in the CLUES experiment. Even after revealing a sublinear amount of information, the posterior notes in this construction behave locally as independent ternary noise. A proof confined to extremal phases would need a separate reduction in the other direction.

B94 considers a fixed memoryless channel and uniform messages. The squared weighting in CLUES can change the mass of rare outputs. We control a sum over the actual code simultaneously for a large class of tests chosen after the code. Neither independence of the noises under the tilted law nor an adversary ignorant of the code is needed.

## A finite estimate

Let $s=7/T$, so $2<s<3$. Take any separated block code with $B$ words of length $d$. Use $m$ successive message blocks. At each internal node of the tree independently translate the entire next block code uniformly in the torus. Two paths first differing at a block use the same translation there, so all $B^m$ leaves are separated, in length $n=md$.

A test gives a word weight
$$
 L(x)=\prod_{i=1}^n \lambda_i(x_i\mid x_{<i}),\qquad
 0\le\lambda_i\le1,\qquad\sum_a\lambda_i(a\mid x_{<i})\le s.
$$
Write $Z_L=\sum_{x\in C} L(x)$. For every fixed test and positive integer $p$,
$$
 \mathbb E Z_L^p\le [p(m+1)T^d]^p. \tag{1}
$$
Expand over ordered message paths with repetition. When adding path $j$, let $h$ be its longest common prefix in blocks with any earlier path (zero for the first). For each $h$ there are at most $j B^{m-h}$ choices. Conditional on all translations along the earlier paths, after block $h+1$ the new path uses fresh independent uniform letters. For fixed message indices the new blocks are independently translated even if their unshifted code symbols are identical. Integrating the weight backwards over these letters costs at most $T^{-d(m-h-1)_+}$ by the row sum bound. Other factors are at most one. Sum the last path out first, using $B\le T^d$, and repeat. This includes duplicates and paths differing only in the final block.

Consequently for a fixed family of $N\ge1$ tests some tree satisfies
$$
 \log\max_L Z_L\le d\log T+\log(m+1)+\log p+(\log N)/p .
$$
In particular there is a **single** tree satisfying, for every $0\le k\le n$, the bound
$$
 \log Z_L\le d\log T+k\log 7+O(\log(n+1)) \tag{2}
$$
for all tests where each step looks at any specified set of at most $k$ earlier letters. The sets may differ by step and be chosen after the tree. Indeed there are at most $2^{n^2}$ choices of sets. For fixed sets the maximum is attained at vertices of every row polytope by multilinearity. The vertex count $V$ for one row is an absolute constant. Thus $N\le 2^{n^2}V^{n7^k}$. Use $p=n^2 7^k$ and increase the bound by $\log(2(n+1))/p$ to make failure probability at most $1/(2(n+1))$ for each $k$. The proof also covers a causal state machine with at most $7^k$ states and time-dependent transition and row tables by counting its tables, increasing only the logarithmic remainder. A fixed set of $k$ potentially different earlier letters at each step need not be stored by such a machine.

## After arbitrary observations

If $\Theta=T$, take $d,m\to\infty$ with $\log B/d\to\log T$ and choose trees as in (2). These still approach $T$. Uniform unit amplitudes give $g=o(n)$ in CLUES. In fact use **any** nonnegative unit amplitudes on these trees with $g=o(n)$.

Write $U_i=X_i-Z_i\in\{-1,0,1\}$ and $w=(u,1,u)/s$ in that order. By CLUES,
$$
 H(X\mid Z)=\mathbb E\sum_i -\log K(U_i)+o(n),\qquad
 \sum_i\Pr(U_i=0)=n/s+o(n).
$$
For each $Z$ and arbitrary extra disclosure $D$, choose at each site a set of at most $k=o(n)$ earlier sites. Let $q_i$ be the conditional law of $U_i$ given $Z,D$ and those earlier letters. The sets are functions of $Z,D$. Define
$$
 G(q)=\max_{0\le\lambda\le1,\ \sum\lambda\le s}
 \sum_{j=-1}^1 q(j)\log\frac{\lambda(j)}{K(j)} .
$$
Zero masses contribute zero. The maximum is attained and nonnegative by the row $K$. Then
$$
 \boxed{\sum_i\mathbb E G(q_i)\le I(X;D\mid Z)+o(n).} \tag{3}
$$
For each fixed observation and disclosure use maximizing rows for all possible contexts, translated by $Z_i$, giving the four impossible letters weight zero. For the conditional word law $P$, the log sum inequality gives $H(P)+\mathbb E_P\log L\le\log Z_L$. Apply (2), average, and subtract the CLUES identity. The remainder is independent of $D$. The same argument applies to a state computed causally using the observation and disclosure to specify the tables.

If $I(X;D\mid Z)=o(n)$ then
$$
 \frac1n\sum_i \mathbb E D_{\rm KL}(q_i\Vert w)\longrightarrow0. \tag{4}
$$
Indeed the gain vanishes exactly for equal endpoint masses and central mass at least $1/s$. To see this, shift weight between the two endpoints, then from the center to an endpoint, at $(u,1,u)$. These directional derivative conditions suffice by concavity. The gain is lower semicontinuous as a supremum using strictly positive feasible rows (mix an optimizer with $K$). Any weak limit of the law of $q_i$ at a random site therefore lies on the zero set. Its mean central mass is $1/s$, forcing $w$ itself. Divergence to $w$ is continuous on the closed ternary simplex.

In particular for **any adaptive partition after seeing $Z,D$ into parts of size at most $o(n)$** the sum of the expected divergences of the posterior block laws from the corresponding products of $w$ is $o(n)$. Use all earlier sites in each part and the divergence chain rule. For growing parts this controls divergence per letter, without a total variation assertion for an entire large block. For bounded parts it gives average total variation convergence. All statements are uniform over such choices for given bounds on size and information. They impose no independence between parts.

## Stability under rare conditioning

We may change the joint law $\pi$ of CLUES in (3) and (4) to any $Q$ with $D_{\rm KL}(Q\Vert\pi)=o(n)$ before disclosing $D$. Expanding log densities, with entropy quantities evaluated under $Q$, gives
$$
 d_X+D_{\rm KL}(Q_X\Vert v^2)+2e
 =d_Z+g+2D_{\rm KL}(Q\Vert\pi)-D_{\rm KL}(Q_Z\Vert\pi_Z).
$$
The arbitrary-law bound in CLUES gives $d_Z\le(14/15)(d_X+2e)$, so all left terms are $o(n)$. The two estimates before (3) follow by the entropy chain rule and Pinsker.

For the original squared law, let $\mu$ be the prior with one output missing. By CLUES the law of $\mu$ for a random site concentrates near $\mathcal P$ in NEIGHBORS. By (4) its posterior after the final update is close on average to $w$ translated to the output. On $\mathcal P$ all seven outputs have positive uniform mass. For the updated endpoint and center ratios to match $w$ at every output requires $\mu$ constant on each triple, hence uniform. This passes to limits by compactness as in CENTERS. In particular the expected adjacent density tends to $4u/s^2$, the **maximum** in the limiting polygon since the third coefficient vanishes.

Draw any fixed finite bipartite tree of observations and words with at least one edge. Start with an observation from $\pi_Z$. At each edge draw a fresh child given its parent by the corresponding conditional law of $\pi$. Then the empirical single-site distribution of the whole tree is exponentially concentrated at the law of a uniform root with independent increments $w$ along the edges.

Indeed after conditioning on any event of probability $\exp(-o(n))$, the divergence of the whole experiment from its original law is $o(n)$. Every edge has this divergence bound by projection. In parent-first order, the chain rule also gives $o(n)$ mutual information for each child with all prior nonparent nodes given its parent. Apply (4) for word children with those nodes disclosed. For observation children, $e$ plus this mutual information bounds the sum of individual conditional divergences to the prescribed noise. Projecting histories to the current site and adding the root deficiency gives a sum over sites of divergences to the ideal tree law of $o(n)$. This proves convergence of expected empirical frequencies even under the conditioning. If exponential concentration failed, pass to a subsequence and condition on a single pattern deviating in a fixed direction by a fixed positive amount, a contradiction.

Thus in the two-word redraw both $N_1/n$ and $N_2/n$ concentrate exponentially at $4u/s^2$ and $2u^2/s^2$ respectively. This concerns the constructed family. It does not imply every near-optimal code has this behavior.

## The price of lifting a posterior to the vertices

Suppose that for a uniformly selected position the conditional noise law given $Z,D$ is within vanishing mean total variation of the vertex table of NEIGHBORS for a label $j\in\mathbb Z_7$ determined by the site and $Z,D$, with the seven labels asymptotically equally frequent in expectation. Then
$$
 \liminf I(X;D\mid Z)/n\ \ge\
 \frac{2u}{s}\log(1/u)-\frac27\big(H(q_3)-\log s\big)
 =0.22346605\ldots
$$
where $q_3$ has entries $(1-u)^2$, $1-(1-(1-u)^2)^2$, and the remaining probability. For rows $0,\pm1,\pm2$ the support has at most two pitches, so setting weight one on that support is feasible. For rows $\pm3$ all masses are below $1/s$, and $\lambda=sq_3$ gives expected log weight $\log s-H(q_3)$. Use these values in (3) by lower semicontinuity, and average the baseline using the table's mean noncentral probability $2u/s$. The bound applies even to randomized disclosures with no restriction on the alphabet. It does not say that such disclosures exist. A decomposition of separate probabilities into convex combinations need not lift to a common random label on complete words.

## Seven neighbors with overlapping queries

Assume the hypotheses of (4). At each target position allow up to $K_*$ other true notes, for any fixed $K_*$ including seven. Choose their indices using all of $Z,D$, without any bound on reuse. The mean total variation distance of the target noise posterior from $w$ still tends to zero. Hence optimal mean success in guessing the target tends to $1/s$, attained by copying the observed pitch.

Here is why arbitrary order and repeated helpers are harmless. Let degree count helper appearances. For dyadic $L=1,2,\ldots,2^{J-1}$ let $H_L$ contain the sites of degree greater than $L$. Summing $L|H_L|$ over these levels gives at most $2K_* n$. Choose a deterministic level with $\mathbb E|H_L|\le 2K_*n/(LJ)$. Reveal its true notes at additional conditional information cost at most $\log(3)\mathbb E|H_L|$, since the indices are known. Omit those targets and remove those helpers from each remaining group of target and helpers.

Each remaining site occurs at most $L+1$ times. Greedy coloring partitions the groups into at most $1+(K_*+1)L$ classes of disjoint groups, using only $Z,D$. In each class apply (3) with the enlarged disclosure, conditioning each group member on its numerical predecessors in its group. Ignore nonmembers by nonnegativity. For fixed $J$, summing over classes gives total expected gain at most $O_{K_*}(n/J)+o(n)$ over at most $(K_*+1)n$ occurrences.

For each resulting conditional distribution $q$,
$$
 G(q)\ge (q_+-q_-)^2/4,\qquad G(q)\ge (1/s-q_0)_+^2/4.
$$
Use endpoint weights $u(1\pm t)$ with center one and $t=(q_+-q_-)/2$ for the first. For the second use center $1-t$, endpoints $u+t/2$, with $t=(1/s-q_0)_+/2$. Both follow from $\log(1+x)\ge x-x^2$ on $[-1/2,1/2]$.

By (4) before revealing helpers, the absolute value of the **signed** sum of expected central deviations over occurrences is at most $(L+1)o(n)$ by conditioning back on $Z,D$. Thus Cauchy–Schwarz controls both tails and the total expected variation distance over chain steps is $O_{K_*}(n/\sqrt J)+o(n)$. Telescoping the conditional products gives this bound for the sum of joint group distances from product noise. The mean distance of a target conditional on all its helpers is at most twice the joint distance by the triangle inequality and marginalization. Forget unused revealed sites by convexity, charge the omitted targets at most $2K_*n/J$, then take $n$ and subsequently $J$ to infinity.

Adaptive queries of fixed depth $a$ use at most $(3^a-1)/2$ possible helper indices in their entire decision tree given $Z,D$ and independent coins. Reveal that union and then forget the unused answers. Likewise a fixed number of rounds with bounded fan-in and public wiring unrolls to a bounded set of inputs. The target's own true value must be excluded throughout. Hidden information used to choose neighbors outside this protocol must be charged to the disclosure. See [repeated exchanges](FLOCK.md#repeated-exchanges-preserve-the-exact-asymptotic-objective) for a different regime.
