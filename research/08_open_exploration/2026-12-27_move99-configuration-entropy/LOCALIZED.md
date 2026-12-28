# A dichotomy at every sublinear scale above the deficit

[Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) ruled out deleting all mixed contacts cheaply. [PARTNERS](PARTNERS.md) forced exponentially many partners in the block size $k$. Here the count in one alternative is exponential in the **whole dimension**, even when $k=o(n)$. The other alternative forces a complementary Gram limit and a specific family of pairs with a single gap three. We do not assume that either alternative is impossible.

Take any sequence of actual codes of size $M=T^n e^{-\Delta}$ and integers
$$
 k\to\infty,\qquad \Delta=o(k),\qquad k=o(n).
$$
Write $p=k/n$, $Q=P^2/w$, $t=Q_{02}$, $a=Q_{00}$, $c=Q_{01}$ as in [TILT](TILT.md). In this note reset to $Q$ instead of the constant matrix,
$$
 L_p=(1-p)P+pQ .
$$
All pairs given positive mass by this tensor have **no three**. Define the uniform mass of a pair by $M^{-1}L_p^{\otimes n}(x,y)$. Use $i$ for the number of ones in the full pair and $j$ for the number of twos.

## A. Long contacts on typical blocks

Suppose for some fixed $\epsilon,b>0$ the mass with $i\le\epsilon n$ is at most $e^{-bk}$ eventually. Then for a $1-e^{-\Omega(k)}$ fraction of all $k$-sets $S$, all but an $e^{-\Omega(k)}$ fraction of the words have at least $e^{\gamma n}$ distinct partners with

* no gap three and all twos in $S$,
* at least $\eta k$ twos inside $S$ and at least $\epsilon n/2$ ones outside $S$.

Here $\gamma,\eta>0$ are constants. The conclusion holds simultaneously for every subset of the words of relative size $e^{-o(k)}$, counting partners within the subset and exceptions relative to it.

**Proof.** Expand over independent Bernoulli resets. Conditioning on exactly $k$ resets costs at most a factor $O(\sqrt k)$ by Stirling. Given a uniform $k$-set $S$ write $W_S$ for the tensor with $Q$ on $S$ and $P$ elsewhere. By Markov, except for an exponentially small fraction of sets, the mass with few ones using $W_S$ is at most $e^{-bk/2}$. For **any** $S$ the mass with fewer than $\eta k$ twos is exponentially small for sufficiently small $\eta>0$. Replace $Q$ by $(Q+P)/2$ there. At equal or adjacent letters the old-to-new ratios are strictly below one because $a<1$ and $c<u$. At gap two the ratio is two. The replacement has total mass at most one by PSD comparison with $P$. This proves the assertion on discarded mass.

Every remaining pair has at least $\epsilon n-k\ge\epsilon n/2$ exterior ones and weight $W_S(x,y)\le u^{\epsilon n/2}$. Fix $0<\gamma<(\epsilon/2)\log(1/u)$. In any subset of labels, take those with fewer than $e^{\gamma n}$ remaining partners within that subset and let their fraction of the original code be $\tau$. Their mutual mass is at least $e^{-\Delta}\tau^2$ by the constant mode of $W_S$ and at most $e^{-\Omega(k)}+\tau e^{\gamma n}u^{\epsilon n/2}$. Thus $\tau=e^{-\Omega(k)}$ uniformly. This is a deterministic conclusion for each good $S$, requiring no union bound on subsets. In particular one can use a random partition with $e^{o(k)}$ such blocks and intersect the good sets of words. Distinct disjoint blocks require disjoint partner lists by actual independence.

## B. Short contacts with a complementary conditional law

If A's mass hypothesis fails, pass to a subsequence with $\epsilon_n\to0$ and mass $e^{-o(k)}$ on $i\le\epsilon_n n$. Use [RESET](RESET.md) with $L_p$ as defined here to obtain $z=o(p)$ positive, $B=L_p-zA$, the restricted Perron weights $f$, $\lambda=e^{-o(zn)}$ and transition law $\nu$. The following conclusions hold on that subsequence.

1. For a uniform axis $s$ and $x\sim f^2$, the whole conditional vector $h_{\{s\},x}$ from RESET converges to $R_{x_s,\cdot}$ in mean square. This includes entries $x_s\pm3$ even though their transition probability is identically zero.
2. The trace-normalized single-axis Grams approach $R/7$ on typical axes, in the closed Move 91 family. For the transition on the original code, $\mathbb E_\nu i=o(n)$ and the expected number of twos of each sign is $(tR_{02}+o(1))k$.
3. For each sign, the sum over pairs with **exactly one** gap three of that sign and no other three, weighted by $f_x f_y$ times the product of $B$ off that site, is
$$
 (R_{03}+o(1))\, n\lambda .
$$
Up to a vanishing relative loss these pairs have $o(n)$ ones and $O(k)$ twos. Here $R_{03}>0$. These are additional pairs on the same labels, outside the support of $\nu$.

**Details of the changes from RESET.** The positive semidefinite difference is now $p(P-Q)$, with strict gap on the four nonconstant surviving frequencies. The comparison to $P-2zA$ still has ratio two at the two killed modes and at least $1+c'p$ at the four other nonconstant modes. For Gram membership use $B=(1-p-z/u)P+(z/u)I+pQ$, with $Q$ completely positive. The restricted matrix can be reducible. Use any nonnegative unit Perron vector and only start at a positive entry. The translation estimate is an inequality upon dropping zero starts. The expectation of a single neighbor entry is controlled by $\mathbb E_\nu i/(n B_{01})$ after summing the signs, since $B_{01}$ stays bounded below. The five-column argument now proves (1) of RESET at block size **one**. Direct division fails on larger blocks because of zeros at gap three. [LAYERS](LAYERS.md) resolves this by counting all such positions first, recovering the full conditional law and the number of distinct supports at typical starts.

For each signed two the transition probability is $pt$ times the corresponding $h$, giving the count. For signed three sum $h_{\{s\},x}(x_s\pm3)$ against $\lambda f_x^2$ over all starts and axes to obtain exactly the weighted sum in part 3. For each designated axis replace that factor by $J/T$ and the others by $L_p$. Its quadratic form is at most one. Restoring the missing factor of $T$ and using the adjacency tilt gives a bound $T e^{-c_0 z D}$ per axis for the weighted sum with more than $D$ ones, for some $c_0>0$. Choose $D=o(n)$ with $zD\gg1+\log(1/\lambda)$ as in RESET. Using $L_{2p}$ instead costs $e^{O(k)}$ on unseparated positions and gains two per two, so a sufficiently large multiple of $k$ gives the other truncation. This proves part 3.

## Scope

The alternatives concern a given family and scale. Different subsequences can behave differently. The argument for A needs a uniform exponential loss on the short contacts. The complementary conditional law in B is necessary for failure of that loss, and a finite-dimensional relaxed Gram close to $R$ alone does not supply B. This proof uses true codes even for the comparison at the second adjacency weight. [B71](SHADOW.md) does not impose those identities.
