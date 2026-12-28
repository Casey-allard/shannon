# Reading fixed sites and following the code give different exponents

[G45](../phase3_audit/G45.md) randomizes the site order with a short seed. It gives high Shannon entropy but fixing the seed costs only $o(n)$ nats. We need a fifth-moment statement even after that much conditioning. Here each node chooses its own fresh sites. In contrast to [ORDERS](ORDERS.md), the test can optimize over **all** subsets after seeing the code, the rate can approach capacity, and the statistic directly controls the five-word count through [TRANSCRIPT](TRANSCRIPT.md).

## Sharp separation for this construction

Use the [tree](TREE_LAWS.md) of limiting rate $R\ge3.25$, choosing $m$ with $\log n=o(d)$, for example $m=d$. At each node take a uniformly random ordered block of $d$ unused sites, independently given the ancestor choices. For $X$ uniform on the resulting code, with probability tending to one, simultaneously for every $S\subset[n]$, $|S|\le .03n$,
$$
 H_5(X_S)\ \ge\ \tfrac54(\log R)|S|-o(n). \tag{1}
$$
This persists for every subcode of relative size $e^{-o(n)}$ by domination of each probability by a factor $M/M'$. The slope exceeds 1.47. It is sharp for the worst fixed projection at any linear size in range. Indeed take the first $\lceil |S|/d\rceil$ blocks of a **single** path and choose $S$ from them. At least $B^{-\lceil |S|/d\rceil}$ of all messages give the same answer, so $H_5\le\tfrac54(\log R)|S|+o(n)$. Inside a large subcode choose a most populated prefix at that depth, giving the same argument.

In contrast, at every whole-block depth the adaptive transcript has entropy at most $(\log R_n)|S|$, even in any subcode. At limiting theta rate the two slopes are about 1.499 and 1.199. The [count threshold](TRANSCRIPT.md) of 1.27823 lies strictly between them. The same trees can simultaneously satisfy [all eight frame conditions](TREE_LAWS.md) since that theorem is uniform in the schedule.

## The mean at a node

Fix $S$. At a node $v$ before its own random choices let $N$ be the number of sites left and $s$ the number of those in $S$. Given the realized subtree, let $Y_v$ be the $\ell^5$ norm of the probability vector on those $s$ sites from a uniform continuation. At every node of depth at most $.03n/d$,
$$
 \mathbb E[Y_v^5\mid\text{ancestors}]\le 7^{-4s}\exp(O(d+\log n)). \tag{2}
$$
Draw five independent continuation messages. For $i=2,\ldots,5$ let $l_i$ be the longest common prefix in blocks with any preceding message. The probability of prescribed lengths is at most $24 B^{-\sum l_i}$ by successive union bounds. Given the messages, path $i$ can share translation components with preceding paths only in its first $l_i+1$ blocks, capped at the remaining depth. Let $D_i$ count queried sites there, meaning sites in $S$. After fixing the site orders, expose the translation components along the five paths successively. Matching every earlier path on $S$ costs at most $7^{-4s+\sum D_i}$ in probability, since each later fresh component is uniform and independent.

Conditional on the messages each individual path still uses a uniform ordering. For a prefix of $q$ positions, expanding a product of indicators gives
$$
 \mathbb E 7^{4D_i}\le (1+2400s/N)^q
$$
since any specified $j$ positions all hit $S$ with probability at most $(s/N)^j$. By Hölder the expectation of $7^{\sum D_i}$ is at most
$$
 (1+2400\cdot .03/.97)^{d\sum_{i=2}^5(l_i+1)/4}.
$$
The base is strictly below $3.25^4$ by [interval replay](../checks/adaptive.py). The four shared-length penalties therefore absorb the factors for the $l_i$ blocks, leaving $\exp(O(d))$ for possible splitting blocks. Sum over the at most $(m+1)^4$ vectors of lengths to obtain (2).

## Simultaneous concentration without losing a rare branch

Conditional on the order and translation at a node, the child norms are independent. For each dyadic $t$ from 1 down to the first level below $7^{-4n/5}$, exponentiate the sum of $\min(Y_w,t)/t$ over children $w$. Since $e^x\le1+(e-1)x$ on $[0,1]$, Markov gives
$$
 \sum_w\min(Y_w,t)\le 2\sum_w\mathbb E[Y_w\mid v]+10nt
$$
except with probability at most $e^{-10n}$. Here conditioning includes the node and its ancestors. A union bound works for every node, set and level since there are at most $(m+1)7^n$ nodes, $2^n$ sets and $O(n)$ levels. Each norm is at least $7^{-4n/5}$. Select the smallest listed $t$ at least the largest child norm.

The probability vector is the average of the child vectors after inserting their determined letters in the current block. Such insertion preserves each norm. The triangle inequality, (2) and Jensen give, at depth $j<\lfloor |S|/d\rfloor$,
$$
 Y_v\le e^{O(d+\log n)}7^{-4(|S|-(j+1)d)/5}
       +\frac{20n}{B}\max_w Y_w .
$$
Stop at depth $\lfloor |S|/d\rfloor$ with the bound one. In the expansion each step along the maximizing path pays $d\log R_n-\log(20n)$ and each remaining site in the first term pays $\tfrac45\log7>\log T$. Consequently
$$
 \log Y_{\rm root}\le -|S|\log R_n+O(d+(n/d)\log n).
$$
Multiplying by $-5/4$ proves (1). The exceptional branch term is essential because one prescribed path can dominate the fifth moment on its own prefix sites.

## Exact cost of choosing the sites

Fix a linear query depth $k\le .03 n$. Allow a deterministic adaptive rule to use at most $D$ different **unordered** sets of $k$ sites over all answer strings. It may choose any order inside each set. On the above codes, and on every subcode losing $o(n)$ log size, the least possible transcript entropy is
$$
 \boxed{\displaystyle
 \min H_5(Y)=\max\left\{k\log R,\ \frac{5k\log R-\log D}{4}\right\}+o(n).}
$$

For any one set, distinct transcripts using it must specify distinct assignments on it, since the deterministic rule reconstructs the order from the answers. Thus the sum of their fifth powers is at most the fifth moment for the fixed set, bounded by $e^{-5k\log R+o(n)}$. Sum over the menu. Also every transcript has probability at most $e^{-k\log R+o(n)}$ by taking a fifth root of the same fixed-set bound. Its fourth power times its probability bounds its contribution once this maximum is substituted. These give the two lower bounds on entropy.

For the reverse, read $j=\min(\lfloor\log D/\log B\rfloor,\lfloor k/d\rfloor)$ full tree blocks adaptively. For each occupied prefix choose one descendant at depth $\lceil k/d\rceil$ of largest conditional mass. Fix the remaining queries for that prefix along this single descendant path, truncating the last block if needed. This uses at most $B^j\le D$ sets. A prefix of mass $p$ contributes at least $(p B^{j-\lceil k/d\rceil})^5$ to the transcript moment. The prefix masses have fifth powers summing to at least $B^{-4j}$ by convexity. Hence the full moment is at least $B^{j-5\lceil k/d\rceil}$, giving equality in exponent including on the subcodes.

At hypothetical theta rate, for the right side of [TRANSCRIPT (1)](TRANSCRIPT.md) to give a positive linear gain one must exceed
$$
 \frac{\log D}{k}=5\log T-4\gamma=0.8833904\ldots
$$
by a positive margin. Any fixed larger exponent suffices on these trees. This prices the number of possible query sets for the method. The statistic itself can be large even when the observer is restricted to one set.
