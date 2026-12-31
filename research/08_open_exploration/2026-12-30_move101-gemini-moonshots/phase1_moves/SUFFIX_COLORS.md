# Suffix-Coloring Lower Bound for Partial Cross-Separation

Let $q \in \{5, 7\}$, $m = 3$, $D = q/3$, $T = \vartheta(C_q)$, and $\Theta = \Theta(C_q)$, so $D < \Theta \le T$. Fix $\lambda \in (0, 1)$, set $\ell = \lfloor \lambda n \rfloor$ and $t = n - \ell$, and write $\Phi_q(L) = q^\lambda p_{L+1}^{-(1-\lambda)/L}$. Let $H_n$ be a spanning subgraph of the suffix strong power $C_q^{\boxtimes \ell}$ on vertex set $\mathbb{Z}_q^\ell$, with chromatic number $\chi_n = \chi(H_n)$ and fractional chromatic number $\chi_f(H_n)$.

For each fixed integer $L \ge 1$, let $M_n(L, H_n)$ be the maximum size of a code $C \subset \mathbb{Z}_q^n$ whose fibers $C_y = \{x \in \mathbb{Z}_q^t \mid (x, y) \in C\}$ satisfy two conditions. First, each fiber $C_y$ is separated in $C_q^{\boxtimes t}$ and obeys $|C_y \cap S| \le L$ for every $S = S_1 \times \dots \times S_t$ with $|S_i| = 3$. Second, for every edge $\{y, y'\} \in E(H_n)$ and all $x \in C_y$ and $x' \in C_{y'}$, the prefixes $x$ and $x'$ are distinct and nonadjacent in $C_q^{\boxtimes t}$.

## Theorem

For every fixed integer $L \ge 1$, every $\lambda \in (0, 1)$, and every sequence of spanning subgraphs $H_n \subseteq C_q^{\boxtimes \ell}$ with $\gamma = \limsup_{n \to \infty} \chi(H_n)^{1/t}$,
$$
\liminf_{n \to \infty} M_n(L, H_n)^{1/n} \ge \min\!\left(q^\lambda \left(\frac{\Theta}{\gamma}\right)^{1-\lambda},\ \Phi_q(L)\right).
$$
In particular, if $\limsup_{n \to \infty} \chi(H_n)^{1/t} \le \Theta p_{L+1}^{1/L}$, then $\liminf_{n \to \infty} M_n(L, H_n)^{1/n} \ge \Phi_q(L)$. Since $p_{L+1} > D^{-L}$, the uniform hypothesis $\limsup_{n \to \infty} \chi(H_n)^{1/t} \le \Theta / D$ implies $\liminf_{n \to \infty} M_n(L, H_n)^{1/n} \ge \Phi_q(L)$ for every fixed $L \ge 1$.

### Proof

Fix $L \ge 1$, set $k = L + 1$, and choose an attainable rate $R \in (D, \Theta)$ realized by a separated base code $B_0 \subset \mathbb{Z}_q^d$ of size $R^d$. Let $A \subset \mathbb{Z}_q^t$ be the random separated prefix code from the [Prefix Tuple Lemma](TUPLE_LISTS.md), with deterministic size $|A| = R^{t - r_0} \ge c_1 R^t$ where $c_1 = R^{-d}$ and $\mathbb{E}[N_k(A)] \le C (R^k p_k)^t$.

Set $r = \chi_n$ and fix a parameter $\rho \in (0, 1]$. Independently for each $x \in A$, assign $x$ a uniform color $g(x) \in \{1, \dots, r\}$ and retain $x$ with probability $\rho$. For each $j \in \{1, \dots, r\}$, let $A'_j \subseteq A$ be the retained words of color $j$, so $\mathbb{E}[|A'_j|] = \rho |A| / r$. Let $B_k(A'_j)$ count the unordered compatible $k$-subsets of $A'_j$. Conditional on $A$, each ordered compatible $k$-tuple of distinct words in $A$ falls into $A'_j$ with probability $(\rho / r)^k$, whence
$$
\mathbb{E}[B_k(A'_j)] = \frac{1}{k!} \mathbb{E}[N_k(A)] \left(\frac{\rho}{r}\right)^k \le \frac{C}{k!} (R^k p_k)^t \left(\frac{\rho}{r}\right)^k.
$$
Choose
$$
\rho = \min\!\left(1,\ \left(\frac{c_1 k!}{2 C}\right)^{1/L} r R^{-t} p_k^{-t/L}\right).
$$
Then $\mathbb{E}[B_k(A'_j)] \le \frac{1}{2} c_1 \rho R^t / r \le \frac{1}{2} \mathbb{E}[|A'_j|]$. Using a common lexicographic rule, deleting one word from each compatible $k$-subset of $A'_j$ yields a subset $A''_j \subseteq A'_j$ containing no compatible $k$-subset and satisfying
$$
\mathbb{E}[|A''_j|] \ge \mathbb{E}[|A'_j| - B_k(A'_j)] \ge \frac{c_1}{2} \min\!\left(\frac{R^t}{r},\ \left(\frac{c_1 k!}{2 C}\right)^{1/L} p_{L+1}^{-t/L}\right).
$$

Now fix a proper $r$-coloring $c$ of $H_n$ taking values in $\{1, \dots, r\}$, and let $w_j = |c^{-1}(j)|$, so $\sum_{j=1}^r w_j = q^\ell$. Define $C = \bigcup_{y \in \mathbb{Z}_q^\ell} (A''_{c(y)} \times \{y\})$. Each fiber $C_y = A''_{c(y)}$ is a subset of $A$ with no compatible $k$-subset, so it is separated and meets every $3$-set product in at most $L$ words. For any edge $\{y, y'\} \in E(H_n)$, we have $c(y) \neq c(y')$, so $A''_{c(y)}$ and $A''_{c(y')}$ are disjoint subsets of the separated code $A$, ensuring cross separation on $\{y, y'\}$.

By symmetry of the color distribution (equivalently, applying a uniform random permutation of $\{1, \dots, r\}$ to the color classes), every class has the same expected size $\mathbb{E}[|A''_j|] = \mathbb{E}[|A''_1|]$, so linearity of expectation gives
$$
\mathbb{E}[|C|] = \sum_{j=1}^r w_j \mathbb{E}[|A''_j|] = q^\ell \mathbb{E}[|A''_1|] \ge \frac{c_1}{2} q^\ell \min\!\left(\frac{R^t}{r},\ \left(\frac{c_1 k!}{2 C}\right)^{1/L} p_{L+1}^{-t/L}\right).
$$
Thus there exists a realization attaining at least this lower bound for $M_n(L, H_n)$. Taking $n$-th roots, letting $n \to \infty$, and then letting $R \uparrow \Theta$ yields the claimed bound. The threshold comparison follows because $q^\lambda (\Theta / \gamma)^{1-\lambda} \ge q^\lambda p_{L+1}^{-(1-\lambda)/L}$ holds if and only if $\gamma \le \Theta p_{L+1}^{1/L}$, and $p_{L+1} > D^{-L}$ gives $\Theta / D < \Theta p_{L+1}^{1/L}$. $\square$

## Necessary Condition via Fractional Chromatic Number

For any graph $H$ on $N$ vertices, every induced subgraph $H' \subseteq H$ contains an independent set of size at least $|V(H')| / \chi_f(H)$. Greedily removing a maximum independent set at each step leaves at most $N (1 - 1 / \chi_f(H))^s < N e^{-s / \chi_f(H)}$ vertices after $s$ colors. Taking $s = \lfloor \chi_f(H) \ln N \rfloor + 1$ leaves fewer than one vertex, so
$$
\chi(H_n) \le \chi_f(H_n) \ln(q^\ell) + 1 \le (1 + \ell \ln q) \chi_f(H_n).
$$
Since $(1 + \ell \ln q)^{1/t} \to 1$ as $n \to \infty$, we have $\limsup_{n \to \infty} \chi(H_n)^{1/t} = \limsup_{n \to \infty} \chi_f(H_n)^{1/t}$. Consequently, any sequence $H_n$ whose relaxation yields an upper bound strictly below $\Phi_q(L)$ for some fixed $L \ge 1$ must satisfy the necessary condition
$$
\limsup_{n \to \infty} \chi_f(H_n)^{1/t} > \Theta p_{L+1}^{1/L} > \frac{\Theta}{D}.
$$

## Balanced fibers and the price of a common pool

In fact, when $\gamma<\Theta$ and $R>\gamma$, one can meet
the same exponential estimate in **every** fiber. Run the
proof with $2r$ colors. Write $\mu=\rho|A|/(2r)$ for the
mean size before deletion, now with $2r$ in the choice of
$\rho$. Reduce that retention probability by a factor of 16.
Then the expected deletions per color are at most $\mu/32$
using the new mean, since the ratio scales by $16^{-L}$.
The mean tends to infinity for $L\ge3$ since $p_{L+1}<1$.
The variance before deletion is at most $\mu$. Thus a color
starts below $\mu/2$ with probability at most $4/\mu$, and
loses more than $\mu/4$ with probability at most $1/8$.
Some realization has at least r good colors. Use those in the
proper coloring. For $L=1,2$ just give each color a distinct
prefix from A, possible since $|A|/r$ grows exponentially.

Conversely, suppose all fibers draw from a single separated
prefix pool and every fiber has size at least a positive integer u.
Each prefix occurs on an independent set in $H_n$. Giving
each such independent set weight $1/u$ yields a fractional cover.
Hence $u\chi_f(H_n)\le\alpha(C_q^{\boxtimes t})$. The condition
$\gamma\le\Theta p_{L+1}^{1/L}$ is therefore necessary and
sufficient for $L\ge3$ for balanced common-pool fibers with
$\liminf u^{1/t}\ge p_{L+1}^{-1/L}$. For L one or two the exact feasibility
condition for one per fiber is $\chi_n\le\alpha(C_q^{\boxtimes t})$.

## Which suffix tests fail?

At the critical split, bipartite subgraphs, unions of
subexponentially many matchings and even arbitrary disjoint
unions of cliques all have $\gamma\le2^{\lambda/(1-\lambda)}$.
Indeed cliques project to cliques of size at most two per
coordinate, and the matching union has subexponential degree.
This bound is strictly below $\Theta/D$ for both cycles.

For seven use $\lambda<321/1000$ from the [interval check](../checks/list_crossing.py)
and $\Theta>3.258$ from the [lower rate](OCEAN_HULL.md).
For five use $\lambda<27/100$ by $3^{73}<5^{50}$ and
$\sqrt5>2.236$. The remaining comparisons are integers,
$$
 9774^{679}>2^{321}7000^{679},\qquad
 6708^{73}>2^{27}5000^{73}.
$$

For the full suffix graph transitivity gives
$\chi_f=q^\ell/\alpha(C_q^{\boxtimes\ell})$ by averaging
translates of a maximum independent set. Substituting gives
$q^\lambda(\Theta/\gamma)^{1-\lambda}=\Theta$.
Thus extending the coloring argument unchanged to all edges
just recovers the original minimum. Overlapping clique constraints
must use their common assignments to have a chance at a converse.

## Independent proposals and deletion

A different obstruction applies to constructions with a
possibly confusable prefix set X inducing graph F. For each
$x\in X$ propose an arbitrary separated suffix set $E_x$
shifted independently and uniformly. Fix any orientation of F
before the shifts. At x discard every proposal confusable
(including equal) with any original proposal at an in-neighbor.
This always separates the survivors. Their expected total size
is at most $\alpha(F)\alpha_\ell$, where
$\alpha_\ell=\alpha(C_q^{\boxtimes\ell})$.

Indeed let $p_x=|E_x|/\alpha_\ell$. Its closed neighborhood has
density at least $p_x$, since a random translate of a maximum
suffix code outside that neighborhood can be added to $E_x$
and has expected outside count equal to $\alpha_\ell$ times
the outside density. Conditional on a proposal at x, independent
shifts give expected survivor count there at most
$\alpha_\ell p_x\prod_{z\to x}(1-p_z)$.
After division by $\alpha_\ell$ these bounds are exactly the
probabilities that x is marked and has no marked in-neighbor
under independent marks of probabilities $p_x$. Such vertices
form an independent set, proving the claim. This includes
discarding both ends of every conflict by monotonicity.
It does not bound the best realization, adaptive conflict
resolution or correlated proposals.
