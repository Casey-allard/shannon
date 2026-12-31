# Alteration Lower Bound for Fixed-List Separated Codes

Let $q \in \{5, 7\}$, $m = 3$, $D = q/3$, $T = \vartheta(C_q)$, and $\Theta = \Theta(C_q)$, so $D < \Theta \le T$. Fix $\lambda \in (0, 1)$, set $\ell = \lfloor \lambda n \rfloor$ and $t = n - \ell$. For each integer $j \ge 1$, let $p_j$ be the probability that $j$ independent uniform letters in $\mathbb{Z}_q$ take at most $3$ distinct values. For each integer $L \ge 1$, let $M_n(L)$ be the maximum size of a separated code $C \subset \mathbb{Z}_q^n$ (an independent set in $C_q^{\boxtimes n}$) such that $|C \cap (S \times \{y\})| \le L$ for every $S = S_1 \times \dots \times S_t$ with $|S_i| = 3$ and every $y \in \mathbb{Z}_q^\ell$.

## Theorem

For every fixed integer $L \ge 1$ and every $\lambda \in (0, 1)$,
$$
\liminf_{n \to \infty} M_n(L)^{1/n} \ge \min\!\left(\Theta,\ q^\lambda p_{L+1}^{-(1-\lambda)/L}\right).
$$
In particular, this holds at the critical split $\lambda = \log_3(T/D) \in (0, 1)$.

This sharpens the [box union bound](FIXED_SPLIT.md#fixed-list-sizes).
As in [shared parents](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHARED_PARENTS.md),
the tuples have correlated initial segments. We count a tuple
only once even if many boxes cover it, and delete words instead
of requiring every bad event to fail.

## Prefix Tuple Lemma

Fix an integer $k \ge 2$ and an attainable rate $R \in (D, \Theta)$, meaning there exists a separated base code $B_0 \subset \mathbb{Z}_q^d$ of size $B = R^d$. Write $t = m_0 d + r_0$ with $0 \le r_0 < d$. Construct a random separated prefix code $A \subset \mathbb{Z}_q^t$ of deterministic size $|A| = B^{m_0} = R^{t - r_0}$ by building a depth-$m_0$ $B$-ary translated tree over $B_0$, assigning an independent uniform shift in $\mathbb{Z}_q^d$ to every internal node, and padding each leaf with $r_0$ zeros. Call an ordered $k$-tuple of distinct words $(x^{(1)}, \dots, x^{(k)}) \in A^k$ compatible if $|\{x^{(1)}_i, \dots, x^{(k)}_i\}| \le 3$ for all $1 \le i \le t$, and let $N_k(A)$ count such tuples. Then there exists a constant $C = C(k, d, R)$ independent of $t$ such that
$$
\mathbb{E}[N_k(A)] \le C (R^k p_k)^t.
$$

### Proof of Lemma

Identify each word of $A$ with its message path in $\{1, \dots, B\}^{m_0}$. For a fixed ordered $k$-tuple of distinct paths, let $\pi_u$ be the partition of $\{1, \dots, k\}$ induced by their length-$u$ prefixes for $0 \le u \le m_0$, and let $j_u = |\pi_u|$. Then $1 = j_0 \le j_1 \le \dots \le j_{m_0} = k$. A level $u \in \{0, \dots, m_0 - 1\}$ is a splitting level if $\pi_{u+1} \neq \pi_u$, and a nonsplitting level otherwise. Let $s \in \{1, \dots, k - 1\}$ be the number of splitting levels, occurring at indices $0 \le u_1 < \dots < u_s \le m_0 - 1$, and let $\tau_0 \succ \tau_1 \succ \dots \succ \tau_s$ be the distinct partitions visited, with $a_r = |\tau_r|$ so $1 = a_0 < a_1 < \dots < a_s = k$.

At a nonsplitting level $u$, all paths in the same block of $\pi_u$ choose the same child in $B_0$. Thus there are $B^{j_u} = R^{j_u d}$ choices of children consistent with $\pi_{u+1} = \pi_u$. Conditional on earlier levels, the $j_u$ distinct parents receive independent uniform shifts in $\mathbb{Z}_q^d$, so in each of the $d$ coordinates of block $u + 1$ the $k$ paths exhibit $j_u$ independent uniform letters. Compatibility across block $u + 1$ therefore holds with probability $p_{j_u}^d$.

At a splitting level $u$, there are at most $B^{j_{u+1}} \le B^k = R^{kd}$ choices of children consistent with $\pi_{u+1}$, and compatibility holds with probability at most $1$. In the $r_0$ padded coordinates, compatibility holds with probability $1$.

Let $h_0 = u_1$, $h_r = u_{r+1} - u_r - 1$ for $1 \le r \le s - 1$, and $h_s = m_0 - 1 - u_s$, so $h_0 + h_1 + \dots + h_s = m_0 - s$. Conditioning sequentially on levels $0, \dots, m_0 - 1$, the contribution of a fixed partition chain $(\tau_0, \dots, \tau_s)$ and splitting indices $(u_1, \dots, u_s)$ to $\mathbb{E}[N_k(A)]$ is at most
$$
(R^{kd})^s \prod_{r=0}^s (R^{a_r} p_{a_r})^{d h_r}
= (R^k p_k)^{d m_0} \cdot p_k^{-ds} \prod_{r=0}^{s-1} \left(\frac{R^{a_r} p_{a_r}}{R^k p_k}\right)^{d h_r}.
$$
For every $j \ge 1$, conditional on $j$ independent uniform letters taking at most $3$ distinct values, an additional independent uniform letter preserves this property with probability at least $3/q = D^{-1}$. Hence $p_{j+1} \ge D^{-1} p_j$, and therefore
$$
\frac{R^j p_j}{R^k p_k} \le \left(\frac{D}{R}\right)^{k - j} \le \frac{D}{R} < 1 \quad (1 \le j < k).
$$
Summing over all nonnegative integers $h_0, h_1, \dots, h_{s-1}$ yields a convergent geometric product bounded by $(1 - (D/R)^d)^{-(k-1)}$. Summing over the finitely many refinement chains of $\{1, \dots, k\}$ and absorbing $(R^k p_k)^{-r_0} \le p_k^{-d}$ into $C(k, d, R)$ gives $\mathbb{E}[N_k(A)] \le C (R^k p_k)^t$. $\square$

## Proof of Theorem

Fix $L \ge 1$, put $k = L + 1$, and choose an attainable rate $R \in (D, \Theta)$ with separated base $B_0 \subset \mathbb{Z}_q^d$ of size $R^d$. Let $A \subset \mathbb{Z}_q^t$ be the random separated prefix code from the Lemma, with $|A| = R^{t - r_0}$. Write $\ell = m_1 d + r_1$ with $0 \le r_1 < d$, and let $E = B_0^{m_1} \times \{0\}^{r_1} \subset \mathbb{Z}_q^\ell$, which is separated of size $|E| = R^{\ell - r_1}$. Set $c_0 = R^{-2d}$, so $c_0 R^n \le |A| |E| \le R^n$.

Independently for each $x \in A$, draw a uniform shift $U_x \in \mathbb{Z}_q^\ell$ and form the separated code
$$
C_0 = \{(x, y) \mid x \in A,\ y \in E + U_x\} \subset \mathbb{Z}_q^n
$$
of size $|C_0| = |A| |E|$. Independently retain each codeword of $C_0$ with probability $\rho \in (0, 1]$ to obtain $C_1 \subseteq C_0$, so $\mathbb{E}[|C_1|] = \rho |A| |E| \ge c_0 \rho R^n$.

Call an unordered $k$-subset of $C_1$ bad if its $k$ codewords share a common suffix $y \in \mathbb{Z}_q^\ell$ and their prefixes are compatible. Since $E + U_x$ has distinct elements, any bad $k$-subset has $k$ distinct prefixes in $A$. Let $B_k(C_1)$ be the number of bad $k$-subsets of $C_1$. Conditional on $A$, for any ordered compatible $k$-tuple of distinct prefixes $(x^{(1)}, \dots, x^{(k)}) \in A^k$ and any $y \in \mathbb{Z}_q^\ell$, independence of $U_{x^{(1)}}, \dots, U_{x^{(k)}}$ and of thinning gives
$$
\Pr\!\left((x^{(1)}, y), \dots, (x^{(k)}, y) \in C_1 \mid A\right) = \left(\frac{\rho |E|}{q^\ell}\right)^k.
$$
Summing over $y \in \mathbb{Z}_q^\ell$, dividing by $k!$, and taking expectation over $A$ via the Lemma gives
$$
\mathbb{E}[B_k(C_1)] = \frac{1}{k!} \mathbb{E}[N_k(A)] \cdot q^\ell \left(\frac{\rho |E|}{q^\ell}\right)^k
\le \frac{C}{k!} (R^k p_k)^t (\rho R^\ell)^k q^{-(k-1)\ell}
= \frac{C}{k!} (\rho R^n)^{L+1} p_{L+1}^t q^{-L\ell}.
$$
Choose
$$
\rho = \min\!\left(1,\ \left(\frac{c_0 k!}{2C}\right)^{1/L} R^{-n} q^\ell p_{L+1}^{-t/L}\right).
$$
Then $\mathbb{E}[B_k(C_1)] \le \frac{1}{2} c_0 \rho R^n \le \frac{1}{2} \mathbb{E}[|C_1|]$, so $\mathbb{E}[|C_1| - B_k(C_1)] \ge \frac{1}{2} c_0 \rho R^n$. Deleting one codeword from every bad $k$-subset of $C_1$ produces a separated code $C \subseteq C_1$ containing no bad $k$-subset, hence $|C \cap (S \times \{y\})| \le L$ for every $m$-set product $S$ and every $y \in \mathbb{Z}_q^\ell$. Therefore there exists a realization with
$$
M_n(L) \ge |C| \ge \frac{c_0}{2} \min\!\left(R^n,\ \left(\frac{c_0 k!}{2C}\right)^{1/L} q^\ell p_{L+1}^{-t/L}\right).
$$
Taking $n$-th roots and letting $n \to \infty$ gives $\liminf_{n \to \infty} M_n(L)^{1/n} \ge \min(R, q^\lambda p_{L+1}^{-(1-\lambda)/L})$. Taking long near-optimal bases, dropping one word if necessary to approach from below, and letting $R \uparrow \Theta$ completes the proof. $\square$

## Plateau Range and Cycle Calibration

At the critical split $\lambda = \log_3(T/D)$ we have $q^\lambda D^{1-\lambda} = T$. Set $\Phi_q(L) = q^\lambda p_{L+1}^{-(1-\lambda)/L}$. Because $p_3 = 1$ and $p_{j+1} \ge D^{-1} p_j$, induction yields $p_{L+1} \ge D^{-\max(0,L-2)} > D^{-L}$, so $\Phi_q(L) < T$ for every finite $L \ge 1$. On the other hand, unioning over all $\binom{q}{3}$ triples gives $p_{L+1} < \binom{q}{3} D^{-(L+1)}$, whence
$$
\Phi_q(L) > T \left(\frac{D}{\binom{q}{3}}\right)^{(1-\lambda)/L}.
$$

- **Pentagon ($q = 5$).** Here $D = 5/3$, $\Theta = T = \sqrt{5}$, and $D / \binom{5}{3} = 1/6$. Since $\Phi_5(L) < \sqrt{5}$ for every finite $L$, the lower bound never hits a finite-$L$ plateau at $\Theta$ and approaches $\sqrt{5}$ from below with rate loss at most $((1-\lambda)\ln 6)/L$.
- **Heptagon ($q = 7$).** Here $D = 7/3$ and $D / \binom{7}{3} = 1/15$. If $\Theta = T$, the displayed lower bound stays below capacity at each finite L. This alone does not decide attainment by other constructions. If $\Theta < T$, then $\min(\Theta, \Phi_7(L)) = \Theta$ for all $L$ satisfying
$$
p_{L+1} \le \left(\frac{T}{\Theta}\right)^{L/(1-\lambda)} D^{-L},
$$
which holds for all $L \ge (1-\lambda)\ln(15)/\ln(T/\Theta)$.

## A single list size can certify strictness

At the critical split put $r_L=\liminf_n M_n(L)^{1/n}$. We have
$\min(\Theta,\Phi_q(L))\le r_L\le\Theta$. Consequently
$$
 \Theta<T\quad\Longleftrightarrow\quad
 \exists L\ge1\quad r_L<\Phi_q(L).
$$
The forward direction uses $\Phi_q(L)\to T$. In the other
direction the minimum must be $\Theta$, so $r_L=\Theta$ and
the upper limit agrees as well. In particular an upper bound
strictly below $\Phi_q(L)$ along any unbounded subsequence
bounds unrestricted capacity. A bound only on a supplied family
of codes does not suffice. Equality requires matching or beating
the threshold for every fixed L.

[Exact interval checks](../checks/list_crossing.py) give
$3.25834071201643<\Phi_7(102)<3.25834071201644$ and
$3.25891156655189<\Phi_7(103)<3.25891156655190$.
All thresholds for L through 102 lie below the
[reported lower rate](OCEAN_HULL.md) of 3.258858884021.
Thus 103 is the first available test by this comparison.
The second interval bounds a threshold only. It gives no new
unconditional rate for the heptagon.

## Choosing the split for a prescribed L

With $b=-\log(p_{L+1})/L$ take
$\lambda_L=(\log T-b)/(\log q-b)$. Since $0\le b<\log D$,
this lies strictly between zero and one. The theorem at this
split and the capacity upper bound on every code give
$\lim_n M_n(L)^{1/n}=\Theta$. This is an exact restriction of
the maximization problem for *any* fixed list size, at the price
of a longer specified suffix. At L equal to one or two, every
fiber has size at most L. The trivial upper bound then shows that
for arbitrary splits the limiting optimum is exactly
$\min(\Theta,q^\lambda)$.

## Where the graph still matters

If separation is required only within each suffix fiber, take
the prefix tree alone and thin it using the same proof with no
suffix. This gives rate at least $p_{L+1}^{-1/L}$ since that
quantity is below D. Copy it into every suffix. Thus even
separated individual fibers attain the whole threshold
$\Phi_q(L)$ in this relaxation. An upper bound below it needs
relations among different fibers.

## Control with a strict gap

The tuple argument works for any vertex-transitive graph on q
letters, using independent uniform automorphisms per coordinate
at each node. Replace three by $2\le m<q$ throughout, assume
$D=q/m<\Theta\le T<q$ and use $\lambda=\log_m(T/D)$.
Only the one-point marginal at each nonsplitting parent matters.

For the [calibration graph](../../../scripts/calibration_suite.py)
$G_{27}$, index permutations, exchanging the a and b families,
and the following involution act transitively. For $I=\{0,1,2\}$
swap $a_i$ with $c_{I\setminus\{i\}}$ for $i\in I$ and $b_j$
with $c_{I^c\setminus\{j\}}$ for $j\notin I$, fixing the rest.
This preserves adjacency by the incidence rules in build_g27.
The six a vertices give the lower bound. The adjacency matrix A
has spectrum $10^1,1^{20},(-5)^6$ by the strongly regular
parameters. Thus $I_{27}-A$ has rank seven and its tensor powers
restrict to the identity on separated sets. Take $6\le\Theta\le7$
and the Hoffman upper bound $T=9$. For $m=5$ we have
$\lambda=\log_5(5/3)>3/10$ and
$(5\binom{27}{5}/27)^7<(9/7)^{270}$.
The union estimate gives $\Phi_{27}(27)>7$ and hence $r_{27}=\Theta$.
Transitivity and the translated construction alone therefore
cannot rule out stabilization.
